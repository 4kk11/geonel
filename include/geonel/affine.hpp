// fast/fb_affine.hpp — solids, sheets and curves as rational B-splines, mirrored, stretched by a different amount each way, sheared
// (Rhino: ToNURBS, Mirror, Scale1D, Scale2D, ScaleNU, ScaleByPlane, Shear). An even scale and a rigid move: moved() of fb_make.hpp.
//
//   nurbsOf(s, u0, u1, v0, v1)     that part of a plane, a cylinder, a cone, a ball, a ring as a rational B-spline: the same points at the ends of the ranges and the same
//                                  outer side; exact. All the way round where a range is a whole turn. nurbsOf(S, face): as much as the face needs
//   nurbsSolid(S)                  every surface of it (planes too, unless told otherwise) and every curve a B-spline
//   mapped(S, m)                   every point x X + y Y + z Z + O of it goes to x m.x + y m.y + z m.z + m.o. A plane stays a plane; a cylinder, a cone, a ball, a ring stay
//                                  what they are where the map leaves them round, else they become the exact rational B-spline; circles become ellipses. A map that turns
//                                  right into left (a mirror) turns the borders round and the sides of the faces, so that the solid looks outwards again
//   mirrorMap(p, n), scaleMap(frame, a, b, c), shearMap(frame, k)   the maps: the plane through p square to n; a, b, c times along x, y, z of the frame from its origin;
//                                  what is at the height z of the frame moves by k z along its x
//   mapped(path, m)                a curve
// Refused (FastError "input"): a map that makes everything flat; "config": a face whose part of its surface is not told.
#pragma once
#include "fb_nurbs.hpp"
#include "fb_wire.hpp"

namespace fb {

typedef fsweep::Aff Affine;                                                                 // o: where the origin goes; x, y, z: where the axes go
inline double turnOf(const Affine& m) { return dot(cross(m.x, m.y), m.z); }                  // the volume it makes of 1; below 0: right becomes left
inline Affine mirrorMap(const P3& p, const P3& normal) { if (!(norm(normal) > 0) || !std::isfinite(norm(normal) + norm(p))) throw FastError("input", "a mirror needs a direction"); const P3 n = unit(normal); auto d = [&](const P3& a) { return a - n * (2 * dot(a, n)); }; Affine m; m.x = d({1, 0, 0}); m.y = d({0, 1, 0}); m.z = d({0, 0, 1}); m.o = n * (2 * dot(p, n)); return m; }
inline Affine inFrame(const Frame& f, const P3& X, const P3& Y, const P3& Z) {  // what x, y, z of the frame become, told in the frame; its origin stays
  auto D = [&](const P3& a) { const P3 l{dot(a, f.x), dot(a, f.y), dot(a, f.z)}, q = X * l.x + Y * l.y + Z * l.z; return f.x * q.x + f.y * q.y + f.z * q.z; }; Affine m; m.x = D({1, 0, 0}); m.y = D({0, 1, 0}); m.z = D({0, 0, 1}); m.o = f.o - (m.x * f.o.x + m.y * f.o.y + m.z * f.o.z); return m; }
inline Affine scaleMap(const Frame& f, double a, double b, double c) { return inFrame(f, {a, 0, 0}, {0, b, 0}, {0, 0, c}); }
inline Affine shearMap(const Frame& f, double k) { return inFrame(f, {1, 0, 0}, {0, 1, 0}, {k, 0, 1}); }

namespace faff {
// c + x cos t + y sin t from a to b, a turn at most: rational quadratics, one for every quarter
inline fin::Spline arcOf(const P3& c, const P3& x, const P3& y, double a, double b) {
  fin::Spline s; s.k.deg = 2; const int n = std::max(1, (int)std::ceil((b - a) / (0.5 * PI) - 1e-9)); const double h = (b - a) / (2 * n), w = std::cos(h); const bool whole = std::fabs(b - a - TWO_PI) < 1e-12; auto at = [&](double t, double k) { return c + x * (k * std::cos(t)) + y * (k * std::sin(t)); }; s.k.t = {a, a, a};
  for (int i = 0; i < n; ++i) { s.cp.push_back(at(a + 2 * i * h, 1)); s.w.push_back(1); s.cp.push_back(at(a + (2 * i + 1) * h, 1 / w)); s.w.push_back(w); if (i) { s.k.t.push_back(a + 2 * i * h); s.k.t.push_back(a + 2 * i * h); } } s.cp.push_back(whole ? s.cp[0] : at(b, 1)); s.w.push_back(1); s.k.t.insert(s.k.t.end(), 3, b); return s; }

inline bool even(const P3& a, const P3& b) { return std::fabs(norm(a) - norm(b)) <= 1e-12 * norm(a) && std::fabs(dot(a, b)) <= 1e-12 * norm(a) * norm(b); }  // as long, and square to one another

// how much of its surface a face takes: from its edges, a little more where one of them bends past the points looked at. whole: all the way round
struct Range { double u0 = 0, u1 = 0, v0 = 0, v1 = 0; };
inline Range rangeOf(const Solid& S, const Face& F, const Surf& s, double more = 0.03, double size = 0) {  // size: that of S, where it is known already
  Range r; const fvol::FaceMeasure M = [&] { Face G = F; G.s = s; return fvol::measureAnew(S, G, s.f.o, std::max(1e-300, size > 0 ? size : boxOf(S).size()), false, 1e-6); }(); if (!M.ok) throw FastError("config", std::string("a face whose part of its surface is not told: ") + M.why); double q[4] = {M.ulo, M.uhi, M.vlo, M.vhi}; bool held[4] = {false, false, false, false}; double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
  const bool pu = s.periodicU(), pv = s.periodicV(); for (const Ring& g : F.rings) for (const Half& h : g.h) { const Edge& e = S.e[(size_t)h.e]; const int n = e.c.kind == Curve::Line ? 8 : e.c.kind == Curve::Chain ? std::max(16, 2 * (int)(e.t1 - e.t0)) : e.c.kind == Curve::BSpline ? 8 * std::max(2, e.c.k.count()) : 32; UV was; double a[2] = {1e300, 1e300}, b[2] = {-1e300, -1e300}; for (int i = 0; i <= n; ++i) { UV w = s.nearest(e.c.eval(e.t0 + (e.t1 - e.t0) * i / n), i ? &was : nullptr); was = w; if (pu) w.u += TWO_PI * std::round((0.5 * (q[0] + q[1]) - w.u) / TWO_PI); if (pv) w.v += TWO_PI * std::round((0.5 * (q[2] + q[3]) - w.v) / TWO_PI); a[0] = std::min(a[0], w.u); b[0] = std::max(b[0], w.u); a[1] = std::min(a[1], w.v); b[1] = std::max(b[1], w.v); }
    for (int d = 0; d < 2; ++d) { lo[d] = std::min(lo[d], a[d]); hi[d] = std::max(hi[d], b[d]); } for (int d = 0; d < 2; ++d) { const double w = 1e-9 * std::max(1e-300, q[2 * d + 1] - q[2 * d]); for (int k = 0; k < 2; ++k) if (b[d] - a[d] <= w && std::fabs(a[d] - q[2 * d + k]) <= w) held[2 * d + k] = true; } }
  if (!pu || q[1] - q[0] < TWO_PI) { q[0] = std::min(q[0], lo[0]); q[1] = std::max(q[1], hi[0]); } if (!pv || q[3] - q[2] < TWO_PI) { q[2] = std::min(q[2], lo[1]); q[3] = std::max(q[3], hi[1]); }
  for (int d = 0; d < 2; ++d) { const double w = q[2 * d + 1] - q[2 * d]; for (int k = 0; k < 2; ++k) if (!held[2 * d + k]) q[2 * d + k] += (k ? more : -more) * w; } r = {q[0], q[1], q[2], q[3]}; return r; }
}  // namespace faff

// u0 < u1, v0 < v1. A plane: a parallelogram; a ball: v within its poles; a cone: on one side of its apex
inline Surf nurbsOf(const Surf& s, double u0, double u1, double v0, double v1) {
  if (s.kind == Surf::BSpline) return s; if (!(u1 > u0) || !(v1 > v0) || !std::isfinite(u1 - u0) || !std::isfinite(v1 - v0)) throw FastError("input", "a part of a surface needs two ranges");
  Surf r; r.kind = Surf::BSpline; const Frame& f = s.f; if (s.kind == Surf::Plane) { r.ku.deg = r.kv.deg = 1; r.ku.t = {u0, u0, u1, u1}; r.kv.t = {v0, v0, v1, v1}; for (double u : {u0, u1}) for (double v : {v0, v1}) r.cp.push_back(s.eval(u, v)); return r; }
  const double turn = TWO_PI * (1 - 1e-12); r.closedU = u1 - u0 >= turn; if (r.closedU) u1 = u0 + TWO_PI;
  // the profile in the half plane (distance from the axis, height), then turned
  std::vector<std::array<double, 2>> p; std::vector<double> w; if (s.kind == Surf::Cylinder || s.kind == Surf::Cone) { const double k = s.kind == Surf::Cone ? std::tan(s.r2) : 0; r.kv.deg = 1; r.kv.t = {v0, v0, v1, v1}; for (double v : {v0, v1}) { double q = s.r + k * v; if (std::fabs(q) <= 1e-12 * (std::fabs(s.r) + std::fabs(k * (v1 - v0)))) q = 0; p.push_back({q, v}); w.push_back(1); } if (p[0][0] * p[1][0] < 0) throw FastError("input", "a part of a cone on both sides of its apex"); }
  else { const bool ball = s.kind == Surf::Sphere; const double m = ball ? s.r : s.r2, R = ball ? 0 : s.r; if (ball) { v0 = std::max(v0, -0.5 * PI); v1 = std::min(v1, 0.5 * PI); } r.closedV = !ball && v1 - v0 >= turn; if (r.closedV) v1 = v0 + TWO_PI; const fin::Spline a = faff::arcOf({R, 0, 0}, {m, 0, 0}, {0, 0, m}, v0, v1); r.kv = a.k; w = a.w; for (const P3& q : a.cp) p.push_back({q.x, q.z}); if (ball) for (int k = 0; k < 2; ++k) if (std::fabs(std::fabs(k ? v1 : v0) - 0.5 * PI) < 1e-12) (k ? p.back() : p.front())[0] = 0; }
  const fin::Spline a = faff::arcOf({}, {1, 0, 0}, {0, 1, 0}, u0, u1); r.ku = a.k; for (size_t i = 0; i < a.cp.size(); ++i) for (size_t j = 0; j < p.size(); ++j) { r.cp.push_back(f.at(p[j][0] * a.cp[i].x, p[j][0] * a.cp[i].y, p[j][1])); r.w.push_back(a.w[i] * w[j]); } return r; }

// as much of its surface as the face needs. A ball comes with its poles where the face has no edges, if that can be
inline Surf nurbsOf(const Solid& S, int face) {
  const Face& F = S.f[(size_t)face]; Surf s = F.s; if (s.kind == Surf::BSpline) return s;
  // an edge that the face has on both sides (the seam of a STEP file) is where the turn starts
  double su = 0, sv = 0; bool hu = false, hv = false; { std::map<int, int> n; for (const Ring& g : F.rings) for (const Half& h : g.h) if (++n[h.e] == 2 && s.kind != Surf::Plane) { const Edge& e = S.e[(size_t)h.e]; UV a = s.nearest(e.c.eval(e.t0 + 0.3 * (e.t1 - e.t0))), b = s.nearest(e.c.eval(e.t0 + 0.6 * (e.t1 - e.t0)), &a); if (std::fabs(a.u - b.u) < 1e-9) { su = a.u; hu = true; } else if (s.kind == Surf::Torus && std::fabs(a.v - b.v) < 1e-9) { sv = a.v; hv = true; } } }
  if (s.kind == Surf::Sphere && hu) return nurbsOf(s, su, su + TWO_PI, -0.5 * PI, 0.5 * PI); if (s.kind == Surf::Sphere) s = fvol::awayFromPoles(S, F); faff::Range r = faff::rangeOf(S, F, s); auto turn = [](double& a, double& b) { if (b - a > 0.75 * TWO_PI) { const double m = 0.5 * (a + b); a = m - PI; b = m + PI; } }; if (s.kind != Surf::Plane) turn(r.u0, r.u1); if (s.kind == Surf::Torus) turn(r.v0, r.v1); if (hu) { r.u0 = su; r.u1 = su + TWO_PI; } if (hv) { r.v0 = sv; r.v1 = sv + TWO_PI; }
  if (s.kind == Surf::Sphere) { const double h = 0.5 * PI; for (double* v : {&r.v0, &r.v1}) *v = std::min(h, std::max(-h, *v)); if (r.v0 < -h + 0.05) r.v0 = -h; if (r.v1 > h - 0.05) r.v1 = h; if (r.v0 == -h || r.v1 == h) { const double m = 0.5 * (r.u0 + r.u1); r.u0 = m - PI; r.u1 = m + PI; } }
  if (s.kind == Surf::Cone) { const double a = -s.r / std::tan(s.r2), w = r.v1 - r.v0; bool tip = false; for (const Ring& g : F.rings) tip = tip || g.pole >= 0; if (a > r.v0 && a < r.v1) (a - r.v0 < r.v1 - a ? r.v0 : r.v1) = a; if (tip || std::min(std::fabs(a - r.v0), std::fabs(a - r.v1)) < 1e-3 * w) (std::fabs(a - r.v0) < std::fabs(a - r.v1) ? r.v0 : r.v1) = a; }
  return nurbsOf(s, r.u0, r.u1, r.v0, r.v1); }

namespace faff {
inline double most(const Affine& m) {  // how many times as long the longest becomes
  P3 v = unit(m.x + m.y * 0.618 + m.z * 0.377 + P3{1e-3, 2e-3, 3e-3}); double l = 0; for (int i = 0; i < 60; ++i) { const P3 a{dot(m.x, v), dot(m.y, v), dot(m.z, v)}; l = norm(a); if (!(l > 0)) break; v = unit(m.dir(unit(a))); } return std::max({l, norm(m.x), norm(m.y), norm(m.z)}); }
inline void sane(const Affine& m) { const double a = std::max({norm(m.x), norm(m.y), norm(m.z)}), v = std::fabs(turnOf(m)); if (!std::isfinite(a + norm(m.o)) || !(a > 0) || !(v > 1e-9 * a * a * a)) throw FastError("input", "this would make everything flat"); }

// a surface that stays what it is; false: it does not
inline bool kept(Surf& s, const Affine& m) {
  const P3 X = m.dir(s.f.x), Y = m.dir(s.f.y), Z = m.dir(s.f.z); const bool left = turnOf(m) < 0; Frame f; f.o = m.at(s.f.o);
  if (s.kind == Surf::Plane) { s.f = frameZ(f.o, cross(X, Y), X); return true; } if (s.kind == Surf::BSpline) { for (P3& p : s.cp) p = m.at(p); return true; }
  if (!even(X, Y) || std::fabs(dot(X, Z)) > 1e-12 * norm(X) * norm(Z) || std::fabs(dot(Y, Z)) > 1e-12 * norm(Y) * norm(Z)) return false; const double k = norm(X), h = norm(Z); if ((s.kind == Surf::Sphere || s.kind == Surf::Torus) && std::fabs(h - k) > 1e-12 * k) return false;
  f.x = unit(X); f.z = unit(Z) * (left ? -1 : 1); f.x = unit(f.x - f.z * dot(f.x, f.z)); f.y = cross(f.z, f.x); s.f = f; s.r *= k; if (s.kind == Surf::Torus) s.r2 *= k; if (s.kind == Surf::Cone) s.r2 = std::atan(std::tan(s.r2) * k / h) * (left ? -1 : 1); return true; }

inline void mapConic(Curve& c, double& t0, double& t1, const Affine& m) {  // a circle, an ellipse: c + a cos t + b sin t
  P3 a = m.dir(c.f.x) * c.r, b = m.dir(c.f.y) * c.r2; c.f.o = m.at(c.f.o); if (even(a, b)) { c.kind = Curve::Circle; c.r = c.r2 = norm(a); c.f.x = unit(a); c.f.z = unit(cross(a, b)); c.f.y = cross(c.f.z, c.f.x); return; }
  const double g = 0.5 * std::atan2(2 * dot(a, b), dot(a, a) - dot(b, b)); P3 p = a * std::cos(g) + b * std::sin(g), q = b * std::cos(g) - a * std::sin(g); c.kind = Curve::Ellipse; c.r = norm(p); c.r2 = norm(q); c.f.x = unit(p); c.f.z = unit(cross(p, q)); c.f.y = cross(c.f.z, c.f.x); t0 -= g; t1 -= g; }

// the surface of a chain, as much of it as the chain takes
inline Surf chainSide(const Surf& s, const Curve& c, const Affine& m, bool own) {  // own: a B-spline whatever it is
  Surf r = s; if (s.kind == Surf::BSpline || (!own && kept(r, m))) { if (s.kind == Surf::BSpline) for (P3& p : (r = s).cp) p = m.at(p); return r; } r = s; if (s.kind == Surf::Sphere) { Solid T; Edge e; e.c.kind = Curve::BSpline; Face F; F.s = s; Ring g; for (size_t i = 0; i + 1 < c.pts.size(); ++i) { T.e.push_back(lineEdge(0, 0, c.pts[i], c.pts[i + 1])); g.h.push_back({(int)i, false}); } F.rings = {g}; r = fvol::awayFromPoles(T, F); }
  double lo = 1e300, hi = -1e300, a = 1e300, b = -1e300; for (const P3& p : c.pts) { const UV q = r.nearest(p); lo = std::min(lo, q.v); hi = std::max(hi, q.v); a = std::min(a, q.u); b = std::max(b, q.u); } double len = 0; for (size_t i = 1; i < c.pts.size(); ++i) len = std::max(len, dist(c.pts[i], c.pts[i - 1])); const double w = 0.05 * (hi - lo) + len;
  if (s.kind == Surf::Plane) r = nurbsOf(r, a - 0.05 * (b - a) - len, b + 0.05 * (b - a) + len, lo - w, hi + w); else if (s.kind == Surf::Sphere) r = nurbsOf(r, 0, TWO_PI, -0.5 * PI, 0.5 * PI); else if (s.kind == Surf::Torus) r = nurbsOf(r, 0, TWO_PI, 0, TWO_PI); else { lo -= w; hi += w; if (s.kind == Surf::Cone) { const double t = -s.r / std::tan(s.r2), mid = r.nearest(c.pts[c.pts.size() / 2]).v; (mid > t ? lo : hi) = mid > t ? std::max(lo, t) : std::min(hi, t); } r = nurbsOf(r, 0, TWO_PI, lo, hi); }
  for (P3& p : r.cp) p = m.at(p); return r; }
inline void mapChain(Curve& c, double& t0, double& t1, const Affine& m, bool own) {
  Curve r; r.kind = Curve::Chain; std::vector<double> t{t0}; for (int i = (int)std::floor(t0) + 1; i < t1; ++i) if (i > t0 + 1e-6 && i < t1 - 1e-6) t.push_back(i); t.push_back(t1); for (double x : t) r.pts.push_back(x == std::floor(x) && x >= 0 && x < (double)c.pts.size() ? c.pts[(size_t)x] : c.eval(x));
  r.sa = chainSide(c.sa, r, m, own); r.sb = chainSide(c.sb, r, m, own); for (P3& p : r.pts) p = m.at(p); UV a, b; for (size_t i = 0; i < r.pts.size(); ++i) { a = r.sa.nearest(r.pts[i], i ? &a : nullptr); b = r.sb.nearest(r.pts[i], i ? &b : nullptr); r.qa.push_back(a); r.qb.push_back(b); } t0 = 0; t1 = (double)r.pts.size() - 1; c = std::move(r); }
inline void mapCurve(Curve& c, double& t0, double& t1, const Affine& m) {
  if (c.kind == Curve::Line) { const P3 d = m.dir(c.f.x), o = m.at(c.f.o); const double k = norm(d); c = lineCurve(o, o + d); t0 *= k; t1 *= k; } else if (c.kind == Curve::BSpline) { for (P3& p : c.cp) p = m.at(p); } else if (c.kind == Curve::Chain) mapChain(c, t0, t1, m, false); else mapConic(c, t0, t1, m); }

inline Solid through(const Solid& S, const Affine& m, bool own, bool planes) {  // own: B-splines all of it
  Solid R = S; const bool left = turnOf(m) < 0, alike = own || (even(m.x, m.y) && even(m.x, m.z) && even(m.y, m.z)); const double k = own ? 1 : most(m); R.tol *= k; for (Vertex& v : R.v) { v.p = m.at(v.p); v.tol *= k; }
  for (Edge& e : R.e) { e.tol *= k; if (!own) { mapCurve(e.c, e.t0, e.t1, m); continue; } if (e.c.kind == Curve::Chain) mapChain(e.c, e.t0, e.t1, m, true); else if (e.c.kind != Curve::BSpline) { const fin::Spline q = fsweep::splineOf(strandOf(e)); e.c = Curve(); e.c.kind = Curve::BSpline; e.c.k = q.k; e.c.cp = q.cp; e.c.w = q.w; e.t0 = 0; e.t1 = 1; } }
  for (Contact& c : R.contacts) { c.p = m.at(c.p); c.tol *= k; if (c.line) mapCurve(c.c, c.t0, c.t1, m); }
  for (size_t i = 0; i < R.f.size(); ++i) { Face& f = R.f[i]; const Surf was = f.s; Surf s = was;
    if (own ? was.kind == Surf::Plane && !planes : kept(s, m)) { f.s = s; if (left && (s.kind == Surf::BSpline || s.kind == Surf::Plane)) f.flip = !f.flip; Surf a; bool neg = false; if (!own && !alike && s.kind == Surf::BSpline && fin::recognise(s, a, neg)) { f.s = a; f.flip = f.flip != neg; } }  // (the normals of these two follow u and v, those of the others look away from the axis)
    else { s = nurbsOf(S, (int)i); for (P3& p : s.cp) p = m.at(p); if (left) f.flip = !f.flip; Surf a; bool neg = false; if (!own && fin::recognise(s, a, neg)) { s = a; f.flip = f.flip != neg; } f.s = s; }
    if (left) for (Ring& r : f.rings) { std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; }
    // a ball without edges: a free form of its own has a seam, as in a STEP file
    if (f.rings.empty() && was.kind == Surf::Sphere && f.s.kind == Surf::BSpline) { const Knots& kv = f.s.kv; Edge e; e.c.kind = Curve::BSpline; e.c.k = kv; for (int j = 0; j < kv.count(); ++j) { e.c.cp.push_back(f.s.cp[(size_t)j]); e.c.w.push_back(f.s.w[(size_t)j]); } e.t0 = kv.lo(); e.t1 = kv.hi(); e.v0 = (int)R.v.size(); e.v1 = e.v0 + 1; R.v.push_back({e.c.cp.front(), 0}); R.v.push_back({e.c.cp.back(), 0}); const int id = (int)R.e.size(); R.e.push_back(e); f.rings = {Ring{{{id, false}, {id, true}}, -1}}; } }
  return R; }

// the same, looked at: the faces that got another kind of surface have to be sound where they were before. A border that runs to the tip of a cone and ends a hair beside it is one that
// goes over to the other side of the tip; the side of a B-spline that is drawn together there is no place to tell the two apart. Such a corner is put on the tip itself
inline Solid through(const Solid& S, const Affine& m, bool own, bool planes, const char* what) {
  auto bad = [&](const Solid& R, std::string& why) { std::vector<char> look(R.f.size(), 0); bool any = false; for (size_t i = 0; i < R.f.size(); ++i) if (R.f[i].s.kind != S.f[i].s.kind) { look[i] = 1; any = true; } if (!any) return false; std::vector<int> use(R.e.size(), 0); for (const Face& f : R.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++use[(size_t)h.e]; CheckOptions o; o.faces = &look; for (int k : use) if (k == 1) o.sheet = true; if (fastCheck(R, &why, o)) return false; std::string was; return fastCheck(S, &was, o); };
  Solid R = through(S, m, own, planes); std::string why; if (!bad(R, why)) return R;
  Solid T = S; bool moved_ = false; for (const Face& f : S.f) { if (f.s.kind != Surf::Cone) continue; const P3 tip = f.s.f.at(0, 0, -f.s.r / std::tan(f.s.r2)); for (const Ring& r : f.rings) for (const Half& h : r.h) for (int v : {S.e[(size_t)h.e].v0, S.e[(size_t)h.e].v1}) { const double d = dist(S.v[(size_t)v].p, tip); if (d > 0 && d <= 4 * std::max({S.tol, S.v[(size_t)v].tol, S.e[(size_t)h.e].tol}) && dist(T.v[(size_t)v].p, S.v[(size_t)v].p) == 0) { T.v[(size_t)v].p = tip; T.v[(size_t)v].tol = std::max(T.v[(size_t)v].tol, 2 * d); moved_ = true; } } }
  if (moved_) { for (size_t e = 0; e < T.e.size(); ++e) { Edge& x = T.e[e]; const P3 a = T.v[(size_t)x.v0].p, b = T.v[(size_t)x.v1].p; const double d = std::max(dist(a, S.v[(size_t)x.v0].p), dist(b, S.v[(size_t)x.v1].p)); if (d == 0) continue; x.tol = std::max(x.tol, 2 * d); if (x.c.kind == Curve::Line) { x.c = lineCurve(a, b); x.t0 = 0; x.t1 = dist(a, b); } } R = through(T, m, own, planes); if (!bad(R, why)) return R; }
  throw FastError("check", std::string(what) + ": " + why); }
}  // namespace faff

// a free form carried on past its sides by that share of its range, the same polynomials; not past a side that is drawn together to a point, nor round a closed one. The others: as they are.
// Polynomials of a high degree on short spans (a fitted offset: degree 7, a hundred of them) fly off far past their end: 0.3 of the range can make 2.8 into 3e7. Then less: half of it, and half again
inline Surf carriedOn(const Surf& s, double more) {
  if (s.kind != Surf::BSpline || !(more > 0) || (s.closedU && s.closedV)) return s; Box own; double all = 0; for (const P3& p : s.cp) { own.add(p); all = std::max(all, dist(p, s.cp[0])); } bool tip[4]; fvol::degenerateSides(s, 1e-7 * all, tip);
  for (int k = 0; k < 7; ++k, more *= 0.5) { const double u = more * s.periodU(), v = more * s.periodV();
    try { Surf x = nurbs::extend(s, s.ku.lo() - (s.closedU || tip[0] ? 0 : u), s.ku.hi() + (s.closedU || tip[1] ? 0 : u), s.kv.lo() - (s.closedV || tip[2] ? 0 : v), s.kv.hi() + (s.closedV || tip[3] ? 0 : v)); x.closedU = s.closedU; x.closedV = s.closedV; bool good = true; for (double w : x.w) good = good && w > 0; Box now; for (const P3& p : x.cp) now.add(p); if (good && now.size() <= (1 + 10 * more) * own.size()) return x; } catch (const FastError&) {} }
  return s; }

inline Solid mapped(const Solid& S, const Affine& m) { faff::sane(m); return faff::through(S, m, false, false, "what comes out is not sound"); }
inline Path mapped(Path p, const Affine& m) { faff::sane(m); for (Strand& s : p) faff::mapCurve(s.c, s.t0, s.t1, m); return p; }
inline Solid mirrored(const Solid& S, const P3& p, const P3& normal) { return mapped(S, mirrorMap(p, normal)); }
inline Solid nurbsSolid(const Solid& S, bool planes = true) { Affine m; m.x = {1, 0, 0}; m.y = {0, 1, 0}; m.z = {0, 0, 1}; return faff::through(S, m, true, planes, "what comes out is not sound"); }

}  // namespace fb
