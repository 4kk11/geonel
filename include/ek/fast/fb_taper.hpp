// fast/fb_taper.hpp — flat outlines pushed out with walls that lean (Rhino: ExtrudeCrvTapered, ExtrudeSrfTapered).
//
//   taperCurves(curves, h, angle, options)   closed flat curves, h high along the normal of their plane (h < 0: the other way); every wall leans by `angle` (radians) towards the
//                                            body, so that the end is smaller than the outline (angle < 0: larger). A curve inside another is a hole of it, which then widens
//   taperSheet(S, h, angle, options)         the same from a sheet of one flat face, along its outer normal
//   taperAlong(S, way, h, angle, options)    from any sheet, flat or not, of one face or more, h far along `way`: the far end is the sheet itself, moved, as far as the walls let it. The
//                                            walls leave its border at the angle, measured against `way`
//
// How. The straight extrusion, and then other surfaces for its walls (reface, fb_reface.hpp): a leaning plane, a cone, and beside a free curve the lines that leave it at that
// angle. So every corner is the true edge of the two walls that meet there, straight or not, and pieces that go on in one another still do.
// Refused: gone: so high that a wall or an edge comes to nothing, or that two walls come to touch; radius: the outline bends more tightly than the end lies away from it; flat, unclosed: as planarSheets; input.
#pragma once
#include "fb_extrude.hpp"
#include "fb_offset.hpp"
#include "fb_reface.hpp"
#include "fb_trim.hpp"

namespace fb {

struct TaperOptions { double tol = 0; double flat = 0; };                                   // tol: how near a wall beside a free curve is to the true one (0: 1e-7 of the size). flat: CapOptions::tol

namespace ftaper {
// the walls of a straight extrusion along z (a unit vector), the outline at o
inline Solid lean(const Solid& S, const P3& o, const P3& z, double h, double angle, double tol) {
  const double size = boxOf(S).size(), k = std::tan(angle), eps = tol > 0 ? tol : 1e-7 * size; std::vector<Surf> to; std::vector<char> moved; for (size_t f = 0; f < S.f.size(); ++f) { const Face& F = S.f[f]; to.push_back(F.s); moved.push_back(0); Surf& t = to.back(); const double sg = F.flip ? -1 : 1;
    if (F.s.kind == Surf::Plane) { if (std::fabs(dot(F.s.f.z, z)) > 0.5) continue; const P3 m = F.s.f.z * sg, y = o + z * dot(F.s.f.o - o, z), p = F.s.f.o + (y - o) * -1; t.f = frameZ(p, unit(m + z * k) * sg, cross(z, m)); moved[f] = 1; continue; }
    if (F.s.kind == Surf::Cylinder) { const double side = dot(F.s.f.z, z) > 0 ? 1 : -1; t.kind = Surf::Cone; t.f.o = F.s.f.o + z * dot(o - F.s.f.o, z); t.r2 = std::atan(-k * sg * side); if (!(F.s.r - sg * k * h > 1e-7 * size)) throw FastError("radius", "the outline bends more tightly than the end lies away from it"); moved[f] = 1; continue; }
    // the edge that lies in the outline
    const Edge* e = nullptr; for (const Ring& r : F.rings) for (const Half& x : r.h) { const Edge& E = S.e[(size_t)x.e]; double off = 0; for (double q : {0.0, 0.31, 0.5, 0.77, 1.0}) off = std::max(off, std::fabs(dot(E.c.eval(E.t0 + (E.t1 - E.t0) * q) - o, z))); if (off <= 1e-6 * size) e = &E; } if (!e) throw FastError("input", "a wall without an edge in the outline"); const bool closed = e->v0 == e->v1; Curve c = e->c; double t0 = e->t0, t1 = e->t1; const double w = std::fabs(k * h), mid = 0.5 * (t0 + t1); P3 out; { const P3 p = c.eval(mid); const UV q = F.s.nearest(p); out = F.s.normal(q.u, q.v) * sg; } P3 d; c.eval(mid, &d); const double turn = dot(cross(d, z), out) > 0 ? 1 : -1;
    // on past its ends, where its neighbours may be met
    if (!closed) { const double v0 = norm(fsweep::jet(c, t0).d), v1 = norm(fsweep::jet(c, t1).d), a = std::min(2.5 * w / std::max(v0, 1e-300), 0.5 * (t1 - t0)), b = std::min(2.5 * w / std::max(v1, 1e-300), 0.5 * (t1 - t0)); if (c.kind == Curve::BSpline) c = nurbs::extend(c, t0 - a, t1 + b); t0 -= a; t1 += b; }
    const double low = -0.2 * h, high = 1.2 * h; auto at = [&](double x, P3& a, P3& b) { const fsweep::Jet j = fsweep::jet(c, t0 + (t1 - t0) * x); const P3 n = unit(cross(j.d, z)) * turn; a = j.p + (z - n * k) * low; b = j.p + (z - n * k) * high; };
    for (int i = 0; i <= 400; ++i) { const double x = e->t0 + (e->t1 - e->t0) * i / 400; const fsweep::Jet j = fsweep::jet(c, x); const P3 n = unit(cross(j.d, z)) * turn; if (1 - dot(j.dd, n) / dot(j.d, j.d) * (-k * h) <= 1e-3) throw FastError("radius", "the outline bends more tightly than the end lies away from it"); }
    t = foff::ruled(at, closed, eps); { const P3 p = e->c.eval(mid); const UV q = t.nearest(p); if (dot(t.normal(q.u, q.v), out) * sg < 0) t = nurbs::reversed(t, 0); } moved[f] = 1; }
  // the outline itself stays: it lies in every new wall
  std::vector<char> still(S.e.size(), 1); for (size_t e = 0; e < S.e.size(); ++e) for (double q : {0.0, 0.31, 0.5, 0.77, 1.0}) if (std::fabs(dot(S.e[e].c.eval(S.e[e].t0 + (S.e[e].t1 - S.e[e].t0) * q) - o, z)) > 1e-6 * size) still[e] = 0; RefaceOptions r; r.still = &still; const Solid R = reface(S, to, moved, r); foff::untouched(S, R); return R; }
inline void check(double h, double angle) { if (!(std::fabs(h) > 0) || !std::isfinite(h)) throw FastError("input", "a height is missing"); if (!(std::fabs(angle) < 0.49 * PI)) throw FastError("input", "the walls lean too far"); }
}  // namespace ftaper

inline Solid taperAlong(const Solid& sheet, const P3& way, double h, double angle, const TaperOptions& opt = {}) {
  ftaper::check(h, angle); if (sheet.f.empty() || !(norm(way) > 0)) throw FastError("input", "a sheet and a direction are needed"); const P3 z = unit(way) * (h > 0 ? 1 : -1); h = std::fabs(h); const P3 o = sheet.v.empty() ? sheet.f[0].s.eval(0, 0) : sheet.v[0].p; const Solid S = extrudeSheet(sheet, linePath({o, o + z * h})); if (angle == 0) return S; const double size = boxOf(S).size(), k = std::tan(angle), w = std::fabs(k * h), eps = opt.tol > 0 ? opt.tol : 1e-7 * size; std::vector<Surf> to; std::vector<char> moved;
  // the edges of the sheet itself, and which faces are walls
  auto level = [&](const P3& p) { return farFrom(sheet, p) <= 1e-6 * size; }; std::vector<char> low(S.e.size(), 1), wall(S.f.size(), 1), near(S.f.size(), 0); for (size_t e = 0; e < S.e.size(); ++e) for (double q : {0.0, 0.31, 0.5, 0.77, 1.0}) if (!level(ftidy::along(S.e[e], q))) low[e] = 0;
  for (size_t f = 0; f < S.f.size(); ++f) { bool base = true; for (const Ring& r : S.f[f].rings) for (const Half& x : r.h) { const Edge& E = S.e[(size_t)x.e]; if (!low[(size_t)x.e]) base = false; for (double q : {0.2, 0.5, 0.8}) { const P3 p = ftidy::along(E, q); const UV g = S.f[f].s.nearest(p); if (std::fabs(dot(S.f[f].s.normal(g.u, g.v), z)) > 1e-6) wall[f] = 0; } } near[f] = base && !wall[f]; }
  for (size_t f = 0; f < S.f.size(); ++f) { const Face& F = S.f[f]; const double sg = F.flip ? -1 : 1; moved.push_back(!near[f]); if (!wall[f]) { to.push_back(near[f] || k > 0 ? F.s : carriedOn(F.s, std::min(0.5, 3 * w / std::max(edgeBox(S.e[(size_t)F.rings[0].h[0].e]).size(), 1e-3 * size)))); continue; }
    const Edge* e = nullptr; for (const Ring& r : F.rings) for (const Half& x : r.h) if (low[(size_t)x.e]) e = &S.e[(size_t)x.e]; if (!e) throw FastError("input", "a wall without an edge in the sheet"); P3 d; const double mid = 0.5 * (e->t0 + e->t1); const P3 p = e->c.eval(mid, &d); const UV g = F.s.nearest(p); const P3 out = F.s.normal(g.u, g.v) * sg; const double turn = dot(cross(d, z), out) > 0 ? 1 : -1;
    if (e->c.kind == Curve::Line) { const P3 u = unit(d), n = unit(cross(d, z)) * turn; Surf s; P3 m = unit(cross(u, z - n * k)); if (dot(m, out) < 0) m = m * -1; s.f = frameZ(p, m * sg); to.push_back(s); continue; }
    const bool closed = e->v0 == e->v1; Curve c = e->c; double t0 = e->t0, t1 = e->t1; if (!closed) { const double v0 = norm(fsweep::jet(c, t0).d), v1 = norm(fsweep::jet(c, t1).d), a = std::min(2.5 * w / std::max(v0, 1e-300), 0.5 * (t1 - t0)), b = std::min(2.5 * w / std::max(v1, 1e-300), 0.5 * (t1 - t0)); if (c.kind == Curve::BSpline) c = nurbs::extend(c, t0 - a, t1 + b); t0 -= a; t1 += b; }
    auto side = [&](double t) { const fsweep::Jet j = fsweep::jet(c, t); const P3 q = cross(j.d, z); if (!(norm(q) > 1e-6 * norm(j.d))) throw FastError("along", "the border runs along the direction"); return unit(q) * turn; }; for (int i = 0; i <= 400; ++i) { const double t = e->t0 + (e->t1 - e->t0) * i / 400, s = 1e-4 * (e->t1 - e->t0), a = std::max(t0, t - s), b = std::min(t1, t + s); const P3 v = fsweep::jet(c, t).d, y = v - z * dot(v, z); if (!(dot(y - (side(b) - side(a)) * (k * h / (b - a)), y) > 1e-3 * dot(y, y))) throw FastError("radius", "the outline bends more tightly than the end lies away from it"); }
    const double lo = -0.2 * h, hi = 1.4 * h; auto at = [&](double x, P3& a, P3& b) { const double t = t0 + (t1 - t0) * x; const P3 q = c.eval(t), n = side(t); a = q + (z - n * k) * lo; b = q + (z - n * k) * hi; }; Surf s; try { s = foff::ruled(at, closed, eps); } catch (const FastError&) { throw FastError("gone", "no smooth wall of this height stands on the border"); } { const UV q = s.nearest(p); if (dot(s.normal(q.u, q.v), out) * sg < 0) s = nurbs::reversed(s, 0); } to.push_back(s); }
  std::vector<char> still = low; RefaceOptions r; r.still = &still; const Solid R = reface(S, to, moved, r); foff::untouched(S, R); return R; }

inline Solid taperSheet(const Solid& sheet, double h, double angle, const TaperOptions& opt = {}) {
  ftaper::check(h, angle); if (sheet.f.size() != 1 || sheet.f[0].s.kind != Surf::Plane) throw FastError("flat", "one flat face is expected"); const P3 n = sheet.f[0].s.f.z * (sheet.f[0].flip ? -1 : 1), z = h > 0 ? n : n * -1, o = sheet.f[0].s.f.o; const Solid S = extrudeSheet(sheet, linePath({o, o + z * std::fabs(h)})); return angle == 0 ? S : ftaper::lean(S, o, z, std::fabs(h), angle, opt.tol); }
inline std::vector<Solid> taperCurves(const std::vector<Path>& curves, double h, double angle, const TaperOptions& opt = {}) {
  ftaper::check(h, angle); std::vector<Path> l; Box b; for (const Path& p : curves) { if (!wireClosed(p)) throw FastError("unclosed", "a closed curve is expected"); l.push_back(p); const Box x = wireBox(p); b.add(x.lo); b.add(x.hi); } CapOptions c; c.tol = opt.flat > 0 ? opt.flat : 1e-6 * b.size(); std::vector<Solid> r; for (const Solid& s : planarSheets(l, c)) r.push_back(taperSheet(s, h, angle, opt)); return r; }

}  // namespace fb
