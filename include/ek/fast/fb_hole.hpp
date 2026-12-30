// fast/fb_hole.hpp — holes at a place of a face (Rhino: RoundHole, PlaceHole, MakeHole, RevolvedHole).
//
// Each is a tool, a solid of its own that begins just outside the face, and a Boolean takes it off:
//   roundTool(S, face, p, r, w)              a round one. w.depth: along the way in, from the face; 0: through all there is. w.tip: the angle of the point of the drill (radians;
//                                            0 or a half turn: a flat end), beyond the depth. w.way: the way in; none: square to the face
//   shapeTool(S, face, p, outline, base, w)  an outline of any shape: a closed flat curve and a point of its plane, which comes to p; w.turn: turned round the way in
//   turnedTool(S, face, p, profile, base, axis, w)   what a profile gives that is turned round the axis through `base`; base comes to p, `axis` points out of the face. The profile is open
//                                            or closed: an open one goes on to the axis square to it below, and straight out of the face above
//   wayTool(S, outline, way, depth, both)    what the closed flat curve, where it stands, sweeps on its way: along `way` (0: square to its plane, towards the solid) by the depth, both: the
//                                            other way as well; 0: through all there is. alongTool(S, outline, path): along a curve, not turned
//   cutHoles(S, tools, &report)              all at once. Refused (FastError "miss"): a tool that takes nothing off
// frame(S, face, p, w): the frame at the place, z out of the solid.
#pragma once
#include "fb_outline.hpp"
#include "fb_extrude.hpp"
#include "fb_many.hpp"
#include "fb_place.hpp"
#include "fb_revolve.hpp"
#include "fb_split.hpp"
#include "fb_sweep.hpp"

namespace fb {

struct HoleWant { double depth = 0, tip = 0, turn = 0; P3 way{}, ahead{}; };                 // way: the way in, 0: square to the face. ahead: where x of an outline points, as near as that can be
struct HoleReport { int solids = 0; double taken = 0; };

namespace fhole {
inline double sizeOf(const Solid& S) { return measureSolid(S, false).box.size(); }
inline Frame frame(const Solid& S, int face, const P3& p, const HoleWant& w, P3* at = nullptr) {
  Frame f = frameOn(S, face, p, w.ahead, at); if (norm(w.way) > 0) { const P3 z = unit(w.way) * -1; if (!(dot(z, f.z) > 0.02)) throw FastError("input", "the way in does not lead into the solid here"); f = fplace::framed(f.o, norm(cross(z, f.x)) > 1e-3 ? f.x - z * dot(f.x, z) : f.y - z * dot(f.y, z), z); f.z = z; f.y = cross(f.z, f.x); }
  if (w.turn != 0) { const P3 x = f.x * std::cos(w.turn) + f.y * std::sin(w.turn); f.y = cross(f.z, x); f.x = x; } return f; }
// how far out of the face a tool of that reach has to begin: the face may rise beside the place
inline double above(const Solid& S, int face, const Frame& f, double reach, double size) {
  const Face& F = S.f[(size_t)face]; double h = 0; if (F.s.kind != Surf::Plane || std::fabs(dot(F.s.f.z, f.z)) < 1 - 1e-12) for (int i = 0; i < 24; ++i) for (double k : {0.35, 0.7, 1.0}) { const double a = TWO_PI * i / 24; const P3 q = f.at(reach * k * std::cos(a), reach * k * std::sin(a), 0); double t = 0; UV g = F.s.nearest(q); bool good = false; for (int it = 0; it < 30; ++it) { const P3 x = q + f.z * t; g = F.s.nearest(x, &g); const P3 y = F.s.eval(g.u, g.v), n = F.s.normal(g.u, g.v); const double c = dot(n, f.z); if (std::fabs(c) < 0.05) break; const double d = dot(y - x, n) / c; t += d; if (std::fabs(t) > 4 * reach) break; if (std::fabs(d) < 1e-9 * size) { good = true; break; } } if (good) h = std::max(h, t); }
  return h * 1.02 + std::max(0.05 * reach, 1e-4 * size); }
inline double through(const Solid& S, const Frame& f, double reach) { const Box b = measureSolid(S, false).box; double d = 0; for (int i = 0; i < 8; ++i) { const P3 q{i & 1 ? b.hi.x : b.lo.x, i & 2 ? b.hi.y : b.lo.y, i & 4 ? b.hi.z : b.lo.z}; d = std::max(d, dot(f.o - q, f.z)); } return d * 1.01 + 0.1 * reach + 0.01 * b.size(); }
}  // namespace fhole

inline Solid roundTool(const Solid& S, int face, const P3& p, double r, const HoleWant& w = {}) {
  if (!(r > 0) || !std::isfinite(r) || w.depth < 0) throw FastError("input", "a hole needs a radius"); const double size = fhole::sizeOf(S); const Frame f = fhole::frame(S, face, p, w); const double up = fhole::above(S, face, f, r, size), d = w.depth > 0 ? w.depth : fhole::through(S, f, r);
  const bool tip = w.depth > 0 && w.tip > 0 && w.tip < PI * (1 - 1e-9); if (tip && !(w.tip > 0.02)) throw FastError("input", "the point of the drill is too sharp"); std::vector<P3> c{f.at(0, 0, up), f.at(r, 0, up), f.at(r, 0, -d)}; c.push_back(f.at(0, 0, tip ? -d - r / std::tan(0.5 * w.tip) : -d)); return fastRevolve(linePath(c), f.o, f.z); }

inline Solid shapeTool(const Solid& S, int face, const P3& p, const Path& outline, const P3& base, const HoleWant& w = {}) {
  double t = 0; const fsweep::Clean c = fsweep::clean(outline, "the outline", false, t); if (!c.closed) throw FastError("input", "the outline of a hole has to be closed"); plainOutline(c.p); const fsweep::Plane q = fsweep::planeOf(c); if (!q.is) throw FastError("input", "the outline of a hole has to be flat"); const double size = fhole::sizeOf(S);
  P3 n = q.n; if (n.z < -1e-9 || (std::fabs(n.z) <= 1e-9 && n.x + 1e-3 * n.y < 0)) n = n * -1; Frame a = frameZ(base - n * dot(base - q.o, n), n); double reach = 0; for (const Strand& s : c.p) for (int i = 0; i <= 32; ++i) reach = std::max(reach, dist(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 32), a.o));
  const Frame f = fhole::frame(S, face, p, w); const double up = fhole::above(S, face, f, reach, size), d = w.depth > 0 ? w.depth : fhole::through(S, f, reach); Frame g = f; g.o = f.at(0, 0, up); SweepOptions known; known.plain = true; return fastSweep1(linePath({g.o, f.at(0, 0, -d)}), movedWire(c.p, carried(a, g)), known, nullptr, 0); }

inline Solid turnedTool(const Solid& S, int face, const P3& p, const Path& profile, const P3& base, const P3& axis, const HoleWant& w = {}) {
  if (!(norm(axis) > 0)) throw FastError("input", "a direction is missing"); double t = 0; const fsweep::Clean c = fsweep::clean(profile, "the profile", false, t); const double size = fhole::sizeOf(S); const P3 z = unit(axis); Path q = c.p; double reach = 0; for (const Strand& s : q) for (int i = 0; i <= 32; ++i) { const P3 x = s.c.eval(s.t0 + (s.t1 - s.t0) * i / 32) - base; reach = std::max(reach, norm(x - z * dot(x, z))); }
  const Frame f = fhole::frame(S, face, p, w); const double up = fhole::above(S, face, f, reach, size), near = 1e-7 * wireBox(q).size(); if (!c.closed) { P3 a = fsweep::first(q[0]), b = fsweep::last(q.back()); if (dot(a - b, z) > 0) { q = fsweep::backwards(q); std::swap(a, b); }  // (from below upwards)
    auto foot = [&](const P3& x) { return base + z * dot(x - base, z); }; Path r; if (dist(a, foot(a)) > near) r = linePath({foot(a), a}); r.insert(r.end(), q.begin(), q.end()); const double h = std::max(dot(b - base, z), up); if (dist(b, foot(b)) > near) { const P3 top = b + z * (h - dot(b - base, z)); if (dist(top, b) > near) r.push_back(linePath({b, top})[0]); r.push_back(linePath({top, foot(top)})[0]); } q = r; }
  const Solid T = fastRevolve(q, base, z); Frame a = frameZ(base, z), g = f; return moved(T, carried(a, g)); }

inline Solid wayTool(const Solid& S, const Path& outline, const P3& way, double depth = 0, bool both = false) {
  double t = 0; const fsweep::Clean c = fsweep::clean(outline, "the outline", false, t); if (!c.closed) throw FastError("input", "the outline of a hole has to be closed"); plainOutline(c.p); const Box b = measureSolid(S, false).box, o = wireBox(c.p); const P3 mid = (b.lo + b.hi) * 0.5, at = (o.lo + o.hi) * 0.5; P3 n = way; if (!(norm(n) > 0)) { const fsweep::Plane q = fsweep::planeOf(c); if (!q.is) throw FastError("input", "the outline of a hole has to be flat"); n = q.n; if (dot(n, mid - at) < 0) n = n * -1; } n = unit(n); if (!std::isfinite(depth) || depth < 0) throw FastError("input", "a depth is missing");
  const double far = depth > 0 ? depth : 1.05 * (b.size() + o.size() + dist(mid, at)); Path p = c.p; if (both || !(depth > 0)) { Frame m; m.o = n * -far; p = movedWire(p, m); } const std::vector<Solid> l = extrudeCurves({p}, linePath({P3{}, n * (both || !(depth > 0) ? 2 * far : far)})); if (l.size() != 1) throw FastError("input", "one closed flat curve is expected"); return l[0]; }
inline Solid alongTool(const Solid&, const Path& outline, const Path& way) { double t = 0; const fsweep::Clean c = fsweep::clean(outline, "the outline", false, t); if (!c.closed) throw FastError("input", "the outline of a hole has to be closed"); plainOutline(c.p); const std::vector<Solid> l = extrudeCurves({c.p}, way); if (l.size() != 1) throw FastError("input", "one closed flat curve is expected"); return l[0]; }

inline std::vector<Solid> cutHoles(const Solid& S, const std::vector<Solid>& tools, HoleReport* rep = nullptr) {
  if (tools.empty()) throw FastError("input", "no hole is asked for"); ManyOptions o; o.bo.merge = 1; const double was = fastVolume(S); for (const Solid& t : tools) { double in = 0; for (const Solid& s : commonMany({S, t}, o).s) in += fastVolume(s); if (!(in > 1e-9 * fastVolume(t))) throw FastError("miss", "a hole takes nothing off"); }
  Many m = subtractMany(S, tools, o); std::vector<Solid> r; double is = 0; for (Solid& s : m.s) for (Solid& x : asSolids(s)) { is += fastVolume(x); r.push_back(std::move(x)); } if (r.empty()) throw FastError("empty", "nothing is left"); if (rep) { rep->solids = (int)r.size(); rep->taken = was - is; } return r; }

}  // namespace fb
