// fb_upto.hpp - curves and faces extruded as far as another thing (Rhino: ExtrudeCrv and ExtrudeSrf, ToBoundary).
//
//   extrudeCurvesUpTo(curves, z, T, options)   along z till they meet T, a solid or a sheet, which stays as it is. Closed flat curves with lids: solids that end on T, those inside others are holes
//                                              (planarSheets); the others, or all without lids: walls whose border lies on T, a sheet for each curve. No depth has to be known
//   extrudeSheetUpTo(S, z, T, options)         the same for a flat or bent sheet
//
// way: 1 along z, -1 against it, 0 where T is. What starts inside a solid ends on its inside.
// Refused (FastError): input; short: T does not lie before all of it, or it runs past T; both: T lies on both sides (way tells); across: T runs through what is extruded; and what the extrusion
// (along, cross, touch) and the cutting refuse.
#pragma once
#include "fb_boss.hpp"
#include "fb_extrude.hpp"

namespace fb {

struct UpToOptions { int way = 0; bool lids = true; double tol = 0; };

namespace fupto {
// how far a point is from the faces. (farFrom takes the other half of a cone, past its tip, for a part of the face)
inline double away(const Solid& S, const P3& p) {
  double best = 1e300; for (size_t f = 0; f < S.f.size(); ++f) { const Face& F = S.f[f]; const UV q = F.s.nearest(p); const P3 x = F.s.eval(q.u, q.v); const double d = dist(x, p); if (d >= best) continue; bool on = true;
    if (F.s.kind == Surf::Cone) { const double tip = -F.s.r / std::tan(F.s.r2); double v = tip; for (const Ring& r : F.rings) for (const Half& h : r.h) { const double w = F.s.nearest(ftidy::along(S.e[(size_t)h.e], 0.5)).v; if (std::fabs(w - tip) > std::fabs(v - tip)) v = w; } on = (q.v - tip) * (v - tip) >= 0; }
    if (on && faceDomain(S, (int)f).where(x, S.tol) >= 0) { best = d; continue; }
    for (const Ring& r : F.rings) { if (r.pole >= 0) best = std::min(best, dist(S.v[(size_t)r.pole].p, p)); for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; double w; closestOnCurve(e.c, e.t0, e.t1, p, &w); best = std::min(best, w); } } }
  return best; }

// at: places of what is extruded. on(p): how far p is from it. column(h): it, h far along z
inline Solid ended(const Solid& T, const std::function<Solid(double)>& column, const std::vector<P3>& at, const std::function<double(const P3&)>& on, const P3& z, double deep, double size, bool full, bool inside) {
  const double tiny = 1e-6 * size; const Box t = fmeet::boxOfAll(T); double most = 0; for (const P3& p : at) for (int i = 0; i < 8; ++i) most = std::max(most, dot(P3{i & 1 ? t.hi.x : t.lo.x, i & 2 ? t.hi.y : t.lo.y, i & 4 ? t.hi.z : t.lo.z} - p, z)); most += 0.0137 * size; double last = 0;
  for (double k : {1.07, 1.53, 2.9, 0.0}) { const double h = k > 0 ? std::min(deep * k + 0.0137 * size, most) : most; if (h <= last * (1 + 1e-9)) continue; last = h; const Solid C = column(h); std::vector<Solid> l;
    if (!full) { try { l = splitSheet(C, {T}); } catch (const FastError& e) { if (e.kind != "miss") throw; continue; } } else if (fmom::shut(T)) l = asSolids(fastBoolean(C, T, inside ? Op::Intersection : Op::Difference)); else for (SplitPart& p : fastSplit(C, T)) l.push_back(std::move(p.s));
    int got = -1; for (size_t i = 0; i < l.size(); ++i) { double off = 0; for (const P3& p : at) off = std::max(off, away(l[i], p)); if (off <= 10 * tiny) { if (got >= 0) throw FastError("across", "what is extruded belongs to two pieces"); got = (int)i; } } if (got < 0) throw FastError("across", "the other thing runs through what is extruded");
    // nothing of it may be left of the far end
    Solid& L = l[(size_t)got]; bool past = false; auto end = [&](const P3& p) { return on(p - z * h) <= 10 * tiny; }; for (const Edge& e : L.e) for (double q : {0.0, 0.31, 0.5, 0.83, 1.0}) past = past || end(ftidy::along(e, q)); if (past) continue;
    std::string why; CheckOptions c; c.sheet = !full; if (!fastCheck(L, &why, c)) throw FastError("check", why); if (full && !(fastVolume(L) > 0)) throw FastError("check", "what comes out holds nothing"); return std::move(L); }
  throw FastError("short", "the other thing does not end it everywhere: it runs past it"); }

// which way, how deep, inside or not
inline Solid aimed(const Solid& T, const std::function<Solid(const P3&)>& run, const std::vector<P3>& at, const std::function<double(const P3&)>& on, const P3& z0, int want, const Box& b, bool full) {
  if (T.f.empty()) throw FastError("input", "there is nothing to go up to"); if (!(norm(z0) > 0) || !std::isfinite(norm(z0))) throw FastError("input", "a direction is missing"); const double size = fboss::sizeOf(T, b), tiny = 1e-6 * size; const P3 z = unit(z0); bool inside = false;
  if (fmom::shut(T)) { FastInside in(T); int n = 0; for (const P3& p : at) { if (away(T, p) <= 10 * tiny) throw FastError("across", "what is extruded touches the other thing"); n += in(p); } if (n && n != (int)at.size()) throw FastError("across", "the other thing runs through what is extruded"); inside = n > 0; } else for (const P3& p : at) if (away(T, p) <= 10 * tiny) throw FastError("across", "what is extruded touches the other thing");
  double deep = 0; const int way = fboss::sideOf(T, at, z, want, tiny, deep); if (!way) throw FastError("short", "the other thing does not lie before all of it"); const P3 w = z * way; return ended(T, [&](double h) { return run(w * h); }, at, on, w, deep, size, full, inside); }
}  // namespace fupto

inline Solid extrudeSheetUpTo(const Solid& S, const P3& z, const Solid& T, const UpToOptions& o = {}) {
  if (S.f.empty()) throw FastError("input", "nothing is given"); std::vector<P3> at; for (const Edge& e : S.e) for (double q : {0.07, 0.31, 0.5, 0.83}) at.push_back(ftidy::along(e, q)); if (o.lids) for (int f = 0; f < (int)S.f.size(); ++f) for (const Spot& p : gridOn(S, f, 3, 3)) if (p.on) at.push_back(p.f.o);
  ExtrudeOptions x; x.lids = o.lids; x.tol = o.tol; return fupto::aimed(T, [&](const P3& w) { return extrudeSheet(S, linePath({{0, 0, 0}, w}), x); }, at, [&](const P3& p) { return fupto::away(S, p); }, z, o.way, fmeet::boxOfAll(S), o.lids); }

inline std::vector<Solid> extrudeCurvesUpTo(const std::vector<Path>& curves, const P3& z, const Solid& T, const UpToOptions& o = {}) {
  if (curves.empty()) throw FastError("input", "no curve is given"); std::vector<Path> flat, other; for (const Path& p : curves) { bool is = false; if (o.lids && wireClosed(p)) { CapOptions c; c.tol = o.tol; try { planarSheets({p}, c); is = true; } catch (const FastError& e) { if (e.kind != "flat") throw; } } (is ? flat : other).push_back(plainWire(p)); }
  std::vector<Solid> out; if (!flat.empty()) { CapOptions c; c.tol = o.tol; for (const Solid& s : planarSheets(flat, c)) out.push_back(extrudeSheetUpTo(s, z, T, o)); }
  for (const Path& p : other) { ExtrudeOptions x; x.lids = false; x.tol = o.tol; out.push_back(fupto::aimed(T, [&](const P3& w) { std::vector<Solid> l = extrudeCurves({p}, linePath({{0, 0, 0}, w}), x); if (l.size() != 1) throw FastError("check", "the walls do not hang together"); return l[0]; }, fboss::along(p, 24), [&](const P3& q) { return dist(q, wireAt(p, wireFoot(p, q))); }, z, o.way, wireBox(p), false)); }
  return out; }

}  // namespace fb
