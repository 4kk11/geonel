// fast/fb_wire_fillet.hpp — two flat curves joined by an arc or a straight cut, and every corner of one (Rhino: Fillet, Chamfer, FilletCorners).
//
//   filletWires(a, lastA, b, lastB, r, how, u, v)   both longer or cut back to where they meet beyond the places u and v (connectWires), and there an arc of the
//                                             radius r that touches both: {a up to the arc, the arc, b from it on}. a and b keep the way they ran; the arc runs from a to b
//   chamferWires(a, lastA, b, lastB, da, db, how, u, v)   the same with a straight piece between a place of the one that is da away from the corner, straight across, and one of
//                                             the other that is db away (as Rhino 8: tools/rhino/chamfer_ways.py). Where a curve is that far away more than once: the place nearest
//                                             to u (v) along the curve. 0: the corner itself; not both
//   filletAll(path, r)                        an arc at every corner, between pieces of any kind
// Refused: nomeet, flat (connectWires, offsetWire); radius: it does not fit on what is there (a chamfer: the curve is nowhere that far from the corner, or only at its other end); smooth: they go on in
// one another, there is no corner; places: a curve goes round the corner at the very distance of the chamfer, or two such places are as near to u: which is meant cannot be told.
//
// How. The middle of the arc is r away from both: where the two, moved sideways by r into the corner, meet (offsetWire); then Newton on the curves
// themselves. Of several the one nearest to the corner.
#pragma once
#include "fb_wire_extend.hpp"
#include "fb_wire_offset.hpp"

namespace fb {

namespace fwfil {
struct Arc3 { double u = 0, v = 0; Strand arc; };                                           // where it touches a and b, and itself
// a and b both end in one corner and run into it
inline Arc3 between(const Path& a, const Path& b, double r) {
  const double size = wireBox(a).size() + wireBox(b).size(); const P3 ta = unit(fsweep::way(a.back(), true)), tb = unit(fsweep::way(b.back(), true)); P3 n = cross(ta, tb); if (!(norm(n) > 1e-7)) throw FastError("smooth", "the two go on in one another"); n = unit(n);
  const P3 x0 = fsweep::last(a.back()); for (const Path* w : {&a, &b}) for (const Strand& s : *w) for (int i = 0; i <= 8; ++i) if (std::fabs(dot(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 8) - x0, n)) > 1e-5 * size) throw FastError("flat", "the two do not lie in one plane");
  // seen along n: b leaves the corner to the right of the way a runs into it, a to the left of that of b
  WireOffsetOptions o; o.up = n; const std::vector<Path> oa = [&] { try { return offsetWire(a, -r, o); } catch (const FastError& e) { if (e.kind == "empty") throw FastError("radius", "the radius does not fit"); throw; } }(), ob = [&] { try { return offsetWire(b, r, o); } catch (const FastError& e) { if (e.kind == "empty") throw FastError("radius", "the radius does not fit"); throw; } }();
  Arc3 best; double most = -1; const fwoff::Mover A{a, n, -r, 0, size}, B{b, n, r, 0, size}; const WireRuler ra(a); for (const Path& p : oa) for (const Path& q : ob) for (const WireCross& c : crossWires(p, q)) {
    double u = wireFoot(a, c.p), v = wireFoot(b, c.p); P3 x, y, s, t; double f = 1, g = 1; bool good = true; for (int it = 0; it < 30; ++it) { const size_t i = wirePiece(a, u), j = wirePiece(b, v); if (!A.at(a[i], u - (double)i, x, s, f) || !B.at(b[j], v - (double)j, y, t, g)) { good = false; break; } const P3 e = y - x; if (norm(e) <= 1e-15 * size) break; P3 da, db; wireAt(a, u, &da); wireAt(b, v, &db); const P3 k = s * (norm(da) * f), h = t * (norm(db) * g); const double D = dot(cross(k, h), n); if (!(std::fabs(D) > 1e-14 * norm(k) * norm(h))) break; const double du = dot(cross(e, h), n) / D, dv = dot(cross(e, k), n) / D; u = std::min((double)i + 1, std::max((double)i, u + du)); v = std::min((double)j + 1, std::max((double)j, v + dv)); if (std::fabs(du) + std::fabs(dv) < 1e-15) break; }
    if (!good) continue; const P3 m = (x + y) * 0.5, pa = wireAt(a, u), pb = wireAt(b, v); if (dist(x, y) > 1e-6 * size || std::fabs(dist(m, pa) - r) > 1e-6 * size || std::fabs(dist(m, pb) - r) > 1e-6 * size) continue; const double at = ra.upTo(u); if (at <= most) continue; Frame z; z.o = m; z.x = unit(pa - m); z.y = s - z.x * dot(s, z.x); if (!(norm(z.y) > 0.5)) continue; z.y = unit(z.y); z.z = cross(z.x, z.y); const P3 l = z.local(pb); double w = std::atan2(l.y, l.x); if (w <= 0) w += TWO_PI; if (w >= PI * (1 + 1e-9)) continue; most = at; best.u = u; best.v = v; best.arc = strandOf(circleCurve(z, r), 0, w); }
  if (most < 0) throw FastError("radius", "the radius does not fit"); if (!(best.u > 1e-12) || !(best.v > 1e-12)) throw FastError("radius", "the radius takes all of a curve"); return best; }
}  // namespace fwfil

inline std::array<Path, 3> filletWires(const Path& a, bool lastA, const Path& b, bool lastB, double r, How how, double u, double v) {
  if (!(r > 0)) throw FastError("input", "a rounding needs a radius"); const auto c = connectWires(a, lastA, b, lastB, how, u, v); const Path p = fext::turned(plainWire(c[0]), !lastA), q = fext::turned(plainWire(c[1]), !lastB); const fwfil::Arc3 x = fwfil::between(p, q, r); return {fext::turned(wirePart(p, 0, x.u), !lastA), Path{x.arc}, fext::turned(wirePart(q, 0, x.v), !lastB)}; }

namespace fwfil {
struct Reach { double u0, u1; };                                                            // from here to there (mostly one place) a path is as far away as asked for
// all places of a path that are d away from c. On a rational Bezier arc |p - c w|^2 - (d w)^2 is a polynomial of twice its degree: where all its coefficients have one sign there is no such place, where
// they change it once there is one, else both halves are looked at, down to where nothing is farther than tol from the distance: there it only touches it, or goes round c
inline std::vector<Reach> reaches(const Path& p, const P3& c, double d, double tol) {
  typedef std::vector<double> V; std::vector<Reach> r; auto at = [](V q, double x) { for (size_t n = q.size(); n > 1; --n) for (size_t i = 0; i + 1 < n; ++i) q[i] += (q[i + 1] - q[i]) * x; return q[0]; };
  for (size_t i = 0; i < p.size(); ++i) { std::vector<fwx::Arc> arcs; fwx::arcsOf(p[i], i, {}, arcs); for (const fwx::Arc& A : arcs) {
    const size_t n = A.h.size() - 1; std::vector<P3> h; double big = 0; for (const fwx::H& q : A.h) { h.push_back(q.p - c * q.w); big = std::max(big, q.w); }
    V g(2 * n + 1, 0.0), C(n + 1, 1.0); for (size_t k = 1; k <= n; ++k) C[k] = C[k - 1] * (double)(n + 1 - k) / (double)k; double all = 1;
    for (size_t k = 0; k <= 2 * n; ++k) { for (size_t j = k > n ? k - n : 0; j <= std::min(k, n); ++j) g[k] += C[j] * C[k - j] * (dot(h[j], h[k - j]) - d * d * A.h[j].w * A.h[k - j].w); g[k] /= all; all *= (double)(2 * n - k) / (double)(k + 1); }
    const double band = 2 * d * tol * big * big; auto put = [&](double x0, double x1) { const double u = wireShare(p[i], fwx::at(A, x0)), v = wireShare(p[i], fwx::at(A, x1)); r.push_back({(double)i + std::min(u, v), (double)i + std::max(u, v)}); };
    std::function<void(const V&, double, double, int)> look = [&](const V& q, double x0, double x1, int deep) {
      const double lo = *std::min_element(q.begin(), q.end()), hi = *std::max_element(q.begin(), q.end()); if (lo > band || hi < -band) return; if ((lo >= -band && hi <= band) || deep > 50) { put(x0, x1); return; }
      int turns = 0; double was = 0; for (double z : q) { if (z == 0) continue; if (was != 0 && (z > 0) != (was > 0)) ++turns; was = z; }
      if (turns == 1 && std::fabs(q.front()) > band && std::fabs(q.back()) > band) { double a = 0, b = 1; const bool up = q.back() > 0; for (int k = 0; k < 60; ++k) { const double m = 0.5 * (a + b); ((at(q, m) > 0) == up ? b : a) = m; } const double x = x0 + (x1 - x0) * 0.5 * (a + b); put(x, x); return; }
      V L(q.size()), R = q; for (size_t k = 0; k < q.size(); ++k) { L[k] = R[0]; for (size_t j = 0; j + 1 + k < q.size(); ++j) R[j] = 0.5 * (R[j] + R[j + 1]); }   // R[j] is left with the coefficients of the other half
      const double m = 0.5 * (x0 + x1); look(L, x0, m, deep + 1); look(R, m, x1, deep + 1); }; look(g, 0, 1, 0); } }
  return r; }

// a path up to where it is d away from its end, straight across; of several such places the one nearest to the length `picked`
inline Path upToReach(const Path& p, double d, double picked) {
  const WireRuler r(p); const double all = r.length(); if (p.size() == 1 && p[0].c.kind == Curve::Line) { if (d >= all * (1 - 1e-12)) throw FastError("radius", "the distance takes all of a curve"); return wirePart(p, 0, r.place(all - d)); }
  struct Spot { double s0, s1, u; }; std::vector<Spot> l, m; const P3 c = fsweep::last(p.back()); for (const Reach& x : reaches(p, c, d, 1e-12 * (wireBox(p).size() + norm(c)))) l.push_back({r.upTo(x.u0), r.upTo(x.u1), 0.5 * (x.u0 + x.u1)});
  if (l.empty()) throw FastError("radius", "the curve is nowhere that far from the corner"); std::sort(l.begin(), l.end(), [](const Spot& a, const Spot& b) { return a.s0 < b.s0; });
  for (const Spot& x : l) { if (m.empty() || x.s0 - m.back().s1 > 1e-7 * d) { m.push_back(x); continue; } m.back().s1 = std::max(m.back().s1, x.s1); m.back().u = r.place(0.5 * (m.back().s0 + m.back().s1)); }   // (halves side by side; the end of one piece and the start of the next)
  auto far = [&](const Spot& x) { return std::max({0.0, x.s0 - picked, picked - x.s1}); }; size_t best = 0; for (size_t i = 1; i < m.size(); ++i) if (far(m[i]) < far(m[best])) best = i;
  for (size_t i = 0; i < m.size(); ++i) if (i != best && far(m[i]) - far(m[best]) <= 1e-9 * all) throw FastError("places", "two places that far from the corner are as near to where the curve was chosen");
  if (m[best].s1 - m[best].s0 > 1e-2 * d) throw FastError("places", "the curve goes round the corner at that very distance"); if (!(m[best].s0 > 1e-12 * all)) throw FastError("radius", "the distance takes all of a curve"); return wirePart(p, 0, m[best].u); }
}  // namespace fwfil

inline std::array<Path, 3> chamferWires(const Path& a, bool lastA, const Path& b, bool lastB, double da, double db, How how, double u, double v) {
  if (!(da >= 0) || !(db >= 0) || !(da + db > 0)) throw FastError("input", "two distances are expected"); const auto c = connectWires(a, lastA, b, lastB, how, u, v); const Path p = fext::turned(plainWire(c[0]), !lastA), q = fext::turned(plainWire(c[1]), !lastB);
  auto picked = [](const Path& w, bool last, double x) { const WireRuler r(w); const double s = r.upTo(x); return last ? s : r.length() - s; };   // (measured from the end that stays: the other was made longer or cut)
  const Path x = da > 0 ? fwfil::upToReach(p, da, picked(a, lastA, u)) : p, y = db > 0 ? fwfil::upToReach(q, db, picked(b, lastB, v)) : q;
  const P3 s = fsweep::last(x.back()), t = fsweep::last(y.back()); if (!(dist(s, t) > 0)) throw FastError("smooth", "there is no corner"); return {fext::turned(x, !lastA), linePath({s, t}), fext::turned(y, !lastB)}; }

inline Path filletAll(const Path& path, double r) {
  if (!(r > 0)) throw FastError("input", "a rounding needs a radius"); double t0 = 0; const fsweep::Clean c = fsweep::clean(plainWire(path), "the curve", false, t0); Path w = c.p; const bool closed = c.closed; if (closed && w.size() == 1) { if (fsweep::angle(fsweep::way(w[0], true), fsweep::way(w[0], false)) > 1e-6) { const std::vector<Path> l = splitWire(w, {0.0, 0.5}); w = {l[0][0], l[1][0]}; } }
  // from corner to corner; what lies between goes on without one
  std::vector<Path> run; std::vector<char> corner; const size_t n = w.size(); auto turns = [&](size_t i) { const double a = fsweep::angle(fsweep::way(w[i], true), fsweep::way(w[(i + 1) % n], false)); if (a > PI - 1e-6) throw FastError("radius", "the path turns straight back"); return a > 1e-6; }; size_t s = 0; if (closed) { while (s < n && !turns((s + n - 1) % n)) ++s; if (s == n) throw FastError("input", "the path has no corner"); } Path one; for (size_t k = 0; k < n; ++k) { const size_t i = (s + k) % n; one.push_back(w[i]); if (k + 1 == n || turns(i)) { run.push_back(one); one.clear(); } } const size_t m = run.size(), joints = closed ? m : m - 1; if (!joints) throw FastError("input", "the path has no corner");
  std::vector<double> lo(m, 0), hi(m); std::vector<Strand> arc; for (size_t i = 0; i < m; ++i) hi[i] = (double)run[i].size();
  // (one run both of whose ends make the corner is looked at in halves)
  for (size_t i = 0; i < joints; ++i) { const size_t j = (i + 1) % m; const bool self = i == j; const double ha = self ? 0.5 * (double)run[i].size() : 0, hb = self ? ha : (double)run[j].size(); const Path a = wirePart(run[i], ha, (double)run[i].size()), b = fsweep::backwards(wirePart(run[j], 0, hb)); const fwfil::Arc3 x = fwfil::between(a, b, r); arc.push_back(x.arc); hi[i] = wireFoot(run[i], wireAt(a, x.u)); lo[j] = wireFoot(run[j], wireAt(b, x.v)); }
  Path out; for (size_t i = 0; i < m; ++i) { const double l = WireRuler(run[i]).upTo(hi[i]) - WireRuler(run[i]).upTo(lo[i]), e = 1e-9 * wireBox(w).size(); if (l < -e) throw FastError("radius", "the radius does not fit between two corners"); if (l > e) { const Path p = wirePart(run[i], lo[i], hi[i]); out.insert(out.end(), p.begin(), p.end()); } if (i < joints) out.push_back(arc[i]); } return out; }

}  // namespace fb
