// fast/fb_slab.hpp — a curve given a width: flat, thick, or along a curve in space (Rhino: Slab, Ribbon, RibbonOffset).
//
//   slabs(path, d, h, options, both)       the band between a flat curve and the same moved sideways by d (offsetWire: d > 0 to its left; both: to both sides), h high along
//                                          its normal (h < 0: the other way). Solids
//   ribbons(path, d, options, both)        that band alone, flat sheets
//   ribbonAlong(path, d, up)               a band of the width d beside any curve, everywhere square to `up` and to the way the curve runs seen along it; at corners cut to
//                                          the mitre. Refused as a sweep is: radius (the curve bends more tightly than d), rails (it runs along up). tilt: the band
//                                          leans up by that angle (radians, less than a right angle)
//   ribbonRounded(path, d, up, tilt, r)    the same with round corners (Rhino: RibbonOffset): round the corner itself where the outer border opens, and with the radius r where
//                                          it folds (r 0: sharp there; that only where both sides come out equally high: height)
//   ribbonOne(path, d, up, tilt, r, n, tol, &off)   the same laid anew, one face for each stretch of the curve without a corner, straight across and of degree 3 along: with n control points along it (evenly
//                                          spaced knots), or n = 0: as few as it takes to stay within tol of both borders. What goes round a corner is as before. off: how far the borders are from those of ribbonRounded at most
// A closed curve that somewhere goes out and home the same way (a spike) has a band to both sides, but to one side it is refused: doubled.
// An open curve closes its band straight across at both ends, a closed one encloses it with its copy.
#pragma once
#include "fb_extrude.hpp"
#include "fb_local.hpp"
#include "fb_offset.hpp"
#include "fb_outline.hpp"
#include "fb_rework.hpp"
#include "fb_sew.hpp"
#include "fb_wire_offset.hpp"
#include "fb_sweep.hpp"

namespace fb {

// the closed outlines of the band beside a curve
inline std::vector<Path> bandOf(const Path& path, double d, const WireOffsetOptions& o = {}, bool both = false) {
  const Path w = plainWire(path); if (wireClosed(w)) { std::vector<Path> r = offsetWire(w, d, o); if (both) { const std::vector<Path> b = offsetWire(w, -d, o); r.insert(r.end(), b.begin(), b.end()); }
    // beside a spike the moved curve leaves open pieces on the side where the spike does not stand. They bound nothing: extruded they would be walls standing alone. One is left out only
    // if it is shown to be needless: every place of it lies on a closed outline too (the other side's), or nearer to the curve than the band is wide
    std::vector<Path> l, loose; for (Path& q : r) (wireClosed(q) ? l : loose).push_back(std::move(q)); if (!loose.empty()) { if (!both) plainOutline(w, 0, "doubled"); const double tol = 1e-5 * (wireBox(w).size() + std::fabs(d)); for (const Path& q : loose) for (int i = 0; i <= 64 * (int)q.size(); ++i) { const P3 p = wireAt(q, i / 64.0); double e; wireFoot(w, p, &e); bool good = e < std::fabs(d) - tol; for (size_t k = 0; k < l.size() && !good; ++k) { wireFoot(l[k], p, &e); good = e <= tol; } if (!good) throw FastError("check", "a border of the band does not close"); } }
    if (!both) l.push_back(w); return l; }
  return {cappedOffset(w, d, o, both, false)}; }

inline std::vector<Solid> ribbons(const Path& path, double d, const WireOffsetOptions& o = {}, bool both = false) { const std::vector<Path> l = bandOf(path, d, o, both); CapOptions c; c.tol = 1e-5 * (wireBox(path).size() + std::fabs(d)); return planarSheets(l, c); }
inline std::vector<Solid> slabs(const Path& path, double d, double h, const WireOffsetOptions& o = {}, bool both = false) {
  if (!(std::fabs(h) > 0) || !std::isfinite(h)) throw FastError("input", "a height is missing"); const P3 n = wireNormal(plainWire(path), o.up), a = fsweep::first(path[0]); ExtrudeOptions e; e.tol = 1e-5 * (wireBox(path).size() + std::fabs(d)); return extrudeCurves(bandOf(path, d, o, both), linePath({a, a + n * h}), e); }

inline Solid ribbonAlong(const Path& path, double d, const P3& up = {0, 0, 1}, double tilt = 0) {
  if (d == 0 || !std::isfinite(d) || !(norm(up) > 0)) throw FastError("input", "a width is missing"); if (!(std::fabs(tilt) < 0.49 * PI)) throw FastError("input", "the band leans too far"); Path w = plainWire(path); const P3 z = unit(up);
  // the section stands square to the curve; on a closed one in the middle of a piece, where there is no corner
  if (wireClosed(w)) w = wirePart(w, 0.5, 0.5); const P3 q = fsweep::first(w[0]), x = cross(z, unit(fsweep::way(w[0], false))); if (!(norm(x) > 1e-3)) throw FastError("rails", "the curve runs along the upward direction"); SweepOptions o; o.up = z; return fastSweep1(w, linePath({q, q + unit(x) * (d * std::cos(tilt)) + z * (std::fabs(d) * std::sin(tilt))}), o, nullptr, 0); }

namespace fslab {
// one smooth piece of the curve, and the outer border beside it: seen along z it lies d cos(tilt) to its left
struct Beside { Strand s; P3 z; double d, high;
  void at(double x, P3& p, P3& t, P3& q) const { const fsweep::Jet j = fsweep::jet(s.c, s.rev ? s.t1 - x * (s.t1 - s.t0) : s.t0 + x * (s.t1 - s.t0)); p = j.p; t = j.d * ((s.rev ? -1 : 1) * (s.t1 - s.t0)); q = rail(x, d); }
  P3 rail(double x, double w) const { const fsweep::Jet j = fsweep::jet(s.c, s.rev ? s.t1 - x * (s.t1 - s.t0) : s.t0 + x * (s.t1 - s.t0)); const P3 t = j.d * (s.rev ? -1 : 1), c = cross(z, t); if (!(norm(c) > 1e-3 * norm(t))) throw FastError("rails", "the curve runs along the upward direction"); return j.p + unit(c) * w + z * high; }
  P3 plan(double x, double w) const { const P3 q = rail(x, w); return q - z * dot(q, z); }
  P3 along(double x) const { const double h = 1e-5, a = std::max(0.0, x - h), b = std::min(1.0, x + h); return (rail(b, d) - rail(a, d)) * (1 / (b - a)); } };
struct RibbonFit { int n = 0; double tol = 0; double* off = nullptr; };
// a surface straight across between two rows of places that belong together (p0, q0, p1, q1, ...), of degree 3 along them
inline Surf laid(const std::vector<P3>& pq, bool shut, const RibbonFit& f) {
  std::vector<double> x{0}; std::vector<P3> all{pq[0], pq[1]}; for (size_t i = 2; i + 1 < pq.size(); i += 2) { const double h = 0.5 * (dist(pq[i], all[all.size() - 2]) + dist(pq[i + 1], all.back())); if (!(h > 0)) continue; x.push_back(x.back() + h); all.push_back(pq[i]); all.push_back(pq[i + 1]); } const double L = x.back(); if (!(L > 0) || x.size() < 8) throw FastError("input", "a curve of no length"); for (double& v : x) v /= L; double worst = 0;
  auto fit = [&](const nurbs::Space& s, std::vector<double>& far) { const Knots k = nurbs::knotsOf(s); std::vector<double> y; std::vector<P3> q; for (size_t i = 0; i + 1 < s.t.size(); ++i) for (int j = 0; j < 8; ++j) y.push_back(s.t[i] + (s.t[i + 1] - s.t[i]) * j / 8); if (!shut) y.push_back(1);
    for (double v : y) { const size_t i = std::min(x.size() - 2, (size_t)std::max<long long>(0, std::upper_bound(x.begin(), x.end(), v) - x.begin() - 1)); const double g = (v - x[i]) / (x[i + 1] - x[i]); for (size_t c = 0; c < 2; ++c) q.push_back(all[2 * i + c] * (1 - g) + all[2 * i + 2 + c] * g); } const nurbs::Net m = leastFit(k, y, q, 2, shut);
    Surf S; S.kind = Surf::BSpline; S.ku = m.k; S.kv.deg = 1; S.kv.t = {0, 0, 1, 1}; for (int i = 0; i < m.rows(); ++i) for (int j = 0; j < 2; ++j) { const auto& h = m.c[(size_t)(i * 2 + j)]; S.cp.push_back({h[0], h[1], h[2]}); } S.closedU = shut; worst = 0; far.assign(s.t.size() - 1, 0.0); size_t at = 0; for (size_t i = 0; i < x.size(); ++i) { while (at + 2 < s.t.size() && x[i] >= s.t[at + 1]) ++at; for (int j = 0; j < 2; ++j) { const double e = dist(S.eval(x[i], j), all[2 * i + (size_t)j]); worst = std::max(worst, e); far[at] = std::max(far[at], e); } } return S; };
  Surf S; std::vector<double> far; nurbs::Space s; s.deg = 3; s.round = shut; const int spans = f.n ? (shut ? f.n : f.n - 3) : 4; for (int i = 0; i <= spans; ++i) { s.t.push_back((double)i / spans); s.m.push_back(1); }
  for (int it = 0;; ++it) { S = fit(s, far); if (f.n) break; nurbs::Space z = s; z.t.clear(); z.m.clear(); bool more = false; for (size_t i = 0; i + 1 < s.t.size(); ++i) { z.t.push_back(s.t[i]); z.m.push_back(1); if (far[i] > f.tol) { z.t.push_back(0.5 * (s.t[i] + s.t[i + 1])); z.m.push_back(1); more = true; } } z.t.push_back(1); z.m.push_back(1); if (!more) break; if (it > 20 || z.t.size() > 1200) throw FastError("budget", "more than a thousand pieces are needed for this tolerance"); s = z; }
  if (f.off) *f.off = std::max(*f.off, worst); if (foldsBack(S)) throw FastError("fold", "laid anew with so few points the band turns over"); return S; }
}  // namespace fslab
inline Solid ribbonRounded(const Path& path, double width, const P3& up = {0, 0, 1}, double tilt = 0, double r = 0, double tol = 0, const fslab::RibbonFit* fit = nullptr) {
  using namespace fslab; if (width == 0 || !std::isfinite(width) || !(norm(up) > 0) || !(r >= 0)) throw FastError("input", "a width is missing"); if (!(std::fabs(tilt) < 0.49 * PI)) throw FastError("input", "the band leans too far"); double t0 = 0; const fsweep::Clean c = fsweep::clean(plainWire(path), "the curve", true, t0); const Path& w = c.p; const size_t n = w.size(); const double size = wireBox(w).size() + std::fabs(width), eps = tol > 0 ? tol : 1e-7 * size, d = width * std::cos(tilt), sg = d < 0 ? -1 : 1; const P3 z = unit(up); std::vector<Beside> B; for (const Strand& s : w) B.push_back({s, z, d, std::fabs(width) * std::sin(tilt)});
  std::vector<double> from(n, 0), to(n, 1); std::vector<Solid> l; const size_t joints = c.closed ? n : n - 1; struct Corner { int kind = 0; double s = 1, t = 0; P3 mid; }; std::vector<Corner> K(n); auto flat = [&](const P3& p) { return p - z * dot(p, z); };
  for (size_t i = 0; i < joints; ++i) { const size_t j = (i + 1) % n; P3 p, a, b, q; B[i].at(1, p, a, q); B[j].at(0, p, b, q); const P3 u = unit(flat(a)), v = unit(flat(b)); const double turn = std::atan2(dot(cross(u, v), z), dot(u, v)); Corner& k = K[i]; if (std::fabs(turn) < 1e-6) continue; if (std::fabs(turn) > PI - 1e-3) throw FastError("corner", "the curve turns back on itself"); if (turn * sg < 0) { k.kind = 1; continue; }
    // the middle of the round: as far from both pieces, seen from above, as d and r together
    k.kind = 2; const double m = d + sg * r; double x = 1, y = 0; const double reach = std::fabs(m) * std::tan(0.5 * std::fabs(turn)); x = std::max(0.0, 1 - reach / std::max(norm(flat(a)), 1e-300)); y = std::min(1.0, reach / std::max(norm(flat(b)), 1e-300)); bool good = false; for (int it = 0; it < 60; ++it) { const P3 e = B[i].plan(x, m) - B[j].plan(y, m); const double h = 1e-6; const double hx = x > 0.5 ? -h : h, hy = y > 0.5 ? -h : h; const P3 dx = (B[i].plan(x + hx, m) - B[i].plan(x, m)) * (1 / hx), dy = (B[j].plan(y + hy, m) - B[j].plan(y, m)) * (-1 / hy); if (norm(e) <= 1e-11 * size) { good = true; break; } const P3 q1 = u, q2 = cross(z, u); const double a11 = dot(dx, q1), a12 = dot(dy, q1), a21 = dot(dx, q2), a22 = dot(dy, q2), D = a11 * a22 - a12 * a21, b1 = -dot(e, q1), b2 = -dot(e, q2); if (!(std::fabs(D) > 0)) break; x = std::min(1.0, std::max(0.0, x + (b1 * a22 - a12 * b2) / D)); y = std::min(1.0, std::max(0.0, y + (a11 * b2 - a21 * b1) / D)); }
    if (!good || x <= 0 || y >= 1) throw FastError("radius", "the corner has no room for a band this wide"); k.s = x; k.t = y; k.mid = B[i].plan(x, m); to[i] = x; from[j] = y; }
  for (size_t i = 0; i < n; ++i) for (int k = 0; k <= 64; ++k) { const double x = from[i] + (to[i] - from[i]) * k / 64; P3 p, t, q; B[i].at(x, p, t, q); if (to[i] > from[i] && !(dot(flat(B[i].along(x)), flat(t)) > 1e-6 * dot(flat(t), flat(t)))) throw FastError("radius", "the curve bends more tightly than the band is wide"); }
  // nowhere may the outer border come nearer to another part of the curve, seen along z, than it is wide
  auto reach = [&](const P3& q) { double best = 1e300; for (const Beside& X : B) { const int m = X.s.c.kind == Curve::Line ? 4 : 48; int at = 0; double low = 1e300; for (int k = 0; k <= m; ++k) { const double e = dist(X.plan((double)k / m, 0) - z * dot(X.plan((double)k / m, 0), z), q); if (e < low) { low = e; at = k; } } double a = std::max(0, at - 1) / (double)m, b = std::min(m, at + 1) / (double)m; for (int it = 0; it < 60; ++it) { const double x1 = a + (b - a) / 3, x2 = b - (b - a) / 3; (dist(X.plan(x1, 0), q) < dist(X.plan(x2, 0), q) ? b : a) = dist(X.plan(x1, 0), q) < dist(X.plan(x2, 0), q) ? x2 : x1; } best = std::min({best, low, dist(X.plan(0.5 * (a + b), 0), q)}); } return best; };
  for (size_t i = 0; i < n; ++i) for (int k = 0; k <= 24; ++k) if (to[i] > from[i] && reach(B[i].plan(from[i] + (to[i] - from[i]) * k / 24, d)) < std::fabs(d) - 1e-5 * size) throw FastError("cross", "the band would lie over itself");
  auto put = [&](const std::function<void(double, P3&, P3&)>& at, bool round = false) { l.push_back(naturalSheet(foff::ruled(at, round, eps), 0, 1, 0, 1)); };
  if (fit) {  // laid anew: what hangs together without a corner is one face
    for (size_t i = 0; i < n; ++i) if (!(to[i] - from[i] > 1e-9)) throw FastError("radius", "a piece of the curve is too short for a band this wide"); size_t at0 = 0; if (c.closed) { while (at0 < n && K[(at0 + n - 1) % n].kind == 0) ++at0; } const bool shut = c.closed && at0 == n; if (shut) at0 = 0; if (fit->off) *fit->off = 0;
    for (size_t g = 0; g < n;) { std::vector<P3> pq; size_t h = g; for (;; ++h) { const size_t i = (at0 + h) % n; for (int k = h == g ? 0 : 1; k <= 1500; ++k) { P3 p, t, q; B[i].at(from[i] + (to[i] - from[i]) * k / 1500, p, t, q); pq.push_back(p); pq.push_back(q); } if (h + 1 >= n || (!c.closed && i + 1 == n) || K[i].kind) break; } l.push_back(sheetOf(laid(pq, shut, *fit))); g = h + 1; } }
  else for (size_t i = 0; i < n; ++i) { if (!(to[i] - from[i] > 1e-9)) throw FastError("radius", "a piece of the curve is too short for a band this wide"); 
    const double a = from[i], b = to[i]; const bool round = c.closed && n == 1 && K[0].kind == 0;
    // (what winds on and on: a face for about every turn)
    double wound = 0; P3 last; for (int k = 0; k <= 400; ++k) { P3 p, t, q; B[i].at(a + (b - a) * k / 400, p, t, q); t = unit(t); if (k) wound += fsweep::angle(last, t); last = t; } const int parts = wound > 2.2 * PI ? (int)std::ceil(wound / TWO_PI) : 1; for (int m = 0; m < parts; ++m) { const double a1 = a + (b - a) * m / parts, b1 = a + (b - a) * (m + 1) / parts; put([&, a1, b1, i](double k, P3& p, P3& q) { P3 t; B[i].at(a1 + (b1 - a1) * k, p, t, q); }, round && parts == 1); } }
  for (size_t i = 0; i < joints; ++i) { const size_t j = (i + 1) % n; const Corner& k = K[i]; if (!k.kind) continue; P3 p, t, q0, q1; if (k.kind == 1) {  // it opens: a part of a cone about the corner
        B[i].at(1, p, t, q0); P3 p2; B[j].at(0, p2, t, q1); Frame f; f.o = p + z * dot(q0 - p, z); f.x = unit(q0 - f.o); f.z = z * -sg; f.y = cross(f.z, f.x); const P3 e = f.local(q1); double th = std::atan2(e.y, e.x); if (th < 0) th += TWO_PI; ExtrudeOptions o; o.lids = false; const Path arc{strandOf(circleCurve(f, std::fabs(d)), 0, th)}; if (std::fabs(dot(f.o - p, z)) <= 1e-9 * size) { Path x = arc; x.push_back(linePath({fsweep::last(arc[0]), p})[0]); x.push_back(linePath({p, fsweep::first(arc[0])})[0]); l.push_back(planarSheets({x})[0]); } else for (Solid& s : extrudeCurvesTo({arc}, p, o)) l.push_back(std::move(s)); continue; }
    // it folds: from the curve to the round of the border, in two halves; the height goes over evenly, as steep at its ends as the border there
    P3 ta, tb; B[i].at(k.s, p, ta, q0); B[j].at(k.t, p, tb, q1); const double h0 = dot(q0, z), h1 = dot(q1, z); if (r == 0) { if (std::fabs(h0 - h1) > 1e-6 * size) throw FastError("height", "the two sides of a sharp corner come out at different heights: it needs a radius"); }
    const P3 e0 = unit(flat(q0) - k.mid), e1 = unit(flat(q1) - k.mid); double th = 0, s0 = 0, s1 = 0; if (r > 0) { th = std::atan2(dot(cross(e0, e1), z), dot(e0, e1)); const P3 ra = B[i].along(k.s), rb = B[j].along(k.t); const double len = std::fabs(th) * r; s0 = dot(ra, z) / norm(flat(ra)) * len; s1 = dot(rb, z) / norm(flat(rb)) * len; } auto arc = [&, th, s0, s1](double x) { if (r == 0) return q0; const double c1 = std::cos(th * x), sn = std::sin(th * x), y = x * x; const double h = h0 * (1 - 3 * y + 2 * y * x) + s0 * (x - 2 * y + y * x) + h1 * (3 * y - 2 * y * x) + s1 * (y * x - y); return k.mid + (e0 * c1 + cross(z, e0) * sn) * r + z * h; };
    for (int half = 0; half < 2; ++half) { const Beside& X = B[half ? j : i]; if (r == 0) { const double a = half ? 0 : k.s, b = half ? k.t : 1; if (!(b - a > 1e-9)) continue; ExtrudeOptions o; o.lids = false; const Strand& s = X.s; Strand g = s; const double u0 = s.rev ? s.t1 - b * (s.t1 - s.t0) : s.t0 + a * (s.t1 - s.t0), u1 = s.rev ? s.t1 - a * (s.t1 - s.t0) : s.t0 + b * (s.t1 - s.t0); g.t0 = u0; g.t1 = u1; const P3 tip = q0; for (Solid& y : extrudeCurvesTo({{g}}, tip, o)) l.push_back(std::move(y)); continue; }
      put([&, half](double x, P3& a, P3& b) { P3 t, q; X.at(half ? k.t * x : k.s + (1 - k.s) * x, a, t, q); b = arc(half ? 0.5 + 0.5 * x : 0.5 * x); }); } }
  if (l.size() > 1) { SewOptions o; o.tol = std::max(20 * eps, 2e-6 * size); l = joinSheets(l, o); } if (l.size() != 1) throw FastError("check", "the parts of the band do not hang together");
  if (fit) { if (runsThroughItself(l[0])) throw FastError("cross", "laid anew the band runs through itself"); return l[0]; }
  // what is flat is a plane, and one with the flat parts beside it
  for (Face& F : l[0].f) { if (F.s.kind != Surf::BSpline) continue; const P3 o = F.s.cp[0], m = F.s.normal(0.5 * (F.s.ku.lo() + F.s.ku.hi()), 0.5 * (F.s.kv.lo() + F.s.kv.hi())); bool even = true; for (const P3& p : F.s.cp) even = even && std::fabs(dot(p - o, m)) <= 0.1 * eps; if (!even) continue; Surf s; s.f = frameZ(o, m); F.s = s; } mergeFaces(l[0], 20 * eps, true); return l[0]; }

inline Solid ribbonOne(const Path& path, double width, const P3& up, double tilt, double r, int n, double tol, double* off = nullptr) {
  if (n < 0 || n > 2000 || (n && n < 4) || (!n && !(tol > 0))) throw FastError("input", "four points at least, or a tolerance"); fslab::RibbonFit f; f.n = n; f.tol = tol; f.off = off; return ribbonRounded(path, width, up, tilt, r, 0, &f); }

}  // namespace fb
