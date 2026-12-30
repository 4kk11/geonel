// fast/fb_wire_offset.hpp — a flat curve moved sideways by one distance everywhere (Rhino: Offset, OffsetMultiple).
//
//   offsetWire(path, d, options)     d > 0: to the left of the way it runs, seen against the normal of its plane; d < 0: to the right. One curve,
//                                    or several where the way between two sides of it is narrower than 2 d. Refused ("empty"): nothing is that far away
//       corner   where the outside of a corner opens: Sharp (the two go on straight till they meet), Round (an arc), Chamfer (a straight line)
//       up       the normal, for a curve that lies in many planes (a straight line); else the plane is that of the curve, its normal upwards
//   wireSide(path, p, up)              the distance of a point from the curve, below 0 on its right: offsetWire by it goes through the point
//   wireNormal(path, up)             the normal used
//   cappedOffset(path, d, options, both, round)   an open curve and its copy as one closed outline
//
// How. Lines and circles move exactly. Any other curve is one cubic with two derivatives through points of the true offset, more of them until the
// distance to the old curve, measured between them, is right within tol (0: 1e-6 of the size). Where the curve bends more tightly than d the moved one would
// run backwards: such parts are nearer than d to the curve, so they are left out. All that is left is cut where it meets itself, and a part stays if it is
// nowhere nearer than d to the old curve: that is what an offset is. The parts run the old way, so they go on in one another by their ends.
#pragma once
#include "fb_nurbs.hpp"
#include "fb_wire_cells.hpp"

namespace fb {

enum class Corner { Sharp, Round, Chamfer };
struct WireOffsetOptions { double tol = 0; Corner corner = Corner::Sharp; P3 up{0, 0, 1}; };

inline P3 wireNormal(const Path& p, const P3& up = {0, 0, 1}) {
  // (a straight one lies in many planes: first that, or its rounding would choose one)
  const double size = wireBox(p).size(); std::vector<P3> q; for (const Strand& s : p) for (int i = 0; i <= 16; ++i) q.push_back(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 16)); P3 a; for (const P3& x : q) if (norm(x - q[0]) > norm(a)) a = x - q[0]; a = unit(a); double off = 0; for (const P3& x : q) off = std::max(off, norm(cross(x - q[0], a))); if (off > 1e-9 * size) { const P3 n = fwx::planeOfWires({p}, 1e-6 * size).z; return dot(n, up) < -1e-9 ? n * -1 : n; }
  const P3 t = unit(fsweep::last(p.back()) - fsweep::first(p[0])), n = up - t * dot(up, t); if (norm(n) > 1e-6 * norm(up)) return unit(n); return unit(cross(t, std::fabs(t.x) < 0.9 ? P3{1, 0, 0} : P3{0, 1, 0})); }

namespace fwoff {
struct Mover { const Path& w; P3 n; double d, tol, size;
  P3 left(const P3& t) const { return unit(cross(n, t)); }
  // a place of a strand as the path runs (x from 0 to 1): point, direction, 1 - bend x distance
  bool at(const Strand& s, double x, P3& p, P3& t, double& f) const { const fsweep::Jet j = fsweep::jet(s.c, wireLocal(s, x)); const double v = norm(j.d); if (!(v > 0)) return false; const P3 g = j.d * (s.rev ? -1 : 1); t = g * (1 / v); const P3 l = left(t); f = 1 - d * dot(j.dd, l) / (v * v); p = j.p + l * d; return true; }

  // a stretch of a strand that is no line and no circle, as one curve with two derivatives
  Path fitted(const Strand& s, const fwx::Near& near, double a, double b, bool round) const {
    std::vector<double> x; const int n0 = 8 + 4 * (int)std::ceil((s.c.kind == Curve::BSpline ? (double)(s.c.k.count() - s.c.k.deg) : 4.0) * (b - a)); for (int i = 0; i <= n0; ++i) x.push_back(a + (b - a) * i / n0);
    for (int turn = 0; turn < 16; ++turn) { std::vector<P3> p; std::vector<double> y; P3 q, t0, t1, t; double f, f0 = 1, f1 = 1; for (size_t i = 0; i < x.size(); ++i) { if (!at(s, x[i], q, t, f)) throw FastError("input", "the curve stops at a point"); if (i == 0) { t0 = t; f0 = f; } if (i + 1 == x.size()) { t1 = t; f1 = f; } if (!p.empty() && dist(q, p.back()) < 1e-9 * size) { if (i + 1 < x.size()) continue; if (p.size() > 1) { p.pop_back(); y.pop_back(); } } p.push_back(q); y.push_back(x[i]); } if (p.size() < 2 || dist(p[0], p.back()) + (double)p.size() * 1e-9 * size <= 3e-9 * size) return {}; (void)f0; (void)f1;
      Path r; if (round) { std::vector<P3> z(p.begin(), p.end() - 1); r = interpPath(z, true); } else r = interpPath(p, false, &t0, &t1); if (r[0].c.kind == Curve::Line) return r; std::vector<double> more; double u = r[0].c.k.lo(); bool good = true; for (size_t i = 0; i + 1 < y.size(); ++i) { const double h = dist(p[i], p[i + 1]); more.push_back(y[i]); double off = 0; for (double k : {0.3, 0.5, 0.7}) { double e; near.at(r[0].c.eval(u + k * h), &e); off = std::max(off, std::fabs(e - std::fabs(d))); }
        // (nearer than d: another part of the curve is close by there. Then only the place straight across tells)
        if (off > 0.5 * tol) { double best = 1e300; const P3 c = r[0].c.eval(u + 0.5 * h); P3 g; double lo = y[i], hi = y[i + 1]; for (int it = 0; it < 40; ++it) { const double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3; P3 q1, q2; at(s, m1, q1, g, f); at(s, m2, q2, g, f); if (dist(q1, c) < dist(q2, c)) hi = m2; else lo = m1; best = std::min({best, dist(q1, c), dist(q2, c)}); } if (best > 0.5 * tol) { more.push_back(0.5 * (y[i] + y[i + 1])); good = false; } } u += h; } more.push_back(y.back()); if (good) return r; x = more; if (x.size() > 20000) break; }
    throw FastError("budget", "the offset of this curve needs too many points"); }

  // one strand moved: the stretches where it does not run backwards
  std::vector<Path> strand(const Strand& s, bool round) const {
    if (s.c.kind == Curve::Line) { Strand q = s; P3 t = s.c.f.x * (s.rev ? -1 : 1); q.c.f.o = q.c.f.o + left(t) * d; return {{q}}; }
    if (s.c.kind == Curve::Circle) { const double turns = dot(s.c.f.z, n) * (s.rev ? -1 : 1) > 0 ? 1 : -1, r = s.c.r - turns * d; if (r <= tol) return {}; Strand q = s; q.c.r = q.c.r2 = r; return {{q}}; }
    // where 1 - bend x distance comes to nothing
    const double least = 1e-4; std::vector<double> x; std::vector<fwx::Arc> l; fwx::arcsOf(s, 0, {}, l); for (const auto& a : l) for (int k = 0; k <= 12; ++k) x.push_back(wireShare(s, a.a + (a.b - a.a) * k / 12)); std::sort(x.begin(), x.end()); x.erase(std::unique(x.begin(), x.end()), x.end()); auto f = [&](double u) { P3 p, t; double v; return at(s, u, p, t, v) ? v - least : -1.0; };
    const Path one{strandOf(s.c, s.t0, s.t1)}; const fwx::Near near(one);  // (asked again and again: its arcs once)
    std::vector<Path> r; double from = f(x[0]) > 0 ? x[0] : -1; bool whole = from >= 0; for (size_t i = 0; i + 1 < x.size(); ++i) { const double a = f(x[i]), b = f(x[i + 1]); if ((a > 0) == (b > 0)) continue; whole = false; double lo = x[i], hi = x[i + 1]; for (int it = 0; it < 60; ++it) { const double m = 0.5 * (lo + hi); ((f(m) > 0) == (a > 0) ? lo : hi) = m; } if (a > 0) { if (lo - from > 1e-9) { Path q = fitted(s, near, from, lo, false); if (!q.empty()) r.push_back(q); } from = -1; } else from = hi; }
    if (from >= 0 && x.back() - from > 1e-9) { Path q = fitted(s, near, from, x.back(), whole && round); if (!q.empty()) r.push_back(q); } return r; }
};
}  // namespace fwoff

inline double wireSide(const Path& path, const P3& p, const P3& up = {0, 0, 1}) {
  const Path w = plainWire(path); const P3 n = wireNormal(w, up); double d; const double u = wireFoot(w, p, &d), m = (double)w.size(); const P3 q = wireAt(w, u); P3 t; const double k = std::round(u); const bool closed = wireClosed(w); if (std::fabs(u - k) < 1e-9 && (closed || (k > 0 && k < m))) { const size_t i = (size_t)k % w.size(), j = (i + w.size() - 1) % w.size(); t = unit(fsweep::way(w[j], true)) + unit(fsweep::way(w[i], false)); } else wireAt(w, u, &t);
  return dot(cross(n, t), p - q) < 0 ? -d : d; }

inline std::vector<Path> offsetWire(const Path& path, double d, const WireOffsetOptions& o = {}) {
  if (path.empty()) throw FastError("input", "no curve is given"); if (!std::isfinite(d) || d == 0) throw FastError("input", "a distance is missing"); const P3 n = wireNormal(plainWire(path), o.up); double t0 = 0; const fsweep::Clean c = fsweep::clean(plainWire(path), "the curve", true, t0); const Path& w = c.p; const bool closed = c.closed; const double size = wireBox(w).size() + std::fabs(d), tol = o.tol > 0 ? o.tol : 1e-6 * size; const fwoff::Mover M{w, n, d, tol, size};
  // every strand, and at every corner that opens what goes between
  std::vector<Path> raw; std::vector<double> least; const size_t m = w.size(); auto end = [&](size_t i, bool last, P3& p, P3& t) { t = unit(fsweep::way(w[i], last)); p = (last ? fsweep::last(w[i]) : fsweep::first(w[i])) + M.left(t) * d; };
  for (size_t i = 0; i < m; ++i) { for (Path& q : M.strand(w[i], closed && m == 1 && fsweep::angle(fsweep::way(w[0], true), fsweep::way(w[0], false)) < 1e-6)) raw.push_back(std::move(q)); if (i + 1 == m && !closed) break; const size_t j = (i + 1) % m; P3 p, q, a, b; end(i, true, p, a); end(j, false, q, b); double turn = std::atan2(dot(cross(a, b), n), dot(a, b)); if (std::fabs(turn) > PI - 1e-6) turn = d > 0 ? -PI : PI; /* straight back: it opens on both sides, and the sign is but rounding */ if (dist(p, q) <= 1e-9 * size || turn * d > 0) continue; const double th = std::fabs(turn); const P3 at = fsweep::last(w[i]);
    if (o.corner == Corner::Chamfer) { least.resize(raw.size(), std::fabs(d)); raw.push_back(linePath({p, q})); least.push_back(std::fabs(d) * std::cos(0.5 * th)); continue; } if (o.corner == Corner::Sharp && th < PI - 0.05) { const double h = std::fabs(d) * std::tan(0.5 * th); raw.push_back(linePath({p, p + a * h, q})); continue; }
    Frame f; f.o = at; f.x = unit(p - at); f.z = n * (turn < 0 ? -1 : 1); f.y = cross(f.z, f.x); raw.push_back({strandOf(circleCurve(f, std::fabs(d)), 0, th)}); }
  if (raw.empty()) throw FastError("empty", "nothing is that far away on this side");
  least.resize(raw.size(), std::fabs(d));  // (a corner cut off passes it nearer than d)
  // cut everywhere
  const size_t k = raw.size(); std::vector<std::vector<double>> cut(k); std::vector<Box> bx; for (const Path& p : raw) { Box b; for (const Strand& s : p) { const Box x = curveBox(s.c, s.t0, s.t1); b.add(x.lo); b.add(x.hi); } b.grow(2 * tol); bx.push_back(b); } CrossOptions co; co.tol = tol;
  for (size_t i = 0; i < k; ++i) { if (raw[i][0].c.kind == Curve::BSpline) for (const WireCross& x : crossSelf(raw[i], co)) for (double u : {x.u0, x.u1, x.v0, x.v1}) cut[i].push_back(u); for (size_t j = i + 1; j < k; ++j) if (bx[i].meets(bx[j])) for (const WireCross& x : crossWires(raw[i], raw[j], co)) { cut[i].push_back(x.u0); cut[i].push_back(x.u1); cut[j].push_back(x.v0); cut[j].push_back(x.v1); } }
  struct Part { Path w; int a = -1, b = -1; bool used = false; }; std::vector<Part> parts; std::vector<P3> knot; const double near = 20 * tol; auto knotAt = [&](const P3& p) { int best = -1; double e = near; for (size_t i = 0; i < knot.size(); ++i) if (dist(knot[i], p) <= e) { e = dist(knot[i], p); best = (int)i; } if (best < 0) { knot.push_back(p); best = (int)knot.size() - 1; } return best; };
  const fwx::Near nw(w);  // the whole path, asked for each part: its arcs once
  // (a part kept that is nearer than d by more than `edge` between the places asked, or one left out that is so only in some places: it goes into the band
  // within d of the curve where it was not cut, through the other side of the band or round an end, as by a curve that crosses itself or winds in close)
  const double edge = 100 * tol; bool mixed = false;
  auto make = [&] { mixed = false; parts.clear(); knot.clear();
  for (size_t i = 0; i < k; ++i) for (Path& p : splitWire(raw[i], cut[i])) { double worst = 0; const double far = raw[i][0].c.kind == Curve::BSpline ? 4 * tol : 0.05 * tol; for (double f : {0.5, 0.21, 0.79, 0.35, 0.65, 0.08, 0.92}) { double e; nw.at(wireAt(p, f * (double)p.size()), &e); worst = std::max(worst, least[i] - e); if (worst > far) break; }if (!mixed) { int ns = 0; for (const Strand& s : p) ns += 8 + 2 * (s.c.kind == Curve::BSpline ? s.c.k.count() - s.c.k.deg : 0); bool in = false, out = false; for (int z = 1; z < ns && !mixed; ++z) { double e; nw.at(wireAt(p, (double)p.size() * z / ns), &e); (least[i] - e > edge ? in : out) = true; mixed = worst > far ? in && out : in; } }if (worst > far) continue; Part x; x.w = std::move(p); x.a = knotAt(fsweep::first(x.w[0])); x.b = knotAt(fsweep::last(x.w.back())); if (x.a == x.b && wireLength(x.w) <= 4 * near) continue; bool twice = false; for (const Part& y : parts) if (y.a == x.a && y.b == x.b) { bool on = true; for (double f : {0.3, 0.5, 0.7}) { double e; wireFoot(y.w, wireAt(x.w, f * (double)x.w.size()), &e); on = on && e <= 4 * tol; } twice = twice || on; } if (!twice) parts.push_back(std::move(x)); } };
  make();
  // then cut also where it goes into the band: the other side of it (the copy at -d), and the circles of radius d round the joints and ends; and again
  if (mixed) { const fwoff::Mover M2{w, n, -d, tol, size}; std::vector<Path> g; for (size_t i = 0; i < m; ++i) for (Path& q : M2.strand(w[i], false)) g.push_back(std::move(q));
    for (size_t i = 0; i <= m; ++i) { if (i == m && closed) break; const Strand& s = w[std::min(i, m - 1)]; const bool last = i == m; Frame f; f.o = last ? fsweep::last(s) : fsweep::first(s); f.z = n; f.x = M.left(unit(fsweep::way(s, last))); f.y = cross(f.z, f.x); g.push_back({strandOf(circleCurve(f, std::fabs(d)), 0, TWO_PI)}); }
    for (const Path& q : g) { Box b; for (const Strand& s : q) { const Box x = curveBox(s.c, s.t0, s.t1); b.add(x.lo); b.add(x.hi); } b.grow(2 * tol); for (size_t i = 0; i < k; ++i) if (bx[i].meets(b)) for (const WireCross& x : crossWires(raw[i], q, co)) { cut[i].push_back(x.u0); cut[i].push_back(x.u1); } }
    make(); }
  if (parts.empty()) throw FastError("empty", "nothing is that far away on this side");
  // behind a corner that all but goes straight on, the ends that ran past one another are hardly nearer than d: they lead nowhere, and another goes on from there
  for (bool more = true; more;) { more = false; std::vector<int> from(knot.size(), 0), to(knot.size(), 0); for (const Part& p : parts) { ++from[(size_t)p.a]; ++to[(size_t)p.b]; } for (size_t i = 0; i < parts.size() && !more; ++i) if ((from[(size_t)parts[i].b] == 0 && from[(size_t)parts[i].a] > 1) || (to[(size_t)parts[i].a] == 0 && to[(size_t)parts[i].b] > 1)) { parts.erase(parts.begin() + (long long)i); more = true; } }
  // one after the other, the old way round; where several go on, the one that keeps furthest from the old curve's side
  std::vector<int> into(knot.size(), 0); for (const Part& p : parts) ++into[(size_t)p.b]; std::vector<Path> out; auto walk = [&](size_t s) { Path r; std::vector<size_t> seq; size_t i = s; for (;;) { parts[i].used = true; seq.push_back(i); int next = -1; double best = -1e300; const P3 t = unit(fsweep::way(parts[i].w.back(), true)); if (parts[i].b == parts[s].a) break; for (size_t j = 0; j < parts.size(); ++j) if (!parts[j].used && parts[j].a == parts[i].b) { const P3 v = unit(fsweep::way(parts[j].w[0], false)); const double a = std::atan2(dot(cross(t, v), n), dot(t, v)) * (d > 0 ? 1 : -1); if (a > best) { best = a; next = (int)j; } } if (next < 0) break; i = (size_t)next; }
    for (size_t j : seq) r.insert(r.end(), parts[j].w.begin(), parts[j].w.end()); out.push_back(r); };
  for (size_t i = 0; i < parts.size(); ++i) if (!parts[i].used && into[(size_t)parts[i].a] == 0) walk(i); for (size_t i = 0; i < parts.size(); ++i) if (!parts[i].used) walk(i);
  // ends that are one but for the tolerance become one: the straight pieces and the free ones give way
  for (Path& r : out) { const bool shut = dist(fsweep::first(r[0]), fsweep::last(r.back())) <= near; for (size_t i = 0; i + (shut ? 0 : 1) < r.size(); ++i) { Strand &a = r[i], &b = r[(i + 1) % r.size()]; const P3 p = fsweep::last(a), q = fsweep::first(b); if (dist(p, q) == 0) continue; auto pull = [&](Strand& s, bool last, const P3& x) { if (s.c.kind == Curve::Line) { const P3 u = last ? fsweep::first(s) : x, v = last ? x : fsweep::last(s); if (dist(u, v) > 0) { s = linePath({u, v})[0]; return true; } return false; } if (s.c.kind == Curve::BSpline) { Curve z = nurbs::part(s.c, s.t0, s.t1); if (z.cp.size() < 2) return false; const bool tail = last != s.rev; (tail ? z.cp.back() : z.cp.front()) = x; s = strandOf(z, z.k.lo(), z.k.hi(), s.rev); return true; } return false; };
      if (&a != &b && !pull(b, false, p)) pull(a, true, q); } r = tidyWire(r); }
  if (out.size() > 1) { double most = 0; for (const Path& r : out) most = std::max(most, wireLength(r)); out.erase(std::remove_if(out.begin(), out.end(), [&](const Path& r) { const double l = wireLength(r); return l < 40 * near && l < most; }), out.end()); }
  std::sort(out.begin(), out.end(), [](const Path& a, const Path& b) { return wireLength(a) > wireLength(b); }); return out; }

// an open curve and its copy as one closed outline (both: the copies on both sides), the ends closed straight across or by half circles
inline Path cappedOffset(const Path& path, double d, const WireOffsetOptions& o = {}, bool both = false, bool round = false) {
  const Path w = plainWire(path); if (wireClosed(w)) throw FastError("closed", "a closed curve has no end"); const std::vector<Path> a = offsetWire(w, d, o), b = both ? offsetWire(w, -d, o) : std::vector<Path>{w}; if (a.size() != 1 || b.size() != 1) throw FastError("ends", "the ends do not lie beside one another"); Path q = a[0]; const Path back = fsweep::backwards(b[0]); const P3 ends[2] = {unit(fsweep::way(w.back(), true)), unit(fsweep::way(w[0], false)) * -1}; const double gap = (both ? 2 : 1) * std::fabs(d);
  for (int z = 0; z < 2; ++z) { if (z) q.insert(q.end(), back.begin(), back.end()); const P3 u = fsweep::last(q.back()), v = z ? fsweep::first(q[0]) : fsweep::first(back[0]); if (std::fabs(dist(u, v) - gap) > 1e-3 * gap) throw FastError("ends", "the ends do not lie beside one another"); if (!round) q.push_back(linePath({u, v})[0]); else { Frame f; f.o = (u + v) * 0.5; f.x = unit(u - v); f.y = unit(ends[z] - f.x * dot(ends[z], f.x)); f.z = cross(f.x, f.y); q.push_back(strandOf(circleCurve(f, 0.5 * dist(u, v)), 0, PI)); } } return q; }

}  // namespace fb
