// fast/fb_wire_extend.hpp — curves made longer at an end, and two of them brought together (Rhino: Extend, ExtendDynamic, Connect).
//
//   extendWire(path, last, len, how)        longer by len at its end (last: false: at its start); len < 0: that much shorter
//       How::Natural  a line goes on straight, an arc round its circle (once round at most: "round"), an ellipse too, any other curve as Smooth
//       How::Line     straight on.    How::Arc: round the circle that it bends along at its end (straight where it is straight)
//       How::Smooth   as it is: the same polynomials beyond the end, so that every derivative goes on
//   extendUntil(path, last, how, meets, far)  up to the first thing that the extension meets: meets(curve) gives the points; far: how long to look
//   extendToward(path, last, how, p)        up to the place of the extension nearest to p; where that lies on the curve itself, the curve ends there
//   extendToPoint(path, last, p, bent)      to the point itself: an arc that leaves the end straight on; bent: a cubic that also bends on as the curve does there
//   connectWires(a, lastA, b, lastB, how, u, v)   both longer or cut back to where they meet beyond the places u and v (where they were chosen: that side of
//                                           each stays). The two pieces; joined, they are one curve. a and b may be one curve: its two ends meet
// Pieces that go on in the same line, circle or B-spline become one with it. Refused: input; nomeet: nothing is met; round: a circle is full.
#pragma once
#include "fb_nurbs.hpp"
#include "fb_wire_measure.hpp"

namespace fb {

enum class How { Natural, Line, Arc, Smooth };

namespace fext {
inline Path turned(const Path& p, bool yes) { return yes ? fsweep::backwards(p) : p; }

// the last strand as a B-spline that runs as the path does
inline Curve splineOfEnd(const Strand& s) { Curve c = s.c; if (c.kind != Curve::BSpline) { const fin::Spline q = fsweep::splineOf(s); c = Curve(); c.kind = Curve::BSpline; c.k = q.k; c.cp = q.cp; c.w = q.w; return c; } c = nurbs::part(c, s.t0, s.t1); return s.rev ? nurbs::reversed(c) : c; }

// at the end of a path, longer by len > 0
inline Path longer(Path p, double len, How how) {
  const Strand s = p.back(); const Curve::Kind kind = s.c.kind; const WireEnd e = wireEnd(p, true); if (how == How::Natural) how = kind == Curve::Line ? How::Line : kind == Curve::Circle ? How::Arc : kind == Curve::BSpline && s.c.k.deg == 1 ? How::Line : How::Smooth; if (how == How::Arc && !(norm(e.bend) * len > 1e-12)) how = How::Line;
  if (how == How::Line) { if (kind == Curve::Line) { if (s.rev) p.back().t0 -= len; else p.back().t1 += len; } else p.push_back(linePath({e.p, e.p + e.out * len})[0]); return p; }
  if (how == How::Arc) { const double k = norm(e.bend), r = 1 / k, a = len * k; if (kind == Curve::Circle) { if (s.t1 - s.t0 + a > TWO_PI * (1 + 1e-12)) throw FastError("round", "more than once round the circle"); if (s.rev) p.back().t0 -= a; else p.back().t1 += a; return p; } if (a > TWO_PI) throw FastError("round", "more than once round the circle"); Frame f; f.o = e.p + e.bend * (r * r); f.x = e.bend * -r; f.y = e.out; f.z = cross(f.x, f.y); p.push_back(strandOf(circleCurve(f, r), 0, a)); return p; }
  if (kind == Curve::Line) return longer(p, len, How::Line); if (kind == Curve::Circle) return longer(p, len, How::Arc);
  // an ellipse by its angle, a B-spline by its parameter: as far as the length says
  auto until = [&](auto&& grown, double step) { double hi = step; for (int i = 0; i < 60 && grown(hi) < len; ++i) hi *= 1.6; double lo = 0; if (!(grown(hi) >= len)) throw FastError("input", "the curve does not go on that far"); for (int i = 0; i < 200 && hi - lo > 1e-15 * hi; ++i) { const double m = 0.5 * (lo + hi); (grown(m) < len ? lo : hi) = m; } return hi; };
  if (kind == Curve::Ellipse) { const double t = s.rev ? s.t0 : s.t1, sg = s.rev ? -1 : 1, room = TWO_PI - (s.t1 - s.t0); auto grown = [&](double x) { return wireLength({strandOf(s.c, std::min(t, t + sg * x), std::max(t, t + sg * x))}); }; if (room <= 0 || grown(room) < len * (1 - 1e-12)) throw FastError("round", "more than once round the ellipse"); const double x = std::min(room, until(grown, 0.01)); if (s.rev) p.back().t0 -= x; else p.back().t1 += x; return p; }
  const Curve c = splineOfEnd(s); const double a = c.k.lo(), b = c.k.hi(), speed = norm(fsweep::jet(c, b).d), step = speed > 0 ? 0.5 * len / speed : 0.01 * (b - a); auto far = [&](double x) { const Curve z = nurbs::extend(c, a, b + x); for (double w : z.w) if (!(w > 1e-9)) throw FastError("input", "the curve runs off to infinity there"); return z; };
  auto grown = [&](double x) { const Curve z = far(x); return wireLength({strandOf(z, b, b + x)}); }; const Curve z = far(until(grown, step)); p.back() = strandOf(z, z.k.lo(), z.k.hi()); return p; }

// a part that lies beyond the end, for looking what it meets: from the old end on
inline Path beyond(const Path& p, double len, How how) { const Path q = longer(p, len, how); const WireRuler r(q); return wirePart(q, r.place(wireLength(p)), (double)q.size()); }
}  // namespace fext

inline Path extendWire(const Path& path, bool last, double len, How how = How::Natural) {
  if (path.empty()) throw FastError("input", "no curve is given"); if (wireClosed(path)) throw FastError("input", "a closed curve has no end"); if (!std::isfinite(len)) throw FastError("input", "a length is missing"); Path p = fext::turned(plainWire(path), !last); if (len == 0) return path; if (len < 0) { const WireRuler r(p); if (-len >= r.length() * (1 - 1e-12)) throw FastError("input", "nothing would be left"); p = wirePart(p, 0, r.place(r.length() + len)); } else p = fext::longer(p, len, how); return fext::turned(p, !last); }

typedef std::function<std::vector<P3>(const Path&)> WireMeets;
inline Path extendUntil(const Path& path, bool last, How how, const WireMeets& meets, double far) {
  if (path.empty() || wireClosed(path)) throw FastError("input", "an open curve is expected"); const Path p = fext::turned(plainWire(path), !last); const double size = std::max(wireBox(p).size(), 1e-12); if (!(far > 0)) throw FastError("input", "how far to look?"); double len = std::min(far, 0.5 * size);
  for (;;) { Path q; bool all = false; for (int cut = 0; q.empty(); ++cut) try { q = fext::beyond(p, len, how); } catch (const FastError& e) { if (cut > 40) throw FastError("nomeet", "the extension meets nothing"); all = true; if (e.kind == "round" && cut == 0) { const Strand& s = p.back(); const double r = how == How::Smooth && s.c.kind == Curve::Ellipse ? 0 : 1 / std::max(1e-300, norm(wireEnd(p, true).bend)); if (r > 0) { len = r * (TWO_PI - (s.c.kind == Curve::Circle ? s.t1 - s.t0 : 0)) * (1 - 1e-9); if (len > 0) continue; } } len *= 0.7; }
    double best = 1e300; const WireRuler r(q); for (const P3& x : meets(q)) { const double s = r.upTo(wireFoot(q, x)); if (s > 1e-7 * size && s < best) best = s; } if (best < 1e300) return fext::turned(fext::longer(p, best, how), !last); if (all || len >= far) throw FastError("nomeet", "the extension meets nothing"); len = std::min(far, 2.5 * len); } }

inline Path extendToward(const Path& path, bool last, How how, const P3& x) {
  if (path.empty() || wireClosed(path)) throw FastError("input", "an open curve is expected"); const Path p = fext::turned(plainWire(path), !last); double len = 1.5 * dist(fsweep::last(p.back()), x) + 1e-3 * wireBox(p).size(), d0; const double u = wireFoot(p, x, &d0); Path q; for (int cut = 0; q.empty(); ++cut) try { q = fext::beyond(p, len, how); } catch (const FastError&) { if (cut > 30) throw; len *= 0.75; }
  double d1; const double v = wireFoot(q, x, &d1); if (d0 < d1 && u < (double)p.size()) { if (!(u > 0)) throw FastError("input", "nothing would be left"); return fext::turned(wirePart(p, 0, u), !last); } const double s = WireRuler(q).upTo(v); if (!(s > 0)) return path; return fext::turned(fext::longer(p, s, how), !last); }

inline Path extendToPoint(const Path& path, bool last, const P3& x, bool bent) {
  if (path.empty() || wireClosed(path)) throw FastError("input", "an open curve is expected"); Path p = fext::turned(plainWire(path), !last); const WireEnd e = wireEnd(p, true); const P3 w = x - e.p; const double d = norm(w); if (!(d > 1e-9 * wireBox(p).size())) throw FastError("input", "the point is the end of the curve");
  if (!bent) { const P3 n = w - e.out * dot(w, e.out); const double h = norm(n); if (h <= 1e-12 * d) { if (dot(w, e.out) < 0) throw FastError("corner", "the point lies straight behind the end"); return fext::turned(fext::longer(p, d, How::Line), !last); } const double r = d * d / (2 * h); Frame f; const P3 y = n * (1 / h); f.o = e.p + y * r; f.x = y * -1; f.y = e.out; f.z = cross(f.x, f.y); const P3 l = f.local(x); double a = std::atan2(l.y, l.x); if (a <= 0) a += TWO_PI; p.push_back(strandOf(circleCurve(f, r), 0, a)); return fext::turned(p, !last); }
  const double h = d / 3; p.push_back(splinePath({e.p, e.p + e.out * h, e.p + e.out * (2 * h) + e.bend * (1.5 * h * h), x}, 3)[0]); return fext::turned(p, !last); }

inline std::array<Path, 2> connectWires(const Path& ga, bool lastA, const Path& gb, bool lastB, How how, double pickA, double pickB) {
  // both so that the chosen end is the last one, each made longer until they surely have met if they meet at all
  const Path a = fext::turned(plainWire(ga), !lastA), b = fext::turned(plainWire(gb), !lastB); if (wireClosed(a) || wireClosed(b)) throw FastError("input", "a closed curve has no end"); const double na = (double)a.size(), nb = (double)b.size(); if (!lastA) pickA = na - pickA; if (!lastB) pickB = nb - pickB; Box x = wireBox(a), y = wireBox(b); x.add(y.lo); x.add(y.hi); const double size = x.size();
  { const WireEnd p = wireEnd(a, true), q = wireEnd(b, true); if (dist(p.p, q.p) <= 1e-9 * size) return {ga, gb}; } auto grow = [&](const Path& p, double len) { for (int cut = 0;; ++cut) try { return fext::longer(p, len, how); } catch (const FastError& e) { if (cut > 40) throw FastError("nomeet", "they do not meet"); if (e.kind == "round" && p.back().c.kind == Curve::Circle && cut == 0) { const Strand& s = p.back(); len = s.c.r * (TWO_PI - (s.t1 - s.t0)) * (1 - 1e-9); if (len > 0) continue; } len *= 0.7; } };
  for (double f : {2.0, 20.0, 400.0}) { const Path p = grow(a, f * size), q = grow(b, f * size); CrossOptions o; o.tol = 1e-6 * size; const WireRuler r(p), s(q); const double la = wireLength(a), lb = wireLength(b), ua = WireRuler(a).upTo(pickA), ub = WireRuler(b).upTo(pickB); double best = 1e300, u = 0, v = 0; for (const WireCross& c : crossWires(p, q, o)) for (int e = 0; e < (c.overlap ? 2 : 1); ++e) { const double cu = e ? c.u1 : c.u0, cv = e ? c.v1 : c.v0, su = r.upTo(cu), sv = s.upTo(cv); if (su < ua || sv < ub) continue; const double far = std::fabs(su - la) + std::fabs(sv - lb); if (far < best) { best = far; u = cu; v = cv; } }
    if (best < 1e300) return {fext::turned(wirePart(p, 0, u), !lastA), fext::turned(wirePart(q, 0, v), !lastB)}; }
  throw FastError("nomeet", "they do not meet"); }

}  // namespace fb
