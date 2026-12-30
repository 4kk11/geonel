// fast/fb_wire_blend.hpp — the ends of curves led smoothly into one another (Rhino: BlendCrv, Blend, ArcBlend, Match, MergeCrv).
//
//   blendWires(a, b, ga, gb, ka, kb)      from the end a to the end b (WireEnd: fb_wire_measure.hpp) one B-spline that leaves each as it is told by g:
//                                         0 from the point only, 1 in its direction, 2 bent as it is, too. ka, kb: how far it runs on there, 1 as is usual: as Rhino 8 does
//   arcBlend(a, b, k)                     two arcs that go on in one another, tangent at both ends. k > 0: the first runs on longer (its handle times as long)
//   matchWire(p, last, to, g, keep)       the end of p moved to an end and led as that goes on; the rest of the curve stays, but for the end's first points. keep: the
//                                         other end keeps place, direction and bend (as many of them as its points allow)
//   mergeWires(path, tol)                 a path without corners as one B-spline of the same shape; corners stay ("corner": refused if `smooth` is asked for)
// Refused: input; corner: the two ends lie so that no arcs lead from one to the other.
#pragma once
#include "fb_nurbs.hpp"
#include "fb_wire_cells.hpp"
#include "fb_wire_measure.hpp"

namespace fb {

inline Path blendWires(const WireEnd& a, const WireEnd& b, int ga, int gb, double ka = 1, double kb = 1) {
  if (ga < 0 || ga > 2 || gb < 0 || gb > 2 || !(ka > 0) || !(kb > 0)) throw FastError("input", "a way to join is expected"); const double d = dist(a.p, b.p); if (!(d > 0)) throw FastError("input", "the two ends are one point"); const int n = ga + gb + 1; const P3 chord = (b.p - a.p) * (1 / d);
  // the handle of a cubic there, by the cosines (without their signs) between the ways and the straight line from end to end: c of this end, o of the other. Found from what RhinoCommon answers (CreateBlendCurve, tools/rhino/compare_wires.py)
  auto reach = [&](double c, double o) { return d * (14 - 7 * c - 3 * o + 5 * o * (c - o)) / 15; }; const double ca = std::fabs(dot(a.out, chord)), cb = std::fabs(dot(b.out, chord));
  // the points at one end: the place; a step straight on; a second that bends as the curve does. With the degree n, C' = n (P1 - P0), C'' = n (n - 1) (P2 - 2 P1 + P0), and the bend is C'' across / |C'|^2
  auto side = [&](const WireEnd& e, int g, double k) { std::vector<P3> p{e.p}; const double s = 3.0 / n * k * (&e == &a ? reach(ca, cb) : reach(cb, ca)); if (g > 0) p.push_back(e.p + e.out * s); if (g > 1) p.push_back(e.p + e.out * (2 * s) + e.bend * (s * s * n / (n - 1.0))); return p; };
  std::vector<P3> l = side(a, ga, ka), r = side(b, gb, kb); l.insert(l.end(), r.rbegin(), r.rend()); if (l.size() == 2) return linePath(l); return splinePath(l, (int)l.size() - 1); }

// two arcs: P1 = a + k1 out_a, P2 = b + k2 out_b with |P1 - P2| = k1 + k2, the joint on the line between them
inline Path arcBlend(const WireEnd& a, const WireEnd& b, double k = 1) {
  if (!(k > 0)) throw FastError("input", "a proportion is expected"); const P3 v = b.p - a.p, t0 = a.out, t1 = b.out * -1; const double vv = dot(v, v), size = std::sqrt(vv); if (!(vv > 0)) throw FastError("input", "the two ends are one point");
  // with k1 = k x, k2 = x:  |v - x (k t0 + t1)|^2 = x^2 (k + 1)^2
  const P3 w = t0 * k + t1; const double A = dot(w, w) - (k + 1) * (k + 1), B = -2 * dot(v, w), C = vv; double x = -1; if (std::fabs(A) < 1e-12 * (k + 1) * (k + 1)) { if (B < 0) x = -C / B; } else { const double D = B * B - 4 * A * C; if (D >= 0) for (double s : {-1.0, 1.0}) { const double y = (-B + s * std::sqrt(D)) / (2 * A); if (y > 0 && (x < 0 || y < x)) x = y; } } if (!(x > 0) || x > 1e6 * size) throw FastError("corner", "no two arcs lead from one end to the other");
  const P3 p1 = a.p + t0 * (k * x), p2 = b.p - t1 * x, j = p1 + (p2 - p1) * (k / (k + 1)); auto arc = [&](const P3& s, const P3& t, const P3& e) { const P3 u = e - s; const double l = norm(u); const P3 m = u - t * dot(u, t); const double q = norm(m); if (q <= 1e-10 * l) return linePath({s, e})[0]; const double r = l * l / (2 * q); Frame f; const P3 y = m * (1 / q); f.o = s + y * r; f.x = y * -1; f.y = t; f.z = cross(f.x, f.y); const P3 c = f.local(e); double g = std::atan2(c.y, c.x); if (g <= 0) g += TWO_PI; return strandOf(circleCurve(f, r), 0, g); };
  const P3 tj = unit(p2 - p1); Path r{arc(a.p, t0, j), arc(j, tj, b.p)}; if (!(dist(j, a.p) > 1e-12 * size) || !(dist(j, b.p) > 1e-12 * size)) throw FastError("corner", "no two arcs lead from one end to the other"); return r; }

// pieces that go on in one another as one curve: the same places, one after the other
inline Path mergeWires(const Path& path, double tol = 0, bool smooth = false, double* off = nullptr) {
  if (path.empty()) throw FastError("input", "no curve is given"); const Path w = tidyWire(plainWire(path)); const double size = wireBox(w).size(), t = tol > 0 ? tol : 1e-6 * size; const bool closed = wireClosed(w); if (off) *off = 0; std::vector<Path> run; for (size_t i = 0; i < w.size(); ++i) { const bool turn = i && fsweep::angle(fsweep::way(w[i - 1], true), fsweep::way(w[i], false)) > 1e-6; if (!i || turn) run.push_back({}); run.back().push_back(w[i]); if (turn && smooth) throw FastError("corner", "it has corners"); }
  if (closed && run.size() > 1 && fsweep::angle(fsweep::way(w.back(), true), fsweep::way(w[0], false)) <= 1e-6) { Path x = run.back(); x.insert(x.end(), run[0].begin(), run[0].end()); run[0] = x; run.pop_back(); }
  Path r; for (const Path& q : run) { if (q.size() == 1) { r.push_back(q[0]); continue; }
    // every piece raised to one degree, its parameters as fast as those of the one before where they meet
    std::vector<Curve> c; int deg = 1; bool rat = false; for (const Strand& s : q) { const fin::Spline z = fsweep::splineOf(s); Curve y; y.kind = Curve::BSpline; y.k = z.k; y.cp = z.cp; y.w = z.w; deg = std::max(deg, z.k.deg); rat = rat || !z.w.empty(); c.push_back(y); } Curve all; double end = 0, speed = 0; for (size_t i = 0; i < c.size(); ++i) { Curve y = nurbs::raise(c[i], deg); if (rat && y.w.empty()) y.w.assign(y.cp.size(), 1); const double va = norm(fsweep::jet(y, y.k.lo()).d), len = (y.k.hi() - y.k.lo()) * (i ? va / speed : 1); y = nurbs::onRange(y, end, end + len); if (i) { const double g = all.w.empty() ? 1 : all.w.back() / y.w.front(); for (double& x : y.w) x *= g; } speed = norm(fsweep::jet(y, y.k.hi()).d);
      if (!i) { all = y; end += len; continue; } all.k.t.resize(all.k.t.size() - 1); all.k.t.insert(all.k.t.end(), y.k.t.begin() + deg + 1, y.k.t.end()); all.cp.back() = (all.cp.back() + y.cp.front()) * 0.5; all.cp.insert(all.cp.end(), y.cp.begin() + 1, y.cp.end()); if (rat) all.w.insert(all.w.end(), y.w.begin() + 1, y.w.end()); end += len; }
    double o = 0; if (deg > 1) { const Curve f = nurbs::fewer(all, 0.1 * t, &o); if (o <= t) all = f; } if (off) *off = std::max(*off, o); r.push_back(strandOf(all, all.k.lo(), all.k.hi())); }
  return r; }

inline Path matchWire(const Path& path, bool last, const WireEnd& to, int g, bool keep = true) {
  if (path.empty() || wireClosed(path)) throw FastError("input", "an open curve is expected"); if (g < 0 || g > 2) throw FastError("input", "a way to join is expected"); Path p = last ? plainWire(path) : fsweep::backwards(plainWire(path)); const Strand s = p.back(); const fin::Spline z = fsweep::splineOf(s); Curve c; c.kind = Curve::BSpline; c.k = z.k; c.cp = z.cp; c.w = z.w;
  // room for what is asked at this end, and for what the other end keeps (a piece before this one: its joint has to stay as it was)
  const int held = keep || p.size() > 1 ? 3 : 1, need = g + 1 + held; if (c.k.deg < 3) c = nurbs::raise(c, 3); for (int guard = 0; (int)c.cp.size() < need && guard < 8; ++guard) c = nurbs::insertKnot(c, 0.5 * (c.k.lo() + c.k.hi())); const size_t n = c.cp.size();
  // at the end t = 1 of a clamped curve with knots ... u, v, 1 (v: the last inner one, u: the one before): C' = d / (1 - v) (Pn - Pn-1) w', and so on; taken by differences of the last three points
  const int d = c.k.deg; const double T = c.k.hi(), v = c.k.t[c.k.t.size() - (size_t)d - 2], u = c.k.t[c.k.t.size() - (size_t)d - 3]; auto W = [&](size_t i) { return c.w.empty() ? 1.0 : c.w[i]; }; const P3 was = c.cp[n - 1], old = was - c.cp[n - 2]; const double w0 = W(n - 1), w1 = W(n - 2), w2 = W(n - 3);
  c.cp[n - 1] = to.p; const P3 shift = to.p - was; if (g == 0) { p.back() = strandOf(c, c.k.lo(), c.k.hi()); return last ? p : fsweep::backwards(p); }
  // the way this curve comes in is against the way out of the other
  const P3 run = to.out * -1; const double l = std::max(norm(old), 1e-9 * wireBox(p).size()); c.cp[n - 2] = to.p - run * l; if (g == 2) { const double a = d / (T - v), b = (d - 1) / (T - v), e = d / (T - u); const P3 D1 = run * (a * w1 / w0 * l); const double dw = a * (w0 - w1) / w0; // C'' = N'' - 2 w' C' - w'' C, all over w
      const double speed2 = dot(D1, D1); const P3 across = to.bend * speed2; // N'' = b (a (w0 P0 - w1 P1) - e (w1 P1 - w2 P2)) about to.p
      const P3 q1 = c.cp[n - 2] - to.p; const P3 old2 = c.cp[n - 3] + shift - to.p; auto second = [&](const P3& q2) { return (q1 * (-w1 * (a + e)) + q2 * (w2 * e)) * (b / w0) - D1 * (2 * dw); }; const P3 now = second(old2), miss = across - (now - run * dot(now, run)); c.cp[n - 3] = to.p + old2 + miss * (w0 / (b * w2 * e)); }
  p.back() = strandOf(c, c.k.lo(), c.k.hi()); return last ? p : fsweep::backwards(p); }

}  // namespace fb
