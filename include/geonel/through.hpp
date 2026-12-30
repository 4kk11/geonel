// fast/fb_through.hpp — does a face that came from the one solid run through a face that came from the other, in the result of a Boolean?
//
//   runsThrough(R, from, box, dom, tol, &where)    true: yes, which two and where.   from: 0 or 1 for every face   box: one that holds the face   dom(f): its Domain
//
// fastCheck (fb_check.hpp) looks at every face by itself: a wall that comes through a cap far from every edge of it is not seen there. A Boolean of two sound solids can only go wrong so where a face of
// the one meets a face of the other and the curve in which they do was missed, so only such pairs are asked. By the sign of the distance from a plane, a ball, a cylinder, a cone, a torus, no curve of
// two surfaces is followed (facesCross of fb_cross.hpp does, and takes some forty times as long):
//   1  an edge that changes sides within the other face
//   2  a face with places on both sides of the other surface, by its border and by where it comes nearest to that surface and goes farthest from it (the top of a ball, the flank of a cylinder): on the way
//      from the one to the other it goes through, and that place is looked at
// Not seen: what runs through a free-form face without an edge of that face going through the other one; two crossings of one curved edge closer than a sixteenth of it; crossings that the ways in 2 do not meet
// (two rings in one another: some 3 in 100; two cones: one in several hundred, tests_fast_through).
// What only touches, or comes through by no more than four tolerances, is not told.
#pragma once
#include "fb_ssi.hpp"
#include <map>

namespace fb {

struct Crossing { int a = -1, b = -1; P3 p; };

namespace fthru {

// how far off the surface, with its sign; free forms: not told
inline bool signedOff(const Surf& s, const P3& p, double& d) { const P3 l = s.f.local(p); switch (s.kind) {
  case Surf::Plane: d = l.z; return true; case Surf::Cylinder: d = std::hypot(l.x, l.y) - s.r; return true; case Surf::Sphere: d = norm(l) - s.r; return true;
  case Surf::Cone: d = (std::hypot(l.x, l.y) - (s.r + l.z * std::tan(s.r2))) * std::cos(s.r2); return true;
  case Surf::Torus: d = std::hypot(std::hypot(l.x, l.y) - s.r, l.z) - s.r2; return true; default: return false; } }

// the place on what a round surface is round about (the centre, the axis, the circle in the tube) that is nearest to p
inline P3 spine(const Surf& s, const P3& p) { if (s.kind == Surf::Sphere) return s.f.o; const P3 l = s.f.local(p); if (s.kind != Surf::Torus) return s.f.o + s.f.z * l.z; const double q = std::hypot(l.x, l.y); return q > 0 ? s.f.o + (s.f.x * l.x + s.f.y * l.y) * (s.r / q) : s.f.o + s.f.x * s.r; }

template <class Dom> struct Look {
  const Solid& S; const std::vector<int>& from; std::vector<Box> box; Dom dom; double tol; std::vector<Box> eb; std::vector<char> have; std::vector<std::vector<P3>> at, rim; std::vector<double> lim; std::vector<std::array<int, 2>> of; std::vector<P3> been;  // been: the places between the two faces in hand that were looked at
  Look(const Solid& s, const std::vector<int>& fr, const std::vector<Box>& b, Dom d, double t) : S(s), from(fr), box(b), dom(d), tol(t), eb(s.e.size()), have(s.e.size(), 0), at(s.e.size()), rim(s.f.size()), lim(s.f.size(), -1), of(s.e.size(), {-1, -1}) { for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) of[(size_t)h.e][h.rev] = (int)f; }
  const Box& edge(int e) { if (!have[(size_t)e]) { have[(size_t)e] = 1; eb[(size_t)e] = edgeBox(S.e[(size_t)e]); } return eb[(size_t)e]; }
  const std::vector<P3>& places(int e) { auto& r = at[(size_t)e]; if (r.empty()) { const Edge& E = S.e[(size_t)e]; const int m = E.c.kind == Curve::Line ? 2 : 17; for (int i = 0; i < m; ++i) r.push_back(E.c.eval(E.t0 + (E.t1 - E.t0) * i / (m - 1))); } return r; }
  const std::vector<P3>& border(int f) { auto& r = rim[(size_t)f]; if (r.empty()) for (const Ring& q : S.f[(size_t)f].rings) for (const Half& h : q.h) { const std::vector<P3>& p = places(h.e); r.insert(r.end(), p.begin(), p.end()); } return r; }
  P3 normal(int f, const P3& p) const { const Surf& s = S.f[(size_t)f].s; const UV q = s.nearest(p); return s.normal(q.u, q.v); }
  // four times the widest tolerance about the face
  double reach(int f) { double& l = lim[(size_t)f]; if (l < 0) { l = tol; for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) l = std::max(l, S.e[(size_t)h.e].tol); l *= 4; } return l; }
  bool holds(int f, const P3& p) const { Box q; q.add(p); return q.meets(box[(size_t)f]); }
  // as fcross::Asker::in; steep: the sine of the angle at which the two cross
  bool in(int f, const P3& p, double steep) { return holds(f, p) && dom(f).where(p, reach(f) / std::max(steep, 1e-3)) > 0; }
  // a loose edge stops off its vertex by up to its own tolerance
  bool loose(const Edge& E, const P3& p) const { if (E.tol > tol) for (int w : {E.v0, E.v1}) if (dist(S.v[(size_t)w].p, p) <= 2 * E.tol) return true; return false; }

  // does the surface come into the box? How far off it a place is changes by no more than one goes: told by the middle of the box
  static bool comesInto(const Surf& s, const Box& b, double band) { double d; if (!signedOff(s, (b.lo + b.hi) * 0.5, d)) return true; return std::fabs(d) <= 0.5 * norm(b.hi - b.lo) + band; }
  static Box both(const Box& p, const Box& q) { Box x; x.lo = {std::max(p.lo.x, q.lo.x), std::max(p.lo.y, q.lo.y), std::max(p.lo.z, q.lo.z)}; x.hi = {std::min(p.hi.x, q.hi.x), std::min(p.hi.y, q.hi.y), std::min(p.hi.z, q.hi.z)}; return x; }

  bool pierced(int e, int f, P3& p) {
    const Edge& E = S.e[(size_t)e]; const Surf& s = S.f[(size_t)f].s; const double band = 4 * std::max(tol, E.tol); if (!comesInto(s, both(edge(e), box[(size_t)f]), band)) return false; const std::vector<P3>& a = places(e); double t[18], d[18]; int m = 0; const auto put = [&](double x, const P3& q) { t[m] = x; signedOff(s, q, d[m]); ++m; };
    if (E.c.kind == Curve::Line && s.kind != Surf::Plane) {  // the ends, and where the line comes nearest to what the surface is round about
      put(E.t0, a[0]); const P3 w = a[1] - a[0]; double x[8]; int n = 0; const auto near = [&](const P3& c) { const double k = dot(c - a[0], w) / dot(w, w); if (k > 0 && k < 1) x[n++] = k; };
      if (s.kind == Surf::Sphere) near(s.f.o); else if (s.kind == Surf::Torus) { for (int i = 1; i < 8; ++i) x[n++] = i / 8.0; } else { const P3 z = s.f.z, u = w - z * dot(w, z), v = (a[0] - s.f.o) - z * dot(a[0] - s.f.o, z); if (dot(u, u) > 0) { const double k = -dot(u, v) / dot(u, u); if (k > 0 && k < 1) x[n++] = k; } if (s.kind == Surf::Cone) for (double k : {0.25, 0.5, 0.75}) x[n++] = k; std::sort(x, x + n); }
      for (int i = 0; i < n; ++i) { const double k = E.t0 + x[i] * (E.t1 - E.t0); put(k, E.c.eval(k)); } put(E.t1, a[1]);
    } else for (size_t i = 0; i < a.size(); ++i) put(E.t0 + (E.t1 - E.t0) * (double)i / (double)(a.size() - 1), a[i]);
    int was = -1; for (int i = 0; i < m; ++i) { if (std::fabs(d[i]) <= band) continue; if (was >= 0 && d[was] * d[i] < 0) { double lo = t[was], hi = t[i]; for (int it = 0; it < 60 && hi - lo > 1e-15 * (std::fabs(lo) + std::fabs(hi)); ++it) { const double c = 0.5 * (lo + hi); double q; signedOff(s, E.c.eval(c), q); if (std::fabs(q) < 1e-3 * tol) { lo = hi = c; break; } ((q > 0) == (d[was] > 0) ? lo : hi) = c; }
        P3 w; p = E.c.eval(0.5 * (lo + hi), &w); if (in(f, p, 1) && in(f, p, std::fabs(dot(unit(w), normal(f, p)))) && !loose(E, p)) return true; } was = i; }
    return false; }

  // a curve with an end leaves one of the two faces over an edge, which then goes through the other one: pierced() sees that. What is left goes round and is closed within both. On the one or the other, not a
  // plane, it either goes all round that surface (so the face does: it has two borders, or none), or it goes round a place where the one comes nearest to the other or farthest from it. Asked for a: such a face,
  // that has places on both sides of the surface of b
  bool across(int a, int b, P3& p) {
    const Surf &A = S.f[(size_t)a].s, &B = S.f[(size_t)b].s; const Box z = both(box[(size_t)a], box[(size_t)b]); const double band = std::max(reach(a), reach(b)); if (!comesInto(A, z, band) || !comesInto(B, z, band)) return false; been.clear();
    P3 lo, hi, mid[32]; int nm = 0, by[32], turn = -1; double dl = -band, dh = band, dm[32]; bool l = false, h = false; const std::vector<Ring>& own = S.f[(size_t)a].rings; const auto whole = [&] { const Box w = surfBox(A); return box[(size_t)a].size() > 0.98 * w.size(); }; const bool round = own.size() != 1 || (A.kind == Surf::Torus && whole());
    const auto keep = [&](const P3& x) { double d; signedOff(B, x, d); if (nm < 32 && std::fabs(d) > band && holds(a, x)) { by[nm] = turn; mid[nm] = x; dm[nm++] = d; } };
    const bool ruled = A.kind == Surf::Cylinder || A.kind == Surf::Cone; if (!ruled || B.kind != Surf::Plane) {  // (nothing of a cylinder or a cone is farther over a plane than its border.) Where what A is round about and what B is round about come nearest to one another: there A reaches farthest into B on the one side and away from it on the other. (Not by the nearest place on B itself: from within B that leads away. The far side of a cylinder is no such place: along the cylinder it is the nearest)
      const P3 m = (box[(size_t)a].lo + box[(size_t)a].hi) * 0.5; const double far = 0.5 * box[(size_t)a].size(); P3 start[8]; int n = 0; start[n++] = m; if (A.kind == Surf::Torus && round) for (int i = 0; i < 4; ++i) { const P3 c = A.eval(0.4 + i * PI / 2, 0); start[n++] = c; keep(c); } else if (A.kind != Surf::Sphere && B.kind == Surf::Torus) for (double e : {-0.35, 0.35}) start[n++] = m + A.f.z * (2 * e * far);
      P3 seen[8]; int ns = 0; for (int q = 0; q < n; ++q) { P3 k = spine(A, start[q]); if (B.kind != Surf::Plane) for (int i = 0; i < 24; ++i) { const P3 w = spine(A, spine(B, k)); const bool still = dist(w, k) <= 1e-4 * far; k = w; if (still) break; }
        bool known = false; for (int i = 0; i < ns; ++i) known = known || dist(seen[i], k) <= 0.02 * far; if (known) continue; seen[ns++] = k; turn = q;
        P3 w = B.f.z; if (B.kind != Surf::Plane) { w = spine(B, k) - k; if (!(norm(w) > 1e-6 * far)) { const UV y = B.nearest(k); w = B.normal(y.u, y.v); } w = unit(w); } const P3 way_[2] = {w, B.f.z}; for (int u = 0; u < (B.kind == Surf::Torus ? 2 : 1); ++u) for (double e : {1.0, -1.0}) { if (e < 0 && ruled && B.kind != Surf::Torus) continue; const UV x = A.nearest(k + way_[u] * (e * far)); keep(A.eval(x.u, x.v)); } } }
    if (!nm && !round) return false; for (const P3& x : border(a)) { double d; signedOff(B, x, d); if (d < dl) { dl = d; lo = x; l = true; } if (d > dh) { dh = d; hi = x; h = true; } }
    // (whether such a place is on the face is not asked: it only tells the way, and the place found on it has to be in both. But of a piece of a ring, that has many of them: there the ways between those off it are not worth their time)
    if (A.kind == Surf::Torus && !own.empty() && nm > 0) { bool two[2] = {l, h}; for (int i = 0; i < nm; ++i) two[dm[i] > 0] = true; if (!two[0] || !two[1]) return false; int n = 0; for (int i = 0; i < nm; ++i) if (dom(a).where(mid[i], 0) > 0) { mid[n] = mid[i]; by[n] = by[i]; dm[n++] = dm[i]; } nm = n; }
    bool below = l, above = h; for (int i = 0; i < nm; ++i) (dm[i] < 0 ? below : above) = true; if (!below || !above) return false; if (round && l && h && way(a, b, lo, hi, p)) return true;
    for (int i = 0; i < nm; ++i) { if ((dm[i] < 0 ? h : l) && way(a, b, dm[i] < 0 ? mid[i] : lo, dm[i] < 0 ? hi : mid[i], p)) return true; for (int j = 0; j < i; ++j) if (dm[i] * dm[j] < 0 && (by[i] == by[j] || by[i] < 0 || by[j] < 0) && way(a, b, dm[i] < 0 ? mid[i] : mid[j], dm[i] < 0 ? mid[j] : mid[i], p)) return true; }
    return false; }

  // on an edge that both faces have, as near as a hundredth of the piece of it there: where they meet anyway
  bool together(int a, int b, const P3& p) const {
    for (const Ring& r : S.f[(size_t)a].rings) for (const Half& h : r.h) { const auto& o = of[(size_t)h.e]; if (o[0] != b && o[1] != b) continue; const Edge& E = S.e[(size_t)h.e]; if (E.c.kind != Curve::Chain) { double d; closestOnCurve(E.c, E.t0, E.t1, p, &d); if (d <= 4 * std::max(tol, E.tol)) return true; continue; }
      const std::vector<P3>& q = E.c.pts; const int n = (int)q.size() - 1, i0 = std::max(0, (int)std::floor(E.t0)); for (int i = i0; i < std::max(n, (int)std::ceil(E.t1)); ++i) { const P3 &u = q[(size_t)(i % n)], w = q[(size_t)(i % n) + 1] - u; const double ww = dot(w, w), k = ww > 0 ? std::min(1.0, std::max(0.0, dot(p - u, w) / ww)) : 0; const P3 g = p - (u + w * k); if (dot(g, g) <= 1e-4 * ww) return true; } }
    return false; }

  // on the face a from a place on the lower side of the surface of b to one on the upper side: is the place where that surface is met within both faces
  bool way(int a, int b, const P3& lo, const P3& hi, P3& p) {
    const Surf &A = S.f[(size_t)a].s, &B = S.f[(size_t)b].s; const UV x = A.nearest(lo), y = A.nearest(hi); double du[2] = {y.u - x.u, 0}, dv[2] = {y.v - x.v, 0}; const int nu = A.kind == Surf::Plane ? 1 : 2, nv = A.kind == Surf::Torus ? 2 : 1; du[1] = du[0] > 0 ? du[0] - TWO_PI : du[0] + TWO_PI; dv[1] = dv[0] > 0 ? dv[0] - TWO_PI : dv[0] + TWO_PI;
    double dl, dh; signedOff(B, lo, dl); signedOff(B, hi, dh); for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { double t0 = 0, t1 = 1, d0 = dl, d1 = dh; int side = 0; for (int it = 0; it < 60; ++it) {  // (by the chord, the end that stays taken for half as far each time)
        const double t = it > 20 ? 0.5 * (t0 + t1) : t0 + (t1 - t0) * d0 / (d0 - d1); p = A.eval(x.u + t * du[i], x.v + t * dv[j]); double d; signedOff(B, p, d); if (std::fabs(d) < 0.01 * tol) break; if (d < 0) { t0 = t; d0 = d; if (side < 0) d1 *= 0.5; side = -1; } else { t1 = t; d1 = d; if (side > 0) d0 *= 0.5; side = 1; } }
      if (!holds(a, p) || !holds(b, p)) continue; bool again = false; for (const P3& w : been) again = again || dist(w, p) <= 100 * tol; if (again) continue; been.push_back(p); if (together(a, b, p) || !in(a, p, 1) || !in(b, p, 1)) continue; const double steep = norm(cross(normal(a, p), normal(b, p))); if (in(a, p, steep) && in(b, p, steep)) return true; }
    return false; }

  bool run(Crossing* where) {
    // (the box told is that of the face before it was cut: 256 discs out of a plate would each meet all that goes through the plate. A flat one lies within its edges)
    for (size_t f = 0; f < S.f.size(); ++f) if (S.f[f].s.kind == Surf::Plane && !S.f[f].rings.empty()) { Box b; for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) { b.add(edge(h.e).lo); b.add(edge(h.e).hi); } b.grow(reach((int)f)); box[f] = b; }
    Box all[2]; for (size_t f = 0; f < S.f.size(); ++f) { all[from[f]].add(box[f].lo); all[from[f]].add(box[f].hi); } std::vector<int> c[2]; for (size_t f = 0; f < S.f.size(); ++f) if (box[f].meets(all[1 - from[f]])) c[from[f]].push_back((int)f); if (c[0].empty() || c[1].empty()) return false;
    std::vector<Box> b; for (int f : c[1]) b.push_back(box[(size_t)f]); Bvh T; T.build(b); std::vector<std::vector<int>> by[2]; std::vector<int> o; std::vector<int> seen(S.e.size(), -1); std::vector<std::vector<int>> met(S.f.size()); for (int f : c[0]) { o.clear(); T.query(box[(size_t)f], [&](int i) { o.push_back(c[1][(size_t)i]); }); for (int g : o) if (box[(size_t)f].meets(box[(size_t)g])) { met[(size_t)f].push_back(g); met[(size_t)g].push_back(f); } }
    struct Many { std::vector<int> e; std::vector<Box> b; Bvh T; };  // (the tree points to the boxes)
    std::map<int, Many> many;
    P3 p; for (size_t f = 0; f < S.f.size(); ++f) { if (met[f].empty() || S.f[f].s.kind == Surf::BSpline) continue; const auto tell = [&](int g) { if (where) *where = {(int)f, g, p}; return true; };
      const auto ask = [&](int e) { if (seen[(size_t)e] == (int)f) return false; seen[(size_t)e] = (int)f; if (of[(size_t)e][0] == (int)f || of[(size_t)e][1] == (int)f || !edge(e).meets(box[f])) return false; return pierced(e, (int)f, p); };
      for (int g : met[f]) { size_t n = 0; for (const Ring& r : S.f[(size_t)g].rings) n += r.h.size(); if (n <= 32) { for (const Ring& r : S.f[(size_t)g].rings) for (const Half& h : r.h) if (ask(h.e)) return tell(g); continue; }
        Many& m = many[g]; if (m.e.empty()) { for (const Ring& r : S.f[(size_t)g].rings) for (const Half& h : r.h) m.e.push_back(h.e), m.b.push_back(edge(h.e)); m.T.build(m.b); }  // (a plate with hundreds of holes: not all of them for each)
        o.clear(); m.T.query(box[f], [&](int i) { o.push_back(m.e[(size_t)i]); }); std::sort(o.begin(), o.end()); for (int e : o) if (ask(e)) return tell(g); }
      for (int g : met[f]) { const Surf::Kind k = S.f[(size_t)g].s.kind; if (k == Surf::BSpline || k == Surf::Plane) continue; if (across(g, (int)f, p)) return tell(g); } }
    return false; } };

}  // namespace fthru

template <class Dom> inline bool runsThrough(const Solid& R, const std::vector<int>& from, const std::vector<Box>& box, Dom dom, double tol, Crossing* where = nullptr) { return fthru::Look<Dom>(R, from, box, dom, tol).run(where); }

}  // namespace fb
