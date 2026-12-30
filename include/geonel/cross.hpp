// fast/fb_cross.hpp — do faces of one solid or sheet run through one another, where they do not share an edge or a vertex?
//
//   facesCross(S, faces, &where)    true: one of `faces` is met by another face of S inside both of them (or lies on it): which two, and where
//                                   part: a number for every face; only those of one number are asked about each other
//                                   from: a number for every face; those of one number are not asked about each other (faces of one sound solid, cut)
//                                   fine: a finer tolerance, for where one face lies over another all along within that of S, the two (and the walls from the rim of the one) are asked with it:
//                                   what is apart then is a skin or a slit, thin and yet no crossing
//
// fastCheck (fb_check.hpp) looks at every face by itself; what is closed and sound face by face may still go through itself (a hole capped
// where the wall comes back through the cap). Here every pair whose boxes meet is asked: the edges of the one with the inside of the other, and
// the curves of the two surfaces that close within both (not looked for where the normals of the two tell that none can close: goesOn). What only touches along a line (a tangent plane) is no crossing.
#pragma once
#include "fb_ssi.hpp"
#include "fb_through.hpp"
#include <iterator>

namespace fb {

namespace fcross {

// Directions within an angle of an axis, and eight that span more than them: what is linear in the direction and holds for the eight holds for all
struct Fan { P3 z; double a = -1; std::vector<P3> span; P3 line; bool lines = false;  // a < 0: not known, or too wide to be of use. lines: (of the normals of a face) the surface is all of straight lines along `line`
  static Fan of(const std::vector<P3>& d) { Fan f; P3 s; std::vector<P3> u; for (const P3& x : d) { const double l = norm(x); if (l > 1e-14) { u.push_back(x * (1 / l)); s = s + u.back(); } } if (u.empty() || norm(s) < 1e-3 * (double)u.size()) return f; f.z = unit(s); double c = 1, n = 0; for (const P3& x : u) { c = std::min(c, dot(x, f.z)); n = std::max(n, norm(cross(x, f.z))); } if (c < 0.1) return f; f.a = c > 0.9 ? std::asin(std::min(n, 1.0)) : std::acos(c); f.fill(); return f; }
  void fill() { const P3 x = unit(cross(z, std::fabs(z.x) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0})), y = cross(z, x); const double t = std::tan(a + 1e-9) / std::cos(PI / 8); span.clear(); if (a < 1e-7) { span.push_back(z); return; } for (int i = 0; i < 8; ++i) span.push_back(unit(z + (x * std::cos(i * PI / 4) + y * std::sin(i * PI / 4)) * t)); } };

// the normals of a surface over the (u, v) box of a face. A free form: along a row of its net the derivative is a sum of the steps from point to point, none negative (weights: only where
// they are a product of one in u and one in v), and the normal is the product of the two derivatives
inline Fan normalsOf(const Patch& P) {
  const Surf& s = *P.s; Fan f; const double du = 0.5 * (P.hi.u - P.lo.u), dv = 0.5 * (P.hi.v - P.lo.v), u = P.lo.u + du, v = P.lo.v + dv;
  auto round = [&](double a) { if (P.wrapU || !(a >= 0) || a > 1.4) return; f.z = s.normal(u, v); f.a = a; f.fill(); };
  switch (s.kind) { case Surf::Plane: f.z = s.f.z; f.a = 0; f.fill(); return f; case Surf::Cylinder: f.line = s.f.z; f.lines = true; round(1.05 * du); return f; case Surf::Cone: round(1.05 * du); return f; case Surf::Sphere: case Surf::Torus: if (!P.wrapV) round(1.05 * (du + dv)); return f; default: break; }
  if (s.cp.empty()) return f; const int nu = s.ku.count(), nv = s.kv.count(); auto w = [&](int i, int j) { return s.w[(size_t)(i * nv + j)]; }; if (!s.w.empty()) for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) if (!(w(i, j) > 0) || std::fabs(w(i, j) * w(0, 0) - w(i, 0) * w(0, j)) > 1e-12 * w(i, 0) * w(0, j)) return f;
  auto rows = [](const Knots& k, bool all, double lo, double hi, int& a, int& b) { const double e = 0.02 * (hi - lo); if (all) { lo = k.lo(); hi = k.hi(); } else { if (lo < k.lo() - e || hi > k.hi() + e) return false; lo = std::max(k.lo(), lo - e); hi = std::min(k.hi(), hi + e); } a = k.span(lo) - k.deg; b = k.span(hi); return true; };
  int a, b, c, d; if (!rows(s.ku, P.wrapU, P.lo.u, P.hi.u, a, b) || !rows(s.kv, P.wrapV, P.lo.v, P.hi.v, c, d)) return f; auto at = [&](int i, int j) -> const P3& { return s.cp[(size_t)(i * nv + j)]; };
  std::vector<P3> x, y; for (int i = a; i <= b; ++i) for (int j = c; j <= d; ++j) { if (i < b) x.push_back(at(i + 1, j) - at(i, j)); if (j < d) y.push_back(at(i, j + 1) - at(i, j)); } const Fan U = Fan::of(x), V = Fan::of(y); for (const Fan* q : {&U, &V}) if (q->a >= 0 && q->a < 1e-9 && !f.lines) { f.lines = true; f.line = q->z; } if (U.a < 0 || V.a < 0 || norm(cross(U.z, V.z)) < 0.05) return f;
  std::vector<P3> n; for (const P3& p : U.span) for (const P3& q : V.span) { const P3 m = cross(p, q); if (dot(m, cross(U.z, V.z)) <= 1e-3) return f; n.push_back(m); } Fan g = Fan::of(n); g.line = f.line; g.lines = f.lines; return g; }

// Along the curve in which two surfaces meet, its direction is the product of their normals. Where one direction w has that always on the one side of it, the curve goes on along w and never comes back:
// no curve closes within both, each ends at an edge of the one or the other. So it is with two that are put up along one direction: they meet in lines along it, also where they are smooth to one another
inline bool goesOn(const Fan& A, const Fan& B) { auto flat = [](const Fan& F, const P3& d) { return F.lines ? norm(cross(F.line, d)) < 1e-9 : F.a == 0 && std::fabs(dot(F.z, d)) < 1e-9; }; if ((A.lines && flat(B, A.line)) || (B.lines && flat(A, B.line))) return true;
  if (A.a < 0 || B.a < 0) return false; const P3 w = cross(A.z, B.z); const double l = norm(w); if (l < 0.02) return false; for (const P3& p : A.span) for (const P3& q : B.span) if (dot(w, cross(p, q)) <= 1e-3 * l) return false; return true; }

struct Asked { Domain D; Patch P; double lim = 0; Fan n; };
struct Asker {
  const Solid& S; double tol; std::vector<Box> eb, fbx; std::vector<std::unique_ptr<Asked>> f;
  explicit Asker(const Solid& s, double t = 0) : S(s), tol(t > 0 ? t : s.tol) { for (const Edge& e : S.e) eb.push_back(edgeBox(e)); if (!(tol > 0)) { Box b; for (const Box& x : eb) { b.add(x.lo); b.add(x.hi); } tol = 1e-7 * b.size(); } for (size_t i = 0; i < S.f.size(); ++i) { fbx.push_back(faceBox(S, (int)i, &eb)); fbx.back().grow(tol); } f.resize(S.f.size()); }
  const Asked& at(int i) { auto& q = f[(size_t)i]; if (!q) { q.reset(new Asked()); q->D = faceDomain(S, i); q->P.s = &S.f[(size_t)i].s; q->P.box = fbx[(size_t)i]; patchRange(q->D, q->P); q->lim = tol; for (const Arc& a : q->D.arcs) q->lim = std::max(q->lim, a.tol); q->lim *= 4; q->n = normalsOf(q->P); } return *q; }
  // steep: the sine of the angle at which the two cross there. Faces that miss each other by a hair at a common edge cross beside it, the farther the flatter they meet
  bool in(const Asked& a, const P3& p, double steep = 1) const { return a.D.where(p, a.lim / std::max(steep, 1e-3)) > 0; }
  static double offIt(const Asked& a, const P3& p) { const UV q = a.P.s->nearest(p); return dist(a.P.s->eval(q.u, q.v), p); }
  static P3 normalAt(const Asked& a, const P3& p) { const UV q = a.P.s->nearest(p); return a.P.s->normal(q.u, q.v); }
  std::vector<int> edgesOf(int i) const { std::vector<int> r; for (const Ring& q : S.f[(size_t)i].rings) for (const Half& h : q.h) r.push_back(h.e); std::sort(r.begin(), r.end()); r.erase(std::unique(r.begin(), r.end()), r.end()); return r; }

  bool brushed = false;  // set by pierced(): an edge met the rim of the face, and not where the two are joined
  bool joined(int face, int by, const P3& p) const { const std::vector<int> x = edgesOf(face), y = edgesOf(by); const double lim = 2 * at_(face).lim; for (int e : x) { const Edge& E = S.e[(size_t)e]; if (std::binary_search(y.begin(), y.end(), e)) { double d; closestOnCurve(E.c, E.t0, E.t1, p, &d); if (d <= lim) return true; } for (int g : y) for (int v : {E.v0, E.v1}) if ((S.e[(size_t)g].v0 == v || S.e[(size_t)g].v1 == v) && dist(S.v[(size_t)v].p, p) <= lim) return true; } return false; }
  const Asked& at_(int i) const { return *f[(size_t)i]; }
  bool pierced(int face, int by, P3& p) {  // an edge of `by` in the inside of `face`
    const Asked& A = at(face); const std::vector<int> own = edgesOf(face); std::vector<int> v; for (int e : own) { v.push_back(S.e[(size_t)e].v0); v.push_back(S.e[(size_t)e].v1); }
    for (int e : edgesOf(by)) { if (std::binary_search(own.begin(), own.end(), e) || !eb[(size_t)e].meets(fbx[(size_t)face])) continue; const Edge& E = S.e[(size_t)e]; const CurveHits H = curveSurf(E.c, E.t0, E.t1, A.P, std::max(tol, E.tol));
      // a loose edge stops off its vertex by up to its own tolerance: where the face ends in that vertex too, the two are joined there (a file with edges 0.01 off their faces: nist_ctc_02)
      auto loose = [&](const P3& x) { if (E.tol > tol) for (int w : {E.v0, E.v1}) if (std::find(v.begin(), v.end(), w) != v.end() && dist(S.v[(size_t)w].p, x) <= 2 * E.tol) return true; return false; };
      if (H.on) for (double k : {0.5, 0.21, 0.83, 0.37, 0.67, 0.07, 0.93}) { p = E.c.eval(E.t0 + k * (E.t1 - E.t0)); if (offIt(A, p) > A.lim) continue; if (in(A, p) && in(A, p, norm(cross(normalAt(at(by), p), normalAt(A, p))))) return true; if (!brushed && A.D.where(p, A.lim) >= 0 && !joined(face, by, p)) brushed = true; }  // (a part of the edge lies on the surface; where it has left it, the point nearest to it may still be told to be inside)
      for (const CurveHit& h : H.h) { if (!brushed && A.D.where(h.p, A.lim) >= 0 && !joined(face, by, h.p)) brushed = true; if (h.touch || !in(A, h.p) || loose(h.p)) continue; P3 d; E.c.eval(h.t, &d); if (!in(A, h.p, std::fabs(dot(unit(d), normalAt(A, h.p))))) continue; p = h.p; return true; } }
    return false; }

  // two faces whose curves all go on from edge to edge, and that have in common an edge and its two ends, or one vertex, or nothing. A curve in the insides of both then has an end at an
  // edge of the one inside the other, and pierced() has asked for that; where an edge meets the very rim of the other, the curves are looked at. (Two vertices without the edge between them: a curve could run from the one to the other)
  bool noneLeft(int a, int b) const {
    if (S.f[(size_t)a].s.kind != Surf::BSpline && S.f[(size_t)b].s.kind != Surf::BSpline) return false; if (!goesOn(f[(size_t)a]->n, f[(size_t)b]->n)) return false;
    std::vector<int> e[2], v[2]; for (int k = 0; k < 2; ++k) { const int g = k ? b : a; e[k] = edgesOf(g); for (int x : e[k]) { v[k].push_back(S.e[(size_t)x].v0); v[k].push_back(S.e[(size_t)x].v1); } for (const Ring& q : S.f[(size_t)g].rings) if (q.pole >= 0) v[k].push_back(q.pole); std::sort(v[k].begin(), v[k].end()); v[k].erase(std::unique(v[k].begin(), v[k].end()), v[k].end()); }
    std::vector<int> ce, cv; std::set_intersection(e[0].begin(), e[0].end(), e[1].begin(), e[1].end(), std::back_inserter(ce)); std::set_intersection(v[0].begin(), v[0].end(), v[1].begin(), v[1].end(), std::back_inserter(cv)); return ce.size() <= 1 && cv.size() <= (ce.empty() ? 1u : 2u); }

  Box shared(int a, int b) const { Box x; const Box &p = fbx[(size_t)a], &q = fbx[(size_t)b]; x.lo = {std::max(p.lo.x, q.lo.x), std::max(p.lo.y, q.lo.y), std::max(p.lo.z, q.lo.z)}; x.hi = {std::min(p.hi.x, q.hi.x), std::min(p.hi.y, q.hi.y), std::min(p.hi.z, q.hi.z)}; return x; }
  bool same(int a, int b) { try { return surfSurf(at(a).P, at(b).P, shared(a, b), tol).same; } catch (const FastError&) { return false; } }  // the two surfaces, not the faces

  // p: where a and b were told to cross. Is that a place where one of the two lies over the other all along, or over a face next to the other (a wall that goes up from the rim of a skin has an edge there)?
  bool layered(int a, int b, const P3& p) { for (int k = 0; k < 2; ++k) { const int f = k ? b : a, g = k ? a : b; std::vector<int> next{g}; const std::vector<int> own = edgesOf(g); for (int c = 0; c < (int)S.f.size(); ++c) { if (c == g || c == f || !fbx[(size_t)c].meets(fbx[(size_t)f])) continue; const std::vector<int> e = edgesOf(c); std::vector<int> both; std::set_intersection(own.begin(), own.end(), e.begin(), e.end(), std::back_inserter(both)); if (!both.empty()) next.push_back(c); }
      for (int c : next) if (same(f, c) && at(c).D.where(p, at(c).lim) >= 0 && offIt(at(c), p) <= at(c).lim) return true; } return false; }

  // two that touch along an edge they share (a round and what it goes on in): there the line in which their surfaces meet may not be told. By the sides then: no edge of the one goes through the other
  // (pierced), and neither has a place inside on the far side of the other (fb_through.hpp). Free forms: as before, not told
  bool beside(int a, int b) const { if (S.f[(size_t)a].s.kind == Surf::BSpline || S.f[(size_t)b].s.kind == Surf::BSpline) return false; const std::vector<int> x = edgesOf(a), y = edgesOf(b); for (int e : x) if (std::binary_search(y.begin(), y.end(), e)) return true; return false; }
  bool over(int a, int b, P3& p) { const std::vector<int> none; const auto dom = [&](int f) -> const Domain& { return at(f).D; }; fthru::Look<decltype(dom)> L(S, none, fbx, dom, tol); return L.across(a, b, p) || L.across(b, a, p); }

  bool crossed(int a, int b, P3& p) {
    brushed = false; if (pierced(a, b, p) || pierced(b, a, p)) return true; if (!brushed && noneLeft(a, b)) return false; const Asked &A = at(a), &B = at(b);
    Ssi R; try { R = surfSurf(A.P, B.P, shared(a, b), tol); } catch (const FastError& e) { if (e.kind != "near" || !beside(a, b)) throw; return over(a, b, p); }
    if (R.same) { UV q; for (int k = 0; k < 2; ++k) if ((k ? B : A).D.inside(q, p) && in(k ? A : B, p)) return true; return false; }
    for (const SsiCurve& c : R.c) { if (c.tangent) continue; for (int i = 0; i < 9; ++i) { p = c.c.eval(c.t0 + (c.t1 - c.t0) * (i + 0.5) / 9); if (!in(A, p) || !in(B, p)) continue; const double steep = norm(cross(normalAt(A, p), normalAt(B, p))); if (in(A, p, steep) && in(B, p, steep)) return true; } }
    return false; } };

}  // namespace fcross

inline bool facesCross(const Solid& S, const std::vector<int>& faces, Crossing* where = nullptr, const std::vector<int>* part = nullptr, const std::vector<int>* from = nullptr, double fine = 0) {
  fcross::Asker Q(S); std::unique_ptr<fcross::Asker> F; std::vector<char> done(S.f.size(), 0); for (int a : faces) { done[(size_t)a] = 1; for (int b = 0; b < (int)S.f.size(); ++b) { if (done[(size_t)b] || (part && (*part)[(size_t)a] != (*part)[(size_t)b]) || (from && (*from)[(size_t)a] == (*from)[(size_t)b]) || !Q.fbx[(size_t)a].meets(Q.fbx[(size_t)b])) continue; P3 p; if (Q.crossed(a, b, p)) { if (fine > 0 && fine < Q.tol && Q.layered(a, b, p)) { if (!F) F.reset(new fcross::Asker(S, fine)); if (!F->crossed(a, b, p)) continue; } if (where) *where = {a, b, p}; return true; } } }
  return false; }

}  // namespace fb
