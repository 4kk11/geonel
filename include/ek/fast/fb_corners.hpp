// fb_corners.hpp - the corners of a solid or a sheet taken by the hand, each to its own place (Rhino: SolidPtOn).
//   cornersOf(S)            the corners that can be taken: their numbers in S.v, and the straight edges between them
//   moveCorners(S, l)       those of the list stand somewhere else, the others stay. Moved alike, or turned together: moveParts, which takes curved edges along too. Each to a place of its own
//                           (scaled, or one after the other): the edges at them are straight, and the faces beside stay flat, or bend if they have four edges
// Refused (FastError): input; miss: nothing is moved; gone: something comes to nothing, or runs through something else; config: a curved edge or face beside it, a flat face of more edges that
// would have to bend, or one with a hole; and what moveParts refuses
#pragma once
#include "fb_push.hpp"

namespace fb {

struct CornerTo { int v = -1; P3 to; };
struct Corners { std::vector<int> v; std::vector<std::array<int, 2>> line; };  // line: places in v

inline Corners cornersOf(const Solid& S) {
  Corners r; std::vector<int> at(S.v.size(), -1); auto take = [&](int v) { if (at[(size_t)v] < 0) { at[(size_t)v] = (int)r.v.size(); r.v.push_back(v); } return at[(size_t)v]; };
  for (const Edge& e : S.e) { const int a = take(e.v0), b = take(e.v1); if (a != b && e.c.kind == Curve::Line) r.line.push_back({a, b}); }
  for (const Face& f : S.f) for (const Ring& g : f.rings) if (g.pole >= 0) take(g.pole);
  return r; }

namespace fcorner {
// the move without a change of shape that takes every place of a to that of b, if there is one and it is told by them (three that do not lie on a line)
inline bool together(const std::vector<P3>& a, const std::vector<P3>& b, double tol, Frame& m) {
  size_t i = 0, j = 0; double far = 0; for (size_t k = 1; k < a.size(); ++k) if (dist(a[k], a[0]) > far) { far = dist(a[k], a[0]); i = k; }
  if (!(far > tol)) return false;
  double off = 0; const P3 u = unit(a[i] - a[0]); for (size_t k = 1; k < a.size(); ++k) { const double d = norm(cross(a[k] - a[0], u)); if (d > off) { off = d; j = k; } }
  if (!(off > 1e-6 * far)) return false;
  auto frame = [&](const std::vector<P3>& p, Frame& f) { const P3 x = p[i] - p[0], z = cross(x, p[j] - p[0]); if (!(norm(z) > 1e-9 * far * far)) return false; f.o = p[0]; f.x = unit(x); f.z = unit(z); f.y = cross(f.z, f.x); return true; };
  Frame A, B; if (!frame(a, A) || !frame(b, B)) return false;
  auto way = [&](const P3& w) { return B.x * dot(w, A.x) + B.y * dot(w, A.y) + B.z * dot(w, A.z); };
  m.x = way({1, 0, 0}); m.y = way({0, 1, 0}); m.z = way({0, 0, 1}); m.o = B.o - way(A.o);
  for (size_t k = 0; k < a.size(); ++k) if (dist(m.at(a[k].x, a[k].y, a[k].z), b[k]) > tol) return false;
  return true; }

// the area a ring runs round, as a vector: seen from its end the ring runs to the left
inline P3 turn(const Solid& X, const Ring& r) {
  P3 a; if (r.h.empty()) return a; const P3 c = ftidy::along(X.e[(size_t)r.h[0].e], 0);
  for (const Half& h : r.h) { const Edge& E = X.e[(size_t)h.e]; const int n = E.c.kind == Curve::Line ? 1 : 32; for (int i = 0; i < n; ++i) { const double t = (double)i / n, u = (double)(i + 1) / n; a = a + cross(ftidy::along(E, h.rev ? 1 - t : t) - c, ftidy::along(E, h.rev ? 1 - u : u) - c); } }
  return a; }

// Two bilinear faces on the two sides of one straight edge p0 p1 (a0, a1: the other corners of the one, beside p0 and p1; c0, c1: of the other): do they meet anywhere but there? Each is the edge
// and a line from every place u of it, A(u) and C(u), linear in u. Seen along the edge the two lines have to point the same way: that gives the place u' of the other for every u, and how far
// out they are when they meet. One number runs, both ways round, in 4096 steps
inline bool wedged(const P3& p0, const P3& p1, const P3& a0, const P3& a1, const P3& c0, const P3& c1) {
  const double L = dist(p0, p1); const P3 e = unit(p1 - p0), x = std::fabs(e.x) < 0.7 ? unit(cross(e, P3{1, 0, 0})) : unit(cross(e, P3{0, 1, 0})), y = cross(e, x); struct V { double x, y, z; };
  auto flat = [&](const P3& d) { return V{dot(d, x), dot(d, y), dot(d, e)}; }; auto mix = [](const V& a, const V& b, double u) { return V{a.x + u * (b.x - a.x), a.y + u * (b.y - a.y), a.z + u * (b.z - a.z)}; }; auto cr = [](const V& a, const V& b) { return a.x * b.y - a.y * b.x; };
  auto one = [&](const V& A0, const V& A1, const V& C0, const V& C1) { const V D{C1.x - C0.x, C1.y - C0.y, 0}; const int n = 4096; for (int i = 0; i <= n; ++i) { const double u = (double)i / n; const V A = mix(A0, A1, u); const double la = std::hypot(A.x, A.y), den = cr(A, D), num = -cr(A, C0); double w0 = 0; if (std::fabs(den) > 1e-12 * la * L) w0 = num / den; else if (std::fabs(num) > 1e-12 * la * L) continue; else w0 = u;  // (all of the other's lines point that way: the one at the same place)
      if (w0 < 0 || w0 > 1) continue; const V C = mix(C0, C1, w0); if (!(A.x * C.x + A.y * C.y > 0)) continue; const double k = la / std::hypot(C.x, C.y), a = A.z - k * C.z, b = L * (w0 - u); double v; if (std::fabs(a) <= 1e-12 * L) { if (std::fabs(b) <= 1e-12 * L) return true; continue; } v = b / a; if (v > 1e-9 && v <= 1 + 1e-9 && k * v <= 1 + 1e-9) return true; } return false; };
  const V A0 = flat(a0 - p0), A1 = flat(a1 - p1), C0 = flat(c0 - p0), C1 = flat(c1 - p1); return one(A0, A1, C0, C1) || one(C0, C1, A0, A1); }

// facesCross, where two bent faces that go on in one another in a place of their common edge are told by that
inline bool crossing(const Solid& R) {
  fcross::Asker Q(R); const int n = (int)R.f.size(); auto bent = [&](int f) { const Face& F = R.f[(size_t)f]; return F.s.kind == Surf::BSpline && F.s.cp.size() == 4 && F.rings.size() == 1 && F.rings[0].h.size() == 4; };
  for (int a = 0; a < n; ++a) for (int b = a + 1; b < n; ++b) { if (!Q.fbx[(size_t)a].meets(Q.fbx[(size_t)b])) continue; P3 p; try { if (Q.crossed(a, b, p)) return true; } catch (const FastError& e) {
      if (e.kind != "near" || !bent(a) || !bent(b)) throw; int common = -1, many = 0; for (const Half& h : R.f[(size_t)a].rings[0].h) for (const Half& g : R.f[(size_t)b].rings[0].h) if (h.e == g.e) { common = h.e; ++many; } if (many != 1) throw;
      const int v0 = R.e[(size_t)common].v0, v1 = R.e[(size_t)common].v1; auto beside = [&](int f, int v) { for (const Half& h : R.f[(size_t)f].rings[0].h) { const Edge& E = R.e[(size_t)h.e]; if (h.e == common) continue; if (E.v0 == v) return R.v[(size_t)E.v1].p; if (E.v1 == v) return R.v[(size_t)E.v0].p; } throw FastError("input", "a border that does not close"); };
      if (wedged(R.v[(size_t)v0].p, R.v[(size_t)v1].p, beside(a, v0), beside(a, v1), beside(b, v0), beside(b, v1))) return true; } }
  return false; }
}  // namespace fcorner

inline Solid moveCorners(const Solid& S, const std::vector<CornerTo>& l) {
  const size_t nf = S.f.size(), ne = S.e.size(), nv = S.v.size(); if (l.empty()) throw FastError("input", "nothing is chosen");
  const bool open = foff::isOpen(S); const double size = boxOf(S).size(), tiny = 1e-9 * size; std::vector<char> seen(nv, 0), vm(nv, 0); Parts parts; std::vector<P3> from, to; bool alike = true;
  for (const CornerTo& c : l) { if (c.v < 0 || c.v >= (int)nv || seen[(size_t)c.v]) throw FastError("input", "no such corner"); if (!std::isfinite(norm(c.to))) throw FastError("input", "a place is missing"); seen[(size_t)c.v] = 1; parts.verts.push_back(c.v); from.push_back(S.v[(size_t)c.v].p); to.push_back(c.to); }
  for (size_t i = 1; i < from.size(); ++i) alike = alike && dist(to[i] - from[i], to[0] - from[0]) <= tiny;
  if (alike) try { return moveParts(S, parts, to[0] - from[0]); } catch (const FastError& e) { if (e.kind != "near") throw; }  // (two that bend and go on in one another somewhere: told below)
  { Frame m; if (fcorner::together(from, to, tiny, m)) return moveParts(S, parts, m); }
  // each to its own place
  Solid R = S; for (size_t i = 0; i < from.size(); ++i) if (dist(from[i], to[i]) > tiny) { R.v[(size_t)parts.verts[i]].p = to[i]; vm[(size_t)parts.verts[i]] = 1; }
  std::vector<char> ch(ne, 0); for (size_t e = 0; e < ne; ++e) { const Edge& E = S.e[e]; if (!vm[(size_t)E.v0] && !vm[(size_t)E.v1]) continue; if (E.c.kind != Curve::Line) throw FastError("config", "a curved edge beside it cannot be stretched"); const P3 p = R.v[(size_t)E.v0].p, q = R.v[(size_t)E.v1].p; if (dist(p, q) <= 1e-7 * size) throw FastError("gone", "an edge comes to nothing"); R.e[e].c = lineCurve(p, q); R.e[e].t0 = 0; R.e[e].t1 = dist(p, q); ch[e] = 1; }
  bool again = false, bent = false; std::vector<char> mv(nf, 0), touched(nf, 0);
  for (size_t f = 0; f < nf; ++f) { const Face& F = S.f[f]; for (const Ring& r : F.rings) { if (r.pole >= 0 && vm[(size_t)r.pole]) throw FastError("config", "a face beside it can neither lean nor be stretched"); for (const Half& h : r.h) if (ch[(size_t)h.e]) touched[f] = 1; } if (!touched[f]) continue;
    const bool four = F.s.kind == Surf::BSpline && F.s.cp.size() == 4 && F.rings.size() == 1 && F.rings[0].h.size() == 4;  // one that was bent before
    if (F.s.kind != Surf::Plane && !four) { for (const Ring& r : F.rings) for (const Half& h : r.h) if (ch[(size_t)h.e]) for (int i = 0; i <= 8; ++i) if (F.s.kind == Surf::BSpline || std::fabs(F.s.side(ftidy::along(R.e[(size_t)h.e], i / 8.0))) > tiny) throw FastError("config", "a face beside it can neither lean nor be stretched"); continue; }
    const Ring* out = nullptr; double big = -1; for (const Ring& r : F.rings) { const double a = norm(fcorner::turn(S, r)); if (a > big) { big = a; out = &r; } } if (!out || out->h.empty()) throw FastError("config", "a face without a border");
    const P3 a = fcorner::turn(R, *out); if (!(norm(a) > 1e-9 * big)) throw FastError("gone", "a face comes to nothing"); const P3 n = unit(a), o = ftidy::along(R.e[(size_t)out->h[0].e], 0); auto off = [&](const Ring& r) { double d = 0; for (const Half& h : r.h) for (int i = 0; i <= 8; ++i) d = std::max(d, std::fabs(dot(ftidy::along(R.e[(size_t)h.e], i / 8.0) - o, n))); return d; };
    if (off(*out) <= tiny) { if (!four && norm(cross(n, F.s.f.z)) < 1e-12 && dot(n, F.s.f.z) * (F.flip ? -1 : 1) > 0 && std::fabs(F.s.side(o)) <= tiny) continue; Surf s; s.kind = Surf::Plane; const Edge& E = R.e[(size_t)out->h[0].e]; s.f = frameZ(o, F.flip ? n * -1 : n, four ? R.v[(size_t)E.v1].p - R.v[(size_t)E.v0].p : F.s.f.x); R.f[f].s = s; mv[f] = 1; for (const Ring& r : F.rings) if (off(r) > tiny) again = true; continue; }
    if (F.rings.size() > 1 || out->h.size() != 4) throw FastError("config", "a flat face beside it would have to bend, and has more than four edges or a hole"); P3 c[4]; for (size_t i = 0; i < 4; ++i) { const Half& h = out->h[i]; const Edge& E = R.e[(size_t)h.e]; if (E.c.kind != Curve::Line) throw FastError("config", "a flat face with a curved edge would have to bend"); c[i] = R.v[(size_t)(h.rev ? E.v1 : E.v0)].p; }
    Surf s; s.kind = Surf::BSpline; s.ku.deg = s.kv.deg = 1; s.ku.t = s.kv.t = {0, 0, 1, 1}; s.cp = {c[0], c[3], c[1], c[2]}; R.f[f].s = s; R.f[f].flip = false; mv[f] = bent = true; }
  if (again) { if (bent) throw FastError("config", "a hole in a face that leans, beside one that bends"); std::vector<Surf> s; for (const Face& f : R.f) s.push_back(f.s); const Solid Q = reface(S, s, mv); for (size_t v = 0; v < nv; ++v) if (vm[v] && dist(Q.v[v].p, R.v[v].p) > 1e-6 * size) throw FastError("config", "a hole in a face that leans, beside one that is cut again"); return Q; }
  R.tol = 1e-7 * boxOf(R).size(); for (size_t e = 0; e < ne; ++e) if (ch[e]) for (int k = 0; k < 2; ++k) { const Edge& E = R.e[e]; Vertex& w = R.v[(size_t)(k ? E.v1 : E.v0)]; w.tol = std::max(w.tol, dist(w.p, E.c.eval(k ? E.t1 : E.t0))); }
  for (size_t f = 0; f < nf; ++f) { if (!touched[f]) continue; double w = 0; for (const Ring& r : R.f[f].rings) for (const Half& h : r.h) w = std::max(w, edgeBox(R.e[(size_t)h.e]).size()); if (!(fastArea(faceSheet(R, (int)f)) > 1e-6 * size * w)) throw FastError("gone", "a face comes to nothing"); }
  CheckOptions c; c.sheet = open; std::string why; if (!fastCheck(R, &why, c)) throw FastError("gone", "what comes out does not hang together: " + why); if (!open && !(fastVolume(R) > 1e-12 * size * size * size)) throw FastError("gone", "the solid would turn inside out");
  if (fcorner::crossing(R)) throw FastError("gone", "the faces would run through one another"); return R; }

}  // namespace fb
