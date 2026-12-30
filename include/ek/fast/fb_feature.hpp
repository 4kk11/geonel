// fast/fb_feature.hpp — the faces of a hole as one thing: found, filled, moved, copied (Rhino: MoveHole, CopyHole, RotateHole, MirrorHole, ArrayHole, ArrayHolePolar).
//
//   holeAt(S, face)                 the hole that this face belongs to: all faces between its mouths. A mouth is a border inside another face; a hole through the solid has two or more,
//                                   a blind one has one. Its rounded or cut rim belongs to it
//   filled(S, hole)                 S without it: the faces that had the mouths are whole there. No Boolean: nothing else changes
//   plugOf(S, hole)                 what fits into it: its faces and, over the mouths, the surfaces they are in
//   withHoles(S, hole, places, keep)   S with the hole at other places (maps, fb_affine.hpp: moves, turns, mirrors), and (keep) where it was
//   featureAt(S, face)              what goes when this face goes: the hole it belongs to, or, for a rounding, all that hang together with it and are as round as it is, over
//                                   smooth edges or where two rows of them run into one another
//   withoutFeature(S, face, &gone)  S without that, the faces beside carried on until they meet (withoutFaces, fb_reface.hpp). gone: the faces that went, all of them.
//                                   Where a net of one radius does not go by itself: with the roundings that run into it, which are made again (bandOnly); where that is
//                                   refused, without them; then the face by itself. Refused as well where a rounding would take with it what it goes round (a rib)
// Refused (FastError): input; none: the face belongs to no hole; miss: a place where nothing is taken off; what the Booleans refuse.
#pragma once
#include "fb_affine.hpp"
#include "fb_curvature.hpp"
#include "fb_fillet.hpp"
#include "fb_gap.hpp"
#include "fb_local.hpp"
#include "fb_many.hpp"
#include "fb_reface.hpp"
#include "fb_split.hpp"
#include <map>
#include <set>

namespace fb {

struct Hole { std::vector<int> faces; std::vector<std::array<int, 2>> mouths; };             // mouths: a face and which of its rings

namespace ffeat {
inline std::vector<std::vector<char>> insideRings(const Solid& S) { std::vector<std::vector<char>> r(S.f.size()); for (size_t f = 0; f < S.f.size(); ++f) { const Face& F = S.f[f]; r[f].assign(F.rings.size(), 0); if (F.rings.size() < 2) continue; const std::vector<char> o = flocal::outer(faceSheet(S, (int)f)); bool any = false; for (char c : o) any = any || c; for (size_t i = 0; i < o.size(); ++i) r[f][i] = any && !o[i] && !F.rings[i].h.empty(); } return r; }
}  // namespace ffeat

inline Solid plugOf(const Solid& S, const Hole& H) {
  Solid T; T.v = S.v; T.e = S.e; T.tol = S.tol; T.unit = S.unit; T.unitInMetres = S.unitInMetres; for (int f : H.faces) T.f.push_back(S.f[(size_t)f]); for (Face& f : T.f) fcap::turn(f);
  for (const auto& m : H.mouths) { const Face& A = S.f[(size_t)m[0]]; Face c; c.s = A.s; c.flip = A.flip; Ring r = A.rings[(size_t)m[1]]; std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; c.rings = {r}; T.f.push_back(c); } ftidy::compact(T); return T; }

inline Hole holeAt(const Solid& S, int face) {
  if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); const auto ef = ftidy::facesOf(S); const auto in = ffeat::insideRings(S); std::vector<int> ring(S.e.size() * 2, -1); for (size_t f = 0; f < S.f.size(); ++f) for (size_t r = 0; r < S.f[f].rings.size(); ++r) for (const Half& h : S.f[f].rings[r].h) ring[2 * (size_t)h.e + h.rev] = (int)r;
  Hole H; std::vector<char> on(S.f.size(), 0); std::vector<int> st{face}; on[(size_t)face] = 1; std::set<std::array<int, 2>> mouth; while (!st.empty()) { const int f = st.back(); st.pop_back(); H.faces.push_back(f); for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) { const int g = ef[(size_t)h.e][!h.rev]; if (g < 0 || g == f || on[(size_t)g]) continue; const int q = ring[2 * (size_t)h.e + !h.rev]; if (q >= 0 && in[(size_t)g][(size_t)q]) { mouth.insert({g, q}); continue; } on[(size_t)g] = 1; st.push_back(g); } }
  for (const auto& m : mouth) { if (on[(size_t)m[0]]) continue; for (const Half& h : S.f[(size_t)m[0]].rings[(size_t)m[1]].h) if (!on[(size_t)ef[(size_t)h.e][!h.rev]]) throw FastError("none", "the border of a hole is shared with something else"); H.mouths.push_back(m); } if (H.mouths.empty()) throw FastError("none", "this face belongs to no hole");
  // a hole lies within its mouths. Where a face of it is of the plane that a mouth is in, or it reaches out past a flat mouth, the border goes round a piece of the face round it with what
  // stands on it and what is cut into it (a ring standing on a plate, a hole across its wall): filling it would take all that off as well. What reaches out may be its rim, raised and
  // rounded: bands round the hole (each face two rings, or one with a seam), not flat, and smooth over every edge from the wall to the face round it
  { const double size = boxOf(S).size(); auto normal = [&](int f, const P3& p) { const Surf& s = S.f[(size_t)f].s; const UV q = s.nearest(p); return s.normal(q.u, q.v); };
    auto rim = [&](int x) { const Face& X = S.f[(size_t)x]; if (X.s.kind == Surf::Plane) return false; size_t rings = 0; bool seam = false; std::map<int, int> use; for (const Ring& r : X.rings) { rings += !r.h.empty(); for (const Half& h : r.h) seam = ++use[h.e] > 1 || seam; } if (!(rings == 2 || (rings == 1 && seam))) return false;
      for (const Ring& r : X.rings) for (const Half& h : r.h) { const int g = ef[(size_t)h.e][0] == x ? ef[(size_t)h.e][1] : ef[(size_t)h.e][0]; if (g < 0) return false; if (g == x) continue; for (double t : {0.2, 0.5, 0.8}) { const P3 p = ftidy::along(S.e[(size_t)h.e], t); if (norm(cross(normal(x, p), normal(g, p))) > 0.02) return false; } } return true; };
    for (const auto& m : H.mouths) { const Face& M = S.f[(size_t)m[0]]; if (M.s.kind != Surf::Plane) continue; const P3 n = M.s.f.z * (M.flip ? -1.0 : 1.0), o = M.s.f.o;
      for (int x : H.faces) { const Face& X = S.f[(size_t)x]; if (X.s.kind == Surf::Plane && norm(cross(X.s.f.z, n)) < 1e-9 && std::fabs(dot(X.s.f.o - o, n)) <= 1e-9 * size) throw FastError("none", "within the border is a piece of the face round it: no hole");
        bool out = false; for (const Ring& r : X.rings) for (const Half& h : r.h) for (double t : {0.0, 0.5, 1.0}) out = out || dot(ftidy::along(S.e[(size_t)h.e], t) - o, n) > 1e-7 * size;
        if (out && !rim(x)) throw FastError("none", "what is within the border stands out past it: no hole"); } } }
  const double v = fastVolume(plugOf(S, H)); if (!(v > 0)) throw FastError("none", "this is no hole: it stands out"); std::sort(H.faces.begin(), H.faces.end()); return H; }

inline Solid filled(const Solid& S, const Hole& H) {
  Solid R = S; std::vector<char> gone(S.f.size(), 0); for (int f : H.faces) gone[(size_t)f] = 1; std::vector<Face> F; for (size_t f = 0; f < S.f.size(); ++f) { if (gone[f]) continue; Face x; x.s = S.f[f].s; x.flip = S.f[f].flip; for (size_t r = 0; r < S.f[f].rings.size(); ++r) { bool m = false; for (const auto& q : H.mouths) m = m || (q[0] == (int)f && q[1] == (int)r); if (!m) x.rings.push_back(S.f[f].rings[r]); } F.push_back(std::move(x)); } R.f = std::move(F); ftidy::compact(R); std::string why; if (!fastCheck(R, &why)) throw FastError("check", "what is filled is not sound: " + why); return R; }

inline std::vector<Solid> withHoles(const Solid& S, const Hole& H, const std::vector<Affine>& places, bool keep) {
  const Solid plug = plugOf(S, H), base = keep ? S : filled(S, H); if (places.empty()) return {base}; std::vector<Solid> T; ManyOptions o; o.bo.merge = 1; for (const Affine& m : places) { const Solid t = mapped(plug, m); double in = 0; for (const Solid& s : commonMany({base, t}, o).s) in += fastVolume(s); if (!(in > 1e-9 * fastVolume(t))) throw FastError("miss", "the hole would lie where there is nothing, or where one is already"); T.push_back(t); }
  Many m = subtractMany(base, T, o); std::vector<Solid> r; for (Solid& s : m.s) for (Solid& x : asSolids(s)) r.push_back(std::move(x)); if (r.empty()) throw FastError("empty", "nothing is left"); return r; }

// wide: past the end of a row, what goes on smoothly there belongs to it too, whatever its radius (a row that runs into a larger rounding has no end of its own)
namespace ffeat {
// which edges are smooth (the two faces go on in one another), and which faces are roundings: not flat, smooth over two edges or more
struct Smooth { std::vector<std::array<int, 2>> ef; std::vector<char> e; std::vector<int> n; };
inline Smooth smoothOf(const Solid& S) { Smooth m; m.ef = ftidy::facesOf(S); m.e.assign(m.ef.size(), 0); m.n.assign(S.f.size(), 0); auto normal = [&](int f, const P3& p) { const Surf& s = S.f[(size_t)f].s; const UV q = s.nearest(p); return s.normal(q.u, q.v); };
  for (size_t e = 0; e < m.ef.size(); ++e) { const int a = m.ef[e][0], b = m.ef[e][1]; if (a < 0 || b < 0 || a == b) continue; bool sm = true; for (double t : {0.2, 0.5, 0.8}) { const P3 p = ftidy::along(S.e[e], t); if (norm(cross(normal(a, p), normal(b, p))) > 0.02) { sm = false; break; } } if (sm) { m.e[e] = 1; ++m.n[(size_t)a]; ++m.n[(size_t)b]; } } return m; }
inline bool rounding(const Solid& S, const Smooth& m, int f) { return S.f[(size_t)f].s.kind != Surf::Plane && m.n[(size_t)f] >= 2; }
// are the faces that are not flat all round one axis (a stepped or sunk hole, one with a raised or rounded rim, a round post with its roundings)
inline bool roundOne(const Solid& S, const std::vector<int>& l) {
  const double e = 1e-6 * boxOf(S).size(); bool has = false; P3 o, z; for (int f : l) { const Surf& s = S.f[(size_t)f].s; if (s.kind == Surf::Plane) continue; if (s.kind == Surf::BSpline) return false;
    if (s.kind == Surf::Sphere) { if (has) { const P3 d = s.f.o - o; if (norm(d - z * dot(d, z)) > e) return false; } continue; } const P3 a = unit(s.f.z);
    if (!has) { has = true; o = s.f.o; z = a; continue; } const P3 d = s.f.o - o; if (std::fabs(std::fabs(dot(a, z)) - 1) > 1e-9 || norm(d - z * dot(d, z)) > e) return false; } return true; }
// a hole that has other things in it (a post on its floor, a hole in its floor): a pocket. Not a hole all round one axis
inline bool pocket(const Solid& S, const Hole& H) {
  if (roundOne(S, H.faces)) return false; const auto in = insideRings(S); for (int f : H.faces) if (S.f[(size_t)f].s.kind == Surf::Plane) for (size_t r = 0; r < S.f[(size_t)f].rings.size(); ++r) if (in[(size_t)f][r]) return true; return false; }

}  // namespace ffeat
inline std::vector<int> featureAt(const Solid& S, int face, bool wide = false) {
  if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); try { const Hole H = holeAt(S, face); if (!ffeat::pocket(S, H) || !ffeat::rounding(S, ffeat::smoothOf(S), face)) return H.faces; } catch (const FastError& e) { if (e.kind == "input") throw; } const auto ef = ftidy::facesOf(S);  // (a rounding in a pocket that has other things in it: that rounding, not all of the pocket)
  if (S.f[(size_t)face].s.kind == Surf::Plane) { std::set<int> seen; for (const auto& e : ef) if ((e[0] == face) != (e[1] == face)) { const int g = e[0] == face ? e[1] : e[0]; if (g < 0 || S.f[(size_t)g].s.kind == Surf::Plane || !seen.insert(g).second) continue; try { const Hole h = holeAt(S, g); if (std::find(h.faces.begin(), h.faces.end(), face) != h.faces.end()) return h.faces; } catch (const FastError&) {} } return {face}; }  // (a floor, a step: of the hole whose wall stands on it)
  std::vector<std::vector<int>> of(S.f.size()); for (size_t e = 0; e < ef.size(); ++e) for (int k = 0; k < 2; ++k) if (ef[e][k] >= 0 && ef[e][0] != ef[e][1]) of[(size_t)ef[e][k]].push_back((int)e); auto normal = [&](int f, const P3& p) { const Surf& s = S.f[(size_t)f].s; const UV q = s.nearest(p); return s.normal(q.u, q.v); }; auto smooth = [&](int e) { for (double t : {0.2, 0.5, 0.8}) { const P3 p = ftidy::along(S.e[(size_t)e], t); if (norm(cross(normal(ef[(size_t)e][0], p), normal(ef[(size_t)e][1], p))) > 0.02) return false; } return true; };
  auto radius = [&](int f) { const Surf& s = S.f[(size_t)f].s; return s.kind == Surf::Cylinder || s.kind == Surf::Sphere ? s.r : s.kind == Surf::Torus ? s.r2 : -1.0; };  // (of a free form it is not told: it goes along)
  auto rounding = [&](int f) { int n = 0; for (int e : of[(size_t)f]) n += smooth(e); return n >= 2; };  // (two rows that run into one another at a corner of the solid: neither ends by itself)
  auto across = [&](int e, int f) { const Surf& s = S.f[(size_t)f].s; const Edge& E = S.e[(size_t)e]; return s.kind == Surf::Cylinder ? E.c.kind != Curve::Line : s.kind == Surf::Torus ? E.c.kind == Curve::Circle && std::fabs(E.c.r - s.r2) <= 1e-3 * s.r2 && std::fabs(dot(E.c.f.z, s.f.z)) < 1e-3 : false; };
  std::set<int> in{face}; std::vector<int> todo{face}; while (!todo.empty()) { const int f = todo.back(); todo.pop_back(); for (int e : of[(size_t)f]) { const int g = ef[(size_t)e][0] == f ? ef[(size_t)e][1] : ef[(size_t)e][0]; if (g < 0 || in.count(g) || S.f[(size_t)g].s.kind == Surf::Plane) continue; const double a = radius(f), b = radius(g); const bool alike = a > 0 && b > 0 && std::fabs(a - b) <= 1e-3 * a; if (smooth(e) ? a > 0 && b > 0 && !alike && !(wide && (across(e, f) || across(e, g))) : !(alike && rounding(g) && rounding(f))) continue; in.insert(g); todo.push_back(g); } }
  return {in.begin(), in.end()}; }

namespace ffeat {
// S without the roundings of `band`, those of `net` that hang on them made again. T: S without all of the net. A rounding is made again on the edge of T between the two faces it lay between,
// those first that others run along (`runs on` below); what filled the corners comes with them. Held against S in the end: past where the band was, every face is where it was, and
// nothing new is there. Refused: redo
inline Solid bandOnly(const Solid& S, const std::vector<int>& band, const std::vector<int>& net, Solid T) {
  const double size = boxOf(S).size(), e = 1e-6 * size; auto no = [](const char* w) { throw FastError("redo", w); }; const std::set<int> go(band.begin(), band.end()), in(net.begin(), net.end()); const Smooth m = smoothOf(S);
  auto one = [&](const Face& A, const Face& B) { const Surf &a = A.s, &b = B.s; if (a.kind != b.kind || a.kind == Surf::BSpline) return false; const P3 d = b.f.o - a.f.o, z = a.f.z; if (a.kind == Surf::Sphere) return norm(d) <= e && std::fabs(a.r - b.r) <= e; if (norm(cross(z, b.f.z)) > 1e-7) return false; const double up = dot(z, b.f.z) > 0 ? 1 : -1;
    if (a.kind == Surf::Plane) return std::fabs(dot(d, z)) <= e && (up > 0) == (A.flip == B.flip); if (norm(d - z * dot(d, z)) > e) return false; if (a.kind == Surf::Cylinder) return std::fabs(a.r - b.r) <= e && A.flip == B.flip; if (a.kind == Surf::Torus) return norm(d) <= e && std::fabs(a.r - b.r) <= e && std::fabs(a.r2 - b.r2) <= e; return std::fabs(a.r + dot(d, z) * std::tan(a.r2) - b.r) <= e && std::fabs(a.r2 - up * b.r2) <= 1e-7; };
  auto across = [&](int k, int f) { const Surf& s = S.f[(size_t)f].s; const Edge& E = S.e[(size_t)k]; return s.kind == Surf::Cylinder ? E.c.kind != Curve::Line : !(E.c.kind == Curve::Circle && norm(cross(E.c.f.z, s.f.z)) < 1e-3); };
  // the rows: a face, the two it lies between, and the chain it is of (rows of one radius that go on in one another, over what fills a corner too)
  struct Row { int f, a, b; double r; P3 p; }; std::vector<Row> rows; std::vector<int> lot(S.f.size()); std::iota(lot.begin(), lot.end(), 0); auto radius = [&](int f) { const Surf& s = S.f[(size_t)f].s; return s.kind == Surf::Cylinder || s.kind == Surf::Sphere ? s.r : s.kind == Surf::Torus ? s.r2 : -1.0; };
  for (size_t k = 0; k < m.ef.size(); ++k) { const int a = m.ef[k][0], b = m.ef[k][1]; if (!m.e[k] || !in.count(a) || !in.count(b) || go.count(a) || go.count(b)) continue; if (std::fabs(radius(a) - radius(b)) <= 1e-3 * radius(a)) lot[(size_t)ftidy::rootOf(lot, a)] = ftidy::rootOf(lot, b); }
  for (int f : net) { const Surf& s = S.f[(size_t)f].s; if (go.count(f) || (s.kind != Surf::Cylinder && s.kind != Surf::Torus)) continue; std::set<int> side; for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) if (m.e[(size_t)h.e] && !across(h.e, f)) side.insert(m.ef[(size_t)h.e][0] == f ? m.ef[(size_t)h.e][1] : m.ef[(size_t)h.e][0]);
    if (side.size() != 2) no("what is to be rounded again does not lie between two faces"); Row w{f, *side.begin(), *side.rbegin(), radius(f), {}}; UV q; if (!faceDomain(S, f).inside(q, w.p)) no("a rounding of no width"); rows.push_back(w); }
  std::map<int, int> depth; for (const Row& w : rows) depth[ftidy::rootOf(lot, w.f)] = 0; for (size_t round = 0, more = 1; more; ++round) { more = 0; if (round > depth.size() + 1) no("roundings that run along one another in a ring"); for (const Row& w : rows) for (int g : {w.a, w.b}) { if (!in.count(g) || go.count(g)) continue; const auto it = depth.find(ftidy::rootOf(lot, g)); if (it == depth.end()) no("a rounding along what fills a corner"); int& d = depth[ftidy::rootOf(lot, w.f)]; if (d <= it->second) { d = it->second + 1; more = 1; } } }
  int last = 0; for (const auto& d : depth) last = std::max(last, d.second);
  for (int k = 0; k <= last; ++k) { const Smooth t = smoothOf(T); std::map<int, double> pick; for (const Row& w : rows) { if (depth[ftidy::rootOf(lot, w.f)] != k || go.count(w.a) || go.count(w.b)) continue; int best = -1; double bd = 1e300;  // (along the band itself: it goes with it)
      for (size_t x = 0; x < T.e.size(); ++x) { const int a = t.ef[x][0], b = t.ef[x][1]; if (a < 0 || b < 0 || a == b || t.e[x]) continue; const Face &A = T.f[(size_t)a], &B = T.f[(size_t)b], &C = S.f[(size_t)w.a], &D = S.f[(size_t)w.b]; if (!(one(A, C) && one(B, D)) && !(one(A, D) && one(B, C))) continue; double d; closestOnCurve(T.e[x].c, T.e[x].t0, T.e[x].t1, w.p, &d); if (d < bd) { bd = d; best = (int)x; } }
      if (best < 0) no("the edge of a rounding is not there without the others"); pick[best] = w.r; }
    if (pick.empty()) continue; std::vector<FilletPick> p; for (const auto& x : pick) p.push_back({x.first, x.second}); T = fastFillet(T, p); }
  double far = 0; for (int f : net) far = std::max(far, 3 * radius(f)); Solid B = S; B.f.clear(); std::set<int> at; for (int f : band) { B.f.push_back(S.f[(size_t)f]); for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) { at.insert(S.e[(size_t)h.e].v0); at.insert(S.e[(size_t)h.e].v1); } } ftidy::compact(B);
  auto beside = [&](int f) { for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) if (at.count(S.e[(size_t)h.e].v0) || at.count(S.e[(size_t)h.e].v1)) return true; return false; };
  const NearestPlace toS(S), toT(T), toB(B); auto held = [&](const Solid& X, int f, const NearestPlace& Y, bool all) { for (const Spot& z : gridOn(X, f, 4, 4)) if (z.on && Y(z.f.o, 2 * e).d > e && (all || toB(z.f.o, 1.01 * far).d > far)) no("past what went a face is not where it was"); };
  for (size_t f = 0; f < S.f.size(); ++f) if (!go.count((int)f)) held(S, (int)f, toT, !beside((int)f)); for (size_t f = 0; f < T.f.size(); ++f) held(T, (int)f, toS, false);
  for (const Row& w : rows) { if (go.count(w.a) || go.count(w.b)) continue; bool there = false; for (const Face& x : T.f) there = there || one(x, S.f[(size_t)w.f]); if (!there) no("a rounding is not there again"); } return T; }
inline void sound(const Solid& S, Solid& R) { std::string why; if (!fastCheck(R, &why)) throw FastError("check", "what is left is not sound: " + why); R.unit = S.unit; R.unitInMetres = S.unitInMetres; }
// do the faces of the list make one wall, whatever its form (a pipe in two halves, a post of any outline): where they go on in one another they do so with one curvature, and what goes with
// them unasked meets them in corners only. A rounding does not: over its edge the curvature jumps. So a rib is not one wall, even with a sharp top
inline bool wallOne(const Solid& S, const Smooth& m, const std::vector<int>& l) {
  std::vector<char> in(S.f.size(), 0); for (int f : l) in[(size_t)f] = 1;
  for (size_t e = 0; e < m.ef.size(); ++e) { const int a = m.ef[e][0], b = m.ef[e][1]; if (a < 0 || b < 0 || a == b || !m.e[e] || (!in[(size_t)a] && !in[(size_t)b])) continue; if (!in[(size_t)a] || !in[(size_t)b] || edgeJoin(S, (int)e).grade != 2) return false; } return true; }
// S without the faces of the list, asked for by `face`; gone: all that went. Flat faces that nothing but the list goes round go with it, unasked: the top of a round post, which is one thing
// with its wall; but also the sides and the top of a rib. By one of its roundings a rib is not taken off
inline Solid leftOut(const Solid& S, int face, const std::vector<int>& l, std::vector<int>* gone = nullptr) {
  std::vector<int> id, all; Solid R = withoutFaces(S, l, &id); sound(S, R); std::vector<char> on(S.f.size(), 0); for (int g : id) on[(size_t)g] = 1; for (size_t g = 0; g < S.f.size(); ++g) if (!on[g]) all.push_back((int)g);
  const Smooth m = smoothOf(S); if (all.size() > l.size() && rounding(S, m, face) && !roundOne(S, all) && !wallOne(S, m, l)) throw FastError("gone", "what the roundings go round would go with them"); if (gone) *gone = all; return R; }
}  // namespace ffeat

inline Solid withoutFeature(const Solid& S, int face, std::vector<int>* gone = nullptr) {
  const std::vector<int> l = featureAt(S, face); try { return ffeat::leftOut(S, face, l, gone); } catch (const FastError&) {
    const std::vector<int> w = featureAt(S, face, true); if (w.size() > l.size()) try { std::vector<int> all; const Solid T = ffeat::leftOut(S, face, w, &all); if (all.size() == w.size()) try { Solid R = ffeat::bandOnly(S, l, w, T); ffeat::sound(S, R); if (gone) *gone = l; return R; } catch (const FastError&) {} if (gone) *gone = all; return T; } catch (const FastError&) {}
    if (l.size() < 2) throw; try { return ffeat::leftOut(S, face, {face}, gone); } catch (const FastError&) {} throw; } }

}  // namespace fb
