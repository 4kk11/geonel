// fast/fb_tidy.hpp — a solid of the fast B-rep made simpler, its shape kept.
//
//   dropSpecks(S, len)    shells that fit in a box of the size len are left out; how many
//   dropSlivers(S, len)   edges shorter than len become one vertex, faces of two edges less than len apart become one edge.
//                         Nothing moves by more than len; the ends and the edges say in their tol by how much. True: something was
//                         done, and the solid passed fastCheck (else S stays as it was)
//   mergeFaces(S, tol, planesOnly)    faces that meet in an edge and lie on one surface (the same plane, cylinder, cone, sphere, torus within
//                         tol; free form: the same numbers) become one face, and the edges that went on in one line or circle
//                         across a vertex that is no longer needed become one edge. How many faces fewer; a group whose face
//                         does not pass fastCheck stays as it was. only: at least one of the two faces is marked there. kept: which faces are left.
//                         same: only faces that have one number there. A sheet (edges of one face) keeps its rim
//
//   piecesOf(S, f)        which piece of its region each ring of the face bounds (-1: a pole): more than one piece where the region
//                         hangs together nowhere (two rings side by side in one plane). Not told of a torus and the like: one
//   splitPieces(S, from)  such faces become one face a piece: a STEP file has one outer border a face, and others read such a one
//                         as a broken solid. How many faces more; from: which face each one was
//
// Where a reader has a tolerance of its own that is coarser than the solid's (Rhino 8: 1e-3 mm), an edge or a face below it
// is not read as one: hence dropSlivers, before the STEP file is written (WriteOptions::sliver).
#pragma once
#include "fb_check.hpp"
#include <array>
#include <cstdlib>
#include <map>
#include <numeric>
#include <set>

namespace fb {

namespace ftidy {

inline int rootOf(std::vector<int>& g, int i) { while (g[(size_t)i] != i) i = g[(size_t)i] = g[(size_t)g[(size_t)i]]; return i; }
inline std::vector<std::array<int, 2>> facesOf(const Solid& S) { std::vector<std::array<int, 2>> r(S.e.size(), {-1, -1}); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& q : S.f[f].rings) for (const Half& h : q.h) r[(size_t)h.e][h.rev] = (int)f; return r; }
inline P3 along(const Edge& e, double k) { return e.c.eval(e.t0 + k * (e.t1 - e.t0)); }
inline bool shorter(const Edge& e, double len) { if (!(dist(e.c.eval(e.t0), e.c.eval(e.t1)) < len)) return false; P3 a = e.c.eval(e.t0); double l = 0; for (int i = 1; i <= 8; ++i) { const P3 b = along(e, i / 8.0); l += dist(a, b); a = b; if (!(l < len)) return false; } return true; }

// vertices, edges that nothing uses are left out
inline void compact(Solid& S) {
  std::vector<int> ne(S.e.size(), -1), nv(S.v.size(), -1); std::vector<char> ue(S.e.size(), 0), uv(S.v.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) { if (r.pole >= 0) uv[(size_t)r.pole] = 1; for (const Half& h : r.h) ue[(size_t)h.e] = 1; }
  for (size_t e = 0; e < S.e.size(); ++e) if (ue[e]) uv[(size_t)S.e[e].v0] = uv[(size_t)S.e[e].v1] = 1;
  std::vector<Vertex> V; std::vector<Edge> E; for (size_t i = 0; i < S.v.size(); ++i) if (uv[i]) { nv[i] = (int)V.size(); V.push_back(S.v[i]); }
  for (size_t i = 0; i < S.e.size(); ++i) if (ue[i]) { ne[i] = (int)E.size(); E.push_back(std::move(S.e[i])); E.back().v0 = nv[(size_t)E.back().v0]; E.back().v1 = nv[(size_t)E.back().v1]; }
  for (Face& f : S.f) for (Ring& r : f.rings) { if (r.pole >= 0) r.pole = nv[(size_t)r.pole]; for (Half& h : r.h) h.e = ne[(size_t)h.e]; } S.v = std::move(V); S.e = std::move(E); }

// A ring that bounds a hole hangs together with what is above its topmost point: from there the scan line goes through the region to the next ring. So each ring is asked for the
// ring over it, at a place near its top where the line meets no corner; what sees the end of the surface above (or below) it hangs together there
inline std::vector<int> piecesOf(const Solid& S, int f) {
  const Face& F = S.f[(size_t)f]; std::vector<int> r(F.rings.size(), -1), at; for (size_t i = 0; i < F.rings.size(); ++i) if (!F.rings[i].h.empty()) { r[i] = 0; at.push_back((int)i); } if (at.size() < 2) return r;
  const Domain D = faceDomain(S, f); const size_t n = D.loops.size(); if (n != at.size() || D.Ty > 0) return r; { bool winds = false; int outer = 0; for (const auto& l : D.loops) { winds = winds || l.wx; double A = 0; const UV& o = l.q[0]; for (size_t k = 0; k + 1 < l.q.size(); ++k) A += (l.q[k].u - o.u) * (l.q[k + 1].v - o.v) - (l.q[k].v - o.v) * (l.q[k + 1].u - o.u); outer += A * D.left > 0; } if (!winds && outer < 2 && F.s.kind != Surf::Sphere && F.s.kind != Surf::BSpline) return r; }  // (one ring that goes round it from outside)
  std::vector<int> g(n + 2); std::iota(g.begin(), g.end(), 0); auto join = [&](int a, int b) { g[(size_t)rootOf(g, a)] = rootOf(g, b); };
  std::vector<Domain::Cross> c; for (size_t i = 0; i < n; ++i) { const auto& l = D.loops[i]; const size_t m = l.q.size() - 1; size_t t = 0; for (size_t k = 0; k < m; ++k) if (l.q[k].v > l.q[t].v) t = k; int asked = 0; bool told = false;
    for (size_t k = 0; k < m && asked < 6; ++k) { const size_t j = (t + (k % 2 ? m - 1 - k / 2 : k / 2)) % m; const double w = l.q[j + 1].u - l.q[j].u; if (!(std::fabs(w) > 0)) continue; ++asked; D.lines(l.q[j].u + 0.4871 * w, c); const size_t z = c.size(); bool good = z > 0; for (size_t y = 0; y + 1 < z; ++y) good = good && (c[y].dir > 0) != (c[y + 1].dir > 0); if (!good) continue; told = true;
      for (size_t y = 0; y < z; ++y) if (c[y].dir * D.left > 0) join(c[y].loop, y + 1 < z ? c[y + 1].loop : (int)n); if (c[0].dir * D.left < 0) join(c[0].loop, (int)n + 1); }
    if (!told) return r; }  // (rings that do not run round one another as those of a region do, a hole told as an outer border: left as they are)
  std::map<int, int> ix; for (size_t i = 0; i < n; ++i) { const int k = rootOf(g, (int)i); r[(size_t)at[i]] = ix.emplace(k, (int)ix.size()).first->second; } return r; }

inline int splitPieces(Solid& S, std::vector<int>* from = nullptr) {
  const size_t n = S.f.size(); if (from) { from->resize(n); std::iota(from->begin(), from->end(), 0); }
  for (size_t f = 0; f < n; ++f) { if (S.f[f].rings.size() < 2) continue; const std::vector<int> p = piecesOf(S, (int)f); const int m = 1 + *std::max_element(p.begin(), p.end()); if (m < 2 || std::count(p.begin(), p.end(), -1)) continue; std::vector<Face> F((size_t)m); for (Face& x : F) { x.s = S.f[f].s; x.flip = S.f[f].flip; } for (size_t i = 0; i < p.size(); ++i) F[(size_t)p[i]].rings.push_back(S.f[f].rings[i]);
    S.f[f] = std::move(F[0]); for (int k = 1; k < m; ++k) { S.f.push_back(std::move(F[(size_t)k])); if (from) from->push_back((int)f); } }
  return (int)(S.f.size() - n); }

}  // namespace ftidy

inline int dropSpecks(Solid& S, double len) {
  std::vector<Box> b(S.f.size()); bool any = false;  // (first the cheap question: is a face as small as that at all)
  for (size_t f = 0; f < S.f.size(); ++f) { if (S.f[f].rings.empty()) b[f] = surfBox(S.f[f].s); else for (const Ring& r : S.f[f].rings) { if (r.pole >= 0) b[f].add(S.v[(size_t)r.pole].p); for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; b[f].add(e.c.eval(e.t0)); if (b[f].size() > len) break; b[f].add(ftidy::along(e, 0.4)); b[f].add(ftidy::along(e, 0.7)); } } any = any || b[f].size() <= len; }
  if (!any) return 0;
  std::vector<int> g(S.f.size()); std::iota(g.begin(), g.end(), 0); for (const auto& e : ftidy::facesOf(S)) if (e[0] >= 0 && e[1] >= 0) g[(size_t)ftidy::rootOf(g, e[0])] = ftidy::rootOf(g, e[1]);
  std::map<int, Box> lump; for (size_t f = 0; f < S.f.size(); ++f) { Box& x = lump[ftidy::rootOf(g, (int)f)]; x.add(b[f].lo); x.add(b[f].hi); if (!S.f[f].rings.empty() && b[f].size() <= len && S.f[f].s.kind != Surf::Plane) { const Box w = faceBox(S, (int)f); x.add(w.lo); x.add(w.hi); } }
  int n = 0; std::vector<Face> keep; for (size_t f = 0; f < S.f.size(); ++f) { const int r = ftidy::rootOf(g, (int)f); if (lump[r].size() > len) keep.push_back(std::move(S.f[f])); else n += r == (int)f; }
  S.f = std::move(keep); if (n) ftidy::compact(S); return n; }

inline bool dropSlivers(Solid& S, double len, std::vector<int>* kept = nullptr) {  // kept: which face each one was
  using namespace ftidy; Solid R = S; bool done = false; if (!(len > 0)) return false; std::vector<int> id(S.f.size()); std::iota(id.begin(), id.end(), 0);
  for (int round = 0; round < 50; ++round) { bool more = false;
    for (size_t i = 0; i < R.e.size(); ++i) { const Edge E = R.e[i]; if (E.v0 == E.v1 || !shorter(E, len)) continue; const int a = E.v0, b = E.v1; const double d = dist(R.v[(size_t)a].p, R.v[(size_t)b].p) + R.v[(size_t)b].tol; R.v[(size_t)a].tol = std::max(R.v[(size_t)a].tol, d); if (R.v[(size_t)a].tol > 2 * len) return false;
      for (Edge& e : R.e) { if (e.v0 == b) e.v0 = a; if (e.v1 == b) e.v1 = a; } for (Face& f : R.f) for (Ring& r : f.rings) { if (r.pole == b) r.pole = a; const size_t n = r.h.size(); r.h.erase(std::remove_if(r.h.begin(), r.h.end(), [&](const Half& h) { return h.e == (int)i; }), r.h.end()); if (n && r.h.empty()) return false; } compact(R); more = true; break; }
    if (!more) for (size_t fi = 0; fi < R.f.size(); ++fi) { const Face& F = R.f[fi]; if (F.rings.size() != 1 || F.rings[0].h.size() != 2) continue; const Half h0 = F.rings[0].h[0], h1 = F.rings[0].h[1]; if (h0.e == h1.e) continue; const Edge &x = R.e[(size_t)h0.e], &y = R.e[(size_t)h1.e]; if (x.v0 == x.v1 || y.v0 == y.v1) continue;
        // how far apart the two are: from points of each to the chords of the other
        const int M = 32; std::vector<P3> p, q; double L = 0; for (int k = 0; k <= M; ++k) { p.push_back(along(x, k / (double)M)); q.push_back(along(y, h0.rev == h1.rev ? 1 - k / (double)M : k / (double)M)); } for (int k = 0; k < M; ++k) L = std::max(L, dist(p[(size_t)k], p[(size_t)k + 1]));
        auto far = [&](const std::vector<P3>& u, const std::vector<P3>& w) { double m = 0; for (const P3& z : u) { double b = 1e300; for (int k = 0; k < M; ++k) { const P3 c = w[(size_t)k + 1] - w[(size_t)k]; const double cc = dot(c, c), t = cc > 0 ? std::min(std::max(dot(z - w[(size_t)k], c) / cc, 0.0), 1.0) : 0; b = std::min(b, dist(z, w[(size_t)k] + c * t)); } m = std::max(m, b); if (m > len) break; } return m; };
        const double d = std::max(far(p, q), far(q, p)); if (!(d < len)) continue; const int keep = h0.e, gone = h1.e; const bool same = h0.rev != h1.rev;  // (round the face the one runs on, the other back: they run the same way in space when their halves differ)
        R.e[(size_t)keep].tol = std::max(x.tol, y.tol) + d; R.f.erase(R.f.begin() + (long long)fi); id.erase(id.begin() + (long long)fi); for (Face& f : R.f) for (Ring& r : f.rings) for (Half& h : r.h) if (h.e == gone) { h.e = keep; h.rev = same ? h.rev : !h.rev; } compact(R); more = true; break; }
    if (!more) break; done = true; }
  if (!done) return false;
  for (Edge& e : R.e) for (int k = 0; k < 2; ++k) { Vertex& w = R.v[(size_t)(k ? e.v1 : e.v0)]; w.tol = std::max(w.tol, dist(w.p, e.c.eval(k ? e.t1 : e.t0))); }
  // an edge whose two ends became one vertex while its curve does not come back (the long side of a small triangle whose two short sides were dropped):
  // as a closed edge it is written with no length, or not at all. Then nothing is dropped, and the solid is written as it is
  for (const Edge& e : R.e) { if (e.v0 != e.v1) continue; double run = 0; P3 q = e.c.eval(e.t0); for (int k = 1; k <= 16; ++k) { const P3 n = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 16); run += dist(q, n); q = n; }
    if (dist(e.c.eval(e.t0), e.c.eval(e.t1)) > 0.5 * run) return false; }
  if (!fastCheck(R)) return false; S = std::move(R); if (kept) *kept = std::move(id); return true; }

namespace ftidy {

// is face b on the surface of face a, for all of the size of b; the outsides agree too
inline bool oneSurface(const Face& A, const Face& B, double size, double tol) {
  const Surf &a = A.s, &b = B.s; if (a.kind != b.kind) return false; const double c = dot(a.f.z, b.f.z), bend = norm(cross(a.f.z, b.f.z)) * size; 
  auto axis = [&](const P3& p) { const P3 d = p - a.f.o; return norm(d - a.f.z * dot(d, a.f.z)); };
  switch (a.kind) {
    case Surf::Plane: return bend <= tol && (A.flip != B.flip) == (c < 0);
    case Surf::Cylinder: return bend <= tol && std::fabs(a.r - b.r) <= tol && axis(b.f.o) <= tol && A.flip == B.flip;
    case Surf::Sphere: return std::fabs(a.r - b.r) <= tol && dist(a.f.o, b.f.o) <= tol && A.flip == B.flip;
    case Surf::Torus: return bend <= tol && std::fabs(a.r - b.r) <= tol && std::fabs(a.r2 - b.r2) <= tol && dist(a.f.o, b.f.o) <= tol && A.flip == B.flip;
    case Surf::Cone: { if (std::fabs(std::tan(a.r2)) < 1e-6 || std::fabs(std::tan(b.r2)) < 1e-6) return false; const P3 pa = a.f.o - a.f.z * (a.r / std::tan(a.r2)), pb = b.f.o - b.f.z * (b.r / std::tan(b.r2)); const double r2 = c < 0 ? -b.r2 : b.r2; return bend <= tol && std::fabs(a.r2 - r2) * size <= tol && dist(pa, pb) <= tol && A.flip == B.flip; }
    case Surf::BSpline: { if (A.flip != B.flip || a.ku.t != b.ku.t || a.kv.t != b.kv.t || a.cp.size() != b.cp.size() || a.w != b.w) return false; for (size_t i = 0; i < a.cp.size(); ++i) if (a.cp[i].x != b.cp[i].x || a.cp[i].y != b.cp[i].y || a.cp[i].z != b.cp[i].z) return false; return true; } }
  return false; }

// the edge y goes on where x ends, in the same line or circle: x is made to hold both
inline bool goOn(Edge& x, const Edge& y, bool xEnd, bool yEnd, double tol) {  // xEnd: they meet at the end (t1) of x
  if (x.c.kind != y.c.kind || x.c.kind == Curve::BSpline || x.c.kind == Curve::Chain) return false; const Curve& c = x.c; const P3 far = y.c.eval(yEnd ? y.t0 : y.t1), mid = along(y, 0.5); const double lim = std::max({tol, x.tol, y.tol});
  if (c.kind == Curve::Line) { const double t = dot(far - c.f.o, c.f.x); if (dist(c.eval(t), far) > lim || (xEnd ? !(t > x.t1) : !(t < x.t0))) return false; (xEnd ? x.t1 : x.t0) = t; }
  else { if (std::fabs(c.r - y.c.r) > lim || std::fabs(c.r2 - y.c.r2) > lim || dist(c.f.o, y.c.f.o) > lim) return false; const double w = y.t1 - y.t0, s = xEnd ? x.t1 : x.t0, n = xEnd ? s + w : s - w; if (std::fabs(n - (xEnd ? x.t0 : x.t1)) > TWO_PI * (1 + 1e-9)) return false;
    if (dist(c.eval(n), far) > 2 * lim || dist(c.eval(0.5 * (s + n)), mid) > 2 * lim) return false; (xEnd ? x.t1 : x.t0) = n; }  // (an ellipse in another frame: the parameters do not agree, and it is left)
  x.tol = lim; (xEnd ? x.v1 : x.v0) = yEnd ? y.v0 : y.v1; return true; }

}  // namespace ftidy

inline int mergeFaces(Solid& S, double tol, bool planesOnly = false, const std::vector<char>* only = nullptr, std::vector<int>* kept = nullptr, const std::vector<int>* same = nullptr) {
  using namespace ftidy; const int nf = (int)S.f.size(); if (kept) { kept->resize((size_t)nf); std::iota(kept->begin(), kept->end(), 0); } if (nf < 2) return 0; const auto ef = facesOf(S); std::vector<int> g((size_t)nf); std::iota(g.begin(), g.end(), 0); std::vector<Box> fb_((size_t)nf); std::vector<char> hv((size_t)nf, 0);
  auto box = [&](int f) -> const Box& { if (!hv[(size_t)f]) { hv[(size_t)f] = 1; fb_[(size_t)f] = faceBox(S, f); } return fb_[(size_t)f]; }; bool any = false, open = false;
  for (size_t e = 0; e < S.e.size(); ++e) { const int a = ef[e][0], b = ef[e][1]; if (a < 0 || b < 0) { open = true; continue; } if (a == b || (same && (*same)[(size_t)a] != (*same)[(size_t)b]) || S.f[(size_t)a].s.kind != S.f[(size_t)b].s.kind || (planesOnly && S.f[(size_t)a].s.kind != Surf::Plane) || (only && !(*only)[(size_t)a] && !(*only)[(size_t)b])) continue; const int ra = rootOf(g, a), rb = rootOf(g, b); if (ra == rb) continue; const double size = std::max(box(a).size(), box(b).size());
    // (the face the group has its surface from is asked, so that a row of small steps does not add up)
    if (!oneSurface(S.f[(size_t)ra], S.f[(size_t)b], size, tol) || !oneSurface(S.f[(size_t)rb], S.f[(size_t)a], size, tol)) continue; if (S.f[(size_t)a].s.kind == Surf::Plane) { bool on = true; for (double k : {0.0, 1.0, 0.5}) { const P3 p = along(S.e[e], k); for (int f : {ra, rb}) { const Frame& q = S.f[(size_t)f].s.f; if (std::fabs(dot(p - q.o, q.z)) > std::max(tol, S.e[e].tol)) on = false; } } if (!on) continue; }
    g[(size_t)std::max(ra, rb)] = std::min(ra, rb); any = true; }
  if (!any) return 0;
  std::map<int, std::vector<int>> grp; for (int f = 0; f < nf; ++f) grp[rootOf(g, f)].push_back(f); std::vector<const std::vector<int>*> G; for (const auto& x : grp) if (x.second.size() > 1) G.push_back(&x.second);
  // the solid with these groups merged
  auto make = [&](const std::vector<const std::vector<int>*>& todo, Solid& R) {
    R = S; std::vector<int> of((size_t)nf, -1); for (size_t i = 0; i < todo.size(); ++i) for (int f : *todo[i]) of[(size_t)f] = (int)i; std::vector<char> gone(S.e.size(), 0), touched(S.v.size(), 0); for (size_t e = 0; e < S.e.size(); ++e) { const int a = ef[e][0], b = ef[e][1]; if (a >= 0 && b >= 0 && a != b && of[(size_t)a] >= 0 && of[(size_t)a] == of[(size_t)b]) { gone[e] = 1; touched[(size_t)S.e[e].v0] = touched[(size_t)S.e[e].v1] = 1; } }
    struct H { Half h; int next; int face; }; std::vector<H> h; std::vector<int> use[2] = {std::vector<int>(S.e.size(), -1), std::vector<int>(S.e.size(), -1)}; for (int f = 0; f < nf; ++f) for (const Ring& r : S.f[(size_t)f].rings) { const int b = (int)h.size(), n = (int)r.h.size(); for (int i = 0; i < n; ++i) { const Half x = r.h[(size_t)i]; use[x.rev][(size_t)x.e] = b + i; h.push_back({x, b + (i + 1) % n, f}); } }
    std::vector<char> seen(h.size(), 0), left(S.v.size(), 0), out((size_t)nf, 0); for (size_t e = 0; e < S.e.size(); ++e) if (!gone[e]) left[(size_t)S.e[e].v0] = left[(size_t)S.e[e].v1] = 1;
    // (the halves of each group and the edges gone inside it, in their order: a group looks at its own, not at all of the solid's)
    std::vector<std::vector<int>> hs(todo.size()), es(todo.size()); for (size_t i = 0; i < h.size(); ++i) if (of[(size_t)h[i].face] >= 0) hs[(size_t)of[(size_t)h[i].face]].push_back((int)i); for (size_t e = 0; e < S.e.size(); ++e) if (gone[e]) es[(size_t)of[(size_t)ef[e][0]]].push_back((int)e);
    for (size_t qi = 0; qi < todo.size(); ++qi) { const auto* q = todo[qi]; const int f0 = (*q)[0]; Face& F = R.f[(size_t)f0]; std::vector<Ring> rings; std::set<int> poles; for (int f : *q) { if (f != f0) out[(size_t)f] = 1; for (const Ring& r : S.f[(size_t)f].rings) if (r.h.empty()) { rings.push_back(r); poles.insert(r.pole); } }
      for (const int hi : hs[qi]) { const size_t i = (size_t)hi; if (seen[i] || gone[(size_t)h[i].h.e]) continue; Ring r; int j = (int)i; size_t guard = 0; do { seen[(size_t)j] = 1; r.h.push_back(h[(size_t)j].h); j = h[(size_t)j].next; while (gone[(size_t)h[(size_t)j].h.e] && guard++ < 4 * h.size()) { const Half x = h[(size_t)j].h; j = h[(size_t)use[!x.rev][(size_t)x.e]].next; } if (guard++ > 4 * h.size()) return false; } while (j != (int)i); rings.push_back(std::move(r)); }
      if (F.s.kind == Surf::Cone) { const P3 ap = F.s.f.o - F.s.f.z * (F.s.r / std::tan(F.s.r2)); for (const int e : es[qi]) for (int v : {S.e[(size_t)e].v0, S.e[(size_t)e].v1}) if (!left[(size_t)v] && !poles.count(v) && dist(S.v[(size_t)v].p, ap) <= std::max(10 * tol, 2 * S.v[(size_t)v].tol)) { poles.insert(v); Ring r; r.pole = v; rings.push_back(r); } }
      if (rings.empty() && F.s.kind != Surf::Sphere && F.s.kind != Surf::Torus && !(F.s.kind == Surf::BSpline && F.s.closedU && F.s.closedV)) return false;
      F.rings = std::move(rings); }
    std::vector<Face> keep; for (int f = 0; f < nf; ++f) if (!out[(size_t)f]) keep.push_back(std::move(R.f[(size_t)f])); R.f = std::move(keep);
    // vertices that only join two parts of one curve now
    // (the edges left at each vertex, kept as edges join; the halves of the edges joined away taken out of the rings once, at the end)
    std::vector<std::set<int>> at(R.v.size()); for (size_t e = 0; e < R.e.size(); ++e) if (!gone[e]) { at[(size_t)R.e[e].v0].insert((int)e); at[(size_t)R.e[e].v1].insert((int)e); } std::vector<char> away(R.e.size(), 0); bool joined = false;
    for (size_t v = 0; v < touched.size(); ++v) { if (!touched[v] || !left[v] || at[v].size() != 2) continue; const int a = *at[v].begin(), b = *std::next(at[v].begin()); if (R.e[(size_t)a].v0 == R.e[(size_t)a].v1 || R.e[(size_t)b].v0 == R.e[(size_t)b].v1) continue;
      Edge x = R.e[(size_t)a]; const bool ae = x.v1 == (int)v, be = R.e[(size_t)b].v1 == (int)v; if (!goOn(x, R.e[(size_t)b], ae, be, tol)) continue;
      for (int e : {a, b}) for (int w : {R.e[(size_t)e].v0, R.e[(size_t)e].v1}) at[(size_t)w].erase(e); R.e[(size_t)a] = std::move(x); gone[(size_t)b] = 1; away[(size_t)b] = 1; joined = true; at[(size_t)R.e[(size_t)a].v0].insert(a); at[(size_t)R.e[(size_t)a].v1].insert(a); }
    if (joined) for (Face& f : R.f) for (Ring& r : f.rings) r.h.erase(std::remove_if(r.h.begin(), r.h.end(), [&](const Half& z) { return away[(size_t)z.e] != 0; }), r.h.end());
    compact(R); return true; };
  auto sound = [&](const std::vector<const std::vector<int>*>& todo, Solid& R) { if (!make(todo, R)) return false; std::vector<char> look(R.f.size(), 0); int k = 0; std::set<int> first; for (const auto* q : todo) first.insert((*q)[0]); std::set<int> all; for (const auto* q : todo) all.insert(q->begin(), q->end());
    for (int f = 0; f < nf; ++f) { if (all.count(f) && !first.count(f)) continue; look[(size_t)k++] = first.count(f) ? 1 : 0; } CheckOptions o; o.faces = &look; o.sheet = open; std::string why; const bool ok = fastCheck(R, &why, o); if (!ok && std::getenv("FBG")) std::fprintf(stderr, "merge: %s\n", why.c_str()); return ok; };
  Solid R; std::vector<const std::vector<int>*> good = G; if (!sound(G, R)) { good.clear(); if (G.size() > 1) for (const auto* q : G) { auto t = good; t.push_back(q); Solid T; if (sound(t, T)) { good = t; R = std::move(T); } } if (good.empty()) return 0; }
  if (kept) { std::set<int> gone; for (const auto* q : good) gone.insert(q->begin() + 1, q->end()); kept->erase(std::remove_if(kept->begin(), kept->end(), [&](int f) { return gone.count(f) > 0; }), kept->end()); }
  const int fewer = nf - (int)R.f.size(); S = std::move(R); return fewer; }

}  // namespace fb
