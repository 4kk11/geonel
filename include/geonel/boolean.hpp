// fast/fb_boolean.hpp — union, intersection, difference of two solids of the fast B-rep: doubles and a tolerance.
//
//   Solid fastBoolean(A, B, op, options)     no faces: the result is empty. FastError where it is not solved.
//
// What is decided once and kept is WHICH THINGS ARE THE SAME; the numbers only serve that. Every vertex keeps the list
// of the faces of the other solid it lies on, every later step asks that list and not the distance again:
//   1  boxes: the pairs of faces that can meet
//   2  vertices of one solid at vertices, on edges, on faces of the other (within the tolerance: one vertex)
//   3  edges with faces of the other: a point inside the face is a new vertex on both; a point on the border of the
//      face is a vertex of both edges. An edge that runs ON the surface is met with the edges of that face.
//   4  the edges fall into pieces at their vertices; a piece whose ends and inside lie on a face of the other belongs to
//      that face too, or is one with a piece of its border
//   5  a pair of surfaces: their curves (fb_ssi.hpp), cut at the vertices known to be on both faces; a stretch inside both
//      faces is a section piece, one along a border is dropped (the piece of the edge is there already)
//   6  every face is cut along the pieces in it: rings are followed round the vertices, rings of one region are joined
//   7  a region is inside / outside / on the same / on the opposite side of the other solid: told at the pieces where the
//      two meet, carried over the edges that do not touch the other, a ray only where nothing told it. Two answers
//      that differ: refused.
//   8  the regions of the operation are joined by their pieces; fastCheck. Lumps and voids no larger than the tolerance are left out.
// Seams are left out of the faces that are cut (fb_face.hpp, ringsNoSeam); a face that is not touched is given back as it was.
//
// Not a solid, and refused (kind "config"): a result that hangs together along an edge, a line of touch or in a point.
// Options::contacts: a result that touches itself in lines and points is given all the same, with every such place
// (fb.hpp, Contact; fb_contact.hpp), and the union of two that only touch gives both as they are, with the stretches of edges and the corners
// they share. Refused as before: one solid with four faces round one edge, and a place that cannot be told (Options::untold: given where it is
// given without being asked for, and said). The places
// stay with the solid; one that is still there in the result of a later operation is given with that too, or refused where that did not ask.
// FB_TIME=1 in the environment: the time of every step on stderr.
#pragma once
#include "fb_check.hpp"
#include "fb_contact.hpp"
#include "fb_cross.hpp"
#include "fb_fit.hpp"
#include "fb_ssi.hpp"
#include "fb_through.hpp"
#include "fb_tidy.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>

namespace fb {

struct Options { double tol = 0; bool check = true, retry = true; int maxFacePairs = 2000000; int merge = 0; bool* apart = nullptr; const std::vector<int>* parts = nullptr; std::vector<Contact>* contacts = nullptr; bool* untold = nullptr; };  // untold: with contacts, a result that is given without being asked for is given here too where not every place of touch can be told, and it says so there; else refused. contacts: a result that touches itself is given, and the places are put there (and in Solid::contacts). parts: B is several solids beside each other, and this says of each of its faces which one it is of: the rings of a cut face get the order they get when the solids come one after the other
   // apart: a union of two that only touch (nothing in common, and no solid together) gives both as they are, and says so there; else it is refused. tol 0: the larger of the two solids', or 1e-6 of the size. merge: faces of the result that lie next to each other on one surface become one (fb_tidy.hpp): 0 none, 1 planes (Rhino 8: a Boolean, then MergeCoplanarFaces), 2 every kind

namespace fbool {

struct UF { std::vector<int> p; void init(size_t n) { p.resize(n); for (size_t i = 0; i < n; ++i) p[i] = (int)i; } int find(int a) { while (p[(size_t)a] != a) { const int q = p[(size_t)p[(size_t)a]]; if (q != p[(size_t)a]) p[(size_t)a] = q; a = q; } return a; } void flat() { for (size_t i = 0; i < p.size(); ++i) p[i] = find((int)i); }  // flat: find() writes nothing until the next join
  void join(int a, int b) { a = find(a); b = find(b); if (a != b) p[(size_t)std::max(a, b)] = std::min(a, b); } };

struct Ctx { Domain D; Patch P; };                                  // a face, looked at once
struct Cut { double t; int v; };
struct Piece { int v0 = -1, v1 = -1; const Curve* c = nullptr; double t0 = 0, t1 = 1, tol = 0; int side = -1, edge = -1;  // side -1: a section
  bool touch = false; };
struct Contact { int pc; int side, face; bool rim; int edge; };      // the piece lies on `face` of `side`: inside it, or (rim) on its edge
struct Dart { int pc; bool rev; };
struct Region { int side, face; std::vector<std::vector<Dart>> loops; std::vector<int> poles; bool original = false; std::unique_ptr<Domain> D; bool finer = false; };  // finer: D is of finer polylines than those that are the rule

struct Job {
  const Solid* S[2]; Op op; Options opt; double tol = 0; bool timing = false; std::chrono::steady_clock::time_point tick;
  std::vector<Box> eb[2], fbx[2]; std::vector<std::array<int, 2>> ef[2]; std::vector<char> cand[2]; std::vector<std::unique_ptr<Ctx>> ctx[2];
  std::vector<std::pair<int, int>> pairs; std::vector<std::vector<int>> mate[2]; std::vector<std::vector<int>> flush[2];
  struct GV { P3 p; double tol; std::vector<int> on[2]; int side; double slip = 0; };  // slip: how far the edges it was cut on may lie off their faces
  std::vector<GV> V; UF uf; int base[2] = {0, 0};
  std::vector<std::vector<Cut>> cuts[2]; std::vector<std::vector<int>> faceV[2]; std::set<std::pair<int, int>> met; std::vector<std::vector<int>> edgeOn[2];
  std::deque<Curve> own; std::vector<Piece> pc; std::vector<Contact> con; std::vector<std::vector<int>> conOf; std::vector<std::vector<int>> extra[2]; std::vector<std::vector<Dart>> pieces[2];  // of an edge, along it
  std::map<std::pair<int, int>, std::vector<int>> byEnds; struct Touch { int fa, fb; P3 p; bool line = false; }; struct Reach { int fa, fb; Curve c; double t0, t1; bool closed; }; std::vector<Reach> reach;  // reach: only where the places of touch are asked for
    std::vector<Touch> touches; struct Pierce { int v, s, f; }; std::vector<Pierce> pierce;  // an edge goes through the inside of a face there: the face must be cut there
  std::vector<Region> reg;
  bool open = false;  // the second is a sheet (fb_split.hpp): its rim edges have one face (ef: the other is -1)
  bool openA = false;  // the first too (fb_trim.hpp, fb_meet.hpp: only steps 1 - 6)
  bool lines = false;   // (fb_meet.hpp) a line along which two faces touch is a piece like any other
  std::function<bool(int, int, Ssi&)> known;            // (fb_meet.hpp) the curves of a face of the first and one of the second, where the caller has them already
  int lean = 0;  // 1: a section curve beyond the rim, but no farther than the edge there lies off its face, counts as in the face; 2: and two places where such an edge goes through a face stay two
  // Two parts that touch at a corner that is loose itself: the edge there lies off its faces by more than the tolerance, and the other solid (the sheet that splits) may pass it by within that gap
  // (00000492: 1.5e-6 short of the sheet, 3.3e-6 off its face): refused so, it is asked again with lean. Where the corner is sharp the parts do touch
  bool gapTouch = false;
  std::vector<int> cutFaces, cameFrom;  // of the result: the faces that are not one of the input as it was; and for every face, whose it was (0, 1)
  static bool looseTouch(const Solid& R, const std::string& why, double tol) { if (why.compare(0, 7, "vertex ") != 0 || why.find("touch at a point") == std::string::npos) return false; const size_t v = (size_t)std::atoi(why.c_str() + 7); return v < R.v.size() && R.v[v].tol > 2 * tol; }

  void lap(const char* w) { if (!timing) return; const auto n = std::chrono::steady_clock::now(); std::fprintf(stderr, "  %-10s %8.3f ms\n", w, std::chrono::duration<double>(n - tick).count() * 1e3); tick = std::chrono::steady_clock::now(); }
  static void put(std::vector<int>& l, int x) { if (std::find(l.begin(), l.end(), x) == l.end()) l.push_back(x); }
  static bool has(const std::vector<int>& l, int x) { return std::find(l.begin(), l.end(), x) != l.end(); }
  int root(int v) { return uf.find(v); }
  void flag(int v, int s, int f) { v = root(v); if (!has(V[(size_t)v].on[s], f)) { V[(size_t)v].on[s].push_back(f); faceV[s][(size_t)f].push_back(v); } }
  void flagEdge(int v, int s, int e) { for (int f : ef[s][(size_t)e]) if (f >= 0) flag(v, s, f); }
  int unite(int a, int b) { a = root(a); b = root(b); if (a == b) return a; uf.join(a, b); const int r = root(a), o = r == a ? b : a; V[(size_t)r].slip = std::max(V[(size_t)r].slip, V[(size_t)o].slip); for (int s = 0; s < 2; ++s) for (int f : std::vector<int>(V[(size_t)o].on[s])) flag(r, s, f); return r; }
  int newVertex(const P3& p) { V.push_back({p, 0, {}, -1}); uf.p.push_back((int)V.size() - 1); return (int)V.size() - 1; }
  const P3& at(int v) { return V[(size_t)root(v)].p; }
  double vt(int a, int b) { return std::max(2 * tol, V[(size_t)a].tol + V[(size_t)b].tol); }
  const Edge& E(int s, int e) const { return S[s]->e[(size_t)e]; }
  int end0(int s, int e) const { return base[s] + E(s, e).v0; } int end1(int s, int e) const { return base[s] + E(s, e).v1; }

  const Ctx& face(int s, int f) { auto& c = ctx[s][(size_t)f]; if (!c) { c.reset(new Ctx()); c->D = faceDomain(*S[s], f); c->P.s = &S[s]->f[(size_t)f].s; c->P.box = fbx[s][(size_t)f]; patchRange(c->D, c->P); if (lean) for (auto& a : c->D.arcs) if (a.id >= 0) a.tol = std::max(a.tol, te[s][(size_t)a.id]); } return *c; }
  double offFace(int s, int f, const P3& p) { const Surf& q = S[s]->f[(size_t)f].s; if (q.kind != Surf::BSpline) return std::fabs(q.side(p)); const UV u = q.nearest(p); return dist(q.eval(u.u, u.v), p); }
  P3 outward(int s, int f, const P3& p) { const Face& F = S[s]->f[(size_t)f]; const UV q = F.s.nearest(p); return F.s.normal(q.u, q.v) * (F.flip ? -1.0 : 1.0); }

  // is the curve within lim of the surface all the way between two parameters
  bool staysOn(const Curve& c, double a, double b, int s, int f, double lim, int n = 5) { for (int i = 1; i <= n; ++i) if (offFace(s, f, c.eval(a + (b - a) * i / (n + 1))) > lim) return false; return true; }

  // a vertex on edge e at t; one that is there already is taken
  int cut(int s, int e, double t, const P3& p, int v = -1) {
    const double near = 2 * tol; int hit = -1; for (int w : {end0(s, e), end1(s, e)}) if (dist(at(w), p) <= std::max(near, lean > 1 ? 0 : te[s][(size_t)e])) hit = w;
    if (hit < 0) for (const Cut& k : cuts[s][(size_t)e]) if (dist(at(k.v), p) <= near) { hit = k.v; break; }
    if (hit < 0 && v >= 0) for (const Cut& k : cuts[s][(size_t)e]) if (root(k.v) == root(v)) { hit = k.v; break; }
    if (hit >= 0) { if (v >= 0) { flagEdge(v, s, e); return unite(hit, v); } return root(hit); }
    if (v < 0) v = newVertex(p); cuts[s][(size_t)e].push_back({t, v}); flagEdge(v, s, e); { double& z = V[(size_t)root(v)].slip; z = std::max(z, te[s][(size_t)e]); } return root(v); }

  // ---- 1
  void boxes() {
    for (int s = 0; s < 2; ++s) { const Solid& T = *S[s]; eb[s].resize(T.e.size()); for (size_t i = 0; i < T.e.size(); ++i) eb[s][i] = edgeBox(T.e[i]); ef[s].assign(T.e.size(), {-1, -1}); for (size_t f = 0; f < T.f.size(); ++f) for (const Ring& r : T.f[f].rings) for (const Half& h : r.h) { auto& x = ef[s][(size_t)h.e]; if (x[0] < 0) x[0] = (int)f; else if (x[1] < 0) x[1] = (int)f; else throw FastError("input", "an edge has more than two faces"); }
      for (const auto& x : ef[s]) if (x[0] < 0 || (x[1] < 0 && !(open && (s == 1 || openA)))) throw FastError("input", "an edge without two faces"); fbx[s].resize(T.f.size()); } }

  static std::vector<std::pair<int, int>> meeting(const std::vector<int>& ia, const std::vector<Box>& a, const std::vector<int>& ib, const std::vector<Box>& b) {
    std::vector<std::pair<int, int>> r; if (ia.size() * ib.size() < 4000) { for (int i : ia) for (int j : ib) if (a[(size_t)i].meets(b[(size_t)j])) r.push_back({i, j}); return r; }
    std::vector<int> x = ia, y = ib; std::sort(x.begin(), x.end(), [&](int p, int q) { return a[(size_t)p].lo.x < a[(size_t)q].lo.x; }); std::sort(y.begin(), y.end(), [&](int p, int q) { return b[(size_t)p].lo.x < b[(size_t)q].lo.x; });
    size_t i = 0, j = 0; std::vector<int> la, lb; while (i < x.size() || j < y.size()) { const bool A = j >= y.size() || (i < x.size() && a[(size_t)x[i]].lo.x <= b[(size_t)y[j]].lo.x);
      if (A) { const Box& q = a[(size_t)x[i]]; size_t w = 0; for (int k : lb) if (b[(size_t)k].hi.x >= q.lo.x) { lb[w++] = k; if (q.meets(b[(size_t)k])) r.push_back({x[i], k}); } lb.resize(w); la.push_back(x[i++]); }
      else { const Box& q = b[(size_t)y[j]]; size_t w = 0; for (int k : la) if (a[(size_t)k].hi.x >= q.lo.x) { la[w++] = k; if (q.meets(a[(size_t)k])) r.push_back({k, y[j]}); } la.resize(w); lb.push_back(y[j++]); } }
    return r; }

  bool pairUp() {  // false: the two are apart
    Box all[2]; for (int s = 0; s < 2; ++s) { for (size_t f = 0; f < S[s]->f.size(); ++f) { fbx[s][f] = faceBox(*S[s], (int)f, &eb[s]); fbx[s][f].grow(1.5 * tol); all[s].add(fbx[s][f].lo); all[s].add(fbx[s][f].hi); } }
    if (!all[0].meets(all[1])) return false; std::vector<int> c[2]; for (int s = 0; s < 2; ++s) for (size_t f = 0; f < S[s]->f.size(); ++f) if (fbx[s][f].meets(all[1 - s])) c[s].push_back((int)f);
    pairs = meeting(c[0], fbx[0], c[1], fbx[1]); if ((int)pairs.size() > opt.maxFacePairs) throw FastError("budget", "too many pairs of faces");
    for (int s = 0; s < 2; ++s) { const size_t n = S[s]->f.size(); cand[s].assign(n, 0); ctx[s].resize(n); mate[s].resize(n); flush[s].resize(n); faceV[s].resize(n); extra[s].resize(n); cuts[s].resize(S[s]->e.size()); edgeOn[s].resize(S[s]->e.size()); pieces[s].resize(S[s]->e.size()); }
    for (const auto& p : pairs) { cand[0][(size_t)p.first] = cand[1][(size_t)p.second] = 1; mate[0][(size_t)p.first].push_back(p.second); mate[1][(size_t)p.second].push_back(p.first); } return true; }

  // ---- 2
  // how far an edge lies off its faces: the reader looks at a few places, a free-form edge of a loose file leaves its faces between them
  std::vector<double> te[2];
  void loose(int s, int e) { const Edge& g = E(s, e); if (g.c.kind != Curve::BSpline) return; double& w = te[s][(size_t)e]; for (int f : ef[s][(size_t)e]) { if (f < 0) continue; const bool free = S[s]->f[(size_t)f].s.kind == Surf::BSpline; for (double k : {0.03, 0.4, 0.97, 0.1, 0.17, 0.3, 0.6, 0.7, 0.83, 0.9}) { if (free && k == 0.1 && w <= tol) break; w = std::max(w, 1.05 * offFace(s, f, g.c.eval(g.t0 + k * (g.t1 - g.t0)))); } if (!free && w > tol) for (int i = 1; i < 48; ++i) w = std::max(w, 1.05 * offFace(s, f, g.c.eval(g.t0 + i / 48.0 * (g.t1 - g.t0)))); } if (w <= 0.2 * tol) w = std::max(g.tol, 0.0); }
  std::vector<int> candV[2], candE[2];
  void vertices() {
    base[1] = (int)S[0]->v.size(); for (int s = 0; s < 2; ++s) { te[s].clear(); for (const Edge& e : S[s]->e) te[s].push_back(e.tol); }
    for (int s = 0; s < 2; ++s) for (const Vertex& v : S[s]->v) V.push_back({v.p, v.tol, {}, s}); uf.init(V.size());
    for (int s = 0; s < 2; ++s) { std::vector<char> seen(S[s]->v.size(), 0); for (size_t e = 0; e < S[s]->e.size(); ++e) { const auto& x = ef[s][e]; if (x[0] == x[1]) continue; if (!cand[s][(size_t)x[0]] && (x[1] < 0 || !cand[s][(size_t)x[1]])) continue; candE[s].push_back((int)e); loose(s, (int)e); seen[(size_t)E(s, (int)e).v0] = seen[(size_t)E(s, (int)e).v1] = 1; }
      for (size_t f = 0; f < S[s]->f.size(); ++f) for (const Ring& r : S[s]->f[f].rings) if (r.h.empty()) { seen[(size_t)r.pole] = 1; flag(base[s] + r.pole, s, (int)f); } else if (S[s]->f[f].s.kind == Surf::Cone && cand[s][f]) { std::vector<int> po; ringsNoSeam(S[s]->f[f], S[s]->e, &po); for (int p : po) { seen[(size_t)p] = 1; flag(base[s] + p, s, (int)f); } }
      for (size_t e = 0; e < S[s]->e.size(); ++e) { const Edge& g = E(s, (int)e); if (ef[s][e][0] == ef[s][e][1]) continue; for (int v : {g.v0, g.v1}) if (seen[(size_t)v]) flagEdge(base[s] + v, s, (int)e); }
      Box o; for (int f = 0; f < (int)S[1 - s]->f.size(); ++f) if (cand[1 - s][(size_t)f]) { o.add(fbx[1 - s][(size_t)f].lo); o.add(fbx[1 - s][(size_t)f].hi); }
      for (size_t v = 0; v < seen.size(); ++v) if (seen[v] && !V[(size_t)base[s] + v].on[s].empty()) { Box q; q.add(S[s]->v[v].p); q.grow(2 * tol + S[s]->v[v].tol); if (q.meets(o)) candV[s].push_back(base[s] + (int)v); } }
    std::vector<Box> vb(V.size()); for (int s = 0; s < 2; ++s) for (int v : candV[s]) { vb[(size_t)v].add(V[(size_t)v].p); vb[(size_t)v].grow(tol + V[(size_t)v].tol); }
    for (const auto& m : meeting(candV[0], vb, candV[1], vb)) if (dist(V[(size_t)m.first].p, V[(size_t)m.second].p) <= vt(m.first, m.second)) unite(m.first, m.second);
    for (int s = 0; s < 2; ++s) { const int o = 1 - s; for (const auto& m : meeting(candV[s], vb, candE[o], eb[o])) { const Edge& g = E(o, m.second); const int v = m.first; if (root(v) == root(end0(o, m.second)) || root(v) == root(end1(o, m.second))) continue; double d; const double t = closestOnCurve(g.c, g.t0, g.t1, V[(size_t)v].p, &d); if (d > std::max({1.5 * tol, te[o][(size_t)m.second], V[(size_t)v].tol})) continue; cut(o, m.second, t, g.c.eval(t), v); } }
    for (int s = 0; s < 2; ++s) { const int o = 1 - s; std::vector<int> fo; for (int f = 0; f < (int)S[o]->f.size(); ++f) if (cand[o][(size_t)f]) fo.push_back(f);
      for (const auto& m : meeting(candV[s], vb, fo, fbx[o])) { const int v = m.first, f = m.second; if (has(V[(size_t)root(v)].on[o], f)) continue; const P3& p = V[(size_t)v].p; const double lim = std::max(tol, V[(size_t)v].tol); if (offFace(o, f, p) > lim) continue; Domain::Hit h; const int w = face(o, f).D.where(p, tol, &h); if (w < 0) continue; if (w == 0 && h.arc >= 0) { const int g = face(o, f).D.arcs[(size_t)h.arc].id; cut(o, g, h.t, p, v); } flag(v, o, f); } } }

  // ---- what does not depend on the order is done ahead by several threads (fb_par.hpp): the domains of the faces, a curve with a surface,
  // a surface with a surface. Vertices are made and joined after that, one pair after the other, as ever. What threw is done again, and throws, in its turn.
  // The costs are microseconds, roughly; waking the threads costs some ten.
  static constexpr double WORTH = 120;
  bool freeForm(int s, int f) const { return S[s]->f[(size_t)f].s.kind == Surf::BSpline; }
  void facesAhead(const std::vector<int>* need) {
    std::vector<std::pair<int, int>> l; for (int s = 0; s < 2; ++s) { std::vector<int> n = need[s]; std::sort(n.begin(), n.end()); n.erase(std::unique(n.begin(), n.end()), n.end()); for (int f : n) if (!ctx[s][(size_t)f]) l.push_back({s, f}); }
    par::each(l.size(), [&](size_t i) { try { face(l[i].first, l[i].second); } catch (...) { ctx[l[i].first][(size_t)l[i].second].reset(); } }); }

  // ---- 3
  double limOf(int s, int e) const { return lean > 1 ? tol : std::max(tol, te[s][(size_t)e]); }
  struct Hits { bool have = false; CurveHits h; };
  std::vector<Hits> hitsAhead(int s, const std::vector<std::pair<int, int>>& m) {
    std::vector<Hits> r; if (m.size() < 2 || par::threads() < 2) return r; const int o = 1 - s; std::vector<size_t> w; std::vector<int> need[2]; double all = 0; w.reserve(m.size());
    for (size_t i = 0; i < m.size(); ++i) { const bool fr = freeForm(o, m[i].second); const Curve::Kind k = E(s, m[i].first).c.kind; if (!fr && k == Curve::Line) continue; w.push_back(i); all += fr ? 60 : k == Curve::BSpline || k == Curve::Chain ? 10 : 3; }
    if (w.size() < 2 || all < WORTH) return r; r.resize(m.size()); for (size_t i : w) need[o].push_back(m[i].second); facesAhead(need);
    par::each(w.size(), [&](size_t j) { const auto& x = m[w[j]]; const Edge& g = E(s, x.first); const auto& C = ctx[o][(size_t)x.second]; if (!C) return; try { r[w[j]].h = curveSurf(g.c, g.t0, g.t1, C->P, limOf(s, x.first)); r[w[j]].have = true; } catch (...) {} }); return r; }
  void edgeFace(int s, int e, int f, Hits* A) {
    const int o = 1 - s; const Edge& g = E(s, e); const Ctx& C = face(o, f); const double lim = limOf(s, e); CurveHits H = A && A->have ? std::move(A->h) : curveSurf(g.c, g.t0, g.t1, C.P, lim); if (H.on) { edgeOn[s][(size_t)e].push_back(f); if (H.h.empty()) return; }
    std::vector<double> mark; if (has(V[(size_t)root(end0(s, e))].on[o], f)) mark.push_back(g.t0); if (has(V[(size_t)root(end1(s, e))].on[o], f)) mark.push_back(g.t1); for (const Cut& k : cuts[s][(size_t)e]) if (has(V[(size_t)root(k.v)].on[o], f)) mark.push_back(k.t);
    std::vector<CurveHit> hs; for (CurveHit h : H.h) { bool dup = false; for (double m : mark) if (dist(g.c.eval(m), h.p) <= 2 * tol || staysOn(g.c, m, h.t, o, f, 1.2 * lim)) { dup = true; break; } if (dup) continue;
      if (!hs.empty() && staysOn(g.c, hs.back().t, h.t, o, f, lim)) { CurveHit& b = hs.back(); b.t = 0.5 * (b.t + h.t); b.p = g.c.eval(b.t); b.touch = true; continue; } hs.push_back(h); }
    for (const CurveHit& h : hs) { Domain::Hit w; const int k = C.D.where(h.p, 1.5 * tol, &w); if (k < 0) continue;
      if (k > 0) { const int v = cut(s, e, h.t, h.p); flag(v, o, f); if (!h.touch) pierce.push_back({v, o, f}); continue; }
      const int q = C.D.arcs[(size_t)w.arc].id; const Edge& r = E(o, q); const P3 y = r.c.eval(w.t); int v = -1; for (int z : {end0(o, q), end1(o, q)}) if (dist(at(z), y) <= 2 * tol) v = root(z);
      if (v >= 0) { v = cut(s, e, h.t, h.p, v); } else { v = cut(s, e, h.t, h.p); v = cut(o, q, w.t, y, v); } flag(v, o, f); } }

  struct Poly { std::vector<double> t; std::vector<P3> p; double sag; }; std::map<std::pair<int, int>, Poly> polys;
  // (an edge that has come to nothing, 1e-13 long, is not followed into the rounding of its numbers: that took some 600,000 points)
  const Poly& poly(int s, int e) { auto it = polys.find({s, e}); if (it != polys.end()) return it->second; Poly& P = polys[{s, e}]; const Edge& g = E(s, e); P.sag = g.c.kind == Curve::Line ? 0 : std::max(2e-3 * eb[s][(size_t)e].size(), 1e-3 * tol); Samples m; sampleCurve(g.c, g.t0, g.t1, std::max(P.sag, 1e-300), m); P.t = m.t; P.p = m.p; return P; }

  // two edges on one surface: where they cross or touch
  double limOf2(int ea, int eb_) const { return std::max({1.5 * tol, te[0][(size_t)ea], te[1][(size_t)eb_]}); }
  bool closeBy(int ea, int eb_) const { Box q = eb[0][(size_t)ea]; q.grow(2 * tol); return q.meets(eb[1][(size_t)eb_]); }
  // where two edges come within the tolerance of one another, crossing or side by side (the polylines of both are there)
  std::vector<std::pair<double, double>> places(int ea, int eb_) const {
    const Edge &a = E(0, ea), &b = E(1, eb_); const Poly &P = polys.at({0, ea}), &Q = polys.at({1, eb_}); const double lim = limOf2(ea, eb_); const double reach = 1.2 * (P.sag + Q.sag) + lim; const double la = eb[0][(size_t)ea].size(), lb = eb[1][(size_t)eb_].size();
    auto row = [&](size_t i, std::vector<std::pair<double, double>>& out) { Box q; q.add(P.p[i]); q.add(P.p[i + 1]); q.grow(reach); for (size_t j = 0; j + 1 < Q.p.size(); ++j) { Box r; r.add(Q.p[j]); r.add(Q.p[j + 1]); if (!q.meets(r)) continue;
        const P3 u = P.p[i + 1] - P.p[i], w = Q.p[j + 1] - Q.p[j], d0 = P.p[i] - Q.p[j]; const double A = dot(u, u), B = dot(u, w), C = dot(w, w), D = dot(u, d0), G = dot(w, d0), K = A * C - B * B; double x = 0.5, y = 0.5; const double sn2 = A * C > 0 ? K / (A * C) : 0;
        if (sn2 <= 1e-3 && A > 0 && C > 0) {  // about parallel: the least distance is had at one of the four ends
          auto far = [&](const P3& p, const P3& o, const P3& d, double dd) { return dist(p, o + d * std::min(std::max(dot(p - o, d) / dd, 0.0), 1.0)); }; const P3 pe = P.p[i + 1], qe = Q.p[j + 1]; const double m = std::min(std::min(far(P.p[i], Q.p[j], w, C), far(pe, Q.p[j], w, C)), std::min(far(Q.p[j], P.p[i], u, A), far(qe, P.p[i], u, A))); if (m > reach + 0.04 * std::sqrt(std::min(A, C))) continue; }
        if (sn2 > 1e-6) { x = (B * G - C * D) / K; y = (A * G - B * D) / K; } if (sn2 > 1e-3 && (x < -0.3 || x > 1.3 || y < -0.3 || y > 1.3)) continue; x = std::min(std::max(x, 0.0), 1.0); y = std::min(std::max(y, 0.0), 1.0);
        if (sn2 > 1e-3 && dist(P.p[i] + u * x, Q.p[j] + w * y) > 3 * reach) continue; double t = P.t[i] + x * (P.t[i + 1] - P.t[i]), s = Q.t[j] + y * (Q.t[j + 1] - Q.t[j]); bool ok = false, tang = sn2 < 1e-6;
        if (a.c.kind == Curve::Line && b.c.kind == Curve::Line) { if (sn2 < 1e-12) continue; ok = true; tang = false; }
        else for (int it = 0; it < 30; ++it) { P3 g, h; const P3 pa = a.c.eval(t, &g), pb = b.c.eval(s, &h), r0 = pa - pb; const double gg = dot(g, g), gh = dot(g, h), hh = dot(h, h), k = gg * hh - gh * gh; if (k < 1e-5 * gg * hh) { tang = true; break; } const double e = dot(r0, g), f = dot(r0, h); double dt = (gh * f - hh * e) / k, ds = (gg * f - gh * e) / k; const double z = std::max({1.0, std::fabs(dt) / (0.2 * (a.t1 - a.t0)), std::fabs(ds) / (0.2 * (b.t1 - b.t0))}); dt /= z; ds /= z; t = std::min(std::max(t + dt, a.t0), a.t1); s = std::min(std::max(s + ds, b.t0), b.t1); if (std::fabs(dt) <= 1e-13 * (a.t1 - a.t0) && std::fabs(ds) <= 1e-13 * (b.t1 - b.t0)) { ok = true; break; } if (it == 29) ok = true; }
        if (ok && dist(a.c.eval(t), b.c.eval(s)) <= lim) { P3 g, h; a.c.eval(t, &g); b.c.eval(s, &h); if (norm(cross(unit(g), unit(h))) > 0.02) { out.push_back({t, s}); continue; } tang = true; }
        if (!tang) continue;
        // nearly along one another: the nearest place of this stretch, unless they run on together
        // (looked for on this stretch of b only: every other stretch near this one has its own turn)
        double sl = Q.t[j ? j - 1 : 0], sh = Q.t[std::min(j + 2, Q.t.size() - 1)]; { bool along = true; for (double k : {0.0, 0.5, 1.0}) { double d; closestOnCurve(b.c, sl, sh, a.c.eval(P.t[i] + k * (P.t[i + 1] - P.t[i])), &d); if (d > lim) { along = false; break; } } if (along) continue; }
        double g0 = std::max(a.t0, 2 * P.t[i] - P.t[i + 1]), g3 = std::min(a.t1, 2 * P.t[i + 1] - P.t[i]); auto F1 = [&](double z, double& w1) { double d; w1 = closestOnCurve(b.c, sl, sh, a.c.eval(z), &d); return d; }; const double Gd = 0.6180339887498949; double w1, x1 = g3 - Gd * (g3 - g0), x2 = g0 + Gd * (g3 - g0), f1 = F1(x1, w1), f2 = F1(x2, w1), fa = 1e300, fb = 1e300;  // (fa, fb: at g0, g3. As in rootsOf: f1 and f2 alike say nothing)
        for (int it = 0; it < 40; ++it) { if (it > 6 && std::min(f1, f2) - 4 * std::max(std::fabs(f1 - f2), std::min(fa - f1, fb - f2)) > 2 * lim) break; if (f1 < f2) { g3 = x2; fb = f2; x2 = x1; f2 = f1; x1 = g3 - Gd * (g3 - g0); f1 = F1(x1, w1); } else { g0 = x1; fa = f1; x1 = x2; f1 = f2; x2 = g0 + Gd * (g3 - g0); f2 = F1(x2, w1); } }
        const double z = f1 < f2 ? x1 : x2; const double d = F1(z, w1); if (d > lim) continue; sl = b.t0; sh = b.t1; const double dl = 0.03 * (a.t1 - a.t0) * std::min(1.0, lb / std::max(la, 1e-300)); double t1, l = F1(std::max(a.t0, z - dl), t1), r2 = F1(std::min(a.t1, z + dl), t1); if ((z - dl > a.t0 && l <= lim) || (z + dl < a.t1 && r2 <= lim)) continue; out.push_back({z, w1}); } };
    // (long free-form edges: the stretches of a one by one)
    auto free = [](const Curve& c) { return c.kind == Curve::BSpline || c.kind == Curve::Chain; }; const size_t n = P.p.empty() ? 0 : P.p.size() - 1; std::vector<std::pair<double, double>> out;
    if (n < 4 || par::threads() < 2 || n * Q.p.size() < 200 || !(free(a.c) || free(b.c))) { for (size_t i = 0; i < n; ++i) row(i, out); return out; }
    std::vector<std::vector<std::pair<double, double>>> each(n); par::each(n, [&](size_t i) { row(i, each[i]); }); for (const auto& x : each) out.insert(out.end(), x.begin(), x.end()); return out; }

  struct Places { bool have = false; std::vector<std::pair<double, double>> l; };
  void edgeEdge(int ea, int eb_) { if (met.insert({ea, eb_}).second) edgeEdge(ea, eb_, nullptr); }
  void edgeEdge(int ea, int eb_, Places* A) {
    if (!closeBy(ea, eb_)) return; const Edge &a = E(0, ea), &b = E(1, eb_); const double lim = limOf2(ea, eb_); if (!A || !A->have) { poly(0, ea); poly(1, eb_); }
    struct F { double t, s; }; std::vector<F> found; auto known = [&](double t, double s, const P3& p) { for (const F& f : found) if (dist(a.c.eval(f.t), p) <= 3 * tol && dist(b.c.eval(f.s), p) <= 6 * tol) return true; (void)t; (void)s; return false; };
    std::vector<std::pair<double, double>> have; auto common = [&]() { have.clear(); std::vector<Cut> x = cuts[0][(size_t)ea], y = cuts[1][(size_t)eb_]; x.push_back({a.t0, end0(0, ea)}); x.push_back({a.t1, end1(0, ea)}); y.push_back({b.t0, end0(1, eb_)}); y.push_back({b.t1, end1(1, eb_)}); for (const Cut& u : x) for (const Cut& w : y) if (root(u.v) == root(w.v)) have.push_back({u.t, w.t}); }; common();
    auto put2 = [&](double t, double s) { const P3 p = a.c.eval(t), q = b.c.eval(s); if (known(t, s, p)) return; found.push_back({t, s}); for (const auto& h : have) { if (dist(a.c.eval(h.first), p) <= 2 * tol) return; bool stay = true; for (int i = 1; i <= 4 && stay; ++i) { double d; closestOnCurve(b.c, b.t0, b.t1, a.c.eval(h.first + (t - h.first) * i / 5), &d); stay = d <= lim; } if (stay) return; }
      int v = -1; for (int z : {end0(1, eb_), end1(1, eb_)}) if (dist(at(z), q) <= 2 * tol) v = root(z); if (v >= 0) cut(0, ea, t, p, v); else { v = cut(0, ea, t, p); cut(1, eb_, s, q, v); } common(); };
    for (const auto& x : A && A->have ? A->l : places(ea, eb_)) put2(x.first, x.second); }

  void edgesFaces() {
    for (int s = 0; s < 2; ++s) { std::vector<int> fo; for (int f = 0; f < (int)S[1 - s]->f.size(); ++f) if (cand[1 - s][(size_t)f]) fo.push_back(f); std::vector<std::pair<int, int>> m = meeting(candE[s], eb[s], fo, fbx[1 - s]); std::sort(m.begin(), m.end()); std::vector<Hits> H = hitsAhead(s, m); for (size_t i = 0; i < m.size(); ++i) edgeFace(s, m[i].first, m[i].second, H.empty() ? nullptr : &H[i]); }
    lap("edge-face");
    std::vector<std::pair<int, int>> l; for (int s = 0; s < 2; ++s) for (int e : candE[s]) for (int f : edgeOn[s][(size_t)e]) for (const Ring& r : S[1 - s]->f[(size_t)f].rings) for (const Half& h : r.h) { if (ef[1 - s][(size_t)h.e][0] == ef[1 - s][(size_t)h.e][1]) continue; const std::pair<int, int> x = s == 0 ? std::make_pair(e, h.e) : std::make_pair(h.e, e); if (met.insert(x).second) l.push_back(x); }
    std::vector<Places> P = placesAhead(l); for (size_t i = 0; i < l.size(); ++i) edgeEdge(l[i].first, l[i].second, P.empty() ? nullptr : &P[i]); }
  std::vector<Places> placesAhead(const std::vector<std::pair<int, int>>& l) {
    std::vector<Places> r; if (l.size() < 2 || par::threads() < 2) return r; std::vector<size_t> w; double all = 0;
    for (size_t i = 0; i < l.size(); ++i) { const Curve::Kind a = E(0, l[i].first).c.kind, b = E(1, l[i].second).c.kind; if ((a == Curve::Line && b == Curve::Line) || !closeBy(l[i].first, l[i].second)) continue; w.push_back(i); all += a == Curve::BSpline || a == Curve::Chain || b == Curve::BSpline || b == Curve::Chain ? 60 : 15; }
    if (w.size() < 2 || all < WORTH) return r; r.resize(l.size()); for (size_t i : w) { poly(0, l[i].first); poly(1, l[i].second); }
    par::each(w.size(), [&](size_t j) { Places& q = r[w[j]]; try { q.l = places(l[w[j]].first, l[w[j]].second); q.have = true; } catch (...) {} }); return r; }

  // at a rim of the face that is loose itself, and no farther from it than that (far: how far that is for an edge known to the tolerance)
  bool byLoose(int s, int f, const P3& x, double far) { for (const Ring& r : S[s]->f[(size_t)f].rings) for (const Half& h : r.h) { const double z = te[s][(size_t)h.e]; if (!(z > tol)) continue; const Edge& g = E(s, h.e); double d; closestOnCurve(g.c, g.t0, g.t1, x, &d); if (d <= far * z / tol) return true; } return false; }

  // An edge that runs on a face of the other, or along an edge of it: where the two surfaces at it lie one along the other and change sides, another curve of the two
  // leaves the edge (the wall of a slanting cone, and the wall put up straight over its rim). There is a vertex there, or that curve hangs on nothing
  double lean3(int s, int g, int o, int f, const Curve& c, double t) { P3 d; const P3 x = c.eval(t, &d); return dot(cross(outward(s, g, x), outward(o, f, x)), unit(d)); }
  void turning() {
    for (int s = 0; s < 2; ++s) { const int o = 1 - s; for (int e : candE[s]) { const Edge& g = E(s, e); const auto &a = V[(size_t)root(end0(s, e))].on[o], &b = V[(size_t)root(end1(s, e))].on[o]; if (a.empty() && b.empty() && cuts[s][(size_t)e].empty()) continue; std::vector<int> all = a; for (int f : b) put(all, f); for (const Cut& k : cuts[s][(size_t)e]) for (int f : V[(size_t)root(k.v)].on[o]) put(all, f);
        std::vector<Cut> k{{g.t0, end0(s, e)}, {g.t1, end1(s, e)}}; for (const Cut& q : cuts[s][(size_t)e]) k.push_back(q); std::sort(k.begin(), k.end(), [](const Cut& x, const Cut& y) { return x.t < y.t; }); const double lim = std::max(1.5 * tol, te[s][(size_t)e]);
        for (int f : all) for (int m : ef[s][(size_t)e]) { if (m < 0) continue; const Surf &A = S[s]->f[(size_t)m].s, &B = S[o]->f[(size_t)f].s; if ((A.kind == Surf::Plane && B.kind == Surf::Plane) || (g.c.kind == Curve::Line && A.kind != Surf::BSpline && B.kind != Surf::BSpline)) continue;
          for (size_t i = 0; i + 1 < k.size(); ++i) { const double t0 = k[i].t, w = k[i + 1].t - k[i].t; if (!(w > 0) || !has(V[(size_t)root(k[i].v)].on[o], f) || !has(V[(size_t)root(k[i + 1].v)].on[o], f) || dist(g.c.eval(t0 + 0.5 * w), g.c.eval(t0)) <= 3 * tol) continue; bool on = true; for (double x : {0.5, 0.2, 0.8, 0.35}) if (offFace(o, f, g.c.eval(t0 + x * w)) > lim || face(o, f).D.where(g.c.eval(t0 + x * w), 1.5 * tol) < 0) { on = false; break; } if (!on) continue;
            const int n = 12; double last = 0, tl = 0; for (int j = -1; j <= n; ++j) { const double t = t0 + (j < 0 ? 1e-3 : j == n ? 1 - 1e-3 : (j + 0.5) / n) * w /* (also right at the ends) */, v = lean3(s, m, o, f, g.c, t); if (std::fabs(v) < 1e-3) continue; if (last * v < 0) { double lo = tl, hi = t; for (int it = 0; it < 60; ++it) { const double x = 0.5 * (lo + hi); (lean3(s, m, o, f, g.c, x) * last > 0 ? lo : hi) = x; } const P3 p = g.c.eval(lo);
                int c = cut(s, e, lo, p); flag(c, o, f); for (const Ring& r : S[o]->f[(size_t)f].rings) for (const Half& h : r.h) { if (ef[o][(size_t)h.e][0] == ef[o][(size_t)h.e][1]) continue; const Edge& q = E(o, h.e); double d; const double y = closestOnCurve(q.c, q.t0, q.t1, p, &d); if (d <= std::max(1.5 * tol, te[o][(size_t)h.e])) c = cut(o, h.e, y, q.c.eval(y), c); } } last = v; tl = t; } } } } } }

  // ---- 4
  void addContact(int p, int s, int f, bool rim, int e) { for (int k : conOf[(size_t)p]) if (con[(size_t)k].side == s && con[(size_t)k].face == f) return; conOf[(size_t)p].push_back((int)con.size()); con.push_back({p, s, f, rim, e}); pc[(size_t)p].touch = true; }
  int addPiece(const Piece& p) { pc.push_back(p); conOf.emplace_back(); return (int)pc.size() - 1; }
  double gapTo(const Piece& q, const P3& p) { double d; closestOnCurve(*q.c, q.t0, q.t1, p, &d); return d; }
  P3 mid(const Piece& p, double k = 0.5) { return p.c->eval(p.t0 + k * (p.t1 - p.t0)); }

  void edgePieces() {
    for (int s = 0; s < 2; ++s) { std::vector<char> c(S[s]->e.size(), 0); for (int e : candE[s]) c[(size_t)e] = 1; const int o = 1 - s;
      for (int e = 0; e < (int)S[s]->e.size(); ++e) { const Edge& g = E(s, e); std::vector<Cut> k = cuts[s][(size_t)e]; std::sort(k.begin(), k.end(), [](const Cut& a, const Cut& b) { return a.t < b.t; }); k.insert(k.begin(), Cut{g.t0, end0(s, e)}); k.push_back({g.t1, end1(s, e)});
        for (size_t i = 0; i + 1 < k.size(); ++i) { Piece p; p.v0 = root(k[i].v); p.v1 = root(k[i + 1].v); p.c = &g.c; p.t0 = k[i].t; p.t1 = k[i + 1].t; p.tol = te[s][(size_t)e]; p.side = s; p.edge = e; const bool full = k.size() == 2;
          if (p.v0 == p.v1 && !(full && E(s, e).v0 == E(s, e).v1)) { const double L = dist(mid(p), at(p.v0)); if (L <= 3 * tol) continue; if (full) throw FastError("near", "an edge shrinks to a point"); }
          if (!c[(size_t)e]) { pieces[s][(size_t)e].push_back({addPiece(p), false}); continue; }
          std::vector<int> com; for (int f : V[(size_t)p.v0].on[o]) if (has(V[(size_t)p.v1].on[o], f)) com.push_back(f);
          const double lim = std::max(1.5 * tol, te[s][(size_t)e]); int alias = -1; bool rev = false;
          if (s == 1 && !com.empty()) { auto it = byEnds.find({std::min(p.v0, p.v1), std::max(p.v0, p.v1)}); if (it != byEnds.end()) for (int q : it->second) { const double l2 = std::max({2 * tol, te[s][(size_t)e], pc[(size_t)q].tol}); if (gapTo(pc[(size_t)q], mid(p)) <= l2 && gapTo(pc[(size_t)q], mid(p, 0.23)) <= l2 && gapTo(p, mid(pc[(size_t)q], 0.41)) <= l2) { alias = q; break; } } }
          if (alias >= 0) { const Piece& q = pc[(size_t)alias]; if (p.v0 == p.v1) { P3 a, b; p.c->eval(p.t0 + 0.23 * (p.t1 - p.t0), &a); const double t = closestOnCurve(*q.c, q.t0, q.t1, mid(p, 0.23)); q.c->eval(t, &b); rev = dot(a, b) < 0; } else rev = q.v0 != p.v0;
            pieces[1][(size_t)e].push_back({alias, rev}); for (int f : ef[1][(size_t)e]) if (f >= 0) addContact(alias, 1, f, true, e); continue; }
          const int id = addPiece(p); pieces[s][(size_t)e].push_back({id, false}); if (s == 0) byEnds[{std::min(p.v0, p.v1), std::max(p.v0, p.v1)}].push_back(id);
          for (int f : com) { bool on = true; for (double x : {0.5, 0.2, 0.8}) if (offFace(o, f, mid(p, x)) > lim) { on = false; break; } if (!on) continue; const int w = face(o, f).D.where(mid(p), 1.5 * tol); if (w < 0) continue; if (w == 0) { if (s == 0) continue; continue; } addContact(id, o, f, false, -1); extra[o][(size_t)f].push_back(id); } } } } }

  // ---- 5
  std::vector<int> commonV(int fa, int fb_) { std::vector<int> r; for (int v0 : faceV[0][(size_t)fa]) { const int v = root(v0); if (has(V[(size_t)v].on[1], fb_)) put(r, v); } return r; }
  bool rimOn(int s, int e, int o, int f, const P3& p) { for (const Dart& d : pieces[s][(size_t)e]) { const Piece& q = pc[(size_t)d.pc]; if (gapTo(q, p) > 4 * std::max(tol, q.tol)) continue; if (q.side == o && (ef[o][(size_t)q.edge][0] == f || ef[o][(size_t)q.edge][1] == f)) return true; for (int k : conOf[(size_t)d.pc]) if (con[(size_t)k].side == o && con[(size_t)k].face == f) return true; } return false; }
  Box common(int fa, int fb_) const { Box box; const Box &x = fbx[0][(size_t)fa], &y = fbx[1][(size_t)fb_]; box.lo = {std::max(x.lo.x, y.lo.x), std::max(x.lo.y, y.lo.y), std::max(x.lo.z, y.lo.z)}; box.hi = {std::min(x.hi.x, y.hi.x), std::min(x.hi.y, y.hi.y), std::min(x.hi.z, y.hi.z)}; return box; }
  // two planes that cross, and no two vertices on both: nothing
  bool idle(const Surf& A, const Surf& B, size_t nv) const { return A.kind == Surf::Plane && B.kind == Surf::Plane && nv < 2 && norm(cross(A.f.z, B.f.z)) > 0.1; }
  struct Curves { bool have = false; std::vector<P3> seeds; Ssi r; };
  std::vector<Curves> curvesAhead() {
    std::vector<Curves> r; if (pairs.size() < 2 || par::threads() < 2 || known) return r; std::vector<std::pair<double, size_t>> w; std::vector<int> need[2]; double all = 0; w.reserve(pairs.size());
    for (size_t i = 0; i < pairs.size(); ++i) { const int fa = pairs[i].first, fb_ = pairs[i].second; const bool a = freeForm(0, fa), b = freeForm(1, fb_); if (!a && !b && S[0]->f[(size_t)fa].s.kind == Surf::Plane && S[1]->f[(size_t)fb_].s.kind == Surf::Plane) continue; const double k = a && b ? 400 : a || b ? 150 : 3; all += k; w.push_back({-k, i}); }
    if (w.size() < 2 || all < WORTH) return r; r.resize(pairs.size()); std::sort(w.begin(), w.end()); for (const auto& x : w) { const auto& p = pairs[x.second]; need[0].push_back(p.first); need[1].push_back(p.second); for (int v : commonV(p.first, p.second)) r[x.second].seeds.push_back(at(v)); } facesAhead(need);
    par::each(w.size(), [&](size_t j) { Curves& q = r[w[j].second]; const auto& p = pairs[w[j].second]; const auto &A = ctx[0][(size_t)p.first], &B = ctx[1][(size_t)p.second]; if (!A || !B) return; try { q.r = surfSurf(A->P, B->P, common(p.first, p.second), tol, q.seeds); q.have = true; } catch (...) {} }); return r; }
  static bool same(const std::vector<P3>& a, const std::vector<P3>& b) { if (a.size() != b.size()) return false; for (size_t i = 0; i < a.size(); ++i) if (a[i].x != b[i].x || a[i].y != b[i].y || a[i].z != b[i].z) return false; return true; }

  void sections() {
    std::vector<Curves> ahead = curvesAhead();
    for (size_t ip = 0; ip < pairs.size(); ++ip) { const auto& pr = pairs[ip]; const int fa = pr.first, fb_ = pr.second; const Surf &A = S[0]->f[(size_t)fa].s, &B = S[1]->f[(size_t)fb_].s; std::vector<int> cv = commonV(fa, fb_); if (idle(A, B, cv.size())) continue;
      const Ctx &CA = face(0, fa), &CB = face(1, fb_); std::vector<P3> seeds; for (int v : cv) seeds.push_back(at(v)); Curves* const got = ahead.empty() ? nullptr : &ahead[ip]; Ssi R; if (!known || !known(fa, fb_, R)) R = got && got->have && same(got->seeds, seeds) ? std::move(got->r) : surfSurf(CA.P, CB.P, common(fa, fb_), tol, seeds); if (R.same) { flush[0][(size_t)fa].push_back(fb_); flush[1][(size_t)fb_].push_back(fa); continue; }
      if (opt.contacts) for (const SsiCurve& C : R.c) if (C.tangent) reach.push_back({fa, fb_, C.c, C.t0, C.t1, C.closed});
      // (followed step by step, or free: a place that only touches can be passed by)
      if (opt.contacts && !(A.kind == Surf::Plane && B.kind != Surf::BSpline) && !(B.kind == Surf::Plane && A.kind != Surf::BSpline)) { const Box w = common(fa, fb_); const double L = 0.05 * std::min(fbx[0][(size_t)fa].size(), fbx[1][(size_t)fb_].size()); const auto tell = [&](const P3& p) { touches.push_back({fa, fb_, p}); }; ftouch::seek(A, B, CA.P.lo, CA.P.hi, w, tol, L, tell); ftouch::seek(B, A, CB.P.lo, CB.P.hi, w, tol, L, tell); }
      // on a rim only where the edge there is known to lie on the other face; else the side it is on, however near
      auto side1 = [&](int s, int g, const Ctx& C, const P3& p) { Domain::Hit h; const int w = C.D.where(p, 1.5 * tol, &h); if (w != 0 || (h.arc >= 0 && rimOn(s, C.D.arcs[(size_t)h.arc].id, 1 - s, g, p))) return w; const int w2 = C.D.where(p, 1.5 * tol, nullptr, nullptr, true); return lean && w == 0 ? 1 : w2; };
      auto both = [&](const P3& p, int& a, int& b) { a = side1(0, fb_, CA, p); b = a < 0 ? -1 : side1(1, fa, CB, p); };
      for (const P3& p : R.nodes) { int a, b; both(p, a, b); if (a <= 0 || b <= 0) continue; int v = -1; for (int w : cv) if (dist(at(w), p) <= 3 * tol) v = w; if (v < 0) { v = newVertex(p); flag(v, 0, fa); flag(v, 1, fb_); cv.push_back(v); } }
      for (const P3& p : R.touch) { int a, b; both(p, a, b); if (opt.contacts ? a >= 0 && b >= 0 : a > 0 && b > 0) touches.push_back({fa, fb_, p}); }
      const size_t nk = R.c.size(); std::vector<std::vector<Cut>> mk(nk);
      for (int v : cv) { std::vector<double> d(nk), t(nk); double best = 1e300; bool end = false; for (size_t k = 0; k < nk; ++k) { t[k] = closestOnCurve(R.c[k].c, R.c[k].t0, R.c[k].t1, at(v), &d[k]); if (d[k] < best) { best = d[k]; end = !R.c[k].closed && (t[k] <= R.c[k].t0 || t[k] >= R.c[k].t1); } }  // end: the curve stops there with the surface, short of the loose edge
        const P3 na = outward(0, fa, at(v)), nb = outward(1, fb_, at(v)); const double sn = std::max(1e-3, norm(cross(na, nb))); if (best > std::max(6 * tol, 4 * V[(size_t)v].slip) / sn && best > (end ? lean ? 40 : 10 : 2) * (offFace(0, fa, at(v)) + offFace(1, fb_, at(v))) / sn) continue; for (size_t k = 0; k < nk; ++k) if (d[k] <= std::max(2 * tol, 1.0001 * best)) { mk[k].push_back({t[k], v}); if (!R.c[k].closed && R.c[k].c.kind == Curve::Chain) for (double z : {R.c[k].t0, R.c[k].t1}) if (std::fabs(z - t[k]) > 0.5 && dist(R.c[k].c.eval(z), at(v)) <= 2 * tol) mk[k].push_back({z, v}); } }  // (a branch from a node round to the same node: both ends)
      for (size_t k = 0; k < nk; ++k) { SsiCurve& C = R.c[k]; std::vector<Cut>& m = mk[k]; std::sort(m.begin(), m.end(), [](const Cut& a, const Cut& b) { return a.t < b.t; }); const double T = C.t1 - C.t0; const Curve* store = nullptr;
        auto keep = [&](double t0, double t1, int v0, int v1) { if (!store) { own.push_back(C.c); store = &own.back(); } Piece p; p.v0 = v0; p.v1 = v1; p.c = store; p.t0 = t0; p.t1 = t1; 
          if (C.closed && C.c.kind == Curve::Chain && t1 > C.t1) { // over the end of a closed chain: turned so that it is one stretch
            Curve q = C.c; const int n = (int)q.pts.size() - 1, sh = (int)std::floor(t0); q.pts.clear(); q.qa.clear(); q.qb.clear(); for (int i = 0; i <= n; ++i) { const size_t j = (size_t)((i + sh) % n); q.pts.push_back(C.c.pts[j]); q.qa.push_back(C.c.qa[j]); q.qb.push_back(C.c.qb[j]); } if (t1 - sh > n) { q.pts.push_back(q.pts[1]); q.qa.push_back(q.qa[1]); q.qb.push_back(q.qb[1]); } own.push_back(q); p.c = &own.back(); p.t0 = t0 - sh; p.t1 = t1 - sh; }
          auto it = byEnds.find({std::min(v0, v1), std::max(v0, v1)}); if (it != byEnds.end()) {  // the edge itself: at every place no farther from it than two surfaces that lie so nearly along one another there can tell (the places of a followed curve crowd at its ends: how long it is goes by the farthest)
            const double z[5] = {0.5, 0.23, 0.77, 0.1, 0.9}; P3 x[5]; double far = 0, lim[5]; for (int i = 0; i < 5; ++i) { x[i] = mid(p, z[i]); far = std::max(far, dist(at(v0), x[i])); }
            for (int i = 0; i < 5; ++i) lim[i] = std::max(3 * tol, std::min(3 * tol / std::max(1e-3, norm(cross(outward(0, fa, x[i]), outward(1, fb_, x[i])))), 0.05 * far)); for (int q : it->second) { bool same = true; for (int i = 0; i < 5 && same; ++i) same = gapTo(pc[(size_t)q], x[i]) <= lim[i]; if (same) return; } }
          const int id = addPiece(p); addContact(id, 0, fa, false, -1); addContact(id, 1, fb_, false, -1); extra[0][(size_t)fa].push_back(id); extra[1][(size_t)fb_].push_back(id); };
        // the places of a followed curve crowd at its ends, and where it comes to a rim at a small angle the middle one of them may lie on the rim already. By its length: inside in the middle, and on the rim towards an end only, never outside. (How far an end that is kept may lie off the rim is what `both` allows, as before: 1.5 of the tolerance. Nothing is widened here)
        auto within = [&](double t0, double t1) { const int N = 128; std::vector<double> l{0}; P3 p = C.c.eval(wrap(C, t0)); std::vector<P3> x{p}; for (int i = 1; i <= N; ++i) { const P3 q = C.c.eval(wrap(C, t0 + (t1 - t0) * i / N)); l.push_back(l.back() + dist(p, q)); x.push_back(p = q); }
          int first = -1, last = -1, n = 0; for (int i = 0; i < 24; ++i) { const double w = l.back() * (i + 0.5) / 24; const size_t k = (size_t)(std::lower_bound(l.begin(), l.end(), w) - l.begin()); const double z = k == 0 ? 0 : (w - l[k - 1]) / std::max(1e-300, l[k] - l[k - 1]); int a, b; both(C.c.eval(wrap(C, t0 + (t1 - t0) * ((double)k - 1 + z) / N)), a, b); if (a < 0 || b < 0) return false; if (a > 0 && b > 0) { if (first < 0) first = i; last = i; ++n; } }
          return n > 12 && n == last - first + 1 && first < 12 && last >= 12; };
        auto stretch = [&](double t0, double t1) { int a, b; both(C.c.eval(wrap(C, t0 + 0.5 * (t1 - t0))), a, b); if (a >= 0 && b >= 0 && a + b < 2) { const bool steps = C.c.kind == Curve::Chain; for (int i = 0; i < (steps ? 12 : 3); ++i) { const P3 x = C.c.eval(wrap(C, t0 + (steps ? (i + 0.5) / 12 : i == 0 ? 0.27 : i == 1 ? 0.71 : 0.04) * (t1 - t0))); both(x, a, b); if (!(a > 0 && b > 0)) continue; const double far = 3 * tol / std::max(1e-3, norm(cross(outward(0, fa, x), outward(1, fb_, x))));  // (where the two lie nearly one along the other the curve is known no better than that. What is followed step by step can go from a rim over to another curve of the two; any other one lies on the rim as a whole, or was asked right where it touches it, and no vertex is there)
              if (CA.D.where(x, far) > 0 && CB.D.where(x, far) > 0 && !byLoose(0, fa, x, far) && !byLoose(1, fb_, x, far)) { if (steps && within(t0, t1)) return 1; throw FastError("near", "a section curve leaves a rim where no vertex is"); } } return 0; } int a2, b2; both(C.c.eval(wrap(C, t0 + 0.27 * (t1 - t0))), a2, b2); const bool in = a > 0 && b > 0, in2 = a2 > 0 && b2 > 0, out = a < 0 || b < 0, out2 = a2 < 0 || b2 < 0; if ((in && out2) || (out && in2)) throw FastError("near", "a section curve leaves a face where no vertex is"); return in ? 1 : out ? -1 : 0; };
        if (m.empty()) { if (!C.closed) { if (C.c.kind == Curve::Chain) { int a, b; both(C.c.eval(0.5 * (C.t0 + C.t1)), a, b); if (a > 0 && b > 0 && !C.tangent) throw FastError("near", "a section curve ends inside a face"); } continue; } if (stretch(C.t0, C.t1) != 1) continue; if (C.tangent && !lines) { touches.push_back({fa, fb_, C.c.eval(C.t0 + 0.4 * T), true}); continue; } const int v = newVertex(C.c.eval(C.t0)); flag(v, 0, fa); flag(v, 1, fb_); keep(C.t0, C.t1, v, v); continue; }
        const size_t n = m.size(); for (size_t i = 0; i < (C.closed ? n : n - 1); ++i) { const Cut &x = m[i], &y = m[(i + 1) % n]; double t1 = y.t + (i + 1 == n ? T : 0); if (!(t1 > x.t)) continue; if (x.v == y.v && n > 1) { double L = 0; for (double q : {0.3, 0.6}) L = std::max(L, dist(C.c.eval(wrap(C, x.t + q * (t1 - x.t))), at(x.v))); if (L <= 3 * tol) continue; }
          if (stretch(x.t, t1) != 1) continue; if (C.tangent && !lines) { touches.push_back({fa, fb_, C.c.eval(wrap(C, 0.5 * (x.t + t1))), true}); continue; } keep(x.t, t1, x.v, y.v); } } } }
  static double wrap(const SsiCurve& C, double t) { return C.closed && t > C.t1 && C.c.kind == Curve::Chain ? t - (C.t1 - C.t0) : t; }

  void pierced() {  // a curve that was missed would leave a face whole and be told inside or outside as a whole: wrong without a sign
    for (const Pierce& q : pierce) { const int v = root(q.v); bool ok = false; for (int x : extra[q.s][(size_t)q.f]) if (root(pc[(size_t)x].v0) == v || root(pc[(size_t)x].v1) == v) { ok = true; break; } if (ok) continue; for (const Ring& r : S[q.s]->f[(size_t)q.f].rings) for (const Half& h : r.h) for (const Dart& d : pieces[q.s][(size_t)h.e]) if (root(pc[(size_t)d.pc].v0) == v || root(pc[(size_t)d.pc].v1) == v) ok = true;
      if (!ok) throw FastError("near", "an edge goes through a face where no section curve was found"); } }

  // ---- 6
  int dv0(const Dart& d) const { const Piece& p = pc[(size_t)d.pc]; return d.rev ? p.v1 : p.v0; } int dv1(const Dart& d) const { const Piece& p = pc[(size_t)d.pc]; return d.rev ? p.v0 : p.v1; }
  P3 leaving(const Dart& d) const {  // the direction in which it leaves its first vertex
    const Piece& p = pc[(size_t)d.pc]; const double t = d.rev ? p.t1 : p.t0; P3 g; const P3 x = p.c->eval(t, &g); if (p.c->kind == Curve::Chain) { const double h = std::min(0.5 * (p.t1 - p.t0), 0.02); g = p.c->eval(p.t0 + (d.rev ? p.t1 - p.t0 - h : h)) - x; if (d.rev) g = g * -1; UV a = p.c->sa.nearest(x), b = p.c->sb.nearest(x); const P3 n = cross(p.c->sa.normal(a.u, a.v), p.c->sb.normal(b.u, b.v)); if (norm(n) > 1e-4) g = unit(n) * (dot(n, g) < 0 ? -1.0 : 1.0); } return unit(g) * (d.rev ? -1.0 : 1.0); }
  P3 along(const Dart& d, double rho) const { const Piece& p = pc[(size_t)d.pc]; double a = 0, b = 1; auto at_ = [&](double k) { return p.c->eval(d.rev ? p.t1 - k * (p.t1 - p.t0) : p.t0 + k * (p.t1 - p.t0)); }; const P3 o = at_(0); for (double k : {0.02, 0.05, 0.1, 0.2, 0.35, 0.5}) { if (dist(at_(k), o) >= rho) { b = k; break; } a = k; } for (int it = 0; it < 30; ++it) { const double m = 0.5 * (a + b); (dist(at_(m), o) < rho ? a : b) = m; } return at_(0.5 * (a + b)); }
  double reachOf(const Dart& d) const { const Piece& p = pc[(size_t)d.pc]; const P3 a = p.c->eval(d.rev ? p.t1 : p.t0); double r = 0; for (double k : {0.25, 0.5}) r = std::max(r, dist(a, p.c->eval(p.t0 + (d.rev ? 1 - k : k) * (p.t1 - p.t0)))); return r; }

  bool atApex(const Surf& s, const P3& p) const { return (s.kind == Surf::Cone && std::fabs(s.r + s.f.local(p).z * std::tan(s.r2)) <= 4 * tol); }
  double angleAt(const Face& F, const P3& p, bool apex, const P3& n, const P3& ex, const P3& ey, const P3& d) const { (void)n; (void)p; if (!apex) return std::atan2(dot(d, ey), dot(d, ex)); const P3 l{dot(d, F.s.f.x), dot(d, F.s.f.y), 0}; double a = std::atan2(l.y, l.x); if (F.s.r2 > 0) a = -a; return F.flip ? -a : a; }

  // the faces one by one do not know of each other: each writes only its own list of regions (and its own extra[s][f])
  std::vector<char> mixed;  // Options::parts: faces of A whose regions have no order that is known
  void splitFaces() {
    mixed.assign(S[0]->f.size(), 0);
    double all = 0; for (int s = 0; s < 2; ++s) for (int f = 0; f < (int)S[s]->f.size(); ++f) if (!extra[s][(size_t)f].empty()) all += freeForm(s, f) ? 100 : 15;
    if (all < WORTH || par::threads() < 2) { for (int s = 0; s < 2; ++s) for (int f = 0; f < (int)S[s]->f.size(); ++f) splitFace(s, f, reg); return; }
    uf.flat(); std::vector<std::pair<int, int>> l; for (int s = 0; s < 2; ++s) for (int f = 0; f < (int)S[s]->f.size(); ++f) l.push_back({s, f});
    std::vector<std::vector<Region>> r(l.size()); par::each(l.size(), [&](size_t i) { splitFace(l[i].first, l[i].second, r[i]); }); for (auto& q : r) for (Region& x : q) reg.push_back(std::move(x)); }

  // Options::parts: the part a piece in a face of A comes from, -1: the border of the face
  int partOf(int x) const { const Piece& p = pc[(size_t)x]; if (p.side == 1) return (*opt.parts)[(size_t)ef[1][(size_t)p.edge][0]]; if (p.side == 0) return -1; for (int k : conOf[(size_t)x]) if (con[(size_t)k].side == 1) return (*opt.parts)[(size_t)con[(size_t)k].face]; return -1; }
  // and the regions of the face in the order they get when the parts come one after the other: every part cuts what the ones before it have left, and what it cuts out of
  // it comes right behind that. Told only where all but one of the regions have a border of one part alone; else the face is `mixed`
  void inTurn(int f, std::vector<Region>& R) {
    std::vector<std::pair<int, size_t>> o; size_t left = 0; int many_ = 0, lo = 1 << 30, hi = -1; for (size_t i = 0; i < R.size(); ++i) { int a = -2; bool one = true; for (const auto& l : R[i].loops) for (const Dart& d : l) { const int p = partOf(d.pc); if (p >= 0) { lo = std::min(lo, p); hi = std::max(hi, p); } if (a == -2) a = p; if (p != a || p < 0) one = false; } if (one && a >= 0) o.push_back({-a, i}); else { left = i; ++many_; } }
    if (lo >= hi) return; if (many_ != 1) { mixed[(size_t)f] = 1; return; } std::stable_sort(o.begin(), o.end(), [](const auto& a, const auto& b) { return a.first < b.first; }); std::vector<Region> q; q.push_back(std::move(R[left])); for (const auto& x : o) q.push_back(std::move(R[x.second])); R = std::move(q); }

  // the same for the rings, when faces of the result are made one: what a part brings into a face it lies flush with (a ball at the foot of a pin) comes before the rings
  // of the parts after it. came: of each ring of the result the part it is of, -1: of A
  std::vector<std::vector<int>> came;
  std::vector<int> partsOf(const Region& G) const {
    std::vector<int> k; if (G.side == 1) { k.assign(G.loops.size(), (*opt.parts)[(size_t)G.face]); return k; } int a = -2; bool one = true; for (const auto& l : G.loops) { int lo = 1 << 30; for (const Dart& d : l) { const int p = partOf(d.pc); lo = std::min(lo, p); if (a == -2) a = p; if (p != a || p < 0) one = false; } k.push_back(lo); } if (one) return k;
    for (size_t i = 0; i < k.size(); ++i) for (const Dart& d : G.loops[i]) if (partOf(d.pc) != k[i]) k[i] = -1; return k; }
  void mergeInTurn(Solid& R, bool planes) const {
    if (came.size() != R.f.size()) throw FastError("parts", "the order of the rings is not told"); const Solid was = R; std::vector<int> kept; if (!mergeFaces(R, tol, planes, nullptr, &kept)) return; std::vector<char> left(was.f.size(), 0); for (int f : kept) left[(size_t)f] = 1;
    using K = std::pair<double, std::pair<double, double>>; auto key = [](const Solid& S, const Half& h) { const Edge& e = S.e[(size_t)h.e]; const P3& q = S.v[(size_t)(h.rev ? e.v1 : e.v0)].p; return K{q.x, {q.y, q.z}}; }; std::map<K, std::vector<std::pair<int, int>>> from;
    for (size_t f = 0; f < was.f.size(); ++f) for (size_t i = 0, n = 0; i < was.f[f].rings.size(); ++i) if (!was.f[f].rings[i].h.empty()) { const int c = came[f][n++]; for (const Half& h : was.f[f].rings[i].h) from[key(was, h)].push_back({(int)f, c}); }
    auto like = [&](int a, int b) { const Face &x = was.f[(size_t)a], &y = was.f[(size_t)b]; const double c = dot(x.s.f.z, y.s.f.z); return x.s.kind == y.s.kind && (x.s.kind == Surf::Plane ? (x.flip == y.flip ? c : -c) > 1 - 1e-6 : x.s.kind == Surf::Sphere || std::fabs(c) > 1 - 1e-6); };
    for (size_t j = 0; j < R.f.size(); ++j) { Face& f = R.f[j]; std::vector<std::pair<int, size_t>> o; bool sorted = true; for (size_t i = 0; i < f.rings.size(); ++i) { if (f.rings[i].h.empty()) continue; int k = 1 << 30; for (const Half& h : f.rings[i].h) { const auto it = from.find(key(R, h)); if (it != from.end()) for (const auto& w : it->second) if (w.first == kept[j] || (!left[(size_t)w.first] && like(w.first, kept[j]))) k = std::min(k, w.second); }
        if (k == 1 << 30) throw FastError("parts", "the order of the rings is not told"); if (!o.empty() && k < o.back().first) sorted = false; o.push_back({k, i}); }
      if (sorted) continue; std::vector<size_t> to; for (const auto& x : o) to.push_back(x.second); std::stable_sort(o.begin(), o.end(), [](const auto& a, const auto& b) { return a.first < b.first; }); std::vector<Ring> q = f.rings; for (size_t i = 0; i < o.size(); ++i) q[to[i]] = f.rings[o[i].second]; f.rings = std::move(q); } }

  void splitFace(int s, int f, std::vector<Region>& reg) {
    const Face& F = S[s]->f[(size_t)f]; std::vector<int>& X = extra[s][(size_t)f]; std::sort(X.begin(), X.end()); X.erase(std::unique(X.begin(), X.end()), X.end()); if (opt.parts && s == 0) std::stable_sort(X.begin(), X.end(), [&](int a, int b) { return partOf(a) < partOf(b); });
    bool touched = !X.empty(); if (!touched) for (const Ring& r : F.rings) for (const Half& h : r.h) { const auto& q = pieces[s][(size_t)h.e]; if (q.size() != 1 || pc[(size_t)q[0].pc].edge != h.e || pc[(size_t)q[0].pc].side != s) touched = true; }
    if (!touched) { Region R; R.side = s; R.face = f; R.original = true; for (const Ring& r : F.rings) { if (r.h.empty()) { R.poles.push_back(base[s] + r.pole); continue; } R.loops.emplace_back(); for (const Half& h : r.h) R.loops.back().push_back({pieces[s][(size_t)h.e][0].pc, h.rev}); } reg.push_back(std::move(R)); return; }
    std::vector<int> poles; const auto rings = ringsNoSeam(F, S[s]->e, &poles); std::vector<std::vector<Dart>> bl; for (const auto& r : rings) { bl.emplace_back(); for (const Half& h : r) { const auto& q = pieces[s][(size_t)h.e]; if (!h.rev) for (const Dart& d : q) bl.back().push_back(d); else for (size_t i = q.size(); i-- > 0;) bl.back().push_back({q[i].pc, !q[i].rev}); } if (bl.back().empty()) bl.pop_back(); }
    if (X.empty()) { Region R; R.side = s; R.face = f; R.loops = bl; for (int p : poles) R.poles.push_back(base[s] + p); reg.push_back(std::move(R)); return; }
    std::vector<std::vector<Dart>> loops;
    for (int round = 0;; ++round) {
      std::vector<Dart> d; std::vector<char> inner; for (const auto& l : bl) for (const Dart& x : l) { d.push_back(x); inner.push_back(0); } for (int x : X) { bool dup = false; for (size_t i = 0; i < d.size() && !inner[i]; ++i) if (d[i].pc == x) dup = true; if (dup) continue; d.push_back({x, false}); inner.push_back(1); d.push_back({x, true}); inner.push_back(1); }
      // at every vertex: the ends of the darts in order round the outward normal
      struct En { int dart; bool out; double a; }; std::unordered_map<int, std::vector<En>> at_; at_.reserve(d.size() * 2); for (size_t i = 0; i < d.size(); ++i) { at_[dv0(d[i])].push_back({(int)i, true, 0}); at_[dv1(d[i])].push_back({(int)i, false, 0}); }
      std::vector<int> next(d.size(), -1);
      for (auto& kv : at_) { auto& l = kv.second; if (l.size() == 2 && l[0].out != l[1].out) { next[(size_t)(l[0].out ? l[1].dart : l[0].dart)] = l[0].out ? l[0].dart : l[1].dart; continue; }
        const P3 p = at(kv.first); const bool apex = atApex(F.s, p); const P3 n = outward(s, f, p); P3 ex = std::fabs(n.x) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0}; ex = unit(ex - n * dot(ex, n)); const P3 ey = cross(n, ex);
        for (En& e : l) { const Dart& q = d[(size_t)e.dart]; const Dart o = e.out ? q : Dart{q.pc, !q.rev}; e.a = angleAt(F, p, apex, n, ex, ey, leaving(o)); }
        std::sort(l.begin(), l.end(), [](const En& a, const En& b) { return a.a < b.a; }); const size_t m = l.size();
        // the same direction: which is which a little farther on
        { size_t g = 0; double w = -1; for (size_t i = 0; i < m; ++i) { double q = l[(i + 1) % m].a - l[i].a; if (i + 1 == m) q += TWO_PI; if (q > w) { w = q; g = (i + 1) % m; } } std::rotate(l.begin(), l.begin() + (long long)g, l.end()); for (size_t i = 1; i < m; ++i) while (l[i].a < l[i - 1].a - 1e-12) l[i].a += TWO_PI;
          for (size_t i = 0; i < m;) { size_t j = i + 1; while (j < m && l[j].a - l[j - 1].a < 0.02) ++j; bool same = true; for (size_t k = i + 1; k < j; ++k) if (d[(size_t)l[k].dart].pc != d[(size_t)l[i].dart].pc) same = false; if (j - i > 1 && !same) { double rho = 1e300; for (size_t k = i; k < j; ++k) rho = std::min(rho, reachOf(l[k].out ? d[(size_t)l[k].dart] : Dart{d[(size_t)l[k].dart].pc, !d[(size_t)l[k].dart].rev})); rho *= 0.5; const double ref = l[i].a;
              for (size_t k = i; k < j; ++k) { const Dart& q = d[(size_t)l[k].dart]; const Dart o = l[k].out ? q : Dart{q.pc, !q.rev}; const P3 y = along(o, rho); double a; if (apex) a = angleAt(F, p, apex, n, ex, ey, y - p); else { const P3 ny = n; a = angleAt(F, p, false, ny, ex, ey, y - p); } l[k].a = ref + std::remainder(a - ref, TWO_PI); } std::sort(l.begin() + (long long)i, l.begin() + (long long)j, [](const En& a, const En& b) { return a.a < b.a; }); } i = j; } }
        // an incoming dart goes on with the first outgoing one clockwise from where it came. Both directions of one inner piece share the place: the outgoing comes last
        for (size_t i = 0; i < m; ++i) { if (l[i].out) continue; const int pi = d[(size_t)l[i].dart].pc; int got = -1; for (size_t k = 1; k <= m; ++k) { const En& e = l[(i + m - k) % m]; if (!e.out) continue; if (d[(size_t)e.dart].pc == pi && d[(size_t)e.dart].rev != d[(size_t)l[i].dart].rev && inner[(size_t)e.dart]) { if (got < 0) got = -2 - e.dart; continue; } got = e.dart; break; } if (got <= -2) got = -2 - got; next[(size_t)l[i].dart] = got; } }
      for (int x : next) if (x < 0) throw FastError("near", "a ring of a cut face does not go on");
      { std::vector<char> tk(d.size(), 0); for (int x : next) { if (tk[(size_t)x]) throw FastError("near", "two rings of a cut face run into one"); tk[(size_t)x] = 1; } }
      loops.clear(); std::vector<int> lp(d.size(), -1); for (size_t i = 0; i < d.size(); ++i) { if (lp[i] >= 0) continue; loops.emplace_back(); size_t j = i; do { lp[j] = (int)loops.size() - 1; loops.back().push_back(d[j]); j = (size_t)next[j]; } while (j != i); }
      std::vector<int> drop; for (size_t i = 0; i + 1 < d.size(); ++i) if (inner[i] && inner[i + 1] && d[i].pc == d[i + 1].pc && lp[i] == lp[i + 1]) drop.push_back(d[i].pc);
      if (drop.empty()) break; if (round > 20) throw FastError("near", "loose section pieces in a face"); std::vector<int> Y; for (int x : X) if (!has(drop, x)) Y.push_back(x); X = Y; if (X.empty()) { loops = bl; break; } }
    bool grouped = false; std::unique_ptr<Domain> whole; std::vector<int> grp = group(F, loops, grouped, whole); const int ng = grp.empty() ? 0 : 1 + *std::max_element(grp.begin(), grp.end()); std::vector<Region> R((size_t)std::max(ng, 1)); for (Region& r : R) { r.side = s; r.face = f; } for (size_t i = 0; i < loops.size(); ++i) R[(size_t)grp[i]].loops.push_back(loops[i]); if (R.size() == 1) R[0].D = std::move(whole);
    if (grouped && R.size() > 1) for (size_t i = 0; i < R.size(); ++i) { UV q; P3 p; if (!insideOf(R[i], q, p)) continue; for (size_t j = 0; j < R.size(); ++j) if (j != i && dom(R[j]).whereUV(q, p, 0) > 0) {
          // (a lens so thin that its polylines cross: looked at again with finer ones, and those are kept)
          bool in = true; for (double k : {1. / 16, 1. / 256, 1. / 4096}) { std::unique_ptr<Domain> D(new Domain(domainOf(F, R[j].loops, k))); if (D->whereUV(q, p, 0) > 0) continue; R[j].D = std::move(D); R[j].finer = true; in = false; break; } if (in) throw FastError("near", "two regions of a cut face lie over one another"); } }
    for (int p : poles) { const int v = root(base[s] + p); bool used = false; for (const auto& l : loops) for (const Dart& q : l) if (dv0(q) == v) used = true; if (used) continue;
      // (a ring that only goes along one edge and back - a seam left over by a rounding, reaching past the face - is no apex: its point lies on
      // the border, far from where the cone ends in a point. Read past it, as on a ball below; the apex itself is within a tolerance of that point, 2026-12-25)
      if (F.s.kind == Surf::Cone && std::fabs(std::tan(F.s.r2)) > 1e-12 && dist(at(v), F.s.f.o - F.s.f.z * (F.s.r / std::tan(F.s.r2))) > 1e3 * tol) continue;
      if (R.size() == 1) { R[0].poles.push_back(v); continue; } if (F.s.kind == Surf::Sphere && !Domain::atPole(F.s, at(v), 1e-2 * F.s.r)) continue;  // (a vertex by itself on a ball, no pole: some files have one)
      bool put_ = false; for (Region& r : R) { const Domain& D = dom(r); UV q = F.s.nearest(at(v)); if (F.s.kind == Surf::Cone) q = {0.7123, -F.s.r / std::tan(F.s.r2)}; else if (F.s.kind == Surf::Sphere) q = {0.7123, q.v > 0 ? PI / 2 - 1e-9 : 1e-9 - PI / 2}; if (D.whereUV(q, at(v), 0) > 0) { r.poles.push_back(v); put_ = true; break; } } if (!put_) throw FastError("near", "the apex is in no region"); }
    if (opt.parts && s == 0 && R.size() > 1) inTurn(f, R); for (Region& r : R) reg.push_back(std::move(r)); }

  std::vector<std::vector<Arc>> arcsOf(const std::vector<std::vector<Dart>>& L) { std::vector<std::vector<Arc>> A; for (const auto& l : L) { A.emplace_back(); for (const Dart& d : l) { const Piece& p = pc[(size_t)d.pc]; A.back().push_back({p.c, p.t0, p.t1, d.rev, p.tol, d.pc}); } } return A; }
  Domain domainOf(const Face& F, const std::vector<std::vector<Dart>>& L, double finer = 1) { const auto A = arcsOf(L); Box b; for (const auto& l : A) for (const Arc& a : l) { const Box c = curveBox(*a.c, a.t0, a.t1); b.add(c.lo); b.add(c.hi); } return Domain(F.s, F.flip, A, std::max(defaultSag(b) * finer, 0.5 * tol)); }
  const Domain& dom(Region& r) { if (r.original) return face(r.side, r.face).D; if (!r.D) r.D.reset(new Domain(domainOf(S[r.side]->f[(size_t)r.face], r.loops))); return *r.D; }
  // a point inside; a region narrower than the polylines are off their curves (a thin ring): with finer ones
  bool insideOf(Region& r, UV& q, P3& p) { if (dom(r).inRing(tol, q, p)) return true; if (dom(r).inside(q, p)) return true; for (double k : {1. / 16, 1. / 256}) { const Domain D = r.original ? faceDomain(*S[r.side], r.face, std::max(k * dom(r).sag, 0.5 * tol)) : domainOf(S[r.side]->f[(size_t)r.face], r.loops, k); if (D.inside(q, p) && dom(r).where(p, 0) >= 0) return true; } return false; }

  // which rings bound one region: scan lines, the stretch between a crossing that goes in and the next that comes out belongs to one region
  // (grouped: it was not plain from the vertices alone)
  bool thinLoop(const Domain& D, const Domain::Loop& l) const {  // does the loop hold less than what lies between its polyline and its curves (where that is more than the tolerance)
    double dev = 0; for (const auto& g : l.seg) dev = std::max(dev, g.dev); if (!(dev > tol) || l.wx || l.wy || l.q.size() < 2) return false; const UV& o = l.q[0]; double A = 0, len = 0, E, G_, H; UV c{0, 0}; for (const UV& q : l.q) { c.u += q.u / (double)l.q.size(); c.v += q.v / (double)l.q.size(); }
    D.metric(D.uvOf(c.u, c.v), E, G_, H); for (size_t k = 0; k + 1 < l.q.size(); ++k) { const UV &a = l.q[k], &b = l.q[k + 1]; const double x = b.u - a.u, y = b.v - a.v; A += 0.5 * ((a.u - o.u) * (b.v - o.v) - (a.v - o.v) * (b.u - o.u)); len += std::sqrt(std::max(0.0, E * x * x + 2 * G_ * x * y + H * y * y)); }
    return std::fabs(A) * std::sqrt(std::max(0.0, E * H - G_ * G_)) <= 0.5 * len * dev; }
  std::vector<int> group(const Face& F, const std::vector<std::vector<Dart>>& L, bool& grouped, std::unique_ptr<Domain>& whole, double first_ = 1) {  // whole: of all rings together, where that is asked for; first_: how fine its polylines are to begin with
    const size_t n = L.size(); std::vector<int> r(n); grouped = false; if (n == 1) return {0};
    { UF u; std::unordered_map<int, int> first; u.init(n); for (size_t i = 0; i < n; ++i) for (const Dart& d : L[i]) { auto it = first.find(dv0(d)); if (it == first.end()) first[dv0(d)] = (int)i; else u.join((int)i, it->second); } int c = 0; for (size_t i = 0; i < n; ++i) if (u.find((int)i) == (int)i) ++c; if (c == 1 && !(F.s.periodicU() && F.s.periodicV())) { for (size_t i = 0; i < n; ++i) r[i] = (int)i; return r; } }
    grouped = true; whole.reset(new Domain(domainOf(F, L, first_)));
    // a loop with no more in it than its polyline is off (a chord and the flat arc over it: the arc is one straight piece as well, 00000346) lies on itself there, and the
    // lines through it say what the rounding says: the border is drawn finer. A loop that has nothing in it (both sides of a circle) is not off, and stays
    for (double k : {1. / 16, 1. / 256, 1. / 4096}) { if (k >= first_) continue; bool thin = false; for (const auto& l : whole->loops) thin = thin || thinLoop(*whole, l); if (!thin) break; whole.reset(new Domain(domainOf(F, L, k))); }
    const Domain& D = *whole; UF u; u.init(n + 1); const int top = (int)n; bool usedTop = false; std::vector<char> hole(n, 0); std::vector<std::pair<double, std::vector<Domain::Cross>>> seen[2]; std::vector<double> wide[2]; double least[2] = {0, 0};  // wide: the width of each loop; a side of no width (a line along the scan) says nothing. least: no width either, 1e-9 of the period (or of the widest loop): a loop that runs along the scan is as wide as its rounding (1e-15, two coaxial rings a hair apart turned: the two sides of one circle were told to be one region) seen: the good lines of either way (closed both ways only)
    // two rings with the two sides of one piece bound two regions, unless the face is closed both ways and both rings go round it. Where a loose file makes the
    // lines disagree, the joins that most lines tell go first and one that would bring such rings together is left out
    std::map<std::pair<int, int>, int> told; auto vote = [&](int a, int b) { if (a != b) ++told[{std::min(a, b), std::max(a, b)}]; };
    Domain::Strips strips; bool many = false;  // many: a border not closed in x with many pieces is looked up in strips of x (the same crossings in the same order: a plate with 700 holes is asked 5,000 lines)
    auto scan = [&](const Domain& Q, double x, int way) { std::vector<Domain::Cross> c; if (many) Q.lines(strips, x, c); else Q.lines(x, c); const size_t m = c.size(); if (!m) return; for (const auto& k : c) { const auto& q = Q.loops[(size_t)k.loop].q; const size_t g = (size_t)k.seg; if (std::fabs(q[g + 1].u - q[g].u) < std::max(1e-6 * wide[way][(size_t)k.loop], least[way])) return; } std::vector<int> id(m), ar(m); for (size_t i = 0; i < m; ++i) { const auto& sg = Q.loops[(size_t)c[i].loop].seg[(size_t)c[i].seg]; ar[i] = sg.arc; id[i] = sg.arc < 0 ? -1 - (int)i : Q.arcs[(size_t)sg.arc].id; }
      std::vector<char> done(m, 0); for (size_t i = 0; i < m; ++i) if (!done[i]) for (size_t j = i + 1; j < std::min(m, i + 8); ++j) if (!done[j] && id[i] == id[j] && ar[i] != ar[j] && c[i].dir == -c[j].dir) { done[i] = done[j] = 1; const double y = 0.5 * (c[i].y + c[j].y); c[i].y = c[j].y = y; break; }
      auto lower = [&](const Domain::Cross& a, const Domain::Cross& b) { return a.y != b.y ? a.y < b.y : a.dir * Q.left < b.dir * Q.left; }; if (!std::is_sorted(c.begin(), c.end(), lower)) std::stable_sort(c.begin(), c.end(), lower);
      for (size_t i = 0; i + 1 < m; ++i) if ((c[i].dir > 0) == (c[i + 1].dir > 0)) return; const bool lowIn = c[0].dir * Q.left < 0, highIn = c[m - 1].dir * Q.left > 0; if (Q.Ty > 0) { if (lowIn != highIn) return; if (highIn) vote(c[m - 1].loop, c[0].loop); } else { if ((lowIn || highIn) && F.s.kind != Surf::Sphere && F.s.kind != Surf::Cone && F.s.kind != Surf::BSpline) return; if (highIn) { vote(c[m - 1].loop, top); usedTop = true; } }
      for (size_t i = 0; i + 1 < m; ++i) if (c[i].dir * Q.left > 0) vote(c[i].loop, c[i + 1].loop); if (Q.Ty > 0) seen[way].push_back({x, c}); };
    auto all = [&](const Domain& Q, int way) { double from = 1e300, to = -1e300; size_t pieces = 0; for (const auto& l : Q.loops) { double lo = 1e300, hi = -1e300; for (const UV& q : l.q) lo = std::min(lo, q.u), hi = std::max(hi, q.u); wide[way].push_back(hi - lo); from = std::min(from, lo); to = std::max(to, hi); pieces += l.q.size(); }
      many = Q.Tx == 0 && Q.loops.size() > 8 && pieces > 64; if (many) strips = Q.strips(from, to);
      least[way] = 1e-9 * (Q.Tx > 0 ? Q.Tx : *std::max_element(wide[way].begin(), wide[way].end()));
      for (size_t li = 0; li < Q.loops.size(); ++li) { const auto& l = Q.loops[li]; const double none = std::max(1e-6 * wide[way][li], least[way]); size_t t = 0; for (size_t i = 0; i < l.q.size(); ++i) if (l.q[i].v > l.q[t].v) t = i; const size_t m = l.q.size() - 1; int got = 0; for (size_t k = 0; k < m && got < 2; ++k) { const size_t i = (t + k) % m; const double w = l.q[i + 1].u - l.q[i].u; if (std::fabs(w) <= none) continue; ++got; scan(Q, l.q[i].u + 0.113 * w, way); scan(Q, l.q[i].u + 0.531 * w, way); } got = 0; for (size_t k = 0; k < m && got < 2; ++k) { const size_t i = (t + m - 1 - k) % m; const double w = l.q[i].u - l.q[i + 1].u; if (std::fabs(w) <= none) continue; ++got; scan(Q, l.q[i + 1].u + 0.113 * w, way); scan(Q, l.q[i + 1].u + 0.531 * w, way); } } };
    all(D, 0); if (D.Tx > 0 && D.Ty > 0) { Domain Q = D; for (auto& l : Q.loops) { for (UV& q : l.q) std::swap(q.u, q.v); std::swap(l.wx, l.wy); } Q.bound(); std::swap(Q.Tx, Q.Ty); Q.swap = !Q.swap; Q.left = -Q.left; all(Q, 1);
      // where two good lines cross, the stretches of both lie in one region
      auto stretch = [](const std::vector<Domain::Cross>& c, double y, double T, int l, std::array<int, 2>& o) { y -= T * std::floor(y / T); const size_t m = c.size(); size_t k = 0; while (k < m && c[k].y < y) ++k; const Domain::Cross &a = c[(k + m - 1) % m], &b = c[k % m]; if (std::min(std::fabs(y - a.y), std::fabs(b.y - y)) < 1e-6 * T || a.dir * l < 0) return false; o = {a.loop, b.loop}; return true; };
      for (const auto& a : seen[0]) for (const auto& b : seen[1]) { std::array<int, 2> i, j; if (stretch(a.second, b.first, D.Ty, D.left, i) && stretch(b.second, a.first, Q.Ty, Q.left, j)) { vote(i[0], i[1]); vote(i[0], j[0]); vote(j[0], j[1]); } } }
    // (which must stay apart, by the roots of the rings joined so far: hers - pairs of rings, kept with both; has - 1 a ring that goes round from outside, 2 one that goes round the surface: no two
    // of the first, and on a cylinder none of the one with one of the other. Not all pairs of those: a plate with thousands of pins has millions)
    { std::vector<std::vector<int>> hers(n + 1); std::vector<char> has(n + 1, 0); { std::vector<std::pair<int, int>> apart; std::unordered_map<int, int> side; for (size_t i = 0; i < n; ++i) for (const Dart& d : L[i]) { auto it = side.find(d.pc); if (it == side.end()) side[d.pc] = (int)i; else if (it->second != (int)i) { const auto &x = D.loops[(size_t)it->second], &y = D.loops[i]; if (!(D.Tx > 0 && D.Ty > 0) || (!x.wx && !x.wy) || (!y.wx && !y.wy)) apart.push_back({it->second, (int)i}); } }
        // on a plane, a cylinder, a cone a region has one ring at most that goes round it from outside, and then none that goes round the surface
        // (nor on any other surface that is closed neither way: its (u, v) is a plane as well. The lines alone said otherwise: at a corner where the end of one curve runs back over the other
        // by a hair, the two sides of one ring change places, and 20 of 36 lines went through such a hair, 2026-12-29)
        const bool flat = F.s.kind == Surf::Plane || F.s.kind == Surf::Cylinder || F.s.kind == Surf::Cone; if (flat || (D.Tx == 0 && D.Ty == 0)) { std::vector<int> outer, round; for (size_t i = 0; i < n; ++i) { const auto& l = D.loops[i]; if (l.wx) { round.push_back((int)i); continue; } double A = 0, len = 0, dev = 0; for (size_t k = 0; k + 1 < l.q.size(); ++k) { const UV &a = l.q[k], &b = l.q[k + 1], &o = l.q[0]; A += 0.5 * ((a.u - o.u) * (b.v - o.v) - (a.v - o.v) * (b.u - o.u)); len += std::hypot(b.u - a.u, b.v - a.v); } for (const auto& g : l.seg) dev = std::max(dev, g.dev); double E, G_, H; D.metric(D.uvOf(l.q[0].u, l.q[0].v), E, G_, H); const double sure = 4 * len * dev / std::sqrt(std::max(std::min(E, H), 1e-300)); if (A * D.left > 0 && A * D.left > sure) outer.push_back((int)i); hole[i] = flat && F.s.kind != Surf::Cone && -A * D.left > sure; }
          for (int i : outer) has[(size_t)i] |= 1; if (F.s.kind == Surf::Cylinder) for (int w : round) has[(size_t)w] |= 2; }
        std::sort(apart.begin(), apart.end()); apart.erase(std::unique(apart.begin(), apart.end()), apart.end()); for (const auto& q : apart) { hers[(size_t)q.first].push_back(q.second); hers[(size_t)q.second].push_back(q.first); } }
      std::vector<std::pair<int, std::pair<int, int>>> o; for (const auto& t : told) o.push_back({-t.second, t.first}); std::sort(o.begin(), o.end());
      for (const auto& t : o) { const int a = u.find(t.second.first), b = u.find(t.second.second); if (a == b) continue; auto &ha = hers[(size_t)a], &hb = hers[(size_t)b]; const char pa = has[(size_t)a], pb = has[(size_t)b]; if ((pa & pb & 1) || ((pa & 1) && (pb & 2)) || ((pa & 2) && (pb & 1))) continue;
        const bool less = ha.size() < hb.size(); const int far = less ? b : a; bool no = false; for (int x : less ? ha : hb) if (u.find(x) == far) { no = true; break; } if (no) continue;
        std::vector<int> l = std::move(less ? hb : ha); l.insert(l.end(), (less ? ha : hb).begin(), (less ? ha : hb).end()); ha.clear(); hb.clear(); u.join(a, b); const size_t c = (size_t)u.find(a); hers[c] = std::move(l); has[c] = pa | pb; } }
    (void)usedTop; std::map<int, int> ix; for (size_t i = 0; i < n; ++i) { const int k = u.find((int)i); if (!ix.count(k)) { const int z = (int)ix.size(); ix[k] = z; } r[i] = ix[k]; }
    // a region of a plane or a cylinder that has nothing but holes: the polylines of two rings that lie closer than they are off (two circles a hair apart, their vertices turned against
    // one another) cross, and no line said what the hole lies in. Asked again of finer ones (2026-12-27)
    if (first_ > 1. / 4096) { std::vector<char> more(ix.size(), 0); for (size_t i = 0; i < n; ++i) if (!hole[i]) more[(size_t)r[i]] = 1; if (std::find(more.begin(), more.end(), 0) != more.end()) return group(F, L, grouped, whole, first_ / 16); }
    return r; }

  // ---- 7   (a sheet: only its own regions are asked, a region of the solid gets 2, 3 or 0)
  //          state: 1 outside, -1 inside, 2 on, the outward normals agree, 3 on, opposite
  std::vector<int> state;
  void classify() {
    const int n = (int)reg.size(); state.assign((size_t)n, 0); std::vector<std::array<int, 4>> use(pc.size(), {-1, -1, -1, -1}); for (int r = 0; r < n; ++r) for (const auto& l : reg[(size_t)r].loops) for (const Dart& d : l) { const int k = 2 * reg[(size_t)r].side; auto& x = use[(size_t)d.pc]; if (x[(size_t)k] < 0) x[(size_t)k] = r; else if (x[(size_t)k + 1] < 0) x[(size_t)k + 1] = r; else throw FastError("near", "a piece bounds three regions"); }
    UF u; u.init((size_t)n); for (size_t i = 0; i < pc.size(); ++i) { if (pc[i].touch) continue; for (int k = 0; k < 4; k += 2) if (use[i][(size_t)k] >= 0 && use[i][(size_t)k + 1] >= 0) u.join(use[i][(size_t)k], use[i][(size_t)k + 1]); }
    for (int r = 0; r < n; ++r) { Region& R = reg[(size_t)r]; const auto& fl = flush[R.side][(size_t)R.face]; if (fl.empty()) continue; UV q; P3 p; if (!insideOf(R, q, p)) throw FastError("near", "a region without an inside"); for (int f : fl) { const int o = 1 - R.side; if (face(o, f).D.where(p, 0) < 0 || offFace(o, f, p) > 2 * tol) continue; state[(size_t)r] = dot(outward(R.side, R.face, p), outward(o, f, p)) > 0 ? 2 : 3; break; } }
    std::vector<double> in((size_t)n, 0), out((size_t)n, 0); std::vector<int> by((size_t)n, -1);  // by: the face of the other that said the most, where the piece lies inside it
    for (int r = 0; r < n; ++r) { Region& R = reg[(size_t)r]; if (state[(size_t)r] || (open && R.side == 0)) continue; const int o = 1 - R.side; for (const auto& l : R.loops) for (const Dart& d : l) { const Piece& p = pc[(size_t)d.pc]; if (!p.touch) continue; const double t = p.t0 + 0.47 * (p.t1 - p.t0); P3 g; const P3 x = p.c->eval(t, &g); if (d.rev) g = g * -1; const P3 ns = outward(R.side, R.face, x); P3 dir = cross(ns, unit(g)); if (norm(dir) < 0.5) continue; dir = unit(dir);
          int rim[2] = {-1, -1}, ne = -1; const Contact* one = nullptr; for (int k : conOf[(size_t)d.pc]) { const Contact& c = con[(size_t)k]; if (c.side != o) continue; if (c.rim) { (rim[0] < 0 ? rim[0] : rim[1]) = c.face; ne = c.edge; } else one = &c; }
          if (one) { const double v = dot(dir, outward(o, one->face, x)); if (std::fabs(v) > std::max(in[(size_t)r], out[(size_t)r])) by[(size_t)r] = one->face; if (v > 0) out[(size_t)r] = std::max(out[(size_t)r], v); else in[(size_t)r] = std::max(in[(size_t)r], -v); }
          else if ((p.side == o && p.edge >= 0) || ne >= 0) { const int e = p.side == o ? p.edge : ne; const int f1 = ef[o][(size_t)e][0], f2 = ef[o][(size_t)e][1]; const Edge& G = E(o, e); const double te = closestOnCurve(G.c, G.t0, G.t1, x); P3 h; G.c.eval(te, &h); h = unit(h);
            auto into = [&](int f, const P3& nn) { bool rv = false; for (const Ring& q : S[o]->f[(size_t)f].rings) for (const Half& y : q.h) if (y.e == e) rv = y.rev; return unit(cross(nn, h * (rv ? -1.0 : 1.0))); }; const P3 n1 = outward(o, f1, x), n2 = outward(o, f2, x), d1 = into(f1, n1), d2 = into(f2, n2); auto ang = [&](const P3& y) { double a = std::atan2(-dot(y, n1), dot(y, d1)); if (a < 0) a += TWO_PI; return a; };
            const double w = ang(d2), a = ang(dir); if (w < 1e-3 || w > TWO_PI - 1e-3) continue; const double m = std::min({a, TWO_PI - a, std::fabs(a - w)}); if (a < w) in[(size_t)r] = std::max(in[(size_t)r], std::min(m, 1.0)); else out[(size_t)r] = std::max(out[(size_t)r], std::min(m, 1.0)); } } }
    std::vector<double> ci((size_t)n, 0), co((size_t)n, 0); std::vector<int> rep((size_t)n, -1); for (int r = 0; r < n; ++r) { if (state[(size_t)r] || (open && reg[(size_t)r].side == 0)) continue; const int k = u.find(r); ci[(size_t)k] = std::max(ci[(size_t)k], in[(size_t)r]); co[(size_t)k] = std::max(co[(size_t)k], out[(size_t)r]); if (rep[(size_t)k] < 0) rep[(size_t)k] = r; }
    std::vector<int> cs((size_t)n, 0); for (int k = 0; k < n; ++k) { if (rep[(size_t)k] < 0) continue; const double i = ci[(size_t)k], o = co[(size_t)k]; const double weak = 0.02; if (i > weak && o > weak) throw FastError("near", "a region is told to be both inside and outside"); if (std::max(i, o) > weak) cs[(size_t)k] = o > i ? 1 : -1; else {  // two more regions of the same part must say the same: a missed contact shows here
          cs[(size_t)k] = byRay(reg[(size_t)rep[(size_t)k]]); std::vector<int> l; for (int r = rep[(size_t)k] + 1; r < n; ++r) if (!state[(size_t)r] && u.find(r) == k) l.push_back(r); if (l.size() > 2) l = {l[l.size() / 2], l.back()}; for (int r : l) if (byRay(reg[(size_t)r]) != cs[(size_t)k]) throw FastError("near", "one part is told to be both inside and outside"); } }
    for (int r = 0; r < n; ++r) if (!state[(size_t)r]) { state[(size_t)r] = cs[(size_t)u.find(r)]; const double i = in[(size_t)r], o = out[(size_t)r]; if (by[(size_t)r] >= 0 && (state[(size_t)r] < 0 ? o > i : i > o) && standsOff(reg[(size_t)r], by[(size_t)r], state[(size_t)r] < 0 ? 1 : -1)) throw FastError("near", "a region is told to be both inside and outside"); } }

  // a region that the others of its part outvote, though it says the other thing itself, if weakly (the two faces cross at a small angle): does it stand off the face f of the other solid, on the side it says
  // (1: outside), by more than two tolerances? Then a curve was missed that parts it from the others. (A wedge 0.6 long and 3.3e-5 thick, for 1.1e-5, was left out without a word, 2026-12-29)
  double asked = 0;  // the tolerance of the first try, where this is one with another: what lies within that is no fault of a finer one
  bool standsOff(Region& R, int f, int side) { const double lim = 2 * std::max(tol, asked); const int o = 1 - R.side; const Surf &F = S[R.side]->f[(size_t)R.face].s, &G = S[o]->f[(size_t)f].s; const Domain &D = dom(R), &E_ = face(o, f).D; if (D.loops.empty()) return false;
    auto off = [&](const P3& p) { const UV u = G.nearest(p); const P3 q = G.eval(u.u, u.v); return side * dot(p - q, outward(o, f, q)) > lim && dist(p, q) < 50 * lim && E_.where(q, 2 * tol) > 0; }; UV q; P3 p; if (insideOf(R, q, p) && off(p)) return true;
    UV lo{1e300, 1e300}, hi{-1e300, -1e300}; for (const auto& l : D.loops) for (const UV& w : l.q) { lo.u = std::min(lo.u, w.u); lo.v = std::min(lo.v, w.v); hi.u = std::max(hi.u, w.u); hi.v = std::max(hi.v, w.v); }
    for (int i = 1; i < 12; ++i) for (int j = 1; j < 5; ++j) { const UV w = D.uvOf(lo.u + (hi.u - lo.u) * (i - 0.5) / 11, lo.v + (hi.v - lo.v) * (j - 0.5) / 4); const P3 x = F.eval(w.u, w.v); if (D.whereUV(w, x, 2 * tol) > 0 && off(x)) return true; }
    return false; }

  // (the point of a region asked by a ray must not lie on the other solid: a ball in a cylinder of its radius, the point in the middle of the side, on
  // the ball, 2026-12-25. Another point of the region is sought on a grid of its (u, v); where every one lies on the other solid - faces flush - the first is kept)
  bool onOther(int s, const P3& p) { const int o = 1 - s; for (size_t f = 0; f < S[o]->f.size(); ++f) { Box b = fbx[o][f]; b.grow(10 * tol); Box q; q.add(p); if (!q.meets(b)) continue; const Surf& g = S[o]->f[f].s; const UV u = g.nearest(p); if (dist(g.eval(u.u, u.v), p) <= 10 * tol) return true; } return false; }
  int byRay(Region& R) { UV q; P3 p; if (!insideOf(R, q, p)) throw FastError("near", "a region without an inside");
    if (onOther(R.side, p)) { const Domain& D = dom(R); const Surf& F = S[R.side]->f[(size_t)R.face].s; UV lo{1e300, 1e300}, hi{-1e300, -1e300}; for (const auto& l : D.loops) for (const UV& w : l.q) { lo.u = std::min(lo.u, w.u); lo.v = std::min(lo.v, w.v); hi.u = std::max(hi.u, w.u); hi.v = std::max(hi.v, w.v); }
      bool got = false; for (int i = 1; i < 12 && !got && lo.u <= hi.u; ++i) for (int j = 1; j < 12 && !got; ++j) { const UV w{lo.u + (hi.u - lo.u) * (i * 0.618034 - std::floor(i * 0.618034)), lo.v + (hi.v - lo.v) * (j * 0.381966 - std::floor(j * 0.381966))}; const P3 x = F.eval(w.u, w.v); if (D.whereUV(w, x, 0) > 0 && D.where(x, 10 * tol) > 0 && !onOther(R.side, x)) { p = x; got = true; } } }
    return inSolid(1 - R.side, p) ? -1 : 1; }
  bool inSolid(int s, const P3& p) {
    Box all; for (const Box& b : fbx[s]) { all.add(b.lo); all.add(b.hi); } { Box q; q.add(p); if (!q.meets(all)) return false; } const double L = all.size() * 1.5 + 10 * tol; const P3 D[6] = {{0.5377, 0.6318, 0.5583}, {-0.7131, 0.2713, 0.6464}, {0.2117, -0.8893, 0.4053}, {0.3301, 0.1709, -0.9284}, {-0.4513, -0.5519, -0.7013}, {0.9107, -0.3307, 0.2473}};
    // (a ray is believed when two more say so than not: a root of a ray on a face can be missed where it runs in and out again close by - a twisted
    // face - and the count is then odd outside. One ray alone was wrong at 21 of 31,352 points of a twisted box, 2026-12-25)
    // Where six do not give two more one way (few rays that miss every edge, or a split), twelve more, spread over the sphere by the golden angle (M7, 2026-12-25)
    int votes[2] = {0, 0}; std::vector<P3> ways(D, D + 6); for (int k = 0; k < 12; ++k) { const double z = 1 - (2 * k + 1) / 12.0, r = std::sqrt(1 - z * z), a = 2.39996323 * k + 0.4142; ways.push_back({r * std::cos(a), r * std::sin(a), z}); }
    for (const P3& d0 : ways) { const P3 d = unit(d0); Curve c; c.kind = Curve::Line; c.f.o = p; c.f.x = d; int n = 0; bool bad = false; for (size_t f = 0; f < fbx[s].size() && !bad; ++f) { double a = 0, b = L; if (!clipLine(p, d, fbx[s][f], a, b)) continue; const Ctx& C = face(s, (int)f); const CurveHits H = curveSurf(c, 0, L, C.P, tol); if (H.on) { bad = true; break; } for (const CurveHit& h : H.h) { const int w = C.D.where(h.p, 1.5 * tol); if (w < 0) continue; if (w == 0 || h.touch || h.t < 2 * tol) { bad = true; break; } ++n; } }
      if (bad) continue; const int k = n & 1; if (++votes[k] >= votes[1 - k] + 2) return k == 1; }
    throw FastError("near", "no ray tells whether a point is inside"); }

  // the polylines of a region, where they are those that faceDomain makes of the face it becomes: the same pieces the same way round, none twice (a seam), with the same tolerances
  const Domain* checked(const Region& G, const Face& F, const Solid& R, bool turn) const {
    if (turn || G.original || !G.D || G.finer) return nullptr; const bool free = F.s.kind == Surf::BSpline; std::vector<int> e; size_t k = 0; for (const Ring& r : F.rings) for (const Half& h : r.h) { if (k >= G.D->arcs.size() || (free && R.e[(size_t)h.e].tol != G.D->arcs[k].tol)) return nullptr; ++k; e.push_back(h.e); }
    std::sort(e.begin(), e.end()); return k == G.D->arcs.size() && std::adjacent_find(e.begin(), e.end()) == e.end() ? G.D.get() : nullptr; }

  // ---- 8
  Solid assemble() { came.clear();
    const int n = (int)reg.size(); std::vector<char> keep((size_t)n, 0); for (int r = 0; r < n; ++r) { const int s = reg[(size_t)r].side, q = state[(size_t)r]; if (op == Op::Union) keep[(size_t)r] = q == 1 || (q == 2 && s == 0); else if (op == Op::Intersection) keep[(size_t)r] = q == -1 || (q == 2 && s == 0); else keep[(size_t)r] = s == 0 ? (q == 1 || q == 3) : q == -1; }
    auto holds = [&](int s, int f, const P3& p) { for (int r = 0; r < n; ++r) if (keep[(size_t)r] && reg[(size_t)r].side == s && reg[(size_t)r].face == f && dom(reg[(size_t)r]).where(p, tol) >= 0) return true; return false; };
    if (opt.parts) { std::vector<int> c(S[0]->f.size(), 0); for (int r = 0; r < n; ++r) if (keep[(size_t)r] && reg[(size_t)r].side == 0 && ++c[(size_t)reg[(size_t)r].face] > 1 && mixed[(size_t)reg[(size_t)r].face]) throw FastError("parts", "the order of the faces is not told"); }
    if (!opt.contacts) { bool any = false; for (const Touch& t : touches) if (holds(0, t.fa, t.p) && holds(1, t.fb, t.p)) { any = true; std::vector<int> l; if (!joined(t, keep, l)) { parted = true; break; } } if (any) throw FastError("config", "two faces of the result touch without crossing"); }
    Solid R; R.tol = tol; R.unit = S[0]->unit; R.unitInMetres = S[0]->unitInMetres; std::vector<int> cnt(pc.size(), 0); for (int r = 0; r < n; ++r) if (keep[(size_t)r]) for (const auto& l : reg[(size_t)r].loops) for (const Dart& d : l) ++cnt[(size_t)d.pc];
    for (size_t i = 0; i < pc.size(); ++i) if (cnt[i] == 4) throw FastError("config", "the result hangs together along an edge"); else if (cnt[i] && cnt[i] != 2) throw FastError("near", "a piece of the result has " + std::to_string(cnt[i]) + " faces");
    std::vector<int> vi(V.size(), -1), ei(pc.size(), -1); auto vtx = [&](int v) { v = root(v); if (vi[(size_t)v] < 0) { vi[(size_t)v] = (int)R.v.size(); R.v.push_back({V[(size_t)v].p, V[(size_t)v].tol}); } return vi[(size_t)v]; };
    cameFrom.clear(); std::vector<char> look; std::vector<const Domain*> had; for (int r = 0; r < n; ++r) { if (!keep[(size_t)r]) continue; const Region& G = reg[(size_t)r]; Face F; const Face& O = S[G.side]->f[(size_t)G.face]; F.s = O.s; F.flip = O.flip; const bool turn = op == Op::Difference && G.side == 1; if (turn) F.flip = !F.flip;
      for (const auto& l : G.loops) { Ring q; for (size_t i = 0; i < l.size(); ++i) { const Dart& d = l[turn ? l.size() - 1 - i : i]; int& e = ei[(size_t)d.pc]; if (e < 0) { const Piece& p = pc[(size_t)d.pc]; Edge x; x.c = *p.c; x.t0 = p.t0; x.t1 = p.t1; x.v0 = vtx(p.v0); x.v1 = vtx(p.v1); x.tol = p.tol; if (p.touch) { for (int k : conOf[(size_t)d.pc]) { const Contact& c = con[(size_t)k]; for (double z : {0.5, 0.2}) x.tol = std::max(x.tol, offFace(c.side, c.face, mid(p, z))); } if (x.tol > 20 * std::max(tol, p.tol)) throw FastError("near", "an edge is far off its face"); }
              // how far a stretch of an edge of the input lies off its own faces there: a fault of the input, not of the cut
              if (p.side >= 0 && p.c->kind != Curve::Line && !G.original) for (int f : ef[p.side][(size_t)p.edge]) for (double z : {0.21, 0.5, 0.83}) x.tol = std::max(x.tol, 1.05 * offFace(p.side, f, mid(p, z)));
              for (int k = 0; k < 2; ++k) { Vertex& w = R.v[(size_t)(k ? x.v1 : x.v0)]; w.tol = std::max(w.tol, dist(w.p, x.c.eval(k ? x.t1 : x.t0))); } e = (int)R.e.size(); R.e.push_back(std::move(x)); } q.h.push_back({e, turn ? !d.rev : d.rev}); } F.rings.push_back(std::move(q)); }
      for (int p : G.poles) { Ring q; q.pole = vtx(p); F.rings.push_back(q); } had.push_back(checked(G, F, R, turn)); if (opt.parts) came.push_back(partsOf(G)); R.f.push_back(std::move(F)); look.push_back(!G.original); cameFrom.push_back(G.side); }
    if (opt.contacts || !S[0]->contacts.empty() || !S[1]->contacts.empty()) places(R, keep); splitFans(R, opt.contacts ? &R.contacts : nullptr); cutFaces.clear(); for (size_t i = 0; i < look.size(); ++i) if (look[i]) cutFaces.push_back((int)i);
    // a vertex of the one inside a face of the other, both kept
    for (size_t v = 0; v < V.size(); ++v) { if (root((int)v) != (int)v || vi[v] < 0) continue; for (int s = 0; s < 2; ++s) for (int f : V[v].on[s]) { const auto& X = extra[s][(size_t)f]; bool part = false; for (int x : X) if (pc[(size_t)x].v0 == (int)v || pc[(size_t)x].v1 == (int)v) part = true; if (part) continue; bool own_ = false; for (const Ring& r : S[s]->f[(size_t)f].rings) { for (const Half& h : r.h) for (const Dart& d : pieces[s][(size_t)h.e]) if (pc[(size_t)d.pc].v0 == (int)v || pc[(size_t)d.pc].v1 == (int)v) { own_ = true; break; } if (r.pole >= 0 && root(base[s] + r.pole) == (int)v) own_ = true; } if (own_) continue; if (holds(s, f, V[v].p)) { if (opt.contacts) { corner((int)v, vi[v], s, f, cnt, R, keep); continue; } if (timing) std::fprintf(stderr, "  corner %zu (%g %g %g) on side %d face %d\n", v, V[v].p.x, V[v].p.y, V[v].p.z, s, f); throw FastError("config", "a corner of the one touches a face of the other in the result"); } } }
    if (opt.contacts) { tidyPlaces(R, R.contacts); for (const Touch* t : rims) { bool told = false; for (const auto& c : R.contacts) if (ftouch::away(c, t->p) <= 10 * std::max(tol, c.tol)) told = true; std::vector<int> l; if (!told && (!joined(*t, keep, l) || (!l.empty() && (vi[(size_t)l[0]] < 0 || fansAt(R, vi[(size_t)l[0]]) != 1)))) throw FastError("config", "two faces of the result touch in a place that cannot be told"); } } lap("assemble"); if (opt.check && !R.f.empty()) { std::string why; CheckOptions o; o.faces = &look; o.domains = &had; if (!fastCheck(R, &why, o)) { gapTouch = looseTouch(R, why, tol); if (why.find("touch at a point") != std::string::npos) throw FastError("config", why); throw FastError("check", why); } lap("check"); }
    // the wrong side of a face kept, and all that hangs together with it is inside out: as sound by itself as the right one, but for its volume (2026-12-29)
    if (opt.check && !open && !R.f.empty()) { std::vector<char> which; if (looksInsideOut(R, keep, which) && insideOut(R, &which) && !insideOut(*S[0]) && !insideOut(*S[1])) throw FastError("check", "the result is inside out"); } lap("side");
    // the one through the other, where no edge of the one is an edge of the other: what the regions were told to be may be wrong all the same
    if (opt.check && !R.f.empty()) { std::vector<int> r; std::vector<Box> b; for (int i = 0; i < n; ++i) if (keep[(size_t)i]) { r.push_back(i); b.push_back(fbx[reg[(size_t)i].side][(size_t)reg[(size_t)i].face]); } if (runsThrough(R, cameFrom, b, [&](int f) -> const Domain& { return dom(reg[(size_t)r[(size_t)f]]); }, tol)) throw FastError("check", "a face of the one runs through a face of the other"); lap("through"); }
    return R; }

  // the cheap question first: a line through each shell from far away has to meet a face from the outside first. Yes: one of them does not (a void does not: then it has to lie in a shell that is right), or no line tells.
  // Before any line: a shell nothing was cut of lies the way round it came (but for what a difference turns), and where all of a shell lies behind one flat face of it that is told right
  bool looksInsideOut(const Solid& R, const std::vector<char>& keep, std::vector<char>& which) { std::vector<int> r, at; for (int i = 0; i < (int)reg.size(); ++i) if (keep[(size_t)i]) r.push_back(i); const int n = fcheck::shellsOf(R, at); which.assign((size_t)n, 0); if (r.size() != R.f.size()) { which.assign((size_t)n, 1); return true; } bool any = false;
    std::vector<std::vector<int>> of((size_t)n); for (size_t f = 0; f < r.size(); ++f) of[(size_t)at[f]].push_back(r[f]); static const P3 W[6] = {{0.5377, 0.6318, 0.5583}, {-0.7131, 0.2713, 0.6464}, {0.2117, -0.8893, 0.4053}, {0.3301, 0.1709, -0.9284}, {-0.4513, -0.5519, -0.7013}, {0.9107, -0.3307, 0.2473}};
    for (size_t s_ = 0; s_ < of.size(); ++s_) { const auto& F = of[s_]; const auto odd = [&](bool b) { which[s_] = b ? 2 : 1; any = true; }; bool asked_ = false; for (int i : F) asked_ = asked_ || !reg[(size_t)i].original || (op == Op::Difference && reg[(size_t)i].side == 1); if (!asked_) continue;
      { std::vector<std::pair<double, int>> flat; for (int i : F) if (S[reg[(size_t)i].side]->f[(size_t)reg[(size_t)i].face].s.kind == Surf::Plane) flat.push_back({-fbx[reg[(size_t)i].side][(size_t)reg[(size_t)i].face].size(), i}); const size_t m = std::min<size_t>(flat.size(), 8); std::partial_sort(flat.begin(), flat.begin() + (std::ptrdiff_t)m, flat.end()); bool behind = false;
        for (size_t k = 0; k < m && !behind; ++k) { const Region& G = reg[(size_t)flat[k].second]; const Face& T = S[G.side]->f[(size_t)G.face]; const P3 z = T.s.f.z * ((T.flip != (op == Op::Difference && G.side == 1)) ? -1.0 : 1.0); behind = true; for (int i : F) { const Box& b = fbx[reg[(size_t)i].side][(size_t)reg[(size_t)i].face]; const P3 c = (b.lo + b.hi) * 0.5 - T.s.f.o, e = (b.hi - b.lo) * 0.5; if (dot(c, z) + std::fabs(z.x) * e.x + std::fabs(z.y) * e.y + std::fabs(z.z) * e.z > 20 * tol) { behind = false; break; } } }
        if (behind) continue; }
      Box all; for (int i : F) { const Box& b = fbx[reg[(size_t)i].side][(size_t)reg[(size_t)i].face]; all.add(b.lo); all.add(b.hi); } const double L = all.size() * 1.5 + 10 * tol; bool told = false, back = false;  // back: a line met it from the inside first
      // along the line o + t d: the first face met, from the outside (1) or not (-1), 0: not told
      auto ask = [&](const P3& o, const P3& d) { double first = 1e300, side = 0; Curve c; c.kind = Curve::Line; c.f.o = o; c.f.x = d; std::vector<std::pair<double, int>> way; for (int i : F) { double t0 = 0, t1 = 2 * L; if (clipLine(o, d, fbx[reg[(size_t)i].side][(size_t)reg[(size_t)i].face], t0, t1)) way.push_back({t0, i}); } std::sort(way.begin(), way.end());
        for (const auto& y : way) { if (y.first > first + 2 * tol) break; Region& G = reg[(size_t)y.second]; const CurveHits H = curveSurf(c, 0, 2 * L, face(G.side, G.face).P, tol); if (H.on) return 0;
          for (const CurveHit& h : H.h) { if (h.t > first + 2 * tol) continue; const int in = dom(G).where(h.p, 1.5 * tol); if (in < 0) continue; if (in == 0 || h.touch || std::fabs(h.t - first) <= 2 * tol) return 0; first = h.t; side = dot(outward(G.side, G.face, h.p), d) * (op == Op::Difference && G.side == 1 ? -1 : 1); } }
        return first > 1e299 || std::fabs(side) < 1e-3 ? 0 : side < 0 ? 1 : -1; };
      { int big = F[0]; double most = -1; for (int i : F) { const double z = fbx[reg[(size_t)i].side][(size_t)reg[(size_t)i].face].size() * (freeForm(reg[(size_t)i].side, reg[(size_t)i].face) ? 0.2 : 1) * (reg[(size_t)i].D ? 1 : 1e-3); if (z > most) most = z, big = i; }
        UV q; P3 p; if (insideOf(reg[(size_t)big], q, p)) { std::array<std::pair<int, P3>, 12> way; for (int k = 0; k < 12; ++k) { const P3 d = unit(W[k / 2]) * (k % 2 ? -1.0 : 1.0); int c = 0; for (int i : F) { double t0 = 0, t1 = 2 * L; if (clipLine(p - d * L, d, fbx[reg[(size_t)i].side][(size_t)reg[(size_t)i].face], t0, t1) && t0 < L - 2 * tol) ++c; } way[(size_t)k] = {c, d}; }
          std::stable_sort(way.begin(), way.end(), [](const std::pair<int, P3>& a, const std::pair<int, P3>& b) { return a.first < b.first; }); for (const auto& y : way) { const int k = ask(p - y.second * L, y.second); if (k) { told = k > 0; back = k < 0; break; } } } }
      if (!told) odd(back); }
    if (!any) return false;
    // a void that lies in a shell told right is right (what a union of two shut in): how often a line to a place on it goes through that shell
    std::vector<char> left = which; any = false; for (size_t k = 0; k < of.size(); ++k) { UV q; P3 p; bool in = false; if (!which[k]) continue; if (which[k] == 2 && insideOf(reg[(size_t)of[k][0]], q, p)) for (size_t m = 0; m < of.size() && !in; ++m) { if (which[m]) continue; Box all; for (int i : of[m]) { const Box& b = fbx[reg[(size_t)i].side][(size_t)reg[(size_t)i].face]; all.add(b.lo); all.add(b.hi); } { Box y; y.add(p); if (!y.meets(all)) continue; } const double L = all.size() * 1.5 + 10 * tol;
        for (const P3& w : W) { const P3 d = unit(w); Curve c; c.kind = Curve::Line; c.f.o = p; c.f.x = d; int n_ = 0; bool bad = false; for (int i : of[m]) { Region& G = reg[(size_t)i]; double t0 = 0, t1 = L; if (!clipLine(p, d, fbx[G.side][(size_t)G.face], t0, t1)) continue; const CurveHits H = curveSurf(c, 0, L, face(G.side, G.face).P, tol); bad = H.on; for (const CurveHit& h : H.h) { if (bad) break; const int at_ = dom(G).where(h.p, 1.5 * tol); if (at_ < 0) continue; if (at_ == 0 || h.touch || h.t < 2 * tol) bad = true; else ++n_; } if (bad) break; } if (!bad) { in = n_ & 1; break; } } }
      if (in) left[k] = 0; else any = true; }
    which = left; return any; }
  // does a shell of the result that lies in no other hold less than nothing (by more than a skin of the tolerance over its box)? Of sheets and of what cannot be measured: no
  // which: only these shells are asked (the others are told right already), and only they are measured
  bool insideOut(const Solid& R, const std::vector<char>* which = nullptr) const { const Box b = fvol::edgeBox(R); const double size = b.size(); if (!(size > 0)) return false; const P3 c = (b.lo + b.hi) * 0.5; std::vector<int> at; const int n = fcheck::shellsOf(R, at); std::vector<std::vector<int>> F((size_t)n); for (size_t f = 0; f < R.f.size(); ++f) F[(size_t)at[f]].push_back((int)f);
    std::vector<double> V((size_t)n, 0); std::vector<char> had((size_t)n, 0); auto measure = [&](int k) { if (had[(size_t)k]) return true; for (int f : F[(size_t)k]) { const fvol::FaceMeasure m = fvol::measureFace(R, R.f[(size_t)f], c, size); if (!m.ok) return false; V[(size_t)k] += m.vol3 / 3; } had[(size_t)k] = 1; return true; };
    auto skin = [&](int k) { Box q; for (int f : F[(size_t)k]) for (const Ring& r : R.f[(size_t)f].rings) for (const Half& h : r.h) { const Box w = edgeBox(R.e[(size_t)h.e]); q.add(w.lo); q.add(w.hi); } const P3 e = q.hi - q.lo; return 2 * tol * (e.x * e.y + e.y * e.z + e.z * e.x); };
    std::vector<int> odd; for (int k = 0; k < n; ++k) { if (which && !(*which)[(size_t)k]) continue; if (!measure(k)) return false; if (V[(size_t)k] < 0 && V[(size_t)k] < -skin(k)) odd.push_back(k); } if (odd.empty()) return false; if (n < 2) return true;
    // (a void lies in a shell that is none: asked with lines, at places on its edges. Not with the boxes: that of a free-form face is wider than the face. Where no line tells, nothing is said)
    fcheck::Rays rays(R, tol);
    for (int k : odd) { int out = 0; bool in = false; for (int f : F[(size_t)k]) for (const Ring& r : R.f[(size_t)f].rings) for (const Half& h : r.h) { if (in || out >= 3) break; const Edge& e = R.e[(size_t)h.e]; const P3 p = e.c.eval(0.5 * (e.t0 + e.t1)); bool all0 = true; for (int m = 0; m < n && !in; ++m) { if (m == k) continue; const int w = rays.in(F[(size_t)m], p, 0); if (w == 0) continue; if (!measure(m)) return false; if (V[(size_t)m] > 0) in = w == 1, all0 = false; } if (!in && all0) ++out; } if (!in && out > 0) return true; }
    return false; }

  // Two faces touch in a point that both have on their borders only (the tip of a cone on an edge of a box, half of it out of the wall). That is no touch of its own where the result hangs
  // together there. Told by all that is kept and has the point, of either solid and of whatever face: just two faces with one edge through it, or faces that all have one vertex there and go
  // round it in one turn (told of the result: at_, fansAt). One border more through the point, not of that vertex, or the point inside a face: it is a touch
  bool parted = false;  // refused for two faces that touch, and at one place of those they do not hang together: no use to look again (fastBoolean)
  bool joined(const Touch& t, const std::vector<char>& keep, std::vector<int>& at_) {
    if (t.line) return false;
    std::vector<Region*> l; std::vector<int> by; for (size_t r = 0; r < reg.size(); ++r) { Region& G = reg[r]; if (!keep[r]) continue; Box q = fbx[G.side][(size_t)G.face]; q.grow(3 * tol); Box y; y.add(t.p); if (!q.meets(y)) continue; const Surf& sf = S[G.side]->f[(size_t)G.face].s; const UV u = sf.nearest(t.p); if (dist(sf.eval(u.u, u.v), t.p) > 3 * tol) continue; const int w = dom(G).where(t.p, 3 * tol); if (w > 0) return false; if (w == 0) l.push_back(&G); }
    int v = -1; for (const Region* G : l) { for (const auto& q : G->loops) for (const Dart& d : q) if (gapTo(pc[(size_t)d.pc], t.p) <= 3 * tol) { put(by, d.pc); for (int e : {pc[(size_t)d.pc].v0, pc[(size_t)d.pc].v1}) if (dist(at(root(e)), t.p) <= 3 * tol) { if (v >= 0 && v != root(e)) return false; v = root(e); } } for (int e : G->poles) if (dist(at(root(e)), t.p) <= 3 * tol) { if (v >= 0 && v != root(e)) return false; v = root(e); } }
    if (v < 0) return l.size() == 2 && by.size() == 1;
    for (int q : by) if (root(pc[(size_t)q].v0) != v && root(pc[(size_t)q].v1) != v) return false;
    put(at_, v); return true; }
  // how many turns the faces make round a vertex: one where they all hang together there by their edges
  static int fansAt(const Solid& R, int v) {
    UF u; std::map<int, int> id; std::vector<std::array<int, 2>> j; int poles = 0; const auto num = [&](int x) { const auto it = id.find(x); if (it != id.end()) return it->second; const int k = (int)id.size(); id[x] = k; return k; };
    for (const Face& f : R.f) for (const Ring& r : f.rings) { if (r.pole == v) ++poles; const size_t n = r.h.size(); for (size_t i = 0; i < n; ++i) { const Half &a = r.h[i], &b = r.h[(i + 1) % n]; const Edge& E_ = R.e[(size_t)a.e]; if ((a.rev ? E_.v0 : E_.v1) != v) continue; j.push_back({num(2 * a.e + (a.rev ? 0 : 1)), num(2 * b.e + (b.rev ? 1 : 0))}); } }
    u.init(id.size()); for (const auto& x : j) u.join(x[0], x[1]); int n = 0; for (int i = 0; i < (int)id.size(); ++i) if (u.find(i) == i) ++n; return n + poles; }

  // ---- the places where the result touches itself (fb_contact.hpp)
  std::vector<int> faceOf(const std::vector<char>& keep) const { std::vector<int> r(reg.size(), -1); int k = 0; for (size_t i = 0; i < reg.size(); ++i) if (keep[i]) r[i] = k++; return r; }
  // the stretches of a line on which kept parts of both faces hold it
  void lineOn(const Curve& c, double t0, double t1, bool closed, double w, int sa, int fa, int sb, int fb_, const std::vector<char>& keep, const std::vector<int>& to, std::vector<fb::Contact>& out, bool rim = false) {  // rim: along edges of the two, not on their insides
    std::vector<int> ra, rb; std::vector<ftouch::Border> l; for (size_t r = 0; r < reg.size(); ++r) { if (!keep[r]) continue; const bool a = reg[r].side == sa && reg[r].face == fa, b = reg[r].side == sb && reg[r].face == fb_; if (!a && !b) continue; if (a) ra.push_back((int)r); if (b) rb.push_back((int)r); for (const auto& q : reg[r].loops) for (const Dart& d : q) { const Piece& p = pc[(size_t)d.pc]; l.push_back({p.c, p.t0, p.t1}); } }
    if (ra.empty() || rb.empty()) return; std::vector<double> marks; ftouch::marksOf(c, t0, t1, l, tol, marks);
    const int least = rim ? 0 : 1; const auto key = [&](const P3& p, double band) { if (rim) band = std::max(band, 2 * std::max(tol, w)); for (size_t i = 0; i < ra.size(); ++i) if (dom(reg[(size_t)ra[i]]).where(p, band) >= least) for (size_t j = 0; j < rb.size(); ++j) if (dom(reg[(size_t)rb[j]]).where(p, band) >= least) return (int)(i * rb.size() + j); return -1; };
    for (const auto& s : ftouch::stretches(c, t0, t1, closed, marks, key, tol)) { fb::Contact k; k.fa = to[(size_t)ra[(size_t)s.key / rb.size()]]; k.fb = to[(size_t)rb[(size_t)s.key % rb.size()]]; k.tol = std::max(tol, w); k.p = c.eval(0.5 * (s.t0 + s.t1)); if (ftouch::length(c, s.t0, s.t1) > 10 * tol) { k.line = true; k.c = c; k.t0 = s.t0; k.t1 = s.t1; } out.push_back(std::move(k)); } }
  // the kept part of a face that has a point (its border counts)
  int partAt(int s, int f, const P3& p, double band, const std::vector<char>& keep) { int r = -1; for (size_t i = 0; i < reg.size(); ++i) if (keep[i] && reg[i].side == s && reg[i].face == f) { const int w = dom(reg[i]).where(p, band); if (w > 0) return (int)i; if (w == 0 && r < 0) r = (int)i; } return r; }
  // the faces of an input round the corner of a face at p, those that go on in one another over edges there
  std::vector<int> cornerFaces(int s, int f, const P3& p, double band) const { std::vector<int> l{f}; for (size_t i = 0; i < l.size(); ++i) for (const Ring& r : S[s]->f[(size_t)l[i]].rings) for (const Half& h : r.h) { const Edge& e = E(s, h.e); double d; closestOnCurve(e.c, e.t0, e.t1, p, &d); if (d > band) continue; for (int g : ef[s][(size_t)h.e]) if (g >= 0 && !has(l, g)) l.push_back(g); } return l; }
  std::vector<const Touch*> rims;  // touches on the borders of both, where the edges and corners have to tell
  void places(Solid& R, const std::vector<char>& keep) { rims.clear();
    const std::vector<int> to = faceOf(keep); std::vector<fb::Contact>& out = R.contacts; const auto lost = [] { throw FastError("config", "two faces of the result touch in a place that cannot be told"); };
    if (opt.contacts) {
      std::vector<std::vector<fb::Contact>> of; for (const Reach& r : reach) { of.emplace_back(); lineOn(r.c, r.t0, r.t1, r.closed, 0, 0, r.fa, 1, r.fb, keep, to, of.back()); }
      for (const Touch& t : touches) { const int ra = partAt(0, t.fa, t.p, tol, keep), rb = partAt(1, t.fb, t.p, tol, keep); if (ra < 0 || rb < 0) continue; Box w = common(t.fa, t.fb); const Box &x = fbx[0][(size_t)t.fa], &y = fbx[1][(size_t)t.fb]; const double L = 0.05 * std::min(x.size(), y.size());
        const double near = t.line ? 10 * tol : std::max(100 * tol, 1e-3 * L); bool had = false; for (size_t i = 0; i < reach.size() && !had; ++i) if (reach[i].fa == t.fa && reach[i].fb == t.fb) for (const auto& c : of[i]) if (ftouch::away(c, t.p) <= near) had = true; if (had) continue; if (t.line) lost();
        // (on the borders of both: where the two hang together there it is no touch, and where they do not the corners tell it)
        const int wa = dom(reg[(size_t)ra]).where(t.p, 1.5 * tol), wb = dom(reg[(size_t)rb]).where(t.p, 1.5 * tol); if (wa == 0 && wb == 0) { rims.push_back(&t); continue; }
        fb::Contact c; bool closed; w.grow(L);
        if (atApex(S[0]->f[(size_t)t.fa].s, t.p) || atApex(S[1]->f[(size_t)t.fb].s, t.p)) { c.p = t.p; c.tol = tol; c.fa = to[(size_t)ra]; c.fb = to[(size_t)rb]; reach.push_back({t.fa, t.fb, Curve(), 0, 0, false}); of.push_back({c}); continue; }  // (the tip of a cone)
        if (!ftouch::placeOf(S[0]->f[(size_t)t.fa].s, S[1]->f[(size_t)t.fb].s, t.p, tol, L, w, c, closed)) { if (wa == 0 || wb == 0) continue; lost(); }
        if (!c.line) { const int a = partAt(0, t.fa, c.p, 1.5 * tol, keep), b = partAt(1, t.fb, c.p, 1.5 * tol, keep); if (a < 0 || b < 0) lost(); c.fa = to[(size_t)a]; c.fb = to[(size_t)b]; reach.push_back({t.fa, t.fb, Curve(), 0, 0, false}); of.push_back({c}); continue; }
        reach.push_back({t.fa, t.fb, c.c, c.t0, c.t1, closed}); of.emplace_back(); lineOn(c.c, c.t0, c.t1, closed, c.tol, 0, t.fa, 1, t.fb, keep, to, of.back()); bool on = false; for (const auto& k : of.back()) if (ftouch::away(k, t.p) <= near) on = true; if (!on && wa > 0 && wb > 0) lost(); }
      for (auto& l : of) for (auto& c : l) out.push_back(std::move(c)); }
    // those that came with the two
    for (int s = 0; s < 2; ++s) { std::unique_ptr<ftouch::Faces> F; for (const fb::Contact& c : S[s]->contacts) { const double band = 2 * std::max(tol, c.tol); if (!F) F.reset(new ftouch::Faces(*S[s])); if (c.fa == c.fb || !F->holds(c.fa, c, band) || !F->holds(c.fb, c, band)) throw FastError("input", "a place where a solid is said to touch itself is not there");
        const size_t had = out.size(); if (c.line) lineOn(c.c, c.t0, c.t1, c.c.kind == Curve::Circle && c.t1 - c.t0 > TWO_PI * (1 - 1e-9), c.tol, s, c.fa, s, c.fb, keep, to, out, F->on(c.fa, ftouch::at(c, 0.5), band) == 0 || F->on(c.fb, ftouch::at(c, 0.5), band) == 0);
        else { int r[2] = {-1, -1}; for (int z = 0; z < 2; ++z) for (int f : cornerFaces(s, z ? c.fb : c.fa, c.p, band)) if (r[z] < 0) r[z] = partAt(s, f, c.p, band, keep); if (r[0] >= 0 && r[1] >= 0) { fb::Contact k = c; k.fa = to[(size_t)r[0]]; k.fb = to[(size_t)r[1]]; k.tol = std::max(tol, c.tol); out.push_back(k); } }
        if (out.size() > had && !opt.contacts) throw FastError("config", "a place where one of the two touches itself is still in the result: such a result has to be asked for"); } } }
  // a corner of the one on the inside of a face of the other. An edge that runs on along the face from there: not a point
  void corner(int v, int rv, int s, int f, const std::vector<int>& cnt, Solid& R, const std::vector<char>& keep) {
    for (size_t i = 0; i < pc.size(); ++i) if (cnt[i] && (root(pc[i].v0) == v || root(pc[i].v1) == v)) { int on = 0; for (double k : {0.02, 0.1, 0.5}) { const P3 p = mid(pc[i], root(pc[i].v0) == v ? k : 1 - k); on += offFace(s, f, p) <= std::max(2 * tol, pc[i].tol) && face(s, f).D.where(p, tol) >= 0; } if (on == 3) throw FastError("config", "an edge of the one lies on a face of the other in the result"); }
    fb::Contact c; c.p = at(v); c.tol = std::max(tol, V[(size_t)v].tol); const int r = partAt(s, f, c.p, tol, keep); if (r < 0) return; c.fb = faceOf(keep)[(size_t)r]; for (size_t g = 0; g < R.f.size() && c.fa < 0; ++g) if ((int)g != c.fb) for (const Ring& q : R.f[g].rings) { if (q.pole == rv) c.fa = (int)g; for (const Half& h : q.h) if (R.e[(size_t)h.e].v0 == rv || R.e[(size_t)h.e].v1 == rv) c.fa = (int)g; }
    if (c.fa < 0) throw FastError("config", "a corner of the one touches a face of the other in the result"); R.contacts.push_back(c); }
  // a point on a line that is told already, and one told twice
  void tidyPlaces(const Solid& R, std::vector<fb::Contact>& l) const {
    // (beside a line by as little as the two faces cannot tell apart there: a corner found within the tolerance)
    const auto beside_ = [&](const fb::Contact& k, const P3& p) { if (!k.line) return false; const P3 q = k.c.eval(closestOnCurve(k.c, k.t0, k.t1, p)); if (dist(p, q) > 1e-2 * ftouch::length(k.c, k.t0, k.t1)) return false; for (double z : {0.0, 0.5}) for (int f : {k.fa, k.fb}) if (ftouch::offSurf(R.f[(size_t)f].s, p * (1 - z) + q * z) > 2 * std::max(tol, k.tol)) return false; return true; };
    // (two faces that hang together there over an edge: one place)
    const auto near_ = [&](int x, int y, const P3& p, double band) { if (x == y) return true; std::set<int> q; for (int z = 0; z < 2; ++z) for (const Ring& g : R.f[(size_t)(z ? y : x)].rings) for (const Half& h : g.h) { if (z ? !q.count(h.e) : false) continue; const Edge& e = R.e[(size_t)h.e]; double d; closestOnCurve(e.c, e.t0, e.t1, p, &d); if (d > band) continue; if (z) return true; q.insert(h.e); } return false; };
    const auto alike = [&](const fb::Contact& a, const fb::Contact& c) { const double band = 10 * std::max(tol, c.tol); return (near_(a.fa, c.fa, c.p, band) && near_(a.fb, c.fb, c.p, band)) || (near_(a.fa, c.fb, c.p, band) && near_(a.fb, c.fa, c.p, band)); };
    std::vector<fb::Contact> r; for (const auto& c : l) if (c.line) r.push_back(c); const size_t n = r.size(); for (const auto& c : l) { if (c.line) continue; bool had = false; for (size_t i = 0; i < r.size() && !had; ++i) had = (i < n && beside_(r[i], c.p)) || (ftouch::away(r[i], c.p) <= 10 * std::max(tol, c.tol) && (i < n || alike(r[i], c))); if (!had) r.push_back(c); } l = std::move(r); }
  Solid given(Solid R) const { if (!opt.contacts && !R.contacts.empty()) throw FastError("config", "a place where one of the two touches itself is still in the result: such a result has to be asked for"); return R; }

  // two lumps that touch in a vertex: each gets a vertex of its own (one lump that touches itself: refused by the check)
  static void splitFans(Solid& R, std::vector<fb::Contact>* tell = nullptr) {  // tell: every fan gets one, of one lump too, and the places are put there
    struct H { int e; bool rev; int face, prev; }; std::vector<H> h; std::vector<int> use[2] = {std::vector<int>(R.e.size(), -1), std::vector<int>(R.e.size(), -1)}; UF lump; lump.init(R.f.size());
    for (size_t f = 0; f < R.f.size(); ++f) for (const Ring& r : R.f[f].rings) { const int b = (int)h.size(), n = (int)r.h.size(); for (int i = 0; i < n; ++i) { const Half& x = r.h[(size_t)i]; use[x.rev][(size_t)x.e] = b + i; h.push_back({x.e, x.rev, (int)f, b + (i + n - 1) % n}); } }
    std::vector<int> deg(R.v.size(), 0), first(R.v.size(), -1); auto from = [&](const H& x) { return x.rev ? R.e[(size_t)x.e].v1 : R.e[(size_t)x.e].v0; }; for (size_t e = 0; e < R.e.size(); ++e) { if (use[0][e] < 0 || use[1][e] < 0) return; lump.join(h[(size_t)use[0][e]].face, h[(size_t)use[1][e]].face); } for (size_t i = 0; i < h.size(); ++i) { const int v = from(h[i]); ++deg[(size_t)v]; first[(size_t)v] = (int)i; }
    const size_t nv = R.v.size(); std::vector<int> mark(h.size(), -1); for (size_t v = 0; v < nv; ++v) { if (!deg[v]) continue; auto fan = [&](int s0) { std::vector<int> l; int i = s0; do { l.push_back(i); mark[(size_t)i] = (int)v; const H& p = h[(size_t)h[(size_t)i].prev]; i = use[!p.rev][(size_t)p.e]; } while (i != s0 && l.size() <= h.size()); return l; }; const std::vector<int> a = fan(first[v]); if ((int)a.size() == deg[v]) continue;
      std::vector<std::vector<int>> all{a}; for (size_t i = 0; i < h.size(); ++i) if (from(h[i]) == (int)v && mark[i] != (int)v) all.push_back(fan((int)i)); std::set<int> lumps; for (const auto& l : all) lumps.insert(lump.find(h[(size_t)l[0]].face)); if (lumps.size() != all.size() && !tell) continue;
      if (tell) { std::vector<std::vector<int>> fs; for (const auto& l : all) { fs.emplace_back(); for (int i : l) put(fs.back(), h[(size_t)i].face); } for (size_t k = 1; k < all.size(); ++k) { fb::Contact c; c.p = R.v[v].p; c.tol = std::max(R.tol, R.v[v].tol); for (int a_ : fs[0]) for (int b_ : fs[k]) if (a_ != b_ && c.fa < 0 && !has(fs[k], a_) && !has(fs[0], b_)) { c.fa = a_; c.fb = b_; } if (c.fa < 0) for (int a_ : fs[0]) for (int b_ : fs[k]) if (a_ != b_ && c.fa < 0) { c.fa = a_; c.fb = b_; } if (c.fa < 0) throw FastError("config", "a face of the result touches itself in a corner"); tell->push_back(c); } }
      for (size_t k = 1; k < all.size(); ++k) { const int w = (int)R.v.size(); R.v.push_back(R.v[v]); for (int i : all[k]) { Edge& E_ = R.e[(size_t)h[(size_t)i].e]; (h[(size_t)i].rev ? E_.v1 : E_.v0) = w; } } }
    // a face whose ring is one vertex (the tip of a cone) where other faces meet as well, or two such
    if (tell) { std::vector<int> has1(R.v.size(), -1); for (size_t f = 0; f < R.f.size(); ++f) for (const Ring& r : R.f[f].rings) for (const Half& x : r.h) for (int v : {R.e[(size_t)x.e].v0, R.e[(size_t)x.e].v1}) if (has1[(size_t)v] < 0) has1[(size_t)v] = (int)f;
      for (size_t f = 0; f < R.f.size(); ++f) for (Ring& r : R.f[f].rings) if (r.h.empty() && r.pole >= 0) { int& w = has1[(size_t)r.pole]; if (w < 0) { w = (int)f; continue; } if (w == (int)f) throw FastError("config", "a face of the result touches itself in a corner"); fb::Contact c; c.p = R.v[(size_t)r.pole].p; c.tol = std::max(R.tol, R.v[(size_t)r.pole].tol); c.fa = w; c.fb = (int)f; tell->push_back(c); R.v.push_back(R.v[(size_t)r.pole]); r.pole = (int)R.v.size() - 1; } } }

  Solid both(const Solid& A, const Solid& B) const { Solid R = A; const int nv = (int)A.v.size(), ne = (int)A.e.size(); R.tol = tol; R.v.insert(R.v.end(), B.v.begin(), B.v.end()); for (Edge e : B.e) { e.v0 += nv; e.v1 += nv; R.e.push_back(std::move(e)); } for (Face f : B.f) { for (Ring& r : f.rings) { if (r.pole >= 0) r.pole += nv; for (Half& h : r.h) h.e += ne; } R.f.push_back(std::move(f)); } ftouch::add(R.contacts, B.contacts, (int)A.f.size()); return R; }

  // the two as they are (`beside`), after a run() that found nothing in common but no one solid either: the places where the one touches the other, by what the sections made one of the two. The
  // edges they have both, or that lie on a face of the other: lines. Vertices of both: points. The rest as above. false: not every place is told
  bool meeting(Solid& R) {
    if (!cut_) return false; bool all = true; const int nA = (int)S[0]->f.size(); auto num = [&](int s, int f) { return s ? nA + f : f; }; 
    std::vector<char> gp(pc.size(), 0), gv(V.size(), 0); for (size_t r = 0; r < reg.size(); ++r) if (state[r] != 1) { all = false; for (const auto& q : reg[r].loops) for (const Dart& d : q) { gp[(size_t)d.pc] = 1; for (int v : {pc[(size_t)d.pc].v0, pc[(size_t)d.pc].v1}) gv[(size_t)root(v)] = 1; } }  // (faces on one another: neither a line nor a point, and their borders are none either)
    std::vector<fb::Contact> l; { Solid X; const std::vector<char> keep(reg.size(), 1); try { places(X, keep); } catch (const FastError&) { all = false; X.contacts.clear(); } for (fb::Contact& c : X.contacts) { const Region &a = reg[(size_t)c.fa], &b = reg[(size_t)c.fb]; if (a.side == b.side) continue; c.fa = num(a.side, a.face); c.fb = num(b.side, b.face); l.push_back(std::move(c)); } }
    std::vector<std::vector<int>> at_[2], of[2]; for (int s = 0; s < 2; ++s) { at_[s].resize(V.size()); of[s].resize(pc.size()); for (size_t v = 0; v < V.size(); ++v) if (root((int)v) == (int)v) for (int f : V[v].on[s]) put(at_[s][v], f); }
    for (const Region& r : reg) { for (const auto& q : r.loops) for (const Dart& d : q) { put(of[r.side][(size_t)d.pc], r.face); for (int v : {pc[(size_t)d.pc].v0, pc[(size_t)d.pc].v1}) put(at_[r.side][(size_t)root(v)], r.face); } for (int v : r.poles) put(at_[r.side][(size_t)root(v)], r.face); }
    for (int s = 0; s < 2; ++s) { for (size_t f = 0; f < S[s]->f.size(); ++f) for (int i : extra[s][f]) put(of[s][(size_t)i], (int)f); for (size_t i = 0; i < pc.size(); ++i) if (!of[1 - s][i].empty()) for (int k : conOf[i]) if (con[(size_t)k].side == s) put(of[s][i], con[(size_t)k].face); }  // (on the inside of a face, where it parts nothing)
    std::vector<int> o; for (size_t i = 0; i < pc.size(); ++i) if (!gp[i] && !of[0][i].empty() && !of[1][i].empty()) o.push_back((int)i); std::sort(o.begin(), o.end(), [&](int x, int y) { const Piece &a = pc[(size_t)x], &b = pc[(size_t)y]; return a.c != b.c ? std::less<const Curve*>()(a.c, b.c) : a.t0 != b.t0 ? a.t0 < b.t0 : x < y; });
    // the two faces: those that look at each other most
    const auto facing = [&](fb::Contact& c, const std::vector<int>& a, const std::vector<int>& b) { double best = 2; c.fa = num(0, a[0]); c.fb = num(1, b[0]); const P3 p = ftouch::at(c, 0.47); for (int x : a) for (int y : b) { if (atApex(S[0]->f[(size_t)x].s, p) || atApex(S[1]->f[(size_t)y].s, p)) continue; const double d = dot(ftouch::outward(S[0]->f[(size_t)x], p), ftouch::outward(S[1]->f[(size_t)y], p)); if (d < best - 1e-9) { best = d; c.fa = num(0, x); c.fb = num(1, y); } } };
    std::vector<fb::Contact> e; std::vector<std::vector<int>> fs; std::vector<const Curve*> ec; const auto common_ = [](const std::vector<int>& a, const std::vector<int>& b) { std::vector<int> r; for (int x : a) if (has(b, x)) r.push_back(x); return r; }; for (int i : o) { const Piece& p = pc[(size_t)i]; const double t0 = std::min(p.t0, p.t1), t1 = std::max(p.t0, p.t1);
      if (!e.empty() && ec.back() == p.c && std::fabs(t0 - e.back().t1) <= 1e-9 * (1 + std::fabs(t0))) { const std::vector<int> a = common_(fs[fs.size() - 2], of[0][(size_t)i]), b = common_(fs.back(), of[1][(size_t)i]); if (!a.empty() && !b.empty()) { fs[fs.size() - 2] = a; fs.back() = b; e.back().t1 = t1; e.back().tol = std::max(e.back().tol, p.tol); continue; } }
      fb::Contact c; c.line = true; c.c = *p.c; c.t0 = t0; c.t1 = t1; c.tol = std::max(tol, p.tol); e.push_back(std::move(c)); ec.push_back(p.c); fs.push_back(of[0][(size_t)i]); fs.push_back(of[1][(size_t)i]); }
    for (size_t k = 0; k < e.size(); ++k) { e[k].p = e[k].c.eval(0.5 * (e[k].t0 + e[k].t1)); facing(e[k], fs[2 * k], fs[2 * k + 1]); l.push_back(std::move(e[k])); }
    for (size_t v = 0; v < V.size(); ++v) if (root((int)v) == (int)v && !gv[v] && !at_[0][v].empty() && !at_[1][v].empty()) { fb::Contact c; c.p = V[v].p; c.tol = std::max(tol, V[v].tol); facing(c, at_[0][v], at_[1][v]); bool on = false; for (const auto& k : l) if (ftouch::away(k, c.p) <= 10 * std::max(tol, c.tol)) on = true; if (!on) l.push_back(std::move(c)); }
    tidyPlaces(R, l); ftouch::Faces F(R); for (fb::Contact& c : l) { const double band = 2 * std::max(tol, c.tol); if (F.holds(c.fa, c, band) && F.holds(c.fb, c, band)) R.contacts.push_back(std::move(c)); else all = false; } return all && !l.empty(); }

  // another operation on the same two solids, after run(): the sections and what is inside are the same
  bool cut_ = false;
  Solid again(Op o) { op = o; if (cut_) return assemble(); return given(apart()); }
  Solid apart() const { const Solid &A = *S[0], &B = *S[1]; Solid none; none.unit = A.unit; none.unitInMetres = A.unitInMetres; if (op == Op::Intersection) return none; if (op == Op::Difference || B.f.empty()) return A; return A.f.empty() ? B : both(A, B); }

  Solid run(const Solid& A, const Solid& B) {
    S[0] = &A; S[1] = &B; const char* e = std::getenv("FB_TIME"); timing = e && *e && *e != '0'; tick = std::chrono::steady_clock::now(); cut_ = false;
    tol = opt.tol > 0 ? opt.tol : std::max(A.tol, B.tol); if (A.f.empty() || B.f.empty()) return given(apart());
    boxes(); if (!(tol > 0)) { double z = 0; for (int s = 0; s < 2; ++s) { Box b; for (const Box& x : eb[s]) { b.add(x.lo); b.add(x.hi); } for (const Face& f : S[s]->f) if (f.rings.empty()) { const Box w = surfBox(f.s); b.add(w.lo); b.add(w.hi); } z = std::max(z, b.size()); } tol = 1e-6 * z; }
    const bool meet = pairUp(); lap("boxes"); if (!meet) return given(apart());
    vertices(); if (lean) { bool any = false; for (int s = 0; s < 2; ++s) for (int e : candE[s]) if (te[s][(size_t)e] > 2 * tol) any = true; if (!any) throw FastError("near", "no loose edges"); } lap("vertices"); edgesFaces(); turning(); lap("edge-edge"); edgePieces(); lap("pieces"); sections(); pierced(); lap("sections");
    splitFaces(); lap("split"); classify(); lap("classify"); cut_ = true; return assemble(); } };

}  // namespace fbool

// is a point inside a solid (many points: the faces are looked at once). The solid must outlive it.
struct FastInside { fbool::Job j;
  explicit FastInside(const Solid& S) { j.op = Op::Union; j.S[0] = j.S[1] = &S; j.tol = S.tol; j.boxes(); if (!(j.tol > 0)) { Box b; for (const Box& x : j.eb[0]) { b.add(x.lo); b.add(x.hi); } j.tol = 1e-6 * b.size(); } j.ctx[0].resize(S.f.size()); for (size_t f = 0; f < S.f.size(); ++f) { j.fbx[0][f] = faceBox(S, (int)f, &j.eb[0]); j.fbx[0][f].grow(1.5 * j.tol); } }
  bool operator()(const P3& p) { return !j.S[0]->f.empty() && j.inSolid(0, p); } };

// Things that lie apart by about the tolerance can be told to be one in one place and two in the next, and the parts then do not
// fit: refused. The band of such distances goes with the tolerance, so a refusal is tried again with a finer and a coarser one.
// What is had so is asked once more whether it goes through itself (fb_cross.hpp) at the tolerance it is given with: with the finer one, an edge that passes
// a face within the tolerance is told to be apart from it, and the answer would touch itself there without being joined. Only a face of the one with a face of the other: two of one solid are parts
// of what lay there before (and of some the question has no answer: nist_ctc_02, two rounds that go on in one another). Two that lie over one another all along are asked at the
// tolerance they were solved with: a skin or a slit thinner than the tolerance is what was asked for (tests_fast_doubled). What is solved at the first go is not asked.
// also: a second operation on the same two, for a check of volumes. It is given where the first was solved at the first go (it would
// have been cut just so); else, or where it is refused, `ok` stays false and the caller asks for it by itself. Its faces are not merged.
// two solids that lie apart, as one
inline Solid beside(Solid R, const Solid& B) {
  ftouch::add(R.contacts, B.contacts, (int)R.f.size()); const int nv = (int)R.v.size(), ne = (int)R.e.size(); R.tol = std::max(R.tol, B.tol); R.v.insert(R.v.end(), B.v.begin(), B.v.end());
  for (Edge e : B.e) { e.v0 += nv; e.v1 += nv; R.e.push_back(std::move(e)); }
  for (Face f : B.f) { for (Ring& r : f.rings) { if (r.pole >= 0) r.pole += nv; for (Half& h : r.h) h.e += ne; } R.f.push_back(std::move(f)); }
  return R; }

// The curve of two surfaces along g, as curveOfSurfaces (fb_fit.hpp), where it may end in a place in which the two are smooth to one another (a blend that runs out): the way it goes there is
// told from the places just before
inline bool curveToTouch(const Surf& a, const Surf& b, const Curve& g, double t0, double t1, const P3& from, const P3& to, double move, double eps, Curve& out, double& s0, double& s1) {
  const double dt = t1 - t0; auto raw = [&](double t, P3& p, P3& d) { P3 gd; g.eval(t, &gd); const P3 q = t <= t0 ? from : t >= t1 ? to : g.eval(t); UV ha = a.nearest(q), hb = b.nearest(q); p = Curve::onBoth(a, b, q, &ha, &hb); if (!(dist(p, q) <= move) || dist(a.eval(ha.u, ha.v), p) > eps || dist(b.eval(hb.u, hb.v), p) > eps) return false; const P3 n = cross(a.normal(ha.u, ha.v), b.normal(hb.u, hb.v)); if (!(norm(n) > 1e-5)) return false; d = unit(n); const double c = dot(d, unit(gd)); if (std::fabs(c) < 0.7) return false; if (c < 0) d = d * -1; return true; };
  auto at = [&](double t, P3& p, P3& d) { if (raw(t, p, d)) return true; if (t > t0 && t < t1) return false; const bool e = t >= t1; const double z = e ? t1 : t0, h = (e ? -0.002 : 0.002) * dt; P3 x, u, v, w; if (!raw(z + h, x, u) || !raw(z + 2 * h, x, v) || !raw(z + 3 * h, x, w)) return false; p = e ? to : from; d = unit((u - v) * 3 + w); return true; };
  P3 was, way; for (int i = 0; i <= 24; ++i) { P3 p, d; if (!at(i == 24 ? t1 : t0 + dt * i / 24, p, d) || (i && !(dot(p - was, way) > 0))) return false; was = p; way = d; }
  if (!fitCurve(at, {t0, t0 + 0.25 * dt, t0 + 0.5 * dt, t0 + 0.75 * dt, t1}, eps, out, nullptr, 400)) return false; s0 = out.k.lo(); s1 = out.k.hi(); return true; }

// Edges of a file that are farther off their faces than the tolerance (a spline through a few points) and say so: the curve in which the two faces meet instead, where that is clear. No farther than
// the edge says that it may be off; its vertices stay. Gives how many were put right
inline int edgesOntoFaces(Solid& S, double tol, const Box& where) {
  std::vector<int> l; for (size_t e = 0; e < S.e.size(); ++e) if (S.e[e].tol > 10 * tol && S.e[e].c.kind == Curve::BSpline && edgeBox(S.e[e]).meets(where)) l.push_back((int)e); if (l.empty()) return 0;
  const auto of = ftidy::facesOf(S); int n = 0; for (int i : l) { Edge& e = S.e[(size_t)i]; const auto& f = of[(size_t)i]; if (f[0] < 0 || f[1] < 0 || f[0] == f[1]) continue; const Surf &a = S.f[(size_t)f[0]].s, &b = S.f[(size_t)f[1]].s; const P3 p = S.v[(size_t)e.v0].p, q = S.v[(size_t)e.v1].p; Curve c; double t0 = 0, t1 = 0;
    try { if (!curveOfSurfaces(a, b, e.c, e.t0, e.t1, p, q, 2 * e.tol, 0.1 * tol, c, t0, t1) && !curveToTouch(a, b, e.c, e.t0, e.t1, p, q, 2 * e.tol, 0.1 * tol, c, t0, t1)) continue; } catch (const FastError&) { continue; }
    const double d0 = dist(p, c.eval(t0)), d1 = dist(q, c.eval(t1)); if (!(std::max(d0, d1) <= 5 * tol)) continue; e.c = std::move(c); e.t0 = t0; e.t1 = t1; e.tol = std::max({tol, d0, d1}); S.v[(size_t)e.v0].tol = std::max(S.v[(size_t)e.v0].tol, d0); S.v[(size_t)e.v1].tol = std::max(S.v[(size_t)e.v1].tol, d1); ++n; }
  return n; }

struct Also { Op op = Op::Intersection; Solid s; bool ok = false; };
inline Solid fastBoolean(const Solid& A, const Solid& B, Op op, const Options& opt = {}, Also* also = nullptr) {
  if (opt.contacts) opt.contacts->clear(); if (opt.untold) *opt.untold = false; double tol = 0; bool gap = false, parted = false; auto once = [&](double k, int lean = 0, bool again = false) { fbool::Job j; j.op = op; j.opt = opt; j.lean = lean; if (tol > 0) { j.opt.tol = tol * k; j.asked = tol; } try { Solid R = j.run(A, B); const auto came = j.came; if (also && !(tol > 0)) try { also->s = j.again(also->op); if (also->s.contacts.empty()) dropSpecks(also->s, 2 * j.tol); else { const Solid was = also->s; dropSpecks(also->s, 2 * j.tol); ftouch::follow(was, also->s, also->s.contacts, j.tol); } also->ok = true; } catch (const FastError&) {} const Solid was = R.contacts.empty() ? Solid() : R; std::vector<int> kept; { const size_t n = R.f.size(); dropSpecks(R, 2 * j.tol); if (again && !R.f.empty()) { std::vector<int> l = j.cutFaces; const bool whole = R.f.size() == n; if (!whole) { l.resize(R.f.size()); std::iota(l.begin(), l.end(), 0); } const double had = R.tol; R.tol = std::max(R.tol, tol); if (facesCross(R, l, nullptr, nullptr, whole && !l.empty() ? &j.cameFrom : nullptr, j.tol)) throw FastError("near", "parts of the result lie closer than the tolerance and are not joined"); R.tol = had; } } if (opt.merge > 0) { if (opt.parts) j.came = came, j.mergeInTurn(R, opt.merge < 2); else if (was.f.empty() || R.f.size() != was.f.size()) mergeFaces(R, j.tol, opt.merge < 2); else mergeFaces(R, j.tol, opt.merge < 2, nullptr, &kept); } if (!R.f.empty()) { R.tol = std::max(R.tol, tol); } if (!was.f.empty()) ftouch::follow(was, R, R.contacts, j.tol, kept); if (opt.contacts) *opt.contacts = R.contacts; return R; } catch (...) { if (!(tol > 0)) { tol = j.tol; gap = j.gapTouch; parted = j.parted; } throw; } };
  try { return once(1); } catch (const FastError& e) { if (opt.retry && tol > 0 && (e.kind == "near" || e.kind == "check" || e.kind == "config")) { const bool cfg = e.kind == "config"; for (double k : {0.23, 4.3}) { if (cfg && k > 1) break; try { return once(k, 0, true); } catch (const FastError&) {} } if (!cfg || gap) for (int l : {1, 2}) try { return once(1, l, true); } catch (const FastError&) {} }
    // what is smaller than an edge is loose cannot be told from that edge: once more with the loose edges put onto their faces
    if (opt.retry && tol > 0 && (e.kind == "near" || e.kind == "check" || e.kind == "config")) { Solid X = A, Y = B; auto all = [&](const Solid& S) { Box q; for (size_t f = 0; f < S.f.size(); ++f) { const Box z = faceBox(S, (int)f); q.add(z.lo); q.add(z.hi); } q.grow(10 * tol); return q; }; const Box a = all(A), b = all(B); if (edgesOntoFaces(X, tol, b) + edgesOntoFaces(Y, tol, a) > 0) try { Options o = opt; if (!opt.contacts) o.apart = nullptr; return fastBoolean(X, Y, op, o); } catch (const FastError&) {} }
    // a face or an edge of an operand that is thinner or shorter than the tolerance (a plane 3e-7 wide between two rounds, for 4e-6): a cut across it has two sides that are one, and what
    // lies between them is told to be in and out. Once more without them (nothing moves by more than the tolerance)
    if (opt.retry && tol > 0 && !opt.parts && A.contacts.empty() && B.contacts.empty() && (e.kind == "near" || e.kind == "check" || e.kind == "config")) { Solid X = A, Y = B; const bool x = dropSlivers(X, tol), y = dropSlivers(Y, tol); if (x || y) try { return fastBoolean(X, Y, op, opt, also); } catch (const FastError&) {} }
    if ((opt.apart || opt.contacts) && op == Op::Union && e.kind == "config" && (opt.contacts || (A.contacts.empty() && B.contacts.empty()))) { Options o = opt; o.apart = nullptr; o.contacts = nullptr; bool none = false; try { none = fastBoolean(A, B, Op::Intersection, o).f.empty(); } catch (const FastError&) {} if (none) { Solid R = beside(A, B); bool told = true; if (opt.contacts) { fbool::Job j; j.op = op; j.opt = opt; try { j.run(A, B); } catch (const FastError&) {} told = j.meeting(R); }
        if (told || opt.untold) { if (opt.apart) *opt.apart = true; if (opt.untold) *opt.untold = !told; if (opt.contacts) *opt.contacts = R.contacts; if (also) { also->ok = also->op == Op::Intersection; also->s = {}; } return R; } } }
    // asked for the places, and one cannot be told: what is given to one who does not ask is no less here, and it is said
    if (opt.contacts && opt.untold) { Options o = opt; o.contacts = nullptr; o.untold = nullptr; try { Solid R = fastBoolean(A, B, op, o, also); *opt.untold = true; return R; } catch (const FastError&) {} }
    // two faces touch on borders of both, and it may be that they only hang together there (Job::joined): once more with every place looked for. Not one told: a sound solid, and given
    if (!opt.contacts && !parted && opt.retry && e.kind == "config" && std::string(e.what()).find("touch without crossing") != std::string::npos) { std::vector<Contact> l; bool two = false; Options o = opt; o.contacts = &l; o.untold = nullptr; o.apart = &two; try { Solid R = fastBoolean(A, B, op, o); if (l.empty() && !two) return R; } catch (const FastError&) {} }
    throw; } }

}  // namespace fb
