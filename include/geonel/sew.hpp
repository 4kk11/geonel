// fast/fb_sew.hpp — sheets joined along free edges that lie together within a tolerance (Rhino: Join, JoinEdge).
//
//   joinSheets(sheets, options, &report) -> sheets and solids    everything that meets, each lot that hangs together by itself. A lot with no free edge left is
//                                                                 a solid that looks outwards; else it looks as the first of its sheets does
//   joinEdges(S, a, b, &report) -> S                              two free edges of one sheet joined however far apart they are (JoinEdge); two sides of one face
//                                                                 only where they all but meet ("folded")
//
// Free edges need not match: a corner of the one within an edge of the other divides that edge, so that long sides meet several short ones, and circles that begin
// at different places meet too. Nothing is moved: of two edges one is kept, and says in its tolerance how far the other face is from it.
// Three edges in one place: two of them are joined, the nearest ones, the rest stay free (report.crowded). A band with one side only keeps a free edge where it
// would join on to itself (report.twisted). What is closed and runs through itself is refused ("cross"); also "input", "check".
#pragma once
#include "fb_boolean.hpp"
#include "fb_cap.hpp"

namespace fb {

struct SewOptions { double tol = 0; bool cross = true, check = true; };                          // tol 0: 2e-6 of the size
struct SewReport { int joined = 0, left = 0, crowded = 0, twisted = 0, solids = 0; double gap = 0; };  // joined: pairs of edges. left: free edges that stay. gap: the largest distance that was closed

namespace fsew {

struct Sewer {
  Solid S; double tol = 0; SewReport rep; std::vector<int> g; std::vector<std::array<int, 3>> at;       // g: vertices that are one. at: of a free edge: its face, ring, place
  int root(int v) { return ftidy::rootOf(g, v); }
  std::vector<int> count() const { std::vector<int> n(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; return n; }

  // corners near one another, but never the two ends of one edge
  void corners(const std::vector<int>& rim) {
    g.resize(S.v.size()); std::iota(g.begin(), g.end(), 0); std::vector<int> v; for (int e : rim) { v.push_back(S.e[(size_t)e].v0); v.push_back(S.e[(size_t)e].v1); } std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); std::set<std::pair<int, int>> apart; std::vector<std::vector<int>> of(S.v.size()); for (int x : v) of[(size_t)x] = {x}; for (const Edge& e : S.e) if (e.v0 != e.v1) apart.insert({std::min(e.v0, e.v1), std::max(e.v0, e.v1)});
    std::vector<Box> b(v.size()); for (size_t i = 0; i < v.size(); ++i) { b[i].add(S.v[(size_t)v[i]].p); b[i].grow(0.5 * tol); } Bvh T; T.build(b); struct P { double d; int a, b; }; std::vector<P> l; for (size_t i = 0; i < v.size(); ++i) T.query(b[i], [&](int j) { if ((size_t)j <= i) return; const double d = dist(S.v[(size_t)v[i]].p, S.v[(size_t)v[(size_t)j]].p); if (d <= tol) l.push_back({d, v[i], v[(size_t)j]}); }); std::sort(l.begin(), l.end(), [](const P& x, const P& y) { return x.d != y.d ? x.d < y.d : x.a != y.a ? x.a < y.a : x.b < y.b; });
    for (const P& p : l) { const int a = root(p.a), c = root(p.b); if (a == c) continue; bool no = false; for (int x : of[(size_t)a]) for (int y : of[(size_t)c]) no = no || apart.count({std::min(x, y), std::max(x, y)}); if (no) continue; g[(size_t)std::max(a, c)] = std::min(a, c); auto &x = of[(size_t)std::min(a, c)], &y = of[(size_t)std::max(a, c)]; x.insert(x.end(), y.begin(), y.end()); y.clear(); } }

  // free edges divided where a corner of another lies on them
  void divide(const std::vector<int>& rim) {
    std::vector<Box> b(rim.size()); for (size_t i = 0; i < rim.size(); ++i) { b[i] = edgeBox(S.e[(size_t)rim[i]]); b[i].grow(tol); } Bvh T; T.build(b); std::vector<std::vector<std::pair<double, int>>> cut(S.e.size()); std::set<int> v; for (int e : rim) { v.insert(S.e[(size_t)e].v0); v.insert(S.e[(size_t)e].v1); }
    for (int x : v) { const P3 p = S.v[(size_t)x].p; Box q; q.add(p); T.query(q, [&](int j) { const int e = rim[(size_t)j]; const Edge& E = S.e[(size_t)e]; if (root(E.v0) == root(x) || root(E.v1) == root(x)) return; double d; const double t = closestOnCurve(E.c, E.t0, E.t1, p, &d); if (d > tol) return; const P3 y = E.c.eval(t); if (dist(y, E.c.eval(E.t0)) <= tol || dist(y, E.c.eval(E.t1)) <= tol) return; for (auto& c : cut[(size_t)e]) if (dist(E.c.eval(c.first), y) <= tol) { g[(size_t)std::max(root(c.second), root(x))] = std::min(root(c.second), root(x)); return; } cut[(size_t)e].push_back({t, x}); }); }
    std::map<int, std::vector<int>> parts; for (int e : rim) { auto& c = cut[(size_t)e]; if (c.empty()) continue; std::sort(c.begin(), c.end()); std::vector<int> l{e}; const Edge E = S.e[(size_t)e]; double t = E.t0; int v0 = E.v0; for (size_t i = 0; i <= c.size(); ++i) { Edge x = E; x.t0 = t; x.v0 = v0; x.t1 = i < c.size() ? c[i].first : E.t1; x.v1 = i < c.size() ? c[i].second : E.v1; t = x.t1; v0 = x.v1; if (i == 0) S.e[(size_t)e] = x; else { l.push_back((int)S.e.size()); S.e.push_back(x); } } parts[e] = l; }
    if (parts.empty()) return; for (Face& f : S.f) for (Ring& r : f.rings) { std::vector<Half> h; for (const Half& x : r.h) { const auto q = parts.find(x.e); if (q == parts.end()) { h.push_back(x); continue; } std::vector<int> l = q->second; if (x.rev) std::reverse(l.begin(), l.end()); for (int e : l) h.push_back({e, x.rev}); } r.h = std::move(h); } }

  // do two edges with the same corners lie together: how far apart, and whether they run the same way
  bool together(const Edge& a, const Edge& b, double most, double& far, bool& same) {
    far = 0; for (double k : {0.5, 0.13, 0.29, 0.71, 0.87}) for (int s = 0; s < 2; ++s) { const Edge &x = s ? b : a, &y = s ? a : b; double d; closestOnCurve(y.c, y.t0, y.t1, ftidy::along(x, k), &d); far = std::max(far, d); if (far > most) return false; }
    if (root(a.v0) != root(a.v1)) { same = root(a.v0) == root(b.v0); return true; } const double t0 = closestOnCurve(b.c, b.t0, b.t1, ftidy::along(a, 0.3)), t1 = closestOnCurve(b.c, b.t0, b.t1, ftidy::along(a, 0.4)); same = t1 > t0; return true; }

  struct Pair { double d; int a, b; bool same; };
  std::vector<Pair> pairs(double most) {
    const std::vector<int> n = count(); std::map<std::pair<int, int>, std::vector<int>> by; for (size_t e = 0; e < S.e.size(); ++e) if (n[e] == 1) { const int a = root(S.e[e].v0), b = root(S.e[e].v1); by[{std::min(a, b), std::max(a, b)}].push_back((int)e); }
    std::vector<Pair> l; for (const auto& q : by) for (size_t i = 0; i < q.second.size(); ++i) for (size_t j = i + 1; j < q.second.size(); ++j) { Pair p{0, q.second[i], q.second[j], false}; if (together(S.e[(size_t)p.a], S.e[(size_t)p.b], most, p.d, p.same)) l.push_back(p); } std::sort(l.begin(), l.end(), [](const Pair& x, const Pair& y) { return x.d != y.d ? x.d < y.d : x.a != y.a ? x.a < y.a : x.b < y.b; }); return l; }

  void join(const std::vector<Pair>& l) {
    std::vector<int> face(S.e.size(), -1); std::vector<char> rev(S.e.size(), 0), used(S.e.size(), 0); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) { face[(size_t)h.e] = (int)f; rev[(size_t)h.e] = h.rev; }
    // faces that hang together look the same way; joining two lots may turn the one of them
    const std::vector<int> part = fcap::partsOf(S); std::vector<int> up(S.f.size()); std::vector<char> odd(S.f.size(), 0); std::iota(up.begin(), up.end(), 0); auto top = [&](int p, bool& o) { o = false; while (up[(size_t)p] != p) { o = o != (bool)odd[(size_t)p]; p = up[(size_t)p]; } return p; };
    std::vector<int> to(S.e.size()); std::iota(to.begin(), to.end(), 0); std::vector<char> back(S.e.size(), 0);
    for (const Pair& p : l) { if (used[(size_t)p.a] || used[(size_t)p.b]) { if (!(used[(size_t)p.a] && used[(size_t)p.b])) ++rep.crowded; continue; } const bool clash = (rev[(size_t)p.a] == rev[(size_t)p.b]) == p.same; bool oa, ob; const int a = top(part[(size_t)face[(size_t)p.a]], oa), b = top(part[(size_t)face[(size_t)p.b]], ob); const bool need = clash != (oa != ob); if (a == b) { if (need) { ++rep.twisted; continue; } } else { const int lo = std::min(a, b), hi = std::max(a, b); up[(size_t)hi] = lo; odd[(size_t)hi] = need; }
      used[(size_t)p.a] = used[(size_t)p.b] = 1; to[(size_t)p.b] = p.a; back[(size_t)p.b] = !p.same; Edge& A = S.e[(size_t)p.a]; A.tol = std::max({A.tol, S.e[(size_t)p.b].tol, p.d > S.tol ? 1.05 * p.d + S.e[(size_t)p.b].tol : 0}); rep.gap = std::max(rep.gap, p.d); ++rep.joined; }
    for (size_t f = 0; f < S.f.size(); ++f) { bool o; top(part[f], o); for (Ring& r : S.f[f].rings) for (Half& h : r.h) if (to[(size_t)h.e] != h.e) { h.rev = h.rev != (bool)back[(size_t)h.e]; h.e = to[(size_t)h.e]; } if (o) fcap::turn(S.f[f]); }
    // corners that are one, only where edges were joined there: else sheets that touch in a corner would hang together by it
    std::vector<char> tied(S.v.size(), 0); for (const Pair& p : l) if (to[(size_t)p.b] == p.a) for (int e : {p.a, p.b}) for (int v : {S.e[(size_t)e].v0, S.e[(size_t)e].v1}) tied[(size_t)v] = 1; std::vector<int> first(S.v.size(), -1); std::vector<int> now(S.v.size()); for (size_t v = 0; v < S.v.size(); ++v) { now[v] = (int)v; if (!tied[v]) continue; int& q = first[(size_t)root((int)v)]; if (q < 0) q = (int)v; now[v] = q; }
    for (Edge& e : S.e) { e.v0 = now[(size_t)e.v0]; e.v1 = now[(size_t)e.v1]; } for (Face& f : S.f) for (Ring& r : f.rings) if (r.pole >= 0) r.pole = now[(size_t)r.pole]; for (size_t v = 0; v < S.v.size(); ++v) if (now[v] != (int)v) { Vertex& w = S.v[(size_t)now[v]]; w.tol = std::max(w.tol, S.v[v].tol); }
    ftidy::compact(S); for (const Edge& e : S.e) for (int k = 0; k < 2; ++k) { Vertex& w = S.v[(size_t)(k ? e.v1 : e.v0)]; const double d = dist(w.p, e.c.eval(k ? e.t1 : e.t0)); if (d > S.tol) w.tol = std::max(w.tol, 1.05 * d); } }

  // every lot by itself, looked at
  std::vector<Solid> lots(const SewOptions& opt) {
    const std::vector<int> part = fcap::partsOf(S); std::map<int, std::vector<int>> l; for (size_t f = 0; f < part.size(); ++f) l[part[f]].push_back((int)f); std::vector<Solid> out;
    for (const auto& q : l) { Solid T; T.tol = S.tol; T.unit = S.unit; T.unitInMetres = S.unitInMetres; T.v = S.v; T.e = S.e; for (int f : q.second) T.f.push_back(S.f[(size_t)f]); ftidy::compact(T); std::vector<int> n(T.e.size(), 0); for (const Face& f : T.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; int open = 0; for (int k : n) open += k == 1; rep.left += open;
      if (!open) { const SolidMeasure M = measureSolid(T, false); if (!M.ok) throw FastError("check", "what is joined cannot be measured: " + M.why); if (M.volume < 0) for (Face& f : T.f) fcap::turn(f); ++rep.solids; }
      if (opt.check) { std::string why; CheckOptions o; o.sheet = open > 0; if (!fastCheck(T, &why, o)) throw FastError("check", "what is joined is not sound: " + why); } if (!open && opt.cross && l.size() <= 1000) { std::vector<int> all(T.f.size()); std::iota(all.begin(), all.end(), 0); if (facesCross(T, all)) throw FastError("cross", "what is joined is closed and runs through itself"); }
      out.push_back(std::move(T)); }
    return out; } };

}  // namespace fsew

inline std::vector<Solid> joinSheets(const std::vector<Solid>& in, const SewOptions& opt = {}, SewReport* report = nullptr) {
  if (in.empty()) throw FastError("input", "no sheet is given"); fsew::Sewer W; for (const Solid& s : in) { if (s.f.empty()) throw FastError("input", "there is no face"); if (W.S.f.empty()) W.S = s; else W.S = beside(std::move(W.S), s); } W.tol = opt.tol > 0 ? opt.tol : 2e-6 * fcap::sizeOf(W.S); if (!(W.S.tol > 0)) W.S.tol = 1e-7 * fcap::sizeOf(W.S);
  auto rim = [&] { const auto n = W.count(); std::vector<int> r; for (size_t e = 0; e < n.size(); ++e) { if (n[e] > 2) throw FastError("input", "an edge has more than two faces"); if (n[e] == 1) r.push_back((int)e); } return r; };
  W.corners(rim()); W.divide(rim()); W.g.resize(W.S.v.size()); W.join(W.pairs(2 * W.tol)); std::vector<Solid> r = W.lots(opt); if (report) *report = W.rep; return r; }

inline Solid joinEdges(const Solid& in, int a, int b, SewReport* report = nullptr) {
  fsew::Sewer W; W.S = in; const auto n = W.count(); for (int e : {a, b}) if (e < 0 || e >= (int)n.size() || n[(size_t)e] != 1) throw FastError("input", "no free edge"); if (a == b) throw FastError("input", "one edge cannot be joined to itself"); W.g.resize(W.S.v.size()); std::iota(W.g.begin(), W.g.end(), 0); const Edge &A = in.e[(size_t)a], &B = in.e[(size_t)b]; const bool shut = A.v0 == A.v1; if (shut != (B.v0 == B.v1)) throw FastError("input", "a closed edge and an open one"); const P3 a0 = A.c.eval(A.t0), a1 = A.c.eval(A.t1), b0 = B.c.eval(B.t0), b1 = B.c.eval(B.t1); const bool same = dist(a0, b0) + dist(a1, b1) <= dist(a0, b1) + dist(a1, b0);
  auto one = [&](int x, int y) { x = W.root(x); y = W.root(y); if (x != y) W.g[(size_t)std::max(x, y)] = std::min(x, y); }; one(A.v0, same ? B.v0 : B.v1); one(A.v1, same ? B.v1 : B.v0); fsew::Sewer::Pair p{0, std::min(a, b), std::max(a, b), same}; if (!W.together(W.S.e[(size_t)p.a], W.S.e[(size_t)p.b], 1e300, p.d, p.same)) throw FastError("input", "the edges cannot be compared"); for (const Face& f : in.f) { int both = 0; for (const Ring& r : f.rings) for (const Half& h : r.h) both += h.e == a || h.e == b; if (both == 2 && p.d > 0.1 * std::min(edgeBox(A).size(), edgeBox(B).size())) throw FastError("folded", "two sides of one face, far from one another: it would lie folded"); } W.join({p}); if (!W.rep.joined) throw FastError("twisted", "joined there, the sheet would have one side only");
  // (two edges that follow one another: with their ends made one, an edge between them would begin and end in one place and still have a length)
  for (const Edge& e : in.e) if (e.v0 != e.v1 && W.root(e.v0) == W.root(e.v1) && &e != &A && &e != &B && dist(in.v[(size_t)e.v0].p, in.v[(size_t)e.v1].p) > 4 * std::max(in.tol, e.tol)) throw FastError("folded", "the ends of another edge would fall into one: these two edges do not lie beside one another"); if (!shut && W.root(A.v0) == W.root(A.v1)) throw FastError("folded", "the two edges follow one another: joined, their ends would fall into one");
  SewOptions o; o.cross = false; std::vector<Solid> r = W.lots(o); Solid R = r[0]; for (size_t i = 1; i < r.size(); ++i) R = beside(std::move(R), r[i]); if (report) *report = W.rep; return R; }

}  // namespace fb
