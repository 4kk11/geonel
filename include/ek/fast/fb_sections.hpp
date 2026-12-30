// fast/fb_sections.hpp — several closed flat curves of one plane as one section with holes, for whatever makes a solid of one curve.
//
//   nestedCurves(curves, options)       which lie inside which: {the curve round it, its holes ...} for every solid there will be
//   hollow(outer, holes)                a solid with the solids `holes` taken out of it, where each of them ends on flat faces of `outer` or lies all inside
//                                       it (as what goes round): those faces get holes, the walls of the holes look inwards. No Boolean: the walls stay what they are
//   sectionSolids(curves, make)         make(curve) -> Solid, for every curve; hollow(...) of those that lie in one another. For a pipe with a thick wall,
//                                       a frame along a rail, a tube turned round an axis: sectionSolids({a, b}, [&](const Path& c) { return fastSweep1(rail, c); })
//   sectionRows(curves)                 sections with holes at several places of a sweep or a loft: {the curves round, the first holes, the second holes ...}, each in the order in
//                                       which the places were given; a hole goes on in the one that lies most alike in the next section. Empty: no curve lies in another
//   rowSolid(rows, make)                make(curves) -> Solid, for every row; hollow(...) of them
// Refused (FastError): sections: another number of holes, or two sections in one plane, beside others; what planarSheets refuses; ends: a hole that ends beside the ends of the outer one, comes through its side or lies outside; and what make throws.
#pragma once
#include "fb_boolean.hpp"
#include "fb_cap.hpp"

namespace fb {

inline std::vector<std::vector<size_t>> nestedCurves(const std::vector<Path>& in, CapOptions opt = {}) {
  using namespace fcap; opt.doubled = true; /* (only which lies in which; what is made of a section looks at it: plainSection) */ Solid S; std::vector<Loop> L; double tol = 0; CapReport rep; borders(in, opt, S, L, tol, rep); std::vector<std::vector<size_t>> out; for (auto& g : planes(L, tol)) for (size_t a = 0; a < g.size(); ++a) { if (g[a]->depth % 2) continue; std::vector<size_t> l{(size_t)(g[a] - &L[0])}; for (const Loop* q : g) if (q->in == (int)a) l.push_back((size_t)(q - &L[0])); out.push_back(l); } return out; }

inline Solid hollow(Solid A, std::vector<Solid> holes, bool cross = true) {  // cross: look whether a hole comes through the outside (not where all were made the same way of nested curves)
  using namespace fcap; if (holes.empty()) return A; const double size = sizeOf(A), tol = 1e-6 * size; auto flats = [&](const Solid& S) { std::vector<std::pair<int, Loop>> r; for (size_t f = 0; f < S.f.size(); ++f) { if (S.f[f].s.kind != Surf::Plane || S.f[f].rings.empty()) continue; Loop l; l.h = S.f[f].rings[0].h; lookAt(l, S, tol); if (l.flat) r.push_back({(int)f, l}); } return r; };
  const auto a = flats(A); std::vector<char> gone(A.f.size(), 0); size_t ends = 0;
  for (Solid& h : holes) { std::vector<char> off(h.f.size(), 0); size_t k = 0; for (const auto& x : flats(h)) for (const auto& y : a) { if (dot(x.second.n, y.second.n) < 1 - 1e-9 || std::fabs(dot(x.second.o - y.second.o, y.second.n)) > 2 * tol || off[(size_t)x.first] || !within(x.second, y.second, flatOf(y.second.o, y.second.n))) continue; off[(size_t)x.first] = gone[(size_t)y.first] = 1; ++k; } 
    if (!k) { const P3 p = h.v.empty() ? h.f[0].s.eval(0.3, 0.2) : h.v[0].p; if (!FastInside(A)(p)) throw FastError("ends", "a hole outside the solid"); } std::vector<Face> f; for (size_t i = 0; i < h.f.size(); ++i) if (!off[i]) { f.push_back(h.f[i]); turn(f.back()); } h.f = std::move(f); ftidy::compact(h); }
  for (char c : gone) ends += c; { std::vector<Face> f; for (size_t i = 0; i < A.f.size(); ++i) if (!gone[i]) f.push_back(A.f[i]); A.f = std::move(f); ftidy::compact(A); } const size_t n = A.f.size(); for (const Solid& h : holes) A = beside(std::move(A), h); if (cross) { std::vector<int> l; for (size_t f = n; f < A.f.size(); ++f) l.push_back((int)f); if (facesCross(A, l)) throw FastError("ends", "a hole comes through the outside, or two run into one another"); }
  if (!ends) { std::string why; if (!fastCheck(A, &why)) throw FastError("check", "what is hollow is not sound: " + why); return A; } CapOptions o; o.together = true; o.tol = tol; CapReport r; A = capHoles(A, o, &r); if (r.left || r.solids != 1 || r.caps != (int)ends) throw FastError("ends", "the holes do not end where the solid round them does"); return A; }

inline std::vector<std::vector<Path>> sectionRows(const std::vector<Path>& in, const CapOptions& opt = {}) {
  using namespace fcap; for (const Path& p : in) if (p.empty() || !wireClosed(p)) return {}; std::vector<std::vector<size_t>> g; try { g = nestedCurves(in, opt); } catch (const FastError&) { return {}; } bool any = false; for (const auto& r : g) any = any || r.size() > 1; if (!any) return {};
  std::sort(g.begin(), g.end(), [](const auto& a, const auto& b) { return *std::min_element(a.begin(), a.end()) < *std::min_element(b.begin(), b.end()); }); struct Look { P3 o, n; double size = 0; }; auto look = [&](const Path& p) { Look l; std::vector<P3> q; for (const Strand& s : p) for (int i = 0; i < 48; ++i) q.push_back(s.c.eval(s.t0 + (s.t1 - s.t0) * (s.rev ? 48 - i : i) / 48)); for (const P3& x : q) l.o = l.o + x * (1.0 / (double)q.size()); for (size_t i = 0; i < q.size(); ++i) { l.n = l.n + cross(q[i] - l.o, q[(i + 1) % q.size()] - l.o); l.size = std::max(l.size, dist(q[i], l.o)); } l.n = unit(l.n); return l; };
  for (const auto& r : g) if (r.size() != g[0].size()) throw FastError("sections", "sections with another number of holes"); std::vector<Look> at; for (const auto& r : g) at.push_back(look(in[r[0]])); for (size_t i = 1; i < g.size(); ++i) if (std::fabs(dot(at[i].n, at[i - 1].n)) > 1 - 1e-9 && std::fabs(dot(at[i].o - at[i - 1].o, at[i].n)) < 1e-6 * at[i].size) throw FastError("sections", "two sections in one plane");
  std::vector<std::vector<Path>> rows(g[0].size()); for (size_t k = 0; k < g[0].size(); ++k) rows[k].push_back(in[g[0][k]]); std::vector<P3> was; for (size_t k = 1; k < g[0].size(); ++k) was.push_back((look(in[g[0][k]]).o - at[0].o) * (1 / at[0].size)); P3 n = at[0].n;
  // from one section to the next by the least turn that lays the one plane on the other; the pairs that lie nearest first
  for (size_t i = 1; i < g.size(); ++i) { P3 m = at[i].n; if (dot(m, n) < 0) m = m * -1; const P3 ax = cross(n, m); const double s = norm(ax), c = dot(n, m); auto turn = [&](const P3& v) { if (!(s > 1e-12)) return v; const P3 u = ax * (1 / s); return v * c + cross(u, v) * s + u * (dot(u, v) * (1 - c)); }; for (P3& v : was) v = turn(v); std::vector<P3> now; for (size_t k = 1; k < g[i].size(); ++k) now.push_back((look(in[g[i][k]]).o - at[i].o) * (1 / at[i].size)); std::vector<std::array<double, 3>> d; for (size_t a = 0; a < was.size(); ++a) for (size_t b = 0; b < now.size(); ++b) d.push_back({dist(was[a], now[b]), (double)a, (double)b}); std::sort(d.begin(), d.end()); std::vector<int> to(was.size(), -1); std::vector<char> used(now.size(), 0); for (const auto& x : d) { const size_t a = (size_t)x[1], b = (size_t)x[2]; if (to[a] >= 0 || used[b]) continue; to[a] = (int)b; used[b] = 1; }
    rows[0].push_back(in[g[i][0]]); for (size_t a = 0; a < was.size(); ++a) { rows[a + 1].push_back(in[g[i][(size_t)to[a] + 1]]); was[a] = now[(size_t)to[a]]; } n = m; } return rows; }
template <class Make> Solid rowSolid(const std::vector<std::vector<Path>>& rows, Make make) { if (rows.empty()) throw FastError("input", "no sections with holes"); Solid a = make(rows[0]); std::vector<Solid> h; for (size_t i = 1; i < rows.size(); ++i) h.push_back(make(rows[i])); return hollow(std::move(a), std::move(h), true); }

template <class Make> std::vector<Solid> sectionSolids(const std::vector<Path>& curves, Make make, const CapOptions& opt = {}) {
  std::vector<Solid> out; for (const auto& g : nestedCurves(curves, opt)) { Solid a = make(curves[g[0]]); std::vector<Solid> h; for (size_t i = 1; i < g.size(); ++i) h.push_back(make(curves[g[i]])); out.push_back(hollow(std::move(a), std::move(h), false)); } return out; }

}  // namespace fb
