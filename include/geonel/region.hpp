// fast/fb_region.hpp — the rooms that sheets and solids enclose together, each as a solid (Rhino: CreateSolid, CreateRegions).
//
//   regionsOf(sheets, options, &report) -> solids     every bounded room of the space that the sheets divide. They may run through one another, stick out, or
//                                                     only meet in their edges; what stands into a room without closing it is left out
//
//   1  every sheet is cut by all others (cutSheet, fb_trim.hpp): after that they meet along whole edges only
//   2  edges that lie together become one (as in fb_sew.hpp), with any number of faces; faces that lie on one another one
//   3  a face with an edge that no other face has bounds nothing: it goes, and so on until every edge has two faces or more
//   4  round every edge the faces are ordered by angle; the sides of two neighbours that look at each other belong to one room
//   5  sides that hang together so are a shell. One that looks inwards is the outside of a lot of sheets, or, if the lot stands in a room, a void of that room
// Refused (FastError): leak: they enclose nothing; near: faces that run on along one another at an edge; input, check, and what cutSheet refuses.
#pragma once
#include "fb_local.hpp"
#include "fb_sew.hpp"
#include "fb_trim.hpp"

namespace fb {

struct RegionReport { int rooms = 0, faces = 0, left = 0, voids = 0; };  // faces: after the cutting. left: those that bound no room

namespace fregion {

struct Use { int face, ring, i; bool rev; double a = 0; };
struct Rooms {
  Solid S; double tol = 0; RegionReport rep; std::vector<std::vector<Use>> use; std::vector<char> gone;

  // edges in one place are one
  void unite() {
    fsew::Sewer W; W.S = std::move(S); W.tol = tol; std::vector<int> all(W.S.e.size()); std::iota(all.begin(), all.end(), 0); W.corners(all); W.divide(all); W.g.resize(W.S.v.size()); S = std::move(W.S); std::map<std::pair<int, int>, std::vector<int>> by; std::vector<int> to(S.e.size()); std::vector<char> back(S.e.size(), 0); std::iota(to.begin(), to.end(), 0);
    for (size_t e = 0; e < S.e.size(); ++e) { const int a = ftidy::rootOf(W.g, S.e[e].v0), b = ftidy::rootOf(W.g, S.e[e].v1); std::vector<int>& l = by[{std::min(a, b), std::max(a, b)}]; W.S.e.clear(); bool had = false; for (int o : l) { double far; bool same; if (!together(W, S.e[(size_t)o], S.e[e], far, same)) { double d; closestOnCurve(S.e[(size_t)o].c, S.e[(size_t)o].t0, S.e[(size_t)o].t1, ftidy::along(S.e[e], 0.5), &d); if (d <= tol) throw FastError("near", "two edges lie together only in part"); continue; } to[e] = o; back[e] = !same; Edge& k = S.e[(size_t)o]; k.tol = std::max({k.tol, S.e[e].tol, far > S.tol ? 1.05 * far : 0}); had = true; break; } if (!had) l.push_back((int)e); }
    for (Edge& e : S.e) { e.v0 = ftidy::rootOf(W.g, e.v0); e.v1 = ftidy::rootOf(W.g, e.v1); } for (Face& f : S.f) for (Ring& r : f.rings) { if (r.pole >= 0) r.pole = ftidy::rootOf(W.g, r.pole); for (Half& h : r.h) if (to[(size_t)h.e] != h.e) { h.rev = h.rev != (bool)back[(size_t)h.e]; h.e = to[(size_t)h.e]; } }
    for (const Edge& e : S.e) for (int k = 0; k < 2; ++k) { Vertex& w = S.v[(size_t)(k ? e.v1 : e.v0)]; const double d = dist(w.p, e.c.eval(k ? e.t1 : e.t0)); if (d > S.tol) w.tol = std::max(w.tol, 1.05 * d); } }
  bool together(fsew::Sewer& W, const Edge& a, const Edge& b, double& far, bool& same) { return W.together(a, b, 2 * std::max({tol, a.tol, b.tol}), far, same); }

  void uses() { use.assign(S.e.size(), {}); for (size_t f = 0; f < S.f.size(); ++f) if (!gone[f]) for (size_t r = 0; r < S.f[f].rings.size(); ++r) for (size_t i = 0; i < S.f[f].rings[r].h.size(); ++i) { const Half& h = S.f[f].rings[r].h[i]; use[(size_t)h.e].push_back({(int)f, (int)r, (int)i, h.rev}); } }

  void prune() {
    gone.assign(S.f.size(), 0); std::map<std::vector<int>, std::vector<int>> by; for (size_t f = 0; f < S.f.size(); ++f) { std::vector<int> l; for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) l.push_back(h.e); std::sort(l.begin(), l.end()); by[l].push_back((int)f); }
    for (const auto& q : by) for (size_t i = 0; i < q.second.size(); ++i) for (size_t j = 0; j < i; ++j) { const int f = q.second[i], g = q.second[j]; if (gone[(size_t)f] || gone[(size_t)g]) continue; UV u; P3 p; if (!faceDomain(S, f).inside(u, p)) continue; const Surf& s = S.f[(size_t)g].s; const UV w = s.nearest(p); if (dist(s.eval(w.u, w.v), p) <= 4 * tol && faceDomain(S, g).where(p, tol) > 0) gone[(size_t)f] = 1; }
    for (bool more = true; more;) { more = false; uses(); for (const auto& l : use) if (l.size() == 1) { gone[(size_t)l[0].face] = 1; more = true; } } for (size_t f = 0; f < S.f.size(); ++f) { rep.left += gone[f]; } }

  P3 normal(int f, const P3& p) const { const Face& F = S.f[(size_t)f]; const UV q = F.s.nearest(p); return F.s.normal(q.u, q.v) * (F.flip ? -1.0 : 1.0); }
  // the uses of an edge in order round it: by the way each face goes off, or, where two go off the same way, by where they are a little farther out
  void order(int e, P3& t) {
    std::vector<Use>& l = use[(size_t)e]; const Edge& E = S.e[(size_t)e]; const P3 x = E.c.eval(E.t0 + 0.47 * (E.t1 - E.t0), &t); t = unit(t); P3 ex = std::fabs(t.x) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0}; ex = unit(ex - t * dot(ex, t)); const P3 ey = cross(t, ex); double len = 0; for (double k : {0.0, 0.25, 0.75, 1.0}) len = std::max(len, dist(x, ftidy::along(E, k)));
    for (double rho : {0.0, 0.1, 0.3, 0.02}) { for (Use& u : l) { P3 d = unit(cross(normal(u.face, x), t * (u.rev ? -1.0 : 1.0))); if (rho > 0) { const Surf& s = S.f[(size_t)u.face].s; const UV h = s.nearest(x), q = s.nearest(x + d * std::max(rho * len, 20 * tol), &h); const P3 y = s.eval(q.u, q.v) - x; d = unit(y - t * dot(y, t)); } u.a = std::atan2(dot(d, ey), dot(d, ex)); } std::sort(l.begin(), l.end(), [](const Use& a, const Use& b) { return a.a < b.a; }); double g = 1e300; for (size_t i = 0; i < l.size(); ++i) g = std::min(g, i + 1 < l.size() ? l[i + 1].a - l[i].a : l[0].a + TWO_PI - l[i].a); if (g > (rho > 0 ? 1e-3 : 0.02)) return; }
    throw FastError("near", "faces run on along one another at an edge"); }

  std::vector<Solid> run(const SewOptions& opt) {
    unite(); prune(); rep.faces = (int)S.f.size(); const size_t nf = S.f.size(); std::vector<int> g(2 * nf); std::iota(g.begin(), g.end(), 0); auto join = [&](int a, int b) { g[(size_t)ftidy::rootOf(g, a)] = ftidy::rootOf(g, b); };
    // node 2 f: the room before the face (where its normal points), 2 f + 1: the one behind it. inst: of every side of every face, the edge it has of its own there
    std::vector<std::map<std::pair<int, int>, int>> inst(2 * nf); int ni = 0; std::vector<int> of; for (size_t e = 0; e < use.size(); ++e) { auto& l = use[e]; if (l.empty()) continue; P3 t; order((int)e, t); for (size_t k = 0; k < l.size(); ++k) { const Use &x = l[k], &y = l[(k + 1) % l.size()]; // (a face that runs with the edge has it on its right, seen from before it: what follows it round the edge lies behind the normal turned so)
          const int a = 2 * x.face + (x.rev ? 1 : 0), b = 2 * y.face + (y.rev ? 0 : 1); join(a, b); inst[(size_t)a][{x.ring, x.i}] = inst[(size_t)b][{y.ring, y.i}] = ni++; of.push_back((int)e); } }
    struct Shell { std::vector<int> side; Solid s; double vol = 0; int in = -1; }; std::map<int, int> at; std::vector<Shell> sh; for (size_t k = 0; k < 2 * nf; ++k) { if (gone[k / 2]) continue; const int r = ftidy::rootOf(g, (int)k); auto it = at.find(r); if (it == at.end()) { it = at.emplace(r, (int)sh.size()).first; sh.push_back({}); } sh[(size_t)it->second].side.push_back((int)k); }
    if (sh.empty()) throw FastError("leak", "the faces enclose nothing");
    for (Shell& H : sh) { Solid& R = H.s; R.tol = S.tol; R.unit = S.unit; R.unitInMetres = S.unitInMetres; R.v = S.v; std::map<int, int> ei; for (int k : H.side) { Face F = S.f[(size_t)k / 2]; for (size_t r = 0; r < F.rings.size(); ++r) for (size_t i = 0; i < F.rings[r].h.size(); ++i) { const int q = inst[(size_t)k].at({(int)r, (int)i}); auto it = ei.find(q); if (it == ei.end()) { it = ei.emplace(q, (int)R.e.size()).first; R.e.push_back(S.e[(size_t)of[(size_t)q]]); } F.rings[r].h[i].e = it->second; } if (k % 2 == 0) fcap::turn(F); R.f.push_back(std::move(F)); }  // (the room lies before it: outwards is backwards)
      ftidy::compact(R); flocal::fans(R); const SolidMeasure M = measureSolid(R, false); if (!M.ok) throw FastError("check", "a room cannot be measured: " + M.why); H.vol = M.volume; }
    // the outside of a lot of faces that stands in a room is a void of it
    std::vector<int> lot(nf); std::iota(lot.begin(), lot.end(), 0); for (const auto& l : use) for (size_t k = 1; k < l.size(); ++k) lot[(size_t)ftidy::rootOf(lot, l[k].face)] = ftidy::rootOf(lot, l[0].face); auto lotOf = [&](const Shell& H) { return ftidy::rootOf(lot, H.side[0] / 2); };
    for (Shell& H : sh) { if (H.vol > 0) continue; const Solid& N = H.s; const P3 p = N.v.empty() ? N.f[0].s.eval(0.3, 0.2) : N.v[0].p; double least = 1e300; for (size_t k = 0; k < sh.size(); ++k) { const Shell& G = sh[k]; if (!(G.vol > 0) || lotOf(G) == lotOf(H) || G.vol >= least) continue; if (FastInside(G.s)(p)) { least = G.vol; H.in = (int)k; } } }
    for (const Shell& H : sh) if (!(H.vol > 0) && H.in >= 0) { Solid& G = sh[(size_t)H.in].s; G = beside(std::move(G), H.s); ++rep.voids; }
    std::vector<Solid> out; for (Shell& H : sh) { if (!(H.vol > 0)) continue; if (opt.check) { std::string why; if (!fastCheck(H.s, &why)) throw FastError("check", "a room is not sound: " + why); } if (opt.cross) { std::vector<int> all(H.s.f.size()); std::iota(all.begin(), all.end(), 0); if (facesCross(H.s, all)) throw FastError("near", "faces of a room run through one another: a cut was missed"); } out.push_back(std::move(H.s)); } if (out.empty()) throw FastError("leak", "the faces enclose nothing"); rep.rooms = (int)out.size(); return out; } };

}  // namespace fregion

inline std::vector<Solid> regionsOf(const std::vector<Solid>& in, const SewOptions& opt = {}, RegionReport* report = nullptr) {
  if (in.empty()) throw FastError("input", "no sheet is given"); fregion::Rooms R; Box b; for (const Solid& s : in) { if (s.f.empty()) throw FastError("input", "there is no face"); const Box q = fvol::edgeBox(s); b.add(q.lo); b.add(q.hi); } const double size = b.size(); R.tol = opt.tol > 0 ? opt.tol : 2e-6 * size;
  for (size_t i = 0; i < in.size(); ++i) { std::vector<Solid> by; for (size_t j = 0; j < in.size(); ++j) if (j != i) by.push_back(in[j]); const SheetCut c = cutSheet(in[i], by); R.S = i ? beside(std::move(R.S), c.s) : c.s; } if (!(R.S.tol > 0)) R.S.tol = 1e-7 * size;
  std::vector<Solid> r = R.run(opt); if (report) *report = R.rep; return r; }

}  // namespace fb
