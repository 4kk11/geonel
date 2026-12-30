// fast/fb_fillet_beyond.hpp — what a fillet took off that nobody asked for.
//
//   filletBeyond(A, R, report)     A: the solid before, R: what fastFillet made of it, with its report. fills in cutEdges, cutFaces (of A, sorted), cutDeep and cutAt; fastFillet does it by itself where it is given a report
//
// A ball that is wide beside a groove or a step rolls on over it, and cuts edges and faces that lie behind. That is the shape the ball leaves, so it is given back all the same; this tells which edges and faces, and how deep.
// Asked for are the edges that were rounded, and the faces beside them with all that goes on from those smoothly. Not told, since every fillet does it: an edge that comes to an end of the edges asked for gets shorter; the mouth of
// a hole or a boss that lies wholly within the width of the blend goes.
#pragma once
#include "fb_fillet.hpp"

namespace fb {

// cutDeep: how far the deepest place of those edges lies off what there is of the blend, cutAt: that place
inline void filletBeyond(const Solid& A, const Solid& R, FilletReport& q) {
  q.cutEdges.clear(); q.cutFaces.clear(); q.cutDeep = 0; if (q.blend.size() != R.f.size() || q.from.size() != R.f.size()) return; const std::vector<EdgeInfo> E = filletEdges(A); const double tol = 20 * std::max(A.tol, R.tol);
  std::vector<char> along(A.e.size(), 0), asked(A.f.size(), 0), end(A.v.size(), 0); for (int e : q.along) if (e >= 0 && e < (int)A.e.size()) { along[(size_t)e] = 1; end[(size_t)A.e[(size_t)e].v0] = end[(size_t)A.e[(size_t)e].v1] = 1; for (int f : {E[(size_t)e].f0, E[(size_t)e].f1}) if (f >= 0) asked[(size_t)f] = 1; }
  for (bool more = true; more;) { more = false; for (const EdgeInfo& e : E) if (e.kind == 0 && e.f0 >= 0 && e.f1 >= 0 && asked[(size_t)e.f0] != asked[(size_t)e.f1]) { asked[(size_t)e.f0] = asked[(size_t)e.f1] = 1; more = true; } }
  struct Blend { int f; Box b; }; std::vector<Blend> bl; for (size_t f = 0; f < R.f.size(); ++f) if (q.blend[f] == 1) { bl.push_back({(int)f, faceBox(R, (int)f)}); bl.back().b.grow(tol); }
  std::vector<Box> rb; for (size_t f = 0; f < R.f.size(); ++f) rb.push_back(faceBox(R, (int)f)); std::vector<std::vector<int>> of(A.f.size()); for (size_t f = 0; f < R.f.size(); ++f) if (q.from[f] >= 0 && q.blend[f] != 1) of[(size_t)q.from[f]].push_back((int)f);
  std::map<int, Domain> dom; auto domain = [&](int f) -> const Domain& { auto i = dom.find(f); if (i == dom.end()) i = dom.emplace(f, faceDomain(R, f)).first; return i->second; };
  auto apart = [](const Box& b, const P3& p) { return norm(P3{std::max({0.0, b.lo.x - p.x, p.x - b.hi.x}), std::max({0.0, b.lo.y - p.y, p.y - b.hi.y}), std::max({0.0, b.lo.z - p.z, p.z - b.hi.z})}); };
  auto away = [&](const P3& p) { double d = 1e300; std::vector<std::pair<double, const Blend*>> by; for (const Blend& x : bl) by.push_back({apart(x.b, p), &x}); std::sort(by.begin(), by.end(), [](const auto& a, const auto& b) { return a.first < b.first; }); for (const auto& z0 : by) { if (z0.first >= d) break; const Blend& x = *z0.second; const Surf& s = R.f[(size_t)x.f].s; const UV u = s.nearest(p); const P3 y = s.eval(u.u, u.v); const double z = dist(p, y); if (!(z < d)) continue; if (domain(x.f).whereUV(u, y, tol) >= 0) d = z; else for (const Ring& w : R.f[(size_t)x.f].rings) for (const Half& h : w.h) { const Edge& c = R.e[(size_t)h.e]; double t; closestOnCurve(c.c, c.t0, c.t1, p, &t); d = std::min(d, t); } } return d; };
  // (nothing that went lies farther from the blend than the edges that were asked for did)
  double reach = 0; for (size_t i = 0; i < A.e.size(); ++i) if (along[i]) for (int k = 0; k < 4; ++k) { const double d = away(A.e[i].c.eval(A.e[i].t0 + (A.e[i].t1 - A.e[i].t0) * (k + 0.5) / 4)); if (d < 1e300) reach = std::max(reach, d); }
  // the edges of A that are no longer there in places. cut: 1 in part, 2 the whole of it
  std::vector<char> cut(A.e.size(), 0); struct Deep { double d = 0; P3 at; }; std::vector<Deep> deep(A.e.size()); const int N = 16;
  for (size_t i = 0; i < A.e.size(); ++i) { const EdgeInfo& e = E[i]; if (along[i] || e.kind == 0 || e.f0 < 0 || e.f1 < 0) continue; const Edge& g = A.e[i]; Box b = edgeBox(g); b.grow(1.2 * reach); if (std::none_of(bl.begin(), bl.end(), [&](const Blend& x) { return x.b.meets(b); })) continue;
    int off = 0; for (int k = 0; k < N; ++k) { const P3 p = g.c.eval(g.t0 + (g.t1 - g.t0) * (k + 0.5) / N); bool on = false; int in = 0, had = 0; for (int f : {e.f0, e.f1}) { int w = -1; for (int x : of[(size_t)f]) if (apart(rb[(size_t)x], p) <= std::max(tol, g.tol)) w = std::max(w, domain(x).where(p, std::max(tol, g.tol))); on = on || w == 0; in += w > 0; had += w >= 0; }
      // (well within the one and not on the other: a wall that goes on where a ledge was cut from it, and the edge at the foot of the ledge is no edge any more)
      on = on || (had && !(in == 1 && had == 1)); if (on) continue;
      ++off; const double d = away(p); if (d < 1e300 && d > deep[i].d) deep[i] = {d, p}; }
    if (off && deep[i].d > tol) cut[i] = off == N ? 2 : 1; }
  // a mouth that went as a whole
  for (size_t f = 0; f < A.f.size(); ++f) if (asked[f]) for (const Ring& w : A.f[f].rings) if (std::all_of(w.h.begin(), w.h.end(), [&](const Half& h) { return cut[(size_t)h.e] == 2; })) for (const Half& h : w.h) cut[(size_t)h.e] = 0;
  std::set<int> fs; for (size_t i = 0; i < A.e.size(); ++i) { if (!cut[i] || end[(size_t)A.e[i].v0] || end[(size_t)A.e[i].v1]) continue; q.cutEdges.push_back((int)i); for (int f : {E[i].f0, E[i].f1}) if (!asked[(size_t)f]) fs.insert(f); if (deep[i].d > q.cutDeep) { q.cutDeep = deep[i].d; q.cutAt = deep[i].at; } }
  q.cutFaces.assign(fs.begin(), fs.end()); }

// Where an edge that stands out and a hollow one meet, the shape of the corner depends on which is rounded first. With three edges there it is the one that comes out when they are rounded together (ordersOf); where two of each kind or more meet no
// order is the right one, the ball of either may run over the other's blend, and what is given is one of the shapes. That is told: choiceAt. Not where all of one kind goes straight on in the other: those do not cross.
// So it does with one of a kind and three or more of the other: told as well, the shape as it comes out. Which one, with two of each or more: the hollow edges first, those that stand out after them, however the edges were given and the solid lies. Among those of one kind the order makes no difference
namespace ffil {
struct Choice { int v; std::vector<int> l; bool more = false; };  // a corner, and the edges asked for there in that order; more: more than two of a kind meet there. lone (below): the corners of one of a kind and three or more of the other instead. The shape depends on the order there too, but which one is made is not chosen: it is told only
inline std::vector<Choice> choicesOf(const Solid& A, const std::vector<char>& asked, const std::vector<EdgeInfo>& E, bool lone = false) {
  struct Way { int e, kind; P3 t; }; std::vector<int> n(A.v.size(), 0); for (const Edge& x : A.e) for (int v : {x.v0, x.v1}) if (v >= 0) ++n[(size_t)v]; std::map<int, std::vector<Way>> at; std::vector<Choice> r;
  for (size_t e = 0; e < A.e.size(); ++e) { if (std::abs(E[e].kind) != 1) continue; const Edge& x = A.e[e]; const double h = 1e-3 * (x.t1 - x.t0); for (int k = 0; k < 2; ++k) { const int v = k ? x.v1 : x.v0; if (v >= 0 && n[(size_t)v] >= 4) at[v].push_back({(int)e, E[e].kind, unit(x.c.eval(k ? x.t1 - h : x.t0 + h) - x.c.eval(k ? x.t1 : x.t0))}); } }
  for (const auto& c : at) { int all[2] = {0, 0}; std::vector<Way> w[2]; for (const Way& x : c.second) { const int d = x.kind < 0; ++all[d]; if (asked[(size_t)x.e]) w[d].push_back(x); } if ((lone ? std::min(all[0], all[1]) != 1 || std::max(all[0], all[1]) < 3 : all[0] < 2 || all[1] < 2) || w[0].empty() || w[1].empty()) continue; bool cross = false; for (const Way& a : w[0]) for (const Way& b : w[1]) cross = cross || dot(a.t, b.t) > -.9998; if (!cross) continue;
    Choice q; q.v = c.first; q.more = all[0] > 2 || all[1] > 2; if (w[1].size() == 1) std::stable_sort(w[0].begin(), w[0].end(), [&](const Way& a, const Way& b) { return dot(a.t, w[1][0].t) < dot(b.t, w[1][0].t) - 1e-9; });  // (the one that goes straight on from the hollow one before the others: one after the other they can be rounded that way only)
    for (int d : {1, 0}) for (const Way& x : w[d]) q.l.push_back(x.e); r.push_back(std::move(q)); }
  return r; }
inline bool mayChoose(const Solid& A);
// a corner of more than two of a kind is among them: there the order has to be told, or it is refused (filletChoices)
inline bool moreThere(const Solid& A) { if (!mayChoose(A)) return false; const std::vector<char> all(A.e.size(), 1); for (const Choice& c : choicesOf(A, all, filletEdges(A))) if (c.more) return true; return false; }
inline bool mayChoose(const Solid& A) { std::vector<int> n(A.v.size(), 0); for (const Edge& x : A.e) for (int v : {x.v0, x.v1}) if (v >= 0 && ++n[(size_t)v] >= 4) return true; return false; }
// the edges the blends of the picks run along, and of every edge the pick
inline std::vector<int> pickOf(const Solid& A, const std::vector<FilletPick>& picks) { std::vector<int> r(A.e.size(), -1); double tol = A.tol; if (!(tol > 0)) tol = 1e-7 * boxOf(A).size(); Body Z; Z.s = A; for (size_t f = 0; f < A.f.size(); ++f) Z.from.push_back((int)f); Work V(Z, {}, tol, nullptr); for (size_t i = 0; i < picks.size(); ++i) for (const Link& l : V.chainOf(picks[i].edge, picks[i].r).l) r[(size_t)l.e] = (int)i; return r; }
// of the picks at the corners, in that order, once each. false: a pick is at two of them, or twice at one
inline bool inLine(const std::vector<Choice>& c, const std::vector<int>& of, std::vector<int>& r) { r.clear(); for (const Choice& x : c) for (int e : x.l) { const int p = of[(size_t)e]; if (p < 0 || std::find(r.begin(), r.end(), p) != r.end()) return false; r.push_back(p); } return !r.empty(); }
inline std::vector<FilletPick> settled(const Solid& A, const std::vector<FilletPick>& picks) {
  if (picks.size() < 3 || !mayChoose(A)) return picks; for (const FilletPick& p : picks) if (p.edge < 0 || p.edge >= (int)A.e.size() || !(p.r > 0)) return picks;
  try { const auto E = filletEdges(A); bool up = false, down = false; for (const FilletPick& p : picks) { up = up || E[(size_t)p.edge].kind == 1; down = down || E[(size_t)p.edge].kind == -1; } if (!up || !down) return picks; std::vector<char> all(A.e.size(), 1); if (choicesOf(A, all, E).empty()) return picks;
    const std::vector<int> of = pickOf(A, picks); std::vector<char> asked; for (int p : of) asked.push_back(p >= 0); std::vector<int> l; for (const Choice& c : choicesOf(A, asked, E)) for (int e : c.l) if (std::find(l.begin(), l.end(), of[(size_t)e]) == l.end()) l.push_back(of[(size_t)e]); std::vector<int> at = l; std::sort(at.begin(), at.end()); std::vector<FilletPick> r = picks; for (size_t i = 0; i < l.size(); ++i) r[(size_t)at[i]] = picks[(size_t)l[i]]; return r; } catch (const FastError&) { return picks; } }
// the hollow edges first, those that stand out after them: at a corner where three or more are asked for all at once may make another shape. false: no such corner, or it does not go that way
inline bool hollowFirst(const Solid& A, const std::vector<FilletPick>& picks, const FilletOptions& opt, FilletReport* rep, Solid& R) {
  if (picks.size() < 3 || !opt.retry || !mayChoose(A)) return false; for (const FilletPick& p : picks) if (p.edge < 0 || p.edge >= (int)A.e.size() || !(p.r > 0)) return false;
  try { const auto E = filletEdges(A); std::vector<FilletPick> up; for (const FilletPick& p : picks) if (E[(size_t)p.edge].kind == 1) up.push_back(p); if (up.empty() || up.size() == picks.size()) return false; std::vector<char> all(A.e.size(), 1); if (choicesOf(A, all, E).empty()) return false;
    const std::vector<int> of = pickOf(A, picks); std::vector<char> asked; for (int p : of) asked.push_back(p >= 0); std::vector<FilletPick> there; bool any = false; for (const Choice& c : choicesOf(A, asked, E)) { any = any || c.l.size() > 2; for (int e : c.l) if (E[(size_t)e].kind == 1) { const FilletPick& p = picks[(size_t)of[(size_t)e]]; if (std::none_of(there.begin(), there.end(), [&](const FilletPick& x) { return x.edge == p.edge; })) there.push_back(p); } }
    if (!any || !fastCheck(A)) return false; std::vector<std::vector<FilletPick>> late{up}; if (there.size() < up.size()) late.push_back(there); return inTurn(A, picks, opt, rep, R, true, &late); } catch (const FastError&) { return false; } }
// the edges rounded one after the other: whether that makes R, near p
inline bool sameNear(const Solid& R, const std::vector<char>& blend, const Solid& T, const P3& p, double r0) {
  FastInside a(R), b(T); int looked = 0; for (double r : {r0, 2 * r0, 4 * r0}) { for (size_t f = 0; f < R.f.size(); ++f) { if (f >= blend.size() || !blend[f]) continue; Box z; z.add(p); z.grow(3 * r); if (!faceBox(R, (int)f).meets(z)) continue; const Surf& g = R.f[f].s; const Domain D = faceDomain(R, (int)f);
    for (int i = 0; i < 12; ++i) for (int j = 0; j < 12; ++j) for (int k = 0; k < 12; ++k) { const P3 x = p + P3{(i - 5.5) * r / 2.2, (j - 5.5) * r / 2.2, (k - 5.5) * r / 2.2}; const UV u = g.nearest(x); const P3 y = g.eval(u.u, u.v); if (dist(x, y) > .25 * r || dist(y, p) > 3 * r || D.whereUV(u, y, 1e-3 * r0) <= 0) continue; const P3 m = g.normal(u.u, u.v) * (2e-3 * r0); for (double s : {-1.0, 1.0}) try { if (a(y + m * s) != b(y + m * s)) return false; ++looked; } catch (const FastError&) {} } }
    if (looked > 20) return true; }  // (at a sharp tip the blends begin far from it: look further)
  return false; }
inline bool oneByOne(const Solid& A, const std::vector<FilletPick>& picks, const std::vector<int>& line, const std::vector<EdgeInfo>& E, bool othersFirst, Solid& T, bool upFirst = false) {
  T = A; std::vector<std::vector<int>> g; std::vector<int> others; for (size_t i = 0; i < picks.size(); ++i) if (std::find(line.begin(), line.end(), (int)i) == line.end()) others.push_back((int)i); if (othersFirst && others.size()) g.push_back(others); for (int d : {upFirst ? 1 : -1, upFirst ? -1 : 1}) { std::vector<int> l; for (int i : line) if (E[(size_t)picks[(size_t)i].edge].kind == d) l.push_back(i); if (l.size()) g.push_back(l); } if (!othersFirst && others.size()) g.push_back(others);
  try { for (const auto& l : g) { const auto F = filletEdges(T); const double tol = 4 * std::max(T.tol, A.tol); std::vector<FilletPick> p; for (int i : l) { const Edge& e = A.e[(size_t)picks[(size_t)i].edge]; int is = -1; for (double z : {.5, .35, .65, .2, .8, .1, .9}) { const P3 x = e.c.eval(e.t0 + z * (e.t1 - e.t0)); double least = tol; for (size_t k = 0; k < T.e.size(); ++k) { if (F[k].kind != E[(size_t)picks[(size_t)i].edge].kind) continue; double d; closestOnCurve(T.e[k].c, T.e[k].t0, T.e[k].t1, x, &d); if (d <= least) { least = d; is = (int)k; } } if (is >= 0) break; } if (is < 0) return false; if (std::none_of(p.begin(), p.end(), [&](const FilletPick& q) { return q.edge == is; })) p.push_back({is, picks[(size_t)i].r}); } T = fastFillet(T, p); } return true; } catch (const FastError&) { return false; } }
}  // namespace ffil
inline void filletChoices(const Solid& A, const std::vector<FilletPick>& picks, const Solid& R, FilletReport& q) {
  q.choiceAt.clear(); q.choiceOrder.clear(); std::vector<char> more; if (picks.size() < 2 || !ffil::mayChoose(A)) return; std::vector<char> asked(A.e.size(), 0); for (int e : q.along) if (e >= 0 && e < (int)A.e.size()) asked[(size_t)e] = 1; for (const FilletPick& p : picks) asked[(size_t)p.edge] = 1;
  try { const std::vector<EdgeInfo> E = filletEdges(A); std::vector<int> of; for (bool lone : {false, true}) { const std::vector<ffil::Choice> c = ffil::choicesOf(A, asked, E, lone); if (c.empty()) continue; const size_t n = q.choiceAt.size(); for (const ffil::Choice& x : c) { q.choiceAt.push_back(A.v[(size_t)x.v].p); q.choiceOrder.push_back({}); more.push_back(x.more && !lone); }
      std::vector<int> line; if (of.empty()) of = ffil::pickOf(A, picks); if (!ffil::inLine(c, of, line)) continue; const auto known = [&] { for (size_t i = n; i < q.choiceOrder.size(); ++i) if (q.choiceOrder[i].empty()) return false; return true; };
      for (bool upFirst : {false, true}) for (bool othersFirst : {true, false}) { if (known() || (upFirst && !lone) || (!othersFirst && line.size() == picks.size())) continue; Solid T; if (!ffil::oneByOne(A, picks, line, E, othersFirst, T, upFirst)) continue;
        for (size_t i = 0; i < c.size(); ++i) { double r = 0; for (int e : c[i].l) r = std::max(r, picks[(size_t)of[(size_t)e]].r); std::vector<int>& o = q.choiceOrder[n + i]; if (o.empty() && ffil::sameNear(R, q.blend, T, q.choiceAt[n + i], r)) { o = c[i].l; if (upFirst) std::stable_partition(o.begin(), o.end(), [&](int e) { return E[(size_t)e].kind > 0; }); } } } } } catch (const FastError&) {}
  // (which shape comes out may hang on how the edges are numbered: with two of each kind it is given and told all the same, as it was decided)
  for (size_t i = 0; i < more.size(); ++i) if (more[i] && q.choiceOrder[i].empty()) throw FastError("corner", "edges that stand out and hollow ones meet, more than two of a kind: the shape depends on which is rounded first, and it could not be told which one this is"); }

}  // namespace fb
