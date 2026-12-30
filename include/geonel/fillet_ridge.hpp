// fast/fb_fillet_ridge.hpp — two edges with a face between them that is narrower than both blends together.
//
//   ffil::ridged(A, picks, options, &report, out)     false: no such pair among the edges asked for, or not solved
//
// Each ball by itself touches that face within the solid. With both edges rounded nothing of the face is left, and the two blends cut one another in a sharp line, a ridge, that nobody asked for. The shape is what is left when each
// of them takes off what it takes off by itself: the part that the two solids, each with one of the edges rounded, have in common. So it does not matter which goes first, and every blend is the trace of its ball. How many pairs there
// were is told (FilletReport::ridges), and where (ridgeAt). Refused as before: a face narrower than one of the blends (the ball would touch it beyond its border).
//
// The edges are put into groups: those of a pair go into different ones, those that meet at a corner into the same, and those that are of no pair into every group, so that every corner is made with all its edges. (Where that does not do, those that meet only edges of the one group into that one alone.) Hollow edges go
// last, on the solid that the others left, as they do elsewhere. Where that does not do (the corner of a tube, whose blend would end on the ridge at its mouth), they go into both groups: that is the same as long as the blends of the
// one group do not reach where the balls of the hollow edges rest on the solid of the other, and that is looked at.
#pragma once
#include "fb_fillet.hpp"

namespace fb {
namespace ffil {

struct Pair { int a, b; P3 at; };  // of picks

// how far from the edge the ball touches a face beside it, between planes
inline double reach(const EdgeInfo& e, double r) { return r * std::tan(0.5 * std::min(3.0, e.angle)); }

// low: only pairs of an edge that stands out and a hollow one are looked at, and whether there is one like that is told by it. Else:
// the pairs of convex edges asked for that bound one face, run beside one another there, and are nearer than their blends are wide. false: one is nearer than a blend of the two is wide by itself, or the like of an edge that stands out and a hollow one (the wall between them is lower than the two balls: what comes out depends on which goes first)
inline bool ridgePairs(const Solid& A, const std::vector<FilletPick>& picks, const std::vector<EdgeInfo>& E, double tol, std::vector<Pair>& out, bool* low = nullptr) {
  for (size_t i = 0; i < picks.size(); ++i) for (size_t k = i + 1; k < picks.size(); ++k) { const FilletPick *p = &picks[i], *q = &picks[k]; if (p->edge == q->edge) continue; const EdgeInfo &x = E[(size_t)p->edge], &y = E[(size_t)q->edge]; if (std::max(x.kind, y.kind) != 1 || std::abs(x.kind) != 1 || std::abs(y.kind) != 1 || (low && x.kind == y.kind)) continue; if (x.f0 != y.f0 && x.f0 != y.f1 && x.f1 != y.f0 && x.f1 != y.f1) continue;
    const double u = reach(x, p->r), v = reach(y, q->r); { Box b = edgeBox(A.e[(size_t)p->edge]); b.grow(u + v); if (!b.meets(edgeBox(A.e[(size_t)q->edge]))) continue; } bool found = false; P3 at; double least = 1e300;
    for (int turn = 0; turn < 2; ++turn) { const Edge &a = A.e[(size_t)(turn ? q : p)->edge], &b = A.e[(size_t)(turn ? p : q)->edge]; for (int s = 1; s < 16; ++s) { P3 da, db; const P3 z = a.c.eval(a.t0 + (a.t1 - a.t0) * s / 16, &da); double d; const double t = closestOnCurve(b.c, b.t0, b.t1, z, &d); if (!(d > 4 * tol) || !(d < (u + v) * (1 - 1e-9) - 4 * tol) || std::min(t - b.t0, b.t1 - t) < 1e-6 * (b.t1 - b.t0)) continue; const P3 w = b.c.eval(t, &db); if (std::fabs(dot(unit(da), unit(db))) < .9) continue; if (d < least) { least = d; at = (z + w) * .5; } found = true; } }
    if (!found) continue; if (x.kind != y.kind) { if (low) *low = true; return false; } if (!(least > std::max(u, v) + 4 * tol)) return false; out.push_back({(int)i, (int)k, at}); }
  return true; }

// an edge that stands out and a hollow one are asked for, with a face between them that is narrower than the two blends: for a refusal to tell
inline bool lowWall(const Solid& A, const std::vector<FilletPick>& picks, const FilletOptions& opt) {
  const double tol = opt.tol > 0 ? opt.tol : A.tol; if (!(tol > 0) || picks.size() < 2 || picks.size() > 400) return false; const auto E = filletEdges(A); bool up = false, down = false; for (const FilletPick& p : picks) { up = up || E[(size_t)p.edge].kind == 1; down = down || E[(size_t)p.edge].kind == -1; } if (!up || !down) return false;
  std::vector<Pair> no; bool low = false; ridgePairs(A, picks, E, tol, no, &low); return low; }

// where the edges asked for are in S, a solid made of A
inline bool pickedIn(const Solid& A, const std::vector<EdgeInfo>& E, const std::vector<FilletPick>& picks, const Solid& S, double tol, std::vector<FilletPick>& out) {
  const auto F = filletEdges(S); for (const FilletPick& p : picks) { const Edge& a = A.e[(size_t)p.edge]; bool any = false; for (size_t e = 0; e < S.e.size(); ++e) { if (F[e].kind != E[(size_t)p.edge].kind) continue; const Edge& b = S.e[e]; bool on = false; for (int k = 1; k < 8 && !on; ++k) { double d; const double t = closestOnCurve(b.c, b.t0, b.t1, a.c.eval(a.t0 + (a.t1 - a.t0) * k / 8), &d); on = d <= 4 * tol && std::min(t - b.t0, b.t1 - t) >= 1e-3 * (b.t1 - b.t0); }
      if (on) { any = true; if (std::none_of(out.begin(), out.end(), [&](const FilletPick& x) { return x.edge == (int)e; })) out.push_back({(int)e, p.r}); } } if (!any) return false; } return true; }

// the balls of the hollow blends of S rest on faces that are still there in R
inline bool hollowsRest(const Solid& S, const std::vector<char>& blend, const Solid& R, const std::vector<double>& radii, double tol) {
  std::vector<Domain> D, H; std::vector<Box> B, C; for (size_t f = 0; f < S.f.size(); ++f) { D.push_back(faceDomain(S, (int)f)); B.push_back(faceBox(S, (int)f)); B.back().grow(4 * tol); } for (size_t f = 0; f < R.f.size(); ++f) { H.push_back(faceDomain(R, (int)f)); C.push_back(faceBox(R, (int)f)); C.back().grow(4 * tol); }
  auto on = [&](const Solid& X, const std::vector<Domain>& Y, const std::vector<Box>& Z, const P3& p, double e, int skip) { Box b; b.add(p); for (size_t f = 0; f < X.f.size(); ++f) { if ((int)f == skip || !Z[f].meets(b)) continue; const UV u = X.f[f].s.nearest(p); if (dist(X.f[f].s.eval(u.u, u.v), p) <= e && Y[f].where(p, e) >= 0) return true; } return false; };
  for (size_t f = 0; f < S.f.size(); ++f) { if (!blend[f]) continue; const Face& F = S.f[f]; double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300; for (const auto& l : D[f].loops) for (const UV& u : l.q) { x0 = std::min(x0, u.u); x1 = std::max(x1, u.u); y0 = std::min(y0, u.v); y1 = std::max(y1, u.v); }
    for (int i = 0; i < 256; ++i) { const UV u = D[f].uvOf(x0 + (x1 - x0) * (i % 16 + .5) / 16, y0 + (y1 - y0) * (i / 16 + .5) / 16); const P3 p = F.s.eval(u.u, u.v); if (D[f].whereUV(u, p, tol) <= 0 || !on(R, H, C, p, 4 * tol, -1)) continue; const P3 n = F.s.normal(u.u, u.v) * (F.flip ? -1.0 : 1.0);
      for (double r : radii) { const P3 c = p + n * r; std::vector<P3> foot; for (size_t k = 0; k < S.f.size(); ++k) { if (k == f) continue; Box b = B[k]; b.grow(1.01 * r); Box z; z.add(c); if (!b.meets(z)) continue; const UV m = S.f[k].s.nearest(c); const P3 x = S.f[k].s.eval(m.u, m.v); if (std::fabs(dist(x, c) - r) <= 20 * tol && dist(x, p) > 1e-3 * r && D[k].where(x, 4 * tol) >= 0) foot.push_back(x); } if (foot.size() < 2) continue; for (const P3& x : foot) if (!on(R, H, C, x, 4 * tol, -1)) return false; } } }
  return true; }

// R is what the two have in common: asked of places close about every corner of R that A has not (at those of A nothing was cut) and about the ridges, inside R or not and inside the two or not. (A place that lies right on a border is told by its neighbours: three beside one another have to be wrong)
inline bool sharedRight(const Solid& A, const Solid& X, const Solid& Y, const Solid& R, const std::vector<Pair>& pairs, const std::vector<FilletPick>& picks) {
  FastInside x(X), y(Y), z(R); double r = 1e300; for (const FilletPick& p : picks) r = std::min(r, p.r); std::vector<P3> at; for (const Vertex& v : R.v) if (std::none_of(A.v.begin(), A.v.end(), [&](const Vertex& w) { return dist(v.p, w.p) <= 2 * R.tol; })) at.push_back(v.p); for (const Pair& p : pairs) at.push_back(p.at); static const double g = 0.61803398874989485; long long n = 0;
  for (const P3& p : at) for (int k = 0; k < 8; ++k) { ++n; const double c = 1 - 2 * std::fmod(n * g, 1.0), s = std::sqrt(std::max(0.0, 1 - c * c)), f = TWO_PI * std::fmod(n * g * g * 1.7, 1.0); const P3 d{s * std::cos(f), s * std::sin(f), c}; bool wrong = true; for (double q : {.1, .102, .104}) { if (!wrong) break; const P3 w = p + d * (q * r); try { wrong = z(w) != (x(w) && y(w)); } catch (const FastError&) { wrong = false; } } if (wrong) return false; }
  return true; }

// What two have in common. Two blends that end at one place touch there without crossing, and that is had with every place of touch looked for: asked for at once then, and not after the tries with other tolerances, which only tell the same again
inline Solid shared(const Solid& X, const Solid& Y, Options o) {
  o.retry = false; bool touch = false; try { return fastBoolean(X, Y, Op::Intersection, o); } catch (const FastError& e) { touch = e.kind == "config" && std::string(e.what()).find("touch without crossing") != std::string::npos; }
  if (touch) { std::vector<Contact> l; bool two = false; Options c = o; c.contacts = &l; c.apart = &two; try { Solid R = fastBoolean(X, Y, Op::Intersection, c); if (l.empty() && !two) return R; } catch (const FastError&) {} }
  o.retry = true; return fastBoolean(X, Y, Op::Intersection, o); }

inline bool ridged(const Solid& A, const std::vector<FilletPick>& picks, const FilletOptions& opt, FilletReport* rep, Solid& out) {
  if (!opt.ridge || picks.size() < 2 || picks.size() > 4000) return false; const double tol = opt.tol > 0 ? opt.tol : A.tol; if (!(tol > 0)) return false; const auto E = filletEdges(A); std::vector<Pair> pairs; if (!ridgePairs(A, picks, E, tol, pairs) || pairs.empty() || !fastCheck(A)) return false;
  const size_t n = picks.size(); std::vector<char> in(n, 0); for (const Pair& p : pairs) in[(size_t)p.a] = in[(size_t)p.b] = 1; fbool::UF uf; uf.init(n); std::vector<std::vector<int>> chain(n); { Body Z; Z.s = A; for (size_t f = 0; f < A.f.size(); ++f) Z.from.push_back((int)f); Work V(Z, {}, tol, nullptr); for (size_t i = 0; i < n; ++i) for (const Link& l : V.chainOf(picks[i].edge, picks[i].r).l) chain[i].push_back(l.e); }
  { std::map<int, std::vector<int>> at; for (size_t i = 0; i < n; ++i) if (in[i]) for (int e : chain[i]) for (int v : {A.e[(size_t)e].v0, A.e[(size_t)e].v1}) at[v].push_back((int)i); for (const auto& x : at) for (int i : x.second) uf.join(x.second[0], i); }
  // two groups, one after the other from pair to pair
  std::vector<int> side(n, -1); for (bool more = true; more;) { more = false; for (const Pair& p : pairs) { const int a = uf.find(p.a), b = uf.find(p.b); if (a == b) return false; if (side[(size_t)a] < 0 && side[(size_t)b] < 0) continue; if (side[(size_t)a] == side[(size_t)b]) return false; if (side[(size_t)a] < 0) { side[(size_t)a] = 1 - side[(size_t)b]; more = true; } else if (side[(size_t)b] < 0) { side[(size_t)b] = 1 - side[(size_t)a]; more = true; } }
    if (!more) for (const Pair& p : pairs) if (side[(size_t)uf.find(p.a)] < 0) { side[(size_t)uf.find(p.a)] = 0; more = true; break; } }
  bool hollow = false; for (const FilletPick& p : picks) hollow = hollow || E[(size_t)p.edge].kind < 0; const int nf = (int)A.f.size(); std::vector<Domain> D[2]; std::vector<Box> B[2];
  Orders od; if (hollow) od = ordersOf(A, picks, E, tol);
  bool apart = true;  // the groups could not even be rounded each by itself: with the hollow edges in them neither
  auto go = [&](bool both) { std::vector<FilletPick> g[2], last; for (size_t i = 0; i < n; ++i) { if (E[(size_t)picks[i].edge].kind < 0) { if (both) { g[0].push_back(picks[i]); g[1].push_back(picks[i]); } else last.push_back(picks[i]); continue; } for (int k = 0; k < 2; ++k) if (!in[i] || side[(size_t)uf.find((int)i)] == k) g[k].push_back(picks[i]); }
  FilletOptions o = opt; o.kept = nullptr; FilletReport q[2], w; Solid S[2], R; try { for (int k = 0; k < 2; ++k) S[k] = ofSolid(A, g[k], o, &q[k]); apart = false;
      if (!last.empty()) { std::vector<FilletPick> then; if (!pickedIn(A, E, last, S[0], tol, then)) return false; ofSolid(S[0], then, o, nullptr); }  // (where the hollow edges do not go with the one group rounded they do not go with both: told before the two solids are cut, which takes longest)
      Options b; b.tol = tol; R = shared(S[0], S[1], b); } catch (const FastError&) { return false; } if (R.f.empty()) return false;
  if (!sharedRight(A, S[0], S[1], R, pairs, picks)) return false;
  // whose every face is: the one of the two solids that it lies on, by a point well within it
  std::vector<int> from; std::vector<char> blend; for (int k = 0; k < 2; ++k) D[k].clear(), B[k].clear(); for (int k = 0; k < 2; ++k) for (size_t f = 0; f < S[k].f.size(); ++f) { D[k].push_back(faceDomain(S[k], (int)f)); B[k].push_back(faceBox(S[k], (int)f)); B[k].back().grow(4 * tol); }
  for (size_t f = 0; f < R.f.size(); ++f) { const Domain d = faceDomain(R, (int)f); const Face& F = R.f[f]; double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300; for (const auto& l : d.loops) for (const UV& u : l.q) { x0 = std::min(x0, u.u); x1 = std::max(x1, u.u); y0 = std::min(y0, u.v); y1 = std::max(y1, u.v); } if (d.loops.empty()) { x0 = y0 = 0; x1 = y1 = 2 * PI; } std::vector<P3> in; for (int m : {8, 32, 128}) { for (int i = 0; i < m * m && in.size() < 5; ++i) { const int j = (int)((long long)i * 7919 % (m * m)); const UV u = d.uvOf(x0 + (x1 - x0) * (j % m + .5) / m, y0 + (y1 - y0) * (j / m + .5) / m); const P3 p = F.s.eval(u.u, u.v); if (d.whereUV(u, p, tol) > 0) in.push_back(p); } if (!in.empty()) break; }
    if (in.empty()) for (const Ring& g : F.rings) for (const Half& h : g.h) { const Edge& e = R.e[(size_t)h.e]; P3 t; const P3 p = e.c.eval(.5 * (e.t0 + e.t1), &t); const UV u = F.s.nearest(p); const P3 side = unit(cross(F.s.normal(u.u, u.v), t)); const Box z = edgeBox(e); double step = .25 * norm(z.hi - z.lo); for (int i = 0; i < 24 && step > 10 * tol; ++i, step *= .5) for (double w : {step, -step}) { const UV m = F.s.nearest(p + side * w); const P3 x = F.s.eval(m.u, m.v); if (d.where(x, tol) > 0) { in.push_back(x); break; } } }  // (a cone up to its tip has one border and no width in the plane of its parameters)
    if (in.empty()) return false;
    int own = -2; bool bl = false; for (int k = 0; k < 2; ++k) for (size_t h = 0; h < S[k].f.size(); ++h) { const Face& G = S[k].f[h]; if (G.s.kind != F.s.kind) continue; bool all = true; for (const P3& p : in) { Box b; b.add(p); if (!B[k][h].meets(b)) { all = false; break; } const UV u = G.s.nearest(p); all = all && dist(G.s.eval(u.u, u.v), p) <= 4 * tol && D[k][h].where(p, 2 * tol) >= 0; } if (!all) continue; if (q[k].blend[h]) { bl = true; own = -1; } else if (own == -2) own = q[k].from[h]; } if (own == -2) return false; from.push_back(own); blend.push_back(bl); }
  { std::vector<int> along = q[0].along; along.insert(along.end(), q[1].along.begin(), q[1].along.end()); std::sort(along.begin(), along.end()); along.erase(std::unique(along.begin(), along.end()), along.end()); FilletReport z = q[0]; z.chains += q[1].chains; z.blends = (int)std::count(blend.begin(), blend.end(), 1); z.splines += q[1].splines; z.creases += q[1].creases; z.tool += q[1].tool; z.off = std::max(q[0].off, q[1].off); z.corner = std::max(q[0].corner, q[1].corner); z.stretched = q[0].stretched || q[1].stretched; z.along = along; z.edges = (int)along.size(); z.from = from; z.blend = blend; z.sewn = 0; z.old = nf; z.made = nullptr; w = z; }
  if (both) { std::vector<double> radii; for (const FilletPick& p : picks) if (E[(size_t)p.edge].kind < 0 && std::find(radii.begin(), radii.end(), p.r) == radii.end()) radii.push_back(p.r); for (int k = 0; k < 2; ++k) if (!hollowsRest(S[k], q[k].blend, R, radii, tol)) return false; }
  if (!last.empty()) { std::vector<FilletPick> then; if (!pickedIn(A, E, last, R, tol, then)) return false; FilletReport z; Solid T; try { T = ofSolid(R, then, o, &z); } catch (const FastError&) { return false; } for (size_t f = 0; f < z.from.size(); ++f) { const int h = z.from[f]; if (h >= 0) { z.blend[f] = w.blend[(size_t)h]; z.from[f] = w.from[(size_t)h]; } } std::vector<int> along = w.along; for (size_t i = 0; i < n; ++i) if (E[(size_t)picks[i].edge].kind < 0) along.insert(along.end(), chain[i].begin(), chain[i].end()); std::sort(along.begin(), along.end()); along.erase(std::unique(along.begin(), along.end()), along.end());
    z.along = along; z.edges = (int)along.size(); z.chains += w.chains; z.blends += w.blends; z.splines += w.splines; z.creases += w.creases; z.tool += w.tool; z.off = std::max(z.off, w.off); z.corner = std::max(z.corner, w.corner); z.stretched = z.stretched || w.stretched; z.sewn = 0; z.old = nf; z.turns = std::max(z.turns, 1) + 1; w = z; R = std::move(T); }
  Body Z; Z.s = R; Z.from = w.from; for (int& f : Z.from) if (f < 0) f = nf; try { gone(A, Z, w.along, tol); } catch (const FastError&) { return false; } if (!fastCheck(R) || (hollow && !cornersRight(A, picks, E, od, R))) return false; w.ridges = (int)pairs.size(); w.ridgeAt.clear(); for (const Pair& p : pairs) w.ridgeAt.push_back(p.at); if (rep) *rep = w; out = std::move(R); return true; };
  // (hollow edges after the others only where that is the order at every corner they share with one of them: at the mouth of a tube it is not, and what came out that way was another shape, and sound)
  bool lastly = true; if (hollow) { std::vector<char> l; for (const FilletPick& p : picks) l.push_back(E[(size_t)p.edge].kind < 0); lastly = inOrder(A, E, od, l); }
  if (lastly && go(false)) return true;
  // An edge that is of no pair, but meets only edges of the one group: a third edge at the end of the narrow face, that runs apart from its like on the other side (the flank of a tooth that gets thinner to its tip). In both groups the two would be in each other's way there again
  if (lastly) { std::map<int, int> at; for (size_t i = 0; i < n; ++i) if (in[i]) for (int e : chain[i]) for (int v : {A.e[(size_t)e].v0, A.e[(size_t)e].v1}) at[v] |= 1 << side[(size_t)uf.find((int)i)]; std::vector<std::pair<size_t, int>> own; for (size_t i = 0; i < n; ++i) { if (in[i] || E[(size_t)picks[i].edge].kind < 0) continue; int m = 0; for (int e : chain[i]) for (int v : {A.e[(size_t)e].v0, A.e[(size_t)e].v1}) if (const auto x = at.find(v); x != at.end()) m |= x->second; if (m == 1 || m == 2) own.push_back({i, m - 1}); }
    if (!own.empty()) { const auto had = in; const auto was = side; for (const auto& x : own) { in[x.first] = 1; side[(size_t)uf.find((int)x.first)] = x.second; } if (go(false)) return true; in = had; side = was; } }
  if (!hollow || (lastly && apart)) return false;
  // a hollow edge that ends where one of a pair does (the corner of a tube)
  std::set<int> tip; for (size_t i = 0; i < n; ++i) if (in[i]) for (int e : chain[i]) for (int v : {A.e[(size_t)e].v0, A.e[(size_t)e].v1}) tip.insert(v); bool meet = false; for (size_t i = 0; i < n; ++i) if (E[(size_t)picks[i].edge].kind < 0) for (int e : chain[i]) meet = meet || tip.count(A.e[(size_t)e].v0) || tip.count(A.e[(size_t)e].v1);
  return (meet || !lastly) && go(true); }

}  // namespace ffil
}  // namespace fb
