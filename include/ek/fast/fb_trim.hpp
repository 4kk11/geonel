// fast/fb_trim.hpp — a sheet, or the skin of a solid, cut by sheets and solids (Rhino: Split, Trim, SplitFace for surfaces).
//
//   cutSheet(A, cutters, options) -> SheetCut     A with its faces divided along the curves where the cutters go through it. Nothing is taken away and nothing
//                                                 comes apart yet: s is one sheet, cut[e] marks the edges that lie on a cutter (SplitFace)
//                                                 each of these takes curves that lie on A as well (Drawn)
//   cutByCurves(A, curves, off, options)          the same along curves that lie on A (off: how far they may be from it)
//   piecesOf(SheetCut) -> sheets                  what still hangs together without those edges, each by itself (Split)
//   splitSheet(A, cutters, options)               the two together. FastError "miss" where A stays in one piece
//   pieceAt(pieces, p)                            the one nearest to a point
//   trimSheet(A, cutters, p, options)             A without that one (Trim)
//   splitFace(A, face, cutters, options)          one face divided, the rest as it was (SplitFace). wallThrough(curve, way, box): a curve as a cutter
//   planarBoolean(A, B, op, options)              flat faces of one plane (PlanarUnion, PlanarDifference, PlanarIntersection)
//
// Several cutters: each by itself, then together the curves that end within a face, for they may cut it with one another, or cut a part of it.
//
// Steps 1 - 6 of the Boolean (fb_boolean.hpp): the same intersections and the same way of cutting a face into regions, whatever has a rim. A curve that
// ends within a face cuts nothing there (the cutter does not go through). A cutter that lies flat on a face of A cuts it along its own border.
// An edge of A that runs along a cutter is cut where the cutter passes from the one face to the other, not where it only comes to lie on one of them.
// Looked at in the end: the areas of the parts add up to that of A, every face is sound, no crossing was missed (Job::askAgain).
#pragma once
#include "fb_extrude.hpp"
#include "fb_many.hpp"
#include "fb_split.hpp"

namespace fb {

struct Drawn { std::vector<Path> w; double off = 0; };  // curves that lie on the sheet, and how far they may be from it
struct SheetCut { Solid s; std::vector<char> cut; std::vector<int> from; int cuts = 0; std::vector<Edge> loose; std::vector<double> area; };  // from: the face of A each face is a part of. cuts: how many edges are marked. loose: curves that end within a face and cut nothing. area: of the faces that were measured (below 0: not)

namespace ftrim {

struct Job : fsplit::Job {
  // does the cutter pass between the two faces of an edge of A along this piece
  bool between(int i) {
    const fbool::Piece& p = pc[(size_t)i]; const int f1 = ef[0][(size_t)p.edge][0], f2 = ef[0][(size_t)p.edge][1]; if (f1 < 0 || f2 < 0) return false; if (f1 == f2) return true; P3 t; const P3 x = p.c->eval(p.t0 + 0.47 * (p.t1 - p.t0), &t); t = unit(t);
    auto into = [&](int f) { bool rv = false; for (const Ring& q : S[0]->f[(size_t)f].rings) for (const Half& h : q.h) if (h.e == p.edge) rv = h.rev; return unit(cross(outward(0, f, x), t * (rv ? -1.0 : 1.0))); }; const P3 d1 = into(f1), d2 = into(f2), ex = d1, ey = cross(t, d1); auto ang = [&](const P3& d) { double a = std::atan2(dot(d, ey), dot(d, ex)); if (a < 0) a += TWO_PI; return a; }; const double w = ang(d2); bool in = false, out = false, ends = true, on1 = false, on2 = false;  // ends: the cutter does not go on beyond the edge
    auto say = [&](const P3& d) { const double a = ang(d), e = 1e-3; if (a < e || a > TWO_PI - e) { on1 = true; return; } if (std::fabs(a - w) < e) { on2 = true; return; } (a < w ? in : out) = true; };
    for (int k : conOf[(size_t)i]) { const fbool::Contact& c = con[(size_t)k]; if (c.side != 1) continue; const P3 n = outward(1, c.face, x); if (!c.rim) { ends = false; const P3 d = unit(cross(n, t)); say(d); say(d * -1); continue; } bool rv = false; P3 h; const Edge& G = E(1, c.edge); G.c.eval(closestOnCurve(G.c, G.t0, G.t1, x), &h); for (const Ring& q : S[1]->f[(size_t)c.face].rings) for (const Half& y : q.h) if (y.e == c.edge) rv = y.rev; say(unit(cross(n, unit(h) * (rv ? -1.0 : 1.0)))); }
    if (on1 != on2) return true;  // (it lies in one of the two faces: that one comes off along the edge, wherever else the cutter goes. As Rhino 8 does)
    return ends ? in != out : in && out; }

  // the faces of A as they were cut, one sheet; true: something was. printed: every curve of the second counts as a cut, also where it runs along an edge (FacePrint)
  bool assembled(const Solid& A, const std::vector<char>& was, SheetCut& R, bool printed) {
    R = SheetCut(); Solid& T = R.s; T.tol = tol; T.unit = A.unit; T.unitInMetres = A.unitInMetres; std::vector<int> vi(V.size(), -1), ei(pc.size(), -1), n(pc.size(), 0); auto vtx = [&](int v) { v = root(v); if (vi[(size_t)v] < 0) { vi[(size_t)v] = (int)T.v.size(); T.v.push_back({V[(size_t)v].p, V[(size_t)v].tol}); } return vi[(size_t)v]; }; std::vector<char> look, mark(pc.size(), 0); double a0 = 0, a1 = 0; bool any = false; if (printed) for (const auto& l : pieces[1]) for (const fbool::Dart& d : l) mark[(size_t)d.pc] = 1;
    for (fbool::Region& G : reg) { if (G.side) continue; const Face& O = A.f[(size_t)G.face]; Face F; F.s = O.s; F.flip = O.flip;
      for (const auto& l : G.loops) { Ring q; for (const fbool::Dart& d : l) { int& e = ei[(size_t)d.pc]; if (e < 0) { Edge x = edgeOf(d.pc, G.original); x.v0 = vtx(x.v0); x.v1 = vtx(x.v1); for (int k = 0; k < 2; ++k) { Vertex& w = T.v[(size_t)(k ? x.v1 : x.v0)]; w.tol = std::max(w.tol, dist(w.p, x.c.eval(k ? x.t1 : x.t0))); } e = (int)T.e.size(); T.e.push_back(std::move(x)); const fbool::Piece& p = pc[(size_t)d.pc]; const bool old = p.side == 0 && was[(size_t)p.edge], inner = p.side == 0 && (ef[0][(size_t)p.edge][1] >= 0), c = p.side != 0 || old || (mark[(size_t)d.pc] && inner) || (!printed && p.touch && between(d.pc)); R.cut.push_back(c); any = any || (c && !old); } ++n[(size_t)d.pc]; q.h.push_back({e, d.rev}); } F.rings.push_back(std::move(q)); }
      for (int p : G.poles) { Ring q; q.pole = vtx(p); F.rings.push_back(q); } T.f.push_back(std::move(F)); R.from.push_back(G.face); look.push_back(!G.original); }
    for (size_t i = 0; i < pc.size(); ++i) if (n[i] > 2) throw FastError("near", "a piece of the result has " + std::to_string(n[i]) + " faces"); else if (n[i] == 1 && pc[i].side != 0) throw FastError("near", "a cut has a face on one side only");
    for (size_t f = 0; f < whole.size(); ++f) for (int i : whole[f]) if (!n[(size_t)i]) { Edge x = edgeOf(i, false); x.v0 = x.v1 = -1; R.loose.push_back(std::move(x)); }
    if (!any) return false; if (opt.check) { std::string why; CheckOptions o; o.sheet = true; o.faces = &look; if (!fastCheck(T, &why, o)) throw FastError("check", why); }
    // the areas of the faces that were cut against what they were
    { const double size = fcap::sizeOf(A); const P3 c = V[0].p; std::vector<char> hit(A.f.size(), 0); R.area.assign(T.f.size(), -1); for (size_t f = 0; f < T.f.size(); ++f) if (!look[f] && areas && (size_t)R.from[f] < areas->size()) R.area[f] = (*areas)[(size_t)R.from[f]]; for (size_t f = 0; f < T.f.size(); ++f) if (look[f]) { hit[(size_t)R.from[f]] = 1; const auto m = fvol::measureFace(T, T.f[f], c, size, true); if (!m.ok) throw FastError("check", std::string("a part cannot be measured: ") + m.why); a1 += m.area; R.area[f] = m.area; } for (size_t f = 0; f < A.f.size(); ++f) if (hit[f]) { if (areas && f < areas->size() && (*areas)[f] >= 0) { a0 += (*areas)[f]; continue; } const auto m = fvol::measureFace(A, A.f[f], c, size, true); if (!m.ok) throw FastError("input", std::string("a face cannot be measured: ") + m.why); a0 += m.area; } if (!(std::fabs(a1 - a0) <= 1e-5 * a0)) throw FastError("check", "the areas of the parts do not add up to the face"); }
    return true; }
  const std::vector<double>* areas = nullptr;  // of the faces of A, as far as they were measured when they were cut out (below 0: not yet): a sheet is cut by one cutter after the other
  std::vector<std::vector<int>> whole;  // of every face of A: the curves in it, those too that end within it

  bool run(const Solid& A, const std::vector<char>& was, const Solid& B, SheetCut& R) {
    S[0] = &A; S[1] = &B; open = openA = true; op = Op::Intersection; tol = opt.tol > 0 ? opt.tol : std::max(A.tol, B.tol); boxes(); if (!(tol > 0)) tol = 1e-6 * fcap::sizeOf(A);
    if (!pairUp()) return false; vertices(); if (lean) { bool any = false; for (int s = 0; s < 2; ++s) for (int e : candE[s]) if (te[s][(size_t)e] > 2 * tol) any = true; if (!any) throw FastError("near", "no loose edges"); }
    edgesFaces(); edgePieces(); sections(); pierced(); whole = extra[0]; splitFaces(); state.assign(reg.size(), 0); seen.assign(A.f.size(), 0); extra[0] = whole; askAgain();  // (a curve that ends within a face is dropped from it, and known all the same)
    return assembled(A, was, R, false); }

  // curves that lie on A (C: edges and vertices, no face) in the place of the second
  bool print(const Solid& A, const std::vector<char>& was, const Solid& C, SheetCut& R) {
    S[0] = &A; S[1] = &C; open = openA = true; op = Op::Intersection; tol = opt.tol > 0 ? opt.tol : std::max(A.tol, C.tol); Solid none; S[1] = &none; boxes(); S[1] = &C; if (!(tol > 0)) tol = 1e-6 * fcap::sizeOf(A);
    eb[1].clear(); Box all; for (const Edge& e : C.e) { eb[1].push_back(edgeBox(e)); all.add(eb[1].back().lo); all.add(eb[1].back().hi); } ef[1].assign(C.e.size(), {-1, -1}); fbx[1].clear(); all.grow(2 * tol);
    for (int s = 0; s < 2; ++s) { const size_t nf = s ? 0 : A.f.size(), ne = S[s]->e.size(); cand[s].assign(nf, 0); ctx[s].resize(nf); mate[s].resize(nf); flush[s].resize(nf); faceV[s].resize(nf); extra[s].resize(nf); cuts[s].resize(ne); edgeOn[s].resize(ne); pieces[s].resize(ne); } bool any = false; for (size_t f = 0; f < A.f.size(); ++f) { fbx[0][f] = faceBox(A, (int)f, &eb[0]); fbx[0][f].grow(1.5 * tol); if (fbx[0][f].meets(all)) cand[0][f] = 1, any = true; } if (!any) return false;
    vertices(); for (int e = 0; e < (int)C.e.size(); ++e) candE[1].push_back(e); std::vector<Box> vb(V.size()); for (size_t v = 0; v < V.size(); ++v) { vb[v].add(V[v].p); vb[v].grow(tol + V[v].tol); } std::vector<int> mine, his; for (int v = 0; v < (int)C.v.size(); ++v) mine.push_back(base[1] + v); { std::vector<char> had(A.v.size(), 0); for (int e : candE[0]) for (int v : {A.e[(size_t)e].v0, A.e[(size_t)e].v1}) if (!had[(size_t)v]) { had[(size_t)v] = 1; his.push_back(v); } for (size_t f = 0; f < A.f.size(); ++f) if (cand[0][f]) for (const Ring& q : A.f[f].rings) if (q.pole >= 0 && !had[(size_t)q.pole]) { had[(size_t)q.pole] = 1; his.push_back(q.pole); } }  // (the apex of a cone is a corner of no edge, and a curve may end in it)
    for (const auto& m : meeting(his, vb, mine, vb)) if (dist(V[(size_t)m.first].p, V[(size_t)m.second].p) <= vt(m.first, m.second)) unite(m.first, m.second);
    auto onEdges = [&](const std::vector<int>& vs, int o) { for (const auto& m : meeting(vs, vb, candE[o], eb[o])) { const Edge& q = E(o, m.second); const int v = m.first; if (root(v) == root(end0(o, m.second)) || root(v) == root(end1(o, m.second))) continue; double d; const double t = closestOnCurve(q.c, q.t0, q.t1, V[(size_t)v].p, &d); if (d > std::max({1.5 * tol, te[o][(size_t)m.second], V[(size_t)v].tol})) continue; cut(o, m.second, t, q.c.eval(t), v); } }; onEdges(his, 1); onEdges(mine, 0);
    std::vector<int> fo; for (int f = 0; f < (int)A.f.size(); ++f) if (cand[0][(size_t)f]) fo.push_back(f); for (const auto& m : meeting(mine, vb, fo, fbx[0])) { const int v = m.first, f = m.second; if (has(V[(size_t)root(v)].on[0], f)) continue; const P3& p = V[(size_t)v].p; const double lim = std::max(tol, V[(size_t)v].tol); if (offFace(0, f, p) > lim) continue; Domain::Hit h; const int w = face(0, f).D.where(p, tol, &h); if (w < 0) continue; if (w == 0 && h.arc >= 0) cut(0, face(0, f).D.arcs[(size_t)h.arc].id, h.t, p, v); flag(v, 0, f); }
    edgesFaces(); edgePieces();
    // (a piece whose middle comes within the tolerance of the border, but that is none of it: in the face where the rest of it is)
    for (size_t e = 0; e < C.e.size(); ++e) for (const fbool::Dart& d : pieces[1][e]) { const fbool::Piece p = pc[(size_t)d.pc]; if (p.side != 1) continue; bool had = false; for (int k : conOf[(size_t)d.pc]) had = had || con[(size_t)k].side == 0; if (had) continue; for (int f : V[(size_t)root(p.v0)].on[0]) { if (!has(V[(size_t)root(p.v1)].on[0], f)) continue; int in = 0, out = 0; for (double k : {0.07, 0.2, 0.35, 0.5, 0.65, 0.8, 0.93}) { const P3 x = mid(p, k); const int w = offFace(0, f, x) > std::max(1.5 * tol, p.tol) ? -1 : face(0, f).D.where(x, 0.2 * tol); in += w > 0; out += w < 0; } if (in && !out) { addContact(d.pc, 0, f, false, -1); extra[0][(size_t)f].push_back(d.pc); } } }
    whole = extra[0]; splitFaces(); return assembled(A, was, R, true); } };

// one connected cutter, with the other tolerances where it is refused (as fsplit::once)
inline void once(SheetCut& c, const Solid& B, const Options& opt) {
  double tol = 0; auto go = [&](double k, int lean) { Job j; j.opt = opt; j.lean = lean; j.areas = &c.area; if (tol > 0) j.opt.tol = tol * k; SheetCut r; bool did; try { did = j.run(c.s, c.cut, B, r); }  catch (...) { if (!(tol > 0)) tol = j.tol; throw; } std::vector<Edge> l = std::move(c.loose); for (Edge& e : r.loose) l.push_back(std::move(e)); if (did) { r.s.tol = std::max(r.s.tol, tol); for (int& f : r.from) f = c.from[(size_t)f]; c = std::move(r); } c.loose = std::move(l); };
  try { go(1, 0); return; } catch (const FastError& e) { if (opt.retry && tol > 0 && e.kind != "input" && e.kind != "budget") { for (double k : {0.23, 4.3}) try { go(k, 0); return; } catch (const FastError&) {} for (int l : {1, 2}) try { go(1, l); return; } catch (const FastError&) {} } throw; } }

// curves as edges that meet in vertices of their own: cut where they cross one another, ends nearer than tol one vertex. Two that run along one another: the parts they share once
inline Solid netOf(const std::vector<Edge>& in, double tol) {
  // (one that comes back to itself: in pieces, so that they are asked about each other)
  std::vector<Edge> cutUp; for (const Edge& e : in) { if (!(e.t1 > e.t0)) throw FastError("input", "a curve of no range"); Samples q; if (e.c.kind != Curve::Line && e.c.kind != Curve::Circle && e.c.kind != Curve::Ellipse) sampleCurve(e.c, e.t0, e.t1, std::max(tol, 1e-3 * edgeBox(e).size()), q); const size_t m = q.p.size(); const bool shut = m > 1 && dist(q.p[0], q.p[m - 1]) <= 2 * tol; double L = 0; for (size_t i = 0; i + 1 < m; ++i) L = std::max(L, dist(q.p[i], q.p[i + 1])); bool back = false; const double reach = 2e-3 * (m ? edgeBox(e).size() : 0) + 2 * tol;
    for (size_t i = 0; i + 1 < m && !back; ++i) for (size_t k = i + 2; k + 1 < m && !back; ++k) { if (shut && i == 0 && k + 2 == m) continue; const P3 u = q.p[i + 1] - q.p[i], w = q.p[k + 1] - q.p[k], d = q.p[i] - q.p[k]; const double A = dot(u, u), B = dot(u, w), D = dot(w, w), F = dot(u, d), G = dot(w, d), K = A * D - B * B; if (!(K > 1e-9 * A * D)) continue; const double x = (B * G - D * F) / K, y = (A * G - B * F) / K; back = x > -0.05 && x < 1.05 && y > -0.05 && y < 1.05 && dist(q.p[i] + u * x, q.p[k] + w * y) <= reach; }
    if (!back) { cutUp.push_back(e); continue; } const size_t parts = std::min<size_t>(24, (m - 1) / 2 + 1); for (size_t i = 0; i < parts; ++i) { Edge x = e; x.t0 = q.t[i * (m - 1) / parts]; x.t1 = q.t[(i + 1) * (m - 1) / parts]; cutUp.push_back(std::move(x)); } }
  Solid C; C.tol = tol; for (Edge e : cutUp) { const P3 a = e.c.eval(e.t0), b = e.c.eval(e.t1); const bool shut = dist(a, b) <= tol && !ftidy::shorter(e, 4 * tol); e.v0 = (int)C.v.size(); C.v.push_back({a, e.tol}); if (shut) e.v1 = e.v0; else { e.v1 = (int)C.v.size(); C.v.push_back({b, e.tol}); } C.e.push_back(std::move(e)); }
  const size_t n = C.e.size(); std::vector<std::vector<double>> at(n); fbool::Job j; j.op = Op::Union; j.S[0] = j.S[1] = &C; j.tol = tol; for (int s = 0; s < 2; ++s) for (const Edge& e : C.e) { j.eb[s].push_back(edgeBox(e)); j.te[s].push_back(std::max(tol, e.tol)); }
  auto put = [&](size_t e, double t) { const Edge& E = C.e[e]; const P3 p = E.c.eval(t); if (dist(p, E.c.eval(E.t0)) <= 2 * tol || dist(p, E.c.eval(E.t1)) <= 2 * tol) return; for (double x : at[e]) if (dist(p, E.c.eval(x)) <= 2 * tol) return; at[e].push_back(t); };
  for (size_t a = 0; a < n; ++a) for (size_t b = a + 1; b < n; ++b) { if (!j.closeBy((int)a, (int)b)) continue; j.poly(0, (int)a); j.poly(1, (int)b); for (const auto& x : j.places((int)a, (int)b)) { put(a, x.first); put(b, x.second); }
      for (int k = 0; k < 2; ++k) { const size_t x = k ? b : a, y = k ? a : b; const Edge &X = C.e[x], &Y = C.e[y]; for (double t : {X.t0, X.t1}) { double d; const double s = closestOnCurve(Y.c, Y.t0, Y.t1, X.c.eval(t), &d); if (d <= std::max({tol, X.tol, Y.tol})) put(y, s); } } }
  std::vector<Edge> l; for (size_t e = 0; e < n; ++e) { std::vector<double> t = at[e]; t.push_back(C.e[e].t0); t.push_back(C.e[e].t1); std::sort(t.begin(), t.end()); for (size_t i = 0; i + 1 < t.size(); ++i) { Edge x = C.e[e]; x.t0 = t[i]; x.t1 = t[i + 1]; l.push_back(std::move(x)); } }
  Solid N; N.tol = tol; auto vertex = [&](const P3& p, double w) { for (size_t i = 0; i < N.v.size(); ++i) if (dist(N.v[i].p, p) <= 2 * tol + N.v[i].tol + w) { N.v[i].tol = std::max(N.v[i].tol, dist(N.v[i].p, p)); return (int)i; } N.v.push_back({p, w}); return (int)N.v.size() - 1; };
  for (Edge& e : l) { e.v0 = vertex(e.c.eval(e.t0), e.tol > tol ? e.tol : 0); e.v1 = vertex(e.c.eval(e.t1), e.tol > tol ? e.tol : 0); if (e.v0 == e.v1 && ftidy::shorter(e, 6 * tol)) continue; bool twin = false; for (const Edge& o : N.e) { if (!((o.v0 == e.v0 && o.v1 == e.v1) || (o.v0 == e.v1 && o.v1 == e.v0))) continue; bool on = true; for (double k : {0.23, 0.5, 0.8}) { double d; closestOnCurve(o.c, o.t0, o.t1, ftidy::along(e, k), &d); on = on && d <= 2 * std::max({tol, e.tol, o.tol}); } twin = twin || on; } if (!twin) N.e.push_back(std::move(e)); }
  return N; }

// curves that lie on the sheet cut it (all at once: they may end on one another)
inline void print(SheetCut& c, const std::vector<Edge>& curves, const Options& opt) {
  double tol = opt.tol > 0 ? opt.tol : c.s.tol > 0 ? c.s.tol : 1e-6 * fcap::sizeOf(c.s); auto go = [&](double k) { Job j; j.opt = opt; j.areas = &c.area; j.opt.tol = tol * k; const Solid C = netOf(curves, j.opt.tol); SheetCut r; const bool did = j.print(c.s, c.cut, C, r); std::vector<Edge> l = std::move(r.loose); if (did) { r.s.tol = std::max(r.s.tol, tol); for (int& f : r.from) f = c.from[(size_t)f]; c = std::move(r); } c.loose = std::move(l); };
  try { go(1); } catch (const FastError& e) { if (!opt.retry || e.kind == "input" || e.kind == "budget") throw; for (double k : {0.23, 4.3}) try { go(k); return; } catch (const FastError&) {} throw; } }

}  // namespace ftrim

inline SheetCut cutSheet(const Solid& A, const std::vector<Solid>& cutters, const Options& opt = {}, const Drawn& drawn = {}) {
  if (A.f.empty()) throw FastError("input", "there is no face"); SheetCut c; c.s = A; c.cut.assign(A.e.size(), 0); for (size_t f = 0; f < A.f.size(); ++f) c.from.push_back((int)f);
  size_t ends = 0; for (const Solid& B : cutters) for (const Solid& q : fsplit::pieces(B)) { if (q.f.empty()) continue; ftrim::once(c, q, opt); ++ends; }
  std::vector<Edge> more; for (const Path& p : drawn.w) for (const Strand& s : p) { Edge e; e.c = s.c; e.t0 = s.t0; e.t1 = s.t1; e.tol = drawn.off; more.push_back(std::move(e)); }
  if ((ends > 1 && !c.loose.empty()) || !more.empty()) { more.insert(more.end(), c.loose.begin(), c.loose.end()); ftrim::print(c, more, opt); }  // (a curve that ends within a face may still go through a part of it that another cutter has made)
  c.cuts = 0; for (char x : c.cut) c.cuts += x; return c; }

// A with its faces divided along curves that lie on them (within the tolerance their edges say): what ends within a face cuts nothing, unless curves meet there
inline SheetCut cutByCurves(const Solid& A, const std::vector<Path>& curves, double off = 0, const Options& opt = {}) {
  if (A.f.empty()) throw FastError("input", "there is no face"); SheetCut c; c.s = A; c.cut.assign(A.e.size(), 0); for (size_t f = 0; f < A.f.size(); ++f) c.from.push_back((int)f); std::vector<Edge> l; for (const Path& p : curves) for (const Strand& s : p) { Edge e; e.c = s.c; e.t0 = s.t0; e.t1 = s.t1; e.tol = off; l.push_back(std::move(e)); } if (l.empty()) throw FastError("input", "no curve is given"); ftrim::print(c, l, opt); for (char x : c.cut) c.cuts += x; return c; }

inline std::vector<Solid> piecesOf(const SheetCut& c, std::vector<std::vector<int>>* faces = nullptr) {  // faces: of every piece, which of c.s
  const Solid& S = c.s; std::vector<int> g(S.f.size()), first(S.e.size(), -1); std::iota(g.begin(), g.end(), 0); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) { if (c.cut[(size_t)h.e]) continue; int& x = first[(size_t)h.e]; if (x < 0) x = (int)f; else g[(size_t)ftidy::rootOf(g, (int)f)] = ftidy::rootOf(g, x); }
  std::map<int, std::vector<int>> l; for (size_t f = 0; f < g.size(); ++f) l[ftidy::rootOf(g, (int)f)].push_back((int)f); std::vector<Solid> out; if (faces) faces->clear();
  // (of each only what is its own is copied: a sheet cut into a thousand pieces was copied whole a thousand times)
  Solid bare; bare.tol = S.tol; bare.unit = S.unit; bare.unitInMetres = S.unitInMetres; std::vector<int> ne(S.e.size(), -1), nv(S.v.size(), -1), ue, uv; for (const auto& k : l) { Solid T = bare; ue.clear(); uv.clear(); auto once = [](std::vector<int>& n, std::vector<int>& u, int i) { if (n[(size_t)i] < 0) { n[(size_t)i] = 0; u.push_back(i); } };
    for (int f : k.second) { T.f.push_back(S.f[(size_t)f]); for (const Ring& r : T.f.back().rings) { if (r.pole >= 0) once(nv, uv, r.pole); for (const Half& h : r.h) once(ne, ue, h.e); } } for (int e : ue) { once(nv, uv, S.e[(size_t)e].v0); once(nv, uv, S.e[(size_t)e].v1); }
    std::sort(ue.begin(), ue.end()); std::sort(uv.begin(), uv.end()); for (int v : uv) { nv[(size_t)v] = (int)T.v.size(); T.v.push_back(S.v[(size_t)v]); } for (int e : ue) { ne[(size_t)e] = (int)T.e.size(); T.e.push_back(S.e[(size_t)e]); Edge& x = T.e.back(); x.v0 = nv[(size_t)x.v0]; x.v1 = nv[(size_t)x.v1]; }
    for (Face& f : T.f) for (Ring& r : f.rings) { if (r.pole >= 0) r.pole = nv[(size_t)r.pole]; for (Half& h : r.h) h.e = ne[(size_t)h.e]; } for (int e : ue) ne[(size_t)e] = -1; for (int v : uv) nv[(size_t)v] = -1;
    out.push_back(std::move(T)); if (faces) faces->push_back(k.second); } return out; }

inline std::vector<Solid> splitSheet(const Solid& A, const std::vector<Solid>& cutters, const Options& opt = {}, const Drawn& drawn = {}) { const SheetCut c = cutSheet(A, cutters, opt, drawn); std::vector<Solid> p = piecesOf(c); if (p.size() <= fsplit::pieces(A).size()) throw FastError("miss", "nothing is cut through"); return p; }

inline double farFrom(const Solid& S, const P3& p) {  // how far a point is from the faces
  double best = 1e300; for (size_t f = 0; f < S.f.size(); ++f) { const Face& F = S.f[f]; const UV q = F.s.nearest(p); const P3 x = F.s.eval(q.u, q.v); const double d = dist(x, p); if (d >= best) continue; if (faceDomain(S, (int)f).where(x, S.tol) >= 0) { best = d; continue; } for (const Ring& r : F.rings) for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; double w; closestOnCurve(e.c, e.t0, e.t1, p, &w); best = std::min(best, w); } } return best; }
inline size_t pieceAt(const std::vector<Solid>& pieces, const P3& p) { size_t k = 0; double best = 1e300; for (size_t i = 0; i < pieces.size(); ++i) { const double d = farFrom(pieces[i], p); if (d < best) { best = d; k = i; } } return k; }

// what Trim leaves: A without the part nearest to p, of all those the cutters make. Faces that were divided for nothing are whole again; what does not hang together any more: one sheet each
inline std::vector<Solid> trimSheet(const Solid& A, const std::vector<Solid>& cutters, const P3& p, const Options& opt = {}, const Drawn& drawn = {}) {
  const SheetCut c = cutSheet(A, cutters, opt, drawn); std::vector<std::vector<int>> of; const std::vector<Solid> P = piecesOf(c, &of); if (P.size() <= fsplit::pieces(A).size()) throw FastError("miss", "nothing is cut through"); const size_t k = pieceAt(P, p); std::vector<char> gone(c.s.f.size(), 0); for (int f : of[k]) gone[(size_t)f] = 1;
  Solid R = c.s; std::vector<int> from; std::vector<Face> l; for (size_t f = 0; f < R.f.size(); ++f) if (!gone[f]) { l.push_back(R.f[f]); from.push_back(c.from[f]); } R.f = std::move(l); ftidy::compact(R); if (R.f.empty()) throw FastError("empty", "nothing is left"); mergeFaces(R, R.tol, false, nullptr, nullptr, &from); return fsplit::pieces(R); }

// a wall through a curve along `way`, as far as the box reaches: what a curve cuts with
inline Solid wallThrough(const Path& curve, const P3& way, const Box& b) {
  const P3 w = unit(way); double lo = 1e300, hi = -1e300, a = 1e300, z = -1e300; for (int i = 0; i < 8; ++i) { const double d = dot(P3{i & 1 ? b.hi.x : b.lo.x, i & 2 ? b.hi.y : b.lo.y, i & 4 ? b.hi.z : b.lo.z}, w); lo = std::min(lo, d); hi = std::max(hi, d); }
  const Box q = wireBox(curve); for (const Strand& s : curve) for (int i = 0; i <= 32; ++i) { const double d = dot(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 32), w); a = std::min(a, d); z = std::max(z, d); } const double m = 0.05 * std::max(b.size(), q.size()) + (z - a); ExtrudeOptions o; o.lids = false; Frame f; f.o = w * (lo - m - a); return extrudeCurves({movedWire(curve, f)}, linePath({{0, 0, 0}, w * (hi - lo + 2 * m + (z - a))}), o)[0]; }

// one face of a sheet or a solid divided by cutters; the others only get the corners in their edges. It hangs together as before (SplitFace)
inline Solid splitFace(const Solid& A, int face, const std::vector<Solid>& cutters, const Options& opt = {}) {
  if (face < 0 || face >= (int)A.f.size()) throw FastError("input", "no such face"); Solid F = A; F.f = {A.f[(size_t)face]}; ftidy::compact(F); const SheetCut c = cutSheet(F, cutters, opt); std::vector<Path> l; double off = 0; for (size_t e = 0; e < c.cut.size(); ++e) if (c.cut[e]) { l.push_back({strandOf(c.s.e[e])}); off = std::max(off, c.s.e[e].tol); } if (c.s.f.size() < 2 || l.empty()) throw FastError("miss", "the face is not cut through"); const SheetCut r = cutByCurves(A, l, off, opt); if (r.s.f.size() != A.f.size() + c.s.f.size() - 1) throw FastError("near", "the cuts of the face are not those of the whole"); return r.s; }

// one face divided along curves that lie on it (Drawn; a curve beside a bent face: pullWire, fb_pull.hpp)
inline Solid splitFace(const Solid& A, int face, const Drawn& d, const Options& opt = {}) { if (face < 0 || face >= (int)A.f.size()) throw FastError("input", "no such face"); if (d.w.empty()) throw FastError("miss", "nothing lies on the face"); const SheetCut r = cutByCurves(A, d.w, d.off, opt); int n = 0; for (int f : r.from) n += f == face; if (n < 2) throw FastError("miss", "the face is not cut through"); if (r.s.f.size() != A.f.size() + (size_t)n - 1) throw FastError("near", "the curves cut other faces too"); return r.s; }

// flat faces of one plane put together: by slabs that stand on them (PlanarUnion, PlanarDifference, PlanarIntersection)
inline std::vector<Solid> planarBoolean(const std::vector<Solid>& A, const std::vector<Solid>& B, Op op, const Options& opt = {}) {
  if (A.empty() || (op == Op::Difference && B.empty()) || A.size() + B.size() < 2) throw FastError("input", "two flat faces are expected"); double size = 0; Box b; for (const auto* l : {&A, &B}) for (const Solid& s : *l) { if (s.f.empty()) throw FastError("input", "there is no face"); const Box q = fvol::edgeBox(s); b.add(q.lo); b.add(q.hi); } size = b.size(); const Face& F0 = A[0].f[0]; if (F0.s.kind != Surf::Plane) throw FastError("flat", "a face is not flat"); const P3 n = F0.s.f.z * (F0.flip ? -1 : 1), o = F0.s.f.o; const double tol = opt.tol > 0 ? opt.tol : 1e-6 * size;
  auto slabs = [&](const std::vector<Solid>& l) { std::vector<Solid> r; for (const Solid& s : l) { for (const Face& f : s.f) { if (f.s.kind != Surf::Plane) throw FastError("flat", "a face is not flat"); if (norm(cross(f.s.f.z, n)) * size > tol || std::fabs(dot(f.s.f.o - o, n)) > tol) throw FastError("flat", "the faces do not lie in one plane"); } for (const Solid& p : fsplit::pieces(s)) r.push_back(extrudeSheet(p, linePath({{0, 0, 0}, n * (0.3 * size)}))); } return r; };
  ManyOptions m; m.bo = opt; m.bo.merge = 1; std::vector<Solid> a = slabs(A), t = slabs(B); std::vector<Solid> r; if (op == Op::Difference) { for (const Solid& s : a) for (Solid& q : subtractMany(s, t, m).s) r.push_back(std::move(q)); } else { a.insert(a.end(), t.begin(), t.end()); r = (op == Op::Union ? uniteMany(a, m) : commonMany(a, m)).s; }
  std::vector<Solid> out; for (Solid& s : r) { std::vector<Face> l; for (const Face& f : s.f) if (f.s.kind == Surf::Plane && dot(f.s.f.z * (f.flip ? -1 : 1), n) < -1 + 1e-9 && std::fabs(dot(f.s.f.o - o, n)) <= 2 * tol) { l.push_back(f); fcap::turn(l.back()); } s.f = std::move(l); ftidy::compact(s); if (s.f.empty()) continue; for (Solid& q : fsplit::pieces(s)) out.push_back(std::move(q)); } if (out.empty()) throw FastError("empty", "nothing is left"); return out; }

}  // namespace fb
