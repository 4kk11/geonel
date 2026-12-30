// fast/fb_split.hpp — a solid cut by a sheet: faces that need not close (Rhino: BooleanSplit, and BooleanDifference with an open surface).
//
//   std::vector<SplitPart> fastSplit(A, sheet, options)     all the closed solids into which the sheet cuts A. FastError where it is not solved.
//
// SplitPart::side: +1 the part lies on the side to which the normals of the sheet (with Face::flip) point, -1 on the other,
// 0 it has both sides of the sheet on its border, or none. A face of A that lies on the sheet counts as well.
// A sheet that does not cut A: A itself, one part, though it may be several lumps. Else every lump is a part, with its voids.
//
// The steps are those of the Boolean (fb_boolean.hpp, 1 - 7), the sheet as the second solid with edges of one face, its rim.
// Then other than there:
//   all regions of A are kept; of the sheet those inside A, each twice, back to back
//   round every piece the sides of the faces are ordered by angle, and two sides with material of A between them are joined there
//   what hangs together is a shell; a shell that looks inward is a void of the least solid round it
// A piece of the rim inside A: FastError "open". So is a sheet that both sides of are joined round its rim (a ring cut once).
// Parts of the sheet that do not hang together cut one after the other: they may cross, and one may end on another.
#pragma once
#include "fb_boolean.hpp"
#include "fb_volume.hpp"

namespace fb {

struct SplitPart { Solid s; int side = 0; };

namespace fsplit {

constexpr int NEG = 1, POS = 2;                             // which sides of the sheet a face lies on (bits)
struct Tagged { Solid s; std::vector<int> tag; };           // tag: of every face

struct Job : fbool::Job {
  std::vector<int> seen;                                    // the marks of the faces of A

  struct Use { int reg, loop, pos; bool rev, sheet; double a = 0; };
  // the direction in which the face goes away from the piece, as an angle round it; rho > 0: of the point of the face so far away
  double angle(const Use& u, const P3& x, const P3& ex, const P3& ey, const P3& t, double rho) {
    const fbool::Region& R = reg[(size_t)u.reg]; const Surf& s = S[R.side]->f[(size_t)R.face].s; P3 d = unit(cross(outward(R.side, R.face, x), t * (u.rev ? -1.0 : 1.0)));
    if (rho > 0) { const UV h = s.nearest(x), q = s.nearest(x + d * rho, &h); const P3 y = s.eval(q.u, q.v) - x; d = unit(y - t * dot(y, t)); } return std::atan2(dot(d, ey), dot(d, ex)); }
  void order(std::vector<Use>& l, const fbool::Piece& p) {
    P3 t; const P3 x = p.c->eval(p.t0 + 0.47 * (p.t1 - p.t0), &t); t = unit(t); P3 ex = std::fabs(t.x) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0}; ex = unit(ex - t * dot(ex, t)); const P3 ey = cross(t, ex);
    auto gap = [&]() { std::sort(l.begin(), l.end(), [](const Use& a, const Use& b) { return a.a < b.a; }); double g = 1e300; for (size_t i = 0; i < l.size(); ++i) g = std::min(g, i + 1 < l.size() ? l[i + 1].a - l[i].a : l[0].a + TWO_PI - l[i].a); return g; };
    for (Use& u : l) u.a = angle(u, x, ex, ey, t, 0); if (gap() > 0.05) return;
    // one sheet at a small angle to the solid: it is known to run inside, so it stands in the material, whatever the angles say
    if (l.size() == 3) { int up = -1, down = -1, at = -1; for (int i = 0; i < 3; ++i) (l[(size_t)i].sheet ? at : l[(size_t)i].rev ? up : down) = i; if (up >= 0 && down >= 0 && at >= 0) { l = std::vector<Use>{l[(size_t)up], l[(size_t)at], l[(size_t)down]}; return; } }
    double len = 0; for (double k : {0.0, 0.25, 0.75, 1.0}) len = std::max(len, dist(x, p.c->eval(p.t0 + k * (p.t1 - p.t0)))); for (double k : {0.1, 0.3, 0.02}) { for (Use& u : l) u.a = angle(u, x, ex, ey, t, std::max(k * len, 20 * tol)); if (gap() > 1e-3) return; }
    throw FastError("near", "the sheet and a face of the solid run on along one another"); }

  bool speckOf(const fbool::Piece& p) { double len = 0; for (double k : {0.3, 0.6, 1.0}) len = std::max(len, dist(p.c->eval(p.t0), mid(p, k))); return len <= 10 * tol; }

  // A section curve that closes within a face and was missed leaves a part that lies on both sides of the sheet, and the volumes add up
  // all the same (00000200). An edge that goes through is known; so points of every region of A, of its border and from within, are asked
  // on which side of the sheet they lie, and between two that differ the crossing is looked for: it must be a known one
  void askAgain() {
    for (size_t k = 0; k < reg.size(); ++k) { fbool::Region& R = reg[k]; if (R.side != 0 || state[k] == 2 || state[k] == 3) continue; const Surf& a = S[0]->f[(size_t)R.face].s; struct At { UV q; double h = 0; bool in = false; }; std::vector<At> p; const Domain* D = nullptr;
      for (const auto& w : pairs) { if (w.first != R.face) continue; const Surf& g = S[1]->f[(size_t)w.second].s; if (a.kind == Surf::Plane && g.kind == Surf::Plane) continue; const fbool::Ctx& C = face(1, w.second);
        if (!D) { D = &dom(R); UV lo = face(0, R.face).P.lo, hi = face(0, R.face).P.hi; if (!D->loops.empty()) { UV l{1e300, 1e300}, h{-1e300, -1e300}; bool round = false; for (const auto& o : D->loops) { round = round || o.wx || o.wy; const size_t n = o.q.size(), st = std::max<size_t>(1, n / 8); for (size_t i = 0; i < n; ++i) { const UV z = D->uvOf(o.q[i].u, o.q[i].v); l = {std::min(l.u, z.u), std::min(l.v, z.v)}; h = {std::max(h.u, z.u), std::max(h.v, z.v)}; if (i % st == 0 && p.size() < 40) p.push_back({z}); } } if (!round) { lo = l; hi = h; } }
          for (int x = 0; x < 5; ++x) for (int y = 0; y < 5; ++y) { const UV z{lo.u + (0.1 + 0.2 * x) * (hi.u - lo.u), lo.v + (0.1 + 0.2 * y) * (hi.v - lo.v)}; if (D->whereUV(z, a.eval(z.u, z.v), 0) > 0) p.push_back({z}); } }
        UV hint; bool have = false; auto side = [&](const UV& z, bool& in) { const double h = g.side(a.eval(z.u, z.v), have ? &hint : nullptr); if (!have || g.kind != Surf::BSpline) { hint = g.nearest(a.eval(z.u, z.v)); have = true; } in = C.P.holds(hint, 0.02); return h; };
        for (At& x : p) x.h = side(x.q, x.in); int asked = 0; for (size_t i = 0; i < p.size() && asked < 12; ++i) for (size_t j = p.size(); j-- > i + 1 && asked < 12;) { if (!p[i].in || !p[j].in || (p[i].h > 0) == (p[j].h > 0) || std::min(std::fabs(p[i].h), std::fabs(p[j].h)) <= 20 * tol) continue; ++asked;
            const UV A = p[i].q, B = p[j].q; auto on = [&](double t) { return UV{A.u + t * (B.u - A.u), A.v + t * (B.v - A.v)}; }; double t0 = 0, h0 = p[i].h; bool in; for (int z = 1; z <= 16; ++z) { const double t1 = z / 16.0, h1 = side(on(t1), in); if ((h1 > 0) == (h0 > 0)) { t0 = t1; h0 = h1; continue; }
              double x0 = t0, x1 = t1; for (int it = 0; it < 45; ++it) { const double m = 0.5 * (x0 + x1); ((side(on(m), in) > 0) == (h0 > 0) ? x0 : x1) = m; } const UV q = on(x0); const P3 x = a.eval(q.u, q.v); const double h = side(q, in); t0 = t1; h0 = h1; if (std::fabs(h) > tol || dist(g.eval(hint.u, hint.v), x) > tol || D->whereUV(q, x, 20 * tol) <= 0 || C.D.where(x, 20 * tol) <= 0) continue;
              bool known = false; for (int e : extra[0][(size_t)R.face]) if (gapTo(pc[(size_t)e], x) <= 1e3 * tol) { known = true; break; } if (!known) throw FastError("near", "a face of the solid goes through the sheet where no section curve was found"); } } } } }

  Edge edgeOf(int i, bool original) {
    const fbool::Piece& p = pc[(size_t)i]; Edge x; x.c = *p.c; x.t0 = p.t0; x.t1 = p.t1; x.v0 = root(p.v0); x.v1 = root(p.v1); x.tol = p.tol;
    if (p.touch) { for (int k : conOf[(size_t)i]) { const fbool::Contact& c = con[(size_t)k]; for (double z : {0.5, 0.2}) x.tol = std::max(x.tol, offFace(c.side, c.face, mid(p, z))); } if (x.tol > 20 * std::max(tol, p.tol)) throw FastError("near", "an edge is far off its face"); }
    if (p.side >= 0 && p.c->kind != Curve::Line && !original) for (int f : ef[p.side][(size_t)p.edge]) if (f >= 0) for (double z : {0.21, 0.5, 0.83}) x.tol = std::max(x.tol, 1.05 * offFace(p.side, f, mid(p, z))); return x; }

  // false: the sheet does not cut A (`seen` then holds what it touches)
  bool run(const Solid& A, const Solid& sheet, std::vector<Tagged>& out) {
    S[0] = &A; S[1] = &sheet; open = true; op = Op::Intersection; tol = opt.tol > 0 ? opt.tol : std::max(A.tol, sheet.tol); boxes(); if (!(tol > 0)) { Box b; for (const Box& x : eb[0]) { b.add(x.lo); b.add(x.hi); } for (const Face& f : A.f) if (f.rings.empty()) { const Box w = surfBox(f.s); b.add(w.lo); b.add(w.hi); } tol = 1e-6 * b.size(); }
    if (!pairUp()) return false; vertices(); if (lean) { bool any = false; for (int s = 0; s < 2; ++s) for (int e : candE[s]) if (te[s][(size_t)e] > 2 * tol) any = true; if (!any) throw FastError("near", "no loose edges"); }
    edgesFaces(); edgePieces(); sections(); pierced(); splitFaces(); classify(); askAgain();
    const int n = (int)reg.size(); for (int r = 0; r < n; ++r) if (reg[(size_t)r].side == 0 && state[(size_t)r]) seen[(size_t)reg[(size_t)r].face] |= state[(size_t)r] == 2 ? NEG : POS;
    // where a face of A and the sheet cross, both are cut, and the sheet is inside A on one hand and outside on the other: else something was missed
    { std::vector<std::array<int, 4>> k(pc.size(), {0, 0, 0, 0}); for (int r = 0; r < n; ++r) for (const auto& l : reg[(size_t)r].loops) for (const fbool::Dart& d : l) { auto& c = k[(size_t)d.pc]; if (reg[(size_t)r].side == 0) ++c[0]; else ++c[state[(size_t)r] == -1 ? 1 : state[(size_t)r] == 1 ? 2 : 3]; }
      for (size_t i = 0; i < pc.size(); ++i) { const auto& c = k[i]; if (pc[i].side >= 0) continue; const int b = c[1] + c[2] + c[3]; if (c[0] == 2 ? b != 2 || (c[1] != 1 && !c[3]) : b == 2 ? c[1] == 0 : !(c[0] == 0 && b == 0 && speckOf(pc[i]))) throw FastError("near", "a cut of a face of the solid is missing in the sheet"); } }
    std::vector<char> in((size_t)n, 0); bool any = false; for (int r = 0; r < n; ++r) if (reg[(size_t)r].side == 1 && state[(size_t)r] == -1) in[(size_t)r] = 1, any = true; if (!any) return false;
    auto holds = [&](int f, const P3& p) { for (int r = 0; r < n; ++r) if (in[(size_t)r] && reg[(size_t)r].face == f && dom(reg[(size_t)r]).where(p, tol) >= 0) return true; return false; };
    for (const Touch& t : touches) if (holds(t.fb, t.p)) throw FastError("config", "the sheet touches a face of the solid from inside");

    // what runs along every piece, and which side of it is joined with which: node r: a face of A, or the front (its material behind the normal) of the sheet; n + r: the back
    std::vector<std::vector<Use>> use(pc.size()); for (int r = 0; r < n; ++r) { const fbool::Region& R = reg[(size_t)r]; if (R.side == 1 && !in[(size_t)r]) continue; for (size_t i = 0; i < R.loops.size(); ++i) for (size_t j = 0; j < R.loops[i].size(); ++j) use[(size_t)R.loops[i][j].pc].push_back({r, (int)i, (int)j, R.loops[i][j].rev, R.side == 1}); }
    fbool::UF u; u.init(2 * (size_t)n); struct Inst { int pc, node; }; std::vector<Inst> inst; std::vector<std::vector<std::vector<int>>> eid(2 * (size_t)n); for (int r = 0; r < n; ++r) { if (reg[(size_t)r].side == 1 && !in[(size_t)r]) continue; for (int b = 0; b <= reg[(size_t)r].side; ++b) for (const auto& l : reg[(size_t)r].loops) eid[(size_t)(r + b * n)].push_back(std::vector<int>(l.size(), -1)); }
    bool miss = false; for (size_t i = 0; i < pc.size(); ++i) { std::vector<Use>& l = use[i]; if (l.empty()) continue; int a = 0, b = 0; for (const Use& x : l) (x.sheet ? b : a)++;
      if (a == 0 && b == 1) { if (pc[i].side == 1 && ef[1][(size_t)pc[i].edge][1] < 0) throw FastError("open", "the sheet ends inside the solid"); miss = true; continue; } if ((a != 0 && a != 2) || b > 2) throw FastError("near", "a piece of the result has " + std::to_string(a) + " faces of the solid, " + std::to_string(b) + " of the sheet");
      auto join = [&](const Use& x, int nx, const Use& y, int ny) { const int e = (int)inst.size(); inst.push_back({(int)i, nx}); u.join(nx, ny); int &p = eid[(size_t)nx][(size_t)x.loop][(size_t)x.pos], &q = eid[(size_t)ny][(size_t)y.loop][(size_t)y.pos]; if (p >= 0 || q >= 0) throw FastError("near", "a side of a face is joined twice"); p = q = e; };
      if (b == 0) { join(l[0], l[0].reg, l[1], l[1].reg); continue; } if (a > 0) order(l, pc[i]);
      // material of A lies on the falling side of a face that runs with the piece, on the rising side of one that runs against it; the front of the sheet the same, the back the other way
      for (size_t k = 0; k < l.size(); ++k) { const Use &x = l[k], &y = l[(k + 1) % l.size()]; const bool up = x.sheet || x.rev, down = y.sheet || !y.rev; if (up != down) throw FastError("near", "the sheet and the solid do not fit round an edge"); if (up) join(x, x.sheet && !x.rev ? n + x.reg : x.reg, y, y.sheet && y.rev ? n + y.reg : y.reg); } }
    if (miss) throw FastError("near", "a cut of the sheet is missing in a face of the solid");
    for (int r = 0; r < n; ++r) if (in[(size_t)r] && u.find(r) == u.find(n + r)) throw FastError("open", "the sheet does not cut through: both its sides are one part");

    // the shells
    struct Shell { std::vector<int> node; double vol = 0; Box box; int in = -1; bool speck = false; Tagged t; }; std::vector<Shell> sh; std::vector<int> at_(2 * (size_t)n, -1), eSh(inst.size(), -1);
    for (int k = 0; k < 2 * n; ++k) { const int r = k % n; if (reg[(size_t)r].side == 1 ? !in[(size_t)r] : k >= n) continue; int& a = at_[(size_t)u.find(k)]; if (a < 0) { a = (int)sh.size(); sh.push_back({}); } sh[(size_t)a].node.push_back(k); }
    for (size_t i = 0; i < inst.size(); ++i) eSh[i] = at_[(size_t)u.find(inst[i].node)];
    { std::set<std::pair<int, int>> once; for (size_t i = 0; i < inst.size(); ++i) if (!once.insert({inst[i].pc, eSh[i]}).second) throw FastError("config", "a part hangs together along an edge"); }
    std::vector<char> used(V.size(), 0); std::vector<std::vector<char>> look(sh.size());
    for (size_t q = 0; q < sh.size(); ++q) { Shell& H = sh[q]; Solid& R = H.t.s; R.tol = tol; R.unit = A.unit; R.unitInMetres = A.unitInMetres; std::unordered_map<int, int> vi, ei; auto vtx = [&](int v) { v = root(v); used[(size_t)v] = 1; auto it = vi.find(v); if (it != vi.end()) return it->second; R.v.push_back({V[(size_t)v].p, V[(size_t)v].tol}); return vi[v] = (int)R.v.size() - 1; };
      for (int k : H.node) { const fbool::Region& G = reg[(size_t)(k % n)]; const bool back = k >= n; const Face& O = S[G.side]->f[(size_t)G.face]; Face F; F.s = O.s; F.flip = O.flip != back;
        for (size_t i = 0; i < G.loops.size(); ++i) { const auto& l = G.loops[i]; Ring g; for (size_t j = 0; j < l.size(); ++j) { const size_t z = back ? l.size() - 1 - j : j; const int e = eid[(size_t)k][i][z]; if (e < 0) throw FastError("near", "a side of a face is joined to nothing"); auto it = ei.find(e); if (it == ei.end()) { Edge x = edgeOf(inst[(size_t)e].pc, G.original); x.v0 = vtx(x.v0); x.v1 = vtx(x.v1); for (int w : {0, 1}) { Vertex& y = R.v[(size_t)(w ? x.v1 : x.v0)]; y.tol = std::max(y.tol, dist(y.p, x.c.eval(w ? x.t1 : x.t0))); } it = ei.emplace(e, (int)R.e.size()).first; R.e.push_back(std::move(x)); } g.h.push_back({it->second, l[z].rev != back}); } F.rings.push_back(std::move(g)); }
        for (int p : G.poles) { Ring g; g.pole = vtx(p); F.rings.push_back(g); } R.f.push_back(std::move(F)); look[q].push_back(!G.original); { const int z = state[(size_t)(k % n)]; H.t.tag.push_back(G.side == 1 ? (back ? POS : NEG) : (seen[(size_t)G.face] >> 3) | (z == 2 ? NEG : z == 3 ? POS : 0)); } } }
    // a corner of the one on a face of the other that is not cut there
    for (size_t v = 0; v < V.size(); ++v) { if (root((int)v) != (int)v || !used[v]) continue; for (int s = 0; s < 2; ++s) for (int f : V[v].on[s]) { bool part = false; for (int x : extra[s][(size_t)f]) if (root(pc[(size_t)x].v0) == (int)v || root(pc[(size_t)x].v1) == (int)v) part = true; if (part) continue;
          for (const Ring& r : S[s]->f[(size_t)f].rings) { for (const Half& h : r.h) for (const fbool::Dart& d : pieces[s][(size_t)h.e]) if (root(pc[(size_t)d.pc].v0) == (int)v || root(pc[(size_t)d.pc].v1) == (int)v) { part = true; break; } if (r.pole >= 0 && root(base[s] + r.pole) == (int)v) part = true; } if (part) continue;
          if (s == 0) { bool of = false; for (int r = 0; r < n && !of; ++r) if (in[(size_t)r]) for (const auto& l : reg[(size_t)r].loops) for (const fbool::Dart& d : l) if (root(dv0(d)) == (int)v) of = true; if (of) throw FastError("config", "a corner of the sheet touches a face of the solid from inside"); } else if (holds(f, V[v].p)) throw FastError("config", "a corner of the solid touches the sheet"); } }

    // solids and voids
    double size = 0; for (size_t q = 0; q < sh.size(); ++q) { Shell& H = sh[q]; Job::splitFans(H.t.s); const SolidMeasure M = measureSolid(H.t.s, false); if (!M.ok || !std::isfinite(M.volume)) throw FastError("check", "a part cannot be measured: " + M.why); H.vol = M.volume; H.box = M.box; size = std::max(size, M.box.size()); if (M.box.size() <= 2 * tol) { H.speck = true; continue; }
      std::string why; CheckOptions o; o.faces = &look[q]; if (opt.check && !fastCheck(H.t.s, &why, o)) { gapTouch = looseTouch(H.t.s, why, tol); throw FastError(why.find("touch at a point") != std::string::npos ? "config" : "check", why); } }
    for (size_t q = 0; q < sh.size(); ++q) { Shell& H = sh[q]; if (H.speck || H.vol >= 0) continue; std::vector<int> c; for (size_t k = 0; k < sh.size(); ++k) { const Shell& G = sh[k]; Box b = H.box; b.grow(-1e-6 * size); if (!G.speck && G.vol > -H.vol * (1 + 1e-9) && G.box.lo.x <= b.lo.x && G.box.lo.y <= b.lo.y && G.box.lo.z <= b.lo.z && G.box.hi.x >= b.hi.x && G.box.hi.y >= b.hi.y && G.box.hi.z >= b.hi.z) c.push_back((int)k); }
      std::sort(c.begin(), c.end(), [&](int a, int b) { return sh[(size_t)a].vol < sh[(size_t)b].vol; }); P3 p; { const Solid& T = H.t.s; UV w; if (!faceDomain(T, 0).inside(w, p)) { if (T.v.empty()) p = T.f[0].s.eval(0.3, 0.2); else p = T.v[0].p; } }
      for (int k : c) if (c.size() == 1 || FastInside(sh[(size_t)k].t.s)(p)) { H.in = k; break; } if (H.in < 0) throw FastError("check", "a void outside every part"); }
    for (Shell& H : sh) { if (H.speck || H.in < 0) continue; Tagged& T = sh[(size_t)H.in].t; Solid& R = T.s; const int nv = (int)R.v.size(), ne = (int)R.e.size(); R.v.insert(R.v.end(), H.t.s.v.begin(), H.t.s.v.end()); for (Edge& e : H.t.s.e) { e.v0 += nv; e.v1 += nv; R.e.push_back(std::move(e)); } for (Face& f : H.t.s.f) { for (Ring& r : f.rings) { if (r.pole >= 0) r.pole += nv; for (Half& h : r.h) h.e += ne; } R.f.push_back(std::move(f)); } T.tag.insert(T.tag.end(), H.t.tag.begin(), H.t.tag.end()); }
    for (Shell& H : sh) if (!H.speck && H.in < 0) out.push_back(std::move(H.t)); return true; } };

// one connected sheet through one solid, with the other tolerances where it is refused (as fastBoolean)
inline std::vector<Tagged> once(const Tagged& A, const Solid& sheet, const Options& opt) {
  double tol = 0; bool gap = false; auto go = [&](double k, int lean) { Job j; j.opt = opt; j.lean = lean; if (tol > 0) j.opt.tol = tol * k; for (int t : A.tag) j.seen.push_back(t); std::vector<Tagged> r;
    for (int& t : j.seen) t <<= 3;  // (inside the job the marks of before stand apart from its own)
    try { if (!j.run(A.s, sheet, r)) { r.clear(); r.push_back(A); for (size_t f = 0; f < j.seen.size(); ++f) r[0].tag[f] |= j.seen[f] & 3; } else for (Tagged& t : r) t.s.tol = std::max(t.s.tol, tol); } catch (...) { if (!(tol > 0)) { tol = j.tol; gap = j.gapTouch; } throw; } return r; };
  try { return go(1, 0); } catch (const FastError& e) { if (opt.retry && tol > 0 && e.kind != "input" && e.kind != "budget") { for (double k : {0.23, 4.3}) { if (e.kind == "open" && k < 1) continue; if (e.kind == "config" && k > 1) break; try { return go(k, 0); } catch (const FastError&) {} } if (e.kind == "near" || e.kind == "check" || gap) for (int l : {1, 2}) try { return go(1, l); } catch (const FastError&) {} } throw; } }

// the parts of the sheet that hang together over edges
inline std::vector<Solid> pieces(const Solid& S) {
  fbool::UF u; u.init(S.f.size()); std::vector<int> first(S.e.size(), -1); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) { int& x = first[(size_t)h.e]; if (x < 0) x = (int)f; else u.join(x, (int)f); }
  std::map<int, std::vector<int>> g; for (size_t f = 0; f < S.f.size(); ++f) g[u.find((int)f)].push_back((int)f); if (g.size() < 2) return {S};
  std::vector<Solid> r; for (const auto& k : g) { Solid T; T.tol = S.tol; T.unit = S.unit; T.unitInMetres = S.unitInMetres; T.v = S.v; T.e = S.e; for (int f : k.second) T.f.push_back(S.f[(size_t)f]); ftidy::compact(T); r.push_back(std::move(T)); } return r; }

inline Solid both(const std::vector<Solid>& l) { Solid R = l[0]; for (size_t i = 1; i < l.size(); ++i) { const Solid& B = l[i]; const int nv = (int)R.v.size(), ne = (int)R.e.size(); R.v.insert(R.v.end(), B.v.begin(), B.v.end()); for (Edge e : B.e) { e.v0 += nv; e.v1 += nv; R.e.push_back(std::move(e)); } for (Face f : B.f) { for (Ring& r : f.rings) { if (r.pole >= 0) r.pole += nv; for (Half& h : r.h) h.e += ne; } R.f.push_back(std::move(f)); } } return R; }

}  // namespace fsplit

// A solid that is in several lots, as solids: each with the voids that lie in it (a void is a lot of its own, for no edge ties it to the outside: fsplit::pieces gives it as a
// solid inside out). Lots with free edges, and a void that lies in none of them, stay as they are. order: that of the lots
inline std::vector<Solid> asSolids(const Solid& S) {
  if (!S.contacts.empty()) { Solid B = S; B.contacts.clear(); std::vector<Solid> r = asSolids(B); std::vector<Solid*> p; for (Solid& s : r) p.push_back(&s); ftouch::share(S, p); return r; }  // (a place where two of the lots touch is in none of them)
  std::vector<Solid> l = fsplit::pieces(S); if (l.size() < 2) return l; std::vector<double> v(l.size(), 0); bool any = false; for (size_t i = 0; i < l.size(); ++i) { std::vector<int> n(l[i].e.size(), 0); for (const Face& f : l[i].f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; if (std::find(n.begin(), n.end(), 1) != n.end()) continue; v[i] = fastVolume(l[i]); any = any || v[i] < 0; } if (!any) return l;
  std::vector<std::vector<Solid>> in(l.size()); std::vector<char> gone(l.size(), 0); std::vector<std::unique_ptr<FastInside>> ask(l.size()); for (size_t i = 0; i < l.size(); ++i) { if (!(v[i] < 0)) continue; const P3 p = l[i].v.empty() ? l[i].f[0].s.eval(0.3, 0.2) : l[i].v[0].p; int at = -1; for (size_t k = 0; k < l.size(); ++k) { if (!(v[k] > 0) || (at >= 0 && v[k] >= v[(size_t)at])) continue; if (!ask[k]) ask[k].reset(new FastInside(l[k])); if ((*ask[k])(p)) at = (int)k; } if (at >= 0) { in[(size_t)at].push_back(l[i]); gone[i] = 1; } }
  std::vector<Solid> r; for (size_t i = 0; i < l.size(); ++i) { if (gone[i]) continue; if (in[i].empty()) { r.push_back(std::move(l[i])); continue; } in[i].insert(in[i].begin(), std::move(l[i])); r.push_back(fsplit::both(in[i])); } return r; }

// How far the volumes of the parts are from that of A, of |A|. All taken from one point: a solid whose faces miss each other at its
// edges has a volume that goes with the point (00000419: 6e-4 of it), but the faces of the parts are those of A, cut, and the sheet twice.
// (without the strips between the edges and the surfaces, fb_volume.hpp: those shut every gap, and the point would tell nothing)
namespace fsplit { inline double volFrom(const Solid& S, const P3& c, double size) { double v = 0; fvol::Ahead H(S, c, size); for (size_t i = 0; i < S.f.size(); ++i) { const fvol::FaceMeasure m = H.at(i); v += m.ok ? m.bare() / 3 : std::numeric_limits<double>::quiet_NaN(); } return v; } }
inline double splitOff(const Solid& A, const std::vector<SplitPart>& P) {
  const Box b = fvol::edgeBox(A); const P3 c = (b.lo + b.hi) * 0.5; const double size = b.size();
  const double a = fsplit::volFrom(A, c, size); double s = 0; for (const SplitPart& p : P) s += fsplit::volFrom(p.s, c, size); return std::fabs(s - a) / std::fabs(a); }
// How far the volume of S moves when it is taken from a point one size away (each of three ways), of |A|. A closed solid's does not move; one whose faces
// leave a gap moves by the gap. From one point the gaps of two parts cancel (the sheet is in both, turned), so the sum above does not see them: a cone 1e-6
// high cut by a tilted plane gave parts 0.876 of it, each by itself (B4, 2026-12-25)
inline P3 splitDrift(const Solid& S, const Solid& A) {
  const Box b = fvol::edgeBox(A); const P3 c = (b.lo + b.hi) * 0.5; const double size = b.size(), a = std::fabs(fsplit::volFrom(A, c, size)), v0 = fsplit::volFrom(S, c, size);
  return P3{fsplit::volFrom(S, c + P3{size, 0, 0}, size) - v0, fsplit::volFrom(S, c + P3{0, size, 0}, size) - v0, fsplit::volFrom(S, c + P3{0, 0, size}, size) - v0} * (1 / a); }
inline double splitMost(const P3& d) { return std::isfinite(d.x + d.y + d.z) ? std::max({std::fabs(d.x), std::fabs(d.y), std::fabs(d.z)}) : std::numeric_limits<double>::infinity(); }
inline double splitMove(const Solid& S, const Solid& A) { return splitMost(splitDrift(S, A)); }

// The gap that A has of its own along its edges, as far as they are in the part S: where the two faces of an edge do not meet (a file whose edges lie off their
// faces), the strip between the feet of the edge on the one and on the other, as an area with a direction. The gaps of A may cancel round it (two sides of a
// rib: 1.1e-6 of the volume for the whole of 00000222, 1.7e-5 for each half of it cut between them), so what A itself moves says little of its parts.
// Told for the edges that lie on an edge of A between the same two surfaces only: a gap that the cut made is not in it
namespace fsplit {
inline bool sameFace(const Surf& a, const Surf& b) { auto same = [](const P3& x, const P3& y) { return x.x == y.x && x.y == y.y && x.z == y.z; };
  if (a.kind != b.kind || a.r != b.r || a.r2 != b.r2 || a.cp.size() != b.cp.size()) return false; if (a.kind != Surf::BSpline) return same(a.f.o, b.f.o) && same(a.f.z, b.f.z) && same(a.f.x, b.f.x); for (size_t i = 0; i < a.cp.size(); ++i) if (!same(a.cp[i], b.cp[i])) return false; return a.ku.t == b.ku.t && a.kv.t == b.kv.t && a.w == b.w; }
inline std::vector<std::array<int, 2>> besideEdges(const Solid& S) { std::vector<std::array<int, 2>> r(S.e.size(), {-1, -1}); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& g : S.f[f].rings) for (const Half& h : g.h) r[(size_t)h.e][h.rev ? 1 : 0] = (int)f; return r; }  // the face an edge runs with, and the one it runs against
inline P3 stripOf(const Edge& e, const Surf& a, const Surf& b) {  // from the foot on a to that on b
  std::vector<double> t; curveBreaks(e.c, e.t0, e.t1, t); P3 sum{0, 0, 0}, a0, b0; UV qa, qb; bool first = true; const int n = 16;
  for (size_t i = 0; i + 1 < t.size(); ++i) for (int k = first ? 0 : 1; k <= n; ++k) { const P3 p = e.c.eval(t[i] + (t[i + 1] - t[i]) * k / n); qa = a.nearest(p, first ? nullptr : &qa); qb = b.nearest(p, first ? nullptr : &qb); const P3 a1 = a.eval(qa.u, qa.v), b1 = b.eval(qb.u, qb.v); if (!first) sum = sum + cross(b1 - a0, b0 - a1) * 0.5; a0 = a1; b0 = b1; first = false; }
  return sum; }
inline P3 ownGap(const Solid& S, const Solid& A) {
  const auto fs = besideEdges(S), fa = besideEdges(A); const double near = 1e-12 * fvol::edgeBox(A).size(); P3 sum{0, 0, 0};
  for (size_t i = 0; i < S.e.size(); ++i) { const Edge& e = S.e[i]; const int f = fs[i][0], g = fs[i][1]; if (f < 0 || g < 0 || f == g) continue;
    for (size_t j = 0; j < A.e.size(); ++j) { const Edge& o = A.e[j]; if (o.c.kind != e.c.kind || e.t0 < o.t0 || e.t1 > o.t1 || fa[j][0] < 0 || fa[j][1] < 0) continue; bool on = true; for (double k : {0.0, 0.37, 1.0}) { const double t = e.t0 + k * (e.t1 - e.t0); if (dist(e.c.eval(t), o.c.eval(t)) > near) { on = false; break; } } if (!on) continue;
      const Surf &x = S.f[(size_t)f].s, &y = S.f[(size_t)g].s; if (sameFace(x, A.f[(size_t)fa[j][0]].s) && sameFace(y, A.f[(size_t)fa[j][1]].s)) { sum = sum + stripOf(e, x, y); break; } } }
  return sum; }
}

inline std::vector<SplitPart> fastSplit(const Solid& A, const Solid& sheet, const Options& opt = {}) {
  // places where A touches itself (fb_contact.hpp): each has to stay whole, in one of the parts
  if (!A.contacts.empty()) { if (!opt.contacts) throw FastError("config", "the solid touches itself in a line or a point: parts with such places have to be asked for"); Solid B = A; B.contacts.clear(); Options o = opt; o.contacts = nullptr; std::vector<SplitPart> r = fastSplit(B, sheet, o); std::vector<Solid*> l; for (SplitPart& p : r) l.push_back(&p.s); if (!ftouch::share(A, l)) throw FastError("config", "the cut goes through a place where the solid touches itself"); opt.contacts->clear(); for (const SplitPart& p : r) opt.contacts->insert(opt.contacts->end(), p.s.contacts.begin(), p.s.contacts.end()); return r; }
  using namespace fsplit; const fvol::Memo memo; std::vector<Tagged> P{{A, std::vector<int>(A.f.size(), 0)}}; if (!sheet.f.empty() && !A.f.empty()) { std::vector<Solid> q = pieces(sheet);
    while (!q.empty()) { std::vector<Solid> later; std::string why; for (Solid& s : q) { std::vector<Tagged> next; bool open = false; for (const Tagged& t : P) { try { for (Tagged& x : once(t, s, opt)) next.push_back(std::move(x)); } catch (const FastError& e) { if (e.kind != "open") throw; open = true; why = e.what(); break; } } if (open) later.push_back(std::move(s)); else P = std::move(next); }
      if (later.size() < q.size()) { q = std::move(later); continue; }
      if (q.size() < 2) throw FastError("open", why); Solid all = both(later); std::vector<Tagged> next; for (const Tagged& t : P) for (Tagged& x : once(t, all, opt)) next.push_back(std::move(x)); P = std::move(next); break; } }  // (one that ends on another waits for that one; two that cut a ring only together: at once)
  // one part that is not A as it was (the sheet in it twice, a shell of it taken for a void) is checked as well (a ring cut off at its outer equator by a hair, 2026-12-25)
  std::vector<SplitPart> r; const bool cut = P.size() > 1, changed = !cut && (P[0].s.f.size() != A.f.size() || P[0].s.e.size() != A.e.size() || P[0].s.v.size() != A.v.size()); for (Tagged& t : P) { int m = 0; for (int x : t.tag) m |= x; SplitPart p; p.side = m == POS ? 1 : m == NEG ? -1 : 0; p.s = std::move(t.s); r.push_back(std::move(p)); }
  if ((cut || changed) && opt.check && !(splitOff(A, r) <= 1e-5)) throw FastError("check", "the volumes of the parts do not add up to the solid");
  // (each part closed as well as A is: A's own gaps (00000419) go to its parts, so a part may move as far as twice A, and 1e-5 of A more)
  if ((cut || changed) && opt.check) { const double m = splitMove(A, A); for (const SplitPart& p : r) { const P3 d = splitDrift(p.s, A); if (splitMost(d) <= 2 * m + 1e-5) continue;
      // (the gaps of A cancelled round it and do not round the part: what they make the part move is taken off, and the rest has to be nothing)
      const Box b = fvol::edgeBox(A); const double size = b.size(), a = std::fabs(volFrom(A, (b.lo + b.hi) * 0.5, size)); if (!(splitMost(d + ownGap(p.s, A) * (size / (3 * a))) <= 1e-5)) throw FastError("check", "a part is not closed: its volume goes with the point it is taken from"); } }
  if (cut && opt.merge > 0) for (SplitPart& p : r) mergeFaces(p.s, p.s.tol, opt.merge < 2); return r; }

}  // namespace fb
