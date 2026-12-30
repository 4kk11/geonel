// tb_tangent_step — the tangent edges of the solids of a STEP file (tb_tangent.hpp, step_tb_tangent.hpp), one solid
// per process. Prints one line of JSON. The file is only read as text; nothing in it is run.
//
//   tb_tangent_step census <file> <k>        the edges of solid k between two surfaces, by kind (doubles: a measurement)
//   tb_tangent_step read <file> <k> [reltol] read solid k: tbSolidOfBrep, and where that stops at a tangent edge
//                                            ttSolidOfBrep ("via": "tb" or "tangent"); the output of tb_step read
//   tb_tangent_step cut <file> <k> <axis> <frac> [reltol]
//                                            read it, then cut it by a plane of its bounding box (as tb_step cut)
//   tb_tangent_step only <file> <k> [reltol] ttSolidOfBrep alone (also for solids that tbSolidOfBrep reads)
//   tb_tangent_step vcensus <file> <k>       the vertices of solid k in which two or more tangent edges end, by the edges there (doubles)
//   tb_tangent_step x3census <file> <k>      the vertices of two tangent edges and the ridge between their roundings, by kind (doubles)
//   tb_tangent_step freecensus <file> <k>    the tangent edges on free-form surfaces of solid k, by kind (doubles: a measurement)
//   tb_tangent_step rowcensus <file> <k>     the tangent edges along a border of a free-form surface, by kind (doubles)
//   tb_tangent_step railcensus <file> <k>    the same, one record per edge: the shape of the border, and how well one
//                                            polynomial curve in the other surface's parameters follows it
//   tb_tangent_step ffcensus <file> <k>      the tangent edges with a B-spline surface on a side, one record per edge: are two
//                                            B-spline surfaces one, do their border rows agree; where an edge runs inside one (doubles)
//   tb_tangent_step ccensus <file> <k>       the vertices that are no point of three surfaces in general position, by shape (doubles)
//   tb_tangent_step surf <file> <k> <i>...   surfaces i... of solid k as the file gives them
//   tb_tangent_step near <file> <k> <x> <y> <z>  the file vertex next to a point: its edges, surfaces, their normals there (doubles)
//   tb_tangent_step refvol <file> <k>        the volume of solid k straight from the file (doubles; a referee for simple solids: see refVolume)
//   tb_tangent_step refvol2 <file> <k> [say] the same for any solid of planes, cylinders, cones, spheres, tori and B-spline surfaces (rv2):
//                                            with the file's curves as its edges, and with the edges on the curves of the file's surfaces
//   tb_tangent_step moved <file> <k> [reltol] how far ttSpecOfBrep put the surfaces of solid k from the file's, face by face
#include "geonel/exact/step_tb_tangent.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
using namespace geonel::exact;
using namespace steptrim_detail;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(const std::string& s) { std::string o; for (char c : s) { if (c == '"' || c == 92) o += (char)92; if ((unsigned char)c >= 32) o += c; } return o; }

// ---- census: every edge between two surfaces - do the faces touch along it, on which kinds of surfaces, along which kind of curve
struct CSurf { char type = '?'; const LooseSurface* ls = nullptr; std::vector<tb_detail::PatchD> pd; std::vector<BezierPatch> bp; std::vector<std::array<tb_detail::SideMate, 4>> mates; bool ok = false; };
static bool normalAt(const CSurf& S, const D3& p, D3& n, int& where) {  // where: for a free-form surface 1 on a border of the surface, 2 on a seam of patches (an iso-line at a knot), 0 inside
  const LooseSurface& ls = *S.ls; where = 0; const D3 o = arr(ls.o), a = unitD(arr(ls.a));
  if (ls.kind == 0) { n = a; return true; }
  if (ls.kind == 1) { const D3 d = p - o; n = unitD(d - a * dotD(d, a)); return true; }
  if (ls.kind == 2) { n = unitD(p - o); return true; }
  if (ls.kind == 3) { const D3 d = p - o; const D3 rad = unitD(d - a * dotD(d, a)); n = unitD(rad * std::cos(ls.ang) - a * std::sin(ls.ang)); return true; }
  if (ls.kind == 4) { const D3 d = p - o; const D3 rad = unitD(d - a * dotD(d, a)); n = unitD(d - rad * ls.r); return true; }
  if (!S.ok) return false;
  const steptb_detail::SFoot f = steptb_detail::footOn(S.pd, p); if (f.patch < 0) return false; n = unitD(f.N);
  const double e = 1e-6; int side = -1; if (f.v < e) side = 0; else if (f.u > 1 - e) side = 1; else if (f.v > 1 - e) side = 2; else if (f.u < e) side = 3;
  if (side >= 0) where = S.mates[(size_t)f.patch][(size_t)side].patch >= 0 ? 2 : 1;
  return true;
}
static int census(const LooseBrep& in) {
  const size_t nF = in.faces.size(), nE = in.edges.size();
  struct Use { int face; };
  std::vector<std::vector<Use>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) uses[(size_t)u.edge].push_back(Use{(int)f});
  std::map<int, CSurf> S; int voids = 0;
  for (const LooseBFace& f : in.faces) { if (f.shell != 0) ++voids; if (f.surf < 0 || f.surf >= (int)in.surfs.size() || S.count(f.surf)) continue;
    CSurf c; c.ls = &in.surfs[(size_t)f.surf]; const LooseSurface& ls = *c.ls;
    c.type = ls.kind == 0 ? 'P' : ls.kind == 1 ? 'C' : ls.kind == 2 ? 'S' : ls.kind == 3 ? 'K' : ls.kind == 4 ? 'T' : ls.nurbs ? 'F' : '?';
    if (ls.kind < 0 && ls.nurbs) {
      const step_detail::Nurbs& nb = *ls.nurbs;
      try { std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
        for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
        for (const auto& x : nb.xyz) cp.push_back(V3(Q::fromDouble(x[0]), Q::fromDouble(x[1]), Q::fromDouble(x[2])));
        for (double x : nb.w) { w.push_back(Q::fromDouble(x)); if (x != 1) rational = true; }
        if (w.size() != cp.size()) rational = false;
        c.bp = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches();
        for (const BezierPatch& b : c.bp) c.pd.emplace_back(b); c.mates = tb_detail::seamsOf(c.bp); c.ok = true;
      } catch (const std::exception&) { c.ok = false; }
    }
    S[f.surf] = std::move(c); }
  std::map<std::string, int> tang, part; int nT = 0, nNear = 0, nPart = 0, nX = 0, nShallow = 0, nUnknown = 0, nSeam = 0, tangAnalytic = 0, tangFree = 0;
  std::vector<std::set<int>> surfAt(in.verts.size());
  for (size_t e = 0; e < nE; ++e) {
    if (uses[e].size() != 2) continue; const LooseEdge& le = in.edges[e]; if (le.v0 < 0 || le.v1 < 0) continue;
    const int sa = in.faces[(size_t)uses[e][0].face].surf, sb = in.faces[(size_t)uses[e][1].face].surf; if (sa == sb) { ++nSeam; continue; }
    for (int v : {le.v0, le.v1}) if (v < (int)in.verts.size()) { surfAt[(size_t)v].insert(sa); surfAt[(size_t)v].insert(sb); }
    const CSurf *A = &S.at(sa), *B = &S.at(sb); if (A->type > B->type) std::swap(A, B);
    const std::vector<D3> p = edgePoints(in, le, 8); double smin = 1e300, smax = 0; bool ok = p.size() >= 3; int wa = 0, wb = 0;
    for (size_t i = 1; i + 1 < p.size() && ok; ++i) { D3 na, nb; int x, y; if (!normalAt(*A, p[i], na, x) || !normalAt(*B, p[i], nb, y)) { ok = false; break; } wa = std::max(wa, x); wb = std::max(wb, y); const double s = lenD(crossD(na, nb)); smin = std::min(smin, s); smax = std::max(smax, s); }
    if (!ok) { ++nUnknown; continue; }
    const LooseCurve* c = le.curve >= 0 && le.curve < (int)in.curves.size() ? &in.curves[(size_t)le.curve] : nullptr;
    const char* ck = le.curve == -2 ? "line" : !c ? "?" : c->kind == 0 ? "line" : c->kind == 1 ? "circle" : c->kind == 2 ? "bspline" : "other";
    auto wh = [](const CSurf& s, int w) { return s.type != 'F' ? std::string() : std::string(w == 1 ? "(b)" : w == 2 ? "(k)" : "(x)"); };
    const std::string key = std::string(1, A->type) + wh(*A, wa) + "-" + std::string(1, B->type) + wh(*B, wb) + " " + ck;
    if (smax < 0.0175) { ++tang[key]; if (smax < 1e-4) ++nT; else ++nNear; if (A->type == 'F' || B->type == 'F' || A->type == '?' || B->type == '?') ++tangFree; else ++tangAnalytic; }
    else if (smin < 0.0175) { ++nPart; ++part[key]; }
    else { ++nX; if (smin < 0.087) ++nShallow; }
  }
  int v4 = 0; for (const auto& s : surfAt) if (s.size() >= 4) ++v4;
  std::string types; { std::map<char, int> cnt; for (const auto& kv : S) ++cnt[kv.second.type]; for (const auto& kv : cnt) types += std::string(1, kv.first) + std::to_string(kv.second); }
  std::printf("{\"status\": \"census\", \"faces\": %zu, \"surfaces\": \"%s\", \"voids\": %d, \"tangent\": %d, \"near_tangent\": %d, \"partly\": %d, \"transversal\": %d, \"shallow\": %d, \"unknown\": %d, \"seams\": %d, \"tangent_analytic\": %d, \"tangent_free\": %d, \"v4\": %d, \"kinds\": {", nF, types.c_str(), voids, nT, nNear, nPart, nX, nShallow, nUnknown, nSeam, tangAnalytic, tangFree, v4);
  bool first = true; for (const auto& kv : tang) { std::printf("%s\"%s\": %d", first ? "" : ", ", kv.first.c_str(), kv.second); first = false; }
  std::printf("}, \"partly_kinds\": {"); first = true; for (const auto& kv : part) { std::printf("%s\"%s\": %d", first ? "" : ", ", kv.first.c_str(), kv.second); first = false; }
  std::printf("}}\n"); return 0;
}

// ---- vcensus: the vertices of solid k in which two or more tangent edges end (doubles: a measurement). One signature
// per such vertex: its edges as "t:XY" (tangent) / "o:XY" (not), X, Y the kinds of the two surfaces (P C S K T F), sorted.
// Surfaces the file gives twice (the same plane, cylinder, sphere, torus within 1e-7 of the size) count as one.
static int vertexCensus(const LooseBrep& in) {
  const size_t nF = in.faces.size(), nE = in.edges.size();
  std::vector<std::vector<int>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) uses[(size_t)u.edge].push_back((int)f);
  std::map<int, CSurf> S; D3 lo{{1e300, 1e300, 1e300}}, hi{{-1e300, -1e300, -1e300}};
  for (const D3& v : in.verts) for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], v[k]); hi[k] = std::max(hi[k], v[k]); }
  const double diag = lo[0] <= hi[0] ? lenD(hi - lo) : 1, eps = 1e-7 * diag;
  std::map<int, int> rep;
  for (const LooseBFace& f : in.faces) { if (f.surf < 0 || f.surf >= (int)in.surfs.size() || S.count(f.surf)) continue;
    CSurf c; c.ls = &in.surfs[(size_t)f.surf]; const LooseSurface& ls = *c.ls;
    c.type = ls.kind == 0 ? 'P' : ls.kind == 1 ? 'C' : ls.kind == 2 ? 'S' : ls.kind == 3 ? 'K' : ls.kind == 4 ? 'T' : ls.nurbs ? 'F' : '?';
    if (ls.kind < 0 && ls.nurbs) { const step_detail::Nurbs& nb = *ls.nurbs;
      try { std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
        for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
        for (const auto& x : nb.xyz) cp.push_back(V3(Q::fromDouble(x[0]), Q::fromDouble(x[1]), Q::fromDouble(x[2])));
        for (double x : nb.w) { w.push_back(Q::fromDouble(x)); if (x != 1) rational = true; }
        if (w.size() != cp.size()) rational = false;
        c.bp = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches();
        for (const BezierPatch& b : c.bp) c.pd.emplace_back(b); c.mates = tb_detail::seamsOf(c.bp); c.ok = true;
      } catch (const std::exception&) { c.ok = false; } }
    int same = f.surf;
    if (ls.kind >= 0 && ls.kind != 3) for (const auto& kv : S) { const LooseSurface& y = *kv.second.ls; if (y.kind != ls.kind || rep.at(kv.first) != kv.first) continue;
      const D3 xo = arr(ls.o), xa = unitD(arr(ls.a)), yo = arr(y.o), ya = unitD(arr(y.a)), w = xo - yo; const bool par = ls.kind == 2 || lenD(crossD(xa, ya)) < 1e-9;
      if (ls.kind == 0 ? (par && std::fabs(dotD(w, ya)) < eps) : ls.kind == 1 ? (par && lenD(w - ya * dotD(w, ya)) < eps && std::fabs(ls.r - y.r) < eps) : (par && lenD(w) < eps && std::fabs(ls.r - y.r) < eps && (ls.kind == 2 || std::fabs(ls.r2 - y.r2) < eps))) { same = kv.first; break; } }
    rep[f.surf] = same; S[f.surf] = std::move(c); }
  struct VE { bool tan; int a, b; std::string key; };
  std::vector<std::vector<VE>> at(in.verts.size()); int nTan = 0;
  for (size_t e = 0; e < nE; ++e) {
    if (uses[e].size() != 2) continue; const LooseEdge& le = in.edges[e]; if (le.v0 < 0 || le.v1 < 0 || le.v0 >= (int)in.verts.size() || le.v1 >= (int)in.verts.size()) continue;
    const int sa = rep.at(in.faces[(size_t)uses[e][0]].surf), sb = rep.at(in.faces[(size_t)uses[e][1]].surf); if (sa == sb) continue;
    const CSurf *A = &S.at(sa), *B = &S.at(sb); if (A->type > B->type) std::swap(A, B);
    const std::vector<D3> p = edgePoints(in, le, 8); int small = 0, cnt = 0;
    for (size_t i = 1; i + 1 < p.size(); ++i) { D3 na, nb; int x, y; if (!normalAt(*A, p[i], na, x) || !normalAt(*B, p[i], nb, y)) continue; ++cnt; if (lenD(crossD(na, nb)) < 1e-3) ++small; }
    VE ve; ve.tan = cnt > 0 && small == cnt; ve.a = std::min(sa, sb); ve.b = std::max(sa, sb); ve.key = std::string(ve.tan ? "t:" : cnt > 0 && small ? "p:" : "o:") + A->type + B->type; if (ve.tan) ++nTan;
    at[(size_t)le.v0].push_back(ve); if (le.v1 != le.v0) at[(size_t)le.v1].push_back(ve);
  }
  std::map<std::string, int> sig;
  for (const auto& ves : at) { int t = 0; std::set<std::pair<int, int>> tp; std::set<int> ss; std::vector<std::string> ks;
    for (const VE& x : ves) { if (x.tan) { ++t; tp.insert({x.a, x.b}); } ss.insert(x.a); ss.insert(x.b); ks.push_back(x.key); }
    if (t < 2 || (t == 2 && ves.size() == 2 && tp.size() == 1)) continue;  // (one tangent edge that ends; or one tangent curve in two edges)
    std::sort(ks.begin(), ks.end()); std::string k = "s" + std::to_string(ss.size()) + " tp" + std::to_string(tp.size()); for (const std::string& x : ks) k += " " + x; ++sig[k]; }
  std::printf("{\"status\": \"vcensus\", \"tangent\": %d, \"vertices\": {", nTan);
  bool first = true; for (const auto& kv : sig) { std::printf("%s\"%s\": %d", first ? "" : ", ", kv.first.c_str(), kv.second); first = false; }
  std::printf("}}\n"); return 0;
}

// ---- x3census: the vertices of solid k in which exactly two tangent edges and one other edge end, the other edge
// between the two surfaces that each touch a third one (two roundings and the ridge between them; docs/DESIGN.md,
// "接する辺が 2 本以上集まる頂点", X3). Doubles: a measurement. Per such vertex one key: the kinds of the two surfaces of
// the ridge; for two cylinders whether their radii are equal ("eq") and their axes meet ("meet"); and whether the
// points of the ridge lie in one plane ("flat": within 1e-7 of the size).
static int x3Census(const LooseBrep& in) {
  const size_t nF = in.faces.size(), nE = in.edges.size();
  std::vector<std::vector<int>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) uses[(size_t)u.edge].push_back((int)f);
  std::map<int, CSurf> S; D3 lo{{1e300, 1e300, 1e300}}, hi{{-1e300, -1e300, -1e300}};
  for (const D3& v : in.verts) for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], v[k]); hi[k] = std::max(hi[k], v[k]); }
  const double diag = lo[0] <= hi[0] ? lenD(hi - lo) : 1, eps = 1e-7 * diag;
  std::map<int, int> rep;
  for (const LooseBFace& f : in.faces) { if (f.surf < 0 || f.surf >= (int)in.surfs.size() || S.count(f.surf)) continue;
    CSurf c; c.ls = &in.surfs[(size_t)f.surf]; const LooseSurface& ls = *c.ls;
    c.type = ls.kind == 0 ? 'P' : ls.kind == 1 ? 'C' : ls.kind == 2 ? 'S' : ls.kind == 3 ? 'K' : ls.kind == 4 ? 'T' : ls.nurbs ? 'F' : '?';
    if (ls.kind < 0 && ls.nurbs) { const step_detail::Nurbs& nb = *ls.nurbs;
      try { std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
        for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
        for (const auto& x : nb.xyz) cp.push_back(V3(Q::fromDouble(x[0]), Q::fromDouble(x[1]), Q::fromDouble(x[2])));
        for (double x : nb.w) { w.push_back(Q::fromDouble(x)); if (x != 1) rational = true; }
        if (w.size() != cp.size()) rational = false;
        c.bp = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches();
        for (const BezierPatch& b : c.bp) c.pd.emplace_back(b); c.mates = tb_detail::seamsOf(c.bp); c.ok = true;
      } catch (const std::exception&) { c.ok = false; } }
    int same = f.surf;
    if (ls.kind >= 0 && ls.kind != 3) for (const auto& kv : S) { const LooseSurface& y = *kv.second.ls; if (y.kind != ls.kind || rep.at(kv.first) != kv.first) continue;
      const D3 xo = arr(ls.o), xa = unitD(arr(ls.a)), yo = arr(y.o), ya = unitD(arr(y.a)), w = xo - yo; const bool par = ls.kind == 2 || lenD(crossD(xa, ya)) < 1e-9;
      if (ls.kind == 0 ? (par && std::fabs(dotD(w, ya)) < eps) : ls.kind == 1 ? (par && lenD(w - ya * dotD(w, ya)) < eps && std::fabs(ls.r - y.r) < eps) : (par && lenD(w) < eps && std::fabs(ls.r - y.r) < eps && (ls.kind == 2 || std::fabs(ls.r2 - y.r2) < eps))) { same = kv.first; break; } }
    rep[f.surf] = same; S[f.surf] = std::move(c); }
  struct VE { bool tan; int a, b; size_t edge; };
  std::vector<std::vector<VE>> at(in.verts.size());
  for (size_t e = 0; e < nE; ++e) {
    if (uses[e].size() != 2) continue; const LooseEdge& le = in.edges[e]; if (le.v0 < 0 || le.v1 < 0 || le.v0 >= (int)in.verts.size() || le.v1 >= (int)in.verts.size()) continue;
    const int sa = rep.at(in.faces[(size_t)uses[e][0]].surf), sb = rep.at(in.faces[(size_t)uses[e][1]].surf); if (sa == sb) continue;
    const CSurf *A = &S.at(sa), *B = &S.at(sb);
    const std::vector<D3> p = edgePoints(in, le, 8); int small = 0, cnt = 0;
    for (size_t i = 1; i + 1 < p.size(); ++i) { D3 na, nb; int x, y; if (!normalAt(*A, p[i], na, x) || !normalAt(*B, p[i], nb, y)) continue; ++cnt; if (lenD(crossD(na, nb)) < 1e-3) ++small; }
    VE ve; ve.tan = cnt > 0 && small == cnt; ve.a = std::min(sa, sb); ve.b = std::max(sa, sb); ve.edge = e;
    at[(size_t)le.v0].push_back(ve); if (le.v1 != le.v0) at[(size_t)le.v1].push_back(ve);
  }
  std::map<std::string, int> sig; int multi = 0;
  for (const auto& ves : at) { int t = 0; std::set<std::pair<int, int>> tp; std::set<int> ss;
    for (const VE& x : ves) { if (x.tan) { ++t; tp.insert({x.a, x.b}); } ss.insert(x.a); ss.insert(x.b); }
    if (t < 2 || (t == 2 && ves.size() == 2 && tp.size() == 1)) continue; ++multi;
    if (ves.size() != 3 || t != 2 || ss.size() != 3) continue;
    const VE* o = nullptr; for (const VE& x : ves) if (!x.tan) o = &x; if (!o) continue;
    const CSurf &A = S.at(o->a), &B = S.at(o->b); std::string k = std::string(1, std::min(A.type, B.type)) + std::string(1, std::max(A.type, B.type));
    if (A.type == 'C' && B.type == 'C') {
      const D3 ao = arr(A.ls->o), aa = unitD(arr(A.ls->a)), bo = arr(B.ls->o), ba = unitD(arr(B.ls->a)); const D3 n = crossD(aa, ba);
      k += std::fabs(A.ls->r - B.ls->r) < eps ? " eq" : " uneq";
      k += lenD(n) < 1e-9 ? " parallel" : std::fabs(dotD(bo - ao, n)) / lenD(n) < eps ? " meet" : " skew";
    }
    { // the points of the ridge: in one plane?
      const std::vector<D3> p = edgePoints(in, in.edges[o->edge], 24); bool flat = p.size() >= 4; double worst = 0;
      if (flat) { D3 c{{0, 0, 0}}; for (const D3& x : p) c = c + x * (1.0 / (double)p.size());
        D3 best{{0, 0, 0}}; double bl = 0; for (size_t i = 0; i < p.size(); ++i) for (size_t j = i + 1; j < p.size(); ++j) { const D3 n = crossD(p[i] - c, p[j] - c); if (lenD(n) > bl) { bl = lenD(n); best = n; } }
        if (bl > 0) { const D3 n = unitD(best); for (const D3& x : p) worst = std::max(worst, std::fabs(dotD(x - c, n))); } else worst = 0; }
      k += flat && worst < eps ? " flat" : flat && worst < 1e-4 * diag ? " nearflat" : " curved"; }
    ++sig[k]; }
  std::printf("{\"status\": \"x3census\", \"multi\": %d, \"x3\": {", multi);
  bool first = true; for (const auto& kv : sig) { std::printf("%s\"%s\": %d", first ? "" : ", ", kv.first.c_str(), kv.second); first = false; }
  std::printf("}}\n"); return 0;
}

// ---- freecensus: the tangent edges on free-form surfaces (doubles: a measurement). For every edge between two
// surfaces of which one at least is a B-spline surface (or a surface of extrusion / of revolution kept as one), and
// along which the two faces touch: is the B-spline surface one of the five kinds within a tenth of the tolerance
// (recognize - then it is read as that kind); if not: is the edge a line of constant parameter of the surface (its
// border, a seam of its patches, another such line), what is the other surface, what curve does the file give, how far
// are the points of the edge from the two surfaces (in tolerances) and by what angle do the normals differ there.
static double distAnalytic(const LooseSurface& ls, const D3& p) {
  const D3 o = arr(ls.o), a = unitD(arr(ls.a)), d = p - o; const double h = dotD(d, a), rho = lenD(d - a * h);
  if (ls.kind == 0) return std::fabs(h);
  if (ls.kind == 1) return std::fabs(rho - ls.r);
  if (ls.kind == 2) return std::fabs(lenD(d) - ls.r);
  if (ls.kind == 3) return std::fabs((rho - (ls.r + h * std::tan(ls.ang))) * std::cos(ls.ang));
  return std::fabs(std::hypot(rho - ls.r, h) - ls.r2);
}
static int freeCensus(const LooseBrep& in) {
  const size_t nF = in.faces.size(), nE = in.edges.size(); double lo[3], hi[3]; if (!tbBoxOfBrep(in, lo, hi)) { std::printf("{\"status\": \"nothing\"}\n"); return 0; }
  const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), tol = 1e-5 * diag;
  std::vector<std::vector<int>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) uses[(size_t)u.edge].push_back((int)f);
  std::map<int, CSurf> S; std::map<int, LooseSurface> rec; std::map<char, int> recognised;
  for (const LooseBFace& f : in.faces) { if (f.surf < 0 || f.surf >= (int)in.surfs.size() || S.count(f.surf)) continue;
    CSurf c; c.ls = &in.surfs[(size_t)f.surf]; const LooseSurface& ls = *c.ls;
    c.type = ls.kind == 0 ? 'P' : ls.kind == 1 ? 'C' : ls.kind == 2 ? 'S' : ls.kind == 3 ? 'K' : ls.kind == 4 ? 'T' : ls.nurbs ? 'F' : '?';
    if (ls.kind < 0 && ls.nurbs) {
      LooseSurface r = ls; bool flip = false; bool is = false; try { is = ls.pts.size() >= 6 && step_detail::recognize(r, 0.1 * tol, flip); } catch (const std::exception&) {}
      if (is && r.kind >= 0 && r.kind <= 4) { rec[f.surf] = r; c.type = "pcskt"[r.kind]; ++recognised[c.type]; }
      else { const step_detail::Nurbs& nb = *ls.nurbs;
        try { std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
          for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
          for (const auto& x : nb.xyz) cp.push_back(V3(Q::fromDouble(x[0]), Q::fromDouble(x[1]), Q::fromDouble(x[2])));
          for (double x : nb.w) { w.push_back(Q::fromDouble(x)); if (x != 1) rational = true; }
          if (w.size() != cp.size()) rational = false;
          c.bp = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches();
          for (const BezierPatch& b : c.bp) c.pd.emplace_back(b); c.mates = tb_detail::seamsOf(c.bp); c.ok = true;
        } catch (const std::exception&) { c.ok = false; } } }
    S[f.surf] = std::move(c); }
  for (auto& kv : rec) S[kv.first].ls = &kv.second;  // (a recognised one: measured as the kind it is)
  struct At { bool ok = false; D3 n; double dist = 0; int patch = -1; double u = 0, v = 0; int side = -1; bool mate = false; };
  auto at = [&](const CSurf& c, const D3& p) { At a; const LooseSurface& ls = *c.ls;
    if (ls.kind >= 0) { int w; a.ok = normalAt(c, p, a.n, w); a.dist = distAnalytic(ls, p); return a; }
    if (!c.ok) return a; const steptb_detail::SFoot f = steptb_detail::footOn(c.pd, p); if (f.patch < 0) return a; a.ok = true; a.n = unitD(f.N); a.dist = f.dist; a.patch = f.patch; a.u = f.u; a.v = f.v;
    const double e = 1e-6; if (f.v < e) a.side = 0; else if (f.u > 1 - e) a.side = 1; else if (f.v > 1 - e) a.side = 2; else if (f.u < e) a.side = 3; if (a.side >= 0) a.mate = c.mates[(size_t)f.patch][(size_t)a.side].patch >= 0; return a; };
  std::map<std::string, int> kinds; int tangFree = 0, tangRecognised = 0, tangAnalytic = 0, unknown = 0;
  for (size_t e = 0; e < nE; ++e) {
    if (uses[e].size() != 2) continue; const LooseEdge& le = in.edges[e]; if (le.v0 < 0 || le.v1 < 0) continue;
    const int sa = in.faces[(size_t)uses[e][0]].surf, sb = in.faces[(size_t)uses[e][1]].surf; if (sa == sb) continue;
    const CSurf *A = &S.at(sa), *B = &S.at(sb); const bool fa = A->type == 'F', fb = B->type == 'F';
    const std::vector<D3> p = tbEdgePoints(in, le, 8); if (p.size() < 3) continue;
    double smax = 0, dA = 0, dB = 0; bool ok = true; std::vector<At> xa, xb;
    for (size_t i = 1; i + 1 < p.size() && ok; ++i) { const At a = at(*A, p[i]), b = at(*B, p[i]); if (!a.ok || !b.ok) { ok = false; break; } smax = std::max(smax, lenD(crossD(a.n, b.n))); dA = std::max(dA, a.dist); dB = std::max(dB, b.dist); xa.push_back(a); xb.push_back(b); }
    if (!ok) { ++unknown; continue; }
    if (!(smax < 0.0175)) continue;
    const bool ra = std::islower((unsigned char)A->type) != 0, rb = std::islower((unsigned char)B->type) != 0;
    if (!fa && !fb) { if (ra || rb) ++tangRecognised; else ++tangAnalytic; continue; }
    ++tangFree;
    auto iso = [&](const std::vector<At>& x) -> std::string {  // b: a border of the surface, k: a seam of its patches, i: another line of constant parameter, x: none
      bool allSide = true, anyBorder = false; for (const At& a : x) { if (a.side < 0) allSide = false; else if (!a.mate) anyBorder = true; }
      if (allSide) return anyBorder ? "b" : "k";
      bool cu = true, cv = true; for (const At& a : x) { if (std::fabs(a.u - x[0].u) > 1e-6) cu = false; if (std::fabs(a.v - x[0].v) > 1e-6) cv = false; }
      return cu || cv ? "i" : "x"; };
    const LooseCurve* c = le.curve >= 0 && le.curve < (int)in.curves.size() ? &in.curves[(size_t)le.curve] : nullptr;
    const char* ck = le.curve == -2 ? "line" : !c ? "?" : c->kind == 0 ? "line" : c->kind == 1 ? "circle" : c->kind == 2 ? "bspline" : "other";
    const double worst = std::max(dA, dB) / tol; const char* pos = worst <= 0.01 ? "pos<=0.01tol" : worst <= 1 ? "pos<=tol" : "pos>tol";
    const char* ang = smax <= 1e-7 ? "ang<=1e-7" : smax <= 1e-5 ? "ang<=1e-5" : smax <= 1e-3 ? "ang<=1e-3" : "ang>1e-3";
    std::string key = fa && fb ? "F(" + iso(xa) + ")-F(" + iso(xb) + ")" : fa ? "F(" + iso(xa) + ")-" + std::string(1, (char)std::toupper((unsigned char)B->type)) : "F(" + iso(xb) + ")-" + std::string(1, (char)std::toupper((unsigned char)A->type));
    ++kinds[key + " " + ck + " " + pos + " " + ang];
  }
  std::printf("{\"status\": \"freecensus\", \"faces\": %zu, \"tangent_free\": %d, \"tangent_recognised\": %d, \"tangent_analytic\": %d, \"unknown\": %d, \"recognised\": {", nF, tangFree, tangRecognised, tangAnalytic, unknown);
  bool first = true; for (const auto& kv : recognised) { std::printf("%s\"%c\": %d", first ? "" : ", ", kv.first, kv.second); first = false; }
  std::printf("}, \"kinds\": {"); first = true; for (const auto& kv : kinds) { std::printf("%s\"%s\": %d", first ? "" : ", ", kv.first.c_str(), kv.second); first = false; }
  std::printf("}}\n"); return 0;
}

// ---- rowcensus: the tangent edges along a BORDER of a free-form surface whose other surface has an equation (doubles:
// a measurement). What the surface is in the file, its degrees, what curve its border row is (a line, a circle, another
// curve), how that lies to the other surface, how far the border and the row of control points next to it are from
// touching.
static int rowCensus(const LooseBrep& in) {
  const size_t nF = in.faces.size(), nE = in.edges.size(); double lo[3], hi[3]; if (!tbBoxOfBrep(in, lo, hi)) { std::printf("{\"status\": \"nothing\"}\n"); return 0; }
  const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), tol = 1e-5 * diag;
  std::vector<std::vector<int>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) uses[(size_t)u.edge].push_back((int)f);
  std::map<int, CSurf> S; std::map<int, LooseSurface> rec;
  for (const LooseBFace& f : in.faces) { if (f.surf < 0 || f.surf >= (int)in.surfs.size() || S.count(f.surf)) continue;
    CSurf c; c.ls = &in.surfs[(size_t)f.surf]; const LooseSurface& ls = *c.ls;
    c.type = ls.kind == 0 ? 'P' : ls.kind == 1 ? 'C' : ls.kind == 2 ? 'S' : ls.kind == 3 ? 'K' : ls.kind == 4 ? 'T' : ls.nurbs ? 'F' : '?';
    if (ls.kind < 0 && ls.nurbs) {
      LooseSurface r = ls; bool flip = false; bool is = false; try { is = ls.pts.size() >= 6 && step_detail::recognize(r, 0.1 * tol, flip); } catch (const std::exception&) {}
      if (is && r.kind >= 0 && r.kind <= 4) { rec[f.surf] = r; c.type = "PCSKT"[r.kind]; }
      else { const step_detail::Nurbs& nb = *ls.nurbs;
        try { std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
          for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
          for (const auto& x : nb.xyz) cp.push_back(V3(Q::fromDouble(x[0]), Q::fromDouble(x[1]), Q::fromDouble(x[2])));
          for (double x : nb.w) { w.push_back(Q::fromDouble(x)); if (x != 1) rational = true; }
          if (w.size() != cp.size()) rational = false;
          c.bp = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches();
          for (const BezierPatch& b : c.bp) c.pd.emplace_back(b); c.mates = tb_detail::seamsOf(c.bp); c.ok = true;
        } catch (const std::exception&) { c.ok = false; } } }
    S[f.surf] = std::move(c); }
  for (auto& kv : rec) S[kv.first].ls = &kv.second;
  std::map<std::string, int> kinds; int other = 0;
  for (size_t e = 0; e < nE; ++e) {
    if (uses[e].size() != 2) continue; const LooseEdge& le = in.edges[e]; if (le.v0 < 0 || le.v1 < 0) continue;
    const int sa = in.faces[(size_t)uses[e][0]].surf, sb = in.faces[(size_t)uses[e][1]].surf; if (sa == sb) continue;
    const CSurf *A = &S.at(sa), *B = &S.at(sb); if (A->type != 'F') std::swap(A, B); if (A->type != 'F' || !A->ok) continue;
    const std::vector<D3> p = tbEdgePoints(in, le, 8); if (p.size() < 3) continue;
    double smax = 0; bool ok = true; int side = -2, patch0 = -1;
    for (size_t i = 1; i + 1 < p.size() && ok; ++i) {
      const steptb_detail::SFoot f = steptb_detail::footOn(A->pd, p[i]); if (f.patch < 0) { ok = false; break; } D3 nb; int w;
      if (B->type == 'F') { if (!B->ok) { ok = false; break; } const steptb_detail::SFoot g = steptb_detail::footOn(B->pd, p[i]); if (g.patch < 0) { ok = false; break; } nb = unitD(g.N); } else if (!normalAt(*B, p[i], nb, w)) { ok = false; break; }
      smax = std::max(smax, lenD(crossD(unitD(f.N), nb)));
      const double ee = 1e-6; int sd = -1; if (f.v < ee) sd = 0; else if (f.u > 1 - ee) sd = 1; else if (f.v > 1 - ee) sd = 2; else if (f.u < ee) sd = 3;
      if (sd >= 0 && A->mates[(size_t)f.patch][(size_t)sd].patch >= 0) sd = -1;
      if (side == -2) { side = sd; patch0 = f.patch; } else if (side != sd) side = -1;
    }
    if (!ok || !(smax < 0.0175)) continue;
    if (B->type == 'F' || side < 0) { ++other; continue; }
    const LooseSurface& ls = *A->ls; const step_detail::Nurbs& nb = *ls.nurbs; const LooseSurface& bs = *B->ls;
    // the border row and the next one (control points of the B-spline surface)
    std::vector<D3> row, nxt; const bool alongV = side == 3 || side == 1; const int n = alongV ? nb.nv : nb.nu, m = alongV ? nb.nu : nb.nv; if (m < 2 || (int)nb.xyz.size() != nb.nu * nb.nv) continue;
    const int i0 = (side == 3 || side == 0) ? 0 : m - 1, i1 = (side == 3 || side == 0) ? 1 : m - 2;
    for (int j = 0; j < n; ++j) { const auto& a = alongV ? nb.xyz[(size_t)(i0 * nb.nv + j)] : nb.xyz[(size_t)(j * nb.nv + i0)]; const auto& b = alongV ? nb.xyz[(size_t)(i1 * nb.nv + j)] : nb.xyz[(size_t)(j * nb.nv + i1)]; row.push_back({a[0], a[1], a[2]}); nxt.push_back({b[0], b[1], b[2]}); }
    bool rational = false; for (double x : nb.w) if (x != 1) rational = true;
    // the border curve, sampled
    const std::vector<double>& ka = alongV ? nb.kv : nb.ku; const std::vector<double>& kb = alongV ? nb.ku : nb.kv; const int da = alongV ? nb.dv : nb.du, db = alongV ? nb.du : nb.dv;
    const double t0 = ka[(size_t)da], t1 = ka[(size_t)n], s0 = (side == 3 || side == 0) ? kb[(size_t)db] : kb[(size_t)m];
    std::vector<D3> q; for (int i = 0; i <= 16; ++i) { double x[3]; const double t = t0 + (t1 - t0) * i / 16.0; if (alongV) nb.eval(s0, t, x); else nb.eval(t, s0, x); q.push_back({x[0], x[1], x[2]}); }
    double rowDev = 0, tang = 0; for (const D3& x : q) { rowDev = std::max(rowDev, distAnalytic(bs, x)); const steptb_detail::SFoot f = steptb_detail::footOn(A->pd, x); D3 nB; int w; if (f.patch >= 0 && normalAt(*B, x, nB, w)) tang = std::max(tang, lenD(crossD(unitD(f.N), nB))); }
    // what curve: a line (the control points on one line), a circle (the sampled points on one), another
    std::string shape = "curve", rel; const D3 ba = unitD(arr(bs.a)), bo = arr(bs.o);
    { const D3 d = q.back() - q.front(); const double L = lenD(d); double dev = 0; if (L > 1e-9 * diag) { const D3 u = d * (1 / L); for (const D3& x : row) { const D3 w = x - q.front(); dev = std::max(dev, lenD(w - u * dotD(w, u))); } if (dev <= 1e-9 * diag) { shape = "line"; const double c = std::fabs(dotD(u, ba)); rel = c > 1 - 1e-12 ? "par" : c < 1e-9 ? "perp" : "skew"; } }
      if (shape != "line") { const D3 a = q[0], b = q[5], c = q[11]; const D3 nn = crossD(b - a, c - a); const double ln = lenD(nn);
        if (ln > 1e-12 * diag * diag) { const D3 nz = nn * (1 / ln); const D3 ab = b - a, ac = c - a; const double d1 = dotD(ab, ab), d2 = dotD(ac, ac); const D3 ctr = a + (crossD(nn, ab) * d2 - crossD(nn, ac) * d1) * (1 / (2 * ln * ln)); const double R = lenD(a - ctr); double cd = 0;
          for (const D3& x : q) { const D3 w = x - ctr; cd = std::max(cd, std::max(std::fabs(dotD(w, nz)), std::fabs(lenD(w) - R))); }
          if (cd <= 1e-7 * diag) { shape = cd <= 1e-12 * diag ? "circle" : cd <= 1e-9 * diag ? "circle~9" : "circle~7"; const double c2 = std::fabs(dotD(nz, ba)); const D3 w = ctr - bo; const double off = lenD(w - ba * dotD(w, ba));
            rel = c2 > 1 - 1e-10 ? (off <= 1e-7 * diag ? "coax" : "par") : c2 < 1e-7 ? "merid" : "skew"; } } } }
    const double nextDev = [&] { double d = 0; if (bs.kind == 0) for (const D3& x : nxt) d = std::max(d, distAnalytic(bs, x)); return d; }();
    auto cls = [&](double x) { return x <= 1e-3 * tol ? "<=.001tol" : x <= 0.1 * tol ? "<=.1tol" : x <= tol ? "<=tol" : ">tol"; };
    const char* ang = tang <= 1e-9 ? "ang<=1e-9" : tang <= 1e-7 ? "ang<=1e-7" : tang <= 1e-5 ? "ang<=1e-5" : "ang>1e-5";
    const std::string ty = ls.type == "SURFACE_OF_REVOLUTION" ? "REV" : ls.type == "SURFACE_OF_LINEAR_EXTRUSION" ? "EXT" : "BSP";
    std::string key = ty + ":" + std::to_string(da) + "x" + std::to_string(db) + (rational ? "r" : "p") + " " + std::string(1, B->type) + " " + shape + (rel.empty() ? "" : "/" + rel) + " row" + cls(rowDev) + " " + ang + (bs.kind == 0 ? std::string(" next") + cls(nextDev) : std::string());
    ++kinds[key]; (void)patch0;
    if (std::getenv("GEONEL_ROWDBG")) { std::printf("dbg %s | edge %zu side %d | B kind %d o %.9g %.9g %.9g a %.9g %.9g %.9g r %.9g r2 %.9g ang %.9g\n  knots:", key.c_str(), e, side, bs.kind, bo[0], bo[1], bo[2], ba[0], ba[1], ba[2], bs.r, bs.r2, bs.ang); for (double x : ka) std::printf(" %.6g", x); std::printf("\n");
      for (int j = 0; j < n; ++j) { const size_t i = alongV ? (size_t)(i0 * nb.nv + j) : (size_t)(j * nb.nv + i0), i2 = alongV ? (size_t)(i1 * nb.nv + j) : (size_t)(j * nb.nv + i1); std::printf("  row %.12g %.12g %.12g w %.12g | next %.12g %.12g %.12g w %.12g\n", row[(size_t)j][0], row[(size_t)j][1], row[(size_t)j][2], nb.w.size() > i ? nb.w[i] : 1.0, nxt[(size_t)j][0], nxt[(size_t)j][1], nxt[(size_t)j][2], nb.w.size() > i2 ? nb.w[i2] : 1.0); } }
  }
  std::printf("{\"status\": \"rowcensus\", \"faces\": %zu, \"other\": %d, \"kinds\": {", nF, other);
  bool first = true; for (const auto& kv : kinds) { std::printf("%s\"%s\": %d", first ? "" : ", ", kv.first.c_str(), kv.second); first = false; }
  std::printf("}}\n"); return 0;
}

// ---- railcensus: the tangent edges along a BORDER of a free-form surface, one record per edge (doubles: a measurement
// made before anything is built). What curve the border is (a line, a circle, a conic in a plane, another curve in a
// plane, a curve in space), how far it is from the other surface, and - the question of step_tb_tangent_rail.hpp - how
// well ONE polynomial curve in the parameters of the other surface (a plane's two coordinates; a cylinder's half-angle
// tangent and height; ...) of degree q follows the whole border: the largest distance in space, in tolerances, for
// several q. For an edge between two free-form surfaces: is it a border of both, and do the two border rows agree.
namespace railc {
static const double PI = 3.14159265358979323846;
struct Cheb { int N; std::vector<double> x; explicit Cheb(int n) : N(n) { for (int j = 0; j < n; ++j) x.push_back(std::cos(PI * (j + 0.5) / n)); }
  double tau(int j) const { return 0.5 * (1 - x[(size_t)j]); }
  std::vector<double> coef(const std::vector<double>& f, int q) const { std::vector<double> c((size_t)q + 1, 0.0); for (int k = 0; k <= q; ++k) { double s = 0; for (int j = 0; j < N; ++j) s += f[(size_t)j] * std::cos(k * PI * (j + 0.5) / N); c[(size_t)k] = (k ? 2.0 : 1.0) * s / N; } return c; }
  static double eval(const std::vector<double>& c, double tau) { const double x = std::max(-1.0, std::min(1.0, 1 - 2 * tau)), th = std::acos(x); double s = 0; for (size_t k = 0; k < c.size(); ++k) s += c[k] * std::cos(k * th); return s; } };
// the eigenvector of the smallest eigenvalue of a symmetric 6 x 6 matrix (Jacobi)
static void smallest6(double A[6][6], double v[6]) {
  double V[6][6]; for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) V[i][j] = i == j;
  for (int sweep = 0; sweep < 60; ++sweep) { double off = 0; for (int i = 0; i < 6; ++i) for (int j = i + 1; j < 6; ++j) off += A[i][j] * A[i][j]; if (off < 1e-300) break;
    for (int p = 0; p < 6; ++p) for (int q = p + 1; q < 6; ++q) { if (std::fabs(A[p][q]) < 1e-300) continue; const double th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = (th >= 0 ? 1 : -1) / (std::fabs(th) + std::sqrt(th * th + 1)), c = 1 / std::sqrt(t * t + 1), s = t * c;
      for (int k = 0; k < 6; ++k) { const double a = A[k][p], b = A[k][q]; A[k][p] = c * a - s * b; A[k][q] = s * a + c * b; }
      for (int k = 0; k < 6; ++k) { const double a = A[p][k], b = A[q][k]; A[p][k] = c * a - s * b; A[q][k] = s * a + c * b; }
      for (int k = 0; k < 6; ++k) { const double a = V[k][p], b = V[k][q]; V[k][p] = c * a - s * b; V[k][q] = s * a + c * b; } } }
  int m = 0; for (int i = 1; i < 6; ++i) if (A[i][i] < A[m][m]) m = i; for (int k = 0; k < 6; ++k) v[k] = V[k][m];
}
}
static int railCensus(const LooseBrep& in) {
  using namespace railc;
  const size_t nF = in.faces.size(), nE = in.edges.size(); double lo[3], hi[3]; if (!tbBoxOfBrep(in, lo, hi)) { std::printf("{\"status\": \"nothing\"}\n"); return 0; }
  const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), tol = 1e-5 * diag;
  std::vector<std::vector<int>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) uses[(size_t)u.edge].push_back((int)f);
  std::map<int, CSurf> S; std::map<int, LooseSurface> rec;
  for (const LooseBFace& f : in.faces) { if (f.surf < 0 || f.surf >= (int)in.surfs.size() || S.count(f.surf)) continue;
    CSurf c; c.ls = &in.surfs[(size_t)f.surf]; const LooseSurface& ls = *c.ls;
    c.type = ls.kind == 0 ? 'P' : ls.kind == 1 ? 'C' : ls.kind == 2 ? 'S' : ls.kind == 3 ? 'K' : ls.kind == 4 ? 'T' : ls.nurbs ? 'F' : '?';
    if (ls.kind < 0 && ls.nurbs) {
      LooseSurface r = ls; bool flip = false; bool is = false; try { is = ls.pts.size() >= 6 && step_detail::recognize(r, 0.1 * tol, flip); } catch (const std::exception&) {}
      if (is && r.kind >= 0 && r.kind <= 4) { rec[f.surf] = r; c.type = "PCSKT"[r.kind]; }
      else { const step_detail::Nurbs& nb = *ls.nurbs;
        try { std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
          for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
          for (const auto& x : nb.xyz) cp.push_back(V3(Q::fromDouble(x[0]), Q::fromDouble(x[1]), Q::fromDouble(x[2])));
          for (double x : nb.w) { w.push_back(Q::fromDouble(x)); if (x != 1) rational = true; }
          if (w.size() != cp.size()) rational = false;
          c.bp = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches();
          for (const BezierPatch& b : c.bp) c.pd.emplace_back(b); c.mates = tb_detail::seamsOf(c.bp); c.ok = true;
        } catch (const std::exception&) { c.ok = false; } } }
    S[f.surf] = std::move(c); }
  for (auto& kv : rec) S[kv.first].ls = &kv.second;
  // on which border of the free-form surface A the points p lie (all of them on one): its side; -1: none; -2: not found
  auto sideOn = [&](const CSurf& A, const std::vector<D3>& p) { bool can[4] = {true, true, true, true};
    for (size_t i = 1; i + 1 < p.size(); ++i) { const steptb_detail::SFoot f = steptb_detail::footOn(A.pd, p[i]); if (f.patch < 0) return -2; const double ee = 1e-6; bool on[4] = {f.v < ee, f.u > 1 - ee, f.v > 1 - ee, f.u < ee};
      for (int sd = 0; sd < 4; ++sd) { if (on[sd] && A.mates[(size_t)f.patch][(size_t)sd].patch >= 0) on[sd] = false; can[sd] = can[sd] && on[sd]; } }
    for (int sd = 0; sd < 4; ++sd) if (can[sd]) return sd;
    return -1; };
  struct Border { const step_detail::Nurbs* nb; bool alongV, first; int n, m, da, db; double t0, t1, s0; };
  auto borderOf = [&](const CSurf& A, int side) { Border b; b.nb = A.ls->nurbs.get(); const step_detail::Nurbs& nb = *b.nb; b.alongV = side == 3 || side == 1; b.first = side == 3 || side == 0; b.n = b.alongV ? nb.nv : nb.nu; b.m = b.alongV ? nb.nu : nb.nv; b.da = b.alongV ? nb.dv : nb.du; b.db = b.alongV ? nb.du : nb.dv;
    const std::vector<double>& ka = b.alongV ? nb.kv : nb.ku; const std::vector<double>& kb = b.alongV ? nb.ku : nb.kv; b.t0 = ka[(size_t)b.da]; b.t1 = ka[(size_t)b.n]; b.s0 = b.first ? kb[(size_t)b.db] : kb[(size_t)b.m]; return b; };
  auto pointOn = [&](const Border& b, double tau) { double x[3]; const double t = b.t0 + (b.t1 - b.t0) * tau; if (b.alongV) b.nb->eval(b.s0, t, x); else b.nb->eval(t, b.s0, x); return D3{{x[0], x[1], x[2]}}; };
  auto rowPt = [&](const Border& b, int row, int j) { const int i = b.first ? row : b.m - 1 - row; const size_t k = b.alongV ? (size_t)(i * b.nb->nv + j) : (size_t)(j * b.nb->nv + i); const auto& a = b.nb->xyz[k]; return std::make_pair(D3{{a[0], a[1], a[2]}}, b.nb->w.size() > k ? b.nb->w[k] : 1.0); };
  std::printf("{\"status\": \"railcensus\", \"faces\": %zu, \"tol\": %.4g, \"edges\": [", nF, tol); bool firstOut = true;
  const Cheb ch(96); const int qs[] = {2, 3, 4, 5, 6, 8, 10, 12, 16}; const int nq = 9;
  for (size_t e = 0; e < nE; ++e) {
    if (uses[e].size() != 2) continue; const LooseEdge& le = in.edges[e]; if (le.v0 < 0 || le.v1 < 0) continue;
    const int sa = in.faces[(size_t)uses[e][0]].surf, sb = in.faces[(size_t)uses[e][1]].surf; if (sa == sb) continue;
    const CSurf *A = &S.at(sa), *B = &S.at(sb); int ia = sa, ib = sb; if (A->type != 'F') { std::swap(A, B); std::swap(ia, ib); } if (A->type != 'F' || !A->ok) continue;
    const std::vector<D3> p = tbEdgePoints(in, le, 8); if (p.size() < 3) continue;
    double smax = 0; bool ok = true;
    for (size_t i = 1; i + 1 < p.size() && ok; ++i) {
      const steptb_detail::SFoot f = steptb_detail::footOn(A->pd, p[i]); if (f.patch < 0) { ok = false; break; } D3 nb; int w;
      if (B->type == 'F') { if (!B->ok) { ok = false; break; } const steptb_detail::SFoot g = steptb_detail::footOn(B->pd, p[i]); if (g.patch < 0) { ok = false; break; } nb = unitD(g.N); } else if (!normalAt(*B, p[i], nb, w)) { ok = false; break; }
      smax = std::max(smax, lenD(crossD(unitD(f.N), nb)));
    }
    if (!ok || !(smax < 0.0175)) continue;
    const int side = sideOn(*A, p), sideB = B->type == 'F' ? sideOn(*B, p) : -9;
    std::printf("%s{\"e\": %zu, \"sF\": %d, \"side\": %d, \"B\": \"%c\", \"sB\": %d, \"ang\": %.3g", firstOut ? "" : ", ", e, ia, side, B->type, ib, smax); firstOut = false;
    if (B->type == 'F') {
      std::printf(", \"sideB\": %d", sideB);
      if (side >= 0 && sideB >= 0) { const Border a = borderOf(*A, side), b = borderOf(*B, sideB); const bool sameShape = a.n == b.n && a.da == b.da; double rowDist = -1, curveDist = 0;
        // the two border curves at the same share of their parameters (either way round); the two rows point by point
        std::vector<D3> qa, qb; for (int i = 0; i <= 64; ++i) { qa.push_back(pointOn(a, i / 64.0)); qb.push_back(pointOn(b, i / 64.0)); }
        double dsame = 0, drev = 0; for (int i = 0; i <= 64; ++i) { dsame = std::max(dsame, lenD(qa[(size_t)i] - qb[(size_t)i])); drev = std::max(drev, lenD(qa[(size_t)i] - qb[(size_t)(64 - i)])); } curveDist = std::min(dsame, drev);
        if (sameShape) { double d0 = 0, d1 = 0; for (int j = 0; j < a.n; ++j) { d0 = std::max(d0, lenD(rowPt(a, 0, j).first - rowPt(b, 0, j).first)); d1 = std::max(d1, lenD(rowPt(a, 0, j).first - rowPt(b, 0, a.n - 1 - j).first)); } rowDist = std::min(d0, d1); }
        const double la = lenD(qa.front() - qa.back()), lb = lenD(qb.front() - qb.back());
        std::printf(", \"degA\": \"%dx%d\", \"degB\": \"%dx%d\", \"nA\": %d, \"nB\": %d, \"same_param\": %.3g, \"rows\": %.3g, \"chordA\": %.3g, \"chordB\": %.3g", a.da, a.db, b.da, b.db, a.n, b.n, curveDist / tol, rowDist < 0 ? -1.0 : rowDist / tol, la / diag, lb / diag); }
      std::printf("}"); continue;
    }
    if (side < 0) { std::printf("}"); continue; }
    const Border b = borderOf(*A, side); const LooseSurface& bs = *B->ls; const D3 ba = unitD(arr(bs.a)), bo = arr(bs.o);
    bool rational = false, ratAlong = false; for (double x : b.nb->w) if (x != 1) rational = true; { const double w0 = rowPt(b, 0, 0).second; for (int j = 0; j < b.n; ++j) if (std::fabs(rowPt(b, 0, j).second - w0) > 1e-12 * w0) ratAlong = true; }
    int spans = 0; { const std::vector<double>& ka = b.alongV ? b.nb->kv : b.nb->ku; for (int s = b.da; s < b.n; ++s) if (ka[(size_t)s] < ka[(size_t)s + 1]) ++spans; }
    std::vector<D3> q; const int NS = 128; for (int i = 0; i <= NS; ++i) q.push_back(pointOn(b, i / (double)NS));
    double len = 0; for (int i = 0; i < NS; ++i) len += lenD(q[(size_t)i + 1] - q[(size_t)i]);
    double rowDev = 0; for (const D3& x : q) rowDev = std::max(rowDev, distAnalytic(bs, x));
    // the shape
    std::string shape = "space"; double planeDev = -1, conicDev = -1;
    if (len < 1e-7 * diag) shape = "point";
    else { const D3 d = q.back() - q.front(); const double L = lenD(d); double dev = 1e300; if (L > 1e-9 * diag) { const D3 u = d * (1 / L); dev = 0; for (const D3& x : q) { const D3 w = x - q.front(); dev = std::max(dev, lenD(w - u * dotD(w, u))); } }
      if (dev <= 0.1 * tol) shape = "line";
      else {  // the plane through three points far apart
        D3 nn{{0, 0, 0}}; double best = 0; for (int i : {NS / 4, NS / 3, NS / 2, 2 * NS / 3, 3 * NS / 4}) { const D3 c = crossD(q[(size_t)i] - q[0], q.back() - q[(size_t)i]); if (lenD(c) > best) { best = lenD(c); nn = c; } }
        if (best > 1e-12 * diag * diag) { const D3 nz = nn * (1 / best); planeDev = 0; for (const D3& x : q) planeDev = std::max(planeDev, std::fabs(dotD(x - q[0], nz)));
          if (planeDev <= 0.1 * tol) { shape = "planar";
            const D3 e1 = unitD(q[(size_t)(NS / 2)] - q[0]), e2 = crossD(nz, e1); double M[6][6]; for (auto& r : M) for (double& x : r) x = 0; std::vector<std::array<double, 2>> xy; double sc = 0; for (const D3& x : q) { const D3 w = x - q[(size_t)(NS / 2)]; xy.push_back({dotD(w, e1), dotD(w, e2)}); sc = std::max(sc, std::max(std::fabs(xy.back()[0]), std::fabs(xy.back()[1]))); }
            for (auto& z : xy) { z[0] /= sc; z[1] /= sc; const double r[6] = {z[0] * z[0], z[0] * z[1], z[1] * z[1], z[0], z[1], 1}; for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) M[i][j] += r[i] * r[j]; }
            double v[6]; smallest6(M, v); conicDev = 0; for (const auto& z : xy) { const double f = v[0] * z[0] * z[0] + v[1] * z[0] * z[1] + v[2] * z[1] * z[1] + v[3] * z[0] + v[4] * z[1] + v[5], gx = 2 * v[0] * z[0] + v[1] * z[1] + v[3], gy = v[1] * z[0] + 2 * v[2] * z[1] + v[4]; conicDev = std::max(conicDev, std::fabs(f) / std::max(1e-300, std::hypot(gx, gy)) * sc); }
            if (conicDev <= 0.1 * tol) { shape = "conic"; const D3 a = q[0], bb = q[(size_t)(5 * NS / 16)], c = q[(size_t)(11 * NS / 16)]; const D3 n2 = crossD(bb - a, c - a); const double ln = lenD(n2); if (ln > 0) { const D3 ab = bb - a, ac = c - a; const D3 ctr = a + (crossD(n2, ab) * dotD(ac, ac) - crossD(n2, ac) * dotD(ab, ab)) * (1 / (2 * ln * ln)); const double R = lenD(a - ctr); double cd = 0; for (const D3& x : q) cd = std::max(cd, std::fabs(lenD(x - ctr) - R)); if (cd <= 0.1 * tol) shape = "circle"; } } } } } }
    // one polynomial curve in the parameters of the other surface: the largest distance in space, for several degrees
    std::vector<double> res; double turn = 0; bool fitOk = shape != "point";
    if (fitOk) {
      std::vector<D3> nodes; for (int j = 0; j < ch.N; ++j) nodes.push_back(pointOn(b, ch.tau(j)));
      const D3 mid = q[(size_t)(NS / 2)]; const D3 wm = mid - bo; D3 e1 = wm - ba * dotD(wm, ba); if (lenD(e1) < 1e-9 * diag) e1 = std::fabs(ba[0]) < 0.9 ? crossD(ba, D3{{1, 0, 0}}) : crossD(ba, D3{{0, 1, 0}}); e1 = unitD(e1); const D3 e2 = crossD(ba, e1);
      // (the angle about the axis, followed along the border from its middle)
      if (bs.kind != 0 && bs.kind != 2) { std::vector<double> th(q.size()); for (size_t i = 0; i < q.size(); ++i) { const D3 w = q[i] - bo; th[i] = std::atan2(dotD(w, e2), dotD(w, e1)); }
        double off = 0, prev = th[(size_t)(NS / 2)]; turn = std::fabs(prev);
        for (int i = NS / 2 + 1; i <= NS; ++i) { const double d = th[(size_t)i] - th[(size_t)i - 1]; if (d > PI) off -= 2 * PI; if (d < -PI) off += 2 * PI; turn = std::max(turn, std::fabs(th[(size_t)i] + off)); } off = 0;
        for (int i = NS / 2 - 1; i >= 0; --i) { const double d = th[(size_t)i] - th[(size_t)i + 1]; if (d > PI) off -= 2 * PI; if (d < -PI) off += 2 * PI; turn = std::max(turn, std::fabs(th[(size_t)i] + off)); } }
      if (turn > 0.9 * PI) fitOk = false;
      if (fitOk) {
        std::vector<std::vector<double>> par(2, std::vector<double>((size_t)ch.N)); int deg2[2] = {1, 1};  // (deg2: the degree of the fit of a parameter, in units of q)
        const double tanA = bs.kind == 3 ? std::tan(bs.ang) : 0; const D3 tip = bs.kind == 3 && std::fabs(tanA) > 1e-12 ? bo - ba * (bs.r / tanA) : bo;
        D3 pole = ba, s1 = e1, s2 = e2; if (bs.kind == 2) { pole = unitD(mid - bo) * -1.0; s1 = std::fabs(pole[0]) < 0.9 ? unitD(crossD(pole, D3{{1, 0, 0}})) : unitD(crossD(pole, D3{{0, 1, 0}})); s2 = crossD(pole, s1); }
        double phi0 = 0; if (bs.kind == 4) { const D3 w = mid - bo; phi0 = std::atan2(dotD(w, ba), std::hypot(dotD(w, e1), dotD(w, e2)) - bs.r); }
        for (int j = 0; j < ch.N; ++j) { const D3 w = nodes[(size_t)j] - bo; const double h = dotD(w, ba), x = dotD(w, e1), y = dotD(w, e2), t = std::tan(0.5 * std::atan2(y, x));
          if (bs.kind == 0) { par[0][(size_t)j] = x; par[1][(size_t)j] = y; }
          else if (bs.kind == 1) { par[0][(size_t)j] = t; par[1][(size_t)j] = h * (1 + t * t); }
          else if (bs.kind == 3) { par[0][(size_t)j] = t; par[1][(size_t)j] = dotD(nodes[(size_t)j] - tip, ba) * (1 + t * t); }
          else if (bs.kind == 2) { const D3 u = unitD(w); const double den = 1 - dotD(u, pole); par[0][(size_t)j] = dotD(u, s1) / den; par[1][(size_t)j] = dotD(u, s2) / den; }
          else { par[0][(size_t)j] = t; double ph = std::atan2(h, std::hypot(x, y) - bs.r) - phi0; while (ph > PI) ph -= 2 * PI; while (ph < -PI) ph += 2 * PI; par[1][(size_t)j] = std::tan(0.5 * ph); } }
        if (bs.kind == 1 || bs.kind == 3) deg2[1] = 2;
        auto point = [&](const double* a) -> D3 {
          if (bs.kind == 0) return bo + e1 * a[0] + e2 * a[1];
          if (bs.kind == 2) { const double d = 1 + a[0] * a[0] + a[1] * a[1]; return bo + (s1 * (2 * a[0]) + s2 * (2 * a[1]) + pole * (a[0] * a[0] + a[1] * a[1] - 1)) * (bs.r / d); }
          const double t = a[0], W = 1 + t * t, c = (1 - t * t) / W, s = 2 * t / W;
          if (bs.kind == 1) return bo + ba * (a[1] / W) + (e1 * c + e2 * s) * bs.r;
          if (bs.kind == 3) { const double z = a[1] / W; return tip + ba * z + (e1 * c + e2 * s) * (z * tanA); }
          const double t2 = a[1], W2 = 1 + t2 * t2, c2 = (1 - t2 * t2) / W2, s2b = 2 * t2 / W2, cph = c2 * std::cos(phi0) - s2b * std::sin(phi0), sph = s2b * std::cos(phi0) + c2 * std::sin(phi0);
          return bo + (e1 * c + e2 * s) * (bs.r + bs.r2 * cph) + ba * (bs.r2 * sph); };
        for (int qi = 0; qi < nq; ++qi) { const int qd = qs[qi]; const std::vector<double> c0 = ch.coef(par[0], std::min(qd * deg2[0], ch.N - 1)), c1 = ch.coef(par[1], std::min(qd * deg2[1], ch.N - 1)); double r = 0;
          for (int i = 0; i <= NS; ++i) { const double tau = i / (double)NS; const double a[2] = {Cheb::eval(c0, tau), Cheb::eval(c1, tau)}; D3 x = point(a), y = q[(size_t)i]; if (bs.kind == 0) y = y - ba * dotD(y - bo, ba); r = std::max(r, lenD(x - y)); }
          res.push_back(r / tol); }
      }
    }
    std::printf(", \"deg\": \"%dx%d%s\", \"rat_along\": %d, \"n\": %d, \"rows\": %d, \"spans\": %d, \"shape\": \"%s\", \"len\": %.3g, \"on\": %.3g, \"plane\": %.3g, \"conic\": %.3g, \"turn\": %.4g, \"fit\": [", b.da, b.db, rational ? "r" : "p", (int)ratAlong, b.n, b.m, spans, shape.c_str(), len / diag, rowDev / tol, planeDev < 0 ? -1.0 : planeDev / tol, conicDev < 0 ? -1.0 : conicDev / tol, turn * 180 / PI);
    for (size_t i = 0; i < res.size(); ++i) std::printf("%s%.3g", i ? ", " : "", res[i]);
    std::printf("]}");
  }
  std::printf("]}\n"); return 0;
}

// ---- ffcensus: every tangent edge that has a B-spline surface on one side or on both, one record per edge (doubles:
// a measurement, 2026-12-10). Between two B-spline surfaces: are the two the same numbers, is the edge a border of
// both, do the two border rows agree (points, weights, knots), are the rows next to the border in line. On one
// B-spline surface and a surface with an equation: where the edge runs in the parameters of the B-spline surface.
static int ffCensus(const LooseBrep& in) {
  const size_t nF = in.faces.size(), nE = in.edges.size(); double lo[3], hi[3]; if (!tbBoxOfBrep(in, lo, hi)) { std::printf("{\"status\": \"nothing\"}\n"); return 0; }
  const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), tol = 1e-5 * diag;
  std::vector<std::vector<int>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) uses[(size_t)u.edge].push_back((int)f);
  std::map<int, char> type; std::map<int, LooseSurface> rec;
  for (const LooseBFace& f : in.faces) { if (f.surf < 0 || f.surf >= (int)in.surfs.size() || type.count(f.surf)) continue; const LooseSurface& ls = in.surfs[(size_t)f.surf];
    char c = ls.kind == 0 ? 'P' : ls.kind == 1 ? 'C' : ls.kind == 2 ? 'S' : ls.kind == 3 ? 'K' : ls.kind == 4 ? 'T' : ls.nurbs ? 'F' : '?';
    if (ls.kind < 0 && ls.nurbs) { LooseSurface r = ls; bool flip = false, is = false; try { is = ls.pts.size() >= 6 && step_detail::recognize(r, 0.1 * tol, flip); } catch (const std::exception&) {} if (is && r.kind >= 0 && r.kind <= 4) { rec[f.surf] = r; c = "PCSKT"[r.kind]; } }
    type[f.surf] = c; }
  auto surfOf = [&](int s) -> const LooseSurface& { const auto it = rec.find(s); return it != rec.end() ? it->second : in.surfs[(size_t)s]; };
  // the nearest point of a B-spline surface in its own parameters (a grid, then Gauss-Newton with differences)
  struct UV { double u, v, d; D3 n; };
  auto ev = [](const step_detail::Nurbs& nb, double u, double v) { double x[3]; nb.eval(u, v, x); return D3{{x[0], x[1], x[2]}}; };
  auto foot = [&](const step_detail::Nurbs& nb, const D3& p) { const double u0 = nb.ku[(size_t)nb.du], u1 = nb.ku[(size_t)nb.nu], v0 = nb.kv[(size_t)nb.dv], v1 = nb.kv[(size_t)nb.nv]; UV b{u0, v0, 1e300, D3{{0, 0, 0}}};
    const int G = 48; for (int i = 0; i <= G; ++i) for (int j = 0; j <= G; ++j) { const double u = u0 + (u1 - u0) * i / G, v = v0 + (v1 - v0) * j / G, d = lenD(ev(nb, u, v) - p); if (d < b.d) { b.u = u; b.v = v; b.d = d; } }
    const double hu = (u1 - u0) * 1e-6, hv = (v1 - v0) * 1e-6;
    for (int it = 0; it < 40; ++it) { const double ua = std::min(std::max(b.u, u0 + hu), u1 - hu), va = std::min(std::max(b.v, v0 + hv), v1 - hv); const D3 X = ev(nb, b.u, b.v), Xu = (ev(nb, ua + hu, b.v) - ev(nb, ua - hu, b.v)) * (1 / (2 * hu)), Xv = (ev(nb, b.u, va + hv) - ev(nb, b.u, va - hv)) * (1 / (2 * hv)), r = p - X;
      const double a11 = dotD(Xu, Xu), a12 = dotD(Xu, Xv), a22 = dotD(Xv, Xv), b1 = dotD(Xu, r), b2 = dotD(Xv, r), det = a11 * a22 - a12 * a12; if (!(std::fabs(det) > 1e-300)) break;
      double du = (b1 * a22 - b2 * a12) / det, dv = (a11 * b2 - a12 * b1) / det; b.u = std::min(std::max(b.u + du, u0), u1); b.v = std::min(std::max(b.v + dv, v0), v1); b.n = unitD(crossD(Xu, Xv)); b.d = lenD(ev(nb, b.u, b.v) - p); if (std::fabs(du) < 1e-13 * (u1 - u0) && std::fabs(dv) < 1e-13 * (v1 - v0)) break; }
    b.u = (b.u - u0) / (u1 - u0); b.v = (b.v - v0) / (v1 - v0); return b; };
  auto normalB = [&](int s, const D3& p, D3& n, double& d) { const LooseSurface& ls = surfOf(s); if (ls.kind < 0) return false; const D3 o = arr(ls.o), a = unitD(arr(ls.a)), w = p - o; const double h = dotD(w, a); const D3 rad = w - a * h; d = distAnalytic(ls, p);
    if (ls.kind == 0) n = a; else if (ls.kind == 1) n = unitD(rad); else if (ls.kind == 2) n = unitD(w); else if (ls.kind == 3) n = unitD(unitD(rad) * std::cos(ls.ang) - a * std::sin(ls.ang)); else n = unitD(w - unitD(rad) * ls.r); return true; };
  // the row of control points of a border: side 0 v = min, 1 u = max, 2 v = max, 3 u = min; row r in from it
  auto row = [&](const step_detail::Nurbs& nb, int side, int r, std::vector<std::array<double, 4>>& out) { out.clear(); const bool alongV = side == 1 || side == 3; const int n = alongV ? nb.nv : nb.nu, m = alongV ? nb.nu : nb.nv; const int i = (side == 0 || side == 3) ? r : m - 1 - r;
    for (int j = 0; j < n; ++j) { const size_t k = alongV ? (size_t)(i * nb.nv + j) : (size_t)(j * nb.nv + i); const auto& a = nb.xyz[k]; out.push_back({a[0], a[1], a[2], nb.w.size() > k ? nb.w[k] : 1.0}); } };
  auto knotsAlong = [&](const step_detail::Nurbs& nb, int side) { std::vector<double> k = (side == 1 || side == 3) ? nb.kv : nb.ku; const double a = k.front(), b = k.back(); for (double& x : k) x = (x - a) / (b - a); return k; };
  std::printf("{\"status\": \"ffcensus\", \"faces\": %zu, \"tol\": %.4g, \"edges\": [", nF, tol); bool first = true;
  for (size_t e = 0; e < nE; ++e) {
    if (uses[e].size() != 2) continue; const LooseEdge& le = in.edges[e]; if (le.v0 < 0 || le.v1 < 0) continue;
    int sa = in.faces[(size_t)uses[e][0]].surf, sb = in.faces[(size_t)uses[e][1]].surf; if (sa == sb) continue; if (type[sa] != 'F') std::swap(sa, sb); if (type[sa] != 'F') continue;
    const step_detail::Nurbs& A = *in.surfs[(size_t)sa].nurbs; const bool ff = type[sb] == 'F';
    const std::vector<D3> p = tbEdgePoints(in, le, 16); if (p.size() < 3) continue;
    std::vector<UV> fa, fb; double smax = 0, dA = 0, dB = 0; bool ok = true;
    for (size_t i = 1; i + 1 < p.size() && ok; ++i) { const UV a = foot(A, p[i]); fa.push_back(a); dA = std::max(dA, a.d); D3 nb; double d = 0;
      if (ff) { const UV b = foot(*in.surfs[(size_t)sb].nurbs, p[i]); fb.push_back(b); nb = b.n; d = b.d; } else if (!normalB(sb, p[i], nb, d)) { ok = false; break; }
      dB = std::max(dB, d); smax = std::max(smax, lenD(crossD(a.n, nb))); }
    if (!ok || !(smax < 0.0175)) continue;
    auto where = [&](const std::vector<UV>& f, int& side) { double ulo = 2, uhi = -1, vlo = 2, vhi = -1; for (const UV& x : f) { ulo = std::min(ulo, x.u); uhi = std::max(uhi, x.u); vlo = std::min(vlo, x.v); vhi = std::max(vhi, x.v); }
      const double ee = 1e-6; side = vhi < ee ? 0 : ulo > 1 - ee ? 1 : vlo > 1 - ee ? 2 : uhi < ee ? 3 : -1; return std::array<double, 4>{{ulo, uhi, vlo, vhi}}; };
    int sideA = -1, sideB = -1; const std::array<double, 4> wa = where(fa, sideA);
    const LooseCurve* c = le.curve >= 0 && le.curve < (int)in.curves.size() ? &in.curves[(size_t)le.curve] : nullptr;
    bool ratA = false; for (double x : A.w) if (x != 1) ratA = true;
    std::printf("%s{\"e\": %zu, \"sA\": %d, \"B\": \"%c\", \"sB\": %d, \"curve\": \"%s\", \"ang\": %.3g, \"dA\": %.3g, \"dB\": %.3g, \"degA\": \"%dx%d%s\", \"nA\": \"%dx%d\", \"sideA\": %d, \"uvA\": [%.6f, %.6f, %.6f, %.6f]", first ? "" : ", ", e, sa, type[sb], sb,
                le.curve == -2 ? "line" : !c ? "?" : c->kind == 0 ? "line" : c->kind == 1 ? "circle" : c->kind == 2 ? "bspline" : "other", smax, dA / tol, dB / tol, A.du, A.dv, ratA ? "r" : "p", A.nu, A.nv, sideA, wa[0], wa[1], wa[2], wa[3]); first = false;
    if (sideA < 0) {  // a line of constant parameter inside? at a knot?
      const bool cu = wa[1] - wa[0] < 1e-6, cv = wa[3] - wa[2] < 1e-6; int knot = 0; if (cu || cv) { const std::vector<double>& k = cu ? A.ku : A.kv; const double t = (cu ? wa[0] : wa[2]) * (k.back() - k.front()) + k.front(); for (double x : k) if (std::fabs(x - t) < 1e-7 * (k.back() - k.front())) ++knot; }
      std::printf(", \"isoA\": \"%s\", \"knotMultA\": %d", cu ? "u" : cv ? "v" : "", knot); }
    if (ff) { const step_detail::Nurbs& B = *in.surfs[(size_t)sb].nurbs; const std::array<double, 4> wb = where(fb, sideB);
      const bool ident = A.du == B.du && A.dv == B.dv && A.ku == B.ku && A.kv == B.kv && A.xyz == B.xyz && A.w == B.w;
      std::printf(", \"degB\": \"%dx%d\", \"nB\": \"%dx%d\", \"sideB\": %d, \"uvB\": [%.6f, %.6f, %.6f, %.6f], \"ident\": %d", B.du, B.dv, B.nu, B.nv, sideB, wb[0], wb[1], wb[2], wb[3], (int)ident);
      if (sideB < 0) { const bool cu = wb[1] - wb[0] < 1e-6, cv = wb[3] - wb[2] < 1e-6; std::printf(", \"isoB\": \"%s\"", cu ? "u" : cv ? "v" : ""); }
      if (sideA >= 0 && sideB >= 0) { std::vector<std::array<double, 4>> a0, a1, b0, b1; row(A, sideA, 0, a0); row(A, sideA, 1, a1); row(B, sideB, 0, b0); row(B, sideB, 1, b1);
        const int degA = (sideA == 1 || sideA == 3) ? A.dv : A.du, degB = (sideB == 1 || sideB == 3) ? B.dv : B.du; std::vector<double> ka = knotsAlong(A, sideA), kb = knotsAlong(B, sideB);
        const bool shape = a0.size() == b0.size() && degA == degB; double rowD = -1, wD = -1, kD = -1, kink = -1; int rev = 0;
        if (shape) { double d0 = 0, d1 = 0; const size_t n = a0.size(); for (size_t j = 0; j < n; ++j) { d0 = std::max(d0, lenD(D3{{a0[j][0] - b0[j][0], a0[j][1] - b0[j][1], a0[j][2] - b0[j][2]}})); d1 = std::max(d1, lenD(D3{{a0[j][0] - b0[n - 1 - j][0], a0[j][1] - b0[n - 1 - j][1], a0[j][2] - b0[n - 1 - j][2]}})); }
          rev = d1 < d0; rowD = std::min(d0, d1); if (rev) { std::reverse(b0.begin(), b0.end()); std::reverse(b1.begin(), b1.end()); std::reverse(kb.begin(), kb.end()); for (double& x : kb) x = 1 - x; }
          wD = 0; for (size_t j = 0; j < n; ++j) wD = std::max(wD, std::fabs(a0[j][3] / a0[0][3] - b0[j][3] / b0[0][3]));
          kD = 0; for (size_t j = 0; j < ka.size() && j < kb.size(); ++j) kD = std::max(kD, std::fabs(ka[j] - kb[j]));
          kink = 0; for (size_t j = 0; j < n; ++j) { const D3 x{{a1[j][0] - a0[j][0], a1[j][1] - a0[j][1], a1[j][2] - a0[j][2]}}, y{{b0[j][0] - b1[j][0], b0[j][1] - b1[j][1], b0[j][2] - b1[j][2]}}; const double lx = lenD(x), ly = lenD(y); if (lx > 0 && ly > 0) kink = std::max(kink, lenD(crossD(x, y)) / (lx * ly)); } }
        std::printf(", \"shape\": %d, \"rev\": %d, \"rows\": %.3g, \"rows_exact\": %d, \"w\": %.3g, \"knots\": %.3g, \"kink\": %.3g", (int)shape, rev, rowD < 0 ? -1.0 : rowD / tol, (int)(rowD == 0), wD, kD, kink); } }
    std::printf("}");
  }
  std::printf("]}\n"); return 0;
}

// ---- refvol: the volume of a solid straight from the file's numbers (doubles) - a referee that shares only the file's
// parser with the kernel (2026-12-08: where Rhino's volume and ours differ by 1e-5, which is right?). For solids made of
//   planes bounded by straight edges and arcs of circles,
//   one sphere (or spheres with one centre c) bounded by arcs of circles,
//   cylinders, cones and tori round one upright axis through c, each face between two full circles round the axis;
// anything else is counted in "bad" and the volume means nothing. V = the flux of F = (x - c) / 3 through the faces:
//   a plane: (its distance from c) / 3 * its area;  the sphere: R / 3 * its area (Gauss-Bonnet for its outline of arcs);
//   a face of revolution: 2 pi / 3 * the integral of (rho^2 dz - (z - cz) rho drho) along its profile (Simpson's rule).
static int refVolume(const LooseBrep& in) {
  auto sub = [](const std::array<double, 3>& a, const std::array<double, 3>& b) { return std::array<double, 3>{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; };
  auto crs = [](const std::array<double, 3>& a, const std::array<double, 3>& b) { return std::array<double, 3>{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; };
  auto dt = [](const std::array<double, 3>& a, const std::array<double, 3>& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
  auto unit = [&](const std::array<double, 3>& a) { const double l = std::sqrt(dt(a, a)); return std::array<double, 3>{a[0] / l, a[1] / l, a[2] / l}; };
  auto arr = [](const double* q) { return std::array<double, 3>{q[0], q[1], q[2]}; };
  const double PI = 3.14159265358979323846; int bad = 0; typedef std::array<double, 3> D;
  // the centre: of the first sphere; else a point of the first axis
  D c{0, 0, 0}; bool have = false;
  for (const LooseBFace& g : in.faces) { const LooseSurface& s = in.surfs[(size_t)g.surf]; if (s.kind == 2 && !have) { c = arr(s.o); have = true; } }
  if (!have) for (const LooseBFace& g : in.faces) { const LooseSurface& s = in.surfs[(size_t)g.surf]; if (s.kind >= 1 && !have) { c = arr(s.o); have = true; } }
  struct Arc { D a, b, o, ax; double rho, sweep; bool circle, along, full; };  // (in the loop's direction: from a to b; ax: the circle's axis, along: the loop runs with the circle's own direction)
  auto arcOf = [&](const LooseUse& u, Arc& A) { const LooseEdge& e = in.edges[(size_t)u.edge]; A.a = in.verts[(size_t)(u.fwd ? e.v0 : e.v1)]; A.b = in.verts[(size_t)(u.fwd ? e.v1 : e.v0)]; A.circle = false; A.full = false; A.sweep = 0; A.rho = 0;
    if (e.curve == -2) return true; const LooseCurve& cv = in.curves[(size_t)e.curve]; if (cv.kind == 0) return true; if (cv.kind != 1) return false;
    if (cv.ra > 0 && std::fabs(cv.ra - cv.rb) > 1e-14 * cv.ra) return false;  // (an ellipse)
    A.circle = true; A.o = arr(cv.o); A.ax = unit(arr(cv.a)); A.rho = std::sqrt(dt(sub(A.a, A.o), sub(A.a, A.o))); A.along = (e.same == u.fwd); A.full = e.v0 == e.v1;
    if (A.full) { A.sweep = 2 * PI; return true; }
    const D x = unit(sub(A.a, A.o)), y = crs(A.ax, x), d = sub(A.b, A.o); double t = std::atan2(dt(d, y), dt(d, x)); if (t <= 0) t += 2 * PI;  // (from a to b, counter-clockwise round the axis)
    A.sweep = A.along ? t : 2 * PI - t; return true; };
  double V = 0; int nPl = 0, nSp = 0, nRev = 0; double vPl = 0, vSp = 0, vRev = 0;
  for (size_t gi = 0; gi < in.faces.size(); ++gi) { const LooseBFace& g = in.faces[gi]; const LooseSurface& s = in.surfs[(size_t)g.surf];
    if (s.kind < 0) { std::printf("FREE-FORM face %zu\n", gi); ++bad; continue; }
    if (s.kind == 0) { D n = unit(arr(s.a)); if (!g.same) n = {-n[0], -n[1], -n[2]};
      double A = 0; D p0{0, 0, 0}; bool first = true;
      for (const auto& lp : g.loops) for (const LooseUse& u : lp) { Arc a; if (!arcOf(u, a)) { std::printf("PLANE face %zu: an edge that is neither a line nor a circle\n", gi); ++bad; continue; }
        if (first) { p0 = a.a; first = false; }
        A += dt(crs(sub(a.a, p0), sub(a.b, p0)), n) / 2;
        if (a.circle) { if (std::fabs(std::fabs(dt(a.ax, n)) - 1) > 1e-9) { std::printf("PLANE face %zu: a circle not in the plane\n", gi); ++bad; continue; }
          const bool ccw = a.along == (dt(a.ax, n) > 0); const double seg = a.rho * a.rho * (a.sweep - std::sin(a.sweep)) / 2; A += ccw ? seg : -seg; } }
      if (!(A > 0)) { std::printf("PLANE face %zu: area %g\n", gi, A); ++bad; }
      const double h = dt(sub(p0, c), n), v = h * A / 3; V += v; vPl += v; ++nPl; continue; }
    if (s.kind == 2) { const D o = arr(s.o); if (std::sqrt(dt(sub(o, c), sub(o, c))) > 1e-12) { std::printf("SPHERE face %zu: another centre\n", gi); ++bad; continue; }
      const double R = s.r; double sum = 0; int loops = 0;  // (the sum of the turnings: at the vertices and along the arcs, with the outward normal)
      for (const auto& lp : g.loops) { ++loops; std::vector<Arc> as; for (const LooseUse& u : lp) { Arc a; if (!arcOf(u, a) || !a.circle) { std::printf("SPHERE face %zu: an edge that is no circle\n", gi); ++bad; continue; } as.push_back(a); }
        auto tanAt = [&](const Arc& a, const D& p) { D t = unit(crs(a.ax, sub(p, a.o))); if (!a.along) t = {-t[0], -t[1], -t[2]}; return t; };
        for (size_t i = 0; i < as.size(); ++i) { const Arc& a = as[i]; const double cosAl = dt(sub(a.o, c), a.ax) / R; sum += (a.along ? 1 : -1) * cosAl * a.sweep;
          if (a.full) continue; const Arc& nx = as[(i + 1) % as.size()]; const D nrm = unit(sub(a.b, c)), t1 = tanAt(a, a.b), t2 = tanAt(nx, nx.a);
          if (std::sqrt(dt(sub(a.b, nx.a), sub(a.b, nx.a))) > 1e-9 * R) { std::printf("SPHERE face %zu: its loop is not closed\n", gi); ++bad; }
          sum += std::atan2(dt(crs(t1, t2), nrm), dt(t1, t2)); } }
      const double chi = 2 - loops, area = R * R * (g.same ? 2 * PI * chi - sum : 2 * PI * chi + sum);
      if (!(area > 0) || area > 4 * PI * R * R) { std::printf("SPHERE face %zu: area %g of %g\n", gi, area, 4 * PI * R * R); ++bad; }
      const double v = (g.same ? 1 : -1) * R / 3 * area; V += v; vSp += v; ++nSp; continue; }
    // round the upright axis through c
    { const D ax = unit(arr(s.a)); if (std::fabs(ax[0]) > 1e-12 || std::fabs(ax[1]) > 1e-12 || std::hypot(s.o[0] - c[0], s.o[1] - c[1]) > 1e-12) { std::printf("REVOLVED face %zu (kind %d): another axis\n", gi, s.kind); ++bad; continue; } }
    struct Ring { double z, rho; }; std::vector<Ring> rings;
    for (const auto& lp : g.loops) { double sw = 0, z = 0, rho = 0; bool ok = true;
      for (const LooseUse& u : lp) { Arc a; if (!arcOf(u, a) || !a.circle || std::fabs(a.ax[0]) > 1e-12 || std::fabs(a.ax[1]) > 1e-12 || std::hypot(a.o[0] - c[0], a.o[1] - c[1]) > 1e-11) { ok = false; break; } sw += a.sweep; z = a.o[2]; rho = a.rho; }
      if (!ok || std::fabs(sw - 2 * PI) > 1e-6) { std::printf("REVOLVED face %zu (kind %d): a loop that is no full circle round the axis\n", gi, s.kind); ++bad; continue; } rings.push_back({z, rho}); }
    if (rings.size() != 2) { std::printf("REVOLVED face %zu (kind %d): %zu rings\n", gi, s.kind, rings.size()); ++bad; continue; }
    double I = 0; const int M = 2000;
    auto simpson = [&](const std::function<double(double)>& fn, double t0, double t1) { double sm = 0; for (int k = 0; k <= M; ++k) sm += fn(t0 + (t1 - t0) * k / M) * (k == 0 || k == M ? 1 : k % 2 ? 4 : 2); return sm * (t1 - t0) / M / 3; };
    const double z0 = std::min(rings[0].z, rings[1].z), z1 = std::max(rings[0].z, rings[1].z);
    if (s.kind == 1) I = simpson([&](double z) { (void)z; return s.r * s.r; }, z0, z1);
    else if (s.kind == 3) { const double m = std::tan(s.ang) * (s.a[2] > 0 ? 1 : -1); auto rho = [&](double z) { return s.r + m * (z - s.o[2]); };
      for (const Ring& r : rings) if (std::fabs(rho(r.z) - r.rho) > 1e-9) { std::printf("CONE face %zu: a circle not on it (%g for %g)\n", gi, rho(r.z), r.rho); ++bad; }
      I = simpson([&](double z) { return rho(z) * rho(z) - (z - c[2]) * rho(z) * m; }, z0, z1); }
    else { const double R = s.r, r = s.r2, zt = s.o[2]; double p0 = std::atan2(rings[0].z - zt, rings[0].rho - R), p1 = std::atan2(rings[1].z - zt, rings[1].rho - R); if (p0 > p1) std::swap(p0, p1);
      if (p1 - p0 > PI) { const double t = p0 + 2 * PI; p0 = p1; p1 = t; }
      I = simpson([&](double p) { const double rho = R + r * std::cos(p), z = zt + r * std::sin(p); return rho * rho * r * std::cos(p) + (z - c[2]) * rho * r * std::sin(p); }, p0, p1); }
    const double v = (g.same ? 1 : -1) * 2 * PI / 3 * I; V += v; vRev += v; ++nRev; }
  std::printf("{\"faces\": %zu, \"planes\": %d, \"spheres\": %d, \"revolved\": %d, \"bad\": %d, \"volume\": %.17g, \"of_planes\": %.17g, \"of_spheres\": %.17g, \"of_revolved\": %.17g}\n", in.faces.size(), nPl, nSp, nRev, bad, V, vPl, vSp, vRev);
  return 0;
}

// ---- refvol2: the volume of a solid straight from the file's numbers, for any solid of planes, cylinders, cones,
// spheres, tori and B-spline surfaces whose edges are lines, circles, ellipses and B-spline curves (doubles; a referee
// that shares nothing with the readers but the file's parser, readStep - not even the sampling of an edge).
//   V = the flux of F = (x - c) / 3 through the faces. For a face on a surface with a point o:
//       flux = (o - c) / 3 . (the vector area of the face) + the flux of (x - o) / 3,
//   and the vector area of any face is half the integral of r x dr along its loops (Stokes). The second part is
//       a plane (o in it): 0 - only the vector area along the plane's normal counts;
//       a cone (o its apex): 0;
//       a cylinder: the integral of -(R^2 h / 3) dtheta along the loops (h: along the axis, theta: about it);
//       a sphere: R / 3 times its area, the area R (the integral of -h dtheta + 2 pi R per pole inside the face)
//                 about an axis chosen away from the loops;
//       a torus: the integral of -G(phi) dtheta (phi: about the tube, cut where the face is not) or of theta g(phi) dphi;
//       a B-spline surface: the loops are brought into the surface's parameters, and the flux is the integral of
//                 -G du along them (Green's theorem), G(u, v) = the integral of F . (X_u x X_v) from the surface's
//                 border to v. The same flux summed over the region line by line is kept as a second number
//                 (`scan`): it converges like 1 / lines, and is the check that the loops bound a region.
// The integrals along the loops: Gauss-Legendre on every smooth piece of every edge, with the exact derivative.
// An edge is the file's curve between the points of it next to the edge's two vertices; where the end of one edge and
// the start of the next differ (the file's own inexactness) a straight piece closes the loop. With `through`, a circle
// is taken through the edge's first vertex instead (its centre and axis the file's; what the readers do).
// Reported with the volume: `gap` (the largest such closing piece), `off` (how far the loops are from their surfaces),
// `bad` (faces not covered: the volume means nothing when it is not 0).
namespace rv2 {
typedef std::array<double, 3> D;
static const double PI = 3.14159265358979323846;
static D operator+(const D& a, const D& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
static D operator-(const D& a, const D& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static D operator*(const D& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
static double dot(const D& a, const D& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static D cross(const D& a, const D& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
static double len(const D& a) { return std::sqrt(dot(a, a)); }
static D unit(const D& a) { return a * (1 / len(a)); }
static D arr(const double* q) { return {q[0], q[1], q[2]}; }
struct Node { D r, dr; };  // a point of a loop and (the derivative there) x (the weight of the quadrature)
static const double GX[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
static const double GW[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620, 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
// a B-spline function: basis functions and their derivatives at t (the knots written out, degree p, n control points)
static void basisD(const std::vector<double>& k, int p, int n, double t, int& span, double* N, double* dN) {
  span = p; while (span < n - 1 && t >= k[(size_t)span + 1]) ++span;
  double tab[9][9]; for (auto& r : tab) for (double& x : r) x = 0;
  tab[0][0] = 1;  // tab[j][r]: N_{span - j + r, j}
  for (int j = 1; j <= p; ++j) for (int r = 0; r <= j; ++r) { const int i = span - j + r; double v = 0;
    if (r > 0) { const double den = k[(size_t)(i + j)] - k[(size_t)i]; if (den != 0) v += (t - k[(size_t)i]) / den * tab[j - 1][r - 1]; }
    if (r < j) { const double den = k[(size_t)(i + j + 1)] - k[(size_t)(i + 1)]; if (den != 0) v += (k[(size_t)(i + j + 1)] - t) / den * tab[j - 1][r]; }
    tab[j][r] = v; }
  for (int r = 0; r <= p; ++r) { N[r] = tab[p][r]; const int i = span - p + r; double v = 0;
    if (p > 0) { if (r > 0) { const double den = k[(size_t)(i + p)] - k[(size_t)i]; if (den != 0) v += p / den * tab[p - 1][r - 1]; }
      if (r < p) { const double den = k[(size_t)(i + p + 1)] - k[(size_t)(i + 1)]; if (den != 0) v -= p / den * tab[p - 1][r]; } }
    dN[r] = v; }
}
struct Curve {  // an edge's curve as the file gives it
  int kind = 0; D o, a, x, y; double ra = 0, rb = 0; const LooseCurve* c = nullptr; D A, B;
  void at(double t, D& r, D& d) const {
    if (kind == 0) { r = A + (B - A) * t; d = B - A; return; }
    if (kind == 1) { r = o + x * (ra * std::cos(t)) + y * (rb * std::sin(t)); d = x * (-ra * std::sin(t)) + y * (rb * std::cos(t)); return; }
    const int n = (int)c->guide.size(), p = c->deg; int span; double N[9], dN[9]; basisD(c->knots, p, n, t, span, N, dN); double h[4] = {0, 0, 0, 0}, g[4] = {0, 0, 0, 0};
    for (int k = 0; k <= p; ++k) { const size_t j = (size_t)(span - p + k); const double w = c->w.empty() ? 1 : c->w[j]; for (int q = 0; q < 3; ++q) { h[q] += N[k] * w * c->guide[j][(size_t)q]; g[q] += dN[k] * w * c->guide[j][(size_t)q]; } h[3] += N[k] * w; g[3] += dN[k] * w; }
    for (int q = 0; q < 3; ++q) { r[(size_t)q] = h[q] / h[3]; d[(size_t)q] = (g[q] - r[(size_t)q] * g[3]) / h[3]; }
  }
};
struct Run { std::vector<Node> nd; D p0, p1; };  // a piece of a loop: its nodes, where it starts and where it ends
// the nodes of the curve f (its point and derivative at t) from t0 to t1 (t1 < t0: backwards), in n parts
template <class F> static void nodes(const F& f, double t0, double t1, int n, Run& out) {
  for (int i = 0; i < n; ++i) { const double a = t0 + (t1 - t0) * i / n, b = t0 + (t1 - t0) * (i + 1) / n;
    for (int k = 0; k < 8; ++k) { Node nd; D d; f(0.5 * (a + b) + 0.5 * (b - a) * GX[k], nd.r, d); nd.dr = d * (0.5 * (b - a) * GW[k]); out.nd.push_back(nd); } }
}
static void reverse(Run& r) { std::reverse(r.nd.begin(), r.nd.end()); for (Node& x : r.nd) x.dr = x.dr * -1.0; std::swap(r.p0, r.p1); }
// Edge e from its vertex v0 to v1: the file's curve between the points of it next to the two vertices (through: a
// circle is taken through v0 - its centre set to v0's height on the axis, its radius v0's distance - as the readers
// do). dens: times as many parts (for a polygon). false: a curve that is not known here.
static bool edgeRun(const LooseBrep& in, const LooseEdge& e, bool through, int dens, Run& out) {
  Curve C; C.A = in.verts[(size_t)e.v0]; C.B = in.verts[(size_t)e.v1]; D dd;
  const LooseCurve* c = e.curve >= 0 && e.curve < (int)in.curves.size() ? &in.curves[(size_t)e.curve] : nullptr;
  auto f = [&](double t, D& r, D& d) { C.at(t, r, d); };
  if (e.curve == -2 || (c && c->kind == 0)) { C.kind = 0; nodes(f, 0, 1, 2 * dens, out); out.p0 = C.A; out.p1 = C.B; return true; }
  if (!c) return false;
  if (c->kind == 1) { C.kind = 1; C.o = arr(c->o); C.a = unit(arr(c->a)); const bool ell = c->ra > 0 && c->rb > 0 && std::fabs(c->ra - c->rb) > 1e-12 * std::max(c->ra, c->rb);
    const D w0 = (C.A - C.o) - C.a * dot(C.A - C.o, C.a); if (!(len(w0) > 0)) return false;
    if (ell) { C.x = unit(arr(c->x)); C.ra = c->ra; C.rb = c->rb; }
    else { C.x = unit(w0); C.ra = C.rb = (through || !(c->ra > 0)) ? len(w0) : c->ra; if (through) C.o = C.o + C.a * dot(C.A - C.o, C.a); }
    C.y = cross(C.a, C.x);
    auto ang = [&](const D& p) { const D d = p - C.o; return std::atan2(dot(d, C.y) / C.rb, dot(d, C.x) / C.ra); };
    const double tA = ang(C.A), tB = ang(C.B); double sw = std::fmod(tB - tA, 2 * PI); if (sw < 0) sw += 2 * PI; if (e.v0 == e.v1 || sw < 1e-9 || sw > 2 * PI - 1e-9) sw = 2 * PI;  // counter-clockwise about the curve's axis from A to B
    const double s = e.same ? sw : sw - 2 * PI, t1 = tA + (s == 0 ? -2 * PI : s);
    nodes(f, tA, t1, std::max(2, (int)std::ceil(std::fabs(t1 - tA) / 0.1)) * dens, out); C.at(tA, out.p0, dd); C.at(t1, out.p1, dd); return true; }
  if (c->kind != 2 || c->deg < 1 || c->deg > 8) return false;
  C.kind = 2; C.c = c; const int n = (int)c->guide.size(), p = c->deg; if ((int)c->knots.size() < n + p + 1) return false;
  const double lo = c->knots[(size_t)p], hi = c->knots[(size_t)n], top = hi - 1e-14 * (hi - lo);
  auto g = [&](double t, D& r, D& d) { C.at(std::min(t, top), r, d); };
  auto nearest = [&](const D& P, bool last) { const int M = 4000; double bt = lo, bd = 1e300; for (int i = 0; i <= M; ++i) { const double t = lo + (hi - lo) * i / M; D r, d; g(t, r, d); const double q = len(r - P); if (q < bd - 1e-13 || (last && q <= bd + 1e-13)) { bd = q; bt = t; } }
    double a = std::max(lo, bt - (hi - lo) / M), b = std::min(hi, bt + (hi - lo) / M); for (int it = 0; it < 90; ++it) { const double m1 = a + (b - a) * 0.381966011250105, m2 = a + (b - a) * 0.618033988749895; D r1, r2, d; g(m1, r1, d); g(m2, r2, d); if (len(r1 - P) < len(r2 - P)) b = m2; else a = m1; }
    return 0.5 * (a + b); };
  D r0, r1; g(lo, r0, dd); g(hi, r1, dd); const bool closed = len(r0 - r1) < 1e-9 * (1 + len(r0));
  const double tA = nearest(e.same ? C.A : C.B, false), tB = nearest(e.same ? C.B : C.A, true);  // (in the curve's own direction: from tA to tB)
  std::vector<std::pair<double, double>> runs;
  if (e.v0 == e.v1 && closed) runs.push_back({lo, hi});
  else if (tB > tA) runs.push_back({tA, tB});
  else if (closed) { runs.push_back({tA, hi}); runs.push_back({lo, tB}); }
  else return false;
  for (const auto& run : runs) { std::vector<double> br{run.first}; for (int i = p + 1; i < n; ++i) if (c->knots[(size_t)i] > run.first && c->knots[(size_t)i] < run.second && c->knots[(size_t)i] > br.back()) br.push_back(c->knots[(size_t)i]); br.push_back(run.second);
    for (size_t i = 0; i + 1 < br.size(); ++i) nodes(g, br[i], br[i + 1], 6 * dens, out); }
  g(runs.front().first, out.p0, dd); g(runs.back().second, out.p1, dd);
  if (!e.same) reverse(out);
  return true;
}
// a B-spline surface: its point and the two derivatives
static void surfAt(const step_detail::Nurbs& s, double u, double v, D& X, D& Xu, D& Xv) {
  int su, sv; double Nu[9], dNu[9], Nv[9], dNv[9]; basisD(s.ku, s.du, s.nu, u, su, Nu, dNu); basisD(s.kv, s.dv, s.nv, v, sv, Nv, dNv); double h[4] = {0, 0, 0, 0}, hu[4] = {0, 0, 0, 0}, hv[4] = {0, 0, 0, 0};
  for (int a = 0; a <= s.du; ++a) for (int b = 0; b <= s.dv; ++b) { const auto& c = s.cp[(size_t)((su - s.du + a) * s.nv + (sv - s.dv + b))]; for (int k = 0; k < 4; ++k) { h[k] += Nu[a] * Nv[b] * c[(size_t)k]; hu[k] += dNu[a] * Nv[b] * c[(size_t)k]; hv[k] += Nu[a] * dNv[b] * c[(size_t)k]; } }
  for (int k = 0; k < 3; ++k) { X[(size_t)k] = h[k] / h[3]; Xu[(size_t)k] = (hu[k] - X[(size_t)k] * hu[3]) / h[3]; Xv[(size_t)k] = (hv[k] - X[(size_t)k] * hv[3]) / h[3]; }
}
// how far x is from the file's surface s (kinds 0 to 4), with a sign, and the unit normal there
static double distTo(const LooseSurface& s, const D& x, D& n) {
  const D o = arr(s.o), a = unit(arr(s.a)), d = x - o; const double h = dot(d, a); const D rad = d - a * h; const double rho = len(rad);
  if (s.kind == 0) { n = a; return h; }
  if (s.kind == 2) { n = unit(d); return len(d) - s.r; }
  const D ur = rho > 0 ? rad * (1 / rho) : D{0, 0, 0};
  if (s.kind == 1) { n = ur; return rho - s.r; }
  if (s.kind == 3) { const double m = std::tan(s.ang), cs = std::cos(s.ang); n = (ur - a * m) * cs; return (rho - (s.r + h * m)) * cs; }
  const double q = rho - s.r, l = std::hypot(q, h); n = (ur * q + a * h) * (1 / l); return l - s.r2;
}
// x moved onto the curve of the two surfaces (they cross there); false: they touch, or no such point is found near x
static bool ontoCurve(const LooseSurface& s1, const LooseSurface& s2, D& x, D& tangent) {
  D y = x; for (int it = 0; it < 30; ++it) { D n1, n2; const double f1 = distTo(s1, y, n1), f2 = distTo(s2, y, n2), cc = dot(n1, n2), det = 1 - cc * cc; if (!(det > 1e-6)) return false;
    const double l1 = (f1 - cc * f2) / det, l2 = (f2 - cc * f1) / det; y = y - n1 * l1 - n2 * l2; if (it >= 3 && std::fabs(f1) + std::fabs(f2) < 1e-13 * (1e-3 + len(y))) { tangent = unit(cross(n1, n2)); x = y; return true; } }
  return false;
}
// the point of a B-spline surface next to a point of space (Newton steps on the two parameters, kept inside the surface)
struct Proj {
  const step_detail::Nurbs* nb = nullptr; double u0 = 0, u1 = 1, v0 = 0, v1 = 1, eu = 0, ev = 0; int GU = 0, GV = 0; std::vector<D> grid; bool cu = true, cv = true;  // cu, cv: the surface closes along u, along v (its two borders are one line) - there a Newton step goes on across the seam instead of stopping at it
  explicit Proj(const step_detail::Nurbs& n) : nb(&n) { u0 = n.ku[(size_t)n.du]; u1 = n.ku[(size_t)n.nu]; v0 = n.kv[(size_t)n.dv]; v1 = n.kv[(size_t)n.nv]; eu = 1e-13 * (u1 - u0); ev = 1e-13 * (v1 - v0);
    GU = std::max(24, 6 * (n.nu - n.du)); GV = std::max(24, 6 * (n.nv - n.dv)); for (int i = 0; i <= GU; ++i) for (int j = 0; j <= GV; ++j) { D X, a, b; at(u0 + (u1 - u0) * i / GU, v0 + (v1 - v0) * j / GV, X, a, b); grid.push_back(X); }
    for (int i = 0; i <= 8; ++i) { D A, B, a, b; at(u0, v0 + (v1 - v0) * i / 8, A, a, b); at(u1, v0 + (v1 - v0) * i / 8, B, a, b); if (len(A - B) > 1e-9 * (1 + len(A))) cu = false; at(u0 + (u1 - u0) * i / 8, v0, A, a, b); at(u0 + (u1 - u0) * i / 8, v1, B, a, b); if (len(A - B) > 1e-9 * (1 + len(A))) cv = false; } }
  static double into(double x, double lo, double hi, bool closed) { if (!closed) return std::min(std::max(x, lo), hi); const double T = hi - lo; x = lo + std::fmod(x - lo, T); return x < lo ? x + T : x; }
  void at(double u, double v, D& X, D& Xu, D& Xv) const { surfAt(*nb, std::min(std::max(u, u0), u1 - eu), std::min(std::max(v, v0), v1 - ev), X, Xu, Xv); }
  D point(double u, double v) const { D X, a, b; at(u, v, X, a, b); return X; }
  double newton(const D& P, double& u, double& v) const { D X, Xu, Xv; for (int it = 0; it < 40; ++it) { at(u, v, X, Xu, Xv); const D d = P - X; const double a11 = dot(Xu, Xu), a12 = dot(Xu, Xv), a22 = dot(Xv, Xv), b1 = dot(Xu, d), b2 = dot(Xv, d), det = a11 * a22 - a12 * a12; if (!(std::fabs(det) > 0)) break;
      const double du = (b1 * a22 - b2 * a12) / det, dv = (a11 * b2 - a12 * b1) / det; u = into(u + du, u0, u1, cu); v = into(v + dv, v0, v1, cv); if (std::fabs(du) < 1e-15 * (u1 - u0) && std::fabs(dv) < 1e-15 * (v1 - v0)) break; }
    at(u, v, X, Xu, Xv); return len(P - X); }
  // from (u, v) when `have` and that ends near enough (within `near`), else from the nearest point of a grid
  double project(const D& P, bool have, double near, double& u, double& v) const { double d = 1e300, uu = u, vv = v; if (have) d = newton(P, uu, vv);
    if (!(d <= near)) { size_t b = 0; double bd = 1e300; for (size_t i = 0; i < grid.size(); ++i) { const double q = len(grid[i] - P); if (q < bd) { bd = q; b = i; } } double gu = u0 + (u1 - u0) * (double)(b / (size_t)(GV + 1)) / GU, gv = v0 + (v1 - v0) * (double)(b % (size_t)(GV + 1)) / GV; const double d2 = newton(P, gu, gv); if (d2 < d) { d = d2; uu = gu; vv = gv; } }
    u = uu; v = vv; return d; }
};
struct Result { double V = 0, gap = 0, off = 0, leak = 0, scanDiff = 0, byKind[6] = {0, 0, 0, 0, 0, 0}; int nKind[6] = {0, 0, 0, 0, 0, 0}, bad = 0, snapped = 0, unsnapped = 0; std::string notes; std::vector<double> face, area, scan; };  // face: the flux through every face; area: its area (0: not told - a B-spline surface); scan: for a face on a B-spline surface the flux by the line-by-line sum (face: by the integral along its loops); scanDiff: the sum of |face - scan|
// snap: every edge between two surfaces with an equation that cross along it is taken on the curve of those two
// surfaces (each node moved onto it) - the solid that the file's SURFACES bound, whatever its curves say
// visit: called with every point of the line-by-line integral over a face on a B-spline surface - the face, the
// point, and the piece of area it stands for as a vector along the face's outward normal; strips: how many lines
static Result volume(const LooseBrep& in, bool through, bool say, bool snap = false, int strips = 3000, const std::function<void(size_t, const D&, const D&)>* visit = nullptr) {
  Result R; D c{0, 0, 0}; double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (const D& v : in.verts) for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], v[k]); hi[k] = std::max(hi[k], v[k]); }
  if (!in.verts.empty()) for (size_t k = 0; k < 3; ++k) c[k] = 0.5 * (lo[k] + hi[k]);
  const double size = in.verts.empty() ? 1 : std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
  auto note = [&](size_t gi, const std::string& m) { ++R.bad; if (say) std::printf("face %zu: %s\n", gi, m.c_str()); if (R.notes.size() < 300) R.notes += (R.notes.empty() ? "" : "; ") + m; };
  R.face.assign(in.faces.size(), 0.0); R.area.assign(in.faces.size(), 0.0); R.scan.assign(in.faces.size(), 0.0);
  std::map<int, Proj> projs; auto projOf = [&](int si) -> const Proj& { auto it = projs.find(si); if (it == projs.end()) it = projs.emplace(si, Proj(*in.surfs[(size_t)si].nurbs)).first; return it->second; };
  std::vector<std::vector<int>> surfsOf(in.edges.size()); for (const LooseBFace& g : in.faces) for (const auto& lp : g.loops) for (const LooseUse& u : lp) if (u.edge >= 0 && u.edge < (int)in.edges.size()) surfsOf[(size_t)u.edge].push_back(g.surf);
  // (how far a node is from its surface, times the length it stands for, times |F|: what may leak between two faces whose common edge is on neither)
  auto offAt = [&](const Node& x, double d) { R.off = std::max(R.off, d); R.leak += d * len(x.dr) * len(x.r - c) / 3; };
  for (size_t gi = 0; gi < in.faces.size(); ++gi) { const LooseBFace& g = in.faces[gi]; if (g.surf < 0 || g.surf >= (int)in.surfs.size()) { note(gi, "no surface"); continue; } const LooseSurface& s = in.surfs[(size_t)g.surf];
    const double sig = g.same ? 1.0 : -1.0; const bool freeform = s.kind < 0;
    if (freeform && !s.nurbs) { note(gi, "a surface of a kind not known here (" + s.type + ")"); continue; }
    // the loops: the edges in order, and a straight piece wherever the end of one is not the start of the next
    std::vector<std::vector<Run>> loops; bool ok = true;
    for (const auto& lp : g.loops) { std::vector<Run> rs;
      for (const LooseUse& u : lp) { if (u.edge < 0 || u.edge >= (int)in.edges.size()) { ok = false; break; } const LooseEdge& e = in.edges[(size_t)u.edge]; if (e.v0 < 0 || e.v1 < 0) { ok = false; break; }
        Run r; if (!edgeRun(in, e, through, freeform ? 24 : 1, r)) { ok = false; break; }
        if (snap) { const std::vector<int>& so = surfsOf[(size_t)u.edge]; bool moved = false;
          if (so.size() == 2 && so[0] != so[1] && so[0] >= 0 && so[1] >= 0) { const LooseSurface& s1 = in.surfs[(size_t)so[0]]; const LooseSurface& s2 = in.surfs[(size_t)so[1]]; const double hh = 2e-6 * size;
            // (the node goes to the curve; its derivative is that of the moved curve: the move's own derivative along the edge, by differences)
            auto moveAll = [&](const std::function<bool(D&, bool)>& to) { Run q = r; bool all = true;
              for (Node& x : q.nd) { const double l = len(x.dr); if (!(l > 0)) continue; const D uu = x.dr * (1 / l); D a = x.r + uu * hh, b = x.r - uu * hh, a2 = x.r + uu * (2 * hh), b2 = x.r - uu * (2 * hh); if (!to(x.r, true) || !to(a, false) || !to(b, false) || !to(a2, false) || !to(b2, false)) { all = false; break; } x.dr = ((a - b) * 8.0 - (a2 - b2)) * (l / (12 * hh)); }
              if (all) all = to(q.p0, true) && to(q.p1, true); if (all) { r = std::move(q); moved = true; } };
            if (s1.kind >= 0 && s2.kind >= 0) moveAll([&](D& x, bool) { D t; return ontoCurve(s1, s2, x, t); });
            else if ((s1.kind >= 0 || s1.nurbs) && (s2.kind >= 0 || s2.nurbs)) {
              // one of the two a B-spline surface (A; the other: B): to B and to A in turn - where they cross, the curve of the two; where they touch, a point of A next to B. Both faces take the same points.
              const bool aFirst = s1.kind < 0; const int ia = aFirst ? so[0] : so[1], ib = aFirst ? so[1] : so[0]; const LooseSurface& sB = in.surfs[(size_t)ib]; const Proj& PA = projOf(ia); const Proj* PB = sB.kind < 0 ? &projOf(ib) : nullptr;
              double ua = 0, va = 0, ub = 0, vb = 0; bool have = false;
              // (B with an equation and the two crossing all along the edge - by the sine of their angle at every node:
              //  Newton steps in A's parameters on B's equation, each the shortest step that solves it to first order.
              //  Taking turns - below, for two that touch - converges like cos^2 of the angle per turn, which is slow
              //  where the two cross at a shallow angle. On the part that led here, ABC 00000100 solid 2, the two
              //  ways give the same volume to 1.5e-10: what was wrong there was the seam - Proj::into.)
              bool crossing = !PB;
              if (crossing) { double u = 0, v = 0; bool hv = false; for (const Node& nd0 : r.nd) { PA.project(nd0.r, hv, 1e-3 * size, u, v); hv = true; D X, Xu, Xv, n; PA.at(u, v, X, Xu, Xv); distTo(sB, X, n);
                  const D nA = cross(Xu, Xv), t = cross(nA, n); if (!(dot(t, t) > 1e-4 * dot(nA, nA))) { crossing = false; break; } } }
              if (crossing) moveAll([&](D& x, bool keep) { double u1 = ua, v1 = va; PA.project(x, have, 1e-3 * size, u1, v1); bool done = false;
                for (int it = 0; it < 60 && !done; ++it) { D X, Xu, Xv, n; PA.at(u1, v1, X, Xu, Xv); const double g = distTo(sB, X, n), gu = dot(n, Xu), gv = dot(n, Xv), E = dot(Xu, Xu), F = dot(Xu, Xv), G = dot(Xv, Xv), det = E * G - F * F; if (!(det > 0)) return false;
                  const double au = (G * gu - F * gv) / det, av = (E * gv - F * gu) / det, den = gu * au + gv * av; if (!(den > 0)) return false;  // (au, av): the gradient of g on A; den: its square
                  u1 = Proj::into(u1 - g * au / den, PA.u0, PA.u1, PA.cu); v1 = Proj::into(v1 - g * av / den, PA.v0, PA.v1, PA.cv); if (std::fabs(g) < 1e-10 * size) done = true; }  // (the step from there ends at the rounding)
                if (!done) return false; x = PA.point(u1, v1);
                if (keep) { ua = u1; va = v1; have = true; } return true; });
              else moveAll([&](D& x, bool keep) { double u1 = ua, v1 = va, u2 = ub, v2 = vb; PA.project(x, have, 1e-3 * size, u1, v1); if (PB) PB->project(x, have, 1e-3 * size, u2, v2);
                for (int it = 0; it < 24; ++it) { if (PB) { PB->newton(x, u2, v2); x = PB->point(u2, v2); } else { D n; for (int j = 0; j < 3; ++j) { const double d = distTo(sB, x, n); x = x - n * d; } } PA.newton(x, u1, v1); x = PA.point(u1, v1); }
                if (keep) { ua = u1; va = v1; ub = u2; vb = v2; have = true; } return true; }); } }
          if (moved) ++R.snapped; else ++R.unsnapped; }
        if (!u.fwd) reverse(r); rs.push_back(std::move(r)); }
      if (!ok) break;
      std::vector<Run> closed; const size_t n = rs.size();
      for (size_t i = 0; i < n; ++i) { const D a = rs[i].p1, b = rs[(i + 1) % n].p0; const double d = len(b - a); R.gap = std::max(R.gap, d); closed.push_back(std::move(rs[i]));
        if (d > 0) { Run cl; cl.p0 = a; cl.p1 = b; nodes([&](double t, D& r, D& dr) { r = a + (b - a) * t; dr = b - a; }, 0, 1, 1, cl); closed.push_back(std::move(cl)); } }
      rs = std::move(closed);
      loops.push_back(std::move(rs)); }
    if (!ok) { note(gi, "an edge whose curve is not known here"); continue; }
    std::vector<Node> nd; for (const auto& lp : loops) for (const Run& r : lp) nd.insert(nd.end(), r.nd.begin(), r.nd.end());
    const D o = arr(s.o); D VA{0, 0, 0}; for (const Node& x : nd) VA = VA + cross(x.r - o, x.dr) * 0.5;
    double flux = 0, area = 0; const int kind = freeform ? 5 : s.kind;
    if (kind == 0) { const D n = unit(arr(s.a)); flux = dot(o - c, n) * dot(n, VA) / 3; area = std::fabs(dot(n, VA)); for (const Node& x : nd) offAt(x, std::fabs(dot(x.r - o, n)));
      if (!(sig * dot(n, VA) > 0)) note(gi, "a plane face with its loops the wrong way round, or no area"); }
    else if (kind == 1 || kind == 3 || kind == 4) {
      const D a = unit(arr(s.a)); D e1 = std::fabs(a[0]) < 0.7 ? cross(a, D{1, 0, 0}) : cross(a, D{0, 1, 0}); e1 = unit(e1); const D e2 = cross(a, e1);
      struct P { double h, rho, th, dth, dh, drho; const Node* nd; }; std::vector<P> ps;
      for (const Node& x : nd) { const D d = x.r - o; P p; p.h = dot(d, a); const double X = dot(d, e1), Y = dot(d, e2), dX = dot(x.dr, e1), dY = dot(x.dr, e2); p.rho = std::hypot(X, Y); p.th = std::atan2(Y, X); p.dth = (X * dY - Y * dX) / (p.rho * p.rho); p.dh = dot(x.dr, a); p.drho = (X * dX + Y * dY) / p.rho; p.nd = &x; ps.push_back(p); }
      const double m = kind == 3 ? std::tan(s.ang) : 0;
      if (kind == 1 || (kind == 3 && std::fabs(m) < 1e-12)) { double I = 0; for (const P& p : ps) { I += -p.h * p.dth; offAt(*p.nd, std::fabs(p.rho - s.r)); }
        if (g.loops.empty()) { note(gi, "a cylinder without edges"); continue; }
        if (!(sig * I > 0)) note(gi, "a cylinder face with its loops the wrong way round, or no area");
        flux = dot(o - c, VA) / 3 + s.r * s.r * I / 3; area = std::fabs(s.r * I); }
      else if (kind == 3) { const D apex = o - a * (s.r / m); D VAa{0, 0, 0}; for (const Node& x : nd) VAa = VAa + cross(x.r - apex, x.dr) * 0.5; flux = dot(apex - c, VAa) / 3;
        if (g.loops.empty()) { note(gi, "a cone without edges"); continue; }
        // (its area, only to see that the loops go the right way round: dA = rho / cos dtheta dh; a primitive that is 0 at the apex)
        double A = 0; for (const P& p : ps) { A += -(p.rho * p.rho / (2 * m)) * p.dth; offAt(*p.nd, std::fabs((p.rho - std::fabs(s.r + p.h * m)) * std::cos(s.ang))); }
        if (!(sig * A > 0)) note(gi, "a cone face with its loops the wrong way round, or no area"); area = std::fabs(A / std::cos(s.ang)); }
      else { const double Rr = s.r, r = s.r2;
        if (g.loops.empty()) { flux = sig * 2 * PI * PI * Rr * r * r; area = 4 * PI * PI * Rr * r; }
        else { std::vector<double> ph, dph; for (const P& p : ps) { const double q = p.rho - Rr; ph.push_back(std::atan2(p.h, q)); dph.push_back((q * p.dh - p.h * p.drho) / (q * q + p.h * p.h)); offAt(*p.nd, std::fabs(std::hypot(q, p.h) - r)); }
          auto G = [&](double f) { return r / 3 * ((Rr * Rr + r * r) * std::sin(f) + 1.5 * Rr * r * f + 0.25 * Rr * r * std::sin(2 * f)); };
          auto gg = [&](double f) { return r / 3 * (Rr + r * std::cos(f)) * (Rr * std::cos(f) + r); };
          auto cuts = [&](std::vector<double> v) { std::sort(v.begin(), v.end()); std::vector<std::pair<double, double>> out; for (size_t i = 0; i < v.size(); ++i) { const double a0 = v[i], b0 = i + 1 < v.size() ? v[i + 1] : v[0] + 2 * PI; if (b0 - a0 > 0.02) out.push_back({b0 - a0, 0.5 * (a0 + b0)}); } std::sort(out.rbegin(), out.rend()); return out; };
          auto wrap = [&](double f, double cut) { double x = std::fmod(f - cut, 2 * PI); if (x < 0) x += 2 * PI; return cut + x; };
          bool done = false;
          for (const auto& ct : cuts(ph)) { double I = 0, A = 0; for (size_t i = 0; i < ps.size(); ++i) { const double f = wrap(ph[i], ct.second); I += -G(f) * ps[i].dth; A += -r * (Rr * f + r * std::sin(f)) * ps[i].dth; }
            if (sig * A > 0 && sig * A < 4 * PI * PI * Rr * r) { flux = dot(o - c, VA) / 3 + I; area = std::fabs(A); done = true; break; } }
          if (!done) { std::vector<double> th; for (const P& p : ps) th.push_back(p.th);
            for (const auto& ct : cuts(th)) { double I = 0, A = 0; for (size_t i = 0; i < ps.size(); ++i) { const double t = wrap(ps[i].th, ct.second); I += t * gg(ph[i]) * dph[i]; A += t * r * (Rr + r * std::cos(ph[i])) * dph[i]; }
              if (sig * A > 0 && sig * A < 4 * PI * PI * Rr * r) { flux = dot(o - c, VA) / 3 + I; area = std::fabs(A); done = true; break; } } }
          if (!done) { note(gi, "a torus face that goes all the way round both ways, or with its loops the wrong way round"); continue; } } } }
    else if (kind == 2) { const double Rr = s.r;
      if (g.loops.empty()) { flux = sig * 4 * PI * Rr * Rr * Rr / 3; area = 4 * PI * Rr * Rr; }
      else {  // an axis away from the loops: the one of a few whose two poles are furthest from every node
        std::vector<D> cand{unit(arr(s.a))}; for (int i = 0; i < 24; ++i) { const double z = -1 + 2 * (i + 0.5) / 24, t = i * 2.399963229728653, q = std::sqrt(1 - z * z); cand.push_back(D{q * std::cos(t), q * std::sin(t), z}); }
        D a = cand[0]; double best = -1; for (const D& ca : cand) { double mn = 1e300; for (const Node& x : nd) { const D d = unit(x.r - o); mn = std::min(mn, 1 - std::fabs(dot(d, ca))); } if (mn > best) { best = mn; a = ca; } }
        D e1 = std::fabs(a[0]) < 0.7 ? cross(a, D{1, 0, 0}) : cross(a, D{0, 1, 0}); e1 = unit(e1); const D e2 = cross(a, e1); double I = 0, W = 0;
        for (const Node& x : nd) { const D d = x.r - o; const double h = dot(d, a), X = dot(d, e1), Y = dot(d, e2), dth = (X * dot(x.dr, e2) - Y * dot(x.dr, e1)) / (X * X + Y * Y); I += -h * dth; W += dth; offAt(x, std::fabs(len(d) - Rr)); }
        const long long w = std::llround(W / (2 * PI)); const int k = (w % 2 != 0) ? 1 : (sig * I > 0 && sig * I < 4 * PI * Rr) ? 0 : 2; const double S = I + sig * 2 * PI * Rr * k;
        if (!(sig * S > 0 && sig * S < 4 * PI * Rr)) { note(gi, "a sphere face whose area is not told"); continue; }
        flux = dot(o - c, VA) / 3 + Rr * Rr * S / 3; area = std::fabs(Rr * S); } }
    else {  // a B-spline surface: the loops in its parameters, the flux over the region between them line by line
      const step_detail::Nurbs& nb = *s.nurbs; if (nb.du > 8 || nb.dv > 8 || nb.du < 1 || nb.dv < 1 || g.loops.empty()) { note(gi, "a B-spline surface of a degree not taken here, or without edges"); continue; }
      const Proj& PJ = projOf(g.surf); const double u0 = PJ.u0, u1 = PJ.u1, v0 = PJ.v0, v1 = PJ.v1;
      auto at = [&](double u, double v, D& X, D& Xu, D& Xv) { PJ.at(u, v, X, Xu, Xv); };
      double dprev = 0;
      auto project = [&](const D& P, bool have, double& u, double& v) { const double d = PJ.project(P, have, 4 * dprev + 1e-10 * (1 + len(P)), u, v); dprev = d; return d; };
      // is the surface closed along u, along v? (the scan runs along the closed parameter: p; the lines across it: q)
      bool cu = true, cv = true; for (int i = 0; i <= 8; ++i) { D A, B, a, b; at(u0, v0 + (v1 - v0) * i / 8, A, a, b); at(u1, v0 + (v1 - v0) * i / 8, B, a, b); if (len(A - B) > 1e-9 * (1 + len(A))) cu = false; at(u0 + (u1 - u0) * i / 8, v0, A, a, b); at(u0 + (u1 - u0) * i / 8, v1, B, a, b); if (len(A - B) > 1e-9 * (1 + len(A))) cv = false; }
      if (cu && cv) { note(gi, "a B-spline surface closed both ways"); continue; }
      const bool pIsU = cu; const double T = cu ? u1 - u0 : cv ? v1 - v0 : 0, P0 = pIsU ? u0 : v0, P1 = pIsU ? u1 : v1;  // (p = u when the surface is closed along u, else p = v; T: its period, 0: none)
      std::vector<std::vector<std::array<double, 2>>> polys; bool jump = false, winds = false; double area2 = 0; std::vector<std::array<double, 2>> uvn; std::vector<D> drn, pn;  // (uvn, drn, pn: every node of the loops in the surface's parameters, its step, and the node itself)
      for (const auto& lp : loops) { std::vector<std::array<double, 2>> pg; double u = 0, v = 0; bool have = false;
        for (const Run& r : lp) { std::vector<D> pts{r.p0}; for (const Node& x : r.nd) pts.push_back(x.r); pts.push_back(r.p1);
          for (size_t pi = 0; pi < pts.size(); ++pi) { const D& P = pts[pi]; const double d = project(P, have, u, v); have = true; R.off = std::max(R.off, d); if (pi > 0 && pi + 1 < pts.size()) { R.leak += d * len(r.nd[pi - 1].dr) * len(P - c) / 3; uvn.push_back({u, v}); drn.push_back(r.nd[pi - 1].dr); pn.push_back(P); } double p = pIsU ? u : v; const double q = pIsU ? v : u;
            if (!pg.empty()) { if (T > 0) p += T * std::round((pg.back()[0] - p) / T); if (std::fabs(p - pg.back()[0]) > 0.45 * (P1 - P0) || std::fabs(q - pg.back()[1]) > 0.5 * (pIsU ? v1 - v0 : u1 - u0)) jump = true; }
            pg.push_back({p, q}); } }
        if (pg.empty()) continue;
        if (std::fabs(pg.back()[0] - pg.front()[0]) > 0.5 * (P1 - P0)) winds = true;
        for (size_t i = 0; i < pg.size(); ++i) { const auto& p = pg[i]; const auto& q = pg[(i + 1) % pg.size()]; area2 += p[0] * q[1] - q[0] * p[1]; }
        polys.push_back(std::move(pg)); }
      if (jump) { note(gi, "a B-spline face whose loop jumps in the surface's parameters (a pole, or a fold)"); continue; }
      // (which way round: (u, v) counter-clockwise is the surface's normal X_u x X_v; in (p, q) = (v, u) it is the other way. A loop that goes round the closed parameter has no area to tell by: the file's word is taken)
      const double orient = winds ? sig : (area2 > 0) == pIsU ? 1.0 : -1.0; if (orient != sig) note(gi, "a B-spline face with its loops the wrong way round");
      double pmin = 1e300, pmax = -1e300; for (const auto& pg : polys) for (const auto& p : pg) { pmin = std::min(pmin, p[0]); pmax = std::max(pmax, p[0]); }
      if (winds) { pmin = P0; pmax = P1; }
      const std::vector<double>& kp = pIsU ? nb.ku : nb.kv; const std::vector<double>& kq = pIsU ? nb.kv : nb.ku; const int dp = pIsU ? nb.du : nb.dv, np = pIsU ? nb.nu : nb.nv, dq = pIsU ? nb.dv : nb.du, nq = pIsU ? nb.nv : nb.nu;
      std::vector<double> vb{pmin}; if (T > 0 && !winds) { for (int w = -2; w <= 2; ++w) for (int i = dp; i <= np; ++i) { const double k = kp[(size_t)i] + w * T; if (k > pmin && k < pmax) vb.push_back(k); } std::sort(vb.begin(), vb.end()); vb.erase(std::unique(vb.begin(), vb.end()), vb.end()); }
      else for (int i = dp + 1; i < np; ++i) if (kp[(size_t)i] > vb.back() && kp[(size_t)i] < pmax) vb.push_back(kp[(size_t)i]);
      vb.push_back(pmax);
      std::vector<double> ub; for (int i = dq; i <= nq; ++i) if (ub.empty() || kq[(size_t)i] > ub.back()) ub.push_back(kq[(size_t)i]);
      double total = 0; bool odd = false;
      for (size_t bi = 0; bi + 1 < vb.size(); ++bi) { const int ns = std::max(8, (int)std::ceil(strips * (vb[bi + 1] - vb[bi]) / (pmax - pmin)));
        for (int si = 0; si < ns; ++si) { const double a = vb[bi] + (vb[bi + 1] - vb[bi]) * si / ns, b = vb[bi] + (vb[bi + 1] - vb[bi]) * (si + 1) / ns;
          for (int gk = 0; gk < 2; ++gk) { const double v = 0.5 * (a + b) + 0.5 * (b - a) * (gk ? 0.5773502691896257 : -0.5773502691896257), wv = 0.5 * (b - a);
            std::vector<double> xs; for (const auto& pg : polys) for (size_t i = 0; i + (winds ? 1 : 0) < pg.size(); ++i) { const auto& p = pg[i]; const auto& q = pg[(i + 1) % pg.size()];
              for (int w = (T > 0 ? -2 : 0); w <= (T > 0 ? 2 : 0); ++w) { const double vv = v + w * T; if ((p[0] <= vv) != (q[0] <= vv)) xs.push_back(p[1] + (q[1] - p[1]) * (vv - p[0]) / (q[0] - p[0])); } }
            std::sort(xs.begin(), xs.end()); if (xs.size() % 2) odd = true;
            double pv = v; if (T > 0) { pv = P0 + std::fmod(v - P0, T); if (pv < P0) pv += T; }
            for (size_t i = 0; i + 1 < xs.size(); i += 2) { std::vector<double> br{xs[i]}; for (double k : ub) if (k > br.back() && k < xs[i + 1]) br.push_back(k); br.push_back(xs[i + 1]);
              for (size_t j = 0; j + 1 < br.size(); ++j) for (int part = 0; part < 2; ++part) { const double p0 = br[j] + (br[j + 1] - br[j]) * part / 2, p1 = br[j] + (br[j + 1] - br[j]) * (part + 1) / 2;
                for (int k = 0; k < 8; ++k) { D X, Xu, Xv; const double qq = 0.5 * (p0 + p1) + 0.5 * (p1 - p0) * GX[k]; if (pIsU) at(pv, qq, X, Xu, Xv); else at(qq, pv, X, Xu, Xv); total += dot(X - c, cross(Xu, Xv)) / 3 * GW[k] * 0.5 * (p1 - p0) * wv; if (visit) (*visit)(gi, X, cross(Xu, Xv) * (orient * GW[k] * 0.5 * (p1 - p0) * wv)); } } } } } }
      if (odd) { note(gi, "a B-spline face whose loops do not bound a region in the surface's parameters"); continue; }
      // The same flux a second way, and the one that is reported: Green's theorem in the surface's parameters. With
      // f = (X - c) . (X_u x X_v) / 3 and G(p, q) = the integral of f from the surface's border q = q0 to q, the flux
      // through the face is -(the integral of G du along its loops) when q = v, +(the integral of G dv) when q = u -
      // the loops as the face has them (counter-clockwise about ITS normal), whichever way the face looks. The loops
      // are the curves themselves at their Gauss nodes (no polygon), and G is a Gauss sum over the knot spans of q:
      // the sum converges like the quadrature, where the sum line by line converges like 1 / strips (a loop along a
      // line of the scan, a loop touching one) and stops at the polygon's distance from the curve (2026-12-10: the
      // face of ABC 00000100, solid 2, with 30 scallops - line by line 3.1e-5 off with 3000 strips, 5.9e-6 with 12000).
      // The line-by-line sum stays as the check of the region (`odd`, `orient`) and as a second number (`scan`).
      { double green = 0; const double q0 = pIsU ? v0 : u0;
        for (size_t i = 0; i < uvn.size(); ++i) { const double u = uvn[i][0], v = uvn[i][1]; D X, Xu, Xv; at(u, v, X, Xu, Xv);
          double a11 = dot(Xu, Xu), a12 = dot(Xu, Xv), a22 = dot(Xv, Xv); const double b1 = dot(Xu, drn[i]), b2 = dot(Xv, drn[i]);
          // (a node off the surface - the file's edge is not on it: the step of its FOOT on the surface, which is what
          //  the loop in the parameters is. With w = the node less its foot: (X_u.X_u - w.X_uu) du + (X_u.X_v - w.X_uv) dv
          //  = X_u.dr, and the like for v. The second derivatives by differences: they come times w, which is small.)
          const D wd = pn[i] - X; if (len(wd) > 1e-12 * size) { const double hu = 1e-6 * (u1 - u0), hv = 1e-6 * (v1 - v0), ua = std::max(u - hu, u0), ub2 = std::min(u + hu, u1 - PJ.eu), va = std::max(v - hv, v0), vb2 = std::min(v + hv, v1 - PJ.ev);
            D Y, Au, Av, Bu, Bv; at(ua, v, Y, Au, Av); at(ub2, v, Y, Bu, Bv); const D Xuu = (Bu - Au) * (1 / (ub2 - ua)), Xuv1 = (Bv - Av) * (1 / (ub2 - ua)); at(u, va, Y, Au, Av); at(u, vb2, Y, Bu, Bv); const D Xvv = (Bv - Av) * (1 / (vb2 - va)), Xuv2 = (Bu - Au) * (1 / (vb2 - va));
            a11 -= dot(wd, Xuu); a12 -= 0.5 * (dot(wd, Xuv1) + dot(wd, Xuv2)); a22 -= dot(wd, Xvv); }
          const double det = a11 * a22 - a12 * a12; if (!(std::fabs(det) > 0)) continue;
          const double du = (b1 * a22 - b2 * a12) / det, dv = (a11 * b2 - a12 * b1) / det, q = pIsU ? v : u;
          std::vector<double> br{q0}; for (double k : ub) if (k > br.back() && k < q) br.push_back(k); if (q > br.back()) br.push_back(q);
          double G = 0;
          for (size_t j = 0; j + 1 < br.size(); ++j) for (int part = 0; part < 2; ++part) { const double a = br[j] + (br[j + 1] - br[j]) * part / 2, b = br[j] + (br[j + 1] - br[j]) * (part + 1) / 2;
            for (int k = 0; k < 8; ++k) { D Y, Yu, Yv; const double qq = 0.5 * (a + b) + 0.5 * (b - a) * GX[k]; if (pIsU) at(u, qq, Y, Yu, Yv); else at(qq, v, Y, Yu, Yv); G += dot(Y - c, cross(Yu, Yv)) / 3 * GW[k] * 0.5 * (b - a); } }
          green += pIsU ? -G * du : G * dv; }
        flux = green; R.scan[gi] = orient * total; R.scanDiff += std::fabs(flux - R.scan[gi]);
        // (the two must tell one story: a line-by-line sum further off than its coarseness explains - a few lines' worth
        //  of the flux, 2e-3 of it with 3000 lines; measured at most 1.8e-4 with 300 lines, 3.1e-5 with 3000 - is a face not covered)
        if (std::fabs(flux - R.scan[gi]) > 6.0 / strips * (std::fabs(flux) + 0.01 * size * size * size)) { note(gi, "a B-spline face whose flux along its loops and line by line differ"); continue; } } }
    R.V += flux; R.byKind[kind] += flux; ++R.nKind[kind]; R.face[gi] = flux; R.area[gi] = area;
    if (say) std::printf("face %zu: kind %d %s, loops %zu, nodes %zu, flux %.12g, area %.12g, off so far %.3g, gap so far %.3g, line by line %.12g\n", gi, kind, g.same ? "same" : "against", g.loops.size(), nd.size(), flux, area, R.off, R.gap, R.scan[gi]);
  }
  return R;
}
static int run(const LooseBrep& in, bool say) {
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}; for (const D& v : in.verts) for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], v[k]); hi[k] = std::max(hi[k], v[k]); }
  const double diag = in.verts.empty() ? 1 : std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
  const Result a = volume(in, false, say), b = volume(in, true, false), sn = volume(in, false, false, true);
  auto esc = [](const std::string& s) { std::string o; for (char ch : s) { if (ch == '"' || ch == 92) o += (char)92; if ((unsigned char)ch >= 32) o += ch; } return o; };
  std::printf("{\"faces\": %zu, \"bad\": %d, \"volume\": %.17g, \"volume_through_vertices\": %.17g, \"volume_snapped\": %.17g, \"snapped\": %d, \"unsnapped\": %d, \"gap_snapped\": %.3g, \"bad_through\": %d, \"gap\": %.3g, \"gap_through\": %.3g, \"off\": %.3g, \"leak\": %.3g, \"diag\": %.6g, \"planes\": %d, \"cylinders\": %d, \"spheres\": %d, \"cones\": %d, \"tori\": %d, \"freeform\": %d, \"of_planes\": %.17g, \"of_cylinders\": %.17g, \"of_spheres\": %.17g, \"of_cones\": %.17g, \"of_tori\": %.17g, \"of_freeform\": %.17g, \"line_by_line_diff\": %.3g, \"line_by_line_diff_snapped\": %.3g, \"bad_snapped\": %d, \"notes\": \"%s\"}\n",
              in.faces.size(), a.bad, a.V, b.V, sn.V, sn.snapped, sn.unsnapped, sn.gap, b.bad, a.gap, b.gap, a.off, a.leak, diag, a.nKind[0], a.nKind[1], a.nKind[2], a.nKind[3], a.nKind[4], a.nKind[5], a.byKind[0], a.byKind[1], a.byKind[2], a.byKind[3], a.byKind[4], a.byKind[5], a.scanDiff, sn.scanDiff, sn.bad, esc(a.notes).c_str());
  return 0;
}
}  // namespace rv2

// ---- moved: how far the reader of tangent edges (ttSpecOfBrep) put the surfaces of solid k from the file's (doubles:
// a measurement). For every face on a surface with an equation: the points of its loops, set onto the file's surface,
// against the exact surface the reader made for it (the one of its kind that is nearest) - the mean distance along the
// file's normal (weighted by the length of the loops), the largest, and what the mean move does to the volume in the
// first order (- mean x area for a face whose normal is the surface's). The sum of those is what the reading changed
// the volume by, as far as the surfaces go; rv2 (above) gives the areas and the points.
static int moved(const LooseBrep& in, double rel) {
  double lo[3], hi[3]; if (!tbBoxOfBrep(in, lo, hi)) { std::printf("{\"status\": \"nothing\"}\n"); return 0; }
  const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), tol = rel * diag;
  TtSpec spec; std::string why; bool ok = false;
  try { ok = ttSpecOfBrep(in, tol, spec, why); } catch (const std::exception& e) { why = e.what(); }
  if (!ok) { std::printf("{\"status\": \"not described\", \"why\": \"%s\"}\n", esc(why).c_str()); return 0; }
  // the exact surfaces in doubles, as a file would give them
  std::vector<LooseSurface> forms;
  for (const TtForm& f : spec.forms) { LooseSurface s; s.kind = f.kind; auto set = [](double* q, const V3& v) { for (int k = 0; k < 3; ++k) q[k] = v[k].toDouble(); };
    auto unitTo = [](double* q) { const double l = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]); for (int k = 0; k < 3; ++k) q[k] /= l; return l; };
    if (f.kind == 0) { set(s.a, f.pl.n); const double l = unitTo(s.a), d = f.pl.d.toDouble() / l; for (int k = 0; k < 3; ++k) s.o[k] = s.a[k] * d; }
    else if (f.kind == 1) { set(s.o, f.cy.c); set(s.a, f.cy.a); unitTo(s.a); s.r = std::sqrt(f.cy.r2.toDouble()); }
    else if (f.kind == 2) { set(s.o, f.sp.c); s.r = std::sqrt(f.sp.r2.toDouble()); }
    else if (f.kind == 3) { set(s.o, f.co.v); set(s.a, f.co.a); unitTo(s.a); s.r = 0; s.ang = std::atan(std::sqrt(f.co.k.toDouble())); }  // (o: the apex; the nappe is chosen below)
    else if (f.kind == 4) { set(s.o, f.to.c); set(s.a, f.to.a); unitTo(s.a); s.r = f.to.R.toDouble(); s.r2 = f.to.r.toDouble(); }
    forms.push_back(s); }
  // (the faces on B-spline surfaces: the points of the integral over the face, each against the nearest of the reader's surfaces without an equation)
  std::vector<std::vector<std::pair<rv2::D, rv2::D>>> ffPts(in.faces.size());
  const std::function<void(size_t, const rv2::D&, const rv2::D&)> keep = [&](size_t gi, const rv2::D& X, const rv2::D& nA) { ffPts[gi].push_back({X, nA}); };
  const rv2::Result ar = rv2::volume(in, false, false, false, 120, &keep);
  std::vector<std::vector<tb_detail::PatchD>> ffForm; for (size_t i = 0; i < spec.forms.size(); ++i) if (spec.forms[i].kind < 0) { std::vector<tb_detail::PatchD> pd; for (const BezierPatch& b : spec.tb.surfaces[i]) pd.emplace_back(b); ffForm.push_back(std::move(pd)); }
  std::printf("{\"status\": \"described\", \"diag\": %.6g, \"tol\": %.3g, \"faces\": [", diag, tol); double sum = 0, worst = 0; int unmatched = 0, freeform = 0; bool first = true;
  for (size_t gi = 0; gi < in.faces.size(); ++gi) { const LooseBFace& g = in.faces[gi]; if (g.surf < 0 || g.surf >= (int)in.surfs.size()) continue; LooseSurface fs = in.surfs[(size_t)g.surf];
    if (fs.kind < 0) { LooseSurface r = fs; bool flip = false; bool is = false; try { is = fs.nurbs && fs.pts.size() >= 6 && step_detail::recognize(r, 0.1 * tol, flip); } catch (const std::exception&) {} if (!is || r.kind < 0 || r.kind > 4) { ++freeform;
        double bestMax = 1e300, bestDV = 0, bestArea = 0; for (const auto& pd : ffForm) { double mx = 0, dv = 0, area = 0; for (const auto& pn : ffPts[gi]) { const steptb_detail::SFoot f = steptb_detail::footOn(pd, pn.first); if (f.patch < 0) { mx = 1e300; break; } double X[3]; pd[(size_t)f.patch].eval(f.u, f.v, X); const double l = std::sqrt(pn.second[0] * pn.second[0] + pn.second[1] * pn.second[1] + pn.second[2] * pn.second[2]); double sd = 0; for (size_t k = 0; k < 3; ++k) sd += (X[k] - pn.first[k]) * pn.second[k]; mx = std::max(mx, f.dist); dv += sd; area += l; if (mx > bestMax) break; } if (mx < bestMax) { bestMax = mx; bestDV = dv; bestArea = area; } }
        if (bestMax < 100 * tol && !ffPts[gi].empty()) { sum += bestDV; worst = std::max(worst, bestMax); std::printf("%s{\"f\": %zu, \"kind\": -1, \"area\": %.6g, \"mean\": %.3g, \"max\": %.3g, \"dV\": %.3g}", first ? "" : ", ", gi, bestArea, bestArea > 0 ? -(g.same ? 1.0 : -1.0) * bestDV / bestArea : 0.0, bestMax, bestDV); first = false; } else ++unmatched;
        continue; } fs = r; }
    std::vector<rv2::Node> nd; bool got = true;
    for (const auto& lp : g.loops) for (const LooseUse& u : lp) { if (u.edge < 0 || u.edge >= (int)in.edges.size()) { got = false; break; } const LooseEdge& e = in.edges[(size_t)u.edge]; rv2::Run r; if (e.v0 < 0 || e.v1 < 0 || !rv2::edgeRun(in, e, false, 1, r)) { got = false; break; } nd.insert(nd.end(), r.nd.begin(), r.nd.end()); }
    if (!got || nd.empty()) { ++unmatched; continue; }
    std::vector<rv2::D> pts, nrm; std::vector<double> w; double wsum = 0;
    for (const rv2::Node& x : nd) { rv2::D p = x.r, n; for (int it = 0; it < 4; ++it) { const double d = rv2::distTo(fs, p, n); for (size_t k = 0; k < 3; ++k) p[k] -= d * n[k]; } rv2::distTo(fs, p, n); pts.push_back(p); nrm.push_back(n); const double l = std::sqrt(x.dr[0] * x.dr[0] + x.dr[1] * x.dr[1] + x.dr[2] * x.dr[2]); w.push_back(l); wsum += l; }
    double bestMax = 1e300, bestMean = 0; int best = -1;
    for (size_t fi = 0; fi < forms.size(); ++fi) { LooseSurface s = forms[fi]; if (s.kind != fs.kind) continue;
      if (s.kind == 3) { const double sg = s.a[0] * fs.a[0] + s.a[1] * fs.a[1] + s.a[2] * fs.a[2] > 0 ? 1 : -1, side = std::tan(fs.ang) >= 0 ? 1 : -1;  // (the file's cone widens along its axis when its angle is positive: the nappe on that side of the apex)
        for (int k = 0; k < 3; ++k) s.a[k] *= side * sg; }
      double mx = 0, mean = 0;
      for (size_t i = 0; i < pts.size(); ++i) { rv2::D n; double d = rv2::distTo(s, pts[i], n); if (n[0] * nrm[i][0] + n[1] * nrm[i][1] + n[2] * nrm[i][2] < 0) d = -d; mx = std::max(mx, std::fabs(d)); mean += d * w[i]; }
      if (mx < bestMax) { bestMax = mx; bestMean = mean / wsum; best = (int)fi; } }
    if (best < 0 || bestMax > 100 * tol) { ++unmatched; continue; }
    const double dV = -(g.same ? 1.0 : -1.0) * bestMean * ar.area[gi]; sum += dV; worst = std::max(worst, bestMax);
    std::printf("%s{\"f\": %zu, \"kind\": %d, \"area\": %.6g, \"mean\": %.3g, \"max\": %.3g, \"dV\": %.3g}", first ? "" : ", ", gi, fs.kind, ar.area[gi], bestMean, bestMax, dV); first = false; }
  std::printf("], \"sum_dV\": %.6g, \"max_moved\": %.3g, \"max_moved_in_tolerances\": %.3g, \"unmatched\": %d, \"freeform\": %d}\n", sum, worst, worst / tol, unmatched, freeform);
  return 0;
}

static void volume(const char* name, const TbSolid& T) {
  if (T.faces.empty()) { std::printf(", \"%s\": null", name); return; }
  const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
  std::printf(", \"%s\": {\"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"rings\": %zu, \"arcs\": %zu, \"volume\": %.17g, \"volume_spread\": %.3g}", name, c.faces, c.edges, c.vertices, c.rings, c.arcs, v.mean(), v.spread());
}
static int readCut(const LooseBrep& b, const std::string& mode, int argc, char** argv) {
  const int nCut = mode == "cut" ? 1 : 0; const int relArg = 4 + 2 * nCut;
  if (argc < relArg) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  const double rel = argc > relArg ? std::atof(argv[relArg]) : 1e-5;
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (const LooseBFace& fc : b.faces) for (const auto& l : fc.loops) for (const LooseUse& u : l) { const LooseEdge& e = b.edges[(size_t)u.edge]; if (e.v0 < 0 || e.v1 < 0) continue; for (const auto& x : edgePoints(b, e, 32)) for (size_t c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], x[c]); hi[c] = std::max(hi[c], x[c]); } }
  const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), tol = rel * diag;
  if (!(lo[0] <= hi[0])) { std::printf("{\"file_faces\": %zu, \"status\": \"not read\", \"seconds\": 0, \"why\": \"no edges (a solid of faces without edges: not yet)\"}\n", b.faces.size()); return 0; }
  std::printf("{\"file_faces\": %zu, \"diag\": %.6g, \"tol\": %.3g", b.faces.size(), diag, tol); std::fflush(stdout);
  TbSolid T; std::string why, why2; double t0 = now(); const char* via = "tb";
  bool ok = mode != "only" && tbSolidOfBrep(b, tol, T, why);
  if (!ok && (mode == "only" || why.find("tangent edge") != std::string::npos || ttKissInBrep(b, tol))) { via = "tangent"; ok = ttSolidOfBrep(b, tol, T, why2); }  // (a circle that touches a line in a vertex: no tangent edge, and read by ttSolidOfBrep all the same)
  if (!ok) { std::printf(", \"status\": \"not read\", \"seconds\": %.3f, \"why\": \"%s\", \"why_tangent\": \"%s\"}\n", now() - t0, esc(why).c_str(), esc(why2).c_str()); return 0; }
  std::printf(", \"via\": \"%s\", \"twins\": %zu, \"read_seconds\": %.3f", via, (size_t)std::count_if(T.twin.begin(), T.twin.end(), [](int x) { return x >= 0; }) / 2, now() - t0); volume("solid", T); std::fflush(stdout);
  if (nCut == 0) { std::printf(", \"status\": \"read\"}\n"); return 0; }
  const int ax = std::atoi(argv[4]); const double fr = std::atof(argv[5]);
  V3 n(Q(0), Q(0), Q(0)); n[ax] = Q(1); const Q d = Q::fromDouble(lo[ax] + fr * (hi[ax] - lo[ax]));
  t0 = now(); std::array<TbSolid, 2> parts;
  try { parts = tbCut(T, n, d); }
  catch (const BoolError& e) { if (e.stage == "internal") throw; std::printf(", \"status\": \"cut 1 refused\", \"cut_seconds\": %.3f, \"why\": \"%s\"}\n", now() - t0, esc(e.what()).c_str()); return 0; }
  std::printf(", \"cut1_seconds\": %.3f", now() - t0);
  volume("below", parts[0]); volume("above", parts[1]);
  std::printf(", \"status\": \"cut\"}\n"); return 0;
}

// ---- near: the file vertex of solid k next to a point - its edges (t: the faces touch all along it, p: in part,
// o: not), their two surfaces (number in the file and kind), the unit normals of the surfaces at the vertex, and for
// every three of the surfaces there the determinant of their normals. Doubles: a measurement, to look at a refusal.
static int nearVertex(const LooseBrep& in, const D3& q) {
  const size_t nF = in.faces.size(), nE = in.edges.size(); if (in.verts.empty()) { std::printf("{\"status\": \"near\", \"vertex\": -1}\n"); return 0; }
  std::vector<std::vector<int>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) uses[(size_t)u.edge].push_back((int)f);
  size_t v = 0; for (size_t i = 1; i < in.verts.size(); ++i) if (lenD(in.verts[i] - q) < lenD(in.verts[v] - q)) v = i;
  const D3 X = in.verts[v];
  std::map<int, CSurf> S;
  auto surf = [&](int s) -> CSurf& { const auto it = S.find(s); if (it != S.end()) return it->second;
    CSurf c; c.ls = &in.surfs[(size_t)s]; const LooseSurface& ls = *c.ls;
    c.type = ls.kind == 0 ? 'P' : ls.kind == 1 ? 'C' : ls.kind == 2 ? 'S' : ls.kind == 3 ? 'K' : ls.kind == 4 ? 'T' : ls.nurbs ? 'F' : '?';
    if (ls.kind < 0 && ls.nurbs) { const step_detail::Nurbs& nb = *ls.nurbs;
      try { std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
        for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
        for (const auto& x : nb.xyz) cp.push_back(V3(Q::fromDouble(x[0]), Q::fromDouble(x[1]), Q::fromDouble(x[2])));
        for (double x : nb.w) { w.push_back(Q::fromDouble(x)); if (x != 1) rational = true; }
        if (w.size() != cp.size()) rational = false;
        c.bp = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches();
        for (const BezierPatch& b : c.bp) c.pd.emplace_back(b); c.mates = tb_detail::seamsOf(c.bp); c.ok = true;
      } catch (const std::exception&) { c.ok = false; } }
    return S[s] = std::move(c); };
  std::printf("{\"status\": \"near\", \"vertex\": %zu, \"at\": [%.10g, %.10g, %.10g], \"distance\": %.3g, \"edges\": [", v, X[0], X[1], X[2], lenD(X - q));
  std::set<int> ss; bool first = true;
  for (size_t e = 0; e < nE; ++e) { const LooseEdge& le = in.edges[e]; if ((le.v0 != (int)v && le.v1 != (int)v) || uses[e].size() != 2) continue;
    const int sa = in.faces[(size_t)uses[e][0]].surf, sb = in.faces[(size_t)uses[e][1]].surf; ss.insert(sa); ss.insert(sb);
    const CSurf &A = surf(sa), &B = surf(sb); const std::vector<D3> p = edgePoints(in, le, 8); int small = 0, cnt = 0; double smax = 0;
    for (size_t i = 1; i + 1 < p.size(); ++i) { D3 na, nb; int x, y; if (!normalAt(A, p[i], na, x) || !normalAt(B, p[i], nb, y)) continue; ++cnt; const double s = lenD(crossD(na, nb)); smax = std::max(smax, s); if (s < 1e-3) ++small; }
    const LooseCurve* c = le.curve >= 0 && le.curve < (int)in.curves.size() ? &in.curves[(size_t)le.curve] : nullptr;
    D3 dir{{0, 0, 0}}; if (p.size() >= 2) dir = le.v0 == (int)v ? unitD(p[1] - p[0]) : unitD(p[p.size() - 2] - p[p.size() - 1]);
    std::printf("%s{\"edge\": %zu, \"key\": \"%s%c%c\", \"faces\": [%d, %d], \"surfaces\": [%d, %d], \"curve\": \"%s\", \"closed\": %s, \"sin_max\": %.3g, \"leaves\": [%.6g, %.6g, %.6g]}", first ? "" : ", ", e, cnt > 0 && small == cnt ? "t:" : cnt > 0 && small ? "p:" : "o:", A.type, B.type,
                uses[e][0], uses[e][1], sa, sb, le.curve == -2 ? "line" : !c ? "?" : c->kind == 0 ? "line" : c->kind == 1 ? "circle" : c->kind == 2 ? "bspline" : "other", le.v0 == le.v1 ? "true" : "false", smax, dir[0], dir[1], dir[2]); first = false; }
  std::printf("], \"surfaces\": ["); first = true; std::map<int, D3> N;
  for (int s : ss) { D3 n{{0, 0, 0}}; int w = 0; const bool ok = normalAt(surf(s), X, n, w); if (ok) N[s] = n; const LooseSurface& ls = in.surfs[(size_t)s];
    std::printf("%s{\"surface\": %d, \"kind\": \"%c\", \"r\": %.10g, \"r2\": %.10g, \"distance\": %.3g, \"normal\": [%.9g, %.9g, %.9g]}", first ? "" : ", ", s, surf(s).type, ls.r, ls.r2, looseSurfaceDistance(ls, X.data()), n[0], n[1], n[2]); first = false; }
  std::printf("], \"dets\": {"); first = true;
  for (auto a = N.begin(); a != N.end(); ++a) for (auto b = std::next(a); b != N.end(); ++b) for (auto c = std::next(b); c != N.end(); ++c) {
    std::printf("%s\"%d %d %d\": %.3g", first ? "" : ", ", a->first, b->first, c->first, dotD(a->second, crossD(b->second, c->second))); first = false; }
  std::printf("}}\n"); return 0;
}

// ---- ccensus: the vertices of solid k that are no point of three surfaces in general position (doubles: a
// measurement) - four or more surfaces there (the same surface given twice counts once, as in vcensus), or three whose
// normals lie in one plane. One signature per such vertex: "s<surfaces> <their kinds> | <its edges, as in vcensus> |
// L<n> T<n>": L, how many three of its surfaces have their normals in one plane with no two of them parallel (three
// surfaces round one curve, or two curves that touch); T, how many pairs of its surfaces touch there.
static int cornerCensus(const LooseBrep& in) {
  const size_t nF = in.faces.size(), nE = in.edges.size();
  std::vector<std::vector<int>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) uses[(size_t)u.edge].push_back((int)f);
  std::map<int, CSurf> S; D3 lo{{1e300, 1e300, 1e300}}, hi{{-1e300, -1e300, -1e300}};
  for (const D3& v : in.verts) for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], v[k]); hi[k] = std::max(hi[k], v[k]); }
  const double diag = lo[0] <= hi[0] ? lenD(hi - lo) : 1, eps = 1e-7 * diag;
  std::map<int, int> rep;
  for (const LooseBFace& f : in.faces) { if (f.surf < 0 || f.surf >= (int)in.surfs.size() || S.count(f.surf)) continue;
    CSurf c; c.ls = &in.surfs[(size_t)f.surf]; const LooseSurface& ls = *c.ls;
    c.type = ls.kind == 0 ? 'P' : ls.kind == 1 ? 'C' : ls.kind == 2 ? 'S' : ls.kind == 3 ? 'K' : ls.kind == 4 ? 'T' : ls.nurbs ? 'F' : '?';
    if (ls.kind < 0 && ls.nurbs) { const step_detail::Nurbs& nb = *ls.nurbs;
      try { std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
        for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
        for (const auto& x : nb.xyz) cp.push_back(V3(Q::fromDouble(x[0]), Q::fromDouble(x[1]), Q::fromDouble(x[2])));
        for (double x : nb.w) { w.push_back(Q::fromDouble(x)); if (x != 1) rational = true; }
        if (w.size() != cp.size()) rational = false;
        c.bp = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches();
        for (const BezierPatch& b : c.bp) c.pd.emplace_back(b); c.mates = tb_detail::seamsOf(c.bp); c.ok = true;
      } catch (const std::exception&) { c.ok = false; } }
    int same = f.surf;
    if (ls.kind >= 0 && ls.kind != 3) for (const auto& kv : S) { const LooseSurface& y = *kv.second.ls; if (y.kind != ls.kind || rep.at(kv.first) != kv.first) continue;
      const D3 xo = arr(ls.o), xa = unitD(arr(ls.a)), yo = arr(y.o), ya = unitD(arr(y.a)), w = xo - yo; const bool par = ls.kind == 2 || lenD(crossD(xa, ya)) < 1e-9;
      if (ls.kind == 0 ? (par && std::fabs(dotD(w, ya)) < eps) : ls.kind == 1 ? (par && lenD(w - ya * dotD(w, ya)) < eps && std::fabs(ls.r - y.r) < eps) : (par && lenD(w) < eps && std::fabs(ls.r - y.r) < eps && (ls.kind == 2 || std::fabs(ls.r2 - y.r2) < eps))) { same = kv.first; break; } }
    rep[f.surf] = same; S[f.surf] = std::move(c); }
  std::vector<std::vector<std::string>> keys(in.verts.size()); std::vector<std::set<int>> at(in.verts.size());
  for (size_t e = 0; e < nE; ++e) {
    if (uses[e].size() != 2) continue; const LooseEdge& le = in.edges[e]; if (le.v0 < 0 || le.v1 < 0 || le.v0 >= (int)in.verts.size() || le.v1 >= (int)in.verts.size()) continue;
    const int sa = rep.at(in.faces[(size_t)uses[e][0]].surf), sb = rep.at(in.faces[(size_t)uses[e][1]].surf); if (sa == sb) continue;
    const CSurf *A = &S.at(sa), *B = &S.at(sb); if (A->type > B->type) std::swap(A, B);
    const std::vector<D3> p = edgePoints(in, le, 8); int small = 0, cnt = 0;
    for (size_t i = 1; i + 1 < p.size(); ++i) { D3 na, nb; int x, y; if (!normalAt(*A, p[i], na, x) || !normalAt(*B, p[i], nb, y)) continue; ++cnt; if (lenD(crossD(na, nb)) < 1e-3) ++small; }
    const std::string key = std::string(cnt > 0 && small == cnt ? "t:" : cnt > 0 && small ? "p:" : "o:") + A->type + B->type;
    for (int v : {le.v0, le.v1}) { keys[(size_t)v].push_back(key); at[(size_t)v].insert(sa); at[(size_t)v].insert(sb); if (le.v0 == le.v1) break; }
  }
  std::map<std::string, int> sig; std::map<std::string, std::array<double, 3>> where;
  for (size_t v = 0; v < in.verts.size(); ++v) { if (at[v].size() < 3) continue;
    std::vector<std::pair<int, D3>> N; std::string kinds; bool ok = true;
    for (int s : at[v]) { D3 n; int w; if (!normalAt(S.at(s), in.verts[v], n, w)) { ok = false; break; } N.push_back({s, n}); kinds += S.at(s).type; }
    if (!ok) { ++sig["s" + std::to_string(at[v].size()) + " (a normal is not found)"]; continue; }
    std::sort(kinds.begin(), kinds.end()); int L = 0, Tn = 0;
    for (size_t a = 0; a < N.size(); ++a) for (size_t b = a + 1; b < N.size(); ++b) { const bool tab = lenD(crossD(N[a].second, N[b].second)) < 1e-3; if (tab) ++Tn;
      for (size_t c = b + 1; c < N.size(); ++c) if (!tab && lenD(crossD(N[a].second, N[c].second)) >= 1e-3 && lenD(crossD(N[b].second, N[c].second)) >= 1e-3 && std::fabs(dotD(N[a].second, crossD(N[b].second, N[c].second))) < 1e-6) ++L; }
    if (at[v].size() == 3 && L == 0 && Tn == 0) continue;
    std::vector<std::string> ks = keys[v]; std::sort(ks.begin(), ks.end());
    std::string k = "s" + std::to_string(at[v].size()) + " " + kinds + " |"; for (const std::string& x : ks) k += " " + x; k += " | L" + std::to_string(L) + " T" + std::to_string(Tn);
    if (!sig.count(k)) where[k] = in.verts[v]; ++sig[k]; }
  std::printf("{\"status\": \"ccensus\", \"vertices\": {");
  bool first = true; for (const auto& kv : sig) { std::printf("%s\"%s\": %d", first ? "" : ", ", kv.first.c_str(), kv.second); first = false; }
  std::printf("}, \"first\": {"); first = true; for (const auto& kv : where) { std::printf("%s\"%s\": [%.10g, %.10g, %.10g]", first ? "" : ", ", kv.first.c_str(), kv.second[0], kv.second[1], kv.second[2]); first = false; }
  std::printf("}}\n"); return 0;
}

// ---- surf: surfaces of solid k as the file gives them (kind 0 plane, 1 cylinder, 2 sphere, 3 cone, 4 torus, -1 other)
static int surfDump(const LooseBrep& in, int argc, char** argv) {
  std::printf("{\"status\": \"surf\", \"surfaces\": ["); bool first = true;
  for (int i = 4; i < argc; ++i) { const int s = std::atoi(argv[i]); if (s < 0 || s >= (int)in.surfs.size()) continue; const LooseSurface& ls = in.surfs[(size_t)s];
    std::printf("%s{\"surface\": %d, \"kind\": %d, \"o\": [%.17g, %.17g, %.17g], \"a\": [%.17g, %.17g, %.17g], \"r\": %.17g, \"r2\": %.17g, \"ang\": %.17g}", first ? "" : ", ", s, ls.kind, ls.o[0], ls.o[1], ls.o[2], ls.a[0], ls.a[1], ls.a[2], ls.r, ls.r2, ls.ang); first = false; }
  std::printf("]}%c", 10); return 0;
}

int main(int argc, char** argv) {
  if (argc < 3) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  const std::string mode = argv[1];
  std::ifstream f(argv[2], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf();
  try {
    const std::vector<LooseBrep> bs = readStep(ss.str());
    const size_t k = argc > 3 ? (size_t)std::atoi(argv[3]) : 0; if (k >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    if (mode == "census") return census(bs[k]);
    if (mode == "vcensus") return vertexCensus(bs[k]);
    if (mode == "x3census") return x3Census(bs[k]);
    if (mode == "freecensus") return freeCensus(bs[k]);
    if (mode == "rowcensus") return rowCensus(bs[k]);
    if (mode == "railcensus") return railCensus(bs[k]);
    if (mode == "ffcensus") return ffCensus(bs[k]);
    if (mode == "ccensus") return cornerCensus(bs[k]);
    if (mode == "surf") return surfDump(bs[k], argc, argv);
    if (mode == "near") { if (argc < 7) { std::printf("{\"status\": \"usage\"}\n"); return 2; } return nearVertex(bs[k], D3{{std::atof(argv[4]), std::atof(argv[5]), std::atof(argv[6])}}); }
    if (mode == "refvol") return refVolume(bs[k]);
    if (mode == "refvol2") return rv2::run(bs[k], argc > 4);
    if (mode == "moved") return moved(bs[k], argc > 4 ? std::atof(argv[4]) : 1e-5);
    if (mode == "read" || mode == "cut" || mode == "only") return readCut(bs[k], mode, argc, argv);
    std::printf("{\"status\": \"usage\"}\n"); return 2;
  } catch (const std::exception& e) { std::printf(", \"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 1; }
  return 0;
}
