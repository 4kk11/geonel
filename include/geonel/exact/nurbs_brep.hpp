// nurbs_brep.hpp - towards a B-rep of what is left of a NURBS solid after a cut (M5; docs/M5_NURBS.md).
//
// First part: the faces on a patch. An arrangement on a patch's square (cad.hpp) knows its cells slab by slab; a
// face is a connected group of cells not separated by a curve, and what a B-rep needs is its rim: closed rings of
// pieces of the arrangement, directed with the face on the left (counter-clockwise in the (s, t) square for the outer
// ring, clockwise for holes).
#pragma once
#include <set>
#include "nurbs_chart.hpp"
#include "nurbs_section.hpp"
#include "nurbs_sphere.hpp"
#include "nurbs_cylinder.hpp"
#include "nurbs_point.hpp"
#include <functional>
#include <numeric>

namespace geonel::exact {

struct RingPiece { int piece = -1; bool reversed = false; int from = -1, to = -1; };  // a piece of the arrangement, run from vertex `from` to `to`;
                                                                                    // reversed: against its own direction (left to right, or upward)
struct PatchFace {
  std::vector<std::pair<int, int>> cells;     // (slab, gap)
  std::vector<std::vector<RingPiece>> rings;  // each closed: rings[i][k].to == rings[i][k + 1].from
};
struct PatchFaces {
  std::vector<PatchFace> faces;
  std::vector<std::vector<int>> faceOfCell;   // per slab, per gap
  int graphComponents = 0, usedVertices = 0, usedPieces = 0;  // of the arrangement's pieces: for Euler's formula
};

// All faces of an arrangement. Throws PatchArrangeError("pinched") when a face touches itself in a vertex (its rim
// passes through that vertex twice): the rings are then not determined by the pieces alone.
inline PatchFaces patchFaces(const Cad& cad) {
  PatchFaces R; const int W = (int)cad.walls.size();
  std::vector<int> off(W, 0); for (int s = 0; s + 1 < W; ++s) off[s + 1] = off[s] + (int)cad.slabs[s].order.size() - 1;
  std::vector<int> uf(W ? off[W - 1] : 0); std::iota(uf.begin(), uf.end(), 0);
  std::function<int(int)> find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  for (int w = 1; w + 1 < W; ++w) { if (cad.wallIsCurve[w]) continue; for (auto& [gl, gr] : cad.wallLinks(w)) uf[find(off[w - 1] + gl)] = find(off[w] + gr); }
  std::vector<int> name(uf.size(), -1);
  for (int s = 0; s + 1 < W; ++s) { R.faceOfCell.emplace_back();
    for (int g = 0; g + 1 < (int)cad.slabs[s].order.size(); ++g) { const int r = find(off[s] + g); if (name[r] < 0) { name[r] = (int)R.faces.size(); R.faces.emplace_back(); }
      R.faceOfCell[s].push_back(name[r]); R.faces[name[r]].cells.push_back({s, g}); } }
  // the directed pieces on each face's rim
  std::vector<std::vector<RingPiece>> rim(R.faces.size());
  std::vector<int> vuf(cad.verts.size()); std::iota(vuf.begin(), vuf.end(), 0); std::vector<char> vused(cad.verts.size(), 0);
  std::function<int(int)> vfind = [&](int x) { while (vuf[x] != x) x = vuf[x] = vuf[vuf[x]]; return x; };
  for (int pc = 0; pc < (int)cad.pieces.size(); ++pc) {
    const CadPiece& c = cad.pieces[pc]; int left = -1, right = -1;  // the faces on the left / right of the piece's own direction
    if (c.vS < 0 || c.vE < 0) throw PatchArrangeError("a piece of the arrangement has an open end (internal error)");
    if (c.curve >= 0) {
      const CadSlab& sl = cad.slabs[c.s0]; const int k = (int)(std::find(sl.order.begin(), sl.order.end(), pc) - sl.order.begin());
      if (k >= (int)sl.order.size()) throw PatchArrangeError("an arc is missing in its first slab (internal error)");
      if (k + 1 < (int)sl.order.size()) left = R.faceOfCell[c.s0][k];  // above
      if (k >= 1) right = R.faceOfCell[c.s0][k - 1];                   // below
    } else {
      if (c.gapL >= 0) left = R.faceOfCell[c.wall - 1][c.gapL];
      if (c.gapR >= 0) right = R.faceOfCell[c.wall][c.gapR];
    }
    ++R.usedPieces; vused[c.vS] = vused[c.vE] = 1; vuf[vfind(c.vS)] = vfind(c.vE);
    if (left == right) continue;  // a curve that only touches: inside one face
    if (left >= 0) rim[left].push_back({pc, false, c.vS, c.vE});
    if (right >= 0) rim[right].push_back({pc, true, c.vE, c.vS});
  }
  for (size_t v = 0; v < cad.verts.size(); ++v) if (vused[v]) { ++R.usedVertices; if (vfind((int)v) == (int)v) ++R.graphComponents; }
  // chain them into rings
  for (size_t f = 0; f < R.faces.size(); ++f) {
    std::map<int, int> out;  // vertex -> the piece of the rim that leaves it
    for (size_t i = 0; i < rim[f].size(); ++i) if (!out.emplace(rim[f][i].from, (int)i).second) throw PatchArrangeError("pinched: a face touches itself in a vertex");
    std::vector<char> done(rim[f].size(), 0);
    for (size_t i = 0; i < rim[f].size(); ++i) {
      if (done[i]) continue;
      std::vector<RingPiece> ring; int cur = (int)i;
      while (!done[cur]) { done[cur] = 1; ring.push_back(rim[f][cur]); const auto it = out.find(rim[f][cur].to); if (it == out.end()) throw PatchArrangeError("the rim of a face does not close (internal error)"); cur = it->second; }
      if (cur != (int)i) throw PatchArrangeError("the rim of a face does not close (internal error)");
      R.faces[f].rings.push_back(std::move(ring));
    }
  }
  return R;
}

// ---- second part: one side of a plane cut as a table of faces, edges and vertices
//
// Faces: on every patch, the faces of its arrangement on the kept side (patchFaces); in the plane, the faces of the
// section (its rings grouped as sectionTopology groups them: one outer rim and its holes). Every ring is directed with
// its face on the left seen from outside the part. Edges: a piece of a patch's arrangement inside the patch (the cut
// curve: shared by the patch's face and the section's), or a piece of a patch side (shared by the two patches that
// meet there, or by a patch and a cap). What is left of a cap: the pieces of its edges that the kept faces of the
// patches use, and the chords in which the plane crosses it, chained into rings. Vertices: exact points (MVertex); two
// vertices are one when their coordinates are equal.
struct BrepUse { int edge = -1, from = -1, to = -1; };  // an edge on a ring, run from vertex `from` to `to`
struct BrepFace { int kind = 0, owner = -1; std::vector<std::vector<BrepUse>> rings; };  // kind 0: on patch `owner`; 1: in the cutting plane; 2: a piece of cap `owner`
// A surface that a face lies on, or one of the two that an edge lies on: kind 0 the patch `index`; 1 the cutting body's
// surface (index 0: the plane, the sphere or the cylinder itself; 1, 2: the flat ends of a cylinder cut short, in the
// order lower, upper where both exist); 2 the cap `index`. A face's kind and owner say the same of the face.
struct BrepSurf { int kind = -1, index = -1; };
inline bool operator==(const BrepSurf& a, const BrepSurf& b) { return a.kind == b.kind && a.index == b.index; }
struct CutBrep {
  std::vector<MVertex> vertices; std::vector<BrepFace> faces; int edges = 0;
  // per edge: the two surfaces that it lies on - which names the edge as a piece of their intersection curve. (Twice the
  // same patch: a seam of that patch, or a piece of the cut that both of its neighbours on the patch keep.)
  std::vector<std::array<BrepSurf, 2>> edgeSurfaces;
  bool closed = false;  // every edge is used exactly twice, once in each direction
  long long chi = 0;         // vertices - edges + the sum over the faces of (2 - rings)
  int shells = 0;       // the faces that hang together along edges (a face without edges - a whole sphere - is a shell of its own)
  long long genus = 0;       // of all shells together: shells - chi / 2
  int badEdges = 0;     // edges not used exactly twice in opposite directions
  // The volume enclosed by the table (doubles, for checking): the flux of X - X0 (X0 a point of the cutting plane)
  // through the faces on the patches, cell by cell, and through what is left of the caps - (a point of the cap - X0) . n
  // times the area of the face, the area from a line integral round its ring. The faces in the cutting plane add nothing.
  double volume = 0;
};

// side: -1 the part below the plane (n.X < d), +1 the part above. Throws ncut_detail::Unsupported when a cap lies in
// the cutting plane, and for everything sectionRings and sectionTopology refuse.
inline CutBrep cutBrep(const NurbsSolid& A, const V3& n, const Q& d, int side) {
  using namespace ncut_detail;
  const SectionRings SR = sectionRings(A, n, d); const SectionTopology T = sectionTopology(A, n, d); const PlaneSplit& sp = SR.split;
  CutBrep B; const int nP = (int)A.patches.size();
  for (int cs : sp.capSide) if (cs == 2) throw Unsupported("cutBrep: a cap lies in the cutting plane");
  // vertices: by exact coordinates (doubles first)
  auto vertexId = [&](const MVertex& v) {
    for (size_t i = 0; i < B.vertices.size(); ++i) { const MVertex& o = B.vertices[i];
      if (std::fabs(o.p[0] - v.p[0]) > 1e-7 || std::fabs(o.p[1] - v.p[1]) > 1e-7 || std::fabs(o.p[2] - v.p[2]) > 1e-7) continue;
      if (samePoint(o, v)) return (int)i; }
    B.vertices.push_back(v); return (int)B.vertices.size() - 1;
  };
  // the edges of the patches: partners (as in rimLoops), and which sides are single points
  std::vector<std::vector<H4>> nat(4 * nP); std::vector<int> mate(4 * nP, -1); std::vector<char> pole(4 * nP, 0);
  for (int e = 0; e < 4 * nP; ++e) { nat[e] = nativeSide(A.patches[e / 4], e % 4); pole[e] = nsolid_detail::isPoint(nat[e]); }
  for (int i = 0; i < 4 * nP; ++i) if (!pole[i]) for (int j = i + 1; j < 4 * nP; ++j) if (!pole[j] && mate[i] < 0 && mate[j] < 0)
    if (nsolid_detail::sameCurve(nat[i], nat[j]) || nsolid_detail::sameCurve(nat[i], nsolid_detail::reversed(nat[j]))) { mate[i] = j; mate[j] = i; }
  // the caps: which free edge belongs to which cap; and what each cap's face will use - the pieces of its edges that
  // the kept faces of the patches use, and the chords the section uses, each in the opposite direction
  std::vector<int> capOf(4 * nP, -1); for (size_t c = 0; c < A.caps.size(); ++c) for (auto [cp, ck] : A.caps[c].edges) capOf[4 * cp + ck] = (int)c;
  struct Pending { std::array<int, 4> key; int from, to; }; std::vector<std::vector<Pending>> capRim(A.caps.size());
  // where the pieces of cap edges run, for the areas of the caps' faces: (patch, piece, the vertex at the piece's own start)
  struct Where { int patch, piece, start; }; std::map<std::array<int, 4>, Where> whereOf;
  const Q nn = dot(n, n); const nsolid_detail::D3 X0 = toD(n * (d / nn)); double flux = 0;
  std::map<std::array<int, 4>, int> edgeId; std::vector<std::vector<std::pair<int, int>>> uses;  // per edge: (from, to) of each use
  auto useEdge = [&](const std::array<int, 4>& key, int from, int to) {
    auto it = edgeId.find(key); if (it == edgeId.end()) { it = edgeId.emplace(key, (int)uses.size()).first; uses.emplace_back(); }
    uses[it->second].push_back({from, to}); return BrepUse{it->second, from, to};
  };
  // the key of a piece of patch p's arrangement: inside the patch, or on one of its sides (-2: on a side that is a single point)
  auto keyOf = [&](int p, const Cad& cad, int pc, int va, int vb) -> std::array<int, 4> {
    const CadPiece& c = cad.pieces[pc]; int sideNo = -1;
    if (c.curve == cad.bottom) sideNo = 0; else if (c.curve == cad.top) sideNo = 2;
    else if (c.curve < 0 && c.wall == 0) sideNo = 3; else if (c.curve < 0 && c.wall == (int)cad.walls.size() - 1) sideNo = 1;
    if (sideNo < 0) return {0, p, pc, 0};
    int e = 4 * p + sideNo; if (pole[e]) return {-2, 0, 0, 0};
    if (mate[e] < 0) { if (capOf[e] < 0) throw PatchArrangeError("a free edge without a cap (internal error)"); return {2, e, std::min(va, vb), std::max(va, vb)}; }
    e = std::min(e, mate[e]); return {1, e, std::min(va, vb), std::max(va, vb)};
  };
  std::vector<PatchChart> charts; for (const BezierPatch& p : A.patches) charts.push_back(chartOf(p));
  std::map<int, int> patchUser; std::set<int> inSection;  // per edge: a patch whose kept face uses it; the edges that the section's faces use
  // ---- the faces on the patches
  for (int p = 0; p < nP; ++p) {
    const PatchSplit& ps = sp.patches[p]; const Cad& cad = ps.cad; const PatchFaces PF = patchFaces(cad);
    const bool fl = (size_t)p < A.flip.size() && A.flip[p];
    std::vector<int> vid(cad.verts.size(), -1);
    auto vOf = [&](int v) { if (vid[v] < 0) vid[v] = vertexId(vertexOnPatch(charts[p], cad.verts[v])); return vid[v]; };
    for (const PatchFace& f : PF.faces) {
      if (ps.side[f.cells[0].first][f.cells[0].second] != side) continue;
      BrepFace bf; bf.kind = 0; bf.owner = p;
      for (const auto& ring : f.rings) {
        std::vector<BrepUse> r;
        for (const RingPiece& e : ring) {
          int a = vOf(e.from), b = vOf(e.to); const std::array<int, 4> key = keyOf(p, cad, e.piece, a, b);
          if (key[0] == -2) { if (a != b) throw PatchArrangeError("a side that is a single point has two vertices (internal error)"); continue; }
          if (fl) std::swap(a, b);  // a flipped patch is seen from its other side
          r.push_back(useEdge(key, a, b)); patchUser[r.back().edge] = p;
          if (key[0] == 2) { capRim[capOf[key[1]]].push_back({key, b, a}); whereOf[key] = {p, e.piece, vOf(cad.pieces[e.piece].vS)}; }
        }
        if (fl) std::reverse(r.begin(), r.end());
        if (!r.empty()) bf.rings.push_back(std::move(r));
      }
      B.faces.push_back(std::move(bf));
    }
    // the flux through the kept cells
    const PatchD pd(A.patches[p]);
    for (size_t sl0 = 0; sl0 + 1 < cad.walls.size(); ++sl0) {
      const CadSlab& sl = cad.slabs[sl0]; bool any = false; for (int sg : ps.side[sl0]) any = any || sg == side;
      if (!any) continue;
      const double xa = cad.walls[sl0].toDouble(), xb = cad.walls[sl0 + 1].toDouble();
      double left = 0; const Q wallA = npoint_detail::wallRational(cad.walls[sl0]), wallB = npoint_detail::wallRational(cad.walls[sl0 + 1]);
      flux += npoint_detail::wallIntegrate(1, [&](double gu, double gc, std::vector<double>& out) {
        const Q xq = npoint_detail::slabNode(wallA, wallB, gu, gc); const double x = xq.toDouble();  // (its distance from the nearer wall to many digits: see wallIntegrate)
        if (cad.walls[sl0].cmp(xq) >= 0 || cad.walls[sl0 + 1].cmp(xq) <= 0) return;
        const std::vector<double> ys = arcHeights(cad, sl, xq);
        for (size_t g = 0; g + 1 < ys.size(); ++g) {
          if (ps.side[sl0][g] != side) continue;
          double f = 0;
          for (int cj = 0; cj < 3; ++cj) for (auto [gt, wt] : nsolid_detail::gauss()) { nsolid_detail::D3 X, Xs, Xt; pd.at(x, ys[g] + (ys[g + 1] - ys[g]) * (cj + gt) / 3, X, Xs, Xt); f += nsolid_detail::dotD(X - X0, nsolid_detail::crossD(Xs, Xt)) * wt / 3; }
          out[0] += (fl ? -1 : 1) * f * (ys[g + 1] - ys[g]) * (xb - xa);
        }
      }, &left)[0];
      if (left > 1e-6) throw Unsupported("cutBrep: the volume did not converge on a patch (a cut that turns too sharply)");
    }
  }
  // ---- the faces of the section: closing the part below, they look along +n (rings as sectionRings directs them); above, the other way
  std::vector<int> pid(SR.points.size(), -1);
  auto pOf = [&](int i) { if (pid[i] < 0) pid[i] = vertexId(SR.points[i]); return pid[i]; };
  std::vector<BrepFace> sf(T.faces); for (BrepFace& f : sf) { f.kind = 1; f.owner = 0; }
  for (size_t i = 0; i < SR.rings.size(); ++i) {
    std::vector<BrepUse> r;
    for (const SectionEdge& e : SR.rings[i]) {
      int a = pOf(e.from), b = pOf(e.to);
      const std::array<int, 4> key = e.kind == 3 ? std::array<int, 4>{3, e.owner, std::min(a, b), std::max(a, b)} : keyOf(e.owner, sp.patches[e.owner].cad, e.piece, a, b);
      if (key[0] == -2) continue;
      if (side > 0) std::swap(a, b);
      r.push_back(useEdge(key, a, b)); inSection.insert(r.back().edge);
      if (e.kind == 3) capRim[e.owner].push_back({key, b, a});
    }
    if (side > 0) std::reverse(r.begin(), r.end());
    sf[T.faceOfLoop[SR.loopOf[i]]].rings.push_back(std::move(r));
  }
  for (BrepFace& f : sf) B.faces.push_back(std::move(f));
  // ---- what is left of the caps: each closed ring of a cap's rim is one face (a cap has no holes, and a plane cuts none into it)
  for (size_t c = 0; c < A.caps.size(); ++c) {
    const std::vector<Pending>& rim = capRim[c]; std::map<int, int> out;
    for (size_t i = 0; i < rim.size(); ++i) if (!out.emplace(rim[i].from, (int)i).second) throw Unsupported("cutBrep: what is left of a cap touches itself in a vertex");
    std::vector<char> done(rim.size(), 0);
    for (size_t i = 0; i < rim.size(); ++i) {
      if (done[i]) continue;
      BrepFace f; f.kind = 2; f.owner = (int)c; std::vector<BrepUse> ring; int cur = (int)i;
      while (!done[cur]) { done[cur] = 1; ring.push_back(useEdge(rim[cur].key, rim[cur].from, rim[cur].to)); const auto it = out.find(rim[cur].to); if (it == out.end()) throw PatchArrangeError("the rim of a cap does not close (internal error)"); cur = it->second; }
      if (cur != (int)i) throw PatchArrangeError("the rim of a cap does not close (internal error)");
      // its area: half the integral of (X - P) x dX . n round the ring (P the ring's first vertex)
      const nsolid_detail::D3 nc = toD(A.caps[c].n); const double ncl = std::sqrt(nsolid_detail::dotD(nc, nc));
      auto pt = [&](int v) { return nsolid_detail::D3{B.vertices[v].p[0], B.vertices[v].p[1], B.vertices[v].p[2]}; };
      const nsolid_detail::D3 P = pt(ring[0].from); nsolid_detail::D3 av{0, 0, 0};
      for (size_t k = 0; k < ring.size(); ++k) {
        const std::array<int, 4>& key = rim[cur = (int)std::distance(rim.begin(), std::find_if(rim.begin(), rim.end(), [&](const Pending& q2) { return q2.from == ring[k].from; }))].key;
        if (key[0] == 3) { av = av + nsolid_detail::crossD(pt(ring[k].from) - P, pt(ring[k].to) - pt(ring[k].from)); continue; }  // a chord: straight
        const Where& w = whereOf.at(key); const Cad& cad = sp.patches[w.patch].cad; const CadPiece& pc = cad.pieces[w.piece]; const PatchD pd(A.patches[w.patch]);
        const bool alongS = pc.curve >= 0;  // a piece of the bottom or top side runs in s, a piece of a side wall in t
        const double fixed = alongS ? (pc.curve == cad.bottom ? 0.0 : 1.0) : (pc.wall == 0 ? 0.0 : 1.0);
        double u0 = alongS ? cad.verts[pc.vS].x.toDouble() : cad.verts[pc.vS].y.toDouble(), u1 = alongS ? cad.verts[pc.vE].x.toDouble() : cad.verts[pc.vE].y.toDouble();
        if (ring[k].from != w.start) std::swap(u0, u1);
        for (int ci = 0; ci < 4; ++ci) for (auto [gq, wq] : nsolid_detail::gauss()) { const double u = u0 + (u1 - u0) * (ci + gq) / 4; nsolid_detail::D3 X, Xs, Xt; pd.at(alongS ? u : fixed, alongS ? fixed : u, X, Xs, Xt);
          av = av + nsolid_detail::crossD(X - P, (alongS ? Xs : Xt) * (wq * (u1 - u0) / 4)); }
      }
      const double area = 0.5 * nsolid_detail::dotD(av, nc) / ncl;
      const nsolid_detail::D3 xc = nc * (A.caps[c].d.toDouble() / (ncl * ncl));
      flux += nsolid_detail::dotD(xc - X0, nc) / ncl * area;
      f.rings.push_back(std::move(ring)); B.faces.push_back(std::move(f));
    }
  }
  B.volume = flux / 3;
  // ---- the two surfaces of every edge: an edge that the section uses lies in the plane and on the patch (or cap) whose kept face uses it
  B.edgeSurfaces.assign(uses.size(), {});
  for (const auto& [key, id] : edgeId) {
    std::array<BrepSurf, 2>& es = B.edgeSurfaces[id];
    if (key[0] == 3) es = {BrepSurf{2, key[1]}, BrepSurf{1, 0}};
    else if (inSection.count(id)) { const auto it = patchUser.find(id); if (it == patchUser.end()) throw PatchArrangeError("an edge of the section that no kept face of a patch uses (internal error)"); es = {BrepSurf{0, it->second}, BrepSurf{1, 0}}; }
    else if (key[0] == 0) es = {BrepSurf{0, key[1]}, BrepSurf{0, key[1]}};
    else if (key[0] == 1) es = {BrepSurf{0, key[1] / 4}, BrepSurf{0, mate[key[1]] / 4}};
    else if (key[0] == 2) es = {BrepSurf{0, key[1] / 4}, BrepSurf{2, capOf[key[1]]}};
    else throw PatchArrangeError("an edge of an unknown kind (internal error)");
  }
  // ---- the checks
  B.edges = (int)uses.size();
  for (const auto& u : uses) if (u.size() != 2 || u[0].first != u[1].second || u[0].second != u[1].first) ++B.badEdges;
  B.closed = B.badEdges == 0;
  B.chi = (long long)B.vertices.size() - B.edges; for (const BrepFace& f : B.faces) B.chi += 2 - (long long)f.rings.size();
  { std::vector<int> uf(B.faces.size()), first(B.edges, -1); std::iota(uf.begin(), uf.end(), 0);
    std::function<int(int)> find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
    for (size_t f = 0; f < B.faces.size(); ++f) for (const auto& ring : B.faces[f].rings) for (const BrepUse& u : ring) { if (first[u.edge] < 0) first[u.edge] = (int)f; else uf[find((int)f)] = find(first[u.edge]); }
    for (size_t f = 0; f < B.faces.size(); ++f) if (find((int)f) == (int)f) ++B.shells;
    B.genus = B.shells - B.chi / 2; }
  return B;
}

// ---- third part: the solid inside (side -1) or outside (+1) a ball as such a table
//
// Faces: on every patch, the faces of its arrangement with the sphere's cut on the kept side; the caps on the kept
// side, whole (a sphere that crosses a cap is refused for now); and the faces of the sphere's part inside the solid
// (sphereFaces: which loops of the rim bound which face). The rings of the sphere's faces are made of the rim's pieces
// as the patches' faces use them, each the other way round, chained at their vertices: one ring per loop of the rim.
// For the part inside the ball the sphere's faces look outward; for the part outside they are the same faces, seen
// from inside the ball - which the reversal gives without more ado.
struct SurfaceBrep : CutBrep { int surfaceFaces = 0, rimLoops = 0, closedEdges = 0; };  // surfaceFaces: the faces on the cutting surface; closedEdges: edges without a vertex (a whole ellipse inside a cap)
namespace nbrep_detail {
// cads / cellSide: the arrangement of the cutting surface's cut on every patch and the side of each cell (-1 inside the
// cutting body); SF: the faces of the surface's part inside the solid (nurbs_faces.hpp); side: which cells to keep.
// rl: the rim (with its pieces across caps, if any); linkCap: per such piece its cap; freeLoops: (cap, loop) for every
// closed curve of rim inside a cap.
// A piece of rim across a cap is an edge between the two vertices on the cap's edges; the cap's face uses it in the
// direction that continues the kept pieces of the cap's edges (read off the table, nothing computed), the cutting
// surface's face the other way. A closed curve inside a cap is an edge without a vertex: the plug's end is a face with
// that one ring, the cap of the part outside gets it as a second ring; chi counts such an edge as a ring only.
// (Its two uses have from = to = -1: there is no vertex by which the table could tell their directions apart.)
inline SurfaceBrep surfaceBrep(const NurbsSolid& A, const std::vector<Cad>& cads, const std::vector<std::vector<std::vector<int>>>& cellSide, const SurfaceFaces& SF, int side,
                               const RimLoops& rl, const std::vector<int>& linkCap = {}, const std::vector<std::pair<int, int>>& freeLoops = {}, const std::vector<int>& discLoops = {}) {
  using namespace ncut_detail;
  if (linkCap.size() != rl.linkNodes.size() || rl.loops != rl.namedLoops + (int)freeLoops.size() + (int)discLoops.size()) throw PatchArrangeError("the rim and its pieces across caps do not fit (internal error)");
  std::vector<int> brepOfNode(rl.loopOfNode.size(), -1);
  SurfaceBrep B; const int nP = (int)A.patches.size(); B.rimLoops = rl.loops; B.surfaceFaces = SF.faces;
  auto vertexId = [&](const MVertex& v) {
    for (size_t i = 0; i < B.vertices.size(); ++i) { const MVertex& o = B.vertices[i];
      if (std::fabs(o.p[0] - v.p[0]) > 1e-7 || std::fabs(o.p[1] - v.p[1]) > 1e-7 || std::fabs(o.p[2] - v.p[2]) > 1e-7) continue;
      if (samePoint(o, v)) return (int)i; }
    B.vertices.push_back(v); return (int)B.vertices.size() - 1;
  };
  std::vector<std::vector<H4>> nat(4 * nP); std::vector<int> mate(4 * nP, -1); std::vector<char> pole(4 * nP, 0);
  for (int e = 0; e < 4 * nP; ++e) { nat[e] = nativeSide(A.patches[e / 4], e % 4); pole[e] = nsolid_detail::isPoint(nat[e]); }
  for (int i = 0; i < 4 * nP; ++i) if (!pole[i]) for (int j = i + 1; j < 4 * nP; ++j) if (!pole[j] && mate[i] < 0 && mate[j] < 0)
    if (nsolid_detail::sameCurve(nat[i], nat[j]) || nsolid_detail::sameCurve(nat[i], nsolid_detail::reversed(nat[j]))) { mate[i] = j; mate[j] = i; }
  std::vector<int> capOf(4 * nP, -1); for (size_t c = 0; c < A.caps.size(); ++c) for (auto [cp, ck] : A.caps[c].edges) capOf[4 * cp + ck] = (int)c;
  struct Pending { std::array<int, 4> key; int from, to; };
  std::vector<std::vector<Pending>> capRim(A.caps.size()), loopRim(rl.loops);
  std::map<std::array<int, 4>, int> edgeId; std::vector<std::vector<std::pair<int, int>>> uses;
  auto useEdge = [&](const std::array<int, 4>& key, int from, int to) {
    auto it = edgeId.find(key); if (it == edgeId.end()) { it = edgeId.emplace(key, (int)uses.size()).first; uses.emplace_back(); }
    uses[it->second].push_back({from, to}); return BrepUse{it->second, from, to};
  };
  auto keyOf = [&](int p, const Cad& cad, int pc, int va, int vb) -> std::array<int, 4> {
    const CadPiece& c = cad.pieces[pc]; int sideNo = -1;
    if (c.curve == cad.bottom) sideNo = 0; else if (c.curve == cad.top) sideNo = 2;
    else if (c.curve < 0 && c.wall == 0) sideNo = 3; else if (c.curve < 0 && c.wall == (int)cad.walls.size() - 1) sideNo = 1;
    if (sideNo < 0) return {0, p, pc, 0};
    int e = 4 * p + sideNo; if (pole[e]) return {-2, 0, 0, 0};
    if (mate[e] < 0) { if (capOf[e] < 0) throw PatchArrangeError("a free edge without a cap (internal error)"); return {2, e, std::min(va, vb), std::max(va, vb)}; }
    e = std::min(e, mate[e]); return {1, e, std::min(va, vb), std::max(va, vb)};
  };
  // ---- the faces on the patches
  for (int p = 0; p < nP; ++p) {
    const Cad& cad = cads[p]; const PatchFaces PF = patchFaces(cad); const PatchChart ch = chartOf(A.patches[p]);
    const bool fl = (size_t)p < A.flip.size() && A.flip[p];
    std::vector<int> vid(cad.verts.size(), -1);
    auto vOf = [&](int v) { if (vid[v] < 0) { vid[v] = vertexId(vertexOnPatch(ch, cad.verts[v])); const int nd = rl.nodeOfVertex[p][v]; if (nd >= 0) brepOfNode[nd] = vid[v]; } return vid[v]; };
    for (const PatchFace& f : PF.faces) {
      if (cellSide[p][f.cells[0].first][f.cells[0].second] != side) continue;
      BrepFace bf; bf.kind = 0; bf.owner = p;
      for (const auto& ring : f.rings) {
        std::vector<BrepUse> r;
        for (const RingPiece& e : ring) {
          int a = vOf(e.from), b = vOf(e.to); const std::array<int, 4> key = keyOf(p, cad, e.piece, a, b);
          if (key[0] == -2) { if (a != b) throw PatchArrangeError("a side that is a single point has two vertices (internal error)"); continue; }
          if (fl) std::swap(a, b);
          r.push_back(useEdge(key, a, b));
          if (key[0] == 2) capRim[capOf[key[1]]].push_back({key, b, a});
          if (key[0] == 0 && std::find(rl.rimPieces[p].begin(), rl.rimPieces[p].end(), e.piece) != rl.rimPieces[p].end()) {
            // a piece of the cut inside the patch that is rim: the cutting surface's face on its other side uses it the other way
            // (a piece of the cut that is not rim lies between two kept faces - above the end of a blind hole - and they use it both ways)
            const int node = rl.nodeOfVertex[p][e.from]; if (node < 0) throw PatchArrangeError("a piece of the rim without a node (internal error)");
            loopRim[rl.loopOfNode[node]].push_back({key, b, a});
          }
        }
        if (fl) std::reverse(r.begin(), r.end());
        if (!r.empty()) bf.rings.push_back(std::move(r));
      }
      B.faces.push_back(std::move(bf));
    }
  }
  auto chain = [&](const std::vector<Pending>& rim, const char* what) {
    std::vector<std::vector<BrepUse>> rings; std::map<int, int> out;
    for (size_t i = 0; i < rim.size(); ++i) if (!out.emplace(rim[i].from, (int)i).second) throw Unsupported(std::string("the cut's table: ") + what + " touches itself in a vertex");
    std::vector<char> done(rim.size(), 0);
    for (size_t i = 0; i < rim.size(); ++i) {
      if (done[i]) continue;
      std::vector<BrepUse> ring; int cur = (int)i;
      while (!done[cur]) { done[cur] = 1; ring.push_back(useEdge(rim[cur].key, rim[cur].from, rim[cur].to)); const auto it = out.find(rim[cur].to); if (it == out.end()) throw PatchArrangeError("a rim does not close (internal error)"); cur = it->second; }
      if (cur != (int)i) throw PatchArrangeError("a rim does not close (internal error)");
      rings.push_back(std::move(ring));
    }
    return rings;
  };
  // ---- the pieces of rim across caps
  for (size_t k = 0; k < linkCap.size(); ++k) {
    const int c = linkCap[k], a = brepOfNode[rl.linkNodes[k][0]], b = brepOfNode[rl.linkNodes[k][1]];
    if (a < 0 || b < 0 || a == b) throw Unsupported("the cut's table: an arc across a cap does not join two vertices of the kept faces");
    bool endsA = false, startsA = false, endsB = false, startsB = false;
    for (const Pending& q : capRim[c]) { if (q.key[0] != 2) continue; endsA = endsA || q.to == a; startsA = startsA || q.from == a; endsB = endsB || q.to == b; startsB = startsB || q.from == b; }
    int from, to;
    if (endsA && !startsA && startsB && !endsB) { from = a; to = b; } else if (endsB && !startsB && startsA && !endsA) { from = b; to = a; }
    else throw Unsupported("the cut's table: an arc across a cap does not continue the kept pieces of the cap's edges");
    const std::array<int, 4> key{3, (int)k, 0, 0};
    capRim[c].push_back({key, from, to}); loopRim[rl.loopOfLink[k]].push_back({key, to, from});
  }
  // ---- the caps on the kept side
  std::vector<std::vector<BrepUse>> ringOfLoop(rl.loops);
  std::vector<std::vector<int>> capFaces(A.caps.size());
  for (size_t c = 0; c < A.caps.size(); ++c) for (auto& ring : chain(capRim[c], "a cap")) { BrepFace f; f.kind = 2; f.owner = (int)c; f.rings.push_back(std::move(ring)); capFaces[c].push_back((int)B.faces.size()); B.faces.push_back(std::move(f)); }
  for (size_t k = 0; k < freeLoops.size(); ++k) {  // a closed curve inside a cap: an edge without a vertex
    const int c = freeLoops[k].first, l = freeLoops[k].second;
    if (l < rl.namedLoops || l >= rl.loops || !ringOfLoop[l].empty()) throw PatchArrangeError("a closed curve inside a cap has no loop of its own (internal error)");
    const std::array<int, 4> key{4, l, 0, 0}; ++B.closedEdges;
    if (side < 0) { if (!capFaces[c].empty()) throw PatchArrangeError("a cap around a closed curve is kept on the inner side (internal error)"); BrepFace f; f.kind = 2; f.owner = c; f.rings.push_back({useEdge(key, -1, -1)}); B.faces.push_back(std::move(f)); }
    else { if (capFaces[c].size() != 1) throw Unsupported("the cut's table: a cap with a closed curve inside is not one face"); B.faces[capFaces[c][0]].rings.push_back({useEdge(key, -1, -1)}); }
    ringOfLoop[l] = {useEdge(key, -1, -1)};
  }
  // ---- the sphere's faces: one ring per loop of the rim, grouped as sphereFaces groups the loops
  for (const int& l : discLoops) {  // a closed curve inside the solid in which the cutting surface ends at a flat end: that end is a face of its own
    if (l < rl.namedLoops || l >= rl.loops || !ringOfLoop[l].empty()) throw PatchArrangeError("the edge of a flat end has no loop of its own (internal error)");
    const std::array<int, 4> key{5, l, 0, 0}; ++B.closedEdges;
    BrepFace f; f.kind = 1; f.owner = 1 + (int)(&l - &discLoops[0]); f.rings.push_back({useEdge(key, -1, -1)}); B.faces.push_back(std::move(f)); ++B.surfaceFaces;
    ringOfLoop[l] = {useEdge(key, -1, -1)};
  }
  for (int l = 0; l < rl.namedLoops; ++l) { auto rings = chain(loopRim[l], "the rim"); if (rings.size() != 1) throw PatchArrangeError("a loop of the rim is not one ring (internal error)"); ringOfLoop[l] = std::move(rings[0]); }
  for (const std::vector<int>& fl : SF.faceLoops) { BrepFace f; f.kind = 1; f.owner = 0; for (int l : fl) { if (l < 0 || l >= rl.loops) throw PatchArrangeError("a face names a loop the table does not have (internal error)"); f.rings.push_back(ringOfLoop[l]); } B.faces.push_back(std::move(f)); }
  // ---- the two surfaces of every edge
  { std::map<int, int> capOfFree; for (const auto& fl : freeLoops) capOfFree[fl.second] = fl.first;
    B.edgeSurfaces.assign(uses.size(), {});
    for (const auto& [key, id] : edgeId) {
      std::array<BrepSurf, 2>& es = B.edgeSurfaces[id];
      if (key[0] == 0) es = {BrepSurf{0, key[1]}, std::find(rl.rimPieces[key[1]].begin(), rl.rimPieces[key[1]].end(), key[2]) != rl.rimPieces[key[1]].end() ? BrepSurf{1, 0} : BrepSurf{0, key[1]}};
      else if (key[0] == 1) es = {BrepSurf{0, key[1] / 4}, BrepSurf{0, mate[key[1]] / 4}};
      else if (key[0] == 2) es = {BrepSurf{0, key[1] / 4}, BrepSurf{2, capOf[key[1]]}};
      else if (key[0] == 3) es = {BrepSurf{2, linkCap[key[1]]}, BrepSurf{1, 0}};
      else if (key[0] == 4) es = {BrepSurf{2, capOfFree.at(key[1])}, BrepSurf{1, 0}};
      else if (key[0] == 5) es = {BrepSurf{1, 0}, BrepSurf{1, 1 + (int)(std::find(discLoops.begin(), discLoops.end(), key[1]) - discLoops.begin())}};
      else throw PatchArrangeError("an edge of an unknown kind (internal error)");
    } }
  B.edges = (int)uses.size();
  for (const auto& u : uses) if (u.size() != 2 || u[0].first != u[1].second || u[0].second != u[1].first) ++B.badEdges;
  B.closed = B.badEdges == 0;
  B.chi = (long long)B.vertices.size() - B.edges + B.closedEdges; for (const BrepFace& f : B.faces) B.chi += 2 - (long long)f.rings.size();
  { std::vector<int> uf(B.faces.size()), first(B.edges, -1); std::iota(uf.begin(), uf.end(), 0);
    std::function<int(int)> find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
    for (size_t f = 0; f < B.faces.size(); ++f) for (const auto& ring : B.faces[f].rings) for (const BrepUse& u : ring) { if (first[u.edge] < 0) first[u.edge] = (int)f; else uf[find((int)f)] = find(first[u.edge]); }
    for (size_t f = 0; f < B.faces.size(); ++f) if (find((int)f) == (int)f) ++B.shells;
    B.genus = B.shells - B.chi / 2; }
  return B;
}
}  // namespace nbrep_detail

using BallBrep = SurfaceBrep;
inline BallBrep ballBrep(const NurbsSolid& A, const Sphere& S, int side) {
  const SphereSplit sp = splitBySphere(A, S); const SphereFaces SF = sphereFaces(A, S);
  std::vector<std::pair<int, int>> freeLoops; for (const CapRim& cr : sp.capRims) if (cr.freeLoop >= 0) freeLoops.push_back({cr.cap, cr.freeLoop});
  std::sort(freeLoops.begin(), freeLoops.end(), [](const auto& x, const auto& y) { return x.second < y.second; });
  return nbrep_detail::surfaceBrep(A, sp.cads, sp.side, SF, side, sp.rim, sp.linkCap, freeLoops);
}
// The same for an (infinite) cylinder: side -1 the plug inside it, +1 the solid with the hole - also where the
// cylinder crosses caps (a hole through a plate).
using CylinderBrep = SurfaceBrep;
inline CylinderBrep cylinderBrep(const NurbsSolid& A, const Cylinder& S, int side) {
  const CylinderSplit sp = splitByCylinder(A, S);
  const CylinderFaces SF = cylinderFaces(A, S);
  std::vector<std::pair<int, int>> freeLoops; for (const CylinderCapRim& cr : sp.capRims) if (cr.freeLoop >= 0) freeLoops.push_back({cr.cap, cr.freeLoop});
  std::sort(freeLoops.begin(), freeLoops.end(), [](const auto& x, const auto& y) { return x.second < y.second; });
  return nbrep_detail::surfaceBrep(A, sp.cads, sp.side, SF, side, sp.rim, sp.linkCap, freeLoops);
}

// A blind hole: the cylinder counts only below the height h (the point S.c + h S.a; as splitByCylinderBelow). side -1:
// the plug, +1: the solid with the hole. For now only where the bottom of the hole - the disc in the plane of the end
// and its edge - stays clear of the solid's boundary (checked exactly): then the disc is wholly inside the solid (a
// face of its own, bounded by one edge without a vertex) or wholly outside; every loop of the infinite cylinder's rim
// lies wholly below or above the end; and the one face of the infinite cylinder that has loops on both sides is the
// face that the end's circle cuts in two.
// Refused (ncut_detail::Unsupported): the plane of the end passes through a patch inside the cylinder or meets the
// cylinder's cut on a patch; the end's plane comes near the ellipse of a cap that the cylinder crosses; the centre of
// the disc on the boundary of the solid; and what cylinderFaces refuses.
namespace nbrep_detail {
// on no patch does the plane a.X = dB separate two cells inside the cylinder or meet the cylinder's cut
inline bool endClearOfPatches(const NurbsSolid& A, const Cylinder& S, const Q& dB) {
  using namespace ncut_detail;
  const SurfaceEq eq = equationOf(S), eqB = equationOf(S.a, dB); const Q aa = dot(S.a, S.a);
  auto G = [&](const H4& h) { const V3 v(h[0] - S.c[0] * h[3], h[1] - S.c[1] * h[3], h[2] - S.c[2] * h[3]); const Q va = dot(v, S.a); return dot(v, v) * aa - va * va - S.r2 * aa * h[3] * h[3]; };
  for (const BezierPatch& p : A.patches) {
    const PatchChart ch = chartOf(p); const PatchCut cut = cutOnPatch(ch, eq), cb = cutOnPatch(ch, eqB);
    if (cb.onSurface) return false;
    const Cad cad = arrangeOnPatch(std::vector<PatchCut>{cut, cb});
    for (const CadVertex& v : cad.verts) if (signAt(cut.raw, v.x, v.y) == 0 && signAt(cb.raw, v.x, v.y) == 0) return false;
    const int W = (int)cad.walls.size(); std::vector<std::vector<int>> st(std::max(0, W - 1));  // per cell: 0 outside the cylinder, -1 / +1 inside, below / above the plane
    for (int s = 0; s + 1 < W; ++s) { const CadSlab& sl = cad.slabs[s];
      for (size_t g = 0; g + 1 < sl.order.size(); ++g) {
        const H4 h = p.evalH(sl.xs, sl.gapY(g)); const int sg = G(h).sign(), sb = (S.a[0] * h[0] + S.a[1] * h[1] + S.a[2] * h[2] - dB * h[3]).sign();
        if (sg == 0 || sb == 0) throw PatchArrangeError("a cell's sample point lies on a cut (internal error)");
        st[s].push_back(sg > 0 ? 0 : sb);
      }
      for (size_t g = 0; g + 1 < st[s].size(); ++g) if (st[s][g] * st[s][g + 1] < 0) return false; }
    for (const CadPiece& c : cad.pieces) if (c.curve < 0 && c.gapL >= 0 && c.gapR >= 0 && st[c.wall - 1][c.gapL] * st[c.wall][c.gapR] < 0) return false;
  }
  return true;
}
}  // namespace nbrep_detail
// ---- a cylinder whose flat ends meet the solid's boundary (a blind hole that breaks through a wall)
//
// The boundary of the cutting body - the cylinder's side and its end discs - is a sphere (two ends) or a sphere less a
// point at infinity (one end). The rim on it is made of pieces of the cylinder's cut (between the ends) and of the
// end planes' cuts (inside the cylinder); where a loop of the rim changes from one to the other it passes through a
// point of an end's circle. The arcs of a circle between such points lie alternately inside and outside the solid;
// the arcs inside are edges between the side and that end. So each of the parts (the side, each disc) has loops of its
// own: chains of its pieces of rim joined by arcs, or a whole circle. They are simple and disjoint on the sphere, and
// the faces of a part are counted as in nurbs_faces.hpp, one tree of regions per part, all fed by the same walks:
// from the centre of the lower disc (or from infinity) out along a radius, up a ruling of the cylinder, and in along a
// radius of the upper disc - the curve in which a half plane through the axis meets the sphere.
// Exact: the crossings are vertices of the arrangement of all the cuts and the half plane's on a patch; their order
// along the walk (heights on the side, distances from the axis on a disc, against rationals), the order of the points
// round a circle (against rational directions, of which one lies between every two neighbours) and where a walk meets
// a circle among them are signs of rational polynomials at one vertex each. Whether a walk meets a circle inside the
// solid is the parity of the crossings before it; that also tells which arcs are inside.
namespace nbrep_detail {
struct LoopTree {
  int L = 0, root = -1, nDecided = 0; std::vector<char> decided, farInside; std::vector<int> nearOf;
  struct Found { int loop; bool far; int nearRegion; };
  void init(int loops, int rootInside) { L = loops; root = rootInside; nDecided = 0; decided.assign(L, 0); farInside.assign(L, 0); nearOf.assign(L, -1); }
  // one walk from the root: the loops it crosses, in order
  void walk(const std::vector<int>& loops, std::vector<Found>& found) const {
    int status = root, cur = 0; std::map<int, int> nearHere;
    for (int l : loops) {
      if (cur == 1 + l) { cur = nearHere.at(l); status = -status; continue; }  // back across a loop met before
      found.push_back({l, status < 0, cur}); nearHere[l] = cur; cur = 1 + l; status = -status;
    }
  }
  void apply(const std::vector<Found>& found) {
    for (const Found& f : found) {
      if (f.loop < 0 || f.loop >= L) throw PatchArrangeError("a walk names a loop that is not there (internal error)");
      if (!decided[f.loop]) { decided[f.loop] = 1; farInside[f.loop] = f.far; nearOf[f.loop] = f.nearRegion; ++nDecided; }
      else if (farInside[f.loop] != (char)f.far || nearOf[f.loop] != f.nearRegion) throw PatchArrangeError("two walks disagree about a loop of the rim (internal error)");
    }
  }
  std::vector<std::vector<int>> faces() const {
    std::vector<std::vector<int>> out;
    for (int reg = 0; reg <= L; ++reg) {
      const bool in = reg == 0 ? root > 0 : farInside[reg - 1] != 0; if (!in) continue;
      std::vector<int> ls; if (reg > 0) ls.push_back(reg - 1);
      for (int j = 0; j < L; ++j) if (nearOf[j] == reg) { if (farInside[j]) throw PatchArrangeError("a loop of the rim has the solid on both sides (internal error)"); ls.push_back(j); }
      out.push_back(std::move(ls));
    }
    return out;
  }
};
// ends: (d, keep) - the plane a.X = d, and the sign of a.X - d on the side that counts (+1: the lower end, -1: the upper)
// sp: the solid split by the infinite cylinder (for the rim across the caps that the cylinder crosses). On such a cap the
// rim runs along arcs of the ellipse (or the whole ellipse); the whole ellipse must lie on one side of every end, so
// that no end's circle meets the cap: then these arcs are pieces of the side's rim like any other, and a ruling meets
// each ellipse once, at a height alpha + beta sqrt(kappa) (nurbs_cylinder.hpp).
inline SurfaceBrep cylinderEndsBrep(const NurbsSolid& A, const Cylinder& S, const std::vector<std::pair<Q, int>>& ends, int side, const CylinderSplit* sp = nullptr) {
  using namespace ncut_detail;
  const int nP = (int)A.patches.size(), nE = (int)ends.size(), nT = 1 + nE; const Q aa = dot(S.a, S.a), ac = dot(S.a, S.c);
  const SurfaceEq eqS = equationOf(S);
  auto G = [&](const H4& h) { const V3 v(h[0] - S.c[0] * h[3], h[1] - S.c[1] * h[3], h[2] - S.c[2] * h[3]); const Q va = dot(v, S.a); return dot(v, v) * aa - va * va - S.r2 * aa * h[3] * h[3]; };
  int lo = -1, hi = -1;
  for (int k = 0; k < nE; ++k) { int& w = ends[k].second > 0 ? lo : hi; if (w >= 0) throw BoolError("input", "two ends on the same side of the cylinder"); w = k; }
  std::vector<PatchChart> charts; std::vector<PatchD> pds; for (const BezierPatch& p : A.patches) { charts.push_back(chartOf(p)); pds.emplace_back(p); }
  auto linear = [&](int p, const V3& n, const Q& d) { const PatchChart& ch = charts[p]; return scaled(ch.N[0], n[0]) + scaled(ch.N[1], n[1]) + scaled(ch.N[2], n[2]) - scaled(ch.D, d); };  // (n.X - d) D
  // the centres of the ends
  std::vector<int> centreIn(nE, 0);
  for (int k = 0; k < nE; ++k) {
    const int where = classifyPoint(A, S.c + S.a * ((ends[k].first - ac) / aa)).where;
    if (where == 0) throw Unsupported("the cylinder's table: the centre of an end lies on the boundary of the solid");
    centreIn[k] = where > 0;
  }
  // ---- the arrangement of all the cuts on every patch
  std::vector<PatchCut> cutS; std::vector<std::vector<PatchCut>> cutE(nP);
  for (int p = 0; p < nP; ++p) {
    cutS.push_back(cutOnPatch(charts[p], eqS)); if (cutS[p].onSurface) throw Unsupported("the cylinder's table: a patch lies on the cylinder");
    for (int k = 0; k < nE; ++k) {
      cutE[p].push_back(cutOnPatch(charts[p], equationOf(S.a, ends[k].first)));
      if (cutE[p][k].onSurface) throw Unsupported("the cylinder's table: a patch lies in the plane of an end");
      static const int native[4] = {3, 1, 0, 2};  // PatchCut numbers the sides s = 0, s = 1, t = 0, t = 1
      for (int s = 0; s < 4; ++s) if (cutE[p][k].side[s] && !nsolid_detail::isPoint(nativeSide(A.patches[p], native[s]))) throw Unsupported("the cylinder's table: a side of a patch lies in the plane of an end");
    }
  }
  auto arrange = [&](int p, const PatchCut* more) {
    std::vector<PatchCut> cs{cutS[p]}; for (const PatchCut& c : cutE[p]) cs.push_back(c); if (more) cs.push_back(*more);
    try { return arrangeOnPatch(cs); } catch (const PatchArrangeError& e) { throw Unsupported(std::string("the cylinder's table: ") + e.what()); }
  };
  auto cellSides = [&](int p, const Cad& cad) {
    std::vector<std::vector<int>> sd;
    for (size_t s = 0; s + 1 < cad.walls.size(); ++s) { const CadSlab& sl = cad.slabs[s]; std::vector<int> row;
      for (size_t g = 0; g + 1 < sl.order.size(); ++g) {
        const H4 h = A.patches[p].evalH(sl.xs, sl.gapY(g)); bool in = true; const int sg = G(h).sign();
        if (sg == 0) throw PatchArrangeError("a cell's sample point lies on the cylinder (internal error)");
        if (sg > 0) in = false;
        for (int k = 0; k < nE; ++k) { const int sb = (S.a[0] * h[0] + S.a[1] * h[1] + S.a[2] * h[2] - ends[k].first * h[3]).sign(); if (sb == 0) throw PatchArrangeError("a cell's sample point lies in the plane of an end (internal error)"); if (sb != ends[k].second) in = false; }
        row.push_back(in ? -1 : 1);
      }
      sd.push_back(std::move(row)); }
    return sd;
  };
  // on which cut a piece of the rim lies: 0 the cylinder, 1 + k the plane of end k
  auto pieceType = [&](int p, const Cad& cad, int pc) {
    const CadPiece& c = cad.pieces[pc]; AlgReal x, y;
    if (c.curve >= 0) { const Pt2 q2 = cad.pointOn(pc); x = q2.x; y = q2.y; } else { x = cad.walls[c.wall]; y = AlgReal(AlgReal::between(cad.verts[c.vS].y, cad.verts[c.vE].y)); }
    int t = -1, n = 0; if (signAt(cutS[p].raw, x, y) == 0) { t = 0; ++n; }
    for (int k = 0; k < nE; ++k) if (signAt(cutE[p][k].raw, x, y) == 0) { t = 1 + k; ++n; }
    if (n != 1) throw Unsupported("the cylinder's table: a piece of the rim could not be given to one of the cuts");
    return t;
  };
  std::vector<Cad> cads; std::vector<std::vector<std::vector<int>>> cellSide;
  for (int p = 0; p < nP; ++p) { cads.push_back(arrange(p, nullptr)); cellSide.push_back(cellSides(p, cads[p])); }
  // ---- the rim across the caps: the arcs (links) and whole ellipses of the infinite cylinder's rim that lie between the ends
  std::vector<RimLink> srcLinks; std::vector<int> linkCapV; std::vector<CapRim> capKept; std::vector<int> freeCap;
  if (sp) { size_t lk = 0;
    for (const CapRim& cr : sp->capRims) {
      bool arcs = cr.freeLoop >= 0; for (int l : cr.loopOfGap) arcs = arcs || l >= 0;
      bool in = true;
      if (arcs) for (int k = 0; k < nE; ++k) {
        const V3& n = A.caps[cr.cap].n; const Q na = dot(n, S.a), gap = dot(S.a, cr.cp) - ends[k].first, np2 = dot(n, n) - na * na / aa;
        if (na.sign() == 0 || cmp(gap * gap * na * na, aa * aa * S.r2 * np2) <= 0) throw Unsupported("the cylinder's table: an end of the cylinder comes within the ellipse on a cap (not yet)");
        if (gap.sign() != ends[k].second) in = false;
      }
      CapRim c2 = cr; c2.freeLoop = -1; bool any = false;  // loopOfGap / freeLoop: the number of the kept link, or (links) + the number of the kept ellipse
      for (size_t i = 0; i < cr.loopOfGap.size(); ++i) { c2.loopOfGap[i] = -1; if (cr.loopOfGap[i] < 0) continue;
        if (lk >= sp->links.size()) throw PatchArrangeError("the arcs across the caps do not match the links (internal error)");
        if (in) { c2.loopOfGap[i] = (int)srcLinks.size(); srcLinks.push_back(sp->links[lk]); linkCapV.push_back(cr.cap); any = true; } ++lk; }
      if (cr.freeLoop >= 0 && in) { c2.freeLoop = -2 - (int)freeCap.size(); freeCap.push_back(cr.cap); any = true; }
      if (any) capKept.push_back(std::move(c2));
    }
    if (lk != sp->links.size()) throw PatchArrangeError("the arcs across the caps do not match the links (internal error)"); }
  const int nL = (int)srcLinks.size(), nF = (int)freeCap.size();
  for (CapRim& c2 : capKept) if (c2.freeLoop <= -2) c2.freeLoop = nL + (-2 - c2.freeLoop);
  // the links in an arrangement that has more cut points on the sides (the ends' planes, a meridian): the place of each
  // point of the cylinder's cut among all the points of its side
  auto linksFor = [&](const std::vector<Cad>& cs) {
    std::map<std::pair<int, int>, std::pair<std::vector<int>, int>> memo;
    auto get = [&](int p, int k) -> const std::pair<std::vector<int>, int>& {
      auto it = memo.find({p, k}); if (it != memo.end()) return it->second;
      const Cad& cad = cs[p]; std::vector<int> sv;
      for (int v = 0; v < (int)cad.verts.size(); ++v) { if (cad.wallOf[v] < 0) continue;
        const bool on[4] = {cad.verts[v].y.cmp(Q(0)) == 0, cad.verts[v].xw.cmp(Q(1)) == 0, cad.verts[v].y.cmp(Q(1)) == 0, cad.verts[v].xw.cmp(Q(0)) == 0};
        if ((on[1] || on[3]) && (on[0] || on[2])) continue;
        if (on[k]) sv.push_back(v); }
      std::sort(sv.begin(), sv.end(), [&](int a, int b) { return (k % 2 == 0) ? AlgReal::cmp(cad.verts[a].xw, cad.verts[b].xw) < 0 : AlgReal::cmp(cad.verts[a].y, cad.verts[b].y) < 0; });
      std::pair<std::vector<int>, int> r; r.second = (int)sv.size();
      for (size_t i = 0; i < sv.size(); ++i) if (signAt(cutS[p].raw, cad.verts[sv[i]].x, cad.verts[sv[i]].y) == 0) r.first.push_back((int)i);
      return memo.emplace(std::make_pair(p, k), std::move(r)).first->second;
    };
    std::vector<RimLink> out;
    for (const RimLink& l : srcLinks) { RimLink n = l;
      for (int j = 0; j < 2; ++j) { const auto& g = get(l.patch[j], l.side[j]);
        if ((int)g.first.size() != l.count[j]) throw Unsupported("the cylinder's table: the cut points on an edge of a cap could not be matched");
        n.idx[j] = g.first[l.idx[j]]; n.count[j] = g.second; }
      out.push_back(n); }
    return out;
  };
  const std::vector<nsolid_detail::Edge> capEdges = capKept.empty() ? std::vector<nsolid_detail::Edge>() : nsolid_detail::edgesOf(A);
  const RimLoops rl = rimLoops(A, cads, cellSide, linksFor(cads), nF);
  if (!rl.simple) throw Unsupported("the cylinder's table: the rim between the ends is not made of simple loops (an end's plane cuts a cap inside the cylinder, or the rim touches itself)");
  const int nN = (int)rl.loopOfNode.size();
  std::vector<std::vector<int>> nodeTypes(nN), typeOf(nP); std::vector<std::pair<int, int>> rep(nN, {-1, -1});
  for (int p = 0; p < nP; ++p) {
    typeOf[p].assign(cads[p].pieces.size(), -1);
    for (int pc : rl.rimPieces[p]) { const int t = pieceType(p, cads[p], pc); typeOf[p][pc] = t;
      for (int v : {cads[p].pieces[pc].vS, cads[p].pieces[pc].vE}) { const int nd = rl.nodeOfVertex[p][v]; nodeTypes[nd].push_back(t); rep[nd] = {p, v}; } }
  }
  // ---- the points of the rim on each end's circle, in order round the axis
  V3 e1; for (int j = 0; j < 3; ++j) { V3 ex(Q(0), Q(0), Q(0)); ex[j] = Q(1); e1 = cross(S.a, ex); if (!isZero(e1)) break; }
  const V3 e2 = cross(S.a, e1); const Q n1 = dot(e1, e1), n2 = dot(e2, e2);
  // a direction (al, be) stands for al e1 + be e2; the plane through the axis with the directions counter-clockwise of it on its positive side
  auto ccwNormal = [&](const Q& al, const Q& be) { return e2 * (al / n2) - e1 * (be / n1); };
  auto signAtNode = [&](int nd, const V3& n) { const CadVertex& cv = cads[rep[nd].first].verts[rep[nd].second]; return signAt(linear(rep[nd].first, n, dot(n, S.c)), cv.x, cv.y); };
  struct Dir { Q al, be; double ang; };
  struct Crease { std::vector<Dir> dirs; std::vector<int> inSector, order, sectorOf; int phase = -1, circle = -1; };
  std::vector<Crease> crease(nE);
  for (int nd = 0; nd < nN; ++nd) if (nodeTypes[nd].size() == 2 && nodeTypes[nd][0] != nodeTypes[nd][1]) {
    const int a = std::min(nodeTypes[nd][0], nodeTypes[nd][1]), b = std::max(nodeTypes[nd][0], nodeTypes[nd][1]);
    if (a != 0) throw PatchArrangeError("the planes of two ends meet (internal error)");
    crease[b - 1].order.push_back(nd);
  }
  for (int k = 0; k < nE; ++k) {
    Crease& cr = crease[k]; const int n = (int)cr.order.size(); if (n == 0) continue;
    if (n % 2) throw PatchArrangeError("an odd number of points of the rim on an end's circle (internal error)");
    std::vector<std::pair<double, int>> ang;
    for (int nd : cr.order) { const CadVertex& cv = cads[rep[nd].first].verts[rep[nd].second]; double x, y; cv.doubles(x, y); D3 X, Xs, Xt; pds[rep[nd].first].at(x, y, X, Xs, Xt);
      const D3 r = X - toD(S.c); ang.push_back({std::atan2(dotD(r, toD(e2)) / n2.toDouble(), dotD(r, toD(e1)) / n1.toDouble()), nd}); }
    std::sort(ang.begin(), ang.end());
    static const int FAN[8][2] = {{1, 0}, {1, 1}, {0, 1}, {-1, 1}, {-1, 0}, {-1, -1}, {0, -1}, {1, -1}};
    for (const auto& f : FAN) cr.dirs.push_back({Q(BigInt((long long)f[0]), BigInt(1LL)), Q(BigInt((long long)f[1]), BigInt(1LL)), std::atan2((double)f[1], (double)f[0])});
    const double PI2 = 2 * std::acos(-1.0);
    for (int i = 0; i < n; ++i) { double a0 = ang[i].first, a1 = ang[(i + 1) % n].first; if (i + 1 == n) a1 += PI2; double mid = 0.5 * (a0 + a1); if (mid > PI2 / 2) mid -= PI2;
      const Q al = nearQ(std::cos(mid)), be = nearQ(std::sin(mid)); cr.dirs.push_back({al, be, std::atan2(be.toDouble(), al.toDouble())}); }
    std::sort(cr.dirs.begin(), cr.dirs.end(), [](const Dir& x, const Dir& y) { return x.ang < y.ang; });
    auto crossQ = [](const Dir& x, const Dir& y) { return (x.al * y.be - x.be * y.al).sign(); };
    for (size_t i = 1; i < cr.dirs.size();) { if (crossQ(cr.dirs[i - 1], cr.dirs[i]) <= 0) cr.dirs.erase(cr.dirs.begin() + i); else ++i; }
    const int nD = (int)cr.dirs.size();
    for (int i = 0; i < nD; ++i) if (crossQ(cr.dirs[i], cr.dirs[(i + 1) % nD]) <= 0) throw PatchArrangeError("the directions round the axis are not in order (internal error)");
    cr.inSector.assign(nD, -1); std::vector<std::pair<int, int>> placed;
    for (const auto& [a, nd] : ang) {
      int j0 = nD - 1; for (int j = 0; j < nD; ++j) if (cr.dirs[j].ang <= a) j0 = j;
      int found = -1;
      for (int dj : {0, 1, -1}) { const int j = ((j0 + dj) % nD + nD) % nD;
        if (signAtNode(nd, ccwNormal(cr.dirs[j].al, cr.dirs[j].be)) > 0 && signAtNode(nd, ccwNormal(cr.dirs[(j + 1) % nD].al, cr.dirs[(j + 1) % nD].be)) < 0) { found = j; break; } }
      if (found < 0) throw Unsupported("the cylinder's table: a point of the rim on an end's circle lies in a special direction");
      if (cr.inSector[found] >= 0) throw Unsupported("the cylinder's table: two points of the rim on an end's circle are too close");
      cr.inSector[found] = nd; placed.push_back({found, nd});
    }
    std::sort(placed.begin(), placed.end()); cr.order.clear(); for (const auto& pr : placed) { cr.sectorOf.push_back(pr.first); cr.order.push_back(pr.second); }
  }
  // between which two points of circle k the direction (al, be) lies: g for order[g] .. order[g + 1]
  auto gapOf = [&](int k, const Q& al, const Q& be) {
    const Crease& cr = crease[k]; const int nD = (int)cr.dirs.size(), n = (int)cr.order.size(); int j = -1, c0 = 0;
    for (int i = 0; i < nD && j < 0; ++i) { const Dir &x = cr.dirs[i], &y = cr.dirs[(i + 1) % nD]; c0 = (x.al * be - x.be * al).sign(); if (c0 >= 0 && (y.al * be - y.be * al).sign() < 0) j = i; }
    if (j < 0) throw PatchArrangeError("a direction could not be placed round the axis (internal error)");
    int before = 0; for (int s : cr.sectorOf) if (s < j) ++before;
    if (cr.inSector[j] >= 0 && c0 > 0) { const int s = signAtNode(cr.inSector[j], ccwNormal(al, be)); if (s == 0) throw Unsupported("a meridian passes through a point of the rim on an end's circle"); if (s < 0) ++before; }
    return (before - 1 + n) % n;
  };
  // ---- the table: the faces on the patches (as in surfaceBrep), the pieces of rim collected per part
  SurfaceBrep B;
  std::vector<int> brepOfNode(nN, -1);
  auto vertexId = [&](const MVertex& v) {
    for (size_t i = 0; i < B.vertices.size(); ++i) { const MVertex& o = B.vertices[i];
      if (std::fabs(o.p[0] - v.p[0]) > 1e-7 || std::fabs(o.p[1] - v.p[1]) > 1e-7 || std::fabs(o.p[2] - v.p[2]) > 1e-7) continue;
      if (samePoint(o, v)) return (int)i; }
    B.vertices.push_back(v); return (int)B.vertices.size() - 1;
  };
  std::vector<std::vector<H4>> nat(4 * nP); std::vector<int> mate(4 * nP, -1); std::vector<char> pole(4 * nP, 0);
  for (int e = 0; e < 4 * nP; ++e) { nat[e] = nativeSide(A.patches[e / 4], e % 4); pole[e] = nsolid_detail::isPoint(nat[e]); }
  for (int i = 0; i < 4 * nP; ++i) if (!pole[i]) for (int j = i + 1; j < 4 * nP; ++j) if (!pole[j] && mate[i] < 0 && mate[j] < 0)
    if (nsolid_detail::sameCurve(nat[i], nat[j]) || nsolid_detail::sameCurve(nat[i], nsolid_detail::reversed(nat[j]))) { mate[i] = j; mate[j] = i; }
  std::vector<int> capOf(4 * nP, -1); for (size_t c = 0; c < A.caps.size(); ++c) for (auto [cp, ck] : A.caps[c].edges) capOf[4 * cp + ck] = (int)c;
  struct Pending { std::array<int, 4> key; int from, to; };
  std::vector<std::vector<Pending>> capRim(A.caps.size()), partRim(nT);
  std::map<std::array<int, 4>, int> edgeId; std::vector<std::vector<std::pair<int, int>>> uses;
  auto useEdge = [&](const std::array<int, 4>& key, int from, int to) {
    auto it = edgeId.find(key); if (it == edgeId.end()) { it = edgeId.emplace(key, (int)uses.size()).first; uses.emplace_back(); }
    uses[it->second].push_back({from, to}); return BrepUse{it->second, from, to};
  };
  auto keyOf = [&](int p, const Cad& cad, int pc, int va, int vb) -> std::array<int, 4> {
    const CadPiece& c = cad.pieces[pc]; int sideNo = -1;
    if (c.curve == cad.bottom) sideNo = 0; else if (c.curve == cad.top) sideNo = 2;
    else if (c.curve < 0 && c.wall == 0) sideNo = 3; else if (c.curve < 0 && c.wall == (int)cad.walls.size() - 1) sideNo = 1;
    if (sideNo < 0) return {0, p, pc, 0};
    int e = 4 * p + sideNo; if (pole[e]) return {-2, 0, 0, 0};
    if (mate[e] < 0) { if (capOf[e] < 0) throw PatchArrangeError("a free edge without a cap (internal error)"); return {2, e, std::min(va, vb), std::max(va, vb)}; }
    e = std::min(e, mate[e]); return {1, e, std::min(va, vb), std::max(va, vb)};
  };
  for (int p = 0; p < nP; ++p) {
    const Cad& cad = cads[p]; const PatchFaces PF = patchFaces(cad); const PatchChart& ch = charts[p];
    const bool fl = (size_t)p < A.flip.size() && A.flip[p];
    std::vector<int> vid(cad.verts.size(), -1);
    auto vOf = [&](int v) { if (vid[v] < 0) { vid[v] = vertexId(vertexOnPatch(ch, cad.verts[v])); const int nd = rl.nodeOfVertex[p][v]; if (nd >= 0) brepOfNode[nd] = vid[v]; } return vid[v]; };
    for (const PatchFace& f : PF.faces) {
      if (cellSide[p][f.cells[0].first][f.cells[0].second] != side) continue;
      BrepFace bf; bf.kind = 0; bf.owner = p;
      for (const auto& ring : f.rings) {
        std::vector<BrepUse> r;
        for (const RingPiece& e : ring) {
          int a = vOf(e.from), b = vOf(e.to); const std::array<int, 4> key = keyOf(p, cad, e.piece, a, b);
          if (key[0] == -2) { if (a != b) throw PatchArrangeError("a side that is a single point has two vertices (internal error)"); continue; }
          if (fl) std::swap(a, b);
          r.push_back(useEdge(key, a, b));
          if (key[0] == 2) capRim[capOf[key[1]]].push_back({key, b, a});
          if (typeOf[p][e.piece] >= 0) { if (key[0] != 0) throw Unsupported("the cylinder's table: the rim runs along a side of a patch"); partRim[typeOf[p][e.piece]].push_back({key, b, a}); }
        }
        if (fl) std::reverse(r.begin(), r.end());
        if (!r.empty()) bf.rings.push_back(std::move(r));
      }
      B.faces.push_back(std::move(bf));
    }
  }
  auto chain = [&](const std::vector<Pending>& rim, const char* what) {
    std::vector<std::vector<BrepUse>> rings; std::map<int, int> out;
    for (size_t i = 0; i < rim.size(); ++i) if (!out.emplace(rim[i].from, (int)i).second) throw Unsupported(std::string("the cylinder's table: ") + what + " touches itself in a vertex");
    std::vector<char> done(rim.size(), 0);
    for (size_t i = 0; i < rim.size(); ++i) {
      if (done[i]) continue;
      std::vector<BrepUse> ring; int cur = (int)i;
      while (!done[cur]) { done[cur] = 1; ring.push_back(useEdge(rim[cur].key, rim[cur].from, rim[cur].to)); const auto it = out.find(rim[cur].to); if (it == out.end()) throw PatchArrangeError("a rim does not close (internal error)"); cur = it->second; }
      if (cur != (int)i) throw PatchArrangeError("a rim does not close (internal error)");
      rings.push_back(std::move(ring));
    }
    return rings;
  };
  // ---- the arcs across the caps (as in surfaceBrep): the cap's face uses an arc in the direction that continues the kept
  // pieces of the cap's edges, the cylinder's face the other way
  std::vector<int> linkVertex(nL, -1);
  for (int k = 0; k < nL; ++k) {
    for (int j = 0; j < 2; ++j) { const std::vector<int>& ty = nodeTypes[rl.linkNodes[k][j]]; if (ty.size() != 1 || ty[0] != 0) throw Unsupported("the cylinder's table: an arc across a cap does not continue a piece of the cylinder's cut"); }
    const int c = linkCapV[k], a = brepOfNode[rl.linkNodes[k][0]], b = brepOfNode[rl.linkNodes[k][1]];
    if (a < 0 || b < 0 || a == b) throw Unsupported("the cylinder's table: an arc across a cap does not join two vertices of the kept faces");
    bool endsA = false, startsA = false, endsB = false, startsB = false;
    for (const Pending& q : capRim[c]) { if (q.key[0] != 2) continue; endsA = endsA || q.to == a; startsA = startsA || q.from == a; endsB = endsB || q.to == b; startsB = startsB || q.from == b; }
    int from, to;
    if (endsA && !startsA && startsB && !endsB) { from = a; to = b; } else if (endsB && !startsB && startsA && !endsA) { from = b; to = a; }
    else throw Unsupported("the cylinder's table: an arc across a cap does not continue the kept pieces of the cap's edges");
    const std::array<int, 4> key{3, k, 0, 0};
    capRim[c].push_back({key, from, to}); partRim[0].push_back({key, to, from}); linkVertex[k] = a;
  }
  { std::vector<std::vector<int>> capFaces(A.caps.size());
    for (size_t c = 0; c < A.caps.size(); ++c) for (auto& ring : chain(capRim[c], "a cap")) { BrepFace f; f.kind = 2; f.owner = (int)c; f.rings.push_back(std::move(ring)); capFaces[c].push_back((int)B.faces.size()); B.faces.push_back(std::move(f)); }
    for (int k = 0; k < nF; ++k) {  // a whole ellipse inside a cap: an edge without a vertex
      const int c = freeCap[k]; const std::array<int, 4> key{4, k, 0, 0}; ++B.closedEdges;
      if (side < 0) { if (!capFaces[c].empty()) throw PatchArrangeError("a cap around a closed curve is kept on the inner side (internal error)"); BrepFace f; f.kind = 2; f.owner = c; f.rings.push_back({useEdge(key, -1, -1)}); B.faces.push_back(std::move(f)); }
      else { if (capFaces[c].size() != 1) throw Unsupported("the cylinder's table: a cap with a closed curve inside is not one face"); B.faces[capFaces[c][0]].rings.push_back({useEdge(key, -1, -1)}); }
    } }
  std::vector<int> freeRing(nF, -1);
  // ---- one walk: per half of the plane m.X = m.c the crossings in order. A crossing of the rim is named by a vertex of
  // the table on its chain of pieces of one part; a point on an end's circle by the gap it lies in (-1: a circle without points)
  struct Ev { int part = -1, bv = -1, end = -1, gap = -1, cap = -1; bool inA = false; };  // cap: a crossing of an arc across a cap (its link), or (links) + a whole ellipse
  auto walk = [&](const V3& m) {
    const Q dm = dot(m, S.c); const V3 hv = cross(S.a, m); const Q hc = dot(hv, S.c);
    std::vector<Cad> fc; std::vector<std::vector<std::vector<int>>> fs; std::vector<BiPoly> rawP;
    for (int p = 0; p < nP; ++p) {
      const PatchCut cp = cutOnPatch(charts[p], equationOf(m, dm)); if (cp.onSurface) throw Unsupported("a patch lies in the meridian's plane");
      rawP.push_back(cp.raw); fc.push_back(arrange(p, &cp)); fs.push_back(cellSides(p, fc[p]));
    }
    const RimLoops fr = rimLoops(A, fc, fs, linksFor(fc), nF);
    if (!fr.simple) throw PatchArrangeError("the rim is not simple in the finer arrangement (internal error)");
    const int fN = (int)fr.loopOfNode.size(); std::vector<int> uf(fN * nT); std::iota(uf.begin(), uf.end(), 0);
    std::function<int(int)> find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
    struct Cr { int p = -1, v = -1, nsg = 0, sg[2] = {0, 0}, type[2] = {-1, -1}; };
    std::map<int, Cr> at;
    for (int p = 0; p < nP; ++p) for (int pc : fr.rimPieces[p]) {
      const Cad& cad = fc[p]; const CadPiece& c = cad.pieces[pc]; const int t = pieceType(p, cad, pc);
      uf[find(fr.nodeOfVertex[p][c.vS] * nT + t)] = find(fr.nodeOfVertex[p][c.vE] * nT + t);
      int sp = 2;
      for (int v : {c.vS, c.vE}) {
        if (signAt(rawP[p], cad.verts[v].x, cad.verts[v].y) != 0) continue;
        if (sp == 2) {
          if (c.curve >= 0) { const Pt2 q2 = cad.pointOn(pc); sp = signAt(rawP[p], q2.x, q2.y); }
          else sp = signAt(rawP[p], cad.walls[c.wall], AlgReal(AlgReal::between(cad.verts[c.vS].y, cad.verts[c.vE].y)));
        }
        Cr& cr = at[fr.nodeOfVertex[p][v]]; cr.p = p; cr.v = v;
        if (cr.nsg >= 2 || sp == 0) throw Unsupported("the meridian meets the rim in a special position");
        cr.type[cr.nsg] = t; cr.sg[cr.nsg++] = sp;
      }
    }
    // the name of each chain: a vertex it shares with the coarse arrangement (found by exact comparison)
    std::map<int, int> nameOf;
    for (int p = 0; p < nP; ++p) for (size_t v = 0; v < fc[p].verts.size(); ++v) {
      const int n = fr.nodeOfVertex[p][v]; if (n < 0) continue;
      const CadVertex& cv = fc[p].verts[v]; double cx, cy; cv.doubles(cx, cy);
      for (size_t b = 0; b < cads[p].verts.size(); ++b) { const int bn = rl.nodeOfVertex[p][b]; if (bn < 0) continue;
        const CadVertex& bv = cads[p].verts[b]; double bx, by; bv.doubles(bx, by);
        if (std::fabs(cx - bx) > 1e-9 || std::fabs(cy - by) > 1e-9) continue;
        if (AlgReal::cmp(cv.xw, bv.xw) == 0 && AlgReal::cmp(cv.y, bv.y) == 0) {
          if (brepOfNode[bn] < 0) throw PatchArrangeError("a vertex of the rim is not in the table (internal error)");
          for (int t : nodeTypes[bn]) nameOf[find(n * nT + t)] = brepOfNode[bn];
          break; } }
    }
    struct X { int part, bv, p, v; double u; int cap; Q al, be, ka; };
    std::vector<std::vector<X>> xs[2]; xs[0].assign(nT, {}); xs[1].assign(nT, {});
    for (auto& [n, cr] : at) {
      if (cr.nsg != 2 || cr.type[0] != cr.type[1]) throw Unsupported("the meridian meets the rim in a special position");
      const CadVertex& cv = fc[cr.p].verts[cr.v];
      const int half = signAt(linear(cr.p, hv, hc), cv.x, cv.y);
      if (half == 0) throw Unsupported("the rim passes through the axis");
      if (cr.sg[0] == cr.sg[1]) continue;  // the meridian touches the rim there
      const auto it = nameOf.find(find(n * nT + cr.type[0])); if (it == nameOf.end()) throw Unsupported("a chain of the rim could not be named");
      double x, y; cv.doubles(x, y); D3 P3, Xs, Xt; pds[cr.p].at(x, y, P3, Xs, Xt); const D3 r = P3 - toD(S.c);
      xs[half > 0][cr.type[0]].push_back(X{cr.type[0], it->second, cr.p, cr.v, cr.type[0] == 0 ? dotD(toD(S.a), r) : std::fabs(dotD(toD(hv), r)), -1, Q(0), Q(0), Q(0)});
    }
    for (const CapRim& cr : capKept) {  // where the two rulings meet the ellipse of a cap
      const V3 d0 = cross(A.caps[cr.cap].n, m); if (isZero(d0)) throw Unsupported("a meridian's plane is parallel to a cap");
      for (int sg = -1; sg <= 1; sg += 2) {
        const ExtraCrossing e = ncyl_detail::crossingOnCap(A, capEdges, S, cr, d0 * Q(BigInt((long long)sg), BigInt(1LL)), hv);
        if (e.loop < 0) continue;
        if (e.half == 0) throw Unsupported("a ray in a cap's plane runs along the axis");
        xs[e.half > 0][0].push_back(X{0, -1, -1, -1, e.alpha.toDouble() + e.beta.toDouble() * std::sqrt(e.kappa.toDouble()), e.loop, e.alpha, e.beta, e.kappa});
      }
    }
    std::array<std::vector<Ev>, 2> out;
    for (int h = 0; h < 2; ++h) {
      const Q sgn = Q(BigInt((long long)(h ? 1 : -1)), BigInt(1LL));
      for (int t = 0; t < nT; ++t) {  // upward / outward, and the order confirmed exactly: a rational between each two neighbours
        std::vector<X>& v = xs[h][t]; std::sort(v.begin(), v.end(), [](const X& a, const X& b) { return a.u < b.u; });
        for (size_t i = 0; i + 1 < v.size(); ++i) {
          if (!(v[i + 1].u - v[i].u > 1e-9)) throw Unsupported("two crossings of a meridian are too close");
          const Q rho = nearQ(0.5 * (v[i].u + v[i + 1].u));
          auto sg = [&](const X& x) { if (x.cap >= 0) return nfaces_detail::signAgainst(x.al, x.be, x.ka, rho); const CadVertex& cv = fc[x.p].verts[x.v]; return t == 0 ? signAt(linear(x.p, S.a, ac + rho), cv.x, cv.y) : signAt(linear(x.p, hv * sgn, hc * sgn + rho), cv.x, cv.y); };
          if (sg(v[i]) >= 0 || sg(v[i + 1]) <= 0) throw Unsupported("the order of two crossings of a meridian could not be confirmed");
        }
      }
      bool inA = lo >= 0 ? centreIn[lo] != 0 : false;
      auto rimEv = [&](const X& x) { Ev e; e.part = x.part; e.bv = x.bv; e.cap = x.cap; out[h].push_back(e); inA = !inA; };
      auto circleEv = [&](int k) { Ev e; e.end = k; e.inA = inA; e.gap = crease[k].order.empty() ? -1 : gapOf(k, dot(hv, e1) * sgn / n1, dot(hv, e2) * sgn / n2); out[h].push_back(e); };
      if (lo >= 0) { for (const X& x : xs[h][1 + lo]) rimEv(x); circleEv(lo); }
      for (const X& x : xs[h][0]) rimEv(x);
      if (hi >= 0) { circleEv(hi); for (auto it = xs[h][1 + hi].rbegin(); it != xs[h][1 + hi].rend(); ++it) rimEv(*it); }
      if (inA != (hi >= 0 ? centreIn[hi] != 0 : false)) throw PatchArrangeError("a walk round the cutting body does not end where it should (internal error)");
    }
    return out;
  };
  // ---- the walks; after the first, the arcs of the circles and the rings of every part
  V3 f1 = e1; const V3 f2 = e2;
  static const int M[][2] = {{1, 0}, {0, 1}, {1, 1}, {1, -1}, {2, 1}, {1, 2}, {2, -1}, {1, -2}, {3, 1}, {1, 3}, {3, -1}, {1, -3}, {3, 2}, {2, 3}, {3, -2}, {2, -3}};
  std::vector<std::vector<std::vector<BrepUse>>> rings(nT); std::vector<std::map<int, int>> ringOfVertex(nT);
  std::vector<std::vector<int>> arcVertex(nE); std::vector<std::array<int, 2>> circleRing(nE, std::array<int, 2>{-1, -1});
  std::vector<LoopTree> tree(nT); bool built = false; int planes = 0;
  for (const auto& mm : M) {
    if (built) { bool all = true; for (const LoopTree& t : tree) all = all && t.nDecided == t.L; if (all) break; }
    const V3 m = f1 * Q(BigInt((long long)mm[0]), BigInt(1LL)) + f2 * Q(BigInt((long long)mm[1]), BigInt(1LL));
    std::array<std::vector<Ev>, 2> w; ++planes;
    try { w = walk(m); } catch (const Unsupported& e) { if (std::getenv("GEONEL_SF_DEBUG")) std::fprintf(stderr, "  plane %d: %s\n", planes, e.what()); continue; } catch (const CadError& e) { if (std::getenv("GEONEL_SF_DEBUG")) std::fprintf(stderr, "  plane %d: %s\n", planes, e.what()); continue; }
    for (const auto& hw : w) for (const Ev& e : hw) if (e.end >= 0) {  // which arcs are inside
      Crease& cr = crease[e.end];
      if (e.gap < 0) { if (cr.circle >= 0 && cr.circle != (int)e.inA) throw PatchArrangeError("a circle without points of the rim lies inside and outside the solid (internal error)"); cr.circle = e.inA; }
      else { const int ph = e.inA ? (e.gap & 1) : 1 - (e.gap & 1); if (cr.phase >= 0 && cr.phase != ph) throw PatchArrangeError("the arcs of an end's circle do not alternate (internal error)"); cr.phase = ph; }
    }
    if (!built) {
      for (int k = 0; k < nE; ++k) {
        const Crease& cr = crease[k]; const int n = (int)cr.order.size(); arcVertex[k].assign(n, -1);
        for (int g = 0; g < n; ++g) if ((g & 1) == cr.phase) {
          const int a = brepOfNode[cr.order[g]], b = brepOfNode[cr.order[(g + 1) % n]];
          if (a < 0 || b < 0 || a == b) throw PatchArrangeError("an arc of an end's circle does not join two vertices of the table (internal error)");
          bool endsA = false, startsA = false, endsB = false, startsB = false;
          for (const Pending& q : partRim[0]) { endsA = endsA || q.to == a; startsA = startsA || q.from == a; endsB = endsB || q.to == b; startsB = startsB || q.from == b; }
          int from, to;
          if (endsA && !startsA && startsB && !endsB) { from = a; to = b; } else if (endsB && !startsB && startsA && !endsA) { from = b; to = a; }
          else throw PatchArrangeError("an arc of an end's circle does not continue the cylinder's pieces of rim (internal error)");
          const std::array<int, 4> key{6, k, g, 0};
          partRim[0].push_back({key, from, to}); partRim[1 + k].push_back({key, to, from}); arcVertex[k][g] = a;
        }
      }
      for (int t = 0; t < nT; ++t) { rings[t] = chain(partRim[t], t == 0 ? "the rim on the cylinder" : "the rim on an end");
        for (size_t r = 0; r < rings[t].size(); ++r) for (const BrepUse& u : rings[t][r]) ringOfVertex[t][u.from] = (int)r; }
      for (int k = 0; k < nE; ++k) if (crease[k].order.empty() && crease[k].circle == 1) {  // a whole circle inside the solid: an edge without a vertex
        const std::array<int, 4> key{5, k, 0, 0}; ++B.closedEdges;
        circleRing[k] = {(int)rings[0].size(), (int)rings[1 + k].size()};
        rings[0].push_back({useEdge(key, -1, -1)}); rings[1 + k].push_back({useEdge(key, -1, -1)});
      }
      for (int k = 0; k < nF; ++k) { freeRing[k] = (int)rings[0].size(); rings[0].push_back({useEdge(std::array<int, 4>{4, k, 0, 0}, -1, -1)}); }
      for (int t = 0; t < nT; ++t) tree[t].init((int)rings[t].size(), t >= 1 && t - 1 == lo && centreIn[lo] ? 1 : -1);
      built = true;
    }
    for (const auto& hw : w) {
      std::vector<std::vector<int>> seq(nT);
      for (const Ev& e : hw) {
        if (e.cap >= 0) { seq[0].push_back(e.cap < nL ? ringOfVertex[0].at(linkVertex[e.cap]) : freeRing[e.cap - nL]); continue; }
        if (e.end < 0) { const auto it = ringOfVertex[e.part].find(e.bv); if (it == ringOfVertex[e.part].end()) throw PatchArrangeError("a crossing of the rim is on no ring of its part (internal error)"); seq[e.part].push_back(it->second); continue; }
        if (!e.inA) continue;
        if (e.gap < 0) { if (circleRing[e.end][0] < 0) throw PatchArrangeError("a circle inside the solid has no ring (internal error)"); seq[0].push_back(circleRing[e.end][0]); seq[1 + e.end].push_back(circleRing[e.end][1]); continue; }
        const int a = arcVertex[e.end][e.gap]; if (a < 0) throw PatchArrangeError("a walk meets an arc that is not inside the solid (internal error)");
        seq[0].push_back(ringOfVertex[0].at(a)); seq[1 + e.end].push_back(ringOfVertex[1 + e.end].at(a));
      }
      for (int t = 0; t < nT; ++t) { std::vector<LoopTree::Found> found; tree[t].walk(seq[t], found); tree[t].apply(found); }
    }
  }
  if (!built) throw Unsupported("the cylinder's table: none of the meridians tried could be read");
  for (const LoopTree& t : tree) if (t.nDecided < t.L) throw Unsupported("the cylinder's table: some loops of the rim were met by none of the meridians tried");
  // ---- the faces of the parts
  for (int t = 0; t < nT; ++t) { B.rimLoops += (int)rings[t].size();
    for (const std::vector<int>& fl : tree[t].faces()) { BrepFace f; f.kind = 1; f.owner = t; for (int l : fl) f.rings.push_back(rings[t][l]); B.faces.push_back(std::move(f)); ++B.surfaceFaces; } }
  // ---- the two surfaces of every edge
  B.edgeSurfaces.assign(uses.size(), {});
  for (const auto& [key, id] : edgeId) {
    std::array<BrepSurf, 2>& es = B.edgeSurfaces[id];
    if (key[0] == 0) es = {BrepSurf{0, key[1]}, typeOf[key[1]][key[2]] >= 0 ? BrepSurf{1, typeOf[key[1]][key[2]]} : BrepSurf{0, key[1]}};
    else if (key[0] == 1) es = {BrepSurf{0, key[1] / 4}, BrepSurf{0, mate[key[1]] / 4}};
    else if (key[0] == 2) es = {BrepSurf{0, key[1] / 4}, BrepSurf{2, capOf[key[1]]}};
    else if (key[0] == 5 || key[0] == 6) es = {BrepSurf{1, 0}, BrepSurf{1, 1 + key[1]}};
    else if (key[0] == 3) es = {BrepSurf{2, linkCapV[key[1]]}, BrepSurf{1, 0}};
    else if (key[0] == 4) es = {BrepSurf{2, freeCap[key[1]]}, BrepSurf{1, 0}};
    else throw PatchArrangeError("an edge of an unknown kind (internal error)");
  }
  B.edges = (int)uses.size();
  for (const auto& u : uses) if (u.size() != 2 || u[0].first != u[1].second || u[0].second != u[1].first) ++B.badEdges;
  B.closed = B.badEdges == 0;
  B.chi = (long long)B.vertices.size() - B.edges + B.closedEdges; for (const BrepFace& f : B.faces) B.chi += 2 - (long long)f.rings.size();
  { std::vector<int> uf(B.faces.size()), first(B.edges, -1); std::iota(uf.begin(), uf.end(), 0);
    std::function<int(int)> find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
    for (size_t f = 0; f < B.faces.size(); ++f) for (const auto& ring : B.faces[f].rings) for (const BrepUse& u : ring) { if (first[u.edge] < 0) first[u.edge] = (int)f; else uf[find((int)f)] = find(first[u.edge]); }
    for (size_t f = 0; f < B.faces.size(); ++f) if (find((int)f) == (int)f) ++B.shells;
    B.genus = B.shells - B.chi / 2; }
  return B;
}
}  // namespace nbrep_detail
namespace nbrep_detail {
// the cylinder between the ends lo and hi (heights as in CylinderSolid; null: no end on that side)
inline SurfaceBrep cutCylinderBrep(const NurbsSolid& A, const Cylinder& S, const Q* lo, const Q* hi, int side) {
  using namespace ncut_detail;
  const Q aa = dot(S.a, S.a); const int nP = (int)A.patches.size();
  const CylinderSplit sp = splitByCylinder(A, S);
  struct End { Q d; int keep; };  // the plane a.X = d; keep: the sign of a.X - d on the side that counts
  std::vector<End> ends; if (lo) ends.push_back({*lo * aa + dot(S.a, S.c), +1}); if (hi) ends.push_back({*hi * aa + dot(S.a, S.c), -1});
  const int nE = (int)ends.size();
  { bool clear = true; for (const End& e : ends) clear = clear && endClearOfPatches(A, S, e.d);
    if (!clear) {  // an end meets the solid's boundary inside the cylinder: the general table (no caps yet)
      std::vector<std::pair<Q, int>> es; for (const End& e : ends) es.push_back({e.d, e.keep});
      return cylinderEndsBrep(A, S, es, side, &sp);
    } }
  const CylinderFaces SF = cylinderFaces(A, S);
  // the caps that the cylinder crosses: the whole ellipse (in the cap's plane) on one side of every end
  std::vector<int> capIn(A.caps.size(), 1);
  for (const CapRim& cr : sp.capRims) for (const End& e : ends) {
    const V3& n = A.caps[cr.cap].n; const Q na = dot(n, S.a), gap = dot(S.a, cr.cp) - e.d, np2 = dot(n, n) - na * na / aa;
    if (na.sign() == 0 || cmp(gap * gap * na * na, aa * aa * S.r2 * np2) <= 0) throw Unsupported("the cylinder's table: an end of the cylinder comes within the ellipse on a cap (not yet)");
    if (gap.sign() != e.keep) capIn[cr.cap] = 0;
  }
  // the cells inside the cylinder between the ends; and, end by end, those on its side of that end alone
  std::vector<std::vector<std::vector<int>>> side2 = sp.side; std::vector<std::vector<std::vector<std::vector<int>>>> sideOf(nE, sp.side);
  for (int p = 0; p < nP; ++p) for (size_t s = 0; s < side2[p].size(); ++s) for (size_t g = 0; g < side2[p][s].size(); ++g) {
    if (sp.side[p][s][g] > 0) continue;
    const CadSlab& sl = sp.cads[p].slabs[s]; const H4 hh = A.patches[p].evalH(sl.xs, sl.gapY(g));
    for (int k = 0; k < nE; ++k) {
      const int sb = (S.a[0] * hh[0] + S.a[1] * hh[1] + S.a[2] * hh[2] - ends[k].d * hh[3]).sign();
      if (sb == 0) throw Unsupported("the cylinder's table: a sample point lies in the plane of an end");
      if (sb != ends[k].keep) { side2[p][s][g] = 1; sideOf[k][p][s][g] = 1; }
    }
  }
  // every loop of the infinite cylinder's rim, end by end: on the side that counts (+1) or beyond (-1) - by whether its
  // pieces on patches remain (all or none of a loop's vertices), a whole ellipse inside a cap by its cap
  const RimLoops& r0 = sp.rim; std::vector<std::vector<int>> onSide(nE, std::vector<int>(r0.loops, 0));
  for (int k = 0; k < nE; ++k) {
    const RimLoops part = rimLoops(A, sp.cads, sideOf[k]);
    for (int p = 0; p < nP; ++p) for (size_t v = 0; v < r0.nodeOfVertex[p].size(); ++v) {
      const int nd = r0.nodeOfVertex[p][v]; if (nd < 0) continue;
      const int l = r0.loopOfNode[nd], now = part.nodeOfVertex[p][v] >= 0 ? 1 : -1;
      if (onSide[k][l] && onSide[k][l] != now) throw Unsupported("the cylinder's table: a loop of the rim crosses the plane of an end (not yet)");
      onSide[k][l] = now;
    }
    for (const CapRim& cr : sp.capRims) if (cr.freeLoop >= 0) onSide[k][cr.freeLoop] = (dot(S.a, cr.cp) - ends[k].d).sign() == ends[k].keep ? 1 : -1;
    for (int v : onSide[k]) if (v == 0) throw PatchArrangeError("a loop of the rim could not be placed on a side of an end (internal error)");
  }
  std::vector<char> in(r0.loops, 1); for (int k = 0; k < nE; ++k) for (int l = 0; l < r0.loops; ++l) if (onSide[k][l] < 0) in[l] = 0;
  std::vector<RimLink> links; std::vector<int> linkCap; std::vector<std::pair<int, int>> freeOld;
  for (size_t k = 0; k < sp.links.size(); ++k) {
    const int l = r0.loopOfLink[k]; if ((in[l] != 0) != (capIn[sp.linkCap[k]] != 0)) throw PatchArrangeError("an arc across a cap and its loop lie on different sides of an end (internal error)");
    if (in[l]) { links.push_back(sp.links[k]); linkCap.push_back(sp.linkCap[k]); }
  }
  for (const CapRim& cr : sp.capRims) if (cr.freeLoop >= 0 && in[cr.freeLoop]) { if (!capIn[cr.cap]) throw PatchArrangeError("an ellipse inside a cap and its cap lie on different sides of an end (internal error)"); freeOld.push_back({cr.cap, cr.freeLoop}); }
  std::sort(freeOld.begin(), freeOld.end(), [](const auto& x, const auto& y) { return x.second < y.second; });
  RimLoops rl = rimLoops(A, sp.cads, side2, links, (int)freeOld.size());
  // the old loops in the new numbering
  std::vector<int> newOf(r0.loops, -1);
  for (int p = 0; p < nP; ++p) for (size_t v = 0; v < r0.nodeOfVertex[p].size(); ++v) {
    const int nd = r0.nodeOfVertex[p][v], n2 = rl.nodeOfVertex[p][v]; if (nd < 0 || n2 < 0) continue;
    const int l = r0.loopOfNode[nd], l2 = rl.loopOfNode[n2];
    if (newOf[l] >= 0 && newOf[l] != l2) throw PatchArrangeError("a loop of the rim falls apart between the ends (internal error)");
    newOf[l] = l2;
  }
  std::vector<std::pair<int, int>> freeLoops;
  for (size_t k = 0; k < freeOld.size(); ++k) { newOf[freeOld[k].second] = rl.namedLoops + (int)k; freeLoops.push_back({freeOld[k].first, rl.namedLoops + (int)k}); }
  for (int l = 0; l < r0.loops; ++l) if ((in[l] != 0) != (newOf[l] >= 0)) throw PatchArrangeError("the loops between the ends do not match the rim between the ends (internal error)");
  // the flat ends: wholly inside the solid (a disc, with the circle as a loop of its own) or wholly outside
  std::vector<int> discOf(nE, -1), discLoops;
  for (int k = 0; k < nE; ++k) {
    const int where = classifyPoint(A, S.c + S.a * ((ends[k].d - dot(S.a, S.c)) / aa)).where;
    if (where == 0) throw Unsupported("the cylinder's table: the centre of an end lies on the boundary of the solid");
    if (where > 0) { discOf[k] = rl.loops; discLoops.push_back(rl.loops); ++rl.loops; }
  }
  // the faces of the cylinder's part between the ends: a face of the infinite cylinder that has loops beyond an end and
  // loops (or the other end) on this side of it is cut by that end's circle - one such face per end that is a disc
  SurfaceFaces F2; std::vector<int> cutBy(nE, 0);
  for (const std::vector<int>& fl : SF.faceLoops) {
    std::vector<int> keep; for (int l : fl) if (in[l]) keep.push_back(newOf[l]);
    bool gone = false;
    for (int k = 0; k < nE && !gone; ++k) {
      int beyond = 0, here = 0; for (int l : fl) (onSide[k][l] < 0 ? beyond : here)++;
      if (beyond && here) { ++cutBy[k]; if (discOf[k] < 0) throw PatchArrangeError("a face of the cylinder crosses an end that lies outside the solid (internal error)"); keep.push_back(discOf[k]); }
      else if (beyond) gone = true;
    }
    if (gone) continue;
    F2.faceLoops.push_back(keep); ++F2.faces; F2.chi += 2 - (long long)keep.size();
  }
  for (int k = 0; k < nE; ++k) if (cutBy[k] != (discOf[k] >= 0 ? 1 : 0)) throw PatchArrangeError("an end's circle does not lie in exactly one face of the cylinder (internal error)");
  F2.loops = rl.loops; F2.planes = SF.planes;
  return surfaceBrep(A, sp.cads, side2, F2, side, rl, linkCap, freeLoops, discLoops);
}
}  // namespace nbrep_detail
inline CylinderBrep cylinderBelowBrep(const NurbsSolid& A, const Cylinder& S, const Q& h, int side) { return nbrep_detail::cutCylinderBrep(A, S, nullptr, &h, side); }
// A cylinder with two ends (as splitByCylinderSolid): side -1 the part of the solid inside it, +1 the rest. The same
// restriction at both ends. (A cylinder wholly inside the solid - a cavity - has no rim and is not handled here.)
inline CylinderBrep cylinderSolidBrep(const NurbsSolid& A, const CylinderSolid& B, int side) {
  if (!(B.h0 < B.h1)) throw BoolError("input", "cylinderSolidBrep: the heights are not in order");
  return nbrep_detail::cutCylinderBrep(A, B.cyl, &B.h0, &B.h1, side);
}

}  // namespace geonel::exact
