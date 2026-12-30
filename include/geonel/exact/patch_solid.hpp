// patch_solid.hpp - solids bounded by NURBS patches in the kernel's own representation (M5, the first step of the
// connection; docs/M5_NURBS.md, "汎用エンジンの側からの答え", order 1).
//
// toMixed(NurbsSolid): every patch becomes a face on that patch (MFace::patch), every cap a planar face. The edges are
// named arcs (EKind::Toric, MixedSolid::ToricArc with tor = -1): each stands for one side of a patch - a rational Bezier
// curve - and names the sides it is (SurfRef kind 7) and, for a cap, the cap's plane (kind 0). The vertices are the
// corners of the patches (rational points). Nothing is cut here: this is the form in which results of cuts will be
// handed back (faces on a patch bounded by arcs inside the patch), so that analyze(), volume(), tessellate() and - later -
// the Booleans read one representation.
#pragma once
#include "mixed.hpp"
#include "nurbs_solid.hpp"

namespace geonel::exact {

namespace patch_detail {
// the parameters on the patch of the point at w (0..1) along side k, run in the side's own direction (nurbs_solid.hpp)
inline std::array<double, 2> sideParam(int k, double w) {
  return k == 0 ? std::array<double, 2>{w, 0} : k == 1 ? std::array<double, 2>{1, w} : k == 2 ? std::array<double, 2>{1 - w, 1} : std::array<double, 2>{0, 1 - w};
}
inline int vertexId(MixedSolid& m, std::map<V3, int, V3Less>& ids, const V3& x) {
  auto it = ids.find(x); if (it != ids.end()) return it->second;
  MVertex v; for (int k = 0; k < 3; ++k) { v.c[k] = AlgReal(x[k]); v.p[k] = x[k].toDouble(); }
  m.verts.push_back(v); ids.emplace(x, (int)m.verts.size() - 1); return (int)m.verts.size() - 1;
}
// the point of a rational Bezier curve at a rational parameter
inline V3 curvePoint(std::vector<H4> c, const Q& u) {
  for (size_t lvl = c.size() - 1; lvl >= 1; --lvl) for (size_t i = 0; i < lvl; ++i) for (int k = 0; k < 4; ++k) c[i][k] = c[i][k] * (Q(1) - u) + c[i + 1][k] * u;
  return fromH(c[0]);
}
}  // namespace patch_detail

// samples: the number of chords per arc (a power of two, so that every other point is the next coarser sampling).
// Refused (BoolError "unsupported"): a side of a patch that closes on itself (both ends in one point, the side not a point).
inline MixedSolid toMixed(const NurbsSolid& s, int samples = 64) {
  using namespace nsolid_detail; using namespace patch_detail;
  { const NTopo t = analyze(s); if (!t.closed || !t.oriented) throw BoolError("input", "NURBS solid: not closed, or not oriented"); }
  MixedSolid m; m.patches = s.patches;
  std::vector<Edge> es = edgesOf(s); const int nE = (int)es.size();
  std::map<V3, int, V3Less> ids;
  // classes of edges that are one curve: arcOf[i] = the arc, sameDir[i] = edge i runs like the arc's stored direction
  std::vector<int> arcOf(nE, -1); std::vector<char> sameDir(nE, 1); std::vector<int> nth(nE, 0);
  for (int i = 0; i < nE; ++i) {
    if (es[i].point || arcOf[i] >= 0) continue;
    const int a = vertexId(m, ids, fromH(es[i].c.front())), b = vertexId(m, ids, fromH(es[i].c.back()));
    if (a == b) throw BoolError("unsupported", "NURBS solid: a side of a patch that closes on itself");
    // the stored direction: from the vertex with the smaller number
    const std::vector<H4> c = a < b ? es[i].c : reversed(es[i].c);
    MixedSolid::ToricArc arc; arc.tor = -1; arc.mid = vertexId(m, ids, curvePoint(c, Q(BigInt(1), BigInt(2))));
    if (arc.mid == a || arc.mid == b) throw BoolError("unsupported", "NURBS solid: a side of a patch that runs through its own end");
    std::vector<double> us;
    for (int j = 0; j <= samples; ++j) { const double u = (double)j / samples; D3 X, dX; curveAt(c, u, X, dX); arc.pts.push_back({X.x, X.y, X.z}); us.push_back(u); }
    for (int k = 0; k < 3; ++k) { arc.pts.front()[k] = m.verts[std::min(a, b)].p[k]; arc.pts.back()[k] = m.verts[std::max(a, b)].p[k]; }
    const int id = (int)m.torics.size();
    for (int j = i; j < nE; ++j) {
      if (es[j].point || arcOf[j] >= 0) continue;
      const bool same = sameCurve(es[j].c, c), opp = !same && sameCurve(reversed(es[j].c), c);
      if (!same && !opp) continue;
      arcOf[j] = id; sameDir[j] = same;
      MixedSolid::SurfRef r; r.kind = 7; r.idx = es[j].patch; r.side = es[j].side; arc.through.push_back(r);
      for (const MixedSolid::OnPatch& o : arc.onPatch) if (o.patch == es[j].patch) ++nth[j];  // (a seam: the second side of the same patch)
      // edge j is side `side` of its patch, reversed when the patch is flipped; the arc runs along edge j or against it
      const bool flipped = (size_t)es[j].patch < s.flip.size() && s.flip[es[j].patch];
      MixedSolid::OnPatch on; on.patch = es[j].patch;
      for (double u : us) { const double alongEdge = same ? u : 1 - u; on.st.push_back(sideParam(es[j].side, flipped ? 1 - alongEdge : alongEdge)); }
      { const Q h(BigInt(1), BigInt(2)); const int k = es[j].side;  // the inner vertex: the middle of the side, on every patch along it
        MixedSolid::VertOnPatch vp; vp.vert = arc.mid; vp.patch = es[j].patch;
        vp.st = {AlgReal(k == 0 || k == 2 ? h : k == 1 ? Q(1) : Q(0)), AlgReal(k == 1 || k == 3 ? h : k == 2 ? Q(1) : Q(0))}; m.onPatchVerts.push_back(vp); }
      arc.onPatch.push_back(std::move(on));
    }
    m.torics.push_back(std::move(arc));
  }
  auto half = [&](int i, bool against) {
    HalfEdge e; e.kind = EKind::Toric; e.conic = arcOf[i]; e.mid = m.torics[arcOf[i]].mid; e.qsheet = nth[i];
    e.from = vertexId(m, ids, fromH(es[i].c.front())); e.to = vertexId(m, ids, fromH(es[i].c.back()));
    if (against) std::swap(e.from, e.to);
    return e;
  };
  // the corners of every patch, with their parameters there (a corner that is a pole is the point of a whole side: not listed)
  for (size_t p = 0; p < s.patches.size(); ++p) for (int cs = 0; cs < 2; ++cs) for (int ct = 0; ct < 2; ++ct) {
    const int sideS = cs ? 1 : 3, sideT = ct ? 2 : 0;  // the two sides through the corner
    if (isPoint(side(s.patches[p], sideS)) || isPoint(side(s.patches[p], sideT))) continue;
    MixedSolid::VertOnPatch vp; vp.patch = (int)p; vp.st = {AlgReal(Q(cs)), AlgReal(Q(ct))};
    vp.vert = vertexId(m, ids, s.patches[p].eval(Q(cs), Q(ct))); m.onPatchVerts.push_back(vp);
  }
  for (size_t p = 0; p < s.patches.size(); ++p) {
    const bool flipped = p < s.flip.size() && s.flip[p];
    MFace f; f.planar = false; f.patch = (int)p; f.outward = !flipped;
    std::vector<HalfEdge> loop;
    // (the sides in the order in which the outward boundary runs: 0, 1, 2, 3 - or, on a flipped patch, backwards, each reversed)
    for (int q = 0; q < 4; ++q) { const int k = flipped ? 3 - q : q; const int i = 4 * (int)p + k; if (!es[i].point) loop.push_back(half(i, false)); }
    if (loop.empty()) throw BoolError("input", "NURBS solid: a patch without a boundary");
    f.loops.push_back(std::move(loop)); m.faces.push_back(std::move(f));
  }
  for (const NurbsSolid::Cap& c : s.caps) {
    MFace f; f.planar = true; f.pl = Plane{c.n, c.d};
    std::vector<HalfEdge> loop;
    for (auto [p, k] : c.edges) {
      const int i = 4 * p + k; if (es[i].point) continue;
      MixedSolid::SurfRef r; r.kind = 0; r.pl = f.pl; m.torics[arcOf[i]].through.push_back(r);
      loop.push_back(half(i, true));
    }
    f.loops.push_back(std::move(loop)); m.faces.push_back(std::move(f));
  }
  return m;
}

}  // namespace geonel::exact
