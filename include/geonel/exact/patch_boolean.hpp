// patch_boolean.hpp - the way from boolean() to the Booleans of whole free-form solids of any degree (M5; the NURBS
// side's nurbs_boolean.hpp, which works with proved boxes instead of algebraic numbers), and back.
//
// asNurbsSolid(MixedSolid): a solid whose faces are whole NURBS patches and flat caps - toMixed(NurbsSolid) as it came,
// nothing cut yet - read back as the NurbsSolid it is. Exact (the patches and the planes are copied; which side of which
// patch an edge is, is read from the names of the arcs). False for anything else: a face that is a piece of a patch, a
// face on a cylinder, a sphere, a cone or a torus, a planar face that is not bounded by sides of patches.
//
// toMixed(NurbsBoolean), toMixed(NurbsCsg): the results of the NURBS side's Booleans as MixedSolids.
// booleanFreeform: the way boolean() takes for solids made of whole NURBS solids when a patch has a higher degree, an
// operand came that way before, or the generic engine refuses. A result keeps what it is made of (the solids and the
// formula, MixedSolid::freeform); the next Boolean is the NURBS side's Boolean of all those solids at once.
#pragma once
#include "patch_solid.hpp"
#include "nurbs_csg.hpp"
#include "prism_boolean.hpp"

namespace geonel::exact {

inline bool asNurbsSolid(const MixedSolid& m, NurbsSolid& out) {
  using namespace nsolid_detail;
  out = NurbsSolid(); out.patches = m.patches; out.flip.assign(m.patches.size(), 0);
  if (m.patches.empty()) return false;
  std::vector<char> seen(m.patches.size(), 0);
  // the side of patch p that arc a is (-1: none, -2: more than one)
  auto sideOn = [&](int a, int p) { int k = -1; for (const MixedSolid::SurfRef& r : m.torics[a].through) if (r.kind == 7 && r.idx == p) k = k == -1 ? r.side : -2; return k; };
  for (const MFace& f : m.faces) {
    if (f.planar) continue;
    if (f.patch < 0 || f.patch >= (int)m.patches.size() || seen[f.patch] || f.loops.size() != 1) return false;
    seen[f.patch] = 1; out.flip[f.patch] = !f.outward;
    // the whole patch: its loop is its sides that are curves, each once
    const BezierPatch& bp = m.patches[f.patch]; int want = 0; for (int k = 0; k < 4; ++k) if (!isPoint(side(bp, k))) ++want;
    std::vector<char> used(4, 0);
    for (const HalfEdge& e : f.loops[0]) {
      if (e.kind != EKind::Toric || e.conic < 0 || e.conic >= (int)m.torics.size()) return false;
      // (a seam of the patch with itself gives two sides to one arc: the edge's own number among them is qsheet)
      std::vector<int> ks; for (const MixedSolid::SurfRef& r : m.torics[e.conic].through) if (r.kind == 7 && r.idx == f.patch) ks.push_back(r.side);
      if (ks.empty() || e.qsheet < 0 || e.qsheet >= (int)ks.size()) return false;
      const int k = ks[e.qsheet]; if (k < 0 || k > 3 || used[k]) return false;
      used[k] = 1;
    }
    if ((int)f.loops[0].size() != want) return false;
  }
  for (char s : seen) if (!s) return false;
  for (const MFace& f : m.faces) {
    if (!f.planar) continue;
    if (f.loops.size() != 1) return false;
    NurbsSolid::Cap c; c.n = f.pl.n; c.d = f.pl.d;
    for (const HalfEdge& e : f.loops[0]) {
      if (e.kind != EKind::Toric || e.conic < 0 || e.conic >= (int)m.torics.size()) return false;
      int p = -1, k = -1, n = 0;
      for (const MixedSolid::SurfRef& r : m.torics[e.conic].through) if (r.kind == 7) { p = r.idx; k = r.side; ++n; }
      if (n != 1 || sideOn(e.conic, p) != k) return false;  // (the edge of a cap is a side of exactly one patch)
      c.edges.push_back({p, k});
    }
    out.caps.push_back(std::move(c));
  }
  // the same solid again, by the NURBS side's own check
  const NTopo t = analyze(out);
  return t.closed && t.oriented;
}

// toMixed(NurbsBoolean): the result of the NURBS side's Boolean (faces of whole patches cut by proved curves) in the
// kernel's own form - faces on patches, bounded by named arcs that carry their parameters on every patch along them.
// The vertices and the arcs between two different surfaces are known only as far as the boxes of that computation
// prove them (the coordinates here are doubles): every vertex is marked `boxed`, and nothing exact may be asked of the
// solid - it is for analyze(), volume(), tessellate() and writeStep(). The topology (which face meets which along
// which edge) is the one the NURBS side proved; nothing is decided here by a tolerance: sides of patches are told
// apart by their exact control points, pieces of curves by their numbers.
inline MixedSolid toMixed(const NurbsBoolean& R, int sideSamples = 64) {
  using namespace nsolid_detail;
  MixedSolid m; const int n0 = (int)R.patches[0].size();
  for (int x = 0; x < 2; ++x) for (const BezierPatch& p : R.patches[x]) m.patches.push_back(p);
  std::vector<nbool_detail::DPatch> dp; for (const BezierPatch& p : m.patches) dp.push_back(nbool_detail::toD(p));
  auto pointOn = [&](int patch, const std::array<double, 2>& st) { double N[4], Ns[4], Nt[4]; nbool_detail::evalD(dp[patch], st[0], st[1], N, Ns, Nt); return std::array<double, 3>{N[0] / N[3], N[1] / N[3], N[2] / N[3]}; };
  // the sides of all patches, as curves: equal curves (either way round) get one number
  std::vector<std::vector<H4>> canon; std::vector<std::array<int, 4>> sideId(m.patches.size(), std::array<int, 4>{-1, -1, -1, -1});
  for (size_t i = 0; i < m.patches.size(); ++i) for (int k = 0; k < 4; ++k) {
    const std::vector<H4> c = side(m.patches[i], k); if (isPoint(c)) continue;
    for (size_t j = 0; j < canon.size() && sideId[i][k] < 0; ++j) if (sameCurve(c, canon[j]) || sameCurve(reversed(c), canon[j])) sideId[i][k] = (int)j;
    if (sideId[i][k] < 0) { sideId[i][k] = (int)canon.size(); canon.push_back(c); }
  }
  // the vertices, in the order in which the faces meet them (the numbers of the table are not dense)
  std::map<int, int> vid;
  auto vertexAt = [&](int v, const std::array<double, 3>& X) {
    auto it = vid.find(v); if (it != vid.end()) return it->second;
    MVertex mv; mv.boxed = true; for (int k = 0; k < 3; ++k) { mv.p[k] = X[k]; mv.c[k] = AlgReal(Q::fromDouble(X[k])); }
    m.verts.push_back(mv); vid.emplace(v, (int)m.verts.size() - 1); return (int)m.verts.size() - 1;
  };
  for (const TrimFace& tf : R.faces) {
    const int patch = (tf.solid ? n0 : 0) + tf.patch;
    if (tf.first.size() != tf.loop.size()) throw BoolError("internal", "toMixed(NurbsBoolean): a face without the starts of its items");
    for (size_t i = 0; i < tf.loop.size(); ++i) vertexAt(tf.loop[i].v0, pointOn(patch, tf.polygon[(size_t)tf.first[i]]));
  }
  // the arcs: a piece of a side of a patch (the same for the two faces along it), or a piece of a curve between the two solids
  std::map<std::array<int, 4>, int> arcOf;
  for (const TrimFace& tf : R.faces) {
    const int patch = (tf.solid ? n0 : 0) + tf.patch; const int nP = (int)tf.polygon.size(), nL = (int)tf.loop.size();
    const bool outward = !((bool)R.flip[tf.solid][tf.patch] != tf.flipped);
    MFace f; f.planar = false; f.patch = patch; f.outward = outward;
    std::vector<HalfEdge> loop;
    for (int i = 0; i < nL; ++i) {
      const TrimItem& it = tf.loop[(size_t)i];
      const int a = vid.at(it.v0), b = vid.at(it.v1);
      if (a == b) throw BoolError("unsupported", "toMixed(NurbsBoolean): an edge from a vertex to itself");
      // (a curve along a seam is one edge seen as a piece of a side from one solid and as a curve from the other: the two are not matched here yet)
      if (it.kind == 1 && it.alongSeam) throw BoolError("unsupported", "toMixed(NurbsBoolean): a curve along a seam of a solid");
      // the item's parameters on this patch, from its start to its end
      std::vector<std::array<double, 2>> st;
      if (it.kind == 0) {
        const std::array<double, 2> s0 = tf.polygon[(size_t)tf.first[i]], s1 = tf.polygon[(size_t)((tf.first[i] + 1) % nP)];
        for (int j = 0; j <= sideSamples; ++j) { const double w = (double)j / sideSamples; st.push_back({s0[0] + (s1[0] - s0[0]) * w, s0[1] + (s1[1] - s0[1]) * w}); }
      } else {
        const int e = i + 1 < nL ? tf.first[(size_t)i + 1] : nP + tf.first[0];
        for (int j = tf.first[i]; j <= e; ++j) st.push_back(tf.polygon[(size_t)(j % nP)]);
      }
      const std::array<int, 4> key = it.kind == 0 ? std::array<int, 4>{0, sideId[patch][it.side], std::min(a, b), std::max(a, b)} : std::array<int, 4>{1, it.a, it.b, it.curve};
      if (it.kind == 0 && key[1] < 0) throw BoolError("internal", "toMixed(NurbsBoolean): an edge along a side that is a point");
      if (a > b) std::reverse(st.begin(), st.end());  // (stored from the end with the smaller number)
      auto found = arcOf.find(key);
      if (found == arcOf.end()) {
        MixedSolid::ToricArc arc; arc.tor = -1;
        for (const auto& q : st) arc.pts.push_back(pointOn(patch, q));
        for (int k = 0; k < 3; ++k) { arc.pts.front()[k] = m.verts[std::min(a, b)].p[k]; arc.pts.back()[k] = m.verts[std::max(a, b)].p[k]; }
        { MVertex mv; mv.boxed = true; const auto& X = arc.pts[arc.pts.size() / 2]; for (int k = 0; k < 3; ++k) { mv.p[k] = X[k]; mv.c[k] = AlgReal(Q::fromDouble(X[k])); } m.verts.push_back(mv); arc.mid = (int)m.verts.size() - 1; }
        found = arcOf.emplace(key, (int)m.torics.size()).first; m.torics.push_back(std::move(arc));
      }
      MixedSolid::ToricArc& arc = m.torics[(size_t)found->second];
      if (st.size() != arc.pts.size()) throw BoolError("internal", "toMixed(NurbsBoolean): the two faces along an edge sample it differently");
      HalfEdge h; h.kind = EKind::Toric; h.conic = found->second; h.from = a; h.to = b; h.mid = arc.mid; h.qsheet = 0;
      for (const MixedSolid::OnPatch& o : arc.onPatch) if (o.patch == patch) ++h.qsheet;
      { MixedSolid::SurfRef r; r.kind = it.kind == 0 ? 7 : 6; r.idx = patch; r.side = it.kind == 0 ? it.side : -1; arc.through.push_back(r); }
      MixedSolid::OnPatch on; on.patch = patch; on.st = std::move(st); arc.onPatch.push_back(std::move(on));
      loop.push_back(h);
    }
    if (!outward) { std::reverse(loop.begin(), loop.end()); for (HalfEdge& h : loop) std::swap(h.from, h.to); }
    f.loops.push_back(std::move(loop)); m.faces.push_back(std::move(f));
  }
  return m;
}

// The same for the result of the NURBS side's Boolean of several solids (nurbs_csg.hpp: the way results are used again).
// An edge is named by its number in that table; its ends by theirs. An edge along a side of its patch (CsgFace::onSide)
// has only its start among the points: it is a straight segment in the parameters.
inline MixedSolid toMixed(const NurbsCsg& R, int sideSamples = 64) {
  MixedSolid m; std::vector<int> base;
  for (const auto& ps : R.patches) { base.push_back((int)m.patches.size()); for (const BezierPatch& p : ps) m.patches.push_back(p); }
  std::vector<nbool_detail::DPatch> dp; for (const BezierPatch& p : m.patches) dp.push_back(nbool_detail::toD(p));
  auto pointOn = [&](int patch, const std::array<double, 2>& st) { double N[4], Ns[4], Nt[4]; nbool_detail::evalD(dp[(size_t)patch], st[0], st[1], N, Ns, Nt); return std::array<double, 3>{N[0] / N[3], N[1] / N[3], N[2] / N[3]}; };
  std::map<int, int> vid;
  auto boxedVertex = [&](const std::array<double, 3>& X) { MVertex mv; mv.boxed = true; for (int k = 0; k < 3; ++k) { mv.p[k] = X[k]; mv.c[k] = AlgReal(Q::fromDouble(X[k])); } m.verts.push_back(mv); return (int)m.verts.size() - 1; };
  for (const CsgFace& cf : R.faces) {
    const int patch = base[(size_t)cf.solid] + cf.patch;
    if (cf.first.size() != cf.edges.size() || cf.ends.size() != cf.edges.size()) throw BoolError("internal", "toMixed(NurbsCsg): a face without the starts or the ends of its edges");
    for (size_t i = 0; i < cf.edges.size(); ++i) if (!vid.count(cf.ends[i][0])) vid.emplace(cf.ends[i][0], boxedVertex(pointOn(patch, cf.polygon[(size_t)cf.first[i]])));
  }
  std::map<int, int> arcOf;
  for (const CsgFace& cf : R.faces) {
    const int patch = base[(size_t)cf.solid] + cf.patch; const int nP = (int)cf.polygon.size(), nL = (int)cf.edges.size();
    const bool outward = !((bool)R.flip[(size_t)cf.solid][(size_t)cf.patch] != cf.flipped);
    MFace f; f.planar = false; f.patch = patch; f.outward = outward;
    std::vector<HalfEdge> loop;
    for (int i = 0; i < nL; ++i) {
      if (!vid.count(cf.ends[(size_t)i][1])) throw BoolError("internal", "toMixed(NurbsCsg): an edge ends in a vertex at which no edge starts");
      const int a = vid.at(cf.ends[(size_t)i][0]), b = vid.at(cf.ends[(size_t)i][1]);
      if (a == b) throw BoolError("unsupported", "toMixed(NurbsCsg): an edge from a vertex to itself");
      const int from = cf.first[(size_t)i], next = i + 1 < nL ? cf.first[(size_t)i + 1] : nP + cf.first[0];
      std::vector<std::array<double, 2>> st;
      if (cf.onSide.size() != cf.edges.size()) throw BoolError("internal", "toMixed(NurbsCsg): a face without the kinds of its edges");
      if (cf.onSide[(size_t)i]) {  // (a piece of a side of the patch: its start here, its end the next point - a straight segment in the parameters)
        const std::array<double, 2> s0 = cf.polygon[(size_t)from], s1 = cf.polygon[(size_t)((from + 1) % nP)];
        const bool straight = (s0[0] == s1[0] && (s0[0] == 0 || s0[0] == 1)) || (s0[1] == s1[1] && (s0[1] == 0 || s0[1] == 1));
        if (!straight) throw BoolError("internal", "toMixed(NurbsCsg): an edge along a side of its patch whose ends are not on one side");
        for (int j = 0; j <= sideSamples; ++j) { const double w = (double)j / sideSamples; st.push_back({s0[0] + (s1[0] - s0[0]) * w, s0[1] + (s1[1] - s0[1]) * w}); }
      } else for (int j = from; j <= next - (cf.tail.empty() ? 0 : cf.tail[(size_t)i]); ++j) st.push_back(cf.polygon[(size_t)(j % nP)]);  // (tail: points of a pole's side after the edge's end)
      if (a > b) std::reverse(st.begin(), st.end());  // (stored from the end with the smaller number)
      auto found = arcOf.find(cf.edges[(size_t)i]);
      if (found == arcOf.end()) {
        MixedSolid::ToricArc arc; arc.tor = -1;
        for (const auto& q : st) arc.pts.push_back(pointOn(patch, q));
        for (int k = 0; k < 3; ++k) { arc.pts.front()[k] = m.verts[(size_t)std::min(a, b)].p[k]; arc.pts.back()[k] = m.verts[(size_t)std::max(a, b)].p[k]; }
        arc.mid = boxedVertex(arc.pts[arc.pts.size() / 2]);
        found = arcOf.emplace(cf.edges[(size_t)i], (int)m.torics.size()).first; m.torics.push_back(std::move(arc));
      }
      MixedSolid::ToricArc& arc = m.torics[(size_t)found->second];
      if (st.size() != arc.pts.size()) throw BoolError("internal", "toMixed(NurbsCsg): the two faces along an edge sample it differently");
      HalfEdge h; h.kind = EKind::Toric; h.conic = found->second; h.from = a; h.to = b; h.mid = arc.mid; h.qsheet = 0;
      for (const MixedSolid::OnPatch& o : arc.onPatch) if (o.patch == patch) ++h.qsheet;
      { MixedSolid::SurfRef r; r.kind = 6; r.idx = patch; arc.through.push_back(r); }
      MixedSolid::OnPatch on; on.patch = patch; on.st = std::move(st); arc.onPatch.push_back(std::move(on));
      loop.push_back(h);
    }
    if (!outward) { std::reverse(loop.begin(), loop.end()); for (HalfEdge& h : loop) std::swap(h.from, h.to); }
    f.loops.push_back(std::move(loop)); m.faces.push_back(std::move(f));
  }
  return m;
}

// A solid with planar faces only (a box, a prism, a result of Booleans of such) as a NURBS solid of flat patches, so that
// it can be an operand of the NURBS side's Boolean. Exact: the corners are the solid's own rational vertices, and the
// points added are middles of edges and of triangles.
//   Every face a convex quadrilateral: one bilinear patch per face.
//   Otherwise: every face is cut into triangles (ears, by exact orientation tests) and every triangle into three
//   quadrilaterals around its middle - so that every edge is halved the same way from both sides, and no patch has a
//   side that is a point.
// A face with holes is first made one loop: each hole joined to the outline by a bridge walked there and back.
// False: an edge that is not a straight segment, a vertex that is not rational, more than maxFaces faces (the Boolean
// looks at every pair of patches).
inline bool nurbsSolidOfPlanar(const MixedSolid& m, NurbsSolid& out, size_t maxFaces = 64) {
  out = NurbsSolid();
  if (m.faces.empty() || m.faces.size() > maxFaces) return false;
  std::vector<std::vector<V3>> polys; std::vector<V3> normals;
  auto turn = [](const V3& n, const V3& a, const V3& b, const V3& c) { return dot(n, cross(b - a, c - b)).sign(); };
  auto same = [](const V3& a, const V3& b) { return a[0] == b[0] && a[1] == b[1] && a[2] == b[2]; };
  for (const MFace& f : m.faces) {
    if (!f.planar || f.loops.empty()) return false;
    std::vector<std::vector<V3>> loops;
    for (const auto& l : f.loops) {
      if (l.size() < 3) return false;
      std::vector<V3> P;
      for (const HalfEdge& e : l) {
        if (e.kind != EKind::Line || e.from < 0 || e.from >= (int)m.verts.size()) return false;
        const MVertex& v = m.verts[(size_t)e.from]; if (v.boxed || !v.c[0].isRational() || !v.c[1].isRational() || !v.c[2].isRational()) return false;
        P.push_back(V3(v.c[0].lo(), v.c[1].lo(), v.c[2].lo()));
      }
      loops.push_back(std::move(P));
    }
    // A face with holes: every hole is joined to the outline by a bridge - a segment from a corner of the hole to a
    // corner of the outline that meets no edge - walked there and back, so that one loop remains (exact tests only).
    const V3& n = f.pl.n; std::vector<V3> P = loops[0];
    auto areaSign = [&](const std::vector<V3>& L) { V3 ar(Q(0), Q(0), Q(0)); for (size_t k = 1; k + 1 < L.size(); ++k) ar = ar + cross(L[k] - L[0], L[k + 1] - L[0]); return dot(n, ar).sign(); };
    const int dir = areaSign(P); if (dir == 0) return false;
    auto onSeg = [&](const V3& p, const V3& q, const V3& r) { return turn(n, p, q, r) == 0 && isZero(cross(q - p, r - p)) && dot(r - p, r - q).sign() <= 0; };  // r on the closed segment p q
    auto blocked = [&](const V3& p, const V3& q, const std::vector<V3>& L) {
      for (size_t k = 0; k < L.size(); ++k) {
        const V3& r = L[k]; const V3& t = L[(k + 1) % L.size()];
        if (!same(r, p) && !same(r, q) && onSeg(p, q, r)) return true;
        if (onSeg(r, t, p) && !same(r, p) && !same(t, p)) return true;
        if (onSeg(r, t, q) && !same(r, q) && !same(t, q)) return true;
        if (same(r, p) || same(r, q) || same(t, p) || same(t, q)) continue;
        const int o1 = turn(n, p, q, r) , o2 = turn(n, p, q, t), o3 = turn(n, r, t, p), o4 = turn(n, r, t, q);
        // (turn(x, y, z) is the side of z of the line x y)
        if (o1 * o2 < 0 && o3 * o4 < 0) return true;
      }
      return false;
    };
    for (size_t h = 1; h < loops.size(); ++h) {
      std::vector<V3> H = loops[h]; if (areaSign(H) == dir) std::reverse(H.begin(), H.end());
      bool joined = false;
      // (the bridge leaves each of its two corners into the face: between the two edges at that corner - a corner of
      // the outline that already carries a bridge is there twice, and only one of the two takes this one)
      auto into = [&](const std::vector<V3>& L, size_t i, const V3& x) {
        const size_t k = L.size(); const V3& u = L[(i + k - 1) % k]; const V3& v = L[i]; const V3& w = L[(i + 1) % k];
        const int c = turn(n, u, v, w) * dir, a1 = turn(n, v, w, x) * dir, a2 = turn(n, u, v, x) * dir;
        return c > 0 ? (a1 > 0 && a2 > 0) : !(a1 <= 0 && a2 <= 0);
      };
      for (size_t j = 0; j < H.size() && !joined; ++j) for (size_t i = 0; i < P.size() && !joined; ++i) {
        if (!into(P, i, H[j]) || !into(H, j, P[i])) continue;
        bool bad = blocked(H[j], P[i], P); for (size_t g = h; g < loops.size() && !bad; ++g) bad = blocked(H[j], P[i], g == h ? H : loops[g]);
        if (bad) continue;
        std::vector<V3> M(P.begin(), P.begin() + (long long)i + 1);
        for (size_t k = 0; k <= H.size(); ++k) M.push_back(H[(j + k) % H.size()]);
        M.insert(M.end(), P.begin() + (long long)i, P.end());
        P = std::move(M); joined = true;
      }
      if (!joined) return false;
    }
    polys.push_back(std::move(P)); normals.push_back(n);
  }
  auto quad = [&](const V3& n, const V3& a, const V3& b, const V3& c, const V3& d) {  // a, b, c, d in order around the patch
    BezierPatch bp; bp.du = bp.dv = 1; bp.u0 = bp.v0 = Q(0); bp.u1 = bp.v1 = Q(1);
    bp.h = {toH(a, Q(1)), toH(d, Q(1)), toH(b, Q(1)), toH(c, Q(1))};  // h[i * 2 + j]: (0,0) a, (0,1) d, (1,0) b, (1,1) c
    out.patches.push_back(bp); out.flip.push_back(dot(n, cross(b - a, d - a)).sign() < 0);
  };
  bool allQuads = true;
  for (size_t i = 0; i < polys.size() && allQuads; ++i) {
    const auto& P = polys[i]; if (P.size() != 4) { allQuads = false; break; }
    const int s0 = turn(normals[i], P[0], P[1], P[2]);
    if (s0 == 0) allQuads = false;
    for (int k = 1; k < 4 && allQuads; ++k) if (turn(normals[i], P[(size_t)k], P[(size_t)(k + 1) % 4], P[(size_t)(k + 2) % 4]) != s0) allQuads = false;
  }
  if (allQuads) for (size_t i = 0; i < polys.size(); ++i) quad(normals[i], polys[i][0], polys[i][1], polys[i][2], polys[i][3]);
  else for (size_t i = 0; i < polys.size(); ++i) {
    std::vector<V3> P = polys[i]; const V3& n = normals[i];
    // the direction of the loop: the sign of twice its area along n
    V3 area(Q(0), Q(0), Q(0)); for (size_t k = 1; k + 1 < P.size(); ++k) area = area + cross(P[k] - P[0], P[k + 1] - P[0]);
    const int dir = dot(n, area).sign(); if (dir == 0) return false;
    const Q half(BigInt(1), BigInt(2)), third(BigInt(1), BigInt(3));
    auto triangle = [&](const V3& a, const V3& b, const V3& c) {
      const V3 g = (a + b + c) * third, ab = (a + b) * half, bc = (b + c) * half, ca = (c + a) * half;
      quad(n, a, ab, g, ca); quad(n, b, bc, g, ab); quad(n, c, ca, g, bc);
    };
    while (P.size() > 3) {
      bool cut = false; const size_t k = P.size();
      for (size_t j = 0; j < k && !cut; ++j) {
        const V3& a = P[(j + k - 1) % k]; const V3& b = P[j]; const V3& c = P[(j + 1) % k];
        if (same(a, c)) {  // (a bridge walked out and straight back, nothing left beside it: it is dropped)
          const size_t j1 = (j + 1) % k; if (j1 > j) { P.erase(P.begin() + (long long)j1); P.erase(P.begin() + (long long)j); } else { P.erase(P.begin() + (long long)j); P.erase(P.begin() + (long long)j1); }
          cut = true; break;
        }
        if (turn(n, a, b, c) != dir) continue;  // (not a corner that sticks out)
        bool empty = true;  // no other corner in the closed triangle
        for (size_t q = 0; q < k && empty; ++q) {
          if (q == j || q == (j + k - 1) % k || q == (j + 1) % k) continue;
          if (same(P[q], a) || same(P[q], b) || same(P[q], c)) continue;  // (the other walk over a bridge: the same corner)
          const int s1 = turn(n, a, b, P[q]) * dir, s2 = turn(n, b, c, P[q]) * dir, s3 = turn(n, c, a, P[q]) * dir;
          // (turn(x, y, p) is the side of p of the line x y, up to a positive factor: cross(y - x, p - y))
          if (s1 >= 0 && s2 >= 0 && s3 >= 0) empty = false;
        }
        if (!empty) continue;
        triangle(a, b, c); P.erase(P.begin() + (long long)j); cut = true;
      }
      if (!cut) break;  // (no ear left - corners in a row, bridges: the rest is cut along diagonals, below)
    }
    // What the ears leave: cut in two along a diagonal - two corners that see each other (the segment leaves each of
    // them into the polygon and meets no edge) - and each part again, down to triangles.
    auto onSeg2 = [&](const V3& p, const V3& q, const V3& r) { return isZero(cross(q - p, r - p)) && dot(r - p, r - q).sign() <= 0; };
    auto blocked2 = [&](const V3& p, const V3& q, const std::vector<V3>& L) {
      for (size_t k = 0; k < L.size(); ++k) {
        const V3& r = L[k]; const V3& t = L[(k + 1) % L.size()];
        if (!same(r, p) && !same(r, q) && onSeg2(p, q, r)) return true;
        if (onSeg2(r, t, p) && !same(r, p) && !same(t, p)) return true;
        if (onSeg2(r, t, q) && !same(r, q) && !same(t, q)) return true;
        if (same(r, p) || same(r, q) || same(t, p) || same(t, q)) continue;
        if (turn(n, p, q, r) * turn(n, p, q, t) < 0 && turn(n, r, t, p) * turn(n, r, t, q) < 0) return true;
      }
      return false;
    };
    std::function<bool(const std::vector<V3>&, int)> split = [&](const std::vector<V3>& L, int depth) -> bool {
      const size_t k = L.size();
      if (k < 3 || depth > 4096) return false;
      if (k == 3) { if (turn(n, L[0], L[1], L[2]) != dir) return false; triangle(L[0], L[1], L[2]); return true; }
      auto inCone = [&](size_t i, const V3& x) {
        const V3& u = L[(i + k - 1) % k]; const V3& v = L[i]; const V3& w = L[(i + 1) % k];
        const int c = turn(n, u, v, w) * dir, a1 = turn(n, v, w, x) * dir, a2 = turn(n, u, v, x) * dir;
        return c > 0 ? (a1 > 0 && a2 > 0) : !(a1 <= 0 && a2 <= 0);
      };
      for (size_t i = 0; i < k; ++i) for (size_t j = i + 2; j < k; ++j) {
        if (i == 0 && j == k - 1) continue;
        if (same(L[i], L[j]) || !inCone(i, L[j]) || !inCone(j, L[i]) || blocked2(L[i], L[j], L)) continue;
        std::vector<V3> A(L.begin() + (long long)i, L.begin() + (long long)j + 1), B(L.begin() + (long long)j, L.end()); B.insert(B.end(), L.begin(), L.begin() + (long long)i + 1);
        // (a part that is three corners in a row is no triangle: such a diagonal is not taken)
        if ((A.size() == 3 && turn(n, A[0], A[1], A[2]) != dir) || (B.size() == 3 && turn(n, B[0], B[1], B[2]) != dir)) continue;
        return split(A, depth + 1) && split(B, depth + 1);
      }
      return false;
    };
    if (P.size() >= 3 && !split(P, 0)) return false;
  }
  const NTopo t = analyze(out);
  return t.closed && t.oriented;
}

// The kernel's own round primitives - a ball, a cylinder or a cone between planes at right angles to its axis, a ring - as
// NURBS solids (rational quadratic patches: the same point sets, exactly), so that they can be operands of the NURBS
// side's Boolean. Only as they come from toMixed(BallSolid / CylinderSolid / TorusSolid), nothing cut yet, and only
// where rational control points exist: a rational radius, an axis of rational length with a rational unit vector at
// right angles to it (any axis along a coordinate axis); for a cone a rational slope. False otherwise.
// How far two volumes of one solid, computed two ways in doubles, may be apart: abs times the volume when that is 1 and
// more, as it was - below that it was abs whatever the volume (nothing at all for a part of a few millimetres in a
// file in metres: most real parts), and is now no more than rel times the volume either. (tests_scale,
// docs/DECISIONS.md 2026-12-08.)
namespace detail { inline double twoVolumesBound(double v, double abs, double rel) { v = std::fabs(v); return std::min(abs * std::max(1.0, v), rel * v); } }
namespace patch_detail {
inline NurbsCurve circleCurve(const V3& c, const V3& e1, const V3& e2, const Q& r) {  // e1, e2: unit vectors at right angles
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w, k;
  for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * Q(X[i])) + e2 * (r * Q(Y[i]))); w.push_back(Q(W[i])); }
  for (long long v : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(Q(v));
  return NurbsCurve::make(2, k, p, w);
}
inline NurbsCurve halfCircleCurve(const V3& c, const V3& ex, const V3& ez, const Q& r) {  // from c - r ez over c + r ex to c + r ez
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w, k;
  for (int i = 0; i < 5; ++i) { p.push_back(c + ex * (r * Q(X[i])) + ez * (r * Q(Z[i]))); w.push_back(Q(W[i])); }
  for (long long v : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(Q(v));
  return NurbsCurve::make(2, k, p, w);
}
// a rational unit vector at right angles to the unit vector a (the part of a coordinate direction across a, if its length is rational)
inline bool unitAcross(const V3& a, V3& e) {
  for (int b = 0; b < 3; ++b) {
    V3 v(Q(0), Q(0), Q(0)); v[b] = Q(1); v = v - a * a[b];
    const Q n2 = dot(v, v); Q l; if (n2.sign() > 0 && rationalSqrt(n2, l)) { e = v * (Q(1) / l); return true; }
  }
  // Any unit vector with rational components: the rotation that turns a coordinate axis e_k into it by the shortest
  // way is the quaternion (1 + a_k, e_k x a) - rational - and the image of the next axis under it is a rational unit
  // vector across a. (In the coordinates (i, j, k) cyclic: w = 1 + a_k, x = -a_j, y = a_i;
  // e = (w^2 + x^2 - y^2, 2 x y, -2 w y) / (w^2 + x^2 + y^2).)
  if (dot(a, a) == Q(1)) for (int k = 0; k < 3; ++k) {
    const int i = (k + 1) % 3, j = (k + 2) % 3; const Q w = Q(1) + a[k], x = Q(0) - a[j], y = a[i]; if (w.sign() == 0) continue;
    const Q n2 = w * w + x * x + y * y; V3 v(Q(0), Q(0), Q(0));
    v[i] = (w * w + x * x - y * y) / n2; v[j] = Q(2) * x * y / n2; v[k] = Q(-2) * w * y / n2;
    if (dot(v, a).sign() == 0 && dot(v, v) == Q(1)) { e = v; return true; }
  }
  return false;
}
// Where the seams and the poles of a ball, a cylinder, a cone or a ring are put is free: the solid is the same set
// whichever way its patches are laid on it. They are put where nothing else is likely to be - turned by rational
// rotations with nothing round about them - so that a box along the axes, or a plane through the middle, does not run
// along a seam or through a pole (positions the way through boxes refuses). Exact: the frames stay rational and
// orthonormal.
inline V3 turnedAbout(const V3& e1, const V3& e2) {  // e1 turned towards e2 (unit vectors at right angles) by the angle with tan(angle / 2) = 2/7
  const Q t(BigInt(2), BigInt(7)), d = Q(1) + t * t; return e1 * ((Q(1) - t * t) / d) + e2 * (Q(2) * t / d);
}
inline void genericFrame(V3& ex, V3& ez) {  // two unit vectors at right angles: the images of the x and the z axis under the rotation of the quaternion (1, 1/3, 1/5, 1/7)
  const Q w(1), x(BigInt(1), BigInt(3)), y(BigInt(1), BigInt(5)), z(BigInt(1), BigInt(7)), n2 = w * w + x * x + y * y + z * z;
  ex = V3((w * w + x * x - y * y - z * z) / n2, Q(2) * (x * y + w * z) / n2, Q(2) * (x * z - w * y) / n2);
  ez = V3(Q(2) * (x * z + w * y) / n2, Q(2) * (y * z - w * x) / n2, (w * w - x * x - y * y + z * z) / n2);
}
}  // namespace patch_detail

inline bool nurbsSolidOfPrimitive(const MixedSolid& m, NurbsSolid& out) {
  using namespace patch_detail;
  out = NurbsSolid();
  for (const MVertex& v : m.verts) if (v.boxed) return false;
  bool made = false;
  try {
    if (m.faces.size() == 1 && !m.faces[0].planar && m.faces[0].loops.empty() && m.faces[0].outward && m.faces[0].sph >= 0 && m.faces[0].sph < (int)m.sphs.size()) {
      const Sphere& s = m.sphs[(size_t)m.faces[0].sph]; Q r; if (!rationalSqrt(s.r2, r)) return false;
      V3 ex(Q(1), Q(0), Q(0)), ez(Q(0), Q(0), Q(1)); genericFrame(ex, ez);
      out = solidOfRevolution(halfCircleCurve(s.c, ex, ez, r), s.c, ez); made = true;
    } else if (m.faces.size() == 1 && !m.faces[0].planar && m.faces[0].loops.empty() && m.faces[0].outward && m.faces[0].tor >= 0 && m.faces[0].tor < (int)m.tori.size()) {
      const Torus& t = m.tori[(size_t)m.faces[0].tor]; Q len; if (!rationalSqrt(dot(t.a, t.a), len)) return false;
      const V3 ah = t.a * (Q(1) / len); V3 e1; if (!unitAcross(ah, e1)) return false;
      e1 = turnedAbout(e1, cross(ah, e1));
      out = solidOfRevolution(circleCurve(t.c + e1 * t.R, e1, ah, t.r), t.c, ah); made = true;
    } else if ((m.faces.size() == 2 || m.faces.size() == 3) && !m.cones.empty()) {
      // a cone between two planes at right angles to its axis, or from its apex to one: a straight profile turned around the axis
      const MFace* side = nullptr; std::vector<const MFace*> caps;
      for (const MFace& f : m.faces) {
        if (f.planar) { if (f.loops.size() != 1 || f.loops[0].size() != 1 || f.loops[0][0].kind != EKind::Closed) return false; caps.push_back(&f); }
        else { if (side || f.cone < 0 || f.cone >= (int)m.cones.size() || !f.outward) return false; for (const auto& l : f.loops) if (l.size() != 1 || l[0].kind != EKind::Closed) return false; side = &f; }
      }
      if (!side || caps.empty() || side->loops.size() != caps.size()) return false;
      const Cone& co = m.cones[(size_t)side->cone]; Q len, slope; if (!rationalSqrt(dot(co.a, co.a), len) || !rationalSqrt(co.k, slope)) return false;
      const V3 ah = co.a * (Q(1) / len); V3 e1; if (!unitAcross(ah, e1)) return false;
      e1 = turnedAbout(e1, cross(ah, e1));
      std::vector<Q> ts;
      for (const MFace* c : caps) { const Q na = dot(c->pl.n, co.a); if (na.sign() == 0 || !isZero(cross(c->pl.n, co.a))) return false; ts.push_back((c->pl.d - dot(c->pl.n, co.v)) / na); }
      if (ts.size() == 1) ts.insert(ts.begin(), Q(0));  // (from the apex)
      if (ts[1] < ts[0]) std::swap(ts[0], ts[1]);
      if (ts[0].sign() < 0 || !(ts[0] < ts[1])) return false;
      std::vector<V3> prof; for (const Q& t : ts) { const Q h = t * len; prof.push_back(co.v + ah * h + e1 * (slope * h)); }  // (radius = sqrt(k) * height)
      std::vector<Q> kn{Q(0), Q(0), Q(1), Q(1)};
      out = solidOfRevolution(NurbsCurve::make(1, kn, prof), co.v, ah); made = true;
    } else if (m.faces.size() == 3) {
      const MFace* side = nullptr; std::vector<const MFace*> caps;
      for (const MFace& f : m.faces) {
        if (f.planar) { if (f.loops.size() != 1 || f.loops[0].size() != 1 || f.loops[0][0].kind != EKind::Closed) return false; caps.push_back(&f); }
        else { if (side || f.cyl < 0 || f.cyl >= (int)m.cyls.size() || !f.outward || f.loops.size() != 2 || f.loops[0].size() != 1 || f.loops[1].size() != 1 || f.loops[0][0].kind != EKind::Closed || f.loops[1][0].kind != EKind::Closed) return false; side = &f; }
      }
      if (!side || caps.size() != 2) return false;
      const Cylinder& cy = m.cyls[(size_t)side->cyl]; Q len, r; if (!rationalSqrt(dot(cy.a, cy.a), len) || !rationalSqrt(cy.r2, r)) return false;
      const V3 ah = cy.a * (Q(1) / len); V3 e1; if (!unitAcross(ah, e1)) return false;
      e1 = turnedAbout(e1, cross(ah, e1));
      Q t[2];
      for (int i = 0; i < 2; ++i) {
        const Plane& pl = caps[(size_t)i]->pl; const Q na = dot(pl.n, cy.a);
        if (na.sign() == 0 || !isZero(cross(pl.n, cy.a))) return false;  // (the ends are at right angles to the axis)
        t[i] = (pl.d - dot(pl.n, cy.c)) / na;
      }
      if (t[1] < t[0]) std::swap(t[0], t[1]);
      if (!(t[0] < t[1])) return false;
      out = extrusionSolid(circleCurve(cy.c + cy.a * t[0], e1, cross(ah, e1), r), cy.a * (t[1] - t[0])); made = true;
    }
  } catch (const BoolError&) { return false; }
  if (!made) return false;
  const NTopo tp = analyze(out); if (!tp.closed || !tp.oriented) return false;
  // (the same solid: a net in doubles against a wrong frame or a wrong end)
  const double v0 = volume(m), v1 = volume(toMixed(out));
  return std::fabs(v0 - v1) <= detail::twoVolumesBound(v0, 1e-9, 1e-6);
}

// What a solid is made of, for the NURBS side's Boolean: what it carries (MixedSolid::freeform), or - a whole NURBS
// solid, a solid with planar faces only, a ball, a cylinder, a cone or a ring as it was made - itself. False: none of
// these (a solid with faces on the kernel's own curved surfaces that was cut and carries nothing).
inline bool freeformExprOf(const MixedSolid& m, NurbsExpr& e) {
  if (m.freeform) { e = *m.freeform; return true; }
  // (itself first, as one solid: a solid with planar faces only is one whatever Booleans made it)
  NurbsSolid s; if (asNurbsSolid(m, s) || nurbsSolidOfPlanar(m, s) || nurbsSolidOfPrimitive(m, s)) { e = exprOf(s); return true; }
  // (a result that kept its recipe instead - boolean() between solids on the kernel's own surfaces: the form is made now)
  if (m.recipe && !hasBoxedVertices(m)) {
    NurbsExpr a, b;
    if (freeformExprOf(m.recipe->a, a) && freeformExprOf(m.recipe->b, b) && a.solids.size() + b.solids.size() <= 30) { e = combine(a, b, m.recipe->op); return true; }
  }
  return false;
}
// The Boolean of two solids made of whole NURBS solids, by the NURBS side's Boolean of all those solids at once
// (nurbs_csg.hpp): any degree, and results as operands. False: an operand is not such a solid. The result is checked
// against the table it was made from (closed, shells, genus; the volume roughly), and keeps what it is made of.
inline bool booleanFreeform(const MixedSolid& A, const MixedSolid& B, Op op, MixedSolid& out) {
  NurbsExpr a, b; if (!freeformExprOf(A, a) || !freeformExprOf(B, b)) return false;
  const std::shared_ptr<const NurbsExpr> e = std::make_shared<const NurbsExpr>(combine(a, b, op));
  if (e->solids.size() > 30) throw BoolError("unsupported", "a Boolean of more than 30 free-form solids at once");
  NurbsCsg R;
  try { R = evaluate(*e); } catch (const ncut_detail::Unsupported& x) { throw BoolError("unsupported", x.what()); }
  if (!R.closed) throw BoolError("verify", "the Boolean of free-form solids did not close (internal error)");
  out = toMixed(R); out.freeform = e;
  if (out.faces.empty()) return true;
  // (the two volumes are two numerical integrations over the same faces - the table's over polygons in the parameters,
  // this one along the arcs: they differ by about 1e-6 of the solid's size. A net for a face left out or turned over.)
  const MTopo t = analyze(out); const double v = volume(out);
  if (!t.closed || t.S != R.S || t.genus != R.genus || std::fabs(v - R.volume) > detail::twoVolumesBound(R.volume, 1e-4, 1e-3))
    throw BoolError("verify", "the result of the Boolean of free-form solids does not agree with its table (internal error)");
  return true;
}
// a result of the generic engine from two such operands: it is made of the same solids
inline void tagFreeform(const MixedSolid& A, const MixedSolid& B, Op op, MixedSolid& r) {
  NurbsExpr a, b; if (!freeformExprOf(A, a) || !freeformExprOf(B, b)) return;
  if (a.solids.size() + b.solids.size() > 30) return;
  r.freeform = std::make_shared<const NurbsExpr>(combine(a, b, op));
}
// boolean() takes these ways wherever this header is included
inline const bool g_freeformBooleanSet = (freeformBoolean() = &booleanFreeform, freeformTag() = &tagFreeform, true);
inline const bool g_prismBooleanSet = (prismBooleanWay() = &prismBoolean, true);

}  // namespace geonel::exact
