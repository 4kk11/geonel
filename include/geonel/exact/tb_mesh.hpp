// tb_mesh.hpp — a triangle mesh of a B-rep of trimmed faces (tb.hpp), for the display. Doubles throughout: nothing
// here decides anything about the solid (docs/DESIGN.md, "表示のメッシュ（tb_mesh.hpp）").
//
// A face is a region of its surface, so it is meshed where it is given - in the parameters of each patch:
//   edges     every edge of the solid is sampled once (its proved arcs made dense: no step longer than 1/n in any of the
//             four parameters of its two patches) and its points are numbered once. The two faces of the edge use the
//             same points, each with its own parameters - so the mesh has no gap along an edge. The two halves of a
//             tangent edge (tb_tangent.hpp) are one curve sampled twice: the points of both are put in one order along
//             it, and each half gets the parameters of the other's points on its own surface (a Newton step). Points
//             of the two halves in one place (their starts when they are closed, and where both cross a side of a
//             patch of the surface they share) are one point of the mesh.
//   borders   the sides of the patches are sampled at k/n; the points of a side that two patches share (a seam) are
//             numbered once, and so are the points of a side that is one point (a pole).
//   regions   on each patch, the part of the face is bounded by the arcs of its edges there (run so that the face is
//             on the left: tb.hpp's sign rule) and by the pieces of the patch's sides between the points where edges
//             cross them. These are closed up into rings, the rings sorted into outer ones and holes, each outer ring
//             with its holes cut into triangles (ears; no side of a triangle through a point of the ring - points
//             of an edge on a plane lie on one line up to rounding, so this is asked with a margin), and - on a
//             curved surface - every inner side longer than 1/n halved until none is left (new points only inside:
//             the rings stay as they are).
// The mesh is closed when every side of a triangle is the side of exactly one other triangle, run the other way
// (tbMeshCheck counts the sides that are not; a triangle with two corners in one point, at a pole, is left out).
// Its volume differs from the solid's by the chords of the curved faces: O(1 / n^2).
// Refused (BoolError "unsupported"): a patch where the rings do not close up, or where it cannot be told whether the
// frame of a patch lies in the face (what tb.hpp's lineStatus refuses).
#pragma once
#include "tb.hpp"

namespace geonel::exact {

struct TbMesh {
  std::vector<double> pos;  // x, y, z of every point
  std::vector<int> tri;     // three points per triangle, counter-clockwise seen from outside
  std::vector<int> face;    // per triangle: the face of the solid it belongs to
  size_t forced = 0;        // triangles cut off where no ear was found (the mesh is still closed; it may fold there)
};
struct TbMeshCheck { bool closed = false; size_t open = 0, degenerate = 0; double volume = 0; };

// Every side of a triangle must be the side of exactly one other, run the other way. open: the sides for which that
// is not so. The volume: the sum of the tetrahedra to the first point (positive for a mesh that looks outward).
inline TbMeshCheck tbMeshCheck(const TbMesh& M) {
  TbMeshCheck c; std::map<std::pair<int, int>, int> n;
  const size_t nt = M.tri.size() / 3; if (nt == 0) return c;
  const double* o = &M.pos[(size_t)M.tri[0] * 3];
  for (size_t t = 0; t < nt; ++t) {
    const int a = M.tri[3 * t], b = M.tri[3 * t + 1], d = M.tri[3 * t + 2];
    if (a == b || b == d || a == d) { ++c.degenerate; continue; }
    ++n[{a, b}]; ++n[{b, d}]; ++n[{d, a}];
    const double* p[3] = {&M.pos[(size_t)a * 3], &M.pos[(size_t)b * 3], &M.pos[(size_t)d * 3]}; double e[3][3];
    for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) e[i][k] = p[i][k] - o[k];
    c.volume += (e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) - e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) + e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0])) / 6;
  }
  for (const auto& kv : n) { const auto it = n.find({kv.first.second, kv.first.first}); if (kv.second != 1 || it == n.end() || it->second != 1) ++c.open; }
  c.closed = c.open == 0; return c;
}

namespace tbm_detail {
using namespace tb_detail;
inline BoolError noMesh(const std::string& m) { return BoolError("unsupported", "trimmed B-rep, mesh: " + m); }
struct MPt { double u = 0, v = 0; int id = -1; };
typedef std::vector<MPt> Ring;
inline double area2(const MPt& a, const MPt& b, const MPt& c) { return (b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u); }
inline double ringArea(const Ring& r) { double s = 0; for (size_t i = 0; i < r.size(); ++i) { const MPt &a = r[i], &b = r[(i + 1) % r.size()]; s += a.u * b.v - b.u * a.v; } return 0.5 * s; }
inline bool insideRing(const Ring& r, double u, double v) {
  bool in = false; for (size_t i = 0, j = r.size() - 1; i < r.size(); j = i++) if ((r[i].v > v) != (r[j].v > v) && u < (r[j].u - r[i].u) * (v - r[i].v) / (r[j].v - r[i].v) + r[i].u) in = !in; return in;
}
inline bool segsCross(const MPt& a, const MPt& b, const MPt& c, const MPt& d) {  // do the open segments ab and cd cross properly?
  const double d1 = area2(a, b, c), d2 = area2(a, b, d), d3 = area2(c, d, a), d4 = area2(c, d, b);
  return ((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0));
}
// An outer ring (counter-clockwise) and its holes (clockwise) as one ring: every hole joined to the outer ring by a
// bridge that crosses no side.
inline Ring bridged(Ring outer, std::vector<Ring> holes) {
  std::sort(holes.begin(), holes.end(), [](const Ring& a, const Ring& b) { double ma = -1e300, mb = -1e300; for (const MPt& p : a) ma = std::max(ma, p.u); for (const MPt& p : b) mb = std::max(mb, p.u); return ma > mb; });
  for (size_t h = 0; h < holes.size(); ++h) {
    const Ring& H = holes[h]; size_t hi = 0; for (size_t i = 1; i < H.size(); ++i) if (H[i].u > H[hi].u) hi = i;
    std::vector<std::pair<double, size_t>> cand;
    for (size_t i = 0; i < outer.size(); ++i) cand.push_back({(outer[i].u - H[hi].u) * (outer[i].u - H[hi].u) + (outer[i].v - H[hi].v) * (outer[i].v - H[hi].v), i});
    std::sort(cand.begin(), cand.end()); size_t best = cand.empty() ? 0 : cand[0].second;
    for (const auto& cd : cand) {
      const MPt& P = outer[cd.second]; bool clear = true;
      // (not a point where a bridge ends already: two bridges from one point would have to leave it in the right
      //  order round it, or the ring crosses itself there and has no ears - found on real parts)
      { int times = 0; for (const MPt& q : outer) if (q.id == P.id && q.u == P.u && q.v == P.v) ++times; if (times > 1) continue; }
      for (size_t i = 0; i < outer.size() && clear; ++i) if (segsCross(H[hi], P, outer[i], outer[(i + 1) % outer.size()])) clear = false;
      for (size_t g = h; g < holes.size() && clear; ++g) for (size_t i = 0; i < holes[g].size() && clear; ++i) if (segsCross(H[hi], P, holes[g][i], holes[g][(i + 1) % holes[g].size()])) clear = false;
      // (a bridge through a point of a ring - a hole with a side on the line to the outer point - is not looked for:
      //  refusing those too made no real part better and one worse; such faces are among the meshes still open)
      if (clear) { best = cd.second; break; }
    }
    Ring R(outer.begin(), outer.begin() + (long long)best + 1);
    for (size_t i = 0; i <= H.size(); ++i) R.push_back(H[(hi + i) % H.size()]);
    R.insert(R.end(), outer.begin() + (long long)best, outer.end());
    outer = std::move(R);
  }
  return outer;
}
// The same with bridges that TOUCH nothing on their way either: no point of a ring lies on them, and they run along no
// side. (bridged() asks only for proper crossings: a bridge from the corner of a window along the window's own side has
// none, and the ring then has no ears there - found on a real part, 00000171 less a turned block.) Any point of the hole
// may start the bridge. false: a hole has no such bridge.
inline bool bridgedClear(Ring outer, std::vector<Ring> holes, Ring& out) {
  std::sort(holes.begin(), holes.end(), [](const Ring& a, const Ring& b) { double ma = -1e300, mb = -1e300; for (const MPt& p : a) ma = std::max(ma, p.u); for (const MPt& p : b) mb = std::max(mb, p.u); return ma > mb; });
  auto same = [](const MPt& a, const MPt& b) { return a.u == b.u && a.v == b.v; };
  auto onIt = [&](const MPt& a, const MPt& b, const MPt& p) {  // p on the segment ab, up to a margin, and not one of its ends
    if (same(p, a) || same(p, b)) return false; const double du = b.u - a.u, dv = b.v - a.v, l2 = du * du + dv * dv, t = (p.u - a.u) * du + (p.v - a.v) * dv;
    return t > 0 && t < l2 && std::fabs(area2(a, b, p)) <= 1e-7 * l2; };
  for (size_t h = 0; h < holes.size(); ++h) {
    const Ring& H = holes[h]; std::vector<std::pair<double, std::pair<size_t, size_t>>> cand;
    for (size_t i = 0; i < H.size(); ++i) for (size_t j = 0; j < outer.size(); ++j) { const double du = outer[j].u - H[i].u, dv = outer[j].v - H[i].v; cand.push_back({du * du + dv * dv, {i, j}}); }
    std::sort(cand.begin(), cand.end()); long long best = -1;
    for (size_t c = 0; c < cand.size() && best < 0; ++c) {
      const MPt &A = H[cand[c].second.first], &P = outer[cand[c].second.second]; if (same(A, P)) continue; bool clear = true; int times = 0;
      auto look = [&](const Ring& r, bool count) { for (size_t i = 0; i < r.size() && clear; ++i) { if (count && same(r[i], P)) ++times; if (segsCross(A, P, r[i], r[(i + 1) % r.size()]) || onIt(A, P, r[i])) clear = false; } };
      look(outer, true); for (size_t g = h; g < holes.size() && clear; ++g) look(holes[g], false);
      if (clear && times == 1) best = (long long)c;
    }
    if (best < 0) return false;
    const size_t hi = cand[(size_t)best].second.first, at = cand[(size_t)best].second.second; Ring R(outer.begin(), outer.begin() + (long long)at + 1);
    for (size_t i = 0; i <= H.size(); ++i) R.push_back(H[(hi + i) % H.size()]);
    R.insert(R.end(), outer.begin() + (long long)at, outer.end()); outer = std::move(R);
  }
  out = std::move(outer); return true;
}
// A ring (counter-clockwise, no side crossing another) cut into triangles of its own points: ears. tri: indices of `pts`.
inline void ears(const Ring& ring, std::vector<MPt>& pts, std::vector<std::array<int, 3>>& tri, size_t& forced) {
  std::vector<int> idx;  // the ring as indices of pts (points of one id and one place are one point)
  for (const MPt& p : ring) { int found = -1; for (size_t i = pts.size(); i-- > 0 && found < 0;) if (pts[i].id == p.id && pts[i].u == p.u && pts[i].v == p.v) found = (int)i; if (found < 0) { found = (int)pts.size(); pts.push_back(p); } idx.push_back(found); }
  auto P = [&](int i) -> const MPt& { return pts[(size_t)i]; };
  auto len = [&](int a, int b) { return std::hypot(P(a).u - P(b).u, P(a).v - P(b).v); };
  while (idx.size() > 3) {
    const size_t n = idx.size(); long long ear = -1, flatEar = -1; double bestForced = -1e300; long long forcedAt = -1;
    for (size_t i = 0; i < n && ear < 0; ++i) {
      const int a = idx[(i + n - 1) % n], b = idx[i], c = idx[(i + 1) % n]; if (a == c || a == b || b == c) { ear = (long long)i; break; }  // (a spike: there and back; a point twice in a row)
      const double ar = area2(P(a), P(b), P(c)), lab = len(a, b), lbc = len(b, c), lca = len(c, a); if (ar > bestForced) { bestForced = ar; forcedAt = (long long)i; }
      // (the points of an edge on a plane lie on one line in the parameters, up to rounding: "on a line" and "in the
      //  triangle" are asked with a margin, so that no side of a triangle runs through a point of the ring - the
      //  face on the other side of the edge would not have that side)
      const double flatTol = 1e-9 * lab * lbc;
      if (ar < -flatTol) continue;
      if (ar <= flatTol) {  // a, b, c on one line: an ear without area, taken only when there is no other (b between a and c)
        if ((P(b).u - P(a).u) * (P(c).u - P(b).u) + (P(b).v - P(a).v) * (P(c).v - P(b).v) >= 0 && flatEar < 0) flatEar = (long long)i;
        continue;
      }
      bool empty = true; const double e = 1e-9 * std::max(lab, std::max(lbc, lca));
      for (size_t j = 0; j < n && empty; ++j) {
        const int p = idx[j]; if (p == a || p == b || p == c) continue;
        if ((P(p).u == P(a).u && P(p).v == P(a).v) || (P(p).u == P(b).u && P(p).v == P(b).v) || (P(p).u == P(c).u && P(p).v == P(c).v)) continue;
        if (area2(P(a), P(b), P(p)) >= -e * lab && area2(P(b), P(c), P(p)) >= -e * lbc && area2(P(c), P(a), P(p)) >= -e * lca) empty = false;
      }
      if (empty) ear = (long long)i;
    }
    if (ear < 0) ear = flatEar;
    if (ear < 0) { ear = forcedAt; ++forced; }
    const size_t i = (size_t)ear; const int a = idx[(i + n - 1) % n], b = idx[i], c = idx[(i + 1) % n];
    if (a != c && a != b && b != c) tri.push_back({a, b, c});  // (a point twice in a row: only taken out of the ring)
    idx.erase(idx.begin() + (long long)i);
    if (a == c) { const size_t j = i % idx.size(); idx.erase(idx.begin() + (long long)j); }  // (the spike's two sides are gone: its foot stands once)
  }
  if (idx.size() == 3 && idx[0] != idx[1] && idx[1] != idx[2] && idx[0] != idx[2]) tri.push_back({idx[0], idx[1], idx[2]});
}
// Every inner side (one that two triangles share) longer than h is halved, the longest first, until none is left.
inline void halve(std::vector<MPt>& pts, std::vector<std::array<int, 3>>& tri, double h, const std::function<int(double, double)>& newPoint, size_t most) {
  auto len2 = [&](int a, int b) { const double du = pts[(size_t)a].u - pts[(size_t)b].u, dv = pts[(size_t)a].v - pts[(size_t)b].v; return du * du + dv * dv; };
  for (int pass = 0; pass < 40 && tri.size() < most; ++pass) {
    std::map<std::pair<int, int>, int> of; for (size_t t = 0; t < tri.size(); ++t) for (int k = 0; k < 3; ++k) of[{tri[t][(size_t)k], tri[t][(size_t)((k + 1) % 3)]}] = (int)t;
    std::vector<std::pair<double, std::pair<int, int>>> lng;
    for (const auto& kv : of) if (kv.first.first < kv.first.second && of.count({kv.first.second, kv.first.first})) { const double l = len2(kv.first.first, kv.first.second); if (l > h * h) lng.push_back({l, kv.first}); }
    if (lng.empty()) return;
    std::sort(lng.begin(), lng.end(), [](const auto& x, const auto& y) { return x.first > y.first; });
    std::vector<char> touched(tri.size(), 0);
    for (const auto& e : lng) {
      const int a = e.second.first, b = e.second.second, t1 = of[{a, b}], t2 = of[{b, a}];
      if (t1 == t2 || touched[(size_t)t1] || touched[(size_t)t2] || tri.size() >= most) continue;  // (a triangle is cut once per pass; t1 == t2: a triangle with a point twice - nothing to cut)
      auto sideOf = [&](int t, int p, int q) { for (int k = 0; k < 3; ++k) if (tri[(size_t)t][(size_t)k] == p && tri[(size_t)t][(size_t)((k + 1) % 3)] == q) return k; return -1; };
      const int ks[2] = {sideOf(t1, a, b), sideOf(t2, b, a)}; if (ks[0] < 0 || ks[1] < 0) continue;
      touched[(size_t)t1] = touched[(size_t)t2] = 1;
      MPt m; m.u = 0.5 * (pts[(size_t)a].u + pts[(size_t)b].u); m.v = 0.5 * (pts[(size_t)a].v + pts[(size_t)b].v); m.id = newPoint(m.u, m.v);
      const int mi = (int)pts.size(); pts.push_back(m);
      for (int w = 0; w < 2; ++w) { const int t = w == 0 ? t1 : t2, k = ks[w]; const std::array<int, 3> x = tri[(size_t)t];
        const int p = x[(size_t)k], r = x[(size_t)((k + 1) % 3)], s = x[(size_t)((k + 2) % 3)]; tri[(size_t)t] = {p, mi, s}; tri.push_back({mi, r, s}); }
    }
  }
}
// the parameters on a patch of a point of space that lies on it, from a guess (Gauss-Newton; clamped to the patch)
inline void uvOf(const PatchD& D, const std::array<double, 3>& X, double& u, double& v) {
  for (int it = 0; it < 20; ++it) {
    double P[3], Pu[3], Pv[3]; D.eval(u, v, P, Pu, Pv);
    const double r[3] = {X[0] - P[0], X[1] - P[1], X[2] - P[2]};
    const double a = Pu[0] * Pu[0] + Pu[1] * Pu[1] + Pu[2] * Pu[2], b = Pu[0] * Pv[0] + Pu[1] * Pv[1] + Pu[2] * Pv[2], c = Pv[0] * Pv[0] + Pv[1] * Pv[1] + Pv[2] * Pv[2];
    const double f = Pu[0] * r[0] + Pu[1] * r[1] + Pu[2] * r[2], g = Pv[0] * r[0] + Pv[1] * r[1] + Pv[2] * r[2], det = a * c - b * b;
    if (!(std::fabs(det) > 1e-300)) break;
    const double du = (c * f - b * g) / det, dv = (a * g - b * f) / det;
    u = std::min(1.0, std::max(0.0, u + du)); v = std::min(1.0, std::max(0.0, v + dv));
    if (std::fabs(du) + std::fabs(dv) < 1e-15) break;
  }
}
// one edge, sampled: per step the points (with the parameters on the patches of its two surfaces) from its start to its end
struct EPt { double x[4]; int id; std::array<double, 3> X; };
struct ESamples { std::vector<std::vector<EPt>> steps; };
}  // namespace tbm_detail

// The mesh of a solid. n: the parts per side of a patch (the points along an edge are no farther apart than 1/n in
// any parameter; no inner side of a triangle on a curved surface is longer than 1/n in the parameters of its patch).
inline TbMesh tbMesh(const TbSolid& T, int n = 8) {
  using namespace tbm_detail;
  TbMesh M; if (T.faces.empty()) return M;
  n = std::max(2, std::min(n, 256)); const double h = 1.0 / n;
  Ctx C(T);
  auto addPoint = [&](const double* X) { M.pos.push_back(X[0]); M.pos.push_back(X[1]); M.pos.push_back(X[2]); return (int)(M.pos.size() / 3) - 1; };
  // ---- the vertices (those that are one point: one)
  std::map<int, int> vertId;
  auto vertexPoint = [&](int v) { const int top = tbSame(T, v); const auto it = vertId.find(top); if (it != vertId.end()) return it->second; const std::array<double, 3> X = pointOf(C, T.vertices[(size_t)top]); return vertId[top] = addPoint(X.data()); };
  // ---- the edges
  std::vector<ESamples> ES(T.edges.size());
  for (size_t k = 0; k < T.edges.size(); ++k) {
    const TbEdge& e = T.edges[k]; if (e.steps.empty()) continue; const TbPair& pr = C.pair(e.si, e.sj); ESamples& S = ES[k]; int first = -1, last = -1;
    for (size_t s = 0; s < e.steps.size(); ++s) {
      const TbStep& st = e.steps[s]; const PatchD& P = C.D(e.si, pr.pa[(size_t)st.a]); const PairD pq{&P, &C.D(e.sj, pr.pb[(size_t)st.b])};
      const std::vector<std::array<double, 4>> y = dense(pq, arcSamples(C.PI(e.si, e.sj, st.a, st.b), C.A(e.si, e.sj, st.a, st.b), st.n0, st.n1), h);
      if (y.size() < 2) throw noMesh("an arc of an edge without two points");
      std::vector<EPt> pts;
      for (size_t i = 0; i < y.size(); ++i) {
        EPt p; for (int c = 0; c < 4; ++c) p.x[c] = y[i][(size_t)c]; P.eval(p.x[0], p.x[1], p.X.data());
        const bool start = s == 0 && i == 0, end = s + 1 == e.steps.size() && i + 1 == y.size();
        if (i == 0 && s > 0) p.id = last;                       // (where one arc ends the next begins)
        else if (start) p.id = e.closed ? addPoint(p.X.data()) : vertexPoint(e.v0);
        else if (end) p.id = e.closed ? first : vertexPoint(e.v1);
        else p.id = addPoint(p.X.data());
        if (start) first = p.id;
        last = p.id; pts.push_back(p);
      }
      S.steps.push_back(std::move(pts));
    }
  }
  // ---- the two halves of a tangent edge: the points of both in one order along the curve, on both
  for (size_t k = 0; k < T.edges.size(); ++k) {
    const int t = tbTwin(T, (int)k); if (t < (int)k) continue;
    const TbEdge &ea = T.edges[k], &eb = T.edges[(size_t)t];
    // (which of the two surfaces of each half is its face's: the one that is not the auxiliary surface both share)
    const int aux = (ea.si == eb.si || ea.si == eb.sj) ? ea.si : ea.sj; if (aux != eb.si && aux != eb.sj) throw noMesh("the two halves of a tangent edge have no surface in common");
    struct Half { const TbEdge* e; ESamples* S; int base; int surf; };
    Half H[2] = {{&ea, &ES[k], ea.si == aux ? 2 : 0, ea.si == aux ? ea.sj : ea.si}, {&eb, &ES[(size_t)t], eb.si == aux ? 2 : 0, eb.si == aux ? eb.sj : eb.si}};
    // points of the two halves in one place are one point (both halves cross the sides of the patches of the surface
    // they share in the same points, and closed halves start in the same point): the second half takes the first's
    { double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
      for (const std::vector<EPt>& st : H[0].S->steps) for (const EPt& p : st) for (size_t c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], p.X[c]); hi[c] = std::max(hi[c], p.X[c]); }
      const double near2 = 1e-16 * ((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
      std::map<int, int> alias;
      for (const std::vector<EPt>& sb : H[1].S->steps) for (const EPt& q : sb) { if (alias.count(q.id)) continue;
        for (const std::vector<EPt>& sa : H[0].S->steps) for (const EPt& p : sa) { double d = 0; for (size_t c = 0; c < 3; ++c) d += (p.X[c] - q.X[c]) * (p.X[c] - q.X[c]); if (d <= near2) alias[q.id] = p.id; } }
      for (std::vector<EPt>& sb : H[1].S->steps) for (EPt& q : sb) { const auto it = alias.find(q.id); if (it != alias.end()) q.id = it->second; } }
    // the points of each half in a row (the joints of its arcs once), and for every point of one half where it lies along the other
    std::vector<EPt> row[2]; std::vector<std::pair<size_t, size_t>> at[2];  // at: (step, index in the step) of the row's points
    for (int w = 0; w < 2; ++w) for (size_t s = 0; s < H[w].S->steps.size(); ++s) for (size_t i = (s == 0 ? 0 : 1); i < H[w].S->steps[s].size(); ++i) { row[w].push_back(H[w].S->steps[s][i]); at[w].push_back({s, i}); }
    auto along = [&](int w, const std::array<double, 3>& X) {  // the place of X along the row of half w: segment + part of it
      double best = 1e300, where = 0;
      for (size_t i = 0; i + 1 < row[w].size(); ++i) { const auto &A = row[w][i].X, &B = row[w][i + 1].X; double ab = 0, ax = 0; for (size_t c = 0; c < 3; ++c) { ab += (B[c] - A[c]) * (B[c] - A[c]); ax += (X[c] - A[c]) * (B[c] - A[c]); }
        const double tt = ab > 0 ? std::min(1.0, std::max(0.0, ax / ab)) : 0; double d = 0; for (size_t c = 0; c < 3; ++c) { const double z = X[c] - (A[c] + tt * (B[c] - A[c])); d += z * z; }
        if (d < best) { best = d; where = (double)i + tt; } }
      return where;
    };
    // the other half's inner points, put into the steps of each half (with that half's own parameters there)
    std::vector<std::vector<std::vector<std::pair<double, EPt>>>> ins(2);
    for (int w = 0; w < 2; ++w) {
      const int o = 1 - w; ins[w].resize(H[w].S->steps.size());
      for (size_t j = 0; j < row[o].size(); ++j) {
        bool own = false; for (const EPt& p : row[w]) if (p.id == row[o][j].id) own = true; if (own) continue;  // (the ends: the same points already)
        const double where = along(w, row[o][j].X); size_t i = (size_t)where; if (i + 1 >= row[w].size()) i = row[w].size() - 2; const double tt = where - (double)i;
        // the segment row[w][i] .. row[w][i + 1] lies in the step of its second point
        const size_t s = at[w][i + 1].first, i1 = at[w][i + 1].second; const EPt &A = H[w].S->steps[s][i1 - 1], &B = H[w].S->steps[s][i1];
        EPt p = row[o][j]; const int b = H[w].base; double u = A.x[b] + tt * (B.x[b] - A.x[b]), v = A.x[b + 1] + tt * (B.x[b + 1] - A.x[b + 1]);
        const TbPair& pr = C.pair(H[w].e->si, H[w].e->sj); const TbStep& st = H[w].e->steps[s];
        uvOf(C.D(H[w].surf, b == 0 ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b]), p.X, u, v);
        for (int c = 0; c < 4; ++c) p.x[c] = 0; p.x[b] = u; p.x[b + 1] = v;
        ins[w][s].push_back({(double)(i1 - 1) + tt, p});
      }
    }
    for (int w = 0; w < 2; ++w) for (size_t s = 0; s < ins[w].size(); ++s) {
      if (ins[w][s].empty()) continue;
      std::vector<std::pair<double, EPt>> all = ins[w][s]; const std::vector<EPt>& own = H[w].S->steps[s];
      for (size_t i = 0; i < own.size(); ++i) all.push_back({(double)i, own[i]});
      std::stable_sort(all.begin(), all.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
      // (the ends of a step stay its ends)
      std::vector<EPt> now; now.push_back(own.front()); for (const auto& x : all) if (x.second.id != own.front().id && x.second.id != own.back().id && x.second.id != now.back().id) now.push_back(x.second); now.push_back(own.back());  // (a point once: the start of a closed half is its end too)
      H[w].S->steps[s] = std::move(now);
    }
  }
  // ---- the faces
  for (size_t fi = 0; fi < T.faces.size(); ++fi) {
    const TbFace& F = T.faces[fi]; const std::vector<BezierPatch>& S = T.surfaces[(size_t)F.surf]; const int nP = (int)S.size();
    const bool flat = nP == 1 && S[0].du == 1 && S[0].dv == 1 && flatPatch(S[0]).flat;
    FaceLines L = faceLines(C, F);
    // the points of the sides of the patches: (patch, side, j) at the running parameter j / n; those that are one point, once
    const std::vector<std::array<SideMate, 4>>& mates = C.seam(F.surf);
    std::vector<int> uf((size_t)(nP * 4 * (n + 1))); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
    std::function<int(int)> top = [&](int x) { while (uf[(size_t)x] != x) x = uf[(size_t)x] = uf[(size_t)uf[(size_t)x]]; return x; };
    auto node = [&](int p, int k, int j) { return (p * 4 + k) * (n + 1) + j; };
    auto join = [&](int a, int b) { a = top(a); b = top(b); if (a != b) uf[(size_t)std::max(a, b)] = std::min(a, b); };
    auto sideUV = [&](int k, double r, double& u, double& v) { if (k == 0) { u = r; v = 0; } else if (k == 1) { u = 1; v = r; } else if (k == 2) { u = r; v = 1; } else { u = 0; v = r; } };
    auto sidePoint = [&](int p, int k, double r) { double u, v; sideUV(k, r, u, v); std::array<double, 3> X; C.D(F.surf, p).eval(u, v, X.data()); return X; };
    auto dist2 = [](const std::array<double, 3>& a, const std::array<double, 3>& b) { double d = 0; for (size_t c = 0; c < 3; ++c) d += (a[c] - b[c]) * (a[c] - b[c]); return d; };
    for (int p = 0; p < nP; ++p) {
      join(node(p, 0, n), node(p, 1, 0)); join(node(p, 1, n), node(p, 2, n)); join(node(p, 2, 0), node(p, 3, n)); join(node(p, 3, 0), node(p, 0, 0));
      for (int k = 0; k < 4; ++k) {
        const SideMate& m = mates[(size_t)p][(size_t)k];
        if (m.point) { for (int j = 1; j <= n; ++j) join(node(p, k, 0), node(p, k, j)); continue; }
        if (m.patch < 0) continue;
        const std::array<double, 3> X = sidePoint(p, k, 0.3); const bool same = dist2(X, sidePoint(m.patch, m.side, 0.3)) <= dist2(X, sidePoint(m.patch, m.side, 0.7));
        for (int j = 0; j <= n; ++j) join(node(p, k, j), node(m.patch, m.side, same ? j : n - j));
      }
    }
    std::map<int, int> borderId;
    auto borderPoint = [&](int p, int k, int j) { const int t = top(node(p, k, j)); const auto it = borderId.find(t); if (it != borderId.end()) return it->second; const std::array<double, 3> X = sidePoint(p, k, (double)j / n); return borderId[t] = addPoint(X.data()); };
    // the arcs of the face's edges, per patch, run so that the face is on the left in the patch's parameters
    struct Piece { Ring pts; int in = -1, out = -1; double sIn = 0, sOut = 0; bool used = false; };  // in / out: 1 where it starts / ends on a side of the patch; s: where along the patch's frame (0 .. 4, counter-clockwise)
    std::vector<std::vector<Piece>> pieces((size_t)nP);
    auto frameAt = [](int c, int e, double u, double v) { return c == 1 ? (e == 0 ? u : 2 + (1 - u)) : (e == 1 ? 1 + v : 3 + (1 - v)); };
    for (const TbUse& use : F.uses) {
      const TbEdge& e = T.edges[(size_t)use.edge]; const TbPair& pr = C.pair(e.si, e.sj); const bool firstS = F.surf == e.si; const int base = firstS ? 0 : 2;
      const int dir = firstS ? use.side : -use.side;
      for (size_t s = 0; s < e.steps.size(); ++s) {
        const TbStep& st = e.steps[s]; const int pOwn = firstS ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b]; const PatchIntersection& PI = pr.I.pairs[(size_t)st.a][(size_t)st.b];
        Piece pc; for (const EPt& p : ES[(size_t)use.edge].steps[s]) { MPt m; m.u = p.x[base]; m.v = p.x[base + 1]; m.id = p.id; pc.pts.push_back(m); }
        int nd[2] = {st.n0, st.n1}; if (dir < 0) { std::reverse(pc.pts.begin(), pc.pts.end()); std::swap(nd[0], nd[1]); }
        for (int w = 0; w < 2; ++w) {
          const SsiNode& N = PI.nodes[(size_t)nd[w]]; if (N.kind != 0) continue;
          int fc = N.coord, fs = N.side; if (fc / 2 != base / 2 && N.coord2 >= 0 && N.cross >= 0 && N.seam == 0 && !N.seamEnd) { fc = N.coord2; fs = N.side2; }  // (a side of this patch crosses a side of a patch of the other surface there: tb.hpp, faceLines)
          if (fc / 2 != base / 2) continue;
          const MPt& m = w == 0 ? pc.pts.front() : pc.pts.back(); const double sAt = frameAt(fc % 2, fs, m.u, m.v);
          if (w == 0) { pc.in = 1; pc.sIn = sAt; } else { pc.out = 1; pc.sOut = sAt; }
        }
        pieces[(size_t)pOwn].push_back(std::move(pc));
      }
    }
    for (int p = 0; p < nP; ++p) {
      std::vector<Piece>& pcs = pieces[(size_t)p]; std::vector<Ring> rings; bool frameUsed = false;
      // the frame of the patch from s0 on to s1, counter-clockwise: its points strictly between
      auto frame = [&](double s0, double s1, Ring& out) {
        if (s1 <= s0) s1 += 4;
        for (int q = 0; q <= 8 * n; ++q) {
          const int k = (q / n) % 4, j = q % n; const double s = (double)(q / n) + (double)j / n;  // (the corner at the end of a side is the start of the next)
          if (!(s > s0 + 1e-9 && s < s1 - 1e-9)) continue;
          MPt m; const double r = (k == 0 || k == 1) ? (double)j / n : 1 - (double)j / n; sideUV(k, r, m.u, m.v);
          m.id = borderPoint(p, k, (k == 0 || k == 1) ? j : n - j); out.push_back(m);
        }
      };
      std::multimap<int, size_t> startsAt; for (size_t i = 0; i < pcs.size(); ++i) if (pcs[i].in < 0) startsAt.insert({pcs[i].pts.front().id, i});
      for (size_t i0 = 0; i0 < pcs.size(); ++i0) {
        if (pcs[i0].used) continue;
        Ring ring; size_t i = i0;
        for (size_t guard = 0;; ++guard) {
          if (guard > pcs.size() + 4) throw noMesh("the arcs of a face on a patch do not close up into rings");
          Piece& pc = pcs[i]; pc.used = true; ring.insert(ring.end(), pc.pts.begin(), pc.pts.end() - 1);
          size_t next = pcs.size();
          if (pc.out < 0) {  // the next arc starts in the point where this one ends
            const auto rg = startsAt.equal_range(pc.pts.back().id);
            for (auto it = rg.first; it != rg.second; ++it) if (!pcs[it->second].used || it->second == i0) { next = it->second; break; }
          } else {           // along the frame of the patch to the next arc that comes in over it
            double best = 1e300; frameUsed = true;
            for (size_t j = 0; j < pcs.size(); ++j) { if (pcs[j].in < 0) continue; double d = pcs[j].sIn - pc.sOut; if (d <= 0) d += 4; if (d < best) { best = d; next = j; } }
            if (next < pcs.size()) { ring.push_back(pc.pts.back()); frame(pc.sOut, pcs[next].sIn, ring); if (pcs[next].used && next != i0) throw noMesh("the arcs of a face on a patch do not close up into rings (the frame)"); }
          }
          if (next >= pcs.size()) throw noMesh("an arc of a face on a patch has no arc that goes on from its end");
          if (next == i0) break;
          i = next;
        }
        // (points of one id in a row: one - not at a pole, where the points of the frame are one point in different places)
        if (ring.size() >= 3) rings.push_back(std::move(ring));
      }
      // the frame of the patch itself: a ring when no arc touches it and it lies in the face
      std::vector<Ring> outer, holes;
      for (Ring& r : rings) { if (ringArea(r) >= 0) outer.push_back(std::move(r)); else holes.push_back(std::move(r)); }
      if (!frameUsed) {
        bool in = false, known = false;
        // (a hole that lies in no outer ring: the frame is its outer ring)
        for (const Ring& hr : holes) { bool has = false; for (const Ring& o : outer) if (insideRing(o, hr[0].u, hr[0].v)) has = true; if (!has) { in = true; known = true; } }
        if (!known) {
          if (F.uses.empty()) in = true;
          else { try { in = lineStatus(C, F, L, p, 1, 0, Iv{0.5, 0.5}); } catch (const BoolError& e) { if (e.stage == "internal") throw; if (pcs.empty()) throw noMesh(std::string("whether a patch without an arc of the face lies in the face is not known: ") + e.what()); in = false; } }  // (with rings on the patch its frame is taken to lie outside: were it not, the mesh would be open there, and tbMeshCheck says so)
        }
        if (in) { Ring fr; frame(-0.5 / n, 4 - 0.5 / n, fr); outer.push_back(std::move(fr)); }
      }
      if (outer.empty()) { if (!holes.empty()) throw noMesh("a ring of a face on a patch that bounds nothing"); continue; }
      // every hole to the smallest outer ring it lies in
      std::vector<std::vector<Ring>> holesOf(outer.size());
      for (Ring& hr : holes) { long long best = -1; double bestA = 1e300; for (size_t o = 0; o < outer.size(); ++o) { const double a = ringArea(outer[o]); if (insideRing(outer[o], hr[0].u, hr[0].v) && a < bestA) { bestA = a; best = (long long)o; } }
        if (best < 0) throw noMesh("a hole of a face on a patch lies in no outer ring"); holesOf[(size_t)best].push_back(std::move(hr)); }
      const PatchD& D = C.D(F.surf, p);
      for (size_t o = 0; o < outer.size(); ++o) {
        std::vector<MPt> pts; std::vector<std::array<int, 3>> tri;
        size_t forced = 0; ears(bridged(outer[o], holesOf[o]), pts, tri, forced);
        if (forced && !holesOf[o].empty()) {  // (triangles that overlap: again with bridges that touch nothing)
          Ring clear; if (bridgedClear(outer[o], holesOf[o], clear)) { std::vector<MPt> pts2; std::vector<std::array<int, 3>> tri2; size_t f2 = 0; ears(clear, pts2, tri2, f2); if (f2 < forced) { pts = std::move(pts2); tri = std::move(tri2); forced = f2; } }
        }
        M.forced += forced;
        if (!flat) halve(pts, tri, h, [&](double u, double v) { double X[3]; D.eval(u, v, X); return addPoint(X); }, (size_t)400000);
        for (const auto& t : tri) {
          const int a = pts[(size_t)t[0]].id, b = pts[(size_t)t[1]].id, c = pts[(size_t)t[2]].id; if (a == b || b == c || a == c) continue;
          M.tri.push_back(a); M.tri.push_back(F.sign > 0 ? b : c); M.tri.push_back(F.sign > 0 ? c : b); M.face.push_back((int)fi);
        }
      }
    }
  }
  return M;
}

}  // namespace geonel::exact
