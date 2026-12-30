// nurbs_solid.hpp — solids bounded by whole rational Bezier patches and planar caps; the exact check that they are
// closed and consistently oriented; their volume.
//
// Third piece of M5 (docs/M5_NURBS.md, N1). The faces are
//   * patches: whole rational Bezier patches (not trimmed), and
//   * caps: planar faces bounded by one closed loop of boundary curves of the patches (the lid of an extrusion, the
//     disk at the end of a surface of revolution).
// Two patch edges are the same edge when their control points agree exactly (up to one common factor of the
// homogeneous coordinates, and up to direction). Everything that decides topology is exact rational arithmetic.
// The volume is a number for checking (doubles), as everywhere in this kernel.
//
// Not here yet: trimmed faces, the Boolean. Nothing in this header touches the other engines.
#pragma once
#include "nurbs.hpp"
#include <cmath>
#include <map>
#include <numeric>

namespace geonel::exact {

struct NurbsSolid {
  std::vector<BezierPatch> patches;
  std::vector<char> flip;  // per patch: the outward normal is -(dX/ds x dX/dt) instead of +
  struct Cap {
    V3 n; Q d;                               // the plane n.X = d; n points outward
    std::vector<std::pair<int, int>> edges;  // the loop, in the cap's own direction (counter-clockwise seen from outside):
                                             // (patch, side), each run against the direction in which that patch runs it
  };
  std::vector<Cap> caps;
};

namespace nsolid_detail {
// The boundary of a patch, counter-clockwise in (s, t) for the normal dX/ds x dX/dt:
// side 0: t = 0, s up; side 1: s = 1, t up; side 2: t = 1, s down; side 3: s = 0, t down.
inline std::vector<H4> side(const BezierPatch& p, int k) {
  std::vector<H4> c;
  if (k == 0) for (int i = 0; i <= p.du; ++i) c.push_back(p.at(i, 0));
  if (k == 1) for (int j = 0; j <= p.dv; ++j) c.push_back(p.at(p.du, j));
  if (k == 2) for (int i = p.du; i >= 0; --i) c.push_back(p.at(i, p.dv));
  if (k == 3) for (int j = p.dv; j >= 0; --j) c.push_back(p.at(0, j));
  return c;
}
// the same point of projective space (weights are positive)
inline bool samePoint(const H4& a, const H4& b) { for (int c = 0; c < 3; ++c) if (a[c] * b[3] != b[c] * a[3]) return false; return true; }
// the same curve with the same parameter: all control points agree up to one common factor
inline bool sameCurve(const std::vector<H4>& a, const std::vector<H4>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i) for (int c = 0; c < 4; ++c) if (a[i][c] * b[0][3] != b[i][c] * a[0][3]) return false;
  return true;
}
inline bool isPoint(const std::vector<H4>& a) { for (const H4& x : a) if (!samePoint(x, a[0])) return false; return true; }
inline std::vector<H4> reversed(std::vector<H4> a) { std::reverse(a.begin(), a.end()); return a; }

struct Edge { int patch, side; std::vector<H4> c; bool point; int mate = -1; bool mateSameDir = false; int cap = -1; };
// the directed edges of all patches, in each patch's outward counter-clockwise direction, and their partners
inline std::vector<Edge> edgesOf(const NurbsSolid& s) {
  std::vector<Edge> es;
  for (size_t p = 0; p < s.patches.size(); ++p) for (int k = 0; k < 4; ++k) {
    Edge e; e.patch = (int)p; e.side = k; e.c = side(s.patches[p], k);
    if (p < s.flip.size() && s.flip[p]) e.c = reversed(e.c);
    e.point = isPoint(e.c); es.push_back(std::move(e));
  }
  return es;
}
}  // namespace nsolid_detail

struct NTopo {
  size_t V = 0, E = 0, F = 0, S = 0;  // vertices, edges, faces (patches + caps), shells
  size_t openEdges = 0;               // patch edges with no partner, or with more than one
  bool closed = false;                // every edge of every face is shared with exactly one other face
  bool oriented = false;              // ... and the two faces run it in opposite directions
  long long genus = -1;                    // summed over the shells (only when closed and oriented)
};

inline NTopo analyze(const NurbsSolid& s) {
  using namespace nsolid_detail;
  NTopo t; std::vector<Edge> es = edgesOf(s);
  const int nE = (int)es.size(), nP = (int)s.patches.size(), nF = nP + (int)s.caps.size();
  std::vector<int> partners(nE, 0); std::vector<char> opposite(nE, 1);
  // caps: each (patch, side) they name is that edge's partner, run the other way round by construction
  for (size_t c = 0; c < s.caps.size(); ++c) for (auto [p, k] : s.caps[c].edges) {
    if (p < 0 || p >= nP || k < 0 || k > 3) { ++t.openEdges; continue; }
    Edge& e = es[4 * p + k]; ++partners[4 * p + k]; e.cap = (int)c;
  }
  for (int i = 0; i < nE; ++i) {
    if (es[i].point) continue;
    for (int j = i + 1; j < nE; ++j) {
      if (es[j].point) continue;
      const bool opp = sameCurve(es[i].c, reversed(es[j].c)), same = !opp && sameCurve(es[i].c, es[j].c);
      if (!opp && !same) continue;
      ++partners[i]; ++partners[j]; es[i].mate = j; es[j].mate = i;
      if (same) opposite[i] = opposite[j] = 0;
    }
  }
  std::vector<int> uf(nF); std::iota(uf.begin(), uf.end(), 0);
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  bool closed = nP > 0, oriented = true; size_t edges = 0;
  for (int i = 0; i < nE; ++i) {
    if (es[i].point) continue;
    if (partners[i] != 1) { closed = false; ++t.openEdges; continue; }
    if (!opposite[i]) oriented = false;
    if (es[i].cap >= 0) { ++edges; uf[find(es[i].patch)] = find(nP + es[i].cap); }
    else { if (es[i].mate > i) ++edges; uf[find(es[i].patch)] = find(es[es[i].mate].patch); }
  }
  // a cap must lie in its plane and close up: its edges chain end to start
  for (const NurbsSolid::Cap& c : s.caps) {
    if (c.edges.empty()) { closed = false; continue; }
    for (size_t i = 0; i < c.edges.size(); ++i) {
      auto [p, k] = c.edges[i]; auto [p2, k2] = c.edges[(i + 1) % c.edges.size()];
      if (p < 0 || p >= nP || p2 < 0 || p2 >= nP) { closed = false; continue; }
      const Edge &e = es[4 * p + k], &f = es[4 * p2 + k2];  // the cap runs them reversed: e from its end to its start, then f
      if (!samePoint(e.c.front(), f.c.back())) closed = false;
      for (const H4& x : e.c) if (c.n[0] * x[0] + c.n[1] * x[1] + c.n[2] * x[2] != c.d * x[3]) closed = false;
    }
  }
  std::map<V3, int, V3Less> verts;
  for (const Edge& e : es) { verts.emplace(fromH(e.c.front()), 0); verts.emplace(fromH(e.c.back()), 0); }
  t.V = verts.size(); t.E = edges; t.F = (size_t)nF;
  for (int f = 0; f < nF; ++f) t.S += find(f) == f;
  t.closed = closed; t.oriented = closed && oriented;
  if (t.oriented) { const long long chi = (long long)t.V - (long long)t.E + (long long)t.F; t.genus = (2 * (long long)t.S - chi) / 2; }
  return t;
}

namespace nsolid_detail {
struct D3 { double x, y, z; };
inline D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline D3 operator*(D3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline D3 crossD(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double dotD(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
// Gauss-Legendre on [0, 1] with 12 points
inline const std::vector<std::pair<double, double>>& gauss() {
  static const std::vector<std::pair<double, double>> g = [] {
    const double x[6] = {0.1252334085114689, 0.3678314989981802, 0.5873179542866175, 0.7699026741943047, 0.9041172563704749, 0.9815606342467192};
    const double w[6] = {0.2491470458134028, 0.2334925365383548, 0.2031674267230659, 0.1600783285433462, 0.1069393259953184, 0.0471753363865118};
    std::vector<std::pair<double, double>> r;
    for (int i = 0; i < 6; ++i) { r.push_back({0.5 - 0.5 * x[i], 0.5 * w[i]}); r.push_back({0.5 + 0.5 * x[i], 0.5 * w[i]}); }
    return r;
  }();
  return g;
}
// a rational Bezier curve in doubles: the point and its derivative at s
inline void curveAt(const std::vector<H4>& c, double s, D3& X, D3& dX) {
  const int n = (int)c.size() - 1;
  std::vector<std::array<double, 4>> b(n + 1);
  for (int i = 0; i <= n; ++i) for (int k = 0; k < 4; ++k) b[i][k] = c[i][k].toDouble();
  std::array<double, 4> lo{}, hi{};
  for (int lvl = n; lvl >= 1; --lvl) {
    if (lvl == 1) { lo = b[0]; hi = b[1]; }
    for (int i = 0; i < lvl; ++i) for (int k = 0; k < 4; ++k) b[i][k] = b[i][k] * (1 - s) + b[i + 1][k] * s;
  }
  const double w = b[0][3], dw = n * (hi[3] - lo[3]);
  X = {b[0][0] / w, b[0][1] / w, b[0][2] / w};
  dX = {(n * (hi[0] - lo[0]) - X.x * dw) / w, (n * (hi[1] - lo[1]) - X.y * dw) / w, (n * (hi[2] - lo[2]) - X.z * dw) / w};
}
// the integral of X . (dX/ds x dX/dt) over a patch (three times the volume under it, seen from the origin)
inline double patchFlux(const BezierPatch& p) {
  auto pw = p.power();
  std::vector<std::vector<double>> cf[4];
  for (int k = 0; k < 4; ++k) { cf[k].assign(p.du + 1, std::vector<double>(p.dv + 1)); for (int a = 0; a <= p.du; ++a) for (int b = 0; b <= p.dv; ++b) cf[k][a][b] = pw[k][a][b].toDouble(); }
  auto at = [&](int k, double s, double t, double& v, double& vs, double& vt) {
    v = vs = vt = 0;
    for (int a = p.du; a >= 0; --a) {
      double r = 0, rt = 0;
      for (int b = p.dv; b >= 0; --b) { rt = rt * t + r; r = r * t + cf[k][a][b]; }
      vs = vs * s + v; v = v * s + r; vt = vt * s + rt;
    }
  };
  // The patch is cut into 4 x 4 pieces for the quadrature (the integrand is rational, not polynomial).
  double sum = 0; const int cut = 4;
  for (int ci = 0; ci < cut; ++ci) for (int cj = 0; cj < cut; ++cj) for (auto [gs, ws] : gauss()) for (auto [gt, wt] : gauss()) {
    const double s = (ci + gs) / cut, t = (cj + gt) / cut;
    double v[4], vs[4], vt[4]; for (int k = 0; k < 4; ++k) at(k, s, t, v[k], vs[k], vt[k]);
    const D3 X{v[0] / v[3], v[1] / v[3], v[2] / v[3]};
    const D3 Xs{(vs[0] - X.x * vs[3]) / v[3], (vs[1] - X.y * vs[3]) / v[3], (vs[2] - X.z * vs[3]) / v[3]};
    const D3 Xt{(vt[0] - X.x * vt[3]) / v[3], (vt[1] - X.y * vt[3]) / v[3], (vt[2] - X.z * vt[3]) / v[3]};
    sum += dotD(X, crossD(Xs, Xt)) * ws * wt / (cut * cut);
  }
  return sum;
}
// (1/2) the integral of X x dX along a curve, run from its first control point to its last
inline D3 curveArea(const std::vector<H4>& c) {
  D3 sum{0, 0, 0}; const int cut = 4;
  for (int ci = 0; ci < cut; ++ci) for (auto [g, w] : gauss()) { D3 X, dX; curveAt(c, (ci + g) / cut, X, dX); sum = sum + crossD(X, dX) * (0.5 * w / cut); }
  return sum;
}
}  // namespace nsolid_detail

// The volume (for checking; doubles). Meaningful when analyze() says closed and oriented.
inline double volume(const NurbsSolid& s) {
  using namespace nsolid_detail;
  double flux = 0;
  for (size_t p = 0; p < s.patches.size(); ++p) flux += (p < s.flip.size() && s.flip[p] ? -1 : 1) * patchFlux(s.patches[p]);
  std::vector<Edge> es = edgesOf(s);
  for (const NurbsSolid::Cap& c : s.caps) {
    // on the cap X.n = d, so its part of the integral of X.dA is (a point of the plane) . (vector area), and the vector
    // area is (1/2) the integral of X x dX round the loop
    D3 area{0, 0, 0};
    for (auto [p, k] : c.edges) area = area + curveArea(reversed(es[4 * p + k].c));
    const double nn = dotD({c.n[0].toDouble(), c.n[1].toDouble(), c.n[2].toDouble()}, {c.n[0].toDouble(), c.n[1].toDouble(), c.n[2].toDouble()});
    const D3 x0 = D3{c.n[0].toDouble(), c.n[1].toDouble(), c.n[2].toDouble()} * (c.d.toDouble() / nn);
    flux += dotD(x0, area);
  }
  return flux / 3;
}

// Makes a solid from whole surfaces: all their patches, plus a planar cap on every closed loop of edges that no other
// patch shares. Oriented outward (positive volume). Throws BoolError when the result is not a closed solid:
//   "input": edges stay open, a loop of free edges is not planar, the orientation cannot be made consistent;
//   "unsupported": two loops of free edges lie in one plane (a cap with a hole).
inline NurbsSolid solidFrom(const std::vector<NurbsSurface>& surfaces) {
  using namespace nsolid_detail;
  NurbsSolid s;
  for (const NurbsSurface& f : surfaces) for (BezierPatch& p : f.patches()) s.patches.push_back(std::move(p));
  s.flip.assign(s.patches.size(), 0);
  if (s.patches.empty()) throw BoolError("input", "NURBS solid: no surface");
  // make the patches agree with one another: walk over shared edges, flipping where two patches run an edge the same way
  {
    std::vector<Edge> es = edgesOf(s); const int nE = (int)es.size();
    std::vector<std::vector<std::pair<int, bool>>> adj(s.patches.size());  // (neighbour, must differ in flip)
    for (int i = 0; i < nE; ++i) if (!es[i].point) for (int j = i + 1; j < nE; ++j) if (!es[j].point) {
      const bool opp = sameCurve(es[i].c, reversed(es[j].c)), same = !opp && sameCurve(es[i].c, es[j].c);
      if (opp || same) { adj[es[i].patch].push_back({es[j].patch, same}); adj[es[j].patch].push_back({es[i].patch, same}); }
    }
    std::vector<int> state(s.patches.size(), -1);
    for (size_t r = 0; r < s.patches.size(); ++r) {
      if (state[r] >= 0) continue;
      state[r] = 0; std::vector<int> stack{(int)r};
      while (!stack.empty()) {
        const int p = stack.back(); stack.pop_back();
        for (auto [o, differ] : adj[p]) {
          const int want = state[p] ^ (differ ? 1 : 0);
          if (state[o] < 0) { state[o] = want; stack.push_back(o); }
          else if (o != p && state[o] != want) throw BoolError("input", "NURBS solid: the faces cannot be oriented consistently (a one-sided surface)");
        }
      }
    }
    for (size_t p = 0; p < s.patches.size(); ++p) s.flip[p] = (char)state[p];
  }
  // free edges -> loops -> caps
  {
    std::vector<Edge> es = edgesOf(s); const int nE = (int)es.size();
    std::vector<char> free(nE, 0);
    for (int i = 0; i < nE; ++i) {
      if (es[i].point) continue;
      int partners = 0;
      for (int j = 0; j < nE; ++j) if (j != i && !es[j].point && (sameCurve(es[i].c, reversed(es[j].c)) || sameCurve(es[i].c, es[j].c))) ++partners;
      if (partners == 0) free[i] = 1;
      else if (partners > 1) throw BoolError("input", "NURBS solid: more than two faces share an edge");
    }
    std::vector<char> used(nE, 0);
    for (int i = 0; i < nE; ++i) {
      if (!free[i] || used[i]) continue;
      // follow the free edges in the patches' direction: the end of one is the start of the next
      std::vector<int> loop{i}; used[i] = 1;
      for (;;) {
        const H4& end = es[loop.back()].c.back();
        if (samePoint(end, es[loop.front()].c.front())) break;
        int next = -1;
        for (int j = 0; j < nE; ++j) if (free[j] && !used[j] && samePoint(end, es[j].c.front())) { next = j; break; }
        if (next < 0) throw BoolError("input", "NURBS solid: open edges that do not form a closed loop");
        loop.push_back(next); used[next] = 1;
      }
      // the plane of the loop: through three control points that are not in line
      std::vector<V3> pts; for (int e : loop) for (const H4& x : es[e].c) pts.push_back(fromH(x));
      V3 n(Q(0), Q(0), Q(0));
      for (size_t a = 1; a < pts.size() && isZero(n); ++a) for (size_t b = a + 1; b < pts.size() && isZero(n); ++b) n = cross(pts[a] - pts[0], pts[b] - pts[0]);
      if (isZero(n)) throw BoolError("input", "NURBS solid: a loop of open edges lies on a line");
      const Q d = dot(n, pts[0]);
      for (const V3& x : pts) if (dot(n, x) != d) throw BoolError("input", "NURBS solid: a loop of open edges is not planar (cannot be capped)");
      NurbsSolid::Cap cap; cap.n = n; cap.d = d;
      for (size_t k = loop.size(); k-- > 0;) cap.edges.push_back({es[loop[k]].patch, es[loop[k]].side});  // the cap runs the loop backwards
      // (two loops in one plane: a cap with a hole - refused - unless they lie side by side, two caps: the control points
      // of one loop all to one side, along a coordinate axis, of all those of the other - then neither loop goes round the
      // other, each lying in the hull of its control points. The two feet of a bent tube that stands on one plane.)
      for (const NurbsSolid::Cap& o : s.caps) if (isZero(cross(o.n, n)) && dot(o.n, pts[0]) == o.d) {
        bool apart = false;
        for (int k = 0; k < 3 && !apart; ++k) {
          Q lo1, hi1, lo2, hi2; bool f1 = true, f2 = true;
          for (const V3& x : pts) { if (f1 || x[k] < lo1) lo1 = x[k]; if (f1 || hi1 < x[k]) hi1 = x[k]; f1 = false; }
          for (const auto& e : o.edges) for (const H4& h : side(s.patches[(size_t)e.first], e.second)) { const V3 x = fromH(h); if (f2 || x[k] < lo2) lo2 = x[k]; if (f2 || hi2 < x[k]) hi2 = x[k]; f2 = false; }
          apart = hi1 < lo2 || hi2 < lo1;
        }
        if (!apart) throw BoolError("unsupported", "NURBS solid: two loops of open edges in one plane (a cap with a hole)");
      }
      s.caps.push_back(std::move(cap));
    }
  }
  // outward: the cap normals follow their loops (counter-clockwise seen from outside), then the whole solid is turned
  // inside out if its volume is negative
  auto orientCaps = [&] {
    std::vector<Edge> es = edgesOf(s);
    for (NurbsSolid::Cap& c : s.caps) {
      D3 area{0, 0, 0}; for (auto [p, k] : c.edges) area = area + curveArea(reversed(es[4 * p + k].c));
      const D3 nd{c.n[0].toDouble(), c.n[1].toDouble(), c.n[2].toDouble()};
      if (dotD(area, nd) < 0) { c.n = c.n * Q(-1); c.d = -c.d; }
    }
  };
  orientCaps();
  if (volume(s) < 0) {
    for (char& f : s.flip) f = !f;
    for (NurbsSolid::Cap& c : s.caps) std::reverse(c.edges.begin(), c.edges.end());
    orientCaps();
  }
  const NTopo t = analyze(s);
  if (!t.closed || !t.oriented) throw BoolError("input", "NURBS solid: the surfaces do not close up");
  return s;
}

// the solid swept by a closed planar curve moved along d (two caps), and the solid of a curve turned round an axis
// (caps where the ends of the curve are off the axis)
inline NurbsSolid extrusionSolid(const NurbsCurve& c, const V3& d) { return solidFrom({extrude(c, d)}); }
inline NurbsSolid solidOfRevolution(const NurbsCurve& c, const V3& centre, const V3& axis) { return solidFrom({revolve(c, centre, axis)}); }

}  // namespace geonel::exact
