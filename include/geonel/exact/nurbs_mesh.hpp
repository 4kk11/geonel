// nurbs_mesh.hpp — display meshes (doubles) of NURBS solids, whole or cut by a plane.
//
// For looking at results in the browser viewer and for checking them: the volume of the mesh must agree with the volume
// computed from the exact arrangement (nurbs_cut.hpp). The mesh itself decides nothing: every patch is sampled on a
// uniform grid, and for a cut solid the triangles are clipped by the plane numerically. The section is filled between
// the clipped edges (even-odd), so it needs neither the outline nor its nesting.
#pragma once
#include "display.hpp"
#include <functional>
#include "nurbs_cut3.hpp"

namespace geonel::exact {

namespace nmesh_detail {
using nsolid_detail::D3; using nsolid_detail::crossD; using nsolid_detail::dotD;
struct PV { D3 p, n; };  // a corner: position and shading normal
inline D3 unit(D3 a) { const double l = std::sqrt(dotD(a, a)); return l > 0 ? a * (1 / l) : a; }
struct Builder {
  DisplayMesh out; int face = 0;
  double u = 1;  // the unit of length of what is meshed (detail::sizeUnit in display.hpp): the bounds below that are lengths or areas are in it
  void tri(const PV& a, const PV& b, const PV& c, bool curved) {
    const D3 g = crossD(b.p - a.p, c.p - a.p);
    if (dotD(g, g) < 1e-26 * u * u * u * u) return;  // a triangle collapsed at a pole
    for (const PV* v : {&a, &b, &c}) {
      const D3 nn = dotD(v->n, v->n) > 1e-12 ? unit(v->n) : unit(g);
      for (double x : {v->p.x, v->p.y, v->p.z}) out.pos.push_back(x);
      for (double x : {nn.x, nn.y, nn.z}) out.nrm.push_back(x);
    }
    out.face.push_back(face); out.curved.push_back(curved);
  }
  void line(D3 a, D3 b) { for (double x : {a.x, a.y, a.z, b.x, b.y, b.z}) out.lines.push_back(x); }
};
// a half-space to keep: sg * (n.X - d) <= 0 (sg = +1: below the plane, -1: above)
struct Half { D3 n; double d, sg; };
// A triangle clipped by all the half-spaces (skip: one of them to leave out, -1 for none). For every half-space the
// piece of that plane's rim which the unclipped triangle contributes goes to segs[k]: only a triangle with a corner
// strictly on the kept side does (an edge lying in the plane is then counted by one of its two triangles, not by both).
inline void clipTri(Builder& B, const PV& a, const PV& b, const PV& c, bool curved, const std::vector<Half>& hs, int skip, std::vector<std::vector<std::pair<D3, D3>>>* segs) {
  // A triangle lying in one of the planes (a face of the solid in that plane): it closes the part whose outward normal
  // there agrees with its own, and its edges cancel the rim that its neighbours contribute, so that the section is
  // not filled a second time. For the other part it is dropped.
  for (size_t k = 0; k < hs.size(); ++k) {
    if ((int)k == skip) continue;
    const double tol = 1e-11 * (B.u + std::fabs(hs[k].d)) * std::sqrt(dotD(hs[k].n, hs[k].n));
    if (std::fabs(dotD(hs[k].n, a.p) - hs[k].d) > tol || std::fabs(dotD(hs[k].n, b.p) - hs[k].d) > tol || std::fabs(dotD(hs[k].n, c.p) - hs[k].d) > tol) continue;
    if (dotD(crossD(b.p - a.p, c.p - a.p), hs[k].n) * hs[k].sg <= 0) return;
    if (segs) { (*segs)[k].push_back({a.p, b.p}); (*segs)[k].push_back({b.p, c.p}); (*segs)[k].push_back({c.p, a.p}); }
    std::vector<Half> rest = hs; rest[k] = Half{{0, 0, 0}, 1, 1};  // this plane done: a half-space that keeps everything
    clipTri(B, a, b, c, curved, rest, skip, segs);
    return;
  }
  if (segs) for (size_t k = 0; k < hs.size(); ++k) {
    const PV in[3] = {a, b, c}; std::vector<D3> cross; bool kept = false;
    for (int i = 0; i < 3; ++i) {
      const PV& p = in[i]; const PV& r = in[(i + 1) % 3]; const double fp = hs[k].sg * (dotD(hs[k].n, p.p) - hs[k].d), fr = hs[k].sg * (dotD(hs[k].n, r.p) - hs[k].d);
      if (fp < 0) kept = true;
      if (fp == 0) cross.push_back(p.p);
      if ((fp < 0 && fr > 0) || (fp > 0 && fr < 0)) cross.push_back(p.p + (r.p - p.p) * (fp / (fp - fr)));
    }
    if (kept && cross.size() == 2) (*segs)[k].push_back({cross[0], cross[1]});
  }
  std::vector<PV> poly{a, b, c};
  for (size_t k = 0; k < hs.size() && !poly.empty(); ++k) {
    if ((int)k == skip) continue;
    std::vector<PV> out;
    for (size_t i = 0; i < poly.size(); ++i) {
      const PV& p = poly[i]; const PV& r = poly[(i + 1) % poly.size()]; const double fp = hs[k].sg * (dotD(hs[k].n, p.p) - hs[k].d), fr = hs[k].sg * (dotD(hs[k].n, r.p) - hs[k].d);
      if (fp <= 0) out.push_back(p);
      if ((fp < 0 && fr > 0) || (fp > 0 && fr < 0)) { const double t = fp / (fp - fr); out.push_back({p.p + (r.p - p.p) * t, p.n + (r.n - p.n) * t}); }
    }
    poly = std::move(out);
  }
  for (size_t i = 1; i + 1 < poly.size(); ++i) B.tri(poly[0], poly[i], poly[i + 1], curved);
}
// fills the even-odd region bounded by segments lying in the plane through `origin` with normal nrm (outward), and
// clips the filling by the half-spaces (all but `skip`)
inline void fillPlanar(Builder& B, const std::vector<std::pair<D3, D3>>& segs, D3 origin, D3 nrm, const std::vector<Half>& hs, int skip, std::vector<std::vector<std::pair<D3, D3>>>* out) {
  if (segs.empty()) return;
  const D3 w = unit(nrm); const D3 helper = std::fabs(w.x) < 0.7 ? D3{1, 0, 0} : D3{0, 1, 0};
  const D3 u = unit(crossD(w, helper)), v = crossD(w, u);  // (u, v, w) right-handed: counter-clockwise in (u, v) looks along +w
  std::vector<detail::Seg2> s2;
  for (auto& sg3 : segs) s2.push_back({dotD(sg3.first - origin, u), dotD(sg3.first - origin, v), dotD(sg3.second - origin, u), dotD(sg3.second - origin, v)});
  auto at = [&](double x, double y) { return PV{origin + u * x + v * y, w}; };
  detail::trapezoidize(s2, {}, [&](double a, double la, double ha, double b, double lb, double hb, int, int) {
    clipTri(B, at(a, la), at(b, lb), at(b, hb), false, hs, skip, out);
    clipTri(B, at(a, la), at(b, hb), at(a, ha), false, hs, skip, out);
  }, B.u, B.u);
}
inline bool keeps(const std::vector<Half>& hs, int skip, D3 x, double u = 1) { for (size_t k = 0; k < hs.size(); ++k) if ((int)k != skip && hs[k].sg * (dotD(hs[k].n, x) - hs[k].d) > 1e-12 * u) return false; return true; }
inline DisplayMesh build(const NurbsSolid& A, int N, const std::vector<Half>& hs) {
  Builder B; std::vector<std::vector<std::pair<D3, D3>>> section(hs.size());
  {  // the unit of length: from nine points of every patch (its corners, the middles of its sides, its middle)
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const BezierPatch& p : A.patches) { const ncut_detail::PatchD pd(p); for (int i = 0; i <= 2; ++i) for (int j = 0; j <= 2; ++j) { D3 X, Xs, Xt; pd.at(0.5 * i, 0.5 * j, X, Xs, Xt); const double x[3] = {X.x, X.y, X.z}; for (int k = 0; k < 3; ++k) if (std::isfinite(x[k])) { lo[k] = std::min(lo[k], x[k]); hi[k] = std::max(hi[k], x[k]); } } }
    if (lo[0] <= hi[0]) B.u = detail::sizeUnit(lo, hi); }
  const double u4 = B.u * B.u * B.u * B.u;
  for (size_t pi = 0; pi < A.patches.size(); ++pi, ++B.face) {
    const BezierPatch& p = A.patches[pi]; const ncut_detail::PatchD pd(p); const double fl = pi < A.flip.size() && A.flip[pi] ? -1 : 1;
    std::vector<PV> g((size_t)(N + 1) * (N + 1));
    for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) { D3 X, Xs, Xt; pd.at((double)i / N, (double)j / N, X, Xs, Xt); const D3 c = crossD(Xs, Xt); g[(size_t)i * (N + 1) + j] = {X, dotD(c, c) > 1e-24 * u4 ? unit(c) * fl : D3{0, 0, 0}}; }
    const bool curved = p.du > 1 || p.dv > 1;
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
      const PV &a = g[(size_t)i * (N + 1) + j], &b = g[(size_t)(i + 1) * (N + 1) + j], &c = g[(size_t)(i + 1) * (N + 1) + j + 1], &e = g[(size_t)i * (N + 1) + j + 1];
      if (fl > 0) { clipTri(B, a, b, c, curved, hs, -1, &section); clipTri(B, a, c, e, curved, hs, -1, &section); }
      else { clipTri(B, a, c, b, curved, hs, -1, &section); clipTri(B, a, e, c, curved, hs, -1, &section); }
    }
  }
  const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(A);
  for (const NurbsSolid::Cap& c : A.caps) {
    std::vector<D3> loop;
    for (auto [pi, k] : c.edges) { const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c); for (int i = 0; i < N; ++i) { D3 X, dX; nsolid_detail::curveAt(cv, (double)i / N, X, dX); loop.push_back(X); } }
    std::vector<std::pair<D3, D3>> segs; for (size_t i = 0; i < loop.size(); ++i) segs.push_back({loop[i], loop[(i + 1) % loop.size()]});
    const D3 cn{c.n[0].toDouble(), c.n[1].toDouble(), c.n[2].toDouble()};
    fillPlanar(B, segs, loop[0], cn, hs, -1, &section); ++B.face;
    for (auto& s : segs) if (keeps(hs, -1, s.first, B.u) && keeps(hs, -1, s.second, B.u)) B.line(s.first, s.second);  // the rim of the cap, where it is kept
  }
  // the sections: the region of each plane inside the solid (even-odd between the pieces of its rim), clipped by the
  // other half-spaces. Outward normal: +n for a part below the plane, -n for a part above.
  for (size_t k = 0; k < hs.size(); ++k, ++B.face) {
    const D3 n = hs[k].n; const double d = hs[k].d; const D3 origin = n * (d / dotD(n, n));
    std::vector<std::pair<D3, D3>> flat; for (auto& s : section[k]) flat.push_back({s.first - n * ((dotD(n, s.first) - d) / dotD(n, n)), s.second - n * ((dotD(n, s.second) - d) / dotD(n, n))});
    fillPlanar(B, flat, origin, n * hs[k].sg, hs, (int)k, nullptr);
    for (auto& s : flat) if (keeps(hs, (int)k, s.first, B.u) && keeps(hs, (int)k, s.second, B.u)) B.line(s.first, s.second);
  }
  return std::move(B.out);
}
inline Half halfOf(const V3& n, const Q& d, int side) { return {{n[0].toDouble(), n[1].toDouble(), n[2].toDouble()}, d.toDouble(), side < 0 ? 1.0 : -1.0}; }
}  // namespace nmesh_detail

// The whole solid; N samples along each side of every patch.
inline DisplayMesh tessellate(const NurbsSolid& A, int N = 24) { return nmesh_detail::build(A, N, {}); }
// The part of the solid below (side = -1: n.X <= d) or above (side = +1) the plane, with the section closed.
inline DisplayMesh tessellateSide(const NurbsSolid& A, const V3& n, const Q& d, int side, int N = 24) { return nmesh_detail::build(A, N, {nmesh_detail::halfOf(n, d, side)}); }
// The part of the solid on the given sides of two planes (a wedge), with both sections closed.
inline DisplayMesh tessellateWedge(const NurbsSolid& A, const V3& n1, const Q& d1, int side1, const V3& n2, const Q& d2, int side2, int N = 24) {
  return nmesh_detail::build(A, N, {nmesh_detail::halfOf(n1, d1, side1), nmesh_detail::halfOf(n2, d2, side2)});
}

// The part of the solid inside the axis-parallel box [lo, hi], with the six sections closed.
inline DisplayMesh tessellateBox(const NurbsSolid& A, const V3& lo, const V3& hi, int N = 24) {
  std::vector<nmesh_detail::Half> hs;
  for (int c = 0; c < 3; ++c) { V3 e(Q(0), Q(0), Q(0)); e[c] = Q(1); hs.push_back(nmesh_detail::halfOf(e, hi[c], -1)); hs.push_back(nmesh_detail::halfOf(e, lo[c], +1)); }
  return nmesh_detail::build(A, N, hs);
}

namespace nmesh_detail {
// A solid clipped by a curved surface, for looking at (doubles throughout, and rougher than the plane cuts: nothing
// here comes from the exact arrangement). dist: the signed distance from the surface (negative inside the cutting
// body); proj: the nearest point of the surface; nrm: its outward normal there; grid: fills a grid of points of the
// surface. The triangles of the whole solid's mesh are clipped by the surface; the surface's grid points are tested
// against the solid by casting a ray through the solid's mesh, and the triangles across the rim are cut there by
// bisection. finest: triangles near the surface are divided until their sides are shorter than this times r.
template <class Dist, class Proj, class Nrm, class Grid>
inline DisplayMesh clipBySurface(const NurbsSolid& A, int side, int N, double finest, double r, Dist dist, Proj proj, Nrm nrm, Grid grid) {
  const DisplayMesh W = build(A, N, {}); Builder B; B.u = detail::sizeUnit(W);
  const double sg = side < 0 ? 1 : -1;
  auto f = [&](const D3& p) { return sg * dist(p); };  // <= 0: kept
  auto crossing = [&](const D3& p, const D3& q) {  // where the segment crosses the sphere (f changes sign along it)
    double lo = 0, hi = 1; const bool up = f(p) < 0;
    for (int i = 0; i < 50; ++i) { const double m = 0.5 * (lo + hi); ((f(p + (q - p) * m) < 0) == up ? lo : hi) = m; }
    return 0.5 * (lo + hi);
  };
  int maxFace = 0;
  // (large triangles - the caps and the flat faces have them - are divided first: a triangle may meet the ball with
  // all its corners outside, and an edge may cross the sphere twice)
  std::function<void(const PV&, const PV&, const PV&, bool, int)> clip = [&](const PV& a, const PV& b, const PV& c, bool curved, int depth) {
    const double longest = std::max(dotD(b.p - a.p, b.p - a.p), std::max(dotD(c.p - b.p, c.p - b.p), dotD(a.p - c.p, a.p - c.p)));
    const D3 mid = (a.p + b.p + c.p) * (1.0 / 3); const double reach = dist(mid);  // the centroid's distance from the surface
    if (depth < 8 && longest > r * r * finest * finest && std::fabs(reach) < std::sqrt(longest)) {
      const PV ab{(a.p + b.p) * 0.5, (a.n + b.n) * 0.5}, bc{(b.p + c.p) * 0.5, (b.n + c.n) * 0.5}, ca{(c.p + a.p) * 0.5, (c.n + a.n) * 0.5};
      clip(a, ab, ca, curved, depth + 1); clip(ab, b, bc, curved, depth + 1); clip(ca, bc, c, curved, depth + 1); clip(ab, bc, ca, curved, depth + 1); return;
    }
    const PV in[3] = {a, b, c}; std::vector<PV> poly; std::vector<D3> cut;
    for (int k = 0; k < 3; ++k) {
      const PV& p = in[k]; const PV& q = in[(k + 1) % 3]; const double fp = f(p.p), fq = f(q.p);
      if (fp <= 0) poly.push_back(p);
      if ((fp < 0 && fq > 0) || (fp > 0 && fq < 0)) { const double u = crossing(p.p, q.p); poly.push_back({p.p + (q.p - p.p) * u, p.n + (q.n - p.n) * u}); cut.push_back(poly.back().p); }
    }
    for (size_t i = 1; i + 1 < poly.size(); ++i) B.tri(poly[0], poly[i], poly[i + 1], curved);
    if (cut.size() == 2) B.line(cut[0], cut[1]);  // the rim
  };
  for (size_t t = 0; t < W.face.size(); ++t) {
    PV in[3]; for (int k = 0; k < 3; ++k) in[k] = {{W.pos[9 * t + 3 * k], W.pos[9 * t + 3 * k + 1], W.pos[9 * t + 3 * k + 2]}, {W.nrm[9 * t + 3 * k], W.nrm[9 * t + 3 * k + 1], W.nrm[9 * t + 3 * k + 2]}};
    B.face = W.face[t]; maxFace = std::max(maxFace, W.face[t]);
    clip(in[0], in[1], in[2], W.curved[t], 0);
  }
  for (size_t i = 0; i + 5 < W.lines.size(); i += 6) {  // the solid's own edges, where they are kept
    const D3 p{W.lines[i], W.lines[i + 1], W.lines[i + 2]}, q{W.lines[i + 3], W.lines[i + 4], W.lines[i + 5]}; const double fp = f(p), fq = f(q);
    if (fp <= 0 && fq <= 0) B.line(p, q); else if (fp < 0 || fq < 0) { const D3 x = p + (q - p) * crossing(p, q); B.line(fp < 0 ? p : q, x); }
  }
  // the sphere's part inside the solid
  auto inA = [&](const D3& p) {
    const double dx = 0.8131, dy = 0.3719, dz = 0.4477; int n = 0;
    for (size_t i = 0; i + 8 < W.pos.size(); i += 9) {
      const double* a = &W.pos[i]; const double e1[3] = {a[3] - a[0], a[4] - a[1], a[5] - a[2]}, e2[3] = {a[6] - a[0], a[7] - a[1], a[8] - a[2]};
      const double h[3] = {dy * e2[2] - dz * e2[1], dz * e2[0] - dx * e2[2], dx * e2[1] - dy * e2[0]};
      const double det = e1[0] * h[0] + e1[1] * h[1] + e1[2] * h[2]; if (std::fabs(det) < 1e-14 * B.u * B.u) continue;
      const double s[3] = {p.x - a[0], p.y - a[1], p.z - a[2]}; const double u = (s[0] * h[0] + s[1] * h[1] + s[2] * h[2]) / det; if (u < 0 || u > 1) continue;
      const double qv[3] = {s[1] * e1[2] - s[2] * e1[1], s[2] * e1[0] - s[0] * e1[2], s[0] * e1[1] - s[1] * e1[0]};
      const double v = (dx * qv[0] + dy * qv[1] + dz * qv[2]) / det; if (v < 0 || u + v > 1) continue;
      if ((e2[0] * qv[0] + e2[1] * qv[1] + e2[2] * qv[2]) / det > 0) ++n;
    }
    return n % 2 == 1;
  };
  int M = 0, ML = 0; std::vector<D3> g; grid(W, g, M, ML);  // (M + 1) x (ML + 1) points, column M the same as column 0
  std::vector<char> in(g.size());
  for (int i = 0; i <= M; ++i) for (int j = 0; j <= ML; ++j) in[(size_t)i * (ML + 1) + j] = i == M ? in[j] : (char)inA(g[(size_t)i * (ML + 1) + j]);
  B.face = maxFace + 1; const double ns = side < 0 ? 1 : -1;  // the normal: out of the cutting body for the common part, into it for the difference
  auto emit = [&](const D3& a, bool ia, const D3& b, bool ib, const D3& c, bool ic) {
    const D3 P[3] = {a, b, c}; const bool I[3] = {ia, ib, ic}; std::vector<PV> poly; std::vector<D3> cut;
    for (int k = 0; k < 3; ++k) {
      const D3& p = P[k]; const D3& q = P[(k + 1) % 3];
      if (I[k]) poly.push_back({p, nrm(p) * ns});
      if (I[k] != I[(k + 1) % 3]) {
        double lo = 0, hi = 1; for (int it = 0; it < 14; ++it) { const double m = 0.5 * (lo + hi); (inA(proj(p + (q - p) * m)) == I[k] ? lo : hi) = m; }
        const D3 x = proj(p + (q - p) * (0.5 * (lo + hi))); poly.push_back({x, nrm(x) * ns}); cut.push_back(x);
      }
    }
    for (size_t i = 1; i + 1 < poly.size(); ++i) { if (side < 0) B.tri(poly[0], poly[i], poly[i + 1], true); else B.tri(poly[0], poly[i + 1], poly[i], true); }
  };
  for (int i = 0; i < M; ++i) for (int j = 0; j < ML; ++j) {
    const size_t a = (size_t)i * (ML + 1) + j, b = (size_t)(i + 1) * (ML + 1) + j;  // (a, a+1, b+1 must be counter-clockwise seen from outside the cutting body)
    if (!in[a] && !in[a + 1] && !in[b] && !in[b + 1]) continue;
    emit(g[a], in[a], g[a + 1], in[a + 1], g[b + 1], in[b + 1]); emit(g[a], in[a], g[b + 1], in[b + 1], g[b], in[b]);
  }
  return std::move(B.out);
}

}  // namespace nmesh_detail

// The part of the solid inside (side = -1) or outside (side = +1) the ball. Its volume agrees with splitBySphere to
// about the size of the grids (M steps round the sphere).
inline DisplayMesh tessellateBall(const NurbsSolid& A, const Sphere& S, int side, int N = 24, int M = 192, double finest = 0.1) {
  using namespace nmesh_detail;
  const D3 C{S.c[0].toDouble(), S.c[1].toDouble(), S.c[2].toDouble()}; const double r = std::sqrt(S.r2.toDouble()), PI = std::acos(-1.0);
  return clipBySurface(A, side, N, finest, r,
    [&](const D3& p) { return std::sqrt(dotD(p - C, p - C)) - r; }, [&](const D3& p) { return C + unit(p - C) * r; }, [&](const D3& p) { return p - C; },
    [&](const DisplayMesh&, std::vector<D3>& g, int& cols, int& rows) {
      // (the grid's axis is skew: a ball centred on a face or a corner of a box would otherwise have grid lines in the faces)
      const D3 Wz = unit(D3{0.3712, -0.5391, 0.7561}), U = unit(crossD(Wz, D3{1, 0, 0})), V = crossD(Wz, U);
      cols = M; rows = M / 2; g.resize((size_t)(cols + 1) * (rows + 1));
      for (int i = 0; i <= cols; ++i) for (int j = 0; j <= rows; ++j) {  // (the polar angle grows downwards)
        const double ph = 2 * PI * (i % cols) / cols, th = PI * j / rows; g[(size_t)i * (rows + 1) + j] = C + (U * (std::sin(th) * std::cos(ph)) + V * (std::sin(th) * std::sin(ph)) + Wz * std::cos(th)) * r; }
    });
}

// The part of the solid inside (side = -1) or outside (side = +1) the infinite cylinder: a hole, or the plug that
// comes out of it. Its volume agrees with splitByCylinder to about the size of the grids.
inline DisplayMesh tessellateCylinder(const NurbsSolid& A, const Cylinder& S, int side, int N = 24, int M = 96, double finest = 0.1) {
  using namespace nmesh_detail;
  const D3 C{S.c[0].toDouble(), S.c[1].toDouble(), S.c[2].toDouble()}; const double r = std::sqrt(S.r2.toDouble()), PI = std::acos(-1.0);
  const D3 ax = unit(D3{S.a[0].toDouble(), S.a[1].toDouble(), S.a[2].toDouble()});
  auto perp = [&](const D3& p) { const D3 v = p - C; return v - ax * dotD(v, ax); };
  return clipBySurface(A, side, N, finest, r,
    [&](const D3& p) { const D3 v = perp(p); return std::sqrt(dotD(v, v)) - r; }, [&](const D3& p) { return C + ax * dotD(p - C, ax) + unit(perp(p)) * r; }, [&](const D3& p) { return perp(p); },
    [&](const DisplayMesh& W, std::vector<D3>& g, int& cols, int& rows) {
      double zlo = 1e300, zhi = -1e300;  // the stretch of the axis that the solid reaches
      for (size_t i = 0; i + 2 < W.pos.size(); i += 3) { const double z = dotD(D3{W.pos[i], W.pos[i + 1], W.pos[i + 2]} - C, ax); zlo = std::min(zlo, z); zhi = std::max(zhi, z); }
      const double pad = 0.013 * (zhi - zlo) + 1e-9 * detail::sizeUnit(W); zlo -= pad; zhi += pad;
      const D3 U = unit(crossD(ax, std::fabs(ax.x) < 0.7 ? D3{1, 0, 0} : D3{0, 1, 0})), V = crossD(ax, U);
      cols = M; rows = std::max(2, std::min(400, (int)std::ceil((zhi - zlo) / (2 * PI * r / M)))); g.resize((size_t)(cols + 1) * (rows + 1));
      for (int i = 0; i <= cols; ++i) for (int j = 0; j <= rows; ++j) {  // (the height falls as j grows, like the polar angle of the sphere's grid; the angle starts off the axes)
        const double ph = 2 * PI * (i % cols) / cols + 0.2137, z = zhi - (zhi - zlo) * j / rows; g[(size_t)i * (rows + 1) + j] = C + ax * z + (U * std::cos(ph) + V * std::sin(ph)) * r; }
    });
}

}  // namespace geonel::exact
