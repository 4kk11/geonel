// display.hpp — triangle meshes for looking at solids (viewer, OBJ export).
//
// Display only: everything here is double precision and approximates curved
// faces (cylinders, spheres) by facets. Nothing in this file is used for geometric decisions.
#pragma once
#include "mixed.hpp"
#include <functional>
#include <map>

namespace geonel::exact {

struct DisplayMesh {
  std::vector<double> pos, nrm;  // 9 numbers per triangle (three corners)
  std::vector<int> face;         // per triangle: index of the face it belongs to
  std::vector<int> group;        // per triangle: the faces that pass smoothly into each other across seams of one surface share a number (the smallest of their faces): one surface to the eye
  std::vector<char> curved;      // per triangle: 1 on a cylindrical face
  std::vector<double> lines;     // 6 numbers per segment: the edges of the solid
};

namespace detail {

struct Seg2 { double x0, y0, x1, y1; };
// The unit of length of what is meshed: half the longest side of its bounding box, rounded down to a power of two
// (1 for a solid that reaches from -1 to 1, and up to just under -2 to 2: the size the fixed steps below were made
// for). Every length that the mesher compares with a fixed number is measured in this unit - a solid a million times
// smaller or larger gets the same mesh, scaled. Without that the triangles of a solid of the size 2^-15 began to be
// dropped as degenerate, and from 2^-20 on the mesh was empty - and an empty mesh has no gaps (2026-12-07).
// A power of two, so that the mesh of a solid scaled by a power of two is the same mesh, to the last bit.
inline double sizeUnit(const double lo[3], const double hi[3]) {
  double ext = 0; for (int k = 0; k < 3; ++k) ext = std::max(ext, hi[k] - lo[k]);
  if (!(ext > 0) || !std::isfinite(ext)) return 1;
  int e; std::frexp(ext, &e); return std::ldexp(1.0, e - 2);
}
// (of a mesh: from the corners of its triangles. far: the largest coordinate. A mesh without triangles: 1.)
inline double sizeUnit(const DisplayMesh& d, double* far = nullptr) {
  double lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0}, f = 0;
  for (size_t i = 0; i + 2 < d.pos.size(); i += 3) for (int k = 0; k < 3; ++k) { const double x = d.pos[i + k]; if (i == 0 || x < lo[k]) lo[k] = x; if (i == 0 || x > hi[k]) hi[k] = x; f = std::max(f, std::fabs(x)); }
  if (far) *far = f;
  return sizeUnit(lo, hi);
}
// Even-odd region bounded by the segments, cut into trapezoids between consecutive x positions.
// ux, uy: the units of x and y (1 for an angle or a parameter of a patch, the unit of length for a length).
template <class Emit>
void trapezoidize(std::vector<Seg2> s, std::vector<double> xs, Emit&& emit, double ux = 1, double uy = 1) {
  const double eps = 1e-10 * ux;
  for (auto& e : s) { if (e.x1 < e.x0) { std::swap(e.x0, e.x1); std::swap(e.y0, e.y1); } xs.push_back(e.x0); xs.push_back(e.x1); }
  // Boundary curves that touch each other are sampled independently, so their chords may cross close to the contact.
  // A cut at every crossing keeps the segments in each strip in one order.
  // (pairs are found along x: after sorting by the left end, only the segments that start before this one ends)
  std::vector<int> ord(s.size()); for (size_t i = 0; i < ord.size(); ++i) ord[i] = (int)i;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return s[a].x0 < s[b].x0 || (s[a].x0 == s[b].x0 && a < b); });
  for (size_t oi = 0; oi < ord.size(); ++oi)
    for (size_t oj = oi + 1; oj < ord.size() && s[ord[oj]].x0 + eps <= s[ord[oi]].x1; ++oj) {
      const Seg2& p = s[ord[oi]]; const Seg2& q = s[ord[oj]];
      if (p.x1 < q.x0 + eps || q.x1 < p.x0 + eps) continue;
      if (std::max(p.y0, p.y1) < std::min(q.y0, q.y1) || std::max(q.y0, q.y1) < std::min(p.y0, p.y1)) continue;
      double dpx = p.x1 - p.x0, dpy = p.y1 - p.y0, dqx = q.x1 - q.x0, dqy = q.y1 - q.y0, den = dpx * dqy - dpy * dqx;
      if (std::fabs(den) < 1e-14 * ux * uy) continue;
      double t = ((q.x0 - p.x0) * dqy - (q.y0 - p.y0) * dqx) / den, u = ((q.x0 - p.x0) * dpy - (q.y0 - p.y0) * dpx) / den;
      if (t > 1e-9 && t < 1 - 1e-9 && u > 1e-9 && u < 1 - 1e-9) xs.push_back(p.x0 + t * dpx);
    }
  std::sort(xs.begin(), xs.end());
  auto yAt = [](const Seg2& e, double x) { double t = (x - e.x0) / (e.x1 - e.x0); return e.y0 + t * (e.y1 - e.y0); };
  std::vector<int> live; size_t next = 0;  // the segments that have started and may still reach a strip
  for (size_t k = 0; k + 1 < xs.size(); ++k) {
    double a = xs[k], b = xs[k + 1];
    if (b - a < eps) continue;
    double m = 0.5 * (a + b);
    while (next < ord.size() && s[ord[next]].x0 <= a + eps) { if (s[ord[next]].x1 - s[ord[next]].x0 > eps) live.push_back(ord[next]); ++next; }
    { size_t w = 0; for (int i : live) if (s[i].x1 >= b - eps) live[w++] = i; live.resize(w); }  // (b only grows: what ends before it is done for)
    std::vector<std::pair<double, int>> act;
    for (int i : live) act.push_back({yAt(s[i], m), i});
    std::sort(act.begin(), act.end());
    for (size_t i = 0; i + 1 < act.size(); i += 2) {
      const Seg2& lo = s[act[i].second]; const Seg2& hi = s[act[i + 1].second];
      emit(a, yAt(lo, a), yAt(hi, a), b, yAt(lo, b), yAt(hi, b), act[i].second, act[i + 1].second);  // with the indices of the two bounding segments
    }
  }
}

// (for tests and measurements: how many thin faces that bend across went to the chart, and how many of those came back to the zip)
inline std::array<long long, 2>& sliverStats() { static std::array<long long, 2> s = {0, 0}; return s; }

}  // namespace detail

inline size_t meshGaps(const DisplayMesh& d, double tol = 1e-6, std::vector<std::array<double, 6>>* which = nullptr);  // (below)

// The mesh with a given unit of length (detail::sizeUnit; see tessellate below). unit = 0: the unit is taken from the
// boundaries of the faces - the sample points of all edges, and the whole sphere or torus of a face without a boundary -
// and handed back. That is never more than the unit of the whole solid (a face may bulge far beyond its boundary: a
// ball with a small hole), and a unit that is too small only keeps a few more thin triangles.
// span (with unit = 0): the longest side of the box of those boundaries, and the largest coordinate in it.
inline DisplayMesh tessellateInUnit(const MixedSolid& m, int perTurn, double& unit, double* span = nullptr) {
  DisplayMesh out; const double PI = std::acos(-1.0), TAU = 2 * PI;
  auto dotd = [](const double* x, const double* y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; };
  auto crossd = [](const double* x, const double* y, double* o) { o[0] = x[1] * y[2] - x[2] * y[1]; o[1] = x[2] * y[0] - x[0] * y[2]; o[2] = x[0] * y[1] - x[1] * y[0]; };
  auto norm = [&](double* x) { double l = std::sqrt(dotd(x, x)); for (int k = 0; k < 3; ++k) x[k] /= l; };
  struct Cy { double c[3], ah[3], e1[3], e2[3], r; };  // per cylinder: base point, unit axis, radial frame, radius
  std::vector<Cy> cys;
  for (const Cylinder& cy : m.cyls) {
    Cy x; Conic ref = planeCylinder(Plane{cy.a, dot(cy.a, cy.c)}, cy);
    for (int k = 0; k < 3; ++k) { x.c[k] = cy.c[k].toDouble(); x.ah[k] = cy.a[k].toDouble(); x.e1[k] = ref.u[k].toDouble(); x.e2[k] = ref.w[k].toDouble(); }
    norm(x.ah); norm(x.e1); norm(x.e2); x.r = std::sqrt(cy.r2.toDouble());
    cys.push_back(x);
  }
  struct Fr { double C[3], p[3], q[3], n[3], d; };
  auto frame = [&](int ci) {
    const Conic& k = m.conics[ci]; const Plane& pl = m.conicPlane[ci]; Fr f; double lu = 0, lw = 0;
    for (int x = 0; x < 3; ++x) { lu += std::pow(k.u[x].toDouble(), 2); lw += std::pow(k.w[x].toDouble(), 2); }
    for (int x = 0; x < 3; ++x) {
      f.C[x] = k.center[x].toDouble();
      f.p[x] = k.u[x].toDouble() * std::sqrt(k.semiMinor2.toDouble() / lu); f.q[x] = k.w[x].toDouble() * std::sqrt(k.semiMajor2.toDouble() / lw);
      f.n[x] = pl.n[x].toDouble();
    }
    f.d = pl.d.toDouble();
    return f;
  };
  // The unit of length (detail::sizeUnit). All the fixed steps and bounds below that are lengths (areas, ...) are in
  // this unit (its square, ...); those that are angles or parameters of a patch stay as they are.
  // (When it is not given it is set below, once the edges can be sampled, before anything uses it.)
  double U = unit > 0 ? unit : 1, U2 = U * U;
  auto tri = [&](const double* a, const double* b, const double* cc, const double* na, const double* nb, const double* nc, int fi, bool curved) {
    double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v[3] = {cc[0] - a[0], cc[1] - a[1], cc[2] - a[2]}, x[3];
    crossd(u, v, x);
    if (dotd(x, x) < 1e-24 * U2 * U2) return;
    for (const double* p : {a, b, cc}) for (int k = 0; k < 3; ++k) out.pos.push_back(p[k]);
    for (const double* p : {na, nb, nc}) for (int k = 0; k < 3; ++k) out.nrm.push_back(p[k]);
    out.face.push_back(fi); out.curved.push_back(curved);
  };
  auto line = [&](const double* a, const double* b) { for (int k = 0; k < 3; ++k) out.lines.push_back(a[k]); for (int k = 0; k < 3; ++k) out.lines.push_back(b[k]); };
  // An arc between two faces on patches that pass smoothly into each other - a seam of one surface, the line between
  // two spans of a spline - is no edge to the eye, and no line is drawn along it: the surface is one there. Told from the
  // two patches' normals at three points of the arc (parallel within a degree).
  std::map<int, char> smoothSeam; std::map<int, std::vector<int>> arcFaces;
  auto isSmoothSeam = [&](int arcId) {
    const auto it = smoothSeam.find(arcId); if (it != smoothSeam.end()) return it->second != 0;
    const MixedSolid::ToricArc& arc = m.torics.at((size_t)arcId); char smooth = 0;
    if (arc.onPatch.size() == 2 && arc.onPatch[0].st.size() == arc.onPatch[1].st.size() && arc.onPatch[0].st.size() >= 3) {
      smooth = 1;
      for (size_t at : {arc.onPatch[0].st.size() / 4, arc.onPatch[0].st.size() / 2, 3 * arc.onPatch[0].st.size() / 4}) {
        double n[2][3];
        for (int w = 0; w < 2 && smooth; ++w) {
          const BezierPatch& bp = m.patches.at((size_t)arc.onPatch[(size_t)w].patch); const Q sv = Q::fromDouble(std::min(1.0, std::max(0.0, arc.onPatch[(size_t)w].st[at][0]))), tv = Q::fromDouble(std::min(1.0, std::max(0.0, arc.onPatch[(size_t)w].st[at][1])));
          // (the tangents by differences of exact points: this runs three times per arc)
          const double h = 1e-4; auto P = [&](double ds, double dt) { const H4 x = bp.evalH(Q::fromDouble(std::min(1.0, std::max(0.0, sv.toDouble() + ds))), Q::fromDouble(std::min(1.0, std::max(0.0, tv.toDouble() + dt)))); const double w4 = x[3].toDouble(); return std::array<double, 3>{x[0].toDouble() / w4, x[1].toDouble() / w4, x[2].toDouble() / w4}; };
          const auto a0 = P(-h, 0), a1 = P(h, 0), b0 = P(0, -h), b1 = P(0, h); double du[3], dv[3]; for (int k = 0; k < 3; ++k) { du[k] = a1[(size_t)k] - a0[(size_t)k]; dv[k] = b1[(size_t)k] - b0[(size_t)k]; }
          crossd(du, dv, n[w]); const double l = std::sqrt(dotd(n[w], n[w])); if (!(l > 1e-14 * U2)) { smooth = 0; break; } for (int k = 0; k < 3; ++k) n[w][k] /= l;
        }
        if (smooth && std::fabs(dotd(n[0], n[1])) < 0.99985) smooth = 0;  // (a degree)
      }
    }
    smoothSeam[arcId] = smooth; return smooth != 0;
  };

  // The sample points of an edge. Every face that uses the edge takes exactly these points (joined by straight chords),
  // so that neighbouring faces meet without gaps.
  std::vector<size_t>* toricIdx = nullptr;  // set by a face on a patch around its calls of edgePts
  auto edgePts = [&](const HalfEdge& e) {
    std::vector<std::array<double, 3>> pts;
    if (e.kind == EKind::Line) { pts.push_back({m.verts[e.from].p[0], m.verts[e.from].p[1], m.verts[e.from].p[2]}); pts.push_back({m.verts[e.to].p[0], m.verts[e.to].p[1], m.verts[e.to].p[2]}); return pts; }
    if (e.kind == EKind::Toric) {  // the stored sample points, thinned out for coarse meshes (the same points for every face along the arc)
      const auto& all = m.torics.at(e.conic).pts;
      // (points closer than 1e-5 of the unit of length to the one before are left out: a very short arc carries as many sample points as a long one)
      auto far = [&](const std::array<double, 3>& x) { const auto& l = pts.back(); return std::fabs(x[0] - l[0]) + std::fabs(x[1] - l[1]) + std::fabs(x[2] - l[2]) > 1e-5 * U; };
      std::vector<size_t> idx;  // (which of the stored points: a face on a patch takes its parameters at the same ones)
      // Thinned by how much the arc turns: a stored point is kept when the chords since the last kept one have turned by
      // 90 / perTurn degrees (3.75 at the default 24) - a fixed stride of 384 / perTurn drew a quarter of a rim with four
      // chords. Decided from the arc alone, in its stored order: the same points for every face along it.
      { const double step = std::max(1.0, 90.0 / std::max(1, perTurn)) * 0.017453292519943295; double turned = 0; size_t last = 0;
        auto dirOf = [&](size_t i, double* d) { double l = 0; for (int k = 0; k < 3; ++k) { d[k] = all[i + 1][k] - all[i][k]; l += d[k] * d[k]; } l = std::sqrt(l); if (l > 0) for (int k = 0; k < 3; ++k) d[k] /= l; return l > 0; };
        pts.push_back(all[0]); idx.push_back(0);
        for (size_t i = 1; i + 1 < all.size(); ++i) {
          double a[3], b2[3]; if (dirOf(i - 1, a) && dirOf(i, b2)) turned += std::acos(std::max(-1.0, std::min(1.0, a[0] * b2[0] + a[1] * b2[1] + a[2] * b2[2])));
          if ((turned >= step || i - last >= 64) && far(all[i])) { pts.push_back(all[i]); idx.push_back(i); turned = 0; last = i; }
        } }
      for (size_t i = all.size(); i < all.size(); ++i) if (pts.empty() || far(all[i])) { pts.push_back(all[i]); idx.push_back(i); }
      if (!far(all.back()) && pts.size() > 1) { pts.pop_back(); idx.pop_back(); }
      if (pts.size() < 2 || far(all.back())) { pts.push_back(all.back()); idx.push_back(all.size() - 1); }
      if (e.from > e.to) { std::reverse(pts.begin(), pts.end()); std::reverse(idx.begin(), idx.end()); }
      if (toricIdx) *toricIdx = idx;
      return pts;
    }
    if (e.kind == EKind::Quartic) {  // sampled along the rulings of the first cylinder of the pair, from the vertex with the smaller number
      const auto& pr = m.quartics.at(e.conic); detail::QuarticD qd(m, pr[0], pr[1], e.mid);
      const int lo = std::min(e.from, e.to), hi = std::max(e.from, e.to); double th0, dth;
      qd.range(m.verts[lo].p, m.verts[hi].p, m.verts[e.mid].p, th0, dth);
      int steps = std::max(4, 2 * (int)std::ceil(std::fabs(dth) / (TAU / perTurn)));
      auto at = [&](double sp, double* x) { qd.point(th0 + dth * sp * sp * (3 - 2 * sp), x); };
      for (int i = 0; i <= steps; ++i) { double x[3]; at((double)i / steps, x); pts.push_back({x[0], x[1], x[2]}); }
      for (int k = 0; k < 3; ++k) { pts.front()[k] = m.verts[lo].p[k]; pts.back()[k] = m.verts[hi].p[k]; }
      // Those steps follow the angle about the first surface of the pair alone. Where the other one is the one that
      // bends - a pin of the radius 2 cut by a cylinder of the radius 50: the curve goes half around the pin within 5
      // degrees of the large cylinder - they drew half a turn with four chords, at any number of facets (2026-12-07).
      // The curve itself is followed (16 points per step, and no fewer than four per facet of a full turn), and three
      // things are measured along it: how far the normal of either surface turns, and how far the curve's own
      // direction does. Where one of the chords above takes more than a facet (a full turn / perTurn) of any of the
      // three, the points are placed anew: at equal shares of the largest of the three (and a part that grows evenly
      // with the length), as many as it takes for no chord to exceed a facet. Then a chord lies no further from either
      // surface than a facet of that surface does. Decided from the curve alone, from its vertex with the smaller
      // number: the same points for every face along it. Where the steps above are fine enough they stay as they are.
      { const int sub = std::max(16, (4 * perTurn + steps - 1) / steps), M = steps * sub; std::vector<std::array<double, 3>> F((size_t)M + 1); bool finite = true;
        for (int i = 0; i <= M && finite; ++i) { double x[3]; at((double)i / M, x); F[(size_t)i] = {x[0], x[1], x[2]}; finite = std::isfinite(x[0]) && std::isfinite(x[1]) && std::isfinite(x[2]); }
        if (finite) {
          F.front() = pts.front(); F.back() = pts.back();
          std::vector<double> S((size_t)M + 1, 0.0);
          for (int i = 0; i < M; ++i) { double l = 0; for (int k = 0; k < 3; ++k) l += (F[(size_t)i + 1][k] - F[(size_t)i][k]) * (F[(size_t)i + 1][k] - F[(size_t)i][k]); S[(size_t)i + 1] = S[(size_t)i] + std::sqrt(l); }
          const double L = S[(size_t)M];
          if (L > 0 && std::isfinite(L)) {
            const int nc = (int)m.cyls.size(), ns = (int)m.sphs.size();
            auto normalOn = [&](int si, const double* x, double* nn) {  // the unit normal of surface si of the solid (cylinders, then spheres, then cones) at x; false: none there (an apex)
              if (si < nc) { const Cy& c = cys[(size_t)si]; double v[3]; for (int k = 0; k < 3; ++k) v[k] = x[k] - c.c[k]; const double hh = dotd(v, c.ah); for (int k = 0; k < 3; ++k) nn[k] = v[k] - hh * c.ah[k]; }
              else if (si < nc + ns) { const Sphere& sp = m.sphs.at((size_t)(si - nc)); for (int k = 0; k < 3; ++k) nn[k] = x[k] - sp.c[k].toDouble(); }
              else { const Cone& co = m.cones.at((size_t)(si - nc - ns)); double v[3], ah[3]; for (int k = 0; k < 3; ++k) { v[k] = x[k] - co.v[k].toDouble(); ah[k] = co.a[k].toDouble(); } norm(ah); const double hh = dotd(v, ah), k2 = co.k.toDouble(); for (int k = 0; k < 3; ++k) nn[k] = v[k] - (1 + k2) * hh * ah[k]; }
              const double l = std::sqrt(dotd(nn, nn)); if (!(l > 1e-12 * L)) return false; for (int k = 0; k < 3; ++k) nn[k] /= l; return true;
            };
            auto angle = [&](const double* x, const double* y) { return std::acos(std::max(-1.0, std::min(1.0, dotd(x, y)))); };
            // per piece of the fine polyline: the turn of the two normals between its ends, and of the curve (half of the turn at either end)
            std::vector<double> C[3]; for (auto& c : C) c.assign((size_t)M + 1, 0.0);
            { std::vector<double> turn((size_t)M + 1, 0.0); double prev[3] = {0, 0, 0}; bool havePrev = false;
              // (The direction is taken over pieces no shorter than 1e-4 of the curve. The points are close together at the
              // curve's ends - the parameter slows down there - and where the curve crosses a line along which the two
              // surfaces touch its points are only good to about 1e-8: over chords of that length the direction is noise,
              // which was counted as bending - 10.5 radians for a curve that turns 4 - and drew the points together
              // there, 1e-8 apart, on which the faces' meshes did not close at 256 facets. tests_cone found it.)
              int anchor = 0;
              for (int i = 0; i < M; ++i) {
                double d[3], l = 0; for (int k = 0; k < 3; ++k) { d[k] = F[(size_t)i + 1][k] - F[(size_t)anchor][k]; l += d[k] * d[k]; }
                l = std::sqrt(l); if (!(l > 1e-4 * L)) continue;
                for (int k = 0; k < 3; ++k) d[k] /= l;
                if (havePrev) turn[(size_t)anchor] = angle(prev, d);
                for (int k = 0; k < 3; ++k) prev[k] = d[k]; havePrev = true; anchor = i + 1;
              }
              for (int i = 0; i < M; ++i) C[2][(size_t)i + 1] = C[2][(size_t)i] + 0.5 * (turn[(size_t)i] + turn[(size_t)i + 1]); }
            for (int w = 0; w < 2; ++w) {
              double last[3]; bool haveLast = false;
              for (int i = 0; i <= M; ++i) {
                double nn[3]; const bool ok = normalOn(pr[(size_t)w], F[(size_t)i].data(), nn);
                if (i) C[w][(size_t)i] = C[w][(size_t)i - 1] + (ok && haveLast ? angle(last, nn) : 0.0);
                if (ok) { for (int k = 0; k < 3; ++k) last[k] = nn[k]; haveLast = true; }
              }
            }
            const double facet = TAU / std::max(1, perTurn); double worst = 0;
            for (int i = 0; i < steps; ++i) for (const auto& c : C) worst = std::max(worst, c[(size_t)(i + 1) * sub] - c[(size_t)i * sub]);
            if (worst > facet * (1 + 1e-9)) {
              std::vector<double> G((size_t)M + 1, 0.0);
              for (int i = 0; i < M; ++i) { double w = 0; for (const auto& c : C) w = std::max(w, c[(size_t)i + 1] - c[(size_t)i]); G[(size_t)i + 1] = G[(size_t)i] + w; }
              const double total = G[(size_t)M];
              const int count = std::max(steps, std::min(M / 2, (int)std::ceil(1.35 * total / facet)));
              for (int i = 0; i <= M; ++i) G[(size_t)i] += 0.35 * total * S[(size_t)i] / L;
              std::vector<std::array<double, 3>> fresh; fresh.push_back(pts.front()); int i = 0;
              for (int k = 1; k < count; ++k) {
                const double want = G[(size_t)M] * k / count; while (i + 1 < M && G[(size_t)i + 1] < want) ++i;
                const double span = G[(size_t)i + 1] - G[(size_t)i], fr = span > 0 ? std::max(0.0, std::min(1.0, (want - G[(size_t)i]) / span)) : 0; double x[3];
                at((i + fr) / M, x); fresh.push_back({x[0], x[1], x[2]});
              }
              fresh.push_back(pts.back());
              // (kept only if no two of the new points are much closer than their share of the curve - a twentieth of
              // it: closer than that is not what a bend of the curve asks for at this fineness, and the faces' meshes
              // are not made for it. Otherwise the points stay as they were.)
              double shortest = 1e300;
              for (size_t q = 0; q + 1 < fresh.size(); ++q) { double l = 0; for (int k = 0; k < 3; ++k) l += (fresh[q + 1][k] - fresh[q][k]) * (fresh[q + 1][k] - fresh[q][k]); shortest = std::min(shortest, std::sqrt(l)); }
              if (shortest >= 0.05 * L / count) pts = fresh;
            }
          }
        } }
      if (e.from != lo) std::reverse(pts.begin(), pts.end());
      return pts;
    }
    if (openConic(m.conics[e.conic].type)) {
      // an arc of a hyperbola or a parabola: X(x) = C + U x + W y(x), sampled from the vertex with the smaller number,
      // evenly in asinh(x / sqrt(alpha)) (that is evenly along the hyperbola's own parameter)
      const Conic& k = m.conics[e.conic]; double C[3], U[3], W[3], uu = 0, ww = 0;
      for (int i = 0; i < 3; ++i) { uu += std::pow(k.u[i].toDouble(), 2); ww += std::pow(k.w[i].toDouble(), 2); }
      for (int i = 0; i < 3; ++i) { C[i] = k.center[i].toDouble(); U[i] = k.u[i].toDouble() / uu; W[i] = k.w[i].toDouble() / ww; }
      const double al = k.alpha.toDouble(), be = k.beta.toDouble(), sa = std::sqrt(al); const bool hyp = k.type == ConicType::Hyperbola;
      const int lo = std::min(e.from, e.to), hi = std::max(e.from, e.to);
      auto par = [&](const double* x) { double v = 0; for (int i = 0; i < 3; ++i) v += (x[i] - C[i]) * U[i] * uu; return std::asinh(v / sa); };
      const double s0 = par(m.verts[lo].p), s1 = par(m.verts[hi].p);
      int steps = std::max(2, std::min(4 * perTurn, (int)std::ceil(std::fabs(s1 - s0) * perTurn / 6)));
      for (int i = 0; i <= steps; ++i) {
        double x = sa * std::sinh(s0 + (s1 - s0) * i / steps), y = hyp ? std::sqrt(be * (1 + x * x / al)) : be + x * x / al;
        pts.push_back({C[0] + U[0] * x + W[0] * y, C[1] + U[1] * x + W[1] * y, C[2] + U[2] * x + W[2] * y});
      }
      for (int i = 0; i < 3; ++i) { pts.front()[i] = m.verts[lo].p[i]; pts.back()[i] = m.verts[hi].p[i]; }
      if (e.from != lo) std::reverse(pts.begin(), pts.end());
      return pts;
    }
    Fr fr = frame(e.conic); double t0 = 0, dt = TAU;
    auto ang = [&](const double* x) { double v[3] = {x[0] - fr.C[0], x[1] - fr.C[1], x[2] - fr.C[2]}; return std::atan2(dotd(v, fr.q) / dotd(fr.q, fr.q), dotd(v, fr.p) / dotd(fr.p, fr.p)); };
    if (e.kind == EKind::Arc) {
      const double* xa = m.verts[e.rev ? e.to : e.from].p; const double* xb = m.verts[e.rev ? e.from : e.to].p;
      t0 = ang(xa); dt = arcSweep(ang(xb) - t0, e);  // (ends that coincide in doubles: the exact keys say sliver or whole turn)
    }
    int steps = std::max(e.kind == EKind::Closed ? 3 : 1, (int)std::ceil(dt / (TAU / perTurn)));
    for (int i = 0; i <= steps; ++i) { double t = t0 + dt * i / steps; pts.push_back({fr.C[0] + fr.p[0] * std::cos(t) + fr.q[0] * std::sin(t), fr.C[1] + fr.p[1] * std::cos(t) + fr.q[1] * std::sin(t), fr.C[2] + fr.p[2] * std::cos(t) + fr.q[2] * std::sin(t)}); }
    if (e.kind == EKind::Arc) {  // the end points are the vertices themselves
      const double* xa = m.verts[e.rev ? e.to : e.from].p; const double* xb = m.verts[e.rev ? e.from : e.to].p;
      for (int k = 0; k < 3; ++k) { pts.front()[k] = xa[k]; pts.back()[k] = xb[k]; }
    } else pts.back() = pts.front();
    if (e.rev) std::reverse(pts.begin(), pts.end());  // in the direction the face runs along it
    return pts;
  };

  if (!(unit > 0)) {
    // (only what bounds a face: a vertex that no edge uses, the whole ellipse of an arc - a cone cut nearly along a
    // ruling has ellipses a hundred times its size - or the whole sphere of a small cap would make the unit too large,
    // and then triangles are dropped as degenerate)
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    auto reach = [&](const double* c, double r) { for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], c[k] - r); hi[k] = std::max(hi[k], c[k] + r); } };
    for (const MFace& f : m.faces) {
      for (const auto& l : f.loops) for (const auto& e : l) {
        if (e.kind == EKind::Toric) { for (const auto& x : m.torics.at(e.conic).pts) reach(x.data(), 0); }
        else for (const auto& x : edgePts(e)) reach(x.data(), 0);
      }
      if (!f.loops.empty() || f.planar) continue;
      if (f.tor >= 0) { const Torus& t = m.tori.at(f.tor); const double c[3] = {t.c[0].toDouble(), t.c[1].toDouble(), t.c[2].toDouble()}; reach(c, (t.R + t.r).toDouble()); }
      else if (f.sph >= 0) { const Sphere& sp = m.sphs.at(f.sph); const double c[3] = {sp.c[0].toDouble(), sp.c[1].toDouble(), sp.c[2].toDouble()}; reach(c, std::sqrt(sp.r2.toDouble())); }
    }
    if (lo[0] <= hi[0]) U = detail::sizeUnit(lo, hi);
    if (span) { span[0] = span[1] = 0; if (lo[0] <= hi[0]) for (int k = 0; k < 3; ++k) { span[0] = std::max(span[0], hi[k] - lo[k]); span[1] = std::max(span[1], std::max(std::fabs(lo[k]), std::fabs(hi[k]))); } }
    U2 = U * U; unit = U;
  }
  for (size_t fi = 0; fi < m.faces.size(); ++fi) {
    const MFace& f = m.faces[fi];
    std::vector<detail::Seg2> segs;
    if (f.planar) {
      double n[3] = {f.pl.n[0].toDouble(), f.pl.n[1].toDouble(), f.pl.n[2].toDouble()};
      double dd = f.pl.d.toDouble() / dotd(n, n), O[3] = {n[0] * dd, n[1] * dd, n[2] * dd};
      norm(n);
      int ml = 0; for (int k = 1; k < 3; ++k) if (std::fabs(n[k]) < std::fabs(n[ml])) ml = k;
      double ax[3] = {ml == 0 ? 1.0 : 0.0, ml == 1 ? 1.0 : 0.0, ml == 2 ? 1.0 : 0.0}, b1[3], b2[3];
      crossd(n, ax, b1); norm(b1); crossd(n, b1, b2);
      auto to2 = [&](const double* x, double& u, double& v) { double w[3] = {x[0] - O[0], x[1] - O[1], x[2] - O[2]}; u = dotd(w, b1); v = dotd(w, b2); };
      for (const auto& l : f.loops)
        for (const auto& e : l) {
          std::vector<std::array<double, 3>> pts = edgePts(e);
          for (size_t i = 0; i + 1 < pts.size(); ++i) {
            detail::Seg2 s; to2(pts[i].data(), s.x0, s.y0); to2(pts[i + 1].data(), s.x1, s.y1);
            segs.push_back(s); line(pts[i].data(), pts[i + 1].data());
          }
        }
      auto P = [&](double x, double y, double* o) { for (int k = 0; k < 3; ++k) o[k] = O[k] + x * b1[k] + y * b2[k]; };
      detail::trapezoidize(segs, {}, [&](double a, double la, double ha, double b, double lb, double hb, int, int) {
        double p0[3], p1[3], p2[3], p3[3]; P(a, la, p0); P(b, lb, p1); P(b, hb, p2); P(a, ha, p3);
        tri(p0, p1, p2, n, n, n, (int)fi, false); tri(p0, p2, p3, n, n, n, (int)fi, false);
      }, U, U);
    } else {
      // A sliver: a curved face with one loop, much thinner than it is long (two curves that nearly coincide - a
      // cylinder touching a plane inside a sphere leaves one 5e-5 wide). The chords of its two sides cross each other
      // in any chart, and the chart mesh left openings at its tips. It is meshed as a zip between its two sides
      // instead, from one tip to the other: exactly the boundary's own chords, so it closes with its neighbours.
      // A face that is thin and bends across - the rounding of a long edge: a quarter of a cylinder of the radius 0.006,
      // 1.2 long - is no such sliver: zipped from side to side by straight chords it was drawn as the chamfer of that
      // edge, at any number of facets, and the mesh closed around 4 % less volume (2026-12-07). Where the surface's
      // normal turns by more than a facet (a full turn / perTurn) between the two ends of a triangle of the zip, the
      // face goes to the chart like any other, and the zip is kept ready: the chart's triangles are checked against
      // the face's boundary (they must close with it, by the same count as meshGaps), and where they do not - the case
      // the zip was made for - they are taken back and the zip is used, as it was.
      int loopSide = 0;  // (a sphere face with one loop: +1 the face is the side the loop runs counter-clockwise about, -1 the other side - all the rest of the sphere)
      std::function<void()> zipInstead; std::vector<std::array<double, 3>> zipLoop; size_t zipMark[5] = {0, 0, 0, 0, 0};
      if (f.loops.size() == 1) {
        std::vector<std::array<double, 3>> P;
        for (const auto& e : f.loops[0]) { auto pts = edgePts(e); for (size_t i = 0; i + 1 < pts.size(); ++i) P.push_back(pts[i]); }
        const size_t n = P.size();
        auto dist = [&](size_t i, size_t j) { double r = 0; for (int k = 0; k < 3; ++k) r += (P[i][k] - P[j][k]) * (P[i][k] - P[j][k]); return std::sqrt(r); };
        if (n >= 3) {
          size_t a = 0, b = 0;  // the two tips: far apart (from any point the farthest, and from that one the farthest again)
          for (size_t i = 1; i < n; ++i) if (dist(0, i) > dist(0, a)) a = i;
          for (size_t i = 0; i < n; ++i) if (dist(a, i) > dist(a, b)) b = i;
          std::vector<size_t> A, B;  // the two sides, both from tip a to tip b
          for (size_t i = a;; i = (i + 1) % n) { A.push_back(i); if (i == b) break; }
          for (size_t i = a;; i = (i + n - 1) % n) { B.push_back(i); if (i == b) break; }
          std::vector<double> la(A.size(), 0), lb(B.size(), 0);
          for (size_t i = 1; i < A.size(); ++i) la[i] = la[i - 1] + dist(A[i - 1], A[i]);
          for (size_t i = 1; i < B.size(); ++i) lb[i] = lb[i - 1] + dist(B[i - 1], B[i]);
          std::vector<std::array<size_t, 3>> T; double width = 0; size_t i = 0, j = 0;
          while (i + 1 < A.size() || j + 1 < B.size()) {
            const bool stepA = j + 1 >= B.size() || (i + 1 < A.size() && la[i + 1] / std::max(la.back(), 1e-300) <= lb[j + 1] / std::max(lb.back(), 1e-300));
            if (stepA) { T.push_back({A[i], A[i + 1], B[j]}); ++i; } else { T.push_back({A[i], B[j + 1], B[j]}); ++j; }
          }
          // how far the two sides are apart: from every point of one to the polyline of the other
          auto toChain = [&](size_t pi, const std::vector<size_t>& C) {
            double best = 1e300;
            for (size_t k = 0; k + 1 < C.size(); ++k) {
              double u[3], v[3], uu = 0, uv = 0; for (int c = 0; c < 3; ++c) { u[c] = P[C[k + 1]][c] - P[C[k]][c]; v[c] = P[pi][c] - P[C[k]][c]; uu += u[c] * u[c]; uv += u[c] * v[c]; }
              const double fr = uu > 0 ? std::max(0.0, std::min(1.0, uv / uu)) : 0; double r = 0; for (int c = 0; c < 3; ++c) r += (v[c] - fr * u[c]) * (v[c] - fr * u[c]);
              best = std::min(best, std::sqrt(r));
            }
            return best;
          };
          for (size_t pi : A) width = std::max(width, toChain(pi, B));
          for (size_t pi : B) width = std::max(width, toChain(pi, A));
          // (on a sphere a loop has two sides, and the face may be the large one - a ball united with a block whose corner
          // sticks out by a hair: the sphere but for a thin triangle. The face lies to the left of its loop seen from
          // the side its normal points to: it is the thin side only when the loop runs counter-clockwise about its own middle.)
          bool thinSide = true;
          if (f.sph >= 0) {
            const Sphere& sp0 = m.sphs.at(f.sph); double G[3] = {0, 0, 0}, Nl[3] = {0, 0, 0};
            for (size_t i2 = 0; i2 < n; ++i2) for (int k = 0; k < 3; ++k) G[k] += P[i2][k] / (double)n;
            for (size_t i2 = 0; i2 < n; ++i2) { const size_t j2 = (i2 + 1) % n; double u[3], v[3], w[3]; for (int k = 0; k < 3; ++k) { u[k] = P[i2][k] - G[k]; v[k] = P[j2][k] - G[k]; } crossd(u, v, w); for (int k = 0; k < 3; ++k) Nl[k] += w[k]; }
            double out = 0; for (int k = 0; k < 3; ++k) out += Nl[k] * (G[k] - sp0.c[k].toDouble());
            thinSide = out * (f.outward ? 1.0 : -1.0) > 0;
            loopSide = thinSide ? 1 : -1;
          }
          if (thinSide && A.size() >= 2 && B.size() >= 2 && width <= 0.02 * dist(a, b)) {
            auto zip = [&, P, T]() {
              for (const auto& l : f.loops) for (const auto& e : l) { auto pts = edgePts(e); for (size_t k = 0; k + 1 < pts.size(); ++k) line(pts[k].data(), pts[k + 1].data()); }
              for (const auto& t : T) {
                if (t[0] == t[1] || t[1] == t[2] || t[0] == t[2]) continue;
                double u[3], v[3], nn[3]; for (int k = 0; k < 3; ++k) { u[k] = P[t[1]][k] - P[t[0]][k]; v[k] = P[t[2]][k] - P[t[0]][k]; }
                crossd(u, v, nn); const double ln = std::sqrt(dotd(nn, nn)); if (ln > 0) for (int k = 0; k < 3; ++k) nn[k] /= ln;
                tri(P[t[0]].data(), P[t[1]].data(), P[t[2]].data(), nn, nn, nn, (int)fi, true);
              }
            };
            // how far the surface's normal turns across the zip (the largest angle between the normals at two corners of one of its triangles)
            double bend = 0;
            std::vector<std::array<double, 3>> N(n); std::vector<char> okN(n, 0);
            if (f.patch >= 0) {
              // (on a patch: the normals at the parameters that the arcs store for the boundary's points)
              const BezierPatch& bp = m.patches.at(f.patch); const auto pw = bp.power();
              std::vector<std::vector<double>> cf[4];
              for (int k = 0; k < 4; ++k) { cf[k].assign(bp.du + 1, std::vector<double>(bp.dv + 1)); for (int a2 = 0; a2 <= bp.du; ++a2) for (int b2 = 0; b2 <= bp.dv; ++b2) cf[k][a2][b2] = pw[k][a2][b2].toDouble(); }
              std::vector<std::array<double, 2>> st; bool allArcs = true;
              for (const auto& e : f.loops[0]) {
                if (e.kind != EKind::Toric) { allArcs = false; break; }
                std::vector<size_t> idx; toricIdx = &idx; const auto pts = edgePts(e); toricIdx = nullptr;
                HalfEdge stored = e; if (stored.from > stored.to) std::swap(stored.from, stored.to);
                const auto all = patchParams(m, f.patch, stored);
                for (size_t q = 0; q + 1 < pts.size(); ++q) st.push_back(all.at(idx[q]));
              }
              if (allArcs && st.size() == n)
                for (size_t q = 0; q < n; ++q) {
                  const double sv = st[q][0], tv = st[q][1]; double v[4], vs[4], vt[4];
                  for (int k = 0; k < 4; ++k) {
                    v[k] = vs[k] = vt[k] = 0;
                    for (int a2 = bp.du; a2 >= 0; --a2) {
                      double r = 0, rt = 0;
                      for (int b2 = bp.dv; b2 >= 0; --b2) { rt = rt * tv + r; r = r * tv + cf[k][a2][b2]; }
                      vs[k] = vs[k] * sv + v[k]; v[k] = v[k] * sv + r; vt[k] = vt[k] * sv + rt;
                    }
                  }
                  double Xs[3], Xt[3], nn[3];
                  for (int k = 0; k < 3; ++k) { const double X = v[k] / v[3]; Xs[k] = (vs[k] - X * vs[3]) / v[3]; Xt[k] = (vt[k] - X * vt[3]) / v[3]; }
                  crossd(Xs, Xt, nn); const double l = std::sqrt(dotd(nn, nn)), ls = std::sqrt(dotd(Xs, Xs)), lt = std::sqrt(dotd(Xt, Xt));
                  if (!(l > 1e-9 * ls * lt) || !std::isfinite(l)) continue;  // (a side of the patch that is a point: no normal there)
                  N[q] = {nn[0] / l, nn[1] / l, nn[2] / l}; okN[q] = 1;
                }
            } else {
              std::function<bool(const double*, double*)> normalOf;
              if (f.tor >= 0) {
                const Torus& To = m.tori.at(f.tor); const double R = To.R.toDouble(); std::array<double, 3> c, ah;
                for (int k = 0; k < 3; ++k) { c[(size_t)k] = To.c[k].toDouble(); ah[(size_t)k] = To.a[k].toDouble(); }
                norm(ah.data());
                normalOf = [=](const double* x, double* nn) { double w[3], rad[3]; for (int k = 0; k < 3; ++k) w[k] = x[k] - c[(size_t)k]; const double z = dotd(w, ah.data()); for (int k = 0; k < 3; ++k) rad[k] = w[k] - z * ah[(size_t)k]; const double rho = std::sqrt(dotd(rad, rad)); if (!(rho > 0)) return false; for (int k = 0; k < 3; ++k) nn[k] = (rho - R) * rad[k] / rho + z * ah[(size_t)k]; return true; };
              } else if (f.cone >= 0) {
                const Cone& co = m.cones.at(f.cone); const double k2 = co.k.toDouble(); std::array<double, 3> c, ah;
                for (int k = 0; k < 3; ++k) { c[(size_t)k] = co.v[k].toDouble(); ah[(size_t)k] = co.a[k].toDouble(); }
                norm(ah.data());
                normalOf = [=](const double* x, double* nn) { double v[3]; for (int k = 0; k < 3; ++k) v[k] = x[k] - c[(size_t)k]; const double hh = dotd(v, ah.data()); for (int k = 0; k < 3; ++k) nn[k] = v[k] - (1 + k2) * hh * ah[(size_t)k]; return true; };
              } else if (f.sph >= 0) {
                const Sphere& sp1 = m.sphs.at(f.sph); const std::array<double, 3> c = {sp1.c[0].toDouble(), sp1.c[1].toDouble(), sp1.c[2].toDouble()};
                normalOf = [=](const double* x, double* nn) { for (int k = 0; k < 3; ++k) nn[k] = x[k] - c[(size_t)k]; return true; };
              } else {
                const Cy cyl = cys.at(f.cyl);
                normalOf = [=](const double* x, double* nn) { double v[3]; for (int k = 0; k < 3; ++k) v[k] = x[k] - cyl.c[k]; const double hh = dotd(v, cyl.ah); for (int k = 0; k < 3; ++k) nn[k] = v[k] - hh * cyl.ah[k]; return true; };
              }
              for (size_t q = 0; q < n; ++q) { double nn[3]; if (!normalOf(P[q].data(), nn)) continue; const double l = std::sqrt(dotd(nn, nn)); if (!(l > 1e-9 * U)) continue; N[q] = {nn[0] / l, nn[1] / l, nn[2] / l}; okN[q] = 1; }
            }
            for (const auto& t : T) for (int e2 = 0; e2 < 3; ++e2) { const size_t p0 = t[(size_t)e2], p1 = t[(size_t)(e2 + 1) % 3]; if (p0 == p1 || !okN[p0] || !okN[p1]) continue; bend = std::max(bend, std::acos(std::max(-1.0, std::min(1.0, dotd(N[p0].data(), N[p1].data()))))); }
            if (!(bend > TAU / std::max(1, perTurn) * (1 + 1e-9))) { zip(); continue; }
            zipInstead = zip; zipLoop = P;
            zipMark[0] = out.pos.size(); zipMark[1] = out.nrm.size(); zipMark[2] = out.face.size(); zipMark[3] = out.curved.size(); zipMark[4] = out.lines.size();
          }
        }
      }
      // Curved faces are meshed in a chart (angle, height) or (longitude, latitude). The boundary is the polygon of the
      // edges' sample points; where the chart cuts a boundary segment, the mesh vertex is put on the 3D chord.
      const double sgn = f.outward ? 1.0 : -1.0;
      struct Seg3 { double x0, x1, P0[3], P1[3]; bool flat; };
      std::vector<Seg3> seg3;
      auto addSeg = [&](double t0, double h0, double dt, double h1, const double* A, const double* B) {
        if (std::fabs(dt) < 1e-14) return;
        double a = std::fmod(t0, TAU); if (a < 0) a += TAU; double b = a + dt;
        auto push = [&](double xa, double ya, double xb, double yb, double fa, double fb) {
          segs.push_back({xa, ya, xb, yb}); Seg3 s; s.x0 = xa; s.x1 = xb; s.flat = false;
          for (int k = 0; k < 3; ++k) { s.P0[k] = A[k] + (B[k] - A[k]) * fa; s.P1[k] = A[k] + (B[k] - A[k]) * fb; }
          seg3.push_back(s);
        };
        if (b > TAU) { double fr = (TAU - a) / dt, hm = h0 + (h1 - h0) * fr; push(a, h0, TAU, hm, 0, fr); push(0, hm, b - TAU, h1, fr, 1); }
        else if (b < 0) { double fr = (0 - a) / dt, hm = h0 + (h1 - h0) * fr; push(a, h0, 0, hm, 0, fr); push(TAU, hm, b + TAU, h1, fr, 1); }
        else push(a, h0, b, h1, 0, 1);
      };
      auto corner = [&](int si, double x, double* o) {
        const Seg3& s = seg3[si];
        if (s.flat) return false;
        double fr = (x - s.x0) / (s.x1 - s.x0);
        for (int k = 0; k < 3; ++k) o[k] = s.P0[k] + (s.P1[k] - s.P0[k]) * fr;
        return true;
      };
      std::vector<double> grid;
      for (int i = 0; i <= perTurn; ++i) grid.push_back(TAU * i / perTurn);
      // boundary segments along a chart line that are curved in space (meridians of a torus): on that line the mesh uses
      // their end points instead of its own rows
      struct Upright { double x, y0, y1, P0[3], P1[3]; };
      std::vector<Upright> uprights;
      auto emitTri = [&](const double* a, const double* b, const double* cc, const double* na, const double* nb, const double* nc) {
        if (sgn > 0) tri(a, b, cc, na, nb, nc, (int)fi, true); else tri(a, cc, b, na, nc, nb, (int)fi, true);
      };
      // Strips between consecutive chart lines. All strips that touch a chart line use the same vertices on it
      // (boundary points of any strip, and for spheres the fixed circles of latitude), so the strips fit together.
      struct Vx { double y, p[3], n[3]; bool fixed; };  // fixed: a point of the boundary
      // (a face that knows its normal from the place in the chart - a face on a patch - says so here: a vertex on a chord of
      // the boundary lies a little off the surface, and a normal looked up by its position is that of some sample nearby,
      // which shows as streaks along every edge. Empty: the normal is asked for by position, as the other faces do.)
      std::function<void(double, double, double*)> normalInChart;
      // uy: the unit of the chart's second coordinate - the unit of length where it is a height (cylinder, cone), 1 where it is an angle or a parameter
      auto meshChart = [&](const std::function<void(double, double, double*)>& surfPoint, const std::function<void(const double*, double*)>& normalAtPos, const std::vector<double>& rows, double uy = 1) {
        const double ey = 1e-9 * uy, same2 = 1e-16 * U2;  // the same height in the chart; the same point in space (squared)
        auto normalAt = [&](const double* P, double* n, double x, double y) { if (normalInChart) normalInChart(x, y, n); else normalAtPos(P, n); };
        struct Trap { double a, la, ha, b, lb, hb; int lo, hi; };
        std::vector<Trap> traps;
        detail::trapezoidize(segs, grid, [&](double a, double la, double ha, double b, double lb, double hb, int lo, int hi) { traps.push_back({a, la, ha, b, lb, hb, lo, hi}); }, 1, uy);
        std::map<long long, std::pair<double, std::vector<Vx>>> col;  // chart lines, merged when they differ only by rounding
        auto colOf = [&](double x) -> std::vector<Vx>& { auto& c = col[std::llround(x * 1e9)]; c.first = x; return c.second; };
        auto addCorner = [&](double x, double y, int si) { Vx v; v.y = y; v.fixed = true; if (!corner(si, x, v.p)) surfPoint(x, y, v.p); normalAt(v.p, v.n, x, y); colOf(x).push_back(v); };
        for (const Trap& t : traps) { addCorner(t.a, t.la, t.lo); addCorner(t.a, t.ha, t.hi); addCorner(t.b, t.lb, t.lo); addCorner(t.b, t.hb, t.hi); }
        {  // the chart lines at 0 and at a full turn are the same line on the surface: both get the boundary points of either
          auto c0 = col.find(0), c1 = col.find(std::llround(TAU * 1e9));
          if (c0 != col.end() && c1 != col.end()) { std::vector<Vx> a = c0->second.second; c0->second.second.insert(c0->second.second.end(), c1->second.second.begin(), c1->second.second.end()); c1->second.second.insert(c1->second.second.end(), a.begin(), a.end()); }
        }
        for (auto& [xk, xv] : col) {
          const double x = xv.first; std::vector<Vx>& v = xv.second;
          for (double y : rows) {
            bool covered = false;
            for (const Upright& u : uprights) if (std::fabs(u.x - x) < 1e-9 && y > std::min(u.y0, u.y1) - ey && y < std::max(u.y0, u.y1) + ey) covered = true;
            if (covered) continue;
            Vx g; g.y = y; g.fixed = false; surfPoint(x, y, g.p); normalAt(g.p, g.n, x, y); v.push_back(g);
          }
          for (const Upright& u : uprights) if (std::fabs(u.x - x) < 1e-9) for (int side = 0; side < 2; ++side) { Vx g; g.y = side ? u.y1 : u.y0; g.fixed = true; for (int k = 0; k < 3; ++k) g.p[k] = side ? u.P1[k] : u.P0[k]; normalAt(g.p, g.n, x, g.y); v.push_back(g); }
          std::stable_sort(v.begin(), v.end(), [](const Vx& p, const Vx& q) { return p.y < q.y; });
          std::vector<Vx> u;
          for (const Vx& p : v) {
            if (!u.empty() && p.y - u.back().y < ey) {
              // the same place in the chart again. Boundary points win over grid points; two boundary points stay both if they
              // differ in space (where the chords of two curves cross in the chart, each chord has its own point)
              const Vx& o = u.back(); const double d2 = (p.p[0] - o.p[0]) * (p.p[0] - o.p[0]) + (p.p[1] - o.p[1]) * (p.p[1] - o.p[1]) + (p.p[2] - o.p[2]) * (p.p[2] - o.p[2]);
              if (p.fixed && o.fixed && d2 > same2) { bool dup = false; for (size_t k = u.size(); k-- > 0 && p.y - u[k].y < ey && !dup;) { const Vx& w = u[k]; dup = (p.p[0] - w.p[0]) * (p.p[0] - w.p[0]) + (p.p[1] - w.p[1]) * (p.p[1] - w.p[1]) + (p.p[2] - w.p[2]) * (p.p[2] - w.p[2]) <= same2; } if (!dup) u.push_back(p); continue; }
              if (p.fixed && !o.fixed) u.back() = p;
              continue;
            }
            u.push_back(p);
          }
          v = std::move(u);
        }
        // Where chords cross, the thin strip between them up to the crossing is turned inside out: there the bounding
        // segments run the other way round than everywhere else on the face, and its triangles are emitted reversed.
        auto runs = [&](const Trap& t) {
          auto fw = [&](int si) { return segs[si].x1 > segs[si].x0; };
          if (!seg3[t.lo].flat) return fw(t.lo) ? 1 : -1;
          if (!seg3[t.hi].flat) return fw(t.hi) ? -1 : 1;
          return 0;
        };
        double vote = 0;
        for (const Trap& t : traps) vote += runs(t) * (t.b - t.a) * ((t.ha - t.la) + (t.hb - t.lb));
        for (const Trap& t : traps) {
          const bool inverted = runs(t) * vote < 0 && !seg3[t.lo].flat && !seg3[t.hi].flat && (segs[t.lo].x1 > segs[t.lo].x0) != (segs[t.hi].x1 > segs[t.hi].x0);
          // one side of the strip: the corner on the lower segment, the points of the chart line strictly in between, the corner on the upper segment
          auto chain = [&](double x, double l, double h) {
            std::vector<Vx> ch; Vx lo, hi; lo.y = l; hi.y = h; lo.fixed = hi.fixed = true;
            if (!corner(t.lo, x, lo.p)) surfPoint(x, l, lo.p);
            if (!corner(t.hi, x, hi.p)) surfPoint(x, h, hi.p);
            normalAt(lo.p, lo.n, x, l); normalAt(hi.p, hi.n, x, h);
            ch.push_back(lo);
            for (const Vx& p : colOf(x)) if (p.y > l + ey && p.y < h - ey) ch.push_back(p);
            const double d2 = (lo.p[0] - hi.p[0]) * (lo.p[0] - hi.p[0]) + (lo.p[1] - hi.p[1]) * (lo.p[1] - hi.p[1]) + (lo.p[2] - hi.p[2]) * (lo.p[2] - hi.p[2]);
            if (ch.size() > 1 || d2 > same2) ch.push_back(hi);
            return ch;
          };
          auto L = chain(t.a, t.la, t.ha), Rc = chain(t.b, t.lb, t.hb);
          size_t i = 0, j = 0;
          while (i + 1 < L.size() || j + 1 < Rc.size()) {
            if (j + 1 >= Rc.size() || (i + 1 < L.size() && L[i + 1].y <= Rc[j + 1].y)) { if (inverted) emitTri(L[i].p, L[i + 1].p, Rc[j].p, L[i].n, L[i + 1].n, Rc[j].n); else emitTri(L[i].p, Rc[j].p, L[i + 1].p, L[i].n, Rc[j].n, L[i + 1].n); ++i; }
            else { if (inverted) emitTri(L[i].p, Rc[j + 1].p, Rc[j].p, L[i].n, Rc[j + 1].n, Rc[j].n); else emitTri(L[i].p, Rc[j].p, Rc[j + 1].p, L[i].n, Rc[j].n, Rc[j + 1].n); ++j; }
          }
        }
      };
      if (f.patch >= 0) {
        // (M5) the patch's own square: x = s scaled so that the chart lines fall on the mesh's grid, y = t. The boundary is
        // the arcs' sample points at their stored parameters; a boundary segment along a line s = const is curved in
        // space, so the chart line there takes the boundary's own points (as on the meridians of a torus).
        const BezierPatch& bp = m.patches.at(f.patch); const auto pw = bp.power();
        std::vector<std::vector<double>> cf[4];
        for (int k = 0; k < 4; ++k) { cf[k].assign(bp.du + 1, std::vector<double>(bp.dv + 1)); for (int a = 0; a <= bp.du; ++a) for (int b = 0; b <= bp.dv; ++b) cf[k][a][b] = pw[k][a][b].toDouble(); }
        // How fine: by how much the surface turns. The normal is followed along lines of the patch both ways; a line
        // along s that turns by A degrees in all gets A / step columns, step = 90 / perTurn degrees (3.75 at the default
        // 24; never fewer than 4, never more than 96) - and likewise the rows. A fixed 8 x 8 per patch, as it was, drew
        // a vase's quarter with 11 degrees between neighbours, and a loft's wall as a few flat panels.
        int cols = 4, nrows = 4; const double sx = 1;  // x = s
        auto eval = [&](double sv, double tv, double* X, double* n) {
          double v[4], vs[4], vt[4];
          for (int k = 0; k < 4; ++k) {
            v[k] = vs[k] = vt[k] = 0;
            for (int a = bp.du; a >= 0; --a) {
              double r = 0, rt = 0;
              for (int b = bp.dv; b >= 0; --b) { rt = rt * tv + r; r = r * tv + cf[k][a][b]; }
              vs[k] = vs[k] * sv + v[k]; v[k] = v[k] * sv + r; vt[k] = vt[k] * sv + rt;
            }
          }
          double Xs[3], Xt[3];
          for (int k = 0; k < 3; ++k) { X[k] = v[k] / v[3]; Xs[k] = (vs[k] - X[k] * vs[3]) / v[3]; Xt[k] = (vt[k] - X[k] * vt[3]) / v[3]; }
          if (n) { crossd(Xs, Xt, n); const double ln = std::sqrt(dotd(n, n)); if (ln > 1e-300) for (int k = 0; k < 3; ++k) n[k] *= sgn / ln; }
        };
        std::vector<double> colAt, rowAt;  // where the chart lines and the rows go, in (0, 1) and at 0 and 1
        { const int NS = 32; std::vector<std::array<double, 3>> nn((size_t)(NS + 1) * (NS + 1)); std::vector<char> okN(nn.size(), 0);
          for (int i = 0; i <= NS; ++i) for (int j = 0; j <= NS; ++j) { double X[3], n[3] = {0, 0, 0}; eval((i + 0.5 * (i == 0) - 0.5 * (i == NS)) / NS, (j + 0.5 * (j == 0) - 0.5 * (j == NS)) / NS, X, n); const double l = std::sqrt(dotd(n, n)); if (l > 0.5) { nn[(size_t)i * (NS + 1) + j] = {n[0], n[1], n[2]}; okN[(size_t)i * (NS + 1) + j] = 1; } }
          auto turn = [&](size_t a, size_t b2) { if (!okN[a] || !okN[b2]) return 0.0; const double c = nn[a][0] * nn[b2][0] + nn[a][1] * nn[b2][1] + nn[a][2] * nn[b2][2]; return std::acos(std::max(-1.0, std::min(1.0, c))) * 57.29577951308232; };
          // per step along s (along t): the most the normal turns there on any of the lines across
          std::vector<double> dS(NS, 0.0), dT(NS, 0.0);
          for (int i = 0; i < NS; ++i) for (int j = 0; j <= NS; ++j) { dS[(size_t)i] = std::max(dS[(size_t)i], turn((size_t)i * (NS + 1) + j, (size_t)(i + 1) * (NS + 1) + j)); dT[(size_t)i] = std::max(dT[(size_t)i], turn((size_t)j * (NS + 1) + i, (size_t)j * (NS + 1) + i + 1)); }
          const double step = std::max(1.0, 90.0 / std::max(1, perTurn));
          // lines at equal shares of (the turning + a part that grows evenly): close together where the surface bends
          // sharply - the nose of a lofted section - and not too far apart where it is flat
          auto place = [&](const std::vector<double>& dv, int& count, std::vector<double>& at) {
            double total = 0; for (double x : dv) total += x;
            count = std::max(4, std::min(96, (int)std::ceil(total / step)));
            std::vector<double> cum(NS + 1, 0.0); const double even = std::max(total, 1e-9) * 0.35 / NS;
            for (int i = 0; i < NS; ++i) cum[(size_t)i + 1] = cum[(size_t)i] + dv[(size_t)i] + even;
            at.clear(); at.push_back(0);
            for (int k = 1; k < count; ++k) { const double want = cum[(size_t)NS] * k / count; int i = 0; while (i + 1 < NS && cum[(size_t)i + 1] < want) ++i; const double f = (want - cum[(size_t)i]) / (cum[(size_t)i + 1] - cum[(size_t)i]); at.push_back((i + f) / NS); }
            at.push_back(1);
          };
          place(dS, cols, colAt); place(dT, nrows, rowAt); }
        // the normal at a mesh vertex is asked for by its position: the parameters of the points handed out are remembered
        std::vector<std::array<double, 5>> known;  // x, y, z, s, t
        auto remember = [&](const double* X, double sv, double tv) { known.push_back({X[0], X[1], X[2], sv, tv}); };
        auto chartSeg = [&](double s0, double t0, double s1, double t1, const double* A, const double* B) {
          if (std::fabs(s1 - s0) < 1e-12) { if (std::fabs(t1 - t0) < 1e-12) return; Upright u; u.x = s0 * sx; u.y0 = t0; u.y1 = t1; for (int k = 0; k < 3; ++k) { u.P0[k] = A[k]; u.P1[k] = B[k]; } uprights.push_back(u); return; }
          segs.push_back({s0 * sx, t0, s1 * sx, t1}); Seg3 s3; s3.x0 = s0 * sx; s3.x1 = s1 * sx; s3.flat = false;
          for (int k = 0; k < 3; ++k) { s3.P0[k] = A[k]; s3.P1[k] = B[k]; }
          seg3.push_back(s3);
        };
        for (const auto& l : f.loops) {
          // (where one edge ends and the next begins at different parameters, a side collapsed to a point lies between
          // them - a pole: a segment of the square whose two ends are one point of space)
          std::vector<std::array<double, 2>> firstSt, lastSt; std::vector<std::array<double, 3>> lastP;
          for (const auto& e : l) {
            HalfEdge stored = e; if (stored.from > stored.to) std::swap(stored.from, stored.to);
            const auto all = patchParams(m, f.patch, stored);
            firstSt.push_back(e.from > e.to ? all.back() : all.front()); lastSt.push_back(e.from > e.to ? all.front() : all.back());
            lastP.push_back({m.verts[e.to].p[0], m.verts[e.to].p[1], m.verts[e.to].p[2]});
          }
          for (size_t k = 0; k < l.size(); ++k) { const auto& a = lastSt[k]; const auto& b = firstSt[(k + 1) % l.size()]; chartSeg(a[0], a[1], b[0], b[1], lastP[k].data(), lastP[k].data()); }
        }
        for (const auto& l : f.loops)
          for (const auto& e : l) {
            if (e.kind != EKind::Toric) throw std::logic_error("tessellate: an edge of a face on a patch that is not a named arc");
            std::vector<size_t> idx; toricIdx = &idx; auto pts = edgePts(e); toricIdx = nullptr;
            HalfEdge stored = e; if (stored.from > stored.to) std::swap(stored.from, stored.to);  // (the parameters in the order in which the arc stores them: idx counts in that order)
            const auto all = patchParams(m, f.patch, stored);
            for (size_t i = 0; i < pts.size(); ++i) remember(pts[i].data(), all.at(idx[i])[0], all.at(idx[i])[1]);
            for (size_t i = 0; i + 1 < pts.size(); ++i) {
              const double s0 = all[idx[i]][0], t0 = all[idx[i]][1], s1 = all[idx[i + 1]][0], t1 = all[idx[i + 1]][1];
              if (i == 0) arcFaces[e.conic].push_back((int)fi);
              if (!isSmoothSeam(e.conic)) line(pts[i].data(), pts[i + 1].data());
              chartSeg(s0, t0, s1, t1, pts[i].data(), pts[i + 1].data());
            }
          }
        std::vector<double> rows; const int nr = std::max(2, nrows);
        for (size_t k = 1; k + 1 < rowAt.size(); ++k) rows.push_back(rowAt[k]);
        // (the rows also pass through the points of the boundary where it runs along a line s = const - a seam, a side of
        // the patch: the strip beside such a side then has the same heights on both of its sides, and is cut into even
        // quadrilaterals instead of a zigzag of slivers between two different sets of heights)
        { std::vector<double> fixedY; for (const Upright& u : uprights) for (double y : {u.y0, u.y1}) if (y > 1e-9 && y < 1 - 1e-9) fixedY.push_back(y);
          std::sort(fixedY.begin(), fixedY.end()); fixedY.erase(std::unique(fixedY.begin(), fixedY.end(), [](double a, double b2) { return std::fabs(a - b2) < 1e-9; }), fixedY.end());
          // (every height of the boundary is a row; an even row closer than 0.6 of a row to one of them gives way)
          std::vector<double> ys = fixedY;
          for (double y : rows) { bool near = false; for (double b2 : fixedY) if (std::fabs(b2 - y) <= 0.6 / nr) near = true; if (!near) ys.push_back(y); }
          std::sort(ys.begin(), ys.end()); rows = ys; }
        normalInChart = [&](double x, double y, double* n) { double X[3]; eval(x / sx, y, X, n); };
        // (likewise the chart lines: the boundary's own points along the sides t = const are lines already - thinned by the
        // same angle - and a line of the even set closer than 0.6 of a column to one of them is left out)
        { std::vector<double> bx; for (const detail::Seg2& sg2 : segs) { bx.push_back(sg2.x0); bx.push_back(sg2.x1); }
          std::sort(bx.begin(), bx.end()); std::vector<double> keep;
          for (double x : colAt) { const auto it = std::lower_bound(bx.begin(), bx.end(), x); double dmin = 1e300; if (it != bx.end()) dmin = std::min(dmin, *it - x); if (it != bx.begin()) dmin = std::min(dmin, x - *(it - 1)); if (x <= 0 || x >= 1 || dmin > 0.6 / std::max(1, cols)) keep.push_back(x); }
          colAt = keep; }
        const std::vector<double> turnGrid = grid; grid = colAt;  // (this face's own chart lines; the lines by angle are put back below)
        meshChart([&](double x, double y, double* o) { eval(x / sx, y, o, nullptr); remember(o, x / sx, y); },
                  [&](const double* x, double* n) {
                    size_t best = 0; double bd = 1e300;
                    for (size_t i = known.size(); i-- > 0;) { const double d = std::fabs(known[i][0] - x[0]) + std::fabs(known[i][1] - x[1]) + std::fabs(known[i][2] - x[2]); if (d < bd) { bd = d; best = i; if (d == 0) break; } }
                    double X[3]; eval(known[best][3], known[best][4], X, n);
                  }, rows);
        grid = turnGrid; normalInChart = nullptr;
      } else
      if (f.tor >= 0) {
        // (angle about the axis, angle around the tube). A face with a boundary lies inside one patch of the chart (faces
        // are cut along the seams), so the second angle has a gap, and the chart is cut there.
        const Torus& T = m.tori.at(f.tor); const double R = T.R.toDouble(), r = T.r.toDouble();
        double c[3], ah[3], e1[3], e2[3];
        for (int k = 0; k < 3; ++k) { c[k] = T.c[k].toDouble(); ah[k] = T.a[k].toDouble(); }
        norm(ah);
        { int ml = 0; for (int k = 1; k < 3; ++k) if (std::fabs(ah[k]) < std::fabs(ah[ml])) ml = k; double ax[3] = {ml == 0 ? 1.0 : 0.0, ml == 1 ? 1.0 : 0.0, ml == 2 ? 1.0 : 0.0}; crossd(ah, ax, e1); norm(e1); crossd(ah, e1, e2); }
        auto chart = [&](const double* x, double& th, double& ph) { double w[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}; const double u = dotd(w, e1), v = dotd(w, e2); th = std::atan2(v, u); ph = std::atan2(dotd(w, ah), std::sqrt(u * u + v * v) - R); };
        double ph0 = 0;
        auto near = [&](double a, double ref) { while (a - ref > PI) a -= TAU; while (a - ref < -PI) a += TAU; return a; };
        {  // the face does not go all the way around the tube (it lies in one patch): the chart is cut in the middle of the widest gap between its boundary points
          std::vector<double> phs; for (const auto& l : f.loops) for (const auto& e : l) for (const auto& x : edgePts(e)) { double t, ph; chart(x.data(), t, ph); phs.push_back(ph); }
          std::sort(phs.begin(), phs.end());
          double gap = -1, cut = PI;
          for (size_t i = 0; i < phs.size(); ++i) { const double a = phs[i], b = i + 1 < phs.size() ? phs[i + 1] : phs[0] + TAU; if (b - a > gap) { gap = b - a; cut = 0.5 * (a + b); } }
          ph0 = cut + PI; while (ph0 > PI) ph0 -= TAU;
        }
        for (const auto& l : f.loops)
          for (const auto& e : l) {
            auto pts = edgePts(e);
            for (size_t i = 0; i + 1 < pts.size(); ++i) {
              double t0, p0, t1, p1; chart(pts[i].data(), t0, p0); chart(pts[i + 1].data(), t1, p1);
              p0 = near(p0, ph0); p1 = near(p1, ph0);
              double dl = t1 - t0; while (dl > PI) dl -= TAU; while (dl < -PI) dl += TAU;
              if (std::fabs(dl) < 1e-12) {
                double a = std::fmod(t0, TAU); if (a < 0) a += TAU;
                for (double xx : {a, a < 1e-9 ? TAU : a > TAU - 1e-9 ? 0.0 : -1.0}) if (xx >= 0) { Upright u; u.x = xx; u.y0 = p0; u.y1 = p1; for (int k = 0; k < 3; ++k) { u.P0[k] = pts[i][k]; u.P1[k] = pts[i + 1][k]; } uprights.push_back(u); }
              }
              addSeg(t0, p0, dl, p1, pts[i].data(), pts[i + 1].data()); line(pts[i].data(), pts[i + 1].data());
            }
          }
        if (f.loops.empty()) for (double y : {-PI, PI}) { segs.push_back({0, y, TAU, y}); Seg3 s3; s3.x0 = 0; s3.x1 = TAU; s3.flat = true; seg3.push_back(s3); }
        std::vector<double> rows;
        for (int k = -perTurn; k <= perTurn; ++k) rows.push_back(TAU * k / perTurn);
        meshChart([&](double th, double ph, double* o) { for (int k = 0; k < 3; ++k) o[k] = c[k] + (R + r * std::cos(ph)) * (e1[k] * std::cos(th) + e2[k] * std::sin(th)) + r * std::sin(ph) * ah[k]; },
                  [&](const double* x, double* n) {
                    double w[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}; const double u = dotd(w, e1), v = dotd(w, e2), rho = std::sqrt(u * u + v * v), z = dotd(w, ah);
                    for (int k = 0; k < 3; ++k) n[k] = (rho - R) * (u * e1[k] + v * e2[k]) / rho + z * ah[k];
                    const double ln = std::sqrt(dotd(n, n)); for (int k = 0; k < 3; ++k) n[k] *= sgn / ln;
                  }, rows);
      } else if (f.cone >= 0) {
        // (angle, distance from the apex along the axis). Every ruling ends in the apex: where the boundary leaves a
        // chart line open at the bottom (a pointed cone, or rulings that meet in the apex), the line h = 0 closes it.
        const Cone& co = m.cones.at(f.cone); Conic ref = coneConic(Plane{co.a, dot(co.a, co.v) + dot(co.a, co.a)}, co);
        double c[3], ah[3], e1[3], e2[3]; const double sk = std::sqrt(co.k.toDouble());
        for (int k = 0; k < 3; ++k) { c[k] = co.v[k].toDouble(); ah[k] = co.a[k].toDouble(); e1[k] = ref.u[k].toDouble(); e2[k] = ref.w[k].toDouble(); }
        norm(ah); norm(e1); norm(e2);
        auto chart = [&](const double* x, double& th, double& h) { double v[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}; th = std::atan2(dotd(v, e2), dotd(v, e1)); h = dotd(v, ah); };
        for (const auto& l : f.loops)
          for (const auto& e : l) {
            auto pts = edgePts(e);
            for (size_t i = 0; i + 1 < pts.size(); ++i) {
              double t0, h0, t1, h1; chart(pts[i].data(), t0, h0); chart(pts[i + 1].data(), t1, h1);
              line(pts[i].data(), pts[i + 1].data());
              if (e.kind == EKind::Line) continue;  // a ruling: an upright line of the chart, it bounds no strip
              double dl = t1 - t0; while (dl > PI) dl -= TAU; while (dl < -PI) dl += TAU;
              addSeg(t0, h0, dl, h1, pts[i].data(), pts[i + 1].data());
            }
          }
        {
          std::vector<double> xs{0, TAU};
          for (const auto& sg : segs) { xs.push_back(sg.x0); xs.push_back(sg.x1); }
          std::sort(xs.begin(), xs.end());
          for (size_t i = 0; i + 1 < xs.size(); ++i) {
            if (xs[i + 1] - xs[i] < 1e-10) continue;
            const double mid = 0.5 * (xs[i] + xs[i + 1]); int cnt = 0;
            for (const auto& sg : segs) if (std::fabs(sg.x1 - sg.x0) > 1e-10 && std::min(sg.x0, sg.x1) < mid && std::max(sg.x0, sg.x1) > mid) ++cnt;
            if (cnt % 2) { segs.push_back({xs[i], 0, xs[i + 1], 0}); Seg3 s3; s3.x0 = xs[i]; s3.x1 = xs[i + 1]; s3.flat = true; seg3.push_back(s3); }
          }
        }
        meshChart([&](double th, double h, double* o) { for (int k = 0; k < 3; ++k) o[k] = c[k] + h * (ah[k] + sk * (e1[k] * std::cos(th) + e2[k] * std::sin(th))); },
                  [&](const double* x, double* n) {
                    double v[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}, hh = dotd(v, ah), ln = 0;
                    for (int k = 0; k < 3; ++k) { n[k] = v[k] - (1 + sk * sk) * hh * ah[k]; ln += n[k] * n[k]; }
                    if (ln < 1e-24 * U2) { for (int k = 0; k < 3; ++k) n[k] = -sgn * ah[k]; return; }
                    for (int k = 0; k < 3; ++k) n[k] *= sgn / std::sqrt(ln);
                  }, {}, U);
      } else if (f.sph >= 0) {
        // (longitude, latitude) about a fixed skew axis; a pole inside the face is closed off by a segment along the chart's edge
        const double HALF = PI / 2;
        const Sphere& sp = m.sphs.at(f.sph); const double R = std::sqrt(sp.r2.toDouble());
        const double c[3] = {sp.c[0].toDouble(), sp.c[1].toDouble(), sp.c[2].toDouble()};
        const double e3[3] = {2.0 / 7, 3.0 / 7, 6.0 / 7}; double e1[3] = {3, -2, 0}, e2[3]; norm(e1); crossd(e3, e1, e2);
        auto chart = [&](const double* x, double& lon, double& lat) {
          double v[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]};
          lon = std::atan2(dotd(v, e2), dotd(v, e1)); lat = std::asin(std::max(-1.0, std::min(1.0, dotd(v, e3) / R)));
        };
        double Z = 0, W = 0;  // closed integrals of -sin(lat) d(lon) and of d(lon), seen from outside
        for (const auto& l : f.loops)
          for (const auto& e : l) {
            auto pts = edgePts(e);
            for (size_t i = 0; i + 1 < pts.size(); ++i) {
              double lon0, lat0, lon1, lat1; chart(pts[i].data(), lon0, lat0); chart(pts[i + 1].data(), lon1, lat1);
              double dl = lon1 - lon0; while (dl > PI) dl -= TAU; while (dl < -PI) dl += TAU;
              addSeg(lon0, lat0, dl, lat1, pts[i].data(), pts[i + 1].data()); line(pts[i].data(), pts[i + 1].data());
              Z += -std::sin(0.5 * (lat0 + lat1)) * dl * sgn; W += dl * sgn;
            }
          }
        // with the 1-form -(sin(lat) + 1) d(lon), which is smooth at the south pole, the integral is negative exactly when the north pole is inside
        bool north = f.loops.empty() || Z - W < -1e-7, south = f.loops.empty() || Z + W < -1e-7;
        // (a very small loop that goes round no pole: both integrals are its solid angle, far below that bound either
        // way - a block's corner sticking 4e-3 out of a ball of radius 10 has 8e-8. Which side the face is on is then
        // read from the loop itself: the rest of the sphere contains both poles.)
        if (f.loops.size() == 1 && loopSide != 0 && std::fabs(W) < 1e-6 && std::fabs(Z) < 1e-6) north = south = loopSide < 0;
        for (int side = 0; side < 2; ++side)
          if (side ? south : north) { double y = side ? -HALF : HALF; segs.push_back({0, y, TAU, y}); Seg3 s; s.x0 = 0; s.x1 = TAU; s.flat = true; seg3.push_back(s); }
        std::vector<double> rows;
        for (int k = 1; k < perTurn / 2; ++k) rows.push_back(-HALF + PI * k / (perTurn / 2));
        meshChart([&](double lon, double lat, double* o) { for (int k = 0; k < 3; ++k) o[k] = c[k] + R * (std::cos(lat) * (e1[k] * std::cos(lon) + e2[k] * std::sin(lon)) + std::sin(lat) * e3[k]); },
                  [&](const double* x, double* n) { double d[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}; double dl = std::sqrt(dotd(d, d)); for (int k = 0; k < 3; ++k) n[k] = sgn * d[k] / dl; }, rows);
      } else {
        const Cy& cyl = cys.at(f.cyl); const double* c = cyl.c; const double* ah = cyl.ah; const double* e1 = cyl.e1; const double* e2 = cyl.e2; const double r = cyl.r;
        auto chart = [&](const double* x, double& th, double& h) { double v[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}; th = std::atan2(dotd(v, e2), dotd(v, e1)); h = dotd(v, ah); };
        for (const auto& l : f.loops)
          for (const auto& e : l) {
            auto pts = edgePts(e);
            for (size_t i = 0; i + 1 < pts.size(); ++i) {
              double t0, h0, t1, h1; chart(pts[i].data(), t0, h0); chart(pts[i + 1].data(), t1, h1);
              double dl = t1 - t0; while (dl > PI) dl -= TAU; while (dl < -PI) dl += TAU;
              addSeg(t0, h0, dl, h1, pts[i].data(), pts[i + 1].data()); line(pts[i].data(), pts[i + 1].data());
            }
          }
        meshChart([&](double th, double h, double* o) { for (int k = 0; k < 3; ++k) o[k] = c[k] + r * (e1[k] * std::cos(th) + e2[k] * std::sin(th)) + h * ah[k]; },
                  [&](const double* x, double* n) { double v[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}, hh = dotd(v, ah), ln = 0; for (int k = 0; k < 3; ++k) { n[k] = v[k] - hh * ah[k]; ln += n[k] * n[k]; } for (int k = 0; k < 3; ++k) n[k] *= sgn / std::sqrt(ln); }, {}, U);
      }
      if (zipInstead) {
        // the chart's triangles of this face, and a fan over its boundary the other way round: together they have no gaps exactly when the triangles close with the boundary
        DisplayMesh own; own.pos.assign(out.pos.begin() + (std::ptrdiff_t)zipMark[0], out.pos.end());
        const size_t nb = zipLoop.size(); double G[3] = {0, 0, 0}, ext = 0;
        for (const auto& x : zipLoop) for (int k = 0; k < 3; ++k) { G[k] += x[(size_t)k] / (double)nb; ext = std::max(ext, std::fabs(x[(size_t)k] - zipLoop[0][(size_t)k])); }
        G[0] += 0.37 * ext; G[1] += 0.61 * ext; G[2] += 0.71 * ext;  // (off the face)
        bool closes = !own.pos.empty();
        if (closes) {
          for (size_t q = 0; q < nb; ++q) { const auto& x0 = zipLoop[q]; const auto& x1 = zipLoop[(q + 1) % nb]; for (int k = 0; k < 3; ++k) own.pos.push_back(x1[(size_t)k]); for (int k = 0; k < 3; ++k) own.pos.push_back(x0[(size_t)k]); for (int k = 0; k < 3; ++k) own.pos.push_back(G[k]); }
          closes = meshGaps(own, 1e-6 * U / detail::sizeUnit(own)) == 0;
        }
        if (closes) ++detail::sliverStats()[0];
        else {
          ++detail::sliverStats()[1];
          out.pos.resize(zipMark[0]); out.nrm.resize(zipMark[1]); out.face.resize(zipMark[2]); out.curved.resize(zipMark[3]); out.lines.resize(zipMark[4]);
          zipInstead();
        }
      }
    }
  }
  { std::vector<int> uf(m.faces.size()); for (size_t k = 0; k < uf.size(); ++k) uf[k] = (int)k;
    std::function<int(int)> find = [&](int x) { return uf[(size_t)x] == x ? x : uf[(size_t)x] = find(uf[(size_t)x]); };
    for (const auto& kv : arcFaces) if (kv.second.size() == 2 && isSmoothSeam(kv.first)) { const int a2 = find(kv.second[0]), b2 = find(kv.second[1]); uf[(size_t)std::max(a2, b2)] = std::min(a2, b2); }
    for (int f2 : out.face) out.group.push_back(find(f2)); }
  return out;
}
// Facets per full turn of the cylinder; 48 to 96 looks smooth.
// The unit of length is that of the mesh itself (detail::sizeUnit of the bounding box of its corners): the mesh is made
// with the unit of the faces' boundaries first, and made again when it turns out to reach further than they do.
inline DisplayMesh tessellate(const MixedSolid& m, int perTurn = 64) {
  double unit = 0; DisplayMesh d = tessellateInUnit(m, perTurn, unit);
  if (!d.face.empty()) { double whole = detail::sizeUnit(d); if (whole != unit) d = tessellateInUnit(m, perTurn, whole); }
  return d;
}
// A planar solid, through the same path.
inline DisplayMesh tessellateDisplay(const Solid& s) {
  return tessellate(toMixed(s));
}

// Surface area of a display mesh (a quick sanity check of a tessellation).
inline double area(const DisplayMesh& d) {
  double a = 0;
  for (size_t t = 0; t + 8 < d.pos.size(); t += 9) {
    const double* p = &d.pos[t]; double u[3] = {p[3] - p[0], p[4] - p[1], p[5] - p[2]}, v[3] = {p[6] - p[0], p[7] - p[1], p[8] - p[2]};
    double x = u[1] * v[2] - u[2] * v[1], y = u[2] * v[0] - u[0] * v[2], z = u[0] * v[1] - u[1] * v[0];
    a += 0.5 * std::sqrt(x * x + y * y + z * z);
  }
  return a;
}
// Volume enclosed by a display mesh (divergence theorem on the triangles).
inline double meshVolume(const DisplayMesh& d) {
  double v = 0;
  for (size_t t = 0; t + 8 < d.pos.size(); t += 9) {
    const double* p = &d.pos[t];
    v += p[0] * (p[4] * p[8] - p[5] * p[7]) - p[1] * (p[3] * p[8] - p[5] * p[6]) + p[2] * (p[3] * p[7] - p[4] * p[6]);
  }
  return v / 6;
}
// Gaps in a display mesh. A triangle edge without a partner is harmless when it runs along other such edges (two
// faces may subdivide the same straight segment differently, which leaves no opening). This counts the edges
// without a partner that are not covered in that way; 0 = watertight.
// tol: in the mesh's unit of length (detail::sizeUnit of its bounding box: 1e-6 of a solid that reaches from -1 to 1).
// As an absolute length it merged all the corners of a small mesh into one point - no edges, so no gaps, whatever the
// mesh (2026-12-07) - and it told the corners of a mesh of the size 2^30 apart by their rounding.
// (Never finer than the doubles of the corners themselves: 2^-40 of the largest coordinate, for a small mesh far from the origin.)
inline size_t meshGaps(const DisplayMesh& d, double tol, std::vector<std::array<double, 6>>* which) {
  { double far = 0; const double u = detail::sizeUnit(d, &far); tol = std::max(tol * u, std::ldexp(far, -40)); }
  using K3 = std::array<long long, 3>;
  auto key = [&](const double* p) { return K3{(long long)std::llround(p[0] / tol), (long long)std::llround(p[1] / tol), (long long)std::llround(p[2] / tol)}; };
  std::map<std::pair<K3, K3>, std::pair<int, std::array<double, 6>>> cnt;
  for (size_t t = 0; t + 8 < d.pos.size(); t += 9)
    for (int e = 0; e < 3; ++e) {
      const double* a = &d.pos[t + 3 * e]; const double* b = &d.pos[t + 3 * ((e + 1) % 3)]; K3 ka = key(a), kb = key(b);
      if (ka == kb) continue;
      bool fwd = ka < kb; auto& x = cnt[fwd ? std::make_pair(ka, kb) : std::make_pair(kb, ka)];
      x.first += fwd ? 1 : -1; x.second = {a[0], a[1], a[2], b[0], b[1], b[2]};
    }
  std::vector<std::array<double, 6>> open;
  for (auto& [k, c] : cnt) if (c.first != 0) open.push_back(c.second);
  auto dist = [](const double* p, const double* s) {  // from p to the segment s[0..2] - s[3..5]
    double u[3] = {s[3] - s[0], s[4] - s[1], s[5] - s[2]}, v[3] = {p[0] - s[0], p[1] - s[1], p[2] - s[2]};
    double uu = u[0] * u[0] + u[1] * u[1] + u[2] * u[2], f = uu > 0 ? std::max(0.0, std::min(1.0, (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / uu)) : 0, r = 0;
    for (int k = 0; k < 3; ++k) r += std::pow(v[k] - f * u[k], 2);
    return std::sqrt(r);
  };
  // The open edges are looked up through a grid (each in every cell that its box, widened by the tolerance, touches;
  // an edge that would fill too many cells goes on a list that is always looked at), so that the count stays close to
  // linear in the number of open edges.
  double blo[3] = {0, 0, 0}, bhi[3] = {0, 0, 0};
  for (size_t i = 0; i < open.size(); ++i) for (int e = 0; e < 2; ++e) for (int k = 0; k < 3; ++k) { const double x = open[i][3 * e + k]; if ((i == 0 && e == 0) || x < blo[k]) blo[k] = x; if ((i == 0 && e == 0) || x > bhi[k]) bhi[k] = x; }
  const int G = std::max(1, std::min(64, (int)std::cbrt((double)open.size())));
  double cw[3]; for (int k = 0; k < 3; ++k) cw[k] = std::max((bhi[k] - blo[k]) / G, 40 * tol);
  auto cellOf = [&](double x, int k) { return std::max(0, std::min(G - 1, (int)std::floor((x - blo[k]) / cw[k]))); };
  std::vector<std::vector<int>> grid((size_t)G * G * G); std::vector<int> wide;
  for (size_t i = 0; i < open.size() && open.size() > 32; ++i) {
    int c0[3], c1[3]; long long cells = 1;
    for (int k = 0; k < 3; ++k) { c0[k] = cellOf(std::min(open[i][k], open[i][3 + k]) - 10 * tol, k); c1[k] = cellOf(std::max(open[i][k], open[i][3 + k]) + 10 * tol, k); cells *= c1[k] - c0[k] + 1; }
    if (cells > 4 * G) { wide.push_back((int)i); continue; }
    for (int x = c0[0]; x <= c1[0]; ++x) for (int y = c0[1]; y <= c1[1]; ++y) for (int z = c0[2]; z <= c1[2]; ++z) grid[((size_t)x * G + y) * G + z].push_back((int)i);
  }
  size_t gaps = 0;
  for (size_t i = 0; i < open.size(); ++i) {
    bool covered = true;
    for (double fr : {0.25, 0.5, 0.75}) {
      double p[3]; bool hit = false;
      for (int k = 0; k < 3; ++k) p[k] = open[i][k] + (open[i][3 + k] - open[i][k]) * fr;
      if (open.size() <= 32) { for (size_t j = 0; j < open.size() && !hit; ++j) hit = j != i && dist(p, open[j].data()) < 10 * tol; }
      else {
        for (size_t w = 0; w < wide.size() && !hit; ++w) hit = wide[w] != (int)i && dist(p, open[wide[w]].data()) < 10 * tol;
        const auto& cell = grid[((size_t)cellOf(p[0], 0) * G + cellOf(p[1], 1)) * G + cellOf(p[2], 2)];
        for (size_t w = 0; w < cell.size() && !hit; ++w) hit = cell[w] != (int)i && dist(p, open[cell[w]].data()) < 10 * tol;
      }
      covered = covered && hit;
    }
    if (!covered) { ++gaps; if (which) which->push_back(open[i]); }
  }
  return gaps;
}
// A check of a result in doubles (it can only refuse): the display mesh closes up along every edge - or, where it does
// not (very thin slivers between two curves that touch are beyond the mesher), it still encloses the volume that the
// boundary integrals give.
// (The bound of the volume is 4e-3 of the volume, or of the cube of the mesh's unit of length where the solid is
// thinner than that - not of 1, which let every solid much smaller than the unit pass. A mesh without triangles has no
// gaps, and is not taken for a mesh that closes up.)
// A solid much smaller than its distance from the origin - under 2^-20 of it: the lens of two unit balls whose centres
// are 2 - 1e-30 apart, 1e-15 wide at x = 1 - has no mesh in doubles at all (its corners are a few doubles apart, or the
// same double). This check cannot judge it and lets it pass, as it did while every length was absolute.
inline bool meshSound(const MixedSolid& m) {
  if (m.faces.empty()) return true;
  { double unit = 0, span[2] = {0, 0}; DisplayMesh c = tessellateInUnit(m, 24, unit, span);
    if (span[1] > 0 && !(span[0] > std::ldexp(span[1], -20))) return true;
    if (!c.face.empty()) { double whole = detail::sizeUnit(c); if (whole != unit) c = tessellateInUnit(m, 24, whole); }  // (as tessellate does)
    if (!c.face.empty() && meshGaps(c) == 0) return true; }
  const double v = volume(m); const DisplayMesh d = tessellate(m, 128);
  if (d.face.empty()) return false;
  const double u = detail::sizeUnit(d);
  return std::fabs(meshVolume(d) - v) <= 4e-3 * std::max(u * u * u, std::fabs(v));
}
// What the facets of a mesh with perTurn facets per turn may cost in volume: over the curved faces, the area of the
// face's triangles times the height of a facet over its chord (the sagitta) on that surface - r (1 - cos(pi / n)) on a
// cylinder of the radius r; on a cone with the largest radius that the face reaches; on a sphere with the diagonal of a
// facet (it bends both ways); on a torus the sum for the tube and for the turn about the axis. A mesh whose corners
// lie on the surfaces, no two corners of a triangle more than a facet apart, differs from the solid by no more than
// this. For judges of the mesh (tests, measurements): a mesh that closes may still have another shape - the rounding of a
// long edge was drawn as its chamfer - and then its volume is off by far more than this. Not used by the engine.
// -1: no estimate (a face on a patch, whose facets are placed by how far its normal turns).
// Limits: the chords of a hyperbola or parabola, and of the stored arcs of the generic engine, are placed by other
// rules (not proven to stay within a facet); a solid with a thin wall, or with a surface of a radius much larger than
// itself, has a large estimate against its volume (the facets are steps of the angle).
inline double meshVolumeEstimate(const MixedSolid& m, const DisplayMesh& d, int perTurn) {
  const double PI = std::acos(-1.0), sag = 1 - std::cos(PI / std::max(3, perTurn)), sagDiag = 1 - std::cos(std::sqrt(2.0) * PI / std::max(3, perTurn));
  std::vector<double> ar(m.faces.size(), 0.0), reach(m.faces.size(), 0.0);
  for (size_t t = 0; t < d.face.size(); ++t) {
    const size_t fi = (size_t)d.face[t]; const MFace& f = m.faces.at(fi); const double* p = &d.pos[9 * t];
    const double u[3] = {p[3] - p[0], p[4] - p[1], p[5] - p[2]}, v[3] = {p[6] - p[0], p[7] - p[1], p[8] - p[2]};
    const double x = u[1] * v[2] - u[2] * v[1], y = u[2] * v[0] - u[0] * v[2], z = u[0] * v[1] - u[1] * v[0];
    ar[fi] += 0.5 * std::sqrt(x * x + y * y + z * z);
    if (!f.planar && f.patch < 0 && f.tor < 0 && f.cone >= 0) {  // (a cone: how far from the axis the face reaches)
      const Cone& co = m.cones.at((size_t)f.cone); double a[3], la = 0; for (int k = 0; k < 3; ++k) { a[k] = co.a[k].toDouble(); la += a[k] * a[k]; } la = std::sqrt(la);
      for (int c = 0; c < 3; ++c) { double h = 0; for (int k = 0; k < 3; ++k) h += (p[3 * c + k] - co.v[k].toDouble()) * a[k] / la; reach[fi] = std::max(reach[fi], std::fabs(h) * std::sqrt(co.k.toDouble())); }
    }
  }
  double sum = 0;
  for (size_t fi = 0; fi < m.faces.size(); ++fi) {
    const MFace& f = m.faces[fi]; if (f.planar) continue;
    if (f.patch >= 0) return -1;
    if (f.tor >= 0) { const Torus& t = m.tori.at((size_t)f.tor); sum += ar[fi] * (t.R.toDouble() + 2 * t.r.toDouble()) * sag; }
    else if (f.cone >= 0) sum += ar[fi] * reach[fi] * sag;
    else if (f.sph >= 0) sum += ar[fi] * std::sqrt(m.sphs.at((size_t)f.sph).r2.toDouble()) * sagDiag;
    else sum += ar[fi] * std::sqrt(m.cyls.at((size_t)f.cyl).r2.toDouble()) * sag;
  }
  return sum;
}
inline std::string toObj(const DisplayMesh& d) {
  std::ostringstream o; o.precision(9);
  for (size_t t = 0; t + 2 < d.pos.size(); t += 3) o << "v " << d.pos[t] << " " << d.pos[t + 1] << " " << d.pos[t + 2] << "\n";
  for (size_t t = 0; t < d.pos.size() / 9; ++t) o << "f " << 3 * t + 1 << " " << 3 * t + 2 << " " << 3 * t + 3 << "\n";
  return o.str();
}

}  // namespace geonel::exact
