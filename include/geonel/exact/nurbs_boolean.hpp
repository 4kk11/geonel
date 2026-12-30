// nurbs_boolean.hpp — Booleans of solids bounded by whole free-form patches, built on proved intersection curves
// (M5, N3: second step; the curves are those of nurbs_ssi.hpp).
//
// Two closed solids A and B whose boundaries are whole rational Bezier patches (no caps yet). Nothing here needs an
// implicit equation of a patch, so the degree of the patches does not matter.
//
//   1. The curves in which the two boundaries meet (intersectSurfaces): closed curves, cut into pieces at the seams of
//      both solids. Every piece lies on one patch of A and one patch of B.
//   2. On every patch, the pieces are chords of its parameter square: they run from a point on the square's boundary to
//      another one and do not cross (two boundaries that cross transversally meet in curves without crossings).
//      A patch that holds a whole closed curve inside its square is split in two first, so that only chords remain.
//      The faces of a square cut by chords follow from the ORDER of the chords' ends around the square alone - a
//      comparison of boxes that are apart, nothing else.
//   3. Faces are joined into regions across the seams of their own solid (never across a chord). A region is wholly
//      inside or outside the other solid. Which: beside a chord, by the sign of one number computed with intervals at
//      a point of the chord (the side of the chord on which the face lies, against the other solid's outward normal);
//      for a region without any chord (a whole component of a boundary), by the exact classification of one rational
//      point of it (classifyPoint).
//   4. The result is the set of faces that the operation keeps: its table of faces, edges and vertices (closed? how
//      many shells? genus), and its volume as a number for checking (doubles: flux through the kept faces).
//
// Every decision is a proof or an exact computation; where there is none - the boundaries touch, a curve passes through
// a corner of a patch, two points on a side of a patch cannot be told apart - Unsupported is thrown.
// Assumed, not checked (as everywhere in the NURBS headers): each solid's own boundary does not cross itself.
#pragma once
#include "nurbs_ssi.hpp"
#include "nurbs_point.hpp"
#include <map>
#include <set>

namespace geonel::exact {

struct TrimItem {
  int kind = 0;                 // 0: a piece of a side of the patch; 1: a piece of an intersection curve
  int v0 = -1, v1 = -1;         // its ends: vertices of the result (numbers shared by all faces)
  int side = -1;                // kind 0: the side of the patch (0: t = 0, 1: s = 1, 2: t = 1, 3: s = 0)
  int a = -1, b = -1, curve = -1; bool reversed = false;  // kind 1: the curve of pairs[a][b], run backwards if reversed
  bool alongSeam = false;       // kind 1: the curve runs along a seam of the other solid - the same edge as a kind 0 piece of that solid's faces
};
struct TrimFace {
  int solid = 0, patch = 0;     // which solid (0: A, 1: B) and which of its patches (after the splitting, see NurbsBoolean::patches)
  bool flipped = false;         // the face of the result looks the other way than the solid's own face (B's faces in A - B)
  std::vector<TrimItem> loop;   // its boundary, counter-clockwise in the patch's parameters
  std::vector<std::array<double, 2>> polygon;  // the same loop as a polygon in the parameters (display and the volume)
  std::vector<int> first;       // loop[i] starts at polygon[first[i]] and runs up to the start of the next item (the last one back to polygon[first[0]]);
                                // points before first[0] or between items belong to sides that are a single point (poles): no item
};
struct NurbsBoolean {
  std::vector<BezierPatch> patches[2];  // the patches of A and of B as used (some split)
  std::vector<char> flip[2];
  std::vector<TrimFace> faces;          // the faces of the result
  size_t V = 0, E = 0, F = 0, S = 0;    // vertices, edges, faces, shells
  bool closed = false;                  // every edge is shared by exactly two faces
  long long genus = -1;                      // summed over the shells
  double volume = 0;                    // for checking
  int curves = 0, splits = 0;           // closed curves between the two boundaries; patches split to turn loops into chords
  int regions[2] = {0, 0};              // regions of A's and of B's boundary
  int byPoint = 0;                      // regions classified by a point (they touch no curve)
};

namespace nbool_detail {
using namespace nssi_detail;

// one patch split at s = t (exact), into [0, t] and [t, 1]
inline std::array<BezierPatch, 2> splitS(const BezierPatch& p, const Q& t) {
  BezierPatch L = p, R = p; L.u1 = R.u0 = p.u0 + (p.u1 - p.u0) * t;
  for (int j = 0; j <= p.dv; ++j) {
    std::vector<H4> col(p.du + 1); for (int i = 0; i <= p.du; ++i) col[i] = p.at(i, j);
    std::vector<H4> left(p.du + 1), right(p.du + 1);
    for (int lvl = 0; lvl <= p.du; ++lvl) {
      left[lvl] = col[0]; right[p.du - lvl] = col[p.du - lvl];
      for (int i = 0; i + lvl < p.du; ++i) for (int c = 0; c < 4; ++c) col[i][c] = col[i][c] * (Q(1) - t) + col[i + 1][c] * t;
    }
    for (int i = 0; i <= p.du; ++i) { L.h[(size_t)i * (p.dv + 1) + j] = left[i]; R.h[(size_t)i * (p.dv + 1) + j] = right[i]; }
  }
  return {L, R};
}

inline BezierPatch transposed(const BezierPatch& p) {
  BezierPatch r; r.du = p.dv; r.dv = p.du; r.u0 = p.v0; r.u1 = p.v1; r.v0 = p.u0; r.v1 = p.u1; r.h.resize(p.h.size());
  for (int i = 0; i <= p.du; ++i) for (int j = 0; j <= p.dv; ++j) r.h[(size_t)j * (p.du + 1) + i] = p.at(i, j);
  return r;
}
inline std::array<BezierPatch, 2> splitT(const BezierPatch& p, const Q& t) { const std::array<BezierPatch, 2> h = splitS(transposed(p), t); return {transposed(h[0]), transposed(h[1])}; }
// Splitting one patch leaves its neighbours across the cut sides with an edge that is no longer the edge of one patch.
// So the cut goes on through them: the list of (patch, along s?, value) that cuts patch p at s = t and every patch
// that the cut line runs into, until it comes back, or ends at a pole.
struct Cut { int patch; bool alongS; Q value; };
inline std::vector<Cut> planCut(const std::vector<BezierPatch>& Ps, int p0, const Q& t0) {
  std::vector<Cut> plan{{p0, true, t0}};
  for (int startSide : {0, 2}) {
    int p = p0, sideOut = startSide; Q value = t0;
    for (int guard = 0; guard < (int)Ps.size() + 2; ++guard) {
      const std::vector<H4> c = nsolid_detail::side(Ps[p], sideOut);
      if (nsolid_detail::isPoint(c)) break;
      const Q tau = sideOut == 0 || sideOut == 1 ? value : Q(1) - value;  // the cut on the edge's own parameter
      int p2 = -1, k2 = -1; bool same = false;
      for (int j = 0; j < (int)Ps.size() && p2 < 0; ++j) for (int k = 0; k < 4; ++k) {
        if (j == p && k == sideOut) continue;
        const std::vector<H4> d = nsolid_detail::side(Ps[j], k); if (nsolid_detail::isPoint(d)) continue;
        if (nsolid_detail::sameCurve(c, d)) { p2 = j; k2 = k; same = true; break; }
        if (nsolid_detail::sameCurve(c, nsolid_detail::reversed(d))) { p2 = j; k2 = k; same = false; break; }
      }
      if (p2 < 0) throw Unsupported("booleanClosed: a patch edge without a partner (the solid is not closed)");
      const Q tau2 = same ? tau : Q(1) - tau; const bool s2 = k2 == 0 || k2 == 2; const Q v2 = k2 == 0 || k2 == 1 ? tau2 : Q(1) - tau2;
      bool seen = false; for (const Cut& c2 : plan) if (c2.patch == p2) { if (c2.alongS != s2 || !(c2.value == v2)) throw Unsupported("booleanClosed: a cut line meets a patch twice"); seen = true; }
      if (seen) break;
      plan.push_back({p2, s2, v2}); p = p2; sideOut = (k2 + 2) % 4; value = v2;
    }
  }
  return plan;
}

// doubles: the patch's homogeneous point and its two first derivatives at (s, t)
struct DPatch { int du = 0, dv = 0; std::vector<std::array<double, 4>> h; };
inline DPatch toD(const BezierPatch& p) { DPatch d; d.du = p.du; d.dv = p.dv; for (const H4& x : p.h) d.h.push_back({x[0].toDouble(), x[1].toDouble(), x[2].toDouble(), x[3].toDouble()}); return d; }
inline void evalD(const DPatch& p, double s, double t, double N[4], double Ns[4], double Nt[4]) {
  // de Casteljau in t on every row, keeping the last two points (the derivative), then in s
  std::vector<std::array<double, 4>> val(p.du + 1), dt(p.du + 1);
  for (int i = 0; i <= p.du; ++i) {
    std::vector<std::array<double, 4>> r(p.h.begin() + (size_t)i * (p.dv + 1), p.h.begin() + (size_t)(i + 1) * (p.dv + 1));
    for (int lvl = p.dv; lvl >= 2; --lvl) for (int j = 0; j < lvl; ++j) for (int c = 0; c < 4; ++c) r[j][c] = r[j][c] * (1 - t) + r[j + 1][c] * t;
    for (int c = 0; c < 4; ++c) { if (p.dv >= 1) { dt[i][c] = p.dv * (r[1][c] - r[0][c]); val[i][c] = r[0][c] * (1 - t) + r[1][c] * t; } else { dt[i][c] = 0; val[i][c] = r[0][c]; } }
  }
  auto along = [&](std::vector<std::array<double, 4>> r, double out[4], double* ds) {
    for (int lvl = p.du; lvl >= 2; --lvl) for (int i = 0; i < lvl; ++i) for (int c = 0; c < 4; ++c) r[i][c] = r[i][c] * (1 - s) + r[i + 1][c] * s;
    for (int c = 0; c < 4; ++c) { if (p.du >= 1) { if (ds) ds[c] = p.du * (r[1][c] - r[0][c]); out[c] = r[0][c] * (1 - s) + r[1][c] * s; } else { if (ds) ds[c] = 0; out[c] = r[0][c]; } }
  };
  along(val, N, Ns); along(dt, Nt, nullptr);
}
// X . (X_s x X_t) at (s, t): det[N, N_s, N_t] / W^3 for X = N / W
inline double fluxDensity(const DPatch& p, double s, double t) {
  double N[4], Ns[4], Nt[4]; evalD(p, s, t, N, Ns, Nt);
  const double det = N[0] * (Ns[1] * Nt[2] - Ns[2] * Nt[1]) - N[1] * (Ns[0] * Nt[2] - Ns[2] * Nt[0]) + N[2] * (Ns[0] * Nt[1] - Ns[1] * Nt[0]);
  return det / (N[3] * N[3] * N[3]);
}
// the integral of the flux density over a polygon of the parameter square (counter-clockwise), by Green's theorem:
// the integral over the region of f = the integral around it of (int_0^s f ds) dt
inline double fluxOver(const DPatch& p, const std::vector<std::array<double, 2>>& poly) {
  static const double gx[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
  static const double gw[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620, 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
  auto inner = [&](double s, double t) {  // int_0^s f(x, t) dx, in panels no longer than 1/4
    const int panels = std::max(1, (int)std::ceil(std::fabs(s) * 4)); double sum = 0;
    for (int k = 0; k < panels; ++k) { const double a = s * k / panels, b = s * (k + 1) / panels; for (int i = 0; i < 8; ++i) sum += 0.5 * (b - a) * gw[i] * fluxDensity(p, 0.5 * (a + b) + 0.5 * (b - a) * gx[i], t); }
    return sum;
  };
  double total = 0; const size_t n = poly.size();
  for (size_t i = 0; i < n; ++i) {
    const auto& A = poly[i]; const auto& B = poly[(i + 1) % n]; const double dt = B[1] - A[1];
    if (dt == 0) continue;
    const int panels = std::max(1, (int)std::ceil(std::fabs(dt) * 8));
    for (int k = 0; k < panels; ++k) for (int g = 2; g < 6; ++g) {  // (4 of the 8 nodes would do for short edges; use a 4-point rule)
      static const double hx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526}, hw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
      const double l = (k + 0.5 + 0.5 * hx[g - 2]) / panels;
      total += 0.5 * hw[g - 2] / panels * dt * inner(A[0] + l * (B[0] - A[0]), A[1] + l * dt);
    }
  }
  return total;
}

struct Cross3 { Z v[3]; };
inline Cross3 cross(const Cross3& a, const Cross3& b) { return {{a.v[1] * b.v[2] - a.v[2] * b.v[1], a.v[2] * b.v[0] - a.v[0] * b.v[2], a.v[0] * b.v[1] - a.v[1] * b.v[0]}}; }
inline Z dot(const Cross3& a, const Cross3& b) { return a.v[0] * b.v[0] + a.v[1] * b.v[1] + a.v[2] * b.v[2]; }
// positive multiples of X_s and X_t over a box of the parameters: N_s W - N W_s
inline void tangents(const IPatch& I, const Z& s, const Z& t, Cross3& Xs, Cross3& Xt) {
  const Jet j = jet(I, s, t, 1);
  for (int c = 0; c < 3; ++c) { Xs.v[c] = j.u[c] * j.f[3] - j.f[c] * j.u[3]; Xt.v[c] = j.v[c] * j.f[3] - j.f[c] * j.v[3]; }
}

}  // namespace nbool_detail

// The same solid with every cap replaced by patches: a fan of flat patches from the cap's edges to one point of the cap
// (each: the edge curve at t = 0, drawn straight to the point at t = 1 - a rational patch with the edge's own control
// points, so that its side is exactly the edge of the wall patch and the two are a seam). This needs the cap to be
// star-shaped around the point; checked exactly on the control points (a sufficient condition), refused otherwise.
// variant 1: another choice of the point of the fan for the caps with two edges (below); the same solid.
inline NurbsSolid withoutCaps(const NurbsSolid& S, int variant = 0) {
  using ncut_detail::Unsupported;
  NurbsSolid R; R.patches = S.patches; R.flip.assign(S.patches.size(), 0); for (size_t i = 0; i < S.flip.size() && i < S.patches.size(); ++i) R.flip[i] = S.flip[i];
  for (const NurbsSolid::Cap& cap : S.caps) {
    std::vector<std::vector<H4>> edges; V3 centre(Q(0), Q(0), Q(0)); int count = 0;
    for (const auto& e : cap.edges) { edges.push_back(nsolid_detail::side(S.patches[e.first], e.second)); if (nsolid_detail::isPoint(edges.back())) { edges.pop_back(); continue; } centre = centre + fromH(edges.back().front()); ++count; }
    if (count == 0) throw Unsupported("withoutCaps: a cap without edges");
    centre = centre * (Q(1) / Q(count));
    centre = centre + cap.n * ((cap.d - dot(cap.n, centre)) / dot(cap.n, cap.n));  // (it is in the plane already; this keeps it there exactly)
    // Which way an edge runs around the point, seen along n (+1 or -1; 0: not known to run one way). Two sufficient
    // conditions, both exact:
    //   the control points: n . ((P_i - centre) x (P_k - P_j)) of one sign for all i and j < k;
    //   the curve itself: with the edge X = N / W and M = N - centre W, (X - centre) x X' = (M x M') / W^2, and
    //   n . (M x M') - a polynomial of degree 2m - 1 - has Bernstein coefficients of one sign, the first and the last
    //   not zero. (The first condition rests on zeros for a quarter of a circle around its centre - a control point
    //   straight above the point, a leg of the polygon straight up - and is lost when a file gives the circle a
    //   rounding off; the second is not: the engine's side added it, 2026-12-01, for the caps of Rhino's solids.)
    auto around = [&](const std::vector<H4>& c) -> int {
      std::vector<V3> P; for (const H4& h : c) P.push_back(fromH(h));
      const size_t m = P.size() - 1; if (P.size() < 2) return 0;
      { int sign = 0; bool ok = true;
        for (size_t i = 0; i < P.size() && ok; ++i) for (size_t j = 0; j < P.size() && ok; ++j) for (size_t k = j + 1; k < P.size() && ok; ++k) { const int sg = dot(cap.n, cross(P[i] - centre, P[k] - P[j])).sign(); if (sg == 0) continue; if (sign == 0) sign = sg; else if (sg != sign) ok = false; }
        if (ok && sign != 0 && dot(cap.n, cross(P[0] - centre, P[1] - P[0])).sign() == sign && dot(cap.n, cross(P[m] - centre, P[m] - P[m - 1])).sign() == sign) return sign; }
      for (const H4& h : c) if (h[3].sign() <= 0) return 0;
      std::vector<V3> M; for (const H4& h : c) M.push_back(V3(h[0] - centre[0] * h[3], h[1] - centre[1] * h[3], h[2] - centre[2] * h[3]));
      auto binom = [](size_t n, size_t k) { Q r(1); for (size_t i = 0; i < k; ++i) r = r * Q((long long)(n - i)) / Q((long long)(i + 1)); return r; };
      std::vector<Q> g(2 * m, Q(0));
      for (size_t i = 0; i <= m; ++i) for (size_t j = 0; j < m; ++j) g[i + j] = g[i + j] + binom(m, i) * binom(m - 1, j) * dot(cap.n, cross(M[i], M[j + 1] - M[j]));
      int sign = 0; for (const Q& x : g) { const int sg = x.sign(); if (sg == 0) continue; if (sign == 0) sign = sg; else if (sg != sign) return 0; }
      if (sign == 0 || g.front().sign() != sign || g.back().sign() != sign) return 0;
      return sign;
    };
    // is the cap star-shaped around that point? (the test of the loop below, made for all edges first)
    bool star = true; int common = 0;  // every edge must run the same way around the point (all clockwise or all counter-clockwise)
    auto seenFrom = [&]() { star = true; common = 0; for (const std::vector<H4>& c : edges) { const int sign = around(c); if (common == 0) common = sign; if (sign == 0 || sign != common) star = false; } };
    // The point of the fan is free inside the cap. The middle of the corners is where everything else is, too - the
    // axis of a hole drilled down the middle, the end of another solid's rail, a plane of symmetry: a curve through
    // the point of a fan is a position the Boolean refuses. So the point is moved off the middle, towards the first
    // two corners by a seventh and an eleventh; where the cap is not seen whole from there, the middle it is.
    // (The engine's side, 2026-12-02: the bottom of Rhino's solid of revolution and the end of its pipe, both at the origin.)
    { const V3 middle = centre;
      if (edges.size() >= 2) {
        centre = middle + (fromH(edges[0].front()) - middle) * Q(BigInt(1), BigInt(7)) + (fromH(edges[1].front()) - middle) * Q(BigInt(1), BigInt(11));
        seenFrom();
        if (!star) centre = middle;
      }
      if (centre[0] == middle[0] && centre[1] == middle[1] && centre[2] == middle[2]) seenFrom();
      // A cap with two edges (the end of a tube whose wall is two patches): the point above lies on the chord between
      // the two corners, and the two fans are half discs with both legs on that chord - a plane through the chord (the
      // plane of the wall's two seams, a plane of symmetry) then has two edges and the pole of each fan in it, which
      // the Boolean refuses. The other choice (variant 1, asked for when the first was refused - booleanMany): the
      // point moved off the chord, across it in the cap's plane, by between an 18th and a 9th of the chord (and by
      // less where the cap is not seen whole from there). Any point of the plane from which the cap is star-shaped is
      // a right choice; the doubles here only pick the size of the step.
      if (variant == 1 && edges.size() == 2 && star) {
        const V3 kept = centre; const int keptCommon = common;
        const V3 across = cross(cap.n, fromH(edges[1].front()) - fromH(edges[0].front()));
        int e = 0; (void)std::frexp(std::sqrt(dot(cap.n, cap.n).toDouble()), &e);
        Q step(BigInt(1), BigInt(9)); for (int i = 0; i < (e < 0 ? -e : e); ++i) step = e < 0 ? step * Q(2) : step * Q(BigInt(1), BigInt(2));
        bool moved = false;
        for (int tries = 0; tries < 6 && !moved; ++tries) {
          centre = kept + across * (tries % 2 ? Q(0) - step : step); seenFrom();
          if (star) moved = true; else if (tries % 2) step = step * Q(BigInt(1), BigInt(4));
        }
        if (!moved) { centre = kept; star = true; common = keptCommon; }
      } }
    if (!star) {
      // A cap that is a polygon (every edge a straight segment with equal weights): cut into triangles by clipping ears
      // (exact orientation tests), each triangle a flat patch with one side as its base and the opposite corner as its
      // apex. The legs are straight lines between the same corners as the neighbour's base or leg: seams.
      for (const std::vector<H4>& c : edges) if (c.size() != 2 || c[0][3] != c[1][3]) throw Unsupported("withoutCaps: a cap that is not star-shaped around the middle of its corners and has a curved edge (not yet)");
      struct Corner { V3 p; std::vector<H4> edgeToNext; };  // the loop in the cap's own direction; edgeToNext: the wall's control points of the edge to the next corner (empty: a diagonal)
      std::vector<Corner> poly;
      for (const std::vector<H4>& c : edges) poly.push_back(Corner{fromH(c.back()), c});  // (the wall runs its edge against the cap's direction: it goes from the next corner to this one)
      for (size_t i = 0; i < poly.size(); ++i) if (!isZero(fromH(poly[i].edgeToNext.front()) - poly[(i + 1) % poly.size()].p)) throw Unsupported("withoutCaps: the edges of a cap do not follow each other");
      auto turn = [&](const V3& a, const V3& b, const V3& c) { return dot(cap.n, cross(b - a, c - b)).sign(); };
      { Q area(0); for (size_t i = 0; i < poly.size(); ++i) area = area + dot(cap.n, cross(poly[i].p - poly[0].p, poly[(i + 1) % poly.size()].p - poly[0].p)); if (area.sign() <= 0) throw Unsupported("withoutCaps: a cap whose loop does not run counter-clockwise seen from outside"); }
      auto emit = [&](const V3& a, const V3& b, const std::vector<H4>& wallBA, const V3& apex) {  // the triangle a, b, apex (counter-clockwise); its base is the edge a -> b
        std::vector<H4> base = wallBA; if (base.empty()) base = {toH(b, Q(1)), toH(a, Q(1))};
        BezierPatch f; f.du = 1; f.dv = 1; f.u0 = f.v0 = Q(0); f.u1 = f.v1 = Q(1);
        for (const H4& h : base) { f.h.push_back(h); f.h.push_back(toH(apex, h[3])); }
        R.patches.push_back(f); R.flip.push_back(1);  // base run from b to a (clockwise), towards the apex: the patch's own normal is -n
      };
      for (int guard = 0; poly.size() > 3; ++guard) {
        if (guard > 100000) throw Unsupported("withoutCaps: a cap that could not be cut into triangles");
        bool cut = false; const size_t n = poly.size();
        for (size_t i = 0; i < n && !cut; ++i) {
          const Corner& A = poly[(i + n - 1) % n]; const Corner& B = poly[i]; const Corner& C = poly[(i + 1) % n];
          if (turn(A.p, B.p, C.p) <= 0) continue;
          bool empty = true;
          for (size_t j = 0; j < n && empty; ++j) { if (j == i || j == (i + n - 1) % n || j == (i + 1) % n) continue; const V3& X = poly[j].p;
            if (turn(A.p, B.p, X) >= 0 && turn(B.p, C.p, X) >= 0 && turn(C.p, A.p, X) >= 0) empty = false; }
          if (!empty) continue;
          emit(A.p, B.p, A.edgeToNext, C.p);  // base A -> B; the leg B -> C is the wall's edge or a diagonal, the leg C -> A the new diagonal
          Corner A2 = A; A2.edgeToNext.clear();
          // the edge B -> C of the wall, if it is one, must be a seam with this triangle's leg: the leg is the straight line with equal weights, as the edge is
          poly[(i + n - 1) % n] = A2; poly.erase(poly.begin() + i); cut = true;
        }
        if (!cut) throw Unsupported("withoutCaps: a cap that could not be cut into triangles");
      }
      if (turn(poly[0].p, poly[1].p, poly[2].p) <= 0) throw Unsupported("withoutCaps: a cap that could not be cut into triangles");
      emit(poly[0].p, poly[1].p, poly[0].edgeToNext, poly[2].p);
      continue;
    }
    for (const std::vector<H4>& c : edges) {
      // every point of the edge is seen from the centre, the edge running one way around it: n . ((P_i - centre) x (P_k - P_j)) of one sign for all i and j < k
      const int sign = around(c); const size_t m = c.size() - 1;
      if (sign == 0 || sign != common)
        throw Unsupported("withoutCaps: a cap that is not star-shaped around the middle of its corners (not yet)");
      BezierPatch f; f.du = (int)m; f.dv = 1; f.u0 = f.v0 = Q(0); f.u1 = f.v1 = Q(1);
      for (const H4& h : c) { f.h.push_back(h); f.h.push_back(toH(centre, h[3])); }
      // the fan's own normal X_s x X_t against the cap's outward normal: X_t points to the centre, X_s along the edge
      R.patches.push_back(f); R.flip.push_back(sign > 0 ? 0 : 1);  // edge counter-clockwise around n: (edge direction) x (towards the centre) = +n
    }
  }
  // the fans and triangles must close the solid again, consistently oriented (exact: every edge shared by two patches that run it in opposite directions)
  { const NTopo t = analyze(R); if (!t.closed || !t.oriented) throw Unsupported("withoutCaps: the caps could not be turned into patches that close the solid"); }
  return R;
}

// A op B, for several operations at once (the curves and the regions are the same for all of them), for two closed
// solids (caps are turned into fans of flat patches first: withoutCaps). Throws Unsupported where a proof is missing (see the top of the file).
inline std::vector<NurbsBoolean> booleanClosed(const NurbsSolid& A0, const NurbsSolid& B0, const std::vector<Op>& ops, const SsiOptions& opt = SsiOptions()) {
  using namespace nbool_detail;
  const NurbsSolid A1 = A0.caps.empty() ? A0 : withoutCaps(A0), B1 = B0.caps.empty() ? B0 : withoutCaps(B0);
  NurbsBoolean R; std::vector<NurbsBoolean> results;
  R.patches[0] = A1.patches; R.patches[1] = B1.patches;
  for (int x = 0; x < 2; ++x) { const NurbsSolid& S = x ? B1 : A1; R.flip[x].assign(S.patches.size(), 0); for (size_t i = 0; i < S.flip.size() && i < S.patches.size(); ++i) R.flip[x][i] = S.flip[i]; }

  for (int round = 0;; ++round) {
    if (round > 24) throw Unsupported("booleanClosed: too many patches hold closed curves");
    const std::vector<BezierPatch>& PA = R.patches[0]; const std::vector<BezierPatch>& PB = R.patches[1];
    const int nA = (int)PA.size(), nB = (int)PB.size();
    const SurfaceIntersection I = intersectSurfaces(PA, PB, opt);
    for (const auto& row : I.coplanar) for (int c : row) if (c != 0) throw Unsupported("booleanClosed: two flat faces of the two solids lie in one plane (booleanMany handles faces that are flush)");
    // curves along seams (an edge of a patch on the other solid's surface): per node, is it an end of one that is not used (the double of its twin)
    std::vector<std::vector<std::vector<char>>> nodeShadow(nA, std::vector<std::vector<char>>(nB));
    for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) { nodeShadow[a][b].assign(I.pairs[a][b].nodes.size(), 0); for (int c = 0; c < (int)I.pairs[a][b].curves.size(); ++c) if (I.shadow[a][b][c]) for (int n : I.pairs[a][b].curves[c].nodes) nodeShadow[a][b][n] = 1; }
    for (const SurfaceCurve& c : I.curves) if (!c.closed) throw Unsupported("booleanClosed: a curve between the two boundaries ends (a boundary is not closed)");
    R.curves = (int)I.curves.size();

    // ---- the vertices of the result: corners of patches (the same point: one vertex) and points on seams (with their mates)
    std::map<std::array<int, 4>, int> vid;  // {0, solid, patch, corner} or {1, a, b, node}
    std::vector<int> uf;
    auto find = [&](int v) { while (uf[v] != v) v = uf[v] = uf[uf[v]]; return v; };
    auto idOf = [&](const std::array<int, 4>& k) { const auto it = vid.find(k); if (it != vid.end()) return it->second; const int v = (int)uf.size(); uf.push_back(v); vid[k] = v; return v; };
    auto cornerPoint = [&](int x, int p, int k) -> const H4& { const BezierPatch& q = R.patches[x][p]; return q.at((k == 1 || k == 2) ? q.du : 0, (k >= 2) ? q.dv : 0); };
    for (int x = 0; x < 2; ++x) {
      const int n = (int)R.patches[x].size();
      for (int p = 0; p < n; ++p) for (int k = 0; k < 4; ++k) idOf({0, x, p, k});
      for (int p = 0; p < n; ++p) for (int k = 0; k < 4; ++k) for (int p2 = p; p2 < n; ++p2) for (int k2 = 0; k2 < 4; ++k2)
        if ((p2 > p || k2 > k) && nsolid_detail::samePoint(cornerPoint(x, p, k), cornerPoint(x, p2, k2))) uf[find(idOf({0, x, p, k}))] = find(idOf({0, x, p2, k2}));
    }
    for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) for (int n = 0; n < (int)I.pairs[a][b].nodes.size(); ++n) {
      if (I.pairs[a][b].nodes[n].kind != 0) continue;
      const int v = idOf({1, a, b, n}); const auto& m = I.mate[a][b][n];
      if (m[0] >= 0) uf[find(v)] = find(idOf({1, m[0], m[1], m[2]}));
      // a corner of a patch on the other solid's boundary: the point of the curve there is that corner's vertex
      const SsiNode& nd = I.pairs[a][b].nodes[n];
      if (nd.cross == -2) { const int x = nd.coord < 2 ? 0 : 1, cu = nd.coord % 2 == 0 ? nd.side : nd.side2, cv = nd.coord % 2 == 0 ? nd.side2 : nd.side; uf[find(v)] = find(idOf({0, x, x ? b : a, cv ? (cu ? 2 : 3) : (cu ? 1 : 0)})); }
    }

    // (the two finds of a curve along a seam: their ends are the same points)
    for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) for (int c = 0; c < (int)I.pairs[a][b].curves.size(); ++c) {
      const std::array<int, 4>& tw = I.twin[a][b][c]; if (tw[0] < 0) continue;
      const SsiCurve& c1 = I.pairs[a][b].curves[c]; const SsiCurve& c2 = I.pairs[tw[0]][tw[1]].curves[tw[2]];
      for (int e = 0; e < 2; ++e) { const int n1 = e ? c1.nodes.back() : c1.nodes.front(), n2 = (e != 0) != (tw[3] != 0) ? c2.nodes.back() : c2.nodes.front(); uf[find(idOf({1, a, b, n1}))] = find(idOf({1, tw[0], tw[1], n2})); }
    }

    // ---- the seams of each solid: a canonical name for every side of every patch, and whether the side is a point
    struct SideInfo { int seam = -1; bool point = false; };
    std::vector<std::vector<std::array<SideInfo, 4>>> sideInfo(2);
    for (int x = 0; x < 2; ++x) {
      const std::vector<BezierPatch>& Ps = R.patches[x]; const int n = (int)Ps.size(); sideInfo[x].resize(n);
      std::vector<std::vector<H4>> c; for (const BezierPatch& p : Ps) for (int k = 0; k < 4; ++k) c.push_back(nsolid_detail::side(p, k));
      for (int i = 0; i < 4 * n; ++i) {
        SideInfo& si = sideInfo[x][i / 4][i % 4]; si.point = nsolid_detail::isPoint(c[i]); if (si.point) continue;
        int mate = -1;
        for (int j = 0; j < 4 * n; ++j) if (j != i && !nsolid_detail::isPoint(c[j]) && (nsolid_detail::sameCurve(c[i], c[j]) || nsolid_detail::sameCurve(c[i], nsolid_detail::reversed(c[j])))) { if (mate >= 0) throw Unsupported("booleanClosed: an edge shared by more than two patches"); mate = j; }
        if (mate < 0) throw Unsupported("booleanClosed: a patch edge without a partner (the solid is not closed)");
        si.seam = std::min(i, mate);
      }
    }

    // ---- the pieces of seams that are curves of the intersection: {solid, seam, vertex, vertex} -> the curve that is used for it {a, b, curve}
    std::map<std::array<int, 4>, std::array<int, 3>> arcOf; std::map<std::array<int, 3>, std::array<int, 4>> keyOfArc;
    for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) for (int c = 0; c < (int)I.pairs[a][b].curves.size(); ++c) {
      const SsiCurve& cv = I.pairs[a][b].curves[c]; if (cv.seam < 0) continue;
      const int coord = cv.seam / 2, sd = coord % 2 == 0 ? (cv.seam % 2 ? 1 : 3) : (cv.seam % 2 ? 2 : 0), x = coord < 2 ? 0 : 1, p = x ? b : a;
      const SideInfo& si = sideInfo[x][p][sd]; if (si.point) throw Unsupported("booleanClosed: a curve along a side of a patch that is a point");
      const int v0 = find(idOf({1, a, b, cv.nodes.front()})), v1 = find(idOf({1, a, b, cv.nodes.back()}));
      if (v0 == v1) throw Unsupported("booleanClosed: a curve along a seam that closes on itself");
      const std::array<int, 4> k{x, si.seam, std::min(v0, v1), std::max(v0, v1)};
      const std::array<int, 4>& tw = I.twin[a][b][c]; const std::array<int, 3> owner = I.shadow[a][b][c] ? std::array<int, 3>{tw[0], tw[1], tw[2]} : std::array<int, 3>{a, b, c};
      const auto it = arcOf.find(k); if (it != arcOf.end() && it->second != owner) throw Unsupported("booleanClosed: two curves along one piece of a seam");
      arcOf[k] = owner; if (!I.shadow[a][b][c]) keyOfArc[{a, b, c}] = k;
    }

    // ---- per patch: the points on its boundary, in order; the chords; the faces
    struct BPt { bool corner = false; int side = 0; Z tau{0, 0}; int vertex = -1; int a = -1, b = -1, node = -1; double st[2] = {0, 0}; };
    struct Chord { int from = -1, to = -1; std::vector<TrimItem> pieces; bool leftInside = false; };
    struct Face { int solid = 0, patch = 0; std::vector<std::pair<int, int>> items; /* (0, index of the first point of a boundary segment) or (1 + chord, 0 forward / 1 backward) */ int status = 0; /* +1 inside the other solid, -1 outside */ };
    std::vector<Face> faces; std::vector<std::vector<std::vector<BPt>>> ptsOf(2); std::vector<std::vector<std::vector<Chord>>> chordsOf(2);
    std::vector<IPatch> prep[2]; for (int x = 0; x < 2; ++x) for (const BezierPatch& p : R.patches[x]) prep[x].push_back(prepare(p));
    int splitSolid = -1, splitPatch = -1; Q splitAt;

    for (int x = 0; x < 2 && splitSolid < 0; ++x) {
      const int n = (int)R.patches[x].size(); ptsOf[x].resize(n); chordsOf[x].resize(n);
      for (int p = 0; p < n && splitSolid < 0; ++p) {
        // the points: the corners and the boundary nodes of all pairs with this patch that lie on its own sides
        std::vector<BPt> pts;
        for (int k = 0; k < 4; ++k) { BPt c; c.corner = true; c.side = k; c.tau = thin(0.0); c.vertex = find(idOf({0, x, p, k})); c.st[0] = (k == 1 || k == 2) ? 1 : 0; c.st[1] = k >= 2 ? 1 : 0; pts.push_back(c); }
        const int nOther = x ? nA : nB;
        for (int o = 0; o < nOther; ++o) {
          const int a = x ? o : p, b = x ? p : o; const PatchIntersection& J = I.pairs[a][b];
          for (int m = 0; m < (int)J.nodes.size(); ++m) {
            const SsiNode& nd = J.nodes[m]; if (nd.kind != 0) continue;
            bool vertexOnly = false;  // the end of a curve along a seam of THIS solid: a vertex on the side, no chord starts there
            if (nd.seamEnd) {
              if ((nd.coord2 >= 2) == (x == 1)) { if (nd.cross == -2) continue; vertexOnly = true; }  // (at a corner: the corner is the vertex)
              else if (nodeShadow[a][b][m]) continue;                                                // the double of a curve along a seam of the other solid
            }
            // the fixed coordinate of this solid's patch (a point where two seams cross has one of each solid)
            int fc = -1, fs = 0; if ((nd.coord >= 2) == (x == 1)) { fc = nd.coord; fs = nd.side; } else if (nd.coord2 >= 0 && (nd.coord2 >= 2) == (x == 1)) { fc = nd.coord2; fs = nd.side2; }
            if (fc < 0) continue;
            if (nd.cross == -2) {  // the curve ends in a corner of this patch: the corner itself is the point
              const int cu = nd.coord % 2 == 0 ? nd.side : nd.side2, cv = nd.coord % 2 == 0 ? nd.side2 : nd.side, kc = cv ? (cu ? 2 : 3) : (cu ? 1 : 0);
              if (pts[kc].node >= 0) throw Unsupported("booleanClosed: two curves through one corner of a patch");
              pts[kc].a = a; pts[kc].b = b; pts[kc].node = m; continue;
            }
            BPt q; const int c = fc % 2; q.side = c == 0 ? (fs ? 1 : 3) : (fs ? 2 : 0);
            const Iv& fr = nd.x[2 * x + (c == 0 ? 1 : 0)];
            q.tau = q.side < 2 ? Z{fr.lo, fr.hi} : Z{lower(1.0 - fr.hi), upper(1.0 - fr.lo)};
            if (!(q.tau.lo > 0 && q.tau.hi < 1)) throw Unsupported("booleanClosed: a curve passes through a corner of a patch");
            q.vertex = find(idOf({1, a, b, m})); q.a = a; q.b = b; q.node = m; if (vertexOnly) { q.a = q.b = q.node = -1; }
            q.st[0] = 0.5 * (nd.x[2 * x].lo + nd.x[2 * x].hi); q.st[1] = 0.5 * (nd.x[2 * x + 1].lo + nd.x[2 * x + 1].hi);
            if (sideInfo[x][p][q.side].point) throw Unsupported("booleanClosed: a curve passes through a pole of a patch");
            pts.push_back(q);
          }
        }
        // (one point found more than once - where a curve along a seam ends and another goes on: one point, the one with a chord)
        for (size_t i = 4; i < pts.size(); ++i) for (size_t j = i + 1; j < pts.size();) {
          if (pts[i].side != pts[j].side || pts[i].vertex != pts[j].vertex || (pts[i].node >= 0 && pts[j].node >= 0)) { ++j; continue; }
          if (pts[j].node >= 0) pts[i] = pts[j];
          pts.erase(pts.begin() + (long long)j);
        }
        // order around the square: by side, then along the side; two points on a side must be apart
        std::vector<int> order(pts.size()); for (size_t i = 0; i < pts.size(); ++i) order[i] = (int)i;
        std::sort(order.begin(), order.end(), [&](int i, int j) { if (pts[i].side != pts[j].side) return pts[i].side < pts[j].side; return pts[i].tau.hi < pts[j].tau.lo; });
        for (size_t i = 0; i + 1 < order.size(); ++i) { const BPt& u = pts[order[i]]; const BPt& v = pts[order[i + 1]]; if (u.side == v.side && !(u.tau.hi < v.tau.lo)) throw Unsupported("booleanClosed: two points on a side of a patch cannot be told apart"); }
        std::vector<BPt> ring; for (int i : order) ring.push_back(pts[i]);
        const int m = (int)ring.size();
        std::map<std::array<int, 3>, int> ringOf; for (int i = 0; i < m; ++i) if (ring[i].node >= 0) ringOf[{ring[i].a, ring[i].b, ring[i].node}] = i;

        // the chords: from each boundary point along its curve, through the seams of the other solid, to the next boundary point
        std::vector<Chord> chords; std::vector<int> chordAt(m, -1); std::set<std::array<int, 3>> usedCurve;
        auto curveWithEnd = [&](int a, int b, int node, bool& front) { const PatchIntersection& J = I.pairs[a][b]; for (int c = 0; c < (int)J.curves.size(); ++c) { if (J.curves[c].closed) continue; if (J.curves[c].nodes.front() == node) { front = true; return c; } if (J.curves[c].nodes.back() == node) { front = false; return c; } } return -1; };
        for (int i = 0; i < m; ++i) {
          if (ring[i].node < 0 || chordAt[i] >= 0) continue;
          Chord ch; ch.from = i; int a = ring[i].a, b = ring[i].b, node = ring[i].node;
          for (int guard = 0;; ++guard) {
            if (guard > 4 * (nA + nB) + 8) throw BoolError("internal", "booleanClosed: a chord does not end");
            bool front = false; const int c = curveWithEnd(a, b, node, front);
            if (c < 0) throw BoolError("internal", "booleanClosed: a point on a side of a patch without a curve");
            const SsiCurve& cv = I.pairs[a][b].curves[c]; const int far = front ? cv.nodes.back() : cv.nodes.front();
            TrimItem it; it.kind = 1; it.a = a; it.b = b; it.curve = c; it.reversed = !front; it.v0 = find(idOf({1, a, b, node})); it.v1 = find(idOf({1, a, b, far}));
            ch.pieces.push_back(it); usedCurve.insert({a, b, c});
            const SsiNode& fn = I.pairs[a][b].nodes[far];
            if ((fn.coord >= 2) == (x == 1) || (fn.coord2 >= 0 && (fn.coord2 >= 2) == (x == 1))) { const auto r = ringOf.find({a, b, far}); if (r == ringOf.end()) throw BoolError("internal", "booleanClosed: the end of a chord is not on the patch's boundary"); ch.to = r->second; break; }
            const auto& mt = I.mate[a][b][far]; if (mt[0] < 0) throw BoolError("internal", "booleanClosed: a curve ends inside a patch");
            a = mt[0]; b = mt[1]; node = mt[2];
          }
          if (ch.to == ch.from || chordAt[ch.to] >= 0) throw BoolError("internal", "booleanClosed: a chord returns to a used point");
          chordAt[ch.from] = chordAt[ch.to] = (int)chords.size(); chords.push_back(ch);
        }
        // a curve of this patch that no chord used: a closed curve inside the square (alone, or through seams of the other solid). Split the patch across it.
        for (int o = 0; o < nOther && splitSolid < 0; ++o) {
          const int a = x ? o : p, b = x ? p : o; const PatchIntersection& J = I.pairs[a][b];
          for (int c = 0; c < (int)J.curves.size() && splitSolid < 0; ++c) {
            if (usedCurve.count({a, b, c})) continue;
            if (J.curves[c].seam >= 0 && ((J.curves[c].seam / 2 >= 2) == (x == 1) || I.shadow[a][b][c])) continue;  // along a side of this patch, or the double of one
            double lo = 2, hi = -1; for (const auto& s : J.curves[c].samples) { lo = std::min(lo, s[2 * x]); hi = std::max(hi, s[2 * x]); }
            // (a piece of a loop through other seams may be monotone in s; any line s = const through one of its samples will do)
            const double mid = 0.5 * (lo + hi); Q t = Q::fromDouble(std::round(mid * 1024) / 1024);
            if (!(t > Q(0)) || !(t < Q(1)) || !(hi - lo > 1.0 / 256)) {  // too narrow in s: cut across t instead, by swapping the roles (transpose the patch)
              throw Unsupported("booleanClosed: a closed curve inside a patch that is too narrow to split (not yet)");
            }
            splitSolid = x; splitPatch = p; splitAt = t;
          }
        }
        if (splitSolid >= 0) break;

        // on which side of each chord (run from -> to) the face lies inside the other solid: at the chord's first point
        // (a piece of the pair (a, b) run from its first node, or backwards from its last: is the face on its left inside the other solid, judged by that pair's patch of the other solid)
        auto leftInsideOf = [&](int a, int b, int curve, bool reversed) {
          const PatchIntersection& J = I.pairs[a][b]; const SsiCurve& cv = J.curves[curve];
          const int node = reversed ? cv.nodes.back() : cv.nodes.front(); const SsiNode& nd = J.nodes[node];
          const std::array<Iv, 4> T = curveDirection(PA[a], PB[b], nd.x);
          const bool withField = cv.along != reversed;  // leaving the first node of the curve along the field, or the last node against it ... and the reverse
          Cross3 Xs, Xt, Os, Ot;
          tangents(prep[x][p], zOf(nd.x[2 * x]), zOf(nd.x[2 * x + 1]), Xs, Xt);
          const int o = x ? a : b; tangents(prep[1 - x][o], zOf(nd.x[2 - 2 * x]), zOf(nd.x[3 - 2 * x]), Os, Ot);
          const Cross3 nrm = cross(Xs, Xt), other = cross(Os, Ot); Cross3 dir;
          for (int c = 0; c < 3; ++c) dir.v[c] = Xs.v[c] * zOf(T[2 * x]) + Xt.v[c] * zOf(T[2 * x + 1]);
          const int s = sgn(dot(cross(nrm, dir), other));  // the direction into the left face, against the other patch's own normal
          if (s == 2) throw Unsupported("booleanClosed: the side of a curve could not be decided");
          bool inside = s < 0;                              // moving against the outward normal goes in
          if (!withField) inside = !inside;
          if (R.flip[1 - x][o]) inside = !inside;           // the other patch's outward normal is the opposite one
          return inside;
        };
        for (Chord& ch : chords) {
          ch.leftInside = leftInsideOf(ch.pieces.front().a, ch.pieces.front().b, ch.pieces.front().curve, ch.pieces.front().reversed);
          // A piece along a seam of the other solid lies on two of its patches. Both must say the same: where the face
          // on the left is behind one and in front of the other, the other solid only touches this surface along its
          // edge (or the surface passes through a reflex edge without leaving the solid) - no cut there.
          for (const TrimItem& it : ch.pieces) {
            const SsiCurve& cv = I.pairs[it.a][it.b].curves[it.curve]; if (cv.seam < 0) continue;
            if (leftInsideOf(it.a, it.b, it.curve, it.reversed) != ch.leftInside) throw BoolError("internal", "booleanClosed: the pieces of a chord disagree about its side");
            const std::array<int, 4>& tw = I.twin[it.a][it.b][it.curve]; if (tw[0] < 0) continue;
            if (leftInsideOf(tw[0], tw[1], tw[2], it.reversed != (tw[3] != 0)) != ch.leftInside) throw Unsupported("booleanClosed: the solids touch along an edge (a surface through an edge of the other solid without crossing it)");
          }
        }

        // the faces of the square: walk the boundary counter-clockwise, turning into every chord met
        std::vector<char> segUsed(m, 0);
        for (int i0 = 0; i0 < m; ++i0) {
          if (segUsed[i0]) continue;
          Face f; f.solid = x; f.patch = p; int i = i0;
          for (int guard = 0;; ++guard) {
            if (guard > 4 * m + 8) throw BoolError("internal", "booleanClosed: a face does not close");
            segUsed[i] = 1; f.items.push_back({0, i});
            int j = (i + 1) % m;
            while (chordAt[j] >= 0) {  // (a chord's far end is itself not a place to turn again: continue along the boundary from it)
              const Chord& ch = chords[chordAt[j]]; const bool fwd = ch.from == j;
              f.items.push_back({1 + chordAt[j], fwd ? 0 : 1});
              const int st = (fwd ? ch.leftInside : !ch.leftInside) ? 1 : -1;
              if (f.status != 0 && f.status != st) throw BoolError("internal", "booleanClosed: the chords of a face disagree about its side");
              f.status = st; j = fwd ? ch.to : ch.from; break;
            }
            if (j == i0) break;
            i = j;
          }
          faces.push_back(f);
        }
        ptsOf[x][p] = ring; chordsOf[x][p] = chords;
      }
    }
    if (splitSolid >= 0) {
      const std::vector<Cut> plan = planCut(R.patches[splitSolid], splitPatch, splitAt);
      for (const Cut& c : plan) {
        const std::array<BezierPatch, 2> halves = c.alongS ? splitS(R.patches[splitSolid][c.patch], c.value) : splitT(R.patches[splitSolid][c.patch], c.value);
        R.patches[splitSolid][c.patch] = halves[0]; R.patches[splitSolid].push_back(halves[1]); R.flip[splitSolid].push_back(R.flip[splitSolid][c.patch]);
      }
      ++R.splits; continue;
    }

    // ---- regions: faces joined across the seams of their own solid
    const int nF = (int)faces.size(); std::vector<int> ru(nF); for (int i = 0; i < nF; ++i) ru[i] = i;
    auto rfind = [&](int v) { while (ru[v] != v) v = ru[v] = ru[ru[v]]; return v; };
    auto segKey = [&](const Face& f, int i, bool& degenerate) {
      const std::vector<BPt>& ring = ptsOf[f.solid][f.patch]; const BPt& u = ring[i]; const BPt& v = ring[(i + 1) % ring.size()];
      const SideInfo& si = sideInfo[f.solid][f.patch][u.side]; degenerate = si.point;
      return std::array<int, 4>{f.solid, si.seam, std::min(u.vertex, v.vertex), std::max(u.vertex, v.vertex)};
    };
    std::map<std::array<int, 4>, std::vector<int>> segFaces;
    for (int fi = 0; fi < nF; ++fi) for (const auto& it : faces[fi].items) if (it.first == 0) { bool deg = false; const auto k = segKey(faces[fi], it.second, deg); if (!deg) segFaces[k].push_back(fi); }
    // (a curve along a seam must be one whole piece of the seam, from vertex to vertex)
    for (const auto& kv : arcOf) if (!segFaces.count(kv.first)) throw Unsupported("booleanClosed: a vertex lies inside a curve that runs along a seam");
    for (const auto& kv : segFaces) {
      if (kv.second.size() != 2) throw BoolError("internal", "booleanClosed: a piece of a seam does not have two faces");
      if (arcOf.count(kv.first)) continue;  // a curve of the intersection runs along this piece: the two faces are on different sides of it (or are decided each on its own)
      ru[rfind(kv.second[0])] = rfind(kv.second[1]);
    }
    std::map<int, int> regionStatus; std::map<int, std::vector<int>> regionFaces;
    for (int fi = 0; fi < nF; ++fi) {
      const int r = rfind(fi); regionFaces[r].push_back(fi);
      if (faces[fi].status == 0) continue;
      const auto it = regionStatus.find(r);
      if (it != regionStatus.end() && it->second != faces[fi].status) throw BoolError("internal", "booleanClosed: a region lies on both sides of the other solid");
      regionStatus[r] = faces[fi].status;
    }
    R.regions[0] = R.regions[1] = 0; R.byPoint = 0;
    for (const auto& kv : regionFaces) {
      ++R.regions[faces[kv.first].solid];
      if (regionStatus.count(kv.first)) continue;
      // no curve touches this region: it is made of whole patches. One rational point of it, classified exactly.
      const Face& f = faces[kv.second.front()]; const int x = f.solid;
      NurbsSolid other; other.patches = R.patches[1 - x]; other.flip = R.flip[1 - x];
      const V3 pnt = R.patches[x][f.patch].eval(Q(1) / Q(2), Q(1) / Q(2));
      const PointClass pc = classifyPoint(other, pnt);
      if (pc.where == 0) throw Unsupported("booleanClosed: the boundaries touch");
      regionStatus[kv.first] = pc.where > 0 ? 1 : -1; ++R.byPoint;
    }

    // ---- the faces that each operation keeps
    const NurbsBoolean base = R;
    for (const Op op : ops) {
    R = base;
    auto keeps = [&](int solid, int status) { if (op == Op::Intersection) return status > 0; if (op == Op::Union) return status < 0; return solid == 0 ? status < 0 : status > 0; };
    std::map<std::array<int, 4>, int> edgeUse; std::set<int> verts; std::vector<std::vector<std::array<int, 4>>> edgesOfFace;
    for (int fi = 0; fi < nF; ++fi) {
      const Face& f = faces[fi]; const int st = regionStatus[rfind(fi)]; if (!keeps(f.solid, st)) continue;
      TrimFace tf; tf.solid = f.solid; tf.patch = f.patch; tf.flipped = op == Op::Difference && f.solid == 1;
      const std::vector<BPt>& ring = ptsOf[f.solid][f.patch]; const std::vector<Chord>& chords = chordsOf[f.solid][f.patch]; const int m = (int)ring.size();
      std::vector<std::array<int, 4>> myEdges;
      for (const auto& it : f.items) {
        if (it.first == 0) {
          const BPt& u = ring[it.second]; const BPt& v = ring[(it.second + 1) % m];
          verts.insert(u.vertex); verts.insert(v.vertex);
          tf.polygon.push_back({u.st[0], u.st[1]});
          bool deg = false; const auto k = segKey(f, it.second, deg);
          if (deg) continue;
          TrimItem ti; ti.kind = 0; ti.side = u.side; ti.v0 = u.vertex; ti.v1 = v.vertex; tf.loop.push_back(ti); tf.first.push_back((int)tf.polygon.size() - 1);
          ++edgeUse[k]; myEdges.push_back(k);
        } else {
          const Chord& ch = chords[it.first - 1]; const bool back = it.second != 0;
          std::vector<TrimItem> ps = ch.pieces; if (back) { std::reverse(ps.begin(), ps.end()); for (TrimItem& q : ps) { q.reversed = !q.reversed; std::swap(q.v0, q.v1); } }
          for (const TrimItem& q : ps) {
            tf.loop.push_back(q); tf.loop.back().alongSeam = I.pairs[q.a][q.b].curves[q.curve].seam >= 0; tf.first.push_back((int)tf.polygon.size()); verts.insert(q.v0); verts.insert(q.v1);
            // (a curve along a seam of the other solid is that solid's piece of seam: one edge, named as the seam)
            const auto ka = keyOfArc.find({q.a, q.b, q.curve}); const std::array<int, 4> k = ka != keyOfArc.end() ? ka->second : std::array<int, 4>{2, q.a, q.b, q.curve}; ++edgeUse[k]; myEdges.push_back(k);
            // the samples of the piece in this patch's parameters, without its last point (the next item starts there)
            const SsiCurve& cv = I.pairs[q.a][q.b].curves[q.curve]; std::vector<std::array<double, 2>> sm;
            for (const auto& s : cv.samples) sm.push_back({s[2 * f.solid], s[2 * f.solid + 1]});
            if (q.reversed) std::reverse(sm.begin(), sm.end());
            // denser: between two samples, points pulled onto the curve (Newton steps on doubles; the polygon is for the volume and for display)
            std::vector<std::array<double, 4>> full = cv.samples; if (q.reversed) std::reverse(full.begin(), full.end());
            const IPatch& IA = prep[0][q.a]; const IPatch& IB = prep[1][q.b];
            for (size_t k2 = 0; k2 + 1 < full.size(); ++k2) {
              // (more points on a long step, as in nurbs_csg.hpp: denser - at most 1 / 2048 of a patch between two points)
              double len = 0; for (int c = 0; c < 4; ++c) len = std::max(len, std::fabs(full[k2 + 1][c] - full[k2][c]));
              const int sub = std::max(32, std::min(256, (int)std::ceil(len * 2048)));
              for (int e = 0; e < sub; ++e) {
                double y[4]; for (int c = 0; c < 4; ++c) y[c] = full[k2][c] + (full[k2 + 1][c] - full[k2][c]) * e / sub;
                if (e > 0) {
                  int fix = 0; for (int c = 1; c < 4; ++c) if (std::fabs(full[k2 + 1][c] - full[k2][c]) > std::fabs(full[k2 + 1][fix] - full[k2][fix])) fix = c;
                  for (int itn = 0; itn < 4; ++itn) {
                    Z X[4]; for (int c = 0; c < 4; ++c) X[c] = thin(y[c]);
                    const FJ fj = evalF(IA, IB, X, 1); double Am[6][6], Cm[6][6]; int fr[3], mm = 0; for (int c = 0; c < 4; ++c) if (c != fix) fr[mm++] = c;
                    for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) Am[r][c] = mid(fj.J[r][fr[c]]);
                    if (!invert(3, Am, Cm)) break;
                    for (int r = 0; r < 3; ++r) { double d = 0; for (int c = 0; c < 3; ++c) d += Cm[r][c] * mid(fj.F[c]); y[fr[r]] -= d; }
                  }
                }
                tf.polygon.push_back({y[2 * f.solid], y[2 * f.solid + 1]});
              }
            }
          }
        }
      }
      R.faces.push_back(tf); edgesOfFace.push_back(myEdges);
    }

    // ---- the table: closed? shells, genus
    R.F = R.faces.size(); R.E = edgeUse.size(); R.V = verts.size(); R.closed = true;
    for (const auto& kv : edgeUse) if (kv.second != 2) R.closed = false;
    { const int n = (int)R.faces.size(); std::vector<int> su(n); for (int i = 0; i < n; ++i) su[i] = i;
      auto sfind = [&](int v) { while (su[v] != v) v = su[v] = su[su[v]]; return v; };
      std::map<std::array<int, 4>, int> first;
      for (int i = 0; i < n; ++i) for (const auto& k : edgesOfFace[i]) { const auto it = first.find(k); if (it == first.end()) first[k] = i; else su[sfind(i)] = sfind(it->second); }
      R.S = 0; for (int i = 0; i < n; ++i) if (sfind(i) == i) ++R.S;
      if (R.closed) { const long long chi = (long long)R.V - (long long)R.E + (long long)R.F; R.genus = (long long)R.S - chi / 2; }
    }
    // ---- the volume: a third of the flux of X through the faces
    R.volume = 0;
    std::vector<DPatch> dp[2]; for (int x = 0; x < 2; ++x) for (const BezierPatch& p : R.patches[x]) dp[x].push_back(toD(p));
    for (const TrimFace& tf : R.faces) {
      double fl = fluxOver(dp[tf.solid][tf.patch], tf.polygon);
      if (R.flip[tf.solid][tf.patch]) fl = -fl;
      if (tf.flipped) fl = -fl;
      R.volume += fl / 3;
    }
    results.push_back(R);
    }
    return results;
  }
}
inline NurbsBoolean booleanClosed(const NurbsSolid& A, const NurbsSolid& B, Op op, const SsiOptions& opt = SsiOptions()) { return booleanClosed(A, B, std::vector<Op>{op}, opt).front(); }

}  // namespace geonel::exact
