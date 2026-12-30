// step_tb_tangent_join.hpp — two B-spline surfaces of a file that share a whole border are ONE B-spline surface
// (2026-12-10; docs/DESIGN.md, "自由曲面どうしの接する辺: 縁の列を共有する 2 枚を 1 枚の曲面にする").
//
// A rounding that a system writes as B-spline surfaces is a chain of them: each ends in a section (an arc) that is the
// first section of the next - the same row of control points, the same weights, the same knots along it. The two
// faces touch along that section, so the edge between them is a tangent edge between two surfaces without equations:
// no transversal intersection, no rational curve on a surface with an equation, nothing tb_tangent.hpp can prove.
// It need not be proved. A B-spline surface whose last row is the first row of another is, with it, one B-spline
// surface with a knot of full multiplicity at the joint: EXACTLY the two surfaces, one after the other (the knots of
// the second are moved by one number; its weights are multiplied by one number). The edge is then an edge between two
// faces of one surface - no edge at all for step_tb.hpp ("the faces of one surface that meet in an edge are one face":
// a seam). Whether the two touch along the joint or meet at an angle no longer matters to any proof: a B-spline
// surface with a knot of full multiplicity is a surface with patches like any other, and what tb.hpp proves it proves
// patch by patch.
//
// What is asked of the file (doubles; the only tolerance, and it only says how far a surface may be moved - as
// everywhere in reading): a border row of the one and a border row of the other with the same number of points, the
// same degree and the same knots along the border (1e-12 of the range), points within 0.01 tolerances of each other
// and weights in one ratio within 1e-9 (the numbers by which freePatches closes a closed surface: the two rows are
// then one row, the first surface's); the same degree across; clamped knots at the joint; every edge between faces of
// the two along that border (its points within the tolerance of the border curve), and the two surfaces' normals
// within one degree of each other along it - the edges this is for (an edge at which the two faces meet at an
// angle is read as it was). A surface that is a plane, a cylinder, a sphere, a cone or a torus within a tenth of the
// tolerance (recognize) is left alone: ttSpecOfBrep reads it as that.
// What is NOT read this way: two borders that only lie on each other (other knots, other points: the two are then two
// surfaces that may cross each other between their points), a border that is a part of the other's, surfaces of
// different degrees across the joint (no degree is raised here), a tangent edge inside a surface.
#pragma once
#include "step_tb.hpp"

namespace geonel::exact {
namespace sttj_detail {
using namespace steptrim_detail;
using step_detail::Nurbs;

// a B-spline surface with its two parameters exchanged, or with one of them turned round (the same surface; its normal
// X_u x X_v turns over each time)
inline Nurbs transposed(const Nurbs& a) {
  Nurbs b; b.du = a.dv; b.dv = a.du; b.nu = a.nv; b.nv = a.nu; b.ku = a.kv; b.kv = a.ku; const size_t n = a.xyz.size(); b.xyz.resize(n); b.w.resize(n); b.cp.resize(n);
  for (int i = 0; i < a.nu; ++i) for (int j = 0; j < a.nv; ++j) { const size_t s = (size_t)i * (size_t)a.nv + (size_t)j, d = (size_t)j * (size_t)b.nv + (size_t)i; b.xyz[d] = a.xyz[s]; b.w[d] = a.w[s]; b.cp[d] = a.cp[s]; }
  return b;
}
inline std::vector<double> knotsTurned(const std::vector<double>& k) { std::vector<double> r(k.size()); const double s = k.front() + k.back(); for (size_t i = 0; i < k.size(); ++i) r[i] = s - k[k.size() - 1 - i]; r.front() = k.front(); r.back() = k.back();
  for (size_t i = 0; i < k.size(); ++i) { if (k[k.size() - 1 - i] == k.back()) r[i] = k.front(); if (k[k.size() - 1 - i] == k.front()) r[i] = k.back(); }  // (the ends, and whatever equals them, exactly)
  return r; }
inline Nurbs turnedU(const Nurbs& a) {
  Nurbs b = a; b.ku = knotsTurned(a.ku);
  for (int i = 0; i < a.nu; ++i) for (int j = 0; j < a.nv; ++j) { const size_t s = (size_t)(a.nu - 1 - i) * (size_t)a.nv + (size_t)j, d = (size_t)i * (size_t)a.nv + (size_t)j; b.xyz[d] = a.xyz[s]; b.w[d] = a.w[s]; b.cp[d] = a.cp[s]; }
  return b;
}
inline Nurbs turnedV(const Nurbs& a) { return transposed(turnedU(transposed(a))); }
inline bool whole(const Nurbs& a) { const size_t n = (size_t)a.nu * (size_t)a.nv; return a.nu > a.du && a.nv > a.dv && a.du >= 1 && a.dv >= 1 && a.xyz.size() == n && (a.w.size() == n || a.w.empty()) && a.cp.size() == n && (int)a.ku.size() == a.nu + a.du + 1 && (int)a.kv.size() == a.nv + a.dv + 1 && a.ku.front() < a.ku.back() && a.kv.front() < a.kv.back(); }
// `a` so that its border `side` (0 v = min, 1 u = max, 2 v = max, 3 u = min) is the border u = max; flip: its normal turned over
inline Nurbs sideToUmax(const Nurbs& a, int side, bool& flip) {
  switch (side) {
    case 1: flip = false; return a;
    case 3: flip = true; return turnedU(a);
    case 2: flip = true; return transposed(a);
    default: flip = false; return turnedU(transposed(a));  // (0: v = min -> u = min -> u = max: turned over twice)
  }
}
inline std::vector<double> unitKnots(const std::vector<double>& k) { std::vector<double> r = k; const double a = k.front(), b = k.back(); for (double& x : r) x = (x - a) / (b - a); return r; }
inline bool clampedAt(const std::vector<double>& k, int p, bool last) { for (int i = 0; i <= p; ++i) if (k[last ? k.size() - 1 - (size_t)i : (size_t)i] != (last ? k.back() : k.front())) return false; return true; }
inline D3 at(const Nurbs& a, double u, double v) { double x[3]; a.eval(u, v, x); return D3{{x[0], x[1], x[2]}}; }
// the normal of `a` (its border u = max at the parameter v): differences into the surface (a look in doubles)
inline D3 normalAtUmax(const Nurbs& a, double v) {
  const double u1 = a.ku.back(), u0 = a.ku.front(), v0 = a.kv.front(), v1 = a.kv.back(), hu = 1e-5 * (u1 - u0), hv = 1e-5 * (v1 - v0), va = std::min(std::max(v, v0 + hv), v1 - hv);
  return unitD(crossD(at(a, u1, va) - at(a, u1 - hu, va), at(a, u1, va + hv) - at(a, u1, va - hv)));
}
// A (its border u = max) and B (its border u = min, the same row the same way round): one surface, A then B
inline bool joined(const Nurbs& A, const Nurbs& B, double tol, Nurbs& W) {
  if (A.du != B.du || A.dv != B.dv || A.nv != B.nv) return false;
  if (!clampedAt(A.ku, A.du, true) || !clampedAt(B.ku, B.du, false)) return false;
  { const std::vector<double> ka = unitKnots(A.kv), kb = unitKnots(B.kv); for (size_t i = 0; i < ka.size(); ++i) if (std::fabs(ka[i] - kb[i]) > 1e-12) return false; }
  const size_t nv = (size_t)A.nv, rowA = (size_t)(A.nu - 1) * nv; const double lam = A.w[rowA] / B.w[0]; if (!(lam > 0) || !std::isfinite(lam)) return false;
  for (size_t j = 0; j < nv; ++j) { const auto &x = A.xyz[rowA + j], &y = B.xyz[j]; for (int k = 0; k < 3; ++k) if (!(std::fabs(x[(size_t)k] - y[(size_t)k]) <= 0.01 * tol)) return false; if (!(std::fabs(A.w[rowA + j] - lam * B.w[j]) <= 1e-9 * std::fabs(A.w[rowA + j]))) return false; }
  W = Nurbs(); W.du = A.du; W.dv = A.dv; W.nu = A.nu + B.nu - 1; W.nv = A.nv; W.kv = A.kv;
  W.ku.assign(A.ku.begin(), A.ku.end() - 1); const double a1 = A.ku.back(), b0 = B.ku.front(); for (size_t i = (size_t)B.du + 1; i < B.ku.size(); ++i) W.ku.push_back(a1 + (B.ku[i] - b0));
  for (size_t i = 1; i < W.ku.size(); ++i) if (W.ku[i] < W.ku[i - 1]) return false;
  W.xyz = A.xyz; W.w = A.w; W.cp = A.cp;
  for (size_t i = nv; i < B.xyz.size(); ++i) { const double w = lam * B.w[i]; W.xyz.push_back(B.xyz[i]); W.w.push_back(w); W.cp.push_back({B.xyz[i][0] * w, B.xyz[i][1] * w, B.xyz[i][2] * w, w}); }
  return whole(W) && W.w.size() == W.xyz.size();
}
}  // namespace sttj_detail

// The solid `in` with every two B-spline surfaces that share a whole border - and whose faces touch along it - made one
// surface (see the head of this file). Returns how many joints were made (0: `out` is `in`). Nothing is proved here and
// nothing needs to be: `out` is a B-rep of the same kind, to be read as any other (what is read is proved by tbBuild
// for the surfaces that are used; the joint surface is the two of the file but for the one row within 0.01 tol).
inline int ttJoinFree(const LooseBrep& in, double tol, LooseBrep& out) {
  using namespace sttj_detail; out = in; int made = 0; const size_t nE = in.edges.size();
  auto isFree = [&](int s) { if (s < 0 || s >= (int)out.surfs.size()) return false; const LooseSurface& S = out.surfs[(size_t)s]; return S.kind < 0 && S.nurbs && (S.type == "B_SPLINE_SURFACE" || S.type == "SURFACE_OF_LINEAR_EXTRUSION") && whole(*S.nurbs); };
  std::map<int, bool> isKind;  // (a B-spline surface that is one of the five kinds: left alone)
  auto recognised = [&](int s) { const auto it = isKind.find(s); if (it != isKind.end()) return it->second; LooseSurface S = out.surfs[(size_t)s]; bool flip = false, is = false; try { is = S.pts.size() >= 6 && step_detail::recognize(S, 0.1 * tol, flip) && S.kind >= 0 && S.kind <= 4; } catch (const std::exception&) { is = false; } return isKind[s] = is; };
  std::vector<std::vector<D3>> pts(nE); std::vector<char> havePts(nE, 0);
  std::set<std::pair<int, int>> tried;
  for (bool again = true; again;) {
    again = false;
    std::map<std::pair<int, int>, std::vector<int>> between;  // the edges between faces of two surfaces
    { std::vector<std::vector<int>> surfsOf(nE); for (const LooseBFace& f : out.faces) for (const auto& l : f.loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)nE) surfsOf[(size_t)u.edge].push_back(f.surf);
      for (size_t e = 0; e < nE; ++e) if (surfsOf[e].size() == 2 && surfsOf[e][0] != surfsOf[e][1]) between[{std::min(surfsOf[e][0], surfsOf[e][1]), std::max(surfsOf[e][0], surfsOf[e][1])}].push_back((int)e); }
    for (const auto& kv : between) {
      const int sa = kv.first.first, sb = kv.first.second; if (tried.count(kv.first)) continue; tried.insert(kv.first);
      const bool dbg = std::getenv("GEONEL_TBDBG") != nullptr && sa >= 0 && sb < (int)out.surfs.size() && out.surfs[(size_t)sa].kind < 0 && out.surfs[(size_t)sb].kind < 0;
      auto no = [&](const char* w) { if (dbg) std::printf("dbg: join: file surfaces %d and %d (%zu edges between them): not joined: %s\n", sa, sb, kv.second.size(), w); };
      if (!isFree(sa) || !isFree(sb)) { no("not two whole B-spline surfaces"); continue; }
      // (a surface of linear extrusion is the B-spline surface of its curve, of degree 1 with two rows along the rulings, and
      //  freePatches makes it longer along them as it needs: joined with another one along a ruling it is one again - with
      //  anything else, or along its curve, it is not joined)
      const bool extrusion = out.surfs[(size_t)sa].type == "SURFACE_OF_LINEAR_EXTRUSION" || out.surfs[(size_t)sb].type == "SURFACE_OF_LINEAR_EXTRUSION";
      if (extrusion) { no("a surface of linear extrusion (not joined: no solid of the corpus is read by it, and it has no test of its own)"); continue; }
      if (recognised(sa) || recognised(sb)) { no("one is a plane, a cylinder, a sphere, a cone or a torus"); continue; }
      { bool shellsOk = true, sidesSet = false; int shell = 0; for (const LooseBFace& f : out.faces) if (f.surf == sa || f.surf == sb) { if (!sidesSet) { shell = f.shell; sidesSet = true; } else if (f.shell != shell) shellsOk = false; } if (!shellsOk) { no("faces of two shells"); continue; } }
      Nurbs A0 = *out.surfs[(size_t)sa].nurbs, B0 = *out.surfs[(size_t)sb].nurbs; if (A0.w.empty()) A0.w.assign(A0.xyz.size(), 1.0); if (B0.w.empty()) B0.w.assign(B0.xyz.size(), 1.0);  // (no weights: ones)
      // the pairs of borders, and the way round, that are one row: one pair - or two pairs of opposite borders the same
      // way round (the two surfaces go round together: the joint surface is closed, its last row is its first)
      struct Match { int x, y, rev; Nurbs A, W; bool flipA, flipB; };
      std::vector<Match> ms;
      for (int x = 0; x < 4; ++x) for (int y = 0; y < 4; ++y) for (int rev = 0; rev < 2; ++rev) {
        if (extrusion && (x % 2 == 0 || y % 2 == 0)) continue;  // (along a ruling only: the borders u = min, u = max of both)
        Match m; m.x = x; m.y = y; m.rev = rev; m.A = sideToUmax(A0, x, m.flipA); Nurbs B = sideToUmax(B0, y, m.flipB); B = turnedU(B); m.flipB = !m.flipB;  // (B: its border u = min)
        if (rev) { B = turnedV(B); m.flipB = !m.flipB; }
        if (joined(m.A, B, tol, m.W)) ms.push_back(std::move(m)); }
      if (ms.empty()) { no("no border row of the one is a border row of the other (degrees, knots, points, weights)"); continue; }
      if (ms.size() > 2 || (ms.size() == 2 && !(ms[1].x == (ms[0].x ^ 2) && ms[1].y == (ms[0].y ^ 2) && ms[1].rev == ms[0].rev))) { no("more than one border row in common, and not two opposite ones"); continue; }
      // every edge between the two runs along such a border, and the two surfaces touch along each border that has an edge
      std::vector<char> used(ms.size(), 0); bool ok = true;
      { std::vector<std::vector<D3>> border(ms.size());
        for (size_t k = 0; k < ms.size(); ++k) { const Nurbs& A = ms[k].A; const double v0 = A.kv.front(), v1 = A.kv.back(); const int M = 8 * std::max(1, A.nv - A.dv); for (int i = 0; i <= M; ++i) border[k].push_back(at(A, A.ku.back(), v0 + (v1 - v0) * i / M)); }
        auto dist = [&](size_t k, const D3& p) { const Nurbs& A = ms[k].A; const double v0 = A.kv.front(), v1 = A.kv.back(); const std::vector<D3>& b = border[k]; size_t bi = 0; double best = 1e300;
          for (size_t i = 0; i < b.size(); ++i) { const double d = lenD(p - b[i]); if (d < best) { best = d; bi = i; } }
          const double M = (double)(b.size() - 1); double lo = v0 + (v1 - v0) * (bi > 0 ? (double)bi - 1 : 0.0) / M, hi = v0 + (v1 - v0) * std::min(M, (double)bi + 1) / M;
          for (int it = 0; it < 60; ++it) { const double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3; if (lenD(p - at(A, A.ku.back(), m1)) < lenD(p - at(A, A.ku.back(), m2))) hi = m2; else lo = m1; }
          return std::min(best, lenD(p - at(A, A.ku.back(), 0.5 * (lo + hi)))); };
        for (int e : kv.second) { if (!havePts[(size_t)e]) { pts[(size_t)e] = tbEdgePoints(in, in.edges[(size_t)e], 16); havePts[(size_t)e] = 1; }
          if (pts[(size_t)e].size() < 2) { ok = false; break; }
          int on = -1; for (size_t k = 0; k < ms.size() && on < 0; ++k) { bool all = true; for (const D3& q : pts[(size_t)e]) if (!(dist(k, q) <= tol)) { all = false; break; } if (all) on = (int)k; }
          if (on < 0) { ok = false; break; } used[(size_t)on] = 1; } }
      if (!ok) { no("an edge between them does not run along the common border"); continue; }
      for (size_t k = 0; k < ms.size() && ok; ++k) { if (!used[k]) continue; const Nurbs &A = ms[k].A, &Wk = ms[k].W; const double v0 = A.kv.front(), v1 = A.kv.back(), uj = A.ku.back();
        // (the normals: of A at its border, of the joint surface just beyond the joint - the second surface's, the same way up)
        for (int i = 0; i < 9 && ok; ++i) { const double v = v0 + (v1 - v0) * (i + 0.5) / 9.0; const D3 nA = normalAtUmax(A, v);
          const double hu = 1e-5 * (Wk.ku.back() - uj), hv = 1e-5 * (v1 - v0), va = std::min(std::max(v, v0 + hv), v1 - hv);
          const D3 nB = unitD(crossD(at(Wk, uj + hu, va) - at(Wk, uj, va), at(Wk, uj, va + hv) - at(Wk, uj, va - hv)));
          if (!(lenD(crossD(nA, nB)) < 0.0175) || !(dotD(nA, nB) > 0)) ok = false; } }
      if (!ok) { no("the two do not touch along the common border (their normals differ by a degree or more)"); continue; }
      size_t take = 0; while (take < ms.size() && !used[take]) ++take; if (take == ms.size()) continue;
      Nurbs W = std::move(ms[take].W); const bool flipA = ms[take].flipA, flipB = ms[take].flipB;
      // the joint surface in the place of the first; the faces of the second are faces of it
      if (extrusion && !(W.dv == 1 && W.nv == 2)) { no("surfaces of linear extrusion that are not of degree 1 along their rulings"); continue; }
      LooseSurface S; S.kind = -1; S.type = extrusion ? "SURFACE_OF_LINEAR_EXTRUSION" : "B_SPLINE_SURFACE"; step_detail::sampleNurbs(W, S.pts, S.nrm); S.nurbs = std::make_shared<const Nurbs>(std::move(W));
      out.surfs[(size_t)sa] = std::move(S);
      for (LooseBFace& f : out.faces) { if (f.surf == sa) { if (flipA) f.same = !f.same; } else if (f.surf == sb) { f.surf = sa; if (flipB) f.same = !f.same; } }
      if (dbg) std::printf("dbg: join: file surfaces %d and %d are one surface (in the place of %d)\n", sa, sb, sa);
      isKind.erase(sa); ++made; again = true;
      { std::set<std::pair<int, int>> keep; for (const auto& t : tried) if (t.first != sa && t.second != sa && t.first != sb && t.second != sb) keep.insert(t); tried.swap(keep); }
      break;  // (the list of edges between surfaces is no longer the one above)
    }
  }
  return made;
}

}  // namespace geonel::exact
