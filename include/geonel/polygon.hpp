// fast/fb_polygon.hpp — what the control points span (Rhino: ExtractControlPolygon).
//
//   controlPolygon(path)       the polyline through the control points of a curve, piece after piece; closed where the curve is
//   controlMesh(S, face)       the net of the control points of the surface of a face, as a mesh of quadrangles
//   controlNet(S, face)        the same as a sheet: one face for every four neighbours (three where a side of the surface is one
//                              point), flat where they are. The surface as fb_affine.hpp gives it as a B-spline, cut to the face's own range
// Weights have no say. Refused (FastError): input
#pragma once
#include "fb_cap.hpp"
#include "fb_affine.hpp"
#include "fb_nurbs.hpp"
#include "fb_patches.hpp"
#include "fb_polymesh.hpp"
#include "fb_wire.hpp"

namespace fb {

inline Path controlPolygon(const Path& in) {
  if (in.empty()) throw FastError("input", "no curve is given"); std::vector<P3> p; bool shut = wireClosed(in); double size = std::max(wireBox(in).size(), 1e-300); for (const Strand& s : in) { std::vector<P3> c; if (in.size() == 1 && s.c.kind == Curve::BSpline && !s.rev && nurbs::periodic(s.c) && s.t0 <= s.c.k.lo() && s.t1 >= s.c.k.hi()) { c.assign(s.c.cp.begin(), s.c.cp.end() - s.c.k.deg); shut = true; } else c = fsweep::splineOf(s).cp; for (const P3& x : c) if (p.empty() || dist(p.back(), x) > 1e-12 * size) p.push_back(x); }
  if (shut && p.size() > 1 && dist(p[0], p.back()) <= 1e-9 * size) p.pop_back(); if (p.size() < 2) throw FastError("input", "a curve of no length"); return linePath(p, shut && p.size() > 2); }

namespace fpolygon {
// the surface of a face whose control points are meant: ends clamped, so that what closes has its first row again at the end
inline Surf surfOf(const Solid& S, int face) { if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); Surf s = S.f[(size_t)face].s.kind == Surf::BSpline ? S.f[(size_t)face].s : nurbsOf(S, face); for (int d = 0; d < 2; ++d) if (nurbs::periodic(nurbs::netOf(s, d))) s = nurbs::along(s, d, [](const nurbs::Net& n) { return nurbs::clampedNet(n); }); if ((size_t)s.ku.count() * (size_t)s.kv.count() > 40000) throw FastError("input", "too many control points"); return s; }
}  // namespace fpolygon

inline PolyMesh controlMesh(const Solid& S, int face) {
  const Surf s = fpolygon::surfOf(S, face); const int nu = s.ku.count(), nv = s.kv.count(); PolyMesh M; M.v = s.cp; const bool flip = S.f[(size_t)face].flip; for (int i = 0; i + 1 < nu; ++i) for (int j = 0; j + 1 < nv; ++j) { const int a = i * nv + j, b = a + nv; if (flip) M.f.push_back({{a, a + 1, b + 1, b}}); else M.f.push_back({{a, b, b + 1, a + 1}}); } Box b; for (const P3& p : s.cp) b.add(p); return welded(M, 1e-9 * b.size()); }

inline Solid controlNet(const Solid& S, int face) {
  const Surf s = fpolygon::surfOf(S, face);
  const int nu = s.ku.count(), nv = s.kv.count(); auto at = [&](int i, int j) { return s.cp[(size_t)i * (size_t)nv + (size_t)j]; }; Box b; for (const P3& p : s.cp) b.add(p); const double e = 1e-9 * b.size(); std::vector<std::vector<Surf>> g; auto same = [&](const P3& p, const P3& q) { return dist(p, q) <= e; };
  bool ringU = true, ringV = true; for (int j = 0; j < nv; ++j) ringU = ringU && same(at(0, j), at(nu - 1, j)); for (int i = 0; i < nu; ++i) ringV = ringV && same(at(i, 0), at(i, nv - 1)); ringU = ringU && nu > 3; ringV = ringV && nv > 3;
  // rows of points that are one with the next (a knot written often enough) would make faces of no width
  auto kept = [&](bool u) { std::vector<int> k{0}; const int n = u ? nu : nv, m = u ? nv : nu; for (int i = 1; i < n; ++i) { bool one = true; for (int j = 0; j < m && one; ++j) one = u ? same(at(i, j), at(k.back(), j)) : same(at(j, i), at(j, k.back())); if (!one) k.push_back(i); } return k; }; const std::vector<int> U = kept(true), V = kept(false); if (U.size() < 2 || V.size() < 2) throw FastError("input", "a surface of no width");
  for (size_t i = 0; i + 1 < U.size(); ++i) { g.emplace_back(); for (size_t j = 0; j + 1 < V.size(); ++j) { Surf q; q.kind = Surf::BSpline; q.ku.deg = q.kv.deg = 1; q.ku.t = q.kv.t = {0, 0, 1, 1}; q.cp = {at(U[i], V[j]), at(U[i], V[j + 1]), at(U[i + 1], V[j]), at(U[i + 1], V[j + 1])}; g.back().push_back(q); } }
  Solid R = patchSolid(g, ringU, ringV, false); if (S.f[(size_t)face].flip) { bool open = false; std::vector<int> n(R.e.size(), 0); for (const Face& f : R.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; for (int k : n) open = open || k == 1; if (open) for (Face& f : R.f) fcap::turn(f); } R.unit = S.unit; R.unitInMetres = S.unitInMetres; return R; }

}  // namespace fb
