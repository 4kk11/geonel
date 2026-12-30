// step_welded.hpp — a STEP solid whose curved faces are whole B-spline surfaces AND whole bands of cylinders or cones
// between them, taken in as ONE whole NURBS solid (docs/DESIGN.md "接する面をまとめる: 帯を自由曲面の端の列から作る").
//
// Included by step_trimmed.hpp, in the middle (it uses that file's Foot and small vector helpers); not meant to be
// included by itself.
//
// The whole-surface reader of step.hpp (wholeNurbsSolidOfBrep) takes a B-rep whose curved faces are whole B-spline
// surfaces closed by planar caps, and refuses a face on a cylinder next to them. Here such a face is taken in when it
// is a whole BAND of its cylinder or cone - bounded by two circles round the axis (and two straight lines, or none) -
// and one of its circles is the end row of a whole free-form surface: a bottle neck on a swept body, the straight end
// of a bent pipe. Along that circle the two faces usually touch (the neck goes on smoothly), so the two cannot be two
// whole solids of a formula: their curve is no transversal intersection. They are made ONE solid instead, and the
// circle a seam inside it:
//   * the free-form surfaces are taken as the file gives them (as wholeNurbsSolidOfBrep does);
//   * a band is NOT made from the file's axis and radius. It is the ruled patch between two rows of control points:
//     the end row of the free-form surface it meets - the very control points, so the seam is exact by construction -
//     and that row moved along the axis (a cylinder) or moved and scaled about the axis (a cone), or the end row of
//     the free-form surface at its other circle, or the row of the band next to it;
//   * the planar faces are the caps that solidFrom puts on the loops left open.
// What is exact: the solid is closed and oriented (solidFrom, analyze: control points compared as rationals).
// What is checked in doubles, at sample points, and refused when off (it is the repair step of a reader, not a
// decision of topology): every band patch lies within tol of the file's cylinder or cone; every vertex of the file is
// a corner of a patch; every cap is a planar face of the file; and no two patches cross (triangles of an 8 x 8 grid
// per patch; of two patches that share a corner only the triangles away from their borders - a crossing smaller than
// a grid cell, or beside a shared edge, or through a cap, is NOT found: this is a sampled check, not a proof. The
// whole-surface reader of step.hpp does not look for crossings at all).
// Refused (false, with the reason), at once and before anything costly: any other kind of face (a torus, a sphere, a
// trimmed face, a cylinder cut by anything but its own circles and lines), a band that no free-form surface leads to.
#pragma once

namespace geonel::exact {
namespace steptrim_detail {
inline bool& weldedLast() { static bool f = false; return f; }  // (the last solid that trimmedSolidOfBrep read was read here)

namespace welded_detail {
struct Row { int deg = 0; std::vector<Q> kn, w; std::vector<V3> p; };
inline Row sideRow(const step_detail::RawSurface& R, int side) {  // 0: u first, 1: u last (along v); 2: v first, 3: v last (along u)
  Row r; const size_t nu = (size_t)R.nu, nv = (size_t)R.nv;
  auto take = [&](size_t q) { r.p.push_back(R.pts[q]); r.w.push_back(R.w.empty() ? Q(1) : R.w[q]); };
  if (side < 2) { for (size_t j = 0; j < nv; ++j) take((side == 0 ? 0 : nu - 1) * nv + j); r.deg = R.dv; r.kn = R.kv; }
  else { for (size_t i = 0; i < nu; ++i) take(i * nv + (side == 2 ? 0 : nv - 1)); r.deg = R.du; r.kn = R.ku; }
  return r;
}
inline Row turnedRow(Row r) { std::reverse(r.p.begin(), r.p.end()); std::reverse(r.w.begin(), r.w.end()); const Q sum = r.kn.front() + r.kn.back(); std::reverse(r.kn.begin(), r.kn.end()); for (Q& k : r.kn) k = sum - k; return r; }
// the same degree, number of points, knots (as parts of their range) and weights (up to one factor): a ruled patch between the two is a patch
inline bool sameShape(const Row& a, const Row& b) {
  if (a.deg != b.deg || a.p.size() != b.p.size() || a.kn.size() != b.kn.size()) return false;
  const Q la = a.kn.back() - a.kn.front(), lb = b.kn.back() - b.kn.front(); if (la.sign() <= 0 || lb.sign() <= 0) return false;
  for (size_t i = 0; i < a.kn.size(); ++i) if ((a.kn[i] - a.kn.front()) * lb != (b.kn[i] - b.kn.front()) * la) return false;
  for (size_t i = 0; i < a.w.size(); ++i) if (a.w[i] * b.w[0] != b.w[i] * a.w[0]) return false;
  return true;
}
struct Tri { D3 p[3]; D3 lo, hi; int patch; bool inner; };
// a side of one triangle goes through the inside of the other (touching does not count)
inline bool segThrough(const D3& p, const D3& q, const Tri& t) {
  const D3 e1 = t.p[1] - t.p[0], e2 = t.p[2] - t.p[0], n = crossD(e1, e2); const double nn = dotD(n, n); if (!(nn > 0)) return false;
  const double dp = dotD(n, p - t.p[0]), dq = dotD(n, q - t.p[0]), scale = std::sqrt(nn) * (lenD(e1) + lenD(e2)) * 1e-9;
  if (!((dp > scale && dq < -scale) || (dp < -scale && dq > scale))) return false;
  const D3 x = p + (q - p) * (dp / (dp - dq)), w = x - t.p[0];
  const double b1 = dotD(crossD(w, e2), n) / nn, b2 = dotD(crossD(e1, w), n) / nn;
  return b1 > 1e-6 && b2 > 1e-6 && b1 + b2 < 1 - 1e-6;
}
inline bool cross(const Tri& a, const Tri& b) { for (int k = 0; k < 3; ++k) if (segThrough(a.p[k], a.p[(k + 1) % 3], b) || segThrough(b.p[k], b.p[(k + 1) % 3], a)) return true; return false; }
// Do two patches of the solid cross? Sampled: see the head of the file.
inline bool patchesCross(const NurbsSolid& ns) {
  const int n = 8; std::vector<Tri> tris; std::map<V3, int, V3Less> ids; std::vector<std::array<int, 4>> corner(ns.patches.size());
  for (size_t pi = 0; pi < ns.patches.size(); ++pi) {
    const BezierPatch& P = ns.patches[pi]; const int du = P.du, dv = P.dv;
    const int cs[4][2] = {{0, 0}, {du, 0}, {du, dv}, {0, dv}};
    for (int c = 0; c < 4; ++c) { const V3 x = fromH(P.at(cs[c][0], cs[c][1])); auto it = ids.find(x); if (it == ids.end()) it = ids.emplace(x, (int)ids.size()).first; corner[pi][(size_t)c] = it->second; }
    std::vector<std::array<double, 4>> h(P.h.size()); for (size_t i = 0; i < h.size(); ++i) for (int c = 0; c < 4; ++c) h[i][(size_t)c] = P.h[i][c].toDouble();
    auto at = [&](double s, double t) { std::vector<std::array<double, 4>> col((size_t)du + 1);
      for (int i = 0; i <= du; ++i) { std::vector<std::array<double, 4>> r(h.begin() + (size_t)i * ((size_t)dv + 1), h.begin() + ((size_t)i + 1) * ((size_t)dv + 1)); for (int l = dv; l >= 1; --l) for (int j = 0; j < l; ++j) for (size_t c = 0; c < 4; ++c) r[(size_t)j][c] = r[(size_t)j][c] * (1 - t) + r[(size_t)j + 1][c] * t; col[(size_t)i] = r[0]; }
      for (int l = du; l >= 1; --l) for (int i = 0; i < l; ++i) for (size_t c = 0; c < 4; ++c) col[(size_t)i][c] = col[(size_t)i][c] * (1 - s) + col[(size_t)i + 1][c] * s;
      return D3{col[0][0] / col[0][3], col[0][1] / col[0][3], col[0][2] / col[0][3]}; };
    std::vector<D3> g; for (int i = 0; i <= n; ++i) for (int j = 0; j <= n; ++j) g.push_back(at((double)i / n, (double)j / n));
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int half = 0; half < 2; ++half) {
      Tri t; t.patch = (int)pi; t.inner = i >= 1 && i <= n - 2 && j >= 1 && j <= n - 2;
      const D3 a = g[(size_t)(i * (n + 1) + j)], b = g[(size_t)((i + 1) * (n + 1) + j)], c = g[(size_t)((i + 1) * (n + 1) + j + 1)], d = g[(size_t)(i * (n + 1) + j + 1)];
      if (half == 0) { t.p[0] = a; t.p[1] = b; t.p[2] = c; } else { t.p[0] = a; t.p[1] = c; t.p[2] = d; }
      t.lo = t.hi = t.p[0]; for (int k = 1; k < 3; ++k) for (size_t c2 = 0; c2 < 3; ++c2) { t.lo[c2] = std::min(t.lo[c2], t.p[k][c2]); t.hi[c2] = std::max(t.hi[c2], t.p[k][c2]); }
      tris.push_back(t);
    }
  }
  std::sort(tris.begin(), tris.end(), [](const Tri& a, const Tri& b) { return a.lo[0] < b.lo[0]; });
  for (size_t i = 0; i < tris.size(); ++i) for (size_t j = i + 1; j < tris.size() && tris[j].lo[0] <= tris[i].hi[0]; ++j) {
    const Tri &a = tris[i], &b = tris[j]; if (a.patch == b.patch) continue;
    if (a.lo[1] > b.hi[1] || b.lo[1] > a.hi[1] || a.lo[2] > b.hi[2] || b.lo[2] > a.hi[2]) continue;
    bool nb = false; for (int x : corner[(size_t)a.patch]) for (int y : corner[(size_t)b.patch]) if (x == y) nb = true;
    if (nb && !(a.inner && b.inner)) continue;
    if (cross(a, b)) return true;
  }
  return false;
}
}  // namespace welded_detail

inline bool weldedSolidOfBrep(const LooseBrep& in, double tol, NurbsSolid& out, std::string& why) {
  using step_detail::Nurbs; using step_detail::RawSurface; using step_detail::snapQ; using welded_detail::Row;
  const size_t NF = in.faces.size(), NE = in.edges.size();
  // ---- 1. the kinds of the faces: nothing but planes, whole free-form surfaces, cylinders and cones (cheap; most solids leave here)
  std::vector<int> kind(NF, -1); size_t nFree = 0, nBand = 0, nPlane = 0;  // 0 a plane, 1 free-form, 2 a band
  for (size_t fi = 0; fi < NF; ++fi) {
    const LooseBFace& f = in.faces[fi];
    if (f.shell != 0) { why = "a void"; return false; }
    if (f.surf < 0 || f.surf >= (int)in.surfs.size()) { why = "a face without a surface"; return false; }
    for (const auto& l : f.loops) for (const LooseUse& u : l) if (u.edge < 0 || u.edge >= (int)NE || in.edges[(size_t)u.edge].v0 < 0 || in.edges[(size_t)u.edge].v1 < 0 || in.edges[(size_t)u.edge].v0 >= (int)in.verts.size() || in.edges[(size_t)u.edge].v1 >= (int)in.verts.size()) { why = "a loop with an unknown edge"; return false; }
    const LooseSurface& S = in.surfs[(size_t)f.surf];
    if (S.nurbs) { kind[fi] = 1; ++nFree; }
    else if (S.kind == 0) { if (f.loops.size() != 1) { why = "a planar face with a hole"; return false; } kind[fi] = 0; ++nPlane; }
    else if (S.kind == 1 || S.kind == 3) { kind[fi] = 2; ++nBand; }
    else { why = "a face on a surface of the kind " + S.type + ": neither a whole free-form surface nor a band of a cylinder or cone"; return false; }
  }
  if (!nFree || !nBand) { why = "no cylinder or cone beside whole free-form surfaces"; return false; }
  std::vector<std::vector<int>> uses(NE);
  for (size_t fi = 0; fi < NF; ++fi) for (const auto& l : in.faces[fi].loops) for (const LooseUse& u : l) uses[(size_t)u.edge].push_back((int)fi);
  // ---- 2. the bands: two circles round the axis, at two heights, and straight lines (or none) between them
  struct Level { int edge = -1, other = -1; double h = 0, r = 0; D3 c{{0, 0, 0}}; };
  struct Band { int face = -1; Level lv[2]; bool built = false; Row row[2]; };
  std::vector<Band> bands;
  for (size_t fi = 0; fi < NF; ++fi) {
    if (kind[fi] != 2) continue; const LooseBFace& f = in.faces[fi]; const LooseSurface& S = in.surfs[(size_t)f.surf]; const D3 o = arr(S.o), a = unitD(arr(S.a)); Band B; B.face = (int)fi; int nl = 0;
    for (const auto& l : f.loops) for (const LooseUse& u : l) {
      const LooseEdge& E = in.edges[(size_t)u.edge]; const LooseCurve* c = E.curve >= 0 && E.curve < (int)in.curves.size() ? &in.curves[(size_t)E.curve] : nullptr;
      if (uses[(size_t)u.edge].size() != 2) { why = "an edge that two faces do not share"; return false; }
      if (E.curve == -2 || (c && c->kind == 0)) continue;  // (a straight line: a ruling, or the seam of a whole band)
      if (!c || c->kind != 1) { why = "a cylinder or cone cut by a curve that is neither a circle round its axis nor a straight line (a trimmed face)"; return false; }
      const D3 cc = arr(c->o), w = cc - o; const D3 v = in.verts[(size_t)E.v0];
      if (!(std::fabs(dotD(unitD(arr(c->a)), a)) > 1 - 1e-9) || lenD(w - a * dotD(w, a)) > tol) { why = "a cylinder or cone cut by a circle that is not round its axis (a trimmed face)"; return false; }
      Level L; L.edge = u.edge; L.c = cc; L.h = dotD(w, a); L.r = lenD((v - cc) - a * dotD(v - cc, a)); L.other = uses[(size_t)u.edge][0] == (int)fi ? uses[(size_t)u.edge][1] : uses[(size_t)u.edge][0];
      if (L.other == (int)fi) { why = "a cylinder or cone that meets itself along a circle"; return false; }
      if (nl == 2) { why = "a band of a cylinder or cone with more than two circles (its circle in several edges: not yet)"; return false; }
      B.lv[nl++] = L;
    }
    if (nl != 2 || !(std::fabs(B.lv[0].h - B.lv[1].h) > tol) || !(B.lv[0].r > tol) || !(B.lv[1].r > tol)) { why = "a cylinder or cone face that is not a band between two circles round its axis"; return false; }
    if (B.lv[0].h > B.lv[1].h) std::swap(B.lv[0], B.lv[1]);
    bands.push_back(B);
  }
  // ---- 3. the free-form surfaces, whole (as wholeNurbsSolidOfBrep takes them: every corner of the face a corner of the surface; points within tol are one point)
  std::vector<RawSurface> raw; std::vector<int> rawOf(NF, -1); std::set<int> used;
  { std::vector<std::array<double, 3>> reps; std::map<std::array<long long, 3>, std::vector<int>> grid; std::vector<double> wreps;
    auto cell = [&](const std::array<double, 3>& x) { return std::array<long long, 3>{(long long)std::floor(x[0] / tol), (long long)std::floor(x[1] / tol), (long long)std::floor(x[2] / tol)}; };
    auto welded = [&](const std::array<double, 3>& x) {
      const auto c = cell(x);
      for (long long dx = -1; dx <= 1; ++dx) for (long long dy = -1; dy <= 1; ++dy) for (long long dz = -1; dz <= 1; ++dz) {
        const auto it = grid.find({c[0] + dx, c[1] + dy, c[2] + dz}); if (it == grid.end()) continue;
        for (int r : it->second) if (lenD(reps[(size_t)r] - x) <= tol) return reps[(size_t)r];
      }
      grid[c].push_back((int)reps.size()); reps.push_back(x); return x;
    };
    auto weldedW = [&](double w) { for (double r : wreps) if (std::fabs(r - w) <= 1e-12 * std::max(1.0, std::fabs(r))) return r; wreps.push_back(w); return w; };
    for (size_t fi = 0; fi < NF; ++fi) {
      if (kind[fi] != 1) continue; const LooseBFace& f = in.faces[fi]; const Nurbs& nb = *in.surfs[(size_t)f.surf].nurbs;
      if (!used.insert(f.surf).second) { why = "two faces on one B-spline surface (trimmed)"; return false; }
      const double u0 = nb.ku[(size_t)nb.du], u1 = nb.ku[(size_t)nb.nu], v0 = nb.kv[(size_t)nb.dv], v1 = nb.kv[(size_t)nb.nv];
      double cs[4][3]; nb.eval(u0, v0, cs[0]); nb.eval(u1, v0, cs[1]); nb.eval(u1, v1, cs[2]); nb.eval(u0, v1, cs[3]);
      for (const auto& l : f.loops) for (const LooseUse& u : l) for (int v : {in.edges[(size_t)u.edge].v0, in.edges[(size_t)u.edge].v1}) {
        bool corner = false; for (int c = 0; c < 4; ++c) if (lenD(in.verts[(size_t)v] - arr(cs[c])) <= tol) corner = true;
        if (!corner) { why = "a face on a B-spline surface that ends away from the surface's corners (trimmed)"; return false; }
      }
      RawSurface R; R.du = nb.du; R.dv = nb.dv; R.nu = nb.nu; R.nv = nb.nv; bool rational = false;
      for (double k : nb.ku) R.ku.push_back(Q::fromDouble(k));
      for (double k : nb.kv) R.kv.push_back(Q::fromDouble(k));
      for (const auto& x0 : nb.xyz) { const std::array<double, 3> x = welded(x0); R.pts.push_back(V3(snapQ(x[0]), snapQ(x[1]), snapQ(x[2]))); }
      for (double x0 : nb.w) { const double x = weldedW(x0); R.w.push_back(snapQ(x)); if (x != 1) rational = true; }
      if (!rational) R.w.clear();
      rawOf[fi] = (int)raw.size(); raw.push_back(std::move(R));
    } }
  step_detail::flattenEnds(raw, tol);  // (the end rows - circles written in doubles - into their planes, before the bands are made from them)
  // ---- 4. the rows of the bands
  // the end row of free-form face g that runs along the circle of a level (doubles: which of the four sides lies on that circle)
  auto rowAlong = [&](int g, const Level& L, const D3& a, Row& r) {
    const Nurbs& nb = *in.surfs[(size_t)in.faces[(size_t)g].surf].nurbs; const double u0 = nb.ku[(size_t)nb.du], u1 = nb.ku[(size_t)nb.nu], v0 = nb.kv[(size_t)nb.dv], v1 = nb.kv[(size_t)nb.nv];
    const LooseEdge& E = in.edges[(size_t)L.edge]; const D3 A = in.verts[(size_t)E.v0], Bv = in.verts[(size_t)E.v1]; const D3 mid = edgePoints(in, E, 2)[1]; int found = -1;
    for (int side = 0; side < 4; ++side) {
      auto at = [&](double t) { double x[3]; if (side < 2) nb.eval(side == 0 ? u0 : u1, v0 + (v1 - v0) * t, x); else nb.eval(u0 + (u1 - u0) * t, side == 2 ? v0 : v1, x); return arr(x); };
      bool on = true; for (int i = 0; i <= 16 && on; ++i) { const D3 w = at(i / 16.0) - L.c; const double h = dotD(w, a); on = std::fabs(h) <= tol && std::fabs(lenD(w - a * h) - L.r) <= tol; }
      if (!on) continue;
      const D3 p = at(0), q = at(1);
      if (!((lenD(p - A) <= tol && lenD(q - Bv) <= tol) || (lenD(p - Bv) <= tol && lenD(q - A) <= tol))) continue;  // (the whole side is the whole edge)
      if (E.v0 != E.v1 && !(dotD(at(0.5) - L.c, mid - L.c) > 0)) continue;  // (the arc, not the rest of its circle)
      if (found >= 0) return false;
      found = side;
    }
    if (found < 0) return false;
    r = welded_detail::sideRow(raw[(size_t)rawOf[(size_t)g]], found); return true;
  };
  auto snap3 = [&](const D3& x) { return V3(snapQ(x[0]), snapQ(x[1]), snapQ(x[2])); };
  auto toD = [](const V3& v) { return D3{v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; };
  std::map<int, std::pair<size_t, int>> rowAtEdge;  // (an edge between two bands: the band that was made first, and its level)
  for (bool progress = true; progress;) {
    progress = false;
    for (size_t bi = 0; bi < bands.size(); ++bi) {
      Band& B = bands[bi]; if (B.built) continue; const LooseSurface& S = in.surfs[(size_t)in.faces[(size_t)B.face].surf]; const D3 a = unitD(arr(S.a));
      bool have[2] = {false, false};
      for (int k = 0; k < 2; ++k) {
        const Level& L = B.lv[k];
        if (kind[(size_t)L.other] == 1) { if (!rowAlong(L.other, L, a, B.row[k])) { why = "a free-form surface beside a cylinder or cone does not end, whole, along the circle between them"; return false; } have[k] = true; }
        else if (kind[(size_t)L.other] == 2) { const auto it = rowAtEdge.find(L.edge); if (it != rowAtEdge.end()) { B.row[k] = bands[it->second.first].row[it->second.second]; have[k] = true; } }
      }
      if (!have[0] && !have[1]) continue;
      if (have[0] && have[1]) {
        // two rows that are given: the same shape, and running the same way round (the one that fits the surface is found below, at the samples: here the one whose first points lie on one ruling)
        if (!welded_detail::sameShape(B.row[0], B.row[1])) { B.row[1] = welded_detail::turnedRow(B.row[1]); if (!welded_detail::sameShape(B.row[0], B.row[1])) { why = "the two rows of control points at the ends of a band differ in degree, knots or weights (not yet)"; return false; } }
        else {
          // (which way round the second row runs: the way in which its points lie over the first row's, seen along the axis)
          const D3 o = arr(S.o); auto radial = [&](const V3& p) { const D3 w = toD(p) - o; return unitD(w - a * dotD(w, a)); };
          auto skew = [&](const Row& r1) { double sum = 0; for (size_t i : {(size_t)0, r1.p.size() / 3, (2 * r1.p.size()) / 3}) sum += lenD(radial(r1.p[i]) - radial(B.row[0].p[i])); return sum; };
          const Row t = welded_detail::turnedRow(B.row[1]); if (welded_detail::sameShape(B.row[0], t) && skew(t) < skew(B.row[1])) B.row[1] = t;
        }
      } else {
        const int k = have[0] ? 0 : 1, o2 = 1 - k; const Level &L = B.lv[k], &M = B.lv[o2];
        const V3 ca = snap3(L.c), T = snap3(a * (M.h - L.h)); const double ratio = M.r / L.r; const Q rho = std::fabs(ratio - 1) <= 1e-9 ? Q(1) : snapQ(ratio);
        B.row[o2] = B.row[k]; for (V3& p : B.row[o2].p) p = ca + T + (p - ca) * rho;
      }
      B.built = true; progress = true;
      for (int k = 0; k < 2; ++k) if (kind[(size_t)B.lv[k].other] == 2 && !rowAtEdge.count(B.lv[k].edge)) rowAtEdge[B.lv[k].edge] = {bi, k};
    }
  }
  for (const Band& B : bands) if (!B.built) { why = "a cylinder or cone face that no whole free-form surface leads to"; return false; }
  // (a band between two bands that were both made before it: its two rows are given - done above; an edge between two bands whose rows differ shows as an open edge below)
  const size_t firstBand = raw.size();
  for (const Band& B : bands) {
    RawSurface R; R.du = 1; R.dv = B.row[0].deg; R.nu = 2; R.nv = (int)B.row[0].p.size(); R.ku = {Q(0), Q(0), Q(1), Q(1)}; R.kv = B.row[0].kn; bool rational = false;
    for (int k = 0; k < 2; ++k) for (size_t j = 0; j < B.row[k].p.size(); ++j) { R.pts.push_back(B.row[k].p[j]); R.w.push_back(B.row[k].w[j] * B.row[0].w[0] / B.row[k].w[0]); if (R.w.back() != Q(1)) rational = true; }
    if (!rational) R.w.clear();
    raw.push_back(std::move(R));
  }
  step_detail::flattenEnds(raw, tol);
  // ---- 5. one solid; and what it must agree with
  std::vector<NurbsSurface> surfaces;
  for (const RawSurface& R : raw) {
    try { surfaces.push_back(NurbsSurface::make(R.du, R.dv, R.ku, R.kv, R.pts, R.w)); }
    catch (const BoolError& e) { why = std::string("a B-spline surface the kernel does not take: ") + e.what(); return false; }
  }
  NurbsSolid ns;
  try { ns = solidFrom(surfaces); } catch (const BoolError& e) { why = std::string("the whole surfaces and the bands between them do not make a solid: ") + e.what(); return false; }
  const NTopo t = analyze(ns);
  if (!t.closed || !t.oriented) { why = "the whole surfaces and the bands do not close up"; return false; }
  if (t.S != 1) { why = "the whole surfaces and the bands make more than one shell"; return false; }
  if (ns.caps.size() != nPlane) { why = "the planar faces of the file are not the planes that close the open ends"; return false; }
  { std::vector<char> taken(NF, 0);  // every cap: in the plane of a planar face of the file
    for (const NurbsSolid::Cap& c : ns.caps) {
      const D3 n = toD(c.n); const double nl = lenD(n), d = c.d.toDouble() / nl; bool ok = false;
      for (size_t fi = 0; fi < NF && !ok; ++fi) { if (kind[fi] != 0 || taken[fi]) continue; const LooseSurface& S = in.surfs[(size_t)in.faces[fi].surf]; const D3 a = unitD(arr(S.a));
        if (lenD(crossD(n * (1 / nl), a)) > 1e-6) continue; if (std::fabs(dotD(n * (1 / nl), arr(S.o)) - d) > tol) continue;
        const D3 v = in.verts[(size_t)in.edges[(size_t)in.faces[fi].loops[0][0].edge].v0]; bool at = false;  // (and the face is at this cap: one of its vertices is a corner of the cap's loop)
        for (const auto& e : c.edges) for (const H4& x : nsolid_detail::side(ns.patches[(size_t)e.first], e.second)) if (lenD(toD(fromH(x)) - v) <= tol) at = true;
        if (at) { taken[fi] = 1; ok = true; } }
      if (!ok) { why = "a cap of the welded solid is no planar face of the file"; return false; }
    } }
  { // every band patch within tol of the file's cylinder or cone (5 x 5 points of each patch)
    size_t pi = 0; for (size_t s = 0; s < firstBand; ++s) pi += surfaces[s].patches().size();
    for (size_t b = 0; b < bands.size(); ++b) { const Foot F(in.surfs[(size_t)in.faces[(size_t)bands[b].face].surf]);
      for (const BezierPatch& P : surfaces[firstBand + b].patches()) { (void)P; const BezierPatch& G = ns.patches[pi++];
        for (int i = 0; i <= 4; ++i) for (int j = 0; j <= 4; ++j) { const D3 x = toD(G.eval(Q(i, 4), Q(j, 4))); D3 ft, n; if (!F.at(x, ft, n) || lenD(ft - x) > tol) { why = "a band made from the rows of its neighbours is further than the tolerance from the file's cylinder or cone"; return false; } } } } }
  { // every vertex of the file: a corner of a patch
    std::vector<D3> cs; for (const BezierPatch& P : ns.patches) for (int c = 0; c < 4; ++c) cs.push_back(toD(fromH(P.at(c == 1 || c == 2 ? P.du : 0, c >= 2 ? P.dv : 0))));
    for (const D3& v : in.verts) { bool ok = false; for (const D3& c : cs) if (lenD(c - v) <= tol) { ok = true; break; } if (!ok) { why = "a vertex of the file is no corner of the welded surfaces"; return false; } } }
  if (welded_detail::patchesCross(ns)) { why = "two patches of the welded solid cross (at sample triangles)"; return false; }
  out = std::move(ns); return true;
}
}  // namespace steptrim_detail
}  // namespace geonel::exact
