// ops.hpp — operations around the Boolean (M7, first step): where a point lies, the shells and the pieces of a solid,
// cutting a solid in two by a plane, and the cut face itself (a section: faces without a solid behind them).
//
// Everything here is built from the exact parts of the kernel: the pieces are found by exact point-in-solid tests, the
// two halves are Booleans with a block that has the plane as one of its faces. What is evaluated in doubles is said so.
#pragma once
#include "mixed.hpp"
#include <memory>

namespace geonel::exact {

// ---------------------------------------------------------------- where a rational point lies
// +1 inside, -1 outside. A point on the boundary - or on a curved surface of the solid, also beyond its faces there -
// is refused with BoolError("degenerate"): telling "on the face" from "on the surface next to the face" is not done here.
// Solids with faces cut out of a torus are refused (BoolError "unsupported"); whole tori are fine.
inline int pointInSolid(const MixedSolid& m, const V3& p) {
  for (const MFace& f : m.faces) if (f.tor >= 0 && !f.loops.empty()) throw BoolError("unsupported", "point location in a solid with faces cut out of a torus");
  MixedSolid none;
  detail::GenBooler b(m, none, Op::Union);
  return b.pointInOperand(0, p) ? 1 : -1;
}

// Many points against one solid: the solid is prepared once (for a solid with faces on NURBS patches that is the costly
// part - the charts of its surfaces and its faces in them). at(p): +1 inside, -1 outside; a point of the boundary is
// refused with BoolError("degenerate"), as by pointInSolid.
class PointLocator {
 public:
  explicit PointLocator(const MixedSolid& m) : m_(m), b_(new detail::GenBooler(m_, none_, Op::Union)) {
    for (const MFace& f : m_.faces) if (f.tor >= 0 && !f.loops.empty()) throw BoolError("unsupported", "point location in a solid with faces cut out of a torus");
  }
  int at(const V3& p) { return b_->pointInOperand(0, p) ? 1 : -1; }
 private:
  MixedSolid m_, none_; std::unique_ptr<detail::GenBooler> b_;
};

// ---------------------------------------------------------------- shells and pieces
namespace detail {
using EdgeKey = std::tuple<int, int, int, int>;
inline EdgeKey edgeKey(const HalfEdge& e, bool* fwd = nullptr) {
  bool f; EdgeKey k;
  if (e.kind == EKind::Line) { k = EdgeKey{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)}; f = e.from < e.to; }
  else if (e.kind == EKind::Arc) { k = EdgeKey{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to}; f = !e.rev; }
  else if (e.kind == EKind::Quartic) { k = EdgeKey{3, e.mid, std::min(e.from, e.to), std::max(e.from, e.to)}; f = e.from < e.to; }
  else if (e.kind == EKind::Toric) { k = EdgeKey{4, e.conic, std::min(e.from, e.to), std::max(e.from, e.to)}; f = e.from < e.to; }
  else { k = EdgeKey{2, e.conic, -1, -1}; f = !e.rev; }
  if (fwd) *fwd = f;
  return k;
}
inline std::vector<EdgeKey> faceEdges(const MFace& f) { std::vector<EdgeKey> k; for (const auto& l : f.loops) for (const auto& e : l) k.push_back(edgeKey(e)); std::sort(k.begin(), k.end()); return k; }
// the same surface, seen from the two sides (exact)
inline bool oppositeOnOneSurface(const MFace& x, const MFace& y) {
  if (x.planar != y.planar) return false;
  if (x.planar) return isZero(cross(x.pl.n, y.pl.n)) && isZero(x.pl.n * y.pl.d - y.pl.n * x.pl.d) && dot(x.pl.n, y.pl.n).sign() < 0;
  return x.cyl == y.cyl && x.sph == y.sph && x.cone == y.cone && x.tor == y.tor && x.outward != y.outward;
}
}  // namespace detail

// The shells: the faces that hang together along edges, each set as a solid of its own (with the tables of the whole).
// Where a sheet was let into the solid (sheetIntoSolid), more than two faces meet along an edge, and the faces are
// joined two and two as the solids on either side of the sheet demand:
//  - the two sides of a part of the sheet are "twins" (the same face back to back);
//  - along an edge where the sheet stands on a face of the solid, that face's two parts and the two twins are joined by
//    the side of the sheet on which their solid lies (HalfEdge::wedge, set by the Boolean);
//  - along an edge between two parts of the sheet, each side continues on the other part in the opposite sense.
// Other meetings of more than two faces (solids that touch along an edge) are joined all together, as before.
inline std::vector<MixedSolid> shells(const MixedSolid& m) {
  using detail::EdgeKey;
  const size_t F = m.faces.size();
  std::vector<int> uf(F); for (size_t i = 0; i < F; ++i) uf[i] = (int)i;
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  struct Use { int f; bool fwd; int wedge; };
  std::map<EdgeKey, std::vector<Use>> uses; bool many = false;
  for (size_t fi = 0; fi < F; ++fi) for (const auto& l : m.faces[fi].loops) for (const auto& e : l) { bool fw; const EdgeKey k = detail::edgeKey(e, &fw); auto& u = uses[k]; u.push_back({(int)fi, fw, (int)e.wedge}); many = many || u.size() > 2; }
  // twins: only looked for when some edge carries more than two faces
  std::vector<int> twin(F, -1);
  if (many) {
    std::map<std::vector<EdgeKey>, std::vector<int>> bySig;
    for (size_t fi = 0; fi < F; ++fi) if (!m.faces[fi].loops.empty()) bySig[detail::faceEdges(m.faces[fi])].push_back((int)fi);
    for (auto& [sig, fs] : bySig) for (size_t a = 0; a < fs.size(); ++a) for (size_t b = a + 1; b < fs.size(); ++b)
      if (twin[fs[a]] < 0 && twin[fs[b]] < 0 && detail::oppositeOnOneSurface(m.faces[fs[a]], m.faces[fs[b]])) { twin[fs[a]] = fs[b]; twin[fs[b]] = fs[a]; }
  }
  auto join = [&](int a, int b) { uf[find(a)] = find(b); };
  for (auto& [k, u] : uses) {
    if (u.size() <= 2) { for (size_t i = 1; i < u.size(); ++i) join(u[i].f, u[0].f); continue; }
    std::vector<Use> sheetU, solidU;
    for (const Use& x : u) (twin[x.f] >= 0 ? sheetU : solidU).push_back(x);
    if (sheetU.empty()) { for (size_t i = 1; i < u.size(); ++i) join(u[i].f, u[0].f); continue; }  // (solids touching along an edge)
    std::set<int> classes; for (const Use& x : sheetU) classes.insert(std::min(x.f, twin[x.f]));
    if (!solidU.empty()) {
      if (classes.size() != 1) throw BoolError("unsupported", "two parts of a sheet meet on a face of the solid");
      for (const Use& x : u) if (x.wedge == 0) throw BoolError("internal", "an edge along a sheet without its side");
      for (size_t i = 0; i < u.size(); ++i) for (size_t j = i + 1; j < u.size(); ++j) if (u[i].wedge == u[j].wedge) join(u[i].f, u[j].f);
    } else {
      if (classes.size() == 1) { for (size_t i = 1; i < u.size(); ++i) join(u[i].f, u[0].f); continue; }  // (a part of the sheet meeting itself: a seam of its own surface)
      if (classes.size() != 2 || sheetU.size() != 4) throw BoolError("unsupported", "more than two parts of a sheet meet along an edge");
      for (size_t i = 0; i < 4; ++i) for (size_t j = i + 1; j < 4; ++j)
        if (std::min(sheetU[i].f, twin[sheetU[i].f]) != std::min(sheetU[j].f, twin[sheetU[j].f]) && sheetU[i].fwd != sheetU[j].fwd) join(sheetU[i].f, sheetU[j].f);
    }
  }
  std::map<int, int> slot; std::vector<MixedSolid> out;
  for (size_t fi = 0; fi < F; ++fi) {
    const int r = find((int)fi); auto it = slot.find(r);
    if (it == slot.end()) { it = slot.emplace(r, (int)out.size()).first; MixedSolid s = m; s.faces.clear(); out.push_back(std::move(s)); }
    out[it->second].faces.push_back(m.faces[fi]);
  }
  return out;
}

namespace detail {
// rational points on a shell (exact): its rational vertices; for a whole sphere, a point at the distance of the radius
// along an axis, when the radius is rational
inline std::vector<V3> shellPoints(const MixedSolid& s) {
  std::vector<V3> pts; std::set<int> seen;
  for (const MFace& f : s.faces) {
    for (const auto& l : f.loops) for (const auto& e : l) {
      if (e.kind == EKind::Closed) {  // a whole circle: its points along the two axes of its frame, when they are rational
        const Conic& k = s.conics.at(e.conic); Q t;
        if (closedConic(k.type) && k.semiMajor2 == k.semiMinor2) for (const V3* ax : {&k.u, &k.w}) if (rationalSqrt(k.semiMajor2 / dot(*ax, *ax), t)) { pts.push_back(k.center + *ax * t); pts.push_back(k.center - *ax * t); }
        continue;
      }
      if (!seen.insert(e.from).second) continue;
      const MVertex& v = s.verts.at(e.from);
      if (v.c[0].isRational() && v.c[1].isRational() && v.c[2].isRational()) pts.push_back(V3(v.c[0].lo(), v.c[1].lo(), v.c[2].lo()));
    }
    if (f.loops.empty() && f.sph >= 0) { const Sphere& sp = s.sphs.at(f.sph); Q r; if (rationalSqrt(sp.r2, r)) for (int c = 0; c < 3; ++c) { V3 d(Q(0), Q(0), Q(0)); d[c] = r; pts.push_back(sp.c + d); pts.push_back(sp.c - d); } }
  }
  return pts;
}
// Are the two shells the same faces, back to back? (Each face of a has a face of b on the same surface with the same
// edges; exact - tables and vertex numbers are shared.) That is what a closed sheet leaves inside a solid.
inline bool backToBack(const MixedSolid& a, const MixedSolid& b) {
  if (a.faces.size() != b.faces.size()) return false;
  std::vector<char> used(b.faces.size(), 0);
  for (const MFace& f : a.faces) {
    const auto k = faceEdges(f); bool found = false;
    for (size_t j = 0; j < b.faces.size() && !found; ++j) if (!used[j] && oppositeOnOneSurface(f, b.faces[j]) && faceEdges(b.faces[j]) == k) { used[j] = 1; found = true; }
    if (!found) return false;
  }
  return true;
}
}  // namespace detail

// The pieces: every outer shell with the cavities that lie in it, as a solid of its own. Which shell is an outer one is
// read off the sign of its volume (doubles; a shell of volume zero does not occur in a solid). Which outer shell a
// cavity belongs to is decided exactly, by a rational point of the cavity's shell: it lies inside exactly those outer
// shells that surround the cavity, and the smallest of them is the one. A cavity without a usable rational point
// (no rational vertex; a sphere whose radius is not rational) is refused with BoolError("unsupported").
inline std::vector<MixedSolid> pieces(const MixedSolid& m) {
  std::vector<MixedSolid> sh = shells(m);
  if (sh.size() <= 1) return sh;
  std::vector<double> vol(sh.size());
  for (size_t i = 0; i < sh.size(); ++i) vol[i] = volume(sh[i]);
  std::vector<int> outer, parent(sh.size(), -1);
  for (size_t i = 0; i < sh.size(); ++i) if (vol[i] > 0) outer.push_back((int)i);
  for (size_t i = 0; i < sh.size(); ++i) {
    if (vol[i] > 0) continue;
    const std::vector<V3> pts = detail::shellPoints(sh[i]);
    for (int o : outer) {
      if (detail::backToBack(sh[i], sh[o])) continue;  // (the same faces seen from the other side - the inside of a closed sheet: not its surroundings)
      bool known = false, in = false;
      for (const V3& p : pts) { try { in = pointInSolid(sh[o], p) > 0; known = true; break; } catch (const BoolError& e) { if (e.stage != "degenerate" && e.stage != "classify") throw; } }
      if (!known) throw BoolError("unsupported", "a cavity without a rational point that tells where it lies");
      if (in && (parent[i] < 0 || vol[o] < vol[parent[i]])) parent[i] = o;
    }
    if (parent[i] < 0) throw BoolError("input", "a cavity outside every outer shell");
  }
  std::vector<MixedSolid> out;
  for (int o : outer) {
    MixedSolid s = sh[o];
    for (size_t i = 0; i < sh.size(); ++i) if (parent[i] == o) s.faces.insert(s.faces.end(), sh[i].faces.begin(), sh[i].faces.end());
    out.push_back(std::move(s));
  }
  return out;
}

// ---------------------------------------------------------------- cutting by a plane
namespace detail {
// a block with corner o and edges u, v, w (a sheared box; the three must be right-handed)
inline Solid makeBlock(const V3& o, const V3& u, const V3& v, const V3& w) {
  Solid s;
  for (int m = 0; m < 8; ++m) s.verts.push_back(o + (m & 1 ? u : V3(Q(0), Q(0), Q(0))) + (m & 2 ? v : V3(Q(0), Q(0), Q(0))) + (m & 4 ? w : V3(Q(0), Q(0), Q(0))));
  addFace(s, {{0, 2, 3, 1}}); addFace(s, {{4, 5, 7, 6}});
  addFace(s, {{0, 1, 5, 4}}); addFace(s, {{2, 6, 7, 3}});
  addFace(s, {{0, 4, 6, 2}}); addFace(s, {{1, 3, 7, 5}});
  return s;
}
// A block that holds everything within `reach` of the point c (doubles, generously) on the side n.x <= d of the plane,
// with one face in the plane. Its edges: two rational directions in the plane and the normal.
// unit: the size of the margins and of the grid the block is laid on - 1 as a rule; smaller (a power of two) for a
// small solid with faces on patches (see splitByPlane), so that the block is not hundreds of times larger than it.
inline Solid halfBlock(const Plane& pl, const double c[3], double reach, double unit = 1) {
  const V3& n = pl.n; int ml = 0;
  for (int k = 1; k < 3; ++k) if (std::fabs(n[k].toDouble()) < std::fabs(n[ml].toDouble())) ml = k;
  V3 e(Q(0), Q(0), Q(0)); e[ml] = Q(1);
  V3 u = cross(n, e), v = cross(n, u);  // (u, v, n) is right-handed: (n x e) x ... - checked below
  const double nl = std::sqrt(dot(n, n).toDouble()), ul = std::sqrt(dot(u, u).toDouble()), vl = std::sqrt(dot(v, v).toDouble());
  // the foot of c on the plane, moved to a rational point of the plane near it
  double cd[3], nd[3]; for (int k = 0; k < 3; ++k) { cd[k] = c[k]; nd[k] = n[k].toDouble(); }
  const double off = (nd[0] * cd[0] + nd[1] * cd[1] + nd[2] * cd[2] - pl.d.toDouble()) / (nl * nl);
  auto grid = [unit](double x) { return Q::fromDouble(std::ldexp(std::round(std::ldexp(x / unit, 10)), -10) * unit); };  // (unit is a power of two: the product is exact)
  V3 g(grid(cd[0] - off * nd[0]), grid(cd[1] - off * nd[1]), grid(cd[2] - off * nd[2]));
  const V3 foot = g - n * ((dot(n, g) - pl.d) / dot(n, n));  // exactly on the plane
  const double R = 2 * reach + 2 * std::fabs(off) * nl + 4 * unit;
  // (the margin is a length: `unit` of space, not `unit` times the direction. u, v and n are as long as the numbers of
  // the plane's equation make them - |v| = |n| |u| - and a margin counted in them made the block of a plane written
  // with a normal of length 15 some 460 wide around a solid of the size 1: the section a speck in its face, and the
  // cut refused, "a closed curve inside a patch that is too narrow to split". With a normal of length 1 along a
  // coordinate axis nothing changes. Where the factor is far below the grid, it is rounded up to ten bits instead.)
  auto factor = [&](double x) { if (x >= unit / 16) return grid(x); int e; std::frexp(x, &e); return Q::fromDouble(std::ldexp(std::ceil(std::ldexp(x, 10 - e)), e - 10)); };
  const Q su = factor((R + unit) / ul), sv = factor((R + unit) / vl), sn = factor((R + unit) / nl);
  V3 U = u * (su * Q(2)), V = v * (sv * Q(2)), W = n * sn;
  const V3 o = foot - u * su - v * sv - W;  // the block reaches from the plane down to n.x = d - sn (n.n)
  if (dot(cross(U, V), W).sign() < 0) { return makeBlock(o + U, U * Q(-1), V, W); }
  return makeBlock(o, U, V, W);
}
// (unit, where asked for: 1, or for a solid with faces on patches that is smaller than 1 across, the power of two
// at or below an eighth of its size - the margin then, instead of 1.)
inline void reachOf(const MixedSolid& m, double c[3], double& reach, double* unit = nullptr) {
  DisplayMesh d = tessellate(m, 16);
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (size_t i = 0; i + 2 < d.pos.size(); i += 3) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], d.pos[i + k]); hi[k] = std::max(hi[k], d.pos[i + k]); }
  for (const Sphere& sp : m.sphs) for (int k = 0; k < 3; ++k) { const double r = std::sqrt(sp.r2.toDouble()), x = sp.c[k].toDouble(); lo[k] = std::min(lo[k], x - r); hi[k] = std::max(hi[k], x + r); }
  for (const Torus& t : m.tori) for (int k = 0; k < 3; ++k) { const double r = (t.R + t.r).toDouble(), x = t.c[k].toDouble(); lo[k] = std::min(lo[k], x - r); hi[k] = std::max(hi[k], x + r); }
  if (unit) *unit = 1;
  if (lo[0] > hi[0]) { for (int k = 0; k < 3; ++k) c[k] = 0; reach = 1; return; }
  reach = 0; for (int k = 0; k < 3; ++k) { c[k] = 0.5 * (lo[k] + hi[k]); reach += (hi[k] - lo[k]) * (hi[k] - lo[k]); }
  const double diag = std::sqrt(reach); double margin = 1;
  if (unit && hasPatchFaces(m) && diag < 1 && diag > 0 && std::isfinite(diag)) { int e; std::frexp(diag, &e); margin = *unit = std::ldexp(1.0, e - 4); }  // (2^(e-1) <= diag < 2^e: an eighth of it, or a little less)
  reach = 0.75 * diag + margin;  // (the coarse mesh stays inside curved faces by less than that margin)
}
}  // namespace detail

// How far the volumes of the parts of a split may be from the volume of the solid (doubles): 1e-6 of a solid of the size
// 1, and never more than 1e-5 of the solid itself - a part of a few millimetres measured in metres has a volume of
// 1e-7, and a bound that is only absolute lets any error through there (real-model corpus, 2026-12-03).
namespace detail { inline double splitBound(double v) { return std::min(1e-6 * (1 + std::fabs(v)), 1e-5 * std::fabs(v)); } }
// How far the volume of a solid may move when the solid goes once more through the Boolean with a block around it
// (doubles; sewSheets, offsetSolid, healBrep): 1e-7 (1 + v) for a volume of 1 and more, as it always was, and 2e-7 of
// the volume below that. (The bound was 1e-7 (1 + v) for every solid: with a volume far below 1e-7 - a part of a few
// millimetres in a file in metres - it let any change through, the whole solid gone included. docs/DECISIONS.md,
// 2026-12-08, the sizes.)
namespace detail { inline double sameVolumeBound(double v) { v = std::fabs(v); return v >= 1 ? 1e-7 * (1 + v) : 2e-7 * v; } }
struct SolidSplit { MixedSolid below, above; };  // below: the part with n.x <= d; above: the rest
// The two parts of a solid on either side of a plane (each may consist of several pieces: see pieces()).
// Both are exact Booleans with a block that has the plane as a face; the block is made large enough from a coarse
// display mesh of the solid, and the two volumes are checked to add up (doubles) - if not, the block was too small
// and BoolError("verify") is thrown.
// (A small solid with faces on patches - a part of a few millimetres in a file in metres: the margins of the block
// follow its size. With margins of 1 and 4 the block was hundreds of times larger than the solid, the section a speck
// in the block's face, and the way through boxes refused every such cut: "a closed curve inside a patch that is too
// narrow to split" - all 33 cuts of the solids read as whole solids and a formula, real-model corpus, 11th run.
// docs/DECISIONS.md, 2026-12-07. Solids without patches, and solids of the size 1 and more, get the block they had.)
inline SolidSplit splitByPlane(const MixedSolid& m, const Plane& pl) {
  if (isZero(pl.n)) throw BoolError("input", "a plane without a normal");
  double c[3], reach, unit; detail::reachOf(m, c, reach, &unit);
  const MixedSolid half = toMixed(detail::halfBlock(pl, c, reach, unit));
  SolidSplit r; booleanPair(m, half, Op::Intersection, Op::Difference, r.below, r.above);  // (one arrangement for both, where the generic engine makes them)
  const double v = volume(m), vs = volume(r.below) + volume(r.above);
  if (std::fabs(v - vs) > detail::splitBound(v)) throw BoolError("verify", "the two parts of a split do not add up to the solid");
  return r;
}

// The two parts of a solid inside and outside a closed tool (a cylinder, a ball, a cone, a torus, any solid): what a cut
// by a curved surface comes to when that surface closes up. `below` is the part inside the tool, `above` the rest.
inline SolidSplit splitBySolid(const MixedSolid& m, const MixedSolid& tool) {
  SolidSplit r; booleanPair(m, tool, Op::Intersection, Op::Difference, r.below, r.above);
  const double v = volume(m), vs = volume(r.below) + volume(r.above);
  if (std::fabs(v - vs) > detail::splitBound(v)) throw BoolError("verify", "the two parts of a split do not add up to the solid");
  return r;
}

// ---------------------------------------------------------------- cutting by a sheet
// A sheet: faces without a solid behind them, with the tables they refer to. Here: some faces of a solid.
inline MixedSolid sheetOfFaces(const MixedSolid& m, const std::vector<int>& faces) {
  MixedSolid s = m; s.faces.clear();
  for (int f : faces) s.faces.push_back(m.faces.at((size_t)f));
  return s;
}
// The pieces into which a sheet cuts a solid. The sheet need not go right through: where it ends inside the solid it
// leaves a slit (two faces back to back) and the solid stays in one piece. Exact (the generic engine); the volumes of
// the pieces are checked to add up to the solid (doubles).
inline std::vector<MixedSolid> splitBySheet(const MixedSolid& m, const MixedSolid& sheet) {
  const MixedSolid cut = sheetIntoSolid(m, sheet);
  std::vector<MixedSolid> ps = pieces(cut);
  double sum = 0; for (const MixedSolid& p : ps) sum += volume(p);
  const double v = volume(m);
  if (std::fabs(v - sum) > detail::splitBound(v)) throw BoolError("verify", "the pieces of a split do not add up to the solid");
  return ps;
}

// ---------------------------------------------------------------- trimming a sheet
// The area of a sheet: from its display mesh (doubles; curved faces and curved edges as facets).
inline double sheetArea(const MixedSolid& sheet, int perTurn = 96) {
  DisplayMesh d = tessellate(sheet, perTurn); double area = 0;
  for (size_t t = 0; t + 8 < d.pos.size(); t += 9) {
    const double* a = &d.pos[t]; const double u[3] = {a[3] - a[0], a[4] - a[1], a[5] - a[2]}, v[3] = {a[6] - a[0], a[7] - a[1], a[8] - a[2]};
    const double x = u[1] * v[2] - u[2] * v[1], y = u[2] * v[0] - u[0] * v[2], z = u[0] * v[1] - u[1] * v[0];
    area += 0.5 * std::sqrt(x * x + y * y + z * z);
  }
  return area;
}
// A sheet cut by a solid: the part inside and the part outside, each a sheet. Exact (the generic engine). Checked in
// doubles: the two areas add up to the sheet's (unless a part of the sheet lies in a face of the solid - that part
// belongs to neither, and the check is then only that nothing was gained).
struct SheetTrim { MixedSolid inside, outside; };
inline SheetTrim trimSheet(const MixedSolid& sheet, const MixedSolid& solid) {
  SheetTrim r{sheetTrimmedBySolid(sheet, solid, true), sheetTrimmedBySolid(sheet, solid, false)};
  const double a = sheetArea(sheet), ai = sheetArea(r.inside), ao = sheetArea(r.outside);
  if (ai + ao > a * (1 + 5e-3) + 1e-9) throw BoolError("verify", "the parts of a trimmed sheet are larger than the sheet");  // (areas of curved faces come from facets: a coarse net)
  return r;
}

// ---------------------------------------------------------------- a sheet cut by a sheet
// The parts of a sheet: its faces joined along shared edges - except along the lines where another sheet cut it
// (sheetCutBySheet), where the two sides stay apart.
inline std::vector<MixedSolid> sheetParts(const MixedSolid& m) {
  using detail::EdgeKey;
  const size_t F = m.faces.size(); std::vector<int> uf(F); for (size_t i = 0; i < F; ++i) uf[i] = (int)i;
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  std::map<EdgeKey, std::vector<std::pair<int, int>>> uses;
  for (size_t fi = 0; fi < F; ++fi) for (const auto& l : m.faces[fi].loops) for (const auto& e : l) uses[detail::edgeKey(e)].push_back({(int)fi, (int)e.wedge});
  for (auto& [k, u] : uses) for (size_t i = 0; i < u.size(); ++i) for (size_t j = i + 1; j < u.size(); ++j) if (u[i].second == 0 || u[j].second == 0 || u[i].second == u[j].second) uf[find(u[i].first)] = find(u[j].first);
  std::map<int, int> slot; std::vector<MixedSolid> out;
  for (size_t fi = 0; fi < F; ++fi) {
    const int r = find((int)fi); auto it = slot.find(r);
    if (it == slot.end()) { it = slot.emplace(r, (int)out.size()).first; MixedSolid s = m; s.faces.clear(); out.push_back(std::move(s)); }
    out[it->second].faces.push_back(m.faces[fi]);
  }
  return out;
}
// The parts into which one sheet is cut by another. Exact (the generic engine); checked in doubles: the areas of the
// parts add up to the sheet's.
inline std::vector<MixedSolid> splitSheetBySheet(const MixedSolid& sheet, const MixedSolid& cutter) {
  std::vector<MixedSolid> ps = sheetParts(sheetCutBySheet(sheet, cutter));
  double sum = 0; for (const MixedSolid& p : ps) sum += sheetArea(p);
  const double a = sheetArea(sheet);
  if (std::fabs(sum - a) > 5e-3 * a + 1e-9) throw BoolError("verify", "the parts of a sheet cut by a sheet do not add up to the sheet");
  return ps;
}

// ---------------------------------------------------------------- chamfer and fillet of a straight edge
// A first step, for the simplest edges: a straight edge between two planar faces, convex (the solid lies in the wedge
// between the faces). The edge is named by its two vertices. Both operations are exact Booleans with a tool built on
// the edge:
//   chamfer: a prism with a triangle as cross-section - the edge and the two lines at the distances a and b from it,
//            one in each face;
//   fillet:  for faces at a right angle: the square prism of side r at the edge, less the cylinder of radius r that
//            touches both faces.
// Distances are measured at a right angle to the edge. They are exact only when the directions involved have rational
// length (edges and faces along the axes, 3-4-5 slopes, ...); otherwise the operation is refused, not approximated.
// The tool ends in the planes at a right angle to the edge through its two ends: where the neighbouring faces are not
// at a right angle to the edge, a small step is left at the end (said here so that nobody is surprised).
namespace detail {
struct EdgeFrame { V3 p0, p1, e, t1, t2; bool concave = false; };  // concave: the solid fills more than half of the space around the edge (an inside corner)  // the edge from p0 to p1 (direction e), and unit vectors t1, t2 into the two faces, at a right angle to e
inline bool unitOf(const V3& v, V3& out) { Q l; if (!rationalSqrt(dot(v, v), l) || l.sign() == 0) return false; out = v * (Q(1) / l); return true; }
inline EdgeFrame straightEdge(const MixedSolid& m, int va, int vb) {
  std::vector<const MFace*> fs; std::vector<bool> fwd;
  for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const auto& h : l)
    if (h.kind == EKind::Line && ((h.from == va && h.to == vb) || (h.from == vb && h.to == va))) { fs.push_back(&f); fwd.push_back(h.from == va); }
  if (fs.size() != 2) throw BoolError("input", "the two vertices are not the ends of an edge between two faces");
  if (!fs[0]->planar || !fs[1]->planar) throw BoolError("unsupported", "chamfer and fillet: only edges between two planar faces so far");
  auto pt = [&](int v) { const MVertex& x = m.verts.at((size_t)v); if (!(x.c[0].isRational() && x.c[1].isRational() && x.c[2].isRational())) throw BoolError("unsupported", "chamfer and fillet: an end of the edge is not a rational point"); return V3(x.c[0].lo(), x.c[1].lo(), x.c[2].lo()); };
  EdgeFrame r; r.p0 = pt(va); r.p1 = pt(vb); r.e = r.p1 - r.p0;
  // into face i, at a right angle to the edge: n_i x e or its opposite - the one that points to the inside of the face.
  // A face's loop runs counter-clockwise seen against its outward normal, so the inside is to the left of the edge as
  // the face runs along it: n x (direction of travel).
  V3 t[2];
  for (int i = 0; i < 2; ++i) { const V3 dir = fwd[i] ? r.e : r.e * Q(-1); if (!unitOf(cross(fs[i]->pl.n, dir), t[i])) throw BoolError("unsupported", "chamfer and fillet: the direction into a face has no rational length"); }
  r.t1 = t[0]; r.t2 = t[1];
  // convex: each face's inward direction lies on the inner side of the other face (below its outward plane)
  const int s1 = dot(r.t1, fs[1]->pl.n).sign(), s2 = dot(r.t2, fs[0]->pl.n).sign();
  if (s1 == 0 || s2 == 0 || s1 != s2) throw BoolError("input", "chamfer and fillet: the two faces lie in one plane along this edge");
  r.concave = s1 > 0;  // each face's inward direction lies outside the other face: an inside corner
  return r;
}
// the prism over the triangle (o, o + a, o + b) along e
inline Solid wedgePrism(const V3& o, const V3& a, const V3& b, const V3& e) {
  Solid s; const V3 A = a, B = b;
  const bool right = dot(cross(A, B), e).sign() > 0;  // (o, o+a, o+b) counter-clockwise seen against e?
  const V3 x = right ? A : B, y = right ? B : A;
  for (int k = 0; k < 2; ++k) { const V3 base = k ? o + e : o; s.verts.push_back(base); s.verts.push_back(base + x); s.verts.push_back(base + y); }
  addFace(s, {{0, 2, 1}}); addFace(s, {{3, 4, 5}});
  addFace(s, {{0, 1, 4, 3}}); addFace(s, {{1, 2, 5, 4}}); addFace(s, {{2, 0, 3, 5}});
  return s;
}
}  // namespace detail

// The solid with the edge between the vertices va and vb cut off flat: by the plane through the two lines at the
// distances a (in the first face that holds the edge) and b (in the second) from the edge.
inline MixedSolid chamferEdge(const MixedSolid& m, int va, int vb, const Q& a, const Q& b) {
  if (a.sign() <= 0 || b.sign() <= 0) throw BoolError("input", "chamfer: the distances must be positive");
  const detail::EdgeFrame f = detail::straightEdge(m, va, vb);
  // The cross-section of the tool: a triangle with one side on the chamfer line (reaching beyond both faces) and the
  // opposite corner outside the solid, beyond the edge. It holds the triangle to be cut off and nothing else of the solid
  // near the edge.
  const V3 q1 = f.p0 + f.t1 * a, q2 = f.p0 + f.t2 * b, mid = (q1 + q2) * Q::half();
  const V3 q1x = q1 + (q1 - q2) * Q::half(), q2x = q2 + (q2 - q1) * Q::half(), px = f.p0 + (f.p0 - mid);
  if (f.concave) return boolean(m, toMixed(detail::wedgePrism(f.p0, q1 - f.p0, q2 - f.p0, f.e)), Op::Union);  // an inside corner: the triangle is filled in
  return boolean(m, toMixed(detail::wedgePrism(q1x, q2x - q1x, px - q1x, f.e)), Op::Difference);
}

// The solid with the edge between the vertices va and vb rounded with the radius r. The two faces must be at a right
// angle (other angles put the axis of the rounding at an irrational place in general: refused).
inline MixedSolid filletEdge(const MixedSolid& m, int va, int vb, const Q& r) {
  if (r.sign() <= 0) throw BoolError("input", "fillet: the radius must be positive");
  const detail::EdgeFrame f = detail::straightEdge(m, va, vb);
  if (dot(f.t1, f.t2).sign() != 0) throw BoolError("unsupported", "fillet: only edges between faces at a right angle so far");
  V3 eu; if (!detail::unitOf(f.e, eu)) throw BoolError("unsupported", "fillet: the edge has no rational length");
  Q len; rationalSqrt(dot(f.e, f.e), len);
  // the tool: the square prism from the axis of the rounding out beyond the edge, less the cylinder about that axis
  const V3 c = f.p0 + f.t1 * r + f.t2 * r; V3 u = f.t1 * (r * Q(-2)), v = f.t2 * (r * Q(-2));
  if (dot(cross(u, v), f.e).sign() < 0) std::swap(u, v);
  const MixedSolid corner = toMixed(detail::makeBlock(c, u, v, f.e));
  const MixedSolid round = toMixed(CylinderSolid{Cylinder{c, eu, r * r}, Q(0) - len, len * Q(2)});
  if (f.concave) {  // an inside corner: the square between the edge and the axis, less the cylinder, is filled in
    V3 a = f.t1 * r, b = f.t2 * r; if (dot(cross(a, b), f.e).sign() < 0) std::swap(a, b);
    return boolean(m, boolean(toMixed(detail::makeBlock(f.p0, a, b, f.e)), round, Op::Difference), Op::Union);
  }
  return boolean(m, boolean(corner, round, Op::Difference), Op::Difference);
}

// The solid with a circular edge rounded with the radius r: the whole circle `conic` (an index into m.conics) in which
// a planar face meets a cylindrical face at a right angle - the rim of a boss or a shaft, the mouth of a hole, the foot
// of a boss on a plate. An outside corner is cut away, an inside corner is filled in. The rounding is a piece of a torus
// that touches both faces; the tool is the ring of square section between the edge and the middle circle of the torus,
// less the torus. Where the circle is an edge only in parts (a slot through a boss), each arc is rounded up to the
// planar faces that end it. Refused: radii for which the torus would close up on its axis, axes and radii without
// rational length, arcs that end at a curved face.
inline MixedSolid filletRim(const MixedSolid& m, int conic, const Q& r) {
  if (r.sign() <= 0) throw BoolError("input", "fillet: the radius must be positive");
  if (conic < 0 || conic >= (int)m.conics.size()) throw BoolError("input", "fillet: no such circle");
  const MFace* fp = nullptr; const MFace* fc = nullptr; bool revP = false, revC = false; int uses = 0;
  struct RimArc { int a, b; };  // an arc of the circle that is an edge: counter-clockwise from vertex a to vertex b in the frame of the conic
  std::vector<RimArc> arcs;
  for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) {
    if ((e.kind != EKind::Closed && e.kind != EKind::Arc) || e.conic != conic) continue;
    ++uses;
    if (f.planar) { fp = &f; revP = e.rev; if (e.kind == EKind::Arc) arcs.push_back({e.rev ? e.to : e.from, e.rev ? e.from : e.to}); } else if (f.cyl >= 0) { fc = &f; revC = e.rev; } else throw BoolError("unsupported", "fillet: only between a planar and a cylindrical face so far");
  }
  if (uses < 2 || uses % 2 || !fp || !fc || (arcs.empty() && uses != 2) || (!arcs.empty() && (int)arcs.size() * 2 != uses)) throw BoolError("input", "fillet: the circle is not an edge between a planar and a cylindrical face");
  const Conic& k = m.conics[(size_t)conic]; const Cylinder& cy = m.cyls.at((size_t)fc->cyl);
  if (k.type != ConicType::Circle || !isZero(cross(fp->pl.n, cy.a)) || !isZero(cross(k.center - cy.c, cy.a))) throw BoolError("unsupported", "fillet: the plane must be at a right angle to the axis of the cylinder");
  V3 au; Q rho;
  if (!detail::unitOf(cy.a, au) || !rationalSqrt(cy.r2, rho)) throw BoolError("unsupported", "fillet: the axis or the radius of the cylinder has no rational length");
  // Which way the two faces leave the edge (the face is to the left of its boundary, seen from outside): the planar face
  // outwards (+1) or inwards (-1) from the circle, the cylindrical face along +axis or -axis.
  const int sN = dot(cross(k.u, k.w), au).sign(), sP = dot(fp->pl.n, au).sign(), oC = fc->outward ? 1 : -1;
  const int t1 = -sP * sN * (revP ? -1 : 1), t2 = oC * sN * (revC ? -1 : 1);
  const bool concave = t1 * oC > 0;  // the planar face leaves the edge on the outer side of the cylindrical face: an inside corner
  if ((t2 * sP > 0) != concave) throw BoolError("input", "fillet: the two faces do not make a corner along this circle");
  const Q R = rho + r * Q(t1);
  if (!(r < R)) throw BoolError("unsupported", "fillet: the radius is too large for this circle (the rounding would close up on the axis)");
  const V3 cc = k.center + au * (r * Q(t2));
  const Q ra = std::min(rho, R), rb = std::max(rho, R), ha = t2 > 0 ? Q(0) : Q(0) - r, hb = t2 > 0 ? r : Q(0);
  MixedSolid ring = toMixed(CylinderSolid{Cylinder{k.center, au, rb * rb}, ha, hb});
  ring = boolean(ring, toMixed(CylinderSolid{Cylinder{k.center, au, ra * ra}, ha - Q(1), hb + Q(1)}), Op::Difference);
  const MixedSolid tool = boolean(ring, toMixed(TorusSolid{Torus{cc, au, R, r}}), Op::Difference);
  if (arcs.empty()) return boolean(m, tool, concave ? Op::Union : Op::Difference);
  // The circle is an edge only in parts (a slot cuts the boss, a wall takes over): each arc gets the part of the tool
  // on its own side of the planes in which it ends - the planar faces that cross the circle at its two ends.
  double c0[3], reach; detail::reachOf(m, c0, reach);
  auto endPlane = [&](int v, Plane& out) {
    bool have = false;
    for (const MFace& f : m.faces) {
      bool touches = false; for (const auto& l : f.loops) for (const HalfEdge& e : l) touches = touches || (e.kind != EKind::Closed && (e.from == v || e.to == v));
      if (!touches) continue;
      if (f.planar && isZero(cross(f.pl.n, fp->pl.n)) && f.pl.d * dot(fp->pl.n, fp->pl.n) == fp->pl.d * dot(f.pl.n, fp->pl.n)) continue;  // (the planar face of the corner; a piece of it)
      if (!f.planar && f.cyl == fc->cyl) continue;
      if (!f.planar) throw BoolError("unsupported", "fillet: the circle ends where a curved face crosses it");
      if (have && !(isZero(cross(out.n, f.pl.n)) && dot(out.n, f.pl.n).sign() > 0)) throw BoolError("unsupported", "fillet: the circle ends in a point where several faces meet");
      out = f.pl; have = true;
    }
    if (!have) throw BoolError("input", "fillet: an end of the edge without a face that ends it");
  };
  double ctr[3], ud[3], wd[3]; for (int i = 0; i < 3; ++i) { ctr[i] = k.center[i].toDouble(); ud[i] = k.u[i].toDouble(); wd[i] = k.w[i].toDouble(); }
  const double sa = std::sqrt(k.alpha.toDouble()), sb = std::sqrt(k.beta.toDouble()), uu = ud[0] * ud[0] + ud[1] * ud[1] + ud[2] * ud[2], ww = wd[0] * wd[0] + wd[1] * wd[1] + wd[2] * wd[2];
  auto ang = [&](int v) { const double* x = m.verts.at((size_t)v).p; double a = 0, b = 0; for (int i = 0; i < 3; ++i) { a += (x[i] - ctr[i]) * ud[i]; b += (x[i] - ctr[i]) * wd[i]; } return std::atan2(b / sb, a / sa); };
  MixedSolid out = m;
  for (const RimArc& A : arcs) {
    double a0 = ang(A.a), a1 = ang(A.b); while (a1 <= a0 + 1e-12) a1 += 6.283185307179586;
    const double am = 0.5 * (a0 + a1); double mid[3]; for (int i = 0; i < 3; ++i) mid[i] = ctr[i] + sa * std::cos(am) * ud[i] / uu + sb * std::sin(am) * wd[i] / ww;
    Plane Ta, Tb; endPlane(A.a, Ta); endPlane(A.b, Tb);
    auto side = [&](const Plane& T) {  // the half space of T that holds the middle of the arc, as a block
      const double v = T.n[0].toDouble() * mid[0] + T.n[1].toDouble() * mid[1] + T.n[2].toDouble() * mid[2] - T.d.toDouble();
      if (std::fabs(v) < 1e-9 * (1 + std::fabs(T.d.toDouble()))) throw BoolError("unsupported", "fillet: the middle of an arc lies in the plane that ends it");
      return toMixed(detail::halfBlock(v < 0 ? T : Plane{T.n * Q(-1), Q(0) - T.d}, c0, reach + 4 * (R + r).toDouble()));
    };
    const bool onePlane = isZero(cross(Ta.n, Tb.n)) && Ta.d * dot(Tb.n, Tb.n) * dot(Ta.n, Tb.n) == Tb.d * dot(Ta.n, Ta.n) * dot(Ta.n, Tb.n) && dot(Ta.n, Tb.n).sign() != 0 && (Ta.d * dot(Tb.n, Tb.n)) == (Tb.d * dot(Ta.n, Tb.n));
    MixedSolid lim = side(Ta);
    if (!onePlane) lim = boolean(lim, side(Tb), a1 - a0 < 3.141592653589793 ? Op::Intersection : Op::Union);
    out = boolean(out, boolean(tool, lim, Op::Intersection), concave ? Op::Union : Op::Difference);
  }
  return out;
}

// The ring between an arc of the tube of a torus and its chord: the part of the solid torus on one side of the surface
// of revolution (a cone, a cylinder or a plane on the axis of the torus) through two of its circles. The circles are
// given in the half plane through the axis, from the centre of the tube: x away from the axis, y along it (lengths;
// x^2 + y^2 = r^2 for both). ccw: the arc runs from the first circle to the second counter-clockwise in (x, y) - it
// then lies to the right of the chord from the first to the second. Added to a solid whose face between the two
// circles is that cone, it rounds the face outwards; taken away, inwards. Refused: an axis without a rational length.
inline MixedSolid torusSegment(const Torus& t, const Q& x1, const Q& y1, const Q& x2, const Q& y2, bool ccw) {
  V3 au; if (!detail::unitOf(t.a, au)) throw BoolError("unsupported", "torus segment: the axis has no rational length");
  if (!(x1 * x1 + y1 * y1 == t.r * t.r) || !(x2 * x2 + y2 * y2 == t.r * t.r) || (x1 == x2 && y1 == y2)) throw BoolError("input", "torus segment: two different circles of the torus are needed");
  if (!(t.r.sign() > 0 && t.r < t.R)) throw BoolError("input", "torus segment: not a ring");
  const Q dx = x2 - x1, dy = y2 - y1, s = Q(ccw ? 1 : -1); const Q nx = s * dy, ny = Q(0) - s * dx;  // (nx, ny): from the chord towards the arc
  const MixedSolid ring = toMixed(TorusSolid{Torus{t.c, au, t.R, t.r}}); const Q two(2);
  if (dy.sign() == 0) {  // the chord is level: a slab on one side of the plane at the height y1
    const Q top = ny.sign() > 0 ? y1 + two * t.r : y1, bot = ny.sign() > 0 ? y1 : y1 - two * t.r, big = t.R + two * t.r;
    return boolean(ring, toMixed(CylinderSolid{Cylinder{t.c, au, big * big}, bot, top}), Op::Intersection);
  }
  if (dx.sign() == 0) {  // the chord is upright: inside or outside the cylinder of the radius R + x1
    const Q rc = t.R + x1;
    return boolean(ring, toMixed(CylinderSolid{Cylinder{t.c, au, rc * rc}, Q(0) - two * t.r, two * t.r}), nx.sign() > 0 ? Op::Difference : Op::Intersection);
  }
  // the cone through the two circles: its apex on the axis at the height hv, opening towards the circles
  const Q hv = y1 - (t.R + x1) * dy / dx; const int up = (y1 - hv).sign();
  const Cone cone{t.c + au * hv, au * Q(up), (dx / dy) * (dx / dy)}; const Q far = (hv.sign() < 0 ? Q(0) - hv : hv) + two * t.r;
  return boolean(ring, toMixed(ConeSolid{cone, Q(0), far}), nx.sign() > 0 ? Op::Difference : Op::Intersection);
}

// ---------------------------------------------------------------- the cut face
// A section: the faces in which a plane cuts a solid. They are faces without a solid behind them (an open sheet);
// `sheet` holds them with the tables they refer to, so that it can be shown (tessellate) and measured.
struct Section { MixedSolid sheet; double area = 0; size_t regions = 0, holes = 0; };
inline Section sectionByPlane(const MixedSolid& m, const Plane& pl) {
  SolidSplit sp = splitByPlane(m, pl);
  Section s; s.sheet = sp.below; s.sheet.faces.clear();
  const detail::PKey key = canonPlane(pl);
  for (const MFace& f : sp.below.faces) {
    if (!f.planar) continue;
    const detail::PKey k = canonPlane(f.pl);
    if (!isZero(k.n - key.n) || !(k.d == key.d) || dot(f.pl.n, pl.n).sign() <= 0) continue;  // (the cap of the lower part looks along +n)
    s.sheet.faces.push_back(f); ++s.regions; s.holes += f.loops.size() - 1;
  }
  // the area: from the display mesh of the sheet (doubles; curved edges as polylines)
  DisplayMesh d = tessellate(s.sheet, 96);
  for (size_t t = 0; t + 8 < d.pos.size(); t += 9) {
    const double* a = &d.pos[t]; const double u[3] = {a[3] - a[0], a[4] - a[1], a[5] - a[2]}, v[3] = {a[6] - a[0], a[7] - a[1], a[8] - a[2]};
    const double x = u[1] * v[2] - u[2] * v[1], y = u[2] * v[0] - u[0] * v[2], z = u[0] * v[1] - u[1] * v[0];
    s.area += 0.5 * std::sqrt(x * x + y * y + z * z);
  }
  return s;
}

// Sheets (sets of faces with exact edges) sewn into one solid: faces whose edges are the same exact curve between the
// same exact points become neighbours. Nothing is moved and nothing is matched by distance - sheets that do not meet
// exactly are not sewn (data with gaps goes through healBrep, step.hpp). The result must close up: every edge once in
// each direction, positive volume. It then goes once through the Boolean (with a block around it), which merges faces
// that the sheets had cut in two and checks the solid by independent code.
// (The result is checked for faces that cross or lie on each other - selfIntersection, generic.hpp: sheets whose faces
// pass through each other close up just as well, and the Boolean at the end does not look at two faces of one operand.
// Until 2026-12-08 the faces of two boxes that overlap came back as one solid of two shells. Where the check cannot
// decide, the sheets are refused: BoolError("sew").)
namespace detail {
// the faces of the sheets in one set of tables, vertices and curves that are exactly the same made one: nothing checked
inline MixedSolid sewnFaces(const std::vector<MixedSolid>& sheets) {
  MixedSolid m;
  auto sameV = [](const MVertex& a, const MVertex& b) { for (int k = 0; k < 3; ++k) if (std::fabs(a.p[k] - b.p[k]) > 1e-6 * (1 + std::fabs(a.p[k]))) return false; return AlgReal::cmp(a.c[0], b.c[0]) == 0 && AlgReal::cmp(a.c[1], b.c[1]) == 0 && AlgReal::cmp(a.c[2], b.c[2]) == 0; };
  auto samePl = [](const Plane& a, const Plane& b) { const detail::PKey x = canonPlane(a), y = canonPlane(b); return cmpV(x.n, y.n) == 0 && x.d == y.d; };
  for (const MixedSolid& sh : sheets) {
    std::vector<int> vm(sh.verts.size(), -1), km(sh.cyls.size()), sm(sh.sphs.size()), om(sh.cones.size()), tm(sh.tori.size()), cm(sh.conics.size(), -1), qm(sh.quartics.size(), -1), rm(sh.torics.size(), -1);
    auto V = [&](int v) { if (v < 0) return v; if (vm.at(v) >= 0) return vm[v]; for (size_t i = 0; i < m.verts.size(); ++i) if (sameV(m.verts[i], sh.verts[v])) return vm[v] = (int)i; m.verts.push_back(sh.verts[v]); return vm[v] = (int)m.verts.size() - 1; };
    for (size_t i = 0; i < sh.cyls.size(); ++i) { int f = -1; for (size_t j = 0; j < m.cyls.size() && f < 0; ++j) if (sameCylinder(m.cyls[j], sh.cyls[i])) f = (int)j; if (f < 0) { m.cyls.push_back(sh.cyls[i]); f = (int)m.cyls.size() - 1; } km[i] = f; }
    for (size_t i = 0; i < sh.sphs.size(); ++i) { int f = -1; for (size_t j = 0; j < m.sphs.size() && f < 0; ++j) if (isZero(m.sphs[j].c - sh.sphs[i].c) && m.sphs[j].r2 == sh.sphs[i].r2) f = (int)j; if (f < 0) { m.sphs.push_back(sh.sphs[i]); f = (int)m.sphs.size() - 1; } sm[i] = f; }
    for (size_t i = 0; i < sh.cones.size(); ++i) { int f = -1; for (size_t j = 0; j < m.cones.size() && f < 0; ++j) if (isZero(m.cones[j].v - sh.cones[i].v) && m.cones[j].k == sh.cones[i].k && isZero(cross(m.cones[j].a, sh.cones[i].a)) && dot(m.cones[j].a, sh.cones[i].a).sign() > 0) f = (int)j; if (f < 0) { m.cones.push_back(sh.cones[i]); f = (int)m.cones.size() - 1; } om[i] = f; }
    for (size_t i = 0; i < sh.tori.size(); ++i) { int f = -1; for (size_t j = 0; j < m.tori.size() && f < 0; ++j) if (isZero(m.tori[j].c - sh.tori[i].c) && m.tori[j].R == sh.tori[i].R && m.tori[j].r == sh.tori[i].r && isZero(cross(m.tori[j].a, sh.tori[i].a))) f = (int)j; if (f < 0) { m.tori.push_back(sh.tori[i]); f = (int)m.tori.size() - 1; } tm[i] = f; }
    for (const Plane& pl : sh.auxPlanes) m.auxPlanes.push_back(pl);
    // (surface numbers inside tables count cylinders, then spheres, then cones: kept symbolic until the end)
    struct Ref { int kind, idx; };
    auto refOf = [&](int g) { const int nc = (int)sh.cyls.size(), ns = (int)sh.sphs.size(); return g < nc ? Ref{1, km[g]} : g < nc + ns ? Ref{2, sm[g - nc]} : Ref{3, om[g - nc - ns]}; };
    auto conicOf = [&](int c) {
      if (cm.at(c) >= 0) return cm[c];
      const Ref r = refOf(sh.conicCyl.at(c));
      for (size_t i = 0; i < m.conics.size(); ++i) if (m.conicCyl[i] == r.kind * 1000000 + r.idx && samePl(m.conicPlane[i], sh.conicPlane[c])) return cm[c] = (int)i;
      m.conics.push_back(sh.conics[c]); m.conicPlane.push_back(sh.conicPlane[c]); m.conicCyl.push_back(r.kind * 1000000 + r.idx); return cm[c] = (int)m.conics.size() - 1;
    };
    auto quarticOf = [&](int q) {
      if (qm.at(q) >= 0) return qm[q];
      const Ref a = refOf(sh.quartics[q][0]), b = refOf(sh.quartics[q][1]); const std::array<int, 2> key = {a.kind * 1000000 + a.idx, b.kind * 1000000 + b.idx};
      for (size_t i = 0; i < m.quartics.size(); ++i) if (m.quartics[i] == key) return qm[q] = (int)i;
      m.quartics.push_back(key); return qm[q] = (int)m.quartics.size() - 1;
    };
    auto toricOf = [&](int t) {
      if (rm.at(t) >= 0) return rm[t];
      MixedSolid::ToricArc a = sh.torics[t]; a.tor = tm.at(a.tor); a.mid = V(a.mid);
      for (auto& r : a.through) { if (r.kind == 1) r.idx = km.at(r.idx); else if (r.kind == 2) r.idx = sm.at(r.idx); else if (r.kind == 3) r.idx = om.at(r.idx); else if (r.kind == 4) r.idx = tm.at(r.idx); }
      for (size_t i = 0; i < m.torics.size(); ++i) if (m.torics[i].tor == a.tor && m.torics[i].mid == a.mid) return rm[t] = (int)i;
      m.torics.push_back(std::move(a)); return rm[t] = (int)m.torics.size() - 1;
    };
    for (const MFace& f0 : sh.faces) {
      MFace f = f0;
      if (f.cyl >= 0) f.cyl = km.at(f.cyl); if (f.sph >= 0) f.sph = sm.at(f.sph); if (f.cone >= 0) f.cone = om.at(f.cone); if (f.tor >= 0) f.tor = tm.at(f.tor);
      for (auto& l : f.loops) for (HalfEdge& e : l) {
        e.from = V(e.from); e.to = V(e.to);
        if (e.kind == EKind::Arc || e.kind == EKind::Closed) e.conic = conicOf(e.conic);
        else if (e.kind == EKind::Quartic) { e.conic = quarticOf(e.conic); e.mid = V(e.mid); }
        else if (e.kind == EKind::Toric) e.conic = toricOf(e.conic);
      }
      m.faces.push_back(std::move(f));
    }
  }
  // the symbolic surface numbers, now that every table is complete
  { const int nc = (int)m.cyls.size(), ns = (int)m.sphs.size();
    auto num = [&](int s) { const int kind = s / 1000000, idx = s % 1000000; return kind == 1 ? idx : kind == 2 ? nc + idx : nc + ns + idx; };
    for (int& c : m.conicCyl) c = num(c);
    for (auto& q : m.quartics) { q[0] = num(q[0]); q[1] = num(q[1]); } }
  return m;
}
}  // namespace detail
inline MixedSolid sewSheets(const std::vector<MixedSolid>& sheets) {
  const MixedSolid m = detail::sewnFaces(sheets);
  if (m.faces.empty()) throw BoolError("input", "sewSheets: no faces");
  const MTopo t = analyze(m);
  if (!t.closed) throw BoolError("sew", "the sheets do not close up to a solid: an edge of one sheet has no partner that runs the other way (a gap, a missing face, or sheets that face opposite ways)");
  if (!t.manifold) throw BoolError("sew", "more than two faces meet along an edge");
  const double v = volume(m);
  if (!(v > 0)) throw BoolError("sew", "the sewn faces are inside out (their normals point into the solid)");
  { const SelfCheck sc = selfIntersection(m);
    if (sc.verdict == SelfCheck::Crossing || sc.verdict == SelfCheck::Overlap) throw BoolError("sew", "the sewn faces cross each other: " + sc.what);
    if (sc.verdict != SelfCheck::Clean) throw BoolError("sew", "the sewn faces could not be checked for crossing each other (" + sc.what + ")"); }
  double c[3], reach; detail::reachOf(m, c, reach); auto grid = [](double x) { return Q::fromDouble(std::floor(x * 64 + 0.5) / 64 + 1.0 / 128); };
  const MixedSolid r = boolean(m, toMixed(makeBox(grid(c[0] - reach), grid(c[1] - reach), grid(c[2] - reach), grid(c[0] + reach), grid(c[1] + reach), grid(c[2] + reach))), Op::Intersection);
  if (std::fabs(volume(r) - v) > detail::sameVolumeBound(v)) throw BoolError("verify", "the sewn solid changes when it goes through the Boolean");
  return r;
}

// The solid grown by d with rounded edges and corners (every point within the distance d of a solid with planar
// faces): the solid, a slab of thickness d on every face, a cylinder of radius d about every edge and a ball of radius
// d about every vertex, all united. Exact when every face normal has rational length (faces along the axes, 3-4-5
// slopes); refused otherwise. Slow: one Boolean for every face, edge and vertex, among surfaces that touch.
// (The result is a union of solids, made by the Boolean alone: its faces cannot cross each other. Where the solid is
// exactly 2 d thick, cylinders of opposite edges touch along a line and balls of neighbouring corners in a point,
// inside the result; every union after the slabs goes to the generic engine with all that was united before, and the
// arrangements grow: a box of 2 x 1 x 1 by 1/2 takes 1,060 seconds - 4 x 3 x 2 takes 16 - and gives the right volume.
// docs/DECISIONS.md, 2026-12-08, the faces that cross.)
inline MixedSolid roundedOffset(const Solid& s, const Q& d) {
  if (d.sign() <= 0) throw BoolError("input", "roundedOffset: the distance must be positive");
  MixedSolid r = toMixed(s); std::map<std::pair<int, int>, int> edges;
  for (const Face& f : s.faces) {
    V3 nu; if (!detail::unitOf(f.pl.n, nu)) throw BoolError("unsupported", "roundedOffset: the normal of a face has no rational length");
    const V3 up = nu * d; Solid slab; std::map<int, int> at;
    auto vtx = [&](int v) { auto it = at.find(v); if (it != at.end()) return it->second; slab.verts.push_back(s.verts[v]); slab.verts.push_back(s.verts[v] + up); return at[v] = (int)slab.verts.size() - 2; };
    std::vector<std::vector<int>> bottom, top;
    for (const auto& l : f.loops) { std::vector<int> b, t; for (int v : l.v) { b.push_back(vtx(v)); t.push_back(vtx(v) + 1); } std::reverse(b.begin(), b.end()); bottom.push_back(b); top.push_back(t); }
    addFace(slab, bottom); addFace(slab, top);
    for (const auto& l : f.loops) for (size_t i = 0; i < l.v.size(); ++i) { const int a = vtx(l.v[i]), b = vtx(l.v[(i + 1) % l.v.size()]); addFace(slab, {{a, b, b + 1, a + 1}}); edges[{std::min(l.v[i], l.v[(i + 1) % l.v.size()]), std::max(l.v[i], l.v[(i + 1) % l.v.size()])}] = 1; }
    r = boolean(r, toMixed(slab), Op::Union);
  }
  for (const auto& [e, one] : edges) r = boolean(r, toMixed(CylinderSolid{Cylinder{s.verts[e.first], s.verts[e.second] - s.verts[e.first], d * d}, Q(0), Q(1)}), Op::Union);
  std::set<int> used; for (const auto& [e, one] : edges) { used.insert(e.first); used.insert(e.second); }
  for (int v : used) r = boolean(r, toMixed(BallSolid{Sphere{s.verts[v], d * d}}), Op::Union);
  return r;
}

}  // namespace geonel::exact
