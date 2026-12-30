// prism_boolean.hpp - Booleans of a prism with free-form walls and solids with planar faces (boxes, the block of a cut,
// solids that are not convex), cylinders along the prism's axis (holes, bosses) or other prisms along the same axis,
// any number of them one after the other, without the way through boxes
// (docs/DECISIONS.md, 2026-12-06 "柱の演算" and "柱の演算の続き", 2026-12-07 "段のある柱の演算", "柱 × 軸に平行な円柱"
// and "柱どうしの演算").
//
// A prism (step_trimmed.hpp prismSolidOfBrep; any solid of that form): two parallel flat caps, each one face with
// holes, and walls that are pieces of rational Bezier curves pushed straight from the one cap to the other. In the
// chart (x, y, t) - x, y in the bottom plane, t from 0 (bottom) to 1 (top) - it is R x [0, 1], R the region inside the
// outline. A plane of another solid is either along the walls - a line in the chart's plane - or a graph t = h(x, y),
// h affine. So everything is decided in the plane of the outline:
// (A prism with steps - steppedPrismOfBrep: flat caps on three or more parallel planes, the levels, every wall from one
// level to another - is the same in one arrangement: between two neighbouring levels, a slab, it is R_s x [t_s, t_s+1],
// R_s the region inside the walls that stand in that slab. The levels are graphs. The base curves of all the walls are
// the pieces of the arrangement - a curve under walls of several slabs once, with the wall it carries in each slab -,
// and every cell knows for every slab whether it is inside R_s: from the outside, crossing a piece changes the slabs
// that have a wall on it. A gap of a column is inside the prism if its cell is inside the region of the slab the gap
// lies in. Where walls of several steps meet in a corner, the pieces round it are ordered by their directions there,
// rational numbers. Before anything else it is proved - exactly, by subdivision - that pieces which share no slab lie
// apart, seen along the walls, but for a common end; if that cannot be proved the prism is refused: the crossing of
// two curved pieces would be a point with two algebraic numbers.)
//   * the lines: the planes along the walls, and for every two graphs (the caps t = 0, t = 1 among them) the line
//     where they are equally high; with the pieces of the outline they cut the plane into cells;
//   * in a cell the graphs have one order, so the column over it is cut into gaps, and each gap is inside or outside
//     the prism, inside or outside each of the other solids - and so inside or outside the result, by the formula;
//     (inside a convex solid: below or above its graphs, on the right side of its lines. Inside a solid that is not
//     convex: an odd number of its faces above. Which cells lie under a face: its edges, seen in the chart's plane,
//     are parts of lines of the arrangement; going from cell to cell across one of them changes that face.)
//   * the boundary of the result: the floor of a gap (a cell on a graph) where the gaps below and above differ, the
//     wall over an edge of the arrangement (a piece of the outline, or a plane along the walls) where the gaps on its
//     two sides differ. Tiles on one surface that meet along an edge where nothing else ends are one face.
// A cylinder along the walls (its axis parallel to the prism's) is a circle in the chart's plane - an ellipse in the
// chart's own coordinates, a1a1 (x - cx)^2 + a2a2 (y - cy)^2 = r2 - and its two caps are graphs. The circle is a
// carrier like a line (positive inside, the inside on its left): it cuts the pieces of the outline (the roots of a
// polynomial of twice the piece's degree), the lines (a point of a rational line whose place along the line is a root
// of a quadratic) and other circles (the same, on the line through the two crossings). Its points round the circle are
// ordered by the place of their angle among rational rays from the centre, refined until they are apart. The wall of
// the result over an edge on a circle is a face on the cylinder; a whole circle on a graph is one edge without a
// vertex. Every circle is crossed by a line (one of no meaning is added if there is none), so that every cell has one
// boundary. The solid itself is checked like the others: inside the prism + outside = its volume by the formula.
// Another prism whose walls are along the same direction (with steps or without) is read in the chart of the first:
// its levels are graphs t = constant (a level of the first prism's height is the same graph: caps of the two that are
// flush are one surface), its walls are more pieces of the arrangement, and its slabs are counted like the first
// prism's - a cell knows for every slab of every prism whether it is inside. Before the arrangement the pieces of the
// two are made one set (unify): a piece is split where a corner of the other prism lies on it (the parameter there is
// rational: the curve's own inversion formula), and two pieces that are the same curve between the same ends (the same
// control points, forwards or backwards, up to a factor) become one piece that carries the walls of both - a wall the
// two share. Where two pieces cross: the one (the guest, of the lower degree) has an equation F(x, y, w) = 0 with
// rational coefficients (a line, or the determinant of the Bezout matrix of its d + 1 control points), and the
// crossings are the roots s of g = F(host(s)) in (0, 1), simple roots or the position is refused. The place on the
// guest is u = N / (N + D), N and D two polynomials in s from the same matrix (the inversion formula): on the guest
// iff N and D have one sign at the root, and the order of several crossings along the guest is the order of rational
// enclosures of u, refined until they are apart. Which way the host crosses is the sign of the cross product of the
// two tangents, a polynomial in s after u is put in - enclosed by intervals. So a crossing of two free-form walls is
// still one algebraic number, the host's parameter; nothing is asked of two.
// Exact: every decision is the sign of a polynomial with rational coefficients at one root of another (a crossing of a
// piece of the outline with a line: isolated by Descartes' rule on exact Bernstein coefficients, a simple root or the
// position is refused), or the order of two such points along a line or a piece - by rational enclosures refined
// until they are apart; what does not come apart (two crossings in one point, a plane touching a wall) is refused.
// No tolerance decides anything. The coordinates of the result are doubles (its vertices are marked `boxed`, as on the
// way through boxes): the result is for analyze(), volume(), tessellate(), writeStep().
// A second Boolean: the result keeps what it is made of (MixedSolid::prismForm - the prism, the other solids, the
// formula). A Boolean of such a result with another solid with planar faces, with the prism, or with another result
// from the same prism joins the formulas and solves the whole anew from the exact prism and the exact solids, in one
// arrangement. Nothing is asked of the doubles of the first result.
// Refused (BoolError "unsupported"): a plane that touches a wall (anywhere along the whole plane, also in a level other
// than the one the solid reaches), a plane that touches a wall in a corner of the outline, walls of two steps that
// leave a corner in one direction, two planes through one corner, a wall in a plane of another solid, two planes that
// cross a wall in one point, an edge of another solid in a plane along the walls of the prism, a result that touches
// itself along an edge, the outlines of two steps that cross, touch or run along each other, seen along the walls.
// Of a cylinder: one that touches a wall, a plane along the walls or another cylinder; one through a corner of the
// outline; one in which a wall lies (the same circle); three carriers (lines, circles) through one point.
// Of another prism: walls of the two that touch (a double root), that run along each other without being the same
// piece between the same ends after the splitting (the same curve written in two ways, an overlap of two curved
// pieces that ends inside both), a wall through the end of a wall of the other where no corner of its own is, a
// corner in a double point of the other's curve, pieces of a degree above 5 that come near another wall, a straight
// wall written as a curve of a higher degree near another wall, a plane or a circle through a crossing of two walls.
// Not taken (false): a prism along another direction, a solid with curved faces other than a cylinder along the
// prism's axis.
#pragma once
#include "mixed.hpp"
#include "nurbs.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <set>
#include <vector>

namespace geonel::exact {
namespace prismbool_detail {

using Poly = std::vector<Q>;  // Bernstein coefficients over [0, 1]
inline Q halfQ() { return Q(BigInt(1), BigInt(2)); }
[[noreturn]] inline void refuse(const std::string& why) { throw BoolError("unsupported", "prism: " + why); }
[[noreturn]] inline void broken(const std::string& why) { throw BoolError("internal", "prism: " + why); }

// de Casteljau: the same polynomial over [0, c] and over [c, 1]
inline void splitB(const Poly& b, const Q& c, Poly& L, Poly& R) {
  const size_t n = b.size(); Poly w = b; L.assign(n, Q()); R.assign(n, Q()); const Q d = Q(1) - c;
  for (size_t lvl = 0; lvl < n; ++lvl) { L[lvl] = w[0]; R[n - 1 - lvl] = w[n - 1 - lvl]; for (size_t i = 0; i + 1 < n - lvl; ++i) w[i] = w[i] * d + w[i + 1] * c; }
}
inline Q evalB(const Poly& b, const Q& c) { Poly w = b; const Q d = Q(1) - c; for (size_t m = w.size(); m > 1; --m) for (size_t i = 0; i + 1 < m; ++i) w[i] = w[i] * d + w[i + 1] * c; return w[0]; }
inline Poly restrictB(const Poly& b, const Q& lo, const Q& hi) {  // over [lo, hi], 0 <= lo < hi <= 1
  Poly L, R; splitB(b, hi, L, R); if (lo.sign() == 0) return L;
  Poly L2, R2; splitB(L, lo / hi, L2, R2); return R2;
}
inline double evalD(const std::vector<double>& b, double s) { double w[16]; const size_t n = b.size(); for (size_t i = 0; i < n; ++i) w[i] = b[i]; for (size_t m = n; m > 1; --m) for (size_t i = 0; i + 1 < m; ++i) w[i] = w[i] * (1 - s) + w[i + 1] * s; return w[0]; }

// A root of a polynomial in [lo, hi] - the only one there; lo == hi: exactly there. rise: the sign just after it
// (the root is simple: the sign just before is the other one).
struct Root { Q lo, hi; int rise = 0; };
// All roots of b (over [lo, hi], not identically zero) in the closed interval, in order. A root at an end is recorded
// where recL / recR say so. A root that is not simple, or roots too close to tell apart: refused.
inline void isolate(Poly b, const Q& lo, const Q& hi, bool recL, bool recR, int depth, std::vector<Root>& out) {
  bool rootR = false; int riseR = 0;
  if (b[0].sign() == 0) {
    const size_t n = b.size() - 1; if (n == 0) broken("a polynomial that is zero");
    Poly c(n); for (size_t k = 1; k <= n; ++k) c[k - 1] = b[k] * Q((long long)n) / Q((long long)k);
    if (c[0].sign() == 0) refuse("a plane touches a wall of the prism");
    if (recL) out.push_back(Root{lo, lo, c[0].sign()});
    b = c;
  }
  if (b.back().sign() == 0) {
    const size_t n = b.size() - 1; if (n == 0) broken("a polynomial that is zero");
    Poly c(n); for (size_t k = 0; k < n; ++k) c[k] = b[k] * Q((long long)n) / Q((long long)(n - k));
    if (c[n - 1].sign() == 0) refuse("a plane touches a wall of the prism");
    rootR = true; riseR = -c[n - 1].sign(); b = c;
  }
  int V = 0, last = 0; for (const Q& x : b) { const int s = x.sign(); if (!s) continue; if (last && s != last) ++V; last = s; }
  if (V == 1) out.push_back(Root{lo, hi, b.back().sign()});
  else if (V > 1) {
    if (depth > 64) refuse("a plane touches a wall of the prism, or crosses it twice too close to tell apart");
    Poly L, R; splitB(b, halfQ(), L, R); const Q mid = (lo + hi) * halfQ();
    isolate(L, lo, mid, false, true, depth + 1, out); isolate(R, mid, hi, false, false, depth + 1, out);
  }
  if (rootR && recR) out.push_back(Root{hi, hi, riseR});
}
inline void refine(const Poly& g, Root& r) {
  if (r.lo == r.hi) return;
  const Q mid = (r.lo + r.hi) * halfQ(); const int s = evalB(g, mid).sign();
  if (s == 0) r.lo = r.hi = mid; else if (s == r.rise) r.hi = mid; else r.lo = mid;
}

// ---- the prism, read from the solid (exact)
// A piece: one curve of the outlines, in the chart. The same curve under several walls (a wall that goes on through
// more than one step: the reader cuts it at every level) is one piece; slabWall says which wall stands on it between
// level s and level s + 1.
struct Piece {
  Poly X, Y, W; std::vector<double> dX, dY, dW;                     // the base curve in the chart
  std::vector<int> slabWall;                                        // per slab: the wall (the patch) on this piece there, or -1
  int comp = -1, v0 = -1, v1 = -1;                                  // the corners at its start and its end
  std::vector<int> cuts, edges;                                     // its crossings in order; its edges of the arrangement
  std::vector<signed char> start;                                   // per line: the sign just after its start
  std::vector<std::pair<int, int>> endRise;                         // lines through its end: the sign just after it, were the piece to go on
  unsigned owners = 1;                                              // whose wall it is: bit 0 the prism, bit q another prism of the formula (Engine::bodies)
  Poly ZX, ZY, ZW, TX, TY;                                          // (for the crossings with walls of another prism: the curve without denominators; its direction X'W - XW', Y'W - YW')
};
// A wall: one patch. It stands on its piece from level a to level b. flipT: the patch's t = 0 is its upper side;
// rev: the piece runs against the patch's s; left: the solid is on the left of the piece there.
// src, patch: the solid (Engine::bodies) and its patch; ta, tb: the heights of its two ends in the chart; sA, sB: the
// patch's s at the start and at the end of its piece (a piece that was cut at a corner of another prism carries a part).
struct Wall { int piece = -1, a = 0, b = 0; bool flipT = false, rev = false, outward = true, left = true; int src = 0, patch = -1; double ta = 0, tb = 1, sA = 0, sB = 1; };
struct Prism {
  V3 O, a1, a2, E; Q a1a1, a2a2; double dO[3], d1[3], d2[3], dE[3];
  std::vector<Q> lev; std::vector<double> dlev; std::vector<Plane> levPl;  // the levels of the caps in the chart (the lowest 0, the highest 1), and a cap's plane at each
  std::vector<Piece> pieces; std::vector<Wall> walls; std::vector<std::pair<Q, Q>> corners; int comps = 0;
  void point(double x, double y, double t, double* out) const { for (int k = 0; k < 3; ++k) out[k] = dO[k] + x * d1[k] + y * d2[k] + t * dE[k]; }
};
struct PLessQ { bool operator()(const std::pair<Q, Q>& x, const std::pair<Q, Q>& y) const { const int c = cmp(x.first, y.first); return c < 0 || (c == 0 && cmp(x.second, y.second) < 0); } };
// The prism of a solid: flat caps across one direction, on two or more levels; every other face the whole of a patch of
// two rows, the one row in the plane of a level, the other the same row in the plane of another. false: no such solid.
// frame: the prism is read in the chart of another one (its O, a1, a2, E; the levels are then heights in that chart, of
// any value) - false if its caps are not across that prism's walls.
inline bool readPrism(const MixedSolid& m, Prism& P, const Prism* frame = nullptr) {
  if (hasBoxedVertices(m) || !m.cyls.empty() || !m.sphs.empty() || !m.cones.empty() || !m.tori.empty() || m.patches.empty() || m.patches.size() > 4096) return false;
  std::vector<const MFace*> caps; std::vector<int> faceOf(m.patches.size(), -1);
  for (size_t fi = 0; fi < m.faces.size(); ++fi) { const MFace& f = m.faces[fi];
    if (f.patch >= 0) { if (f.patch >= (int)m.patches.size() || faceOf[(size_t)f.patch] >= 0 || f.loops.size() != 1 || f.loops[0].size() != 4) return false; faceOf[(size_t)f.patch] = (int)fi; }
    else if (f.planar && f.cyl < 0 && f.sph < 0 && f.cone < 0 && f.tor < 0) caps.push_back(&f); else return false; }
  if (caps.size() < 2) return false;
  for (int fo : faceOf) if (fo < 0) return false;
  // the levels: the planes u.x = l of the caps, u the normal of the first cap. That cap's level is the bottom if no
  // cap lies beyond it on its outer side (so it is with two caps), else the level at the other end is.
  const V3 u = frame ? frame->E : caps[0]->pl.n; const Q nn = dot(u, u); if (nn.sign() == 0) return false;
  int kk = 0; for (int k = 1; k < 3; ++k) if (std::fabs(u[k].toDouble()) > std::fabs(u[kk].toDouble())) kk = k;
  std::vector<Q> ls; std::vector<const MFace*> rep; std::vector<Q> capL;
  for (const MFace* c : caps) {
    if (!isZero(cross(u, c->pl.n)) || c->pl.n[kk].sign() == 0) return false;
    const Q lam = c->pl.n[kk] / u[kk], l = c->pl.d / lam; capL.push_back(l);
    bool have = false; for (const Q& x : ls) if (x == l) have = true;
    if (!have) { ls.push_back(l); rep.push_back(c); }
  }
  if (ls.size() < 2 || ls.size() > 64) return false;
  bool first = true; for (const Q& x : ls) if (x > ls[0]) first = false;  // (the first cap is the furthest along its own normal)
  if (frame) first = false;
  { std::vector<size_t> idx(ls.size()); for (size_t i = 0; i < idx.size(); ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](size_t x, size_t y) { return first ? ls[x] > ls[y] : ls[x] < ls[y]; });
    std::vector<Q> l2; std::vector<const MFace*> r2; for (size_t i : idx) { l2.push_back(ls[i]); r2.push_back(rep[i]); } ls = l2; rep = r2; }
  const size_t NL = ls.size(); const Q span = ls[NL - 1] - ls[0];
  P.E = frame ? frame->E : u * (span / nn);
  const Q base = frame ? dot(frame->E, frame->O) : Q(0);
  for (size_t i = 0; i < NL; ++i) { P.lev.push_back(frame ? (ls[i] - base) / nn : (ls[i] - ls[0]) / span); P.dlev.push_back(P.lev.back().toDouble()); P.levPl.push_back(rep[i]->pl); }
  // (the lowest caps look down, the highest up)
  for (size_t ci = 0; ci < caps.size(); ++ci) { const int s = dot(caps[ci]->pl.n, P.E).sign(); if (capL[ci] == ls[0] && s >= 0) return false; if (capL[ci] == ls[NL - 1] && s <= 0) return false; }
  const Plane a = P.levPl[0];
  auto levelOfRow = [&](const BezierPatch& bp, int row) { for (size_t i = 0; i < NL; ++i) { bool on = true; for (int j = 0; j <= bp.du && on; ++j) { const H4& h = bp.at(j, row); if (u[0] * h[0] + u[1] * h[1] + u[2] * h[2] != ls[i] * h[3]) on = false; } if (on) return (int)i; } return -1; };
  // the chart: a1, a2 in the bottom plane, at right angles, (a1, a2, E) right-handed; lengths near 1
  bool haveO = false;
  if (frame) { P.a1 = frame->a1; P.a2 = frame->a2; P.a1a1 = frame->a1a1; P.a2a2 = frame->a2a2; P.O = frame->O; haveO = true; }
  else
  { int ml = 0; for (int k = 1; k < 3; ++k) if (std::fabs(a.n[k].toDouble()) < std::fabs(a.n[ml].toDouble())) ml = k;
    V3 e(Q(0), Q(0), Q(0)); e[ml] = Q(1);
    auto unitish = [](const V3& v) { const double l = std::sqrt(dot(v, v).toDouble()); int ex; std::frexp(l, &ex); return v * Q::fromDouble(std::ldexp(1.0, -ex)); };
    P.a1 = unitish(cross(a.n, e)); P.a2 = unitish(cross(P.E, P.a1)); P.a1a1 = dot(P.a1, P.a1); P.a2a2 = dot(P.a2, P.a2);
    if (P.a1a1.sign() == 0 || P.a2a2.sign() == 0) return false; }
  P.walls.resize(m.patches.size());
  for (size_t pi = 0; pi < m.patches.size(); ++pi) {
    const BezierPatch& bp = m.patches[pi]; if (bp.dv != 1 || bp.du < 1 || bp.du > 12 || bp.h.size() != 2 * (size_t)(bp.du + 1)) return false;
    Wall& wl = P.walls[pi]; wl.outward = m.faces[(size_t)faceOf[pi]].outward;
    {  // the face is the whole patch: its four vertices are the four corners of the patch, exactly
      const V3 cs[4] = {fromH(bp.at(0, 0)), fromH(bp.at(bp.du, 0)), fromH(bp.at(0, 1)), fromH(bp.at(bp.du, 1))}; bool got[4] = {false, false, false, false};
      for (const HalfEdge& h : m.faces[(size_t)faceOf[pi]].loops[0]) {
        if (h.from < 0 || h.from >= (int)m.verts.size()) return false;
        const MVertex& v = m.verts[(size_t)h.from]; if (!v.c[0].isRational() || !v.c[1].isRational() || !v.c[2].isRational()) return false;
        bool any = false;
        for (int k = 0; k < 4; ++k) if (!got[k] && v.c[0].lo() == cs[k][0] && v.c[1].lo() == cs[k][1] && v.c[2].lo() == cs[k][2]) { got[k] = true; any = true; break; }
        if (!any) return false;
      }
    }
    const int l0 = levelOfRow(bp, 0), l1 = levelOfRow(bp, 1); if (l0 < 0 || l1 < 0 || l0 == l1) return false;
    wl.flipT = l0 > l1; wl.a = std::min(l0, l1); wl.b = std::max(l0, l1);
    const Q rise = P.lev[(size_t)wl.b] - P.lev[(size_t)wl.a];
    Piece pc;
    for (int i = 0; i <= bp.du; ++i) {
      const H4& lo = bp.at(i, wl.flipT ? 1 : 0); const H4& hi = bp.at(i, wl.flipT ? 0 : 1);
      if (lo[3].sign() <= 0 || lo[3] != hi[3]) return false;
      for (int k = 0; k < 3; ++k) if (hi[k] != lo[k] + P.E[k] * rise * lo[3]) return false;
      if (!haveO) { P.O = fromH(lo) - P.E * P.lev[(size_t)wl.a]; haveO = true; }
      const V3 r(lo[0] - P.O[0] * lo[3], lo[1] - P.O[1] * lo[3], lo[2] - P.O[2] * lo[3]);
      pc.X.push_back(dot(r, P.a1) / P.a1a1); pc.Y.push_back(dot(r, P.a2) / P.a2a2); pc.W.push_back(lo[3]);
    }
    // (the outward normal of the wall is +-(X_s x X_t); X_s x E points to the right of the curve in the chart: the
    // piece is turned so that the solid is on its left)
    if (wl.outward == wl.flipT) { std::reverse(pc.X.begin(), pc.X.end()); std::reverse(pc.Y.begin(), pc.Y.end()); std::reverse(pc.W.begin(), pc.W.end()); wl.rev = true; }
    // the same curve under another wall: one piece
    int found = -1; bool back = false;
    for (size_t q = 0; q < P.pieces.size() && found < 0; ++q) {
      const Piece& o = P.pieces[q]; const size_t n = o.X.size(); if (n != pc.X.size()) continue;
      bool fwd = true, rv = true;
      for (size_t i = 0; i < n && (fwd || rv); ++i) { if (fwd && (o.X[i] != pc.X[i] || o.Y[i] != pc.Y[i] || o.W[i] != pc.W[i])) fwd = false; if (rv && (o.X[i] != pc.X[n - 1 - i] || o.Y[i] != pc.Y[n - 1 - i] || o.W[i] != pc.W[n - 1 - i])) rv = false; }
      if (fwd || rv) { found = (int)q; back = !fwd; }
    }
    if (found < 0) { pc.slabWall.assign(NL - 1, -1); for (size_t i = 0; i < pc.X.size(); ++i) { pc.dX.push_back(pc.X[i].toDouble()); pc.dY.push_back(pc.Y[i].toDouble()); pc.dW.push_back(pc.W[i].toDouble()); } found = (int)P.pieces.size(); P.pieces.push_back(std::move(pc)); }
    else if (back) { wl.rev = !wl.rev; wl.left = false; }
    wl.piece = found;
    for (int s2 = wl.a; s2 < wl.b; ++s2) { int& w = P.pieces[(size_t)found].slabWall[(size_t)s2]; if (w >= 0) return false; w = (int)pi; }
  }
  // the corners (the starts first: with one step every corner is the start of one piece, in the pieces' order)
  std::map<std::pair<Q, Q>, int, PLessQ> at;
  auto corner = [&](const Q& x, const Q& y) { auto it = at.find({x, y}); if (it == at.end()) { it = at.emplace(std::make_pair(x, y), (int)P.corners.size()).first; P.corners.push_back({x, y}); } return it->second; };
  for (Piece& pc : P.pieces) pc.v0 = corner(pc.X[0] / pc.W[0], pc.Y[0] / pc.W[0]);
  for (Piece& pc : P.pieces) pc.v1 = corner(pc.X.back() / pc.W.back(), pc.Y.back() / pc.W.back());
  // between two levels the walls chain into closed loops with the solid on one side: at every corner one piece ends and one starts
  for (size_t s2 = 0; s2 + 1 < NL; ++s2) {
    std::vector<int> bal(P.corners.size(), 0), deg(P.corners.size(), 0); bool any = false;
    for (const Piece& pc : P.pieces) { const int w = pc.slabWall[s2]; if (w < 0) continue; any = true; const bool l = P.walls[(size_t)w].left; ++bal[(size_t)(l ? pc.v0 : pc.v1)]; --bal[(size_t)(l ? pc.v1 : pc.v0)]; ++deg[(size_t)pc.v0]; ++deg[(size_t)pc.v1]; }
    if (!any) return false;
    for (size_t c = 0; c < bal.size(); ++c) if (bal[c] != 0 || (deg[c] != 0 && deg[c] != 2)) return false;
  }
  // the pieces that hang together through corners
  { std::vector<int> uf(P.corners.size()); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
    std::function<int(int)> find = [&](int x) { while (uf[(size_t)x] != x) x = uf[(size_t)x] = uf[(size_t)uf[(size_t)x]]; return x; };
    for (const Piece& pc : P.pieces) uf[(size_t)find(pc.v0)] = find(pc.v1);
    std::map<int, int> id; for (Piece& pc : P.pieces) { const int r = find(pc.v0); auto it = id.find(r); if (it == id.end()) it = id.emplace(r, P.comps++).first; pc.comp = it->second; } }
  for (int k = 0; k < 3; ++k) { P.dO[k] = P.O[k].toDouble(); P.d1[k] = P.a1[k].toDouble(); P.d2[k] = P.a2[k].toDouble(); P.dE[k] = P.E[k].toDouble(); }
  for (size_t pi = 0; pi < P.walls.size(); ++pi) { Wall& wl = P.walls[pi]; wl.patch = (int)pi; wl.ta = P.dlev[(size_t)wl.a]; wl.tb = P.dlev[(size_t)wl.b]; wl.sA = wl.rev ? 1 : 0; wl.sB = wl.rev ? 0 : 1; }
  return true;
}

// Two pieces that are not walls of one step (pieces of one step do not meet but in their corners: they are faces of
// one solid) must be shown to lie apart in the chart, but for a common end where they leave in different directions:
// their crossing would be a point of two curves, which this way does not compute. Exact: the control points of the
// parts (de Casteljau, rational) lie in boxes that are apart, or on the two sides of a line through the common end.
// false: not shown (they cross, touch, run along each other - or lie too close to tell).
struct Part { Poly X, Y, W; };
inline void partBox(const Part& p, Q lo[2], Q hi[2]) {
  for (size_t i = 0; i < p.X.size(); ++i) { const Q x = p.X[i] / p.W[i], y = p.Y[i] / p.W[i]; if (i == 0) { lo[0] = hi[0] = x; lo[1] = hi[1] = y; continue; } if (x < lo[0]) lo[0] = x; if (x > hi[0]) hi[0] = x; if (y < lo[1]) lo[1] = y; if (y > hi[1]) hi[1] = y; }
}
inline bool partsApart(const Part& A, const Part& B, int depth, int& budget) {
  Q al[2], ah[2], bl[2], bh[2]; partBox(A, al, ah); partBox(B, bl, bh);
  if (ah[0] < bl[0] || bh[0] < al[0] || ah[1] < bl[1] || bh[1] < al[1]) return true;
  // a common end: a line through it with the rest of the one part on its one side, the rest of the other on the other
  for (int ea = 0; ea < 2; ++ea) for (int eb = 0; eb < 2; ++eb) {
    const size_t ia = ea ? A.X.size() - 1 : 0, ib = eb ? B.X.size() - 1 : 0;
    const Q px = A.X[ia] / A.W[ia], py = A.Y[ia] / A.W[ia]; if (px != B.X[ib] / B.W[ib] || py != B.Y[ib] / B.W[ib]) continue;
    auto far = [&](const Part& p, size_t i0, double& x, double& y) { x = y = 0; for (size_t i = 0; i < p.X.size(); ++i) if (i != i0) { x += (p.X[i] / p.W[i] - px).toDouble(); y += (p.Y[i] / p.W[i] - py).toDouble(); } const double l = std::hypot(x, y); if (l > 0) { x /= l; y /= l; } };
    double ax, ay, bx, by; far(A, ia, ax, ay); far(B, ib, bx, by);
    const double cand[3][2] = {{ax - bx, ay - by}, {-ay - by, ax + bx}, {ay + by, -ax - bx}};  // (normals: across the two, and across their bisector)
    for (const auto& c : cand) {
      if (!(std::hypot(c[0], c[1]) > 1e-6)) continue;
      const Q nx = Q::fromDouble(c[0]), ny = Q::fromDouble(c[1]); bool ok = true;
      for (size_t i = 0; i < A.X.size() && ok; ++i) if (i != ia && (nx * (A.X[i] - px * A.W[i]) + ny * (A.Y[i] - py * A.W[i])).sign() <= 0) ok = false;
      for (size_t i = 0; i < B.X.size() && ok; ++i) if (i != ib && (nx * (B.X[i] - px * B.W[i]) + ny * (B.Y[i] - py * B.W[i])).sign() >= 0) ok = false;
      if (ok) return true;
    }
  }
  if (depth > 24 || --budget < 0) return false;
  const double sa = (ah[0] - al[0]).toDouble() + (ah[1] - al[1]).toDouble(), sb = (bh[0] - bl[0]).toDouble() + (bh[1] - bl[1]).toDouble();
  const Part& big = sa >= sb ? A : B; const Part& other = sa >= sb ? B : A;
  Part L, R; splitB(big.X, halfQ(), L.X, R.X); splitB(big.Y, halfQ(), L.Y, R.Y); splitB(big.W, halfQ(), L.W, R.W);
  return partsApart(L, other, depth + 1, budget) && partsApart(R, other, depth + 1, budget);
}
// (throws: refused)
inline void stepsApart(const Prism& P) {
  if (P.lev.size() < 3) return;
  const size_t n = P.pieces.size(); std::vector<std::array<Q, 4>> box(n);
  for (size_t i = 0; i < n; ++i) { Q lo[2], hi[2]; partBox(Part{P.pieces[i].X, P.pieces[i].Y, P.pieces[i].W}, lo, hi); box[i] = {lo[0], lo[1], hi[0], hi[1]}; }
  for (size_t i = 0; i < n; ++i) for (size_t j = i + 1; j < n; ++j) {
    const Piece& a = P.pieces[i]; const Piece& b = P.pieces[j];
    bool oneStep = false; for (size_t s = 0; s < a.slabWall.size(); ++s) if (a.slabWall[s] >= 0 && b.slabWall[s] >= 0) oneStep = true;
    if (oneStep) continue;
    if (box[i][2] < box[j][0] || box[j][2] < box[i][0] || box[i][3] < box[j][1] || box[j][3] < box[i][1]) continue;
    int budget = 4000;
    if (!partsApart(Part{a.X, a.Y, a.W}, Part{b.X, b.Y, b.W}, 0, budget)) refuse("the outlines of two steps of the prism cross, touch or run along each other, seen along the walls (not yet)");
  }
}

// ---- the other solids: with planar faces and straight edges, their vertices rational points.
// convex: the planes (n.x <= d inside), each once - a point is inside where it is inside every plane.
// Not convex: the faces with their loops - a point is inside where the number of faces above it (along the walls of
// the prism) is odd.
// round: a whole cylinder between two planes across its axis (cy; planes: the two caps) - inside the cylinder and inside
// both planes. It is taken where its axis is along the walls of the prism: in the chart it is a circle.
struct Tool {
  bool convex = true; std::vector<Plane> planes; std::vector<V3> verts;
  struct Face { Plane pl; std::vector<std::vector<std::pair<int, int>>> loops; }; std::vector<Face> faces;  // pl: outward; the edges from -> to
  bool round = false; Cylinder cy;
  bool prism = false; std::shared_ptr<Prism> PB; const MixedSolid* solid = nullptr;  // another prism along the same walls, read in the chart of the first
};

// ---- walls of two prisms (docs/DECISIONS.md, 2026-12-07 "柱どうしの演算")
// The curve of a piece as an equation, and the parameter of a point of it. The curve (X, Y, W)(u) in powers of
// rho = u / (1 - u) has the coefficients c_i = binom(d, i) C_i (C_i its control points). d = 1: the line L.p = 0 through
// its ends, rho = (Nl.p) / (Dl.p). d >= 2: the Bezout matrix M of det[p, c(rho), c(nu)] / (rho - nu) - its entries are
// forms in p = (x, y, w), det M = 0 is the curve, and at a point of the curve that is no double point the kernel of M
// is (1, rho, rho^2, ...): rho = adj_01 / adj_00. u is in (0, 1) where rho > 0.
// The piece is taken in its lowest degree (a curve written in a higher degree than it has keeps its parameter).
// straight: its control points lie on one line (L). usable: a point's parameter can be asked - not of a straight piece
// of a degree above one (the place along the line is no rational function of the parameter's inverse), not above
// degree 5, not where det M vanishes everywhere.
struct Imp { int d = 0; bool usable = false, straight = false; std::vector<V3> c; V3 L, Nl, Dl; std::vector<std::vector<V3>> M; };
inline void clearDen(const std::vector<Q*>& v) {
  BigInt l(1); for (const Q* q : v) if (!q->d.isOne()) { const BigInt g = BigInt::gcd(l, q->d); l = l * (q->d / g); }
  if (l.isOne()) return; const Q f(l, BigInt(1)); for (Q* q : v) *q = *q * f;
}
inline bool maybeRound(const MixedSolid& m) { return m.patches.empty() && m.cyls.size() == 1 && m.sphs.empty() && m.cones.empty() && m.tori.empty() && m.faces.size() == 3 && m.verts.empty(); }
inline bool maybeTool(const MixedSolid& m) { return maybeRound(m) || (m.patches.empty() && m.cyls.empty() && m.sphs.empty() && m.cones.empty() && m.tori.empty() && m.faces.size() >= 4 && m.faces.size() <= 64); }
// the solid cylinder of toMixed(CylinderSolid), or one like it: one face on the cylinder, all of it between two flat
// caps (each one closed curve, no vertex), the caps across the axis - the one looking along it, the other against it
inline bool readRound(const MixedSolid& m, Tool& T) {
  if (!maybeRound(m) || !m.torics.empty() || !m.quartics.empty()) return false;
  const Cylinder& cy = m.cyls[0]; if (isZero(cy.a) || cy.r2.sign() <= 0) return false;
  int sides = 0, up = 0, down = 0;
  for (const MFace& f : m.faces) {
    for (const auto& l : f.loops) if (l.size() != 1 || l[0].kind != EKind::Closed) return false;
    if (f.cyl == 0 && !f.planar) { if (!f.outward || f.loops.size() != 2) return false; ++sides; continue; }
    if (!f.planar || f.cyl >= 0 || f.sph >= 0 || f.cone >= 0 || f.tor >= 0 || f.patch >= 0 || f.loops.size() != 1) return false;
    const int s = dot(f.pl.n, cy.a).sign(); if (s == 0) return false;
    (s > 0 ? up : down) += 1; T.planes.push_back(f.pl);
  }
  if (sides != 1 || up != 1 || down != 1) return false;
  T.round = true; T.convex = true; T.cy = cy; return true;
}
inline bool readTool(const MixedSolid& m, Tool& T) {
  if (maybeRound(m)) return readRound(m, T);
  if (hasBoxedVertices(m) || hasPatchFaces(m) || !m.cyls.empty() || !m.sphs.empty() || !m.cones.empty() || !m.tori.empty() || m.faces.size() < 4 || m.faces.size() > 64) return false;
  for (const MVertex& v : m.verts) { if (!v.c[0].isRational() || !v.c[1].isRational() || !v.c[2].isRational()) return false; T.verts.push_back(V3(v.c[0].lo(), v.c[1].lo(), v.c[2].lo())); }
  for (const MFace& f : m.faces) {
    if (!f.planar || f.cyl >= 0 || f.sph >= 0 || f.cone >= 0 || f.tor >= 0 || f.loops.empty()) return false;
    Tool::Face tf; tf.pl = f.pl;
    for (const auto& l : f.loops) {
      tf.loops.emplace_back();
      for (size_t i = 0; i < l.size(); ++i) { const HalfEdge& e = l[i];
        if (e.kind != EKind::Line) return false;
        if (e.from < 0 || e.to < 0 || e.from >= (int)m.verts.size() || e.to >= (int)m.verts.size() || e.to != l[(i + 1) % l.size()].from) return false;
        tf.loops.back().push_back({e.from, e.to}); }
    }
    T.faces.push_back(std::move(tf));
    int k0 = 0; while (k0 < 3 && f.pl.n[k0].sign() == 0) ++k0; if (k0 == 3) return false;
    const Q s = f.pl.n[k0].sign() > 0 ? f.pl.n[k0] : Q(0) - f.pl.n[k0]; const Plane pl{f.pl.n * (Q(1) / s), f.pl.d / s};
    bool have = false; for (const Plane& q : T.planes) if (isZero(q.n - pl.n) && q.d == pl.d) have = true;
    if (!have) T.planes.push_back(pl);
  }
  for (const Plane& pl : T.planes) for (const V3& v : T.verts) if (dot(pl.n, v) > pl.d) T.convex = false;
  if (!T.convex) {  // (the count of the faces above a point needs a closed surface, every vertex in the plane of its faces)
    for (const Tool::Face& f : T.faces) for (const auto& l : f.loops) for (const auto& e : l) if (dot(f.pl.n, T.verts[(size_t)e.first]) != f.pl.d) return false;
    const MTopo t = analyze(m); if (!t.closed || !t.manifold) return false;
  }
  return T.planes.size() >= 4;
}
// the same solid, exactly (the same vertices and faces in the same order: a copy)
inline bool sameSolid(const MixedSolid& a, const MixedSolid& b) {
  if (&a == &b) return true;
  if (a.verts.size() != b.verts.size() || a.faces.size() != b.faces.size() || a.patches.size() != b.patches.size() || a.cyls.size() != b.cyls.size() || a.sphs.size() != b.sphs.size() || a.cones.size() != b.cones.size() || a.tori.size() != b.tori.size()) return false;
  for (size_t i = 0; i < a.cyls.size(); ++i) if (!isZero(a.cyls[i].c - b.cyls[i].c) || !isZero(a.cyls[i].a - b.cyls[i].a) || a.cyls[i].r2 != b.cyls[i].r2) return false;
  for (size_t i = 0; i < a.verts.size(); ++i) for (int k = 0; k < 3; ++k) { const AlgReal& x = a.verts[i].c[k]; const AlgReal& y = b.verts[i].c[k]; if (a.verts[i].boxed || b.verts[i].boxed || !x.isRational() || !y.isRational() || x.lo() != y.lo()) return false; }
  for (size_t i = 0; i < a.patches.size(); ++i) { const BezierPatch& x = a.patches[i]; const BezierPatch& y = b.patches[i]; if (x.du != y.du || x.dv != y.dv || x.h.size() != y.h.size()) return false; for (size_t j = 0; j < x.h.size(); ++j) for (int k = 0; k < 4; ++k) if (x.h[j][k] != y.h[j][k]) return false; }
  for (size_t i = 0; i < a.faces.size(); ++i) { const MFace& x = a.faces[i]; const MFace& y = b.faces[i];
    if (x.planar != y.planar || x.patch != y.patch || x.cyl != y.cyl || x.outward != y.outward || x.loops.size() != y.loops.size()) return false;
    if (x.planar && (!isZero(x.pl.n - y.pl.n) || x.pl.d != y.pl.d)) return false;
    for (size_t l = 0; l < x.loops.size(); ++l) { if (x.loops[l].size() != y.loops[l].size()) return false; for (size_t j = 0; j < x.loops[l].size(); ++j) if (x.loops[l][j].from != y.loops[l][j].from || x.loops[l][j].to != y.loops[l][j].to || x.loops[l][j].kind != y.loops[l][j].kind) return false; } }
  return true;
}

// ---- the arrangement in the chart, and the result
struct Engine {
  const MixedSolid& solid; Prism P; std::vector<V3> cverts;  // cverts: the vertices of the other solids that the frame must hold
  // graphs t = c0 + c1 x + c2 y: 0 the bottom cap, 1 the top cap, then the planes of the other solid that are not along the walls
  struct Graph { Q c0, c1, c2; double d0, d1, d2; Plane pl; };
  std::vector<Graph> graphs;
  struct Rel { int line = -1, orient = 0, cst = 0; };  // sign(h_g - h_g'): cst, or orient * (the sign of the line in the cell)
  std::vector<std::vector<Rel>> rel;
  struct Bound { int graph; bool upper; };                                               // t <= h (upper) or t >= h
  struct Side { int line, orient; };                                                     // planes along the walls: inside where orient * sign > 0
  struct Seg { int line; Q px, py, qx, qy; };                                            // an edge of a face, seen in the chart's plane
  struct CFace { int graph; std::vector<Seg> segs; };                                    // a face that is not along the walls, on its graph
  // one of the other solids. Convex: inside its bounds and sides. Not convex: where the faces above are odd in number.
  // body: another prism (bodies[body]) - inside where the cell is inside its outline in the step the gap lies in.
  struct ETool { bool convex = true; std::vector<Bound> bounds; std::vector<Side> sides; std::vector<CFace> faces; int base = 0; int body = -1; };
  // The prisms: 0 the prism of the formula, then the other prisms along the same walls. lev: the graph of each of its
  // levels; its steps are the entries slab0 ... of Piece::slabWall and Cell::in. The pieces of all of them are in
  // P.pieces (unify: a piece is cut where a corner of another prism lies on it, and pieces that are one curve are one
  // piece with the walls of both).
  struct Body { int slab0 = 0; std::vector<int> lev; const MixedSolid* solid = nullptr; };
  std::vector<Body> bodies; int nslabs = 0;
  // A crossing of two pieces of different prisms: a root of the equation of the guest's curve along the host (one
  // algebraic number, the host's parameter); the guest's parameter is rho / (1 + rho), rho = N / D at that root - known
  // as the interval [ulo, uhi]. rise: +1 where the host goes on to the left of the guest.
  struct PX { int host = -1, guest = -1, vert = -1, rise = 0; Root r; Poly g, N, D; Q ulo, uhi; };
  std::vector<PX> pxs; std::vector<Imp> impCache; std::vector<char> impHave;
  std::vector<ETool> etools; int ncover = 0;
  std::vector<std::vector<char>> cover;                                                  // per cell, per face of the solids that are not convex: is the cell under (or over) the face?
  // a x + b y = c; its direction (b, -a), the positive side on its left. wall: planes of the other solids along the
  // walls lie over it - wallPl one of them, inside where orientB * sign > 0
  // circ: not a line but the circle of a cylinder along the walls (in the chart an ellipse with its axes along the
  // chart's): a1a1 (x - cx)^2 + a2a2 (y - cy)^2 = r2. Its value at a point: r2 - ..., positive inside; its direction:
  // counterclockwise, so the positive side is on its left as with a line. Its vertices vs go round it from the ray
  // `ray` (startSig: the signs of all the others where that ray leaves the circle). wallCy: the cylinder.
  struct Line { Q a, b, c; bool wall = false; Plane wallPl; int orientB = 0; bool eq = false, frame = false; int inside = 0; std::vector<int> vs, es;
                bool circ = false; Q cx, cy, r2; Cylinder wallCy; int ray = -1; std::vector<signed char> startSig; };
  std::vector<Line> lines;
  // A point where a circle is crossed by a line or by another circle: (px, py) + u (dx, dy) on a rational line (the
  // line itself; for two circles the line through their two common points), u the root of A u^2 + B u + C in [lo, hi]
  // (lo == hi: exactly there); rise: the sign of that polynomial just after the root. One algebraic number.
  struct QPt { Q px, py, dx, dy, A, B, C, lo, hi; int rise = 0; };
  std::vector<QPt> qpts;

  std::map<std::pair<Q, Q>, int, PLessQ> ratAt;                                           // where lines meet: the vertex
  Q fx0, fx1, fy0, fy1;
  struct Cross { int piece, line, vert = -1; Root r; Poly g; };
  std::vector<Cross> crosses;
  struct Vert { int kind = 0; double x = 0, y = 0; bool rat = false; Q qx, qy; std::vector<int> lines; std::vector<int> arms; int cross = -1, rise = 0, q = -1, px = -1; };  // (kind 4: two pieces of different prisms cross - px)  // kind 0: a corner of the outline, 1: a crossing, 2: lines meet, 3: a circle crossed by a line or a circle (lines: the two; q: the point; rise: the sign of lines[0] just after it along lines[1])
  std::vector<Vert> verts;
  struct Edge { int kind = 0, carrier = -1, v0 = -1, v1 = -1, idx = 0; double s0 = 0, s1 = 0; std::vector<signed char> sig; };  // kind 0: on a piece (s0..s1 its parameters), 1: on a line, 2: on a circle (s0..s1 its angles, counterclockwise)
  std::vector<Edge> edges;
  std::vector<int> nextH, cellOf;
  struct Cell { bool outside = false; std::vector<char> in;  /* in: per step, inside the outline there */ std::vector<signed char> sig; std::vector<int> ord, hs; };
  std::vector<Cell> cells;

  Engine(const MixedSolid& s) : solid(s) {}

  std::pair<int, int> addLine(const Q& a, const Q& b, const Q& c) {
    const Q k = a.sign() != 0 ? a : b; if (k.sign() == 0) broken("a line without a direction");
    const Q ak = k.sign() > 0 ? k : Q(0) - k; const Q na = a / ak, nb = b / ak, nc = c / ak;  // (positive scale: the orientation stays)
    for (size_t i = 0; i < lines.size(); ++i) {
      if (lines[i].a == na && lines[i].b == nb && lines[i].c == nc) return {(int)i, 1};
      if (lines[i].a == Q(0) - na && lines[i].b == Q(0) - nb && lines[i].c == Q(0) - nc) return {(int)i, -1};
    }
    Line l; l.a = na; l.b = nb; l.c = nc; lines.push_back(l); return {(int)lines.size() - 1, 1};
  }
  int addCircle(const Q& cx, const Q& cy, const Q& r2, const Cylinder& cyl) {
    for (size_t i = 0; i < lines.size(); ++i) if (lines[i].circ && lines[i].cx == cx && lines[i].cy == cy && lines[i].r2 == r2) return (int)i;
    Line l; l.circ = true; l.cx = cx; l.cy = cy; l.r2 = r2; l.wall = true; l.wallCy = cyl; lines.push_back(l); return (int)lines.size() - 1;
  }
  Q valueAt(const Line& l, const Q& x, const Q& y) const { if (!l.circ) return l.a * x + l.b * y - l.c; const Q dx = x - l.cx, dy = y - l.cy; return l.r2 - P.a1a1 * dx * dx - P.a2a2 * dy * dy; }
  // the product of two polynomials in Bernstein form
  static Poly mulB(const Poly& f, const Poly& g) {
    const size_t n = f.size() - 1, m = g.size() - 1; Poly h(n + m + 1, Q());
    auto binom = [](size_t N, size_t K) { long long r = 1; for (size_t i = 1; i <= K; ++i) r = r * (long long)(N - K + i) / (long long)i; return Q(r); };
    for (size_t i = 0; i <= n; ++i) for (size_t j = 0; j <= m; ++j) h[i + j] = h[i + j] + binom(n, i) * binom(m, j) * f[i] * g[j];
    for (size_t k = 0; k <= n + m; ++k) h[k] = h[k] / binom(n + m, k);
    return h;
  }
  // the determinant of the rows and columns of a matrix of polynomials (all entries of one degree), along its first row
  static Poly detB(const std::vector<std::vector<Poly>>& A, std::vector<int> rows, const std::vector<int>& cols) {
    if (rows.empty()) return Poly{Q(1)};
    const int r0 = rows[0]; rows.erase(rows.begin()); Poly sum;
    for (size_t j = 0; j < cols.size(); ++j) {
      std::vector<int> c2 = cols; c2.erase(c2.begin() + (long long)j); const Poly t = mulB(A[(size_t)r0][(size_t)cols[j]], detB(A, rows, c2));
      if (sum.empty()) sum.assign(t.size(), Q());
      for (size_t k = 0; k < t.size(); ++k) sum[k] = j % 2 ? sum[k] - t[k] : sum[k] + t[k];
    }
    return sum;
  }
  static Imp impOf(const Piece& pc) {
    std::vector<V3> C; for (size_t i = 0; i < pc.X.size(); ++i) C.push_back(V3(pc.X[i], pc.Y[i], pc.W[i]));
    while (C.size() > 2) {  // (the same curve with the same parameter, written one degree lower?)
      const size_t n = C.size() - 1; std::vector<V3> lo(n); lo[0] = C[0];
      for (size_t i = 1; i < n; ++i) lo[i] = (C[i] * Q((long long)n) - lo[i - 1] * Q((long long)i)) * (Q(1) / Q((long long)(n - i)));
      if (!isZero(lo[n - 1] - C[n])) break;
      C = lo;
    }
    Imp I; I.d = (int)C.size() - 1; const int d = I.d;
    { std::vector<Q*> all; for (V3& v : C) for (int k = 0; k < 3; ++k) all.push_back(&v[k]); clearDen(all); }
    long long bin = 1; for (int i = 0; i <= d; ++i) { I.c.push_back(C[(size_t)i] * Q(bin)); bin = bin * (d - i) / (i + 1); }
    I.L = cross(C[0], C[(size_t)d]);
    if (d == 1) { if (isZero(I.L)) return I; I.Nl = cross(I.c[0], I.L) * Q(-1); I.Dl = cross(I.c[1], I.L); I.usable = I.straight = true; return I; }
    if (!isZero(I.L)) { bool st = true; for (const V3& v : C) if (dot(I.L, v).sign() != 0) st = false; if (st) { I.straight = true; return I; } }
    if (d > 5) return I;
    I.M.assign((size_t)d, std::vector<V3>((size_t)d));
    for (int i = 0; i < d; ++i) for (int j = i + 1; j <= d; ++j) { const V3 dij = cross(I.c[(size_t)i], I.c[(size_t)j]); for (int k = 0; k <= j - i - 1; ++k) { V3& e = I.M[(size_t)(i + k)][(size_t)(j - 1 - k)]; e = e - dij; } }
    static const long long SMP[4][3] = {{1, 2, 1}, {-3, 5, 2}, {7, -1, 3}, {2, 9, -5}};
    std::vector<int> all; for (int i = 0; i < d; ++i) all.push_back(i);
    for (const auto& sp : SMP) { V3 pt; for (int k = 0; k < 3; ++k) pt[k] = Q(sp[k]); std::vector<std::vector<Poly>> A((size_t)d, std::vector<Poly>((size_t)d)); for (int i = 0; i < d; ++i) for (int j = 0; j < d; ++j) A[(size_t)i][(size_t)j] = Poly{dot(I.M[(size_t)i][(size_t)j], pt)}; if (detB(A, all, all)[0].sign() != 0) I.usable = true; }
    return I;
  }
  const Imp& imp(size_t i) { if (impCache.size() < P.pieces.size()) { impCache.resize(P.pieces.size()); impHave.resize(P.pieces.size(), 0); } if (!impHave[i]) { impCache[i] = impOf(P.pieces[i]); impHave[i] = 1; } return impCache[i]; }
  // Where the rational point (x, y) lies on a piece: 0 not on it (or at one of its ends), 1 strictly inside it, at the
  // parameter u; 2 strictly inside, the parameter not known (a straight piece written as a curve of a higher degree).
  static int paramOn(const Piece& pc, const Imp& I, const Q& x, const Q& y, Q& u) {
    const V3 pt(x, y, Q(1));
    if (I.d == 1 || I.straight) {
      if (dot(I.L, pt).sign() != 0) return 0;
      if (I.d == 1) { const Q N = dot(I.Nl, pt), D = dot(I.Dl, pt); if (N.sign() == 0 || D.sign() == 0 || N.sign() != D.sign()) return 0; u = N / (N + D); return 1; }
      const size_t n = pc.X.size() - 1; const Q x0 = pc.X[0] / pc.W[0], y0 = pc.Y[0] / pc.W[0], x1 = pc.X[n] / pc.W[n], y1 = pc.Y[n] / pc.W[n];
      const Q t = (x - x0) * (x1 - x0) + (y - y0) * (y1 - y0), l = (x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0);
      return t.sign() > 0 && t < l ? 2 : 0;
    }
    if (!I.usable) refuse("a wall of the one prism near a wall of the other whose curve has no equation of its own degree here (a degree above 5, a closed piece or a curve run through more than once: not yet)");
    const int d = I.d; std::vector<std::vector<Poly>> A((size_t)d, std::vector<Poly>((size_t)d)); for (int i = 0; i < d; ++i) for (int j = 0; j < d; ++j) A[(size_t)i][(size_t)j] = Poly{dot(I.M[(size_t)i][(size_t)j], pt)};
    std::vector<int> all, no0, no1, noL; for (int i = 0; i < d; ++i) { all.push_back(i); if (i != 0) no0.push_back(i); if (i != 1) no1.push_back(i); if (i != d - 1) noL.push_back(i); }
    if (detB(A, all, all)[0].sign() != 0) return 0;
    const Q D = detB(A, no0, no0)[0], N = Q(0) - detB(A, no1, no0)[0];
    if (D.sign() == 0 && N.sign() == 0) {
      if (detB(A, noL, noL)[0].sign() != 0) return 0;  // (rho is infinite: the end u = 1)
      refuse("a corner of the one prism in a double point of the curve of a wall of the other (not yet)");
    }
    if (D.sign() == 0 || N.sign() == 0 || N.sign() != D.sign()) return 0;
    u = N / (N + D); return 1;
  }
  static void ensureZ(Piece& pc) {
    if (!pc.ZX.empty()) return;
    pc.ZX = pc.X; pc.ZY = pc.Y; pc.ZW = pc.W;
    { std::vector<Q*> all; for (Poly* q : {&pc.ZX, &pc.ZY, &pc.ZW}) for (Q& x : *q) all.push_back(&x); clearDen(all); }
    const size_t n = pc.ZX.size() - 1; Poly dX(n), dY(n), dW(n);
    for (size_t i = 0; i < n; ++i) { dX[i] = (pc.ZX[i + 1] - pc.ZX[i]) * Q((long long)n); dY[i] = (pc.ZY[i + 1] - pc.ZY[i]) * Q((long long)n); dW[i] = (pc.ZW[i + 1] - pc.ZW[i]) * Q((long long)n); }
    const Poly a = mulB(dX, pc.ZW), b = mulB(pc.ZX, dW), c = mulB(dY, pc.ZW), e = mulB(pc.ZY, dW);
    pc.TX.resize(a.size()); pc.TY.resize(a.size()); for (size_t k = 0; k < a.size(); ++k) { pc.TX[k] = a[k] - b[k]; pc.TY[k] = c[k] - e[k]; }
  }
  static Poly formOn(const V3& l, const Piece& h) { Poly g; for (size_t i = 0; i < h.ZX.size(); ++i) g.push_back(l[0] * h.ZX[i] + l[1] * h.ZY[i] + l[2] * h.ZW[i]); return g; }
  // the least and the greatest value a polynomial can have over [lo, hi] (its coefficients there)
  static void rangeB(const Poly& b, const Q& lo, const Q& hi, Q& mn, Q& mx) {
    if (lo == hi) { mn = mx = evalB(b, lo); return; }
    const Poly r = restrictB(b, lo, hi); mn = mx = r[0]; for (const Q& x : r) { if (x < mn) mn = x; if (x > mx) mx = x; }
  }
  // the guest's parameter at a crossing: +1 known to be on the guest's piece ([ulo, uhi] set), -1 known not to be, 0 not known yet
  static int uOf(PX& x) {
    Q n0, n1, d0, d1; rangeB(x.N, x.r.lo, x.r.hi, n0, n1); rangeB(x.D, x.r.lo, x.r.hi, d0, d1);
    const int sn = n0.sign() > 0 ? 1 : n1.sign() < 0 ? -1 : 0, sd = d0.sign() > 0 ? 1 : d1.sign() < 0 ? -1 : 0;
    if (!sn || !sd) return 0;
    if (sn != sd) return -1;
    if (sn < 0) { const Q a = Q(0) - n1, b = Q(0) - n0, c = Q(0) - d1, e = Q(0) - d0; n0 = a; n1 = b; d0 = c; d1 = e; }
    x.ulo = n0 / (n0 + d1); x.uhi = n1 / (n1 + d0); return 1;
  }
  static bool refinePX(PX& x, int steps) { if (x.r.lo == x.r.hi) return false; for (int k = 0; k < steps; ++k) refine(x.g, x.r); if (uOf(x) <= 0) broken("a crossing of two walls that is lost when it is looked at more closely"); return true; }
  // the side the host goes to at a crossing: the sign of (the guest's direction) x (the host's), both known as boxes
  int riseOf(PX& x) {
    ensureZ(P.pieces[(size_t)x.host]); ensureZ(P.pieces[(size_t)x.guest]); const Piece& H = P.pieces[(size_t)x.host]; const Piece& G = P.pieces[(size_t)x.guest];
    auto mul = [](const Q& a0, const Q& a1, const Q& b0, const Q& b1, Q& lo, Q& hi) { const Q v[4] = {a0 * b0, a0 * b1, a1 * b0, a1 * b1}; lo = hi = v[0]; for (const Q& q : v) { if (q < lo) lo = q; if (q > hi) hi = q; } };
    for (int guard = 0; guard < 300; ++guard) {
      Q hx0, hx1, hy0, hy1, gx0, gx1, gy0, gy1, a0, a1, b0, b1;
      rangeB(H.TX, x.r.lo, x.r.hi, hx0, hx1); rangeB(H.TY, x.r.lo, x.r.hi, hy0, hy1); rangeB(G.TX, x.ulo, x.uhi, gx0, gx1); rangeB(G.TY, x.ulo, x.uhi, gy0, gy1);
      mul(gx0, gx1, hy0, hy1, a0, a1); mul(gy0, gy1, hx0, hx1, b0, b1);
      if ((a0 - b1).sign() > 0) return 1;
      if ((a1 - b0).sign() < 0) return -1;
      if (!refinePX(x, 3)) break;
    }
    refuse("a wall of the one prism touches a wall of the other (not yet)");
  }
  // the value of a line or a circle along a piece, times a positive polynomial (W, W^2)
  Poly polyOf(const Piece& pc, const Line& l) const {
    Poly g;
    if (!l.circ) { for (size_t i = 0; i < pc.X.size(); ++i) g.push_back(l.a * pc.X[i] + l.b * pc.Y[i] - l.c * pc.W[i]); return g; }
    Poly U, V; for (size_t i = 0; i < pc.X.size(); ++i) { U.push_back(pc.X[i] - l.cx * pc.W[i]); V.push_back(pc.Y[i] - l.cy * pc.W[i]); }
    const Poly ww = mulB(pc.W, pc.W), uu = mulB(U, U), vv = mulB(V, V);
    for (size_t k = 0; k < ww.size(); ++k) g.push_back(l.r2 * ww[k] - P.a1a1 * uu[k] - P.a2a2 * vv[k]);
    return g;
  }
  // ---- a circle and a rational line (px, py) + u (dx, dy): the value of the circle along the line, A u^2 + B u + C
  void alongLine(const Line& c, const Q& px, const Q& py, const Q& dx, const Q& dy, Q& A, Q& B, Q& C) const {
    const Q ex = px - c.cx, ey = py - c.cy;
    A = Q(0) - (P.a1a1 * dx * dx + P.a2a2 * dy * dy); B = Q(-2) * (P.a1a1 * dx * ex + P.a2a2 * dy * ey); C = c.r2 - P.a1a1 * ex * ex - P.a2a2 * ey * ey;
  }
  // the line li as a point and a direction: the foot of the origin and (b, -a) - so the position b x - a y along it is u (a^2 + b^2)
  void lineForm(const Line& l, Q& px, Q& py, Q& dx, Q& dy) const { const Q nn = l.a * l.a + l.b * l.b; px = l.a * l.c / nn; py = l.b * l.c / nn; dx = l.b; dy = Q(0) - l.a; }
  // how the line meets the circle: +1 in two points, 0 it touches, -1 not at all
  int meets(const Line& c, const Q& px, const Q& py, const Q& dx, const Q& dy) const { Q A, B, C; alongLine(c, px, py, dx, dy, A, B, C); return (B * B - Q(4) * A * C).sign(); }
  int meets(const Line& c, const Line& l) const { Q px, py, dx, dy; lineForm(l, px, py, dx, dy); return meets(c, px, py, dx, dy); }
  // the two points (ids into qpts, in the order along the line); false: none. Touching: refused by the caller (meets).
  bool crossCircle(const Line& c, const Q& px, const Q& py, const Q& dx, const Q& dy, int out[2]) {
    QPt q; q.px = px; q.py = py; q.dx = dx; q.dy = dy; alongLine(c, px, py, dx, dy, q.A, q.B, q.C);
    if ((q.B * q.B - Q(4) * q.A * q.C).sign() <= 0) return false;
    auto val = [&](const Q& u) { return ((q.A * u + q.B) * u + q.C).sign(); };
    const Q mid = Q(0) - q.B / (Q(2) * q.A); if (val(mid) <= 0) broken("the middle of a chord is not inside its circle");
    // (half the chord, in u: where to look for its ends, and how well to know them)
    double half = std::sqrt((q.B * q.B - Q(4) * q.A * q.C).toDouble()) / (2 * std::fabs(q.A.toDouble())); if (!(half > 0) || !std::isfinite(half)) half = 1;
    const Q fine = Q::fromDouble(std::ldexp(half, -48));
    for (int side = 0; side < 2; ++side) {
      Q step = Q::fromDouble(half); Q far = side ? mid + step : mid - step; int guard = 0;
      while (val(far) > 0) { step = step * Q(2); far = side ? mid + step : mid - step; if (++guard > 4000) broken("no end of a chord found"); }
      QPt p = q; p.rise = side ? -1 : 1;
      if (val(far) == 0) p.lo = p.hi = far; else if (side) { p.lo = mid; p.hi = far; } else { p.lo = far; p.hi = mid; }
      for (int it = 0; it < 200 && p.lo != p.hi && (p.hi - p.lo) > fine; ++it) refineQ(p);
      out[side] = (int)qpts.size(); qpts.push_back(p);
    }
    return true;
  }
  static void refineQ(QPt& p) {
    if (p.lo == p.hi) return;
    const Q mid = (p.lo + p.hi) * halfQ(); const int s = ((p.A * mid + p.B) * mid + p.C).sign();
    if (s == 0) p.lo = p.hi = mid; else if (s == p.rise) p.hi = mid; else p.lo = mid;
  }
  static void spanOf(const Q& p, const Q& d, const Q& lo, const Q& hi, Q& x0, Q& x1) { const Q a = p + d * lo, b = p + d * hi; if (a < b) { x0 = a; x1 = b; } else { x0 = b; x1 = a; } }
  // a box round a vertex that is no rational point (a crossing of a piece: by the control points of the piece over the root's interval)
  void boxOf(const Vert& v, Q& x0, Q& x1, Q& y0, Q& y1) const {
    if (v.rat) { x0 = x1 = v.qx; y0 = y1 = v.qy; return; }
    if (v.kind == 3) { const QPt& p = qpts[(size_t)v.q]; spanOf(p.px, p.dx, p.lo, p.hi, x0, x1); spanOf(p.py, p.dy, p.lo, p.hi, y0, y1); return; }
    const Cross& c = crosses[(size_t)v.cross]; const Piece& pc = P.pieces[(size_t)c.piece];
    if (c.r.lo == c.r.hi) { const Q w = evalB(pc.W, c.r.lo); x0 = x1 = evalB(pc.X, c.r.lo) / w; y0 = y1 = evalB(pc.Y, c.r.lo) / w; return; }
    const Poly w2 = restrictB(pc.W, c.r.lo, c.r.hi); Q wlo = w2[0], whi = w2[0]; for (const Q& x : w2) { if (x < wlo) wlo = x; if (x > whi) whi = x; }
    auto range = [&](const Poly& num, Q& lo, Q& hi) { const Poly n2 = restrictB(num, c.r.lo, c.r.hi); Q nlo = n2[0], nhi = n2[0]; for (const Q& x : n2) { if (x < nlo) nlo = x; if (x > nhi) nhi = x; } lo = nlo.sign() >= 0 ? nlo / whi : nlo / wlo; hi = nhi.sign() >= 0 ? nhi / wlo : nhi / whi; };
    range(pc.X, x0, x1); range(pc.Y, y0, y1);
  }
  // Where a box lies round the centre of a circle, counted from the ray (rx, ry): a number in [0, 4) that grows with
  // the angle (by quarters; within a quarter a quotient of the two coordinates). A box that reaches over the ray, or
  // holds the centre: all of [0, 4]. false: the box is a point on the ray itself (another ray must be taken).
  static bool roundOf(const Line& c, int rx, int ry, const Q& x0, const Q& x1, const Q& y0, const Q& y1, Q& lo, Q& hi) {
    // (u, v) = (rx X + ry Y, -ry X + rx Y), X and Y from the centre: the ray is the positive u-axis
    auto lin = [](int a, const Q& s0, const Q& s1, int b, const Q& t0, const Q& t1, Q& o0, Q& o1) {
      const Q A((long long)a), B((long long)b); o0 = (a >= 0 ? A * s0 : A * s1) + (b >= 0 ? B * t0 : B * t1); o1 = (a >= 0 ? A * s1 : A * s0) + (b >= 0 ? B * t1 : B * t0); };
    const Q X0 = x0 - c.cx, X1 = x1 - c.cx, Y0 = y0 - c.cy, Y1 = y1 - c.cy; Q u0, u1, v0, v1;
    lin(rx, X0, X1, ry, Y0, Y1, u0, u1); lin(-ry, X0, X1, rx, Y0, Y1, v0, v1);
    const Q Z(0);
    if (v0 == v1 && v0.sign() == 0 && u0.sign() > 0) return false;
    if ((u0 <= Z && Z <= u1 && v0 <= Z && Z <= v1) || (v0 <= Z && Z <= v1 && u1 > Z)) { lo = Q(0); hi = Q(4); return true; }
    bool any = false; auto take = [&](const Q& a, const Q& b) { if (!any) { lo = a; hi = b; any = true; } else { if (a < lo) lo = a; if (b > hi) hi = b; } };
    const Q uP0 = u0 > Z ? u0 : Z, uN1 = u1 < Z ? u1 : Z, vP0 = v0 > Z ? v0 : Z, vN1 = v1 < Z ? v1 : Z;
    if (u1 > Z && v1 >= Z) take(vP0 / (u1 + vP0), v1 / (uP0 + v1));                                         // u > 0, v >= 0 (here v0 > 0)
    if (u0 <= Z && v1 > Z) take(Q(1) + (Z - uN1) / (v1 - uN1), Q(1) + (Z - u0) / (vP0 - u0));               // u <= 0, v > 0
    if (u0 < Z && v0 <= Z) take(Q(2) + (Z - vN1) / (Z - u0 - vN1), Q(2) + (Z - v0) / (Z - uN1 - v0));       // u < 0, v <= 0
    if (u1 >= Z && v0 < Z) take(Q(3) + uP0 / (uP0 - v0), Q(3) + u1 / (u1 - vN1));                           // u >= 0, v < 0 (here v1 < 0)
    if (!any) broken("a box in no quarter round a circle");
    return true;
  }
  // the sign of K + M sqrt(R), R > 0
  static int signRoot(const Q& K, const Q& M, const Q& R) {
    const int sk = K.sign(), sm = M.sign(); if (sm == 0) return sk; if (sk == 0 || sk == sm) return sm;
    return sk * (K * K - M * M * R).sign();
  }

  // where a plane of another solid lies against the prism: +1 the whole prism strictly inside it, -1 strictly beyond
  // it, 0 neither (in the chart: k0 + k1 x + k2 y + e t at every control point, t = 0 and t = 1)
  static int against(const Prism& P, const Plane& pl) {
    const Q k0 = dot(pl.n, P.O) - pl.d, k1 = dot(pl.n, P.a1), k2 = dot(pl.n, P.a2), e = dot(pl.n, P.E);
    bool in = true, away = true;
    for (const Piece& pc : P.pieces) for (size_t j = 0; (pc.owners & 1u) && j < pc.X.size() && (in || away); ++j) {
      const Q v = k0 * pc.W[j] + k1 * pc.X[j] + k2 * pc.Y[j], w = v + e * pc.W[j];
      if (v.sign() >= 0 || w.sign() >= 0) in = false;
      if (v.sign() <= 0 || w.sign() <= 0) away = false; }
    return in ? 1 : away ? -1 : 0;
  }
  void caps() {
    if (!graphs.empty()) return;
    Body b; b.solid = &solid;
    for (size_t i = 0; i < P.lev.size(); ++i) { graphs.push_back(Graph{P.lev[i], Q(0), Q(0), P.dlev[i], 0, 0, P.levPl[i]}); b.lev.push_back((int)i); }
    bodies.push_back(b); nslabs = (int)P.lev.size() - 1;
  }
  // another prism, read in the chart of the first: its levels are graphs, its pieces and walls go with the others
  int addBody(const Prism& B, const MixedSolid& sb) {
    caps();
    Body bd; bd.slab0 = nslabs; bd.solid = &sb;
    for (size_t i = 0; i < B.lev.size(); ++i) {
      int g = -1; for (size_t j = 0; j < graphs.size() && g < 0; ++j) if (graphs[j].c0 == B.lev[i] && graphs[j].c1.sign() == 0 && graphs[j].c2.sign() == 0) g = (int)j;
      if (g < 0) { graphs.push_back(Graph{B.lev[i], Q(0), Q(0), B.dlev[i], 0, 0, B.levPl[i]}); g = (int)graphs.size() - 1; }
      bd.lev.push_back(g);
    }
    const int nb = (int)B.lev.size() - 1, w0 = (int)P.walls.size(), q = (int)bodies.size();
    for (Piece& pc : P.pieces) pc.slabWall.resize((size_t)(nslabs + nb), -1);
    for (Wall w : B.walls) { w.src = q; P.walls.push_back(w); }
    for (const Piece& pb : B.pieces) {
      Piece pc = pb; pc.owners = 1u << q; pc.slabWall.assign((size_t)(nslabs + nb), -1); pc.v0 = pc.v1 = pc.comp = -1;
      for (int s = 0; s < nb; ++s) if (pb.slabWall[(size_t)s] >= 0) pc.slabWall[(size_t)(nslabs + s)] = pb.slabWall[(size_t)s] + w0;
      P.pieces.push_back(std::move(pc));
    }
    nslabs += nb; bodies.push_back(bd); return q;
  }
  int graphOf(const Plane& pl, const Q& k0, const Q& k1, const Q& k2, const Q& e) {
    Graph g{Q(0) - k0 / e, Q(0) - k1 / e, Q(0) - k2 / e, 0, 0, 0, pl};
    for (size_t j = 0; j < graphs.size(); ++j) if (graphs[j].c0 == g.c0 && graphs[j].c1 == g.c1 && graphs[j].c2 == g.c2) return (int)j;
    g.d0 = g.c0.toDouble(); g.d1 = g.c1.toDouble(); g.d2 = g.c2.toDouble(); graphs.push_back(g); return (int)graphs.size() - 1;
  }
  std::pair<int, int> wallLine(const Plane& pl, const Q& k0, const Q& k1, const Q& k2) {
    const auto lo = addLine(Q(0) - k1, Q(0) - k2, k0); Line& l = lines[(size_t)lo.first];
    if (!l.wall) { l.wall = true; l.wallPl = pl; l.orientB = lo.second; }
    return lo;
  }
  // One of the other solids, in the chart. prune (a convex solid, for a result that lies in the prism): its planes that
  // have the whole prism strictly inside are left out.
  void addTool(const Tool& T, bool prune) {
    caps();
    ETool et; et.convex = T.convex; et.base = ncover;
    if (T.prism) { et.convex = false; et.body = addBody(*T.PB, *T.solid); etools.push_back(std::move(et)); return; }
    if (T.round) {
      // (its caps are never left out: the part of the cylinder in the prism and the part outside are measured against the cylinder's own volume)
      for (const Plane& pl : T.planes) {
        const Q k0 = dot(pl.n, P.O) - pl.d, k1 = dot(pl.n, P.a1), k2 = dot(pl.n, P.a2), e = dot(pl.n, P.E);
        if (e.sign() == 0) broken("a cap of a cylinder along its axis");
        et.bounds.push_back(Bound{graphOf(pl, k0, k1, k2, e), e.sign() > 0});
      }
      const V3 d = T.cy.c - P.O; const Q cx = dot(d, P.a1) / P.a1a1, cy = dot(d, P.a2) / P.a2a2;
      et.sides.push_back(Side{addCircle(cx, cy, T.cy.r2, Cylinder{P.O + P.a1 * cx + P.a2 * cy, T.cy.a, T.cy.r2}), 1});
    } else
    if (T.convex) {
      for (const Plane& pl : T.planes) {
        if (prune && against(P, pl) > 0) continue;
        const Q k0 = dot(pl.n, P.O) - pl.d, k1 = dot(pl.n, P.a1), k2 = dot(pl.n, P.a2), e = dot(pl.n, P.E);
        if (e.sign() == 0) { const auto lo = wallLine(pl, k0, k1, k2); et.sides.push_back(Side{lo.first, lo.second}); }
        else et.bounds.push_back(Bound{graphOf(pl, k0, k1, k2, e), e.sign() > 0});
      }
    } else {
      for (const Tool::Face& f : T.faces) {
        const Plane& pl = f.pl;
        const Q k0 = dot(pl.n, P.O) - pl.d, k1 = dot(pl.n, P.a1), k2 = dot(pl.n, P.a2), e = dot(pl.n, P.E);
        if (e.sign() == 0) { wallLine(pl, k0, k1, k2); continue; }
        CFace cf; cf.graph = graphOf(pl, k0, k1, k2, e);
        for (const auto& lp : f.loops) for (const auto& ed : lp) {
          const V3 p = T.verts[(size_t)ed.first] - P.O, q = T.verts[(size_t)ed.second] - P.O; Seg sg;
          sg.px = dot(p, P.a1) / P.a1a1; sg.py = dot(p, P.a2) / P.a2a2; sg.qx = dot(q, P.a1) / P.a1a1; sg.qy = dot(q, P.a2) / P.a2a2;
          const Q a = sg.py - sg.qy, b = sg.qx - sg.px; if (a.sign() == 0 && b.sign() == 0) broken("an edge of a face that is not along the walls stands along them");
          sg.line = addLine(a, b, a * sg.px + b * sg.py).first; cf.segs.push_back(std::move(sg));
        }
        et.faces.push_back(std::move(cf)); ++ncover;
      }
    }
    etools.push_back(std::move(et));
  }
  // after the solids: for every two graphs (the caps among them) the line where they are equally high
  void setup() {
    caps();
    const size_t G = graphs.size(); rel.assign(G, std::vector<Rel>(G));
    for (size_t g = 0; g < G; ++g) for (size_t h = g + 1; h < G; ++h) {
      const Q d0 = graphs[g].c0 - graphs[h].c0, d1 = graphs[g].c1 - graphs[h].c1, d2 = graphs[g].c2 - graphs[h].c2;
      if (d1.sign() == 0 && d2.sign() == 0) { rel[g][h].cst = d0.sign(); rel[h][g].cst = -d0.sign(); continue; }
      const auto lo = addLine(d1, d2, Q(0) - d0);
      if (lines[(size_t)lo.first].wall) refuse("an edge of the other solid in a plane along the walls of the prism (not yet)");
      lines[(size_t)lo.first].eq = true; rel[g][h].line = rel[h][g].line = lo.first; rel[g][h].orient = lo.second; rel[h][g].orient = -lo.second;
    }
  }
  // the frame: four lines around everything
  void frame(bool withSolid) {
    double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
    auto take = [&](double x, double y) { lo[0] = std::min(lo[0], x); hi[0] = std::max(hi[0], x); lo[1] = std::min(lo[1], y); hi[1] = std::max(hi[1], y); };
    for (const Piece& pc : P.pieces) for (size_t j = 0; j < pc.X.size(); ++j) take(pc.dX[j] / pc.dW[j], pc.dY[j] / pc.dW[j]);
    std::vector<std::pair<Q, Q>> cv;
    if (withSolid) for (const V3& v : cverts) { cv.push_back({dot(v - P.O, P.a1) / P.a1a1, dot(v - P.O, P.a2) / P.a2a2}); take(cv.back().first.toDouble(), cv.back().second.toDouble()); }
    {  // (and a point of every line: a line that passes far from the prism must cross the frame all the same)
      const double cx = 0.5 * (lo[0] + hi[0]), cy = 0.5 * (lo[1] + hi[1]);
      for (const Line& l : lines) { if (l.circ) continue; const double a = l.a.toDouble(), b = l.b.toDouble(), k = (a * cx + b * cy - l.c.toDouble()) / (a * a + b * b); take(cx - k * a, cy - k * b); }
      for (const Line& l : lines) if (l.circ) { const double x = l.cx.toDouble(), y = l.cy.toDouble(), rx = std::sqrt(l.r2.toDouble() / P.a1a1.toDouble()), ry = std::sqrt(l.r2.toDouble() / P.a2a2.toDouble()); take(x - rx, y - ry); take(x + rx, y + ry); }
    }
    for (int round = 0;; ++round) {
      if (round > 8) broken("no frame around the prism");
      const double mx = (0.37 + round) * (hi[0] - lo[0]) + 1e-9 * (std::fabs(lo[0]) + std::fabs(hi[0])) + 1e-300, my = (0.41 + round) * (hi[1] - lo[1]) + 1e-9 * (std::fabs(lo[1]) + std::fabs(hi[1])) + 1e-300;
      fx0 = Q::fromDouble(lo[0] - mx); fx1 = Q::fromDouble(hi[0] + mx); fy0 = Q::fromDouble(lo[1] - my); fy1 = Q::fromDouble(hi[1] + my);
      bool ok = true;
      for (const Piece& pc : P.pieces) for (size_t j = 0; j < pc.X.size() && ok; ++j) if (!(pc.X[j] > fx0 * pc.W[j] && pc.X[j] < fx1 * pc.W[j] && pc.Y[j] > fy0 * pc.W[j] && pc.Y[j] < fy1 * pc.W[j])) ok = false;
      for (const auto& q : cv) if (!(q.first > fx0 && q.first < fx1 && q.second > fy0 && q.second < fy1)) ok = false;
      for (const Line& l : lines) if (l.circ) {  // (the circle strictly inside: its centre is, and the frame's lines pass outside it)
        if (!(l.cx > fx0 && l.cx < fx1 && l.cy > fy0 && l.cy < fy1)) { ok = false; continue; }
        for (const Q& fx : {fx0, fx1}) if (!(P.a1a1 * (fx - l.cx) * (fx - l.cx) > l.r2)) ok = false;
        for (const Q& fy : {fy0, fy1}) if (!(P.a2a2 * (fy - l.cy) * (fy - l.cy) > l.r2)) ok = false;
      }
      if (ok) break;
    }
    const size_t n0 = lines.size();
    const Q fr[4][3] = {{Q(1), Q(0), fx0}, {Q(1), Q(0), fx1}, {Q(0), Q(1), fy0}, {Q(0), Q(1), fy1}}; const int ins[4] = {1, -1, 1, -1};
    for (int k = 0; k < 4; ++k) { const auto lo2 = addLine(fr[k][0], fr[k][1], fr[k][2]); if ((size_t)lo2.first != n0 + (size_t)k) refuse("a plane of the other solid in the frame of the arrangement"); lines.back().frame = true; lines.back().inside = ins[k]; }
  }
  bool inFrame(const Q& x, const Q& y) const { return x >= fx0 && x <= fx1 && y >= fy0 && y <= fy1; }

  // the crossings of line li with every piece. Throws (refused) for a line that touches. clean: also for a line through a corner.
  void cut(int li, bool clean) {
    const Line& l = lines[(size_t)li];
    for (size_t pi = 0; pi < P.pieces.size(); ++pi) {
      Piece& pc = P.pieces[pi]; if (pc.start.size() <= (size_t)li) pc.start.resize((size_t)li + 1, 0);
      if (l.frame) { pc.start[(size_t)li] = (signed char)l.inside; continue; }
      const Poly g = polyOf(pc, l); bool zero = true; for (const Q& x : g) if (x.sign() != 0) zero = false;
      if (zero) refuse(l.circ ? "a wall of the prism lies in the cylinder (not yet)" : "a wall of the prism lies in a plane of the other solid (not yet)");
      std::vector<Root> rs;
      if (!l.circ) isolate(g, Q(0), Q(1), true, true, 0, rs);
      else { try { isolate(g, Q(0), Q(1), true, true, 0, rs); } catch (const BoolError& e) { if (e.stage != "unsupported") throw; refuse("the cylinder touches a wall of the prism, or crosses it twice too close to tell apart (not yet)"); } }
      pc.start[(size_t)li] = (signed char)g[0].sign();
      for (Root& r : rs) {
        const bool at0 = r.lo == r.hi && r.lo.sign() == 0, at1 = r.lo == r.hi && r.lo == Q(1);
        if ((at0 || at1) && l.circ) refuse("the cylinder passes through a corner of the outline of the prism (not yet)");
        if (at0 || at1) {
          if (clean) refuse("a line through a corner");
          Vert& v = verts[(size_t)(at0 ? pc.v0 : pc.v1)];
          if (!v.lines.empty() && v.lines[0] != li) refuse("two planes through one corner of the outline of the prism (not yet)");
          if (v.lines.empty()) v.lines.push_back(li);
          if (at0) pc.start[(size_t)li] = (signed char)r.rise; else pc.endRise.push_back({li, r.rise});
          continue;
        }
        Cross c; c.piece = (int)pi; c.line = li; c.r = r; c.g = g;
        for (int it = 0; it < 200 && c.r.lo != c.r.hi && (c.r.hi - c.r.lo) > Q::fromDouble(std::ldexp(1.0, -46)); ++it) refine(c.g, c.r);
        crosses.push_back(std::move(c));
      }
    }
  }
  // the position b x - a y of a crossing along a line, as an enclosure
  void along(const Line& l, const Cross& c, Q& lo, Q& hi) const {
    const Piece& pc = P.pieces[(size_t)c.piece]; Poly num; for (size_t i = 0; i < pc.X.size(); ++i) num.push_back(l.b * pc.X[i] - l.a * pc.Y[i]);
    if (c.r.lo == c.r.hi) { lo = hi = evalB(num, c.r.lo) / evalB(pc.W, c.r.lo); return; }
    const Poly n2 = restrictB(num, c.r.lo, c.r.hi), w2 = restrictB(pc.W, c.r.lo, c.r.hi);
    Q nlo = n2[0], nhi = n2[0], wlo = w2[0], whi = w2[0];
    for (const Q& x : n2) { if (x < nlo) nlo = x; if (x > nhi) nhi = x; } for (const Q& x : w2) { if (x < wlo) wlo = x; if (x > whi) whi = x; }
    lo = nlo.sign() >= 0 ? nlo / whi : nlo / wlo; hi = nhi.sign() >= 0 ? nhi / wlo : nhi / whi;
  }
  struct Ent { Q lo, hi; int vert, cross; int q = -1; int px = -1; };
  template <class F> void sortApart(std::vector<Ent>& es, F again, const char* why) {
    for (int round = 0;; ++round) {
      std::sort(es.begin(), es.end(), [](const Ent& x, const Ent& y) { return x.lo < y.lo; });
      bool apart = true;
      for (size_t i = 0; i + 1 < es.size(); ++i) if (!(es[i].hi < es[i + 1].lo)) {
        apart = false; bool moved = false;
        for (Ent* e : {&es[i], &es[i + 1]}) {
          if (e->cross >= 0 && crosses[(size_t)e->cross].r.lo != crosses[(size_t)e->cross].r.hi) { for (int k = 0; k < 6; ++k) refine(crosses[(size_t)e->cross].g, crosses[(size_t)e->cross].r); again(*e); moved = true; }
          if (e->q >= 0 && qpts[(size_t)e->q].lo != qpts[(size_t)e->q].hi) { for (int k = 0; k < 6; ++k) refineQ(qpts[(size_t)e->q]); again(*e); moved = true; }
          if (e->px >= 0 && refinePX(pxs[(size_t)e->px], 6)) { again(*e); moved = true; }
        }
        if (!moved || round > 60) refuse(why);
      }
      if (apart) return;
    }
  }
  // a line that touches a circle: refused (throws)
  void cleanOfCircles(int li) const { for (const Line& c : lines) if (c.circ && meets(c, lines[(size_t)li]) == 0) refuse("a plane of the other solid touches the cylinder (not yet)"); }
  // The vertices of circle ci in their order round it. The order is counted from a ray out of the centre on which no
  // vertex lies and at whose end on the circle the signs of all lines and circles are known: K + M sqrt(R), exact.
  void orderRound(int ci) {
    static const int RAYS[12][2] = {{1, 0}, {0, 1}, {-1, 0}, {0, -1}, {1, 1}, {-1, 1}, {-1, -1}, {1, -1}, {2, 1}, {-1, 2}, {-2, -1}, {1, -2}};
    Line& c = lines[(size_t)ci]; std::string last;
    for (int k = 0; k < 12; ++k) {
      const int rx = RAYS[k][0], ry = RAYS[k][1]; const Q qx((long long)rx), qy((long long)ry), R = c.r2 / (P.a1a1 * qx * qx + P.a2a2 * qy * qy);
      std::vector<signed char> st(lines.size(), 0); bool ok = true;
      for (size_t lj = 0; lj < lines.size() && ok; ++lj) {
        if ((int)lj == ci) continue; const Line& m = lines[lj]; int s;
        if (!m.circ) s = signRoot(m.a * c.cx + m.b * c.cy - m.c, m.a * qx + m.b * qy, R);
        else { const Q ex = c.cx - m.cx, ey = c.cy - m.cy; s = signRoot(m.r2 - P.a1a1 * ex * ex - P.a2a2 * ey * ey - c.r2, Q(-2) * (P.a1a1 * ex * qx + P.a2a2 * ey * qy), R); }
        if (s == 0) ok = false; st[lj] = (signed char)s;
      }
      if (!ok) continue;
      std::vector<Ent> es;
      auto place = [&](Ent& e) { Q x0, x1, y0, y1; boxOf(verts[(size_t)e.vert], x0, x1, y0, y1); if (!roundOf(c, rx, ry, x0, x1, y0, y1, e.lo, e.hi)) throw BoolError("unsupported", "prism: a vertex on the ray"); };
      try {
        for (size_t vi = 0; vi < verts.size(); ++vi) { const Vert& v = verts[vi]; if (std::find(v.lines.begin(), v.lines.end(), ci) == v.lines.end()) continue;
          if (v.kind != 1 && v.kind != 3) broken("a rational vertex on a circle");
          Ent e; e.vert = (int)vi; e.cross = v.kind == 1 ? v.cross : -1; e.q = v.kind == 3 ? v.q : -1; place(e); es.push_back(e); }
        sortApart(es, place, "three surfaces meet in one point of the cylinder - a plane, a wall of the prism or another cylinder passes where one of them crosses it (not yet)");
      } catch (const BoolError& e) {
        // (another ray only where this one is in the way: a vertex on it, or one whose box does not come off it)
        if (e.stage != "unsupported") throw; last = e.what(); bool ray = last.find("on the ray") != std::string::npos;
        for (const Ent& x : es) if (x.lo.sign() == 0 && x.hi == Q(4)) ray = true;
        if (!ray) throw; continue; }
      c.vs.clear(); for (const Ent& e : es) c.vs.push_back(e.vert);
      c.ray = k; c.startSig = st; return;
    }
    if (last.empty()) refuse("no place found to start the way round the cylinder (not yet)");
    throw BoolError("unsupported", last);
  }
  static int halfOf(const Q& dx, const Q& dy) { return dy.sign() > 0 || (dy.sign() == 0 && dx.sign() > 0) ? 0 : 1; }

  // The pieces of several prisms as one set. (1) Where a corner of another prism lies strictly inside a piece, the
  // piece is cut there (a rational point of a curve has a rational parameter: Imp), and each of its walls is cut with
  // it. (2) Pieces of different prisms that are one curve - the same control points, forward or backward, but for one
  // positive factor - are one piece with the walls of both. (3) The corners of all, and what hangs together.
  void unify() {
    std::map<std::pair<Q, Q>, unsigned, PLessQ> own;
    auto endOf = [](const Piece& pc, bool last) { const size_t i = last ? pc.X.size() - 1 : 0; return std::make_pair(pc.X[i] / pc.W[i], pc.Y[i] / pc.W[i]); };
    for (const Piece& pc : P.pieces) { own[endOf(pc, false)] |= pc.owners; own[endOf(pc, true)] |= pc.owners; }
    const std::vector<Wall> orig = P.walls; std::vector<Piece> ps;
    for (Piece& pc : P.pieces) {
      Q lo[2], hi[2]; partBox(Part{pc.X, pc.Y, pc.W}, lo, hi); Imp I; bool haveI = false; std::vector<Q> us;
      for (const auto& c : own) {
        if (!(c.second & ~pc.owners)) continue;
        const Q& x = c.first.first; const Q& y = c.first.second; if (x < lo[0] || x > hi[0] || y < lo[1] || y > hi[1]) continue;
        if (!haveI) { I = impOf(pc); haveI = true; }
        Q u; const int on = paramOn(pc, I, x, y, u);
        if (on == 2) refuse("a corner of the one prism on a straight wall of the other that is written as a curve of a higher degree (not yet)");
        if (on == 1) us.push_back(u);
      }
      if (us.empty()) { ps.push_back(std::move(pc)); continue; }
      std::sort(us.begin(), us.end(), [](const Q& a, const Q& b) { return a < b; });
      Piece rest = pc; Q done(0); double prev = 0;
      for (size_t k = 0; k <= us.size(); ++k) {
        Piece part = rest;
        if (k < us.size()) {
          if (k > 0 && us[k] == us[k - 1]) broken("two corners at one place of a wall");
          const Q c = (us[k] - done) / (Q(1) - done); Piece R = rest;
          splitB(rest.X, c, part.X, R.X); splitB(rest.Y, c, part.Y, R.Y); splitB(rest.W, c, part.W, R.W); rest = R; done = us[k];
        }
        part.dX.clear(); part.dY.clear(); part.dW.clear();
        for (size_t i = 0; i < part.X.size(); ++i) { part.dX.push_back(part.X[i].toDouble()); part.dY.push_back(part.Y[i].toDouble()); part.dW.push_back(part.W[i].toDouble()); }
        const double sa = prev, sb = k < us.size() ? us[k].toDouble() : 1.0; prev = sb; std::map<int, int> re;
        for (int& w : part.slabWall) if (w >= 0) {
          auto it = re.find(w);
          if (it == re.end()) { Wall x = orig[(size_t)w]; const double a0 = x.sA, a1 = x.sB; x.sA = a0 + sa * (a1 - a0); x.sB = a0 + sb * (a1 - a0); int nw = w; if (k == 0) P.walls[(size_t)w] = x; else { nw = (int)P.walls.size(); P.walls.push_back(x); } it = re.emplace(w, nw).first; }
          w = it->second;
        }
        ps.push_back(std::move(part));
      }
    }
    std::vector<Piece> out;
    for (Piece& pc : ps) {
      int found = -1; bool back = false; const size_t n = pc.X.size();
      for (size_t q = 0; q < out.size() && found < 0; ++q) {
        const Piece& o = out[q]; if ((o.owners & pc.owners) || o.X.size() != n) continue;
        for (int dir = 0; dir < 2 && found < 0; ++dir) {
          const Q f = o.W[0] / pc.W[dir ? n - 1 : 0]; bool same = true;
          for (size_t i = 0; i < n && same; ++i) { const size_t j = dir ? n - 1 - i : i; if (o.X[i] != f * pc.X[j] || o.Y[i] != f * pc.Y[j] || o.W[i] != f * pc.W[j]) same = false; }
          if (same) { found = (int)q; back = dir != 0; }
        }
      }
      if (found < 0) { out.push_back(std::move(pc)); continue; }
      Piece& o = out[(size_t)found]; std::set<int> turned;
      for (size_t sl = 0; sl < pc.slabWall.size(); ++sl) { const int w = pc.slabWall[sl]; if (w < 0) continue;
        if (o.slabWall[sl] >= 0) broken("two walls of one step on one piece");
        o.slabWall[sl] = w;
        if (back && turned.insert(w).second) { Wall& wl = P.walls[(size_t)w]; wl.left = !wl.left; std::swap(wl.sA, wl.sB); } }
      o.owners |= pc.owners;
    }
    P.pieces = std::move(out); P.corners.clear(); P.comps = 0;
    std::map<std::pair<Q, Q>, int, PLessQ> at;
    auto corner = [&](const std::pair<Q, Q>& c) { auto it = at.find(c); if (it == at.end()) { it = at.emplace(c, (int)P.corners.size()).first; P.corners.push_back(c); } return it->second; };
    for (Piece& pc : P.pieces) pc.v0 = corner(endOf(pc, false));
    for (Piece& pc : P.pieces) pc.v1 = corner(endOf(pc, true));
    std::vector<int> uf(P.corners.size()); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
    std::function<int(int)> find = [&](int x) { while (uf[(size_t)x] != x) x = uf[(size_t)x] = uf[(size_t)uf[(size_t)x]]; return x; };
    for (const Piece& pc : P.pieces) uf[(size_t)find(pc.v0)] = find(pc.v1);
    std::map<int, int> id; for (Piece& pc : P.pieces) { const int r = find(pc.v0); auto it = id.find(r); if (it == id.end()) it = id.emplace(r, P.comps++).first; pc.comp = it->second; }
  }
  // Two pieces on one curve (the equation of the one vanishes along the other): they must not have a part in common.
  void sameCurve(size_t a, size_t b) {
    for (int t = 0; t < 2; ++t) {
      const size_t x = t ? b : a, y = t ? a : b; const Piece& px = P.pieces[x];
      for (const Q& sv : {Q(0), halfQ(), Q(1)}) { const Q w = evalB(px.W, sv), X = evalB(px.X, sv) / w, Y = evalB(px.Y, sv) / w; Q u;
        if (paramOn(P.pieces[y], imp(y), X, Y, u) != 0) refuse("walls of the two prisms run along each other for a part, or along one curve that is written in two ways (not yet)"); }
    }
  }
  // The crossings of host with guest: the roots of the equation of the guest's curve along the host, strictly inside
  // the host, where the guest's parameter is inside the guest. (A root at an end of the host is a corner: no crossing
  // of the insides - the corner is a vertex of its own, and what touches there is told apart by the arms round it.)
  void crossPair(size_t h, size_t gi) {
    const Imp G = imp(gi); ensureZ(P.pieces[h]); const Piece& H = P.pieces[h]; const int d = G.d;
    Poly g; std::vector<std::vector<Poly>> A; std::vector<int> all, no0, no1;
    if (d == 1) g = formOn(G.L, H);
    else {
      A.assign((size_t)d, std::vector<Poly>((size_t)d)); for (int i = 0; i < d; ++i) for (int j = 0; j < d; ++j) A[(size_t)i][(size_t)j] = formOn(G.M[(size_t)i][(size_t)j], H);
      for (int i = 0; i < d; ++i) { all.push_back(i); if (i != 0) no0.push_back(i); if (i != 1) no1.push_back(i); }
      g = detB(A, all, all);
    }
    { bool zero = true; for (const Q& x : g) if (x.sign() != 0) zero = false; if (zero) { sameCurve(h, gi); return; } }
    for (;;) {  // (without its roots at the two ends, of any order)
      const size_t n = g.size() - 1; if (n == 0) return;
      if (g[0].sign() == 0) { Poly c(n); for (size_t k = 1; k <= n; ++k) c[k - 1] = g[k] * Q((long long)n) / Q((long long)k); g = c; continue; }
      if (g[n].sign() == 0) { Poly c(n); for (size_t k = 0; k < n; ++k) c[k] = g[k] * Q((long long)n) / Q((long long)(n - k)); g = c; continue; }
      break;
    }
    std::vector<Root> rs;
    try { isolate(g, Q(0), Q(1), false, false, 0, rs); }
    catch (const BoolError& e) { if (e.stage != "unsupported") throw; refuse("a wall of the one prism touches a wall of the other, or crosses it twice too close to tell apart (not yet)"); }
    if (rs.empty()) return;
    Poly N, D;
    if (d == 1) { N = formOn(G.Nl, H); D = formOn(G.Dl, H); }
    else { D = detB(A, no0, no0); N = detB(A, no1, no0); for (Q& x : N) x = Q(0) - x; }
    const Q fine = Q::fromDouble(std::ldexp(1.0, -46));
    for (const Root& r : rs) {
      PX x; x.host = (int)h; x.guest = (int)gi; x.r = r; x.g = g; x.N = N; x.D = D; int on = 0;
      for (int guard = 0;; ++guard) {
        on = uOf(x); if (on) break;
        if (x.r.lo == x.r.hi || guard > 400) refuse("a wall of the one prism passes through the end of a wall of the other where the two do not end together, or too close to it to tell (not yet)");
        refine(x.g, x.r);
      }
      if (on < 0) continue;
      for (int it = 0; it < 400 && x.r.lo != x.r.hi && ((x.uhi - x.ulo) > fine || (x.r.hi - x.r.lo) > fine); ++it) refinePX(x, 1);
      x.rise = riseOf(x);
      pxs.push_back(std::move(x));
    }
  }
  void curveCrossings() {
    const size_t n = P.pieces.size(); using Box = std::array<Q, 4>;
    auto boxOfPart = [](const Part& p) { Q lo[2], hi[2]; partBox(p, lo, hi); return Box{lo[0], lo[1], hi[0], hi[1]}; };
    auto apart = [](const Box& a, const Box& b) { return a[2] < b[0] || b[2] < a[0] || a[3] < b[1] || b[3] < a[1]; };
    std::vector<Box> box(n); for (size_t i = 0; i < n; ++i) box[i] = boxOfPart(Part{P.pieces[i].X, P.pieces[i].Y, P.pieces[i].W});
    std::vector<std::vector<Box>> sub(n);
    auto quarters = [&](size_t i) -> const std::vector<Box>& {
      if (sub[i].empty()) {
        auto halves = [](const Part& p, Part& l, Part& r) { splitB(p.X, halfQ(), l.X, r.X); splitB(p.Y, halfQ(), l.Y, r.Y); splitB(p.W, halfQ(), l.W, r.W); };
        const Part p{P.pieces[i].X, P.pieces[i].Y, P.pieces[i].W}; Part l, r, q[4]; halves(p, l, r); halves(l, q[0], q[1]); halves(r, q[2], q[3]);
        for (const Part& x : q) sub[i].push_back(boxOfPart(x));
      }
      return sub[i];
    };
    for (size_t i = 0; i < n; ++i) for (size_t j = i + 1; j < n; ++j) {
      if ((P.pieces[i].owners & P.pieces[j].owners) || apart(box[i], box[j])) continue;
      { const std::vector<Box>& qi = quarters(i); const std::vector<Box>& qj = quarters(j); bool any = false; for (const Box& a : qi) for (const Box& b : qj) if (!apart(a, b)) any = true; if (!any) continue; }
      const bool ui = imp(i).usable, uj = imp(j).usable; const int di = imp(i).d, dj = imp(j).d;
      if (!ui && !uj) refuse("walls of the two prisms near each other, neither with an equation of its own degree (straight walls written as curves of a higher degree, or degrees above 5: not yet)");
      const bool guestI = ui && (!uj || di < dj);
      crossPair(guestI ? j : i, guestI ? i : j);
    }
  }

  void arrange() {
    if (bodies.size() > 1) unify();
    // the corners
    for (const auto& c : P.corners) { Vert v; v.kind = 0; v.rat = true; v.qx = c.first; v.qy = c.second; v.x = v.qx.toDouble(); v.y = v.qy.toDouble(); verts.push_back(v); }  // (the corner i is the vertex i)
    for (size_t li = 0; li < lines.size(); ++li) cut((int)li, false);
    // every loop of the outline must be crossed by a line (so that every cell has one boundary): lines of no meaning are added
    for (int guard = 0;; ++guard) {
      std::vector<char> crossed((size_t)P.comps, 0);
      for (const Cross& c : crosses) if (!lines[(size_t)c.line].circ) crossed[(size_t)P.pieces[(size_t)c.piece].comp] = 1;  // (by a line: a circle does not tie the loop to the frame)
      for (const Piece& pc : P.pieces) if (!verts[(size_t)pc.v0].lines.empty() || !verts[(size_t)pc.v1].lines.empty()) crossed[(size_t)pc.comp] = 1;
      int lp = -1; for (int i = 0; i < P.comps; ++i) if (!crossed[(size_t)i]) { lp = i; break; }
      if (lp < 0) break;
      if (guard > 4 * P.comps + 8) broken("no line found that crosses a loop of the outline");
      bool done = false; int tries = 0;
      for (size_t pi = 0; pi < P.pieces.size() && !done; ++pi) {
        const Piece& pc = P.pieces[pi]; if (pc.comp != lp) continue;
        for (const Q& s : {Q(BigInt(1), BigInt(2)), Q(BigInt(1), BigInt(3)), Q(BigInt(3), BigInt(5))}) for (int axis = 0; axis < 2 && !done; ++axis) {
          if (++tries > 24) break;
          const Q w = evalB(pc.W, s), x = evalB(pc.X, s) / w, y = evalB(pc.Y, s) / w;
          const double e = 1e-3, tx = evalD(pc.dX, 0.5 + e) / evalD(pc.dW, 0.5 + e) - evalD(pc.dX, 0.5 - e) / evalD(pc.dW, 0.5 - e), ty = evalD(pc.dY, 0.5 + e) / evalD(pc.dW, 0.5 + e) - evalD(pc.dY, 0.5 - e) / evalD(pc.dW, 0.5 - e);
          const bool vertical = (std::fabs(tx) > std::fabs(ty)) == (axis == 0);  // (first the line across the curve)
          const size_t n0 = lines.size(), c0 = crosses.size();
          const auto lo = vertical ? addLine(Q(1), Q(0), x) : addLine(Q(0), Q(1), y);
          if ((size_t)lo.first != n0) continue;  // (a line that is there already did not cross the loop)
          try { cut(lo.first, true); cleanOfCircles(lo.first); done = true; } catch (const BoolError& ex) { if (ex.stage != "unsupported") throw; crosses.resize(c0); lines.pop_back(); for (Piece& q : P.pieces) q.start.resize(n0); }
        }
      }
      if (!done) refuse("no line found that crosses a loop of the outline cleanly");
    }
    // every circle must be crossed by a line as well: a line of no meaning through its centre (not along the chart's
    // axes: what a part has in a row or mirrored is found there)
    for (size_t ci = 0; ci < lines.size(); ++ci) {
      if (!lines[ci].circ) continue;
      for (size_t li = 0; li < lines.size(); ++li) if (!lines[li].circ && !lines[li].frame && meets(lines[ci], lines[li]) == 0) refuse("a plane of the other solid touches the cylinder (not yet)");
      bool crossed = false; for (size_t li = 0; li < lines.size() && !crossed; ++li) if (!lines[li].circ && !lines[li].frame && meets(lines[ci], lines[li]) > 0) crossed = true;
      if (crossed) continue;
      static const int DIRS[6][2] = {{7, 3}, {-3, 7}, {5, -2}, {2, 5}, {1, 0}, {0, 1}}; bool done = false;
      // (through the centre first; then beside it - the centre may be a corner of the outline, or on another line)
      static const double OFF[5] = {0, 0.375, -0.3125, 0.6875, -0.5625};
      const double rx = std::sqrt(lines[ci].r2.toDouble() / P.a1a1.toDouble()), ry = std::sqrt(lines[ci].r2.toDouble() / P.a2a2.toDouble());
      for (int o = 0; o < 5 && !done; ++o) for (int k = 0; k < 6 && !done; ++k) {
        const Q a((long long)-DIRS[k][1]), b((long long)DIRS[k][0]); const size_t n0 = lines.size(), c0 = crosses.size();
        const Q px = lines[ci].cx + Q::fromDouble(OFF[o] * rx * 0.5), py = lines[ci].cy + Q::fromDouble(OFF[o] * ry * 0.5);
        const auto lo = addLine(a, b, a * px + b * py); if ((size_t)lo.first != n0) continue;
        if (meets(lines[ci], lines[n0]) <= 0) { lines.pop_back(); for (Piece& q : P.pieces) q.start.resize(n0); continue; }  // (exact: the line must cross this circle)
        try { cut(lo.first, true); cleanOfCircles(lo.first); done = true; } catch (const BoolError& ex) { if (ex.stage != "unsupported") throw; crosses.resize(c0); lines.pop_back(); for (Piece& q : P.pieces) q.start.resize(n0); }
      }
      if (!done) refuse("no line found that crosses the cylinder cleanly");
    }

    // where walls of two prisms cross
    if (bodies.size() > 1) curveCrossings();
    // the crossings along every piece (a crossing of two pieces: -2 - its number)
    for (size_t pi = 0; pi < P.pieces.size(); ++pi) {
      std::vector<Ent> es; for (size_t ci = 0; ci < crosses.size(); ++ci) if (crosses[ci].piece == (int)pi) es.push_back(Ent{crosses[ci].r.lo, crosses[ci].r.hi, -1, (int)ci});
      for (size_t xi = 0; xi < pxs.size(); ++xi) { const PX& x = pxs[xi]; if (x.host == (int)pi) { Ent e{x.r.lo, x.r.hi, -1, -1}; e.px = (int)xi; es.push_back(e); } else if (x.guest == (int)pi) { Ent e{x.ulo, x.uhi, -1, -1}; e.px = (int)xi; es.push_back(e); } }
      sortApart(es, [&](Ent& e) { if (e.cross >= 0) { e.lo = crosses[(size_t)e.cross].r.lo; e.hi = crosses[(size_t)e.cross].r.hi; return; } const PX& x = pxs[(size_t)e.px]; if (x.host == (int)pi) { e.lo = x.r.lo; e.hi = x.r.hi; } else { e.lo = x.ulo; e.hi = x.uhi; } },
                pxs.empty() ? "two planes cross a wall of the prism in one point (an edge of the other solid ends on the wall: not yet)" : "two planes, or a plane and a wall of another prism, or walls of two other prisms cross a wall of a prism in one point (not yet)");
      for (const Ent& e : es) P.pieces[pi].cuts.push_back(e.cross >= 0 ? e.cross : -2 - e.px);
    }
    for (size_t ci = 0; ci < crosses.size(); ++ci) {
      Cross& c = crosses[ci]; const Piece& pc = P.pieces[(size_t)c.piece]; const double s = 0.5 * (c.r.lo.toDouble() + c.r.hi.toDouble()), w = evalD(pc.dW, s);
      Vert v; v.kind = 1; v.x = evalD(pc.dX, s) / w; v.y = evalD(pc.dY, s) / w; v.lines.push_back(c.line); v.cross = (int)ci; v.rise = c.r.rise; c.vert = (int)verts.size(); verts.push_back(v);
    }
    for (size_t xi = 0; xi < pxs.size(); ++xi) {
      PX& x = pxs[xi]; const Piece& pc = P.pieces[(size_t)x.host]; const double s = 0.5 * (x.r.lo.toDouble() + x.r.hi.toDouble()), w = evalD(pc.dW, s);
      Vert v; v.kind = 4; v.x = evalD(pc.dX, s) / w; v.y = evalD(pc.dY, s) / w; v.px = (int)xi; v.rise = x.rise; x.vert = (int)verts.size(); verts.push_back(v);
    }
    // where lines meet (in the frame)
    { std::map<std::pair<Q, Q>, int, PLessQ>& at = ratAt;
      for (size_t i = 0; i < lines.size(); ++i) for (size_t j = i + 1; j < lines.size(); ++j) {
        const Line& l = lines[i]; const Line& m = lines[j]; if (l.circ || m.circ) continue; const Q det = l.a * m.b - m.a * l.b; if (det.sign() == 0) continue;
        const Q x = (l.c * m.b - m.c * l.b) / det, y = (l.a * m.c - m.a * l.c) / det; if (!inFrame(x, y)) continue;
        auto it = at.find({x, y});
        if (it == at.end()) { Vert v; v.kind = 2; v.rat = true; v.qx = x; v.qy = y; v.x = x.toDouble(); v.y = y.toDouble(); it = at.emplace(std::make_pair(x, y), (int)verts.size()).first; verts.push_back(v); }
        Vert& v = verts[(size_t)it->second];
        for (int li : {(int)i, (int)j}) if (std::find(v.lines.begin(), v.lines.end(), li) == v.lines.end()) v.lines.push_back(li);
      }
      for (const Vert& v : verts) if (v.kind == 0 && at.count({v.qx, v.qy})) refuse("two planes through one corner of the outline of the prism (not yet)");
    }
    // where a circle is crossed by a line, and by another circle (on the line through their two common points)
    for (size_t ci = 0; ci < lines.size(); ++ci) {
      if (!lines[ci].circ) continue;
      for (const Vert& v : verts) if (v.rat && valueAt(lines[ci], v.qx, v.qy).sign() == 0) refuse("an edge of the other solid along the walls, or a corner of the outline of the prism, lies on the cylinder (not yet)");
      auto add = [&](int other, const Q& px, const Q& py, const Q& dx, const Q& dy) {
        int ids[2]; if (!crossCircle(lines[ci], px, py, dx, dy, ids)) return;
        for (int id : ids) { const QPt& p = qpts[(size_t)id]; const double u = 0.5 * (p.lo.toDouble() + p.hi.toDouble());
          Vert v; v.kind = 3; v.x = p.px.toDouble() + u * p.dx.toDouble(); v.y = p.py.toDouble() + u * p.dy.toDouble(); v.lines = {other, (int)ci}; v.q = id; verts.push_back(v); }
      };
      for (size_t li = 0; li < lines.size(); ++li) {
        const Line& l = lines[li]; if (l.frame) continue; Q px, py, dx, dy;
        if (!l.circ) { lineForm(l, px, py, dx, dy); if (meets(lines[ci], px, py, dx, dy) == 0) refuse("a plane of the other solid touches the cylinder (not yet)"); add((int)li, px, py, dx, dy); continue; }
        if (li <= ci) continue;
        // (the two circles' values differ by a polynomial of degree one: their common points lie on its line)
        const Line& c = lines[ci]; Line rl; rl.a = Q(2) * P.a1a1 * (l.cx - c.cx); rl.b = Q(2) * P.a2a2 * (l.cy - c.cy); rl.c = P.a1a1 * (l.cx * l.cx - c.cx * c.cx) + P.a2a2 * (l.cy * l.cy - c.cy * c.cy) - l.r2 + c.r2;
        if (rl.a.sign() == 0 && rl.b.sign() == 0) continue;  // (one centre: no common point)
        lineForm(rl, px, py, dx, dy); if (meets(c, px, py, dx, dy) == 0) refuse("two cylinders touch (not yet)"); add((int)li, px, py, dx, dy);
      }
    }
    // the vertices along every line, and round every circle
    for (size_t li = 0; li < lines.size(); ++li) {
      Line& l = lines[li]; if (l.circ) { orderRound((int)li); if (l.vs.size() < 2) broken("a circle that nothing crosses"); continue; }
      std::vector<Ent> es; const Q nn = l.a * l.a + l.b * l.b;
      auto place = [&](Ent& e) { if (e.cross >= 0) { along(l, crosses[(size_t)e.cross], e.lo, e.hi); return; } const QPt& p = qpts[(size_t)e.q]; e.lo = p.lo * nn; e.hi = p.hi * nn; };
      for (size_t vi = 0; vi < verts.size(); ++vi) { const Vert& v = verts[vi];
        if (std::find(v.lines.begin(), v.lines.end(), (int)li) == v.lines.end()) continue;
        if (v.kind == 1 || v.kind == 3) { Ent e; e.vert = (int)vi; e.cross = v.kind == 1 ? v.cross : -1; e.q = v.kind == 3 ? v.q : -1; place(e); es.push_back(e); }
        else { const Q u = l.b * v.qx - l.a * v.qy; es.push_back(Ent{u, u, (int)vi, -1}); } }
      sortApart(es, place, "a wall of the prism passes through an edge of the other solid, the outline of the prism meets itself, or a wall or a cylinder passes where a plane crosses a cylinder (not yet)");
      for (const Ent& e : es) l.vs.push_back(e.vert);
      if (l.vs.size() < 2) broken("a line that does not cross the frame");
    }
    // the edges, with the signs of all lines on them; the arms around every vertex
    struct Arm { int h, kind, line, pc; };  // kind 0: forward along the outline (piece pc), 1: backward, 2: along a line, 3: against it
    std::vector<std::vector<Arm>> arms(verts.size());
    const size_t NL = lines.size();
    for (size_t pi = 0; pi < P.pieces.size(); ++pi) {
      Piece& pc = P.pieces[pi]; std::vector<signed char> cur = pc.start; cur.resize(NL, 0);
      for (size_t li = 0; li < NL; ++li) if (cur[li] == 0) broken("the side of a line at the start of a piece is not known");
      int from = pc.v0; double s0 = 0;
      for (size_t k = 0; k <= pc.cuts.size(); ++k) {
        const bool last = k == pc.cuts.size(); const Cross* c = last || pc.cuts[k] < 0 ? nullptr : &crosses[(size_t)pc.cuts[k]]; const PX* x = last || pc.cuts[k] >= 0 ? nullptr : &pxs[(size_t)(-2 - pc.cuts[k])];
        Edge e; e.kind = 0; e.carrier = (int)pi; e.idx = (int)k; e.v0 = from; e.v1 = last ? pc.v1 : c ? c->vert : x->vert; e.s0 = s0; e.sig = cur;
        e.s1 = last ? 1.0 : c ? 0.5 * (c->r.lo.toDouble() + c->r.hi.toDouble()) : x->host == (int)pi ? 0.5 * (x->r.lo.toDouble() + x->r.hi.toDouble()) : 0.5 * (x->ulo.toDouble() + x->uhi.toDouble());
        const int id = (int)edges.size(); edges.push_back(e); pc.edges.push_back(id);
        arms[(size_t)e.v0].push_back(Arm{2 * id, 0, -1, (int)pi}); arms[(size_t)e.v1].push_back(Arm{2 * id + 1, 1, -1, (int)pi});
        if (x) { from = x->vert; s0 = e.s1; }
        else if (!last) { if (cur[(size_t)c->line] != -c->r.rise) broken("the sides of a line along a piece do not alternate"); cur[(size_t)c->line] = (signed char)c->r.rise; from = c->vert; s0 = e.s1; }
        else { for (const auto& er : pc.endRise) if (cur[(size_t)er.first] != -er.second) broken("the side of a line at the end of a piece"); }
      }
    }
    // (through a crossing of two of the lines and circles: the sign of the other changes; what it is afterwards is
    // kept at the vertex - the two ways through it must agree - and puts its four arms in order)
    auto through = [&](int vi, int on, std::vector<signed char>& cur) {
      Vert& v = verts[(size_t)vi]; const int other = v.lines[0] == on ? v.lines[1] : v.lines[0];
      cur[(size_t)other] = (signed char)-cur[(size_t)other]; if (cur[(size_t)other] == 0) broken("the side of a circle at a crossing is not known");
      const int rise = on == v.lines[1] ? cur[(size_t)other] : -cur[(size_t)other];
      if (v.rise != 0 && v.rise != rise) broken("the two ways through a crossing with a circle do not agree");
      v.rise = rise;
    };
    for (size_t li = 0; li < NL; ++li) {
      Line& l = lines[li];
      if (l.circ) {
        const size_t n = l.vs.size(); std::vector<signed char> cur = l.startSig; std::vector<std::vector<signed char>> sigs(n); sigs[n - 1] = cur;  // (the edge into the first vertex holds the end of the ray)
        for (size_t k = 0; k < n; ++k) {
          const Vert& v = verts[(size_t)l.vs[k]];
          if (v.kind == 3) through(l.vs[k], (int)li, cur); else if (v.kind != 1) broken("a vertex of another kind on a circle");
          if (k + 1 < n) sigs[k] = cur; else if (cur != l.startSig) broken("the sides round a circle do not come back");
        }
        const double PI2 = 2 * std::acos(-1.0), sx = std::sqrt(P.a1a1.toDouble()), sy = std::sqrt(P.a2a2.toDouble()), x0 = l.cx.toDouble(), y0 = l.cy.toDouble();
        std::vector<double> th(n), sweep(n); double total = 0;
        for (size_t k = 0; k < n; ++k) { const Vert& v = verts[(size_t)l.vs[k]]; th[k] = std::atan2((v.y - y0) * sy, (v.x - x0) * sx); }
        for (size_t k = 0; k < n; ++k) { double d = std::fmod(th[(k + 1) % n] - th[k], PI2); if (d < 0) d += PI2; sweep[k] = d; total += d; }
        // (two vertices that the doubles cannot tell apart: the sliver between them is not a whole turn)
        if (total > 1.5 * PI2) for (size_t k = 0; k < n; ++k) if (sweep[k] > PI2 - 1e-6) { total -= sweep[k]; sweep[k] = 0; }
        if (!(std::fabs(total - PI2) < 1e-6)) refuse("two crossings of the cylinder too close to tell apart in the coordinates of the result");
        for (size_t k = 0; k < n; ++k) {
          Edge e; e.kind = 2; e.carrier = (int)li; e.idx = (int)k; e.v0 = l.vs[k]; e.v1 = l.vs[(k + 1) % n]; e.s0 = th[k]; e.s1 = th[k] + sweep[k]; e.sig = sigs[k];
          const int id = (int)edges.size(); edges.push_back(e); l.es.push_back(id);
          arms[(size_t)e.v0].push_back(Arm{2 * id, 2, (int)li, -1}); arms[(size_t)e.v1].push_back(Arm{2 * id + 1, 3, (int)li, -1});
        }
        continue;
      }
      const Vert& first = verts[(size_t)l.vs[0]]; if (!first.rat) broken("a line that starts at a crossing");
      std::vector<signed char> cur(NL, 0); std::vector<signed char> deriv(NL, 0);
      for (size_t lj = 0; lj < NL; ++lj) { if (lj == li) continue; const Line& m = lines[lj];
        if (m.circ) { cur[lj] = (signed char)valueAt(m, first.qx, first.qy).sign(); if (cur[lj] == 0) broken("a line starts on a circle"); continue; }
        deriv[lj] = (signed char)(m.a * l.b - m.b * l.a).sign(); const int s = (m.a * first.qx + m.b * first.qy - m.c).sign(); cur[lj] = (signed char)(s != 0 ? s : deriv[lj]); if (cur[lj] == 0) broken("two lines that are one"); }
      for (size_t k = 0; k + 1 < l.vs.size(); ++k) {
        const Vert& v = verts[(size_t)l.vs[k]];
        if (k > 0) { if (v.kind == 2) for (int lj : v.lines) if (lj != (int)li) cur[(size_t)lj] = deriv[(size_t)lj]; if (v.kind == 3) through(l.vs[k], (int)li, cur); }
        else if (v.kind != 2) broken("a line that starts at the outline");
        Edge e; e.kind = 1; e.carrier = (int)li; e.idx = (int)k; e.v0 = l.vs[k]; e.v1 = l.vs[k + 1]; e.sig = cur;
        const int id = (int)edges.size(); edges.push_back(e); l.es.push_back(id);
        arms[(size_t)e.v0].push_back(Arm{2 * id, 2, (int)li, -1}); arms[(size_t)e.v1].push_back(Arm{2 * id + 1, 3, (int)li, -1});
      }

    }
    for (size_t vi = 0; vi < verts.size(); ++vi) {
      Vert& v = verts[vi]; std::vector<Arm>& as = arms[vi];
      auto find = [&](int kind) { for (const Arm& a : as) if (a.kind == kind) return a.h; return -1; };
      if (v.kind == 1) {
        const int F = find(0), B = find(1); if (F < 0 || B < 0) broken("a vertex of the outline without its two pieces");
        const int Lp = find(2), Lm = find(3); if (Lp < 0 || Lm < 0 || as.size() != 4) broken("a crossing without its four arms");
        v.arms = {Lp, v.rise > 0 ? F : B, Lm, v.rise > 0 ? B : F};
      } else if (v.kind == 3) {
        auto arm = [&](int kind, int line) { for (const Arm& a : as) if (a.kind == kind && a.line == line) return a.h; return -1; };
        const int Ap = arm(2, v.lines[0]), Am = arm(3, v.lines[0]), Bp = arm(2, v.lines[1]), Bm = arm(3, v.lines[1]);
        if (Ap < 0 || Am < 0 || Bp < 0 || Bm < 0 || as.size() != 4 || v.rise == 0) broken("a crossing with a circle without its four arms");
        v.arms = {Ap, v.rise > 0 ? Bp : Bm, Am, v.rise > 0 ? Bm : Bp};
      } else if (v.kind == 4) {
        // (the guest in the place of a line: the host goes on to its left where rise > 0)
        const PX& x = pxs[(size_t)v.px]; auto arm = [&](int kind, int pc) { for (const Arm& a : as) if (a.kind == kind && a.pc == pc) return a.h; return -1; };
        const int Gp = arm(0, x.guest), Gm = arm(1, x.guest), Hp = arm(0, x.host), Hm = arm(1, x.host);
        if (Gp < 0 || Gm < 0 || Hp < 0 || Hm < 0 || as.size() != 4 || x.rise == 0) broken("a crossing of two walls without its four arms");
        v.arms = {Gp, x.rise > 0 ? Hp : Hm, Gm, x.rise > 0 ? Hm : Hp};
      } else if (v.kind == 0 && as.size() == 2) {
        v.arms = {as[0].h, as[1].h};
      } else {
        // A rational point - lines meet, or a corner of the outline with a line through it, or with the walls of
        // more than one step: the arms in the order of their directions (of a line; of a piece, where it leaves the
        // corner: its first two control points). Two arms in one direction cannot be put in order: refused.
        if (as.size() < 2) broken("a vertex with one arm");
        std::vector<std::pair<Q, Q>> dir(as.size()); std::vector<size_t> ix(as.size());
        for (size_t i = 0; i < as.size(); ++i) {
          const Arm& a = as[i]; ix[i] = i;
          if (a.kind >= 2) { const Line& l = lines[(size_t)a.line]; dir[i] = a.kind == 2 ? std::make_pair(l.b, Q(0) - l.a) : std::make_pair(Q(0) - l.b, l.a); continue; }
          const Piece& pc = P.pieces[(size_t)edges[(size_t)(a.h / 2)].carrier]; const size_t n = pc.X.size(), i0 = a.kind == 0 ? 0 : n - 1, i1 = a.kind == 0 ? 1 : n - 2;
          dir[i] = {pc.X[i1] / pc.W[i1] - pc.X[i0] / pc.W[i0], pc.Y[i1] / pc.W[i1] - pc.Y[i0] / pc.W[i0]};
          if (dir[i].first.sign() == 0 && dir[i].second.sign() == 0) refuse("a wall of the prism leaves a corner without a direction (not yet)");
        }
        std::sort(ix.begin(), ix.end(), [&](size_t p, size_t q) {
          const int hp = halfOf(dir[p].first, dir[p].second), hq = halfOf(dir[q].first, dir[q].second); if (hp != hq) return hp < hq;
          return (dir[p].first * dir[q].second - dir[p].second * dir[q].first).sign() > 0; });
        // Two walls of different prisms that leave the corner in one direction (a wall that goes on straight where the
        // other prism's turns away from it): the one is to the left of the other if its control points are on the left of
        // the line of that direction and the other's are on that line or on its right - then the two do not cross
        // near the corner, and nowhere else but in the crossings found. +1: arm q to the left of arm p; 0: not known.
        auto sideOf = [&](size_t p, size_t q) {
          if (as[p].kind >= 2 || as[q].kind >= 2) return 0;
          const Piece& A = P.pieces[(size_t)as[p].pc]; const Piece& B = P.pieces[(size_t)as[q].pc]; if (A.owners & B.owners) return 0;
          auto count = [&](const Piece& C, int& pos, int& neg) { pos = neg = 0; for (size_t i = 0; i < C.X.size(); ++i) { const int sg = (dir[p].first * (C.Y[i] - v.qy * C.W[i]) - dir[p].second * (C.X[i] - v.qx * C.W[i])).sign(); if (sg > 0) ++pos; else if (sg < 0) ++neg; } };
          int ap, an, bp, bn; count(A, ap, an); count(B, bp, bn);
          if (ap == 0 && bn == 0 && (an > 0 || bp > 0)) return 1;   // (A on the line or on its right, B on it or on its left, not both on it)
          if (an == 0 && bp == 0 && (ap > 0 || bn > 0)) return -1;
          return 0;
        };
        for (size_t i = 0; i < ix.size(); ++i) {
          const size_t j = (i + 1) % ix.size(); const std::pair<Q, Q>& p = dir[ix[i]]; const std::pair<Q, Q>& q = dir[ix[j]];
          if ((p.first * q.second - p.second * q.first).sign() == 0 && (p.first * q.first + p.second * q.second).sign() > 0) {
            const std::pair<Q, Q>& r = dir[ix[(i + 2) % ix.size()]];
            const bool three = ix.size() > 2 && (q.first * r.second - q.second * r.first).sign() == 0 && (q.first * r.first + q.second * r.second).sign() > 0;
            const int sd = three || j == 0 ? 0 : sideOf(ix[i], ix[j]);
            if (sd == 0) refuse("at a corner of the outline of the prism a plane touches a wall, or the walls of two steps part in one direction (not yet)");
            if (sd < 0) std::swap(ix[i], ix[j]);
          }
        }
        for (size_t i : ix) v.arms.push_back(as[i].h);
      }
    }
    // the cells: the half-edges around each (the cell on the left)
    const size_t NH = 2 * edges.size(); nextH.assign(NH, -1); cellOf.assign(NH, -1);
    std::vector<int> pos(NH, -1);
    for (const Vert& v : verts) for (size_t j = 0; j < v.arms.size(); ++j) pos[(size_t)v.arms[j]] = (int)j;
    for (size_t h = 0; h < NH; ++h) { const Edge& e = edges[h / 2]; const Vert& v = verts[(size_t)(h % 2 ? e.v0 : e.v1)]; const int j = pos[h ^ 1]; if (j < 0) broken("a half-edge that is no arm of its end"); nextH[h] = v.arms[((size_t)j + v.arms.size() - 1) % v.arms.size()]; }
    auto label = [&](size_t h, Cell& c) {
      const Edge& e = edges[h / 2]; c.sig = e.sig; c.sig.resize(NL, 0);
      if (e.kind != 0) c.sig[(size_t)e.carrier] = (signed char)(h % 2 == 0 ? 1 : -1);
      c.outside = false; for (size_t li = 0; li < NL; ++li) if (lines[li].frame && c.sig[li] != lines[li].inside) c.outside = true;
    };
    for (size_t h0 = 0; h0 < NH; ++h0) {
      if (cellOf[h0] >= 0) continue;
      Cell c; label(h0, c); const int id = (int)cells.size(); size_t guard = 0;
      for (size_t h = h0; cellOf[h] < 0; h = (size_t)nextH[h]) {
        cellOf[h] = id; c.hs.push_back((int)h); if (++guard > NH) broken("a cell that does not close");
        Cell d; label(h, d);
        if (!c.outside && (d.outside || d.sig != c.sig)) broken("the edges around a cell do not agree about where it lies");
      }
      if ((size_t)nextH[(size_t)c.hs.back()] != h0) broken("a cell that does not close");
      cells.push_back(std::move(c));
    }
    // In which steps a cell lies inside the outline: in none outside the frame; across a piece, in the steps that have
    // a wall on it, the other way. Every way round must agree, and the solid must be on the side every wall says.
    { const size_t NS = (size_t)nslabs; std::vector<char> seen(cells.size(), 0); std::vector<int> stack;
      for (size_t c = 0; c < cells.size(); ++c) { cells[c].in.assign(NS, 0); if (cells[c].outside) { seen[c] = 1; stack.push_back((int)c); } }
      while (!stack.empty()) {
        const int c = stack.back(); stack.pop_back();
        for (int h : cells[(size_t)c].hs) {
          const Edge& e = edges[(size_t)(h / 2)]; const int d = cellOf[(size_t)(h ^ 1)]; std::vector<char> in = cells[(size_t)c].in;
          if (e.kind == 0) for (size_t s = 0; s < NS; ++s) if (P.pieces[(size_t)e.carrier].slabWall[s] >= 0) in[s] ^= 1;
          if (seen[(size_t)d]) { if (in != cells[(size_t)d].in) broken("the steps of the prism over a cell: two ways round do not agree (the outline meets itself?)"); continue; }
          seen[(size_t)d] = 1; cells[(size_t)d].in = std::move(in); stack.push_back(d);
        }
      }
      for (size_t c = 0; c < cells.size(); ++c) if (!seen[c]) broken("a cell that is not reached from outside");
      for (size_t ei = 0; ei < edges.size(); ++ei) { const Edge& e = edges[ei]; if (e.kind != 0) continue;
        for (size_t s = 0; s < NS; ++s) { const int w = P.pieces[(size_t)e.carrier].slabWall[s]; if (w < 0) continue;
          if ((cells[(size_t)cellOf[2 * ei]].in[s] != 0) != P.walls[(size_t)w].left || cells[(size_t)cellOf[2 * ei + 1]].in[s] == cells[(size_t)cellOf[2 * ei]].in[s]) broken("a wall of the prism with the solid on its other side (the outline meets itself?)"); } }
    }
    // the order of the graphs in every cell
    for (Cell& c : cells) {
      if (c.outside) continue;
      for (size_t g = 0; g < graphs.size(); ++g) c.ord.push_back((int)g);
      std::sort(c.ord.begin(), c.ord.end(), [&](int g, int h) { const Rel& r = rel[(size_t)g][(size_t)h]; return (r.line >= 0 ? r.orient * c.sig[(size_t)r.line] : r.cst) < 0; });
    }
  }

  // For the solids that are not convex: which cells lie under (or over) which of their faces. Outside the frame none;
  // across an edge of the arrangement that is a part of an edge of a face (seen in the chart's plane), that face
  // changes. Every way round must agree.
  void coverCells() {
    cover.assign(cells.size(), std::vector<char>((size_t)ncover, 0)); if (!ncover) return;
    std::vector<std::vector<int>> toggles(edges.size());
    for (const ETool& et : etools) for (size_t fi = 0; fi < et.faces.size(); ++fi) for (const Seg& sg : et.faces[fi].segs) {
      const Line& l = lines[(size_t)sg.line];
      const auto ip = ratAt.find({sg.px, sg.py}), iq = ratAt.find({sg.qx, sg.qy});
      if (ip == ratAt.end() || iq == ratAt.end()) refuse("a vertex of the other solid inside a straight edge, or on a corner of the outline of the prism (not yet)");
      const auto kp = std::find(l.vs.begin(), l.vs.end(), ip->second), kq = std::find(l.vs.begin(), l.vs.end(), iq->second);
      if (kp == l.vs.end() || kq == l.vs.end()) broken("an end of an edge of the other solid is not on its line");
      const size_t a = (size_t)(std::min(kp, kq) - l.vs.begin()), b = (size_t)(std::max(kp, kq) - l.vs.begin());
      for (size_t k = a; k < b; ++k) toggles[(size_t)l.es[k]].push_back(et.base + (int)fi);
    }
    std::vector<char> seen(cells.size(), 0); std::vector<int> stack;
    for (size_t c = 0; c < cells.size(); ++c) if (cells[c].outside) { seen[c] = 1; stack.push_back((int)c); }
    while (!stack.empty()) {
      const int c = stack.back(); stack.pop_back();
      for (int h : cells[(size_t)c].hs) {
        const int d = cellOf[(size_t)(h ^ 1)]; std::vector<char> cv = cover[(size_t)c]; for (int f : toggles[(size_t)(h / 2)]) cv[(size_t)f] ^= 1;
        if (seen[(size_t)d]) { if (cv != cover[(size_t)d]) broken("the faces of the other solid over a cell: two ways round do not agree"); continue; }
        seen[(size_t)d] = 1; cover[(size_t)d] = std::move(cv); stack.push_back(d);
      }
    }
    for (size_t c = 0; c < cells.size(); ++c) if (!seen[c]) broken("a cell that is not reached from outside");
  }

  // ---- one result from the arrangement. inP of a gap, and bit i of the mask: inside solid i; the result: f(inP, mask)
  using Formula = std::function<bool(bool, unsigned)>;
  std::vector<char> solidOf(size_t ci, const Formula& f) const {
    const Cell& c = cells[ci];
    const size_t G = graphs.size(); std::vector<char> s(G + 1, 0); if (c.outside) return s;
    std::vector<int> rank(G); for (size_t k = 0; k < G; ++k) rank[(size_t)c.ord[k]] = (int)k;
    std::vector<char> inSides(etools.size(), 1);
    for (size_t ti = 0; ti < etools.size(); ++ti) {
      const ETool& et = etools[ti];
      for (const Side& sd : et.sides) if (sd.orient * c.sig[(size_t)sd.line] <= 0) inSides[ti] = 0;
      if (!et.convex) { int n = 0; for (size_t fi = 0; fi < et.faces.size(); ++fi) if (cover[ci][(size_t)et.base + fi]) ++n; if (n % 2) broken("an odd number of faces of the other solid over a cell (the solid is not closed?)"); }
    }
    for (size_t k = 0; k <= G; ++k) {  // gap k: above ord[k - 1], below ord[k]
      bool inP = false; for (size_t s = 0; s + 1 < P.lev.size(); ++s) if ((int)k > rank[s] && (int)k <= rank[s + 1]) inP = c.in[s] != 0;  // (the step this gap is in)
      unsigned mask = 0;
      for (size_t ti = 0; ti < etools.size(); ++ti) {
        const ETool& et = etools[ti]; bool inC;
        if (et.body >= 0) { inC = false; const Body& bd = bodies[(size_t)et.body]; for (size_t s = 0; s + 1 < bd.lev.size(); ++s) if ((int)k > rank[(size_t)bd.lev[s]] && (int)k <= rank[(size_t)bd.lev[s + 1]]) inC = c.in[(size_t)bd.slab0 + s] != 0; }
        else if (et.convex) { inC = inSides[ti] != 0; for (const Bound& b : et.bounds) if (b.upper ? (int)k > rank[(size_t)b.graph] : (int)k <= rank[(size_t)b.graph]) inC = false; }
        else { int n = 0; for (size_t fi = 0; fi < et.faces.size(); ++fi) if (cover[ci][(size_t)et.base + fi] && rank[(size_t)et.faces[fi].graph] >= (int)k) ++n; inC = n % 2 != 0; }
        if (inC) mask |= 1u << ti;
      }
      s[k] = f(inP, mask);
    }
    if (s[0] || s[G]) broken("a result without an end");
    return s;
  }
  int repV(int v, int g) const { int r = g; for (int h = 0; h < g; ++h) { const int l = rel[(size_t)g][(size_t)h].line; if (l >= 0 && std::find(verts[(size_t)v].lines.begin(), verts[(size_t)v].lines.end(), l) != verts[(size_t)v].lines.end()) { r = h; break; } } return r; }
  int repE(int e, int g) const { if (edges[(size_t)e].kind != 1) return g; for (int h = 0; h < g; ++h) if (rel[(size_t)g][(size_t)h].line == edges[(size_t)e].carrier) return h; return g; }
  double height(int g, double x, double y) const { const Graph& gr = graphs[(size_t)g]; return gr.d0 + gr.d1 * x + gr.d2 * y; }

  MixedSolid emit(const Formula& f) const {
    const size_t G = graphs.size();
    std::vector<std::vector<char>> sol(cells.size()); for (size_t c = 0; c < cells.size(); ++c) sol[c] = solidOf(c, f);
    // the edges of the tiles: over an edge of the arrangement on a graph (kind 0), or upright over a vertex (kind 1)
    struct E3 { int kind, e2, g, g2, x0, x1; std::vector<std::pair<int, int>> uses; bool inner = false; };
    std::vector<E3> e3s; std::map<std::array<int, 4>, int> e3id; std::map<std::pair<int, int>, int> x3id; std::vector<std::pair<int, int>> x3s;
    auto x3 = [&](int v, int g) { const int r = repV(v, g); auto it = x3id.find({v, r}); if (it == x3id.end()) { it = x3id.emplace(std::make_pair(v, r), (int)x3s.size()).first; x3s.push_back({v, r}); } return it->second; };
    auto flat = [&](int e, int g) { const int r = repE(e, g); auto it = e3id.find({0, e, r, 0}); if (it == e3id.end()) { it = e3id.emplace(std::array<int, 4>{0, e, r, 0}, (int)e3s.size()).first; e3s.push_back(E3{0, e, r, r, x3(edges[(size_t)e].v0, r), x3(edges[(size_t)e].v1, r), {}}); } return it->second; };
    auto upright = [&](int v, int glo, int ghi) { const int a = repV(v, glo), b = repV(v, ghi); auto it = e3id.find({1, v, a, b}); if (it == e3id.end()) { it = e3id.emplace(std::array<int, 4>{1, v, a, b}, (int)e3s.size()).first; e3s.push_back(E3{1, v, a, b, x3(v, a), x3(v, b), {}}); } return it->second; };
    struct DE { int e3; bool fwd; int h; int at; };  // h: the half-edge (floors); at: 0 / 1 the end of the tile's edge an upright edge stands on
    struct Tile { int kind, carrier, e2, cell, glo, ghi; bool flag; std::vector<DE> cyc; };  // kind 0: floor on graph `carrier` (flag: the solid is below); 1: on the wall (the patch) `carrier`; 2: wall on a plane along the walls; 3: wall on the cylinder of circle `carrier` (1, 2, 3: e2 the edge of the arrangement, flag: the solid is on the left)
    std::vector<Tile> tiles;
    for (size_t ci = 0; ci < cells.size(); ++ci) {
      const Cell& c = cells[ci]; if (c.outside) continue;
      for (size_t k = 0; k < G; ++k) {
        if (sol[ci][k] == sol[ci][k + 1]) continue;
        Tile t; t.kind = 0; t.carrier = c.ord[k]; t.e2 = -1; t.cell = (int)ci; t.glo = t.ghi = c.ord[k]; t.flag = sol[ci][k] != 0;
        for (int h : c.hs) t.cyc.push_back(DE{flat(h / 2, c.ord[k]), h % 2 == 0, h, 0});
        if (!t.flag) { std::reverse(t.cyc.begin(), t.cyc.end()); for (DE& d : t.cyc) d.fwd = !d.fwd; }
        tiles.push_back(std::move(t));
      }
    }
    for (size_t ei = 0; ei < edges.size(); ++ei) {
      const Edge& e = edges[ei]; const int cl = cellOf[2 * ei], cr = cellOf[2 * ei + 1];
      if (cells[(size_t)cl].outside || cells[(size_t)cr].outside) continue;
      if (e.kind == 1 && !lines[(size_t)e.carrier].wall) continue;
      if (cells[(size_t)cl].ord != cells[(size_t)cr].ord) broken("the graphs change their order across a wall");
      const std::vector<int>& ord = cells[(size_t)cl].ord;
      std::vector<int> rankL(G, 0); for (size_t k = 0; k < G; ++k) rankL[(size_t)ord[k]] = (int)k;
      for (size_t k = 1; k < G; ++k) {
        if (sol[(size_t)cl][k] == sol[(size_t)cr][k]) continue;
        Tile t; t.kind = e.kind == 0 ? 1 : e.kind == 1 ? 2 : 3; t.carrier = e.carrier; t.e2 = (int)ei; t.cell = -1; t.glo = ord[k - 1]; t.ghi = ord[k]; t.flag = sol[(size_t)cl][k] != 0;
        if (e.kind == 0) {  // (a wall tile is on the wall of the step this gap is in)
          // (of the first prism that has one there: where walls of two prisms stand on one piece they are one surface)
          int w = -1; for (const Body& bd : bodies) { for (size_t s = 0; s + 1 < bd.lev.size(); ++s) if ((int)k > rankL[(size_t)bd.lev[s]] && (int)k <= rankL[(size_t)bd.lev[s + 1]]) w = P.pieces[(size_t)e.carrier].slabWall[(size_t)bd.slab0 + s]; if (w >= 0) break; }
          if (w < 0) broken("the result changes across a piece of the outline where no wall stands");
          t.carrier = w;
        }
        t.cyc.push_back(DE{flat((int)ei, t.glo), true, -1, 0});
        if (repV(e.v1, t.glo) != repV(e.v1, t.ghi)) t.cyc.push_back(DE{upright(e.v1, t.glo, t.ghi), true, -1, 1});
        t.cyc.push_back(DE{flat((int)ei, t.ghi), false, -1, 0});
        if (repV(e.v0, t.glo) != repV(e.v0, t.ghi)) t.cyc.push_back(DE{upright(e.v0, t.glo, t.ghi), false, -1, 0});
        if (!t.flag) { std::reverse(t.cyc.begin(), t.cyc.end()); for (DE& d : t.cyc) d.fwd = !d.fwd; }
        tiles.push_back(std::move(t));
      }
    }
    MixedSolid out; if (tiles.empty()) return out;
    for (size_t ti = 0; ti < tiles.size(); ++ti) for (size_t i = 0; i < tiles[ti].cyc.size(); ++i) e3s[(size_t)tiles[ti].cyc[i].e3].uses.push_back({(int)ti, (int)i});
    // tiles of one surface that meet along an edge where nothing else ends: one face
    std::vector<int> uf(tiles.size()); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
    std::function<int(int)> find = [&](int x) { while (uf[(size_t)x] != x) x = uf[(size_t)x] = uf[(size_t)uf[(size_t)x]]; return x; };
    for (E3& e : e3s) {
      if (e.uses.empty()) continue;
      if (e.uses.size() % 2) broken("an edge of the result with an odd number of faces");
      if (e.uses.size() != 2) refuse("the result touches itself along an edge (not yet)");
      const Tile& a = tiles[(size_t)e.uses[0].first]; const Tile& b = tiles[(size_t)e.uses[1].first];
      if (a.cyc[(size_t)e.uses[0].second].fwd == b.cyc[(size_t)e.uses[1].second].fwd) broken("two tiles run one edge the same way");
      if (a.kind != b.kind || a.carrier != b.carrier || a.flag != b.flag) continue;
      if (e.kind == 1 && verts[(size_t)e.e2].kind == 0 && a.kind == 1) continue;  // (the ruling at a corner of the outline stays an edge, also of a wall that closes on itself; not in a plane along the walls, where the corner is one of another step)
      e.inner = true; uf[(size_t)find(e.uses[0].first)] = find(e.uses[1].first);
    }
    // the loops of the faces
    struct Loop { std::vector<std::pair<int, int>> des; };  // (tile, index in its cycle)
    std::map<int, std::vector<Loop>> faceLoops; std::vector<std::vector<char>> done(tiles.size());
    for (size_t ti = 0; ti < tiles.size(); ++ti) done[ti].assign(tiles[ti].cyc.size(), 0);
    for (size_t ti = 0; ti < tiles.size(); ++ti) for (size_t i0 = 0; i0 < tiles[ti].cyc.size(); ++i0) {
      if (done[ti][i0] || e3s[(size_t)tiles[ti].cyc[i0].e3].inner) continue;
      Loop lp; int t = (int)ti, i = (int)i0; size_t guard = 0;
      while (!done[(size_t)t][(size_t)i]) {
        done[(size_t)t][(size_t)i] = 1; lp.des.push_back({t, i});
        i = (i + 1) % (int)tiles[(size_t)t].cyc.size();
        while (e3s[(size_t)tiles[(size_t)t].cyc[(size_t)i].e3].inner) {
          const E3& e = e3s[(size_t)tiles[(size_t)t].cyc[(size_t)i].e3]; const auto o = e.uses[0].first == t && e.uses[0].second == i ? e.uses[1] : e.uses[0];
          t = o.first; i = (o.second + 1) % (int)tiles[(size_t)t].cyc.size(); if (++guard > 8 * e3s.size() + 64) broken("a loop of a face that does not close");
        }
      }
      if (t != (int)ti || i != (int)i0) broken("a loop of a face that does not close");
      faceLoops[find((int)ti)].push_back(std::move(lp));
    }
    // the edges of the result: runs of tile edges through vertices where only two of them meet, on one curve
    auto deOf = [&](const std::pair<int, int>& d) -> const DE& { return tiles[(size_t)d.first].cyc[(size_t)d.second]; };
    std::vector<std::vector<int>> atX(x3s.size());
    for (size_t ei = 0; ei < e3s.size(); ++ei) if (!e3s[ei].uses.empty() && !e3s[ei].inner) { atX[(size_t)e3s[ei].x0].push_back((int)ei); atX[(size_t)e3s[ei].x1].push_back((int)ei); }
    auto curveOf = [&](const E3& e) { return e.kind == 1 ? std::array<int, 3>{-1, e.e2, 0} : std::array<int, 3>{edges[(size_t)e.e2].kind, edges[(size_t)e.e2].carrier, e.g}; };
    std::vector<char> through(x3s.size(), 0);
    for (size_t x = 0; x < x3s.size(); ++x) through[x] = atX[x].size() == 2 && atX[x][0] != atX[x][1] && curveOf(e3s[(size_t)atX[x][0]]) == curveOf(e3s[(size_t)atX[x][1]]);
    // (a run is found from the loops: consecutive tile edges of a loop joined in a vertex of that kind)
    std::vector<int> vertOf(x3s.size(), -1);
    auto vertex = [&](int x) {
      if (vertOf[(size_t)x] >= 0) return vertOf[(size_t)x];
      const Vert& v = verts[(size_t)x3s[(size_t)x].first]; MVertex mv; mv.boxed = true; P.point(v.x, v.y, height(x3s[(size_t)x].second, v.x, v.y), mv.p); for (int k = 0; k < 3; ++k) mv.c[k] = AlgReal(Q::fromDouble(mv.p[k]));
      out.verts.push_back(mv); return vertOf[(size_t)x] = (int)out.verts.size() - 1;
    };
    // the points of a tile edge, from its x0 to its x1: in space, and (s, t) on the patch of piece `piece` at parameter sAt (upright) or along its own edge
    const double TURN = 2 * std::acos(-1.0);
    // (an arc of a circle: an even number of spans, at least 8 - the volume for the checks is extrapolated from every
    // point and every second point, which is only good for evenly spaced points with nothing left over)
    auto segs = [&](const E3& e) { if (e.kind == 1 || edges[(size_t)e.e2].kind == 1) return 2; const Edge& ed = edges[(size_t)e.e2];
      if (ed.kind == 2) return std::max(8, 2 * std::min(128, (int)std::ceil(128 * (ed.s1 - ed.s0) / TURN)));
      return std::max(2, std::min(256, (int)std::ceil(256 * (ed.s1 - ed.s0)))); };
    auto pointsOf = [&](const E3& e, std::vector<std::array<double, 3>>& X, std::vector<std::array<double, 2>>* st, const Tile* tl, int at) {
      const int n = segs(e); const Wall* pc = tl && tl->kind == 1 ? &P.walls[(size_t)tl->carrier] : nullptr; const double ta = pc ? pc->ta : 0, tb = pc ? pc->tb : 1;
      auto put = [&](double s, double x, double y, double t) { std::array<double, 3> p; P.point(x, y, t, p.data()); X.push_back(p); if (st && pc) { const double tt = (t - ta) / (tb - ta); st->push_back({pc->sA + (pc->sB - pc->sA) * s, pc->flipT ? 1 - tt : tt}); } };
      if (e.kind == 1) {
        const Vert& v = verts[(size_t)e.e2]; const double t0 = height(e.g, v.x, v.y), t1 = height(e.g2, v.x, v.y);
        const double s = tl && tl->e2 >= 0 ? (at ? edges[(size_t)tl->e2].s1 : edges[(size_t)tl->e2].s0) : 0;
        for (int i = 0; i <= n; ++i) put(s, v.x, v.y, t0 + (t1 - t0) * i / n);
      } else if (edges[(size_t)e.e2].kind == 0) {
        const Edge& ed = edges[(size_t)e.e2]; const Piece& q = P.pieces[(size_t)ed.carrier];
        for (int i = 0; i <= n; ++i) { const double s = ed.s0 + (ed.s1 - ed.s0) * i / n, w = evalD(q.dW, s), x = evalD(q.dX, s) / w, y = evalD(q.dY, s) / w; put(s, x, y, height(e.g, x, y)); }
      } else if (edges[(size_t)e.e2].kind == 2) {
        const Edge& ed = edges[(size_t)e.e2]; const Line& c = lines[(size_t)ed.carrier]; const double rx = std::sqrt(c.r2.toDouble() / P.a1a1.toDouble()), ry = std::sqrt(c.r2.toDouble() / P.a2a2.toDouble()), x0 = c.cx.toDouble(), y0 = c.cy.toDouble();
        for (int i = 0; i <= n; ++i) { const double th = ed.s0 + (ed.s1 - ed.s0) * i / n, x = x0 + rx * std::cos(th), y = y0 + ry * std::sin(th); put(0, x, y, height(e.g, x, y)); }
      } else {
        const Vert& a = verts[(size_t)edges[(size_t)e.e2].v0]; const Vert& b = verts[(size_t)edges[(size_t)e.e2].v1];
        for (int i = 0; i <= n; ++i) { const double x = a.x + (b.x - a.x) * i / n, y = a.y + (b.y - a.y) * i / n; put(0, x, y, height(e.g, x, y)); }
      }
    };
    struct Run { std::vector<std::pair<int, int>> des; int from, to; };  // in the direction of the loop
    std::map<std::array<int, 3>, int> arcOf;  // {first tile edge, last tile edge, how many} of the run in its stored direction -> arc
    std::map<std::pair<int, int>, int> patchOf;  // (the prism, its patch) -> the patch of the result
    // the cylinder of a circle, as a surface of the result; a whole circle on a graph as an edge without a vertex (the
    // conic of the graph's plane and the cylinder, exact)
    std::map<int, int> cylId; std::map<std::pair<int, int>, int> ringId;
    auto cylOf = [&](int carrier) { auto it = cylId.find(carrier); if (it == cylId.end()) { it = cylId.emplace(carrier, (int)out.cyls.size()).first; out.cyls.push_back(lines[(size_t)carrier].wallCy); } return it->second; };
    auto ringOf = [&](int carrier, int g) {
      auto it = ringId.find({carrier, g});
      if (it == ringId.end()) { const int cy = cylOf(carrier); const detail::PKey key = canonPlane(graphs[(size_t)g].pl);
        it = ringId.emplace(std::make_pair(carrier, g), (int)out.conics.size()).first; out.conics.push_back(planeCylinder(Plane{key.n, key.d}, out.cyls[(size_t)cy])); out.conicPlane.push_back(Plane{key.n, key.d}); out.conicCyl.push_back(cy); }
      return it->second; };
    for (auto& fl : faceLoops) {
      const Tile& t0 = tiles[(size_t)fl.first]; MFace f;
      if (t0.kind == 3) { f.planar = false; f.cyl = cylOf(t0.carrier); f.outward = t0.flag; }  // (the solid on the left of the circle: inside it - the face looks away from the axis)
      else if (t0.kind == 1) { const Wall& wl = P.walls[(size_t)t0.carrier]; auto it = patchOf.find({wl.src, wl.patch}); if (it == patchOf.end()) { it = patchOf.emplace(std::make_pair(wl.src, wl.patch), (int)out.patches.size()).first; out.patches.push_back(bodies[(size_t)wl.src].solid->patches[(size_t)wl.patch]); } f.planar = false; f.patch = it->second; f.outward = t0.flag == wl.left ? wl.outward : !wl.outward; }
      else if (t0.kind == 0) { const Plane& pl = graphs[(size_t)t0.carrier].pl; const bool same = (dot(pl.n, P.E).sign() > 0) == t0.flag; f.planar = true; f.pl = same ? pl : Plane{pl.n * Q(-1), Q(0) - pl.d}; }
      else { const Line& l = lines[(size_t)t0.carrier]; const Plane& pl = l.wallPl; const bool same = (t0.flag ? 1 : -1) * l.orientB > 0; f.planar = true; f.pl = same ? pl : Plane{pl.n * Q(-1), Q(0) - pl.d}; }
      // the outer loop first
      std::vector<Loop>& lps = fl.second;
      if (lps.size() > 1 && t0.kind != 3) {
        size_t outer = 0;
        if (t0.kind != 0) {
          std::vector<int> key(lps.size(), 1 << 30);
          for (size_t li = 0; li < lps.size(); ++li) for (const auto& d : lps[li].des) { const E3& e = e3s[(size_t)deOf(d).e3]; if (e.kind == 0) key[li] = std::min(key[li], edges[(size_t)e.e2].idx); }
          for (size_t li = 1; li < lps.size(); ++li) if (key[li] < key[outer]) outer = li;
          for (size_t li = 0; li < lps.size(); ++li) if (li != outer && key[li] == key[outer]) broken("two loops of a wall start at the same place");
        } else {
          // (the loop that looks at the part of the plane around the face which reaches the frame)
          std::vector<char> mine(cells.size(), 0), seen(cells.size(), 0); std::vector<int> stack;
          for (size_t ti = 0; ti < tiles.size(); ++ti) if (find((int)ti) == fl.first) mine[(size_t)tiles[ti].cell] = 1;
          for (size_t c = 0; c < cells.size(); ++c) if (cells[c].outside) { seen[c] = 1; stack.push_back((int)c); }
          while (!stack.empty()) { const int c = stack.back(); stack.pop_back(); for (int h : cells[(size_t)c].hs) { const int d = cellOf[(size_t)(h ^ 1)]; if (!seen[(size_t)d] && !mine[(size_t)d]) { seen[(size_t)d] = 1; stack.push_back(d); } } }
          int found = -1;
          for (size_t li = 0; li < lps.size(); ++li) { bool o = false; for (const auto& d : lps[li].des) if (seen[(size_t)cellOf[(size_t)(deOf(d).h ^ 1)]]) o = true; if (o) { if (found >= 0) broken("a face with two outer loops"); found = (int)li; } }
          if (found < 0) broken("a face without an outer loop"); outer = (size_t)found;
        }
        std::swap(lps[0], lps[outer]);
      }
      for (const Loop& lp : lps) {
        const size_t n = lp.des.size(); auto X0 = [&](size_t i) { const DE& d = deOf(lp.des[i % n]); const E3& e = e3s[(size_t)d.e3]; return d.fwd ? e.x0 : e.x1; };
        size_t start = n; for (size_t i = 0; i < n; ++i) if (!through[(size_t)X0(i)]) { start = i; break; }
        if (start == n) {
          // a whole circle of a cylinder on one graph: an edge without a vertex. Anything else that closes: refused.
          const E3& e0 = e3s[(size_t)deOf(lp.des[0]).e3]; bool ring = e0.kind == 0 && edges[(size_t)e0.e2].kind == 2;
          for (size_t i = 0; i < n && ring; ++i) { const E3& e = e3s[(size_t)deOf(lp.des[i]).e3]; if (e.kind != 0 || edges[(size_t)e.e2].kind != 2 || edges[(size_t)e.e2].carrier != edges[(size_t)e0.e2].carrier || e.g != e0.g || deOf(lp.des[i]).fwd != deOf(lp.des[0]).fwd) ring = false; }
          if (!ring) refuse("an edge of the result that closes on itself (not yet)");
          HalfEdge h; h.kind = EKind::Closed; h.conic = ringOf(edges[(size_t)e0.e2].carrier, e0.g);
          h.rev = deOf(lp.des[0]).fwd != (dot(out.conicPlane[(size_t)h.conic].n, P.E).sign() > 0);  // (counterclockwise in the chart is counterclockwise about E; the conic's own sense is about its plane's normal)
          f.loops.push_back({h}); continue;
        }
        std::vector<Run> runs;
        for (size_t k = 0; k < n; ++k) { const size_t i = (start + k) % n; if (k == 0 || !through[(size_t)X0(i)]) runs.push_back(Run{{}, X0(i), -1}); runs.back().des.push_back(lp.des[i]); runs.back().to = X0(i + 1); }
        std::vector<HalfEdge> loop;
        for (const Run& r : runs) {
          const int a = vertex(r.from), b = vertex(r.to); if (a == b) refuse("an edge of the result from a vertex to itself (not yet)");
          std::vector<std::pair<int, int>> des = r.des; if (a > b) std::reverse(des.begin(), des.end());  // (stored from the end with the smaller number)
          const std::array<int, 3> key{deOf(des.front()).e3, deOf(des.back()).e3, (int)des.size()};
          auto it = arcOf.find(key);
          std::vector<std::array<double, 3>> X; std::vector<std::array<double, 2>> st;
          for (const auto& d : des) {
            const DE& de = deOf(d); const E3& e = e3s[(size_t)de.e3]; std::vector<std::array<double, 3>> x1; std::vector<std::array<double, 2>> s1;
            pointsOf(e, x1, &s1, &tiles[(size_t)d.first], de.at);
            if (de.fwd != (a < b)) { std::reverse(x1.begin(), x1.end()); std::reverse(s1.begin(), s1.end()); }  // (the run in the loop's direction when a < b, else against it)
            if (!X.empty()) { X.pop_back(); if (!st.empty()) st.pop_back(); }
            X.insert(X.end(), x1.begin(), x1.end()); st.insert(st.end(), s1.begin(), s1.end());
          }
          if (it == arcOf.end()) {
            MixedSolid::ToricArc arc; arc.tor = -1; arc.pts = X;
            for (int k = 0; k < 3; ++k) { arc.pts.front()[k] = out.verts[(size_t)std::min(a, b)].p[k]; arc.pts.back()[k] = out.verts[(size_t)std::max(a, b)].p[k]; }
            MVertex mv; mv.boxed = true; for (int k = 0; k < 3; ++k) { mv.p[k] = arc.pts[arc.pts.size() / 2][(size_t)k]; mv.c[k] = AlgReal(Q::fromDouble(mv.p[k])); }
            out.verts.push_back(mv); arc.mid = (int)out.verts.size() - 1;
            it = arcOf.emplace(key, (int)out.torics.size()).first; out.torics.push_back(std::move(arc));
          }
          MixedSolid::ToricArc& arc = out.torics[(size_t)it->second];
          if (arc.pts.size() != X.size()) broken("the two faces along an edge sample it differently");
          HalfEdge h; h.kind = EKind::Toric; h.conic = it->second; h.from = a; h.to = b; h.mid = arc.mid; h.qsheet = 0;
          MixedSolid::SurfRef ref;
          if (f.planar) { ref.kind = 0; ref.pl = f.pl; }
          else if (f.cyl >= 0) { ref.kind = 1; ref.idx = f.cyl; }
          else { for (const MixedSolid::OnPatch& o : arc.onPatch) if (o.patch == f.patch) ++h.qsheet; ref.kind = 6; ref.idx = f.patch; if (st.size() != X.size()) broken("an edge of a wall without its parameters"); MixedSolid::OnPatch on; on.patch = f.patch; on.st = st; arc.onPatch.push_back(std::move(on)); }
          arc.through.push_back(ref); loop.push_back(h);
        }
        f.loops.push_back(std::move(loop));
      }
      out.faces.push_back(std::move(f));
    }
    const MTopo t = analyze(out);
    if (!t.closed || !t.manifold) throw BoolError("verify", "prism: the result is not closed (internal error)");
    return out;
  }
};

inline unsigned long long& solvedCount() { static unsigned long long n = 0; return n; }

// the formula: leaves 0 (the prism) and i + 1 (solid i), then -1 union, -2 intersection, -3 difference of the two before
inline bool evalCode(const std::vector<int>& code, bool inP, unsigned mask) {
  bool st[128]; int n = 0;
  for (int c : code) {
    if (c >= 0) st[n++] = c == 0 ? inP : ((mask >> (c - 1)) & 1u) != 0;
    else { const bool b = st[--n], a = st[--n]; st[n++] = c == -1 ? (a || b) : c == -2 ? (a && b) : (a && !b); }
  }
  return st[0];
}
// what a result looks like, to know it again: its vertices (their doubles), and its faces - the surface, the side, the loops and where their edges go
inline double markOf(const MixedSolid& m) { double s = 0; for (const MVertex& v : m.verts) s += v.p[0] + 2 * v.p[1] + 3 * v.p[2]; return s; }
inline unsigned long long shapeOf(const MixedSolid& m) {
  unsigned long long h = 1469598103934665603ULL; auto mix = [&](long long x) { h = (h ^ (unsigned long long)x) * 1099511628211ULL; };
  for (const MFace& f : m.faces) { mix(f.planar ? 1 : 2); mix(f.patch); mix(f.outward ? 1 : 0); if (f.planar) for (int k = 0; k < 3; ++k) mix(f.pl.n[k].sign()); mix((long long)f.loops.size());
    for (const auto& l : f.loops) { mix((long long)l.size()); for (const HalfEdge& e : l) { mix(e.from); mix(e.to); } } }
  return h;
}

}  // namespace prismbool_detail

// What a result of prismBoolean is made of: the prism (exact, as it was read), the solids with planar faces (exact),
// and the formula (prismbool_detail::evalCode). A later Boolean with the result is solved anew from these - nothing is
// asked of the result's own vertices, which are doubles. faces, verts, mark, shape: the result this was made for; a
// solid that carries the form but is not that result any more (its faces taken apart, moved or turned over by something
// else) is not taken.
struct PrismForm {
  std::shared_ptr<const MixedSolid> prism; std::vector<std::shared_ptr<const MixedSolid>> tools; std::vector<int> code;
  size_t faces = 0, verts = 0; double mark = 0; unsigned long long shape = 0;
};

// A op B where the two are made of one prism with free-form walls and solids with planar faces (convex or not): one of
// them the prism or a result of this function, the other a solid with planar faces, the same prism, or another result
// of this function from the same prism.
// false: the operands are not of these kinds (nothing is done). Refused positions: BoolError("unsupported").
// The result is checked: closed, every edge once each way, and its volume against the volumes of other results from
// the same arrangement (the part of the prism inside and the part outside add up to the prism; a union and the common
// part add up to the two solids; ...) - BoolError("verify") if not.
inline bool prismBoolean(const MixedSolid& A, const MixedSolid& B, Op op, MixedSolid& out) {
  using namespace prismbool_detail;
  // (a quick look first: this is asked of every Boolean)
  auto maybePrism = [](const MixedSolid& m) { if (m.patches.empty() || !m.cyls.empty() || !m.sphs.empty() || !m.cones.empty() || !m.tori.empty()) return false; int flat = 0; for (const MFace& f : m.faces) if (f.patch < 0) ++flat; return flat >= 2; };
  auto kindOf = [&](const MixedSolid& m) {  // 1: a prism, 2: a solid with planar faces, 3: a result that knows what it is made of
    if (m.prismForm) { const PrismForm& f = *m.prismForm; return f.prism && m.faces.size() == f.faces && m.verts.size() == f.verts && markOf(m) == f.mark && shapeOf(m) == f.shape ? 3 : 0; }
    return maybePrism(m) ? 1 : maybeTool(m) ? 2 : 0; };
  const int ka = kindOf(A), kb = kindOf(B);
  if (!ka || !kb || (ka == 2 && kb == 2)) return false;
  auto formOf = [](const MixedSolid& m, int k) { PrismForm f; if (k == 3) return *m.prismForm; const auto sp = std::make_shared<const MixedSolid>(m); if (k == 1) { f.prism = sp; f.code = {0}; } else { f.tools = {sp}; f.code = {1}; } return f; };
  const PrismForm fa = formOf(A, ka), fb = formOf(B, kb);
  // the two formulas as one. The prism of the first is the prism; another prism is one of the other solids (it is
  // taken where its walls are along the first one's - read below).
  PrismForm J; J.prism = fa.prism ? fa.prism : fb.prism; J.tools = fa.tools; J.code = fa.code; std::vector<int> codeB;
  for (int c : fb.code) {
    if (c < 0) { codeB.push_back(c); continue; }
    const std::shared_ptr<const MixedSolid>& t = c == 0 ? fb.prism : fb.tools[(size_t)c - 1];
    if (t == J.prism || sameSolid(*J.prism, *t)) { codeB.push_back(0); continue; }
    size_t i = 0;
    for (; i < J.tools.size(); ++i) if (J.tools[i] == t || sameSolid(*J.tools[i], *t)) break;
    if (i == J.tools.size()) J.tools.push_back(t);
    codeB.push_back((int)i + 1);
  }
  J.code.insert(J.code.end(), codeB.begin(), codeB.end()); J.code.push_back(op == Op::Union ? -1 : op == Op::Intersection ? -2 : -3);
  const size_t n = J.tools.size();
  Prism P; if (!readPrism(*J.prism, P)) return false;
  std::vector<Tool> tools(n);
  for (size_t i = 0; i < n; ++i) {
    if (!maybePrism(*J.tools[i])) { if (!readTool(*J.tools[i], tools[i])) return false; continue; }
    Tool& t = tools[i]; t.prism = true; t.convex = false; t.solid = J.tools[i].get(); t.PB = std::make_shared<Prism>();
    if (!readPrism(*J.tools[i], *t.PB, &P)) return false;  // (no prism, or its walls are not along the first one's: not here)
  }
  for (const Tool& t : tools) if (t.round && !isZero(cross(t.cy.a, P.E))) return false;  // (a cylinder across the walls: not here)
  if (n > 12 || J.code.size() > 100) refuse("more solids in one formula than this way takes (12)");
  const unsigned M = 1u << n;
  auto F = [&](bool inP, unsigned mask) { return evalCode(J.code, inP, mask); };
  // Does the result lie in the prism? Then only what reaches the prism matters: a convex solid with the whole prism
  // strictly beyond one of its planes is nowhere in the prism, one with the prism strictly inside all its planes
  // everywhere (cst: -1, +1).
  bool inPrism = true; for (unsigned m = 0; m < M; ++m) if (F(false, m)) inPrism = false;
  std::vector<int> cst(n, 0);
  if (inPrism) for (size_t i = 0; i < n; ++i) if (tools[i].convex) {
    bool allIn = true, away = false;
    for (const Plane& pl : tools[i].planes) { const int a = Engine::against(P, pl); if (a < 0) away = true; if (a <= 0) allIn = false; }
    cst[i] = away ? -1 : allIn && !tools[i].round ? 1 : 0;
  }
  auto holds = [&](unsigned m) { for (size_t i = 0; i < n; ++i) if (cst[i] && (((m >> i) & 1u) != 0) != (cst[i] > 0)) return false; return true; };
  // the result is one of the operands, or nothing
  auto same = [&](const std::vector<int>& code) { for (unsigned m = 0; m < M; ++m) { if (holds(m) && F(true, m) != evalCode(code, true, m)) return false; if (F(false, m) != evalCode(code, false, m)) return false; } return true; };
  if (same(fa.code)) { ++solvedCount(); out = A; return true; }
  if (same(codeB)) { ++solvedCount(); out = B; return true; }
  { bool any = false; for (unsigned m = 0; m < M; ++m) if ((holds(m) && F(true, m)) || F(false, m)) any = true;
    if (!any) { ++solvedCount(); out = MixedSolid(); return true; } }
  // the solids the result depends on
  std::vector<int> act;
  for (size_t i = 0; i < n; ++i) {
    if (cst[i]) continue;
    bool dep = false;
    for (unsigned m = 0; m < M && !dep; ++m) { if (holds(m) && F(true, m) != F(true, m ^ (1u << i))) dep = true; if (F(false, m) != F(false, m ^ (1u << i))) dep = true; }
    if (dep) act.push_back((int)i);
  }
  if (act.empty()) { ++solvedCount(); out = *J.prism; return true; }  // (what is left depends on the prism only, and is not nothing: the prism)
  if (act.size() > 30) refuse("more solids in one formula than this way takes");
  auto full = [&](unsigned m) { unsigned r = 0; for (size_t i = 0; i < n; ++i) if (cst[i] > 0) r |= 1u << i; for (size_t j = 0; j < act.size(); ++j) if ((m >> j) & 1u) r |= 1u << act[j]; return r; };
  stepsApart(P); for (int i : act) if (tools[(size_t)i].prism) stepsApart(*tools[(size_t)i].PB);
  Engine en(*J.prism); en.P = P;
  for (int i : act) {
    en.addTool(tools[(size_t)i], inPrism && !tools[(size_t)i].round);
    if (!inPrism || !tools[(size_t)i].convex) en.cverts.insert(en.cverts.end(), tools[(size_t)i].verts.begin(), tools[(size_t)i].verts.end());
  }
  en.setup(); en.frame(!en.cverts.empty()); en.arrange(); en.coverCells();
  const Engine::Formula fR = [&](bool p, unsigned m) { return F(p, full(m)); };
  MixedSolid R = en.emit(fR);
  const double vR = R.faces.empty() ? 0.0 : volume(R), vP = volume(*J.prism);
  // the check: other results from the same arrangement
  auto vol = [&](const Engine::Formula& f) { const MixedSolid x = en.emit(f); return x.faces.empty() ? 0.0 : volume(x); };
  auto check = [](double sum, double total, const char* what) {
    if (!(std::fabs(sum - total) <= 1e-7 * std::fabs(total))) { char buf[200]; std::snprintf(buf, sizeof buf, "prism: the volumes of the parts do not add up (%s): %.12g against %.12g (internal error)", what, sum, total); throw BoolError("verify", buf); } };
  auto toolParts = [&](size_t j) {  // the part of solid j in the prism and the part outside it add up to the solid (not for a pruned one)
    const double vT = volume(*J.tools[(size_t)act[j]]);
    check(vol([&](bool p, unsigned m) { return p && ((m >> j) & 1u) != 0; }) + vol([&](bool p, unsigned m) { return !p && ((m >> j) & 1u) != 0; }), vT, "the other solid: inside the prism + outside");
  };
  double total = vP;
  if (inPrism) {
    check(vR + vol([&](bool p, unsigned m) { return p && !F(p, full(m)); }), vP, "the part of the prism in the result + the rest of the prism");
    for (size_t j = 0; j < act.size(); ++j) if (!tools[(size_t)act[j]].convex || tools[(size_t)act[j]].round) toolParts(j);
  } else {
    bool isUnion = act.size() == 1, isRest = act.size() == 1;  // (one solid C: the union with the prism, or C without the prism - as before)
    if (act.size() == 1) for (unsigned m = 0; m < 2; ++m) for (int p = 0; p < 2; ++p) { const bool f = F(p != 0, full(m)); if (f != (p || m)) isUnion = false; if (f != (!p && m)) isRest = false; }
    if (isUnion || isRest) {
      const double vC = volume(*J.tools[(size_t)act[0]]); total = isUnion ? vP + vC : vC;
      check(vR + vol([](bool p, unsigned m) { return p && m != 0; }), total, isUnion ? "the union + the common part against the two solids" : "the solid without the prism + the common part against the solid");
      if (isUnion && tools[(size_t)act[0]].round) toolParts(0);
    } else {
      const double v1 = vol([&](bool p, unsigned m) { return p && F(p, full(m)); }), v2 = vol([&](bool p, unsigned m) { return p && !F(p, full(m)); }), v3 = vol([&](bool p, unsigned m) { return !p && F(p, full(m)); });
      check(v1 + v2, vP, "the part of the prism in the result + the rest of the prism");
      total = std::max(vP, std::fabs(vR)); check(v1 + v3, vR, "the result in the prism + the result outside it");
      for (size_t j = 0; j < act.size(); ++j) toolParts(j);
    }
  }
  if (!(vR >= -1e-9 * std::fabs(total))) throw BoolError("verify", "prism: a result with a negative volume (internal error)");
  if (!R.faces.empty()) { J.faces = R.faces.size(); J.verts = R.verts.size(); J.mark = markOf(R); J.shape = shapeOf(R); R.prismForm = std::make_shared<const PrismForm>(std::move(J)); }
  ++solvedCount(); out = std::move(R); return true;
}

}  // namespace geonel::exact
