// cad.hpp — the exact arrangement of real algebraic curves F_i(x, y) = 0 inside a rational window of a chart
// (a cylindrical algebraic decomposition). Second part of the generic engine (docs/GENERIC_ENGINE.md).
//
// It generalises the "walls and slabs" of the cylinder arrangement: walls are the x values of all vertices, between
// two walls no two curves meet and no curve turns back, so "the r-th arc of curve i from below" names one arc of the
// slab. What happens at a vertex is found by ONE procedure for every kind of point (crossing, tangency, cusp, node,
// isolated point, any number of curves): a small rational box around the vertex in which the curve has no other
// point above the vertex's x (certified), so the arcs that enter the box from the left are exactly the arcs that
// end in the vertex; they are counted on a rational vertical line, exactly.
//
// The caller supplies ALL vertices: every common zero of two curves, every zero of F = dF/dy = 0, every point of a
// curve on a vertical line that is itself a curve, and whatever other points must split the curves. What is missing
// shows up as a failed consistency check (an exception), never as a wrong arrangement that goes unnoticed.
#pragma once
#include "bipoly.hpp"
#include <algorithm>
#include <cstdlib>
#include <functional>
#include <map>
#include <numeric>
#include <set>

namespace geonel::exact {

// (for the tests and the measurements: how the arcs at the vertices were found - by their order on the wall, or by a box around the vertex)
struct CadStats { unsigned long long inOrder = 0, searched = 0; };
inline CadStats g_cad;
struct CadError : std::runtime_error { explicit CadError(const std::string& m) : std::runtime_error("arrangement: " + m) {} };

struct CadVertex { AlgReal x, y, xw; int id = -1;
  // the coordinates as doubles (computed once; good to ~1e-14, so values further apart than 1e-9 are ordered as their doubles are)
  mutable double dx_ = 0, dy_ = 0; mutable bool hasD_ = false;
  void doubles(double& a, double& b) const { if (!hasD_) { dx_ = x.toDouble(); dy_ = y.toDouble(); hasD_ = true; } a = dx_; b = dy_; }
  static int quick(double a, double b) { const double t = 1e-9 * (1 + std::fabs(a) + std::fabs(b)); return a < b - t ? -1 : a > b + t ? 1 : 0; }  // 0: too close to tell
  static int cmpX(const CadVertex& a, const CadVertex& b) { double ax, ay, bx, by; a.doubles(ax, ay); b.doubles(bx, by); const int q = quick(ax, bx); return q ? q : AlgReal::cmp(a.xw, b.xw); }
  static int cmpY(const CadVertex& a, const CadVertex& b) { double ax, ay, bx, by; a.doubles(ax, ay); b.doubles(bx, by); const int q = quick(ay, by); return q ? q : AlgReal::cmp(a.y, b.y); }
};  // (x, y) on one root; xw = x in a form that is cheap to compare; id: the caller's number
struct CadEnd { int piece; bool atE; };
struct CadPiece {
  int curve = -1;        // an x-monotone arc of this curve between two vertices; -1: a piece of a vertical line
  int vS = -1, vE = -1;  // its ends (indices into verts): left / right, for a vertical piece lower / upper
  int wall = -1;         // vertical pieces: the wall they lie on
  int s0 = -1, rank0 = -1;  // arcs: the first slab they cross, and their number there among the arcs of the curve inside the window, from below
  int gapL = -1, gapR = -1; // vertical pieces: the gap of the slab on the left / right that they border (-1: none, a side of the window)
  bool hasLo = false, hasHi = false; Q xLo, xHi;  // arcs cut by splitPiece: the part of the first slab in which the piece runs
};
// An arc "from elsewhere" (docs/M5_NURBS.md): a piece of a curve that has no polynomial in this chart - the curve in which
// the chart's surface meets a NURBS patch, or a side of a patch on it. The arrangement knows of it only what it needs:
// it is ONE arc, strictly monotone in x, from vertex vS (left) to vertex vE (right), it meets no other curve and no
// vertical line that is a curve between its ends (every such point is a vertex in which arcs end), and its height above
// a rational x strictly between its ends can be asked for exactly (a number on one root, like every coordinate here).
// In the output it is curve number curves.size() + (its index): one piece.
struct CadForeign { int vS = -1, vE = -1; std::function<AlgReal(const Q&)> yAt; };
struct CadSlab {
  Q xs;                      // the sample line x = xs
  std::vector<int> order;    // the pieces that cross it, from below; the first and the last are the window's bottom and top
  std::vector<AlgReal> ys;   // their heights on the sample line
  std::vector<int> curve, rank;  // per position: the curve, and the arc's number among that curve's arcs inside the window
  Q gapY(size_t j) const { return AlgReal::between(ys[j], ys[j + 1]); }  // a height inside gap j (between order[j] and order[j + 1])
};

class Cad {
 public:
  // ---- input
  std::vector<BiPoly> curves;      // square-free, pairwise without common factor, no factor in x alone
  int bottom = -1, top = -1;       // the indices of the curves y - Y0 and y - Y1 (set by setWindow)
  std::vector<AlgReal> verticals;  // vertical lines that are curves (the two sides of the window are added by setWindow)
  std::vector<CadForeign> foreign; // arcs from elsewhere (curve numbers curves.size(), curves.size() + 1, ...)
  std::vector<CadVertex> verts;
  Q X0, X1, Y0, Y1;
  // Curves that are only needed in a part of the window (optional): curve i exists only above the x-intervals
  // active[i] when clipped[i] is set, and vertical line k only on the y-intervals vactive[k] when vclipped[k] is set.
  // The caller gives every point of a clipped curve above an end of its intervals as a vertex, the ends of the
  // intervals of a vertical line as vertices on it, and (as always) every point of a curve on a vertical line.
  std::vector<char> clipped, vclipped;
  std::vector<std::vector<std::pair<Q, Q>>> active, vactive;
  std::vector<Q> extraWalls;  // x values that are walls even when no vertex lies on them (the ends of the x-intervals)
  void setWindow(const Q& x0, const Q& x1, const Q& y0, const Q& y1) {
    X0 = x0; X1 = x1; Y0 = y0; Y1 = y1;
    bottom = (int)curves.size(); curves.push_back(BiPoly::Y() - BiPoly::constant(y0));
    top = (int)curves.size(); curves.push_back(BiPoly::Y() - BiPoly::constant(y1));
    verticals.push_back(AlgReal(x0)); verticals.push_back(AlgReal(x1));
  }
  // ---- output
  std::vector<AlgReal> walls;                  // ascending; the first is X0, the last X1
  std::vector<char> wallIsCurve;               // is this wall a vertical line that is a curve?
  std::vector<std::vector<int>> wallVerts;     // the vertices on each wall, from below
  std::vector<int> wallOf;                     // per vertex (-1: outside the window, ignored)
  std::vector<CadSlab> slabs;                  // slab s lies between wall s and wall s + 1
  std::vector<CadPiece> pieces;
  std::vector<std::vector<CadEnd>> rot;        // per vertex: the piece ends around it, counter-clockwise, starting with the arcs to the right from below
  std::vector<std::vector<int>> through;       // per vertex: the curves through it
  std::vector<std::vector<std::pair<int, int>>> wallOpen;  // per wall that is a clipped vertical line: the pairs (gap on the left, gap on the right) that touch where the line is not there

  void build() {
    const int nP = (int)curves.size(), nF = (int)foreign.size(), nC = nP + nF, nV = (int)verts.size();  // nP: the curves with a polynomial
    if (bottom < 0) throw CadError("no window");
    // -- the vertices inside the window, their walls, the curves through them
    wallOf.assign(nV, -1); through.assign(nV, {});
    std::vector<int> in;
    for (int v = 0; v < nV; ++v) if (verts[v].xw.cmp(X0) >= 0 && verts[v].xw.cmp(X1) <= 0 && verts[v].y.cmp(Y0) >= 0 && verts[v].y.cmp(Y1) <= 0) in.push_back(v);
    std::sort(in.begin(), in.end(), [&](int a, int b) { return CadVertex::cmpX(verts[a], verts[b]) < 0; });
    walls.clear(); wallVerts.clear();
    for (size_t k = 0; k < in.size(); ++k) {
      const int v = in[k];
      if (walls.empty() || CadVertex::cmpX(verts[in[k - 1]], verts[v]) != 0) { walls.push_back(verts[v].xw); wallVerts.emplace_back(); }
      wallOf[v] = (int)walls.size() - 1; wallVerts.back().push_back(v);
    }
    for (const Q& e : extraWalls) {
      if (!(X0 < e && e < X1)) continue;
      size_t k = 0; while (k < walls.size() && walls[k].cmp(e) < 0) ++k;
      if (k < walls.size() && walls[k].cmp(e) == 0) continue;
      walls.insert(walls.begin() + k, AlgReal(e)); wallVerts.insert(wallVerts.begin() + k, std::vector<int>());
    }
    for (size_t w = 0; w < walls.size(); ++w) for (int v : wallVerts[w]) wallOf[v] = (int)w;
    const int W = (int)walls.size();
    if (W < 2 || walls.front().cmp(X0) != 0 || walls.back().cmp(X1) != 0) throw CadError("the corners of the window are not among the vertices");
    for (auto& wv : wallVerts) {
      std::sort(wv.begin(), wv.end(), [&](int a, int b) { return CadVertex::cmpY(verts[a], verts[b]) < 0; });
      for (size_t i = 0; i + 1 < wv.size(); ++i) if (CadVertex::cmpY(verts[wv[i]], verts[wv[i + 1]]) == 0) throw CadError("one point was given as two vertices");
    }
    wallIsCurve.assign(W, 0);
    std::vector<int> wallVertical(W, -1);
    for (size_t k = 0; k < verticals.size(); ++k) for (int w = 0; w < W; ++w) if (AlgReal::cmp(walls[w], verticals[k]) == 0) wallVertical[w] = (int)k;
    std::vector<char> partial(W, 0);  // walls on a vertical line that is only there on some y-intervals
    for (int w = 0; w < W; ++w) { const int vk = wallVertical[w]; if (vk >= 0 && vk < (int)vclipped.size() && vclipped[vk]) { if (!verticals[vk].isRational()) throw CadError("a cut vertical line at an irrational x"); partial[w] = 1; } }  // (the wall is the same number, but may be known through a vertex only as a root)
    // is curve i there in slab s (between walls s and s + 1)?
    auto activeIn = [&](int i, int s) {
      if (i >= (int)clipped.size() || !clipped[i]) return true;
      for (const auto& ab : active[i]) {
        const bool l = walls[s].cmp(ab.first) >= 0, r = walls[s + 1].cmp(ab.second) <= 0;
        if (l && r) return true;
        if (walls[s + 1].cmp(ab.first) > 0 && walls[s].cmp(ab.second) < 0) throw CadError("the end of a clipped curve is not a wall");
      }
      return false;
    };
    for (const AlgReal& a : verticals) { bool hit = false; for (int w = 0; w < W; ++w) if (AlgReal::cmp(walls[w], a) == 0) { wallIsCurve[w] = 1; hit = true; } if (!hit && a.cmp(X0) > 0 && a.cmp(X1) < 0) throw CadError("a vertical line without any vertex"); }
    for (int k = 0; k < nF; ++k) {
      const CadForeign& f = foreign[k];
      if (f.vS < 0 || f.vS >= nV || f.vE < 0 || f.vE >= nV || wallOf[f.vS] < 0 || wallOf[f.vE] < 0) throw CadError("an arc from elsewhere without its two ends inside the window");
      if (wallOf[f.vS] >= wallOf[f.vE]) throw CadError("an arc from elsewhere must run from left to right (strictly monotone in x)");
      if (!f.yAt) throw CadError("an arc from elsewhere without its height function");
    }
    auto foreignIn = [&](int k, int s) { return wallOf[foreign[k].vS] <= s && s < wallOf[foreign[k].vE]; };
    for (int v : in) for (int i = 0; i < nP; ++i) {
      const int w = wallOf[v];
      if (i < (int)clipped.size() && clipped[i] && !(w > 0 && activeIn(i, w - 1)) && !(w + 1 < W && activeIn(i, w))) continue;  // (not there on either side)
      if (signAt(curves[i], verts[v].x, verts[v].y) == 0) through[v].push_back(i);
    }
    for (int k = 0; k < nF; ++k) { through[foreign[k].vS].push_back(nP + k); through[foreign[k].vE].push_back(nP + k); }
    std::vector<int> posOnWall(nV, -1);
    for (int w = 0; w < W; ++w) for (size_t i = 0; i < wallVerts[w].size(); ++i) posOnWall[wallVerts[w][i]] = (int)i;

    // -- slabs: the arcs on a rational sample line, from below
    struct ArcRef { int curve, rank; AlgReal y; Iv ya; };  // ya: an enclosure in doubles (decides most comparisons)
    std::vector<std::vector<ArcRef>> arcs(W - 1);
    std::vector<std::vector<int>> first(W - 1, std::vector<int>(nC + 1, 0));  // arc id = first[s][curve] + rank; per slab
    std::vector<std::vector<int>> posOfArc(W - 1);                            // arc id -> position in the slab's order
    slabs.assign(W - 1, CadSlab());
    for (int s = 0; s + 1 < W; ++s) {
      const Q xs = AlgReal::between(walls[s], walls[s + 1]); slabs[s].xs = xs;
      for (int i = 0; i < nC; ++i) {
        if (i >= nP) {  // an arc from elsewhere: one arc where it runs, at the height its own function gives
          first[s][i + 1] = first[s][i];
          if (!foreignIn(i - nP, s)) continue;
          AlgReal y = foreign[i - nP].yAt(xs);
          if (y.cmp(Y0) <= 0 || y.cmp(Y1) >= 0) throw CadError("an arc from elsewhere leaves the window between its ends");
          arcs[s].push_back(ArcRef{i, 0, y, y.approx()}); ++first[s][i + 1];
          continue;
        }
        if (!activeIn(i, s)) { first[s][i + 1] = first[s][i]; continue; }
        const Poly g = curves[i].atX(xs);
        if (g.deg() < 0) throw CadError("a curve contains a vertical line");
        int rk = 0;
        if (g.deg() >= 1) for (AlgReal& y : AlgReal::roots(g)) {
          const int c0 = y.cmp(Y0), c1 = y.cmp(Y1);
          if (c0 < 0 || c1 > 0) continue;
          if ((c0 == 0 && i != bottom) || (c1 == 0 && i != top)) throw CadError("a curve meets the window between two walls (a vertex is missing)");
          // (the enclosure of a freshly isolated root is wide, and most comparisons in a full slab were then exact ones - 35 s of a
          // chart with 1456 slabs. Narrowed a little, the doubles decide.)
          // (Narrow in proportion to the value itself: a part a few millimetres across, in metres, has all its heights near 1e-3.)
          for (int k = 0; k < 12 && !y.isRational(); ++k) { const double l = y.lo().toDouble(), h = y.hi().toDouble(); if (!(h - l > 1e-10 * std::max(std::fabs(l), std::fabs(h)))) break; y.tighten(); }
          arcs[s].push_back(ArcRef{i, rk++, y, y.approx()});
        }
        first[s][i + 1] = first[s][i] + rk;
      }
      std::vector<int> idx(arcs[s].size()); std::iota(idx.begin(), idx.end(), 0);
      auto cmpArc = [&](int a, int b) { const ArcRef& A = arcs[s][a]; const ArcRef& B = arcs[s][b]; if (A.ya.hi < B.ya.lo) return -1; if (B.ya.hi < A.ya.lo) return 1; return AlgReal::cmp(A.y, B.y); };
      std::sort(idx.begin(), idx.end(), [&](int a, int b) { return cmpArc(a, b) < 0; });
      for (size_t k = 0; k + 1 < idx.size(); ++k) if (cmpArc(idx[k], idx[k + 1]) == 0) throw CadError("two curves meet between two walls (a vertex is missing)");
      posOfArc[s].assign(arcs[s].size(), -1);
      for (size_t k = 0; k < idx.size(); ++k) {
        posOfArc[s][first[s][arcs[s][idx[k]].curve] + arcs[s][idx[k]].rank] = (int)k; slabs[s].ys.push_back(arcs[s][idx[k]].y);
        slabs[s].curve.push_back(arcs[s][idx[k]].curve); slabs[s].rank.push_back(arcs[s][idx[k]].rank);
      }
      if (idx.empty() || arcs[s][idx.front()].curve != bottom || arcs[s][idx.back()].curve != top) throw CadError("the window's bottom and top are not the lowest and highest curves");
    }
    auto nArcs = [&](int s, int i) { return first[s][i + 1] - first[s][i]; };
    // -- an arc from elsewhere stays on one side of every other curve: the polynomial of the curve keeps its sign at the
    // arc's two ends (where they are not on the curve) and on every sample line it crosses. A crossing that the caller
    // did not give as a vertex changes the sign. (Exact; what it cannot see is an even number of crossings between two
    // of these points, or a crossing between an end that lies on the curve and the first sample line.)
    for (int k = 0; k < nF; ++k) {
      const CadForeign& f = foreign[k];
      std::vector<AlgReal> ysOf;  // the arc's heights on the sample lines of its slabs
      for (int s = wallOf[f.vS]; s < wallOf[f.vE]; ++s) for (const ArcRef& a : arcs[s]) if (a.curve == nP + k) ysOf.push_back(a.y);
      for (int i = 0; i < nP; ++i) {
        if (i == bottom || i == top) continue;  // (the window: checked on every sample line above)
        int sg = 0;
        auto see = [&](int x) { if (x == 0) return; if (sg != 0 && x != sg) throw CadError("an arc from elsewhere crosses a curve between its ends (a vertex is missing)"); sg = x; };
        for (int v : {f.vS, f.vE}) if (std::find(through[v].begin(), through[v].end(), i) == through[v].end()) see(signAt(curves[i], verts[v].x, verts[v].y));
        int n = 0;
        for (int s = wallOf[f.vS]; s < wallOf[f.vE]; ++s, ++n) {
          if (!activeIn(i, s)) continue;
          const int x = signAt(curves[i], AlgReal(slabs[s].xs), ysOf[n]);
          if (x == 0) throw CadError("an arc from elsewhere meets a curve between two walls (a vertex is missing)");
          see(x);
        }
      }
    }

    // -- at every vertex: which arcs of the slab on the left / right end in it
    // endV[side][s][arc id]: the vertex in which the arc ends on that side (0: its left end, 1: its right end), or -1
    std::vector<std::vector<int>> endV[2];
    for (int side = 0; side < 2; ++side) { endV[side].resize(W - 1); for (int s = 0; s + 1 < W; ++s) endV[side][s].assign(arcs[s].size(), -1); }
    // (The vertices of a wall on one curve, taken together: when each of them lies strictly inside the window, the curve is
    // not vertical in any of them (dF/dy != 0, decided exactly), and they are as many as the curve has arcs in the slab,
    // then the r-th arc ends in the r-th of them. In such a point the curve is the graph of one function of x, so one arc
    // of the slab ends there; different vertices take different arcs, so with equal numbers every arc is taken; and the
    // arcs of a slab do not cross, so they reach the wall in their order. No box has to be searched for - on a screw cut
    // along its axis 97 % of 108,000 searches, 12 boxes each, were of this kind (docs/DECISIONS.md, 2026-12-05).
    // It rests on what the slabs rest on anyway - the arcs of a slab run from wall to wall - and on nothing else; whenever
    // one of the conditions fails, every vertex of the group goes through arcsInto as before. GEONEL_SLOWARCS=1: always.)
    const bool slowArcs = std::getenv("GEONEL_SLOWARCS") != nullptr;
    std::vector<BiPoly> dYof(nP); std::vector<char> hasDY(nP, 0), innerY(nV, -1);
    auto plainAt = [&](int v, int i) {  // strictly inside the window in y, and the curve is not vertical there
      if (innerY[v] < 0) innerY[v] = verts[v].y.cmp(Y0) > 0 && verts[v].y.cmp(Y1) < 0;
      if (!innerY[v]) return false;
      if (!hasDY[i]) { dYof[i] = curves[i].dY(); hasDY[i] = 1; }
      return !dYof[i].isZero() && signAt(dYof[i], verts[v].x, verts[v].y) != 0;
    };
    for (int w = 0; w < W; ++w) {
      std::map<int, std::vector<int>> onCurve;  // per curve through a vertex of this wall: those vertices, from below
      for (int v : wallVerts[w]) for (int i : through[v]) onCurve[i].push_back(v);
      for (const auto& [i, vs] : onCurve) {
        int plain = -1;  // (-1: not asked yet) are all vertices of the group plain points of the curve?
        for (int side = 0; side < 2; ++side) {  // 0: the slab on the left of the wall (the arcs' right ends), 1: the slab on the right
          const int s = side == 0 ? w - 1 : w;
          if (i >= nP) {  // an arc from elsewhere: it ends here on the side on which it runs
            if (s < 0 || s >= W - 1 || !foreignIn(i - nP, s)) continue;
            for (int v : vs) {
              if (v != (side == 0 ? foreign[i - nP].vE : foreign[i - nP].vS)) throw CadError("an arc from elsewhere passes through a vertex that is not one of its ends");
              int& e = endV[side == 0 ? 1 : 0][s][first[s][i]];
              if (e >= 0) throw CadError("an arc ends in two vertices");
              e = v;
            }
            continue;
          }
          if (s < 0 || s >= W - 1 || !activeIn(i, s)) continue;
          bool inOrder = false;
          if (!slowArcs && i != bottom && i != top && (int)vs.size() == nArcs(s, i)) {
            if (plain < 0) { plain = 1; for (int v : vs) if (!plainAt(v, i)) { plain = 0; break; } }
            inOrder = plain == 1;
          }
          for (size_t k = 0; k < vs.size(); ++k) {
            const int v = vs[k]; int a = 0, n = 1;
            if (inOrder) { a = (int)k; ++g_cad.inOrder; }
            else if (i != bottom && i != top) { arcsInto(v, i, side, a, n); ++g_cad.searched; }
            if (a < 0 || a + n > nArcs(s, i)) throw CadError("the arcs at a vertex do not match the slab");
            for (int r = a; r < a + n; ++r) {
              int& e = endV[side == 0 ? 1 : 0][s][first[s][i] + r];
              if (e >= 0) throw CadError("an arc ends in two vertices");
              e = v;
            }
          }
        }
      }
    }

    // -- the arcs of a slab reach each of its walls in the order they have on the sample line: arcs that end in
    // vertices of the wall must end in them from below upwards. (Two curves that cross between the sample line and
    // the wall without a vertex there show up here, when both end in vertices of that wall.)
    for (int s = 0; s + 1 < W; ++s) for (int side = 0; side < 2; ++side) {
      std::vector<int> endAtPos(arcs[s].size(), -1);
      for (size_t a2 = 0; a2 < arcs[s].size(); ++a2) endAtPos[posOfArc[s][a2]] = endV[side][s][a2];
      int last = -1;
      for (int e : endAtPos) { if (e < 0) continue; if (posOnWall[e] < last) throw CadError("arcs cross between a sample line and a wall (a vertex is missing)"); last = posOnWall[e]; }
    }
    // -- arcs that pass a wall without a vertex continue on the other side, in order; chains of arcs become pieces
    std::vector<int> base(W, 0); for (int s = 0; s + 1 < W; ++s) base[s + 1] = base[s] + (int)arcs[s].size();
    std::vector<int> uf(base[W - 1]); std::iota(uf.begin(), uf.end(), 0);
    auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
    for (int w = 1; w + 1 < W; ++w) {
      for (int i = 0; i < nC; ++i) {
        std::vector<int> L, R;
        for (int r = 0; r < nArcs(w - 1, i); ++r) if (endV[1][w - 1][first[w - 1][i] + r] < 0) L.push_back(first[w - 1][i] + r);
        for (int r = 0; r < nArcs(w, i); ++r) if (endV[0][w][first[w][i] + r] < 0) R.push_back(first[w][i] + r);
        if (L.size() != R.size()) throw CadError("arcs do not continue across a wall (a vertex is missing)");
        if (!L.empty() && wallIsCurve[w] && !partial[w]) throw CadError("an arc crosses a vertical line without a vertex");
        for (size_t k = 0; k < L.size(); ++k) uf[find(base[w - 1] + L[k])] = find(base[w] + R[k]);
      }
    }
    for (int s : {0, W - 2}) for (size_t a = 0; a < arcs[s].size(); ++a) if (endV[s == 0 ? 0 : 1][s][a] < 0 && (s == 0 || s == W - 2)) {
      if ((s == 0 && endV[0][s][a] < 0) || (s == W - 2 && endV[1][s][a] < 0)) throw CadError("an arc reaches a side of the window without a vertex");
    }
    // -- the arcs that pass a wall keep their order across it, and none passes between two arcs that end in one vertex.
    // (An arc from elsewhere that crosses another arc where no vertex was given shows up here, or at a wall above. For
    // curves with polynomials a crossing is a common zero, which the caller computes - and until 2026-12-05 this was
    // only asked with arcs from elsewhere. But the caller can lose one: a common point of three surfaces on the other
    // nappe of a cone, generic.hpp addV. The arrangement was then built all the same, wrong next to that point, and
    // only the checks of the finished solid could tell. What still passes: an even number of lost crossings of two
    // arcs between two neighbouring sample lines.)
    for (int w = 1; w + 1 < W; ++w) {
      // the points of the wall as each side sees them, from below: a vertex in which arcs end (its number), or an arc passing (-1 - its chain)
      auto seq = [&](int s, const std::vector<int>& ends) {
        std::vector<int> t(arcs[s].size(), 0), u;
        for (size_t a2 = 0; a2 < arcs[s].size(); ++a2) t[posOfArc[s][a2]] = ends[a2] >= 0 ? ends[a2] : -1 - find(base[s] + (int)a2);
        for (int x : t) if (u.empty() || u.back() != x) u.push_back(x);
        return u;
      };
      const std::vector<int> L = seq(w - 1, endV[1][w - 1]), R = seq(w, endV[0][w]);
      const std::set<int> inL(L.begin(), L.end()), inR(R.begin(), R.end());
      // (an arc that passes the wall between two arcs that end in one vertex has crossed one of them)
      if (inL.size() != L.size() || inR.size() != R.size()) throw CadError("an arc passes a wall between two arcs that end in one vertex (a vertex is missing)");
      std::vector<int> Ls, Rs;  // what both sides see must come in the same order
      for (int x : L) if (inR.count(x)) Ls.push_back(x);
      for (int x : R) if (inL.count(x)) Rs.push_back(x);
      if (Ls != Rs) throw CadError("arcs change their order across a wall (a vertex is missing)");
    }
    pieces.clear(); std::map<int, int> pieceOfRoot;
    std::vector<std::vector<int>> pieceOfArc(W - 1);
    for (int s = 0; s + 1 < W; ++s) {
      pieceOfArc[s].assign(arcs[s].size(), -1);
      for (int i = 0; i < nC; ++i) for (int r = 0; r < nArcs(s, i); ++r) {
        const int id = first[s][i] + r, root = find(base[s] + id);
        auto it = pieceOfRoot.find(root);
        if (it == pieceOfRoot.end()) { it = pieceOfRoot.emplace(root, (int)pieces.size()).first; CadPiece p; p.curve = i; p.s0 = s; p.rank0 = r; pieces.push_back(p); }
        CadPiece& p = pieces[it->second]; pieceOfArc[s][id] = it->second;
        if (endV[0][s][id] >= 0) { if (p.vS >= 0) throw CadError("a piece with two left ends"); p.vS = endV[0][s][id]; }
        if (endV[1][s][id] >= 0) { if (p.vE >= 0) throw CadError("a piece with two right ends"); p.vE = endV[1][s][id]; }
      }
      slabs[s].order.assign(arcs[s].size(), -1);
      for (size_t id = 0; id < arcs[s].size(); ++id) slabs[s].order[posOfArc[s][id]] = pieceOfArc[s][id];
    }
    for (const CadPiece& p : pieces) if (p.vS < 0 || p.vE < 0) throw CadError("a piece without an end");
    const int nArcPieces = (int)pieces.size();

    // -- pieces of vertical lines, and the gaps they border
    wallOpen.assign(W, {});
    for (int w = 0; w < W; ++w) {
      if (!wallIsCurve[w]) continue;
      if (!partial[w]) {
        for (size_t k = 0; k + 1 < wallVerts[w].size(); ++k) {
          CadPiece p; p.wall = w; p.vS = wallVerts[w][k]; p.vE = wallVerts[w][k + 1];
          for (int side = 0; side < 2; ++side) {
            const int s = side == 0 ? w - 1 : w;
            if (s < 0 || s >= W - 1) continue;
            int cnt = 0;
            for (size_t a = 0; a < arcs[s].size(); ++a) { const int e = endV[side == 0 ? 1 : 0][s][a]; if (e < 0) throw CadError("an arc crosses a vertical line without a vertex"); if (posOnWall[e] <= (int)k) ++cnt; }
            if (cnt < 1 || cnt >= (int)arcs[s].size()) throw CadError("a vertical piece outside the window");
            (side == 0 ? p.gapL : p.gapR) = cnt - 1;
          }
          pieces.push_back(p);
        }
        continue;
      }
      // A vertical line that is only there on some y-intervals (its x is rational). Arcs may pass the wall where the
      // line is not there. Where each of them passes is found exactly: the points of its curve on the wall are the
      // roots of F(x, .), and they are either vertices of the wall or the passing arcs, in order from below.
      const int vk = wallVertical[w]; const Q xw = verticals[vk].lo(); const auto& wv = wallVerts[w]; const int nW = (int)wv.size();
      std::vector<int> belowOf[2];  // per side and arc of the slab: for a passing arc, the number of wall vertices below it; -1 for arcs that end in a vertex
      for (int side = 0; side < 2; ++side) {
        const int s = side == 0 ? w - 1 : w;
        if (s < 0 || s >= W - 1) continue;
        const auto& ends = endV[side == 0 ? 1 : 0][s];
        belowOf[side].assign(arcs[s].size(), -1);
        for (int i = 0; i < nC; ++i) {
          const int na = nArcs(s, i);
          if (na == 0) continue;
          if (i >= nP) {  // an arc from elsewhere: it ends in a vertex of the wall, or passes it at its own height
            if (ends[first[s][i]] >= 0) continue;
            AlgReal y = foreign[i - nP].yAt(xw); int lo = 0, hi = nW;
            while (lo < hi) { const int m = (lo + hi) / 2; if (AlgReal::cmp(verts[wv[m]].y, y) < 0) lo = m + 1; else hi = m; }
            if (lo < nW && AlgReal::cmp(verts[wv[lo]].y, y) == 0) throw CadError("an arc from elsewhere passes through a vertex that is not one of its ends");
            belowOf[side][first[s][i]] = lo; continue;
          }
          const Poly g = curves[i].atX(xw); int r = 0;
          if (g.deg() >= 1) for (AlgReal& y : AlgReal::roots(g)) {
            if (y.cmp(Y0) < 0 || y.cmp(Y1) > 0) continue;
            int lo = 0, hi = nW;  // the first wall vertex that is not below y
            while (lo < hi) { const int m = (lo + hi) / 2; if (AlgReal::cmp(verts[wv[m]].y, y) < 0) lo = m + 1; else hi = m; }
            if (lo < nW && AlgReal::cmp(verts[wv[lo]].y, y) == 0) { while (r < na && ends[first[s][i] + r] == wv[lo]) ++r; continue; }
            if (r >= na || ends[first[s][i] + r] >= 0) throw CadError("the arcs at a cut vertical line do not match the points of their curve on it");
            belowOf[side][first[s][i] + r] = lo; ++r;
          }
          if (r != na) throw CadError("the arcs at a cut vertical line do not match the points of their curve on it");
        }
      }
      // the points of the wall from below: vertices, and between them the passing arcs (as pieces, in the order of a slab)
      const int ref = w > 0 ? 0 : 1, sref = ref == 0 ? w - 1 : w;
      std::vector<std::vector<int>> passAt(nW + 1);
      for (size_t pos = 0; pos < slabs[sref].order.size(); ++pos) {
        int id = -1; for (size_t a2 = 0; a2 < arcs[sref].size(); ++a2) if (posOfArc[sref][a2] == (int)pos) id = (int)a2;
        if (belowOf[ref][id] >= 0) passAt[belowOf[ref][id]].push_back(pieceOfArc[sref][id]);
      }
      std::map<int, int> zOfPiece; std::vector<int> zOfVertex(nW, -1), zVertex;  // zVertex[z]: the wall vertex at position z, or -1
      for (int bq = 0; bq <= nW; ++bq) {
        for (int pc : passAt[bq]) { zOfPiece[pc] = (int)zVertex.size(); zVertex.push_back(-1); }
        if (bq < nW) { zOfVertex[bq] = (int)zVertex.size(); zVertex.push_back(bq); }
      }
      const int nZ = (int)zVertex.size();
      std::vector<int> gapAt[2]; gapAt[0].assign(nZ, -1); gapAt[1].assign(nZ, -1);  // per side: the gap that touches the wall between point z and point z + 1
      for (int side = 0; side < 2; ++side) {
        const int s = side == 0 ? w - 1 : w;
        if (s < 0 || s >= W - 1) continue;
        const auto& ends = endV[side == 0 ? 1 : 0][s];
        std::vector<int> zAtPos(arcs[s].size(), -1);
        for (size_t a2 = 0; a2 < arcs[s].size(); ++a2) {
          int z;
          if (ends[a2] >= 0) z = zOfVertex[posOnWall[ends[a2]]];
          else { auto it = zOfPiece.find(pieceOfArc[s][a2]); if (it == zOfPiece.end()) throw CadError("an arc passes a cut vertical line on one side only"); z = it->second; }
          zAtPos[posOfArc[s][a2]] = z;
        }
        for (size_t j = 0; j + 1 < zAtPos.size(); ++j) {
          if (zAtPos[j] > zAtPos[j + 1]) throw CadError("the arcs of a slab are out of order at a cut vertical line");
          for (int z = zAtPos[j]; z < zAtPos[j + 1]; ++z) gapAt[side][z] = (int)j;
        }
      }
      for (int z = 0; z + 1 < nZ; ++z) {
        // is the line there between point z and point z + 1?
        bool there = false;
        const int ka = zVertex[z], kb = zVertex[z + 1];
        // the vertices around this stretch (a passing arc lies strictly between two vertices)
        int klo = ka, khi = kb;
        if (klo < 0) { klo = -1; for (int t = z; t >= 0 && klo < 0; --t) klo = zVertex[t]; }
        if (khi < 0) { khi = -1; for (int t = z + 1; t < nZ && khi < 0; ++t) khi = zVertex[t]; }
        if (klo >= 0 && khi >= 0) for (const auto& ab : vactive[vk]) {
          const bool l = verts[wv[klo]].y.cmp(ab.first) >= 0, r = verts[wv[khi]].y.cmp(ab.second) <= 0;
          if (l && r) there = true;
          else if (verts[wv[khi]].y.cmp(ab.first) > 0 && verts[wv[klo]].y.cmp(ab.second) < 0) throw CadError("the end of a cut vertical line is not a vertex");
        }
        if (there && (ka < 0 || kb < 0)) throw CadError("an arc crosses a vertical line without a vertex");
        const int gl = gapAt[0][z], gr = gapAt[1][z];
        if (!there) { if (gl >= 0 && gr >= 0 && std::find(wallOpen[w].begin(), wallOpen[w].end(), std::make_pair(gl, gr)) == wallOpen[w].end()) wallOpen[w].push_back({gl, gr}); continue; }
        CadPiece p; p.wall = w; p.vS = wv[ka]; p.vE = wv[kb]; p.gapL = gl; p.gapR = gr;
        if ((w > 0 && gl < 0) || (w + 1 < W && gr < 0)) throw CadError("a vertical piece outside the window");
        pieces.push_back(p);
      }
    }
    // -- the piece ends around every vertex
    rot.assign(nV, {});
    for (int v : in) {
      const int w = wallOf[v]; auto& R = rot[v];
      if (w < W - 1) for (int p : slabs[w].order) if (pieces[p].vS == v && pieces[p].s0 == w) R.push_back({p, false});
      for (int p = nArcPieces; p < (int)pieces.size(); ++p) if (pieces[p].vS == v) R.push_back({p, false});
      if (w > 0) for (size_t k = slabs[w - 1].order.size(); k-- > 0;) { const int p = slabs[w - 1].order[k]; if (pieces[p].vE == v) R.push_back({p, true}); }
      for (int p = nArcPieces; p < (int)pieces.size(); ++p) if (pieces[p].vE == v) R.push_back({p, true});
    }
    // keep what faces() needs
    endL_ = endV[0]; endR_ = endV[1]; posOfArc_ = posOfArc; posOnWall_ = posOnWall;
  }

  // the arc of a curve with the given number (inside the window, from below) on the vertical line x
  AlgReal arcAt(int curve, int rank, const Q& x) const {
    if (curve >= (int)curves.size()) return foreign.at((size_t)curve - curves.size()).yAt(x);
    int rk = 0;
    for (AlgReal& y : AlgReal::roots(curves[curve].atX(x))) {
      const int c0 = y.cmp(Y0), c1 = y.cmp(Y1);
      if (c0 < 0 || c1 > 0 || (c0 == 0 && curve != bottom) || (c1 == 0 && curve != top)) continue;
      if (rk++ == rank) return y;
    }
    throw CadError("arcAt: the arc was not found");
  }
  // An exact point strictly inside an arc piece, in its first slab. nth = 0, 1, ...: different points.
  Pt2 pointOn(int piece, int nth = 0) const {
    const CadPiece& p = pieces[piece];
    if (p.curve < 0) throw CadError("pointOn: a vertical piece");
    AlgReal lo = p.hasLo ? AlgReal(p.xLo) : walls[p.s0], hi = AlgReal(p.hasHi ? p.xHi : slabs[p.s0].xs);  // (left of the sample line: see splitPiece)
    Q x = AlgReal::between(lo, hi);
    for (int k = 0; k < nth; ++k) x = AlgReal::between(lo, AlgReal(x));
    Pt2 r; r.x = AlgReal(x); r.xw = r.x; r.y = arcAt(p.curve, p.rank0, x); return r;
  }
  // Splits an arc piece in the point `vertex` (a new entry of verts, from pointOn). The old piece keeps its right
  // part (which still crosses the sample lines); returns the new piece (the left part).
  int splitPiece(int piece, int vertex) {
    const Q xm = verts[vertex].x.lo();
    if (!verts[vertex].x.isRational()) throw CadError("splitPiece: the point must lie on a rational vertical line");
    CadPiece left = pieces[piece]; const int old = left.vS;
    left.vE = vertex; left.hasHi = true; left.xHi = xm;
    pieces[piece].vS = vertex; pieces[piece].hasLo = true; pieces[piece].xLo = xm;
    const int np = (int)pieces.size(); pieces.push_back(left);
    for (CadEnd& e : rot[old]) if (e.piece == piece && !e.atE) e.piece = np;
    if ((int)rot.size() <= vertex) rot.resize(vertex + 1);
    rot[vertex] = {{piece, false}, {np, true}};
    if (!(xm < slabs[left.s0].xs)) throw CadError("splitPiece: the cut must lie left of the sample line of the slab");
    return np;  // (the left part crosses no sample line: it borders the same two cells as the piece it was cut from)
  }
  // A rational point inside gap j of slab s (between the pieces order[j] and order[j + 1]). att = 0, 1, ...: different
  // points; from att = 6 on, on other vertical lines of the slab.
  void gapPoint(int s, int j, int att, Q& x, Q& y) const {
    const CadSlab& sl = slabs[s];
    AlgReal ya = sl.ys[j], yb = sl.ys[j + 1]; x = sl.xs;
    if (att >= 6) {
      x = AlgReal::between(att % 2 ? walls[s] : AlgReal(sl.xs), att % 2 ? AlgReal(sl.xs) : walls[s + 1]);
      for (int k = 0; k < (att - 6) / 2; ++k) x = AlgReal::between(att % 2 ? walls[s] : AlgReal(x), att % 2 ? AlgReal(x) : walls[s + 1]);
      ya = arcAt(sl.curve[j], sl.rank[j], x); yb = arcAt(sl.curve[j + 1], sl.rank[j + 1], x);
    }
    for (;;) { if (ya.hi() < yb.lo()) break; ya.tighten(); yb.tighten(); }
    // (On the other vertical lines the height alternates too: the simplest one first, then others. A part with a
    // corner in the origin of the chart has faces through the sample line of the slab and through the height 0 both, and
    // points that were on the one or on the other only never got off them - real-model corpus, 2026-12-03.)
    const Q lo = ya.hi(), hi = yb.lo(); const int k = att >= 6 ? (((att - 6) / 2) % 2 ? 1 + ((att - 6) / 4) % 6 : 0) : att;
    y = k == 0 ? AlgReal::simplestBetween(lo, hi) : lo + (hi - lo) * Q((long long)k, (long long)7);
    if (k == 0 && !(lo < hi)) y = lo;
  }
  // The pairs (gap of slab w - 1, gap of slab w) that touch each other across wall w (which must not be a vertical line
  // that is a curve: there the vertical pieces separate the two slabs, see CadPiece::gapL / gapR).
  std::vector<std::pair<int, int>> wallLinks(int w) const {
    // the points of the wall in which arcs end: vertices (>= 0), or arcs passing through (-1 - number); in order from below, merged from both sides
    auto seq = [&](int s, const std::vector<std::vector<int>>& endV, std::map<int, int>& passId, bool define) {
      std::vector<int> t(slabs[s].order.size());
      std::vector<std::pair<int, int>> byPos;  // (position, arc id)
      for (size_t a = 0; a < posOfArc_[s].size(); ++a) byPos.push_back({posOfArc_[s][a], (int)a});
      std::sort(byPos.begin(), byPos.end());
      for (auto& [pos, a] : byPos) {
        if (endV[s][a] >= 0) { t[pos] = endV[s][a]; continue; }
        const int pc = slabs[s].order[pos];
        if (define) passId[pc] = -1 - (int)passId.size();
        t[pos] = passId.at(pc);
      }
      return t;
    };
    std::map<int, int> passId;
    const std::vector<int> L = seq(w - 1, endR_, passId, true), R = seq(w, endL_, passId, false);
    std::vector<int> Lu, Ru;  // without repetitions
    for (int x : L) if (Lu.empty() || Lu.back() != x) Lu.push_back(x);
    for (int x : R) if (Ru.empty() || Ru.back() != x) Ru.push_back(x);
    std::map<int, int> rankOf; size_t i = 0, j = 0; int n = 0;
    auto inList = [](const std::vector<int>& v, size_t from, int x) { for (size_t k = from; k < v.size(); ++k) if (v[k] == x) return true; return false; };
    while (i < Lu.size() || j < Ru.size()) {
      if (i < Lu.size() && j < Ru.size() && Lu[i] == Ru[j]) { rankOf[Lu[i]] = n++; ++i; ++j; continue; }
      if (j >= Ru.size()) { rankOf[Lu[i++]] = n++; continue; }
      if (i >= Lu.size()) { rankOf[Ru[j++]] = n++; continue; }
      if (inList(Ru, j, Lu[i])) { rankOf[Ru[j++]] = n++; continue; }
      if (inList(Lu, i, Ru[j])) { rankOf[Lu[i++]] = n++; continue; }
      if (posOnWall_[Lu[i]] < posOnWall_[Ru[j]]) rankOf[Lu[i++]] = n++; else rankOf[Ru[j++]] = n++;
    }
    std::vector<std::pair<int, int>> out;  // gap g of a slab touches the wall between the points of its lower and its upper arc
    for (size_t gl = 0; gl + 1 < L.size(); ++gl) for (size_t gr = 0; gr + 1 < R.size(); ++gr) {
      const int lo = std::max(rankOf.at(L[gl]), rankOf.at(R[gr])), hi = std::min(rankOf.at(L[gl + 1]), rankOf.at(R[gr + 1]));
      if (lo < hi) out.push_back({(int)gl, (int)gr});
    }
    return out;
  }
  // The number of faces (connected regions) inside the window, from the gaps of the slabs joined across the walls.
  // (The Boolean does not need this; it is an independent count for tests: with Euler's formula it checks the vertices.)
  int countFaces() const {
    const int W = (int)walls.size();
    std::vector<int> off(W, 0); for (int s = 0; s + 1 < W; ++s) off[s + 1] = off[s] + (int)slabs[s].order.size() - 1;
    std::vector<int> uf(off[W - 1]); std::iota(uf.begin(), uf.end(), 0);
    auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
    for (int w = 1; w + 1 < W; ++w) {
      if (wallIsCurve[w]) continue;
      for (auto& [gl, gr] : wallLinks(w)) uf[find(off[w - 1] + gl)] = find(off[w] + gr);
    }
    int n = 0; for (size_t k = 0; k < uf.size(); ++k) if (find((int)k) == (int)k) ++n;
    return n;
  }

 private:
  std::vector<std::vector<int>> endL_, endR_, posOfArc_; std::vector<int> posOnWall_;

  static int rootsInOpen(const Poly& g0, const Q& a, const Q& b) {  // distinct real roots in the open interval (a, b)
    if (!(a < b)) return 0;
    const Poly g = squareFree(g0);
    if (g.deg() < 1) return 0;
    Sturm st(g);
    return st.variations(a) - st.variations(b) - (g.signAt(b) == 0 ? 1 : 0);
  }
  static bool noRootClosed(const Poly& g, const Q& a, const Q& b) {  // no zero in [a, b] (false for the zero polynomial)
    if (g.deg() < 0) return false;
    if (g.deg() == 0) return true;
    if (g.signAt(a) == 0 || g.signAt(b) == 0) return false;
    return rootsInOpen(g, a, b) == 0;
  }
  // The arcs of curve i inside the window that end in vertex v, in the slab on the left (side 0) or on the right
  // (side 1) of its wall: n arcs, the lowest being number a among the curve's arcs of that slab.
  void arcsInto(int v, int i, int side, int& a, int& n) const {
    const BiPoly& F = curves[i]; const CadVertex& V = verts[v]; const int w = wallOf[v];
    // the graph of a function of x (y appears to the first power, with a constant coefficient): one arc, on both sides
    if (F.degY() == 1 && F.c[1].deg() == 0 && V.y.cmp(Y0) > 0 && V.y.cmp(Y1) < 0) { a = 0; n = 1; return; }
    BiPoly D = F.dY(); int m = 1;
    while (!D.isZero() && signAt(D, V.x, V.y) == 0) { D = D.dY(); ++m; }
    if (D.isZero()) throw CadError("a curve contains the vertical line through a vertex");
    const bool hasL = w > 0, hasR = w + 1 < (int)walls.size();
    const Q gl = hasL ? AlgReal::between(walls[w - 1], walls[w]) : X0, gr = hasR ? AlgReal::between(walls[w], walls[w + 1]) : X1;
    // The box is [x - dx, x + dx] x [y - dy, y + dy]. For a given height the curve leaves through the left and right
    // sides only when the box is narrow enough (think of a vertical tangent: width ~ height^2), so dx shrinks faster.
    // The ends of the box are taken as the shortest rationals in a margin outside the enclosure of the vertex: the
    // polynomials on its sides are then cheap to count roots of (long box ends made this the slowest step of all).
    auto below = [](const Q& v, const Q& d) { return AlgReal::simplestBetween(v - d, v - d * Q::half()); };
    auto above = [](const Q& v, const Q& d) { return AlgReal::simplestBetween(v + d * Q::half(), v + d); };
    // One height of the box (half-height dy), its half-width going down from dx0 by the factor `narrower`. Every box
    // that is accepted is certified (D has no zero on it, the curve does not leave through its top or bottom), so the
    // sizes are only the order of a search: they decide how long it takes, never what comes out.
    // Returns 1: found (a and n are set). 0: D may have a zero in the box - a lower one is needed. -1: D has none, but
    // at every width the curve still met the top or the bottom.
    auto tryBox = [&](const Q& dy, const Q& dx0, const Q& narrower) {
      Q dx = dx0;
      for (int jt = 0; jt < 48; ++jt, dx = dx * narrower) {  // (a tangent of high order needs width ~ height^k)
        Q xl = V.x.lo(), xh = V.x.hi(), yl = V.y.lo(), yh = V.y.hi();
        for (int k = 0; k < 100000 && (xh - xl > dx || yh - yl > dy || (hasL && !(gl < xl)) || (hasR && !(xh < gr))); ++k) { V.x.tighten(); V.y.tighten(); xl = V.x.lo(); xh = V.x.hi(); yl = V.y.lo(); yh = V.y.hi(); }
        Q xa = below(xl, dx), xb = above(xh, dx);
        if (!hasL) xa = X0; else if (xa < gl) xa = gl;
        if (!hasR) xb = X1; else if (gr < xb) xb = gr;
        const Q ra = below(yl, dy), rb = above(yh, dy);
        if (!excludesZero(rangeOn(D, QI{xa, xb}, QI{ra, rb}))) { if (jt >= 2) return 0; continue; }  // (a lower box is needed, not only a narrower one)
        if (!noRootClosed(F.atY(ra), xa, xb) || !noRootClosed(F.atY(rb), xa, xb)) continue;
        const Q x0 = side == 0 ? xa : xb;
        const Poly g = F.atX(x0);
        const Q lo = ra < Y0 ? Y0 : ra, hi = Y1 < rb ? Y1 : rb;
        n = rootsInOpen(g, lo, hi);
        a = rootsInOpen(g, Y0, lo) + ((Y0 < lo && g.signAt(lo) == 0) ? 1 : 0);
        return 1;
      }
      return -1;
    };
    // The plain search: heights 2^-3 ... 2^-62, widths from the height down by factors of 8. `whole`: go on to lower
    // boxes after one in which all widths failed (there the other search is the likely one; see below).
    auto plain = [&](bool whole) { Q dy = Q(1) / Q(8); for (int it = 0; it < 60; ++it, dy = dy * Q::half()) { const int r = tryBox(dy, dy, Q(1, 8)); if (r > 0) return true; if (r < 0 && !whole) return false; } return false; };
    if (plain(false)) return;
    // Not found: D (the first derivative in y that is not zero in the vertex - decided exactly, above) is very small
    // there. The vertex lies next to a point in which the curve turns back, or two such points are about to merge.
    // (A plane that misses the axis of a cylinder or a torus by one rounding, 1e-19, gives such vertices; real parts
    // cut through the middle of their bounding box have them.) D keeps its sign only in a box of about the size
    // e = |D(vertex)|, and the curve, x - x0 ~ e * (y - y0)^m there, leaves such a box through its top and bottom
    // unless the box is narrower than e * height^m. So: enclose D(vertex) away from zero (in boxes with short ends
    // around the enclosure of the vertex), start with the height e, and let the width go down by the factor `height`
    // instead of 8. No tolerance in this: e only says where the search starts, the box that is accepted is certified.
    Q e, tw = Q(BigInt(1), BigInt::pow2(64));
    for (int it = 0;; ++it, tw = tw * tw) {
      if (it >= 12) throw CadError("no isolating box found for a vertex");
      for (int k = 0; k < 100000 && (V.x.hi() - V.x.lo() > tw || V.y.hi() - V.y.lo() > tw); ++k) { V.x.tighten(); V.y.tighten(); }
      const QI r = rangeOn(D, QI{below(V.x.lo(), tw), above(V.x.hi(), tw)}, QI{below(V.y.lo(), tw), above(V.y.hi(), tw)});
      if (excludesZero(r)) { e = r.lo.sign() > 0 ? r.lo : Q(0) - r.hi; break; }
    }
    e = AlgReal::simplestBetween(e * Q::half(), e);
    { Q dy = e < Q(1, 8) ? e : Q(1, 8); for (int it = 0; it < 60; ++it, dy = dy * Q::half()) if (tryBox(dy, dy * e, dy) > 0) return; }
    if (plain(true)) return;
    throw CadError("no isolating box found for a vertex");
  }
};

// ---------------------------------------------------------------- the vertices of an arrangement, computed
// For the curves of `cad` (after setWindow): all common zeros of two curves, all turning and singular points
// (F = dF/dy = 0), all points of the curves on the vertical lines, and the corners of the window - those inside the
// closed window, each point once. This is the plain way (exact comparisons between points from different systems);
// the Boolean organises the same differently where points are shared between surfaces.
inline void addVertex(std::vector<CadVertex>& vs, const Pt2& p) {
  const double px = p.x.toDouble(), py = p.y.toDouble();
  for (CadVertex& v : vs) {
    if (std::fabs(v.x.toDouble() - px) > 1e-9 * (1 + std::fabs(px)) || std::fabs(v.y.toDouble() - py) > 1e-9 * (1 + std::fabs(py))) continue;
    if (AlgReal::cmp(v.xw, p.xw) == 0 && AlgReal::cmp(v.y, p.y) == 0) return;
  }
  CadVertex v; v.x = p.x; v.y = p.y; v.xw = p.xw; v.id = (int)vs.size(); vs.push_back(std::move(v));
}
inline void computeVertices(Cad& cad) {
  const int nC = (int)cad.curves.size();
  auto inside = [&](const Pt2& p) { return p.xw.cmp(cad.X0) >= 0 && p.xw.cmp(cad.X1) <= 0 && p.y.cmp(cad.Y0) >= 0 && p.y.cmp(cad.Y1) <= 0; };
  auto add = [&](const std::vector<Pt2>& pts) { for (const Pt2& p : pts) if (inside(p)) addVertex(cad.verts, p); };
  for (const Q& x : {cad.X0, cad.X1}) for (const Q& y : {cad.Y0, cad.Y1}) { Pt2 p; p.x = p.xw = AlgReal(x); p.y = AlgReal(y); addVertex(cad.verts, p); }
  for (int i = 0; i < nC; ++i) {
    if (cad.curves[i].degY() >= 1) add(solveSystem(cad.curves[i], cad.curves[i].dY()));
    for (int j = i + 1; j < nC; ++j) add(solveSystem(cad.curves[i], cad.curves[j]));
    for (const AlgReal& a : cad.verticals) {
      if (a.isRational()) { for (AlgReal& y : AlgReal::roots(cad.curves[i].atX(a.lo()))) { Pt2 p; p.x = p.xw = a; p.y = y; if (inside(p)) addVertex(cad.verts, p); } continue; }
      throw CadError("computeVertices: vertical lines at irrational x need their polynomial (use solveSystem with it)");
    }
  }
}

}  // namespace geonel::exact
