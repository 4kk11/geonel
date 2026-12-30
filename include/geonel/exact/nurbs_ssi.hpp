// nurbs_ssi.hpp — the intersection curve of two rational Bezier patches, with a proof of its topology (M5, N3: first step).
//
// Two patches P(u, v) and Q(s, t) over [0, 1]^2. Their intersection is the zero set of
//     F(u, v, s, t) = N_P(u, v) W_Q(s, t) - N_Q(s, t) W_P(u, v)      (three polynomials; the weights W are positive)
// in the box [0, 1]^4. General patches have no usable implicit equation (a bicubic one has degree 18), so nothing here
// is solved in closed form. Instead every statement about the curve is PROVED with interval arithmetic:
//
//   - a point is "a box in which the system has exactly one root" (Krawczyk's test: K(X) inside the interior of X, and
//     the contraction |I - C J(X)| < 1; existence by Brouwer, uniqueness by the mean value theorem);
//   - a piece of the curve is "a tube": a box  [a, b] x Y  in which, for EVERY value of one coordinate in [a, b], there
//     is exactly one point of the curve (the same test with that coordinate as an interval parameter). The curve in
//     the tube is then one arc, a graph over that coordinate, and every root known to lie in the box is on that arc;
//   - nothing is missed: every component of the curve either ends on the boundary of the box (a point of an edge of
//     one patch on the other patch: a square system, 3 unknowns) or is closed and then has a point where one chosen
//     coordinate turns (F = 0 and the minor of the Jacobian without that coordinate = 0: a square system, 4 unknowns).
//     Both systems are solved COMPLETELY by subdivision: every box is either proved empty or proved to hold one root.
//     The arcs are then followed with tubes from these points to these points.
//
// No tolerance decides anything. Doubles appear as (a) the endpoints of intervals rounded outwards, (b) the midpoints
// and the approximate inverse matrix of Krawczyk's test, whose values affect only whether a proof succeeds. Where no
// proof is found within the budget - the surfaces touch, the curve has a singular point, the curve passes through a
// corner of a patch - Unsupported is thrown. A wrong topology is not returned.
//
// What this is not yet: the points are boxes, not numbers of the kernel (AlgReal); two points found separately are
// never compared for equality. Joining the curves of many patches into the edges of a solid is the next step.
#pragma once
#include "nurbs.hpp"
#include "nurbs_cut.hpp"
#include "nurbs_solid.hpp"
#include "nurbs_edgeon.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <vector>

namespace geonel::exact {

struct SsiNode {
  int kind = 0;   // 0: the curve crosses the boundary of the box here (an edge of one patch), 1: a turning point,
                  // 2: a point given by the caller (SsiOptions::extraNodes: where the curve meets a third surface); coord is the caller's number for it
  int coord = 0;  // kind 0: the coordinate that is fixed (0 = u, 1 = v of P; 2 = s, 3 = t of Q); kind 1: the one that turns (4, 5: a general linear function)
  int side = 0;   // kind 0: the fixed value, 0 or 1
  Iv x[4];        // the point: a box with exactly one point of the curve of this kind in it
  Iv unique[4];   // a larger box in which it is still the only one (used to prove that a point found again is this one)
  int coord2 = -1, side2 = 0, cross = -1;  // kind 0, a point where an edge of P crosses an edge of Q: the second fixed coordinate (of the other patch), and EdgeCross::id.
                                           // cross == -2: a corner of one patch on the other patch (coord and coord2 are the two coordinates of that corner)
                                           // cross == -3 (seam != 0 only): an end of the edge that lies in the other, flat patch, on a side of that patch
                                           //   (coord: the edge's fixed coordinate, coord2: the flat patch's; the edge's own parameter is exactly 0 or 1 in x)
  int seam = 0;   // 1: a node of a curve that IS a side of one of the two patches, lying in the other, flat one (SsiCurve::seamOf);
                  // 2: the same curve seen from the patch across that side: there for that patch's own map, never joined to other curves
  // (seamEnd only, a rim of a flush face - rimPair) cross == -5: the end of the edge that runs here - a corner of its patch -
  // lies on the side coord = side of the other, flat patch; cross == -6: the edge passes through a corner of the flat patch
  // and enters or leaves it there (coord: the flat patch's first coordinate; both of its coordinates are exact in x);
  // cross == -7: the end of the edge - a corner of its patch - is a corner of the flat patch (all four coordinates exact).
  // In both the fixed coordinate of the edge is coord2 = side2, as for every end of a run.
  bool seamEnd = false;  // kind 0 with coord2 >= 0: the curve does not enter the box here - it runs along the side coord2 = side2
                         // (an edge of one patch that lies on the other patch) and this point is where that run ends
  // A node of two flat patches (nssi_detail::flatPair): the point is a rational point, known exactly, and so is where
  // it lies on each of the two patches - onP / onQ: 0..3: inside that side of the patch (as nsolid_detail::side numbers
  // them), 4..7: in the corner 0..3 (where side 0..3 starts), 8: inside the patch. (-1: not such a node.)
  // The kinds above are filled in as the search would fill them, and two more exist only here:
  // cross == -8: a corner of one patch inside a side of the other (coord = side: that side's fixed coordinate; coord2 =
  //   side2: the first coordinate of the patch with the corner); cross == -9: a corner of P in a corner of Q (coord: u, coord2: s).
  // (seam == 1, two flat patches) cross == -10: the edge passes through a corner of the flat patch and leaves it there
  // (the edge's own parameter inside (0, 1); both coordinates of the flat patch exact); cross == -11: an end of the
  // edge in a corner of the flat patch (all four exact).
  bool exact = false; V3 X; int onP = -1, onQ = -1;
};
// A point where an edge of one patch crosses an edge of the other: found exactly (two rational curves in space; the
// kernel's algebraic numbers), given here by its parameters on the two edges (each edge's own parameter, running as
// nsolid_detail::side lists its control points) as intervals, and a number that is the same wherever the same point of
// the same two edge curves is meant.
struct EdgeCross { Iv tauP, tauQ; int id = -1; int endP = 0, endQ = 0; };  // endP / endQ: -1 / +1: the point is exactly the start / the end of that edge (0: neither)
struct SsiCurve {
  bool closed = false;
  std::vector<int> nodes;                       // in order along the curve; a closed one does not repeat its first node
  bool along = true;                            // the order of the nodes follows the direction field of the curve (curveDirection)
  std::vector<int> nodeSample;                  // per node: its place among the samples (samples[nodeSample[i]] is node nodes[i])
  std::vector<std::array<double, 4>> samples;   // approximate points along it, for display only
  int seam = -1;                                // >= 0: the curve is a piece of an edge of one patch that lies on the other patch;
                                                // 2 * coordinate + side of that edge in the box (it does not enter the box's interior)
  // A curve that is (a piece of) a side of one of the two patches, lying in the other patch, which is flat, the first
  // crossing the plane there (SsiOptions::edgeOnPlane). It is no chord of the patch whose side it is.
  int seamOf = -1;      // 0: a side of P, 1: a side of Q
  int seamSide = -1;    // which side (as nsolid_detail::side numbers them)
  int seamSign = 0;     // +1: the patch whose side it is lies on the side of the flat patch to which that patch's X_s x X_t points; -1: on the other
  bool shadow = false;  // the copy for the patch across the side (its nodes have seam == 2)
  bool touching = false;  // the patch across the side lies on the same side of the flat patch: the surface touches the flat patch along the edge and does not cross it
  bool dense = false;     // the samples are as dense as the faces need them (two flat patches: nssi_detail::flatPair, rimCurves): no points are put between them
};
// A piece of an edge of one patch that lies on the other patch, proved (see nssi_detail::seamRun).
struct SeamRun {
  int coord = 0, side = 0;     // the edge: this coordinate of the box fixed at this value
  double lo = 0, hi = 0;       // the piece of the edge's own coordinate that the tubes cover
  int points = 0;              // exact points used in the proof
  std::vector<std::array<Iv, 4>> tubes;  // on the face coord = side: the zeros of the system in each of these boxes are exactly the edge's points
  std::vector<std::array<Iv, 4>> zones;  // the same boxes made thick in `coord`: all zeros of the system in them (the face or not) are the edge's points
  std::vector<std::array<double, 4>> samples;  // points along it, in order of the edge's coordinate
};
// What intersectPatches finds of two patches before it follows any curve - the points on the eight sides, the pieces
// of sides that lie on the other patch, the turning points: the two complete searches, which is where nearly all of
// its time goes (measured on a real part, 2026-12-11: 96 %) - kept with the result, so that the same two patches asked
// again with other points on their curves (SsiOptions::extraNodes; tb.hpp, retrace) are not searched a second time.
// None of it depends on those points: the searches never read them. It does depend on the two patches, on the
// numbers of the options that the searches read, on the frame the equations are written in (part[0]: with the frame
// of the pair, part[1]: without - intersectPatches asks without where the first refuses) and, where an edge of one
// patch crosses an edge of the other on the curve, on who gave the crossings (SsiOptions::edgeCrossings): each of
// these is written down here and compared before anything is taken from it (nssi_detail::frontFits).
struct SsiFront {
  struct Part {
    bool have = false;    // the searches ended: nodes (kinds 0 and 1, in the order found), runs, boxes
    bool gaveUp = false;  // the searches refused (Unsupported) - they would again
    bool local = false;   // the crossings of two edges were asked for, and computed here (no SsiOptions::edgeCrossings): for a caller without one only
    std::vector<SsiNode> nodes; std::vector<SeamRun> runs; int boxes = 0;
  };
  std::vector<double> patches;  // the two patches: degrees, and the enclosure of every coordinate of every control point
  int turnCoord = -1, maxBoxes = 0, maxTubes = 0; double minWidth = 0, minStep = 0;
  Part part[2];
};
struct PatchIntersection {
  std::vector<SsiNode> nodes;
  std::vector<SsiCurve> curves;
  int tubes = 0, boxes = 0;  // work done: tubes of the tracing, boxes of the two complete searches
  std::shared_ptr<const SsiFront> front;  // (for asking the same two patches again: SsiOptions::known. Empty where nothing may be kept.)
};
// The tubes of one arc as it was followed (SsiOptions::tubesOut): from the node `from` in the direction `dir` (1: with
// the field) to the node `to`. Every box (u, v, s, t) holds the piece of the curve that one tube proved to be one arc
// (the coordinate the tube runs along over its whole length, the other three in Krawczyk's box); the arc between the
// two nodes lies in their union (each tube holds the piece from the point it starts at to the point it ends at, the
// first starts at the node `from`, the last ends at the node `to`).
struct SsiArcTubes { int from = -1, dir = 0, to = -1; std::vector<std::array<Iv, 4>> boxes; };
struct SsiOptions {
  int turnCoord = -1;         // 0..3: close the search with the turning points of this coordinate; -1: with those of a general
                              // linear function of the four (every choice gives the same curves)
  bool bothWays = false;      // follow every arc from both of its ends and require the two to agree (a self-check)
  int maxBoxes = 400000;      // budget of the complete searches
  int maxTubes = 200000;      // budget of the tracing
  double minWidth = 1e-9;     // a box of the searches narrower than this without a proof: give up
  double minStep = 1e-9;      // a tube shorter than this without a proof: give up
  // the crossings of side sideP of P with side sideQ of Q (sides as nsolid_detail::side numbers them). Empty function:
  // they are computed here when needed (intersectSurfaces supplies one, so that the four pairs of patches around such
  // a point speak of the same point).
  std::function<std::vector<EdgeCross>(int sideP, int sideQ)> edgeCrossings;
  // points known to lie on the curve of the two patches (x: a box with one such point; kind 2): the tracing stops at
  // them like at its own points, so that they appear in the curves in their place
  std::vector<SsiNode> extraNodes;
  // intersectSurfaces: pairs of patches (a of the first surface, b of the second) that the caller has PROVED to have no
  // common point: they are not searched, their curve is empty. Empty function: every pair is searched.
  std::function<bool(int a, int b)> noCurve;
  // intersectSurfaces: a side of a patch that lies in a flat patch of the other surface, the first surface crossing
  // that plane along it, is given as a curve of its own kind (SsiCurve::seamOf) instead of being refused. Off by
  // default: whoever turns it on must know such curves (booleanMany does).
  bool edgeOnPlane = false;
  // (set by intersectSurfaces for rimPair) side k of P (which = 0) or of Q (which = 1) is, control point for control
  // point, a side of some patch of the other surface: an edge of the other solid itself. It runs inside none of that
  // solid's patches.
  std::function<bool(int which, int side)> sharedEdge;
  // intersectPatches: what an earlier call for THE SAME TWO PATCHES found before following the curves
  // (PatchIntersection::front): taken instead of searching again where it fits this call (the patches, the numbers
  // above, the frame, the crossings - compared, nssi_detail::frontFits); otherwise ignored. The result is the one of
  // a call without it, to the last bit.
  std::shared_ptr<const SsiFront> known;
  // intersectPatches: the tubes of every arc that is followed are written here (emptied first; what a call that
  // refuses leaves in it means nothing). Nothing here reads it, and the result is the same with or without it.
  // (Two flat patches are not followed: nothing is written for them.)
  std::vector<SsiArcTubes>* tubesOut = nullptr;
};

// (2026-12-20) The loops below that narrow an algebraic number until its double enclosure (AlgReal::approx) is narrower
// than 1e-13 never get there for a number of size 1/2 or more: the enclosure of a rational is its double +- 1e-13 of its
// size (Q::refresh), however narrow the exact interval. They then halve the exact interval 200 times at every call -
// and the interval is shared by every copy of the root and kept with the polynomial (AlgReal::roots), so that the next
// call for the same point starts from it: the ends grow by 200 bits a call and every call is slower than the last
// (measured, the crossing of the same two sides asked again and again by tbPointInSolid of a lens of two balls: 0.015 s
// the first call, 1.8 s the 120th, the ends 6,265 digits long). An exact interval narrower than 2^-260 of the number's
// size is narrow enough: no enclosure gets better by more. A call that starts from a root as it is isolated does what
// it did (200 halvings do not reach 2^-260 from an interval wider than 2^-60); the calls after it do at most 60 more.
// GEONEL_SSI_OLDREFINE in the environment: as before (to compare).
inline bool narrowEnough(const AlgReal& x) {
  static const bool old = std::getenv("GEONEL_SSI_OLDREFINE") != nullptr;
  return !old && !x.isRational() && x.relWidth() < std::ldexp(1.0, -260);
}
// (2026-12-21) The same growth, one step earlier. The third equation is checked at each common zero of the other two
// with signAt (bipoly.hpp): an evaluation in double intervals first and, while that cannot tell the sign, three rounds
// of AlgReal::tighten on both coordinates before the exact sign. At a point that IS on the patch the value is zero and
// no interval can ever tell - every call narrowed the two roots three times (up to 16 bits a time), on intervals that
// are shared by every copy of the root and kept with the polynomial (AlgReal::roots). Measured (tests_tb_step repeat:
// the plate with a countersink and a box, union + common part + difference again and again in one process): the ends
// of the 12 roots kept were 15,184 bits long after the first round and grew by 12,670 bits every round; a round took
// 1.1 s the first time and 99.6 s the eleventh (cornerCheck asks for the same four points for every vertex, surface
// and check).
// The double enclosure of a rational is its double -+ 1e-13 of its size (Q::refresh): once the exact interval of a root
// is narrower than 2^-80 of the root itself, narrowing it moves neither end of the double interval that the evaluation
// uses by more than a rounding, so the three rounds are skipped. What is returned is the same: a sign of the interval
// evaluation is a proof whenever it is given, and the exact sign (valueAt(F, x, y).sign()) is taken otherwise - how
// narrow the intervals are when it is taken changes its cost, never its value.
// (An interval that still holds zero has no size to compare with: 2^-260 of 1, as narrowEnough.)
// GEONEL_SSI_OLDSIGN in the environment: signAt as before (to compare).
inline bool doublesSeeNoFurther(const AlgReal& x) {
  if (x.isRational()) return true;
  const AlgReal r = x.baseRoot(); const Q lo = r.lo(), hi = r.hi();
  if (lo.sign() * hi.sign() <= 0) return x.relWidth() < std::ldexp(1.0, -260);
  const Q small = lo.sign() > 0 ? lo : Q(0) - hi;  // (the smaller of the two absolute values)
  return (hi - lo) * Q(BigInt::pow2(80), BigInt(1)) < small;
}
inline int signAtPoint(const BiPoly& F, const AlgReal& x, const AlgReal& y) {
  static const bool old = std::getenv("GEONEL_SSI_OLDSIGN") != nullptr;
  if (old) return signAt(F, x, y);
  if (F.isZero()) return 0;
  for (int it = 0; it < 3; ++it) {
    const Iv xi = x.approx(), yi = y.approx(); Iv r{0, 0};
    for (size_t j = F.c.size(); j-- > 0;) { Iv cj{0, 0}; for (size_t i = F.c[j].c.size(); i-- > 0;) cj = cj * xi + iv(F.c[j].c[i]); r = r * yi + cj; }
    const int s = sgn(r);
    if (s != 2) return s;
    const bool nx = doublesSeeNoFurther(x), ny = doublesSeeNoFurther(y);
    if (nx && ny) break;
    if (!nx) x.tighten();
    if (!ny) y.tighten();
  }
  return valueAt(F, x, y).sign();
}
// The parameters at which a patch passes through a given point (homogeneous, rational), exactly: the common zeros of
// N_c(s, t) x_w - x_c W(s, t), c = 0, 1, 2, in the square. tauP holds s, tauQ holds t. Throws Unsupported when the test
// is degenerate (the point lies on a whole curve of the patch's parameter plane: a pole).
// (pad: also the points this far outside the square, on the same polynomial surface. box = {s lo, s hi, t lo, t hi}: the
// caller only asks whether the point lies in that box - each parameter is narrowed just until it is inside or outside it.
// Narrowing an algebraic number to 1e-13 is by far the slowest step when the point's coordinates have long denominators.)
inline std::vector<Pt2> pointOnPatchExact(const BezierPatch& B, const H4& X, const Q& pad = Q(0), const double* box = nullptr) {
  using ncut_detail::Unsupported;
  const auto pw = B.power(); BiPoly f[3];
  for (int c = 0; c < 3; ++c) {
    std::vector<Poly> rows;  // coefficient of t^b: a polynomial in s
    for (int b = 0; b <= B.dv; ++b) { std::vector<Q> cs; for (int a = 0; a <= B.du; ++a) cs.push_back(pw[c][a][b] * X[3] - X[c] * pw[3][a][b]); rows.push_back(Poly(cs)); }
    f[c] = BiPoly(rows);
  }
  int zeros = 0; for (int k = 0; k < 3; ++k) zeros += f[k].isZero();
  if (zeros >= 2) throw Unsupported("a point on a patch: the test is degenerate");
  std::vector<Pt2> out; static const int pairs[3][3] = {{0, 1, 2}, {0, 2, 1}, {1, 2, 0}};
  for (int t = 0; t < 3; ++t) {
    const BiPoly& F = f[pairs[t][0]]; const BiPoly& G = f[pairs[t][1]]; const BiPoly& H = f[pairs[t][2]];
    if (F.isZero() || G.isZero()) continue;
    std::vector<Pt2> pts; try { pts = solveSystem(F, G); } catch (const NotCoprime&) { continue; } catch (const std::runtime_error&) { continue; }  // (the exact solver gave up on this pair of equations: another pair, or the test is refused)
    for (Pt2& p : pts) {
      if (p.x.cmp(Q(0) - pad) < 0 || p.x.cmp(Q(1) + pad) > 0 || p.y.cmp(Q(0) - pad) < 0 || p.y.cmp(Q(1) + pad) > 0) continue;
      if (!H.isZero() && signAtPoint(H, p.x, p.y) != 0) continue;
      for (int it = 0; it < 200; ++it) { const Iv i = p.x.approx(); if (i.hi - i.lo < 1e-13 || narrowEnough(p.x) || (box && ((i.lo >= box[0] && i.hi <= box[1]) || i.hi < box[0] || i.lo > box[1]))) break; p.x.refine(); }
      for (int it = 0; it < 200; ++it) { const Iv i = p.y.approx(); if (i.hi - i.lo < 1e-13 || narrowEnough(p.y) || (box && ((i.lo >= box[2] && i.hi <= box[3]) || i.hi < box[2] || i.lo > box[3]))) break; p.y.refine(); }
      out.push_back(p);
    }
    return out;
  }
  throw Unsupported("a point on a patch: the test is degenerate");
}
inline std::vector<EdgeCross> pointOnPatch(const BezierPatch& B, const H4& X, const Q& pad = Q(0), const double* box = nullptr) {
  std::vector<EdgeCross> out;
  for (const Pt2& p : pointOnPatchExact(B, X, pad, box)) { EdgeCross e; e.id = (int)out.size(); e.tauP = p.x.approx(); e.tauQ = p.y.approx(); out.push_back(e); }
  return out;
}

// The points in which two rational Bezier curves in space meet, exactly. Throws Unsupported when they share an arc.
inline std::vector<EdgeCross> edgeCrossings(const std::vector<H4>& a, const std::vector<H4>& b) {
  using ncut_detail::Unsupported;
  auto power = [](const std::vector<H4>& c, int k) {  // coordinate k as a polynomial in the parameter
    const int n = (int)c.size() - 1; std::vector<Q> out(n + 1);
    for (int m = 0; m <= n; ++m) { Q sum; for (int i = 0; i <= m; ++i) { const Q t = nurbs_detail::binom(m, i) * c[i][k]; sum = ((m - i) % 2) ? sum - t : sum + t; } out[m] = sum * nurbs_detail::binom(n, m); }
    return Poly(out);
  };
  BiPoly f[3];
  for (int k = 0; k < 3; ++k) f[k] = BiPoly::ofX(power(a, k)) * BiPoly::ofY(power(b, 3)) - BiPoly::ofY(power(b, k)) * BiPoly::ofX(power(a, 3));
  int zeros = 0; for (int k = 0; k < 3; ++k) zeros += f[k].isZero();
  if (zeros >= 2) throw Unsupported("two edges overlap, or the test of their crossing is degenerate");
  std::vector<EdgeCross> out;
  static const int pairs[3][3] = {{0, 1, 2}, {0, 2, 1}, {1, 2, 0}};
  for (int t = 0; t < 3; ++t) {
    const BiPoly& F = f[pairs[t][0]]; const BiPoly& G = f[pairs[t][1]]; const BiPoly& H = f[pairs[t][2]];
    if (F.isZero() || G.isZero()) continue;
    std::vector<Pt2> pts;
    try { pts = solveSystem(F, G); } catch (const NotCoprime&) { continue; } catch (const std::runtime_error&) { continue; }  // (the exact solver gave up on this pair of equations: another pair, or the test is refused)
    for (Pt2& p : pts) {
      if (p.x.cmp(Q(0)) < 0 || p.x.cmp(Q(1)) > 0 || p.y.cmp(Q(0)) < 0 || p.y.cmp(Q(1)) > 0) continue;
      if (!H.isZero() && signAtPoint(H, p.x, p.y) != 0) continue;
      EdgeCross e; e.id = (int)out.size();
      for (int it = 0; it < 200; ++it) { const Iv i = p.x.approx(); if (i.hi - i.lo < 1e-13 || narrowEnough(p.x)) break; p.x.refine(); }
      for (int it = 0; it < 200; ++it) { const Iv i = p.y.approx(); if (i.hi - i.lo < 1e-13 || narrowEnough(p.y)) break; p.y.refine(); }
      e.tauP = p.x.approx(); e.tauQ = p.y.approx();
      e.endP = p.x.cmp(Q(0)) == 0 ? -1 : p.x.cmp(Q(1)) == 0 ? 1 : 0; e.endQ = p.y.cmp(Q(0)) == 0 ? -1 : p.y.cmp(Q(1)) == 0 ? 1 : 0;
      out.push_back(e);
    }
    return out;
  }
  throw Unsupported("two edges overlap, or the test of their crossing is degenerate");
}



namespace nssi_detail {
using ncut_detail::Unsupported;
// Where the time of intersectPatches goes (for a tool; measured only while `on` is set - tb.hpp, GEONEL_TBPROF - and never
// read by the kernel): 0 the eight sides, 1 the turning points, 2 following the curves, 3 the exact crossings of two sides.
struct SsiProf { bool on = false; double t[4] = {0, 0, 0, 0}; long long n[4] = {0, 0, 0, 0}; };
inline SsiProf& ssiProf() { static SsiProf p; return p; }
struct SsiTick { int k; bool on; std::chrono::steady_clock::time_point t0;
  explicit SsiTick(int slot) : k(slot), on(ssiProf().on) { if (on) t0 = std::chrono::steady_clock::now(); }
  void end() { if (on) { ssiProf().t[k] += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); ++ssiProf().n[k]; on = false; } }
  ~SsiTick() { end(); } };
// ---- SsiFront: what is kept, and when it may be taken
// (ssiKeepFront() off: nothing is taken from SsiOptions::known - every call searches, as before 2026-12-11. For the tests that compare the two.)
inline bool& ssiKeepFront() { static bool on = true; return on; }
inline long long& ssiFrontTaken() { static long long n = 0; return n; }  // (how often a search was not made a second time: for the tests and the tools)
inline std::vector<double> frontPatches(const BezierPatch& Pb, const BezierPatch& Qb) {
  std::vector<double> v; v.reserve(8 * (Pb.h.size() + Qb.h.size()) + 4);
  for (const BezierPatch* B : {&Pb, &Qb}) { v.push_back(B->du); v.push_back(B->dv); for (const H4& h : B->h) for (int c = 0; c < 4; ++c) { v.push_back(h[c].lo); v.push_back(h[c].hi); } }
  return v;
}
inline std::shared_ptr<SsiFront> frontNew(const BezierPatch& Pb, const BezierPatch& Qb, const SsiOptions& opt) {
  auto F = std::make_shared<SsiFront>(); F->patches = frontPatches(Pb, Qb);
  F->turnCoord = opt.turnCoord; F->maxBoxes = opt.maxBoxes; F->maxTubes = opt.maxTubes; F->minWidth = opt.minWidth; F->minStep = opt.minStep; return F;
}
// the front `opt.known`, if it is one of these two patches and of these options (the numbers the searches read)
inline std::shared_ptr<const SsiFront> frontFits(const BezierPatch& Pb, const BezierPatch& Qb, const SsiOptions& opt) {
  const std::shared_ptr<const SsiFront>& F = opt.known;
  if (!F || !ssiKeepFront() || F->turnCoord != opt.turnCoord || F->maxBoxes != opt.maxBoxes || F->maxTubes != opt.maxTubes || F->minWidth != opt.minWidth || F->minStep != opt.minStep) return nullptr;
  if (F->patches != frontPatches(Pb, Qb)) return nullptr;
  return F;
}
// (what a part says holds for this caller: one made with crossings computed here is for a caller without crossings of its own)
inline bool frontPartFor(const SsiFront::Part& p, const SsiOptions& opt) { return !p.local || !opt.edgeCrossings; }
struct FrontTrace { bool asked = false; std::shared_ptr<const SsiFront> front; bool done = false; };  // of one call of intersectPatchesIn: were crossings of edges asked for; the front, once the searches have ended

// An interval of doubles, rounded outwards like Iv of num.hpp, with one difference: an exact zero stays an exact zero
// (0 * x = 0, x + 0 = x). Control nets are full of exact zeros (the second derivative of a coordinate that is linear in
// a parameter, ...); widened by one ulp each they become denormal numbers, and arithmetic on those is slower by orders
// of magnitude.
struct Z { double lo, hi; };
inline bool isZ(const Z& a) { return a.lo == 0 && a.hi == 0; }
inline bool fin(const Z& a) { return std::isfinite(a.lo) && std::isfinite(a.hi); }
inline Z zAll() { return {-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()}; }
// outward rounding without nextafter: a double operation is off by at most half an ulp (at most 2^-53 of the result,
// or 2^-1075 where the result is denormal); the step taken here is larger than twice that, so that the rounding of the
// step itself is covered too
inline double lower(double x) { return x - (std::fabs(x) * 2.3e-16 + 1e-300); }
inline double upper(double x) { return x + (std::fabs(x) * 2.3e-16 + 1e-300); }
inline Z operator+(const Z& a, const Z& b) { if (isZ(b)) return a; if (isZ(a)) return b; if (!fin(a) || !fin(b)) return zAll(); return {lower(a.lo + b.lo), upper(a.hi + b.hi)}; }
inline Z operator-(const Z& a, const Z& b) { if (isZ(b)) return a; if (isZ(a)) return {-b.hi, -b.lo}; if (!fin(a) || !fin(b)) return zAll(); return {lower(a.lo - b.hi), upper(a.hi - b.lo)}; }
inline Z operator*(const Z& a, const Z& b) {
  if (isZ(a) || isZ(b)) return {0.0, 0.0};
  if (!fin(a) || !fin(b)) return zAll();
  const double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
  return {lower(std::min(std::min(p1, p2), std::min(p3, p4))), upper(std::max(std::max(p1, p2), std::max(p3, p4)))};
}
// a times the number t
inline Z times(const Z& a, double t) {
  if (t == 0 || isZ(a)) return {0.0, 0.0};
  if (t == 1) return a;
  if (!fin(a) || !std::isfinite(t)) return zAll();
  return t > 0 ? Z{lower(a.lo * t), upper(a.hi * t)} : Z{lower(a.hi * t), upper(a.lo * t)};
}
inline int sgn(const Z& a) { if (a.lo > 0) return 1; if (a.hi < 0) return -1; return 2; }
inline Z zOf(const Q& x) { return {x.lo, x.hi}; }
inline Z zOf(const Iv& x) { return {x.lo, x.hi}; }
inline Z thin(double x) { return {x, x}; }
inline double mid(const Z& a) { return 0.5 * (a.lo + a.hi); }
inline double wid(const Z& a) { return a.hi - a.lo; }
inline bool within(const Z& a, const Z& b) { return a.lo >= b.lo && a.hi <= b.hi; }           // a inside b
inline bool strictlyWithin(const Z& a, const Z& b) { return a.lo > b.lo && a.hi < b.hi; }     // a inside the interior of b
inline bool apart(const Z& a, const Z& b) { return a.hi < b.lo || b.hi < a.lo; }
inline bool hasZero(const Z& a) { return a.lo <= 0 && a.hi >= 0; }

// a polynomial in tensor Bernstein form on [0, 1]^2, with interval coefficients that enclose the exact rational ones
struct Poly2 { int du = 0, dv = 0; std::vector<Z> c; };

const int MAXDEG = 15;  // of a patch, in each direction
// the control points of the restriction of a Bernstein polynomial (coefficients r[0], r[stride], ..., degree n) to
// [a, b]: blossoms f(a^(n-k), b^k). 1 - a is rounded: the pair (1 - a, a) is then not exactly a pair of weights that
// add up to one, so the weight of the left point is taken as an interval around 1 - a.
inline void restrict1(Z* r, int stride, int n, double a, double b) {
  if (n == 0) return;
  const Z ca = thin(1.0) - thin(a), cb = thin(1.0) - thin(b);
  Z out[MAXDEG + 1], w[MAXDEG + 1];
  const int last = a == b ? 0 : n;
  for (int k = 0; k <= last; ++k) {
    for (int j = 0; j <= n; ++j) w[j] = r[j * stride];
    for (int m = 0; m < n; ++m) { const bool useA = m < n - k; for (int j = 0; j + m < n; ++j) w[j] = useA ? w[j] * ca + times(w[j + 1], a) : w[j] * cb + times(w[j + 1], b); }
    out[k] = w[0];
  }
  for (int k = 0; k <= n; ++k) r[k * stride] = out[a == b ? 0 : k];
}
// the range of p over U x V: the hull of the control points of its restriction (the convex hull property)
inline Z rangeOn(const Poly2& p, const Z& U, const Z& V) {
  const int nu = p.du + 1, nv = p.dv + 1;
  if (nu == 1 && nv == 1) return p.c[0];
  Z g[(MAXDEG + 1) * (MAXDEG + 1)];
  for (int i = 0; i < nu * nv; ++i) g[i] = p.c[i];
  for (int i = 0; i < nu; ++i) restrict1(g + (size_t)i * nv, 1, p.dv, V.lo, V.hi);
  for (int j = 0; j < nv; ++j) restrict1(g + j, nv, p.du, U.lo, U.hi);
  Z out{std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
  for (int i = 0; i < nu * nv; ++i) { if (!fin(g[i])) return zAll(); out.lo = std::min(out.lo, g[i].lo); out.hi = std::max(out.hi, g[i].hi); }
  return out;
}

// The box of a rational patch over U x V in space: the hull of the control points N_k / W_k of its restriction (the
// convex hull property of rational Bezier patches with positive weights). False when a weight of the restriction is
// not proved positive (a box beyond the square): then nothing is claimed.
inline bool boxInSpace(const Poly2 f[4], const Z& U, const Z& V, Z out[3]) {
  const int nu = f[0].du + 1, nv = f[0].dv + 1;
  Z g[4][(MAXDEG + 1) * (MAXDEG + 1)];
  for (int c = 0; c < 4; ++c) {
    for (int i = 0; i < nu * nv; ++i) g[c][i] = f[c].c[i];
    for (int i = 0; i < nu; ++i) restrict1(g[c] + (size_t)i * nv, 1, f[c].dv, V.lo, V.hi);
    for (int j = 0; j < nv; ++j) restrict1(g[c] + j, nv, f[c].du, U.lo, U.hi);
  }
  for (int c = 0; c < 3; ++c) out[c] = Z{std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
  for (int i = 0; i < nu * nv; ++i) {
    const Z& w = g[3][i]; if (!(w.lo > 0) || !fin(w)) return false;
    const Z inv{lower(1.0 / w.hi), upper(1.0 / w.lo)};
    for (int c = 0; c < 3; ++c) { const Z x = g[c][i] * inv; if (!fin(x)) return false; out[c].lo = std::min(out[c].lo, x.lo); out[c].hi = std::max(out[c].hi, x.hi); }
  }
  return true;
}

// one patch, ready for interval evaluation: each homogeneous coordinate and its partial derivatives up to order two,
// as Bernstein polynomials whose coefficients were computed exactly (differences of control points) and then enclosed
struct IPatch { Poly2 f[4], u[4], v[4], uu[4], uv[4], vv[4]; };
using Grid = std::vector<std::vector<Q>>;
inline Grid diffU(const Grid& g) {
  const int n = (int)g.size() - 1, m = (int)g[0].size(); if (n == 0) return Grid(1, std::vector<Q>(m));
  Grid r(n, std::vector<Q>(m)); for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) r[i][j] = (g[i + 1][j] - g[i][j]) * Q(n); return r;
}
inline Grid diffV(const Grid& g) {
  const int n = (int)g.size(), m = (int)g[0].size() - 1; if (m == 0) return Grid(n, std::vector<Q>(1));
  Grid r(n, std::vector<Q>(m)); for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) r[i][j] = (g[i][j + 1] - g[i][j]) * Q(m); return r;
}
inline Poly2 enclose(const Grid& g) {
  Poly2 p; p.du = (int)g.size() - 1; p.dv = (int)g[0].size() - 1;
  for (const auto& row : g) for (const Q& x : row) p.c.push_back(zOf(x));
  return p;
}
// A frame for the equations of two patches: the patches are prepared as M (N - c W) instead of N (c a rational point,
// M a rational matrix with a positive determinant). The system F = N_P W_Q - N_Q W_P becomes M F - the same zeros,
// the same rank of its Jacobian everywhere, and the same direction of the curve (the tangent is multiplied by det M
// > 0): every statement proved about M F is the statement about F. What changes is only how wide the intervals are,
// i.e. whether and how soon a proof is found:
//   c: a rational patch far from the origin has N = X W as large as its distance, and the two products of F cancel
//      down to its size - with intervals they do not cancel (measured: a chamfer of 2 mm at 0.3 m from the origin,
//      cut by a plane, was refused: "the surfaces touch or nearly touch"). With c in the middle of the pair the
//      products are as large as the patches.
//   M: where one of the two patches is flat, its plane's normal becomes the third coordinate and c a point of the
//      plane: the third equation is then the plane's equation on the other patch alone, however the plane lies to
//      the coordinate axes (measured: a cut through the axis of a turned part, the axis along (2, -1, 2) / 3, took
//      75 s in the complete searches; along a coordinate axis 0.9 s).
// (pairFrame: further down, after flatPatch. GEONEL_PAIRFRAME=0 turns it off, for measuring.)
struct PairFrame { bool on = false; V3 c{Q(0), Q(0), Q(0)}; V3 m[3] = {V3(Q(1), Q(0), Q(0)), V3(Q(0), Q(1), Q(0)), V3(Q(0), Q(0), Q(1))}; };
inline PairFrame pairFrame(const BezierPatch& Pb, const BezierPatch& Qb);
inline IPatch prepare(const BezierPatch& B, const PairFrame* fr = nullptr) {
  IPatch I;
  if (B.du > MAXDEG || B.dv > MAXDEG) throw Unsupported("a patch of degree above 15");
  const bool framed = fr && fr->on;
  for (int c = 0; c < 4; ++c) {
    Grid g(B.du + 1, std::vector<Q>(B.dv + 1));
    for (int i = 0; i <= B.du; ++i) for (int j = 0; j <= B.dv; ++j) {
      const H4& h = B.at(i, j);
      if (!framed || c == 3) { g[i][j] = h[c]; continue; }
      Q x(0); for (int k = 0; k < 3; ++k) if (fr->m[c][k].sign() != 0) x = x + fr->m[c][k] * (h[k] - fr->c[k] * h[3]);
      g[i][j] = x;
    }
    if (c == 3) for (const auto& row : g) for (const Q& w : row) if (w.sign() <= 0) throw Unsupported("a patch with a weight that is not positive");
    const Grid gu = diffU(g), gv = diffV(g);
    I.f[c] = enclose(g); I.u[c] = enclose(gu); I.v[c] = enclose(gv); I.uu[c] = enclose(diffU(gu)); I.uv[c] = enclose(diffV(gu)); I.vv[c] = enclose(diffV(gv));
  }
  return I;
}
struct Jet { Z f[4], u[4], v[4], uu[4], uv[4], vv[4]; };
inline Jet jet(const IPatch& I, const Z& U, const Z& V, int order) {
  Jet j;
  for (int c = 0; c < 4; ++c) {
    j.f[c] = rangeOn(I.f[c], U, V);
    if (order >= 1) { j.u[c] = rangeOn(I.u[c], U, V); j.v[c] = rangeOn(I.v[c], U, V); }
    if (order >= 2) { j.uu[c] = rangeOn(I.uu[c], U, V); j.uv[c] = rangeOn(I.uv[c], U, V); j.vv[c] = rangeOn(I.vv[c], U, V); }
  }
  return j;
}

// F and its derivatives over a box X of (u, v, s, t)
// (the first derivatives added to a jet of order 0 over the same box: then it is jet(I, U, V, 1))
inline void jetFirst(const IPatch& I, const Z& U, const Z& V, Jet& j) { for (int c = 0; c < 4; ++c) { j.u[c] = rangeOn(I.u[c], U, V); j.v[c] = rangeOn(I.v[c], U, V); } }
struct FJ { Z F[3]; Z J[3][4]; Z H[3][4][4]; };
inline FJ evalFOf(const Jet& p, const Jet& q, int order) {  // (F and its derivatives from the jets of the two patches over the box)
  const bool second = order >= 2;
  FJ r;
  for (int i = 0; i < 3; ++i) {
    r.F[i] = p.f[i] * q.f[3] - q.f[i] * p.f[3];
    if (order < 1) continue;
    r.J[i][0] = p.u[i] * q.f[3] - q.f[i] * p.u[3]; r.J[i][1] = p.v[i] * q.f[3] - q.f[i] * p.v[3];
    r.J[i][2] = p.f[i] * q.u[3] - q.u[i] * p.f[3]; r.J[i][3] = p.f[i] * q.v[3] - q.v[i] * p.f[3];
    if (!second) continue;
    auto& H = r.H[i];
    H[0][0] = p.uu[i] * q.f[3] - q.f[i] * p.uu[3]; H[0][1] = p.uv[i] * q.f[3] - q.f[i] * p.uv[3]; H[1][1] = p.vv[i] * q.f[3] - q.f[i] * p.vv[3];
    H[0][2] = p.u[i] * q.u[3] - q.u[i] * p.u[3]; H[0][3] = p.u[i] * q.v[3] - q.v[i] * p.u[3];
    H[1][2] = p.v[i] * q.u[3] - q.u[i] * p.v[3]; H[1][3] = p.v[i] * q.v[3] - q.v[i] * p.v[3];
    H[2][2] = p.f[i] * q.uu[3] - q.uu[i] * p.f[3]; H[2][3] = p.f[i] * q.uv[3] - q.uv[i] * p.f[3]; H[3][3] = p.f[i] * q.vv[3] - q.vv[i] * p.f[3];
    for (int a = 0; a < 4; ++a) for (int b = 0; b < a; ++b) H[a][b] = H[b][a];
  }
  return r;
}
inline FJ evalF(const IPatch& P, const IPatch& Q_, const Z* X, int order) {  // order 0: F only; 1: and J; 2: and H
  return evalFOf(jet(P, X[0], X[1], order), jet(Q_, X[2], X[3], order), order);
}
inline Z det3(const Z a[3], const Z b[3], const Z c[3]) {
  return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
}

// A square system in n of the four coordinates (free[0..n-1]; the others stay as given in the box).
//   n = 3: F = 0 with one coordinate fixed.
//   n = 4 (turn): F = 0 and g = 0, g = cov . T: the points where the linear function cov . x stops growing along the
//          curve. With cov a unit vector: where that coordinate turns.
inline bool& ssiPlainEval() { static bool plain = false; return plain; }
// (ssiTurnOrder() off: the turning points are searched as they were until 2026-12-11 - see step 2 of
//  intersectPatchesIn. For the tests that compare the two. ssiPlainEval() turns it off as well.)
inline bool& ssiTurnOrder() { static bool on = true; return on; }
inline long long& ssiTurnSecond() { static long long n = 0; return n; }  // (how often no function ended in the first round, either way: for the tests and the tools)
struct System {
  const IPatch* P = nullptr; const IPatch* Q_ = nullptr; int n = 3, free[4] = {0, 1, 2, 3}; bool turn = false; double cov[4] = {0, 0, 0, 0};
  void eval(const Z* X, Z* G, Z (*D)[6]) const {  // G over the box X, and the Jacobian D (n x n) over X
    evalOf(evalF(*P, *Q_, X, turn ? 2 : 1), G, D);
  }
  void evalOf(const FJ& r, Z* G, Z (*D)[6]) const {  // (... from F and its derivatives over the box: of order 2 for the turning points, 1 otherwise)
    for (int i = 0; i < 3; ++i) { G[i] = r.F[i]; for (int a = 0; a < n; ++a) D[i][a] = r.J[i][free[a]]; }
    if (!turn) return;
    // g = cov . T, T the direction of the curve (tangent(): T[m] = (-1)^m det(J without column m))
    G[3] = thin(0.0); for (int m = 0; m < 4; ++m) D[3][m] = thin(0.0);
    for (int t = 0; t < 4; ++t) {
      if (cov[t] == 0) continue;
      const double w = t % 2 ? -cov[t] : cov[t];
      int col[3], k = 0; for (int a = 0; a < 4; ++a) if (a != t) col[k++] = a;
      Z A[3][3]; for (int a = 0; a < 3; ++a) for (int i = 0; i < 3; ++i) A[a][i] = r.J[i][col[a]];
      G[3] = G[3] + times(det3(A[0], A[1], A[2]), w);
      for (int m = 0; m < 4; ++m) {
        Z dA[3][3]; for (int a = 0; a < 3; ++a) for (int i = 0; i < 3; ++i) dA[a][i] = r.H[i][col[a]][m];
        D[3][m] = D[3][m] + times(det3(dA[0], A[1], A[2]) + det3(A[0], dA[1], A[2]) + det3(A[0], A[1], dA[2]), w);
      }
    }
  }
  // G alone, over the box X: the very numbers eval gives for G (the same operations on the same numbers in the same
  // order - F and J of evalF do not depend on the order asked, and G[3] is summed as in eval), without the Jacobian
  // D, which costs most of eval: the second derivatives of both patches and 48 determinants where the system is the
  // one of the turning points. For whoever needs G only: the sieve of solveAll, the centre of a Krawczyk test.
  // (ssiPlainEval(): eval is asked instead, as it was until 2026-12-11 - for the tests that compare the two.)
  void evalG(const Z* X, Z* G) const {
    if (ssiPlainEval()) { Z D[6][6]; eval(X, G, D); return; }
    const FJ r = evalF(*P, *Q_, X, turn ? 1 : 0);
    for (int i = 0; i < 3; ++i) G[i] = r.F[i];
    if (turn) G[3] = turnOf(r);
  }
  // (g = cov . T from the first derivatives, as eval sums it)
  Z turnOf(const FJ& r) const {
    Z g = thin(0.0);
    for (int t = 0; t < 4; ++t) {
      if (cov[t] == 0) continue;
      const double w = t % 2 ? -cov[t] : cov[t];
      int col[3], k = 0; for (int a = 0; a < 4; ++a) if (a != t) col[k++] = a;
      Z A[3][3]; for (int a = 0; a < 3; ++a) for (int i = 0; i < 3; ++i) A[a][i] = r.J[i][col[a]];
      g = g + times(det3(A[0], A[1], A[2]), w);
    }
    return g;
  }
};

inline bool invert(int n, double A[6][6], double C[6][6]) {  // approximate; only the success of a proof depends on it
  double M[6][12];
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) { M[i][j] = A[i][j]; M[i][n + j] = i == j ? 1 : 0; }
  for (int c = 0; c < n; ++c) {
    int p = c; for (int i = c + 1; i < n; ++i) if (std::fabs(M[i][c]) > std::fabs(M[p][c])) p = i;
    if (!(std::fabs(M[p][c]) > 1e-300) || !std::isfinite(M[p][c])) return false;
    for (int j = 0; j < 2 * n; ++j) std::swap(M[c][j], M[p][j]);
    const double d = M[c][c]; for (int j = 0; j < 2 * n; ++j) M[c][j] /= d;
    for (int i = 0; i < n; ++i) if (i != c) { const double f = M[i][c]; if (f != 0) for (int j = 0; j < 2 * n; ++j) M[i][j] -= f * M[c][j]; }
  }
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) { C[i][j] = M[i][n + j]; if (!std::isfinite(C[i][j])) return false; }
  return true;
}

// Krawczyk's box and test for G on the box Y (n coordinates), centre c, with Gc an enclosure of G at c and D an enclosure of the
// Jacobian over Y. With one parameter l in l0 + dL: Gc is G at (l0, c), Gl encloses dG/dl at (every l, c), so that
// G(l, c) lies in Gc + Gl (l - l0) (mean value theorem), and D must hold for every l. The term C Gl is summed before
// it is multiplied by dL: the three components move together along the curve, and summing them apart would lose that.
// True: K lies in the interior of Y and |I - C D| < 1, so G has exactly one zero in Y (for every value of the
// parameter), it lies in K, and the Jacobian is nonsingular there.
inline bool krawczykBox(int n, const double* c, const Z* Y, const Z* Gc, const Z (*D)[6], Z* K, double& norm, const Z* Gl = nullptr, const Z& dL = Z{0.0, 0.0}) {
  double A[6][6], C[6][6];
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) { if (!fin(D[i][j])) return false; A[i][j] = mid(D[i][j]); }
  if (!invert(n, A, C)) return false;
  norm = 0;
  for (int i = 0; i < n; ++i) {
    Z k = thin(c[i]); double row = 0;
    for (int j = 0; j < n; ++j) k = k - thin(C[i][j]) * Gc[j];
    if (Gl) { Z v = thin(0.0); for (int j = 0; j < n; ++j) v = v + thin(C[i][j]) * Gl[j]; k = k - v * dL; }
    for (int j = 0; j < n; ++j) {
      Z e = thin(i == j ? 1.0 : 0.0); for (int m = 0; m < n; ++m) e = e - thin(C[i][m]) * D[m][j];
      k = k + e * (Y[j] - thin(c[j])); row = up(row + std::max(std::fabs(e.lo), std::fabs(e.hi)));
    }
    if (!fin(k)) return false;
    K[i] = k; norm = std::max(norm, row);
  }
  return true;
}
inline bool krawczyk(int n, const double* c, const Z* Y, const Z* Gc, const Z (*D)[6], Z* K, const Z* Gl = nullptr, const Z& dL = Z{0.0, 0.0}) {
  double norm = 0;
  if (!krawczykBox(n, c, Y, Gc, D, K, norm, Gl, dL) || !(norm < 1)) return false;
  for (int i = 0; i < n; ++i) if (!strictlyWithin(K[i], Y[i])) return false;
  return true;
}
// Shrinking a box B that is known to hold exactly one zero: every zero of G in B lies in the box K of one step (whatever
// the matrix C: y* = y* - C G(y*) = c - C G(c) + (I - C J)(y* - c) with J from the mean value theorem), so B and K may
// be intersected, again and again. eval(B, c, Gc, D): G at the centre c and the Jacobian over B.
template <class Eval> inline void shrink(int n, Z* B, Eval eval) {
  for (int it = 0; it < 100; ++it) {  // (slow at first on a wide box, then quadratic)
    double c[6]; Z Gc[6], D[6][6], K[6]; double norm = 0, before = 0, after = 0;
    for (int i = 0; i < n; ++i) c[i] = mid(B[i]);
    eval(B, c, Gc, D);
    if (!krawczykBox(n, c, B, Gc, D, K, norm)) return;
    for (int i = 0; i < n; ++i) {
      const Z x{std::max(B[i].lo, K[i].lo), std::min(B[i].hi, K[i].hi)};
      if (!(x.lo <= x.hi)) throw BoolError("internal", "intersectPatches: a box with a proved point lost it");
      before = std::max(before, wid(B[i])); after = std::max(after, wid(x)); B[i] = x;
    }
    if (!(after < 0.9 * before)) return;
  }
}

// Is the box inside the union of the zones (boxes chained along coordinate tc)? Swept along tc: a zone that holds the
// box's cross-section at the current position takes the position to its own far end.
inline bool covered(const Z* B, const std::vector<std::array<Iv, 4>>& zones, int tc) {
  double pos = B[tc].lo;
  for (int guard = 0; guard < 64; ++guard) {
    bool moved = false;
    for (const std::array<Iv, 4>& z : zones) {
      bool in = z[tc].lo <= pos && pos <= z[tc].hi && (z[tc].hi > pos || pos >= B[tc].hi);  // (the zone holds the position, and takes it further - or the position is the box's end)
      for (int a = 0; a < 4 && in; ++a) if (a != tc && !(B[a].lo >= z[a].lo && B[a].hi <= z[a].hi)) in = false;
      if (!in) continue;
      if (z[tc].hi >= B[tc].hi) return true;
      pos = z[tc].hi; moved = true; break;
    }
    if (!moved) return false;
  }
  return false;
}
struct Skip { const std::vector<std::array<Iv, 4>>* boxes; int tc; };  // boxes whose zeros are known (the points of an edge that lies on the other patch)
struct Root { Z x[4]; Z unique[4]; };  // the root lies in x; it is the only root in `unique`

// one attempt on the box X (all four coordinates; the free ones of S are the unknowns): prove a single root
// (certifyPlain / solveAllPlain: the search as it was until 2026-12-11, every box evaluated from nothing - kept for
//  ssiPlainEval(), the tests that compare the two. solveAll below gives the same roots in the same boxes, to the last
//  bit: it asks for the same enclosures and combines them in the same order, and only does not compute a second time
//  what a box has from the box it was halved from, nor what nobody reads.)
inline bool certifyPlain(const System& S, const Z* X, Root& out) {
  Z Xc[4], G[6], D[6][6], Gc[6], Dc[6][6], K[6], Y[6]; double c[6];
  for (int a = 0; a < 4; ++a) Xc[a] = X[a];
  for (int a = 0; a < S.n; ++a) { c[a] = mid(X[S.free[a]]); Xc[S.free[a]] = thin(c[a]); Y[a] = X[S.free[a]]; }
  S.eval(X, G, D); S.eval(Xc, Gc, Dc);
  if (!krawczyk(S.n, c, Y, Gc, D, K)) return false;
  for (int a = 0; a < 4; ++a) { out.x[a] = X[a]; out.unique[a] = X[a]; }
  for (int a = 0; a < S.n; ++a) out.x[S.free[a]] = K[a];
  Z B[6]; for (int a = 0; a < S.n; ++a) B[a] = K[a];
  shrink(S.n, B, [&](const Z* Bx, const double* cc, Z* g, Z (*d)[6]) {
    Z Xb[4], Xp[4], g2[6], d2[6][6]; for (int a = 0; a < 4; ++a) Xb[a] = Xp[a] = X[a];
    for (int a = 0; a < S.n; ++a) { Xb[S.free[a]] = Bx[a]; Xp[S.free[a]] = thin(cc[a]); }
    S.eval(Xp, g, d2); S.eval(Xb, g2, d);
  });
  for (int a = 0; a < S.n; ++a) out.x[S.free[a]] = B[a];
  return true;
}
inline std::vector<Root> solveAllPlain(const System& S, const Z* X0, const SsiOptions& opt, int& total, int budget, const std::vector<Skip>* skip, Z* failed) {
  int boxes = 0; if (budget <= 0) budget = opt.maxBoxes;
  struct Count { int& t; int& b; ~Count() { t += b; } } count{total, boxes};
  struct Box { Z x[4]; };
  std::vector<Box> stack(1); for (int a = 0; a < 4; ++a) stack[0].x[a] = X0[a];
  std::vector<Root> roots;
  while (!stack.empty()) {
    const Box B = stack.back(); stack.pop_back();
    if (++boxes > budget) throw Unsupported("the intersection of two patches: the search for its special points ran out of its budget");
    bool empty = false;
    { Z bp[3], bq[3];  // the two pieces of surface in space: apart in one coordinate, and there is no common point
      if (boxInSpace(S.P->f, B.x[0], B.x[1], bp) && boxInSpace(S.Q_->f, B.x[2], B.x[3], bq)) for (int c = 0; c < 3; ++c) if (apart(bp[c], bq[c])) empty = true; }
    if (empty) continue;
    { const FJ r = evalF(*S.P, *S.Q_, B.x, 0); for (int i = 0; i < 3; ++i) if (!hasZero(r.F[i])) empty = true; }  // (the cheap part first)
    if (empty) continue;
    if (S.turn) { Z G[6], D[6][6]; S.eval(B.x, G, D); if (!hasZero(G[3])) continue; }
    if (skip) { bool known = false; for (const Skip& k : *skip) if (covered(B.x, *k.boxes, k.tc)) { known = true; break; } if (known) continue; }
    // the test on a box a little larger, so that a root on a face between two boxes is still found
    Z X[4]; double widest = 0; int wa = 0;
    for (int a = 0; a < 4; ++a) X[a] = B.x[a];
    for (int a = 0; a < S.n; ++a) { const int f = S.free[a]; const double w = wid(B.x[f]); X[f] = {dn(B.x[f].lo - 0.1 * w), up(B.x[f].hi + 0.1 * w)}; if (w > widest) { widest = w; wa = f; } }
    Root r;
    if (certifyPlain(S, X, r)) {
      bool known = false;
      for (const Root& e : roots) {
        bool in = true, off = false;
        for (int a = 0; a < 4; ++a) { if (!within(r.x[a], e.unique[a])) in = false; if (apart(r.x[a], e.x[a])) off = true; }
        if (in) { known = true; break; }  // a root inside a box that has only one root: the same root
        if (!off) throw Unsupported("the intersection of two patches: two of its special points cannot be told apart");
      }
      if (!known) roots.push_back(r);
      continue;
    }
    if (widest < opt.minWidth) {
      if (failed) for (int a = 0; a < 4; ++a) failed[a] = B.x[a];
      throw Unsupported("the intersection of two patches: the surfaces touch, or the curve has a singular point (no proof at the smallest box)");
    }
    Box L = B, R = B; const double m = mid(B.x[wa]); L.x[wa].hi = m; R.x[wa].lo = m; stack.push_back(L); stack.push_back(R);
  }
  return roots;
}

// What a box of a search holds of ONE of its patches: the enclosures over the two parameters of that patch in the
// box - its piece in space, its jet over the box (for F, and with the first derivatives for the turning points), over
// the box a little larger (for the Jacobian of the Krawczyk test) and at the middle (for G there). Each is a function
// of that patch and of its two parameter intervals alone. A box is halved in ONE of its coordinates: the two halves
// have the other patches over the same intervals, so what the box found for those is what the halves would find -
// kept, not computed again. (Measured, 2026-12-11: the searches are where a slow reading spends its time.)
struct BoxJets {
  bool haveSpace = false, inSpace = false, haveAt = false, haveFirst = false, haveWide = false;
  Z space[3]; Jet at, wide, centre;
  void forget() { haveSpace = inSpace = haveAt = haveFirst = haveWide = false; }
};
// (Search: the search of solveAll as a thing that can stop at its budget and GO ON later with a larger one. The boxes
//  are taken in one fixed order - the last half first -, and what is done with a box depends on the box and on the
//  roots found before it alone: a search stopped after b boxes and continued is, box for box and bit for bit, the
//  search made from the start with the larger budget. Whoever asks the same system twice, first with a small budget
//  and then with a large one - the turning points, intersectPatchesIn -, need not do the first b boxes a second time.
//  left(): how much of the first box is still to be searched - the sum of the volumes of the boxes not yet taken, as
//  a fraction. Two searches of the same two patches over the same first box halve it in the same places, whatever
//  the system: the one with less left is further on in that one order.)
struct Search {
  System S; const SsiOptions* opt = nullptr; const std::vector<Skip>* skip = nullptr;
  struct Box { Z x[4]; BoxJets j[2]; };  // (j[0]: of P over x[0], x[1]; j[1]: of Q over x[2], x[3])
  std::vector<Box> stack; std::vector<Root> roots; int boxes = 0; bool ranOut = false; double whole = 1;
  void start(const System& S_, const Z* X0, const SsiOptions& o, const std::vector<Skip>* sk) {
    S = S_; opt = &o; skip = sk; stack.assign(1, Box()); for (int a = 0; a < 4; ++a) stack[0].x[a] = X0[a]; roots.clear(); boxes = 0; ranOut = false; whole = volume(stack[0]);
  }
  double volume(const Box& B) const { double v = 1; for (int a = 0; a < S.n; ++a) v *= wid(B.x[S.free[a]]); return v; }
  double left() const { double v = 0; for (const Box& B : stack) v += volume(B); return whole > 0 ? v / whole : 0; }
  // on until no box is left, or `budget` boxes have been taken in all (then: ranOut, and Unsupported - the search can
  // be continued); every other Unsupported is final
  void run(int budget, Z* failed = nullptr);
};
inline void Search::run(int budget, Z* failed) {
  const System& S = this->S; const SsiOptions& opt = *this->opt; const std::vector<Skip>* const skip = this->skip; const IPatch* const patch[2] = {S.P, S.Q_};
  ranOut = false;
  while (!stack.empty()) {
    if (boxes >= budget) { ranOut = true; throw Unsupported("the intersection of two patches: the search for its special points ran out of its budget"); }
    Box B = stack.back(); stack.pop_back(); ++boxes;
    bool empty = false;
    // the two pieces of surface in space: apart in one coordinate, and there is no common point
    for (int k = 0; k < 2; ++k) { BoxJets& J = B.j[k]; if (!J.haveSpace) { J.inSpace = boxInSpace(patch[k]->f, B.x[2 * k], B.x[2 * k + 1], J.space); J.haveSpace = true; } if (!J.inSpace) break; }
    if (B.j[0].inSpace && B.j[1].haveSpace && B.j[1].inSpace) for (int c = 0; c < 3; ++c) if (apart(B.j[0].space[c], B.j[1].space[c])) empty = true;
    if (empty) continue;
    // (the cheap part first: F; then, for the turning points, g - from the same jets with their first derivatives
    //  added, without the Jacobian of g, which nobody reads here: System::turnOf)
    for (int k = 0; k < 2; ++k) { BoxJets& J = B.j[k]; if (!J.haveAt) { J.at = jet(*patch[k], B.x[2 * k], B.x[2 * k + 1], 0); J.haveAt = true; } }
    { const FJ r = evalFOf(B.j[0].at, B.j[1].at, 0); for (int i = 0; i < 3; ++i) if (!hasZero(r.F[i])) empty = true; }
    if (empty) continue;
    if (S.turn) {
      for (int k = 0; k < 2; ++k) { BoxJets& J = B.j[k]; if (!J.haveFirst) { jetFirst(*patch[k], B.x[2 * k], B.x[2 * k + 1], J.at); J.haveFirst = true; } }
      if (!hasZero(S.turnOf(evalFOf(B.j[0].at, B.j[1].at, 1)))) continue;
    }
    if (skip) { bool known = false; for (const Skip& k : *skip) if (covered(B.x, *k.boxes, k.tc)) { known = true; break; } if (known) continue; }
    // the test on a box a little larger, so that a root on a face between two boxes is still found
    Z X[4]; double widest = 0; int wa = 0;
    for (int a = 0; a < 4; ++a) X[a] = B.x[a];
    for (int a = 0; a < S.n; ++a) { const int f = S.free[a]; const double w = wid(B.x[f]); X[f] = {dn(B.x[f].lo - 0.1 * w), up(B.x[f].hi + 0.1 * w)}; if (w > widest) { widest = w; wa = f; } }
    // one attempt on the box X: prove a single root (certifyPlain, with G at the middle and the Jacobian over X from the jets of the two patches)
    Root r; bool proved = false;
    { Z Xc[4], G[6], D[6][6], Gc[6], K[6], Y[6]; double c[6];
      for (int a = 0; a < 4; ++a) Xc[a] = X[a];
      for (int a = 0; a < S.n; ++a) { c[a] = mid(X[S.free[a]]); Xc[S.free[a]] = thin(c[a]); Y[a] = X[S.free[a]]; }
      for (int k = 0; k < 2; ++k) { BoxJets& J = B.j[k]; if (J.haveWide) continue;
        J.wide = jet(*patch[k], X[2 * k], X[2 * k + 1], S.turn ? 2 : 1); J.centre = jet(*patch[k], Xc[2 * k], Xc[2 * k + 1], S.turn ? 1 : 0); J.haveWide = true; }
      S.evalOf(evalFOf(B.j[0].wide, B.j[1].wide, S.turn ? 2 : 1), G, D);
      { const FJ rc = evalFOf(B.j[0].centre, B.j[1].centre, S.turn ? 1 : 0); for (int i = 0; i < 3; ++i) Gc[i] = rc.F[i]; if (S.turn) Gc[3] = S.turnOf(rc); }
      if (krawczyk(S.n, c, Y, Gc, D, K)) {
        proved = true;
        for (int a = 0; a < 4; ++a) { r.x[a] = X[a]; r.unique[a] = X[a]; }
        for (int a = 0; a < S.n; ++a) r.x[S.free[a]] = K[a];
        Z Bk[6]; for (int a = 0; a < S.n; ++a) Bk[a] = K[a];
        shrink(S.n, Bk, [&](const Z* Bx, const double* cc, Z* g, Z (*d)[6]) {
          Z Xb[4], Xp[4], g2[6]; for (int a = 0; a < 4; ++a) Xb[a] = Xp[a] = X[a];
          for (int a = 0; a < S.n; ++a) { Xb[S.free[a]] = Bx[a]; Xp[S.free[a]] = thin(cc[a]); }
          S.evalG(Xp, g); S.eval(Xb, g2, d);
        });
        for (int a = 0; a < S.n; ++a) r.x[S.free[a]] = Bk[a];
      } }
    if (proved) {
      bool known = false;
      for (const Root& e : roots) {
        bool in = true, off = false;
        for (int a = 0; a < 4; ++a) { if (!within(r.x[a], e.unique[a])) in = false; if (apart(r.x[a], e.x[a])) off = true; }
        if (in) { known = true; break; }  // a root inside a box that has only one root: the same root
        if (!off) throw Unsupported("the intersection of two patches: two of its special points cannot be told apart");
      }
      if (!known) roots.push_back(r);
      continue;
    }
    if (widest < opt.minWidth) {
      if (failed) for (int a = 0; a < 4; ++a) failed[a] = B.x[a];
      throw Unsupported("the intersection of two patches: the surfaces touch, or the curve has a singular point (no proof at the smallest box)");
    }
    // (the two halves: the patch whose coordinate is halved is asked again over its half, the other one is kept)
    const double m = mid(B.x[wa]); B.j[wa / 2].forget();
    stack.push_back(B); stack.back().x[wa].hi = m; stack.push_back(B); stack.back().x[wa].lo = m;
  }
}
// every root of S in the box X0, each one proved; throws when a box gets too small without a proof
// (total: the boxes taken are added to it, also where the search throws - and one more where it ran out of its
//  budget: the box that was taken up and not searched, as it was counted until 2026-12-11)
inline std::vector<Root> solveAll(const System& S, const Z* X0, const SsiOptions& opt, int& total, int budget = 0, const std::vector<Skip>* skip = nullptr, Z* failed = nullptr) {
  if (ssiPlainEval()) return solveAllPlain(S, X0, opt, total, budget, skip, failed);
  if (budget <= 0) budget = opt.maxBoxes;
  Search s; s.start(S, X0, opt, skip);
  struct Count { int& t; const Search& s; ~Count() { t += s.boxes + (s.ranOut ? 1 : 0); } } count{total, s};
  s.run(budget, failed);
  return std::move(s.roots);
}

// where a proved point lies against the box [0, 1] of the free coordinates: +1 inside, -1 outside, throws on the boundary
inline int inDomain(const System& S, const Root& r) {
  bool in = true;
  for (int a = 0; a < S.n; ++a) { const Z& x = r.x[S.free[a]]; if (x.hi < 0 || x.lo > 1) return -1; if (!(x.lo > 0 && x.hi < 1)) in = false; }
  if (!in) throw Unsupported("the intersection of two patches: the curve passes through a corner of a patch, or turns on an edge");
  return 1;
}

// the direction of the curve at a point: T[m] = (-1)^m det(J without column m). A continuous field along the curve
// that vanishes nowhere on it (where the Jacobian has rank 3).
inline void tangent(const FJ& r, Z T[4]) {
  for (int m = 0; m < 4; ++m) {
    Z A[3][3]; int k = 0;
    for (int a = 0; a < 4; ++a) if (a != m) { for (int i = 0; i < 3; ++i) A[k][i] = r.J[i][a]; ++k; }
    const Z d = det3(A[0], A[1], A[2]); T[m] = m % 2 ? thin(0.0) - d : d;
  }
}


// ---------------------------------------------------------------- an edge of one patch that lies on the other patch
//
// The edge E(tau) (coordinate k of the box fixed at e) and the other patch X(a, b): three equations F = 0 in (tau, a, b).
// Where the edge runs on the other surface the solutions are a curve, not points, and no box around one is ever proved.
// The proof here, starting from one exact point (tau0 rational, the other patch's parameters there found exactly):
//  1. tubes: two of the three equations define one arc through the point - for every tau exactly one (a, b) in the
//     tube's box (the same interval test as the tracing, two unknowns);
//  2. the third equation is an analytic function on that arc. If it is not zero everywhere, each of its zeros is an
//     isolated solution of the three equations, and those are at most 6 d m n (the Bezout number of three equations of
//     degrees (d; m; n) in (tau; a; b)). So 6 d m n + 1 exact points of the edge on the arc (rational tau, found
//     exactly by pointOnPatch inside the tubes) prove that the whole arc is the edge on the other patch;
//  3. thick tubes: the system of the two patches in all four coordinates has exactly one zero for every tau in a box
//     around each tube (the surfaces cross along the edge) - so every zero near the run is a point of the edge.
// Returns false when the point is not on the other patch, or lies on it without the edge running along it. Throws
// Unsupported when the edge does lie on the other patch at the point but a proof fails (the surfaces touch along it).
inline bool seamRun(const BezierPatch& Pb, const BezierPatch& Qb, const IPatch& P, const IPatch& Q_, int k, int e, const Q& tau0, const Z* near, const SsiOptions& opt, SeamRun& out) {
  const bool ofP = k < 2; const BezierPatch& own = ofP ? Pb : Qb; const BezierPatch& other = ofP ? Qb : Pb;
  const int tc = ofP ? 1 - k : 5 - k, o0 = ofP ? 2 : 0;
  auto edgePoint = [&](const Q& tau) { return k % 2 == 0 ? own.evalH(Q(e), tau) : own.evalH(tau, Q(e)); };
  const int need = 6 * (k % 2 == 0 ? own.dv : own.du) * other.du * other.dv + 1;
  if (!(tau0 >= Q(0)) || !(tau0 <= Q(1))) return false;
  const std::vector<EdgeCross> start = pointOnPatch(other, edgePoint(tau0), Q(BigInt(1), BigInt(64)));  // (the point may be the very end of the run, a hair outside the other patch)
  for (const EdgeCross& st : start) {
    if (near && (apart(zOf(st.tauP), near[o0]) || apart(zOf(st.tauQ), near[o0 + 1]))) continue;
    Z X0[4]; X0[k] = thin((double)e); X0[tc] = zOf(tau0); X0[o0] = zOf(st.tauP); X0[o0 + 1] = zOf(st.tauQ);
    // the two equations: the pair with the best 2 x 2 block in the other patch's parameters
    int rows[2] = {0, 1};
    { const FJ f = evalF(P, Q_, X0, 1); double best = -1;
      for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) { const double d = std::fabs(mid(f.J[i][o0]) * mid(f.J[j][o0 + 1]) - mid(f.J[i][o0 + 1]) * mid(f.J[j][o0])); if (d > best) { best = d; rows[0] = i; rows[1] = j; } }
      if (!(best > 0)) throw Unsupported("an edge of a patch on the other patch: the other patch is singular there"); }
    SeamRun run; run.coord = k; run.side = e;
    // the two equations over the box X (coordinate k fixed): for every value of the edge's coordinate exactly one point, inside K
    auto prove2 = [&](const Z* X, Z* K) {
      double c[2] = {mid(X[o0]), mid(X[o0 + 1])}; const Z Y[2] = {X[o0], X[o0 + 1]}; const double l0 = mid(X[tc]);
      Z Xm[4], Xl[4]; for (int a = 0; a < 4; ++a) Xm[a] = Xl[a] = X[a];
      Xm[o0] = Xl[o0] = thin(c[0]); Xm[o0 + 1] = Xl[o0 + 1] = thin(c[1]); Xm[tc] = thin(l0);
      const FJ fm = evalF(P, Q_, Xm, 1), fl = evalF(P, Q_, Xl, 1), fx = evalF(P, Q_, X, 1);
      Z Gc[6], Gl[6], D[6][6];
      for (int i = 0; i < 2; ++i) { Gc[i] = fm.F[rows[i]]; Gl[i] = fl.J[rows[i]][tc]; for (int j = 0; j < 2; ++j) D[i][j] = fx.J[rows[i]][o0 + j]; }
      return krawczyk(2, c, Y, Gc, D, K, Gl, X[tc] - thin(l0));
    };
    std::vector<std::array<Z, 4>> tubes[2]; std::vector<std::array<double, 4>> path[2];
    for (int d = 0; d < 2; ++d) {
      const double dir = d ? 1.0 : -1.0; Z cur[4]; for (int a = 0; a < 4; ++a) cur[a] = X0[a];
      double h = 0.05;
      for (int guard = 0;; ++guard) {
        if (guard > opt.maxTubes) throw Unsupported("an edge of a patch on the other patch: following it ran out of its budget");
        const double t0 = dir > 0 ? cur[tc].hi : cur[tc].lo;
        if ((dir > 0 && t0 >= 1) || (dir < 0 && t0 <= 0)) break;                                    // the end of the edge
        if (cur[o0].hi < -0.03 || cur[o0].lo > 1.03 || cur[o0 + 1].hi < -0.03 || cur[o0 + 1].lo > 1.03) break;    // it has left the other patch
        double c0[2] = {mid(cur[o0]), mid(cur[o0 + 1])}, slope[2] = {0, 0};
        { Z Xc[4]; Xc[k] = thin((double)e); Xc[tc] = thin(t0); Xc[o0] = thin(c0[0]); Xc[o0 + 1] = thin(c0[1]);
          const FJ f = evalF(P, Q_, Xc, 1); double A[6][6], C[6][6];
          for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) A[i][j] = mid(f.J[rows[i]][o0 + j]);
          if (!invert(2, A, C)) break;
          for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) slope[i] -= C[i][j] * mid(f.J[rows[j]][tc]); }
        bool stepped = false;
        for (; h >= opt.minStep; h *= 0.5) {
          double end = t0 + dir * h; if (dir > 0 && end > 1) end = 1; if (dir < 0 && end < 0) end = 0;
          Z X[4]; X[k] = thin((double)e); X[tc] = {std::min(cur[tc].lo, end), std::max(cur[tc].hi, end)};
          for (int j = 0; j < 2; ++j) {
            const double r = 0.75 * h * std::fabs(slope[j]) + 0.1 * h + 2 * wid(cur[o0 + j]), m = c0[j] + 0.5 * dir * h * slope[j];
            X[o0 + j] = {std::min(m - r, cur[o0 + j].lo), std::max(m + r, cur[o0 + j].hi)};
          }
          Z K[6]; if (!prove2(X, K)) continue;
          std::array<Z, 4> tb; for (int a = 0; a < 4; ++a) tb[a] = X[a]; tubes[d].push_back(tb);
          // the point of the arc at the far end of the tube
          Z Be[2] = {K[0], K[1]};
          shrink(2, Be, [&](const Z* Bx, const double* cc, Z* g, Z (*dd)[6]) {
            Z Xb[4], Xp[4]; Xb[k] = Xp[k] = thin((double)e); Xb[tc] = Xp[tc] = thin(end);
            for (int j = 0; j < 2; ++j) { Xb[o0 + j] = Bx[j]; Xp[o0 + j] = thin(cc[j]); }
            const FJ fp = evalF(P, Q_, Xp, 1), fe = evalF(P, Q_, Xb, 1);
            for (int i = 0; i < 2; ++i) { g[i] = fp.F[rows[i]]; for (int j = 0; j < 2; ++j) dd[i][j] = fe.J[rows[i]][o0 + j]; }
          });
          cur[tc] = thin(end); cur[o0] = Be[0]; cur[o0 + 1] = Be[1];
          std::array<double, 4> sm; for (int a = 0; a < 4; ++a) sm[a] = mid(cur[a]); path[d].push_back(sm);
          stepped = true; h = std::min(0.2, h * 1.5); break;
        }
        if (!stepped) break;  // (the two equations chosen at the start need not stay good: the run proved so far ends here, and the search that called for it asks again beyond it)
      }
    }
    std::vector<std::array<Z, 4>> all(tubes[0].rbegin(), tubes[0].rend()); all.insert(all.end(), tubes[1].begin(), tubes[1].end());
    if (all.empty()) continue;
    // (wider boxes with the same proof: a box of the searches is dropped once it fits into one of these, so the wider the better)
    std::vector<std::array<Z, 4>> fat = all;
    for (std::array<Z, 4>& tb : fat) for (int grow = 0; grow < 8; ++grow) {
      std::array<Z, 4> big = tb; for (int j = 0; j < 2; ++j) { const double r = wid(tb[o0 + j]); big[o0 + j] = {tb[o0 + j].lo - 0.5 * r, tb[o0 + j].hi + 0.5 * r}; }
      Z K[6]; if (!prove2(big.data(), K)) break;
      tb = big;
    }
    run.lo = all.front()[tc].lo; run.hi = all.back()[tc].hi;
    run.samples.assign(path[0].rbegin(), path[0].rend()); { std::array<double, 4> sm; for (int a = 0; a < 4; ++a) sm[a] = mid(X0[a]); run.samples.push_back(sm); } run.samples.insert(run.samples.end(), path[1].begin(), path[1].end());
    // 2. exact points of the edge on the arc: rational values of tau with small denominators inside the run
    int hits = 0; bool off = false;
    auto tryAt = [&](const Q& tau) {
      const double t = tau.toDouble(); int tb = -1;
      for (int i = 0; i < (int)all.size(); ++i) if (all[i][tc].lo <= t && t <= all[i][tc].hi) { tb = i; break; }
      if (tb < 0) return;
      const Z& A0 = all[tb][o0]; const Z& A1 = all[tb][o0 + 1];
      const double bx[4] = {A0.lo, A0.hi, A1.lo, A1.hi};
      // (2026-12-20) The box of a tube may reach beyond the other patch's square (the run starts at a point of the other
      // patch's own side: two balls that touch in a point of both equators, a ball that touches a tube along a side of its
      // patches). The exact test then asks the other patch's POLYNOMIAL surface as far beyond the square as the box
      // reaches (pad): the three equations and the tubes of step 1 know nothing of the square, so a point found there is
      // a zero of the third equation on the arc like any other, and none found is the proof that the third equation is
      // not zero at this tau - the arc has exactly one point in the box for this tau, and that point is no common zero.
      // Until this date a miss in such a box decided nothing and the next tau was tried: up to 2^20 exact tests for one
      // call (measured: 181,315 tests and 70 s for a run a sixth of the side long, 1 hit), and the caller calls again.
      const double over = std::max(std::max(-A0.lo, A0.hi - 1), std::max(-A1.lo, A1.hi - 1)); const bool inside = A0.lo > 0 && A0.hi < 1 && A1.lo > 0 && A1.hi < 1;
      static const bool oldMiss = std::getenv("GEONEL_SSI_OLDSEAMMISS") != nullptr;  // (the behaviour before this date, to compare)
      const bool padded = !inside && !oldMiss && over >= 0 && over < 1;
      const std::vector<EdgeCross> xs = pointOnPatch(other, edgePoint(tau), padded ? Q::fromDouble(over) + Q(BigInt(1), BigInt(4096)) : Q(0), bx); bool hit = false;
      for (const EdgeCross& x : xs) if (within(zOf(x.tauP), A0) && within(zOf(x.tauQ), A1)) hit = true;
      if (hit) { ++hits; return; }
      // no point of the other patch there: if the whole box of the tube is inside the other patch's square, the edge is not on it at this tau
      if (inside || padded) off = true;
    };
    for (long long den = 2; den <= (1LL << 20) && hits < need && !off; den *= 2)
      for (long long num = 1; num < den && hits < need && !off; num += 2) {
        const double t = (double)num / (double)den; if (!(t > run.lo && t < run.hi)) continue;
        tryAt(Q(BigInt(num), BigInt(den)));
      }
    if (off || hits < need) continue;  // the edge only passes through the other patch at the point (or the run is too short to prove)
    run.points = hits;
    // 3. thick tubes: all zeros of the system near the run are the edge's points
    std::function<void(const std::array<Z, 4>&, int)> thick = [&](const std::array<Z, 4>& tb, int depth) {
      for (double w = 0.02; w >= 1e-7; w *= 0.25) {
        Z X[4]; for (int a = 0; a < 4; ++a) X[a] = tb[a]; X[k] = {e - w, e + w};
        int fr[3] = {k, o0, o0 + 1}; double c[3]; Z Y[3];
        for (int j = 0; j < 3; ++j) { Y[j] = X[fr[j]]; c[j] = mid(Y[j]); } c[0] = (double)e;
        const double l0 = mid(X[tc]);
        Z Xm[4], Xl[4]; for (int j = 0; j < 3; ++j) Xm[fr[j]] = Xl[fr[j]] = thin(c[j]); Xm[tc] = thin(l0); Xl[tc] = X[tc];
        const FJ fm = evalF(P, Q_, Xm, 1), fl = evalF(P, Q_, Xl, 1), fx = evalF(P, Q_, X, 1);
        Z Gc[6], Gl[6], D[6][6], K[6];
        for (int i = 0; i < 3; ++i) { Gc[i] = fm.F[i]; Gl[i] = fl.J[i][tc]; for (int j = 0; j < 3; ++j) D[i][j] = fx.J[i][fr[j]]; }
        if (!krawczyk(3, c, Y, Gc, D, K, Gl, X[tc] - thin(l0))) continue;
        std::array<Iv, 4> zn; for (int a = 0; a < 4; ++a) zn[a] = Iv{X[a].lo, X[a].hi};
        run.zones.push_back(zn); return;
      }
      if (depth >= 14) throw Unsupported("an edge of a patch lies on the other patch, and the two surfaces touch along it (no proof that they cross)");
      // a shorter tube, its box drawn closer around the arc (the arc is the only solution of the two equations in the old box)
      const double m = mid(tb[tc]);
      for (int hf = 0; hf < 2; ++hf) {
        std::array<Z, 4> half = tb; if (hf == 0) half[tc].hi = m; else half[tc].lo = m;
        Z K[6];
        // (The room left around the arc must stay wider than the rounding of the test itself. Where the arc is exactly
        // a line of the other patch's parameters - a wall hanging from the curve s = 1/2 of a graph - K is a point,
        // and a box drawn 1e-12 around it was narrower than the enclosure the three-equation test computes (1e-11):
        // that test then failed at every size, and a wall that crosses the graph squarely was refused as "touching".)
        if (prove2(half.data(), K)) for (int j = 0; j < 2; ++j) { const double pad = 0.25 * wid(K[j]) + std::max(1e-9, 0.05 * wid(tb[o0 + j])); half[o0 + j] = {std::max(tb[o0 + j].lo, K[j].lo - pad), std::min(tb[o0 + j].hi, K[j].hi + pad)}; }
        thick(half, depth + 1);
      }
    };
    // (on the face itself the wide boxes of step 1 serve: the fewer and wider, the sooner a box of the search fits into one)
    for (const std::array<Z, 4>& tb : fat) { std::array<Iv, 4> tn; for (int a = 0; a < 4; ++a) tn[a] = Iv{tb[a].lo, tb[a].hi}; run.tubes.push_back(tn); }
    for (const std::array<Z, 4>& tb : all) thick(tb, 0);
    out = run; return true;
  }
  return false;
}

}  // namespace nssi_detail

// Does the edge of a patch (coordinate `coord` of the box fixed at `side`: 0 = u, 1 = v of P; 2 = s, 3 = t of Q) lie on
// the other patch around its point at the rational parameter tau? True: `out` holds the proved run (see seamRun).
inline bool edgeOnPatch(const BezierPatch& P, const BezierPatch& Q_, int coord, int side, const Q& tau, SeamRun& out, const SsiOptions& opt = SsiOptions()) {
  return nssi_detail::seamRun(P, Q_, nssi_detail::prepare(P), nssi_detail::prepare(Q_), coord, side, tau, nullptr, opt, out);
}

// The intersection curve of two patches: its special points and how the arcs join them. Throws Unsupported where the
// topology cannot be proved (see the top of the file).
// (intersectPatchesIn: in a given frame of the pair. intersectPatches: in the pair's own frame, and where that is
// refused, in the frame of the solids as it always was - both are proofs of the same statement, and either will do.
// The second try keeps what was solved before the frame: a box's face through the poles of a ball, its seam in the
// face, is proved in the solids' frame (half-integer coordinates) and not in the pair's, tests_nurbs_boolean.)
inline PatchIntersection intersectPatchesIn(const BezierPatch& Pb, const BezierPatch& Qb, const SsiOptions& opt, const nssi_detail::PairFrame& frame, nssi_detail::FrontTrace* trace = nullptr) {
  using namespace nssi_detail;
  const IPatch P = prepare(Pb, &frame), Q_ = prepare(Qb, &frame);
  PatchIntersection R;
  const Z unit{0.0, 1.0};
  if (opt.tubesOut) opt.tubesOut->clear();
  // (what an earlier call for these two patches found before it followed the curves - steps 1 and 2 below -, where it
  //  holds for this call: taken, and the two searches are not made again)
  const std::shared_ptr<const SsiFront> fits = frontFits(Pb, Qb, opt); const int part = frame.on ? 0 : 1;
  const bool taken = fits && fits->part[part].have && frontPartFor(fits->part[part], opt);
  bool askedCrossings = false;

  // 1. the points where the curve crosses the boundary: one coordinate fixed at 0 or 1
  auto sideNo = [](int coord, int side) { return coord % 2 == 0 ? (side ? 1 : 3) : (side ? 2 : 0); };  // as nsolid_detail::side numbers the sides
  auto tauOf = [](const Z& x, int sd) { return sd < 2 ? x : Z{lower(1.0 - x.hi), upper(1.0 - x.lo)}; };
  // (first all eight sides: an edge that lies on the other patch along a piece makes its side's search fail at a box on
  // that piece. The piece is then proved - seamRun - and the search repeated without the boxes of the proved piece)
  std::vector<SeamRun> runs; std::vector<Root> sideRoots[4][2];
  auto tcOf = [](int k) { return k < 2 ? 1 - k : 5 - k; };
  if (taken) { runs = fits->part[part].runs; R.nodes = fits->part[part].nodes; R.boxes = fits->part[part].boxes; ++ssiFrontTaken(); }
  SsiTick tickSides(0);
  if (!taken) for (int k = 0; k < 4; ++k) for (int e = 0; e < 2; ++e) {
    System S; S.P = &P; S.Q_ = &Q_; S.n = 3; int m = 0; for (int a = 0; a < 4; ++a) if (a != k) S.free[m++] = a;
    Z X0[4] = {unit, unit, unit, unit}; X0[k] = thin((double)e);
    for (int round = 0;; ++round) {
      std::vector<Skip> skip; for (const SeamRun& r : runs) if (r.coord == k && r.side == e) skip.push_back({&r.tubes, tcOf(k)});
      const double inf = std::numeric_limits<double>::infinity(); Z failed[4] = {{inf, -inf}, {inf, -inf}, {inf, -inf}, {inf, -inf}};
      try { sideRoots[k][e] = solveAll(S, X0, opt, R.boxes, 0, &skip, failed); break; }
      catch (const Unsupported&) {
        if (!(failed[0].lo <= failed[0].hi) || round >= 24) throw;
        // The proof may start from any point of the run. A point with a small denominator near the failed box keeps the
        // exact arithmetic small (the middle of the box itself has a denominator of 53 bits, and the exact test of
        // one such point can take hours); the run found must reach the failed box, or a nearer point is tried.
        if (nsolid_detail::isPoint(nsolid_detail::side(k < 2 ? Pb : Qb, sideNo(k, e)))) {  // (a side that is a point - a pole - on the other patch: not a run)
          // Said as what it is, where the exact test confirms it: the pole (a rational point) lies on the other patch.
          // The curve of the two then runs through the pole, where the patch's own parameters stop being a chart.
          // (Asked only of a bilinear patch - the face of a block, a flat face: there the exact test is cheap.)
          const std::vector<H4> pole = nsolid_detail::side(k < 2 ? Pb : Qb, sideNo(k, e)); const BezierPatch& other = k < 2 ? Qb : Pb; bool on = false;
          if (other.du == 1 && other.dv == 1) { try { on = !pointOnPatch(other, pole.front()).empty(); } catch (const Unsupported&) {} }
          if (on) throw Unsupported("the intersection of two patches: a pole of a patch (a side that is a single point: the apex of a cone, the pole of a cap of revolution) lies on the other patch, and the curve runs through it (not yet)");
          throw;
        }
        SeamRun run; bool have = false; long long lastNum = -1, lastDen = 0;
        for (int bits = 3; bits <= 20 && !have; bits += bits < 10 ? 1 : 2) {
          const long long den = 1LL << bits; long long num = std::llround(mid(failed[tcOf(k)]) * (double)den); if (num < 0) num = 0; if (num > den) num = den;
          if (lastDen > 0 && num * lastDen == lastNum * den) continue;  // the same point as the last one tried
          lastNum = num; lastDen = den;
          SeamRun r; if (!seamRun(Pb, Qb, P, Q_, k, e, Q(BigInt(num), BigInt(den)), nullptr, opt, r)) continue;
          if (covered(failed, r.tubes, tcOf(k))) { run = r; have = true; }
        }
        if (!have) throw;
        // (a run proved in pieces - the search asked again where a piece ended - is one run)
        bool merged = false;
        for (SeamRun& o : runs) {
          if (merged || o.coord != k || o.side != e) continue;
          bool meet = false;
          for (const auto& x : o.tubes) for (const auto& y : run.tubes) { bool ov = true; for (int a = 0; a < 4; ++a) if (x[a].hi < y[a].lo || y[a].hi < x[a].lo) ov = false; if (ov) meet = true; }
          if (!meet) continue;
          o.tubes.insert(o.tubes.end(), run.tubes.begin(), run.tubes.end()); o.zones.insert(o.zones.end(), run.zones.begin(), run.zones.end());
          o.samples.insert(o.samples.end(), run.samples.begin(), run.samples.end()); const int tc = tcOf(k);
          std::sort(o.samples.begin(), o.samples.end(), [tc](const std::array<double, 4>& x, const std::array<double, 4>& y) { return x[tc] < y[tc]; });
          o.lo = std::min(o.lo, run.lo); o.hi = std::max(o.hi, run.hi); o.points += run.points; merged = true;
        }
        if (!merged) runs.push_back(run);
      }
    }
  }
  // is the point x (a box) a point of a proved run on the side coord = side?
  auto onRun = [&](int coord, int side, const Iv* x) {
    Z B[4]; for (int a = 0; a < 4; ++a) B[a] = zOf(x[a]);
    for (const SeamRun& r : runs) if (r.coord == coord && r.side == side && covered(B, r.tubes, tcOf(coord))) return true;  // (the point may sit where two boxes of the run meet)
    return false;
  };
  if (!taken) for (int k = 0; k < 4; ++k) for (int e = 0; e < 2; ++e) {
    System S; S.P = &P; S.Q_ = &Q_; S.n = 3; int m = 0; for (int a = 0; a < 4; ++a) if (a != k) S.free[m++] = a;
    for (const Root& r : sideRoots[k][e]) {
      // where the point lies against the square of the three free coordinates
      bool outside = false; int straddle = -1, straddles = 0;
      for (int a = 0; a < 3; ++a) { const Z& x = r.x[S.free[a]]; if (x.hi < 0 || x.lo > 1) outside = true; else if (!(x.lo > 0 && x.hi < 1)) { straddle = S.free[a]; ++straddles; } }
      if (outside) continue;
      SsiNode n; n.kind = 0; n.coord = k; n.side = e; for (int a = 0; a < 4; ++a) { n.x[a] = Iv{r.x[a].lo, r.x[a].hi}; n.unique[a] = Iv{r.unique[a].lo, r.unique[a].hi}; }
      if (straddles == 0) { R.nodes.push_back(n); continue; }
      // The point may lie on a second side. On a side of the same patch: a corner of that patch (refused). On a side of
      // the other patch: two edges may cross here. That is decided exactly - the two edge curves are intersected as
      // rational curves - and the crossing found is this point if it lies in the box in which this point is the only one.
      if (straddles > 1) throw Unsupported("the intersection of two patches: the curve passes through a corner of a patch and an edge of the other");
      if ((straddle < 2) == (k < 2)) {
        // A corner of one patch (two of its own coordinates fixed) on the other patch. The corner is a rational point:
        // whether the other patch passes through it is decided exactly, and the parameters found are this point if
        // they lie in the box in which this point is the only one.
        const int e2 = r.x[straddle].lo <= 0 ? 0 : 1; const bool ofP = k < 2; const BezierPatch& own = ofP ? Pb : Qb; const BezierPatch& other = ofP ? Qb : Pb;
        const int cu = (k % 2 == 0 ? e : e2), cv = (k % 2 == 0 ? e2 : e), o0 = ofP ? 2 : 0;
        const std::vector<EdgeCross> xs = pointOnPatch(other, own.at(cu ? own.du : 0, cv ? own.dv : 0)); int hit = -1;
        for (const EdgeCross& c : xs) if (within(zOf(c.tauP), r.unique[o0]) && within(zOf(c.tauQ), r.unique[o0 + 1])) { if (hit >= 0) throw BoolError("internal", "intersectPatches: a corner on a patch twice in a box with one point"); hit = (int)(&c - xs.data()); }
        if (hit < 0) throw Unsupported("the intersection of two patches: the curve passes a corner of a patch closer than can be told apart");
        if (!(xs[hit].tauP.lo > 0 && xs[hit].tauP.hi < 1 && xs[hit].tauQ.lo > 0 && xs[hit].tauQ.hi < 1)) throw Unsupported("the intersection of two patches: a corner of a patch on an edge of the other");
        n.coord2 = straddle; n.side2 = e2; n.cross = -2; n.x[straddle] = Iv{(double)e2, (double)e2};
        bool known = false; for (const SsiNode& o : R.nodes) if (o.kind == 0 && o.cross == -2 && ((o.coord == n.coord && o.side == n.side && o.coord2 == n.coord2 && o.side2 == n.side2) || (o.coord == n.coord2 && o.side == n.side2 && o.coord2 == n.coord && o.side2 == n.side))) known = true;
        if (known) continue;
        Z Xn[4], T[4]; for (int a = 0; a < 4; ++a) Xn[a] = zOf(n.x[a]);
        tangent(evalF(P, Q_, Xn, 1), T);
        const int s1 = sgn(T[k]), s2 = sgn(T[straddle]);
        if (s1 != 2 && s2 == 2 && onRun(straddle, e2, n.x)) { n.seamEnd = true; R.nodes.push_back(n); continue; }  // the end of a piece of the edge that lies on the other patch
        if (s1 == 2 || s2 == 2) throw Unsupported("the intersection of two patches: the curve leaves a corner of a patch along one of its edges");
        const bool in1 = (s1 > 0) == (e == 0), in2 = (s2 > 0) == (e2 == 0);
        if (in1 != in2) continue;  // the curve passes the corner outside this patch
        R.nodes.push_back(n); continue;
      }
      const int e2 = r.x[straddle].lo <= 0 ? 0 : 1, kP = k < 2 ? k : straddle, kQ = k < 2 ? straddle : k, eP = k < 2 ? e : e2, eQ = k < 2 ? e2 : e;
      const int sP = sideNo(kP, eP), sQ = sideNo(kQ, eQ), freeP = kP == 0 ? 1 : 0, freeQ = kQ == 2 ? 3 : 2;
      askedCrossings = true; if (trace) trace->asked = true;
      const std::vector<EdgeCross> xs = opt.edgeCrossings ? opt.edgeCrossings(sP, sQ) : edgeCrossings(nsolid_detail::side(Pb, sP), nsolid_detail::side(Qb, sQ));
      const Z uP = tauOf(r.unique[freeP], sP), uQ = tauOf(r.unique[freeQ], sQ); int hit = -1;
      for (const EdgeCross& c : xs) if (within(zOf(c.tauP), uP) && within(zOf(c.tauQ), uQ)) { if (hit >= 0) throw BoolError("internal", "intersectPatches: two crossings of two edges in a box with one point"); hit = (int)(&c - xs.data()); }
      if (hit < 0) throw Unsupported("the intersection of two patches: the curve passes an edge closer than can be told apart");
      if (!(xs[hit].tauP.lo > 0 && xs[hit].tauP.hi < 1 && xs[hit].tauQ.lo > 0 && xs[hit].tauQ.hi < 1)) throw Unsupported("the intersection of two patches: the curve passes through a corner of a patch");
      n.coord2 = straddle; n.side2 = e2; n.cross = xs[hit].id; n.x[straddle] = Iv{(double)e2, (double)e2};
      bool known = false; for (const SsiNode& o : R.nodes) if (o.cross == n.cross && o.kind == 0 && ((o.coord == n.coord && o.side == n.side && o.coord2 == n.coord2 && o.side2 == n.side2) || (o.coord == n.coord2 && o.side == n.side2 && o.coord2 == n.coord && o.side2 == n.side))) known = true;  // found from the other side already
      if (known) continue;
      // the curve runs into the square from this point only if it moves inwards in both fixed coordinates at once
      Z Xn[4], T[4]; for (int a = 0; a < 4; ++a) Xn[a] = zOf(n.x[a]);
      tangent(evalF(P, Q_, Xn, 1), T);
      const int s1 = sgn(T[k]), s2 = sgn(T[straddle]);
      if (s1 != 2 && s2 == 2 && onRun(straddle, e2, n.x)) { n.seamEnd = true; R.nodes.push_back(n); continue; }  // the end of a piece of the edge that lies on the other patch
      if (s1 == 2 || s2 == 2) throw Unsupported("the intersection of two patches: the curve touches an edge of a patch where two edges cross");
      const bool in1 = (s1 > 0) == (e == 0), in2 = (s2 > 0) == (e2 == 0);  // going with the field moves inwards in that coordinate
      if (in1 != in2) continue;  // it only touches this pair's square at its edge: the curve lies in the two neighbouring pairs
      R.nodes.push_back(n);
    }
  }
  // 2. the points where a linear function of the four parameters stops growing along the curve (these include every
  // point where the Jacobian drops rank: there the search throws). The function is a general one by default: a
  // coordinate itself turns exactly on a seam of the other patch whenever the two shapes share a plane of symmetry,
  // and such a point cannot be placed inside or outside the square. Other functions are tried when one fails (a curve
  // along which the function is constant turns everywhere).
  tickSides.end();
  if (!taken) {
    SsiTick tickTurn(1);
    static const double general[2][4] = {{1.0, 0.618034, -0.414214, 0.271828}, {0.301030, -1.0, 0.577216, 0.693147}};
    std::vector<int> order;  // 0..3: a coordinate; 4, 5: the general functions
    if (opt.turnCoord >= 0 && opt.turnCoord < 4) { order.push_back(opt.turnCoord); order.push_back(4); order.push_back(5); for (int k = 1; k < 4; ++k) order.push_back((opt.turnCoord + k) % 4); }
    else order = {4, 5, 0, 1, 2, 3};
    const int nTry = (int)order.size();
    // The six functions are asked in a first round with a small budget each, and, where none ends, in a second round
    // with the whole budget. Which of them end does not depend on the order they are asked in; whose points are
    // used does - any of them closes the search, the curves are the same (SsiOptions::turnCoord).
    // The first round is as it always was: where a function ends in it, the nodes are the same to the last bit.
    // The second round (measured on real parts, 2026-12-11: a torus and a cylinder that share a circle - along it
    // two of the four parameters stand still and the other two run together, so that four of the six functions
    // hardly change along the curve - spent 1.3 million boxes on the functions that do not end before it came to
    // one that does, in 0.12 million) (a) goes on with each search where the first round left it (Search), (b) leaves
    // out the functions that the first round refused for another reason than its budget - they would be refused in
    // the same words -, and (c) asks first the function whose search got furthest in the first round (Search::left;
    // equal: in the old order). Where every function fails, the refusal is the one of the last function of the old
    // order, as before.
    if (ssiTurnOrder() && !ssiPlainEval()) {
      std::vector<Skip> skip; for (const SeamRun& r : runs) skip.push_back({&r.zones, tcOf(r.coord)});
      const Z X0[4] = {unit, unit, unit, unit};
      struct Try { Search s; bool final = false; std::exception_ptr why; };
      std::vector<Try> tries((size_t)nTry);
      auto go = [&](int at, int budget) {  // true: the search of function order[at] has ended and its points are in R.nodes
        Try& t = tries[(size_t)at]; const int k = order[(size_t)at], before = t.s.boxes;
        std::vector<SsiNode> found;
        try {
          struct Count { int& total; const Search& s; int before; ~Count() { total += s.boxes - before + (s.ranOut ? 1 : 0); } } count{R.boxes, t.s, before};
          t.s.run(budget);
        } catch (const Unsupported&) { t.why = std::current_exception(); t.final = !t.s.ranOut; return false; }
        try {
          for (const Root& r : t.s.roots) {
            if (inDomain(t.s.S, r) < 0) continue;
            SsiNode n; n.kind = 1; n.coord = k; for (int a = 0; a < 4; ++a) { n.x[a] = Iv{r.x[a].lo, r.x[a].hi}; n.unique[a] = Iv{r.unique[a].lo, r.unique[a].hi}; }
            found.push_back(n);
          }
        } catch (const Unsupported&) { t.why = std::current_exception(); t.final = true; return false; }
        R.nodes.insert(R.nodes.end(), found.begin(), found.end());
        return true;
      };
      const int small = opt.maxBoxes / 16 > 0 ? opt.maxBoxes / 16 : opt.maxBoxes;
      bool ended = false;
      for (int at = 0; at < nTry && !ended; ++at) {
        const int k = order[(size_t)at];
        System S; S.P = &P; S.Q_ = &Q_; S.n = 4; S.turn = true; for (int a = 0; a < 4; ++a) S.cov[a] = k < 4 ? (a == k ? 1.0 : 0.0) : general[k - 4][a];
        tries[(size_t)at].s.start(S, X0, opt, &skip);
        ended = go(at, small);
      }
      if (!ended) {
        ++ssiTurnSecond();
        std::vector<std::pair<double, int>> second;
        for (int at = 0; at < nTry; ++at) if (!tries[(size_t)at].final) second.push_back({tries[(size_t)at].s.left(), at});
        std::stable_sort(second.begin(), second.end(), [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first < b.first; });
        for (const auto& sd : second) if (go(sd.second, opt.maxBoxes)) { ended = true; break; }
        if (!ended) std::rethrow_exception(tries[(size_t)nTry - 1].why);
      }
    } else
    for (int attempt = 0;; ++attempt) {
      const int k = order[attempt % nTry]; if (attempt == nTry) ++ssiTurnSecond();
      System S; S.P = &P; S.Q_ = &Q_; S.n = 4; S.turn = true; for (int a = 0; a < 4; ++a) S.cov[a] = k < 4 ? (a == k ? 1.0 : 0.0) : general[k - 4][a];
      const Z X0[4] = {unit, unit, unit, unit};
      std::vector<SsiNode> found;
      std::vector<Skip> skip; for (const SeamRun& r : runs) skip.push_back({&r.zones, tcOf(r.coord)});
      try {
        // (each function gets its own budget, a small one in the first round: a curve that runs almost along a level
        // line of the function makes this search slow, and another function is then the better choice)
        for (const Root& r : solveAll(S, X0, opt, R.boxes, attempt < nTry ? opt.maxBoxes / 16 : opt.maxBoxes, &skip)) {
          if (inDomain(S, r) < 0) continue;
          SsiNode n; n.kind = 1; n.coord = k; for (int a = 0; a < 4; ++a) { n.x[a] = Iv{r.x[a].lo, r.x[a].hi}; n.unique[a] = Iv{r.unique[a].lo, r.unique[a].hi}; }
          found.push_back(n);
        }
      } catch (const Unsupported&) { if (attempt == 2 * nTry - 1) throw; continue; }
      R.nodes.insert(R.nodes.end(), found.begin(), found.end());
      break;
    }
  }
  // (the two searches have ended: what they found is kept with the result - not where the crossings of two edges
  //  were asked of the caller, SsiOptions::edgeCrossings: those are the caller's numbers. A front given that fits
  //  the patches and the options keeps its other part.)
  if (taken) R.front = fits;
  else if (!askedCrossings || !opt.edgeCrossings) {
    const std::shared_ptr<SsiFront> F = fits ? std::make_shared<SsiFront>(*fits) : frontNew(Pb, Qb, opt);
    SsiFront::Part& pt = F->part[part]; pt = SsiFront::Part(); pt.have = true; pt.local = askedCrossings; pt.nodes = R.nodes; pt.runs = runs; pt.boxes = R.boxes;
    R.front = F;
  } else R.front = fits;
  if (trace) { trace->front = R.front; trace->done = true; }
  // (a point on a third surface that lies on a piece of an edge on the other patch: that piece would have to be cut there. Not yet.)
  for (const SsiNode& n : opt.extraNodes) for (const SeamRun& r : runs) for (const auto& z : r.zones) {
    bool meet = true; for (int a = 0; a < 4; ++a) if (n.x[a].hi < z[a].lo || z[a].hi < n.x[a].lo) meet = false;
    if (meet) throw Unsupported("the intersection of two patches: a third surface crosses a curve that runs along an edge of a patch (not yet)");
  }
  for (SsiNode n : opt.extraNodes) { n.kind = 2; R.nodes.push_back(n); }
  const int N = (int)R.nodes.size();
  std::vector<std::array<Z, 4>> nx(N); for (int n = 0; n < N; ++n) for (int a = 0; a < 4; ++a) nx[n][a] = zOf(R.nodes[n].x[a]);

  // 3. the direction field at every node, and the ways out of it: a boundary node has one (into the box), a turning node two
  // next[n][d]: the node reached from n going with the field (d = 1) or against it (d = 0); -2: no such way; -1: not followed yet
  std::vector<std::array<int, 2>> next(N, {-2, -2}); std::vector<std::array<std::vector<std::array<double, 4>>, 2>> path(N);
  for (int n = 0; n < N; ++n) {
    const SsiNode& nd = R.nodes[n];
    if (nd.kind != 0) { next[n] = {-1, -1}; continue; }
    if (nd.seamEnd) continue;  // the curve does not enter the box here
    Z T[4]; tangent(evalF(P, Q_, nx[n].data(), 1), T);
    const int s = sgn(T[nd.coord]);
    if (s == 2) throw Unsupported("the intersection of two patches: the curve touches an edge of a patch");
    const bool inward = (s > 0) == (nd.side == 0);  // going with the field enters the box
    next[n][inward ? 1 : 0] = -1;
  }

  // 4. follow the curve from node `from` in direction d (1: with the field) to the next node, by tubes
  auto follow = [&](int from, int d) -> int {
    Z cur[4]; for (int a = 0; a < 4; ++a) cur[a] = nx[from][a];
    int sitting = from; double h = 0.05; SsiArcTubes kept; kept.from = from; kept.dir = d;
    for (;;) {
      if (++R.tubes > opt.maxTubes) throw Unsupported("the intersection of two patches: following the curve ran out of its budget");
      double c0[4]; Z Xc[4]; for (int a = 0; a < 4; ++a) { c0[a] = mid(cur[a]); Xc[a] = thin(c0[a]); }
      Z Ti[4]; tangent(evalF(P, Q_, Xc, 1), Ti);
      double T[4]; int k = 0; for (int a = 0; a < 4; ++a) { T[a] = (d ? 1.0 : -1.0) * mid(Ti[a]); if (std::fabs(T[a]) > std::fabs(T[k])) k = a; }
      if (!(std::fabs(T[k]) > 0) || !std::isfinite(T[k])) throw Unsupported("the intersection of two patches: no direction at a point of the curve");
      const double dir = T[k] > 0 ? 1.0 : -1.0;
      bool stepped = false;
      for (; h >= opt.minStep; h *= 0.5) {
        // the tube: coordinate k over [the point, the point + dir h]; the other three around the predicted middle
        const double end = c0[k] + dir * h;
        Z X[4]; X[k] = {std::min(cur[k].lo, end), std::max(cur[k].hi, end)};
        int fr[3], m = 0; for (int a = 0; a < 4; ++a) if (a != k) fr[m++] = a;
        double c[3]; Z Y[3];
        for (int j = 0; j < 3; ++j) {
          const int a = fr[j]; const double slope = T[a] / std::fabs(T[k]), r = 0.75 * h * std::fabs(slope) + 0.1 * h + 2 * wid(cur[a]);
          c[j] = c0[a] + 0.5 * h * slope; Y[j] = {std::min(c[j] - r, cur[a].lo), std::max(c[j] + r, cur[a].hi)}; X[a] = Y[j];
          c[j] = mid(Y[j]);
        }
        // G at the centre for every value of the parameter lies in F(lambda0, c) + F_lambda([lambda], c) (lambda - lambda0)
        const double l0 = mid(X[k]);
        Z Xm[4], Xl[4]; for (int j = 0; j < 3; ++j) { Xm[fr[j]] = thin(c[j]); Xl[fr[j]] = thin(c[j]); }
        Xm[k] = thin(l0); Xl[k] = X[k];
        const FJ fm = evalF(P, Q_, Xm, 1), fl = evalF(P, Q_, Xl, 1), fx = evalF(P, Q_, X, 1);
        Z Gc[6], Gl[6], D[6][6], K[6];
        for (int i = 0; i < 3; ++i) { Gc[i] = fm.F[i]; Gl[i] = fl.J[i][k]; for (int j = 0; j < 3; ++j) D[i][j] = fx.J[i][fr[j]]; }
        if (!krawczyk(3, c, Y, Gc, D, K, Gl, X[k] - thin(l0))) continue;
        // the curve in this box is one arc, a graph over coordinate k. Which nodes lie on it ahead of the point?
        int hit = -1; bool unclear = false;
        for (int n = 0; n < N && !unclear; ++n) {
          const std::array<Z, 4>& ndx = nx[n];
          bool in = true, out = false; for (int a = 0; a < 4; ++a) { if (!within(ndx[a], X[a])) in = false; if (apart(ndx[a], X[a])) out = true; }
          if (out) continue;
          if (!in) { unclear = true; break; }  // the node's box sticks out of the tube: try another tube
          if (n == sitting) continue;          // the node the point sits at
          const bool ahead = dir > 0 ? ndx[k].lo > cur[k].hi : ndx[k].hi < cur[k].lo, behind = dir > 0 ? ndx[k].hi < cur[k].lo : ndx[k].lo > cur[k].hi;
          if (behind) continue;
          if (!ahead) { unclear = true; break; }
          if (hit < 0) { hit = n; continue; }
          const std::array<Z, 4>& hnx = nx[hit];
          if (apart(ndx[k], hnx[k])) { if (dir > 0 ? ndx[k].hi < hnx[k].lo : ndx[k].lo > hnx[k].hi) hit = n; } else unclear = true;
        }
        if (unclear) continue;
        if (opt.tubesOut) { std::array<Iv, 4> tb; tb[(size_t)k] = Iv{X[k].lo, X[k].hi}; for (int j = 0; j < 3; ++j) tb[(size_t)fr[j]] = Iv{K[j].lo, K[j].hi}; kept.boxes.push_back(tb); }  // (for every value of coordinate k the one point of the curve lies in Krawczyk's box K, which lies in Y: krawczyk)
        if (hit >= 0) { if (opt.tubesOut) { kept.to = hit; opt.tubesOut->push_back(kept); } std::array<double, 4> s; for (int a = 0; a < 4; ++a) s[a] = mid(nx[hit][a]); path[from][d].push_back(s); return hit; }
        // no node: move the point to the far end of the tube (the unique point of the curve there)
        Z Be[4]; for (int j = 0; j < 3; ++j) Be[j] = K[j];
        shrink(3, Be, [&](const Z* Bx, const double* cc, Z* g, Z (*dd)[6]) {
          Z Xb[4], Xp[4]; Xb[k] = Xp[k] = thin(end);
          for (int j = 0; j < 3; ++j) { Xb[fr[j]] = Bx[j]; Xp[fr[j]] = thin(cc[j]); }
          const FJ fp = evalF(P, Q_, Xp, 1), fe = evalF(P, Q_, Xb, 1);
          for (int i = 0; i < 3; ++i) { g[i] = fp.F[i]; for (int j = 0; j < 3; ++j) dd[i][j] = fe.J[i][fr[j]]; }
        });
        Z Xe[4]; Xe[k] = thin(end); for (int j = 0; j < 3; ++j) Xe[fr[j]] = Be[j];
        for (int a = 0; a < 4; ++a) cur[a] = Xe[a];
        for (int a = 0; a < 4; ++a) if (cur[a].hi < -0.5 || cur[a].lo > 1.5) throw BoolError("internal", "intersectPatches: the curve left the box without crossing its boundary");
        std::array<double, 4> s; for (int a = 0; a < 4; ++a) s[a] = mid(cur[a]); path[from][d].push_back(s);
        sitting = -1; stepped = true; h = std::min(0.2, h * 1.5);
        break;
      }
      if (!stepped) throw Unsupported("the intersection of two patches: the surfaces touch or nearly touch along the curve (no proof at the smallest step)");
    }
  };
  // arriving at a turning node while going with the field uses up that node's way against the field, and the reverse
  SsiTick tickFollow(2);
  for (int n = 0; n < N; ++n) for (int d = 0; d < 2; ++d) {
    if (next[n][d] != -1) continue;
    const int to = follow(n, d);
    next[n][d] = to;
    const int back = R.nodes[to].kind != 0 ? 1 - d : (next[to][0] != -2 ? 0 : 1);
    if (R.nodes[to].kind == 0 && next[to][1 - back] != -2) throw BoolError("internal", "intersectPatches: a boundary point with two ways out");
    if (R.nodes[to].kind == 0 && ((back == 1) == (d == 1))) throw BoolError("internal", "intersectPatches: the curve arrives at a boundary point against its direction");
    if (opt.bothWays && next[to][back] == -1) { const int again = follow(to, back); if (again != n) throw BoolError("internal", "intersectPatches: an arc followed from its two ends does not agree"); }
    if (next[to][back] >= 0 && next[to][back] != n) throw BoolError("internal", "intersectPatches: an arc followed from its two ends does not agree");
    next[to][back] = n;
    if (path[to][back].empty()) { path[to][back].assign(path[n][d].rbegin(), path[n][d].rend()); if (!path[to][back].empty()) path[to][back].erase(path[to][back].begin()); std::array<double, 4> s; for (int a = 0; a < 4; ++a) s[a] = mid(nx[n][a]); path[to][back].push_back(s); }
  }

  tickFollow.end();
  // 5. the curves: chains from boundary node to boundary node, then the closed ones
  std::vector<char> seen(N, 0);
  auto walk = [&](int start, int d0, bool closed) {
    SsiCurve c; c.closed = closed; c.along = d0 != 0; int n = start, d = d0;
    std::array<double, 4> s; for (int a = 0; a < 4; ++a) s[a] = mid(nx[n][a]); c.samples.push_back(s);
    for (int guard = 0;; ++guard) {
      if (guard > N) throw BoolError("internal", "intersectPatches: a chain of arcs does not end");
      seen[n] = 1; c.nodes.push_back(n); c.nodeSample.push_back((int)c.samples.size() - 1);
      if (next[n][d] < 0) throw BoolError("internal", "intersectPatches: a way out of a node was not followed");
      c.samples.insert(c.samples.end(), path[n][d].begin(), path[n][d].end());
      const int to = next[n][d];
      if (R.nodes[to].kind == 0) { seen[to] = 1; c.nodes.push_back(to); c.nodeSample.push_back((int)c.samples.size() - 1); break; }
      if (to == start) break;
      n = to;  // a turning node: leave it the same way along the field
    }
    R.curves.push_back(c);
  };
  // the pieces of edges that lie on the other patch: each from its one end to the other
  for (const SeamRun& r : runs) {
    const int tc = tcOf(r.coord); std::vector<int> ends;
    for (int n = 0; n < N; ++n) { const SsiNode& nd = R.nodes[n]; if (nd.kind == 0 && nd.seamEnd && nd.coord2 == r.coord && nd.side2 == r.side && onRun(r.coord, r.side, nd.x)) ends.push_back(n); }
    if (ends.size() != 2 || !(nx[ends[0]][tc].hi < nx[ends[1]][tc].lo || nx[ends[1]][tc].hi < nx[ends[0]][tc].lo))
      throw Unsupported("the intersection of two patches: an edge of a patch lies on the other patch along a piece whose ends could not be placed (a pole, or an edge along an edge)");
    if (nx[ends[1]][tc].hi < nx[ends[0]][tc].lo) std::swap(ends[0], ends[1]);
    Z T[4]; tangent(evalF(P, Q_, nx[ends[0]].data(), 1), T); const int sT = sgn(T[tc]);
    if (sT == 2) throw Unsupported("the intersection of two patches: no direction at the end of an edge that lies on the other patch");
    SsiCurve c; c.seam = 2 * r.coord + r.side; c.along = sT > 0; c.nodes = {ends[0], ends[1]};
    std::array<double, 4> s0, s1; for (int a = 0; a < 4; ++a) { s0[a] = mid(nx[ends[0]][a]); s1[a] = mid(nx[ends[1]][a]); }
    c.samples.push_back(s0); for (const auto& sm : r.samples) if (sm[tc] > s0[tc] + 1e-9 && sm[tc] < s1[tc] - 1e-9) c.samples.push_back(sm); c.samples.push_back(s1);
    c.nodeSample = {0, (int)c.samples.size() - 1}; seen[ends[0]] = seen[ends[1]] = 1;
    R.curves.push_back(c);
  }
  for (int n = 0; n < N; ++n) if (R.nodes[n].kind == 0 && R.nodes[n].seamEnd && !seen[n]) throw BoolError("internal", "intersectPatches: the end of a run without its run");
  for (int n = 0; n < N; ++n) if (R.nodes[n].kind == 0 && !seen[n]) walk(n, next[n][1] != -2 ? 1 : 0, false);
  for (int n = 0; n < N; ++n) if (R.nodes[n].kind != 0 && !seen[n]) walk(n, 1, true);
  return R;
}
inline PatchIntersection intersectPatches(const BezierPatch& Pb, const BezierPatch& Qb, const SsiOptions& opt = SsiOptions()) {
  using namespace nssi_detail;
  const PairFrame frame = pairFrame(Pb, Qb);
  if (!frame.on) return intersectPatchesIn(Pb, Qb, opt, frame);
  // (With the frame first; where that refuses, without. What is known of an earlier call for these two patches -
  //  SsiOptions::known - says whether the searches with the frame refused then: they would again, whatever points
  //  are given on the curves, and are not made. And what this call finds with the frame before it refuses - its
  //  searches may have ended, the refusal coming from the curves - is kept for the next one, with what the call
  //  without the frame finds.)
  std::shared_ptr<const SsiFront> known = frontFits(Pb, Qb, opt);
  const bool skip = known && known->part[0].gaveUp && frontPartFor(known->part[0], opt);
  if (!skip) {
    FrontTrace tr;
    try { return intersectPatchesIn(Pb, Qb, opt, frame, &tr); }
    catch (const ncut_detail::Unsupported&) {
      if (!ssiKeepFront()) return intersectPatchesIn(Pb, Qb, opt, PairFrame());
      if (tr.done) known = tr.front;
      else if (!tr.asked || !opt.edgeCrossings) {
        const std::shared_ptr<SsiFront> F = known ? std::make_shared<SsiFront>(*known) : frontNew(Pb, Qb, opt);
        F->part[0] = SsiFront::Part(); F->part[0].gaveUp = true; F->part[0].local = tr.asked; known = F;
      }
    }
  }
  if (known == opt.known) return intersectPatchesIn(Pb, Qb, opt, PairFrame());
  SsiOptions o = opt; o.known = known;
  return intersectPatchesIn(Pb, Qb, o, PairFrame());
}

// The points of the curve of two patches on ONE side of one of them - coordinate k of (u, v, s, t) fixed at e -, for
// whoever asks for nothing else (tb.hpp, lineAcross: where the curves of a patch cross a line u = c). They are the
// nodes of kind 0 that intersectPatches gives for that side, in the same boxes to the last bit: the same search
// (solveAll) of the same system in the same frame - the first of its eight, without the other seven, the turning
// points and the curves. Told only where the side is a plain one: the search ends, and no point of it lies on a
// second side as well (a corner, a crossing of two edges - a point of this side that is on another side too is a
// root here whose box reaches that side). false: not told here - ask intersectPatches. Every point of the curve on
// the side is among those given (the search is complete), each the only one in its box.
// (What intersectPatches would add: it refuses the pair where one of the other sides, the turning points or a curve
//  cannot be proved, and it asks again without the frame where the first try refuses. Neither says anything about
//  the points of this side.)
inline bool sidePoints(const BezierPatch& Pb, const BezierPatch& Qb, int k, int e, const SsiOptions& opt, std::vector<SsiNode>& out) {
  using namespace nssi_detail; out.clear();
  try {
    const PairFrame frame = pairFrame(Pb, Qb);
    const IPatch P = prepare(Pb, &frame), Q_ = prepare(Qb, &frame);
    System S; S.P = &P; S.Q_ = &Q_; S.n = 3; int m = 0; for (int a = 0; a < 4; ++a) if (a != k) S.free[m++] = a;
    const Z unit{0.0, 1.0}; Z X0[4] = {unit, unit, unit, unit}; X0[k] = thin((double)e);
    std::vector<Skip> skip; int boxes = 0;
    for (const Root& r : solveAll(S, X0, opt, boxes, 0, &skip)) {
      bool outside = false; int straddles = 0;
      for (int a = 0; a < 3; ++a) { const Z& x = r.x[S.free[a]]; if (x.hi < 0 || x.lo > 1) outside = true; else if (!(x.lo > 0 && x.hi < 1)) ++straddles; }
      if (outside) continue;
      if (straddles) { out.clear(); return false; }
      SsiNode n; n.kind = 0; n.coord = k; n.side = e; for (int a = 0; a < 4; ++a) { n.x[a] = Iv{r.x[a].lo, r.x[a].hi}; n.unique[a] = Iv{r.unique[a].lo, r.unique[a].hi}; }
      out.push_back(n);
    }
    return true;
  } catch (const Unsupported&) { out.clear(); return false; }
}

// The direction field of the curve of two patches at a point given as a box (a node): four intervals (du, dv, ds, dt),
// the same field that SsiCurve::along refers to.
inline std::array<Iv, 4> curveDirection(const BezierPatch& P, const BezierPatch& Q_, const Iv* x) {
  using namespace nssi_detail;
  const IPatch IP = prepare(P), IQ = prepare(Q_); Z X[4], T[4]; for (int a = 0; a < 4; ++a) X[a] = zOf(x[a]);
  tangent(evalF(IP, IQ, X, 1), T);
  return {Iv{T[0].lo, T[0].hi}, Iv{T[1].lo, T[1].hi}, Iv{T[2].lo, T[2].hi}, Iv{T[3].lo, T[3].hi}};
}

// ---------------------------------------------------------------- a side of a patch that lies in a flat patch of the other surface
//
// Parts made about common axes and base planes: the equator of an ellipsoid - a side of its upper and of its lower
// patches - in the flat bottom of the body it stands in. For the search above this is the worst case (the edge
// against the other patch has a whole curve of roots, the curve of the two patches runs in the boundary of the box);
// it is refused there. Here it is solved without any search, exactly (docs/M5_ENGINE.md):
//
//   P has its side k in the plane of the flat patch F and crosses the plane along it; beside the side it meets the
//   plane nowhere else (sideOnPlane: a strip of width 1, i.e. all of P). Then P and F meet in the side curve C only,
//   and C meets F in the arcs between
//     * the points where C crosses a side of F (two rational curves in the plane: edgeCrossings, exact; that C really
//       crosses there, and which way, by the sign of one determinant with intervals - refused when it is not decided),
//     * the ends of C, where they lie inside F or on a side of F (pointOnPatchExact: exact).
//   The arcs are the curves of this pair. They are sides of P: no chords of P; for F they are chords like any other.
//
// Whether C meets F at all is decided first, with the exact tools only. If it does not, nothing is claimed here and
// the pair goes to the search as before. If a tool cannot decide (edges that overlap, a pole), likewise.
namespace nssi_detail {

const int SEAM_SAMPLES = 512;  // points along one such arc (for display and the volume; the same number for both faces along it)

// a flat patch: its plane n . X = d, and on which side of it the patch's own normal X_s x X_t points (orient = sign of n . (X_s x X_t))
struct FlatPatch { bool flat = false; V3 n; Q d; int orient = 0; };
inline FlatPatch flatPatch(const BezierPatch& B) {
  FlatPatch F; std::vector<V3> X;
  if (B.du < 1 || B.dv < 1) return F;
  for (const H4& h : B.h) { if (h[3].sign() <= 0) return F; X.push_back(fromH(h)); }
  V3 n(Q(0), Q(0), Q(0));
  for (size_t a = 1; a < X.size() && isZero(n); ++a) for (size_t b = a + 1; b < X.size() && isZero(n); ++b) n = cross(X[a] - X[0], X[b] - X[0]);
  if (isZero(n)) return F;
  const Q d = dot(n, X[0]);
  for (const V3& x : X) if (dot(n, x) != d) return F;
  // X_s and X_t at a corner are positive multiples of the legs of the control net there (positive weights)
  auto at = [&](int i, int j) -> const V3& { return X[(size_t)i * (B.dv + 1) + j]; };
  int orient = 0;
  for (int cu = 0; cu < 2; ++cu) for (int cv = 0; cv < 2; ++cv) {
    const int i0 = cu ? B.du - 1 : 0, j0 = cv ? B.dv - 1 : 0, ic = cu ? B.du : 0, jc = cv ? B.dv : 0;
    const int sg = dot(n, cross(at(i0 + 1, jc) - at(i0, jc), at(ic, j0 + 1) - at(ic, j0))).sign();
    if (sg == 0) continue;
    if (orient != 0 && sg != orient) return F;
    orient = sg;
  }
  if (orient == 0) return F;
  F.flat = true; F.n = n; F.d = d; F.orient = orient; return F;
}

// The frame for the equations of two patches (PairFrame, above). Doubles only choose it; the frame itself is exact.
inline PairFrame pairFrame(const BezierPatch& Pb, const BezierPatch& Qb) {
  PairFrame f;
  static const bool off = [] { const char* e = std::getenv("GEONEL_PAIRFRAME"); return e && e[0] == '0'; }();
  if (off) return f;
  // the middle of what the boxes of the two control nets have in common (where they have nothing in common in a
  // coordinate: the middle of the gap), on a grid of a sixteenth of the smaller patch - short numbers
  double lo[2][3], hi[2][3], size[2] = {0, 0};
  for (int x = 0; x < 2; ++x) {
    for (int k = 0; k < 3; ++k) { lo[x][k] = 1e300; hi[x][k] = -1e300; }
    for (const H4& h : (x ? Qb : Pb).h) { const double w = h[3].toDouble(); if (!(w > 0)) return f; for (int k = 0; k < 3; ++k) { const double v = h[k].toDouble() / w; if (!std::isfinite(v)) return f; lo[x][k] = std::min(lo[x][k], v); hi[x][k] = std::max(hi[x][k], v); } }
    for (int k = 0; k < 3; ++k) size[x] = std::max(size[x], hi[x][k] - lo[x][k]);
  }
  const double small = std::min(size[0], size[1]); if (!(small > 0) || !std::isfinite(small)) return f;
  int e; std::frexp(small, &e);
  for (int k = 0; k < 3; ++k) { const double m = 0.5 * (std::max(lo[0][k], lo[1][k]) + std::min(hi[0][k], hi[1][k])); f.c[k] = Q::fromDouble(std::ldexp(std::round(std::ldexp(m, 5 - e)), e - 5)); }
  f.on = true;
  // a flat patch (of two: the one of lower degree, then Q): its plane's normal as the third row, two directions at
  // right angles in the plane as the first two - each scaled to a length near 1, so that M (X - c) are about the
  // coordinates of X in that frame - and c moved into the plane
  const FlatPatch fp = flatPatch(Pb), fq = flatPatch(Qb);
  if (!fp.flat && !fq.flat) return f;
  const bool useQ = fq.flat && (!fp.flat || Qb.du * Qb.dv <= Pb.du * Pb.dv);
  const BezierPatch& F = useQ ? Qb : Pb; const V3& n = useQ ? fq.n : fp.n; const Q& d = useQ ? fq.d : fp.d;
  const V3 x0 = fromH(F.h.front()); V3 a(Q(0), Q(0), Q(0));
  for (size_t i = 1; i < F.h.size() && isZero(a); ++i) a = fromH(F.h[i]) - x0;
  if (isZero(a)) return f;
  const V3 b = cross(n, a); const Q aa = dot(a, a), bb = dot(b, b), nn = dot(n, n);
  if (aa.sign() <= 0 || bb.sign() <= 0 || nn.sign() <= 0) return f;
  // (a, b, n right-handed: a x (n x a) = n (a . a). Divided by the power of two next to the square, not by the square
  // itself: numbers with short binary expansions stay such, and the intervals of control points that are exact in
  // doubles stay points - a proof at a degenerate place, a seam through a pole in the plane, needs exactly that.)
  auto near2 = [](const Q& x) { int e; std::frexp(x.toDouble(), &e); return Q::fromDouble(std::ldexp(1.0, -e)); };
  f.m[0] = a * near2(aa); f.m[1] = b * near2(bb); f.m[2] = n * near2(nn);
  if (dot(cross(f.m[0], f.m[1]), f.m[2]).sign() <= 0) { f.m[0] = V3(Q(1), Q(0), Q(0)); f.m[1] = V3(Q(0), Q(1), Q(0)); f.m[2] = V3(Q(0), Q(0), Q(1)); return f; }
  f.c = f.c - n * ((dot(n, f.c) - d) / nn);
  return f;
}

// a rational Bezier curve at a parameter given as an interval: the homogeneous point and its derivative
inline void curveJet(const std::vector<H4>& c, const Z& t, Z N[4], Z D[4]) {
  const int n = (int)c.size() - 1;
  for (int k = 0; k < 4; ++k) {
    Poly2 f; f.du = n; f.dv = 0; for (int i = 0; i <= n; ++i) f.c.push_back(zOf(c[(size_t)i][k]));
    N[k] = rangeOn(f, t, thin(0.0));
    if (n == 0) { D[k] = thin(0.0); continue; }
    Poly2 g; g.du = n - 1; g.dv = 0; for (int i = 0; i < n; ++i) g.c.push_back(zOf((c[(size_t)i + 1][k] - c[(size_t)i][k]) * Q((long long)n)));
    D[k] = rangeOn(g, t, thin(0.0));
  }
}

// an end of an arc of the side curve C inside the flat patch F
struct SeamEnd {
  int type = 0;      // 0: C crosses side sideQ of F; 1: an end of C, inside F; 2: an end of C, on side sideQ of F; 3: C passes through corner sideQ of F (the start of side sideQ);
                     // 4: an end of C in corner sideQ of F, C running into F from there (a vertex of one solid on a vertex of the other)
  int end = 0;       // type 1, 2: which end of C (0: its first point, 1: its last)
  Z tau{0, 0};       // the parameter on C (C running as nsolid_detail::side lists it)
  int sideQ = -1; Z tauQ{0, 0}; int id = -1;  // type 0, 2: the side of F, the parameter on it, EdgeCross::id
  Z st[2] = {{0, 0}, {0, 0}};                // type 1: the parameters of F
  bool exact = false; V3 X; int onS = -1, onF = -1;  // (two flat patches: the rational point, and where it lies on the edge's patch and on F - as SsiNode::onP)
};
struct SeamArc { SeamEnd a, b; };  // from a to b along C

// 0: C does not meet F (or that could not be decided with the exact tools): nothing is claimed.
// 1: C meets F - in the arcs given, and in single points besides (an end of C on a side of F, C going on outside).
// Throws Unsupported where C meets F in a way that is not solved (the reason says which).
// corners: C may pass through a corner of F (flush faces: there the vertices of one solid lie on edges of the other);
// otherwise that is refused. undecided: set when 0 is returned because a tool could not decide.
inline int sideInFlat(const BezierPatch& Pb, int k, const BezierPatch& Fb, const FlatPatch& fl,
                      const std::function<std::vector<EdgeCross>(int, int)>& crossings, std::vector<SeamArc>& arcs, bool corners = false, bool* undecided = nullptr) {
  using nsolid_detail::side; using nsolid_detail::isPoint;
  arcs.clear(); if (undecided) *undecided = true;
  auto clean0 = [&] { if (undecided) *undecided = false; return 0; };
  const std::vector<H4> c = side(Pb, k);
  if ((int)c.size() - 1 > MAXDEG) return 0;
  for (const H4& h : c) if (h[3].sign() <= 0) return 0;
  // the boxes of the control points apart: no common point (a curve lies in the box of its control points, the weights being positive)
  auto boxOf = [](const H4* h, size_t n, Q lo[3], Q hi[3]) { for (int x = 0; x < 3; ++x) for (size_t i = 0; i < n; ++i) { const Q v = h[i][x] / h[i][3]; if (i == 0 || v < lo[x]) lo[x] = v; if (i == 0 || hi[x] < v) hi[x] = v; } };
  auto apartBoxes = [](const Q alo[3], const Q ahi[3], const Q blo[3], const Q bhi[3]) { for (int x = 0; x < 3; ++x) if (ahi[x] < blo[x] || bhi[x] < alo[x]) return true; return false; };
  Q clo[3], chi[3], flo[3], fhi[3];
  boxOf(c.data(), c.size(), clo, chi); boxOf(Fb.h.data(), Fb.h.size(), flo, fhi); if (apartBoxes(clo, chi, flo, fhi)) return clean0();
  const char* const pre = "the intersection of two patches: an edge of a patch lies in the plane of a flat patch of the other surface and meets that patch; ";
  // (corners) C along a side of F - the same line, or the very same curve: edges of the two solids that overlap. C then
  // lies in the border of F there and cuts nothing off it. It is shown exactly that C enters F nowhere else: it meets
  // the other sides of F only in the two ends of that side. (Anything else: not decided here.)
  // (Without `corners` - an edge where the surface crosses the plane - only when the two edges really share a piece:
  // edges on one line that are apart go on as before.)
  {
    auto straight = [](const std::vector<H4>& x) { return x.size() == 2; };
    auto onLine = [](const std::vector<H4>& x, const std::vector<H4>& y) { const V3 a = fromH(x[0]), d = fromH(x[1]) - a; return isZero(cross(d, fromH(y[0]) - a)) && isZero(cross(d, fromH(y[1]) - a)); };
    int kc = -1;
    for (int kq = 0; kq < 4; ++kq) { const std::vector<H4> sq = side(Fb, kq); if (isPoint(sq)) continue;
      if (nsolid_detail::sameCurve(c, sq) || nsolid_detail::sameCurve(c, nsolid_detail::reversed(sq)) || (straight(c) && straight(sq) && onLine(c, sq))) { if (kc >= 0) return 0; kc = kq; } }
    bool shared = corners;
    if (kc >= 0 && !shared) {
      const std::vector<H4> sq = side(Fb, kc);
      if (!straight(c) || !straight(sq)) shared = true;  // (the very same curve)
      else { const V3 a0 = fromH(c[0]), d = fromH(c[1]) - a0; const Q dd = dot(d, d), t0 = dot(fromH(sq[0]) - a0, d) / dd, t1 = dot(fromH(sq[1]) - a0, d) / dd;
        const Q bl = t0 < t1 ? t0 : t1, bh = t0 < t1 ? t1 : t0, lo = Q(0) < bl ? bl : Q(0), hi = bh < Q(1) ? bh : Q(1); shared = lo < hi; }
    }
    if (kc >= 0 && shared) {
      for (int kq = 0; kq < 4; ++kq) {
        if (kq == kc) continue;
        const std::vector<H4> sq = side(Fb, kq); if (isPoint(sq)) continue;
        if ((int)sq.size() - 1 > MAXDEG) return 0;
        { Q slo[3], shi[3]; boxOf(sq.data(), sq.size(), slo, shi); if (apartBoxes(clo, chi, slo, shi)) continue; }
        std::vector<EdgeCross> xs; try { xs = crossings(k, kq); } catch (const Unsupported&) { return 0; }
        for (const EdgeCross& x : xs) { const int cn = x.endQ < 0 ? kq : x.endQ > 0 ? (kq + 1) % 4 : -1; if (cn != kc && cn != (kc + 1) % 4) return 0; }
      }
      if (undecided) *undecided = false;
      return 1;  // (they meet, along the border of F: no arc)
    }
  }
  // the ends of C against F
  struct EndState { int where = 0; /* 0: off F, 1: inside, 2: on a side, 3: in a corner (corners) */ int sideQ = -1; Z tauQ{0, 0}; Z st[2] = {{0, 0}, {0, 0}}; int id = -1; int enter = 0; bool matched = false; int corner = -1; };
  EndState es[2];
  for (int e = 0; e < 2; ++e) {
    { const H4& E = e ? c.back() : c.front(); Q elo[3], ehi[3]; boxOf(&E, 1, elo, ehi); if (apartBoxes(elo, ehi, flo, fhi)) continue; }  // (off the flat patch: outside its box)
    std::vector<Pt2> pts; try { pts = pointOnPatchExact(Fb, e ? c.back() : c.front()); } catch (const Unsupported&) { return 0; }
    if (pts.empty()) continue;
    if (pts.size() > 1) return 0;
    const Pt2& p = pts[0];
    const int x0 = p.x.cmp(Q(0)) == 0, x1 = p.x.cmp(Q(1)) == 0, y0 = p.y.cmp(Q(0)) == 0, y1 = p.y.cmp(Q(1)) == 0;
    const Iv ix = p.x.approx(), iy = p.y.approx(); const Z zx{ix.lo, ix.hi}, zy{iy.lo, iy.hi};
    if (x0 + x1 + y0 + y1 == 0) {
      if (!(zx.lo > 0 && zx.hi < 1 && zy.lo > 0 && zy.hi < 1)) throw Unsupported(std::string(pre) + "an end of the edge is closer to a side of the flat patch than can be told apart");
      es[e].where = 1; es[e].st[0] = zx; es[e].st[1] = zy; continue;
    }
    if (x0 + x1 + y0 + y1 > 1) {
      if (!corners || x0 + x1 + y0 + y1 != 2) throw Unsupported(std::string(pre) + "an end of the edge is a corner of the flat patch");
      es[e].corner = y0 ? (x0 ? 0 : 1) : (x1 ? 2 : 3);  // (decided below, with the corner's wedge: C runs into F from there, or only touches it)
      continue;
    }
    const int kq = y0 ? 0 : x1 ? 1 : y1 ? 2 : 3;
    if (isPoint(side(Fb, kq))) throw Unsupported(std::string(pre) + "an end of the edge is a pole of the flat patch");
    const Z tq = kq == 0 ? zx : kq == 1 ? zy : kq == 2 ? Z{lower(1.0 - zx.hi), upper(1.0 - zx.lo)} : Z{lower(1.0 - zy.hi), upper(1.0 - zy.lo)};
    if (!(tq.lo > 0 && tq.hi < 1)) throw Unsupported(std::string(pre) + "an end of the edge is closer to a corner of the flat patch than can be told apart");
    es[e].where = 2; es[e].sideQ = kq; es[e].tauQ = tq;
  }
  // going along C (its parameter growing) at the point tau of C = the point tq of side kq of F: +1 into F, -1 out of it,
  // 0 not decided. The sides of F run counter-clockwise around its own normal m = X_s x X_t, so m x (the side's
  // direction) points into F, and m is orient * n up to a positive factor.
  auto enterSign = [&](const Z& tau, int kq, const Z& tq) {
    Z N[4], D[4], M[4], E[4]; curveJet(c, tau, N, D); curveJet(side(Fb, kq), tq, M, E);
    Z tc[3], ts[3], nn[3];
    for (int x = 0; x < 3; ++x) { tc[x] = D[x] * N[3] - N[x] * D[3]; ts[x] = E[x] * M[3] - M[x] * E[3]; nn[x] = zOf(fl.n[x]); }
    const int sg = sgn(det3(nn, ts, tc));  // n . (ts x tc) = (n x ts) . tc
    return sg == 2 ? 0 : sg * fl.orient;
  };
  struct Ev { Z tau; int kq; Z tq; int id; int enter; int corner; };
  std::vector<Ev> evs;
  // C through corner cn of F (where side cn - 1 ends and side cn starts), at its parameter tau: F is the wedge to the
  // left of both sides there (a patch's corner is less than a straight angle). +1: C enters F there, -1: it leaves F,
  // 0: it only touches the corner from outside; 2: not decided (C runs along a side there, or no proof).
  auto cornerSign = [&](const Z& tau, int cn) {
    const std::vector<H4> s1 = side(Fb, (cn + 3) % 4), s2 = side(Fb, cn); if (isPoint(s1) || isPoint(s2)) return 2;
    Z N[4], D[4], M1[4], E1[4], M2[4], E2[4]; curveJet(c, tau, N, D); curveJet(s1, thin(1.0), M1, E1); curveJet(s2, thin(0.0), M2, E2);
    Z tc[3], t1[3], t2[3], nn[3], mc[3];
    for (int x = 0; x < 3; ++x) { tc[x] = D[x] * N[3] - N[x] * D[3]; t1[x] = E1[x] * M1[3] - M1[x] * E1[3]; t2[x] = E2[x] * M2[3] - M2[x] * E2[3]; nn[x] = zOf(fl.n[x]); mc[x] = thin(0.0) - tc[x]; }
    auto left = [&](const Z* a, const Z* b) { const int sg = sgn(det3(nn, a, b)); return sg == 2 ? 2 : sg * fl.orient; };  // b to the left of a
    if (left(t1, t2) != 1) return 2;
    const int a1 = left(t1, tc), a2 = left(t2, tc), b1 = left(t1, mc), b2 = left(t2, mc);
    if (a1 == 2 || a2 == 2 || b1 == 2 || b2 == 2) return 2;
    const bool fwd = a1 > 0 && a2 > 0, back = b1 > 0 && b2 > 0;
    if (fwd && back) return 2;
    return fwd ? 1 : back ? -1 : 0;
  };
  bool cornerSeen[4] = {false, false, false, false};
  for (int kq = 0; kq < 4; ++kq) {
    const std::vector<H4> sq = side(Fb, kq);
    if (isPoint(sq) || (int)sq.size() - 1 > MAXDEG) { if (!isPoint(sq)) return 0; continue; }
    { Q slo[3], shi[3]; boxOf(sq.data(), sq.size(), slo, shi); if (apartBoxes(clo, chi, slo, shi)) continue; }  // (no crossing: the exact computation is not needed)
    std::vector<EdgeCross> xs; try { xs = crossings(k, kq); } catch (const Unsupported&) { return 0; }
    for (const EdgeCross& x : xs) {
      if (x.endQ != 0) {
        if (corners && x.endP != 0 && es[x.endP > 0 ? 1 : 0].corner == (x.endQ < 0 ? kq : (kq + 1) % 4)) continue;  // (an end of C in a corner of F: see below)
        if (!corners || x.endP != 0) throw Unsupported(std::string(pre) + (x.endP != 0 ? "an end of the edge is a corner of the flat patch" : "the edge passes through a corner of the flat patch"));
        const int cn = x.endQ < 0 ? kq : (kq + 1) % 4; if (cornerSeen[cn]) continue;
        cornerSeen[cn] = true;
        const Z tp = zOf(x.tauP);
        if (!(tp.lo > 0 && tp.hi < 1)) throw Unsupported(std::string(pre) + "the edge passes through a corner of the flat patch closer to its own end than can be told apart");
        const int en = cornerSign(tp, cn);
        if (en == 2) throw Unsupported(std::string(pre) + "the edge passes through a corner of the flat patch along one of its sides (or its direction there could not be proved)");
        if (en != 0) evs.push_back(Ev{tp, cn, thin(0.0), -1, en, cn});
        else evs.push_back(Ev{tp, cn, thin(0.0), -1, 0, cn});  // (a touch from outside: no arc, but it counts as a meeting)
        continue;
      }
      if (x.endP != 0) {
        EndState& s = es[x.endP > 0 ? 1 : 0];
        if (s.where != 2 || s.sideQ != kq || s.matched) throw Unsupported(std::string(pre) + "an end of the edge on a side of the flat patch could not be placed");
        s.matched = true; s.id = x.id; continue;
      }
      const Z tp = zOf(x.tauP), tq = zOf(x.tauQ);
      if (!(tp.lo > 0 && tp.hi < 1 && tq.lo > 0 && tq.hi < 1)) throw Unsupported(std::string(pre) + "the edge crosses a side of the flat patch closer to an end than can be told apart");
      const int en = enterSign(tp, kq, tq);
      if (en == 0) throw Unsupported(std::string(pre) + "the edge touches a side of the flat patch (or its crossing could not be proved)");
      evs.push_back(Ev{tp, kq, tq, x.id, en, -1});
    }
  }
  for (int e = 0; e < 2; ++e) if (es[e].where == 2) {
    if (!es[e].matched) throw Unsupported(std::string(pre) + "an end of the edge on a side of the flat patch could not be placed");
    es[e].enter = enterSign(thin((double)e), es[e].sideQ, es[e].tauQ);
    if (es[e].enter == 0) throw Unsupported(std::string(pre) + "the edge leaves its end along a side of the flat patch (or its direction there could not be proved)");
  }
  // an end of C in a corner of F: C runs into F from there (its direction away from the end lies in the corner's wedge), or it does not
  for (int e = 0; e < 2; ++e) if (es[e].corner >= 0) {
    const int sg = cornerSign(thin((double)e), es[e].corner);
    if (sg == 2) throw Unsupported(std::string(pre) + "an end of the edge is a corner of the flat patch, and the edge leaves it along a side (or its direction there could not be proved)");
    if (sg == (e == 0 ? 1 : -1)) { es[e].where = 3; es[e].enter = sg; }
  }
  if (evs.empty() && es[0].where == 0 && es[1].where == 0 && es[0].corner < 0 && es[1].corner < 0) return clean0();
  if (undecided) *undecided = false;
  std::sort(evs.begin(), evs.end(), [](const Ev& a, const Ev& b) { return a.tau.lo < b.tau.lo; });
  for (size_t i = 0; i + 1 < evs.size(); ++i) if (!(evs[i].tau.hi < evs[i + 1].tau.lo)) throw Unsupported(std::string(pre) + "two crossings of the edge with sides of the flat patch cannot be told apart");
  // along C: inside F or not. Every crossing must change that the way its sign says, and the last state must be what
  // the last point of C says: all of this is known twice, and a disagreement (C through a pole of F) is refused.
  const char* const bad = "the crossings of the edge with the sides of the flat patch do not fit together (the edge passes a pole of the flat patch?)";
  auto endOf = [&](int e) { SeamEnd s; s.end = e; s.tau = thin((double)e); if (es[e].where == 3) { s.type = 4; s.sideQ = es[e].corner; } else if (es[e].where == 1) { s.type = 1; s.st[0] = es[e].st[0]; s.st[1] = es[e].st[1]; } else { s.type = 2; s.sideQ = es[e].sideQ; s.tauQ = es[e].tauQ; s.id = es[e].id; } return s; };
  bool in = false; SeamEnd open;
  if (es[0].where == 1 || (es[0].where >= 2 && es[0].enter > 0)) { in = true; open = endOf(0); }
  for (const Ev& ev : evs) {
    if (ev.enter == 0) continue;  // (a corner of F touched from outside)
    SeamEnd s; s.type = ev.corner >= 0 ? 3 : 0; s.tau = ev.tau; s.sideQ = ev.kq; s.tauQ = ev.tq; s.id = ev.id;
    if (in) { if (ev.enter > 0) throw Unsupported(std::string(pre) + bad); arcs.push_back(SeamArc{open, s}); in = false; }
    else { if (ev.enter < 0) throw Unsupported(std::string(pre) + bad); open = s; in = true; }
  }
  const bool lastIn = es[1].where == 1 || (es[1].where >= 2 && es[1].enter < 0);
  if (in != lastIn) throw Unsupported(std::string(pre) + bad);
  if (in) arcs.push_back(SeamArc{open, endOf(1)});
  return 1;
}

struct FlatQuad; inline void flatParamsD(const FlatQuad& q, const double X[3], double out[2]);
// the curves of the pair (P, F) from the arcs: P's side k, F flat; crossing: SideOnPlane::crossing of that side
// (FQ: F as a flat quadrilateral or triangle, where it is one - the samples' parameters in F then come from its closed form)
inline void seamCurves(const BezierPatch& Pb, int k, const BezierPatch& Fb, const FlatPatch& fl, int crossing, const std::vector<SeamArc>& arcs, PatchIntersection& R, const FlatQuad* FQ = nullptr) {
  R = PatchIntersection(); if (arcs.empty()) return;
  const IPatch IP = prepare(Pb), IF = prepare(Fb);
  const int aP = k % 2 == 0 ? 0 : 1, fP = 1 - aP, eP = (k == 1 || k == 2) ? 1 : 0;
  auto alongOf = [](const Z& tau, int sd) { return sd < 2 ? tau : Z{lower(1.0 - tau.hi), upper(1.0 - tau.lo)}; };
  auto exact = [](int v) { return Iv{(double)v, (double)v}; };
  auto iv = [](const Z& z) { return Iv{z.lo, z.hi}; };
  auto nodeOf = [&](const SeamEnd& s) {
    SsiNode n; n.kind = 0; n.seam = 1; n.coord = fP; n.side = eP; n.x[fP] = exact(eP);
    if (s.type == 0) n.x[aP] = iv(alongOf(s.tau, k)); else n.x[aP] = exact(k < 2 ? s.end : 1 - s.end);
    if (s.type == 3) n.x[aP] = iv(alongOf(s.tau, k));
    if (s.type == 1) { n.coord2 = aP; n.side2 = k < 2 ? s.end : 1 - s.end; n.cross = -2; n.x[2] = iv(s.st[0]); n.x[3] = iv(s.st[1]); }
    else if (s.type == 3 || s.type == 4) {  // (two flat patches) in a corner of the flat patch
      const int cn = s.sideQ, cs = (cn == 1 || cn == 2) ? 1 : 0, ct = cn >= 2 ? 1 : 0;
      n.coord2 = 2; n.side2 = cs; n.cross = s.type == 3 ? -10 : -11; n.x[2] = exact(cs); n.x[3] = exact(ct);
    }
    else {
      const int kq = s.sideQ, aQ = 2 + (kq % 2 == 0 ? 0 : 1), fQ = 2 + (kq % 2 == 0 ? 1 : 0), eQ = (kq == 1 || kq == 2) ? 1 : 0;
      n.coord2 = fQ; n.side2 = eQ; n.cross = s.type == 0 ? s.id : -3; n.x[fQ] = exact(eQ); n.x[aQ] = iv(alongOf(s.tauQ, kq));
    }
    for (int a = 0; a < 4; ++a) n.unique[a] = n.x[a];
    if (s.type == 1) n.unique[2] = n.unique[3] = Iv{0.0, 1.0};  // (the flat patch passes through that rational point once: pointOnPatchExact)
    if (s.exact) { n.exact = true; n.X = s.X; n.onP = s.onS; n.onQ = s.onF; }
    return n;
  };
  // doubles, for the samples: a point of F by its parameters, and the parameters of F at a point near one that is known
  auto pointF = [&](double s, double t, double X[3], double Xs[3], double Xt[3]) {
    const Jet j = jet(IF, thin(s), thin(t), 1); const double w = mid(j.f[3]);
    for (int c = 0; c < 3; ++c) { X[c] = mid(j.f[c]) / w; Xs[c] = (mid(j.u[c]) - X[c] * mid(j.u[3])) / w; Xt[c] = (mid(j.v[c]) - X[c] * mid(j.v[3])) / w; }
  };
  for (const SeamArc& arc : arcs) {
    SsiCurve cv; cv.closed = false; cv.seamOf = 0; cv.seamSide = k; cv.seamSign = crossing * fl.orient;
    const SsiNode na = nodeOf(arc.a), nb = nodeOf(arc.b);
    cv.nodes = {(int)R.nodes.size(), (int)R.nodes.size() + 1}; R.nodes.push_back(na); R.nodes.push_back(nb);
    const double ua = 0.5 * (na.x[aP].lo + na.x[aP].hi), ub = 0.5 * (nb.x[aP].lo + nb.x[aP].hi);
    double st[2] = {0.5 * (na.x[2].lo + na.x[2].hi), 0.5 * (na.x[3].lo + na.x[3].hi)};
    for (int j = 0; j <= SEAM_SAMPLES; ++j) {
      std::array<double, 4> x; x[fP] = eP; x[aP] = ua + (ub - ua) * j / SEAM_SAMPLES;
      if (j == SEAM_SAMPLES) { x[2] = 0.5 * (nb.x[2].lo + nb.x[2].hi); x[3] = 0.5 * (nb.x[3].lo + nb.x[3].hi); }
      else if (j > 0) {
        const Jet jp = jet(IP, thin(x[0]), thin(x[1]), 0); double C[3]; for (int c = 0; c < 3; ++c) C[c] = mid(jp.f[c]) / mid(jp.f[3]);
        double res = 1e300, size = 1;
        if (FQ) { flatParamsD(*FQ, C, st); res = 0; }
        else for (int it = 0; it < 12; ++it) {
          double X[3], Xs[3], Xt[3]; pointF(st[0], st[1], X, Xs, Xt);
          double r[3], a11 = 0, a12 = 0, a22 = 0, b1 = 0, b2 = 0; res = 0; size = 1;
          for (int c = 0; c < 3; ++c) { r[c] = C[c] - X[c]; res = std::max(res, std::fabs(r[c])); size = std::max(size, std::fabs(C[c])); a11 += Xs[c] * Xs[c]; a12 += Xs[c] * Xt[c]; a22 += Xt[c] * Xt[c]; b1 += Xs[c] * r[c]; b2 += Xt[c] * r[c]; }
          if (res <= 1e-12 * size) break;
          const double det = a11 * a22 - a12 * a12; if (!(std::fabs(det) > 0) || !std::isfinite(det)) break;
          st[0] += (a22 * b1 - a12 * b2) / det; st[1] += (a11 * b2 - a12 * b1) / det;
          if (!(st[0] > -0.5 && st[0] < 1.5 && st[1] > -0.5 && st[1] < 1.5)) break;
        }
        // (doubles decide nothing but whether these points are given at all)
        if (!(res <= 1e-9 * size) || !(st[0] > -1e-6 && st[0] < 1 + 1e-6 && st[1] > -1e-6 && st[1] < 1 + 1e-6))
          throw Unsupported("the intersection of two patches: an edge of a patch lies in a flat patch of the other surface; its points could not be placed in the flat patch's parameters");
        x[2] = std::min(1.0, std::max(0.0, st[0])); x[3] = std::min(1.0, std::max(0.0, st[1]));
      } else { x[2] = st[0]; x[3] = st[1]; }
      cv.samples.push_back(x);
    }
    cv.nodeSample = {0, SEAM_SAMPLES};
    R.curves.push_back(cv);
  }
}

// The pair (P, Q) when a side of one lies in the other, flat one, and meets it. True: R is the whole answer for the
// pair. False: nothing of the kind (the pair goes to the search). fp, fq: flatPatch of the two.
// which side of which of the two it is (role 0: side k of P in the flat Q; 1: side k of Q in the flat P), and the arcs
struct SeamCand { int role = 0, k = 0; SideOnPlane info; std::vector<SeamArc> arcs; };
// False: no side of one lies in the other, flat one, and meets it. Throws where one does in a way that is not solved.
// pairCrossings(sideP, sideQ): the crossings of two sides (empty function: computed here).
inline bool seamFind(const BezierPatch& Pb, const BezierPatch& Qb, const FlatPatch& fp, const FlatPatch& fq, const std::function<std::vector<EdgeCross>(int, int)>& pairCrossings, SeamCand& out) {
  using nsolid_detail::side; using nsolid_detail::isPoint;
  typedef SeamCand Cand;
  std::vector<Cand> touching;
  for (int role = 0; role < 2; ++role) {
    const BezierPatch& strip = role ? Qb : Pb; const BezierPatch& flat = role ? Pb : Qb; const FlatPatch& fl = role ? fp : fq;
    if (!fl.flat) continue;
    for (int k = 0; k < 4; ++k) {
      const std::vector<H4> c = side(strip, k); if (isPoint(c)) continue;
      // (first with intervals: a control point of the side that is proved off the plane settles it)
      bool off = false;
      for (const H4& h : c) { const Z g = zOf(fl.n[0]) * zOf(h[0]) + zOf(fl.n[1]) * zOf(h[1]) + zOf(fl.n[2]) * zOf(h[2]) - zOf(fl.d) * zOf(h[3]); if (!hasZero(g)) { off = true; break; } }
      if (off) continue;
      const SideOnPlane info = sideOnPlane(strip, k, fl.n, fl.d); if (!info.on) continue;
      std::function<std::vector<EdgeCross>(int, int)> crossings;
      if (role == 0) crossings = [&](int sS, int sF) { return pairCrossings ? pairCrossings(sS, sF) : edgeCrossings(side(Pb, sS), side(Qb, sF)); };
      else crossings = [&](int sS, int sF) {
        std::vector<EdgeCross> xs = pairCrossings ? pairCrossings(sF, sS) : edgeCrossings(side(Pb, sF), side(Qb, sS));
        for (EdgeCross& x : xs) { std::swap(x.tauP, x.tauQ); std::swap(x.endP, x.endQ); }
        return xs;
      };
      Cand cd; cd.role = role; cd.k = k; cd.info = info;
      if (sideInFlat(strip, k, flat, fl, crossings, cd.arcs) == 0) continue;
      touching.push_back(std::move(cd));
    }
  }
  if (touching.empty()) return false;
  const char* const pre = "the intersection of two patches: an edge of a patch lies in the plane of a flat patch of the other surface and meets that patch; ";
  // (An edge that only runs along the border of the flat patch - edges of the two solids that overlap - has no arc.
  // If none of the edges has one, and one of them is an edge where its patch crosses the plane and meets it nowhere
  // else, the two patches have no curve at all: that one stands for the pair.)
  { std::vector<Cand> with; for (const Cand& t : touching) if (!t.arcs.empty()) with.push_back(t);
    if (with.empty()) { for (const Cand& t : touching) if (t.info.crossing != 0 && t.info.strip == Q(1)) { out = t; return true; } }
    else touching = with; }
  if (touching.size() > 1) throw Unsupported(std::string(pre) + "so does a second edge of the two patches");
  const Cand& cd = touching[0];
  if (cd.info.crossing == 0) throw Unsupported(std::string(pre) + "the patch does not cross that plane all along the edge (it touches it there, or ends in a pole on it)");
  if (!(cd.info.strip == Q(1))) throw Unsupported(std::string(pre) + "the patch meets the plane again beside the edge (it must be cut first)");
  out = cd; return true;
}
// the curves of the pair from what seamFind (or flatAlongPair) found
inline bool seamFinish(const BezierPatch& Pb, const BezierPatch& Qb, const FlatPatch& fp, const FlatPatch& fq, const SsiOptions& opt, const SeamCand& cd, PatchIntersection& R, const FlatQuad* FQ = nullptr) {
  const char* const pre = "the intersection of two patches: an edge of a patch lies in the plane of a flat patch of the other surface and meets that patch; ";
  seamCurves(cd.role ? Qb : Pb, cd.k, cd.role ? Pb : Qb, cd.role ? fp : fq, cd.info.crossing, cd.arcs, R, FQ);
  if (cd.role == 1) {  // into the order (P, Q): the edge is a side of Q
    for (SsiNode& n : R.nodes) { for (int a = 0; a < 2; ++a) { std::swap(n.x[a], n.x[a + 2]); std::swap(n.unique[a], n.unique[a + 2]); } n.coord = (n.coord + 2) % 4; if (n.coord2 >= 0) n.coord2 = (n.coord2 + 2) % 4; std::swap(n.onP, n.onQ); }
    for (SsiCurve& c : R.curves) { c.seamOf = 1; for (auto& x : c.samples) { std::swap(x[0], x[2]); std::swap(x[1], x[3]); } }
  }
  const IPatch IP = prepare(Pb), IQ = prepare(Qb);
  const int aS = (cd.role ? 2 : 0) + (cd.k % 2 == 0 ? 0 : 1);  // the coordinate that runs along the edge
  // Points given by the caller (SsiOptions::extraNodes: where a third surface crosses the edge inside the flat patch,
  // seamTriples below): each becomes a node of the arc it lies on, in its place along the edge.
  if (!opt.extraNodes.empty()) {
    std::vector<std::vector<SsiNode>> on(R.curves.size());
    for (SsiNode e : opt.extraNodes) {
      e.kind = 2; e.seam = 1; int hit = -1;
      for (size_t c = 0; c < R.curves.size(); ++c) {
        const Iv &u0 = R.nodes[(size_t)R.curves[c].nodes.front()].x[aS], &u1 = R.nodes[(size_t)R.curves[c].nodes.back()].x[aS]; const Iv& lo = u0.lo < u1.lo ? u0 : u1; const Iv& hi = u0.lo < u1.lo ? u1 : u0;
        if (lo.hi < e.x[aS].lo && e.x[aS].hi < hi.lo) { if (hit >= 0) throw BoolError("internal", "intersectPatches: a point of an edge in a flat patch on two of its arcs"); hit = (int)c; }
      }
      if (hit < 0) throw BoolError("internal", "intersectPatches: a point given on an edge in a flat patch lies on none of its arcs");
      on[(size_t)hit].push_back(e);
    }
    for (size_t c = 0; c < R.curves.size(); ++c) {
      if (on[c].empty()) continue;
      SsiCurve& cv = R.curves[c]; const int first = cv.nodes.front(), last = cv.nodes.back();
      const double ua = 0.5 * (R.nodes[(size_t)first].x[aS].lo + R.nodes[(size_t)first].x[aS].hi), ub = 0.5 * (R.nodes[(size_t)last].x[aS].lo + R.nodes[(size_t)last].x[aS].hi);
      const bool up = ua < ub;
      std::sort(on[c].begin(), on[c].end(), [&](const SsiNode& a, const SsiNode& b) { return up ? a.x[aS].lo < b.x[aS].lo : a.x[aS].lo > b.x[aS].lo; });
      for (size_t i = 0; i + 1 < on[c].size(); ++i) if (!(up ? on[c][i].x[aS].hi < on[c][i + 1].x[aS].lo : on[c][i].x[aS].lo > on[c][i + 1].x[aS].hi)) throw Unsupported(std::string(pre) + "two other surfaces cross the edge in points that cannot be told apart");
      cv.nodes = {first}; cv.nodeSample = {0};
      for (const SsiNode& e : on[c]) {
        const double um = 0.5 * (e.x[aS].lo + e.x[aS].hi); const int at = (int)std::lround((um - ua) / (ub - ua) * SEAM_SAMPLES);
        // (the samples are for display and the volume: the point takes the place of the sample nearest to it)
        if (!(at > cv.nodeSample.back() && at < SEAM_SAMPLES)) throw Unsupported(std::string(pre) + "another surface crosses the edge too close to an end of the part in the flat patch, or to another such point");
        for (int a = 0; a < 4; ++a) cv.samples[(size_t)at][(size_t)a] = 0.5 * (e.x[a].lo + e.x[a].hi);
        cv.nodes.push_back((int)R.nodes.size()); cv.nodeSample.push_back(at); R.nodes.push_back(e);
      }
      cv.nodes.push_back(last); cv.nodeSample.push_back(SEAM_SAMPLES);
    }
  }
  // the order of the nodes against the direction field of the curve (curveDirection), at both ends
  for (SsiCurve& c : R.curves) {
    int sg[2];
    for (int e = 0; e < 2; ++e) { Z X[4], T[4]; for (int a = 0; a < 4; ++a) X[a] = zOf(R.nodes[(size_t)(e ? c.nodes.back() : c.nodes.front())].x[a]); tangent(evalF(IP, IQ, X, 1), T); sg[e] = sgn(T[aS]); }
    if (sg[0] == 2 || sg[1] == 2 || sg[0] != sg[1]) throw Unsupported(std::string(pre) + "the direction of the curve along the edge could not be proved");
    c.along = (sg[0] > 0) == (cd.k < 2);  // (the nodes are in the order of the edge's own parameter; the coordinate grows with it on sides 0 and 1)
  }
  return true;
}
inline bool seamPair(const BezierPatch& Pb, const BezierPatch& Qb, const FlatPatch& fp, const FlatPatch& fq, const SsiOptions& opt, PatchIntersection& R) {
  SeamCand cd; if (!seamFind(Pb, Qb, fp, fq, opt.edgeCrossings, cd)) return false;
  return seamFinish(Pb, Qb, fp, fq, opt, cd, R);
}

// Two flat patches with straight sides, in two planes: they can meet only on the line of the two planes, each in one
// piece of it (a patch with straight sides is a convex polygon). True: the two pieces have at most a point in common -
// the patches do not meet, or only touch in a point (a corner of one on the other): no curve. All exact, rational.
// False: something else (curved sides, a piece of positive length in common: the search decides, or the edge's own ways).
inline bool flatTouch(const BezierPatch& Pb, const BezierPatch& Qb, const FlatPatch& fp, const FlatPatch& fq) {
  if (!fp.flat || !fq.flat) return false;
  const V3 u = cross(fp.n, fq.n); if (isZero(u)) return false;
  auto piece = [&](const BezierPatch& B, const FlatPatch& other, Q& lo, Q& hi) -> int {  // 0: none, 1: [lo, hi] along u; -1: not a polygon
    std::vector<V3> c;
    for (int k = 0; k < 4; ++k) { const std::vector<H4> sd = nsolid_detail::side(B, k); if (nsolid_detail::isPoint(sd)) continue; if (sd.size() != 2) return -1; c.push_back(fromH(sd[0])); }
    if (c.size() < 3) return -1;
    bool any = false; const size_t n = c.size();
    auto take = [&](const V3& x) { const Q t = dot(x, u); if (!any || t < lo) lo = t; if (!any || hi < t) hi = t; any = true; };
    for (size_t i = 0; i < n; ++i) {
      const V3& a = c[i]; const V3& b = c[(i + 1) % n]; const Q ga = dot(other.n, a) - other.d, gb = dot(other.n, b) - other.d;
      if (ga.sign() == 0) take(a);
      if (ga.sign() * gb.sign() < 0) take(a + (b - a) * (ga / (ga - gb)));
    }
    return any ? 1 : 0;
  };
  Q lp, hp, lq, hq; const int a = piece(Pb, fq, lp, hp), b = piece(Qb, fp, lq, hq);
  if (a < 0 || b < 0) return false;
  if (a == 0 || b == 0) return true;
  const Q lo = lp < lq ? lq : lp, hi = hp < hq ? hp : hq;
  return !(lo < hi);
}

// ---------------------------------------------------------------- two flat patches, exactly
//
// Two flat patches that are strictly convex quadrilaterals with a bilinear chart (degree 1 x 1, equal weights), in two
// planes. They meet in a piece of the line of the two planes, each occupying one segment of it: the common part is a
// segment with rational ends (or nothing, or one point). At each end it is known exactly where the point lies on
// each patch: inside it, inside a side (at a rational fraction of it), or in a corner. No search, no interval decides
// anything; intervals appear only as enclosures of the parameters of a point inside a patch (the root of a quadratic
// with rational coefficients, bracketed by exact signs).
// (Or a triangle: one side of the patch a point - a pole, as in the fans that stand for flat caps. pole: that side;
// its two corners, pole and pole + 1, are one point.)
struct FlatQuad {
  bool ok = false; V3 c[4]; V3 n; Q d; int pole = -1;  // corners in the order of the sides: side k runs from c[k] to c[k + 1]
  bool sameCorner(int a, int b) const { return a == b || (pole >= 0 && ((a == pole && b == (pole + 1) % 4) || (b == pole && a == (pole + 1) % 4))); }
  bool isPole(int corner) const { return pole >= 0 && (corner == pole || corner == (pole + 1) % 4); }
};
inline FlatQuad flatQuad(const BezierPatch& B, const FlatPatch& fl) {
  FlatQuad q; if (!fl.flat || B.du != 1 || B.dv != 1 || B.h.size() != 4) return q;
  for (const H4& h : B.h) if (h[3] != B.h[0][3]) return q;
  q.c[0] = fromH(B.at(0, 0)); q.c[1] = fromH(B.at(1, 0)); q.c[2] = fromH(B.at(1, 1)); q.c[3] = fromH(B.at(0, 1));
  for (int k = 0; k < 4; ++k) if (isZero(q.c[(k + 1) % 4] - q.c[k])) { if (q.pole >= 0) return q; q.pole = k; }
  if (q.pole >= 0) {  // a triangle: its three corners counter-clockwise around the patch's normal
    const V3& v0 = q.c[(q.pole + 1) % 4]; const V3& v1 = q.c[(q.pole + 2) % 4]; const V3& v2 = q.c[(q.pole + 3) % 4];
    if (dot(fl.n, cross(v1 - v0, v2 - v0)).sign() != fl.orient) return q;
  } else for (int k = 0; k < 4; ++k) if (dot(fl.n, cross(q.c[(k + 1) % 4] - q.c[k], q.c[(k + 2) % 4] - q.c[(k + 1) % 4])).sign() != fl.orient) return q;  // strictly convex
  q.n = fl.n; q.d = fl.d; q.ok = true; return q;
}
struct FlatEnd { int on = 8; Q tau; };  // on: 0..3 inside that side, at the fraction tau of it; 4..7: corner 0..3; 8: inside the patch
// the part of the quadrilateral in the plane m . X = e (another plane than its own): count 0: none, 1: one point (a
// corner), 2: the segment from pt[0] to pt[1], in the order of u . X; along >= 0: that segment is the whole side `along`
struct FlatCut { int count = 0; V3 pt[2]; FlatEnd tag[2]; Q t[2]; int along = -1; };
inline FlatCut flatCut(const FlatQuad& q, const V3& m, const Q& e, const V3& u) {
  FlatCut r; Q gv[4]; int g[4]; for (int k = 0; k < 4; ++k) { gv[k] = dot(m, q.c[k]) - e; g[k] = gv[k].sign(); }
  auto add = [&](const V3& x, int on, const Q& tau) { if (r.count < 2) { r.pt[r.count] = x; r.tag[r.count].on = on; r.tag[r.count].tau = tau; r.t[r.count] = dot(x, u); } ++r.count; };
  for (int k = 0; k < 4; ++k) {
    const int k1 = (k + 1) % 4;
    if (g[k] == 0 && !(q.pole >= 0 && k == (q.pole + 1) % 4)) add(q.c[k], 4 + k, Q(0));  // (a pole: once, as the corner where its side starts)
    if (g[k] * g[k1] < 0) { const Q tau = gv[k] / (gv[k] - gv[k1]); add(q.c[k] + (q.c[k1] - q.c[k]) * tau, k, tau); }
  }
  if (r.count > 2) throw BoolError("internal", "flatCut: a convex quadrilateral meets a plane in more than two points of its outline");
  if (r.count == 2) {
    if (r.tag[0].on >= 4 && r.tag[1].on >= 4) { const int a = r.tag[0].on - 4, b = r.tag[1].on - 4; for (int k = 0; k < 4; ++k) if (k != q.pole && ((q.sameCorner(a, k) && q.sameCorner(b, (k + 1) % 4)) || (q.sameCorner(b, k) && q.sameCorner(a, (k + 1) % 4)))) r.along = k; }
    if (r.t[1] < r.t[0]) { std::swap(r.pt[0], r.pt[1]); std::swap(r.tag[0], r.tag[1]); std::swap(r.t[0], r.t[1]); }
    if (!(r.t[0] < r.t[1])) throw BoolError("internal", "flatCut: two points of a segment are one");
  }
  return r;
}
// kind 0: no curve (apart, or one point in common); 1: the segment from X[0] to X[1], along no side of either patch;
// 2: not solved here (the segment runs along a side of one of the two: an edge in the plane of the other patch - sideInFlat's business)
struct FlatFlat { int kind = 0; V3 X[2]; FlatEnd onP[2], onQ[2]; int alongP = -1, alongQ = -1; };  // alongP / alongQ (kind 2): the side of P / Q on the line of the two planes
inline FlatFlat flatFlat(const FlatQuad& P, const FlatQuad& Q_) {
  FlatFlat r; const V3 u = cross(P.n, Q_.n);
  if (isZero(u)) { if ((dot(Q_.n, P.c[0]) - Q_.d).sign() == 0) r.kind = 2; return r; }  // (parallel planes: no curve; one plane: not this function's business)
  const FlatCut a = flatCut(P, Q_.n, Q_.d, u), b = flatCut(Q_, P.n, P.d, u);
  if (a.count < 2 || b.count < 2) return r;
  const Q lo = a.t[0] < b.t[0] ? b.t[0] : a.t[0], hi = a.t[1] < b.t[1] ? a.t[1] : b.t[1];
  if (!(lo < hi)) return r;
  r.alongP = a.along; r.alongQ = b.along;
  // (a point of the common segment strictly inside a patch's own piece of the line: inside the patch - or, that piece being a side, inside that side)
  auto inner = [](const FlatQuad& q, int along, const V3& X) { FlatEnd t; if (along < 0) return t; const V3& c0 = q.c[along]; const V3 d = q.c[(along + 1) % 4] - c0; t.on = along; t.tau = dot(X - c0, d) / dot(d, d); return t; };
  for (int e = 0; e < 2; ++e) {
    const Q& t = e ? hi : lo; const bool ofP = a.t[e] == t, ofQ = b.t[e] == t;
    r.X[e] = ofP ? a.pt[e] : b.pt[e];
    r.onP[e] = ofP ? a.tag[e] : inner(P, a.along, r.X[e]); r.onQ[e] = ofQ ? b.tag[e] : inner(Q_, b.along, r.X[e]);
  }
  r.kind = (a.along >= 0 || b.along >= 0) ? 2 : 1; return r;
}
// Where a point of the quadrilateral's plane lies on it (exact signs): inside (8), inside a side (0..3, with the
// fraction of it), in a corner (4..7; a pole: the corner where its side starts, as flatCut tells it), or off it (-1).
inline FlatEnd flatLocate(const FlatQuad& q, const V3& Y) {
  FlatEnd r; int zero[4], nz = 0, turn = 0;
  for (int k = 0; k < 4 && turn == 0; ++k) { if (k == q.pole || (k + 1) % 4 == q.pole) continue; turn = dot(q.n, cross(q.c[(k + 1) % 4] - q.c[k], q.c[(k + 2) % 4] - q.c[(k + 1) % 4])).sign(); }
  if (turn == 0) throw BoolError("internal", "flatLocate: a flat patch without an orientation");
  for (int k = 0; k < 4; ++k) {
    if (k == q.pole) continue;
    const int sg = dot(q.n, cross(q.c[(k + 1) % 4] - q.c[k], Y - q.c[k])).sign() * turn;
    if (sg < 0) { r.on = -1; return r; }
    if (sg == 0) zero[nz++] = k;
  }
  if (nz == 0) { r.on = 8; return r; }
  if (nz == 1) { const int k = zero[0]; const V3 d = q.c[(k + 1) % 4] - q.c[k]; r.on = k; r.tau = dot(Y - q.c[k], d) / dot(d, d); if (!(Q(0) < r.tau && r.tau < Q(1))) throw BoolError("internal", "flatLocate: a point on a side that is not inside it"); return r; }
  if (nz != 2) throw BoolError("internal", "flatLocate: a point on three sides of a convex quadrilateral");
  const int a = zero[0], b = zero[1];
  if ((a + 1) % 4 == b) r.on = 4 + b; else if ((b + 1) % 4 == a) r.on = 4 + a;
  else if (q.pole >= 0 && ((a + 1) % 4 == q.pole || (b + 1) % 4 == q.pole)) r.on = 4 + q.pole;
  else throw BoolError("internal", "flatLocate: a point on two opposite sides");
  if (cmpV(q.c[r.on - 4], Y) != 0) throw BoolError("internal", "flatLocate: a corner that is not the point");
  return r;
}
// Three flat quadrilaterals (flatQuad), exactly: what the three have in common.
// kind 0: nothing that matters (no common point; or a pair in one plane or the three through one line, the three
//         pieces of that line having at most a point in common);
// kind 1: the three planes meet in one point Y, which lies on all three patches - on[u]: where on each (flatLocate);
// kind 3: the three lie through one line (or two of them in one plane, the third across it) and have a piece of it in
//         common, and the line runs through the inside of one of them where its curves with the two others are two
//         chords: those two run on one another there. cuts: the ends of the three pieces of the line (also given with
//         kind 0 when the three have a piece in common but no patch has two chords on it).
struct FlatTriple { int kind = 0; V3 Y; FlatEnd on[3]; std::vector<V3> cuts; };  // cuts (kind 3): the ends of the three patches' pieces of the line
inline FlatTriple flatTriple(const FlatQuad& P, const FlatQuad& Q_, const FlatQuad& X) {
  FlatTriple r; const FlatQuad* T[3] = {&P, &Q_, &X};
  const V3 c12 = cross(P.n, Q_.n), c23 = cross(Q_.n, X.n), c31 = cross(X.n, P.n); const Q det = dot(P.n, c23);
  if (det.sign() != 0) {
    r.Y = (c23 * P.d + c31 * Q_.d + c12 * X.d) * (Q(1) / det);
    for (int u = 0; u < 3; ++u) { r.on[u] = flatLocate(*T[u], r.Y); if (r.on[u].on < 0) return r; }
    r.kind = 1; return r;
  }
  // the three normals in one plane. Two patches in one plane and the third across it, or three planes through one line:
  // the pieces of that line in the three patches
  const bool z12 = isZero(c12), z23 = isZero(c23), z31 = isZero(c31);
  if ((z12 ? 1 : 0) + (z23 ? 1 : 0) + (z31 ? 1 : 0) >= 2) return r;  // (all three parallel)
  int a = 0, b = 1, c = 2;  // a, b: two that are not parallel; c: the third
  if (z12) { a = 0; b = 2; c = 1; }
  const FlatQuad &A = *T[a], &B = *T[b], &C = *T[c];
  const V3 u = cross(A.n, B.n); const V3 pt = (cross(B.n, u) * A.d + cross(u, A.n) * B.d) * (Q(1) / dot(u, u));  // a point of the line of A and B
  if ((dot(C.n, pt) - C.d).sign() != 0) return r;  // (the third plane does not hold that line: parallel to it)
  // (C's own piece of the line: cut by the plane of one of the other two that is not C's own plane)
  const bool cWithA = isZero(cross(C.n, A.n));
  const FlatCut ia = flatCut(A, B.n, B.d, u), ib = flatCut(B, A.n, A.d, u), ic = cWithA ? flatCut(C, B.n, B.d, u) : flatCut(C, A.n, A.d, u);
  if (ia.count < 2 || ib.count < 2 || ic.count < 2) return r;
  Q lo = ia.t[0], hi = ia.t[1];
  for (const FlatCut* f : {&ib, &ic}) { if (lo < f->t[0]) lo = f->t[0]; if (f->t[1] < hi) hi = f->t[1]; }
  if (!(lo < hi)) return r;
  // The common piece matters only in the map of a patch through whose inside the line runs, the two others lying in
  // two other planes: there the curves with those two are two chords on one another. A patch that has the line along
  // one of its sides has no chord there (the piece is part of its outline: an edge in a flat face, or edges on one
  // another), and a patch in the plane of another has no curve with that one.
  const bool cWithB = isZero(cross(C.n, B.n));
  if ((ia.along < 0 && !cWithA) || (ib.along < 0 && !cWithB) || (ic.along < 0 && !cWithA && !cWithB)) r.kind = 3;
  // (the ends of the three pieces: where one of the three begins or ends inside a curve or an edge of the two others,
  // that curve or edge has a vertex - also where the line is an edge of a patch and no chord: kind 0, with the cuts)
  for (const FlatCut* f : {&ia, &ib, &ic}) for (int e = 0; e < 2; ++e) r.cuts.push_back(f->pt[e]);
  return r;
}
// the parameters of a point of a flat quadrilateral whose place on it is known (tag): exact on the outline, an
// enclosure inside (the chart of a convex quadrilateral is one to one: the lines s = const sweep it once, so
// "X lies on the line s = const" - a quadratic in s - has exactly one root in [0, 1], between two exact signs)
inline void flatParams(const FlatQuad& q, const V3& X, const FlatEnd& tag, Iv out[2]) {
  auto ex = [](double v) { return Iv{v, v}; }; auto ivq = [](const Q& x) { return Iv{x.lo, x.hi}; };
  if (tag.on >= 4 && tag.on < 8) { const int k = tag.on - 4; out[0] = ex((k == 1 || k == 2) ? 1 : 0); out[1] = ex(k >= 2 ? 1 : 0); return; }
  if (tag.on < 4) {
    const Q one(1);
    if (tag.on == 0) { out[0] = ivq(tag.tau); out[1] = ex(0); } else if (tag.on == 1) { out[0] = ex(1); out[1] = ivq(tag.tau); }
    else if (tag.on == 2) { out[0] = ivq(one - tag.tau); out[1] = ex(1); } else { out[0] = ex(0); out[1] = ivq(one - tag.tau); }
    return;
  }
  for (int w = 0; w < 2; ++w) {
    // w = 0: the line through c0 + s (c1 - c0) and c3 + s (c2 - c3); w = 1: through c0 + t (c3 - c0) and c1 + t (c2 - c1)
    // (where the two ends of the line come together - a pole - its direction is that of the other lines, up to a positive factor)
    const V3& a0 = q.c[0]; const V3 a1 = (w ? q.c[3] : q.c[1]) - q.c[0]; const V3& b0 = w ? q.c[1] : q.c[3]; const V3 b1 = q.c[2] - b0;
    const V3 d0 = b0 - a0, d1 = (b0 + b1) - (a0 + a1); const bool z0 = isZero(d0), z1 = isZero(d1);
    auto sg = [&](const Q& s) { const V3 A = a0 + a1 * s; const V3 D = z0 ? d1 : z1 ? d0 : d0 + (d1 - d0) * s; return dot(q.n, cross(D, X - A)).sign(); };
    const int s0 = sg(Q(0)), s1 = sg(Q(1));
    if (s0 * s1 >= 0) throw BoolError("internal", "flatParams: a point said to be inside a flat patch is not");
    double lo = 0, hi = 1; double A0[3], A1[3], B0[3], B1[3], N[3], Xd[3];
    for (int c = 0; c < 3; ++c) { A0[c] = a0[c].toDouble(); A1[c] = a1[c].toDouble(); B0[c] = d0[c].toDouble(); B1[c] = d1[c].toDouble(); N[c] = q.n[c].toDouble(); Xd[c] = X[c].toDouble(); }
    auto gd = [&](double s) { double d[3], e[3]; for (int c = 0; c < 3; ++c) { const double Ac = A0[c] + A1[c] * s; d[c] = z0 ? B1[c] : z1 ? B0[c] : B0[c] + (B1[c] - B0[c]) * s; e[c] = Xd[c] - Ac; }
      return N[0] * (d[1] * e[2] - d[2] * e[1]) + N[1] * (d[2] * e[0] - d[0] * e[2]) + N[2] * (d[0] * e[1] - d[1] * e[0]); };
    for (int it = 0; it < 60; ++it) { const double md = 0.5 * (lo + hi); const double v = gd(md); if ((v > 0) == (s0 > 0)) lo = md; else hi = md; }  // (doubles: a guess only)
    const double x0 = 0.5 * (lo + hi); bool done = false;
    for (double del = 1e-13; del < 1e-2 && !done; del *= 16) {
      const double l = std::max(0.0, x0 - del), h = std::min(1.0, x0 + del);
      const int sl = l == 0.0 ? s0 : sg(Q::fromDouble(l)), sh = h == 1.0 ? s1 : sg(Q::fromDouble(h));
      if (sl == 0) { out[w] = Iv{std::nextafter(l, -1.0), std::nextafter(l, 2.0)}; done = true; }
      else if (sh == 0) { out[w] = Iv{std::nextafter(h, -1.0), std::nextafter(h, 2.0)}; done = true; }
      else if (sl * sh < 0) { out[w] = Iv{l, h}; done = true; }
    }
    if (!done) throw Unsupported("the intersection of two flat patches: the parameters of a point could not be enclosed");
    if (!(out[w].lo > 0 && out[w].hi < 1)) throw Unsupported("the intersection of two flat patches: a point inside a patch is closer to its outline than can be told apart");
  }
}
// (doubles, for the samples) the parameters of a point of the quadrilateral's plane near or in it
struct FlatQuadD { double C[4][3], N[3]; };
inline FlatQuadD flatQuadD(const FlatQuad& q) { FlatQuadD d; for (int k = 0; k < 4; ++k) for (int c = 0; c < 3; ++c) d.C[k][c] = q.c[k][c].toDouble(); for (int c = 0; c < 3; ++c) d.N[c] = q.n[c].toDouble(); return d; }
inline void flatParamsD(const FlatQuadD& qd, const double X[3], double out[2]);
inline void flatParamsD(const FlatQuad& q, const double X[3], double out[2]) { flatParamsD(flatQuadD(q), X, out); }
inline void flatParamsD(const FlatQuadD& qd, const double X[3], double out[2]) {
  const double (*C)[3] = qd.C; const double* N = qd.N;
  for (int w = 0; w < 2; ++w) {
    const double* a0 = C[0]; const double* a1 = w ? C[3] : C[1]; const double* b0 = w ? C[1] : C[3]; const double* b1 = C[2];
    double D0[3], D1[3]; bool z0 = true, z1 = true; for (int c = 0; c < 3; ++c) { D0[c] = b0[c] - a0[c]; D1[c] = b1[c] - a1[c]; if (D0[c] != 0) z0 = false; if (D1[c] != 0) z1 = false; }
    auto gd = [&](double s) { double d[3], e[3]; for (int c = 0; c < 3; ++c) { const double Ac = a0[c] + (a1[c] - a0[c]) * s; d[c] = z0 ? D1[c] : z1 ? D0[c] : D0[c] + (D1[c] - D0[c]) * s; e[c] = X[c] - Ac; }
      return N[0] * (d[1] * e[2] - d[2] * e[1]) + N[1] * (d[2] * e[0] - d[0] * e[2]) + N[2] * (d[0] * e[1] - d[1] * e[0]); };
    const double g0 = gd(0), g1 = gd(1);
    if ((g0 > 0) == (g1 > 0)) { out[w] = std::fabs(g0) < std::fabs(g1) ? 0.0 : 1.0; continue; }
    double lo = 0, hi = 1; for (int it = 0; it < 60; ++it) { const double md = 0.5 * (lo + hi); if ((gd(md) > 0) == (g0 > 0)) lo = md; else hi = md; }
    out[w] = 0.5 * (lo + hi);
  }
}
// The pair (P, Q) of two such patches. False: not solved here (the two meet along a side of one of them, or points
// on a third surface are to be put on the curve). True: R is the whole answer for the pair.
inline bool flatPair(const BezierPatch& Pb, const BezierPatch& Qb, const FlatQuad& P, const FlatQuad& Q_, const FlatFlat& ff, const SsiOptions& opt, PatchIntersection& R) {
  if (ff.kind == 2) return false;
  R = PatchIntersection(); if (ff.kind == 0) return true;
  auto fixedOf = [](int k) { return k % 2 == 0 ? 1 : 0; }; auto valueOf = [](int k) { return (k == 1 || k == 2) ? 1 : 0; };
  for (int e = 0; e < 2; ++e) {
    SsiNode n; n.kind = 0; n.exact = true; n.X = ff.X[e]; n.onP = ff.onP[e].on; n.onQ = ff.onQ[e].on;
    flatParams(P, n.X, ff.onP[e], n.x); flatParams(Q_, n.X, ff.onQ[e], n.x + 2);
    // (the two patches meet in this one segment: on a side, in a corner, the point is the only one of its kind)
    for (int a = 0; a < 4; ++a) n.unique[a] = n.x[a].lo == n.x[a].hi && (n.x[a].lo == 0.0 || n.x[a].lo == 1.0) && ((a < 2 ? n.onP : n.onQ) != 8) ? n.x[a] : Iv{0.0, 1.0};
    const int tp = n.onP, tq = n.onQ;
    if (tp == 8 && tq == 8) throw BoolError("internal", "flatPair: an end of the segment inside both patches");
    if ((tp >= 4 && tp < 8 && P.isPole(tp - 4)) || (tq >= 4 && tq < 8 && Q_.isPole(tq - 4))) throw Unsupported("the intersection of two flat patches: the curve passes through a pole of a patch (the middle of a fan that stands for a flat cap)");
    if (tp < 4 && tq == 8) { n.coord = fixedOf(tp); n.side = valueOf(tp); }
    else if (tp == 8 && tq < 4) { n.coord = 2 + fixedOf(tq); n.side = valueOf(tq); }
    else if (tp < 4 && tq < 4) {
      // two sides cross: the number of that crossing, the same for the four pairs of patches around it
      const std::vector<EdgeCross> xs = opt.edgeCrossings ? opt.edgeCrossings(tp, tq) : edgeCrossings(nsolid_detail::side(Pb, tp), nsolid_detail::side(Qb, tq));
      int hit = -1; for (size_t i = 0; i < xs.size(); ++i) if (xs[i].endP == 0 && xs[i].endQ == 0) { if (hit >= 0) throw BoolError("internal", "flatPair: two straight sides cross twice"); hit = (int)i; }
      const Iv tP{ff.onP[e].tau.lo, ff.onP[e].tau.hi}, tQ{ff.onQ[e].tau.lo, ff.onQ[e].tau.hi};
      if (hit < 0 || xs[(size_t)hit].tauP.hi < tP.lo || tP.hi < xs[(size_t)hit].tauP.lo || xs[(size_t)hit].tauQ.hi < tQ.lo || tQ.hi < xs[(size_t)hit].tauQ.lo) throw BoolError("internal", "flatPair: the crossing of two sides is not where the two patches meet");
      n.coord = fixedOf(tp); n.side = valueOf(tp); n.coord2 = 2 + fixedOf(tq); n.side2 = valueOf(tq); n.cross = xs[(size_t)hit].id;
    }
    else if (tp >= 4 && tq == 8) { n.coord = 0; n.side = (int)n.x[0].lo; n.coord2 = 1; n.side2 = (int)n.x[1].lo; n.cross = -2; }
    else if (tp == 8 && tq >= 4) { n.coord = 2; n.side = (int)n.x[2].lo; n.coord2 = 3; n.side2 = (int)n.x[3].lo; n.cross = -2; }
    else if (tp >= 4 && tq < 4) { n.coord = 2 + fixedOf(tq); n.side = valueOf(tq); n.coord2 = 0; n.side2 = (int)n.x[0].lo; n.cross = -8; }
    else if (tp < 4 && tq >= 4) { n.coord = fixedOf(tp); n.side = valueOf(tp); n.coord2 = 2; n.side2 = (int)n.x[2].lo; n.cross = -8; }
    else { n.coord = 0; n.side = (int)n.x[0].lo; n.coord2 = 2; n.side2 = (int)n.x[2].lo; n.cross = -9; }
    R.nodes.push_back(n);
  }
  // the order of the two nodes against the direction field of the curve (curveDirection)
  const IPatch IP = prepare(Pb), IQ = prepare(Qb); int sg = 0;
  for (int e = 0; e < 2; ++e) {
    Z X[4], T[4]; for (int a = 0; a < 4; ++a) X[a] = zOf(R.nodes[(size_t)e].x[a]);
    tangent(evalF(IP, IQ, X, 1), T);
    for (int a = 0; a < 4; ++a) {
      const int st = sgn(T[a]); if (st == 2) continue;
      const Iv& x0 = R.nodes[0].x[a]; const Iv& x1 = R.nodes[1].x[a]; const int inc = x1.lo > x0.hi ? 1 : x1.hi < x0.lo ? -1 : 0; if (inc == 0) continue;
      if (sg != 0 && sg != st * inc) throw BoolError("internal", "flatPair: the direction of the curve of two flat patches is not one");
      sg = st * inc;
    }
  }
  if (sg == 0) throw Unsupported("the intersection of two flat patches: the direction of the curve could not be proved");
  SsiCurve cv; cv.closed = false; cv.along = sg > 0; cv.nodes = {0, 1}; cv.dense = true;
  // Points given by the caller (SsiOptions::extraNodes, exact ones only: where a flat patch of a third solid meets the
  // segment strictly inside it - flatTriple): nodes of the curve, in their exact order along the segment.
  std::vector<std::pair<Q, int>> mids;
  for (SsiNode e : opt.extraNodes) {
    if (!e.exact) throw BoolError("internal", "flatPair: a point given that is not exact");
    const V3 d = ff.X[1] - ff.X[0]; const Q t = dot(e.X - ff.X[0], d) / dot(d, d);
    if (!(Q(0) < t && t < Q(1)) || !isZero(cross(d, e.X - ff.X[0]))) throw BoolError("internal", "flatPair: a point given does not lie inside the segment of the two patches");
    e.kind = 2; e.onP = 8; e.onQ = 8; FlatEnd in; flatParams(P, e.X, in, e.x); flatParams(Q_, e.X, in, e.x + 2); for (int a = 0; a < 4; ++a) e.unique[a] = e.x[a];
    for (const auto& m : mids) if (m.first == t) throw BoolError("internal", "flatPair: one point given twice");
    mids.push_back({t, (int)R.nodes.size()}); R.nodes.push_back(e);
  }
  std::sort(mids.begin(), mids.end(), [](const std::pair<Q, int>& a, const std::pair<Q, int>& b) { return a.first < b.first; });
  // The samples (doubles: for display and the volume): the segment is straight in space, but in the parameters of a
  // quadrilateral that is no parallelogram, and of a fan near its pole, it is a curve. It is halved until the middle
  // of every piece's chord in the parameters lies on the segment in space, to 1e-7 of its length (SsiCurve::dense:
  // the faces use these points as they are. With 8 even pieces, and 32 points put into each, the volume of a result
  // was off by 2e-6 of its size; a development version did that, and fuzz_flat caught it).
  double X0[3], X1[3]; for (int c = 0; c < 3; ++c) { X0[c] = ff.X[0][c].toDouble(); X1[c] = ff.X[1][c].toDouble(); }
  const FlatQuadD PD = flatQuadD(P), QD = flatQuadD(Q_);
  auto at = [&](double t) { std::array<double, 4> x; double Xj[3], st[2]; for (int c = 0; c < 3; ++c) Xj[c] = X0[c] + (X1[c] - X0[c]) * t; flatParamsD(PD, Xj, st); x[0] = st[0]; x[1] = st[1]; flatParamsD(QD, Xj, st); x[2] = st[0]; x[3] = st[1]; return x; };
  std::array<double, 4> e0, e1; for (int a = 0; a < 4; ++a) { e0[(size_t)a] = 0.5 * (R.nodes[0].x[a].lo + R.nodes[0].x[a].hi); e1[(size_t)a] = 0.5 * (R.nodes[1].x[a].lo + R.nodes[1].x[a].hi); }
  std::function<void(double, const std::array<double, 4>&, double, const std::array<double, 4>&, int)> halve = [&](double t0, const std::array<double, 4>& x0, double t1, const std::array<double, 4>& x1, int depth) {
    const double tm = 0.5 * (t0 + t1); const std::array<double, 4> xm = at(tm); double dev = 0;
    for (int w = 0; w < 2; ++w) {  // how far from the segment's line the middle of the piece's chord in the parameters lies in space
      const FlatQuadD& q = w ? QD : PD; const double sm = 0.5 * (x0[(size_t)2 * w] + x1[(size_t)2 * w]), tt = 0.5 * (x0[(size_t)2 * w + 1] + x1[(size_t)2 * w + 1]); double Y[3], d[3], dd = 0, yd = 0;
      for (int c = 0; c < 3; ++c) { Y[c] = (1 - sm) * (1 - tt) * q.C[0][c] + sm * (1 - tt) * q.C[1][c] + sm * tt * q.C[2][c] + (1 - sm) * tt * q.C[3][c] - X0[c]; d[c] = X1[c] - X0[c]; dd += d[c] * d[c]; yd += Y[c] * d[c]; }
      double r2 = 0; for (int c = 0; c < 3; ++c) { const double e = Y[c] - d[c] * yd / dd; r2 += e * e; }
      dev = std::max(dev, std::sqrt(r2) / (1 + std::sqrt(dd)));
    }
    if (depth < 12 && (depth < 1 || dev > 1e-7)) { halve(t0, x0, tm, xm, depth + 1); cv.samples.push_back(xm); halve(tm, xm, t1, x1, depth + 1); }
  };
  if (mids.empty()) { cv.samples.push_back(e0); halve(0.0, e0, 1.0, e1, 0); cv.samples.push_back(e1); cv.nodeSample = {0, (int)cv.samples.size() - 1}; }
  else {
    cv.nodes = {0}; cv.nodeSample = {0}; cv.samples.push_back(e0); double tPrev = 0; std::array<double, 4> xPrev = e0;
    for (size_t i = 0; i <= mids.size(); ++i) {
      const bool lastOne = i == mids.size(); const double tNext = lastOne ? 1.0 : mids[i].first.toDouble(); std::array<double, 4> xNext = e1;
      if (!lastOne) for (int a = 0; a < 4; ++a) xNext[(size_t)a] = 0.5 * (R.nodes[(size_t)mids[i].second].x[a].lo + R.nodes[(size_t)mids[i].second].x[a].hi);
      halve(tPrev, xPrev, tNext, xNext, 0); cv.samples.push_back(xNext);
      cv.nodes.push_back(lastOne ? 1 : mids[i].second); cv.nodeSample.push_back((int)cv.samples.size() - 1); tPrev = tNext; xPrev = xNext;
    }
  }
  R.curves.push_back(cv);
  return true;
}

// The rim of a flush face against the other solid's flat face (flush faces: SurfaceIntersection::coplanar). W has
// its side k in the plane of the flat patch F, and W's neighbour across that side lies in that plane (it is flush with
// F): the side is a rim - W leaves the plane there, it does not cross it. If W meets the plane in that side only
// (sideOnPlane: crossing, a strip of width 1), W and F meet in the arcs of the side inside F, and those are found
// exactly (sideInFlat) - including where a vertex of one solid lies on an edge of the other: the end of the side on a
// side of F (cross == -5), or the side through a corner of F (-6). The search (and seamRun) would refuse those: a
// root with three coordinates on the boundary. The curves are given as the search gives a run (SsiCurve::seam, ends
// with seamEnd), so that everything after this treats them alike.
// rimP[k] / rimQ[k]: the patch across side k of P / Q lies in the plane of the other patch. False: not such a pair, or
// something here could not be decided - the pair goes to the search as before.
inline bool rimCurves(const BezierPatch& Pb, const BezierPatch& Qb, int role, int k, const std::vector<SeamArc>& arcs, PatchIntersection& R, const FlatQuad* FQ = nullptr, const std::vector<SsiNode>* extras = nullptr);
inline bool rimPair(const BezierPatch& Pb, const BezierPatch& Qb, const FlatPatch& fp, const FlatPatch& fq, const SsiOptions& opt, const bool rimP[4], const bool rimQ[4], PatchIntersection& R) {
  using nsolid_detail::side; using nsolid_detail::isPoint;
  if (!opt.extraNodes.empty()) return false;
  int role = -1, k = -1; SideOnPlane info; std::vector<SeamArc> arcs; int n = 0;
  for (int r = 0; r < 2; ++r) {
    const BezierPatch& strip = r ? Qb : Pb; const BezierPatch& flat = r ? Pb : Qb; const FlatPatch& fl = r ? fp : fq; const bool* rim = r ? rimQ : rimP;
    if (!fl.flat) continue;
    for (int kk = 0; kk < 4; ++kk) {
      if (!rim[kk] || isPoint(side(strip, kk))) continue;
      const SideOnPlane in = sideOnPlane(strip, kk, fl.n, fl.d);
      if (!in.on || in.crossing == 0 || !(in.strip == Q(1))) return false;
      std::function<std::vector<EdgeCross>(int, int)> crossings;
      if (r == 0) crossings = [&](int sS, int sF) { return opt.edgeCrossings ? opt.edgeCrossings(sS, sF) : edgeCrossings(side(Pb, sS), side(Qb, sF)); };
      else crossings = [&](int sS, int sF) {
        std::vector<EdgeCross> xs = opt.edgeCrossings ? opt.edgeCrossings(sF, sS) : edgeCrossings(side(Pb, sF), side(Qb, sS));
        for (EdgeCross& x : xs) { std::swap(x.tauP, x.tauQ); std::swap(x.endP, x.endQ); }
        return xs;
      };
      std::vector<SeamArc> as; bool undecided = false;
      if (!(opt.sharedEdge && opt.sharedEdge(r, kk))) {  // (an edge of the other solid itself has no arc inside its patches)
        try { sideInFlat(strip, kk, flat, fl, crossings, as, true, &undecided); } catch (const Unsupported&) { return false; }
        if (undecided) return false;
      }
      // (several rims may lie in each other's planes - edges along one line, a corner on a corner: each is looked at; at most one can run inside the other patch)
      ++n; if (!as.empty()) { if (!arcs.empty()) return false; role = r; k = kk; info = in; arcs = as; }
    }
  }
  if (n == 0) return false;
  R = PatchIntersection(); if (arcs.empty()) return true;  // (W meets the plane in its side only, and the side does not run in F)
  return rimCurves(Pb, Qb, role, k, arcs, R);
}
// extras (two flat patches only): exact points of third solids' flat patches strictly inside the arc - nodes of the
// curve (kind 2), in the order of the side's coordinate.
inline bool rimCurves(const BezierPatch& Pb, const BezierPatch& Qb, int role, int k, const std::vector<SeamArc>& arcs, PatchIntersection& R, const FlatQuad* FQ, const std::vector<SsiNode>* extras) {
  R = PatchIntersection();
  if (extras && !extras->empty() && (!FQ || arcs.size() != 1)) throw BoolError("internal", "rimCurves: points given on a rim that is not one arc of two flat patches");
  const IPatch IP = prepare(Pb), IQ = prepare(Qb); const IPatch& IS = role ? IQ : IP; const IPatch& IF = role ? IP : IQ;
  const int sb = role ? 2 : 0, fb = 2 - sb, aP = sb + (k % 2 == 0 ? 0 : 1), fPc = sb + (k % 2 == 0 ? 1 : 0), eP = (k == 1 || k == 2) ? 1 : 0;
  auto alongOf = [](const Z& tau, int sd) { return sd < 2 ? tau : Z{lower(1.0 - tau.hi), upper(1.0 - tau.lo)}; };
  auto exact = [](int v) { return Iv{(double)v, (double)v}; };
  auto iv = [](const Z& z) { return Iv{z.lo, z.hi}; };
  auto nodeOf = [&](const SeamEnd& e) {
    SsiNode nd; nd.kind = 0; nd.seamEnd = true; nd.coord2 = fPc; nd.side2 = eP; nd.x[fPc] = exact(eP);
    const int ev = k < 2 ? e.end : 1 - e.end;  // (the value of the side's own coordinate at that end of it)
    if (e.type == 0 || e.type == 3) nd.x[aP] = iv(alongOf(e.tau, k)); else nd.x[aP] = exact(ev);
    if (e.type == 1) { nd.coord = aP; nd.side = ev; nd.cross = -2; nd.x[fb] = iv(e.st[0]); nd.x[fb + 1] = iv(e.st[1]); }
    else if (e.type == 3 || e.type == 4) { const int cn = e.sideQ, cs = (cn == 1 || cn == 2) ? 1 : 0, ct = cn >= 2 ? 1 : 0; nd.coord = fb; nd.side = cs; nd.cross = e.type == 3 ? -6 : -7; nd.x[fb] = exact(cs); nd.x[fb + 1] = exact(ct); }
    else {
      const int kq = e.sideQ, aQ = fb + (kq % 2 == 0 ? 0 : 1), fQ = fb + (kq % 2 == 0 ? 1 : 0), eQ = (kq == 1 || kq == 2) ? 1 : 0;
      nd.coord = fQ; nd.side = eQ; nd.cross = e.type == 0 ? e.id : -5; nd.x[fQ] = exact(eQ); nd.x[aQ] = iv(alongOf(e.tauQ, kq));
    }
    for (int a = 0; a < 4; ++a) nd.unique[a] = nd.x[a];
    if (e.type == 1) nd.unique[fb] = nd.unique[fb + 1] = Iv{0.0, 1.0};
    if (e.exact) { nd.exact = true; nd.X = e.X; (role ? nd.onQ : nd.onP) = e.onS; (role ? nd.onP : nd.onQ) = e.onF; }
    return nd;
  };
  auto pointF = [&](double s, double t, double X[3], double Xs[3], double Xt[3]) {
    const Jet j = jet(IF, thin(s), thin(t), 1); const double w = mid(j.f[3]);
    for (int c = 0; c < 3; ++c) { X[c] = mid(j.f[c]) / w; Xs[c] = (mid(j.u[c]) - X[c] * mid(j.u[3])) / w; Xt[c] = (mid(j.v[c]) - X[c] * mid(j.v[3])) / w; }
  };
  const int N = 16;  // samples along an arc (the faces make them denser)
  for (const SeamArc& arc : arcs) {
    SsiNode na = nodeOf(arc.a), nb = nodeOf(arc.b);
    if (na.x[aP].lo > nb.x[aP].lo) std::swap(na, nb);  // (in the order of the side's coordinate, as the search gives a run)
    if (!(na.x[aP].hi < nb.x[aP].lo)) return false;
    SsiCurve cv; cv.closed = false; cv.seam = 2 * fPc + eP;
    int sg[2]; const SsiNode* ends[2] = {&na, &nb};
    for (int e = 0; e < 2; ++e) { Z X[4], T[4]; for (int a = 0; a < 4; ++a) X[a] = zOf(ends[e]->x[a]); tangent(evalF(IP, IQ, X, 1), T); sg[e] = sgn(T[aP]); }
    if (sg[0] == 2 || sg[1] == 2 || sg[0] != sg[1]) return false;
    cv.along = sg[0] > 0;
    const double ua = 0.5 * (na.x[aP].lo + na.x[aP].hi), ub = 0.5 * (nb.x[aP].lo + nb.x[aP].hi);
    double st[2] = {0.5 * (na.x[fb].lo + na.x[fb].hi), 0.5 * (na.x[fb + 1].lo + na.x[fb + 1].hi)};
    if (FQ) {
      // (two flat patches: the samples as flatPair makes them - the edge halved until, in the flat patch's parameters, the
      // middle of every piece's chord lies on the edge in space to 1e-7 of its length; the faces use them as they are.
      // Points put between them by Newton's method went astray near the pole of a fan: the display mesh had gaps.)
      const FlatQuadD FD = flatQuadD(*FQ);
      auto at = [&](double t) { std::array<double, 4> x; x[(size_t)fPc] = eP; x[(size_t)aP] = ua + (ub - ua) * t;
        const Jet jp = jet(IS, thin(x[(size_t)sb]), thin(x[(size_t)sb + 1]), 0); double C[3], f2[2]; for (int c = 0; c < 3; ++c) C[c] = mid(jp.f[c]) / mid(jp.f[3]);
        flatParamsD(FD, C, f2); x[(size_t)fb] = f2[0]; x[(size_t)fb + 1] = f2[1]; return x; };
      auto space = [&](const std::array<double, 4>& x, double Y[3]) { const double sm = x[(size_t)fb], tt = x[(size_t)fb + 1]; for (int c = 0; c < 3; ++c) Y[c] = (1 - sm) * (1 - tt) * FD.C[0][c] + sm * (1 - tt) * FD.C[1][c] + sm * tt * FD.C[2][c] + (1 - sm) * tt * FD.C[3][c]; };
      std::array<double, 4> e0 = at(0.0), e1 = at(1.0);
      for (int a = 0; a < 2; ++a) { e0[(size_t)fb + a] = 0.5 * (na.x[fb + a].lo + na.x[fb + a].hi); e1[(size_t)fb + a] = 0.5 * (nb.x[fb + a].lo + nb.x[fb + a].hi); }
      double X0[3], X1[3]; space(e0, X0); space(e1, X1);
      std::function<void(double, const std::array<double, 4>&, double, const std::array<double, 4>&, int)> halve = [&](double t0, const std::array<double, 4>& x0, double t1, const std::array<double, 4>& x1, int depth) {
        const double tm = 0.5 * (t0 + t1); const std::array<double, 4> xm = at(tm); std::array<double, 4> xc; for (size_t a = 0; a < 4; ++a) xc[a] = 0.5 * (x0[a] + x1[a]);
        double Y[3], d[3], dd = 0, yd = 0; space(xc, Y); for (int c = 0; c < 3; ++c) { Y[c] -= X0[c]; d[c] = X1[c] - X0[c]; dd += d[c] * d[c]; yd += Y[c] * d[c]; }
        double r2 = 0; for (int c = 0; c < 3; ++c) { const double e = Y[c] - d[c] * yd / dd; r2 += e * e; }
        if (depth < 12 && (depth < 3 || std::sqrt(r2) / (1 + std::sqrt(dd)) > 1e-7)) { halve(t0, x0, tm, xm, depth + 1); cv.samples.push_back(xm); halve(tm, xm, t1, x1, depth + 1); }
      };
      cv.dense = true;
      if (!extras || extras->empty()) { cv.samples.push_back(e0); halve(0.0, e0, 1.0, e1, 0); cv.samples.push_back(e1); }
      else {
        std::vector<SsiNode> mid = *extras;
        for (SsiNode& e : mid) { e.kind = 2; if (!e.exact || !(na.x[aP].hi < e.x[aP].lo && e.x[aP].hi < nb.x[aP].lo)) throw BoolError("internal", "rimCurves: a point given does not lie inside the rim's arc"); }
        std::sort(mid.begin(), mid.end(), [&](const SsiNode& x, const SsiNode& y) { return x.x[aP].lo < y.x[aP].lo; });
        for (size_t i = 0; i + 1 < mid.size(); ++i) if (!(mid[i].x[aP].hi < mid[i + 1].x[aP].lo)) throw Unsupported("the intersection of two flat patches: two other surfaces cross the rim of a flush face in points that cannot be told apart");
        // (the nodes: the two ends, then the points given - the curve lists them in their order along the side)
        cv.nodes = {(int)R.nodes.size()}; cv.nodeSample = {0}; R.nodes.push_back(na); R.nodes.push_back(nb);
        cv.samples.push_back(e0); double tPrev = 0; std::array<double, 4> xPrev = e0;
        for (size_t i = 0; i <= mid.size(); ++i) {
          const bool lastOne = i == mid.size(); std::array<double, 4> xNext = e1; double tNext = 1;
          if (!lastOne) { for (int a = 0; a < 4; ++a) xNext[(size_t)a] = 0.5 * (mid[i].x[a].lo + mid[i].x[a].hi); tNext = (xNext[(size_t)aP] - ua) / (ub - ua); }
          halve(tPrev, xPrev, tNext, xNext, 0); cv.samples.push_back(xNext); cv.nodeSample.push_back((int)cv.samples.size() - 1);
          if (lastOne) cv.nodes.push_back(cv.nodes.front() + 1); else { cv.nodes.push_back((int)R.nodes.size()); R.nodes.push_back(mid[i]); }
          tPrev = tNext; xPrev = xNext;
        }
        R.curves.push_back(cv); continue;
      }
    }
    else for (int j = 0; j <= N; ++j) {
      std::array<double, 4> x; x[(size_t)fPc] = eP; x[(size_t)aP] = ua + (ub - ua) * j / N;
      if (j == N) { x[(size_t)fb] = 0.5 * (nb.x[fb].lo + nb.x[fb].hi); x[(size_t)fb + 1] = 0.5 * (nb.x[fb + 1].lo + nb.x[fb + 1].hi); }
      else if (j > 0) {
        const Jet jp = jet(IS, thin(x[(size_t)sb]), thin(x[(size_t)sb + 1]), 0); double C[3]; for (int c = 0; c < 3; ++c) C[c] = mid(jp.f[c]) / mid(jp.f[3]);
        double res = 1e300, size = 1;
        for (int it = 0; it < 12; ++it) {
          double X[3], Xs[3], Xt[3]; pointF(st[0], st[1], X, Xs, Xt);
          double rr[3], a11 = 0, a12 = 0, a22 = 0, b1 = 0, b2 = 0; res = 0; size = 1;
          for (int c = 0; c < 3; ++c) { rr[c] = C[c] - X[c]; res = std::max(res, std::fabs(rr[c])); size = std::max(size, std::fabs(C[c])); a11 += Xs[c] * Xs[c]; a12 += Xs[c] * Xt[c]; a22 += Xt[c] * Xt[c]; b1 += Xs[c] * rr[c]; b2 += Xt[c] * rr[c]; }
          if (res <= 1e-12 * size) break;
          const double det = a11 * a22 - a12 * a12; if (!(std::fabs(det) > 0) || !std::isfinite(det)) break;
          st[0] += (a22 * b1 - a12 * b2) / det; st[1] += (a11 * b2 - a12 * b1) / det;
          if (!(st[0] > -0.5 && st[0] < 1.5 && st[1] > -0.5 && st[1] < 1.5)) break;
        }
        if (!(res <= 1e-9 * size) || !(st[0] > -1e-6 && st[0] < 1 + 1e-6 && st[1] > -1e-6 && st[1] < 1 + 1e-6)) return false;  // (doubles decide only whether this way is taken)
        x[(size_t)fb] = std::min(1.0, std::max(0.0, st[0])); x[(size_t)fb + 1] = std::min(1.0, std::max(0.0, st[1]));
      } else { x[(size_t)fb] = st[0]; x[(size_t)fb + 1] = st[1]; }
      cv.samples.push_back(x);
    }
    cv.nodes = {(int)R.nodes.size(), (int)R.nodes.size() + 1}; cv.nodeSample = {0, (int)cv.samples.size() - 1};
    R.nodes.push_back(na); R.nodes.push_back(nb); R.curves.push_back(cv);
  }
  return true;
}

// Two flat quadrilaterals (flatQuad) that meet along a side of one of them (flatFlat: kind 2): an edge of one solid in
// a flat face of the other. What sideInFlat finds with the general tools is here read off the exact segment: one arc
// of the side inside the flat patch, each end an end of the side or a point inside it, and inside the flat patch, on
// one of its sides or in one of its corners. The curves are then made as for any such edge (seamFinish: the surface
// crosses or touches the flat patch along the edge; rimCurves: the patch across the edge lies in the flat patch's
// plane - rim tells which). Two sides on one line that overlap: no curve (edges of two solids on one another).
// False: not solved here.
inline bool flatAlongPair(const BezierPatch& Pb, const BezierPatch& Qb, const FlatPatch& fp, const FlatPatch& fq, const FlatQuad& P, const FlatQuad& Q_, const FlatFlat& ff,
                          const bool rimP[4], const bool rimQ[4], const SsiOptions& opt, PatchIntersection& R) {
  using nsolid_detail::side;
  R = PatchIntersection();
  if (ff.alongP >= 0 && ff.alongQ >= 0) { if (!opt.extraNodes.empty()) throw BoolError("internal", "flatAlongPair: points given on two edges that lie on one another"); return true; }
  if (ff.alongP < 0 && ff.alongQ < 0) return false;  // (one plane)
  const int role = ff.alongP >= 0 ? 0 : 1, k = role ? ff.alongQ : ff.alongP;
  const FlatEnd* onS = role ? ff.onQ : ff.onP; const FlatEnd* onF = role ? ff.onP : ff.onQ;
  const BezierPatch& strip = role ? Qb : Pb; const FlatPatch& fl = role ? fp : fq; const FlatQuad& F = role ? P : Q_;
  Q tauS[2];
  auto endOf = [&](int e) {
    SeamEnd s; s.exact = true; s.X = ff.X[e]; s.onS = onS[e].on; s.onF = onF[e].on;
    const bool corner = onS[e].on >= 4;
    if (corner) { const FlatQuad& S = role ? Q_ : P; const int cn = onS[e].on - 4; s.end = S.sameCorner(cn, k) ? 0 : 1; if (!S.sameCorner(cn, k) && !S.sameCorner(cn, (k + 1) % 4)) throw BoolError("internal", "flatAlongPair: a corner that is no end of the side"); s.tau = thin((double)s.end); tauS[e] = Q(s.end); }
    else { if (onS[e].on != k) throw BoolError("internal", "flatAlongPair: a point of the segment off the side"); s.tau = zOf(onS[e].tau); tauS[e] = onS[e].tau; }
    if (onF[e].on == 8) {
      if (!corner) throw BoolError("internal", "flatAlongPair: an end of the segment inside the side and inside the flat patch");
      s.type = 1; Iv st[2]; flatParams(F, s.X, onF[e], st); s.st[0] = zOf(st[0]); s.st[1] = zOf(st[1]);
    } else if (onF[e].on < 4) {
      s.sideQ = onF[e].on; s.tauQ = zOf(onF[e].tau); s.type = corner ? 2 : 0;
      if (!corner) {
        const int sP = role ? s.sideQ : k, sQ = role ? k : s.sideQ;
        const std::vector<EdgeCross> xs = opt.edgeCrossings ? opt.edgeCrossings(sP, sQ) : edgeCrossings(side(Pb, sP), side(Qb, sQ));
        int hit = -1; for (size_t i = 0; i < xs.size(); ++i) if (xs[i].endP == 0 && xs[i].endQ == 0) { if (hit >= 0) throw BoolError("internal", "flatAlongPair: two straight sides cross twice"); hit = (int)i; }
        if (hit < 0) throw BoolError("internal", "flatAlongPair: the crossing of two sides was not found");
        s.id = xs[(size_t)hit].id;
      }
    } else {
      s.sideQ = onF[e].on - 4; s.type = corner ? 4 : 3;
      if (F.isPole(s.sideQ)) throw Unsupported("the intersection of two flat patches: an edge in the plane of a flat patch passes through a pole of that patch (the middle of a fan that stands for a flat cap)");
    }
    return s;
  };
  SeamArc arc{endOf(0), endOf(1)}; if (tauS[1] < tauS[0]) std::swap(arc.a, arc.b);
  if ((role ? rimQ : rimP)[k]) {
    return rimCurves(Pb, Qb, role, k, {arc}, R, &F, &opt.extraNodes);
  }
  SeamCand cd; cd.role = role; cd.k = k; cd.info = sideOnPlane(strip, k, fl.n, fl.d); cd.arcs = {arc};
  if (!cd.info.on || cd.info.crossing == 0 || !(cd.info.strip == Q(1))) throw BoolError("internal", "flatAlongPair: a flat patch with a side in a plane does not lie on one side of it");
  return seamFinish(Pb, Qb, fp, fq, opt, cd, R, &F);
}

// ---------------------------------------------------------------- a pole of a patch in the plane of a flat patch
//
// A side of P that is a single point (the pole of a cap of revolution, the apex of a cone) lying in the plane n . X = d
// of the other, flat patch: the commonest cut of a solid of revolution - by a plane through its axis. For the search
// above it is a degenerate position: with the pole at t = 1, F(s, 1, .) = 0 for EVERY s, a whole line of roots on a
// face of the box, of which only the points where the curve arrives are wanted.
//
//   g(s, t) = n . N(s, t) - d W(s, t)   (the plane's equation on the patch)   has   g(s, 1) = 0 for all s,
//   so g = (1 - t) h, with h a polynomial of degree du x (dv - 1) (its Bernstein coefficients: g_ij dv / (dv - j)).
//
// The patch P' = P + n (h - g) / (n . n) - every point of P moved along the plane's normal, its distance from the plane
// divided by (1 - t) - is a rational patch of the same degree (h written in degree dv) with
//   * the same weights, and the same points wherever P lies in the plane: for t < 1, P'(s, t) is in the plane exactly
//     when P(s, t) is, and it is then the same point - so P' and the flat patch have, in the parameters (s, t; the flat
//     patch's own), the very curve of P and the flat patch, for t < 1;
//   * the same sign of n . X - d at every (s, t), t < 1 (the side of the plane a point of the patch lies on);
//   * for its side t = 1 no point but the segment pole + n h(s, 1) / (W n . n): it crosses the plane where h(s, 1) = 0,
//     the directions s in which P leaves its pole inside the plane. These are ordinary points of an ordinary side.
// So the curve of P and the flat patch is found, and proved, as the curve of P' and the flat patch: every statement of
// the search about zeros with t < 1 is a statement about P; a root on the side t = 1 is a point where the curve of P
// runs into the pole. Nothing is approximated: P' is exact, rational.
// Where h(s, 1) vanishes for all s the plane touches P in the pole (P' has a pole there again): the search refuses as
// before. The other three sides by symmetry.
// (docs/DECISIONS.md, 2026-12-07: the remaining 11 operations of the path that narrows by boxes - the pole blown up.)
inline bool poleInPlane(const BezierPatch& P, int k, const V3& n, const Q& d) {
  const std::vector<H4> c = nsolid_detail::side(P, k); if (!nsolid_detail::isPoint(c)) return false;
  for (const H4& h : P.h) if (h[3].sign() <= 0) return false;  // (the sign of g is the side of the plane only for positive weights)
  const H4& X = c.front(); return (n[0] * X[0] + n[1] * X[1] + n[2] * X[2] - d * X[3]).sign() == 0;
}
inline BezierPatch blownUp(const BezierPatch& P, int k, const V3& n, const Q& d) {
  if (!poleInPlane(P, k, n, d)) throw BoolError("internal", "blownUp: the side is no pole in the plane");
  const bool alongS = k == 0 || k == 2; const int da = alongS ? P.du : P.dv, D = alongS ? P.dv : P.du;  // (D: the degree towards the pole)
  if (D < 1) throw BoolError("internal", "blownUp: a patch of degree 0");
  BezierPatch R = P; const Q nn = dot(n, n);
  // r counts from the side opposite the pole (0) to the pole (D)
  auto idx = [&](int i, int r) { const int j = (k == 2 || k == 1) ? r : D - r; return alongS ? (size_t)i * (P.dv + 1) + j : (size_t)j * (P.dv + 1) + i; };
  for (int i = 0; i <= da; ++i) {
    std::vector<Q> g((size_t)D + 1);
    for (int r = 0; r <= D; ++r) { const H4& h = P.h[idx(i, r)]; g[(size_t)r] = n[0] * h[0] + n[1] * h[1] + n[2] * h[2] - d * h[3]; }
    if (g[(size_t)D].sign() != 0) throw BoolError("internal", "blownUp: the pole is not in the plane");
    for (int r = 1; r <= D; ++r) {
      // g / (1 - tau) in degree D: g'_r = g_r + r g_(r-1) / (D - r + 1) (r < D), g'_D = D g_(D-1); g'_0 = g_0
      const Q add = r < D ? Q((long long)r) * g[(size_t)r - 1] / Q((long long)(D - r + 1)) : Q((long long)D) * g[(size_t)D - 1];
      H4& h = R.h[idx(i, r)]; const Q f = add / nn;
      for (int c = 0; c < 3; ++c) h[c] = h[c] + n[c] * f;
    }
  }
  return R;
}

// Where a point of a flat patch's plane lies on the patch, exactly: 1: strictly inside it, 0: on its outline, -1: off
// it; 2: not decided here (the patch is no quadrilateral with a bilinear chart).
inline int pointInFlat(const FlatQuad& fq, const V3& X) {
  if (!fq.ok) return 2;
  const FlatEnd e = flatLocate(fq, X); return e.on == 8 ? 1 : e.on < 0 ? -1 : 0;
}

// (for booleanMany) P has a side in the plane of the flat patch F and meets F along it, crossing the plane - but meets
// the plane again beside the side. True: where to cut P so that the part beside the side meets the plane in the side only.
inline bool seamStripCut(const BezierPatch& Pb, const BezierPatch& Fb, const FlatPatch& fl, bool& alongS, Q& value) {
  using nsolid_detail::side; using nsolid_detail::isPoint;
  if (!fl.flat) return false;
  for (int k = 0; k < 4; ++k) {
    const std::vector<H4> c = side(Pb, k); if (isPoint(c)) continue;
    bool off = false;
    for (const H4& h : c) { const Z g = zOf(fl.n[0]) * zOf(h[0]) + zOf(fl.n[1]) * zOf(h[1]) + zOf(fl.n[2]) * zOf(h[2]) - zOf(fl.d) * zOf(h[3]); if (!hasZero(g)) { off = true; break; } }
    if (off) continue;
    const SideOnPlane info = sideOnPlane(Pb, k, fl.n, fl.d);
    if (!info.on || info.crossing == 0 || info.strip == Q(1)) continue;
    std::vector<SeamArc> arcs; int r = 0;
    try { r = sideInFlat(Pb, k, Fb, fl, [&](int sS, int sF) { return edgeCrossings(side(Pb, sS), side(Fb, sF)); }, arcs); } catch (const Unsupported&) { continue; }  // (refused later, with its reason)
    if (r == 0) continue;
    alongS = k == 1 || k == 3; value = (k == 0 || k == 3) ? info.strip : Q(1) - info.strip;
    return true;
  }
  return false;
}

// A third surface through an edge that lies in a flat patch (booleanMany): side k of S lies in the flat patch F along
// the arcs given (sideInFlat); X is a patch of a third solid. The points where the edge curve crosses X inside an arc
// are the common points of the three patches - all of them, since S meets F in that edge only. Each is found and
// proved as a root of "the edge on X" (three unknowns; the complete search of intersectPatches for that side, here
// over the arcs only), strictly inside its arc and inside X; its parameters in F by Krawczyk's test on "F passes
// through that point of the edge" (two unknowns, two of the three coordinates: F is flat). Throws Unsupported where
// that fails: X touches the edge, passes through an end of an arc, or meets the edge on one of its own edges.
struct SeamTriple { Z xs[2], xf[2], xt[2]; Z us[2], ut[2]; };  // (u, v) of S, (s, t) of F, (a, b) of X; boxes in which the root of "the edge on X" is the only one
inline std::vector<SeamTriple> seamTriples(const BezierPatch& Sb, int k, const BezierPatch& Fb, const FlatPatch& fl, const std::vector<SeamArc>& arcs, const BezierPatch& Xb, const SsiOptions& opt) {
  const char* const pre = "an edge of a patch lies in a flat patch of another solid, and the surface of a third solid meets it there; ";
  std::vector<SeamTriple> out; if (arcs.empty()) return out;
  const IPatch IS = prepare(Sb), IX = prepare(Xb), IF = prepare(Fb);
  const int aP = k % 2 == 0 ? 0 : 1, fP = 1 - aP, eP = (k == 1 || k == 2) ? 1 : 0;
  auto alongOf = [&](const Z& tau) { return k < 2 ? tau : Z{lower(1.0 - tau.hi), upper(1.0 - tau.lo)}; };
  int drop = 0; for (int c = 1; c < 3; ++c) if (std::fabs(fl.n[c].toDouble()) > std::fabs(fl.n[drop].toDouble())) drop = c;
  if (fl.n[drop].sign() == 0) throw BoolError("internal", "seamTriples: a plane without a normal");
  const int c1 = drop == 0 ? 1 : 0, c2 = drop == 2 ? 1 : 2;
  int boxes = 0;
  // every point of the whole edge on X (the edge meets F in the arcs, and besides at most in its own ends)
  System S; S.P = &IS; S.Q_ = &IX; S.n = 3; S.free[0] = aP; S.free[1] = 2; S.free[2] = 3;
  Z X0[4]; X0[fP] = thin((double)eP); X0[aP] = X0[2] = X0[3] = Z{0.0, 1.0};
  {
    for (const Root& r : solveAll(S, X0, opt, boxes)) {
      if (r.x[2].hi < 0 || r.x[2].lo > 1 || r.x[3].hi < 0 || r.x[3].lo > 1 || r.x[aP].hi < 0 || r.x[aP].lo > 1) continue;  // off the third patch, or off the edge
      if (!(r.x[aP].lo > 0 && r.x[aP].hi < 1)) throw Unsupported(std::string(pre) + "at an end of the edge (or closer to it than can be told apart)");
      // inside an arc, or off all of them (then it is no point of F), or not told apart from an end of one
      bool inArc = false, unclear = false;
      for (const SeamArc& arc : arcs) {
        const Z ca = alongOf(arc.a.tau), cb = alongOf(arc.b.tau); const Z& lo = ca.lo < cb.lo ? ca : cb; const Z& hi = ca.lo < cb.lo ? cb : ca;
        if (r.x[aP].hi < lo.lo || r.x[aP].lo > hi.hi) continue;
        if (lo.hi < r.x[aP].lo && r.x[aP].hi < hi.lo) inArc = true; else unclear = true;
      }
      if (unclear) throw Unsupported(std::string(pre) + "at an end of the part of the edge in the flat patch (or closer to it than can be told apart)");
      if (!inArc) continue;
      if (!(r.x[2].lo > 0 && r.x[2].hi < 1 && r.x[3].lo > 0 && r.x[3].hi < 1)) throw Unsupported(std::string(pre) + "on an edge of a patch of the third solid");
      SeamTriple t; t.xs[aP] = r.x[aP]; t.xs[fP] = thin((double)eP); t.us[aP] = r.unique[aP]; t.us[fP] = thin((double)eP);
      for (int c = 0; c < 2; ++c) { t.xt[c] = r.x[2 + c]; t.ut[c] = r.unique[2 + c]; }
      // the point of the edge, as a box in space; the parameters of F there
      const Jet jp = jet(IS, t.xs[0], t.xs[1], 0); if (!(jp.f[3].lo > 0)) throw Unsupported(std::string(pre) + "the point could not be enclosed");
      const Z inv{lower(1.0 / jp.f[3].hi), upper(1.0 / jp.f[3].lo)}; const Z C1 = jp.f[c1] * inv, C2 = jp.f[c2] * inv;
      auto G = [&](const Z& s, const Z& tt, Z g[6], Z (*D)[6]) {
        const Jet j = jet(IF, s, tt, 1);
        g[0] = j.f[c1] - C1 * j.f[3]; g[1] = j.f[c2] - C2 * j.f[3];
        D[0][0] = j.u[c1] - C1 * j.u[3]; D[0][1] = j.v[c1] - C1 * j.v[3]; D[1][0] = j.u[c2] - C2 * j.u[3]; D[1][1] = j.v[c2] - C2 * j.v[3];
      };
      bool found = false;
      for (int start = 0; start < 9 && !found; ++start) {
        double st[2] = {0.25 + 0.25 * (start % 3), 0.25 + 0.25 * (start / 3)}; bool ok = false;
        for (int it = 0; it < 40; ++it) {  // (doubles: only where the proof is tried)
          Z g[6], D[6][6]; G(thin(st[0]), thin(st[1]), g, D);
          const double a11 = mid(D[0][0]), a12 = mid(D[0][1]), a21 = mid(D[1][0]), a22 = mid(D[1][1]), b1 = mid(g[0]), b2 = mid(g[1]), det = a11 * a22 - a12 * a21;
          if (!(std::fabs(det) > 0) || !std::isfinite(det)) break;
          const double d0 = (a22 * b1 - a12 * b2) / det, d1 = (a11 * b2 - a21 * b1) / det; st[0] -= d0; st[1] -= d1;
          if (!(st[0] > -0.5 && st[0] < 1.5 && st[1] > -0.5 && st[1] < 1.5)) break;
          if (std::fabs(d0) + std::fabs(d1) < 1e-14) { ok = true; break; }
        }
        if (!ok || !(st[0] > 0 && st[0] < 1 && st[1] > 0 && st[1] < 1)) continue;
        for (double rad : {1e-9, 1e-7, 1e-5}) {
          const Z Y[6] = {Z{st[0] - rad, st[0] + rad}, Z{st[1] - rad, st[1] + rad}}; Z gc[6], Dc[6][6], gy[6], Dy[6][6], K[6];
          G(thin(st[0]), thin(st[1]), gc, Dc); G(Y[0], Y[1], gy, Dy);
          if (!krawczyk(2, st, Y, gc, Dy, K)) continue;
          t.xf[0] = K[0]; t.xf[1] = K[1]; found = true; break;
        }
      }
      if (!found) throw Unsupported(std::string(pre) + "its place in the flat patch could not be proved");
      if (!(t.xf[0].lo > 0 && t.xf[0].hi < 1 && t.xf[1].lo > 0 && t.xf[1].hi < 1)) throw Unsupported(std::string(pre) + "its place in the flat patch is closer to a side than can be told apart");
      out.push_back(t);
    }
  }
  return out;
}

}  // namespace nssi_detail

// ---------------------------------------------------------------- three patches: the points that lie on all of them
//
// P(u, v) = Q(s, t) = X(a, b): six equations, six unknowns. Every such point in the cube [0, 1]^6, each proved to be the
// only one in its box (the same test, six unknowns), and none missed (subdivision: every box proved empty or proved to
// hold one). Throws Unsupported where there is no proof: the three surfaces do not meet transversally there (two of
// their curves touch), or the point lies on an edge of one of the patches.
struct TriplePoint { Iv x[6]; Iv unique[6]; };  // (u, v) of P, (s, t) of Q, (a, b) of X
inline std::vector<TriplePoint> triplePoints(const BezierPatch& Pb, const BezierPatch& Qb, const BezierPatch& Xb, const SsiOptions& opt = SsiOptions(), int* boxesOut = nullptr) {
  using namespace nssi_detail;
  // (three patches whose boxes - of their control points, a little widened for the rounding to doubles - have no point
  // in common have no common point: a patch lies in the box of its control points, the weights being positive. Most
  // triples of a Boolean of several solids end here, before the patches are prepared. The engine's side, 2026-12-02.)
  { double lo[3] = {-1e300, -1e300, -1e300}, hi[3] = {1e300, 1e300, 1e300}; bool sound = true;
    for (const BezierPatch* bp : {&Pb, &Qb, &Xb}) {
      double l[3] = {1e300, 1e300, 1e300}, h[3] = {-1e300, -1e300, -1e300};
      for (const H4& c : bp->h) { if (c[3].sign() <= 0) { sound = false; break; } const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { const double x = c[k].toDouble() / w, m = 1e-9 * (1 + std::fabs(x)); l[k] = std::min(l[k], x - m); h[k] = std::max(h[k], x + m); } }
      for (int k = 0; k < 3; ++k) { lo[k] = std::max(lo[k], l[k]); hi[k] = std::min(hi[k], h[k]); }
    }
    if (sound && (lo[0] > hi[0] || lo[1] > hi[1] || lo[2] > hi[2])) { if (boxesOut) *boxesOut = 0; return {}; } }
  const IPatch P = prepare(Pb), Q_ = prepare(Qb), X_ = prepare(Xb);
  // (plain - ssiPlainEval(), for the tests that compare the two: every box evaluated from nothing, as it was until
  //  2026-12-11. Otherwise the same roots in the same boxes, to the last bit, from the same enclosures combined in the
  //  same order - without computing a second time what a box has from the box it was halved from (BoxJets: a box is
  //  halved in one coordinate, and the two other patches are over the same intervals in the halves), without taking
  //  the jet of P twice for the two systems, and with G at the middle from the jets of order 0: G - F of evalF - is
  //  the same number whatever order is asked.)
  const bool plain = ssiPlainEval();
  auto combine = [&](const Jet& jp, const Jet& jq, const Jet& jx, Z* G, Z (*D)[6], int order) {
    const FJ f1 = evalFOf(jp, jq, order), f2 = evalFOf(jp, jx, order);
    for (int i = 0; i < 3; ++i) {
      G[i] = f1.F[i]; G[3 + i] = f2.F[i]; if (order < 1) continue;
      D[i][0] = f1.J[i][0]; D[i][1] = f1.J[i][1]; D[i][2] = f1.J[i][2]; D[i][3] = f1.J[i][3]; D[i][4] = D[i][5] = thin(0.0);
      D[3 + i][0] = f2.J[i][0]; D[3 + i][1] = f2.J[i][1]; D[3 + i][2] = D[3 + i][3] = thin(0.0); D[3 + i][4] = f2.J[i][2]; D[3 + i][5] = f2.J[i][3];
    }
  };
  auto eval = [&](const Z* B, Z* G, Z (*D)[6], int order) {
    if (!plain) { combine(jet(P, B[0], B[1], order), jet(Q_, B[2], B[3], order), jet(X_, B[4], B[5], order), G, D, order); return; }
    const Z b1[4] = {B[0], B[1], B[2], B[3]}, b2[4] = {B[0], B[1], B[4], B[5]};
    const FJ f1 = evalF(P, Q_, b1, order), f2 = evalF(P, X_, b2, order);
    for (int i = 0; i < 3; ++i) {
      G[i] = f1.F[i]; G[3 + i] = f2.F[i]; if (order < 1) continue;
      D[i][0] = f1.J[i][0]; D[i][1] = f1.J[i][1]; D[i][2] = f1.J[i][2]; D[i][3] = f1.J[i][3]; D[i][4] = D[i][5] = thin(0.0);
      D[3 + i][0] = f2.J[i][0]; D[3 + i][1] = f2.J[i][1]; D[3 + i][2] = D[3 + i][3] = thin(0.0); D[3 + i][4] = f2.J[i][2]; D[3 + i][5] = f2.J[i][3];
    }
  };
  struct Box { Z x[6]; BoxJets j[3]; };  // (j[k]: of patch k over x[2 k], x[2 k + 1]; not used where plain)
  std::vector<Box> stack(1); for (int a = 0; a < 6; ++a) stack[0].x[a] = Z{0.0, 1.0};
  std::vector<TriplePoint> roots; int boxes = 0; const IPatch* const patch[3] = {&P, &Q_, &X_};
  while (!stack.empty()) {
    Box B = stack.back(); stack.pop_back();
    if (++boxes > opt.maxBoxes) throw Unsupported("the common points of three patches: the search ran out of its budget");
    { bool empty = false;
      if (plain) for (int k = 0; k < 3; ++k) B.j[k].forget();
      for (int k = 0; k < 3; ++k) { BoxJets& J = B.j[k]; if (!J.haveSpace) { J.inSpace = boxInSpace(patch[k]->f, B.x[2 * k], B.x[2 * k + 1], J.space); J.haveSpace = true; } }
      const bool hp = B.j[0].inSpace, hq = B.j[1].inSpace, hx = B.j[2].inSpace; const Z* const bp = B.j[0].space; const Z* const bq = B.j[1].space; const Z* const bx = B.j[2].space;
      for (int c = 0; c < 3; ++c) { if (hp && hq && apart(bp[c], bq[c])) empty = true; if (hp && hx && apart(bp[c], bx[c])) empty = true; if (hq && hx && apart(bq[c], bx[c])) empty = true; }
      if (empty) continue; }
    { Z G[6], D[6][6];
      if (plain) eval(B.x, G, D, 0);
      else { for (int k = 0; k < 3; ++k) { BoxJets& J = B.j[k]; if (!J.haveAt) { J.at = jet(*patch[k], B.x[2 * k], B.x[2 * k + 1], 0); J.haveAt = true; } } combine(B.j[0].at, B.j[1].at, B.j[2].at, G, D, 0); }
      bool empty = false; for (int i = 0; i < 6; ++i) if (!hasZero(G[i])) empty = true; if (empty) continue; }
    Z Y[6]; double c[6], widest = 0; int wa = 0;
    for (int a = 0; a < 6; ++a) { const double w = wid(B.x[a]); Y[a] = {lower(B.x[a].lo - 0.1 * w), upper(B.x[a].hi + 0.1 * w)}; c[a] = mid(B.x[a]); if (w > widest) { widest = w; wa = a; } }
    Z Gc[6], Dc[6][6], G[6], D[6][6], K[6], Xc[6]; for (int a = 0; a < 6; ++a) Xc[a] = thin(c[a]);
    const int atCentre = plain ? 1 : 0;
    if (plain) { eval(Xc, Gc, Dc, 1); eval(Y, G, D, 1); }
    else {
      for (int k = 0; k < 3; ++k) { BoxJets& J = B.j[k]; if (J.haveWide) continue; J.centre = jet(*patch[k], Xc[2 * k], Xc[2 * k + 1], 0); J.wide = jet(*patch[k], Y[2 * k], Y[2 * k + 1], 1); J.haveWide = true; }
      combine(B.j[0].centre, B.j[1].centre, B.j[2].centre, Gc, Dc, 0); combine(B.j[0].wide, B.j[1].wide, B.j[2].wide, G, D, 1);
    }
    if (krawczyk(6, c, Y, Gc, D, K)) {
      Z Bx[6]; for (int a = 0; a < 6; ++a) Bx[a] = K[a];
      shrink(6, Bx, [&](const Z* b, const double* cc, Z* g, Z (*d)[6]) { Z pt[6], g2[6], d2[6][6]; for (int a = 0; a < 6; ++a) pt[a] = thin(cc[a]); eval(pt, g, d2, atCentre); eval(b, g2, d, 1); });
      TriplePoint r; for (int a = 0; a < 6; ++a) { r.x[a] = Iv{Bx[a].lo, Bx[a].hi}; r.unique[a] = Iv{Y[a].lo, Y[a].hi}; }
      bool known = false;
      for (const TriplePoint& e : roots) {
        bool in = true, off = false; for (int a = 0; a < 6; ++a) { if (!within(zOf(r.x[a]), zOf(e.unique[a]))) in = false; if (apart(zOf(r.x[a]), zOf(e.x[a]))) off = true; }
        if (in) { known = true; break; }
        if (!off) throw Unsupported("the common points of three patches: two of them cannot be told apart");
      }
      if (!known) roots.push_back(r);
      continue;
    }
    if (widest < opt.minWidth) throw Unsupported("the common points of three patches: two of the three curves touch (no proof at the smallest box)");
    // (the two halves: the patch whose coordinate is halved is asked again over its half, the other two are kept)
    const double m = mid(B.x[wa]); B.j[wa / 2].forget();
    stack.push_back(B); stack.back().x[wa].hi = m; stack.push_back(B); stack.back().x[wa].lo = m;
  }
  std::vector<TriplePoint> out;
  for (const TriplePoint& r : roots) {
    bool outside = false, in = true; for (int a = 0; a < 6; ++a) { if (r.x[a].hi < 0 || r.x[a].lo > 1) outside = true; else if (!(r.x[a].lo > 0 && r.x[a].hi < 1)) in = false; }
    if (outside) continue;
    if (!in) throw Unsupported("the common points of three patches: one lies on an edge of a patch");
    out.push_back(r);
  }
  if (boxesOut) *boxesOut = boxes;
  return out;
}

// ---------------------------------------------------------------- whole surfaces: the curves across the seams of the patches
//
// Two surfaces, each a list of patches. The curve of every pair of patches is found as above; the pieces are then joined
// where they cross a seam. A seam is an edge that two patches of the same surface share (the same control points up to
// one common factor, in the same or in the opposite direction: exact rational comparison). The point where the curve
// crosses it was found twice, once from each side - as a root of the SAME system of equations (the edge curve against
// the other patch), so the two are one point as soon as the box of one lies inside the box in which the other is the
// only root. No two boxes are compared for equality on any other ground.
struct SurfacePiece { int a = 0, b = 0, curve = 0; bool reversed = false; };  // a curve of intersectPatches(A[a], B[b]), run backwards if reversed
struct SurfaceCurve { bool closed = false; std::vector<SurfacePiece> pieces; bool junction = false; };  // junction: open, both ends in points where curves end without being joined (SurfaceIntersection: flush faces)
struct SurfaceIntersection {
  std::vector<std::vector<PatchIntersection>> pairs;  // pairs[a][b]
  std::vector<SurfaceCurve> curves;
  // mate[a][b][node]: for a boundary node of pairs[a][b] on a seam, the same point as a node of another pair {a', b', node'}; {-1, -1, -1} otherwise
  std::vector<std::vector<std::vector<std::array<int, 3>>>> mate;
  int seamPoints = 0;                                  // points where a curve passes from one patch to the next
  int tubes = 0, boxes = 0;
  // A curve that runs along a seam (SsiCurve::seam >= 0) is found twice, once with each of the two patches that share
  // the seam. twin[a][b][curve] = {a', b', curve', the other runs the opposite way} (or {-1, ...}: an edge of the surface
  // itself). shadow[a][b][curve]: this one of the two is not used - its nodes have no mate and it is in no SurfaceCurve.
  std::vector<std::vector<std::vector<std::array<int, 4>>>> twin;
  std::vector<std::vector<std::vector<char>>> shadow;
  // coplanar[a][b]: both patches are flat and lie in one plane (exact). +1: X_s x X_t of the two point the same way,
  // -1: opposite ways; 0: not such a pair. Such a pair has no curves: where the two overlap, they overlap in a region,
  // whose outline is made of the curves along the seams of the two surfaces (a seam of one in the flat patch of the other).
  std::vector<std::vector<int>> coplanar;
  // blown[{a, b}]: the two patches as the pair was solved, where they are not A[a] and B[b] themselves - one of them has
  // a pole in the plane of the other, flat one, strictly inside it, and was replaced by nssi_detail::blownUp. The nodes
  // and curves of the pair are those of these two patches: the same curve in the same parameters, but whoever asks for
  // directions or normals at a node (the node in the pole above all) must ask these two.
  std::map<std::pair<int, int>, std::array<BezierPatch, 2>> blown;
  const BezierPatch& usedA(const std::vector<BezierPatch>& A, int a, int b) const { const auto it = blown.find({a, b}); return it == blown.end() ? A[(size_t)a] : it->second[0]; }
  const BezierPatch& usedB(const std::vector<BezierPatch>& B, int a, int b) const { const auto it = blown.find({a, b}); return it == blown.end() ? B[(size_t)b] : it->second[1]; }
  // poleNode[{a, b, node}]: the node is an end of a curve in such a pole: 4 * (0: of A[a], 1: of B[b]) + the side that is the pole.
  std::map<std::array<int, 3>, int> poleNode;
};

inline SurfaceIntersection intersectSurfaces(const std::vector<BezierPatch>& A, const std::vector<BezierPatch>& B, const SsiOptions& opt = SsiOptions(),
                                             const std::function<std::vector<SsiNode>(int a, int b)>& extras = nullptr) {
  using namespace nssi_detail;
  SurfaceIntersection R; const int nA = (int)A.size(), nB = (int)B.size();
  R.pairs.assign(nA, std::vector<PatchIntersection>(nB));

  // the seams of each surface: for every (patch, side) its partner (patch, side) and whether the two run the same way
  struct Mate { int patch = -1, side = -1; bool same = false; };
  auto seams = [](const std::vector<BezierPatch>& S) {
    std::vector<std::array<Mate, 4>> m(S.size());
    std::vector<std::vector<H4>> c;
    for (const BezierPatch& p : S) for (int k = 0; k < 4; ++k) c.push_back(nsolid_detail::side(p, k));
    for (size_t i = 0; i < c.size(); ++i) {
      if (nsolid_detail::isPoint(c[i])) continue;
      int found = 0;
      for (size_t j = 0; j < c.size(); ++j) {
        if (j == i || nsolid_detail::isPoint(c[j])) continue;
        const bool same = nsolid_detail::sameCurve(c[i], c[j]), opposite = nsolid_detail::sameCurve(c[i], nsolid_detail::reversed(c[j]));
        if (!same && !opposite) continue;
        if (++found > 1) throw Unsupported("the intersection of two surfaces: an edge shared by more than two patches");
        m[i / 4][i % 4] = Mate{(int)(j / 4), (int)(j % 4), same};
      }
    }
    return m;
  };
  const std::vector<std::array<Mate, 4>> mA = seams(A), mB = seams(B);
  // Where a seam of A crosses a seam of B, four pairs of patches meet in one point. The crossings of the two seam curves
  // are computed once, on one chosen side of each seam, and handed to each of the pairs in its own edges' parameters:
  // the same number means the same point.
  std::map<std::pair<int, int>, std::vector<EdgeCross>> crossings; int crossCount = 0;
  std::vector<FlatPatch> flA, flB;  // which patches are flat
  for (const BezierPatch& p : A) flA.push_back(flatPatch(p)); for (const BezierPatch& p : B) flB.push_back(flatPatch(p));
  std::vector<FlatQuad> fqA, fqB;  // ... and which of those are convex quadrilaterals with a bilinear chart (flatPair)
  for (size_t p = 0; p < A.size(); ++p) fqA.push_back(flatQuad(A[p], flA[p])); for (size_t p = 0; p < B.size(); ++p) fqB.push_back(flatQuad(B[p], flB[p]));
  // (edgeOnPlane) per patch: the planes of its flat neighbours in which it has that one side and which it leaves there to one side only
  struct RimPlane { V3 n; Q d; int sign; };
  auto rimPlanesOf = [&](const std::vector<BezierPatch>& S, const std::vector<FlatPatch>& fl, const std::vector<std::array<Mate, 4>>& m) {
    std::vector<std::vector<RimPlane>> out(S.size());
    for (size_t p = 0; p < S.size(); ++p) for (int k = 0; k < 4; ++k) {
      const Mate& t = m[p][(size_t)k]; if (t.patch < 0 || !fl[(size_t)t.patch].flat) continue;
      const FlatPatch& f = fl[(size_t)t.patch]; const SideOnPlane in = sideOnPlane(S[p], k, f.n, f.d);
      if (in.on && in.crossing != 0 && in.strip == Q(1)) out[p].push_back(RimPlane{f.n, f.d, in.crossing});
    }
    return out;
  };
  std::vector<std::vector<RimPlane>> rimPlanesA, rimPlanesB;
  // ... and which sides are, control point for control point, a side of a patch of the other surface
  std::vector<std::array<bool, 4>> sharedA(A.size(), std::array<bool, 4>{false, false, false, false}), sharedB(B.size(), std::array<bool, 4>{false, false, false, false});
  if (opt.edgeOnPlane) {
    rimPlanesA = rimPlanesOf(A, flA, mA); rimPlanesB = rimPlanesOf(B, flB, mB);
    std::vector<std::array<std::vector<H4>, 4>> sa(A.size()), sb(B.size());
    for (size_t p = 0; p < A.size(); ++p) for (int k = 0; k < 4; ++k) sa[p][(size_t)k] = nsolid_detail::side(A[p], k);
    for (size_t p = 0; p < B.size(); ++p) for (int k = 0; k < 4; ++k) sb[p][(size_t)k] = nsolid_detail::side(B[p], k);
    auto near = [](const H4& x, const H4& y) { for (int c = 0; c < 3; ++c) { const double u = x[c].toDouble() / x[3].toDouble(), v = y[c].toDouble() / y[3].toDouble(); if (std::fabs(u - v) > 1e-6 * (1 + std::fabs(u))) return false; } return true; };  // (a sieve)
    for (size_t p = 0; p < A.size(); ++p) for (int k = 0; k < 4; ++k) for (size_t q2 = 0; q2 < B.size(); ++q2) for (int k2 = 0; k2 < 4; ++k2) {
      const std::vector<H4>& x = sa[p][(size_t)k]; const std::vector<H4>& y = sb[q2][(size_t)k2];
      if (x.size() != y.size() || nsolid_detail::isPoint(x) || !((near(x.front(), y.front()) && near(x.back(), y.back())) || (near(x.front(), y.back()) && near(x.back(), y.front())))) continue;
      if (nsolid_detail::sameCurve(x, y) || nsolid_detail::sameCurve(x, nsolid_detail::reversed(y))) sharedA[p][(size_t)k] = sharedB[q2][(size_t)k2] = true;
    }
  }
  // (poles in flat patches of the other surface - see nssi_detail::blownUp. PoleHit: a pole of surface `which` (0: A,
  // 1: B) strictly inside the flat patch `flat` of the other; ends: the ends of curves in it, as (a, b, node).)
  struct PoleEnd { int a, b, node; };
  struct PoleHit { int which, flat; V3 X; std::vector<PoleEnd> ends; int edges = 0; };
  struct BlownPole { int which, k, hit; };
  std::vector<PoleHit> poleHits; std::map<std::pair<int, int>, std::vector<BlownPole>> blownPoles;
  R.coplanar.assign(nA, std::vector<int>(nB, 0));
  for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) {
    if (!flA[a].flat || !flB[b].flat || !isZero(cross(flA[a].n, flB[b].n))) continue;
    int k = 0; while (flA[a].n[k].sign() == 0) ++k;
    const Q lam = flB[b].n[k] / flA[a].n[k]; if (flB[b].d != lam * flA[a].d) continue;  // parallel planes
    R.coplanar[a][b] = lam.sign() * flA[a].orient * flB[b].orient;
  }
  auto canon = [](const std::vector<std::array<Mate, 4>>& m, int p, int sd, bool& same) { const Mate& t = m[p][sd]; const int me = 4 * p + sd, other = t.patch < 0 ? me : 4 * t.patch + t.side; same = other >= me || t.same; return std::min(me, other); };
  for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) {
    SsiOptions o = opt;
    o.edgeCrossings = [&, a, b](int sP, int sQ) {
      bool sameA = true, sameB = true; const int ca = canon(mA, a, sP, sameA), cb = canon(mB, b, sQ, sameB);
      auto it = crossings.find({ca, cb});
      if (it == crossings.end()) {
        std::vector<EdgeCross> xs = edgeCrossings(nsolid_detail::side(A[ca / 4], ca % 4), nsolid_detail::side(B[cb / 4], cb % 4));
        for (EdgeCross& x : xs) x.id = crossCount++;
        it = crossings.emplace(std::make_pair(ca, cb), xs).first;
      }
      std::vector<EdgeCross> out = it->second;
      for (EdgeCross& x : out) { if (!sameA) { x.tauP = Iv{lower(1.0 - x.tauP.hi), upper(1.0 - x.tauP.lo)}; x.endP = -x.endP; } if (!sameB) { x.tauQ = Iv{lower(1.0 - x.tauQ.hi), upper(1.0 - x.tauQ.lo)}; x.endQ = -x.endQ; } }
      return out;
    };
    if (extras) o.extraNodes = extras(a, b);
    o.known.reset();  // (a front is of one pair of patches)
    // a side of one of the two in the other, flat one: solved without the search (seamPair), or not such a pair
    // (where seamPair refuses - a pole on the plane, an end it cannot place - the general search is asked: it proves an edge
    // on the other patch by itself (seamRun), flat or not, or refuses in its turn)
    bool flatDone = false;
    if (R.coplanar[a][b] != 0) { R.pairs[a][b] = PatchIntersection(); continue; }
    if (opt.noCurve && opt.noCurve(a, b)) { R.pairs[a][b] = PatchIntersection(); continue; }  // (proved by the caller to have no common point)
    // A pole of one of the two in the plane of the other, flat one, strictly inside that patch: the pair is solved with
    // the patch blown up at the pole (blownUp: the same curve in the same parameters, the pole an ordinary side).
    // (A pole on the outline of the flat patch, or a flat patch that is no quadrilateral: as before - the search refuses it.)
    BezierPatch PA = A[a], PB = B[b]; bool blownPair = false;
    if (opt.edgeOnPlane) for (int which = 0; which < 2; ++which) {
      const FlatPatch& fo = which ? flA[a] : flB[b]; const FlatPatch& fown = which ? flB[b] : flA[a];
      if (!fo.flat || fown.flat) continue;
      for (int k = 0; k < 4; ++k) {
        BezierPatch& own = which ? PB : PA;
        if (!poleInPlane(own, k, fo.n, fo.d)) continue;
        const V3 X = fromH(nsolid_detail::side(own, k).front());
        // (the pole in the plane but off the flat patch: blown up all the same - the side of the patch that runs from
        // the pole in the plane, a meridian, can then be solved as an edge in a flat patch; no curve ends in the pole)
        const int where = pointInFlat(which ? fqA[a] : fqB[b], X); if (where != 1 && where != -1) continue;
        own = blownUp(own, k, fo.n, fo.d); blownPair = true; if (where < 0) continue;
        const int flat = which ? a : b; int hit = -1;
        for (size_t h = 0; h < poleHits.size(); ++h) if (poleHits[h].which == which && poleHits[h].flat == flat && cmpV(poleHits[h].X, X) == 0) hit = (int)h;
        if (hit < 0) { hit = (int)poleHits.size(); { PoleHit ph; ph.which = which; ph.flat = flat; ph.X = X; poleHits.push_back(ph); } }
        blownPoles[{a, b}].push_back(BlownPole{which, k, hit});
      }
    }
    if (blownPair) R.blown[{a, b}] = {PA, PB};
    // (two patches on the two sides of one plane, each with one side in it and meeting it nowhere else - the walls of
    // two solids stacked on one another, flat or curved: they can meet only where those two sides do. No curve.)
    if (opt.edgeOnPlane) {
      bool apartByPlane = false;
      for (int which = 0; which < 2 && !apartByPlane; ++which) for (const RimPlane& rp : (which ? rimPlanesB[b] : rimPlanesA[a])) {
        const BezierPatch& other = which ? A[a] : B[b];
        for (int k2 = 0; k2 < 4 && !apartByPlane; ++k2) {
          const std::vector<H4> c = nsolid_detail::side(other, k2); if (nsolid_detail::isPoint(c)) continue;
          bool off = false; for (const H4& h : c) { const Z g = zOf(rp.n[0]) * zOf(h[0]) + zOf(rp.n[1]) * zOf(h[1]) + zOf(rp.n[2]) * zOf(h[2]) - zOf(rp.d) * zOf(h[3]); if (!hasZero(g)) { off = true; break; } }
          if (off) continue;
          const SideOnPlane in = sideOnPlane(other, k2, rp.n, rp.d);
          if (in.on && in.crossing == -rp.sign && in.strip == Q(1)) apartByPlane = true;
        }
        if (apartByPlane) break;
      }
      if (apartByPlane) { R.pairs[a][b] = PatchIntersection(); continue; }
    }
    // (two flat polygons in two planes that do not meet, or touch in one point only: no curve - exactly, without the search)
    if (opt.edgeOnPlane && flA[a].flat && flB[b].flat && flatTouch(A[a], B[b], flA[a], flB[b])) { R.pairs[a][b] = PatchIntersection(); continue; }  // two flat patches in one plane: no curve (see SurfaceIntersection::coplanar)
    // (two flat quadrilaterals that meet along no side of either: their segment exactly, with what each end is on each patch)
    // (... and along a side of one: the arc of that side in the other patch, exactly)
    bool exactExtras = true; for (const SsiNode& e : o.extraNodes) if (!e.exact) exactExtras = false;  // (points of flat patches of third solids: flatTriple)
    if (opt.edgeOnPlane && fqA[a].ok && fqB[b].ok && exactExtras) {
      const FlatFlat ff = flatFlat(fqA[a], fqB[b]); PatchIntersection fx; bool done = false;
      if (ff.kind != 2) done = flatPair(A[a], B[b], fqA[a], fqB[b], ff, o, fx);
      else {
        bool rimP[4], rimQ[4];
        for (int sd = 0; sd < 4; ++sd) { rimP[sd] = mA[a][sd].patch >= 0 && R.coplanar[mA[a][sd].patch][b] != 0; rimQ[sd] = mB[b][sd].patch >= 0 && R.coplanar[a][mB[b][sd].patch] != 0; }
        done = flatAlongPair(A[a], B[b], flA[a], flB[b], fqA[a], fqB[b], ff, rimP, rimQ, o, fx);
      }
      if (done) { R.pairs[a][b] = fx; continue; }
      if (!o.extraNodes.empty()) throw BoolError("internal", "intersectSurfaces: exact points given for two flat patches that are not solved exactly");
    }
    // (a patch whose neighbour across a side lies in the plane of the other, flat patch: that side ends on the plane, the
    // surface does not cross it there. The general search proves such an edge; seamPair is for edges where the surface crosses.)
    bool besideFlat = false;
    for (int sd = 0; sd < 4; ++sd) { if (mA[a][sd].patch >= 0 && R.coplanar[mA[a][sd].patch][b] != 0) besideFlat = true; if (mB[b][sd].patch >= 0 && R.coplanar[a][mB[b][sd].patch] != 0) besideFlat = true; }
    if (!besideFlat && opt.edgeOnPlane && (flA[a].flat || flB[b].flat)) { try { flatDone = seamPair(PA, PB, flA[a], flB[b], o, R.pairs[a][b]); } catch (const Unsupported&) { R.pairs[a][b] = PatchIntersection(); flatDone = false; } }
    // (the rim of a flush face against the other solid's flat face: its arcs exactly, also where a vertex of one solid lies on an edge of the other)
    if (besideFlat && opt.edgeOnPlane && (flA[a].flat || flB[b].flat)) {
      bool rimP[4], rimQ[4];
      for (int sd = 0; sd < 4; ++sd) { rimP[sd] = mA[a][sd].patch >= 0 && R.coplanar[mA[a][sd].patch][b] != 0; rimQ[sd] = mB[b][sd].patch >= 0 && R.coplanar[a][mB[b][sd].patch] != 0; }
      o.sharedEdge = [&, a, b](int which, int k) { return which ? sharedB[b][(size_t)k] : sharedA[a][(size_t)k]; };
      PatchIntersection rp; if (rimPair(A[a], B[b], flA[a], flB[b], o, rimP, rimQ, rp)) { R.pairs[a][b] = rp; flatDone = true; }
    }
    if (!flatDone) R.pairs[a][b] = intersectPatches(PA, PB, o);
    R.tubes += R.pairs[a][b].tubes; R.boxes += R.pairs[a][b].boxes;
  }
  // A curve that is a side of a patch (edgeOnPlane) was found twice: from the two patches along that side. The surface
  // must cross the flat patch there - the two patches on opposite sides of it - or it only touches it along the edge:
  // refused. One of the two copies (the one of the patch that names the seam) is joined to the other curves; the other
  // is kept for its own patch's map and marked (shadow), each of its nodes pointing to the node it is (twin).
  std::map<long long, std::array<int, 3>> twin;  // (pair, node) of a shadow -> the node it is
  auto nkey = [&](int a, int b, int node) { return ((long long)a * nB + b) * 1000000LL + node; };
  if (opt.edgeOnPlane) for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) for (int c = 0; c < (int)R.pairs[a][b].curves.size(); ++c) {
    SsiCurve& cv = R.pairs[a][b].curves[c]; if (cv.seamOf < 0) continue;
    const bool ofA = cv.seamOf == 0; const Mate mt = ofA ? mA[a][cv.seamSide] : mB[b][cv.seamSide];
    const char* const pre = "the intersection of two surfaces: an edge of a patch lies in a flat patch of the other surface; ";
    if (mt.patch < 0) throw Unsupported(std::string(pre) + "it is an edge of the surface itself");
    const int a2 = ofA ? mt.patch : a, b2 = ofA ? b : mt.patch; PatchIntersection& I2 = R.pairs[a2][b2];
    if (a2 == a && b2 == b) throw Unsupported(std::string(pre) + "the patch meets itself along that edge");
    // the same point of the two copies: the same crossing of the same two seams, or the same corner (on the same side of the flat patch)
    const std::vector<BezierPatch>& Own = ofA ? A : B;
    auto cornerOf = [&](int pch, const SsiNode& x) { const BezierPatch& q = Own[pch]; const int o0 = ofA ? 0 : 2; return q.at(x.x[o0].lo > 0.5 ? q.du : 0, x.x[o0 + 1].lo > 0.5 ? q.dv : 0); };
    auto sameNode = [&](const SsiNode& x, int px, const SsiNode& y, int py) {
      if (x.exact && y.exact) return cmpV(x.X, y.X) == 0;  // (two flat patches: the rational point)
      if (x.cross >= 0 || y.cross >= 0) return x.cross == y.cross;
      if (x.cross != y.cross || !nsolid_detail::samePoint(cornerOf(px, x), cornerOf(py, y))) return false;
      return x.cross == -2 || (x.coord2 == y.coord2 && x.side2 == y.side2);
    };
    int hit = -1; bool turned = false;
    for (int c2 = 0; c2 < (int)I2.curves.size(); ++c2) {
      const SsiCurve& o = I2.curves[c2]; if (o.seamOf != cv.seamOf || o.seamSide != mt.side) continue;
      const SsiNode &x0 = R.pairs[a][b].nodes[cv.nodes.front()], &x1 = R.pairs[a][b].nodes[cv.nodes.back()], &y0 = I2.nodes[o.nodes.front()], &y1 = I2.nodes[o.nodes.back()];
      const bool same = sameNode(x0, ofA ? a : b, y0, mt.patch) && sameNode(x1, ofA ? a : b, y1, mt.patch), opposite = sameNode(x0, ofA ? a : b, y1, mt.patch) && sameNode(x1, ofA ? a : b, y0, mt.patch);
      if (!same && !opposite) continue;
      if (hit >= 0) throw BoolError("internal", "intersectSurfaces: an edge in a flat patch found more than twice");
      hit = c2; turned = !same;
    }
    if (hit < 0) throw Unsupported(std::string(pre) + "the patch across the edge does not have it the same way (it meets the plane again, or touches it)");
    // (the two patches along the edge on one side of the flat patch: the surface touches it along the edge. The chord is
    // kept - it is where the result may meet itself - and marked: beside it the flat patch is outside the other solid on both sides.)
    if (I2.curves[hit].seamSign == cv.seamSign) cv.touching = true;
    const int me = 4 * (ofA ? a : b) + cv.seamSide, other = 4 * mt.patch + mt.side;
    if (me < other) continue;  // this copy is the one that is joined
    cv.shadow = true;
    for (int e = 0; e < 2; ++e) { const int n = e ? cv.nodes.back() : cv.nodes.front(); R.pairs[a][b].nodes[n].seam = 2; const SsiCurve& o = I2.curves[hit]; twin[nkey(a, b, n)] = {a2, b2, (e != 0) != turned ? o.nodes.back() : o.nodes.front()}; }
  }
  // a boundary node of a pair: the side of the patch it lies on (as nsolid_detail::side counts them) and the edge's own parameter
  auto sideOf = [](const SsiNode& n) { const int c = n.coord % 2; return c == 0 ? (n.side ? 1 : 3) : (n.side ? 2 : 0); };

  // the curves along seams: each is found in the two pairs on the two sides of its seam. The pair with the smaller patch keeps it.
  R.twin.assign(nA, std::vector<std::vector<std::array<int, 4>>>(nB)); R.shadow.assign(nA, std::vector<std::vector<char>>(nB));
  std::vector<std::vector<std::vector<char>>> nodeShadow(nA, std::vector<std::vector<char>>(nB));
  auto sideIn = [](int coord, int side) { return coord % 2 == 0 ? (side ? 1 : 3) : (side ? 2 : 0); };
  for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) { R.twin[a][b].assign(R.pairs[a][b].curves.size(), std::array<int, 4>{-1, -1, -1, 0}); R.shadow[a][b].assign(R.pairs[a][b].curves.size(), 0); nodeShadow[a][b].assign(R.pairs[a][b].nodes.size(), 0); }
  for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) {
    const PatchIntersection& I = R.pairs[a][b];
    for (int c = 0; c < (int)I.curves.size(); ++c) {
      const SsiCurve& cv = I.curves[c]; if (cv.seam < 0) continue;
      const int coord = cv.seam / 2, side = cv.seam % 2; const bool onA = coord < 2; const int base = onA ? 0 : 2, tc = base + (coord % 2 == 0 ? 1 : 0);
      const Mate mt = onA ? mA[a][sideIn(coord, side)] : mB[b][sideIn(coord, side)];
      if (mt.patch < 0 || mt.patch == (onA ? a : b)) continue;  // an edge of the surface itself
      const int a2 = onA ? mt.patch : a, b2 = onA ? b : mt.patch;
      if (R.coplanar[a2][b2] != 0) continue;  // the patch across the seam lies in the other patch's plane: the curve is found from this side only
      const int fixedC = base + (mt.side % 2 == 0 ? 1 : 0), fixedSide = (mt.side == 1 || mt.side == 2) ? 1 : 0, freeM = base + (mt.side % 2 == 0 ? 0 : 1);
      // the middle of this piece in the other patch's coordinate along the edge (the edge's own parameter: side 0, 1 up; 2, 3 down)
      const int sd = sideIn(coord, side); const double msT = 0.5 * (mid(zOf(I.nodes[cv.nodes.front()].x[tc])) + mid(zOf(I.nodes[cv.nodes.back()].x[tc])));  // (between its two ends: a short piece may have no sample of its own)
      double tau = sd < 2 ? msT : 1.0 - msT; if (!mt.same) tau = 1.0 - tau; const double back = mt.side < 2 ? tau : 1.0 - tau;
      const bool opposite = (sd < 2) != (mt.side < 2) ? mt.same : !mt.same;  // the other patch's coordinate runs against this one's along the edge
      const PatchIntersection& I2 = R.pairs[a2][b2]; int hit = -1;
      for (int c2 = 0; c2 < (int)I2.curves.size(); ++c2) {
        const SsiCurve& o = I2.curves[c2]; if (o.seam != 2 * fixedC + fixedSide) continue;
        const double lo = I2.nodes[o.nodes.front()].x[freeM].lo, hi = I2.nodes[o.nodes.back()].x[freeM].hi;
        if (back > lo && back < hi) { if (hit >= 0) throw BoolError("internal", "intersectSurfaces: a curve along a seam found twice on the other side"); hit = c2; }
      }
      if (hit < 0) throw Unsupported("the intersection of two surfaces: a curve along a seam is missing in the patch on the other side of the seam");
      R.twin[a][b][c] = {a2, b2, hit, opposite ? 1 : 0};
      if ((onA ? a : b) > mt.patch) { R.shadow[a][b][c] = 1; for (int n : cv.nodes) nodeShadow[a][b][n] = 1; }
    }
  }

  // the ends of the open curves, as (pair, node); joined across seams
  struct EndRef { int a, b, node; };
  auto key = [&](int a, int b, int node) { return ((long long)a * nB + b) * 1000000LL + node; };
  std::map<long long, EndRef> partner;
  auto touchingEnd = [](const PatchIntersection& I, int n) { for (const SsiCurve& tc : I.curves) if (tc.seamOf >= 0 && tc.touching && (tc.nodes.front() == n || tc.nodes.back() == n)) return true; return false; };
  std::set<long long> junctions;  // ends of curves in points where more than two curves meet, or a vertex of one solid lies on an edge of the other: joined to nothing
  for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) {
    const PatchIntersection& I = R.pairs[a][b];
    for (int n = 0; n < (int)I.nodes.size(); ++n) {
      const SsiNode& nd = I.nodes[n]; if (nd.kind != 0 || nodeShadow[a][b][n]) continue;
      if (nd.seam == 2) continue;  // (a shadow: not joined)
      // An end of a curve in a pole that lies in the other, flat patch (the pair was solved with the patch blown up
      // there: the node lies on the side that was the pole). The curve goes on in the one other end in the same pole -
      // of this or of another patch around it. Joined below, when all of them are known.
      { int hit = -1, of = 0; const auto bp = blownPoles.find({a, b});
        if (bp != blownPoles.end()) for (const BlownPole& q : bp->second) {
          const int c = (q.which ? 2 : 0) + (q.k % 2 == 0 ? 1 : 0), e = (q.k == 1 || q.k == 2) ? 1 : 0;
          if (nd.kind == 0 && ((nd.coord == c && nd.side == e) || (nd.coord2 == c && nd.side2 == e))) { hit = q.hit; of = q.which * 4 + q.k; }
        }
        // (An edge of the patch that lies in the plane and ends in the pole - a meridian in the cutting plane - is an
        // end of the kind below: an edge in a flat patch that ends inside it, and goes on in the one other such edge
        // around the same corner. Only counted here.)
        if (hit >= 0 && nd.seam == 1 && nd.cross == -2) ++poleHits[(size_t)hit].edges;
        else if (hit >= 0) {
          if (nd.cross != -1 || nd.seam != 0 || nd.coord2 >= 0) throw Unsupported("the intersection of two surfaces: a pole of a patch lies in a flat patch of the other surface, and the curve of the two reaches it along a seam that is not in the plane");
          poleHits[(size_t)hit].ends.push_back(PoleEnd{a, b, n}); R.poleNode[{a, b, n}] = of; continue;
        } }
      if (nd.seam == 1) {
        // An end of a curve that is a side of a patch, lying in a flat patch of the other surface. Where it goes on:
        const char* const pre = "the intersection of two surfaces: an edge of a patch lies in a flat patch of the other surface; ";
        const bool ofA = nd.coord < 2;  // (coord is the fixed coordinate of the patch whose side the curve is)
        const std::vector<BezierPatch>& Own = ofA ? A : B; const int own = ofA ? a : b, o0 = ofA ? 0 : 2;
        auto sideIn = [](int coord, int side) { return coord % 2 == 0 ? (side ? 1 : 3) : (side ? 2 : 0); };
        auto cornerOf = [&](int pch, const SsiNode& x) { const BezierPatch& q = Own[pch]; return q.at(x.x[o0].lo > 0.5 ? q.du : 0, x.x[o0 + 1].lo > 0.5 ? q.dv : 0); };
        std::vector<EndRef> hits;
        // (two flat patches: the edge leaves the flat patch through one of its corners, or ends in one. A point of the
        // outline of both patches: nothing is followed through it.)
        if (nd.cross == -10 || nd.cross == -11) { junctions.insert(key(a, b, n)); continue; }
        if (nd.cross >= 0) {
          // it crosses a side of the flat patch: in the pair across that side - the next flat patch in the same plane
          // (another such curve), or a patch that leaves the plane (an ordinary curve, in the patch of this surface
          // on that side of the plane). The same crossing of the same two seams: the same number.
          const int cA = nd.coord < 2 ? nd.coord : nd.coord2, eA = nd.coord < 2 ? nd.side : nd.side2, cB = nd.coord < 2 ? nd.coord2 : nd.coord, eB = nd.coord < 2 ? nd.side2 : nd.side;
          const Mate ma = mA[a][sideIn(cA, eA)], mb = mB[b][sideIn(cB, eB)];
          if (ma.patch < 0 || mb.patch < 0) continue;
          std::vector<std::pair<int, int>> prs;
          for (int pa : {a, ma.patch}) for (int pb : {b, mb.patch}) if (std::find(prs.begin(), prs.end(), std::make_pair(pa, pb)) == prs.end()) prs.push_back({pa, pb});
          for (const auto& pr : prs) { const PatchIntersection& I2 = R.pairs[pr.first][pr.second];
            for (int m = 0; m < (int)I2.nodes.size(); ++m) { const SsiNode& md = I2.nodes[m]; if (md.kind != 0 || md.seam == 2 || md.cross != nd.cross || (pr.first == a && pr.second == b && m == n)) continue; hits.push_back(EndRef{pr.first, pr.second, m}); } }
          // (an edge that touches the flat patch and leaves it through a side: beyond that side the two patches along
          // the edge cut the next patch in two curves that start in this point. A junction - the edge's chord goes on in neither.)
          if (hits.size() == 2 && touchingEnd(I, n)) { junctions.insert(key(a, b, n)); continue; }
          // (... and nothing starts there when the two patches stay outside the next patch: the end is a point of the
          // edge's own patches only - for the flat patch it is passed over like a copy)
          if (hits.empty() && touchingEnd(I, n)) { junctions.insert(key(a, b, n)); R.pairs[a][b].nodes[n].seam = 2; continue; }
          if (hits.size() != 1) throw Unsupported(std::string(pre) + "where the edge leaves the flat patch, the curve does not go on in one way (the next patch touches the plane, or more surfaces meet there)");
        } else if (nd.cross == -2) {
          // the end of the edge inside the flat patch: the next edge around that corner that lies in the plane, or an
          // ordinary curve that starts in that corner
          for (int p2 = 0; p2 < (int)Own.size(); ++p2) {
            if (p2 == own) continue;
            const PatchIntersection& I2 = ofA ? R.pairs[p2][b] : R.pairs[a][p2];
            for (int m = 0; m < (int)I2.nodes.size(); ++m) {
              const SsiNode& md = I2.nodes[m]; if (md.kind != 0 || md.seam == 2 || md.cross != -2 || (md.coord < 2) != ofA) continue;
              const BezierPatch& q = Own[p2]; const int cu = md.coord % 2 == 0 ? md.side : md.side2, cv = md.coord % 2 == 0 ? md.side2 : md.side;
              if (!nsolid_detail::samePoint(q.at(cu ? q.du : 0, cv ? q.dv : 0), cornerOf(own, nd))) continue;
              if (touchingEnd(I2, m)) continue;  // (the end of an edge that only touches the flat patch: no chord, nothing goes on in it)
              hits.push_back(ofA ? EndRef{p2, b, m} : EndRef{a, p2, m});
            }
          }
          // (an edge that touches the flat patch and ends inside it: nothing goes on in it - whatever else ends in that
          // point: the curves of the patches beside it go on into each other. A reflex edge of a solid in a wall of the other.)
          if (touchingEnd(I, n)) { junctions.insert(key(a, b, n)); continue; }
          if (hits.size() != 1) throw Unsupported(std::string(pre) + "at its end inside the flat patch the curve does not go on in one way (the surface touches the plane beyond, or more than two edges in the plane meet there)");
        } else {
          // the end of the edge on a side of the flat patch: the next edge, in the next flat patch (in the same plane)
          const int cF = nd.coord2, eF = nd.side2; const Mate mf = ofA ? mB[b][sideIn(cF, eF)] : mA[a][sideIn(cF, eF)];
          if (mf.patch < 0) continue;
          for (int p2 = 0; p2 < (int)Own.size(); ++p2) {
            if (p2 == own) continue;
            const PatchIntersection& I2 = ofA ? R.pairs[p2][mf.patch] : R.pairs[mf.patch][p2];
            for (int m = 0; m < (int)I2.nodes.size(); ++m) {
              const SsiNode& md = I2.nodes[m]; if (md.kind != 0 || md.seam != 1 || md.cross != -3 || (md.coord < 2) != ofA) continue;
              if (!nsolid_detail::samePoint(cornerOf(p2, md), cornerOf(own, nd))) continue;
              hits.push_back(ofA ? EndRef{p2, mf.patch, m} : EndRef{mf.patch, p2, m});
            }
          }
          // (none: the flat patch across that side is not one of this kind - a face flush with this surface's own flat
          // face, or one the edge only ends on. The point is then a junction; what should go on there and does not is
          // refused by the pair it belongs to, or shows as a solid that does not close.)
          if (hits.empty()) {
            junctions.insert(key(a, b, n));
            // (an edge that only touches: its end is a point of the flat patch's ring only if the rim of a flush face
            // ends there too, in the flat patch across the side - otherwise that patch knows no vertex there)
            if (touchingEnd(I, n)) {
              bool met = false;
              for (int p2 = 0; p2 < (int)Own.size() && !met; ++p2) { const PatchIntersection& I2 = ofA ? R.pairs[p2][mf.patch] : R.pairs[mf.patch][p2];
                for (const SsiNode& md : I2.nodes) if (md.kind == 0 && md.seamEnd && md.cross == -5 && nsolid_detail::samePoint(cornerOf(p2, md), cornerOf(own, nd))) { met = true; break; } }
              if (!met) R.pairs[a][b].nodes[n].seam = 2;
            }
            continue;
          }
          if (hits.size() != 1) throw Unsupported(std::string(pre) + "its end lies on a side of the flat patch, and the next edge does not go on in the flat patch across that side (a corner of a patch on an edge of the other surface)");
        }
        partner[key(a, b, n)] = hits[0];
        continue;
      }
      // (a vertex of one solid on an edge of the other, at the rim of a flush face: several curves end there, none is joined to another)
      if (nd.seamEnd && (nd.cross == -5 || nd.cross == -6 || nd.cross == -7)) { junctions.insert(key(a, b, n)); continue; }
      // (two flat patches: a corner of one on a side or in a corner of the other. The point lies on the outline of both
      // patches: for each it is a point of its ring, and no curve is followed through it.)
      if (nd.cross == -8 || nd.cross == -9) { junctions.insert(key(a, b, n)); continue; }
      if (nd.coord2 >= 0 && nd.cross == -2) {
        // a corner of a patch on the other surface: the curve goes on in another patch around that corner (the one that
        // it enters; found as the same point of the same system "the other patch passes through this rational point")
        const bool onA = nd.coord < 2; const std::vector<BezierPatch>& Own = onA ? A : B; const int own = onA ? a : b;
        auto cornerOf = [&](int pch, const SsiNode& x) -> const H4& { const BezierPatch& q = Own[pch]; const int cu = x.coord % 2 == 0 ? x.side : x.side2, cv = x.coord % 2 == 0 ? x.side2 : x.side; return q.at(cu ? q.du : 0, cv ? q.dv : 0); };
        const H4& X = cornerOf(own, nd); const int o0 = onA ? 2 : 0; int hitP = -1, hitN = -1;
        for (int p2 = 0; p2 < (int)Own.size(); ++p2) {
          const PatchIntersection& I2 = onA ? R.pairs[p2][b] : R.pairs[a][p2];
          for (int m = 0; m < (int)I2.nodes.size(); ++m) {
            // (the same patch: only another curve that ends in this corner - one that runs along a side of the patch)
            if (p2 == own && (m == n || !(nd.seamEnd || I2.nodes[m].seamEnd))) continue;
            if (onA ? nodeShadow[p2][b][m] : nodeShadow[a][p2][m]) continue;
            const SsiNode& md = I2.nodes[m]; if (md.kind != 0 || md.seam == 2 || md.cross != -2 || (md.coord < 2) != onA) continue;
            if (md.seam == 1 && touchingEnd(I2, m)) continue;  // (the end of an edge that only touches this patch: no curve to go on in)
            if (!nsolid_detail::samePoint(cornerOf(p2, md), X)) continue;
            if (!within(zOf(md.x[o0]), zOf(nd.unique[o0])) || !within(zOf(md.x[o0 + 1]), zOf(nd.unique[o0 + 1]))) continue;
            if (hitP >= 0) throw Unsupported("the intersection of two surfaces: a curve through a corner where it could go on in more than one patch");
            hitP = p2; hitN = m;
          }
        }
        if (hitP < 0) throw Unsupported("the intersection of two surfaces: a curve through a corner of a patch does not go on (an edge of the surface, or a patch that touches it there)");
        partner[key(a, b, n)] = onA ? EndRef{hitP, b, hitN} : EndRef{a, hitP, hitN};
        continue;
      }
      if (nd.coord2 >= 0) {  // a seam of A crosses a seam of B here: the curve goes on in the pair across both seams
        const int cA = nd.coord < 2 ? nd.coord : nd.coord2, eA = nd.coord < 2 ? nd.side : nd.side2, cB = nd.coord < 2 ? nd.coord2 : nd.coord, eB = nd.coord < 2 ? nd.side2 : nd.side;
        const Mate ma = mA[a][sideIn(cA, eA)], mb = mB[b][sideIn(cB, eB)];
        // (a curve along a seam ends here on the edge `coord` of the other surface, and goes on beyond that edge only)
        if (nd.seamEnd ? (nd.coord < 2 ? ma.patch < 0 : mb.patch < 0) : (ma.patch < 0 || mb.patch < 0)) continue;  // an edge of a surface itself: the curve ends here
        // the other end at this point: among the four pairs around it, the one other node at the same crossing (the
        // pair across both seams for a curve that crosses them; a pair across one seam where a curve runs along the other)
        // (Flush faces on the same side of their plane: the rims of the two faces cross here, and the two walls meet in
        // a curve that starts here - three curves end in this point. It is a junction: none of them is joined to another.)
        { int all = 0;
          for (int ia = 0; ia < 2; ++ia) for (int ib = 0; ib < 2; ++ib) {
            const int a2 = ia ? ma.patch : a, b2 = ib ? mb.patch : b; if (a2 < 0 || b2 < 0 || (ia && a2 == a) || (ib && b2 == b)) continue;
            const PatchIntersection& I2 = R.pairs[a2][b2];
            for (int m = 0; m < (int)I2.nodes.size(); ++m) if (I2.nodes[m].kind == 0 && I2.nodes[m].seam != 2 && I2.nodes[m].cross == nd.cross && I2.nodes[m].coord2 >= 0 && !nodeShadow[a2][b2][m]) ++all;
          }
          if (all >= 3) { junctions.insert(key(a, b, n)); continue; } }
        int hitA = -1, hitB = -1, hit = -1;
        for (int ia = 0; ia < 2; ++ia) for (int ib = 0; ib < 2; ++ib) {
          const int a2 = ia ? ma.patch : a, b2 = ib ? mb.patch : b; if (a2 < 0 || b2 < 0 || (ia && a2 == a) || (ib && b2 == b)) continue;
          const PatchIntersection& I2 = R.pairs[a2][b2];
          for (int m = 0; m < (int)I2.nodes.size(); ++m) {
            if (I2.nodes[m].kind != 0 || I2.nodes[m].seam == 2 || I2.nodes[m].cross != nd.cross || I2.nodes[m].coord2 < 0 || nodeShadow[a2][b2][m] || (a2 == a && b2 == b && m == n)) continue;
            const SsiNode& md = I2.nodes[m];  // (the same crossing: the same two seams, not only the same number)
            const int cA2 = md.coord < 2 ? md.coord : md.coord2, eA2 = md.coord < 2 ? md.side : md.side2, cB2 = md.coord < 2 ? md.coord2 : md.coord, eB2 = md.coord < 2 ? md.side2 : md.side;
            const Mate wantA = ia ? ma : Mate{a, sideIn(cA, eA), true}, wantB = ib ? mb : Mate{b, sideIn(cB, eB), true};
            if (sideIn(cA2, eA2) != wantA.side || sideIn(cB2, eB2) != wantB.side) continue;
            if (hit >= 0) throw Unsupported("the intersection of two surfaces: more than two curves end at a crossing of two seams");
            hitA = a2; hitB = b2; hit = m;
          }
        }
        if (hit < 0) throw BoolError("internal", "intersectSurfaces: a curve through a crossing of two seams does not go on");
        partner[key(a, b, n)] = EndRef{hitA, hitB, hit};
        continue;
      }
      const bool onA = nd.coord < 2; const int sd = sideOf(nd);
      const Mate mt = onA ? mA[a][sd] : mB[b][sd];
      if (mt.patch < 0) continue;  // an edge of the surface itself: the curve ends here
      // the point in the coordinates of the partner patch: the fixed coordinate exactly, the edge's parameter mapped
      const int base = onA ? 0 : 2, freeC = base + (nd.coord % 2 == 0 ? 1 : 0);
      // the edge's own parameter runs: side 0: s up, side 1: t up, side 2: s down, side 3: t down
      auto toTau = [](const Iv& x, int side) { return side < 2 ? Z{x.lo, x.hi} : Z{lower(1.0 - x.hi), upper(1.0 - x.lo)}; };
      Z tau = toTau(nd.x[freeC], sd); if (!mt.same) tau = Z{lower(1.0 - tau.hi), upper(1.0 - tau.lo)};
      const Z back = mt.side < 2 ? tau : Z{lower(1.0 - tau.hi), upper(1.0 - tau.lo)};
      Z want[4]; for (int c = 0; c < 4; ++c) want[c] = zOf(nd.x[c]);
      const int fixedC = base + (mt.side % 2 == 0 ? 1 : 0), fixedSide = (mt.side == 1 || mt.side == 2) ? 1 : 0, freeM = base + (mt.side % 2 == 0 ? 0 : 1);
      want[fixedC] = thin((double)fixedSide); want[freeM] = back;
      const int a2 = onA ? mt.patch : a, b2 = onA ? b : mt.patch;
      const PatchIntersection& I2 = R.pairs[a2][b2]; int hit = -1;
      for (int m = 0; m < (int)I2.nodes.size(); ++m) {
        const SsiNode& md = I2.nodes[m]; if (md.kind != 0 || md.coord2 >= 0 || md.coord != fixedC || md.side != fixedSide) continue;
        if (a2 == a && b2 == b && m == n) continue;
        bool in = true, off = false; for (int c = 0; c < 4; ++c) { if (!within(want[c], zOf(md.unique[c]))) in = false; if (apart(want[c], zOf(md.x[c]))) off = true; }
        if (in) { if (hit >= 0) throw BoolError("internal", "intersectSurfaces: a point on a seam found twice on the other side"); hit = m; }
        else if (!off) throw Unsupported("the intersection of two surfaces: two points on a seam cannot be told apart");
      }
      if (hit < 0) throw BoolError("internal", "intersectSurfaces: a point on a seam is missing on the other side");
      partner[key(a, b, n)] = EndRef{a2, b2, hit};
    }
  }
  // A pole strictly inside a flat patch of the other surface: the other surface passes through the pole, and the
  // curve of the two must pass through it once - two ends, each proved to arrive across the blown-up side. None: the
  // surfaces touch in that point (the apex of a cone standing on a plane). More: not a position that is handled.
  for (const PoleHit& h : poleHits) {
    if (h.ends.empty() && h.edges == 2) continue;  // (two edges in the plane, joined above)
    if (h.ends.size() != 2 || h.edges != 0) throw Unsupported("the intersection of two surfaces: a pole of a patch lies in a flat patch of the other surface, and the curve of the two does not pass through it exactly once (the surfaces touch in that point, or several curves meet there)");
    partner[key(h.ends[0].a, h.ends[0].b, h.ends[0].node)] = EndRef{h.ends[1].a, h.ends[1].b, h.ends[1].node};
    partner[key(h.ends[1].a, h.ends[1].b, h.ends[1].node)] = EndRef{h.ends[0].a, h.ends[0].b, h.ends[0].node};
  }
  for (const auto& kv : partner) { const EndRef& e = kv.second; const auto it = partner.find(key(e.a, e.b, e.node)); if (it == partner.end() || key(it->second.a, it->second.b, it->second.node) != kv.first) throw BoolError("internal", "intersectSurfaces: the two sides of a seam do not agree"); }
  R.seamPoints = (int)partner.size() / 2;
  R.mate.assign(nA, std::vector<std::vector<std::array<int, 3>>>(nB));
  for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) {
    R.mate[a][b].assign(R.pairs[a][b].nodes.size(), std::array<int, 3>{-1, -1, -1});
    for (int n = 0; n < (int)R.pairs[a][b].nodes.size(); ++n) { const auto it = partner.find(key(a, b, n)); if (it != partner.end()) R.mate[a][b][n] = {it->second.a, it->second.b, it->second.node}; }
    for (int n = 0; n < (int)R.pairs[a][b].nodes.size(); ++n) { const auto it = twin.find(nkey(a, b, n)); if (it != twin.end()) R.mate[a][b][n] = it->second; }  // (a shadow's node: the node it is)
  }

  // the curves: closed ones of single pairs as they are; the open ones chained through the seams
  std::map<long long, std::pair<int, bool>> curveAt;  // (pair, end node) -> (curve of that pair, is this its first node)
  for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) {
    const PatchIntersection& I = R.pairs[a][b];
    for (int c = 0; c < (int)I.curves.size(); ++c) {
      if (R.shadow[a][b][c] || I.curves[c].shadow) continue;
      if (I.curves[c].closed) { SurfaceCurve sc; sc.closed = true; sc.pieces.push_back(SurfacePiece{a, b, c, false}); R.curves.push_back(sc); continue; }
      curveAt[key(a, b, I.curves[c].nodes.front())] = {c, true}; curveAt[key(a, b, I.curves[c].nodes.back())] = {c, false};
    }
  }
  std::map<long long, char> used;  // (pair, curve)
  auto ckey = [&](int a, int b, int c) { return ((long long)a * nB + b) * 1000000LL + c; };
  // from the piece (a, b, c) leaving through its last node (or its first when reversed): the next piece, if the curve goes on
  auto chain = [&](SurfacePiece start, bool& closedOut) {
    std::vector<SurfacePiece> out; SurfacePiece cur = start; closedOut = false;
    for (;;) {
      out.push_back(cur); used[ckey(cur.a, cur.b, cur.curve)] = 1;
      const SsiCurve& c = R.pairs[cur.a][cur.b].curves[cur.curve];
      const int endNode = cur.reversed ? c.nodes.front() : c.nodes.back();
      const auto it = partner.find(key(cur.a, cur.b, endNode));
      if (it == partner.end()) return out;  // an edge of the surface
      const EndRef& e = it->second; const auto ct = curveAt.find(key(e.a, e.b, e.node));
      if (ct == curveAt.end()) throw BoolError("internal", "intersectSurfaces: a point on a seam without a curve");
      SurfacePiece nxt{e.a, e.b, ct->second.first, !ct->second.second};
      if (nxt.a == start.a && nxt.b == start.b && nxt.curve == start.curve) { if (nxt.reversed != start.reversed) throw BoolError("internal", "intersectSurfaces: a curve returns to its first piece backwards"); closedOut = true; return out; }
      if (used.count(ckey(nxt.a, nxt.b, nxt.curve))) throw BoolError("internal", "intersectSurfaces: a piece of a curve reached twice");
      cur = nxt;
    }
  };
  // open global curves first: start at pieces with an end on an edge of a surface
  for (int pass = 0; pass < 2; ++pass)
    for (int a = 0; a < nA; ++a) for (int b = 0; b < nB; ++b) {
      const PatchIntersection& I = R.pairs[a][b];
      for (int c = 0; c < (int)I.curves.size(); ++c) {
        if (I.curves[c].closed || R.shadow[a][b][c] || I.curves[c].shadow || used.count(ckey(a, b, c))) continue;
        const bool freeFront = !partner.count(key(a, b, I.curves[c].nodes.front())), freeBack = !partner.count(key(a, b, I.curves[c].nodes.back()));
        if (pass == 0 && !freeFront && !freeBack) continue;
        SurfaceCurve sc; bool closed = false;
        sc.pieces = chain(SurfacePiece{a, b, c, pass == 0 ? !freeFront : false}, closed); sc.closed = closed;
        if (pass == 0 && closed) throw BoolError("internal", "intersectSurfaces: a curve with an end closes");
        if (pass == 0) { const SurfacePiece& f = sc.pieces.front(); const SurfacePiece& l = sc.pieces.back();
          const SsiCurve& cf = R.pairs[f.a][f.b].curves[f.curve]; const SsiCurve& cl = R.pairs[l.a][l.b].curves[l.curve];
          sc.junction = junctions.count(key(f.a, f.b, f.reversed ? cf.nodes.back() : cf.nodes.front())) && junctions.count(key(l.a, l.b, l.reversed ? cl.nodes.front() : cl.nodes.back())); }
        if (pass == 1 && !closed) throw BoolError("internal", "intersectSurfaces: a curve without an end does not close");
        R.curves.push_back(sc);
      }
    }
  return R;
}

}  // namespace geonel::exact
