// mixed.hpp — stage 2 of curved-surface support.
//
// A B-rep with planar, cylindrical, spherical and conical faces, straight /
// conic-arc / closed-conic / quartic-arc edges and algebraic vertices, and the
// exact Boolean of
//
//        solids whose faces lie on planes, on cylinders, on spheres, and on cones
//
// (planar solids, finite cylinders, balls, cones and truncated cones, and any
// result of such Booleans). Cylinders and spheres may cross and touch each other
// in any way. Refused (BoolError "unsupported"): a cone together with a cylinder,
// a sphere or another cone in one operation (cones against planar solids only, so far).
//
// Every combinatorial decision is exact: the coordinates of a vertex are built
// on one real-algebraic number (AlgReal), and all predicates reduce to the
// sign of a rational expression in a single algebraic number.
//
// Degenerate contacts are handled, not refused: faces flush with a cap, planes
// tangent to a surface, edges lying on it or tangent to it, vertices on it,
// surfaces touching each other, several surfaces through one common curve.
// The method is the same as in the planar kernel: on every carrier surface
// (each plane, each cylinder, each sphere) the exact arrangement of all curves
// is built, each cell is classified by an exact sample point ("is the solid
// just below / just above here?"), and a result face is emitted where the two
// answers differ. Contacts of measure zero that do not bound a face (e.g. a
// hole that merely touches a face along a line) leave no edge in the result.
//
// Two parallel cylinders meet in at most two rulings, two spheres in a circle,
// two cylinders of equal radius with meeting axes in two ellipses. The
// coordinates are irrational, but these curves always lie in rational planes
// (radicalPlane, bisectorPlanes). Those are added as auxiliary planes, which
// turns curved x curved into the plane x curved case that is already handled.
// Other crossing cylinders meet in a quartic space curve (edges of kind Quartic).
#pragma once
#include <memory>
#include "curved.hpp"
#include "nurbs.hpp"
#include <chrono>
#include <unordered_map>

namespace geonel::exact {

// Points c + h*a + (radial part of length r), h0 <= h <= h1 (h in units of |a|).
struct CylinderSolid { Cylinder cyl; Q h0, h1; };
struct BallSolid { Sphere s; };  // a solid ball
// The part of the solid cone (apex v, opening along +a) with t0 <= (X-v).a / a.a <= t1; t0 = 0 gives a pointed cone.
struct ConeSolid { Cone cone; Q t0, t1; };
struct TorusSolid { Torus t; };  // a solid ring

struct ConicKey { int quad = 0; AlgReal x; };  // exact position on a circle / ellipse
inline bool keyLess(ConicKey& a, ConicKey& b) {
  if (a.quad != b.quad) return a.quad < b.quad;
  int c = AlgReal::cmp(a.x, b.x);
  return a.quad < 2 ? c > 0 : c < 0;
}
inline bool keyEq(ConicKey& a, ConicKey& b) { return a.quad == b.quad && AlgReal::cmp(a.x, b.x) == 0; }
// is p strictly inside the counter-clockwise arc from a to b?
inline bool keyBetween(ConicKey& a, ConicKey& p, ConicKey& b) {
  if (keyLess(a, b)) return keyLess(a, p) && keyLess(p, b);
  if (keyLess(b, a)) return keyLess(a, p) || keyLess(p, b);
  return !keyEq(p, a);
}
// key of the point base + t*dir (which must lie on the conic)
inline ConicKey makeKey(const Conic& k, const V3& base, const V3& dir, const AlgReal& t) {
  ConicKey r; r.x = t.affine(dot(base - k.center, k.u), dot(dir, k.u));
  int sx = r.x.sign(), sy = detail::signAffine(dot(base - k.center, k.w), dot(dir, k.w), t);
  r.quad = (sx > 0 && sy >= 0) ? 0 : (sx <= 0 && sy > 0) ? 1 : (sx < 0 && sy <= 0) ? 2 : 3;
  return r;
}
// A conic point (quadrant, rational x) strictly after keys[i] and before the next key.
inline std::pair<int, Q> sampleAfter(std::vector<ConicKey>& keys, size_t i, AlgReal& xmin, AlgReal& xmax) {
  AlgReal zero(Q(0)); const size_t n = keys.size();
  ConicKey& b = keys[i]; ConicKey& nx = keys[(i + 1) % n];
  bool same = n > 1 && nx.quad == b.quad && keyLess(b, nx);
  if (b.quad < 2) return {b.quad, AlgReal::between(same ? nx.x : (b.quad == 0 ? zero : xmin), b.x)};
  return {b.quad, AlgReal::between(b.x, same ? nx.x : (b.quad == 2 ? zero : xmax))};
}

enum class EKind { Line, Arc, Closed, Quartic, Toric };  // Toric: an arc of a curve on a torus (conic = index into MixedSolid::torics)  // Quartic: an arc of the curve in which two cylinders that are not parallel cross
struct HalfEdge {
  EKind kind = EKind::Line;
  int from = -1, to = -1;        // vertex ids (unused for Closed)
  bool hasCarrier = false;       // Line: lies on the rational line lp + s*ld (false for rulings of a cylinder or a cone)
  V3 lp, ld;                     // ruling of a cylinder: ld = its axis. Ruling of a cone (ray = true): lp = the apex, ld = its axis
  bool ray = false;
  int conic = -1;                // Arc / Closed: index into MixedSolid::conics
  bool rev = false;              // Arc / Closed: traversed against the conic's counter-clockwise sense
  ConicKey ka, kb;               // Arc: the geometric arc runs counter-clockwise from ka to kb
  int mid = -1;                  // Quartic: conic = index into MixedSolid::quartics; mid = a vertex strictly inside the arc
                                 // (it tells which of the arcs between `from` and `to` is meant, in any coordinates)
  int qo = -1, qsheet = 0;       // Quartic, inside a Boolean only: the other cylinder, and the sheet on the face's own cylinder
  signed char wedge = 0;         // only on edges along which a sheet was let into a solid (four faces meet there): the side of the
                                 // sheet on which the solid bounded by this face lies - faces with the same sign belong together
};
// The angle an arc sweeps, counter-clockwise from its first key to its second, given the difference of the two ends'
// angles in doubles. Where the two ends are apart the doubles say it; where they coincide in doubles - two different
// vertices closer than a double can tell (a plane 5e-19 below a vertex, real-model corpus 2026-12-03: the arc was taken
// for a whole turn and volume() was wrong by more than the solid) - the arc is either a sliver or all but a whole turn,
// and only the exact keys tell which: a sliver when the first comes before the second in the conic's own order.
inline double arcSweep(double delta, const HalfEdge& e) {
  const double TWO_PI = 6.283185307179586476925; double d = std::fmod(delta, TWO_PI); if (d > TWO_PI / 2) d -= TWO_PI; if (d <= -TWO_PI / 2) d += TWO_PI;
  if (std::fabs(d) > 1e-9) return d > 0 ? d : d + TWO_PI;
  // (The order starts anew where the last quadrant meets the first. Two ends that are one point in doubles and lie in
  // those two quadrants are on either side of that start: the arc from the last quadrant into the first is the sliver
  // across it, the one from the first into the last all but a whole turn - the opposite of what the order alone says.
  // A cut through the corners of a hexagonal socket of a real part had such a sliver, and it was taken for a turn.)
  ConicKey a = e.ka, b = e.kb;
  const bool across = (a.quad == 3 && b.quad == 0) || (a.quad == 0 && b.quad == 3);
  if (keyLess(a, b) != across && !keyEq(a, b)) return std::fabs(d);
  if (keyEq(a, b)) return TWO_PI;
  return TWO_PI - std::fabs(d);
}

inline HalfEdge reversedEdge(HalfEdge e) { std::swap(e.from, e.to); e.rev = !e.rev; return e; }

struct MVertex {
  std::array<AlgReal, 3> c;    // exact coordinates: rational, or all built on one root (one algebraic number)
  double p[3];
  bool boxed = false;          // (M5) the point is known only as a proved box (patch_boolean.hpp: the result of a Boolean of whole
                               // free-form solids): c repeats p, and nothing exact may be asked of the solid - it is refused as an operand
  // l0 + l . position: every predicate on a vertex is the sign or the order of such a number
  AlgReal lin(const Q& l0, const V3& l) const { return AlgReal::combine(l0, l[0], c[0], l[1], c[1], l[2], c[2]); }
};
// position of a vertex that lies on the conic
inline ConicKey makeKey(const Conic& k, const MVertex& v) {
  ConicKey r; r.x = v.lin(Q(0) - dot(k.center, k.u), k.u);
  int sx = r.x.sign(), sy = v.lin(Q(0) - dot(k.center, k.w), k.w).sign();
  r.quad = (sx > 0 && sy >= 0) ? 0 : (sx <= 0 && sy > 0) ? 1 : (sx < 0 && sy <= 0) ? 2 : 3;
  return r;
}
struct MFace {
  bool planar = true;
  Plane pl;              // planar faces: outward plane
  int cyl = -1;          // cylindrical faces: index into MixedSolid::cyls
  int sph = -1;          // spherical faces: index into MixedSolid::sphs (such a face may have no loop at all: a whole sphere)
  int cone = -1;         // conical faces: index into MixedSolid::cones (the apex may be a point of the face without being on any edge)
  int tor = -1;          // faces on a torus: index into MixedSolid::tori (a face without loops is the whole torus)
  int patch = -1;        // faces on a NURBS patch (M5): index into MixedSolid::patches. Every edge of such a face is a named arc
                         // (kind Toric) that carries its parameters on the patch (ToricArc::onPatch). A face has at least one loop.
  bool outward = true;   // curved faces: normal points away from the axis / the centre. Patch: the normal is +(dX/ds x dX/dt)
  std::vector<std::vector<HalfEdge>> loops;  // planar: loops[0] is the outer loop
};
struct NurbsExpr;  // (nurbs_csg.hpp)
struct MixedRecipe;  // (below: the two operands and the operation a result was made by)
struct PrismForm;   // (prism_boolean.hpp: a prism with free-form walls, solids with planar faces, and a formula)
struct MixedSolid {
  std::vector<Cylinder> cyls;     // pairwise different; all axes are parallel
  std::vector<MVertex> verts;
  std::vector<Sphere> sphs;       // pairwise different
  std::vector<Cone> cones;        // pairwise different; each stands for one nappe: the half (X-v).a >= 0
  std::vector<Conic> conics;      // conics[i] = conicPlane[i] ∩ (curved surface conicCyl[i])
  std::vector<Plane> conicPlane;
  std::vector<int> conicCyl;      // index of the curved surface: cylinders first, then cyls.size() + index of the sphere, then the cones
  std::vector<std::array<int, 2>> quartics;  // pairs of cylinders (not parallel) whose intersection curve carries edges
  std::vector<Torus> tori;
  // arcs of curves on a torus (edges of kind Toric): the torus, a vertex strictly inside the arc, and sample points
  // from the end with the smaller vertex number to the other (for the display and the volume; the ends are vertices)
  // through: the surfaces through the curve, so that a later Boolean finds it again. kind 0: the plane pl; 1, 2, 3: cylinder,
  // sphere, cone number idx of this solid; 4: torus idx; 5: a seam of the torus' chart (idx = which circle)
  // (M5) kind 6: the NURBS patch idx of this solid; 7: side `side` of patch idx (0: t = 0, 1: s = 1, 2: t = 1, 3: s = 0 - the
  // numbering of nurbs_solid.hpp), a rational Bezier curve. An arc that lies on no torus has tor = -1: the name "Toric" is
  // kept for the kind of edge, its meaning is "an arc named by the surfaces through it" (docs/M5_NURBS.md).
  struct SurfRef { int kind = 0; Plane pl; int idx = -1; int side = -1; };
  // onPatch: for every patch that carries a face along this arc, the parameters (s, t) of the sample points pts on that
  // patch (as many as pts, in the same order). The display and the volume of a face on a patch work in its (s, t) square.
  struct OnPatch { int patch = -1; std::vector<std::array<double, 2>> st; };
  struct ToricArc { int tor = -1, mid = -1; std::vector<std::array<double, 3>> pts; std::vector<SurfRef> through; std::vector<OnPatch> onPatch; };
  std::vector<ToricArc> torics;
  std::vector<BezierPatch> patches;  // (M5) the NURBS patches that carry faces (MFace::patch)
  // (M5) The exact parameters (s, t), both built on one root, of the vertices that lie on a patch: of every end and every
  // inner vertex of an arc of a face on that patch. There is no formula from a point of a patch to its parameters, and
  // a Boolean must put the vertices of its operands into the patch's chart. (A vertex on a side that two patches share
  // has an entry for each of them.)
  struct VertOnPatch { int vert = -1, patch = -1; std::array<AlgReal, 2> st; };
  std::vector<VertOnPatch> onPatchVerts;
  // (M5) a solid made of whole free-form solids by Booleans keeps what it is made of - the solids and the formula
  // (nurbs_csg.hpp): the form in which it is an operand of the NURBS side's Boolean, whatever was done to it before
  std::shared_ptr<const NurbsExpr> freeform;
  // A result of the way through boxes (boxed vertices) that the generic engine could have made too keeps how it was
  // made: when a later Boolean with it meets a position the boxes refuse, it is made again exactly and that Boolean
  // goes the exact way (booleanCore). The boxes are the quick way; this keeps the exact way open behind them.
  std::shared_ptr<const MixedRecipe> recipe;
  // A result of the prism's own way (prism_boolean.hpp; boxed vertices) keeps what it is made of - the prism, the
  // solids with planar faces and the formula: a later Boolean with it is solved anew from these, exactly.
  std::shared_ptr<const PrismForm> prismForm;
  std::vector<MFace> faces;
  std::vector<Plane> auxPlanes;  // planes without a face that a Boolean must know of (the planes that end a sheet: see sheetIntoSolid)
};

// (M5) does the solid have faces on NURBS patches? Everything that does not know them yet asks this first and refuses.
inline bool hasPatchFaces(const MixedSolid& m) { for (const MFace& f : m.faces) if (f.patch >= 0) return true; return false; }
inline void refusePatchFaces(const MixedSolid& m, const char* what) {
  if (hasPatchFaces(m)) throw BoolError("unsupported", std::string(what) + ": a solid with faces on NURBS patches (M5, not connected yet)");
}

// (M5) Vertices known only as boxes: such a solid is refused wherever exact coordinates are needed.
struct MixedRecipe { MixedSolid a, b; Op op; };
inline bool hasBoxedVertices(const MixedSolid& m) { for (const MVertex& v : m.verts) if (v.boxed) return true; return false; }
inline void refuseBoxedVertices(const MixedSolid& m) {
  if (hasBoxedVertices(m)) throw BoolError("unsupported", "a solid whose vertices are known only as boxes (the result of a Boolean of whole free-form solids of high degree): it cannot be an operand yet");
}
// (M5) The other way to a Boolean of two solids with faces on NURBS patches, for what the generic engine refuses:
// patch_boolean.hpp sets it (whole NURBS solids of any degree, through the NURBS side's proved boxes). False: not for
// these operands. It may throw BoolError.
using FreeformBoolean = bool (*)(const MixedSolid&, const MixedSolid&, Op, MixedSolid&);
inline FreeformBoolean& freeformBoolean() { static FreeformBoolean f = nullptr; return f; }
// A way of its own for a prism with free-form walls against solids with planar faces, and for its own results
// (prism_boolean.hpp sets it): tried before the way through boxes; false or BoolError("unsupported"): the other ways
// go on as before.
inline FreeformBoolean& prismBooleanWay() { static FreeformBoolean f = nullptr; return f; }
// ... and, for a result that the generic engine computed from two such operands: what it is made of (so that it can go
// that way later, against a solid of higher degree)
using FreeformTag = void (*)(const MixedSolid&, const MixedSolid&, Op, MixedSolid&);
inline FreeformTag& freeformTag() { static FreeformTag f = nullptr; return f; }

// (M5) The parameters (s, t) on patch `patch` of the sample points of the named arc of half-edge e, in the direction of e
// (every stride-th point, and the last one). An arc that lies twice on one patch (a seam: two opposite sides of a patch
// that closes on itself) has two entries for that patch; HalfEdge::qsheet tells which one the half-edge means.
inline std::vector<std::array<double, 2>> patchParams(const MixedSolid& m, int patch, const HalfEdge& e, int stride = 1) {
  const MixedSolid::ToricArc& a = m.torics.at(e.conic); int nth = e.qsheet;
  for (const MixedSolid::OnPatch& op : a.onPatch) {
    if (op.patch != patch || nth-- > 0) continue;
    if (op.st.size() != a.pts.size() || op.st.size() < 2) throw std::logic_error("patchParams: as many parameters as sample points are needed");
    std::vector<std::array<double, 2>> st;
    for (size_t i = 0; i < op.st.size(); i += (size_t)std::max(1, stride)) st.push_back(op.st[i]);
    if ((op.st.size() - 1) % (size_t)std::max(1, stride) != 0) st.push_back(op.st.back());
    if (e.from > e.to) std::reverse(st.begin(), st.end());
    return st;
  }
  throw std::logic_error("patchParams: the arc has no parameters on the patch of the face");
}

// (M5) A patch that lies in a plane: that plane, with its normal along the patch's own normal dX/ds x dX/dt. False: not flat.
inline bool flatPatchPlane(const BezierPatch& bp, Plane& out) {
  std::vector<V3> P; for (const H4& h : bp.h) P.push_back(fromH(h));
  V3 n(Q(0), Q(0), Q(0));
  for (size_t a = 1; a < P.size() && isZero(n); ++a) for (size_t b = a + 1; b < P.size() && isZero(n); ++b) n = cross(P[a] - P[0], P[b] - P[0]);
  if (isZero(n)) return false;
  const Q d = dot(n, P[0]);
  for (const V3& x : P) if (dot(n, x) != d) return false;
  // the patch's own normal at its middle, exactly: X = N / D, so dX/ds x dX/dt has the direction of (Ns D - N Ds) x (Nt D - N Dt)
  const auto pw = bp.power(); const Q h(BigInt(1), BigInt(2)); Q v[4], vs[4], vt[4];
  for (int k = 0; k < 4; ++k) {
    v[k] = vs[k] = vt[k] = Q(0);
    for (int a = bp.du; a >= 0; --a) { Q r(0), rt(0); for (int b = bp.dv; b >= 0; --b) { rt = rt * h + r; r = r * h + pw[k][a][b]; } vs[k] = vs[k] * h + v[k]; v[k] = v[k] * h + r; vt[k] = vt[k] * h + rt; }
  }
  const V3 Xs(vs[0] * v[3] - v[0] * vs[3], vs[1] * v[3] - v[1] * vs[3], vs[2] * v[3] - v[2] * vs[3]), Xt(vt[0] * v[3] - v[0] * vt[3], vt[1] * v[3] - v[1] * vt[3], vt[2] * v[3] - v[2] * vt[3]);
  const int sg = dot(n, cross(Xs, Xt)).sign();
  if (sg == 0) return false;
  out = sg > 0 ? Plane{n, d} : Plane{n * Q(-1), Q(0) - d};
  return true;
}
// A solid whose faces on flat patches are planar faces instead (the same loops; the patch stays in the table for the
// arcs that name it). A Boolean works with this form: a flat patch flush with a planar face of the other solid is then
// two faces on one plane, which the engine knows, instead of a patch lying on a surface of the other solid.
inline MixedSolid withFlatPatchesAsPlanes(const MixedSolid& m) {
  bool any = false; for (const MFace& f : m.faces) if (f.patch >= 0) any = true;
  if (!any) return m;
  MixedSolid r = m; std::map<int, std::pair<bool, Plane>> flat;
  for (MFace& f : r.faces) {
    if (f.patch < 0 || f.patch >= (int)r.patches.size()) continue;
    auto it = flat.find(f.patch); if (it == flat.end()) { Plane pl; const bool is = flatPatchPlane(r.patches[f.patch], pl); it = flat.emplace(f.patch, std::make_pair(is, pl)).first; }
    if (!it->second.first) continue;
    const Plane& pl = it->second.second;
    f.planar = true; f.pl = f.outward ? pl : Plane{pl.n * Q(-1), Q(0) - pl.d}; f.patch = -1; f.outward = true;
  }
  return r;
}

// ---------------------------------------------------------------- verification helpers
struct MTopo {
  size_t V = 0, E = 0, F = 0, R = 0, S = 0, closedCurves = 0, bare = 0;  // bare: faces without any boundary (whole spheres)
  bool closed = false;    // every edge is used equally often in both directions
  bool manifold = false;  // ... and exactly once each way
  long long genus = -1;
};
inline MTopo analyze(const MixedSolid& m) {
  MTopo t; t.F = m.faces.size();
  using Key = std::tuple<int, int, int, int>;  // kind, conic, a, b
  std::map<Key, std::array<int, 3>> em;        // -> forward uses, backward uses, first face
  std::vector<int> uf(m.faces.size());
  for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  std::set<int> used;
  for (size_t fi = 0; fi < m.faces.size(); ++fi) {
    if (m.faces[fi].loops.empty()) ++t.bare; else t.R += m.faces[fi].loops.size() - 1;
    for (const auto& l : m.faces[fi].loops)
      for (const auto& e : l) {
        Key key; bool fwd;
        if (e.kind == EKind::Line) { key = Key{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)}; fwd = e.from < e.to; used.insert(e.from); }
        else if (e.kind == EKind::Arc) { key = Key{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to}; fwd = !e.rev; used.insert(e.from); }
        else if (e.kind == EKind::Quartic) { key = Key{3, e.mid, std::min(e.from, e.to), std::max(e.from, e.to)}; fwd = e.from < e.to; used.insert(e.from); }
        else if (e.kind == EKind::Toric) { key = Key{4, e.conic, std::min(e.from, e.to), std::max(e.from, e.to)}; fwd = e.from < e.to; used.insert(e.from); }
        else { key = Key{2, e.conic, -1, -1}; fwd = !e.rev; }
        auto it = em.find(key);
        if (it == em.end()) it = em.emplace(key, std::array<int, 3>{0, 0, (int)fi}).first;
        else uf[find((int)fi)] = find(it->second[2]);
        ++it->second[fwd ? 0 : 1];
      }
  }
  t.closed = true; t.manifold = true;
  for (auto& [k, c] : em) {
    if (c[0] != c[1]) t.closed = false;
    if (c[0] != 1 || c[1] != 1) t.manifold = false;
    if (std::get<0>(k) == 2) ++t.closedCurves; else ++t.E;  // a closed curve counts as one edge plus one virtual vertex
  }
  t.V = used.size();
  for (size_t i = 0; i < uf.size(); ++i) if (find((int)i) == (int)i) ++t.S;
  if (t.closed) { long long chi = (long long)t.V - (long long)t.E + (long long)t.F - (long long)t.R + (long long)t.bare; t.genus = (long long)t.S - chi / 2; }
  return t;
}

// A vertex in which the boundary only touches itself - two shells that meet in a point, or one shell pinched there (a
// cylinder taken out of a cylinder that it touches from inside) - is used by several fans of faces that have no edge at
// the vertex in common. Every fan gets its own copy of the vertex (the same point), so that the boundary is counted -
// Euler characteristic, genus - as the closed surfaces it is, however the result was computed.
// Numbers: the copies of a vertex follow it directly, so that "the end with the smaller number", by which the stored
// direction of an arc is told, stays the same end of every edge.
inline void splitPinchedVertices(MixedSolid& m) {
  using Key = std::tuple<int, int, int, int>;
  auto keyOf = [](const HalfEdge& e) {
    return e.kind == EKind::Line ? Key{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)} : e.kind == EKind::Arc ? Key{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to}
         : e.kind == EKind::Quartic ? Key{3, e.mid, std::min(e.from, e.to), std::max(e.from, e.to)} : Key{4, e.conic, std::min(e.from, e.to), std::max(e.from, e.to)};
  };
  // the ends of edges at each vertex (an edge's end is the same thing for the two faces along the edge), and the inner
  // vertices of arcs: joined when two ends follow each other in a loop
  std::map<std::pair<Key, int>, int> node; std::vector<int> uf, at;
  auto nodeOf = [&](const Key& k, int v) { auto it = node.find({k, v}); if (it != node.end()) return it->second; const int id = (int)uf.size(); uf.push_back(id); at.push_back(v); node.emplace(std::make_pair(k, v), id); return id; };
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  for (const MFace& f : m.faces) for (const auto& l : f.loops) for (size_t i = 0; i < l.size(); ++i) {
    const HalfEdge& e = l[i]; if (e.kind == EKind::Closed) continue;
    const HalfEdge& nx = l[(i + 1) % l.size()];
    const int a = nodeOf(keyOf(e), e.to);
    if (nx.kind != EKind::Closed && nx.from == e.to) { const int b = nodeOf(keyOf(nx), nx.from); uf[find(a)] = find(b); }
    nodeOf(keyOf(e), e.from);
    if (e.kind == EKind::Quartic && e.mid >= 0) nodeOf(Key{5, 3, e.conic, e.mid}, e.mid);
  }
  // (the inner vertex of a named arc is kept in the table of arcs - a half-edge need not repeat it)
  for (size_t a = 0; a < m.torics.size(); ++a) if (m.torics[a].mid >= 0) nodeOf(Key{5, 4, (int)a, m.torics[a].mid}, m.torics[a].mid);
  std::vector<std::vector<int>> fans(m.verts.size());  // per vertex: the classes of ends there
  for (int n = 0; n < (int)uf.size(); ++n) { auto& L = fans[at[n]]; const int r = find(n); if (std::find(L.begin(), L.end(), r) == L.end()) L.push_back(r); }
  bool pinched = false; for (const auto& L : fans) if (L.size() > 1) pinched = true;
  if (!pinched) return;
  std::vector<int> base(m.verts.size()); std::vector<MVertex> nv;
  for (size_t v = 0; v < m.verts.size(); ++v) { base[v] = (int)nv.size(); for (size_t k = 0; k < std::max<size_t>(1, fans[v].size()); ++k) nv.push_back(m.verts[v]); }
  auto id = [&](const Key& k, int v) { const auto& L = fans[v]; const int r = find(node.at({k, v})); return base[v] + (int)(std::find(L.begin(), L.end(), r) - L.begin()); };
  std::vector<int> arcMid(m.torics.size(), -1);
  for (size_t a = 0; a < m.torics.size(); ++a) if (m.torics[a].mid >= 0) arcMid[a] = id(Key{5, 4, (int)a, m.torics[a].mid}, m.torics[a].mid);
  for (MFace& f : m.faces) for (auto& l : f.loops) for (HalfEdge& e : l) {
    if (e.kind == EKind::Closed) continue;
    const Key k = keyOf(e); const int from = id(k, e.from), to = id(k, e.to);
    if (e.kind == EKind::Quartic && e.mid >= 0) e.mid = id(Key{5, 3, e.conic, e.mid}, e.mid);
    else if (e.kind == EKind::Toric && e.mid >= 0) e.mid = arcMid[(size_t)e.conic];
    e.from = from; e.to = to;
  }
  for (size_t a = 0; a < m.torics.size(); ++a) m.torics[a].mid = arcMid[a];
  std::vector<MixedSolid::VertOnPatch> on;
  for (const MixedSolid::VertOnPatch& vp : m.onPatchVerts) for (size_t k = 0; k < std::max<size_t>(1, fans[vp.vert].size()); ++k) { MixedSolid::VertOnPatch c = vp; c.vert = base[vp.vert] + (int)k; on.push_back(std::move(c)); }
  m.onPatchVerts = std::move(on); m.verts = std::move(nv);
}

// The other way round, for a solid that becomes an operand: the copies that splitPinchedVertices made are one vertex
// again (inside a Boolean a point is one vertex). Copies follow their vertex directly, so only neighbours in the table
// are compared (exactly), and joining them keeps the order of the numbers. False: nothing to join.
inline bool hasSplitVertices(const MixedSolid& m) {
  for (size_t i = 1; i < m.verts.size(); ++i) {
    const MVertex& a = m.verts[i - 1]; const MVertex& b = m.verts[i];
    if (a.p[0] == b.p[0] && a.p[1] == b.p[1] && a.p[2] == b.p[2] && AlgReal::cmp(a.c[0], b.c[0]) == 0 && AlgReal::cmp(a.c[1], b.c[1]) == 0 && AlgReal::cmp(a.c[2], b.c[2]) == 0) return true;
  }
  return false;
}
inline bool joinSplitVertices(MixedSolid& m) {
  const int n = (int)m.verts.size(); std::vector<int> to(n); bool any = false;
  for (int i = 0; i < n; ++i) {
    to[i] = i;
    if (i == 0) continue;
    const MVertex& a = m.verts[(size_t)i - 1]; const MVertex& b = m.verts[(size_t)i];
    if (a.p[0] != b.p[0] || a.p[1] != b.p[1] || a.p[2] != b.p[2]) continue;  // (a copy is a copy: the same doubles)
    if (AlgReal::cmp(a.c[0], b.c[0]) != 0 || AlgReal::cmp(a.c[1], b.c[1]) != 0 || AlgReal::cmp(a.c[2], b.c[2]) != 0) continue;
    to[i] = to[i - 1]; any = true;
  }
  if (!any) return false;
  std::vector<int> id(n, -1); std::vector<MVertex> nv;
  for (int i = 0; i < n; ++i) { if (to[i] == i) { id[i] = (int)nv.size(); nv.push_back(m.verts[(size_t)i]); } else id[i] = id[to[i]]; }
  auto fix = [&](int& v) { if (v >= 0) v = id[v]; };
  for (MFace& f : m.faces) for (auto& l : f.loops) for (HalfEdge& e : l) {
    if (e.kind == EKind::Closed) continue;
    fix(e.from); fix(e.to); if (e.kind == EKind::Toric || e.kind == EKind::Quartic) fix(e.mid);
  }
  for (MixedSolid::ToricArc& a : m.torics) fix(a.mid);
  std::vector<MixedSolid::VertOnPatch> on; std::set<std::pair<int, int>> have;
  for (MixedSolid::VertOnPatch vp : m.onPatchVerts) { fix(vp.vert); if (have.insert({vp.vert, vp.patch}).second) on.push_back(std::move(vp)); }
  m.onPatchVerts = std::move(on); m.verts = std::move(nv);
  return true;
}

// Conic points of quadrant `quad` with lo < x < hi lie strictly after keys[i] and before the next key.
struct KeyRange { int quad; AlgReal lo, hi; };
inline KeyRange sampleBounds(std::vector<ConicKey>& keys, size_t i, AlgReal& xmin, AlgReal& xmax) {
  AlgReal zero(Q(0)); const size_t n = keys.size();
  ConicKey& b = keys[i]; ConicKey& nx = keys[(i + 1) % n];
  bool same = n > 1 && nx.quad == b.quad && keyLess(b, nx);
  if (b.quad < 2) return {b.quad, same ? nx.x : (b.quad == 0 ? zero : xmin), b.x};
  return {b.quad, b.x, same ? nx.x : (b.quad == 2 ? zero : xmax)};
}
// the k-th of a sequence of different rationals strictly between lo and hi
inline Q sampleIn(const AlgReal& lo, const AlgReal& hi, int k) {
  Q x = AlgReal::between(lo, hi), l = x, r = x;  // then alternately further to the left and further to the right
  for (int i = 0; i < k; ++i) { if (i % 2 == 0) x = l = AlgReal::between(lo, AlgReal(l)); else x = r = AlgReal::between(AlgReal(r), hi); }
  return x;
}

// ---------------------------------------------------------------- conversions to the mixed representation
inline detail::PKey canonPlane(const Plane& pl) {
  int k0 = 0; while (pl.n[k0].sign() == 0) ++k0;
  Q inv = Q(1) / pl.n[k0];
  return detail::PKey{pl.n * inv, pl.d * inv};
}
// A planar solid in the mixed representation (it has no cylindrical faces).
inline MixedSolid toMixed(const Solid& s) {
  MixedSolid m;
  for (const auto& v : s.verts) {
    MVertex mv;
    for (int k = 0; k < 3; ++k) { mv.c[k] = AlgReal(v[k]); mv.p[k] = v[k].toDouble(); }
    m.verts.push_back(std::move(mv));
  }
  for (const auto& f : s.faces) {
    MFace mf; mf.planar = true; mf.pl = f.pl;
    for (const auto& l : f.loops) {
      std::vector<HalfEdge> L;
      for (size_t i = 0; i < l.v.size(); ++i) {
        HalfEdge h; h.kind = EKind::Line; h.from = l.v[i]; h.to = l.v[(i + 1) % l.v.size()];
        h.hasCarrier = true; h.lp = s.verts[h.from]; h.ld = s.verts[h.to] - s.verts[h.from];
        L.push_back(std::move(h));
      }
      mf.loops.push_back(std::move(L));
    }
    m.faces.push_back(std::move(mf));
  }
  return m;
}
inline MixedSolid toMixed(const Solid& s, const Cylinder&) { return toMixed(s); }  // kept for older callers
// A finite right circular cylinder: two caps and one cylindrical face, no vertices.
inline MixedSolid toMixed(const CylinderSolid& B) {
  const Cylinder& cy = B.cyl; const V3& a = cy.a;
  if (isZero(a) || cy.r2.sign() <= 0 || !(B.h0 < B.h1)) throw BoolError("input", "invalid cylinder");
  MixedSolid m; m.cyls.push_back(cy); Q aa = dot(a, a);
  MFace side; side.planar = false; side.cyl = 0; side.outward = true;
  for (int i = 0; i < 2; ++i) {
    Plane cap = i == 0 ? Plane{a * Q(-1), Q(0) - (B.h0 * aa + dot(a, cy.c))} : Plane{a, B.h1 * aa + dot(a, cy.c)};
    detail::PKey key = canonPlane(cap);
    m.conics.push_back(planeCylinder(Plane{key.n, key.d}, cy)); m.conicPlane.push_back(Plane{key.n, key.d}); m.conicCyl.push_back(0);
    bool sense = dot(key.n, a).sign() > 0;           // counter-clockwise in the conic frame = increasing angle about the axis
    bool capSame = dot(key.n, cap.n).sign() > 0;     // cap normal agrees with the conic's reference normal
    MFace f; f.planar = true; f.pl = cap;
    HalfEdge e; e.kind = EKind::Closed; e.conic = i; e.rev = !capSame;
    f.loops.push_back({e});
    m.faces.push_back(std::move(f));
    HalfEdge s; s.kind = EKind::Closed; s.conic = i; s.rev = i == 0 ? !sense : sense;  // bottom rim runs with increasing angle
    side.loops.push_back({s});
  }
  m.faces.push_back(std::move(side));
  return m;
}
// A cone or a truncated cone: one conical face, one or two caps, no vertices.
inline MixedSolid toMixed(const ConeSolid& B) {
  const Cone& co = B.cone; const V3& a = co.a;
  if (isZero(a) || co.k.sign() <= 0 || B.t0.sign() < 0 || !(B.t0 < B.t1)) throw BoolError("input", "invalid cone");
  MixedSolid m; m.cones.push_back(co); Q aa = dot(a, a);
  MFace side; side.planar = false; side.cone = 0; side.outward = true;
  for (int i = 0; i < 2; ++i) {
    if (i == 0 && B.t0.sign() == 0) continue;
    Plane cap = i == 0 ? Plane{a * Q(-1), Q(0) - (B.t0 * aa + dot(a, co.v))} : Plane{a, B.t1 * aa + dot(a, co.v)};
    detail::PKey key = canonPlane(cap); const int ci = (int)m.conics.size();
    m.conics.push_back(coneConic(Plane{key.n, key.d}, co)); m.conicPlane.push_back(Plane{key.n, key.d}); m.conicCyl.push_back(0);
    bool sense = dot(key.n, a).sign() > 0, capSame = dot(key.n, cap.n).sign() > 0;
    MFace f; f.planar = true; f.pl = cap;
    HalfEdge e; e.kind = EKind::Closed; e.conic = ci; e.rev = !capSame;
    f.loops.push_back({e});
    m.faces.push_back(std::move(f));
    HalfEdge s; s.kind = EKind::Closed; s.conic = ci; s.rev = i == 0 ? !sense : sense;
    side.loops.push_back({s});
  }
  m.faces.push_back(std::move(side));
  return m;
}
// A ball: one spherical face without any edge or vertex.
inline MixedSolid toMixed(const TorusSolid& B) {
  if (isZero(B.t.a) || B.t.r.sign() <= 0 || !(B.t.r < B.t.R)) throw BoolError("input", "invalid torus (R > r > 0 is required)");
  MixedSolid m; m.tori.push_back(B.t);
  MFace f; f.planar = false; f.tor = 0; f.outward = true; m.faces.push_back(f);
  return m;
}
inline MixedSolid toMixed(const BallSolid& B) {
  if (B.s.r2.sign() <= 0) throw BoolError("input", "invalid sphere");
  MixedSolid m; m.sphs.push_back(B.s);
  MFace f; f.planar = false; f.sph = 0; f.outward = true;
  m.faces.push_back(std::move(f));
  return m;
}
// r2 is the squared radius itself, whatever the length of the axis vector.
inline bool sameCylinder(const Cylinder& x, const Cylinder& y) {
  return isZero(cross(x.a, y.a)) && isZero(cross(y.c - x.c, x.a)) && x.r2 == y.r2;
}
// Two cylinders with parallel, different axes meet in at most two rulings. Those lie in this
// rational plane (the radical plane of the two cross-section circles), which is parallel to the axes.
inline Plane radicalPlane(const Cylinder& x, const Cylinder& y) {
  const V3& a = x.a; Q aa = dot(a, a); V3 d = y.c - x.c, n0 = d * aa - a * dot(a, d);
  return Plane{n0 * Q(2), Q(2) * dot(x.c, n0) + dot(d, n0) + (x.r2 - y.r2) * aa};
}
// The square root of a rational number, if it is rational.
inline bool rationalSqrt(const Q& v, Q& out) {
  if (v.sign() < 0) return false;
  auto isqrt = [](const BigInt& n, BigInt& r) {
    if (cmp(n, BigInt(0)) == 0) { r = BigInt(0); return true; }
    unsigned k = 1; while (cmp(BigInt::pow2(2 * k), n) <= 0) k *= 2;
    BigInt x = BigInt::pow2(k);  // above the root; Newton's iteration decreases to floor(sqrt(n))
    for (;;) { BigInt y = (x + n / x) / BigInt(2); if (cmp(y, x) >= 0) break; x = y; }
    r = x; return cmp(x * x, n) == 0;
  };
  BigInt rn, rd;
  if (!isqrt(v.n, rn) || !isqrt(v.d, rd)) return false;
  out = Q(rn, rd); return true;
}
// Two cylinders of the same radius whose axes meet cross in two ellipses. Those lie in the two planes through the
// common point that bisect the axes; the planes are rational when |a_x| / |a_y| is. Returns false otherwise.
inline bool bisectorPlanes(const Cylinder& x, const Cylinder& y, Plane out[2]) {
  Q s;
  if (!rationalSqrt(dot(x.a, x.a) / dot(y.a, y.a), s)) return false;
  V3 n = cross(x.a, y.a), X0 = x.c + x.a * (dot(cross(y.c - x.c, y.a), n) / dot(n, n));
  for (int k = 0; k < 2; ++k) { V3 nn = k ? x.a + y.a * s : x.a - y.a * s; out[k] = Plane{nn, dot(nn, X0)}; }
  return true;
}
// Two spheres meet in a circle, which lies in this rational plane.
inline Plane radicalPlane(const Sphere& x, const Sphere& y) {
  return Plane{(y.c - x.c) * Q(2), x.r2 - y.r2 + dot(y.c, y.c) - dot(x.c, x.c)};
}

namespace detail {

// The rational planes into which the common points of two quadrics fall, when they all lie in one or two rational
// planes (the pencil x - mu*y contains a double plane or a pair of rational planes): two cylinders of one radius whose
// axes meet, a ball sitting in a cone, a hole and its countersink ending in one circle, ... Empty otherwise.
inline std::vector<Plane> pencilPlanes(const Quadric& x, const Quadric& y) {
  auto det4 = [](const Quadric& t) {  // of the symmetric 4x4 matrix [[M, l], [l, k]]
    Q a[4][4];
    for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) a[i][j] = t.m[i][j]; a[i][3] = t.l[i]; a[3][i] = t.l[i]; }
    a[3][3] = t.k; Q d(1);
    for (int c = 0; c < 4; ++c) {
      int pv = -1; for (int r = c; r < 4 && pv < 0; ++r) if (a[r][c].sign() != 0) pv = r;
      if (pv < 0) return Q(0);
      if (pv != c) { for (int k = 0; k < 4; ++k) std::swap(a[pv][k], a[c][k]); d = Q(0) - d; }
      d = d * a[c][c];
      for (int r = c + 1; r < 4; ++r) { Q f = a[r][c] / a[c][c]; for (int k = c; k < 4; ++k) a[r][k] = a[r][k] - f * a[c][k]; }
    }
    return d;
  };
  auto member = [&](const Q& mu) { Quadric d; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) d.m[i][j] = x.m[i][j] - mu * y.m[i][j]; d.l = x.l - y.l * mu; d.k = x.k - mu * y.k; return d; };
  std::vector<Q> xs, ys;
  for (int i = 0; i < 5; ++i) { xs.push_back(Q(i - 2)); ys.push_back(det4(member(xs.back()))); }
  const Poly delta = detail::interpolate(xs, ys);
  if (delta.deg() < 1) return {};  // (identically zero: e.g. two cones with one apex - not a matter of planes)
  const Poly g = squareFree(polyGcd(delta, derivative(delta)));  // the members of rank <= 2 are among the multiple roots
  std::vector<Q> mus;
  if (g.deg() == 1) mus.push_back(Q(0) - g.c[0] / g.c[1]);
  else if (g.deg() == 2) { Q r; if (rationalSqrt(g.c[1] * g.c[1] - Q(4) * g.c[2] * g.c[0], r)) { mus.push_back((r - g.c[1]) / (Q(2) * g.c[2])); mus.push_back((Q(0) - r - g.c[1]) / (Q(2) * g.c[2])); } }
  for (const Q& mu : mus) {
    const Quadric d = member(mu);
    // candidates for the two planes: the tangent planes of d in the two points where a rational line pierces it
    for (int tr = 0; tr < 6; ++tr) {
      const V3 P(Q(tr % 3 == 0 ? 1 : 0) + Q(tr, 7), Q(tr % 3 == 1 ? 1 : 0) - Q(tr, 5), Q(tr % 3 == 2 ? 1 : 0) + Q(tr * tr, 11)), e(Q(1 + tr), Q(2 - tr), Q(3 + 2 * tr));
      const Q qa = d.bil(e, e), qb = dot(d.mul(P) + d.l, e), qc = d.at(P);  // qa t^2 + 2 qb t + qc along P + t*e
      if (qa.sign() == 0) continue;
      Q r;
      if (!rationalSqrt(qb * qb - qa * qc, r)) break;  // the planes are not rational (or not real)
      std::vector<Plane> out;
      for (const Q& t : {(r - qb) / qa, (Q(0) - r - qb) / qa}) {
        const V3 X = P + e * t; V3 n = d.mul(X) + d.l;
        if (isZero(n)) {  // a double plane (every point of it is singular): its normal is a row of M
          for (int i = 0; i < 3 && isZero(n); ++i) n = V3(d.m[i][0], d.m[i][1], d.m[i][2]);
          if (isZero(n)) break;
        }
        const Plane pl{n, dot(n, X)};
        if (out.empty() || !isZero(cross(out[0].n, pl.n)) || out[0].d * pl.n[0] != pl.d * out[0].n[0] || out[0].d * pl.n[1] != pl.d * out[0].n[1] || out[0].d * pl.n[2] != pl.d * out[0].n[2]) out.push_back(pl);
      }
      if (out.empty()) break;
      // check: d = c * L1 * L2 exactly (compare on enough points: a quadric is fixed by ten values)
      const Plane& l1 = out[0]; const Plane& l2 = out.back(); bool ok = true; Q c; bool have = false;
      for (int k = 0; k < 14 && ok; ++k) {
        const V3 Y(Q(k % 4) - Q(k, 3), Q((k * k) % 5) + Q(1, 2), Q((3 * k + 1) % 7) - Q(k, 9));
        const Q v1 = (dot(l1.n, Y) - l1.d) * (dot(l2.n, Y) - l2.d), v2 = d.at(Y);
        if (v1.sign() == 0) { ok = v2.sign() == 0; continue; }
        if (!have) { c = v2 / v1; have = true; } else ok = v2 == c * v1;
      }
      if (ok && have && c.sign() != 0) return out;
      break;
    }
  }
  return {};
}

struct Degenerate {};  // a ray or sample hit a lower-dimensional feature: retry with another one
struct OnSurface {};   // a sample point of a plane lies exactly on a curved surface (where that surface only touches the plane): take another one
struct Reseed {};      // an auxiliary choice (the seam on a sphere) was not generic: run again with another one

class MixBooler {
 public:
  // localPairs: two curved surfaces are looked at as a pair (do they cross, touch, share a curve) only when faces on
  // them come near each other. The generic engine works that way; the special-purpose code wants every pair.
  MixBooler(const MixedSolid& A, const MixedSolid& B, Op op, int attempt = 0, bool localPairs = false) : op_(op) {
    S_[0] = &A; S_[1] = &B;
    refuseBoxedVertices(A); refuseBoxedVertices(B);
    // (a result with a pinched vertex carries copies of it - splitPinchedVertices: one vertex again in here)
    for (int si = 0; si < 2; ++si) if (hasSplitVertices(*S_[si])) { joined_[si] = *S_[si]; joinSplitVertices(joined_[si]); S_[si] = &joined_[si]; }
    // all cylinders of both operands, each once, written with one common axis vector
    std::map<std::array<Q, 3>, V3> dirAxis; std::map<std::tuple<std::array<Q, 3>, Q, std::array<Q, 3>>, int> cylId;
    for (int si = 0; si < 2; ++si) {
      const MixedSolid& S = *S_[si];
      if (S.conicCyl.size() != S.conics.size() || S.conicPlane.size() != S.conics.size()) throw BoolError("input", "inconsistent conic table");
      for (const Cylinder& c : S.cyls) {
        if (isZero(c.a) || c.r2.sign() <= 0) throw BoolError("input", "invalid cylinder");
        // parallel cylinders are written with one and the same axis vector (that of the first one). Both look-ups go
        // through exact keys: the direction scaled to a leading 1, and with it the radius and the foot of the axis.
        const PKey dk = canonPlane(Plane{c.a, Q(0)}); const std::array<Q, 3> dir{dk.n[0], dk.n[1], dk.n[2]};
        const V3 ax = dirAxis.emplace(dir, c.a).first->second;
        const V3 foot = c.c - ax * (dot(c.c, ax) / dot(ax, ax));
        const auto key = std::make_tuple(dir, c.r2, std::array<Q, 3>{foot[0], foot[1], foot[2]});
        auto it = cylId.find(key); int id;
        if (it != cylId.end()) id = it->second; else { id = (int)cyls_.size(); cyls_.push_back(Cylinder{c.c, ax, c.r2}); cylId.emplace(key, id); }
        surfMap_[si].push_back(id);
      }
    }
    K_ = (int)cyls_.size();
    std::map<std::tuple<std::array<Q, 3>, Q>, int> sphId;
    for (int si = 0; si < 2; ++si)
      for (const Sphere& sp : S_[si]->sphs) {
        if (sp.r2.sign() <= 0) throw BoolError("input", "invalid sphere");
        const auto key = std::make_tuple(std::array<Q, 3>{sp.c[0], sp.c[1], sp.c[2]}, sp.r2);
        auto it = sphId.find(key); int id;
        if (it != sphId.end()) id = it->second; else { id = (int)sphs_.size(); sphs_.push_back(sp); sphId.emplace(key, id); }
        surfMap_[si].push_back(K_ + id);
      }
    J_ = (int)sphs_.size(); KJ_ = K_ + J_;
    for (int si = 0; si < 2; ++si)
      for (const Cone& c : S_[si]->cones) {
        if (isZero(c.a) || c.k.sign() <= 0) throw BoolError("input", "invalid cone");
        int id = -1;
        for (size_t j = 0; j < cones_.size() && id < 0; ++j)
          if (isZero(cones_[j].v - c.v) && isZero(cross(cones_[j].a, c.a)) && dot(cones_[j].a, c.a).sign() > 0 && cones_[j].k == c.k) id = (int)j;
        if (id < 0) { id = (int)cones_.size(); cones_.push_back(c); }
        surfMap_[si].push_back(KJ_ + id);
      }
    C_ = (int)cones_.size(); Q_ = KJ_ + C_;
    // Boxes around the faces on each curved surface (from the operands as they come in; in doubles, with a margin). Two
    // surfaces none of whose boxes meet have no face in common reach: nothing that the result needs lies on both.
    std::vector<std::vector<std::array<double, 6>>> sbx(Q_); std::vector<char> sinf(Q_, 0);
    if (localPairs) for (int si = 0; si < 2; ++si) {
      const MixedSolid& S = *S_[si]; const int nc = (int)S.cyls.size(), ns = (int)S.sphs.size();
      for (const MFace& f : S.faces) {
        if (f.planar || f.tor >= 0) continue;
        const int idx = f.cone >= 0 ? nc + ns + f.cone : f.sph >= 0 ? nc + f.sph : f.cyl;
        if (idx < 0 || idx >= (int)surfMap_[si].size()) continue;  // (reported as an input error further down)
        const int q = surfMap_[si][idx];
        double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}; bool inf = false;
        auto grow = [&](const double* x, double r) { for (int c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], x[c] - r); hi[c] = std::max(hi[c], x[c] + r); } };
        // (Since 2026-12-03 a closed conic gets the box of its disc, not of the ball around it, and a cone's face between two
        // closed conics - each cuts every ruling once, so the face lies between them - does not reach to the apex. With the
        // balls, the flanks of a thread (49 coaxial cones, each a thin band) all met each other: 589 planes of pairs of
        // cones, each a line in the chart of a plane along the axis. GEONEL_WIDEARCS=1: as before.)
        const bool tight = !std::getenv("GEONEL_WIDEARCS");
        bool between = tight && f.cone >= 0 && f.loops.size() == 2; for (const auto& l : f.loops) if (l.size() != 1 || l[0].kind != EKind::Closed) between = false;
        if (f.sph >= 0) { const Sphere& sp = S.sphs.at(f.sph); const double x[3] = {sp.c[0].toDouble(), sp.c[1].toDouble(), sp.c[2].toDouble()}; grow(x, std::sqrt(sp.r2.toDouble()) * 1.000001); }
        else {
          if (f.cone >= 0 && !between) { const Cone& co = S.cones.at(f.cone); const double x[3] = {co.v[0].toDouble(), co.v[1].toDouble(), co.v[2].toDouble()}; grow(x, 0); }
          for (const auto& l : f.loops) for (const HalfEdge& e : l) {
            if (e.kind == EKind::Line) { if (e.from < 0 || e.from >= (int)S.verts.size() || e.to < 0 || e.to >= (int)S.verts.size()) { inf = true; continue; } grow(S.verts[e.from].p, 0); grow(S.verts[e.to].p, 0); }
            else if ((e.kind == EKind::Arc || e.kind == EKind::Closed) && e.conic >= 0 && e.conic < (int)S.conics.size() && closedConic(S.conics[e.conic].type)) {
              const Conic& k = S.conics[e.conic]; const double x[3] = {k.center[0].toDouble(), k.center[1].toDouble(), k.center[2].toDouble()}, rm = std::sqrt(k.semiMajor2.toDouble()) * 1.000001;
              if (tight && e.conic < (int)S.conicPlane.size() && !isZero(S.conicPlane[e.conic].n)) {
                // (a vector in the plane of the conic, no longer than the major half axis, reaches at most rm sqrt(1 - n_c^2 / n.n) along coordinate c)
                const V3& pn = S.conicPlane[e.conic].n; const double nn = dot(pn, pn).toDouble();
                for (int c = 0; c < 3; ++c) { const double nc = pn[c].toDouble(), w = rm * (std::sqrt(std::max(0.0, 1 - nc * nc / nn)) * 1.000001 + 1e-9); lo[c] = std::min(lo[c], x[c] - w); hi[c] = std::max(hi[c], x[c] + w); }
              } else grow(x, rm);
            } else inf = true;  // (a curve between two quadrics, an open conic: no bound at hand)
          }
          if (lo[0] > hi[0]) inf = true;
        }
        if (inf) { sinf[q] = 1; continue; }
        std::array<double, 6> b; for (int c = 0; c < 3; ++c) { const double pad = 1e-6 * (1 + std::fabs(lo[c]) + std::fabs(hi[c])); b[c] = lo[c] - pad; b[3 + c] = hi[c] + pad; }
        sbx[q].push_back(b);
      }
    }
    auto farPair = [&](int x, int y) {
      if (!localPairs || sinf[x] || sinf[y]) return false;
      for (const auto& a : sbx[x]) for (const auto& b : sbx[y]) { bool meet = true; for (int c = 0; c < 3 && meet; ++c) meet = a[c] <= b[3 + c] && b[c] <= a[3 + c]; if (meet) return false; }
      return true;
    };
    // a sphere and a cylinder whose surfaces meet: the curve is a quartic, like the one of two crossing cylinders
    std::vector<std::array<int, 2>> scPairs, roundEnds, coaxial; std::vector<Q> coaxialH; std::vector<char> scNode; scDir_.assign(J_, -1);
    for (int j = 0; j < J_; ++j)
      for (int i = 0; i < K_; ++i) {
        if (farPair(i, K_ + j)) continue;
        const Sphere& sp = sphs_[j]; const Cylinder& cy = cyls_[i];
        V3 w = cross(sp.c - cy.c, cy.a); Q D2 = dot(w, w) / dot(cy.a, cy.a), T = D2 - sp.r2 - cy.r2, U = cy.r2 - sp.r2 - D2;  // D2: squared distance centre - axis
        bool apart = T.sign() > 0 && T * T > Q(4) * sp.r2 * cy.r2, within = U.sign() > 0 && U * U > Q(4) * sp.r2 * D2;
        if (apart || within) continue;
        if (D2.sign() == 0 && sp.r2 == cy.r2) { roundEnds.push_back({i, K_ + j}); continue; }  // the sphere fits into the cylinder: they touch along a circle, see below
        if (D2.sign() == 0) {
          // centre on the axis: the surfaces cross in two circles at a right angle to the axis. When their planes are
          // rational, they serve as auxiliary planes and each circle is one curve on both surfaces (no quartic needed -
          // and a face of the model may then lie in such a plane)
          Q hh;
          if (rationalSqrt((sp.r2 - cy.r2) * dot(cy.a, cy.a), hh)) { coaxial.push_back({i, K_ + j}); coaxialH.push_back(hh); continue; }
        }
        if (T * T == Q(4) * sp.r2 * cy.r2 && (T.sign() > 0 || cy.r2 > sp.r2)) {
          // they touch in one point and do not cross (from outside, or the sphere lies inside the cylinder): no curve,
          // but the point is a vertex of every plane through it. It lies on the perpendicular from the centre to the axis.
          V3 F = cy.c + cy.a * (dot(sp.c - cy.c, cy.a) / dot(cy.a, cy.a)), e = sp.c - F;
          touch_.push_back(Touch{i, K_ + j, F, e, AlgReal::roots(Poly({Q(0) - cy.r2 / D2, Q(0), Q(1)})).back()});
          continue;
        }
        // (touching from inside the sphere: the curve has a double point there - still a curve, see quartics())
        // crossed by cylinders of one direction: scDir_ names one of them. Of several directions: -2 (see the sweep axes below)
        scDir_[j] = scDir_[j] == -1 ? i : (scDir_[j] >= 0 && isZero(cross(cyls_[scDir_[j]].a, cy.a)) ? scDir_[j] : -2); scPairs.push_back({i, K_ + j}); scNode.push_back(T * T == Q(4) * sp.r2 * cy.r2);
      }
    // all planes: those of the faces and conics, and the radical plane of every pair of cylinders that meet
    for (int si = 0; si < 2; ++si) {
      for (const auto& f : S_[si]->faces) if (f.planar) planeOf(f.pl);
      for (const auto& p : S_[si]->conicPlane) planeOf(p);
      for (const auto& p : S_[si]->auxPlanes) { if (isZero(p.n)) throw BoolError("input", "an auxiliary plane without a normal"); planeOf(p); }
    }
    // a sphere with its centre on the axis of a cylinder of the same radius (a rounded end): the surfaces touch along a
    // circle in a rational plane and do not cross. With that plane as auxiliary plane the circle is one curve on both.
    for (const auto& re : roundEnds) { const Cylinder& cy = cyls_[re[0]]; splits_.push_back({planeOf(Plane{cy.a, dot(cy.a, sphs_[re[1] - K_].c)}), re[0], re[1]}); }
    for (size_t i = 0; i < coaxial.size(); ++i) {
      const Cylinder& cy = cyls_[coaxial[i][0]]; const Q mid = dot(cy.a, sphs_[coaxial[i][1] - K_].c);
      for (int sg = -1; sg <= 1; sg += 2) splits_.push_back({planeOf(Plane{cy.a, mid + coaxialH[i] * Q(sg)}), coaxial[i][0], coaxial[i][1]});
    }
    for (int i = 0; i < K_; ++i)
      for (int j = i + 1; j < K_; ++j) {
        if (farPair(i, j)) continue;
        if (!isZero(cross(cyls_[i].a, cyls_[j].a))) {
          // not parallel: the curve where they meet is a quartic, which is not supported yet. They may appear together
          // only if the two (infinite) surfaces do not meet at all: distance of the axes > sum of the radii.
          V3 n = cross(cyls_[i].a, cyls_[j].a); Q dn = dot(cyls_[j].c - cyls_[i].c, n), T = dn * dn / dot(n, n) - cyls_[i].r2 - cyls_[j].r2;
          if (dn.sign() == 0 && cyls_[i].r2 == cyls_[j].r2) {
            // the same radius and meeting axes: the curve splits into two ellipses, each in a plane. With those two
            // planes as auxiliary planes the pair needs nothing else (the ellipse is one curve on both cylinders).
            // When those planes are not rational (|a_i| : |a_j| is not), the pair goes the general way below: the curve
            // is then a quartic with two double points - the two points where the ellipses cross each other.
            Plane bp[2];
            if (bisectorPlanes(cyls_[i], cyls_[j], bp)) { for (int k = 0; k < 2; ++k) splits_.push_back({planeOf(bp[k]), i, j}); continue; }
          }
          if (T.sign() > 0 && T * T == Q(4) * cyls_[i].r2 * cyls_[j].r2) {
            // touching from outside in one point, on the common perpendicular of the axes: no curve, only a vertex
            const Q nn = dot(n, n); V3 F = cyls_[i].c + cyls_[i].a * (dot(cross(cyls_[j].c - cyls_[i].c, cyls_[j].a), n) / nn);
            auto rt = AlgReal::roots(Poly({Q(0) - cyls_[i].r2 / nn, Q(0), Q(1)}));
            touch_.push_back(Touch{i, j, F, n, dn.sign() > 0 ? rt.back() : rt.front()});
          } else
          if (!(T.sign() > 0 && T * T > Q(4) * cyls_[i].r2 * cyls_[j].r2)) { qpairId_[{i, j}] = (int)qpairs_.size(); qpairs_.push_back(QPair{i, j, T * T == Q(4) * cyls_[i].r2 * cyls_[j].r2 || dn.sign() == 0}); M_.quartics.push_back({i, j}); }
          continue;
        }
        if (isZero(cross(cyls_[j].c - cyls_[i].c, cyls_[i].a))) continue;  // coaxial with different radii: disjoint
        Plane rp = radicalPlane(cyls_[i], cyls_[j]);
        if (planeCylinder(rp, cyls_[i]).type != ConicType::Empty) planeOf(rp);
      }
    {  // (three surfaces that cross each other pairwise can meet in points of degree eight: see quartics())
      for (size_t k = 0; k < scPairs.size(); ++k) { const auto& sc = scPairs[k]; qpairId_[{sc[0], sc[1]}] = (int)qpairs_.size(); qpairs_.push_back(QPair{sc[0], sc[1], scNode[k] != 0}); M_.quartics.push_back({sc[0], sc[1]}); }
      // a cone and any other curved surface: always treated as a pair that may cross (when they do not meet, their curve turns out to have no points)
      auto quadOf = [&](int q) { return q < K_ ? quadricOf(cyls_[q]) : q < KJ_ ? quadricOf(sphs_[q - K_]) : quadricOf(cones_[q - KJ_]); };
      auto sectionOf = [&](const Plane& pl, int q) { return q < K_ ? planeCylinder(pl, cyls_[q]) : q < KJ_ ? planeSphere(pl, sphs_[q - K_]) : coneConic(pl, cones_[q - KJ_]); };
      // do two surfaces show one and the same curve in a plane in which their quadrics agree? (a cone shows one nappe only)
      auto sameCurve = [&](const Plane& pl, int x, int y) {
        Conic kx = sectionOf(pl, x), ky = sectionOf(pl, y);
        if (kx.type == ConicType::OneRay || kx.type == ConicType::TwoRays || ky.type == ConicType::OneRay || ky.type == ConicType::TwoRays) return false;  // (common rulings in this plane: they are joined there)
        if (closedConic(kx.type) && closedConic(ky.type)) return true;
        if (kx.type == ConicType::Parabola && ky.type == ConicType::Parabola) return true;
        return kx.type == ConicType::Hyperbola && ky.type == ConicType::Hyperbola && dot(kx.w, ky.w).sign() > 0;
      };
      std::vector<std::array<int, 2>> conePairs;
      for (int c = KJ_; c < Q_; ++c)
        for (int o = 0; o < c; ++o) {
          if (farPair(c, o)) continue;
          const Cone& co = cones_[c - KJ_];
          if (isCone(o)) {
            const Cone& c2 = cones_[o - KJ_];
            if (isZero(cross(co.a, c2.a)) && co.k == c2.k) {
              if (isZero(co.v - c2.v)) continue;  // the two nappes of one double cone: they share the apex only
              // parallel axes and the same opening: the two quadrics differ by a plane, in which all their common points lie
              const Quadric g1 = quadricOf(co), g2 = quadricOf(c2); const Q lam2 = dot(co.a, co.a) / dot(c2.a, c2.a);
              const Plane rp{(g1.l - g2.l * lam2) * Q(2), g2.k * lam2 - g1.k};
              if (isZero(rp.n)) {
                // one axis: the double cones meet in the circle half-way between the apexes, in the plane at a right angle to
                // the axis. Two nappes that open the same way do not reach it; two that face each other share it.
                const Plane mp{co.a, dot(co.a, (co.v + c2.v) * Q::half())};
                if (closedConic(sectionOf(mp, o).type) && closedConic(sectionOf(mp, c).type)) { const int pid = planeOf(mp); splits_.push_back({pid, o, c}); }
                continue;
              }
              const int pid = planeOf(rp);
              if (sameCurve(Plane{planes_[pid].n, planes_[pid].d}, o, c)) splits_.push_back({pid, o, c});
              continue;
            }
          }
          conePairs.push_back({isSph(o) ? c : o, isSph(o) ? o : c});  // the carrier (a ruled surface) first
        }
      // When all common points of such a pair lie in one or two rational planes (they share whole conics there, or touch
      // along one), those planes become auxiliary planes with a shared curve, and no quartic is needed. (Otherwise no
      // registered plane can contain a whole conic of both.)
      std::vector<char> split(conePairs.size(), 0);
      for (size_t ip = 0; ip < conePairs.size(); ++ip) {
        const int x = conePairs[ip][0], y = conePairs[ip][1];
        const std::vector<Plane> pls = pencilPlanes(quadOf(x), quadOf(y));
        if (pls.empty()) continue;
        for (const Plane& pl : pls) { const int pp = planeOf(pl); if (sameCurve(Plane{planes_[pp].n, planes_[pp].d}, x, y)) splits_.push_back({pp, std::min(x, y), std::max(x, y)}); }
        split[ip] = 1;
      }
      for (size_t ip = 0; ip < conePairs.size(); ++ip) {
        if (split[ip]) continue;
        const int i = conePairs[ip][0], j = conePairs[ip][1];
        qpairId_[{std::min(i, j), std::max(i, j)}] = (int)qpairs_.size(); qpairs_.push_back(QPair{i, j, false}); M_.quartics.push_back({i, j});
        if (isSph(j)) scDir_[j - K_] = -2;
      }
      qverts_.assign(qpairs_.size(), {});
    }
    for (int i = 0; i < J_; ++i)
      for (int j = i + 1; j < J_; ++j) {
        if (farPair(K_ + i, K_ + j)) continue;
        if (isZero(sphs_[j].c - sphs_[i].c)) continue;  // concentric with different radii: disjoint
        Plane rp = radicalPlane(sphs_[i], sphs_[j]);
        if (planeSphere(rp, sphs_[i]).type == ConicType::Circle) planeOf(rp);
      }
    frozen_ = true;
    M_.cyls = cyls_; M_.sphs = sphs_; M_.cones = cones_;
    // (the conic of plane p and surface q has the number p * Q_ + q; it is worked out when first asked for - see conicAt)
    for (const auto& sp : splits_) conicSame_[(size_t)sp[0] * Q_ + sp[2]] = (size_t)sp[0] * Q_ + sp[1];  // one curve, one description
    // per sphere: a sweep axis and a seam (half of a great circle through the poles) in general position
    for (int j = 0; j < J_; ++j) {
      const Sphere& sp = sphs_[j]; SphSweep sw;
      auto cuts = [&](size_t p) { return conicAt(p * Q_ + K_ + j).type == ConicType::Circle; };
      for (int k = attempt;; ++k) {
        auto d = rayDir(k + 11 + 3 * j); sw.ax = V3(Q(d[0]), Q(d[1]), Q(d[2])); bool ok = true;
        if (scDir_[j] >= 0) {
          // crossed by cylinders: the sweep runs at a right angle to their axis. Then the curve on the sphere goes up and
          // down only at folds and in the plane through the axis along the sweep - points of degree four, not eight.
          const Cylinder& cy = cyls_[scDir_[j]]; Conic ref = planeCylinder(Plane{cy.a, dot(cy.a, cy.c)}, cy);
          sw.ax = ref.u * Q(d[0]) + ref.w * Q(d[1] + 2 * d[2]);
          if (isZero(sw.ax)) continue;
        }
        sw.axax = dot(sw.ax, sw.ax);
        for (size_t p = 0; p < planes_.size() && ok; ++p) {
          if (!cuts(p)) continue;
          const V3& n = planes_[p].n; Q e = planes_[p].d - dot(n, sp.c), na = dot(n, sw.ax);
          // a circle of latitude, or a circle through a pole. (With a crossing cylinder the sweep axis is not free: a plane at a
          // right angle to the cylinder through the centre always passes through the poles. The sweep copes with vertices there.)
          if (isZero(cross(n, sw.ax)) || (scDir_[j] < 0 && e * e * sw.axax == sp.r2 * na * na)) ok = false;
        }
        if (ok) break;
      }
      int ml = 0;
      for (int c = 1; c < 3; ++c) if (std::fabs(sw.ax[c].toDouble()) < std::fabs(sw.ax[ml].toDouble())) ml = c;
      V3 e1 = cross(sw.ax, V3(Q(ml == 0), Q(ml == 1), Q(ml == 2))), e2 = cross(sw.ax, e1);
      for (int k = attempt * 7 + 1;; ++k) {
        sw.mN = e1 * Q(k) + e2 * Q(2 * k + 3 + j); bool ok = true;
        for (size_t p = 0; p < planes_.size() && ok; ++p) if (cuts(p) && isZero(cross(planes_[p].n, sw.mN))) ok = false;
        if (ok) break;
      }
      sw.sd = cross(sw.mN, sw.ax);
      sweep_.push_back(sw);
    }
    for (int ci = 0; ci < K_; ++ci) refConic_.push_back(planeCylinder(Plane{cyls_[ci].a, dot(cyls_[ci].a, cyls_[ci].c)}, cyls_[ci]));
    refConic_.resize(KJ_);
    quad_.resize(Q_); frame_.resize(Q_);
    for (int qi = 0; qi < Q_; ++qi) {
      if (qi < K_) { quad_[qi] = quadricOf(cyls_[qi]); frame_[qi] = ruledFrame(cyls_[qi]); }
      else if (qi < KJ_) quad_[qi] = quadricOf(sphs_[qi - K_]);
      else { quad_[qi] = quadricOf(cones_[qi - KJ_]); frame_[qi] = ruledFrame(cones_[qi - KJ_]); }
    }
    // per cone: the circle in which it meets the plane at one axis vector from the apex. Every ruling passes through one of its points.
    for (const Cone& co : cones_) refConic_.push_back(coneConic(Plane{co.a, dot(co.a, co.v) + dot(co.a, co.a)}, co));
    for (int si = 0; si < 2; ++si) sig_[si].assign(Q_, {});

    for (int si = 0; si < 2; ++si)
      for (const auto& f : S_[si]->faces) {
        if (f.patch >= 0) {  // (M5) a face on a NURBS patch: kept apart like the faces on tori; known to the generic engine cell by cell
          if (f.patch >= (int)S_[si]->patches.size() || f.planar || f.loops.empty()) throw BoolError("input", "malformed face on a NURBS patch");
          toricOp_[si] = true;
          const BezierPatch& bp = S_[si]->patches[f.patch]; int id = -1;
          for (size_t j = 0; j < npat_.size() && id < 0; ++j) if (npat_[j].du == bp.du && npat_[j].dv == bp.dv && npat_[j].h == bp.h) id = (int)j;  // (the same patch in both operands is one surface)
          if (id < 0) { id = (int)npat_.size(); npat_.push_back(bp); }
          if (patMap_[si].empty()) patMap_[si].assign(S_[si]->patches.size(), -1);
          patMap_[si][f.patch] = id;
          for (const auto& l : f.loops) for (const HalfEdge& e : l) if (e.kind != EKind::Toric || e.conic < 0 || e.conic >= (int)S_[si]->torics.size()) throw BoolError("input", "an edge of a face on a NURBS patch that is not a named arc");
          patFaces_.push_back(PatFace{si, id, f.outward, &f});
          continue;
        }
        if (f.tor >= 0) {  // a face on a torus: kept apart (only the generic engine works with tori)
          if (f.tor >= (int)S_[si]->tori.size()) throw BoolError("input", "face on a torus without a torus");
          if (!f.loops.empty()) toricOp_[si] = true;  // (faces cut out of a torus: only the generic engine can work with this operand)
          const Torus& t = S_[si]->tori[f.tor]; int id = -1;
          if (isZero(t.a) || t.r.sign() <= 0 || !(t.r < t.R)) throw BoolError("input", "invalid torus");
          for (size_t j = 0; j < tori_.size() && id < 0; ++j) if (isZero(tori_[j].c - t.c) && isZero(cross(tori_[j].a, t.a)) && tori_[j].R == t.R && tori_[j].r == t.r) id = (int)j;
          if (id < 0) { id = (int)tori_.size(); tori_.push_back(t); }
          torFaces_.push_back(TorFace{si, id, f.outward, &f});
          continue;
        }
        InFace in; in.solid = si; in.planar = f.planar; in.outward = f.outward; in.src = &f;
        if (f.planar) { in.plane = planeOf(f.pl); in.sigma = dot(planes_[in.plane].n, f.pl.n).sign(); in.pl = f.pl; }
        else {
          const int nc = (int)S_[si]->cyls.size(), ns = (int)S_[si]->sphs.size(), idx = f.cone >= 0 ? nc + ns + f.cone : f.sph >= 0 ? nc + f.sph : f.cyl;
          if (idx < 0 || idx >= (int)surfMap_[si].size() || (f.cone < 0 && f.sph >= ns) || (f.cone < 0 && f.sph < 0 && f.cyl >= nc)) throw BoolError("input", "curved face without a surface");
          in.surf = surfMap_[si][idx];
        }
        for (int c = 0; c < 3; ++c) { in.lo[c] = 1e300; in.hi[c] = -1e300; }
        auto grow = [&](int c, double lo, double hi) { in.lo[c] = std::min(in.lo[c], lo); in.hi[c] = std::max(in.hi[c], hi); };
        for (const auto& l : f.loops) {
          std::vector<HalfEdge> L;
          for (HalfEdge e : l) {
            if (e.kind == EKind::Toric) {  // kept as it is; its sample points bound the face's box
              if (e.conic < 0 || e.conic >= (int)S_[si]->torics.size()) throw BoolError("input", "edge on a torus without its arc");
              toricOp_[si] = true;
              for (const auto& x : S_[si]->torics[e.conic].pts) for (int c = 0; c < 3; ++c) grow(c, x[c], x[c]);
              L.push_back(std::move(e)); continue;
            }
            if (e.kind == EKind::Quartic) {
              if (f.planar || e.conic < 0 || e.conic >= (int)S_[si]->quartics.size() || e.mid < 0) throw BoolError("input", "malformed edge on a curve between two cylinders");
              int g0 = surfMap_[si].at(S_[si]->quartics[e.conic][0]), g1 = surfMap_[si].at(S_[si]->quartics[e.conic][1]);
              auto it = qpairId_.find({std::min(g0, g1), std::max(g0, g1)});
              if ((g0 != in.surf && g1 != in.surf) || it == qpairId_.end()) throw BoolError("input", "edge on a curve between cylinders that do not cross");
              e.qo = g0 == in.surf ? g1 : g0; e.conic = it->second;
              const MVertex& vm = vert(si, e.mid);
              // on a cylinder the arc is described on that cylinder; on a sphere, on the cylinder that crosses it
              const int cq = (in.surf < K_ || in.surf >= KJ_) ? in.surf : e.qo, oq = cq == in.surf ? e.qo : in.surf;
              auto keyOn = [&](const MVertex& v) { return cq < K_ ? makeKey(refConic_[cq], v) : coneKey(cq, v); };
              const bool fa = cq >= KJ_ && isApex(cq, vert(si, e.from)), ta = cq >= KJ_ && isApex(cq, vert(si, e.to));  // (an end in the apex of the cone: the ruling the arc arrives on)
              if (fa && ta) throw BoolError("input", "an arc from the apex of a cone to the same apex");
              ConicKey km = keyOn(vm), kf, kt; bool fw;
              if (!fa) kf = keyOn(vert(si, e.from));
              if (!ta) kt = keyOn(vert(si, e.to));
              if (fa) { auto lk = limitKey(cq, oq, km, kt); kf = lk.first; fw = !lk.second; }
              else if (ta) { auto lk = limitKey(cq, oq, km, kf); kt = lk.first; fw = lk.second; }
              else fw = keyBetween(kf, km, kt);  // the arc runs with increasing angle on that surface
              e.ka = fw ? kf : kt; e.kb = fw ? kt : kf; e.qsheet = sheetOf(cq, oq, vm); e.rev = !fw;
              if (e.qsheet == 0) throw BoolError("input", "malformed edge on a curve between two cylinders");
              for (int c = 0; c < 3; ++c) grow(c, vm.p[c], vm.p[c]);
            } else if (e.kind != EKind::Line) {
              if (e.conic < 0 || e.conic >= (int)S_[si]->conics.size()) throw BoolError("input", "curved edge without a conic");
              int pc = planeOf(S_[si]->conicPlane[e.conic]), cc = surfMap_[si].at(S_[si]->conicCyl[e.conic]);
              if (f.planar && pc != in.plane) throw BoolError("input", "curved edge does not lie on its face");  // (a curved face may name the curve through another surface that shares it)
              e.conic = pc * Q_ + (f.planar ? cc : in.surf);  // a curved face names the conic through its own surface
              const Conic& k = conicAt(e.conic);
              if (!closedConic(k.type) && !(openConic(k.type) && e.kind == EKind::Arc)) throw BoolError("input", "arc edge on a plane that does not cut the surface in a conic");
              if (e.kind == EKind::Arc) {
                const MVertex& va = vert(si, e.rev ? e.to : e.from); const MVertex& vb = vert(si, e.rev ? e.from : e.to);
                e.ka = makeKey(k, va); e.kb = makeKey(k, vb);
              }
              if (openConic(k.type)) {
                // the arc lies in the rectangle (of the conic's frame) spanned by its end points and the height of the conic's lowest point
                if (e.ka.quad > 1 || e.kb.quad > 1 || !keyLess(e.ka, e.kb)) throw BoolError("input", "malformed arc on an open conic");
                const double uu = dot(k.u, k.u).toDouble(), ww = dot(k.w, k.w).toDouble(), al = k.alpha.toDouble(), be = k.beta.toDouble();
                auto yOf = [&](double x) { return k.type == ConicType::Hyperbola ? std::sqrt(be * (1 + x * x / al)) : be + x * x / al; };
                const double xa = e.ka.x.toDouble(), xb = e.kb.x.toDouble(), ylo = (xa > 0) == (xb > 0) ? std::min(yOf(xa), yOf(xb)) : yOf(0), yhi = std::max(yOf(xa), yOf(xb));
                for (double x : {xa, xb}) for (double y : {ylo * 0.999999, yhi * 1.000001})
                  for (int c = 0; c < 3; ++c) { double v = k.center[c].toDouble() + k.u[c].toDouble() * x / uu + k.w[c].toDouble() * y / ww; grow(c, v, v); }
              } else if (e.kind == EKind::Arc && !std::getenv("GEONEL_WIDEARCS")) {
                // An arc of a circle or an ellipse: its two ends and the points in between where a coordinate turns round
                // (the arc runs counter-clockwise from ka to kb in the conic's frame; in doubles, with room - the box is a filter).
                // Until 2026-12-03 the box of the whole conic was taken: a small face that ends on a large circle then came
                // near everything (the walls of a recess in a domed head, see docs/DECISIONS.md).
                const double uu = dot(k.u, k.u).toDouble(), ww = dot(k.w, k.w).toDouble(), sa = std::sqrt(k.alpha.toDouble()) * 1.000001, sb = std::sqrt(k.beta.toDouble()) * 1.000001, pi = 3.14159265358979323846;
                auto angle = [&](const MVertex& v) { double x = 0, y = 0; for (int c = 0; c < 3; ++c) { x += (v.p[c] - k.center[c].toDouble()) * k.u[c].toDouble(); y += (v.p[c] - k.center[c].toDouble()) * k.w[c].toDouble(); } return std::atan2(y / sb, x / sa); };
                const MVertex& va = vert(si, e.rev ? e.to : e.from); const MVertex& vb = vert(si, e.rev ? e.from : e.to);
                double t0 = angle(va), t1 = angle(vb); if (t1 <= t0 + 1e-9) t1 += 2 * pi;  // (the same point twice: the whole conic)
                t0 -= 1e-6; t1 += 1e-6;
                for (int c = 0; c < 3; ++c) {
                  const double A = k.u[c].toDouble() * sa / uu, Bc = k.w[c].toDouble() * sb / ww, m = k.center[c].toDouble();
                  auto at = [&](double t) { const double v = m + A * std::cos(t) + Bc * std::sin(t); grow(c, v, v); };
                  at(t0); at(t1); grow(c, va.p[c], va.p[c]); grow(c, vb.p[c], vb.p[c]);
                  const double ts = std::atan2(Bc, A);  // the coordinate is largest there, smallest half a turn on
                  for (int j = -4; j <= 4; ++j) { const double t = ts + j * pi; if (t >= t0 && t <= t1) at(t); }
                }
              } else {
              double rm = std::sqrt(k.semiMajor2.toDouble()) * 1.000001;
              // (a vector in the plane of the conic, no longer than the major half axis, reaches at most rm * sqrt(1 - n_c^2 / n.n) along coordinate c)
              const V3& pn = planes_[pc].n; const double nn = dot(pn, pn).toDouble();
              for (int c = 0; c < 3; ++c) { const double nc = pn[c].toDouble(), f = std::sqrt(std::max(0.0, 1 - nc * nc / nn)) * 1.000001 + 1e-9; grow(c, k.center[c].toDouble() - rm * f, k.center[c].toDouble() + rm * f); }
              }
            }
            if (e.kind == EKind::Line && isZero(e.ld)) throw BoolError("input", "straight edge without a direction");
            if (e.kind != EKind::Closed) for (int c = 0; c < 3; ++c) grow(c, vert(si, e.from).p[c], vert(si, e.from).p[c]);
            L.push_back(std::move(e));
          }
          in.loops.push_back(std::move(L));
        }
        for (int c = 0; c < 3; ++c) { double pad = 1e-6 * (1 + std::fabs(in.lo[c]) + std::fabs(in.hi[c])); in.lo[c] -= pad; in.hi[c] += pad; }
        if (in.surf >= KJ_ && f.loops.size() == 2 && !std::getenv("GEONEL_WIDEARCS")) {
          const Cone& co = cones_[in.surf - KJ_]; bool round = true, allTor = true; int tor = -1;
          for (const auto& l : f.loops) {
            if (l.size() == 1 && l[0].kind == EKind::Closed) { allTor = false; continue; }
            for (const HalfEdge& e : l) {
              if (e.kind != EKind::Toric) { round = false; break; }
              const int t = S_[si]->torics[e.conic].tor;
              if (t < 0 || (tor >= 0 && t != tor)) { round = false; break; }
              tor = t;
            }
            if (round && tor >= 0) { const Torus& T = S_[si]->tori[tor]; round = isZero(cross(T.a, co.a)) && isZero(cross(T.c - co.v, co.a)); }
            if (!round) break;
          }
          in.noApex = round; if (round && allTor) in.holeTor = tor;
        }
        if (in.surf >= KJ_ && !in.noApex) for (int c = 0; c < 3; ++c) { double v = cones_[in.surf - KJ_].v[c].toDouble(); grow(c, v, v); }
        if (f.planar) planar_[si].push_back((int)F_.size()); else sig_[si][in.surf].push_back((int)F_.size());
        F_.push_back(std::move(in));
      }
    onPlane_.assign(planes_.size(), {});
    for (size_t i = 0; i < F_.size(); ++i) if (F_[i].planar) onPlane_[F_[i].plane].push_back((int)i);
  }

  MixedSolid run() {
    for (int si = 0; si < 2; ++si)
      if (!analyze(*S_[si]).closed) throw BoolError("input", std::string("solid ") + (si ? "B" : "A") + " is not closed");
    if (!tori_.empty()) throw BoolError("unsupported", "a torus (only the generic engine works with tori)");
    if (!npat_.empty()) throw BoolError("unsupported", "a face on a NURBS patch (only the generic engine works with them)");
    conicCV_.assign(planes_.size() * (size_t)Q_, {}); sRuls_.assign(Q_, {}); conicAlias_.assign(planes_.size() * (size_t)Q_, -1);
    for (size_t pi = 0; pi < qpairs_.size(); ++pi) {  // straight lines shared by two surfaces
      const QPair& qp = qpairs_[pi];
      if (!isRuled(qp.i) || !isRuled(qp.j) || hform(qp.i, qp.j).A.sign() != 0) continue;
      for (const auto& pt : breaks(qp.i, qp.j).shared) lines_.push_back(SharedLine{(int)pi, qp.i, qp.j, pt.first, pt.second, {}, -1});
    }
    const bool times = std::getenv("GEONEL_TIMES") != nullptr; auto tk = std::chrono::steady_clock::now();  // GEONEL_TIMES=1: where the time goes, per stage
    auto lap = [&](const char* what) { if (!times) return; const auto now = std::chrono::steady_clock::now(); std::fprintf(stderr, "    [special] %-10s %10.1f ms\n", what, std::chrono::duration<double, std::milli>(now - tk).count()); tk = now; };
    for (size_t p = 0; p < planes_.size(); ++p) plane((int)p);
    lap("planes"); quartics();
    lap("quartics"); for (int ci = 0; ci < K_; ++ci) sigma(ci);
    lap("cylinders"); for (int j = 0; j < J_; ++j) sphere(j);
    lap("spheres"); for (int j = 0; j < C_; ++j) cone(KJ_ + j);
    lap("cones"); cleanup();
    lap("cleanup");
    return std::move(M_);
  }

 protected:
  struct InFace {
    int solid = 0; bool planar = true; int plane = -1, sigma = 0, surf = -1; bool outward = true; Plane pl;  // surf: index of the curved surface
    std::vector<std::vector<HalfEdge>> loops;  // conic ids and keys re-expressed in this run's conic table
    double lo[3], hi[3]; const MFace* src = nullptr;  // (src: the face as it came in)
    // A face on a cone that certainly does not hold the apex: it has two loops, and each goes once round the axis (a
    // closed conic; or arcs on a torus about the same axis - the cone and that torus share circles only, and a loop
    // within them is one whole circle). Such a face lies between its loops. holeTor: all its edges are on that torus
    // (number in the operand's tori) - no point of the face is nearer to the axis than the torus is.
    bool noApex = false; int holeTor = -1;
    // for faces with many edges: the edges sorted into strips across the first ray direction of coverPlanar (filled on first use)
    struct Strips { bool built = false, use = false; double t0 = 0, dt = 1; int B = 0; std::vector<std::vector<int>> strip; std::vector<int> always; std::vector<std::pair<int, int>> edges; };
    mutable Strips strips[2];             // [1]: without the loops that are set aside
    mutable std::vector<char> asideLoop;  // per loop: set aside (generic engine: a hole far from the other operand, put back unchanged)
    mutable std::vector<std::vector<std::array<Iv, 6>>> endIv;
    mutable std::vector<std::vector<std::array<double, 6>>> conicBox;  // per edge on a closed conic: a box around that conic  // per edge: intervals (in doubles) that hold its two end points; filled on first use
  };
  struct CVx { int vid; ConicKey key; };
  struct SRul { int vlo, vhi; };

  const MixedSolid* S_[2]; Op op_;
  MixedSolid joined_[2];                                         // an operand that carried copies of pinched vertices, with them joined (S_ points here then)
  std::vector<Torus> tori_;                                      // the tori of both operands, each once
  struct TorFace { int solid, tor; bool outward; const MFace* f; };  // their faces
  // (M5) NURBS patches of both operands, each once (the same control points = the same surface), and the faces on them
  struct PatFace { int solid, patch; bool outward; const MFace* f; };
  std::vector<BezierPatch> npat_; std::vector<PatFace> patFaces_; std::vector<int> patMap_[2];  // patMap_: the operand's patch number -> index into npat_
  bool toricOp_[2] = {false, false};                             // the operand has faces cut out of a torus, or edges on one
  std::vector<TorFace> torFaces_;
  std::vector<Cylinder> cyls_; std::vector<int> surfMap_[2]; int K_ = 0;  // cylinders; parallel ones share their axis vector
  std::vector<Sphere> sphs_; int J_ = 0, KJ_ = 0, Q_ = 0;  // curved surfaces are numbered: cylinders 0..K-1, spheres K..KJ-1, cones KJ..Q-1
  std::vector<Cone> cones_; int C_ = 0;                     // each cone is one nappe: the half (X-v).a >= 0
  bool isSph(int q) const { return q >= K_ && q < KJ_; }
  bool isCone(int q) const { return q >= KJ_; }
  struct SphSweep { V3 ax, mN, sd; Q axax; };     // sweep axis; the seam is the half (X-c).sd > 0 of the great circle (X-c).mN = 0
  std::vector<SphSweep> sweep_;
  Poly linePoly(int qi, const V3& p, const V3& d) const { return qi < K_ ? lineCylinderPoly(cyls_[qi], p, d) : qi < KJ_ ? lineSpherePoly(sphs_[qi - K_], p, d) : lineConePoly(cones_[qi - KJ_], p, d); }
  // Where the line p + s*d meets surface qi (for a cone: its nappe only). tangent: the line touches the surface (or passes
  // through the apex of the cone) - one root that counts twice.
  std::vector<AlgReal> lineRoots(int qi, const V3& p, const V3& d, bool* tangent = nullptr) const {
    Poly f = linePoly(qi, p, d);
    if (f.deg() < 0) throw BoolError("curved", "line lies on a curved surface");
    std::vector<AlgReal> rs = AlgReal::roots(f);
    if (tangent) *tangent = rs.size() == 1 && f.deg() == 2;
    if (qi < KJ_) return rs;
    const Cone& co = cones_[qi - KJ_]; std::vector<AlgReal> out; const Q h0 = dot(p - co.v, co.a), h1 = dot(d, co.a);
    for (AlgReal& r : rs) if (signAffine(h0, h1, r) >= 0) out.push_back(r);
    return out;
  }
  // position of a point of cone qi (not its apex) in the cyclic order of the rulings: the key of the point in which its
  // ruling meets the reference circle
  ConicKey coneKey(int qi, const MVertex& v) const {
    const Cone& co = cones_[qi - KJ_]; const Conic& ref = refConic_[qi];
    AlgReal xn = v.lin(Q(0) - dot(co.v, ref.u), ref.u), h = v.lin(Q(0) - dot(co.v, co.a), co.a);
    if (h.sign() <= 0) internal("key of a point that is not on the nappe");
    ConicKey r; r.x = algDivide(xn.affine(Q(0), dot(co.a, co.a)), h);
    int sx = xn.sign(), sy = v.lin(Q(0) - dot(co.v, ref.w), ref.w).sign();
    r.quad = (sx > 0 && sy >= 0) ? 0 : (sx <= 0 && sy > 0) ? 1 : (sx < 0 && sy <= 0) ? 2 : 3;
    return r;
  }
  ConicKey coneKey(int qi, const V3& base, const V3& dir, const AlgReal& t) const {
    MVertex v; for (int k = 0; k < 3; ++k) v.c[k] = t.affine(base[k], dir[k]);
    return coneKey(qi, v);
  }
  ConicKey surfKey(int qi, const MVertex& v) const { return qi < K_ ? makeKey(refConic_[qi], v) : coneKey(qi, v); }
  bool isApex(int qi, const MVertex& v) const { const Cone& co = cones_[qi - KJ_]; for (int k = 0; k < 3; ++k) if (v.c[k].cmp(co.v[k]) != 0) return false; return true; }
  std::vector<Conic> refConic_;                                                       // per cylinder: its circle in the plane through its base point
  std::vector<PKey> planes_; std::map<PKey, int, PKeyLess> planeId_; bool frozen_ = false;
  std::vector<InFace> F_; std::vector<int> planar_[2]; std::vector<std::vector<int>> sig_[2]; std::vector<std::vector<int>> onPlane_;
  std::vector<std::vector<CVx>> conicCV_;   // per conic (plane * Q + surface): its vertices in counter-clockwise order
  std::vector<std::array<int, 3>> splits_;  // (plane, i, j): cylinders i < j of equal radius with meeting axes share an ellipse in that plane
  struct Touch { int i, j; V3 base, dir; AlgReal t; };  // surfaces i and j touch in the point base + t*dir and do not cross
  std::vector<Touch> touch_;
  std::vector<int> scDir_;                  // per sphere: a cylinder that crosses it (all of them are parallel), or -1
  struct QPair { int i, j; bool node = false; };  // crossing surfaces: cylinders i < j, or cylinder i and sphere j (as surface number, >= K_)
  // Everything about such a curve is read off the forms that the surfaces take on the rulings of a cylinder or a cone
  // (RuledFrame / HForm in curved.hpp): on the ruling (u, v) of the carrier c, the other surface o is A h^2 + 2 b h + c = 0.
  std::vector<Quadric> quad_; std::vector<RuledFrame> frame_;  // per curved surface (frames: cylinders and cones)
  mutable std::map<std::pair<int, int>, HForm> hf_;
  bool isRuled(int q) const { return q < K_ || q >= KJ_; }
  const HForm& hform(int c, int o) const {
    auto it = hf_.find({c, o});
    if (it == hf_.end()) it = hf_.emplace(std::make_pair(c, o), hformOn(frame_[c], quad_[o])).first;
    return it->second;
  }
  struct UVH { AlgReal u, v, h; };
  // the ruling (u, v) through a point X of the ruled surface c and its position h on it
  UVH chart(int c, const std::array<AlgReal, 3>& X) const {
    const RuledFrame& f = frame_[c]; UVH r;
    auto lin = [&](const V3& l, const Q& sc) { return AlgReal::combine(Q(0) - dot(f.o, l) * sc, l[0] * sc, X[0], l[1] * sc, X[1], l[2] * sc, X[2]); };
    if (!f.cone) { r.u = lin(f.e1, Q(1) / f.gu); r.v = lin(f.e2, Q(1) / f.gv); r.h = lin(f.a, Q(1) / f.aa); return r; }
    AlgReal t = lin(f.a, Q(1) / f.aa);
    if (t.sign() <= 0) internal("chart of a point that is not on the nappe");
    r.h = algDivide(AlgReal(Q(1)), t); r.u = AlgReal::times(lin(f.e1, Q(1) / f.gu), r.h); r.v = AlgReal::times(lin(f.e2, Q(1) / f.gv), r.h);
    return r;
  }
  std::array<AlgReal, 3> rulingPoint(int c, const AlgReal& u, const AlgReal& v, const AlgReal& h) const {
    const RuledFrame& f = frame_[c]; std::array<AlgReal, 3> x;
    for (int k = 0; k < 3; ++k) {
      if (!f.cone) x[k] = AlgReal::combine(f.o[k], f.e1[k], u, f.e2[k], v, f.a[k], h);
      else x[k] = algDivide(AlgReal::combine(f.a[k], f.e1[k], u, f.e2[k], v, Q(0), u), h).affine(f.o[k], Q(1));
    }
    return x;
  }
  // value of a form at (u, v, h), and of half its derivative in h
  static AlgReal formB(const HForm& f, const UVH& p) { return AlgReal::combine(f.b[0], f.b[1], p.u, f.b[2], p.v, Q(0), p.u); }
  static AlgReal formC(const HForm& f, const UVH& p) {
    AlgReal uu = AlgReal::times(p.u, p.u), uv = AlgReal::times(p.u, p.v), vv = AlgReal::times(p.v, p.v);
    return AlgReal::combine(Q(0), Q(1), AlgReal::combine(f.c[5], f.c[0], uu, f.c[1], uv, f.c[2], vv), f.c[3], p.u, f.c[4], p.v);
  }
  // is the point on the nappe of every cone among the given surfaces? (always true for other surfaces)
  // (withApex: the apex of a cone counts as a point of its nappe)
  bool onNappes(const std::array<AlgReal, 3>& X, std::initializer_list<int> qs, bool withApex = false) const {
    for (int q : qs) if (isCone(q)) { const Cone& co = cones_[q - KJ_]; if (AlgReal::combine(Q(0) - dot(co.v, co.a), co.a[0], X[0], co.a[1], X[1], co.a[2], X[2]).sign() < (withApex ? 0 : 1)) return false; }
    return true;
  }
  std::vector<QPair> qpairs_; std::map<std::pair<int, int>, int> qpairId_; std::vector<std::set<int>> qverts_;  // per pair: the vertices on both
  // A straight line that two surfaces share: the ruling (u, v) of the ruled surface i that lies on j as well (a ruling of j too).
  // On both surfaces it is a ruling piece between consecutive vertices, like a ruling that lies in a plane of the model.
  struct SharedLine { int pair, i, j; AlgReal u, v; std::set<int> verts; int cross = -1; };
  std::vector<SharedLine> lines_;
  std::array<AlgReal, 3> linePoint(const SharedLine& sl, const AlgReal& t) const {  // cone: apex + t*d; cylinder: base point + t*a
    const RuledFrame& fr = frame_[sl.i]; std::array<AlgReal, 3> x;
    for (int k = 0; k < 3; ++k) {
      if (fr.cone) x[k] = AlgReal::times(t, AlgReal::combine(fr.a[k], fr.e1[k], sl.u, fr.e2[k], sl.v, Q(0), sl.u)).affine(fr.o[k], Q(1));
      else x[k] = AlgReal::combine(fr.o[k], fr.e1[k], sl.u, fr.e2[k], sl.v, fr.a[k], t);
    }
    return x;
  }
  // An atomic arc of such a curve, described on both cylinders (index 0: cylinder i, 1: cylinder j): on i it runs from va to vb with
  // increasing angle; ka..kb is its range of angles on each; sheet: above (+1) or below (-1) the middle of the chord; fwd1: it runs
  // with increasing angle on j as well.
  struct QArc { int pair, va, vb, mid; int sheet[2]; ConicKey ka[2], kb[2]; bool fwd1; };
  std::vector<QArc> qarcs_; std::vector<std::vector<int>> qarcsOf_;
  std::vector<int> conicAlias_;             // per conic: the conic under which that curve is kept (differs for a circle shared by two spheres)
  std::vector<std::vector<SRul>> sRuls_;    // per cylinder: pieces of its rulings that lie in a registered plane
  MixedSolid M_;

  static const char*& where() { static thread_local const char* w = ""; return w; }  // which arrangement is being built (for error messages)
  [[noreturn]] static void internal(const char* what) { throw BoolError("internal", std::string(what) + where()); }
  const MVertex& vert(int si, int id) const { return S_[si]->verts.at(id); }
  bool apply(bool x, bool y) const {
    switch (op_) { case Op::Union: return x || y; case Op::Intersection: return x && y; default: return x && !y; }
  }
  int planeOf(const Plane& pl) {
    PKey key = canonPlane(pl);
    auto it = planeId_.find(key);
    if (it != planeId_.end()) return it->second;
    if (frozen_) internal("plane registered too late");
    int id = (int)planes_.size(); planes_.push_back(key); planeId_.emplace(key, id);
    return id;
  }

  // which sheet of the curve (ruled surface c) x (surface o) a point of the curve lies on, seen along the rulings of c:
  // +1 the root with the larger h on its ruling, -1 the smaller, 0 where the ruling touches o (a fold)
  int sheetOf(int c, int o, const MVertex& v) const {
    if (!isRuled(c)) return 1;  // a sphere has no rulings, so no folds either
    const HForm& f = hform(c, o); const RuledFrame& fr = frame_[c];
    if (f.A.sign() == 0) return 1;  // a form without a square term: one point on every ruling, no folds
    if (!fr.cone) {  // A h + b is linear in the point
      V3 l = fr.a * (f.A / fr.aa) + fr.e1 * (f.b[1] / fr.gu) + fr.e2 * (f.b[2] / fr.gv);
      return v.lin(f.b[0] - dot(fr.o, l), l).sign() * f.A.sign();
    }
    UVH p = chart(c, v.c);
    return AlgReal::combine(Q(0), f.A, p.h, Q(1), formB(f, p), Q(0), p.h).sign() * f.A.sign();
  }
  // The ruling of c through its point W meets o in the roots of the form. Is the root on the given sheet below W
  // (smaller h: -1), above it (+1), or is W itself on o (0)? The ruling must meet o.
  int sheetBelow(int c, int o, int sheet, const std::array<AlgReal, 3>& W) const {
    const HForm& f = hform(c, o); const UVH p = chart(c, W); const AlgReal bb = formB(f, p);
    if (f.A.sign() == 0) {  // one root, -c / 2b: it is below W where (2 b h + c) has the sign of b at W
      const int sbb = bb.sign();
      if (sbb == 0) internal("a ruling that does not meet the other surface in a finite point");
      return -AlgReal::combine(Q(0), Q(2), AlgReal::times(bb, p.h), Q(1), formC(f, p), Q(0), p.h).sign() * sbb;
    }
    int sg = AlgReal::combine(Q(0), f.A, AlgReal::times(p.h, p.h), Q(2), AlgReal::times(bb, p.h), Q(1), formC(f, p)).sign() * f.A.sign();
    int sb = AlgReal::combine(Q(0), f.A, p.h, Q(1), bb, Q(0), p.h).sign() * f.A.sign();
    if (sg == 0) {  // W is one of the two roots itself (possibly a point of the other nappe of a cone, which is no vertex): the upper one where sb > 0
      if (sb == 0 || (sb > 0) == (sheet > 0)) return 0;
      return sheet < 0 ? -1 : 1;
    }
    bool below = sheet < 0 ? (sg < 0 || sb > 0) : (sg > 0 && sb > 0);
    return below ? -1 : 1;
  }
  // The vertex of the result with these coordinates, or -1. Candidates come from an index on the first coordinate (in
  // doubles, with a margin: a certain mismatch otherwise); the comparison itself is exact.
  mutable std::multimap<double, int> vertIndex_; mutable size_t vertIndexed_ = 0;
  int findVertex(const MVertex& v) const {
    if (vertIndexed_ > M_.verts.size()) { vertIndex_.clear(); vertIndexed_ = 0; }
    // The index: a slanted coordinate. (Until 2026-12-03 it was x: after a cut by a plane x = const all the vertices of
    // the cut had the same key, and every search went through all of them - 12 s of a screw's cut along its axis.)
    // Points that pass the test below differ by at most 1e-6 (1 + |p_k|) in each coordinate, so their keys by less than tol.
    auto key = [](const MVertex& m) { return m.p[0] + 0.7548776662466927 * m.p[1] + 0.5698402909980532 * m.p[2]; };
    for (; vertIndexed_ < M_.verts.size(); ++vertIndexed_) vertIndex_.emplace(key(M_.verts[vertIndexed_]), (int)vertIndexed_);
    const double kv = key(v), tol = 2.5e-6 * (1 + std::fabs(v.p[0]) + std::fabs(v.p[1]) + std::fabs(v.p[2])); int best = -1;
    for (auto it = vertIndex_.lower_bound(kv - tol); it != vertIndex_.end() && it->first <= kv + tol; ++it) {
      const MVertex& o = M_.verts[it->second]; bool eq = true;
      for (int k = 0; k < 3 && eq; ++k) eq = std::fabs(o.p[k] - v.p[k]) <= 1e-6 * (1 + std::fabs(v.p[k]));
      for (int k = 0; k < 3 && eq; ++k) eq = AlgReal::cmp(o.c[k], v.c[k]) == 0;
      if (eq && (best < 0 || it->second < best)) best = it->second;
    }
    return best;
  }
  int addVertexC(const std::array<AlgReal, 3>& c, const double* known = nullptr) {  // a vertex given by its coordinates (known: their values in doubles, when at hand)
    MVertex v; v.c = c;
    for (int k = 0; k < 3; ++k) v.p[k] = known ? known[k] : c[k].toDouble();
    { const int i = findVertex(v); if (i >= 0) return i; }
    M_.verts.push_back(std::move(v));
    return (int)M_.verts.size() - 1;
  }
  // a curved surface in the coordinates X = O + u*p1 + v*p2 of a plane
  Quad2 planeQuad(int ci, const V3& O, const V3& p1, const V3& p2) const {
    const Quadric& t = quad_[ci]; const V3 mo = t.mul(O) + t.l;
    return Quad2{{t.bil(p1, p1), Q(2) * t.bil(p1, p2), t.bil(p2, p2), Q(2) * dot(mo, p1), Q(2) * dot(mo, p2), t.at(O)}};
  }
  HForm hformOf(int c, int o) const { return hform(c, o); }
  // the points of the ruled surface c on two such forms, as vertices
  std::vector<int> triplePts(int c, const HForm& f2, const HForm& f3) {
    const RuledFrame& fr = frame_[c]; std::vector<RulingPoint> pts;
    try { pts = rulingTriple(fr.gu, fr.gv, fr.K, f2, f3); }
    catch (const std::runtime_error& e) { throw BoolError("unsupported", std::string("three surfaces through one point in a special position (") + e.what() + ")"); }
    std::vector<int> out;
    for (const RulingPoint& p : pts) {
      if (fr.cone && p.h.sign() <= 0) continue;  // on the other nappe
      out.push_back(addVertexC(rulingPoint(c, p.u, p.v, p.h)));
    }
    return out;
  }
  bool onSurface(int k, const MVertex& v) const {
    const Quadric& t = quad_[k]; AlgReal acc(t.k);
    for (int i = 0; i < 3; ++i) {
      AlgReal row = AlgReal::combine(Q(2) * t.l[i], t.m[i][0], v.c[0], t.m[i][1], v.c[1], t.m[i][2], v.c[2]);
      acc = AlgReal::sum(acc, AlgReal::times(row, v.c[i]));
    }
    return acc.sign() == 0 && onNappes(v.c, {k});
  }
  // the common points of two crossing surfaces in the plane X = O + u*p1 + v*p2
  std::vector<MVertex> crossPts(int ci, int cj, const V3& O, const V3& p1, const V3& p2) const {
    for (int tt = 0; tt < 2; ++tt) {
      // A plane through the apex of a cone that lies on the other surface: the apex is a common point in which the
      // cone's section is singular (the rulings cross there). It is known anyway; the other common points are found
      // ruling by ruling: on apex + s*d the other surface is s^2 B(d, d) + 2 s g.d = 0 (g: half its gradient at the apex).
      const int c = tt ? cj : ci, o = tt ? ci : cj;
      if (!isCone(c)) continue;
      const Cone& co = cones_[c - KJ_]; const V3 Np = cross(p1, p2); const Quadric& to = quad_[o];
      if (dot(co.v - O, Np).sign() != 0 || to.at(co.v).sign() != 0) continue;
      std::vector<MVertex> out;
      const Conic k = coneConic(Plane{Np, dot(Np, O)}, co);
      if (k.type != ConicType::OneRay && k.type != ConicType::TwoRays) return out;
      const V3 g = to.mul(co.v) + to.l;
      for (int sd = 0; sd < (k.type == ConicType::OneRay ? 1 : 2); ++sd) {
        const V3 d0 = k.w, d1 = sd ? k.u : k.u * Q(-1);  // d = d0 + sigma*d1
        const Poly den({to.bil(d0, d0), Q(2) * to.bil(d0, d1), to.bil(d1, d1)}), num({Q(-2) * dot(g, d0), Q(-2) * dot(g, d1)});
        const int sden = k.offset.signOf(den);
        if (sden == 0) continue;  // no second point on this ruling (or the whole ruling lies on o: a shared line, which has its own vertices)
        const AlgReal sp = k.offset.quotient(num, den);
        if (sp.sign() <= 0) continue;  // the apex again, or the other nappe
        MVertex mv;
        for (int q = 0; q < 3; ++q) { mv.c[q] = AlgReal::times(sp, k.offset.affine(d0[q], d1[q])).affine(co.v[q], Q(1)); mv.p[q] = mv.c[q].toDouble(); }
        if (!onNappes(mv.c, {o})) continue;
        out.push_back(std::move(mv));
      }
      return out;
    }
    ConicPair cp;
    try { cp = conicConic(planeQuad(ci, O, p1, p2), planeQuad(cj, O, p1, p2)); }
    catch (const std::runtime_error&) { throw BoolError("unsupported", "two crossing surfaces in a plane: no separating direction found"); }
    if (cp.overlap) throw BoolError("unsupported", "two crossing surfaces share a whole curve in a plane - not supported yet");
    std::vector<MVertex> out;
    for (auto& pt : cp.pts) {
      MVertex mv;
      for (int k = 0; k < 3; ++k) { mv.c[k] = AlgReal::combine(O[k], p1[k], pt.u, p2[k], pt.v, Q(0), pt.u); mv.p[k] = mv.c[k].toDouble(); }
      if (!onNappes(mv.c, {ci, cj})) continue;
      out.push_back(std::move(mv));
    }
    return out;
  }
  // the same, as vertices
  std::vector<int> planeCross(int ci, int cj, const V3& O, const V3& p1, const V3& p2) {
    std::vector<int> out;
    for (const MVertex& mv : crossPts(ci, cj, O, p1, p2)) out.push_back(addVertexC(mv.c));
    return out;
  }
  int addVertex(const V3& base, const V3& dir, const AlgReal& t) {
    MVertex v;
    double td = t.toDouble();
    (void)td;  // (base + td*dir in doubles can lose every digit when base and dir are huge and nearly cancel: the exact value is rounded instead)
    for (int k = 0; k < 3; ++k) { v.c[k] = t.affine(base[k], dir[k]); v.p[k] = v.c[k].toDouble(); }
    { const int i = findVertex(v); if (i >= 0) return i; }
    M_.verts.push_back(std::move(v));
    return (int)M_.verts.size() - 1;
  }

  // ---------------------------------------------------------------- exact membership tests on the operands
  // The conic in which plane p cuts the curved surface q, under the number p * Q_ + q. Worked out on first use: a
  // model with many planes and many curved surfaces has far more such pairs than it ever looks at.
  mutable std::unordered_map<size_t, Conic> conicCache_; std::map<size_t, size_t> conicSame_;
  Plane conicPlaneAt(size_t id) const { const PKey& k = planes_[id / (size_t)Q_]; return Plane{k.n, k.d}; }
  const Conic& conicAt(size_t id) const {
    auto it = conicCache_.find(id);
    if (it != conicCache_.end()) return it->second;
    const auto same = conicSame_.find(id);
    if (same != conicSame_.end()) { Conic c = conicAt(same->second); return conicCache_.emplace(id, std::move(c)).first->second; }
    const Plane pl = conicPlaneAt(id); const int qi = (int)(id % (size_t)Q_);
    return conicCache_.emplace(id, qi < K_ ? planeCylinder(pl, cyls_[qi]) : qi < KJ_ ? planeSphere(pl, sphs_[qi - K_]) : coneConic(pl, cones_[qi - KJ_])).first->second;
  }
  static bool outsideBox(const InFace& f, const V3& p) {
    for (int c = 0; c < 3; ++c) if (p[c].hi < f.lo[c] || p[c].lo > f.hi[c]) return true;
    return false;
  }
  // Rational point p in the plane of planar face f: +1 inside, 0 on the boundary, -1 outside.
  // intervals in doubles that hold the end points of the edges of a face (for the filters in front of the exact tests)
  const std::vector<std::vector<std::array<Iv, 6>>>& endIntervals(const InFace& f) const {
    if (f.endIv.size() == f.loops.size()) return f.endIv;
    f.endIv.clear(); f.conicBox.clear();
    for (const auto& l : f.loops) {
      f.endIv.emplace_back(); f.conicBox.emplace_back();
      for (const auto& e : l) {
        std::array<Iv, 6> a; for (Iv& x : a) x = ivAll();
        if (e.kind != EKind::Closed) for (int w = 0; w < 2; ++w) {
          const MVertex& v = vert(f.solid, w ? e.to : e.from);
          for (int k = 0; k < 3; ++k) a[3 * w + k] = Iv{v.c[k].lo().lo, v.c[k].hi().hi};
        }
        f.endIv.back().push_back(a);
        // a box around the whole conic of an edge that is an arc of a closed conic (lo > hi: none)
        std::array<double, 6> cb{1, 1, 1, 0, 0, 0};
        if ((e.kind == EKind::Arc || e.kind == EKind::Closed) && e.conic >= 0) {
          const Conic& k = conicAt(e.conic);
          if (closedConic(k.type)) { const double rm = std::sqrt(k.semiMajor2.toDouble()) * 1.000001; for (int c = 0; c < 3; ++c) { const double m = k.center[c].toDouble(), pad = 1e-6 * (1 + std::fabs(m) + rm); cb[c] = m - rm - pad; cb[3 + c] = m + rm + pad; } }
        }
        f.conicBox.back().push_back(cb);
      }
    }
    return f.endIv;
  }
  // (reduced: the loops that are set aside do not count - the face with those holes filled)
  int coverPlanar(const InFace& f, const V3& p, bool reduced = false) const {
    if (outsideBox(f, p)) return -1;
    const bool red = reduced && !f.asideLoop.empty();
    const auto& ends = endIntervals(f); const Iv ip[3] = {iv(p[0]), iv(p[1]), iv(p[2])};
    const V3& N = planes_[f.plane].n;
    int ml = 0;
    for (int c = 1; c < 3; ++c) if (std::fabs(N[c].toDouble()) < std::fabs(N[ml].toDouble())) ml = c;
    V3 p1 = cross(N, V3(Q(ml == 0), Q(ml == 1), Q(ml == 2))), p2 = cross(N, p1);
    auto det = [&](const V3& x, const V3& y) { return dot(cross(x, y), N); };
    for (int att = 0; att < 40; ++att) {
      auto rd = rayDir(att + 101); V3 r = p1 * Q(rd[0]) + p2 * Q(rd[1]);
      bool in = false;
      const Iv ir[3] = {iv(r[0]), iv(r[1]), iv(r[2])}, iN[3] = {iv(N[0]), iv(N[1]), iv(N[2])};
      auto idet = [&](const Iv* x, const Iv* y) { return (x[1] * y[2] - x[2] * y[1]) * iN[0] + (x[2] * y[0] - x[0] * y[2]) * iN[1] + (x[0] * y[1] - x[1] * y[0]) * iN[2]; };
      // A face with many edges: only the edges that reach the strip of the ray's line are looked at. Across the ray,
      // a point x has the position t(x) = det(x, r); an edge whose ends lie in strips other than those of p has both
      // ends strictly on one side of the ray's line (intervals in doubles that hold the true values, and a monotone map
      // to strips), which is the case that the filter below skips anyway. First ray direction only.
      InFace::Strips& S = f.strips[red];
      auto stripOf = [&](double t) { const double x = std::floor((t - S.t0) / S.dt); return x < 0 ? 0 : x > S.B - 1 ? S.B - 1 : (int)x; };
      if (att == 0 && !S.built) {
        S.built = true;
        for (size_t li = 0; li < f.loops.size(); ++li) { if (red && f.asideLoop[li]) continue; for (size_t ei = 0; ei < f.loops[li].size(); ++ei) S.edges.push_back({(int)li, (int)ei}); }
        if (S.edges.size() >= 24) {
          std::vector<Iv> span(S.edges.size(), ivAll()); double lo = 0, hi = 0; bool any = false;
          for (size_t k = 0; k < S.edges.size(); ++k) {
            const auto& e = f.loops[S.edges[k].first][S.edges[k].second];
            if (!(e.kind == EKind::Line && e.hasCarrier)) continue;
            const auto& en = ends[S.edges[k].first][S.edges[k].second];
            const Iv a = idet(&en[0], ir), b = idet(&en[3], ir);
            if (!fin(a) || !fin(b)) continue;
            span[k] = Iv{std::min(a.lo, b.lo), std::max(a.hi, b.hi)};
            if (!any || span[k].lo < lo) lo = span[k].lo;
            if (!any || span[k].hi > hi) hi = span[k].hi;
            any = true;
          }
          if (any && hi > lo) {
            S.B = (int)std::min<size_t>(4096, S.edges.size()); S.t0 = lo; S.dt = (hi - lo) / S.B; S.strip.assign(S.B, {});
            for (size_t k = 0; k < S.edges.size(); ++k) {
              if (!fin(span[k])) { S.always.push_back((int)k); continue; }
              const int b0 = stripOf(span[k].lo), b1 = stripOf(span[k].hi);
              if (b1 - b0 >= 32) { S.always.push_back((int)k); continue; }
              for (int b = b0; b <= b1; ++b) S.strip[b].push_back((int)k);
            }
            S.use = std::isfinite(S.dt) && S.dt > 0 && S.always.size() * 4 <= S.edges.size();
          }
        }
      }
      std::vector<int> cand; bool narrowed = false;
      if (att == 0 && S.use) {
        const Iv tp = idet(ip, ir);
        if (fin(tp)) {
          cand = S.always;
          for (int b = stripOf(tp.lo); b <= stripOf(tp.hi); ++b) cand.insert(cand.end(), S.strip[b].begin(), S.strip[b].end());
          std::sort(cand.begin(), cand.end()); cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
          narrowed = true;
        }
      }
      try {
        std::map<int, std::vector<AlgReal>> croots; std::map<int, bool> ctan;  // per curved surface: where the ray meets it
        const size_t count = narrowed ? cand.size() : S.edges.size();
          for (size_t ci = 0; ci < count; ++ci) {
            const size_t li = (size_t)S.edges[narrowed ? cand[ci] : (int)ci].first, ei = (size_t)S.edges[narrowed ? cand[ci] : (int)ci].second;
            const auto& e = f.loops[li][ei];
            if (e.kind == EKind::Line && e.hasCarrier) {
              {
                // filter: both ends strictly on one side of the ray's line - no crossing; strictly on different sides -
                // one crossing of that line, counted when it lies ahead of p. Anything not certain goes the exact way.
                const auto& en = ends[li][ei];
                const Iv fp[3] = {en[0] - ip[0], en[1] - ip[1], en[2] - ip[2]}, tp[3] = {en[3] - ip[0], en[4] - ip[1], en[5] - ip[2]};
                const int sf = sgn(idet(fp, ir)), st = sgn(idet(tp, ir));
                if (sf != 2 && st != 2) {
                  if (sf == st) continue;
                  const Iv ft[3] = {en[3] - en[0], en[4] - en[1], en[5] - en[2]};
                  const int sn = sgn(idet(fp, ft)), sd = sgn(idet(ir, ft));
                  if (sn != 2 && sd != 2) { if (sn == sd) in = !in; continue; }
                }
              }
              Q den = det(r, e.ld);
              if (den.sign() == 0) { if (det(e.lp - p, e.ld).sign() == 0) throw Degenerate{}; continue; }
              Q mu = det(e.lp - p, e.ld) / den;
              if (mu.sign() < 0) continue;
              Q s = det(p - e.lp, r) / det(e.ld, r), ll = dot(e.ld, e.ld);
              const MVertex& vf = vert(f.solid, e.from); const MVertex& vt = vert(f.solid, e.to);
              int cf = vf.lin(Q(0) - dot(e.lp, e.ld) / ll, e.ld * (Q(1) / ll)).cmp(s);  // position of the end points along the edge's line
              int ct = vt.lin(Q(0) - dot(e.lp, e.ld) / ll, e.ld * (Q(1) / ll)).cmp(s);
              if (mu.sign() == 0) { if (cf * ct <= 0) return 0; continue; }
              if (cf == 0 || ct == 0) throw Degenerate{};
              if (cf * ct < 0) in = !in;
            } else if (e.kind == EKind::Line && e.ray) {  // a ruling of a cone: on the line through the apex e.lp and its other end
              const V3& a = e.ld; const Q aa_ = dot(a, a);
              const MVertex& vf = vert(f.solid, e.from); const MVertex& vt = vert(f.solid, e.to);
              AlgReal hf = vf.lin(Q(0) - dot(e.lp, a) / aa_, a * (Q(1) / aa_)), ht = vt.lin(Q(0) - dot(e.lp, a) / aa_, a * (Q(1) / aa_));  // heights above the apex
              const MVertex& vo = hf.sign() > 0 ? vf : vt;
              // X = p + mu*r lies on that line where det(X - apex, vo - apex) = 0; det(x, D) = D . (N x x)
              const V3 nr = cross(N, r), np = cross(N, p - e.lp);
              AlgReal den = vo.lin(Q(0) - dot(e.lp, nr), nr), num = vo.lin(Q(0) - dot(e.lp, np), np);
              if (den.sign() == 0) { if (num.sign() == 0) throw Degenerate{}; continue; }
              AlgReal mu = algDivide(num, den).affine(Q(0), Q(-1));
              int sm = mu.sign();
              if (sm < 0) continue;
              AlgReal hx = mu.affine(dot(p - e.lp, a) / aa_, dot(r, a) / aa_);
              int cf = AlgReal::cmp(hf, hx), ct = AlgReal::cmp(ht, hx);
              if (sm == 0) { if (cf * ct <= 0) return 0; continue; }
              if (cf == 0 || ct == 0) throw Degenerate{};
              if (cf * ct < 0) in = !in;
            } else if (e.kind == EKind::Line) {  // a ruling: the line through its start vertex along the axis of its cylinder (e.ld)
              const V3& a = e.ld; const Q aa_ = dot(a, a);
              Q den = det(r, a);
              const MVertex& vf = vert(f.solid, e.from); const MVertex& vt = vert(f.solid, e.to);
              const V3 aN = cross(a, N);  // det(X - p, a) = (X - p) . aN
              if (den.sign() == 0) { if (vf.lin(Q(0) - dot(p, aN), aN).sign() == 0) throw Degenerate{}; continue; }
              AlgReal mu = vf.lin(Q(0) - dot(p, aN) / den, aN * (Q(1) / den));  // ray parameter of the crossing
              int sm = mu.sign();
              if (sm < 0) continue;
              AlgReal hx = mu.affine(dot(p, a) / aa_, dot(r, a) / aa_);  // height of the crossing point
              AlgReal hf = vf.lin(Q(0), a * (Q(1) / aa_)), ht = vt.lin(Q(0), a * (Q(1) / aa_));
              int cf = AlgReal::cmp(hf, hx), ct = AlgReal::cmp(ht, hx);
              if (sm == 0) { if (cf * ct <= 0) return 0; continue; }
              if (cf == 0 || ct == 0) throw Degenerate{};
              if (cf * ct < 0) in = !in;
            } else {
              {
                // filter: a closed conic whose box the ray passes by is not crossed (the box has a margin of 1e-6)
                const std::array<double, 6>& cb = f.conicBox[li][ei];
                if (cb[0] <= cb[3]) { const double pd[3] = {0.5 * (ip[0].lo + ip[0].hi), 0.5 * (ip[1].lo + ip[1].hi), 0.5 * (ip[2].lo + ip[2].hi)}, rdd[3] = {0.5 * (ir[0].lo + ir[0].hi), 0.5 * (ir[1].lo + ir[1].hi), 0.5 * (ir[2].lo + ir[2].hi)}; if (rayMissesBox(pd, rdd, &cb[0], &cb[3])) continue; }
              }
              const int ci = (int)((e.conic) % Q_); const Conic& k = conicAt(e.conic);
              auto it = croots.find(ci);
              if (it == croots.end()) { bool tg = false; it = croots.emplace(ci, lineRoots(ci, p, r, &tg)).first; ctan[ci] = tg; }
              std::vector<AlgReal>& cr = it->second;
              if (ctan[ci]) throw Degenerate{};  // tangent ray
              for (AlgReal& mu : cr) {
                int sm = mu.sign();
                if (sm < 0) continue;
                ConicKey key = makeKey(k, p, r, mu); ConicKey ka = e.ka, kb = e.kb;
                bool on = e.kind == EKind::Closed || keyBetween(ka, key, kb);
                bool atEnd = e.kind == EKind::Arc && (keyEq(key, ka) || keyEq(key, kb));
                if (sm == 0) { if (on || atEnd) return 0; continue; }
                if (atEnd) throw Degenerate{};
                if (on) in = !in;
              }
            }
          }
        return in ? 1 : -1;
      } catch (const Degenerate&) {}
    }
    throw BoolError("classify", "point-in-face test stayed degenerate");
  }
  // The point base + t*dir on the cylinder of face f: is it inside f? Throws Degenerate on its boundary.
  bool coverSigma(const InFace& f, const V3& base, const V3& dir, const AlgReal& t, ConicKey& refKey) const {
    const V3& a = cyls_[f.surf].a; bool in = false;
    for (const auto& l : f.loops)
      for (const auto& e : l) {
        if (e.kind == EKind::Line) {  // a ruling: only a boundary hit matters
          const MVertex& v = vert(f.solid, e.from);
          ConicKey kv = makeKey(refConic_[f.surf], v);
          if (keyEq(kv, refKey)) throw Degenerate{};
          continue;
        }
        if (e.kind == EKind::Quartic) {  // the ruling through the point crosses the arc once, if its angle is in the arc's range
          ConicKey ka = e.ka, kb = e.kb;
          if (keyEq(refKey, ka) || keyEq(refKey, kb)) throw Degenerate{};
          if (!keyBetween(ka, refKey, kb)) continue;
          std::array<AlgReal, 3> W;
          for (int k = 0; k < 3; ++k) W[k] = t.affine(base[k], dir[k]);
          int sb = sheetBelow(f.surf, e.qo, e.qsheet, W);
          if (sb == 0) throw Degenerate{};
          if (sb < 0) in = !in;
          continue;
        }
        const Plane& pk = conicPlaneAt(e.conic);
        Q na = dot(pk.n, a), l0 = (pk.d - dot(pk.n, base)) / na, l1 = (Q(0) - dot(pk.n, dir)) / na;  // the curve passes at height offset l0 + l1*t
        if (e.kind == EKind::Arc) {
          ConicKey key = makeKey(conicAt(e.conic), base + a * l0, dir + a * l1, t); ConicKey ka = e.ka, kb = e.kb;
          if (keyEq(key, ka) || keyEq(key, kb)) throw Degenerate{};
          if (!keyBetween(ka, key, kb)) continue;
        }
        int sg = signAffine(l0, l1, t);
        if (sg == 0) throw Degenerate{};
        if (sg < 0) in = !in;  // crossing below the point
      }
    return in;
  }
  ConicKey refKeyOf(int ci, const V3& base, const V3& dir, const AlgReal& t) const { return makeKey(refConic_[ci], base, dir, t); }
  // The point P = base + t*dir on the cone of face f (not the apex): is it inside f? Throws Degenerate on its boundary.
  // The boundary curves that cross the ruling through P beyond P (away from the apex) are counted: far out is outside.
  bool coverCone(const InFace& f, const V3& base, const V3& dir, const AlgReal& t, ConicKey& refKey) const {
    const Cone& co = cones_[f.surf - KJ_]; bool in = false;
    for (const auto& l : f.loops)
      for (const auto& e : l) {
        if (e.kind == EKind::Line) {  // a ruling: only a boundary hit matters
          const MVertex& vf = vert(f.solid, e.from);
          ConicKey kv = coneKey(f.surf, isApex(f.surf, vf) ? vert(f.solid, e.to) : vf);
          if (keyEq(kv, refKey)) throw Degenerate{};
          continue;
        }
        if (e.kind == EKind::Quartic) {  // the ruling through the point crosses the arc once, if its angle is in the arc's range
          ConicKey ka = e.ka, kb = e.kb;
          if (keyEq(refKey, ka) || keyEq(refKey, kb)) throw Degenerate{};
          if (!keyBetween(ka, refKey, kb)) continue;
          std::array<AlgReal, 3> W;
          for (int k = 0; k < 3; ++k) W[k] = t.affine(base[k], dir[k]);
          int sb = sheetBelow(f.surf, e.qo, e.qsheet, W);  // in h = 1/t: a smaller h is further from the apex
          if (sb == 0) throw Degenerate{};
          if (sb < 0) in = !in;
          continue;
        }
        const Plane& pk = conicPlaneAt(e.conic); const Conic& k = conicAt(e.conic);
        // the plane of the curve meets the ruling apex + s*(P - apex) at s = hP / q, with q = n.(P - apex) = q0 + q1*t
        const Q hP = pk.d - dot(pk.n, co.v), q0 = dot(pk.n, base - co.v), q1 = dot(pk.n, dir);
        const int sq = signAffine(q0, q1, t);
        if (sq == 0 || sq != hP.sign()) continue;  // parallel, or on the other nappe
        if (e.kind == EKind::Arc) {
          // the crossing point is apex + (hP/q)*(P - apex): its key in the conic of the edge
          auto co1 = [&](const V3& ax) { Q c = dot(co.v - k.center, ax), p0 = dot(base - co.v, ax), p1 = dot(dir, ax); return std::array<Q, 2>{c * q0 + hP * p0, c * q1 + hP * p1}; };
          auto cx = co1(k.u), cy = co1(k.w);
          ConicKey key; key.x = t.quotient(Poly({cx[0], cx[1]}), Poly({q0, q1}));
          int sx = key.x.sign(), sy = signAffine(cy[0], cy[1], t) * sq;
          key.quad = (sx > 0 && sy >= 0) ? 0 : (sx <= 0 && sy > 0) ? 1 : (sx < 0 && sy <= 0) ? 2 : 3;
          ConicKey ka = e.ka, kb = e.kb;
          if (keyEq(key, ka) || keyEq(key, kb)) throw Degenerate{};
          if (!keyBetween(ka, key, kb)) continue;
        }
        const int sb = signAffine(hP - q0, Q(0) - q1, t) * sq;  // sign of s - 1
        if (sb == 0) throw Degenerate{};
        if (sb > 0) in = !in;
      }
    return in;
  }

  // Exact point-in-solid for a rational point that is not on the solid's boundary.
  // skip: a curved surface on which p lies without lying on a face of the solid there (the root 0 of the ray on it does not count)
  static constexpr int TORUS_SKIP = 1 << 20;  // skip = TORUS_SKIP + t: the point lies on torus t
  // does the ray p + t d, t >= 0, certainly miss the box? (doubles; the boxes of faces carry a margin of 1e-6)
  static bool rayMissesBox(const double* p, const double* d, const double* lo, const double* hi) {
    double t0 = 0, t1 = std::numeric_limits<double>::infinity();
    for (int c = 0; c < 3; ++c) {
      if (!(std::isfinite(p[c]) && std::isfinite(lo[c]) && std::isfinite(hi[c])) || lo[c] > hi[c]) return false;
      if (d[c] == 0) { if (p[c] < lo[c] || p[c] > hi[c]) return true; continue; }
      double a = (lo[c] - p[c]) / d[c], b = (hi[c] - p[c]) / d[c]; if (a > b) std::swap(a, b);
      t0 = std::max(t0, a); t1 = std::min(t1, b);
    }
    return t0 > t1;
  }
  std::vector<std::vector<std::array<double, 6>>> qbox_[2]; std::vector<char> qboxOk_[2];  // per operand and curved surface: boxes that hold its faces there (ok: all of them known)
  mutable V3 lastRay_;  // the direction of the ray that gave the last answer of insideRat / insideGen (the self-check asks on which side of a face the ray set out)
  bool insideRat(int si, const V3& p, int skip = -1) const {
    for (const TorFace& tf : torFaces_) if (tf.solid == si && skip != TORUS_SKIP + tf.tor && torusSide(tori_[tf.tor], p) == 0) throw OnSurface{};
    // Boxes around the faces on each curved surface, when the caller has filled them in (qbox_): a surface none of
    // whose faces' boxes holds p cannot have p on one of its faces - p may lie on the surface itself, which then counts
    // as little as on the surface that p was taken from; and a ray that misses all the boxes crosses none of the faces.
    const double pd[3] = {0.5 * (p[0].lo + p[0].hi), 0.5 * (p[1].lo + p[1].hi), 0.5 * (p[2].lo + p[2].hi)};
    std::vector<char> away(Q_, 0);
    if ((int)qbox_[si].size() == Q_) for (int qi = 0; qi < Q_; ++qi) {
      if (!qboxOk_[si][qi]) continue;
      bool in = false;
      for (const auto& b : qbox_[si][qi]) { bool h = true; for (int c = 0; c < 3 && h; ++c) h = pd[c] >= b[c] && pd[c] <= b[3 + c]; if (h) { in = true; break; } }
      away[qi] = !in;
    }
    auto rayFar = [&](int qi, const double* dd) {
      if ((int)qbox_[si].size() != Q_ || !qboxOk_[si][qi]) return false;
      for (const auto& b : qbox_[si][qi]) if (!rayMissesBox(pd, dd, &b[0], &b[3])) return false;
      return true;
    };
    for (int qi = 0; qi < Q_; ++qi) if (qi != skip && !away[qi] && !sig_[si][qi].empty() && linePoly(qi, p, V3(Q(1), Q(0), Q(0))).eval(Q(0)).sign() == 0) throw OnSurface{};
    for (int di = 0; di < 64; ++di) {
      auto dI = rayDir(di + 7); V3 d{Q(dI[0]), Q(dI[1]), Q(dI[2])};
      bool in = false;
      const double dd[3] = {(double)dI[0], (double)dI[1], (double)dI[2]};
      try {
        for (int fi : planar_[si]) {
          const InFace& f = F_[fi];
          if (rayMissesBox(pd, dd, f.lo, f.hi)) continue;  // (the box is wider than the face by far more than the rounding here)
          Q den = dot(f.pl.n, d), num = f.pl.d - dot(f.pl.n, p);
          if (den.sign() == 0) { if (num.sign() == 0) throw Degenerate{}; continue; }
          Q mu = num / den;
          if (mu.sign() <= 0) continue;
          int loc = coverPlanar(f, p + d * mu);
          if (loc == 0) throw Degenerate{};
          if (loc > 0) in = !in;
        }
        for (int ci = 0; ci < K_; ++ci) {
          if (sig_[si][ci].empty() || rayFar(ci, dd)) continue;
          auto rs = lineCylinder(cyls_[ci], p, d);
          if (rs.size() == 1 && rs[0].sign() >= 0) throw Degenerate{};
          for (AlgReal& mu : rs) {
            int sm = mu.sign();
            if (sm < 0 || (sm == 0 && (ci == skip || away[ci]))) continue;
            if (sm == 0) throw Degenerate{};
            ConicKey rk = refKeyOf(ci, p, d, mu);
            for (int fi : sig_[si][ci]) if (coverSigma(F_[fi], p, d, mu, rk)) in = !in;
          }
        }
        for (int qi = K_; qi < KJ_; ++qi) {
          if (sig_[si][qi].empty() || rayFar(qi, dd)) continue;
          auto rs = lineRoots(qi, p, d);
          if (rs.size() == 1 && rs[0].sign() >= 0) throw Degenerate{};
          for (AlgReal& mu : rs) {
            int sm = mu.sign();
            if (sm < 0 || (sm == 0 && (qi == skip || away[qi]))) continue;
            if (sm == 0) throw Degenerate{};
            for (int fi : sig_[si][qi]) if (coverSphere(F_[fi], p, d, mu)) in = !in;
          }
        }
        for (int qi = KJ_; qi < Q_; ++qi) {
          if (sig_[si][qi].empty() || rayFar(qi, dd)) continue;
          bool tg = false; auto rs = lineRoots(qi, p, d, &tg);
          if (tg && !rs.empty() && rs[0].sign() >= 0) throw Degenerate{};
          for (AlgReal& mu : rs) {
            int sm = mu.sign();
            if (sm < 0 || (sm == 0 && (qi == skip || away[qi]))) continue;
            if (sm == 0) throw Degenerate{};
            ConicKey rk = coneKey(qi, p, d, mu);
            for (int fi : sig_[si][qi]) if (coverCone(F_[fi], p, d, mu, rk)) in = !in;
          }
        }
        for (const TorFace& tf : torFaces_) {  // (whole tori: every crossing of the surface counts)
          if (tf.solid != si) continue;
          if (!tf.f->loops.empty()) internal("ray casting against a face cut out of a torus");
          const Poly f = lineTorusPoly(tori_[tf.tor], p, d), sf = squareFree(f);
          if (sf.deg() != f.deg()) throw Degenerate{};  // the ray touches the torus
          for (AlgReal& mu : AlgReal::roots(f)) { const int sm = mu.sign(); if (sm == 0 && skip != TORUS_SKIP + tf.tor) throw Degenerate{}; if (sm > 0) in = !in; }
        }
        lastRay_ = d; return in;
      } catch (const Degenerate&) {}
    }
    throw BoolError("classify", "ray casting stayed degenerate for 64 directions");
  }
  // Point-in-solid for the point base + eta*E on the curved surface `skip` (not on the solid's boundary), where
  // the rational line base + s*E leaves that surface outwards in the direction sign(eta): follow it. Hits on planes
  // are rational points, hits on other curved surfaces are points of that same rational line. May throw Degenerate.
  bool insideChord(int si, int skip, const V3& base, const V3& E, const AlgReal& eta) const {
    bool in = false; int out = eta.sign();
    for (int fi : planar_[si]) {
      const InFace& f = F_[fi];
      Q den = dot(f.pl.n, E), num = f.pl.d - dot(f.pl.n, base);
      if (den.sign() == 0) { if (num.sign() == 0) throw Degenerate{}; continue; }
      Q s = num / den; int c = -eta.cmp(s);  // sign of s - eta
      if (c == 0) throw Degenerate{};
      if (c != out) continue;  // behind the start point (towards the inside of the surface)
      int loc = coverPlanar(f, base + E * s);
      if (loc == 0) throw Degenerate{};
      if (loc > 0) in = !in;
    }
    for (int qj = 0; qj < Q_; ++qj) {
      if (qj == skip || sig_[si][qj].empty()) continue;
      bool tg = false; auto rs = lineRoots(qj, base, E, &tg);
      for (AlgReal& s : rs) {
        int c = AlgReal::cmp(s, eta);
        if (c == 0) throw Degenerate{};
        if (c != out) continue;
        if (tg) throw Degenerate{};  // the line touches the other surface
        if (qj < K_) { ConicKey rk = refKeyOf(qj, base, E, s); for (int fi : sig_[si][qj]) if (coverSigma(F_[fi], base, E, s, rk)) in = !in; }
        else if (qj < KJ_) { for (int fi : sig_[si][qj]) if (coverSphere(F_[fi], base, E, s)) in = !in; }
        else { ConicKey rk = coneKey(qj, base, E, s); for (int fi : sig_[si][qj]) if (coverCone(F_[fi], base, E, s, rk)) in = !in; }
      }
    }
    return in;
  }
  // The point base + t*dir of the sphere of face f: is it inside f? Throws Degenerate when it lies on the boundary of f.
  // The sphere is cut by a rational plane through the line (so that every crossing with the boundary of f is again a
  // point on a rational line); the nearest crossing along that circle tells on which side of the boundary the point is.
  bool coverSphere(const InFace& f, const V3& base, const V3& dir, const AlgReal& t) const {
    if (f.loops.empty()) return true;  // the whole sphere
    const Sphere& S = sphs_[f.surf - K_];
    std::vector<const HalfEdge*> es;
    for (const auto& l : f.loops) for (const auto& e : l) es.push_back(&e);
    const double td = t.toDouble(), TAU = 2 * std::acos(-1.0);
    double Pd[3]; for (int k = 0; k < 3; ++k) Pd[k] = base[k].toDouble() + td * dir[k].toDouble();
    for (const HalfEdge* e : es) {  // the point may lie on the circle of an edge: on the boundary itself if it is on the edge
      if (e->kind == EKind::Quartic) continue;
      const Plane& pk = conicPlaneAt(e->conic);
      if (t.affine(dot(pk.n, base) - pk.d, dot(pk.n, dir)).sign() != 0) continue;
      if (e->kind == EKind::Closed) throw Degenerate{};
      ConicKey kx = makeKey(conicAt(e->conic), base, dir, t), ka = e->ka, kb = e->kb;
      if (keyEq(kx, ka) || keyEq(kx, kb) || keyBetween(ka, kx, kb)) throw Degenerate{};
    }
    for (int att = 0; att < 60; ++att) {
      // aim the cutting plane at a point of the boundary (double precision is only used to choose the plane)
      const HalfEdge& e0 = *es[att % es.size()];
      const bool q0 = e0.kind == EKind::Quartic; const Conic k0 = q0 ? Conic() : conicAt(e0.conic);
      double lu = 0, lw = 0, C[3] = {0, 0, 0}, pv[3] = {0, 0, 0}, qv[3] = {0, 0, 0};
      if (q0) {  // aim near the inner point of the arc
        const double* pm = vert(f.solid, e0.mid).p; const double* pf = vert(f.solid, e0.from).p; double fr = 0.13 * (att / (int)es.size() % 7);
        for (int k = 0; k < 3; ++k) C[k] = pm[k] + (pf[k] - pm[k]) * fr * 0.5 + 1e-3 * (att % 5) * (k == att % 3);
      } else {
        for (int k = 0; k < 3; ++k) { lu += std::pow(k0.u[k].toDouble(), 2); lw += std::pow(k0.w[k].toDouble(), 2); }
        for (int k = 0; k < 3; ++k) { C[k] = k0.center[k].toDouble(); pv[k] = k0.u[k].toDouble() * std::sqrt(k0.semiMinor2.toDouble() / lu); qv[k] = k0.w[k].toDouble() * std::sqrt(k0.semiMajor2.toDouble() / lw); }
      }
      double ang = 0.7 + 2.399963 * att;
      if (e0.kind == EKind::Arc) {
        auto angOf = [&](const double* x) { double a = 0, b = 0; for (int k = 0; k < 3; ++k) { a += (x[k] - C[k]) * qv[k]; b += (x[k] - C[k]) * pv[k]; } return std::atan2(a, b); };
        double a0 = angOf(vert(f.solid, e0.rev ? e0.to : e0.from).p), a1 = angOf(vert(f.solid, e0.rev ? e0.from : e0.to).p);
        a1 = a0 + arcSweep(a1 - a0, e0);
        double fr = 0.37 + 0.618034 * att; fr -= std::floor(fr);
        ang = a0 + (a1 - a0) * (0.05 + 0.9 * fr);
      }
      V3 v;
      // (every other round a little off the boundary, in case the line through the point lies in the plane of that edge)
      const double off = att / (int)es.size() % 2 ? 0.03 * (1 + att % 3) : 0.0;
      for (int k = 0; k < 3; ++k) v[k] = Q::fromDouble(C[k] + pv[k] * std::cos(ang) + qv[k] * std::sin(ang) - Pd[k] + off * (k == (att + 1) % 3));
      V3 nL = cross(dir, v);
      if (isZero(nL)) continue;
      const Q dL = dot(nL, base); Conic K = planeSphere(Plane{nL, dL}, S);
      if (K.type != ConicType::Circle) continue;
      ConicKey kP = makeKey(K, base, dir, t);
      struct Cr { ConicKey key; int toward; bool facePos; };
      std::vector<Cr> cr; bool bad = false;
      std::map<int, std::vector<MVertex>> qx;  // per crossing cylinder: the points where the cutting circle meets the curve
      for (size_t ei = 0; ei < es.size() && !bad; ++ei) {
        const HalfEdge& e = *es[ei];
        if (e.kind == EKind::Quartic) {
          const int cq = e.qo; const Quadric& tq = quad_[cq];
          auto it = qx.find(cq);
          if (it == qx.end()) {
            // coordinates in the cutting plane: X = base + u*dir + v*p2
            std::vector<MVertex> pts;
            try { pts = crossPts(cq, f.surf, base, dir, cross(nL, dir)); } catch (const BoolError&) { bad = true; break; }
            it = qx.emplace(cq, std::move(pts)).first;
          }
          for (const MVertex& mv : it->second) {
            int sh = sheetOf(cq, f.surf, mv);
            ConicKey kx = surfKey(cq, mv), ka = e.ka, kb = e.kb;
            bool atEnd = keyEq(kx, ka) || keyEq(kx, kb);
            if (atEnd && (sh == 0 || sh == e.qsheet)) { bad = true; break; }
            if (sh != e.qsheet || !keyBetween(ka, kx, kb)) continue;
            ConicKey kk = makeKey(K, mv);
            if (keyEq(kk, kP)) throw Degenerate{};  // the point itself lies on the boundary
            // moving counter-clockwise along the cutting circle (direction T = nL x (X - centre)): out of the carrier or into it?
            // the carrier is g(X) = X.MX + 2 l.X + k (negative inside); dg/2 = (M X + l) . T
            AlgReal gr[3], tt[3];
            for (int k = 0; k < 3; ++k) {
              int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
              gr[k] = AlgReal::combine(tq.l[k], tq.m[k][0], mv.c[0], tq.m[k][1], mv.c[1], tq.m[k][2], mv.c[2]);
              tt[k] = AlgReal::combine(nL[k2] * K.center[k1] - nL[k1] * K.center[k2], nL[k1], mv.c[k2], Q(0) - nL[k2], mv.c[k1], Q(0), mv.c[k1]);
            }
            AlgReal pr[3]; for (int k = 0; k < 3; ++k) pr[k] = AlgReal::times(gr[k], tt[k]);
            int sgn = AlgReal::combine(Q(0), Q(1), pr[0], Q(1), pr[1], Q(1), pr[2]).sign();
            if (sgn == 0) { bad = true; break; }
            // seen from outside, the inside of a cylinder is on the left of an arc that runs with increasing angle on the upper sheet
            // (in general: where (Nc x Ns) . (a x Nc) < 0 for the outward normals of the carrier and of the sphere)
            bool leftInc = e.qsheet > 0;
            if (isCone(cq)) {
              const MVertex& vm = vert(f.solid, e.mid); const V3& ax = frame_[cq].a; AlgReal nc[3], ns[3];
              for (int k = 0; k < 3; ++k) { nc[k] = AlgReal::combine(tq.l[k], tq.m[k][0], vm.c[0], tq.m[k][1], vm.c[1], tq.m[k][2], vm.c[2]); ns[k] = vm.c[k].affine(Q(0) - S.c[k], Q(1)); }
              auto dt = [&](const AlgReal* x, const AlgReal* y) { return AlgReal::combine(Q(0), Q(1), AlgReal::times(x[0], y[0]), Q(1), AlgReal::times(x[1], y[1]), Q(1), AlgReal::times(x[2], y[2])); };
              AlgReal nca = AlgReal::combine(Q(0), ax[0], nc[0], ax[1], nc[1], ax[2], nc[2]), nsa = AlgReal::combine(Q(0), ax[0], ns[0], ax[1], ns[1], ax[2], ns[2]);
              const int sl = AlgReal::combine(Q(0), Q(1), AlgReal::times(nca, dt(ns, nc)), Q(-1), AlgReal::times(dt(nc, nc), nsa), Q(0), nca).sign();
              if (sl == 0) { bad = true; break; }
              leftInc = sl < 0;
            }
            const bool leftInside = leftInc == !e.rev, faceInside = leftInside == f.outward;
            cr.push_back(Cr{kk, sgn, !faceInside});
          }
          continue;
        }
        const Plane& pk = conicPlaneAt(e.conic); V3 ld = cross(pk.n, nL);
        if (isZero(ld)) { bad = true; break; }
        Q nn = dot(pk.n, pk.n), nq = dot(pk.n, nL), qq = dot(nL, nL), det = nn * qq - nq * nq;
        V3 lp = pk.n * ((pk.d * qq - dL * nq) / det) + nL * ((dL * nn - pk.d * nq) / det);
        auto rs = AlgReal::roots(lineSpherePoly(S, lp, ld));
        if (rs.size() == 1) { bad = true; break; }  // the cutting circle touches the edge's circle
        for (AlgReal& r : rs) {
          ConicKey kx = makeKey(conicAt(e.conic), lp, ld, r); ConicKey ka = e.ka, kb = e.kb;
          bool atEnd = e.kind == EKind::Arc && (keyEq(kx, ka) || keyEq(kx, kb)), on = e.kind == EKind::Closed || (!atEnd && keyBetween(ka, kx, kb));
          if (!on && !atEnd) continue;
          ConicKey kk = makeKey(K, lp, ld, r);
          if (keyEq(kk, kP)) throw Degenerate{};  // the point itself lies on the boundary
          int sgn = signAffine(dot(lp - S.c, ld), dot(ld, ld), r);  // moving counter-clockwise along the cutting circle: into the positive side of the edge's plane?
          if (atEnd || sgn == 0) { bad = true; break; }
          cr.push_back(Cr{kk, sgn, e.rev != f.outward});
        }
      }
      if (bad || cr.empty()) continue;
      size_t best = 0;
      for (size_t i = 1; i < cr.size(); ++i) if (keyBetween(kP, cr[i].key, cr[best].key)) best = i;
      return cr[best].toward > 0 ? !cr[best].facePos : cr[best].facePos;  // the point is on the side the crossing comes from
    }
    throw BoolError("classify", "point-on-sphere test stayed degenerate");
  }

  // "just below" / "just above" classification of a generic rational point of plane pid
  int classify(const V3& p, int pid, const double* glo, const double* ghi) const {
    for (int c = 0; c < 3; ++c) if (p[c].hi < glo[c] || p[c].lo > ghi[c]) return 0;
    int cov[2] = {-1, -1};
    for (int fi : onPlane_[pid]) {
      const InFace& f = F_[fi];
      if (cov[f.solid] >= 0) continue;
      int loc = coverPlanar(f, p);
      if (loc == 0) internal("plane sample on a face boundary");
      if (loc > 0) cov[f.solid] = fi;
    }
    if (cov[0] < 0 && cov[1] < 0) return 0;
    bool bl[2], ab[2];
    for (int si = 0; si < 2; ++si) {
      if (cov[si] >= 0) { bl[si] = F_[cov[si]].sigma > 0; ab[si] = !bl[si]; }
      else bl[si] = ab[si] = insideRat(si, p);
    }
    bool rb = apply(bl[0], bl[1]), ra = apply(ab[0], ab[1]);
    return rb == ra ? 0 : (rb ? 1 : -1);
  }
  // the same for the point R0 + eta*E + lam*a on cylinder ci: below = towards the axis. May throw Degenerate.
  int classifySigma(int ci, const V3& R0, const V3& E, const AlgReal& eta, const Q& lam) const {
    V3 base = R0 + cyls_[ci].a * lam; ConicKey rk = refKeyOf(ci, base, E, eta);
    int cov[2] = {-1, -1};
    for (int si = 0; si < 2; ++si)
      for (int fi : sig_[si][ci]) if (coverSigma(F_[fi], base, E, eta, rk)) { cov[si] = fi; break; }
    if (cov[0] < 0 && cov[1] < 0) return 0;
    bool bl[2], ab[2];
    for (int si = 0; si < 2; ++si) {
      if (cov[si] >= 0) { bl[si] = F_[cov[si]].outward; ab[si] = !bl[si]; }
      else bl[si] = ab[si] = insideChord(si, ci, base, E, eta);
    }
    bool rb = apply(bl[0], bl[1]), ra = apply(ab[0], ab[1]);
    return rb == ra ? 0 : (rb ? 1 : -1);
  }
  // the same for the point base + eta*E on cone qi (the line leaves the cone in the direction sign(eta)): below = towards the axis
  int classifyCone(int qi, const V3& base, const V3& E, const AlgReal& eta) const {
    ConicKey rk = coneKey(qi, base, E, eta);
    int cov[2] = {-1, -1};
    for (int si = 0; si < 2; ++si)
      for (int fi : sig_[si][qi]) if (coverCone(F_[fi], base, E, eta, rk)) { cov[si] = fi; break; }
    if (cov[0] < 0 && cov[1] < 0) return 0;
    bool bl[2], ab[2];
    for (int si = 0; si < 2; ++si) {
      if (cov[si] >= 0) { bl[si] = F_[cov[si]].outward; ab[si] = !bl[si]; }
      else bl[si] = ab[si] = insideChord(si, qi, base, E, eta);
    }
    bool rb = apply(bl[0], bl[1]), ra = apply(ab[0], ab[1]);
    return rb == ra ? 0 : (rb ? 1 : -1);
  }
  // the same for the point base + eta*E on sphere j (the line leaves the sphere in the direction sign(eta)): below = towards the centre
  int classifySphere(int j, const V3& base, const V3& E, const AlgReal& eta) const {
    const int qi = K_ + j; int cov[2] = {-1, -1};
    for (int si = 0; si < 2; ++si)
      for (int fi : sig_[si][qi]) if (coverSphere(F_[fi], base, E, eta)) { cov[si] = fi; break; }
    if (cov[0] < 0 && cov[1] < 0) return 0;
    bool bl[2], ab[2];
    for (int si = 0; si < 2; ++si) {
      if (cov[si] >= 0) { bl[si] = F_[cov[si]].outward; ab[si] = !bl[si]; }
      else bl[si] = ab[si] = insideChord(si, qi, base, E, eta);
    }
    bool rb = apply(bl[0], bl[1]), ra = apply(ab[0], ab[1]);
    return rb == ra ? 0 : (rb ? 1 : -1);
  }

  static void unite(std::vector<int>& uf, int x, int y) { uf[findRoot(uf, x)] = findRoot(uf, y); }
  static int findRoot(std::vector<int>& uf, int v) { while (uf[v] != v) v = uf[v] = uf[uf[v]]; return v; }

  // An atomic curve piece of an arrangement: between two consecutive real vertices.
  struct Piece {
    int kind = 0;                 // 0 rational line, 1 conic arc, 2 ruling, 3 seam of a sphere (artificial)
    int vS = -1, vE = -1;         // end vertices, in sweep order
    bool hasCarrier = false; V3 lp, ld;
    bool lower = false; ConicKey ka, kb; int vA = -1, vB = -1;  // arcs: counter-clockwise from vA to vB
    bool fw = false;                      // arcs in a plane: counter-clockwise is the direction of the sweep
    bool ray = false;                     // rulings: of a cone (lp = its apex, ld = its axis)
    int conic = -1;                       // arcs: index into the conic table
    int below = 0, above = 0; bool seen = false;
  };
  struct End { int piece; bool atE; };  // a piece end incident to a vertex

  // Traces the loops of the region with orientation sg from the boundary pieces.
  // rot[v]: piece ends around v, counter-clockwise seen from the reference normal.
  // dir[p]: 0 = not a boundary piece, +1 = traversed vS->vE, -1 = vE->vS.
  template <class MakeEdge>
  std::vector<std::vector<HalfEdge>> trace(const std::vector<Piece>& P, const std::vector<int>& dir, std::map<int, std::vector<End>>& rot, bool mirrored,
                                           std::vector<int>& loopOf, MakeEdge&& mk) {
    std::vector<std::vector<HalfEdge>> loops; loopOf.assign(P.size(), -1);
    for (size_t p0 = 0; p0 < P.size(); ++p0) {
      if (dir[p0] == 0 || loopOf[p0] >= 0) continue;
      std::vector<HalfEdge> L; int p = (int)p0; size_t guard = 0;
      do {
        if (loopOf[p] >= 0 || ++guard > P.size()) internal("loop tracing failed");
        loopOf[p] = (int)loops.size(); L.push_back(mk(p, dir[p]));
        int v = dir[p] > 0 ? P[p].vE : P[p].vS; bool arriveAtE = dir[p] > 0;
        auto& R = rot[v]; int n = (int)R.size(), at = -1;
        for (int i = 0; i < n; ++i) if (R[i].piece == p && R[i].atE == arriveAtE) at = i;
        if (at < 0) internal("piece end missing from a vertex rotation");
        int nxt = -1;
        for (int st = 1; st <= n && nxt < 0; ++st) {  // first outgoing boundary piece, turning clockwise (seen from the face normal)
          const End& e = R[((at + (mirrored ? st : -st)) % n + n) % n];
          if (dir[e.piece] != 0 && (dir[e.piece] > 0) == !e.atE) nxt = e.piece;
        }
        if (nxt < 0) internal("open boundary while tracing a loop");
        p = nxt;
      } while (p != (int)p0);
      loops.push_back(std::move(L));
    }
    return loops;
  }

  // ---------------------------------------------------------------- one plane
  void plane(int pid) {
    where() = " (plane arrangement)";
    const V3& N = planes_[pid].n; const Q& D = planes_[pid].d;
    std::vector<char> parC(K_, 0);  // cylinders whose axis is parallel to the plane: they appear as rulings
    for (int ci = 0; ci < K_; ++ci) parC[ci] = dot(N, cyls_[ci].a).sign() == 0;
    std::vector<char> isEll(Q_, 0);                    // surfaces that appear as a circle / ellipse here: cylinders unless parallel, spheres that are cut
    std::vector<char> isOpen(Q_, 0);                   // ... or as a curve that runs to infinity (one branch of a hyperbola, a parabola: cones only)
    for (int qi = 0; qi < Q_; ++qi) {
      const ConicType ty = conicAt((size_t)pid * Q_ + qi).type;
      isEll[qi] = qi < K_ ? !parC[qi] : (closedConic(ty) || openConic(ty)); isOpen[qi] = openConic(ty);
    }
    // two spheres that meet in this plane (their radical plane) show the same circle: it is one curve, kept under the first sphere
    std::vector<int> same(Q_);
    for (int qi = 0; qi < Q_; ++qi) {
      same[qi] = qi;
      if (isSph(qi) && isEll[qi])
        for (int q0 = K_; q0 < qi; ++q0) {
          const Conic& x = conicAt((size_t)pid * Q_ + q0); const Conic& y = conicAt((size_t)pid * Q_ + qi);
          if (same[q0] == q0 && x.type == ConicType::Circle && isZero(x.center - y.center) && x.semiMinor2 == y.semiMinor2) { same[qi] = q0; break; }
        }
      for (const auto& sp : splits_) if (sp[0] == pid && sp[2] == qi) same[qi] = same[sp[1]];  // likewise the ellipse shared by two cylinders
      conicAlias_[(size_t)pid * Q_ + qi] = pid * Q_ + same[qi];
    }
    for (int qi = 0; qi < Q_; ++qi) if (same[qi] != qi) isEll[qi] = 0;
    const bool hasFaces = !onPlane_[pid].empty();      // a plane without faces only contributes its curves on the cylinders
    auto conicOf = [&](int ci) -> const Conic& { return conicAt((size_t)pid * Q_ + ci); };
    double glo[3] = {1e300, 1e300, 1e300}, ghi[3] = {-1e300, -1e300, -1e300};
    for (int fi : onPlane_[pid]) for (int c = 0; c < 3; ++c) { glo[c] = std::min(glo[c], F_[fi].lo[c]); ghi[c] = std::max(ghi[c], F_[fi].hi[c]); }

    // 1. rational lines in the plane: its intersections with every other plane, and the carriers of its own straight edges
    std::vector<std::pair<V3, V3>> rawLines;  // point, direction
    for (size_t q = 0; q < planes_.size(); ++q) {
      if ((int)q == pid) continue;
      const V3& Nq = planes_[q].n; V3 dl = cross(N, Nq);
      if (isZero(dl)) continue;
      Q nn = dot(N, N), nq = dot(N, Nq), qq = dot(Nq, Nq), det = nn * qq - nq * nq;
      rawLines.push_back({N * ((D * qq - planes_[q].d * nq) / det) + Nq * ((planes_[q].d * nn - D * nq) / det), dl});
    }
    for (int fi : onPlane_[pid]) for (const auto& l : F_[fi].loops) for (const auto& e : l) if (e.kind == EKind::Line && e.hasCarrier) rawLines.push_back({e.lp, e.ld});

    // 2. sweep frame: position xi = (X-O).m, sweep lines run along g; g is parallel to no line (nor to the axis)
    const V3 O = N * (D / dot(N, N));
    int ml = 0;
    for (int c = 1; c < 3; ++c) if (std::fabs(N[c].toDouble()) < std::fabs(N[ml].toDouble())) ml = c;
    const V3 p1 = cross(N, V3(Q(ml == 0), Q(ml == 1), Q(ml == 2))), p2 = cross(N, p1);
    V3 g, m;
    for (int kk = 0;; ++kk) {
      g = p2 + p1 * Q(kk); m = cross(g, N); bool ok = true;
      for (auto& ln : rawLines) if (dot(ln.second, m).sign() == 0) { ok = false; break; }
      for (int ci = 0; ci < K_ && ok; ++ci) if (parC[ci] && dot(cyls_[ci].a, m).sign() == 0) ok = false;
      for (int ci = KJ_; ci < Q_ && ok; ++ci) {  // nor to a ruling of a cone (then every sweep line meets a section of the cone in two points, counting both nappes)
        const Conic& k = conicAt((size_t)pid * Q_ + ci);
        if (isEll[ci] && coneForm(cones_[ci - KJ_], g).sign() == 0) ok = false;
        if (k.type == ConicType::OneRay || k.type == ConicType::TwoRays)
          for (int sd = -1; sd <= 1; sd += 2) if (k.offset.affine(dot(g, cross(N, k.w)), dot(g, cross(N, k.u)) * Q(sd)).sign() == 0) ok = false;
      }
      if (ok) break;
    }
    const Q mm = dot(m, m), gg = dot(g, g);

    struct Ln { Q M, C; V3 base, dir; std::vector<char> onSig; std::vector<AlgReal> vx; std::vector<std::vector<AlgReal>> sr; std::vector<int> vid, piece; };
    std::vector<Ln> lines;
    {
      std::map<std::pair<Q, Q>, int> lineId;
      for (auto& ln : rawLines) {
        V3 pb = ln.first + ln.second;
        Q xa = dot(ln.first - O, m), za = dot(ln.first - O, g) / gg, xb = dot(pb - O, m), zb = dot(pb - O, g) / gg;
        Q Ms = (zb - za) / (xb - xa), Cs = za - Ms * xa;
        if (lineId.count({Ms, Cs})) continue;
        lineId.emplace(std::make_pair(Ms, Cs), (int)lines.size());
        Ln L; L.M = Ms; L.C = Cs; L.base = O + g * Cs; L.dir = m * (Q(1) / mm) + g * Ms;  // point at position xi: base + xi*dir
        L.onSig.assign(Q_, 0); L.sr.resize(Q_);
        for (int ci = 0; ci < K_; ++ci) if (parC[ci]) L.onSig[ci] = lineCylinderPoly(cyls_[ci], L.base, L.dir).deg() < 0;
        for (int ci = KJ_; ci < Q_; ++ci) L.onSig[ci] = lineConePoly(cones_[ci - KJ_], L.base, L.dir).deg() < 0;
        lines.push_back(std::move(L));
      }
    }

    // 3. real vertices: on the lines, and on the cylinder curves of this plane
    struct CV { int vid; AlgReal xi; V3 base, dir; ConicKey key; AlgReal h; AlgReal t; };  // xi: sweep position; the point is base + t*dir
    std::vector<std::vector<CV>> cvs(Q_);  // per surface that appears as a conic: the vertices on it
    // par: the distinct rulings in this plane ("tracks"); one track can belong to several cylinders
    // (rulings of a cone: ray = true; the ruling is apex + t*(d0 + s*d1), t >= 0, and a is the axis of the cone)
    struct Track { V3 a, e; AlgReal s; std::vector<int> cyls; bool byLine = false; std::vector<CV> cv; std::vector<int> piece; bool ray = false; V3 apex, d0, d1; };  // direction a; the ruling is (X-O).e = s
    std::vector<Track> tracks; std::vector<std::array<int, 2>> trackOf(Q_, std::array<int, 2>{-1, -1});
    for (int ci = 0; ci < K_; ++ci) {
      if (!parC[ci]) continue;
      const Conic& k = conicOf(ci); const V3& a = cyls_[ci].a; const V3 e = cross(N, a); const Q ee = dot(e, e);
      if (k.type != ConicType::TangentLine && k.type != ConicType::TwoLines) continue;
      for (int sd = 0; sd < 2; ++sd) {
        AlgReal s = k.type == ConicType::TangentLine ? AlgReal(dot(k.base - O, e)) : k.offset.affine(dot(k.base - O, e), sd ? ee : Q(0) - ee);
        int t = -1;
        for (size_t i = 0; i < tracks.size() && t < 0; ++i) if (isZero(tracks[i].a - a) && AlgReal::cmp(tracks[i].s, s) == 0) t = (int)i;
        if (t < 0) { t = (int)tracks.size(); Track T; T.a = a; T.e = e; T.s = s; tracks.push_back(std::move(T)); }
        if (tracks[t].cyls.empty() || tracks[t].cyls.back() != ci) tracks[t].cyls.push_back(ci);
        trackOf[ci][sd] = t;
      }
    }
    for (int ci = KJ_; ci < Q_; ++ci) {  // a plane through the apex of a cone: one ruling (the plane touches the cone along it) or two
      const Conic& k = conicOf(ci);
      if (k.type != ConicType::OneRay && k.type != ConicType::TwoRays) continue;
      const Cone& co = cones_[ci - KJ_]; const int apexV = addVertex(co.v, V3(Q(0), Q(0), Q(0)), AlgReal(Q(0)));
      for (int sd = 0; sd < (k.type == ConicType::OneRay ? 1 : 2); ++sd) {
        Track T; T.ray = true; T.a = co.a; T.apex = co.v; T.d0 = k.w; T.d1 = sd ? k.u : k.u * Q(-1); T.s = k.offset; T.cyls.push_back(ci);
        CV c; c.vid = apexV; c.xi = AlgReal(dot(co.v - O, m)); T.cv.push_back(std::move(c));
        trackOf[ci][sd] = (int)tracks.size(); tracks.push_back(std::move(T));
      }
      if (k.type == ConicType::OneRay) trackOf[ci][1] = trackOf[ci][0];
    }
    auto trackAt = [&](int ci, int sgn) -> Track& {
      int t = trackOf[ci][sgn > 0 ? 1 : 0];
      if (t < 0) internal("vertex on a cylinder that the plane does not meet");
      return tracks[t];
    };

    Q Xb(1);  // every vertex lies strictly inside |xi| < Xb
    auto widen = [&](const Q& lo, const Q& hi) { for (Q v : {lo, hi}) { if (v.sign() < 0) v = -v; if (v + Q(1) > Xb) Xb = v + Q(1); } };
    for (size_t li = 0; li < lines.size(); ++li) {
      Ln& L = lines[li];
      for (size_t lj = 0; lj < lines.size(); ++lj) {
        if (lj == li || lines[lj].M == L.M) continue;
        Q x = (lines[lj].C - L.C) / (L.M - lines[lj].M);
        L.vx.push_back(AlgReal(x)); widen(x, x);
      }
      for (int ci = 0; ci < Q_; ++ci) {
        if (L.onSig[ci] && isCone(ci)) { Q x = dot(cones_[ci - KJ_].v - O, m); L.vx.push_back(AlgReal(x)); widen(x, x); }  // a ruling of a cone: its apex is a vertex
        if (!L.onSig[ci] && (ci >= K_ || conicOf(ci).type != ConicType::Empty))  // a line may touch a sphere whose plane section is empty here: still a vertex
          for (AlgReal& r : ci < KJ_ ? AlgReal::roots(linePoly(ci, L.base, L.dir)) : lineRoots(ci, L.base, L.dir)) { L.vx.push_back(r); L.sr[ci].push_back(r); widen(r.lo(), r.hi()); }
      }
    }
    struct Tg { int ci; V3 b, d; AlgReal xi; };
    std::vector<Tg> tang;
    for (int ci = 0; ci < Q_; ++ci) {  // the two points where each conic is tangent to the sweep direction (artificial, removed again in cleanup)
      if (!isEll[ci] && same[ci] == ci) continue;
      const int tq = same[ci];  // the conic that receives the vertices
      // on the sweep line at position xi the surface is |A0 + xi*A1 + z*w1|^2 = KK
      V3 A0, A1, w1; Q KK, c2, b0, b1; Poly c0p;  // in general: c2 z^2 + (b0 + b1 xi) z + c0p(xi) = 0
      if (isCone(ci)) {
        const Cone& co = cones_[ci - KJ_]; A0 = O - co.v; A1 = m * (Q(1) / mm);
        c2 = coneForm(co, g); b0 = Q(2) * coneBilinear(co, A0, g); b1 = Q(2) * coneBilinear(co, A1, g);
        c0p = Poly({coneForm(co, A0), Q(2) * coneBilinear(co, A0, A1), coneForm(co, A1)});
      } else {
      if (ci < K_) { const Cylinder& cy = cyls_[ci]; const V3& a = cy.a; A0 = cross(O - cy.c, a); A1 = cross(m, a) * (Q(1) / mm); w1 = cross(g, a); KK = cy.r2 * dot(a, a); }
      else { const Sphere& sp = sphs_[ci - K_]; A0 = O - sp.c; A1 = m * (Q(1) / mm); w1 = g; KK = sp.r2; }
      c2 = dot(w1, w1); b0 = Q(2) * dot(A0, w1); b1 = Q(2) * dot(A1, w1);
      c0p = Poly({dot(A0, A0) - KK, Q(2) * dot(A0, A1), dot(A1, A1)});
      }
      Poly c1p({b0, b1});
      Poly disc = c1p * c1p + scaled(c0p, Q(-4) * c2);
      V3 tb = O + g * ((Q(0) - b0) / (Q(2) * c2)), td = m * (Q(1) / mm) + g * ((Q(0) - b1) / (Q(2) * c2));
      if (tq == ci) for (AlgReal& r : AlgReal::roots(disc)) {
        if (isCone(ci) && signAffine(dot(tb - cones_[ci - KJ_].v, cones_[ci - KJ_].a), dot(td, cones_[ci - KJ_].a), r) <= 0) continue;  // on the other nappe
        tang.push_back(Tg{ci, tb, td, r});
      }
      if (!isSph(ci)) continue;
      // a circle on a sphere is also cut where the sphere's own sweep needs vertices: at its lowest and highest
      // point with respect to the sweep axis, and where it crosses the seam (all artificial as well)
      const Sphere& sp = sphs_[ci - K_]; const SphSweep& sw = sweep_[ci - K_]; const Conic& k = conicOf(ci);
      V3 vx = sw.ax * dot(N, N) - N * dot(N, sw.ax);
      for (AlgReal& r : AlgReal::roots(lineSpherePoly(sp, k.center, vx))) tang.push_back(Tg{tq, k.center, vx, r});
      V3 dl = cross(N, sw.mN); Q dM = dot(sw.mN, sp.c);
      Q nn = dot(N, N), nq = dot(N, sw.mN), qq = dot(sw.mN, sw.mN), det = nn * qq - nq * nq;
      V3 lp = N * ((D * qq - dM * nq) / det) + sw.mN * ((dM * nn - D * nq) / det);
      for (AlgReal& r : AlgReal::roots(lineSpherePoly(sp, lp, dl)))
        if (signAffine(dot(lp - sp.c, sw.sd), dot(dl, sw.sd), r) > 0) tang.push_back(Tg{tq, lp, dl, r});
    }
    for (auto& L : lines) {
      L.vx.push_back(AlgReal(Q(0) - Xb)); L.vx.push_back(AlgReal(Xb));
      std::sort(L.vx.begin(), L.vx.end(), [](AlgReal& x, AlgReal& y) { return AlgReal::cmp(x, y) < 0; });
      { std::vector<AlgReal> u; for (auto& x : L.vx) if (u.empty() || AlgReal::cmp(u.back(), x) != 0) u.push_back(x); L.vx = std::move(u); }
      for (auto& x : L.vx) L.vid.push_back(addVertex(L.base, L.dir, x));
      for (int ci = 0; ci < Q_; ++ci) {
        if (isEll[ci]) { for (auto& r : L.sr[ci]) cvs[ci].push_back(CV{addVertex(L.base, L.dir, r), r, L.base, L.dir, {}, {}, r}); continue; }
        if (isCone(ci)) {
          const Conic& k = conicOf(ci); const Cone& co = cones_[ci - KJ_];
          if (k.type != ConicType::OneRay && k.type != ConicType::TwoRays) continue;
          const Q h0 = dot(L.base - co.v, co.a), h1 = dot(L.dir, co.a);
          if (L.onSig[ci]) {  // the line runs along a ruling: its vertices on the nappe lie on that ruling
            Track& T = trackAt(ci, (dot(L.dir, k.u) * h1).sign()); T.byLine = true;
            for (size_t i = 0; i < L.vx.size(); ++i) if (signAffine(h0, h1, L.vx[i]) > 0) T.cv.push_back(CV{L.vid[i], L.vx[i], L.base, L.dir, {}, {}, L.vx[i]});
          } else
            for (auto& r : L.sr[ci]) {
              if (signAffine(h0, h1, r) == 0) continue;  // the apex: the first vertex of every ruling anyway
              trackAt(ci, signAffine(dot(L.base - co.v, k.u), dot(L.dir, k.u), r)).cv.push_back(CV{addVertex(L.base, L.dir, r), r, L.base, L.dir, {}, {}, r});
            }
          continue;
        }
        if (ci >= K_ || same[ci] != ci) continue;
        const Conic& k = conicOf(ci); const V3 e = cross(N, cyls_[ci].a);
        if (L.onSig[ci]) {  // the line is a ruling of this cylinder: all its vertices lie on it
          Track& T = trackAt(ci, dot(L.base - k.base, e).sign()); T.byLine = true;
          for (size_t i = 0; i < L.vx.size(); ++i) T.cv.push_back(CV{L.vid[i], L.vx[i], L.base, L.dir, {}, {}, L.vx[i]});
        } else
          for (auto& r : L.sr[ci]) trackAt(ci, signAffine(dot(L.base - k.base, e), dot(L.dir, e), r)).cv.push_back(CV{addVertex(L.base, L.dir, r), r, L.base, L.dir, {}, {}, r});
      }
    }
    for (auto& t : tang) cvs[t.ci].push_back(CV{addVertex(t.b, t.d, t.xi), t.xi.affine(dot(t.b - O, m), dot(t.d, m)), t.b, t.d, {}, {}, t.xi});  // t.xi is the parameter on the line t.b + s*t.d
    // a vertex of this plane that lies on the curved surface ci: on its conic here, or on one of its rulings
    auto onCurve = [&](int ci, int vid, const AlgReal& xi) {
      const MVertex& mv = M_.verts[vid]; CV c; c.vid = vid; c.xi = xi;
      if (isEll[ci] || same[ci] != ci) { cvs[same[ci]].push_back(c); return; }
      if (conicOf(ci).type == ConicType::Empty) return;
      if (isCone(ci)) {  // on a ruling of a cone in this plane (the apex itself is the first vertex of every ruling anyway)
        const Conic& k = conicOf(ci);
        if ((k.type == ConicType::OneRay || k.type == ConicType::TwoRays) && !isApex(ci, mv)) trackAt(ci, mv.lin(Q(0) - dot(cones_[ci - KJ_].v, k.u), k.u).sign()).cv.push_back(c);
        return;
      }
      if (ci >= K_) return;
      const Conic& k = conicOf(ci); const V3 e = cross(N, cyls_[ci].a);
      trackAt(ci, mv.lin(Q(0) - dot(k.base, e), e).sign()).cv.push_back(c);
    };
    for (size_t pi = 0; pi < qpairs_.size(); ++pi) {  // where two crossing surfaces meet in this plane: points of degree four
      const QPair& qp = qpairs_[pi];
      for (int sd = 0; sd < 2; ++sd) {  // the apex of a cone that lies on the other surface is a point of their curve: in a plane through it, a vertex on the other surface's curve
        const int c = sd ? qp.j : qp.i, o = sd ? qp.i : qp.j;
        if (!isCone(c) || hform(c, o).A.sign() != 0) continue;
        const Cone& co = cones_[c - KJ_];
        if (dot(N, co.v) != D) continue;
        const int vid = addVertex(co.v, V3(Q(0), Q(0), Q(0)), AlgReal(Q(0)));
        if (!onNappes(M_.verts[vid].c, {o})) continue;
        if (sd == 1) qverts_[pi].insert(vid);
        onCurve(o, vid, AlgReal(dot(co.v - O, m)));
      }
      if (conicOf(qp.i).type == ConicType::Empty || conicOf(qp.j).type == ConicType::Empty) continue;
      for (int vid : planeCross(qp.i, qp.j, O, p1, p2)) {
        qverts_[pi].insert(vid);
        AlgReal xi = M_.verts[vid].lin(Q(0) - dot(O, m), m);
        for (int ci : {qp.i, qp.j}) onCurve(ci, vid, xi);
      }
    }
    for (SharedLine& sl : lines_) {  // where a straight line shared by two surfaces pierces this plane: a vertex on both of their curves here
      const RuledFrame& fr = frame_[sl.i];
      const AlgReal nd = fr.cone ? AlgReal::combine(dot(N, fr.a), dot(N, fr.e1), sl.u, dot(N, fr.e2), sl.v, Q(0), sl.u) : AlgReal(dot(N, fr.a));
      const AlgReal np = fr.cone ? AlgReal(dot(N, fr.o) - D) : AlgReal::combine(dot(N, fr.o) - D, dot(N, fr.e1), sl.u, dot(N, fr.e2), sl.v, Q(0), sl.u);
      if (nd.sign() == 0) continue;  // parallel to this plane (or in it: then it is a ruling of both surfaces here, joined into one track below)
      const std::array<AlgReal, 3> X = linePoint(sl, algDivide(np, nd).affine(Q(0), Q(-1)));
      if (!onNappes(X, {sl.i, sl.j})) continue;
      const int vid = addVertexC(X); sl.verts.insert(vid);
      const AlgReal xi = M_.verts[vid].lin(Q(0) - dot(O, m), m);
      onCurve(sl.i, vid, xi); onCurve(sl.j, vid, xi);
    }
    for (const Touch& tp : touch_) {  // a point where two surfaces touch without crossing: a vertex on both of their curves in this plane
      if (tp.t.affine(dot(N, tp.base) - D, dot(N, tp.dir)).sign() != 0) continue;
      const int vid = addVertex(tp.base, tp.dir, tp.t); const MVertex& mv = M_.verts[vid]; AlgReal xi = mv.lin(Q(0) - dot(O, m), m);
      for (int ci : {tp.i, tp.j}) {
        CV c; c.vid = vid; c.xi = xi;
        if (isEll[ci] || same[ci] != ci) { cvs[same[ci]].push_back(c); continue; }
        if (ci >= K_ || conicOf(ci).type == ConicType::Empty) continue;
        const Conic& k = conicOf(ci); const V3 e = cross(N, cyls_[ci].a);
        trackAt(ci, mv.lin(Q(0) - dot(k.base, e), e).sign()).cv.push_back(c);
      }
    }
    auto uniq = [](std::vector<CV>& v) { std::vector<CV> u; std::set<int> seen; for (auto& c : v) if (seen.insert(c.vid).second) u.push_back(c); v = std::move(u); };
    for (auto& v : cvs) uniq(v);
    for (auto& T : tracks) uniq(T.cv);
    {  // rulings of different surfaces on one and the same line (a straight line that two surfaces share lies in this plane): one track.
       // Two tracks with two common vertices are the same line.
      std::vector<int> grp(tracks.size());
      for (size_t i = 0; i < grp.size(); ++i) grp[i] = (int)i;
      for (size_t x = 0; x < tracks.size(); ++x)
        for (size_t y = x + 1; y < tracks.size(); ++y) {
          int common = 0;
          for (auto& c : tracks[x].cv) for (auto& d : tracks[y].cv) common += c.vid == d.vid;
          if (common >= 2) unite(grp, (int)x, (int)y);
        }
      for (size_t y = 0; y < tracks.size(); ++y) {
        const int x = findRoot(grp, (int)y);
        if (x == (int)y) continue;
        Track& A = tracks[x]; Track& B = tracks[y];
        for (auto& c : B.cv) A.cv.push_back(c);
        for (int ci : B.cyls) if (std::find(A.cyls.begin(), A.cyls.end(), ci) == A.cyls.end()) A.cyls.push_back(ci);
        A.byLine = A.byLine || B.byLine; B.cv.clear(); B.cyls.clear();
        uniq(A.cv);
      }
    }

    std::vector<AlgReal> ev;
    for (auto& L : lines) for (auto& x : L.vx) ev.push_back(x);
    for (auto& v : cvs) for (auto& c : v) ev.push_back(c.xi);
    for (auto& T : tracks) for (auto& c : T.cv) ev.push_back(c.xi);
    std::sort(ev.begin(), ev.end(), [](AlgReal& x, AlgReal& y) { return AlgReal::cmp(x, y) < 0; });
    { std::vector<AlgReal> u; for (auto& x : ev) if (u.empty() || AlgReal::cmp(u.back(), x) != 0) u.push_back(x); ev = std::move(u); }
    const int ns = (int)ev.size() - 1;
    std::map<int, int> wallOfV;
    auto wallOf = [&](int vid, AlgReal& x) {
      auto it = wallOfV.find(vid);
      if (it != wallOfV.end()) return it->second;
      int lo = 0, hi = (int)ev.size() - 1;
      while (lo < hi) { int mid = (lo + hi) / 2; if (AlgReal::cmp(ev[mid], x) < 0) lo = mid + 1; else hi = mid; }
      if (AlgReal::cmp(ev[lo], x) != 0) internal("vertex is not an event");
      wallOfV[vid] = lo; return lo;
    };

    // 4. atomic pieces
    std::vector<Piece> P;
    if (hasFaces)
      for (auto& L : lines) {
        L.piece.assign(L.vx.size() - 1, -1);
        for (size_t i = 0; i + 1 < L.vx.size(); ++i) {
          wallOf(L.vid[i], L.vx[i]); wallOf(L.vid[i + 1], L.vx[i + 1]);
          Piece pc; pc.kind = 0; pc.vS = L.vid[i]; pc.vE = L.vid[i + 1]; pc.hasCarrier = true; pc.lp = L.base; pc.ld = L.dir;
          L.piece[i] = (int)P.size(); P.push_back(std::move(pc));
        }
      }
    std::vector<std::vector<int>> arcPiece(Q_);  // per conic: arc i runs counter-clockwise from its vertex i to vertex i+1
      for (int ci = 0; ci < Q_; ++ci) {
        if (!isEll[ci]) continue;
        const Conic& k = conicOf(ci); const int cid = pid * Q_ + ci; auto& cv = cvs[ci];
        for (auto& c : cv) c.key = makeKey(k, M_.verts[c.vid]);
        std::sort(cv.begin(), cv.end(), [](CV& x, CV& y) { return keyLess(x.key, y.key); });
        for (size_t i = 0; i < cv.size(); ++i) {
          CV& x = cv[i]; CV& y = cv[(i + 1) % cv.size()];
          if (hasFaces) wallOf(x.vid, x.xi);
          conicCV_[cid].push_back(CVx{x.vid, x.key});
          if (isOpen[ci] && i + 1 == cv.size()) break;  // beyond its last vertex an open curve borders nothing
          Piece pc; pc.kind = 1; pc.conic = cid; pc.ka = x.key; pc.kb = y.key; pc.vA = x.vid; pc.vB = y.vid;
          bool fw = AlgReal::cmp(x.xi, y.xi) < 0; pc.fw = fw;
          pc.vS = fw ? x.vid : y.vid; pc.vE = fw ? y.vid : x.vid;
          arcPiece[ci].push_back((int)P.size()); P.push_back(std::move(pc));
        }
      }
      for (auto& T : tracks) {
        const Q taa = dot(T.a, T.a);
        for (auto& c : T.cv) { c.h = M_.verts[c.vid].lin(Q(0), T.a * (Q(1) / taa)); if (hasFaces) wallOf(c.vid, c.xi); }
        std::sort(T.cv.begin(), T.cv.end(), [](CV& x, CV& y) { return AlgReal::cmp(x.h, y.h) < 0; });
        for (size_t i = 0; i + 1 < T.cv.size(); ++i) {
          CV& x = T.cv[i]; CV& y = T.cv[i + 1]; bool any = false;
          for (int ci : T.cyls) {
            if (isCone(ci)) {  // (a track joined from several surfaces may reach beyond the apex of this cone: only the part on its nappe is its ruling)
              const Cone& co = cones_[ci - KJ_];
              if (M_.verts[x.vid].lin(Q(0) - dot(co.v, co.a), co.a).sign() < 0 || M_.verts[y.vid].lin(Q(0) - dot(co.v, co.a), co.a).sign() < 0) continue;
            }
            sRuls_[ci].push_back(SRul{x.vid, y.vid}); any = true;
          }
          if (T.byLine) continue;  // a rational line of the arrangement already runs along this ruling
          if (!any) { T.piece.push_back(-1); continue; }
          Piece pc; pc.kind = 2; pc.ld = T.a; pc.ray = T.ray; pc.lp = T.apex; bool fw = AlgReal::cmp(x.xi, y.xi) < 0;
          pc.vS = fw ? x.vid : y.vid; pc.vE = fw ? y.vid : x.vid; pc.vA = x.vid; pc.vB = y.vid;
          T.piece.push_back((int)P.size()); P.push_back(std::move(pc));
        }
      }
    if (!hasFaces) return;

    // 5. slabs: order the pieces on a rational sweep line, classify the cells in between
    std::vector<std::vector<int>> order(ns); std::vector<std::vector<int>> gapSel(ns);
    for (int s = 0; s < ns; ++s) {
      Q xs = AlgReal::between(ev[s], ev[s + 1]); V3 ob = O + m * (xs / mm);
      struct En { int piece; AlgReal z; };
      std::vector<En> en;
      if (xs > Q(0) - Xb && xs < Xb) {
        for (auto& L : lines) {
          int idx = 0;
          while (idx + 1 < (int)L.vx.size() && L.vx[idx + 1].cmp(xs) < 0) ++idx;
          en.push_back({L.piece[idx], AlgReal(L.M * xs + L.C)});
        }
      }
        for (int ci = 0; ci < Q_; ++ci) {
          if (!isEll[ci]) continue;
          auto rs = ci < KJ_ ? AlgReal::roots(linePoly(ci, ob, g)) : lineRoots(ci, ob, g);
          for (size_t ri = 0; ri < rs.size(); ++ri) {
            ConicKey key2 = makeKey(conicOf(ci), ob, g, rs[ri]); int pidx = -1;
            for (int ap : arcPiece[ci]) if (keyBetween(P[ap].ka, key2, P[ap].kb)) { pidx = ap; break; }
            if (pidx < 0 && isOpen[ci]) continue;  // beyond the last vertex of an open curve
            if (pidx < 0) internal("sweep line met the conic at a vertex");
            bool low = ri == 0;
            if (!isCone(ci) && P[pidx].seen && P[pidx].lower != low) internal("inconsistent conic branch");
            P[pidx].lower = low;
            en.push_back({pidx, rs[ri]});
          }
        }
      {
        for (auto& T : tracks) {
          if (T.byLine || T.piece.empty()) continue;
          const Q ge = dot(g, T.e), taa = dot(T.a, T.a);
          AlgReal z;  // where the sweep line crosses the ruling
          if (T.ray) { const V3 e0 = cross(N, T.d0), e1 = cross(N, T.d1); z = T.s.quotient(Poly({Q(0) - dot(ob - T.apex, e0), Q(0) - dot(ob - T.apex, e1)}), Poly({dot(g, e0), dot(g, e1)})); }
          else z = T.s.affine((Q(0) - dot(ob - O, T.e)) / ge, Q(1) / ge);
          AlgReal h = z.affine(dot(ob, T.a) / taa, dot(g, T.a) / taa); int pidx = -1;
          for (size_t i = 0; i + 1 < T.cv.size(); ++i)
            if (AlgReal::cmp(T.cv[i].h, h) < 0 && AlgReal::cmp(h, T.cv[i + 1].h) < 0) { pidx = T.piece[i]; break; }
          if (pidx < 0) continue;  // beyond the last vertex of the ruling: borders nothing
          en.push_back({pidx, z});
        }
      }
      std::sort(en.begin(), en.end(), [](En& x, En& y) { return AlgReal::cmp(x.z, y.z) < 0; });
      std::vector<int> sel;
      for (size_t j = 0; j + 1 < en.size(); ++j) {
        // the classification is constant along a curve piece, so a cell next to an already classified piece is known
        const Piece& lo = P[en[j].piece]; const Piece& up = P[en[j + 1].piece];
#ifndef GEONEL_PARANOID
        if (lo.seen) { sel.push_back(lo.above); continue; }
        if (up.seen) { sel.push_back(up.below); continue; }
#endif
        for (int att = 0;; ++att) {  // a surface may touch the plane exactly at the sample point: then take another point of the cell
          try { sel.push_back(classify(ob + g * sampleIn(en[j].z, en[j + 1].z, att), pid, glo, ghi)); break; }
          catch (const OnSurface&) { if (att >= 20) internal("plane samples stayed on a curved surface"); }
        }
      }
      for (size_t j = 0; j < en.size(); ++j) {
        Piece& pc = P[en[j].piece]; int bl = j > 0 ? sel[j - 1] : 0, ab = j + 1 < en.size() ? sel[j] : 0;
        if (pc.seen && (pc.below != bl || pc.above != ab)) internal("cell classification is not constant along a curve piece");
        pc.seen = true; pc.below = bl; pc.above = ab;
        order[s].push_back(en[j].piece);
      }
      gapSel[s] = std::move(sel);
    }

    // 6. rotation system at the vertices (counter-clockwise seen from N): right-going ends bottom to top, then left-going ends top to bottom
    std::map<int, std::vector<End>> rot;
    for (int s = 0; s < ns; ++s) for (int p : order[s]) if (wallOfV.at(P[p].vS) == s) rot[P[p].vS].push_back({p, false});
    for (int s = 0; s < ns; ++s) for (size_t j = order[s].size(); j-- > 0;) { int p = order[s][j]; if (wallOfV.at(P[p].vE) == s + 1) rot[P[p].vE].push_back({p, true}); }

    // 7. faces for both orientations
    for (int sg : {1, -1}) {
      std::vector<int> dir(P.size(), 0); bool any = false;
      for (size_t p = 0; p < P.size(); ++p) {
        bool ab = P[p].above == sg, bl = P[p].below == sg;
        if (P[p].seen && ab != bl) { dir[p] = (ab ? 1 : -1) * sg; any = true; }
      }
      if (!any) continue;
      std::vector<int> loopOf;
      auto loops = trace(P, dir, rot, sg < 0, loopOf, [&](int p, int d) {
        const Piece& pc = P[p]; HalfEdge h;
        h.from = d > 0 ? pc.vS : pc.vE; h.to = d > 0 ? pc.vE : pc.vS;
        if (pc.kind == 1) { h.kind = EKind::Arc; h.conic = pc.conic; h.ka = pc.ka; h.kb = pc.kb; h.rev = (d > 0) != pc.fw; }
        else { h.kind = EKind::Line; h.hasCarrier = pc.hasCarrier; h.lp = pc.lp; h.ld = pc.ld; h.ray = pc.ray; }
        return h;
      });
      std::vector<int> uf(loops.size());
      for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
      std::vector<std::vector<int>> lows;
      for (int s = 0; s < ns; ++s) {
        std::vector<int> ln; const auto& gs = gapSel[s];
        for (size_t j = 0; j < gs.size(); ++j) {
          if (gs[j] != sg || (j > 0 && gs[j - 1] == sg)) continue;
          size_t j1 = j; while (j1 + 1 < gs.size() && gs[j1 + 1] == sg) ++j1;
          int lb = loopOf[order[s][j]], lt = loopOf[order[s][j1 + 1]];
          if (lb < 0 || lt < 0) internal("selected cell without boundary");
          unite(uf, lb, lt); ln.push_back(lb); ln.push_back(lt);
        }
        lows.push_back(std::move(ln));
      }
      std::map<int, int> outer;  // the lowest crossing of a face on any sweep line lies on its outer loop
      for (auto& ln : lows) { std::set<int> seenR; for (int l : ln) { int r = findRoot(uf, l); if (seenR.insert(r).second) outer.emplace(r, l); } }
      for (size_t i = 0; i < loops.size(); ++i) {
        if (findRoot(uf, (int)i) != (int)i) continue;
        MFace f; f.planar = true; f.pl = sg > 0 ? Plane{N, D} : Plane{N * Q(-1), Q(0) - D};
        auto it = outer.find((int)i);
        if (it == outer.end()) internal("loop not reached by the sweep");
        f.loops.push_back(loops[it->second]);
        for (size_t j = 0; j < loops.size(); ++j) if (findRoot(uf, (int)j) == (int)i && (int)j != it->second) f.loops.push_back(loops[j]);
        M_.faces.push_back(std::move(f));
      }
    }
  }

  // ---------------------------------------------------------------- curves in which two cylinders cross
  // Such a curve is a quartic in space. Seen along the rulings of either cylinder it has two sheets (each ruling
  // meets the other cylinder in two points) that join at the folds, where a ruling touches the other cylinder.
  // All its vertices are known by now (every registered plane contributed its points); together with the folds of
  // both cylinders they cut the curve into atomic arcs that are monotone on both cylinders.
  void quartics() {
    where() = " (curves between crossing cylinders)";
    qarcsOf_.assign(Q_, {});
    // three surfaces that cross each other pairwise: their common points are vertices on all three curves
    for (size_t p1 = 0; p1 < qpairs_.size(); ++p1)
      for (size_t p2 = p1 + 1; p2 < qpairs_.size(); ++p2) {
        const QPair& x = qpairs_[p1]; const QPair& y = qpairs_[p2];
        if (x.i != y.i) continue;  // (pairs are ordered: the carrier is the smallest of the three, a cylinder)
        auto it = qpairId_.find({std::min(x.j, y.j), std::max(x.j, y.j)});
        if (it == qpairId_.end()) continue;
        for (int vid : triplePts(x.i, hformOf(x.i, x.j), hformOf(x.i, y.j))) {
          if (!onNappes(M_.verts[vid].c, {x.j, y.j})) continue;
          qverts_[p1].insert(vid); qverts_[p2].insert(vid); qverts_[it->second].insert(vid);
        }
      }
    // a point where two surfaces touch from outside may lie on a third one that crosses both: a vertex on both of its curves
    for (const Touch& tp : touch_)
      for (int k = 0; k < Q_; ++k) {
        if (k == tp.i || k == tp.j) continue;
        auto a = qpairId_.find({std::min(k, tp.i), std::max(k, tp.i)}), b = qpairId_.find({std::min(k, tp.j), std::max(k, tp.j)});
        if (a == qpairId_.end() || b == qpairId_.end()) continue;
        const int vid = addVertex(tp.base, tp.dir, tp.t);
        if (!onSurface(k, M_.verts[vid])) continue;
        qverts_[a->second].insert(vid); qverts_[b->second].insert(vid);
      }
    auto onLine = [&](const SharedLine& sl, int vid) {  // does a vertex lie on the shared line (on the nappes of both surfaces, apexes included)?
      const MVertex& mv = M_.verts[vid];
      if (!onNappes(mv.c, {sl.i, sl.j}, true)) return false;
      if (isCone(sl.i) && isApex(sl.i, mv)) return true;
      UVH p = chart(sl.i, mv.c);
      return AlgReal::cmp(p.u, sl.u) == 0 && AlgReal::cmp(p.v, sl.v) == 0;
    };
    for (size_t pi = 0; pi < qpairs_.size(); ++pi) {
      const int ci = qpairs_[pi].i, cj = qpairs_[pi].j; std::set<int> folds[2], ghost;
      const bool withCone = isCone(ci) || isCone(cj);
      if (isRuled(ci) && isRuled(cj) && hform(ci, cj).A.sign() == 0 && breaks(ci, cj).linesOnly) continue;  // nothing but straight lines in common: see the end
      for (SharedLine& sl : lines_) {
        // Next to a shared line the rest of the curve is still one point on every ruling, h = -c/2b; on the line itself
        // both vanish, and the curve passes through it at the limit of that quotient along the circle of rulings.
        if (sl.pair != (int)pi) continue;
        const RuledFrame& fr = frame_[ci]; const HForm& f = hform(ci, cj);
        const AlgReal tu = sl.v.affine(Q(0), Q(0) - fr.gv), tv = sl.u.affine(Q(0), fr.gu);  // a tangent of the circle at (u, v)
        const AlgReal dcu = AlgReal::combine(f.c[3], Q(2) * f.c[0], sl.u, f.c[1], sl.v, Q(0), sl.u), dcv = AlgReal::combine(f.c[4], f.c[1], sl.u, Q(2) * f.c[2], sl.v, Q(0), sl.u);
        const AlgReal num = AlgReal::combine(Q(0), Q(1), AlgReal::times(dcu, tu), Q(1), AlgReal::times(dcv, tv), Q(0), tu), den = AlgReal::combine(Q(0), Q(2) * f.b[1], tu, Q(2) * f.b[2], tv, Q(0), tu);
        AlgReal hs;
        if (den.sign() != 0) hs = algDivide(num, den).affine(Q(0), Q(-1));
        else {
          // b vanishes to second order: the surfaces touch along the line, and c vanishes to second order too. Along the
          // circle, (u, v) + d*tau - d^2 (gu gv / 2) (u, v) + ..., the quotient tends to the ratio of the second-order terms.
          if (num.sign() != 0) throw BoolError("unsupported", "two surfaces that share a straight line in a special position");
          const Q lam = fr.gu * fr.gv * Q::half();
          const AlgReal b2 = AlgReal::combine(Q(0), Q(0) - lam * f.b[1], sl.u, Q(0) - lam * f.b[2], sl.v, Q(0), sl.u);
          const AlgReal quad = AlgReal::combine(Q(0), f.c[0], AlgReal::times(tu, tu), f.c[1], AlgReal::times(tu, tv), f.c[2], AlgReal::times(tv, tv));
          const AlgReal c2 = AlgReal::combine(Q(0), Q(1), quad, Q(0) - lam, AlgReal::times(dcu, sl.u), Q(0) - lam, AlgReal::times(dcv, sl.v));
          if (b2.sign() == 0) throw BoolError("unsupported", "two surfaces that share a straight line in a special position");
          hs = algDivide(c2, b2).affine(Q(0), Q(-1, 2));
        }
        if (fr.cone && hs.sign() <= 0) continue;
        const std::array<AlgReal, 3> X = rulingPoint(ci, sl.u, sl.v, hs);
        if (!onNappes(X, {ci, cj}, true)) continue;
        sl.cross = addVertexC(X); sl.verts.insert(sl.cross); qverts_[pi].insert(sl.cross);
      }
      for (int side = 0; side < 2; ++side) {  // the folds: rulings of c that touch o
        const int c = side ? cj : ci, o = side ? ci : cj;
        if (!isRuled(c)) continue;
        const RuledFrame& fr = frame_[c]; const HForm& f = hform(c, o); const Q& A = f.A;
        if (A.sign() == 0) {  // one point on every ruling: no folds. On a cone, its apex lies on o: a point of the curve
          if (fr.cone && side == 1) { const int av = addVertex(fr.o, V3(Q(0), Q(0), Q(0)), AlgReal(Q(0))); if (onNappes(M_.verts[av].c, {o})) qverts_[pi].insert(av); }
          continue;
        }
        // on the ruling (u, v) the other surface is A h^2 + 2 b h + c = 0; the ruling touches it where b^2 - A c vanishes
        Quad2 circle{{fr.gu, Q(0), fr.gv, Q(0), Q(0), Q(0) - fr.K}};
        Quad2 disc{{f.b[1] * f.b[1] - A * f.c[0], Q(2) * f.b[1] * f.b[2] - A * f.c[1], f.b[2] * f.b[2] - A * f.c[2], Q(2) * f.b[0] * f.b[1] - A * f.c[3], Q(2) * f.b[0] * f.b[2] - A * f.c[4], f.b[0] * f.b[0] - A * f.c[5]}};
        ConicPair cp;
        try { cp = conicConic(circle, disc); } catch (const std::runtime_error&) { throw BoolError("unsupported", "folds of a curve between two surfaces: no separating direction found"); }
        if (cp.overlap) throw BoolError("unsupported", "degenerate position of two crossing surfaces");
        for (auto& pt : cp.pts) {
          AlgReal h = AlgReal::combine(Q(0) - f.b[0] / A, Q(0) - f.b[1] / A, pt.u, Q(0) - f.b[2] / A, pt.v, Q(0), pt.u);
          if (fr.cone && h.sign() <= 0) continue;  // on the other nappe of c
          std::array<AlgReal, 3> x = rulingPoint(c, pt.u, pt.v, h);
          const bool real = onNappes(x, {o}, true);  // (in the apex of o the curve passes from one nappe to the other: the fold is real, one of its two sheets is not)
          if (!real && side == 1) continue;  // not on the carrier at all
          int vid = addVertexC(x); folds[side].insert(vid);
          if (real) qverts_[pi].insert(vid); else ghost.insert(vid);  // ghost: a fold of the curve with the other nappe of cone o - it only tells where the real curve is not
        }
      }
      // A fold of both at once is a point where the surfaces touch: a double point of the curve, four arcs meet there.
      // The chains below cope with it (the curve is present on both sides of that ruling). They need other vertices
      // on every loop through it, so the curve is also cut by planes through the axis of the carrier. With a cone in
      // the pair this is always done, for both surfaces: then every closed loop of the curve has at least two vertices
      // (a loop around an axis has no folds on that surface), and a pair without any vertex does not meet at all.
      if (qpairs_[pi].node || withCone)
        for (int c : {ci, cj}) {
          if (!isRuled(c) || (c == cj && !withCone)) continue;
          const RuledFrame& fr = frame_[c];
          for (const V3& dirp : {fr.e1, fr.e2, fr.e1 + fr.e2}) for (int vid : planeCross(ci, cj, fr.o, dirp, fr.a)) qverts_[pi].insert(vid);
        }
      if (isSph(cj)) {
        // on the sphere the curve must be cut where it turns in the sweep direction - in the plane through the cylinder's
        // axis along the sweep - and where it crosses the seam
        const SphSweep& sw = sweep_[cj - K_]; const Sphere& sp = sphs_[cj - K_];
        if (scDir_[cj - K_] >= 0) { for (int vid : planeCross(ci, cj, cyls_[ci].c, sw.ax, cyls_[ci].a)) qverts_[pi].insert(vid); }
        else {  // the sweep axis is in general position: the turning points are common points of three quadrics
          const RuledFrame& fr = frame_[ci];
          const HForm turn = fr.cone ? hformOn(fr, turningQuadric(quad_[ci], sp.c, sw.ax)) : hformTurning(fr.o, fr.e1, fr.e2, fr.a, sp.c, sw.ax);
          for (int vid : triplePts(ci, hformOf(ci, cj), turn)) qverts_[pi].insert(vid);
        }
        for (int vid : planeCross(ci, cj, sp.c, sw.ax, sw.sd)) {
          int sd = M_.verts[vid].lin(Q(0) - dot(sp.c, sw.sd), sw.sd).sign();
          if (sd == 0) throw Reseed{};
          if (sd > 0) qverts_[pi].insert(vid);
        }
      }
      for (const SharedLine& sl : lines_)  // points of a shared line are common points, but not points of the rest of the curve - except where that crosses the line
        if (sl.pair == (int)pi) for (auto it = qverts_[pi].begin(); it != qverts_[pi].end();) { if (*it != sl.cross && onLine(sl, *it)) it = qverts_[pi].erase(it); else ++it; }
      if (isCone(ci)) {  // the apex of the carrier has no ruling of its own: where the curve passes through it, the chains below end in it
        for (auto it = qverts_[pi].begin(); it != qverts_[pi].end();) if (isApex(ci, M_.verts[*it])) it = qverts_[pi].erase(it); else ++it;
      }
      if (qverts_[pi].empty() && !(isCone(ci) && hform(ci, cj).A.sign() == 0)) { if (withCone) continue; throw BoolError("unsupported", "a curve between two cylinders without any vertex"); }

      const RuledFrame& fr = frame_[ci]; const HForm& f = hform(ci, cj); const Conic& ref = refConic_[ci];
      struct QV { int v; ConicKey k; int sh; bool ghost; };
      std::vector<QV> all;
      for (int pass = 0; pass < 2; ++pass)
        for (int v : pass ? ghost : qverts_[pi]) {
          QV x; x.v = v; x.k = surfKey(ci, M_.verts[v]); x.sh = sheetOf(ci, cj, M_.verts[v]); x.ghost = pass == 1;
          if ((x.sh == 0) != (folds[0].count(v) > 0)) internal("folds of a curve between two surfaces are inconsistent");
          all.push_back(x);
        }
      std::sort(all.begin(), all.end(), [](QV& x, QV& y) { return keyLess(x.k, y.k); });
      const Q uu = fr.gu;
      auto sq = AlgReal::roots(Poly({Q(0) - ref.alpha, Q(0), Q(1)}));
      AlgReal xmin = sq.front(), xmax = sq.back();
      // a point of the reference circle strictly between two keys (counter-clockwise from ka to kb): xi rational, eta = its other coordinate
      auto between = [&](ConicKey ka, ConicKey kb, int att, Q& xi, AlgReal& eta) {
        std::vector<ConicKey> two{ka, kb}; KeyRange kr = sampleBounds(two, 0, xmin, xmax);
        xi = sampleIn(kr.lo, kr.hi, att);
        eta = AlgReal::roots(Poly({Q(0) - ref.beta * (Q(1) - xi * xi / ref.alpha), Q(0), Q(1)}))[kr.quad < 2 ? 1 : 0];
      };
      // On a cone the curve runs off to infinity (h -> 0) along the rulings on which c(u, v) = 0. There the sheet whose
      // root passes through 0 ends without a vertex: the other root is -2b/A, so it is the larger one when b/A > 0.
      struct Brk { ConicKey k; int fold; bool ghost; };  // where a sheet ends: at a fold (index into all), or at infinity (fold = -1)
      std::vector<Brk> infB[2];
      if (fr.cone && f.A.sign() != 0) {
        const Breaks& B = breaks(ci, cj);
        for (size_t z = 0; z < B.zc.size(); ++z) {
          // (b = 0 there as well: both roots reach 0 together, and beyond that ruling there is no real root nearby: an end for either sheet)
          if (B.zcB[z] == 0) { infB[0].push_back(Brk{B.zc[z], -1, false}); infB[1].push_back(Brk{B.zc[z], -1, false}); continue; }
          infB[B.zcB[z] == f.A.sign() ? 1 : 0].push_back(Brk{B.zc[z], -1, false});
        }
      }
      // chains of vertices along one sheet, in the order of increasing angle; consecutive ones bound an atomic arc
      std::vector<std::vector<QV>> chains; std::vector<int> chainSheet; std::vector<char> chainCyclic;
      if (f.A.sign() == 0) {
        // one point on every ruling. The sheet ends where b = 0 (on a cone: in the apex, a vertex; on a cylinder: at infinity)
        // and, on a cone, where c = 0 (at infinity).
        const Breaks& B = breaks(ci, cj);
        struct Bk { ConicKey k; bool apex; };
        std::vector<Bk> bk;
        for (const ConicKey& z : B.zb) bk.push_back(Bk{z, fr.cone});
        for (const ConicKey& z : B.zc) bk.push_back(Bk{z, false});
        std::sort(bk.begin(), bk.end(), [](Bk& x, Bk& y) { return keyLess(x.k, y.k); });
        const int apexV = fr.cone ? addVertex(fr.o, V3(Q(0), Q(0), Q(0)), AlgReal(Q(0))) : -1;
        const bool apexOn = fr.cone && onNappes(M_.verts[apexV].c, {cj});
        auto positive = [&](const Q& xi, const AlgReal& eta) {  // is the point of the sample ruling on the nappe (h > 0)?
          if (!fr.cone) return true;
          const Q u = xi / fr.gu, k2 = ref.beta * (Q(1) - xi * xi / ref.alpha);
          const Q B0 = f.b[0] + f.b[1] * u, B1 = f.b[2] / fr.gv, C0 = f.c[0] * u * u + f.c[2] * k2 / (fr.gv * fr.gv) + f.c[3] * u + f.c[5], C1 = (f.c[1] * u + f.c[4]) / fr.gv;
          return eta.affine(C0, C1).sign() * eta.affine(B0, B1).sign() < 0;
        };
        if (bk.empty()) {
          std::vector<QV> ch; for (auto& x : all) ch.push_back(x);
          if (ch.size() == 1) throw BoolError("unsupported", "a closed curve between two surfaces with a single vertex");
          if (!ch.empty()) { chains.push_back(ch); chainSheet.push_back(1); chainCyclic.push_back(1); }
        } else
          for (size_t bi = 0; bi < bk.size(); ++bi) {
            const Bk& a = bk[bi]; const Bk& b = bk[(bi + 1) % bk.size()]; ConicKey ka = a.k, kb = b.k;
            if (bk.size() > 1 && keyEq(ka, kb)) throw BoolError("unsupported", "two surfaces that share a straight line");
            std::vector<QV> lo, hi2;
            for (auto& x : all) if (keyBetween(ka, x.k, kb)) (keyLess(ka, x.k) ? lo : hi2).push_back(x);
            std::vector<QV> inner = lo; inner.insert(inner.end(), hi2.begin(), hi2.end());
            if (inner.empty()) {
              if (!(a.apex && b.apex && apexOn)) continue;  // nothing to join
              Q xi; AlgReal eta; between(ka, kb, 0, xi, eta);
              if (!positive(xi, eta)) continue;
              // a loop that leaves the apex and comes back without any vertex: give it one
              for (int att = 0; att < 12 && inner.empty(); ++att) {
                between(ka, kb, att, xi, eta);
                for (int vid : planeCross(ci, cj, fr.o, fr.e2, fr.a + fr.e1 * (xi / uu))) {
                  ConicKey km = surfKey(ci, M_.verts[vid]);
                  if (keyBetween(ka, km, kb)) { qverts_[pi].insert(vid); inner.push_back(QV{vid, km, 1, false}); break; }
                }
              }
              if (inner.empty()) internal("no point found on a loop through the apex of a cone");
            }
            std::vector<QV> ch;
            if (a.apex && apexOn) ch.push_back(QV{apexV, a.k, 1, false});
            for (auto& x : inner) ch.push_back(x);
            if (b.apex && apexOn) ch.push_back(QV{apexV, b.k, 1, false});
            if (ch.size() < 2) continue;
            chains.push_back(ch); chainSheet.push_back(1); chainCyclic.push_back(0);
          }
      } else
      for (int sh : {-1, 1}) {
        std::vector<Brk> brk = infB[sh > 0 ? 1 : 0];
        for (size_t i = 0; i < all.size(); ++i) if (all[i].sh == 0) brk.push_back(Brk{all[i].k, (int)i, all[i].ghost});
        std::sort(brk.begin(), brk.end(), [](Brk& x, Brk& y) { return keyLess(x.k, y.k); });
        if (brk.empty()) {
          std::vector<QV> ch; for (auto& x : all) if (x.sh == sh) ch.push_back(x);
          if (ch.empty()) continue;
          if (ch.size() < 2) throw BoolError("unsupported", "a closed curve between two surfaces with a single vertex");
          chains.push_back(ch); chainSheet.push_back(sh); chainCyclic.push_back(1);
          continue;
        }
        for (size_t bi = 0; bi < brk.size(); ++bi) {
          const Brk& a = brk[bi]; const Brk& b = brk[(bi + 1) % brk.size()]; std::vector<QV> inner;
          ConicKey ka = a.k, kb = b.k;
          for (auto& x : all) if (x.sh == sh && keyBetween(ka, x.k, kb)) inner.push_back(x);
          if (brk.size() > 1 && keyEq(ka, kb)) continue;  // (a fold and an end at infinity on the same ruling)
          if (a.ghost || b.ghost) continue;
          if (inner.empty()) {  // no vertex in between: does this sheet exist over these angles at all?
            if (a.fold < 0 || b.fold < 0) continue;  // (nothing to join anyway)
            bool present = false, decided = false;
            for (int att = 0; att < 12 && !decided; ++att) {
              Q xi; AlgReal eta; between(ka, kb, att, xi, eta); std::vector<SampleRoot> hs;
              if (!sampleRoots(ci, cj, xi, eta, ref.beta * (Q(1) - xi * xi / ref.alpha), hs)) continue;
              decided = true;
              for (const SampleRoot& r : hs) present = present || r.sheet == sh;
            }
            if (!decided) internal("no ruling found between two folds");
            if (!present) continue;
          }
          {  // the vertices between two ends, in the order of increasing angle starting after a
            std::vector<QV> lo, hi2; ConicKey k0 = ka;
            for (auto& x : inner) (keyLess(k0, x.k) ? lo : hi2).push_back(x);
            inner = lo; inner.insert(inner.end(), hi2.begin(), hi2.end());
          }
          std::vector<QV> ch;
          if (a.fold >= 0) ch.push_back(all[a.fold]);
          for (auto& x : inner) ch.push_back(x);
          if (b.fold >= 0) ch.push_back(all[b.fold]);
          if (ch.size() < 2) continue;
          chains.push_back(ch); chainSheet.push_back(sh); chainCyclic.push_back(0);
        }
      }
      for (size_t c = 0; c < chains.size(); ++c) {
        auto& ch = chains[c]; size_t cnt = chainCyclic[c] ? ch.size() : ch.size() - 1;
        for (size_t i = 0; i < cnt; ++i) {
          const QV& p = ch[i]; const QV& q = ch[(i + 1) % ch.size()];
          QArc arc; arc.pair = (int)pi; arc.va = p.v; arc.vb = q.v; arc.mid = -1; arc.sheet[0] = chainSheet[c]; arc.ka[0] = p.k; arc.kb[0] = q.k;
          if (withCone) {
            // is the curve really there between these two vertices - on this sheet, and on the nappes of the cones? (Between two
            // vertices that cannot change. A vertex may also be a point where the surfaces merely touch, or the apex of a cone
            // in which the curve passes over to the other nappe.)
            bool present = false, decided = false;
            for (int att = 0; att < 12 && !decided; ++att) {
              Q xi; AlgReal eta; between(p.k, q.k, att, xi, eta); std::vector<SampleRoot> hs;
              if (!sampleRoots(ci, cj, xi, eta, ref.beta * (Q(1) - xi * xi / ref.alpha), hs)) continue;
              decided = true;
              for (const SampleRoot& r : hs) present = present || r.sheet == chainSheet[c];
            }
            if (!decided) internal("no ruling found between two vertices of a curve");
            if (!present) continue;
          }
          // a point strictly inside the arc: cut both surfaces with a rational plane through two rulings of the carrier that crosses the arc
          for (int att = 0; att < 12 && arc.mid < 0; ++att) {
            Q xi; AlgReal eta; between(p.k, q.k, att, xi, eta);
            const V3 pb = fr.cone ? fr.o : fr.o + fr.e1 * (xi / uu), pd = fr.cone ? fr.a + fr.e1 * (xi / uu) : fr.a;
            for (int vid : planeCross(ci, cj, pb, fr.e2, pd)) {
              const MVertex& mv = M_.verts[vid]; ConicKey km = surfKey(ci, mv);
              if (sheetOf(ci, cj, mv) == chainSheet[c] && keyBetween(arc.ka[0], km, arc.kb[0]) && sheetOf(cj, ci, mv) != 0 && !qverts_[pi].count(vid)) { arc.mid = vid; break; }
            }
          }
          if (arc.mid < 0) internal("no point found inside an arc of a curve between two surfaces");
          const MVertex& mm = M_.verts[arc.mid];
          arc.fwd1 = true; arc.sheet[1] = 1;
          if (isRuled(cj)) {
            const bool pa = isCone(cj) && isApex(cj, M_.verts[p.v]), qa = isCone(cj) && isApex(cj, M_.verts[q.v]);  // (an end in the apex of cj has no ruling of its own: the one the arc arrives on)
            ConicKey km = surfKey(cj, mm), kp, kq;
            if (!pa) kp = surfKey(cj, M_.verts[p.v]);
            if (!qa) kq = surfKey(cj, M_.verts[q.v]);
            if (pa && qa) internal("an arc from the apex of a cone to the same apex");
            if (pa) { auto lk = limitKey(cj, ci, km, kq); kp = lk.first; arc.fwd1 = !lk.second; }
            else if (qa) { auto lk = limitKey(cj, ci, km, kp); kq = lk.first; arc.fwd1 = lk.second; }
            else arc.fwd1 = keyBetween(kp, km, kq);
            arc.ka[1] = arc.fwd1 ? kp : kq; arc.kb[1] = arc.fwd1 ? kq : kp; arc.sheet[1] = sheetOf(cj, ci, mm);
          }
          qarcsOf_[ci].push_back((int)qarcs_.size()); qarcsOf_[cj].push_back((int)qarcs_.size()); qarcs_.push_back(arc);
        }
      }
    }
    // the shared straight lines: every vertex on them, in order; on both surfaces a ruling piece between consecutive ones
    for (SharedLine& sl : lines_) {
      for (int c : {sl.i, sl.j}) if (isCone(c)) { const int av = addVertex(frame_[c].o, V3(Q(0), Q(0), Q(0)), AlgReal(Q(0))); if (onLine(sl, av)) sl.verts.insert(av); }
      {  // every vertex of the model on the line (first sorted out in doubles: far from the line means not on it)
        const RuledFrame& fr = frame_[sl.i]; const double u = sl.u.toDouble(), v = sl.v.toDouble(); double b0[3], d[3], dd = 0;
        for (int k = 0; k < 3; ++k) { const double r = fr.e1[k].toDouble() * u + fr.e2[k].toDouble() * v; b0[k] = fr.o[k].toDouble() + (fr.cone ? 0 : r); d[k] = fr.a[k].toDouble() + (fr.cone ? r : 0); dd += d[k] * d[k]; }
        for (size_t vid = 0; vid < M_.verts.size(); ++vid) {
          const double* p = M_.verts[vid].p; double w[3] = {p[0] - b0[0], p[1] - b0[1], p[2] - b0[2]}, t = (w[0] * d[0] + w[1] * d[1] + w[2] * d[2]) / dd, r2 = 0, n2 = 1;
          for (int k = 0; k < 3; ++k) { r2 += std::pow(w[k] - t * d[k], 2); n2 += p[k] * p[k]; }
          if (r2 > 1e-10 * n2) continue;
          if (onLine(sl, (int)vid)) sl.verts.insert((int)vid);
        }
      }
      for (int c : {sl.i, sl.j}) {
        const RuledFrame& fr = frame_[c]; std::vector<std::pair<AlgReal, int>> vs;
        for (int vid : sl.verts) vs.push_back({M_.verts[vid].lin(Q(0) - dot(fr.o, fr.a), fr.a), vid});
        std::sort(vs.begin(), vs.end(), [](const std::pair<AlgReal, int>& x, const std::pair<AlgReal, int>& y) { return AlgReal::cmp(x.first, y.first) < 0; });
        for (size_t k = 0; k + 1 < vs.size(); ++k) sRuls_[c].push_back(SRul{vs[k].second, vs[k + 1].second});
      }
    }
  }

  // A form without a square term (the apex of cone c lies on o, or the axis of cylinder c is parallel to a ruling of
  // cone o): every ruling carries one point, h = -c/2b. It runs away where b = 0 - on a cone that is h -> infinity, the
  // apex itself, which then is a point of the curve - and on a cone it leaves the nappe through infinity where c = 0.
  // Where b and c vanish together, the whole ruling lies on o: a straight line shared by the two surfaces (`shared`).
  // When b vanishes identically (two cones with one apex), the surfaces have nothing but such lines in common (`linesOnly`).
  struct Breaks { std::vector<ConicKey> zb, zc; std::vector<int> zcB; std::vector<std::pair<AlgReal, AlgReal>> shared; bool linesOnly = false; };  // zcB: the sign of b at each zero of c
  mutable std::map<std::pair<int, int>, Breaks> brk_;
  static ConicKey keyOfUV(const RuledFrame& fr, const AlgReal& u, const AlgReal& v) {
    ConicKey k; k.x = u.affine(Q(0), fr.gu); const int sx = u.sign(), sy = v.sign();
    k.quad = (sx > 0 && sy >= 0) ? 0 : (sx <= 0 && sy > 0) ? 1 : (sx < 0 && sy <= 0) ? 2 : 3;
    return k;
  }
  const Breaks& breaks(int c, int o) const {
    auto it = brk_.find({c, o});
    if (it != brk_.end()) return it->second;
    const HForm& f = hform(c, o); const RuledFrame& fr = frame_[c]; Breaks B;
    B.linesOnly = f.A.sign() == 0 && f.b[1].sign() == 0 && f.b[2].sign() == 0 && f.b[0].sign() == 0;
    if (f.A.sign() == 0 && (f.b[1].sign() != 0 || f.b[2].sign() != 0)) {  // the line b0 + b1 u + b2 v = 0 and the circle gu u^2 + gv v^2 = K (b constant: it never vanishes)
      std::vector<std::pair<AlgReal, AlgReal>> pts;
      if (f.b[2].sign() != 0) {
        const Q m0 = Q(0) - f.b[0] / f.b[2], m1 = Q(0) - f.b[1] / f.b[2];  // v = m0 + m1 u
        for (AlgReal& u : AlgReal::roots(Poly({fr.gv * m0 * m0 - fr.K, Q(2) * fr.gv * m0 * m1, fr.gu + fr.gv * m1 * m1}))) pts.push_back({u, u.affine(m0, m1)});
      } else {
        const Q u0 = Q(0) - f.b[0] / f.b[1];
        for (AlgReal& v : AlgReal::roots(Poly({fr.gu * u0 * u0 - fr.K, Q(0), fr.gv}))) pts.push_back({AlgReal(u0), v});
      }
      // (one point only: b touches zero there without changing sign - the curve arrives from both sides, a cusp in the apex)
      for (auto& pt : pts) {
        UVH q; q.u = pt.first; q.v = pt.second; q.h = AlgReal(Q(0));
        if (formC(f, q).sign() == 0) { B.shared.push_back(pt); continue; }
        B.zb.push_back(keyOfUV(fr, pt.first, pt.second));
      }
    }
    if (fr.cone) {
      Quad2 circle{{fr.gu, Q(0), fr.gv, Q(0), Q(0), Q(0) - fr.K}}, cq{{f.c[0], f.c[1], f.c[2], f.c[3], f.c[4], f.c[5]}};
      ConicPair cp;
      try { cp = conicConic(circle, cq); } catch (const std::runtime_error&) { throw BoolError("unsupported", "a curve on a cone that runs to infinity: no separating direction found"); }
      if (cp.overlap) throw BoolError("unsupported", "two surfaces with the same directions at infinity");
      for (auto& pt : cp.pts) {
        const int sb = AlgReal::combine(f.b[0], f.b[1], pt.u, f.b[2], pt.v, Q(0), pt.u).sign();
        if (B.linesOnly) { B.shared.push_back({pt.u, pt.v}); continue; }
        if (f.A.sign() == 0 && sb == 0) continue;  // a shared line (found above), not an end at infinity
        B.zc.push_back(keyOfUV(fr, pt.u, pt.v)); B.zcB.push_back(sb);
      }
    }
    return brk_.emplace(std::make_pair(c, o), std::move(B)).first->second;
  }
  // An arc of the curve of (c, o) on a one-sheet surface c ends in the apex of c; its other end has the key kq and a point
  // inside it the key km. The key of the ruling along which it enters the apex, and whether the arc runs from kq to it
  // with increasing angle.
  std::pair<ConicKey, bool> limitKey(int c, int o, ConicKey km, ConicKey kq) const {
    const Breaks& B = breaks(c, o);
    auto freeOf = [&](ConicKey a, ConicKey b, const ConicKey* skip) {  // no other end of a sheet strictly between a and b?
      for (const auto* zs : {&B.zb, &B.zc}) for (const ConicKey& z0 : *zs) { ConicKey z = z0; if (skip && keyEq(z, *const_cast<ConicKey*>(skip))) continue; if (keyBetween(a, z, b)) return false; }
      return true;
    };
    for (const ConicKey& b0 : B.zb) {
      ConicKey b = b0;
      if (keyBetween(kq, km, b) && freeOf(kq, b, &b0)) return {b, true};
      if (keyBetween(b, km, kq) && freeOf(b, kq, &b0)) return {b, false};
    }
    internal("an arc into the apex of a cone without a ruling to arrive on");
  }
  // Where the sample ruling (u = xi / gu, v = eta / gv; eta^2 = k2) of the ruled surface c meets surface o: the valid
  // roots h with their sheets (on a cone only h > 0 counts; on a cone o only its nappe). False: the ruling touches o.
  struct SampleRoot { AlgReal h; int sheet; };
  bool sampleRoots(int c, int o, const Q& xi, const AlgReal& eta, const Q& k2, std::vector<SampleRoot>& out) const {
    const HForm& f = hform(c, o); const RuledFrame& fr = frame_[c]; const Q u = xi / fr.gu, A = f.A;
    // U(h) + eta V(h) = 0 with U = A h^2 + 2 B0 h + C0, V = 2 B1 h + C1
    const Q B0 = f.b[0] + f.b[1] * u, B1 = f.b[2] / fr.gv, C0 = f.c[0] * u * u + f.c[2] * k2 / (fr.gv * fr.gv) + f.c[3] * u + f.c[5], C1 = (f.c[1] * u + f.c[4]) / fr.gv;
    out.clear();
    if (A.sign() == 0) {  // one root: h = -(C0 + C1 eta) / 2 (B0 + B1 eta)
      const int sbd = eta.affine(B0, B1).sign();
      if (sbd == 0) return eta.affine(C0, C1).sign() != 0;  // no finite point on this ruling (if the ruling lies on o: take another one)
      AlgReal h = eta.quotient(Poly({Q(0) - C0, Q(0) - C1}), Poly({Q(2) * B0, Q(2) * B1}));
      if (fr.cone && h.sign() <= 0) return true;
      if (isCone(o)) {
        const Cone& co = cones_[o - KJ_]; const Q w0 = dot(fr.o - co.v, co.a), wa = dot(fr.a, co.a), w1 = dot(fr.e1, co.a) * u, pe = dot(fr.e2, co.a) / fr.gv;
        AlgReal val = fr.cone ? AlgReal::combine(wa + w1, w0, h, pe, eta, Q(0), h) : AlgReal::combine(w0 + w1, wa, h, pe, eta, Q(0), h);
        if (val.sign() <= 0) return true;
      }
      out.push_back(SampleRoot{h, 1});
      return true;
    }
    const int ds = eta.affine(B0 * B0 + B1 * B1 * k2 - A * C0, Q(2) * B0 * B1 - A * C1).sign();
    if (ds < 0) return true;  // this ruling misses the other surface
    if (ds == 0) return false;
    Poly U({C0, Q(2) * B0, A}), V({C1, Q(2) * B1});
    std::vector<AlgReal> hs;  // the roots of U^2 - eta^2 V^2 that belong to this eta (the others belong to -eta)
    if (B1.sign() == 0 && C1.sign() == 0) hs = AlgReal::roots(U);  // the same for eta and -eta
    else for (AlgReal& h : AlgReal::roots(U * U + scaled(V * V, Q(0) - k2))) { int sv2 = h.signOf(V); if (sv2 == 0 || h.signOf(U) * sv2 == -eta.sign()) hs.push_back(h); }
    if (hs.size() != 2) internal("a ruling does not cross a curve between two surfaces twice");
    for (int idx = 0; idx < 2; ++idx) {
      const AlgReal& h = hs[idx];
      if (fr.cone && h.sign() <= 0) continue;
      if (isCone(o)) {
        // (X - v_o).a_o along the ruling, as P(h) + pe*eta (times h > 0 on a cone); with eta = -U(h)/V(h) its sign is that of (P V - pe U) * sign(V)
        const Cone& co = cones_[o - KJ_]; const Q w0 = dot(fr.o - co.v, co.a), wa = dot(fr.a, co.a), w1 = dot(fr.e1, co.a) * u, pe = dot(fr.e2, co.a) / fr.gv;
        const Poly Pl = fr.cone ? Poly({wa + w1, w0}) : Poly({w0 + w1, wa});
        int sn;
        const int svh = h.signOf(V);
        if (svh != 0) sn = h.signOf(Pl * V + scaled(U, Q(0) - pe)) * svh;
        else if (pe.sign() == 0) sn = h.signOf(Pl);
        else if (Pl.deg() < 0) sn = pe.sign() * eta.sign();
        else return false;  // (cannot be decided on this ruling: take another one)
        if (sn <= 0) continue;
      }
      out.push_back(SampleRoot{h, idx == 0 ? -1 : 1});
    }
    return true;
  }

  // ---------------------------------------------------------------- one cylinder
  void sigma(int ci) {
    const Cylinder& cy = cyls_[ci]; const V3& a = cy.a; const Q aa_ = dot(a, a);
    if (sig_[0][ci].empty() && sig_[1][ci].empty()) return;  // no face on this cylinder can appear in the result
    where() = " (cylinder arrangement)";
    const Conic& ref = refConic_[ci];
    const Q uu = dot(ref.u, ref.u), ww = dot(ref.w, ref.w);
    auto sq = AlgReal::roots(Poly({Q(0) - ref.alpha, Q(0), Q(1)}));
    AlgReal xmin = sq.front(), xmax = sq.back();
    const std::vector<SRul>& ruls = sRuls_[ci];

    // atomic curves: every arc of every plane's conic on this cylinder, and the ruling pieces
    struct SArc { int conic; ConicKey ka, kb; int va, vb; };
    std::vector<SArc> arcs;
    for (size_t p = 0; p < planes_.size(); ++p) {
      const int cid = conicAlias_[p * Q_ + ci]; auto& cv = conicCV_[cid];
      for (size_t i = 0; i < cv.size(); ++i) arcs.push_back(SArc{cid, cv[i].key, cv[(i + 1) % cv.size()].key, cv[i].vid, cv[(i + 1) % cv.size()].vid});
    }
    struct SV { ConicKey key; AlgReal h; int wall = -1; };
    std::map<int, SV> sv;
    auto reg = [&](int v) {
      if (sv.count(v)) return;
      const MVertex& mv = M_.verts[v]; SV x; x.key = makeKey(ref, mv); x.h = mv.lin(Q(0) - dot(cy.c, a) / aa_, a * (Q(1) / aa_));
      sv.emplace(v, std::move(x));
    };
    for (auto& c : arcs) { reg(c.va); reg(c.vb); }
    for (int qa : qarcsOf_[ci]) { reg(qarcs_[qa].va); reg(qarcs_[qa].vb); }
    for (auto& r : ruls) { reg(r.vlo); reg(r.vhi); }
    std::vector<ConicKey> wk;
    for (auto& [v, x] : sv) wk.push_back(x.key);
    std::sort(wk.begin(), wk.end(), [](ConicKey& x, ConicKey& y) { return keyLess(x, y); });
    { std::vector<ConicKey> u; for (auto& x : wk) if (u.empty() || !keyEq(u.back(), x)) u.push_back(x); wk = std::move(u); }
    const int W = (int)wk.size();
    if (W < 2) internal("cylinder arrangement without walls");
    std::vector<std::vector<int>> wallVerts(W);
    for (auto& [v, x] : sv) {
      int lo = 0, hi = W - 1;
      while (lo < hi) { int mid = (lo + hi) / 2; if (keyLess(wk[mid], x.key)) lo = mid + 1; else hi = mid; }
      if (!keyEq(wk[lo], x.key)) internal("vertex is not on a wall of the cylinder");
      x.wall = lo; wallVerts[lo].push_back(v);
    }

    std::vector<Piece> P; std::vector<int> sense;  // arcs: +1 if counter-clockwise in the conic means increasing angle
    for (auto& c : arcs) {
      Piece pc; pc.kind = 1; pc.conic = c.conic; pc.ka = c.ka; pc.kb = c.kb; pc.vA = c.va; pc.vB = c.vb;
      int sn = dot(conicPlaneAt(c.conic).n, a).sign();
      pc.vS = sn > 0 ? c.va : c.vb; pc.vE = sn > 0 ? c.vb : c.va;  // "S" = start in the direction of increasing angle
      P.push_back(std::move(pc)); sense.push_back(sn);
    }
    const size_t nArc = P.size();
    for (int qa : qarcsOf_[ci]) {  // arcs of the curves in which other cylinders cross this one
      const QArc& A = qarcs_[qa]; const int side = qpairs_[A.pair].i == ci ? 0 : 1; const bool fw = side == 0 || A.fwd1;
      Piece pc; pc.kind = 4; pc.conic = qa; pc.ka = A.ka[side]; pc.kb = A.kb[side]; pc.lower = A.sheet[side] < 0;
      pc.vS = fw ? A.va : A.vb; pc.vE = fw ? A.vb : A.va;  // "S" = start in the direction of increasing angle
      P.push_back(std::move(pc));
    }
    const size_t nCurve = P.size();
    std::vector<int> rulWall;
    for (int w = 0; w < W; ++w) {
      auto& vs = wallVerts[w];
      std::sort(vs.begin(), vs.end(), [&](int x, int y) { return AlgReal::cmp(sv.at(x).h, sv.at(y).h) < 0; });
      for (size_t i = 0; i + 1 < vs.size(); ++i) {
        Q lam = AlgReal::between(sv.at(vs[i]).h, sv.at(vs[i + 1]).h); bool covered = false;
        for (auto& r : ruls) if (sv.at(r.vlo).wall == w && sv.at(r.vlo).h.cmp(lam) < 0 && sv.at(r.vhi).h.cmp(lam) > 0) { covered = true; break; }
        if (!covered) continue;
        Piece pc; pc.kind = 2; pc.vS = vs[i]; pc.vE = vs[i + 1];  // "S" = lower end
        P.push_back(std::move(pc)); rulWall.push_back(w);
      }
    }

    // slabs between consecutive walls: order the arcs along a sample ruling, classify the cells
    struct Hf { int arc; AlgReal h; };  // a curve piece and the height at which it crosses the sample ruling
    std::vector<std::vector<int>> order(W), gapSel(W);
    for (int w = 0; w < W; ++w) {
      KeyRange kr = sampleBounds(wk, w, xmin, xmax);
      for (int att = 0;; ++att) {
        if (att >= 40) throw BoolError("classify", "cylinder samples stayed degenerate");
        Q xi = sampleIn(kr.lo, kr.hi, att);
        AlgReal eta = AlgReal::roots(Poly({Q(0) - ref.beta * (Q(1) - xi * xi / ref.alpha), Q(0), Q(1)}))[kr.quad < 2 ? 1 : 0];
        V3 R0 = cy.c + ref.u * (xi / uu), E = ref.w * (Q(1) / ww);  // ruling: R0 + eta*E + lambda*a, lambda = height above the base point
        std::vector<Hf> en;
        for (size_t i = 0; i < nArc; ++i) {
          const Plane& pk = conicPlaneAt(arcs[i].conic);
          Q na = dot(pk.n, a), l0 = (pk.d - dot(pk.n, R0)) / na, l1 = (Q(0) - dot(pk.n, E)) / na;
          ConicKey p = makeKey(conicAt(arcs[i].conic), R0 + a * l0, E + a * l1, eta);
          if (keyBetween(P[i].ka, p, P[i].kb)) en.push_back({(int)i, eta.affine(l0, l1)});
        }
        bool retry = false;
        if (nCurve > nArc) {
          ConicKey ks = makeKey(ref, R0, E, eta); const Q k2 = ref.beta * (Q(1) - xi * xi / ref.alpha);  // eta^2
          for (size_t pi = 0; pi < qpairs_.size() && !retry; ++pi) {
            if (qpairs_[pi].i != ci && qpairs_[pi].j != ci) continue;
            const int o = qpairs_[pi].i == ci ? qpairs_[pi].j : qpairs_[pi].i;
            std::vector<SampleRoot> hs;
            if (!sampleRoots(ci, o, xi, eta, k2, hs)) { retry = true; break; }
            for (const SampleRoot& r : hs) {
              int pidx = -1;
              for (size_t i = nArc; i < nCurve && pidx < 0; ++i) if (qarcs_[P[i].conic].pair == (int)pi && P[i].lower == (r.sheet < 0) && keyBetween(P[i].ka, ks, P[i].kb)) pidx = (int)i;
              if (pidx < 0) { if (isCone(o)) continue; internal("sample ruling met a curve between two cylinders at a vertex"); }  // (a curve on a cone has ends without a vertex: beyond them it borders nothing)
              en.push_back({pidx, r.h});
            }
          }
        }
        if (retry) continue;
        std::sort(en.begin(), en.end(), [&](Hf& x, Hf& y) { return AlgReal::cmp(x.h, y.h) < 0; });
        std::vector<int> sel;
        try {
          for (size_t j = 0; j + 1 < en.size(); ++j) {
            const Piece& lo = P[en[j].arc]; const Piece& up = P[en[j + 1].arc];
#ifndef GEONEL_PARANOID
            if (lo.seen) { sel.push_back(lo.above); continue; }
            if (up.seen) { sel.push_back(up.below); continue; }
#endif
            sel.push_back(classifySigma(ci, R0, E, eta, sampleIn(en[j].h, en[j + 1].h, att)));
          }
        } catch (const Degenerate&) { continue; }
        order[w].clear();
        for (size_t j = 0; j < en.size(); ++j) {
          Piece& pc = P[en[j].arc]; int bl = j > 0 ? sel[j - 1] : 0, ab = j + 1 < en.size() ? sel[j] : 0;
          if (pc.seen && (pc.below != bl || pc.above != ab)) internal("cell classification is not constant along an arc on the cylinder");
          pc.seen = true; pc.below = bl; pc.above = ab;
          order[w].push_back(en[j].arc);
        }
        gapSel[w] = std::move(sel);
        break;
      }
    }
    // cells left and right of a ruling piece: locate it among the arcs of the neighbouring slab, evaluated on the ruling itself
    auto sideSel = [&](const Piece& r, int slab) {
      Q lam = AlgReal::between(sv.at(r.vS).h, sv.at(r.vE).h);
      const MVertex& mv = M_.verts[r.vS];
      int below = 0;
      for (int arc : order[slab]) {
        if (P[arc].kind == 4) {  // a curve between two cylinders: is its point on this ruling below the height lam?
          const QArc& A = qarcs_[P[arc].conic]; const int side = qpairs_[A.pair].i == ci ? 0 : 1, o = side ? qpairs_[A.pair].i : qpairs_[A.pair].j;
          {  // an arc that ends on this very ruling: its end vertex tells
            const int w0 = sv.at(r.vS).wall, ve = sv.at(P[arc].vS).wall == w0 ? P[arc].vS : sv.at(P[arc].vE).wall == w0 ? P[arc].vE : -1;
            if (ve >= 0) { const int c = sv.at(ve).h.cmp(lam); if (c == 0) internal("a curve ends in the interior of a ruling piece"); if (c < 0) ++below; continue; }
          }
          std::array<AlgReal, 3> Wp; const Q lc = lam + dot(cy.c, a) / aa_;
          for (int k = 0; k < 3; ++k) { V3 l = a * (Q(0) - a[k] / aa_); l[k] = l[k] + Q(1); Wp[k] = mv.lin(a[k] * lc, l); }
          int sb = sheetBelow(ci, o, A.sheet[side], Wp);
          if (sb == 0) internal("a curve passes through the interior of a ruling piece");
          if (sb < 0) ++below;
          continue;
        }
        // the point W of the ruling at height lam is V + a*(lam - height(V)); the sign of pk.d - pk.n.W is linear in V
        const Plane& pk = conicPlaneAt(arcs[arc].conic); const Q na = dot(pk.n, a);
        int sgn = mv.lin(pk.d - na * lam - na * dot(cy.c, a) / aa_, a * (na / aa_) - pk.n).sign() * na.sign();
        if (sgn == 0) internal("an arc passes through the interior of a ruling piece");
        if (sgn < 0) ++below;
      }
      int n = (int)order[slab].size();
      return (below == 0 || below == n) ? 0 : gapSel[slab][below - 1];
    };
    std::vector<int> rulL(P.size(), 0), rulR(P.size(), 0);
    for (size_t i = nCurve; i < P.size(); ++i) { int w = rulWall[i - nCurve]; rulL[i] = sideSel(P[i], (w - 1 + W) % W); rulR[i] = sideSel(P[i], w); }
    // rotation at a vertex, counter-clockwise seen from outside: right-going arcs bottom to top, ruling up, left-going arcs top to bottom, ruling down
    std::map<int, std::vector<End>> rot;
    for (auto& [v, x] : sv) {
      int w = x.wall, wl = (w - 1 + W) % W; auto& R = rot[v];
      for (int p : order[w]) if (P[p].vS == v) R.push_back({p, false});
      for (size_t i = nCurve; i < P.size(); ++i) if (P[i].vS == v) R.push_back({(int)i, false});
      for (size_t j = order[wl].size(); j-- > 0;) { int p = order[wl][j]; if (P[p].vE == v) R.push_back({p, true}); }
      for (size_t i = nCurve; i < P.size(); ++i) if (P[i].vE == v) R.push_back({(int)i, true});
    }
    for (int sg : {1, -1}) {  // +1: faces whose normal points away from the axis, -1: towards it
      std::vector<int> dir(P.size(), 0); bool any = false;  // seen from outside: +1 = increasing angle (arcs) / upwards (rulings)
      for (size_t i = 0; i < nCurve; ++i) { bool ab = P[i].above == sg, bl = P[i].below == sg; if (P[i].seen && ab != bl) { dir[i] = ab ? 1 : -1; any = true; } }
      for (size_t i = nCurve; i < P.size(); ++i) { bool l = rulL[i] == sg, r = rulR[i] == sg; if (l != r) { dir[i] = l ? 1 : -1; any = true; } }
      if (!any) continue;
      std::vector<int> loopOf;
      auto loops = trace(P, dir, rot, false, loopOf, [&](int p, int d) {
        const Piece& pc = P[p]; HalfEdge h;
        h.from = d > 0 ? pc.vS : pc.vE; h.to = d > 0 ? pc.vE : pc.vS;
        if (pc.kind == 1) { h.kind = EKind::Arc; h.conic = pc.conic; h.ka = pc.ka; h.kb = pc.kb; h.rev = (d > 0) != (sense[p] > 0); }
        else if (pc.kind == 4) { h.kind = EKind::Quartic; h.conic = qarcs_[pc.conic].pair; h.mid = qarcs_[pc.conic].mid; }
        else { h.kind = EKind::Line; h.hasCarrier = false; h.ld = a; }
        return h;
      });
      std::vector<int> uf(loops.size());
      for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
      for (int w = 0; w < W; ++w) {
        const auto& gs = gapSel[w];
        for (size_t j = 0; j < gs.size(); ++j) {
          if (gs[j] != sg || (j > 0 && gs[j - 1] == sg)) continue;
          size_t j1 = j; while (j1 + 1 < gs.size() && gs[j1 + 1] == sg) ++j1;
          int lb = loopOf[order[w][j]], lt = loopOf[order[w][j1 + 1]];
          if (lb < 0 || lt < 0) internal("selected cell on the cylinder without boundary");
          unite(uf, lb, lt);
        }
      }
      for (size_t i = 0; i < loops.size(); ++i) {
        if (findRoot(uf, (int)i) != (int)i) continue;
        MFace f; f.planar = false; f.cyl = ci; f.outward = sg > 0;
        for (size_t j = 0; j < loops.size(); ++j) {
          if (findRoot(uf, (int)j) != (int)i) continue;
          std::vector<HalfEdge> L = loops[j];
          if (!f.outward) { std::reverse(L.begin(), L.end()); for (auto& e : L) e = reversedEdge(e); }  // the normal points to the axis
          f.loops.push_back(std::move(L));
        }
        M_.faces.push_back(std::move(f));
      }
    }
  }

  // ---------------------------------------------------------------- one cone
  // Like a cylinder, in the chart (ruling, position t along it from the apex). The apex is the lower end of every
  // ruling: the cell between it and the lowest curve is a cell like any other (the face of a pointed cone), and the
  // apex is a vertex only where rulings end in it.
  void cone(int qi) {
    const Cone& co = cones_[qi - KJ_]; const V3& a = co.a; const Q aa_ = dot(a, a);
    if (sig_[0][qi].empty() && sig_[1][qi].empty()) return;  // no face on this cone can appear in the result
    where() = " (cone arrangement)";
    const Conic& ref = refConic_[qi];
    const Q uu = dot(ref.u, ref.u), ww = dot(ref.w, ref.w);
    auto sq = AlgReal::roots(Poly({Q(0) - ref.alpha, Q(0), Q(1)}));
    AlgReal xmin = sq.front(), xmax = sq.back();
    const std::vector<SRul>& ruls = sRuls_[qi];
    const int apexV = addVertex(co.v, V3(Q(0), Q(0), Q(0)), AlgReal(Q(0)));

    // atomic curves: every arc of every plane's conic on this cone, and the ruling pieces
    struct SArc { int conic; ConicKey ka, kb; int va, vb; bool inc; };  // inc: counter-clockwise in the conic = increasing angle about the axis
    std::vector<SArc> arcs;
    for (size_t p = 0; p < planes_.size(); ++p) {
      const int cid = conicAlias_[p * Q_ + qi]; const Conic& k = conicAt(cid); auto& cv = conicCV_[cid];
      const bool open = openConic(k.type);
      if (!open && !closedConic(k.type)) continue;
      // (N x grad F runs about the axis in the sense of sign(d - n.apex); it is the counter-clockwise sense of an ellipse and the opposite one on an open curve)
      const int hs = (planes_[p].d - dot(planes_[p].n, co.v)).sign(); const bool inc = open ? hs < 0 : hs > 0;
      for (size_t i = 0; i + (open ? 1 : 0) < cv.size(); ++i) arcs.push_back(SArc{cid, cv[i].key, cv[(i + 1) % cv.size()].key, cv[i].vid, cv[(i + 1) % cv.size()].vid, inc});
    }
    struct SV { ConicKey key; AlgReal h; int wall = -1; };
    std::map<int, SV> sv;
    auto reg = [&](int v) {
      if (v == apexV || sv.count(v)) return;
      const MVertex& mv = M_.verts[v]; SV x; x.key = coneKey(qi, mv); x.h = mv.lin(Q(0) - dot(co.v, a) / aa_, a * (Q(1) / aa_));
      sv.emplace(v, std::move(x));
    };
    for (auto& c : arcs) { reg(c.va); reg(c.vb); }
    for (int qa : qarcsOf_[qi]) { reg(qarcs_[qa].va); reg(qarcs_[qa].vb); }
    for (auto& r : ruls) { reg(r.vlo); reg(r.vhi); }
    std::vector<ConicKey> wk;
    for (auto& [v, x] : sv) wk.push_back(x.key);
    for (int qa : qarcsOf_[qi]) {  // a curve that runs into the apex arrives along a ruling: a wall as well
      const QArc& A = qarcs_[qa]; const int side = qpairs_[A.pair].i == qi ? 0 : 1;
      if (A.va == apexV || A.vb == apexV) { wk.push_back(A.ka[side]); wk.push_back(A.kb[side]); }
    }
    std::sort(wk.begin(), wk.end(), [](ConicKey& x, ConicKey& y) { return keyLess(x, y); });
    { std::vector<ConicKey> u; for (auto& x : wk) if (u.empty() || !keyEq(u.back(), x)) u.push_back(x); wk = std::move(u); }
    const int W = (int)wk.size();
    if (W < 2) internal("cone arrangement without walls");
    std::vector<std::vector<int>> wallVerts(W);
    for (auto& [v, x] : sv) {
      int lo = 0, hi = W - 1;
      while (lo < hi) { int mid = (lo + hi) / 2; if (keyLess(wk[mid], x.key)) lo = mid + 1; else hi = mid; }
      if (!keyEq(wk[lo], x.key)) internal("vertex is not on a wall of the cone");
      x.wall = lo; wallVerts[lo].push_back(v);
    }
    const AlgReal zero(Q(0));
    auto hOf = [&](int v) -> const AlgReal& { return v == apexV ? zero : sv.at(v).h; };

    std::vector<Piece> P; std::vector<int> sense;
    for (auto& c : arcs) {
      Piece pc; pc.kind = 1; pc.conic = c.conic; pc.ka = c.ka; pc.kb = c.kb; pc.vA = c.va; pc.vB = c.vb;
      pc.vS = c.inc ? c.va : c.vb; pc.vE = c.inc ? c.vb : c.va;  // "S" = start in the direction of increasing angle
      P.push_back(std::move(pc)); sense.push_back(c.inc ? 1 : -1);
    }
    const size_t nArc = P.size();
    for (int qa : qarcsOf_[qi]) {  // arcs of the curves in which other surfaces cross this cone
      const QArc& A = qarcs_[qa]; const int side = qpairs_[A.pair].i == qi ? 0 : 1; const bool fw = side == 0 || A.fwd1;
      Piece pc; pc.kind = 4; pc.conic = qa; pc.ka = A.ka[side]; pc.kb = A.kb[side]; pc.lower = A.sheet[side] < 0;
      pc.vS = fw ? A.va : A.vb; pc.vE = fw ? A.vb : A.va;  // "S" = start in the direction of increasing angle
      P.push_back(std::move(pc)); sense.push_back(0);
    }
    const size_t nCurve = P.size();
    std::vector<int> rulWall;
    for (int w = 0; w < W; ++w) {
      auto& vs = wallVerts[w];
      std::sort(vs.begin(), vs.end(), [&](int x, int y) { return AlgReal::cmp(sv.at(x).h, sv.at(y).h) < 0; });
      for (size_t i = 0; i < vs.size(); ++i) {
        const int lo = i == 0 ? apexV : vs[i - 1], hi = vs[i];
        Q lam = AlgReal::between(hOf(lo), hOf(hi)); bool covered = false;
        for (auto& r : ruls) if (sv.at(r.vhi).wall == w && hOf(r.vlo).cmp(lam) < 0 && hOf(r.vhi).cmp(lam) > 0) { covered = true; break; }
        if (!covered) continue;
        Piece pc; pc.kind = 2; pc.vS = lo; pc.vE = hi;  // "S" = lower end
        P.push_back(std::move(pc)); rulWall.push_back(w);
      }
    }

    // slabs between consecutive walls: order the arcs along a sample ruling, classify the cells (gap j lies below the j-th arc; gap 0 starts at the apex)
    struct Hf { int arc; AlgReal h; };
    std::vector<std::vector<int>> order(W), gapSel(W);
    for (int w = 0; w < W; ++w) {
      KeyRange kr = sampleBounds(wk, w, xmin, xmax);
      for (int att = 0;; ++att) {
        if (att >= 40) throw BoolError("classify", "cone samples stayed degenerate");
        Q xi = sampleIn(kr.lo, kr.hi, att);
        AlgReal eta = AlgReal::roots(Poly({Q(0) - ref.beta * (Q(1) - xi * xi / ref.alpha), Q(0), Q(1)}))[kr.quad < 2 ? 1 : 0];
        const V3 D0 = a + ref.u * (xi / uu), E = ref.w * (Q(1) / ww);  // the ruling: apex + t*(D0 + eta*E)
        ConicKey ks; ks.quad = kr.quad; ks.x = AlgReal(xi);
        std::vector<Hf> en;
        for (size_t i = 0; i < nArc; ++i) {
          const Plane& pk = conicPlaneAt(arcs[i].conic);
          const Q hP = pk.d - dot(pk.n, co.v), d0 = dot(pk.n, D0), d1 = dot(pk.n, E);
          const int sd = eta.affine(d0, d1).sign();
          if (sd == 0 || sd != hP.sign()) continue;  // the plane meets this ruling not at all, or on the other nappe
          if (!keyBetween(sv.at(P[i].vS).key, ks, sv.at(P[i].vE).key)) continue;
          en.push_back({(int)i, eta.quotient(Poly({hP}), Poly({d0, d1}))});
        }
        bool retry = false;
        if (nCurve > nArc) {
          const Q k2 = ref.beta * (Q(1) - xi * xi / ref.alpha);  // eta^2
          for (size_t pi = 0; pi < qpairs_.size() && !retry; ++pi) {
            if (qpairs_[pi].i != qi && qpairs_[pi].j != qi) continue;
            const int o = qpairs_[pi].i == qi ? qpairs_[pi].j : qpairs_[pi].i;
            std::vector<SampleRoot> hs;
            if (!sampleRoots(qi, o, xi, eta, k2, hs)) { retry = true; break; }
            for (const SampleRoot& r : hs) {  // (h = 1/t: the larger root is the one nearer to the apex)
              int pidx = -1;
              for (size_t i = nArc; i < nCurve && pidx < 0; ++i) if (qarcs_[P[i].conic].pair == (int)pi && P[i].lower == (r.sheet < 0) && keyBetween(P[i].ka, ks, P[i].kb)) pidx = (int)i;
              if (pidx < 0) continue;  // beyond the last vertex of a curve that runs to infinity: borders nothing
              en.push_back({pidx, algDivide(AlgReal(Q(1)), r.h)});
            }
          }
        }
        if (retry) continue;
        std::sort(en.begin(), en.end(), [&](Hf& x, Hf& y) { return AlgReal::cmp(x.h, y.h) < 0; });
        std::vector<int> sel;
        try {
          for (size_t j = 0; j < en.size(); ++j) {
            const Piece& up = P[en[j].arc];
#ifndef GEONEL_PARANOID
            if (j > 0 && P[en[j - 1].arc].seen) { sel.push_back(P[en[j - 1].arc].above); continue; }
            if (up.seen) { sel.push_back(up.below); continue; }
#endif
            (void)up;
            Q lam = sampleIn(j > 0 ? en[j - 1].h : zero, en[j].h, att);
            sel.push_back(classifyCone(qi, co.v + D0 * lam, E * lam, eta));
          }
        } catch (const Degenerate&) { continue; }
        order[w].clear();
        for (size_t j = 0; j < en.size(); ++j) {
          Piece& pc = P[en[j].arc]; int bl = sel[j], ab = j + 1 < en.size() ? sel[j + 1] : 0;
          if (pc.seen && (pc.below != bl || pc.above != ab)) internal("cell classification is not constant along an arc on the cone");
          pc.seen = true; pc.below = bl; pc.above = ab;
          order[w].push_back(en[j].arc);
        }
        gapSel[w] = std::move(sel);
        break;
      }
    }
    // cells left and right of a ruling piece: locate it among the arcs of the neighbouring slab, evaluated on the ruling itself
    auto sideSel = [&](const Piece& r, int slab) {
      Q lam = AlgReal::between(hOf(r.vS), hOf(r.vE));
      const MVertex& mv = M_.verts[r.vE];
      int below = 0;
      for (int arc : order[slab]) {
        if (P[arc].kind == 4) {  // a curve between this cone and another surface: is its point on this ruling nearer to the apex than t = lam?
          const QArc& A = qarcs_[P[arc].conic]; const int side = qpairs_[A.pair].i == qi ? 0 : 1, o = side ? qpairs_[A.pair].i : qpairs_[A.pair].j;
          {  // a curve that runs into the apex along this very ruling lies below every point of it
            ConicKey kw = sv.at(r.vE).key, ka = P[arc].ka, kb = P[arc].kb;
            if ((P[arc].vS == apexV && keyEq(ka, kw)) || (P[arc].vE == apexV && keyEq(kb, kw))) { ++below; continue; }
            // ... and an arc that ends on this very ruling: its end vertex tells
            const int w0 = sv.at(r.vE).wall, ve = (P[arc].vS != apexV && sv.at(P[arc].vS).wall == w0) ? P[arc].vS : (P[arc].vE != apexV && sv.at(P[arc].vE).wall == w0) ? P[arc].vE : -1;
            if (ve >= 0) { const int c = sv.at(ve).h.cmp(lam); if (c == 0) internal("a curve ends in the interior of a ruling piece"); if (c < 0) ++below; continue; }
          }
          std::array<AlgReal, 3> Wp; const AlgReal& tV = hOf(r.vE);
          for (int k = 0; k < 3; ++k) Wp[k] = algDivide(mv.c[k].affine(Q(0) - co.v[k], Q(1)), tV).affine(co.v[k], lam);
          int sb = sheetBelow(qi, o, A.sheet[side], Wp);  // in h = 1/t
          if (sb == 0) internal("a curve passes through the interior of a ruling piece");
          if (sb > 0) ++below;
          continue;
        }
        // the plane of the arc meets the ruling through V at t = hP*t(V) / n.(V - apex)
        const Plane& pk = conicPlaneAt(arcs[arc].conic); const Q hP = pk.d - dot(pk.n, co.v);
        const int sqn = mv.lin(Q(0) - dot(pk.n, co.v), pk.n).sign();
        if (sqn == 0 || sqn != hP.sign()) internal("an arc of the neighbouring slab does not reach the ruling");
        const int sgn = mv.lin(lam * dot(pk.n, co.v) - hP * dot(co.v, a) / aa_, a * (hP / aa_) - pk.n * lam).sign() * sqn;
        if (sgn == 0) internal("an arc passes through the interior of a ruling piece");
        if (sgn < 0) ++below;
      }
      int n = (int)order[slab].size();
      return below == n ? 0 : gapSel[slab][below];
    };
    std::vector<int> rulL(P.size(), 0), rulR(P.size(), 0);
    for (size_t i = nCurve; i < P.size(); ++i) { int w = rulWall[i - nCurve]; rulL[i] = sideSel(P[i], (w - 1 + W) % W); rulR[i] = sideSel(P[i], w); }
    // rotation at a vertex, counter-clockwise seen from outside: right-going arcs bottom to top, ruling up, left-going arcs top to bottom, ruling down
    std::map<int, std::vector<End>> rot;
    for (auto& [v, x] : sv) {
      int w = x.wall, wl = (w - 1 + W) % W; auto& R = rot[v];
      for (int p : order[w]) if (P[p].vS == v) R.push_back({p, false});
      for (size_t i = nCurve; i < P.size(); ++i) if (P[i].vS == v) R.push_back({(int)i, false});
      for (size_t j = order[wl].size(); j-- > 0;) { int p = order[wl][j]; if (P[p].vE == v) R.push_back({p, true}); }
      for (size_t i = nCurve; i < P.size(); ++i) if (P[i].vE == v) R.push_back({(int)i, true});
    }
    // ... and at the apex, against the sense of increasing angle. At the ruling of wall w: the curves of the slab after it
    // that leave the apex along that ruling, the ruling itself, the curves of the slab before it that arrive along it
    for (int w = W - 1; w >= 0; --w) {
      int cnt = 0;
      for (int p : order[w]) { ConicKey ka = P[p].ka; if (P[p].kind == 4 && P[p].vS == apexV && keyEq(ka, wk[w])) { rot[apexV].push_back({p, false}); ++cnt; } }
      if (cnt > 1) throw BoolError("unsupported", "two curves that leave the apex of a cone along one ruling");
      for (size_t i = nCurve; i < P.size(); ++i) if (rulWall[i - nCurve] == w && P[i].vS == apexV) rot[apexV].push_back({(int)i, false});
      cnt = 0;
      for (int p : order[(w - 1 + W) % W]) { ConicKey kb = P[p].kb; if (P[p].kind == 4 && P[p].vE == apexV && keyEq(kb, wk[w])) { rot[apexV].push_back({p, true}); ++cnt; } }
      if (cnt > 1) throw BoolError("unsupported", "two curves that leave the apex of a cone along one ruling");
    }
    for (int sg : {1, -1}) {  // +1: faces whose normal points away from the axis, -1: towards it
      std::vector<int> dir(P.size(), 0); bool any = false;  // seen from outside: +1 = increasing angle (arcs) / upwards (rulings)
      for (size_t i = 0; i < nCurve; ++i) { bool ab = P[i].above == sg, bl = P[i].below == sg; if (P[i].seen && ab != bl) { dir[i] = ab ? 1 : -1; any = true; } }
      for (size_t i = nCurve; i < P.size(); ++i) { bool l = rulL[i] == sg, r = rulR[i] == sg; if (l != r) { dir[i] = l ? 1 : -1; any = true; } }
      if (!any) continue;
      std::vector<int> loopOf;
      auto loops = trace(P, dir, rot, false, loopOf, [&](int p, int d) {
        const Piece& pc = P[p]; HalfEdge h;
        h.from = d > 0 ? pc.vS : pc.vE; h.to = d > 0 ? pc.vE : pc.vS;
        if (pc.kind == 1) { h.kind = EKind::Arc; h.conic = pc.conic; h.ka = pc.ka; h.kb = pc.kb; h.rev = (d > 0) != (sense[p] > 0); }
        else if (pc.kind == 4) { h.kind = EKind::Quartic; h.conic = qarcs_[pc.conic].pair; h.mid = qarcs_[pc.conic].mid; }
        else { h.kind = EKind::Line; h.hasCarrier = false; h.ray = true; h.lp = co.v; h.ld = a; }
        return h;
      });
      // loops that bound the same cell: joined across the selected gaps (a cell that reaches the apex has no curve below it there)
      const int L = (int)loops.size();
      std::vector<int> uf(L + W);
      for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
      for (int w = 0; w < W; ++w) {
        const auto& gs = gapSel[w]; const int n = (int)gs.size();
        for (int j = 0; j < n; ++j) {
          if (gs[j] != sg || (j > 0 && gs[j - 1] == sg)) continue;
          int j1 = j; while (j1 + 1 < n && gs[j1 + 1] == sg) ++j1;
          int lb = j == 0 ? L + w : loopOf[order[w][j - 1]], lt = loopOf[order[w][j1]];
          if (lb < 0 || lt < 0) internal("selected cell on the cone without boundary");
          unite(uf, lb, lt);
        }
      }
      std::map<int, std::vector<int>> groups;
      for (int j = 0; j < L; ++j) groups[findRoot(uf, j)].push_back(j);
      for (auto& [root, js] : groups) {
        MFace f; f.planar = false; f.cone = qi - KJ_; f.outward = sg > 0;
        for (int j : js) {
          std::vector<HalfEdge> Lp = loops[j];
          if (!f.outward) { std::reverse(Lp.begin(), Lp.end()); for (auto& e : Lp) e = reversedEdge(e); }  // the normal points to the axis
          f.loops.push_back(std::move(Lp));
        }
        M_.faces.push_back(std::move(f));
      }
    }
  }

  // ---------------------------------------------------------------- one sphere
  // The sphere is swept along its axis: walls are circles of latitude at the heights of the vertices, and in the
  // slab between two walls every curve piece crosses a rational circle of latitude exactly once. The seam cuts that
  // cyclic order open, so the pieces of a slab form a sequence that starts at the seam.
  void sphere(int j) {
    const int qi = K_ + j; const Sphere& S = sphs_[j]; const SphSweep& sw = sweep_[j];
    if (sig_[0][qi].empty() && sig_[1][qi].empty()) return;  // no face on this sphere can appear in the result
    where() = " (sphere arrangement)";
    struct SArc { int conic; ConicKey ka, kb; int va, vb; };
    std::vector<SArc> arcs; std::vector<std::vector<int>> arcsOf(planes_.size());
    for (size_t p = 0; p < planes_.size(); ++p) {
      const int cid = conicAlias_[p * Q_ + qi]; auto& cv = conicCV_[cid];
      for (size_t i = 0; i < cv.size(); ++i) { arcsOf[p].push_back((int)arcs.size()); arcs.push_back(SArc{cid, cv[i].key, cv[(i + 1) % cv.size()].key, cv[i].vid, cv[(i + 1) % cv.size()].vid}); }
    }
    struct SV { AlgReal h; int wall = -1; bool seam = false; };
    std::map<int, SV> sv;
    auto reg = [&](int v) {
      if (sv.count(v)) return;
      const MVertex& mv = M_.verts[v]; SV x; x.h = mv.lin(Q(0) - dot(S.c, sw.ax), sw.ax);
      x.seam = mv.lin(Q(0) - dot(S.c, sw.mN), sw.mN).sign() == 0 && mv.lin(Q(0) - dot(S.c, sw.sd), sw.sd).sign() > 0;
      sv.emplace(v, std::move(x));
    };
    for (auto& c : arcs) { reg(c.va); reg(c.vb); }
    for (int qa : qarcsOf_[qi]) { reg(qarcs_[qa].va); reg(qarcs_[qa].vb); }
    auto poles = AlgReal::roots(Poly({Q(0) - S.r2 * sw.axax, Q(0), Q(1)}));  // heights of the two poles
    std::vector<AlgReal> ev;
    ev.push_back(poles.front());
    for (auto& [v, x] : sv) ev.push_back(x.h);
    ev.push_back(poles.back());
    std::sort(ev.begin(), ev.end(), [](AlgReal& x, AlgReal& y) { return AlgReal::cmp(x, y) < 0; });
    { std::vector<AlgReal> u; for (auto& x : ev) if (u.empty() || AlgReal::cmp(u.back(), x) != 0) u.push_back(x); ev = std::move(u); }
    const int ns = (int)ev.size() - 1;
    for (auto& [v, x] : sv) {
      int lo = 0, hi = ns;
      while (lo < hi) { int mid = (lo + hi) / 2; if (AlgReal::cmp(ev[mid], x.h) < 0) lo = mid + 1; else hi = mid; }
      x.wall = lo;  // 0 and ns: a vertex at a pole (a circle through the poles)
    }

    std::vector<Piece> P;  // "S" = lower end, "E" = upper end; below / above = the cells to the west / east
    for (auto& c : arcs) {
      Piece pc; pc.kind = 1; pc.conic = c.conic; pc.ka = c.ka; pc.kb = c.kb; pc.vA = c.va; pc.vB = c.vb;
      int wa = sv.at(c.va).wall, wb = sv.at(c.vb).wall;
      if (wa == wb) internal("arc on a sphere is not monotone");
      pc.vS = wa < wb ? c.va : c.vb; pc.vE = wa < wb ? c.vb : c.va;
      P.push_back(std::move(pc));
    }
    const size_t nArc = P.size();
    for (int qa : qarcsOf_[qi]) {  // arcs of the curves in which cylinders cross this sphere (described on the cylinder)
      const QArc& A = qarcs_[qa]; Piece pc; pc.kind = 4; pc.conic = qa; pc.ka = A.ka[0]; pc.kb = A.kb[0]; pc.lower = A.sheet[0] < 0; pc.vA = A.va; pc.vB = A.vb;
      int wa = sv.at(A.va).wall, wb = sv.at(A.vb).wall;
      if (wa == wb) internal("curve between a cylinder and a sphere is not monotone on the sphere");
      pc.vS = wa < wb ? A.va : A.vb; pc.vE = wa < wb ? A.vb : A.va;
      P.push_back(std::move(pc));
    }
    const size_t nCurve = P.size();
    std::vector<int> seamV;
    for (auto& [v, x] : sv) if (x.seam) seamV.push_back(v);
    std::sort(seamV.begin(), seamV.end(), [&](int x, int y) { return sv.at(x).wall < sv.at(y).wall; });
    for (size_t k = 0; k + 1 < seamV.size(); ++k) if (sv.at(seamV[k]).wall == sv.at(seamV[k + 1]).wall) internal("two seam vertices at one height");
    std::vector<int> seamPiece;
    for (size_t k = 0; k <= seamV.size(); ++k) {
      Piece pc; pc.kind = 3; pc.vS = k > 0 ? seamV[k - 1] : -1; pc.vE = k < seamV.size() ? seamV[k] : -1;
      seamPiece.push_back((int)P.size()); P.push_back(std::move(pc));
    }

    // slabs: order the pieces around a rational circle of latitude, classify the cells in between
    struct En { int piece; ConicKey key; };
    std::vector<std::vector<int>> order(ns), gapSel(ns); std::vector<std::pair<int, int>> where(P.size(), {-1, -1});
    for (int s = 0; s < ns; ++s) {
      Q hs = AlgReal::between(ev[s], ev[s + 1]);
      const Plane lat{sw.ax, dot(sw.ax, S.c) + hs}; Conic K = planeSphere(lat, S);
      if (K.type != ConicType::Circle) internal("circle of latitude outside the sphere");
      const Q uu = dot(K.u, K.u), ww = dot(K.w, K.w);
      auto sq = AlgReal::roots(Poly({Q(0) - K.alpha, Q(0), Q(1)}));
      AlgReal xmin = sq.front(), xmax = sq.back();
      std::vector<En> en;
      {
        size_t k = 0; while (k < seamV.size() && sv.at(seamV[k]).wall <= s) ++k;
        V3 sb = S.c + sw.ax * (hs / sw.axax);
        AlgReal r = AlgReal::roots(lineSpherePoly(S, sb, sw.sd)).back();
        en.push_back(En{seamPiece[k], makeKey(K, sb, sw.sd, r)});
      }
      for (size_t p = 0; p < planes_.size(); ++p) {
        if (arcsOf[p].empty()) continue;
        const V3& N = planes_[p].n; const Q& D = planes_[p].d; V3 dl = cross(N, sw.ax);
        Q nn = dot(N, N), nq = dot(N, sw.ax), qq = sw.axax, det = nn * qq - nq * nq;
        V3 lp = N * ((D * qq - lat.d * nq) / det) + sw.ax * ((lat.d * nn - D * nq) / det);
        for (AlgReal& r : AlgReal::roots(lineSpherePoly(S, lp, dl))) {
          ConicKey key2 = makeKey(conicAt(p * Q_ + qi), lp, dl, r); int pidx = -1;
          for (int ap : arcsOf[p]) if (keyBetween(P[ap].ka, key2, P[ap].kb)) { pidx = ap; break; }
          if (pidx < 0) internal("circle of latitude met a curve at a vertex");
          en.push_back(En{pidx, makeKey(K, lp, dl, r)});
        }
      }
      for (size_t pi = 0; pi < qpairs_.size(); ++pi) {  // the circle of latitude meets each crossing cylinder in up to four points
        if (qpairs_[pi].j != qi) continue;
        const int ci = qpairs_[pi].i; V3 O = S.c + sw.ax * (hs / sw.axax);
        for (const MVertex& mv : crossPts(ci, qi, O, K.u, K.w)) {
          const int sh = sheetOf(ci, qi, mv); ConicKey ks = surfKey(ci, mv); int pidx = -1;
          for (size_t i = nArc; i < nCurve && pidx < 0; ++i) if (qarcs_[P[i].conic].pair == (int)pi && sh != 0 && P[i].lower == (sh < 0) && keyBetween(P[i].ka, ks, P[i].kb)) pidx = (int)i;
          if (pidx < 0) internal("circle of latitude met a curve between a cylinder and the sphere at a vertex");
          en.push_back(En{pidx, makeKey(K, mv)});
        }
      }
      std::sort(en.begin() + 1, en.end(), [](En& x, En& y) { return keyLess(x.key, y.key); });
      {  // start the cyclic order at the seam
        size_t cut = 1; while (cut < en.size() && keyLess(en[cut].key, en[0].key)) ++cut;
        std::rotate(en.begin() + 1, en.begin() + (long long)cut, en.end());
      }
      const int m = (int)en.size();
      std::vector<ConicKey> keys; for (auto& e : en) keys.push_back(e.key);
      for (int att = 0;; ++att) {
        if (att >= 40) throw BoolError("classify", "sphere samples stayed degenerate");
        std::vector<int> sel(m);
        try {
          for (int g = 0; g < m; ++g) {  // the cell after entry g
            const Piece& lo = P[en[g].piece]; const Piece& up = P[en[(g + 1) % m].piece];
#ifndef GEONEL_PARANOID
            if (lo.seen) { sel[g] = lo.above; continue; }
            if (up.seen) { sel[g] = up.below; continue; }
#endif
            KeyRange kr = sampleBounds(keys, (size_t)g, xmin, xmax);
            Q xi = sampleIn(kr.lo, kr.hi, att);
            AlgReal eta = AlgReal::roots(Poly({Q(0) - K.beta * (Q(1) - xi * xi / K.alpha), Q(0), Q(1)}))[kr.quad < 2 ? 1 : 0];
            sel[g] = classifySphere(j, K.center + K.u * (xi / uu), K.w * (Q(1) / ww), eta);
          }
        } catch (const Degenerate&) { continue; }
        if (sel[m - 1] != sel[0]) internal("the two sides of the seam are classified differently");
        for (int g = 0; g < m; ++g) {
          Piece& pc = P[en[g].piece]; int bl = sel[(g - 1 + m) % m], ab = sel[g];
          if (pc.seen && (pc.below != bl || pc.above != ab)) internal("cell classification is not constant along a curve piece on the sphere");
          pc.seen = true; pc.below = bl; pc.above = ab;
          where[en[g].piece] = {s, g}; order[s].push_back(en[g].piece);
        }
        gapSel[s] = std::move(sel);
        break;
      }
    }

    // connected sets of cells with the same answer: the cell after entry g of slab s has the number off[s] + g
    std::vector<int> off(ns + 1, 0);
    for (int s = 0; s < ns; ++s) off[s + 1] = off[s] + (int)order[s].size();
    std::vector<int> cuf(off[ns]);
    for (size_t i = 0; i < cuf.size(); ++i) cuf[i] = (int)i;
    for (int s = 0; s < ns; ++s) {  // a curve piece with the same answer on both sides (the seam always) does not separate anything
      const int m = (int)order[s].size();
      for (int g = 0; g < m; ++g) if (gapSel[s][(g - 1 + m) % m] == gapSel[s][g]) unite(cuf, off[s] + (g - 1 + m) % m, off[s] + g);
    }
    for (int w = 1; w < ns; ++w) {
      // what lies on the wall, going round: pieces that pass through it, and vertices (the pieces ending there form one item)
      auto items = [&](int s, bool lower) {
        const auto& od = order[s]; const int m = (int)od.size(); std::vector<long long> tag(m);
        for (int i = 0; i < m; ++i) { const Piece& pc = P[od[i]]; int v = lower ? pc.vE : pc.vS; tag[i] = v >= 0 && sv.at(v).wall == w ? (long long)v : -(long long)od[i] - 1; }
        int st = 0;
        for (int i = 0; i < m; ++i) if (tag[i] != tag[(i - 1 + m) % m]) { st = i; break; }
        std::vector<std::pair<long long, int>> out;  // tag, the cell after the item
        for (int k = 0; k < m; ++k) { int i = (st + k) % m; if (!out.empty() && out.back().first == tag[i]) out.back().second = i; else out.push_back({tag[i], i}); }
        return out;
      };
      auto Lw = items(w - 1, true), Uw = items(w, false);
      std::map<long long, int> posU;
      for (size_t i = 0; i < Uw.size(); ++i) posU[Uw[i].first] = (int)i;
      const int nl = (int)Lw.size(), nu = (int)Uw.size(); int i0 = -1;
      for (int i = 0; i < nl && i0 < 0; ++i) if (posU.count(Lw[i].first)) i0 = i;
      if (i0 < 0) internal("nothing in common across a wall of the sphere");
      int i = i0, jj = posU[Lw[i0].first], guard = 0;
      do {  // between two consecutive common items, all cells that touch the wall are one cell
        if (++guard > nl + nu + 2) internal("walls of the sphere do not match");
        const int first = off[w - 1] + Lw[i].second;
        unite(cuf, first, off[w] + Uw[jj].second);
        int i2 = (i + 1) % nl;
        while (!posU.count(Lw[i2].first)) { unite(cuf, first, off[w - 1] + Lw[i2].second); i2 = (i2 + 1) % nl; }
        const int jEnd = posU[Lw[i2].first];
        for (int j2 = (jj + 1) % nu; j2 != jEnd; j2 = (j2 + 1) % nu) {
          bool common = false;
          for (auto& x : Lw) if (x.first == Uw[j2].first) common = true;
          if (common) internal("walls of the sphere do not match");
          unite(cuf, first, off[w] + Uw[j2].second);
        }
        i = i2; jj = jEnd;
      } while (i != i0);
    }
    std::map<int, int> compSel;
    for (int s = 0; s < ns; ++s)
      for (size_t g = 0; g < order[s].size(); ++g) {
        int r = findRoot(cuf, off[s] + (int)g); auto it = compSel.find(r);
        if (it == compSel.end()) compSel.emplace(r, gapSel[s][g]);
        else if (it->second != gapSel[s][g]) internal("one cell of the sphere is classified in two ways");
      }

    // rotation at a vertex, counter-clockwise seen from outside: pieces going up from east to west, then pieces going down from west to east
    std::map<int, std::vector<End>> rot;
    for (auto& [v, x] : sv) {
      const int w = x.wall; auto& R = rot[v]; int ups = 0;
      if (w < ns) { const auto& od = order[w]; for (size_t i = od.size(); i-- > 1;) if (P[od[i]].vS == v) { R.push_back({od[i], false}); ++ups; } }
      if (w > 0) { const auto& od = order[w - 1]; for (size_t i = 1; i < od.size(); ++i) if (P[od[i]].vE == v) R.push_back({od[i], true}); }
      if (x.seam && (ups != 1 || R.size() != 2)) throw Reseed{};  // the seam passes through a vertex of the arrangement: choose another seam
    }
    for (int sg : {1, -1}) {  // +1: faces whose normal points away from the centre, -1: towards it
      std::vector<int> dir(P.size(), 0); bool any = false;  // +1 = upwards; the face is on the left (west) of an upward piece
      for (size_t i = 0; i < nCurve; ++i) { bool l = P[i].below == sg, r = P[i].above == sg; if (P[i].seen && l != r) { dir[i] = l ? 1 : -1; any = true; } }
      std::vector<std::vector<HalfEdge>> loops; std::vector<int> loopOf(P.size(), -1);
      if (any)
        loops = trace(P, dir, rot, false, loopOf, [&](int p, int d) {
          const Piece& pc = P[p]; HalfEdge h;
          h.from = d > 0 ? pc.vS : pc.vE; h.to = d > 0 ? pc.vE : pc.vS;
          if (pc.kind == 4) { h.kind = EKind::Quartic; h.conic = qarcs_[pc.conic].pair; h.mid = qarcs_[pc.conic].mid; return h; }
          h.kind = EKind::Arc; h.conic = pc.conic; h.ka = pc.ka; h.kb = pc.kb; h.rev = (d > 0) != (pc.vS == pc.vA);
          return h;
        });
      std::map<int, std::vector<int>> faceLoops;  // connected set of cells -> its boundary loops
      for (auto& [r, sl] : compSel) if (sl == sg) faceLoops[r];
      std::vector<char> placed(loops.size(), 0);
      for (size_t pi = 0; pi < nCurve; ++pi) {
        int l = loopOf[pi];
        if (l < 0 || placed[l]) continue;
        placed[l] = 1;
        auto [s, g] = where[pi]; const int m = (int)order[s].size();
        int cell = off[s] + (dir[pi] > 0 ? (g - 1 + m) % m : g);
        auto it = faceLoops.find(findRoot(cuf, cell));
        if (it == faceLoops.end()) internal("boundary loop next to an unselected cell of the sphere");
        it->second.push_back(l);
      }
      for (auto& [r, ls] : faceLoops) {
        MFace f; f.planar = false; f.sph = j; f.outward = sg > 0;
        for (int l : ls) {
          std::vector<HalfEdge> L = loops[l];
          if (!f.outward) { std::reverse(L.begin(), L.end()); for (auto& e : L) e = reversedEdge(e); }  // the normal points to the centre
          f.loops.push_back(std::move(L));
        }
        M_.faces.push_back(std::move(f));
      }
    }
  }

  // ---------------------------------------------------------------- remove vertices that only split one curve in two
  // (Repeated until nothing changes: a vertex that one face knows and its neighbour does not - both are right, the
  // extra vertex only splits an arc - counts as a third edge at the next vertex of that curve, which can then go only
  // after the first one has gone.)
  void cleanup() {
    for (int pass = 0; pass < 16; ++pass) if (!cleanupPass()) break;
    compact();
  }
  bool cleanupPass() {
    bool merged = false;
    using Key = std::tuple<int, int, int, int>;
    struct Inc { std::set<Key> edges; bool allArc = true, allLine = true, allQ = true; int conic = -1, qpair = -1; HalfEdge first, second; Key firstKey; bool have = false, have2 = false; int par = -1; };  // (par: are the two straight edges on one line? worked out when asked)
    std::map<int, Inc> inc;
    // do two straight edges at vertex v lie on one line? (rulings of a cylinder carry its axis, rulings of a cone its apex)
    auto collinear = [&](const HalfEdge& p, const HalfEdge& q, int v) {
      if (!p.ray && !q.ray) return isZero(cross(p.ld, q.ld));
      const HalfEdge& r = p.ray ? p : q; const HalfEdge& o = p.ray ? q : p; const MVertex& mv = M_.verts[v];
      bool apex = true;
      for (int k = 0; k < 3; ++k) if (mv.c[k].cmp(r.lp[k]) != 0) apex = false;
      if (apex) return false;  // two rulings of a cone meet in its apex
      if (o.ray) return isZero(o.lp - r.lp);
      if (o.hasCarrier) return isZero(cross(r.lp - o.lp, o.ld));
      for (int k = 0; k < 3; ++k) {  // (v - apex) x axis = 0?
        V3 l(Q(0), Q(0), Q(0)); const int i = (k + 1) % 3, j = (k + 2) % 3; l[i] = o.ld[j]; l[j] = Q(0) - o.ld[i];
        if (mv.lin(Q(0) - dot(r.lp, l), l).sign() != 0) return false;
      }
      return true;
    };
    auto note = [&](int v, const HalfEdge& e) {
      Inc& x = inc[v];
      if (e.kind == EKind::Toric) { x.edges.insert(Key{4, e.conic, std::min(e.from, e.to), std::max(e.from, e.to)}); x.allLine = x.allArc = x.allQ = false; return; }  // (never removed)
      if (e.kind == EKind::Quartic) {
        x.edges.insert(Key{3, e.mid, std::min(e.from, e.to), std::max(e.from, e.to)}); x.allLine = false; x.allArc = false;
        if (x.qpair >= 0 && x.qpair != e.conic) x.allQ = false;
        x.qpair = e.conic;
      } else if (e.kind == EKind::Arc) {
        x.edges.insert(Key{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to}); x.allLine = false; x.allQ = false;
        if (x.conic >= 0 && x.conic != e.conic) x.allArc = false;
        x.conic = e.conic;
      } else {
        const Key k{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)};
        x.edges.insert(k); x.allArc = false; x.allQ = false;
        if (!x.have) { x.first = e; x.firstKey = k; x.have = true; } else if (!x.have2 && k != x.firstKey) { x.second = e; x.have2 = true; }
      }
    };
    for (auto& f : M_.faces) for (auto& l : f.loops) for (auto& e : l) if (e.kind != EKind::Closed) { note(e.from, e); note(e.to, e); }
    // on a curve between two cylinders a vertex may go only if it is not a fold of either (the joined arc must stay monotone on both)
    // Nor in the apex of a cone of the pair when the curve arrives there along two different rulings: the rulings do not
    // continue through the apex, so the joined arc could not be followed. (A cusp in the apex - one ruling, the curve
    // comes and goes along it - is followed through.)
    auto noFold = [&](int v, int pair) {
      const QPair& qp = qpairs_[pair];
      for (int c : {qp.i, qp.j}) if (isCone(c) && isApex(c, M_.verts[v])) { const int o = c == qp.i ? qp.j : qp.i; if (hform(c, o).A.sign() != 0 || breaks(c, o).zb.size() != 1) return false; }
      return sheetOf(qp.i, qp.j, M_.verts[v]) != 0 && sheetOf(qp.j, qp.i, M_.verts[v]) != 0;
    };
    std::set<int> keep;
#ifdef GEN_DEBUG
    if (std::getenv("DBGK")) for (auto& [v, x] : inc) if (x.edges.size() <= 3) { std::fprintf(stderr, "cleanup v%d (%.4f %.4f %.4f): %zu edges allArc=%d allLine=%d par=%d allQ=%d:", v, M_.verts[v].p[0], M_.verts[v].p[1], M_.verts[v].p[2], x.edges.size(), x.allArc, x.allLine, x.par, x.allQ); for (auto& k : x.edges) std::fprintf(stderr, " (%d,%d,%d,%d)", std::get<0>(k), std::get<1>(k), std::get<2>(k), std::get<3>(k)); std::fprintf(stderr, "\n"); }
#endif
    // (two straight edges: only a vertex with exactly two edges is ever asked, so the exact test is made for those alone)
    auto parallel = [&](int v, Inc& x) { if (x.par < 0) x.par = !x.have2 || collinear(x.first, x.second, v) ? 1 : 0; return x.par == 1; };
    auto removable = [&](int v) { const auto it = inc.find(v); if (it == inc.end()) return false; Inc& x = it->second; return !keep.count(v) && x.edges.size() == 2 && (x.allArc || (x.allLine && parallel(v, x)) || (x.allQ && noFold(v, x.qpair))); };
    std::map<std::tuple<int, int, int, int>, std::set<int>> qcand;  // per joined arc of a curve of two surfaces (curve, ends, inner point): every point known inside it
    auto qkey = [](const HalfEdge& e) { return std::make_tuple(e.conic, std::min(e.from, e.to), std::max(e.from, e.to), e.mid); };
    // an arc of such a curve needs two different end points: where a closed run of arcs could lose all its vertices
    // (or all but one), the vertices with the smallest numbers stay - the same ones in every face along the curve
    for (auto& f : M_.faces)
      for (auto& l : f.loops) {
        const size_t n = l.size(); std::vector<size_t> fixed;
        bool allQ = true;
        for (auto& e : l) allQ = allQ && e.kind == EKind::Quartic && e.conic == l[0].conic;
        int nfix0 = 0; for (auto& e : l) nfix0 += !removable(e.from);
        if (!allQ || nfix0 > 0) {
          // runs of arcs of one curve that start and end at the same vertex (the curve may pass through a vertex twice)
          for (size_t i = 0; i < n; ++i) {
            if (l[i].kind != EKind::Quartic) continue;
            const HalfEdge& pe = l[(i + n - 1) % n];
            if (pe.kind == EKind::Quartic && pe.conic == l[i].conic && removable(l[i].from)) continue;  // not the start of a run
            size_t k = i; std::vector<int> inner;
            while (l[(k + 1) % n].kind == EKind::Quartic && l[(k + 1) % n].conic == l[i].conic && removable(l[k].to) && (k + 1) % n != i) { inner.push_back(l[k].to); k = (k + 1) % n; }
            if (l[k].to == l[i].from && !inner.empty()) keep.insert(*std::min_element(inner.begin(), inner.end()));
          }
          continue;
        }
        std::vector<int> rem; int nfix = 0;
        for (auto& e : l) { if (removable(e.from)) rem.push_back(e.from); else ++nfix; }
        std::sort(rem.begin(), rem.end());
        for (int k = 0; k + nfix < 2 && k < (int)rem.size(); ++k) keep.insert(rem[k]);
      }
    for (auto& f : M_.faces)
      for (auto& l : f.loops) {
        for (bool changed = true; changed && l.size() > 1;) {
          changed = false;
          for (size_t i = 0; i < l.size(); ++i) {
            HalfEdge& e1 = l[i]; HalfEdge& e2 = l[(i + 1) % l.size()];
            if (e1.kind == EKind::Closed || e1.kind != e2.kind || e1.to != e2.from || !removable(e1.to)) continue;
            if (e1.kind == EKind::Arc) { if (e1.rev) e1.ka = e2.ka; else e1.kb = e2.kb; }
            // the joined arc needs one inner point; both faces along it must pick the same: the smallest number among the candidates
            // (for now: all candidates are remembered, and the one farthest from the ends is taken below)
            if (e1.kind == EKind::Quartic) {
              if (e1.conic != e2.conic) continue;
              std::set<int> cs{e1.mid, e2.mid};  // (not the vertex in between: it may be a point where the curve does something special - the apex of a cone)
              for (const HalfEdge* e : {&e1, &e2}) { auto it = qcand.find(qkey(*e)); if (it != qcand.end()) cs.insert(it->second.begin(), it->second.end()); }
              e1.mid = std::min(e1.to, std::min(e1.mid, e2.mid)); e1.to = e2.to; qcand[qkey(e1)] = std::move(cs);
            }
            e1.to = e2.to;
            l.erase(l.begin() + (long long)((i + 1) % l.size()));
            changed = true; merged = true; break;
          }
        }
        if (l.size() == 1 && l[0].kind == EKind::Arc && l[0].from == l[0].to && removable(l[0].from)) { l[0].kind = EKind::Closed; l[0].from = l[0].to = -1; }
      }
    // The inner point of a joined arc tells the code that works in doubles - the volume, the display - which way round
    // the arc goes. The smallest number may be a point 1e-13 from an end (a cut next to a fold of the curve leaves such
    // pieces), and for an arc of half a turn the way round was then a guess: volume() came out wrong, and splitByPlane
    // refused its own correct result (found with real parts). Where the chosen point cannot be told from an end in
    // doubles, the inner point of one of the joined pieces that lies farthest from both ends takes its place: also a
    // point strictly inside the arc, and the same one from both faces (the same set, whatever the order of joining).
    if (!qcand.empty())
      for (auto& f : M_.faces) for (auto& l : f.loops) for (HalfEdge& e : l) {
        if (e.kind != EKind::Quartic) continue;
        auto it = qcand.find(qkey(e)); if (it == qcand.end()) continue;
        const double* A = M_.verts[e.from].p; const double* B = M_.verts[e.to].p;
        auto gap = [&](int v) { const double* P = M_.verts[v].p; double da = 0, db = 0; for (int c = 0; c < 3; ++c) { da += (P[c] - A[c]) * (P[c] - A[c]); db += (P[c] - B[c]) * (P[c] - B[c]); } return std::min(da, db); };
        int best = e.mid; double bd = -1;
        for (int v : it->second) { const double g = gap(v); if (g > bd) { bd = g; best = v; } }  // (in the order of the numbers: ties go to the smallest)
        if (gap(e.mid) < 1e-12 * bd) e.mid = best;  // (squares: closer to an end than a millionth of what is possible)
      }
    return merged;
  }
  // Keep only the vertices, conics and cylinders that the result uses (auxiliary planes and arrangement vertices go away).
  void compact() {
    std::vector<int> vmap(M_.verts.size(), -1), kmap(Q_, -1), qmap(M_.quartics.size(), -1);  // kmap: curved surfaces (cylinders, then spheres)
    std::map<int, int> cmap;  // the conics in use (in the order of their numbers)
    for (auto& f : M_.faces) {
      if (!f.planar && f.tor < 0 && f.patch < 0) kmap[f.cone >= 0 ? KJ_ + f.cone : f.sph >= 0 ? K_ + f.sph : f.cyl] = 0;
      for (auto& l : f.loops) for (auto& e : l) {
        if (e.kind == EKind::Toric) {
          if (M_.torics[e.conic].mid >= 0) vmap[M_.torics[e.conic].mid] = 0;
          for (const auto& r : M_.torics[e.conic].through) if (r.kind >= 1 && r.kind <= 3) kmap[r.kind == 1 ? r.idx : r.kind == 2 ? K_ + r.idx : KJ_ + r.idx] = 0;
        }
        else if (e.kind == EKind::Quartic) { qmap[e.conic] = 0; kmap[M_.quartics[e.conic][0]] = 0; kmap[M_.quartics[e.conic][1]] = 0; vmap[e.mid] = 0; }
        else if (e.kind != EKind::Line) { cmap[e.conic] = 0; kmap[(int)((e.conic) % Q_)] = 0; }
        if (e.kind != EKind::Closed) { vmap[e.from] = 0; vmap[e.to] = 0; }
      }
    }
    std::vector<MVertex> nv; std::vector<Conic> nc; std::vector<Plane> np; std::vector<int> ncc; std::vector<Cylinder> nk; std::vector<Sphere> ns; std::vector<Cone> nco;
    for (int i = 0; i < K_; ++i) if (kmap[i] == 0) { kmap[i] = (int)nk.size(); nk.push_back(M_.cyls[i]); }
    for (int i = K_; i < KJ_; ++i) if (kmap[i] == 0) { kmap[i] = (int)ns.size(); ns.push_back(M_.sphs[i - K_]); }
    for (int i = KJ_; i < Q_; ++i) if (kmap[i] == 0) { kmap[i] = (int)nco.size(); nco.push_back(M_.cones[i - KJ_]); }
    const int nCyl = (int)nk.size(), nSph = (int)ns.size();
    auto gmap = [&](int q) { return q < K_ ? kmap[q] : q < KJ_ ? nCyl + kmap[q] : nCyl + nSph + kmap[q]; };  // surface number in the result
    for (auto& [i, to] : cmap) { to = (int)nc.size(); nc.push_back(conicAt((size_t)i)); np.push_back(conicPlaneAt((size_t)i)); ncc.push_back(gmap(i % Q_)); }
    for (size_t i = 0; i < vmap.size(); ++i) if (vmap[i] == 0) { vmap[i] = (int)nv.size(); nv.push_back(std::move(M_.verts[i])); }
    std::vector<std::array<int, 2>> nq;
    for (size_t i = 0; i < qmap.size(); ++i) if (qmap[i] == 0) { qmap[i] = (int)nq.size(); const int q1 = M_.quartics[i][1]; nq.push_back({gmap(M_.quartics[i][0]), gmap(q1)}); }
    M_.quartics = std::move(nq);
    for (auto& f : M_.faces) {
      if (!f.planar && f.tor < 0 && f.patch < 0) { if (f.cone >= 0) f.cone = kmap[KJ_ + f.cone]; else if (f.sph >= 0) f.sph = kmap[K_ + f.sph]; else f.cyl = kmap[f.cyl]; }
      for (auto& l : f.loops) for (auto& e : l) {
        if (e.kind == EKind::Toric) {}
        else if (e.kind == EKind::Quartic) { e.conic = qmap[e.conic]; e.mid = vmap[e.mid]; }
        else if (e.kind != EKind::Line) e.conic = cmap[e.conic];
        if (e.kind != EKind::Closed) { e.from = vmap[e.from]; e.to = vmap[e.to]; }
      }
    }
    // arcs on tori and the tori themselves: only the ones in use
    std::vector<int> amap(M_.torics.size(), -1), tmap(M_.tori.size(), -1);
    for (auto& f : M_.faces) { if (f.tor >= 0) tmap[f.tor] = 0; for (auto& l : f.loops) for (auto& e : l) if (e.kind == EKind::Toric) amap[e.conic] = 0; }
    for (size_t i = 0; i < amap.size(); ++i) if (amap[i] == 0) { if (M_.torics[i].tor >= 0) tmap[M_.torics[i].tor] = 0; for (const auto& r : M_.torics[i].through) if (r.kind == 4) tmap[r.idx] = 0; }
    // (M5) the patches in use: those that carry a face, and those that an arc in use names
    std::vector<int> pmap(M_.patches.size(), -1);
    for (auto& f : M_.faces) if (f.patch >= 0) pmap[f.patch] = 0;
    for (size_t i = 0; i < amap.size(); ++i) if (amap[i] == 0) { for (const auto& r : M_.torics[i].through) if (r.kind == 6 || r.kind == 7) pmap[r.idx] = 0; for (const auto& o : M_.torics[i].onPatch) pmap[o.patch] = 0; }
    { std::vector<BezierPatch> npt; for (size_t i = 0; i < pmap.size(); ++i) if (pmap[i] == 0) { pmap[i] = (int)npt.size(); npt.push_back(M_.patches[i]); } M_.patches = std::move(npt); }
    { std::vector<Torus> nt; for (size_t i = 0; i < tmap.size(); ++i) if (tmap[i] == 0) { tmap[i] = (int)nt.size(); nt.push_back(M_.tori[i]); } M_.tori = std::move(nt); }
    { auto old = std::move(M_.torics); M_.torics.clear();
      for (size_t i = 0; i < amap.size(); ++i) if (amap[i] == 0) {
        amap[i] = (int)M_.torics.size(); auto ta = std::move(old[i]); if (ta.tor >= 0) ta.tor = tmap[ta.tor];
        for (auto& o : ta.onPatch) o.patch = pmap[o.patch];
        if (ta.mid >= 0) ta.mid = vmap[ta.mid];
        for (auto& r : ta.through) { if (r.kind >= 1 && r.kind <= 3) r.idx = kmap[r.kind == 1 ? r.idx : r.kind == 2 ? K_ + r.idx : KJ_ + r.idx]; else if (r.kind == 4) r.idx = tmap[r.idx]; else if (r.kind == 6 || r.kind == 7) r.idx = pmap[r.idx]; }
        M_.torics.push_back(std::move(ta));
      } }
    for (auto& f : M_.faces) { if (f.tor >= 0) f.tor = tmap[f.tor]; if (f.patch >= 0) f.patch = pmap[f.patch]; for (auto& l : f.loops) for (auto& e : l) if (e.kind == EKind::Toric) e.conic = amap[e.conic]; }
    { std::vector<MixedSolid::VertOnPatch> keep;
      for (auto& x : M_.onPatchVerts) if (x.vert >= 0 && x.vert < (int)vmap.size() && vmap[x.vert] >= 0 && x.patch >= 0 && x.patch < (int)pmap.size() && pmap[x.patch] >= 0) { x.vert = vmap[x.vert]; x.patch = pmap[x.patch]; keep.push_back(std::move(x)); }
      M_.onPatchVerts = std::move(keep); }
    vertIndex_.clear(); vertIndexed_ = 0;
    M_.verts = std::move(nv); M_.conics = std::move(nc); M_.conicPlane = std::move(np); M_.conicCyl = std::move(ncc); M_.cyls = std::move(nk); M_.sphs = std::move(ns); M_.cones = std::move(nco);
  }
};

}  // namespace detail

namespace detail {
// A curve between two crossing cylinders in double precision, along the rulings of cylinder ci (for the volume and the
// display mesh only): the sheet is the one that contains the vertex `mid`.
struct QuarticD {
  bool cone = false; double o[3], a[3], e1[3], e2[3], la = 1, rho = 1;  // the carrier's frame; e1, e2 with unit length; la = |a|; rho = radius of the circle of (u, v) in that scale
  double A, b[3], c[6]; int sheet = 1;  // the form of the other surface on the rulings, in the coordinates (rho cos th, rho sin th, h)
  static double dotd(const double* x, const double* y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; }
  // carrier ci (a cylinder or a cone) and the other surface oi, as surface numbers of the solid (cylinders, then spheres, then cones)
  QuarticD(const MixedSolid& m, int ci, int oi, int mid) {
    const int nc = (int)m.cyls.size(), ns = (int)m.sphs.size();
    RuledFrame fr = ci < nc ? ruledFrame(m.cyls.at(ci)) : ruledFrame(m.cones.at(ci - nc - ns));
    if (ci >= nc && ci < nc + ns) throw BoolError("internal", "a curve described on a sphere");
    Quadric t = oi < nc ? quadricOf(m.cyls.at(oi)) : oi < nc + ns ? quadricOf(m.sphs.at(oi - nc)) : quadricOf(m.cones.at(oi - nc - ns));
    HForm f = hformOn(fr, t); cone = fr.cone;
    const double l1 = std::sqrt(fr.gu.toDouble()), l2 = std::sqrt(fr.gv.toDouble()); la = std::sqrt(fr.aa.toDouble()); rho = std::sqrt(fr.K.toDouble());
    for (int k = 0; k < 3; ++k) { o[k] = fr.o[k].toDouble(); a[k] = fr.a[k].toDouble(); e1[k] = fr.e1[k].toDouble() / l1; e2[k] = fr.e2[k].toDouble() / l2; }
    // u e1 + v e2 (exact frame) = U e1^ + V e2^ with U = u l1, V = v l2
    A = f.A.toDouble(); b[0] = f.b[0].toDouble(); b[1] = f.b[1].toDouble() / l1; b[2] = f.b[2].toDouble() / l2;
    c[0] = f.c[0].toDouble() / (l1 * l1); c[1] = f.c[1].toDouble() / (l1 * l2); c[2] = f.c[2].toDouble() / (l2 * l2); c[3] = f.c[3].toDouble() / l1; c[4] = f.c[4].toDouble() / l2; c[5] = f.c[5].toDouble();
    const double* pm = m.verts.at(mid).p; double Bq, Cq; quad(angle(pm), Bq, Cq);
    sheet = A == 0 || (A * hOf(pm) + Bq) * A > 0 ? 1 : -1;
  }
  double angle(const double* x) const { double v[3] = {x[0] - o[0], x[1] - o[1], x[2] - o[2]}; return std::atan2(dotd(v, e2), dotd(v, e1)); }
  double hOf(const double* x) const { double v[3] = {x[0] - o[0], x[1] - o[1], x[2] - o[2]}, t = dotd(v, a) / (la * la); return cone ? 1 / t : t; }
  void quad(double th, double& B, double& C) const {  // A h^2 + 2 B h + C = 0 on the ruling at angle th
    const double U = rho * std::cos(th), V = rho * std::sin(th);
    B = b[0] + b[1] * U + b[2] * V; C = c[0] * U * U + c[1] * U * V + c[2] * V * V + c[3] * U + c[4] * V + c[5];
  }
  double hAt(double th) const {
    double B, C; quad(th, B, C);
    if (A != 0) return (-B + sheet * (A > 0 ? 1 : -1) * std::sqrt(std::max(0.0, B * B - A * C))) / A;
    if (std::fabs(B) > 1e-9 * (std::fabs(b[0]) + rho * (std::fabs(b[1]) + std::fabs(b[2])))) return -C / (2 * B);
    // b = 0 on this ruling: the curve runs into the apex (or to infinity) - or, on a line that the two surfaces share, c = 0 as well and the quotient has a limit
    double B1, C1, B2, C2; quad(th + 1e-5, B1, C1); quad(th - 1e-5, B2, C2);
    const double h1 = -C1 / (2 * B1), h2 = -C2 / (2 * B2);
    if (std::isfinite(h1) && std::isfinite(h2) && std::fabs(h1 - h2) <= 1e-2 * (1 + std::fabs(h1) + std::fabs(h2))) return 0.5 * (h1 + h2);
    return std::numeric_limits<double>::infinity();
  }
  double height(double th) const { return hAt(th) * la; }  // cylinders: the length along the axis from the base point
  void point(double th, double* x) const {
    const double h = hAt(th), U = rho * std::cos(th), V = rho * std::sin(th);
    for (int k = 0; k < 3; ++k) x[k] = cone ? (std::isfinite(h) ? o[k] + (a[k] + U * e1[k] + V * e2[k]) / h : o[k]) : o[k] + U * e1[k] + V * e2[k] + h * a[k];
  }
  // A box that holds the arc over the angles [t0, t1] for sure (interval arithmetic on the same formulas, widened for
  // rounding); false when the formulas give no bound there (a ruling on which the curve runs to infinity or into the apex).
  bool boxOver(double t0, double t1, double* lo, double* hi) const {
    struct I { double l, h; };
    auto wide = [](I x) { const double d = 1e-12 * (1 + std::fabs(x.l) + std::fabs(x.h)); return I{x.l - d, x.h + d}; };
    auto add = [&](I x, I y) { return wide(I{x.l + y.l, x.h + y.h}); };
    auto mul = [&](I x, I y) { const double p[4] = {x.l * y.l, x.l * y.h, x.h * y.l, x.h * y.h}; return wide(I{std::min(std::min(p[0], p[1]), std::min(p[2], p[3])), std::max(std::max(p[0], p[1]), std::max(p[2], p[3]))}); };
    auto sc = [&](double k, I x) { return k >= 0 ? wide(I{k * x.l, k * x.h}) : wide(I{k * x.h, k * x.l}); };
    auto inv = [&](I x, I& r) { if (!(x.l > 0 || x.h < 0)) return false; r = wide(I{1 / x.h, 1 / x.l}); return true; };
    if (t1 < t0) std::swap(t0, t1);
    const double PI = std::acos(-1.0);
    auto trig = [&](double shift) {  // cos(t - shift) over [t0, t1]
      I r{std::min(std::cos(t0 - shift), std::cos(t1 - shift)), std::max(std::cos(t0 - shift), std::cos(t1 - shift))};
      const double k0 = std::ceil((t0 - shift) / PI), k1 = std::floor((t1 - shift) / PI);
      for (double k = k0; k <= k1; ++k) { if (std::fmod(std::fabs(k), 2.0) == 0) r.h = 1; else r.l = -1; }
      return wide(I{std::max(-1.0, r.l - 1e-12), std::min(1.0, r.h + 1e-12)});
    };
    const I U = sc(rho, trig(0)), V = sc(rho, trig(PI / 2));
    const I B = add(I{b[0], b[0]}, add(sc(b[1], U), sc(b[2], V)));
    const I C = add(add(add(sc(c[0], mul(U, U)), sc(c[1], mul(U, V))), add(sc(c[2], mul(V, V)), sc(c[3], U))), add(sc(c[4], V), I{c[5], c[5]}));
    I h;
    if (A != 0) {
      I d = add(mul(B, B), sc(-A, C)); if (d.h < 0) d.h = 0;
      const I rt = wide(I{std::sqrt(std::max(0.0, d.l)), std::sqrt(d.h)});
      h = sc(1 / A, add(sc(-1, B), sc(sheet * (A > 0 ? 1 : -1), rt)));
    } else { I ib; if (!inv(sc(2, B), ib)) return false; h = mul(sc(-1, C), ib); }
    for (int k = 0; k < 3; ++k) {
      I x;
      if (!cone) x = add(I{o[k], o[k]}, add(add(sc(e1[k], U), sc(e2[k], V)), sc(a[k], h)));
      else { I ih; if (!inv(h, ih)) return false; x = add(I{o[k], o[k]}, mul(add(I{a[k], a[k]}, add(sc(e1[k], U), sc(e2[k], V))), ih)); }
      if (!std::isfinite(x.l) || !std::isfinite(x.h)) return false;
      lo[k] = x.l; hi[k] = x.h;
    }
    return true;
  }
  bool atApex(const double* x) const { double v[3] = {x[0] - o[0], x[1] - o[1], x[2] - o[2]}; return cone && dotd(v, v) < 1e-24 * (1 + dotd(o, o)); }
  // the signed range of angles of the arc from -> to that passes through mid. An end in the apex of the cone (a form
  // without a square term) has no angle of its own: it is the angle with b = 0 that the arc reaches first beyond mid.
  void range(const double* from, const double* to, const double* mid, double& th0, double& dth) const {
    const double PI = std::acos(-1.0), TAU = 2 * PI;
    auto wrap = [&](double x) { x = std::fmod(x, TAU); if (x <= -PI) x += TAU; if (x > PI) x -= TAU; return x; };
    const bool fa = atApex(from), ta = atApex(to);
    if (fa || ta) {
      const double tq = angle(fa ? to : from), tm = angle(mid);
      const double base = std::atan2(b[2], b[1]), off = std::acos(std::max(-1.0, std::min(1.0, -b[0] / (rho * std::hypot(b[1], b[2])))));
      auto fwd = [&](double x, int dir) { double d = std::fmod(dir * (x - tq), TAU); if (d < 0) d += TAU; return d; };  // how far from tq, going in that sense
      double dir = 1, span = 0;
      for (int dd : {1, -1}) {  // the sense in which mid comes before the first angle with b = 0
        const double first = std::min(fwd(base + off, dd), fwd(base - off, dd));
        if (fwd(tm, dd) < first) { dir = dd; span = first; }
      }
      (void)wrap;
      if (fa) { th0 = tq + dir * span; dth = -dir * span; } else { th0 = tq; dth = dir * span; }
      return;
    }
    th0 = angle(from);
    // (an arc whose two ends coincide in doubles and whose inner point lies with them: a sliver, not a whole turn - a
    // cut 1e-19 beside a vertex leaves such arcs, and taken for whole turns they made volume() wrong by far more than the solid)
    { const double dtw = wrap(angle(to) - th0), dmw = wrap(angle(mid) - th0); if (std::fabs(dtw) < 1e-9 && std::fabs(dmw) < 1e-6) { dth = dtw; return; }
      // (the inner point coincides in doubles with one END only: it no longer says which way round the arc goes. The
      // shorter way is taken - these arcs are pieces of one branch between neighbouring vertices. A guess in a number
      // that is only a check: where it is wrong, volume() disagrees with the mesh and the identities, and callers refuse.)
      if (std::fabs(dmw) < 1e-9 || std::fabs(wrap(dmw - dtw)) < 1e-9) { dth = dtw; return; } }
    double dm = std::fmod(angle(mid) - th0, TAU), dt = std::fmod(angle(to) - th0, TAU);
    if (dm < 0) dm += TAU;
    if (dt <= 0) dt += TAU;
    dth = dm < dt ? dt : dt - TAU;
  }
};
}  // namespace detail

// Volume by the divergence theorem. The topology is exact; this number is
// evaluated in double precision (arc terms in closed form, cylinder terms by
// Simpson quadrature) and serves for verification.
namespace detail {
// The sample points of a named arc, for an integral along it. The integrals are sums over the chords at two step
// sizes, extrapolated: that is only as good as the chords follow the curve, at even steps. An arc sampled evenly in a
// chart in which the curve runs steeply has chords of very different lengths and a tight bend followed by a few of
// them. Such an arc - chords differing by more than a factor 3, or turning by more than 0.03 from one to the next - is
// sampled again here, at equal distances along the curve itself: points brought onto the two surfaces through the arc
// (planes, cylinders, spheres, cones, tori: their equations in doubles). Arcs on NURBS patches, arcs on one surface
// only (seams) and arcs that are followed well are returned as they are.
// (Found by tools/fuzz/fuzz_patch, 2026-12-01: a torus and a ball, volume off by 3.7e-4 while the solid itself was right.)
inline std::vector<std::array<double, 3>> arcPointsForIntegration(const MixedSolid& m, const MixedSolid::ToricArc& arc) {
  std::vector<std::array<double, 3>> P = arc.pts;
  if (!arc.onPatch.empty() || P.size() < 3) return P;
  auto dotd = [](const double* x, const double* y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; };
  auto crossd = [](const double* x, const double* y, double* r) { r[0] = x[1] * y[2] - x[2] * y[1]; r[1] = x[2] * y[0] - x[0] * y[2]; r[2] = x[0] * y[1] - x[1] * y[0]; };
  struct Eq { int kind; double c[3], a[3], k1, k2; };  // the surface: f(X) and its gradient
  std::vector<Eq> eqs;
  for (const MixedSolid::SurfRef& r : arc.through) {
    Eq q; q.kind = r.kind; q.k1 = q.k2 = 0; for (int k = 0; k < 3; ++k) q.c[k] = q.a[k] = 0;
    if (r.kind == 0) { for (int k = 0; k < 3; ++k) q.a[k] = r.pl.n[k].toDouble(); q.k1 = r.pl.d.toDouble(); }
    else if (r.kind == 1 && r.idx >= 0 && r.idx < (int)m.cyls.size()) { const Cylinder& c = m.cyls[(size_t)r.idx]; for (int k = 0; k < 3; ++k) { q.c[k] = c.c[k].toDouble(); q.a[k] = c.a[k].toDouble(); } q.k1 = c.r2.toDouble(); }
    else if (r.kind == 2 && r.idx >= 0 && r.idx < (int)m.sphs.size()) { const Sphere& c = m.sphs[(size_t)r.idx]; for (int k = 0; k < 3; ++k) q.c[k] = c.c[k].toDouble(); q.k1 = c.r2.toDouble(); }
    else if (r.kind == 3 && r.idx >= 0 && r.idx < (int)m.cones.size()) { const Cone& c = m.cones[(size_t)r.idx]; for (int k = 0; k < 3; ++k) { q.c[k] = c.v[k].toDouble(); q.a[k] = c.a[k].toDouble(); } q.k1 = c.k.toDouble(); }
    else if (r.kind == 4 && r.idx >= 0 && r.idx < (int)m.tori.size()) { const Torus& c = m.tori[(size_t)r.idx]; for (int k = 0; k < 3; ++k) { q.c[k] = c.c[k].toDouble(); q.a[k] = c.a[k].toDouble(); } q.k1 = c.R.toDouble(); q.k2 = c.r.toDouble(); }
    else return P;  // (a surface without an equation here)
    eqs.push_back(q);
  }
  if (eqs.size() < 2) return P;
  auto eval = [](const Eq& q, const double* X, double* g) {
    double w[3] = {X[0] - q.c[0], X[1] - q.c[1], X[2] - q.c[2]};
    const double aa = q.a[0] * q.a[0] + q.a[1] * q.a[1] + q.a[2] * q.a[2], wa = w[0] * q.a[0] + w[1] * q.a[1] + w[2] * q.a[2], ww = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
    if (q.kind == 0) { for (int k = 0; k < 3; ++k) g[k] = q.a[k]; return X[0] * q.a[0] + X[1] * q.a[1] + X[2] * q.a[2] - q.k1; }
    if (q.kind == 1) { for (int k = 0; k < 3; ++k) g[k] = 2 * w[k] - 2 * wa / aa * q.a[k]; return ww - wa * wa / aa - q.k1; }
    if (q.kind == 2) { for (int k = 0; k < 3; ++k) g[k] = 2 * w[k]; return ww - q.k1; }
    if (q.kind == 3) { for (int k = 0; k < 3; ++k) g[k] = 2 * aa * w[k] - 2 * (1 + q.k1) * wa * q.a[k]; return aa * ww - (1 + q.k1) * wa * wa; }
    const double h = wa / std::sqrt(aa); double u[3]; for (int k = 0; k < 3; ++k) u[k] = w[k] - wa / aa * q.a[k];
    const double rho = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
    for (int k = 0; k < 3; ++k) g[k] = (rho > 0 ? 2 * (rho - q.k1) * u[k] / rho : 0) + 2 * h * q.a[k] / std::sqrt(aa);
    return (rho - q.k1) * (rho - q.k1) + h * h - q.k2 * q.k2;
  };
  // onto the curve of the first two surfaces: the smallest step that brings both equations to zero, repeated
  auto onCurve = [&](std::array<double, 3>& X) {
    for (int it = 0; it < 12; ++it) {
      double g1[3], g2[3]; const double f1 = eval(eqs[0], X.data(), g1), f2 = eval(eqs[1], X.data(), g2);
      const double a11 = dotd(g1, g1), a12 = dotd(g1, g2), a22 = dotd(g2, g2), det = a11 * a22 - a12 * a12;
      if (!(det > 1e-12 * a11 * a22) || !std::isfinite(f1) || !std::isfinite(f2)) return false;
      const double l1 = (-f1 * a22 + f2 * a12) / det, l2 = (-f2 * a11 + f1 * a12) / det; double step = 0;
      for (int k = 0; k < 3; ++k) { const double d = l1 * g1[k] + l2 * g2[k]; X[k] += d; step += d * d; }
      if (step < 1e-26 * (1 + X[0] * X[0] + X[1] * X[1] + X[2] * X[2])) return true;
    }
    return false;
  };
  auto maxTurn = [&](const std::vector<std::array<double, 3>>& Q) {
    double worst = 0;
    for (size_t i = 1; i + 1 < Q.size(); ++i) {
      double u[3], v[3]; for (int k = 0; k < 3; ++k) { u[k] = Q[i][k] - Q[i - 1][k]; v[k] = Q[i + 1][k] - Q[i][k]; }
      const double nu = dotd(u, u), nv = dotd(v, v); if (!(nu > 0) || !(nv > 0)) continue;
      double cr[3]; crossd(u, v, cr); worst = std::max(worst, std::atan2(std::sqrt(dotd(cr, cr)), dotd(u, v)));
    }
    return worst;
  };
  // is the arc followed well as sampled? chords of similar lengths, turning little from one to the next
  double shortest = 1e300, longest = 0;
  for (size_t i = 0; i + 1 < P.size(); ++i) { double d = 0; for (int k = 0; k < 3; ++k) d += (P[i + 1][k] - P[i][k]) * (P[i + 1][k] - P[i][k]); d = std::sqrt(d); shortest = std::min(shortest, d); longest = std::max(longest, d); }
  if (!(longest > 0) || (longest <= 3 * shortest && maxTurn(P) <= 0.03)) return P;
  // a finer polyline on the curve: every chord halved by a point of the curve, until the chords turn little
  for (int round = 0; round < 8 && (round < 2 || maxTurn(P) > 0.01) && P.size() < 40000; ++round) {
    std::vector<std::array<double, 3>> Q; Q.reserve(2 * P.size());
    for (size_t i = 0; i + 1 < P.size(); ++i) {
      std::array<double, 3> M{(P[i][0] + P[i + 1][0]) / 2, (P[i][1] + P[i + 1][1]) / 2, (P[i][2] + P[i + 1][2]) / 2}; const std::array<double, 3> M0 = M;
      double ch = 0, mv = 0; for (int k = 0; k < 3; ++k) ch += (P[i + 1][k] - P[i][k]) * (P[i + 1][k] - P[i][k]);
      if (ch > 0) {
        if (!onCurve(M)) return arc.pts;
        for (int k = 0; k < 3; ++k) mv += (M[k] - M0[k]) * (M[k] - M0[k]);
        if (mv > ch) return arc.pts;  // (the point found is not between the two: another branch - leave the arc as sampled)
      }
      Q.push_back(P[i]); Q.push_back(M);
    }
    Q.push_back(P.back()); P = std::move(Q);
  }
  // ... and from it, points at equal distances along the curve (an even number of chords: the coarser sum takes every
  // other point), as many as the curve's tightest bend asks for
  std::vector<double> len(P.size(), 0); double tightest = 0;
  for (size_t i = 1; i < P.size(); ++i) { double d = 0; for (int k = 0; k < 3; ++k) d += (P[i][k] - P[i - 1][k]) * (P[i][k] - P[i - 1][k]); len[i] = len[i - 1] + std::sqrt(d); }
  for (size_t i = 1; i + 1 < P.size(); ++i) {
    double u[3], v[3], cr[3]; for (int k = 0; k < 3; ++k) { u[k] = P[i][k] - P[i - 1][k]; v[k] = P[i + 1][k] - P[i][k]; }
    const double h = (len[i + 1] - len[i - 1]) / 2; if (!(h > 0)) continue;
    crossd(u, v, cr); tightest = std::max(tightest, std::atan2(std::sqrt(dotd(cr, cr)), dotd(u, v)) / h);  // (radians per length: the curvature)
  }
  const double L = len.back(); if (!(L > 0)) return arc.pts;
  size_t N = std::max<size_t>(arc.pts.size() - 1, (size_t)std::ceil(L * tightest / 0.02)); N = std::min<size_t>(N + (N & 1), 16384);
  std::vector<std::array<double, 3>> out; out.reserve(N + 1); out.push_back(arc.pts.front());
  size_t seg = 1;
  for (size_t i = 1; i < N; ++i) {
    const double at = L * (double)i / (double)N;
    while (seg + 1 < P.size() && len[seg] < at) ++seg;
    const double w = len[seg] > len[seg - 1] ? (at - len[seg - 1]) / (len[seg] - len[seg - 1]) : 0;
    std::array<double, 3> X; for (int k = 0; k < 3; ++k) X[k] = P[seg - 1][k] + (P[seg][k] - P[seg - 1][k]) * w;
    if (!onCurve(X)) return arc.pts;
    out.push_back(X);
  }
  out.push_back(arc.pts.back());
  return out;
}
inline double volumeAt(const MixedSolid& m, int stride) {
  const double PI = std::acos(-1.0);
  auto crossd = [](const double* x, const double* y, double* o) { o[0] = x[1] * y[2] - x[2] * y[1]; o[1] = x[2] * y[0] - x[0] * y[2]; o[2] = x[0] * y[1] - x[1] * y[0]; };
  auto dotd = [](const double* x, const double* y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; };
  double O[3] = {0, 0, 0};  // common origin of the flux integral
  if (!m.cyls.empty()) for (int k = 0; k < 3; ++k) O[k] = m.cyls[0].c[k].toDouble();
  else if ((!m.patches.empty() || !m.torics.empty()) && !m.verts.empty()) {
    // A solid with faces on patches or with sampled arcs: the origin in the middle of the solid. The integrals over such
    // faces and along such edges are sums with an error of their own (about 1e-9 of the face), so the areas of the faces
    // do not add up to exactly nothing, and what is left over counts times the distance of the origin: for a part of
    // 40 mm written in metres, 11 m from the world's origin, that was 1.6e-7 of its volume (docs/DECISIONS.md, 2026-12-07).
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const MVertex& v : m.verts) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], v.p[k]); hi[k] = std::max(hi[k], v.p[k]); }
    for (int k = 0; k < 3; ++k) if (lo[k] <= hi[k]) O[k] = 0.5 * (lo[k] + hi[k]);
  }
  struct Cy { double c[3], ah[3], e1[3], e2[3], r; };  // c relative to O; (e1, e2, ah) right-handed and orthonormal
  std::vector<Cy> cys;
  for (const Cylinder& cy : m.cyls) {
    Cy x; double al = 0, l1 = 0, l2 = 0;
    Conic ref = planeCylinder(Plane{cy.a, dot(cy.a, cy.c)}, cy);
    for (int k = 0; k < 3; ++k) {
      x.c[k] = cy.c[k].toDouble() - O[k]; x.ah[k] = cy.a[k].toDouble(); x.e1[k] = ref.u[k].toDouble(); x.e2[k] = ref.w[k].toDouble();
      al += x.ah[k] * x.ah[k]; l1 += x.e1[k] * x.e1[k]; l2 += x.e2[k] * x.e2[k];
    }
    for (int k = 0; k < 3; ++k) { x.ah[k] /= std::sqrt(al); x.e1[k] /= std::sqrt(l1); x.e2[k] /= std::sqrt(l2); }
    x.r = std::sqrt(cy.r2.toDouble());
    cys.push_back(x);
  }
  auto P = [&](int v, double* o) { for (int k = 0; k < 3; ++k) o[k] = m.verts[v].p[k] - O[k]; };
  struct Fr { double C[3], p[3], q[3], n[3], d; };
  auto frame = [&](int ci) {
    const Conic& k = m.conics[ci]; const Plane& pl = m.conicPlane[ci]; Fr f; double lu = 0, lw = 0;
    for (int x = 0; x < 3; ++x) { lu += std::pow(k.u[x].toDouble(), 2); lw += std::pow(k.w[x].toDouble(), 2); }
    for (int x = 0; x < 3; ++x) {
      f.C[x] = k.center[x].toDouble() - O[x];
      f.p[x] = k.u[x].toDouble() * std::sqrt(k.semiMinor2.toDouble() / lu); f.q[x] = k.w[x].toDouble() * std::sqrt(k.semiMajor2.toDouble() / lw);
      f.n[x] = pl.n[x].toDouble();
    }
    f.d = pl.d.toDouble() - dotd(f.n, O);
    return f;
  };

  // (M5) patches in doubles: the point (relative to O) and its two derivatives at (s, t)
  std::map<int, std::array<std::vector<std::vector<double>>, 4>> patchCf;
  auto patchAt = [&](int pi, double sx, double tx, double* X, double* Xs, double* Xt) {
    auto it = patchCf.find(pi); const BezierPatch& bp = m.patches.at(pi);
    if (it == patchCf.end()) {
      const auto pw = bp.power(); std::array<std::vector<std::vector<double>>, 4> cf;
      for (int k = 0; k < 4; ++k) { cf[k].assign(bp.du + 1, std::vector<double>(bp.dv + 1)); for (int a = 0; a <= bp.du; ++a) for (int b = 0; b <= bp.dv; ++b) cf[k][a][b] = pw[k][a][b].toDouble(); }
      it = patchCf.emplace(pi, std::move(cf)).first;
    }
    const auto& cf = it->second; double v[4], vs[4], vt[4];
    for (int k = 0; k < 4; ++k) {
      v[k] = vs[k] = vt[k] = 0;
      for (int a = bp.du; a >= 0; --a) {
        double r = 0, rt = 0;
        for (int b = bp.dv; b >= 0; --b) { rt = rt * tx + r; r = r * tx + cf[k][a][b]; }
        vs[k] = vs[k] * sx + v[k]; v[k] = v[k] * sx + r; vt[k] = vt[k] * sx + rt;
      }
    }
    for (int k = 0; k < 3; ++k) { const double x = v[k] / v[3]; X[k] = x - O[k]; Xs[k] = (vs[k] - x * vs[3]) / v[3]; Xt[k] = (vt[k] - x * vt[3]) / v[3]; }
  };
  static const double g3x[3] = {0.5 - 0.3872983346207417, 0.5, 0.5 + 0.3872983346207417}, g3w[3] = {5.0 / 18, 8.0 / 18, 5.0 / 18};
  // the sample points of an arc on a torus, from e.from to e.to, relative to O
  std::map<int, std::vector<std::array<double, 3>>> finer;  // per arc: its sample points with points of the curve between them (arcPointsForIntegration)
  auto toricPts = [&](const HalfEdge& e) {
    auto fi = finer.find(e.conic); if (fi == finer.end()) fi = finer.emplace(e.conic, arcPointsForIntegration(m, m.torics.at(e.conic))).first;
    const auto& all = fi->second; std::vector<std::array<double, 3>> pts;
    for (size_t i = 0; i < all.size(); i += (size_t)stride) pts.push_back(all[i]);
    if ((all.size() - 1) % (size_t)stride != 0) pts.push_back(all.back());
    if (e.from > e.to) std::reverse(pts.begin(), pts.end());
    for (auto& x : pts) for (int k = 0; k < 3; ++k) x[k] -= O[k];
    return pts;
  };
  // integral of X x dX along a straight or conic edge, in the direction of the edge
  auto edgeCross = [&](const HalfEdge& e, double* t) {
          if (e.kind == EKind::Toric && !m.torics.at(e.conic).onPatch.empty()) {
            // (M5) an arc on a patch: the image of the polyline through its parameters - exactly the curve that bounds the face
            // on the patch (for a side of a patch: the side itself), integrated with the patch's derivatives
            const int pi = m.torics[e.conic].onPatch[0].patch; HalfEdge e0 = e; e0.qsheet = 0;
            const auto st = patchParams(m, pi, e0, stride); t[0] = t[1] = t[2] = 0;
            for (size_t i = 0; i + 1 < st.size(); ++i) {
              const double ds = st[i + 1][0] - st[i][0], dt = st[i + 1][1] - st[i][1];
              for (int q = 0; q < 3; ++q) {
                double X[3], Xs[3], Xt[3], dX[3], tt[3]; patchAt(pi, st[i][0] + ds * g3x[q], st[i][1] + dt * g3x[q], X, Xs, Xt);
                for (int k = 0; k < 3; ++k) dX[k] = Xs[k] * ds + Xt[k] * dt;
                crossd(X, dX, tt); for (int k = 0; k < 3; ++k) t[k] += g3w[q] * tt[k];
              }
            }
          } else
          if (e.kind == EKind::Toric) {
            const auto pts = toricPts(e); double tt[3]; t[0] = t[1] = t[2] = 0;
            for (size_t i = 0; i + 1 < pts.size(); ++i) { crossd(pts[i].data(), pts[i + 1].data(), tt); for (int k = 0; k < 3; ++k) t[k] += tt[k]; }
          } else
          if (e.kind == EKind::Line) { double x[3], y[3]; P(e.from, x); P(e.to, y); crossd(x, y, t); }
          else if (openConic(m.conics[e.conic].type)) {
            // X(x) = C + U x + W y(x) with y(x) = sqrt(beta (1 + x^2/alpha)) or beta + x^2/alpha. The integral of X x dX from
            // xa to xb is xa x xb - the chord, as for a straight edge - plus the integral of (X - xa) x dX, the segment
            // between the chord and the arc, which is (U x W) times the integral of G = (x - x0) y'(x) - (y(x) - y0):
            // Simpson's rule in x on G. y(x) - y0 is taken as a product, (x - x0)(x + x0) / alpha (over y + y0, times beta, on
            // a hyperbola), and so is G: nothing of the size of the conic is left to cancel. (Before, X x dX itself was
            // summed, with X counted from the centre of the conic. Where a plane is all but parallel to a ruling of a cone
            // the hyperbola is all but a parabola and its centre far away - at a slope of 1e-9 off the ruling, 1e9 away -
            // and the common part of a cone and a block came out 5e-7 wrong; docs/DECISIONS.md, 2026-12-13.)
            const Conic& k = m.conics[e.conic]; double U[3], W[3], uw[3], uu = 0, ww = 0, xa[3], xb[3], Cc[3];
            for (int i = 0; i < 3; ++i) { uu += std::pow(k.u[i].toDouble(), 2); ww += std::pow(k.w[i].toDouble(), 2); }
            for (int i = 0; i < 3; ++i) { Cc[i] = k.center[i].toDouble() - O[i]; U[i] = k.u[i].toDouble() / uu; W[i] = k.w[i].toDouble() / ww; }
            const double al = k.alpha.toDouble(), be = k.beta.toDouble(); const bool hyp = k.type == ConicType::Hyperbola;
            P(e.from, xa); P(e.to, xb);
            double x0 = 0, dx = 0; for (int i = 0; i < 3; ++i) { x0 += (xa[i] - Cc[i]) * U[i] * uu; dx += (xb[i] - xa[i]) * U[i] * uu; }
            const double y0 = hyp ? std::sqrt(be * (1 + x0 * x0 / al)) : 0;
            auto G = [&](double h) {  // at x = x0 + h
              if (!hyp) return h * h / al;
              const double x = x0 + h, y = std::sqrt(be * (1 + x * x / al)), dy = be / al * h * (x + x0) / (y + y0);
              return be / al * h * (y0 * h - x0 * dy) / (y * (y + y0));
            };
            const int N = 512; double sm = G(0) + G(dx);
            for (int j = 1; j < N; ++j) sm += (j % 2 ? 4 : 2) * G(dx * j / N);
            sm *= dx / (3 * N);
            crossd(U, W, uw); crossd(xa, xb, t);
            for (int i = 0; i < 3; ++i) t[i] += uw[i] * sm;
          } else {
            Fr fr = frame(e.conic); double pq[3]; crossd(fr.p, fr.q, pq);
            double delta = 2 * PI, xa[3] = {0, 0, 0}, xb[3] = {0, 0, 0};
            if (e.kind == EKind::Arc) {
              P(e.rev ? e.to : e.from, xa); P(e.rev ? e.from : e.to, xb);
              auto ang = [&](const double* x) { double v[3] = {x[0] - fr.C[0], x[1] - fr.C[1], x[2] - fr.C[2]}; return std::atan2(dotd(v, fr.q) / dotd(fr.q, fr.q), dotd(v, fr.p) / dotd(fr.p, fr.p)); };
              delta = arcSweep(ang(xb) - ang(xa), e);
            }
            // The integral is C x (xb - xa) + (p x q) delta = xa x xb + (p x q) (delta - sin delta): the fan from the centre,
            // or the chord - as for a straight edge - and the segment between the chord and the arc.
            // The first form is the rule. It forgives a vertex whose doubles are a little off along its edge: the fan
            // closes on the edge wherever the vertex is put (a solid of the size 2^-40 has vertices good to 1e-5 of its
            // size only, and its volume is right to 1e-15 all the same - tests_generic, "much smaller than the unit").
            // The second form is for an arc of an ellipse whose centre is far away (a hundred times farther from the origin
            // of the flux than the arc's ends). Where a plane is all but parallel to a cylinder's axis
            // (a slope of 1e-11: a half axis of 5e11, the centre 4e11 away) the first form lets two numbers of the size of
            // the ellipse cancel down to the size of the solid: a block in a cylinder had a volume of 8.00000033 instead
            // of 8, and a cone cut at 1e-12 off a ruling a common part of -79 (docs/DECISIONS.md, 2026-12-13). In the
            // second form the centre is not used, and the arc's angle is taken from its chord (in the coordinates where
            // the ellipse is the unit circle the chord is 2 sin(delta / 2) long) instead of from two angles about the centre.
            double dx[3] = {xb[0] - xa[0], xb[1] - xa[1], xb[2] - xa[2]}, cx[3];
            const double ch = e.kind == EKind::Arc ? std::hypot(dotd(dx, fr.p) / dotd(fr.p, fr.p), dotd(dx, fr.q) / dotd(fr.q, fr.q)) : 2;
            if (ch < 1 && dotd(fr.C, fr.C) > 1e4 * std::max(dotd(xa, xa), dotd(xb, xb))) {
              const double sh = 2 * std::asin(0.5 * ch), s2 = sh * sh;  // sh - sin(sh), without the cancellation where sh is small
              const double f = sh < 0.25 ? sh * s2 / 6 * (1 - s2 / 20 * (1 - s2 / 42 * (1 - s2 / 72 * (1 - s2 / 110)))) : sh - std::sin(sh);
              const double seg = delta < PI ? f : 2 * PI - f;  // (a sliver or all but a whole turn: arcSweep's answer)
              crossd(xa, xb, cx);
              for (int k = 0; k < 3; ++k) t[k] = (cx[k] + pq[k] * seg) * (e.rev ? -1 : 1);
            } else {
              crossd(fr.C, dx, cx);
              for (int k = 0; k < 3; ++k) t[k] = (cx[k] + pq[k] * delta) * (e.rev ? -1 : 1);
            }
          }
  };

  double vol = 0;
  for (const auto& f : m.faces) {
    if (f.patch >= 0) {
      // (M5) X = N(s, t) / D(s, t) on the unit square. The flux of (X - O)/3 through a region of the square is the integral of
      // g = (X - O) . (dX/ds x dX/dt) / 3, which is the closed integral of G dt with G(s, t) = the integral of g from 0 to s
      // (Green). The loops run with the face on their left seen from outside: counter-clockwise in (s, t) when the normal
      // is +(dX/ds x dX/dt), clockwise otherwise - so the sign of the face is already in the direction of its loops.
      auto g = [&](double sx, double tx) { double X[3], Xs[3], Xt[3], n[3]; patchAt(f.patch, sx, tx, X, Xs, Xt); crossd(Xs, Xt, n); return dotd(X, n) / 3; };
      static const double lx[6] = {0.1252334085114689, 0.3678314989981802, 0.5873179542866175, 0.7699026741943047, 0.9041172563704749, 0.9815606342467192};
      static const double lw[6] = {0.2491470458134028, 0.2334925365383548, 0.2031674267230659, 0.1600783285433462, 0.1069393259953184, 0.0471753363865118};
      auto G = [&](double sx, double tx) {  // Gauss-Legendre with 12 points on each quarter of [0, 1] (the integrand is rational)
        double sum = 0;
        for (int c = 0; c < 4 && 0.25 * c < sx; ++c) {
          const double a = 0.25 * c, b = std::min(sx, 0.25 * (c + 1)), h = 0.5 * (b - a), mid = 0.5 * (a + b);
          for (int i = 0; i < 6; ++i) sum += lw[i] * h * (g(mid - h * lx[i], tx) + g(mid + h * lx[i], tx));
        }
        return sum;
      };
      double acc = 0;
      auto along = [&](const std::array<double, 2>& a, const std::array<double, 2>& b) {
        const double dt = b[1] - a[1]; if (dt == 0) return;
        const int n = std::max(1, (int)std::ceil(std::fabs(dt) * 16));  // (a jump across a collapsed side may be a whole side long)
        for (int j = 0; j < n; ++j) for (int q = 0; q < 3; ++q) { const double u = (j + g3x[q]) / n; acc += g3w[q] / n * G(a[0] + (b[0] - a[0]) * u, a[1] + dt * u) * dt; }
      };
      for (const auto& l : f.loops) {
        // In the square the loop is closed. Where one edge ends and the next begins at different parameters, a side of the
        // patch collapsed to a point lies between them (a pole): in space nothing, in the square a segment.
        std::vector<std::vector<std::array<double, 2>>> sts;
        for (const auto& e : l) {
          if (e.kind != EKind::Toric) throw std::logic_error("volume: an edge of a face on a patch that is not a named arc");
          sts.push_back(patchParams(m, f.patch, e, stride));
        }
        for (size_t k = 0; k < sts.size(); ++k) {
          for (size_t i = 0; i + 1 < sts[k].size(); ++i) along(sts[k][i], sts[k][i + 1]);
          along(sts[k].back(), sts[(k + 1) % sts.size()].front());
        }
      }
      vol += acc;
    } else
    if (f.tor >= 0) {
      // X = c + (R + r cos(phi)) rho(theta) + r sin(phi) ah. The flux of X/3 through a region of the (theta, phi) chart is
      // minus the closed integral of G d(theta), G = the integral of the flux density over phi. Every loop is followed
      // continuously in both angles (a face lies inside one patch, so its loops close up in the chart; a loop shifted by a
      // full turn gives the same integral: the difference of G is a function of theta alone).
      const Torus& T = m.tori.at(f.tor); const double R = T.R.toDouble(), r = T.r.toDouble();
      if (f.loops.empty()) { vol += (f.outward ? 1 : -1) * 2 * PI * PI * R * r * r; continue; }
      double c[3], ah[3], e1[3], e2[3], al = 0;
      for (int k = 0; k < 3; ++k) { c[k] = T.c[k].toDouble() - O[k]; ah[k] = T.a[k].toDouble(); al += ah[k] * ah[k]; }
      for (int k = 0; k < 3; ++k) ah[k] /= std::sqrt(al);
      { int ml = 0; for (int k = 1; k < 3; ++k) if (std::fabs(ah[k]) < std::fabs(ah[ml])) ml = k; double ax[3] = {ml == 0 ? 1.0 : 0.0, ml == 1 ? 1.0 : 0.0, ml == 2 ? 1.0 : 0.0}; crossd(ah, ax, e1); double l = std::sqrt(dotd(e1, e1)); for (int k = 0; k < 3; ++k) e1[k] /= l; crossd(ah, e1, e2); }
      const double c1 = dotd(c, e1), c2 = dotd(c, e2), ca = dotd(c, ah);
      auto angles = [&](const double* x, double& th, double& ph) { double w[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}; const double u = dotd(w, e1), v = dotd(w, e2); th = std::atan2(v, u); ph = std::atan2(dotd(w, ah), std::sqrt(u * u + v * v) - R); };
      auto G = [&](double th, double ph) {
        const double cr = c1 * std::cos(th) + c2 * std::sin(th), sp = std::sin(ph), cp = std::cos(ph);
        return r / 3 * ((cr + R) * (R * sp + r * (ph / 2 + std::sin(2 * ph) / 4)) + ca * (-R * cp + r / 2 * sp * sp) + r * (R * ph + r * sp));
      };
      auto near = [&](double a, double ref) { while (a - ref > PI) a -= 2 * PI; while (a - ref < -PI) a += 2 * PI; return a; };
      double acc = 0;
      static const double gx[3] = {0.5 - 0.3872983346207417, 0.5, 0.5 + 0.3872983346207417}, gw[3] = {5.0 / 18, 8.0 / 18, 5.0 / 18};
      for (const auto& l : f.loops) {
        double th0 = 0, ph0 = 0; bool first = true;  // the angles of the last point
        for (const auto& e : l) {
          std::vector<std::array<double, 3>> pts;
          if (e.kind == EKind::Toric) pts = toricPts(e);
          else if ((e.kind == EKind::Arc || e.kind == EKind::Closed) && closedConic(m.conics.at(e.conic).type)) {
            // a circle of the torus that another surface names (a plane and a cylinder through it): sampled like the arcs above
            const Conic& k = m.conics[e.conic]; double C[3], U[3], W[3], uu = 0, ww = 0;
            for (int i = 0; i < 3; ++i) { uu += std::pow(k.u[i].toDouble(), 2); ww += std::pow(k.w[i].toDouble(), 2); }
            const double sa = std::sqrt(k.alpha.toDouble()), sb = std::sqrt(k.beta.toDouble());
            for (int i = 0; i < 3; ++i) { C[i] = k.center[i].toDouble() - O[i]; U[i] = k.u[i].toDouble() / uu * sa; W[i] = k.w[i].toDouble() / ww * sb; }
            double a0 = 0, a1 = 2 * PI;
            if (e.kind == EKind::Arc) {
              double xa[3], xb[3]; P(e.rev ? e.to : e.from, xa); P(e.rev ? e.from : e.to, xb);
              auto ang = [&](const double* x) { double u = 0, w = 0; for (int i = 0; i < 3; ++i) { u += (x[i] - C[i]) * U[i]; w += (x[i] - C[i]) * W[i]; } return std::atan2(w / (sb * sb / ww), u / (sa * sa / uu)); };
              a0 = ang(xa); a1 = a0 + arcSweep(ang(xb) - a0, e);
            }
            const int N = std::max(4, (int)std::ceil((a1 - a0) / (2 * PI) * 384 / stride));
            for (int i = 0; i <= N; ++i) { const double a = a0 + (a1 - a0) * i / N; pts.push_back({C[0] + U[0] * std::cos(a) + W[0] * std::sin(a), C[1] + U[1] * std::cos(a) + W[1] * std::sin(a), C[2] + U[2] * std::cos(a) + W[2] * std::sin(a)}); }
            if (e.kind == EKind::Arc) { double xa[3], xb[3]; P(e.rev ? e.to : e.from, xa); P(e.rev ? e.from : e.to, xb); for (int i = 0; i < 3; ++i) { pts.front()[i] = xa[i]; pts.back()[i] = xb[i]; } }
            if (e.rev) std::reverse(pts.begin(), pts.end());
          }
          else throw std::logic_error("volume: an edge of a face on a torus that is neither an arc on the torus nor a circle");
          for (size_t i = 0; i + 1 < pts.size(); ++i) {
            double ta, pa, tb, pb; angles(pts[i].data(), ta, pa); angles(pts[i + 1].data(), tb, pb);
            if (first) { th0 = ta; ph0 = pa; first = false; }
            ta = near(ta, th0); pa = near(pa, ph0); tb = near(tb, ta); pb = near(pb, pa);
            for (int g = 0; g < 3; ++g) acc += gw[g] * G(ta + (tb - ta) * gx[g], pa + (pb - pa) * gx[g]) * (tb - ta);
            th0 = tb; ph0 = pb;
          }
        }
      }
      vol -= acc;
    } else if (f.cone >= 0) {
      // on a cone (X - apex).N = 0, so the flux of X/3 is apex . (vector area) / 3, and the vector area of a face is half the closed integral of X x dX
      const Cone& co = m.cones.at(f.cone); double v[3], acc[3] = {0, 0, 0};
      for (int k = 0; k < 3; ++k) v[k] = co.v[k].toDouble() - O[k];
      for (const auto& l : f.loops)
        for (const auto& e : l) {
          double t[3];
          if (e.kind == EKind::Quartic) {  // sampled densely along the rulings of the carrier of the curve; chord sums at two step sizes, extrapolated
            const auto& pr = m.quartics.at(e.conic); detail::QuarticD qd(m, pr[0], pr[1], e.mid);
            double th0, dth; qd.range(m.verts[e.from].p, m.verts[e.to].p, m.verts[e.mid].p, th0, dth);
            const int N = 4096; std::vector<std::array<double, 3>> pts(N + 1);
            for (int i = 0; i <= N; ++i) { double sp2 = (double)i / N, x[3]; qd.point(th0 + dth * sp2 * sp2 * (3 - 2 * sp2), x); for (int k = 0; k < 3; ++k) pts[i][k] = x[k] - O[k]; }
            for (int k = 0; k < 3; ++k) { pts[0][k] = m.verts[e.from].p[k] - O[k]; pts[N][k] = m.verts[e.to].p[k] - O[k]; }
            double s1[3] = {0, 0, 0}, s2[3] = {0, 0, 0}, tt[3];
            for (int i = 0; i < N; ++i) { crossd(pts[i].data(), pts[i + 1].data(), tt); for (int k = 0; k < 3; ++k) s1[k] += tt[k]; }
            for (int i = 0; i < N; i += 2) { crossd(pts[i].data(), pts[i + 2].data(), tt); for (int k = 0; k < 3; ++k) s2[k] += tt[k]; }
            for (int k = 0; k < 3; ++k) t[k] = (4 * s1[k] - s2[k]) / 3;
          } else edgeCross(e, t);
          for (int k = 0; k < 3; ++k) acc[k] += t[k];
        }
      vol += dotd(v, acc) / 6;
    } else if (f.planar) {
      double n[3] = {f.pl.n[0].toDouble(), f.pl.n[1].toDouble(), f.pl.n[2].toDouble()};
      double d = f.pl.d.toDouble() - dotd(n, O), acc[3] = {0, 0, 0};  // acc = closed integral of X x dX
      for (const auto& l : f.loops)
        for (const auto& e : l) {
          double t[3];
          if (e.kind != EKind::Quartic) edgeCross(e, t);
          else {
            Fr fr = frame(e.conic); double pq[3]; crossd(fr.p, fr.q, pq);
            double delta = 2 * PI, xa[3] = {0, 0, 0}, xb[3] = {0, 0, 0};
            if (e.kind == EKind::Arc) {
              P(e.rev ? e.to : e.from, xa); P(e.rev ? e.from : e.to, xb);
              auto ang = [&](const double* x) { double v[3] = {x[0] - fr.C[0], x[1] - fr.C[1], x[2] - fr.C[2]}; return std::atan2(dotd(v, fr.q) / dotd(fr.q, fr.q), dotd(v, fr.p) / dotd(fr.p, fr.p)); };
              delta = arcSweep(ang(xb) - ang(xa), e);
            }
            double dx[3] = {xb[0] - xa[0], xb[1] - xa[1], xb[2] - xa[2]}, cx[3]; crossd(fr.C, dx, cx);
            for (int k = 0; k < 3; ++k) t[k] = (cx[k] + pq[k] * delta) * (e.rev ? -1 : 1);
          }
          for (int k = 0; k < 3; ++k) acc[k] += t[k];
        }
      vol += d / (6 * dotd(n, n)) * dotd(n, acc);
    } else if (f.sph >= 0) {
      // flux of X/3 through a spherical face: (R * area +- (c - O) . closed integral of (X-c) x dX / 2) / 3
      const Sphere& sp = m.sphs.at(f.sph); const double R = std::sqrt(sp.r2.toDouble());
      double c[3]; for (int k = 0; k < 3; ++k) c[k] = sp.c[k].toDouble() - O[k];
      struct Arc { Fr fr; double t0, dt; };  // X(t) = C + p cos t + q sin t, traversed from t0 to t0 + dt
      std::vector<Arc> as; double vec[3] = {0, 0, 0};
      // edges on a curve between a cylinder and this sphere: sampled densely (X relative to the centre), integrated along the chords
      std::vector<std::vector<std::array<double, 3>>> qs;
      std::vector<char> plain;  // per entry of qs: a polyline as given (no extrapolation between two step sizes)
      for (const auto& l : f.loops)
        for (const auto& e : l) {
          if (e.kind == EKind::Toric) {
            auto pts = toricPts(e); double t[3];
            for (auto& x : pts) for (int k = 0; k < 3; ++k) x[k] -= c[k];
            for (size_t i = 0; i + 1 < pts.size(); ++i) { crossd(pts[i].data(), pts[i + 1].data(), t); for (int k = 0; k < 3; ++k) vec[k] += t[k]; }
            qs.push_back(std::move(pts)); plain.push_back(1);
            continue;
          }
          if (e.kind == EKind::Quartic) {
            plain.push_back(0);
            const auto& pr = m.quartics.at(e.conic); detail::QuarticD qd(m, pr[0], pr[1], e.mid);
            double th0, dth; qd.range(m.verts[e.from].p, m.verts[e.to].p, m.verts[e.mid].p, th0, dth);
            const int N = 4096; std::vector<std::array<double, 3>> pts(N + 1);
            for (int i = 0; i <= N; ++i) { double sp2 = (double)i / N, x[3]; qd.point(th0 + dth * sp2 * sp2 * (3 - 2 * sp2), x); for (int k = 0; k < 3; ++k) pts[i][k] = x[k] - O[k] - c[k]; }
            for (int k = 0; k < 3; ++k) { pts[0][k] = m.verts[e.from].p[k] - O[k] - c[k]; pts[N][k] = m.verts[e.to].p[k] - O[k] - c[k]; }
            // closed integral of (X-c) x dX: chord sums at two step sizes, extrapolated
            double s1[3] = {0, 0, 0}, s2[3] = {0, 0, 0}, t[3];
            for (int i = 0; i < N; ++i) { crossd(pts[i].data(), pts[i + 1].data(), t); for (int k = 0; k < 3; ++k) s1[k] += t[k]; }
            for (int i = 0; i < N; i += 2) { crossd(pts[i].data(), pts[i + 2].data(), t); for (int k = 0; k < 3; ++k) s2[k] += t[k]; }
            for (int k = 0; k < 3; ++k) vec[k] += (4 * s1[k] - s2[k]) / 3;
            qs.push_back(std::move(pts));
            continue;
          }
          Arc a; a.fr = frame(e.conic); a.t0 = 0; a.dt = 2 * PI;
          if (e.kind == EKind::Arc) {
            double xa[3], xb[3]; P(e.rev ? e.to : e.from, xa); P(e.rev ? e.from : e.to, xb);
            auto ang = [&](const double* x) { double v[3] = {x[0] - a.fr.C[0], x[1] - a.fr.C[1], x[2] - a.fr.C[2]}; return std::atan2(dotd(v, a.fr.q) / dotd(a.fr.q, a.fr.q), dotd(v, a.fr.p) / dotd(a.fr.p, a.fr.p)); };
            a.t0 = ang(xa); a.dt = arcSweep(ang(xb) - a.t0, e);
          }
          double pq[3], Cc[3] = {a.fr.C[0] - c[0], a.fr.C[1] - c[1], a.fr.C[2] - c[2]}, dx[3], cx[3]; crossd(a.fr.p, a.fr.q, pq);
          for (int k = 0; k < 3; ++k) dx[k] = a.fr.p[k] * (std::cos(a.t0 + a.dt) - std::cos(a.t0)) + a.fr.q[k] * (std::sin(a.t0 + a.dt) - std::sin(a.t0));
          crossd(Cc, dx, cx);
          for (int k = 0; k < 3; ++k) vec[k] += (cx[k] + pq[k] * a.dt) * (e.rev ? -1 : 1);
          if (e.rev) { a.t0 += a.dt; a.dt = -a.dt; }
          as.push_back(a);
        }
      // area by Archimedes' hat-box theorem about an axis that stays away from the boundary: area = R * closed integral of -(z + R) d(phi),
      // plus the whole sphere when the region contains the pole z = +R
      double area = 4 * PI * R * R;
      if (!as.empty() || !qs.empty()) {
        const double axes[5][3] = {{0.36, 0.48, 0.8}, {0.8, -0.36, 0.48}, {-0.48, 0.8, 0.36}, {0.6, 0.64, -0.48}, {0.28, -0.96, 0.0}};
        int bestA = 0; double bestD = -1;
        auto pt = [&](const Arc& a, double t, double* x) { for (int k = 0; k < 3; ++k) x[k] = a.fr.C[k] - c[k] + a.fr.p[k] * std::cos(t) + a.fr.q[k] * std::sin(t); };
        for (int ai = 0; ai < 5; ++ai) {
          double dmin = 1e300;
          for (const Arc& a : as) for (int i = 0; i <= 64; ++i) { double x[3]; pt(a, a.t0 + a.dt * i / 64, x); double z = dotd(x, axes[ai]); dmin = std::min(dmin, R * R - z * z); }
          for (const auto& pts : qs) for (size_t i = 0; i < pts.size(); i += (pts.size() > 512 ? 32 : 1)) { double z = dotd(pts[i].data(), axes[ai]); dmin = std::min(dmin, R * R - z * z); }
          if (dmin > bestD) { bestD = dmin; bestA = ai; }
        }
        double e3[3] = {axes[bestA][0], axes[bestA][1], axes[bestA][2]}, tmp[3] = {e3[1], -e3[0], 0}, e1[3], e2[3];
        if (std::fabs(tmp[0]) + std::fabs(tmp[1]) < 1e-9) { tmp[0] = 1; tmp[1] = 0; }
        double tl = std::sqrt(dotd(tmp, tmp)); for (int k = 0; k < 3; ++k) e1[k] = tmp[k] / tl;
        crossd(e3, e1, e2);
        double I = 0;
        for (const Arc& a : as) {
          auto g = [&](double t) {
            double x[3], d[3]; pt(a, t, x);
            for (int k = 0; k < 3; ++k) d[k] = -a.fr.p[k] * std::sin(t) + a.fr.q[k] * std::cos(t);
            double X = dotd(x, e1), Y = dotd(x, e2), Z = dotd(x, e3);
            return -(Z + R) * (X * dotd(d, e2) - Y * dotd(d, e1)) / (X * X + Y * Y);
          };
          const int N = 2048; double s = g(a.t0) + g(a.t0 + a.dt);
          for (int i = 1; i < N; ++i) s += (i % 2 ? 4 : 2) * g(a.t0 + a.dt * i / N);
          I += s * a.dt / (3 * N);
        }
        for (size_t qi = 0; qi < qs.size(); ++qi) {  // -(Z + R) d(phi) along the chords, at two step sizes, extrapolated
          const auto& pts = qs[qi];
          auto chords = [&](size_t step) {
            double sum = 0;
            for (size_t i = 0; i + step < pts.size(); i += step) {
              const double* x = pts[i].data(); const double* y = pts[i + step].data();
              double X0 = dotd(x, e1), Y0 = dotd(x, e2), X1 = dotd(y, e1), Y1 = dotd(y, e2);
              double dphi = std::atan2(X0 * Y1 - Y0 * X1, X0 * X1 + Y0 * Y1);
              sum += -(0.5 * (dotd(x, e3) + dotd(y, e3)) + R) * dphi;
            }
            return sum;
          };
          I += plain[qi] ? chords(1) : (4 * chords(1) - chords(2)) / 3;
        }
        if (!f.outward) I = -I;  // the loops of an inward face run the other way round
        area = R * I;
        if (area < 1e-9 * R * R) area += 4 * PI * R * R;
      }
      vol += ((f.outward ? 1 : -1) * R * area + 0.5 * dotd(c, vec)) / 3;
    } else {
      // X = c + r*N(theta) + h*ah, so X.N = r + c.N(theta); the flux is -r/3 times the closed integral of h*(r + c.N) d(theta)
      const Cy& cy = cys.at(f.cyl); const double r = cy.r, c1 = dotd(cy.c, cy.e1), c2 = dotd(cy.c, cy.e2);
      auto refAngle = [&](const double* x) { double v[3] = {x[0] - cy.c[0], x[1] - cy.c[1], x[2] - cy.c[2]}; return std::atan2(dotd(v, cy.e2), dotd(v, cy.e1)); };
      double acc = 0;
      for (const auto& l : f.loops)
        for (const auto& e : l) {
          if (e.kind == EKind::Line) continue;  // rulings: d(theta) = 0
          if (e.kind == EKind::Toric) {  // along the chords of the sample points
            const auto pts = toricPts(e);
            for (size_t i = 0; i + 1 < pts.size(); ++i) {
              double v0[3], v1[3]; for (int k = 0; k < 3; ++k) { v0[k] = pts[i][k] - cy.c[k]; v1[k] = pts[i + 1][k] - cy.c[k]; }
              const double t0 = std::atan2(dotd(v0, cy.e2), dotd(v0, cy.e1)); double dt = std::atan2(dotd(v1, cy.e2), dotd(v1, cy.e1)) - t0;
              while (dt > PI) dt -= 2 * PI;
              while (dt < -PI) dt += 2 * PI;
              const double tm = t0 + dt / 2;
              acc += 0.5 * (dotd(v0, cy.ah) + dotd(v1, cy.ah)) * (r + c1 * std::cos(tm) + c2 * std::sin(tm)) * dt;
            }
            continue;
          }
          if (e.kind == EKind::Quartic) {  // the height is the root of a quadratic; near a fold it behaves like a square root, so the nodes are clustered at both ends
            const auto& pr = m.quartics.at(e.conic); detail::QuarticD qd(m, f.cyl, pr[0] == f.cyl ? pr[1] : pr[0], e.mid);  // (a cylinder's own number is its surface number)
            double th0, dth; qd.range(m.verts[e.from].p, m.verts[e.to].p, m.verts[e.mid].p, th0, dth);
            auto g = [&](double sp) { double th = th0 + dth * sp * sp * (3 - 2 * sp); return qd.height(th) * (r + c1 * std::cos(th) + c2 * std::sin(th)) * dth * 6 * sp * (1 - sp); };
            const int N = 2048; double sm = g(0) + g(1);
            for (int i = 1; i < N; ++i) sm += (i % 2 ? 4 : 2) * g((double)i / N);
            acc += sm / (3 * N);
            continue;
          }
          Fr fr = frame(e.conic); double na = dotd(fr.n, cy.ah), dc = fr.d - dotd(fr.n, cy.c);
          double sense = (e.rev ? -1 : 1) * (na > 0 ? 1 : -1), th0 = 0, dth = 2 * PI * sense;
          if (e.kind == EKind::Arc) {
            double x[3], y[3]; P(e.from, x); P(e.to, y); th0 = refAngle(x); dth = refAngle(y) - th0;
            dth = sense * arcSweep(sense * dth, e);
          }
          auto g = [&](double th) {
            double co = std::cos(th), si = std::sin(th);
            return (dc - r * (dotd(fr.n, cy.e1) * co + dotd(fr.n, cy.e2) * si)) / na * (r + c1 * co + c2 * si);
          };
          const int N = 512; double s = g(th0) + g(th0 + dth);
          for (int i = 1; i < N; ++i) s += (i % 2 ? 4 : 2) * g(th0 + dth * i / N);
          acc += s * dth / (3 * N);
        }
      vol += r * (-acc) / 3;
    }
  }
  return vol;
}
}  // namespace detail
// Arcs on a torus are followed along their sample points (a polyline), which is good to about 1e-5 of the volume next to
// the arc. The points are nested (every other one is the next coarser sampling), so the leading error is taken out by
// comparing with the polyline through every other point (Richardson's extrapolation).
inline double volume(const MixedSolid& m) {
  const double v1 = detail::volumeAt(m, 1);
  if (m.torics.empty()) return v1;
  return v1 + (v1 - detail::volumeAt(m, 2)) / 3;
}

// Regularized Boolean of two closed solids whose faces lie on planes and on
// cylinders with parallel axes (any number, any positions and radii), in any
// relative position. The class is closed under the operation, so results can
// be fed back in. Throws BoolError instead of ever returning an invalid solid.
struct EngineStats { unsigned long long calls = 0, fallbacks = 0, solved = 0, genericFirst = 0, genericRefused = 0, passRetries = 0, passedBesideTorus = 0, raySurfacesSkipped = 0, rayPointsSkipped = 0, rayPointsLocated = 0, freeform = 0, freeformRefused = 0, pairs = 0, cellsTaken = 0, prism = 0; double fallbackMs = 0; };  // how often the generic engine was needed; genericFirst: large operands, sent to it directly
// Operands with at least this many planar faces together go to the generic engine first: it keeps only the curves that
// matter near each face, while the special-purpose arrangements hold every line of every plane (docs/GENERIC_ENGINE.md, J).
// (Planar faces, because that is what makes the special-purpose code slow: with 25 round holes in a plate - 8 planar
// faces - it is still three times faster than the generic engine.)
inline int& largeOperands() { static int v = std::getenv("GEONEL_LARGE") ? std::atoi(std::getenv("GEONEL_LARGE")) : 24; return v; }  // (GEONEL_LARGE=1: everything through the generic engine first)
inline EngineStats g_engine;
MixedSolid booleanGeneric(const MixedSolid& A, const MixedSolid& B, Op op);  // generic.hpp: the generic engine (slower, no special cases)
bool meshSound(const MixedSolid& m);                                          // display.hpp: the display mesh of the solid closes up along every edge
// The Boolean through the special-purpose arrangements (planes, cylinders, spheres, cones) only.
inline MixedSolid booleanSpecial(const MixedSolid& A, const MixedSolid& B, Op op) {
  for (int attempt = 0;; ++attempt) {
    try {
      detail::MixBooler b(A, B, op, attempt);
      MixedSolid r = b.run();
      splitPinchedVertices(r);
      if (!analyze(r).closed) throw BoolError("verify", "result failed the closedness check (internal error)");
      // a second net (in doubles, so it can only refuse, never repair): the edges of neighbouring faces must be the same curves
#ifndef GEONEL_NO_MESHCHECK
      if (!meshSound(r)) throw BoolError("verify", "the faces of the result do not meet along their edges (internal error)");
#endif
      return r;
    } catch (const detail::Reseed&) {
      if (attempt >= 12) throw BoolError("internal", "no generic seam found on a sphere");
    }
  }
}
// The Boolean: the special-purpose arrangements first; what they refuse (a special position they do not know, or a
// result that fails verification) goes to the generic engine, when every surface has a rational chart.
// (the generic engine's budget where the way through boxes can take over, in limbs times limbs. Measured 2026-12-02:
// a NURBS torus minus a NURBS ball along the axes, which the generic engine solves exactly and tests_patch expects to
// stay exact, needs 6.4e9; the pairs that never ended are far beyond any such number. 8e9 is 8 to 20 s.)
inline unsigned long long& genericBudget() { static unsigned long long b = 8000000000ULL; return b; }
namespace detail {
// Which goes first where both the generic engine and the way through boxes can take a pair with curved surfaces.
// The boxes (since 2026-12-02): seconds where the generic engine takes tens of seconds - measured on the comparison
// with Rhino: cylinder against NURBS torus 43.8 s -> 1.1 s, cone against NURBS ball 47.8 s -> 5.7 s. Their result has
// boxed vertices and keeps its recipe (MixedSolid::recipe), so the exact way stays open behind it.
inline bool& boxesFirst() {
#ifdef GEONEL_GENERIC_FIRST
  static bool b = false;
#else
  static bool b = true;
#endif
  return b; }
inline MixedSolid booleanCore(const MixedSolid& A, const MixedSolid& B, Op op);
// (a solid with boxed vertices that keeps how it was made can be made again by the exact engines)
inline bool canBeExact(const MixedSolid& m) { return !hasBoxedVertices(m) || (m.recipe && canBeExact(m.recipe->a) && canBeExact(m.recipe->b)); }
// The same solid with exact vertices: itself, or its recipe done again without the way through boxes going first.
// False: the exact engines did not make it either (refused, or out of their budget and back to the boxes).
inline bool madeExactly(const MixedSolid& m, MixedSolid& out) {
  if (!hasBoxedVertices(m)) { out = m; return true; }
  if (!m.recipe) return false;
  struct Off { bool was; Off() : was(boxesFirst()) { boxesFirst() = false; } ~Off() { boxesFirst() = was; } } off;
  MixedSolid a, b; if (!madeExactly(m.recipe->a, a) || !madeExactly(m.recipe->b, b)) return false;
  try { out = booleanCore(a, b, m.recipe->op); } catch (const BoolError& e) { if (e.stage != "unsupported") throw; return false; }
  if (hasBoxedVertices(out)) return false;
  if (!out.freeform) out.freeform = m.freeform;
  return true;
}
// The generic engine with a budget of work, then the way through boxes (see booleanCore). true: solved, in out.
// false: out of budget and the boxes refused too - the caller goes on as it did before there was a budget.
// Refused by the generic engine for its own reasons and by the boxes: thrown, with both reasons.
inline bool budgetedGeneric(const MixedSolid& A, const MixedSolid& B, const MixedSolid& Af, const MixedSolid& Bf, Op op, MixedSolid& out) {
  if (!freeformBoolean() || g_bigBudget) return false;
  std::string why; bool triedBoxes = false;
  if (boxesFirst()) {
    // (the boxes first: seconds where the generic engine takes tens of seconds; what they refuse - a special position
    // without a proof - goes to the generic engine with its budget, and then without)
    triedBoxes = true;
    try { if (freeformBoolean()(A, B, op, out)) { ++g_engine.freeform; if (canBeExact(A) && canBeExact(B)) out.recipe = std::make_shared<const MixedRecipe>(MixedRecipe{A, B, op}); return true; } } catch (const BoolError& e) { if (e.stage != "unsupported") throw; why = e.what(); ++g_engine.freeformRefused; }
  }
  struct Reset { ~Reset() { g_bigBudget = 0; } } reset; g_bigBudget = g_bigWork + genericBudget();
  bool spent = false; std::string whyG;
  try { out = booleanGeneric(Af, Bf, op); return true; }
  catch (const BoolError& e) { if (e.stage != "unsupported") { g_bigBudget = 0; throw; } spent = g_bigWork > g_bigBudget; whyG = e.what(); }
  g_bigBudget = 0;
  if (!triedBoxes) { try { if (freeformBoolean()(A, B, op, out)) { ++g_engine.freeform; return true; } } catch (const BoolError& e) { if (e.stage != "unsupported") throw; why = e.what(); ++g_engine.freeformRefused; } }
  if (!spent) { if (why.empty()) throw BoolError("unsupported", whyG); throw BoolError("unsupported", whyG + " | the way through boxes: " + why); }
  return false;
}
inline MixedSolid booleanCoreOther(const MixedSolid& A, const MixedSolid& B, Op op);
inline MixedSolid booleanCore(const MixedSolid& A, const MixedSolid& B, Op op) {
  // A result of the prism's own way as an operand: that way takes it first, as what it is made of (exact; nothing is
  // asked of its boxed vertices). What it does not take or refuses goes on as before; if the other ways refuse as
  // well, the error says both reasons.
  if ((A.prismForm || B.prismForm) && prismBooleanWay()) {
    std::string why = "not taken: the other operand is neither a solid with planar faces and straight edges (rational vertices, at most 64 faces) nor a cylinder along the prism's axis nor made of the same prism";
    try { MixedSolid r; if (prismBooleanWay()(A, B, op, r)) { ++g_engine.prism; return r; } } catch (const BoolError& e) { if (e.stage != "unsupported") throw; why = e.what(); }
    try { return booleanCoreOther(A, B, op); }
    catch (const BoolError& e) { if (e.stage != "unsupported") throw; throw BoolError("unsupported", std::string(e.what()) + " | the prism's own way: " + why); }
  }
  return booleanCoreOther(A, B, op);
}
inline MixedSolid booleanCoreOther(const MixedSolid& A, const MixedSolid& B, Op op) {
  if (hasBoxedVertices(A) || hasBoxedVertices(B)) {
    // a result of the way through boxes as an operand: that way takes it (as what it is made of: MixedSolid::freeform).
    // What the boxes refuse - a special position - goes the exact way where the operands can be made again exactly.
    const bool exactOpen = canBeExact(A) && canBeExact(B);
    try {
      MixedSolid r; if (freeformBoolean() && freeformBoolean()(A, B, op, r)) { ++g_engine.freeform; if (exactOpen) r.recipe = std::make_shared<const MixedRecipe>(MixedRecipe{A, B, op}); return r; }
    } catch (const BoolError& e) {
      if (e.stage != "unsupported" || !exactOpen) throw;
      ++g_engine.freeformRefused;
      struct Off { bool was; Off() : was(boxesFirst()) { boxesFirst() = false; } ~Off() { boxesFirst() = was; } } off;
      MixedSolid Ae, Be; if (!madeExactly(A, Ae) || !madeExactly(B, Be)) throw;
      return booleanCore(Ae, Be, op);
    }
    refuseBoxedVertices(A); refuseBoxedVertices(B);
  }
  if (hasPatchFaces(A) || hasPatchFaces(B)) {  // (M5: only the generic engine knows faces on NURBS patches)
    const MixedSolid Af = withFlatPatchesAsPlanes(A), Bf = withFlatPatchesAsPlanes(B);
    // A patch of higher degree (more than an extruded or revolved conic, an extruded cubic): the generic engine is slow
    // with it - minutes against a ball on the kernel's own surface - and against another solid with curved patches,
    // where it needs the implicit equations of the patches, it may not end. Where both operands are made of solids the
    // NURBS side's Boolean takes (patch_boolean.hpp: whole NURBS solids, planar solids, the kernel's own ball, cylinder
    // and ring, and results of Booleans of these), that way goes first: seconds. Its result has boxed vertices.
    // What it refuses (a special position without a proof) goes to the generic engine when the other operand has no
    // curved patch - exact, slow; with curved patches on both sides it is refused.
    auto highDegree = [](const MixedSolid& m) { for (const MFace& f : m.faces) if (f.patch >= 0 && m.patches[(size_t)f.patch].du * m.patches[(size_t)f.patch].dv > 4) return true; return false; };
    // (control points that are not simple numbers - another system's file: the decimals of a square root, read as
    // the simplest rationals near them, have denominators of 1e5 and more; the kernel's own solids, also written and
    // read back, stay far below - make the generic engine's polynomials so long that it does not end, whatever the
    // degree: such a solid goes the way through boxes, and is not handed on to the generic engine)
    auto fromDoubles = [](const MixedSolid& m) { for (const BezierPatch& p : m.patches) for (const H4& h : p.h) for (int k = 0; k < 4; ++k) if ((h[k].d - BigInt(100000LL)).sign() > 0) return true; return false; };
    const bool both = hasPatchFaces(Af) && hasPatchFaces(Bf), high = highDegree(Af) || highDegree(Bf), doubles = fromDoubles(Af) || fromDoubles(Bf);
    // A prism with free-form walls against a box or the block of a cut (prism_boolean.hpp: decided in the plane of its
    // outline, no surface is intersected with another) goes before the boxes wherever the boxes would be taken: their
    // way needs star-shaped caps and takes a minute for every hole. Its result has boxed vertices too. Where the
    // generic engine is taken first (simple numbers, low degree) nothing changes: its result is exact.
    auto prismWay = [&](MixedSolid& r) {
      if (!prismBooleanWay()) return false;
      try { if (prismBooleanWay()(A, B, op, r)) { ++g_engine.prism; return true; } } catch (const BoolError& e) { if (e.stage != "unsupported") throw; }
      return false;
    };
    if (high || doubles) { MixedSolid r; if (prismWay(r)) return r; }
    if (freeformBoolean() && (high || doubles)) {
      try { MixedSolid r; if (freeformBoolean()(A, B, op, r)) { ++g_engine.freeform; return r; } }
      catch (const BoolError& e) { if (both || e.stage != "unsupported" || doubles) throw; ++g_engine.freeformRefused; }
    }
    // Curved patches on both sides, or a curved patch against a torus, of low degree: the generic engine eliminates
    // between the two surfaces. Often that is quick and its result exact (no boxed vertices: it can go into any later
    // Boolean); but its numbers can grow until it does not end - measured on the comparison with Rhino, 2026-12-02:
    // 29 pairs of 334 ran past 60 s, nearly all of this kind (a NURBS ball against a spheroid, both turned, spends its
    // time multiplying integers in solveSystem). So it gets a budget of work here (counted in multiplications of
    // limbs: the same on every machine, see genericBudget); past it the way through boxes takes over (seconds), and only
    // if that refuses does the generic engine run again without a budget, as before.
    auto curved = [](const MixedSolid& m) { return hasPatchFaces(m) || !m.cyls.empty() || !m.sphs.empty() || !m.cones.empty() || !m.tori.empty(); };
    const bool wide = boxesFirst() && ((hasPatchFaces(Af) && curved(Bf)) || (hasPatchFaces(Bf) && curved(Af)));
    if (!high && !doubles && (wide || both || (hasPatchFaces(Af) && !Bf.tori.empty()) || (hasPatchFaces(Bf) && !Af.tori.empty()))) { MixedSolid r; if (budgetedGeneric(A, B, Af, Bf, op, r)) return r; }
    // (the generic engine also when no patch is left: the edges are still arcs named by patches)
    try { return booleanGeneric(Af, Bf, op); }
    catch (const BoolError& e) {
      // What the generic engine cannot do with patches: the second way, where the operands allow it. Its result has boxed vertices.
      if (e.stage != "unsupported" || !freeformBoolean()) throw;
      { MixedSolid r; if (prismWay(r)) return r; }
      MixedSolid r; bool done = false; std::string why;
      try { done = freeformBoolean()(A, B, op, r); } catch (const BoolError& e2) { why = e2.what(); }
      if (done) { ++g_engine.freeform; return r; }
      if (why.empty()) throw;
      throw BoolError("unsupported", std::string(e.what()) + " | the way through boxes: " + why);
    }
  }
  // (a torus against a curved surface: only the generic engine knows the kernel's torus, and turned it may not end
  // - torus against cone, both turned, ran past 60 s in the comparison with Rhino; the boxes take 3.4 s. Budget as above.)
  if ((!A.tori.empty() && (!B.tori.empty() || !B.cyls.empty() || !B.sphs.empty() || !B.cones.empty())) || (!B.tori.empty() && (!A.cyls.empty() || !A.sphs.empty() || !A.cones.empty()))) {
    MixedSolid r; if (budgetedGeneric(A, B, A, B, op, r)) return r;
  }
  // (large operands - by the number of faces, of any kind - go to the generic engine first: it looks only at the faces near the other operand)
  if ((int)(A.faces.size() + B.faces.size()) >= largeOperands()) {
    try { MixedSolid r = booleanGeneric(A, B, op); ++g_engine.genericFirst; return r; }
    catch (const BoolError& e) { if (e.stage == "input" || !A.tori.empty() || !B.tori.empty()) throw; ++g_engine.genericRefused; }  // (otherwise the special-purpose code gets its turn, and after it the error below; the count shows holes in the generic engine)
  }
  const bool times = std::getenv("GEONEL_TIMES") != nullptr; const auto ts = std::chrono::steady_clock::now();
  auto tsMs = [&] { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - ts).count(); };
  try { MixedSolid r = booleanSpecial(A, B, op); if (times) std::fprintf(stderr, "  [special] solved %10.1f ms (%zu + %zu faces)\n", tsMs(), A.faces.size(), B.faces.size()); return r; }
  catch (const BoolError& e) {
    if (times) std::fprintf(stderr, "  [special] refused %10.1f ms (%zu + %zu faces): %s: %s\n", tsMs(), A.faces.size(), B.faces.size(), e.stage.c_str(), e.what());
    if (e.stage == "input") throw;
    ++g_engine.fallbacks;
    const auto t0 = std::chrono::steady_clock::now();
    auto took = [&] { g_engine.fallbackMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); };
    try { MixedSolid r = booleanGeneric(A, B, op); took(); ++g_engine.solved; return r; }
    catch (const std::exception&) { took(); if (!A.tori.empty() || !B.tori.empty()) throw; }  // (with a torus only the generic engine can say why)
    throw;
  }
}
}  // namespace detail
using detail::canBeExact;   // (a result with boxed vertices that keeps its recipe ...)
using detail::madeExactly;  // (... made again with exact vertices by the exact engines)
namespace detail {
// (what the result is made of, where both operands are made of solids the NURBS side's Boolean takes: so that it can
// go that way later, against a solid of higher degree. Nothing is computed here but the operands' own forms.)
// (Between two solids on the kernel's own surfaces the forms are not made here: making a ball or a cone as a NURBS
// solid cost more than the Boolean itself - 2026-12-02, ball against ball: most of the time. The result keeps its
// recipe instead, and freeformExprOf makes the form from it when a later Boolean asks.)
#ifdef GEONEL_SELFX_AUDIT
void selfxAudit(const MixedSolid& r, const char* where);  // generic.hpp
#endif
inline void tagResult(const MixedSolid& A, const MixedSolid& B, Op op, MixedSolid& r) {
#ifdef GEONEL_SELFX_AUDIT
  selfxAudit(r, "boolean");
#endif
  if (!r.freeform && freeformTag()) {
    if (hasPatchFaces(A) || hasPatchFaces(B) || A.freeform || B.freeform) freeformTag()(A, B, op, r);
    else if (!r.recipe) r.recipe = std::make_shared<const MixedRecipe>(MixedRecipe{A, B, op});
  }
}
}  // namespace detail
inline MixedSolid boolean(const MixedSolid& A, const MixedSolid& B, Op op) {
  ++g_engine.calls;
  MixedSolid r = detail::booleanCore(A, B, op);
  detail::tagResult(A, B, op, r);
  return r;
}
bool booleanGenericPair(const MixedSolid& A, const MixedSolid& B, Op op1, Op op2, MixedSolid& r1, MixedSolid& r2);  // generic.hpp
// Two Booleans of the same two operands - boolean(A, B, op1) and boolean(A, B, op2), with the same results - where the
// generic engine can make both from one arrangement (booleanGenericPair). That is tried exactly where boolean() itself
// sends the operands to the generic engine first and unconditionally (large operands without NURBS patches, boxed
// vertices or a budget); everywhere else, and whenever the pair does not come out, the two are made one by one as
// before - so nothing is refused that was not refused before, and nothing is accepted on other grounds.
// GEONEL_NOPAIR=1: always one by one.
inline void booleanPair(const MixedSolid& A, const MixedSolid& B, Op op1, Op op2, MixedSolid& r1, MixedSolid& r2) {
  auto curved = [](const MixedSolid& m) { return !m.cyls.empty() || !m.sphs.empty() || !m.cones.empty(); };
  const bool plain = !hasBoxedVertices(A) && !hasBoxedVertices(B) && !hasPatchFaces(A) && !hasPatchFaces(B);
  const bool budget = (!A.tori.empty() && (!B.tori.empty() || curved(B))) || (!B.tori.empty() && curved(A));  // (as booleanCore)
  if (plain && !budget && !std::getenv("GEONEL_NOPAIR")) {
    MixedSolid a, b;
    if ((int)(A.faces.size() + B.faces.size()) >= largeOperands()) {
      if (booleanGenericPair(A, B, op1, op2, a, b)) {
        g_engine.calls += 2; g_engine.genericFirst += 2; ++g_engine.pairs;
        detail::tagResult(A, B, op1, a); detail::tagResult(A, B, op2, b);
        r1 = std::move(a); r2 = std::move(b); return;
      }
    } else {
      // Small operands: the special-purpose code first, for each operation, as in boolean(). Where it refuses both
      // (a special position it does not know), boolean() would send both to the generic engine: one arrangement.
      bool ok[2] = {false, false}, input = false;
      try { a = booleanSpecial(A, B, op1); ok[0] = true; } catch (const BoolError& e) { input = input || e.stage == "input"; }
      if (!input) try { b = booleanSpecial(A, B, op2); ok[1] = true; } catch (const BoolError& e) { input = input || e.stage == "input"; }
      if (!input && !ok[0] && !ok[1] && booleanGenericPair(A, B, op1, op2, a, b)) { ok[0] = ok[1] = true; g_engine.fallbacks += 2; g_engine.solved += 2; ++g_engine.pairs; }
      if (!input && (ok[0] || ok[1])) {  // (what did not come out goes the whole way of boolean(), and says there why)
        if (ok[0]) { ++g_engine.calls; detail::tagResult(A, B, op1, a); r1 = std::move(a); } else r1 = boolean(A, B, op1);
        if (ok[1]) { ++g_engine.calls; detail::tagResult(A, B, op2, b); r2 = std::move(b); } else r2 = boolean(A, B, op2);
        return;
      }
    }
  }
  r1 = boolean(A, B, op1); r2 = boolean(A, B, op2);
}
inline MixedSolid boolean(const Solid& A, const CylinderSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const CylinderSolid& A, const Solid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const MixedSolid& A, const Solid& B, Op op) { return boolean(A, toMixed(B), op); }
inline MixedSolid boolean(const Solid& A, const MixedSolid& B, Op op) { return boolean(toMixed(A), B, op); }
inline MixedSolid boolean(const MixedSolid& A, const CylinderSolid& B, Op op) { return boolean(A, toMixed(B), op); }
inline MixedSolid boolean(const CylinderSolid& A, const MixedSolid& B, Op op) { return boolean(toMixed(A), B, op); }
inline MixedSolid boolean(const CylinderSolid& A, const CylinderSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const Solid& A, const BallSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const BallSolid& A, const Solid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const MixedSolid& A, const BallSolid& B, Op op) { return boolean(A, toMixed(B), op); }
inline MixedSolid boolean(const BallSolid& A, const MixedSolid& B, Op op) { return boolean(toMixed(A), B, op); }
inline MixedSolid boolean(const BallSolid& A, const BallSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const BallSolid& A, const CylinderSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const CylinderSolid& A, const BallSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const Solid& A, const ConeSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const ConeSolid& A, const Solid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const MixedSolid& A, const ConeSolid& B, Op op) { return boolean(A, toMixed(B), op); }
inline MixedSolid boolean(const ConeSolid& A, const MixedSolid& B, Op op) { return boolean(toMixed(A), B, op); }
inline MixedSolid boolean(const ConeSolid& A, const ConeSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const ConeSolid& A, const CylinderSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const CylinderSolid& A, const ConeSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const ConeSolid& A, const BallSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }
inline MixedSolid boolean(const BallSolid& A, const ConeSolid& B, Op op) { return boolean(toMixed(A), toMixed(B), op); }

}  // namespace geonel::exact

#include "display.hpp"
#include "generic.hpp"
