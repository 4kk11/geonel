// tests_patch.cpp - faces on NURBS patches in the kernel's own solids (patch_solid.hpp; M5, the first step of the connection).
// The judge of the volume is the NURBS side's own integral (nurbs_solid.hpp: whole patches by Gauss quadrature over the
// square, caps by their vector area) - an implementation that shares nothing with volume(MixedSolid), which follows the
// boundary of every face in the patch's parameters. Faces cut inside a patch are checked by cutting the faces of a solid
// in two along curves in the square: the parts must add up to the same solid.
#include "geonel/exact/display.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/patch_solid.hpp"
#include "geonel/exact/patch_boolean.hpp"
#include "geonel/exact/nurbs_boolean.hpp"
#include "geonel/exact/nurbs_cut3.hpp"
#include "geonel/exact/nurbs_chart.hpp"
#include "geonel/exact/nurbs_point.hpp"
#include "geonel/exact/step.hpp"
#include "geonel/exact/step_trimmed.hpp"
#include "geonel/exact/nurbs_edgeon.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <functional>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static bool near(double a, double b, double eps = 1e-9) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const double PI = std::acos(-1.0);
static const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));

static NurbsCurve circleXZ(const Q& cx, const Q& cz, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(v3(cx + r * q(X[i]), q(0), cz + r * q(Y[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static NurbsCurve circleXY(const Q& cx, const Q& cy, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(v3(cx + r * q(X[i]), cy + r * q(Y[i]), q(0))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static NurbsCurve halfCircleXZ(const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 5; ++i) { p.push_back(v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), p, w);
}
static NurbsCurve polyline(const std::vector<V3>& p) {
  std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1));
  return NurbsCurve::make(1, k, p);
}
// a closed cubic B-spline in the plane z = 0 through a ring of control points (a free-form outline)
static NurbsCurve closedCubicXY(const std::vector<std::pair<Q, Q>>& ring) {
  // clamped cubic whose first and last control points coincide: closed, with a corner there
  std::vector<V3> p; for (auto [x, y] : ring) p.push_back(v3(x, y, q(0))); p.push_back(p.front());
  const int n = (int)p.size(); std::vector<Q> k;
  for (int i = 0; i < 4; ++i) k.push_back(q(0));
  for (int i = 1; i <= n - 4; ++i) k.push_back(q(i));
  for (int i = 0; i < 4; ++i) k.push_back(q(n - 3));
  return NurbsCurve::make(3, k, p);
}
static std::string refusal(const std::function<void()>& f) { try { f(); } catch (const BoolError& e) { return e.stage; } return "ok"; }

// Everything a converted solid must satisfy; returns its volume.
static double checkSolid(const char* name, const NurbsSolid& s, long long genus, double known = -1, double meshTol = 5e-3) {
  const MixedSolid m = toMixed(s); const MTopo t = analyze(m); const NTopo nt = analyze(s);
  const double v = volume(m), vn = volume(s);
  const DisplayMesh d = tessellate(m, 64); const double vm = meshVolume(d); const size_t gaps = meshGaps(d);
  std::printf("  %-40s faces %zu (on patches %zu) V=%zu E=%zu genus=%lld  vol %.10f  nurbs %.10f  mesh %.8f (%zu tris, gaps %zu)\n", name, t.F, m.patches.size(), t.V, t.E, t.genus, v, vn, vm, d.face.size(), gaps);
  CHECK(t.closed && t.manifold && t.genus == genus && t.S == nt.S && t.F == nt.F && t.E == nt.E);
  CHECK(t.V == nt.V);
  CHECK(near(v, vn, 1e-10));
  if (known >= 0) CHECK(near(v, known, 1e-10));
  CHECK(gaps == 0); CHECK(near(vm, v, meshTol)); CHECK(meshSound(m));
  { const DisplayMesh c = tessellate(m, 16); CHECK(meshGaps(c) == 0); const DisplayMesh f = tessellate(m, 128); CHECK(meshGaps(f) == 0 && std::fabs(meshVolume(f) - v) <= std::fabs(vm - v) + 1e-9); }
  return v;
}

// Cuts every face on a patch in two along a curve of the patch's square from its corner (0, 0) to its corner (1, 1):
// t = s^k (k = 1: the diagonal; other k: a curve). The curve becomes a named arc with a vertex in its middle; the two
// parts are faces on the same patch. Only patches whose four sides are all edges are cut.
static MixedSolid cutAlongDiagonals(const MixedSolid& in, const NurbsSolid& s, double k, int samples = 256) {
  MixedSolid m = in; std::vector<MFace> faces;
  for (const MFace& f : in.faces) {
    if (f.patch < 0 || f.loops.size() != 1 || f.loops[0].size() != 4) { faces.push_back(f); continue; }
    const BezierPatch& bp = in.patches[f.patch];
    // the loop runs 0,1,2,3 (outward) or 3,2,1,0 reversed (flipped): find the vertices at (0,0) and (1,1) from the parameters
    auto cornerOf = [&](const HalfEdge& e) { return patchParams(in, f.patch, e).front(); };
    int i00 = -1, i11 = -1;
    for (int i = 0; i < 4; ++i) { const auto st = cornerOf(f.loops[0][i]); if (st[0] == 0 && st[1] == 0) i00 = i; if (st[0] == 1 && st[1] == 1) i11 = i; }
    if (i00 < 0 || i11 < 0) { faces.push_back(f); continue; }
    const int va = f.loops[0][i00].from, vb = f.loops[0][i11].from;
    MixedSolid::ToricArc arc; arc.tor = -1; MixedSolid::OnPatch on; on.patch = f.patch;
    MixedSolid::SurfRef r; r.kind = 6; r.idx = f.patch; arc.through.push_back(r);
    for (int j = 0; j <= samples; ++j) {
      double sv = (double)j / samples, tv = std::pow(sv, k);
      if (va > vb) { sv = 1 - sv; tv = std::pow(sv, k); }  // stored from the vertex with the smaller number
      // the point in doubles through the exact evaluation at a nearby rational parameter would be overkill: plain doubles
      const auto pw = bp.power(); double h[4];
      for (int c = 0; c < 4; ++c) { h[c] = 0; for (int a = bp.du; a >= 0; --a) { double row = 0; for (int b = bp.dv; b >= 0; --b) row = row * tv + pw[c][a][b].toDouble(); h[c] = h[c] * sv + row; } }
      arc.pts.push_back({h[0] / h[3], h[1] / h[3], h[2] / h[3]}); on.st.push_back({sv, tv});
    }
    { MVertex mv; const Q half = q(1, 2); const V3 x = bp.eval(half, half); (void)x; const auto& pm = arc.pts[samples / 2]; for (int c = 0; c < 3; ++c) { mv.p[c] = pm[c]; mv.c[c] = AlgReal(Q(0)); } m.verts.push_back(mv); arc.mid = (int)m.verts.size() - 1; }
    arc.onPatch.push_back(on); m.torics.push_back(arc);
    HalfEdge d; d.kind = EKind::Toric; d.conic = (int)m.torics.size() - 1; d.mid = arc.mid;
    // loop: e[i00] ... up to the edge that ends in vb, then back along the diagonal; and the rest with the diagonal forward
    MFace f1 = f, f2 = f; f1.loops[0].clear(); f2.loops[0].clear();
    for (int i = i00; i != i11; i = (i + 1) % 4) f1.loops[0].push_back(f.loops[0][i]);
    d.from = vb; d.to = va; f1.loops[0].push_back(d);
    for (int i = i11; i != i00; i = (i + 1) % 4) f2.loops[0].push_back(f.loops[0][i]);
    d.from = va; d.to = vb; f2.loops[0].push_back(d);
    faces.push_back(f1); faces.push_back(f2);
  }
  (void)s; m.faces = faces; return m;
}

static void testKnown() {
  std::printf("[known solids, whole patches]\n");
  checkSolid("torus R=2 r=1/2", solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ), 1, 2 * PI * PI * 2 * 0.25);
  checkSolid("sphere r=3/2 (poles)", solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), 0, 4.0 / 3 * PI * 3.375);
  checkSolid("cylinder (revolved segment)", solidOfRevolution(polyline({v3(q(3, 2), q(0), q(-1)), v3(q(3, 2), q(0), q(2))}), O, EZ), 0, PI * 2.25 * 3);
  checkSolid("cone (revolved, apex on the axis)", solidOfRevolution(polyline({v3(q(0), q(0), q(2)), v3(q(1), q(0), q(0))}), O, EZ), 0, PI * 2 / 3);
  checkSolid("cylinder (extruded circle)", extrusionSolid(circleXY(q(1), q(-1), q(2)), v3(q(0), q(0), q(3))), 0, PI * 4 * 3);
  checkSolid("skew prism (extruded circle)", extrusionSolid(circleXY(q(0), q(0), q(1)), v3(q(1), q(2), q(3))), 0, PI * 3);
  checkSolid("box (extruded square)", extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5))), 0, 30);
  checkSolid("free-form outline, extruded", extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2))), 0);
  checkSolid("vase (revolved cubic profile)", solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ), 0);
}

static void testRefusals() {
  std::printf("[what does not know patches yet refuses]\n");
  const MixedSolid m = toMixed(solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ));
  Solid box = detail::makeBlock(v3(q(-1), q(-1), q(-1)), v3(q(2), q(0), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(2)));
  const MixedSolid B = toMixed(box);
  CHECK(refusal([&] { booleanSpecial(B, m, Op::Union); }) == "unsupported");   // the special-purpose arrangements
  CHECK(refusal([&] { offsetSolid(m, q(1, 10)); }) == "unsupported");
  CHECK(g_engine.fallbacks == 0);  // (refused at the door, not after an attempt of either engine)
  CHECK(hasPatchFaces(m) && !hasPatchFaces(B));
}

static void testCutFaces() {
  std::printf("[faces cut inside a patch: the parts add up]\n");
  struct Ex { const char* name; NurbsSolid s; };
  std::vector<Ex> exs;
  exs.push_back({"torus", solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ)});
  exs.push_back({"extruded circle", extrusionSolid(circleXY(q(1), q(-1), q(2)), v3(q(1), q(0), q(3)))});
  exs.push_back({"vase", solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ)});
  for (const Ex& ex : exs) {
    const MixedSolid whole = toMixed(ex.s); const double v = volume(whole); const MTopo t0 = analyze(whole);
    for (double k : {1.0, 2.0, 0.5}) {
      const MixedSolid cut = cutAlongDiagonals(whole, ex.s, k); const MTopo t = analyze(cut); const double vc = volume(cut);
      const DisplayMesh d = tessellate(cut, 64);
      std::printf("  %-18s t = s^%.1f: faces %zu -> %zu, vol %.10f (whole %.10f, diff %.1e), mesh %.8f gaps %zu\n", ex.name, k, t0.F, t.F, vc, v, vc - v, meshVolume(d), meshGaps(d));
      CHECK(t.closed && t.manifold && t.genus == t0.genus && t.F > t0.F);
      CHECK(near(vc, v, 1e-8));  // (the cut is a polyline in the square: the two parts overlap or gap by the same sliver, which cancels; what is left is the quadrature)
      CHECK(meshGaps(d) == 0 && near(meshVolume(d), v, 3e-3));
      // each part alone: the volume integrand of the two parts of one patch adds up to the patch's
      double parts = 0; MixedSolid one = cut;
      for (const MFace& f : cut.faces) { one.faces = {f}; if (f.patch >= 0) parts += volume(one); }
      double wholeParts = 0; one = whole;
      for (const MFace& f : whole.faces) { one.faces = {f}; if (f.patch >= 0) wholeParts += volume(one); }
      CHECK(near(parts, wholeParts, 1e-8));
    }
  }
}

static void testRandom() {
  std::printf("[random outlines and profiles against the NURBS side's volume]\n");
  std::mt19937 rng(20261130); int n = 0; double worst = 0, worstMesh = 0;
  auto ri = [&](int lo, int hi) { return (long long)std::uniform_int_distribution<int>(lo, hi)(rng); };
  for (int it = 0; it < 40; ++it) {
    NurbsSolid s;
    try {
      if (it % 2 == 0) {  // a star-shaped ring of control points, extruded along a random direction
        const int m = (int)ri(4, 7); std::vector<std::pair<Q, Q>> ring;
        for (int i = 0; i < m; ++i) { const double a = 2 * PI * i / m; const long long r = ri(4, 9); ring.push_back({q((long long)std::llround(r * std::cos(a) * 4), 4), q((long long)std::llround(r * std::sin(a) * 4), 4)}); }
        s = extrusionSolid(closedCubicXY(ring), v3(q(ri(-3, 3), 2), q(ri(-3, 3), 2), q(ri(2, 6))));
      } else {  // a profile to the right of the axis, turned round it
        const int m = (int)ri(4, 6); std::vector<V3> p; std::vector<Q> k;
        for (int i = 0; i < m; ++i) p.push_back(v3(q(ri(1, 8), 2), q(0), q(2 * i + ri(0, 1))));
        for (int i = 0; i < 4; ++i) k.push_back(q(0));
        for (int i = 1; i <= m - 4; ++i) k.push_back(q(i));
        for (int i = 0; i < 4; ++i) k.push_back(q(m - 3));
        s = solidOfRevolution(NurbsCurve::make(3, k, p), O, EZ);
      }
    } catch (const BoolError&) { continue; }
    const MixedSolid m = toMixed(s); const MTopo t = analyze(m); const NTopo nt = analyze(s);
    const double v = volume(m), vn = volume(s); const DisplayMesh d = tessellate(m, 48);
    CHECK(t.closed && t.manifold && t.genus == nt.genus && t.F == nt.F && t.E == nt.E && t.V == nt.V);
    CHECK(near(v, vn, 1e-9)); CHECK(meshGaps(d) == 0); CHECK(near(meshVolume(d), v, 2e-2));
    const MixedSolid cut = cutAlongDiagonals(m, s, 1.0 + 0.25 * (it % 5)); CHECK(analyze(cut).closed && near(volume(cut), v, 1e-7));
    worst = std::max(worst, std::fabs(v - vn) / std::max(1.0, vn)); worstMesh = std::max(worstMesh, std::fabs(meshVolume(d) - v) / std::max(1.0, v)); ++n;
  }
  std::printf("  %d solids, worst volume difference %.2e (relative), worst mesh difference %.2e\n", n, worst, worstMesh);
  CHECK(n >= 30);
}


// ---------------------------------------------------------------- arcs from elsewhere in an arrangement (cad.hpp)
// The judge is the arrangement itself with the curve given as a polynomial: one curve of an ordinary arrangement is
// taken out and handed back as arcs from elsewhere - its pieces, with their end vertices and a height function read off
// the ordinary arrangement. Everything the arrangement puts out must come out the same: faces, pieces, the order of the
// arcs in every slab, the piece ends around every vertex.
static BiPoly bX() { return BiPoly::X(); }
static BiPoly bY() { return BiPoly::Y(); }
static BiPoly bK(long long a, long long b = 1) { return BiPoly::constant(q(a, b)); }
static BiPoly circ(Q cx, Q cy, Q r) { return (bX() - BiPoly::constant(cx)) * (bX() - BiPoly::constant(cx)) + (bY() - BiPoly::constant(cy)) * (bY() - BiPoly::constant(cy)) - BiPoly::constant(r * r); }
struct ForeignCheck { bool same = false; int faces = 0, arcs = 0; std::string error; bool touching = false, endOnCurve = false; };
// what a vertex sees: for each piece end around it, (the other end, which end, vertical?) - and per slab the pieces from below
static std::vector<std::vector<std::array<int, 3>>> signature(const Cad& c) {
  std::vector<std::vector<std::array<int, 3>>> sig;
  for (size_t v = 0; v < c.rot.size(); ++v) { sig.emplace_back(); for (const CadEnd& e : c.rot[v]) { const CadPiece& p = c.pieces[e.piece]; sig.back().push_back({e.atE ? p.vS : p.vE, e.atE ? 1 : 0, p.curve < 0 ? 1 : 0}); } }
  for (const CadSlab& sl : c.slabs) { sig.emplace_back(); for (int pc : sl.order) sig.back().push_back({c.pieces[pc].vS, c.pieces[pc].vE, 0}); }
  return sig;
}
// mergeAt >= 0: the mergeAt-th vertex that only the foreign curve and one other curve pass through is left out, and the two
// arcs of the foreign curve that end there are handed over as one (a caller that missed a crossing)
static ForeignCheck foreignAgainstPolynomial(const std::vector<BiPoly>& cs, int j, long long w, int mergeAt = -1) {
  ForeignCheck out;
  Cad a; a.curves = cs; a.setWindow(q(-w), q(w), q(-w), q(w)); computeVertices(a); a.build();
  Cad b; for (size_t i = 0; i < cs.size(); ++i) if ((int)i != j) b.curves.push_back(cs[i]);
  b.setWindow(q(-w), q(w), q(-w), q(w)); b.verts = a.verts;
  // the height of piece pc of a above x: its rank among its curve's arcs in the slab of x
  auto heightOf = [&a, j](int pc) {
    return [&a, j, pc](const Q& x) {
      int s = 0; while (s + 1 < (int)a.slabs.size() && a.walls[s + 1].cmp(x) <= 0) ++s;
      for (size_t pos = 0; pos < a.slabs[s].order.size(); ++pos) if (a.slabs[s].order[pos] == pc) return a.arcAt(j, a.slabs[s].rank[pos], x);
      throw std::logic_error("the piece does not cross this slab");
    };
  };
  std::vector<int> fp; for (int pc = 0; pc < (int)a.pieces.size(); ++pc) if (a.pieces[pc].curve == j) fp.push_back(pc);
  int drop = -1;
  if (mergeAt >= 0) {
    int cnt = 0;
    for (int v = 0; v < (int)a.verts.size() && drop < 0; ++v) {
      if (a.through[v].size() != 2 || (a.through[v][0] != j && a.through[v][1] != j)) continue;
      int l = 0, r = 0; for (int pc : fp) { l += a.pieces[pc].vE == v; r += a.pieces[pc].vS == v; }
      if (l == 1 && r == 1 && a.rot[v].size() == 4 && cnt++ == mergeAt) drop = v;  // (a plain crossing: one arc of each curve on either side)
    }
    if (drop < 0) { out.error = "none"; return out; }
    // around the point the two curves alternate (they cross) or not (they touch without crossing)
    const auto& R = a.rot[drop]; out.touching = a.pieces[R[0].piece].curve == a.pieces[R[3].piece].curve;
  }
  for (int pc : fp) {
    CadForeign f; f.vS = a.pieces[pc].vS; f.vE = a.pieces[pc].vE; f.yAt = heightOf(pc);
    if (drop >= 0 && f.vS == drop) continue;  // (the right part is handed over with the left one)
    if (drop >= 0 && f.vE == drop) {
      int right = -1; for (int p2 : fp) if (a.pieces[p2].vS == drop) right = p2;
      f.vE = a.pieces[right].vE;
      const int other = a.through[drop][0] == j ? a.through[drop][1] : a.through[drop][0];  // (an end of the merged arc on the curve it crosses: see testForeignArcs)
      for (int v : {f.vS, f.vE}) if (std::find(a.through[v].begin(), a.through[v].end(), other) != a.through[v].end()) out.endOnCurve = true;
      auto hl = heightOf(pc), hr = heightOf(right); const AlgReal xd = a.verts[drop].xw;
      f.yAt = [hl, hr, xd](const Q& x) { return xd.cmp(x) > 0 ? hl(x) : hr(x); };
    }
    b.foreign.push_back(f); ++out.arcs;
  }
  if (drop >= 0) {  // the vertex itself goes too (the last one takes its place; nothing else refers to numbers here but the foreign arcs)
    const int last = (int)b.verts.size() - 1;
    for (CadForeign& f : b.foreign) { if (f.vS == last) f.vS = drop; if (f.vE == last) f.vE = drop; }
    b.verts[drop] = b.verts[last]; b.verts.pop_back();
  }
  try { b.build(); } catch (const CadError& e) { out.error = e.what(); return out; }
  out.faces = b.countFaces();
  out.same = drop < 0 && out.faces == a.countFaces() && b.pieces.size() == a.pieces.size() && signature(a) == signature(b);
  // the height function is what pointOn and gapPoint use: a point on every foreign piece lies on the curve
  for (int pc = 0; pc < (int)b.pieces.size() && drop < 0; ++pc) if (b.pieces[pc].curve >= (int)b.curves.size()) { const Pt2 pt = b.pointOn(pc); if (signAt(cs[j], pt.x, pt.y) != 0) out.same = false; }
  return out;
}

static void testForeignArcs() {
  std::printf("[arcs from elsewhere in an arrangement: against the same curve given as a polynomial]\n");
  const BiPoly X = bX(), Y = bY();
  const BiPoly c1 = circ(q(0), q(0), q(1)), lem = (X * X + Y * Y) * (X * X + Y * Y) - bK(2) * (X * X - Y * Y);
  struct Ex { const char* name; std::vector<BiPoly> cs; };
  std::vector<Ex> exs = {
    {"a circle alone", {c1}},
    {"two crossing circles", {c1, circ(q(1), q(0), q(1))}},
    {"circles touching from outside", {c1, circ(q(2), q(0), q(1))}},
    {"circles touching from inside", {c1, circ(q(1, 2), q(0), q(1, 4))}},
    {"three circles through one point", {c1, circ(q(2), q(0), q(1)), circ(q(1), q(1), q(1))}},
    {"a line through a circle", {c1, Y - X}},
    {"a tangent line", {c1, Y - bK(1)}},
    {"three lines through one point", {Y - X, Y + X, Y}},
    {"a node and a circle", {Y * Y - X * X * (X + bK(1)), c1}},
    {"a cusp and a line", {Y * Y - X * X * X, Y - X + bK(1, 2)}},
    {"a lemniscate and a circle", {lem, c1}},
    {"a parabola and a cubic", {Y - X * X, Y - X * X * X}},
  };
  int runs = 0, arcs = 0;
  for (const Ex& ex : exs) for (int j = 0; j < (int)ex.cs.size(); ++j) {
    const ForeignCheck r = foreignAgainstPolynomial(ex.cs, j, 3);
    CHECK(r.same); ++runs; arcs += r.arcs;
    if (!r.same) std::printf("    %s, curve %d as arcs from elsewhere: %s (faces %d)\n", ex.name, j, r.error.empty() ? "a different arrangement" : r.error.c_str(), r.faces);
  }
  // with a vertical line that is a curve, and a clipped one (the arcs from elsewhere pass where the line is not there)
  {
    Cad a; a.curves = {c1, circ(q(1), q(0), q(1))}; a.setWindow(q(-3), q(3), q(-3), q(3)); a.verticals.push_back(AlgReal(q(1, 2))); computeVertices(a); a.build();
    Cad b; b.curves = {c1}; b.setWindow(q(-3), q(3), q(-3), q(3)); b.verticals.push_back(AlgReal(q(1, 2))); b.verts = a.verts;
    for (int pc = 0; pc < (int)a.pieces.size(); ++pc) if (a.pieces[pc].curve == 1) {
      CadForeign f; f.vS = a.pieces[pc].vS; f.vE = a.pieces[pc].vE;
      f.yAt = [&a, pc](const Q& x) { int s = 0; while (s + 1 < (int)a.slabs.size() && a.walls[s + 1].cmp(x) <= 0) ++s; for (size_t pos = 0; pos < a.slabs[s].order.size(); ++pos) if (a.slabs[s].order[pos] == pc) return a.arcAt(1, a.slabs[s].rank[pos], x); throw std::logic_error("not in this slab"); };
      b.foreign.push_back(f);
    }
    b.build(); CHECK(b.countFaces() == a.countFaces() && b.pieces.size() == a.pieces.size() && signature(a) == signature(b)); ++runs;
  }
  // random arrangements on a coarse grid (tangencies and common points are frequent), every curve in turn
  std::mt19937 rng(4711); int rnds = 0, triedR = 0, caughtR = 0, touchR = 0, touchCaughtR = 0, blind = 0;
  auto rnd = [&](int lo, int hi) { return (long long)(lo + (int)(rng() % (unsigned)(hi - lo + 1))); };
  for (int it = 0; it < 30; ++it) {
    std::vector<BiPoly> cs; const int k = 2 + it % 3;
    for (int i = 0; i < k; ++i) {
      const int kind = (int)rnd(0, 5);
      if (kind <= 2) cs.push_back(circ(q(rnd(-2, 2), 2), q(rnd(-2, 2), 2), q(rnd(1, 6), 2)));
      else if (kind == 3) { Q a = q(rnd(-2, 2)), b = q(rnd(-2, 2)); if (a.sign() == 0 || b.sign() == 0) { a = q(1); b = q(2); } cs.push_back(BiPoly::constant(a) * X + BiPoly::constant(b) * Y - bK(rnd(-2, 2))); }
      else if (kind == 4) cs.push_back(Y * Y * bK(rnd(1, 2)) - X * X * (X + bK(rnd(-1, 1))) + bK(rnd(0, 1)) * Y);
      else cs.push_back((X * X + Y * Y) * (X * X + Y * Y) - bK(rnd(1, 3)) * (X * X - Y * Y) + bK(rnd(0, 1)) * X);
    }
    bool ok = true;
    for (size_t i = 0; i < cs.size() && ok; ++i) { if (contentX(cs[i]).deg() >= 1 || !isConstant(biGcd(cs[i], cs[i].dY()))) ok = false; for (size_t i2 = 0; i2 < i; ++i2) if (!isConstant(biGcd(cs[i], cs[i2]))) ok = false; }
    if (!ok) continue;
    for (int j = 0; j < k; ++j) { const ForeignCheck r = foreignAgainstPolynomial(cs, j, 4); CHECK(r.same); if (!r.same) std::printf("    random %d, curve %d: %s\n", it, j, r.error.empty() ? "a different arrangement" : r.error.c_str()); ++rnds; arcs += r.arcs; }
    for (int j = 0; j < k; ++j) for (int m = 0; m < 3; ++m) {
      const ForeignCheck r = foreignAgainstPolynomial(cs, j, 4, m);
      if (r.error == "none") break;
      if (r.touching) { ++touchR; if (!r.error.empty()) ++touchCaughtR; continue; }
      ++triedR; if (!r.error.empty()) ++caughtR; else if (r.endOnCurve) ++blind; else std::printf("    missed: random %d curve %d crossing %d\n", it, j, m);
    }
  }
  // A caller that misses a crossing (hands over two arcs as one, without the vertex between them): refused - the order
  // of the arcs at the walls, or the sign of the other curve's polynomial along the arc, shows it. The one blind spot:
  // the merged arc ends ON the curve it crosses, and the crossing lies between that end and the nearest sample line
  // (no sign and no order is known in between). Those are counted apart; every other left-out crossing must be refused.
  // The net is a net: that all common points are vertices stays the caller's duty (it computes them exactly).
  // A point where the two curves touch without crossing changes neither: left out, it is refused only when something
  // else gives it away (counted, not required). The cells on either side of such a point lie between the same two
  // curves, so what is lost is the vertex, not a distinction between cells.
  int tried = 0, caught = 0;
  for (const Ex& ex : exs) for (int j = 0; j < (int)ex.cs.size(); ++j) for (int m = 0; m < 4; ++m) {
    const ForeignCheck r = foreignAgainstPolynomial(ex.cs, j, 3, m);
    if (r.error == "none") break;
    if (r.touching) { ++touchR; if (!r.error.empty()) ++touchCaughtR; continue; }
    ++tried; if (!r.error.empty()) ++caught; else if (r.endOnCurve) ++blind;
  }
  std::printf("  %d known and %d random arrangements with one curve as arcs from elsewhere (%d arcs): all the same as with the polynomial\n", runs, rnds, arcs);
  std::printf("  a crossing left out by the caller: %d of %d refused in the known arrangements, %d of %d in the random ones\n", caught, tried, caughtR, triedR);
  std::printf("  a touching point left out: %d of %d refused\n", touchCaughtR, touchR);
  std::printf("  not refused, the merged arc ending on the curve it crosses (the blind spot): %d\n", blind);
  CHECK(rnds >= 40 && tried >= 10 && triedR >= 40); CHECK(caught + caughtR + blind == tried + triedR); CHECK(blind <= 4);
  // refusals of malformed input
  {
    Cad b; b.curves = {}; b.setWindow(q(-1), q(1), q(-1), q(1)); computeVertices(b);
    CadForeign f; f.vS = 0; f.vE = 0; f.yAt = [](const Q&) { return AlgReal(Q(0)); }; b.foreign.push_back(f);
    bool threw = false; try { b.build(); } catch (const CadError&) { threw = true; } CHECK(threw);
  }
}


// ---------------------------------------------------------------- Booleans: a solid with faces on NURBS patches and a planar solid
// Judges: (1) the same shape as a solid of the kernel's own surfaces (an analytic torus, a cylinder) through the engine
// as it was before - only the representation of the curved faces differs; (2) the NURBS side's own volume inside a box
// (nurbs_cut3.hpp: classification of the patches' cells and an integral over them - no arrangement on the planes, no
// faces); (3) identities between the results, which are operands of further Booleans.
static double vol0(const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); }
// (the result of boolean() made again by the exact engines - boolean() itself goes the way through boxes first where
// both ways take a pair, and its result keeps the recipe: the exact way must stay open behind it)
static MixedSolid exactOf(const MixedSolid& m) { MixedSolid e; const bool ok = canBeExact(m) && madeExactly(m, e); CHECK(ok); if (ok) CHECK(!hasBoxedVertices(e)); return ok ? e : m; }
static MixedSolid boxQ(Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); }
struct BoolStats { int runs = 0, refused = 0; double worst = 0, seconds = 0; };
// one Boolean of a patch solid and a planar solid: sound, and with the volume `ref` (when >= 0)
static MixedSolid checkedBoolean(const char* what, const MixedSolid& A, const MixedSolid& B, Op op, double ref, double tol, BoolStats& st, long long genus = -2) {
  const auto t0 = std::chrono::steady_clock::now(); MixedSolid R;
  try { R = boolean(A, B, op); } catch (const std::exception& e) { ++st.refused; std::printf("    %s: %s\n", what, e.what()); CHECK(false); return R; }
  st.seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); ++st.runs;
  const MTopo t = analyze(R); const double v = vol0(R);
  CHECK(t.closed && t.manifold);
  if (!R.faces.empty()) { const DisplayMesh d = tessellate(R, 48); CHECK(meshGaps(d) == 0); CHECK(std::fabs(meshVolume(d) - v) <= 2e-2 * std::max(1.0, v)); }
  if (ref >= 0) { CHECK(near(v, ref, tol)); st.worst = std::max(st.worst, std::fabs(v - ref) / std::max(1.0, std::fabs(ref))); if (!near(v, ref, tol)) std::printf("    %s: volume %.10f, expected %.10f\n", what, v, ref); }
  if (genus > -2) { CHECK(t.genus == genus); if (t.genus != genus) std::printf("    %s: genus %lld, expected %lld\n", what, t.genus, genus); }
  for (const MFace& f : R.faces) if (f.patch >= 0) CHECK(f.patch < (int)R.patches.size() && !f.loops.empty());
  return R;
}
static void againstTwin(const char* name, const MixedSolid& A, const MixedSolid& twin, const std::vector<MixedSolid>& boxes, double tol, BoolStats& st) {
  const double vA = volume(A);
  for (size_t i = 0; i < boxes.size(); ++i) {
    const MixedSolid& B = boxes[i]; char what[96];
    double vi = 0, vd = 0;
    for (int o = 0; o < 4; ++o) {
      const Op op = o == 0 ? Op::Intersection : o == 1 ? Op::Difference : o == 2 ? Op::Union : Op::Difference; const bool swap = o == 3;
      std::snprintf(what, sizeof what, "%s, box %zu, %s", name, i, o == 0 ? "A * B" : o == 1 ? "A - B" : o == 2 ? "A + B" : "B - A");
      const MixedSolid T = swap ? boolean(B, twin, op) : boolean(twin, B, op);
      // (the genus too - unless the twin's result has a face without boundary, a whole torus: analyze() gives such a solid a formal genus)
      const MTopo tt = analyze(T); const long long g = tt.bare == 0 ? tt.genus : -2;
      const MixedSolid R = swap ? checkedBoolean(what, B, A, op, vol0(T), tol, st, g) : checkedBoolean(what, A, B, op, vol0(T), tol, st, g);
      if (o == 0) vi = vol0(R); if (o == 1) vd = vol0(R);
    }
    CHECK(near(vi + vd, vA, 1e-8));  // (A * B) and (A - B) make up A
  }
}

static void testBooleanPlanar() {
  std::printf("[Booleans: faces on NURBS patches against planar solids]\n");
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  BoolStats st;
  {  // a torus as 16 rational patches, and the kernel's own torus
    const MixedSolid A = toMixed(solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ)), T = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1, 2)}});
    againstTwin("torus", A, T, {
      boxQ(q(1, 3), q(-3), q(-1), q(3), q(3), q(1)),            // a plane across the tube
      boxQ(q(0), q(-3), q(-1), q(3), q(3), q(1)),               // ... through the sides that patches share (half of the torus)
      boxQ(q(-3), q(-3), q(0), q(3), q(3), q(1)),               // the level plane through the middle of the tube
      boxQ(q(-3), q(-3), q(1, 4), q(3), q(3), q(1)),            // a level plane: parameter lines at an irrational parameter
      boxQ(q(1, 3), q(1, 5), q(-1), q(3), q(3), q(1, 7)),       // three planes, a corner inside the tube
      boxQ(q(1), q(-1, 2), q(-1, 4), q(3), q(1, 2), q(1, 4)),   // a bar through the tube
      boxQ(q(7, 4), q(-1, 8), q(-1, 8), q(9, 4), q(1, 8), q(1, 8)),  // a box inside the tube (a cavity)
      boxQ(q(1, 3), q(1, 5), q(1, 2), q(3), q(3), q(2)),        // a box standing on the top circle (contact along a curve)
      boxQ(q(2), q(-3), q(-1), q(3), q(3), q(1)),               // a plane through the centre circle of the tube
      boxQ(q(5), q(5), q(5), q(6), q(6), q(6)),                 // apart
      boxQ(q(-3), q(-3), q(-1), q(3), q(3), q(1)),              // the torus inside the box
    }, 1e-6, st);
    // a skew block (planes in general position)
    const MixedSolid S = toMixed(detail::makeBlock(v3(q(1, 2), q(-2), q(-1)), v3(q(3), q(1), q(0)), v3(q(-1), q(4), q(1, 2)), v3(q(1, 3), q(0), q(2))));
    againstTwin("torus, skew block", A, T, {S}, 1e-6, st);
    // chains: results as operands
    const MixedSolid B1 = boxQ(q(1, 3), q(-3), q(-1), q(3), q(3), q(1)), B2 = boxQ(q(-3), q(1, 5), q(-1), q(3), q(3), q(1)), B3 = boxQ(q(-3), q(-3), q(-1, 8), q(3), q(3), q(1));
    const MixedSolid r1 = checkedBoolean("chain 1", A, B1, Op::Difference, vol0(boolean(T, B1, Op::Difference)), 1e-6, st);
    const MixedSolid t1 = boolean(T, B1, Op::Difference);
    const MixedSolid r2 = checkedBoolean("chain 2", r1, B2, Op::Intersection, vol0(boolean(t1, B2, Op::Intersection)), 1e-6, st);
    const MixedSolid t2 = boolean(t1, B2, Op::Intersection);
    const MixedSolid r3 = checkedBoolean("chain 3", r2, B3, Op::Difference, vol0(boolean(t2, B3, Op::Difference)), 1e-6, st);
    checkedBoolean("chain 4 (the first box back)", r1, B1, Op::Intersection, 0, 1e-9, st);
    (void)r3;
    // what was cut off, put back: the union of the two parts is the torus again (as a volume)
    const MixedSolid in = boolean(A, B1, Op::Intersection);
    CHECK(near(vol0(r1) + vol0(in), volume(A), 1e-8));
  }
  {  // a cylinder as an extruded rational circle (four patches and two caps), and the kernel's own cylinder
    const MixedSolid A = toMixed(extrusionSolid(circleXY(q(1), q(-1), q(2)), v3(q(0), q(0), q(3)))), C = toMixed(CylinderSolid{Cylinder{v3(q(1), q(-1), q(0)), EZ, q(4)}, q(0), q(3)});
    againstTwin("cylinder", A, C, {
      boxQ(q(0), q(-4), q(1), q(4), q(4), q(2)),               // through the wall, between the caps
      boxQ(q(1, 3), q(-1, 2), q(-1), q(5), q(5), q(4)),        // through both caps
      boxQ(q(1, 3), q(-1, 2), q(1, 2), q(5), q(5), q(5, 2)),   // a corner inside
      boxQ(q(0), q(-2), q(0), q(2), q(0), q(3)),               // inside, flush with both caps
      boxQ(q(1), q(-1), q(0), q(3), q(1), q(3)),               // two planes through the axis: along the sides of the patches, and flush caps
      boxQ(q(1), q(-4), q(-1), q(4), q(4), q(4)),              // one plane through the axis
      boxQ(q(-1), q(-3), q(0), q(3), q(1), q(3)),              // the circumscribed box: four planes touch along sides of the patches
      boxQ(q(-4), q(-4), q(3), q(4), q(4), q(5)),              // on top of the cap (face to face)
      boxQ(q(-4), q(-4), q(2), q(4), q(4), q(5)),              // a slab over the top
    }, 1e-9, st);
    const MixedSolid B1 = boxQ(q(1, 3), q(-1, 2), q(1, 2), q(5), q(5), q(5, 2)), B2 = boxQ(q(-4), q(-4), q(1), q(2), q(0), q(4));
    const MixedSolid r1 = boolean(A, B1, Op::Difference), c1 = boolean(C, B1, Op::Difference);
    checkedBoolean("cylinder chain: (A - B1) * B2", r1, B2, Op::Intersection, vol0(boolean(c1, B2, Op::Intersection)), 1e-9, st);
    checkedBoolean("cylinder chain: (A * B1) + B2", boolean(A, B1, Op::Intersection), B2, Op::Union, vol0(boolean(boolean(C, B1, Op::Intersection), B2, Op::Union)), 1e-9, st);
    (void)EX; (void)EY;
    // arcs on patches are joined again after a Boolean: the circumscribed box put on and taken off leaves the cylinder
    // with its 8 vertices and 12 edges (they used to pile up: 60 vertices on these 6 faces)
    { const MixedSolid Bc = boxQ(q(-1), q(-3), q(0), q(3), q(1), q(3)), back = boolean(boolean(A, Bc, Op::Intersection), boxQ(q(0), q(-2), q(1), q(2), q(0), q(2)), Op::Union);
      const MTopo t = analyze(back); CHECK(t.closed && t.F == 6 && t.V == 8 && t.E == 12 && near(vol0(back), volume(A), 1e-10)); }
    // a longer chain: six cuts one after another, each result the next operand; the kernel's own cylinder alongside
    { MixedSolid r = A, c = C; size_t maxV = 0;
      const std::vector<MixedSolid> cuts = {boxQ(q(2), q(-4), q(1), q(4), q(4), q(2)), boxQ(q(-4), q(-1, 2), q(-1), q(4), q(0), q(4)), boxQ(q(-2), q(-4), q(5, 2), q(1, 3), q(4), q(4)),
                                            boxQ(q(1, 2), q(-5, 2), q(-1), q(3, 2), q(-3, 2), q(4)), boxQ(q(-4), q(-4), q(-1), q(4), q(-2), q(1, 2)), boxQ(q(-1, 3), q(-4), q(1, 4), q(1, 4), q(4), q(1))};
      for (size_t i = 0; i < cuts.size(); ++i) {
        c = boolean(c, cuts[i], Op::Difference); char what[64]; std::snprintf(what, sizeof what, "cylinder, cut %zu of a chain", i + 1);
        r = checkedBoolean(what, r, cuts[i], Op::Difference, vol0(c), 1e-9, st, analyze(c).genus); maxV = std::max(maxV, analyze(r).V);
      }
      std::printf("  a chain of %zu cuts: %zu faces, %zu vertices at the end (at most %zu on the way)\n", cuts.size(), analyze(r).F, analyze(r).V, maxV);
      CHECK(maxV < 150); }
  }
  {  // patches with a pole (a side collapsed to a point): a sphere as 8 patches, a cone turned round its axis; the kernel's own ball and cone
    const MixedSolid A = toMixed(solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ)), S = toMixed(BallSolid{Sphere{O, q(9, 4)}});
    againstTwin("sphere", A, S, {
      boxQ(q(1, 3), q(-3), q(-3), q(3), q(3), q(3)),            // a plane across
      boxQ(q(1, 3), q(1, 5), q(1, 7), q(3), q(3), q(3)),        // a corner inside
      boxQ(q(0), q(-3), q(-3), q(3), q(3), q(3)),               // through both poles, along the sides of the patches
      boxQ(q(-1, 2), q(-1, 2), q(0), q(1, 2), q(1, 2), q(3)),   // a column over the north pole (the pole inside the box)
      boxQ(q(-3), q(-3), q(1, 2), q(3), q(3), q(3)),            // a cap
      boxQ(q(0), q(0), q(0), q(3), q(3), q(3)),                 // an octant: three planes through the centre, the poles and the seams
      boxQ(q(-3), q(-3), q(3, 2), q(3), q(3), q(3)),            // a box standing on the north pole (touching in a point)
    }, 1e-6, st);
    const MixedSolid B1 = boxQ(q(1, 3), q(1, 5), q(1, 7), q(3), q(3), q(3)), B2 = boxQ(q(-3), q(-3), q(-1, 3), q(3), q(3), q(3));
    checkedBoolean("sphere chain: (A - B1) * B2", boolean(A, B1, Op::Difference), B2, Op::Intersection, vol0(boolean(boolean(S, B1, Op::Difference), B2, Op::Intersection)), 1e-6, st);
    const MixedSolid K = toMixed(solidOfRevolution(polyline({v3(q(0), q(0), q(2)), v3(q(1), q(0), q(0))}), O, EZ)), KC = toMixed(ConeSolid{Cone{v3(q(0), q(0), q(2)), v3(q(0), q(0), q(-1)), q(1, 4)}, q(0), q(2)});
    CHECK(near(volume(K), volume(KC), 1e-10));
    againstTwin("cone", K, KC, {
      boxQ(q(1, 5), q(-3), q(-1), q(3), q(3), q(3)),            // a plane beside the axis (a hyperbola on the kernel's cone)
      boxQ(q(-3), q(-3), q(1), q(3), q(3), q(3)),               // the tip
      boxQ(q(0), q(-3), q(-1), q(3), q(3), q(3)),               // through the axis (the apex on the plane)
      boxQ(q(-1, 4), q(-1, 4), q(-1), q(1, 4), q(1, 4), q(3)),  // a column down the axis
      boxQ(q(1, 5), q(1, 7), q(1, 3), q(3), q(3), q(3)),        // a corner inside
    }, 1e-6, st);
  }
  {  // flat patches: a box as an extruded square (four flat patches and two caps), and the planar kernel's box. A flat
     // patch is a planar face for the Boolean, so faces flush with the other solid's are two faces on one plane.
    const MixedSolid A = toMixed(extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)))), T = boxQ(q(0), q(0), q(0), q(2), q(3), q(5));
    { Plane pl; CHECK(flatPatchPlane(A.patches[0], pl)); const MixedSolid Af = withFlatPatchesAsPlanes(A); CHECK(!hasPatchFaces(Af) && Af.faces.size() == A.faces.size() && near(volume(Af), 30, 1e-12)); }
    againstTwin("box of flat patches", A, T, {
      boxQ(q(1), q(0), q(1), q(4), q(2), q(4)),   // flush on one side
      boxQ(q(1), q(1), q(1), q(4), q(4), q(6)),   // a corner inside
      boxQ(q(0), q(0), q(0), q(2), q(3), q(5)),   // the same box
      boxQ(q(2), q(0), q(0), q(4), q(3), q(5)),   // face to face
      toMixed(BallSolid{Sphere{v3(q(2), q(3), q(5)), q(4)}}),  // a ball about a corner
    }, 1e-10, st);
  }
  std::printf("  %d Booleans against the same shape on the kernel's own surfaces: worst volume difference %.1e (relative), %d refused, %.1f s\n", st.runs, st.worst, st.refused, st.seconds);
  CHECK(st.refused == 0 && st.runs >= 150);

  // free-form shapes: no twin. The volume inside a box from the NURBS side, and the identities.
  BoolStats sf; int boxes = 0;
  struct Ex { const char* name; NurbsSolid s; };
  std::vector<Ex> exs;
  exs.push_back({"free-form outline, extruded", extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2)))});
  exs.push_back({"extruded circle, skew", extrusionSolid(circleXY(q(0), q(0), q(1)), v3(q(1), q(2), q(3)))});
  std::mt19937 rng(77);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  for (const Ex& ex : exs) {
    const MixedSolid A = toMixed(ex.s); const double vA = volume(A);
    for (int it = 0; it < 6; ++it) {
      const Q x0 = rq(-2, 3, 4), y0 = rq(-2, 3, 4), z0 = rq(-1, 2, 4); const Q x1 = x0 + rq(1, 4, 4), y1 = y0 + rq(1, 4, 4), z1 = z0 + rq(1, 3, 4);
      double ref = -1; try { ref = volumeInBox(ex.s, v3(x0, y0, z0), v3(x1, y1, z1)); } catch (const std::exception&) { continue; }  // (configurations the NURBS side refuses are not compared)
      const MixedSolid B = boxQ(x0, y0, z0, x1, y1, z1); char what[96]; std::snprintf(what, sizeof what, "%s, box %d", ex.name, it);
      const MixedSolid I = checkedBoolean(what, A, B, Op::Intersection, ref, 1e-7, sf), D = checkedBoolean(what, A, B, Op::Difference, vA - ref, 1e-7, sf);
      const MixedSolid U = checkedBoolean(what, A, B, Op::Union, vA + ((x1 - x0) * (y1 - y0) * (z1 - z0)).toDouble() - ref, 1e-7, sf);
      // the two parts again as operands: their union has the volume of A, and they do not overlap
      if (!I.faces.empty() && !D.faces.empty()) { checkedBoolean(what, D, B, Op::Intersection, 0, 1e-9, sf); checkedBoolean(what, I, B, Op::Difference, 0, 1e-9, sf); }
      ++boxes;
    }
  }
  {  // a solid of revolution with a cubic profile (patches of degree 3 x 2): a box with a corner inside
    const NurbsSolid vase = solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ);
    const MixedSolid A = toMixed(vase); const double ref = volumeInBox(vase, v3(q(1, 3), q(1, 5), q(1, 2)), v3(q(4), q(4), q(5, 2)));
    const MixedSolid B = boxQ(q(1, 3), q(1, 5), q(1, 2), q(4), q(4), q(5, 2));
    checkedBoolean("vase * box", A, B, Op::Intersection, ref, 1e-7, sf); checkedBoolean("vase - box", A, B, Op::Difference, volume(A) - ref, 1e-7, sf);
  }
  std::printf("  %d Booleans of free-form solids with %d random boxes against the NURBS side's volume inside the box: worst difference %.1e, %d refused, %.1f s\n", sf.runs, boxes, sf.worst, sf.refused, sf.seconds);
  CHECK(sf.refused == 0 && boxes >= 8);

  // cut in two by a plane (ops.hpp: two Booleans with a block), against the NURBS side's own cut by the same plane
  // (nurbs_cut.hpp: exact classification of the patches' cells, volumes of the two parts)
  {
    int cuts = 0; double worst = 0;
    struct Cut { V3 n; Q d; };
    const std::vector<Cut> planes = {{v3(q(1), q(0), q(0)), q(1, 3)}, {v3(q(1), q(2), q(0)), q(1)}, {v3(q(1), q(1), q(3)), q(1, 2)}, {v3(q(2), q(-1), q(1)), q(3, 2)}, {v3(q(0), q(0), q(1)), q(1, 5)}};
    std::vector<Ex> cx;
    cx.push_back({"torus", solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ)});
    cx.push_back({"free-form outline, extruded", extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2)))});
    for (const Ex& ex : cx) {
      const MixedSolid A = toMixed(ex.s);
      for (const Cut& c : planes) {
        double vb, va; try { const geonel::exact::PlaneSplit ps = geonel::exact::splitByPlane(ex.s, c.n, c.d); vb = ps.volumeBelow; va = ps.volumeAbove; } catch (const std::exception&) { continue; }
        try {
          const SolidSplit sp = splitByPlane(A, Plane{c.n, c.d});
          CHECK(analyze(sp.below).closed && analyze(sp.above).closed);
          CHECK(near(vol0(sp.below), vb, 1e-7) && near(vol0(sp.above), va, 1e-7));
          worst = std::max(worst, std::max(std::fabs(vol0(sp.below) - vb), std::fabs(vol0(sp.above) - va))); ++cuts;
        } catch (const std::exception& e) { std::printf("    %s cut by a plane: %s\n", ex.name, e.what()); CHECK(false); }
      }
    }
    std::printf("  %d cuts by a plane against the NURBS side's cut: worst volume difference %.1e\n", cuts, worst);
    CHECK(cuts >= 8);
  }
}


// ---------------------------------------------------------------- ... and solids with cylinders, spheres and cones
// The same judge: the shape on the kernel's own surfaces. In the chart of the other operand's curved surface the curve
// of the patch is an arc from elsewhere (or, along a ruling both share, a vertical line of that chart).
static void testBooleanCurved() {
  std::printf("[Booleans: faces on NURBS patches against solids with cylinders, spheres and cones]\n");
  const V3 EX = v3(q(1), q(0), q(0));
  BoolStats st;
  struct Pair { const char* name; MixedSolid A, twin; };
  std::vector<Pair> solids;
  solids.push_back({"cylinder", toMixed(extrusionSolid(circleXY(q(1), q(-1), q(2)), v3(q(0), q(0), q(3)))), toMixed(CylinderSolid{Cylinder{v3(q(1), q(-1), q(0)), EZ, q(4)}, q(0), q(3)})});
  solids.push_back({"torus", toMixed(solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ)), toMixed(TorusSolid{Torus{O, EZ, q(2), q(1, 2)}})});
  solids.push_back({"sphere", toMixed(solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ)), toMixed(BallSolid{Sphere{O, q(9, 4)}})});
  struct Tool { const char* name; MixedSolid B; unsigned mask; };  // mask: the solids it is used with (bit 0: cylinder, 1: torus, 2: sphere)
  const std::vector<Tool> tools = {
    {"a ball", toMixed(BallSolid{Sphere{v3(q(2), q(1, 3), q(1, 5)), q(1)}}), 7},
    {"a cylinder along z (parallel to the extrusion: shared rulings)", toMixed(CylinderSolid{Cylinder{v3(q(2), q(1, 5), q(0)), EZ, q(1, 4)}, q(-2), q(5)}), 7},
    {"a cylinder along x", toMixed(CylinderSolid{Cylinder{v3(q(0), q(1, 4), q(1)), EX, q(9, 25)}, q(-4), q(5)}), 5},  // (with the torus: more than a minute)
    {"a cone", toMixed(ConeSolid{Cone{v3(q(2), q(0), q(2)), v3(q(0), q(0), q(-1)), q(1, 4)}, q(0), q(3)}), 7},
    {"a torus about a line along x", toMixed(TorusSolid{Torus{v3(q(2), q(0), q(1)), EX, q(1), q(1, 3)}}), 1},
    // surfaces without a rational chart (two sheets over a plane, with a fold): the chart's x is linear, the patch's curve is cut at the fold
    {"a ball of radius sqrt(2)", toMixed(BallSolid{Sphere{v3(q(2), q(1, 3), q(1, 5)), q(2)}}), 1},
    {"a cylinder along x of radius sqrt(3/7)", toMixed(CylinderSolid{Cylinder{v3(q(0), q(1, 4), q(1)), EX, q(3, 7)}, q(-4), q(5)}), 1},
    {"a cylinder along (1, 1, 1)", toMixed(CylinderSolid{Cylinder{v3(q(1), q(0), q(1)), v3(q(1), q(1), q(1)), q(1, 3)}, q(-3), q(3)}), 1},
  };
  for (size_t si = 0; si < solids.size(); ++si) for (const Tool& t : tools) {
    if (!(t.mask >> si & 1)) continue;
    for (int o = 0; o < 3; ++o) {
      const Op op = o == 0 ? Op::Intersection : Op::Difference; const bool swap = o == 2; char what[160];
      std::snprintf(what, sizeof what, "%s and %s, %s", solids[si].name, t.name, o == 0 ? "A * B" : o == 1 ? "A - B" : "B - A");
      MixedSolid T; try { T = swap ? boolean(t.B, solids[si].twin, op) : boolean(solids[si].twin, t.B, op); } catch (const std::exception& e) { std::printf("    (%s: the twin refuses: %s)\n", what, e.what()); continue; }
      const MTopo tt = analyze(T);
      if (swap) checkedBoolean(what, t.B, solids[si].A, op, vol0(T), 1e-6, st, tt.bare == 0 ? tt.genus : -2); else checkedBoolean(what, solids[si].A, t.B, op, vol0(T), 1e-6, st, tt.bare == 0 ? tt.genus : -2);
    }
  }
  {  // a chain through all kinds: minus a ball, inside a box, minus a cylinder - each result the next operand
    MixedSolid r = solids[0].A, c = solids[0].twin;
    const std::vector<std::pair<MixedSolid, Op>> steps = {{tools[0].B, Op::Difference}, {boxQ(q(1, 3), q(-4), q(-1), q(5), q(5), q(5, 4)), Op::Intersection}, {tools[2].B, Op::Difference}};
    for (size_t i = 0; i < steps.size(); ++i) { c = boolean(c, steps[i].first, steps[i].second); char what[64]; std::snprintf(what, sizeof what, "chain with curved tools, step %zu", i + 1); r = checkedBoolean(what, r, steps[i].first, steps[i].second, vol0(c), 1e-7, st, analyze(c).genus); }
  }
  {  // a free-form outline (cubic B-spline), extruded: no twin. Identities, and a hole that lies inside (its volume is known)
    const MixedSolid F = toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2)))); const double vF = volume(F);
    const std::vector<std::pair<MixedSolid, double>> cutters = {{toMixed(BallSolid{Sphere{v3(q(4), q(1), q(1)), q(1)}}), -1.0}, {toMixed(CylinderSolid{Cylinder{v3(q(2), q(1), q(0)), EZ, q(1, 4)}, q(-1), q(3)}), PI / 2},
                                                                 {toMixed(CylinderSolid{Cylinder{v3(q(0), q(1, 4), q(1)), EX, q(9, 25)}, q(-4), q(7)}), -1.0}};
    for (size_t i = 0; i < cutters.size(); ++i) {
      char what[64]; std::snprintf(what, sizeof what, "free-form extrusion, curved tool %zu", i);
      const MixedSolid I = checkedBoolean(what, F, cutters[i].first, Op::Intersection, cutters[i].second, 1e-9, st), D = checkedBoolean(what, F, cutters[i].first, Op::Difference, cutters[i].second >= 0 ? vF - cutters[i].second : -1.0, 1e-9, st);
      CHECK(near(vol0(I) + vol0(D), vF, 1e-9));
      checkedBoolean(what, D, cutters[i].first, Op::Intersection, 0, 1e-9, st);  // the remainder again as an operand: nothing of the tool is left in it
    }
  }
  {  // operands with faces on patches AND on spheres: a ray of the point-in-solid test meets the sphere in a point whose
     // chart coordinate is not rational, and must be placed above or below the patch's curve there (foreignBelow)
    MixedSolid r = solids[0].A, c = solids[0].twin; const unsigned long long before = detail::GenBooler::patchLocatesAtRoots();
    const std::vector<std::pair<MixedSolid, Op>> steps = {{tools[0].B, Op::Difference}, {toMixed(BallSolid{Sphere{v3(q(5, 2), q(0), q(1)), q(4)}}), Op::Intersection},
                                                          {boxQ(q(2), q(-1), q(-1), q(4), q(2), q(2)), Op::Difference}, {tools[2].B, Op::Difference}};
    for (size_t i = 0; i < steps.size(); ++i) { c = boolean(c, steps[i].first, steps[i].second); char what[64]; std::snprintf(what, sizeof what, "chain with balls, step %zu", i + 1); r = checkedBoolean(what, r, steps[i].first, steps[i].second, vol0(c), 1e-7, st, analyze(c).genus); }
    std::printf("  points placed against a patch's curve at an irrational chart coordinate: %llu\n", detail::GenBooler::patchLocatesAtRoots() - before);
    CHECK(detail::GenBooler::patchLocatesAtRoots() > before);
  }
  {  // patches that lie on a curved surface of the other solid (coincident faces): read as faces on that surface
    const MixedSolid& A = solids[0].A;
    const MixedSolid longer = toMixed(CylinderSolid{Cylinder{v3(q(1), q(-1), q(0)), EZ, q(4)}, q(1), q(5)});
    checkedBoolean("NURBS cylinder * the same cylinder", A, solids[0].twin, Op::Intersection, 12 * PI, 1e-10, st);
    checkedBoolean("NURBS cylinder - the same cylinder", A, solids[0].twin, Op::Difference, 0, 1e-10, st);
    checkedBoolean("the same cylinder - NURBS cylinder", solids[0].twin, A, Op::Difference, 0, 1e-10, st);
    checkedBoolean("NURBS cylinder * a longer one on the same surface", A, longer, Op::Intersection, 8 * PI, 1e-10, st);
    checkedBoolean("NURBS cylinder - a longer one", A, longer, Op::Difference, 4 * PI, 1e-10, st);
    checkedBoolean("NURBS cylinder + a longer one", A, longer, Op::Union, 20 * PI, 1e-10, st);
    checkedBoolean("NURBS sphere * the same ball", solids[2].A, solids[2].twin, Op::Intersection, 4.5 * PI, 1e-10, st);
    checkedBoolean("NURBS sphere - the same ball", solids[2].A, solids[2].twin, Op::Difference, 0, 1e-10, st);
    checkedBoolean("NURBS torus * the same torus", solids[1].A, solids[1].twin, Op::Intersection, 2 * PI * PI * 2 * 0.25, 1e-10, st);
    checkedBoolean("NURBS torus - the same torus", solids[1].A, solids[1].twin, Op::Difference, 0, 1e-10, st);
    // the reading itself
    const MixedSolid on = withPatchesOnSurfacesOf(A, solids[0].twin); CHECK(!hasPatchFaces(on) && on.faces.size() == 3 && analyze(on).closed && near(volume(on), 12 * PI, 1e-10));
    CHECK(hasPatchFaces(withPatchesOnSurfacesOf(A, tools[0].B)));  // (a ball that the cylinder does not lie on: nothing changes)
  }
  std::printf("  %d Booleans against the same shape on the kernel's own surfaces: worst volume difference %.1e (relative), %d refused, %.1f s\n", st.runs, st.worst, st.refused, st.seconds);
  CHECK(st.refused == 0 && st.runs >= 41);
  // still refused: a torus as the other operand, two solids with patches
  const MixedSolid A = solids[1].A;
  // (a torus on the cylinder's own axis, its tube centred on the cylinder: the curves run along the seams of the torus' charts.
  // Refused until 2026-12-02; the NURBS side's Boolean now follows curves along seams. The part of the ring inside the
  // cylinder is its inner half: pi^2 r^2 (R - 4 r / (3 pi)), a ring itself; the two parts add up to the cylinder.)
  { const MixedSolid T = toMixed(TorusSolid{Torus{v3(q(1), q(-1), q(3, 2)), EZ, q(2), q(1, 2)}});
    const MixedSolid in = boolean(solids[0].A, T, Op::Intersection), out = boolean(solids[0].A, T, Op::Difference);
    const double pi = 3.14159265358979323846, want = pi * pi * 0.25 * (2 - 4 * 0.5 / (3 * pi));
    CHECK(analyze(in).closed && analyze(in).genus == 1 && std::fabs(volume(in) - want) < 1e-6 && analyze(out).closed && std::fabs(volume(in) + volume(out) - volume(solids[0].A)) < 1e-6);
    std::printf("  a ring on the cylinder's axis, its tube centred on the wall (curves along seams): the inner half %.9f (closed form %.9f)\n", volume(in), want); }
  (void)A;
}


// ---------------------------------------------------------------- NURBS x NURBS
// Both operands have faces on patches. A patch lies on an algebraic surface; with that surface's implicit equation
// (found by linear algebra, verified exactly) the curve of one patch on the other is a polynomial curve in the
// other's chart. Judges: the two shapes on the kernel's own surfaces; and the same Boolean with only ONE operand as
// patches (the path tested above).
static NurbsCurve circle3(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static void testBooleanNurbs() {
  std::printf("[Booleans: two solids with faces on NURBS patches]\n");
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  {  // the implicit equations
    auto degreeOf = [&](const NurbsSolid& s) { const BezierPatch& bp = s.patches[0]; const PatchChart ch = chartOf(bp); detail::Tri G; return detail::implicitize(ch.N, ch.D, 6, G) ? G.deg : -1; };
    CHECK(degreeOf(extrusionSolid(circleXY(q(1), q(-1), q(2)), v3(q(0), q(0), q(3)))) == 2);   // a cylinder
    CHECK(degreeOf(solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ)) == 2);                      // a sphere
    CHECK(degreeOf(solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ)) == 4);              // a torus
    CHECK(degreeOf(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2)))) == 3);  // a cubic cylinder
  }
  struct S { const char* name; MixedSolid n, t; };
  const S cz{"a cylinder along z", toMixed(extrusionSolid(circle3(v3(q(1), q(-1), q(0)), EX, EY, q(2)), v3(q(0), q(0), q(3)))), toMixed(CylinderSolid{Cylinder{v3(q(1), q(-1), q(0)), EZ, q(4)}, q(0), q(3)})};
  const S cx{"a cylinder along x", toMixed(extrusionSolid(circle3(v3(q(-4), q(1, 4), q(1)), EY, EZ, q(3, 5)), v3(q(9), q(0), q(0)))), toMixed(CylinderSolid{Cylinder{v3(q(0), q(1, 4), q(1)), EX, q(9, 25)}, q(-4), q(5)})};
  const S cz2{"a thin cylinder along z", toMixed(extrusionSolid(circle3(v3(q(2), q(1, 5), q(-2)), EX, EY, q(1, 2)), v3(q(0), q(0), q(7)))), toMixed(CylinderSolid{Cylinder{v3(q(2), q(1, 5), q(0)), EZ, q(1, 4)}, q(-2), q(5)})};
  const S sp{"a sphere", toMixed(solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ)), toMixed(BallSolid{Sphere{O, q(9, 4)}})};
  BoolStats st;
  struct Pair { const S* a; const S* b; };
  for (const Pair& pr : {Pair{&cz, &cx}, Pair{&cz, &cz2}, Pair{&sp, &cx}, Pair{&sp, &cz2}, Pair{&cz, &cz}}) {
    for (int o = 0; o < 3; ++o) {
      const Op op = o == 0 ? Op::Intersection : o == 1 ? Op::Difference : Op::Union; char what[160];
      std::snprintf(what, sizeof what, "%s and %s (both as patches), %s", pr.a->name, pr.b->name, o == 0 ? "A * B" : o == 1 ? "A - B" : "A + B");
      const MixedSolid T = boolean(pr.a->t, pr.b->t, op); const MTopo tt = analyze(T);
      const MixedSolid R = checkedBoolean(what, pr.a->n, pr.b->n, op, vol0(T), 1e-6, st, tt.bare == 0 ? tt.genus : -2);
      // the same with one operand on the kernel's own surface: the path of the tests above
      if (o == 1 && pr.a != pr.b) { const MixedSolid H = boolean(pr.a->n, pr.b->t, op); CHECK(near(vol0(H), vol0(R), 1e-7) && analyze(H).genus == analyze(R).genus); }
    }
  }
  {  // results as operands: (A - B) with both as patches, then cut by a box, then a ball taken out
    const MixedSolid r1 = boolean(cz.n, cx.n, Op::Difference), t1 = boolean(cz.t, cx.t, Op::Difference);
    const MixedSolid box = boxQ(q(0), q(-4), q(1, 2), q(4), q(1), q(4)), ball = toMixed(BallSolid{Sphere{v3(q(2), q(1, 3), q(2)), q(1)}});
    const MixedSolid r2 = checkedBoolean("chain: (A - B) * box", r1, box, Op::Intersection, vol0(boolean(t1, box, Op::Intersection)), 1e-7, st, analyze(boolean(t1, box, Op::Intersection)).genus);
    const MixedSolid t2 = boolean(t1, box, Op::Intersection);
    checkedBoolean("chain: ... - ball", r2, ball, Op::Difference, vol0(boolean(t2, ball, Op::Difference)), 1e-7, st);
    // ... and the first result against the second cylinder again: nothing in common
    checkedBoolean("chain: (A - B) * B", r1, cx.n, Op::Intersection, 0, 1e-9, st);
  }
  {  // a cubic outline, extruded (a patch that passes through itself along a line: no formula for one parameter there),
     // and a NURBS cylinder - against the same Boolean with the cylinder on the kernel's own surface
    const MixedSolid F = toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2))));
    for (int o = 0; o < 3; ++o) { const Op op = o == 0 ? Op::Intersection : o == 1 ? Op::Difference : Op::Union; const MixedSolid T = boolean(F, cx.t, op);
      checkedBoolean("a cubic outline, extruded, and a NURBS cylinder", F, cx.n, op, vol0(T), 1e-7, st, analyze(T).genus); }
  }
  {  // found by tools/fuzz/fuzz_patch (2026-12-01)
    // a box of flat patches and a NURBS cylinder whose axis lies in a face of the box and which touches the next face
    // along the edge between them: a corner of the box lies on a ruling of the cylinder - a vertex on a patch that no
    // face of its own solid is on
    const MixedSolid bn = toMixed(extrusionSolid(polyline({v3(q(-2), q(-2), q(0)), v3(q(2), q(-2), q(0)), v3(q(2), q(2), q(0)), v3(q(-2), q(2), q(0)), v3(q(-2), q(-2), q(0))}), v3(q(0), q(0), q(3))));
    const MixedSolid bt = boxQ(q(-2), q(-2), q(0), q(2), q(2), q(3));
    struct C { V3 c, d, e1, e2; Q r; };
    for (const C& k : {C{v3(q(2), q(-5), q(1)), EY, EZ, EX, q(1)}, C{v3(q(-2), q(1, 2), q(-5)), EZ, EX, EY, q(3, 2)}, C{v3(q(-2), q(-1, 2), q(-5)), EZ, EX, EY, q(3, 2)}}) {
      const MixedSolid cn = toMixed(extrusionSolid(circle3(k.c, k.e1, k.e2, k.r), k.d * q(11))), ct = toMixed(CylinderSolid{Cylinder{k.c, k.d, k.r * k.r}, q(0), q(11)});
      for (int o = 0; o < 3; ++o) { const Op op = o == 0 ? Op::Intersection : o == 1 ? Op::Difference : Op::Union; const MixedSolid T = boolean(bt, ct, op);
        checkedBoolean("fuzz: a box of flat patches and a NURBS cylinder through its edge", bn, cn, op, vol0(T), 1e-7, st, analyze(T).genus); }
    }
    // a NURBS cylinder lying against a NURBS torus (two points in common): two shells, each with its own vertices
    const MixedSolid tn = toMixed(solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ)), tt = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1)}});
    const V3 c = v3(q(-5), q(1, 2), q(-3, 2));
    const MixedSolid cn = toMixed(extrusionSolid(circle3(c, EY, EZ, q(1, 2)), EX * q(11))), ct = toMixed(CylinderSolid{Cylinder{c, EX, q(1, 4)}, q(0), q(11)});
    const MixedSolid T = boolean(tt, ct, Op::Union);
    const MixedSolid R = checkedBoolean("fuzz: a NURBS cylinder against a NURBS torus, A + B", tn, cn, Op::Union, vol0(T), 1e-7, st, analyze(T).genus);
    CHECK(analyze(R).S == 2 && analyze(R).manifold);
    // a box with a face that touches the torus's inner equator from the hole: the common part is two lumps that meet in
    // that one point - two shells (genus 0 each), not one shell with a handle
    for (const MixedSolid& bx : {boxQ(q(-1, 2), q(-1), q(-3, 2), q(2), q(2), q(1, 2)), boxQ(q(-1), q(-1, 2), q(-1, 2), q(2), q(3), q(2))}) {
      const MixedSolid T3 = boolean(tt, bx, Op::Intersection);
      const MixedSolid R3 = checkedBoolean("fuzz: a NURBS torus and a box touching its inner equator, A * B", tn, bx, Op::Intersection, vol0(T3), 1e-7, st, analyze(T3).genus);
      CHECK(analyze(R3).S == 2 && analyze(R3).genus == 0 && analyze(T3).S == 2 && analyze(T3).genus == 0);
      // The vertex in the point of contact is there twice, once per lump; the inner vertex of every named arc is still
      // a point of its arc (the first version renumbered the vertices and left the arcs' inner vertices behind: found by
      // tools/fuzz/fuzz_torus as a refusal when such a result became an operand), and joined again the solid is as before.
      for (const MixedSolid* m : {&T3, &R3}) {
        CHECK(hasSplitVertices(*m));
        bool midsOnArcs = true;
        for (const MixedSolid::ToricArc& a : m->torics) { if (a.mid < 0) continue; double best = 1e300; for (const auto& P : a.pts) { double d2 = 0; for (int k = 0; k < 3; ++k) d2 += (P[k] - m->verts[(size_t)a.mid].p[k]) * (P[k] - m->verts[(size_t)a.mid].p[k]); best = std::min(best, d2); } if (best > 1e-2) midsOnArcs = false; }
        CHECK(midsOnArcs);
        MixedSolid J = *m; CHECK(joinSplitVertices(J) && !hasSplitVertices(J) && analyze(J).closed && J.verts.size() + 1 == m->verts.size());
      }
      // ... and as operands: the two lumps and the rest of the torus are the torus again
      const MixedSolid D3 = boolean(tt, bx, Op::Difference), back = boolean(D3, T3, Op::Union);
      CHECK(analyze(back).closed && near(vol0(back), vol0(tt), 1e-9) && analyze(back).genus == 1);
      const MixedSolid Dn = boolean(tn, bx, Op::Difference), backN = boolean(Dn, R3, Op::Union);
      CHECK(analyze(backN).closed && near(vol0(backN), vol0(tt), 1e-7));
    }
    // (found with the twin itself: the kernel's own torus and a ball whose centre is as high as the torus's top circle.
    // The curve touches the plane between the two halves of the ball's chart twice; its arc between the two points was
    // counted twice and given a vertex that only one chart knew - refused as "not closed" until 2026-12-01.)
    { const MixedSolid ball = toMixed(BallSolid{Sphere{v3(q(2), q(-5, 2), q(1)), q(4)}});
      const double vT = vol0(tt), vB = vol0(ball); double vs[3];
      for (int o = 0; o < 3; ++o) { const Op op = o == 0 ? Op::Intersection : o == 1 ? Op::Difference : Op::Union; const MixedSolid T4 = boolean(tt, ball, op); vs[o] = vol0(T4); CHECK(analyze(T4).closed);
        checkedBoolean("fuzz: a NURBS torus and a ball as high as its top circle", tn, ball, op, vs[o], 1e-7, st, analyze(T4).genus); }
      CHECK(near(vs[0] + vs[1], vT, 1e-9) && near(vs[2] + vs[0], vT + vB, 1e-9));
    }
    // (the volume of the twin, not the solid, was off here: the curve of the torus and the ball has a tight bend that
    // the sample points of its arcs followed with a few chords of very different lengths - 3.7e-4 in the integral.
    // volume() samples such arcs again, evenly along the curve. Three ways to the same number: both operands as
    // patches, the torus alone as patches, both on the kernel's own surfaces.)
    { const V3 cb = v3(q(-1, 2), q(5, 2), q(-1)); const MixedSolid ball = toMixed(BallSolid{Sphere{cb, q(4)}});
      std::vector<V3> hp; std::vector<Q> hw; const long long HX[5] = {0, 1, 1, 1, 0}, HZ[5] = {-1, -1, 0, 1, 1}, HW[5] = {1, 1, 2, 2, 4};
      for (int i = 0; i < 5; ++i) { hp.push_back(cb + v3(q(2) * q(HX[i]), q(0), q(2) * q(HZ[i]))); hw.push_back(q(HW[i])); }
      const MixedSolid balln = toMixed(solidOfRevolution(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), hp, hw), cb, EZ));
      for (int o = 0; o < 3; ++o) { const Op op = o == 0 ? Op::Intersection : o == 1 ? Op::Difference : Op::Union;
        const MixedSolid T5 = boolean(tt, ball, op), M5 = boolean(tn, ball, op); CHECK(near(vol0(T5), vol0(M5), 1e-8) && analyze(T5).genus == analyze(M5).genus);
        checkedBoolean("fuzz: a NURBS torus and a NURBS ball whose curve bends tightly", tn, balln, op, vol0(T5), 1e-8, st, analyze(T5).genus); }
    }
    // two NURBS cylinders that cross along a line on which patches of both end (a side of each solid's patches on one
    // line, of different lengths): the edge there is called by both sides in both charts
    const MixedSolid an = toMixed(extrusionSolid(circle3(O, EX, EY, q(2)), v3(q(0), q(0), q(3)))), at = toMixed(CylinderSolid{Cylinder{O, EZ, q(4)}, q(0), q(3)});
    const V3 c2 = v3(q(-2), q(1), q(-5));
    const MixedSolid dn = toMixed(extrusionSolid(circle3(c2, EX, EY, q(1)), EZ * q(11))), dt = toMixed(CylinderSolid{Cylinder{c2, EZ, q(1)}, q(0), q(11)});
    for (int o = 0; o < 3; ++o) { const Op op = o == 0 ? Op::Intersection : o == 1 ? Op::Difference : Op::Union; const MixedSolid T2 = boolean(at, dt, op);
      checkedBoolean("fuzz: two NURBS cylinders crossing along a common side of their patches", an, dn, op, vol0(T2), 1e-7, st, analyze(T2).genus); }
  }
  std::printf("  %d Booleans against the same shapes on the kernel's own surfaces: worst volume difference %.1e (relative), %d refused, %.1f s\n", st.runs, st.worst, st.refused, st.seconds);
  CHECK(st.refused == 0 && st.runs >= 41);
}


// ---------------------------------------------------------------- is a point inside a solid with faces on patches?
// Judge: the NURBS side's own classification of the point (nurbs_point.hpp: crossings of a line with the patches).
static void testPointInSolid() {
  std::printf("[point location in solids with faces on NURBS patches]\n");
  const NurbsSolid ns = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ); const MixedSolid A = toMixed(ns);
  std::mt19937 rng(5); int n = 0, agree = 0, in = 0;
  PointLocator locA(A);  // (prepared once for all the points)
  for (int it = 0; it < 40; ++it) {
    const V3 p(q((long long)(rng() % 61) - 30, 10), q((long long)(rng() % 61) - 30, 10), q((long long)(rng() % 15) - 7, 10));
    int a; try { a = locA.at(p); } catch (const BoolError&) { continue; }
    const PointClass c = classifyPoint(ns, p); ++n; in += a > 0;
    if ((a > 0) == (c.where > 0) && (a < 0) == (c.where < 0)) ++agree;
  }
  CHECK(n >= 35 && agree == n && in >= 3);
  // a result of a Boolean: in the torus and not in the box
  const Q x0 = q(1, 3), y0 = q(1, 5), z1 = q(1, 7);
  const MixedSolid R = boolean(A, boxQ(x0, y0, q(-1), q(3), q(3), z1), Op::Difference); int n2 = 0, ok2 = 0; PointLocator locR(R);
  for (int it = 0; it < 30; ++it) {
    const V3 p(q((long long)(rng() % 61) - 30, 10), q((long long)(rng() % 61) - 30, 10), q((long long)(rng() % 15) - 7, 10));
    try { const int a = locR.at(p), t = locA.at(p); const bool inBox = x0 < p[0] && p[0] < q(3) && y0 < p[1] && p[1] < q(3) && q(-1) < p[2] && p[2] < z1; ++n2; if ((a > 0) == (t > 0 && !inBox)) ++ok2; } catch (const BoolError&) {}
  }
  CHECK(n2 >= 25 && ok2 == n2);
  // on the boundary: refused, not answered (a point of a patch, a point of a cap)
  CHECK(refusal([&] { pointInSolid(A, v3(q(5, 2), q(0), q(0))); }) == "degenerate");
  const MixedSolid C = toMixed(extrusionSolid(circleXY(q(1), q(-1), q(2)), v3(q(0), q(0), q(3))));
  CHECK(refusal([&] { pointInSolid(C, v3(q(1), q(-1), q(0))); }) == "degenerate");
  CHECK(pointInSolid(C, v3(q(1), q(-1), q(1))) > 0 && pointInSolid(C, v3(q(1), q(-1), q(4))) < 0 && pointInSolid(C, v3(q(4), q(-1), q(1))) < 0);
  std::printf("  %d points of a torus agree with the NURBS side (%d inside); %d points of the torus minus a box\n", n, in, n2);
}


// ---------------------------------------------------------------- STEP: faces on patches are written as B-spline surfaces
// Judge: the kernel's own reader, which recognises a B-spline surface that is a cylinder or a sphere and builds the
// solid again on its own surfaces - a different representation of the same shape. Free-form surfaces are written but
// not read back (the reader refuses them: M6).
static void testStep() {
  std::printf("[STEP: solids with faces on NURBS patches, written and read back]\n");
  const MixedSolid A = toMixed(extrusionSolid(circleXY(q(1), q(-1), q(2)), v3(q(0), q(0), q(3))));
  const MixedSolid R = boolean(A, boxQ(q(1, 3), q(-1, 2), q(1, 2), q(5), q(5), q(5, 2)), Op::Difference);
  const MixedSolid S = boolean(toMixed(solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ)), boxQ(q(1, 3), q(-3), q(-3), q(3), q(3), q(3)), Op::Difference);
  int n = 0;
  for (const MixedSolid* m : {&A, &R, &S}) {
    const std::string txt = writeStep(*m, "patch");
    CHECK(txt.find("B_SPLINE_SURFACE") != std::string::npos);
    try {
      const std::vector<MixedSolid> back = solidsOfStep(txt, 1e-6);
      CHECK(back.size() == 1);
      if (back.size() == 1) {
        CHECK(!hasPatchFaces(back[0]) && analyze(back[0]).closed && near(volume(back[0]), volume(*m), 1e-7));
        // the two are the same solid: nothing is left of either without the other. (The patches lie on the reader's
        // cylinder or sphere: they are read as faces on that surface, and coincident faces are then faces of one chart.)
        CHECK(vol0(boolean(*m, back[0], Op::Difference)) < 1e-9 && vol0(boolean(back[0], *m, Op::Difference)) < 1e-9);
        CHECK(near(vol0(boolean(*m, back[0], Op::Intersection)), volume(*m), 1e-7));
        // ... and through a third solid: the same box taken out of both leaves the same volume
        const MixedSolid probe = boxQ(q(-1, 3), q(-5), q(-1, 7), q(1, 2), q(5), q(9, 7));
        CHECK(near(vol0(boolean(*m, probe, Op::Difference)), vol0(boolean(back[0], probe, Op::Difference)), 1e-7));
        ++n;
      }
    } catch (const std::exception& e) { std::printf("    read back: %s\n", e.what()); CHECK(false); }
  }
  // a free-form solid: written (every face, every edge), the reader says why it does not take it
  const MixedSolid F = boolean(toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2)))), boxQ(q(1), q(1), q(1, 2), q(6), q(6), q(3)), Op::Difference);
  const std::string txt = writeStep(F, "freeform");
  size_t faces = 0; for (size_t at = txt.find("ADVANCED_FACE"); at != std::string::npos; at = txt.find("ADVANCED_FACE", at + 1)) ++faces;
  CHECK(faces == F.faces.size() && txt.find("B_SPLINE_SURFACE_WITH_KNOTS") != std::string::npos);
  // ... and read back (step_trimmed.hpp): the whole solids the file still holds - the extruded outline, the box - and the
  // formula that makes the file's solid of them. The same volume, and an operand of the next Boolean.
  try {
    const std::vector<MixedSolid> back = solidsOfStep(txt, 1e-6); CHECK(back.size() == 1);
    if (back.size() == 1) {
      CHECK(analyze(back[0]).closed && back[0].freeform && back[0].freeform->solids.size() == 2 && near(volume(back[0]), volume(F), 1e-7));
      const MixedSolid probe = boxQ(q(-1), q(-2), q(1), q(3, 2), q(7), q(5, 2));
      CHECK(near(vol0(boolean(F, probe, Op::Difference)), vol0(boolean(back[0], probe, Op::Difference)), 1e-6));
      std::printf("  a free-form solid cut by a box, written and read back as whole solids and a formula: volume %.9f (written %.9f)\n", volume(back[0]), volume(F));
    }
  } catch (const std::exception& e) { std::printf("    read back (trimmed free-form faces): %s\n", e.what()); CHECK(false); }
  { // without the header's way: the whole-surface way says why it does not take it
    const std::vector<LooseBrep> bs = readStep(txt); NurbsSolid ns; std::string why; CHECK(bs.size() == 1 && !wholeNurbsSolidOfBrep(bs[0], 1e-6, ns, why) && why.find("trimmed") != std::string::npos); }
  std::printf("  %d solids written with B-spline surfaces and read back as the same solid\n", n);
  CHECK(n == 3);
  // Free-form faces that are whole surfaces (M6): a solid of revolution of a cubic, a NURBS torus, an extruded cubic
  // outline with its two caps. Read back as NURBS solids of the kernel - the same patches, the same volume - and
  // usable at once: the same box taken out of the written solid and of the read one leaves the same volume.
  { const V3 EX = v3(q(1), q(0), q(0));
    const std::vector<NurbsSolid> wholes = {
      solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ),
      solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ),
      extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2)))};
    const MixedSolid probe = boxQ(q(1, 3), q(-4), q(1, 5), q(4), q(4), q(5)); int m2 = 0; double worst = 0;
    for (const NurbsSolid& w : wholes) {
      const MixedSolid orig = toMixed(w); const std::string t2 = writeStep(orig, "whole");
      try {
        std::vector<HealReport> rep; const std::vector<MixedSolid> back = solidsOfStep(t2, 1e-6, &rep);
        CHECK(back.size() == 1 && rep.size() == 1);
        if (back.size() != 1) continue;
        NurbsSolid ns; CHECK(asNurbsSolid(back[0], ns) && ns.patches.size() == w.patches.size() && ns.caps.size() == w.caps.size());
        CHECK(analyze(back[0]).closed && back[0].faces.size() == orig.faces.size() && near(volume(back[0]), volume(orig), 1e-12));
        const double a = vol0(boolean(orig, probe, Op::Difference)), b2 = vol0(boolean(back[0], probe, Op::Difference));
        CHECK(near(a, b2, 1e-9)); worst = std::max(worst, std::fabs(a - b2) / std::max(1.0, a)); ++m2;
      } catch (const std::exception& e) { std::printf("    read back (whole free-form surfaces): %s\n", e.what()); CHECK(false); }
    }
    std::printf("  %d solids of whole free-form surfaces written and read back as NURBS solids; a box taken out of both: %.1e (relative)\n", m2, worst);
    CHECK(m2 == 3);
  }
}

// ---------------------------------------------------------------- STEP files written by Rhino 8 (samples/rhino_made)
// A rounded circular edge next to a sphere, and a bead round a shaft, read from a file while the way through boxes is
// registered (this suite includes patch_boolean.hpp): the reader puts the ring between the chord and the arc back with
// the exact engine (step.hpp, the end of healBrepOnce) - what is read has no vertex known only as a box, and it can
// be an operand again. (The way through boxes would go first for a torus against a curved surface, mixed.hpp.)
static void testChordRimsExact() {
  std::printf("[rounded circular edges read back exactly while the way through boxes is registered]\n");
  auto frustum = [](Q rho1, Q z1, Q rho2, Q z2) { const Q zv = z1 - rho1 * (z2 - z1) / (rho2 - rho1); const int up = (z1 - zv).sign(); const Q k = ((rho2 - rho1) / (z2 - z1)) * ((rho2 - rho1) / (z2 - z1)), t1 = (z1 - zv) * Q(up), t2 = (z2 - zv) * Q(up);
    return toMixed(ConeSolid{Cone{v3(q(0), q(0), zv), v3(q(0), q(0), q(up)), k}, std::min(t1, t2), std::max(t1, t2)}); };
  MixedSolid pin = toMixed(CylinderSolid{Cylinder{O, EZ, q(9)}, q(0), q(9, 2)});
  pin = boolean(pin, frustum(q(3), q(9, 2), q(14, 5), q(51, 10)), Op::Union);
  pin = boolean(pin, boolean(toMixed(BallSolid{Sphere{v3(q(0), q(0), q(3)), q(49, 4)}}), toMixed(CylinderSolid{Cylinder{O, EZ, q(100)}, q(51, 10), q(10)}), Op::Intersection), Op::Union);
  const bool was = detail::boxesFirst(); detail::boxesFirst() = false;  // (the solids of the test themselves: exactly)
  const MixedSolid domed = boolean(pin, torusSegment(Torus{v3(q(0), q(0), q(9, 2)), EZ, q(2), q(1)}, q(1), q(0), q(4, 5), q(3, 5), true), Op::Union);
  const MixedSolid bead = boolean(toMixed(CylinderSolid{Cylinder{O, EZ, q(9)}, q(0), q(6)}), torusSegment(Torus{v3(q(0), q(0), q(3)), EZ, q(12, 5), q(1)}, q(3, 5), q(4, 5), q(3, 5), q(-4, 5), false), Op::Union);
  detail::boxesFirst() = was;
  CHECK(freeformBoolean() != nullptr && detail::boxesFirst());
  for (const MixedSolid* m : {&domed, &bead}) {
    try { const MixedSolid h = healBrep(readStep(writeStep(*m))[0], 1e-6);
      CHECK(!hasBoxedVertices(h) && h.tori.size() == 1 && analyze(h).closed && near(volume(h), volume(*m), 1e-8));
      const SolidSplit sp = splitByPlane(h, Plane{v3(q(1), q(0), q(0)), q(1, 3)});
      CHECK(near(volume(sp.below) + volume(sp.above), volume(*m), 1e-6));
    } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  }
}

// Made in Rhino 8 by tools/rhino/rhino_make.py and exported by Rhino itself: the volumes are Rhino's own (manifest.json).
// Rhino writes circles as TRIMMED_CURVE and gives the control points of a closed surface twice (once per end of the
// seam, a rounding apart): both are read. Faces that are trimmed pieces of a free-form surface are refused with the reason.
static std::string rhinoMade(const std::string& name) {
  for (const char* d : {"samples/rhino_made/", "../samples/rhino_made/", "../../samples/rhino_made/", "../../../samples/rhino_made/"}) {
    std::ifstream f(std::string(d) + name + ".step", std::ios::binary); if (!f) continue;
    std::stringstream ss; ss << f.rdbuf(); return ss.str();
  }
  return "";
}
static void testRhinoMade() {
  std::printf("[STEP files written by Rhino 8]\n");
  struct F { const char* name; double rhino; bool whole; };
  int n = 0; double worst = 0;
  for (const F& f : {F{"box", 6000.000000000002, false}, F{"box_minus_cylinder", 13989.3807017026, false}, F{"box_minus_sphere", 7186.508227895753, false},
                     F{"cone", 2094.395102393192, false}, F{"cylinder", 9424.777960769372, false}, F{"cylinder_cross", 33263.47243700805, false},
                     F{"plate_with_holes", 10492.035526276904, false}, F{"sphere", 4188.790204786567, false},
                     F{"loft", 4465.812744033419, true}, F{"revolved", 33495.361673274, true}, F{"torus", 9869.604401089353, true},
                     // trimmed free-form faces (Rhino's own Booleans; the first is a union: Rhino's loft is inside out). As whole solids and a formula.
                     F{"loft_minus_box", 12432.174623266565, false}, F{"revolved_minus_cylinder", 29796.87722872149, false}}) {
    const std::string txt = rhinoMade(f.name); CHECK(!txt.empty()); if (txt.empty()) continue;
    try {
      const std::vector<MixedSolid> v = solidsOfStep(txt, 1e-6); CHECK(v.size() == 1); if (v.size() != 1) continue;
      NurbsSolid ns; CHECK(analyze(v[0]).closed && asNurbsSolid(v[0], ns) == f.whole);
      // (Rhino's volume is a mesh-free integral to its own tolerance: 1e-6 relative, and 1e-7 for most)
      const double d = std::fabs(volume(v[0]) - f.rhino) / f.rhino; worst = std::max(worst, d); CHECK(d < 2e-6); ++n;
    } catch (const std::exception& e) { std::printf("    %s: %s\n", f.name, e.what()); CHECK(false); }
  }
  std::printf("  %d solids read; volume against Rhino's own: %.1e (relative, worst)\n", n, worst);
  CHECK(n == 13);
  try {  // what was read with trimmed faces is made of two whole solids, and is an operand: a box taken out, and the common part
    const MixedSolid U = solidsOfStep(rhinoMade("loft_minus_box"), 1e-6).at(0), H = solidsOfStep(rhinoMade("revolved_minus_cylinder"), 1e-6).at(0);
    CHECK(U.freeform && U.freeform->solids.size() == 2 && H.freeform && H.freeform->solids.size() == 2 && analyze(H).genus == 1);
    const MixedSolid probe = boxQ(q(-3), q(-20), q(5), q(20), q(4), q(21));
    for (const MixedSolid* m : {&U, &H}) {
      const MixedSolid R = boolean(*m, probe, Op::Difference), I = boolean(*m, probe, Op::Intersection);
      CHECK(analyze(R).closed && analyze(I).closed && near(volume(R) + volume(I), volume(*m), 1e-6));
      std::printf("  read with trimmed faces, then a box taken out: %.6f; with the common part: %.1e off the whole\n", volume(R), std::fabs(volume(R) + volume(I) - volume(*m)));
    }
  } catch (const std::exception& e) { std::printf("    Boolean on a solid read with trimmed faces: %s\n", e.what()); CHECK(false); }
  { // the kernel's own written result of the way through boxes (a vase minus a NURBS cylinder minus a ball, 26 faces): three whole solids.
    // (It was refused while the ball was taken as the file's patches - the writer leaves out the patches without a face;
    // a sphere is now taken as the ball it is, and the vase and the cylinder keep all their patches here.)
    std::string txt; for (const char* d : {"samples/", "../samples/", "../../samples/", "../../../samples/"}) { std::ifstream f(std::string(d) + "vase_minus_pipe_minus_ball.step", std::ios::binary); if (!f) continue; std::stringstream ss; ss << f.rdbuf(); txt = ss.str(); break; }
    CHECK(!txt.empty());
    try { const MixedSolid m = solidsOfStep(txt, 1e-6).at(0); CHECK(m.freeform && m.freeform->solids.size() == 3 && analyze(m).closed && std::fabs(volume(m) - 29.322861667) < 1e-5);
      std::printf("  the kernel's own vase minus a pipe minus a ball, read back: %.9f (written 29.322861667)\n", volume(m)); }
    catch (const std::exception& e) { std::printf("    the kernel's own written result: %s\n", e.what()); CHECK(false); }
  }
  // Booleans on what was read. The control points are the file's doubles (long denominators): the way through
  // boxes takes them, and a refusal there is the answer - they are not handed on to the generic engine.
  try {
    const MixedSolid L = solidsOfStep(rhinoMade("loft"), 1e-6).at(0), tool = boxQ(q(2), q(1), q(8), q(30), q(30), q(18));
    const MixedSolid R = boolean(L, tool, Op::Difference), I = boolean(L, tool, Op::Intersection);
    CHECK(analyze(R).closed && analyze(I).closed && near(volume(R) + volume(I), volume(L), 1e-6));
    CHECK(std::fabs(volume(R) - 4312.174623) / 4312.174623 < 1e-6);  // Rhino's own Boolean of the same two
    std::printf("  Rhino's loft minus a box: %.6f (Rhino's own Boolean 4312.174623); with the common part: %.1e off the whole\n", volume(R), std::fabs(volume(R) + volume(I) - volume(L)));
    const MixedSolid T = solidsOfStep(rhinoMade("torus"), 1e-6).at(0), tool2 = boxQ(q(3), q(-30), q(-20), q(40), q(30), q(2));
    const MixedSolid R2 = boolean(T, tool2, Op::Difference), I2 = boolean(T, tool2, Op::Intersection);
    CHECK(analyze(R2).closed && analyze(R2).genus == 1 && near(volume(R2) + volume(I2), volume(T), 1e-6));
    std::printf("  Rhino's torus minus a box: %.6f; with the common part: %.1e off the whole\n", volume(R2), std::fabs(volume(R2) + volume(I2) - volume(T)));
  } catch (const std::exception& e) { std::printf("    Boolean on a solid read from Rhino's file: %s\n", e.what()); CHECK(false); }
  try {  // Rhino's solid of revolution minus a cylinder (its caps: circles a rounding off - withoutCaps' second test)
    const MixedSolid V = solidsOfStep(rhinoMade("revolved"), 1e-6).at(0);
    const MixedSolid cyl = toMixed(CylinderSolid{Cylinder{V3(q(0), q(5, 2), q(18)), V3(q(1), q(0), q(0)), q(36)}, q(-40), q(40)});
    const MixedSolid R = boolean(V, cyl, Op::Difference), I = boolean(V, cyl, Op::Intersection);
    CHECK(analyze(R).closed && analyze(R).genus == 1 && near(volume(R) + volume(I), volume(V), 1e-6));
    CHECK(std::fabs(volume(R) - 29796.87722872149) / 29796.87722872149 < 1e-6);  // Rhino's own Boolean of the same two
    std::printf("  Rhino's solid of revolution minus a cylinder: %.6f (Rhino's own Boolean 29796.877229)\n", volume(R));
  } catch (const std::exception& e) { std::printf("    Rhino's solid of revolution minus a cylinder: %s\n", e.what()); CHECK(false); }
  { // control points as a file gives them never go to the generic engine: what the way through boxes refuses is refused, at once
    const MixedSolid T = solidsOfStep(rhinoMade("torus"), 1e-6).at(0);
    const auto t0 = std::chrono::steady_clock::now();
    const std::string why = refusal([&] { boolean(T, boxQ(q(-30), q(-30), q(0), q(30), q(30), q(9)), Op::Difference); });  // the plane z = 0 through the middle circles: touching, or along seams
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("  Rhino's torus cut along its middle plane: %s (%.1f s)\n", why == "ok" ? "solved" : ("refused: " + why).c_str(), s);
    CHECK(s < 60);
  }
}

// ---------------------------------------------------------------- a second, wider set written by Rhino 8 (samples/rhino_made2)
// tools/rhino/rhino_make2.py: a loft, a solid of revolution, a pipe along a curve, an extruded free curve, an ellipsoid, a
// torus - and Rhino's own differences, unions and intersections of them with boxes, cylinders, spheres and a cone
// (one with two tools, one with shrunk faces). Each read and compared with Rhino's volume. What these files needed
// beyond the first set: a surface written twice (two faces cut out of it), the open ends of a pipe (planar up to a
// rounding), a box with a face that no longer shows (the block closed beyond what the file shows), a surface that
// closes on itself (the nearest point across its seam); and, in the exact reader, rounded edges of one radius that meet
// in a corner (two cylinders that cross in two ellipses, both through the edge's first vertex).
static std::string rhinoMade2(const std::string& name) {
  for (const char* d : {"samples/rhino_made2/", "../samples/rhino_made2/", "../../samples/rhino_made2/", "../../../samples/rhino_made2/"}) {
    std::ifstream f(std::string(d) + name + ".step", std::ios::binary); if (!f) continue;
    std::stringstream ss; ss << f.rdbuf(); return ss.str();
  }
  return "";
}
static void testRhinoMade2() {
  std::printf("[STEP files written by Rhino 8, the second set]\n");
  struct F { const char* name; double rhino; bool slow; };
  int n = 0, skipped = 0, formula = 0; double worst = 0;
  for (const F& f : {
      F{"box_filleted", 5917.2296080326, false}, F{"ellipsoid", 3166.7253948181, false}, F{"ellipsoid_diff_box", 2664.0229580860, false}, F{"ellipsoid_diff_cyl", 2844.9187037735, false},
      F{"extrusion", 4420.4757028412, false}, F{"extrusion_diff_cyl", 3829.9816894578, false}, F{"loft_and_box", 153.6382293749, false},
      F{"loft_diff_box", 4312.1744434031, false}, F{"loft_diff_box_shrunk", 4312.1744425754, false}, F{"loft_diff_cone", 2291.1897935338, true},
      F{"loft_diff_cylx", 3986.1338640409, false}, F{"loft_diff_cylz", 3758.9543969757, false}, F{"loft_diff_sphere", 4307.4222256850, false},
      F{"loft_diff_two", 3998.0151780441, false}, F{"loft_out", 4465.8127440334, false}, F{"pipe", 1254.2390706609, true},
      F{"pipe_diff_box", 333.9086930541, true}, F{"pipe_or_sphere", 1520.5356315640, true}, F{"rev_and_box", 2733.6242981613, false},
      F{"rev_diff_box", 30761.7363440980, false}, F{"rev_diff_sphere", 32606.8416009339, false}, F{"rev_diff_two", 27506.0939414967, false},
      F{"rev_or_box", 36026.7366244343, false}, F{"torus_diff_box", 6533.6774526634, false}, F{"torus_diff_sphere", 9349.3413828447, false}}) {
#ifdef GENERIC_FAST
    if (f.slow) { ++skipped; continue; }
#endif
    const std::string txt = rhinoMade2(f.name); CHECK(!txt.empty()); if (txt.empty()) continue;
    try {
      const std::vector<MixedSolid> v = solidsOfStep(txt, 1e-6); CHECK(v.size() == 1); if (v.size() != 1) continue;
      CHECK(analyze(v[0]).closed); if (v[0].freeform) ++formula;
      const double d = std::fabs(volume(v[0]) - f.rhino) / f.rhino; worst = std::max(worst, d); CHECK(d < 2e-6); ++n;
    } catch (const std::exception& e) { std::printf("    %s: %s\n", f.name, e.what()); CHECK(false); }
  }
  std::printf("  %d solids read (%d as whole solids and a formula; %d slow ones left out of the quick run); volume against Rhino's own: %.1e (relative, worst)\n", n, formula, skipped, worst);
  // refused, with the reason: a sphere whose middle circle lies in the cap of the extrusion it was taken out of (the
  // way through boxes: curves along a side of a patch)
  for (const char* name : {"extrusion_diff_sphere"}) {
    const std::string txt = rhinoMade2(name); CHECK(!txt.empty());
    std::string why; try { solidsOfStep(txt, 1e-6); } catch (const BoolError& e) { why = e.what(); }
    CHECK(!why.empty()); if (why.empty()) std::printf("    %s is read now: move it to the table above\n", name);
  }
  try {  // the box with four rounded edges (radius 2) is exact here: 6000 less four strips, plus what two strips share in each corner
    const MixedSolid B = solidsOfStep(rhinoMade2("box_filleted"), 1e-6).at(0); const double pi = 3.141592653589793;
    const double exact = 6000 - (100 * 4 * (1 - pi / 4) - 4 * 8 * (5.0 / 3 - pi / 2));
    CHECK(!hasPatchFaces(B) && !hasBoxedVertices(B) && near(volume(B), exact, 1e-7));
    std::printf("  the box with rounded edges: %.8f (in closed form %.8f; Rhino's own %.8f)\n", volume(B), exact, 5917.2296080326);
  } catch (const std::exception& e) { std::printf("    the box with rounded edges: %s\n", e.what()); CHECK(false); }
  try {  // and on: Rhino's loft with a box and a cylinder taken out (three whole solids), a ball taken out here
    const MixedSolid T = solidsOfStep(rhinoMade2("loft_diff_two"), 1e-6).at(0); CHECK(T.freeform && T.freeform->solids.size() == 3);
    const MixedSolid tool = toMixed(BallSolid{Sphere{V3(q(-6), q(2), q(20)), q(16)}});
    const MixedSolid R = boolean(T, tool, Op::Difference), I = boolean(T, tool, Op::Intersection);
    CHECK(analyze(R).closed && R.freeform && R.freeform->solids.size() == 4 && near(volume(R) + volume(I), volume(T), 1e-6));
    std::printf("  Rhino's loft minus a box minus a cylinder, read, minus a ball: %.6f; with the common part: %.1e off the whole\n", volume(R), std::fabs(volume(R) + volume(I) - volume(T)));
  } catch (const std::exception& e) { std::printf("    Boolean on a solid read from the second set: %s\n", e.what()); CHECK(false); }
}

// ---------------------------------------------------------------- a third set written by Rhino 8 (samples/rhino_made3)
// tools/rhino/rhino_make3.py: Rhino's own Booleans of two free-form solids (a loft, an ellipsoid, an extruded free curve, a
// solid of revolution), and solids cut by an OPEN free-form surface and closed with the piece of it inside them (a
// box, a cylinder and a loft under a wavy surface; a loft cut by a slanted plane). The open surface is no solid by
// itself: it becomes one with four walls straight down from its sides to a plane far below (thickSheet).
static void testRhinoMade3() {
  std::printf("[STEP files written by Rhino 8, the third set: two free-form solids, and cuts by an open surface]\n");
  auto file = [](const std::string& name) { std::string t; for (const char* d : {"samples/rhino_made3/", "../samples/rhino_made3/", "../../samples/rhino_made3/", "../../../samples/rhino_made3/"}) { std::ifstream f(std::string(d) + name + ".step", std::ios::binary); if (!f) continue; std::stringstream ss; ss << f.rdbuf(); t = ss.str(); break; } return t; };
  struct F { const char* name; double rhino; };
  int n = 0; double worst = 0;
  for (const F& f : {
      F{"box_under_wavy", 4809.6069175326}, F{"cylinder_under_wavy", 3060.0404966076}, F{"loft_and_ellipsoid", 1348.1687958695},
      F{"loft_cut_by_plane", 2647.4920269567}, F{"loft_diff_ellipsoid", 1425.2814424808}, F{"loft_diff_extrusion", 3341.1045260096},
      F{"loft_or_ellipsoid", 6284.3692457350}, F{"loft_under_wavy", 2506.3881579476}, F{"rev_diff_extrusion", 31695.8285244359}}) {
    const std::string txt = file(f.name); CHECK(!txt.empty()); if (txt.empty()) continue;
    try {
      const std::vector<MixedSolid> v = solidsOfStep(txt, 1e-6); CHECK(v.size() == 1); if (v.size() != 1) continue;
      CHECK(analyze(v[0]).closed && v[0].freeform);
      const double d = std::fabs(volume(v[0]) - f.rhino) / f.rhino; worst = std::max(worst, d); CHECK(d < 3e-6); ++n;
    } catch (const std::exception& e) { std::printf("    %s: %s\n", f.name, e.what()); CHECK(false); }
  }
  std::printf("  %d solids read; volume against Rhino's own: %.1e (relative, worst)\n", n, worst);
  CHECK(n == 9);
  { // one piece of a difference that fell into two: the two whole solids, and a box around the piece
    const MixedSolid P = solidsOfStep(file("loft_diff_ellipsoid"), 1e-6).at(0); CHECK(P.freeform && P.freeform->solids.size() == 3 && analyze(P).S == 1);
  }
  try {  // and on: the box under the wavy surface (a block and the solid under the surface), a cylinder through it
    const MixedSolid T = solidsOfStep(file("box_under_wavy"), 1e-6).at(0); CHECK(T.freeform && T.freeform->solids.size() == 2);
    const MixedSolid tool = toMixed(CylinderSolid{Cylinder{V3(q(9), q(11), q(0)), EZ, q(16)}, q(-5), q(30)});
    const MixedSolid R = boolean(T, tool, Op::Difference), I = boolean(T, tool, Op::Intersection);
    CHECK(analyze(R).closed && analyze(R).genus == 1 && near(volume(R) + volume(I), volume(T), 1e-6));
    std::printf("  Rhino's box under a wavy surface, read, with a hole drilled through: %.6f; with the common part: %.1e off the whole\n", volume(R), std::fabs(volume(R) + volume(I) - volume(T)));
  } catch (const std::exception& e) { std::printf("    Boolean on a solid read from the third set: %s\n", e.what()); CHECK(false); }
}

// ---------------------------------------------------------------- a fourth set written by Rhino 8 (samples/rhino_made4)
// tools/rhino/rhino_make4.py: nothing along the coordinate axes. Free-form solids turned in space (their caps: slanted
// planes), cut by turned boxes and by cylinders with slanted axes; both pieces of a difference that fell apart, as two
// solids in one file. What these needed: a cylinder's axis as a unit vector with rational components (near the
// file's: then its circles have rational control points whichever way it is turned), and a piece of a result as
// "what the whole solids give, inside a box around the piece".
static void testRhinoMade4() {
  std::printf("[STEP files written by Rhino 8, the fourth set: turned solids, slanted cylinders, two pieces]\n");
  auto file = [](const std::string& name) { std::string t; for (const char* d : {"samples/rhino_made4/", "../samples/rhino_made4/", "../../samples/rhino_made4/", "../../../samples/rhino_made4/"}) { std::ifstream f(std::string(d) + name + ".step", std::ios::binary); if (!f) continue; std::stringstream ss; ss << f.rdbuf(); t = ss.str(); break; } return t; };
  struct F { const char* name; double rhino; int solids; };
  int n = 0; double worst = 0;
  for (const F& f : {
      F{"box_diff_slanted_cyl", 5511.2077732308, 1}, F{"ellipsoid_and_turned_box", 1836.5672652486, 1},
      F{"loft_diff_slanted_cyl", 4094.2378709754, 1}, F{"loft_diff_tilted_box", 4283.8308235868, 1},
      F{"loft_diff_turned_box", 4255.7469687592, 1}, F{"loft_turned", 4465.8127440334, 1},
      F{"loft_turned_diff_box", 3921.4819761859, 1}, F{"loft_turned_diff_cyl", 4048.9616990068, 1},
      F{"rev_diff_slanted_cyl", 30735.4310962321, 1}, F{"rev_turned", 33495.3616732740, 1},
      F{"rev_turned_diff_sphere", 31530.3039685237, 1}, F{"loft_diff_ellipsoid_both", 3117.6442137992, 2}}) {
    const std::string txt = file(f.name); CHECK(!txt.empty()); if (txt.empty()) continue;
    try {
      const std::vector<MixedSolid> v = solidsOfStep(txt, 1e-6); CHECK((int)v.size() == f.solids); if ((int)v.size() != f.solids) continue;
      double vol = 0; for (const MixedSolid& m : v) { CHECK(analyze(m).closed); vol += volume(m); }
      const double d = std::fabs(vol - f.rhino) / f.rhino; worst = std::max(worst, d); CHECK(d < 3e-6); ++n;
    } catch (const std::exception& e) { std::printf("    %s: %s\n", f.name, e.what()); CHECK(false); }
  }
  std::printf("  %d files read; volume against Rhino's own: %.1e (relative, worst)\n", n, worst);
  CHECK(n == 12);
  // a unit vector with rational components always has a rational unit vector across it
  for (const V3& a : {V3(q(2, 3), q(2, 3), q(1, 3)), V3(q(-6, 7), q(2, 7), q(3, 7)), V3(q(0), q(0), q(-1)), V3(q(1, 9), q(-4, 9), q(8, 9)), V3(q(12, 13), q(0), q(-5, 13))}) {
    V3 e; CHECK(patch_detail::unitAcross(a, e) && dot(e, a).sign() == 0 && dot(e, e) == q(1));
  }
  try {  // a cylinder of the kernel on a slanted axis (2, 2, 1) / 3 as an operand of the way through boxes: against the exact engine
    const V3 EX = v3(q(1), q(0), q(0));
    const MixedSolid T = toMixed(solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ));  // a NURBS torus (low degree: the exact engine takes it)
    const MixedSolid C = toMixed(CylinderSolid{Cylinder{V3(q(2), q(1, 4), q(1, 5)), V3(q(2, 3), q(2, 3), q(1, 3)), q(1, 4)}, q(-4), q(4)});
    NurbsExpr ec; CHECK(freeformExprOf(C, ec));
    MixedSolid B; CHECK(booleanFreeform(T, C, Op::Difference, B));
    const MixedSolid G = exactOf(boolean(T, C, Op::Difference));
    CHECK(!hasBoxedVertices(G) && hasBoxedVertices(B) && near(volume(B), volume(G), 1e-7));
    std::printf("  a NURBS torus minus a cylinder on the axis (2, 2, 1) / 3: %.9f through boxes, %.9f by the exact engine\n", volume(B), volume(G));
  } catch (const std::exception& e) { std::printf("    a cylinder on a slanted axis: %s\n", e.what()); CHECK(false); }
}

// ---------------------------------------------------------------- a fifth set written by Rhino 8 (samples/rhino_made5)
// tools/rhino/rhino_make5.py: several operations one after another, the way parts are modelled - blind holes, two balls
// taken out, five tools in a row, a block with a pipe as a handle and a hole across. What these needed: a curve with
// the same patch on both sides is no edge (the plane of a blind hole's bottom runs on through the body); a surface
// written whole and in halves; and, in booleanMany, a point outside every box of a solid's patches along some axis is
// outside it (two solids that are apart, without the exact section - which does not end for a file's long numbers).
// A box with rounded edges as a tool: its planes and quarter cylinders are no whole solids that help (a whole
// cylinder touches the planes, and does not tell the rounded corner from the middle) - the block is built with its
// edges rounded, as one solid: the extrusion of its outline, straight pieces and quarter circles; sides the file does
// not show are put beyond the model.
// Three free-form solids united (the slowest: two minutes): a surface written whole and in halves from different
// numbers (the same patches up to a rounding), and a combination no sector showed - inside all three - valued like
// the combinations nearest to it.
static void testRhinoMade5() {
  std::printf("[STEP files written by Rhino 8, the fifth set: several operations in a row]\n");
  auto file = [](const std::string& name) { std::string t; for (const char* d : {"samples/rhino_made5/", "../samples/rhino_made5/", "../../samples/rhino_made5/", "../../../samples/rhino_made5/"}) { std::ifstream f(std::string(d) + name + ".step", std::ios::binary); if (!f) continue; std::stringstream ss; ss << f.rdbuf(); t = ss.str(); break; } return t; };
  struct F { const char* name; double rhino; bool slow; };
  int n = 0, skipped = 0; double worst = 0;
  for (const F& f : {
      F{"loft_or_ellipsoid_or_pipe", 6739.5671912623, true}, F{"loft_diff_rounded_box", 4333.0287393204, false}, F{"loft_or_rounded_box", 12463.4120007992, false},
      F{"block_with_handle", 6497.6293802551, true}, F{"block_with_handle_drilled", 6244.2913494179, true},
      F{"ellipsoid_slot_ball", 2919.4469699748, false}, F{"loft_blind_hole", 4260.1837941177, false},
      F{"loft_diff_two_balls", 4364.6641271344, false}, F{"loft_five_tools", 3322.4252992263, true},
      F{"loft_side_hole", 4406.1481164880, false}}) {
#ifdef GENERIC_FAST
    if (f.slow) { ++skipped; continue; }
#endif
    const std::string txt = file(f.name); CHECK(!txt.empty()); if (txt.empty()) continue;
    try {
      const std::vector<MixedSolid> v = solidsOfStep(txt, 1e-6); CHECK(v.size() == 1); if (v.size() != 1) continue;
      CHECK(analyze(v[0]).closed && v[0].freeform);
      const double d = std::fabs(volume(v[0]) - f.rhino) / f.rhino; worst = std::max(worst, d); CHECK(d < 3e-6); ++n;
    } catch (const std::exception& e) { std::printf("    %s: %s\n", f.name, e.what()); CHECK(false); }
  }
  std::printf("  %d solids read (%d slow ones left out of the quick run); volume against Rhino's own: %.1e (relative, worst)\n", n, skipped, worst);
}

// ---------------------------------------------------------------- a sixth set written by Rhino 8 (samples/rhino_made6)
// tools/rhino/rhino_make6.py: what the fifth set left out. A box with all twelve edges rounded (balls in its corners), a
// chamfered and a hollowed box (the exact reader); a cone, a ring and a chamfered box as tools; a rounded box turned
// in space as a tool (its frame: three rational unit vectors at right angles near the file's); a body cut by two open
// surfaces over the same rectangle (the walls of the two solids under them lean outward by different amounts).
// Not yet (refused with the reason): a box with edges rounded in all three directions as a tool.
static void testRhinoMade6() {
  std::printf("[STEP files written by Rhino 8, the sixth set]\n");
  auto file = [](const std::string& name) { std::string t; for (const char* d : {"samples/rhino_made6/", "../samples/rhino_made6/", "../../samples/rhino_made6/", "../../../samples/rhino_made6/"}) { std::ifstream f(std::string(d) + name + ".step", std::ios::binary); if (!f) continue; std::stringstream ss; ss << f.rdbuf(); t = ss.str(); break; } return t; };
  struct F { const char* name; double rhino; };
  int n = 0; double worst = 0;
  for (const F& f : {
      F{"box_all_rounded", 8040.9115331221}, F{"box_chamfered", 5810.6666666667},
      F{"box_hollow", 2672.0000000000}, F{"loft_between_two_wavy", 1225.1855978677},
      F{"loft_diff_chamfered_box", 4344.6729796346}, F{"loft_diff_cone", 2389.8024089187},
      F{"loft_diff_torus", 4450.9663341663}, F{"loft_diff_turned_rounded_box", 4274.5962559400},
      F{"loft_diff_all_rounded_box", 4337.3936903953}}) {  // (the box with all 12 edges rounded: quarter cylinders, eighths of spheres)
    const std::string txt = file(f.name); CHECK(!txt.empty()); if (txt.empty()) continue;
    try {
      const std::vector<MixedSolid> v = solidsOfStep(txt, 1e-6); CHECK(v.size() == 1); if (v.size() != 1) continue;
      CHECK(analyze(v[0]).closed);
      const double d = std::fabs(volume(v[0]) - f.rhino) / f.rhino; worst = std::max(worst, d); CHECK(d < 3e-6); ++n;
    } catch (const std::exception& e) { std::printf("    %s: %s\n", f.name, e.what()); CHECK(false); }
  }
  std::printf("  %d solids read; volume against Rhino's own: %.1e (relative, worst)\n", n, worst);
  CHECK(n == 9);
}

// ---------------------------------------------------------------- a side of a patch in a plane, told exactly (nurbs_edgeon.hpp)
// The first part of the positions the way through boxes refuses: an edge of one solid's patches in a plane of the other.
static void testEdgeOnPlane() {
  std::printf("[a side of a patch that lies in a plane: told exactly]\n");
  const V3 EX = v3(q(1), q(0), q(0));
  // a NURBS torus (centre circle of radius 2 in z = 0, tube 1): its patches meet along the circles z = 0 (radius 1 and 3) and z = +-1 (radius 2)
  const NurbsSolid T = solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ);
  int inMiddle = 0, crossing = 0, onTop = 0, touching = 0, elsewhere = 0; Q narrowest(1);
  for (const BezierPatch& p : T.patches) for (int k = 0; k < 4; ++k) {
    const SideOnPlane m = sideOnPlane(p, k, EZ, q(0)), t = sideOnPlane(p, k, EZ, q(1)), e = sideOnPlane(p, k, EZ, q(1, 3));
    if (m.on) { ++inMiddle; if (m.crossing) { ++crossing; if (m.strip < narrowest) narrowest = m.strip; } }
    if (t.on) { ++onTop; if (!t.crossing) ++touching; }
    if (e.on) ++elsewhere;
  }
  // 16 patches: 4 quarters round the axis x 4 quarters round the tube. Each has one side in z = 0 and crosses it there;
  // 8 of them have a side in z = 1 (the top circle) and touch the plane there; no side lies in z = 1/3.
  CHECK(T.patches.size() == 16 && inMiddle == 16 && crossing == 16 && onTop == 8 && touching == 8 && elsewhere == 0);
  std::printf("  torus: %d sides in the middle plane (all crossing it, strips of %.3g and wider), %d in the top plane (all touching), %d in z = 1/3\n", inMiddle, narrowest.toDouble(), onTop, elsewhere);
  // which way: the patch above the plane beside its side says +1, the one below -1 (two of each per quarter round the axis)
  int up = 0, down = 0;
  for (const BezierPatch& p : T.patches) for (int k = 0; k < 4; ++k) { const SideOnPlane m = sideOnPlane(p, k, EZ, q(0)); if (!m.on) continue;
    const V3 mid = p.eval(q(1, 2), q(1, 2)); CHECK(m.crossing == mid[2].sign()); (m.crossing > 0 ? up : down)++; }
  CHECK(up == 8 && down == 8);
  // a slanted plane through a straight side: the wall of an extruded outline against the plane of its own cap (the rim: every wall patch has a side in it, crossing)
  const NurbsSolid E = extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2)));
  int rim = 0; for (const BezierPatch& p : E.patches) for (int k = 0; k < 4; ++k) { const SideOnPlane m = sideOnPlane(p, k, EZ, q(2)); if (m.on) { ++rim; CHECK(m.crossing == -1 && m.strip == q(1)); } }
  CHECK(rim == (int)E.patches.size());
}

// ---------------------------------------------------------------- the points of the fans that caps are made of
// A cap becomes a fan of flat patches around a point of it. With that point in the middle of the cap's corners, two
// solids whose caps have the same middle - a part and a rod that starts on its axis - had a curve through the points
// of both fans, which the way through boxes refuses. The point is moved off the middle (withoutCaps). The judge: the
// exact engine.
static void testFanPoints() {
  std::printf("[caps as fans: two solids whose caps have the same middle]\n");
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  const MixedSolid A = toMixed(extrusionSolid(circle3(O, EX, EY, q(2)), v3(q(0), q(0), q(3))));                                   // a cylinder standing on z = 0, the middle of its bottom at the origin
  const MixedSolid B = toMixed(extrusionSolid(circle3(O, v3(q(0), q(3, 5), q(4, 5)), v3(q(0), q(-4, 5), q(3, 5)), q(1)), v3(q(3), q(0), q(1))));  // a slanted rod starting in x = 0, the middle of its end at the origin too
  int n = 0; double worst = 0;
  for (Op op : {Op::Union, Op::Intersection, Op::Difference}) {
    try {
      MixedSolid R; const bool did = booleanFreeform(A, B, op, R); CHECK(did); if (!did) continue;
      const MixedSolid G = booleanGeneric(A, B, op);
      const double d = std::fabs(volume(R) - volume(G)) / std::max(1.0, volume(G)); worst = std::max(worst, d);
      CHECK(analyze(R).closed && analyze(R).genus == analyze(G).genus && d < 1e-6); ++n;
    } catch (const std::exception& e) { std::printf("    %s\n", e.what()); CHECK(false); }
  }
  std::printf("  %d Booleans: through boxes and by the exact engine, worst volume difference %.1e\n", n, worst);
}

// ---------------------------------------------------------------- an edge of a patch in a flat face of the other solid
// Parts made about common axes and base planes: the equator of an ellipsoid - an edge between its upper and its lower
// patches - in the flat bottom of the body it stands in. The way through boxes used to refuse it (the curve of the two
// patches IS a side of one of them); now the edge is told exactly (nurbs_edgeon.hpp), cut where it crosses the sides of
// the flat patch (exact), and used as a curve of its own kind: a chord of the flat patch, a piece of the seam for the
// two patches along it, which lie on opposite sides of the flat face (docs/M5_ENGINE.md).
// Judges: the exact generic engine where the degrees allow it (a NURBS torus, a revolved cubic, against boxes and
// prisms); for Rhino's solids the volume identities, and the same two solids pushed a little apart along z, both ways
// (a general position, solved by the search as before): the mean of the two volumes is the volume here up to the
// square of the push.
static void testEdgeInFlatFace() {
  std::printf("[an edge of a patch in a flat face of the other solid, the solid crossing that plane along it]\n");
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  const auto clock = [] { return std::chrono::steady_clock::now(); };
  const auto since = [](std::chrono::steady_clock::time_point t) { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  // (1) a NURBS torus (middle circles of radius 1 and 3 in z = 0: edges of its 16 patches) against solids with a flat face in z = 0
  const NurbsSolid torN = solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ);
  const MixedSolid T = toMixed(torN);
  // a profile that leaves the plane z = 0 at (3, 0), comes back through it twice in its first piece and once in its
  // second, and arrives from below: the patches of the first piece have a side in the plane and meet the plane again
  const NurbsSolid wavyN = solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3}),
      {v3(q(3), q(0), q(0)), v3(q(14, 5), q(0), q(1)), v3(q(12, 5), q(0), q(-2)), v3(q(2), q(0), q(1)), v3(q(3, 2), q(0), q(2)), v3(q(1), q(0), q(1)), v3(q(1), q(0), q(-1, 2)),
       v3(q(1), q(0), q(-2)), v3(q(3), q(0), q(-2)), v3(q(3), q(0), q(0))}), O, EZ);
  const MixedSolid W = toMixed(wavyN);
  { const NTopo t = analyze(wavyN); CHECK(t.closed && t.oriented && t.genus == 1); }
  // a prism on a square standing on its corners (6, 0), (0, 6), ...: its bottom becomes a fan of four flat patches
  // around the origin, whose common sides run along the axes - through the corners of the torus's patches
  const MixedSolid diamond = toMixed(extrusionSolid(polyline({v3(q(6), q(0), q(0)), v3(q(0), q(6), q(0)), v3(q(-6), q(0), q(0)), v3(q(0), q(-6), q(0)), v3(q(6), q(0), q(0))}), v3(q(0), q(0), q(2))));
  const MixedSolid cut = boxQ(q(1, 3), q(-4), q(0), q(4), q(4), q(3));
  struct C { const char* what; const MixedSolid* a; MixedSolid b; };
  int n = 0; double worst = 0, sec = 0, secG = 0;
  for (const C& c : {
      C{"torus, a box on the plane of its middle circles (both circles inside the bottom face)", &T, boxQ(q(-4), q(-4), q(0), q(4), q(4), q(3))},
      C{"torus, a box whose bottom face the circles leave through a side", &T, boxQ(q(1, 3), q(-4), q(0), q(4), q(4), q(3))},
      C{"torus, a box below (its top face in the plane), cutting the circles twice", &T, boxQ(q(-4), q(1, 3), q(-2), q(5, 2), q(4), q(0))},
      C{"torus, a prism whose bottom is a fan with sides through the corners of the torus's patches", &T, diamond},
      C{"a revolved cubic that meets the plane again beside its edge, a box on the plane", &W, boxQ(q(-4), q(-4), q(0), q(4), q(4), q(3))},
      C{"... and a box whose bottom face the circles leave through a side", &W, boxQ(q(1, 3), q(-4), q(0), q(4), q(4), q(3))},
      // (the other way round: the flat patch belongs to the first solid, the edge to the second)
      C{"a box whose bottom face the circles leave through a side, torus", &cut, T},
      C{"a prism whose bottom is a fan with sides through the corners of the torus's patches, torus", &diamond, T}})
    for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
      try {
        const auto t0 = clock(); MixedSolid B; const bool did = booleanFreeform(*c.a, c.b, op, B); sec += since(t0); CHECK(did); if (!did) continue;
        const auto t1 = clock(); const MixedSolid G = booleanGeneric(*c.a, c.b, op); secG += since(t1);
        const MTopo tb = analyze(B), tg = analyze(G);
        const double d = std::fabs(vol0(B) - vol0(G)) / std::max(1.0, vol0(G)); worst = std::max(worst, d);
        CHECK(tb.closed && tb.manifold && tb.S == tg.S && tb.genus == tg.genus && d < 1e-6); CHECK(meshGaps(tessellate(B, 16)) == 0); ++n;
        if (!(tb.closed && tb.S == tg.S && tb.genus == tg.genus && d < 1e-6)) std::printf("    %s, op %d: volume %.9f against %.9f, shells %zu / %zu, genus %lld / %lld\n", c.what, (int)op, vol0(B), vol0(G), tb.S, tg.S, tb.genus, tg.genus);
      } catch (const std::exception& e) { std::printf("    %s, op %d: %s\n", c.what, (int)op, e.what()); CHECK(false); }
    }
  std::printf("  %d Booleans with an edge in a flat face: through boxes (%.1f s) and by the exact engine (%.1f s), worst volume difference %.1e (relative)\n", n, sec, secG, worst);
  // ... the parts: what the curves of two surfaces say there, and that the cases above are the ones meant
  { SsiOptions o; o.edgeOnPlane = true;
    auto count = [&](const NurbsSolid& a, const NurbsSolid& b, int& arcs, int& shadows, int& crossings, int& inside, int& onSide) {
      const SurfaceIntersection I = intersectSurfaces(a.patches, withoutCaps(b).patches, o); arcs = shadows = crossings = inside = onSide = 0;
      for (const auto& row : I.pairs) for (const PatchIntersection& pr : row) {
        for (const SsiCurve& cv : pr.curves) if (cv.seamOf >= 0) { ++arcs; shadows += cv.shadow; }
        for (const SsiNode& nd : pr.nodes) if (nd.seam == 1) (nd.cross >= 0 ? crossings : nd.cross == -2 ? inside : onSide)++;
      }
      for (const SurfaceCurve& c : I.curves) CHECK(c.closed);
      return (int)I.curves.size();
    };
    int arcs, shadows, crossings, inside, onSide;
    // both circles whole in one flat patch: 8 edges, each found from its two patches; every end a corner inside the flat patch
    const NurbsSolid boxN = extrusionSolid(polyline({v3(q(-4), q(-4), q(0)), v3(q(4), q(-4), q(0)), v3(q(4), q(4), q(0)), v3(q(-4), q(4), q(0)), v3(q(-4), q(-4), q(0))}), v3(q(0), q(0), q(3)));
    const NurbsSolid diaN = extrusionSolid(polyline({v3(q(6), q(0), q(0)), v3(q(0), q(6), q(0)), v3(q(-6), q(0), q(0)), v3(q(0), q(-6), q(0)), v3(q(6), q(0), q(0))}), v3(q(0), q(0), q(2)));
    // (the caps of these become fans around the origin. The square's fan has its common sides along the diagonals: every
    // quarter of a circle crosses one; the other's along the axes: every quarter ends on one, in a corner of the torus's patches)
    CHECK(count(torN, boxN, arcs, shadows, crossings, inside, onSide) == 2 && arcs == 32 && shadows == 16 && crossings == 16 && inside == 16 && onSide == 0);
    { const int nc = count(torN, diaN, arcs, shadows, crossings, inside, onSide); std::printf("  (the fan of the other prism: %d curves, %d arcs, %d copies, %d crossings, %d corners inside, %d corners on sides)\n", nc, arcs, shadows, crossings, inside, onSide);
      CHECK(nc == 2 && arcs == 2 * shadows); }
    // without the option: refused until 2026-12-02; now the general search proves an edge on the other patch by itself
    // (the NURBS side's seamRun) and finds the same two circles, each closed
    { const SurfaceIntersection I0 = intersectSurfaces(torN.patches, withoutCaps(boxN).patches); int closed = 0; for (const SurfaceCurve& c : I0.curves) closed += c.closed;
      CHECK(I0.curves.size() == 2 && closed == 2); }
    // the revolved cubic: its patches beside the circle of radius 3 are to be cut (they meet the plane again), the torus's are not
    int toCut = 0, toCutT = 0; const NurbsSolid capless = withoutCaps(boxN);
    for (const BezierPatch& f : capless.patches) { const nssi_detail::FlatPatch fl = nssi_detail::flatPatch(f); if (!fl.flat) continue; bool alongS; Q value;
      for (const BezierPatch& p : wavyN.patches) toCut += nssi_detail::seamStripCut(p, f, fl, alongS, value);
      for (const BezierPatch& p : torN.patches) toCutT += nssi_detail::seamStripCut(p, f, fl, alongS, value); }
    CHECK(toCut > 0 && toCutT == 0);
    std::printf("  the parts: the two circles in a square's fan, 32 arcs (16 of them the copies of the patch across), 16 crossings of seams, 16 corners inside; in a fan along the axes 16 arcs, 16 corners on sides of the fan; %d patches of the revolved cubic to cut first\n", toCut);
  }
  // (2) solids with planar faces only: an edge of a prism in a face of a box, the prism passing through that plane
  // there. The judge: the exact Boolean of planar solids.
  { const MixedSolid prism = toMixed(extrusionSolid(polyline({v3(q(1), q(0), q(-1)), v3(q(2), q(0), q(0)), v3(q(1), q(0), q(2)), v3(q(-1), q(0), q(2)), v3(q(-2), q(0), q(0)), v3(q(-1), q(0), q(-1)), v3(q(1), q(0), q(-1))}), v3(q(0), q(3), q(0))));
    int m = 0; double w2 = 0;
    for (const MixedSolid& bx : {boxQ(q(-4), q(-4), q(-3), q(4), q(4), q(0)), boxQ(q(-4), q(1), q(-3), q(4), q(2), q(0)), boxQ(q(-4), q(1), q(0), q(1, 3), q(5), q(3))})
      for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
        try { MixedSolid B; CHECK(booleanFreeform(prism, bx, op, B)); const MixedSolid G = boolean(prism, bx, op);
          const double d = std::fabs(vol0(B) - vol0(G)) / std::max(1.0, vol0(G)); w2 = std::max(w2, d);
          CHECK(analyze(B).closed && analyze(B).S == analyze(G).S && analyze(B).genus == analyze(G).genus && d < 1e-6); ++m;
        } catch (const std::exception& e) { std::printf("    a prism and a box, op %d: %s\n", (int)op, e.what()); CHECK(false); }
      }
    std::printf("  %d Booleans of a prism with edges in a face of a box: against the exact Boolean of planar solids, worst %.1e\n", m, w2);
  }
  // (3) three solids: (torus - a cylinder along z) + the box on the middle plane. The cylinder through the middle of the
  // tube stays away from the two circles: solved, against two exact Booleans in a row.
  const MixedSolid base = boxQ(q(-4), q(-4), q(0), q(4), q(4), q(3));
  { const MixedSolid cyl = toMixed(extrusionSolid(circle3(v3(q(2), q(1, 3), q(-2)), EX, EY, q(1, 2)), v3(q(0), q(0), q(4))));
    try { MixedSolid f1, f2; CHECK(booleanFreeform(T, cyl, Op::Difference, f1) && booleanFreeform(f1, base, Op::Union, f2));
      const MixedSolid g = booleanGeneric(booleanGeneric(T, cyl, Op::Difference), base, Op::Union);
      CHECK(f2.freeform && f2.freeform->solids.size() == 3 && analyze(f2).closed && analyze(f2).genus == analyze(g).genus && near(vol0(f2), vol0(g), 1e-6));
    } catch (const std::exception& e) { std::printf("    (torus - cylinder) + box: %s\n", e.what()); CHECK(false); } }
  // (3b) the third solid's surface THROUGH the edge where it lies in the face: the point on the three surfaces lies on
  // an edge of the torus's patches. It is the crossing of the edge curve with the third patch (seamTriples: proved),
  // a point of the arc, a crossing of two chords in the box's face, and the end of the third solid's curves on the two
  // patches along the edge. (X = a cylinder along z through the outer circle, a box across it, a slanted cylinder
  // across both circles; (torus op1 X) op2 box against two exact Booleans in a row.)
  { struct C3 { const char* what; MixedSolid x; std::vector<Op> first; };
    int m = 0; double w3 = 0, s3 = 0, g3 = 0; const std::vector<Op> all{Op::Difference, Op::Union, Op::Intersection};
    for (const C3& c : {C3{"a cylinder along z through the outer circle", toMixed(extrusionSolid(circle3(v3(q(3), q(1, 3), q(-2)), EX, EY, q(1, 2)), v3(q(0), q(0), q(4)))), all},
                        C3{"a box across the outer circle", boxQ(q(5, 2), q(-1, 3), q(-1, 2), q(5), q(3, 7), q(2)), {Op::Union}},
                        C3{"a slanted cylinder across both circles", toMixed(extrusionSolid(circle3(v3(q(-1, 3), q(1, 5), q(-2)), EX, EY, q(9, 4)), v3(q(1, 2), q(0), q(4)))), {Op::Difference}}})
      for (const Op op1 : c.first) for (const Op op2 : {Op::Union, Op::Intersection, Op::Difference}) {
        try { const auto t0 = clock(); MixedSolid f1, f2; CHECK(booleanFreeform(T, c.x, op1, f1) && booleanFreeform(f1, base, op2, f2)); s3 += since(t0);
          const auto t1 = clock(); const MixedSolid g = booleanGeneric(booleanGeneric(T, c.x, op1), base, op2); g3 += since(t1);
          const double d = std::fabs(vol0(f2) - vol0(g)) / std::max(1.0, vol0(g)); w3 = std::max(w3, d);
          CHECK(f2.freeform && f2.freeform->solids.size() == 3 && analyze(f2).closed && analyze(f2).S == analyze(g).S && analyze(f2).genus == analyze(g).genus && d < 1e-6); CHECK(meshGaps(tessellate(f2, 16)) == 0); ++m;
        } catch (const std::exception& e) { std::printf("    (torus op %d %s) op %d box: %s\n", (int)op1, c.what, (int)op2, e.what()); CHECK(false); }
      }
    std::printf("  %d Booleans of three solids, the third one's surface through the edge in the face: through boxes (%.1f s) and by two exact Booleans (%.1f s), worst %.1e\n", m, s3, g3, w3);
  }
  // (3c) an end of the edge on a side of the flat patch (the node kind cross == -3): a box whose faces are laid out
  // here, each cut in four (or two) through the middle - the common sides of the four flat patches of its bottom run
  // along the x and the y axis, through the corners of the torus's patches on the two circles.
  { NurbsSolid G;
    auto quad = [&](const V3& n, const V3& a, const V3& b, const V3& c, const V3& d) {
      BezierPatch bp; bp.du = bp.dv = 1; bp.u0 = bp.v0 = q(0); bp.u1 = bp.v1 = q(1); bp.h = {toH(a, q(1)), toH(d, q(1)), toH(b, q(1)), toH(c, q(1))};
      G.patches.push_back(bp); G.flip.push_back(dot(n, cross(b - a, d - a)).sign() < 0); };
    const long long X[3] = {-4, 0, 4}, Z[2] = {0, 3};
    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) for (int k = 0; k < 2; ++k)  // bottom and top
      quad(v3(q(0), q(0), q(k ? 1 : -1)), v3(q(X[i]), q(X[j]), q(Z[k])), v3(q(X[i + 1]), q(X[j]), q(Z[k])), v3(q(X[i + 1]), q(X[j + 1]), q(Z[k])), v3(q(X[i]), q(X[j + 1]), q(Z[k])));
    for (int i = 0; i < 2; ++i) for (int k = 0; k < 2; ++k) {  // the four walls, each in two
      const long long w = k ? 4 : -4;
      quad(v3(q(0), q(k ? 1 : -1), q(0)), v3(q(X[i]), q(w), q(0)), v3(q(X[i + 1]), q(w), q(0)), v3(q(X[i + 1]), q(w), q(3)), v3(q(X[i]), q(w), q(3)));
      quad(v3(q(k ? 1 : -1), q(0), q(0)), v3(q(w), q(X[i]), q(0)), v3(q(w), q(X[i + 1]), q(0)), v3(q(w), q(X[i + 1]), q(3)), v3(q(w), q(X[i]), q(3)));
    }
    { const NTopo t = analyze(G); CHECK(t.closed && t.oriented && t.genus == 0 && near(volume(G), 192.0, 1e-12)); }
    SsiOptions o; o.edgeOnPlane = true; int onSide = 0, arcs = 0;
    { const SurfaceIntersection I = intersectSurfaces(torN.patches, G.patches, o);
      for (const auto& row : I.pairs) for (const PatchIntersection& pr : row) { for (const SsiCurve& cv : pr.curves) arcs += cv.seamOf >= 0 && !cv.shadow; for (const SsiNode& nd : pr.nodes) onSide += nd.seam == 1 && nd.cross == -3; } }
    CHECK(arcs == 8 && onSide == 16);  // (eight quarters of circles, both ends of each on a side of its flat patch)
    int m = 0; double w4 = 0;
    for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
      try { const NurbsCsg C = evaluate(combine(exprOf(torN), exprOf(G), op)); const MixedSolid ref = booleanGeneric(T, base, op);
        const double d = std::fabs(C.volume - vol0(ref)) / std::max(1.0, vol0(ref)); w4 = std::max(w4, d);
        CHECK(C.closed && (long long)C.genus == analyze(ref).genus && C.S == analyze(ref).S && d < 1e-6); ++m;
      } catch (const std::exception& e) { std::printf("    torus and a box laid out in quarters, op %d: %s\n", (int)op, e.what()); CHECK(false); }
    }
    std::printf("  %d Booleans with the ends of the edges on sides of the flat patches (16 such ends): against the exact engine, worst %.1e\n", m, w4);
  }
  // (4) refused, as before (never guessed):
  //   the box on the top circle of the torus: the edge lies in the face, but the torus touches the plane there;
  CHECK(refusal([&] { MixedSolid R; booleanFreeform(T, boxQ(q(-4), q(-4), q(1), q(4), q(4), q(3)), Op::Union, R); }) == "unsupported");
  //   a third solid's surface that passes through an end of the edge (a cylinder along z through the corner (3, 0, 0) of
  //   four patches), or two more solids whose surfaces cross the edge in the same point (four surfaces through a point);
  { auto zCyl = [&](const Q& cx, const Q& cy) { return toMixed(extrusionSolid(circle3(v3(cx, cy, q(-2)), EX, EY, q(1, 2)), v3(q(0), q(0), q(4)))); };
    CHECK(refusal([&] { MixedSolid f1, R; booleanFreeform(T, zCyl(q(33, 10), q(2, 5)), Op::Difference, f1); booleanFreeform(f1, base, Op::Union, R); }) == "unsupported");
    CHECK(refusal([&] { MixedSolid f1, f2, R; booleanFreeform(T, zCyl(q(11, 5), q(27, 10)), Op::Difference, f1); booleanFreeform(f1, zCyl(q(21, 10), q(2)), Op::Difference, f2); booleanFreeform(f2, base, Op::Union, R); }) == "unsupported"); }
  //   ... and the part itself (seamTriples), on single flat patches as the third surface, through the point
  //   (9/5, 12/5, 0) of the outer circle: across the circle - found, once from each of the two patches along the edge;
  //   in a plane through the circle's tangent there - it touches the edge: refused; through the corner (3, 0, 0): refused.
  { auto flatQuad = [&](const V3& c, const V3& e1, const V3& e2) { BezierPatch bp; bp.du = bp.dv = 1; bp.u0 = bp.v0 = q(0); bp.u1 = bp.v1 = q(1); bp.h = {toH(c - e1 - e2, q(1)), toH(c - e1 + e2, q(1)), toH(c + e1 - e2, q(1)), toH(c + e1 + e2, q(1))}; return bp; };
    const V3 P = v3(q(9, 5), q(12, 5), q(0)), rad = v3(q(3, 5), q(4, 5), q(0)), tan = v3(q(-4, 5), q(3, 5), q(0));
    const BezierPatch across = flatQuad(P, rad, EZ), touching = flatQuad(P, tan, rad + EZ), corner = flatQuad(v3(q(3), q(0), q(0)), v3(q(1, 2), q(1, 2), q(0)), EZ);
    NurbsSolid baseN; CHECK(nurbsSolidOfPlanar(base, baseN)); int found = 0, touched = 0, atEnd = 0, strips = 0;
    for (const BezierPatch& f : baseN.patches) for (const BezierPatch& p : torN.patches) {
      nssi_detail::SeamCand cd; const nssi_detail::FlatPatch ff = nssi_detail::flatPatch(f);
      if (!nssi_detail::seamFind(p, f, nssi_detail::flatPatch(p), ff, {}, cd) || cd.arcs.empty()) continue;
      ++strips; CHECK(cd.role == 0);
      auto count = [&](const BezierPatch& x, int& refused) { try { return (int)nssi_detail::seamTriples(p, cd.k, f, ff, cd.arcs, x, SsiOptions()).size(); } catch (const ncut_detail::Unsupported&) { ++refused; return 0; } };
      int none = 0; found += count(across, none); CHECK(none == 0); CHECK(count(touching, touched) == 0); CHECK(count(corner, atEnd) == 0);
    }
    CHECK(strips == 16 && found == 2 && touched == 2 && atEnd == 4);
    std::printf("  the part: a third patch across the edge: %d points (one from each patch along the edge); touching the edge: refused %d times; through an end of the edge: refused %d times\n", found, touched, atEnd); }
  //   a prism that rests with an edge in the top of a box (its two faces along the edge on the same side: it touches);
  { const MixedSolid wedge = toMixed(extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(1), q(0), q(1)), v3(q(0), q(0), q(2)), v3(q(-1), q(0), q(1)), v3(q(0), q(0), q(0))}), v3(q(0), q(3), q(0))));
    // (solved since 2026-12-02 - see (11): the face is not cut along an edge that only touches it. Two shells, 192 + 6.)
    { const MixedSolid bx = boxQ(q(-4), q(-4), q(-3), q(4), q(4), q(0)); MixedSolid R; CHECK(booleanFreeform(wedge, bx, Op::Union, R));
      const MTopo tr = analyze(R), tg = analyze(boolean(wedge, bx, Op::Union)); CHECK(tr.closed && tr.manifold && tr.S == 2 && tr.S == tg.S && tr.genus == tg.genus && near(vol0(R), 198.0, 1e-9)); } }
  //   an edge in a curved patch of the other solid (the torus's top circle on a cylinder about the same axis, crossing it);
  CHECK(refusal([&] { MixedSolid R; booleanFreeform(T, toMixed(extrusionSolid(circle3(v3(q(0), q(0), q(-3)), EX, EY, q(2)), v3(q(0), q(0), q(6)))), Op::Union, R); }) == "unsupported");
  //   a prism symmetric about the plane: the fan of its cap has sides in the plane that end in the fan's pole.
  { const MixedSolid sym = toMixed(extrusionSolid(polyline({v3(q(1), q(0), q(-1)), v3(q(2), q(0), q(0)), v3(q(1), q(0), q(1)), v3(q(-1), q(0), q(1)), v3(q(-2), q(0), q(0)), v3(q(-1), q(0), q(-1)), v3(q(1), q(0), q(-1))}), v3(q(0), q(3), q(0))));
    const MixedSolid bx = boxQ(q(-4), q(-4), q(-3), q(4), q(4), q(0)); MixedSolid R; std::string why = "ok";
    try { booleanFreeform(sym, bx, Op::Union, R); } catch (const BoolError& e) { why = e.stage; }
    std::printf("  a prism symmetric about the plane: %s", why == "ok" ? "solved" : "refused");
    if (why == "ok") { const double ref = volume(boolean(sym, bx, Op::Union)); std::printf(", %.9f against %.9f exactly", volume(R), ref); CHECK(analyze(R).closed && near(volume(R), ref, 1e-7)); } else CHECK(why == "unsupported");
    std::printf("\n"); }
  // (5) two solids read from Rhino's files: an ellipsoid minus a cylinder (rhino_made2) and a lofted solid (rhino_made).
  // The ellipsoid's equator - an edge of its patches - lies in the plane z = 0 of the loft's bottom cap and crosses the
  // cap's outline. The judges: the volume identities, and the same Booleans with the loft pushed along z by +-1/16 and
  // +-1/64 (general positions): the mean of a pair is the volume here up to the square of the push, and the two means
  // together (Richardson) up to its fourth power.
  { const std::string ta = rhinoMade2("ellipsoid_diff_cyl"), tb = rhinoMade("loft"); CHECK(!ta.empty() && !tb.empty());
    if (!ta.empty() && !tb.empty()) try {
      const MixedSolid A = solidsOfStep(ta, 1e-6).at(0), B = solidsOfStep(tb, 1e-6).at(0); double v[3] = {0, 0, 0}; int k = 0; const auto t0 = clock();
      for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) { const MixedSolid R = boolean(A, B, op); CHECK(analyze(R).closed && R.freeform && R.freeform->solids.size() == 3); v[k++] = vol0(R); }
      const double secHere = since(t0), va = vol0(A), vb = vol0(B);
      CHECK(near(va + vb, v[0] + v[1], 1e-6) && near(va, v[2] + v[1], 1e-6));
      NurbsExpr ea, eb; CHECK(freeformExprOf(A, ea) && freeformExprOf(B, eb));
      auto pushed = [&](const Q& dz) { NurbsExpr e = eb; for (NurbsSolid& s : e.solids) { for (BezierPatch& p : s.patches) for (H4& h : p.h) h[2] = h[2] + dz * h[3]; for (NurbsSolid::Cap& c : s.caps) c.d = c.d + c.n[2] * dz; } return e; };
      auto volumes = [&](const NurbsExpr& e2) { std::vector<NurbsSolid> S = ea.solids; S.insert(S.end(), e2.solids.begin(), e2.solids.end());
        std::vector<std::function<bool(unsigned)>> fs; for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) fs.push_back(combine(ea, e2, op).formula);
        std::array<double, 3> r{0, 0, 0}; const std::vector<NurbsCsg> R = booleanMany(S, fs); for (int i = 0; i < 3; ++i) { CHECK(R[(size_t)i].closed); r[(size_t)i] = R[(size_t)i].volume; } return r; };
      const auto t1 = clock(); const std::array<double, 3> here = volumes(eb), p16 = volumes(pushed(q(1, 16))), m16 = volumes(pushed(q(-1, 16))), p64 = volumes(pushed(q(1, 64))), m64 = volumes(pushed(q(-1, 64)));
      double worstMean = 0, worstRich = 0;
      for (size_t i = 0; i < 3; ++i) { const double mean16 = 0.5 * (p16[i] + m16[i]), mean64 = 0.5 * (p64[i] + m64[i]), rich = mean64 + (mean64 - mean16) / 15;
        worstMean = std::max(worstMean, std::fabs(mean64 - here[i]) / here[i]); worstRich = std::max(worstRich, std::fabs(rich - here[i]) / here[i]);
        CHECK(near(here[i], v[i], 1e-6) && std::fabs(mean64 - here[i]) < 2e-5 * here[i] && std::fabs(rich - here[i]) < 1e-6 * here[i]); }
      std::printf("  Rhino's ellipsoid minus cylinder and Rhino's loft (the equator in the plane of the loft's bottom): union %.6f, intersection %.6f, difference %.6f in %.1f s;\n"
                  "    identities %.1e and %.1e; against the loft pushed by +-1/64: %.1e, with +-1/16 (Richardson): %.1e (relative; %.1f s)\n",
                  v[0], v[1], v[2], secHere, std::fabs(va + vb - v[0] - v[1]) / (va + vb), std::fabs(va - v[2] - v[1]) / va, worstMean, worstRich, since(t1));
    } catch (const std::exception& e) { std::printf("    Rhino's ellipsoid minus cylinder and loft: %s\n", e.what()); CHECK(false); }
  }
  // (6) Rhino's box under a wavy sheet (rhino_made3: two solids) and Rhino's extrusion minus a cylinder (rhino_made2:
  // two more), as the files are. Three special positions at once: the two stand on the same plane z = 0 with their
  // bottoms overlapping (flush faces, on the same side: their rims cross, three curves end in such a point); a vertex
  // of the extrusion - the corner (12, 0, 0) where the seam of its wall stands on its outline - lies on an edge of
  // the box; and that seam, the straight edge standing on (12, 0), lies in the box's face y = 0, where the wavy
  // sheet and the cylinder both cross it (third surfaces through an edge in a flat face).
  // The judges: the volume identities; and the same pair with the extrusion (and its cylinder) lowered by 1/3 - no
  // flush faces and no vertex on an edge then, the rest as in the files. The extrusion has the same section at every
  // height and the hole stays under the sheet, so the three volumes are the same numbers. That lowered position is
  // itself checked against the extrusion pushed along y by +-1/64 (general positions; the mean is the volume up to the
  // square of the push).
  { std::string ta; for (const char* d : {"samples/rhino_made3/", "../samples/rhino_made3/", "../../samples/rhino_made3/", "../../../samples/rhino_made3/"}) { std::ifstream f(std::string(d) + "box_under_wavy.step", std::ios::binary); if (!f) continue; std::stringstream ss; ss << f.rdbuf(); ta = ss.str(); break; }
    const std::string tb = rhinoMade2("extrusion_diff_cyl"); CHECK(!ta.empty() && !tb.empty());
    if (!ta.empty() && !tb.empty()) try {
      const MixedSolid A = solidsOfStep(ta, 1e-6).at(0), B = solidsOfStep(tb, 1e-6).at(0);
      NurbsExpr ea, eb; CHECK(freeformExprOf(A, ea) && freeformExprOf(B, eb) && ea.solids.size() == 2 && eb.solids.size() == 2);
      auto pushed = [&](const Q& dy, const Q& dz) { NurbsExpr e = eb;
        for (NurbsSolid& s : e.solids) { for (BezierPatch& p : s.patches) for (H4& h : p.h) { h[1] = h[1] + dy * h[3]; h[2] = h[2] + dz * h[3]; } for (NurbsSolid::Cap& c : s.caps) c.d = c.d + c.n[1] * dy + c.n[2] * dz; } return e; };
      int triples = 0;
      auto volumes = [&](const NurbsExpr& e2) { std::vector<NurbsSolid> S = ea.solids; S.insert(S.end(), e2.solids.begin(), e2.solids.end());
        std::vector<std::function<bool(unsigned)>> fs; for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) fs.push_back(combine(ea, e2, op).formula);
        std::array<double, 3> r{0, 0, 0}; const std::vector<NurbsCsg> R = booleanMany(S, fs); for (int i = 0; i < 3; ++i) { CHECK(R[(size_t)i].closed); r[(size_t)i] = R[(size_t)i].volume; } triples = R[0].triples; return r; };
      const auto t0 = clock(); const std::array<double, 3> filed = volumes(eb); const double secFiled = since(t0); const int triplesFiled = triples;
      const double va = vol0(A), vb = vol0(B);
      CHECK(near(va + vb, filed[0] + filed[1], 1e-6) && near(va, filed[2] + filed[1], 1e-6));
      // ... and through boolean(), as a solid of the kernel (one of the three: the table above is the same for all)
      { const MixedSolid R = boolean(A, B, Op::Intersection); CHECK(analyze(R).closed && R.freeform && R.freeform->solids.size() == 4 && near(vol0(R), filed[1], 1e-5)); }
      const auto t1 = clock(); const Q down = q(-1, 3);
      const std::array<double, 3> low = volumes(pushed(q(0), down)), p64 = volumes(pushed(q(1, 64), down)), m64 = volumes(pushed(q(-1, 64), down));
      double worstLow = 0, worstMean = 0;
      for (size_t i = 0; i < 3; ++i) { const double mean64 = 0.5 * (p64[i] + m64[i]);
        worstLow = std::max(worstLow, std::fabs(filed[i] - low[i]) / low[i]); worstMean = std::max(worstMean, std::fabs(mean64 - low[i]) / low[i]);
        CHECK(std::fabs(filed[i] - low[i]) < 1e-7 * low[i] && std::fabs(mean64 - low[i]) < 2e-5 * low[i]); }
      std::printf("  Rhino's box under a wavy sheet and Rhino's extrusion minus cylinder, as the files are (bottoms flush, a vertex on an edge, the extrusion's seam in the box's face y = 0 crossed by the sheet and by the cylinder):\n"
                  "    union %.6f, intersection %.6f, difference %.6f in %.1f s (%d points on three surfaces); identities %.1e and %.1e;\n"
                  "    against the same with the extrusion lowered by 1/3 (no flush faces; the same volumes): %.1e; that one against the extrusion pushed along y by +-1/64: %.1e (relative; %.1f s)\n",
                  filed[0], filed[1], filed[2], secFiled, triplesFiled, std::fabs(va + vb - filed[0] - filed[1]) / (va + vb), std::fabs(va - filed[2] - filed[1]) / va, worstLow, worstMean, since(t1));
    } catch (const std::exception& e) { std::printf("    Rhino's box under a wavy sheet and extrusion minus cylinder: %s\n", e.what()); CHECK(false); }
  }
  // (7) flush faces (nurbs_csg.hpp; the plain cases are in tests_nurbs_csg) in the positions that were still refused:
  // the two faces on the same side of their plane with rims that cross (three curves end where they cross: the two
  // rims and the curve of the two walls), and a vertex of one solid on an edge of the other, in the common plane
  // (rimPair: the rim's arcs in the other face exactly). Caps cut into fans, a free-form outline, either order.
  // Judges: the exact Boolean of planar solids, and the exact generic engine for the free-form extrusion.
  { const MixedSolid E = toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(0), q(0), q(3))));
    auto prismOn = [&](std::initializer_list<std::pair<long long, long long>> pts, long long z0, long long h) { std::vector<V3> p; for (const auto& a : pts) p.push_back(v3(q(a.first), q(a.second), q(z0))); p.push_back(p.front()); return toMixed(extrusionSolid(polyline(p), v3(q(0), q(0), q(h)))); };
    const MixedSolid P = prismOn({{0, 0}, {5, 1}, {4, 4}, {1, 3}}, 0, 3), box = boxQ(q(0), q(0), q(0), q(4), q(4), q(2)), wide = boxQ(q(2), q(-2), q(0), q(8), q(3, 2), q(2));
    struct C { const char* what; MixedSolid a, b; bool planar; };
    int m = 0, refused = 0; double w = 0, sec = 0;
    for (const C& c : {C{"a prism and a box across its rim, on the same side of the plane", P, boxQ(q(2), q(-1), q(0), q(7), q(2), q(2)), true},
                       C{"a prism and a box inside its cap", P, boxQ(q(2), q(3, 2), q(0), q(3), q(5, 2), q(2)), true},
                       C{"a prism and a box below it, across its rim (back to back)", P, boxQ(q(2), q(-1), q(-2), q(7), q(2), q(0)), true},
                       C{"a free-form extrusion and a box across its rim, on the same side", E, wide, false},
                       C{"a free-form extrusion and a box inside its cap", E, boxQ(q(1), q(1, 2), q(0), q(3), q(3, 2), q(2)), false},
                       C{"a free-form extrusion and a box below it (back to back)", E, boxQ(q(2), q(-2), q(-2), q(8), q(3, 2), q(0)), false},
                       C{"the box first, the free-form extrusion second", wide, E, false},
                       C{"a prism with a pentagon as its cap (a fan of five) and a box", prismOn({{-1, -1}, {3, -2}, {5, 2}, {2, 5}, {-2, 3}}, 0, 3), boxQ(q(1), q(-3), q(0), q(6), q(1), q(2)), true},
                       // a vertex of one solid on an edge of the other, in the common plane:
                       C{"a vertex of a prism on an edge of the box, its rim crossing the edge there", box, prismOn({{1, 1}, {4, 2}, {6, 5}, {2, 3}}, 0, 3), true},
                       C{"... the same back to back", box, prismOn({{1, 1}, {4, 2}, {6, 5}, {2, 3}}, -3, 3), true},
                       // (refused until 2026-12-02, solved since - the exact curve of two flat patches, see testFlatByFlat:
                       // a corner of the box on an edge of the prism away from the flush faces, the prism higher than the box)
                       C{"a vertex on a vertex, and a corner of the box on an edge of the prism above", box, prismOn({{1, 1}, {4, 4}, {1, 5}}, 0, 3), true}})
      for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
        try { const auto t0 = clock(); MixedSolid B; const bool did = booleanFreeform(c.a, c.b, op, B); sec += since(t0); CHECK(did); if (!did) continue;
          const MixedSolid G = c.planar ? boolean(c.a, c.b, op) : booleanGeneric(c.a, c.b, op);
          const double d = std::fabs(vol0(B) - vol0(G)) / std::max(1.0, vol0(G)); w = std::max(w, d);
          if (B.faces.empty() || G.faces.empty()) { CHECK(B.faces.empty() && G.faces.empty()); ++m; continue; }
          const MTopo tb = analyze(B), tg = analyze(G);
          CHECK(tb.closed && tb.manifold && tb.S == tg.S && tb.genus == tg.genus && d < 1e-6); CHECK(meshGaps(tessellate(B, 16)) == 0); ++m;
          if (!(tb.closed && tb.S == tg.S && tb.genus == tg.genus && d < 1e-6)) std::printf("    %s, op %d: volume %.9f against %.9f, shells %zu / %zu, genus %lld / %lld\n", c.what, (int)op, vol0(B), vol0(G), tb.S, tg.S, tb.genus, tg.genus);
        } catch (const std::exception& e) { std::printf("    %s, op %d: %s\n", c.what, (int)op, e.what()); CHECK(false); }
      }
    // (Edges that overlap: see (9). An edge that only touches a face - a vertex of the prism on an edge of the box, its
    // rim staying inside: see (11).)
    std::printf("  %d Booleans with flush faces (same side, back to back, a vertex on an edge): against the exact engines, worst %.1e (through boxes %.1f s); %d degenerate positions refused\n", m, w, sec, refused);
  }
  // (9) edges of the two solids that overlap, and corners that coincide: boxes of the same footprint stacked, a box on a
  // plate with edges lined up, boxes side by side with a wall and edges in common, the same box twice, a vertex in a
  // vertex. Along such an edge no curve runs; its ends are vertices of both solids, nothing is handed across it, and
  // where one face of each solid is left along it the two are neighbours (nurbs_csg.hpp: coincide). The pairs of
  // patches there have no curve: an edge along the border of the other patch, or two flat polygons that only touch
  // in a point (nurbs_ssi.hpp: sideInFlat, flatTouch). The judge: the exact Boolean of planar solids.
  { auto prismOn = [&](std::initializer_list<std::pair<long long, long long>> pts, long long z0, long long h) { std::vector<V3> p; for (const auto& a : pts) p.push_back(v3(q(a.first), q(a.second), q(z0))); p.push_back(p.front()); return toMixed(extrusionSolid(polyline(p), v3(q(0), q(0), q(h)))); };
    const MixedSolid box = boxQ(q(0), q(0), q(0), q(4), q(4), q(2));
    struct C { const char* what; MixedSolid a, b; };
    int m = 0, refused = 0; double w = 0;
    for (const C& c : {C{"boxes of the same footprint, stacked", box, boxQ(q(0), q(0), q(-2), q(4), q(4), q(0))},
                       C{"a box on a plate, one edge lined up", boxQ(q(-2), q(0), q(-1), q(8), q(6), q(0)), box},
                       C{"a box on a plate in its corner", boxQ(q(0), q(0), q(-1), q(8), q(6), q(0)), box},
                       C{"two boxes on a plane with a wall and edges in common", box, boxQ(q(1), q(0), q(0), q(6), q(3), q(1))},
                       C{"the same box twice", box, box},
                       C{"a box in a corner of a box, three faces flush", box, boxQ(q(0), q(0), q(0), q(2), q(3), q(1))},
                       C{"boxes side by side, the same wall", box, boxQ(q(4), q(0), q(0), q(6), q(4), q(2))},
                       C{"a vertex of a prism in a vertex of the box, the prism as high as the box", box, prismOn({{1, 1}, {4, 4}, {1, 5}}, 0, 2)},
                       C{"... back to back", box, prismOn({{1, 1}, {4, 4}, {1, 5}}, -1, 1)},
                       C{"... the prism first", prismOn({{1, 1}, {4, 4}, {1, 5}}, -1, 1), box},
                       // (refused until 2026-12-02: two rims that end in one corner of the other face - two curves in one
                       // corner of a patch; a corner on an edge away from flush faces - a prism lower than the box)
                       C{"a vertex in a vertex, both rims running into the other face", box, prismOn({{1, 1}, {4, 4}, {1, 3}}, 0, 2)},
                       C{"a vertex in a vertex, the prism lower than the box", box, prismOn({{1, 1}, {4, 4}, {1, 5}}, 0, 1)}})
      for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
        try { MixedSolid B; const bool did = booleanFreeform(c.a, c.b, op, B); CHECK(did); if (!did) continue;
          const MixedSolid G = boolean(c.a, c.b, op);
          const double d = std::fabs(vol0(B) - vol0(G)) / std::max(1.0, vol0(G)); w = std::max(w, d);
          if (B.faces.empty() || G.faces.empty()) { CHECK(B.faces.empty() && G.faces.empty()); ++m; continue; }
          const MTopo tb = analyze(B), tg = analyze(G);
          CHECK(tb.closed && tb.S == tg.S && tb.genus == tg.genus && tb.manifold == tg.manifold && d < 1e-6); ++m;
          if (!(tb.closed && tb.S == tg.S && tb.genus == tg.genus && d < 1e-6)) std::printf("    %s, op %d: volume %.9f against %.9f, shells %zu / %zu, genus %lld / %lld\n", c.what, (int)op, vol0(B), vol0(G), tb.S, tg.S, tb.genus, tg.genus);
        } catch (const std::exception& e) { std::printf("    %s, op %d: %s\n", c.what, (int)op, e.what()); CHECK(false); }
      }
    // ... two boxes that touch along an edge only, intersected and subtracted (their union: see (11))
    { MixedSolid I2, D2; const MixedSolid b2 = boxQ(q(4), q(4), q(0), q(6), q(6), q(2)); CHECK(booleanFreeform(box, b2, Op::Intersection, I2) && booleanFreeform(box, b2, Op::Difference, D2)); CHECK(I2.faces.empty() && near(vol0(D2), 32.0, 1e-9)); }
    std::printf("  %d Booleans with edges that overlap and corners that coincide: against the exact Boolean of planar solids, worst %.1e; %d positions refused\n", m, w, refused);
    // Two more positions around flush faces that are refused (asserted; neither is solved yet):
    //   a third solid's surface through the flush region (a cylinder along z through the common part of the two bottoms);
    //   an edge of the other solid through the pole of a cap's fan (the box's edge laid through the point the prism's bottom is fanned around).
    { const NurbsSolid PN = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(5), q(1), q(0)), v3(q(4), q(4), q(0)), v3(q(1), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(3))); const MixedSolid P = toMixed(PN);
      MixedSolid f1; CHECK(booleanFreeform(P, boxQ(q(2), q(-1), q(0), q(7), q(2), q(2)), Op::Union, f1));
      const MixedSolid cylN = toMixed(extrusionSolid(circle3(v3(q(3), q(3, 2), q(-1)), v3(q(1), q(0), q(0)), v3(q(0), q(1), q(0)), q(1, 3)), v3(q(0), q(0), q(2))));
      CHECK(refusal([&] { MixedSolid R; booleanFreeform(f1, cylN, Op::Difference, R); }) == "unsupported");
      const NurbsSolid Wc = withoutCaps(PN); V3 apex; bool have = false;
      for (const BezierPatch& pt : Wc.patches) for (int k = 0; k < 4 && !have; ++k) { const std::vector<H4> sd = nsolid_detail::side(pt, k); if (nsolid_detail::isPoint(sd) && fromH(sd[0])[2].sign() == 0) { apex = fromH(sd[0]); have = true; } }
      CHECK(have);
      if (have) for (const MixedSolid& bx : {boxQ(apex[0], q(-1), q(0), q(7), q(6), q(2)), boxQ(apex[0], q(-1), q(-2), q(7), q(6), q(0))})
        CHECK(refusal([&] { MixedSolid R; booleanFreeform(P, bx, Op::Union, R); }) == "unsupported"); }
  }
  // (10) curved rims that coincide: the same free-form outline stacked, two cylinders of one radius stacked (the rim
  // circle is an edge of both), a cylinder on a wider one. The two walls lie on the two sides of the plane of the caps,
  // each with one side in it: they meet in those sides at most, so the pair has no curve (nurbs_ssi.hpp: apartByPlane,
  // signs of rational numbers). A rim that is, control point for control point, an edge of the other solid runs
  // inside none of that solid's patches (sharedEdge). The table of overlapping edges (nurbs_csg.hpp: coincide) does the
  // rest as for straight edges. The judge: the generic engine (exact arrangement).
  { const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
    auto ext = [&](long long h) { return toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(0), q(0), q(h)))); };
    auto cyl = [&](long long z0, long long h, Q r) { return toMixed(extrusionSolid(circle3(v3(q(1), q(1), q(z0)), EX, EY, r), v3(q(0), q(0), q(h)))); };
    struct C { const char* what; MixedSolid a, b; };
    int m = 0, refused = 0; double w = 0;
    for (const C& c : {C{"the same free-form outline, stacked", ext(3), ext(-2)},
                       C{"two cylinders of one radius, stacked", cyl(0, 2, q(3, 2)), cyl(-1, 1, q(3, 2))},
                       C{"... the lower one first", cyl(-1, 1, q(3, 2)), cyl(0, 2, q(3, 2))},
                       C{"a cylinder on a wider cylinder", cyl(0, 2, q(1)), cyl(-1, 1, q(3, 2))}})
      for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
        try { MixedSolid B; const bool did = booleanFreeform(c.a, c.b, op, B); CHECK(did); if (!did) continue;
          const MixedSolid G = booleanGeneric(c.a, c.b, op);
          const double d = std::fabs(vol0(B) - vol0(G)) / std::max(1.0, vol0(G)); w = std::max(w, d);
          if (B.faces.empty() || G.faces.empty()) { CHECK(B.faces.empty() && G.faces.empty()); ++m; continue; }
          const MTopo tb = analyze(B), tg = analyze(G);
          CHECK(tb.closed && tb.manifold && tb.S == tg.S && tb.genus == tg.genus && d < 1e-6); CHECK(meshGaps(tessellate(B, 16)) == 0); ++m;
          if (!(tb.closed && tb.S == tg.S && tb.genus == tg.genus && d < 1e-6)) std::printf("    %s, op %d: volume %.9f against %.9f, shells %zu / %zu, genus %lld / %lld\n", c.what, (int)op, vol0(B), vol0(G), tb.S, tg.S, tb.genus, tg.genus);
        } catch (const std::exception& e) { std::printf("    %s, op %d: %s\n", c.what, (int)op, e.what()); CHECK(false); }
      }
    // known values: the stacked cylinders are one cylinder of height 3
    { MixedSolid U; CHECK(booleanFreeform(cyl(0, 2, q(3, 2)), cyl(-1, 1, q(3, 2)), Op::Union, U)); CHECK(near(vol0(U), 6.75 * M_PI, 1e-6)); }
    // refused (each asserted): curved faces on one surface (a cylinder inside a cylinder of the same radius, the bottoms
    // flush: the walls overlap over a band); a rim shared by three solids (a boss on a hole of the same radius in a
    // plate - the hole's rim lies in the plate's top and is the boss's rim; and a wider boss over the hole - the hole's
    // rim lies in the plate's top and in the boss's bottom)
    { const bool r = refusal([&] { MixedSolid B; booleanFreeform(cyl(0, 3, q(3, 2)), cyl(0, 1, q(3, 2)), Op::Union, B); }) == "unsupported"; CHECK(r); refused += r; }
    { const MixedSolid plate = boxQ(q(-2), q(-2), q(-1), q(4), q(4), q(0)); MixedSolid holed; CHECK(booleanFreeform(plate, cyl(-1, 1, q(3, 2)), Op::Difference, holed)); CHECK(near(vol0(holed), 36 - 2.25 * M_PI, 1e-6));
      for (const Q& r2 : {q(3, 2), q(2)}) { const bool r = refusal([&] { MixedSolid B; booleanFreeform(holed, cyl(0, 2, r2), Op::Union, B); }) == "unsupported"; CHECK(r); refused += r; } }
    std::printf("  %d Booleans with curved rims that coincide: against the generic engine, worst %.1e; %d positions refused\n", m, w, refused);
  }
  // (11) solids that touch along an edge. (a) An edge of one solid in a flat face of the other without crossing it - the
  // two faces along the edge on one side of that face (a prism with a vertical edge in a wall of the box, from inside or
  // from outside, convex or reflex; the edge through the box's edges, ending in the wall, or ending in flush faces).
  // The face is not cut along the edge (nurbs_ssi.hpp: SsiCurve::touching), as the exact Boolean of planar solids does
  // not cut it; where the edge leaves the wall through a side, the two faces along it cut the next face in two curves
  // that start in one point of that side (nurbs_csg.hpp: RingPt::strand2). (b) Two boxes that touch along an edge or a
  // part of one, and nowhere else: their union has one edge with four faces there (closed, not manifold), as the exact
  // Boolean of planar solids gives it. The judge: that Boolean - volume, shells, genus and manifold or not.
  { auto prismOn = [&](std::initializer_list<std::pair<long long, long long>> pts, long long z0, long long h) { std::vector<V3> p; for (const auto& a : pts) p.push_back(v3(q(a.first), q(a.second), q(z0))); p.push_back(p.front()); return toMixed(extrusionSolid(polyline(p), v3(q(0), q(0), q(h)))); };
    const MixedSolid box = boxQ(q(0), q(0), q(0), q(4), q(4), q(2)), box4 = boxQ(q(0), q(0), q(0), q(4), q(4), q(4));
    struct C { const char* what; MixedSolid a, b; };
    int m = 0, refused = 0, four = 0; double w = 0;
    for (const C& c : {C{"an edge in a wall from inside, flush bottoms, the prism higher", box, prismOn({{1, 1}, {4, 2}, {2, 3}}, 0, 3)},
                       C{"... as high as the box", box, prismOn({{1, 1}, {4, 2}, {2, 3}}, 0, 2)},
                       C{"... through the box", box, prismOn({{1, 1}, {4, 2}, {2, 3}}, -1, 4)},
                       C{"... through the bottom, ending in the wall", box, prismOn({{1, 1}, {4, 2}, {2, 3}}, -1, 2)},
                       C{"... the prism first", prismOn({{1, 1}, {4, 2}, {2, 3}}, -1, 2), box},
                       C{"... ending in the wall and in the top", box, prismOn({{1, 1}, {4, 2}, {2, 3}}, 1, 1)},
                       C{"... both ends in the wall (a cavity that touches the wall)", box4, prismOn({{1, 1}, {4, 2}, {2, 3}}, 1, 2)},
                       C{"an edge in a wall from outside, through", box, prismOn({{6, 1}, {4, 2}, {7, 3}}, -1, 4)},
                       C{"... a cap in the plane of the top", box, prismOn({{6, 1}, {4, 2}, {7, 3}}, 1, 1)},
                       C{"... both ends in the wall", box4, prismOn({{6, 1}, {4, 2}, {7, 3}}, 1, 2)},
                       C{"... through the bottom, ending in the wall", box, prismOn({{6, 1}, {4, 2}, {7, 3}}, -1, 2)},
                       C{"a reflex edge in a wall, through", box, prismOn({{1, 1}, {5, 0}, {4, 2}, {5, 4}, {1, 3}}, -1, 4)},
                       C{"... as high as the box", box, prismOn({{1, 1}, {5, 0}, {4, 2}, {5, 4}, {1, 3}}, 0, 2)},
                       C{"boxes touching along an edge", box, boxQ(q(4), q(4), q(0), q(6), q(6), q(2))},
                       C{"boxes touching along a part of an edge", box, boxQ(q(4), q(4), q(1), q(6), q(6), q(3))},
                       C{"boxes touching in a point", box, boxQ(q(4), q(4), q(2), q(6), q(6), q(3))}})
      for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
        try { MixedSolid B; const bool did = booleanFreeform(c.a, c.b, op, B); CHECK(did); if (!did) continue;
          const MixedSolid G = boolean(c.a, c.b, op);
          const double d = std::fabs(vol0(B) - vol0(G)) / std::max(1.0, vol0(G)); w = std::max(w, d);
          if (B.faces.empty() || G.faces.empty()) { CHECK(B.faces.empty() && G.faces.empty()); ++m; continue; }
          const MTopo tb = analyze(B), tg = analyze(G); const bool same = tb.closed && tg.closed && tb.manifold == tg.manifold && tb.S == tg.S && tb.genus == tg.genus && d < 1e-9;
          CHECK(same); if (tb.manifold) CHECK(meshGaps(tessellate(B, 16)) == 0); else ++four; ++m;
          if (!same) std::printf("    %s, op %d: volume %.9f against %.9f, shells %zu / %zu, genus %lld / %lld, manifold %d / %d\n", c.what, (int)op, vol0(B), vol0(G), tb.S, tg.S, tb.genus, tg.genus, (int)tb.manifold, (int)tg.manifold);
        } catch (const std::exception& e) { std::printf("    %s, op %d: %s\n", c.what, (int)op, e.what()); CHECK(false); }
      }
    // known values: the box with the prism through it (footprint 5/2, 3 of its 5 units of height outside)
    { MixedSolid U; CHECK(booleanFreeform(box, prismOn({{1, 1}, {4, 2}, {2, 3}}, -1, 4), Op::Union, U)); CHECK(near(vol0(U), 37.0, 1e-9)); }
    CHECK(four == 2);  // (the two unions of boxes along an edge, and nothing else, are not manifold)
    // A reflex edge that ends inside the wall (the cap's fan cuts the wall in two curves that start in the end of the
    // edge): refused until 2026-12-03, solved since - the end of an edge that only touches the wall joins nothing, and
    // the two curves beside it go on into each other (intersectSurfaces). Against the planar Boolean, both orders.
    for (const C& c : {C{"a reflex edge, both ends in the wall", box4, prismOn({{1, 1}, {5, 0}, {4, 2}, {5, 4}, {1, 3}}, 1, 2)}, C{"... the prism first", prismOn({{1, 1}, {5, 0}, {4, 2}, {5, 4}, {1, 3}}, 1, 2), box4}})
      for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
        try { MixedSolid B; const bool did = booleanFreeform(c.a, c.b, op, B); CHECK(did); if (!did) continue;
          const MixedSolid G = boolean(c.a, c.b, op); const double d = std::fabs(vol0(B) - vol0(G)) / std::max(1.0, vol0(G)); w = std::max(w, d);
          const MTopo tb = analyze(B), tg = analyze(G); CHECK(tb.closed && tb.manifold && tb.S == tg.S && tb.genus == tg.genus && d < 1e-7); CHECK(meshGaps(tessellate(B, 16)) == 0); ++m;
        } catch (const std::exception& e) { std::printf("    %s, op %d: %s\n", c.what, (int)op, e.what()); CHECK(false); }
      }
    std::printf("  %d Booleans of solids that touch along an edge (an edge in a face without crossing it; two edges): against the exact Boolean of planar solids, worst %.1e; %d unions with an edge of four faces; %d positions refused\n", m, w, four, refused);
  }
  // (8) the cut that booleanMany makes through a closed curve landing on a special position: a box whose face y = 1/2
  // is the plane of that cut (it was refused: the new seam passed through a point on three surfaces). Tried again
  // with the cut elsewhere.
  { const MixedSolid X = boxQ(q(5, 2), q(-1, 3), q(-1, 2), q(5), q(1, 2), q(2)); int m = 0; double w = 0;
    for (const Op op2 : {Op::Union, Op::Intersection, Op::Difference}) {
      try { MixedSolid f1, f2; CHECK(booleanFreeform(T, X, Op::Union, f1) && booleanFreeform(f1, base, op2, f2)); const MixedSolid g = booleanGeneric(booleanGeneric(T, X, Op::Union), base, op2);
        const double d = std::fabs(vol0(f2) - vol0(g)) / std::max(1.0, vol0(g)); w = std::max(w, d); CHECK(analyze(f2).closed && analyze(f2).genus == analyze(g).genus && d < 1e-6); ++m;
      } catch (const std::exception& e) { std::printf("    a box with a face in the plane of the cut, op %d: %s\n", (int)op2, e.what()); CHECK(false); }
    }
    std::printf("  %d Booleans where the first cut through a closed curve lands in the plane of a face: solved with the cut moved, worst %.1e\n", m, w);
  }
}

// ---------------------------------------------------------------- the display mesh of free-form faces: smooth to the eye
// Two flat patches, exactly (nurbs_ssi.hpp: flatFlat, flatPair, flatAlongPair; docs/M5_ENGINE.md, 2026-12-02): the
// segment of two convex quadrilaterals (or fan triangles) as rational points, each end known to be inside each patch,
// inside one of its sides, or in one of its corners - and the Booleans of solids with planar faces in the special
// positions that this solves: a vertex of one solid on an edge or in a vertex of the other, two curves in one corner
// of a patch, a vertex on a seam that only one of the two patches along it sees a curve from, an edge that only
// touches a face through the middle of a patch. Found by tools/fuzz/fuzz_flat.cpp (the pairs below are its examples).
static void testFlatByFlat() {
  std::printf("[two flat patches: the exact segment, and what it makes solvable]\n");
  using namespace nssi_detail;
  auto quad = [](const V3& a, const V3& b, const V3& c, const V3& d) { BezierPatch bp; bp.du = bp.dv = 1; bp.u0 = bp.v0 = Q(0); bp.u1 = bp.v1 = Q(1); bp.h = {toH(a, Q(1)), toH(d, Q(1)), toH(b, Q(1)), toH(c, Q(1))}; return bp; };
  auto P3 = [](long long x, long long y, long long z, long long den = 1) { return v3(q(x, den), q(y, den), q(z, den)); };
  auto same = [](const V3& a, const V3& b) { return a[0] == b[0] && a[1] == b[1] && a[2] == b[2]; };
  // (1) the part itself, known solutions. P: the square [0, 2]^2 in z = 0 (side 0 on y = 0, side 1 on x = 2, ...)
  const BezierPatch Pb = quad(P3(0, 0, 0), P3(2, 0, 0), P3(2, 2, 0), P3(0, 2, 0)); const FlatQuad P = flatQuad(Pb, flatPatch(Pb)); CHECK(P.ok && P.pole < 0);
  auto with = [&](const BezierPatch& Qb) { const FlatQuad Q_ = flatQuad(Qb, flatPatch(Qb)); CHECK(Q_.ok); return flatFlat(P, Q_); };
  auto ends = [&](const FlatFlat& f, const V3& a, const V3& b) { return (same(f.X[0], a) && same(f.X[1], b)) ? 1 : (same(f.X[0], b) && same(f.X[1], a)) ? -1 : 0; };  // +1: in this order, -1: the other way
  { // a wall in y = 1 over x in [-1, 1]: from the side x = 0 of P (inside the wall) to the wall's side x = 1 (inside P)
    const FlatFlat f = with(quad(P3(-1, 1, -1), P3(1, 1, -1), P3(1, 1, 1), P3(-1, 1, 1))); const int o = ends(f, P3(0, 1, 0), P3(1, 1, 0));
    CHECK(f.kind == 1 && o != 0); const int e0 = o > 0 ? 0 : 1, e1 = 1 - e0;
    CHECK(f.onP[e0].on == 3 && f.onP[e0].tau == q(1, 2) && f.onQ[e0].on == 8 && f.onP[e1].on == 8 && f.onQ[e1].on == 1 && f.onQ[e1].tau == q(1, 2)); }
  { // a diamond in y = 1 with two corners in z = 0, on the sides x = 0 and x = 2 of P: a corner of one inside a side of the other, twice
    const FlatFlat f = with(quad(P3(0, 1, 0), P3(1, 1, -1), P3(2, 1, 0), P3(1, 1, 1))); const int o = ends(f, P3(0, 1, 0), P3(2, 1, 0));
    CHECK(f.kind == 1 && o != 0); const int e0 = o > 0 ? 0 : 1, e1 = 1 - e0;
    CHECK(f.onQ[e0].on == 4 && f.onP[e0].on == 3 && f.onP[e0].tau == q(1, 2) && f.onQ[e1].on == 6 && f.onP[e1].on == 1 && f.onP[e1].tau == q(1, 2)); }
  { // a diamond in the plane x = y with two corners in two corners of P: corner in corner, twice (along the diagonal of P: no side)
    const FlatFlat f = with(quad(P3(0, 0, 0), P3(1, 1, -1), P3(2, 2, 0), P3(1, 1, 1))); const int o = ends(f, P3(0, 0, 0), P3(2, 2, 0));
    CHECK(f.kind == 1 && o != 0); const int e0 = o > 0 ? 0 : 1, e1 = 1 - e0;
    CHECK(f.onP[e0].on == 4 && f.onQ[e0].on == 4 && f.onP[e1].on == 6 && f.onQ[e1].on == 6); }
  { // a wall in y = 0 over x in [1/2, 3/2]: along side 0 of P, from a quarter to three quarters of it, between two sides of the wall
    const FlatFlat f = with(quad(P3(1, 0, -2, 2), P3(3, 0, -2, 2), P3(3, 0, 2, 2), P3(1, 0, 2, 2))); const int o = ends(f, P3(1, 0, 0, 2), P3(3, 0, 0, 2));
    CHECK(f.kind == 2 && f.alongP == 0 && f.alongQ == -1 && o != 0); const int e0 = o > 0 ? 0 : 1, e1 = 1 - e0;
    CHECK(f.onP[e0].on == 0 && f.onP[e0].tau == q(1, 4) && f.onP[e1].on == 0 && f.onP[e1].tau == q(3, 4) && f.onQ[e0].on == 3 && f.onQ[e1].on == 1); }
  { // the same wall from x = 1 to x = 3: the segment ends in the corner (2, 0, 0) of P, inside the wall
    const FlatFlat f = with(quad(P3(1, 0, -1), P3(3, 0, -1), P3(3, 0, 1), P3(1, 0, 1))); const int o = ends(f, P3(1, 0, 0), P3(2, 0, 0));
    CHECK(f.kind == 2 && f.alongP == 0 && o != 0); const int e1 = o > 0 ? 1 : 0; CHECK(f.onP[e1].on == 5 && f.onQ[e1].on == 8 && f.onP[1 - e1].on == 0 && f.onP[1 - e1].tau == q(1, 2) && f.onQ[1 - e1].on == 3); }
  { const FlatFlat f = with(quad(P3(0, 0, 0), P3(1, 0, 0), P3(1, 0, -1), P3(0, 0, -1))); CHECK(f.kind == 2 && f.alongP == 0 && f.alongQ == 0); }  // a side on a side: edges that overlap
  CHECK(with(quad(P3(2, 1, 0), P3(3, 1, -1), P3(4, 1, 0), P3(3, 1, 1))).kind == 0);   // one point in common (a corner on a side): no curve
  CHECK(with(quad(P3(3, 1, -1), P3(4, 1, -1), P3(4, 1, 1), P3(3, 1, 1))).kind == 0);  // apart along the line of the two planes
  CHECK(with(quad(P3(0, 0, 1), P3(2, 0, 1), P3(2, 2, 1), P3(0, 2, 1))).kind == 0);    // parallel planes
  CHECK(with(quad(P3(0, 1, 1), P3(2, 1, 1), P3(2, 1, 2), P3(0, 1, 2))).kind == 0);    // the wall above the plane of P
  { // not taken: a quadrilateral with three corners in a row (flat, but not strictly convex), a curved side
    const BezierPatch Rb = quad(P3(0, 0, 0), P3(1, 0, 0), P3(2, 0, 0), P3(1, 1, 0)); const FlatPatch fr = flatPatch(Rb); CHECK(fr.flat && !flatQuad(Rb, fr).ok);
    BezierPatch Wb = Pb; Wb.h[1][3] = q(2); for (int c = 0; c < 3; ++c) Wb.h[1][c] = Wb.h[1][c] * q(2); CHECK(flatPatch(Wb).flat && !flatQuad(Wb, flatPatch(Wb)).ok); }  // (unequal weights: the chart is not bilinear)
  { // a fan triangle (the side from (1, 1, 0) to itself is a point: a pole) and a wall through its pole: the end in the pole is told, and the pair is refused
    const BezierPatch Tb = quad(P3(0, 0, 0), P3(2, 0, 0), P3(1, 1, 0), P3(1, 1, 0)), Wb = quad(P3(1, -1, -1), P3(1, 2, -1), P3(1, 2, 1), P3(1, -1, 1));
    const FlatQuad T = flatQuad(Tb, flatPatch(Tb)), W = flatQuad(Wb, flatPatch(Wb)); CHECK(T.ok && T.pole == 2 && W.ok);
    const FlatFlat f = flatFlat(T, W); const int o = ends(f, P3(1, 0, 0), P3(1, 1, 0)); CHECK(f.kind == 1 && o != 0);
    const int e1 = o > 0 ? 1 : 0; CHECK(f.onP[e1].on >= 4 && f.onP[e1].on < 8 && T.isPole(f.onP[e1].on - 4) && f.onP[1 - e1].on == 0 && f.onP[1 - e1].tau == q(1, 2) && f.onQ[0].on == 8 && f.onQ[1].on == 8);
    bool threw = false; try { PatchIntersection R; flatPair(Tb, Wb, T, W, f, SsiOptions(), R); } catch (const ncut_detail::Unsupported&) { threw = true; } CHECK(threw);
    // ... and beside the pole: a curve of its own, its nodes exact
    const BezierPatch W2 = quad(P3(1, -1, -2, 2), P3(1, 4, -2, 2), P3(1, 4, 2, 2), P3(1, -1, 2, 2)); (void)W2;
    const BezierPatch V2 = quad(v3(q(1, 2), q(-1), q(-1)), v3(q(1, 2), q(2), q(-1)), v3(q(1, 2), q(2), q(1)), v3(q(1, 2), q(-1), q(1))); const FlatQuad V = flatQuad(V2, flatPatch(V2));
    PatchIntersection R; CHECK(flatPair(Tb, V2, T, V, flatFlat(T, V), SsiOptions(), R)); CHECK(R.curves.size() == 1 && R.nodes.size() == 2 && R.curves[0].dense);
    if (R.nodes.size() == 2) for (const SsiNode& n : R.nodes) { CHECK(n.exact && n.kind == 0 && n.onQ == 8 && (n.onP == 0 || n.onP == 3) && n.cross == -1);
      // (the enclosure of the parameters holds the point: the patch at the middle of the box is the rational point, to rounding)
      const V3 X = Tb.eval(Q::fromDouble(0.5 * (n.x[0].lo + n.x[0].hi)), Q::fromDouble(0.5 * (n.x[1].lo + n.x[1].hi))); for (int c = 0; c < 3; ++c) CHECK(std::fabs(X[c].toDouble() - n.X[c].toDouble()) < 1e-9); }
  }
  // (2) Booleans, against the exact Boolean of planar solids: volume, closed, shells, genus, manifold or not
  auto prismOn = [&](std::initializer_list<std::pair<long long, long long>> pts, long long z0, long long z1) { std::vector<V3> p; for (const auto& a : pts) p.push_back(v3(q(a.first), q(a.second), q(z0))); p.push_back(p.front()); return toMixed(extrusionSolid(polyline(p), v3(q(0), q(0), q(z1 - z0)))); };
  auto slanted = [&](std::vector<V3> p, const V3& dir) { p.push_back(p.front()); return toMixed(extrusionSolid(polyline(p), dir)); };
  auto boxOn = [&](long long x0, long long x1, long long y0, long long y1, long long z0, long long z1) { return toMixed(makeBox(q(x0), q(y0), q(z0), q(x1), q(y1), q(z1))); };
  // (gaps: the display mesh of one of the three results of these pairs had openings - along the rim of a flush cap
  // where it crosses a seam of the other cap's fan. The solid was right; the cap's face had the rim's points at the
  // wall's parameters instead of its own (booleanMany: a curve along a seam found with one patch only, the two sides
  // running opposite ways). Mended 2026-12-02: the three are marked so that it is checked that they are still here.)
  struct C { const char* what; MixedSolid a, b; bool gaps = false; };
  int m = 0, meshOpen = 0; double w = 0; std::map<int, int> kinds;
  for (const C& c : {
      C{"a corner of a cap inside an edge of the other prism (the curve of two patches through a corner of one and a side of the other)", prismOn({{4, 2}, {1, 4}, {2, 1}}, 1, 3), prismOn({{2, 1}, {4, 1}, {1, 3}}, 2, 4)},
      C{"... a box and a prism", boxOn(0, 3, 2, 3, 1, 3), prismOn({{3, 0}, {4, 3}, {0, 3}}, 0, 3)},
      C{"a vertex on an edge from which a curve runs into one of the two patches along the edge only", prismOn({{3, 0}, {4, 2}, {1, 1}, {1, 0}}, 3, 4), prismOn({{0, 0}, {2, 0}, {2, 2}}, 2, 3)},
      C{"... a prism and a box", prismOn({{3, 2}, {3, 3}, {0, 2}}, 0, 1), boxOn(0, 3, 1, 3, 1, 2)},
      C{"two curves through one corner of a patch", prismOn({{4, 3}, {2, 4}, {0, 2}}, 2, 3), prismOn({{0, 4}, {0, 2}, {1, 0}, {3, 3}}, 0, 2)},
      C{"... again", prismOn({{0, 0}, {1, 0}, {3, 1}}, 1, 2), prismOn({{3, 1}, {0, 3}, {2, 0}}, 1, 3)},
      C{"the rim of a flush cap ending close to the pole of the other cap's fan (the general search ran out of its budget)", prismOn({{2, 1}, {3, 3}, {0, 1}}, 0, 1), prismOn({{3, 1}, {4, 3}, {1, 2}}, 1, 3), true},
      C{"... a box and a prism", boxOn(0, 2, 1, 4, 2, 3), prismOn({{4, 1}, {3, 4}, {2, 4}, {0, 0}}, 2, 3)},
      C{"an edge that touches a wall of the other prism from outside, through the middle of that wall", prismOn({{0, 2}, {2, 1}, {3, 2}}, 0, 2), prismOn({{3, 4}, {3, 0}, {4, 1}}, 0, 1)},
      C{"... again", prismOn({{1, 1}, {3, 0}, {2, 2}}, 0, 1), prismOn({{2, 0}, {0, 2}, {0, 1}}, 0, 2)},
      C{"an edge of a prism through a corner of the other's cap, in its plane", prismOn({{3, 2}, {4, 3}, {0, 0}}, 0, 1), prismOn({{3, 0}, {2, 3}, {0, 0}}, 1, 4), true},
      C{"... again", prismOn({{3, 3}, {1, 3}, {0, 0}}, 0, 1), prismOn({{3, 3}, {0, 3}, {3, 1}}, 0, 1), true},
      C{"an edge of a box through the middle of a triangle's cap", prismOn({{0, 0}, {3, 0}, {0, 3}}, 0, 2), boxOn(1, 3, 1, 3, 1, 3)},
      // slanted prisms against the box [0, 2]^3 (fuzz_flat's prisms are upright: these kinds of nodes do not come up there)
      C{"a slanted prism with a vertex in a vertex of the box, its walls through the box's walls from there (a corner in a corner)", boxOn(0, 2, 0, 2, 0, 2), slanted({P3(2, 2, 2), P3(4, 1, 2), P3(3, 4, 2)}, P3(-1, -1, -2))},
      C{"an edge of a slanted prism in a wall of the box, entering it through a corner of the wall and ending inside", boxOn(0, 2, 0, 2, 0, 2), slanted({P3(2, -1, -1), P3(3, -3, -1), P3(1, -3, -1)}, P3(0, 2, 2))},
      C{"... ending in the opposite corner of the wall", boxOn(0, 2, 0, 2, 0, 2), slanted({P3(2, -1, -1), P3(3, -3, -1), P3(1, -3, -1)}, P3(0, 3, 3))},
      C{"... through both corners", boxOn(0, 2, 0, 2, 0, 2), slanted({P3(2, -1, -1), P3(3, -3, -1), P3(1, -3, -1)}, P3(0, 4, 4))},
      C{"... the prism first", slanted({P3(2, -1, -1), P3(3, -3, -1), P3(1, -3, -1)}, P3(0, 3, 3)), boxOn(0, 2, 0, 2, 0, 2)},
      // (the other diagonal of the wall: its corners with two different parameters - a mutation that exchanged the two went unseen without these)
      C{"an edge of a slanted prism along the other diagonal of the wall, ending in its corner", boxOn(0, 2, 0, 2, 0, 2), slanted({P3(2, 3, -1), P3(1, 5, -1), P3(3, 5, -1)}, P3(0, -3, 3))},
      C{"... through both corners", boxOn(0, 2, 0, 2, 0, 2), slanted({P3(2, 3, -1), P3(1, 5, -1), P3(3, 5, -1)}, P3(0, -4, 4))},
      // (results that touch themselves in one point: two shells with a point in common. Their vertices are counted by the fans
      // of faces around the point, not by points - a development version had genus 1 for 0 here; fuzz_flat with leaning prisms found the two)
      C{"two leaning prisms that touch: the union is two shells with a point in common", slanted({P3(0, 2, 0), P3(0, 1, 0), P3(2, 0, 0), P3(3, 1, 0)}, P3(1, 0, 4)), slanted({P3(2, 2, 1), P3(3, 3, 1), P3(0, 2, 1)}, P3(1, 0, 3))},
      C{"two leaning prisms: the difference is two shells with a point in common", slanted({P3(0, 4, 1), P3(1, 3, 1), P3(3, 3, 1)}, P3(1, -1, 1)), slanted({P3(1, 4, 0), P3(0, 3, 0), P3(2, 1, 0)}, P3(0, -1, 3))}}) {
    // which kinds of nodes the pairs of patches of the two solids have (-8, -9: a corner on a side / in a corner; -10, -11: an edge through / ending in a corner of the flat patch it lies in)
    { NurbsExpr ea, eb; CHECK(freeformExprOf(c.a, ea) && freeformExprOf(c.b, eb));
      const NurbsSolid A = ea.solids[0].caps.empty() ? ea.solids[0] : withoutCaps(ea.solids[0]), B = eb.solids[0].caps.empty() ? eb.solids[0] : withoutCaps(eb.solids[0]);
      SsiOptions o; o.edgeOnPlane = true; const SurfaceIntersection I = intersectSurfaces(A.patches, B.patches, o);
      for (const auto& row : I.pairs) for (const PatchIntersection& J : row) for (const SsiNode& n : J.nodes) { if (n.cross <= -8) ++kinds[n.cross]; CHECK(n.exact); } }
    for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
      try { MixedSolid B; const bool did = booleanFreeform(c.a, c.b, op, B); CHECK(did); if (!did) continue;
        const MixedSolid G = boolean(c.a, c.b, op);
        const double d = std::fabs(vol0(B) - vol0(G)) / std::max(1.0, vol0(G)); w = std::max(w, d);
        if (B.faces.empty() || G.faces.empty()) { CHECK(B.faces.empty() && G.faces.empty()); ++m; continue; }
        const MTopo tb = analyze(B), tg = analyze(G); const bool ok = tb.closed && tg.closed && tb.manifold == tg.manifold && tb.S == tg.S && tb.genus == tg.genus && d < 1e-7;
        CHECK(ok); if (tb.manifold) { const size_t gaps = meshGaps(tessellate(B, 16)); if (gaps) ++meshOpen; CHECK(gaps == 0); CHECK(meshSound(B)); if (gaps) std::printf("    %s, op %d: %zu gaps in the display mesh\n", c.what, (int)op, gaps); } ++m;
        if (!ok) std::printf("    %s, op %d: volume %.9f against %.9f, shells %zu / %zu, genus %lld / %lld, manifold %d / %d\n", c.what, (int)op, vol0(B), vol0(G), tb.S, tg.S, tb.genus, tg.genus, (int)tb.manifold, (int)tg.manifold);
      } catch (const std::exception& e) { std::printf("    %s, op %d: %s\n", c.what, (int)op, e.what()); CHECK(false); }
    }
  }
  CHECK(kinds[-8] > 0 && kinds[-9] > 0 && kinds[-10] > 0 && kinds[-11] > 0);
  CHECK(meshOpen == 0);
  std::printf("  %d Booleans of solids with planar faces in special positions: against the exact Boolean of planar solids, worst %.1e; nodes: %d corners on sides, %d corners in corners, %d edges through a corner of a flat patch, %d ending in one\n", m, w, kinds[-8], kinds[-9], kinds[-10], kinds[-11]);
  // (3) a reflex edge whose ends lie inside a wall of the other solid (refused until 2026-12-03): the known volumes -
  // the dart's area is 10, its height 2; the part of it outside the box [0, 4]^3 is 7/4 by 2
  { const MixedSolid dart = prismOn({{1, 1}, {5, 0}, {4, 2}, {5, 4}, {1, 3}}, 1, 3), box = boxOn(0, 4, 0, 4, 0, 4);
    const double want[3] = {67.5, 16.5, 47.5}; int k = 0;
    for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
      try { MixedSolid R; CHECK(booleanFreeform(box, dart, op, R)); const MixedSolid G = boolean(box, dart, op); const MTopo tr = analyze(R), tg = analyze(G);
        CHECK(std::fabs(vol0(R) - want[k]) < 1e-6 && tr.closed && tr.manifold && tr.S == tg.S && tr.genus == tg.genus && meshGaps(tessellate(R, 16)) == 0);
      } catch (const std::exception& e) { std::printf("    the dart, op %d: %s\n", (int)op, e.what()); CHECK(false); }
      ++k;
    }
    { MixedSolid R; CHECK(booleanFreeform(dart, box, Op::Difference, R)); CHECK(std::fabs(vol0(R) - 3.5) < 1e-6 && analyze(R).closed); } }
}

// Three flat patches of three solids: the point of three planes, exactly, with where it lies on each patch
// (nssi_detail::flatTriple), and what booleanMany makes of it - the point is a node of every curve of two of the
// patches that passes through it, named by the rational point; a patch's map joins whatever meets in one rational
// point inside it, in the exact order of the directions. Three solids at once, against the exact Boolean of planar
// solids applied twice.
static void testFlatTriple() {
  std::printf("[three flat patches: the exact common point, and three solids with planar faces at once]\n");
  using namespace nssi_detail;
  auto quad = [](const V3& a, const V3& b, const V3& c, const V3& d) { BezierPatch bp; bp.du = bp.dv = 1; bp.u0 = bp.v0 = Q(0); bp.u1 = bp.v1 = Q(1); bp.h = {toH(a, Q(1)), toH(d, Q(1)), toH(b, Q(1)), toH(c, Q(1))}; return bp; };
  auto P3 = [](long long x, long long y, long long z, long long den = 1) { return v3(q(x, den), q(y, den), q(z, den)); };
  auto same = [](const V3& a, const V3& b) { return a[0] == b[0] && a[1] == b[1] && a[2] == b[2]; };
  auto fq = [&](const BezierPatch& b) { const FlatQuad f = flatQuad(b, flatPatch(b)); CHECK(f.ok); return f; };
  // (1) known solutions. P: the square [0, 2]^2 in z = 0; Q: the square x = 1, y in [0, 2], z in [-1, 1]
  const FlatQuad P = fq(quad(P3(0, 0, 0), P3(2, 0, 0), P3(2, 2, 0), P3(0, 2, 0))), Qw = fq(quad(P3(1, 0, -1), P3(1, 2, -1), P3(1, 2, 1), P3(1, 0, 1)));
  auto wallY = [&](long long y, long long yd, long long x0, long long x1, long long z0, long long z1) { return fq(quad(P3(x0 * yd, y, z0 * yd, yd), P3(x1 * yd, y, z0 * yd, yd), P3(x1 * yd, y, z1 * yd, yd), P3(x0 * yd, y, z1 * yd, yd))); };
  { const FlatTriple t = flatTriple(P, Qw, wallY(1, 1, 0, 2, -1, 1)); CHECK(t.kind == 1 && same(t.Y, P3(1, 1, 0)) && t.on[0].on == 8 && t.on[1].on == 8 && t.on[2].on == 8); }  // inside all three
  { const FlatTriple t = flatTriple(P, Qw, wallY(1, 2, 0, 2, -1, 1)); CHECK(t.kind == 1 && same(t.Y, P3(2, 1, 0, 2))); }                                                  // y = 1/2: a rational point
  { const FlatTriple t = flatTriple(P, Qw, wallY(1, 1, 1, 2, -1, 1)); CHECK(t.kind == 1 && t.on[0].on == 8 && t.on[1].on == 8 && t.on[2].on == 3 && t.on[2].tau == q(1, 2)); }  // on a side of the third (its side x = 1, half way)
  { const FlatTriple t = flatTriple(P, Qw, wallY(1, 1, 1, 2, 0, 1)); CHECK(t.kind == 1 && t.on[2].on == 4); }    // in a corner of the third
  { const FlatTriple t = flatTriple(P, Qw, wallY(0, 1, 0, 2, -1, 1)); CHECK(t.kind == 1 && t.on[0].on == 0 && t.on[0].tau == q(1, 2) && t.on[1].on == 3 && t.on[2].on == 8); }  // on sides of the first two
  { const FlatTriple t = flatTriple(P, Qw, wallY(0, 1, 1, 2, 0, 1)); CHECK(t.kind == 1 && t.on[0].on == 0 && t.on[1].on == 3 && t.on[2].on == 4); }
  CHECK(flatTriple(P, Qw, wallY(1, 1, 3, 4, -1, 1)).kind == 0);   // the point of the three planes off the third patch
  CHECK(flatTriple(P, Qw, wallY(3, 1, 0, 2, -1, 1)).kind == 0);   // ... off the first two
  CHECK(flatTriple(P, Qw, fq(quad(P3(0, 0, 1), P3(2, 0, 1), P3(2, 2, 1), P3(0, 2, 1)))).kind == 0);  // two parallel planes, apart
  { // three planes through the line x = 1, z = 0: a third wall, turned about that line
    auto turned = [&](long long y0, long long y1) { return fq(quad(P3(0, y0, -1), P3(0, y1, -1), P3(2, y1, 1), P3(2, y0, 1))); };
    CHECK(flatTriple(P, Qw, turned(0, 2)).kind == 3);    // a piece of the line in all three, the line through the inside of each
    CHECK(flatTriple(P, Qw, turned(1, 3)).kind == 3);    // ... a part of it
    CHECK(flatTriple(P, Qw, turned(2, 3)).kind == 0);    // one point of the line in common: no piece
    CHECK(flatTriple(P, Qw, turned(3, 4)).kind == 0);    // apart along the line
    // the line along a side of each of the three (three edges on one another): nothing runs on anything inside a patch
    const FlatQuad A = fq(quad(P3(1, 0, 0), P3(2, 0, 0), P3(2, 2, 0), P3(1, 2, 0))), B = fq(quad(P3(1, 0, 0), P3(1, 2, 0), P3(1, 2, 1), P3(1, 0, 1))), C = fq(quad(P3(1, 0, 0), P3(1, 2, 0), P3(0, 2, -1), P3(0, 0, -1)));
    CHECK(flatTriple(A, B, C).kind == 0);
    CHECK(flatTriple(P, B, C).kind == 3); }              // ... but through the inside of one: there the curves with the two others are on one another
  { // two in one plane, the third across both
    const FlatQuad P2 = fq(quad(P3(1, 1, 0), P3(3, 1, 0), P3(3, 3, 0), P3(1, 3, 0)));
    CHECK(flatTriple(P, P2, wallY(3, 2, 0, 3, -1, 1)).kind == 3);   // y = 3/2: through the part the two share
    CHECK(flatTriple(P, P2, wallY(1, 2, 0, 3, -1, 1)).kind == 0);   // y = 1/2: through the first only
    CHECK(flatTriple(P, wallY(3, 2, 0, 3, -1, 1), P2).kind == 3);   // (the same, in another order)
    CHECK(flatTriple(P, P2, wallY(3, 2, 0, 3, 0, 1)).kind == 0); }  // the third has its own side in that plane: no chord in it
  { // where a point lies on a fan's triangle (a pole)
    const FlatQuad T = fq(quad(P3(0, 0, 0), P3(2, 0, 0), P3(1, 1, 0), P3(1, 1, 0))); CHECK(T.pole == 2);
    CHECK(flatLocate(T, P3(1, 1, 0)).on == 4 + T.pole); CHECK(flatLocate(T, P3(2, 1, 0, 2)).on == 8); CHECK(flatLocate(T, P3(1, 0, 0)).on == 0); CHECK(flatLocate(T, P3(3, 1, 0, 2)).on == 1); CHECK(flatLocate(T, P3(1, 2, 0)).on == -1); CHECK(flatLocate(T, P3(0, 0, 0)).on == 4); }
  // (2) three solids at once (the first result is an operand of the second operation: one arrangement of the three),
  // against boolean() applied twice: volume, closed, shells, genus. All nine pairs of operations.
  auto prismOn = [&](std::initializer_list<std::pair<long long, long long>> pts, long long z0, long long z1) { std::vector<V3> p; for (const auto& a : pts) p.push_back(v3(q(a.first), q(a.second), q(z0))); p.push_back(p.front()); return toMixed(extrusionSolid(polyline(p), v3(q(0), q(0), q(z1 - z0)))); };
  auto boxOn = [&](long long x0, long long x1, long long y0, long long y1, long long z0, long long z1) { return toMixed(makeBox(q(x0), q(y0), q(z0), q(x1), q(y1), q(z1))); };
  struct C { const char* what; MixedSolid a, b, c; int solved; };  // solved: how many of the nine are answered (the rest refused as unsupported; measured, asserted)
  int answered = 0, refusedN = 0; double w = 0;
  for (const C& c : {
      C{"three boxes, a corner of each in the two others: points inside three faces", boxOn(0, 4, 0, 4, 0, 4), boxOn(2, 6, 1, 5, 1, 5), boxOn(1, 5, 0, 6, 2, 6), 9},
      // (the examples of fuzz_flat's refusals with three solids before the exact points, 2026-12-02)
      C{"an edge in a face ending in a corner of that face's patch, a third solid beside it", prismOn({{3, 4}, {0, 3}, {1, 0}}, 0, 3), prismOn({{2, 2}, {0, 1}, {1, 0}}, 3, 4), prismOn({{3, 3}, {2, 3}, {1, 0}}, 2, 4), 6},
      C{"two edges of two patches in one plane", prismOn({{4, 2}, {1, 4}, {2, 1}}, 1, 3), prismOn({{2, 1}, {4, 1}, {1, 3}}, 2, 4), prismOn({{2, 4}, {0, 3}, {0, 0}, {2, 2}}, 1, 3), 9},
      C{"a third solid's face through the end of an edge that lies in a face", prismOn({{3, 1}, {4, 3}, {1, 2}}, 1, 3), prismOn({{1, 3}, {1, 1}, {4, 0}}, 0, 4), prismOn({{0, 1}, {3, 0}, {4, 2}}, 1, 4), 9},
      C{"... through it on an edge of the third solid", boxOn(0, 4, 0, 2, 0, 4), prismOn({{3, 0}, {3, 3}, {1, 2}, {0, 0}}, 0, 2), prismOn({{4, 3}, {3, 1}, {4, 1}}, 0, 3), 9},
      C{"three faces whose curves touch", prismOn({{1, 1}, {3, 1}, {3, 3}}, 1, 4), prismOn({{3, 3}, {2, 3}, {4, 1}}, 2, 3), prismOn({{0, 4}, {2, 2}, {3, 3}}, 1, 4), 9},
      C{"an edge through a corner of a face's patch", prismOn({{4, 1}, {1, 4}, {0, 0}}, 1, 3), prismOn({{2, 0}, {3, 4}, {0, 0}}, 2, 4), boxOn(0, 2, 2, 3, 1, 3), 9},
      C{"faces that touch", prismOn({{0, 1}, {2, 3}, {0, 2}}, 1, 3), prismOn({{0, 3}, {0, 2}, {3, 0}}, 1, 3), prismOn({{1, 2}, {1, 3}, {0, 3}, {0, 2}}, 1, 3), 9},
      C{"the point of three faces on an edge", prismOn({{0, 0}, {3, 1}, {1, 2}}, 0, 3), prismOn({{3, 3}, {0, 3}, {1, 1}}, 1, 3), prismOn({{3, 2}, {1, 3}, {1, 2}}, 0, 2), 9},
      C{"a prism, a box and a box", prismOn({{4, 0}, {4, 2}, {3, 4}, {0, 3}}, 0, 3), boxOn(0, 4, 2, 3, 0, 2), boxOn(0, 3, 3, 4, 1, 4), 9},
      C{"two prisms and a box (a third solid's face through an edge that touches a wall)", prismOn({{3, 2}, {4, 3}, {2, 3}}, 0, 3), prismOn({{0, 2}, {1, 2}, {3, 3}, {4, 4}}, 0, 3), boxOn(2, 3, 2, 3, 1, 2), 9},
      C{"two boxes and a prism", boxOn(0, 2, 0, 3, 0, 3), boxOn(1, 2, 1, 2, 1, 4), prismOn({{4, 4}, {1, 0}, {2, 0}}, 2, 4), 9},
      // (edges of three solids on one line: the pieces that are one edge are judged together - a development version
      // judged them pair by pair and gave two shells for one that touches itself along an edge; fuzz_flat found it)
      C{"three solids with edges on one line, the third touching the two others along it", prismOn({{1, 3}, {2, 0}, {2, 1}}, 0, 2), prismOn({{1, 0}, {2, 1}, {1, 3}}, 0, 3), boxOn(2, 3, 1, 2, 0, 2), 9},
      // (curves on one another: flush faces of two solids crossed by a wall of the third, three walls through one line.
      // Each of these was a wrong result or an internal error of a development version, found by fuzz_flat:)
      C{"three walls through one line, a wedge touching the third solid's wall along it (a development version: one shell for two)", prismOn({{3, 3}, {1, 0}, {3, 2}}, 1, 4), prismOn({{3, 0}, {2, 2}, {1, 2}}, 0, 4), boxOn(2, 4, 0, 2, 1, 4), 9},
      C{"an edge in a face ending where a third solid's curve ends (the place of a ring point noted before the point was made)", prismOn({{0, 2}, {3, 1}, {4, 3}}, 1, 4), prismOn({{1, 2}, {3, 1}, {4, 1}}, 2, 3), boxOn(0, 4, 1, 2, 0, 2), 9},
      C{"an edge of the third solid touching a wall along the curve of the two others (it did not close)", prismOn({{0, 1}, {2, 3}, {0, 2}}, 1, 3), prismOn({{0, 3}, {0, 2}, {3, 0}}, 1, 3), prismOn({{1, 2}, {1, 3}, {0, 3}, {0, 2}}, 1, 3), 9},
      C{"two pieces that touch along a curve of two patches: all four sides left (it did not close)", boxOn(0, 3, 1, 3, 1, 4), prismOn({{1, 3}, {1, 2}, {2, 0}, {2, 4}}, 0, 3), prismOn({{2, 1}, {0, 1}, {3, 0}}, 3, 4), 9},
      C{"the rim of a flush face crossed by a wall and by a fan seam of the third solid's flush cap", prismOn({{2, 3}, {4, 3}, {4, 4}, {3, 4}}, 0, 1), prismOn({{1, 3}, {1, 0}, {4, 3}, {4, 4}}, 1, 3), prismOn({{3, 2}, {4, 1}, {4, 4}}, 0, 1), 6},
      C{"an edge in a face and a third solid's curve ending in one point of a side", prismOn({{1, 2}, {2, 0}, {3, 1}}, 2, 4), boxOn(0, 2, 1, 4, 2, 3), prismOn({{4, 1}, {3, 4}, {2, 4}, {0, 0}}, 2, 3), 9},
      // (a third solid's edge that only touches a wall in a point of the rim of that wall's flush face: a vertex of the rim all the same)
      C{"a vertex inside the rim of a flush face", prismOn({{1, 2}, {3, 1}, {2, 3}}, 1, 3), prismOn({{1, 3}, {1, 1}, {3, 2}}, 0, 3), boxOn(0, 1, 1, 3, 1, 3), 9},
      // (two more that only fuzz_flat told from a mutated version: the corner at the end of two edges on one another
      // is the vertex of the curves that end there; two walls in one plane side by side with a third solid's edge between them)
      C{"edges on one another whose end is where a third solid's curves end", prismOn({{0, 0}, {1, 1}, {0, 1}}, 0, 1), prismOn({{2, 1}, {0, 1}, {1, 0}, {2, 0}}, 0, 2), prismOn({{0, 0}, {2, 1}, {1, 2}, {0, 2}}, 0, 1), 9},
      C{"two walls in one plane side by side, a third solid touching them along the line between", prismOn({{0, 0}, {1, 1}, {0, 1}}, 0, 2), prismOn({{1, 1}, {2, 2}, {1, 2}}, 0, 2), prismOn({{1, 1}, {1, 0}, {2, 2}}, 0, 2), 6}}) {
    int here = 0, nine = 0;
    for (const Op op1 : {Op::Union, Op::Intersection, Op::Difference}) {
      MixedSolid F1, G1; bool first = false;
      try { G1 = boolean(c.a, c.b, op1); first = booleanFreeform(c.a, c.b, op1, F1); } catch (const std::exception&) { first = false; }
      if (!first || F1.faces.empty() || G1.faces.empty()) continue;
      for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
        ++nine;
        try { MixedSolid F; const bool did = booleanFreeform(F1, c.c, op, F); CHECK(did); if (!did) continue;
          const MixedSolid G = boolean(G1, c.c, op); ++here;
          const double d = std::fabs(vol0(F) - vol0(G)) / std::max(1.0, vol0(G)); w = std::max(w, d);
          if (F.faces.empty() || G.faces.empty()) { CHECK(F.faces.empty() && G.faces.empty()); continue; }
          const MTopo tf = analyze(F), tg = analyze(G); const bool ok = tf.closed && tg.closed && tf.S == tg.S && tf.genus == tg.genus && d < 1e-7;
          CHECK(ok); if (tf.manifold) CHECK(meshGaps(tessellate(F, 16)) == 0);
          if (!ok) std::printf("    %s, ops %d %d: volume %.9f against %.9f, shells %zu / %zu, genus %lld / %lld\n", c.what, (int)op1, (int)op, vol0(F), vol0(G), tf.S, tg.S, tf.genus, tg.genus);
        } catch (const BoolError& e) { CHECK(e.stage == "unsupported"); if (e.stage != "unsupported") std::printf("    %s, ops %d %d: %s: %s\n", c.what, (int)op1, (int)op, e.stage.c_str(), e.what()); }
      }
    }
    answered += here; refusedN += nine - here;
    std::printf("    %s: %d of %d answered\n", c.what, here, nine);
    if (c.solved >= 0) CHECK(here == c.solved);
  }
  { // the known solution of the first: 64 + 64 + 96 - 18 - 24 - 36 + 12 = 158
    MixedSolid F1, F; CHECK(booleanFreeform(boxOn(0, 4, 0, 4, 0, 4), boxOn(2, 6, 1, 5, 1, 5), Op::Union, F1) && booleanFreeform(F1, boxOn(1, 5, 0, 6, 2, 6), Op::Union, F));
    CHECK(std::fabs(vol0(F) - 158.0) < 1e-6 && analyze(F).closed && analyze(F).S == 1 && analyze(F).genus == 0); }
  std::printf("  %d Booleans of three solids with planar faces answered (worst %.1e against the planar Boolean), %d refused\n", answered, w, refusedN);
}

// (発注者, 2026-12-02: the vase and the lofted shapes looked jagged.) The solids were right; their display meshes were
// drawn 8 x 8 per patch whatever the patch, the edges with four chords per arc, the normals looked up by position, and
// every patch tinted as a face of its own. Now: lines where the surface turns (display.hpp), every arc thinned by its
// turning, normals at the chart's own parameters, no line and one tint across a seam where two patches pass smoothly
// into each other. Measured here: how much two neighbouring triangles of one face bend against each other.
static void testDisplaySmooth() {
  std::printf("[display mesh of free-form faces: how much neighbouring triangles bend]\n");
  auto measure = [&](const MixedSolid& m, int perTurn, double& mean, double& worstVisible, double& over10, size_t& tris, size_t& groups, size_t& lines) {
    const DisplayMesh d = tessellate(m, perTurn); const size_t T = d.pos.size() / 9; tris = T; lines = d.lines.size() / 6;
    std::map<std::array<long long, 6>, std::vector<size_t>> edge; std::vector<std::array<double, 3>> fn(T); std::vector<double> area(T); double total = 0;
    auto key = [&](const double* a, const double* b) { std::array<long long, 3> x{llround(a[0] * 1e6), llround(a[1] * 1e6), llround(a[2] * 1e6)}, y{llround(b[0] * 1e6), llround(b[1] * 1e6), llround(b[2] * 1e6)}; if (y < x) std::swap(x, y); return std::array<long long, 6>{x[0], x[1], x[2], y[0], y[1], y[2]}; };
    for (size_t t = 0; t < T; ++t) { const double* p = &d.pos[9 * t]; double a[3], b[3]; for (int k = 0; k < 3; ++k) { a[k] = p[3 + k] - p[k]; b[k] = p[6 + k] - p[k]; }
      const double n[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; const double l = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]); area[t] = l / 2; total += area[t]; fn[t] = {n[0] / (l + 1e-300), n[1] / (l + 1e-300), n[2] / (l + 1e-300)};
      for (int i = 0; i < 3; ++i) edge[key(p + 3 * i, p + 3 * ((i + 1) % 3))].push_back(t); }
    const double visible = 0.2 * total / (double)T; double sum = 0, w = 0, big = 0; mean = worstVisible = over10 = 0;
    for (const auto& kv : edge) if (kv.second.size() == 2 && d.group[kv.second[0]] == d.group[kv.second[1]]) { const size_t a = kv.second[0], b = kv.second[1]; if (area[a] < 1e-9 || area[b] < 1e-9) continue;
      const double ang = std::acos(std::max(-1.0, std::min(1.0, fn[a][0] * fn[b][0] + fn[a][1] * fn[b][1] + fn[a][2] * fn[b][2]))) * 57.29577951308232, ww = std::min(area[a], area[b]);
      sum += ang * ww; w += ww; if (ang > 10) big += ww; if (ww > visible) worstVisible = std::max(worstVisible, ang); }
    mean = sum / (w + 1e-300); over10 = big / (w + 1e-300);
    CHECK(d.group.size() == d.face.size() && meshGaps(d) == 0 && std::fabs(meshVolume(d) - volume(m)) < 1e-2 * volume(m));
    groups = std::set<int>(d.group.begin(), d.group.end()).size();
  };
  double mean, worst, over; size_t tris, groups, lines;
  const MixedSolid vase = toMixed(solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ));
  measure(vase, 24, mean, worst, over, tris, groups, lines);
  std::printf("  vase, 24 per turn: %zu triangles, neighbours bend by %.2f deg on average, %.1f deg at worst (triangles of visible size); %zu surfaces to the eye, %zu line segments\n", tris, mean, worst, groups, lines);
  CHECK(mean < 3.5 && worst < 12 && over < 1e-3 && groups == 3);   // (the wall is one surface - no lines along its seams - and the two caps)
  measure(vase, 12, mean, worst, over, tris, groups, lines);
  CHECK(mean < 6 && worst < 18 && groups == 3);
  // a solid cut by a box keeps its smooth wall one surface; the cut is an edge with a line
  const MixedSolid cut = boolean(vase, boxQ(q(1, 3), q(-4), q(1, 5), q(4), q(4), q(5)), Op::Difference);
  measure(cut, 24, mean, worst, over, tris, groups, lines);
  std::printf("  vase minus a box, 24 per turn: %zu triangles, %.2f deg on average, share of the area in pairs bent by more than 10 deg %.2f%%, %zu surfaces to the eye\n", tris, mean, 100 * over, groups);
  CHECK(mean < 3.5 && over < 0.02);
  { const std::string txt = rhinoMade("loft"); CHECK(!txt.empty());
    if (!txt.empty()) { const MixedSolid L = solidsOfStep(txt, 1e-6).at(0); measure(L, 24, mean, worst, over, tris, groups, lines);
      std::printf("  Rhino's loft, 24 per turn: %zu triangles, %.2f deg on average, share of the area in pairs bent by more than 10 deg %.2f%%, %zu surfaces to the eye\n", tris, mean, 100 * over, groups);
      CHECK(mean < 2.5 && over < 0.01 && groups == 3); } }
}

// ---------------------------------------------------------------- where the kernel puts the seams of its own balls and cylinders
// A ball, a cylinder, a cone or a ring of the kernel as an operand of the way through boxes becomes a NURBS solid
// whose seams and poles the kernel is free to place. Placed along the coordinate axes they met everything a model has
// there - a cap through the centre of a ball, a plane through the axis of a cylinder - and the way through boxes
// refused ("the curve touches an edge of a patch where two edges cross"). They are turned away by fixed rational
// rotations (patch_boolean.hpp). The judge: the exact engine on the same two solids.
static void testTurnedSeams() {
  std::printf("[balls and cylinders of the kernel through boxes: their seams turned away from the axes]\n");
  const V3 EX = v3(q(1), q(0), q(0));
  const MixedSolid E = toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(0), q(0), q(3))));
  const MixedSolid T = toMixed(solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ));
  struct C { const char* what; const MixedSolid* a; MixedSolid b; Op op; };
  int n = 0; double worst = 0;
  for (const C& c : {
      C{"an extruded outline minus a ball with its centre in the top cap", &E, toMixed(BallSolid{Sphere{V3(q(3), q(1), q(3)), q(4)}}), Op::Difference},
      C{"... plus a ball with its centre in the bottom cap", &E, toMixed(BallSolid{Sphere{V3(q(2), q(1), q(0)), q(9, 4)}}), Op::Union},
      C{"a NURBS torus and a ball with its centre on the middle circle", &T, toMixed(BallSolid{Sphere{V3(q(2), q(0), q(0)), q(9, 4)}}), Op::Intersection},
      C{"a NURBS torus minus a cylinder along z through the tube's middle", &T, toMixed(CylinderSolid{Cylinder{V3(q(2), q(0), q(0)), EZ, q(1, 4)}, q(-3), q(3)}), Op::Difference},
      C{"an extruded outline minus a cylinder along x in the plane of its top", &E, toMixed(CylinderSolid{Cylinder{V3(q(0), q(2), q(3)), EX, q(1, 4)}, q(-4), q(8)}), Op::Difference}}) {
    try {
      MixedSolid B; const bool did = booleanFreeform(*c.a, c.b, c.op, B); CHECK(did); if (!did) continue;
      const MixedSolid G = booleanGeneric(*c.a, c.b, c.op);
      const double d = std::fabs(volume(B) - volume(G)) / std::max(1.0, volume(G)); worst = std::max(worst, d);
      CHECK(analyze(B).closed && analyze(B).genus == analyze(G).genus && d < 1e-6); ++n;
    } catch (const std::exception& e) { std::printf("    %s: %s\n", c.what, e.what()); CHECK(false); }
  }
  std::printf("  %d Booleans in positions along the axes: through boxes and by the exact engine, worst volume difference %.1e\n", n, worst);
}

// ---------------------------------------------------------------- trimmed free-form faces from a file: random solids there and back
// The independent judge of step_trimmed.hpp: a free-form solid cut by a box, a ball or a cylinder at a random place
// (the exact engine), written to STEP, read back as whole solids and a formula (the way through boxes) - the volume
// must be the one that was written. A file that no longer holds a whole solid (every face on one of its patches was
// cut away: the writer leaves that patch out) is refused; that is counted, not an error.
static void testTrimmedRoundTrip() {
  std::printf("[STEP: free-form solids cut at random places, written and read back as whole solids and a formula]\n");
#ifdef GENERIC_FAST
  const int N = 4;
#else
  const int N = 10;
#endif
  std::mt19937 rng(20261201); auto pick = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); };
  const MixedSolid A = toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2))));
  int solved = 0, refused = 0, wrong = 0, empty = 0; double worst = 0;
  for (int it = 0; it < N; ++it) {
    const Q cx = q(pick(2, 14), 4), cy = q(pick(0, 14), 4), cz = q(pick(1, 7), 4); const int kind = it % 3; const Op op = (it / 3) % 2 ? Op::Union : Op::Difference;
    MixedSolid tool;
    if (kind == 0) tool = boxQ(cx - q(pick(3, 6), 5), cy - q(pick(3, 6), 5), cz - q(pick(2, 4), 5), cx + q(pick(3, 6), 5), cy + q(pick(3, 6), 5), cz + q(pick(2, 4), 5));
    else if (kind == 1) tool = toMixed(BallSolid{Sphere{V3(cx, cy, cz), q(pick(3, 6), 5) * q(pick(3, 6), 5)}});
    else { const Q r = q(pick(2, 4), 5); tool = toMixed(CylinderSolid{Cylinder{V3(cx, cy, q(0)), EZ, r * r}, q(-1), q(4)}); }
    MixedSolid R; try { R = boolean(A, tool, op); } catch (const BoolError&) { ++empty; continue; }
    if (R.faces.empty() || hasBoxedVertices(R)) { ++empty; continue; }
    std::string txt; try { txt = writeStep(R, "cut"); } catch (const BoolError&) { ++empty; continue; }
    try {
      const std::vector<MixedSolid> back = solidsOfStep(txt, 1e-6);
      if (back.size() != 1 || !analyze(back[0]).closed) { ++wrong; continue; }
      const double d = std::fabs(volume(back[0]) - volume(R)) / std::max(1.0, volume(R)); worst = std::max(worst, d);
      if (d > 1e-6) { ++wrong; std::printf("    configuration %d: read back %.9f, written %.9f\n", it, volume(back[0]), volume(R)); } else ++solved;
    } catch (const BoolError& e) { ++refused; if (std::getenv("GEONEL_VERBOSE")) { const std::string w = e.what(); const size_t at = w.rfind(" | "); std::printf("    configuration %d (tool %d, %s) refused: %s\n", it, kind, op == Op::Union ? "union" : "difference", w.substr(at == std::string::npos ? 0 : at + 3).c_str()); } }
  }
  std::printf("  %d configurations: %d read back with the written volume (worst %.1e relative), %d refused, %d wrong, %d not written\n", N, solved, worst, refused, wrong, empty);
  CHECK(wrong == 0); CHECK(solved >= N / 3);
}

// ---------------------------------------------------------------- whole NURBS solids read back, and the two ways to their Boolean
// asNurbsSolid(toMixed(s)) is s again. With it the same Boolean can be computed in two ways that share nothing: the
// generic engine (implicit equations, algebraic numbers) and the NURBS side's booleanClosed (proved boxes, any degree).
static void testReadBack() {
  std::printf("[whole NURBS solids read back as NurbsSolid; the generic engine against the NURBS side's Boolean]\n");
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  const NurbsSolid tor = solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ);
  const std::vector<NurbsSolid> ss = {extrusionSolid(circle3(O, EX, EY, q(2)), v3(q(0), q(0), q(3))), solidOfRevolution(halfCircleXZ(q(2)), O, EZ), tor,
    extrusionSolid(polyline({v3(q(-2), q(-2), q(0)), v3(q(2), q(-2), q(0)), v3(q(2), q(2), q(0)), v3(q(-2), q(2), q(0)), v3(q(-2), q(-2), q(0))}), v3(q(0), q(0), q(3))),
    extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2)))};
  for (const NurbsSolid& s : ss) {
    NurbsSolid b; const bool ok = asNurbsSolid(toMixed(s), b); CHECK(ok);
    bool same = ok && b.patches.size() == s.patches.size() && b.caps.size() == s.caps.size();
    for (size_t i = 0; same && i < s.patches.size(); ++i) same = (i < s.flip.size() && s.flip[i]) == (bool)b.flip[i] && nsolid_detail::sameCurve(b.patches[i].h, s.patches[i].h);
    for (size_t i = 0; same && i < s.caps.size(); ++i) same = b.caps[i].edges == s.caps[i].edges && b.caps[i].d == s.caps[i].d && b.caps[i].n[0] == s.caps[i].n[0] && b.caps[i].n[1] == s.caps[i].n[1] && b.caps[i].n[2] == s.caps[i].n[2];
    CHECK(same);
  }
  // not whole any more: a solid that was cut, and a solid on the kernel's own surfaces
  { NurbsSolid b; CHECK(!asNurbsSolid(boolean(toMixed(tor), boxQ(q(0), q(0), q(-2), q(4), q(4), q(2)), Op::Difference), b)); CHECK(!asNurbsSolid(toMixed(BallSolid{Sphere{O, q(4)}}), b)); CHECK(!asNurbsSolid(boxQ(q(0), q(0), q(0), q(1), q(1), q(1)), b)); }
  // a NURBS torus and NURBS balls: A - B and A * B both ways
  int runs = 0; double worst = 0;
  for (auto [cx, cy, cz, r] : {std::array<long long, 4>{21, 3, 2, 12}, std::array<long long, 4>{7, 5, 1, 11}}) {
    const V3 c = v3(q(cx, 10), q(cy, 10), q(cz, 10));
    std::vector<V3> hp; std::vector<Q> hw; const long long HX[5] = {0, 1, 1, 1, 0}, HZ[5] = {-1, -1, 0, 1, 1}, HW[5] = {1, 1, 2, 2, 4};
    for (int i = 0; i < 5; ++i) { hp.push_back(c + v3(q(r, 10) * q(HX[i]), q(0), q(r, 10) * q(HZ[i]))); hw.push_back(q(HW[i])); }
    const MixedSolid am = toMixed(tor), bm = toMixed(solidOfRevolution(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), hp, hw), c, EZ));
    NurbsSolid a, b; CHECK(asNurbsSolid(am, a) && asNurbsSolid(bm, b));
    for (const Op op : {Op::Difference, Op::Intersection}) {
      const NurbsBoolean nb = booleanClosed(a, b, op); const MixedSolid g = boolean(am, bm, op); const MTopo t = analyze(g);
      CHECK(nb.closed && t.closed && near(nb.volume, vol0(g), 1e-6) && (long long)nb.S == (long long)t.S && nb.genus == t.genus);
      worst = std::max(worst, std::fabs(nb.volume - vol0(g)) / std::max(1.0, vol0(g))); ++runs;
    }
  }
  std::printf("  5 solids read back; %d Booleans of a NURBS torus and a NURBS ball agree both ways: worst volume difference %.1e (relative)\n", runs, worst);
}

// ---------------------------------------------------------------- whole free-form solids of any degree, through boolean()
// The NURBS side's Boolean (proved boxes) as a MixedSolid: the table it came from, the generic engine with an analytic
// partner (exact, shares nothing with it), and what the result may and may not be used for.
static void testFreeform() {
  std::printf("[whole free-form solids of any degree: the NURBS side's Boolean as a solid of the kernel, and through boolean()]\n");
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  const NurbsSolid tor = solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ), cyl = extrusionSolid(circle3(v3(q(1, 3), q(1, 5), q(-1)), EX, EY, q(3, 2)), v3(q(0), q(0), q(3)));
  auto ball = [&](long long cx, long long cy, long long cz, long long r) { const V3 c = v3(q(cx, 10), q(cy, 10), q(cz, 10));
    std::vector<V3> hp; std::vector<Q> hw; const long long HX[5] = {0, 1, 1, 1, 0}, HZ[5] = {-1, -1, 0, 1, 1}, HW[5] = {1, 1, 2, 2, 4};
    for (int i = 0; i < 5; ++i) { hp.push_back(c + v3(q(r, 10) * q(HX[i]), q(0), q(r, 10) * q(HZ[i]))); hw.push_back(q(HW[i])); }
    return solidOfRevolution(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), hp, hw), c, EZ); };
  // (1) the table of the NURBS side and the solid made from it: closed, a manifold, as many shells, the same genus and volume
  struct P { const char* name; NurbsSolid a, b; }; int runs = 0; double worst = 0; MixedSolid keep;
  for (const P& pr : {P{"torus, ball", tor, ball(21, 3, 2, 12)}, P{"cylinder, ball", cyl, ball(11, 3, 7, 12)}, P{"torus, cylinder", tor, cyl}})
    for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
      const NurbsBoolean R = booleanClosed(pr.a, pr.b, op); const MixedSolid m = toMixed(R); const MTopo t = analyze(m);
      CHECK(R.closed && t.closed && t.manifold && t.S == R.S && t.genus == R.genus && near(vol0(m), R.volume, 1e-6));
      CHECK(meshGaps(tessellate(m, 32)) == 0); CHECK(hasBoxedVertices(m));
      // ... and the same through the table of the Boolean of several solids (the way results are used again)
      { const NurbsCsg C = evaluate(combine(exprOf(pr.a), exprOf(pr.b), op)); const MixedSolid mc = toMixed(C); const MTopo tc = analyze(mc);
        CHECK(C.closed && tc.closed && tc.manifold && tc.S == C.S && tc.genus == C.genus && tc.S == t.S && tc.genus == t.genus && near(vol0(mc), vol0(m), 1e-7) && meshGaps(tessellate(mc, 32)) == 0); }
      worst = std::max(worst, std::fabs(vol0(m) - R.volume) / std::max(1.0, R.volume)); ++runs; if (runs == 3) keep = m;
    }
  std::printf("  %d results of the NURBS side as solids of the kernel: worst volume difference to their tables %.1e (relative)\n", runs, worst);
  // (2) nothing exact may be asked of such a solid: refused as an operand, wherever
  CHECK(refusal([&] { boolean(keep, boxQ(q(0), q(0), q(0), q(1), q(1), q(1)), Op::Difference); }) == "unsupported");
  CHECK(refusal([&] { boolean(boxQ(q(0), q(0), q(0), q(1), q(1), q(1)), keep, Op::Union); }) == "unsupported");
  CHECK(refusal([&] { PointLocator L(keep); L.at(v3(q(0), q(0), q(0))); }) == "unsupported");
  CHECK(writeStep(keep, "freeform").find("B_SPLINE_SURFACE") != std::string::npos);
  // (3) through boolean(): a patch of higher degree (a revolved cubic: 3 x 2) and a NURBS cylinder. The referee is
  // the generic engine with the cylinder on the kernel's own surface (exact; no implicit equation of the vase needed).
  const NurbsSolid vase = solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ);
  const V3 c = v3(q(-4), q(1, 4), q(9, 5));
  const MixedSolid A = toMixed(vase), Bn = toMixed(extrusionSolid(circle3(c, EY, EZ, q(3, 5)), v3(q(9), q(0), q(0)))), Bt = toMixed(CylinderSolid{Cylinder{c, EX, q(9, 25)}, q(0), q(9)});
  const unsigned long long before = g_engine.freeform; double v[3]; const auto t0 = std::chrono::steady_clock::now(); int k = 0;
  for (const Op op : {Op::Intersection, Op::Difference, Op::Union}) { const MixedSolid R = boolean(A, Bn, op); CHECK(analyze(R).closed && hasBoxedVertices(R) && meshGaps(tessellate(R, 32)) == 0); v[k++] = vol0(R); }
  const double secBoxes = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  CHECK(g_engine.freeform == before + 3);
  CHECK(near(v[0] + v[1], vol0(A), 1e-6) && near(v[2] + v[0], vol0(A) + vol0(Bt), 1e-6));
  const auto t1 = std::chrono::steady_clock::now(); const MixedSolid T = booleanGeneric(A, Bt, Op::Difference);  // (the generic engine itself: boolean() sends this pair through the boxes first)
  CHECK(near(v[1], vol0(T), 1e-6) && analyze(boolean(A, Bn, Op::Difference)).genus == analyze(T).genus);
  std::printf("  a revolved cubic and a NURBS cylinder through boolean(): 3 Booleans in %.1f s; A - B against the generic engine with an analytic cylinder (%.1f s): %.1e (relative)\n",
              secBoxes, std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count(), std::fabs(v[1] - vol0(T)) / std::max(1.0, vol0(T)));
  // (4) the low degrees stay with the generic engine: exact vertices, a result that can be an operand again
  // (... and it knows what it is made of, for a later Boolean with a solid of higher degree)
  const MixedSolid lo = exactOf(boolean(toMixed(cyl), toMixed(ball(11, 3, 7, 12)), Op::Difference)); CHECK(!hasBoxedVertices(lo) && lo.freeform && lo.freeform->solids.size() == 2);
  // (5) results as operands. Low degrees first, where the generic engine does the same chain exactly:
  // (torus - ball) + cylinder, as one Boolean of three solids through boxes, against two exact Booleans in a row
  { const MixedSolid X = toMixed(tor), Y = toMixed(ball(21, 3, 2, 12)), Z = toMixed(cyl);
    MixedSolid f1, f2; CHECK(booleanFreeform(X, Y, Op::Difference, f1) && booleanFreeform(f1, Z, Op::Union, f2));
    const MixedSolid g2 = exactOf(boolean(boolean(X, Y, Op::Difference), Z, Op::Union));
    CHECK(hasBoxedVertices(f2) && f2.freeform && f2.freeform->solids.size() == 3 && !hasBoxedVertices(g2));
    CHECK(analyze(f2).closed && analyze(f2).manifold && analyze(f2).S == analyze(g2).S && analyze(f2).genus == analyze(g2).genus && near(vol0(f2), vol0(g2), 1e-7) && meshGaps(tessellate(f2, 32)) == 0);
    std::printf("  (torus - ball) + cylinder: three solids at once through boxes, and two exact Booleans in a row: %.1e (relative)\n", std::fabs(vol0(f2) - vol0(g2)) / vol0(g2)); }
  // ... then with the patch of higher degree, through boolean(): (vase - pipe) cut by a ball that also meets the pipe
  // (points on three surfaces), and an exact result (pipe - ball: two pieces) against the vase
  { const MixedSolid W = toMixed(ball(20, 3, 18, 10)); const unsigned long long b0 = g_engine.freeform;
    const MixedSolid h1 = boolean(A, Bn, Op::Difference), h2 = boolean(h1, W, Op::Difference), h3 = boolean(h1, W, Op::Intersection);
    CHECK(g_engine.freeform == b0 + 3 && h2.freeform && h2.freeform->solids.size() == 3);
    for (const MixedSolid* m : {&h2, &h3}) CHECK(analyze(*m).closed && analyze(*m).manifold && meshGaps(tessellate(*m, 32)) == 0);
    CHECK(near(vol0(h2) + vol0(h3), vol0(h1), 1e-7) && analyze(h2).genus == 1 && analyze(h3).genus == 1);
    const MixedSolid lo2 = exactOf(boolean(Bn, W, Op::Difference)); CHECK(!hasBoxedVertices(lo2) && lo2.freeform && analyze(lo2).S == 2);
    const MixedSolid m1 = boolean(lo2, A, Op::Intersection), m2 = boolean(lo2, A, Op::Difference);
    CHECK(hasBoxedVertices(m1) && analyze(m1).closed && analyze(m2).closed && near(vol0(m1) + vol0(m2), vol0(lo2), 1e-7));
    std::printf("  results as operands through boolean(): (vase - pipe) -/* ball: parts add up to %.1e; (pipe - ball) */- vase: %.1e (relative)\n",
                std::fabs(vol0(h2) + vol0(h3) - vol0(h1)) / vol0(h1), std::fabs(vol0(m1) + vol0(m2) - vol0(lo2)) / vol0(lo2)); }
  // (6) solids with planar faces as NURBS solids of flat patches: they can be operands of that Boolean too
  { const MixedSolid box = boxQ(q(0), q(-3), q(1), q(4), q(3), q(3));
    const MixedSolid L = boolean(boxQ(q(0), q(0), q(0), q(4), q(4), q(2)), boxQ(q(2), q(2), q(-1), q(5), q(5), q(3)), Op::Difference);
    NurbsSolid sb, sl, none;
    CHECK(nurbsSolidOfPlanar(box, sb) && sb.patches.size() == 6 && near(vol0(toMixed(sb)), 48, 1e-12));
    CHECK(nurbsSolidOfPlanar(L, sl) && sl.patches.size() == 60 && near(vol0(toMixed(sl)), 24, 1e-12) && analyze(toMixed(sl)).genus == 0);
    // faces with holes (each hole joined to the outline by a bridge): a plate with one and with two holes through it, a blind pocket
    { const MixedSolid plate = boxQ(q(-4), q(-4), q(-1), q(4), q(4), q(1)), one = boolean(plate, boxQ(q(1), q(1), q(-2), q(2), q(2), q(2)), Op::Difference);
      const MixedSolid two = boolean(one, boxQ(q(-3), q(-3), q(-2), q(-1), q(-2), q(2)), Op::Difference), pocket = boolean(plate, boxQ(q(-1), q(-1), q(0), q(1), q(1), q(2)), Op::Difference);
      for (const MixedSolid* hm : {&one, &two, &pocket}) { NurbsSolid sh; CHECK(nurbsSolidOfPlanar(*hm, sh)); const MixedSolid back = toMixed(sh); CHECK(near(vol0(back), vol0(*hm), 1e-12) && analyze(back).genus == analyze(*hm).genus); }
      // holes in a grid (corners in rows, several bridges from one corner of the outline): 4 and 9 square holes
      for (int g : {2, 3}) { MixedSolid pl = boxQ(q(-37, 10), q(-36, 10), q(-3, 10), q(38, 10), q(39, 10), q(4, 10));
        for (int i = 0; i < g; ++i) for (int j = 0; j < g; ++j) { const Q x0 = q(-33, 10) + q(70 * i, 10 * g), y0 = q(-31, 10) + q(70 * j, 10 * g), w = q(30, 10 * g); pl = boolean(pl, boxQ(x0, y0, q(-2), x0 + w, y0 + w, q(2)), Op::Difference); }
        NurbsSolid sg; CHECK(nurbsSolidOfPlanar(pl, sg)); const MixedSolid back = toMixed(sg); CHECK(near(vol0(back), vol0(pl), 1e-12) && analyze(back).genus == (long long)(g * g)); }
      // ... and as an operand, both ways: a NURBS torus and a block with a hole through it (nothing in a special position)
      const MixedSolid tool = boolean(boxQ(q(1, 10), q(-3), q(-7, 10), q(7, 2), q(3), q(2, 5)), boxQ(q(6, 5), q(-3, 5), q(-2), q(12, 5), q(9, 10), q(2)), Op::Difference);
      for (const Op op : {Op::Difference, Op::Intersection}) { MixedSolid fh; CHECK(booleanFreeform(toMixed(tor), tool, op, fh)); const MixedSolid gh = boolean(toMixed(tor), tool, op);
        CHECK(analyze(fh).closed && analyze(fh).S == analyze(gh).S && analyze(fh).genus == analyze(gh).genus && near(vol0(fh), vol0(gh), 1e-8)); } }
    // not for: a curved face, a result of the boxes
    CHECK(!nurbsSolidOfPlanar(toMixed(BallSolid{Sphere{O, q(4)}}), none) && !nurbsSolidOfPlanar(toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)}), none));
    // the same Boolean both ways: a NURBS torus and a box, an L-shaped block (the generic engine: exact)
    // (in general position: a face of the block on the torus's top circle, or in the plane of its equators, is a
    // configuration that way refuses - the next check)
    const MixedSolid X = toMixed(tor); double worst2 = 0; int n2 = 0;
    const MixedSolid tb = boxQ(q(1, 3), q(-3), q(-2), q(4), q(3), q(1, 2)), tl = boolean(boxQ(q(1, 3), q(1, 7), q(1, 5), q(4), q(4), q(2)), boxQ(q(2), q(2), q(-1), q(5), q(5), q(3)), Op::Difference);
    { MixedSolid f; CHECK(refusal([&] { booleanFreeform(X, box, Op::Difference, f); }) == "unsupported"); CHECK(analyze(boolean(X, box, Op::Difference)).closed); }
    for (const MixedSolid* tool : {&tb, &tl}) for (const Op op : {Op::Difference, Op::Intersection}) {
      MixedSolid f; CHECK(booleanFreeform(X, *tool, op, f)); const MixedSolid g = boolean(X, *tool, op);
      CHECK(hasBoxedVertices(f) && !hasBoxedVertices(g) && g.freeform && analyze(f).closed && analyze(f).S == analyze(g).S && analyze(f).genus == analyze(g).genus && near(vol0(f), vol0(g), 1e-7) && (f.faces.empty() || meshGaps(tessellate(f, 32)) == 0));
      worst2 = std::max(worst2, std::fabs(vol0(f) - vol0(g)) / std::max(1.0, vol0(g))); ++n2;
    }
    // through boolean(): a result of the boxes cut by a box; a NURBS solid cut by a box (exact) against the vase
    const MixedSolid by = boxQ(q(1, 3), q(-4), q(7, 5), q(4), q(4), q(5)), h1 = boolean(A, Bn, Op::Difference);
    const MixedSolid h2 = boolean(h1, by, Op::Difference), h3 = boolean(h1, by, Op::Intersection);
    CHECK(analyze(h2).closed && analyze(h3).closed && near(vol0(h2) + vol0(h3), vol0(h1), 1e-7) && meshGaps(tessellate(h2, 32)) == 0 && h2.freeform && h2.freeform->solids.size() == 3);
    const MixedSolid c1 = boolean(Bn, by, Op::Intersection); CHECK(!hasBoxedVertices(c1) && c1.freeform);
    const MixedSolid c2 = boolean(A, c1, Op::Difference), c3 = boolean(A, c1, Op::Intersection);
    CHECK(hasBoxedVertices(c2) && analyze(c2).closed && analyze(c3).closed && near(vol0(c2) + vol0(c3), vol0(A), 1e-7));
    std::printf("  planar solids as operands: %d Booleans of a NURBS torus and a block agree both ways (%.1e); a result cut by a box, a cut solid against the vase: parts add up to %.1e, %.1e\n",
                n2, worst2, std::fabs(vol0(h2) + vol0(h3) - vol0(h1)) / vol0(h1), std::fabs(vol0(c2) + vol0(c3) - vol0(A)) / vol0(A)); }
  // (7) the kernel's own ball, cylinder, cone and ring as NURBS solids (rational radius or slope, an axis with a rational frame): operands too
  { struct Pr { MixedSolid m; bool ok; size_t patches; };
    for (const Pr& pr : {Pr{toMixed(BallSolid{Sphere{v3(q(1), q(2), q(3)), q(9, 4)}}), true, 8}, Pr{toMixed(BallSolid{Sphere{O, q(2)}}), false, 0},
                         Pr{toMixed(CylinderSolid{Cylinder{v3(q(1), q(1), q(0)), EZ, q(4)}, q(-1), q(3)}), true, 4}, Pr{toMixed(CylinderSolid{Cylinder{O, v3(q(3), q(4), q(0)), q(1)}, q(0), q(1)}), true, 4},
                         Pr{toMixed(CylinderSolid{Cylinder{O, v3(q(1), q(1), q(1)), q(1)}, q(0), q(1)}), false, 0}, Pr{toMixed(TorusSolid{Torus{O, EZ, q(2), q(1)}}), true, 16},
                         Pr{toMixed(TorusSolid{Torus{v3(q(1), q(0), q(0)), v3(q(3), q(4), q(0)), q(2), q(1, 2)}}), true, 16}, Pr{toMixed(ConeSolid{Cone{O, EZ, q(1)}, q(0), q(2)}), true, 4},
                         Pr{toMixed(ConeSolid{Cone{v3(q(1), q(2), q(0)), EZ, q(1, 4)}, q(1), q(3)}), true, 4}, Pr{toMixed(ConeSolid{Cone{O, v3(q(0), q(3), q(4)), q(9, 16)}, q(0), q(1)}), true, 4},
                         Pr{toMixed(ConeSolid{Cone{O, EZ, q(1, 3)}, q(0), q(2)}), false, 0}}) {
      NurbsSolid sN; const bool ok = nurbsSolidOfPrimitive(pr.m, sN); CHECK(ok == pr.ok);
      if (ok) CHECK(sN.patches.size() == pr.patches && near(vol0(toMixed(sN)), vol0(pr.m), 1e-10));
    }
    // a cut ball is no primitive
    { NurbsSolid sN; CHECK(!nurbsSolidOfPrimitive(boolean(toMixed(BallSolid{Sphere{O, q(4)}}), boxQ(q(0), q(0), q(0), q(3), q(3), q(3)), Op::Difference), sN)); }
    // both ways: a NURBS torus minus the kernel's own ball, and minus its cylinder (the generic engine: exact)
    const MixedSolid X = toMixed(tor), ballA = toMixed(BallSolid{Sphere{v3(q(2), q(3, 10), q(9, 5)), q(1)}}), cylA = toMixed(CylinderSolid{Cylinder{v3(q(21, 10), q(3, 10), q(0)), EZ, q(1, 4)}, q(-2), q(5)});
    const MixedSolid coneA = toMixed(ConeSolid{Cone{v3(q(21, 10), q(3, 10), q(-11, 10)), EZ, q(1, 4)}, q(1, 2), q(5, 2)});
    double worst3 = 0;
    for (const MixedSolid* tool : {&ballA, &cylA, &coneA}) { MixedSolid f; CHECK(booleanFreeform(X, *tool, Op::Difference, f)); const MixedSolid g = exactOf(boolean(X, *tool, Op::Difference));
      CHECK(hasBoxedVertices(f) && !hasBoxedVertices(g) && g.freeform && analyze(f).closed && analyze(f).S == analyze(g).S && analyze(f).genus == analyze(g).genus && near(vol0(f), vol0(g), 1e-8) && meshGaps(tessellate(f, 32)) == 0);
      worst3 = std::max(worst3, std::fabs(vol0(f) - vol0(g)) / vol0(g)); }
    // through boolean(): the result of the boxes against the kernel's own ball, then its cylinder (four solids at once)
    const MixedSolid h1 = boolean(A, Bn, Op::Difference), h2 = boolean(h1, ballA, Op::Difference), h3 = boolean(h2, cylA, Op::Difference), h4 = boolean(h2, cylA, Op::Intersection);
    CHECK(h3.freeform && h3.freeform->solids.size() == 4 && analyze(h3).closed && analyze(h4).closed && near(vol0(h3) + vol0(h4), vol0(h2), 1e-8) && meshGaps(tessellate(h3, 32)) == 0);
    // (the number that the generic engine gave for (vase - pipe) - ball with both tools on the kernel's own surfaces, in 73 + 1049 s: docs/M5_ENGINE.md)
    CHECK(near(vol0(h2), 29.322861667, 1e-9));
    std::printf("  the kernel's own ball, cylinder, cone and ring as operands: a NURBS torus minus them both ways (%.1e); (vase - pipe) - ball = %.9f; with the cylinder, parts add up to %.1e\n",
                worst3, vol0(h2), std::fabs(vol0(h3) + vol0(h4) - vol0(h2)) / vol0(h2)); }
  // (8) a patch of higher degree against solids on the kernel's own surfaces: through the boxes first (seconds), and
  // what they refuse - a special position - by the generic engine (exact). Results of the kernel's special-purpose code
  // know what they are made of too.
  { const unsigned long long f0 = g_engine.freeform, r0 = g_engine.freeformRefused;
    const MixedSolid ballA = toMixed(BallSolid{Sphere{v3(q(2), q(3, 10), q(9, 5)), q(1)}});
    const MixedSolid b1 = boolean(A, ballA, Op::Difference); CHECK(g_engine.freeform == f0 + 1 && hasBoxedVertices(b1) && analyze(b1).closed);
    CHECK(near(vol0(b1), vol0(A) - vol0(boolean(A, ballA, Op::Intersection)), 1e-8));
    // (a face in the plane of the vase's top, both solids below it, the rims of the two faces crossing: flush faces. The
    // boxes refused this - "no proof there" - and the generic engine took it; since the rims of flush faces may cross
    // (docs/M5_ENGINE.md) the boxes solve it, and the generic engine is the judge.)
    const MixedSolid flush = boxQ(q(0), q(0), q(3), q(4), q(4), q(4));
    const MixedSolid c1 = boolean(A, flush, Op::Difference); CHECK(g_engine.freeformRefused == r0 && hasBoxedVertices(c1) && analyze(c1).closed);
    { const MixedSolid g1 = booleanGeneric(A, flush, Op::Difference); CHECK(!hasBoxedVertices(g1) && analyze(g1).closed && analyze(g1).genus == analyze(c1).genus && near(vol0(c1), vol0(g1), 1e-6)); }
    CHECK(near(vol0(c1) + vol0(boolean(A, flush, Op::Intersection)), vol0(A), 1e-8));
    const MixedSolid holed = boolean(boxQ(q(1, 3), q(-4), q(7, 5), q(4), q(4), q(5)), toMixed(CylinderSolid{Cylinder{v3(q(11, 5), q(3, 10), q(0)), EZ, q(1, 4)}, q(-2), q(6)}), Op::Difference);
    // (between two solids on the kernel's own surfaces the form is not made at once: the result keeps its recipe, and the form is made when asked for)
    { NurbsExpr he; CHECK(!holed.freeform && holed.recipe && freeformExprOf(holed, he) && he.solids.size() == 2 && !hasBoxedVertices(holed)); }
    const MixedSolid a1 = boolean(A, holed, Op::Intersection), a2 = boolean(A, holed, Op::Difference);
    CHECK(hasBoxedVertices(a1) && analyze(a1).closed && analyze(a2).closed && near(vol0(a1) + vol0(a2), vol0(A), 1e-8) && meshGaps(tessellate(a1, 32)) == 0);
    std::printf("  a patch of higher degree and solids of the kernel: minus a ball through boxes; flush with a box through boxes too (the generic engine agrees); against a block with a hole: parts add up to %.1e\n", std::fabs(vol0(a1) + vol0(a2) - vol0(A)) / vol0(A)); }
  // a result of the boxes against a solid that is none of these (a ball with an irrational radius): nothing it is made of on that side - refused
  CHECK(refusal([&] { boolean(boolean(A, Bn, Op::Difference), toMixed(BallSolid{Sphere{v3(q(2), q(0), q(2)), q(2)}}), Op::Difference); }) == "unsupported");
}

// ---------------------------------------------------------------- the same solid in both operands (nurbs_csg.hpp, combine)
// A result as an operand together with one of the solids it was made of: (A - B) * B, (A - B) + B, (A * B) + (A - B)...
// The formula takes each solid once; with B in it twice its boundary would lie on itself everywhere, which no
// arrangement takes. Judges: the identities these Booleans must satisfy (0, A + B, A), with A a ball, B a cylinder
// through it and C a box - and the number of solids the result says it is made of.
static void testRepeatedOperands() {
  std::printf("[the way through boxes: a solid that is in both operands]\n");
  const MixedSolid A = toMixed(BallSolid{Sphere{v3(q(0), q(0), q(0)), q(4)}}), B = toMixed(CylinderSolid{Cylinder{v3(q(1, 3), q(1, 5), q(0)), EZ, q(1)}, q(-3), q(3)}), C = boxQ(q(-3), q(-3), q(1, 7), q(3), q(3), q(4));
  auto bf = [](const MixedSolid& a, const MixedSolid& b, Op op) { MixedSolid r; if (!booleanFreeform(a, b, op, r)) throw BoolError("unsupported", "not taken"); return r; };
  try {
    const MixedSolid D = bf(A, B, Op::Difference), U = bf(A, B, Op::Union), I = bf(A, B, Op::Intersection);
    const double va = vol0(A), vd = vol0(D), vu = vol0(U);
    CHECK(near(vol0(D) + vol0(I), va, 1e-6) && D.freeform && D.freeform->solids.size() == 2);
    const MixedSolid r1 = bf(D, B, Op::Intersection), r2 = bf(D, B, Op::Union), r3 = bf(D, A, Op::Difference), r4 = bf(U, A, Op::Intersection), r5 = bf(I, D, Op::Union), r6 = bf(A, A, Op::Union), r7 = bf(A, A, Op::Difference);
    CHECK(r1.faces.empty() && r3.faces.empty() && r7.faces.empty());
    CHECK(near(vol0(r2), vu, 1e-7) && near(vol0(r4), va, 1e-7) && near(vol0(r5), va, 1e-7) && near(vol0(r6), va, 1e-7));
    CHECK(r2.freeform->solids.size() == 2 && r4.freeform->solids.size() == 2 && r5.freeform->solids.size() == 2 && r6.freeform->solids.size() == 1);
    for (const MixedSolid* r : {&r2, &r4, &r5, &r6}) CHECK(analyze(*r).closed && analyze(*r).manifold && meshGaps(tessellate(*r, 32)) == 0);
    // three solids, the first result in both operands: ((A - B) - C) + ((A - B) * C) = A - B
    const MixedSolid r8 = bf(bf(D, C, Op::Difference), bf(D, C, Op::Intersection), Op::Union);
    CHECK(near(vol0(r8), vd, 1e-7) && r8.freeform->solids.size() == 3 && analyze(r8).closed);
    std::printf("  9 Booleans with a repeated solid: (A - B) * B empty, (A - B) + B = A + B to %.1e, ((A - B) - C) + ((A - B) * C) = A - B to %.1e\n", std::fabs(vol0(r2) - vu) / vu, std::fabs(vol0(r8) - vd) / vd);
  } catch (const std::exception& e) { std::printf("    %s\n", e.what()); CHECK(false); }
}

// ---------------------------------------------------------------- a whole solid must be ALL of what the file shows
// Two files of the real-model corpus (2026-12-03) were read wrongly: a tube cut in two, each half written with the
// whole tube's surface (trimmed); the cut lay in the plane of the tube's own end, so its plane passed for a cap and
// each half was taken for the whole tube. The corpus files are not in the repository; the same position is made here
// from a solid of the kernel: its top cap is moved into the plane of the bottom cap, beside it (plane, rim and corners).
// The reader must refuse - and still take the solid as it was written. Also three tubes made and cut by Rhino.
static void testWholeSolidIsAll() {
  std::printf("[STEP: a whole solid is taken only when the file shows all of it]\n");
  const MixedSolid A = toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(0), q(0), q(3))));
  std::vector<LooseBrep> bs = readStep(writeStep(A, "tube")); CHECK(bs.size() == 1); if (bs.size() != 1) return;
  { MixedSolid m; std::string why; const bool ok = trimmedSolidOfBrep(bs[0], 1e-6, m, why); CHECK(ok); if (ok) CHECK(near(volume(m), volume(A), 1e-7)); else std::printf("    as written: %s\n", why.c_str()); }
  LooseBrep b = bs[0]; int moved = 0;
  for (LooseBFace& f : b.faces) {
    LooseSurface& S = b.surfs[(size_t)f.surf]; if (S.nurbs || S.kind != 0 || std::fabs(S.o[2] - 3) > 1e-9) continue;
    S.o[0] += 50; S.o[2] = 0; ++moved;
    for (const auto& l : f.loops) for (const LooseUse& u : l) {
      LooseEdge& e = b.edges[(size_t)u.edge];
      for (int v : {e.v0, e.v1}) if (v >= 0 && std::fabs(b.verts[(size_t)v][2] - 3) < 1e-9) { b.verts[(size_t)v][0] += 50; b.verts[(size_t)v][2] = 0; }
      if (e.curve >= 0) { LooseCurve& c = b.curves[(size_t)e.curve]; if (std::fabs(c.o[2] - 3) < 1e-9) { c.o[0] += 50; c.o[2] = 0; } for (auto& g : c.guide) if (std::fabs(g[2] - 3) < 1e-9) { g[0] += 50; g[2] = 0; } }
    }
  }
  CHECK(moved == 1);
  { MixedSolid m; std::string why; const bool ok = trimmedSolidOfBrep(b, 1e-6, m, why); CHECK(!ok && why.find("one whole solid, but") != std::string::npos); if (ok) std::printf("    a part of a tube was read as the whole tube: volume %.6f\n", volume(m)); }
  // tubes from Rhino: the whole tube, and the part below the plane z = 0 (both its flat faces in that plane)
  auto file = [](const std::string& name) { std::string t; for (const char* d : {"samples/rhino_made7/", "../samples/rhino_made7/", "../../samples/rhino_made7/", "../../../samples/rhino_made7/"}) { std::ifstream f(std::string(d) + name + ".step", std::ios::binary); if (!f) continue; std::stringstream ss; ss << f.rdbuf(); t = ss.str(); break; } return t; };
  struct F { const char* name; double rhino; }; int n = 0; double worst = 0;
  for (const F& f : {F{"tube_whole", 260.65539210520558}, F{"tube_part_0", 56.554743820298611}}) {
    const std::string txt = file(f.name); CHECK(!txt.empty()); if (txt.empty()) continue;
    try { const std::vector<MixedSolid> v = solidsOfStep(txt, 1e-6); CHECK(v.size() == 1); if (v.size() != 1) continue; const double d = std::fabs(volume(v[0]) - f.rhino) / f.rhino; worst = std::max(worst, d); CHECK(d < 3e-6); ++n; }
    catch (const std::exception& e) { std::printf("    %s: %s\n", f.name, e.what()); CHECK(false); }
  }
  { bool refused = false; try { const std::vector<MixedSolid> v = solidsOfStep(file("tube_part_1"), 1e-6); if (v.size() == 1) CHECK(near(volume(v[0]), 204.10084223935962, 3e-6)); } catch (const BoolError&) { refused = true; }
    std::printf("  the moved cap is refused; %d tubes from Rhino read (volume against Rhino's: %.1e); the third %s\n", n, worst, refused ? "is refused" : "is read with Rhino's volume"); }
}

// ---------------------------------------------------------------- STEP: prisms with free-form walls, face by face
// (step_trimmed.hpp: prismSolidOfBrep.) The files are written here by hand, the way CAD systems write a plate cut from
// an outline: two caps, each ONE face with the holes as inner loops; under every piece of the outline a wall - a plane
// under a straight piece, a cylinder under an arc, a B-spline surface (the curve pushed along the direction) under a
// spline. The kernel's own writer never writes such a file (it cuts the caps into pieces), so it cannot make these.
// (The files say nothing true about which way a face looks or a loop runs: this reader does not ask.)
// The judge shares nothing with the reader: the area inside the outline from the pieces as they were made (closed
// formulas for lines and arcs; polygons of 4000 and of 8000 points per span or arc, and what the two tend to), times
// the height.
namespace prismfile {
struct OPiece { int kind = 0; double x0 = 0, y0 = 0, x1 = 0, y1 = 0, cx = 0, cy = 0, r = 0; bool ccw = true; int deg = 0; std::vector<double> knots; std::vector<std::array<double, 2>> cp; std::vector<double> w; bool cut = false; double ta = 0, tb = 0; };  // 0 a line, 1 an arc, 2 a spline (cut: only its part between the parameters ta and tb)
using Outline = std::vector<OPiece>;
struct Placing { double R[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, t[3] = {0, 0, 0}, s = 1; };
static OPiece line(double x0, double y0, double x1, double y1) { OPiece p; p.kind = 0; p.x0 = x0; p.y0 = y0; p.x1 = x1; p.y1 = y1; return p; }
static OPiece arc(double cx, double cy, double r, double a0, double a1) {  // from the angle a0 to a1 (a1 > a0: counterclockwise)
  OPiece p; p.kind = 1; p.cx = cx; p.cy = cy; p.r = r; p.ccw = a1 > a0; p.x0 = cx + r * std::cos(a0); p.y0 = cy + r * std::sin(a0); p.x1 = cx + r * std::cos(a1); p.y1 = cy + r * std::sin(a1); return p;
}
static OPiece spline(int deg, std::vector<std::array<double, 2>> cp, std::vector<double> w = {}) {  // clamped, its knots 0, 1, 2...
  OPiece p; p.kind = 2; p.deg = deg; const int n = (int)cp.size();
  if (!w.empty() && deg == 2) { for (int i = 0; i < 3; ++i) p.knots.push_back(0); for (int i = 1; i < (n - 1) / 2; ++i) { p.knots.push_back(i); p.knots.push_back(i); } for (int i = 0; i < 3; ++i) p.knots.push_back((n - 1) / 2); }  // (arcs of conics: double knots)
  else { for (int i = 0; i <= deg; ++i) p.knots.push_back(0); for (int i = 1; i < n - deg; ++i) p.knots.push_back(i); for (int i = 0; i <= deg; ++i) p.knots.push_back(n - deg); }
  p.x0 = cp.front()[0]; p.y0 = cp.front()[1]; p.x1 = cp.back()[0]; p.y1 = cp.back()[1]; p.cp = std::move(cp); p.w = std::move(w); return p;
}
static Outline closedCubic(const std::vector<std::array<double, 2>>& ring) { std::vector<std::array<double, 2>> cp = ring; cp.push_back(ring.front()); return {spline(3, cp)}; }
static Outline circleLoop(double cx, double cy, double r) { OPiece p = arc(cx, cy, r, 0, 2 * PI); p.x1 = p.x0; p.y1 = p.y0; return {p}; }
static Outline circleAsSpline(double cx, double cy, double r) {  // the circle as a rational quadratic B-spline (what the reader takes for a cylinder at first)
  const double s = std::sqrt(0.5), X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0};
  std::vector<std::array<double, 2>> cp; std::vector<double> w; for (int i = 0; i < 9; ++i) { cp.push_back({{cx + r * X[i], cy + r * Y[i]}}); w.push_back(i % 2 ? s : 1); }
  return {spline(2, cp, w)};
}
static Outline roundedRect(double x0, double y0, double x1, double y1, double r) {
  const double h = PI / 2;
  return {line(x0 + r, y0, x1 - r, y0), arc(x1 - r, y0 + r, r, -h, 0), line(x1, y0 + r, x1, y1 - r), arc(x1 - r, y1 - r, r, 0, h), line(x1 - r, y1, x0 + r, y1), arc(x0 + r, y1 - r, r, h, 2 * h), line(x0, y1 - r, x0, y0 + r), arc(x0 + r, y0 + r, r, 2 * h, 3 * h)};
}
static Outline slot(double x0, double x1, double y, double r) {  // run clockwise (a hole), its two ends half circles
  const double h = PI / 2;
  return {line(x1, y - r, x0, y - r), arc(x0, y, r, 3 * h, h), line(x0, y + r, x1, y + r), arc(x1, y, r, h, -h)};
}
// points of a piece, from its start to its end (the judge's own)
static void points(const OPiece& p, int fine, std::vector<std::array<double, 2>>& out) {
  if (p.kind == 0) { out.push_back({{p.x0, p.y0}}); return; }
  if (p.kind == 1) { const double a0 = std::atan2(p.y0 - p.cy, p.x0 - p.cx); double sw = std::atan2(p.y1 - p.cy, p.x1 - p.cx) - a0; if (p.ccw) { while (sw <= 1e-12) sw += 2 * PI; } else { while (sw >= -1e-12) sw -= 2 * PI; }
    const int n = 4000 * fine; for (int i = 0; i < n; ++i) { const double a = a0 + sw * i / n; out.push_back({{p.cx + p.r * std::cos(a), p.cy + p.r * std::sin(a)}}); } return; }
  const int n = (int)p.cp.size(); const double t0 = p.cut ? p.ta : p.knots[(size_t)p.deg], t1 = p.cut ? p.tb : p.knots[(size_t)n]; const int M = 4000 * fine * (n - p.deg);
  for (int i = 0; i < M; ++i) { const double t = t0 + (t1 - t0) * i / M; int span; double B[8]; step_detail::Nurbs::basis(p.knots, p.deg, n, t, span, B); double h[3] = {0, 0, 0};
    for (int k = 0; k <= p.deg; ++k) { const size_t j = (size_t)(span - p.deg + k); const double w = p.w.empty() ? 1 : p.w[j]; h[0] += B[k] * w * p.cp[j][0]; h[1] += B[k] * w * p.cp[j][1]; h[2] += B[k] * w; }
    out.push_back({{h[0] / h[2], h[1] / h[2]}}); }
}
static double area(const Outline& l, int fine) { std::vector<std::array<double, 2>> p; for (const OPiece& x : l) points(x, fine, p); double a = 0; for (size_t i = 0; i < p.size(); ++i) { const auto& u = p[i]; const auto& v = p[(i + 1) % p.size()]; a += u[0] * v[1] - v[0] * u[1]; } return std::fabs(a) / 2; }
// (the error of a polygon falls as the square of its step: two polygons give the limit)
static double area(const Outline& l) { return (4 * area(l, 2) - area(l, 1)) / 3; }
// the area inside the first loop without the others
static double area(const std::vector<Outline>& ls) { double a = area(ls[0]); for (size_t i = 1; i < ls.size(); ++i) a -= area(ls[i]); return a; }

// The file: the outline (loops[0]) with its holes between the heights z0 and z1, placed by P. over: how far the
// B-spline walls run beyond the caps at both ends (CAD systems often write the wall longer than the plate is thick).
static std::string write(const std::vector<Outline>& loops, double z0, double z1, const Placing& P = Placing(), double over = 0) {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('prism.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n"; int next = 1; char buf[64];
  auto add = [&](const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; };
  auto num = [&](double v) { std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); s.insert(e, "."); } return s; };
  auto ref = [](int i) { return "#" + std::to_string(i); };
  auto pt = [&](double x, double y, double z) { double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = P.s * (P.R[k][0] * x + P.R[k][1] * y + P.R[k][2] * z) + P.t[k]; return add("CARTESIAN_POINT('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); };
  auto dr = [&](double x, double y, double z) { const double l = std::sqrt(x * x + y * y + z * z); double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = (P.R[k][0] * x + P.R[k][1] * y + P.R[k][2] * z) / l; return add("DIRECTION('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); };
  auto axis = [&](double x, double y, double z, double ax, double ay, double az, double rx, double ry, double rz) { const int a = pt(x, y, z), b = dr(ax, ay, az), c = dr(rx, ry, rz); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); };
  auto lineCurve = [&](double x0, double y0, double zz0, double dx, double dy, double dz) { const int a = pt(x0, y0, zz0), d = dr(dx, dy, dz); const int v = add("VECTOR(''," + ref(d) + ",1.)"); return add("LINE(''," + ref(a) + "," + ref(v) + ")"); };
  auto knotLists = [&](const std::vector<double>& k) { std::string mu, kn; size_t i = 0; while (i < k.size()) { size_t j = i; while (j < k.size() && k[j] == k[i]) ++j; mu += (mu.empty() ? "" : ",") + std::to_string(j - i); kn += (kn.empty() ? "" : ",") + num(k[i]); i = j; } return "(" + mu + "),(" + kn + ")"; };
  auto curveOf = [&](const OPiece& p, double z) {
    if (p.kind == 0) return lineCurve(p.x0, p.y0, z, p.x1 - p.x0, p.y1 - p.y0, 0);
    if (p.kind == 1) return add("CIRCLE(''," + ref(axis(p.cx, p.cy, z, 0, 0, p.ccw ? 1 : -1, 1, 0, 0)) + "," + num(P.s * p.r) + ")");
    std::string pts, ws; for (size_t i = 0; i < p.cp.size(); ++i) { pts += (i ? "," : "") + ref(pt(p.cp[i][0], p.cp[i][1], z)); if (!p.w.empty()) ws += (i ? "," : "") + num(p.w[i]); }
    if (p.w.empty()) return add("B_SPLINE_CURVE_WITH_KNOTS(''," + std::to_string(p.deg) + ",(" + pts + "),.UNSPECIFIED.,.F.,.F.," + knotLists(p.knots) + ",.UNSPECIFIED.)");
    return add("(BOUNDED_CURVE() B_SPLINE_CURVE(" + std::to_string(p.deg) + ",(" + pts + "),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(" + knotLists(p.knots) + ",.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((" + ws + ")) REPRESENTATION_ITEM(''))");
  };
  auto surfOf = [&](const OPiece& p) {
    if (p.kind == 0) return add("PLANE(''," + ref(axis(p.x0, p.y0, z0, p.y1 - p.y0, -(p.x1 - p.x0), 0, 0, 0, 1)) + ")");
    if (p.kind == 1) return add("CYLINDRICAL_SURFACE(''," + ref(axis(p.cx, p.cy, z0, 0, 0, 1, 1, 0, 0)) + "," + num(P.s * p.r) + ")");
    std::string cps, ws; for (size_t i = 0; i < p.cp.size(); ++i) { cps += std::string(i ? "," : "") + "(" + ref(pt(p.cp[i][0], p.cp[i][1], z0 - over)) + "," + ref(pt(p.cp[i][0], p.cp[i][1], z1 + over)) + ")"; if (!p.w.empty()) ws += std::string(i ? "," : "") + "(" + num(p.w[i]) + "," + num(p.w[i]) + ")"; }
    const std::string deg = std::to_string(p.deg) + ",1", kn = knotLists(p.knots), mu = kn.substr(0, kn.find("),(") + 1) + ",(2,2)," + kn.substr(kn.find("),(") + 2) + ",(0.,1.),.UNSPECIFIED.";
    if (p.w.empty()) return add("B_SPLINE_SURFACE_WITH_KNOTS(''," + deg + ",(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.," + mu + ")");
    return add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(" + deg + ",(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(" + mu + ") GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())");
  };
  auto oriented = [&](int e, bool fwd) { return add("ORIENTED_EDGE('',*,*," + ref(e) + (fwd ? ",.T.)" : ",.F.)")); };
  std::vector<int> faces; std::string bottom, top;
  for (size_t li = 0; li < loops.size(); ++li) {
    const Outline& L = loops[li]; const size_t n = L.size(); std::vector<int> vb, vt, ev, eb, et;
    for (size_t j = 0; j < n; ++j) {
      vb.push_back(add("VERTEX_POINT(''," + ref(pt(L[j].x0, L[j].y0, z0)) + ")")); vt.push_back(add("VERTEX_POINT(''," + ref(pt(L[j].x0, L[j].y0, z1)) + ")"));
      ev.push_back(add("EDGE_CURVE(''," + ref(vb[j]) + "," + ref(vt[j]) + "," + ref(lineCurve(L[j].x0, L[j].y0, z0, 0, 0, 1)) + ",.T.)"));
    }
    std::string lb, lt;
    for (size_t j = 0; j < n; ++j) { const size_t k = (j + 1) % n;
      eb.push_back(add("EDGE_CURVE(''," + ref(vb[j]) + "," + ref(vb[k]) + "," + ref(curveOf(L[j], z0)) + ",.T.)")); et.push_back(add("EDGE_CURVE(''," + ref(vt[j]) + "," + ref(vt[k]) + "," + ref(curveOf(L[j], z1)) + ",.T.)"));
      const int a = oriented(eb[j], true), b = oriented(ev[k], true), c = oriented(et[j], false), d = oriented(ev[j], false);
      const int loop = add("EDGE_LOOP('',(" + ref(a) + "," + ref(b) + "," + ref(c) + "," + ref(d) + "))"), bound = add("FACE_OUTER_BOUND(''," + ref(loop) + ",.T.)");
      faces.push_back(add("ADVANCED_FACE('',(" + ref(bound) + ")," + ref(surfOf(L[j])) + ",.T.)"));
      lb += (j ? "," : "") + ref(oriented(eb[j], true)); lt += (j ? "," : "") + ref(oriented(et[j], true));
    }
    const char* kind = li == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND";
    bottom += (li ? "," : "") + ref(add(std::string(kind) + "(''," + ref(add("EDGE_LOOP('',(" + lb + "))")) + ",.T.)")); top += (li ? "," : "") + ref(add(std::string(kind) + "(''," + ref(add("EDGE_LOOP('',(" + lt + "))")) + ",.T.)"));
  }
  faces.push_back(add("ADVANCED_FACE('',(" + bottom + ")," + ref(add("PLANE(''," + ref(axis(0, 0, z0, 0, 0, -1, 1, 0, 0)) + ")")) + ",.T.)"));
  faces.push_back(add("ADVANCED_FACE('',(" + top + ")," + ref(add("PLANE(''," + ref(axis(0, 0, z1, 0, 0, 1, 1, 0, 0)) + ")")) + ",.T.)"));
  std::string fl; for (size_t i = 0; i < faces.size(); ++i) fl += (i ? "," : "") + ref(faces[i]);
  add("MANIFOLD_SOLID_BREP('prism'," + ref(add("CLOSED_SHELL('',(" + fl + "))")) + ")");
  return out + "ENDSEC;\nEND-ISO-10303-21;\n";
}
static Placing turned(int which, double s = 1) {  // rigid placements with rational directions
  Placing P; P.s = s;
  if (which == 1) { const double R[3][3] = {{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 3; P.t[0] = 7.25; P.t[1] = -3.5; P.t[2] = 11; }
  if (which == 2) { const double R[3][3] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j]; P.t[0] = -2; P.t[1] = 0.125; P.t[2] = 40; }
  if (which == 3) { const double R[3][3] = {{3, 0, 4}, {0, 5, 0}, {-4, 0, 3}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 5; P.t[0] = 0.3; P.t[1] = 0.7; P.t[2] = -1.9; }
  return P;
}
}  // namespace prismfile

// reads the one solid of the text as a prism; -1: refused (why says it)
static double prismVolume(const std::string& txt, double tol, std::string& why, long long* genus = nullptr, MixedSolid* keep = nullptr) {
  const std::vector<LooseBrep> bs = readStep(txt); if (bs.size() != 1) { why = "not one solid in the file"; return -1; }
  MixedSolid m; if (!prismSolidOfBrep(bs[0], tol, m, why)) return -1;
  const MTopo t = analyze(m); if (!t.closed || !t.manifold || t.S != 1) { why = "read, but not one closed solid"; return -2; }
  if (genus) *genus = t.genus; if (keep) *keep = m; return volume(m);
}

static void testPrismKnown() {
  std::printf("[STEP: prisms with free-form walls, face by face - known solutions]\n");
  using namespace prismfile;
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  auto moved = [](std::vector<std::array<double, 2>> r, double s, double dx, double dy) { for (auto& p : r) p = {{p[0] * s + dx, p[1] * s + dy}}; return r; };
  struct Case { const char* what; std::vector<Outline> loops; double z0, z1, over, known; int place; };  // known: the area in closed form where there is one (< 0: none)
  const double aRing = area(closedCubic(ring));
  std::vector<Case> cs;
  // a rounded plate with a round hole, a slot and a free-form hole: lines, quarter arcs that touch them, a whole circle, half circles
  cs.push_back({"a rounded plate: a round hole, a slot, a free-form hole", {roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), slot(-7, -2, 5, 1), closedCubic(ring)}, 0, 3, 0, 22 * 17 - (4 - PI) * 4 - PI * 2.25 - (5 * 2 + PI) - aRing, 0});
  cs.push_back({"... turned in space, its free-form wall longer than the plate", {roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), slot(-7, -2, 5, 1), closedCubic(ring)}, -1, 0.5, 0.75, 22 * 17 - (4 - PI) * 4 - PI * 2.25 - (5 * 2 + PI) - aRing, 1});
  // a free-form outline with a round hole, and with a hole that is a circle written as a B-spline (a cylinder to the first look)
  cs.push_back({"a free-form outline with a round hole", {closedCubic(moved(ring, 3, 0, 0)), circleLoop(3, 3, 1.25)}, 2, 7, 0, 9 * aRing - PI * 1.5625, 2});
  cs.push_back({"a free-form outline with a circle written as a B-spline", {closedCubic(moved(ring, 3, 0, 0)), circleAsSpline(3, 3, 1.25)}, 2, 7, 0.5, 9 * aRing - PI * 1.5625, 3});
  // an outline of three straight sides and a free-form one
  cs.push_back({"three straight sides and a free-form side", {Outline{line(0, 0, 6, 0), line(6, 0, 6, 4), spline(3, {{{6, 4}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 0)}}, 0, 2, 0.25, -1, 1});
  cs.push_back({"... and a free-form hole in it", {Outline{line(0, 0, 6, 0), line(6, 0, 6, 4), spline(3, {{{6, 4}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 0)}, closedCubic(moved(ring, 0.4, 2, 1))}, 0, 2, 0, -1, 3});
  int n = 0; double worst = 0, worstForm = 0;
  for (const Case& c : cs) {
    const double h = c.z1 - c.z0, a = area(c.loops); if (c.known >= 0) { worstForm = std::max(worstForm, std::fabs(a - c.known) / c.known); CHECK(near(a, c.known, 1e-9)); }
    std::string why; long long genus = -1; MixedSolid m; const double v = prismVolume(write(c.loops, c.z0, c.z1, turned(c.place), c.over), 1e-6, why, &genus, &m);
    CHECK(v > 0); if (!(v > 0)) { std::printf("    %s: %s\n", c.what, why.c_str()); continue; }
    const double d = std::fabs(v - a * h) / (a * h); worst = std::max(worst, d); ++n;
    CHECK(d < 1e-9); CHECK(genus == (long long)c.loops.size() - 1); CHECK(m.faces.size() >= 3 && (bool)m.freeform);
    const DisplayMesh dm = tessellate(m, 32); CHECK(meshGaps(dm) == 0); CHECK(near(meshVolume(dm), v, 2e-2));
    if (!(d < 1e-9)) std::printf("    %s: read %.12f, known %.12f\n", c.what, v, a * h);
  }
  // the way a file is read as a whole (healBrep refuses, the whole surfaces refuse, the prism is taken)
  { const std::vector<Outline> loops = {roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), closedCubic(ring)};
    try { const std::vector<MixedSolid> v = solidsOfStep(write(loops, 0, 3, turned(1)), 1e-6); CHECK(v.size() == 1); if (v.size() == 1) CHECK(near(volume(v[0]), 3 * area(loops), 1e-9)); }
    catch (const BoolError& e) { std::printf("    solidsOfStep: %s\n", e.what()); CHECK(false); } }
  // a small part in a file in metres (the corpus: plates 3 mm thick, read at 1e-5)
  { const std::vector<Outline> loops = {roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), closedCubic(ring)};
    std::string why; const double v = prismVolume(write(loops, 0, 3, turned(1, 1e-3)), 1e-5, why); CHECK(v > 0); if (v > 0) CHECK(std::fabs(v - 3e-9 * area(loops)) < 1e-9 * v); else std::printf("    in metres: %s\n", why.c_str()); }
  std::printf("  %d prisms read with the known volume (worst %.1e relative; the judge's areas against the closed forms: %.1e)\n", n, worst, worstForm);
}

static void testPrismRefusals() {
  std::printf("[STEP: prisms with free-form walls - what is no prism is refused, and what is nearly none]\n");
  using namespace prismfile;
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  const std::vector<Outline> loops = {roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), closedCubic(ring)};
  const double tol = 1e-6, known = 3 * area(loops);
  const std::vector<LooseBrep> bs = readStep(write(loops, 0, 3)); CHECK(bs.size() == 1); if (bs.size() != 1) return;
  auto tryIt = [&](const LooseBrep& b, std::string& why) { MixedSolid m; if (!prismSolidOfBrep(b, tol, m, why)) return -1.0; const MTopo t = analyze(m); return t.closed && t.manifold ? volume(m) : -2.0; };
  { std::string why; CHECK(near(tryIt(bs[0], why), known, 1e-9)); }
  int refused = 0;
  auto refusedWith = [&](const char* what, const LooseBrep& b, const char* reason) {
    std::string why; const double v = tryIt(b, why); const bool ok = v == -1.0 && why.find(reason) != std::string::npos; CHECK(ok); if (ok) ++refused; else std::printf("    %s: volume %.9f, reason \"%s\"\n", what, v, why.c_str());
  };
  auto topVertex = [&](const LooseBrep& b) { for (size_t v = 0; v < b.verts.size(); ++v) if (std::fabs(b.verts[v][2] - 3) < 1e-9) return v; return (size_t)0; };
  // a corner of the top moved up by three times the tolerance: no prism. By a third of the tolerance: the prism (the volume as it was, to the tolerance)
  { LooseBrep b = bs[0]; b.verts[topVertex(b)][2] += 3 * tol; refusedWith("a corner above the top", b, "a corner between the two caps"); }
  { LooseBrep b = bs[0]; b.verts[topVertex(b)][2] += tol / 3; std::string why; const double v = tryIt(b, why); CHECK(v > 0 && near(v, known, 1e-6)); }
  // a round wall of another radius than its edges; a round wall that leans; a flat wall that leans
  { LooseBrep b = bs[0]; bool did = false; for (LooseSurface& s : b.surfs) if (s.kind == 1 && !did) { s.r *= 1.001; did = true; } CHECK(did); refusedWith("a cylinder of another radius", b, "not on the wall's cylinder"); }
  { LooseBrep b = bs[0]; bool did = false; for (LooseSurface& s : b.surfs) if (s.kind == 1 && !did) { s.a[0] += 0.01; did = true; } CHECK(did); refusedWith("a leaning cylinder", b, "a cylinder that is not along"); }
  { LooseBrep b = bs[0]; bool did = false; for (LooseSurface& s : b.surfs) if (s.kind == 0 && std::fabs(s.a[2]) < 0.5 && !did) { s.a[2] += 0.01; did = true; } CHECK(did); refusedWith("a leaning flat wall", b, "neither along nor across"); }
  // the edge under the free-form wall not the wall's own curve (a straight line in the file): the net of the areas
  { LooseBrep b = bs[0]; int did = 0; for (LooseEdge& e : b.edges) if (e.curve >= 0 && b.curves[(size_t)e.curve].kind == 2) { e.curve = -2; ++did; } CHECK(did == 2); refusedWith("edges that do not follow their wall", b, "does not have the volume inside the file's edges"); }
  // a third cap (the top cap twice); a wall missing; a face on a sphere
  { LooseBrep b = bs[0]; for (size_t f = 0; f < bs[0].faces.size(); ++f) { const LooseSurface& s = b.surfs[(size_t)b.faces[f].surf]; if (s.kind == 0 && std::fabs(s.a[2]) > 0.5 && s.o[2] > 1) { b.faces.push_back(b.faces[f]); break; } } refusedWith("a cap twice", b, ""); }
  { LooseBrep b = bs[0]; for (size_t f = 0; f < b.faces.size(); ++f) if (b.surfs[(size_t)b.faces[f].surf].kind == 1) { b.faces.erase(b.faces.begin() + (long long)f); break; } refusedWith("a wall missing", b, "not shared by two faces"); }
  { LooseBrep b = bs[0]; bool did = false; for (LooseSurface& s : b.surfs) if (s.kind == 1 && !did) { s.kind = 2; s.type = "SPHERICAL_SURFACE"; did = true; } refusedWith("a face on a sphere", b, "no wall of a prism"); }
  // free-form walls that are no curve pushed along a line, or pushed along two directions: files of the kernel's own
  // (a tube cut by a sphere is no prism; a slanted tube cut by an upright cylinder; a tube with a blind hole). Whatever the reason: refused.
  // A tube cut by a plane along it is a prism whose wall is cut: since 2026-12-06 it is read (the reader of stepped
  // prisms and cut walls), and must be the solid that was written.
  { std::vector<std::pair<Q, Q>> rq; for (const auto& p : ring) rq.push_back({q((long long)p[0]), q((long long)p[1])});
    const MixedSolid T = toMixed(extrusionSolid(closedCubicXY(rq), v3(q(0), q(0), q(3)))), S = toMixed(extrusionSolid(closedCubicXY(rq), v3(q(1), q(0), q(3))));
    auto cyl = [&](long long z0, long long z1) { return toMixed(CylinderSolid{Cylinder{V3(q(2), q(1), q(0)), EZ, q(1, 4)}, q(z0), q(z1)}); };
    struct K { const char* what; std::function<MixedSolid()> make; bool read = false; };
    for (const K& k : {K{"a tube with a blind hole", [&] { return boolean(T, cyl(1, 4), Op::Difference); }}, K{"a slanted tube with an upright hole", [&] { return boolean(S, cyl(-1, 4), Op::Difference); }},
                       K{"a tube cut along its length", [&] { return boolean(T, boxQ(q(-9), q(-9), q(-1), q(3), q(9), q(4)), Op::Intersection); }, true}, K{"a tube cut by a ball", [&] { return boolean(T, toMixed(BallSolid{Sphere{V3(q(2), q(1), q(3)), q(1)}}), Op::Difference); }}}) {
      try { const MixedSolid R = k.make(); const std::vector<LooseBrep> rb = readStep(writeStep(R, "no prism")); CHECK(rb.size() == 1); if (rb.size() != 1) continue;
        MixedSolid m; std::string why; const bool ok = prismSolidOfBrep(rb[0], tol, m, why);
        if (k.read) { CHECK(ok); if (ok) { CHECK(near(volume(m), volume(R), 1e-9)); CHECK(analyze(m).closed); CHECK(!m.freeform); } else std::printf("    %s: %s\n", k.what, why.c_str()); continue; }
        CHECK(!ok); if (!ok) ++refused; else std::printf("    %s was read as a prism: volume %.9f, the solid's %.9f\n", k.what, volume(m), volume(R)); }
      catch (const BoolError& e) { std::printf("    %s: not made (%s)\n", k.what, e.what()); }
    } }
  // loops of a cap that cross, touch or come nearer than the tolerance; a hole outside the outline; a hole inside a hole
  // (nothing is cut when the prism is put together: such a file must not come through). A thin wall between holes is read.
  { auto plate = [&](std::vector<Outline> extra) { std::vector<Outline> l = loops; for (Outline& x : extra) l.push_back(std::move(x)); return l; };
    auto refusedFile = [&](const char* what, const std::vector<Outline>& l, const char* reason) { std::string why; const double v = prismVolume(write(l, 0, 3, turned(1)), tol, why); const bool ok = v == -1.0 && why.find(reason) != std::string::npos; CHECK(ok); if (ok) ++refused; else std::printf("    %s: volume %.9f, reason \"%s\"\n", what, v, why.c_str()); };
    refusedFile("two holes that cross", plate({circleLoop(-6.5, -2, 1.5)}), "touch or cross");
    refusedFile("a round hole across the free-form hole", plate({circleLoop(4, 1, 1)}), "touch or cross");
    refusedFile("two holes that touch", plate({circleLoop(-3, -4, 1.5)}), "touch or cross");
    refusedFile("two holes half the tolerance apart", plate({circleLoop(-3 + tol / 2, -4, 1.5)}), "touch or cross");
    refusedFile("a hole across the outline", plate({circleLoop(11.5, 0, 1)}), "touch or cross");
    refusedFile("a hole outside the outline", plate({circleLoop(20, 0, 1)}), "outside the outline");
    refusedFile("a hole inside a hole", plate({circleLoop(2, 1, 0.25)}), "inside a hole");
    { const std::vector<Outline> l = plate({circleLoop(-3 + 1e-3, -4, 1.5)}); std::string why; const double v = prismVolume(write(l, 0, 3, turned(1)), tol, why); CHECK(v > 0 && near(v, 3 * area(l), 1e-9)); if (!(v > 0)) std::printf("    a wall 0.001 thin between two holes: %s\n", why.c_str()); } }
  // a solid without a free-form face is not this reader's (healBrep's) - also where the only B-spline surface
  // is a cylinder within the tolerance: no free-form wall says which way the prism runs
  { const std::string txt = write({Outline{line(-4, -4, 4, -4), line(4, -4, 4, 4), line(4, 4, -4, 4), line(-4, 4, -4, -4)}, circleAsSpline(1, 0.5, 2)}, 0, 1, turned(1)); std::string why;
    CHECK(prismVolume(txt, tol, why) == -1 && why.find("no free-form face") != std::string::npos); }
  { std::string why; CHECK(prismVolume(write({roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5)}, 0, 3), tol, why) == -1 && why.find("no free-form face") != std::string::npos); }
  std::printf("  %d files that are no prisms refused\n", refused);
}

static void testPrismRandom() {
  std::printf("[STEP: prisms with free-form walls - random plates, against the area of the outline as it was made]\n");
  using namespace prismfile;
#ifdef GENERIC_FAST
  const int N = 12;
#else
  const int N = 40;
#endif
  std::mt19937 rng(20261206); auto pick = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); }; auto real = [&](double lo, double hi) { return lo + (hi - lo) * (double)(rng() % 100000) / 100000.0; };
  int read = 0, refused = 0, wrong = 0; double worst = 0; size_t holes = 0;
  for (int it = 0; it < N; ++it) {
    // a plate of 3 x 2 cells of 10 x 10; the outline: a rounded rectangle, or a rectangle whose top side is a free-form curve
    const double W = 30, D = 20, r = real(0.5, 3); std::vector<Outline> loops;
    if (it % 2 == 0) loops.push_back(roundedRect(0, 0, W, D, r));
    else loops.push_back(Outline{line(0, 0, W, 0), line(W, 0, W, D), spline(pick(2, 3), {{{W, D}}, {{real(20, 28), D + real(-1.5, 3)}}, {{real(12, 18), D + real(-1.5, 3)}}, {{real(2, 10), D + real(-1.5, 3)}}, {{0, D}}}), line(0, D, 0, 0)});
    bool free = it % 2 == 1;
    for (int cx = 0; cx < 3; ++cx) for (int cy = 0; cy < 2; ++cy) {
      const double x = 10 * cx + 5 + real(-0.5, 0.5), y = 10 * cy + 5 + real(-0.5, 0.5); const int kind = (cx == 1 && cy == 0 && !free) ? 3 : pick(0, 4);
      if (kind == 0) continue;
      if (kind == 1) loops.push_back(circleLoop(x, y, real(0.3, 2.5)));
      else if (kind == 2) { const double rr = real(0.3, 1.2), l = real(0.5, 2); loops.push_back(slot(x - l, x + l, y, rr)); }
      else if (kind == 3) { std::vector<std::array<double, 2>> ring; const int n = pick(5, 8); const double a0 = real(0, 6); for (int i = 0; i < n; ++i) { const double a = a0 + 2 * PI * i / n, rr = real(1.2, 2.8); ring.push_back({{x + rr * std::cos(a), y + rr * std::sin(a)}}); } loops.push_back(closedCubic(ring)); free = true; }
      else loops.push_back(circleAsSpline(x, y, real(0.3, 2.5))), free = true;
    }
    const double z0 = real(-3, 3), h = real(0.2, 6), a = area(loops); holes += loops.size() - 1;
    std::string why; long long genus = -1; const double v = prismVolume(write(loops, z0, z0 + h, turned(pick(0, 3)), it % 3 == 0 ? real(0, 2) : 0), 1e-6, why, &genus);
    if (v == -1) { ++refused; std::printf("    plate %d refused: %s\n", it, why.c_str()); continue; }
    const double d = v > 0 ? std::fabs(v - a * h) / (a * h) : 1; worst = std::max(worst, d);
    if (!(d < 1e-8) || genus != (long long)loops.size() - 1) { ++wrong; std::printf("    plate %d: read %.12f, made %.12f, genus %lld of %zu\n", it, v, a * h, genus, loops.size() - 1); } else ++read;
  }
  std::printf("  %d plates with %zu holes: %d read with the volume of the outline as made (worst %.1e relative), %d refused, %d wrong\n", N, holes, read, worst, refused, wrong);
  CHECK(wrong == 0); CHECK(refused == 0);
}

// ---------------------------------------------------------------- Booleans of a prism with free-form walls (prism_boolean.hpp)
// The judge shares nothing with the kernel: the outline as polygons of the pieces as they were made (prismfile::points),
// the tool as half-spaces in the plate's own coordinates. The common part is the integral, over the outline, of the
// length of the column inside all half-spaces: the polygon is cut along every line where two of the heights are equal
// (so the highest floor and the lowest roof are the same planes all over a part), and the length - an affine function
// there - is integrated exactly. Two polygons (steps 1 and 1/2) give the limit, as for the areas above.
namespace prismjudge {
using P2 = std::array<double, 2>; using Poly2 = std::vector<P2>;
struct HP { double n[3], d; };  // the half-space n.x <= d
static Poly2 clip(const Poly2& p, double a, double b, double c) {  // the part with a x + b y <= c (the signed area is right for any polygon)
  Poly2 o; const size_t n = p.size();
  for (size_t i = 0; i < n; ++i) { const P2& u = p[i]; const P2& v = p[(i + 1) % n]; const double fu = a * u[0] + b * u[1] - c, fv = a * v[0] + b * v[1] - c;
    if (fu <= 0) o.push_back(u);
    if ((fu < 0 && fv > 0) || (fu > 0 && fv < 0)) { const double t = fu / (fu - fv); o.push_back({{u[0] + t * (v[0] - u[0]), u[1] + t * (v[1] - u[1])}}); } }
  return o;
}
struct H { double c0, cx, cy; bool upper; };  // a height c0 + cx x + cy y: a roof (upper) or a floor
static double integral(const Poly2& p, const H& top, const H& bot) {  // of (top - bot) over the polygon: a fan of triangles, the affine function at their middles
  double s = 0;
  for (size_t i = 1; i + 1 < p.size(); ++i) { const double ar = 0.5 * ((p[i][0] - p[0][0]) * (p[i + 1][1] - p[0][1]) - (p[i][1] - p[0][1]) * (p[i + 1][0] - p[0][0])), mx = (p[0][0] + p[i][0] + p[i + 1][0]) / 3, my = (p[0][1] + p[i][1] + p[i + 1][1]) / 3;
    s += ar * ((top.c0 - bot.c0) + (top.cx - bot.cx) * mx + (top.cy - bot.cy) * my); }
  return s;
}
// sgn[i][j] (i < j): the sign of h_i - h_j on this part (0: not cut yet)
static double parts(const Poly2& p, const std::vector<H>& hs, std::vector<std::vector<int>>& sgn, size_t i, size_t j) {
  if (p.size() < 3) return 0;
  const size_t n = hs.size();
  while (i < n) { if (j >= n) { ++i; j = i + 1; continue; } if (sgn[i][j] == 0) break; ++j; }
  if (i >= n) {
    auto s = [&](size_t a, size_t b) { return a < b ? sgn[a][b] : -sgn[b][a]; };  // the sign of h_a - h_b
    int top = -1, bot = -1;
    for (size_t k = 0; k < n; ++k) { if (hs[k].upper) { if (top < 0 || s(k, (size_t)top) < 0) top = (int)k; } else { if (bot < 0 || s(k, (size_t)bot) > 0) bot = (int)k; } }
    return s((size_t)top, (size_t)bot) > 0 ? integral(p, hs[(size_t)top], hs[(size_t)bot]) : 0.0;
  }
  const double a = hs[i].cx - hs[j].cx, b = hs[i].cy - hs[j].cy, c = hs[i].c0 - hs[j].c0;  // h_i - h_j = c + a x + b y
  if (a == 0 && b == 0) { sgn[i][j] = c > 0 ? 1 : -1; const double v = parts(p, hs, sgn, i, j + 1); sgn[i][j] = 0; return v; }
  sgn[i][j] = -1; double v = parts(clip(p, a, b, -c), hs, sgn, i, j + 1);
  sgn[i][j] = 1; v += parts(clip(p, -a, -b, c), hs, sgn, i, j + 1);
  sgn[i][j] = 0; return v;
}
static double common(const std::vector<prismfile::Outline>& loops, double z0, double z1, const std::vector<HP>& tool, int fine) {
  std::vector<H> hs = {H{z1, 0, 0, true}, H{z0, 0, 0, false}};
  for (const HP& t : tool) if (t.n[2] != 0) hs.push_back(H{t.d / t.n[2], -t.n[0] / t.n[2], -t.n[1] / t.n[2], t.n[2] > 0});
  double total = 0;
  for (size_t li = 0; li < loops.size(); ++li) {
    Poly2 p; for (const prismfile::OPiece& x : loops[li]) prismfile::points(x, fine, p);
    double a = 0; for (size_t i = 0; i < p.size(); ++i) { const P2& u = p[i]; const P2& v = p[(i + 1) % p.size()]; a += u[0] * v[1] - v[0] * u[1]; }
    if (a < 0) std::reverse(p.begin(), p.end());
    for (const HP& t : tool) if (t.n[2] == 0) p = clip(p, t.n[0], t.n[1], t.d);
    std::vector<std::vector<int>> sgn(hs.size(), std::vector<int>(hs.size(), 0));
    total += (li == 0 ? 1 : -1) * parts(p, hs, sgn, 0, 1);
  }
  return total;
}
static double common(const std::vector<prismfile::Outline>& loops, double z0, double z1, const std::vector<HP>& tool) { return (4 * common(loops, z0, z1, tool, 2) - common(loops, z0, z1, tool, 1)) / 3; }
// a half-space of the world in the plate's own coordinates (the plate is placed by x = s R xi + t)
static HP local(const prismfile::Placing& P, const double n[3], double d) {
  HP h; for (int k = 0; k < 3; ++k) h.n[k] = P.s * (P.R[0][k] * n[0] + P.R[1][k] * n[1] + P.R[2][k] * n[2]);
  h.d = d - (n[0] * P.t[0] + n[1] * P.t[1] + n[2] * P.t[2]); return h;
}
static std::vector<HP> localBox(const prismfile::Placing& P, const double lo[3], const double hi[3]) {
  std::vector<HP> v; for (int k = 0; k < 3; ++k) { double n[3] = {0, 0, 0}; n[k] = 1; v.push_back(local(P, n, hi[k])); n[k] = -1; v.push_back(local(P, n, -lo[k])); } return v;
}
}  // namespace prismjudge

static MixedSolid prismOf(const std::string& txt, double tol = 1e-6) {
  const std::vector<LooseBrep> bs = readStep(txt); MixedSolid m; std::string why;
  if (bs.size() != 1 || !prismSolidOfBrep(bs[0], tol, m, why)) throw BoolError("input", "the test's prism was not read: " + why);
  return m;
}
static MixedSolid boxD(const double lo[3], const double hi[3]) { return toMixed(makeBox(Q::fromDouble(lo[0]), Q::fromDouble(lo[1]), Q::fromDouble(lo[2]), Q::fromDouble(hi[0]), Q::fromDouble(hi[1]), Q::fromDouble(hi[2]))); }
static void boundsOf(const MixedSolid& m, double lo[3], double hi[3]) { for (int k = 0; k < 3; ++k) { lo[k] = 1e300; hi[k] = -1e300; } for (const MVertex& v : m.verts) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], v.p[k]); hi[k] = std::max(hi[k], v.p[k]); } }
// closed, every edge once each way, so many shells (genus < 0: not asked), the display mesh closed and of the same volume, written as STEP
static bool sound(const MixedSolid& m, size_t shells, long long genus = -1) {
  if (m.faces.empty()) return shells == 0;
  const MTopo t = analyze(m); if (!t.closed || !t.manifold || t.S != shells || (genus >= 0 && t.genus != genus)) { std::printf("    not sound: closed %d manifold %d shells %zu (expected %zu) genus %lld (expected %lld)\n", (int)t.closed, (int)t.manifold, t.S, shells, t.genus, genus); return false; }
  const DisplayMesh dm = tessellate(m, 32); const double v = volume(m);
  if (meshGaps(dm) != 0 || !(std::fabs(meshVolume(dm) - v) <= 2e-2 * std::fabs(v))) { std::printf("    the display mesh: %zu gaps, volume %.9g against %.9g\n", meshGaps(dm), meshVolume(dm), v); return false; }
  return !writeStep(m).empty();
}

static void testPrismOpsKnown() {
  std::printf("[Booleans of a prism with free-form walls: cuts and boxes with known solutions]\n");
  using namespace prismfile;
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  const std::vector<Outline> loops = {roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), slot(-7, -2, 5, 1), closedCubic(ring)};
  const double aAll = 22 * 17 - (4 - PI) * 4 - PI * 2.25 - (5 * 2 + PI) - area(closedCubic(ring)), aRight = 4 * 17 - 2 * (4 - PI);  // (right of x = 8: no hole, two rounded corners)
  const unsigned long long before = g_engine.prism; double worst = 0, V = 1;
  auto rel = [&](double got, double want) { const double d = std::fabs(got - want) / V; worst = std::max(worst, d); return d; };
  try {
    const MixedSolid m = prismOf(write(loops, 0, 3)); V = volume(m); CHECK(near(V, 3 * aAll, 1e-9));
    // across the plate at half its height: two plates like it
    { const SolidSplit s = splitByPlane(m, Plane{V3(q(0), q(0), q(1)), q(3, 2)}); CHECK(rel(volume(s.below), 1.5 * aAll) < 1e-9); CHECK(rel(volume(s.above), 1.5 * aAll) < 1e-9);
      CHECK(sound(s.below, 1, 3)); CHECK(sound(s.above, 1, 3)); CHECK(s.below.faces.size() == m.faces.size() && s.above.faces.size() == m.faces.size()); }
    // along the walls at x = 8: the right part has no hole - two caps, the cut, three flat walls and two round ones
    { const SolidSplit s = splitByPlane(m, Plane{V3(q(1), q(0), q(0)), q(8)}); CHECK(rel(volume(s.above), 3 * aRight) < 1e-9); CHECK(rel(volume(s.below), 3 * (aAll - aRight)) < 1e-9);
      CHECK(sound(s.above, 1, 0)); CHECK(sound(s.below, 1, 3)); CHECK(s.above.faces.size() == 8); }
    // through the round hole and the slot at x = -6: the left part is one piece without a hole, the cut three faces
    { const SolidSplit s = splitByPlane(m, Plane{V3(q(1), q(0), q(0)), q(-6)}); const double n[3] = {1, 0, 0}; const double j = prismjudge::common(loops, 0, 3, {prismjudge::local(Placing(), n, -6)});
      CHECK(rel(volume(s.below), j) < 1e-8); CHECK(rel(volume(s.above), V - j) < 1e-8); CHECK(sound(s.below, 1, 0)); CHECK(sound(s.above, 1, 1));
      int inCut = 0; for (const MFace& f : s.below.faces) if (f.planar && f.pl.n[0].sign() > 0 && f.pl.n[1].sign() == 0 && f.pl.n[2].sign() == 0) ++inCut; CHECK(inCut == 3); }
    // a box over the right end, between the caps: the common part known; a pocket (the difference), a boss (the union)
    { const double lo[3] = {8, -20, 1}, hi[3] = {20, 20, 2}; const MixedSolid B = boxD(lo, hi); const double vB = 12 * 40 * 1, vI = aRight * 1;
      const MixedSolid I = boolean(m, B, Op::Intersection), D = boolean(m, B, Op::Difference), U = boolean(m, B, Op::Union), I2 = boolean(B, m, Op::Intersection), D2 = boolean(B, m, Op::Difference), U2 = boolean(B, m, Op::Union);
      CHECK(rel(volume(I), vI) < 1e-9); CHECK(rel(volume(D), V - vI) < 1e-9); CHECK(rel(volume(U), V + vB - vI) < 1e-9); CHECK(rel(volume(I2), vI) < 1e-9); CHECK(rel(volume(D2), vB - vI) < 1e-9); CHECK(rel(volume(U2), V + vB - vI) < 1e-9);
      CHECK(sound(I, 1, 0)); CHECK(sound(D, 1, 3)); CHECK(sound(U, 1, 3)); CHECK(sound(I2, 1, 0)); CHECK(sound(D2, 1, 0)); CHECK(sound(U2, 1, 3)); CHECK(I.faces.size() == 8); }
    // a box inside the material: a cavity; a box that passes through the plate: a window (one hole more); boxes around all of it and far away
    { const double lo[3] = {8.5, -1, 1}, hi[3] = {10.5, 1, 2}; const MixedSolid D = boolean(m, boxD(lo, hi), Op::Difference); CHECK(rel(volume(D), V - 4) < 1e-9); CHECK(sound(D, 2)); CHECK(D.faces.size() == m.faces.size() + 6);
      const double l2[3] = {8.5, -1, -1}, h2[3] = {10.5, 1, 5}; const MixedSolid W = boolean(m, boxD(l2, h2), Op::Difference); CHECK(rel(volume(W), V - 12) < 1e-9); CHECK(sound(W, 1, 4)); CHECK(W.faces.size() == m.faces.size() + 4);
      const MixedSolid I = boolean(m, boxD(lo, hi), Op::Intersection); CHECK(rel(volume(I), 4) < 1e-12); CHECK(I.faces.size() == 6);
      const double l3[3] = {-30, -30, -30}, h3[3] = {30, 30, 30}; const MixedSolid all = boolean(m, boxD(l3, h3), Op::Intersection), none = boolean(m, boxD(l3, h3), Op::Difference); CHECK(rel(volume(all), V) < 1e-12 && all.faces.size() == m.faces.size()); CHECK(none.faces.empty());
      const double l4[3] = {40, 40, 40}, h4[3] = {50, 50, 50}; const MixedSolid far = boolean(m, boxD(l4, h4), Op::Intersection), two = boolean(m, boxD(l4, h4), Op::Union); CHECK(far.faces.empty()); CHECK(rel(volume(two), V + 1000) < 1e-9); CHECK(sound(two, 2)); }
    // the same plate turned in space (its walls written longer than it is thick), cut by the planes of the world's axes and by a box
    for (int place : {1, 3}) {
      const Placing P = turned(place); const MixedSolid t = prismOf(write(loops, -1, 0.5, P, 0.75)); const double Vt = volume(t); CHECK(near(Vt, 1.5 * aAll, 1e-9));
      double lo[3], hi[3]; boundsOf(t, lo, hi);
      for (int ax = 0; ax < 3; ++ax) { double n[3] = {0, 0, 0}; n[ax] = 1; const double d = 0.5 * (lo[ax] + hi[ax]) + 0.0625; V3 nq(q(0), q(0), q(0)); nq[ax] = q(1);
        const SolidSplit s = splitByPlane(t, Plane{nq, Q::fromDouble(d)}); const double j = prismjudge::common(loops, -1, 0.5, {prismjudge::local(P, n, d)});
        CHECK(j > 0.05 * Vt && j < 0.95 * Vt); CHECK(rel(volume(s.below), j) < 1e-7); CHECK(rel(volume(s.above), Vt - j) < 1e-7); CHECK(sound(s.below, analyze(s.below).S)); CHECK(sound(s.above, analyze(s.above).S)); }
      double bl[3], bh[3]; for (int k = 0; k < 3; ++k) { bl[k] = lo[k] + 0.25 * (hi[k] - lo[k]); bh[k] = lo[k] + 0.75 * (hi[k] - lo[k]) + 0.125; }
      const MixedSolid B = boxD(bl, bh); const double vB = volume(B), j = prismjudge::common(loops, -1, 0.5, prismjudge::localBox(P, bl, bh));
      const MixedSolid I = boolean(t, B, Op::Intersection), D = boolean(t, B, Op::Difference), U = boolean(t, B, Op::Union);
      CHECK(j > 0.01 * Vt); CHECK(rel(volume(I), j) < 1e-7); CHECK(rel(volume(D), Vt - j) < 1e-7); CHECK(rel(volume(U), Vt + vB - j) < 1e-7);
      CHECK(sound(I, analyze(I).S)); CHECK(sound(D, analyze(D).S)); CHECK(sound(U, 1));
    }
  } catch (const BoolError& e) { std::printf("    refused: %s\n", e.what()); CHECK(false); }
  std::printf("  %llu Booleans went the prism's own way; the volumes against the known ones and the judge's: worst %.1e of the plate\n", (unsigned long long)(g_engine.prism - before), worst);
  CHECK(g_engine.prism - before == 37);  // (every one of them, none by the older ways)
}

static void testPrismOpsSpecial() {
  std::printf("[Booleans of a prism with free-form walls: special positions]\n");
  using namespace prismfile;
  const std::vector<Outline> loops = {Outline{line(0, 0, 6, 0), line(6, 0, 6, 4), spline(3, {{{6, 4}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 0)}, circleLoop(2, 2, 0.5), slot(3.5, 4.5, 1.5, 0.25)};
  MixedSolid m; try { m = prismOf(write(loops, 0, 2)); } catch (const BoolError& e) { std::printf("    %s\n", e.what()); CHECK(false); return; }
  const double V = volume(m), A = area(loops); CHECK(near(V, 2 * A, 1e-9));
  auto cutBy = [&](const V3& n, const Q& d, MixedSolid& below, MixedSolid& above) {  // the two Booleans of a cut, on the prism's own way only: "" or why it was refused
    double c[3], reach; detail::reachOf(m, c, reach); const MixedSolid half = toMixed(detail::halfBlock(Plane{n, d}, c, reach));
    try { if (!prismBoolean(m, half, Op::Intersection, below) || !prismBoolean(m, half, Op::Difference, above)) return std::string("not taken"); } catch (const BoolError& e) { return std::string(e.what()); }
    return std::string();
  };
  auto boxBy = [&](const MixedSolid& B, Op op, MixedSolid& r) { try { return prismBoolean(m, B, op, r) ? std::string() : std::string("not taken"); } catch (const BoolError& e) { return std::string(e.what()); } };
  auto judge = [&](double nx, double ny, double nz, double d) { const double n[3] = {nx, ny, nz}; return prismjudge::common(loops, 0, 2, {prismjudge::local(Placing(), n, d)}); };
  auto vol = [](const MixedSolid& s) { return s.faces.empty() ? 0.0 : volume(s); };
  MixedSolid lo, hi; std::string why;
  // a plane through two corners of the outline, crossing it at both: (0, 0) and (6, 4)
  why = cutBy(V3(q(2), q(-3), q(0)), q(0), lo, hi); CHECK(why.empty()); if (!why.empty()) std::printf("    through two corners: %s\n", why.c_str());
  else { const double j = judge(2, -3, 0, 0); CHECK(std::fabs(vol(lo) - j) < 1e-8 * V && std::fabs(vol(hi) - (V - j)) < 1e-8 * V); CHECK(j > 0.1 * V && j < 0.9 * V); CHECK(sound(lo, 1) && sound(hi, 1)); }
  // a tilted plane that meets the bottom cap in a line through the corner (0, 0), and runs through the round hole
  why = cutBy(V3(q(1), q(-1), q(1, 4)), q(0), lo, hi); CHECK(why.empty()); if (!why.empty()) std::printf("    tilted, through a corner: %s\n", why.c_str());
  else { const double j = judge(1, -1, 0.25, 0); CHECK(std::fabs(vol(lo) - j) < 1e-7 * V && std::fabs(vol(hi) - (V - j)) < 1e-7 * V); CHECK(j > 0.1 * V && j < 0.9 * V); CHECK(sound(lo, analyze(lo).S) && sound(hi, analyze(hi).S)); }
  // a plane in the top cap, in the bottom cap: all and nothing
  why = cutBy(V3(q(0), q(0), q(1)), q(2), lo, hi); CHECK(why.empty()); if (!why.empty()) std::printf("    in the top cap: %s\n", why.c_str()); else { CHECK(near(vol(lo), V, 1e-12) && lo.faces.size() == m.faces.size() && hi.faces.empty()); CHECK(sound(lo, 1, 2)); }
  why = cutBy(V3(q(0), q(0), q(1)), q(0), lo, hi); CHECK(why.empty()); if (!why.empty()) std::printf("    in the bottom cap: %s\n", why.c_str()); else { CHECK(lo.faces.empty() && near(vol(hi), V, 1e-12) && hi.faces.size() == m.faces.size()); }
  // boxes flush with the top cap: a pocket open to the top (the holes still pass below it; in the union they are closed
  // from above, and the top of the box and the cap are one face); a box standing on the cap (nothing in common, one solid)
  { const double l[3] = {1, 0.5, 1.25}, h[3] = {5, 3.5, 2}; const double j = prismjudge::common(loops, 0, 2, prismjudge::localBox(Placing(), l, h)); const MixedSolid B = boxD(l, h);
    MixedSolid I, D, U; const std::string w = boxBy(B, Op::Intersection, I) + boxBy(B, Op::Difference, D) + boxBy(B, Op::Union, U); CHECK(w.empty());
    if (!w.empty()) std::printf("    a box flush with the top cap: %s\n", w.c_str());
    else { CHECK(std::fabs(vol(I) - j) < 1e-8 * V && std::fabs(vol(D) - (V - j)) < 1e-8 * V && std::fabs(vol(U) - (V + 9 - j)) < 1e-8 * V); CHECK(sound(I, 1, 2)); CHECK(sound(D, 1, 2)); CHECK(sound(U, 1, 0));
      int top = 0; for (const MFace& f : U.faces) if (f.planar && f.pl.n[2].sign() > 0) ++top; CHECK(top == 1); } }
  { const double l[3] = {1, 0.5, 2}, h[3] = {5, 3.5, 3}; const MixedSolid B = boxD(l, h);
    MixedSolid I, D, U; const std::string w = boxBy(B, Op::Intersection, I) + boxBy(B, Op::Difference, D) + boxBy(B, Op::Union, U); CHECK(w.empty());
    if (!w.empty()) std::printf("    a box standing on the top cap: %s\n", w.c_str());
    else { CHECK(I.faces.empty()); CHECK(near(vol(D), V, 1e-12) && D.faces.size() == m.faces.size()); CHECK(near(vol(U), V + 12, 1e-12)); CHECK(sound(U, 1, 0)); } }
  // refused, each for its reason: a plane that touches the round hole, a plane in a flat wall, in the wall of the slot,
  // a box with an upright edge in a corner of the outline, a box with a face in a flat wall
  auto refusedBy = [&](const char* what, const std::string& got, const char* part, const char* part2 = nullptr) {
    const bool ok = got.find("prism: ") != std::string::npos && (got.find(part) != std::string::npos || (part2 && got.find(part2) != std::string::npos));
    if (!ok) std::printf("    %s: expected a refusal with \"%s\", got: %s\n", what, part, got.empty() ? "(solved)" : got.c_str()); return ok; };
  CHECK(refusedBy("touching the round hole", cutBy(V3(q(1), q(0), q(0)), q(5, 2), lo, hi), "does not cross the outline there", "touches a wall"));
  CHECK(refusedBy("in a flat wall", cutBy(V3(q(1), q(0), q(0)), q(6), lo, hi), "lies in a plane"));
  CHECK(refusedBy("in the wall of the slot", cutBy(V3(q(0), q(1), q(0)), q(7, 4), lo, hi), "lies in a plane", "touches a wall"));
  { MixedSolid r; const Solid b = detail::makeBlock(V3(q(6), q(4), q(-1)), V3(q(3), q(4), q(0)), V3(q(-4), q(3), q(0)), V3(q(0), q(0), q(5)));
    CHECK(refusedBy("an upright edge in a corner", boxBy(toMixed(b), Op::Union, r), "corner")); }
  { MixedSolid r; const double l[3] = {6, 1, 0.5}, h[3] = {8, 3, 1.5}; CHECK(refusedBy("a face in a flat wall", boxBy(boxD(l, h), Op::Union, r), "lies in a plane")); }
  // no prism: not taken (nothing is done). (The same prism twice, a solid that is not convex: testPrismSecondSpecial, testPrismNotConvex.)
  { MixedSolid r; const double l[3] = {0, 0, 0}, h[3] = {1, 1, 1}; CHECK(!prismBoolean(boxD(l, h), boxD(l, h), Op::Union, r)); }
  // the ways side by side, on the outline without its holes (its caps are star-shaped, which the way through boxes
  // needs) against two boxes: with simple numbers boolean() takes the generic engine (exact vertices, as before); with
  // a control point that is no simple number it takes the prism's own way, and without that the way through boxes.
  // All of them: the same volumes; the same number of faces as the generic engine
  { struct Bx { double lo[3], hi[3]; }; const Bx bxs[2] = {{{2.25, -1, 0.5}, {4.5, 6.5, 3}}, {{-1, 1, 0.75}, {3.5, 3, 1.5}}};
    const std::vector<Outline> rough = {Outline{line(0, 0, 6, 0), line(6, 0, 6, 4), spline(3, {{{6, 4}}, {{5.00000123, 7}}, {{3, 3.00000456}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 0)}};
    const MixedSolid plain = prismOf(write({loops[0]}, 0, 2)), plain2 = prismOf(write(rough, 0, 2));
    const FreeformBoolean own = prismBooleanWay(); int same = 0, same2 = 0; double worst = 0;
    for (const Bx& bx : bxs) for (Op op : {Op::Intersection, Op::Difference, Op::Union}) {
      const MixedSolid B = boxD(bx.lo, bx.hi);
      try {
        MixedSolid p; CHECK(prismBoolean(plain, B, op, p)); const unsigned long long before = g_engine.prism; const MixedSolid g = boolean(plain, B, op);
        CHECK(g_engine.prism == before && !hasBoxedVertices(g) && hasBoxedVertices(p));
        worst = std::max(worst, std::fabs(volume(p) - volume(g)) / volume(g)); if (std::fabs(volume(p) - volume(g)) <= 1e-9 * volume(g) && p.faces.size() == g.faces.size()) ++same;
        const MixedSolid p2 = boolean(plain2, B, op); CHECK(g_engine.prism == before + 1);
        prismBooleanWay() = nullptr; const MixedSolid b2 = boolean(plain2, B, op); prismBooleanWay() = own; CHECK(g_engine.prism == before + 1 && hasBoxedVertices(b2));
        worst = std::max(worst, std::fabs(volume(p2) - volume(b2)) / volume(b2)); if (std::fabs(volume(p2) - volume(b2)) <= 1e-9 * volume(b2) && p2.faces.size() <= b2.faces.size()) ++same2;  // (the boxes leave the caps cut along their fans)
      } catch (const BoolError& e) { prismBooleanWay() = own; std::printf("    refused: %s\n", e.what()); CHECK(false); }
    }
    CHECK(same == 6); CHECK(same2 == 6);
    std::printf("  the prism's own way against the generic engine: %d of 6 the same; against the way through boxes: %d of 6; worst difference %.1e\n", same, same2, worst); }
}

// a plate of 30 x 20 with up to six holes of all kinds, its thickness and its place in space
static void randomPlate(std::mt19937& rng, int it, std::vector<prismfile::Outline>& loops, double& z0, double& h, prismfile::Placing& P) {
  using namespace prismfile;
  auto pick = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); }; auto real = [&](double lo, double hi) { return lo + (hi - lo) * (double)(rng() % 100000) / 100000.0; };
  const double W = 30, D = 20, r = real(0.5, 3); bool free = false;
  if (it % 2 == 0) loops.push_back(roundedRect(0, 0, W, D, r));
  else { const double x1 = real(20, 28), y1 = D + real(-1.5, 3), x2 = real(12, 18), y2 = D + real(-1.5, 3), x3 = real(2, 10), y3 = D + real(-1.5, 3); loops.push_back(Outline{line(0, 0, W, 0), line(W, 0, W, D), spline(pick(2, 3), {{{W, D}}, {{x1, y1}}, {{x2, y2}}, {{x3, y3}}, {{0, D}}}), line(0, D, 0, 0)}); }
  for (int cx = 0; cx < 3; ++cx) for (int cy = 0; cy < 2; ++cy) {
    const double x = 10 * cx + 5 + real(-0.5, 0.5), y = 10 * cy + 5 + real(-0.5, 0.5); int kind = pick(0, 4); if (cx == 2 && cy == 1 && it % 2 == 0 && !free) kind = 3;  // (a plate without any free-form wall is not read this way)
    free = free || kind == 3;
    if (kind == 1) loops.push_back(circleLoop(x, y, real(0.3, 2.5)));
    else if (kind == 2) { const double rr = real(0.3, 1.2), l = real(0.5, 2); loops.push_back(slot(x - l, x + l, y, rr)); }
    else if (kind == 3) { std::vector<std::array<double, 2>> ring; const int n = pick(5, 8); const double a0 = real(0, 6); for (int i = 0; i < n; ++i) { const double a = a0 + 2 * PI * i / n, rr = real(1.2, 2.8); ring.push_back({{x + rr * std::cos(a), y + rr * std::sin(a)}}); } loops.push_back(closedCubic(ring)); }
    else if (kind == 4) loops.push_back(circleAsSpline(x, y, real(0.3, 2.5)));
  }
  z0 = real(-3, 3); h = real(0.5, 6); P = turned(it % 4);
}

static void testPrismOpsRandom() {
  std::printf("[Booleans of a prism with free-form walls: random plates, cuts and boxes along the world's axes, against the judge]\n");
  using namespace prismfile;
#ifdef GENERIC_FAST
  const int N = 6;
#else
  const int N = 24;
#endif
  std::mt19937 rng(20261207); auto real = [&](double lo, double hi) { return lo + (hi - lo) * (double)(rng() % 100000) / 100000.0; };
  int solved = 0, refused = 0, wrong = 0, unsound = 0, plates = 0; double worst = 0;
  for (int it = 0; it < N; ++it) {
    std::vector<Outline> loops; double z0, h; Placing P; randomPlate(rng, it, loops, z0, h, P);
    MixedSolid m; try { m = prismOf(write(loops, z0, z0 + h, P)); } catch (const BoolError& e) { std::printf("    plate %d: %s\n", it, e.what()); continue; }
    ++plates; const double V = volume(m); double lo[3], hi[3]; boundsOf(m, lo, hi);
    auto take = [&](const char* what, const MixedSolid& B, Op op, double want) {
      MixedSolid R;
      try { if (!prismBoolean(m, B, op, R)) { ++refused; std::printf("    plate %d, %s: not taken\n", it, what); return; } } catch (const BoolError& e) { ++refused; std::printf("    plate %d, %s: %s\n", it, what, e.what()); return; }
      const double v = R.faces.empty() ? 0.0 : volume(R), d = std::fabs(v - want) / V; worst = std::max(worst, d);
      if (std::getenv("GEONEL_VERBOSE")) std::printf("    plate %d, %s: off by %.2e\n", it, what, d);
      if (!(d < 1e-6)) { ++wrong; std::printf("    plate %d, %s: volume %.12g, the judge's %.12g\n", it, what, v, want); return; }
      if (!R.faces.empty() && !sound(R, analyze(R).S)) { ++unsound; std::printf("    plate %d, %s: not sound\n", it, what); return; }
      ++solved;
    };
    for (int ax = 0; ax < 3; ++ax) {
      double n[3] = {0, 0, 0}; n[ax] = 1; const double d = lo[ax] + real(0.15, 0.85) * (hi[ax] - lo[ax]); V3 nq(q(0), q(0), q(0)); nq[ax] = q(1);
      double c[3], reach; detail::reachOf(m, c, reach); const MixedSolid half = toMixed(detail::halfBlock(Plane{nq, Q::fromDouble(d)}, c, reach));
      const double j = prismjudge::common(loops, z0, z0 + h, {prismjudge::local(P, n, d)});
      take("the part below a plane", half, Op::Intersection, j); take("the part above a plane", half, Op::Difference, V - j);
    }
    double bl[3], bh[3]; for (int k = 0; k < 3; ++k) { const double a = real(-0.2, 0.6), b = a + real(0.25, 0.7); bl[k] = lo[k] + a * (hi[k] - lo[k]); bh[k] = lo[k] + b * (hi[k] - lo[k]); }
    const MixedSolid B = boxD(bl, bh); const double vB = volume(B), j = prismjudge::common(loops, z0, z0 + h, prismjudge::localBox(P, bl, bh));
    take("the common part with a box", B, Op::Intersection, j); take("without a box", B, Op::Difference, V - j); take("with a box", B, Op::Union, V + vB - j);
  }
  std::printf("  %d plates of %d read: %d Booleans solved with the judge's volume (worst %.1e of the plate), %d refused, %d wrong, %d not sound\n", plates, N, solved, worst, refused, wrong, unsound);
  CHECK(wrong == 0); CHECK(unsound == 0); CHECK(plates == N); CHECK(refused == 0); CHECK(solved == 9 * N);
}

// ---------------------------------------------------------------- second Booleans, and solids that are not convex
static std::vector<prismjudge::HP> hps(std::vector<prismjudge::HP> a, const std::vector<prismjudge::HP>& b) { a.insert(a.end(), b.begin(), b.end()); return a; }
static double boxCommon(const double l1[3], const double h1[3], const double l2[3], const double h2[3]) { double v = 1; for (int k = 0; k < 3; ++k) { const double d = std::min(h1[k], h2[k]) - std::max(l1[k], l2[k]); if (d <= 0) return 0; v *= d; } return v; }
static double volOf(const MixedSolid& s) { return s.faces.empty() ? 0.0 : volume(s); }

static void testPrismSecondKnown() {
  std::printf("[Second Booleans of a prism with free-form walls: known solutions]\n");
  using namespace prismfile;
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  const std::vector<Outline> loops = {roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), slot(-7, -2, 5, 1), closedCubic(ring)};
  const double aRight = 4 * 17 - 2 * (4 - PI);  // (right of x = 8: no hole, two rounded corners)
  const unsigned long long before = g_engine.prism, boxesBefore = g_engine.freeform; double worst = 0, V = 1;
  auto rel = [&](double got, double want) { const double d = std::fabs(got - want) / V; worst = std::max(worst, d); return d; };
  try {
    const MixedSolid m = prismOf(write(loops, 0, 3)); V = volume(m);
    // the right end, then across it at half its height, then one half along y = 1/2: every part known
    { const SolidSplit s = splitByPlane(m, Plane{V3(q(1), q(0), q(0)), q(8)}); CHECK(hasBoxedVertices(s.above) && s.above.prismForm);
      const SolidSplit t = splitByPlane(s.above, Plane{V3(q(0), q(0), q(1)), q(3, 2)});
      CHECK(rel(volume(t.below), 1.5 * aRight) < 1e-9); CHECK(rel(volume(t.above), 1.5 * aRight) < 1e-9); CHECK(sound(t.below, 1, 0)); CHECK(sound(t.above, 1, 0)); CHECK(t.below.faces.size() == 8 && t.above.faces.size() == 8);
      const SolidSplit u = splitByPlane(t.below, Plane{V3(q(0), q(1), q(0)), q(1, 2)});
      CHECK(rel(volume(u.below), 1.5 * (30 + PI)) < 1e-9); CHECK(rel(volume(u.above), 1.5 * (30 + PI)) < 1e-9); CHECK(sound(u.below, 1, 0)); CHECK(sound(u.above, 1, 0)); CHECK(u.below.faces.size() == 7 && u.above.faces.size() == 7);
      // the left part across the plate too: a plate with its three holes
      const SolidSplit w = splitByPlane(s.below, Plane{V3(q(0), q(0), q(1)), q(1)}); CHECK(rel(volume(w.below) + volume(w.above), volume(s.below)) < 1e-9); CHECK(rel(volume(w.above), 2 * volume(w.below)) < 1e-9); CHECK(sound(w.below, 1, 3)); CHECK(sound(w.above, 1, 3)); }
    // a groove round the right end (B1: open to three sides, no handle more) and a window through the plate there (B2:
    // through the lip below the groove and the lip above it - two handles more), in every order and at once
    { const double l1[3] = {8, -20, 1}, h1[3] = {20, 20, 2}, l2[3] = {9, -3, -1}, h2[3] = {11, 2, 5}; const MixedSolid B1 = boxD(l1, h1), B2 = boxD(l2, h2);
      const double v1 = aRight, v2 = 30, v12 = 10, vB1 = 480, vB2 = 60, b12 = 10;
      const MixedSolid D1 = boolean(m, B1, Op::Difference), I1 = boolean(m, B1, Op::Intersection), U1 = boolean(m, B1, Op::Union), D2 = boolean(m, B2, Op::Difference);
      const MixedSolid D12 = boolean(D1, B2, Op::Difference), D21 = boolean(D2, B1, Op::Difference);
      CHECK(rel(volume(D12), V - v1 - v2 + v12) < 1e-9); CHECK(rel(volume(D21), volume(D12)) < 1e-12); CHECK(D12.faces.size() == D21.faces.size()); CHECK(sound(D12, 1, 5)); CHECK(D12.prismForm && hasBoxedVertices(D12));
      const MixedSolid L = boolean(B1, B2, Op::Union); CHECK(!hasBoxedVertices(L) && near(volume(L), vB1 + vB2 - b12, 1e-12));  // (a slab and a column through it: not convex)
      const MixedSolid DL = boolean(m, L, Op::Difference); CHECK(rel(volume(DL), volume(D12)) < 1e-12); CHECK(DL.faces.size() == D12.faces.size()); CHECK(sound(DL, 1, 5));
      const MixedSolid I12 = boolean(I1, B2, Op::Intersection), IB = boolean(m, boolean(B1, B2, Op::Intersection), Op::Intersection);
      CHECK(rel(volume(I12), v12) < 1e-12); CHECK(rel(volume(IB), v12) < 1e-12); CHECK(I12.faces.size() == 6 && IB.faces.size() == 6); CHECK(sound(I12, 1, 0));
      const MixedSolid DI = boolean(D1, B2, Op::Intersection); CHECK(rel(volume(DI), v2 - v12) < 1e-12); CHECK(sound(DI, 2)); CHECK(DI.faces.size() == 12);  // (the window below the pocket and above it)
      const MixedSolid ID = boolean(I1, B2, Op::Difference); CHECK(rel(volume(ID), v1 - v12) < 1e-9); CHECK(sound(ID, 1, 1));
      const MixedSolid DU = boolean(D1, B2, Op::Union); CHECK(rel(volume(DU), V - v1 - v2 + v12 + vB2) < 1e-9); CHECK(sound(DU, 1));
      const MixedSolid UD = boolean(U1, B2, Op::Difference); CHECK(rel(volume(UD), (V - v2) + (vB1 - b12) - (v1 - v12)) < 1e-9); CHECK(sound(UD, 1));
      const MixedSolid UI = boolean(U1, B2, Op::Intersection); CHECK(rel(volume(UI), v2 + b12 - v12) < 1e-12); CHECK(sound(UI, 1, 0));
      // the two parts of the prism put together again: the prism itself, exact; the prism without a part of it; two parts' common part
      const MixedSolid back = boolean(D1, I1, Op::Union); CHECK(!hasBoxedVertices(back) && back.faces.size() == m.faces.size() && volume(back) == V);
      const MixedSolid mI = boolean(m, D1, Op::Difference); CHECK(rel(volume(mI), v1) < 1e-9); CHECK(mI.faces.size() == I1.faces.size());
      const MixedSolid DD = boolean(D1, D2, Op::Intersection); CHECK(rel(volume(DD), volume(D12)) < 1e-12); CHECK(DD.faces.size() == D12.faces.size());
      CHECK(boolean(D1, I1, Op::Intersection).faces.empty()); CHECK(boolean(I1, m, Op::Difference).faces.empty());
      // a third one: of the plate with its pocket and window, the part right of x = 7
      const double l3[3] = {7, -20, -1}, h3[3] = {20, 20, 5}; const MixedSolid T = boolean(D12, boxD(l3, h3), Op::Intersection); CHECK(rel(volume(T), 3 * (77 + 2 * PI) - v1 - v2 + v12) < 1e-9); CHECK(sound(T, 1, 2)); }
    // the same plate turned in space: two cuts by planes of the world's axes, two boxes - against the judge
    for (int place : {1, 3}) {
      const Placing P = turned(place); const MixedSolid t = prismOf(write(loops, -1, 0.5, P, 0.75)); const double Vt = volume(t); double lo[3], hi[3]; boundsOf(t, lo, hi);
      for (int ax = 0; ax < 3; ++ax) { const int bx = (ax + 1) % 3; double n1[3] = {0, 0, 0}, n2[3] = {0, 0, 0}; n1[ax] = 1; n2[bx] = 1; const double d1 = 0.5 * (lo[ax] + hi[ax]) + 0.0625; V3 q1(q(0), q(0), q(0)), q2(q(0), q(0), q(0)); q1[ax] = q(1); q2[bx] = q(1);
        const SolidSplit s = splitByPlane(t, Plane{q1, Q::fromDouble(d1)}); double plo[3], phi[3]; boundsOf(s.below, plo, phi); const double d2 = 0.5 * (plo[bx] + phi[bx]) - 0.03125;  // (the second cut through the middle of the first part)
        const SolidSplit s2 = splitByPlane(s.below, Plane{q2, Q::fromDouble(d2)});
        const double j1 = prismjudge::common(loops, -1, 0.5, {prismjudge::local(P, n1, d1)}), j12 = prismjudge::common(loops, -1, 0.5, {prismjudge::local(P, n1, d1), prismjudge::local(P, n2, d2)});
        CHECK(j12 > 0.02 * Vt && j1 - j12 > 0.02 * Vt); CHECK(rel(volume(s2.below), j12) < 1e-7); CHECK(rel(volume(s2.above), j1 - j12) < 1e-7); CHECK(sound(s2.below, analyze(s2.below).S)); CHECK(sound(s2.above, analyze(s2.above).S)); }
      double bl[3], bh[3], cl[3], ch[3]; for (int k = 0; k < 3; ++k) { bl[k] = lo[k] + 0.25 * (hi[k] - lo[k]); bh[k] = lo[k] + 0.75 * (hi[k] - lo[k]) + 0.125; cl[k] = lo[k] + 0.4375 * (hi[k] - lo[k]); ch[k] = hi[k] + 1; }
      const MixedSolid B = boxD(bl, bh), C = boxD(cl, ch); const std::vector<prismjudge::HP> hb = prismjudge::localBox(P, bl, bh), hc = prismjudge::localBox(P, cl, ch);
      const double jb = prismjudge::common(loops, -1, 0.5, hb), jc = prismjudge::common(loops, -1, 0.5, hc), jbc = prismjudge::common(loops, -1, 0.5, hps(hb, hc));
      const MixedSolid D = boolean(boolean(t, B, Op::Difference), C, Op::Difference), E = boolean(boolean(t, C, Op::Difference), B, Op::Difference), I = boolean(boolean(t, B, Op::Intersection), C, Op::Intersection), U = boolean(boolean(t, B, Op::Union), C, Op::Difference);
      CHECK(jbc > 0.005 * Vt); CHECK(rel(volume(D), Vt - jb - jc + jbc) < 1e-7); CHECK(rel(volume(E), volume(D)) < 1e-10); CHECK(rel(volume(I), jbc) < 1e-7); CHECK(rel(volume(U), (Vt - jc) + (volume(B) - boxCommon(bl, bh, cl, ch)) - (jb - jbc)) < 1e-7);
      CHECK(sound(D, analyze(D).S)); CHECK(sound(I, analyze(I).S)); CHECK(sound(U, analyze(U).S));
    }
  } catch (const BoolError& e) { std::printf("    refused: %s\n", e.what()); CHECK(false); }
  std::printf("  %llu Booleans went the prism's own way, %llu the way through boxes; the volumes against the known ones and the judge's: worst %.1e of the plate\n", (unsigned long long)(g_engine.prism - before), (unsigned long long)(g_engine.freeform - boxesBefore), worst);
  CHECK(g_engine.freeform == boxesBefore);  // (none by the way through boxes)
}

static void testPrismSecondSpecial() {
  std::printf("[Second Booleans of a prism with free-form walls: special positions]\n");
  using namespace prismfile;
  const std::vector<Outline> loops = {Outline{line(0, 0, 6, 0), line(6, 0, 6, 4), spline(3, {{{6, 4}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 0)}, circleLoop(2, 2, 0.5), slot(3.5, 4.5, 1.5, 0.25)};
  MixedSolid m; try { m = prismOf(write(loops, 0, 2)); } catch (const BoolError& e) { std::printf("    %s\n", e.what()); CHECK(false); return; }
  const double V = volume(m);
  auto half = [&](const V3& n, const Q& d) { double c[3], reach; detail::reachOf(m, c, reach); return toMixed(detail::halfBlock(Plane{n, d}, c, reach)); };
  auto by = [&](const MixedSolid& X, const MixedSolid& B, Op op, MixedSolid& r) { try { return prismBoolean(X, B, op, r) ? std::string() : std::string("not taken"); } catch (const BoolError& e) { return std::string(e.what()); } };
  auto judge = [&](const std::vector<prismjudge::HP>& t) { return prismjudge::common(loops, 0, 2, t); };
  auto hp = [](double nx, double ny, double nz, double d) { const double n[3] = {nx, ny, nz}; return prismjudge::local(Placing(), n, d); };
  const MixedSolid H = half(V3(q(1), q(0), q(0)), q(3));  // x <= 3: between the round hole and the slot
  MixedSolid A, r; CHECK(by(m, H, Op::Intersection, A).empty()); const double vA = volOf(A); CHECK(std::fabs(vA - judge({hp(1, 0, 0, 3)})) < 1e-8 * V); CHECK(A.prismForm != nullptr);
  // the same half-space again: the part itself, and nothing; the prism with itself; the part with the prism
  CHECK(by(A, H, Op::Intersection, r).empty() && r.faces.size() == A.faces.size() && volOf(r) == vA); CHECK(by(A, H, Op::Difference, r).empty() && r.faces.empty());
  CHECK(by(m, m, Op::Union, r).empty() && !hasBoxedVertices(r) && r.faces.size() == m.faces.size()); CHECK(by(m, m, Op::Difference, r).empty() && r.faces.empty());
  CHECK(by(A, m, Op::Intersection, r).empty() && r.faces.size() == A.faces.size() && volOf(r) == vA); CHECK(by(A, m, Op::Union, r).empty() && !hasBoxedVertices(r) && r.faces.size() == m.faces.size()); CHECK(by(A, m, Op::Difference, r).empty() && r.faces.empty());
  // a box flush with the cut face, from inside (a notch open to the cut) and from outside (a boss on the cut face)
  { const double l[3] = {2.75, 0.5, 0.5}, h[3] = {3, 1, 1.5}; const std::string w = by(A, boxD(l, h), Op::Difference, r); CHECK(w.empty()); if (!w.empty()) std::printf("    a notch flush with the cut: %s\n", w.c_str()); else { CHECK(std::fabs(volOf(r) - (vA - 0.125)) < 1e-9 * V); CHECK(sound(r, 1, 1)); } }
  { const double l[3] = {3, 0.25, 0.5}, h[3] = {4, 0.75, 1.5}; const std::string w = by(A, boxD(l, h), Op::Union, r); CHECK(w.empty()); if (!w.empty()) std::printf("    a boss on the cut face: %s\n", w.c_str()); else { CHECK(std::fabs(volOf(r) - (vA + 0.5)) < 1e-9 * V); CHECK(sound(r, 1, 1)); } }
  // a box flush with the cut face and with the top cap at once; a second cut in the top cap (all of the part, nothing)
  { const double l[3] = {2, 0.25, 1.5}, h[3] = {3, 1, 2}; const std::string w = by(A, boxD(l, h), Op::Difference, r); CHECK(w.empty()); if (!w.empty()) std::printf("    a notch in the corner of the cut and the cap: %s\n", w.c_str()); else { CHECK(std::fabs(volOf(r) - (vA - 0.375)) < 1e-9 * V); CHECK(sound(r, 1, 1)); } }
  { const MixedSolid T = half(V3(q(0), q(0), q(1)), q(2)); CHECK(by(A, T, Op::Intersection, r).empty() && std::fabs(volOf(r) - vA) < 1e-12 * V && r.faces.size() == A.faces.size()); CHECK(by(A, T, Op::Difference, r).empty() && r.faces.empty()); }
  // a box that reaches the prism but not the part: the part as it was (solved anew: the same faces)
  { const double l[3] = {4.9, 0.5, 0.5}, h[3] = {5.5, 1, 1.5}; const std::string w = by(A, boxD(l, h), Op::Difference, r); CHECK(w.empty()); if (w.empty()) { CHECK(std::fabs(volOf(r) - vA) < 1e-12 * V && r.faces.size() == A.faces.size()); CHECK(sound(r, 1, 1)); }
    CHECK(by(A, boxD(l, h), Op::Intersection, r).empty() && r.faces.empty()); }
  // five cuts one after the other, against the judge with five half-spaces
  { const double pl[5][4] = {{1, 0, 0, 5.25}, {-1, 0.125, 0, -0.75}, {0, 1, 0.25, 4.5}, {0.25, -1, 0, -0.375}, {0, 0.125, 1, 1.75}}; MixedSolid X = m; std::vector<prismjudge::HP> t; std::string w;
    for (int i = 0; i < 5 && w.empty(); ++i) { MixedSolid Y; w = by(X, half(V3(Q::fromDouble(pl[i][0]), Q::fromDouble(pl[i][1]), Q::fromDouble(pl[i][2])), Q::fromDouble(pl[i][3])), Op::Intersection, Y); X = Y; t.push_back(hp(pl[i][0], pl[i][1], pl[i][2], pl[i][3])); }
    CHECK(w.empty()); if (!w.empty()) std::printf("    five cuts: %s\n", w.c_str()); else { const double j = judge(t); CHECK(j > 0.2 * V && j < 0.8 * V); CHECK(std::fabs(volOf(X) - j) < 1e-7 * V); CHECK(sound(X, analyze(X).S)); } }
  // refused with its reason: a second cut that touches the round hole. Through boolean() the error names both ways
  { const std::string w = by(A, half(V3(q(1), q(0), q(0)), q(5, 2)), Op::Intersection, r); CHECK(w.find("prism: ") != std::string::npos && (w.find("does not cross the outline there") != std::string::npos || w.find("touches a wall") != std::string::npos));
    bool thrown = false; try { boolean(A, half(V3(q(1), q(0), q(0)), q(5, 2)), Op::Intersection); } catch (const BoolError& e) { thrown = e.stage == "unsupported" && std::string(e.what()).find("the prism's own way: ") != std::string::npos; if (!thrown) std::printf("    %s\n", e.what()); } CHECK(thrown); }
  // not taken: a result that is not what its form says any more; a prism along another direction.
  // (Two prisms along one axis, and results of two such prisms, are taken since 2026-12-07 - tests_patch_prismpair.inc:
  // here the same outline, higher, and the two cut alike.)
  { MixedSolid bad = A; bad.faces.pop_back(); const double l[3] = {1, 0.5, 0.5}, h[3] = {2, 1, 1.5}; CHECK(by(bad, boxD(l, h), Op::Difference, r) == "not taken");
    MixedSolid moved = A; moved.verts[0].p[0] += 0.5; CHECK(by(moved, boxD(l, h), Op::Difference, r) == "not taken"); MixedSolid turned = A; std::reverse(turned.faces[0].loops[0].begin(), turned.faces[0].loops[0].end()); CHECK(by(turned, boxD(l, h), Op::Difference, r) == "not taken"); CHECK(by(A, boxD(l, h), Op::Difference, r).empty());
    const MixedSolid m2 = prismOf(write(loops, 0, 2.5)); MixedSolid A2; CHECK(by(m2, H, Op::Intersection, A2).empty()); CHECK(by(m, m2, Op::Intersection, r).empty() && std::fabs(volOf(r) - V) < 1e-9 * V); CHECK(by(A, m2, Op::Intersection, r).empty() && std::fabs(volOf(r) - vA) < 1e-9 * V); CHECK(by(A, A2, Op::Union, r).empty() && std::fabs(volOf(r) - volOf(A2)) < 1e-9 * V && sound(r, analyze(r).S));
    const MixedSolid m3 = prismOf(write(loops, 0, 2, prismfile::turned(1))); CHECK(by(m, m3, Op::Intersection, r) == "not taken"); CHECK(by(A, m3, Op::Union, r) == "not taken"); }
}

static void testPrismNotConvex() {
  std::printf("[Booleans of a prism with free-form walls and solids with planar faces that are not convex]\n");
  using namespace prismfile;
  const std::vector<Outline> loops = {Outline{line(0, 0, 6, 0), line(6, 0, 6, 4), spline(3, {{{6, 4}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 0)}, circleLoop(2, 2, 0.5), slot(3.5, 4.5, 1.5, 0.25)};
  MixedSolid m; try { m = prismOf(write(loops, 0, 2)); } catch (const BoolError& e) { std::printf("    %s\n", e.what()); CHECK(false); return; }
  const double V = volume(m); double worst = 0;
  auto by = [&](const MixedSolid& X, const MixedSolid& B, Op op, MixedSolid& r) { try { return prismBoolean(X, B, op, r) ? std::string() : std::string("not taken"); } catch (const BoolError& e) { return std::string(e.what()); } };
  auto J = [&](const double l[3], const double h[3]) { return prismjudge::localBox(Placing(), l, h); };
  auto judge = [&](const std::vector<prismjudge::HP>& t) { return prismjudge::common(loops, 0, 2, t); };
  // every solid here: the union or the difference of two boxes (made by the kernel's exact Boolean), so the judge's
  // volume is that of the boxes: the common part with a union j1 + j2 - j12, with a difference j1 - j12
  auto all = [&](const char* what, const double l1[3], const double h1[3], const double l2[3], const double h2[3], Op how, bool expectConvex = false) {
    const MixedSolid B1 = boxD(l1, h1), B2 = boxD(l2, h2); MixedSolid T; try { T = boolean(B1, B2, how); } catch (const BoolError& e) { std::printf("    %s: the solid itself: %s\n", what, e.what()); CHECK(false); return; }
    prismbool_detail::Tool tl; CHECK(prismbool_detail::readTool(T, tl)); CHECK(tl.convex == expectConvex);
    const double j1 = judge(J(l1, h1)), j12 = judge(hps(J(l1, h1), J(l2, h2))), j = how == Op::Union ? j1 + judge(J(l2, h2)) - j12 : j1 - j12, vT = volume(T);
    CHECK(j > 0.004 * V && j < 0.996 * V);  // (the judge has something to say)
    MixedSolid I, D, U, R; const std::string w = by(m, T, Op::Intersection, I) + by(m, T, Op::Difference, D) + by(m, T, Op::Union, U) + by(T, m, Op::Difference, R);
    CHECK(w.empty()); if (!w.empty()) { std::printf("    %s: %s\n", what, w.c_str()); return; }
    const double d = std::max(std::max(std::fabs(volOf(I) - j), std::fabs(volOf(D) - (V - j))), std::max(std::fabs(volOf(U) - (V + vT - j)), std::fabs(volOf(R) - (vT - j)))) / V; worst = std::max(worst, d);
    CHECK(d < 1e-7); if (!(d < 1e-7)) std::printf("    %s: volumes %.12g %.12g %.12g %.12g, the judge's common part %.12g\n", what, volOf(I), volOf(D), volOf(U), volOf(R), j);
    CHECK(sound(I, analyze(I).S)); CHECK(sound(D, analyze(D).S)); CHECK(sound(U, analyze(U).S)); CHECK(R.faces.empty() || sound(R, analyze(R).S));
    // the same in two steps, where the solid is a union or a difference of boxes: the same volume
    MixedSolid X, Y; const std::string w2 = how == Op::Union ? by(m, B1, Op::Difference, X) + by(X, B2, Op::Difference, Y) : by(m, B1, Op::Intersection, X) + by(X, B2, Op::Difference, Y);
    CHECK(w2.empty()); if (w2.empty()) CHECK(std::fabs(volOf(Y) - (how == Op::Union ? volOf(D) : volOf(I))) < 1e-10 * V);
  };
  // an L along the walls (a step-shaped pocket), flush with the top cap
  { const double l1[3] = {1, 0.5, 1.25}, h1[3] = {5, 3.5, 2}, l2[3] = {1, 0.5, 0.25}, h2[3] = {2.25, 3.5, 2}; all("a step-shaped pocket", l1, h1, l2, h2, Op::Union); }
  // an L seen from above (its inner corner in the material), through the plate
  { const double l1[3] = {0.5, 0.25, -1}, h1[3] = {5.5, 1, 3}, l2[3] = {0.5, 0.25, -1}, h2[3] = {1.25, 3.75, 3}; all("an L through the plate", l1, h1, l2, h2, Op::Union); }
  // (the faces of these solids keep clear of the round hole's and the slot's tangents - x = 1.5, 2.5, 3.25, 4.75,
  // y = 1.25, 1.75, 2.5: a plane that touches a wall is refused, testPrismOpsSpecial)
  // a frame (a box without a box through it) around the round hole; a box with a blind pocket; a box with a cavity
  { const double l1[3] = {1, 1, 0.5}, h1[3] = {3, 3, 1.5}, l2[3] = {1.375, 1.375, -1}, h2[3] = {2.625, 2.625, 3}; all("a frame", l1, h1, l2, h2, Op::Difference); }
  { const double l1[3] = {0.5, 0.5, 0.5}, h1[3] = {5.5, 3.5, 2.5}, l2[3] = {1.375, 1, 1}, h2[3] = {4.875, 3, 4}; all("a box with a pocket", l1, h1, l2, h2, Op::Difference); }
  { const double l1[3] = {0.5, 0.5, -0.5}, h1[3] = {5.5, 3.5, 2.5}, l2[3] = {1.375, 1, 0.5}, h2[3] = {4.875, 3, 1.5}; all("a box with a cavity", l1, h1, l2, h2, Op::Difference); }
  // two boxes apart (two shells); a cross (a slab and a column through it)
  { const double l1[3] = {0.5, 0.5, 0.5}, h1[3] = {1.25, 3.5, 1.5}, l2[3] = {4.875, 0.25, -1}, h2[3] = {5.5, 3.75, 1}; all("two boxes apart", l1, h1, l2, h2, Op::Union); }
  { const double l1[3] = {-1, 1.875, 0.5}, h1[3] = {7, 2.375, 1.5}, l2[3] = {2.75, 0.5, -1}, h2[3] = {3.125, 3.5, 3}; all("a cross", l1, h1, l2, h2, Op::Union); }
  // (the union of two boxes that is a box: convex, the old way)
  { const double l1[3] = {1, 0.5, 0.5}, h1[3] = {3, 3.5, 1.5}, l2[3] = {3, 0.5, 0.5}, h2[3] = {5, 3.5, 1.5}; all("two boxes that are one", l1, h1, l2, h2, Op::Union, true); }
  // a solid that is not convex and then a box: the plate without the L, of that the part in the box and the part
  // outside it; the plate with the L, then without the box (a result that reaches beyond the prism, two solids)
  { const double l1[3] = {0.5, 0.25, -1}, h1[3] = {5.5, 1, 3}, l2[3] = {0.5, 0.25, -1}, h2[3] = {1.25, 3.75, 3}, l3[3] = {0.875, 0.625, 0.375}, h3[3] = {4.125, 3.25, 1.625};
    const MixedSolid L = boolean(boxD(l1, h1), boxD(l2, h2), Op::Union), B3 = boxD(l3, h3);
    double l13[3], h13[3]; for (int k = 0; k < 3; ++k) { l13[k] = std::max(l1[k], l3[k]); h13[k] = std::min(h1[k], h3[k]); }
    const double j1 = judge(J(l1, h1)), j2 = judge(J(l2, h2)), j12 = judge(hps(J(l1, h1), J(l2, h2))), j3 = judge(J(l3, h3)), j13 = judge(hps(J(l1, h1), J(l3, h3))), j23 = judge(hps(J(l2, h2), J(l3, h3))), j123 = judge(hps(hps(J(l1, h1), J(l2, h2)), J(l3, h3)));
    const double jL = j1 + j2 - j12, jL3 = j13 + j23 - j123, vL = volume(L), vL3 = boxCommon(l1, h1, l3, h3) + boxCommon(l2, h2, l3, h3) - boxCommon(l13, h13, l2, h2);
    MixedSolid D, DI, DD, U, UD; const std::string w = by(m, L, Op::Difference, D) + by(D, B3, Op::Intersection, DI) + by(D, B3, Op::Difference, DD) + by(m, L, Op::Union, U) + by(U, B3, Op::Difference, UD);
    CHECK(w.empty()); if (!w.empty()) std::printf("    an L, then a box: %s\n", w.c_str());
    else { const double d = std::max(std::max(std::fabs(volOf(DI) - (j3 - jL3)), std::fabs(volOf(DD) - (V - jL - j3 + jL3))), std::fabs(volOf(UD) - ((V - j3) + (vL - vL3) - (jL - jL3)))) / V; worst = std::max(worst, d);
      CHECK(jL3 > 0.004 * V && j3 - jL3 > 0.004 * V); CHECK(d < 1e-7); if (!(d < 1e-7)) std::printf("    an L, then a box: volumes %.12g %.12g %.12g, the judge's %.12g %.12g %.12g\n", volOf(DI), volOf(DD), volOf(UD), j3 - jL3, V - jL - j3 + jL3, (V - j3) + (vL - vL3) - (jL - jL3));
      CHECK(sound(DI, analyze(DI).S)); CHECK(sound(DD, analyze(DD).S)); CHECK(sound(UD, analyze(UD).S)); } }
  // refused: an L whose inner upright edge stands in a corner of the outline; an L with a face in a flat wall
  { const double l1[3] = {-1, -1, 0.5}, h1[3] = {6, 4, 1.5}, l2[3] = {6, -1, 0.5}, h2[3] = {8, 6, 1.5}; MixedSolid r; const std::string w = by(m, boolean(boxD(l1, h1), boxD(l2, h2), Op::Union), Op::Difference, r);
    CHECK(w.find("prism: ") != std::string::npos); if (w.find("prism: ") == std::string::npos) std::printf("    an L in a corner and a wall: expected a refusal, got: %s\n", w.empty() ? "(solved)" : w.c_str()); }
  std::printf("  the volumes against the judge's: worst %.1e of the plate\n", worst);
}

static void testPrismSecondRandom() {
  std::printf("[Second Booleans of a prism with free-form walls, and solids that are not convex: random plates against the judge]\n");
  using namespace prismfile;
#ifdef GENERIC_FAST
  const int N = 5;
#else
  const int N = 20;
#endif
  std::mt19937 rng(20261208); auto real = [&](double lo, double hi) { return lo + (hi - lo) * (double)(rng() % 100000) / 100000.0; };
  int solved = 0, refused = 0, wrong = 0, unsound = 0, plates = 0, orders = 0, notConvex = 0, nothing = 0; double worst = 0, worstOrder = 0;
  for (int it = 0; it < N; ++it) {
    std::vector<Outline> loops; double z0, h; Placing P; randomPlate(rng, it, loops, z0, h, P);
    MixedSolid m; try { m = prismOf(write(loops, z0, z0 + h, P)); } catch (const BoolError& e) { std::printf("    plate %d: %s\n", it, e.what()); continue; }
    ++plates; const double V = volume(m); double lo[3], hi[3]; boundsOf(m, lo, hi);
    auto judge = [&](const std::vector<prismjudge::HP>& t) { return prismjudge::common(loops, z0, z0 + h, t); };
    // one step: false when it was refused
    auto step = [&](const char* what, const MixedSolid& X, const MixedSolid& B, Op op, MixedSolid& R) {
      if (X.faces.empty() && op != Op::Union) { ++nothing; R = MixedSolid(); return true; }  // (the first box missed the plate: nothing, cut again, is nothing - no Boolean)
      try { if (!prismBoolean(X, B, op, R)) { ++refused; std::printf("    plate %d, %s: not taken (the first operand has %zu faces)\n", it, what, X.faces.size()); return false; } } catch (const BoolError& e) { ++refused; std::printf("    plate %d, %s: %s\n", it, what, e.what()); return false; }
      return true; };
    auto take = [&](const char* what, const MixedSolid& R, double want) {
      const double v = volOf(R), d = std::fabs(v - want) / V; worst = std::max(worst, d);
      if (std::getenv("GEONEL_VERBOSE")) std::printf("    plate %d, %s: off by %.2e\n", it, what, d);
      if (!(d < 1e-6)) { ++wrong; std::printf("    plate %d, %s: volume %.12g, the judge's %.12g\n", it, what, v, want); return; }
      if (!R.faces.empty() && !sound(R, analyze(R).S)) { ++unsound; std::printf("    plate %d, %s: not sound\n", it, what); return; }
      ++solved; };
    double l1[3], h1[3], l2[3], h2[3];
    for (int k = 0; k < 3; ++k) { const double a = real(-0.2, 0.5), b = a + real(0.3, 0.7); l1[k] = lo[k] + a * (hi[k] - lo[k]); h1[k] = lo[k] + b * (hi[k] - lo[k]); const double c = real(0.1, 0.6), d = c + real(0.25, 0.7); l2[k] = lo[k] + c * (hi[k] - lo[k]); h2[k] = lo[k] + d * (hi[k] - lo[k]); }
    const MixedSolid B1 = boxD(l1, h1), B2 = boxD(l2, h2); const std::vector<prismjudge::HP> t1 = prismjudge::localBox(P, l1, h1), t2 = prismjudge::localBox(P, l2, h2);
    const int ax = it % 3; double n[3] = {0, 0, 0}; n[ax] = 1; const double dd = lo[ax] + real(0.3, 0.7) * (hi[ax] - lo[ax]); V3 nq(q(0), q(0), q(0)); nq[ax] = q(1);
    double c[3], reach; detail::reachOf(m, c, reach); const MixedSolid H = toMixed(detail::halfBlock(Plane{nq, Q::fromDouble(dd)}, c, reach)); const prismjudge::HP th = prismjudge::local(P, n, dd);
    const double j1 = judge(t1), j2 = judge(t2), j12 = judge(hps(t1, t2)), jh = judge({th}), jh1 = judge(hps({th}, t1)), jh2 = judge(hps({th}, t2)), vB1 = volume(B1), b12 = boxCommon(l1, h1, l2, h2);
    MixedSolid D1, D2, I1, U1, Hp, R, R2;
    if (step("without the first box", m, B1, Op::Difference, D1) && step("then without the second", D1, B2, Op::Difference, R)) {
      take("without two boxes", R, V - j1 - j2 + j12);
      if (step("without the second box", m, B2, Op::Difference, D2) && step("then without the first", D2, B1, Op::Difference, R2)) { const double d = std::fabs(volOf(R) - volOf(R2)) / V; worstOrder = std::max(worstOrder, d); if (d < 1e-9 && R.faces.size() == R2.faces.size()) ++orders; else std::printf("    plate %d: the two orders differ: %.12g with %zu faces, %.12g with %zu\n", it, volOf(R), R.faces.size(), volOf(R2), R2.faces.size()); }
    }
    if (step("the common part with the first box", m, B1, Op::Intersection, I1) && step("then without the second", I1, B2, Op::Difference, R)) take("in the first box, not in the second", R, j1 - j12);
    if (step("below a plane", m, H, Op::Intersection, Hp)) { if (step("then in the first box", Hp, B1, Op::Intersection, R)) take("below a plane, in a box", R, jh1); if (step("then without the second box", Hp, B2, Op::Difference, R)) take("below a plane, without a box", R, jh - jh2); }
    if (step("with the first box", m, B1, Op::Union, U1) && step("then without the second", U1, B2, Op::Difference, R)) take("with a box, without another", R, (V - j2) + (vB1 - b12) - (j1 - j12));
    // the two boxes as one solid (their union, the first without the second), where that is not convex
    try {
      const MixedSolid L = boolean(B1, B2, Op::Union), N2 = boolean(B1, B2, Op::Difference); prismbool_detail::Tool tl, tn;
      if (prismbool_detail::readTool(L, tl) && !tl.convex) { ++notConvex; if (step("without the union of the boxes", m, L, Op::Difference, R)) take("without the union of the boxes", R, V - j1 - j2 + j12); if (step("in the union of the boxes", m, L, Op::Intersection, R)) take("in the union of the boxes", R, j1 + j2 - j12); }
      if (!N2.faces.empty() && prismbool_detail::readTool(N2, tn) && !tn.convex) { ++notConvex; if (step("in a box without a box", m, N2, Op::Intersection, R)) take("in a box without a box", R, j1 - j12); if (step("with a box without a box", m, N2, Op::Union, R)) take("with a box without a box", R, V + (vB1 - b12) - (j1 - j12)); }
    } catch (const BoolError& e) { std::printf("    plate %d: the boxes' own Boolean: %s\n", it, e.what()); }
  }
  std::printf("  %d plates of %d read: %d results with the judge's volume (worst %.1e of the plate), %d refused, %d wrong, %d not sound; the two orders the same: %d (worst %.1e); %d solids that are not convex; %d second steps on nothing\n", plates, N, solved, worst, refused, wrong, unsound, orders, worstOrder, notConvex, nothing);
  CHECK(wrong == 0); CHECK(unsound == 0); CHECK(plates == N); CHECK(refused == 0); CHECK(orders == plates); CHECK(solved >= 5 * N); CHECK(notConvex >= N);
}

// ---------------------------------------------------------------- STEP: stepped prisms, and prisms whose free-form walls are cut
// (step_trimmed.hpp: steppedPrismOfBrep.) The files are written by hand again: loops of walls, each from one level to
// another (the outline of a plate, a hole, a pocket, a boss), and the caps as the lists of the loops' ends that bound
// them. The judge: the sum over the loops of (area inside the loop as it was made) x (its height), with the sign of
// what the loop is - it shares nothing with the reader.
namespace prismfile {
struct SLoop { Outline o; int za = 0, zb = 1; };                                   // a loop of walls from level za to level zb
struct SCap { int z = 0; bool up = true; std::vector<std::pair<int, bool>> ends; };  // a cap at level z: (loop, its top end?), the outline first
static std::string writeStepped(const std::vector<SLoop>& loops, const std::vector<SCap>& caps, const std::vector<double>& z, const Placing& P = Placing(), double over = 0) {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('stepped.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n"; int next = 1; char buf[64];
  auto add = [&](const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; };
  auto num = [&](double v) { std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); s.insert(e, "."); } return s; };
  auto ref = [](int i) { return "#" + std::to_string(i); };
  auto pt = [&](double x, double y, double zz) { double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = P.s * (P.R[k][0] * x + P.R[k][1] * y + P.R[k][2] * zz) + P.t[k]; return add("CARTESIAN_POINT('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); };
  auto dr = [&](double x, double y, double zz) { const double l = std::sqrt(x * x + y * y + zz * zz); double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = (P.R[k][0] * x + P.R[k][1] * y + P.R[k][2] * zz) / l; return add("DIRECTION('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); };
  auto axis = [&](double x, double y, double zz, double ax, double ay, double az, double rx, double ry, double rz) { const int a = pt(x, y, zz), b = dr(ax, ay, az), c = dr(rx, ry, rz); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); };
  auto lineCurve = [&](double x0, double y0, double zz0, double dx, double dy, double dz) { const int a = pt(x0, y0, zz0), d = dr(dx, dy, dz); const int v = add("VECTOR(''," + ref(d) + ",1.)"); return add("LINE(''," + ref(a) + "," + ref(v) + ")"); };
  auto knotLists = [&](const std::vector<double>& k) { std::string mu, kn; size_t i = 0; while (i < k.size()) { size_t j = i; while (j < k.size() && k[j] == k[i]) ++j; mu += (mu.empty() ? "" : ",") + std::to_string(j - i); kn += (kn.empty() ? "" : ",") + num(k[i]); i = j; } return "(" + mu + "),(" + kn + ")"; };
  auto curveOf = [&](const OPiece& p, double zz) {
    if (p.kind == 0) return lineCurve(p.x0, p.y0, zz, p.x1 - p.x0, p.y1 - p.y0, 0);
    if (p.kind == 1) return add("CIRCLE(''," + ref(axis(p.cx, p.cy, zz, 0, 0, p.ccw ? 1 : -1, 1, 0, 0)) + "," + num(P.s * p.r) + ")");
    std::string pts, ws; for (size_t i = 0; i < p.cp.size(); ++i) { pts += (i ? "," : "") + ref(pt(p.cp[i][0], p.cp[i][1], zz)); if (!p.w.empty()) ws += (i ? "," : "") + num(p.w[i]); }
    if (p.w.empty()) return add("B_SPLINE_CURVE_WITH_KNOTS(''," + std::to_string(p.deg) + ",(" + pts + "),.UNSPECIFIED.,.F.,.F.," + knotLists(p.knots) + ",.UNSPECIFIED.)");
    return add("(BOUNDED_CURVE() B_SPLINE_CURVE(" + std::to_string(p.deg) + ",(" + pts + "),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(" + knotLists(p.knots) + ",.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((" + ws + ")) REPRESENTATION_ITEM(''))");
  };
  auto surfOf = [&](const OPiece& p, double zlo, double zhi) {
    if (p.kind == 0) return add("PLANE(''," + ref(axis(p.x0, p.y0, zlo, p.y1 - p.y0, -(p.x1 - p.x0), 0, 0, 0, 1)) + ")");
    if (p.kind == 1) return add("CYLINDRICAL_SURFACE(''," + ref(axis(p.cx, p.cy, zlo, 0, 0, 1, 1, 0, 0)) + "," + num(P.s * p.r) + ")");
    std::string cps, ws; for (size_t i = 0; i < p.cp.size(); ++i) { cps += std::string(i ? "," : "") + "(" + ref(pt(p.cp[i][0], p.cp[i][1], zlo - over)) + "," + ref(pt(p.cp[i][0], p.cp[i][1], zhi + over)) + ")"; if (!p.w.empty()) ws += std::string(i ? "," : "") + "(" + num(p.w[i]) + "," + num(p.w[i]) + ")"; }
    const std::string deg = std::to_string(p.deg) + ",1", kn = knotLists(p.knots), mu = kn.substr(0, kn.find("),(") + 1) + ",(2,2)," + kn.substr(kn.find("),(") + 2) + ",(0.,1.),.UNSPECIFIED.";
    if (p.w.empty()) return add("B_SPLINE_SURFACE_WITH_KNOTS(''," + deg + ",(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.," + mu + ")");
    return add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(" + deg + ",(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(" + mu + ") GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())");
  };
  auto oriented = [&](int e, bool fwd) { return add("ORIENTED_EDGE('',*,*," + ref(e) + (fwd ? ",.T.)" : ",.F.)")); };
  std::vector<int> faces; std::vector<std::vector<int>> eb(loops.size()), et(loops.size());
  for (size_t li = 0; li < loops.size(); ++li) {
    const Outline& L = loops[li].o; const size_t n = L.size(); const double z0 = z[(size_t)loops[li].za], z1 = z[(size_t)loops[li].zb]; std::vector<int> vb, vt, ev;
    for (size_t j = 0; j < n; ++j) {
      vb.push_back(add("VERTEX_POINT(''," + ref(pt(L[j].x0, L[j].y0, z0)) + ")")); vt.push_back(add("VERTEX_POINT(''," + ref(pt(L[j].x0, L[j].y0, z1)) + ")"));
      ev.push_back(add("EDGE_CURVE(''," + ref(vb[j]) + "," + ref(vt[j]) + "," + ref(lineCurve(L[j].x0, L[j].y0, z0, 0, 0, 1)) + ",.T.)"));
    }
    for (size_t j = 0; j < n; ++j) { const size_t k = (j + 1) % n;
      eb[li].push_back(add("EDGE_CURVE(''," + ref(vb[j]) + "," + ref(vb[k]) + "," + ref(curveOf(L[j], z0)) + ",.T.)")); et[li].push_back(add("EDGE_CURVE(''," + ref(vt[j]) + "," + ref(vt[k]) + "," + ref(curveOf(L[j], z1)) + ",.T.)"));
      const int a = oriented(eb[li][j], true), b = oriented(ev[k], true), c = oriented(et[li][j], false), d = oriented(ev[j], false);
      const int loop = add("EDGE_LOOP('',(" + ref(a) + "," + ref(b) + "," + ref(c) + "," + ref(d) + "))"), bound = add("FACE_OUTER_BOUND(''," + ref(loop) + ",.T.)");
      faces.push_back(add("ADVANCED_FACE('',(" + ref(bound) + ")," + ref(surfOf(L[j], z0, z1)) + ",.T.)"));
    }
  }
  for (const SCap& cp : caps) {
    std::string bounds;
    for (size_t q = 0; q < cp.ends.size(); ++q) {
      const std::vector<int>& es = cp.ends[q].second ? et[(size_t)cp.ends[q].first] : eb[(size_t)cp.ends[q].first]; std::string l;
      for (size_t j = 0; j < es.size(); ++j) l += (j ? "," : "") + ref(oriented(es[j], true));
      bounds += (q ? "," : "") + ref(add(std::string(q == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(add("EDGE_LOOP('',(" + l + "))")) + ",.T.)"));
    }
    faces.push_back(add("ADVANCED_FACE('',(" + bounds + ")," + ref(add("PLANE(''," + ref(axis(0, 0, z[(size_t)cp.z], 0, 0, cp.up ? 1 : -1, 1, 0, 0)) + ")")) + ",.T.)"));
  }
  std::string fl; for (size_t i = 0; i < faces.size(); ++i) fl += (i ? "," : "") + ref(faces[i]);
  add("MANIFOLD_SOLID_BREP('stepped'," + ref(add("CLOSED_SHELL('',(" + fl + "))")) + ")");
  return out + "ENDSEC;\nEND-ISO-10303-21;\n";
}
// a part of a spline between two of its parameters (the wall's surface and the edges' curves are the whole spline: the wall is cut)
static OPiece cutSpline(OPiece p, double ta, double tb) {
  auto at = [&](double t) { const int n = (int)p.cp.size(); int span; double B[8]; step_detail::Nurbs::basis(p.knots, p.deg, n, t, span, B); double h[3] = {0, 0, 0};
    for (int k = 0; k <= p.deg; ++k) { const size_t j = (size_t)(span - p.deg + k); const double w = p.w.empty() ? 1 : p.w[j]; h[0] += B[k] * w * p.cp[j][0]; h[1] += B[k] * w * p.cp[j][1]; h[2] += B[k] * w; } return std::array<double, 2>{{h[0] / h[2], h[1] / h[2]}}; };
  p.cut = true; p.ta = ta; p.tb = tb; const auto a = at(ta), b = at(tb); p.x0 = a[0]; p.y0 = a[1]; p.x1 = b[0]; p.y1 = b[1]; return p;
}
// A plate between levels 0 and 3 of z (five levels: the bottom, the ceiling of pockets cut from below, the floor of
// pockets cut from above, the top, the top of the bosses) with what stands in or on it; the judge's volume.
struct Feature { int kind = 0; Outline a, b; };  // 1 a hole through; 2 a pocket from above; 3 a pocket from below; 4 a boss; 5 a boss with a hole b through it and the plate; 6 a pocket from above (a) over one from below (b); 7 a counterbore: a from above, the hole b inside it through the rest
struct Stepped { std::vector<SLoop> loops; std::vector<SCap> caps; double volume = 0; long long genus = 0; };
static Stepped plateWith(const Outline& outline, const std::vector<Feature>& fs, const std::vector<double>& z) {
  Stepped S; SCap bottom, top; bottom.z = 0; bottom.up = false; top.z = 3; top.up = true;
  auto loop = [&](const Outline& o, int za, int zb, double sign) { S.loops.push_back(SLoop{o, za, zb}); S.volume += sign * area(o) * (z[(size_t)zb] - z[(size_t)za]); return (int)S.loops.size() - 1; };
  auto cap = [&](int zz, bool up, std::vector<std::pair<int, bool>> ends) { SCap c; c.z = zz; c.up = up; c.ends = std::move(ends); S.caps.push_back(std::move(c)); };
  const int O = loop(outline, 0, 3, 1); bottom.ends.push_back({O, false}); top.ends.push_back({O, true});
  for (const Feature& f : fs) {
    if (f.kind == 1) { const int h = loop(f.a, 0, 3, -1); bottom.ends.push_back({h, false}); top.ends.push_back({h, true}); ++S.genus; }
    if (f.kind == 2) { const int h = loop(f.a, 2, 3, -1); top.ends.push_back({h, true}); cap(2, true, {{h, false}}); }
    if (f.kind == 3) { const int h = loop(f.a, 0, 1, -1); bottom.ends.push_back({h, false}); cap(1, false, {{h, true}}); }
    if (f.kind == 4) { const int h = loop(f.a, 3, 4, 1); top.ends.push_back({h, false}); cap(4, true, {{h, true}}); }
    if (f.kind == 5) { const int h = loop(f.a, 3, 4, 1), g = loop(f.b, 0, 4, -1); top.ends.push_back({h, false}); bottom.ends.push_back({g, false}); cap(4, true, {{h, true}, {g, true}}); ++S.genus; }
    if (f.kind == 6) { const int h = loop(f.a, 2, 3, -1), g = loop(f.b, 0, 1, -1); top.ends.push_back({h, true}); cap(2, true, {{h, false}}); bottom.ends.push_back({g, false}); cap(1, false, {{g, true}}); }
    if (f.kind == 7) { const int h = loop(f.a, 2, 3, -1), g = loop(f.b, 0, 2, -1); top.ends.push_back({h, true}); bottom.ends.push_back({g, false}); cap(2, true, {{h, false}, {g, true}}); ++S.genus; }
  }
  S.caps.push_back(bottom); S.caps.push_back(top); return S;
}
}  // namespace prismfile

// reads the one solid of the text as a stepped prism (not by the reader of two caps); -1: refused
static double steppedVolume(const std::string& txt, double tol, std::string& why, long long* genus = nullptr, MixedSolid* keep = nullptr) {
  const std::vector<LooseBrep> bs = readStep(txt); if (bs.size() != 1) { why = "not one solid in the file"; return -1; }
  MixedSolid m; if (!steppedPrismSolidOfBrep(bs[0], tol, m, why)) return -1;
  const MTopo t = analyze(m); if (!t.closed || !t.manifold || t.S != 1) { why = "read, but not one closed solid"; return -2; }
  if (genus) *genus = t.genus; if (keep) *keep = m; return volume(m);
}

static void testSteppedKnown() {
  std::printf("[STEP: stepped prisms and cut free-form walls, face by face - known solutions]\n");
  using namespace prismfile;
  // ---- the part of a curve between two parameters is the curve there (exactly)
  { const std::vector<V3> pts = {v3(q(0), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(5), q(-1), q(1)), v3(q(7), q(4), q(0)), v3(q(9), q(0), q(2)), v3(q(12), q(1), q(0)), v3(q(13), q(5), q(1))};
    const std::vector<Q> kn = {q(0), q(0), q(0), q(0), q(1), q(2), q(2), q(4), q(4), q(4), q(4)}, w = {q(1), q(2), q(1), q(1, 2), q(3), q(1), q(2)};
    int same = 0, all = 0;
    for (const NurbsCurve& c : {NurbsCurve::make(3, kn, pts), NurbsCurve::make(3, kn, pts, w)})
      for (const auto& ab : std::vector<std::pair<Q, Q>>{{q(1, 3), q(7, 2)}, {q(0), q(5, 2)}, {q(1), q(4)}, {q(2), q(3)}, {q(1, 7), q(2, 7)}, {q(0), q(4)}}) {
        const NurbsCurve s = steptrim_detail::subCurve(c, ab.first, ab.second); CHECK(s.uMin() == ab.first && s.uMax() == ab.second);
        for (int i = 0; i <= 8; ++i) { const Q t = ab.first + (ab.second - ab.first) * q(i, 8); ++all; if (isZero(s.eval(t) - c.eval(t))) ++same; }
      }
    CHECK(same == all); bool threw = false; try { steptrim_detail::subCurve(NurbsCurve::make(3, kn, pts), q(3), q(3)); } catch (const BoolError&) { threw = true; } CHECK(threw);
    std::printf("  parts of curves: %d of %d points are the curve's own\n", same, all); }
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  auto moved = [](std::vector<std::array<double, 2>> r, double s, double dx, double dy) { for (auto& p : r) p = {{p[0] * s + dx, p[1] * s + dy}}; return r; };
  const std::vector<double> z = {0, 0.75, 1.5, 3, 5};
  int n = 0; double worst = 0;
  auto known = [&](const char* what, const std::string& txt, double tol, double want, long long genus, bool viaAll, double eps = 1e-9) {
    std::string why; long long g = -1; MixedSolid m; const double v = steppedVolume(txt, tol, why, &g, &m);
    CHECK(v > 0); if (!(v > 0)) { std::printf("    %s: %s\n", what, why.c_str()); return; }
    const double dd = std::fabs(v - want) / want; if (eps <= 1e-9) worst = std::max(worst, dd); ++n; CHECK(dd < eps); CHECK(g == genus); CHECK(sound(m, 1, genus)); CHECK(!m.freeform);
    if (!(dd < eps) || g != genus) std::printf("    %s: read %.12f, known %.12f; genus %lld, known %lld\n", what, v, want, g, genus);
    if (viaAll) { try { const std::vector<MixedSolid> vs = solidsOfStep(txt, tol); CHECK(vs.size() == 1); if (vs.size() == 1) CHECK(near(volume(vs[0]), want, 1e-9)); } catch (const BoolError& e) { std::printf("    %s, solidsOfStep: %s\n", what, e.what()); CHECK(false); } }
  };
  // ---- a rounded plate: a hole through, pockets from above and below, a boss, a boss with a hole through, a counterbore; free-form shapes among them
  { const Outline plate = roundedRect(-20, -12, 20, 12, 2);
    const std::vector<Feature> fs = {{1, circleLoop(-15, -7, 2), {}}, {2, slot(-9, -5, -7, 1.5), {}}, {3, closedCubic(moved(ring, 0.8, -2, -9)), {}}, {4, roundedRect(5, -10, 11, -5, 1), {}},
                                     {5, closedCubic(moved(ring, 1.4, -15, 1)), circleLoop(-13, 4, 1)}, {6, circleLoop(-3, 6, 3), circleAsSpline(-3, 6, 1.5)}, {7, circleLoop(7, 5, 3), closedCubic(moved(ring, 0.4, 6, 4))}, {4, closedCubic(moved(ring, 0.7, 14, -3)), {}}};
    const Stepped S = plateWith(plate, fs, z);
    for (int place = 0; place < 4; ++place) known("a plate with holes, pockets, bosses and a counterbore", writeStepped(S.loops, S.caps, z, turned(place), place == 1 ? 0.5 : 0), 1e-6, S.volume, S.genus, place == 1);
    // in metres, read at 1e-5 (the corpus). The numbers of such a file are no simple fractions: the reader takes the
    // simplest ones within a part of the tolerance, and its solid is the file's only as near as that (measured: 8e-9)
    known("... in metres", writeStepped(S.loops, S.caps, z, turned(1, 1e-3)), 1e-5, 1e-9 * S.volume, S.genus, false, 1e-6); }
  // ---- a gear with a hub: a free-form disc between two levels, a round hub through it (two walls of the hub, below and above the disc)
  { const Outline disc = closedCubic(moved(ring, 3, 0, 0)); const double r = 1.25, cx = 3, cy = 3;
    const std::vector<SLoop> loops = {{circleLoop(cx, cy, r), 0, 1}, {disc, 1, 2}, {circleLoop(cx, cy, r), 2, 3}};
    const std::vector<SCap> caps = {{0, false, {{0, false}}}, {1, false, {{1, false}, {0, true}}}, {2, true, {{1, true}, {2, false}}}, {3, true, {{2, true}}}};
    const std::vector<double> zz = {-3, -0.5, 0.5, 3};
    for (int place : {0, 2}) known("a gear with a hub", writeStepped(loops, caps, zz, turned(place)), 1e-6, PI * r * r * 5 + area(disc) * 1, 0, place == 2); }
  // ---- a mushroom: a free-form cap that overhangs its round stem; and a table with a hole through its top and its one leg
  { const Outline top = closedCubic(moved(ring, 2, 0, 0));
    const std::vector<SLoop> loops = {{circleLoop(3, 3, 1), 0, 1}, {top, 1, 2}};
    const std::vector<SCap> caps = {{0, false, {{0, false}}}, {1, false, {{1, false}, {0, true}}}, {2, true, {{1, true}}}};
    known("a mushroom", writeStepped(loops, caps, {0, 2, 3}, turned(3)), 1e-6, PI * 2 + area(top), 0, true);
    const std::vector<SLoop> l2 = {{circleLoop(3, 3, 1), 0, 1}, {top, 1, 2}, {circleAsSpline(3, 3, 0.5), 0, 2}};
    const std::vector<SCap> c2 = {{0, false, {{0, false}, {2, false}}}, {1, false, {{1, false}, {0, true}}}, {2, true, {{1, true}, {2, true}}}};
    known("a mushroom with a hole through", writeStepped(l2, c2, {0, 2, 3}, turned(1), 0.25), 1e-6, PI * 2 + area(top) - PI * 0.25 * 3, 1, false); }
  // ---- two caps, but a free-form wall that is cut: the face is the part of its surface between two parameters
  // (prismSolidOfBrep: the reader of whole walls refuses, the stepped one reads). One end at a knot, one between knots; and a closed curve of which two faces take a half each.
  { const OPiece whole = spline(3, {{{8, 4}}, {{6, 9}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}, {{-2, 2}}});
    const OPiece part = cutSpline(whole, 1, 3.25);
    const Outline o = {line(part.x1, part.y1, 0, 0), line(0, 0, 7, 0), line(7, 0, part.x0, part.y0), part};
    for (int place : {0, 1}) {
      const std::string txt = write({o, circleLoop(4, 2, 1)}, 0, 2, turned(place), place ? 0.5 : 0); const double want = 2 * area(std::vector<Outline>{o, circleLoop(4, 2, 1)});
      known("a cut free-form wall", txt, 1e-6, want, 1, false);
      const std::vector<LooseBrep> bs = readStep(txt); MixedSolid m; std::string why; CHECK(bs.size() == 1);
      if (bs.size() == 1) { const bool ok = prismSolidOfBrep(bs[0], 1e-6, m, why); CHECK(ok); if (ok) CHECK(near(volume(m), want, 1e-9)); else std::printf("    a cut free-form wall, prismSolidOfBrep: %s\n", why.c_str()); }
    }
    const OPiece ringCurve = closedCubic(moved(ring, 2, 0, 0))[0]; const double tEnd = ringCurve.knots.back();
    const Outline halves = {cutSpline(ringCurve, 0, 1.5), cutSpline(ringCurve, 1.5, tEnd)};
    known("a closed free-form wall in two faces", write({roundedRect(-12, -8, 16, 16, 2), halves}, 0, 2, turned(3)), 1e-6, 2 * (28 * 24 - (4 - PI) * 4 - 4 * area(closedCubic(ring))), 1, false); }
  // ---- the two readers on the same files of two caps: the same solids
  { struct Case { std::vector<Outline> loops; double z0, z1, over; int place; };
    const std::vector<Case> cs = {{{roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), slot(-7, -2, 5, 1), closedCubic(ring)}, -1, 0.5, 0.75, 1}, {{closedCubic(moved(ring, 3, 0, 0)), circleAsSpline(3, 3, 1.25)}, 2, 7, 0.5, 3},
                                  {{Outline{line(0, 0, 6, 0), line(6, 0, 6, 4), spline(3, {{{6, 4}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 0)}, closedCubic(moved(ring, 0.4, 2, 1))}, 0, 2, 0, 0}};
    int agree = 0;
    for (const Case& cse : cs) { const std::string txt = write(cse.loops, cse.z0, cse.z1, turned(cse.place), cse.over); std::string w1, w2; long long g1 = -1, g2 = -2; const double v1 = prismVolume(txt, 1e-6, w1, &g1), v2 = steppedVolume(txt, 1e-6, w2, &g2);
      const bool ok = v1 > 0 && v2 > 0 && std::fabs(v1 - v2) < 1e-11 * v1 && g1 == g2; CHECK(ok); if (ok) ++agree; else std::printf("    the two readers: %.12f (%s) against %.12f (%s)\n", v1, w1.c_str(), v2, w2.c_str()); }
    std::printf("  %d files of two caps: the stepped reader gives the solid of the reader of whole prisms\n", agree); }
  // ---- thin plates: a plate five tolerances thick is a prism; three tolerances: its caps are one plane to the reader
  { const std::vector<Outline> loops = {roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), closedCubic(ring)}; const double tol = 1e-5;
    // (turned, the heights of the caps are no simple fractions and the reader's are the simplest within a part of the
    // tolerance: the thickness is the file's as near as that - measured 4e-8 of it. Not turned: exactly.)
    std::string why; const double v0 = prismVolume(write(loops, 0, 5 * tol), tol, why); CHECK(v0 > 0 && std::fabs(v0 - 5 * tol * area(loops)) < 1e-9 * v0);
    const double v = prismVolume(write(loops, 0, 5 * tol, turned(1)), tol, why); CHECK(v > 0 && std::fabs(v - 5 * tol * area(loops)) < 1e-6 * v); if (!(v > 0)) std::printf("    a plate five tolerances thick: %s\n", why.c_str());
    CHECK(prismVolume(write(loops, 0, 3 * tol, turned(1)), tol, why) == -1); CHECK(steppedVolume(write(loops, 0, 3 * tol, turned(1)), tol, why) == -1);
    const double v2 = steppedVolume(write(loops, 0, 5 * tol, turned(1)), tol, why); CHECK(v2 > 0 && std::fabs(v2 - v) < 1e-6 * v); const double v3 = steppedVolume(write(loops, 0, 5 * tol), tol, why); CHECK(v3 > 0 && std::fabs(v3 - v0) < 1e-11 * v0);
    std::printf("  a plate five tolerances thick: the two readers %.3e apart (turned), %.3e (not turned)\n", std::fabs(v2 - v) / v, std::fabs(v3 - v0) / v0); }
  // ---- what is read goes through the Booleans with a box (a solid that is read and cannot be worked on is no use):
  // a prism with a cut wall as it lies and turned (walls longer than the plate), and a mushroom. The judge: the common
  // part and the rest are the solid; the union is the box and the rest
  { const OPiece whole = spline(3, {{{8, 4}}, {{6, 9}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}, {{-2, 2}}}); const OPiece part = cutSpline(whole, 1, 3.25);
    const Outline o = {line(part.x1, part.y1, 0, 0), line(0, 0, 7, 0), line(7, 0, part.x0, part.y0), part}, top = closedCubic(moved(ring, 2, 0, 0));
    const std::vector<SLoop> loops = {{circleLoop(3, 3, 1), 0, 1}, {top, 1, 2}}; const std::vector<SCap> caps = {{0, false, {{0, false}}}, {1, false, {{1, false}, {0, true}}}, {2, true, {{1, true}}}};
    const std::vector<std::string> files = {write({o, circleLoop(4, 2, 1)}, 0, 2, turned(0), 0.5), write({o, circleLoop(4, 2, 1)}, 0, 2, turned(1), 0.5), writeStepped(loops, caps, {0, 2, 3})};
    const MixedSolid B = boxQ(q(1), q(-1), q(1, 2), q(12), q(20), q(30)); const double vB = volume(B); int solved = 0; double worstOp = 0;
    for (const std::string& txt : files) { std::string why; MixedSolid m; const double v = steppedVolume(txt, 1e-6, why, nullptr, &m); CHECK(v > 0); if (!(v > 0)) continue;
      try { const MixedSolid I = boolean(m, B, Op::Intersection), Df = boolean(m, B, Op::Difference), U = boolean(m, B, Op::Union); const double vi = volume(I), vd = volume(Df), vu = volume(U);
        CHECK(analyze(I).closed && analyze(Df).closed && analyze(U).closed); CHECK(vi > 0.1 * v && vd > 0.1 * v);
        const double e1 = std::fabs(vi + vd - v) / v, e2 = std::fabs(vu - vB - vd) / vu; worstOp = std::max(worstOp, std::max(e1, e2)); CHECK(e1 < 1e-7 && e2 < 1e-7); if (e1 < 1e-7 && e2 < 1e-7) solved += 3; }
      catch (const BoolError& e) { std::printf("    a Boolean of a solid read: %s\n", e.what()); CHECK(false); } }
    std::printf("  %d Booleans of the solids read with a box: common + rest = solid, union = box + rest (worst %.1e)\n", solved, worstOp); }
  std::printf("  %d stepped prisms and cut walls read with the known volume (worst %.1e relative)\n", n, worst);
}

static void testSteppedRefusals() {
  std::printf("[STEP: stepped prisms - what is none is refused, and what is nearly none]\n");
  using namespace prismfile;
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  auto moved = [](std::vector<std::array<double, 2>> r, double s, double dx, double dy) { for (auto& p : r) p = {{p[0] * s + dx, p[1] * s + dy}}; return r; };
  const std::vector<double> z = {0, 0.75, 1.5, 3, 5}; const double tol = 1e-6; const Outline plate = roundedRect(-20, -12, 20, 12, 2);
  const std::vector<Feature> fs = {{1, circleLoop(-15, -7, 2), {}}, {2, slot(-9, -5, -7, 1.5), {}}, {4, roundedRect(5, -10, 11, -5, 1), {}}, {5, closedCubic(moved(ring, 1.4, -15, 1)), circleLoop(-13, 4, 1)}, {4, circleLoop(14, 6, 2), {}}};
  const Stepped S = plateWith(plate, fs, z);
  const std::vector<LooseBrep> bs = readStep(writeStepped(S.loops, S.caps, z)); CHECK(bs.size() == 1); if (bs.size() != 1) return;
  auto tryIt = [&](const LooseBrep& b, std::string& why) { MixedSolid m; if (!prismSolidOfBrep(b, tol, m, why)) return -1.0; const MTopo t = analyze(m); return t.closed && t.manifold ? volume(m) : -2.0; };
  { std::string why; const double v = tryIt(bs[0], why); CHECK(near(v, S.volume, 1e-9)); if (!(v > 0)) std::printf("    the plate itself: %s\n", why.c_str()); }
  int refused = 0;
  auto refusedWith = [&](const char* what, const LooseBrep& b, const char* reason) {
    std::string why; const double v = tryIt(b, why); const bool ok = v == -1.0 && why.find(reason) != std::string::npos; CHECK(ok); if (ok) ++refused; else std::printf("    %s: volume %.9f, reason \"%s\"\n", what, v, why.c_str());
  };
  auto refusedFile = [&](const char* what, const std::string& txt, const char* reason) { const std::vector<LooseBrep> b = readStep(txt); CHECK(b.size() == 1); if (b.size() == 1) refusedWith(what, b[0], reason); };
  auto vertexAt = [&](const LooseBrep& b, double zz) { for (size_t v = 0; v < b.verts.size(); ++v) if (std::fabs(b.verts[v][2] - zz) < 1e-9) return v; return (size_t)0; };
  // a corner of a boss's top three tolerances higher: at no level. A third of a tolerance: read, the volume as it was
  { LooseBrep b = bs[0]; b.verts[vertexAt(b, 5)][2] += 3 * tol; refusedWith("a corner above its level", b, "a corner at no level"); }
  { LooseBrep b = bs[0]; b.verts[vertexAt(b, 5)][2] += tol / 3; std::string why; const double v = tryIt(b, why); CHECK(v > 0 && near(v, S.volume, 1e-6)); }
  // a corner of the pocket's floor moved sideways by three tolerances (its wall leans, its floor's edge leaves its wall)
  { LooseBrep b = bs[0]; b.verts[vertexAt(b, 1.5)][0] += 3 * tol; refusedWith("a corner beside its wall", b, ""); }
  // two levels three tolerances apart (the pocket's floor that near the top of the plate)
  { std::vector<double> z2 = z; z2[2] = z2[3] - 3 * tol; const Stepped T = plateWith(plate, fs, z2); refusedFile("two levels three tolerances apart", writeStepped(T.loops, T.caps, z2), "nearer than four times the tolerance"); }
  // a round wall of another radius; edges under free-form walls that are straight lines in the file (the net of the areas)
  { LooseBrep b = bs[0]; bool did = false; for (LooseSurface& s : b.surfs) if (s.kind == 1 && !did) { s.r *= 1.001; did = true; } CHECK(did); refusedWith("a cylinder of another radius", b, "not on the wall's cylinder"); }
  { LooseBrep b = bs[0]; int did = 0; for (LooseEdge& e : b.edges) if (e.curve >= 0 && b.curves[(size_t)e.curve].kind == 2) { e.curve = -2; ++did; } CHECK(did == 2); refusedWith("edges that do not follow their wall", b, "does not have the area inside the file's edges"); }
  // a wall missing; a cap missing; a cap twice
  { LooseBrep b = bs[0]; for (size_t f = 0; f < b.faces.size(); ++f) if (b.surfs[(size_t)b.faces[f].surf].kind == 1) { b.faces.erase(b.faces.begin() + (long long)f); break; } refusedWith("a wall missing", b, "not shared by two faces"); }
  { LooseBrep b = bs[0]; for (size_t f = 0; f < b.faces.size(); ++f) { const LooseSurface& s = b.surfs[(size_t)b.faces[f].surf]; if (s.kind == 0 && std::fabs(s.a[2]) > 0.5 && std::fabs(s.o[2] - 5) < 1e-9) { b.faces.erase(b.faces.begin() + (long long)f); break; } } refusedWith("a cap missing", b, "not shared by two faces"); }
  // the tops of two bosses as one face (two outlines, no hole); the floor of the pocket listed as a hole of the bottom cap
  { Stepped T = S; int first = -1; for (size_t i = 0; i < T.caps.size(); ++i) if (T.caps[i].z == 4 && T.caps[i].ends.size() == 1) { if (first < 0) first = (int)i; else { T.caps[(size_t)first].ends.push_back(T.caps[i].ends[0]); T.caps.erase(T.caps.begin() + (long long)i); break; } }
    refusedFile("two tops as one face", writeStepped(T.loops, T.caps, z), "runs like its outline"); }
  { Stepped T = S; for (size_t i = 0; i < T.caps.size(); ++i) if (T.caps[i].z == 2) { T.caps.back().ends.push_back(T.caps[i].ends[0]); T.caps.erase(T.caps.begin() + (long long)i); break; }
    refusedFile("a pocket's floor in the top cap", writeStepped(T.loops, T.caps, z), "a corner at no level"); }
  // a boss that stands across the outline of the plate, across a hole, on a pocket's rim (touching), half a tolerance from a hole; a pocket from above into one from below (the levels cross)
  { auto with = [&](Feature f) { std::vector<Feature> g = fs; g.push_back(std::move(f)); return plateWith(plate, g, z); };
    auto file = [&](const Stepped& T) { return writeStepped(T.loops, T.caps, z, turned(1)); };
    refusedFile("a boss across the outline", file(with({4, circleLoop(19.5, 0, 2), {}})), "touch or cross");
    refusedFile("a boss across a hole", file(with({4, circleLoop(-15, -5, 1.5), {}})), "touch or cross");
    refusedFile("a boss that touches a hole", file(with({4, circleLoop(-15, -3, 2), {}})), "touch");
    refusedFile("a boss half a tolerance from a hole", file(with({4, circleLoop(-15, -3 + tol / 2, 2), {}})), "touch");
    refusedFile("a hole outside the plate", file(with({1, circleLoop(40, 0, 2), {}})), "");
    refusedFile("a pocket inside a hole", file(with({2, circleLoop(-15, -7, 0.5), {}})), "");
    { const Stepped T = with({4, circleLoop(-15, -3 + 1e-3, 2), {}}); std::string why; const double v = steppedVolume(file(T), tol, why); CHECK(v > 0 && near(v, T.volume, 1e-9)); if (!(v > 0)) std::printf("    a boss 0.001 from a hole: %s\n", why.c_str()); } }
  // a cut free-form wall whose corner is not on its curve (three tolerances beside it); two cut free-form walls that meet in a corner
  { const OPiece whole = spline(3, {{{8, 4}}, {{6, 9}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}, {{-2, 2}}}); const OPiece part = cutSpline(whole, 1, 3.25);
    const Outline o = {line(part.x1, part.y1, 0, 0), line(0, 0, 7, 0), line(7, 0, part.x0, part.y0), part};
    const std::vector<LooseBrep> cb = readStep(write({o}, 0, 2)); CHECK(cb.size() == 1);
    if (cb.size() == 1) { LooseBrep b = cb[0]; int did = 0; for (auto& v : b.verts) if (std::fabs(v[0] - part.x0) < 1e-9 && std::fabs(v[1] - part.y0) < 1e-9) { v[1] -= 3 * tol; ++did; } CHECK(did == 2); refusedWith("a cut wall's corner beside its curve", b, "");
      LooseBrep b2 = cb[0]; for (auto& v : b2.verts) if (std::fabs(v[0] - part.x0) < 1e-9 && std::fabs(v[1] - part.y0) < 1e-9) v[1] -= tol / 4; std::string why; const double v = tryIt(b2, why); CHECK(v > 0 && near(v, 2 * area(o), 1e-6)); if (!(v > 0)) std::printf("    a cut wall's corner a quarter of a tolerance beside its curve: %s\n", why.c_str()); }
    // two cut free-form walls that meet in a corner: each says where the corner is (the point of its own curve). Where
    // the two say the same point the solid is read (the numbers here are simple fractions: both say (59/12, 41/6));
    // where they say two points 1e-10 apart (inside the tolerance), there is no exact corner: refused
    for (int ugly = 0; ugly < 2; ++ugly) {
      OPiece other = spline(3, {{{9, -3}}, {{8, 1}}, {{9, 3}}, {{7.5, 6}}, {{7, 9}}});
      if (ugly) for (auto& p : other.cp) { p[0] *= 1.0000001234567; p[1] *= 0.9999998765432; }
      OPiece second = cutSpline(other, 0, 1.5); const double dx = part.x0 - second.x1, dy = part.y0 - second.y1; for (auto& p : second.cp) { p[0] += dx; p[1] += dy; } second = cutSpline(second, 0, 1.5);
      const Outline o2 = {line(part.x1, part.y1, 0, 0), line(0, 0, second.x0, second.y0), second, part};
      if (ugly) refusedFile("two cut free-form walls that meet in a corner each puts elsewhere", write({o2}, 0, 2), "ends in the corner of another free-form wall");
      else { std::string why; const double v = steppedVolume(write({o2}, 0, 2), tol, why); CHECK(v > 0 && near(v, 2 * area(o2), 1e-9)); if (!(v > 0)) std::printf("    two cut free-form walls that meet in one exact corner: %s\n", why.c_str()); }
    } }
  // files of the kernel's own that are no stepped prisms: a tube with a blind hole (its floor's edge is a circle on a free... the hole's floor), a tube cut by a ball
  { std::vector<std::pair<Q, Q>> rq; for (const auto& p : ring) rq.push_back({q((long long)p[0]), q((long long)p[1])});
    const MixedSolid T = toMixed(extrusionSolid(closedCubicXY(rq), v3(q(0), q(0), q(3))));
    try { const MixedSolid R = boolean(T, toMixed(BallSolid{Sphere{V3(q(2), q(1), q(3)), q(1)}}), Op::Difference); const std::vector<LooseBrep> rb = readStep(writeStep(R, "no prism")); CHECK(rb.size() == 1);
      if (rb.size() == 1) { MixedSolid m; std::string why; CHECK(!prismSolidOfBrep(rb[0], tol, m, why)); CHECK(!steppedPrismSolidOfBrep(rb[0], tol, m, why)); ++refused; } }
    catch (const BoolError& e) { std::printf("    a tube cut by a ball: not made (%s)\n", e.what()); } }
  std::printf("  %d files that are no stepped prisms refused\n", refused);
}

static void testSteppedRandom() {
  std::printf("[STEP: stepped prisms - random plates with pockets and bosses, against the areas of the loops as they were made]\n");
  using namespace prismfile;
#ifdef GENERIC_FAST
  const int N = 10;
#else
  const int N = 32;
#endif
  std::mt19937 rng(20261207); auto pick = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); }; auto real = [&](double lo, double hi) { return lo + (hi - lo) * (double)(rng() % 100000) / 100000.0; };
  const std::vector<std::array<double, 2>> blob = {{{-1, -0.8}}, {{0.9, -1}}, {{1, 0.2}}, {{0.3, 0.2}}, {{0.2, 1}}, {{-0.9, 0.7}}};
  int read = 0, refused = 0, wrong = 0; double worst = 0, worstM = 0; size_t features = 0, cutWalls = 0;
  for (int it = 0; it < N; ++it) {
    // a plate of 3 x 2 cells of 10 x 10; the outline: a rounded rectangle, or a rectangle whose top side is a free-form
    // curve - whole, or the part of a longer one between two parameters (its ends then lie outside the cells, so the
    // sides that run to them cross nothing)
    const double W = 30, D = 20, r = real(0.5, 3); Outline outline;
    auto mids = [&]() { return std::vector<std::array<double, 2>>{{{real(20, 28), D + real(-1.5, 3)}}, {{real(12, 18), D + real(-1.5, 3)}}, {{real(2, 10), D + real(-1.5, 3)}}}; };
    if (it % 3 == 0) outline = roundedRect(0, 0, W, D, r);
    else if (it % 3 == 1) { std::vector<std::array<double, 2>> cp = {{{W + 8, D + real(-1, 1)}}, {{W + 4, D}}}; for (const auto& m : mids()) cp.push_back(m); cp.push_back({{-4, D}}); cp.push_back({{-8, D + real(-1, 1)}});
      OPiece s = spline(pick(2, 3), cp); s = cutSpline(s, real(0.3, 0.7), s.knots.back() - real(0.3, 0.7)); ++cutWalls; outline = Outline{line(0, 0, W, 0), line(W, 0, s.x0, s.y0), s, line(s.x1, s.y1, 0, 0)}; }
    else { std::vector<std::array<double, 2>> cp = {{{W, D}}}; for (const auto& m : mids()) cp.push_back(m); cp.push_back({{0, D}}); outline = Outline{line(0, 0, W, 0), line(W, 0, W, D), spline(pick(2, 3), cp), line(0, D, 0, 0)}; }
    // (a shape within 1.28 x size of its middle; what: -1 any, else that one; round: none with a waist, for what holds a hole)
    auto shape = [&](double x, double y, double size, int what, bool round) -> Outline {
      int k = what >= 0 ? what : pick(0, 4); if (round && k == 1) k = 0; if (round && k == 4) k = 2;
      if (k == 0) return circleLoop(x, y, size);
      if (k == 1) return slot(x - 0.5 * size, x + 0.5 * size, y, 0.5 * size);
      if (k == 2) return circleAsSpline(x, y, size);
      if (k == 3) return roundedRect(x - size, y - 0.7 * size, x + size, y + 0.7 * size, 0.3 * size);
      std::vector<std::array<double, 2>> ring; const double a = real(0, 6.28), ca = std::cos(a), sa = std::sin(a); for (const auto& p : blob) ring.push_back({{x + size * (ca * p[0] - sa * p[1]), y + size * (sa * p[0] + ca * p[1])}}); return closedCubic(ring);
    };
    std::vector<Feature> fs;
    for (int cx = 0; cx < 3; ++cx) for (int cy = 0; cy < 2; ++cy) {
      const double x = 10 * cx + 5 + real(-0.5, 0.5), y = 10 * cy + 4.5 + real(-0.5, 0.5); int kind = pick(0, 7); const bool first = cx == 0 && cy == 0;
      if (first && it % 3 == 0) kind = pick(1, 4);  // (a plate of lines and arcs: one free-form shape at least, or it is no file for this reader)
      if (kind == 0) continue;
      Feature f; f.kind = kind; f.a = shape(x, y, real(2, 2.6), first && it % 3 == 0 ? 4 : -1, kind >= 5); if (kind >= 5) f.b = shape(x + real(-0.2, 0.2), y + real(-0.2, 0.2), real(0.4, 0.7), -1, false);
      fs.push_back(std::move(f)); ++features;
    }
    const double z0 = real(-3, 3); const std::vector<double> z = {z0, z0 + real(0.3, 0.8), z0 + real(1.2, 1.9), z0 + real(2.5, 3.5), z0 + real(4, 6)};
    const Stepped S = plateWith(outline, fs, z);
    std::string why; long long genus = -1; const double v = steppedVolume(writeStepped(S.loops, S.caps, z, turned(it % 4, it % 5 == 4 ? 1e-3 : 1), real(0, 1) < 0.5 ? 0 : real(0.1, 1)), it % 5 == 4 ? 1e-8 : 1e-6, why, &genus);
    const double want = (it % 5 == 4 ? 1e-9 : 1) * S.volume;
    if (v == -1) { ++refused; std::printf("    plate %d refused: %s\n", it, why.c_str()); continue; }
    const double dd = std::fabs(v - want) / want; if (it % 5 != 4) worst = std::max(worst, dd); else worstM = std::max(worstM, dd);
    // (in metres the numbers of the file are no simple fractions: the reader's solid is the file's as near as its snapping, measured 1.2e-8)
    if (dd < (it % 5 == 4 ? 1e-6 : 1e-9) && genus == S.genus) ++read; else { ++wrong; std::printf("    plate %d: read %.12g, the judge %.12g; genus %lld, made %lld\n", it, v, want, genus, S.genus); }
  }
  CHECK(wrong == 0); CHECK(refused == 0); CHECK(read == N);
  std::printf("  %d plates (%zu holes, pockets, bosses and counterbores; %zu cut free-form walls): %d read, %d refused, %d with another volume (worst %.1e relative; the files in metres %.1e)\n", N, features, cutWalls, read, refused, wrong, worst, worstM);
}

// ---------------------------------------------------------------- Booleans of stepped prisms (prism_boolean.hpp: caps on more than two levels)
// The judge: a stepped prism as it was made is a sum of loops of walls, each from one level to another, with a sign
// (the plate and the bosses +, the holes and the pockets -); its common part with a convex tool is the sum of the
// loops' common parts (prismjudge::common: polygons of the pieces as they were made, cut by half-planes). It shares
// nothing with the kernel.
namespace prismfile {
static std::vector<int> signsOf(const std::vector<Feature>& fs) {
  std::vector<int> s = {1};
  for (const Feature& f : fs) { if (f.kind >= 1 && f.kind <= 3) s.push_back(-1); if (f.kind == 4) s.push_back(1); if (f.kind == 5) { s.push_back(1); s.push_back(-1); } if (f.kind == 6 || f.kind == 7) { s.push_back(-1); s.push_back(-1); } }
  return s;
}
}  // namespace prismfile
static double steppedCommon(const std::vector<prismfile::SLoop>& loops, const std::vector<int>& sign, const std::vector<double>& z, const std::vector<prismjudge::HP>& tool) {
  double v = 0; for (size_t i = 0; i < loops.size(); ++i) v += sign[i] * prismjudge::common({loops[i].o}, z[(size_t)loops[i].za], z[(size_t)loops[i].zb], tool); return v;
}
// what lies below the height h (closed form: areas times heights)
static double steppedBelow(const std::vector<prismfile::SLoop>& loops, const std::vector<int>& sign, const std::vector<double>& z, double h) {
  double v = 0; for (size_t i = 0; i < loops.size(); ++i) v += sign[i] * prismfile::area(loops[i].o) * std::max(0.0, std::min(h, z[(size_t)loops[i].zb]) - z[(size_t)loops[i].za]); return v;
}
static MixedSolid steppedOf(const std::string& txt, double tol = 1e-6) {
  const std::vector<LooseBrep> bs = readStep(txt); MixedSolid m; std::string why;
  if (bs.size() != 1 || !steppedPrismSolidOfBrep(bs[0], tol, m, why)) throw BoolError("input", "the test's stepped prism was not read: " + why);
  return m;
}
// on the prism's own way only: "" or why not
static std::string ownOp(const MixedSolid& a, const MixedSolid& b, Op op, MixedSolid& r) { try { return prismBoolean(a, b, op, r) ? std::string() : std::string("not taken"); } catch (const BoolError& e) { return std::string(e.what()); } }
static std::string ownCut(const MixedSolid& m, const Plane& pl, MixedSolid& below, MixedSolid& above) {
  double c[3], reach; detail::reachOf(m, c, reach); const MixedSolid half = toMixed(detail::halfBlock(pl, c, reach));
  const std::string w = ownOp(m, half, Op::Intersection, below); return w.empty() ? ownOp(m, half, Op::Difference, above) : w;
}
// A stair, made by hand (the files of the tests cannot say it: walls of two steps that part in a corner, and walls that
// two steps share): a plate over [0, 4] x [0, 3] from z = 0 to 1 whose side at x = 0 is a curve, and on it a step over
// [0, 2] x [0, 3] from z = 1 to 2, flush with the plate on three sides. The loops for the judge: the plate, the step.
static MixedSolid stairSolid(std::vector<prismfile::SLoop>* loops = nullptr) {
  auto ln = [](long long x0, long long y0, long long x1, long long y1, long long zz) { return NurbsCurve::make(1, {q(0), q(0), q(1), q(1)}, {v3(q(x0), q(y0), q(zz)), v3(q(x1), q(y1), q(zz))}); };
  auto cv = [](long long zz) { return NurbsCurve::make(3, {q(0), q(0), q(0), q(0), q(1), q(1), q(1), q(1)}, {v3(q(0), q(3), q(zz)), v3(q(-1), q(2), q(zz)), v3(q(-1), q(1), q(zz)), v3(q(0), q(0), q(zz))}); };
  NurbsSolid ns; const V3 up = v3(q(0), q(0), q(1));
  auto add = [&](const NurbsCurve& c) { for (BezierPatch& p : extrude(c, up).patches()) ns.patches.push_back(std::move(p)); return (int)ns.patches.size() - 1; };
  const int a0 = add(ln(0, 0, 2, 0, 0)), b0 = add(ln(2, 0, 4, 0, 0)), c0 = add(ln(4, 0, 4, 3, 0)), d0 = add(ln(4, 3, 2, 3, 0)), e0 = add(ln(2, 3, 0, 3, 0)), f0 = add(cv(0));
  const int a1 = add(ln(0, 0, 2, 0, 1)), g1 = add(ln(2, 0, 2, 3, 1)), e1 = add(ln(2, 3, 0, 3, 1)), f1 = add(cv(1));
  ns.flip.assign(ns.patches.size(), 0);
  ns.caps.push_back(NurbsSolid::Cap{v3(q(0), q(0), q(-1)), q(0), {{f0, 0}, {e0, 0}, {d0, 0}, {c0, 0}, {b0, 0}, {a0, 0}}});
  ns.caps.push_back(NurbsSolid::Cap{up, q(1), {{b0, 2}, {c0, 2}, {d0, 2}, {g1, 0}}});
  ns.caps.push_back(NurbsSolid::Cap{up, q(2), {{a1, 2}, {g1, 2}, {e1, 2}, {f1, 2}}});
  if (loops) { using namespace prismfile; const OPiece f = spline(3, {{{0, 3}}, {{-1, 2}}, {{-1, 1}}, {{0, 0}}});
    *loops = {SLoop{Outline{line(0, 0, 4, 0), line(4, 0, 4, 3), line(4, 3, 0, 3), f}, 0, 1}, SLoop{Outline{line(0, 0, 2, 0), line(2, 0, 2, 3), line(2, 3, 0, 3), f}, 1, 2}}; }
  return toMixed(ns);
}

static void testSteppedOpsKnown() {
  std::printf("[Booleans of stepped prisms: cuts and boxes with known solutions; the prism's own way against the older ways]\n");
  using namespace prismfile;
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  auto moved = [](std::vector<std::array<double, 2>> r, double s, double dx, double dy) { for (auto& p : r) p = {{p[0] * s + dx, p[1] * s + dy}}; return r; };
  const std::vector<double> z = {0, 0.75, 1.5, 3, 5}; const Outline plate = roundedRect(-20, -12, 20, 12, 2);
  const std::vector<Feature> fs = {{1, circleLoop(-15, -7, 2), {}}, {2, slot(-9, -5, -7, 1.5), {}}, {3, closedCubic(moved(ring, 0.8, -2, -9)), {}}, {4, roundedRect(5, -10, 11, -5, 1), {}},
                                   {5, closedCubic(moved(ring, 1.4, -15, 1)), circleLoop(-13, 4, 1)}, {6, circleLoop(-3, 6, 3), circleAsSpline(-3, 6, 1.5)}, {7, circleLoop(7, 5, 3), closedCubic(moved(ring, 0.4, 6, 4))}, {4, closedCubic(moved(ring, 0.7, 14, -3)), {}}};
  const Stepped S = plateWith(plate, fs, z); const std::vector<int> sg = signsOf(fs);
  double worst = 0, V = 1; int own = 0;
  auto rel = [&](double got, double want) { const double d = std::fabs(got - want) / V; worst = std::max(worst, d); return d; };
  auto cut = [&](const MixedSolid& m, const Plane& pl, MixedSolid& lo, MixedSolid& hi) { const std::string w = ownCut(m, pl, lo, hi); if (!w.empty()) std::printf("    a cut: %s\n", w.c_str()); else own += 2; return w.empty(); };
  auto op = [&](const MixedSolid& a, const MixedSolid& b, Op o, MixedSolid& r) { const std::string w = ownOp(a, b, o, r); if (!w.empty()) std::printf("    a Boolean: %s\n", w.c_str()); else ++own; return w.empty(); };
  try {
    const MixedSolid m = steppedOf(writeStepped(S.loops, S.caps, z)); V = volume(m); CHECK(near(V, S.volume, 1e-9));
    // ---- across the walls, between the levels: what lies below is areas times heights
    for (double h : {0.4, 1.1, 2.25, 4.0}) {
      MixedSolid lo, hi; const bool ok = cut(m, Plane{V3(q(0), q(0), q(1)), Q::fromDouble(h)}, lo, hi); CHECK(ok); if (!ok) continue;
      const double want = steppedBelow(S.loops, sg, z, h); CHECK(rel(volOf(lo), want) < 1e-9); CHECK(rel(volOf(hi), V - want) < 1e-9); CHECK(sound(lo, 1)); CHECK(sound(hi, h > 3 ? 3 : 1));
      // (through the bosses only: below, every face of the solid is still one face - the tops of the bosses are the cut -, above, three bosses)
      if (h > 3) { CHECK(lo.faces.size() == m.faces.size()); CHECK(sound(lo, 1, S.genus)); }
    }
    // ---- a box round the rounded boss, from the middle of the plate to the middle of the boss: a slab of the plate and the boss on it
    // (x = 4 would touch the round boss at (7, 5): the planes of a solid count as whole planes here)
    { const double lo[3] = {4.25, -11, 2}, hi[3] = {12, -4, 4}; const MixedSolid B = boxD(lo, hi); const double vB = 7.75 * 7 * 2, vI = 7.75 * 7 * 1 + (6 * 5 - (4 - PI)) * 1;
      MixedSolid I, D, U, I2, D2, U2; const bool ok = op(m, B, Op::Intersection, I) && op(m, B, Op::Difference, D) && op(m, B, Op::Union, U) && op(B, m, Op::Intersection, I2) && op(B, m, Op::Difference, D2) && op(B, m, Op::Union, U2); CHECK(ok);
      if (ok) { CHECK(rel(volOf(I), vI) < 1e-9); CHECK(rel(volOf(D), V - vI) < 1e-9); CHECK(rel(volOf(U), V + vB - vI) < 1e-9); CHECK(rel(volOf(I2), vI) < 1e-9); CHECK(rel(volOf(D2), vB - vI) < 1e-9); CHECK(rel(volOf(U2), V + vB - vI) < 1e-9);
        // (without the box the top of the boss is a part of its own; the box without the plate is a slab with the hole of the boss)
        CHECK(sound(I, 1, 0)); CHECK(sound(D, 2)); CHECK(sound(U, 1)); CHECK(sound(I2, 1, 0)); CHECK(sound(D2, 1, 1)); CHECK(sound(U2, 1));
        CHECK(I.faces.size() == 15); } }  // (four sides, the floor, the plate's top round the boss, the boss's eight walls, its cut top)
    // ---- along the walls and tilted, through pockets, bosses and holes: against the judge
    { struct Pl { double n[3], d; }; const Pl pls[5] = {{{1, 0, 0}, -6.5}, {{1, 0, 0}, 7.25}, {{0, 1, 0}, 4.25}, {{3, 1, 0}, 2}, {{1, -2, 4}, 9}};
      for (const Pl& p : pls) {
        MixedSolid lo, hi; const bool ok = cut(m, Plane{V3(Q::fromDouble(p.n[0]), Q::fromDouble(p.n[1]), Q::fromDouble(p.n[2])), Q::fromDouble(p.d)}, lo, hi); CHECK(ok); if (!ok) continue;
        const double j = steppedCommon(S.loops, sg, z, {prismjudge::local(Placing(), p.n, p.d)}); CHECK(j > 0.05 * V && j < 0.95 * V);
        CHECK(rel(volOf(lo), j) < 1e-7); CHECK(rel(volOf(hi), V - j) < 1e-7); CHECK(sound(lo, analyze(lo).S)); CHECK(sound(hi, analyze(hi).S));
      } }
    // ---- the same plate turned in space, cut by the planes of the world's axes and by a box
    for (int place : {1, 3}) {
      const Placing P = turned(place); const MixedSolid t = steppedOf(writeStepped(S.loops, S.caps, z, P, place == 1 ? 0.5 : 0)); double lo[3], hi[3]; boundsOf(t, lo, hi);
      for (int ax = 0; ax < 3; ++ax) { double n[3] = {0, 0, 0}; n[ax] = 1; const double d = 0.5 * (lo[ax] + hi[ax]) + 0.0625; V3 nq(q(0), q(0), q(0)); nq[ax] = q(1);
        MixedSolid a, b; const bool ok = cut(t, Plane{nq, Q::fromDouble(d)}, a, b); CHECK(ok); if (!ok) continue;
        const double j = steppedCommon(S.loops, sg, z, {prismjudge::local(P, n, d)}); CHECK(j > 0.05 * V && j < 0.95 * V); CHECK(rel(volOf(a), j) < 1e-7); CHECK(rel(volOf(b), V - j) < 1e-7); CHECK(sound(a, analyze(a).S)); CHECK(sound(b, analyze(b).S)); }
      double bl[3], bh[3]; for (int k = 0; k < 3; ++k) { bl[k] = lo[k] + 0.25 * (hi[k] - lo[k]); bh[k] = lo[k] + 0.75 * (hi[k] - lo[k]) + 0.125; }
      const MixedSolid B = boxD(bl, bh); const double vB = volume(B), j = steppedCommon(S.loops, sg, z, prismjudge::localBox(P, bl, bh));
      MixedSolid I, D, U; const bool ok = op(t, B, Op::Intersection, I) && op(t, B, Op::Difference, D) && op(t, B, Op::Union, U); CHECK(ok);
      if (ok) { CHECK(j > 0.01 * V); CHECK(rel(volOf(I), j) < 1e-7); CHECK(rel(volOf(D), V - j) < 1e-7); CHECK(rel(volOf(U), V + vB - j) < 1e-7); CHECK(sound(I, analyze(I).S)); CHECK(sound(D, analyze(D).S)); CHECK(sound(U, analyze(U).S)); }  // (the box closes pockets it does not fill: the union may have hollows)
    }
    // ---- a second Boolean, from what the first result is made of: a cut at the middle of the plate, then a box; two boxes in the two orders
    { MixedSolid lo, hi, R, R2, D1, D2; const double l1[3] = {4.25, -11, 2}, h1[3] = {12, -4, 4}, l2[3] = {-17.25, -2, -1}, h2[3] = {-10, 7.75, 3.5}; const MixedSolid B1 = boxD(l1, h1), B2 = boxD(l2, h2);
      const double n[3] = {0, 0, 1}; const std::vector<prismjudge::HP> H = {prismjudge::local(Placing(), n, 2.25)};
      const double j1 = steppedCommon(S.loops, sg, z, prismjudge::localBox(Placing(), l1, h1)), j2 = steppedCommon(S.loops, sg, z, prismjudge::localBox(Placing(), l2, h2));
      const bool ok = cut(m, Plane{V3(q(0), q(0), q(1)), q(9, 4)}, lo, hi) && op(lo, B2, Op::Difference, R) && op(hi, B2, Op::Intersection, R2); CHECK(ok);
      if (ok) { const double jh2 = steppedCommon(S.loops, sg, z, hps(H, prismjudge::localBox(Placing(), l2, h2))); CHECK(rel(volOf(R), steppedBelow(S.loops, sg, z, 2.25) - jh2) < 1e-7); CHECK(rel(volOf(R2), j2 - jh2) < 1e-7); CHECK(sound(R, analyze(R).S)); CHECK(sound(R2, analyze(R2).S)); CHECK(R.prismForm && hasBoxedVertices(R)); }
      const bool ok2 = op(m, B1, Op::Difference, D1) && op(D1, B2, Op::Difference, R) && op(m, B2, Op::Difference, D2) && op(D2, B1, Op::Difference, R2); CHECK(ok2);
      if (ok2) { CHECK(rel(volOf(R), V - j1 - j2) < 1e-7); CHECK(std::fabs(volOf(R) - volOf(R2)) < 1e-9 * V && R.faces.size() == R2.faces.size()); CHECK(sound(R, 2));  // (the top of the boss, cut off by the first box, is a part of its own)
        MixedSolid back; CHECK(op(D1, m, Op::Union, back) && !hasBoxedVertices(back) && back.faces.size() == m.faces.size() && near(volOf(back), V, 1e-12)); } }  // ((A - B1) u A is A itself, exact)
    CHECK(own == 51);  // (every one of them on the prism's own way)
    // ---- through boolean() and splitByPlane: the reader's solid (its numbers are no simple fractions) goes the prism's
    // own way, the second Boolean as well. (Not a file in metres: there the volumes of the results are not known well
    // enough for the check of the parts - 1e-7 -, and the Boolean is refused; so it is for a prism of two caps.)
    { const double sc = 1.00000123, s3 = sc * sc * sc; const Placing P = turned(1, sc); const MixedSolid t = steppedOf(writeStepped(S.loops, S.caps, z, P)); const double Vt = volume(t); double lo[3], hi[3]; boundsOf(t, lo, hi);
      const unsigned long long before = g_engine.prism; double n[3] = {1, 0, 0}; const double d = 0.5 * (lo[0] + hi[0]) + 0.0625;
      const SolidSplit s = splitByPlane(t, Plane{V3(q(1), q(0), q(0)), Q::fromDouble(d)}); const double j = s3 * steppedCommon(S.loops, sg, z, {prismjudge::local(P, n, d)});
      CHECK(g_engine.prism == before + 2); CHECK(std::fabs(volOf(s.below) - j) < 1e-7 * Vt && std::fabs(volOf(s.above) - (Vt - j)) < 1e-7 * Vt); CHECK(std::fabs(volOf(s.below) + volOf(s.above) - Vt) < 1e-9 * Vt);
      double bl[3], bh[3]; for (int k = 0; k < 3; ++k) { bl[k] = lo[k] + 0.25 * (hi[k] - lo[k]); bh[k] = lo[k] + 0.75 * (hi[k] - lo[k]) + 0.125; }
      double c[3], reach; detail::reachOf(t, c, reach);
      const MixedSolid B = boxD(bl, bh), I = boolean(t, B, Op::Intersection), D = boolean(t, B, Op::Difference), U = boolean(t, B, Op::Union), D2 = boolean(D, toMixed(detail::halfBlock(Plane{V3(q(1), q(0), q(0)), Q::fromDouble(d)}, c, reach)), Op::Difference);
      CHECK(g_engine.prism == before + 6); CHECK(std::fabs(volOf(I) + volOf(D) - Vt) < 1e-9 * Vt && std::fabs(volOf(U) - volOf(D) - volume(B)) < 1e-9 * volOf(U)); CHECK(volOf(D2) > 0 && volOf(D2) < volOf(D));
      CHECK(std::fabs(volOf(I) - s3 * steppedCommon(S.loops, sg, z, prismjudge::localBox(P, bl, bh))) < 1e-7 * Vt); CHECK(sound(I, analyze(I).S) && sound(D, analyze(D).S) && sound(U, analyze(U).S)); }
  } catch (const BoolError& e) { std::printf("    refused: %s\n", e.what()); CHECK(false); }
  std::printf("  %d Booleans of a plate with pockets and bosses on the prism's own way; the volumes against the known ones and the judge's: worst %.1e of the plate\n", own, worst);
  // ---- the ways side by side, on small solids the older ways solve as well: a gear with a hub (the hub's wall below
  // and above the disc is one curve), a mushroom with a hole through (the hole's wall goes through both steps), the
  // stair (walls of two steps part in a corner). boolean() takes the prism's own way for all three; with that way
  // switched off it takes the exact engines for the two solids of the reader (exact vertices: the same volumes, the
  // same number of faces, shells, genus) and the way through boxes for the stair (the same volumes; its faces are cut
  // along the boxes, so there are more of them).
  { const Outline disc = closedCubic(moved(ring, 3, 0, 0)), top = closedCubic(moved(ring, 2, 0, 0));
    std::vector<std::pair<const char*, MixedSolid>> solids;
    try {
      solids.push_back({"a gear with a hub", steppedOf(writeStepped({{circleLoop(3, 3, 1.25), 0, 1}, {disc, 1, 2}, {circleLoop(3, 3, 1.25), 2, 3}}, {{0, false, {{0, false}}}, {1, false, {{1, false}, {0, true}}}, {2, true, {{1, true}, {2, false}}}, {3, true, {{2, true}}}}, {-3, -0.5, 0.5, 3}))});
      solids.push_back({"a mushroom with a hole through", steppedOf(writeStepped({{circleLoop(3, 3, 1), 0, 1}, {top, 1, 2}, {circleAsSpline(3, 3, 0.5), 0, 2}}, {{0, false, {{0, false}, {2, false}}}, {1, false, {{1, false}, {0, true}}}, {2, true, {{1, true}, {2, true}}}}, {0, 2, 3}))});
      solids.push_back({"the stair", stairSolid()});
    } catch (const BoolError& e) { std::printf("    not made: %s\n", e.what()); CHECK(false); }
    int same = 0, all = 0; double worstG = 0;
    for (const auto& sm : solids) {
      const MixedSolid& m = sm.second; double lo[3], hi[3]; boundsOf(m, lo, hi);
      for (int which = 0; which < 2; ++which) {
        double bl[3], bh[3]; for (int k = 0; k < 3; ++k) { bl[k] = lo[k] + (which ? 0.40625 : -0.25) * (hi[k] - lo[k]); bh[k] = lo[k] + (which ? 1.25 : 0.5625) * (hi[k] - lo[k]); }
        if (which) { bl[0] = lo[0] - 1; bh[0] = hi[0] + 1; }  // (the second: a slab across the whole solid, through its upper levels)
        const MixedSolid B = boxD(bl, bh);
        for (Op o : {Op::Intersection, Op::Difference, Op::Union}) {
          ++all;
          try {
            MixedSolid p; const std::string w = ownOp(m, B, o, p); CHECK(w.empty()); if (!w.empty()) { std::printf("    %s: %s\n", sm.first, w.c_str()); continue; }
            const bool stair = &sm == &solids.back(); const FreeformBoolean way = prismBooleanWay(); const unsigned long long before = g_engine.prism;
            prismBooleanWay() = nullptr; MixedSolid g; try { g = boolean(m, B, o); } catch (const BoolError&) { prismBooleanWay() = way; throw; } prismBooleanWay() = way;
            CHECK(g_engine.prism == before && hasBoxedVertices(g) == stair && hasBoxedVertices(p));
            const double d = std::fabs(volOf(p) - volOf(g)) / volume(m); worstG = std::max(worstG, d);
            if (d < 1e-9 && (stair ? p.faces.size() <= g.faces.size() : p.faces.size() == g.faces.size()) && analyze(p).S == analyze(g).S && analyze(p).genus == analyze(g).genus) ++same; else std::printf("    %s, box %d: the prism's own way %.12g with %zu faces, the other way %.12g with %zu\n", sm.first, which, volOf(p), p.faces.size(), volOf(g), g.faces.size());
          } catch (const BoolError& e) { std::printf("    %s: %s\n", sm.first, e.what()); CHECK(false); }
        }
      }
    }
    CHECK(all == 18 && same == all);
    std::printf("  the prism's own way against the older ways (the exact engines, for the stair the way through boxes): %d of %d the same (volume, faces, shells, genus); worst difference %.1e\n", same, all, worstG); }
}

static void testSteppedOpsSpecial() {
  std::printf("[Booleans of stepped prisms: special positions]\n");
  using namespace prismfile;
  const std::vector<double> z = {0, 0.75, 1.5, 3, 5}; const Outline plate = roundedRect(-20, -12, 20, 12, 2);
  const std::vector<Feature> fs = {{1, circleLoop(-15, -7, 2), {}}, {2, slot(-9, -5, -7, 1.5), {}}, {3, circleLoop(1, -6, 2.5), {}}, {4, roundedRect(5, -10, 11, -5, 1), {}}, {7, circleLoop(7, 5, 3), circleLoop(6.5, 5, 1)}, {4, circleLoop(14, 6, 2), {}},
                                   {1, closedCubic({{{-16, 5}}, {{-14, 4.5}}, {{-13.5, 6.5}}, {{-15, 6}}, {{-15.5, 7.5}}, {{-17, 6.5}}}), {}}};
  const Stepped S = plateWith(plate, fs, z); const std::vector<int> sg = signsOf(fs);
  MixedSolid m; try { m = steppedOf(writeStepped(S.loops, S.caps, z)); } catch (const BoolError& e) { std::printf("    %s\n", e.what()); CHECK(false); return; }
  const double V = volume(m); CHECK(near(V, S.volume, 1e-9));
  auto judge = [&](double nx, double ny, double nz, double d) { const double n[3] = {nx, ny, nz}; return steppedCommon(S.loops, sg, z, {prismjudge::local(Placing(), n, d)}); };
  auto flatAt = [](const MixedSolid& s, double h, int side) { int n = 0; for (const MFace& f : s.faces) if (f.planar && f.pl.n[0].sign() == 0 && f.pl.n[1].sign() == 0 && f.pl.n[2].sign() == side && std::fabs((f.pl.d / f.pl.n[2]).toDouble() - h) < 1e-12) ++n; return n; };
  MixedSolid lo, hi; std::string why;
  // ---- a cut in the plane of a level: of the pockets' ceilings and floors, of the top of the plate (the bosses come off
  // whole: three solids... two here), of the bottom and of the bosses' tops (all and nothing)
  for (int lv = 0; lv < 5; ++lv) {
    why = ownCut(m, Plane{V3(q(0), q(0), q(1)), Q::fromDouble(z[(size_t)lv])}, lo, hi); CHECK(why.empty()); if (!why.empty()) { std::printf("    in the plane of level %d: %s\n", lv, why.c_str()); continue; }
    const double want = steppedBelow(S.loops, sg, z, z[(size_t)lv]); CHECK(std::fabs(volOf(lo) - want) < 1e-9 * V && std::fabs(volOf(hi) - (V - want)) < 1e-9 * V);
    if (lv == 0) { CHECK(lo.faces.empty() && hi.faces.size() == m.faces.size()); CHECK(sound(hi, 1, S.genus)); continue; }
    if (lv == 4) { CHECK(hi.faces.empty() && lo.faces.size() == m.faces.size()); CHECK(sound(lo, 1, S.genus)); continue; }
    CHECK(sound(lo, 1)); CHECK(sound(hi, lv == 3 ? 2 : 1));
    // (the cut is one face with what was a cap there: nothing of the level's plane is left twice)
    if (lv == 3) { CHECK(flatAt(lo, 3, 1) == 1); CHECK(flatAt(hi, 3, -1) == 2); CHECK(hi.faces.size() == (8 + 2) + (4 + 2)); }  // (the rounded boss: eight walls; the round one: four arcs)
    if (lv == 2) { CHECK(flatAt(lo, 1.5, 1) == 1); }
    if (lv == 1) { CHECK(flatAt(hi, 0.75, -1) == 1); }
  }
  // ---- boxes flush with levels: standing on the top of the plate over a boss (the boss is in it up to its top, the
  // union closes the plate's top under it), in the plane of the pockets' floor, with its top in the bosses' tops
  { struct Bx { double lo[3], hi[3]; }; const Bx bxs[3] = {{{3, -11.5, 3}, {16.5, 9, 6}}, {{-12, -10.5, 1.5}, {9.5, 7.25, 3}}, {{10.5, 1.5, 0.75}, {18, 9.5, 5}}};
    for (const Bx& bx : bxs) {
      const MixedSolid B = boxD(bx.lo, bx.hi); const double vB = volume(B), j = steppedCommon(S.loops, sg, z, prismjudge::localBox(Placing(), bx.lo, bx.hi));
      MixedSolid I, D, U; const std::string w = ownOp(m, B, Op::Intersection, I) + ownOp(m, B, Op::Difference, D) + ownOp(m, B, Op::Union, U); CHECK(w.empty());
      if (!w.empty()) { std::printf("    a box flush with a level: %s\n", w.c_str()); continue; }
      CHECK(j > 0.001 * V); CHECK(std::fabs(volOf(I) - j) < 1e-8 * V && std::fabs(volOf(D) - (V - j)) < 1e-8 * V && std::fabs(volOf(U) - (V + vB - j)) < 1e-8 * V); CHECK(sound(I, analyze(I).S) && sound(D, analyze(D).S) && sound(U, 1));
    } }
  // ---- through corners: of the rounded boss (x = 6: where a side goes over into an arc, at both ends), of the outline
  // (x = 18), and a tilted plane whose line in the plate's top passes through a corner of the boss
  { struct Pl { double n[3], d; }; const Pl pls[3] = {{{1, 0, 0}, 6}, {{1, 0, 0}, 18}, {{2, 1, 4}, 2 * 6 + -10 + 4 * 3}};
    for (const Pl& p : pls) {
      why = ownCut(m, Plane{V3(Q::fromDouble(p.n[0]), Q::fromDouble(p.n[1]), Q::fromDouble(p.n[2])), Q::fromDouble(p.d)}, lo, hi); CHECK(why.empty()); if (!why.empty()) { std::printf("    through a corner: %s\n", why.c_str()); continue; }
      const double j = judge(p.n[0], p.n[1], p.n[2], p.d); CHECK(j > 0.02 * V && j < 0.98 * V); CHECK(std::fabs(volOf(lo) - j) < 1e-7 * V && std::fabs(volOf(hi) - (V - j)) < 1e-7 * V); CHECK(sound(lo, analyze(lo).S) && sound(hi, analyze(hi).S));
    } }
  // ---- refused, each for its reason: planes that touch the wall of a pocket, of a boss, of the hole inside the
  // counterbore; a plane in a flat wall of the boss, a box with a face in that wall (the plane touches the round
  // corners of the boss as well: either reason)
  auto refusedBy = [&](const char* what, const std::string& got, const char* part, const char* part2 = nullptr) {
    const bool ok = got.find("prism: ") != std::string::npos && (got.find(part) != std::string::npos || (part2 && got.find(part2) != std::string::npos));
    if (!ok) std::printf("    %s: expected a refusal with \"%s\", got: %s\n", what, part, got.empty() ? "(solved)" : got.c_str()); return ok; };
  CHECK(refusedBy("touching a pocket", ownCut(m, Plane{V3(q(1), q(0), q(0)), q(7, 2)}, lo, hi), "touches a wall"));
  CHECK(refusedBy("touching a boss", ownCut(m, Plane{V3(q(0), q(1), q(0)), q(8)}, lo, hi), "touches a wall"));
  CHECK(refusedBy("touching the hole in the counterbore", ownCut(m, Plane{V3(q(1), q(0), q(0)), q(15, 2)}, lo, hi), "touches a wall"));
  CHECK(refusedBy("in a flat wall of the boss", ownCut(m, Plane{V3(q(1), q(0), q(0)), q(11)}, lo, hi), "lies in a plane", "touches a wall"));
  { MixedSolid r; const double l[3] = {11, -9, 3.5}, h[3] = {13, -6, 4.5}; CHECK(refusedBy("a face in a flat wall of the boss", ownOp(m, boxD(l, h), Op::Union, r), "lies in a plane", "touches a wall")); }
  // ---- outlines of two steps, seen along the walls: a boss over a pocket from below. Apart (the boss inside the
  // pocket's outline, and the other way round): solved. The same circle (one curve, two walls that do not meet):
  // solved. Crossing, touching: refused - the crossing is a point of two curves
  { struct Case { const char* what; double px, py, pr, bx, by, br; bool solved; };
    const Case cs[5] = {{"a boss inside the outline of a pocket below", 0, 0, 4, 0.5, 0.25, 2, true}, {"a pocket below inside the outline of a boss", 0, 0, 2, 0.5, 0.25, 4, true}, {"a boss on the circle of a pocket below", 0, 0, 3, 0, 0, 3, true},
                        {"a boss across the outline of a pocket below", 0, 0, 3, 2, 1, 3, false}, {"a boss that touches the outline of a pocket below", 0, 0, 3, 5, 0, 2, false}};
    for (const Case& c : cs) {
      const std::vector<Feature> f2 = {{3, circleLoop(c.px, c.py, c.pr), {}}, {4, circleLoop(c.bx, c.by, c.br), {}}, {1, closedCubic({{{-16, -8}}, {{-12, -9}}, {{-11, -5}}, {{-14, -6}}, {{-15, -3}}, {{-18, -5}}}), {}}};
      const Stepped T = plateWith(plate, f2, z); const std::vector<int> s2 = signsOf(f2);
      MixedSolid t; try { t = steppedOf(writeStepped(T.loops, T.caps, z)); } catch (const BoolError& e) { std::printf("    %s: %s\n", c.what, e.what()); CHECK(false); continue; }
      why = ownCut(t, Plane{V3(q(4), q(1), q(0)), q(3, 2)}, lo, hi);
      if (!c.solved) { CHECK(refusedBy(c.what, why, "outlines of two steps")); continue; }
      CHECK(why.empty()); if (!why.empty()) { std::printf("    %s: %s\n", c.what, why.c_str()); continue; }
      const double n[3] = {4, 1, 0}; const double j = steppedCommon(T.loops, s2, z, {prismjudge::local(Placing(), n, 1.5)}), Vt = volume(t);
      CHECK(j > 0.2 * Vt && j < 0.8 * Vt); CHECK(std::fabs(volOf(lo) - j) < 1e-7 * Vt && std::fabs(volOf(hi) - (Vt - j)) < 1e-7 * Vt); CHECK(sound(lo, 1) && sound(hi, 1));
    } }
  // ---- the stair: walls of two steps part in a corner, and walls that two steps share. Cuts through the step and
  // beside it, a plane through the corner where the walls part (crossing all of them), boxes; the plane of the step's
  // inner wall is refused (a wall in a plane); the plane of the plate's top takes the step off
  { std::vector<SLoop> sl; MixedSolid st; try { st = stairSolid(&sl); } catch (const BoolError& e) { std::printf("    the stair: %s\n", e.what()); CHECK(false); return; }
    const std::vector<int> ss = {1, 1}; const std::vector<double> sz = {0, 1, 2}; const double Vs = volume(st); CHECK(near(Vs, area(sl[0].o) + area(sl[1].o), 1e-9)); CHECK(sound(st, 1, 0));
    struct Pl { double n[3], d; }; const Pl pls[6] = {{{1, 0, 0}, 1}, {{1, 0, 0}, 3}, {{0, 1, 0}, 1.25}, {{1, 1, 0}, 2}, {{1, -1, 0}, 2}, {{1, 0, 1}, 3.5}};
    for (const Pl& p : pls) {
      why = ownCut(st, Plane{V3(Q::fromDouble(p.n[0]), Q::fromDouble(p.n[1]), Q::fromDouble(p.n[2])), Q::fromDouble(p.d)}, lo, hi); CHECK(why.empty()); if (!why.empty()) { std::printf("    the stair, a cut: %s\n", why.c_str()); continue; }
      const double j = steppedCommon(sl, ss, sz, {prismjudge::local(Placing(), p.n, p.d)}); CHECK(j > 0.02 * Vs && j < 0.98 * Vs); CHECK(std::fabs(volOf(lo) - j) < 1e-7 * Vs && std::fabs(volOf(hi) - (Vs - j)) < 1e-7 * Vs); CHECK(sound(lo, analyze(lo).S) && sound(hi, analyze(hi).S));
    }
    why = ownCut(st, Plane{V3(q(0), q(0), q(1)), q(1)}, lo, hi); CHECK(why.empty()); if (why.empty()) { CHECK(std::fabs(volOf(lo) - area(sl[0].o)) < 1e-9 * Vs && std::fabs(volOf(hi) - area(sl[1].o)) < 1e-9 * Vs); CHECK(sound(lo, 1, 0) && sound(hi, 1, 0)); CHECK(lo.faces.size() == 8 && hi.faces.size() == 6); } else std::printf("    the stair, in the plane of its step: %s\n", why.c_str());
    CHECK(refusedBy("in the step's inner wall", ownCut(st, Plane{V3(q(1), q(0), q(0)), q(2)}, lo, hi), "lies in a plane"));
    { const double l[3] = {1, 1, 0.5}, h[3] = {3, 2, 1.5}; const MixedSolid B = boxD(l, h); MixedSolid I, D, U; const std::string w = ownOp(st, B, Op::Intersection, I) + ownOp(st, B, Op::Difference, D) + ownOp(st, B, Op::Union, U); CHECK(w.empty());
      if (w.empty()) { CHECK(near(volOf(I), 1.5, 1e-12) && near(volOf(D), Vs - 1.5, 1e-9) && near(volOf(U), Vs + 0.5, 1e-9)); CHECK(sound(I, 1, 0) && sound(D, 1, 0) && sound(U, 1, 0)); } else std::printf("    the stair, a box: %s\n", w.c_str()); } }
}

// a plate of 30 x 20 with pockets, bosses, holes and counterbores in 3 x 2 cells, its five levels
static void randomSteppedPlate(std::mt19937& rng, int it, prismfile::Outline& outline, std::vector<prismfile::Feature>& fs, std::vector<double>& z) {
  using namespace prismfile;
  auto pick = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); }; auto real = [&](double lo, double hi) { return lo + (hi - lo) * (double)(rng() % 100000) / 100000.0; };
  const std::vector<std::array<double, 2>> blob = {{{-1, -0.8}}, {{0.9, -1}}, {{1, 0.2}}, {{0.3, 0.2}}, {{0.2, 1}}, {{-0.9, 0.7}}};
  const double W = 30, D = 20;
  if (it % 2 == 0) outline = roundedRect(0, 0, W, D, real(0.5, 3));
  else outline = Outline{line(0, 0, W, 0), line(W, 0, W, D), spline(pick(2, 3), {{{W, D}}, {{real(20, 28), D + real(-1.5, 3)}}, {{real(12, 18), D + real(-1.5, 3)}}, {{real(2, 10), D + real(-1.5, 3)}}, {{0, D}}}), line(0, D, 0, 0)};
  auto shape = [&](double x, double y, double size, int what, bool round) -> Outline {
    int k = what >= 0 ? what : pick(0, 4); if (round && k == 1) k = 0; if (round && k == 4) k = 2;
    if (k == 0) return circleLoop(x, y, size);
    if (k == 1) return slot(x - 0.5 * size, x + 0.5 * size, y, 0.5 * size);
    if (k == 2) return circleAsSpline(x, y, size);
    if (k == 3) return roundedRect(x - size, y - 0.7 * size, x + size, y + 0.7 * size, 0.3 * size);
    std::vector<std::array<double, 2>> ring; const double a = real(0, 6.28), ca = std::cos(a), sa = std::sin(a); for (const auto& p : blob) ring.push_back({{x + size * (ca * p[0] - sa * p[1]), y + size * (sa * p[0] + ca * p[1])}}); return closedCubic(ring);
  };
  for (int cx = 0; cx < 3; ++cx) for (int cy = 0; cy < 2; ++cy) {
    const double x = 10 * cx + 5 + real(-0.5, 0.5), y = 10 * cy + 4.5 + real(-0.5, 0.5); int kind = pick(0, 7); const bool first = cx == 0 && cy == 0;
    if (first) kind = pick(2, 4);  // (one free-form shape at least, and more than two levels)
    if (kind == 0) continue;
    Feature f; f.kind = kind; f.a = shape(x, y, real(2, 2.6), first ? 4 : -1, kind >= 5); if (kind >= 5) f.b = shape(x + real(-0.2, 0.2), y + real(-0.2, 0.2), real(0.4, 0.7), -1, false);
    fs.push_back(std::move(f));
  }
  const double z0 = real(-3, 3); z = {z0, z0 + real(0.3, 0.8), z0 + real(1.2, 1.9), z0 + real(2.5, 3.5), z0 + real(4, 6)};
}

static void testSteppedOpsRandom() {
  std::printf("[Booleans of stepped prisms: random plates with pockets and bosses, cuts and boxes along the world's axes, second Booleans, against the judge]\n");
  using namespace prismfile;
#ifdef GENERIC_FAST
  const int N = 4;
#else
  const int N = 16;
#endif
  std::mt19937 rng(20261208); auto real = [&](double lo, double hi) { return lo + (hi - lo) * (double)(rng() % 100000) / 100000.0; };
  int solved = 0, refused = 0, wrong = 0, unsound = 0, plates = 0, orders = 0; double worst = 0, worstOrder = 0; size_t features = 0;
  for (int it = 0; it < N; ++it) {
    Outline outline; std::vector<Feature> fs; std::vector<double> z; randomSteppedPlate(rng, it, outline, fs, z); const Placing P = turned(it % 4);
    const Stepped S = plateWith(outline, fs, z); const std::vector<int> sg = signsOf(fs); features += fs.size();
    MixedSolid m; try { m = steppedOf(writeStepped(S.loops, S.caps, z, P, it % 3 == 0 ? 0.5 : 0)); } catch (const BoolError& e) { std::printf("    plate %d: %s\n", it, e.what()); continue; }
    ++plates; const double V = volume(m); double lo[3], hi[3]; boundsOf(m, lo, hi);
    auto step = [&](const char* what, const MixedSolid& a, const MixedSolid& b, Op op, MixedSolid& R) {
      try { if (!prismBoolean(a, b, op, R)) { ++refused; std::printf("    plate %d, %s: not taken\n", it, what); return false; } } catch (const BoolError& e) { ++refused; std::printf("    plate %d, %s: %s\n", it, what, e.what()); return false; }
      return true; };
    auto take = [&](const char* what, const MixedSolid& R, double want) {
      const double v = volOf(R), d = std::fabs(v - want) / V; worst = std::max(worst, d);
      if (!(d < 1e-6)) { ++wrong; std::printf("    plate %d, %s: volume %.12g, the judge's %.12g\n", it, what, v, want); return; }
      if (!R.faces.empty() && !sound(R, analyze(R).S)) { ++unsound; std::printf("    plate %d, %s: not sound\n", it, what); return; }
      ++solved; };
    for (int ax = 0; ax < 3; ++ax) {
      double n[3] = {0, 0, 0}; n[ax] = 1; const double d = lo[ax] + real(0.15, 0.85) * (hi[ax] - lo[ax]); V3 nq(q(0), q(0), q(0)); nq[ax] = q(1);
      double c[3], reach; detail::reachOf(m, c, reach); const MixedSolid half = toMixed(detail::halfBlock(Plane{nq, Q::fromDouble(d)}, c, reach));
      const double j = steppedCommon(S.loops, sg, z, {prismjudge::local(P, n, d)}); MixedSolid R;
      if (step("the part below a plane", m, half, Op::Intersection, R)) take("the part below a plane", R, j);
      if (step("the part above a plane", m, half, Op::Difference, R)) take("the part above a plane", R, V - j);
    }
    double l1[3], h1[3], l2[3], h2[3];
    for (int k = 0; k < 3; ++k) { const double a = real(-0.2, 0.6), b = a + real(0.25, 0.7), c = real(-0.2, 0.6), e = c + real(0.25, 0.7); l1[k] = lo[k] + a * (hi[k] - lo[k]); h1[k] = lo[k] + b * (hi[k] - lo[k]); l2[k] = lo[k] + c * (hi[k] - lo[k]); h2[k] = lo[k] + e * (hi[k] - lo[k]); }
    const MixedSolid B1 = boxD(l1, h1), B2 = boxD(l2, h2); const double vB1 = volume(B1);
    const std::vector<prismjudge::HP> t1 = prismjudge::localBox(P, l1, h1), t2 = prismjudge::localBox(P, l2, h2);
    const double j1 = steppedCommon(S.loops, sg, z, t1), j2 = steppedCommon(S.loops, sg, z, t2), j12 = steppedCommon(S.loops, sg, z, hps(t1, t2));
    MixedSolid I, D1, D2, U, R, R2;
    if (step("the common part with a box", m, B1, Op::Intersection, I)) take("the common part with a box", I, j1);
    if (step("with a box", m, B1, Op::Union, U)) take("with a box", U, V + vB1 - j1);
    if (step("without a box", m, B1, Op::Difference, D1)) { take("without a box", D1, V - j1);
      if (step("then without a second box", D1, B2, Op::Difference, R)) { take("without two boxes", R, V - j1 - j2 + j12);
        if (step("without the second box", m, B2, Op::Difference, D2) && step("then without the first", D2, B1, Op::Difference, R2)) { const double d = std::fabs(volOf(R) - volOf(R2)) / V; worstOrder = std::max(worstOrder, d); if (d < 1e-9 && R.faces.size() == R2.faces.size()) ++orders; else std::printf("    plate %d: the two orders differ: %.12g with %zu faces, %.12g with %zu\n", it, volOf(R), R.faces.size(), volOf(R2), R2.faces.size()); } } }
    if (!I.faces.empty() && step("in the first box, then without the second", I, B2, Op::Difference, R)) take("in the first box, not in the second", R, j1 - j12);
  }
  std::printf("  %d plates of %d read (%zu pockets, bosses, holes and counterbores): %d results with the judge's volume (worst %.1e of the plate), %d refused, %d wrong, %d not sound; the two orders the same: %d (worst %.1e)\n", plates, N, features, solved, worst, refused, wrong, unsound, orders, worstOrder);
  CHECK(wrong == 0); CHECK(unsound == 0); CHECK(plates == N); CHECK(refused == 0); CHECK(orders == plates); CHECK(solved >= 10 * N);
}

// A small prism far from the world's origin: a plate of 40 x 24 x 5 mm written in metres and read at 1e-5, and the same
// plate made smaller by 2^-k where it stands (2026-12-07). The volumes that check a result - and that a caller is
// given - were integrals of a flux from the world's origin; the integrals over faces on patches and along sampled arcs
// have errors of their own, so the faces' areas do not close up exactly, and what is left counted times the distance
// to the origin: 11 m away a cut was refused for 1.6e-7 of the plate (the check asks 1e-7), and volumes that passed were
// off by 1e-6. volume() now takes the origin in the middle of such a solid. The judges: the identities between the
// results (1e-9 - they were 1e-7), the judge of the prisms (polygons of the outline as it was made, cut by half-planes),
// and the same Boolean at the size 1 times the scale cubed.
static void testPrismFarSmall() {
  std::printf("[Booleans of a small prism far from the origin: a plate in metres, and made smaller by 2^-k]\n");
  using namespace prismfile;
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  auto moved = [](std::vector<std::array<double, 2>> r, double s, double dx, double dy) { for (auto& p : r) p = {{p[0] * s + dx, p[1] * s + dy}}; return r; };
  const std::vector<double> z = {0, 0.75, 1.5, 3, 5}; const Outline plate = roundedRect(-20, -12, 20, 12, 2);
  const std::vector<Feature> fs = {{1, circleLoop(-15, -7, 2), {}}, {2, slot(-9, -5, -7, 1.5), {}}, {3, closedCubic(moved(ring, 0.8, -2, -9)), {}}, {4, roundedRect(5, -10, 11, -5, 1), {}},
                                   {5, closedCubic(moved(ring, 1.4, -15, 1)), circleLoop(-13, 4, 1)}, {6, circleLoop(-3, 6, 3), circleAsSpline(-3, 6, 1.5)}, {7, circleLoop(7, 5, 3), closedCubic(moved(ring, 0.4, 6, 4))}, {4, closedCubic(moved(ring, 0.7, 14, -3)), {}}};
  const Stepped S = plateWith(plate, fs, z); const std::vector<int> sg = signsOf(fs);
  const std::vector<Outline> flat = {plate, circleLoop(-15, -7, 2), slot(-9, -5, -7, 1.5), closedCubic(moved(ring, 0.8, -2, -9)), closedCubic(moved(ring, 1.4, -15, 1)), circleAsSpline(-3, 6, 1.5), closedCubic(moved(ring, 0.4, 6, 4))};
  struct Size { double s, tol; bool metres; };
  const Size sizes[] = {{1, 1e-6, false}, {1e-3, 1e-5, true}, {std::ldexp(1.0, -3), std::ldexp(1e-6, -3), false}, {std::ldexp(1.0, -7), std::ldexp(1e-6, -7), false}, {std::ldexp(1.0, -10), std::ldexp(1e-6, -10), false}};  // (at 2^-14, 13 units away, the reader refuses the file: its own check of the volume)
  int solved = 0, refused = 0; double worstId = 0, worstId2 = 0, worstJudge = 0, worstJudgeM = 0, worstScale = 0; double unit[2][4][3]; bool have[2][4] = {{false, false, false, false}, {false, false, false, false}};
  for (int kind = 0; kind < 2; ++kind) for (const Size& sz : sizes) for (int place : {1, 3}) {  // (place 1 stands 13 units from the origin, whatever its size; 3 two units)
    const double s = sz.s, s3 = s * s * s; const Placing P = turned(place, s);
    try {
      const MixedSolid m = kind ? steppedOf(writeStepped(S.loops, S.caps, z, P), sz.tol) : prismOf(write(flat, 0, 5, P), sz.tol); const double V = volume(m);
      auto judge = [&](const std::vector<prismjudge::HP>& tool) { return s3 * (kind ? steppedCommon(S.loops, sg, z, tool) : prismjudge::common(flat, 0, 5, tool)); };
      const double eps = sz.metres ? 2e-7 : 2e-8;  // (in metres the reader's solid is the file's as near as its snapping)
      auto close = [&](double got, double want, double& worst) { const double d = std::fabs(got - want) / V; worst = std::max(worst, d); return d; };
      CHECK(close(V, judge({}), sz.metres ? worstJudgeM : worstJudge) < eps);
      double lo[3], hi[3]; boundsOf(m, lo, hi); double bl[3], bh[3]; for (int k = 0; k < 3; ++k) { bl[k] = lo[k] + 0.23 * (hi[k] - lo[k]); bh[k] = lo[k] + 0.71 * (hi[k] - lo[k]) + 0.125 * s; }
      const MixedSolid B = boxD(bl, bh); const double vB = volume(B), d = 0.5 * (lo[0] + hi[0]) + 0.0625 * s; double n[3] = {1, 0, 0};
      double c[3], reach; detail::reachOf(m, c, reach); const MixedSolid H = toMixed(detail::halfBlock(Plane{V3(q(1), q(0), q(0)), Q::fromDouble(d)}, c, reach));
      MixedSolid below, above, I, D, U, D2, I2; std::string w;
      auto step = [&](const char* what, const MixedSolid& a, const MixedSolid& b, Op op, MixedSolid& r) { w = ownOp(a, b, op, r); if (w.empty()) { ++solved; return true; } ++refused; std::printf("    kind %d, size %g, place %d, %s: %.200s\n", kind, s, place, what, w.c_str()); return false; };
      const std::vector<prismjudge::HP> hp = {prismjudge::local(P, n, d)}, hb = prismjudge::localBox(P, bl, bh);
      if (step("below a plane", m, H, Op::Intersection, below) && step("above it", m, H, Op::Difference, above)) {
        CHECK(close(volOf(below) + volOf(above), V, worstId) < 1e-9); CHECK(close(volOf(below), judge(hp), sz.metres ? worstJudgeM : worstJudge) < eps); CHECK(volOf(below) > 0.2 * V && volOf(above) > 0.2 * V); }
      if (step("in a box", m, B, Op::Intersection, I) && step("without it", m, B, Op::Difference, D) && step("with it", m, B, Op::Union, U)) {
        CHECK(close(volOf(I) + volOf(D), V, worstId) < 1e-9); CHECK(close(volOf(U) - volOf(D), vB, worstId) < 1e-9); CHECK(close(volOf(I), judge(hb), sz.metres ? worstJudgeM : worstJudge) < eps); CHECK(volOf(I) > 0.05 * V && volOf(D) > 0.05 * V);
        if (sz.metres) { CHECK(sound(I, analyze(I).S)); CHECK(sound(D, analyze(D).S)); }
        if (step("then above the plane", D, H, Op::Difference, D2) && step("then below it", D, H, Op::Intersection, I2)) { CHECK(close(volOf(D2) + volOf(I2), volOf(D), worstId2) < 1e-8); CHECK(close(volOf(I2), judge(hp) - judge(hps(hp, hb)), sz.metres ? worstJudgeM : worstJudge) < eps); }
        // the same Boolean at the size 1, times the scale cubed (powers of two: the same plate but for where it stands)
        const double got[3] = {volOf(I) / s3, volOf(D) / s3, volOf(U) / s3};
        if (s == 1) { for (int k = 0; k < 3; ++k) unit[kind][place][k] = got[k]; have[kind][place] = true; }
        else if (!sz.metres && have[kind][place]) for (int k = 0; k < 2; ++k) { const double dd = std::fabs(got[k] - unit[kind][place][k]) / (V / s3); worstScale = std::max(worstScale, dd); CHECK(dd < 2e-8); }
      }
    } catch (const BoolError& e) { std::printf("    kind %d, size %g, place %d: %.200s\n", kind, s, place, e.what()); CHECK(false); }
  }
  std::printf("  %d Booleans on the prism's own way, %d refused; the parts add up: worst %.1e of the plate (of a second Boolean %.1e); against the judge: %.1e (the file in metres %.1e); against the size 1: %.1e\n", solved, refused, worstId, worstId2, worstJudge, worstJudgeM, worstScale);
  CHECK(refused == 0); CHECK(solved == 2 * 5 * 2 * 7);
}

// A prism with a free-form wall against a ball and a cylinder without a rational point (charts with a square root,
// generic.hpp), at the size of real parts in metres (2026-12-07). Before, every such Boolean with a ball much smaller
// than the unit stopped with "internal: no regular point found in a chart": the points at which the sense of such a
// chart is decided were fixed parts of a window that is at least half a unit wide (tests_generic: testSmallRootCharts
// has the smallest case, a cube and a ball). The same plate is made at the size 1 and at 1/64; the judges: a closed
// formula (half a ball in a cap), the identities, prisms over polygons inside and around the circle of the cylinder
// (the prism's own way, which shares nothing with the generic engine), and the volumes at the size 1 times 64^-3.
static void testPrismSmallBall() {
  std::printf("[a prism with a free-form wall against a small ball and a small cylinder without a rational point]\n");
  using namespace prismfile;
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  int n = 0, refused = 0; double worst = 0, worstScale = 0; double keep[2][8][3]; bool have[2][8]; for (auto& a : have) for (bool& b : a) b = false;
  int viaPrism = 0;
  for (int size = 0; size < 2; ++size) {
    const double u = size == 0 ? 1.0 : 1.0 / 64; const Q uq = size == 0 ? q(1) : q(1, 64); const double u3 = u * u * u;
    std::vector<std::array<double, 2>> rg = ring; for (auto& p : rg) p = {{p[0] * u, p[1] * u}};
    const std::vector<Outline> loops = {closedCubic(rg)};
    MixedSolid m; try { m = prismOf(write(loops, 0, 3 * u)); } catch (const BoolError& e) { std::printf("    the plate at the size %g: %s\n", u, e.what()); CHECK(false); continue; }
    const double V = volume(m) / u3; CHECK(near(V, 3 * area(loops) / (u * u), 1e-9));
    // a point of the outline (the spline at a third of its second span), as the wall's own curve gives it: the centres below are placed by it
    std::vector<std::array<double, 2>> pts; points(loops[0][0], 64, pts); const std::array<double, 2> w = pts[pts.size() / 5];
    auto grid = [&](double v) { return Q::fromDouble(std::round(v / u * 64) / 64) * uq; };   // (to 1/64 of u: exact at both sizes)
    const Q wx = grid(w[0]), wy = grid(w[1]);
    struct Case { const char* what; MixedSolid T; double expectI; int ngon; double cx, cy, rc; };
    const Q rb2 = uq * uq * q(3, 64), rc2 = uq * uq * q(3, 16);   // the ball: radius sqrt(3)/8 u; the cylinder: sqrt(3)/4 u
    const double rb = std::sqrt(3.0) / 8;
    const std::vector<Case> cases = {
      // known: half a ball in the upper cap, away from the wall (the plane of the cap is the plane between the two charts of the ball)
      {"a ball about a point of the cap", toMixed(BallSolid{Sphere{V3(uq * q(3, 2), uq * q(3, 2), uq * q(3)), rb2}}), 2 * PI * rb * rb * rb / 3, 0, 0, 0, 0},
      // across the free-form wall, between the caps
      {"a ball across the wall", toMixed(BallSolid{Sphere{V3(wx, wy, uq * q(3, 2)), rb2}}), -1, 0, 0, 0, 0},
      // special: across the wall and the edge of the lower cap, its middle in the plane of the cap
      {"a ball about a point of the lower cap, across the wall", toMixed(BallSolid{Sphere{V3(wx, wy, Q(0)), rb2}}), -1, 0, 0, 0, 0},
      // a cylinder along the plate's direction, across the wall, through both caps; and one that ends in the plane of the upper cap
      {"a cylinder across the wall", toMixed(CylinderSolid{Cylinder{V3(wx, wy, Q(0)), V3(q(0), q(0), q(1)), rc2}, uq * q(-1), uq * q(4)}), -1, 48, wx.toDouble(), wy.toDouble(), std::sqrt(3.0) / 4 * u},
      {"a cylinder across the wall that ends in the plane of a cap", toMixed(CylinderSolid{Cylinder{V3(wx, wy, Q(0)), V3(q(0), q(0), q(1)), rc2}, uq * q(-1), uq * q(3)}), -1, 48, wx.toDouble(), wy.toDouble(), std::sqrt(3.0) / 4 * u},
    };
    for (size_t ci = 0; ci < cases.size(); ++ci) {
      const Case& c = cases[ci]; const double vT = volume(c.T) / u3;
      try {
        const MixedSolid I = boolean(m, c.T, Op::Intersection), D = boolean(m, c.T, Op::Difference), U = boolean(m, c.T, Op::Union), D2 = boolean(c.T, m, Op::Difference); n += 4;
        const double vI = volume(I) / u3, vD = volume(D) / u3, vU = volume(U) / u3, vD2 = volume(D2) / u3;
        for (const MixedSolid* s : {&I, &D, &U, &D2}) { const MTopo t = analyze(*s); CHECK(t.closed && t.manifold); CHECK(!hasBoxedVertices(*s)); }
        CHECK(vI > 1e-6 && vI < vT * (1 - 1e-6));
        const double e1 = std::fabs(vI + vD - V), e2 = std::fabs(vU + vI - V - vT), e3 = std::fabs(vD2 + vI - vT); worst = std::max(worst, std::max(e1, std::max(e2, e3)) / V);
        CHECK(e1 < 1e-9 * V); CHECK(e2 < 1e-9 * V); CHECK(e3 < 1e-9 * V);
        if (c.expectI >= 0) { CHECK(std::fabs(vI - c.expectI) < 1e-9); if (!(std::fabs(vI - c.expectI) < 1e-9)) std::printf("    %s (size %g): common part %.12g, expected %.12g\n", c.what, u, vI, c.expectI); }
        if (c.ngon) {  // between the prisms over a polygon inside the circle and one around it (checked exactly), both through the prism's own way
          double b[2];
          for (int out = 0; out < 2; ++out) {
            const int N = c.ngon; const double R = out ? c.rc / std::cos(PI / N) * (1 + 1e-9) : c.rc * (1 - 1e-12);
            std::vector<std::pair<Q, Q>> l; for (int i = 0; i < N; ++i) l.push_back({Q::fromDouble(c.cx + R * std::cos(2 * PI * (i + 0.37) / N)), Q::fromDouble(c.cy + R * std::sin(2 * PI * (i + 0.37) / N))});
            const Q cxq = Q::fromDouble(c.cx), cyq = Q::fromDouble(c.cy);
            for (int i = 0; i < N; ++i) { const Q ax = l[(size_t)i].first - cxq, ay = l[(size_t)i].second - cyq, bx = l[(size_t)((i + 1) % N)].first - cxq, by = l[(size_t)((i + 1) % N)].second - cyq, cr = ax * by - ay * bx, dx = bx - ax, dy = by - ay;
              if (out) CHECK(cr.sign() > 0 && cr * cr > rc2 * (dx * dx + dy * dy)); else CHECK(ax * ax + ay * ay < rc2); }
            // (called by itself: boolean() takes a plate of simple numbers and low degree to the generic engine first)
            MixedSolid r; const bool took = prismBooleanWay() && prismBooleanWay()(m, toMixed(makePrism({l}, uq * q(-1), uq * q(4))), Op::Intersection, r); CHECK(took);
            b[out] = took ? volume(r) / u3 : 0; if (took) ++viaPrism;
          }
          CHECK(b[0] < vI && vI < b[1]); CHECK(b[1] - b[0] < 1e-2 * vI); if (!(b[0] < vI && vI < b[1])) std::printf("    %s (size %g): common part %.12g, not between %.12g and %.12g\n", c.what, u, vI, b[0], b[1]);
        }
        keep[size][ci][0] = vI; keep[size][ci][1] = vD; keep[size][ci][2] = vU; have[size][ci] = true;
      } catch (const BoolError& e) { ++refused; std::printf("    %s (size %g): %s: %s\n", c.what, u, e.stage.c_str(), e.what()); CHECK(false); }
    }
  }
  for (int ci = 0; ci < 8; ++ci) if (have[0][ci] && have[1][ci]) for (int k = 0; k < 3; ++k) { const double d = std::fabs(keep[0][ci][k] - keep[1][ci][k]) / std::max(1.0, keep[0][ci][k]); worstScale = std::max(worstScale, d); CHECK(d < 1e-9); }
  std::printf("  %d Booleans with a ball or a cylinder, %d refused; the identities to %.1e of the plate; the sizes 1 and 1/64 agree to %.1e; %d Booleans with polygons through the prism's own way\n", n, refused, worst, worstScale, viaPrism);
}

// --- a prism and cylinders along its axis (prism_boolean.hpp; docs/DECISIONS.md 2026-12-07 "柱 × 軸に平行な円柱") ---
// A cylinder along the axis of a placed plate: its centre (cx, cy), its radius r, from z0 to z1, all in the plate's own
// coordinates (which: the placement of prismfile::turned; the axis is the third column of its rotation, in integers).
static MixedSolid cylAlong(const prismfile::Placing& P, int which, double cx, double cy, double r, double z0, double z1) {
  static const long long AX[4][4] = {{0, 0, 1, 1}, {2, -1, 2, 3}, {1, 0, 0, 1}, {4, 0, 3, 5}};
  double c[3]; for (int k = 0; k < 3; ++k) c[k] = P.s * (P.R[k][0] * cx + P.R[k][1] * cy) + P.t[k];
  const Q len(AX[which][3]);  // (the heights exactly: a cylinder that ends on a cap ends in the cap's plane)
  return toMixed(CylinderSolid{Cylinder{V3(Q::fromDouble(c[0]), Q::fromDouble(c[1]), Q::fromDouble(c[2])), V3(Q(AX[which][0]), Q(AX[which][1]), Q(AX[which][2])), Q::fromDouble(P.s * r) * Q::fromDouble(P.s * r)}, Q::fromDouble(P.s * z0) / len, Q::fromDouble(P.s * z1) / len});
}
// The judge's cylinder: a polygon of 1024 sides with the circle's area, and the two ends (the judge knows half-spaces only).
static std::vector<prismjudge::HP> cylHP(double cx, double cy, double r, double z0, double z1) {
  const int N = 1024; std::vector<prismjudge::HP> v; const double rho = r * std::sqrt(PI / (N * std::tan(PI / N)));
  for (int i = 0; i < N; ++i) { const double a = 2 * PI * (i + 0.5) / N; prismjudge::HP h; h.n[0] = std::cos(a); h.n[1] = std::sin(a); h.n[2] = 0; h.d = h.n[0] * cx + h.n[1] * cy + rho; v.push_back(h); }
  prismjudge::HP t; t.n[0] = t.n[1] = 0; t.n[2] = 1; t.d = z1; v.push_back(t); t.n[2] = -1; t.d = -z0; v.push_back(t); return v;
}
static void testPrismCylinder() {
  std::printf("[a prism and cylinders along its axis: holes, bosses, plugs - the cylinder's wall as faces of the result]\n");
  using namespace prismfile;
  const std::vector<std::array<double, 2>> ring = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
  auto moved = [](std::vector<std::array<double, 2>> r, double s, double dx, double dy) { for (auto& p : r) p = {{p[0] * s + dx, p[1] * s + dy}}; return r; };
  const std::vector<Outline> loops = {roundedRect(-10, -8, 12, 9, 2), circleLoop(-6, -4, 1.5), slot(-7, -2, 5, 1), closedCubic(ring)};
  const double A = 22 * 17 - (4 - PI) * 4 - PI * 2.25 - (5 * 2 + PI) - area(closedCubic(ring));
  auto since = [](std::chrono::steady_clock::time_point t) { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  const auto tAll = std::chrono::steady_clock::now();
  std::vector<MixedSolid> plates; for (int which = 0; which < 4; ++which) plates.push_back(prismOf(write(loops, 0, 3, turned(which))));

  // (1) known solutions, in four placements: the volumes by formulas
  { int solved = 0; double worst = 0;
    for (int which = 0; which < 4; ++which) {
      const Placing P = turned(which); const MixedSolid& m = plates[(size_t)which]; const double V = volume(m); CHECK(near(V, 3 * A, 1e-9));
      auto Cy = [&](double cx, double cy, double r, double z0, double z1) { return cylAlong(P, which, cx, cy, r, z0, z1); };
      struct K { const char* what; double cx, cy, r, z0, z1; Op op; double want; bool swap; int faces; };  // faces: of the result (-1: not asked)
      const int F = (int)m.faces.size();
      const K ks[] = {
          {"a hole through", 9, 0, 1, -1, 4, Op::Difference, V - 3 * PI, false, F + 1}, {"the plug of that hole", 9, 0, 1, -1, 4, Op::Intersection, 3 * PI, false, 3},
          {"the plate and a pin through it", 9, 0, 1, -1, 4, Op::Union, V + 2 * PI, false, F + 4}, {"the two ends of the pin", 9, 0, 1, -1, 4, Op::Difference, 2 * PI, true, 6},
          {"a blind hole", 9, 0, 1, 1, 4, Op::Difference, V - 2 * PI, false, F + 2}, {"its plug", 9, 0, 1, 1, 4, Op::Intersection, 2 * PI, false, 3},
          {"a boss", 9, 0, 1, 1, 4, Op::Union, V + PI, false, F + 2}, {"a cavity inside", 9, 0, 1, 1, 2, Op::Difference, V - PI, false, F + 3},
          {"a hole from cap to cap, the cylinder as long as the plate is thick", 9, 0, 1, 0, 3, Op::Difference, V - 3 * PI, false, F + 1},
          {"a pin standing on the top", 9, 0, 1, 3, 5, Op::Union, V + 2 * PI, false, -1}, {"the plate without a pin standing on it", 9, 0, 1, 3, 5, Op::Difference, V, false, F},
          {"a hole over the edge of the plate", 12, 0, 1, -1, 4, Op::Difference, V - 1.5 * PI, false, F + 2}, {"the half plug", 12, 0, 1, -1, 4, Op::Intersection, 1.5 * PI, false, 4},
          {"the plate and the pin over its edge", 12, 0, 1, -1, 4, Op::Union, V + 3.5 * PI, false, -1}, {"the pin without the plate", 12, 0, 1, -1, 4, Op::Difference, 3.5 * PI, true, -1},
          {"a hole round the round hole", -6, -4, 2, -1, 4, Op::Difference, V - 3 * PI * (4 - 2.25), false, F - 3}, {"a cylinder inside the round hole", -6, -4, 1, -1, 4, Op::Difference, V, false, F},
          {"... its common part with the plate: nothing", -6, -4, 1, -1, 4, Op::Intersection, 0, false, 0},
          {"a cylinder round the whole plate: the common part", 0, 0, 40, -1, 4, Op::Intersection, V, false, F}, {"... the plate without it: nothing", 0, 0, 40, -1, 4, Op::Difference, 0, false, 0},
          {"a cylinder far away", 100, 0, 1, -1, 4, Op::Difference, V, false, F}, {"... the common part: nothing", 100, 0, 1, -1, 4, Op::Intersection, 0, false, 0}};
      for (const K& k : ks) {
        const MixedSolid T = Cy(k.cx, k.cy, k.r, k.z0, k.z1); MixedSolid r; const std::string w = k.swap ? ownOp(T, m, k.op, r) : ownOp(m, T, k.op, r);
        if (!w.empty()) { std::printf("    place %d, %s: %.200s\n", which, k.what, w.c_str()); CHECK(false); continue; }
        ++solved; const double d = std::fabs(volOf(r) - k.want) / V; worst = std::max(worst, d); CHECK(d < 1e-9);
        if (d >= 1e-9) std::printf("    place %d, %s: %.12g, by the formula %.12g\n", which, k.what, volOf(r), k.want);
        // (the faces of a cylinder that ends in a cap's plane: only where the test can say that plane exactly - not
        // turned by thirds or fifths, where the cylinder's end is 1e-16 beside the plane the reader made of the file)
        const bool flush = (k.z0 == 0 && k.z1 == 3) || k.z0 == 3;
        if (k.faces >= 0 && !(flush && (which == 1 || which == 3))) { CHECK((int)r.faces.size() == k.faces); if ((int)r.faces.size() != k.faces) std::printf("    place %d, %s: %zu faces, expected %d\n", which, k.what, r.faces.size(), k.faces); }
        if (!r.faces.empty()) CHECK(sound(r, analyze(r).S));
      }
      // a second operation on the plate with a hole
      MixedSolid D1; CHECK(ownOp(m, Cy(9, 0, 1, -1, 4), Op::Difference, D1).empty());
      const K k2[] = {{"a second hole", 9, 4, 1, -1, 4, Op::Difference, V - 6 * PI, false, F + 2}, {"the same hole once more", 9, 0, 1, -1, 4, Op::Difference, V - 3 * PI, false, F + 1},
                      {"a wider hole round the first", 9, 0, 1.5, -1, 4, Op::Difference, V - 6.75 * PI, false, F + 1}, {"what a thinner cylinder inside the hole has in common: nothing", 9, 0, 0.5, -1, 4, Op::Intersection, 0, false, 0},
                      {"the hole filled again by its own plug", 9, 0, 1, 0, 3, Op::Union, V, false, -1}, {"the hole filled by a pin longer than the plate", 9, 0, 1, -1, 4, Op::Union, V + 2 * PI, false, -1},
                      {"a second hole over the first", 9, 1, 1, -1, 4, Op::Difference, V - 3 * (PI + PI / 3 + std::sqrt(3.0) / 2), false, F + 2}};
      for (const K& k : k2) {
        MixedSolid r; const std::string w = ownOp(D1, Cy(k.cx, k.cy, k.r, k.z0, k.z1), k.op, r);
        if (!w.empty()) { std::printf("    place %d, after a hole, %s: %.200s\n", which, k.what, w.c_str()); CHECK(false); continue; }
        ++solved; const double d = std::fabs(volOf(r) - k.want) / V; worst = std::max(worst, d); CHECK(d < 1e-9);
        if (d >= 1e-9) std::printf("    place %d, after a hole, %s: %.12g, by the formula %.12g\n", which, k.what, volOf(r), k.want);
        if (k.faces >= 0) { CHECK((int)r.faces.size() == k.faces); if ((int)r.faces.size() != k.faces) std::printf("    place %d, after a hole, %s: %zu faces, expected %d\n", which, k.what, r.faces.size(), k.faces); }
        if (!r.faces.empty()) CHECK(sound(r, analyze(r).S));
      }
      if (which == 0) {  // (a box and a cut after the hole; boolean() itself goes this way)
        const double lo[3] = {7, -20, 1}, hi[3] = {20, 20, 2}; const double inBox = (5 * 17 - 2 * (4 - PI)) - PI; MixedSolid r1, r2;
        CHECK(ownOp(D1, boxD(lo, hi), Op::Intersection, r1).empty() && std::fabs(volOf(r1) - inBox) < 1e-9 * V); CHECK(ownOp(D1, boxD(lo, hi), Op::Difference, r2).empty() && std::fabs(volOf(r2) - (V - 3 * PI - inBox)) < 1e-9 * V);
        CHECK(sound(r1, analyze(r1).S)); CHECK(sound(r2, analyze(r2).S)); solved += 2;
        try { const SolidSplit s = splitByPlane(D1, Plane{V3(q(1), q(0), q(0)), Q::fromDouble(9.25)}); CHECK(std::fabs(volOf(s.below) + volOf(s.above) - (V - 3 * PI)) < 1e-9 * V); CHECK(volOf(s.above) > 0.05 * V && sound(s.above, analyze(s.above).S)); }
        catch (const BoolError& e) { std::printf("    the plate with a hole, cut through the hole: %.200s\n", e.what()); CHECK(false); }
        const unsigned long long n0 = g_engine.prism;
        try { const MixedSolid r = boolean(m, Cy(9, 0, 1, -1, 4), Op::Difference); CHECK(std::fabs(volOf(r) - (V - 3 * PI)) < 1e-9 * V); CHECK(g_engine.prism == n0 + 1); const MixedSolid rr = boolean(r, Cy(9, 4, 1, 1, 4), Op::Difference); CHECK(std::fabs(volOf(rr) - (V - 5 * PI)) < 1e-9 * V); CHECK(g_engine.prism == n0 + 2); }
        catch (const BoolError& e) { std::printf("    boolean() of the plate and a cylinder: %.200s\n", e.what()); CHECK(false); }
      }
    }
    std::printf("  known solutions: %d Booleans in four placements, worst against the formula %.1e of the plate\n", solved, worst);
  }

  // (2) positions that are refused, each with its reason; what boolean() makes of them
  { const Placing P; const MixedSolid& m = plates[0]; const double V = volume(m); int n = 0;
    auto Cy = [&](double cx, double cy, double r) { return cylAlong(P, 0, cx, cy, r, -1, 4); };
    auto refusedFor = [&](const char* what, const MixedSolid& a, const MixedSolid& b, const char* reason) {
      MixedSolid r; const std::string w = ownOp(a, b, Op::Difference, r); const bool ok = w.find("unsupported") == 0 && w.find(reason) != std::string::npos; CHECK(ok); ++n;
      if (!ok) std::printf("    %s: expected a refusal with \"%s\", got: %.200s\n", what, reason, w.empty() ? "a result" : w.c_str()); };
    refusedFor("a hole that touches the outline from inside", m, Cy(11, 0, 1), "the cylinder touches a wall of the prism");
    refusedFor("a cylinder that touches the outline from outside", m, Cy(13, 0, 1), "the cylinder touches a wall of the prism");
    refusedFor("a cylinder that touches the round hole from inside", m, Cy(-6, -4.5, 1), "the cylinder touches a wall of the prism");
    refusedFor("a cylinder that is the round hole", m, Cy(-6, -4, 1.5), "cylinder");
    refusedFor("a cylinder through a corner of the outline", m, Cy(10.75, -7, 1.25), "the cylinder passes through a corner of the outline");
    MixedSolid D1, D2, D3; CHECK(ownOp(m, Cy(9, 0, 1), Op::Difference, D1).empty()); CHECK(ownOp(m, Cy(9, 0, 1.25), Op::Difference, D2).empty());
    refusedFor("a second hole that touches the first", D1, Cy(9, 2, 1), "two cylinders touch");
    refusedFor("a second hole that touches the first from inside", D1, Cy(9, 0.5, 0.5), "two cylinders touch");
    { const double lo[3] = {8, -20, 1}, hi[3] = {20, 20, 2}; refusedFor("a box with a face that touches the hole", D1, boxD(lo, hi), "a plane of the other solid touches the cylinder"); }
    { const double lo[3] = {9.75, 1, -1}, hi[3] = {20, 20, 4}; refusedFor("a box with an edge on the hole's wall", D2, boxD(lo, hi), "lies on the cylinder"); }
    CHECK(ownOp(D2, Cy(10.5, 0, 1.25), Op::Difference, D3).empty());  // (the two circles cross in (9.75, 1) and (9.75, -1))
    { const double lo[3] = {9.75, -20, 1}, hi[3] = {20, 20, 2}; MixedSolid r; const std::string w = ownOp(D3, boxD(lo, hi), Op::Difference, r); CHECK(w.find("unsupported") == 0); ++n; if (w.find("unsupported") != 0) std::printf("    a plane through the two points where two holes cross: %.200s\n", w.empty() ? "a result" : w.c_str()); }
    { MixedSolid r; CHECK(ownOp(m, toMixed(CylinderSolid{Cylinder{V3(q(9), q(0), q(1)), V3(q(1), q(0), q(0)), q(1) / q(4)}, q(-3), q(3)}), Op::Difference, r) == "not taken"); ++n; }  // (a cylinder across the walls: the other ways)
    // boolean() falls back to the other ways: it refuses as well, or its result is the right one (the judge)
    struct K { const char* what; double cx, cy, r; }; int back = 0, solved = 0;
    for (const K& k : {K{"touching from inside", 11, 0, 1}, K{"touching from outside", 13, 0, 1}, K{"through a corner", 10.75, -7, 1.25}}) {
      try { const MixedSolid r = boolean(m, Cy(k.cx, k.cy, k.r), Op::Difference); const double want = V - prismjudge::common(loops, 0, 3, cylHP(k.cx, k.cy, k.r, -1, 4)); ++solved; CHECK(std::fabs(volOf(r) - want) < 1e-6 * V); if (!(std::fabs(volOf(r) - want) < 1e-6 * V)) std::printf("    boolean(), %s: %.10g, the judge %.10g\n", k.what, volOf(r), want); }
      catch (const BoolError& e) { ++back; CHECK(e.stage == "unsupported"); if (e.stage != "unsupported") std::printf("    boolean(), %s: %.200s\n", k.what, e.what()); }
    }
    std::printf("  refused positions: %d, each with its reason; boolean() on three of them: %d refused by every way, %d solved by another way (checked against the judge)\n", n, back, solved);
  }

  // (3) random cylinders in four placements: the parts add up, the common part against the judge (a polygon of 1024
  // sides in place of the circle); then a second cylinder, and (unturned) a box
  { unsigned long long st = 20261207ULL; auto rnd = [&] { st = st * 6364136223846793005ULL + 1442695040888963407ULL; return (double)(st >> 33) / 2147483648.0; };
    auto dy = [&](double lo, double hi) { return std::floor((lo + (hi - lo) * rnd()) * 64) / 64; };
    int solved = 0, refused = 0, solved2 = 0, refused2 = 0; double worstId = 0, worstJudge = 0, worstId2 = 0, worstJudge2 = 0;
    for (int it = 0; it < 60; ++it) {
      const int which = it % 4; const Placing P = turned(which); const MixedSolid& m = plates[(size_t)which]; const double V = volume(m);
      const double cx = dy(-12, 14), cy = dy(-10, 11), r = dy(0.5, 4); double z0 = -1, z1 = 4; if (it % 3 == 1) z0 = dy(0.25, 2.75); if (it % 3 == 2) { z0 = dy(0.25, 1.5); z1 = dy(1.75, 2.75); }
      const MixedSolid T = cylAlong(P, which, cx, cy, r, z0, z1); const std::vector<prismjudge::HP> h1 = cylHP(cx, cy, r, z0, z1); const double vT = PI * r * r * (z1 - z0), j = prismjudge::common(loops, 0, 3, h1);
      MixedSolid I, D, U; const std::string wi = ownOp(m, T, Op::Intersection, I), wd = ownOp(m, T, Op::Difference, D), wu = ownOp(m, T, Op::Union, U);
      if (!wi.empty() || !wd.empty() || !wu.empty()) { ++refused; std::printf("    random %d (place %d, centre %g %g, radius %g, from %g to %g): %.200s\n", it, which, cx, cy, r, z0, z1, (wi + wd + wu).c_str()); continue; }
      ++solved; auto close = [&](double got, double want, double& worst) { const double d = std::fabs(got - want) / V; worst = std::max(worst, d); return d; };
      CHECK(close(volOf(I) + volOf(D), V, worstId) < 1e-9); CHECK(close(volOf(U) - volOf(D), vT, worstId) < 1e-8); CHECK(close(volOf(I), j, worstJudge) < 2e-8);
      if (it % 4 == 0 || it % 5 == 0) { if (!I.faces.empty()) CHECK(sound(I, analyze(I).S)); if (!D.faces.empty()) CHECK(sound(D, analyze(D).S)); CHECK(sound(U, analyze(U).S)); }
      if (D.faces.empty()) continue;
      // a second cylinder through the result
      const double cx2 = dy(-12, 14), cy2 = dy(-10, 11), r2 = dy(0.5, 4); const MixedSolid T2 = cylAlong(P, which, cx2, cy2, r2, -1, 4); const std::vector<prismjudge::HP> h2 = cylHP(cx2, cy2, r2, -1, 4);
      MixedSolid I2, D2; const std::string w1 = ownOp(D, T2, Op::Intersection, I2), w2 = ownOp(D, T2, Op::Difference, D2);
      if (!w1.empty() || !w2.empty()) { ++refused2; std::printf("    random %d, a second cylinder (centre %g %g, radius %g): %.200s\n", it, cx2, cy2, r2, (w1 + w2).c_str()); }
      else { ++solved2; CHECK(close(volOf(I2) + volOf(D2), volOf(D), worstId2) < 1e-8); CHECK(close(volOf(I2), prismjudge::common(loops, 0, 3, h2) - prismjudge::common(loops, 0, 3, hps(h1, h2)), worstJudge2) < 2e-8); if (it % 4 == 0 && !D2.faces.empty()) CHECK(sound(D2, analyze(D2).S)); }
      if (which != 0) continue;
      // a box through the result
      const double lo[3] = {dy(-14, 4), dy(-11, 2), dy(-1, 1.25)}, hi[3] = {lo[0] + dy(3, 12), lo[1] + dy(3, 10), lo[2] + dy(1, 4)}; const MixedSolid B = boxD(lo, hi); const std::vector<prismjudge::HP> hb = prismjudge::localBox(P, lo, hi);
      MixedSolid I3, D3; const std::string w3 = ownOp(D, B, Op::Intersection, I3), w4 = ownOp(D, B, Op::Difference, D3);
      if (!w3.empty() || !w4.empty()) { ++refused2; std::printf("    random %d, a box (%g %g %g - %g %g %g): %.200s\n", it, lo[0], lo[1], lo[2], hi[0], hi[1], hi[2], (w3 + w4).c_str()); }
      else { ++solved2; CHECK(close(volOf(I3) + volOf(D3), volOf(D), worstId2) < 1e-8); CHECK(close(volOf(I3), prismjudge::common(loops, 0, 3, hb) - prismjudge::common(loops, 0, 3, hps(h1, hb)), worstJudge2) < 2e-8); }
    }
    std::printf("  random cylinders: %d of 60 solved (3 Booleans each), %d refused; the parts add up: worst %.1e of the plate; against the judge: %.1e. A second cylinder or box: %d solved, %d refused; add up %.1e, judge %.1e\n", solved, refused, worstId, worstJudge, solved2, refused2, worstId2, worstJudge2);
    CHECK(solved + refused == 60); CHECK(refused <= 2); CHECK(refused2 <= 3);
  }

  // (4) against the two other engines: a block with a free-form hole, the cylinders away from the hole. The common
  // part is then the block's with the cylinder (the exact engine for planes and cylinders); the generic engine takes
  // the prism as it is.
  { const std::vector<Outline> l2 = {Outline{line(0, 0, 16, 0), line(16, 0, 16, 8), line(16, 8, 0, 8), line(0, 8, 0, 0)}, closedCubic(moved(ring, 0.5, 2, 2))};
    const Placing P; const MixedSolid b = prismOf(write(l2, 0, 2, P)); const double Vb = volume(b); const MixedSolid block = toMixed(makeBox(q(0), q(0), q(0), q(16), q(8), q(2)));
    unsigned long long st = 77ULL; auto rnd = [&] { st = st * 6364136223846793005ULL + 1442695040888963407ULL; return (double)(st >> 33) / 2147483648.0; };
    auto dy = [&](double lo, double hi) { return std::floor((lo + (hi - lo) * rnd()) * 64) / 64; };
    int n = 0, exact = 0, generic = 0, genericRefused = 0; double worstE = 0, worstG = 0, secG = 0;
    for (int it = 0; it < 24; ++it) {
      double cx = dy(9, 17), cy = dy(-1, 9), r = dy(0.5, 3), z0 = -1, z1 = 3; if (it % 3 == 1) z0 = dy(0.25, 1.75); if (it % 3 == 2) { z0 = dy(0.25, 0.75); z1 = dy(1, 1.75); }
      if (it == 0) { cx = 12; cy = 4; r = 1.5; } if (it == 1) { cx = 16; cy = 4; r = 1.5; }
      const MixedSolid T = cylAlong(P, 0, cx, cy, r, z0, z1); MixedSolid I, D; const std::string wi = ownOp(b, T, Op::Intersection, I), wd = ownOp(b, T, Op::Difference, D);
      if (!wi.empty() || !wd.empty()) { std::printf("    block, cylinder %d (centre %g %g, radius %g): %.200s\n", it, cx, cy, r, (wi + wd).c_str()); CHECK(false); continue; }
      ++n;
      try { const double e = volOf(boolean(block, T, Op::Intersection)); ++exact; const double d1 = std::fabs(volOf(I) - e) / Vb, d2 = std::fabs(volOf(D) - (Vb - e)) / Vb; worstE = std::max(worstE, std::max(d1, d2)); CHECK(d1 < 1e-9 && d2 < 1e-9); }
      catch (const BoolError& e) { std::printf("    block, cylinder %d: the exact engine: %.160s\n", it, e.what()); }
      if (it < 12) for (int o = 0; o < 2; ++o) {
        const auto t0 = std::chrono::steady_clock::now();
        try { const double g = volOf(booleanGeneric(b, T, o ? Op::Difference : Op::Intersection)); ++generic; const double d = std::fabs(g - volOf(o ? D : I)) / Vb; worstG = std::max(worstG, d); CHECK(d < 1e-7); }
        catch (const BoolError& e) { ++genericRefused; if (e.stage != "unsupported") std::printf("    block, cylinder %d: the generic engine: %.160s\n", it, e.what()); }
        secG += since(t0);
      }
    }
    std::printf("  a block with a free-form hole, %d cylinders: against the exact engine (%d): worst %.1e of the solid; against the generic engine (%d Booleans solved, %d not, %.1f s): worst %.1e\n", n, exact, worstE, generic, genericRefused, secG, worstG);
    CHECK(n == 24); CHECK(exact >= 20); CHECK(generic >= 12);
  }

  // (5) small and far from the origin: the plate in metres and made smaller by 2^-k; the volumes by the formulas
  { struct Size { double s, tol; bool metres; }; const Size sizes[] = {{1e-3, 1e-5, true}, {std::ldexp(1.0, -3), std::ldexp(1e-6, -3), false}, {std::ldexp(1.0, -7), std::ldexp(1e-6, -7), false}, {std::ldexp(1.0, -10), std::ldexp(1e-6, -10), false}};
    int solved = 0; double worst = 0, worstM = 0;
    for (const Size& sz : sizes) for (int which : {1, 3}) {
      const double s3 = sz.s * sz.s * sz.s; const Placing P = turned(which, sz.s);
      try { const MixedSolid m = prismOf(write(loops, 0, 3, P), sz.tol); const double V = volume(m); MixedSolid D, I, D2, I2, D3;
        const bool ok = ownOp(m, cylAlong(P, which, 9, 0, 1, -1, 4), Op::Difference, D).empty() && ownOp(m, cylAlong(P, which, 9, 0, 1, 1, 4), Op::Intersection, I).empty() && ownOp(m, cylAlong(P, which, 12, 0, 1, -1, 4), Op::Difference, D2).empty() && ownOp(m, cylAlong(P, which, 12, 0, 1, -1, 4), Op::Intersection, I2).empty() && ownOp(D, cylAlong(P, which, 9, 1, 1, -1, 4), Op::Difference, D3).empty();
        CHECK(ok); if (!ok) { std::printf("    size %g, place %d: a Boolean was refused\n", sz.s, which); continue; }
        solved += 5; double& w = sz.metres ? worstM : worst; const double eps = sz.metres ? 2e-7 : 1e-9;
        auto close = [&](double got, double want) { const double d = std::fabs(got - want) / V; w = std::max(w, d); return d < eps; };
        CHECK(close(volOf(D), V - 3 * PI * s3)); CHECK(close(volOf(I), 2 * PI * s3)); CHECK(close(volOf(D2) + volOf(I2), V)); CHECK(close(volOf(I2), 1.5 * PI * s3)); CHECK(close(volOf(D3), V - 3 * (PI + PI / 3 + std::sqrt(3.0) / 2) * s3));
        if (sz.metres) { CHECK(sound(D, analyze(D).S)); CHECK(sound(D3, analyze(D3).S)); }
      } catch (const BoolError& e) { std::printf("    size %g, place %d: %.200s\n", sz.s, which, e.what()); CHECK(false); }
    }
    std::printf("  small plates far from the origin: %d Booleans, worst against the formula %.1e of the plate (the file in metres: %.1e)\n", solved, worst, worstM);
    CHECK(solved == 4 * 2 * 5);
  }

  // (6) a plate with steps (pockets, bosses, a counterbore): cylinders over its steps, against the judge
  { const std::vector<double> z = {0, 0.75, 1.5, 3, 5}; const Outline plate = roundedRect(-20, -12, 20, 12, 2);
    const std::vector<Feature> fs = {{1, circleLoop(-15, -7, 2), {}}, {2, slot(-9, -5, -7, 1.5), {}}, {3, closedCubic(moved(ring, 0.8, -2, -9)), {}}, {4, roundedRect(5, -10, 11, -5, 1), {}},
                                     {5, closedCubic(moved(ring, 1.4, -15, 1)), circleLoop(-13, 4, 1)}, {6, circleLoop(-3, 6, 3), circleAsSpline(-3, 6, 1.5)}, {7, circleLoop(7, 5, 3), closedCubic(moved(ring, 0.4, 6, 4))}, {4, closedCubic(moved(ring, 0.7, 14, -3)), {}}};
    const Stepped S = plateWith(plate, fs, z); const std::vector<int> sg = signsOf(fs); int solved = 0; double worstId = 0, worstJudge = 0;
    for (int which : {0, 1}) { const Placing P = turned(which);
      try { const MixedSolid ms = steppedOf(writeStepped(S.loops, S.caps, z, P)); const double Vs = volume(ms);
        struct K { const char* what; double cx, cy, r, z0, z1; };
        const K cs[] = {{"where the plate is plain", 16, 7, 2, -1, 6}, {"over the edge of a boss", 5, -7, 1.5, -1, 6}, {"over the edge of a pocket", -3, 9, 1, -1, 6}, {"in the counterbore", 7, 5, 2, -1, 6}, {"blind, from above", 16, 7, 2, 2, 6}, {"over a free-form boss", 16, 0, 1.5, -1, 6}};
        MixedSolid first;
        for (const K& c : cs) { const MixedSolid T = cylAlong(P, which, c.cx, c.cy, c.r, c.z0, c.z1); MixedSolid I, D;
          const std::string w1 = ownOp(ms, T, Op::Intersection, I), w2 = ownOp(ms, T, Op::Difference, D);
          if (!w1.empty() || !w2.empty()) { std::printf("    a plate with steps, place %d, a cylinder %s: %.200s\n", which, c.what, (w1 + w2).c_str()); CHECK(false); continue; }
          solved += 2; const double j = steppedCommon(S.loops, sg, z, cylHP(c.cx, c.cy, c.r, c.z0, c.z1)), d1 = std::fabs(volOf(I) + volOf(D) - Vs) / Vs, d2 = std::fabs(volOf(I) - j) / Vs;
          worstId = std::max(worstId, d1); worstJudge = std::max(worstJudge, d2); CHECK(d1 < 1e-9); CHECK(d2 < 2e-8); CHECK(sound(D, analyze(D).S));
          if (&c == &cs[0]) first = D;
        }
        if (!first.faces.empty()) {  // a second hole, over the first and over the edge of a boss
          MixedSolid I2, D2; const std::string w1 = ownOp(first, cylAlong(P, which, 14, 5.5, 1.5, -1, 6), Op::Intersection, I2), w2 = ownOp(first, cylAlong(P, which, 14, 5.5, 1.5, -1, 6), Op::Difference, D2);
          if (!w1.empty() || !w2.empty()) { std::printf("    a plate with steps, place %d, a second cylinder: %.200s\n", which, (w1 + w2).c_str()); CHECK(false); }
          else { solved += 2; const double d = std::fabs(volOf(I2) + volOf(D2) - volOf(first)) / Vs; worstId = std::max(worstId, d); CHECK(d < 1e-8);
            const double j = steppedCommon(S.loops, sg, z, cylHP(14, 5.5, 1.5, -1, 6)) - steppedCommon(S.loops, sg, z, hps(cylHP(16, 7, 2, -1, 6), cylHP(14, 5.5, 1.5, -1, 6))), dj = std::fabs(volOf(I2) - j) / Vs; worstJudge = std::max(worstJudge, dj); CHECK(dj < 2e-8); CHECK(sound(D2, analyze(D2).S)); }
        }
      } catch (const BoolError& e) { std::printf("    a plate with steps, place %d: %.200s\n", which, e.what()); CHECK(false); }
    }
    std::printf("  a plate with steps: %d Booleans with cylinders; the parts add up: worst %.1e of the plate; against the judge: %.1e\n", solved, worstId, worstJudge);
    CHECK(solved == 2 * (6 * 2 + 2));
  }
  std::printf("  (%.0f s)\n", since(tAll));
}

#include "tests_patch_revolved.inc"
#include "tests_patch_prismpair.inc"

// ---------------------------------------------------------------- a thin wall on a free-form surface that bends across its width
// The rounded corner of a tall plate, the corner written as a cubic (a wall on a patch: narrow, long, and turning a
// quarter across its width). The display mesh joined its two long sides by chords (flat: two thirds of the volume between
// the curve and its chord were missing, whatever the fineness). Now it follows the wall. The judge: the area of the outline (the
// judge's own polygons) times the height, and the part between the curve and its chord, of which only a share may be missing.
static void testThinPatchWall() {
  std::printf("[display: a thin wall on a free-form surface that bends across its width]\n");
  using namespace prismfile;
  int nCases = 0, nThin = 0; double worst[2] = {0, 0};
  for (const double r : {0.2, 0.05, 0.01, 0.004}) for (const double h : {3.0, 40.0}) {
    const double k = 0.5522847498 * r;
    const std::vector<Outline> loops = {Outline{line(0, 0, 1 - r, 0), spline(3, {{{1 - r, 0}}, {{1 - r + k, 0}}, {{1, r - k}}, {{1, r}}}), line(1, r, 1, 1), line(1, 1, 0, 1), line(0, 1, 0, 0)}};
    MixedSolid m; try { m = prismOf(write(loops, 0, h)); } catch (const BoolError& e) { std::printf("    r = %g, h = %g: %s\n", r, h, e.what()); CHECK(false); continue; }
    const double a = area(loops), v = volume(m), bulge = (0.5 * r * r - (1 - a)) * h;  // (between the curve and its chord)
    CHECK(near(v, a * h, 1e-9)); CHECK(bulge > 0.28 * r * r * h && bulge < 0.29 * r * r * h);
    const bool thin = 1.6 * r <= 0.02 * h; ++nCases; if (thin) ++nThin;
    int which = 0;
    for (int n : {24, 96}) {
      const auto before = detail::sliverStats(); const DisplayMesh d = tessellate(m, n); const auto after = detail::sliverStats();
      const double off = std::fabs(meshVolume(d) - v) / bulge; worst[which] = std::max(worst[which], off);
      CHECK(meshGaps(d) == 0);
      const bool ok = off <= (which ? 0.01 : 0.1);  // (joined by chords, as it was: 0.667 at both)
      if (!ok) std::printf("    r = %g, h = %g, %d to the turn: the mesh is off by %.4f of the part between the curve and its chord\n", r, h, n, off);
      CHECK(ok);
      if (thin) { CHECK(after[0] > before[0]); CHECK(after[1] == before[1]); }
      ++which;
    }
  }
  std::printf("  %d plates (%d with a thin wall): closed; off by at most %.4f (24 to the turn) and %.5f (96) of the part between the curve and its chord (joined by chords, as it was: 0.667)\n", nCases, nThin, worst[0], worst[1]);
}

int main() {
  if (std::getenv("GEONEL_PRISMPAIR_ONLY")) { testPrismPair(); std::printf("%s: %d checks, %d failed\n", g_fail ? "FAILED" : "ok", g_checks, g_fail); return g_fail ? 1 : 0; }  // (the tests of tests_patch_prismpair.inc alone)
  testForeignArcs(); testKnown(); testRefusals(); testCutFaces(); testRandom(); testBooleanPlanar(); testBooleanCurved(); testBooleanNurbs(); testReadBack(); testFreeform(); testRepeatedOperands(); testPointInSolid(); testStep(); testChordRimsExact(); testRhinoMade(); testRhinoMade2(); testRhinoMade3(); testRhinoMade4(); testRhinoMade5(); testRhinoMade6(); testWholeSolidIsAll(); testPrismKnown(); testPrismRefusals(); testPrismRandom(); testPrismOpsKnown(); testPrismOpsSpecial(); testPrismOpsRandom(); testPrismSecondKnown(); testPrismSecondSpecial(); testPrismNotConvex(); testPrismSecondRandom(); testSteppedKnown(); testSteppedRefusals(); testSteppedRandom(); testSteppedOpsKnown(); testSteppedOpsSpecial(); testSteppedOpsRandom(); testPrismFarSmall(); testPrismCylinder(); testPrismSmallBall(); testRevolved(); testTurnedSeams(); testFanPoints(); testDisplaySmooth(); testEdgeOnPlane(); testEdgeInFlatFace(); testFlatByFlat(); testFlatTriple(); testTrimmedRoundTrip(); testThinPatchWall(); testPrismPair();

  std::printf("%s: %d checks, %d failed\n", g_fail ? "FAILED" : "ok", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
