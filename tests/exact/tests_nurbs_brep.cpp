// tests_nurbs_brep.cpp — the faces of an arrangement on a patch and their rims (nurbs_brep.hpp).
// Referees: Euler's formula for the arrangement as a planar graph (faces = pieces - vertices + components, rings =
// faces + components - 1); Cad::countFaces; the area of every face in the (s, t) square, once from its cells and once
// as a line integral round its rings (doubles); every ring closed; every piece used once in each direction, or once on
// the rim of the square.
#include "geonel/exact/nurbs_brep.hpp"
#include "geonel/exact/nurbs_sphere.hpp"
#include "geonel/exact/nurbs_cylinder.hpp"
#include <cstdio>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const double PI = std::acos(-1.0);
static const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));

static NurbsCurve circleXZ(const Q& cx, const Q& cz, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(v3(cx + r * q(X[i]), q(0), cz + r * q(Y[i]))); w.push_back(q(W[i])); }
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

static int g_cads = 0, g_faces = 0, g_rings = 0, g_holes = 0, g_pinched = 0, g_capFaces = 0;

// the area under an arc piece between its ends (doubles): Gauss over each slab it crosses
static double under(const Cad& cad, int pc) {
  const CadPiece& c = cad.pieces[pc]; double sum = 0;
  for (int s = c.s0; s < cad.wallOf[c.vE]; ++s) {
    const CadSlab& sl = cad.slabs[s]; const int k = (int)(std::find(sl.order.begin(), sl.order.end(), pc) - sl.order.begin());
    const double a = cad.walls[s].toDouble(), b = cad.walls[s + 1].toDouble();
    for (auto [gu, wu] : npoint_detail::wallNodes()) { const double x = a + (b - a) * gu; const Q xq = Q::fromDouble(x); if (cad.walls[s].cmp(xq) >= 0 || cad.walls[s + 1].cmp(xq) <= 0) continue; sum += ncut_detail::arcHeights(cad, sl, xq)[k] * (b - a) * wu; }
  }
  return sum;
}
// every edge of the table is named by the two surfaces that it lies on (CutBrep::edgeSurfaces): the two faces that use
// the edge are faces of exactly those two surfaces
static bool edgesNamed(const CutBrep& B) {
  if ((int)B.edgeSurfaces.size() != B.edges) return false;
  std::vector<std::vector<BrepSurf>> users(B.edges);
  for (const BrepFace& f : B.faces) for (const auto& ring : f.rings) for (const BrepUse& u : ring) users[u.edge].push_back(BrepSurf{f.kind, f.owner});
  for (int e = 0; e < B.edges; ++e) {
    const auto& n = B.edgeSurfaces[e]; const auto& u = users[e];
    if (u.size() != 2 || !((u[0] == n[0] && u[1] == n[1]) || (u[0] == n[1] && u[1] == n[0]))) return false;
  }
  return true;
}

static void check(const Cad& cad) {
  PatchFaces F; try { F = patchFaces(cad); } catch (const PatchArrangeError& e) { if (std::string(e.what()).find("pinched") != std::string::npos) { ++g_pinched; return; } throw; }
  ++g_cads; g_faces += (int)F.faces.size();
  CHECK((int)F.faces.size() == cad.countFaces());
  CHECK((int)F.faces.size() == F.usedPieces - F.usedVertices + F.graphComponents);  // Euler: V - E + (F + 1) = 1 + C
  size_t rings = 0; std::vector<int> fwd(cad.pieces.size(), 0), back(cad.pieces.size(), 0); double total = 0;
  for (const PatchFace& f : F.faces) {
    rings += f.rings.size(); g_rings += (int)f.rings.size(); g_holes += (int)f.rings.size() - 1; CHECK(!f.rings.empty());
    double byRings = 0, byCells = 0;
    for (const auto& ring : f.rings) for (size_t k = 0; k < ring.size(); ++k) {
      const RingPiece& e = ring[k]; CHECK(e.to == ring[(k + 1) % ring.size()].from); (e.reversed ? back : fwd)[e.piece]++;
      const CadPiece& c = cad.pieces[e.piece]; CHECK((e.reversed ? c.vE : c.vS) == e.from);
      if (c.curve >= 0) byRings += (e.reversed ? 1 : -1) * under(cad, e.piece);  // area = - the integral of y dx round the face, counter-clockwise
    }
    for (auto [s, g] : f.cells) { const CadSlab& sl = cad.slabs[s]; const double a = cad.walls[s].toDouble(), b = cad.walls[s + 1].toDouble();
      for (auto [gu, wu] : npoint_detail::wallNodes()) { const double x = a + (b - a) * gu; const Q xq = Q::fromDouble(x); if (cad.walls[s].cmp(xq) >= 0 || cad.walls[s + 1].cmp(xq) <= 0) continue; const std::vector<double> ys = ncut_detail::arcHeights(cad, sl, xq); byCells += (ys[g + 1] - ys[g]) * (b - a) * wu; } }
    CHECK(std::fabs(byRings - byCells) < 1e-7); CHECK(byCells > 0); total += byCells;
  }
  CHECK(std::fabs(total - 1) < 1e-7);  // the faces fill the square
  CHECK((int)rings == (int)F.faces.size() + F.graphComponents - 1);
  for (size_t p = 0; p < cad.pieces.size(); ++p) CHECK(fwd[p] <= 1 && back[p] <= 1);
}

int main() {
  const V3 EX = v3(q(1), q(0), q(0));
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  auto report = [&](const char* name) { std::printf("  %-44s arrangements %d, faces %d, rings %d (holes %d), pinched %d\n", name, g_cads, g_faces, g_rings, g_holes, g_pinched); };
  std::printf("[the faces of arrangements on patches]\n");
  auto plane = [&](const NurbsSolid& s, const V3& n, const Q& d) { const PlaneSplit sp = splitByPlane(s, n, d); for (const PatchSplit& ps : sp.patches) if (!ps.inPlane) check(ps.cad); };
  auto planes2 = [&](const NurbsSolid& s, const V3& n, const Q& d, const V3& m, const Q& d2) { const PlaneSplit sp = splitByPlane(s, n, d, {{m, d2}}); for (const PatchSplit& ps : sp.patches) if (!ps.inPlane) check(ps.cad); };
  auto ball = [&](const NurbsSolid& s, const V3& c, const Q& r) { const SphereSplit sp = splitBySphere(s, Sphere{c, r * r}); for (const Cad& cad : sp.cads) check(cad); };
  auto hole = [&](const NurbsSolid& s, const Cylinder& c) { const CylinderSplit sp = splitByCylinder(s, c); for (const Cad& cad : sp.cads) check(cad); };
  plane(sph, v3(q(2), q(-1), q(2)), q(3, 2)); plane(tor, EZ, q(1, 4)); plane(tor, v3(q(1), q(2), q(5)), q(0)); plane(box, v3(q(1), q(1), q(1)), q(4)); plane(cyl, v3(q(1), q(0), q(-1)), q(0)); report("one plane");
  planes2(sph, EX, q(0), v3(q(1), q(1), q(0)), q(0)); planes2(tor, v3(q(1), q(-1), q(0)), q(0), EZ, q(1, 4)); planes2(tor, v3(q(1), q(2), q(5)), q(0), v3(q(2), q(-1), q(1)), q(1)); report("two planes");
  ball(sph, v3(q(1), q(1), q(1)), q(1)); ball(tor, v3(q(2), q(0), q(0)), q(1)); ball(tor, O, q(2)); ball(box, v3(q(1), q(3, 2), q(5, 2)), q(7, 4)); ball(box, v3(q(1), q(1), q(2)), q(1, 4)); ball(sph, v3(q(9, 10), q(6, 5), q(0)), q(1, 3)); report("a sphere (closed ovals inside a patch)");
  hole(sph, Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 4)}); hole(box, Cylinder{v3(q(0), q(3, 2), q(5, 2)), EX, q(1)}); hole(cyl, Cylinder{v3(q(0), q(0), q(1)), EX, q(1, 4)}); report("a cylinder");
  CHECK(g_holes >= 3); CHECK(g_faces >= 150);
  std::mt19937 rng(1729);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  for (int it = 0; it < 6; ++it) {
    const int nn = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < nn; ++i) { const double a = 2 * PI * i / nn; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= nn - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(nn - 1));
    const NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const NurbsSolid s = it % 2 ? extrusionSolid(c, v3(q(0), q(3), q(0))) : solidOfRevolution(c, O, EZ);
    const V3 x0 = v3(q(3) + rq(-1, 1, 4), it % 2 ? q(3, 2) : rq(-1, 1, 4), rq(-1, 1, 4)), n = v3(rq(-2, 2, 2), rq(-2, 2, 2), q(2) + rq(0, 1, 2)), m = v3(q(2) + rq(0, 1, 2), rq(-2, 2, 2), rq(-2, 2, 2));
    planes2(s, n, dot(n, x0), m, dot(m, x0)); ball(s, x0, q(1, 2) + rq(0, 1, 4));
  }
  report("6 random solids: two planes, a ball");
  // ---- one side of a plane cut as faces, edges and vertices (solids without caps)
  std::printf("[the two parts of a plane cut as closed tables of faces, edges and vertices]\n");
  { int cuts = 0, refused = 0; double worstVol = 0;
    auto cut = [&](const char* name, const NurbsSolid& s, const V3& n, const Q& d, long long wantBelow = 99, long long wantAbove = 99) {
      SectionTopology T; try { T = sectionTopology(s, n, d); } catch (const ncut_detail::Unsupported&) { ++refused; return; }
      for (int sd = -1; sd <= 1; sd += 2) {
        const CutBrep B = cutBrep(s, n, d, sd); const long long want = sd < 0 ? T.chiBelow : T.chiAbove;
        CHECK(edgesNamed(B));
        { const geonel::exact::PlaneSplit sp = splitByPlane(s, n, d); const double v = sd < 0 ? sp.volumeBelow : sp.volumeAbove; CHECK(std::fabs(B.volume - v) < 1e-7 * (1 + std::fabs(v))); worstVol = std::max(worstVol, std::fabs(B.volume - v)); }
        CHECK(B.closed); CHECK(B.chi == want); CHECK(B.shells == (sd < 0 ? T.shellsBelow : T.shellsAbove)); CHECK(B.genus == (sd < 0 ? T.genusBelow : T.genusAbove)); CHECK(B.chi == 2LL * (sd < 0 ? T.shellsBelow : T.shellsAbove) - 2 * (sd < 0 ? T.genusBelow : T.genusAbove));
        if ((sd < 0 ? wantBelow : wantAbove) != 99) { CHECK(B.chi == (sd < 0 ? wantBelow : wantAbove)); }
        int planar = 0, capFaces = 0; for (const BrepFace& f : B.faces) { planar += f.kind == 1; capFaces += f.kind == 2; CHECK(!f.rings.empty() || B.vertices.empty()); for (const auto& r : f.rings) for (size_t k = 0; k < r.size(); ++k) CHECK(r[k].to == r[(k + 1) % r.size()].from); }
        CHECK(planar == T.faces);
        if (name[0]) std::printf("  %-34s %s: vertices %zu, edges %d, faces %zu (%d in the plane), chi %lld, edges not matched %d\n", name, sd < 0 ? "below" : "above", B.vertices.size(), B.edges, B.faces.size(), planar, B.chi, B.badEdges);
        g_capFaces += capFaces;
      }
      ++cuts;
    };
    cut("sphere, slanted plane", sph, v3(q(2), q(-1), q(2)), q(3, 2), 2, 2);
    cut("sphere, level plane", sph, EZ, q(1, 2), 2, 2);
    cut("torus, level plane", tor, EZ, q(1, 4), 0, 0);
    cut("torus, plane through the axis", tor, v3(q(1), q(-1), q(0)), q(0), 2, 2);
    cut("torus, slanted plane", tor, v3(q(1), q(2), q(5)), q(0), 2, 2);
    cut("torus, plane off the hole", tor, v3(q(0), q(1), q(0)), q(9, 5), 0, 2);
    cut("torus, the middle plane", tor, EZ, q(0), 0, 0);
    std::mt19937 rng2(5040);
    auto rq2 = [&](int lo, int hi, int den) { return q((long long)(rng2() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
    for (int it = 0; it < 6; ++it) {
      const int nn = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
      for (int i = 0; i < nn; ++i) { const double a = 2 * PI * i / nn; const Q r = q(1) + rq2(-1, 1, 8) * q(1, 4);
        p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq2(0, 1, 2) + q(1, 2) : q(1)); }
      p.push_back(p[0]); w.push_back(w[0]);
      std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= nn - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(nn - 1));
      const NurbsSolid s = solidOfRevolution(NurbsCurve::make(2, k, p, w), O, EZ);
      for (int j = 0; j < 2; ++j) { V3 n = v3(rq2(-2, 2, 2), rq2(-2, 2, 2), rq2(-2, 2, 2)); n[j ? 2 : 0] = q(2) + rq2(0, 1, 2); const V3 x0 = v3(q(3) + rq2(-1, 1, 4), rq2(-1, 1, 4), rq2(-1, 1, 4)); cut("", s, n, dot(n, x0)); }
    }
    std::printf("  %d cuts in all (%d refused by sectionTopology)\n", cuts, refused); CHECK(cuts >= 14);
    // solids with caps: whole caps, caps cut by the plane (pieces of their edges and chords)
    const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
    cut("cylinder, level plane", cyl, EZ, q(1), 2, 2);
    cut("cylinder, slanted through a cap", cyl, v3(q(1), q(0), q(1)), q(2), 2, 2);
    cut("cylinder, the hoof", cyl, v3(q(1), q(0), q(-1)), q(0), 2, 2);
    cut("cylinder, plane along the axis", cyl, v3(q(3), q(1), q(0)), q(1), 2, 2);
    cut("box, slanted plane", box, v3(q(1), q(1), q(1)), q(4), 2, 2);
    cut("box, plane through both caps", box, v3(q(2), q(1), q(0)), q(3), 2, 2);
    cut("L bar, across both arms: two pieces", lbar, v3(q(1), q(1), q(0)), q(5, 2), 2, 4);
    cut("L bar, slanted", lbar, v3(q(1), q(1), q(1)), q(2), 2, 2);
    for (int it = 0; it < 6; ++it) {  // random extrusions (two caps each), planes through them
      const int nn = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
      for (int i = 0; i < nn; ++i) { const double a = 2 * PI * i / nn; const Q r = q(1) + rq2(-1, 1, 8) * q(1, 4);
        p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq2(0, 1, 2) + q(1, 2) : q(1)); }
      p.push_back(p[0]); w.push_back(w[0]);
      std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= nn - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(nn - 1));
      const NurbsSolid s = extrusionSolid(NurbsCurve::make(2, k, p, w), v3(rq2(-1, 1, 2), rq2(1, 3, 2), rq2(-1, 1, 2)));
      for (int j = 0; j < 3; ++j) { V3 n = v3(rq2(-2, 2, 2), rq2(-2, 2, 2), rq2(-2, 2, 2)); n[j] = q(2) + rq2(0, 1, 2); const V3 x0 = v3(q(3) + rq2(-1, 1, 4), q(1) + rq2(-1, 1, 4), rq2(-1, 1, 4)); try { cut("", s, n, dot(n, x0)); } catch (const ncut_detail::Unsupported&) { ++refused; } }
    }
    std::printf("  with the solids with caps: %d cuts in all, %d refused; %d faces on what is left of caps; the volumes of the tables agree with the cuts to %.1e\n", cuts, refused, g_capFaces, worstVol); CHECK(cuts >= 36); CHECK(g_capFaces >= 60);
    // refused: a cap in the cutting plane
    { bool threw = false; try { cutBrep(cyl, EZ, q(2), -1); } catch (const ncut_detail::Unsupported&) { threw = true; } CHECK(threw); } }
  // ---- the solid inside / outside a ball as a table
  std::printf("[the parts of a solid inside and outside a ball as closed tables]\n");
  { int n = 0, refused = 0;
    auto ballCut = [&](const char* name, const NurbsSolid& s, const V3& c, const Q& r, long long wantIn = 99, long long wantOut = 99) {
      for (int sd = -1; sd <= 1; sd += 2) {
        BallBrep B; try { B = ballBrep(s, Sphere{c, r * r}, sd); } catch (const ncut_detail::Unsupported& e) { ++refused; if (name[0]) std::printf("  %-36s refused: %s\n", name, e.what()); return; }
        CHECK(B.closed); CHECK(B.chi % 2 == 0); CHECK(B.chi <= 2 * (long long)B.faces.size()); CHECK(B.shells >= 1 && B.genus >= 0);
        if ((sd < 0 ? wantIn : wantOut) != 99) { CHECK(B.chi == (sd < 0 ? wantIn : wantOut)); }
        int onSphere = 0; for (const BrepFace& f : B.faces) { onSphere += f.kind == 1; for (const auto& ring : f.rings) for (size_t k = 0; k < ring.size(); ++k) CHECK(ring[k].to == ring[(k + 1) % ring.size()].from); }
        CHECK(onSphere == B.surfaceFaces);
        if (name[0]) std::printf("  %-36s %s: vertices %zu, edges %d, faces %zu (%d on the sphere), chi %lld, edges not matched %d\n", name, sd < 0 ? "inside " : "outside", B.vertices.size(), B.edges, B.faces.size(), onSphere, B.chi, B.badEdges);
      }
      ++n;
    };
    ballCut("sphere, ball: a lens", sph, v3(q(1), q(1), q(1)), q(1), 2, 2);
    ballCut("sphere, ball across the pole", sph, v3(q(1, 9), q(0), q(2)), q(3, 4), 2, 2);
    ballCut("sphere, ball on the axis", sph, v3(q(0), q(0), q(2)), q(3, 4), 2, 2);
    ballCut("sphere, ball inside: a cavity", sph, O, q(1), 2, 4);
    ballCut("torus, ball on the tube", tor, v3(q(2), q(0), q(1, 2)), q(3, 4), 2, 0);
    ballCut("torus, ball round the tube", tor, v3(q(2), q(0), q(0)), q(1), 2, 2);
    ballCut("torus, ball at the centre", tor, O, q(2), 0, 0);
    ballCut("torus, ball across the hole", tor, v3(q(1, 2), q(0), q(0)), q(9, 4), 0, 2);  // the ball holds the whole inner equator: what is inside still runs round the hole
    ballCut("box, ball on a wall", box, v3(q(2), q(3, 2), q(5, 2)), q(1), 2, 2);
    ballCut("box, ball on an edge", box, v3(q(2), q(3), q(5, 2)), q(1), 2, 2);
    ballCut("box, ball through two walls", box, v3(q(1), q(3, 2), q(5, 2)), q(5, 4), 2, 0);
    ballCut("box, ball through four walls", box, v3(q(1), q(3, 2), q(5, 2)), q(7, 4), 2, -4);  // outside: two slabs joined by four pillars - genus 3
    ballCut("box, ball inside: a cavity", box, v3(q(1), q(1), q(2)), q(1, 2), 2, 4);
    ballCut("cylinder, ball on the side", cyl, v3(q(1), q(0), q(1)), q(3, 4), 2, 2);
    ballCut("cylinder, ball across a cap", cyl, v3(q(1, 3), q(1, 4), q(2)), q(1, 2));  // refused for now
    std::mt19937 rng3(271828);
    auto rq3 = [&](int lo, int hi, int den) { return q((long long)(rng3() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
    const int before = n, refusedBefore = refused;
    for (int it = 0; it < 6; ++it) {
      const int nn = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
      for (int i = 0; i < nn; ++i) { const double a = 2 * PI * i / nn; const Q r = q(1) + rq3(-1, 1, 8) * q(1, 4);
        p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq3(0, 1, 2) + q(1, 2) : q(1)); }
      p.push_back(p[0]); w.push_back(w[0]);
      std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= nn - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(nn - 1));
      const NurbsCurve c = NurbsCurve::make(2, k, p, w);
      const NurbsSolid s = it % 2 ? extrusionSolid(c, v3(q(0), q(3), q(0))) : solidOfRevolution(c, O, EZ);
      for (int j = 0; j < 2; ++j) ballCut("", s, v3(q(3) + rq3(-1, 1, 6), it % 2 ? q(3, 2) + rq3(-1, 1, 6) * q(1, 4) : rq3(-1, 1, 6), rq3(-1, 1, 6)), q(1, 2) + rq3(0, 1, 4) * q(1, 2));
    }
    std::printf("  %d balls on known solids, %d on random solids (%d refused)\n", before, n - before, refused - refusedBefore);
    CHECK(before >= 14); CHECK(n - before >= 8); }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
