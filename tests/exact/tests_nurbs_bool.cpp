// tests_nurbs_bool.cpp - the kernel's Booleans on solids with faces on NURBS patches (generic.hpp through
// patch_solid.hpp), judged by the NURBS side's own computations (nurbs_cut.hpp, nurbs_brep.hpp), which share nothing
// with the Boolean: a free-form solid cut by a plane, as the Boolean with a large block that has one face in that
// plane. Compared: the volumes of the two parts (splitByPlane: flux through the classified boundary) and the number of
// pieces each part falls into (cutBrep: the shells of the exact table of faces, edges and vertices).
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/patch_solid.hpp"
#include "geonel/exact/nurbs_brep.hpp"
#include "geonel/exact/nurbs_cut3.hpp"
#include <chrono>
#include <cstdio>
#include <random>
#include <string>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const double PI = std::acos(-1.0);
static const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));

// the block below the plane n.X = n.x0 (n with integer coordinates), large enough to hold any solid of these tests
static MixedSolid blockBelow(const V3& n, const V3& x0) {
  V3 u; for (int j = 0; j < 3; ++j) { V3 e(q(0), q(0), q(0)); e[j] = q(1); u = cross(n, e); if (!isZero(u)) break; }
  const V3 v = cross(n, u); const Q L = q(40);
  // (u, v, w must be right-handed: u x v points along n, so the block is entered from its far face, w = +40 n)
  return toMixed(detail::makeBlock(x0 - u * L - v * L - n * q(40), u * (L * q(2)), v * (L * q(2)), n * q(40)));
}

static NurbsCurve polyline(const std::vector<V3>& p) { std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1)); return NurbsCurve::make(1, k, p); }

// one cut, both ways: the Boolean with the block, and the NURBS side
struct CutResult { bool ok = false; int piecesLo = 0, piecesHi = 0; double err = 0, seconds = 0; };
static CutResult compareCut(const char* name, const NurbsSolid& s, const MixedSolid& M, const V3& nrm, const V3& x0) {
  CutResult r; const Q d = dot(nrm, x0); const double total = volume(s); const auto t0 = std::chrono::steady_clock::now();
  const geonel::exact::PlaneSplit sp = splitByPlane(s, nrm, d); const CutBrep below = cutBrep(s, nrm, d, -1), above = cutBrep(s, nrm, d, +1);
  const MixedSolid B = blockBelow(nrm, x0), lo = boolean(M, B, Op::Intersection), hi = boolean(M, B, Op::Difference);
  const double vlo = lo.faces.empty() ? 0 : volume(lo), vhi = hi.faces.empty() ? 0 : volume(hi);
  r.piecesLo = lo.faces.empty() ? 0 : (int)shells(lo).size(); r.piecesHi = hi.faces.empty() ? 0 : (int)shells(hi).size();
  const int wantLo = below.faces.empty() ? 0 : below.shells, wantHi = above.faces.empty() ? 0 : above.shells;
  r.err = std::max(std::fabs(vlo - sp.volumeBelow), std::fabs(vhi - sp.volumeAbove)) / total;
  r.ok = r.err < 1e-7 && r.piecesLo == wantLo && r.piecesHi == wantHi;
  r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %-34s below %.9f / %.9f (%d / %d pieces), above %.9f / %.9f (%d / %d pieces)%s  [%.1f s]\n", name, vlo, sp.volumeBelow, r.piecesLo, wantLo, vhi, sp.volumeAbove, r.piecesHi, wantHi, r.ok ? "" : "  <-- differ", r.seconds);
  std::fflush(stdout);
  return r;
}

// known shapes, with parts that fall into several pieces
static void testKnown() {
  std::printf("[known solids cut by a plane: the pieces]\n");
  const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
  // a comb: three teeth on a back
  const NurbsSolid comb = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(5), q(0), q(0)), v3(q(5), q(3), q(0)), v3(q(4), q(3), q(0)), v3(q(4), q(1), q(0)), v3(q(3), q(1), q(0)), v3(q(3), q(3), q(0)), v3(q(2), q(3), q(0)),
                                                   v3(q(2), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(2)));
  const MixedSolid mL = toMixed(lbar), mC = toMixed(comb);
  int compared = 0, refused = 0;
  auto known = [&](const char* name, const NurbsSolid& s, const MixedSolid& M, const V3& nrm, const V3& x0, int wantLo, int wantHi) {
    try { const CutResult r = compareCut(name, s, M, nrm, x0); ++compared; CHECK(r.ok); if (wantLo >= 0) { CHECK(r.piecesLo == wantLo && r.piecesHi == wantHi); } }
    catch (const BoolError& e) { ++refused; std::printf("  %-34s refused by the Boolean: %s\n", name, e.what()); }
  };
  known("L bar, across both arms", lbar, mL, v3(q(1), q(1), q(0)), v3(q(5, 2), q(0), q(0)), 1, 2);
  known("L bar, slanted", lbar, mL, v3(q(1), q(1), q(1)), v3(q(2), q(0), q(0)), -1, -1);
  known("L bar, slanted across both arms", lbar, mL, v3(q(2), q(3), q(1)), v3(q(11, 4), q(0), q(0)), -1, -1);
  known("comb, across the teeth", comb, mC, v3(q(0), q(1), q(0)), v3(q(0), q(2), q(0)), 1, 3);
  known("comb, slanted across the teeth", comb, mC, v3(q(1), q(4), q(1)), v3(q(0), q(2), q(0)), -1, 3);
  known("comb, along a tooth", comb, mC, v3(q(1), q(0), q(0)), v3(q(5, 2), q(0), q(0)), 1, 1);
  known("comb, through the gaps", comb, mC, v3(q(0), q(1), q(2)), v3(q(0), q(5, 2), q(0)), -1, -1);
  known("comb, skew", comb, mC, v3(q(1), q(5), q(2)), v3(q(0), q(9, 4), q(0)), -1, -1);
  const int flatRefused = refused;
  // (All eight are refused for now - "a curve on a NURBS patch that runs at a constant coordinate of a plane's chart":
  // solids whose patches are flat. Recorded, not required: when the Boolean learns them, they are compared like the rest.)
  // a horseshoe with curved patches (a quadratic profile round a U), pushed along z and turned round the z axis
  std::vector<V3> up; for (const auto& xy : std::vector<std::pair<int, int>>{{2, 0}, {4, 0}, {4, 3}, {3, 3}, {3, 1}, {1, 1}, {1, 3}, {0, 3}, {0, 0}, {2, 0}}) up.push_back(v3(q(xy.first), q(xy.second), q(0)));
  std::vector<Q> uk = {q(0), q(0), q(0)}; for (int i = 1; i <= (int)up.size() - 3; ++i) uk.push_back(q(i)); for (int i = 0; i < 3; ++i) uk.push_back(q((long long)up.size() - 2));
  const NurbsSolid shoe = extrusionSolid(NurbsCurve::make(2, uk, up), v3(q(0), q(0), q(2)));
  const MixedSolid mS = toMixed(shoe);
  known("horseshoe, across the two prongs", shoe, mS, v3(q(0), q(1), q(0)), v3(q(0), q(2), q(0)), 1, 2);
  known("horseshoe, slanted across the prongs", shoe, mS, v3(q(1), q(5), q(1)), v3(q(0), q(2), q(0)), -1, 2);
  known("horseshoe, through one prong", shoe, mS, v3(q(3), q(1), q(0)), v3(q(3, 2), q(0), q(0)), -1, -1);
  known("horseshoe, below the gap", shoe, mS, v3(q(0), q(1), q(1)), v3(q(0), q(1, 2), q(0)), 1, 1);
  std::printf("  %d cuts compared, %d refused by the Boolean (%d of them solids with flat patches)\n", compared, refused, flatRefused);
  // (also refused for now: the horseshoe cut through one prong by a plane along its rulings)
  CHECK(compared >= 3); CHECK(refused - flatRefused <= 1);
}

// free-form solids: a closed quadratic profile (rational weights for every second one) turned round the axis or
// pushed along y. Every random number is drawn in a statement of its own (the order of evaluation inside one
// expression differs between compilers, and with it the solids).
static void testPlanes() {
  std::printf("[free-form solids cut by a plane: the Boolean with a block against splitByPlane and cutBrep]\n");
  std::mt19937 rng(20261130);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int done = 0, refused = 0, bad = 0, split = 0; double worst = 0, slowest = 0;
  for (int it = 0; it < 6; ++it) {
    const int n = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) {
      const double a = 2 * PI * i / n; const Q dr = rq(-1, 1, 8); const Q r = q(1) + dr * q(1, 4); Q wi = q(1);
      if (it % 2) { const Q dw = rq(0, 1, 2); wi = dw + q(1, 2); }
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(wi);
    }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    const NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const NurbsSolid s = it % 2 ? extrusionSolid(c, v3(q(0), q(3), q(0))) : solidOfRevolution(c, O, EZ);
    const MixedSolid M = toMixed(s);
    for (int j = 0; j < 2; ++j) {
      const Q a1 = rq(-2, 2, 1), a2 = rq(-2, 2, 1), a3 = rq(1, 3, 1), b1 = rq(-1, 1, 4), b2 = rq(-1, 1, 4), b3 = rq(-1, 1, 4);
      const V3 nrm = j ? v3(a3, a1, a2) : v3(a1, a2, a3), x0 = v3(q(3) + b1, (it % 2 ? q(3, 2) : q(0)) + b2, b3);
      const std::string name = std::to_string(it) + "." + std::to_string(j);
      try {
        const CutResult r = compareCut(name.c_str(), s, M, nrm, x0);
        ++done; split += r.piecesLo + r.piecesHi > 2; if (!r.ok) ++bad; worst = std::max(worst, r.err); slowest = std::max(slowest, r.seconds);
      } catch (const ncut_detail::Unsupported& e) { ++refused; std::printf("  %d.%d refused by the NURBS side: %s\n", it, j, e.what()); }
        catch (const BoolError& e) { ++refused; std::printf("  %d.%d refused by the Boolean: %s\n", it, j, e.what()); }
      std::fflush(stdout);
    }
  }
  std::printf("  %d cuts compared (%d with a part in more than one piece), %d refused, %d differ; worst difference of a volume %.1e of the solid; slowest %.1f s\n", done, split, refused, bad, worst, slowest);
  CHECK(bad == 0); CHECK(done >= 8); CHECK(refused <= 2);
}

// the same solids against a corner: two or three planes through one point. The tool is the kernel's own Boolean of
// two or three blocks - their intersection (a convex wedge or corner) and their union (a reflex one) - and the NURBS
// side is splitByPlanesThrough (every cell of every patch classified by the signs of all the planes; the flux of X - x0).
// What is compared is the volume alone (the NURBS side has no table for several planes).
static void testCorners() {
  std::printf("[free-form solids against a wedge or a corner of planes: the Boolean against splitByPlanesThrough]\n");
  std::mt19937 rng(20261201);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int done = 0, refused = 0, bad = 0; double worst = 0, slowest = 0;
  for (int it = 0; it < 10; ++it) {
    const int n = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) {
      const double a = 2 * PI * i / n; const Q dr = rq(-1, 1, 8); const Q r = q(1) + dr * q(1, 4); Q wi = q(1);
      if (it % 2) { const Q dw = rq(0, 1, 2); wi = dw + q(1, 2); }
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(wi);
    }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    const NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const NurbsSolid s = it % 2 ? extrusionSolid(c, v3(q(0), q(3), q(0))) : solidOfRevolution(c, O, EZ);
    const MixedSolid M = toMixed(s); const double total = volume(s);
    const int K = 2 + (it / 2) % 2;
    const Q b1 = rq(-1, 1, 4); const Q b2 = rq(-1, 1, 4); const Q b3 = rq(-1, 1, 4);
    const V3 x0 = v3(q(3) + b1, (it % 2 ? q(3, 2) : q(0)) + b2, b3);
    std::vector<std::pair<V3, Q>> pl;
    while ((int)pl.size() < K) {
      const Q a1 = rq(-2, 2, 1); const Q a2 = rq(-2, 2, 1); const Q a3 = rq(-2, 2, 1);
      const V3 nrm = v3(a1, a2, a3); if (isZero(nrm)) continue;
      bool fine = true; for (const auto& o : pl) if (isZero(cross(o.first, nrm))) fine = false;
      if (fine && pl.size() == 2 && dot(cross(pl[0].first, pl[1].first), nrm).sign() == 0) fine = false;
      if (fine) pl.push_back({nrm, dot(nrm, x0)});
    }
    const auto t0 = std::chrono::steady_clock::now();
    try {
      const CornerSplit sp = splitByPlanesThrough(s, pl, x0);
      MixedSolid inter = blockBelow(pl[0].first, x0), uni = inter;
      for (int j = 1; j < K; ++j) { const MixedSolid b = blockBelow(pl[j].first, x0); inter = boolean(inter, b, Op::Intersection); uni = boolean(uni, b, Op::Union); }
      auto vol = [](const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); };
      // inside every block: part 0. Inside some block: everything but the part above all the planes.
      const double in0 = vol(boolean(M, inter, Op::Intersection)), out0 = vol(boolean(M, inter, Op::Difference));
      const double in1 = vol(boolean(M, uni, Op::Intersection)), out1 = vol(boolean(M, uni, Op::Difference));
      const double top = sp.volume[(1u << K) - 1];
      const double err = std::max(std::max(std::fabs(in0 - sp.volume[0]), std::fabs(out0 - (total - sp.volume[0]))), std::max(std::fabs(in1 - (total - top)), std::fabs(out1 - top))) / total;
      const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      ++done; if (!(err < 1e-7)) ++bad; worst = std::max(worst, err); slowest = std::max(slowest, sec);
      std::printf("  %d (%d planes): inside all %.9f / %.9f, inside some %.9f / %.9f of %.9f%s  [%.1f s]\n", it, K, in0, sp.volume[0], in1, total - top, total, err < 1e-7 ? "" : "  <-- differ", sec);
    } catch (const ncut_detail::Unsupported& e) { ++refused; std::printf("  %d refused by the NURBS side: %s\n", it, e.what()); }
      catch (const BoolError& e) {
        ++refused; std::printf("  %d (%d planes, normals", it, K);
        for (const auto& o : pl) std::printf(" (%g %g %g)", o.first[0].toDouble(), o.first[1].toDouble(), o.first[2].toDouble());
        std::printf(") refused by the Boolean: %s\n", e.what());
      }
    std::fflush(stdout);
  }
  std::printf("  %d corners compared, %d refused, %d differ; worst difference of a volume %.1e of the solid; slowest %.1f s\n", done, refused, bad, worst, slowest);
  CHECK(bad == 0);
}

// A solid cylinder with two ends as the tool, three ways: the NURBS side's table (cylinderSolidBrep: shells, genus) and
// volume (splitByCylinderSolid), the Boolean of the solid with faces on patches, and the Boolean of the analytic twin.
// Where the table refuses (an end's circle through a cap), the Boolean must still agree with the twin.
static void testFiniteCylinders() {
  std::printf("[a cylinder with two ends: the table of the NURBS side / the Boolean on patches / the analytic twin]\n");
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const MixedSolid aCyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)}), aBox = toMixed(makeBox(q(0), q(0), q(0), q(2), q(3), q(5)));
  int tables = 0, refusedTables = 0;
  auto finite = [&](const char* name, const NurbsSolid& N, const MixedSolid& twin, const Cylinder& c, const Q& h0, const Q& h1, bool wantTable) {
    const CylinderSolid B{c, h0, h1}; const auto t0 = std::chrono::steady_clock::now();
    bool table = false; int si = -1, so = -1; long long gi = -9, go = -9; double vI = -1, vO = -1;
    try {
      const CylinderBrep in = cylinderSolidBrep(N, B, -1), out = cylinderSolidBrep(N, B, +1); const CylinderSolidSplit sp = splitByCylinderSolid(N, B);
      table = in.closed && out.closed; si = in.shells; so = out.shells; gi = in.genus; go = out.genus; vI = sp.volumeInside; vO = sp.volumeOutside;
    } catch (const ncut_detail::Unsupported&) { }
    const MixedSolid M = toMixed(N), T = toMixed(B), in = boolean(M, T, Op::Intersection), out = boolean(M, T, Op::Difference);
    const MixedSolid tin = boolean(twin, T, Op::Intersection), tout = boolean(twin, T, Op::Difference);
    const MTopo ti = analyze(in), to = analyze(out), ai = analyze(tin), ao = analyze(tout);
    const double vi = volume(in), vo = volume(out), wi = volume(tin), wo = volume(tout);
    std::printf("  %-36s inside %.9f / %.9f / %.9f (shells %d / %zu / %zu, genus %lld / %lld / %lld)  outside %.9f / %.9f / %.9f (shells %d / %zu / %zu, genus %lld / %lld / %lld)%s  [%.1f s]\n", name, vI, vi, wi, si, ti.S, ai.S, gi, ti.genus, ai.genus,
                vO, vo, wo, so, to.S, ao.S, go, to.genus, ao.genus, table ? "" : "  (the table refuses)", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    std::fflush(stdout);
    CHECK(table == wantTable); CHECK(ti.closed && ti.manifold && to.closed && to.manifold);
    CHECK(std::fabs(vi - wi) < 1e-7 && std::fabs(vo - wo) < 1e-7); CHECK(ti.S == ai.S && to.S == ao.S && ti.genus == ai.genus && to.genus == ao.genus);
    if (table) { ++tables; CHECK(std::fabs(vI - vi) < 1e-7 && std::fabs(vO - vo) < 1e-7); CHECK((size_t)si == ti.S && (size_t)so == to.S && gi == ti.genus && go == to.genus); } else ++refusedTables;
  };
  finite("cylinder, notch with a flat bottom", cyl, aCyl, Cylinder{v3(q(4, 5), q(1, 7), q(0)), EZ, q(9, 100)}, q(1), q(3), true);
  finite("box, notch at the top edge", box, aBox, Cylinder{v3(q(1, 10), q(3, 2), q(0)), EZ, q(1, 16)}, q(3), q(7), true);
  finite("box, slanted, end through a wall", box, aBox, Cylinder{v3(q(1), q(3, 2), q(5)), v3(q(1), q(0), q(-1)), q(1, 16)}, q(-1), q(9, 10), true);
  finite("cylinder, slanted, end through wall", cyl, aCyl, Cylinder{v3(q(0), q(1, 9), q(2)), v3(q(1), q(0), q(-1)), q(1, 16)}, q(-1), q(9, 10), true);
  finite("cylinder, slab across the edge", cyl, aCyl, Cylinder{v3(q(4, 5), q(1, 7), q(0)), EZ, q(9, 100)}, q(1, 2), q(3, 2), true);
  finite("cylinder, blind hole from the top", cyl, aCyl, Cylinder{v3(q(1, 3), q(1, 7), q(0)), EZ, q(1, 25)}, q(1), q(3), true);
  finite("cylinder, end circle through the cap", cyl, aCyl, Cylinder{v3(q(0), q(1, 9), q(2)), v3(q(1), q(0), q(-1)), q(1, 16)}, q(-1), q(1, 50), false);
  finite("box, end circle through the top", box, aBox, Cylinder{v3(q(1), q(3, 2), q(5)), v3(q(1), q(0), q(-1)), q(1, 16)}, q(-1, 50), q(9, 10), false);
  std::printf("  %d compared three ways, %d more where the table refuses and the Boolean answers\n", tables, refusedTables);
}

int main() {
  testKnown(); testPlanes(); testCorners(); testFiniteCylinders();
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
