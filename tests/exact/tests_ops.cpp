// tests_ops.cpp — the operations around the Boolean (ops.hpp): point location, shells and pieces, cutting by a plane,
// sections. Known answers, degenerate positions, and an independent referee (volumes that must add up; the same cut
// made by a Boolean with a box).
#include "geonel/exact/ops.hpp"
#include <cstdio>
#include <chrono>
#include <cstdlib>
#include <random>
#ifdef _WIN32  // (the Windows C runtime has no setenv / unsetenv; std::getenv reads what _putenv_s writes, and an empty value removes the name)
static inline int setenv(const char* k, const char* v, int) { return _putenv_s(k, v); }
static inline int unsetenv(const char* k) { return _putenv_s(k, ""); }
#endif
using namespace geonel::exact;
static int g_checks = 0, g_fail = 0;
#define CHECK(c) do { ++g_checks; if (!(c)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #c); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
static const V3 O3(q(0), q(0), q(0)), EX(q(1), q(0), q(0)), EY(q(0), q(1), q(0)), EZ(q(0), q(0), q(1));
static MixedSolid boxM(Q x0, Q x1, Q y0, Q y1, Q z0, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); }
static MixedSolid cylM(V3 c, V3 a, Q r2, Q h0, Q h1) { return toMixed(CylinderSolid{Cylinder{c, a, r2}, h0, h1}); }
static MixedSolid ballM(V3 c, Q r2) { return toMixed(BallSolid{Sphere{c, r2}}); }
static bool near(double a, double b, double tol) { return std::fabs(a - b) <= tol * (1 + std::fabs(b)); }
static bool refused(const MixedSolid& m, const V3& p, const char* stage) { try { pointInSolid(m, p); } catch (const BoolError& e) { return e.stage == stage; } return false; }

static void testPoint() {
  std::printf("[where a point lies]\n");
  MixedSolid B = boxM(q(0), q(4), q(0), q(4), q(0), q(2));
  CHECK(pointInSolid(B, V3(q(1), q(1), q(1))) == 1 && pointInSolid(B, V3(q(5), q(1), q(1))) == -1 && pointInSolid(B, V3(q(1), q(1), q(-1, 1000))) == -1);
  CHECK(refused(B, V3(q(1), q(1), q(0)), "degenerate") && refused(B, V3(q(0), q(0), q(0)), "degenerate") && refused(B, V3(q(4), q(2), q(1)), "degenerate"));
  // a drilled, countersunk plate with a spherical dimple and a ring groove: points in the material and in every hollow
  MixedSolid P = boxM(q(0), q(16), q(0), q(4), q(0), q(1));
  P = boolean(P, cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(2)), Op::Difference);
  P = boolean(P, toMixed(ConeSolid{Cone{V3(q(6), q(2), q(-1, 2)), EZ, q(1)}, q(0), q(3)}), Op::Difference);
  P = boolean(P, ballM(V3(q(10), q(2), q(3, 2)), q(1)), Op::Difference);
  MixedSolid G = boolean(P, toMixed(TorusSolid{Torus{V3(q(14), q(2), q(1)), EZ, q(1), q(1, 3)}}), Op::Difference);
  CHECK(pointInSolid(P, V3(q(4), q(2), q(1, 2))) == 1 && pointInSolid(P, V3(q(2), q(2), q(1, 2))) == -1 && pointInSolid(P, V3(q(2), q(13, 4), q(1, 2))) == 1);
  CHECK(pointInSolid(P, V3(q(6), q(2), q(1, 2))) == -1 && pointInSolid(P, V3(q(6), q(3), q(1, 4))) == 1 && pointInSolid(P, V3(q(6), q(3), q(9, 10))) == -1);
  CHECK(pointInSolid(P, V3(q(10), q(2), q(3, 4))) == -1 && pointInSolid(P, V3(q(10), q(2), q(1, 4))) == 1);
  CHECK(refused(P, V3(q(3), q(2), q(1, 2)), "degenerate"));   // on the wall of the hole
  CHECK(refused(P, V3(q(3), q(2), q(5)), "degenerate"));      // on the cylinder, far beyond its face: refused as well (said so in ops.hpp)
  CHECK(refused(G, V3(q(4), q(2), q(1, 2)), "unsupported"));  // a face cut out of a torus
  // a whole torus and a whole sphere
  MixedSolid T = toMixed(TorusSolid{Torus{O3, EZ, q(2), q(1, 2)}});
  CHECK(pointInSolid(T, V3(q(2), q(0), q(0))) == 1 && pointInSolid(T, O3) == -1 && pointInSolid(T, V3(q(2), q(0), q(1))) == -1);
  CHECK(pointInSolid(ballM(O3, q(2)), V3(q(1), q(1, 2), q(1, 2))) == 1 && pointInSolid(ballM(O3, q(2)), V3(q(1), q(1), q(1))) == -1);
  // against a grid of points: the count inside approximates the volume
  int in = 0, n = 0;
  for (int i = 0; i < 40; ++i) for (int j = 0; j < 10; ++j) for (int k = 0; k < 5; ++k) { ++n; in += pointInSolid(P, V3(q(2 * i + 1, 5) + q(1, 97), q(2 * j + 1, 5) + q(1, 89), q(2 * k + 1, 10) + q(1, 83))) > 0; }
  const double vg = 64.0 * in / n;
  std::printf("  plate: volume %.4f, from %d grid points %.4f\n", volume(P), n, vg);
  CHECK(std::fabs(vg - volume(P)) < 0.03 * volume(P));
}

static void testPieces() {
  std::printf("[shells and pieces]\n");
  // two separate boxes as one solid; a box with two cavities; a box inside the cavity of another
  MixedSolid two = boolean(boxM(q(0), q(1), q(0), q(1), q(0), q(1)), boxM(q(3), q(5), q(0), q(1), q(0), q(1)), Op::Union);
  CHECK(shells(two).size() == 2 && pieces(two).size() == 2);
  { auto ps = pieces(two); double a = volume(ps[0]), b = volume(ps[1]); CHECK(near(std::min(a, b), 1, 1e-12) && near(std::max(a, b), 2, 1e-12) && analyze(ps[0]).closed && analyze(ps[1]).closed); }
  MixedSolid big = boxM(q(-5), q(5), q(-5), q(5), q(-5), q(5));
  MixedSolid hollow = boolean(boolean(big, boxM(q(-4), q(-2), q(-1), q(1), q(-1), q(1)), Op::Difference), ballM(V3(q(2), q(0), q(0)), q(1)), Op::Difference);
  CHECK(shells(hollow).size() == 3 && pieces(hollow).size() == 1 && near(volume(pieces(hollow)[0]), 1000 - 8 - 4 * PI / 3, 1e-9));
  // a shell inside a shell inside a shell: box with a cavity, and a smaller box floating in the cavity, with a cavity of its own
  MixedSolid outer = boolean(big, boxM(q(-3), q(3), q(-3), q(3), q(-3), q(3)), Op::Difference);
  MixedSolid inner = boolean(boxM(q(-2), q(2), q(-2), q(2), q(-2), q(2)), boxM(q(-1), q(1), q(-1), q(1), q(-1), q(1)), Op::Difference);
  MixedSolid nest = boolean(outer, inner, Op::Union);
  CHECK(analyze(nest).closed && shells(nest).size() == 4);
  { auto ps = pieces(nest); CHECK(ps.size() == 2);
    if (ps.size() == 2) { double a = volume(ps[0]), b = volume(ps[1]); CHECK(near(std::max(a, b), 1000 - 216, 1e-12) && near(std::min(a, b), 64 - 8, 1e-12) && shells(ps[0]).size() == 2 && shells(ps[1]).size() == 2); } }
  // the pieces add up, and every piece is closed: a plate cut into three by two slots
  MixedSolid plate = boxM(q(0), q(9), q(0), q(3), q(0), q(1));
  MixedSolid cut3 = boolean(boolean(plate, boxM(q(2), q(3), q(-1), q(4), q(-1), q(2)), Op::Difference), cylM(V3(q(6), q(3, 2), q(0)), EZ, q(4), q(-1), q(2)), Op::Difference);
  { auto ps = pieces(cut3); double sum = 0; bool closed = true; for (auto& s : ps) { sum += volume(s); closed = closed && analyze(s).closed; }
    std::printf("  a plate cut by a slot and a wide hole: %zu pieces\n", ps.size());
    CHECK(ps.size() == 3 && closed && near(sum, volume(cut3), 1e-12)); }
  // a cavity without a rational point: refused, not guessed
  MixedSolid odd = boolean(big, ballM(O3, q(2)), Op::Difference);  // radius sqrt(2)
  bool refusedOdd = false; try { pieces(odd); } catch (const BoolError& e) { refusedOdd = e.stage == "unsupported"; }
  CHECK(refusedOdd);
}

static void testSplit() {
  std::printf("[cutting by a plane]\n");
  MixedSolid B = boxM(q(0), q(4), q(0), q(4), q(0), q(2));
  // an axis plane: against the Boolean with a box
  { SolidSplit s = splitByPlane(B, Plane{EX, q(1)});
    CHECK(near(volume(s.below), 8, 1e-12) && near(volume(s.above), 24, 1e-12) && analyze(s.below).closed && analyze(s.above).closed && s.below.faces.size() == 6 && s.above.faces.size() == 6); }
  // a slanted plane through the box: a prism and its rest (x + y <= 2: a triangle of area 2 times the height 2)
  { SolidSplit s = splitByPlane(B, Plane{V3(q(1), q(1), q(0)), q(2)});
    CHECK(near(volume(s.below), 4, 1e-12) && near(volume(s.above), 28, 1e-12) && s.below.faces.size() == 5 && s.above.faces.size() == 7); }
  // a plane in general position (normal (1, 2, 3)) through a ball: a cap of height h has the volume pi h^2 (3 r - h) / 3
  { const double r = 2, dist = 1 / std::sqrt(14.0), h = r - dist;
    SolidSplit s = splitByPlane(ballM(O3, q(4)), Plane{V3(q(1), q(2), q(3)), q(1)});
    const double cap = PI * h * h * (3 * r - h) / 3;
    std::printf("  ball cut by x + 2y + 3z = 1: %.9f above (cap, expected %.9f), %.9f below\n", volume(s.above), cap, volume(s.below));
    CHECK(near(volume(s.above), cap, 1e-9) && near(volume(s.below), 32 * PI / 3 - cap, 1e-9) && analyze(s.above).closed && analyze(s.below).closed); }
  // planes that miss, touch a face, and contain a face: one part is the solid, the other is empty
  for (const Plane& pl : {Plane{EZ, q(5)}, Plane{EZ, q(2)}}) { SolidSplit s = splitByPlane(B, pl); CHECK(near(volume(s.below), 32, 1e-12) && s.above.faces.empty()); }
  { SolidSplit s = splitByPlane(B, Plane{EZ, q(0)}); CHECK(s.below.faces.empty() && near(volume(s.above), 32, 1e-12)); }
  // through an edge and through a vertex only
  { SolidSplit s = splitByPlane(B, Plane{V3(q(1), q(1), q(0)), q(0)}); CHECK(s.below.faces.empty() && near(volume(s.above), 32, 1e-12)); }
  { SolidSplit s = splitByPlane(B, Plane{V3(q(1), q(-1), q(0)), q(0)}); CHECK(near(volume(s.below), 16, 1e-12) && near(volume(s.above), 16, 1e-12)); }
  // a plate with features, cut along and across; cut again; the parts add up every time
  MixedSolid P = boxM(q(0), q(12), q(0), q(4), q(0), q(1));
  P = boolean(P, cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(2)), Op::Difference);
  P = boolean(P, toMixed(ConeSolid{Cone{V3(q(6), q(2), q(-1, 2)), EZ, q(1)}, q(0), q(3)}), Op::Difference);
  P = boolean(P, ballM(V3(q(10), q(2), q(3, 2)), q(1)), Op::Difference);
  const double vP = volume(P);
  for (const Plane& pl : {Plane{EY, q(2)}, Plane{EX, q(6)}, Plane{V3(q(1), q(3), q(0)), q(12)}, Plane{V3(q(1), q(1), q(5)), q(10)}, Plane{V3(q(2), q(-1), q(1)), q(3)}}) {
    SolidSplit s = splitByPlane(P, pl);
    const bool ok = near(volume(s.below) + volume(s.above), vP, 1e-9) && analyze(s.below).closed && analyze(s.above).closed && meshGaps(tessellate(s.below, 24)) == 0 && meshGaps(tessellate(s.above, 24)) == 0;
    CHECK(ok);
    // a second cut of the lower part, at a right angle to the first where possible
    SolidSplit t = splitByPlane(s.below, Plane{EX, q(4)});
    CHECK(near(volume(t.below) + volume(t.above), volume(s.below), 1e-9) && analyze(t.below).closed && analyze(t.above).closed);
  }
  // cut by closed curved tools: a cylinder through the plate, a ball in its corner, a ring; the inside is a known volume
  { SolidSplit s = splitBySolid(B, cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(3))); CHECK(near(volume(s.below), 2 * PI, 1e-9) && near(volume(s.above), 32 - 2 * PI, 1e-9) && analyze(s.below).closed && analyze(s.above).closed && pieces(s.above).size() == 1); }
  { SolidSplit s = splitBySolid(B, ballM(O3, q(1))); CHECK(near(volume(s.below), PI / 6, 1e-9) && near(volume(s.above), 32 - PI / 6, 1e-9)); }
  { SolidSplit s = splitBySolid(boxM(q(-3), q(3), q(-3), q(3), q(-1, 4), q(1, 4)), toMixed(TorusSolid{Torus{O3, EZ, q(2), q(1, 2)}}));
    const double vin = 2 * PI * 2 * 2 * (0.25 * std::asin(0.5) + 0.25 * std::sqrt(0.1875));
    CHECK(near(volume(s.below), vin, 1e-7) && near(volume(s.above), 18 - vin, 1e-7) && meshGaps(tessellate(s.below, 24)) == 0); }
  { SolidSplit s = splitBySolid(B, boxM(q(10), q(11), q(0), q(1), q(0), q(1))); CHECK(s.below.faces.empty() && near(volume(s.above), 32, 1e-12)); }  // a tool that misses
  // a torus cut through its axis and across it
  MixedSolid T = toMixed(TorusSolid{Torus{O3, EZ, q(2), q(1, 2)}}); const double vT = 2 * PI * PI * 2 * 0.25;
  { SolidSplit s = splitByPlane(T, Plane{EX, q(0)}); CHECK(near(volume(s.below), vT / 2, 1e-7) && near(volume(s.above), vT / 2, 1e-7) && pieces(s.below).size() == 1); }
  { SolidSplit s = splitByPlane(T, Plane{EZ, q(0)}); CHECK(near(volume(s.below), vT / 2, 1e-7) && near(volume(s.above), vT / 2, 1e-7)); }
}

static void testSection() {
  std::printf("[sections]\n");
  MixedSolid B = boxM(q(0), q(4), q(0), q(4), q(0), q(2));
  { Section s = sectionByPlane(B, Plane{EZ, q(1)}); CHECK(s.regions == 1 && s.holes == 0 && near(s.area, 16, 1e-12)); }
  { Section s = sectionByPlane(B, Plane{V3(q(1), q(1), q(0)), q(4)}); CHECK(s.regions == 1 && near(s.area, 2 * std::sqrt(32.0), 1e-12)); }  // the diagonal: 4 sqrt 2 by 2
  { Section s = sectionByPlane(B, Plane{EZ, q(5)}); CHECK(s.regions == 0 && s.area == 0); }
  // a ball: a disc of radius sqrt(r^2 - dist^2)
  { Section s = sectionByPlane(ballM(O3, q(4)), Plane{V3(q(1), q(2), q(3)), q(1)}); const double a = PI * (4 - 1.0 / 14);
    std::printf("  ball: section area %.6f, expected %.6f\n", s.area, a); CHECK(s.regions == 1 && near(s.area, a, 2e-3)); }
  // a torus through its axis: two discs; across it: a ring (one region with a hole)
  MixedSolid T = toMixed(TorusSolid{Torus{O3, EZ, q(2), q(1, 2)}});
  { Section s = sectionByPlane(T, Plane{EX, q(0)}); CHECK(s.regions == 2 && s.holes == 0 && near(s.area, 2 * PI * 0.25, 5e-3)); }
  { Section s = sectionByPlane(T, Plane{EZ, q(0)}); CHECK(s.regions == 1 && s.holes == 1 && near(s.area, PI * (6.25 - 2.25), 5e-3)); }
  // a drilled plate cut across the hole: two rectangles; along the plate above nothing: the outline with a round hole
  MixedSolid P = boolean(boxM(q(0), q(4), q(0), q(4), q(0), q(1)), cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(2)), Op::Difference);
  { Section s = sectionByPlane(P, Plane{EY, q(2)}); CHECK(s.regions == 2 && near(s.area, 2, 1e-9)); }
  { Section s = sectionByPlane(P, Plane{EZ, q(1, 2)}); CHECK(s.regions == 1 && s.holes == 1 && near(s.area, 16 - PI, 2e-3)); }
}

// the faces of a solid that lie in a plane with the given normal direction (as a sheet), or all its curved faces
static MixedSolid facesAlong(const MixedSolid& m, const V3& n) {
  std::vector<int> f; for (size_t i = 0; i < m.faces.size(); ++i) if (m.faces[i].planar && isZero(cross(m.faces[i].pl.n, n)) && dot(m.faces[i].pl.n, n).sign() > 0) f.push_back((int)i);
  return sheetOfFaces(m, f);
}
static MixedSolid curvedFaces(const MixedSolid& m) { std::vector<int> f; for (size_t i = 0; i < m.faces.size(); ++i) if (!m.faces[i].planar) f.push_back((int)i); return sheetOfFaces(m, f); }
static std::vector<double> volumesOf(const std::vector<MixedSolid>& ps) { std::vector<double> v; for (const auto& p : ps) v.push_back(volume(p)); std::sort(v.begin(), v.end()); return v; }
static bool allClosed(const std::vector<MixedSolid>& ps) { for (const auto& p : ps) if (!analyze(p).closed || meshGaps(tessellate(p, 24)) != 0) return false; return true; }

// Cutting by a sheet (faces without a solid behind them). Known answers; sheets that end inside the solid (slits);
// sheets of two parts; and, as a referee, the same cut made by a plane (splitByPlane) or a closed tool (splitBySolid).
static void testSheet() {
  std::printf("[cutting by a sheet]\n");
  MixedSolid B = boxM(q(0), q(4), q(0), q(4), q(0), q(2));
  const V3 NX(q(-1), q(0), q(0)), NY(q(0), q(-1), q(0));
  // a rectangle right through: two boxes
  { auto ps = splitBySheet(B, facesAlong(boxM(q(1), q(9), q(-3), q(7), q(-3), q(5)), NX)); auto v = volumesOf(ps);
    CHECK(ps.size() == 2 && near(v[0], 8, 1e-12) && near(v[1], 24, 1e-12) && allClosed(ps) && ps[0].faces.size() == 6 && ps[1].faces.size() == 6); }
  // a rectangle that ends inside: a slit. One piece; the slit is there as two faces back to back (and one face of the box is cut by it)
  { MixedSolid cut = sheetIntoSolid(B, facesAlong(boxM(q(1), q(9), q(1), q(7), q(-3), q(5)), NX));
    CHECK(analyze(cut).closed && cut.faces.size() == 9 && shells(cut).size() == 1 && near(volume(cut), 32, 1e-12));
    auto ps = splitBySheet(B, facesAlong(boxM(q(1), q(9), q(1), q(7), q(-3), q(5)), NX)); CHECK(ps.size() == 1 && near(volume(ps[0]), 32, 1e-12)); }
  // a rectangle wholly inside: a slit that touches nothing (a shell of its own, of volume zero, in the one piece)
  { MixedSolid cut = sheetIntoSolid(B, facesAlong(boxM(q(1), q(3), q(1), q(3), q(1, 2), q(3, 2)), NX));
    CHECK(analyze(cut).closed && cut.faces.size() == 8 && shells(cut).size() == 2 && pieces(cut).size() == 1); }
  // a sheet that misses, and one in the plane of a face of the box: nothing happens
  { auto ps = splitBySheet(B, facesAlong(boxM(q(10), q(11), q(0), q(1), q(0), q(1)), NX)); CHECK(ps.size() == 1 && ps[0].faces.size() == 6); }
  { auto ps = splitBySheet(B, facesAlong(boxM(q(0), q(9), q(-3), q(7), q(-3), q(5)), NX)); CHECK(ps.size() == 1 && near(volume(ps[0]), 32, 1e-12)); }
  // two parts with a crease inside the box: the corner x >= 1, y >= 1 comes off
  { MixedSolid L = boxM(q(1), q(9), q(1), q(9), q(-3), q(5)); MixedSolid sh = L; sh.faces.clear();
    for (const MFace& f : L.faces) if ((isZero(cross(f.pl.n, NX)) && dot(f.pl.n, NX).sign() > 0) || (isZero(cross(f.pl.n, NY)) && dot(f.pl.n, NY).sign() > 0)) sh.faces.push_back(f);
    auto ps = splitBySheet(B, sh); auto v = volumesOf(ps);
    CHECK(ps.size() == 2 && near(v[0], 14, 1e-12) && near(v[1], 18, 1e-12) && allClosed(ps)); }
  // curved sheets: the wall of a cylinder through the box (a plug comes out), a sphere about a corner, the wall of a cone
  { auto ps = splitBySheet(B, curvedFaces(cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(3)))); auto v = volumesOf(ps);
    CHECK(ps.size() == 2 && near(v[0], 2 * PI, 1e-9) && near(v[1], 32 - 2 * PI, 1e-9) && allClosed(ps)); }
  { auto ps = splitBySheet(B, curvedFaces(ballM(O3, q(4)))); auto v = volumesOf(ps);
    CHECK(ps.size() == 2 && near(v[0], 4 * PI / 3, 1e-9) && near(v[1], 32 - 4 * PI / 3, 1e-9) && allClosed(ps)); }
  { MixedSolid co = toMixed(ConeSolid{Cone{V3(q(2), q(2), q(-1)), EZ, q(1, 4)}, q(0), q(4)});  // radius z + 1 over 2: from 1/2 to 3/2 across the box
    auto ps = splitBySheet(B, curvedFaces(co)); auto v = volumesOf(ps); const double plug = PI * 2 * (0.25 + 0.75 + 2.25) / 3;
    CHECK(ps.size() == 2 && near(v[0], plug, 1e-9) && near(v[1], 32 - plug, 1e-9) && allClosed(ps)); }
  // a tube inside the box (the wall of a cylinder, open at both ends): a slit, one piece. With its two discs: a closed
  // sheet - the inside comes out as a piece of its own, and the box keeps a cavity
  { MixedSolid cy = cylM(V3(q(2), q(2), q(1, 2)), EZ, q(1), q(0), q(1));
    auto tube = splitBySheet(B, curvedFaces(cy)); CHECK(tube.size() == 1 && near(volume(tube[0]), 32, 1e-12));
    auto ps = splitBySheet(B, cy); auto v = volumesOf(ps);
    CHECK(ps.size() == 2 && near(v[0], PI, 1e-9) && near(v[1], 32 - PI, 1e-9) && allClosed(ps)); }
  // referee: a plate with features, cut by a large rectangle in a plane - the pieces are those of splitByPlane
  MixedSolid P = boxM(q(0), q(12), q(0), q(4), q(0), q(1));
  P = boolean(P, cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(2)), Op::Difference);
  P = boolean(P, toMixed(ConeSolid{Cone{V3(q(6), q(2), q(-1, 2)), EZ, q(1)}, q(0), q(3)}), Op::Difference);
  P = boolean(P, ballM(V3(q(10), q(2), q(3, 2)), q(1)), Op::Difference);
  for (const Plane& pl : {Plane{EY, q(2)}, Plane{EX, q(6)}, Plane{V3(q(1), q(3), q(0)), q(12)}, Plane{V3(q(1), q(1), q(5)), q(10)}, Plane{V3(q(2), q(-1), q(1)), q(3)}}) {
    double c[3], reach; detail::reachOf(P, c, reach);
    const MixedSolid half = toMixed(detail::halfBlock(pl, c, reach));
    auto ps = splitBySheet(P, facesAlong(half, pl.n));
    SolidSplit sp = splitByPlane(P, pl);
    std::vector<MixedSolid> ref = pieces(sp.below); { auto up = pieces(sp.above); ref.insert(ref.end(), up.begin(), up.end()); }
    auto v = volumesOf(ps), w = volumesOf(ref); bool same = v.size() == w.size();
    for (size_t i = 0; same && i < v.size(); ++i) same = near(v[i], w[i], 1e-9);
    CHECK(same && allClosed(ps));
    if (!same) { std::printf("    sheet: %zu pieces, plane: %zu pieces\n", v.size(), w.size()); }
  }
  // referee: the wall of a cylinder through the plate, against the closed cylinder as a tool
  { MixedSolid cy = cylM(V3(q(4), q(2), q(0)), EZ, q(9, 4), q(-1), q(2));
    auto ps = splitBySheet(P, curvedFaces(cy)); SolidSplit sp = splitBySolid(P, cy);
    std::vector<MixedSolid> ref = pieces(sp.below); { auto up = pieces(sp.above); ref.insert(ref.end(), up.begin(), up.end()); }
    auto v = volumesOf(ps), w = volumesOf(ref); bool same = v.size() == w.size();
    for (size_t i = 0; same && i < v.size(); ++i) same = near(v[i], w[i], 1e-9);
    CHECK(same && allClosed(ps)); }
  // refused, not guessed: a sheet that ends along a ruling of a cylinder (half a wall)
  { MixedSolid halfCyl = boolean(cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(3)), boxM(q(2), q(9), q(-9), q(9), q(-9), q(9)), Op::Intersection);
    bool refusedIt = false; try { splitBySheet(B, curvedFaces(halfCyl)); } catch (const BoolError& e) { refusedIt = e.stage == "unsupported"; }
    CHECK(refusedIt); }
}

// A sheet trimmed by a solid: the part inside and the part outside, as sheets. Known areas; the two parts add up; and,
// as a referee, the part of a large rectangle inside a solid against the section of that solid by the same plane.
static void testTrim() {
  std::printf("[trimming a sheet]\n");
  MixedSolid B = boxM(q(0), q(4), q(0), q(4), q(0), q(2));
  const V3 NX(q(-1), q(0), q(0));
  const MixedSolid rect = facesAlong(boxM(q(1), q(9), q(-3), q(7), q(-3), q(5)), NX);  // 10 by 8 in the plane x = 1
  { SheetTrim t = trimSheet(rect, B);
    CHECK(t.inside.faces.size() == 1 && t.inside.faces[0].loops.size() == 1 && near(sheetArea(t.inside), 8, 1e-12));
    CHECK(t.outside.faces.size() == 1 && t.outside.faces[0].loops.size() == 2 && near(sheetArea(t.outside), 72, 1e-12)); }
  { SheetTrim t = trimSheet(facesAlong(boxM(q(1), q(9), q(1), q(7), q(-3), q(5)), NX), B);  // ends inside the box
    CHECK(near(sheetArea(t.inside), 6, 1e-12) && near(sheetArea(t.outside), 48 - 6, 1e-12) && t.inside.faces.size() == 1 && t.outside.faces.size() == 1); }
  { SheetTrim t = trimSheet(facesAlong(boxM(q(10), q(11), q(0), q(1), q(0), q(1)), NX), B); CHECK(t.inside.faces.empty() && near(sheetArea(t.outside), 1, 1e-12)); }  // misses
  { SheetTrim t = trimSheet(facesAlong(boxM(q(1), q(3), q(1), q(3), q(1, 2), q(3, 2)), NX), B); CHECK(t.outside.faces.empty() && near(sheetArea(t.inside), 2, 1e-12)); }  // wholly inside
  // in the plane of a face of the box: that part is on the boundary - neither inside nor outside
  { SheetTrim t = trimSheet(facesAlong(boxM(q(0), q(9), q(-3), q(7), q(-3), q(5)), NX), B); CHECK(t.inside.faces.empty() && near(sheetArea(t.outside), 80 - 8, 1e-12)); }
  // the wall of a cylinder through the box, a rectangle through a ball, a sphere about a corner of the box
  { MixedSolid wall = curvedFaces(cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(3))); SheetTrim t = trimSheet(wall, B);
    CHECK(near(sheetArea(t.inside), 4 * PI, 1e-3) && near(sheetArea(t.outside), 4 * PI, 1e-3) && t.inside.faces.size() == 1 && t.outside.faces.size() == 2); }
  { SheetTrim t = trimSheet(rect, ballM(O3, q(4))); CHECK(t.inside.faces.size() == 1 && near(sheetArea(t.inside), 3 * PI, 2e-3) && near(sheetArea(t.inside) + sheetArea(t.outside), 80, 1e-9)); }
  { SheetTrim t = trimSheet(curvedFaces(ballM(O3, q(4))), B); CHECK(t.inside.faces.size() == 1 && near(sheetArea(t.inside), 2 * PI, 5e-3) && near(sheetArea(t.outside), 14 * PI, 5e-3)); }
  // referee: the part of a large rectangle inside a plate with features is the section of the plate by that plane
  MixedSolid P = boxM(q(0), q(12), q(0), q(4), q(0), q(1));
  P = boolean(P, cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(2)), Op::Difference);
  P = boolean(P, toMixed(ConeSolid{Cone{V3(q(6), q(2), q(-1, 2)), EZ, q(1)}, q(0), q(3)}), Op::Difference);
  P = boolean(P, ballM(V3(q(10), q(2), q(3, 2)), q(1)), Op::Difference);
  for (const Plane& pl : {Plane{EY, q(2)}, Plane{EX, q(6)}, Plane{EZ, q(1, 2)}, Plane{V3(q(1), q(3), q(0)), q(12)}, Plane{V3(q(1), q(1), q(5)), q(10)}, Plane{V3(q(2), q(-1), q(1)), q(3)}}) {
    double c[3], reach; detail::reachOf(P, c, reach);
    const MixedSolid sheet = facesAlong(toMixed(detail::halfBlock(pl, c, reach)), pl.n);
    SheetTrim t = trimSheet(sheet, P); Section sec = sectionByPlane(P, pl);
    size_t holes = 0; for (const MFace& f : t.inside.faces) holes += f.loops.size() - 1;
    const bool ok = t.inside.faces.size() == sec.regions && holes == sec.holes && near(sheetArea(t.inside), sec.area, 1e-9) && near(sheetArea(t.inside) + sheetArea(t.outside), sheetArea(sheet), 1e-9);
    CHECK(ok);
    if (!ok) std::printf("    trimmed: %zu regions, %zu holes, area %.9f; section: %zu, %zu, %.9f\n", t.inside.faces.size(), holes, sheetArea(t.inside), sec.regions, sec.holes, sec.area);
  }
}

// A sheet cut by a sheet. Known areas, a cutter that ends inside (no cut), a cutter of two parts; and, as a referee, a
// face with holes cut by a large rectangle in a plane against the same face trimmed by the block below that plane.
static void testSheetSheet() {
  std::printf("[a sheet cut by a sheet]\n");
  const V3 NX(q(-1), q(0), q(0)), NY(q(0), q(-1), q(0)), NZ(q(0), q(0), q(-1));
  auto areas = [](const std::vector<MixedSolid>& ps) { std::vector<double> v; for (const auto& p : ps) v.push_back(sheetArea(p)); std::sort(v.begin(), v.end()); return v; };
  const MixedSolid R = facesAlong(boxM(q(0), q(9), q(0), q(4), q(0), q(2)), NX);  // in x = 0: y from 0 to 4, z from 0 to 2
  { auto v = areas(splitSheetBySheet(R, facesAlong(boxM(q(-3), q(3), q(1), q(9), q(-3), q(5)), NY))); CHECK(v.size() == 2 && near(v[0], 2, 1e-12) && near(v[1], 6, 1e-12)); }
  { auto v = areas(splitSheetBySheet(R, facesAlong(boxM(q(-3), q(3), q(1), q(9), q(1), q(5)), NY))); CHECK(v.size() == 1 && near(v[0], 8, 1e-12)); }   // ends inside: no cut
  { auto v = areas(splitSheetBySheet(R, facesAlong(boxM(q(5), q(8), q(1), q(9), q(-3), q(5)), NY))); CHECK(v.size() == 1 && near(v[0], 8, 1e-12)); }   // misses
  { MixedSolid L = boxM(q(-3), q(3), q(1), q(9), q(1), q(5)); MixedSolid sh = L; sh.faces.clear();   // two parts with a crease: a corner of the rectangle comes off
    for (const MFace& f : L.faces) if ((isZero(cross(f.pl.n, NY)) && dot(f.pl.n, NY).sign() > 0) || (isZero(cross(f.pl.n, NZ)) && dot(f.pl.n, NZ).sign() > 0)) sh.faces.push_back(f);
    auto v = areas(splitSheetBySheet(R, sh)); CHECK(v.size() == 2 && near(v[0], 3, 1e-12) && near(v[1], 5, 1e-12)); }
  // curved: the wall of a cylinder through a rectangle (a disc comes out), and a rectangle through the axis of a wall (two halves)
  { auto v = areas(splitSheetBySheet(facesAlong(boxM(q(0), q(9), q(0), q(4), q(0), q(4)), NX), curvedFaces(cylM(V3(q(-2), q(2), q(2)), EX, q(1), q(0), q(4)))));
    CHECK(v.size() == 2 && near(v[0], PI, 2e-3) && near(v[1], 16 - PI, 2e-3)); }
  { auto v = areas(splitSheetBySheet(curvedFaces(cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(3))), facesAlong(boxM(q(2), q(9), q(-3), q(7), q(-3), q(5)), NX)));
    CHECK(v.size() == 2 && near(v[0], 4 * PI, 2e-3) && near(v[1], 4 * PI, 2e-3)); }
  // referee: the upper face of a plate with holes (one face with three holes, as a sheet), cut by planes
  MixedSolid P = boxM(q(0), q(12), q(0), q(4), q(0), q(1));
  P = boolean(P, cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(2)), Op::Difference);
  P = boolean(P, boxM(q(5), q(7), q(1), q(3), q(-1), q(2)), Op::Difference);
  P = boolean(P, cylM(V3(q(10), q(2), q(0)), EZ, q(1, 4), q(-1), q(2)), Op::Difference);
  const MixedSolid top = facesAlong(P, EZ);
  CHECK(top.faces.size() == 1 && top.faces[0].loops.size() == 4);
  for (const Plane& pl : {Plane{EY, q(2)}, Plane{EX, q(6)}, Plane{EX, q(4)}, Plane{V3(q(1), q(3), q(0)), q(12)}, Plane{V3(q(2), q(-1), q(1)), q(3)}, Plane{V3(q(1), q(1), q(0)), q(3)}}) {
    double c[3], reach; detail::reachOf(P, c, reach);
    const MixedSolid block = toMixed(detail::halfBlock(pl, c, reach));
    auto v = areas(splitSheetBySheet(top, facesAlong(block, pl.n)));
    SheetTrim t = trimSheet(top, block);
    std::vector<double> w; for (const MixedSolid& part : sheetParts(t.inside)) w.push_back(sheetArea(part)); for (const MixedSolid& part : sheetParts(t.outside)) w.push_back(sheetArea(part));
    std::sort(w.begin(), w.end()); bool same = v.size() == w.size();
    for (size_t i = 0; same && i < v.size(); ++i) same = near(v[i], w[i], 1e-9);
    CHECK(same);
    if (!same) { std::printf("    by a sheet:"); for (double x : v) std::printf(" %.6f", x); std::printf("; trimmed by the block:"); for (double x : w) std::printf(" %.6f", x); std::printf("\n"); }
  }
}

// the vertex of a solid at a given place (one that an edge uses)
static int vertexAt(const MixedSolid& m, double x, double y, double z) {
  for (size_t i = 0; i < m.verts.size(); ++i) if (std::fabs(m.verts[i].p[0] - x) + std::fabs(m.verts[i].p[1] - y) + std::fabs(m.verts[i].p[2] - z) < 1e-9)
    for (const auto& f : m.faces) for (const auto& l : f.loops) for (const auto& e : l) if (e.kind != EKind::Closed && (e.from == (int)i || e.to == (int)i)) return (int)i;
  return -1;
}
template <class F> static bool refusedAs(F&& f, const char* stage) { try { f(); } catch (const BoolError& e) { return e.stage == stage; } return false; }

// Chamfer and fillet of a straight edge between two planar faces. Known volumes (a triangle or a square less a quarter
// disc, times the length), points in and out of the removed corner, edges one after another, and what is refused.
static void testBlend() {
  std::printf("[chamfer and fillet]\n");
  MixedSolid B = boxM(q(0), q(4), q(0), q(4), q(0), q(2));
  { MixedSolid c = chamferEdge(B, vertexAt(B, 0, 0, 0), vertexAt(B, 0, 0, 2), q(1), q(1, 2));
    CHECK(near(volume(c), 31.5, 1e-12) && c.faces.size() == 7 && analyze(c).closed && meshGaps(tessellate(c, 24)) == 0);
    // which face gets which distance follows the order of the faces in the solid: one of the two corners is cut
    const bool a = pointInSolid(c, V3(q(3, 4), q(1, 10), q(1))) < 0 && pointInSolid(c, V3(q(1, 10), q(3, 4), q(1))) > 0, b = pointInSolid(c, V3(q(1, 10), q(3, 4), q(1))) < 0 && pointInSolid(c, V3(q(3, 4), q(1, 10), q(1))) > 0;
    CHECK(a != b && pointInSolid(c, V3(q(1, 10), q(1, 10), q(1))) < 0 && pointInSolid(c, V3(q(1), q(1), q(1))) > 0); }
  { MixedSolid c = chamferEdge(B, vertexAt(B, 0, 0, 2), vertexAt(B, 4, 0, 2), q(1), q(1));  // an edge of the upper face, given the other way round
    CHECK(near(volume(c), 32 - 2, 1e-12) && c.faces.size() == 7 && analyze(c).closed); }
  { MixedSolid f = filletEdge(B, vertexAt(B, 0, 0, 0), vertexAt(B, 0, 0, 2), q(1));
    CHECK(near(volume(f), 32 - (1 - PI / 4) * 2, 1e-12) && f.faces.size() == 7 && analyze(f).closed && meshGaps(tessellate(f, 24)) == 0);
    CHECK(pointInSolid(f, V3(q(1, 10), q(1, 10), q(1))) < 0 && pointInSolid(f, V3(q(2, 5), q(2, 5), q(1))) > 0 && pointInSolid(f, V3(q(1, 4), q(1, 4), q(1))) < 0); }  // (1/4, 1/4) is 1.06 from the axis, (2/5, 2/5) is 0.85
  // the four upright edges, then two edges of the upper face between the rounded corners
  { MixedSolid g = B;
    for (auto xy : {std::pair<int, int>{0, 0}, {4, 0}, {4, 4}, {0, 4}}) g = filletEdge(g, vertexAt(g, xy.first, xy.second, 0), vertexAt(g, xy.first, xy.second, 2), q(1));
    CHECK(near(volume(g), 32 - 4 * (1 - PI / 4) * 2, 1e-12) && g.faces.size() == 10 && analyze(g).closed && meshGaps(tessellate(g, 24)) == 0);
    MixedSolid h = filletEdge(g, vertexAt(g, 1, 0, 2), vertexAt(g, 3, 0, 2), q(1, 2));
    CHECK(near(volume(h), volume(g) - (1 - PI / 4) * 0.25 * 2, 1e-12) && analyze(h).closed && meshGaps(tessellate(h, 24)) == 0);
    MixedSolid k = chamferEdge(h, vertexAt(h, 1, 4, 2), vertexAt(h, 3, 4, 2), q(1, 2), q(1, 4));
    CHECK(near(volume(k), volume(h) - 0.5 * 0.25 / 2 * 2, 1e-12) && analyze(k).closed && meshGaps(tessellate(k, 24)) == 0); }
  // faces that are not along the axes, with rational lengths: a prism over the triangle (0,0), (4,0), (0,3). Its slanted
  // edge (upright, between the faces y = 0 ... no: between the slanted face and the face x = 0) is cut by a chamfer
  { MixedSolid T = toMixed(makePrism({{{q(0), q(0)}, {q(4), q(0)}, {q(0), q(3)}}}, q(0), q(2)));
    MixedSolid c = chamferEdge(T, vertexAt(T, 0, 3, 0), vertexAt(T, 0, 3, 2), q(1), q(1));  // the angle there has sine 4/5: the triangle cut off has the area 1 * 1 * (4/5) / 2
    CHECK(near(volume(c), 12 - 0.4 * 2, 1e-12) && c.faces.size() == 6 && analyze(c).closed);
    CHECK(refusedAs([&] { filletEdge(T, vertexAt(T, 0, 3, 0), vertexAt(T, 0, 3, 2), q(1, 2)); }, "unsupported"));  // not a right angle
    MixedSolid f = filletEdge(T, vertexAt(T, 0, 0, 0), vertexAt(T, 0, 0, 2), q(1, 2));  // the right angle of the triangle
    CHECK(near(volume(f), 12 - (1 - PI / 4) * 0.25 * 2, 1e-12) && analyze(f).closed); }
  // refused, not approximated
  { MixedSolid D = toMixed(makePrism({{{q(0), q(0)}, {q(2), q(0)}, {q(0), q(2)}}}, q(0), q(1)));  // a slanted face along (1, 1): its direction has the length sqrt 2
    CHECK(refusedAs([&] { chamferEdge(D, vertexAt(D, 2, 0, 0), vertexAt(D, 2, 0, 1), q(1, 2), q(1, 2)); }, "unsupported")); }
  { MixedSolid L = toMixed(makePrism({{{q(0), q(0)}, {q(4), q(0)}, {q(4), q(2)}, {q(2), q(2)}, {q(2), q(4)}, {q(0), q(4)}}}, q(0), q(1)));  // the inner edge of an L
    CHECK(near(volume(filletEdge(L, vertexAt(L, 2, 2, 0), vertexAt(L, 2, 2, 1), q(1, 2))), 12 + (1 - PI / 4) * 0.25, 1e-9) && near(volume(chamferEdge(L, vertexAt(L, 2, 2, 0), vertexAt(L, 2, 2, 1), q(1, 2), q(1, 2))), 12 + 0.125, 1e-12)); }  // (an inside corner is filled in: see testBlendInside)
  CHECK(refusedAs([&] { chamferEdge(B, vertexAt(B, 0, 0, 0), vertexAt(B, 4, 4, 2), q(1), q(1)); }, "input"));  // not an edge
  { MixedSolid H = boolean(B, cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(3)), Op::Difference);
    CHECK(refusedAs([&] { filletEdge(H, 0, 0, q(1)); }, "input")); }
}

// Random planes through a plate with features. Referees: the two parts add up to the solid; each is closed and its
// display mesh closes; and - independent of the Boolean - random rational points lie in the lower part exactly when
// they lie in the solid and on the lower side of the plane (and the same for the upper part).
// Inside corners: the edge in the corner of an L-shaped block is filled in (rounded or flat). Volumes against the
// formula; the new face touches both old faces (the result goes through further Booleans).
static void testBlendInside() {
  std::printf("[chamfer and fillet of an inside corner]\n");
  const MixedSolid L = toMixed(makePrism({{{q(0), q(0)}, {q(4), q(0)}, {q(4), q(1)}, {q(1), q(1)}, {q(1), q(3)}, {q(0), q(3)}}}, q(0), q(2)));
  const double vL = volume(L), pi = 3.141592653589793;
  { const MixedSolid f = filletEdge(L, vertexAt(L, 1, 1, 0), vertexAt(L, 1, 1, 2), q(1, 2)); const MTopo t = analyze(f);
    CHECK(std::fabs(volume(f) - (vL + (0.25 - pi * 0.0625) * 2)) < 1e-9 && t.closed && t.F == analyze(L).F + 1 && t.S == 1);
    // cut again: a box across the rounding
    const MixedSolid cutter = toMixed(makeBox(q(1, 2), q(1, 2), q(1, 2), q(2), q(2), q(1)));
    CHECK(std::fabs(volume(boolean(f, cutter, Op::Difference)) + volume(boolean(f, cutter, Op::Intersection)) - volume(f)) < 1e-9); }
  { const MixedSolid c = chamferEdge(L, vertexAt(L, 1, 1, 0), vertexAt(L, 1, 1, 2), q(1, 2), q(1, 4)); const MTopo t = analyze(c);
    CHECK(std::fabs(volume(c) - (vL + 0.5 * 0.25 * 0.5 * 2)) < 1e-12 && t.closed && t.F == analyze(L).F + 1); }
  // an outside and an inside edge of the same block, one after the other
  { MixedSolid g = filletEdge(L, vertexAt(L, 1, 1, 0), vertexAt(L, 1, 1, 2), q(1, 2)); g = filletEdge(g, vertexAt(g, 0, 0, 0), vertexAt(g, 0, 0, 2), q(1, 2));
    CHECK(std::fabs(volume(g) - vL) < 1e-9 && analyze(g).closed); }  // (what one adds the other takes away)
}

// Circular edges rounded (a piece of a torus that touches a plane and a cylinder). Volumes against Pappus' rule: the
// region between the corner and the arc has the area r^2 (1 - pi/4) and, measured from the corner, the moment
// r^3 (5/6 - pi/4); it lies outside or inside the circle of radius rho.
static int circleAt(const MixedSolid& m, double z, double rad) {
  for (size_t i = 0; i < m.conics.size(); ++i) { const Conic& k = m.conics[i]; if (k.type == ConicType::Circle && std::fabs(k.center[2].toDouble() - z) < 1e-12 && std::fabs(std::sqrt(k.semiMinor2.toDouble()) - rad) < 1e-12) { for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) if (e.kind == EKind::Closed && e.conic == (int)i) return (int)i; } }
  return -1;
}
static void testRim() {
  std::printf("[circular edges rounded]\n");
  auto cylZ = [](Q x, Q y, Q r, Q z0, Q z1) { return toMixed(CylinderSolid{Cylinder{V3(x, y, q(0)), V3(q(0), q(0), q(1)), r * r}, z0, z1}); };
  const double A = 1 - PI / 4, M = 5.0 / 6 - PI / 4;
  auto ringVol = [&](double rho, double r, int side) { return 2 * PI * (rho * r * r * A + side * r * r * r * M); };
  // the rim of a shaft (outside corner, the planar face inside the circle)
  { const MixedSolid sh = cylZ(q(0), q(0), q(3), q(0), q(5)); const MixedSolid f = filletRim(sh, circleAt(sh, 5, 3), q(1)); const MTopo t = analyze(f);
    std::printf("  shaft rim: %.9f, expected %.9f\n", volume(f), 45 * PI - ringVol(3, 1, -1));
    std::printf("   faces %zu, mesh sound %d\n", t.F, (int)meshSound(f)); CHECK(near(volume(f), 45 * PI - ringVol(3, 1, -1), 1e-8) && t.closed && meshSound(f));
    // the result goes through further Booleans: cut in half, and rounded at the other end as well
    CHECK(near(volume(boolean(f, toMixed(makeBox(q(0), q(-5), q(-1), q(5), q(5), q(6))), Op::Intersection)), 0.5 * volume(f), 1e-8));
    const MixedSolid g = filletRim(f, circleAt(f, 0, 3), q(1, 2));
    std::printf("   both ends: faces %zu, %.9f\n", analyze(g).F, volume(g)); CHECK(near(volume(g), 45 * PI - ringVol(3, 1, -1) - ringVol(3, 0.5, -1), 1e-8) && analyze(g).closed); }
  // a plate with a boss and a hole: the foot of the boss (inside corner), the mouth of the hole (outside corner, the planar face outside the circle)
  { const MixedSolid plate = toMixed(makeBox(q(-6), q(-6), q(0), q(6), q(6), q(2)));
    const MixedSolid boss = boolean(plate, cylZ(q(0), q(0), q(2), q(1), q(5)), Op::Union);
    const MixedSolid f = filletRim(boss, circleAt(boss, 2, 2), q(1, 2));
    std::printf("   foot of a boss: faces %zu (before %zu), %.9f expected %.9f, mesh sound %d\n", analyze(f).F, analyze(boss).F, volume(f), volume(boss) + ringVol(2, 0.5, +1), (int)meshSound(f)); CHECK(near(volume(f), volume(boss) + ringVol(2, 0.5, +1), 1e-8) && analyze(f).closed && meshSound(f));
    const MixedSolid holed = boolean(plate, cylZ(q(3), q(3), q(1), q(-1), q(3)), Op::Difference);
    const MixedSolid h = filletRim(holed, circleAt(holed, 2, 1), q(1, 2));
    CHECK(near(volume(h), volume(holed) - ringVol(1, 0.5, +1), 1e-8) && analyze(h).closed && meshSound(h));
    // both on one part, then a slot across everything
    MixedSolid both = boolean(boss, cylZ(q(3), q(3), q(1), q(-1), q(3)), Op::Difference);
    both = filletRim(both, circleAt(both, 2, 2), q(1, 2)); both = filletRim(both, circleAt(both, 2, 1), q(1, 2));
    CHECK(near(volume(both), volume(boss) - 2 * PI + ringVol(2, 0.5, +1) - ringVol(1, 0.5, +1), 1e-8));
    const MixedSolid slot = toMixed(makeBox(q(-7), q(-1, 2), q(1), q(7), q(1, 2), q(6)));
    CHECK(near(volume(boolean(both, slot, Op::Difference)) + volume(boolean(both, slot, Op::Intersection)), volume(both), 1e-8)); }
  // a circle that is an edge only in parts: a slot through the shaft, a slot through boss and plate. Rounding the arcs
  // must give what rounding the whole circle first and cutting the slot afterwards gives.
  { const MixedSolid sh = cylZ(q(0), q(0), q(3), q(0), q(5)); const MixedSolid slot = toMixed(makeBox(q(-1, 2), q(-4), q(3), q(1, 2), q(4), q(6)));
    const MixedSolid cut = boolean(sh, slot, Op::Difference), want = boolean(filletRim(sh, circleAt(sh, 5, 3), q(1)), slot, Op::Difference);
    int ci = -1; for (size_t i = 0; i < cut.conics.size(); ++i) { const Conic& k = cut.conics[i]; if (k.type == ConicType::Circle && std::fabs(k.center[2].toDouble() - 5) < 1e-12 && std::fabs(std::sqrt(k.semiMinor2.toDouble()) - 3) < 1e-12) ci = (int)i; }
    const MixedSolid got = filletRim(cut, ci, q(1)); const MTopo a = analyze(got), b = analyze(want);
    std::printf("   slotted shaft: %.9f, expected %.9f, faces %zu / %zu\n", volume(got), volume(want), a.F, b.F);
    CHECK(near(volume(got), volume(want), 1e-9) && a.closed && a.F == b.F && a.E == b.E && a.V == b.V && meshSound(got));
    const MixedSolid plate = toMixed(makeBox(q(-6), q(-6), q(0), q(6), q(6), q(2))), boss = boolean(plate, cylZ(q(0), q(0), q(2), q(1), q(5)), Op::Union), slot2 = toMixed(makeBox(q(-1, 2), q(-7), q(1), q(1, 2), q(7), q(6)));
    const MixedSolid cut2 = boolean(boss, slot2, Op::Difference), want2 = boolean(filletRim(boss, circleAt(boss, 2, 2), q(1, 2)), slot2, Op::Difference);
    ci = -1; for (size_t i = 0; i < cut2.conics.size(); ++i) { const Conic& k = cut2.conics[i]; if (k.type == ConicType::Circle && std::fabs(k.center[2].toDouble() - 2) < 1e-12 && std::fabs(std::sqrt(k.semiMinor2.toDouble()) - 2) < 1e-12) ci = (int)i; }
    const MixedSolid got2 = filletRim(cut2, ci, q(1, 2));
    std::printf("   slotted boss: %.9f, expected %.9f\n", volume(got2), volume(want2));
    CHECK(near(volume(got2), volume(want2), 1e-9) && analyze(got2).closed && analyze(got2).F == analyze(want2).F && meshSound(got2)); }
  // refused: a radius that closes the torus on its axis; a circle that is no edge
  { const MixedSolid sh = cylZ(q(0), q(0), q(1), q(0), q(5));
    CHECK(refusedAs([&] { filletRim(sh, circleAt(sh, 5, 1), q(1)); }, "unsupported") && refusedAs([&] { filletRim(sh, 99, q(1, 4)); }, "input")); }
}

// The rounded offset: everything within the distance d of a solid. Steiner's formula for a convex solid gives the
// volume: V + A d + (sum over the edges of length x outer angle) d^2 / 2 + 4 pi d^3 / 3.
static void testRounded() {
  std::printf("[offset with rounded edges and corners]\n");
  const Solid B = makeBox(q(0), q(0), q(0), q(4), q(3), q(2));
  const MixedSolid r = roundedOffset(B, q(1, 2)); const MTopo t = analyze(r);
  const double want = 24 + 52 * 0.5 + PI / 2 * 36 * 0.25 / 2 + 4.0 / 3 * PI * 0.125;
  std::printf("  box: %.9f, expected %.9f, %zu faces\n", volume(r), want, t.F);
  CHECK(near(volume(r), want, 1e-9) && t.closed && t.F == 26 && meshSound(r));
  CHECK(near(volume(boolean(r, toMixed(makeBox(q(2), q(-1), q(-1), q(5), q(4), q(3))), Op::Intersection)), want / 2, 1e-9));  // the result goes on
  CHECK(refusedAs([&] { roundedOffset(makePrism({{{q(0), q(0)}, {q(2), q(0)}, {q(0), q(2)}}}, q(0), q(1)), q(1, 4)); }, "unsupported"));  // a face along (1, 1): no rational length
}

// Sewing: the faces of a solid dealt out to two or three sheets and sewn again give the solid back.
static void testSew() {
  std::printf("[sheets sewn into a solid]\n");
  const MixedSolid B = toMixed(makeBox(q(0), q(0), q(0), q(4), q(4), q(2)));
  const MixedSolid hole = boolean(B, toMixed(CylinderSolid{Cylinder{V3(q(2), q(2), q(0)), V3(q(0), q(0), q(1)), q(1)}, q(-1), q(3)}), Op::Difference);
  const MixedSolid bar = toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(4)}, q(0), q(6)});
  const MixedSolid drilled = boolean(bar, toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(3)), V3(q(1), q(0), q(0)), q(1)}, q(-3), q(3)}), Op::Difference);
  const MixedSolid dome = boolean(B, toMixed(BallSolid{Sphere{V3(q(2), q(2), q(2)), q(1)}}), Op::Union);
  const MixedSolid cav = boolean(toMixed(makeBox(q(0), q(0), q(0), q(5), q(5), q(5))), toMixed(makeBox(q(1), q(1), q(1), q(3), q(2), q(4))), Op::Difference);
  for (const MixedSolid* m : std::vector<const MixedSolid*>{&B, &hole, &drilled, &dome, &cav}) for (int parts = 2; parts <= 3; ++parts) {
    std::vector<std::vector<int>> ids(parts); for (size_t f = 0; f < m->faces.size(); ++f) ids[f % parts].push_back((int)f);
    std::vector<MixedSolid> sheets; for (const auto& s : ids) sheets.push_back(sheetOfFaces(*m, s));
    try {
      const MixedSolid s = sewSheets(sheets); const MTopo a = analyze(s), b = analyze(*m);
      CHECK(std::fabs(volume(s) - volume(*m)) < 1e-9 * (1 + volume(*m)) && a.closed && a.F == b.F && a.E == b.E && a.V == b.V && a.S == b.S);
      CHECK(boolean(s, *m, Op::Difference).faces.empty() && boolean(*m, s, Op::Difference).faces.empty());
    } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL sew: %s\n", e.what()); }
  }
  // one face cut in two and both halves in different sheets: the sewn solid has the face in one piece again
  { const SolidSplit sp = splitByPlane(hole, Plane{V3(q(1), q(0), q(0)), q(2)});
    std::vector<int> a, b; for (size_t f = 0; f < sp.below.faces.size(); ++f) { const MFace& F = sp.below.faces[f]; if (!(F.planar && isZero(cross(F.pl.n, V3(q(1), q(0), q(0)))) && (dot(F.pl.n, V3(q(2), q(0), q(0))) == F.pl.d))) a.push_back((int)f); }
    for (size_t f = 0; f < sp.above.faces.size(); ++f) { const MFace& F = sp.above.faces[f]; if (!(F.planar && isZero(cross(F.pl.n, V3(q(1), q(0), q(0)))) && (dot(F.pl.n, V3(q(2), q(0), q(0))) == F.pl.d))) b.push_back((int)f); }
    try { const MixedSolid s = sewSheets({sheetOfFaces(sp.below, a), sheetOfFaces(sp.above, b)}); CHECK(analyze(s).F == analyze(hole).F && boolean(s, hole, Op::Difference).faces.empty() && boolean(hole, s, Op::Difference).faces.empty()); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL sew halves: %s\n", e.what()); } }
  // refused: a face missing; a sheet that does not meet the others exactly
  { std::vector<int> all; for (size_t f = 1; f < hole.faces.size(); ++f) all.push_back((int)f);
    bool r1 = false; try { sewSheets({sheetOfFaces(hole, all)}); } catch (const BoolError& e) { r1 = e.stage == "sew"; } CHECK(r1);
    const MixedSolid moved = toMixed(makeBox(q(0), q(0), q(0), q(4), q(4), q(2001, 1000)));
    std::vector<int> top, rest; for (size_t f = 0; f < B.faces.size(); ++f) (B.faces[f].pl.n[2].sign() > 0 ? top : rest).push_back((int)f);
    std::vector<int> top2; for (size_t f = 0; f < moved.faces.size(); ++f) if (moved.faces[f].pl.n[2].sign() > 0) top2.push_back((int)f);
    bool r2 = false; try { sewSheets({sheetOfFaces(B, rest), sheetOfFaces(moved, top2)}); } catch (const BoolError& e) { r2 = e.stage == "sew"; } CHECK(r2); }
  // Sheets that close up, each by itself, but pass through each other: no solid. (Until 2026-12-08 the faces of two
  // boxes that overlap came back as one solid of two shells, volume 16 - the two together fill 15. More in tests_selfx.)
  { auto all = [](const MixedSolid& m) { std::vector<int> a; for (size_t f = 0; f < m.faces.size(); ++f) a.push_back((int)f); return sheetOfFaces(m, a); };
    const MixedSolid b1 = toMixed(makeBox(q(0), q(0), q(0), q(2), q(2), q(2))), b2 = toMixed(makeBox(q(1), q(1), q(1), q(3), q(3), q(3))), far = toMixed(makeBox(q(5), q(1), q(1), q(7), q(3), q(3)));
    const MixedSolid ball = toMixed(BallSolid{Sphere{V3(q(2), q(1), q(1)), q(1, 4)}});
    bool r3 = false; try { sewSheets({all(b1), all(b2)}); } catch (const BoolError& e) { r3 = e.stage == "sew"; } CHECK(r3);        // two boxes through each other
    bool r4 = false; try { sewSheets({all(b1), all(ball)}); } catch (const BoolError& e) { r4 = e.stage == "sew"; } CHECK(r4);      // a ball that sticks out of a face
    try { const MixedSolid s = sewSheets({all(b1), all(far)}); CHECK(std::fabs(volume(s) - 16) < 1e-12 && analyze(s).S == 2); }    // apart: two shells, as before
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL sew apart: %s\n", e.what()); } }
}

static void testRandom() {
  std::printf("[random planes]\n");
  MixedSolid P = boxM(q(0), q(12), q(0), q(4), q(0), q(1));
  P = boolean(P, cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(2)), Op::Difference);
  P = boolean(P, toMixed(ConeSolid{Cone{V3(q(6), q(2), q(-1, 2)), EZ, q(1)}, q(0), q(3)}), Op::Difference);
  P = boolean(P, ballM(V3(q(10), q(2), q(3, 2)), q(1)), Op::Difference);
  const double vP = volume(P);
  unsigned long long st = 12345; auto rnd = [&](int n) { st = st * 6364136223846793005ULL + 1442695040888963407ULL; return (int)((st >> 33) % (unsigned long long)n); };
#ifdef GENERIC_FAST
  const int N = 4;
#else
  const int N = 12;
#endif
  int pts = 0, both = 0;
  for (int it = 0; it < N; ++it) {
    V3 n(q(rnd(7) - 3), q(rnd(7) - 3), q(rnd(5) - 2)); if (isZero(n)) n = V3(q(1), q(2), q(0));
    const V3 through(q(rnd(110) + 5, 10), q(rnd(30) + 5, 10), q(rnd(8) + 1, 10)); const Plane pl{n, dot(n, through)};
    SolidSplit s = splitByPlane(P, pl);
    const bool ok = near(volume(s.below) + volume(s.above), vP, 1e-9) && analyze(s.below).closed && analyze(s.above).closed && meshGaps(tessellate(s.below, 24)) == 0 && meshGaps(tessellate(s.above, 24)) == 0;
    CHECK(ok);
    if (!ok) std::printf("    plane %d: n = (%g, %g, %g): %.9f + %.9f against %.9f\n", it, n[0].toDouble(), n[1].toDouble(), n[2].toDouble(), volume(s.below), volume(s.above), vP);
    both += !s.below.faces.empty() && !s.above.faces.empty();
    {  // the same cut by a sheet (a large rectangle in the plane): the same pieces
      double c[3], reach; detail::reachOf(P, c, reach);
      auto ps = splitBySheet(P, facesAlong(toMixed(detail::halfBlock(pl, c, reach)), pl.n));
      std::vector<MixedSolid> ref = pieces(s.below); { auto up = pieces(s.above); ref.insert(ref.end(), up.begin(), up.end()); }
      auto v = volumesOf(ps), w = volumesOf(ref); bool same = v.size() == w.size();
      for (size_t i = 0; same && i < v.size(); ++i) same = near(v[i], w[i], 1e-9);
      CHECK(same && allClosed(ps));
      if (!same) std::printf("    plane %d: by a sheet %zu pieces, by the plane %zu\n", it, v.size(), w.size());
    }
    bool agree = true;
    for (int k = 0; k < 40; ++k) {
      const V3 x(q(rnd(1200) + 1, 100) + q(1, 9973), q(rnd(400) + 1, 100) + q(1, 9967), q(rnd(100) + 1, 100) + q(1, 9949));
      const int side = (dot(n, x) - pl.d).sign();
      if (side == 0) continue;
      try {
        const bool inP = pointInSolid(P, x) > 0, inB = !s.below.faces.empty() && pointInSolid(s.below, x) > 0, inA = !s.above.faces.empty() && pointInSolid(s.above, x) > 0;
        ++pts; agree = agree && inB == (inP && side < 0) && inA == (inP && side > 0);
      } catch (const BoolError& e) { if (e.stage != "degenerate") throw; }
    }
    CHECK(agree);
  }
  std::printf("  %d planes (%d of them cut the plate in two), %d points asked\n", N, both, pts);
  CHECK(both >= N / 2 && pts >= 30 * N);
}

// A corner of a block that sticks out of a ball by a hair (found by the comparison with Rhino, pair aa_048): the union's
// sphere face is the whole sphere but for a triangle a few 1e-3 across. The exact result was right; the check of the
// result's display mesh took the triangle's side for the face and refused ("the faces do not meet along their edges").
static void testTinyTip() {
  std::printf("[a corner sticking out of a ball by a hair]\n");
  struct C { MixedSolid a, b; const char* name; };
  const V3 c(q(2), q(5, 3), q(0)), e1(q(1, 3), q(-2, 3), q(2, 3)), e2(q(-2, 3), q(1, 3), q(2, 3)), e3(q(-2, 3), q(-2, 3), q(-1, 3));
  std::vector<C> cs;
  cs.push_back(C{toMixed(makeBox(q(0), q(0), q(0), q(578, 100), q(578, 100), q(578, 100))), toMixed(BallSolid{Sphere{V3(q(0), q(0), q(0)), q(100)}}), "a box along the axes, corner at distance 10.011"});
  for (int perm = 0; perm < 6; ++perm) {
    const long long ext[6][3] = {{4, 11, 8}, {4, 8, 11}, {11, 4, 8}, {11, 8, 4}, {8, 4, 11}, {8, 11, 4}};
    const V3 u = e1 * q(ext[perm][0]), v = e2 * q(ext[perm][1]), w = e3 * q(ext[perm][2]);
    cs.push_back(C{toMixed(detail::makeBlock(c - (u + v + w) * q(1, 2), u, v, w)), toMixed(BallSolid{Sphere{V3(q(23, 7), q(62, 21), q(18, 7)), q(100)}}), "a turned block 4 x 11 x 8"});
  }
  int tips = 0;
  for (const C& x : cs) {
    try {
      const MixedSolid U = boolean(x.a, x.b, Op::Union), I = boolean(x.a, x.b, Op::Intersection), D = boolean(x.a, x.b, Op::Difference);
      const double va = volume(x.a), vb = volume(x.b), vu = volume(U), vi = volume(I), vd = D.faces.empty() ? 0.0 : volume(D);
      CHECK(analyze(U).closed && std::fabs(vu + vi - va - vb) < 1e-9 * (va + vb) && std::fabs(va - vi - vd) < 1e-9 * va);
      if (vd > 0 && vd < 1e-3) { ++tips; CHECK(meshGaps(tessellate(U, 24)) == 0 && std::fabs(meshVolume(tessellate(U, 128)) - vu) < 4e-3 * vu); }
    } catch (const std::exception& e) { std::printf("    %s: %s\n", x.name, e.what()); CHECK(false); }
  }
  std::printf("  %zu arrangements, %d with a tip of volume below 1e-3\n", cs.size(), tips);
  CHECK(tips >= 2);
}

// A cut that passes a vertex closer than a double can tell (real-model corpus, 2026-12-03: a plane through "the middle"
// of a part, 5e-19 below a row of vertices). The result is right - but it has arcs whose two ends are one point in
// doubles, and volume() and the display mesh took them for whole turns: volume() was wrong by more than the solid
// (splitByPlane's own check then refused the split). The exact order of the two ends on their circle decides now.
static void testSliverArcs() {
  std::printf("[a cut closer to a vertex than a double can tell: arcs that are slivers]\n");
  const V3 EZ(q(0), q(0), q(1)), EX(q(1), q(0), q(0));
  // a cylinder cut by a box: vertices where the face x = 1/2 meets the two rims; a second cylinder across for arcs on both
  const MixedSolid C = boolean(toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), EZ, q(1)}, q(0), q(2)}), toMixed(makeBox(q(-2), q(-2), q(-1), q(1, 2), q(2), q(3))), Op::Intersection);
  const double vc = volume(C); int cuts = 0; double worst = 0;
  const Q tiny = Q(BigInt(1), BigInt::pow2(70)), small = Q(BigInt(1), BigInt::pow2(40));
  for (const Q& off : {tiny, Q(0) - tiny, small, Q(0) - small, Q(0)}) for (int ax = 0; ax < 2; ++ax) {
    // planes x = 1/2 + off (beside the flat face and its vertices) and z = 2 + off, z = off would miss the solid: use x and the plane through the axis turned a hair
    V3 n = ax == 0 ? EX : V3(q(1), q(0), q(0)) + V3(q(0), q(1), q(0)) * off; const Q d = ax == 0 ? q(1, 2) + off : Q(0);
    const MixedSolid half = toMixed(detail::halfBlock(Plane{n, d}, (const double[3]){0, 0, 1}, 8));
    try {
      const MixedSolid I = boolean(C, half, Op::Intersection), D = boolean(C, half, Op::Difference);
      const double vi = I.faces.empty() ? 0.0 : volume(I), vd = D.faces.empty() ? 0.0 : volume(D);
      CHECK(std::fabs(vi + vd - vc) < 1e-9 * vc); CHECK(vi > -1e-12 && vd > -1e-12 && vi < vc * (1 + 1e-9) && vd < vc * (1 + 1e-9));
      for (const MixedSolid* r : {&I, &D}) if (!r->faces.empty()) CHECK(std::fabs(meshVolume(tessellate(*r, 128)) - volume(*r)) < 4e-3 * vc);
      worst = std::max(worst, std::fabs(vi + vd - vc) / vc); ++cuts;
    } catch (const std::exception& e) { std::printf("    off %.3g axis %d: %s\n", off.toDouble(), ax, e.what()); CHECK(false); }
  }
  std::printf("  %d cuts, the two parts add up to the solid to %.1e\n", cuts, worst);
  // the same on the curve of two cylinders (a cross hole): cut once through the hole's axis - vertices on the curve -
  // and then again a hair beside that cut: arcs of the curve whose inner point is one of their ends in doubles
  { const MixedSolid H = boolean(toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), EZ, q(1)}, q(0), q(2)}), toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(1)), EX, q(1, 4)}, q(-3), q(3)}), Op::Difference);
    const MixedSolid H1 = boolean(H, toMixed(detail::halfBlock(Plane{V3(q(0), q(1), q(0)), q(0)}, (const double[3]){0, 0, 1}, 8)), Op::Intersection);
    const double v1 = volume(H1); int cuts2 = 0; double worst2 = 0;
    for (const Q& off : {Q(0) - tiny, Q(0) - small}) {
      const MixedSolid half = toMixed(detail::halfBlock(Plane{V3(q(0), q(1), q(0)), off}, (const double[3]){0, 0, 1}, 8));
      try {
        const MixedSolid I = boolean(H1, half, Op::Intersection), D = boolean(H1, half, Op::Difference);
        const double vi = I.faces.empty() ? 0.0 : volume(I), vd = D.faces.empty() ? 0.0 : volume(D);
        CHECK(std::fabs(vi + vd - v1) < 1e-9 * v1); CHECK(vi > -1e-12 && vd > -1e-12 && vi < v1 * (1 + 1e-9) && vd < v1 * (1 + 1e-9));
        worst2 = std::max(worst2, std::fabs(vi + vd - v1) / v1); ++cuts2;
      } catch (const std::exception& e) { std::printf("    cross hole, off %.3g: %s\n", off.toDouble(), e.what()); CHECK(false); }
    }
    std::printf("  a cross hole cut beside its own cut: %d cuts, parts add up to %.1e\n", cuts2, worst2); }
  // The sliver may lie across the point where the exact order of a circle starts (real-model corpus, 2026-12-03: a cut
  // through the corners of a hexagonal socket, one of them at the start of the circle of the cone under it - the
  // sliver ran from the last quadrant into the first and was taken for a whole turn; volume() was off by 0.7% and the
  // check of splitByPlane, absolute then, let it through). Half cylinders with their corners in all four directions,
  // cut a hair beside their own flat face: one of the directions is the start of the order, whatever the frame.
  { int cuts3 = 0; double worst3 = 0;
    for (int dirn = 0; dirn < 4; ++dirn) for (const Q& off : {tiny, Q(0) - tiny, small, Q(0) - small}) for (int rimOnly = 0; rimOnly < 2; ++rimOnly) {
      const V3 n = dirn == 0 ? V3(q(1), q(0), q(0)) : dirn == 1 ? V3(q(-1), q(0), q(0)) : dirn == 2 ? V3(q(0), q(1), q(0)) : V3(q(0), q(-1), q(0));
      MixedSolid base = toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), EZ, q(1)}, q(0), q(2)});
      if (rimOnly) base = boolean(base, toMixed(ConeSolid{Cone{V3(q(0), q(0), q(3)), V3(q(0), q(0), q(-1)), q(1, 4)}, q(0), q(2)}), Op::Difference);  // (a countersink: a circle of a cone, as in the part)
      try {
        const MixedSolid Hc = boolean(base, toMixed(detail::halfBlock(Plane{n, Q(0)}, (const double[3]){0, 0, 1}, 8)), Op::Intersection); const double vh = volume(Hc);
        const SolidSplit sp = splitByPlane(Hc, Plane{n, off}); const double vb = sp.below.faces.empty() ? 0.0 : volume(sp.below), va = sp.above.faces.empty() ? 0.0 : volume(sp.above);
        CHECK(std::fabs(vb + va - vh) < 1e-9 * vh); CHECK(vb > -1e-12 && va > -1e-12 && vb < vh * (1 + 1e-9) && va < vh * (1 + 1e-9));
        for (const MixedSolid* r : {&sp.below, &sp.above}) if (!r->faces.empty()) CHECK(std::fabs(meshVolume(tessellate(*r, 128)) - volume(*r)) < 4e-3 * vh);
        worst3 = std::max(worst3, std::fabs(vb + va - vh) / vh); ++cuts3;
      } catch (const std::exception& e) { std::printf("    half cylinder %d, off %.3g, cone %d: %s\n", dirn, off.toDouble(), rimOnly, e.what()); CHECK(false); }
    }
    std::printf("  half cylinders with corners in the four directions: %d cuts, parts add up to %.1e\n", cuts3, worst3); }
}

// Cuts next to the points where the curve of a ball and a hole turns round. The pieces of the curve are joined again
// where a vertex is no longer needed, and the joined arc needs one inner point: the code that works in doubles (the
// volume, the display) reads from it which way round the arc goes. The joined arc used to take the candidate with the
// smallest number, which could be a point 1e-13 from an end; for an arc of half a turn the way round was then a guess,
// volume() came out wrong and splitByPlane refused its own correct result (real-model corpus, 2026-12-03, 3 parts).
// Now, where the point taken cannot be told from an end in doubles, the inner point of a joined piece farthest from both ends takes its place. (Honestly: with these kernel-made solids the smallest number
// happens to be a good point too, so the checks below also pass on the old code. What they hold in place is that the
// parts add up, that the mirror halves are equal, and that no inner point sits on an end; the failing case itself is
// the real part, measured in docs/REALCORPUS.md.)
static void testJoinedArcMid() {
  std::printf("[cuts next to the turning points of the curve of a ball and a hole]\n");
  auto midGap = [](const MixedSolid& m) {  // the smallest distance of an inner point of an arc of such a curve from the arc's ends
    double g = 1e300;
    for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) if (e.kind == EKind::Quartic) {
      const double* a = m.verts[e.from].p; const double* b = m.verts[e.to].p; const double* c = m.verts[e.mid].p; double da = 0, db = 0;
      for (int k = 0; k < 3; ++k) { da += (c[k] - a[k]) * (c[k] - a[k]); db += (c[k] - b[k]) * (c[k] - b[k]); }
      g = std::min(g, std::sqrt(std::min(da, db)));
    }
    return g; };
  const Q tiny = Q(1) / (Q(10000000) * Q(1000000));  // 1e-13
  for (const Q& off : {q(1, 4), tiny}) {  // the hole misses the centre by 1/4, or by 1e-13 (the curve is then nearly two circles)
    const MixedSolid A = boolean(ballM(O3, q(4)), cylM(V3(q(-3), off, q(0)), EX, q(1, 4), q(0), q(6)), Op::Difference);
    const double vA = volume(A);
    // known answer: the plane z = 0 is a plane of symmetry
    { SolidSplit s = splitByPlane(A, Plane{EZ, q(0)}); CHECK(near(volume(s.below), vA / 2, 1e-11) && near(volume(s.above), vA / 2, 1e-11)); CHECK(midGap(s.below) > 1e-3 && midGap(s.above) > 1e-3); }
    // 1e-13 beside the turning points, on either side, along both directions across the hole and askew
    double below[2] = {0, 0};
    for (int sg = 0; sg < 2; ++sg) {
      const Q d = sg ? Q(0) - tiny : tiny;
      { SolidSplit s = splitByPlane(A, Plane{EZ, d}); const double vb = volume(s.below), va = volume(s.above); below[sg] = vb;
        CHECK(near(vb + va, vA, 1e-11) && near(vb, vA / 2, 1e-9)); CHECK(midGap(s.below) > 1e-3 && midGap(s.above) > 1e-3);
        CHECK(std::fabs(meshVolume(tessellate(s.below, 96)) - vb) < 3e-3 * vA && std::fabs(meshVolume(tessellate(s.above, 96)) - va) < 3e-3 * vA); }
      { SolidSplit s = splitByPlane(A, Plane{EY, off + d}); const double vb = volume(s.below), va = volume(s.above);
        CHECK(near(vb + va, vA, 1e-11)); CHECK(midGap(s.below) > 1e-3 && midGap(s.above) > 1e-3);
        CHECK(std::fabs(meshVolume(tessellate(s.below, 96)) - vb) < 3e-3 * vA && std::fabs(meshVolume(tessellate(s.above, 96)) - va) < 3e-3 * vA); }
      { SolidSplit s = splitByPlane(A, Plane{V3(q(0), q(1), q(1)), off + d}); const double vb = volume(s.below), va = volume(s.above);
        CHECK(near(vb + va, vA, 1e-11)); CHECK(midGap(s.below) > 1e-3 && midGap(s.above) > 1e-3); }
    }
    CHECK(near(below[0], below[1], 1e-9));
  }
  {  // the same through the generic engine (large operands go there first: the real parts did)
    struct Large { int was; Large() : was(largeOperands()) { largeOperands() = 1; } ~Large() { largeOperands() = was; } } large;
    const MixedSolid A = boolean(ballM(O3, q(4)), cylM(V3(q(-3), q(1, 4), q(0)), EX, q(1, 4), q(0), q(6)), Op::Difference);
    const double vA = volume(A);
    for (const Plane& pl : {Plane{EZ, tiny}, Plane{EY, q(1, 4) - tiny}}) {
      SolidSplit s = splitByPlane(A, pl); const double vb = volume(s.below), va = volume(s.above);
      CHECK(near(vb + va, vA, 1e-11)); CHECK(midGap(s.below) > 1e-3 && midGap(s.above) > 1e-3);
      CHECK(std::fabs(meshVolume(tessellate(s.below, 96)) - vb) < 3e-3 * vA && std::fabs(meshVolume(tessellate(s.above, 96)) - va) < 3e-3 * vA);
    }
  }
}

// A cutting plane that misses an axis by 2^-k (docs/DECISIONS.md, 2026-12-03). Real parts are cut like this: the middle
// of a bounding box, computed in doubles, is one rounding (~1e-19) away from the axis of a hole or of a rounding. The
// circle in which another face meets the surface is then crossed next to the points in which it turns back, and the
// arrangement gave up looking for a box around such a crossing ("no isolating box found for a vertex").
// Judges: the two parts add up to the solid, and each is half of it up to ~2^-k (the solids are symmetric).
static void testNearAxisCut() {
  std::printf("[cutting planes that miss an axis by 2^-k]\n");
  auto p2 = [](unsigned k) { return Q(BigInt(1), BigInt::pow2(k)); };
  const MixedSolid T = toMixed(TorusSolid{Torus{O3, EZ, q(2), q(1, 2)}}); const double vT = 2 * PI * PI * 2 * 0.25;
  for (unsigned k : {30u, 64u, 80u, 250u}) {
    SolidSplit s = splitByPlane(T, Plane{EY, p2(k)});
    CHECK(near(volume(s.below), vT / 2, 1e-8) && near(volume(s.above), vT / 2, 1e-8) && near(volume(s.below) + volume(s.above), vT, 1e-10));
    CHECK(analyze(s.below).closed && analyze(s.above).closed && pieces(s.below).size() == 1 && pieces(s.above).size() == 1);
  }
  // a disc with a bead round it (a cylinder and a torus about the same axis), as the real part that showed this
  const MixedSolid A = boolean(cylM(O3, EZ, q(4), q(0), q(1)), toMixed(TorusSolid{Torus{V3(q(0), q(0), q(1, 2)), EZ, q(2), q(1, 4)}}), Op::Union); const double vA = volume(A);
  for (const Plane& pl : {Plane{EY, p2(80)}, Plane{EX, Q(0) - p2(70)}, Plane{V3(q(3), q(4), q(0)), p2(90)}}) {
    SolidSplit s = splitByPlane(A, pl);
    CHECK(near(volume(s.below), vA / 2, 1e-8) && near(volume(s.above), vA / 2, 1e-8) && near(volume(s.below) + volume(s.above), vA, 1e-10));
    CHECK(analyze(s.below).closed && analyze(s.above).closed);
  }
  // random planes through (almost) the axis of the torus, the offset 2^-63 ... 2^-262 to either side
  unsigned long long st = 20261203; auto rnd = [&]() { st = st * 6364136223846793005ULL + 1442695040888963407ULL; return (unsigned)(st >> 33); };
  int n = 0;
  for (int it = 0; it < 6; ++it) {
    const long long a = (long long)(rnd() % 9) - 4, b = 1 + rnd() % 4; const Q d = p2(63 + rnd() % 200);
    SolidSplit s = splitByPlane(T, Plane{V3(q(a), q(b), q(0)), it % 2 ? d : Q(0) - d});
    CHECK(near(volume(s.below), vT / 2, 1e-8) && near(volume(s.above), vT / 2, 1e-8) && near(volume(s.below) + volume(s.above), vT, 1e-10)); ++n;
  }
  std::printf("  %d random planes\n", n);
}

// A ring added to a solid with many faces far from it (2026-12-03): the faces of an operand without faces on a torus that
// are far from the other operand are passed through also when the other operand has faces cut out of a torus. The solid
// is a screw: a domed head (cylinder, cone through the two circles of the rounding, cap of a sphere) with a square
// recess in the dome, and a shaft with collars (pairs of frusta). The ring is the rounding of the head's rim.
// Known answer: the volume of the screw (closed form without the recess) plus the ring by Pappus. Judges: the same
// Boolean with every face in its chart (GEONEL_NOPASSTORIC), and the mesh. No run may fall back to the way without passing through.
static MixedSolid frustumZ(Q rho1, Q z1, Q rho2, Q z2) {
  const Q zv = z1 - rho1 * (z2 - z1) / (rho2 - rho1); const int up = (z1 - zv).sign(); const Q k = ((rho2 - rho1) / (z2 - z1)) * ((rho2 - rho1) / (z2 - z1));
  const Q t1 = (z1 - zv) * Q(up), t2 = (z2 - zv) * Q(up);
  return toMixed(ConeSolid{Cone{V3(q(0), q(0), zv), V3(q(0), q(0), q(up)), k}, std::min(t1, t2), std::max(t1, t2)});
}
static double pappusRing(double R, double r, double x1, double y1, double x2, double y2, bool ccw) {
  const double a1 = std::atan2(y1, x1), a2 = std::atan2(y2, x2); double th = ccw ? a2 - a1 : a1 - a2; while (th <= 0) th += 2 * PI;
  const double mid = ccw ? a1 + th / 2 : a1 - th / 2, A = 0.5 * r * r * (th - std::sin(th)), dc = 4 * r * std::pow(std::sin(th / 2), 3) / (3 * (th - std::sin(th)));
  return 2 * PI * (R + dc * std::cos(mid)) * A;
}
static void testRingFarFaces() {
  std::printf("[a ring added to a solid with many faces far from it]\n");
  auto fr = [](double ra, double rb, double h) { return PI * h * (ra * ra + ra * rb + rb * rb) / 3; };
  int solved = 0; double worst = 0, worstMesh = 0, tPass = 0, tAll = 0;
  for (int variant = 0; variant < 4; ++variant) {
    const int collars = variant == 0 ? 0 : variant == 1 ? 3 : 6; const bool recess = variant >= 2, slanted = variant == 3;
    // the head: radius 3 from 0 to 9/2, the cone to (14/5, 51/10), the sphere (radius 7/2 about the height 3) above
    MixedSolid s = cylM(O3, EZ, q(9), q(0), q(9, 2));
    s = boolean(s, frustumZ(q(3), q(9, 2), q(14, 5), q(51, 10)), Op::Union);
    s = boolean(s, boolean(ballM(V3(q(0), q(0), q(3)), q(49, 4)), cylM(O3, EZ, q(10000), q(51, 10), q(10)), Op::Intersection), Op::Union);
    double v = PI * 9 * 4.5 + fr(3, 2.8, 0.6) + PI * 1.4 * 1.4 * (3 * 3.5 - 1.4) / 3;
    // the shaft (radius 1 from -14 to 0) and its collars: radius 1 -> 3/2 -> 1 over the height 1, every 2
    s = boolean(s, cylM(O3, EZ, q(1), q(-14), q(0)), Op::Union); v += PI * 14;
    for (int i = 0; i < collars; ++i) {
      const Q z = q(-2 - 2 * i);
      s = boolean(s, frustumZ(q(1), z - q(1, 2), q(3, 2), z), Op::Union); s = boolean(s, frustumZ(q(3, 2), z, q(1), z + q(1, 2)), Op::Union);
      v += 2 * (fr(1, 1.5, 0.5) - PI * 0.5);
    }
    CHECK(near(volume(s), v, 1e-9));
    if (recess) {  // (its walls end on arcs of large circles of the sphere; the slanted one on ellipses' planes that are not upright)
      MixedSolid cut = boxM(q(-1), q(1), q(-1, 2), q(1, 2), q(11, 2), q(10));
      if (slanted) for (int sg : {1, -1}) cut = splitByPlane(cut, Plane{V3(q(sg), q(0), q(1, 7)), q(3, 2)}).below;
      else cut = boxM(q(-1, 2), q(1, 2), q(-1, 2), q(1, 2), q(11, 2), q(10));
      s = boolean(s, cut, Op::Difference); v = volume(s);
    }
    const MixedSolid ring = torusSegment(Torus{V3(q(0), q(0), q(9, 2)), EZ, q(2), q(1)}, q(1), q(0), q(4, 5), q(3, 5), true);
    const double want = v + pappusRing(2, 1, 1, 0, 0.8, 0.6, true);
    try {
      const unsigned long long r0 = g_engine.passRetries, p0 = g_engine.passedBesideTorus; auto t0 = std::chrono::steady_clock::now();
      const MixedSolid a = boolean(s, ring, Op::Union); auto t1 = std::chrono::steady_clock::now();
      CHECK(g_engine.passRetries == r0);
      CHECK(g_engine.passedBesideTorus - p0 >= (unsigned long long)(2 + 2 * collars + (recess ? 5 : 0)));  // (the shaft, its end, the collars, the recess: not in any chart)
      setenv("GEONEL_NOPASSTORIC", "1", 1); setenv("GEONEL_WIDEARCS", "1", 1); setenv("GEONEL_NOHOLES", "1", 1);
      MixedSolid b; bool ok = true; try { b = boolean(s, ring, Op::Union); } catch (const BoolError& e) { ok = false; std::printf("    with every face in its chart: %s\n", e.what()); }
      unsetenv("GEONEL_NOPASSTORIC"); unsetenv("GEONEL_WIDEARCS"); unsetenv("GEONEL_NOHOLES"); auto t2 = std::chrono::steady_clock::now();
      tPass += std::chrono::duration<double>(t1 - t0).count(); tAll += std::chrono::duration<double>(t2 - t1).count();
      const double va = volume(a), mv = meshVolume(tessellate(a, 96));
      CHECK(analyze(a).closed && meshGaps(tessellate(a, 24)) == 0 && a.tori.size() == 1);
      CHECK(near(va, want, 1e-6)); worst = std::max(worst, std::fabs(va - want) / want);
      CHECK(near(mv, want, 4e-3)); worstMesh = std::max(worstMesh, std::fabs(mv - want) / want);
      CHECK(ok); if (ok) { CHECK(near(volume(b), va, 1e-9) && b.faces.size() == a.faces.size() && analyze(b).closed); }
      // taken away again: the solid without the ring
      const MixedSolid back = boolean(a, ring, Op::Difference); CHECK(near(volume(back), v, 1e-6) && analyze(back).closed);
      ++solved;
    } catch (const BoolError& e) { CHECK(false); std::printf("    variant %d: %s\n", variant, e.what()); }
  }
  std::printf("  %d screws with a ring: worst volume difference %.1e (relative; mesh %.1e); %.1f s with far faces passed through, %.1f s with every face in its chart\n", solved, worst, worstMesh, tPass, tAll);
}

// The two parts of a split from ONE arrangement (booleanPair -> booleanGenericPair: the generic engine stops before the
// cells, a copy goes on with the other operation), and the arcs at the vertices of a wall taken in their order
// (Cad::build). Both only save work: the result must be the one of the Booleans made one by one (GEONEL_NOPAIR=1), with a
// box searched around every vertex (GEONEL_SLOWARCS=1).
// Known: plates with round holes cut between and through the holes (volumes in closed form), a solid of revolution
// halved through its axis. Degenerate: planes in a face of the solid (one part empty), through its vertices and edges,
// tangent to a hole, through the apex of every cone of a pin with collars, through the point in which two lumps touch
// (an operand with a vertex in two copies: the engine works on a joined copy of it, and the second operation's copy of
// the engine must point into its own). Judges: the same split one by one and with the boxes, the parts adding up to
// the solid, the display mesh, and - where the special-purpose code takes the pair - its volumes.
static void testSplitFromOneArrangement() {
  std::printf("[the two parts of a split from one arrangement]\n");
  struct Env { std::vector<const char*> ks; Env(std::initializer_list<const char*> l) : ks(l) { for (const char* k : ks) setenv(k, "1", 1); } ~Env() { for (const char* k : ks) unsetenv(k); } };
  struct Large { int was; explicit Large(int v) : was(largeOperands()) { largeOperands() = v; } ~Large() { largeOperands() = was; } };
  struct Case { const char* name; MixedSolid m; std::vector<Plane> cuts; std::vector<std::pair<double, double>> known; };  // known: the volumes of the two parts of the first cuts
  std::vector<Case> cases;
  {  // a plate 12 x 4 x 1 with four round holes of radius 1/2 at x = 3/2, 9/2, 15/2, 21/2
    MixedSolid P = boxM(q(0), q(12), q(0), q(4), q(0), q(1));
    for (int i = 0; i < 4; ++i) P = boolean(P, cylM(V3(q(3 + 6 * i, 2), q(2), q(0)), EZ, q(1, 4), q(-1), q(2)), Op::Difference);
    const double h = PI / 4;  // one hole
    cases.push_back({"plate with four holes", P, {Plane{EX, q(6)}, Plane{EX, q(9, 2)}, Plane{EX, q(1)}, Plane{EX, q(2)}, Plane{EZ, q(1, 2)}, Plane{EY, q(2)},
                                                   Plane{EZ, q(0)}, Plane{EZ, q(1)}, Plane{EX, q(0)}, Plane{EX, q(12)}, Plane{EX, q(13)},                                // in a face of the plate, and past it
                                                   Plane{V3(q(1), q(3), q(0)), q(0)}, Plane{V3(q(1), q(-3), q(0)), q(0)}, Plane{V3(q(1), q(0), q(12)), q(12)},           // through a corner, an edge of the plate
                                                   Plane{V3(q(2), q(1), q(3)), q(11)}, Plane{V3(q(1), q(-1), q(1)), q(4)}},
                     {{24 - 2 * h, 24 - 2 * h}, {18 - 1.5 * h, 30 - 2.5 * h}, {4, 44 - 4 * h}, {8 - h, 40 - 3 * h}, {24 - 2 * h, 24 - 2 * h}, {24 - 2 * h, 24 - 2 * h},
                      {0, 48 - 4 * h}, {48 - 4 * h, 0}, {0, 48 - 4 * h}, {48 - 4 * h, 0}, {48 - 4 * h, 0}}});
  }
  {  // the plate of testRandom: a round hole, a countersink, a spherical dimple
    MixedSolid P = boxM(q(0), q(12), q(0), q(4), q(0), q(1));
    P = boolean(P, cylM(V3(q(2), q(2), q(0)), EZ, q(1), q(-1), q(2)), Op::Difference);
    P = boolean(P, toMixed(ConeSolid{Cone{V3(q(6), q(2), q(-1, 2)), EZ, q(1)}, q(0), q(3)}), Op::Difference);
    P = boolean(P, ballM(V3(q(10), q(2), q(3, 2)), q(1)), Op::Difference);
    cases.push_back({"plate with hole, countersink and dimple", P, {Plane{EX, q(2)}, Plane{EX, q(6)}, Plane{EX, q(10)}, Plane{EY, q(2)}, Plane{EX, q(3)}, Plane{EZ, q(1, 2)}, Plane{V3(q(1), q(2), q(-1)), q(7)}, Plane{V3(q(3), q(-1), q(2)), q(17)}}, {}});
  }
  {  // a plate with a ring groove (faces cut out of a torus)
    const MixedSolid G = boolean(boxM(q(-3), q(3), q(-3), q(3), q(-1, 4), q(1, 4)), toMixed(TorusSolid{Torus{O3, EZ, q(2), q(1, 2)}}), Op::Difference);
    const double v = volume(G);
    cases.push_back({"plate cut through by a torus", G, {Plane{EX, q(0)}, Plane{V3(q(1), q(1), q(0)), q(0)}, Plane{EX, q(2)}, Plane{EX, q(3, 2)}, Plane{EZ, q(0)}, Plane{V3(q(1), q(2), q(5)), q(1, 3)}}, {{v / 2, v / 2}, {v / 2, v / 2}}});
  }
  {  // a pin with two collars about the z axis: every plane through the axis passes the apex of every cone
    MixedSolid s = cylM(O3, EZ, q(1), q(-6), q(0));
    double v = PI * 6; auto fr = [](double ra, double rb, double h) { return PI * h * (ra * ra + ra * rb + rb * rb) / 3; };
    for (int i = 0; i < 2; ++i) { const Q z = q(-2 - 2 * i); s = boolean(s, frustumZ(q(1), z - q(1, 2), q(3, 2), z), Op::Union); s = boolean(s, frustumZ(q(3, 2), z, q(1), z + q(1, 2)), Op::Union); v += 2 * (fr(1, 1.5, 0.5) - PI * 0.5); }
    cases.push_back({"pin with collars", s, {Plane{EX, q(0)}, Plane{V3(q(3), q(4), q(0)), q(0)}, Plane{EZ, q(-2)}, Plane{EZ, q(-3)}, Plane{EX, q(1)}, Plane{V3(q(1), q(0), q(1)), q(-3)}}, {{v / 2, v / 2}, {v / 2, v / 2}, {4 * PI + 3 * (v - 6 * PI) / 4, 2 * PI + (v - 6 * PI) / 4}, {v / 2, v / 2}}});
  }
  {  // two lumps that touch in one point: the common part of a torus and a box whose face touches the inner equator from the hole
    const MixedSolid T3 = boolean(toMixed(TorusSolid{Torus{O3, EZ, q(2), q(1, 2)}}), boxM(q(-1), q(1), q(-3, 2), q(0), q(-1), q(1)), Op::Intersection);
    const MixedSolid T4 = boolean(toMixed(TorusSolid{Torus{O3, EZ, q(2), q(1, 2)}}), boxM(q(-3), q(3), q(-3, 2), q(3), q(-1), q(1)), Op::Intersection);
    for (const MixedSolid* m : {&T3, &T4}) if (hasSplitVertices(*m)) { cases.push_back({"two lumps that touch in a point", *m, {Plane{EX, q(1)}, Plane{EX, q(0)}, Plane{EY, q(2)}, Plane{V3(q(1), q(1), q(1)), q(1)}}, {}}); break; }
    CHECK(cases.size() == 5);  // (one of the two has the vertex in two copies)
  }
  int splits = 0, refusedSame = 0, paired = 0, special = 0, smallPairs = 0, unshared = 0; unsigned long long taken = 0; double worst = 0, worstSum = 0, worstKnown = 0, worstSpecial = 0, tPair = 0, tOne = 0;
  auto vol0 = [](const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); };
  for (const Case& c : cases) {
    const double V = volume(c.m);
    for (size_t ci = 0; ci < c.cuts.size(); ++ci) {
      const Plane& pl = c.cuts[ci]; ++splits;
      SolidSplit a, b, d; std::string ea, eb, ed;
      const unsigned long long p0 = g_engine.pairs; const auto t0 = std::chrono::steady_clock::now();
      const unsigned long long c0 = g_engine.cellsTaken;
      { Large lg(1); try { a = splitByPlane(c.m, pl); } catch (const BoolError& e) { ea = e.stage; } }
      const unsigned long long p1 = g_engine.pairs, c1 = g_engine.cellsTaken; const auto t1 = std::chrono::steady_clock::now(); taken += c1 - c0;
      { Large lg(1); Env off{"GEONEL_NOPAIR"}; try { b = splitByPlane(c.m, pl); } catch (const BoolError& e) { eb = e.stage; } }
      const auto t2 = std::chrono::steady_clock::now();
      { Large lg(1); Env off{"GEONEL_NOPAIR", "GEONEL_SLOWARCS", "GEONEL_SLOWCOVER"}; try { d = splitByPlane(c.m, pl); } catch (const BoolError& e) { ed = e.stage; } }  // (every saving off)
      CHECK(g_engine.pairs == p1 && g_engine.cellsTaken == c1);  // (switched off: no pair, no cell taken over)
      paired += (int)(p1 - p0); tPair += std::chrono::duration<double>(t1 - t0).count(); tOne += std::chrono::duration<double>(t2 - t1).count();
      CHECK(ea == eb && ea == ed);
      if (!ea.empty() || !eb.empty() || !ed.empty()) { ++refusedSame; std::printf("    %s, cut %zu: refused ('%s', one by one '%s', with boxes '%s')\n", c.name, ci, ea.c_str(), eb.c_str(), ed.c_str()); continue; }
      const double vb = vol0(a.below), va = vol0(a.above);
      worstSum = std::max(worstSum, std::fabs(vb + va - V) / V); CHECK(std::fabs(vb + va - V) <= 1e-9 * V);
      for (const SolidSplit* o : {&b, &d}) {
        CHECK(o->below.faces.size() == a.below.faces.size() && o->above.faces.size() == a.above.faces.size());
        CHECK(o->below.verts.size() == a.below.verts.size() && o->above.verts.size() == a.above.verts.size());
        const double e = std::max(std::fabs(vol0(o->below) - vb), std::fabs(vol0(o->above) - va)) / V; worst = std::max(worst, e); CHECK(e <= 1e-12);
      }
      for (const MixedSolid* m : {&a.below, &a.above}) {
        if (m->faces.empty()) continue;
        const MTopo t = analyze(*m), u = analyze(m == &a.below ? b.below : b.above);
        CHECK(t.closed && t.F == u.F && t.E == u.E && t.V == u.V && t.S == u.S && t.genus == u.genus);
        CHECK(meshGaps(tessellate(*m, 24)) == 0); CHECK(near(meshVolume(tessellate(*m, 96)), volume(*m), 3e-3));
      }
      // one arrangement, but every cell asked again by the second operation; and the tables of the operand faces off
      if (ci % 3 == 0) {
        Large lg(1); Env off{"GEONEL_NOCELLSHARE", "GEONEL_SLOWCOVER"}; SolidSplit u; const unsigned long long cu = g_engine.cellsTaken, pu = g_engine.pairs;
        u = splitByPlane(c.m, pl); ++unshared;
        CHECK(g_engine.cellsTaken == cu && g_engine.pairs - pu == p1 - p0);
        CHECK(u.below.faces.size() == a.below.faces.size() && u.above.faces.size() == a.above.faces.size() && u.below.verts.size() == a.below.verts.size() && u.above.verts.size() == a.above.verts.size());
        CHECK(std::max(std::fabs(vol0(u.below) - vb), std::fabs(vol0(u.above) - va)) <= 1e-12 * V);
      }
      if (ci < c.known.size()) { const double e = std::max(std::fabs(vb - c.known[ci].first), std::fabs(va - c.known[ci].second)) / V; worstKnown = std::max(worstKnown, e); CHECK(e <= 1e-9); if (e > 1e-9) std::printf("    %s, cut %zu: %.12g and %.12g against %.12g and %.12g\n", c.name, ci, vb, va, c.known[ci].first, c.known[ci].second); }
      // small operands (as boolean() sees them): the special-purpose code where it takes them - the other engine; where it
      // refuses both parts (a solid with a torus: always), the generic engine makes them from one arrangement
      {
        Large lg(1000000); SolidSplit s; bool ok = true; const unsigned long long ps = g_engine.pairs;
        try { s = splitByPlane(c.m, pl); } catch (const BoolError&) { ok = false; }
        smallPairs += (int)(g_engine.pairs - ps);  // (refused by the special-purpose code for both parts: one arrangement after all)
        if (!c.m.tori.empty()) CHECK(ok && g_engine.pairs - ps == 1);
        if (ok) { special += c.m.tori.empty(); const double e = std::max(std::fabs(vol0(s.below) - vb), std::fabs(vol0(s.above) - va)) / V; worstSpecial = std::max(worstSpecial, e); CHECK(e <= 1e-9); }
      }
    }
  }
  // two other operations of one pair of solids: the union and the common part (|A + B| + |A * B| = |A| + |B|), the two differences
  int pairs2 = 0;
  {
    Large lg(1);
    const MixedSolid A = cases[1].m, B = boolean(cylM(V3(q(5), q(1), q(1, 2)), EX, q(1, 9), q(-2), q(6)), ballM(V3(q(9), q(1), q(1, 2)), q(4, 9)), Op::Union);
    const double vA = volume(A), vB = volume(B);
    const std::vector<std::pair<Op, Op>> opPairs{{Op::Union, Op::Intersection}, {Op::Difference, Op::Intersection}, {Op::Intersection, Op::Union}};
    for (const auto& ops : opPairs) {
      MixedSolid x, y; const unsigned long long p0 = g_engine.pairs;
      booleanPair(A, B, ops.first, ops.second, x, y); pairs2 += (int)(g_engine.pairs - p0);
      const MixedSolid x1 = boolean(A, B, ops.first), y1 = boolean(A, B, ops.second);
      CHECK(x.faces.size() == x1.faces.size() && y.faces.size() == y1.faces.size() && analyze(x).closed && analyze(y).closed);
      CHECK(near(volume(x), volume(x1), 1e-12) && near(volume(y), volume(y1), 1e-12));
      if (ops.first == Op::Difference) CHECK(near(volume(x) + volume(y), vA, 1e-9)); else CHECK(near(volume(x) + volume(y), vA + vB, 1e-9));
    }
    // an operand that is empty, and one far away: nothing to arrange - made one by one, with the same answers
    MixedSolid x, y; booleanPair(A, boxM(q(100), q(101), q(0), q(1), q(0), q(1)), Op::Intersection, Op::Difference, x, y);
    CHECK(x.faces.empty() && near(volume(y), vA, 1e-12));
  }
  std::printf("  %d splits of %zu solids: %d refused (the same way all three times), %d made as a pair; against one by one and against the boxes: volumes within %.1e, the same faces\n", splits, cases.size(), refusedSame, paired, worst);
  std::printf("  the parts add up to %.1e, the known volumes to %.1e; %d splits also by the special-purpose code: within %.1e; %d other pairs of operations; %.1f s as pairs, %.1f s one by one\n", worstSum, worstKnown, special, worstSpecial, pairs2, tPair, tOne);
  std::printf("  cells taken over from the first operation: %llu; %d splits again with every cell asked twice and the operand faces found by the loops: the same; %d splits of small operands that the special-purpose code refused, from one arrangement\n", taken, unshared, smallPairs);
  CHECK(refusedSame == 0); CHECK(paired >= splits * 2 / 3); CHECK(special >= 10); CHECK(pairs2 == 3); CHECK(taken > 0); CHECK(unshared >= 10); CHECK(smallPairs >= 10);
}

// The block that cuts by a plane (ops.hpp: halfBlock) is as large as the solid needs, however long the numbers of the
// plane's equation make its normal: one face in the plane, everything within `reach` of the centre on the side below
// inside, and no edge longer than the reach, the distance to the plane and the margins ask for. (The margins used to be
// counted in the directions n x e and n x (n x e), as long as |n| and |n|^2: a plane written with a normal of length
// 15 got a block 460 wide around a solid of the size 1, and the way through boxes refused the cut.)
static void testHalfBlock() {
  std::printf("[the block of a cut: the same size whatever the length of the plane's normal]\n");
  struct Dim { bool ok = false; double e[3] = {0, 0, 0}; };  // the lengths of the edges: two in the plane, one along the normal
  auto dims = [&](const Plane& pl, const double c[3], double reach) {
    Dim d; const Solid B = detail::halfBlock(pl, c, reach); if (B.verts.size() != 8) return d;
    int on = 0, below = 0; for (const V3& x : B.verts) { const int sg = (dot(pl.n, x) - pl.d).sign(); on += sg == 0; below += sg < 0; }
    if (on != 4 || below != 4) return d;  // (exactly: a face in the plane, the rest below)
    // the three edges at a corner in the plane (exactly at right angles), and the centre between the pairs of faces
    int o = 0; while ((dot(pl.n, B.verts[(size_t)o]) - pl.d).sign() != 0) ++o;
    std::vector<V3> ed; for (int b = 0; b < 3; ++b) ed.push_back(B.verts[(size_t)(o ^ (1 << b))] - B.verts[(size_t)o]);
    if (dot(ed[0], ed[1]).sign() != 0 || dot(ed[0], ed[2]).sign() != 0 || dot(ed[1], ed[2]).sign() != 0) return d;
    std::sort(ed.begin(), ed.end(), [&](const V3& a, const V3& b) { return isZero(cross(a, pl.n)) < isZero(cross(b, pl.n)); });  // (the one along the normal last)
    if (!isZero(cross(ed[2], pl.n)) || dot(ed[2], pl.n).sign() >= 0) return d;
    d.ok = true;
    for (int b = 0; b < 3; ++b) {
      const double len = std::sqrt(dot(ed[(size_t)b], ed[(size_t)b]).toDouble()); d.e[b] = len; double t = 0;
      for (int k = 0; k < 3; ++k) t += (c[k] - B.verts[(size_t)o][k].toDouble()) * ed[(size_t)b][k].toDouble() / len;  // the centre along this edge, from the corner
      if (b < 2 ? !(t >= reach && len - t >= reach) : !(len - t >= reach)) d.ok = false;  // (along the normal: t <= 0 where the centre is above the plane)
    }
    return d; };
  { // known: the plane z = 0, the centre at the origin, reach 1: 2 reach + 4 of margin and 1 more to each side
    const double c[3] = {0, 0, 0}; const Dim d = dims(Plane{EZ, q(0)}, c, 1); CHECK(d.ok && d.e[0] == 14 && d.e[1] == 14 && d.e[2] == 7); }
  { // degenerate: the same plane written with numbers a million times as large, and a million times as small
    const double c[3] = {0, 0, 0};
    const Dim a = dims(Plane{V3(q(0), q(0), q(1000000)), q(0)}, c, 1), b = dims(Plane{V3(q(0), q(0), q(1, 1000000)), q(0)}, c, 1);
    CHECK(a.ok && b.ok); for (int k = 0; k < 3; ++k) { CHECK(a.e[k] >= (k < 2 ? 14 : 7) * 0.99 && a.e[k] <= (k < 2 ? 14 : 7) * 1.01); CHECK(b.e[k] >= (k < 2 ? 14 : 7) * 0.99 && b.e[k] <= (k < 2 ? 14 : 7) * 1.01); } }
  { // a family: random planes, centres and reaches, each plane written with its normal 1, 7, 4096 and 1 / 64 times as long
    std::mt19937 rng(20261207); std::uniform_int_distribution<int> N(-9, 9), C(-640, 640); int tried = 0; double widest = 0;
    for (int it = 0; it < 200; ++it) {
      V3 n(q(N(rng)), q(N(rng)), q(N(rng))); if (isZero(n)) continue;
      const double c[3] = {C(rng) / 64.0, C(rng) / 64.0, C(rng) / 64.0}, reach = 0.25 + (rng() % 64) / 8.0; const Q d0 = q(C(rng), 32);
      const double nl = std::sqrt(dot(n, n).toDouble()), dist = std::fabs(n[0].toDouble() * c[0] + n[1].toDouble() * c[1] + n[2].toDouble() * c[2] - d0.toDouble()) / nl, R = 2 * reach + 2 * dist + 5;
      Dim first; bool ok = true;
      for (const Q& f : {q(1), q(7), q(4096), q(1, 64)}) {
        const Dim d = dims(Plane{n * f, d0 * f}, c, reach); if (!d.ok) { ok = false; break; }
        if (!first.ok) first = d;
        for (int k = 0; k < 3; ++k) { if (!(d.e[k] <= (k < 2 ? 2 : 1) * R * 1.02 && std::fabs(d.e[k] - first.e[k]) <= 0.02 * first.e[k])) ok = false; widest = std::max(widest, d.e[k] / ((k < 2 ? 2 : 1) * R)); }
      }
      CHECK(ok); ++tried;
    }
    std::printf("  %d planes, each written four ways; the longest edge against 2 reach + 2 distance + 5: %.3f\n", tried, widest); CHECK(tried >= 190); }
}

// The display mesh of faces that are thin and bend, and of edges that bend more than their parameter says (2026-12-07;
// display.hpp). Two faults that had nothing to do with the size of the solid, both found on real parts, both with a mesh
// that closed - so that neither meshGaps nor meshSound saw them:
//  - the rounding of a long edge (a quarter of a cylinder of the radius r along an edge of the length L, r / L under
//    0.014) went to the zip for slivers and was drawn flat, as the chamfer of that edge: the mesh held L r^2 (pi / 4 - 1 / 2)
//    too little, at any number of facets;
//  - the curve between a thin cylinder and a thick one was sampled by the angle about the thick one alone: half a turn
//    about the thin one with four chords, at any number of facets.
// The judges are closed formulas. A rounded edge: the mesh of the rounding is the prism over the chords of its quarter
// circle, so the mesh must hold less than the solid by L times the area between the quarter circle and its chords -
// for n facets per turn between that of n / 4 chords and that of n / 4 + 1. A pin through a thick cylinder: the integral
// of the chord of the thick one over the disc of the thin one (one smooth integral, by Simpson's rule), and the mesh
// within the sagittas of both cylinders at n facets.
static void testThinFaceMesh() {
  std::printf("[the display mesh of thin faces that bend, and of the curve between a thin and a thick cylinder]\n");
  auto segArea = [](double r, int s) { return r * r * (PI / 4 - 0.5 * s * std::sin(PI / (2 * s))); };  // between a quarter circle and its s chords
  int nFillet = 0, nPin = 0, nZip = 0; double worstFillet = 0, worstPin = 0;
  // a box x0..x0+L, 0..W, 0..H with the edge along x at (y, z) = (0, 0) rounded by r; all four edges along x with `all`
  auto rounded = [&](const Q& L, const Q& W, const Q& H, const Q& r, bool all) {
    MixedSolid g = boxM(q(0), L, q(0), W, q(0), H); const double l = L.toDouble(), w = W.toDouble(), h = H.toDouble();
    for (auto yz : {std::pair<double, double>{0, 0}, {w, 0}, {w, h}, {0, h}}) { g = filletEdge(g, vertexAt(g, 0, yz.first, yz.second), vertexAt(g, l, yz.first, yz.second), r); if (!all) break; }
    return g;
  };
  auto checkRounded = [&](const char* what, const Q& L, const Q& W, const Q& H, const Q& r, bool all, bool thin) {
    MixedSolid g;
    try { g = rounded(L, W, H, r, all); } catch (const BoolError& e) { std::printf("    %s: %s: %s\n", what, e.stage.c_str(), e.what()); CHECK(false); return; }
    const double l = L.toDouble(), rd = r.toDouble(), box = l * W.toDouble() * H.toDouble(), k = all ? 4 : 1, v = volume(g), want = box - k * l * rd * rd * (1 - PI / 4);
    CHECK(analyze(g).closed); CHECK(g.faces.size() == (size_t)(6 + k)); CHECK(std::fabs(v - want) <= 1e-9 * box); CHECK(meshSound(g));
    if (!(std::fabs(v - want) <= 1e-9 * box)) std::printf("    %s: volume %.12g, expected %.12g\n", what, v, want);
    for (int n : {24, 96, 192}) {
      const auto before = detail::sliverStats(); const DisplayMesh d = tessellate(g, n); const auto after = detail::sliverStats();
      const double mv = meshVolume(d), less = (v - mv) / (k * l), lo = segArea(rd, n / 4 + 1), hi = segArea(rd, n / 4); const size_t gaps = meshGaps(d);
      std::vector<char> has(g.faces.size(), 0); for (int fi : d.face) has[(size_t)fi] = 1;
      size_t bare = 0; for (char c : has) if (!c) ++bare;
      // (the doubles: the sum over the triangles is good to 1e-13 of the box or so; the rounding itself may be 1e-8 of it)
      const double slack = 1e-12 * box / (k * l);
      const bool ok = gaps == 0 && bare == 0 && less >= lo * (1 - 1e-6) - slack && less <= hi * (1 + 1e-6) + slack;
      CHECK(gaps == 0); CHECK(bare == 0); CHECK(less >= lo * (1 - 1e-6) - slack); CHECK(less <= hi * (1 + 1e-6) + slack);
      CHECK(std::fabs(mv - v) <= meshVolumeEstimate(g, d, n) + 1e-12 * box);  // (the general judge: no more than the facets may cost)
      // a thin one went through the chart (a tessellation may run twice: once per unit of length), and none came back to the zip
      if (thin) { CHECK(after[0] - before[0] >= (long long)k); CHECK(after[1] == before[1]); }
      if (hi > 100 * slack) worstFillet = std::max(worstFillet, less / hi);
      if (!ok) std::printf("    %s, %d per turn: %zu gaps, %zu faces without triangles, the mesh holds %.6g less per length and edge; between %.6g and %.6g expected (the chamfer: %.6g)\n", what, n, gaps, bare, less, lo, hi, rd * rd * (PI / 4 - 0.5));
      ++nFillet;
    }
  };
  // known: one rounded edge 2 long of the radius 1/100, and the bar with all four of its long edges rounded (as the square tube of the corpus)
  checkRounded("a rounded edge, r / L = 1/200", q(2), q(1), q(1), q(1, 100), false, true);
  checkRounded("a bar with four rounded edges, r / L = 1/200", q(2), q(1), q(1), q(1, 100), true, true);
  // the family: r / L from 1e-1 to 1e-4 (and 1e-6: as thin as the doubles of a box of the size 1 allow)
  for (auto rl : {std::pair<long long, long long>{1, 5}, {3, 50}, {3, 100}, {1, 50}, {1, 150}, {1, 500}, {1, 5000}, {1, 500000}}) {
    char what[96]; std::snprintf(what, sizeof what, "a rounded edge, r / L = %lld/%lld", rl.first, 2 * rl.second);
    checkRounded(what, q(2), q(1), q(1), q(rl.first, rl.second), false, 2 * 1.4142135623730951 * rl.first < 0.02 * 2 * rl.second);
  }
  // degenerate: a very short face (an edge 1/1000 long, rounded wide and rounded thin), and a face thin both ways
  checkRounded("a short rounded edge, L = 1/1000, r = 1/10", q(1, 1000), q(1), q(1), q(1, 10), false, false);
  checkRounded("a short rounded edge, L = 1/1000, r = 1/100000", q(1, 1000), q(1), q(1), q(1, 100000), false, true);
  checkRounded("a thin plate with a rounded edge", q(3), q(1), q(1, 1000), q(1, 2000), false, true);
  // random boxes and radii (r / L log-uniform between 1e-4 and 1e-1)
  { std::mt19937 rng(20261207);
    for (int it = 0; it < 12; ++it) {
      const long long L = 1 + (long long)(rng() % 5), W = 1 + (long long)(rng() % 3), H = 1 + (long long)(rng() % 3); const double e = -4 + 3 * (double)(rng() % 1000) / 999;
      const long long den = std::max(3LL, (long long)std::llround(1 / (std::pow(10.0, e) * (double)L)));
      char what[96]; std::snprintf(what, sizeof what, "random %d: box %lld x %lld x %lld, r = 1/%lld", it, L, W, H, den);
      checkRounded(what, q(L), q(W), q(H), q(1, den), it % 3 == 0, 1.4142135623730951 / (double)den < 0.02 * (double)L);
    } }
  // a sliver that does not bend stays with the zip (a cylinder touching the top of a block inside a ball leaves a face
  // 5e-5 wide on the sphere; tests_generic has it for the gaps): nothing of it goes to the chart
  {
    MixedSolid A = toMixed(makePrism({{{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(0)}, {q(0), q(0)}, {q(0), q(2)}, {q(-3), q(2)}}}, q(-1), q(1)));
    MixedSolid R = boolean(boolean(A, ballM(V3(q(-1, 2), q(0), q(1, 2)), q(9, 16)), Op::Difference), cylM(V3(q(-3, 2), q(1, 2), q(0)), EX, q(1), q(-3), q(5, 2)), Op::Difference);
    for (int n : {24, 48, 96}) { const auto before = detail::sliverStats(); const DisplayMesh d = tessellate(R, n); CHECK(meshGaps(d) == 0); CHECK(detail::sliverStats() == before); ++nZip; }
    CHECK(std::fabs(meshVolume(tessellate(R, 256)) - volume(R)) < 1e-3); CHECK(meshSound(R));
  }
  // The curve between a thin and a thick cylinder. The pin: the thin cylinder (radius r, along x, its axis at the
  // height d above that of the thick one) inside the thick one (radius R, along z); the hole: the thick one without it.
  auto pinVolume = [](double R, double r, double d) {  // the integral of 2 sqrt(R^2 - y^2) over the disc (y - d)^2 + z^2 <= r^2; y = d + r sin t
    const int N = 4000; double s = 0;
    for (int i = 0; i <= N; ++i) { const double t = -PI / 2 + PI * i / N, y = d + r * std::sin(t), f = 4 * r * r * std::cos(t) * std::cos(t) * std::sqrt(R * R - y * y); s += f * (i == 0 || i == N ? 1 : i % 2 ? 4 : 2); }
    return s * PI / N / 3;
  };
  auto checkPin = [&](const char* what, long long Rn, long long Rd, long long rn, long long rd2, long long dn, long long dd) {
    const double R = (double)Rn / Rd, r = (double)rn / rd2, d = (double)dn / dd, vp = pinVolume(R, r, d);
    const MixedSolid thick = cylM(O3, EZ, q(Rn * Rn, Rd * Rd), q(-1), q(1)), thin = cylM(V3(q(0), q(dn, dd), q(0)), EX, q(rn * rn, rd2 * rd2), q(-2 * Rn - Rd, Rd), q(2 * Rn + Rd, Rd));
    // (the pin twice, with the operands either way round: which cylinder the curve is described on follows their order)
    for (int which = 0; which < 3; ++which) {
      MixedSolid g; const char* name = which == 0 ? "pin" : which == 1 ? "pin, the thick cylinder first" : "hole";
      try { g = which == 0 ? boolean(thin, thick, Op::Intersection) : which == 1 ? boolean(thick, thin, Op::Intersection) : boolean(thick, thin, Op::Difference); } catch (const BoolError& e) { std::printf("    %s (%s): %s: %s\n", what, name, e.stage.c_str(), e.what()); CHECK(false); continue; }
      const double v = volume(g), want = which == 2 ? 2 * PI * R * R - vp : vp;
      CHECK(analyze(g).closed); CHECK(std::fabs(v - want) <= 1e-9 * want); CHECK(meshSound(g));
      if (!(std::fabs(v - want) <= 1e-9 * want)) std::printf("    %s (%s): volume %.12g, expected %.12g\n", what, name, v, want);
      for (int n : {24, 96, 384}) {
        const DisplayMesh dm = tessellate(g, n); const double mv = meshVolume(dm); const size_t gaps = meshGaps(dm);
        // what n facets per turn may cost: the wall of the pin as an n-gon (pi r^2 less its n-gon, over the length 2 R), and
        // its two ends on the thick cylinder (their area pi r^2 times the sagitta of a facet of the thick one), 1.5 times
        // (the chords of the curve do not lie on either polygon)
        // (the hole: and the thick cylinder itself as an n-gon, 2 high - which leaves little to see of the pin; the pin is the sharp one)
        const double tol = 1.5 * (2 * R * r * r * (PI - 0.5 * n * std::sin(2 * PI / n)) + 2 * PI * r * r * R * (1 - std::cos(PI / n))) + (which == 2 ? 2 * R * R * (PI - 0.5 * n * std::sin(2 * PI / n)) : 0);
        CHECK(gaps == 0); CHECK(std::fabs(mv - v) <= tol); CHECK(std::fabs(mv - v) <= meshVolumeEstimate(g, dm, n));
        worstPin = std::max(worstPin, std::fabs(mv - v) / tol);
        if (gaps || !(std::fabs(mv - v) <= tol)) std::printf("    %s (%s), %d per turn: %zu gaps, mesh volume %.9g, volume %.9g: off by %.3g, allowed %.3g\n", what, name, n, gaps, mv, v, std::fabs(mv - v), tol);
        ++nPin;
      }
    }
  };
  // known: radii 5 and 1/4, the axes crossing; then ratios from 2 to 80, and the axes apart (up to a pin that all but touches the thick one's side)
  checkPin("R = 5, r = 1/4, axes crossing", 5, 1, 1, 4, 0, 1);
  checkPin("R = 1, r = 1/2", 1, 1, 1, 2, 0, 1);
  checkPin("R = 2, r = 1/4, axes 1 apart", 2, 1, 1, 4, 1, 1);
  checkPin("R = 4, r = 1/20", 4, 1, 1, 20, 0, 1);
  checkPin("R = 4, r = 1/20, axes 3.9 apart", 4, 1, 1, 20, 39, 10);
  checkPin("R = 3, r = 1/100, axes 1/3 apart", 3, 1, 1, 100, 1, 3);
  { std::mt19937 rng(7122026);
    for (int it = 0; it < 8; ++it) {
      const long long Rn = 2 + (long long)(rng() % 5), rd2 = 2 + (long long)(rng() % 40), dn = (long long)(rng() % 17) - 8;  // r = 1 / rd2, the axes dn / 8 * (R - 1) apart: the pin stays inside
      char what[96]; std::snprintf(what, sizeof what, "random %d: R = %lld, r = 1/%lld, axes %lld/8 apart", it, Rn, rd2, dn * (Rn - 1));
      checkPin(what, Rn, 1, 1, rd2, dn * (Rn - 1), 8);
    } }
  std::printf("  %d meshes of rounded edges (the mesh holds at most %.6f of the allowed difference less), %d of pins and holes (at most %.3f of the allowed difference off), %d of a flat sliver\n", nFillet, worstFillet, nPin, worstPin, nZip);
}

// ---- the volume next to a plane that is all but parallel to an axis or a ruling (2026-12-13, docs/DECISIONS.md).
// The cylinder of radius 5 round the z axis between z = -1 and 1, and inside it a block with one upright edge near the
// cylinder: from (px (1 - e), py (1 - e), -8), px^2 + py^2 = 25, along (0, -+t, 1) up to z = 8, 2 wide towards the axis
// in x and in y. e < 0: the edge is 5 |e| outside the cylinder, which cuts a sliver off the block. The leaning face of
// the block is a plane at the slope t to the axis: it cuts the cylinder in an ellipse with a half axis of 5 / t whose
// centre is |py| / t away. volume() counted the arc on it from that centre and was wrong by about 1e-16 / t times the
// size of the solid - the three results were right, their volumes were not, and the two identities held all the same
// (the same error in all three). The referee here is the formula: 8 less the corner cut off, integrated over z.
static MixedSolid edgeBlock(int px, int py, const Q& e, const Q& t) {
  const Q one = q(1) - e, sx = q(px < 0 ? 1 : -1), sy = q(py < 0 ? 1 : -1);
  const V3 o = V3(q(px) * one, q(py) * one, q(-8)), U = V3(sx * q(2), q(0), q(0)), V = V3(q(0), sy * q(2), q(0)), W = V3(q(0), sy * t * q(16), q(16));
  return toMixed(dot(cross(U, V), W).sign() > 0 ? detail::makeBlock(o, U, V, W) : detail::makeBlock(o, V, U, W));
}
// the area cut off the corner (x0, y1), x0, y1 > 0, of a rectangle by the circle of radius 5: the triangle between the
// corner and the two points where its sides leave the circle, less the segment between their chord and the circle
static double cornerCut(double x0, double y1) {
  if (x0 * x0 + y1 * y1 <= 25) return 0;
  const double a = x0 - std::sqrt(25 - y1 * y1), b = y1 - std::sqrt(25 - x0 * x0), d = 2 * std::asin(std::hypot(a, b) / 10);
  const double seg = d < 0.1 ? d * d * d / 6 * (1 - d * d / 20 * (1 - d * d / 42)) : d - std::sin(d);
  return 0.5 * a * b - 12.5 * seg;
}
static double edgeCommon(int px, int py, double e, double t) {  // the volume of the common part (Simpson over z; the cut is smooth in z)
  const int N = 64; double s = 0;
  for (int i = 0; i <= N; ++i) { const double z = -1 + 2.0 * i / N; s += (i == 0 || i == N ? 1 : i % 2 ? 4 : 2) * cornerCut(std::abs(px) * (1 - e), std::abs(py) * (1 - e) - t * (z + 8)); }
  return 8 - s * 2 / (3 * N);
}
static Q tenTo(int k) { Q r = q(1); for (int i = 0; i < k; ++i) r = r * q(10); return r; }
static void testSlopedPlaneVolume() {
  std::printf("[the volume next to a plane all but parallel to an axis or a ruling]\n");
  const MixedSolid A = cylM(O3, EZ, q(25), q(-1), q(1)); const double va = 50 * PI; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
  { // (1) the placement in which it was found: e = -1e-9, t = 1e-11. The sliver is 5e-17: the common part is 8.
    const Q e = q(-1) / tenTo(9), t = q(1) / tenTo(11); const MixedSolid B = edgeBlock(3, 4, e, t); CHECK(near(volume(B), 64, 1e-13));
    const double want[3] = {va + 56, 8, va - 8}; MixedSolid R[3];
    for (int k = 0; k < 3; ++k) { R[k] = boolean(A, B, ops[k]); const double v = volume(R[k]); CHECK(near(v, want[k], 1e-13)); if (!near(v, want[k], 1e-13)) std::printf("    operation %d: %.15g, the formula %.15g\n", k, v, want[k]);
      const MTopo tp = analyze(R[k]); CHECK(tp.closed && tp.manifold && tp.genus == 0 && tp.S == 1); }
    { const MTopo tp = analyze(R[1]); CHECK(tp.V == 10 && tp.E == 15 && tp.F == 7); }  // the slab of the block with one corner cut off
    // the three solids themselves, point by point, against the two formulas in exact arithmetic - a grid over both, and
    // a fine one round the sliver (the corner of the block is at (3 + 3e-9, 4 + 3.92e-9); steps of 2e-10)
    auto inA = [&](const V3& p) { const int a = (q(25) - p[0] * p[0] - p[1] * p[1]).sign(), b = (q(1) - p[2] * p[2]).sign(); return (a > 0 && b > 0) ? 1 : (a < 0 || b < 0) ? -1 : 0; };
    auto inB = [&](const V3& p) { int mn = 1; const Q c = (p[2] + q(8)) / q(16), w[3] = {(q(3) * (q(1) - e) - p[0]) / q(2), (q(4) * (q(1) - e) - t * q(16) * c - p[1]) / q(2), c};
      for (const Q& x : w) mn = std::min(mn, std::min(x.sign(), (q(1) - x).sign())); return mn; };
    const Q h = q(2) / tenTo(10);
    for (int k = 0; k < 3; ++k) { PointLocator L(R[k]); int n = 0, wrong = 0, sliver = 0;
      auto ask = [&](const V3& p) { const int a = inA(p), b = inB(p); if (a == 0 || b == 0) return; const bool want = k == 0 ? (a > 0 || b > 0) : k == 1 ? (a > 0 && b > 0) : (a > 0 && b < 0);
        ++n; if (b > 0 && (q(1) - p[2] * p[2]).sign() > 0 && (q(25) - p[0] * p[0] - p[1] * p[1]).sign() < 0) ++sliver; if ((L.at(p) > 0) != want) ++wrong; };
      for (int i = -11; i <= 11; i += 2) for (int j = -11; j <= 11; j += 2) for (int l = -9; l <= 9; l += 3) ask(V3(q(i, 2) + q(1, 97), q(j, 2) + q(1, 89), q(l, 5) + q(1, 83)));
      for (int i = -8; i <= 48; i += 2) for (int j = -8; j <= 48; j += 2) for (int l = -1; l <= 1; ++l) ask(V3(q(3) + q(3) / tenTo(9) - h * q(i) - h * q(1, 7), q(4) + q(39) / tenTo(10) - h * q(j) - h * q(1, 11), q(l * 9, 10) + q(1, 1000)));
      for (int i = -8; i <= 48; i += 4) for (int j = -8; j <= 48; j += 4) for (int l = -1; l <= 1; l += 2) for (int d = -1; d <= 1; d += 2) ask(V3(q(3) + q(3) / tenTo(9) - h * q(i) - h * q(1, 7), q(4) + q(39) / tenTo(10) - h * q(j) - h * q(1, 11), q(l) + h * q(d)));  // just inside and outside the two caps
      CHECK(wrong == 0 && n > 3000 && sliver > 100); std::printf("  operation %d: %d points (%d of them in the sliver between the corner of the block and the cylinder), %d wrong\n", k, n, sliver, wrong); }
  }
  { // (2) known answers: the corner cut in 60 digits (a script outside the repository: the same formula in decimal arithmetic, 40 Gauss points over z)
    struct Row { int e, t, m; double v; };
    const Row rows[] = {{3, 0, 0, 7.9999478933700816}, {3, 6, 1, 7.9999480267361278}, {3, 9, 1, 7.9999478935035331}, {3, 11, 1, 7.9999478933714157}, {3, 13, 1, 7.9999478933700949}, {3, 15, 1, 7.9999478933700816},
                        {6, 12, 1, 7.9999999999479172}, {2, 14, 1, 7.9947681143025093}, {9, 11, 1, 8.0}, {4, 8, 3, 7.9999994795433533}, {5, 10, 7, 7.9999999947925771}};
    double worst = 0, worstF = 0;
    for (const Row& r : rows) { const Q e = q(-1) / tenTo(r.e), t = q(r.m) / tenTo(r.t); const MixedSolid B = edgeBlock(3, 4, e, t); double v[3];
      for (int k = 0; k < 3; ++k) v[k] = volume(boolean(A, B, ops[k]));
      const double d = std::max(std::fabs(v[1] - r.v), std::max(std::fabs(v[0] - (va + 64 - r.v)), std::fabs(v[2] - (va - r.v))));
      worst = std::max(worst, d); CHECK(d < 1e-11); if (!(d < 1e-11)) std::printf("    e -1e-%d, t %de-%d: %.15g %.15g %.15g, the common part is %.15g\n", r.e, r.m, r.t, v[0], v[1], v[2], r.v);
      worstF = std::max(worstF, std::fabs(edgeCommon(3, 4, e.toDouble(), t.toDouble()) - r.v)); }
    CHECK(worstF < 1e-13);  // (the referee of (4), in doubles, against the same table)
    std::printf("  %d placements with a known answer: worst %.1e (the formula in doubles against the table: %.1e)\n", (int)(sizeof rows / sizeof rows[0]), worst, worstF);
  }
  { // (3) degenerate: the edge inside (nothing cut off, at any slope), the foot of the edge on the cylinder (e = 0: the edge leans in), no slope at all
    int solved = 0, refusedN = 0;
    auto one = [&](const Q& e, const Q& t, double want) { const MixedSolid B = edgeBlock(3, 4, e, t);
      for (int k = 0; k < 3; ++k) { try { const double v = volume(boolean(A, B, ops[k])), w = k == 0 ? va + 64 - want : k == 1 ? want : va - want; ++solved; CHECK(near(v, w, 1e-13)); if (!near(v, w, 1e-13)) std::printf("    e %.1e, t %.1e, operation %d: %.15g, the formula %.15g\n", e.toDouble(), t.toDouble(), k, v, w); }
        catch (const BoolError& er) { ++refusedN; CHECK(er.stage == "unsupported" || er.stage == "degenerate"); } } };
    one(q(1) / tenTo(12), q(1) / tenTo(11), 8); one(q(1) / tenTo(9), q(1) / tenTo(14), 8); one(q(1) / tenTo(3), q(1) / tenTo(12), 8);
    one(q(0), q(1) / tenTo(11), 8); one(q(0), q(1) / tenTo(6), 8); one(q(-1) / tenTo(9), q(0), 8); one(q(-1) / tenTo(12), q(1) / tenTo(15), 8);
    CHECK(solved >= 15); std::printf("  degenerate placements: %d operations solved and right, %d refused\n", solved, refusedN);
  }
  { // (4) random: the edge at any of the eight points (+-3, +-4), (+-4, +-3), e from -1e-2 to -1e-12, t below e / 10 down to 1e-16
    std::mt19937 rng(3131); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    const int PT[8][2] = {{3, 4}, {4, 3}, {-3, 4}, {4, -3}, {-4, -3}, {-3, -4}, {3, -4}, {-4, 3}}; double worst = 0, worstId = 0; int n = 0;
    for (int it = 0; it < 24; ++it) { const int* P = PT[it % 8]; const int ke = ri(2, 12), kt = ri(ke + 1, 15); const Q e = q(-ri(1, 9)) / tenTo(ke), t = q(ri(1, 9)) / tenTo(kt + 1);
      const MixedSolid B = edgeBlock(P[0], P[1], e, t); const double want = edgeCommon(P[0], P[1], e.toDouble(), t.toDouble()); double v[3];
      try { for (int k = 0; k < 3; ++k) v[k] = volume(boolean(A, B, ops[k])); } catch (const BoolError& er) { CHECK(er.stage == "unsupported" || er.stage == "degenerate"); continue; }
      ++n; const double d = std::max(std::fabs(v[1] - want), std::max(std::fabs(v[0] - (va + 64 - want)), std::fabs(v[2] - (va - want))));
      worst = std::max(worst, d); worstId = std::max(worstId, std::max(std::fabs(v[0] + v[1] - va - 64), std::fabs(v[2] + v[1] - va)));
      CHECK(d < 1e-11); if (!(d < 1e-11)) std::printf("    (%d, %d), e %.1e, t %.1e: %.15g %.15g %.15g, the common part is %.15g\n", P[0], P[1], e.toDouble(), t.toDouble(), v[0], v[1], v[2], want); }
    CHECK(n >= 20); std::printf("  %d random placements: worst %.1e against the formula, %.1e in the two identities\n", n, worst, worstId);
  }
  { // (5) a cone and a block with a face at the slope s to a ruling: a parabola at s = 0, an ellipse (s > 0) or a hyperbola
    // (s < 0) with its centre about 1 / |s| away. The volume is smooth in s, so near 0 it is v(0) + c s, c from s = +-1e-3
    // (where the centre is near and the old and the new way of counting agree to 2e-12) - a referee by continuity, not a formula.
    const MixedSolid C = toMixed(ConeSolid{Cone{O3, EZ, q(1)}, q(0), q(3)});
    auto blockAt = [&](const Q& s) { const V3 o = V3(q(-1), q(-2), q(-1, 2)), U = V3(q(-3), q(0), q(0)), V = V3(q(0), q(4), q(0)), W = V3(q(4) * (q(1) + s), q(0), q(4));
      return toMixed(dot(cross(U, V), W).sign() > 0 ? detail::makeBlock(o, U, V, W) : detail::makeBlock(o, V, U, W)); };
    auto common = [&](const Q& s, double v[3]) { const MixedSolid B = blockAt(s); for (int k = 0; k < 3; ++k) v[k] = volume(boolean(C, B, ops[k])); };
    double v0[3], vp[3], vm[3]; common(q(0), v0); common(q(1, 1000), vp); common(q(-1, 1000), vm); const double vc = 9 * PI;
    CHECK(near(v0[0] + v0[1], vc + 48, 1e-12) && near(v0[2] + v0[1], vc, 1e-12));
    const double c = (vp[1] - vm[1]) / 2e-3, c2 = std::fabs(vp[1] + vm[1] - 2 * v0[1]) / 1e-6;  // (c2: twice the term in s^2)
    double worst = 0; int n = 0, refusedN = 0;
    for (int k = 6; k <= 15; ++k) for (int sg = -1; sg <= 1; sg += 2) { const Q s = q(sg) / tenTo(k); double v[3];
      try { common(s, v); } catch (const BoolError&) { ++refusedN; continue; }  // (s = -1e-12 is refused by the check of the mesh of the result, before and after this change)
      ++n; const double sd = s.toDouble(), d = std::max(std::fabs(v[1] - v0[1] - c * sd), std::max(std::fabs(v[0] - v0[0] + c * sd), std::fabs(v[2] - v0[2] + c * sd))), tol = 2e-11 + c2 * sd * sd;
      worst = std::max(worst, d); CHECK(d < tol); if (!(d < tol)) std::printf("    s %.0e: %.15g %.15g %.15g, at s = 0 %.15g %.15g %.15g, c %.9g\n", sd, v[0], v[1], v[2], v0[0], v0[1], v0[2], c); }
    CHECK(n >= 16); std::printf("  a cone and a block at the slope s to a ruling, |s| from 1e-6 to 1e-15: %d solved, worst %.1e off the line through s = 0 (c = %.6g), %d refused\n", n, worst, c, refusedN);
  }
}

int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  try { testSlopedPlaneVolume(); testHalfBlock(); testPoint(); testPieces(); testSplit(); testSection(); testSheet(); testTrim(); testSheetSheet(); testBlend(); testBlendInside(); testRim(); testRounded(); testSew(); testRandom(); testTinyTip(); testSliverArcs(); testJoinedArcMid(); testNearAxisCut(); testRingFarFaces(); testSplitFromOneArrangement(); testThinFaceMesh(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
