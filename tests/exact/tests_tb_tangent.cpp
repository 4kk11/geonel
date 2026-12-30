// tests_tb_tangent.cpp — tangent edges in a B-rep of trimmed faces (tb_tangent.hpp, step_tb_tangent.hpp): faces that
// touch along an edge (a rounded edge), read from a STEP file and cut by planes.
// Judged by (1) closed formulas for the volumes of rounded solids and of their parts; (2) what must be refused, and
// what must be healed (surfaces that do not quite touch: within the tolerance of reading they are moved, beyond it
// the solid is refused; a cut along a tangent edge, through its end; descriptions tampered with); (3) an independent
// referee for families and random planes: the kernel's other way for the same shapes - the rounded solids of ops.hpp
// (mixed.hpp's exact arcs of conics) and their cut by a plane (splitByPlane: a Boolean with a block).
// The shapes are made by ops.hpp, written as STEP (writeStep) and read again (readStep, ttSolidOfBrep): what is under
// test is everything from the file's numbers to the proved B-rep.
#include "geonel/exact/step_tb_tangent.hpp"
#include "geonel/exact/tb_step_out.hpp"  // (with tb_any.hpp, tb_boolean.hpp, tb_mesh.hpp: the ways on from a solid with ridges held as two halves - tests_tb_tangent_mitre.inc)
#include "geonel/exact/ops.hpp"
#include <chrono>
#include <cstdio>
#include <functional>
#include <random>
using namespace geonel::exact;
#ifndef RANDOM_N
#define RANDOM_N 10  // how many random planes per solid (`make test-fast` and `make sanitize` give a smaller one)
#endif

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
// (2026-12-20) the referee by points (tb_judge.hpp) where a cut or an operation is judged by nothing but sums of the kernel's own volumes
#include "tb_judge.hpp"
static geonel::exact::TbJudgeSuite g_pts;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static bool near(double a, double b, double eps = 1e-9) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const double PI = std::acos(-1.0);
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static double vol(const TbSolid& T) { return T.faces.empty() ? 0.0 : tbVolume(T).mean(); }
static size_t twins(const TbSolid& T) { size_t n = 0; for (int t : T.twin) if (t >= 0) ++n; return n / 2; }

// ---- the shapes (ops.hpp)
static int vertexAt(const MixedSolid& m, double x, double y, double z) {
  for (size_t i = 0; i < m.verts.size(); ++i) if (std::fabs(m.verts[i].p[0] - x) + std::fabs(m.verts[i].p[1] - y) + std::fabs(m.verts[i].p[2] - z) < 1e-9)
    for (const auto& f : m.faces) for (const auto& l : f.loops) for (const auto& e : l) if (e.kind != EKind::Closed && (e.from == (int)i || e.to == (int)i)) return (int)i;
  return -1;
}
static int circleAt(const MixedSolid& m, double z, double rad) {
  for (size_t i = 0; i < m.conics.size(); ++i) { const Conic& k = m.conics[i]; if (k.type == ConicType::Circle && std::fabs(k.center[2].toDouble() - z) < 1e-12 && std::fabs(std::sqrt(k.semiMinor2.toDouble()) - rad) < 1e-12) { for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) if (e.kind == EKind::Closed && e.conic == (int)i) return (int)i; } }
  return -1;
}
static MixedSolid cylZ(Q x, Q y, Q r, Q z0, Q z1) { return toMixed(CylinderSolid{Cylinder{v3(x, y, q(0)), v3(q(0), q(0), q(1)), r * r}, z0, z1}); }
static MixedSolid boxM(Q x1, Q y1, Q z1) { return toMixed(makeBox(q(0), q(0), q(0), x1, y1, z1)); }
static MixedSolid roundedEdge(Q a, Q b, Q h, Q r) { const MixedSolid B = boxM(a, b, h); return filletEdge(B, vertexAt(B, 0, 0, 0), vertexAt(B, 0, 0, h.toDouble()), r); }  // the edge x = y = 0 of a box
static MixedSolid roundedFour(Q a, Q b, Q h, Q r) {
  MixedSolid g = boxM(a, b, h); const double A = a.toDouble(), B = b.toDouble(), H = h.toDouble();
  for (auto xy : {std::pair<double, double>{0, 0}, {A, 0}, {A, B}, {0, B}}) g = filletEdge(g, vertexAt(g, xy.first, xy.second, 0), vertexAt(g, xy.first, xy.second, H), r);
  return g;
}
static MixedSolid shaft(Q rho, Q h, Q r) { const MixedSolid s = cylZ(q(0), q(0), rho, q(0), h); return filletRim(s, circleAt(s, h.toDouble(), rho.toDouble()), r); }  // a cylinder, its upper rim rounded
static MixedSolid boss(Q rho, Q r) {  // a plate with a boss, the foot of the boss rounded (an inside corner)
  const MixedSolid plate = toMixed(makeBox(q(-6), q(-6), q(0), q(6), q(6), q(2))); const MixedSolid b = boolean(plate, cylZ(q(0), q(0), rho, q(1), q(5)), Op::Union);
  return filletRim(b, circleAt(b, 2, rho.toDouble()), r);
}
static MixedSolid hole(Q r) {  // a plate with a hole, the mouth of the hole rounded
  const MixedSolid plate = toMixed(makeBox(q(-6), q(-6), q(0), q(6), q(6), q(2))); const MixedSolid h = boolean(plate, cylZ(q(3), q(3), q(1), q(-1), q(3)), Op::Difference);
  return filletRim(h, circleAt(h, 2, 1), r);
}
static MixedSolid slot() {  // a plate with a slot: a box with its four upright edges rounded to half its width, taken out
  const MixedSolid plate = toMixed(makeBox(q(-6), q(-6), q(0), q(6), q(6), q(2))); MixedSolid s = toMixed(makeBox(q(-2), q(-1), q(-1), q(2), q(1), q(3)));
  for (auto xy : {std::pair<double, double>{-2, -1}, {2, -1}, {2, 1}, {-2, 1}}) s = filletEdge(s, vertexAt(s, xy.first, xy.second, -1), vertexAt(s, xy.first, xy.second, 3), q(1));
  return boolean(plate, s, Op::Difference);
}
static MixedSolid step(Q r) {  // an L-shaped prism, its inside edge rounded (a fillet in a step)
  const MixedSolid L = toMixed(makePrism({{{q(0), q(0)}, {q(4), q(0)}, {q(4), q(2)}, {q(2), q(2)}, {q(2), q(4)}, {q(0), q(4)}}}, q(0), q(1)));
  return filletEdge(L, vertexAt(L, 2, 2, 0), vertexAt(L, 2, 2, 1), r);
}

// ---- through a file
static LooseBrep fileOf(const MixedSolid& m) { const std::vector<LooseBrep> b = readStep(writeStep(m, "part")); if (b.size() != 1) throw std::runtime_error("the file of a solid holds not one solid"); return b[0]; }
static double diagOf(const MixedSolid& m) { double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}; for (const auto& v : m.verts) for (int c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], v.p[c]); hi[c] = std::max(hi[c], v.p[c]); } if (!(lo[0] <= hi[0])) return 10; return std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])); }
struct Read { bool ok = false; TbSolid T; std::string why; };
static Read readBrep(const LooseBrep& b, double tol) { Read r; r.ok = ttSolidOfBrep(b, tol, r.T, r.why); return r; }
static Read read(const MixedSolid& m) { return readBrep(fileOf(m), 1e-5 * diagOf(m)); }
static bool refusedCut(const TbSolid& T, const V3& n, const Q& d, std::string* why = nullptr) { try { tbCut(T, n, d); } catch (const BoolError& e) { if (why) *why = e.what(); return std::string(e.stage) == "unsupported"; } return false; }
static bool throwsBool(const std::function<void()>& f, std::string* why = nullptr) { try { f(); } catch (const BoolError& e) { if (why) *why = e.what(); return std::string(e.stage) != "internal"; } return false; }

static void testKnown() {
  std::printf("[known solutions]\n"); double t0 = now();
  const double A = 1 - PI / 4, M = 5.0 / 6 - PI / 4;
  auto ringVol = [&](double rho, double r, int side) { return 2 * PI * (rho * r * r * A + side * r * r * r * M); };
  const double seg = PI / 6 - std::sqrt(3.0) / 8;  // the area under the unit circle between 1/2 and 1
  { // a box 4 x 4 x 2 with one edge rounded (radius 1): a plane, a cylinder, a plane - two tangent edges (lines)
    const Read r = read(roundedEdge(q(4), q(4), q(2), q(1))); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str());
    if (r.ok) {
      const TbCounts c = tbCounts(r.T); const double V = 32 - 2 * A;
      std::printf("  box, one rounded edge: %zu faces, %zu edges (%zu tangent), %zu vertices; volume %.12f, expected %.12f\n", c.faces, c.edges, twins(r.T), c.vertices, vol(r.T), V);
      CHECK(c.faces == 7 && c.edges == 15 && c.vertices == 10 && twins(r.T) == 2 && near(vol(r.T), V));
      { const auto p = tbCut(r.T, v3(q(0), q(0), q(1)), q(1)); CHECK(near(vol(p[0]), V / 2) && near(vol(p[1]), V / 2) && tbCounts(p[0]).faces == 7 && tbCounts(p[1]).faces == 7 && twins(p[0]) == 2 && twins(p[1]) == 2); }  // across both tangent lines
      { const auto p = tbCut(r.T, v3(q(1), q(0), q(0)), q(1, 2)); const double below = 2 * (2 - 0.5 + seg); std::printf("   cut by x = 1/2 (through the rounding): %.12f, expected %.12f\n", vol(p[0]), below);
        CHECK(near(vol(p[0]), below) && near(vol(p[1]), V - below) && tbCounts(p[0]).faces == 6 && tbCounts(p[1]).faces == 7 && twins(p[0]) == 1 && twins(p[1]) == 1); }
      { const auto p = tbCut(r.T, v3(q(1), q(0), q(0)), q(5, 2)); CHECK(near(vol(p[1]), 12) && near(vol(p[0]), V - 12) && twins(p[0]) == 2 && twins(p[1]) == 0); }  // beside the rounding
      { const auto p = tbCut(r.T, v3(q(1), q(1), q(0)), q(3)); CHECK(near(vol(p[0]) + vol(p[1]), V) && near(vol(p[1]), 32 - 9) && twins(p[0]) == 2 && twins(p[1]) == 0); }  // x + y = 3: across the two flat faces that the rounding joins
      { const auto p = tbCut(r.T, v3(q(1), q(2), q(3)), q(5)); const auto p2 = tbCut(p[0], v3(q(0), q(0), q(1)), q(1, 2)); CHECK(near(vol(p[0]) + vol(p[1]), V) && near(vol(p2[0]) + vol(p2[1]), vol(p[0]))); }  // a part cut again
    }
  }
  { // the four upright edges rounded: eight tangent edges
    const Read r = read(roundedFour(q(4), q(4), q(2), q(1))); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str());
    if (r.ok) { const TbCounts c = tbCounts(r.T); const double V = 2 * (16 - 4 * A);
      std::printf("  box, four rounded edges: %zu faces, %zu edges (%zu tangent), %zu vertices; volume %.12f, expected %.12f\n", c.faces, c.edges, twins(r.T), c.vertices, vol(r.T), V);
      CHECK(c.faces == 10 && c.edges == 24 && c.vertices == 16 && twins(r.T) == 8 && near(vol(r.T), V));
      const auto p = tbCut(r.T, v3(q(0), q(0), q(1)), q(1, 2)); CHECK(near(vol(p[0]), V / 4) && near(vol(p[1]), 3 * V / 4) && twins(p[0]) == 8 && twins(p[1]) == 8);
      const auto p2 = tbCut(r.T, v3(q(1), q(0), q(0)), q(5, 2)); CHECK(near(vol(p2[0]), V / 2 + 4) && near(vol(p2[1]), V / 2 - 4) && twins(p2[0]) == 4); }  // (x = 2 would touch the four cylinders where they bound nothing: refused, see below)
  }
  { // a cylinder with a rounded rim: cylinder - torus - plane, two tangent circles (closed edges)
    const Read r = read(shaft(q(3), q(5), q(1))); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str());
    if (r.ok) { const TbCounts c = tbCounts(r.T); const double V = 45 * PI - ringVol(3, 1, -1);
      std::printf("  rounded cylinder: %zu faces, %zu edges (%zu tangent); volume %.12f, expected %.12f\n", c.faces, c.edges, twins(r.T), vol(r.T), V);
      CHECK(c.faces == 4 && c.edges == 3 && twins(r.T) == 2 && near(vol(r.T), V));
      { const auto p = tbCut(r.T, v3(q(1), q(0), q(0)), q(0)); CHECK(near(vol(p[0]), V / 2) && near(vol(p[1]), V / 2) && twins(p[0]) == 2 && twins(p[1]) == 2); }  // through the axis: across both circles
      { const auto p = tbCut(r.T, v3(q(0), q(0), q(1)), q(9, 2)); const double cap = PI * (2.5 - 7.0 / 24 + 4 * seg); std::printf("   cut by z = 9/2 (through the rounding): above %.12f, expected %.12f\n", vol(p[1]), cap);
        CHECK(near(vol(p[1]), cap) && near(vol(p[0]), V - cap) && twins(p[0]) == 1 && twins(p[1]) == 1); }
      { const auto p = tbCut(r.T, v3(q(0), q(0), q(1)), q(2)); CHECK(near(vol(p[0]), 18 * PI) && near(vol(p[1]), V - 18 * PI) && twins(p[0]) == 0 && twins(p[1]) == 2); }
      { const auto p = tbCut(r.T, v3(q(2), q(1), q(3)), q(13)); CHECK(near(vol(p[0]) + vol(p[1]), V)); }
    }
  }
  { // the foot of a boss (an inside corner) and the mouth of a hole
    const MixedSolid b = boss(q(2), q(1, 2)); const Read r = read(b); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str());
    const double plateBoss = 288 + 12 * PI;
    if (r.ok) { const double V = plateBoss + ringVol(2, 0.5, +1); std::printf("  foot of a boss: %zu faces (%zu tangent edges); volume %.12f, expected %.12f\n", tbCounts(r.T).faces, twins(r.T), vol(r.T), V);
      CHECK(near(vol(r.T), V) && twins(r.T) == 2);
      const auto p = tbCut(r.T, v3(q(0), q(1), q(0)), q(0)); CHECK(near(vol(p[0]), V / 2) && near(vol(p[1]), V / 2));
      const auto p2 = tbCut(r.T, v3(q(0), q(0), q(1)), q(9, 4)); CHECK(near(vol(p2[0]) + vol(p2[1]), V) && vol(p2[0]) > 288); }
    const Read h = read(hole(q(1, 2))); CHECK(h.ok); if (!h.ok) std::printf("    %s\n", h.why.c_str());
    if (h.ok) { const double V = 288 - 2 * PI - ringVol(1, 0.5, +1); std::printf("  mouth of a hole: %zu faces; volume %.12f, expected %.12f\n", tbCounts(h.T).faces, vol(h.T), V);
      CHECK(near(vol(h.T), V) && twins(h.T) == 2);
      const auto p = tbCut(h.T, v3(q(1), q(0), q(0)), q(3)); CHECK(near(vol(p[0]) + vol(p[1]), V)); }
  }
  { // a step with a fillet (the inside edge of an L)
    const Read r = read(step(q(1, 2))); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str());
    if (r.ok) { const double V = 12 + A * 0.25; std::printf("  step with a fillet: %zu faces; volume %.12f, expected %.12f\n", tbCounts(r.T).faces, vol(r.T), V);
      CHECK(tbCounts(r.T).faces == 9 && twins(r.T) == 2 && near(vol(r.T), V));
      const auto p = tbCut(r.T, v3(q(0), q(0), q(1)), q(1, 4)); CHECK(near(vol(p[0]), V / 4) && near(vol(p[1]), 3 * V / 4));
      const auto p2 = tbCut(r.T, v3(q(1), q(1), q(0)), q(22, 5)); CHECK(near(vol(p2[0]) + vol(p2[1]), V) && vol(p2[0]) > 0 && vol(p2[1]) > 0);  // across the fillet (twice through its face, between the two tangent lines)
      CHECK(throwsBool([&] { tbCut(r.T, v3(q(1), q(1), q(0)), q(9, 2)); })); }  // x + y = 9/2 holds both tangent lines of the fillet: refused
  }
  { // everything within 1/2 of a box 4 x 3 x 2: planes, quarter cylinders, eighths of spheres - 48 tangent edges, and corners where three of them end
    const Read r = read(roundedOffset(makeBox(q(0), q(0), q(0), q(4), q(3), q(2)), q(1, 2))); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str());
    if (r.ok) { const TbCounts c = tbCounts(r.T); const double V = 24 + 52 * 0.5 + PI / 2 * 36 * 0.25 / 2 + 4.0 / 3 * PI * 0.125;
      std::printf("  rounded box: %zu faces, %zu edges (%zu tangent), %zu vertices; volume %.12f, expected %.12f\n", c.faces, c.edges, twins(r.T), c.vertices, vol(r.T), V);
      CHECK(c.faces == 26 && c.edges == 48 && c.vertices == 24 && twins(r.T) == 48 && near(vol(r.T), V));
      const auto p = tbCut(r.T, v3(q(1), q(0), q(0)), q(2)); CHECK(near(vol(p[0]), V / 2) && near(vol(p[1]), V / 2) && tbCounts(p[0]).faces == 18);
      const auto p2 = tbCut(r.T, v3(q(0), q(0), q(1)), q(-1, 4)); CHECK(near(vol(p2[0]) + vol(p2[1]), V));  // through the four lower corners (spheres) and the lower roundings
      const auto p3 = tbCut(r.T, v3(q(1), q(1), q(1)), q(8)); std::printf("   cut by x + y + z = 8: above %.12f\n", vol(p3[1]));
      CHECK(near(vol(p3[0]) + vol(p3[1]), V) && vol(p3[1]) > 0 && vol(p3[1]) < 2.5 * 2.5 * 2.5 / 6);  // one corner cut off: through the three cylinders at it and six flat faces (less than the corner of the box round it)
      // x + y + z = 28/3: through the sphere of that corner (centre (4, 3, 2), radius 1/2) and the three cylinders that end in it
      // (0.13376: a sum over a grid of 360^3 cells, done once by hand, gives 0.13379)
      { const auto p4 = tbCut(r.T, v3(q(1), q(1), q(1)), q(28, 3)); std::printf("   cut by x + y + z = 28/3: above %.12f\n", vol(p4[1])); CHECK(near(vol(p4[0]) + vol(p4[1]), V) && std::fabs(vol(p4[1]) - 0.13379) < 2e-4); }
      // x + y + z = 39/4: only the sphere, in a whole circle (the cylinders reach 9 + 1/sqrt 2 only) - a cap of height 1/2 - sqrt(3)/4
      { const auto p5 = tbCut(r.T, v3(q(1), q(1), q(1)), q(39, 4)); const double h = 0.5 - std::sqrt(3.0) / 4, cap = PI * h * h * (1.5 - h) / 3;
        std::printf("   cut by x + y + z = 39/4 (a cap of the corner's sphere): above %.12f, expected %.12f\n", vol(p5[1]), cap); CHECK(std::fabs(vol(p5[1]) - cap) < 1e-11 && near(vol(p5[0]), V - cap)); }
    }
  }
  std::printf("  (%.1f s)\n", now() - t0);
}

static void testRefused() {
  std::printf("[what is healed, what is refused]\n"); double t0 = now();
  const MixedSolid m = roundedEdge(q(4), q(4), q(2), q(1)); const LooseBrep b0 = fileOf(m); const double tol = 1e-5 * diagOf(m), V = 32 - 2 * (1 - PI / 4);
  auto cylinder = [&](LooseBrep& b) -> LooseSurface& { for (LooseSurface& s : b.surfs) if (s.kind == 1) return s; throw std::runtime_error("no cylinder"); };
  // -- surfaces that do not quite touch
  { LooseBrep b = b0; cylinder(b).r += 2e-7; const Read r = readBrep(b, tol); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str());  // a radius a little too large: moved (within the tolerance), read
    if (r.ok) { std::printf("  radius off by 2e-7: read, volume off by %.2g\n", vol(r.T) - V); CHECK(near(vol(r.T), V, 1e-5) && twins(r.T) == 2 && tbCounts(r.T).faces == 7); } }
  { LooseBrep b = b0; cylinder(b).o[0] += 3e-7; cylinder(b).o[1] -= 2e-7; const Read r = readBrep(b, tol); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str());  // the axis a little off
    if (r.ok) { CHECK(near(vol(r.T), V, 1e-5) && twins(r.T) == 2); const auto p = tbCut(r.T, v3(q(0), q(0), q(1)), q(1)); CHECK(near(vol(p[0]) + vol(p[1]), vol(r.T))); } }
  { LooseBrep b = b0; cylinder(b).a[0] += 1e-8; const Read r = readBrep(b, tol); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str());  // the axis a little tilted
    if (r.ok) CHECK(near(vol(r.T), V, 1e-5) && twins(r.T) == 2); }
  { LooseBrep b = b0; cylinder(b).r += 1e-3; const Read r = readBrep(b, tol); std::printf("  radius off by 1e-3: %s\n", r.ok ? "READ" : r.why.c_str()); CHECK(!r.ok && r.why.find("would have to move") != std::string::npos); }  // beyond the tolerance: refused, with the distance
  { LooseBrep b = b0; cylinder(b).o[0] += 2e-3; const Read r = readBrep(b, tol); CHECK(!r.ok); }
  { LooseBrep b = b0; cylinder(b).a[0] += 2e-2; const Read r = readBrep(b, tol); std::printf("  axis tilted by 2e-2: %s\n", r.ok ? "READ" : r.why.c_str()); CHECK(!r.ok); }  // no tangent edge any more, and no edge of a transversal intersection either
  { const MixedSolid s = shaft(q(3), q(5), q(1)); LooseBrep b = fileOf(s); const double tl = 1e-5 * 10; bool had = false;
    for (LooseSurface& x : b.surfs) if (x.kind == 4) { x.r2 += 1e-7; had = true; }  // (the small radius of the torus)
    if (!had) for (LooseSurface& x : b.surfs) if (x.kind == 4) x.r += 1e-7;
    const Read r = readBrep(b, tl); CHECK(r.ok); if (!r.ok) std::printf("    %s\n", r.why.c_str()); if (r.ok) CHECK(near(vol(r.T), 45 * PI - 2 * PI * (3 * (1 - PI / 4) - (5.0 / 6 - PI / 4)), 1e-5));
    LooseBrep c = fileOf(s); for (LooseSurface& x : c.surfs) if (x.kind == 4) x.o[2] += 1e-2; const Read r2 = readBrep(c, tl); CHECK(!r2.ok); }
  // -- cuts that are refused
  const Read r = readBrep(b0, tol); CHECK(r.ok);
  if (r.ok) {
    std::string why;
    CHECK(refusedCut(r.T, v3(q(1), q(0), q(0)), q(1), &why)); std::printf("  cut along a tangent line (x = 1): %s\n", why.c_str());  // the plane holds the line in which the cylinder touches the face y = 0
    CHECK(refusedCut(r.T, v3(q(0), q(1), q(0)), q(1), &why));
    CHECK(refusedCut(r.T, v3(q(1), q(0), q(1)), q(3), &why)); std::printf("  cut through the end of a tangent line (x + z = 3): %s\n", why.c_str());  // through the vertex (1, 0, 2)
    CHECK(refusedCut(r.T, v3(q(0), q(0), q(1)), q(2), &why) && refusedCut(r.T, v3(q(0), q(1), q(0)), q(0), &why));  // in a face
    CHECK(refusedCut(r.T, v3(q(2), q(1), q(0)), q(2), &why)); std::printf("  cut across a tangent line at a shallow angle (2x + y = 2: through the line itself): %s\n", why.c_str());  // 2x + y = 2 holds (1, 0, z) as well
    const auto p = tbCut(r.T, v3(q(2), q(1), q(0)), q(5, 2)); CHECK(near(vol(p[0]) + vol(p[1]), V));  // and beside it: solved
    // (a constraint, not a wish: the cylinder of the rounding is held whole, and a plane that touches the part of it
    // that bounds nothing - x = 2 touches it in (2, 1, z) - is refused like any plane that touches a surface)
    CHECK(refusedCut(r.T, v3(q(1), q(0), q(0)), q(2), &why)); std::printf("  cut touching the unused part of the rounding's cylinder (x = 2): %s\n", why.c_str());
  }
  { const Read s = read(shaft(q(3), q(5), q(1))); CHECK(s.ok);
    if (s.ok) { std::string why; CHECK(refusedCut(s.T, v3(q(0), q(0), q(1)), q(4), &why)); std::printf("  cut in the plane of a tangent circle (z = 4): %s\n", why.c_str());
      CHECK(refusedCut(s.T, v3(q(1), q(0), q(0)), q(3), &why)); std::printf("  cut touching the cylinder (x = 3): %s\n", why.c_str());
      CHECK(refusedCut(s.T, v3(q(1), q(0), q(0)), q(2), &why)); std::printf("  cut touching the upper tangent circle (x = 2): %s\n", why.c_str()); } }
  // -- descriptions tampered with: every one is refused (by the proofs of tb_tangent.hpp or by the checks of tb.hpp)
  { TtSpec sp; std::string why; const bool ok = ttSpecOfBrep(b0, tol, sp, why); CHECK(ok);
    if (ok) {
      CHECK(!sp.seams.empty() && sp.seams.size() == 2);
      { const TbSolid T = ttBuild(sp); CHECK(near(vol(T), V)); }
      { TtSpec x = sp; x.seams[0].c.p = x.seams[0].c.p + v3(q(1, 1000), q(0), q(0)); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the curve of a tangent edge moved: %s\n", why.c_str()); }
      { TtSpec x = sp; for (TtForm& f : x.forms) if (f.kind == 1) f.cy.r2 = f.cy.r2 + q(1, 1000); bool threw = false; try { ttBuild(x); } catch (const BoolError& e) { threw = true; why = e.what(); } CHECK(threw); std::printf("  an equation that is not the surface's: %s\n", why.c_str()); }
      { TtSpec x = sp; x.seams.pop_back(); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  a tangent edge without its proof: %s\n", why.c_str()); }
      { TtSpec x = sp; x.tb.same.clear(); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the corners at one point not said to be one: %s\n", why.c_str()); }
      { TtSpec x = sp; x.tb.touch.clear(); bool threw = false; try { ttBuild(x); } catch (const BoolError&) { threw = true; } CHECK(threw); }
      { TtSpec x = sp; const int e = x.seams[0].ea; x.tb.edges[(size_t)e].side0 = -x.tb.edges[(size_t)e].side0; CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  one half of a tangent edge with its face on the other side: %s\n", why.c_str()); }
      { TtSpec x = sp; for (auto& kv : x.tb.touch) kv.second.nn = -kv.second.nn; bool threw = false; try { ttBuild(x); } catch (const BoolError&) { threw = true; } CHECK(threw); }
      // two surfaces that touch with no edge along the line (what the reader says of the other surfaces of two edges of
      // a face that meet without crossing): here said of the rounding's cylinder and one more plane, x = 2, which
      // touches it in the line (2, 1, z); the plane y = 1 through that line and the axis is the auxiliary one
      { int cyl = -1; for (size_t i = 0; i < sp.forms.size(); ++i) if (sp.forms[i].kind == 1) cyl = (int)i; CHECK(cyl >= 0);
        auto with = [&](const Q& d, const V3& p, int nn, bool say) {
          TtSpec x = sp; TtForm f1, f2; const V3 mid = v3(q(2), q(2), q(1));
          x.tb.surfaces.push_back({ttPlane(v3(q(1), q(0), q(0)), d, mid, 8, 31, f1)}); x.forms.push_back(f1); const int pl = (int)x.forms.size() - 1;
          x.tb.surfaces.push_back({ttPlane(v3(q(0), q(1), q(0)), q(1), mid, 8, 32, f2)}); x.forms.push_back(f2); const int aux = (int)x.forms.size() - 1;
          TbTouch tc; tc.aux = aux; tc.nn = nn; tc.only = true; x.tb.touch[{cyl, pl}] = tc;
          if (say) { TtSeam sm; sm.sa = pl; sm.sb = cyl; sm.aux = aux; sm.c.p = p; sm.c.d = v3(q(0), q(0), q(4)); x.seams.push_back(sm); }
          return x; };
        int good = 0; for (int nn : {1, -1}) { try { const TbSolid T = ttBuild(with(q(2), v3(q(2), q(1), q(0)), nn, true)); if (near(vol(T), V)) ++good; } catch (const BoolError&) {} }
        CHECK(good == 1);  // (proved, with the one right word on the normals)
        CHECK(throwsBool([&] { ttBuild(with(q(2), v3(q(2), q(1), q(0)), 1, false)); }, &why) && throwsBool([&] { ttBuild(with(q(2), v3(q(2), q(1), q(0)), -1, false)); }, &why)); std::printf("  two surfaces said to touch, with no line given: %s\n", why.c_str());
        CHECK(throwsBool([&] { ttBuild(with(q(2001, 1000), v3(q(2001, 1000), q(1), q(0)), 1, true)); }, &why) && throwsBool([&] { ttBuild(with(q(2001, 1000), v3(q(2001, 1000), q(1), q(0)), -1, true)); })); std::printf("  two surfaces said to touch that do not (a plane 1/1000 off): %s\n", why.c_str());
        CHECK(throwsBool([&] { ttBuild(with(q(2), v3(q(2), q(1001, 1000), q(0)), 1, true)); }, &why) && throwsBool([&] { ttBuild(with(q(2), v3(q(2), q(1001, 1000), q(0)), -1, true)); })); std::printf("  the line of touching moved: %s\n", why.c_str()); }
    } }
  std::printf("  (%.1f s)\n", now() - t0);
}

// The other way (ops.hpp): the same solid as exact arcs of conics, its volume, and its two parts by a Boolean with a block.
struct Tally { int cut = 0, refused = 0, refereed = 0; double worst = 0, worstSum = 0; std::map<std::string, int> why; };
static void planes(const char* name, const MixedSolid& m, const TbSolid& T, std::mt19937& rng, int n, Tally& t) {
  auto ri = [&](int a, int b) { return (int)(a + (int)(rng() % (unsigned)(b - a + 1))); };
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}; for (const auto& v : m.verts) for (int c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], v.p[c]); hi[c] = std::max(hi[c], v.p[c]); }
  const double V = vol(T);
  for (int it = 0; it < n; ++it) {
    V3 nrm = v3(q(ri(-4, 4)), q(ri(-4, 4)), q(ri(-4, 4))); if (dot(nrm, nrm).sign() == 0) nrm = v3(q(1), q(2), q(3));
    V3 x = v3(q(0), q(0), q(0)); for (int c = 0; c < 3; ++c) x[c] = Q::fromDouble(lo[c]) + (Q::fromDouble(hi[c]) - Q::fromDouble(lo[c])) * q(ri(20, 77), 97);
    const Q d = dot(nrm, x); std::array<TbSolid, 2> p;
    try { p = tbCut(T, nrm, d); } catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); ++t.refused; ++t.why[e.what()]; continue; }
    ++t.cut; const double a = vol(p[0]), b = vol(p[1]); t.worstSum = std::max(t.worstSum, std::fabs(a + b - V)); CHECK(near(a + b, V));
    try { const SolidSplit s = splitByPlane(m, Plane{nrm, d}); const double ra = volume(s.below), rb = volume(s.above); ++t.refereed;
      t.worst = std::max(t.worst, std::max(std::fabs(a - ra), std::fabs(b - rb))); CHECK(near(a, ra, 1e-8) && near(b, rb, 1e-8));
      if (!near(a, ra, 1e-8)) std::printf("    %s: below %.12f, the other way %.12f\n", name, a, ra);
    } catch (const BoolError&) { CHECK(g_pts.cut(T, nrm, d, p, name, 4, 8)); }  // (the other way has its own refusals: then the sum, and points)
  }
}
static void testReferees() {
  std::printf("[against the rounded solids of ops.hpp (exact arcs of conics) and their cut by a Boolean]\n"); double t0 = now();
  std::mt19937 rng(20261208);
  struct Case { std::string name; MixedSolid m; bool sameFaces; };
  std::vector<Case> cs;
  // families: the radius and the proportions of the rounded edge, of the rounded rim, of the foot, of the offset
  for (const auto& rr : {q(1, 2), q(1), q(3, 2)}) cs.push_back({"box, one edge, r = " + std::to_string(rr.toDouble()), roundedEdge(q(4), q(3), q(2), rr), true});
  cs.push_back({"box, four edges, r = 3/4", roundedFour(q(5), q(4), q(1), q(3, 4)), true});
  cs.push_back({"step, r = 3/4", step(q(3, 4)), true});
  cs.push_back({"box with two round ends (the roundings of neighbouring edges meet: four quarter cylinders)", roundedFour(q(4), q(2), q(1), q(1)), true});
  cs.push_back({"plate with a slot with round ends", slot(), true});
  for (const auto& rr : {q(1, 2), q(5, 4)}) cs.push_back({"rounded cylinder, r = " + std::to_string(rr.toDouble()), shaft(q(3), q(4), rr), false});
  cs.push_back({"foot of a boss, r = 1/4", boss(q(3), q(1, 4)), false});
  cs.push_back({"mouth of a hole, r = 1/4", hole(q(1, 4)), false});
  cs.push_back({"rounded box, d = 1/3", roundedOffset(makeBox(q(0), q(0), q(0), q(2), q(3), q(1)), q(1, 3)), true});
  for (const Case& c : cs) {
    const Read r = read(c.m); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", c.name.c_str(), r.why.c_str()); continue; }
    const double V = volume(c.m); const MTopo tp = analyze(c.m); const size_t F = tbCounts(r.T).faces;
    CHECK(near(vol(r.T), V, 1e-9)); CHECK(c.sameFaces ? F == tp.F : F <= tp.F);  // (a closed surface is one face here; ops.hpp halves it)
    Tally t; planes(c.name.c_str(), c.m, r.T, rng, RANDOM_N, t);
    std::printf("  %s: volume %.12f (the other way %.12f), faces %zu (%zu); %d planes cut, %d refused, %d against the other way: worst difference %.2g, worst sum %.2g  (%.1f s)\n", c.name.c_str(), vol(r.T), V, F, tp.F, t.cut, t.refused, t.refereed, t.worst, t.worstSum, now() - t0);
    for (const auto& w : t.why) std::printf("    refused %d: %s\n", w.second, w.first.c_str());
    CHECK(2 * t.cut >= RANDOM_N); CHECK(t.refereed > 0); t0 = now();
  }
}

// ================================================================ files written by hand: cones, a sphere on the axis of a
// torus, two tori, free-form surfaces beside tangent edges (2026-12-08, the second round)
typedef std::array<double, 3> P3;
static P3 sub3(const P3& a, const P3& b) { return P3{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static double dotP(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static P3 crossP(const P3& a, const P3& b) { return P3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
static double lenP(const P3& a) { return std::sqrt(dotP(a, a)); }
static std::string num(double v) { char buf[64]; std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); if (e != std::string::npos) s.insert(e, "."); } return s; }
// (the writer of tests_tb_step.cpp, the entities needed here)
struct Sf {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('hand.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
  int next = 1;
  typedef std::vector<std::pair<int, bool>> Loop;
  int add(const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; }
  static std::string ref(int i) { return "#" + std::to_string(i); }
  int pt(const P3& x) { return add("CARTESIAN_POINT('',(" + num(x[0]) + "," + num(x[1]) + "," + num(x[2]) + "))"); }
  int dr(const P3& x) { const double l = lenP(x); return add("DIRECTION('',(" + num(x[0] / l) + "," + num(x[1] / l) + "," + num(x[2] / l) + "))"); }
  int axis(const P3& o, const P3& z, const P3& x) { const int a = pt(o), b = dr(z), c = dr(x); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); }
  int axis(const P3& o, const P3& z) { P3 x = crossP(z, P3{0, 0, 1}); if (lenP(x) < 1e-6 * lenP(z)) x = P3{1, 0, 0}; return axis(o, z, x); }
  int vertex(const P3& p) { return add("VERTEX_POINT(''," + ref(pt(p)) + ")"); }
  int edge(int v0, int v1, int curve, bool same = true) { return add("EDGE_CURVE(''," + ref(v0) + "," + ref(v1) + "," + ref(curve) + (same ? ",.T.)" : ",.F.)")); }
  int line(const P3& a, const P3& b) { const int p = pt(a), d = dr(sub3(b, a)), v = add("VECTOR(''," + ref(d) + ",1.)"); return add("LINE(''," + ref(p) + "," + ref(v) + ")"); }
  int circle(const P3& o, const P3& z, const P3& x, double r) { return add("CIRCLE(''," + ref(axis(o, z, x)) + "," + num(r) + ")"); }
  int plane(const P3& o, const P3& n) { return add("PLANE(''," + ref(axis(o, n)) + ")"); }
  int cylinder(const P3& o, const P3& z, double r) { return add("CYLINDRICAL_SURFACE(''," + ref(axis(o, z)) + "," + num(r) + ")"); }
  int cone(const P3& o, const P3& z, double r, double angle) { return add("CONICAL_SURFACE(''," + ref(axis(o, z)) + "," + num(r) + "," + num(angle) + ")"); }
  int sphere(const P3& o, double r) { return add("SPHERICAL_SURFACE(''," + ref(axis(o, P3{0, 0, 1})) + "," + num(r) + ")"); }
  int torus(const P3& o, const P3& z, double R, double r) { return add("TOROIDAL_SURFACE(''," + ref(axis(o, z)) + "," + num(R) + "," + num(r) + ")"); }
  // the points P[i][j] (i along u) as one patch of degree (nu - 1) x (nv - 1)
  int bezierSurface(const std::vector<std::vector<P3>>& P) { std::string rows; for (const auto& r : P) { std::string row; for (const P3& x : r) row += (row.empty() ? "" : ",") + ref(pt(x)); rows += (rows.empty() ? "(" : ",(") + row + ")"; }
    const std::string mu = std::to_string(P.size()), mv = std::to_string(P[0].size());
    return add("B_SPLINE_SURFACE_WITH_KNOTS(''," + std::to_string(P.size() - 1) + "," + std::to_string(P[0].size() - 1) + ",(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.,(" + mu + "," + mu + "),(" + mv + "," + mv + "),(0.,1.),(0.,1.),.UNSPECIFIED.)"); }
  int bezier(const std::vector<P3>& c) { std::string p; for (const P3& x : c) p += (p.empty() ? "" : ",") + ref(pt(x)); const std::string m = std::to_string(c.size());
    return add("B_SPLINE_CURVE_WITH_KNOTS(''," + std::to_string(c.size() - 1) + ",(" + p + "),.UNSPECIFIED.,.F.,.F.,(" + m + "," + m + "),(0.,1.),.UNSPECIFIED.)"); }
  int face(int surf, bool same, const std::vector<Loop>& loops) { std::string bounds;
    for (size_t l = 0; l < loops.size(); ++l) { std::string es; for (const auto& u : loops[l]) es += (es.empty() ? "" : ",") + ref(add("ORIENTED_EDGE('',*,*," + ref(u.first) + (u.second ? ",.T.)" : ",.F.)")));
      const int el = add("EDGE_LOOP('',(" + es + "))"); bounds += (bounds.empty() ? "" : ",") + ref(add(std::string(l == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(el) + ",.T.)")); }
    return add("ADVANCED_FACE('',(" + bounds + ")," + ref(surf) + (same ? ",.T.)" : ",.F.)")); }
  std::string solid(const std::vector<int>& faces) { std::string fs; for (int f : faces) fs += (fs.empty() ? "" : ",") + ref(f); const int sh = add("CLOSED_SHELL('',(" + fs + "))"); add("MANIFOLD_SOLID_BREP('hand'," + ref(sh) + ")"); return out + "ENDSEC;\nEND-ISO-10303-21;\n"; }
};
static Read readText(const std::string& text, double rel = 1e-5, double* tolOut = nullptr) {
  Read r; const std::vector<LooseBrep> bs = readStep(text); if (bs.size() != 1) { r.why = "the file holds not one solid"; return r; }
  double lo[3], hi[3]; if (!tbBoxOfBrep(bs[0], lo, hi)) { r.why = "nothing to measure"; return r; }
  const double tol = rel * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])); if (tolOut) *tolOut = tol;
  try { r.ok = ttSolidOfBrep(bs[0], tol, r.T, r.why); } catch (const BoolError& e) { r.ok = false; r.why = std::string("THROWN (") + e.stage + "): " + e.what(); }
  return r;
}

// ---- solids of revolution round the z axis from a closed outline in the half plane (rho, z), counter-clockwise (the
// solid to the left). A piece is a straight line to its end point, or an arc of a circle to it (ccw: counter-clockwise -
// the solid on the side of the centre). A line is a plane, a cylinder or a cone; an arc a torus, or a sphere when its
// centre is on the axis. A piece along the axis is no face.
struct Piece { double r1, z1; bool arc = false; double cr = 0, cz = 0; bool ccw = true; };  // (r1, z1): where it ends (it starts where the one before ends)
struct Outline { double r0, z0; std::vector<Piece> ps; };
struct PieceAt { double ra, za, rb, zb; const Piece* p; };
static std::vector<PieceAt> piecesOf(const Outline& o) { std::vector<PieceAt> v; double r = o.r0, z = o.z0; for (const Piece& p : o.ps) { v.push_back({r, z, p.r1, p.z1, &p}); r = p.r1; z = p.z1; } return v; }
static double arcAngles(const PieceAt& q, double& t0, double& t1) {  // the angles of the two ends from the centre, t1 after t0 the way the arc runs; returns the radius
  const Piece& p = *q.p; t0 = std::atan2(q.za - p.cz, q.ra - p.cr); t1 = std::atan2(q.zb - p.cz, q.rb - p.cr);
  if (p.ccw) { while (t1 <= t0) t1 += 2 * PI; } else { while (t1 >= t0) t1 -= 2 * PI; }
  return std::hypot(q.ra - p.cr, q.za - p.cz);
}
// the volume: pi times the integral of rho^2 dz round the outline (closed formulas for a line and for an arc)
static double outlineVolume(const Outline& o) {
  double V = 0;
  for (const PieceAt& q : piecesOf(o)) {
    if (!q.p->arc) { V += PI * (q.zb - q.za) * (q.ra * q.ra + q.ra * q.rb + q.rb * q.rb) / 3; continue; }
    double t0, t1; const double r = arcAngles(q, t0, t1), c = q.p->cr;
    auto G = [&](double t) { const double s = std::sin(t), cs = std::cos(t); return r * (c * c * s + c * r * (t + s * cs) + r * r * (s - s * s * s / 3)); };  // the integral of (c + r cos t)^2 r cos t
    V += PI * (G(t1) - G(t0));
  }
  return V;
}
// the radii at which the outline crosses the height z (rising)
static std::vector<double> outlineAt(const Outline& o, double z) {
  std::vector<double> out;
  for (const PieceAt& q : piecesOf(o)) {
    if (!q.p->arc) { if ((q.za - z) * (q.zb - z) < 0) out.push_back(q.ra + (q.rb - q.ra) * (z - q.za) / (q.zb - q.za)); continue; }
    double t0, t1; const double r = arcAngles(q, t0, t1), s = (z - q.p->cz) / r; if (!(std::fabs(s) < 1)) continue;
    for (double t : {std::asin(s), PI - std::asin(s)}) { const double lo = std::min(t0, t1), hi = std::max(t0, t1); double tt = t; while (tt < lo) tt += 2 * PI; while (tt > hi) tt -= 2 * PI; if (tt > lo && tt < hi) out.push_back(q.p->cr + r * std::cos(t)); }
  }
  std::sort(out.begin(), out.end()); return out;
}
static double discBelow(double r, double c) { if (c >= r) return PI * r * r; if (c <= -r) return 0; return r * r * (PI - std::acos(c / r)) + c * std::sqrt(r * r - c * c); }  // the area of the part of a disc of radius r with x < c
// The referee of the cuts: the volume of the part with n . x < d, by slices across the axis (every slice: rings, each
// the difference of two discs cut by a line - a closed formula; the heights by Gauss's rule on many short pieces). Not
// the kernel: an independent sum, good to about 1e-7 of the volume (the slices have corners where the plane touches a circle).
static double outlineBelow(const Outline& o, const P3& n, double d) {
  double zlo = 1e300, zhi = -1e300; for (const PieceAt& q : piecesOf(o)) { zlo = std::min(zlo, std::min(q.za, q.zb)); zhi = std::max(zhi, std::max(q.za, q.zb)); if (q.p->arc) { double t0, t1; const double r = arcAngles(q, t0, t1); for (double t = std::min(t0, t1); t <= std::max(t0, t1); t += 1e-3) { zlo = std::min(zlo, q.p->cz + r * std::sin(t)); zhi = std::max(zhi, q.p->cz + r * std::sin(t)); } } }
  const double h = std::hypot(n[0], n[1]); const int N = 20000; double V = 0;
  if (h < 1e-12) { const double zc = d / n[2]; if (n[2] > 0) zhi = std::min(zhi, zc); else zlo = std::max(zlo, zc); if (!(zlo < zhi)) return 0; }  // (a plane across the axis: the slices up to it, all of each)
  static const double gx[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640}, gw[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
  for (int i = 0; i < N; ++i) for (int g = 0; g < 5; ++g) {
    const double z = zlo + (zhi - zlo) * (i + 0.5 + 0.5 * gx[g]) / N; const std::vector<double> rs = outlineAt(o, z); double A = 0;
    for (size_t k = 0; k + 1 < rs.size(); k += 2) {  // (the piece along the axis counts as a crossing at the radius 0: the innermost ring is a disc)
      const double rin = rs[k], rout = rs[k + 1];
      if (h < 1e-12) A += PI * (rout * rout - rin * rin); else { const double c = (d - n[2] * z) / h; A += discBelow(rout, c) - discBelow(rin, c); }
    }
    V += A * gw[g] * 0.5 * (zhi - zlo) / N;
  }
  return V;
}
static std::string outlineFile(const Outline& o, double radiusOff = 0, int offPiece = -1, double angleOff = 0) {
  Sf F; const std::vector<PieceAt> ps = piecesOf(o); const size_t n = ps.size(); std::vector<int> circ(n, -1);  // circ[i]: the circle where piece i starts
  for (size_t i = 0; i < n; ++i) if (ps[i].ra > 1e-12) { const int v = F.vertex(P3{ps[i].ra, 0, ps[i].za}); circ[i] = F.edge(v, v, F.circle(P3{0, 0, ps[i].za}, P3{0, 0, 1}, P3{1, 0, 0}, ps[i].ra)); }
  std::vector<int> faces;
  for (size_t i = 0; i < n; ++i) {
    const PieceAt& q = ps[i]; if (q.ra < 1e-12 && q.rb < 1e-12) continue;  // (along the axis)
    const double off = (int)i == offPiece ? radiusOff : 0; int surf; bool same;
    if (q.p->arc) { double t0, t1; const double r = arcAngles(q, t0, t1) + off; same = q.p->ccw; surf = q.p->cr < 1e-12 ? F.sphere(P3{0, 0, q.p->cz}, r) : F.torus(P3{0, 0, q.p->cz}, P3{0, 0, 1}, q.p->cr, r); }
    else { const double dr = q.rb - q.ra, dz = q.zb - q.za;
      if (std::fabs(dz) < 1e-12) { surf = F.plane(P3{0, 0, q.za + off}, P3{0, 0, dr > 0 ? -1.0 : 1.0}); same = true; }
      else if (std::fabs(dr) < 1e-12) { surf = F.cylinder(P3{0, 0, 0}, P3{0, 0, 1}, q.ra + off); same = dz > 0; }
      else { const bool up = dr / dz > 0;  // (the radius grows with z: the axis along +z, from the lower end; else along -z, from the upper end)
        const bool aLow = q.za < q.zb; const double zo = up ? std::min(q.za, q.zb) : std::max(q.za, q.zb), ro = (up == aLow) ? q.ra : q.rb;
        surf = F.cone(P3{0, 0, zo}, P3{0, 0, up ? 1.0 : -1.0}, ro + off, std::atan(std::fabs(dr / dz)) + ((int)i == offPiece ? angleOff : 0)); same = dz > 0; } }
    std::vector<Sf::Loop> loops; if (circ[i] >= 0) loops.push_back({{circ[i], true}}); const size_t j = (i + 1) % n; if (circ[j] >= 0) loops.push_back({{circ[j], false}});
    faces.push_back(F.face(surf, same, loops));
  }
  return F.solid(faces);
}
static Piece lineTo(double r, double z) { Piece p; p.r1 = r; p.z1 = z; return p; }
static Piece arcTo(double r, double z, double cr, double cz, bool ccw) { Piece p; p.r1 = r; p.z1 = z; p.arc = true; p.cr = cr; p.cz = cz; p.ccw = ccw; return p; }
// a frustum of a cone (half angle atan 3/4) whose upper rim is rounded: plane, cone, torus (it touches the cone and the upper plane), plane
static Outline roundedFrustum() { return Outline{0, 0, {lineTo(3, 0), lineTo(1.5, 2), arcTo(1.1, 2.2, 1.1, 1.7, true), lineTo(0, 2.2), lineTo(0, 0)}}; }
// a knob: a stem (cylinder), a hollow neck (a torus that touches the stem and the ball), a ball centred on the axis
static Outline knob() { return Outline{0, 0, {lineTo(1, 0), lineTo(1, 1), arcTo(1.2, 1.4, 1.5, 1, false), arcTo(0, 5, 0, 3, true), lineTo(0, 0)}}; }
// a lens with a rounded rim: plane, a torus inside the ball that touches it, the ball
static Outline lens() { return Outline{0, 0, {lineTo(2, 0), arcTo(2.4, 0.2, 2, 0.5, true), arcTo(0, 5, 0, 2, true), lineTo(0, 0)}}; }
// a vase: cylinder, a hollow torus, a round torus that touches it (the direction from centre to centre: (-3/5, 4/5), or (-4/5, 3/5)), plane
static Outline vase(bool steep) { return steep ? Outline{0, 0, {lineTo(2, 0), lineTo(2, 1), arcTo(2.2, 1.4, 2.5, 1, false), arcTo(1.9, 2.3, 1.9, 1.8, true), lineTo(0, 2.3), lineTo(0, 0)}}
                                                : Outline{0, 0, {lineTo(2, 0), lineTo(2, 1), arcTo(2.1, 1.3, 2.5, 1, false), arcTo(1.7, 2.1, 1.7, 1.6, true), lineTo(0, 2.1), lineTo(0, 0)}}; }

// ---- solids with a draft (every wall leans in by 5/12 per unit of height: half angle atan 5/12, cosine 12/13, sine 5/13)
static const double DRAFT = 5.0 / 12;
// a long hole's shape: two half cones round the lines x = +-L, y = 0 (radius r0 at z = 0), two planes that touch both
static std::string stadiumFile(double L, double r0, double H, double angleOff = 0, double planeOff = 0) {
  Sf F; const double r1 = r0 - DRAFT * H, ang = std::atan(DRAFT) + angleOff;
  auto P = [&](int sx, int sy, bool top) { return P3{sx * L, sy * (top ? r1 : r0), top ? H : 0.0}; };
  int v[2][2][2], arc[2][2], ln[2][2], rul[2][2];  // v[x][y][top]; arc[x][top]: the half circle at x = +-L; ln[y][top]: the line at y = +-r; rul[x][y]: the ruling
  for (int x = 0; x < 2; ++x) for (int y = 0; y < 2; ++y) for (int t = 0; t < 2; ++t) v[x][y][t] = F.vertex(P(2 * x - 1, 2 * y - 1, t));
  for (int x = 0; x < 2; ++x) for (int t = 0; t < 2; ++t) {  // counter-clockwise seen from above: at x = +L from y = -r to y = +r, at x = -L from +r to -r
    const int c = F.circle(P3{(2 * x - 1) * L, 0, t ? H : 0.0}, P3{0, 0, 1}, P3{1, 0, 0}, t ? r1 : r0); arc[x][t] = x ? F.edge(v[1][0][t], v[1][1][t], c) : F.edge(v[0][1][t], v[0][0][t], c); }
  for (int y = 0; y < 2; ++y) for (int t = 0; t < 2; ++t) ln[y][t] = F.edge(v[0][y][t], v[1][y][t], F.line(P(-1, 2 * y - 1, t), P(1, 2 * y - 1, t)));  // from -L to +L
  for (int x = 0; x < 2; ++x) for (int y = 0; y < 2; ++y) rul[x][y] = F.edge(v[x][y][0], v[x][y][1], F.line(P(2 * x - 1, 2 * y - 1, false), P(2 * x - 1, 2 * y - 1, true)));  // upwards
  std::vector<int> faces;
  // bottom (looks down: clockwise seen from above) and top
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{arc[1][0], false}, {ln[0][0], false}, {arc[0][0], false}, {ln[1][0], true}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, H}, P3{0, 0, 1}), true, {{{ln[0][1], true}, {arc[1][1], true}, {ln[1][1], false}, {arc[0][1], true}}}));
  // the two walls y = +-r(z): normals (0, +-12/13, 5/13)
  faces.push_back(F.face(F.plane(P3{0, r0 + planeOff, 0}, P3{0, 12, 5}), true, {{{ln[1][0], false}, {rul[0][1], true}, {ln[1][1], true}, {rul[1][1], false}}}));
  faces.push_back(F.face(F.plane(P3{0, -r0, 0}, P3{0, -12, 5}), true, {{{ln[0][0], true}, {rul[1][0], true}, {ln[0][1], false}, {rul[0][0], false}}}));
  // the two half cones (axis along -z from the top: the radius grows downwards)
  faces.push_back(F.face(F.cone(P3{L, 0, H}, P3{0, 0, -1}, r1, ang), true, {{{arc[1][0], true}, {rul[1][1], true}, {arc[1][1], false}, {rul[1][0], false}}}));
  faces.push_back(F.face(F.cone(P3{-L, 0, H}, P3{0, 0, -1}, r1, ang), true, {{{arc[0][0], true}, {rul[0][0], true}, {arc[0][1], false}, {rul[0][1], false}}}));
  return F.solid(faces);
}
static double stadiumArea(double L, double r) { return PI * r * r + 4 * L * r; }
static double stadiumVolume(double L, double r0, double z0, double z1) { auto I = [&](double z) { const double r = r0 - DRAFT * z; return -(PI * r * r * r / 3 + 2 * L * r * r) / DRAFT; }; return I(z1) - I(z0); }
// a peanut: two round ends (cones round x = +-3, y = 0, radius a = 2 at z = 0, leaning in) joined by two hollow walls (cones
// round x = 0, y = +-4, radius b = 3 at z = 0, leaning out): a + b = 5 at every height - the cones touch along four rulings
static std::string peanutFile(double H, double radiusOff = 0) {
  Sf F; const double ang = std::atan(DRAFT); auto a = [&](bool top) { return 2 - (top ? DRAFT * H : 0); }; auto b = [&](bool top) { return 3 + (top ? DRAFT * H : 0); };
  auto T = [&](int sx, int sy, bool top) { return P3{sx * (3 - 0.6 * a(top)), sy * 0.8 * a(top), top ? H : 0.0}; };  // where the cones touch
  int v[2][2][2], rul[2][2], endArc[2][2], neck[2][2];
  for (int x = 0; x < 2; ++x) for (int y = 0; y < 2; ++y) { for (int t = 0; t < 2; ++t) v[x][y][t] = F.vertex(T(2 * x - 1, 2 * y - 1, t)); rul[x][y] = F.edge(v[x][y][0], v[x][y][1], F.line(T(2 * x - 1, 2 * y - 1, false), T(2 * x - 1, 2 * y - 1, true))); }
  for (int t = 0; t < 2; ++t) {
    const double z = t ? H : 0.0;
    // the round ends, counter-clockwise seen from above: at +3 from y < 0 to y > 0, at -3 from y > 0 to y < 0
    endArc[1][t] = F.edge(v[1][0][t], v[1][1][t], F.circle(P3{3, 0, z}, P3{0, 0, 1}, P3{1, 0, 0}, a(t)));
    endArc[0][t] = F.edge(v[0][1][t], v[0][0][t], F.circle(P3{-3, 0, z}, P3{0, 0, 1}, P3{1, 0, 0}, a(t)));
    // the necks, as their circles run (counter-clockwise round their own centres): at y = +4 from x < 0 to x > 0 (below the centre), at y = -4 from x > 0 to x < 0
    neck[1][t] = F.edge(v[0][1][t], v[1][1][t], F.circle(P3{0, 4, z}, P3{0, 0, 1}, P3{1, 0, 0}, b(t)));
    neck[0][t] = F.edge(v[1][0][t], v[0][0][t], F.circle(P3{0, -4, z}, P3{0, 0, 1}, P3{1, 0, 0}, b(t)));
  }
  std::vector<int> faces;
  // the outline counter-clockwise seen from above: end(+3) up, the neck y > 0 from x > 0 to x < 0 (against its edge), end(-3) down, the neck y < 0 from x < 0 to x > 0 (against its edge)
  faces.push_back(F.face(F.plane(P3{0, 0, H}, P3{0, 0, 1}), true, {{{endArc[1][1], true}, {neck[1][1], false}, {endArc[0][1], true}, {neck[0][1], false}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{neck[0][0], true}, {endArc[0][0], false}, {neck[1][0], true}, {endArc[1][0], false}}}));
  faces.push_back(F.face(F.cone(P3{3, 0, H}, P3{0, 0, -1}, a(true) + radiusOff, ang), true, {{{endArc[1][0], true}, {rul[1][1], true}, {endArc[1][1], false}, {rul[1][0], false}}}));
  faces.push_back(F.face(F.cone(P3{-3, 0, H}, P3{0, 0, -1}, a(true), ang), true, {{{endArc[0][0], true}, {rul[0][0], true}, {endArc[0][1], false}, {rul[0][1], false}}}));
  // the necks look towards their axes (.F.): seen from outside (from the axis side) the face lies to the left going along the neck's own edge at the bottom
  faces.push_back(F.face(F.cone(P3{0, 4, 0}, P3{0, 0, 1}, 3, ang), false, {{{neck[1][0], false}, {rul[0][1], true}, {neck[1][1], true}, {rul[1][1], false}}}));
  faces.push_back(F.face(F.cone(P3{0, -4, 0}, P3{0, 0, 1}, 3, ang), false, {{{neck[0][0], false}, {rul[1][0], true}, {neck[0][1], true}, {rul[0][0], false}}}));
  return F.solid(faces);
}
static double peanutVolume(double z0, double z1) {
  const double th = std::atan(0.75), al = std::atan2(4.0, 3.0);
  auto I = [&](double z) { const double a = 2 - DRAFT * z, b = 3 + DRAFT * z; return 2 * (12 * z - th * b * b * b / (3 * DRAFT) - (PI - al) * a * a * a / (3 * DRAFT)); };
  return I(z1) - I(z0);
}
// a block whose top is the paraboloid z = 3 + (x^2 + y^2) / 8 (a B-spline surface: no equation), one upright edge rounded
// (radius 1: a cylinder that touches two flat faces - the two tangent lines end on the flat bottom and on the free-form top)
static std::string paraboloidTopFile(double radiusOff = 0) {
  Sf F; const double X[3] = {-4, 0, 4}; std::vector<std::vector<P3>> cp(3, std::vector<P3>(3));  // (the patch larger than the block: its sides are no edges of the solid)
  { const double S[3] = {16, -16, 16}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) cp[(size_t)i][(size_t)j] = P3{X[i], X[j], 3 + (S[i] + S[j]) / 8}; }  // (degree 2 x 2 over [-4, 4]^2: x^2 has the Bezier values 16, -16, 16)
  auto top = [](double x, double y) { return P3{x, y, 3 + (x * x + y * y) / 8}; };
  // the outline at the bottom, counter-clockwise: (-2,-2) -> (2,-2) -> (2,2) -> (-1,2) -> the rounding -> (-2,1) -> back; the rounded corner at (-2, 2): centre (-1, 1)
  const P3 b[5] = {P3{-2, -2, 0}, P3{2, -2, 0}, P3{2, 2, 0}, P3{-1, 2, 0}, P3{-2, 1, 0}}; int vb[5], vt[5], up[5], eb[5], et[5];
  for (int i = 0; i < 5; ++i) { vb[i] = F.vertex(b[i]); vt[i] = F.vertex(top(b[i][0], b[i][1])); up[i] = F.edge(vb[i], vt[i], F.line(b[i], top(b[i][0], b[i][1]))); }
  for (int i = 0; i < 5; ++i) { const int j = (i + 1) % 5;
    if (i == 3) eb[i] = F.edge(vb[i], vb[j], F.circle(P3{-1, 1, 0}, P3{0, 0, 1}, P3{1, 0, 0}, 1 + radiusOff)); else eb[i] = F.edge(vb[i], vb[j], F.line(b[i], b[j]));
    // the upper edges: parabolas in the upright planes (a Bezier curve of degree 2), and the curve of the cylinder on the paraboloid (given by points: a polyline is all the reader needs)
    const P3 A = top(b[i][0], b[i][1]), B = top(b[j][0], b[j][1]);
    if (i == 3) { std::vector<P3> c; const int N = 360; for (int k = 0; k <= N; ++k) { const double t = PI / 2 + (PI / 2) * k / N; c.push_back(top(-1 + std::cos(t), 1 + std::sin(t))); }
      // (a Bezier curve through nothing but its ends would be off the surface: the edge is written as a B-spline of degree 1 through the points)
      std::string p, mult, kn; for (size_t k = 0; k < c.size(); ++k) { p += (p.empty() ? "" : ",") + Sf::ref(F.pt(c[k])); mult += (mult.empty() ? "" : ",") + std::string(k == 0 || k + 1 == c.size() ? "2" : "1"); kn += (kn.empty() ? "" : ",") + num((double)k); }
      et[i] = F.edge(vt[i], vt[j], F.add("B_SPLINE_CURVE_WITH_KNOTS('',1,(" + p + "),.UNSPECIFIED.,.F.,.F.,(" + mult + "),(" + kn + "),.UNSPECIFIED.)")); }
    else { const P3 M{(A[0] + B[0]) / 2, (A[1] + B[1]) / 2, 0}; const double zm = 3 + (A[0] * B[0] + A[1] * B[1]) / 8; et[i] = F.edge(vt[i], vt[j], F.bezier({A, P3{M[0], M[1], zm}, B})); } }
  std::vector<int> faces;
  { Sf::Loop l; for (int i = 4; i >= 0; --i) l.push_back({eb[i], false}); faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {l})); }
  { Sf::Loop l; for (int i = 0; i < 5; ++i) l.push_back({et[i], true}); faces.push_back(F.face(F.bezierSurface(cp), true, {l})); }
  const P3 nrm[5] = {P3{0, -1, 0}, P3{1, 0, 0}, P3{0, 1, 0}, P3{0, 0, 0}, P3{-1, 0, 0}};
  for (int i = 0; i < 5; ++i) { const int j = (i + 1) % 5; const Sf::Loop l{{eb[i], true}, {up[j], true}, {et[i], false}, {up[i], false}};
    faces.push_back(F.face(i == 3 ? F.cylinder(P3{-1, 1, 0}, P3{0, 0, 1}, 1 + radiusOff) : F.plane(b[i], nrm[i]), true, {l})); }
  return F.solid(faces);
}
static double paraboloidTopVolume() {  // the integral of 3 + (x^2 + y^2) / 8 over the square less the corner outside the rounding
  const double square = 16 * 3 + (2 * (4.0 * 16 / 3)) / 8;  // the integral of x^2 over [-2, 2]^2 is 4 * 16 / 3
  // the corner: the unit square [-2, -1] x [1, 2] less the quarter disc round (-1, 1): in (s, t) = (x + 1, y - 1), s in [-1, 0], t in [0, 1], outside s^2 + t^2 < 1
  // integral of 3 + ((s - 1)^2 + (t + 1)^2) / 8 = 3 + (s^2 + t^2 + 2 + 2 (t - s)) / 8 over the unit square: 3 + (1/3 + 1/3 + 2 + 2) / 8; over the quarter disc: 3 pi / 4 + (pi / 8 + pi / 2 + 2 * (2 / 3)) / 8
  const double sq = 3 + (2.0 / 3 + 4) / 8, disc = 3 * PI / 4 + (PI / 8 + PI / 2 + 4.0 / 3) / 8;
  return square - (sq - disc);
}

// an S-shaped piece of pipe: a quarter of the torus round (0, 0, 0) (R = 3, tube 1) from (0, -3, 0) to (3, 0, 0), then a
// quarter of the torus round (6, 0, 0) on to (6, 3, 0): the two tori have parallel axes and one tube where they meet
// (the circle round (3, 0, 0) in the plane y = 0); two flat ends. Volume: pi r^2 times the length of the middle line.
static std::string sBendFile(double tubeOff = 0) {
  Sf F; const P3 c0{0, -3, 0}, ct{3, 0, 0}, c1{6, 3, 0};
  auto ring = [&](const P3& o, const P3& z, const P3& x) { const int v = F.vertex(P3{o[0] + x[0], o[1] + x[1], o[2] + x[2]}); return F.edge(v, v, F.circle(o, z, x, 1)); };
  const int e0 = ring(c0, P3{1, 0, 0}, P3{0, 1, 0}), et = ring(ct, P3{0, 1, 0}, P3{1, 0, 0}), e1 = ring(c1, P3{1, 0, 0}, P3{0, 1, 0});
  std::vector<int> faces;
  faces.push_back(F.face(F.plane(c0, P3{-1, 0, 0}), true, {{{e0, false}}}));
  faces.push_back(F.face(F.torus(P3{0, 0, 0}, P3{0, 0, 1}, 3, 1), true, {{{e0, true}}, {{et, false}}}));
  faces.push_back(F.face(F.torus(P3{6, 0, 0}, P3{0, 0, 1}, 3, 1 + tubeOff), true, {{{et, true}}, {{e1, false}}}));
  faces.push_back(F.face(F.plane(c1, P3{1, 0, 0}), true, {{{e1, true}}}));
  return F.solid(faces);
}
static double sBendVolume() { return PI * PI * 3; }

// ---- referees by slices across z for the solids with a draft: the outline at the height z as a polygon (many points on
// every arc), the part of it with n . x < d by clipping, the heights by Gauss's rule. Not the kernel; good to about 1e-6
// of the volume (the polygon is inside the arcs that bulge, outside those that are hollow).
typedef std::vector<std::array<double, 2>> Poly2;
static void arcPts(Poly2& P, double cx, double cy, double r, double t0, double t1, int n) { for (int k = 0; k < n; ++k) { const double t = t0 + (t1 - t0) * k / n; P.push_back({cx + r * std::cos(t), cy + r * std::sin(t)}); } }  // (without its end: the next piece starts there)
static Poly2 stadiumAt(double L, double r0, double z) { const double r = r0 - DRAFT * z; Poly2 P; arcPts(P, L, 0, r, -PI / 2, PI / 2, 2000); arcPts(P, -L, 0, r, PI / 2, 3 * PI / 2, 2000); return P; }
static Poly2 peanutAt(double z) { const double a = 2 - DRAFT * z, b = 3 + DRAFT * z, al = std::atan2(4.0, 3.0); Poly2 P;
  arcPts(P, 3, 0, a, -(PI - al), PI - al, 2000); arcPts(P, 0, 4, b, -al, -(PI - al), 2000); arcPts(P, -3, 0, a, al, 2 * PI - al, 2000); arcPts(P, 0, -4, b, PI - al, al, 2000); return P; }
// the area of the part of a polygon (counter-clockwise) with a x + b y < c
static double areaBelow(const Poly2& P, double a, double b, double c) {
  double A = 0; const size_t n = P.size();
  for (size_t i = 0; i < n; ++i) { std::array<double, 2> p = P[i], q = P[(i + 1) % n]; const double fp = a * p[0] + b * p[1] - c, fq = a * q[0] + b * q[1] - c;
    if (fp >= 0 && fq >= 0) continue;  // (the piece of the clipped outline along the line itself adds nothing that the sum below misses: see the origin taken on the line)
    if (fp * fq < 0) { const double t = fp / (fp - fq); const std::array<double, 2> m{p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t}; if (fp < 0) q = m; else p = m; }
    A += p[0] * q[1] - p[1] * q[0]; }
  return A / 2;
}
static double slicesBelow(const std::function<Poly2(double)>& at, double z0, double z1, const P3& n, double d) {
  const double h = std::hypot(n[0], n[1]); const int N = 240; double V = 0;
  if (h < 1e-12) { const double zc = d / n[2]; if (n[2] > 0) z1 = std::min(z1, zc); else z0 = std::max(z0, zc); if (!(z0 < z1)) return 0; }
  static const double gx[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640}, gw[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
  for (int i = 0; i < N; ++i) for (int g = 0; g < 5; ++g) {
    const double z = z0 + (z1 - z0) * (i + 0.5 + 0.5 * gx[g]) / N; Poly2 P = at(z); double A;
    if (h < 1e-12) A = areaBelow(P, 0, 0, 1); else {
      // the origin moved onto the line a x + b y = c: then the closing piece along the line adds no area
      const double c = d - n[2] * z, ox = n[0] * c / (h * h), oy = n[1] * c / (h * h); for (auto& x : P) { x[0] -= ox; x[1] -= oy; } A = areaBelow(P, n[0], n[1], 0); }
    V += A * gw[g] * 0.5 * (z1 - z0) / N; }
  return V;
}

// a box [0, 4] x [0, 3] x [0, 2] whose upright edge x = y = 0 is rounded (radius 1); the flat face x = 0 - which touches
// the rounding - is written as a B-spline surface (degree 2 x 2, larger than the face). bulge: its middle control point
// stands off the plane by that much (0: the surface IS the plane, and is read as one).
static std::string splinePlaneFile(double bulge) {
  Sf F; const P3 b[5] = {P3{1, 0, 0}, P3{4, 0, 0}, P3{4, 3, 0}, P3{0, 3, 0}, P3{0, 1, 0}}; int vb[5], vt[5], up[5], eb[5], et[5];
  auto top = [](const P3& x) { return P3{x[0], x[1], 2}; };
  for (int i = 0; i < 5; ++i) { vb[i] = F.vertex(b[i]); vt[i] = F.vertex(top(b[i])); up[i] = F.edge(vb[i], vt[i], F.line(b[i], top(b[i]))); }
  for (int i = 0; i < 5; ++i) { const int j = (i + 1) % 5;
    if (i == 4) { eb[i] = F.edge(vb[i], vb[j], F.circle(P3{1, 1, 0}, P3{0, 0, 1}, P3{1, 0, 0}, 1)); et[i] = F.edge(vt[i], vt[j], F.circle(P3{1, 1, 2}, P3{0, 0, 1}, P3{1, 0, 0}, 1)); }
    else { eb[i] = F.edge(vb[i], vb[j], F.line(b[i], b[j])); et[i] = F.edge(vt[i], vt[j], F.line(top(b[i]), top(b[j]))); } }
  std::vector<int> faces;
  { Sf::Loop l; for (int i = 4; i >= 0; --i) l.push_back({eb[i], false}); faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {l})); }
  { Sf::Loop l; for (int i = 0; i < 5; ++i) l.push_back({et[i], true}); faces.push_back(F.face(F.plane(P3{0, 0, 2}, P3{0, 0, 1}), true, {l})); }
  const P3 nrm[4] = {P3{0, -1, 0}, P3{1, 0, 0}, P3{0, 1, 0}, P3{-1, 0, 0}};
  for (int i = 0; i < 5; ++i) { const int j = (i + 1) % 5; const Sf::Loop l{{eb[i], true}, {up[j], true}, {et[i], false}, {up[i], false}}; int surf;
    if (i == 4) surf = F.cylinder(P3{1, 1, 0}, P3{0, 0, 1}, 1);
    else if (i == 3) { const double Y[3] = {-1, 2, 5}, Z[3] = {-1, 1, 3}; std::vector<std::vector<P3>> cp(3, std::vector<P3>(3));  // (u along z, v along y: the normal S_u x S_v looks along -x, out of the solid)
      for (int a = 0; a < 3; ++a) for (int c = 0; c < 3; ++c) cp[(size_t)a][(size_t)c] = P3{a == 1 && c == 1 ? bulge : 0.0, Y[c], Z[a]}; surf = F.bezierSurface(cp); }
    else surf = F.plane(b[i], nrm[i]);
    faces.push_back(F.face(surf, true, {l})); }
  return F.solid(faces);
}
static double splinePlaneVolume() { return 24 - 2 * (1 - PI / 4); }

struct HandCut { P3 n; double d; double below; };  // below < 0: not known here (the sum and the referee judge)
static void handSolid(const char* name, const std::string& text, double V, size_t tangent, const std::vector<HandCut>& cuts, const Outline* referee = nullptr) {
  const double t0 = now(); const Read r = readText(text); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", name, r.why.c_str()); return; }
  const TbCounts c = tbCounts(r.T); const double v = vol(r.T);
  std::printf("  %s: %zu faces, %zu edges (%zu tangent), %zu vertices; volume %.12f, expected %.12f", name, c.faces, c.edges, twins(r.T), c.vertices, v, V);
  CHECK(near(v, V, 1e-9)); CHECK(twins(r.T) == tangent);
  double worstSum = 0, worstRef = 0; int done = 0;
  for (const HandCut& h : cuts) {
    std::array<TbSolid, 2> p; const V3 n(Q::fromDouble(h.n[0]), Q::fromDouble(h.n[1]), Q::fromDouble(h.n[2]));
    try { p = tbCut(r.T, n, Q::fromDouble(h.d)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("\n  FAIL %s: the cut (%g %g %g) . x = %g refused: %s", name, h.n[0], h.n[1], h.n[2], h.d, e.what()); continue; }
    const double a = vol(p[0]), b = vol(p[1]); worstSum = std::max(worstSum, std::fabs(a + b - v)); CHECK(near(a + b, v, 1e-9)); ++done;
    if (h.below >= 0) { CHECK(near(a, h.below, 1e-9)); if (!near(a, h.below, 1e-9)) std::printf("\n    below %.12f, expected %.12f", a, h.below); }
    if (referee) { const double ra = outlineBelow(*referee, h.n, h.d); worstRef = std::max(worstRef, std::fabs(a - ra)); CHECK(std::fabs(a - ra) <= 2e-6 * V); }
    else if (h.below < 0) CHECK(g_pts.cut(r.T, n, Q::fromDouble(h.d), p, name, 4, 8));  // (no formula and no slices: points)
  }
  std::printf("; %d cuts, worst sum %.2g%s  (%.1f s)\n", done, worstSum, referee ? (", worst against the slices " + std::to_string(worstRef)).c_str() : "", now() - t0);
}

static void testHandKnown() {
  std::printf("[written by hand: cones, a sphere on the axis of a torus, two tori, a free-form surface beside tangent edges]\n");
  { const Outline o = roundedFrustum(); const double V = outlineVolume(o);  // (a frustum 3 -> 1.5 over 2, the ring under the rounding, a disc of radius 1.1 and height 0.2 ...: the sum of the closed formulas of its pieces)
    handSolid("frustum with a rounded rim (cone - torus - plane)", outlineFile(o), V, 2, {{P3{1, 0, 0}, 0, V / 2}, {P3{0, 0, 1}, 1, PI * (9 + 3 * 2.25 + 2.25 * 2.25) / 3}, {P3{0, 0, 1}, 2.1, -1}, {P3{1, 2, 3}, 5, -1}, {P3{3, 0, 4}, 9.5, -1}}, &o); }
  { const Outline o = knob(); const double V = outlineVolume(o);
    handSolid("knob (cylinder - hollow torus - ball on the axis)", outlineFile(o), V, 2, {{P3{0, 1, 0}, 0, V / 2}, {P3{0, 0, 1}, 0.375, PI * 0.375}, {P3{0, 0, 1}, 1.2, -1}, {P3{0, 0, 1}, 3, -1}, {P3{2, 1, 3}, 6, -1}}, &o); }
  { const Outline o = lens(); const double V = outlineVolume(o);
    handSolid("lens (plane - torus inside the ball - ball on the axis)", outlineFile(o), V, 2, {{P3{1, 0, 0}, 0, V / 2}, {P3{0, 0, 1}, 0.1, -1}, {P3{0, 0, 1}, 2, -1}, {P3{1, 1, 2}, 3, -1}}, &o); }
  for (bool steep : {false, true}) { const Outline o = vase(steep); const double V = outlineVolume(o);
    handSolid(steep ? "vase (two tori that touch; the auxiliary surface a cylinder)" : "vase (two tori that touch; the auxiliary surface a plane)", outlineFile(o), V, 3, {{P3{1, 0, 0}, 0, V / 2}, {P3{0, 0, 1}, 0.375, PI * 4 * 0.375}, {P3{0, 0, 1}, 1.2, -1}, {P3{0, 0, 1}, 1.7, -1}, {P3{1, 2, 2}, 3, -1}}, &o); }
  { const double L = 3, r0 = 2, H = 2.4, V = stadiumVolume(L, r0, 0, H);
    handSolid("long hole's shape with a draft (plane - cone: four tangent rulings)", stadiumFile(L, r0, H), V, 4, {{P3{0, 0, 1}, 1.2, stadiumVolume(L, r0, 0, 1.2)}, {P3{1, 0, 0}, 0, V / 2}, {P3{0, 1, 0}, 0, V / 2}, {P3{1, 0, 0}, 1, -1}, {P3{1, 1, 1}, 1.5, -1}, {P3{2, -1, 3}, 4.5, -1}});
    CHECK(near(stadiumVolume(L, r0, 0, H), (stadiumArea(L, 2) + stadiumArea(L, 1) + 4 * stadiumArea(L, 1.5)) * H / 6, 1e-12)); }  // (Simpson's rule is exact for a quadratic area)
  { const double L = 3, r0 = 2, H = 4.25, V = stadiumVolume(L, r0, 0, H);  // (the tips of the cones at z = 4.8: the patches of the cones, made longer than the faces, would reach them - they stop half way)
    handSolid("long hole's shape with a draft, nearly up to the tips of its cones", stadiumFile(L, r0, H), V, 4, {{P3{0, 0, 1}, 2, stadiumVolume(L, r0, 0, 2)}, {P3{0, 1, 0}, 0, V / 2}, {P3{1, 2, 3}, 5.5, -1}}); }
  { const double H = 1.2, V = peanutVolume(0, H);
    handSolid("peanut with a draft (cone - cone: four tangent rulings)", peanutFile(H), V, 4, {{P3{0, 0, 1}, 0.5, peanutVolume(0, 0.5)}, {P3{1, 0, 0}, 0, V / 2}, {P3{0, 1, 0}, 0, V / 2}, {P3{1, 1, 0}, 1, -1}, {P3{1, 2, 3}, 2, -1}}); }
  { const double V = splinePlaneVolume();  // (the B-spline surface is the plane x = 0: read as that plane, and then it may touch the rounding)
    handSolid("box with a rounded edge, one of the flat faces that touch the rounding written as a B-spline surface", splinePlaneFile(0), V, 2, {{P3{0, 0, 1}, 1, V / 2}, {P3{1, 0, 0}, 2.5, 15 - 2 * (1 - PI / 4)}, {P3{1, 1, 1}, 4.5, -1}}); }
  { const double V = sBendVolume();
    handSolid("S-shaped pipe (two tori with parallel axes and one tube; flat ends)", sBendFile(), V, 1, {{P3{0, 1, 0}, 0.375, -1}, {P3{0, 1, 0}, -1.25, -1}, {P3{1, 0, 0}, 1.5, -1}, {P3{1, 3, 1}, 9, -1}}); }  // (planes that do not cross the circle where the tori touch: see testHandRefused)
  { handSolid("block with a free-form top, one edge rounded (the tangent lines end on a surface without an equation)", paraboloidTopFile(), paraboloidTopVolume(), 2, {{P3{0, 0, 1}, 1, 16 - (1 - PI / 4)}, {P3{1, 0, 0}, 0.5, -1}, {P3{1, -1, 0}, -2.5, -1}, {P3{1, 1, 4}, 9, -1}}); }
}

static void testHandRefused() {
  std::printf("[written by hand: what is healed, what is refused]\n"); std::string why;
  auto healed = [&](const char* name, const std::string& text, double V) { const Read r = readText(text); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", name, r.why.c_str()); return; } std::printf("  %s: read, volume off by %.2g\n", name, vol(r.T) - V); CHECK(near(vol(r.T), V, 1e-5)); };
  auto refused = [&](const char* name, const std::string& text, const char* say) { const Read r = readText(text); std::printf("  %s: %s\n", name, r.ok ? "READ" : r.why.c_str()); CHECK(!r.ok); if (say) CHECK(r.why.find(say) != std::string::npos); CHECK(r.why.find("THROWN") == std::string::npos); };
  { const Outline o = roundedFrustum(); const double V = outlineVolume(o);
    healed("frustum: the torus's small radius off by 2e-7", outlineFile(o, 2e-7, 2), V); healed("frustum: the cone's radius off by 3e-7", outlineFile(o, 3e-7, 1), V); healed("frustum: the cone's angle off by 1e-8", outlineFile(o, 0, 1, 1e-8), V);
    refused("frustum: the torus's small radius off by 1e-3", outlineFile(o, 1e-3, 2), nullptr); refused("frustum: the cone's angle off by 1e-3", outlineFile(o, 0, 1, 1e-3), nullptr);
    const Read r = readText(outlineFile(o)); CHECK(r.ok);
    if (r.ok) { CHECK(refusedCut(r.T, v3(q(0), q(0), q(1)), q(2), &why)); std::printf("  frustum: cut in the plane of the circle where the cone and the torus touch (z = 2): %s\n", why.c_str()); CHECK(refusedCut(r.T, v3(q(0), q(0), q(1)), q(11, 5), &why)); } }
  { const Outline o = knob(); const double V = outlineVolume(o);
    healed("knob: the ball's radius off by 2e-7", outlineFile(o, 2e-7, 3), V); refused("knob: the ball's radius off by 1e-3", outlineFile(o, 1e-3, 3), nullptr);
    const Read r = readText(outlineFile(o)); CHECK(r.ok); if (r.ok) { CHECK(refusedCut(r.T, v3(q(0), q(0), q(1)), q(7, 5), &why)); std::printf("  knob: cut in the plane of the circle where the ball and the torus touch (z = 7/5): %s\n", why.c_str()); } }
  { const Outline o = vase(true); const double V = outlineVolume(o); healed("vase: one torus's small radius off by 2e-7", outlineFile(o, 2e-7, 3), V); refused("vase: one torus's small radius off by 1e-3", outlineFile(o, 1e-3, 3), nullptr); }
  { const double L = 3, r0 = 2, H = 2.4, V = stadiumVolume(L, r0, 0, H);
    healed("long hole: the cones' angle off by 1e-8", stadiumFile(L, r0, H, 1e-8), V); healed("long hole: one wall off by 3e-7", stadiumFile(L, r0, H, 0, 3e-7), V);
    refused("long hole: one wall off by 1e-3", stadiumFile(L, r0, H, 0, 1e-3), nullptr); refused("long hole: the cones' angle off by 1e-3", stadiumFile(L, r0, H, 1e-3), nullptr);
    const Read r = readText(stadiumFile(L, r0, H)); CHECK(r.ok);
    if (r.ok) { CHECK(refusedCut(r.T, v3(q(1), q(0), q(0)), q(3), &why)); std::printf("  long hole: cut through two tangent rulings (x = 3): %s\n", why.c_str());  // the plane through the axis of one cone holds both of its tangent rulings
      CHECK(refusedCut(r.T, v3(q(0), q(12), q(5)), q(24), &why)); } }  // in a wall
  { const double H = 1.2, V = peanutVolume(0, H); healed("peanut: one cone's radius off by 2e-7", peanutFile(H, 2e-7), V); refused("peanut: one cone's radius off by 1e-3", peanutFile(H, 1e-3), nullptr);
    const Read r = readText(peanutFile(H)); CHECK(r.ok); if (r.ok) { CHECK(refusedCut(r.T, v3(q(4), q(-3), q(0)), q(-12), &why)); std::printf("  peanut: cut along a tangent ruling (the plane through the two axes): %s\n", why.c_str()); } }
  { healed("B-spline face that is a plane within a tenth of the tolerance (its middle control point off by 1e-6)", splinePlaneFile(1e-6), splinePlaneVolume());
    refused("B-spline face that is no plane (its middle control point off by 1e-4): a tangent edge on a free-form surface", splinePlaneFile(1e-4), "a tangent edge on a free-form surface"); }
  { healed("S-shaped pipe: one tube's radius off by 2e-7", sBendFile(2e-7), sBendVolume()); refused("S-shaped pipe: one tube's radius off by 1e-3", sBendFile(1e-3), nullptr);
    const Read r = readText(sBendFile()); CHECK(r.ok); if (r.ok) { CHECK(refusedCut(r.T, v3(q(0), q(1), q(0)), q(0), &why)); std::printf("  S-shaped pipe: cut in the plane of the circle where the tori touch (y = 0): %s\n", why.c_str());
      // the two whole tori cross each other as well, in a curve through the two points (3, 0, +-1) of the circle in which they touch: a plane across that circle is refused (that its curves on the two faces meet in one point only is not proved)
      // (2026-12-09: a plane across that circle is no longer refused - the two edges of the cut face are told apart by the sides of the plane of the circle, tb.hpp touchApart; the cut itself: testBend)
      } }
  { healed("free-form top: the rounding's radius off by 2e-7", paraboloidTopFile(2e-7), paraboloidTopVolume()); refused("free-form top: the rounding's radius off by 1e-3", paraboloidTopFile(1e-3), nullptr); }
}

// Random planes through the solids written by hand, against the referees by slices (not the kernel). A cut that is
// refused is counted, not a failure; a cut that is made must agree.
static void testHandReferees() {
  std::printf("[written by hand: random planes against the slices]\n"); std::mt19937 rng(20261208);
  struct Fam { const char* name; std::string text; double V; std::function<double(const P3&, double)> below; P3 lo, hi; double rel; };
  std::vector<Fam> fams;
  auto rev = [&](const char* name, const Outline& o, double rmax, double zmax) { fams.push_back(Fam{name, outlineFile(o), outlineVolume(o), [o](const P3& n, double d) { return outlineBelow(o, n, d); }, P3{-rmax, -rmax, 0}, P3{rmax, rmax, zmax}, 2e-6}); };
  rev("frustum with a rounded rim", roundedFrustum(), 3, 2.2); rev("knob", knob(), 2, 5); rev("lens", lens(), 3, 5); rev("vase (plane)", vase(false), 2.2, 2.1); rev("vase (cylinder)", vase(true), 2.4, 2.3);
  { const double L = 3, r0 = 2, H = 2.4; fams.push_back(Fam{"long hole's shape with a draft", stadiumFile(L, r0, H), stadiumVolume(L, r0, 0, H), [=](const P3& n, double d) { return slicesBelow([=](double z) { return stadiumAt(L, r0, z); }, 0, H, n, d); }, P3{-5, -2, 0}, P3{5, 2, H}, 5e-6}); }
  { const double H = 1.2; fams.push_back(Fam{"peanut with a draft", peanutFile(H), peanutVolume(0, H), [=](const P3& n, double d) { return slicesBelow(peanutAt, 0, H, n, d); }, P3{-5, -2, 0}, P3{5, 2, H}, 5e-6}); }
  std::uniform_int_distribution<int> comp(-8, 8); std::uniform_real_distribution<double> unit(0.25, 0.75);
  for (const Fam& f : fams) {
    const double t0 = now(); const Read r = readText(f.text); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", f.name, r.why.c_str()); continue; }
    const double v = vol(r.T); int cut = 0, refusedN = 0; double worst = 0, worstSum = 0; std::map<std::string, int> whyN;
    for (int k = 0; k < 6; ++k) {
      P3 n{0, 0, 0}; while (lenP(n) == 0) n = P3{(double)comp(rng), (double)comp(rng), (double)comp(rng)};
      P3 x; for (int c = 0; c < 3; ++c) x[c] = f.lo[c] + (f.hi[c] - f.lo[c]) * unit(rng);
      const double d = std::round(dotP(n, x) * 64) / 64 + 1.0 / 128;  // (a multiple of 1/128 that is none of 1/64: through nothing round)
      std::array<TbSolid, 2> pc; try { pc = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); }
      catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); ++refusedN; ++whyN[std::string(e.what()).substr(0, 110)]; continue; }
      const double a = vol(pc[0]), b = vol(pc[1]), ra = f.below(n, d); ++cut; worstSum = std::max(worstSum, std::fabs(a + b - v) / v); worst = std::max(worst, std::fabs(a - ra) / f.V);
      CHECK(near(a + b, v, 1e-9)); CHECK(std::fabs(a - ra) <= f.rel * f.V); if (!(std::fabs(a - ra) <= f.rel * f.V)) std::printf("    (%g %g %g) . x = %g: below %.9f, the slices say %.9f\n", n[0], n[1], n[2], d, a, ra);
    }
    std::printf("  %s: %d cuts made, %d refused; worst sum %.2g, worst against the slices %.2g of the volume  (%.1f s)\n", f.name, cut, refusedN, worstSum, worst, now() - t0);
    for (const auto& kv : whyN) std::printf("    refused %d: %s\n", kv.second, kv.first.c_str());
    CHECK(cut >= 3);
  }
}

// ---- the borders of free-form surfaces as tangent edges (2026-12-08, the third round): a free-form surface whose
// border is a line or a circle of an analytic surface that it touches there. The files are written with rounded
// numbers (weights like sqrt(1/2), placements by thirds, inches): the reader puts the border on the exact curve and
// the next row of control points so that the surfaces touch, and proves it (tb_tangent.hpp, step_tb_tangent_free.hpp).
struct Move {  // x -> s R x + t
  double s = 1; double R[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; P3 t{0, 0, 0};
  P3 dir(const P3& d) const { P3 r; for (int i = 0; i < 3; ++i) r[i] = R[i][0] * d[0] + R[i][1] * d[1] + R[i][2] * d[2]; return r; }
  P3 at(const P3& x) const { P3 r = dir(x); for (int i = 0; i < 3; ++i) r[i] = s * r[i] + t[i]; return r; }
  // the plane n . y < d of the moved solid, as a plane of the solid before the move
  void back(const P3& n, double d, P3& n0, double& d0) const { for (int j = 0; j < 3; ++j) n0[j] = s * (R[0][j] * n[0] + R[1][j] * n[1] + R[2][j] * n[2]); d0 = d - dotP(n, t); }
};
static Move moveOf(int k) {
  Move M; if (k == 0) return M;
  if (k == 1) { M.s = 25.4; M.t = P3{10, -20, 5}; return M; }  // inches to millimetres
  if (k == 2) { const double r[3][3] = {{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M.R[i][j] = r[i][j] / 3; M.t = P3{1, 2, 3}; return M; }  // a turn by thirds
  if (k == 3) { const double r[3][3] = {{0.6, -0.8, 0}, {0.8, 0.6, 0}, {0, 0, 1}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M.R[i][j] = r[i][j]; M.s = 0.001; return M; }  // millimetres to metres, turned round z
  const double r[3][3] = {{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M.R[i][j] = r[j][i] / 3; M.s = 1000; M.t = P3{-300, 50, 7}; return M;
}
// a B-spline surface from its control points P[i][j] (i along u), weights (empty: none) and the text of its knots
static int splineSurf(Sf& F, const std::vector<std::vector<P3>>& P, const std::vector<std::vector<double>>& W, int du, int dv, const std::string& knots) {
  std::string rows, ws;
  for (const auto& r : P) { std::string row; for (const P3& x : r) row += (row.empty() ? "" : ",") + Sf::ref(F.pt(x)); rows += (rows.empty() ? "(" : ",(") + row + ")"; }
  for (const auto& r : W) { std::string row; for (double w : r) row += (row.empty() ? "" : ",") + num(w); ws += (ws.empty() ? "(" : ",(") + row + ")"; }
  const std::string deg = std::to_string(du) + "," + std::to_string(dv);
  if (W.empty()) return F.add("B_SPLINE_SURFACE_WITH_KNOTS(''," + deg + ",(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.," + knots + ",.UNSPECIFIED.)");
  return F.add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(" + deg + ",(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(" + knots + ",.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())");
}
// The box [0, 4] x [0, 3] x [0, 2] with its upright edge x = y = 0 rounded by a free-form surface from the line
// (1, 0, z) of the wall y = 0 to the line (0, 1, z) of the wall x = 0. arc: a quarter of a circle (radius 1) as a
// rational surface of degree 2 with the weight sqrt(1/2) - a rounded number; else a parabola with the middle control
// point `mid` ((0, 0): it touches both walls). borderOff: the surface's border at (1, 0) stands off the wall by that much.
static std::string freeFilletFile(bool arc, const Move& M = Move(), P3 mid = P3{0, 0, 0}, double borderOff = 0) {
  Sf F; const P3 b[5] = {P3{1, 0, 0}, P3{4, 0, 0}, P3{4, 3, 0}, P3{0, 3, 0}, P3{0, 1, 0}}; int vb[5], vt[5], up[5], eb[5], et[5];
  auto top = [](const P3& x) { return P3{x[0], x[1], 2}; }; auto at = [&](const P3& x) { return M.at(x); };
  for (int i = 0; i < 5; ++i) { vb[i] = F.vertex(at(b[i])); vt[i] = F.vertex(at(top(b[i]))); up[i] = F.edge(vb[i], vt[i], F.line(at(b[i]), at(top(b[i])))); }
  for (int i = 0; i < 5; ++i) { const int j = (i + 1) % 5;
    if (i == 4 && arc) { eb[i] = F.edge(vb[i], vb[j], F.circle(at(P3{1, 1, 0}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s)); et[i] = F.edge(vt[i], vt[j], F.circle(at(P3{1, 1, 2}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s)); }
    else if (i == 4) { eb[i] = F.edge(vb[i], vb[j], F.bezier({at(b[4]), at(mid), at(b[0])})); et[i] = F.edge(vt[i], vt[j], F.bezier({at(top(b[4])), at(top(mid)), at(top(b[0]))})); }
    else { eb[i] = F.edge(vb[i], vb[j], F.line(at(b[i]), at(b[j]))); et[i] = F.edge(vt[i], vt[j], F.line(at(top(b[i])), at(top(b[j])))); } }
  std::vector<int> faces;
  { Sf::Loop l; for (int i = 4; i >= 0; --i) l.push_back({eb[i], false}); faces.push_back(F.face(F.plane(at(P3{0, 0, 0}), M.dir(P3{0, 0, -1})), true, {l})); }
  { Sf::Loop l; for (int i = 0; i < 5; ++i) l.push_back({et[i], true}); faces.push_back(F.face(F.plane(at(P3{0, 0, 2}), M.dir(P3{0, 0, 1})), true, {l})); }
  const P3 nrm[4] = {P3{0, -1, 0}, P3{1, 0, 0}, P3{0, 1, 0}, P3{-1, 0, 0}};
  for (int i = 0; i < 5; ++i) { const int j = (i + 1) % 5; const Sf::Loop l{{eb[i], true}, {up[j], true}, {et[i], false}, {up[i], false}}; int surf;
    if (i == 4) {  // u along z, v from the wall y = 0 to the wall x = 0: the normal S_u x S_v looks out of the solid
      std::vector<std::vector<P3>> cp(2, std::vector<P3>(3)); for (int a = 0; a < 2; ++a) { const double z = a ? 2.0 : 0.0; cp[(size_t)a][0] = at(P3{1, borderOff, z}); cp[(size_t)a][1] = at(P3{mid[0], mid[1], z}); cp[(size_t)a][2] = at(P3{0, 1, z}); }
      const double w = std::sqrt(0.5); surf = splineSurf(F, cp, arc ? std::vector<std::vector<double>>{{1, w, 1}, {1, w, 1}} : std::vector<std::vector<double>>{}, 1, 2, "(2,2),(3,3),(0.,1.),(0.,1.)"); }
    else surf = F.plane(at(b[i]), M.dir(nrm[i]));
    faces.push_back(F.face(surf, true, {l})); }
  return F.solid(faces);
}
// the area between the two walls and the parabola with the middle control point (a, b); the outline at any height
static double parabolaCorner(const P3& mid) { return (mid[0] + mid[1]) / 3 + 1.0 / 6; }
static double freeFilletVolume(bool arc, const P3& mid = P3{0, 0, 0}) { return 24 - 2 * (arc ? 1 - PI / 4 : parabolaCorner(mid)); }
static Poly2 freeFilletAt(bool arc) { Poly2 P{{1, 0}, {4, 0}, {4, 3}, {0, 3}}; const int n = 4000;
  if (arc) arcPts(P, 1, 1, 1, PI, 1.5 * PI, n); else for (int k = 0; k < n; ++k) { const double t = (double)k / n; P.push_back({t * t, (1 - t) * (1 - t)}); }
  return P; }
// A rod round the z axis: a cylinder of radius 1 from z = 0 to 1, then a free-form surface of revolution (rational,
// degree 2 x 2, closed round the axis) with the outline rho = 1 + (z - 1)^2 / 4 up to z = 2: it leaves the cylinder
// along the whole circle z = 1, touching it. off: the free-form surface's radii larger by that much.
static std::string flareFile(const Move& M = Move(), double off = 0) {
  Sf F; const double zs[3] = {0, 1, 2}, rs[3] = {1, 1, 1.25}; int circ[3];
  for (int i = 0; i < 3; ++i) { const int v = F.vertex(M.at(P3{rs[i], 0, zs[i]})); circ[i] = F.edge(v, v, F.circle(M.at(P3{0, 0, zs[i]}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s * rs[i])); }
  std::vector<int> faces;
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, -1})), true, {Sf::Loop{{circ[0], false}}}));
  faces.push_back(F.face(F.cylinder(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.s), true, {Sf::Loop{{circ[0], true}}, Sf::Loop{{circ[1], false}}}));
  { const double w = std::sqrt(0.5), cx[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, cy[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, pr[3] = {1 + off, 1 + off, 1.25 + off}, pz[3] = {1, 1.5, 2};
    std::vector<std::vector<P3>> cp(9, std::vector<P3>(3)); std::vector<std::vector<double>> W(9, std::vector<double>(3));
    for (int i = 0; i < 9; ++i) for (int j = 0; j < 3; ++j) { cp[(size_t)i][(size_t)j] = M.at(P3{pr[j] * cx[i], pr[j] * cy[i], pz[j]}); W[(size_t)i][(size_t)j] = i % 2 ? w : 1.0; }
    faces.push_back(F.face(splineSurf(F, cp, W, 2, 2, "(3,2,2,2,3),(3,3),(0.,1.,2.,3.,4.),(0.,1.)"), true, {Sf::Loop{{circ[1], true}}, Sf::Loop{{circ[2], false}}})); }
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, 2}), M.dir(P3{0, 0, 1})), true, {Sf::Loop{{circ[2], true}}}));
  return F.solid(faces);
}
static double flareRadius(double z) { return z < 1 ? 1.0 : 1 + (z - 1) * (z - 1) / 4; }
static double flareVolume(double z1 = 2) { const double s = std::max(0.0, z1 - 1); return PI * (std::min(z1, 1.0) + s + s * s * s / 6 + s * s * s * s * s / 80); }
static Poly2 flareAt(double z) { Poly2 P; arcPts(P, 0, 0, flareRadius(z), 0, 2 * PI, 8000); return P; }
struct KeepFree { bool was; KeepFree() : was(ttKeepFreeForm()) { ttKeepFreeForm() = true; } ~KeepFree() { ttKeepFreeForm() = was; } };  // (the free-form surfaces that are cylinders ... stay free-form surfaces)

static void testFreeKnown() {
  std::printf("[the border of a free-form surface as a tangent edge: known volumes]\n");
  { const double V = freeFilletVolume(false);  // 24 - 1/3
    handSolid("box, one edge rounded by a parabola (a free-form surface that touches two walls along its borders)", freeFilletFile(false), V, 2,
              {{P3{0, 0, 1}, 1, V / 2}, {P3{1, 0, 0}, 2.5, 15 - 1.0 / 3}, {P3{0, 1, 0}, 2, 16 - 1.0 / 3}, {P3{1, 1, 0}, 1.25, 2 * (0.78125 - 1.0 / 6)}, {P3{1, 1, 0}, 0.75, -1}, {P3{1, 1, 1}, 4.5, -1}, {P3{1, 0, 0}, 0.5, -1}}); }  // (x + y < 5/4: a triangle less the whole corner; x + y = 1/2 would touch the parabola)
  { KeepFree keep; const double V = freeFilletVolume(true);
    handSolid("box, one edge rounded by a quarter circle written as a rational surface (weight sqrt(1/2), kept a free-form surface)", freeFilletFile(true), V, 2,
              {{P3{0, 0, 1}, 1, V / 2}, {P3{1, 0, 0}, 2.5, 15 - 2 * (1 - PI / 4)}, {P3{1, 1, 0}, 1.25, 2 * (0.78125 - (1 - PI / 4))}, {P3{1, 1, 0}, 0.75, -1}, {P3{1, 1, 1}, 4.5, -1}}); }
  { KeepFree keep; const double V = flareVolume();
    handSolid("rod that flares out of its cylinder (a closed free-form surface of revolution touches the cylinder along a whole circle)", flareFile(), V, 1,
              {{P3{3, 1, 0}, 0, V / 2}, {P3{0, 0, 1}, 1.5, flareVolume(1.5)}, {P3{0, 0, 1}, 0.5, flareVolume(0.5)}, {P3{2, 1, 3}, 4.5, -1}, {P3{1, 0, 0}, 0.25, -1}}); }  // (not through the seams of the closed surface, at the quarter turns: such planes are refused)
}
static void testFreeRefused() {
  std::printf("[the border of a free-form surface as a tangent edge: what is healed, what is refused]\n"); std::string why;
  auto healed = [&](const char* name, const std::string& text, double V) { const Read r = readText(text); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", name, r.why.c_str()); return; } std::printf("  %s: read (%zu tangent edges), volume off by %.2g\n", name, twins(r.T), vol(r.T) - V); CHECK(near(vol(r.T), V, 1e-5)); CHECK(twins(r.T) == 2 || twins(r.T) == 1); };
  // never a wrong solid: refused, or read with the edge as an ordinary one (the faces cross there) and then with the volume of that shape
  auto refusedOr = [&](const char* name, const std::string& text, double V, const char* say) { const Read r = readText(text);
    if (r.ok) { std::printf("  %s: READ with %zu tangent edges, volume %.12f (that shape: %.12f)\n", name, twins(r.T), vol(r.T), V); CHECK(V > 0 && near(vol(r.T), V, 1e-9)); }
    else { std::printf("  %s: %s\n", name, r.why.c_str()); CHECK(r.why.find("THROWN") == std::string::npos); if (say) CHECK(r.why.find(say) != std::string::npos); } };
  healed("parabola: its middle control points off by 2e-7 (it does not quite touch)", freeFilletFile(false, Move(), P3{2e-7, -2e-7, 0}), freeFilletVolume(false));
  healed("parabola: its border off the wall by 1e-6", freeFilletFile(false, Move(), P3{0, 0, 0}, 1e-6), freeFilletVolume(false));
  healed("parabola: its border off the wall by -1e-6 (inside the wall)", freeFilletFile(false, Move(), P3{0, 0, 0}, -1e-6), freeFilletVolume(false));
  { const P3 mid{1e-3, 1e-3, 0}; refusedOr("parabola: its middle control points off by 1e-3", freeFilletFile(false, Move(), mid), freeFilletVolume(false, mid), nullptr); }
  { const P3 mid{0, std::tan(0.1 * PI / 180), 0}; refusedOr("parabola: it leaves the wall y = 0 at 0.1 degrees (a crease, not a tangent edge)", freeFilletFile(false, Move(), mid), freeFilletVolume(false, mid), nullptr); }
  { const P3 mid{0, std::tan(2 * PI / 180), 0}; const Read r = readText(freeFilletFile(false, Move(), mid));  // a plain crease: the edge is an ordinary one, the other border still touches
    CHECK(r.ok); if (r.ok) { std::printf("  parabola: it leaves the wall y = 0 at 2 degrees: read with %zu tangent edge(s), volume off by %.2g\n", twins(r.T), vol(r.T) - freeFilletVolume(false, mid)); CHECK(twins(r.T) == 1); CHECK(near(vol(r.T), freeFilletVolume(false, mid), 1e-9)); } else std::printf("  parabola at 2 degrees: NOT READ: %s\n", r.why.c_str()); }
  refusedOr("parabola: its border off the wall by 1e-3", freeFilletFile(false, Move(), P3{0, 0, 0}, 1e-3), -1, nullptr);
  { const Read r = readText(freeFilletFile(false)); CHECK(r.ok);
    if (r.ok) { CHECK(refusedCut(r.T, v3(q(1), q(0), q(0)), q(1), &why)); std::printf("  parabola: cut along a tangent line (x = 1): %s\n", why.c_str()); CHECK(refusedCut(r.T, v3(q(1), q(1), q(0)), q(1), &why)); std::printf("  parabola: cut through both tangent lines (x + y = 1): %s\n", why.c_str()); } }
  { KeepFree keep;
    healed("quarter circle as a rational surface: its border off the wall by 1e-6", freeFilletFile(true, Move(), P3{0, 0, 0}, 1e-6), freeFilletVolume(true));
    refusedOr("quarter circle as a rational surface: its border off the wall by 1e-3", freeFilletFile(true, Move(), P3{0, 0, 0}, 1e-3), -1, nullptr);
    healed("flaring rod: the free-form surface's radii off by 2e-7", flareFile(Move(), 2e-7), flareVolume());
    refusedOr("flaring rod: the free-form surface's radii off by 1e-3", flareFile(Move(), 1e-3), -1, nullptr);
    const Read r = readText(flareFile()); CHECK(r.ok); if (r.ok) { CHECK(refusedCut(r.T, v3(q(0), q(0), q(1)), q(1), &why)); std::printf("  flaring rod: cut in the plane of the circle where it leaves the cylinder (z = 1): %s\n", why.c_str()); } }
}
static void testFreeReferees() {
  std::printf("[the border of a free-form surface as a tangent edge: placements, units, random planes against the slices and the other ways]\n"); std::mt19937 rng(20261209);
  // (1) the quarter circle: the same file read with its rounding as a cylinder (the path of before), and the solid of ops.hpp
  { const double t0 = now(); const std::string text = freeFilletFile(true); const Read old = readText(text); Read fresh; { KeepFree keep; fresh = readText(text); }
    CHECK(old.ok && fresh.ok);
    if (old.ok && fresh.ok) { CHECK(near(vol(fresh.T), vol(old.T), 1e-12)); CHECK(tbCounts(fresh.T).faces == tbCounts(old.T).faces); CHECK(twins(fresh.T) == twins(old.T));
      const MixedSolid m = roundedEdge(q(4), q(3), q(2), q(1)); CHECK(near(vol(fresh.T), volume(m), 1e-12)); Tally t; planes("quarter circle as a free-form surface", m, fresh.T, rng, 12, t);
      std::printf("  quarter circle kept a free-form surface: volume %.12f, read as a cylinder %.12f, ops.hpp %.12f; %d planes cut, %d refused, %d against ops.hpp: worst difference %.2g, worst sum %.2g  (%.1f s)\n", vol(fresh.T), vol(old.T), volume(m), t.cut, t.refused, t.refereed, t.worst, t.worstSum, now() - t0);
      for (const auto& w : t.why) std::printf("    refused %d: %s\n", w.second, w.first.c_str());
      CHECK(t.cut >= 6); CHECK(t.refereed > 0); } else std::printf("  quarter circle: NOT READ: %s | %s\n", old.why.c_str(), fresh.why.c_str()); }
  // (2) placements and units; random planes against the slices
  struct Fam { const char* name; int kind; std::function<Poly2(double)> at; double V; P3 lo, hi; };
  const std::vector<Fam> fams{{"parabola", 0, [](double) { return freeFilletAt(false); }, freeFilletVolume(false), P3{0, 0, 0}, P3{4, 3, 2}},
                              {"quarter circle (kept)", 1, [](double) { return freeFilletAt(true); }, freeFilletVolume(true), P3{0, 0, 0}, P3{4, 3, 2}},
                              {"flaring rod (kept)", 2, flareAt, flareVolume(), P3{-1, -1, 0}, P3{1, 1, 2}}};
  std::uniform_int_distribution<int> comp(-8, 8); std::uniform_real_distribution<double> unit(0.2, 0.8);
  for (const Fam& f : fams) for (int mv = 0; mv < 5; ++mv) {
    if (f.kind == 2 && mv != 0 && mv != 2 && mv != 3) continue;
    const double t0 = now(); const Move M = moveOf(mv); const std::string text = f.kind == 2 ? flareFile(M) : freeFilletFile(f.kind == 1, M);
    Read r; if (f.kind) { KeepFree keep; r = readText(text); } else r = readText(text);
    CHECK(r.ok); if (!r.ok) { std::printf("  %s, placement %d: NOT READ: %s\n", f.name, mv, r.why.c_str()); continue; }
    const double s3 = M.s * M.s * M.s, v = vol(r.T); CHECK(near(v, s3 * f.V, 1e-9)); CHECK(twins(r.T) == (f.kind == 2 ? 1u : 2u));
    int cut = 0, refusedN = 0; double worst = 0, worstSum = 0; std::map<std::string, int> whyN;
    for (int k = 0; k < 5; ++k) {
      P3 n{0, 0, 0}; while (lenP(n) == 0) n = P3{(double)comp(rng), (double)comp(rng), (double)comp(rng)};
      P3 x; for (int c = 0; c < 3; ++c) x[c] = f.lo[c] + (f.hi[c] - f.lo[c]) * unit(rng);
      const double d = std::round(dotP(n, M.at(x)) * 64 / M.s) / 64 * M.s + M.s / 128;
      std::array<TbSolid, 2> pc; try { pc = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); }
      catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); ++refusedN; ++whyN[std::string(e.what()).substr(0, 110)]; continue; }
      P3 n0; double d0; M.back(n, d, n0, d0); const double zmax = 2;
      const double a = vol(pc[0]), b = vol(pc[1]), ra = s3 * slicesBelow(f.at, 0, zmax, n0, d0); ++cut; worstSum = std::max(worstSum, std::fabs(a + b - v) / v); worst = std::max(worst, std::fabs(a - ra) / (s3 * f.V));
      CHECK(near(a + b, v, 1e-9)); CHECK(std::fabs(a - ra) <= 5e-6 * s3 * f.V); if (!(std::fabs(a - ra) <= 5e-6 * s3 * f.V)) std::printf("    (%g %g %g) . x = %g: below %.9g, the slices say %.9g\n", n[0], n[1], n[2], d, a, ra);
    }
    std::printf("  %s, placement %d (scale %g): volume off by %.2g of it; %d cuts made, %d refused; worst sum %.2g, worst against the slices %.2g of the volume  (%.1f s)\n", f.name, mv, M.s, (v - s3 * f.V) / (s3 * f.V), cut, refusedN, worstSum, worst, now() - t0);
    for (const auto& kv : whyN) std::printf("    refused %d: %s\n", kv.second, kv.first.c_str());
    CHECK(cut >= 2);
  }
}

// A flange round the z axis: a disc of radius 2 and height 1/2, a stem above it (a cylinder of radius 1 up to z = 2, or
// a cone from radius 1 at z = 1 to 5/8 at z = 3/2), and between the top of the disc and the stem a free-form surface of
// revolution (rational, degree 2 x 2, closed) with a parabola as its outline: it touches the plane z = 1/2 along the
// circle of radius 3/2 (the auxiliary surface: a cylinder) and the stem along the circle z = 1 - both of its borders.
static double flangeMid(bool cone) { return cone ? 1.375 : 1.0; }  // the radius of the middle control point: where the stem's line meets z = 1/2
static double flangeTop(bool cone) { return cone ? 1.5 : 2.0; }
static std::string flangeFile(bool cone, const Move& M = Move(), double off = 0) {
  Sf F; const double zs[5] = {0, 0.5, 0.5, 1, flangeTop(cone)}, rs[5] = {2, 2, 1.5, 1, cone ? 0.625 : 1.0}; int circ[5];
  for (int i = 0; i < 5; ++i) { const int v = F.vertex(M.at(P3{rs[i], 0, zs[i]})); circ[i] = F.edge(v, v, F.circle(M.at(P3{0, 0, zs[i]}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s * rs[i])); }
  auto ring = [&](int surf, int i) { return F.face(surf, true, {Sf::Loop{{circ[i], true}}, Sf::Loop{{circ[i + 1], false}}}); };
  std::vector<int> faces;
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, -1})), true, {Sf::Loop{{circ[0], false}}}));
  faces.push_back(ring(F.cylinder(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.s * 2), 0));
  faces.push_back(ring(F.plane(M.at(P3{0, 0, 0.5}), M.dir(P3{0, 0, 1})), 1));
  { const double w = std::sqrt(0.5), cx[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, cy[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, pr[3] = {1.5 + off, flangeMid(cone) + off, 1 + off}, pz[3] = {0.5, 0.5, 1};
    std::vector<std::vector<P3>> cp(9, std::vector<P3>(3)); std::vector<std::vector<double>> W(9, std::vector<double>(3));
    for (int i = 0; i < 9; ++i) for (int j = 0; j < 3; ++j) { cp[(size_t)i][(size_t)j] = M.at(P3{pr[j] * cx[i], pr[j] * cy[i], pz[j]}); W[(size_t)i][(size_t)j] = i % 2 ? w : 1.0; }
    faces.push_back(ring(splineSurf(F, cp, W, 2, 2, "(3,2,2,2,3),(3,3),(0.,1.,2.,3.,4.),(0.,1.)"), 2)); }
  faces.push_back(ring(cone ? F.cone(M.at(P3{0, 0, 1.5}), M.dir(P3{0, 0, -1}), M.s * 0.625, std::atan(0.75)) : F.cylinder(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.s), 3));
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, flangeTop(cone)}), M.dir(P3{0, 0, 1})), true, {Sf::Loop{{circ[4], true}}}));
  return F.solid(faces);
}
static double flangeRadius(bool cone, double z) {
  if (z < 0.5) return 2; if (z > 1) return cone ? 1 - 0.75 * (z - 1) : 1.0;
  const double t = std::sqrt(2 * (z - 0.5)); return 1.5 * (1 - t) * (1 - t) + 2 * flangeMid(cone) * t * (1 - t) + t * t;  // (z = 1/2 + t^2 / 2 on the parabola)
}
// the volume below the height z1: closed formulas for the disc and the stem, Gauss's rule for the polynomial rho^2 z' = rho^2 t on the parabola (degree 5: exact)
static double flangeVolume(bool cone, double z1 = 1e9) {
  z1 = std::min(z1, flangeTop(cone)); double V = PI * 4 * std::min(z1, 0.5); if (z1 <= 0.5) return V;
  { const double t1 = std::sqrt(2 * (std::min(z1, 1.0) - 0.5)); static const double gx[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640}, gw[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
    for (int g = 0; g < 5; ++g) { const double t = 0.5 * t1 * (1 + gx[g]), r = 1.5 * (1 - t) * (1 - t) + 2 * flangeMid(cone) * t * (1 - t) + t * t; V += PI * r * r * t * gw[g] * 0.5 * t1; } }
  if (z1 <= 1) return V; const double h = z1 - 1, r1 = cone ? 1 - 0.75 * h : 1.0; return V + PI * h * (1 + r1 + r1 * r1) / 3;
}
static void testFreeFlange() {
  std::printf("[the border of a free-form surface as a tangent edge: both borders of one closed surface (a plane and a cylinder, a plane and a cone)]\n"); KeepFree keep; std::string why; std::mt19937 rng(20261210);
  CHECK(near(flangeVolume(false), PI * (2 + 71.0 / 120 + 1), 1e-13));
  for (bool cone : {false, true}) { const double V = flangeVolume(cone); const char* name = cone ? "flange with a conical stem (the free-form surface touches a plane and a cone along circles)" : "flange with a round stem (the free-form surface touches a plane and a cylinder along circles)";
    handSolid(name, flangeFile(cone), V, 2, {{P3{3, 1, 0}, 0, V / 2}, {P3{0, 0, 1}, 0.25, PI}, {P3{0, 0, 1}, 0.75, flangeVolume(cone, 0.75)}, {P3{0, 0, 1}, 1.25, flangeVolume(cone, 1.25)}, {P3{2, 1, 3}, 2.5, -1}, {P3{1, 0, 0}, 1.25, -1}});
    { const Read r = readText(flangeFile(cone, Move(), 2e-7)); CHECK(r.ok); if (r.ok) { std::printf("  the same, the free-form surface's radii off by 2e-7: read, volume off by %.2g\n", vol(r.T) - V); CHECK(near(vol(r.T), V, 1e-5)); CHECK(twins(r.T) == 2); } else std::printf("  the same, radii off by 2e-7: NOT READ: %s\n", r.why.c_str()); }
    { const Read r = readText(flangeFile(cone, Move(), 1e-3)); std::printf("  the same, the free-form surface's radii off by 1e-3: %s\n", r.ok ? "READ" : r.why.c_str()); CHECK(!r.ok); CHECK(r.why.find("THROWN") == std::string::npos); }
    { const Read r = readText(flangeFile(cone)); CHECK(r.ok); if (r.ok) { CHECK(refusedCut(r.T, v3(q(0), q(0), q(1)), q(1), &why)); CHECK(refusedCut(r.T, v3(q(0), q(0), q(1)), q(1, 2), &why)); std::printf("  the same, cut in the plane it touches (z = 1/2): %s\n", why.c_str()); } }
    for (int mv : {0, 2, 3}) {
      const double t0 = now(); const Move M = moveOf(mv); const Read r = readText(flangeFile(cone, M)); CHECK(r.ok); if (!r.ok) { std::printf("  placement %d: NOT READ: %s\n", mv, r.why.c_str()); continue; }
      const double s3 = M.s * M.s * M.s, v = vol(r.T); CHECK(near(v, s3 * V, 1e-9)); CHECK(twins(r.T) == 2);
      std::uniform_int_distribution<int> comp(-8, 8); std::uniform_real_distribution<double> unit(0.2, 0.8); int cut = 0, refusedN = 0; double worst = 0, worstSum = 0; std::map<std::string, int> whyN;
      for (int k = 0; k < 5; ++k) {
        P3 n{0, 0, 0}; while (lenP(n) == 0) n = P3{(double)comp(rng), (double)comp(rng), (double)comp(rng)};
        const P3 x{-2 + 4 * unit(rng), -2 + 4 * unit(rng), flangeTop(cone) * unit(rng)}; const double d = std::round(dotP(n, M.at(x)) * 64 / M.s) / 64 * M.s + M.s / 128;
        std::array<TbSolid, 2> pc; try { pc = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); }
        catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); ++refusedN; ++whyN[std::string(e.what()).substr(0, 110)]; continue; }
        P3 n0; double d0; M.back(n, d, n0, d0);
        const double a = vol(pc[0]), b = vol(pc[1]), ra = s3 * slicesBelow([cone](double z) { Poly2 P; arcPts(P, 0, 0, flangeRadius(cone, z), 0, 2 * PI, 8000); return P; }, 0, flangeTop(cone), n0, d0);
        ++cut; worstSum = std::max(worstSum, std::fabs(a + b - v) / v); worst = std::max(worst, std::fabs(a - ra) / (s3 * V));
        CHECK(near(a + b, v, 1e-9)); CHECK(std::fabs(a - ra) <= 5e-6 * s3 * V); if (!(std::fabs(a - ra) <= 5e-6 * s3 * V)) std::printf("    (%g %g %g) . x = %g: below %.9g, the slices say %.9g\n", n[0], n[1], n[2], d, a, ra);
      }
      std::printf("  placement %d (scale %g): volume off by %.2g of it; %d cuts made, %d refused; worst sum %.2g, worst against the slices %.2g of the volume  (%.1f s)\n", mv, M.s, (v - s3 * V) / (s3 * V), cut, refusedN, worstSum, worst, now() - t0);
      for (const auto& kv : whyN) std::printf("    refused %d: %s\n", kv.second, kv.first.c_str());
      CHECK(cut >= 2);
    }
  }
}

// ---- the borders of free-form surfaces that are ELLIPSES (2026-12-08, the fourth round): the rails of a rounding
// between a cylinder and a slanted plane. On a plane the border is an ellipse (the auxiliary surface: a leaning circular
// cylinder through it), on a cylinder its section by a plane (the auxiliary surface: that plane). The files give the
// surfaces exactly (rational, written in doubles), or - as the real files do - with polynomial borders that only follow
// the ellipse (cubic splines with double knots, C1): the reader raises the knots, puts every span of the border on the
// exact ellipse and the next row so that the surfaces touch, and proves it.
struct Rail2 { std::vector<std::array<double, 2>> p; std::vector<double> w; int deg = 2; std::string mult, vals; };  // a plane curve as a B-spline: control points, weights (empty: none), degree, the text of its knots
static void railKnots(Rail2& R, int spans) { R.mult = "(" + std::to_string(R.deg + 1); R.vals = "(0."; for (int k = 1; k < spans; ++k) { R.mult += "," + std::to_string(R.deg == 3 ? 2 : R.deg); R.vals += "," + std::to_string(k) + "."; } R.mult += "," + std::to_string(R.deg + 1) + ")"; R.vals += "," + std::to_string(spans) + ".)"; }
// the cubic spline through f at `spans` + 1 parameters with the derivatives df there (C1, double knots)
static Rail2 hermiteRail(const std::function<std::array<double, 2>(double)>& f, const std::function<std::array<double, 2>(double)>& df, double a, double b, int spans) {
  Rail2 R; R.deg = 3; const double h = (b - a) / spans; R.p.push_back(f(a));
  for (int k = 0; k < spans; ++k) { const double t0 = a + h * k, t1 = t0 + h; const auto p0 = f(t0), p1 = f(t1), d0 = df(t0), d1 = df(t1); R.p.push_back({p0[0] + h * d0[0] / 3, p0[1] + h * d0[1] / 3}); R.p.push_back({p1[0] - h * d1[0] / 3, p1[1] - h * d1[1] / 3}); }
  R.p.push_back(f(b)); railKnots(R, spans); return R;
}
// the unit circle as rational arcs of degree 2 between the angles given (degrees)
static Rail2 arcsRail(const std::vector<double>& deg) {
  Rail2 R; R.deg = 2; R.p.push_back({std::cos(deg[0] * PI / 180), std::sin(deg[0] * PI / 180)}); R.w.push_back(1);
  for (size_t k = 0; k + 1 < deg.size(); ++k) { const double a = deg[k] * PI / 180, b = deg[k + 1] * PI / 180, m = 0.5 * (a + b), c = std::cos(0.5 * (b - a)); R.p.push_back({std::cos(m) / c, std::sin(m) / c}); R.w.push_back(c); R.p.push_back({std::cos(b), std::sin(b)}); R.w.push_back(1); }
  railKnots(R, (int)deg.size() - 1); return R;
}
static int ellipseCurve(Sf& F, const Move& M, const P3& o, const P3& z, const P3& x, double ra, double rb) { return F.add("ELLIPSE(''," + Sf::ref(F.axis(M.at(o), M.dir(z), M.dir(x))) + "," + num(M.s * ra) + "," + num(M.s * rb) + ")"); }

// (1) The box [0, 4] x [0, 3] x [0, 2] with its upright edge x = y = 0 rounded by a free-form surface whose width grows
// with the height: at the height z a parabola from (r, 0) to (0, r) with the middle control point (0, 0),
// r(z) = 5/2 - 3/2 sqrt(1 - 4 z^2 / 25). Its border on the wall y = 0 is an arc of the ELLIPSE round (5/2, 0, 0) with
// the half axes 3/2 (along x) and 5/2 (along z), from (1, 0, 0) to (8/5, 0, 2); the same on the wall x = 0.
static const double ELL_PHI1 = std::asin(0.8);
static Rail2 ellRailExact() { Rail2 R; R.deg = 2; R.p = {{1, 0}, {1, 1.25}, {1.6, 2}}; R.w = {1, 1, 1.25}; railKnots(R, 1); return R; }
static Rail2 ellRailSpline(int spans = 8) { return hermiteRail([](double t) { return std::array<double, 2>{2.5 - 1.5 * std::cos(t), 2.5 * std::sin(t)}; }, [](double t) { return std::array<double, 2>{1.5 * std::sin(t), 2.5 * std::cos(t)}; }, 0, ELL_PHI1, spans); }
// borderOff: the border on the wall y = 0 stands off the wall by that much; tilt: the surface leaves the wall y = 0 at that angle
static std::string ellFilletFile(const Rail2& R, const Move& M = Move(), double borderOff = 0, double tilt = 0) {
  Sf F; const double tt = std::tan(tilt); const P3 b[5] = {P3{1, 0, 0}, P3{4, 0, 0}, P3{4, 3, 0}, P3{0, 3, 0}, P3{0, 1, 0}}, t[5] = {P3{1.6, 0, 2}, P3{4, 0, 2}, P3{4, 3, 2}, P3{0, 3, 2}, P3{0, 1.6, 2}}; int vb[5], vt[5], up[5], eb[5], et[5];
  auto at = [&](const P3& x) { return M.at(x); };
  for (int i = 0; i < 5; ++i) { vb[i] = F.vertex(at(b[i])); vt[i] = F.vertex(at(t[i])); }
  up[0] = F.edge(vb[0], vt[0], ellipseCurve(F, M, P3{2.5, 0, 0}, P3{0, 1, 0}, P3{1, 0, 0}, 1.5, 2.5));
  up[4] = F.edge(vb[4], vt[4], ellipseCurve(F, M, P3{0, 2.5, 0}, P3{-1, 0, 0}, P3{0, 1, 0}, 1.5, 2.5));
  for (int i = 1; i < 4; ++i) up[i] = F.edge(vb[i], vt[i], F.line(at(b[i]), at(t[i])));
  for (int i = 0; i < 5; ++i) { const int j = (i + 1) % 5;
    if (i == 4) { eb[i] = F.edge(vb[i], vb[j], F.bezier({at(b[4]), at(P3{0, tt, 0}), at(b[0])})); et[i] = F.edge(vt[i], vt[j], F.bezier({at(t[4]), at(P3{0, 1.6 * tt, 2}), at(t[0])})); }
    else { eb[i] = F.edge(vb[i], vb[j], F.line(at(b[i]), at(b[j]))); et[i] = F.edge(vt[i], vt[j], F.line(at(t[i]), at(t[j]))); } }
  std::vector<int> faces;
  { Sf::Loop l; for (int i = 4; i >= 0; --i) l.push_back({eb[i], false}); faces.push_back(F.face(F.plane(at(P3{0, 0, 0}), M.dir(P3{0, 0, -1})), true, {l})); }
  { Sf::Loop l; for (int i = 0; i < 5; ++i) l.push_back({et[i], true}); faces.push_back(F.face(F.plane(at(P3{0, 0, 2}), M.dir(P3{0, 0, 1})), true, {l})); }
  const P3 nrm[4] = {P3{0, -1, 0}, P3{1, 0, 0}, P3{0, 1, 0}, P3{-1, 0, 0}};
  for (int i = 0; i < 5; ++i) { const int j = (i + 1) % 5; const Sf::Loop l{{eb[i], true}, {up[j], true}, {et[i], false}, {up[i], false}}; int surf;
    if (i == 4) {  // u along the rail (upward), v from the wall y = 0 to the wall x = 0
      const size_t n = R.p.size(); std::vector<std::vector<P3>> cp(n, std::vector<P3>(3)); std::vector<std::vector<double>> W;
      for (size_t a = 0; a < n; ++a) { const double x = R.p[a][0], z = R.p[a][1]; cp[a][0] = at(P3{x, borderOff, z}); cp[a][1] = at(P3{0, x * tt, z}); cp[a][2] = at(P3{0, x, z}); if (!R.w.empty()) W.push_back({R.w[a], R.w[a], R.w[a]}); }
      surf = splineSurf(F, cp, W, R.deg, 2, R.mult + ",(3,3)," + R.vals + ",(0.,1.)"); }
    else surf = F.plane(at(b[i]), M.dir(nrm[i]));
    faces.push_back(F.face(surf, true, {l})); }
  return F.solid(faces);
}
static double ellFilletR(double z) { return 2.5 - 1.5 * std::sqrt(std::max(0.0, 1 - 4 * z * z / 25)); }
// the integral of r(z)^2 from 0 to z1 (closed)
static double ellFilletI(double z1) { const double s = 2 * z1 / 5, ph = std::asin(s); return 6.25 * z1 - 7.5 * 1.25 * (ph + s * std::sqrt(1 - s * s)) + 2.25 * (z1 - 4 * z1 * z1 * z1 / 75); }
static double ellFilletVolume(double z1 = 2, double tilt = 0) { return 12 * z1 - (std::tan(tilt) / 3 + 1.0 / 6) * ellFilletI(z1); }
static Poly2 ellFilletAt(double z) { const double r = ellFilletR(z); Poly2 P{{r, 0}, {4, 0}, {4, 3}, {0, 3}}; const int n = 4000; for (int k = 0; k < n; ++k) { const double t = (double)k / n; P.push_back({t * t * r, (1 - t) * (1 - t) * r}); } return P; }

// (2) A rod round the z axis: a cylinder of radius 1 from z = 0 up to the slanted plane z = 1 + 3/4 x, then a free-form
// surface (degree 2 across) that leaves the cylinder along the whole ELLIPSE in which that plane cuts it, touching it,
// and widens to the circle of radius 5/4 at z = 5/2. Its rows: (c, 1 + 3/4 c_x), (c, 3/2 + 3/4 c_x), (5/4 c, 5/2) for
// the points c of the unit circle. off: the lower two rows' radii larger by that much; lean: the middle row's radius
// larger by that much (the surface then leaves the cylinder at the angle atan(2 lean)).
static std::string ellFlareFile(const Rail2& R, const Move& M = Move(), double off = 0, double lean = 0) {
  Sf F; std::vector<int> faces;
  const int v0 = F.vertex(M.at(P3{1, 0, 0})), v1 = F.vertex(M.at(P3{1, 0, 1.75})), v2 = F.vertex(M.at(P3{1.25, 0, 2.5}));
  const int c0 = F.edge(v0, v0, F.circle(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s)), c1 = F.edge(v1, v1, ellipseCurve(F, M, P3{0, 0, 1}, P3{-0.6, 0, 0.8}, P3{0.8, 0, 0.6}, 1.25, 1)), c2 = F.edge(v2, v2, F.circle(M.at(P3{0, 0, 2.5}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s * 1.25));
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, -1})), true, {Sf::Loop{{c0, false}}}));
  faces.push_back(F.face(F.cylinder(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.s), true, {Sf::Loop{{c0, true}}, Sf::Loop{{c1, false}}}));
  { const size_t n = R.p.size(); std::vector<std::vector<P3>> cp(n, std::vector<P3>(3)); std::vector<std::vector<double>> W;
    for (size_t a = 0; a < n; ++a) { const double x = R.p[a][0], y = R.p[a][1]; cp[a][0] = M.at(P3{(1 + off) * x, (1 + off) * y, 1 + 0.75 * x}); cp[a][1] = M.at(P3{(1 + off + lean) * x, (1 + off + lean) * y, 1.5 + 0.75 * x}); cp[a][2] = M.at(P3{1.25 * x, 1.25 * y, 2.5}); if (!R.w.empty()) W.push_back({R.w[a], R.w[a], R.w[a]}); }
    faces.push_back(F.face(splineSurf(F, cp, W, R.deg, 2, R.mult + ",(3,3)," + R.vals + ",(0.,1.)"), true, {Sf::Loop{{c1, true}}, Sf::Loop{{c2, false}}})); }
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, 2.5}), M.dir(P3{0, 0, 1})), true, {Sf::Loop{{c2, true}}}));
  return F.solid(faces);
}
static Rail2 circleRailSpline(int spans = 48) { return hermiteRail([](double t) { return std::array<double, 2>{std::cos(t), std::sin(t)}; }, [](double t) { return std::array<double, 2>{-std::sin(t), std::cos(t)}; }, 0, 2 * PI, spans); }
// the volume: the top disc's z dx dy less that of the free-form surface (Gauss's rule: the integrand is a polynomial of degree 5 in v), the mean height over a turn being 1 + v + v^2 / 2
static double ellFlareVolume(double lean = 0) {
  static const double gx[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640}, gw[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891}; double I = 0;
  for (int g = 0; g < 5; ++g) { const double v = 0.5 * (1 + gx[g]), rho = 1 + 2 * lean * v * (1 - v) + v * v / 4, drho = 2 * lean * (1 - 2 * v) + v / 2; I += 0.5 * gw[g] * (1 + v + v * v / 2) * rho * drho; }
  return PI * (2.5 * 25.0 / 16 - 2 * I);
}
// the outline at the height z: along every direction from the axis the solid reaches to the cylinder (below the slanted plane) or to the free-form surface
static Poly2 ellFlareAt(double z) { Poly2 P; const int n = 8000;
  for (int k = 0; k < n; ++k) { const double th = 2 * PI * k / n, c = std::cos(th), z0 = 1 + 0.75 * c; double rho = 1;
    if (z > z0) { const double A = 0.5 - 0.75 * c, d = z - z0; const double v = std::fabs(A) < 1e-12 ? d : (-1 + std::sqrt(1 + 4 * A * d)) / (2 * A); rho = 1 + v * v / 4; }  // z = z0 + v + A v^2
    P.push_back({rho * c, rho * std::sin(th)}); }
  return P; }

// (3) A collar: a round base of radius 2 from z = 0 up to the slanted plane z = 1 + 5/12 x, a stem of radius 1 up to
// z = 5/2, and between the plane and the stem a free-form surface of THREE rows (degree 2 across, as the roundings of
// the real files): (3/2 c, 1 + 5/8 c_x) - an ellipse of the plane -, (c, 1 + 5/12 c_x), (c, 3/2 + 5/12 c_x) - the section
// of the stem by a plane. It touches the plane along the one ellipse and the stem along the other: its middle row is
// next to both borders. (With z' = z - 5/12 x the solid is one of revolution between two slanted planes.)
static std::string collarFile(const Rail2& R, const Move& M = Move(), double off = 0) {
  Sf F; std::vector<int> faces; const P3 nz{-5.0 / 13, 0, 12.0 / 13}, nx{12.0 / 13, 0, 5.0 / 13};
  const int v0 = F.vertex(M.at(P3{2, 0, 0})), v1 = F.vertex(M.at(P3{2, 0, 1 + 5.0 / 6})), v2 = F.vertex(M.at(P3{1.5, 0, 1.625})), v3 = F.vertex(M.at(P3{1, 0, 1.5 + 5.0 / 12})), v4 = F.vertex(M.at(P3{1, 0, 2.5}));
  const int c0 = F.edge(v0, v0, F.circle(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s * 2)), e1 = F.edge(v1, v1, ellipseCurve(F, M, P3{0, 0, 1}, nz, nx, 13.0 / 6, 2)), e2 = F.edge(v2, v2, ellipseCurve(F, M, P3{0, 0, 1}, nz, nx, 13.0 / 8, 1.5)),
            e3 = F.edge(v3, v3, ellipseCurve(F, M, P3{0, 0, 1.5}, nz, nx, 13.0 / 12, 1)), c4 = F.edge(v4, v4, F.circle(M.at(P3{0, 0, 2.5}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s));
  auto ring = [&](int surf, int a, int b) { return F.face(surf, true, {Sf::Loop{{a, true}}, Sf::Loop{{b, false}}}); };
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, -1})), true, {Sf::Loop{{c0, false}}}));
  faces.push_back(ring(F.cylinder(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.s * 2), c0, e1));
  faces.push_back(ring(F.plane(M.at(P3{0, 0, 1}), M.dir(nz)), e1, e2));
  { const size_t n = R.p.size(); std::vector<std::vector<P3>> cp(n, std::vector<P3>(3)); std::vector<std::vector<double>> W;
    for (size_t a = 0; a < n; ++a) { const double x = R.p[a][0], y = R.p[a][1]; cp[a][0] = M.at(P3{(1.5 + off) * x, (1.5 + off) * y, 1 + 0.625 * x}); cp[a][1] = M.at(P3{(1 + off) * x, (1 + off) * y, 1 + 5 * x / 12}); cp[a][2] = M.at(P3{(1 + off) * x, (1 + off) * y, 1.5 + 5 * x / 12}); if (!R.w.empty()) W.push_back({R.w[a], R.w[a], R.w[a]}); }
    faces.push_back(ring(splineSurf(F, cp, W, R.deg, 2, R.mult + ",(3,3)," + R.vals + ",(0.,1.)"), e2, e3)); }
  faces.push_back(ring(F.cylinder(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.s), e3, c4));
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, 2.5}), M.dir(P3{0, 0, 1})), true, {Sf::Loop{{c4, true}}}));
  return F.solid(faces);
}
static double collarVolume() { return PI * (4 + 71.0 / 120 + 1); }
static const double COLLAR_Z0 = -1, COLLAR_Z1 = 3;  // (z' from -5/6 to 5/2 + 5/12; the wider range puts the steps of the outline at z' = 1 and 3/2 between two slices)
// the outline at the height z' = z - 5/12 x: a disc, cut off by the bottom z = 0 (x >= -12/5 z') or by the top z = 5/2 (x <= 12/5 (5/2 - z'))
static Poly2 collarAt(double zs) {
  double r = 2; if (zs >= 1.5) r = 1; else if (zs > 1) { const double v = std::sqrt(2 * (zs - 1)); r = 1.5 - v + v * v / 2; }
  const double lo = -2.4 * zs, hi = 2.4 * (2.5 - zs); Poly2 P; const int n = 8000;
  if (lo >= r || hi <= -r) return Poly2{{0, 0}, {0, 0}, {0, 0}};
  if (lo > -r) { const double a = std::acos(lo / r); for (int k = 0; k <= n; ++k) { const double t = -a + 2 * a * k / n; P.push_back({r * std::cos(t), r * std::sin(t)}); } return P; }
  if (hi < r) { const double a = std::acos(hi / r); for (int k = 0; k <= n; ++k) { const double t = a + (2 * PI - 2 * a) * k / n; P.push_back({r * std::cos(t), r * std::sin(t)}); } return P; }
  arcPts(P, 0, 0, r, 0, 2 * PI, n); return P;
}
static P3 collarNormal(const P3& n) { return P3{n[0] + 5 * n[2] / 12, n[1], n[2]}; }  // n . (x, y, z) = n' . (x, y, z')

// a solid whose file only follows the shape: read, the tangent edges there, the volume near the shape's, cuts against the slices
static void nearSolid(const char* name, const std::string& text, double V, size_t tangent, double rel, const std::function<Poly2(double)>& at, double zmax, const std::vector<HandCut>& cuts, double zmin = 0, const std::function<P3(const P3&)>& nmap = nullptr) {
  const double t0 = now(); const Read r = readText(text); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", name, r.why.c_str()); return; }
  const TbCounts c = tbCounts(r.T); const double v = vol(r.T);
  std::printf("  %s: %zu faces, %zu edges (%zu tangent), %zu vertices; volume %.12f, the shape's %.12f (off by %.2g of it)", name, c.faces, c.edges, twins(r.T), c.vertices, v, V, (v - V) / V);
  CHECK(std::fabs(v - V) <= rel * V); CHECK(twins(r.T) == tangent); double worstSum = 0, worstRef = 0; int done = 0;
  for (const HandCut& h : cuts) {
    std::array<TbSolid, 2> p; const V3 n(Q::fromDouble(h.n[0]), Q::fromDouble(h.n[1]), Q::fromDouble(h.n[2]));
    try { p = tbCut(r.T, n, Q::fromDouble(h.d)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("\n  FAIL %s: the cut (%g %g %g) . x = %g refused: %s", name, h.n[0], h.n[1], h.n[2], h.d, e.what()); continue; }
    const double a = vol(p[0]), b = vol(p[1]), ra = slicesBelow(at, zmin, zmax, nmap ? nmap(h.n) : h.n, h.d); worstSum = std::max(worstSum, std::fabs(a + b - v)); worstRef = std::max(worstRef, std::fabs(a - ra)); CHECK(near(a + b, v, 1e-9)); CHECK(std::fabs(a - ra) <= std::max(rel, 5e-6) * V); ++done;
  }
  std::printf("; %d cuts, worst sum %.2g, worst against the slices %.2g  (%.1f s)\n", done, worstSum, worstRef, now() - t0);
}
static void testEllKnown() {
  std::printf("[a border of a free-form surface that is an ellipse, as a tangent edge: known volumes]\n");
  CHECK(near(ellFlareVolume(), PI * 1351 / 480, 1e-13));
  { const double V = ellFilletVolume(), I = ellFilletI(2);
    handSolid("box, one edge rounded with a growing width (a free-form surface touches two walls along arcs of ellipses; rational, exact)", ellFilletFile(ellRailExact()), V, 2,
              {{P3{0, 0, 1}, 1, ellFilletVolume(1)}, {P3{1, 0, 0}, 2.5, 15 - I / 6}, {P3{0, 1, 0}, 2, 16 - I / 6}, {P3{1, 1, 0}, 2, 4 - I / 6}, {P3{1, 1, 1}, 2.25, -1}, {P3{1, 1, 1}, 4.5, -1}, {P3{3, -1, 2}, 4.125, -1}});
    nearSolid("the same, its borders cubic splines that follow the ellipses (8 spans, double knots: as the real files)", ellFilletFile(ellRailSpline()), V, 2, 1e-5, ellFilletAt, 2,
              {{P3{0, 0, 1}, 1, -1}, {P3{1, 1, 0}, 2, -1}, {P3{1, 1, 1}, 2.25, -1}, {P3{3, -1, 2}, 4.125, -1}}); }
  { const double V = ellFlareVolume();
    handSolid("rod that flares out of its cylinder along a slanted ellipse (a closed free-form surface touches the cylinder along a whole section by a plane; rational, exact)", ellFlareFile(arcsRail({0, 90, 180, 270, 360})), V, 1,
              {{P3{0, 0, 1}, 0.125, PI / 8}, {P3{0, 0, 1}, 1.5, -1}, {P3{2, 1, 3}, 4.5, -1}, {P3{1, 0, 0}, 0.25, -1}, {P3{3, 1, -2}, -1.75, -1}});
    nearSolid("the same, its rows cubic splines that follow the circle (48 spans, double knots)", ellFlareFile(circleRailSpline()), V, 1, 1e-5, ellFlareAt, 2.5,
              {{P3{0, 0, 1}, 1.5, -1}, {P3{2, 1, 3}, 4.5, -1}, {P3{1, 0, 0}, 0.25, -1}}); }
  { const double V = collarVolume();
    nearSolid("collar: a rounding of three rows between a slanted plane and a stem (it touches the plane along an ellipse and the cylinder along its section by a plane; rational, exact)", collarFile(arcsRail({0, 90, 180, 270, 360})), V, 2, 1e-9, collarAt, COLLAR_Z1,
              {{P3{0, 0, 1}, 0.125, -1}, {P3{0, 0, 1}, 1.28125, -1}, {P3{2, 1, 3}, 4.53125, -1}, {P3{1, 0, 0}, 0.25, -1}, {P3{3, 1, -2}, -1.75, -1}}, COLLAR_Z0, collarNormal);  // (z = 1.25 and (2 1 3) . x = 4.5 are refused: a common point of three patches on an edge of a patch)
    nearSolid("the same, its rows cubic splines that follow the circle (48 spans, double knots)", collarFile(circleRailSpline()), V, 2, 1e-5, collarAt, COLLAR_Z1,
              {{P3{0, 0, 1}, 1.28125, -1}, {P3{2, 1, 3}, 4.53125, -1}, {P3{1, 0, 0}, 0.25, -1}}, COLLAR_Z0, collarNormal); }
}
static void testEllRefused() {
  std::printf("[a border that is an ellipse, as a tangent edge: what is healed, what is refused]\n"); std::string why;
  auto healed = [&](const char* name, const std::string& text, double V, size_t tw) { const Read r = readText(text); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", name, r.why.c_str()); return; } std::printf("  %s: read (%zu tangent edges), volume off by %.2g\n", name, twins(r.T), vol(r.T) - V); CHECK(near(vol(r.T), V, 1e-5)); CHECK(twins(r.T) == tw); };
  // never a wrong solid: refused, or read with the edge as an ordinary one (the faces cross there) and then with the volume of that shape
  auto refusedOr = [&](const char* name, const std::string& text, double V, const char* say) { const Read r = readText(text);
    if (r.ok) { std::printf("  %s: READ with %zu tangent edges, volume %.12f (that shape: %.12f)\n", name, twins(r.T), vol(r.T), V); CHECK(V > 0 && near(vol(r.T), V, 1e-9)); }
    else { std::printf("  %s: %s\n", name, r.why.c_str()); CHECK(r.why.find("THROWN") == std::string::npos); if (say) CHECK(r.why.find(say) != std::string::npos); } };
  healed("ellipses, exact: the border off the wall by 1e-6", ellFilletFile(ellRailExact(), Move(), 1e-6), ellFilletVolume(), 2);
  healed("ellipses, exact: the border off the wall by -1e-6 (inside the wall)", ellFilletFile(ellRailExact(), Move(), -1e-6), ellFilletVolume(), 2);
  healed("ellipses, splines: the border off the wall by 1e-6", ellFilletFile(ellRailSpline(), Move(), 1e-6), ellFilletVolume(), 2);
  refusedOr("ellipses, exact: the border off the wall by 1e-3", ellFilletFile(ellRailExact(), Move(), 1e-3), -1, nullptr);
  refusedOr("ellipses, splines: the border off the wall by 1e-3", ellFilletFile(ellRailSpline(), Move(), 1e-3), -1, nullptr);
  // (2026-12-16: this border is no ellipse within a tenth of the tolerance - and it is a spline of the wall's plane that
  //  the file's surface touches the wall along. The reader of before refuses it as before; with rails (tb_tangent.hpp,
  //  "a rail") it is read as what the file says - the fillet along THAT spline, not along the ellipse: its volume
  //  24 - 1/6 int x^2 dz over the spline's own cubic pieces, by Gauss' rule here - no kernel.)
  { const bool was = ttNoRails(); ttNoRails() = true; refusedOr("ellipses, splines of 4 spans (off the ellipse by more than a tenth of the tolerance), the reader of before", ellFilletFile(ellRailSpline(4)), -1, "neither a line nor a circle"); ttNoRails() = was; }
  { const Rail2 R4 = ellRailSpline(4); double I = 0; const double gx[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640}, gw[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
    // (the rail's control points: its first point, two per span, its last point - double knots, evenly spaced: the joint of two spans is the middle of the two control points about it)
    for (int k = 0; k < 4; ++k) { std::array<double, 2> P[4]; P[1] = R4.p[(size_t)(2 * k + 1)]; P[2] = R4.p[(size_t)(2 * k + 2)];
      for (int c = 0; c < 2; ++c) { P[0][c] = k == 0 ? R4.p[0][c] : 0.5 * (R4.p[(size_t)(2 * k)][c] + P[1][c]); P[3][c] = k == 3 ? R4.p[9][c] : 0.5 * (P[2][c] + R4.p[(size_t)(2 * k + 3)][c]); }
      for (int g = 0; g < 5; ++g) { const double t = 0.5 + 0.5 * gx[g], b0 = (1 - t) * (1 - t) * (1 - t), b1 = 3 * t * (1 - t) * (1 - t), b2 = 3 * t * t * (1 - t), b3 = t * t * t;
        const double x = b0 * P[0][0] + b1 * P[1][0] + b2 * P[2][0] + b3 * P[3][0], dz = 3 * ((1 - t) * (1 - t) * (P[1][1] - P[0][1]) + 2 * t * (1 - t) * (P[2][1] - P[1][1]) + t * t * (P[3][1] - P[2][1]));
        I += 0.5 * gw[g] * x * x * dz; } }  // (x^2 z' is of degree 8 on a piece: five points are exact)
    CHECK(R4.p.size() == 10);
    const double V4 = 24 - I / 6; std::printf("  (the fillet along the spline of 4 spans: volume %.12f by Gauss' rule; along the ellipse %.12f)\n", V4, ellFilletVolume());
    refusedOr("ellipses, splines of 4 spans (off the ellipse by more than a tenth of the tolerance): a spline of the wall's plane, a rail", ellFilletFile(ellRailSpline(4)), V4, nullptr);
    const Read r4 = readText(ellFilletFile(ellRailSpline(4))); CHECK(r4.ok); if (r4.ok) CHECK(twins(r4.T) == 2); }
  refusedOr("ellipses, splines of 1 span (off the ellipse by more than the tolerance)", ellFilletFile(ellRailSpline(1)), -1, nullptr);
  { const double a = 0.1 * PI / 180; refusedOr("ellipses, exact: the surface leaves the wall y = 0 at 0.1 degrees (a crease, not a tangent edge)", ellFilletFile(ellRailExact(), Move(), 0, a), ellFilletVolume(2, a), nullptr); }
  { const double a = 2 * PI / 180; const Read r = readText(ellFilletFile(ellRailExact(), Move(), 0, a));
    CHECK(r.ok); if (r.ok) { std::printf("  ellipses, exact: the surface leaves the wall y = 0 at 2 degrees: read with %zu tangent edge(s), volume off by %.2g\n", twins(r.T), vol(r.T) - ellFilletVolume(2, a)); CHECK(twins(r.T) == 1); CHECK(near(vol(r.T), ellFilletVolume(2, a), 1e-9)); } else std::printf("  ellipses at 2 degrees: NOT READ: %s\n", r.why.c_str()); }
  healed("slanted flare, exact: the free-form surface's radii off by 2e-7", ellFlareFile(arcsRail({0, 90, 180, 270, 360}), Move(), 2e-7), ellFlareVolume(), 1);
  refusedOr("slanted flare, exact: the free-form surface's radii off by 1e-3", ellFlareFile(arcsRail({0, 90, 180, 270, 360}), Move(), 1e-3), -1, nullptr);
  { const double lean = 0.5 * std::tan(0.1 * PI / 180); refusedOr("slanted flare, exact: it leaves the cylinder at 0.1 degrees", ellFlareFile(arcsRail({0, 90, 180, 270, 360}), Move(), 0, lean), ellFlareVolume(lean), nullptr); }
  healed("slanted flare, exact: three arcs of a third of a turn", ellFlareFile(arcsRail({0, 120, 240, 360})), ellFlareVolume(), 1);
  refusedOr("slanted flare, exact: an arc of 170 degrees between two joints of the border (nearly half a turn in one span)", ellFlareFile(arcsRail({0, 170, 340, 360})), -1, "no short arc");
  { const Read r = readText(ellFlareFile(arcsRail({0, 90, 180, 270, 360}))); CHECK(r.ok);
    if (r.ok) { CHECK(refusedCut(r.T, v3(q(-3), q(0), q(4)), q(4), &why)); std::printf("  slanted flare: cut in the plane of the ellipse where it leaves the cylinder (-3 x + 4 z = 4): %s\n", why.c_str()); } }
  healed("collar, exact: the free-form surface's radii off by 2e-7", collarFile(arcsRail({0, 90, 180, 270, 360}), Move(), 2e-7), collarVolume(), 2);
  refusedOr("collar, exact: the free-form surface's radii off by 1e-3", collarFile(arcsRail({0, 90, 180, 270, 360}), Move(), 1e-3), -1, nullptr);
  { const Read r = readText(collarFile(arcsRail({0, 90, 180, 270, 360}))); CHECK(r.ok);
    if (r.ok) { CHECK(refusedCut(r.T, v3(q(-5), q(0), q(12)), q(12), &why)); std::printf("  collar: cut in the slanted plane it touches (-5 x + 12 z = 12): %s\n", why.c_str());
      CHECK(refusedCut(r.T, v3(q(-5), q(0), q(12)), q(18), &why)); std::printf("  collar: cut in the plane of the ellipse where it leaves the stem (-5 x + 12 z = 18): %s\n", why.c_str()); } }
  { const Read r = readText(ellFilletFile(ellRailExact())); CHECK(r.ok);
    if (r.ok) { const double v = vol(r.T);  // the plane x = 1 touches the ellipse of the wall y = 0 at its end (1, 0, 0): refused, or cut rightly
      try { const std::array<TbSolid, 2> p = tbCut(r.T, v3(q(1), q(0), q(0)), q(1)); std::printf("  ellipses: cut by x = 1, which touches a tangent edge at its end: cut, the two pieces together off by %.2g\n", vol(p[0]) + vol(p[1]) - v); CHECK(near(vol(p[0]) + vol(p[1]), v, 1e-9)); }
      catch (const BoolError& e) { std::printf("  ellipses: cut by x = 1, which touches a tangent edge at its end: %s\n", e.what()); CHECK(std::string(e.stage) == "unsupported"); } } }
}
static void testEllReferees() {
  std::printf("[a border that is an ellipse, as a tangent edge: placements, units, random planes against the slices]\n"); std::mt19937 rng(20261211);
  struct Fam { const char* name; int kind; std::function<Poly2(double)> at; double V, zmax, rel; size_t tw; P3 lo, hi; std::vector<int> moves; double zmin = 0; bool sheared = false; };
  const std::vector<Fam> fams{{"ellipses, exact", 0, ellFilletAt, ellFilletVolume(), 2, 1e-9, 2, P3{0, 0, 0}, P3{4, 3, 2}, {0, 1, 2, 3, 4}},
                              {"ellipses, splines", 1, ellFilletAt, ellFilletVolume(), 2, 1e-5, 2, P3{0, 0, 0}, P3{4, 3, 2}, {1, 4}},
                              {"slanted flare, exact", 2, ellFlareAt, ellFlareVolume(), 2.5, 1e-9, 1, P3{-1, -1, 0}, P3{1, 1, 2.5}, {0, 2, 3}},
                              {"slanted flare, splines", 3, ellFlareAt, ellFlareVolume(), 2.5, 1e-5, 1, P3{-1, -1, 0}, P3{1, 1, 2.5}, {3}},
                              {"collar, exact", 4, collarAt, collarVolume(), COLLAR_Z1, 1e-9, 2, P3{-2, -2, 0}, P3{2, 2, 2.5}, {0, 2, 3}, COLLAR_Z0, true},
                              {"collar, splines", 5, collarAt, collarVolume(), COLLAR_Z1, 1e-5, 2, P3{-2, -2, 0}, P3{2, 2, 2.5}, {1}, COLLAR_Z0, true}};
  std::uniform_int_distribution<int> comp(-8, 8); std::uniform_real_distribution<double> unit(0.2, 0.8);
  for (const Fam& f : fams) for (int mv : f.moves) {
    const double t0 = now(); const Move M = moveOf(mv);
    const std::string text = f.kind == 0 ? ellFilletFile(ellRailExact(), M) : f.kind == 1 ? ellFilletFile(ellRailSpline(), M) : f.kind == 2 ? ellFlareFile(arcsRail({0, 90, 180, 270, 360}), M) : f.kind == 3 ? ellFlareFile(circleRailSpline(), M) : f.kind == 4 ? collarFile(arcsRail({0, 90, 180, 270, 360}), M) : collarFile(circleRailSpline(), M);
    const Read r = readText(text); CHECK(r.ok); if (!r.ok) { std::printf("  %s, placement %d: NOT READ: %s\n", f.name, mv, r.why.c_str()); continue; }
    const double s3 = M.s * M.s * M.s, v = vol(r.T); CHECK(std::fabs(v - s3 * f.V) <= f.rel * s3 * f.V); CHECK(twins(r.T) == f.tw);
    int cut = 0, refusedN = 0; double worst = 0, worstSum = 0; std::map<std::string, int> whyN; const double relS = std::max(f.rel, 5e-6);
    for (int k = 0; k < 5; ++k) {
      P3 n{0, 0, 0}; while (lenP(n) == 0) n = P3{(double)comp(rng), (double)comp(rng), (double)comp(rng)};
      P3 x; for (int c = 0; c < 3; ++c) x[c] = f.lo[c] + (f.hi[c] - f.lo[c]) * unit(rng);
      const double d = std::round(dotP(n, M.at(x)) * 64 / M.s) / 64 * M.s + M.s / 128;
      std::array<TbSolid, 2> pc; try { pc = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); }
      catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); ++refusedN; ++whyN[std::string(e.what()).substr(0, 110)]; continue; }
      P3 n0; double d0; M.back(n, d, n0, d0); if (f.sheared) n0 = collarNormal(n0);
      const double a = vol(pc[0]), b = vol(pc[1]), ra = s3 * slicesBelow(f.at, f.zmin, f.zmax, n0, d0); ++cut; worstSum = std::max(worstSum, std::fabs(a + b - v) / v); worst = std::max(worst, std::fabs(a - ra) / (s3 * f.V));
      CHECK(near(a + b, v, 1e-9)); CHECK(std::fabs(a - ra) <= relS * s3 * f.V); if (!(std::fabs(a - ra) <= relS * s3 * f.V)) std::printf("    (%g %g %g) . x = %g: below %.9g, the slices say %.9g\n", n[0], n[1], n[2], d, a, ra);
    }
    std::printf("  %s, placement %d (scale %g): volume off by %.2g of it; %d cuts made, %d refused; worst sum %.2g, worst against the slices %.2g of the volume  (%.1f s)\n", f.name, mv, M.s, (v - s3 * f.V) / (s3 * f.V), cut, refusedN, worstSum, worst, now() - t0);
    for (const auto& kv : whyN) std::printf("    refused %d: %s\n", kv.second, kv.first.c_str());
    CHECK(cut >= 2);
  }
}

// ---- a pipe that runs on into a bend (a cylinder and a torus of the same tube, the axis of the cylinder a tangent of the
// circle of the torus: they touch along a circle AND cross in one more curve - tb.hpp, touchApart: the two edges of a
// cut face on them are told apart by the sides of the plane of that circle).
// The cylinder round the line (t, -3, 0), t in [-L, 0], then the torus round (0, 0, 0) (R = 3, tube 1) from the angle
// -90 degrees on by `turn` quarter turns. Volume: pi r^2 times the length of the middle line.
static std::string bendFile(double L, int turn) {
  Sf F; const P3 cs{-L, -3, 0}, c0{0, -3, 0}; const P3 ct = turn == 1 ? P3{3, 0, 0} : turn == 2 ? P3{0, 3, 0} : P3{-3, 0, 0};
  const P3 at = turn == 1 ? P3{0, 1, 0} : turn == 2 ? P3{-1, 0, 0} : P3{0, -1, 0}, xt{0, 0, 1};  // (the way the middle line runs at the end of the bend)
  auto ring = [&](const P3& o, const P3& z, const P3& x) { const int v = F.vertex(P3{o[0] + x[0], o[1] + x[1], o[2] + x[2]}); return F.edge(v, v, F.circle(o, z, x, 1)); };
  const int es = ring(cs, P3{1, 0, 0}, P3{0, 1, 0}), e0 = ring(c0, P3{1, 0, 0}, P3{0, 1, 0}), et = ring(ct, at, xt);
  std::vector<int> faces;
  faces.push_back(F.face(F.plane(cs, P3{-1, 0, 0}), true, {{{es, false}}}));
  faces.push_back(F.face(F.cylinder(cs, P3{1, 0, 0}, 1), true, {{{es, true}}, {{e0, false}}}));
  faces.push_back(F.face(F.torus(P3{0, 0, 0}, P3{0, 0, 1}, 3, 1), true, {{{e0, true}}, {{et, false}}}));
  faces.push_back(F.face(F.plane(ct, at), true, {{{et, true}}}));
  return F.solid(faces);
}
static double bendVolume(double L, int turn) { return PI * (L + 3 * turn * PI / 2); }
// The referee (not the kernel): the part of the pipe with n . x < d, by the discs across the middle line - of a disc the
// part on one side of a line is a segment of it (area and first moment in closed form); along the line Gauss's rule on
// many pieces. In the bend a piece of area at the distance rho from the axis sweeps rho d(phi). Good to about 1e-6.
static double bendBelow(double L, int turn, const P3& n, double d) {
  static const double gx[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640}, gw[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
  // of the unit disc round C spanned by e1, e2: the integral of (w0 + w1 u) over the part with n . x < d (u along e1)
  auto disc = [&](const P3& C, const P3& e1, const P3& e2, double w0, double w1) {
    const double a1 = n[0] * e1[0] + n[1] * e1[1] + n[2] * e1[2], a2 = n[0] * e2[0] + n[1] * e2[1] + n[2] * e2[2], g = std::hypot(a1, a2), c = d - (n[0] * C[0] + n[1] * C[1] + n[2] * C[2]);
    if (g < 1e-14) return c > 0 ? w0 * PI : 0.0;
    const double h = c / g; if (h >= 1) return w0 * PI; if (h <= -1) return 0.0;
    const double s = std::sqrt(1 - h * h), area = PI - std::acos(h) + h * s, mu = -(a1 / g) * (2.0 / 3) * s * s * s;  // (the first moment of the part kept, along e1)
    return w0 * area + w1 * mu; };
  double V = 0; const int N = 4000;
  for (int i = 0; i < N; ++i) for (int k = 0; k < 5; ++k) {
    const double t = -L + L * (i + 0.5 + 0.5 * gx[k]) / N; V += 0.5 * gw[k] * (L / N) * disc(P3{t, -3, 0}, P3{0, 1, 0}, P3{0, 0, 1}, 1, 0);
    const double span = turn * PI / 2, ph = -PI / 2 + span * (i + 0.5 + 0.5 * gx[k]) / N; V += 0.5 * gw[k] * (span / N) * disc(P3{3 * std::cos(ph), 3 * std::sin(ph), 0}, P3{std::cos(ph), std::sin(ph), 0}, P3{0, 0, 1}, 3, 1); }
  return V;
}
static void testBend() {
  std::printf("[a pipe that runs on into a bend: a cylinder and a torus that touch along a circle and cross in one more curve]\n");
  std::string why;
  // ---- known: the referee itself (the whole, and the half below z = 0); the cuts along the pipe - the cut face has an
  // edge on the cylinder and one on the torus that meet in a point of the circle and nowhere else
  for (int turn : {1, 2}) { const double L = 2, V = bendVolume(L, turn);
    CHECK(near(bendBelow(L, turn, P3{0, 0, 1}, 5), V, 1e-9)); CHECK(near(bendBelow(L, turn, P3{0, 0, 1}, 0), V / 2, 1e-9));
    handSolid(turn == 1 ? "pipe and a quarter bend" : "pipe and a half bend", bendFile(L, turn), V, 1,
              {{P3{0, 0, 1}, 0, V / 2}, {P3{0, 0, 1}, 0.375, -1}, {P3{1, 0, 0}, -1, PI}, {P3{1, 2, 0}, 3, -1}, {P3{0, 1, 4}, -3, -1}, {P3{1, -1, 2}, 2.5, -1}}); }
  // ---- the S-shaped pipe (two tori that touch along a circle and cross in one more curve): the cut along it
  { const Read r = readText(sBendFile()); CHECK(r.ok);
    if (r.ok) for (double z : {0.0, 0.375}) { try { const std::array<TbSolid, 2> p = tbCut(r.T, v3(q(0), q(0), q(1)), Q::fromDouble(z)); const double a = vol(p[0]), b = vol(p[1]);
        CHECK(near(a + b, sBendVolume(), 1e-9)); if (z == 0) CHECK(near(a, sBendVolume() / 2, 1e-9)); std::printf("  S-shaped pipe: cut along it (z = %g): %.12f + %.12f\n", z, a, b); }
      catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); std::printf("  S-shaped pipe: cut along it (z = %g): refused: %s\n", z, e.what()); } } }
  // ---- three quarter turns: the cut along the pipe has an edge on the torus that comes back through the plane of the
  // circle (at (0, 4, 0) and (0, 2, 0)) - the sides of that plane do not tell the edges apart; a plane across the pipe
  // (x = -1) cuts the far end of the bend too, on the same side of that plane - told apart by their boxes. Right or refused
  { const Read r = readText(bendFile(2, 3)); CHECK(r.ok); if (!r.ok) std::printf("  pipe and three quarter turns: NOT READ: %s\n", r.why.c_str());
    if (r.ok) { const double V = bendVolume(2, 3); CHECK(near(vol(r.T), V, 1e-9));
      struct { P3 n; double d; const char* name; } cuts[3] = {{P3{0, 0, 1}, 0, "along it (z = 0)"}, {P3{1, 0, 0}, -1, "across the pipe and the far end of the bend (x = -1)"}, {P3{1, 0, 0}, -1.5, "across the pipe and the far end of the bend (x = -3/2)"}};
      for (const auto& c : cuts) { const double ra = bendBelow(2, 3, c.n, c.d);
        try { const std::array<TbSolid, 2> p = tbCut(r.T, V3(Q::fromDouble(c.n[0]), Q::fromDouble(c.n[1]), Q::fromDouble(c.n[2])), Q::fromDouble(c.d)); const double a = vol(p[0]), b = vol(p[1]);
          CHECK(near(a + b, V, 1e-9)); CHECK(std::fabs(a - ra) <= 2e-6 * V); std::printf("  pipe and three quarter turns: cut %s: %.12f + %.12f (the referee: %.9f below)\n", c.name, a, b, ra); }
        catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); std::printf("  pipe and three quarter turns: cut %s: refused: %s\n", c.name, e.what()); } }
      // (2026-12-19) The cut x = -3/2 is refused for two edges of ONE face of the result that are not proved apart: an
      // edge of each of the two parts of that face. The cut gives every part a face of its own now; the question is
      // still asked of the two (tbPartsTogether: the faces that were one face are asked together), and the cut is
      // refused in the same words. Without that the check asks every part by itself, and the cut would pass - with
      // the right volumes here, and nothing proved of those two edges.
      { const V3 n(q(1), q(0), q(0)); const Q d = q(-3, 2); std::string why; try { (void)tbCut(r.T, n, d); } catch (const BoolError& e) { why = e.what(); }
        CHECK(why.find("that the two edges do not cross is not proved") != std::string::npos);
        const bool was = tbPartsTogether(); tbPartsTogether() = false; bool passed = false; double a = 0, b = 0;
        try { const std::array<TbSolid, 2> p = tbCut(r.T, n, d); a = vol(p[0]); b = vol(p[1]); passed = true; } catch (const BoolError&) {}
        tbPartsTogether() = was; CHECK(passed && near(a + b, V, 1e-9));
        std::printf("  ... the cut x = -3/2 with the parts of a face asked one by one: %s (asked together: %.60s)\n", passed ? "passes" : "refused", why.empty() ? "PASSES" : why.c_str()); } } }
  // ---- random planes, against the referee and the sum: cut right, or refused
  for (int turn : {1, 2}) { const double L = 2, V = bendVolume(L, turn), t0 = now(); const Read r = readText(bendFile(L, turn)); CHECK(r.ok); if (!r.ok) continue;
    std::mt19937 rng(20261209u + (unsigned)turn); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    int cut = 0, refusedN = 0, touching = 0; double worst = 0, worstSum = 0; std::map<std::string, int> whyN;
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      P3 n{(double)ri(-3, 3), (double)ri(-3, 3), (double)ri(-3, 3)}; if (it % 2 == 0) n = P3{(double)ri(-1, 1), (double)ri(-1, 1), (double)ri(2, 5)};  // (every other plane nearly along the pipe: it crosses the circle)
      if (n[0] == 0 && n[1] == 0 && n[2] == 0) n[2] = 1;
      const double ph = -PI / 2 + (turn * PI / 2) * ri(1, 7) / 8.0; const P3 at = ri(0, 2) == 0 ? P3{-L * ri(1, 7) / 8.0, -3, 0} : P3{3 * std::cos(ph), 3 * std::sin(ph), 0};
      const double d = std::round(64 * (n[0] * at[0] + n[1] * at[1] + n[2] * at[2] + ri(-3, 3) / 8.0)) / 64;
      try { const std::array<TbSolid, 2> p = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); const double a = vol(p[0]), b = vol(p[1]), ra = bendBelow(L, turn, n, d);
        ++cut; worstSum = std::max(worstSum, std::fabs(a + b - V)); worst = std::max(worst, std::fabs(a - ra) / V); CHECK(near(a + b, V, 1e-9)); CHECK(std::fabs(a - ra) <= 2e-6 * V);
        if (!(std::fabs(a - ra) <= 2e-6 * V)) std::printf("    (%g %g %g) . x = %g: below %.9g, the referee says %.9g\n", n[0], n[1], n[2], d, a, ra);
        if (ra > 1e-6 * V && ra < (1 - 1e-6) * V && std::fabs(n[0] * 0 + n[1] * -3 - d) < std::hypot(n[1], n[2])) ++touching; }  // (the plane crosses the circle where the two touch)
      catch (const BoolError& e) { ++refusedN; CHECK(std::string(e.stage) == "unsupported"); std::string w = e.what(); const size_t c1 = w.find("trimmed B-rep: "); if (c1 != std::string::npos) w = w.substr(c1 + 15); ++whyN[w.substr(0, 90)]; }
    }
    std::printf("  %s: %d random planes: %d cut (%d of them across the circle where the two touch; worst sum %.2g, worst against the referee %.2g of the volume), %d refused  (%.1f s)\n", turn == 1 ? "pipe and a quarter bend" : "pipe and a half bend", 2 * RANDOM_N, cut, touching, worstSum, worst, refusedN, now() - t0);
    for (const auto& kv : whyN) std::printf("    refused %d: %s\n", kv.second, kv.first.c_str());
    CHECK(cut >= RANDOM_N / 2); CHECK(touching >= 1);
  }
}

#include "tests_tb_tangent_corner.inc"
#include "tests_tb_tangent_mitre.inc"
#include "tests_tb_tangent_skew.inc"
#include "tests_tb_tangent_hint.inc"
#include "tests_tb_tangent_ring.inc"
#include "tests_tb_tangent_join.inc"

#include "tests_tb_tangent_turn.inc"
#include "tests_tb_tangent_cusp.inc"
#include "tests_tb_tangent_dimple.inc"
#include "tests_tb_tangent_sink.inc"
// ---------------------------------------------------------------- faces written the wrong way round (2026-12-13)
#include "tests_tb_flip.inc"
#include "tests_tb_tangent_rail.inc"
#include "tests_tb_tangent_touchcorner.inc"
// (2026-12-16) The same check on a solid that an operation has made: a ball on a slab less a box whose corner lies in
// the ball. The face of the sphere gets a corner that is not convex (between two planes of the box), so the plane of
// a side of the box runs on through the face beyond that corner and crosses the ring of the ball - at a point that
// the operation has left in the list of the vertices of its result, with no edge ending in it. Until 2026-12-16 the
// check took such a point for a vertex it had dealt with, and did not cut the curve of the sphere and the plane there:
// one piece of the curve inside the face on one side of the ring and outside on the other (on a real part, 00000401
// less a box, that came out as "inside" for a piece that ends where the face is not; docs/DECISIONS.md). Now the point
// is a point of the edge with its mark (tbCrossListed() counts them), and the check ends with a proof:
// with tbCrossScope() == 1 (refuse what is not proved; every solid of the operation is asked) the operations are
// solved, and difference + intersection = the solid. Random boxes: solved with that identity, or "not proved" -
// never "passes through", never the contradiction.
static void testBallLessBox() {
  std::printf("[the only face of a sphere on a solid made by an operation: the points of its list in which no edge ends]%c", 10); const double t0 = now();
  const int scope0 = tbCrossScope(); const FlipSolid s = flipDimple(3, 1, 1.5, 1.25, true); const Read r = readText(s.text); CHECK(r.ok); if (!r.ok) return;
  const double vA = tbVolume(r.T).mean(); std::mt19937 rng(20261218); int solved = 0, notProved = 0, other = 0, wrong = 0, n = 0; const long long listed0 = tbCrossListed();
  for (int it = 0; it < 1 + 2 * RANDOM_N; ++it) { auto u = [&] { return (double)(rng() % 100000) / 100000.0; };
    const double x0 = it == 0 ? 0.3 : -0.5 + u(), y0 = it == 0 ? 0.4 : -0.5 + u(), z0 = it == 0 ? 1.6 : 1.3 + 0.6 * u();
    const TbSolid B = tbBox(V3(Q::fromDouble(x0), Q::fromDouble(y0), Q::fromDouble(z0)), V3(Q(5), Q(5), Q(5)));
    for (int scope : {1, 3}) { tbCrossScope() = scope; ++n; double vD = 0, vI = 0; bool ok = true; std::string why; TbSolid RD, RI;
      try { RD = tbBoolean(r.T, B, Op::Difference); RI = tbBoolean(r.T, B, Op::Intersection); vD = tbVolume(RD).mean(); vI = RI.faces.empty() ? 0.0 : tbVolume(RI).mean(); } catch (const BoolError& e) { ok = false; why = e.what(); CHECK(std::string(e.stage) != "internal"); }
      if (ok) { ++solved; CHECK(std::fabs(vD + vI - vA) < 1e-9 * vA); CHECK(g_pts.ops(r.T, B, nullptr, &RI, &RD, "a ball on a slab and a box", 4, 8)); }
      else { const bool bad = why.find("passes through another face") != std::string::npos || why.find("found inside a face and ends at a side") != std::string::npos || scope == 3;
        if (bad) ++wrong; else if (why.find("is not proved") != std::string::npos) ++notProved; else ++other;
        std::printf("    box from (%.6g %.6g %.6g), tbCrossScope() %d: %s%c", x0, y0, z0, scope, why.substr(0, 220).c_str(), 10); }
      if (it == 0) CHECK(ok); } }
  tbCrossScope() = scope0; CHECK(wrong == 0); CHECK(tbCrossListed() > listed0);
  std::printf("  a ball on a slab less a box with its corner in the ball, %d boxes, each with tbCrossScope() 1 and 3: %d of %d solved with difference + intersection = the solid; not proved (with 1): %d; refused otherwise: %d; \"passes through\", the contradiction, or refused with 3: %d; points of the list put on the curve: %lld  (%.1f s)%c", 1 + 2 * RANDOM_N, solved, n, notProved, other, wrong, tbCrossListed() - listed0, now() - t0, 10);
}
// (2026-12-17) The tests that FAIL with crossPair's `known` as it was before 2026-12-16 (the test above passes with it:
// there the curve is cut in the same wrong way for both faces, and the two errors hide one another). Made with
// build/oldinc - this header with the one condition of `known` taken out again - and run: docs/DECISIONS.md.
//
// A pocket cut from below into the slab under the ball, with its ceiling below the top of the slab: the ring of the
// ball (the one edge of the only face of the sphere, closed) is not touched, but the planes of the walls of the pocket
// cross it - in points that the operation works out (an edge of the one solid, a surface of the other), finds outside
// the walls, and leaves in the list of the vertices of its result, where no edge ends in them. The curve of the sphere
// and the plane of a wall is a circle; the face of the sphere has it above the ring and not below. With the two
// crossings of the ring left out, the circle was ONE piece for the face, inside or outside as one point of it said.
//  (a) "inside": a correct solid refused. The thin slab (the sphere comes out below its bottom): the circle crosses the
//      bottom edge of the wall in two points that are in no list (three surfaces of the one solid) - cut there, and the
//      piece between them that goes over the top of the ball was "inside the wall" as its two ends say, and "inside the
//      face of the sphere" as a point of it said: "passes through another face", of a solid that is correct (the
//      difference and the intersection add up to the solid, and the intersection is a block with a volume known in
//      closed form). Asked with the default covers only where the wall comes close to the face of the sphere (a
//      ceiling 1/4096 under the top, a corner of the pocket 2e-4 inside the ring: the covers of two faces far from one
//      another are apart, and the pair is not asked); with the covers off (tbCrossCoverCap() 0) for any pocket.
//  (b) "outside": a solid that crosses itself read. The thick slab, and the only face of the sphere of the RESULT
//      turned by hand (its sign and the sides of its edges): by its edges it is now the part of the sphere below the
//      ring, which passes through the walls of the pocket - the point of the sphere below (1/4, 0) is a point of the
//      wall x = 1/4 strictly inside it. The curve is followed on the patches the face reaches, starts at a side of a
//      patch it does not reach - outside the face -, and without the cuts the whole of it was "outside": no pair found
//      anything, and the check PASSED that solid, with tbCrossScope() 1 too (which claims a proof).
// The referees: the closed formulas; the identity difference + intersection = the solid; for the turned solids the
// height of the sphere over the corner of the pocket nearest to the axis against the ceiling (the pocket and the ball
// have a common point or not: plain arithmetic), and - another proof by other means - coverWitness: one point where
// the two surfaces cross and that lies inside both faces (docs/DESIGN.md, "突き抜ける 1 点"), asked here directly.
static TbSolid turnOnlyFace(const TbSolid& T) {  // the only face of a surface of several patches (the sphere), its sense turned
  TbSolid X = T; std::map<int, int> n; for (const TbFace& f : X.faces) ++n[f.surf];
  for (TbFace& f : X.faces) if (X.surfaces[(size_t)f.surf].size() > 1 && n[f.surf] == 1) { f.sign = -f.sign; for (TbUse& u : f.uses) u.side = -u.side; }
  return X;
}
static size_t listedNoEnd(const TbSolid& T) { std::set<int> ends; for (const TbEdge& e : T.edges) if (!e.closed) { ends.insert(e.v0); ends.insert(e.v1); } return T.vertices.size() - ends.size(); }  // (the points of the list in which no edge ends)
// 1: a point is proved at which the only face of the sphere passes through another face; 0: none found; -1: no cover
static int witnessOf(const TbSolid& T) {
  using namespace tb_detail; Ctx C(T); TubeCache tubes; const SsiOptions opt; std::map<int, int> n; for (const TbFace& f : T.faces) ++n[f.surf];
  const TbFace* F = nullptr; for (const TbFace& f : T.faces) if (T.surfaces[(size_t)f.surf].size() > 1 && n[f.surf] == 1) F = &f; if (!F) return -1;
  try { FaceCover cF = faceCover(C, *F, 32, tubes, opt); if (!cF.ok) return -1;
    for (const TbFace& g : T.faces) { if (&g == F) continue; FaceCover cG = faceCover(C, g, 32, tubes, opt); if (cG.ok && coverWitness(C, cF, cG, 200)) return 1; } }
  catch (const BoolError& e) { if (std::string(e.stage) == "internal") throw; return -1; } catch (const std::runtime_error&) { return -1; }
  return 0;
}
static std::string checkedWith(const TbSolid& T, int scope) { const int s0 = tbCrossScope(); tbCrossScope() = scope; std::string why; try { tbCheck(T); } catch (const BoolError& e) { why = std::string(e.stage) == "internal" ? std::string("INTERNAL: ") + e.what() : e.what(); } tbCrossScope() = s0; return why; }
static void testListedCuts() {
  std::printf("[the only face of a sphere on a solid made by an operation: the curve is cut where it crosses an edge in a point of the list in which no edge ends]%c", 10); const double t0 = now();
  const int scope0 = tbCrossScope(), cap0 = tbCrossCoverCap(); const char* const through = "passes through another face";
  auto box = [](double x0, double y0, double z0, double x1, double y1, double z1) { return tbBox(V3(Q::fromDouble(x0), Q::fromDouble(y0), Q::fromDouble(z0)), V3(Q::fromDouble(x1), Q::fromDouble(y1), Q::fromDouble(z1))); };
  // ---- (a) a correct solid, refused before
  { const FlipSolid s = flipDimple(3, 0.5, 0.75, 1.25, true); const Read r = readText(s.text); CHECK(r.ok);
    if (r.ok) { const double vA = tbVolume(r.T).mean();
      struct Pocket { const char* name; double x1, y0, y1, zh; int cap; };
      for (const Pocket& pk : {Pocket{"close to the face (a ceiling 1/4096 under the top, a corner 2e-4 inside the ring), the default covers", 3227.0 / 4096, -1.5, -0.9375, 0.5 - 1.0 / 4096, cap0},
                                Pocket{"far from the face, no covers", 0.5, -1.5, -0.9375, 0.375, 0}}) {
        tbCrossCoverCap() = pk.cap; const TbSolid B = box(-pk.x1, pk.y0, -3, pk.x1, pk.y1, pk.zh); const double vBlock = 2 * pk.x1 * (pk.y1 - pk.y0) * pk.zh;  // (the pocket in the slab: a block)
        for (int scope : {3, 1}) { tbCrossScope() = scope; const long long listed0 = tbCrossListed(); bool ok = true; std::string why; double vD = 0, vI = 0; size_t left = 0;
          try { const TbSolid D = tbBoolean(r.T, B, Op::Difference); vD = tbVolume(D).mean(); left = listedNoEnd(D); vI = tbVolume(tbBoolean(r.T, B, Op::Intersection)).mean();
            if (scope == 3) { CHECK(checkedWith(D, 3).empty()); CHECK(checkedWith(D, 1).empty()); CHECK(witnessOf(D) == 0); } }
          catch (const BoolError& e) { ok = false; why = e.what(); CHECK(std::string(e.stage) != "internal"); }
          CHECK(ok); if (ok) { CHECK(near(vI, vBlock)); CHECK(std::fabs(vD + vI - vA) < 1e-9 * vA); CHECK(left > 0); CHECK(tbCrossListed() > listed0); }
          std::printf("  (a) the ball on a thin slab less a pocket from below, %s, tbCrossScope() %d: %s; the pocket in the slab %.12g, expected %.12g; difference + intersection - solid %.3g; points of the list in which no edge ends %zu, put on a curve %lld%c",
                      pk.name, scope, ok ? "solved" : ("REFUSED: " + why.substr(0, 200)).c_str(), vI, vBlock, vD + vI - vA, left, tbCrossListed() - listed0, 10); } }
      tbCrossCoverCap() = cap0; } }
  // ---- (b) a solid that crosses itself, read before
  { const double H = 1, zc = 1.5, R = 1.25; const FlipSolid s = flipDimple(3, H, zc, R, true); const Read r = readText(s.text); CHECK(r.ok);
    if (r.ok) { const double vA = tbVolume(r.T).mean(); tbCrossScope() = 3;
      // the pocket [x0, x1] x [y0, y1] x [-3, zh], zh < H. The ball and the pocket have a common point exactly when the
      // sphere is lower than the ceiling over the point of the pocket nearest to the axis (the solid with the face
      // turned is then no solid: the part of the sphere below the ring passes through a wall or the ceiling); else the
      // turned solid is the slab with a dimple and a pocket, a correct solid.
      auto lowest = [&](double x0, double y0, double x1, double y1) { const double dx = x0 > 0 ? x0 : (x1 < 0 ? -x1 : 0), dy = y0 > 0 ? y0 : (y1 < 0 ? -y1 : 0), d2 = dx * dx + dy * dy; return d2 < R * R ? zc - std::sqrt(R * R - d2) : 1e9; };
      int crossing = 0, crossingProved = 0, crossingRefused1 = 0, crossingWitness = 0, clear = 0, clearRead = 0, solved = 0, refusedOps = 0, wrong = 0;
      auto one = [&](const char* name, double x0, double y0, double x1, double y1, double zh, bool say) {
        const double low = lowest(x0, y0, x1, y1); const int kind = low < zh - 0.02 ? 1 : (low > zh + 0.02 ? 0 : -1);  // 1: the turned solid crosses itself, 0: it does not, -1: too close to say in doubles
        TbSolid D; double vD = 0, vI = 0;
        try { const TbSolid B = box(x0, y0, -3, x1, y1, zh); D = tbBoolean(r.T, B, Op::Difference); vD = tbVolume(D).mean(); vI = tbVolume(tbBoolean(r.T, B, Op::Intersection)).mean(); }
        catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); const std::string why = e.what(); if (why.find(through) != std::string::npos) ++wrong; if (say || why.find(through) != std::string::npos) std::printf("    %s: the operation %s: %s%c", name, why.find(through) != std::string::npos ? "REFUSED" : "refused", why.substr(0, 200).c_str(), 10); ++refusedOps; return; }
        ++solved; CHECK(near(vI, (x1 - x0) * (y1 - y0) * zh)); CHECK(std::fabs(vD + vI - vA) < 1e-9 * vA);
        { const std::string w1 = checkedWith(D, 1); if (w1.find(through) != std::string::npos || w1.find("INTERNAL") == 0) { ++wrong; std::printf("    %s: the result REFUSED: %s%c", name, w1.substr(0, 200).c_str(), 10); } }
        const TbSolid X = turnOnlyFace(D); const std::string w3 = checkedWith(X, 3), w1 = checkedWith(X, 1); const int wit = witnessOf(X);
        CHECK(w3.find("INTERNAL") != 0 && w1.find("INTERNAL") != 0);
        if (kind == 1) { ++crossing; if (w3.find(through) != std::string::npos) ++crossingProved; if (!w1.empty()) ++crossingRefused1; if (wit == 1) ++crossingWitness; CHECK(!w1.empty()); if (wit == 1) CHECK(!w3.empty()); }
        if (kind == 0) { ++clear; if (w3.empty()) ++clearRead; CHECK(w3.empty()); CHECK(wit != 1); CHECK(w1.find(through) == std::string::npos); }
        if (say) std::printf("  (b) %s: the sphere over the pocket comes down to %.6g, the ceiling is at %.6g; points of the list in which no edge ends %zu; the face turned: with tbCrossScope() 3 %s, with 1 %s; a point where it passes through a face %s%c", name, low, zh, listedNoEnd(D),
                             w3.empty() ? "READ" : (w3.find(through) != std::string::npos ? "refused (passes through another face)" : "refused otherwise"), w1.empty() ? "READ" : "refused", wit == 1 ? "proved" : (wit == 0 ? "not found" : "not asked"), 10);
      };
      // known: the pocket [1/4, 3/4] x [-1/4, 1/4] under the ceiling 5/8. The sphere at (1/4, 0): z = zc - sqrt(R^2 - 1/16), a point of the wall x = 1/4 inside it.
      { const double zp = zc - std::sqrt(R * R - 1.0 / 16); CHECK(zp > 0 && zp < 0.625 && zp < H); const int c0 = crossingProved, w0 = crossingWitness;
        one("the pocket [1/4, 3/4] x [-1/4, 1/4], ceiling 5/8", 0.25, -0.25, 0.75, 0.25, 0.625, true); CHECK(crossingProved == c0 + 1); CHECK(crossingWitness == w0 + 1); }
      // the same pocket with its ceiling below the sphere: the turned solid is the slab with a dimple, and is read
      { const int c0 = clearRead; one("the same pocket, ceiling 3/16", 0.25, -0.25, 0.75, 0.25, 0.1875, true); CHECK(clearRead == c0 + 1); }
      // degenerate: a wall in the plane through the axis of the ball (its circle is a great circle through the poles)
      { const int c0 = crossingProved; one("a wall through the axis: [0, 1/2] x [-1/4, 1/4], ceiling 5/8", 0, -0.25, 0.5, 0.25, 0.625, true); CHECK(crossingProved == c0 + 1); }
      // degenerate: two walls whose planes meet the ring in ONE point - the upright edge of the pocket ends under the
      // point (3/5, 4/5, 1) of the ring of radius 1 (the ball round (0, 0, 7/4)); solved or refused, never wrong
      { const FlipSolid s2 = flipDimple(3, 1, 1.75, 1.25, true); const Read r2 = readText(s2.text); CHECK(r2.ok);
        if (r2.ok) for (int sg : {1, -1}) { std::string how = "solved"; const double v2 = tbVolume(r2.T).mean();
          try { const V3 lo = sg > 0 ? V3(Q(3, 5), Q(4, 5), Q(-3)) : V3(Q(-3, 2), Q(-3, 2), Q(-3)), hi = sg > 0 ? V3(Q(3, 2), Q(3, 2), Q(3, 4)) : V3(Q(-3, 5), Q(-4, 5), Q(3, 4)); const TbSolid B = tbBox(lo, hi);
            const TbSolid D = tbBoolean(r2.T, B, Op::Difference); const double vD = tbVolume(D).mean(), vI = tbVolume(tbBoolean(r2.T, B, Op::Intersection)).mean();
            CHECK(near(vI, 0.9 * 0.7 * 0.75)); CHECK(std::fabs(vD + vI - v2) < 1e-9 * v2); const std::string w1 = checkedWith(D, 1); CHECK(w1.find(through) == std::string::npos && w1.find("INTERNAL") != 0);
            const std::string x3 = checkedWith(turnOnlyFace(D), 3); CHECK(x3.empty());  // (the pocket lies outside the ring: the turned solid is the slab with a dimple and a pocket)
            how += w1.empty() ? ", proved with tbCrossScope() 1" : ", not proved with tbCrossScope() 1"; how += x3.empty() ? "; the face turned: read (a correct solid)" : "; the face turned: REFUSED"; }
          catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); how = std::string("refused: ") + std::string(e.what()).substr(0, 160); CHECK(how.find(through) == std::string::npos); }
          std::printf("  (b) degenerate: the planes of two walls through one point of the ring (%s): %s%c", sg > 0 ? "3/5, 4/5" : "-3/5, -4/5", how.c_str(), 10); } }
      // random pockets
      std::mt19937 rng(20261217); auto u = [&](double a, double b) { return a + (b - a) * (double)(rng() % 4096) / 4096.0; };
      for (int it = 0; it < 4 * RANDOM_N; ++it) { const double cx = u(-1, 1), cy = u(-1, 1), hx = u(0.125, 0.375), hy = u(0.125, 0.375), zh = u(0.125, 0.875);
        one("a random pocket", cx - hx, cy - hy, cx + hx, cy + hy, zh, false); }
      CHECK(wrong == 0); CHECK(crossing > 0 && clear > 0); CHECK(crossingRefused1 == crossing); CHECK(clearRead == clear);
      std::printf("  (b) the ball on a slab less a pocket from below, 3 pockets by hand and %d at random: %d solved (the intersection is the block, difference + intersection = the solid), %d refused; a correct solid refused as passing through: %d. The face of the sphere turned: %d cross themselves - with tbCrossScope() 3 %d proved to pass through, with 1 %d refused, a point proved by coverWitness for %d; %d do not - %d read%c",
                  4 * RANDOM_N, solved, refusedOps, wrong, crossing, crossingProved, crossingRefused1, crossingWitness, clear, clearRead, 10); } }
  tbCrossScope() = scope0; tbCrossCoverCap() = cap0;
  std::printf("  (%.1f s)%c", now() - t0, 10);
}
static void testFlip() {
  testBallLessBox(); testListedCuts();
  flipTests([](const std::string& text, TbSolid& T, std::string& why) { const Read r = readText(text); if (r.why.find("THROWN (internal") == 0) throw BoolError("internal", r.why); T = r.T; why = r.why; return r.ok; }, "ttSolidOfBrep", 0, RANDOM_N);
}

int main(int argc, char** argv) {
  const std::string only = argc > 1 ? argv[1] : "";  // ("hand": the files written by hand only; "free": the borders of free-form surfaces only; "ell": the borders that are ellipses only)
  if (only == "ring") { try { testRing(); testBallCone(); testAnyGate(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s%c", e.what(), 10); } std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "join") { testJoin(); std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "touchcorner") { testTouchCorner(); std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "rail") { testRail(); std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "mitre") { testMitre(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (only == "turn") { testTurnOrderRead(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (only == "bend") { testBend(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (only == "skew") { testSkew(); std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "hint") { testHint(); std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "cusp") { try { testCuspFiles(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s%c", e.what(), 10); } std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "dimple") { try { testDimple(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s%c", e.what(), 10); } std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "sink") { try { testSink(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s%c", e.what(), 10); } std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "flip") { try { testFlip(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s%c", e.what(), 10); } std::printf("%c%d checks, %d failed%c", 10, g_checks, g_fail, 10); return g_fail ? 1 : 0; }
  if (only == "corner") { testCorner(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  try { testEllKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testEllRefused(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testEllReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  if (only == "ell") { std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  try { testFreeKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testFreeRefused(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testFreeReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testFreeFlange(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  if (only == "free") { std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  testCorner();
  testMitre();
  testSkew();
  testHint();
  testJoin();
  testRail();
  testTouchCorner();
  try { testRing(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testBallCone(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testAnyGate(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testHandKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testHandRefused(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testHandReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testBend(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTurnOrderRead(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testCuspFiles(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s%c", e.what(), 10); }
  try { testDimple(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s%c", e.what(), 10); }
  try { testSink(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s%c", e.what(), 10); }
  try { testFlip(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s%c", e.what(), 10); }
  if (only == "hand") { std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  try { testKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testRefused(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  g_pts.end(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
