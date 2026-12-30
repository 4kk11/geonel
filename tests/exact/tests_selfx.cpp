// tests_selfx.cpp — faces of one solid that cross each other. A boundary that crosses itself is no solid; the Boolean
// never looks at two faces of one operand, so every entry that puts faces together without a Boolean (the offset, the
// sewing of sheets, the reader of files) has to ask selfIntersection (generic.hpp) - or it gives back a broken solid
// (docs/DECISIONS.md, 2026-12-08, the faces that cross).
//   known answers   offsets that keep clear (the volume by formula) and offsets that run into each other (refused);
//                   sheets that close up apart, and sheets that pass through each other (refused)
//   degenerate      faces that touch in a point or along a line: bosses that just touch after the offset, a ball on a box
//   referee         the predicate itself, against the Boolean: the faces of two solids heaped together cross (or one
//                   solid lies in the other) exactly when the intersection of the two has a volume; and what the Boolean
//                   makes of them is never found to cross. A family of random positions.
#include "geonel/exact/step_trimmed.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace geonel::exact;
static int g_checks = 0, g_fail = 0;
#define CHECK(c) do { ++g_checks; if (!(c)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #c); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
static const V3 O3(q(0), q(0), q(0)), EX(q(1), q(0), q(0)), EY(q(0), q(1), q(0)), EZ(q(0), q(0), q(1));
static MixedSolid boxM(Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); }
static MixedSolid cylZ(Q x, Q y, Q r, Q z0, Q z1) { return toMixed(CylinderSolid{Cylinder{V3(x, y, q(0)), EZ, r * r}, z0, z1}); }
static MixedSolid ballM(V3 c, Q r) { return toMixed(BallSolid{Sphere{c, r * r}}); }
static bool near(double a, double b, double tol) { return std::fabs(a - b) <= tol * (1 + std::fabs(b)); }
static double seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static MixedSolid allFaces(const MixedSolid& m) { std::vector<int> a; for (size_t i = 0; i < m.faces.size(); ++i) a.push_back((int)i); return sheetOfFaces(m, a); }
// the faces of several solids in one set of tables, as they are: nothing cut, nothing checked
static MixedSolid heap(const std::vector<MixedSolid>& v) { std::vector<MixedSolid> sh; for (const MixedSolid& m : v) sh.push_back(allFaces(m)); return detail::sewnFaces(sh); }
static SelfCheck::Verdict verdict(const MixedSolid& m) { return selfIntersection(m).verdict; }
static bool crosses(const MixedSolid& m) { const SelfCheck::Verdict v = verdict(m); return v == SelfCheck::Crossing || v == SelfCheck::Overlap; }
template <class F> static std::string stageOf(F f) { try { f(); } catch (const BoolError& e) { return e.stage; } return "(not refused)"; }

// a plate of 8 x 4 x 1 with two bosses of radius 1 and height 2, their walls `gap` apart
static MixedSolid twoBosses(const Q& gap) {
  const Q x1 = q(4) - q(1) - gap * q(1, 2), x2 = q(4) + q(1) + gap * q(1, 2);
  return boolean(boolean(boxM(q(0), q(0), q(0), q(8), q(4), q(1)), cylZ(x1, q(2), q(1), q(1, 2), q(3)), Op::Union), cylZ(x2, q(2), q(1), q(1, 2), q(3)), Op::Union);
}
static double twoBossesOffsetVolume(double d) { return (8 + 2 * d) * (4 + 2 * d) * (1 + 2 * d) + 2 * PI * (1 + d) * (1 + d) * 2; }  // (while the bosses keep clear)
// a plate of 8 x 4 x 1 with two holes of radius 1, their walls `gap` apart
static MixedSolid twoHoles(const Q& gap) {
  const Q x1 = q(4) - q(1) - gap * q(1, 2), x2 = q(4) + q(1) + gap * q(1, 2);
  return boolean(boolean(boxM(q(0), q(0), q(0), q(8), q(4), q(1)), cylZ(x1, q(2), q(1), q(-1), q(3)), Op::Difference), cylZ(x2, q(2), q(1), q(-1), q(3)), Op::Difference);
}
// The solid with its surfaces moved by d, as a file would give it (what offsetSolid hands to healBrep) - without any
// of offsetSolid's checks. With bosses nearer than 2 d: a B-rep whose faces pass through each other.
static LooseBrep movedBrep(const MixedSolid& m, double d) {
  LooseBrep L = readStep(writeStep(m)).at(0); std::vector<int> sense(L.surfs.size(), 0);
  for (const LooseBFace& f : L.faces) sense[f.surf] = f.same ? 1 : -1;
  for (size_t i = 0; i < L.surfs.size(); ++i) {
    LooseSurface& S = L.surfs[i]; const double sd = d * sense[i];
    if (S.kind == 0) { const double l = std::sqrt(S.a[0] * S.a[0] + S.a[1] * S.a[1] + S.a[2] * S.a[2]); for (int k = 0; k < 3; ++k) S.o[k] += S.a[k] / l * sd; }
    else if (S.kind == 1 || S.kind == 2) S.r += sd;
  }
  return L;
}

static void testPredicate() {
  std::printf("[the predicate: known answers]\n");
  const MixedSolid box = boxM(q(0), q(0), q(0), q(2), q(2), q(2));
  // solids as they are made, and what the Boolean makes of them: clean
  CHECK(verdict(MixedSolid()) == SelfCheck::Clean);
  CHECK(verdict(box) == SelfCheck::Clean && verdict(cylZ(q(0), q(0), q(1), q(0), q(2))) == SelfCheck::Clean && verdict(ballM(O3, q(1))) == SelfCheck::Clean);
  CHECK(verdict(toMixed(TorusSolid{Torus{O3, EZ, q(3), q(1)}})) == SelfCheck::Clean && verdict(toMixed(ConeSolid{Cone{O3, EZ, q(1, 4)}, q(1), q(3)})) == SelfCheck::Clean);
  CHECK(verdict(toMixed(CylinderSolid{Cylinder{O3, V3(q(1), q(1), q(0)), q(2)}, q(0), q(1)})) == SelfCheck::Clean);  // (an axis without rational length)
  CHECK(verdict(boolean(box, ballM(V3(q(1), q(1), q(1)), q(1, 2)), Op::Difference)) == SelfCheck::Clean);            // a cavity: a shell inside a shell, the right way round
  CHECK(verdict(boolean(box, cylZ(q(1), q(1), q(1, 2), q(-1), q(3)), Op::Difference)) == SelfCheck::Clean);
  CHECK(verdict(boolean(box, ballM(V3(q(2), q(2), q(2)), q(1)), Op::Union)) == SelfCheck::Clean);
  CHECK(verdict(boolean(box, ballM(O3, q(7, 4)), Op::Difference)) == SelfCheck::Clean);
  CHECK(verdict(boolean(boxM(q(-1), q(-5), q(-1, 2), q(1), q(5), q(1, 2)), toMixed(TorusSolid{Torus{O3, EZ, q(3), q(1)}}), Op::Union)) == SelfCheck::Clean);  // faces cut out of a torus
  CHECK(verdict(filletRim(cylZ(q(0), q(0), q(3), q(0), q(5)), 0, q(1))) == SelfCheck::Clean && verdict(filletEdge(box, 0, 1, q(1, 2))) == SelfCheck::Clean);  // faces that meet smoothly
  CHECK(verdict(twoBosses(q(1, 4))) == SelfCheck::Clean && verdict(twoHoles(q(1, 4))) == SelfCheck::Clean);
  // heaps: the faces of two solids, nothing cut
  CHECK(verdict(heap({box, boxM(q(5), q(1), q(1), q(7), q(3), q(3))})) == SelfCheck::Clean);                    // apart
  CHECK(verdict(heap({box, boxM(q(1), q(1), q(1), q(3), q(3), q(3))})) == SelfCheck::Crossing);                 // through each other
  CHECK(verdict(heap({box, ballM(V3(q(2), q(1), q(1)), q(1, 2))})) == SelfCheck::Crossing);                     // a ball that sticks out of a face
  CHECK(verdict(heap({box, cylZ(q(1), q(1), q(1, 2), q(-1), q(3))})) == SelfCheck::Crossing);                   // a bar through the box
  CHECK(verdict(heap({box, toMixed(TorusSolid{Torus{V3(q(1), q(1), q(1)), EZ, q(3, 2), q(1, 4)}})})) == SelfCheck::Crossing);  // a ring through four faces
  CHECK(verdict(heap({box, ballM(V3(q(1), q(1), q(1)), q(1, 2))})) == SelfCheck::Crossing);                     // a ball inside, the same way round: twice inside
  // three shells: apart; the third through the second
  CHECK(verdict(heap({box, boxM(q(5), q(0), q(0), q(7), q(2), q(2)), ballM(V3(q(10), q(1), q(1)), q(1))})) == SelfCheck::Clean);
  CHECK(verdict(heap({box, boxM(q(5), q(0), q(0), q(7), q(2), q(2)), ballM(V3(q(7), q(1), q(1)), q(1, 2))})) == SelfCheck::Crossing);
  // a shell that is inside out (the wall of a cavity, without the solid around it); the outside alone is a solid;
  // a solid inside the cavity of another is one
  { const MixedSolid d = boolean(box, ballM(V3(q(1), q(1), q(1)), q(1, 2)), Op::Difference);
    std::vector<int> wall, outside; for (size_t i = 0; i < d.faces.size(); ++i) (d.faces[i].planar ? outside : wall).push_back((int)i);
    CHECK(wall.size() == 1 && verdict(sheetOfFaces(d, wall)) == SelfCheck::Crossing && verdict(sheetOfFaces(d, outside)) == SelfCheck::Clean);
    CHECK(verdict(heap({d, ballM(V3(q(1), q(1), q(1)), q(1, 4))})) == SelfCheck::Clean); }
  CHECK(verdict(heap({boxM(q(-1), q(-1), q(-1), q(3), q(3), q(3)), box})) == SelfCheck::Crossing);              // a box inside a box
  CHECK(verdict(heap({box, boxM(q(2), q(1), q(1), q(4), q(3), q(3))})) == SelfCheck::Overlap);                  // face on face, over a part
  // the heap of a solid and its cavity turned the right way is the difference: clean
  { const MixedSolid d = boolean(boxM(q(-1), q(-1), q(-1), q(3), q(3), q(3)), box, Op::Difference); CHECK(analyze(d).S == 2 && verdict(d) == SelfCheck::Clean); }
  // not decided: an open boundary
  { MixedSolid open = box; open.faces.pop_back(); CHECK(verdict(open) == SelfCheck::Unknown); }
}

static void testDegenerate() {
  std::printf("[faces that touch without crossing]\n");
  const MixedSolid box = boxM(q(0), q(0), q(0), q(2), q(2), q(2));
  CHECK(verdict(heap({box, ballM(V3(q(3), q(1), q(1)), q(1))})) == SelfCheck::Clean);                    // a ball on a face: one point
  CHECK(verdict(heap({box, cylZ(q(3), q(1), q(1), q(0), q(2))})) == SelfCheck::Clean);                   // a cylinder against a face: a line
  CHECK(verdict(heap({cylZ(q(0), q(0), q(1), q(0), q(2)), cylZ(q(2), q(0), q(1), q(0), q(2))})) == SelfCheck::Clean);  // two cylinders along a line (their caps meet in a point)
  CHECK(verdict(heap({ballM(O3, q(1)), ballM(V3(q(2), q(0), q(0)), q(1))})) == SelfCheck::Clean);        // two balls
  CHECK(verdict(heap({box, boxM(q(2), q(2), q(2), q(3), q(3), q(3))})) == SelfCheck::Clean);             // two boxes corner to corner
  CHECK(crosses(heap({ballM(O3, q(2)), ballM(V3(q(1), q(0), q(0)), q(1))})));                            // a ball inside a ball, touching it from inside: twice inside
  // what the Boolean itself makes of solids that touch
  { const MixedSolid u = boolean(boolean(boxM(q(0), q(0), q(0), q(8), q(4), q(1)), cylZ(q(3), q(2), q(1), q(1, 2), q(3)), Op::Union), cylZ(q(5), q(2), q(1), q(1, 2), q(3)), Op::Union);
    CHECK(verdict(u) == SelfCheck::Clean && near(volume(u), 32 + 4 * PI, 1e-9)); }
  // ... and the offset that makes two bosses just touch gives that solid: nothing is counted twice
  { const MixedSolid r = offsetSolid(twoBosses(q(1, 4)), q(1, 8)); const MTopo t = analyze(r);
    std::printf("  bosses 1/4 apart, out by 1/8 (they touch): volume %.9f, expected %.9f, %zu faces\n", volume(r), twoBossesOffsetVolume(0.125), t.F);
    CHECK(near(volume(r), twoBossesOffsetVolume(0.125), 1e-7) && t.closed && t.F == 10 && verdict(r) == SelfCheck::Clean); }
  // holes that just touch after the offset inwards
  { const MixedSolid r = offsetSolid(twoHoles(q(1, 4)), q(-1, 8));
    const double want = (8 - 0.25) * (4 - 0.25) * (1 - 0.25) - 2 * PI * 1.125 * 1.125 * 0.75;
    std::printf("  holes 1/4 apart, in by 1/8 (they touch): volume %.9f, expected %.9f\n", volume(r), want);
    CHECK(near(volume(r), want, 1e-7) && verdict(r) == SelfCheck::Clean); }
  // sheets that touch in a point are sewn; sheets that lie on each other are not
  { const MixedSolid s = sewSheets({allFaces(box), allFaces(ballM(V3(q(3), q(1), q(1)), q(1)))}); CHECK(near(volume(s), 8 + 4 * PI / 3, 1e-9) && analyze(s).S == 2); }
  CHECK(stageOf([&] { sewSheets({allFaces(box), allFaces(boxM(q(2), q(1), q(1), q(4), q(3), q(3)))}); }) == "sew");
}

static void testOffset() {
  std::printf("[offsets whose faces run into each other]\n");
  const MixedSolid m = twoBosses(q(1, 4));
  // clear of each other: the volume by formula, as before
  for (const Q& d : {q(1, 16), q(1, 10), q(3, 25)}) {
    const MixedSolid r = offsetSolid(m, d);
    std::printf("  bosses 1/4 apart, out by %s: volume %.9f, expected %.9f\n", d.str().c_str(), volume(r), twoBossesOffsetVolume(d.toDouble()));
    CHECK(near(volume(r), twoBossesOffsetVolume(d.toDouble()), 1e-7) && analyze(r).closed && verdict(r) == SelfCheck::Clean);
  }
  // nearer than twice the distance: the cylinders pass through each other. Refused (until 2026-12-08: a solid of
  // volume 77.00995 came back, the lens between the bosses counted twice; the bosses run together have 76.6429)
  for (const Q& d : {q(13, 100), q(1, 4), q(1, 2)}) CHECK(stageOf([&] { offsetSolid(m, d); }) == "offset");
  // the same inwards: two holes
  { const MixedSolid h = twoHoles(q(1, 4));
    const MixedSolid r = offsetSolid(h, q(-1, 16)); const double d = 1.0 / 16;
    CHECK(near(volume(r), (8 - 2 * d) * (4 - 2 * d) * (1 - 2 * d) - 2 * PI * (1 + d) * (1 + d) * (1 - 2 * d), 1e-7) && verdict(r) == SelfCheck::Clean);
    CHECK(stageOf([&] { offsetSolid(h, q(-1, 4)); }) == "offset");
    CHECK(stageOf([&] { hollowed(h, q(1, 4)); }) == "offset");
    const MixedSolid w = hollowed(h, q(1, 16)); CHECK(analyze(w).closed && verdict(w) == SelfCheck::Clean && near(volume(w), volume(h) - volume(r), 1e-9)); }
  // a boss next to a wall: the boss runs into the wall
  { const MixedSolid l = boolean(boolean(boxM(q(0), q(0), q(0), q(8), q(4), q(1)), boxM(q(0), q(0), q(0), q(1), q(4), q(3)), Op::Union), cylZ(q(9, 4), q(2), q(1), q(1, 2), q(3)), Op::Union);
    CHECK(verdict(offsetSolid(l, q(1, 16))) == SelfCheck::Clean);
    CHECK(stageOf([&] { offsetSolid(l, q(1, 4)); }) == "offset"); }
  // a ball over a plate (two shells would be two solids: here a ball on a stem), the ball grows into the plate
  { const MixedSolid s = boolean(boolean(boxM(q(-3), q(-3), q(0), q(3), q(3), q(1)), cylZ(q(0), q(0), q(1, 4), q(1, 2), q(3)), Op::Union), ballM(V3(q(0), q(0), q(3)), q(3, 2)), Op::Union);
    CHECK(verdict(s) == SelfCheck::Clean);
    try { const MixedSolid r = offsetSolid(s, q(1, 8)); CHECK(verdict(r) == SelfCheck::Clean); } catch (const BoolError& e) { CHECK(e.stage == "offset"); }
    CHECK(stageOf([&] { offsetSolid(s, q(1, 2)); }) == "offset"); }
}

static void testSew() {
  std::printf("[sheets that pass through each other]\n");
  const MixedSolid box = boxM(q(0), q(0), q(0), q(2), q(2), q(2));
  // apart: sewn, two shells (as before)
  { const MixedSolid s = sewSheets({allFaces(box), allFaces(boxM(q(5), q(1), q(1), q(7), q(3), q(3)))}); CHECK(near(volume(s), 16, 1e-12) && analyze(s).S == 2 && verdict(s) == SelfCheck::Clean); }
  // through each other: refused (until 2026-12-08: one solid of two shells, volume 16 - the union has 15)
  CHECK(stageOf([&] { sewSheets({allFaces(box), allFaces(boxM(q(1), q(1), q(1), q(3), q(3), q(3)))}); }) == "sew");
  CHECK(stageOf([&] { sewSheets({allFaces(box), allFaces(ballM(V3(q(2), q(1), q(1)), q(1, 2)))}); }) == "sew");
  CHECK(stageOf([&] { sewSheets({allFaces(box), allFaces(ballM(V3(q(1), q(1), q(1)), q(1, 2)))}); }) == "sew");  // a ball inside, facing outwards
  // a solid with a cavity, its two shells as two sheets: sewn
  { const MixedSolid cav = boolean(box, ballM(V3(q(1), q(1), q(1)), q(1, 2)), Op::Difference); const std::vector<MixedSolid> sh = shells(cav);
    CHECK(sh.size() == 2); const MixedSolid s = sewSheets(sh); CHECK(near(volume(s), volume(cav), 1e-12) && verdict(s) == SelfCheck::Clean); }
}

// A file whose faces pass through each other. healBrep puts the faces together as the file gives them: it asks whether
// they cross only when readerSelfCheck() is set (off by default - a known gap, step.hpp).
static void testFile() {
  std::printf("[a file whose faces pass through each other]\n");
  const MixedSolid m = twoBosses(q(1, 4));
  struct On { On() { readerSelfCheck() = true; } ~On() { readerSelfCheck() = false; } };
  // clear: read, with the check and without
  { const MixedSolid r = healBrep(movedBrep(m, 0.0625), 1e-6, nullptr, 0, 0.5); CHECK(near(volume(r), twoBossesOffsetVolume(0.0625), 1e-7) && verdict(r) == SelfCheck::Clean);
    On on; const MixedSolid r2 = healBrep(movedBrep(m, 0.0625), 1e-6, nullptr, 0, 0.5); CHECK(near(volume(r2), volume(r), 1e-12)); }
  // the bosses through each other, the holes through each other: with the check, no solid
  { On on;
    CHECK(stageOf([&] { healBrep(movedBrep(m, 0.25), 1e-6, nullptr, 0, 2.0); }) == "heal");
    CHECK(stageOf([&] { healBrep(movedBrep(twoHoles(q(1, 4)), -0.25), 1e-6, nullptr, 0, 2.0); }) == "heal"); }
  // the same as a file: written, read
  { const MixedSolid broken = healBrep(movedBrep(m, 0.25), 1e-6, nullptr, 0, 2.0);  // (without the check: it comes back, and the predicate says what it is)
    CHECK(crosses(broken) && near(volume(broken), twoBossesOffsetVolume(0.25), 1e-7));
    const std::string file = writeStep(broken);
    CHECK(solidsOfStep(file, 1e-6).size() == 1 && crosses(solidsOfStep(file, 1e-6).at(0)));  // the gap, as it is: the reader does not ask
    On on; CHECK(stageOf([&] { solidsOfStep(file, 1e-6); }) == "heal"); }
}

// ---- the referee: the Boolean. Two solids at random places; their faces heaped together cross (or one solid lies in
// the other, both facing outwards) exactly when their intersection has a volume. What the Boolean makes of the two is
// never found to cross (results with faces on NURBS patches - a torus cut by a curved surface - are not decided: counted).
static void testRandom() {
#ifndef SELFX_N
#define SELFX_N 150
#endif
  std::printf("[random pairs: the heap against the Boolean]\n");
  std::mt19937 rng(20261208);
  auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  auto rq = [&](int lo, int hi) { return q(ri(lo * 12, hi * 12), 12); };
  auto solid = [&](int kind, const V3& c, const Q& s) -> MixedSolid {
    switch (kind) {
      case 0: return boxM(c[0] - s, c[1] - s * q(3, 4), c[2] - s * q(1, 2), c[0] + s, c[1] + s * q(3, 4), c[2] + s * q(1, 2));
      case 1: return toMixed(CylinderSolid{Cylinder{c, EZ, s * s * q(1, 4)}, q(0) - s, s});
      case 2: return toMixed(CylinderSolid{Cylinder{c, EX, s * s * q(1, 4)}, q(0) - s, s});
      case 3: return ballM(c, s);
      case 4: return toMixed(ConeSolid{Cone{c - EZ * s, EZ, q(1, 4)}, s * q(1, 2), s * q(2)});
      default: return toMixed(TorusSolid{Torus{c, EZ, s, s * q(1, 3)}});
    }
  };
  int clean = 0, cross = 0, wrong = 0, unknown = 0, made = 0, madeBad = 0, madePatch = 0, skipped = 0; double tCheck = 0, tBool = 0;
  for (int it = 0; it < SELFX_N; ++it) {
    const int ka = ri(0, 5), kb = ri(0, 5);
    const MixedSolid A = solid(ka, V3(rq(-1, 1), rq(-1, 1), rq(-1, 1)), q(ri(6, 18), 12));
    // (the second: near the first - a third of the positions far enough to be apart - and off the grid of the first, so that faces rarely lie on each other)
    const MixedSolid B = solid(kb, V3(rq(-2, 2) + q(1, 7), rq(-2, 2) + q(1, 11), rq(-2, 2) + q(1, 13)), q(ri(6, 18), 12) + q(1, 17));
    MixedSolid I, U, D; double t0 = seconds();
    try { I = boolean(A, B, Op::Intersection); U = boolean(A, B, Op::Union); D = boolean(A, B, Op::Difference); } catch (const BoolError&) { ++skipped; continue; }
    tBool += seconds() - t0; t0 = seconds();
    const bool meet = !I.faces.empty() && volume(I) > 0;
    const SelfCheck h = selfIntersection(heap({A, B}));
    const bool found = h.verdict == SelfCheck::Crossing || h.verdict == SelfCheck::Overlap;
    if (h.verdict == SelfCheck::Unknown) { ++unknown; std::printf("  %d: kinds %d %d not decided: %s\n", it, ka, kb, h.what.c_str()); }
    else if (found != meet) { ++wrong; std::printf("  WRONG %d: kinds %d %d, the intersection has volume %.6g, the heap is %s\n", it, ka, kb, meet ? volume(I) : 0.0, found ? "found to cross" : "found clean"); }
    else (found ? cross : clean)++;
    for (const MixedSolid* r : {&I, &U, &D}) { if (r->faces.empty()) continue; if (hasPatchFaces(*r)) { ++madePatch; continue; } ++made; const SelfCheck c = selfIntersection(*r); if (c.verdict != SelfCheck::Clean) { ++madeBad; std::printf("  %d: kinds %d %d, a result of the Boolean is not clean: %s\n", it, ka, kb, c.what.c_str()); } }
    tCheck += seconds() - t0;
  }
  std::printf("  %d pairs: %d heaps cross, %d clean, %d wrong, %d not decided, %d skipped (the Boolean refused); %d results of the Boolean checked, %d not clean (%d more have faces on NURBS patches - a torus cut by a curved surface: not decided, not counted). Booleans %.1f s, checks %.1f s\n", SELFX_N, cross, clean, wrong, unknown, skipped, made, madeBad, madePatch, tBool, tCheck);
  CHECK(wrong == 0); CHECK(unknown == 0); CHECK(madeBad == 0); CHECK(cross >= SELFX_N / 5 && clean >= SELFX_N / 10);
  // bosses at random gaps and distances: the offset is refused exactly when twice the distance is more than the gap
  int kept = 0, refusedN = 0, bad = 0;
  for (int it = 0; it < SELFX_N / 5; ++it) {
    const Q gap = q(ri(1, 40), 80), d = q(ri(1, 30), 97); const bool clear = !(gap < d * q(2));
    try { const MixedSolid r = offsetSolid(twoBosses(gap), d); if (!clear || !near(volume(r), twoBossesOffsetVolume(d.toDouble()), 1e-7) || verdict(r) != SelfCheck::Clean) { ++bad; std::printf("  WRONG: gap %s, out by %s: a solid of volume %.9f\n", gap.str().c_str(), d.str().c_str(), volume(r)); } else ++kept; }
    catch (const BoolError& e) { if (clear || e.stage != "offset") { ++bad; std::printf("  WRONG: gap %s, out by %s: refused (%s)\n", gap.str().c_str(), d.str().c_str(), e.what()); } else ++refusedN; }
  }
  std::printf("  %d offsets of two bosses: %d kept, %d refused, %d wrong\n", SELFX_N / 5, kept, refusedN, bad);
  CHECK(bad == 0); CHECK(kept > 0 && refusedN > 0);
}

int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  try { testPredicate(); testDegenerate(); testOffset(); testSew(); testFile(); testRandom(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
