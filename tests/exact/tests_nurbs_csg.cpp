// tests_nurbs_csg.cpp — Booleans of several free-form solids at once (nurbs_csg.hpp): this is how a result is used
// again. Judged by (1) the two-solid Boolean of nurbs_boolean.hpp (the same answer, table and all), (2) the kernel's
// Booleans applied one after the other to the same shapes as analytic solids or as solids with faces on patches
// (volume, shells, genus; nothing shared), (3) identities between the volumes of different formulas.
#include "geonel/exact/nurbs_csg.hpp"
#include "geonel/exact/patch_solid.hpp"
#include "geonel/exact/patch_boolean.hpp"
#include <chrono>
#include <map>
#include <cstdio>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const V3 O = v3(q(0), q(0), q(0)), EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));
typedef std::function<bool(unsigned)> Formula;

static NurbsCurve circleAt(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static NurbsSolid ball(const V3& c, const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return solidOfRevolution(NurbsCurve::make(2, k, p, w), c, EZ);
}

static NurbsCurve polyline(const std::vector<V3>& p) { std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1)); return NurbsCurve::make(1, k, p); }
// ---------------------------------------------------------------- two solids: the same answer as booleanClosed
static void testTwo() {
  std::printf("[two solids: the same table as the two-solid Boolean]\n");
  const NurbsSolid torus0 = solidOfRevolution(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ);
  struct Case { const char* name; NurbsSolid B; };
  std::vector<Case> cases{{"torus, ball on the tube", ball(v3(q(2), q(1, 5), q(1, 7)), q(1))}, {"torus, small ball inside one patch", ball(v3(q(1664, 1000), q(1664, 1000), q(354, 1000)), q(1, 5))},
                                {"torus, a ring linked with it", solidOfRevolution(circleAt(v3(q(2), q(2), q(1, 7)), EY, EX, q(1, 2)), v3(q(2), q(0), q(1, 7)), EX)}};
  const std::vector<Formula> fs{[](unsigned b) { return b == 3; }, [](unsigned b) { return b != 0; }, [](unsigned b) { return b == 1; }};
  // (the curve through a corner of a patch: the corner (1, 0, 2) of a cylinder's wall on a ball)
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  // (and the same corner entered from the other side of the seam: a far corner of the square, second parameter 1)
  for (size_t ci = 0; ci <= cases.size() + 1; ++ci) {
    const Case c = ci < cases.size() ? cases[ci] : ci == cases.size() ? Case{"cylinder, ball through a corner", ball(v3(q(1) + q(2, 7), q(3, 7), q(2) + q(6, 7)), q(1))} : Case{"cylinder, ball through a corner (other side)", ball(v3(q(1) + q(2, 7), q(-3, 7), q(2) + q(6, 7)), q(1))};
    const NurbsSolid& tor = ci < cases.size() ? torus0 : cyl;
    const auto t0 = std::chrono::steady_clock::now();
    const std::vector<NurbsCsg> many = booleanMany({tor, c.B}, fs); const std::vector<NurbsBoolean> two = booleanClosed(tor, c.B, {Op::Intersection, Op::Union, Op::Difference});
    bool same = true; double worst = 0;
    for (int k = 0; k < 3; ++k) { if (many[k].F != two[k].F || many[k].E != two[k].E || many[k].V != two[k].V || many[k].S != two[k].S || many[k].genus != two[k].genus || !many[k].closed) same = false; worst = std::max(worst, std::fabs(many[k].volume - two[k].volume)); }
    std::printf("  %-36s faces, edges, vertices, shells, genus %s; volumes within %.1e  [%.1f s]\n", c.name, same ? "equal" : "DIFFER", worst, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); std::fflush(stdout);
    CHECK(same); CHECK(worst < 1e-9);
  }
}

// ---------------------------------------------------------------- three solids against the kernel's Booleans in sequence
static int g_chains = 0;
static void chain(const char* name, const std::vector<NurbsSolid>& S, const std::vector<MixedSolid>& M, int wantTriples) {
  // (A op B) op C for a few choices; the formulas say the same
  struct Row { const char* what; Op o1, o2; Formula f; };
  const std::vector<Row> rows{{"(A - B) - C", Op::Difference, Op::Difference, [](unsigned b) { return b == 1; }}, {"A & B & C", Op::Intersection, Op::Intersection, [](unsigned b) { return b == 7; }},
                              {"A + B + C", Op::Union, Op::Union, [](unsigned b) { return b != 0; }}, {"(A - B) + C", Op::Difference, Op::Union, [](unsigned b) { return (b & 3) == 1 || (b & 4); }},
                              {"(A + B) - C", Op::Union, Op::Difference, [](unsigned b) { return (b & 3) && !(b & 4); }}, {"(A & B) - C", Op::Intersection, Op::Difference, [](unsigned b) { return (b & 3) == 3 && !(b & 4); }}};
  std::vector<Formula> fs; for (const Row& r : rows) fs.push_back(r.f);
  const auto t0 = std::chrono::steady_clock::now(); std::vector<NurbsCsg> R; std::string why;
  try { R = booleanMany(S, fs); } catch (const ncut_detail::Unsupported& e) { why = e.what(); }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (!why.empty()) { std::printf("  %-34s refused: %s  [%.1f s]\n", name, why.c_str(), sec); CHECK(why.empty()); return; }
  double worst = 0; bool same = true;
  for (size_t k = 0; k < rows.size(); ++k) {
    const MixedSolid K = boolean(boolean(M[0], M[1], rows[k].o1), M[2], rows[k].o2); const MTopo t = analyze(K); const double v = K.faces.empty() ? 0 : volume(K);
    worst = std::max(worst, std::fabs(v - R[k].volume)); const bool ok = R[k].closed && t.S == R[k].S && t.genus == R[k].genus && std::fabs(v - R[k].volume) < 1e-5;
    if (!ok) { same = false; std::printf("    %s %s: volume %.8f / %.8f, shells %zu / %zu, genus %lld / %lld, closed %d  <-- differ\n", name, rows[k].what, R[k].volume, v, R[k].S, t.S, R[k].genus, t.genus, (int)R[k].closed); }
  }
  // an identity between the formulas: ((A + B) - C) and C are apart, and together they are A + B + C
  CHECK(std::fabs(R[4].volume + volume(S[2]) - R[2].volume) < 1e-5);
  std::printf("  %-34s points on three surfaces %d, splits %d: six formulas within %.1e of the kernel's chains, shells and genus %s  [%.1f s]\n", name, R[0].triples, R[0].splits, worst, same ? "equal" : "DIFFER", sec); std::fflush(stdout);
  CHECK(same); CHECK(R[0].triples >= wantTriples); ++g_chains;
  // every edge of every face knows where its points start and which vertices it joins; around a face the edges join end to start
  for (const NurbsCsg& r : R) for (const CsgFace& f : r.faces) {
    bool ok = f.first.size() == f.edges.size() && f.ends.size() == f.edges.size() && f.onSide.size() == f.edges.size() && !f.edges.empty();
    // an edge along a side of the patch has exactly one point of its own (its start), on the boundary of the square
    for (size_t i = 0; ok && i < f.edges.size(); ++i) if (f.onSide[i]) { const auto& pt = f.polygon[f.first[i]]; ok = pt[0] == 0 || pt[0] == 1 || pt[1] == 0 || pt[1] == 1; }
    for (size_t i = 0; ok && i < f.edges.size(); ++i) ok = f.first[i] >= 0 && f.first[i] < (int)f.polygon.size() && (i == 0 || f.first[i] > f.first[i - 1]) && f.ends[i][0] >= 0 && f.ends[i][1] >= 0 && f.ends[i][1] == f.ends[(i + 1) % f.edges.size()][0];
    CHECK(ok);
  }
  // the same through results used again: (A op1 B) kept as solids and a formula, then op2 with C
  { const NurbsCsg again = evaluate(combine(combine(exprOf(S[0]), exprOf(S[1]), Op::Difference), exprOf(S[2]), Op::Union));
    CHECK(again.closed && again.F == R[3].F && again.E == R[3].E && again.V == R[3].V && again.S == R[3].S && again.genus == R[3].genus && std::fabs(again.volume - R[3].volume) < 1e-12); }
}
static void testThree() {
  std::printf("[three solids at once, against two of the kernel's Booleans one after the other]\n");
  const NurbsSolid tor = solidOfRevolution(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ); const MixedSolid aT = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1, 2)}});
  { const V3 c1 = v3(q(2), q(1, 5), q(1, 7)), c2 = v3(q(7, 4), q(1), q(1, 3));
    chain("torus, two balls that overlap on it", {tor, ball(c1, q(1)), ball(c2, q(4, 5))}, {aT, toMixed(BallSolid{Sphere{c1, q(1)}}), toMixed(BallSolid{Sphere{c2, q(16, 25)}})}, 2); }
  { const V3 c1 = v3(q(2), q(1, 5), q(1, 7)), c2 = v3(q(-2), q(1, 9), q(1, 5));
    chain("torus, two balls apart", {tor, ball(c1, q(1)), ball(c2, q(4, 5))}, {aT, toMixed(BallSolid{Sphere{c1, q(1)}}), toMixed(BallSolid{Sphere{c2, q(16, 25)}})}, 0); }
  { const V3 c1 = v3(q(1, 9), q(1, 5), q(1, 7)), c2 = v3(q(1), q(1, 3), q(1, 2)), c3 = v3(q(1, 2), q(-3, 5), q(2, 3));
    chain("three balls with a common part", {ball(c1, q(1)), ball(c2, q(3, 4)), ball(c3, q(4, 5))}, {toMixed(BallSolid{Sphere{c1, q(1)}}), toMixed(BallSolid{Sphere{c2, q(9, 16)}}), toMixed(BallSolid{Sphere{c3, q(16, 25)}})}, 2); }
  // with caps and a free-form wall: a cylinder, a free-form prism (the kernel's twin: the solid with faces on patches) and a ball
  { const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), v3(q(21, 10), q(1, 3), q(1, 4)), EZ);
    const long long px[6] = {9, 13, 12, 8, 5, 6}, py[6] = {-3, -1, 3, 4, 1, -2}; std::vector<V3> prof; for (int i = 0; i < 8; ++i) prof.push_back(v3(q(px[i % 6], 4), q(py[i % 6], 4), q(0)));
    std::vector<Q> pk; for (int i = 0; i <= 10; ++i) pk.push_back(q(i));
    const NurbsSolid prism = extrusionSolid(NurbsCurve::make(2, pk, prof), v3(q(0), q(0), q(2))); const V3 c = v3(q(14, 5), q(1, 5), q(9, 5));
    const NurbsSolid cyl2 = solidOfRevolution(polyline({v3(q(31, 10), q(1, 3), q(1, 4)), v3(q(31, 10), q(1, 3), q(9, 4))}), v3(q(21, 10), q(1, 3), q(0)), EZ);
    chain("free-form prism, ball, cylinder", {prism, ball(c, q(3, 4)), cyl2}, {toMixed(prism), toMixed(BallSolid{Sphere{c, q(9, 16)}}), toMixed(CylinderSolid{Cylinder{v3(q(21, 10), q(1, 3), q(0)), EZ, q(1)}, q(1, 4), q(9, 4)})}, 1); (void)cyl; }
}

// ---------------------------------------------------------------- curves along seams: the same table as the two-solid Boolean
static void testSeams() {
  std::printf("[curves along seams: a face of one solid holds a seam of the other - the two-solid Boolean's table]\n");
  auto make = [&](int kind, int a, int b, int c, int rr) {  // the shapes of tools/fuzz/fuzz_nurbs.cpp on the half-integer grid (0 ball, 1 torus, 2 cylinder, 3 box)
    const V3 o = v3(q(a, 2), q(b, 2), q(c, 2)); const Q r = q(rr, 2);
    if (kind == 0) return ball(o, r);
    if (kind == 1) return solidOfRevolution(circleAt(o + EX * (r * q(2)), EX, EZ, r * q(1, 2)), o, EZ);
    if (kind == 2) return solidOfRevolution(polyline({o + EX * r, o + EX * r + EZ * (r * q(2))}), o, EZ);
    return extrusionSolid(polyline({o, o + v3(r, q(0), q(0)), o + v3(r, r * q(3, 2), q(0)), o + v3(q(0), r * q(3, 2), q(0)), o}), v3(q(0), q(0), r * q(2)));
  };
  struct Case { const char* name; NurbsSolid A, B; };
  const std::vector<Case> cases{{"box, cylinder: a face through the axis", make(3, 3, -2, -2, 3), make(2, 3, -3, -4, 2)}, {"box, ball: a face through the poles", make(3, -3, 5, 2, 3), make(0, 0, 4, 5, 3)},
                                {"box, torus: a face through the axis", make(3, -1, -5, 1, 3), make(1, -2, 1, 1, 4)}, {"torus, cylinder: shared planes", make(1, 0, -5, 4, 4), make(2, -2, 0, 4, 4)}};
  const std::vector<Formula> fs{[](unsigned b) { return b == 3; }, [](unsigned b) { return b != 0; }, [](unsigned b) { return b == 1; }};
  for (const Case& c : cases) {
    const auto t0 = std::chrono::steady_clock::now(); bool ok = true, same = true, alike = true; double worst = 0; std::string why; int onSeam = 0;
    try {
      const std::vector<NurbsCsg> many = booleanMany({c.A, c.B}, fs); const std::vector<NurbsBoolean> two = booleanClosed(c.A, c.B, {Op::Intersection, Op::Union, Op::Difference});
      for (int k = 0; k < 3; ++k) {
        if (many[k].F != two[k].F || many[k].E != two[k].E || many[k].V != two[k].V || many[k].S != two[k].S || many[k].genus != two[k].genus || !many[k].closed) same = false;
        worst = std::max(worst, std::fabs(many[k].volume - two[k].volume));
        // every edge: its two faces list it between the same two vertices and with the same number of points
        std::map<int, std::vector<std::array<int, 3>>> uses;
        for (const CsgFace& f : many[k].faces) for (size_t e = 0; e < f.edges.size(); ++e) {
          const int from = f.first[e], next = e + 1 < f.edges.size() ? f.first[e + 1] : (int)f.polygon.size() + f.first[0];
          // (a curve along a seam, listed in the face of the solid that owns the seam: its points lie on one side of the square and run along it one way)
          if (!f.onSide[e] && next - from >= 3) { const int n = (int)f.polygon.size();
            for (int c = 0; c < 2; ++c) { bool on = true; for (int j = from; j <= next; ++j) if (f.polygon[(size_t)(j % n)][c] != f.polygon[(size_t)(from % n)][c] || (f.polygon[(size_t)(j % n)][c] != 0 && f.polygon[(size_t)(j % n)][c] != 1)) on = false;
              if (!on) continue; ++onSeam; const double d0 = f.polygon[(size_t)((from + 1) % n)][1 - c] - f.polygon[(size_t)(from % n)][1 - c];
              for (int j = from; j < next; ++j) if ((f.polygon[(size_t)((j + 1) % n)][1 - c] - f.polygon[(size_t)(j % n)][1 - c]) * d0 <= 0) alike = false; } }
          uses[f.edges[e]].push_back({std::min(f.ends[e][0], f.ends[e][1]), std::max(f.ends[e][0], f.ends[e][1]), f.onSide[e] ? -1 : next - from}); }
        for (const auto& kv : uses) if (kv.second.size() != 2 || kv.second[0] != kv.second[1]) alike = false;
      }
    } catch (const std::exception& e) { ok = false; why = e.what(); }
    std::printf("  %-40s %s; volumes within %.1e  [%.1f s]\n", c.name, !ok ? why.c_str() : same && alike ? "faces, edges, vertices, shells, genus equal" : "DIFFER", worst, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); std::fflush(stdout);
    // (the volumes are integrals over polygons; the two Booleans may sample a curve along a seam differently - the flat case has its own way in booleanMany)
    CHECK(ok && same); CHECK(alike); CHECK(worst < 1e-6); CHECK(onSeam > 0);  // (the example does have curves along seams)
  }
}

// ---------------------------------------------------------------- flush faces: flat faces of two solids in one plane
static void testFlush() {
  std::printf("[flush faces: flat faces of two solids in one plane - against the kernel's Booleans, and as a solid of the kernel]\n");
  auto boxAt = [&](const Q& x0, const Q& x1, const Q& y0, const Q& y1, const Q& z0, const Q& z1) { return extrusionSolid(polyline({v3(x0, y0, z0), v3(x1, y0, z0), v3(x1, y1, z0), v3(x0, y1, z0), v3(x0, y0, z0)}), v3(q(0), q(0), z1 - z0)); };
  struct Case { const char* name; NurbsSolid A, B; MixedSolid MA, MB; };
  std::vector<Case> cases;
  auto boxes = [&](const char* name, const std::array<long long, 6>& a, const std::array<long long, 6>& b, long long den) {
    auto Q6 = [&](const std::array<long long, 6>& v, int k) { return q(v[(size_t)k], den); };
    cases.push_back({name, boxAt(Q6(a, 0), Q6(a, 1), Q6(a, 2), Q6(a, 3), Q6(a, 4), Q6(a, 5)), boxAt(Q6(b, 0), Q6(b, 1), Q6(b, 2), Q6(b, 3), Q6(b, 4), Q6(b, 5)),
                     toMixed(makeBox(Q6(a, 0), Q6(a, 2), Q6(a, 4), Q6(a, 1), Q6(a, 3), Q6(a, 5))), toMixed(makeBox(Q6(b, 0), Q6(b, 2), Q6(b, 4), Q6(b, 1), Q6(b, 3), Q6(b, 5)))}); };
  boxes("a box standing on a plate", {0, 8, 0, 8, -2, 0}, {2, 4, 2, 6, 0, 4}, 2);
  boxes("a box sunk into a plate, flush on top", {0, 8, 0, 8, -2, 0}, {2, 4, 2, 6, -1, 0}, 2);
  boxes("two boxes side by side", {0, 4, 0, 4, 0, 4}, {4, 6, 1, 3, 1, 3}, 2);
  boxes("a box in the corner of a pocket (two flush faces)", {0, 8, 0, 8, 0, 4}, {3, 5, 3, 5, 2, 4}, 2);
  { const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
    cases.push_back({"a cylinder standing on a plate", boxAt(q(-3), q(3), q(-3), q(3), q(-1), q(0)), cyl, toMixed(makeBox(q(-3), q(-3), q(-1), q(3), q(3), q(0))), toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)})});
    cases.push_back({"a cylinder through a plate, flush on top", boxAt(q(-3), q(3), q(-3), q(3), q(0), q(2)), solidOfRevolution(polyline({v3(q(1), q(1, 3), q(-1)), v3(q(1), q(1, 3), q(2))}), v3(q(0), q(1, 3), q(0)), EZ),
                     toMixed(makeBox(q(-3), q(-3), q(0), q(3), q(3), q(2))), toMixed(CylinderSolid{Cylinder{v3(q(0), q(1, 3), q(-1)), EZ, q(1)}, q(0), q(3)})}); }
  // (the same pairs the other way round: of two flush faces the first solid's is the one kept, so which way round it is
  // flush - the two normals alike or opposite - is then read from the other solid's face. Found by a mutation.)
  { const size_t n = cases.size(); for (size_t i = 0; i < n; ++i) if (i == 0 || i == 1 || i == 4) cases.push_back({"(the same, the other way round)", cases[i].B, cases[i].A, cases[i].MB, cases[i].MA}); }
  const std::vector<Formula> fs{[](unsigned b) { return b == 3; }, [](unsigned b) { return b != 0; }, [](unsigned b) { return b == 1; }}; const Op ops[3] = {Op::Intersection, Op::Union, Op::Difference};
  for (const Case& c : cases) {
    const auto t0 = std::chrono::steady_clock::now(); bool ok = true, good = true; double worst = 0; std::string why;
    try {
      const std::vector<NurbsCsg> many = booleanMany({c.A, c.B}, fs);
      for (int k = 0; k < 3; ++k) {
        const MixedSolid want = boolean(c.MA, c.MB, ops[k]); const MTopo t = analyze(want); const double v = volume(want);
        if (!many[k].closed || many[k].S != t.S || (t.S > 0 && many[k].genus != t.genus)) good = false;
        worst = std::max(worst, std::fabs(many[k].volume - v));
        // (and through toMixed: every edge of the table is one edge of the solid)
        const MixedSolid mine = toMixed(many[k]); if (!mine.faces.empty()) { const MTopo tm = analyze(mine); if (!tm.closed || tm.S != t.S || tm.genus != t.genus || std::fabs(volume(mine) - v) > 1e-6 * (1 + v)) good = false; } else if (t.S != 0) good = false;
      }
    } catch (const std::exception& e) { ok = false; why = e.what(); }
    std::printf("  %-50s %s; volumes within %.1e  [%.1f s]\n", c.name, !ok ? why.substr(why.size() > 110 ? why.size() - 110 : 0).c_str() : good ? "closed, shells and genus as the kernel's" : "DIFFER", worst, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); std::fflush(stdout);
    CHECK(ok && good); CHECK(worst < 2e-5);  // (the table's volume is an integral over polygons: a curved edge costs a few 1e-6. The solid's own volume, along the arcs, is held to 1e-6 above.)
  }
}

int main(int argc, char** argv) {
  // (an argument: only the sections whose letters it holds - 2 3 s f)
  const std::string only = argc > 1 ? argv[1] : "23sf";
  auto on = [&](char c) { return only.find(c) != std::string::npos; };
  if (on('2')) testTwo(); if (on('3')) testThree(); if (on('s')) testSeams(); if (on('f')) testFlush();
  std::printf("\n%d checks, %d failed (%d sets of three solids compared with the kernel)\n", g_checks, g_fail, g_chains);
  return g_fail ? 1 : 0;
}
