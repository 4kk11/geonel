// tests_fast_chain — operations of the fast engine one after another, as a user strings them together (tests_fast_chain.hpp,
// the same machinery as tools/fb/fb_chain.cpp). Every step is held against referees that are not the engine: a formula of the inside
// asked of a triangle mesh, the volume identities, fastCheck, the STEP file read back.
//   1. sideOf: a part of a split that the sheet does not touch (side 0) is put on its side (the tool once dropped such parts)
//   2. 6 chains of 12 steps (no offset and shell: seconds each), seeds 1..6, and 3 of the table with more operations (mix 2: many, nurbs,
//      profile, roundsplit), seeds 1..3 (more: tests_fast_chain <chains> <steps> <first seed> [mix: only that table]): no step may be wrong. Wrong answers already handed
//      on to the owners and not yet fixed (LOG.md of lane/cloud-chain-log: E8, and E5 that the default seeds do not reach) are counted and named, not failed; when one is fixed it simply
//      no longer shows
//   2b. E4: the chain of fb_chain 150 to the offset that did not end (main d1cf5a2)
//   3. wrong answers in a few lines each: E1, E2 (fixed in main 1c16375) and E6 (c92036d) must pass
#include "tests_fast_chain.hpp"
#ifndef CHAINS
#define CHAINS 6
#endif

static int fails = 0, checks = 0;
static void ok(bool c, const std::string& what) { ++checks; if (!c) { ++fails; std::printf("FAIL %s\n", what.c_str()); } }

// a wrong answer that is known, handed on and still open (E8; E3 was fixed in main e311cde); "" if not one of them
static std::string known(const chain::Step& s) {
  if (s.why.find("STEP read back: an edge without a length") != std::string::npos) return "E8";
  return ""; }

int main(int argc, char** argv) {
  // tests_fast_chain [chains] [steps] [first seed] [mix]: the default is what runs in about a minute with g++ -O2; more by these
  const int chains = argc > 1 ? std::atoi(argv[1]) : CHAINS, steps = argc > 2 ? std::atoi(argv[2]) : 12; const unsigned long long first = argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 1; const int onlyMix = argc > 4 ? std::atoi(argv[4]) : -1;
  // 1. sideOf
  { const Solid a = makeBox(P3{0, 0, 0}, P3{1, 1, 1}); SplitPart p; p.s = a; p.side = 0; ok(chain::sideOf(p, {0, 0, 2}, {0, 0, 1}) == -1, "sideOf: a box below the plane");
    ok(chain::sideOf(p, {0, 0, -2}, {0, 0, 1}) == 1, "sideOf: a box above the plane"); p.side = 1; ok(chain::sideOf(p, {0, 0, 2}, {0, 0, 1}) == 1, "sideOf: a side told stays");
    SplitPart b; b.s = makeSphere(Frame(), 1); ok(chain::sideOf(b, {0, 0, 3}, {0, 0, 1}) == -1, "sideOf: a ball without vertices below the plane");
    // the split of two lumps by a plane through one of them (the other lies all behind it): all parts are on a side, and the parts behind add up to what lies behind
    const Solid two = chain::joinAll({makeBox(P3{0, 0, 0}, P3{1, 1, 1}), makeBox(P3{3, 0, -2}, P3{4, 1, -1})}); Options o; o.merge = 1;
    const std::vector<SplitPart> P = fastSplit(two, chain::sheetAt({0, 0, 0.25}, {0, 0, 1}, 10), o); double behind = 0; int zero = 0; for (const SplitPart& q : P) { zero += q.side == 0; if (chain::sideOf(q, {0, 0, 0.25}, {0, 0, 1}) < 0) behind += fastVolume(q.s); }
    ok(std::fabs(behind - 1.25) < 1e-9, "split of two lumps: behind the plane " + std::to_string(behind) + ", want 1.25"); std::printf("split of two lumps: %zu parts, %d with side 0\n", P.size(), zero); }

  // 1b. spur: a seam that goes out and back is wrong unless it turns at a tip (the apex of a cone, the pole of a ball)
  { ok(chain::spur(makeCone(Frame(), 1, 0, 2, true)).empty(), "spur: a cone with a seam to its apex");
    ok(chain::spur(makeCylinder(Frame(), 1, 2, true)).empty(), "spur: a cylinder with a seam"); ok(chain::spur(makeSphere(Frame(), 1, true)).empty(), "spur: a ball with a seam from pole to pole");
    Solid c = makeCone(Frame(), 1, 0, 2, true); c.v[1].p = c.v[1].p + P3{0, 0, 0.5}; ok(!chain::spur(c).empty(), "spur: the seam of a cone carried on past its apex");
    std::string said; try { const Solid R = fastFillet(makeCone(Frame(), 0.433, 0.2165, 1.299, true), {{0, 0.04211}, {1, 0.04211}}); said = chain::spur(R); if (said.empty()) { int no = 0; for (int k = 0; k < 6; ++k) { Frame f; f.o = {0.1 * k - 0.25, 0.05 * k - 0.25, 0.3 + 0.07 * k}; const Solid T = makeBox(f, 0.5, 0.5, 0.5); for (Op op : {Op::Union, Op::Difference, Op::Intersection}) try { fastBoolean(R, T, op); } catch (const FastError&) { ++no; } } if (no) said = std::to_string(no) + " of 18 Booleans with boxes refused"; } } catch (const FastError& e) { said = std::string("refused: ") + e.what(); }
    ok(said.empty(), "E6 (both rims of a frustum with a seam rounded, then Booleans with boxes): " + said); }

  // 1b. the referees of mix 3 say no to a wrong rounding: a box with one edge rounded by 0.2 (fastFilletVary, one radius) and a sheet
  // between two of its faces (ballFillet): on balls of 0.2, on none of 0.3 or of 0.1
  { chain::Run R(1); R.quiet = true; R.S = makeBox(P3{0, 0, 0}, P3{2, 2, 2}); const auto info = filletEdges(R.S); int e = -1; for (size_t i = 0; i < info.size(); ++i) if (info[i].kind == 1) { e = (int)i; break; }
    VaryPick P; P.edge = e; P.r0 = P.r1 = 0.2; const Solid Q = fastFilletVary(R.S, P); ok(R.varyJudge(Q, {e}, info, 0.2, 0.2, 2).empty(), "the referee of vary: a right rounding");
    ok(!R.varyJudge(Q, {e}, info, 0.3, 0.3, 2).empty() && !R.varyJudge(Q, {e}, info, 0.1, 0.1, 2).empty(), "the referee of vary: a rounding of another radius");
    const EdgeInfo& I = info[(size_t)e]; const Surf& A = R.S.f[(size_t)I.f0].s; const Surf& B = R.S.f[(size_t)I.f1].s; auto da = [&](const P3& c) { return chain::surfDistance(A, c); }; auto db = [&](const P3& c) { return chain::surfDistance(B, c); };
    const P3 mid = I.m; P3 pa = mid, pb = mid; for (int i = 0; i < 3; ++i) { const P3 d = P3{i == 0 ? 0.5 : 0.0, i == 1 ? 0.5 : 0.0, i == 2 ? 0.5 : 0.0}; for (const P3& q : {mid + d, mid - d}) { if (std::fabs(da(q)) < 1e-12 && db(q) > 0.1 && q.x >= 0 && q.y >= 0 && q.z >= 0 && q.x <= 2 && q.y <= 2 && q.z <= 2) pa = q; if (std::fabs(db(q)) < 1e-12 && da(q) > 0.1 && q.x >= 0 && q.y >= 0 && q.z >= 0 && q.x <= 2 && q.y <= 2 && q.z <= 2) pb = q; } }
    const Solid T = ballFillet(faceSheet(R.S, I.f0), 0, pa, faceSheet(R.S, I.f1), 0, pb, {{0, 0.2}}); ok(chain::sheetJudge(T, 0.2, 0.2, da, db, 2e-4).empty(), "the referee of sheets: a right one");
    ok(!chain::sheetJudge(T, 0.3, 0.3, da, db, 2e-4).empty() && !chain::sheetJudge(T, 0.1, 0.1, da, db, 2e-4).empty(), "the referee of sheets: one of another radius");
    // the radii at the ends of a strip whose radius changes (and between, by the law, for two planes): two planes at 90 degrees, 0.2 to 0.35
    const Solid SA = cornerSheet({{-3, -3, 0}, {3, -3, 0}, {3, 3, 0}, {-3, 3, 0}}), SB = cornerSheet({{-3, 0, -1}, {3, 0, -1}, {3, 0, 3}, {-3, 0, 3}}); const std::vector<std::array<double, 2>> rr{{0, 0.2}, {1, 0.35}}, rw{{0, 0.2}, {1, 0.5}}, rm{{0, 0.2}, {0.5, 0.3}, {1, 0.35}}; const P3 X{1, 0, 0};
    auto dA = [&](const P3& q) { return chain::surfDistance(SA.f[0].s, q); }; auto dB = [&](const P3& q) { return chain::surfDistance(SB.f[0].s, q); }; const Solid V = ballFillet(SA, 0, {0, 1, 0}, SB, 0, {0, 0, 1}, rr);
    ok(chain::rowJudge(V, 0.2 * (1 - 1e-3), 0.35 * (1 + 1e-3), dA, dB, 2e-4, &rr, &X).empty(), "the referee of a strip whose radius changes: a right one");
    ok(!chain::rowJudge(V, 0.2 * (1 - 1e-3), 0.5 * (1 + 1e-3), dA, dB, 2e-4, &rw, &X).empty() && !chain::rowJudge(V, 0.2 * (1 - 1e-3), 0.35 * (1 + 1e-3), dA, dB, 2e-4, &rm, &X).empty(), "the referee of a strip whose radius changes: another end, another way between"); }

  // 1c. the referee of a hole moved: a plate 40 x 30 x 10 with a pin hole and a pocket 5 deep. Carried on beside the pocket the volume stays; carried half over its border it takes away less, and
  // that is right (the volume alone would tell it wrong). It says no to the hole not moved, moved a tenth too far, left out, and to one made smaller
  { const Solid W0 = fastBoolean(makeBox(frameZ({0, 0, 0}, {0, 0, 1}), 40, 30, 10), makeBox(frameZ({22, 10, 5}, {0, 0, 1}), 10, 10, 9), Op::Difference); auto drilled = [&](double x, double rad) { return fastBoolean(W0, makeCylinder(frameZ({x, 15, -1}, {0, 0, 1}), rad, 12), Op::Difference); }; const Solid P = drilled(8, 2);
    int wall = -1; for (size_t f = 0; f < P.f.size(); ++f) if (P.f[f].s.kind == Surf::Cylinder) wall = (int)f; const Hole H = holeAt(P, wall);
    for (const double by : {6.0, 14.0}) { const P3 d{by, 0, 0}; Affine A; A.x = {1, 0, 0}; A.y = {0, 1, 0}; A.z = {0, 0, 1}; A.o = d; const std::vector<Solid> R = withHoles(P, H, {A}, false); const double less = by > 10 ? PI * 4 * 5 / 2 : 0; ok(R.size() == 1 && std::fabs(fastVolume(R[0]) - fastVolume(P) - less) < 1e-6 * fastVolume(P), "a hole moved by " + std::to_string(by) + ": the volume by the formula");
      const chain::HoleMoved J = chain::movedJudge(P, W0, R[0], H.faces, d, 7); ok(J.why.empty() && std::fabs(J.share - (by > 10 ? 0.75 : 1)) < 0.1, "the referee of a hole moved by " + std::to_string(by) + ": a right one: " + J.why);
      ok(!chain::movedJudge(P, W0, P, H.faces, d, 7).why.empty(), "the referee of a hole moved: one that stayed"); ok(!chain::movedJudge(P, W0, W0, H.faces, d, 7).why.empty(), "the referee of a hole moved: one left out"); ok(!chain::movedJudge(P, W0, drilled(8 + 1.1 * by, 2), H.faces, d, 7).why.empty(), "the referee of a hole moved: too far"); ok(!chain::movedJudge(P, W0, drilled(8 + by, 1.8), H.faces, d, 7).why.empty(), "the referee of a hole moved: a smaller one"); } }

  // 1d. the referees of a rounding with several edges, of a bend and of a sliver's file: answers they once told wrong and that are right (a place on a line of touch held against the ball of another
  // edge; a place beyond the axis of the bend, where another place of the solid comes to lie; a volume of 1e-5 with a tolerance of 2e-6), and wrong ones they still tell. (1279: a body pressed flat; until 177fbd10 a part of its shadow was missing, 0.1518 of 0.2475)
  for (const auto& q : {std::array<int, 2>{1286, 2}, {1260, 5}, {1273, 11}, {1317, 14}, {1279, 22}, {1457, 6}}) { chain::Run R((unsigned long long)q[0]); R.seed = (unsigned long long)q[0]; R.quiet = true; R.mix = 4; R.g.I(26); R.go(q[1]); ok(R.wrong == 0 && (int)R.log.size() >= q[1] - 1, "chain " + std::to_string(q[0]) + " of mix 4, " + std::to_string(q[1]) + " steps: " + std::to_string(R.wrong) + " wrong"); }
  { chain::Run R(1); R.S = makeBox(frameZ({0, 0, 0}, {0, 0, 1}), 2, 2, 2); const std::vector<EdgeInfo> info = filletEdges(R.S); int e = 0, f = -1; const Edge& E = R.S.e[0]; for (size_t i = 1; i < R.S.e.size() && f < 0; ++i) { const Edge& X = R.S.e[i]; if (X.v0 != E.v0 && X.v0 != E.v1 && X.v1 != E.v0 && X.v1 != E.v1) f = (int)i; }
    VaryPick P, Q; P.edge = e; P.r0 = 0.15; P.r1 = 0.25; Q.edge = f; Q.r0 = 0.2; Q.r1 = 0.15; const Solid T = fastFilletVary(R.S, std::vector<VaryPick>{P, Q}); ok(R.varyJudge(T, {e, f}, info, 0.15, 0.25, 2).empty(), "the referee of vary, two edges: right roundings"); ok(!R.varyJudge(T, {e, f}, info, 0.3, 0.4, 2).empty() && !R.varyJudge(T, {e, f}, info, 0.05, 0.1, 2).empty(), "the referee of vary, two edges: roundings of other radii");
    std::vector<chain::Tri> M; chain::meshOf(R.S, M); const SpaceMap B = bendMap({1, 1, 0}, {1, 1, 2}, {1, 0, 0}, 0.6, false); ok(chain::alsoFrom(B, M, B.at({1, 1, 1.3}), 2) && !chain::alsoFrom(B, M, B.at({1, 1, 1.3}) + P3{0, 5, 0}, 2) && !chain::alsoFrom(B, M, B.at({1, 2.2, 1.3}), 2), "a place that the bend takes from the solid, and two that it does not");
    ok(chain::skinOpen(R.S) < 1e-5 * 8, "what the tolerance of a box leaves open is less than is asked of its volume"); }

  // 2. chains
  int done = 0, wrong = 0, refused = 0; std::map<std::string, int> seen;
  for (const int mix : {0, 2, 3, 4}) { if (onlyMix >= 0 && mix != onlyMix) continue; const int n = onlyMix >= 0 || mix == 0 ? chains : std::max(1, chains / 2);
  for (unsigned long long seed = first; seed < first + (unsigned long long)n; ++seed) { chain::Run R(seed); R.seed = seed; R.quiet = true; R.slow = false; R.points = 120; R.mix = mix; R.go(steps);
    for (const chain::Step& s : R.log) { ++done; refused += s.result == "refused"; if (s.result != "wrong") continue; const std::string k = known(s); if (!k.empty()) { ++seen[k]; continue; } ++wrong; ok(false, "seed " + std::to_string(seed) + ": " + s.op + " " + s.args + ": " + s.why); } } }
  std::printf("chains: %d seeds from %llu (and half as many of mix 2, 3 and 4), %d steps, %d refused, %d wrong that are not known", chains, first, done, refused, wrong); for (const auto& k : seen) std::printf(", %s known %d", k.first.c_str(), k.second); std::printf("\n");

  // 2b. E4 (offsetSolid that did not end; fixed in main d1cf5a2): tools/fb/fb_chain 150 up to its 10th step, an offset of 0.05136, must come
  // back (refused or not) and nothing may be wrong. (fb_chain 72, the other one, takes another way since main 8a34c5e and no longer meets it.)
  if (onlyMix < 0) { const auto t0 = std::chrono::steady_clock::now(); chain::Run R(150); R.seed = 150; R.quiet = true; (void)R.g.I(26); R.go(11); int bad = 0; for (const chain::Step& s : R.log) bad += s.result == "wrong" && known(s).empty();
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); const bool reached = R.log.size() == 11 && R.log.back().op == "offset";
    ok(reached && bad == 0 && sec < 120, "E4 (fb_chain 150 to its offset at step 10): reached " + std::to_string(reached) + ", wrong " + std::to_string(bad) + ", " + std::to_string(sec) + " s"); std::printf("E4: fb_chain 150 to step 10 in %.1f s, the offset %s\n", sec, R.log.back().result.c_str()); }

  // 3. the known ones, in a few lines
  { const Solid S = fastBoolean(makeSphere(Frame(), 1), makeBox(P3{0, 0, 0}, P3{2, 2, 2}), Op::Difference); const Solid R = mapped(S, scaleMap(Frame(), 1, 1, 1.5)); double w = 0; for (auto& s : readStepFast(writeStepFast(R))) w += fastVolume(s.s);
    ok(std::fabs(w - fastVolume(R)) <= 1e-6 * fastVolume(R), "E1 (a scaled cut ball, written and read back): " + std::to_string(w) + ", want " + std::to_string(fastVolume(R))); }
  { std::array<double, 16> h; for (int i = 0; i < 16; ++i) h[(size_t)i] = 1 + 0.2 * ((i * 7) % 5) / 4.0; std::string said;
    try { const Solid R = shellSolid(makeBumpy(Frame(), 2, 2, h), 0.1); double w = 0; for (auto& s : readStepFast(writeStepFast(R))) w += fastVolume(s.s); if (!(std::fabs(w - fastVolume(R)) <= 1e-6 * fastVolume(R))) said = "read back " + std::to_string(w) + ", want " + std::to_string(fastVolume(R)); } catch (const FastError& e) { said = e.what(); } ok(said.empty(), "E2 (a closed shell of a free-form top, written and read back): " + said); }

  std::printf("%d checks, %d failed\n", checks, fails); return fails ? 1 : 0; }
