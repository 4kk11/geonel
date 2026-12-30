// ---------------------------------------------------------------- the turning points: the second round (2026-12-11)
// intersectPatchesIn closes its search with the turning points of one of six functions. They are asked in a first
// round with a small budget each and, where none ends, in a second round with the whole budget. Two things make the
// second round cheaper (nurbs_ssi.hpp, step 2 of intersectPatchesIn):
//   1. nssi_detail::Search - a search that ran out of its budget goes on where it stopped. The same roots in the same
//      boxes as the search made from the start, to the last bit: compared here with solveAll as it was (ssiPlainEval).
//   2. the second round asks first the function whose search got furthest in the first - nssi_detail::ssiTurnOrder()
//      turns that off (the old order). ANOTHER function may then close the search: other turning points on the same
//      curves. Compared here, the two ways for the same pair:
//        - a pair whose first round ends (ssiTurnSecond() does not count): the same result bit for bit;
//        - a pair that goes to the second round: read or refused the same; refused in the same words; the points on
//          the sides of the patches the same bit for bit; the same open curves between the same ends and as many
//          closed ones; every sample of both on both patches; and, where the curve is known (a circle), on it.
static double turnNow() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
struct TurnWay {  // (the switch for one call, put back afterwards)
  bool was; explicit TurnWay(bool on) : was(nssi_detail::ssiTurnOrder()) { nssi_detail::ssiTurnOrder() = on; } ~TurnWay() { nssi_detail::ssiTurnOrder() = was; }
};
struct TurnRan { bool ok = false; std::string why; PatchIntersection I; long long second = 0; double sec = 0; };
static TurnRan turnRun(const BezierPatch& P, const BezierPatch& Q_, const SsiOptions& opt, bool order) {
  TurnRan r; const TurnWay way(order); const long long before = nssi_detail::ssiTurnSecond(); const double t0 = turnNow();
  try { r.I = intersectPatches(P, Q_, opt); r.ok = true; }
  catch (const ncut_detail::Unsupported& e) { r.why = e.what(); }
  catch (const BoolError& e) { r.why = std::string("BoolError ") + e.stage + ": " + e.what(); }
  r.sec = turnNow() - t0; r.second = nssi_detail::ssiTurnSecond() - before; return r;
}
// the two ways for one pair. Returns 0: refused both ways, 1: the first round ended, 2: the second round was needed.
static int turnBoth(const std::string& name, const BezierPatch& P, const BezierPatch& Q_, const SsiOptions& opt, double& secOld, double& secNew, const std::function<double(const V3&)>& offCurve = nullptr) {
  const TurnRan o = turnRun(P, Q_, opt, false), n = turnRun(P, Q_, opt, true); secOld += o.sec; secNew += n.sec;
  bool good = o.ok == n.ok;
  if (good && !o.ok) good = o.why == n.why;
  if (good && o.ok) {
    if (o.second == 0 && n.second == 0) good = sameResultB(o.I, n.I);  // (nothing of the second round was used: nothing may differ)
    else {
      std::vector<SsiNode> so, sn; for (const SsiNode& x : o.I.nodes) if (x.kind == 0) so.push_back(x); for (const SsiNode& x : n.I.nodes) if (x.kind == 0) sn.push_back(x);
      good = so.size() == sn.size(); for (size_t i = 0; good && i < so.size(); ++i) good = sameNodeB(so[i], sn[i]);
      good = good && o.I.curves.size() == n.I.curves.size() && same(shapeOf(o.I), shapeOf(n.I)) && worstSample(P, Q_, o.I) < 1e-8 && worstSample(P, Q_, n.I) < 1e-8;
      // (the turning points of the new way are points of the curve: each in a box with one root, on both patches)
      for (const SsiNode& x : n.I.nodes) if (x.kind == 1) {
        const V3 a = P.eval(Q::fromDouble(0.5 * (x.x[0].lo + x.x[0].hi)), Q::fromDouble(0.5 * (x.x[1].lo + x.x[1].hi))), b = Q_.eval(Q::fromDouble(0.5 * (x.x[2].lo + x.x[2].hi)), Q::fromDouble(0.5 * (x.x[3].lo + x.x[3].hi)));
        for (int k = 0; k < 3; ++k) if (std::fabs((a[k] - b[k]).toDouble()) > 1e-8) good = false;
        for (int k = 0; k < 4; ++k) if (!(x.unique[k].lo <= x.x[k].lo && x.x[k].hi <= x.unique[k].hi)) good = false;
      }
    }
    if (offCurve) for (const PatchIntersection* I : {&o.I, &n.I}) for (const SsiCurve& c : I->curves) for (const auto& s : c.samples) if (std::fabs(offCurve(P.eval(Q::fromDouble(s[0]), Q::fromDouble(s[1])))) > 1e-8) good = false;
  }
  CHECK(good);
  if (!good) std::printf("    %s: the old order %s (%zu curves, %zu nodes, second round %lld), the new %s (%zu curves, %zu nodes, second round %lld)\n", name.c_str(), o.ok ? "ended" : o.why.c_str(), o.I.curves.size(), o.I.nodes.size(), o.second, n.ok ? "ended" : n.why.c_str(), n.I.curves.size(), n.I.nodes.size(), n.second);
  CHECK((o.second > 0) == (n.second > 0));  // (the first round is the same either way)
  return !o.ok ? 0 : o.second > 0 ? 2 : 1;
}
static void testTurnOrder() {
  std::printf("[the turning points: a search that goes on where it stopped, and the order of the second round]\n");
  const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));
  static const double general[2][4] = {{1.0, 0.618034, -0.414214, 0.271828}, {0.301030, -1.0, 0.577216, 0.693147}};  // (as intersectPatchesIn has them)
  const BezierPatch bump = patch(2, 2, {v3(q(0), q(0), q(0)), v3(q(0), q(1, 2), q(0)), v3(q(0), q(1), q(0)), v3(q(1, 2), q(0), q(0)), v3(q(1, 2), q(1, 2), q(3)), v3(q(1, 2), q(1), q(0)),
                                        v3(q(1), q(0), q(0)), v3(q(1), q(1, 2), q(0)), v3(q(1), q(1), q(0))});
  auto flatAt = [&](const Q& z) { return patch(1, 1, {v3(q(-1), q(-1), z), v3(q(-1), q(2), z), v3(q(2), q(-1), z), v3(q(2), q(2), z)}); };
  const std::vector<BezierPatch> tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ).patches;
  // (a cylinder about the axis of the torus: the two share circles - the configuration of a rounded edge of a real
  //  part, a torus and the auxiliary surface through the circle along which it touches its neighbour)
  //  - at three radii: the nearer to the outside of the torus (5/2), the flatter the two cross)
  const Q coaxR[3] = {q(9, 4), q(62, 25), q(249, 100)};
  const std::vector<BezierPatch> thin = revolve(polyline({v3(q(1, 3), q(0), q(-3)), v3(q(1, 3), q(0), q(3))}), v3(q(2), q(1, 7), q(1, 9)), v3(q(2), q(1), q(2))).patches();
  struct Pair { std::string name; BezierPatch P, Q_; };
  std::vector<Pair> pairs;
  pairs.push_back({"bump, plane below its top", bump, flatAt(q(1, 2))});
  pairs.push_back({"bump, a slanted plane", bump, patch(1, 1, {v3(q(-1), q(-1), q(1, 8)), v3(q(-1), q(2), q(3, 8)), v3(q(2), q(-1), q(5, 8)), v3(q(2), q(2), q(7, 8))})});
  pairs.push_back({"bump, the plane that touches it (refused)", bump, flatAt(q(3, 4))});
  pairs.push_back({"bump and itself (refused)", bump, bump});
  std::vector<double> coaxRho;  // (per pair: the radius of its cylinder; 0: another pair)
  for (int rk = 0; rk < 3; ++rk) {
    const std::vector<BezierPatch> coax = revolve(polyline({v3(coaxR[rk], q(0), q(-1, 5)), v3(coaxR[rk], q(0), q(4, 5))}), O, EZ).patches(); int taken = 0;
    for (size_t a = 0; a < tor.size() && taken < 2; ++a) for (size_t b = 0; b < coax.size() && taken < 2; ++b) {
      SsiOptions o; TurnRan r = turnRun(tor[a], coax[b], o, true); if (!r.ok || r.I.curves.empty()) continue;
      coaxRho.resize(pairs.size(), 0.0); coaxRho.push_back(coaxR[rk].toDouble()); ++taken;
      pairs.push_back({"a patch of a torus and one of a cylinder about its axis, radius " + std::to_string(coaxR[rk].toDouble()) + ": " + std::to_string(a) + " " + std::to_string(b), tor[a], coax[b]});
    }
  }
  // (and the pair that was measured: a thin strip of a torus and a patch of the cylinder about its axis through a
  //  circle of the strip, as the reader of tangent edges made them for a rounded edge of a real part - the numbers are
  //  homogeneous, as they were. Until 2026-12-11 the second round took 1.3 million boxes for it.)
  { auto hom = [&](int du, int dv, const std::vector<V3>& h, const std::vector<Q>& w) { std::vector<V3> p; for (size_t i = 0; i < h.size(); ++i) p.push_back(h[i] * (q(1) / w[i])); return patch(du, dv, p, w); };
    const BezierPatch strip = hom(2, 2, {v3(q(128466723LL, 6770000000LL), q(-9147429LL, 423125000LL), q(-19830938301LL, 1399467500000LL)), v3(q(-17892141LL, 6770000000LL), q(-274825587LL, 6770000000LL), q(-19830938301LL, 1399467500000LL)), v3(q(-9147429LL, 211562500LL), q(-128466723LL, 3385000000LL), q(-19830938301LL, 699733750000LL)),
                                         v3(q(637796159LL, 33850000000LL), q(-45414057LL, 2115625000LL), q(-5011054287LL, 349866875000LL)), v3(q(-88828753LL, 33850000000LL), q(-1364421071LL, 33850000000LL), q(-5011054287LL, 349866875000LL)), v3(q(-45414057LL, 1057812500LL), q(-637796159LL, 16925000000LL), q(-5011054287LL, 174933437500LL)),
                                         v3(q(634393067LL, 16925000000LL), q(-45171741LL, 1057812500LL), q(-2469980669LL, 87466718750LL)), v3(q(-88354789LL, 16925000000LL), q(-1357140923LL, 16925000000LL), q(-2469980669LL, 87466718750LL)), v3(q(-45171741LL, 528906250LL), q(-634393067LL, 8462500000LL), q(-2469980669LL, 43733359375LL))},
                                  {q(1), q(1), q(2), q(1), q(1), q(2), q(2), q(2), q(4)});
    const BezierPatch around = hom(2, 1, {v3(q(1920797403LL, 105850000000LL), q(-292712013LL, 13231250000LL), q(-1277001LL, 286610944LL)), v3(q(1920797403LL, 105850000000LL), q(-292712013LL, 13231250000LL), q(-6874871LL, 286610944LL)), v3(q(-420898701LL, 105850000000LL), q(-4262493507LL, 105850000000LL), q(-1277001LL, 286610944LL)),
                                          v3(q(-420898701LL, 105850000000LL), q(-4262493507LL, 105850000000LL), q(-6874871LL, 286610944LL)), v3(q(-292712013LL, 6615625000LL), q(-1920797403LL, 52925000000LL), q(-1277001LL, 143305472LL)), v3(q(-292712013LL, 6615625000LL), q(-1920797403LL, 52925000000LL), q(-6874871LL, 143305472LL))},
                                   {q(1), q(1), q(1), q(1), q(2), q(2)});
    const V3 c0 = around.eval(q(0), q(0)); coaxRho.resize(pairs.size(), 0.0); coaxRho.push_back(std::sqrt((c0[0] * c0[0] + c0[1] * c0[1]).toDouble()));
    pairs.push_back({"a strip of a torus and the cylinder about its axis (a real part)", strip, around}); }
  const size_t realPair = pairs.size() - 1;
  coaxRho.resize(pairs.size() + 8, 0.0);
  { int taken = 0; for (size_t a = 0; a < tor.size() && taken < 4; ++a) for (size_t b = 0; b < thin.size() && taken < 4; ++b) {
      TurnRan r = turnRun(tor[a], thin[b], SsiOptions(), true); if (!r.ok || r.I.curves.empty()) continue;
      pairs.push_back({"a patch of a torus and one of a slanted cylinder " + std::to_string(taken), tor[a], thin[b]}); ++taken; } }

  // ---- 1. a search stopped at a budget and continued: the search made in one go, bit for bit - and the search as it was
  { int searches = 0, stopped = 0, refusedHere = 0, rootsSeen = 0;
    auto sameRoots = [](const std::vector<nssi_detail::Root>& a, const std::vector<nssi_detail::Root>& b) {
      if (a.size() != b.size()) return false;
      for (size_t i = 0; i < a.size(); ++i) for (int k = 0; k < 4; ++k) if (a[i].x[k].lo != b[i].x[k].lo || a[i].x[k].hi != b[i].x[k].hi || a[i].unique[k].lo != b[i].unique[k].lo || a[i].unique[k].hi != b[i].unique[k].hi) return false;
      return true; };
    for (size_t pi = 0; pi < pairs.size(); pi += pi < 4 ? 1 : 3) {
      const Pair& pr = pairs[pi]; const nssi_detail::PairFrame fr = nssi_detail::pairFrame(pr.P, pr.Q_);
      const nssi_detail::IPatch P = nssi_detail::prepare(pr.P, &fr), Q_ = nssi_detail::prepare(pr.Q_, &fr);
      const nssi_detail::Z unit{0.0, 1.0}; const nssi_detail::Z X0[4] = {unit, unit, unit, unit};
      for (int k = 0; k < 6; ++k) for (int whole : {6000, 40000}) {
        nssi_detail::System S; S.P = &P; S.Q_ = &Q_; S.n = 4; S.turn = true; for (int a = 0; a < 4; ++a) S.cov[a] = k < 4 ? (a == k ? 1.0 : 0.0) : general[k - 4][a];
        SsiOptions opt;
        // (in one go)
        nssi_detail::Search one; one.start(S, X0, opt, nullptr); bool okOne = true; std::string whyOne;
        try { one.run(whole); } catch (const ncut_detail::Unsupported& e) { okOne = false; whyOne = e.what(); }
        // (as it was: every box from nothing, the budget counted as before)
        int totalPlain = 0; bool okPlain = true; std::string whyPlain; std::vector<nssi_detail::Root> plain;
        { const bool was = nssi_detail::ssiPlainEval(); nssi_detail::ssiPlainEval() = true;
          try { plain = nssi_detail::solveAll(S, X0, opt, totalPlain, whole); } catch (const ncut_detail::Unsupported& e) { okPlain = false; whyPlain = e.what(); }
          nssi_detail::ssiPlainEval() = was; }
        CHECK(okOne == okPlain && whyOne == whyPlain && totalPlain == one.boxes + (one.ranOut ? 1 : 0)); if (okOne) CHECK(sameRoots(one.roots, plain));
        // (through solveAll as it is: the same count)
        { int total = 0; bool okNow = true; std::string whyNow; std::vector<nssi_detail::Root> now;
          try { now = nssi_detail::solveAll(S, X0, opt, total, whole); } catch (const ncut_detail::Unsupported& e) { okNow = false; whyNow = e.what(); }
          CHECK(okNow == okPlain && whyNow == whyPlain && total == totalPlain); if (okNow) CHECK(sameRoots(now, plain)); }
        // (stopped again and again, and continued)
        nssi_detail::Search many; many.start(S, X0, opt, nullptr); bool okMany = true, over = false; std::string whyMany; double leftBefore = 1.0; bool leftFalls = true;
        CHECK(many.left() == 1.0);
        for (int b : {1, 2, 17, 300, whole / 16, whole / 3, whole}) {
          if (over) break;
          try { many.run(b); over = true; }
          catch (const ncut_detail::Unsupported& e) { if (!many.ranOut) { over = true; okMany = false; whyMany = e.what(); } else { ++stopped; CHECK(many.boxes == b); if (b == whole) { okMany = false; whyMany = e.what(); } } }
          if (many.ranOut) { const double l = many.left(); if (!(l <= leftBefore) || !(l > 0)) leftFalls = false; leftBefore = l; }
        }
        CHECK(leftFalls);
        CHECK(okMany == okOne && whyMany == whyOne && many.boxes == one.boxes && many.ranOut == one.ranOut); if (okOne) { CHECK(sameRoots(many.roots, one.roots)); CHECK(many.left() == 0.0); rootsSeen += (int)one.roots.size(); } else ++refusedHere;
        ++searches;
      }
    }
    std::printf("  %d searches for turning points (six functions, two budgets), stopped and continued %d times: the same roots in the same boxes as in one go and as the search was (%d ended with %d roots in all, %d refused)\n", searches, stopped, searches - refusedHere, rootsSeen, refusedHere);
    CHECK(searches >= 60); CHECK(stopped >= 200); CHECK(refusedHere >= 6); CHECK(rootsSeen >= 6);
  }

  // ---- 2. the two orders of the second round, pair by pair
  { int first = 0, second = 0, refusedHere = 0, coaxSecond = 0; double secOld = 0, secNew = 0, coaxOld = 0, coaxNew = 0;
    // (known: the curve of the torus and the cylinder of radius rho about its axis is the circle of radius rho at the height +-sqrt(1/4 - (rho - 2)^2))
    for (size_t pi = 0; pi < pairs.size(); ++pi) {
      const Pair& pr = pairs[pi]; const double rho = coaxRho[pi]; const bool isCoax = rho > 0;
      const bool real = pi == realPair;  // (the real pair: the circle of the cylinder's radius; its height is not asked)
      auto offCircle = [rho, real](const V3& X) { const double x = X[0].toDouble(), y = X[1].toDouble(), z = X[2].toDouble(); return real ? std::fabs(x * x + y * y - rho * rho) / (rho * rho) : std::max(std::fabs(x * x + y * y - rho * rho), std::fabs(z * z - (0.25 - (rho - 2) * (rho - 2)))); };
      for (int turn : {-1, 1, 2}) {
        SsiOptions opt; opt.turnCoord = turn; double so = 0, sn = 0;
        const int r = turnBoth(pr.name + " (turn " + std::to_string(turn) + ")", pr.P, pr.Q_, opt, so, sn, isCoax ? std::function<double(const V3&)>(offCircle) : nullptr);
        secOld += so; secNew += sn; if (r == 0) ++refusedHere; else if (r == 1) ++first; else { ++second; if (isCoax) { ++coaxSecond; coaxOld += so; coaxNew += sn; } }
        if (r == 2 && real) { CHECK(sn < so); std::printf("  the strip of a torus and the cylinder about its axis: the old order %.2f s, the new %.2f s\n", so, sn); }
        if ((isCoax && turn > 0) || real) break;  // (the circles: with the default, and with one coordinate first; the real pair: the default)
      }
    }
    std::printf("  %zu pairs: %d times the first round ended (bit for bit the same), %d times the second was needed (the same curves), %d refused (the same words); the old order %.2f s, the new %.2f s\n", pairs.size(), first, second, refusedHere, secOld, secNew);
    (void)coaxOld; (void)coaxNew;
    CHECK(first >= 6); CHECK(refusedHere >= 4); CHECK(coaxSecond >= 1);
  }
  // ---- 3. small budgets (the first round ends for few pairs, the second for some, none for others): wavy sheets across a quarter cylinder, graphs
  { int first = 0, second = 0, refusedHere = 0; double secOld = 0, secNew = 0;
    const std::vector<Q> w{q(1), q(1), q(1), q(1), q(2), q(2)};
    const BezierPatch cz = patch(2, 1, {v3(q(1), q(0), q(-1)), v3(q(1), q(0), q(2)), v3(q(1), q(1), q(-1)), v3(q(1), q(1), q(2)), v3(q(0), q(1), q(-1)), v3(q(0), q(1), q(2))}, w);
    std::mt19937 rng(20261213); std::uniform_int_distribution<int> J(-12, 12), H(-32, 32);
    auto tally = [&](int r) { if (r == 0) ++refusedHere; else if (r == 1) ++first; else ++second; };
    for (int it = 0; it < 10; ++it) { std::vector<V3> p;
      for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { const int a = J(rng); const int b = J(rng); const int c = J(rng);
        const Q r = q(7, 10) + q(a, 48), along = q(-1, 5) + q(i, 5) + q(b, 256), up = q(1, 5) + q(3 * j, 10) + q(c, 256);
        p.push_back(v3(r * q(7, 10) - along * q(7, 10) + q(21, 100), r * q(7, 10) + along * q(7, 10) + q(21, 100), up)); }
      for (int budget : {400, 1600, 6400}) { SsiOptions opt; opt.maxBoxes = budget; tally(turnBoth("a wavy sheet and a quarter cylinder " + std::to_string(it) + ", budget " + std::to_string(budget), patch(2, 2, p), cz, opt, secOld, secNew)); } }
    for (int it = 0; it < 6; ++it) { std::vector<Q> zp, zq; for (int k = 0; k < 16; ++k) { const int a = H(rng); zp.push_back(q(a, 64)); } for (int k = 0; k < 16; ++k) { const int a = H(rng); zq.push_back(q(a, 64)); }
      for (int budget : {800, 3200, 12800}) { SsiOptions opt; opt.maxBoxes = budget; tally(turnBoth("two bicubic graphs " + std::to_string(it) + ", budget " + std::to_string(budget), graph(q(0), q(1), q(0), q(1), zp), graph(q(-1, 4), q(5, 4), q(-1, 4), q(5, 4), zq), opt, secOld, secNew)); } }
    std::printf("  random pairs with small budgets: %d times the first round ended, %d times the second was needed, %d refused; the old order %.2f s, the new %.2f s\n", first, second, refusedHere, secOld, secNew);
    CHECK(first >= 5); CHECK(second >= 5);
  }
}
