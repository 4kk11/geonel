// ---------------------------------------------------------------- the searches made sooner (2026-12-11): the same answers to the last bit
// Four things make intersectPatches and triplePoints faster without changing what they return, and each has its switch
// or its plain counterpart, so that both ways can be asked and compared here:
//   1. the searches (solveAll, triplePoints) keep, for the halves of a box, what the box found for the patches whose
//      intervals the halving does not change, and compute G alone where only G is read - nssi_detail::ssiPlainEval()
//      turns that off (the search as it was);
//   2. what the two complete searches of a pair found is kept with the result (PatchIntersection::front) and taken by
//      a later call for the same two patches (SsiOptions::known) - nssi_detail::ssiKeepFront() turns that off;
//   3. a front says that the searches with the frame of the pair refused: they are not made again;
//   4. sidePoints: the points of the curve on one side, without the rest of intersectPatches.
// Compared bit for bit: every field of every node, every curve with its samples, the work counted - or the words of
// the refusal.
static bool sameIvB(const Iv& a, const Iv& b) { return a.lo == b.lo && a.hi == b.hi; }
static bool sameNodeB(const SsiNode& a, const SsiNode& b) {
  if (a.kind != b.kind || a.coord != b.coord || a.side != b.side || a.coord2 != b.coord2 || a.side2 != b.side2 || a.cross != b.cross || a.seam != b.seam || a.seamEnd != b.seamEnd || a.exact != b.exact || a.onP != b.onP || a.onQ != b.onQ) return false;
  for (int k = 0; k < 4; ++k) if (!sameIvB(a.x[k], b.x[k]) || !sameIvB(a.unique[k], b.unique[k])) return false;
  return !a.exact || isZero(a.X - b.X);
}
static bool sameCurveB(const SsiCurve& a, const SsiCurve& b) {
  return a.closed == b.closed && a.nodes == b.nodes && a.along == b.along && a.nodeSample == b.nodeSample && a.samples == b.samples && a.seam == b.seam && a.seamOf == b.seamOf && a.seamSide == b.seamSide && a.seamSign == b.seamSign &&
         a.shadow == b.shadow && a.touching == b.touching && a.dense == b.dense;
}
static bool sameResultB(const PatchIntersection& a, const PatchIntersection& b) {
  if (a.nodes.size() != b.nodes.size() || a.curves.size() != b.curves.size() || a.tubes != b.tubes || a.boxes != b.boxes) return false;
  for (size_t n = 0; n < a.nodes.size(); ++n) if (!sameNodeB(a.nodes[n], b.nodes[n])) return false;
  for (size_t c = 0; c < a.curves.size(); ++c) if (!sameCurveB(a.curves[c], b.curves[c])) return false;
  return true;
}
struct SsiWay {  // (the two switches for one call, put back afterwards)
  bool plainWas, keepWas;
  SsiWay(bool plain, bool keep) : plainWas(nssi_detail::ssiPlainEval()), keepWas(nssi_detail::ssiKeepFront()) { nssi_detail::ssiPlainEval() = plain; nssi_detail::ssiKeepFront() = keep; }
  ~SsiWay() { nssi_detail::ssiPlainEval() = plainWas; nssi_detail::ssiKeepFront() = keepWas; }
};
struct Ran { bool ok = false; std::string why; PatchIntersection I; double sec = 0; };
static Ran runPair(const BezierPatch& P, const BezierPatch& Q_, const SsiOptions& opt, bool plain, bool keep, int frame = -1) {  // frame: -1 intersectPatches; 0 / 1: intersectPatchesIn without / with the frame of the pair
  Ran r; const SsiWay way(plain, keep); const auto t0 = std::chrono::steady_clock::now();
  try { r.I = frame < 0 ? intersectPatches(P, Q_, opt) : intersectPatchesIn(P, Q_, opt, frame ? nssi_detail::pairFrame(P, Q_) : nssi_detail::PairFrame()); r.ok = true; }
  catch (const ncut_detail::Unsupported& e) { r.why = e.what(); }
  catch (const BoolError& e) { r.why = std::string("BoolError ") + e.stage + ": " + e.what(); }
  r.sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); return r;
}
static bool sameRan(const Ran& a, const Ran& b) { return a.ok == b.ok && (a.ok ? sameResultB(a.I, b.I) : a.why == b.why); }
static bool sameTriples(const std::vector<TriplePoint>& a, const std::vector<TriplePoint>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i) for (int k = 0; k < 6; ++k) if (!sameIvB(a[i].x[k], b[i].x[k]) || !sameIvB(a[i].unique[k], b[i].unique[k])) return false;
  return true;
}
struct RanT { bool ok = false; std::string why; std::vector<TriplePoint> t; int boxes = -1; double sec = 0; };
static RanT runTriple(const BezierPatch& A, const BezierPatch& B, const BezierPatch& C, bool plain) {
  RanT r; const SsiWay way(plain, true); const auto t0 = std::chrono::steady_clock::now();
  try { r.t = triplePoints(A, B, C, SsiOptions(), &r.boxes); r.ok = true; } catch (const ncut_detail::Unsupported& e) { r.why = e.what(); }
  r.sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); return r;
}
// points on the curves of a pair for SsiOptions::extraNodes: where a third patch - a plane through a sample of a curve -
// meets both (triplePoints: each proved, each in its box), as tb.hpp gives the vertices of a solid to its curves
static std::vector<SsiNode> extrasOf(const BezierPatch& P, const BezierPatch& Q_, const PatchIntersection& I) {
  std::vector<SsiNode> out;
  for (const SsiCurve& c : I.curves) {
    if (c.seam >= 0 || c.samples.size() < 3) continue;
    const auto& s = c.samples[c.samples.size() / 2]; const V3 X = P.eval(Q::fromDouble(s[0]), Q::fromDouble(s[1]));
    for (int ax = 0; ax < 3 && out.empty(); ++ax) {
      const Q at = Q(BigInt(std::llround(X[ax].toDouble() * 4096)), BigInt(4096)); V3 o(q(0), q(0), q(0)), e1(q(0), q(0), q(0)), e2(q(0), q(0), q(0)); o[ax] = at; e1[(ax + 1) % 3] = q(64); e2[(ax + 2) % 3] = q(64);
      const BezierPatch plane = patch(1, 1, {o - e1 - e2, o - e1 + e2 * q(33, 32), o + e1 * q(31, 32) - e2, o + e1 * q(31, 32) + e2 * q(33, 32)});
      std::vector<TriplePoint> tp; try { tp = triplePoints(P, Q_, plane); } catch (const ncut_detail::Unsupported&) { continue; }
      // (a point of the plane on the curve; not one that is as near to a node of the curve as its box is wide)
      for (const TriplePoint& t : tp) { SsiNode n; n.kind = 2; n.coord = 100 + (int)out.size(); bool clear = true;
        for (int k = 0; k < 4; ++k) { n.x[k] = t.x[k]; n.unique[k] = t.unique[k]; }
        for (const SsiNode& o2 : I.nodes) { bool meet = true; for (int k = 0; k < 4; ++k) if (n.unique[k].hi < o2.x[k].lo || o2.x[k].hi < n.unique[k].lo) meet = false; if (meet) clear = false; }
        for (const SsiNode& o2 : out) { bool meet = true; for (int k = 0; k < 4; ++k) if (n.unique[k].hi < o2.unique[k].lo || o2.unique[k].hi < n.unique[k].lo) meet = false; if (meet) clear = false; }
        if (clear) out.push_back(n); }
    }
    if (!out.empty()) break;
  }
  return out;
}
static void testSameAnswers() {
  std::printf("[the searches made sooner: the same answers bit for bit, with and without each of them]\n");
  const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));
  struct Pair { std::string name; BezierPatch P, Q_; };
  std::vector<Pair> pairs;
  const BezierPatch bump = patch(2, 2, {v3(q(0), q(0), q(0)), v3(q(0), q(1, 2), q(0)), v3(q(0), q(1), q(0)), v3(q(1, 2), q(0), q(0)), v3(q(1, 2), q(1, 2), q(3)), v3(q(1, 2), q(1), q(0)),
                                        v3(q(1), q(0), q(0)), v3(q(1), q(1, 2), q(0)), v3(q(1), q(1), q(0))});
  auto flatAt = [&](const Q& z) { return patch(1, 1, {v3(q(-1), q(-1), z), v3(q(-1), q(2), z), v3(q(2), q(-1), z), v3(q(2), q(2), z)}); };
  // ---- known curves, and the configurations that are refused (touching, an edge in the other patch, a corner on the curve)
  pairs.push_back({"bump, plane below its top (a closed curve)", bump, flatAt(q(1, 2))});
  pairs.push_back({"bump, a wall (u constant)", bump, patch(1, 1, {v3(q(3, 10), q(-1), q(-1)), v3(q(3, 10), q(-1), q(2)), v3(q(3, 10), q(2), q(-1)), v3(q(3, 10), q(2), q(2))})});
  pairs.push_back({"bump, a slanted plane", bump, patch(1, 1, {v3(q(-1), q(-1), q(1, 8)), v3(q(-1), q(2), q(3, 8)), v3(q(2), q(-1), q(5, 8)), v3(q(2), q(2), q(7, 8))})});
  pairs.push_back({"bump, the plane that touches it (refused)", bump, flatAt(q(3, 4))});
  pairs.push_back({"bump, the plane of its sides (refused)", bump, flatAt(q(0))});
  pairs.push_back({"bump and itself (refused)", bump, bump});
  { const BezierPatch A = patch(1, 1, {v3(q(0), q(0), q(0)), v3(q(0), q(1), q(0)), v3(q(1), q(0), q(0)), v3(q(1), q(1), q(0))});
    pairs.push_back({"two planes", A, patch(1, 1, {v3(q(1, 2), q(1, 2), q(-1)), v3(q(1, 2), q(1, 2), q(1)), v3(q(2), q(1), q(-1)), v3(q(2), q(1), q(1))})});
    pairs.push_back({"two planes, a corner on the curve (refused)", A, patch(1, 1, {v3(q(0), q(0), q(-1)), v3(q(0), q(0), q(1)), v3(q(2), q(1), q(-1)), v3(q(2), q(1), q(1))})});
    // (the curve ends where a side of the one crosses a side of the other: the crossing of two edges is asked for)
    pairs.push_back({"two planes, two edges cross on the curve", A, patch(1, 1, {v3(q(1, 2), q(-1), q(-1)), v3(q(1, 2), q(-1), q(1)), v3(q(1, 2), q(1), q(-1)), v3(q(1, 2), q(1), q(1))})});
    pairs.push_back({"the same, the other first", patch(1, 1, {v3(q(1, 2), q(-1), q(-1)), v3(q(1, 2), q(-1), q(1)), v3(q(1, 2), q(1), q(-1)), v3(q(1, 2), q(1), q(1))}), A}); }
  // ---- a quarter cylinder (rational): wavy sheets across it, and planes that hold one of its rulings (an edge on the other patch)
  const std::vector<Q> w{q(1), q(1), q(1), q(1), q(2), q(2)};
  { const BezierPatch cz = patch(2, 1, {v3(q(1), q(0), q(-1)), v3(q(1), q(0), q(2)), v3(q(1), q(1), q(-1)), v3(q(1), q(1), q(2)), v3(q(0), q(1), q(-1)), v3(q(0), q(1), q(2))}, w);
    std::mt19937 rng(20261211); std::uniform_int_distribution<int> J(-12, 12);
    for (int it = 0; it < 6; ++it) { std::vector<V3> p;
      for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { const int a = J(rng); const int b = J(rng); const int c = J(rng);
        const Q r = q(7, 10) + q(a, 48), along = q(-1, 5) + q(i, 5) + q(b, 256), up = q(1, 5) + q(3 * j, 10) + q(c, 256);
        p.push_back(v3(r * q(7, 10) - along * q(7, 10) + q(21, 100), r * q(7, 10) + along * q(7, 10) + q(21, 100), up)); }
      pairs.push_back({"a wavy sheet and a quarter cylinder " + std::to_string(it), patch(2, 2, p), cz}); if (it % 2) pairs.push_back({"the same, the cylinder first " + std::to_string(it), cz, patch(2, 2, p)}); } }
  { const BezierPatch cz = patch(2, 1, {v3(q(1), q(0), q(0)), v3(q(1), q(0), q(1)), v3(q(1), q(1), q(0)), v3(q(1), q(1), q(1)), v3(q(0), q(1), q(0)), v3(q(0), q(1), q(1))}, w);
    auto planeY0 = [&](const Q& x0, const Q& x1, const Q& z0, const Q& z1) { return patch(1, 1, {v3(x0, q(0), z0), v3(x0, q(0), z1), v3(x1, q(0), z0), v3(x1, q(0), z1)}); };
    pairs.push_back({"a ruling of a cylinder on a plane", cz, planeY0(q(0), q(2), q(-1), q(2))}); pairs.push_back({"the same, the plane first", planeY0(q(0), q(2), q(-1), q(2)), cz});
    pairs.push_back({"a ruling on a plane that ends on it", cz, planeY0(q(0), q(2), q(1, 4), q(3, 4))}); }
  // ---- bicubic graphs
  { std::mt19937 rng(20261212); std::uniform_int_distribution<int> H(-32, 32);
    for (int it = 0; it < 4; ++it) { std::vector<Q> zp, zq; for (int k = 0; k < 16; ++k) { const int a = H(rng); zp.push_back(q(a, 64)); } for (int k = 0; k < 16; ++k) { const int a = H(rng); zq.push_back(q(a, 64)); }
      pairs.push_back({"two bicubic graphs " + std::to_string(it), graph(q(0), q(1), q(0), q(1), zp), graph(q(-1, 4), q(5, 4), q(-1, 4), q(5, 4), zq)}); } }
  // ---- a torus and a slanted cylinder, patch by patch (rational, degrees 2 x 2 and 2 x 1: the pairs a rounded edge of a real part is made of)
  const std::vector<BezierPatch> tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ).patches;
  const std::vector<BezierPatch> thin = revolve(polyline({v3(q(1, 3), q(0), q(-3)), v3(q(1, 3), q(0), q(3))}), v3(q(2), q(1, 7), q(1, 9)), v3(q(2), q(1), q(2))).patches();
  { int taken = 0; for (size_t a = 0; a < tor.size() && taken < 6; ++a) for (size_t b = 0; b < thin.size() && taken < 6; ++b) {
      Ran r = runPair(tor[a], thin[b], SsiOptions(), false, true); if (!r.ok || r.I.curves.empty()) continue;
      pairs.push_back({"a patch of a torus and one of a slanted cylinder " + std::to_string(taken), tor[a], thin[b]}); ++taken; } }

  int okPairs = 0, refusedPairs = 0, withExtras = 0, sidesTold = 0, sidesAsked = 0, gaveUpTried = 0; double secPlain = 0, secNew = 0, secAgainPlain = 0, secAgainKept = 0;
  std::shared_ptr<const SsiFront> other;  // (the front of the pair before: a front of other patches)
  for (const Pair& pr : pairs) {
    for (int turn : {-1, 1}) {
      SsiOptions opt; opt.turnCoord = turn;
      // 1. the search as it was, and the search as it is
      const Ran plain = runPair(pr.P, pr.Q_, opt, true, false), now = runPair(pr.P, pr.Q_, opt, false, false), kept = runPair(pr.P, pr.Q_, opt, false, true);
      secPlain += plain.sec; secNew += now.sec;
      const bool same1 = sameRan(plain, now) && sameRan(plain, kept); CHECK(same1);
      if (!same1) std::printf("    %s (turn %d): the search as it was %s, as it is %s\n", pr.name.c_str(), turn, plain.ok ? "ended" : plain.why.c_str(), now.ok ? "ended" : now.why.c_str());
      if (turn < 0) { if (plain.ok) ++okPairs; else ++refusedPairs; }
      if (!kept.ok) continue;
      // 2. asked again, with points on the curve: with what the first call found, and from nothing
      CHECK((bool)kept.I.front);
      const std::vector<SsiNode> extras = extrasOf(pr.P, pr.Q_, kept.I);
      SsiOptions again = opt; again.extraNodes = extras; SsiOptions with = again; with.known = kept.I.front;
      const long long before = nssi_detail::ssiFrontTaken();
      const Ran fromNothingPlain = runPair(pr.P, pr.Q_, again, true, false), fromNothing = runPair(pr.P, pr.Q_, again, false, false), fromFront = runPair(pr.P, pr.Q_, with, false, true);
      secAgainPlain += fromNothing.sec; secAgainKept += fromFront.sec;
      CHECK(sameRan(fromNothingPlain, fromNothing)); CHECK(sameRan(fromNothing, fromFront)); CHECK(nssi_detail::ssiFrontTaken() > before);
      if (!extras.empty() && fromFront.ok) { ++withExtras; int twos = 0; for (const SsiNode& n : fromFront.I.nodes) twos += n.kind == 2; CHECK(twos == (int)extras.size()); }
      { // ... the switch off: the front given is not taken, and the answer is the same
        const long long b2 = nssi_detail::ssiFrontTaken(); const Ran off = runPair(pr.P, pr.Q_, with, false, false); CHECK(sameRan(fromNothing, off)); CHECK(nssi_detail::ssiFrontTaken() == b2); }
      { // ... a front of two other patches, and one of other options: compared, found not to fit, ignored
        const long long b2 = nssi_detail::ssiFrontTaken();
        if (other) { SsiOptions wrong = again; wrong.known = other; CHECK(sameRan(fromNothing, runPair(pr.P, pr.Q_, wrong, false, true))); }
        SsiOptions tight = again; tight.maxBoxes = 399999; const Ran t0 = runPair(pr.P, pr.Q_, tight, false, false); tight.known = kept.I.front; CHECK(sameRan(t0, runPair(pr.P, pr.Q_, tight, false, true)));
        SsiOptions otherTurn = again; otherTurn.turnCoord = turn < 0 ? 2 : -1; const Ran t1 = runPair(pr.P, pr.Q_, otherTurn, false, false); otherTurn.known = kept.I.front; CHECK(sameRan(t1, runPair(pr.P, pr.Q_, otherTurn, false, true)));
        CHECK(nssi_detail::ssiFrontTaken() == b2); }
      { // ... a caller with crossings of its own is given a front made with crossings computed here only if none were asked for
        const SsiFront& F = *kept.I.front; const int part = F.part[0].have ? 0 : 1; SsiOptions own = with; int asked = 0;
        own.edgeCrossings = [&](int sP, int sQ) { ++asked; return edgeCrossings(nsolid_detail::side(pr.P, sP), nsolid_detail::side(pr.Q_, sQ)); };
        const long long b2 = nssi_detail::ssiFrontTaken(); const Ran r = runPair(pr.P, pr.Q_, own, false, true);
        CHECK(F.part[part].local ? (nssi_detail::ssiFrontTaken() == b2 && asked > 0) : (nssi_detail::ssiFrontTaken() > b2 && asked == 0));
        SsiOptions ownNothing = again; ownNothing.edgeCrossings = own.edgeCrossings; CHECK(sameRan(r, runPair(pr.P, pr.Q_, ownNothing, false, false)));
        if (F.part[part].local) CHECK(!r.ok || !r.I.front || r.I.front == kept.I.front);  // (and such a call keeps nothing of its own: the crossings were the caller's)
      }
      // 3. a front that says "with the frame the searches refused": the call goes on without the frame at once, as a call does that finds it out
      if (nssi_detail::pairFrame(pr.P, pr.Q_).on) {
        const Ran bare = runPair(pr.P, pr.Q_, again, false, false, 0);
        std::shared_ptr<SsiFront> F = std::make_shared<SsiFront>(*kept.I.front); F->part[0] = SsiFront::Part(); F->part[0].gaveUp = true; F->part[0].local = false; F->part[1] = SsiFront::Part();
        SsiOptions told = again; told.known = F; const Ran r = runPair(pr.P, pr.Q_, told, false, true); CHECK(sameRan(bare, r)); ++gaveUpTried;
        if (r.ok) { CHECK(r.I.front && r.I.front->part[0].gaveUp && r.I.front->part[1].have);
          told.known = r.I.front; const long long b2 = nssi_detail::ssiFrontTaken(); CHECK(sameRan(bare, runPair(pr.P, pr.Q_, told, false, true))); CHECK(nssi_detail::ssiFrontTaken() == b2 + 1); }
      }
      if (turn < 0) other = kept.I.front;
      // 4. the points on one side alone: the nodes intersectPatches has for that side, in the same boxes (the search with the frame of the pair)
      if (turn < 0) {
        const Ran framed = runPair(pr.P, pr.Q_, opt, false, false, 1);
        for (int k = 0; k < 4; ++k) for (int e = 0; e < 2; ++e) {
          std::vector<SsiNode> side, sidePlain; bool told, toldPlain;
          { const SsiWay way(false, true); told = sidePoints(pr.P, pr.Q_, k, e, opt, side); } { const SsiWay way(true, false); toldPlain = sidePoints(pr.P, pr.Q_, k, e, opt, sidePlain); }
          ++sidesAsked; bool good = told == toldPlain && side.size() == sidePlain.size(); for (size_t i = 0; good && i < side.size(); ++i) good = sameNodeB(side[i], sidePlain[i]);
          if (!told) { CHECK(good && side.empty()); continue; }
          ++sidesTold;
          if (framed.ok) { std::vector<SsiNode> want; for (const SsiNode& n : framed.I.nodes) { if (n.kind == 0 && n.coord == k && n.side == e) want.push_back(n); if (n.kind == 0 && n.coord2 == k && n.side2 == e) good = false; }
            good = good && want.size() == side.size(); for (size_t i = 0; good && i < side.size(); ++i) good = sameNodeB(side[i], want[i]) && want[i].coord2 < 0; }
          CHECK(good); if (!good) std::printf("    %s: the points on side %d = %d differ from those of intersectPatches\n", pr.name.c_str(), k, e);
        }
      }
    }
  }
  std::printf("  %zu pairs (%d with curves, %d refused), each with two choices of the turning points: the search as it was %.2f s, as it is %.2f s\n", pairs.size(), okPairs, refusedPairs, secPlain, secNew);
  std::printf("  asked again with points on the curve (%d times with points): from nothing %.2f s, with what the first call found %.2f s; %d fronts that say the frame refused\n", withExtras, secAgainPlain, secAgainKept, gaveUpTried);
  std::printf("  the points on one side alone: told for %d of %d sides\n", sidesTold, sidesAsked);
  CHECK(okPairs >= 20); CHECK(refusedPairs >= 4); CHECK(withExtras >= 20); CHECK(sidesTold >= 100); CHECK(gaveUpTried >= 20);

  // ---- whole surfaces: the fronts that intersectSurfaces leaves with its pairs (its own crossings of seams given to every pair)
  { const std::vector<BezierPatch> wall = revolve(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ).patches();
    const std::vector<BezierPatch> thinner = revolve(polyline({v3(q(1, 2), q(0), q(-3)), v3(q(1, 2), q(0), q(3))}), v3(q(1, 5), q(1, 7), q(1)), v3(q(2), q(1), q(2))).patches();
    int fronts = 0, taken = 0, pairsWithCurves = 0;
    for (const auto& AB : {std::make_pair(wall, thinner), std::make_pair(tor, thin), std::make_pair(wall, flatPatch(v3(q(1), q(1), q(5)), q(5), O))}) {
      SurfaceIntersection S; { const SsiWay way(false, true); S = intersectSurfaces(AB.first, AB.second); }
      SurfaceIntersection Splain; { const SsiWay way(true, false); Splain = intersectSurfaces(AB.first, AB.second); }
      CHECK(S.curves.size() == Splain.curves.size() && S.tubes == Splain.tubes && S.boxes == Splain.boxes && S.seamPoints == Splain.seamPoints);
      for (size_t a = 0; a < AB.first.size(); ++a) for (size_t b = 0; b < AB.second.size(); ++b) {
        const PatchIntersection& I = S.pairs[a][b]; CHECK(sameResultB(I, Splain.pairs[a][b])); if (I.curves.empty()) continue; ++pairsWithCurves;
        SsiOptions again; again.extraNodes = extrasOf(AB.first[a], AB.second[b], I); const Ran fromNothing = runPair(AB.first[a], AB.second[b], again, false, false);
        if (!I.front) continue; ++fronts;
        SsiOptions with = again; with.known = I.front; const long long b2 = nssi_detail::ssiFrontTaken(); const Ran fromFront = runPair(AB.first[a], AB.second[b], with, false, true);
        CHECK(sameRan(fromNothing, fromFront)); if (nssi_detail::ssiFrontTaken() > b2) ++taken;
      }
    }
    std::printf("  whole surfaces: %d pairs of patches with curves, %d left a front, %d of those taken by a later call for the pair - the same answer each time\n", pairsWithCurves, fronts, taken);
    CHECK(pairsWithCurves >= 12); CHECK(fronts >= 8); CHECK(taken == fronts);
  }

  // ---- three patches: the search as it was and as it is
  { std::mt19937 rng(20261205); std::uniform_int_distribution<int> H(-32, 32); const Q b0 = q(-1, 4), b1 = q(5, 4), c0 = q(-1, 3), c1 = q(4, 3);
    int triples = 0, points = 0, refusedHere = 0; double sp = 0, sn = 0;
    auto both = [&](const BezierPatch& A, const BezierPatch& B, const BezierPatch& C) {
      const RanT plain = runTriple(A, B, C, true), now = runTriple(A, B, C, false); sp += plain.sec; sn += now.sec; ++triples;
      CHECK(plain.ok == now.ok && plain.why == now.why && plain.boxes == now.boxes && sameTriples(plain.t, now.t)); if (plain.ok) points += (int)plain.t.size(); else ++refusedHere; };
    for (int it = 0; it < 10; ++it) { std::vector<Q> zp, zq, zx;
      for (int k = 0; k < 16; ++k) { const int a = H(rng); zp.push_back(q(a, 64)); } for (int k = 0; k < 16; ++k) { const int a = H(rng); zq.push_back(q(a, 64)); } for (int k = 0; k < 16; ++k) { const int a = H(rng); zx.push_back(q(a, 64)); }
      both(graph(q(0), q(1), q(0), q(1), zp), graph(b0, b1, b0, b1, zq), graph(c0, c1, c0, c1, zx)); }
    // (two planes and a curved patch, a plane and two curved ones - the triples of a solid with rounded edges -, three planes; a line that touches the bump: refused)
    const BezierPatch px = patch(1, 1, {v3(q(3, 10), q(-1), q(-1)), v3(q(3, 10), q(-1), q(2)), v3(q(3, 10), q(2), q(-1)), v3(q(3, 10), q(2), q(2))});
    const BezierPatch py = patch(1, 1, {v3(q(-1), q(2, 5), q(-1)), v3(q(-1), q(2, 5), q(2)), v3(q(2), q(2, 5), q(-1)), v3(q(2), q(2, 5), q(2))});
    both(bump, px, py); both(px, bump, py); both(px, py, bump); both(bump, flatAt(q(1, 2)), px); both(flatAt(q(1, 2)), px, py); both(bump, flatAt(q(3, 4)), patch(1, 1, {v3(q(1, 2), q(-1), q(-1)), v3(q(1, 2), q(-1), q(2)), v3(q(1, 2), q(2), q(-1)), v3(q(1, 2), q(2), q(2))}));
    for (size_t a = 0; a < tor.size(); a += 3) for (size_t b = 0; b < thin.size(); b += 2) { both(tor[a], thin[b], flatAt(q(1, 8))); both(tor[a], flatAt(q(1, 8)), px); }
    std::printf("  three patches: %d triples (%d common points, %d refused): the search as it was %.2f s, as it is %.2f s\n", triples, points, refusedHere, sp, sn);
    CHECK(triples >= 24); CHECK(points >= 10);
  }
}
