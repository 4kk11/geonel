// tb.hpp — a B-rep whose faces are "an exact surface and the rings that trim it" (TB), built directly - no Boolean of
// whole solids behind it - and cut by a plane into two such B-reps (docs/DESIGN.md, "トリムの輪を持つ面の B-rep").
//
//   surface  a list of rational Bezier patches, all with their normals X_u x X_v on one side (the patches of one
//            B-spline surface; one flat patch for a plane). A face may be any part of it.
//   edge     a branch of the EXACT intersection of two of the surfaces: a chain of arcs between proved points of
//            nurbs_ssi.hpp (each arc proved to be one arc of a transversal intersection), across the seams of the
//            patches. Nothing else is an edge here - no curve of a file, no tolerance. Tangent edges are refused.
//   vertex   a point of three surfaces in a proved box (triplePoints), handed to the tracing of the three curves
//            through it, so that all three know it as the same point.
//   face     a surface, a sign (+1: the outward normal is X_u x X_v) and its edges - each with the side of the OTHER
//            surface of that edge on which the face lies there (+1: the side its normal points to). The direction in
//            which the face runs along the edge follows from that side; no direction is stored.
//
// What is proved (intervals; no tolerance): every arc, every vertex, the order of the points along every arc; that
// every edge has two faces which run it in opposite directions; that the edges of a face close up at the vertices;
// that along every side of every patch the face is alternately inside and outside between the crossings of its edges
// and outside on every free border of the surface (so the rings do bound a region of the surface); that two edges of
// one face meet in no point but their vertices (a complete search for the points of the three surfaces on the patches
// both run through). What is NOT proved: that two faces do not meet away from their common edges (the solid does not
// cut itself) - as for every other solid of the kernel that comes from a file.
// The volume is a check in doubles (the flux through each face, by Green's theorem in the parameters of each patch),
// three ways (the flux of x, of y and of z): the three agree only for a closed, consistently oriented boundary.
//
// Cutting by a plane: the plane is one more surface (one flat patch). The points of the plane on every edge are the
// points of three surfaces; an edge is cut there, and each piece lies on the side of the plane that the sign of ONE
// determinant - the three normals at the point, with intervals - says. The curve of the plane on a surface is cut at
// the points where it crosses an edge of the face, and each piece is inside or outside the face by the sign of the same
// determinant; a piece that crosses no edge is placed by where it crosses a side of a patch. The faces of the two
// parts follow from these signs alone, and the new face in the plane has the pieces inside the faces as its edges.
// Refused (BoolError "unsupported"), never answered wrongly: whatever nurbs_ssi.hpp refuses (surfaces that touch,
// a curve through a corner of a patch, a point of three surfaces on a seam), a plane through a vertex or along a face,
// a piece that cannot be placed.
#pragma once
#include "nurbs_ssi.hpp"
#include <chrono>
#include <memory>

namespace geonel::exact {

// Where the time of building and checking a B-rep goes: seconds and calls per stage. Measured only while `on` is set
// (by a tool that prints it); the kernel never reads it.
// The shortcuts of building and checking (docs/DESIGN.md, "TB の読み込みを速くする"): the same answers sooner. Off: every
// step as it was before there were any - for the tests that compare the two, and for whoever doubts one of them.
inline bool& tbShortcuts() { static bool on = true; return on; }
// Two of the shortcuts ask in another ORDER (the corners before the vertices; the cheap pairs of surfaces first, each
// with its edges at once): a solid that is refused for more than one reason is then refused for another of its
// reasons, in other words. Whoever decides by the words of a refusal what to try next (step_tb_tangent.hpp: other
// frames for "a side of a patch", the surfaces said to touch for "two of the three curves touch") must have the
// words of the old order: TbOldOrder, while it lives, keeps the order as it was (the other shortcuts stay).
inline bool& tbShortcutOrder() { static bool on = true; return on; }
struct TbOldOrder { bool was; TbOldOrder() : was(tbShortcutOrder()) { tbShortcutOrder() = false; } ~TbOldOrder() { tbShortcutOrder() = was; } TbOldOrder(const TbOldOrder&) = delete; TbOldOrder& operator=(const TbOldOrder&) = delete; };
// A CUSP edge (docs/DESIGN.md, "尖りの辺"): a tangent edge whose two faces lie on the SAME side of its auxiliary surface,
// with their outsides against each other - the solid's outside (a groove) or its inside (a blade) between them is a
// wedge of angle zero. The boundary is a manifold there as at any tangent edge: twinCheck asks the same of it, but for
// the side. It is what a Boolean makes (a rounded bar lying on a plate, united with the plate), and a file with one
// is read (step_tb_tangent.hpp, since 2026-12-12). TbNoCusp, while it lives, has twinCheck refuse it in the words it
// always had (for whoever wants solids without one, and for the tests).
inline bool& tbCuspAllowed() { static bool on = true; return on; }
struct TbNoCusp { bool was; TbNoCusp() : was(tbCuspAllowed()) { tbCuspAllowed() = false; } ~TbNoCusp() { tbCuspAllowed() = was; } TbNoCusp(const TbNoCusp&) = delete; TbNoCusp& operator=(const TbNoCusp&) = delete; };
// The faces of ONE surface do not lie in one another (tbCheck; docs/DESIGN.md, "同じ曲面の上の面は重ならない"): on which
// surfaces that is proved. 1 (as it is used): the surfaces without a border - every side of every patch is a seam or
// a pole (a sphere, a torus, a closed B-spline surface): there a face and the REST of the surface are both regions
// bounded by the same edges, and nothing else in tbCheck tells one from the other. 2: every surface. 0: none (as it
// was before 2026-12-13; for the tests that show what the proof refuses). GEONEL_TB_OVERLAP = 0 / 1 / 2 sets it at the start.
inline int& tbOverlapScope() { static int scope = [] { const char* e = std::getenv("GEONEL_TB_OVERLAP"); return e && *e >= '0' && *e <= '2' ? *e - '0' : 1; }(); return scope; }
// A flat face is the part of its plane INSIDE its rings (tbCheck): proved, for every flat face, by a line across its
// patch - where the edges of the face cross it, and that the line starts outside the face (frameBySplit). Without it
// the border of a flat patch counts as outside the face because it is outside the solid (frameOutside) - which is so
// for the face that bounds the solid, and not for the rest of its plane: a flat face held with all its sides and its
// sign the other way round has the same edges, runs them the same way and gives the same flux. false: not asked (as
// it was before 2026-12-13). GEONEL_TB_FLATPROOF = 0 sets that at the start.
// (for a test: which of the four kinds of lines the proof that an edge of a face does not run inside another face of
//  its surface may draw - bit 0: the grid of frameBySplit through the edge's points, 1: through its straight arcs,
//  2: finer lines u = c, 3: lines v = c. All of them unless a test says otherwise.)
inline int& tbOverlapLines() { static int mask = 15; return mask; }
// A face that is the only face of a surface without a border (a sphere, a torus) and another face: does the one pass
// through the other (tb_detail::crossCheck; docs/DESIGN.md)? GEONEL_TB_CROSS sets it at the start:
//   2 (the default): refused where a piece of the curve of the two surfaces is PROVED to lie in both faces. Where
//      the proof cannot be made either way (the curve is not traced: the surfaces touch somewhere on the patches the
//      faces reach, or a search runs out of its budget; a closed edge is not found again on the curve; a pipe and
//      its bend that no plane parts) the solid passes, as it did before 2026-12-13: a file whose face is written the
//      wrong way round is then STILL READ, with the wrong volume - the hole that is left (docs/DESIGN.md);
//   1: the solid is REFUSED wherever it is not proved that the face passes through no other face. Nothing wrong is
//      read then, and solids that are right are refused too (measured: docs/DECISIONS.md, 2026-12-13);
//   0: not asked (what tbCheck was before 2026-12-13).
// The budget (boxes) of each complete search of that check - the special points of the curve of two patches, the common
// points of three -, GEONEL_TB_CROSS_BOXES at the start. Smaller than the budget of the reading itself (400000): a search
// that runs out is "not proved", and with the default of tbCrossScope() the solid then passes; the larger budget cost
// a minute on a pipe with two bends of the real corpus (00000047), all of it in searches that ran out.
inline int& tbCrossBoxes() { static int n = [] { const char* e = std::getenv("GEONEL_TB_CROSS_BOXES"); const int v = e ? std::atoi(e) : 0; return v > 0 ? v : 20000; }(); return n; }
// With tbCrossScope() == 2: after this many pairs of surfaces of one solid whose curve could not be worked out (a search
// ran out, the surfaces touch) the check of that solid is given up - the solid passes, the pairs not yet asked are not
// asked. GEONEL_TB_CROSS_GIVEUP at the start; 0: never. It bounds the time on solids on which the check proves nothing
// anyway (a part of the real corpus with many rounded edges: an operation went from 2 s to more than a minute, every
// pair ending in a search that ran out) - and it is one more way for a face written the wrong way round to be read.
inline int& tbCrossGiveUp() { static int n = [] { const char* e = std::getenv("GEONEL_TB_CROSS_GIVEUP"); return e && *e >= '0' && *e <= '9' ? std::atoi(e) : 2; }(); return n; }
// With tbCrossScope() == 2 the check is made only on a solid that is being read from a file (a TbFromFile alive: the
// readers tbSolidOfBrep and ttSolidOfBrep hold one around their tbBuild). A face written the wrong way round comes
// from a file; a solid built again inside an operation (tb_flush.hpp, tb_boolean.hpp) or the result of one is made of
// the faces of solids that were read, and is not asked again - six checks for one operation of two solids of the real
// corpus were five too many. (With 1 every tbCheck asks.)
inline int& tbFromFileDepth() { static int depth = 0; return depth; }
struct TbFromFile { TbFromFile() { ++tbFromFileDepth(); } ~TbFromFile() { --tbFromFileDepth(); } TbFromFile(const TbFromFile&) = delete; TbFromFile& operator=(const TbFromFile&) = delete; };
// With tbCrossScope() == 2: at most this many pairs of surfaces of one solid have their curve worked out (pairs put
// aside by their boxes do not count); then the check of that solid ends and the solid passes. GEONEL_TB_CROSS_PAIRS at the
// start; 0: no limit - the default since 2026-12-16 (it was 12: a solid of the real corpus with 79 faces had 76 such
// pairs after the boxes of the patches, 40 of them with a curve, 8 s for a reading of 7 s; with the faces covered by
// boxes - tbCrossCoverCap() - 2 pairs are left, 0.4 s). With a limit the pairs are asked in the order of the surfaces
// and the later ones not at all: on a solid with more pairs than that a face written the wrong way round is read.
// tbCrossCoverCap() / GEONEL_TB_CROSS_COVER: the faces are covered by boxes first (tb_detail::faceCover; docs/DESIGN.md,
// "面を覆う箱") and a pair of faces whose covers are apart is not asked. The number: how many rectangles along the
// edges of a face its cover is made of before it is asked (they are quartered further where two covers come near).
// 0: no covers.
// tbCrossWitness() / GEONEL_TB_CROSS_WITNESS (0: off): where the check above ends "not proved" for a pair of surfaces - their
// curve is not followed, or they touch along an edge and the plane through it does not part the faces (a pipe that
// runs on into its bend) -, one point is looked for at which the two surfaces cross and that lies inside both faces
// (tb_detail::coverWitness; docs/DESIGN.md, "突き抜ける 1 点"). Found: the file is refused, proved. Not found:
// nothing is told, as before.
inline bool& tbCrossWitness() { static bool on = [] { const char* e = std::getenv("GEONEL_TB_CROSS_WITNESS"); return !(e && *e == '0'); }(); return on; }
inline long long& tbCrossListed() { static long long n = 0; return n; }  // (how often a point of the list of vertices in which no edge ends was put on the curve as a point of an edge - crossPair, `listed`: for the tests)
inline int& tbCrossCoverCap() { static int n = [] { const char* e = std::getenv("GEONEL_TB_CROSS_COVER"); return e && *e >= '0' && *e <= '9' ? std::atoi(e) : 32; }(); return n; }
inline int& tbCrossPairs() { static int n = [] { const char* e = std::getenv("GEONEL_TB_CROSS_PAIRS"); return e && *e >= '0' && *e <= '9' ? std::atoi(e) : 0; }(); return n; }
inline int& tbCrossScope() { static int scope = [] { const char* e = std::getenv("GEONEL_TB_CROSS"); return e && *e >= '0' && *e <= '3' ? *e - '0' : 2; }(); return scope; }  // (3: as 2, but every solid is asked, not only those read from a file - for measuring what that limit saves; no default)
inline bool& tbFlatProof() { static bool on = [] { const char* e = std::getenv("GEONEL_TB_FLATPROOF"); return !(e && *e == '0'); }(); return on; }
// (the rings of every face by themselves, tbCheck: one outer ring and its holes - tb_detail::faceRings. GEONEL_TB_RINGPROOF=0: not asked, as before 2026-12-18)
inline bool& tbRingProof() { static bool on = [] { const char* e = std::getenv("GEONEL_TB_RINGPROOF"); return !(e && *e == '0'); }(); return on; }
// (tbRingOne: also "ONE region" - a face is one connected part of its surface: one outer ring and its holes. On by default since
//  2026-12-19: the cut and the Booleans give every connected part of a surface a face of its own (tbSplitRegions, below).
//  GEONEL_TB_RINGONE=0: not asked, as before - a face may then hold several parts of its surface that look one way.
//  Inside the operations, where a solid is built again with the faces of one plane put together as ONE face of several
//  parts (tbMergePlanes, rebuildOn), it is not asked either: TbManyRegions.)
inline bool& tbRingOne() { static bool on = [] { const char* e = std::getenv("GEONEL_TB_RINGONE"); return !(e && *e == '0'); }(); return on; }
inline int& tbManyRegionsDepth() { static int depth = 0; return depth; }
struct TbManyRegions { TbManyRegions() { ++tbManyRegionsDepth(); } ~TbManyRegions() { --tbManyRegionsDepth(); } TbManyRegions(const TbManyRegions&) = delete; TbManyRegions& operator=(const TbManyRegions&) = delete; };
inline bool tbRingOneAsked() { return tbRingOne() && tbManyRegionsDepth() == 0; }
// (tbRegionSplit: the cut and the Booleans end by giving every connected part of a face a face of its own - tbSplitRegions.
//  GEONEL_TB_SPLIT=0: not done, as before 2026-12-19 - for measuring, and for the tests that ask what tbRingOne then refuses.
//  tbSplitAsked, for the tests and the measurements: [0] faces of two or more rings asked, [1] faces held as several
//  faces now, [2] the faces made of them, [3] faces whose parts were not told - left as they were, for tbCheck to refuse.)
inline bool& tbRegionSplit() { static bool on = [] { const char* e = std::getenv("GEONEL_TB_SPLIT"); return !(e && *e == '0'); }(); return on; }
inline long long* tbSplitAsked() { static long long n[4] = {0, 0, 0, 0}; return n; }
// tbPartsTogether (GEONEL_TB_PARTS=0 turns it off; for the tests): tbCheck asks the faces that were ONE face of several
// parts (TbFace::whole) together, whether an edge of the one and an edge of the other have a common point that is no
// vertex of both - the question that was asked of them while they were one face.
inline bool& tbPartsTogether() { static bool on = [] { const char* e = std::getenv("GEONEL_TB_PARTS"); return !(e && *e == '0'); }(); return on; }
// (why a face was not told - for the measurements: the words of the refusal, and how often. GEONEL_TB_SPLITDBG: said on stderr too.)
inline std::map<std::string, long long>& tbSplitWhy() { static std::map<std::string, long long> why; return why; }
// (the sides of the patches of a face whose edges cross them, tbCheck: one answer at every corner and across every seam - tb_detail::sidesAgree;
//  and the rings of such a face that cross no side: each on the side that the sides of the patches say - tb_detail::innerRings, with tbRingProof.
//  GEONEL_TB_SIDEPROOF=0: the first not asked, as before 2026-12-19. tbSideAsked, for the tests: faces asked about their sides, refused there, faces with
//  rings that cross no side asked, lines drawn for them, refused there.)
// (touchApart, a point of an edge's two surfaces and the auxiliary surface that meets the node of a vertex on the edge's curve: 1 (as it is used) -
//  that the point is not on the edge is proved where it can be, and taken from the meeting of the boxes, as before 2026-12-19, where it cannot;
//  2 - where it cannot be proved the point counts as on the edge (refuses a solid of the real parts that is right: for measuring); 0 - as before.
//  GEONEL_TB_TOUCHPROOF. tbTouchAsked, for the tests: points that met an end of the edge - proved to be that end / not proved; points that met
//  another vertex - proved off the edge by tracing the curve again / on the edge or not traced.)
inline int& tbTouchProof() { static int m = [] { const char* e = std::getenv("GEONEL_TB_TOUCHPROOF"); return e && *e >= '0' && *e <= '2' ? *e - '0' : 1; }(); return m; }
inline long long* tbTouchAsked() { static long long n[4] = {0, 0, 0, 0}; return n; }
inline bool& tbSideProof() { static bool on = [] { const char* e = std::getenv("GEONEL_TB_SIDEPROOF"); return !(e && *e == '0'); }(); return on; }
inline long long* tbSideAsked() { static long long n[5] = {0, 0, 0, 0, 0}; return n; }
inline long long* tbRingAsked() { static long long n[4] = {0, 0, 0, 0}; return n; }  // (for the tests: faces of two or more rings asked, lines drawn for them, faces of a group of flat faces asked by themselves, faces refused)
struct TbProf { bool on = false; std::map<std::string, std::pair<double, long long>> t; bool tree = false; std::vector<std::string> open; double stopAt = 0; std::chrono::steady_clock::time_point born = std::chrono::steady_clock::now(); };
inline TbProf& tbProf() { static TbProf p; return p; }
inline void tbProfPrint() {
  std::vector<std::pair<double, std::string>> v; for (const auto& kv : tbProf().t) v.push_back({kv.second.first, kv.first}); std::sort(v.begin(), v.end());
  for (size_t k = v.size(); k-- > 0;) std::fprintf(stderr, "prof %10.3f s %9lld  %s%c", v[k].first, tbProf().t[v[k].second].second, v[k].second.c_str(), 10);
  static const char* const ssi[4] = {"ssi.sides", "ssi.turning", "ssi.follow", "ssi.crossings"};
  for (int k = 0; k < 4; ++k) if (nssi_detail::ssiProf().n[k]) std::fprintf(stderr, "prof %10.3f s %9lld  %s%c", nssi_detail::ssiProf().t[k], nssi_detail::ssiProf().n[k], ssi[k], 10);
  if (nssi_detail::ssiFrontTaken()) std::fprintf(stderr, "prof %10.3f s %9lld  %s%c", 0.0, nssi_detail::ssiFrontTaken(), "ssi.front.taken", 10);
}
struct TbTick {
  std::string name; std::chrono::steady_clock::time_point t0; bool on;
  explicit TbTick(const char* n) : on(tbProf().on) { if (on) start(n); }
  explicit TbTick(const std::string& n) : on(tbProf().on) { if (on) start(n); }
  // (tree: the name of a stage is told with the stages it is in - "check > check.sides > frameBySplit")
  void start(const std::string& n) { TbProf& P = tbProf(); name = P.tree && !P.open.empty() ? P.open.back() + " > " + n : n; if (P.tree) P.open.push_back(name); t0 = std::chrono::steady_clock::now(); }
  ~TbTick() { if (on) { const auto now = std::chrono::steady_clock::now(); if (tbProf().tree && !tbProf().open.empty()) tbProf().open.pop_back(); auto& x = tbProf().t[name]; x.first += std::chrono::duration<double>(now - t0).count(); ++x.second;
    // (a tool that looks into a step that does not end: the table as it stands after stopAt seconds - the stages still open are not in it -, and the process ends)
    if (tbProf().stopAt > 0 && std::chrono::duration<double>(now - tbProf().born).count() > tbProf().stopAt) { std::fprintf(stderr, "prof: stopped after %.0f s%c", tbProf().stopAt, 10); tbProfPrint(); std::fflush(stderr); std::_Exit(3); } } }
};
// (the stages of one function, one after the other: stage("name") ends the one before)
struct TbStage { std::unique_ptr<TbTick> t; void operator()(const char* n) { t.reset(); if (tbProf().on) t.reset(new TbTick(n)); } };
// (for a tool: with GEONEL_TBPROF in the environment, measure, and print the table to stderr when the process ends;
//  GEONEL_TBPROF=<seconds>, more than 1: end the process after that time, with the table; GEONEL_TBPROF_TREE: every stage
//  with the stages it is in)
inline void tbProfFromEnv() {
  const char* e = std::getenv("GEONEL_TBPROF"); if (!e) return; tbProf().on = true; nssi_detail::ssiProf().on = true; if (std::atof(e) > 1) tbProf().stopAt = std::atof(e);
  tbProf().tree = std::getenv("GEONEL_TBPROF_TREE") != nullptr; std::atexit([] { tbProfPrint(); });
}

struct TbVertex { int s[3] = {-1, -1, -1}; int p[3] = {0, 0, 0}; TriplePoint pt; int det = 0; };  // s: the three surfaces, rising; p: the patch of each; pt: (u, v) on each; det: the sign of det(N_s0, N_s1, N_s2) there
struct TbStep { int a = 0, b = 0, n0 = 0, n1 = 0; };  // the arc from node n0 to the next node n1 of the curve of patch a of surface si and patch b of surface sj (indices of TbPair::I.pairs), along the curve's direction N_sj x N_si
struct TbEdge { int si = 0, sj = 0; bool closed = false; int v0 = -1, v1 = -1; std::vector<TbStep> steps; };  // si < sj; from vertex v0 to v1 along N_sj x N_si (closed: no vertex)
struct TbUse { int edge = 0; int side = 0; };         // side: the face lies, along this edge, on the side side * N of the edge's other surface
// (whole >= 0: this face is one connected part of what an operation had made as ONE face of several parts; the faces of
//  a solid with the same number were that face (tbSplitRegions). The next operation takes them as that one face again
//  (tbJoinRegions): inside, the operations work as they did before 2026-12-19. place: for every edge of this face, its
//  place among the edges of that one face - so that the faces put together again are that face edge for edge, and the
//  volume is summed in one order however the faces are held (tbVolume). Nothing is proved from these numbers.)
struct TbFace { int surf = 0; int sign = 1; std::vector<TbUse> uses; int whole = -1; std::vector<int> place; };
struct TbPair {  // the curves of two surfaces (si < sj): of the patches pa of si and pb of sj
  std::vector<int> pa, pb; SurfaceIntersection I;
  std::map<std::pair<int, int>, std::vector<SsiNode>> extras;  // per pair of patches: the vertices on its curve, in the order of its kind-2 nodes
  // (per pair of patches: what tracing it again found before following the curves, where `I` does not hold it - a
  //  pair solved without the searches, or with crossings of edges given by intersectSurfaces. SsiFront, nurbs_ssi.hpp:
  //  nothing but time depends on it, and whoever takes from it compares the patches first.)
  mutable std::map<std::pair<int, int>, std::shared_ptr<const SsiFront>> fronts;
};
// Tangent edges (tb_tangent.hpp; docs/DESIGN.md, "接する辺"): two faces that touch along a curve have no transversal
// intersection there. Each of the two then has an edge of its own with an AUXILIARY surface through that curve (a
// surface without a face, transversal to both): two edges that are one curve - twins, each with one face. The points
// where such curves end are vertices of different triples of surfaces at one point (TbSolid::same). That the twins are
// one curve and the vertices one point is proved where the solid is made (ttProve); tbCheck only keeps the books.
struct TbTouch { int aux = -1; int nn = 0; bool only = false; bool cross = false; };  // two surfaces that touch along a curve: the auxiliary surface through it; nn = +1: their normals X_u x X_v agree along it, -1: opposite; only: they have no common point outside the auxiliary surface (proved from what they are)
// cross (docs/DESIGN.md, "横切る対"): the two surfaces do NOT touch along the curve - they CROSS along it, and touch in an
// end of it at most (the ridge between two roundings of one plane: the two cylinders touch each other in the point of
// the plane where the ridge ends, so their own curve has a double point there and is no edge of this file's kind).
// The edge is held as a tangent edge is: twins, the curves of the auxiliary surface on the one surface and on the
// other, which are one curve (proved where the solid is made: ttProve). nn = +1 then says that the two halves run the
// same way (N_aux x N_a and N_aux x N_b agree along the curve), -1 that they run against each other - what nn says of a
// tangent edge too. `only` is never set: the two surfaces meet elsewhere (the other half of their curve).
// A vertex of four or more surfaces (a corner; docs/DESIGN.md, "4 枚以上の曲面が集まる頂点"): the point X, known exactly
// (a rational point), the surfaces through it, and the vertices - points of three of them each - that are this point.
// Proved (cornerCheck, in tbCheck): X lies on every patch of every such vertex, inside the box in which that vertex is
// the only common point of its three patches. So every one of those vertices IS the point X, and every surface of the
// corner passes through X.
struct TbCorner { V3 X; std::vector<int> surfaces; std::vector<int> vertices; };
struct TbKiss { int v = -1; V3 X; };  // three surfaces with one common point: a vertex at it, and the point itself (rational)
struct TbSolid {
  std::vector<std::vector<BezierPatch>> surfaces;
  std::vector<TbVertex> vertices; std::vector<TbEdge> edges; std::vector<TbFace> faces;
  std::map<std::pair<int, int>, std::shared_ptr<TbPair>> pairs;
  std::vector<int> twin;  // per edge: its twin, or -1 (empty: no tangent edges)
  std::vector<int> same;  // per vertex: the first vertex that is the same point (empty: every vertex its own point)
  std::map<std::pair<int, int>, TbTouch> touch;  // the pairs of surfaces (rising) that touch along an edge
  std::vector<TbCorner> corners;  // the vertices of four or more surfaces (each a class of `same`, proved by tbCheck)
  std::map<std::array<int, 3>, TbKiss> kiss;  // three surfaces (rising) whose ONLY common point is a vertex (see TbSpec::kiss)
};
inline int tbTwin(const TbSolid& T, int e) { return e >= 0 && (size_t)e < T.twin.size() ? T.twin[(size_t)e] : -1; }
// Is the tangent edge with the half e a cusp (see tbCuspAllowed)? The faces of its two halves look against each other
// along it: sign_a sign_b nn = -1. false for an edge that is no half of a tangent edge, and for a ridge (TbTouch::cross).
inline bool tbCusp(const TbSolid& T, int e) {
  const int t = tbTwin(T, e); if (t < 0) return false; const TbEdge &a = T.edges[(size_t)e], &b = T.edges[(size_t)t];
  const auto tc = T.touch.find({std::min(a.si, b.si), std::max(a.si, b.si)}); if (tc == T.touch.end() || tc->second.cross) return false;
  int sa = 0, sb = 0; for (const TbFace& F : T.faces) for (const TbUse& u : F.uses) { if (u.edge == e && F.surf == a.si) sa = F.sign; if (u.edge == t && F.surf == b.si) sb = F.sign; }
  return sa * sb * tc->second.nn == -1;
}
inline int tbCusps(const TbSolid& T) { int n = 0; for (int e = 0; e < (int)T.edges.size(); ++e) if (tbTwin(T, e) > e && tbCusp(T, e)) ++n; return n; }
inline int tbSame(const TbSolid& T, int v) { return v >= 0 && (size_t)v < T.same.size() ? T.same[(size_t)v] : v; }
struct TbVolume { double v[3] = {0, 0, 0}; double mean() const { return (v[0] + v[1] + v[2]) / 3; } double spread() const { return std::max(v[0], std::max(v[1], v[2])) - std::min(v[0], std::min(v[1], v[2])); } };
struct TbCounts { size_t surfaces = 0, faces = 0, edges = 0, vertices = 0, rings = 0, arcs = 0; };

// What a B-rep is built from (tbBuild): the surfaces, the faces, and for every edge its two faces, the side of each
// (TbUse::side), points near it (doubles: they only choose which branch of the intersection is meant) and its ends.
struct TbSpecEdge { int f0 = 0, f1 = 0; int side0 = 0, side1 = 0; std::vector<std::array<double, 3>> guide; int v0 = -1, v1 = -1;  // v0, v1: indices of TbSpec::verts; -1, -1: a closed edge
  int aux = -1, twin = -1; double guideTol = 0; };  // guideTol (2026-12-09): when larger than TbSpec::tol, how far THIS edge's guide points may be from the exact curve (the points of an edge the file gives as a spline are no nearer to it than the file's writer made them: they choose the branch, and the branch chosen is proved like any other)  // aux >= 0: one half of a tangent edge - the curve of the surface of face f0 and the auxiliary surface aux (f1 and side1 are not used); twin: the other half (an index of TbSpec::edges)
struct TbSpec {
  std::vector<std::vector<BezierPatch>> surfaces; std::vector<std::pair<int, int>> faces;  // (surface, sign)
  std::vector<std::array<double, 3>> verts; std::vector<TbSpecEdge> edges;
  double tol = 1e-6;  // how far the guide points may be from the exact curve, and a vertex from the exact point
  std::vector<int> same;  // per vertex: a vertex that is the same point (empty: none); for the ends of tangent edges
  std::vector<std::array<int, 3>> triples;  // per vertex: its three surfaces, when they are not just the surfaces of the edges that end in it (empty: none given; -1: not given for this vertex) - a corner where two edges of a face meet without crossing is the point of the face's surface, one edge's other surface and a third surface across both
  std::map<std::pair<int, int>, TbTouch> touch;  // the pairs of surfaces that touch along an edge
  std::map<int, V3> points;  // the exact point of a vertex of four or more surfaces, where the description knows it (a rational point of a curved surface); without it the point is that of three flat surfaces among them
  // Three surfaces whose curves touch each other in one point and that have no other common point (the rim of a
  // countersink that touches the side of a nut: the circle of the cone in the top plane touches the line of the side
  // in it): {three surfaces, rising} -> a vertex at that point. Such a point is no point of three surfaces in general
  // position - the vertices there are those of other triples (TbSpec::triples, with a surface across the curves) in
  // one class of `same`. The point itself must be given exactly (TbSpec::points, for that vertex): that the vertices
  // of the class are that point, and that the three surfaces pass through it, is proved by tbCheck. That they have
  // NO OTHER common point is as the description says - like `touch`: proved by whoever made it, from what the
  // surfaces are. With it tbCheck knows that two edges of a face on two of the three curves meet in that point at most.
  std::map<std::array<int, 3>, int> kiss;
};

namespace tb_detail {
using namespace nssi_detail;
inline BoolError refuse(const std::string& m) { return BoolError("unsupported", "trimmed B-rep: " + m); }

// ---- a patch in doubles: the point and its two derivatives
struct PatchD {
  int du = 0, dv = 0; std::vector<double> h;
  explicit PatchD(const BezierPatch& B) : du(B.du), dv(B.dv) { for (const H4& x : B.h) for (int c = 0; c < 4; ++c) h.push_back(x[c].toDouble()); }
  static void basis(int n, double t, double* b, double* d) {
    double low[16]; low[0] = 1; for (int j = 1; j < n; ++j) { double saved = 0; for (int k = 0; k < j; ++k) { const double tmp = low[k]; low[k] = saved + (1 - t) * tmp; saved = t * tmp; } low[j] = saved; }
    if (n == 0) { b[0] = 1; d[0] = 0; return; }
    for (int i = 0; i <= n; ++i) { const double l = i > 0 ? low[i - 1] : 0, r = i < n ? low[i] : 0; b[i] = t * l + (1 - t) * r; d[i] = n * (l - r); }
  }
  void eval(double u, double v, double* X, double* Xu = nullptr, double* Xv = nullptr) const {
    double bu[16], dbu[16], bv[16], dbv[16]; basis(du, u, bu, dbu); basis(dv, v, bv, dbv);
    double f[4] = {0, 0, 0, 0}, fu[4] = {0, 0, 0, 0}, fv[4] = {0, 0, 0, 0};
    for (int i = 0; i <= du; ++i) for (int j = 0; j <= dv; ++j) { const double* c = &h[(size_t)(i * (dv + 1) + j) * 4]; const double w = bu[i] * bv[j], wu = dbu[i] * bv[j], wv = bu[i] * dbv[j]; for (int k = 0; k < 4; ++k) { f[k] += w * c[k]; fu[k] += wu * c[k]; fv[k] += wv * c[k]; } }
    for (int k = 0; k < 3; ++k) { X[k] = f[k] / f[3]; if (Xu) Xu[k] = (fu[k] - X[k] * fu[3]) / f[3]; if (Xv) Xv[k] = (fv[k] - X[k] * fv[3]) / f[3]; }
  }
};

// ---- intervals: the point, and positive multiples of the two derivatives, of a patch over a box of its parameters
inline void frameZ(const IPatch& I, const Z& U, const Z& V, Z Du[3], Z Dv[3]) {
  const Jet j = jet(I, U, V, 1);
  for (int c = 0; c < 3; ++c) { Du[c] = j.u[c] * j.f[3] - j.f[c] * j.u[3]; Dv[c] = j.v[c] * j.f[3] - j.f[c] * j.v[3]; }
}
inline void crossZ(const Z a[3], const Z b[3], Z out[3]) { out[0] = a[1] * b[2] - a[2] * b[1]; out[1] = a[2] * b[0] - a[0] * b[2]; out[2] = a[0] * b[1] - a[1] * b[0]; }
inline Z dotZ(const Z a[3], const Z b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline void normalZ(const IPatch& I, const Z& U, const Z& V, Z N[3]) { Z Du[3], Dv[3]; frameZ(I, U, V, Du, Dv); crossZ(Du, Dv, N); }

// ---- the seams of a surface: for every side of every patch (as nsolid_detail::side numbers them) its partner
struct SideMate { int patch = -1, side = -1; bool same = false; bool point = false; };
inline std::vector<std::array<SideMate, 4>> seamsOf(const std::vector<BezierPatch>& S) {
  std::vector<std::array<SideMate, 4>> m(S.size()); std::vector<std::vector<H4>> c;
  for (const BezierPatch& p : S) for (int k = 0; k < 4; ++k) c.push_back(nsolid_detail::side(p, k));
  // (a sieve in doubles: the two ends)
  std::vector<std::array<double, 6>> ends;
  for (const auto& x : c) { std::array<double, 6> e; for (int k = 0; k < 3; ++k) { e[(size_t)k] = x.front()[k].toDouble() / x.front()[3].toDouble(); e[(size_t)k + 3] = x.back()[k].toDouble() / x.back()[3].toDouble(); } ends.push_back(e); }
  auto near = [&](size_t i, int oi, size_t j, int oj) { for (int k = 0; k < 3; ++k) { const double u = ends[i][(size_t)(oi + k)], v = ends[j][(size_t)(oj + k)]; if (std::fabs(u - v) > 1e-9 * (1 + std::fabs(u))) return false; } return true; };
  for (size_t i = 0; i < c.size(); ++i) {
    if (nsolid_detail::isPoint(c[i])) { m[i / 4][i % 4].point = true; continue; }
    int found = 0;
    for (size_t j = 0; j < c.size(); ++j) {
      if (j == i || c[j].size() != c[i].size()) continue;
      if (!((near(i, 0, j, 0) && near(i, 3, j, 3)) || (near(i, 0, j, 3) && near(i, 3, j, 0)))) continue;
      if (nsolid_detail::isPoint(c[j])) continue;
      const bool same = nsolid_detail::sameCurve(c[i], c[j]), opposite = nsolid_detail::sameCurve(c[i], nsolid_detail::reversed(c[j]));
      if (!same && !opposite) continue;
      if (++found > 1) throw refuse("a side shared by more than two patches of one surface");
      m[i / 4][i % 4].patch = (int)(j / 4); m[i / 4][i % 4].side = (int)(j % 4); m[i / 4][i % 4].same = same;
    }
  }
  return m;
}
// a side of a patch as (c, e): the parameter c (0: u, 1: v) fixed at e; the other one runs along it, rising
inline int sideOfLine(int c, int e) { return c == 0 ? (e ? 1 : 3) : (e ? 2 : 0); }
inline void lineOfSide(int k, int& c, int& e) { c = (k == 1 || k == 3) ? 0 : 1; e = (k == 1 || k == 2) ? 1 : 0; }

// ---- the arcs of one pair of patches: from every node the next one along the direction of the curve
struct Arcs { std::vector<int> nxt, prv, curve, pos; };
inline Arcs arcsOf(const PatchIntersection& PI) {
  Arcs A; const int N = (int)PI.nodes.size(); A.nxt.assign((size_t)N, -1); A.prv.assign((size_t)N, -1); A.curve.assign((size_t)N, -1); A.pos.assign((size_t)N, -1);
  for (size_t c = 0; c < PI.curves.size(); ++c) {
    const SsiCurve& cv = PI.curves[c]; if (cv.seam >= 0 || cv.seamOf >= 0) continue;  // (a curve along a side of a patch: no edge here)
    const int n = (int)cv.nodes.size();
    for (int k = 0; k < n; ++k) { A.curve[(size_t)cv.nodes[(size_t)k]] = (int)c; A.pos[(size_t)cv.nodes[(size_t)k]] = k; }
    for (int k = 0; k + 1 < n || (cv.closed && k < n); ++k) {
      int from = cv.nodes[(size_t)k], to = cv.nodes[(size_t)((k + 1) % n)]; if (!cv.along) std::swap(from, to);
      A.nxt[(size_t)from] = to; A.prv[(size_t)to] = from;
    }
  }
  return A;
}
// the points along the arc from node n0 to its next node (in that order)
inline std::vector<std::array<double, 4>> arcSamples(const PatchIntersection& PI, const Arcs& A, int n0, int n1) {
  const int c = A.curve[(size_t)n0]; if (c < 0 || A.nxt[(size_t)n0] != n1) throw BoolError("internal", "trimmed B-rep: an arc that is none");
  const SsiCurve& cv = PI.curves[(size_t)c]; const int n = (int)cv.nodes.size();
  const int k = cv.along ? A.pos[(size_t)n0] : A.pos[(size_t)n1];  // the arc from nodes[k] to nodes[k + 1] in the list
  const size_t lo = (size_t)cv.nodeSample[(size_t)k], hi = k + 1 < n ? (size_t)cv.nodeSample[(size_t)k + 1] : cv.samples.size() - 1;
  std::vector<std::array<double, 4>> out(cv.samples.begin() + (long long)lo, cv.samples.begin() + (long long)hi + 1);
  if (!cv.along) std::reverse(out.begin(), out.end());
  return out;
}

// ---- everything that is asked about one solid, with what was computed once
struct Ctx {
  const TbSolid& T;
  std::vector<std::vector<std::shared_ptr<IPatch>>> ip; std::vector<std::vector<std::shared_ptr<PatchD>>> pd;
  std::vector<std::shared_ptr<std::vector<std::array<SideMate, 4>>>> seams;
  std::map<std::array<int, 4>, std::shared_ptr<Arcs>> arcs; std::map<int, bool> frameOut; SsiOptions opt;
  // (keepSplit: what frameBySplit proved for a face of T is kept and given again - for whoever asks the same solid
  //  more than once and does not change it in between: tbBuild, which checks the solid and then measures it. The
  //  answer is a fact about the face; only how long it takes to find depends on who asks.)
  bool keepSplit = false; std::map<size_t, int> split;
  explicit Ctx(const TbSolid& t) : T(t), ip(t.surfaces.size()), pd(t.surfaces.size()), seams(t.surfaces.size()) {
    for (size_t s = 0; s < t.surfaces.size(); ++s) { ip[s].resize(t.surfaces[s].size()); pd[s].resize(t.surfaces[s].size()); }
  }
  const IPatch& I(int s, int p) { auto& x = ip[(size_t)s][(size_t)p]; if (!x) x = std::make_shared<IPatch>(prepare(T.surfaces[(size_t)s][(size_t)p])); return *x; }
  const PatchD& D(int s, int p) { auto& x = pd[(size_t)s][(size_t)p]; if (!x) x = std::make_shared<PatchD>(T.surfaces[(size_t)s][(size_t)p]); return *x; }
  const std::vector<std::array<SideMate, 4>>& seam(int s) { auto& x = seams[(size_t)s]; if (!x) x = std::make_shared<std::vector<std::array<SideMate, 4>>>(seamsOf(T.surfaces[(size_t)s])); return *x; }
  const TbPair& pair(int i, int j) const { const auto it = T.pairs.find({i, j}); if (it == T.pairs.end()) throw BoolError("internal", "trimmed B-rep: an edge of two surfaces whose curves are not there"); return *it->second; }
  const PatchIntersection& PI(int i, int j, int a, int b) const { return pair(i, j).I.pairs[(size_t)a][(size_t)b]; }
  const Arcs& A(int i, int j, int a, int b) { auto& x = arcs[{i, j, a, b}]; if (!x) x = std::make_shared<Arcs>(arcsOf(PI(i, j, a, b))); return *x; }
};

// the direction in which a face runs along an edge: +1 along the edge's own direction, -1 against it
inline int runs(const TbSolid& T, const TbFace& F, const TbUse& u) { const TbEdge& e = T.edges[(size_t)u.edge]; return F.surf == e.si ? F.sign * u.side : -F.sign * u.side; }
inline int otherSurface(const TbEdge& e, int s) { return s == e.si ? e.sj : e.si; }
// Going along the direction of the edge of the surfaces x < y through a vertex on a third surface z: +1 when it passes
// from the side of z against its normal to the side its normal points to. (The direction is N_y x N_x, so this is the
// sign of det(N_y, N_x, N_z) = - det(N_x, N_y, N_z): the vertex's own determinant, up to the order of the three.)
inline int crossSign(int x, int y, const TbVertex& V) {
  int z = -1; for (int k = 0; k < 3; ++k) if (V.s[k] != x && V.s[k] != y) z = V.s[k];
  const int perm = (z > x && z < y) ? -1 : 1;
  return -perm * V.det;
}
// the sign of det(N_s0, N_s1, N_s2) at a vertex: proved, or refused
inline int vertexDet(Ctx& C, const TbVertex& V) {
  Z N[3][3]; for (int k = 0; k < 3; ++k) normalZ(C.I(V.s[k], V.p[k]), zOf(V.pt.x[2 * k]), zOf(V.pt.x[2 * k + 1]), N[k]);
  const int s = sgn(det3(N[0], N[1], N[2]));
  if (s == 2) {
    // (three planes that all but share a line - the intervals of doubles do not tell: their normals are constant and
    //  rational, and the sign is that of an exact determinant)
    FlatPatch f[3]; bool flat = true; for (int k = 0; k < 3 && flat; ++k) { const auto& S = C.T.surfaces[(size_t)V.s[k]]; if (S.size() != 1 || !(f[k] = flatPatch(S[0])).flat) flat = false; }
    const int e = flat ? dot(f[0].n, cross(f[1].n, f[2].n)).sign() * f[0].orient * f[1].orient * f[2].orient : 0;
    if (e != 0) return e;
    throw refuse("the three surfaces at a vertex: the sign of their normals' determinant is not decided");
  }
  return s;
}

// ---- where a face is along the sides of the patches of its surface
struct LineNode { Iv r; bool up; int edge = -1; };  // a crossing of an edge at the running parameter r; up: beyond it (r rising) the side lies in the face; edge: which edge (where the one who made it says so: faceLines, lineAcross)
struct FaceLines {
  std::map<std::array<int, 3>, std::vector<LineNode>> at;  // {patch, c, e}
  std::map<std::array<int, 3>, int> freeStatus;            // a side without crossings: 1 inside the face, 0 outside (as found)
};
inline bool ivBelow(const Iv& a, const Iv& b) { return a.hi < b.lo; }
// (tbBoolean first works with the crossing of two sides refused, as it was, so that what was solved before is solved the
//  same way; only where that refusal is the answer it works once more with the crossing taken: tb_boolean.hpp)
inline bool& tbSeamCrossRefused() { thread_local bool refused = false; return refused; }
inline FaceLines faceLines(Ctx& C, const TbFace& F) {
  FaceLines L; const TbSolid& T = C.T;
  for (const TbUse& u : F.uses) {
    const TbEdge& e = T.edges[(size_t)u.edge]; const TbPair& pr = C.pair(e.si, e.sj); const bool first = F.surf == e.si; const int base = first ? 0 : 2, ob = 2 - base, so = otherSurface(e, F.surf);
    for (const TbStep& st : e.steps) {
      const PatchIntersection& PI = pr.I.pairs[(size_t)st.a][(size_t)st.b];
      const int pOwn = first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b], pOth = first ? pr.pb[(size_t)st.b] : pr.pa[(size_t)st.a];
      for (int n : {st.n0, st.n1}) {
        const SsiNode& nd = PI.nodes[(size_t)n]; if (nd.kind != 0) continue;
        // (A point where a side of a patch of this surface crosses a side of a patch of the other one - cross >= 0: the
        //  two sides were intersected as rational curves, the point is strictly inside both, and the curve passes through
        //  both sides there (nurbs_ssi.hpp). For this face it is a crossing of its own side like any other: the fixed
        //  coordinate of its own patch is coord or coord2. A corner of a patch on the other patch (cross == -2), a curve
        //  along a side and the end of one stay refused. GEONEL_TB_NOSEAMX: the crossing of two sides is refused too, as it was.)
        int fc = nd.coord, fs = nd.side;
        if (nd.coord2 >= 0 && nd.seam == 0 && !nd.seamEnd && nd.cross >= 0 && (nd.coord < 2) != (nd.coord2 < 2) && !tbSeamCrossRefused() && !std::getenv("GEONEL_TB_NOSEAMX")) { if (nd.coord / 2 != base / 2) { fc = nd.coord2; fs = nd.side2; } }
        else if (nd.coord2 >= 0 || nd.seam != 0 || nd.seamEnd) throw refuse("an edge passes through a point where a seam of one surface crosses a seam of the other, or a corner of a patch (not yet)");
        if (fc / 2 != base / 2) continue;  // (a side of a patch of the other surface)
        const int c = fc % 2;
        Z Du[3], Dv[3], N[3]; frameZ(C.I(F.surf, pOwn), zOf(nd.x[base]), zOf(nd.x[base + 1]), Du, Dv); normalZ(C.I(so, pOth), zOf(nd.x[ob]), zOf(nd.x[ob + 1]), N);
        const int s = sgn(dotZ(c == 0 ? Dv : Du, N));
        if (s == 2) throw refuse("an edge crosses a side of a patch, and on which side of the other surface that side goes on is not decided (the edge touches the side)");
        L.at[{pOwn, c, fs}].push_back(LineNode{nd.x[base + 1 - c], s == u.side, u.edge});
      }
    }
  }
  for (auto& kv : L.at) {
    std::vector<LineNode>& v = kv.second;
    std::sort(v.begin(), v.end(), [](const LineNode& a, const LineNode& b) { return a.r.lo < b.r.lo; });
    for (size_t k = 0; k + 1 < v.size(); ++k) {
      if (!ivBelow(v[k].r, v[k + 1].r)) throw refuse("two edges of a face cross a side of a patch closer than can be told apart");
      if (v[k].up == v[k + 1].up) throw refuse("along a side of a patch the face is not alternately inside and outside between its edges (the rings do not bound a region)");
    }
    for (const LineNode& x : v) if (!(x.r.lo > 0 && x.r.hi < 1)) throw refuse("an edge crosses a side of a patch in a corner");
  }
  return L;
}
// A flat surface of one patch: is its whole border outside the solid? Proved when the four straight sides of the patch
// miss the ball round the box of everything that bounds the solid: the control points of its curved surfaces with a
// face (a face lies in the hull of its patches) and its vertices (a flat face lies in the hull of its edges, and those
// are straight between vertices or lie on a curved surface). Exact (rational numbers; the boxes of the vertices are
// proved ones).
inline bool frameOutside(Ctx& C, int s) {
  const TbSolid& T = C.T; if (T.surfaces[(size_t)s].size() != 1) return false;
  const BezierPatch& B = T.surfaces[(size_t)s][0]; if (B.du != 1 || B.dv != 1 || !flatPatch(B).flat) return false;
  const auto known = C.frameOut.find(s); if (known != C.frameOut.end()) return known->second;
  bool any = false; Q lo[3], hi[3];
  auto grow = [&](const Q& a, const Q& b, int k) { if (!any) { lo[k] = a; hi[k] = b; } else { if (a < lo[k]) lo[k] = a; if (hi[k] < b) hi[k] = b; } };
  std::set<int> withFace; for (const TbFace& F : T.faces) withFace.insert(F.surf);
  for (int t : withFace) { bool flat = true; for (const BezierPatch& bp : T.surfaces[(size_t)t]) if (!flatPatch(bp).flat) flat = false; if (flat) continue;
    for (const BezierPatch& bp : T.surfaces[(size_t)t]) for (const H4& c : bp.h) { const V3 x = fromH(c); for (int k = 0; k < 3; ++k) grow(x[k], x[k], k); any = true; } }
  std::set<int> vs; for (const TbEdge& e : T.edges) if (!e.closed) { vs.insert(e.v0); vs.insert(e.v1); }
  for (int v : vs) { const TbVertex& V = T.vertices[(size_t)v]; Z X[3]; if (!boxInSpace(C.I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X)) return C.frameOut[s] = false;
    for (int k = 0; k < 3; ++k) grow(Q::fromDouble(X[k].lo), Q::fromDouble(X[k].hi), k); any = true; }
  if (!any) return C.frameOut[s] = false;
  const Q half = Q(BigInt(1), BigInt(2)); V3 o((lo[0] + hi[0]) * half, (lo[1] + hi[1]) * half, (lo[2] + hi[2]) * half); Q R2(0);
  for (int k = 0; k < 3; ++k) R2 = R2 + (hi[k] - lo[k]) * (hi[k] - lo[k]) * half * half;
  const int cn[5] = {0, 1, 3, 2, 0}; bool out = true;
  for (int k = 0; k < 4 && out; ++k) { const V3 a = fromH(B.h[(size_t)cn[k]]), dir = fromH(B.h[(size_t)cn[k + 1]]) - a, cr = cross(o - a, dir); if (!(R2 * dot(dir, dir) < dot(cr, cr))) out = false; }
  return C.frameOut[s] = out;
}
inline int frameBySplit(Ctx& C, const TbFace& F);
// Is the point at the running parameter r of the side (patch, c, e) of the face's surface inside the face? r must be
// apart from every crossing. A side without crossings is inside or outside as a whole, and so is everything reached
// from it through corners and across seams: the first side with a crossing that is reached that way tells.
inline bool lineStatus(Ctx& C, const TbFace& F, FaceLines& L, int patch, int c, int e, const Iv& r) {
  const auto it = L.at.find({patch, c, e});
  if (it != L.at.end()) {
    const std::vector<LineNode>& v = it->second; int below = -1;
    for (size_t k = 0; k < v.size(); ++k) { if (ivBelow(v[k].r, r)) below = (int)k; else if (!ivBelow(r, v[k].r)) throw refuse("a point on a side of a patch cannot be told apart from an edge of the face that crosses there"); }
    return below >= 0 ? v[(size_t)below].up : !v[0].up;
  }
  const auto fs = L.freeStatus.find({patch, c, e}); if (fs != L.freeStatus.end()) return fs->second != 0;
  const std::vector<std::array<SideMate, 4>>& M = C.seam(F.surf);
  std::set<std::array<int, 3>> seen; std::vector<std::array<int, 3>> queue{{patch, c, e}}; seen.insert(queue[0]); int status = -1;
  for (size_t q = 0; q < queue.size() && status < 0; ++q) {
    const std::array<int, 3> l = queue[q];
    std::vector<std::pair<std::array<int, 3>, int>> nb;  // (side, the end of it that is reached: its running parameter there, or -1 for the whole side)
    nb.push_back({{l[0], 1 - l[1], 0}, l[2]}); nb.push_back({{l[0], 1 - l[1], 1}, l[2]});
    const SideMate& mt = M[(size_t)l[0]][(size_t)sideOfLine(l[1], l[2])];
    if (mt.patch >= 0) { int c2, e2; lineOfSide(mt.side, c2, e2); nb.push_back({{mt.patch, c2, e2}, -1}); }
    for (const auto& x : nb) {
      const auto jt = L.at.find(x.first);
      if (jt != L.at.end()) {
        if (x.second < 0) throw refuse("an edge crosses a seam on one of its two patches only");
        status = x.second == 0 ? (jt->second.front().up ? 0 : 1) : (jt->second.back().up ? 1 : 0); break;
      }
      if (seen.insert(x.first).second) queue.push_back(x.first);
    }
  }
  if (status < 0 && frameOutside(C, F.surf)) status = 0;
  if (status < 0 && !F.uses.empty()) status = frameBySplit(C, F);
  if (status < 0) {
    if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg: face on surface %d (%zu patches, %zu edges): side (%d %d %d), %zu sides reached, %zu sides with crossings:", F.surf, C.T.surfaces[(size_t)F.surf].size(), F.uses.size(), patch, c, e, seen.size(), L.at.size()); for (const auto& kv : L.at) std::printf(" (%d %d %d)x%zu", kv.first[0], kv.first[1], kv.first[2], kv.second.size()); std::printf("\n"); }
    if (!F.uses.empty()) throw refuse("the edges of a face cross no side of a patch of its surface: where the face lies cannot be told (not yet)");
    status = 1;  // (a face without edges: the whole surface)
  }
  for (const auto& l : seen) L.freeStatus[l] = status;
  return status != 0;
}

// ---- points on the curve of two patches, in doubles (for the volume and for telling a branch from another)
struct PairD { const PatchD* P; const PatchD* Q_; };
inline bool newton(const PairD& pq, std::array<double, 4>& y, int fix) {
  for (int it = 0; it < 12; ++it) {
    double X[3], Xu[3], Xv[3], Y[3], Ys[3], Yt[3]; pq.P->eval(y[0], y[1], X, Xu, Xv); pq.Q_->eval(y[2], y[3], Y, Ys, Yt);
    double J[3][4], Am[6][6], Cm[6][6]; int fr[3], m = 0; for (int c = 0; c < 4; ++c) if (c != fix) fr[m++] = c;
    for (int r = 0; r < 3; ++r) { J[r][0] = Xu[r]; J[r][1] = Xv[r]; J[r][2] = -Ys[r]; J[r][3] = -Yt[r]; }
    for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) Am[r][c] = J[r][fr[c]];
    if (!invert(3, Am, Cm)) return false;
    double big = 0; for (int r = 0; r < 3; ++r) { double d = 0; for (int c = 0; c < 3; ++c) d += Cm[r][c] * (X[c] - Y[c]); y[(size_t)fr[r]] -= d; big = std::max(big, std::fabs(d)); }
    if (big <= 1e-14) return true;
  }
  return true;
}
inline void tangentD(const PairD& pq, const std::array<double, 4>& y, double T[4]) {
  double X[3], Xu[3], Xv[3], Y[3], Ys[3], Yt[3]; pq.P->eval(y[0], y[1], X, Xu, Xv); pq.Q_->eval(y[2], y[3], Y, Ys, Yt);
  const double* col[4] = {Xu, Xv, Ys, Yt}; const double sg[4] = {1, 1, -1, -1};
  for (int m = 0; m < 4; ++m) {
    const double* a[3]; double s = 1; int k = 0; for (int c = 0; c < 4; ++c) if (c != m) { a[k++] = col[c]; s *= sg[c]; }
    const double d = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    T[m] = (m % 2 ? -1 : 1) * s * d;
  }
}
// the samples of an arc made dense: no step longer than h in any parameter
inline std::vector<std::array<double, 4>> dense(const PairD& pq, const std::vector<std::array<double, 4>>& in, double h) {
  std::vector<std::array<double, 4>> out;
  for (size_t k = 0; k + 1 < in.size(); ++k) {
    double len = 0; int fix = 0; for (int c = 0; c < 4; ++c) { const double d = std::fabs(in[k + 1][(size_t)c] - in[k][(size_t)c]); if (d > len) { len = d; fix = c; } }
    const int sub = std::max(1, (int)std::ceil(len / h));
    for (int e = 0; e < sub; ++e) { std::array<double, 4> y; for (int c = 0; c < 4; ++c) y[(size_t)c] = in[k][(size_t)c] + (in[k + 1][(size_t)c] - in[k][(size_t)c]) * e / sub; if (e > 0) newton(pq, y, fix); out.push_back(y); }
  }
  if (!in.empty()) out.push_back(in.back());
  return out;
}
inline const std::vector<std::pair<double, double>>& gauss16() {
  static const std::vector<std::pair<double, double>> g = [] {
    const double x[8] = {0.0950125098376374, 0.2816035507792589, 0.4580167776572274, 0.6178762444026438, 0.7554044083550030, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499};
    const double w[8] = {0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767, 0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541};
    std::vector<std::pair<double, double>> r; for (int i = 0; i < 8; ++i) { r.push_back({0.5 - 0.5 * x[i], 0.5 * w[i]}); r.push_back({0.5 + 0.5 * x[i], 0.5 * w[i]}); } return r; }();
  return g;
}
// P_k(u, v) = the integral over [0, v] of (X - o)_k N_k, N = X_u x X_v: the three fluxes under the point (u, v) of a patch
inline void fluxBelow(const PatchD& D, double u, double v, const double o[3], double P[3]) {
  P[0] = P[1] = P[2] = 0;
  for (const auto& g : gauss16()) {
    double X[3], Xu[3], Xv[3]; D.eval(u, v * g.first, X, Xu, Xv);
    const double N[3] = {Xu[1] * Xv[2] - Xu[2] * Xv[1], Xu[2] * Xv[0] - Xu[0] * Xv[2], Xu[0] * Xv[1] - Xu[1] * Xv[0]};
    for (int k = 0; k < 3; ++k) P[k] += (X[k] - o[k]) * N[k] * g.second * v;
  }
}

// the 3D points of an edge (doubles), dense
inline std::vector<std::array<double, 3>> edgePolyline(Ctx& C, const TbEdge& e, double h = 0.05) {
  std::vector<std::array<double, 3>> out; const TbPair& pr = C.pair(e.si, e.sj);
  for (const TbStep& st : e.steps) {
    const PatchD& P = C.D(e.si, pr.pa[(size_t)st.a]); const PairD pq{&P, &C.D(e.sj, pr.pb[(size_t)st.b])};
    for (const auto& y : dense(pq, arcSamples(C.PI(e.si, e.sj, st.a, st.b), C.A(e.si, e.sj, st.a, st.b), st.n0, st.n1), h)) { std::array<double, 3> X; P.eval(y[0], y[1], X.data()); out.push_back(X); }
  }
  return out;
}

// ---- walking the curves of two surfaces across the seams
struct Walker {
  Ctx& C; int i, j; const TbPair& pr;
  Walker(Ctx& c, int si, int sj) : C(c), i(si), j(sj), pr(c.pair(si, sj)) {}
  const SsiNode& node(int a, int b, int n) const { return pr.I.pairs[(size_t)a][(size_t)b].nodes[(size_t)n]; }
  // from the node n of the pair (a, b), which the curve has just reached: where it goes on (false: it ends there - a border of a surface)
  bool across(int& a, int& b, int& n) const {
    const SsiNode& nd = node(a, b, n); if (nd.kind != 0) return true;
    const auto& mt = pr.I.mate[(size_t)a][(size_t)b]; if ((size_t)n >= mt.size() || mt[(size_t)n][0] < 0) return false;
    const std::array<int, 3> m = mt[(size_t)n]; a = m[0]; b = m[1]; n = m[2]; return true;
  }
  // one arc on from the node n of (a, b) (after `across`): false when there is none
  bool step(int a, int b, int n, TbStep& st) { const int to = C.A(i, j, a, b).nxt[(size_t)n]; if (to < 0) return false; st = TbStep{a, b, n, to}; return true; }
};
struct Chain { std::vector<TbStep> steps; bool closed = false; int v0 = -1, v1 = -1; bool dead = false; };
// Every piece of the curves of two surfaces between two points where it is cut (stop(vertex number): cut there) and
// every closed curve that is cut nowhere. A piece that runs into a border of a surface is marked dead.
inline std::vector<Chain> chainsOf(Ctx& C, int i, int j, const std::function<bool(int)>& stop) {
  Walker W(C, i, j); const TbPair& pr = W.pr; std::vector<Chain> out; std::set<std::array<int, 3>> used;  // (a, b, n0) of the arcs taken
  const int nA = (int)pr.I.pairs.size();
  auto walk = [&](int a, int b, int n, bool fromStop) {
    Chain ch; const std::array<int, 3> start{a, b, n}; if (fromStop) ch.v0 = W.node(a, b, n).coord;
    for (int guard = 0;; ++guard) {
      if (guard > 10000000) throw BoolError("internal", "trimmed B-rep: a curve does not end");
      TbStep st; if (!W.step(a, b, n, st)) { ch.dead = true; break; }
      if (!used.insert({a, b, n}).second) throw BoolError("internal", "trimmed B-rep: an arc reached twice");
      ch.steps.push_back(st); n = st.n1;
      const SsiNode& nd = W.node(a, b, n);
      if (nd.kind == 2 && stop(nd.coord)) { ch.v1 = nd.coord; break; }
      if (!W.across(a, b, n)) { ch.dead = true; break; }
      if (!fromStop && std::array<int, 3>{a, b, n} == start) { ch.closed = true; break; }
    }
    if (!ch.closed && (ch.v0 < 0 || ch.v1 < 0)) ch.dead = true;
    if (!ch.steps.empty()) out.push_back(std::move(ch));
  };
  // 1. from every point where the curves are cut; 2. from every point where a curve comes in over a border of a surface;
  // 3. what is left is closed and cut nowhere
  for (int pass = 0; pass < 3; ++pass)
    for (int a = 0; a < nA; ++a) for (int b = 0; b < (int)pr.I.pairs[(size_t)a].size(); ++b) {
      const PatchIntersection& PI = pr.I.pairs[(size_t)a][(size_t)b]; const Arcs& A = C.A(i, j, a, b); const auto& mt = pr.I.mate[(size_t)a][(size_t)b];
      for (int n = 0; n < (int)PI.nodes.size(); ++n) {
        if (A.nxt[(size_t)n] < 0 || used.count({a, b, n})) continue;
        const SsiNode& nd = PI.nodes[(size_t)n];
        if (pass == 0) { if (nd.kind == 2 && stop(nd.coord)) walk(a, b, n, true); }
        else if (pass == 1) { if (nd.kind == 0 && A.prv[(size_t)n] < 0 && ((size_t)n >= mt.size() || mt[(size_t)n][0] < 0)) walk(a, b, n, false); }
        else walk(a, b, n, false);
      }
    }
  return out;
}

// ---- the pieces of the curve of two surfaces that run ALONG A SIDE OF A PATCH (2026-12-19, work-equator36)
// Where a side of a patch of one surface lies on the other surface - the plane of a face in the plane of the circle in
// which the patches of a sphere or a torus meet, a plane along a ruling between two patches of a cylinder -
// intersectSurfaces proves that piece of the curve and gives it as a curve of its own kind (SsiCurve::seam >= 0), once
// from each of the two patches along the side (the second is a shadow). arcsOf leaves such curves out - no edge of a
// TbSolid runs along a side of a patch - and so chainsOf does not have them: THE CHAINS ARE NOT ALL OF THE CURVE where
// such a piece exists, and "no chain" is no proof of "no curve". Until this date nobody asked: a whole ball or torus
// cut by a plane in such a circle was taken as not cut at all, and placed as a whole by one of its points - a wrong
// solid, returned without a refusal. Whoever concludes anything from the chains of two surfaces (a Boolean, a cut, the
// check that two faces do not cross) asks seamPieces first, and refuses a piece that it cannot prove outside a face.
struct SeamPiece { int a = 0, b = 0, c = 0; bool first = true; int patch = 0, cc = 0, ee = 0; Iv r{0, 1}; };  // curve c of the pair (a, b); on the side (cc fixed at ee) of the patch `patch` of the first / second surface; r: the range of its running parameter
inline std::vector<SeamPiece> seamPieces(const TbPair& pr) {
  std::vector<SeamPiece> out;
  for (size_t a = 0; a < pr.I.pairs.size(); ++a) for (size_t b = 0; b < pr.I.pairs[a].size(); ++b) {
    const PatchIntersection& PI = pr.I.pairs[a][b];
    for (size_t c = 0; c < PI.curves.size(); ++c) {
      const SsiCurve& cv = PI.curves[c]; if (cv.seam < 0 || cv.nodes.empty()) continue;
      if (a < pr.I.shadow.size() && b < pr.I.shadow[a].size() && c < pr.I.shadow[a][b].size() && pr.I.shadow[a][b][c]) continue;  // (the same piece, found from the patch across the side)
      SeamPiece s; s.a = (int)a; s.b = (int)b; s.c = (int)c; const int coord = cv.seam / 2; s.first = coord < 2; s.cc = coord % 2; s.ee = cv.seam % 2;
      s.patch = s.first ? (a < pr.pa.size() ? pr.pa[a] : (int)a) : (b < pr.pb.size() ? pr.pb[b] : (int)b);
      const size_t tc = (size_t)((s.first ? 0 : 2) + 1 - s.cc); const Iv &x0 = PI.nodes[(size_t)cv.nodes.front()].x[tc], &x1 = PI.nodes[(size_t)cv.nodes.back()].x[tc];
      s.r = Iv{std::min(x0.lo, x1.lo), std::max(x0.hi, x1.hi)}; out.push_back(s);
    }
  }
  return out;
}
// Is such a piece inside the face F - a face of the surface on whose patch's side the piece lies? 0: proved outside
// (lineStatus: where the face is along the sides of the patches of its surface is known exactly from the crossings of
// its edges - faceLines -, and between two crossings a side is inside or outside as a whole); 1: inside, or not told.
inline int seamPieceInFace(Ctx& C, const TbFace& F, FaceLines& L, const SeamPiece& s) {
  if (F.uses.empty()) return 1;  // (a face without edges: the whole surface)
  try {
    const auto it = L.at.find({s.patch, s.cc, s.ee});
    if (it != L.at.end()) { for (const LineNode& n : it->second) if (!(n.r.hi < s.r.lo || s.r.hi < n.r.lo)) return 1; }  // (an edge of the face crosses the side within the piece)
    else { const SideMate& mt = C.seam(F.surf)[(size_t)s.patch][(size_t)sideOfLine(s.cc, s.ee)];  // (crossings told for the patch across the side only: not told here)
      if (mt.patch >= 0) { int c2, e2; lineOfSide(mt.side, c2, e2); if (L.at.count({mt.patch, c2, e2})) return 1; } }
    const double m = 0.5 * (s.r.lo + s.r.hi);
    return lineStatus(C, F, L, s.patch, s.cc, s.ee, Iv{m, m}) ? 1 : 0;
  } catch (const BoolError& e) { if (e.stage == "internal") throw; return 1; } catch (const std::runtime_error&) { return 1; }
}
// What is told when such a piece is refused (for the one who tries again on other patches, tbSeamsAway of
// tb_boolean.hpp): the sides of patches - their control points - along which a curve of the two solids was found.
inline std::vector<std::vector<H4>>& tbSeamRefused() { static std::vector<std::vector<H4>> sides; return sides; }
inline const char* tbSeamRefusal() { return "a piece of the curve of two faces runs along a side of a patch"; }
// (for the measurements: pieces along sides of patches met by Booleans; those proved outside the faces; refusals; solids built again on other patches)
struct TbSeamStats { int pieces = 0, outside = 0, refused = 0, moved = 0; };
inline TbSeamStats& tbSeamStats() { static TbSeamStats s; return s; }

// ---- one pair of patches traced again with more vertices on its curve; the arcs of every edge there put in terms of the new nodes
inline SsiNode vertexNode(const TbVertex& V, int id, int x, int y) {
  SsiNode n; n.kind = 2; n.coord = id; int kx = -1, ky = -1; for (int k = 0; k < 3; ++k) { if (V.s[k] == x) kx = k; if (V.s[k] == y) ky = k; }
  for (int c = 0; c < 2; ++c) { n.x[c] = V.pt.x[2 * kx + c]; n.unique[c] = V.pt.unique[2 * kx + c]; n.x[2 + c] = V.pt.x[2 * ky + c]; n.unique[2 + c] = V.pt.unique[2 * ky + c]; }
  return n;
}
inline PatchIntersection retrace(const TbSolid& T, int i, int j, const TbPair& pr, int a, int b, const std::vector<SsiNode>& extras, const SsiOptions& opt) {
  const PatchIntersection& old = pr.I.pairs[(size_t)a][(size_t)b];
  for (const SsiNode& x : extras) for (const SsiNode& o : old.nodes) if (o.kind == 2 && o.coord != x.coord) { bool meet = true; for (int c = 0; c < 4; ++c) if (x.x[c].hi < o.x[c].lo || o.x[c].hi < x.x[c].lo) meet = false; if (meet) { if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: retrace: surfaces %d %d, patches %d %d: the new point %d meets the old vertex %d: (%.12g %.12g | %.12g %.12g) width %.3g against (%.12g %.12g | %.12g %.12g) width %.3g%c", i, j, a, b, x.coord, o.coord, x.x[0].lo, x.x[1].lo, x.x[2].lo, x.x[3].lo, x.x[0].hi - x.x[0].lo, o.x[0].lo, o.x[1].lo, o.x[2].lo, o.x[3].lo, o.x[0].hi - o.x[0].lo, 10); throw refuse("two vertices on one edge cannot be told apart (four surfaces through one point: a plane through a vertex)"); } }
  SsiOptions o = opt; o.extraNodes = extras; o.edgeCrossings = nullptr;
  // (the two patches were searched when the pair was made: what was found then, before the curves were followed, is
  //  what would be found now - SsiFront, nurbs_ssi.hpp. Only the following is done again, with the new points.)
  if (tbShortcuts()) { const auto kept = pr.fronts.find({a, b}); o.known = kept != pr.fronts.end() ? kept->second : old.front; }
  PatchIntersection now = intersectPatches(T.surfaces[(size_t)i][(size_t)pr.pa[(size_t)a]], T.surfaces[(size_t)j][(size_t)pr.pb[(size_t)b]], o);
  if (tbShortcuts() && now.front && now.front != old.front) pr.fronts[{a, b}] = now.front;
  size_t plain = 0; for (const SsiNode& n : old.nodes) if (n.kind != 2) ++plain;
  size_t plainNow = 0; for (const SsiNode& n : now.nodes) if (n.kind != 2) ++plainNow;
  if (plain != plainNow) throw BoolError("internal", "trimmed B-rep: a pair of patches traced again has other points");
  for (size_t n = 0; n < plain; ++n) { const SsiNode &x = old.nodes[n], &y = now.nodes[n]; bool same = x.kind == y.kind && x.coord == y.coord && x.side == y.side; for (int c = 0; c < 4 && same; ++c) if (x.x[c].hi < y.x[c].lo || y.x[c].hi < x.x[c].lo) same = false; if (!same) throw BoolError("internal", "trimmed B-rep: a pair of patches traced again has its points in another order"); }
  return now;
}
// the arc n0 -> n1 of the old tracing in the new one: n0 -> (new vertices) -> n1
inline std::vector<TbStep> remap(const Arcs& now, const PatchIntersection& PI, const TbStep& st) {
  std::vector<TbStep> out; int n = st.n0;
  for (int guard = 0; guard < 100000; ++guard) {
    const int to = now.nxt[(size_t)n]; if (to < 0) break;
    out.push_back(TbStep{st.a, st.b, n, to}); if (to == st.n1) return out;
    if (PI.nodes[(size_t)to].kind != 2) break;
    n = to;
  }
  throw BoolError("internal", "trimmed B-rep: an arc is not found in the pair of patches traced again");
}

// the part u in [c, 1] of a patch (de Casteljau, exact)
inline BezierPatch upperU(const BezierPatch& B, const Q& c) {
  BezierPatch R = B; const int nv = B.dv + 1, n = B.du; R.u0 = B.u0 + (B.u1 - B.u0) * c;
  for (int j = 0; j < nv; ++j) {
    std::vector<H4> col((size_t)n + 1); for (int i = 0; i <= n; ++i) col[(size_t)i] = B.h[(size_t)(i * nv + j)];
    R.h[(size_t)(n * nv + j)] = col[(size_t)n];
    for (int lvl = 1; lvl <= n; ++lvl) { for (int i = 0; i <= n - lvl; ++i) for (int k = 0; k < 4; ++k) col[(size_t)i][k] = col[(size_t)i][k] * (Q(1) - c) + col[(size_t)i + 1][k] * c; R.h[(size_t)((n - lvl) * nv + j)] = col[(size_t)(n - lvl)]; }
  }
  return R;
}
// A node (kind 0) of the curve of two patches, one of them the part of a patch beyond a line u = c (ax 0) or v = c
// (ax 1) - `first`: that part is the first of the two: is it a point where the curve crosses the line (the low side of
// the part)? Refused: a node ON the line that is also on a side of the other patch or in a corner of the part (the line
// passes through a corner), and every node of a curve that is a side of a patch or runs along one, wherever it is
// (where such a curve meets the line is not told by the coordinates its nodes name). Any other node that is not on
// the line says nothing about the line: the far corner of the patch, where a side of the other patch crosses a side
// of it - the curve of the whole patch has that node already. (Until 2026-12-10 such a node refused the line; two
// solids whose patches have one height have it on every line, and no line could tell.)
// the part v in [c, 1] of a patch (de Casteljau, exact), as upperU
inline BezierPatch upperVOf(const BezierPatch& B, const Q& c) {
  BezierPatch R = B; const int nv = B.dv + 1, n = B.dv; R.v0 = B.v0 + (B.v1 - B.v0) * c;
  for (int i = 0; i <= B.du; ++i) {
    std::vector<H4> col((size_t)n + 1); for (int j = 0; j <= n; ++j) col[(size_t)j] = B.h[(size_t)(i * nv + j)];
    R.h[(size_t)(i * nv + n)] = col[(size_t)n];
    for (int lvl = 1; lvl <= n; ++lvl) { for (int j = 0; j <= n - lvl; ++j) for (int k = 0; k < 4; ++k) col[(size_t)j][k] = col[(size_t)j][k] * (Q(1) - c) + col[(size_t)j + 1][k] * c; R.h[(size_t)(i * nv + (n - lvl))] = col[(size_t)(n - lvl)]; }
  }
  return R;
}
inline bool onLowSide(const SsiNode& nd, bool first, int ax) {
  if (nd.exact) {
    const int low = ax ? 0 : 3, mine = first ? nd.onP : nd.onQ, other = first ? nd.onQ : nd.onP;
    const bool on = mine == low || mine == 4 + low || mine == 4 + (low + 1) % 4;
    if (!on) return false;
    if (mine != low || other != 8) throw refuse("a line across a patch passes through a corner");
    return true;
  }
  if (nd.seam != 0 || nd.seamEnd) throw refuse("a line across a patch passes through a corner");
  const int fx = (first ? 0 : 2) + ax;
  const bool on1 = nd.coord == fx && nd.side == 0, on2 = nd.coord2 == fx && nd.side2 == 0;
  if (!on1 && !on2) return false;
  if (nd.coord2 >= 0) throw refuse("a line across a patch passes through a corner");
  return true;
}
// A face none of whose edges crosses a side of a patch: the sides of the patches are all inside it or all outside.
// Which: along a line u = c through one of its edges, on the patch that edge lies in. The points where the curves of
// that patch with the other surfaces cross the line are the points on the side u = c of the part u >= c of the patch
// (intersectPatches: all of them, each proved); each is put on the curve of the whole patch as one more point, which
// tells whether it lies on an edge of the face; between those that do, the line is alternately inside and outside,
// and its end v = 0 is a point of a side of the patch. 1: inside, 0: outside; refused where this cannot be proved.
// The points where the edges of a face cross the line u = c of patch p of its surface, in order, each with the side
// on which the face goes on. false (and why) when that cannot be proved for this line.
// (quick: the points on the line are asked of sidePoints - the search of that one side of the part of the patch, the
//  same boxes - instead of the whole of intersectPatches, whose other sides, turning points and curves nobody reads
//  here; where sidePoints does not tell, the line does not tell. lineAcross, below, asks quick first and, where that
//  does not tell or refuses, the whole way as before: what the whole way tells is told as before, and a line may tell
//  now where the whole way refused the pair for something that is not on the line.)
// (ax 1: the line v = c instead, its points in the order of u - for an edge that runs along a line u = c, which no
//  such line crosses: a meridian of a sphere or a torus, the long edges of a narrow face. The same proof with the two
//  parameters exchanged, as lineAcross2 of tb_boolean.hpp has had it. 2026-12-13.)
inline bool lineAcrossIn(Ctx& C, const TbFace& F, int p, double cD, std::vector<LineNode>& v, std::string& why, bool quick, int ax = 0) {
  TbTick tickAll(quick ? "lineAcross.quick" : "lineAcross"); const TbSolid& T = C.T; const Q c = Q::fromDouble(cD); v.clear();
  const BezierPatch sub = ax ? upperVOf(T.surfaces[(size_t)F.surf][(size_t)p], c) : upperU(T.surfaces[(size_t)F.surf][(size_t)p], c);
  try {
    for (const TbUse& u : F.uses) {
      const TbEdge& e = T.edges[(size_t)u.edge]; const TbPair& pr = C.pair(e.si, e.sj); const bool first = F.surf == e.si; const int base = first ? 0 : 2, ob = 2 - base, so = otherSurface(e, F.surf);
      std::set<std::pair<int, int>> ab; for (const TbStep& st : e.steps) if ((first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b]) == p) ab.insert({st.a, st.b});
      for (const auto& x : ab) {
        const int pOth = first ? pr.pb[(size_t)x.second] : pr.pa[(size_t)x.first];
        const BezierPatch& oth = T.surfaces[(size_t)so][(size_t)pOth];
        SsiOptions o = C.opt; o.extraNodes.clear(); o.edgeCrossings = nullptr;
        std::unique_ptr<TbTick> tk(new TbTick(quick ? "lineAcross.side" : "lineAcross.intersect")); PatchIntersection J;
        if (!quick) J = first ? intersectPatches(sub, oth, o) : intersectPatches(oth, sub, o);
        else if (!(first ? sidePoints(sub, oth, ax, 0, o, J.nodes) : sidePoints(oth, sub, 2 + ax, 0, o, J.nodes))) { why = "the points on a line across a patch are not told by its side alone"; return false; }
        tk.reset();
        std::vector<SsiNode> ex; const auto xt = pr.extras.find(x); if (xt != pr.extras.end()) ex = xt->second; const size_t had = ex.size();
        for (const SsiNode& nd : J.nodes) {
          if (nd.kind != 0) continue;
          if (!onLowSide(nd, first, ax)) continue;  // (side 3 of a patch: u = 0; side 0: v = 0)
          SsiNode y = nd; y.kind = 2; y.coord = -100 - (int)(ex.size() - had); y.coord2 = -1; y.cross = -1; y.exact = false; y.onP = y.onQ = -1;
          y.unique[base + ax] = Iv{std::nextafter(cD + (1 - cD) * nd.unique[base + ax].lo, -1e300), std::nextafter(cD + (1 - cD) * nd.unique[base + ax].hi, 1e300)}; y.x[base + ax] = Iv{cD, cD};
          ex.push_back(y);
        }
        if (ex.size() == had) continue;
        tk.reset(new TbTick("lineAcross.retrace")); const PatchIntersection now = retrace(T, e.si, e.sj, pr, x.first, x.second, ex, C.opt); tk.reset(); const Arcs A = arcsOf(now);
        for (const TbStep& st : e.steps) {
          if (st.a != x.first || st.b != x.second) continue;
          const std::vector<TbStep> r = remap(A, now, st);
          for (size_t k = 0; k + 1 < r.size(); ++k) {
            const SsiNode& nd = now.nodes[(size_t)r[k].n1]; if (nd.kind != 2 || nd.coord > -100) continue;
            Z Du[3], Dv[3], N[3]; frameZ(C.I(F.surf, p), zOf(nd.x[base]), zOf(nd.x[base + 1]), Du, Dv); normalZ(C.I(so, pOth), zOf(nd.x[ob]), zOf(nd.x[ob + 1]), N);
            const int sg = sgn(dotZ(ax ? Du : Dv, N)); if (sg == 2) throw refuse("a line across a patch touches an edge");
            v.push_back(LineNode{nd.x[base + 1 - ax], sg == u.side, u.edge});
          }
        }
      }
    }
  } catch (const BoolError& er) { if (er.stage == "internal") throw; why = er.what(); return false; }
  catch (const std::runtime_error& er) { why = er.what(); return false; }
  std::sort(v.begin(), v.end(), [](const LineNode& a, const LineNode& b) { return a.r.lo < b.r.lo; });
  for (size_t k = 0; k + 1 < v.size(); ++k) if (!ivBelow(v[k].r, v[k + 1].r)) { why = "two edges cross a line across a patch closer than can be told apart"; return false; }
  for (size_t k = 0; k + 1 < v.size(); ++k) if (v[k].up == v[k + 1].up) throw refuse("along a line across a patch the face is not alternately inside and outside between its edges (the rings do not bound a region)");
  return true;
}
inline bool lineAcross(Ctx& C, const TbFace& F, int p, double cD, std::vector<LineNode>& v, std::string& why, int ax = 0) {
  if (tbShortcuts()) {
    std::string w;
    try { if (lineAcrossIn(C, F, p, cD, v, w, true, ax)) return true; } catch (const BoolError&) {} catch (const std::runtime_error&) {}
  }
  return lineAcrossIn(C, F, p, cD, v, why, false, ax);
}
// the places to draw such a line through: (patch, u) of the points of some arcs, those first where the curve runs most across the lines u = c
struct LineCand { int patch; double u, w; int ax = 0; };  // (ax 1: the line v = u instead)
inline void lineCands(Ctx& C, int si, int sj, const std::vector<TbStep>& steps, bool first, std::vector<LineCand>& cands) {
  const TbPair& pr = C.pair(si, sj); const size_t base = first ? 0 : 2;
  for (const TbStep& st : steps) {
    const std::vector<std::array<double, 4>> sm = arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C.A(si, sj, st.a, st.b), st.n0, st.n1);
    for (size_t k = 1; k + 1 < sm.size(); ++k) { const double du = std::fabs(sm[k + 1][base] - sm[k - 1][base]), dv = std::fabs(sm[k + 1][base + 1] - sm[k - 1][base + 1]); cands.push_back(LineCand{first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b], sm[k][base], du / (du + dv + 1e-300)}); }
  }
  std::sort(cands.begin(), cands.end(), [](const LineCand& a, const LineCand& b) { return a.w > b.w; });
}
// more places for such a line: points between the two ends of an arc of two points (a straight edge in a flat patch has
// no inner point, and lineCands gives none for it)
inline void lineCandsStraight(Ctx& C, int si, int sj, const std::vector<TbStep>& steps, bool first, std::vector<LineCand>& cands) {
  const TbPair& pr = C.pair(si, sj); const size_t base = first ? 0 : 2;
  for (const TbStep& st : steps) {
    const std::vector<std::array<double, 4>> sm = arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C.A(si, sj, st.a, st.b), st.n0, st.n1); if (sm.size() != 2) continue;
    const double du = std::fabs(sm[1][base] - sm[0][base]), dv = std::fabs(sm[1][base + 1] - sm[0][base + 1]);
    for (double t : {0.5, 0.3125, 0.71875}) cands.push_back(LineCand{first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b], sm[0][base] + t * (sm[1][base] - sm[0][base]), du / (du + dv + 1e-300)});
  }
  std::stable_sort(cands.begin(), cands.end(), [](const LineCand& a, const LineCand& b) { return a.w > b.w; });
}
// A face none of whose edges crosses a side of a patch: the sides of the patches are all inside it or all outside.
// Which: along a line u = c through one of its edges, on the patch that edge lies in. The points where the curves of
// that patch with the other surfaces cross the line are the points on the side u = c of the part u >= c of the patch
// (intersectPatches: all of them, each proved); each is put on the curve of the whole patch as one more point, which
// tells whether it lies on an edge of the face; between those that do, the line is alternately inside and outside,
// and its end v = 0 is a point of a side of the patch. 1: inside, 0: outside; refused where this cannot be proved.
inline int frameBySplit1(Ctx& C, const TbFace& F);
inline int frameBySplit(Ctx& C, const TbFace& F) {
  const TbSolid& T = C.T;
  if (!C.keepSplit || T.faces.empty() || &F < &T.faces.front() || &F > &T.faces.back()) return frameBySplit1(C, F);
  const size_t f = (size_t)(&F - &T.faces.front()); const auto known = C.split.find(f); if (known != C.split.end()) return known->second;
  const int st = frameBySplit1(C, F); C.split[f] = st; return st;
}
inline int frameBySplit1(Ctx& C, const TbFace& F) {
  TbTick tick("frameBySplit"); const TbSolid& T = C.T; std::vector<LineCand> cands;
  for (const TbUse& u : F.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; lineCands(C, e.si, e.sj, e.steps, F.surf == e.si, cands); }
  std::sort(cands.begin(), cands.end(), [](const LineCand& a, const LineCand& b) { return a.w > b.w; });
  std::string last = "no point of an edge to draw a line through"; int tried = 0; std::set<std::pair<int, long long>> seenC;
  for (const LineCand& cd : cands) {
    const long long grid = std::llround(cd.u * 4096); if (grid < 64 || grid > 4032 || !seenC.insert({cd.patch, grid / 64}).second) continue;
    if (++tried > 6) break;
    std::vector<LineNode> v; if (!lineAcross(C, F, cd.patch, (double)grid / 4096, v, last) || v.empty()) continue;
    if (v.front().up == v.back().up) throw refuse("a line across a patch starts and ends on different sides of the face, and no edge of the face crosses a side of the patch (the rings do not bound a region)");
    return v.front().up ? 0 : 1;
  }
  // (where none of those lines tells: through the straight edges of the face too - the same proof, more lines)
  std::vector<LineCand> more; for (const TbUse& u : F.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; lineCandsStraight(C, e.si, e.sj, e.steps, F.surf == e.si, more); }
  tried = 0; std::set<std::pair<int, long long>> seenG;  // (a line of the grid once: a narrow face lies in one band of 64 lines)
  for (const LineCand& cd : more) {
    const long long grid = std::llround(cd.u * 4096); if (grid < 64 || grid > 4032 || !seenG.insert({cd.patch, grid}).second) continue;
    if (++tried > 6) break;
    std::vector<LineNode> v; if (!lineAcross(C, F, cd.patch, (double)grid / 4096, v, last) || v.empty()) continue;
    if (v.front().up == v.back().up) throw refuse("a line across a patch starts and ends on different sides of the face, and no edge of the face crosses a side of the patch (the rings do not bound a region)");
    return v.front().up ? 0 : 1;
  }
  throw refuse("the edges of a face cross no side of a patch of its surface, and where the face lies is not told by a line across the patch either: " + last);
}
// Lines u = c across the patches an edge runs through, finer than the grid of frameBySplit: for every patch, the
// dyadic number of the fewest bits in the middle half of the range of u of the edge's points there (doubles: a choice
// of where to draw the line; what the line tells is proved as for any other). A small face lies between two lines of
// the grid of 4096.
inline void fineLines(Ctx& C, const TbEdge& e, bool first, std::vector<LineCand>& out, int ax = 0) {
  const TbPair& pr = C.pair(e.si, e.sj); const size_t base = (first ? 0 : 2) + (size_t)ax; std::map<int, std::pair<double, double>> range;
  for (const TbStep& st : e.steps) { const int p = first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b];
    for (const auto& sm : arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C.A(e.si, e.sj, st.a, st.b), st.n0, st.n1)) { auto it = range.find(p); if (it == range.end()) range[p] = {sm[base], sm[base]}; else { it->second.first = std::min(it->second.first, sm[base]); it->second.second = std::max(it->second.second, sm[base]); } } }
  for (const auto& kv : range) { const double a = kv.second.first, b = kv.second.second, lo = a + 0.25 * (b - a), hi = a + 0.75 * (b - a); if (!(lo < hi) || !(lo > 0) || !(hi < 1)) continue;
    for (int k = 1; k <= 50; ++k) { const double step = std::ldexp(1.0, -k), c = std::ceil(lo / step) * step; if (c <= hi && c > 0 && c < 1) { out.push_back(LineCand{kv.first, c, b - a, ax}); break; } } }
}
// A flat face (one flat patch) whose edges are all straight - every other surface a plane: is the face the part of
// its plane INSIDE its rings (0), or the rest of the plane (1)? -1: not told this way.
// Along a direction d of the plane one vertex X of the face lies strictly beyond all its others (the boxes of the
// vertices, proved; vertices that are one point - tbSame - count once). The edges are straight between vertices, so
// every point of every edge but X lies behind X along d, and the ray from X along d meets no edge: all of it is in
// the face or all of it is not, out to the border of the patch. Exactly two edges end in X; both leave it backwards
// along d, so of the two parts of the plane between them at X the one that holds the ray is the larger. The face is
// the smaller part - the one on the side of the first edge's other plane to which the second edge leaves - exactly
// when the ray, and with it the border, is outside the face. That side is the sign of one rational number: the
// normal of the other plane of the first edge times the direction of the second (and the same with the two edges
// exchanged: both must say the same).
inline int flatByVertex(Ctx& C, const TbFace& F) {
  const TbSolid& T = C.T; const auto& SA = T.surfaces[(size_t)F.surf]; if (SA.size() != 1 || F.uses.empty()) return -1; const FlatPatch fa = flatPatch(SA[0]); if (!fa.flat || SA[0].du != 1 || SA[0].dv != 1) return -1;
  struct End { int v, use; }; std::vector<End> ends; std::vector<FlatPatch> other(F.uses.size());
  for (size_t ui = 0; ui < F.uses.size(); ++ui) { const TbEdge& e = T.edges[(size_t)F.uses[ui].edge]; if (e.closed) return -1;
    const auto& SO = T.surfaces[(size_t)otherSurface(e, F.surf)]; if (SO.size() != 1 || !(other[ui] = flatPatch(SO[0])).flat) return -1;
    ends.push_back(End{tbSame(T, e.v0), (int)ui}); ends.push_back(End{tbSame(T, e.v1), (int)ui}); }
  std::map<int, std::array<Z, 3>> box;
  for (const End& en : ends) { if (box.count(en.v)) continue; const TbVertex& V = T.vertices[(size_t)en.v]; Z X[3]; if (!boxInSpace(C.I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X)) return -1; box[en.v] = {{X[0], X[1], X[2]}}; }
  const V3 o = fromH(SA[0].h[0]), a = fromH(SA[0].h[2]) - o, b = fromH(SA[0].h[1]) - o;  // (two directions of the plane: the legs of the patch)
  const int mix[10][2] = {{1, 0}, {0, 1}, {-1, 0}, {0, -1}, {1, 1}, {1, -1}, {-1, 1}, {-1, -1}, {2, 1}, {-1, 2}};
  for (const auto& m : mix) {
    const V3 d = a * Q(m[0]) + b * Q(m[1]); if (isZero(d)) continue;
    int best = -1; Z hb{0, 0}; std::map<int, Z> h;
    for (const auto& kv : box) { const Z t = zOf(d[0]) * kv.second[0] + zOf(d[1]) * kv.second[1] + zOf(d[2]) * kv.second[2]; h[kv.first] = t; if (best < 0 || t.lo > hb.lo) { best = kv.first; hb = t; } }
    bool strict = true; for (const auto& kv : h) if (kv.first != best && !(kv.second.hi < hb.lo)) strict = false;
    if (!strict) continue;
    std::vector<int> at; for (const End& en : ends) if (en.v == best) at.push_back(en.use);
    if (at.size() != 2 || at[0] == at[1]) continue;
    int says[2] = {0, 0}; bool told = true;
    for (int k = 0; k < 2 && told; ++k) { const int u1 = at[(size_t)k], u2 = at[(size_t)(1 - k)];
      V3 t2 = cross(fa.n, other[(size_t)u2].n); const int back = dot(d, t2).sign(); if (back == 0) { told = false; break; } if (back > 0) t2 = t2 * Q(-1);  // (the direction in which the second edge leaves X: backwards along d)
      const int sd = dot(other[(size_t)u1].n, t2).sign() * other[(size_t)u1].orient; if (sd == 0) { told = false; break; }
      says[k] = sd == F.uses[(size_t)u1].side ? 0 : 1; }
    if (!told) continue;
    if (says[0] != says[1]) throw refuse("the two edges of a flat face at a vertex: the sides on which the face lies along them do not bound one part of the plane");
    return says[0];
  }
  return -1;
}
// A flat face none of whose edges crosses a side of its patch, whose border counts as outside the face because it is
// outside the solid (frameOutside): is it the part of its plane inside its rings (0) or the rest (1)? Proved: by a
// vertex (flatByVertex: straight edges), else by a line across the patch (frameBySplit, and where the lines of its
// grid do not tell, by finer ones - the same proof). Refused where none of these tells.
inline int flatInside(Ctx& C, const TbFace& F) {
  { TbTick tick("check.flat.vertex"); const int st = flatByVertex(C, F); if (st >= 0) return st; }
  TbTick tick("check.flat.line"); std::string first;
  try { return frameBySplit(C, F); } catch (const BoolError& er) { if (er.stage == "internal" || std::string(er.what()).find("is not told by a line across the patch either") == std::string::npos) throw; first = er.what(); }  // (a line that says the rings bound no region: refused as it is; only where no line of the grid tells, finer ones are drawn)
  std::vector<LineCand> cands; for (int ax = 0; ax < 2; ++ax) for (const TbUse& u : F.uses) { const TbEdge& e = C.T.edges[(size_t)u.edge]; fineLines(C, e, F.surf == e.si, cands, ax); }  // (lines u = c and lines v = c)
  std::stable_sort(cands.begin(), cands.end(), [](const LineCand& x, const LineCand& y) { return x.w > y.w; });  // (the edges that reach farthest across the lines first)
  int tried = 0; std::string last;
  for (const LineCand& cd : cands) { if (++tried > 10) break;
    std::vector<LineNode> v; if (!lineAcross(C, F, cd.patch, cd.u, v, last, cd.ax) || v.empty()) continue;
    if (v.front().up == v.back().up) throw refuse("a line across a patch starts and ends on different sides of the face, and no edge of the face crosses a side of the patch (the rings do not bound a region)");
    return v.front().up ? 0 : 1; }
  if (std::getenv("GEONEL_TBDBG")) { std::fprintf(stderr, "dbg: flatInside: face on surface %d, %zu edges, %zu finer lines, last: %s;", F.surf, F.uses.size(), cands.size(), last.c_str());
    for (const TbUse& u : F.uses) { const TbEdge& e = C.T.edges[(size_t)u.edge]; const TbPair& pr = C.pair(e.si, e.sj); const size_t base = F.surf == e.si ? 0 : 2; std::fprintf(stderr, " edge %d (closed %d):", u.edge, (int)e.closed);
      for (const TbStep& st : e.steps) { const auto sm = arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C.A(e.si, e.sj, st.a, st.b), st.n0, st.n1); std::fprintf(stderr, " [%zu points: (%.9f %.9f) .. (%.9f %.9f)]", sm.size(), sm.front()[base], sm.front()[base + 1], sm.back()[base], sm.back()[base + 1]); } }
    std::fprintf(stderr, "%c", 10); }
  throw BoolError("unsupported", first);
}
// The rings of a face: its edges joined at their ends (the numbers of its uses; a closed edge is a ring by itself).
inline std::vector<std::vector<size_t>> ringsOfFace(const TbSolid& T, const TbFace& F) {
  std::map<int, size_t> at; std::vector<size_t> up(F.uses.size()); for (size_t k = 0; k < up.size(); ++k) up[k] = k;
  auto top = [&](size_t k) { while (up[k] != k) k = up[k] = up[up[k]]; return k; };
  for (size_t k = 0; k < F.uses.size(); ++k) { const TbEdge& e = T.edges[(size_t)F.uses[k].edge]; if (e.closed) continue;
    for (int v : {e.v0, e.v1}) { const auto it = at.emplace(tbSame(T, v), k).first; up[top(k)] = top(it->second); } }
  std::map<size_t, std::vector<size_t>> by; for (size_t k = 0; k < F.uses.size(); ++k) by[top(k)].push_back(k);
  std::vector<std::vector<size_t>> out; for (auto& kv : by) out.push_back(std::move(kv.second)); return out;
}
// A face of two or more rings, none of whose edges crosses a side of a patch of its surface: its rings, by themselves,
// bound the part of the surface that the sides of its edges say - every ring has the face on the side it says, whatever
// rings of the face lie around it. (A face may be several parts: the cap of a cut, a face of a Boolean. What is refused
// is a ring that says the other side: a hole that lies in no outer ring of ITS face - the hole of another face - or
// inside another hole, an outer ring right inside another.) Proved by lines across the patches (lineAcross), one
// through every ring at least:
//  - A ring lies inside one patch (no edge crosses a side), so it has an inside there: the part that does not hold the
//    sides of the patch. A line starts on a side: outside every ring. Every point where it crosses an edge of the face
//    is told (lineAcross), and at each it enters or leaves the inside of one ring. `up` at a point: beyond it the line
//    is in the face, by the side of the edge. `up` of the first point tells whether the sides of the patches are in
//    the face (not up: they are) - the same for every line, as no edge crosses a side.
//  - lineAcross refuses a line along which `up` does not alternate. So along a line that it tells, the line is in the
//    face exactly where the number of rings of the face it is inside is odd (even, where the sides are in the face):
//    the sides of the edges it meets say what the rings around them say. A ring R met by such a line: just inside R
//    and just outside R the face is what the count of the rings says, at the point where the line enters R - and so
//    all along R, as the rings have no common point (the edges of a face meet in their vertices only - asked of every
//    two of them further on, `deep` - and a vertex of a face has one edge that arrives and one that leaves) and the
//    side of a ring is the same all along it (the sides of its edges agree at their vertices: asked before).
//  - With such a line through every ring: the face is the points of the surface inside an odd number of its rings (an
//    even number, where the sides are in it), and every ring bounds it with the face on the side said. border: a
//    border of the surface was told to be outside the face - a face that holds the sides is refused (a face of one
//    hole and nothing else: the 33rd version's fifth face of a top).
//  - tbRingOne: and exactly one outer ring - a ring first met with `up` -, none where the sides are in the face: the
//    face is ONE connected part of its surface (the one outer ring and the holes right inside it).
//  - regionOf (for tbSplitRegions; tbRingOne is then not asked): which rings bound one connected part. The rings have
//    no common point, so of two rings in one patch one lies inside the other or neither does. Along a line, the rings
//    it is inside at a point are nested, the one entered last the innermost: a ring crossed while inside others is
//    crossed from inside the innermost of them (it cannot cross that one's ring), so it is the innermost again that is
//    left, or a ring right inside it that is entered. The ring right around a ring R - the one the line is inside when
//    it first meets R, or none - is a fact about R and the same along every line; a line along which the crossings do
//    not nest so, or two lines that say otherwise, are refused. A connected part of the face is then an outer ring
//    with the holes right inside it; where the sides of the patches are in the face, the holes around which there is
//    no ring bound, with the sides, one part more (the sides of the patches of a surface hang together).
// A ring through which no line tells (lineAcross tells nothing where it cannot prove the points): refused, not passed.
struct RingFind { std::vector<int> up; explicit RingFind(size_t n) : up(n) { for (size_t k = 0; k < n; ++k) up[k] = (int)k; }
  int add() { up.push_back((int)up.size()); return (int)up.size() - 1; }
  int top(int k) { while (up[(size_t)k] != k) k = up[(size_t)k] = up[(size_t)up[(size_t)k]]; return k; }
  void join(int a, int b) { a = top(a); b = top(b); if (a != b) up[(size_t)std::max(a, b)] = std::min(a, b); } };
inline void faceRings(Ctx& C, const TbFace& F, bool border, std::vector<int>* regionOf = nullptr) {
  const TbSolid& T = C.T; const std::vector<std::vector<size_t>> rings = ringsOfFace(T, F); if (regionOf) regionOf->assign(rings.size(), 0); if (rings.size() < 2) return;
  TbTick tick("check.rings"); if (!regionOf) ++tbRingAsked()[0];
  const bool one = !regionOf && tbRingOneAsked(), nest = regionOf || one;
  std::map<int, size_t> ringOf; for (size_t r = 0; r < rings.size(); ++r) for (size_t k : rings[r]) ringOf[F.uses[k].edge] = r;
  std::vector<int> kind(rings.size(), -1), around(rings.size(), -2); int start = -1; std::string last = "no point of an edge to draw a line through";  // kind 1: outer, 0: hole; start 1: the sides of the patches are in the face; around: the ring right around a ring (-1: none, -2: not met yet)
  auto take = [&](const std::vector<LineNode>& v) {
    const int st = v.front().up ? 0 : 1; if (start >= 0 && st != start) throw refuse("two lines across the patches of a face start on different sides of it, and no edge of the face crosses a side of a patch (the rings do not bound a region)"); start = st;
    std::set<size_t> met;
    for (const LineNode& nd : v) { const auto it = ringOf.find(nd.edge); if (it == ringOf.end()) throw BoolError("internal", "trimmed B-rep: a line across a face crosses an edge that is not the face's");
      if (!met.insert(it->second).second) continue; const int kd = nd.up ? 1 : 0;
      if (kind[it->second] >= 0 && kind[it->second] != kd) throw refuse("a ring of a face is its outer ring along one line across the patch and a hole along another (the rings do not bound a region)");
      kind[it->second] = kd; }
    if (!nest) return;
    std::vector<size_t> open;  // (the rings the line is inside, the innermost last)
    for (const LineNode& nd : v) { const size_t r = ringOf.at(nd.edge);
      if (!open.empty() && open.back() == r) { open.pop_back(); continue; }
      if (std::find(open.begin(), open.end(), r) != open.end()) throw refuse("a line across a patch leaves a ring of a face while it is inside another ring of the face that it entered later (the rings of the face cross: they do not bound a region)");
      const int ar = open.empty() ? -1 : (int)open.back();
      if (around[r] != -2 && around[r] != ar) throw refuse("a ring of a face lies right inside one ring of the face along one line across the patch, and right inside another along another (the rings do not bound a region)");
      around[r] = ar; open.push_back(r); }
    if (!open.empty()) throw refuse("a line across a patch ends inside a ring of a face none of whose edges crosses a side of a patch (the rings do not bound a region)"); };
  for (size_t r = 0; r < rings.size(); ++r) { if (kind[r] >= 0) continue;
    std::vector<LineCand> cands, grid, fine;
    for (size_t k : rings[r]) { const TbEdge& e = T.edges[(size_t)F.uses[k].edge]; lineCands(C, e.si, e.sj, e.steps, F.surf == e.si, grid); }
    std::stable_sort(grid.begin(), grid.end(), [](const LineCand& x, const LineCand& y) { return x.w > y.w; });
    { std::set<std::pair<int, long long>> seen; int n = 0; for (const LineCand& cd : grid) { const long long g = std::llround(cd.u * 4096); if (g < 64 || g > 4032 || !seen.insert({cd.patch, g / 64}).second) continue; if (++n > 3) break; cands.push_back(LineCand{cd.patch, (double)g / 4096, cd.w, 0}); } }
    grid.clear(); for (size_t k : rings[r]) { const TbEdge& e = T.edges[(size_t)F.uses[k].edge]; lineCandsStraight(C, e.si, e.sj, e.steps, F.surf == e.si, grid); }
    { std::set<std::pair<int, long long>> seen; int n = 0; for (const LineCand& cd : grid) { const long long g = std::llround(cd.u * 4096); if (g < 64 || g > 4032 || !seen.insert({cd.patch, g}).second) continue; if (++n > 3) break; cands.push_back(LineCand{cd.patch, (double)g / 4096, cd.w, 0}); } }
    for (int ax = 0; ax < 2; ++ax) for (size_t k : rings[r]) { const TbEdge& e = T.edges[(size_t)F.uses[k].edge]; fineLines(C, e, F.surf == e.si, fine, ax); }
    std::stable_sort(fine.begin(), fine.end(), [](const LineCand& x, const LineCand& y) { return x.w > y.w; });
    for (size_t k = 0; k < fine.size() && k < 8; ++k) cands.push_back(fine[k]);
    for (const LineCand& cd : cands) { std::vector<LineNode> v; ++tbRingAsked()[1]; if (!lineAcross(C, F, cd.patch, cd.u, v, last, cd.ax) || v.empty()) continue; take(v); if (kind[r] >= 0) break; }
    if (kind[r] < 0) throw refuse("a face of " + std::to_string(rings.size()) + " rings: whether a ring of it is its outer ring or a hole in it is not told by a line across the patch: " + last);
  }
  size_t outer = 0; for (int kd : kind) if (kd == 1) ++outer;
  if (one && start == 0 && outer != 1) throw refuse("the rings of a face do not bound one region (" + std::to_string(outer) + " outer rings)");
  if (one && start == 1 && outer != 0) throw refuse("the rings of a face do not bound one region (an outer ring, and the face holds the sides of its patches)");
  if (regionOf) {
    RingFind U(rings.size()); const int rest = U.add();  // (rest: the part of the face that holds the sides of the patches, where there is one)
    for (size_t r = 0; r < rings.size(); ++r) { if (kind[r] != 0) continue;  // (an outer ring: a part of its own)
      if (around[r] >= 0) { if (kind[(size_t)around[r]] != 1) throw refuse("a hole of a face right inside another hole of the face (the rings do not bound a region)"); U.join((int)r, around[r]); }
      else { if (start != 1) throw refuse("a hole of a face that lies in no outer ring of the face (the rings do not bound a region)"); U.join((int)r, rest); } }
    // (the name of a part: the number of its outer ring; of the part that holds the sides of the patches, the number of rings)
    for (size_t r = 0; r < rings.size(); ++r) (*regionOf)[r] = kind[r] != 0 ? (int)r : around[r] >= 0 ? around[r] : (int)rings.size();
    (void)U; (void)rest;
  }
  if (start == 1 && border) throw refuse("a face that is the rest of its surface, and the border of the surface is outside the solid (by the sides of its edges it lies outside its rings)");
}
// A face (or a group of flat faces) some of whose edges cross sides of the patches of its surface. faceLines has told,
// side by side, that the face is alternately inside and outside between the crossings of that side. Asked here: that
// those answers are ONE answer on the whole net of sides -
//  - at every corner of every patch, the two sides that meet there say the same of the corner (a side with crossings:
//    by its first or last crossing; a side without: lineStatus - what the first side with a crossing reached from it
//    through corners and seams says; a pole is a side that is one point);
//  - across every seam, the two patches say the same of its ends (the ends that are one point: SideMate::same and the
//    directions in which nsolid_detail::side runs the four sides).
// Without this a ring that does not bound a part of the surface passes: one circle round the tube of a torus, held as
// a face of its own (the other circle of the piece of tube another face) - every side it crosses has one crossing,
// nothing alternates wrongly, and on the far side of the torus the two ways round disagree in a corner that nobody
// asked. With it, the answers on the net of sides are those of one two-colouring: inside one patch (a disc), the
// pieces of the face's edges from side to side have no common point (`deep`) and each keeps the face on one side, so
// the parts into which they cut the patch that reach its sides are each all in the face or all outside it, as the
// sides say (round such a part, sides and pieces of edges alternate, and at each crossing the side and the edge agree:
// that is how `up` is made).
inline void sidesAgree(Ctx& C, const TbFace& F, FaceLines& L) {
  if (L.at.empty() || F.uses.empty()) return; TbTick tick("check.sides.agree"); ++tbSideAsked()[0];
  const std::vector<std::array<SideMate, 4>>& M = C.seam(F.surf);
  auto endOf = [&](int p, int c, int e, int end) { const auto it = L.at.find({p, c, e}); if (it != L.at.end()) return end == 0 ? !it->second.front().up : (bool)it->second.back().up; return lineStatus(C, F, L, p, c, e, Iv{0.5, 0.5}); };
  try {
    for (size_t p = 0; p < M.size(); ++p) {
      for (int eu = 0; eu < 2; ++eu) for (int ev = 0; ev < 2; ++ev)  // (the corner u = eu, v = ev: the end ev of the side u = eu, the end eu of the side v = ev)
        if (endOf((int)p, 0, eu, ev) != endOf((int)p, 1, ev, eu)) throw refuse("the two sides of a patch that meet in a corner: the one says the corner is in the face, the other that it is not (the rings do not bound a region of the surface)");
      for (int k = 0; k < 4; ++k) { const SideMate& mt = M[p][(size_t)k]; if (mt.point || mt.patch < 0) continue;
        int c, e, c2, e2; lineOfSide(k, c, e); lineOfSide(mt.side, c2, e2); const bool flip = (!mt.same) != ((k >= 2) != (mt.side >= 2));  // (side runs the sides 2 and 3 against their running parameter)
        if (endOf((int)p, c, e, 0) != endOf(mt.patch, c2, e2, flip ? 1 : 0)) throw refuse("a seam of a surface: its two patches do not say the same of where the face is along it (the rings do not bound a region of the surface)"); }
    }
  } catch (const BoolError& er) { if (er.stage != "internal") ++tbSideAsked()[1]; throw; }
}
// The rings of such a face that cross no side of a patch (a hole in the wall of a cylinder, inside one patch): each
// has the face on the side that the net of sides says. faceRings asks this of a face none of whose edges crosses a
// side; here the start of a line is not "outside every ring" but a point of a side, of which lineStatus tells whether
// it is in the face. Along a line that lineAcross tells, `up` alternates, and the first `up` must be the other of
// what the side says of the start (and the last what the side says of the end, where that is told): then the line is
// in the face exactly where the two-colouring of the patch from its sides (sidesAgree) says, and the ring it meets has
// the face on the side said at that point - and so all along, as the ring meets no other edge (`deep`) and its side
// is one all along. A ring through which no line tells: refused. Without this, a hole of one face of a surface WITH a
// border given to another face of that surface passes (the faces of such a surface are not asked together:
// tbOverlapScope), where the other face's own rings cross sides.
// The connected parts of such a face (one: tbRingOne; regionOf: for tbSplitRegions, tbRingOne is then not asked).
//  - The sides of the patches are cut by the crossings of the face's edges into pieces, each all in the face or all
//    outside it (faceLines). A piece in the face is a connected piece of the face, and so are two such pieces that
//    meet in a corner of a patch (no edge passes through a corner) or that are one piece of a seam on its two patches.
//  - Inside one patch (a disc) the pieces of the face's edges from side to side have no common point (`deep`), so
//    every part into which they cut the patch reaches the sides, and round it the pieces of sides and the pieces of
//    edges alternate: a piece of an edge joins the piece of side in the face next to the crossing it starts in with
//    the one next to the crossing it ends in. A ring has the face on ONE side all along, and the strip of the face
//    along it is connected: so all the pieces of sides next to the crossings of one RING are one part of the face.
//    (That joins what a piece of an edge joins, and no more than is connected.)
//  - A way inside the face from one point of the sides to another passes, patch by patch, through parts of the kind
//    above, from side to side: so two pieces of sides in the face are in one connected part of the face exactly when
//    the joins above put them together (ringNet), and every ring that crosses a side bounds the part of the pieces
//    next to its crossings.
//  - A ring that crosses no side lies inside one part of one patch. The line through it (above) starts in a piece of
//    a side; a crossing of an edge that crosses sides takes it into the part of the face that edge's ring bounds, or
//    out of the face; the rings that cross no side nest as in faceRings. Such a ring first met from inside the face
//    (not `up`) is a hole of the part the line is in there: of the outer ring right around it, or of the part of the
//    net. First met from outside (`up`): the outer ring of a part of its own - an island.
struct RingNet { RingFind U; std::map<std::array<int, 4>, int> node; std::vector<char> in; explicit RingNet(size_t rings) : U(rings), in(rings, 1) {} };  // node: {patch, c, e, the piece of that side between its crossings k - 1 and k} -> its number; in: is it in the face
inline RingNet ringNet(Ctx& C, const TbFace& F, FaceLines& L, const std::map<int, size_t>& ringOf, size_t nRings) {
  RingNet N(nRings); const std::vector<std::array<SideMate, 4>>& M = C.seam(F.surf);
  auto count = [&](int p, int c, int e) { const auto it = L.at.find({p, c, e}); return it == L.at.end() ? 0 : (int)it->second.size(); };
  auto piece = [&](int p, int c, int e, int k) { const std::array<int, 4> key{p, c, e, k}; const auto known = N.node.find(key); if (known != N.node.end()) return known->second;
    const auto it = L.at.find({p, c, e}); const bool in = it == L.at.end() ? lineStatus(C, F, L, p, c, e, Iv{0.5, 0.5}) : k == 0 ? !it->second.front().up : (bool)it->second[(size_t)k - 1].up;
    const int id = N.U.add(); N.in.push_back(in ? 1 : 0); N.node[key] = id; return id; };
  auto join = [&](int a, int b, const char* why) { if (N.in[(size_t)a] != N.in[(size_t)b]) throw refuse(why); N.U.join(a, b); };
  for (size_t p = 0; p < M.size(); ++p) {
    for (int eu = 0; eu < 2; ++eu) for (int ev = 0; ev < 2; ++ev)  // (the corner u = eu, v = ev: sidesAgree)
      join(piece((int)p, 0, eu, ev ? count((int)p, 0, eu) : 0), piece((int)p, 1, ev, eu ? count((int)p, 1, ev) : 0), "the two sides of a patch that meet in a corner: the one says the corner is in the face, the other that it is not (the rings do not bound a region of the surface)");
    for (int k = 0; k < 4; ++k) { const SideMate& mt = M[p][(size_t)k]; if (mt.point || mt.patch < 0) continue;
      int c, e, c2, e2; lineOfSide(k, c, e); lineOfSide(mt.side, c2, e2); const bool flip = (!mt.same) != ((k >= 2) != (mt.side >= 2)); const int n = count((int)p, c, e);
      if (n != count(mt.patch, c2, e2)) throw refuse("an edge crosses a seam on one of its two patches only");
      for (int j = 0; j <= n; ++j) join(piece((int)p, c, e, j), piece(mt.patch, c2, e2, flip ? n - j : j), "a seam of a surface: its two patches do not say the same of where the face is along it (the rings do not bound a region of the surface)");
      if (n) { const std::vector<LineNode> &a = L.at.at({(int)p, c, e}), &b = L.at.at({mt.patch, c2, e2});
        for (int j = 0; j < n; ++j) if (a[(size_t)j].edge != b[(size_t)(flip ? n - 1 - j : j)].edge) throw refuse("a seam of a surface: the edges of a face that cross it are not the same, in their order, on its two patches"); } }
  }
  for (const auto& kv : L.at) for (size_t j = 0; j < kv.second.size(); ++j) { const auto it = ringOf.find(kv.second[j].edge); if (it == ringOf.end()) throw BoolError("internal", "trimmed B-rep: a side of a patch is crossed by an edge that is not the face's");
    N.U.join((int)it->second, piece(kv.first[0], kv.first[1], kv.first[2], (int)j + (kv.second[j].up ? 1 : 0))); }
  return N;
}
inline void innerRings(Ctx& C, const TbFace& F, FaceLines& L, std::vector<int>* regionOf = nullptr, bool one = false) {
  if (regionOf) regionOf->assign(ringsOfFace(C.T, F).size(), 0);
  if (L.at.empty() || F.uses.empty()) return; const TbSolid& T = C.T;
  std::set<int> crossing; for (const auto& kv : L.at) for (const LineNode& x : kv.second) crossing.insert(x.edge);
  const std::vector<std::vector<size_t>> rings = ringsOfFace(T, F); std::map<int, size_t> ringOf; std::vector<char> done(rings.size(), 0); size_t open = 0;
  for (size_t r = 0; r < rings.size(); ++r) { for (size_t k : rings[r]) { ringOf[F.uses[k].edge] = r; if (crossing.count(F.uses[k].edge)) done[r] = 1; } if (!done[r]) ++open; }
  if (regionOf) one = false; const bool parts = (regionOf || one) && rings.size() >= 2; const std::vector<char> across = done;
  std::unique_ptr<RingNet> net; if (parts) net.reset(new RingNet(ringNet(C, F, L, ringOf, rings.size())));
  auto finish = [&] { if (!parts) return; std::set<int> tops; for (size_t r = 0; r < rings.size(); ++r) { const int t = net->U.top((int)r); tops.insert(t); if (regionOf) (*regionOf)[r] = t; }
    if (one && tops.size() != 1) throw refuse("the rings of a face do not bound one region (" + std::to_string(tops.size()) + " connected parts, of a face whose edges cross sides of its patches)"); };
  if (!open) { finish(); return; } TbTick tick("check.rings.inner"); if (!regionOf) ++tbSideAsked()[2];
  try {
    for (size_t r = 0; r < rings.size(); ++r) { if (done[r]) continue; std::string last = "no point of an edge to draw a line through";
      std::vector<LineCand> cands, grid, fine;
      for (size_t k : rings[r]) { const TbEdge& e = T.edges[(size_t)F.uses[k].edge]; lineCands(C, e.si, e.sj, e.steps, F.surf == e.si, grid); }
      std::stable_sort(grid.begin(), grid.end(), [](const LineCand& x, const LineCand& y) { return x.w > y.w; });
      { std::set<std::pair<int, long long>> seen; int n = 0; for (const LineCand& cd : grid) { const long long g = std::llround(cd.u * 4096); if (g < 64 || g > 4032 || !seen.insert({cd.patch, g / 64}).second) continue; if (++n > 3) break; cands.push_back(LineCand{cd.patch, (double)g / 4096, cd.w, 0}); } }
      grid.clear(); for (size_t k : rings[r]) { const TbEdge& e = T.edges[(size_t)F.uses[k].edge]; lineCandsStraight(C, e.si, e.sj, e.steps, F.surf == e.si, grid); }
      { std::set<std::pair<int, long long>> seen; int n = 0; for (const LineCand& cd : grid) { const long long g = std::llround(cd.u * 4096); if (g < 64 || g > 4032 || !seen.insert({cd.patch, g}).second) continue; if (++n > 3) break; cands.push_back(LineCand{cd.patch, (double)g / 4096, cd.w, 0}); } }
      for (int ax = 0; ax < 2; ++ax) for (size_t k : rings[r]) { const TbEdge& e = T.edges[(size_t)F.uses[k].edge]; fineLines(C, e, F.surf == e.si, fine, ax); }
      std::stable_sort(fine.begin(), fine.end(), [](const LineCand& x, const LineCand& y) { return x.w > y.w; });
      for (size_t k = 0; k < fine.size() && k < 8; ++k) cands.push_back(fine[k]);
      for (const LineCand& cd : cands) { std::vector<LineNode> v; ++tbSideAsked()[3]; if (!lineAcross(C, F, cd.patch, cd.u, v, last, cd.ax) || v.empty()) continue;
        bool base; try { base = lineStatus(C, F, L, cd.patch, 1 - cd.ax, 0, Iv{cd.u, cd.u}); } catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); continue; }  // (the point of the side v = 0 - of the side u = 0 - where the line starts)
        if (v.front().up == base) throw refuse("a ring of a face that crosses no side of a patch has the face on the other side than the sides of the patch say (a line across the patch starts on another side of the face than the side it starts on: the rings do not bound a region)");
        bool told = true, far = false; try { far = lineStatus(C, F, L, cd.patch, 1 - cd.ax, 1, Iv{cd.u, cd.u}); } catch (const BoolError& er) { if (er.stage == "internal") throw; told = false; }
        if (told && v.back().up != far) throw refuse("a ring of a face that crosses no side of a patch has the face on the other side than the sides of the patch say (a line across the patch ends on another side of the face than the side it ends on: the rings do not bound a region)");
        for (const LineNode& nd : v) { const auto it = ringOf.find(nd.edge); if (it == ringOf.end()) throw BoolError("internal", "trimmed B-rep: a line across a face crosses an edge that is not the face's"); done[it->second] = 1; }
        if (parts) {
          // (where the line starts: the piece of the side it starts on, between the crossings of that side)
          int cur = -1; if (base) { int k = 0; const auto st = L.at.find({cd.patch, 1 - cd.ax, 0}); if (st != L.at.end()) for (const LineNode& x : st->second) if (x.r.hi < cd.u) ++k; cur = net->node.at({cd.patch, 1 - cd.ax, 0, k}); }
          std::vector<size_t> in;  // (the rings that cross no side which the line is inside, the innermost last)
          for (const LineNode& nd : v) { const size_t q = ringOf.at(nd.edge);
            if (across[q]) { if (!in.empty()) throw refuse("a line across a patch meets an edge of a face that crosses a side of the patch while it is inside a ring of the face that crosses none (the rings of the face cross: they do not bound a region)");
              if (nd.up) cur = (int)q; else { if (cur < 0 || net->U.top(cur) != net->U.top((int)q)) throw refuse("a line across a patch leaves a face through an edge that does not bound the part of the face the line was in (the rings do not bound a region)"); cur = -1; }
              continue; }
            if (!in.empty() && in.back() == q) { in.pop_back(); continue; }
            if (std::find(in.begin(), in.end(), q) != in.end()) throw refuse("a line across a patch leaves a ring of a face while it is inside another ring of the face that it entered later (the rings of the face cross: they do not bound a region)");
            if (!nd.up) {  // (a hole: of the outer ring right around it, or of the part of the face the line is in)
              if (!in.empty()) net->U.join((int)q, (int)in.back());
              else { if (cur < 0) throw refuse("a hole of a face that lies in no part of the face (the rings do not bound a region)"); net->U.join((int)q, cur); } }
            in.push_back(q); }
          if (!in.empty()) throw refuse("a line across a patch ends inside a ring of a face that crosses no side of the patch (the rings do not bound a region)");
        }
        if (done[r]) break; }
      if (!done[r]) throw refuse("a face whose edges cross sides of its patches, and a ring of it that crosses none: on which side of that ring the face lies is not told by a line across the patch: " + last);
    }
    finish();
  } catch (const BoolError& er) { if (er.stage != "internal" && !regionOf) ++tbSideAsked()[4]; throw; }
}
// A piece of the curve of another surface (sj > the face's own) on the face's surface that crosses no edge of the face
// and no side of a patch: inside the face or outside? By a line u = c through it: where the piece crosses the line,
// between which crossings of the face's edges, and whether the end v = 0 of the line - a point of a side of the patch -
// is in the face. 1 / 0; refused where this cannot be proved.
inline int pieceByLine(Ctx& C, const TbFace& F, FaceLines& L, int sj, const std::vector<TbStep>& steps) {
  const TbSolid& T = C.T; const TbPair& pr = C.pair(F.surf, sj); std::vector<LineCand> cands; lineCands(C, F.surf, sj, steps, true, cands);
  std::string last = "no point of the piece to draw a line through"; int tried = 0; std::set<std::pair<int, long long>> seenC;
  for (const LineCand& cd : cands) {
    const long long grid = std::llround(cd.u * 4096); if (grid < 64 || grid > 4032 || !seenC.insert({cd.patch, grid / 64}).second) continue;
    if (++tried > 6) break;
    const double cD = (double)grid / 4096; const int p = cd.patch; std::vector<Iv> mine;
    try {
      const BezierPatch sub = upperU(T.surfaces[(size_t)F.surf][(size_t)p], Q::fromDouble(cD));
      std::set<std::pair<int, int>> ab; for (const TbStep& st : steps) if (pr.pa[(size_t)st.a] == p) ab.insert({st.a, st.b});
      for (const auto& x : ab) {
        SsiOptions o = C.opt; o.extraNodes.clear(); o.edgeCrossings = nullptr;
        const PatchIntersection J = intersectPatches(sub, T.surfaces[(size_t)sj][(size_t)pr.pb[(size_t)x.second]], o);
        std::vector<SsiNode> ex; const auto xt = pr.extras.find(x); if (xt != pr.extras.end()) ex = xt->second; const size_t had = ex.size();
        for (const SsiNode& nd : J.nodes) {
          if (nd.kind != 0) continue;
          if (!onLowSide(nd, true, 0)) continue;
          SsiNode y = nd; y.kind = 2; y.coord = -100 - (int)(ex.size() - had); y.coord2 = -1; y.cross = -1; y.exact = false; y.onP = y.onQ = -1;
          y.unique[0] = Iv{std::nextafter(cD + (1 - cD) * nd.unique[0].lo, -1e300), std::nextafter(cD + (1 - cD) * nd.unique[0].hi, 1e300)}; y.x[0] = Iv{cD, cD};
          ex.push_back(y);
        }
        if (ex.size() == had) continue;
        const PatchIntersection now = retrace(T, F.surf, sj, pr, x.first, x.second, ex, C.opt); const Arcs A = arcsOf(now);
        for (const TbStep& st : steps) { if (st.a != x.first || st.b != x.second) continue; const std::vector<TbStep> r = remap(A, now, st);
          for (size_t k = 0; k + 1 < r.size(); ++k) { const SsiNode& nd = now.nodes[(size_t)r[k].n1]; if (nd.kind == 2 && nd.coord <= -100) mine.push_back(nd.x[1]); } }
      }
    } catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); continue; }
    catch (const std::runtime_error& er) { last = er.what(); continue; }
    if (mine.empty()) { last = "the line misses the piece"; continue; }
    std::vector<LineNode> v; if (!lineAcross(C, F, p, cD, v, last)) continue;
    const bool base = lineStatus(C, F, L, p, 1, 0, Iv{cD, cD});
    if (!v.empty() && v.front().up == base) throw refuse("a line across a patch starts on another side of the face than the side of the patch it starts on (the rings do not bound a region)");
    int below = -1; bool apart = true;
    for (size_t k = 0; k < v.size(); ++k) { if (ivBelow(v[k].r, mine[0])) below = (int)k; else if (!ivBelow(mine[0], v[k].r)) apart = false; }
    if (!apart) { last = "the piece crosses the line closer to an edge of the face than can be told apart"; continue; }
    return (below >= 0 ? v[(size_t)below].up : base) ? 1 : 0;
  }
  throw refuse("a piece of the plane's curve that crosses no edge of the face and no side of a patch: inside the face or not is not told by a line across the patch either: " + last);
}

// The common points of three patches near the place x: the search of triplePoints on the part of every patch round
// its point nearest to x (a sixteenth of the patch to every side; found in doubles - a choice of where to look, the
// points found are proved as always), with the parameters brought back to the whole patches. Points elsewhere on the
// patches are not looked for.
inline BezierPatch partOf(const BezierPatch& B, const Q lo[2], const Q hi[2]) {
  // (de Casteljau, in one direction after the other: the part [lo, hi] of [0, 1])
  auto cut = [](std::vector<H4> c, const Q& a, const Q& b) {
    const size_t n = c.size();
    auto split = [&](const Q& t, bool left) { std::vector<H4> L(n), R(n), w = c; for (size_t k = 0; k < n; ++k) { L[k] = w[0]; R[n - 1 - k] = w[n - 1 - k]; for (size_t i = 0; i + 1 < n - k; ++i) for (int x = 0; x < 4; ++x) w[i][x] = w[i][x] * (Q(1) - t) + w[i + 1][x] * t; } c = left ? L : R; };
    if (b != Q(1)) split(b, true);
    if (a.sign() != 0) split(a / b, false);
    return c; };
  BezierPatch P = B; const int nu = B.du + 1, nv = B.dv + 1;
  for (int j = 0; j < nv; ++j) { std::vector<H4> c((size_t)nu); for (int i = 0; i < nu; ++i) c[(size_t)i] = P.h[(size_t)(i * nv + j)]; c = cut(c, lo[0], hi[0]); for (int i = 0; i < nu; ++i) P.h[(size_t)(i * nv + j)] = c[(size_t)i]; }
  for (int i = 0; i < nu; ++i) { std::vector<H4> c((size_t)nv); for (int j = 0; j < nv; ++j) c[(size_t)j] = P.h[(size_t)(i * nv + j)]; c = cut(c, lo[1], hi[1]); for (int j = 0; j < nv; ++j) P.h[(size_t)(i * nv + j)] = c[(size_t)j]; }
  P.u0 = B.u0 + (B.u1 - B.u0) * lo[0]; P.u1 = B.u0 + (B.u1 - B.u0) * hi[0]; P.v0 = B.v0 + (B.v1 - B.v0) * lo[1]; P.v1 = B.v0 + (B.v1 - B.v0) * hi[1];
  return P;
}
// The common points of three patches (triplePoints: all of them, each proved), looked for where they can be: in the box
// common to the boxes of the three patches (of their control points). A flat patch that is a parallelogram - a plane
// of this file - is first cut down to its part over that box: a point of it in the box has its parameters in the
// range taken (the parameters are linear in the point; the range over the whole box, widened to the next 1024th and
// one more), so no common point is lost; the parameters are brought back to the whole patch. Without this a narrow
// surface between two wide planes (a rounding of small radius) costs the search hundreds of thousands of boxes: the
// narrow patch is halved again and again while the pieces of the planes are still far wider than it.
inline std::vector<TriplePoint> triplePointsIn(const BezierPatch& A, const BezierPatch& B, const BezierPatch& X, const SsiOptions& opt) {
  const BezierPatch* in[3] = {&A, &B, &X}; double lo[3] = {-1e300, -1e300, -1e300}, hi[3] = {1e300, 1e300, 1e300};
  for (const BezierPatch* bp : in) {
    double l[3] = {1e300, 1e300, 1e300}, h[3] = {-1e300, -1e300, -1e300};
    for (const H4& c : bp->h) { if (c[3].sign() <= 0) return triplePoints(A, B, X, opt); const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { const double x = c[k].toDouble() / w, m = 1e-9 * (1 + std::fabs(x)); l[k] = std::min(l[k], x - m); h[k] = std::max(h[k], x + m); } }
    for (int k = 0; k < 3; ++k) { lo[k] = std::max(lo[k], l[k]); hi[k] = std::min(hi[k], h[k]); }
  }
  if (lo[0] > hi[0] || lo[1] > hi[1] || lo[2] > hi[2]) return {};
  BezierPatch part[3]; double pl[3][2], ph[3][2]; bool any = false;
  for (int k = 0; k < 3; ++k) {
    const BezierPatch& P = *in[k]; part[k] = P; pl[k][0] = pl[k][1] = 0; ph[k][0] = ph[k][1] = 1;
    if (P.du != 1 || P.dv != 1 || P.h[0][3] != P.h[1][3] || P.h[0][3] != P.h[2][3] || P.h[0][3] != P.h[3][3]) continue;
    const V3 o = fromH(P.h[0]), eu = fromH(P.h[2]) - o, ev = fromH(P.h[1]) - o; if (!isZero(fromH(P.h[3]) - o - eu - ev)) continue;  // (X(u, v) = o + u eu + v ev)
    const double uu = dot(eu, eu).toDouble(), vv = dot(ev, ev).toDouble(), uv = dot(eu, ev).toDouble(), den = uu * vv - uv * uv; if (!(den > 0)) continue;
    double r[2][2]; Q ql[2], qh[2]; bool empty = false, small = false;
    for (int c = 0; c < 2; ++c) {
      double g[3], f0 = 0, a = 0, b = 0;  // (the parameter c of a point x of the plane: g . (x - o))
      for (int i = 0; i < 3; ++i) { g[i] = c == 0 ? (eu[i].toDouble() * vv - ev[i].toDouble() * uv) / den : (ev[i].toDouble() * uu - eu[i].toDouble() * uv) / den; f0 -= g[i] * o[i].toDouble(); }
      for (int i = 0; i < 3; ++i) { a += std::min(g[i] * lo[i], g[i] * hi[i]); b += std::max(g[i] * lo[i], g[i] * hi[i]); }
      const double w = 1e-9 * (1 + std::fabs(f0) + std::fabs(a) + std::fabs(b));
      r[c][0] = std::max(0.0, (std::floor((a + f0 - w) * 1024) - 1) / 1024); r[c][1] = std::min(1.0, (std::ceil((b + f0 + w) * 1024) + 1) / 1024);
      if (!(r[c][0] < r[c][1])) empty = true; if (r[c][1] - r[c][0] <= 0.5) small = true;
      ql[c] = Q::fromDouble(r[c][0]); qh[c] = Q::fromDouble(r[c][1]);
    }
    if (empty) return {};
    if (!small) continue;
    part[k] = partOf(P, ql, qh); any = true; for (int c = 0; c < 2; ++c) { pl[k][c] = r[c][0]; ph[k][c] = r[c][1]; }
  }
  if (!any) return triplePoints(A, B, X, opt);
  std::vector<TriplePoint> tp = triplePoints(part[0], part[1], part[2], opt);
  for (TriplePoint& t : tp) for (int k = 0; k < 3; ++k) for (int c = 0; c < 2; ++c) {
    const double a = pl[k][c], w = ph[k][c] - pl[k][c]; if (a == 0 && w == 1) continue;  // (dyadic numbers: a and w are exact)
    for (Iv* iv : {&t.x[2 * k + c], &t.unique[2 * k + c]}) *iv = Iv{std::nextafter(a + w * iv->lo, -1e300), std::nextafter(a + w * iv->hi, 1e300)};
  }
  return tp;
}
// Which search: for a solid with tangent edges (crop) the one above. For every other solid the plain triplePoints, as
// before there were tangent edges - what is found has the same boxes to the last bit, so such a solid is built and cut
// exactly as it was - and the one above only where the plain one runs out of its budget.
// The common point of three flat parallelograms (planes of this file) in general position, exactly: the one point of
// the three planes (a rational point), where its parameters lie inside all three patches. For where the search gives
// up: three planes that all but share a line (det of the normals next to nothing, not 0) have their point all the
// same, and the boxes of the search never prove it. false: not three such patches, or their normals lie in one plane.
// (The point is the only common point of the three planes anywhere: any box round it will do as the box in which it
// is the only one.)
inline bool flatTriplePoints(const BezierPatch& A, const BezierPatch& B, const BezierPatch& X, std::vector<TriplePoint>& out) {
  const BezierPatch* in[3] = {&A, &B, &X}; V3 o[3], eu[3], ev[3], n[3]; Q d[3];
  for (int k = 0; k < 3; ++k) { const BezierPatch& P = *in[k];
    if (P.du != 1 || P.dv != 1 || P.h[0][3].sign() <= 0 || P.h[0][3] != P.h[1][3] || P.h[0][3] != P.h[2][3] || P.h[0][3] != P.h[3][3]) return false;
    o[k] = fromH(P.h[0]); eu[k] = fromH(P.h[2]) - o[k]; ev[k] = fromH(P.h[1]) - o[k]; if (!isZero(fromH(P.h[3]) - o[k] - eu[k] - ev[k])) return false;
    n[k] = cross(eu[k], ev[k]); if (isZero(n[k])) return false; d[k] = dot(n[k], o[k]); }
  const Q det = dot(n[0], cross(n[1], n[2]));
  if (det.sign() == 0) {
    // (the normals in one plane: the three planes have a common point only where they share a line - else none at
    //  all, anywhere: the plane of a cut that runs along an edge next to it. n2 = al n0 + be n1; a shared line: d2 = al d0 + be d1.)
    const V3 c = cross(n[0], n[1]); if (isZero(c)) return false;
    const Q cc = dot(c, c), al = dot(cross(n[2], n[1]), c) / cc, be = dot(cross(n[0], n[2]), c) / cc;
    if (d[2] == al * d[0] + be * d[1]) return false;
    out.clear(); return true;
  }
  const V3 P0 = (cross(n[1], n[2]) * d[0] + cross(n[2], n[0]) * d[1] + cross(n[0], n[1]) * d[2]) * (Q(1) / det);
  out.clear(); TriplePoint t; bool inside = true;
  for (int k = 0; k < 3; ++k) {
    const Q uu = dot(eu[k], eu[k]), vv = dot(ev[k], ev[k]), uv = dot(eu[k], ev[k]), den = uu * vv - uv * uv; const V3 w = P0 - o[k];
    const Q par[2] = {(dot(w, eu[k]) * vv - dot(w, ev[k]) * uv) / den, (dot(w, ev[k]) * uu - dot(w, eu[k]) * uv) / den};
    for (int c = 0; c < 2; ++c) {
      if (par[c].sign() < 0 || Q(1) < par[c]) inside = false;
      else if (par[c].sign() == 0 || par[c] == Q(1)) throw ncut_detail::Unsupported("the common points of three patches: one lies on an edge of a patch");
      double lo = par[c].toDouble(), hi = lo; while (par[c] < Q::fromDouble(lo)) lo = std::nextafter(lo, -1e300); while (Q::fromDouble(hi) < par[c]) hi = std::nextafter(hi, 1e300);
      lo = std::nextafter(lo, -1e300); hi = std::nextafter(hi, 1e300);
      t.x[2 * k + c] = Iv{lo, hi}; t.unique[2 * k + c] = Iv{lo - 1e-9, hi + 1e-9};
    }
  }
  if (inside) { for (int a = 0; a < 6; ++a) if (!(t.x[a].lo > 0 && t.x[a].hi < 1)) throw ncut_detail::Unsupported("the common points of three patches: one lies on an edge of a patch"); out.push_back(t); }
  return true;
}
inline bool flatParallelogram(const BezierPatch& P) { return P.du == 1 && P.dv == 1 && P.h[0][3].sign() > 0 && P.h[0][3] == P.h[1][3] && P.h[0][3] == P.h[2][3] && P.h[0][3] == P.h[3][3] && isZero(fromH(P.h[3]) - fromH(P.h[2]) - fromH(P.h[1]) + fromH(P.h[0])); }
// Two flat parallelograms - two planes of this file - and one other patch with no common point, proved without the
// search: the planes n_a . x = d_a and n_b . x = d_b (exact), and of every control point h = (w x, w) of the patch
// the pair (n_a . wx - d_a w, n_b . wx - d_b w). A point of the patch is sum B_i h_i with B_i >= 0 (the weights are
// positive), and it lies on both planes only where sum B_i (pair_i) = (0, 0): where (0, 0) is in the convex hull of
// the pairs. true: it is not - all the pairs lie on one side of a line through (0, 0) (those on the line, on one of
// its two rays). Exact (rational numbers); false says nothing. (The line of the two planes misses the hull of the
// patch: the search finds that out as well, box by box - measured: 7 ms a triple, tens of thousands of triples in a
// solid of many flat faces and a few cylinders.)
// The same test in double intervals (the enclosures the rational numbers carry: no rational arithmetic at all), put
// before it: true only where the exact test says true - every sign it relies on is the sign of an interval that does
// not hold 0, so the exact number has that sign, and the pair e it finds is one for which the exact loop below ends
// with `one`. false says nothing: the exact test is made. (Measured on a real part with free-form surfaces: 97,834
// triples of two planes and a patch, 150 us each in rational numbers - 15 of the 118 s of reading it.)
// For two planes with one weight each (flat parallelograms, as their callers give them): the pairs are then taken
// without dividing - each coordinate of a pair times a positive number, which changes no sign below.
inline bool twoPlanesMissPatchZ(const BezierPatch& A, const BezierPatch& B, const BezierPatch& X) {
  Z n[2][3], d[2], w[2]; const BezierPatch* in[2] = {&A, &B};
  for (int k = 0; k < 2; ++k) { const BezierPatch& P = *in[k]; if (P.h.size() < 3 || P.h[0][3].sign() <= 0 || P.h[0][3] != P.h[1][3] || P.h[0][3] != P.h[2][3]) return false;
    Z a[3], b[3]; for (int c = 0; c < 3; ++c) { a[c] = zOf(P.h[2][(size_t)c]) - zOf(P.h[0][(size_t)c]); b[c] = zOf(P.h[1][(size_t)c]) - zOf(P.h[0][(size_t)c]); }
    for (int c = 0; c < 3; ++c) n[k][c] = a[(c + 1) % 3] * b[(c + 2) % 3] - a[(c + 2) % 3] * b[(c + 1) % 3];  // (w^2 times the normal)
    d[k] = n[k][0] * zOf(P.h[0][0]) + n[k][1] * zOf(P.h[0][1]) + n[k][2] * zOf(P.h[0][2]); w[k] = zOf(P.h[0][3]); }  // (the plane: w (n . x) = d)
  std::vector<std::array<Z, 2>> g; g.reserve(X.h.size());
  for (const H4& c : X.h) { const Z cw = zOf(c[3]); if (!(cw.lo > 0)) return false; std::array<Z, 2> e;
    for (int k = 0; k < 2; ++k) e[(size_t)k] = w[k] * (n[k][0] * zOf(c[0]) + n[k][1] * zOf(c[1]) + n[k][2] * zOf(c[2])) - d[k] * cw;
    g.push_back(e); }
  // (all the pairs on one side of a line through (0, 0), none on it - one of four lines tried: then the pair furthest
  //  round is one for which the exact loop ends with `one`; the pairs in its direction are on its ray, not beyond (0, 0))
  for (int way = 0; way < 4; ++way) { int side = 0; bool all = true;
    for (size_t j = 0; j < g.size() && all; ++j) { const Z t = way == 0 ? g[j][0] : way == 1 ? g[j][1] : way == 2 ? g[j][0] + g[j][1] : g[j][0] - g[j][1]; const int sj = sgn(t);
      if (sj == 2 || (side && sj != side)) all = false; side = sj; }
    if (all && !g.empty()) return true; }
  for (size_t i = 0; i < g.size(); ++i) { const auto& e = g[i]; if (sgn(e[0]) == 2 && sgn(e[1]) == 2) continue;  // (e is not (0, 0): proved)
    for (int sg = 0; sg < 2; ++sg) {
      const Z zero{0.0, 0.0}, nx = sg ? e[1] : zero - e[1], ny = sg ? zero - e[0] : e[0]; bool one = true;
      for (size_t j = 0; j < g.size() && one; ++j) { if (j == i) continue; const Z t = nx * g[j][0] + ny * g[j][1]; if (!(t.lo > 0)) one = false; }
      if (one) return true; } }
  return false;
}
inline bool twoPlanesMissPatch(const BezierPatch& A, const BezierPatch& B, const BezierPatch& X) {
  if (tbShortcuts() && twoPlanesMissPatchZ(A, B, X)) return true;
  V3 n[2]; Q d[2]; const BezierPatch* in[2] = {&A, &B};
  for (int k = 0; k < 2; ++k) { const BezierPatch& P = *in[k]; const V3 o = fromH(P.h[0]); n[k] = cross(fromH(P.h[2]) - o, fromH(P.h[1]) - o); if (isZero(n[k])) return false; d[k] = dot(n[k], o); }
  std::vector<std::array<Q, 2>> g; g.reserve(X.h.size());
  for (const H4& c : X.h) { if (c[3].sign() <= 0) return false; const V3 x(c[0], c[1], c[2]); g.push_back({dot(n[0], x) - d[0] * c[3], dot(n[1], x) - d[1] * c[3]}); if (g.back()[0].sign() == 0 && g.back()[1].sign() == 0) return false; }
  for (const auto& e : g) for (int sg = 0; sg < 2; ++sg) {
    const Q nx = sg ? e[1] : Q(0) - e[1], ny = sg ? Q(0) - e[0] : e[0]; bool one = true;  // (a line through (0, 0) and e; its normal, either way)
    for (const auto& f : g) { const int t = (nx * f[0] + ny * f[1]).sign(); if (t < 0 || (t == 0 && (e[0] * f[0] + e[1] * f[1]).sign() <= 0)) { one = false; break; } }
    if (one) return true;
  }
  return false;
}
inline std::vector<TriplePoint> triplePointsFor(bool crop, const BezierPatch& A, const BezierPatch& B, const BezierPatch& X, const SsiOptions& opt) {
  std::vector<TriplePoint> exact;
  if (tbShortcuts()) {  // (two planes and one other patch whose hull their line misses: no common point - twoPlanesMissPatch)
    const bool fa = flatParallelogram(A), fb = flatParallelogram(B), fx = flatParallelogram(X);
    if ((int)fa + (int)fb + (int)fx == 2) { TbTick tick("triple.sieve"); if (!fx ? twoPlanesMissPatch(A, B, X) : !fb ? twoPlanesMissPatch(A, X, B) : twoPlanesMissPatch(B, X, A)) { TbTick hit("triple.sieved"); return {}; } }
  }
  const int nFlat = tbProf().on ? (int)flatParallelogram(A) + (int)flatParallelogram(B) + (int)flatParallelogram(X) : 0;
  TbTick tick(tbProf().on ? "triple.flat" + std::to_string(nFlat) : std::string());
  if (crop) { try { return triplePointsIn(A, B, X, opt); } catch (const BoolError&) { throw; } catch (const std::runtime_error&) { if (flatTriplePoints(A, B, X, exact)) return exact; throw; } }
  try { return triplePoints(A, B, X, opt); }
  catch (const BoolError&) { throw; }
  catch (const std::runtime_error& e) { if (std::string(e.what()).find("ran out of its budget") == std::string::npos) { if (flatTriplePoints(A, B, X, exact)) return exact; throw; } }
  try { return triplePointsIn(A, B, X, opt); } catch (const BoolError&) { throw; } catch (const std::runtime_error&) { if (flatTriplePoints(A, B, X, exact)) return exact; throw; }
}
// The same, for whoever only asks about the points and keeps none of them (tbCheck: do two edges of a face cross?).
// Three flat parallelograms - three planes of a solid - have one common point at most, and it is known exactly: it is
// given in the box flatTriplePoints puts round it (as above, where the search gives up), without the search. The
// search is quick where the three patches have a common point (0.2 ms) and slow where they have none although their
// boxes meet (measured on one solid of a real part: 496 of its 11,258 triples of planes had none, and took 92 of
// the 95 s of all of them). (Not for the vertices: a vertex keeps the box of the search, and with it everything
// made from it.)
// quick: the answer is the exact one, in its own box and not in the box of the search. Whoever goes on to work with
// the box of a point (tbCheck, for a point that is no vertex: the box becomes a node of a curve, and how a curve is
// traced round a node depends on the size of its box) must ask triplePointsFor for it - measured: with the exact box,
// one ulp wide, the tracing of a curve gave up where it does not with the box of the search (1e-13 wide), and a solid
// that had been read was refused.
inline std::vector<TriplePoint> triplePointsToAsk(bool crop, const BezierPatch& A, const BezierPatch& B, const BezierPatch& X, const SsiOptions& opt, bool* quick = nullptr) {
  if (quick) *quick = false;
  if (tbShortcuts() && flatParallelogram(A) && flatParallelogram(B) && flatParallelogram(X)) {
    TbTick tick("triple.exact"); std::vector<TriplePoint> exact;
    try { if (flatTriplePoints(A, B, X, exact)) { if (quick) *quick = true; return exact; } } catch (const BoolError&) { throw; } catch (const std::runtime_error&) {}  // (a point on an edge of a patch, planes round one line: as before)
  }
  return triplePointsFor(crop, A, B, X, opt);
}
inline std::vector<TriplePoint> triplePointsNear(Ctx& C, const int s[3], const int p[3], const std::array<double, 3>& x, const SsiOptions& opt) {
  BezierPatch part[3]; double lo[3][2], hi[3][2];
  for (int k = 0; k < 3; ++k) {
    const PatchD& D = C.D(s[k], p[k]); double best = 1e300, u = 0.5, v = 0.5;
    for (int i = 0; i <= 32; ++i) for (int j = 0; j <= 32; ++j) { double X[3]; D.eval(i / 32.0, j / 32.0, X); double d = 0; for (int c = 0; c < 3; ++c) d += (X[c] - x[(size_t)c]) * (X[c] - x[(size_t)c]); if (d < best) { best = d; u = i / 32.0; v = j / 32.0; } }
    const double uv[2] = {u, v}; Q ql[2], qh[2];
    for (int c = 0; c < 2; ++c) { lo[k][c] = std::max(0.0, std::floor(uv[c] * 32 - 2) / 32); hi[k][c] = std::min(1.0, std::ceil(uv[c] * 32 + 2) / 32); ql[c] = Q::fromDouble(lo[k][c]); qh[c] = Q::fromDouble(hi[k][c]); }
    part[k] = partOf(C.T.surfaces[(size_t)s[k]][(size_t)p[k]], ql, qh);
  }
  std::vector<TriplePoint> tp = triplePoints(part[0], part[1], part[2], opt);
  for (TriplePoint& t : tp) for (int k = 0; k < 3; ++k) for (int c = 0; c < 2; ++c) {
    const double a = lo[k][c], w = hi[k][c] - lo[k][c];  // (dyadic numbers: a and w are exact)
    for (Iv* iv : {&t.x[2 * k + c], &t.unique[2 * k + c]}) *iv = Iv{std::nextafter(a + w * iv->lo, -1e300), std::nextafter(a + w * iv->hi, 1e300)};
  }
  return tp;
}

// the points of an edge with their parameters, and how far a point is from the edge itself (not from the polygon)
struct EdgePt { std::array<double, 4> y; PairD pq; std::array<double, 3> X; };
inline std::vector<EdgePt> edgePts(Ctx& C, const TbEdge& e, double h = 0.05) {
  std::vector<EdgePt> out; const TbPair& pr = C.pair(e.si, e.sj);
  for (const TbStep& st : e.steps) {
    const PairD pq{&C.D(e.si, pr.pa[(size_t)st.a]), &C.D(e.sj, pr.pb[(size_t)st.b])};
    for (const auto& y : dense(pq, arcSamples(C.PI(e.si, e.sj, st.a, st.b), C.A(e.si, e.sj, st.a, st.b), st.n0, st.n1), h)) { EdgePt c; c.y = y; c.pq = pq; pq.P->eval(y[0], y[1], c.X.data()); out.push_back(c); }
  }
  return out;
}
inline double distToCurve(const std::array<double, 3>& g, const std::vector<EdgePt>& L) {
  size_t best = 0; double bd = 1e300;
  for (size_t k = 0; k < L.size(); ++k) { double d = 0; for (int c = 0; c < 3; ++c) d += (L[k].X[(size_t)c] - g[(size_t)c]) * (L[k].X[(size_t)c] - g[(size_t)c]); if (d < bd) { bd = d; best = k; } }
  if (L.empty()) return 1e300;
  bd = std::sqrt(bd);
  // (between the nearest point and each of its two neighbours on the same pair of patches: the nearest point of the curve itself)
  // (a closed curve starts and ends in one point: the nearest point may lie on the piece at the other end)
  const size_t n = L.size(); bool closedL = n > 2; for (int c = 0; c < 3 && closedL; ++c) if (std::fabs(L[0].X[(size_t)c] - L[n - 1].X[(size_t)c]) > 1e-9 * (1 + std::fabs(L[0].X[(size_t)c]))) closedL = false;
  const size_t wrap = !closedL ? best : best <= 1 ? n - 1 : best + 2 >= n ? 1 : best;
  for (size_t k : {best - 1, best, best + 1, best + 2, wrap, best == 0 ? n - 1 : best, best + 1 == n ? (size_t)1 : best}) {  // (a point where the curve passes to another pair of patches is there twice)
    if (k == 0 || k >= L.size() || L[k - 1].pq.P != L[k].pq.P || L[k - 1].pq.Q_ != L[k].pq.Q_) continue;
    const std::array<double, 4> &y0 = L[k - 1].y, &y1 = L[k].y; const PairD& pq = L[k].pq;
    int fix = 0; for (int c = 1; c < 4; ++c) if (std::fabs(y1[(size_t)c] - y0[(size_t)c]) > std::fabs(y1[(size_t)fix] - y0[(size_t)fix])) fix = c;
    auto dist = [&](double t) { std::array<double, 4> y; for (int c = 0; c < 4; ++c) y[(size_t)c] = y0[(size_t)c] + (y1[(size_t)c] - y0[(size_t)c]) * t; newton(pq, y, fix); double X[3]; pq.P->eval(y[0], y[1], X); double d = 0; for (int c = 0; c < 3; ++c) d += (X[c] - g[(size_t)c]) * (X[c] - g[(size_t)c]); return std::sqrt(d); };
    double a = 0, b = 1; for (int it = 0; it < 48; ++it) { const double m1 = a + (b - a) / 3, m2 = b - (b - a) / 3; if (dist(m1) < dist(m2)) b = m2; else a = m1; }
    bd = std::min(bd, dist(0.5 * (a + b)));
  }
  return bd;
}
inline std::array<double, 3> pointOf(Ctx& C, const TbVertex& V) { std::array<double, 3> X; C.D(V.s[0], V.p[0]).eval(0.5 * (V.pt.x[0].lo + V.pt.x[0].hi), 0.5 * (V.pt.x[1].lo + V.pt.x[1].hi), X.data()); return X; }
inline double distToPolyline(const std::array<double, 3>& p, const std::vector<std::array<double, 3>>& L, bool closed) {
  double best = 1e300; const size_t n = L.size(); if (n == 1) { double d = 0; for (int k = 0; k < 3; ++k) d += (p[(size_t)k] - L[0][(size_t)k]) * (p[(size_t)k] - L[0][(size_t)k]); return std::sqrt(d); }
  for (size_t i = 0; i + 1 < n || (closed && i < n); ++i) {
    const auto& a = L[i]; const auto& b = L[(i + 1) % n]; double ab = 0, ap = 0;
    for (int k = 0; k < 3; ++k) { ab += (b[(size_t)k] - a[(size_t)k]) * (b[(size_t)k] - a[(size_t)k]); ap += (p[(size_t)k] - a[(size_t)k]) * (b[(size_t)k] - a[(size_t)k]); }
    const double t = ab > 0 ? std::min(1.0, std::max(0.0, ap / ab)) : 0; double d = 0;
    for (int k = 0; k < 3; ++k) { const double x = a[(size_t)k] + t * (b[(size_t)k] - a[(size_t)k]) - p[(size_t)k]; d += x * x; }
    best = std::min(best, d);
  }
  return std::sqrt(best);
}

// ---- tangent edges (the books only; what is proved about them: tb_tangent.hpp)
// One half k of a tangent edge and its twin: each has one face, on its own surface; both are curves of the same
// auxiliary surface (the second surface of each), the two surfaces are known to touch, the two faces run the curve in
// opposite directions and it ends in the same points. The outsides of the two faces: on the same side there (the
// boundary is smooth: the faces then lie on opposite sides of the auxiliary surface), or against each other (a cusp:
// the faces then lie on the same side of it - tbCusp). Which of the two follows from the signs alone: a face on the
// surface a, looking the way sign_a N_a, on the side t_a of the auxiliary surface M runs its half (along N_M x N_a) in
// the direction sign_a t_a; N_b = nn N_a along the curve, so the two run against each other exactly when
// sign_a t_a sign_b t_b nn = -1: t_a t_b = -(sign_a sign_b nn).
inline void twinCheck(const TbSolid& T, int k, const std::vector<std::vector<std::pair<int, int>>>& usesOf) {
  const int t = tbTwin(T, k); if (t < 0 || t == k || t >= (int)T.edges.size() || tbTwin(T, t) != k) throw BoolError("internal", "trimmed B-rep: a tangent edge without its twin");
  const TbEdge &e = T.edges[(size_t)k], &f = T.edges[(size_t)t];
  if (usesOf[(size_t)k].size() != 1 || usesOf[(size_t)t].size() != 1) throw refuse("one half of a tangent edge with " + std::to_string(usesOf[(size_t)k].size()) + " faces (one is asked: the boundary is not closed)");
  const TbFace &FA = T.faces[(size_t)usesOf[(size_t)k][0].first], &FB = T.faces[(size_t)usesOf[(size_t)t][0].first];
  const auto tc = T.touch.find({std::min(e.si, f.si), std::max(e.si, f.si)});
  if (e.sj != f.sj || e.si == f.si || FA.surf != e.si || FB.surf != f.si || tc == T.touch.end() || tc->second.aux != e.sj || (tc->second.nn != 1 && tc->second.nn != -1)) throw BoolError("internal", "trimmed B-rep: the two halves of a tangent edge are not curves of one auxiliary surface on two surfaces that touch");
  if (tc->second.cross && tc->second.only) throw BoolError("internal", "trimmed B-rep: two surfaces that cross along an edge held as twins are said to have no other common point");
  if (!tc->second.cross && FA.sign * FB.sign * tc->second.nn != 1 && !tbCuspAllowed()) throw refuse("two faces touch along an edge with their outsides on opposite sides (a cusp: not a tangent edge of a smooth boundary)");  // (two faces that cross there - TbTouch::cross - meet at an angle: nothing to ask)
  if (usesOf[(size_t)k][0].second * usesOf[(size_t)t][0].second * tc->second.nn != -1) throw refuse("the two faces of a tangent edge run it in the same direction (the boundary has no inside)");
  if (e.closed != f.closed) throw BoolError("internal", "trimmed B-rep: the two halves of a tangent edge: one closed, one not");
  if (!e.closed && (tbSame(T, e.v0) != tbSame(T, tc->second.nn > 0 ? f.v0 : f.v1) || tbSame(T, e.v1) != tbSame(T, tc->second.nn > 0 ? f.v1 : f.v0))) throw refuse("the two halves of a tangent edge do not end in the same points");
}
// Two edges of the face F whose other faces touch (along a curve in the auxiliary surface tc.aux): a point where the
// two cross is a common point of the two touching surfaces, and those have none outside the auxiliary surface
// (tc.only). So the two cross nowhere but in their vertices when one of them meets the auxiliary surface nowhere but
// in its vertices: the points of the surface of the face, the other surface of the edge and the auxiliary one, on the
// pair of patches (a, b) of the edge, each put on the curve of the edge as one more point. Refused when that is not so for both.
inline void touchApart(Ctx& C, const TbFace& F, int edgeX, int aX, int bX, int edgeY, int aY, int bY, const TbTouch& tc, std::map<std::array<int, 6>, std::vector<TriplePoint>>& found, const SsiOptions& opt) {
  const TbSolid& T = C.T; (void)F;
  auto strays = [&](int edge, int a, int b) {
    const TbEdge& e = T.edges[(size_t)edge]; const TbPair& pr = C.pair(e.si, e.sj);
    for (int pm = 0; pm < (int)T.surfaces[(size_t)tc.aux].size(); ++pm) {
      int s[3] = {e.si, e.sj, tc.aux}, p[3] = {pr.pa[(size_t)a], pr.pb[(size_t)b], pm};
      for (int x = 0; x < 3; ++x) for (int y = x + 1; y < 3; ++y) if (s[y] < s[x]) { std::swap(s[x], s[y]); std::swap(p[x], p[y]); }
      const std::array<int, 6> key{s[0], s[1], s[2], p[0], p[1], p[2]}; auto it = found.find(key);
      if (it == found.end()) {
        std::vector<TriplePoint> tp;
        try { tp = triplePointsIn(T.surfaces[(size_t)s[0]][(size_t)p[0]], T.surfaces[(size_t)s[1]][(size_t)p[1]], T.surfaces[(size_t)s[2]][(size_t)p[2]], opt); }
        catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { throw refuse(std::string("the points where two edges of a face could cross (their other faces touch): ") + er.what()); }
        it = found.emplace(key, tp).first;
      }
      for (const TriplePoint& t : it->second) {
        TbVertex V; for (int x = 0; x < 3; ++x) { V.s[x] = s[x]; V.p[x] = p[x]; } V.pt = t;
        std::vector<SsiNode> ex; const auto xt = pr.extras.find({a, b}); if (xt != pr.extras.end()) ex = xt->second;
        const SsiNode mine = vertexNode(V, -7, e.si, e.sj); bool known = false; int metEnd = -1, metOther = -1, others = 0;
        { const auto& olds = pr.I.pairs[(size_t)a][(size_t)b].nodes;
          for (size_t n = 0; n < olds.size(); ++n) { const SsiNode& old = olds[n]; if (old.kind != 2) continue; bool meet = true; for (int c = 0; c < 4; ++c) if (mine.x[c].hi < old.x[c].lo || old.x[c].hi < mine.x[c].lo) meet = false; if (!meet) continue; known = true;
            if (!e.closed && (tbSame(T, old.coord) == tbSame(T, e.v0) || tbSame(T, old.coord) == tbSame(T, e.v1))) metEnd = (int)n; else { metOther = old.coord; ++others; }
            // (That the point IS that vertex is taken from the meeting of the two boxes - not proved. 2026-12-18: asking
            //  for a vertex of the same three patches inside the box of the point refused a solid of the real parts
            //  that is right - the end of the edge is there a vertex of ANOTHER three surfaces, the point of four
            //  surfaces where two rounded faces end, and the books do not hold the two as one point. Left as it was;
            //  docs/DESIGN.md, "表に無い点が、辺の弧に無い頂点の節とぶつかったとき".)
            // (2026-12-17: a vertex on this curve in which the edge does not end, and in whose node an arc of the edge
            //  starts or ends - a point of the list of vertices in the middle of the edge: the edge has a point of the
            //  auxiliary surface that is not one of its ends, or one that cannot be told from it)
            if (e.closed || (tbSame(T, old.coord) != tbSame(T, e.v0) && tbSame(T, old.coord) != tbSame(T, e.v1))) for (const TbStep& st : e.steps) if (st.a == a && st.b == b && (st.n0 == (int)n || st.n1 == (int)n)) {
              if (std::getenv("GEONEL_TBDBG")) { int ends = 0, endsClass = 0; for (const TbEdge& o : T.edges) if (!o.closed) for (int w : {o.v0, o.v1}) { if (w == old.coord) ++ends; if (tbSame(T, w) == tbSame(T, old.coord)) ++endsClass; } const TbVertex& W = T.vertices[(size_t)old.coord]; const std::array<double, 3> X = pointOf(C, W);
                std::fprintf(stderr, "dbg: touchApart: the edge %d (surfaces %d %d, vertices %d %d) passes through the vertex %d [%d %d %d] (class %d; ends of edges in it: %d, in its class: %d; at %.9g %.9g %.9g), which meets the point of its two surfaces and the auxiliary surface %d%c", edge, e.si, e.sj, e.v0, e.v1, old.coord, W.s[0], W.s[1], W.s[2], tbSame(T, old.coord), ends, endsClass, X[0], X[1], X[2], tc.aux, 10); }
              return true; } } }
        if (known && tbTouchProof() && metEnd < 0) {
          // (2026-12-19) The point meets the node of a vertex w on this curve that is no end of the edge and no end of
          // an arc of it. That the point IS w is not known. Proved as tbCheck proves it of two edges of a face
          // (docs/DESIGN.md, "表に無い点が、辺の弧に無い頂点の節とぶつかったとき"): the curve is traced again with the
          // node of w put where the point is; the point is on the edge exactly when an arc of the edge is cut in two
          // by it. Not traced, or two such vertices: not known - as before (tbTouchProof 1), or on the edge (2).
          bool on = false, told = false;
          if (others == 1) { std::vector<SsiNode> ex2 = ex; int q = -1; for (size_t k = 0; k < ex2.size(); ++k) if (ex2[k].coord == metOther) q = q < 0 ? (int)k : -2;
            if (q >= 0) { SsiNode moved = mine; moved.coord = metOther; ex2[(size_t)q] = moved;
              try { const PatchIntersection now = retrace(T, e.si, e.sj, pr, a, b, ex2, opt); const Arcs A = arcsOf(now); told = true; for (const TbStep& st : e.steps) if (st.a == a && st.b == b && remap(A, now, st).size() > 1) on = true; }
              catch (const BoolError& er) { if (er.stage == "internal") throw; told = false; } catch (const std::runtime_error&) { told = false; } } }
          ++tbTouchAsked()[told && !on ? 2 : 3]; if (on || (!told && tbTouchProof() == 2)) return true; continue; }
        if (known && tbTouchProof() && metEnd >= 0) {
          // (2026-12-19) The point meets the node of an END W of the edge. It is that end - and no point inside the
          // edge - when W is a common point of the same three patches inside the box in which the point is their ONLY
          // common point (TriplePoint::unique). W lies on the two patches of the edge, at the parameters of its node
          // on this curve. That it lies on the auxiliary surface too is taken from the books: a vertex of W's class
          // (`same`: one point, proved where the solid is made) that names the auxiliary surface, on this patch of
          // it, at the parameters that vertex holds. Where no vertex of the class names the auxiliary surface (an end
          // that is a point of four surfaces, held as vertices of other triples: the reader does not say that the
          // end lies on the auxiliary surface), nothing is proved: as before (tbTouchProof 1), or the point counts as
          // on the edge (2).
          const SsiNode& W = pr.I.pairs[(size_t)a][(size_t)b].nodes[(size_t)metEnd]; int ia = -1, ib = -1, im = -1; for (int x = 0; x < 3; ++x) { if (s[x] == e.si) ia = x; else if (s[x] == e.sj) ib = x; else im = x; }
          bool proved = ia >= 0 && ib >= 0 && im >= 0;
          for (int c = 0; c < 2 && proved; ++c) { if (!(t.unique[2 * ia + c].lo <= W.x[c].lo && W.x[c].hi <= t.unique[2 * ia + c].hi)) proved = false; if (!(t.unique[2 * ib + c].lo <= W.x[2 + c].lo && W.x[2 + c].hi <= t.unique[2 * ib + c].hi)) proved = false; }
          if (proved) { proved = false; const int cls = tbSame(T, W.coord);
            for (size_t w = 0; w < T.vertices.size() && !proved; ++w) { if (tbSame(T, (int)w) != cls) continue; const TbVertex& U = T.vertices[w];
              for (int x = 0; x < 3 && !proved; ++x) if (U.s[x] == tc.aux && U.p[x] == pm && t.unique[2 * im].lo <= U.pt.x[2 * x].lo && U.pt.x[2 * x].hi <= t.unique[2 * im].hi && t.unique[2 * im + 1].lo <= U.pt.x[2 * x + 1].lo && U.pt.x[2 * x + 1].hi <= t.unique[2 * im + 1].hi) proved = true; } }
          ++tbTouchAsked()[proved ? 0 : 1];
          if (!proved && std::getenv("GEONEL_TBDBG")) { const int cls = tbSame(T, W.coord); std::fprintf(stderr, "dbg: touchApart: edge %d (surfaces %d %d), auxiliary %d: the point meets the end %d (class %d), not proved to be it; the class:", edge, e.si, e.sj, tc.aux, W.coord, cls); for (size_t w = 0; w < T.vertices.size(); ++w) if (tbSame(T, (int)w) == cls) std::fprintf(stderr, " %zu[%d %d %d]", w, T.vertices[w].s[0], T.vertices[w].s[1], T.vertices[w].s[2]); std::fprintf(stderr, "%c", 10); }
          if (!proved && tbTouchProof() == 2) return true;
          continue; }
        if (known) continue;  // (a vertex on this curve: an end of the edge, or a vertex that lies on no arc of this edge - of another edge on the same curve, which this edge does not reach)
        ex.push_back(mine);
        PatchIntersection now; try { now = retrace(T, e.si, e.sj, pr, a, b, ex, opt); } catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { throw refuse(std::string("the points where two edges of a face could cross (their other faces touch): ") + er.what()); }
        const Arcs A = arcsOf(now);
        for (const TbStep& st : e.steps) if (st.a == a && st.b == b && remap(A, now, st).size() > 1) return true;
      }
    }
    return false;
  };
  if (!tc.only) {
    // The two touching surfaces may have common points outside the auxiliary surface too (a cylinder that runs on
    // into a torus - a pipe and its bend - meets it in one more curve). When the auxiliary surface is a PLANE (one
    // flat patch o + u eu + v ev) the two edges are told apart by its sides instead: with f = (eu x ev) . (x - o),
    //   - neither edge has a point of the plane on these patches but in its own end vertices (strays, of BOTH; the
    //     patch of the plane covers all of the plane that the patches of the edge reach: the box of their control
    //     points, put on the plane, lies in the patch - rational numbers), so f keeps one sign along every arc;
    //   - that sign is read at a node of the arc whose box (intervals) lies on one side; every node of these arcs
    //     that is not an end vertex of its edge must be such a node;
    //   - the signs of the one edge are all +, of the other all -.
    // Then a common point of the two has f = 0: an end vertex of both. Anything less: refused, as before.
    // (Before that, the cheap case: the boxes of the two pieces of edge have no common point.)
    const char* const no = "two edges of a face whose other faces touch along a curve and may meet elsewhere too: that the two edges do not cross is not proved (not yet)";
    const std::vector<BezierPatch>& AP = T.surfaces[(size_t)tc.aux]; if (AP.size() != 1) throw refuse(no);
    const BezierPatch& B = AP[0]; if (!(B.du == 1 && B.dv == 1 && B.h[0][3] == B.h[1][3] && B.h[0][3] == B.h[2][3] && B.h[0][3] == B.h[3][3]) || B.h[0][3].sign() == 0) throw refuse(no);
    const V3 o = fromH(B.h[0]), eu = fromH(B.h[2]) - o, ev = fromH(B.h[1]) - o; if (!isZero(fromH(B.h[3]) - o - eu - ev)) throw refuse(no);
    const V3 n = cross(eu, ev); const Q uu = dot(eu, eu), vv = dot(ev, ev), uv = dot(eu, ev), den = uu * vv - uv * uv; if (den.sign() == 0) throw refuse(no);
    // the box of the arcs of an edge on the patches (a, b): that of the control points of the one patch, cut down to that of the other (weights above zero: a patch lies in the hull of its control points)
    auto reach = [&](int edge, int a, int b, Q lo[3], Q hi[3]) -> bool {
      const TbEdge& e = T.edges[(size_t)edge]; const TbPair& pr = C.pair(e.si, e.sj); bool first = true;
      for (int w = 0; w < 2; ++w) { const BezierPatch& P = w ? T.surfaces[(size_t)e.sj][(size_t)pr.pb[(size_t)b]] : T.surfaces[(size_t)e.si][(size_t)pr.pa[(size_t)a]]; Q l[3], h[3]; bool f1 = true;
        for (const H4& c : P.h) { if (c[3].sign() <= 0) return false; const V3 x = fromH(c); for (int k = 0; k < 3; ++k) { if (f1 || x[k] < l[k]) l[k] = x[k]; if (f1 || h[k] < x[k]) h[k] = x[k]; } f1 = false; }
        for (int k = 0; k < 3; ++k) { if (first || lo[k] < l[k]) lo[k] = l[k]; if (first || h[k] < hi[k]) hi[k] = h[k]; } first = false; }
      return true; };
    { // the two boxes have no common point: nor have the edges (whatever the surfaces do elsewhere)
      Q lx[3], hx[3], ly[3], hy[3];
      if (reach(edgeX, aX, bX, lx, hx) && reach(edgeY, aY, bY, ly, hy)) for (int k = 0; k < 3; ++k) if (hx[k] < ly[k] || hy[k] < lx[k]) return; }
    auto side = [&](int edge, int a, int b) -> int {  // +1 / -1: the side of the plane of the arcs of the edge on the patches (a, b); 0: not known
      const TbEdge& e = T.edges[(size_t)edge]; const TbPair& pr = C.pair(e.si, e.sj); int sg = 0;
      { // the patch of the plane covers what the two patches of the edge can reach of the plane
        Q lo[3], hi[3]; if (!reach(edge, a, b, lo, hi)) return 0;
        for (int m = 0; m < 8; ++m) { const V3 w = V3(m & 1 ? hi[0] : lo[0], m & 2 ? hi[1] : lo[1], m & 4 ? hi[2] : lo[2]) - o;
          const Q u = (dot(w, eu) * vv - dot(w, ev) * uv) / den, v = (dot(w, ev) * uu - dot(w, eu) * uv) / den;
          if (u.sign() < 0 || Q(1) < u || v.sign() < 0 || Q(1) < v) return 0; }
      }
      const std::vector<SsiNode>& nodes = pr.I.pairs[(size_t)a][(size_t)b].nodes; bool any = false;
      for (size_t k = 0; k < e.steps.size(); ++k) { const TbStep& st = e.steps[k]; if (st.a != a || st.b != b) continue; any = true; int arc = 0;
        for (int end = 0; end < 2; ++end) { const SsiNode& nd = nodes[(size_t)(end ? st.n1 : st.n0)]; const bool vertex = !e.closed && (end ? k + 1 == e.steps.size() : k == 0);
          Z P[3]; int one = 2;
          if (boxInSpace(C.I(e.si, pr.pa[(size_t)a]).f, zOf(nd.x[0]), zOf(nd.x[1]), P)) { Z f = thin(0.0); for (int c = 0; c < 3; ++c) f = f + zOf(n[c]) * (P[c] - zOf(o[c])); one = sgn(f); }
          if (one == 2) { if (!vertex) return 0; continue; }
          if (arc && arc != one) return 0;
          arc = one; }
        if (!arc || (sg && sg != arc)) return 0;
        sg = arc; }
      return any ? sg : 0;
    };
    const int sX = side(edgeX, aX, bX), sY = side(edgeY, aY, bY);
    if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: touchApart by the sides of the auxiliary plane %d: edges %d (%d %d) and %d (%d %d): sides %d %d\n", tc.aux, edgeX, aX, bX, edgeY, aY, bY, sX, sY);
    if (!sX || !sY || sX == sY) throw refuse(no);
    if (strays(edgeX, aX, bX) || strays(edgeY, aY, bY)) throw refuse(no);
    return;
  }
  if (strays(edgeX, aX, bX) && strays(edgeY, aY, bY)) throw refuse("two edges of a face whose other faces touch: both pass through the surface of the touching curve away from their vertices (that they do not cross is not proved)");
}

// ---- vertices of four or more surfaces
// The parameters at which the patch B passes through the rational point X, when they lie in the box [u] x [v] (a box
// of doubles): proved exactly. A flat parallelogram (a plane of this file) is solved as the linear system it is; any
// other patch through pointOnPatchExact (the common zeros of three polynomials, as algebraic numbers).
inline bool pointInPatchBox(const BezierPatch& B, const V3& X, const Iv& U, const Iv& V) {
  if (B.du == 1 && B.dv == 1 && B.h[0][3] == B.h[1][3] && B.h[0][3] == B.h[2][3] && B.h[0][3] == B.h[3][3]) {
    const V3 o = fromH(B.h[0]), eu = fromH(B.h[2]) - o, ev = fromH(B.h[1]) - o;
    if (isZero(fromH(B.h[3]) - o - eu - ev)) {  // (X(u, v) = o + u eu + v ev)
      const Q uu = dot(eu, eu), vv = dot(ev, ev), uv = dot(eu, ev), den = uu * vv - uv * uv; if (den.sign() == 0) return false;
      const V3 w = X - o; const Q u = (dot(w, eu) * vv - dot(w, ev) * uv) / den, v = (dot(w, ev) * uu - dot(w, eu) * uv) / den;
      if (!isZero(w - eu * u - ev * v)) return false;  // (X is not in the plane)
      return !(u < Q::fromDouble(U.lo)) && !(Q::fromDouble(U.hi) < u) && !(v < Q::fromDouble(V.lo)) && !(Q::fromDouble(V.hi) < v);
    }
  }
  const double box[4] = {U.lo, U.hi, V.lo, V.hi}; std::vector<Pt2> pts;
  try { pts = pointOnPatchExact(B, toH(X, Q(1)), Q(0), box); } catch (const BoolError&) { throw; } catch (const std::runtime_error&) { return false; }
  for (const Pt2& p : pts) { const Iv a = p.x.approx(), b = p.y.approx(); if (a.lo >= U.lo && a.hi <= U.hi && b.lo >= V.lo && b.hi <= V.hi) return true; }
  return false;
}
// What is said of a corner (TbCorner) is so: refused otherwise.
inline void cornerCheck(const TbSolid& T, const TbCorner& K) {
  if (K.surfaces.size() < 4 || K.vertices.empty()) throw BoolError("internal", "trimmed B-rep: a vertex of four or more surfaces without them");
  std::set<int> through;
  for (int v : K.vertices) {
    if (v < 0 || v >= (int)T.vertices.size() || tbSame(T, v) != tbSame(T, K.vertices[0])) throw BoolError("internal", "trimmed B-rep: the vertices at a vertex of four or more surfaces are not in the books as one point");
    const TbVertex& V = T.vertices[(size_t)v];
    for (int k = 0; k < 3; ++k) {
      if (std::find(K.surfaces.begin(), K.surfaces.end(), V.s[k]) == K.surfaces.end()) throw BoolError("internal", "trimmed B-rep: a vertex at a vertex of four or more surfaces, on another surface");
      if (!pointInPatchBox(T.surfaces[(size_t)V.s[k]][(size_t)V.p[k]], K.X, V.pt.unique[2 * k], V.pt.unique[2 * k + 1])) throw refuse("a vertex where " + std::to_string(K.surfaces.size()) + " surfaces meet: the surfaces do not pass through one point (the point of some three of them is not the point of some other three)");
      through.insert(V.s[k]);
    }
  }
  for (int s : K.surfaces) if (!through.count(s)) throw BoolError("internal", "trimmed B-rep: a surface at a vertex of four or more surfaces that is not proved to pass through it");
}

// ---------------------------------------------------------------------------------------------------------------
// A face of a surface without a border that is the ONLY face of that surface does not pass through another face
// (2026-12-13; docs/DESIGN.md, "縁のない曲面にただ 1 つある面は、ほかの面を突き抜けない"). tbCrossScope.
//
// The face F on S and a face G on another surface P can have a common point only on the curve of S and P. That
// curve - all of it, of all patches - is cut in the points where it crosses an edge of F (a point of S, P and the
// edge's other surface Z that lies on the edge) and in those where it crosses an edge of G. Between two such points a
// piece is inside F all along or outside all along, and so for G. Which: where the piece starts or ends on an edge,
// by the side of Z to which it leaves (the sign of the determinant of the three normals there, against the side of Z
// on which the face lies along its edge: crossSign, as tbCut tells the pieces of the plane's curve); a piece that
// meets no edge by a point where it crosses a side of a patch (lineStatus) or a line across a patch (pieceInFace).
// The pieces that ARE edges of the solid (the edges of S and P) bound F. Refused: a piece inside F, or on its
// boundary, that is inside G and no edge of G - and whatever of all this cannot be told.
//
// P is taken a second time, as a surface of its own after all others (a copy: `ip`): the curve of S and the copy has
// S as its first surface whichever of the two comes first in the solid, and the edges of the solid on the curve of S
// and P keep their own tracing.
// ---------------------------------------------------------------------------------------------------------------
// the same point with the surface `from` called `to`, the three surfaces in rising order again
inline TbVertex vertexAs(const TbVertex& V, int from, int to) {
  int ord[3] = {0, 1, 2}, s[3]; for (int k = 0; k < 3; ++k) s[k] = V.s[k] == from ? to : V.s[k];
  std::sort(ord, ord + 3, [&](int a, int b) { return s[a] < s[b]; });
  TbVertex R = V; R.det = 0;
  for (int k = 0; k < 3; ++k) { const int o = ord[k]; R.s[k] = s[o]; R.p[k] = V.p[o]; for (int c = 0; c < 2; ++c) { R.pt.x[2 * k + c] = V.pt.x[2 * o + c]; R.pt.unique[2 * k + c] = V.pt.unique[2 * o + c]; } }
  return R;
}
// A piece of the curve of the surfaces si < sj that crosses no edge of the face H and no side of a patch of H's
// surface: inside H (1) or outside (0)? H lies on si (first) or on a surface with the patches of sj. As pieceByLine,
// for either of the two surfaces and with lines of both kinds (u = c, v = c), drawn through the piece's own points.
inline int pieceInFace(Ctx& C, const TbFace& H, FaceLines& L, int si, int sj, bool first, const std::vector<TbStep>& steps) {
  const TbSolid& T = C.T; const TbPair& pr = C.pair(si, sj); const int base = first ? 0 : 2, own = first ? si : sj, oth = first ? sj : si;
  std::vector<LineCand> cands;
  for (int ax = 0; ax < 2; ++ax) { std::map<int, std::pair<double, double>> range;
    for (const TbStep& st : steps) { const int p = first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b];
      for (const auto& sm : arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C.A(si, sj, st.a, st.b), st.n0, st.n1)) { const double x = sm[(size_t)(base + ax)]; auto it = range.find(p); if (it == range.end()) range[p] = {x, x}; else { it->second.first = std::min(it->second.first, x); it->second.second = std::max(it->second.second, x); } } }
    for (const auto& kv : range) { const double a = kv.second.first, b = kv.second.second, lo = a + 0.25 * (b - a), hi = a + 0.75 * (b - a); if (!(lo < hi) || !(lo > 0) || !(hi < 1)) continue;
      for (int k = 1; k <= 50; ++k) { const double step = std::ldexp(1.0, -k), c = std::ceil(lo / step) * step; if (c <= hi && c > 0 && c < 1) { cands.push_back(LineCand{kv.first, c, b - a, ax}); break; } } } }
  std::stable_sort(cands.begin(), cands.end(), [](const LineCand& x, const LineCand& y) { return x.w > y.w; });
  std::string last = "no point of the piece to draw a line through"; int tried = 0;
  for (const LineCand& cd : cands) {
    if (++tried > 8) break;
    const double cD = cd.u; const int p = cd.patch, ax = cd.ax; std::vector<Iv> mine;
    try {
      const BezierPatch sub = ax ? upperVOf(T.surfaces[(size_t)own][(size_t)p], Q::fromDouble(cD)) : upperU(T.surfaces[(size_t)own][(size_t)p], Q::fromDouble(cD));
      std::set<std::pair<int, int>> ab; for (const TbStep& st : steps) if ((first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b]) == p) ab.insert({st.a, st.b});
      for (const auto& x : ab) {
        SsiOptions o = C.opt; o.extraNodes.clear(); o.edgeCrossings = nullptr;
        const BezierPatch& other = T.surfaces[(size_t)oth][(size_t)(first ? pr.pb[(size_t)x.second] : pr.pa[(size_t)x.first])];
        const PatchIntersection J = first ? intersectPatches(sub, other, o) : intersectPatches(other, sub, o);
        std::vector<SsiNode> ex; const auto xt = pr.extras.find(x); if (xt != pr.extras.end()) ex = xt->second; const size_t had = ex.size();
        for (const SsiNode& nd : J.nodes) {
          if (nd.kind != 0) continue;
          if (!onLowSide(nd, first, ax)) continue;
          SsiNode y = nd; y.kind = 2; y.coord = -100 - (int)(ex.size() - had); y.coord2 = -1; y.cross = -1; y.exact = false; y.onP = y.onQ = -1;
          y.unique[base + ax] = Iv{std::nextafter(cD + (1 - cD) * nd.unique[base + ax].lo, -1e300), std::nextafter(cD + (1 - cD) * nd.unique[base + ax].hi, 1e300)}; y.x[base + ax] = Iv{cD, cD};
          ex.push_back(y);
        }
        if (ex.size() == had) continue;
        const PatchIntersection now = retrace(T, si, sj, pr, x.first, x.second, ex, C.opt); const Arcs A = arcsOf(now);
        for (const TbStep& st : steps) { if (st.a != x.first || st.b != x.second) continue; const std::vector<TbStep> r = remap(A, now, st);
          for (size_t k = 0; k + 1 < r.size(); ++k) { const SsiNode& nd = now.nodes[(size_t)r[k].n1]; if (nd.kind == 2 && nd.coord <= -100) mine.push_back(nd.x[base + 1 - ax]); } }
      }
    } catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); continue; }
    catch (const std::runtime_error& er) { last = er.what(); continue; }
    if (mine.empty()) { last = "the line misses the piece"; continue; }
    std::vector<LineNode> v; if (!lineAcross(C, H, p, cD, v, last, ax)) continue;
    const bool start = lineStatus(C, H, L, p, 1 - ax, 0, Iv{cD, cD});
    if (!v.empty() && v.front().up == start) throw refuse("a line across a patch starts on another side of the face than the side of the patch it starts on (the rings do not bound a region)");
    int below = -1; bool apart = true;
    for (size_t k = 0; k < v.size(); ++k) { if (ivBelow(v[k].r, mine[0])) below = (int)k; else if (!ivBelow(mine[0], v[k].r)) apart = false; }
    if (!apart) { last = "the piece crosses the line closer to an edge of the face than can be told apart"; continue; }
    return (below >= 0 ? v[(size_t)below].up : start) ? 1 : 0;
  }
  throw refuse("a piece of the curve of two surfaces that crosses no edge of a face and no side of a patch: inside the face or not is not told by a line across the patch: " + last);
}
// the face F of S (the only face of S; S without a border) and the faces Gs of P: W is the solid with more vertices
// and with P a second time (it grows by one surface with every call)
// (wide: P is an auxiliary surface of one flat patch, and the copy is a larger patch of the same plane - CrossWide -
//  so that the curve is that of S and the plane, all of it. Asked then: is a piece of that curve inside F? Gs is empty.)
struct CrossWide { BezierPatch patch; Q u0, ulen, v0, vlen; bool cuts = false; };  // a point (u, v) of the larger patch is the point (u0 + ulen u, v0 + vlen v) of the patch of P
// reachS / reachP (may be null: all): the patches of S that F reaches and those of P that the faces Gs reach
// (reachedPatches). The curve is traced on those alone: a face lies in the patches it reaches, so a common point of
// two faces is a common point of two such patches. (The other patches are given to the tracing as small flat patches
// far away, which meet nothing: the numbers of the patches stay what they are.)
// The curve of the two surfaces of the check, traced again with its new points, came out with other special points than
// the first time (retrace says "internal"). Seen on the real corpus (00000253, 00000321, 00000554) with the smaller
// budget of this check and not with the budget of the reading; why is NOT understood. The check takes it as "not
// proved" for this pair - nothing is concluded from the curve.
inline bool crossRetraced(const BoolError& e) { return std::string(e.what()).find("a pair of patches traced again") != std::string::npos; }
inline void crossPair(TbSolid& W, const int S, const TbFace& F, const int P, const std::vector<const TbFace*>& Gs, const SsiOptions& optIn, CrossWide* wide = nullptr, const std::vector<char>* reachS = nullptr, const std::vector<char>* reachP = nullptr, const std::set<std::pair<int, int>>* livePairs = nullptr) {
  // (the searches of this check with a budget of their own - tbCrossBoxes(): one that runs out says "not proved")
  SsiOptions opt = optIn; opt.maxBoxes = std::min(opt.maxBoxes, tbCrossBoxes()); const SsiOptions& optC = opt;
  // (pairs of patches proved apart by their boxes - crossApart - are not searched: their curve is empty)
  SsiOptions optI = optC; if (livePairs) optI.noCurve = [livePairs](int a, int b) { return livePairs->count({a, b}) == 0; };
  const int ip = (int)W.surfaces.size(); { const std::vector<BezierPatch> copy = wide ? std::vector<BezierPatch>{wide->patch} : W.surfaces[(size_t)P]; W.surfaces.push_back(copy); }
  // the parameters of a point of the copy from those of P (wide): the box x within the box `unique`, both for the larger patch - or refused
  auto asCopy = [&](const TbVertex& V0) { TbVertex V = vertexAs(V0, P, ip); if (!wide) return V;
    for (int k = 0; k < 3; ++k) if (V.s[k] == ip) for (int c = 0; c < 2; ++c) { const Q& o0 = c ? wide->v0 : wide->u0; const Z inv = zOf(Q(1) / (c ? wide->vlen : wide->ulen));
      auto to = [&](double t) { return (zOf(Iv{t, t}) - zOf(o0)) * inv; };
      Iv& x = V.pt.x[2 * k + c]; Iv& u = V.pt.unique[2 * k + c]; const Z xl = to(x.lo), xh = to(x.hi), ul = to(u.lo), uh = to(u.hi);
      x = Iv{xl.lo, xh.hi}; u = Iv{ul.hi, uh.lo}; if (!(u.lo <= x.lo && x.hi <= u.hi)) throw refuse("a vertex in an auxiliary plane: its box in a larger patch of that plane is not told"); }
    return V; };
  const int nS = (int)W.surfaces[(size_t)S].size(), nP = (int)W.surfaces[(size_t)ip].size(); const size_t oldV = W.vertices.size(); const bool crop = !W.touch.empty();
  // ---- the curve of S and P, of all their patches
  auto pr = std::make_shared<TbPair>(); for (int p = 0; p < nS; ++p) pr->pa.push_back(p); for (int q = 0; q < nP; ++q) pr->pb.push_back(q);
  { TbTick tick("check.cross.curve");
    if (!reachS && !reachP) pr->I = intersectSurfaces(W.surfaces[(size_t)S], W.surfaces[(size_t)ip], optC);
    else {
      Q far(0); bool any = false; for (int sf : {S, ip}) for (const BezierPatch& bp : W.surfaces[(size_t)sf]) for (const H4& h : bp.h) { if (h[3].sign() <= 0) throw refuse("a weight of a surface that is not positive"); const Q x = h[0] / h[3]; if (!any || far < x) far = x; any = true; }
      auto masked = [&](const std::vector<BezierPatch>& A, const std::vector<char>* reach, int lane) { std::vector<BezierPatch> R = A; if (!reach) return R;
        for (size_t k = 0; k < R.size(); ++k) if (k >= reach->size() || !(*reach)[k]) { BezierPatch d = A[k]; d.du = 1; d.dv = 1; const Q x = far + Q(100) + Q((int)(10 * k)), y = Q(10 * lane);
          d.h = {H4{x, y, Q(0), Q(1)}, H4{x, y + Q(1), Q(0), Q(1)}, H4{x + Q(1), y, Q(0), Q(1)}, H4{x + Q(1), y + Q(1), Q(0), Q(1)}}; R[k] = d; }
        return R; };
      pr->I = intersectSurfaces(masked(W.surfaces[(size_t)S], reachS, 0), masked(W.surfaces[(size_t)ip], wide ? nullptr : reachP, 1), optI);
    } }
  bool any = false; for (const auto& row : pr->I.pairs) for (const PatchIntersection& pi : row) if (!pi.nodes.empty()) any = true;
  if (std::getenv("GEONEL_TBDBG")) { int rs = 0, rp = 0, withNodes = 0; if (reachS) for (char c : *reachS) rs += c ? 1 : 0; if (reachP) for (char c : *reachP) rp += c ? 1 : 0; for (const auto& row : pr->I.pairs) for (const PatchIntersection& pi : row) if (!pi.nodes.empty()) ++withNodes;
    bool shared = false; for (const TbUse& u : F.uses) if (otherSurface(W.edges[(size_t)u.edge], S) == P) shared = true;
    std::fprintf(stderr, "dbg: crossstat: surfaces %d %d: patches reached %d of %d, %d of %d; pairs of patches with a curve %d; an edge of the two %d; wide %d%c", S, P, rs, nS, rp, nP, withNodes, (int)shared, wide ? 1 : 0, 10); }
  if (!any) { W.surfaces.pop_back(); return; }  // (the two surfaces have no common point)
  W.pairs[{S, ip}] = pr;
  Ctx C(W); C.opt = opt;
  const char* const through = "a surface passes through a vertex of a face of a surface without a border, or of a face that could meet that face (or cannot be told from doing so): that the two faces do not pass through one another is not proved";
  // a point of the curve where it meets an edge of the face (a vertex of W on the curve) -> {the other surface Z of that
  // edge, 1: the curve is inside the face after the point, 0: before it, -1: cut there, and not told from this point}
  typedef std::map<int, std::pair<int, int>> Marks;
  Marks sideF; std::vector<Marks> sideG(Gs.size());
  std::map<std::pair<int, int>, std::vector<int>> onPair;  // per pair of patches (of S, of the copy): the vertices put on its curve
  auto put = [&](const TbVertex& V) {  // a point of S, the copy and a third surface, as one more vertex of W on the curve
    int kS = -1, kP = -1; for (int k = 0; k < 3; ++k) { if (V.s[k] == S) kS = k; if (V.s[k] == ip) kP = k; }
    if (kS < 0 || kP < 0) throw BoolError("internal", "trimmed B-rep: a point of the curve of two surfaces that is not on both");
    const int id = (int)W.vertices.size(); const SsiNode mine = vertexNode(V, id, S, ip); const std::pair<int, int> key{V.p[kS], V.p[kP]};
    for (int o : onPair[key]) { const SsiNode old = vertexNode(W.vertices[(size_t)o], o, S, ip); bool meet = true; for (int c = 0; c < 4; ++c) if (mine.x[c].hi < old.x[c].lo || old.x[c].hi < mine.x[c].lo) meet = false;
      if (meet) throw refuse("an edge of a face of a surface without a border and an edge of another face meet in a point of the curve of their surfaces that is no vertex of both (or two such points cannot be told apart)"); }
    W.vertices.push_back(V); onPair[key].push_back(id); return id;
  };
  auto mark = [&](Marks& m, int id, int Z, int val) { const auto it = m.find(id); if (it == m.end()) m[id] = {Z, val}; else if (it->second.first != Z || it->second.second != val) it->second.second = -1; };
  // ---- the points of the solid on the curve: the vertices that are ends of edges, those that are one point taken as
  //      one (a point of four or more surfaces, an end of a tangent edge). A point with S among the surfaces of its
  //      vertices and P among them is a point of the curve; it is put on the curve as its vertex of S, P and a third
  //      surface (the first of them), with the copy for P.
  std::map<int, std::vector<int>> classOf;
  { std::set<int> used; for (const TbEdge& e : W.edges) if (!e.closed) { used.insert(e.v0); used.insert(e.v1); } for (int v : used) classOf[tbSame(W, v)].push_back(v); }
  std::map<int, int> cloneOf, classClone;
  for (const auto& kv : classOf) {
    bool anyS = false, anyP = false; int both = -1;
    for (int v : kv.second) { const TbVertex& V = W.vertices[(size_t)v]; bool hasS = false, hasP = false; for (int k = 0; k < 3; ++k) { if (V.s[k] == S) hasS = true; if (V.s[k] == P) hasP = true; }
      anyS = anyS || hasS; anyP = anyP || hasP; if (hasS && hasP && both < 0) both = v; }
    if (!anyS || !anyP) continue;
    if (both < 0) throw refuse(through);
    TbVertex Vc = asCopy(W.vertices[(size_t)both]); Vc.det = vertexDet(C, Vc); const int id = put(Vc); classClone[kv.first] = id; for (int v : kv.second) cloneOf[v] = id;
  }
  // The edges of a face that end in such a point (not those that lie on the curve itself). Where the face's other edge
  // at that point lies on the curve, or on the same surface Z again, the curve goes on from the point into the face
  // or out of it as it goes to the one side of Z or the other (a corner of the face between the curve and Z: the
  // curve beyond the corner is outside the face when the corner is convex and inside when it is not - in both cases
  // on the side of Z on which the face lies along its edge of Z, or not). Any other corner of the face on the curve:
  // the curve is cut there, and which side is which is asked elsewhere along the piece.
  auto endMarks = [&](const TbFace& H, bool ofF, Marks& m) {
    const int own = ofF ? S : P, cur = ofF ? P : S;
    std::map<int, std::vector<int>> at; for (const TbUse& u : H.uses) { const TbEdge& e = W.edges[(size_t)u.edge]; if (e.closed) continue; at[tbSame(W, e.v0)].push_back(otherSurface(e, own)); at[tbSame(W, e.v1)].push_back(otherSurface(e, own)); }
    for (const TbUse& u : H.uses) {
      const TbEdge& e = W.edges[(size_t)u.edge]; const int Z = otherSurface(e, own); if (Z == cur) continue;
      const TbPair& q = C.pair(e.si, e.sj);
      for (const TbStep& st : e.steps) for (int n : {st.n0, st.n1}) { const SsiNode& nd = q.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)n];
        if (nd.kind == 2 && cloneOf.count(nd.coord) && (e.closed || (nd.coord != e.v0 && nd.coord != e.v1))) throw refuse(through); }
      if (e.closed) continue;
      for (int w : {e.v0, e.v1}) { const int cls = tbSame(W, w); const auto cc = classClone.find(cls); if (cc == classClone.end()) continue;
        int val = -1; bool plain = true; for (int z : at[cls]) if (z != cur && z != Z) plain = false;
        // (Z touches S or P along a curve: where that curve passes through the point, the curve of S and P does not
        //  cross Z there - it touches it -, and the sign below would be the sign of a determinant that is zero. Cut,
        //  and not told from this point.)
        if (W.touch.count({std::min(Z, S), std::max(Z, S)}) || W.touch.count({std::min(Z, P), std::max(Z, P)})) plain = false;
        if (plain) for (int v : classOf[cls]) { const TbVertex& V = W.vertices[(size_t)v]; int hit = 0; for (int k = 0; k < 3; ++k) if (V.s[k] == S || V.s[k] == P || V.s[k] == Z) ++hit; if (hit != 3) continue;
          TbVertex Vc = asCopy(V); Vc.det = vertexDet(C, Vc); val = crossSign(S, ip, Vc) == u.side ? 1 : 0; break; }
        mark(m, cc->second, Z, val); }
    }
  };
  endMarks(F, true, sideF);
  for (size_t g = 0; g < Gs.size(); ++g) endMarks(*Gs[g], false, sideG[g]);
  // ---- the other points where the curve meets an edge of F or of a G: the common points of the edge's two patches
  //      and a patch of the third surface (only patches that have a piece of the curve), those that are no vertex of
  //      the solid and lie on the edge
  auto known = [&](const TbVertex& Vp0) {  // (of three surfaces of the solid, rising) a vertex of the solid?
    if (wide) { const TbVertex Vq = vertexAs(Vp0, P, ip);  // (with the larger patch: one of the points put on the curve above, in its parameters)
      for (const auto& kc : classClone) { const TbVertex& V = W.vertices[(size_t)kc.second]; if (V.s[0] != Vq.s[0] || V.s[1] != Vq.s[1] || V.s[2] != Vq.s[2] || V.p[0] != Vq.p[0] || V.p[1] != Vq.p[1] || V.p[2] != Vq.p[2]) continue;
        bool in = true; for (int c = 0; c < 6; ++c) if (V.pt.x[c].hi < Vq.pt.unique[c].lo || V.pt.x[c].lo > Vq.pt.unique[c].hi) in = false; if (in) return true; }
      return false; }
    const TbVertex& Vp = Vp0;
    // (Only a vertex that is an end of an edge was taken above - cloneOf. The list of the vertices of a solid that an
    //  operation has made also holds points that no edge ends in: a point of three surfaces found on the way, in the
    //  middle of an edge of the result. Such a point is NOT known here - until 2026-12-16 it was, and the place where
    //  the curve crosses that edge was left out without a word: the piece of the curve on the two sides of the edge
    //  was taken for one piece, inside the face or outside as one of its ends said. Found on a real part, 00000401
    //  less a box: "inside" for a piece that ran on out of the face, docs/DECISIONS.md. Now such a point is a point
    //  of the edge like any other: `listed`, below.)
    for (size_t v = 0; v < oldV; ++v) { const TbVertex& V = W.vertices[v]; if (!cloneOf.count((int)v)) continue; if (V.s[0] != Vp.s[0] || V.s[1] != Vp.s[1] || V.s[2] != Vp.s[2] || V.p[0] != Vp.p[0] || V.p[1] != Vp.p[1] || V.p[2] != Vp.p[2]) continue;
      bool in = true; for (int c = 0; c < 6; ++c) if (V.pt.x[c].hi < Vp.pt.unique[c].lo || V.pt.x[c].lo > Vp.pt.unique[c].hi) in = false; if (in) return true; }
    return false;
  };
  // A point of an edge's two patches and a patch of the third surface that is a point of the list of vertices in
  // which no edge ends (see `known`): the node of that point on the curve of the edge's two patches, -1 if it is no
  // such point, -2 if it is one and has no node there.
  std::set<int> edgeEnds; for (const TbEdge& e : W.edges) if (!e.closed) { edgeEnds.insert(e.v0); edgeEnds.insert(e.v1); }
  auto listed = [&](const TbVertex& Vp, const std::vector<SsiNode>& nodes) {
    for (size_t v = 0; v < oldV; ++v) { if (edgeEnds.count((int)v)) continue; const TbVertex& V = W.vertices[v]; if (V.s[0] != Vp.s[0] || V.s[1] != Vp.s[1] || V.s[2] != Vp.s[2] || V.p[0] != Vp.p[0] || V.p[1] != Vp.p[1] || V.p[2] != Vp.p[2]) continue;
      bool in = true; for (int c = 0; c < 6; ++c) if (V.pt.x[c].hi < Vp.pt.unique[c].lo || V.pt.x[c].lo > Vp.pt.unique[c].hi) in = false; if (!in) continue;
      for (int m = 0; m < (int)nodes.size(); ++m) if (nodes[(size_t)m].kind == 2 && nodes[(size_t)m].coord == (int)v) return m;
      return -2; }
    return -1; };
  std::map<std::array<int, 6>, std::vector<TriplePoint>> found; std::map<std::array<int, 7>, int> made;  // (the points of an edge's two patches and a patch of the third surface; those put on the curve)
  auto edgePoints = [&](const TbFace& H, bool ofF, Marks& side) {
    const int own = ofF ? S : P, third = ofF ? ip : S, nThird = ofF ? nP : nS;
    for (const TbUse& u : H.uses) {
      const TbEdge& e = W.edges[(size_t)u.edge]; const int Z = otherSurface(e, own); if (Z == (ofF ? P : S)) continue;  // (an edge on the curve itself)
      const TbPair& q = C.pair(e.si, e.sj); std::set<std::pair<int, int>> ab; for (const TbStep& st : e.steps) ab.insert({st.a, st.b});
      // The other surface Z of the edge TOUCHES the third surface along a curve, and the two have no common point
      // outside the auxiliary surface A through that curve (TbTouch::only): the common points of the edge and the
      // third surface are points of Z and the third surface, so points of A. They are looked for as the points of
      // the edge on A (the three surfaces of the edge and A cross; those of the edge and the third surface would
      // touch, and that search does not end). One that is an end of the edge is a point of the curve taken above, or
      // no point of it; one between the ends of the edge is not placed on the curve here: refused.
      { const int thirdReal = ofF ? P : S; const auto tc = wide ? W.touch.end() : W.touch.find({std::min(Z, thirdReal), std::max(Z, thirdReal)});
        if (tc != W.touch.end() && tc->second.only && !tc->second.cross && tc->second.aux >= 0) { const int A = tc->second.aux;
          for (const auto& x : ab) { const int pa = q.pa[(size_t)x.first], pb = q.pb[(size_t)x.second];
            for (int pm = 0; pm < (int)W.surfaces[(size_t)A].size(); ++pm) {
              std::vector<TriplePoint> tps; { TbTick tick("check.cross.triple"); tps = triplePointsFor(crop, W.surfaces[(size_t)e.si][(size_t)pa], W.surfaces[(size_t)e.sj][(size_t)pb], W.surfaces[(size_t)A][(size_t)pm], optC); }
              for (const TriplePoint& tp : tps) {
                TbVertex Vt; Vt.s[0] = e.si; Vt.s[1] = e.sj; Vt.s[2] = A; Vt.p[0] = pa; Vt.p[1] = pb; Vt.p[2] = pm; Vt.pt = tp;
                const SsiNode mine = vertexNode(Vt, -7, e.si, e.sj); bool clash = false, clashEnd = false;
                for (const SsiNode& old : q.I.pairs[(size_t)x.first][(size_t)x.second].nodes) if (old.kind == 2) { bool meet = true; for (int c = 0; c < 4; ++c) if (mine.x[c].hi < old.x[c].lo || old.x[c].hi < mine.x[c].lo) meet = false; if (meet) { clash = true; if (!e.closed && (old.coord == e.v0 || old.coord == e.v1)) clashEnd = true; } }
                if (clash) { if (!clashEnd) throw refuse(through);
                  for (int w : {e.v0, e.v1}) { const SsiNode nw = vertexNode(W.vertices[(size_t)w], w, e.si, e.sj); bool meet = true; for (int c = 0; c < 4; ++c) if (mine.x[c].hi < nw.x[c].lo || nw.x[c].hi < mine.x[c].lo) meet = false; if (!meet) continue;
                    const auto cc = classClone.find(tbSame(W, w)); if (cc != classClone.end()) { mark(side, cc->second, Z, -1); continue; }
                    // (no point of the curve is known at this end: then the end must be proved to be off the third
                    //  surface - its box in space apart from the box of every patch of that surface)
                    const TbVertex& Vw = W.vertices[(size_t)w]; decltype(zOf(Q(0))) X[3]; if (!boxInSpace(C.I(Vw.s[0], Vw.p[0]).f, zOf(Vw.pt.x[0]), zOf(Vw.pt.x[1]), X)) throw refuse(through);
                    for (const BezierPatch& bp : W.surfaces[(size_t)third]) { bool apart = false;
                      for (int k = 0; k < 3 && !apart; ++k) { bool below = true, above = true; for (const H4& h : bp.h) { if (h[3].sign() <= 0) throw refuse(through); const Q v = h[(size_t)k] / h[3]; if (!(v < Q::fromDouble(X[k].lo))) below = false; if (!(Q::fromDouble(X[k].hi) < v)) above = false; } if (below || above) apart = true; }
                      if (!apart) throw refuse(through); } }
                  continue; }
                std::vector<SsiNode> ex; const auto xt = q.extras.find(x); if (xt != q.extras.end()) ex = xt->second; ex.push_back(mine);
                PatchIntersection now; { TbTick tick("check.cross.retrace"); now = retrace(W, e.si, e.sj, q, x.first, x.second, ex, opt); }
                const Arcs A2 = arcsOf(now);
                for (const TbStep& st : e.steps) if (st.a == x.first && st.b == x.second && remap(A2, now, st).size() > 1) throw refuse("an edge of a face meets, between its ends, the curve along which its other surface touches the surface it is asked about: the point is not placed on the curve of the two surfaces (not yet)");
              } } }
          continue; } }
      for (const auto& x : ab) {
        const int pa = q.pa[(size_t)x.first], pb = q.pb[(size_t)x.second], pOwn = e.si == own ? pa : pb;
        for (int t = 0; t < nThird; ++t) {
          const PatchIntersection& onCurve = ofF ? pr->I.pairs[(size_t)pOwn][(size_t)t] : pr->I.pairs[(size_t)t][(size_t)pOwn]; if (onCurve.nodes.empty()) continue;
          const std::array<int, 6> key{e.si, e.sj, x.first, x.second, ofF ? 0 : 1, t};
          auto it = found.find(key);
          if (it == found.end()) { TbTick tick("check.cross.triple"); it = found.emplace(key, triplePointsFor(crop, W.surfaces[(size_t)e.si][(size_t)pa], W.surfaces[(size_t)e.sj][(size_t)pb], W.surfaces[(size_t)third][(size_t)t], optC)).first; }
          int tIndex = -1;
          for (const TriplePoint& tp : it->second) { ++tIndex;
            TbVertex Vt; Vt.s[0] = e.si; Vt.s[1] = e.sj; Vt.s[2] = third; Vt.p[0] = pa; Vt.p[1] = pb; Vt.p[2] = t; Vt.pt = tp;
            if (known(vertexAs(Vt, ip, P))) continue;  // (a vertex of the solid: taken above)
            const std::array<int, 7> mk{key[0], key[1], key[2], key[3], key[4], key[5], tIndex}; const auto was = made.find(mk);
            // on the edge? As a point more on the curve of the edge's two patches, traced again.
            const SsiNode mine = vertexNode(Vt, -7, e.si, e.sj); bool clash = false, clashEnd = false;
            // (a point of the list in which no edge ends, with its node on the curve of the edge's two patches: it
            //  lies on the edge where a piece of the edge ends in that node - strictly between the ends of the edge,
            //  being an end of none. Then it is put on the curve of S and P with its mark like a point found here.)
            if (!wide) { const int m = listed(vertexAs(Vt, ip, P), q.I.pairs[(size_t)x.first][(size_t)x.second].nodes);
              if (m >= 0) { bool onEdge = false; for (const TbStep& st : e.steps) if (st.a == x.first && st.b == x.second && (st.n0 == m || st.n1 == m)) onEdge = true;
                if (!onEdge) continue;
                int id; if (was != made.end()) id = was->second; else { TbVertex Vm = ofF ? Vt : vertexAs(Vt, P, ip); Vm.det = vertexDet(C, Vm); id = put(Vm); made[mk] = id; }
                ++tbCrossListed(); mark(side, id, Z, crossSign(S, ip, W.vertices[(size_t)id]) == u.side ? 1 : 0); continue; } }
            for (const SsiNode& old : q.I.pairs[(size_t)x.first][(size_t)x.second].nodes) if (old.kind == 2) { bool meet = true; for (int c = 0; c < 4; ++c) if (mine.x[c].hi < old.x[c].lo || old.x[c].hi < mine.x[c].lo) meet = false; if (meet) { clash = true; if (!e.closed && (old.coord == e.v0 || old.coord == e.v1)) clashEnd = true; } }
            if (clash) {  // (an end of the edge that is a point of the curve: cut there, taken above or not told; anything else: refused)
              int end = -1; if (clashEnd) for (int w : {e.v0, e.v1}) { const auto cc = classClone.find(tbSame(W, w)); if (cc != classClone.end()) { const SsiNode nw = vertexNode(W.vertices[(size_t)w], w, e.si, e.sj); bool meet = true; for (int c = 0; c < 4; ++c) if (mine.x[c].hi < nw.x[c].lo || nw.x[c].hi < mine.x[c].lo) meet = false; if (meet) end = cc->second; } }
              if (end < 0) throw refuse(through);
              mark(side, end, Z, -1); continue; }
            std::vector<SsiNode> ex; const auto xt = q.extras.find(x); if (xt != q.extras.end()) ex = xt->second; ex.push_back(mine);
            PatchIntersection now; { TbTick tick("check.cross.retrace"); now = retrace(W, e.si, e.sj, q, x.first, x.second, ex, opt); }
            const Arcs A = arcsOf(now); bool onEdge = false;
            for (const TbStep& st : e.steps) if (st.a == x.first && st.b == x.second && remap(A, now, st).size() > 1) onEdge = true;
            if (!onEdge) continue;
            int id;
            if (was != made.end()) id = was->second;
            else { TbVertex Vm = ofF ? Vt : vertexAs(Vt, P, ip); Vm.det = vertexDet(C, Vm); id = put(Vm); made[mk] = id; }
            mark(side, id, Z, crossSign(S, ip, W.vertices[(size_t)id]) == u.side ? 1 : 0);
          }
        }
      }
    }
  };
  edgePoints(F, true, sideF);
  for (size_t g = 0; g < Gs.size(); ++g) edgePoints(*Gs[g], false, sideG[g]);
  // ---- the curve traced again through all those points
  for (const auto& kv : onPair) {
    std::vector<SsiNode>& ex = pr->extras[kv.first]; for (int v : kv.second) ex.push_back(vertexNode(W.vertices[(size_t)v], v, S, ip));
    PatchIntersection now; { TbTick tick("check.cross.retrace"); now = retrace(W, S, ip, *pr, kv.first.first, kv.first.second, ex, optC); }
    pr->I.pairs[(size_t)kv.first.first][(size_t)kv.first.second] = std::move(now);
  }
  Ctx C2(W); C2.opt = opt; Walker Wk(C2, S, ip);
  typedef std::array<int, 3> Arc;  // (a, b, n0)
  auto nodeOf = [&](int id, int& a, int& b, int& n) { for (const auto& kv : onPair) for (int v : kv.second) if (v == id) { a = kv.first.first; b = kv.first.second; const auto& nodes = pr->I.pairs[(size_t)a][(size_t)b].nodes; for (n = 0; n < (int)nodes.size(); ++n) if (nodes[(size_t)n].kind == 2 && nodes[(size_t)n].coord == id) return true; } return false; };
  // ---- the pieces that are edges of the solid: the edges of S and P (every one an edge of F, and of one face of P)
  std::set<Arc> edgeF; std::vector<std::set<Arc>> edgeG(Gs.size());
  for (size_t k = 0; k < W.edges.size(); ++k) {
    const TbEdge& e = W.edges[k]; if (!((e.si == S && e.sj == P) || (e.si == P && e.sj == S))) continue;
    { bool ofF = false; for (const TbUse& u : F.uses) if (u.edge == (int)k) ofF = true; if (!ofF) continue; }  // (an edge of another face of S: a piece of the curve like any other)
    int a = -1, b = -1, n = -1, endId = -1;
    if (!e.closed) {
      // (the edge runs along N_sj x N_si, the curve of S and the copy along N_P x N_S: the same way when S comes first)
      const int from = S < P ? e.v0 : e.v1, to = S < P ? e.v1 : e.v0; const auto cf = cloneOf.find(from), ct = cloneOf.find(to);
      if (cf == cloneOf.end() || ct == cloneOf.end() || !nodeOf(cf->second, a, b, n)) throw refuse("an edge of a surface without a border is not found on the curve of its two surfaces (its ends are no points of both)");
      endId = ct->second;
    } else {
      // (a closed edge has no vertex: a node of its own curve - a point where it crosses a side of a patch, or turns -
      //  is found again as a node of the curve here: the one node of that kind in the box in which the old one is the
      //  only one. A curve through that point is the edge: the two surfaces cross there, one curve passes. With the
      //  larger patch of the plane: a point where the edge crosses a side of a patch of S, the box of the new node
      //  put back into the parameters of the patch of P.)
      const TbPair& q = C.pair(e.si, e.sj); const bool sFirst = e.si == S;
      for (const TbStep& st : e.steps) { const SsiNode& old = q.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)st.n0];
        if (n >= 0) break;
        if (old.kind != 0 && (old.kind != 1 || wide)) continue;
        if (wide && (old.kind != 0 || (old.coord < 2) != sFirst || old.coord2 >= 0 || old.seam != 0 || old.exact)) continue;
        const int a1 = sFirst ? q.pa[(size_t)st.a] : q.pb[(size_t)st.b], b1 = sFirst ? q.pb[(size_t)st.b] : q.pa[(size_t)st.a]; const auto& nodes = pr->I.pairs[(size_t)a1][(size_t)b1].nodes; int hits = 0, hit = -1;
        for (int m = 0; m < (int)nodes.size(); ++m) { const SsiNode& y = nodes[(size_t)m]; if (y.kind != old.kind) continue; bool in = true;
          // (the new node in the box in which the old one is the only one of its kind - or, without the larger patch,
          //  the old one in the box in which the new one is: either way the two are one point)
          bool newInOld = true, oldInNew = !wide;
          for (int c = 0; c < 4; ++c) { const int oc = sFirst ? c : (c + 2) % 4; const Iv& u = old.unique[oc]; Iv yx = y.x[c];
            if (wide && c >= 2) { const Z back = zOf(c == 2 ? wide->u0 : wide->v0) + zOf(c == 2 ? wide->ulen : wide->vlen) * zOf(yx); yx = Iv{back.lo, back.hi}; }
            if (!(u.lo <= yx.lo && yx.hi <= u.hi)) newInOld = false;
            if (!(y.unique[c].lo <= old.x[oc].lo && old.x[oc].hi <= y.unique[c].hi)) oldInNew = false; }
          if (!newInOld && !oldInNew) in = false;
          if (old.kind == 0 && (y.coord != (sFirst ? old.coord : (old.coord + 2) % 4) || y.side != old.side)) in = false;
          if (in) { hit = m; ++hits; } }
        if (hits == 1) { a = a1; b = b1; n = hit; break; } }
      if (n < 0) throw refuse("a closed edge of a surface without a border is not found on the curve of its two surfaces traced whole");
    }
    // (the node found may be the one where the curve leaves that pair of patches: on from its mate)
    if (C2.A(S, ip, a, b).nxt[(size_t)n] < 0 && !Wk.across(a, b, n)) throw refuse("an edge of a surface without a border runs off the curve of its two surfaces traced whole");
    std::set<Arc> arcs; const Arc start{a, b, n};
    for (int guard = 0;; ++guard) {
      if (guard > 1000000) throw BoolError("internal", "trimmed B-rep: an edge on the curve of its surfaces does not end");
      TbStep st; if (!Wk.step(a, b, n, st)) throw refuse("an edge of a surface without a border runs off the curve of its two surfaces traced whole");
      arcs.insert(Arc{a, b, n}); n = st.n1; const SsiNode& nd = Wk.node(a, b, n);
      if (endId >= 0 && nd.kind == 2 && nd.coord == endId) break;
      if (!Wk.across(a, b, n)) throw refuse("an edge of a surface without a border runs off the curve of its two surfaces traced whole");
      if (endId < 0 && Arc{a, b, n} == start) break;
    }
    edgeF.insert(arcs.begin(), arcs.end());
    for (size_t g = 0; g < Gs.size(); ++g) for (const TbUse& u : Gs[g]->uses) if (u.edge == (int)k) edgeG[g].insert(arcs.begin(), arcs.end());
  }
  // ---- per face: the pieces inside it
  auto insideOf = [&](const TbFace& H, bool first, const Marks& sideAt, const std::set<Arc>& own) {
    std::set<Arc> in; FaceLines L; bool haveLines = false;
    const std::vector<Chain> chains = chainsOf(C2, S, ip, [&](int v) { return sideAt.count(v) != 0; });
    for (const Chain& ch : chains) {
      size_t mine = 0; for (const TbStep& st : ch.steps) if (own.count(Arc{st.a, st.b, st.n0})) ++mine;
      if (mine == ch.steps.size()) continue;  // (edges of the face itself)
      if (mine) throw refuse("the curve of two surfaces runs on from an edge of a face with no vertex of the face between: inside the face or not is not told");
      int st1 = -1;
      auto say = [&](int x) { if (st1 >= 0 && st1 != x) throw refuse("a piece of the curve of two surfaces is inside a face at one end and outside at the other"); st1 = x; };
      if (H.uses.empty()) st1 = 1;  // (a face without an edge: the whole surface)
      else {
        if (ch.v0 >= 0 && sideAt.at(ch.v0).second >= 0) say(sideAt.at(ch.v0).second);
        if (ch.v1 >= 0 && sideAt.at(ch.v1).second >= 0) say(1 - sideAt.at(ch.v1).second);
        if (st1 < 0) {
          if (!haveLines) { L = faceLines(C2, H); haveLines = true; }
          for (const TbStep& st : ch.steps) { for (int nd : {st.n0, st.n1}) {
              const SsiNode& x = pr->I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)nd]; if (x.kind != 0 || x.exact || x.coord2 >= 0 || x.seam != 0 || x.seamEnd) continue;
              if (first != (x.coord < 2)) continue;
              const int c = x.coord % 2; st1 = lineStatus(C2, H, L, first ? st.a : st.b, c, x.side, x.x[(first ? 0 : 2) + 1 - c]) ? 1 : 0; break; }
            if (st1 >= 0) break; }
          if (st1 < 0) st1 = pieceInFace(C2, H, L, S, ip, first, ch.steps);
        }
      }
      // A piece that ends where the curve ends - at a side of a patch beyond which there is no curve: the border of a
      // surface, or a patch the face does not reach (left out of the search). If that side is a side of a patch of the
      // face's OWN surface, the face is not there (its inside reaches neither the border of its surface - 3 of tbCheck -
      // nor a patch it does not reach), so the piece is outside the face. One found inside is a contradiction: not proved.
      if (st1 == 1 && !H.uses.empty()) for (int end = 0; end < 2; ++end) { if ((end == 0 ? ch.v0 : ch.v1) >= 0 || ch.steps.empty()) continue;
        const TbStep& stE = end == 0 ? ch.steps.front() : ch.steps.back(); const SsiNode& x = pr->I.pairs[(size_t)stE.a][(size_t)stE.b].nodes[(size_t)(end == 0 ? stE.n0 : stE.n1)];
        if (ch.closed) continue;
        if (x.kind != 0 || first == (x.coord < 2) || x.coord2 >= 0) throw refuse("a piece of the curve of two surfaces is found inside a face and ends at a side of a patch of that face's surface beyond which the face is not (or where it ends is not told)"); }
      if (std::getenv("GEONEL_TBDBG2")) { std::fprintf(stderr, "dbg: cross: chain of %s face (surfaces %d %d): ends %d %d, %d steps, first (%d %d %d), inside %d; marks at the ends %d %d%c", first ? "the first" : "a second", S, P, ch.v0, ch.v1, (int)ch.steps.size(), ch.steps.empty() ? -1 : ch.steps[0].a, ch.steps.empty() ? -1 : ch.steps[0].b, ch.steps.empty() ? -1 : ch.steps[0].n0, st1, ch.v0 >= 0 ? sideAt.at(ch.v0).second : -9, ch.v1 >= 0 ? sideAt.at(ch.v1).second : -9, 10); }
      if (st1 == 1) for (const TbStep& st : ch.steps) in.insert(Arc{st.a, st.b, st.n0});
    }
    return in;
  };
  { TbTick tick("check.cross.inside");
    const std::set<Arc> inF = insideOf(F, true, sideF, edgeF); if (wide) wide->cuts = !inF.empty();
    for (size_t g = 0; g < Gs.size(); ++g) {
      if (inF.empty()) { bool more = false; for (const Arc& x : edgeF) if (!edgeG[g].count(x)) more = true; if (!more) continue; }  // (nothing of the curve in F but edges of this face)
      const std::set<Arc> inG = insideOf(*Gs[g], false, sideG[g], edgeG[g]);
      for (const Arc& x : inG) if ((inF.count(x) || edgeF.count(x)) && !edgeG[g].count(x)) {
        if (std::getenv("GEONEL_TBDBG")) { std::fprintf(stderr, "dbg: cross: surfaces %d and %d, face %d of %d on the second: the arc (%d %d %d) is %s and in that face; the first has %d uses, the second %d; pieces in the first %d, edge arcs of the first %d, pieces in the second %d, its edge arcs %d%c", S, P, (int)g, (int)Gs.size(), std::get<0>(x), std::get<1>(x), std::get<2>(x), inF.count(x) ? "in the first face" : "an edge of the first face", (int)F.uses.size(), (int)Gs[g]->uses.size(), (int)inF.size(), (int)edgeF.size(), (int)inG.size(), (int)edgeG[g].size(), 10);
          std::fprintf(stderr, "dbg: cross:   vertices of the solid %d; the first face's edges:", (int)oldV); for (const TbUse& u : F.uses) { const TbEdge& e = W.edges[(size_t)u.edge]; std::fprintf(stderr, " (%d %d|%d %d c%d side %d)", e.si, e.sj, e.v0, e.v1, (int)e.closed, u.side); }
          std::fprintf(stderr, "; the second's:"); for (const TbUse& u : Gs[g]->uses) { const TbEdge& e = W.edges[(size_t)u.edge]; std::fprintf(stderr, " (%d %d|%d %d c%d side %d)", e.si, e.sj, e.v0, e.v1, (int)e.closed, u.side); }
          std::fprintf(stderr, "; touch:"); for (const auto& t : W.touch) std::fprintf(stderr, " (%d %d only %d cross %d)", t.first.first, t.first.second, (int)t.second.only, (int)t.second.cross); std::fprintf(stderr, "%c", 10);
          for (const auto& kv : sideG[g]) { const TbVertex& V = W.vertices[(size_t)kv.first]; std::fprintf(stderr, "dbg: cross:   point %d: surfaces %d %d %d det %d at %.9g %.9g | %.9g %.9g | %.9g %.9g%c", kv.first, V.s[0], V.s[1], V.s[2], V.det, V.pt.x[0].lo, V.pt.x[1].lo, V.pt.x[2].lo, V.pt.x[3].lo, V.pt.x[4].lo, V.pt.x[5].lo, 10); }
          for (const auto& kv : sideG[g]) std::fprintf(stderr, "dbg: cross:   mark of the second at %d: other surface %d, %d%c", kv.first, kv.second.first, kv.second.second, 10);
          for (const auto& kv : sideF) std::fprintf(stderr, "dbg: cross:   mark of the first at %d: other surface %d, %d%c", kv.first, kv.second.first, kv.second.second, 10); }
        throw refuse("a face of a surface without a border passes through another face (a piece of the curve of their surfaces lies in both: the solid crosses itself there; a face that looks the wrong way is, by its edges, the rest of its surface)"); }
    }
  }
}
// The patches of its surface that the face H reaches: those with a piece of an edge of H, and those without one of
// which a point of a side is inside H (lineStatus; a patch without a piece of an edge is inside H or outside as a
// whole). A patch of which that is not told counts as reached.
inline std::vector<char> reachedPatches(Ctx& C, const TbFace& H) {
  const TbSolid& T = C.T; const size_t nS = T.surfaces[(size_t)H.surf].size(); std::vector<char> reached(nS, 0);
  if (H.uses.empty()) { reached.assign(nS, 1); return reached; }
  for (const TbUse& u : H.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; const TbPair& pr = C.pair(e.si, e.sj); const bool first = H.surf == e.si;
    for (const TbStep& st : e.steps) reached[(size_t)(first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b])] = 1; }
  FaceLines L; bool haveLines = false;
  for (size_t p = 0; p < nS; ++p) { if (reached[p]) continue; if (!haveLines) { L = faceLines(C, H); haveLines = true; }
    bool told = false, in = true;
    for (int k = 0; k < 4 && !told; ++k) { int c, e; lineOfSide(k, c, e); for (double r : {0.5, 0.25, 0.75}) { try { in = lineStatus(C, H, L, (int)p, c, e, Iv{r, r}); told = true; break; } catch (const BoolError& er) { if (er.stage == "internal") throw; } } }
    reached[p] = !told || in; }
  return reached;
}
// On which side of the plane of the auxiliary surface `aux` (one flat patch) does the face H lie - in which closed
// half space? +1: where the normal of the patch points to, -1: the other, 0: not told. Told patch by patch of the
// surface of H. With f = n . (x - o) the plane, the numerator of f on a patch is a polynomial with the Bernstein
// coefficients n . (w x - w o) of its control points (rational numbers; the weights are positive):
//  - a patch whose coefficients are all >= 0 lies in f >= 0, one whose are all <= 0 in f <= 0;
//  - a patch that H does not reach - no edge of H has a piece on it, and a point of a side of it is outside H
//    (lineStatus), so all of it is - does not count;
//  - a patch with coefficients of both signs that H reaches: the points of the patch in the plane are those of its
//    curve with the patch of the plane (which covers all of the plane that the patch can reach: the box of its
//    control points, put on the plane, lies in it). When every arc of that curve is an arc of an edge of H (an edge
//    of the surface of H and `aux`: H lies on the side `side` of it, and what lies on the other side of that arc is
//    not H), and every other piece of an edge of H on the patch has a point proved to be on that side (such a piece
//    does not meet the plane but in a vertex), then no part of the patch beyond the plane is in H: such a part
//    would be bounded by arcs of the curve - beyond which H is not - and by edges of H beyond the plane, and
//    there are none.
// H reaches patches of one side only: that is its side.
inline int planeSide(Ctx& C, const TbFace& H, int aux) {
  const TbSolid& T = C.T; if (aux < 0 || T.surfaces[(size_t)aux].size() != 1) return 0;
  const BezierPatch& B = T.surfaces[(size_t)aux][0]; if (!(B.du == 1 && B.dv == 1 && B.h[0][3] == B.h[1][3] && B.h[0][3] == B.h[2][3] && B.h[0][3] == B.h[3][3]) || B.h[0][3].sign() <= 0) return 0;
  const V3 o = fromH(B.h[0]), eu = fromH(B.h[2]) - o, ev = fromH(B.h[1]) - o; if (!isZero(fromH(B.h[3]) - o - eu - ev)) return 0;
  const V3 n = cross(eu, ev); const Q uu = dot(eu, eu), vv = dot(ev, ev), uv = dot(eu, ev), den = uu * vv - uv * uv; if (den.sign() == 0) return 0;
  const auto& S = T.surfaces[(size_t)H.surf]; const size_t nS = S.size();
  struct Piece { const TbEdge* e; TbStep st; bool first; };
  std::vector<char> hasEdge(nS, 0); std::vector<std::set<std::array<int, 3>>> mArcs(nS); std::vector<std::vector<Piece>> others(nS); int sM = 0; bool sMbad = false;
  for (const TbUse& u : H.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; const TbPair& pr = C.pair(e.si, e.sj); const bool first = H.surf == e.si; const bool onM = otherSurface(e, H.surf) == aux;
    if (onM) { if (sM && sM != u.side) sMbad = true; sM = u.side; }
    for (const TbStep& st : e.steps) { const size_t p = (size_t)(first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b]); hasEdge[p] = 1; if (onM) mArcs[p].insert({st.a, st.b, st.n0}); else others[p].push_back(Piece{&e, st, first}); } }
  if (sMbad) return 0;
  auto signAt = [&](const Piece& pc, int node) -> int {  // the side of the plane of a node of a piece of an edge: +1 / -1 proved, 2 not told
    const TbPair& pr = C.pair(pc.e->si, pc.e->sj); const SsiNode& nd = pr.I.pairs[(size_t)pc.st.a][(size_t)pc.st.b].nodes[(size_t)node]; const int base = pc.first ? 0 : 2;
    const int p = pc.first ? pr.pa[(size_t)pc.st.a] : pr.pb[(size_t)pc.st.b]; Z P[3];
    if (!boxInSpace(C.I(H.surf, p).f, zOf(nd.x[base]), zOf(nd.x[base + 1]), P)) return 2;
    Z f = thin(0.0); for (int c = 0; c < 3; ++c) f = f + zOf(n[c]) * (P[c] - zOf(o[c])); return sgn(f); };
  FaceLines L; bool haveLines = false; int side = 0;
  for (size_t p = 0; p < nS; ++p) {
    bool pos = false, neg = false; for (const H4& h : S[p].h) { if (h[3].sign() <= 0) return 0; const int sg = (dot(n, V3(h[0], h[1], h[2])) - dot(n, o) * h[3]).sign(); if (sg > 0) pos = true; if (sg < 0) neg = true; }
    int kind = pos && neg ? 2 : pos ? 1 : neg ? -1 : 0; if (kind == 0) continue;
    bool reached = hasEdge[p] != 0;
    if (!reached) { if (H.uses.empty()) reached = true; else { if (!haveLines) { L = faceLines(C, H); haveLines = true; }
        bool told = false;
        for (int k = 0; k < 4 && !told; ++k) { int c, e; lineOfSide(k, c, e); for (double r : {0.5, 0.25, 0.75}) { try { reached = lineStatus(C, H, L, (int)p, c, e, Iv{r, r}); told = true; break; } catch (const BoolError& er) { if (er.stage == "internal") throw; } } }
        if (!told) reached = true; } }
    if (!reached) continue;
    if (kind == 2) {
      bool fine = sM != 0 && !mArcs[p].empty();
      if (fine) {  // the patch of the plane covers what this patch can reach of the plane
        Q lo[3], hi[3]; bool f1 = true; for (const H4& c : S[p].h) { const V3 x = fromH(c); for (int k = 0; k < 3; ++k) { if (f1 || x[k] < lo[k]) lo[k] = x[k]; if (f1 || hi[k] < x[k]) hi[k] = x[k]; } f1 = false; }
        for (int m = 0; m < 8 && fine; ++m) { const V3 w = V3(m & 1 ? hi[0] : lo[0], m & 2 ? hi[1] : lo[1], m & 4 ? hi[2] : lo[2]) - o;
          const Q u = (dot(w, eu) * vv - dot(w, ev) * uv) / den, v = (dot(w, ev) * uu - dot(w, eu) * uv) / den; if (u.sign() < 0 || Q(1) < u || v.sign() < 0 || Q(1) < v) fine = false; } }
      const bool covered = fine;
      if (fine) {  // every arc of the curve of this patch and the plane is an arc of an edge of H
        const int si = std::min(H.surf, aux), sj = std::max(H.surf, aux); const TbPair& pr = C.pair(si, sj); const bool first = H.surf == si; bool onCurve = false;
        for (int a = 0; a < (int)pr.pa.size() && fine; ++a) for (int b = 0; b < (int)pr.pb.size() && fine; ++b) { if ((first ? pr.pa[(size_t)a] : pr.pb[(size_t)b]) != (int)p) continue; onCurve = true;
          const Arcs& A = C.A(si, sj, a, b); for (int nd = 0; nd < (int)A.nxt.size(); ++nd) if (A.nxt[(size_t)nd] >= 0 && !mArcs[p].count({a, b, nd})) fine = false; }
        if (!onCurve) fine = false; }
      const bool allArcs = fine;
      if (fine) for (const Piece& pc : others[p]) { const int s0 = signAt(pc, pc.st.n0), s1 = signAt(pc, pc.st.n1); if (s0 == -sM || s1 == -sM || (s0 != sM && s1 != sM)) { fine = false; break; } }
      if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: planeSide: surface %d patch %zu of %zu across the plane of %d: %zu arcs of edges in the plane, %zu other pieces, side %d, covered %d, all arcs %d: %s%c", H.surf, p, nS, aux, mArcs[p].size(), others[p].size(), sM, (int)covered, (int)allArcs, fine ? "told" : "not told", 10);
      if (!fine) return 0;
      kind = sM;
    }
    if (side != 0 && kind != side) return 0;
    side = kind;
  }
  if (sM != 0 && side != 0 && side != sM) return 0;
  return side;
}
// The same question (planeSide) where a patch lies across the plane and the above does not tell: the curve of the
// surface of H with the plane - a patch of it that covers all that the surface can reach - is traced, and cut where
// it meets the edges of H (crossPair, wide). No piece of it is inside H: then every part of H between its edges lies
// on one side, as its edges do - an edge of H does not cross the plane (a piece of the curve would be inside H next
// to the crossing), so one point of it proved to be on a side tells of all of it. The edges of H in the plane itself
// tell by their side. All edges on one side: that is the side of H.
inline int planeSideWide(const TbSolid& T, const TbFace& H, int aux, const SsiOptions& opt) {
  if (aux < 0 || T.surfaces[(size_t)aux].size() != 1 || H.uses.empty()) return 0;
  const BezierPatch& B = T.surfaces[(size_t)aux][0]; if (!(B.du == 1 && B.dv == 1 && B.h[0][3] == B.h[1][3] && B.h[0][3] == B.h[2][3] && B.h[0][3] == B.h[3][3]) || B.h[0][3].sign() <= 0) return 0;
  const V3 o = fromH(B.h[0]), eu = fromH(B.h[2]) - o, ev = fromH(B.h[1]) - o; if (!isZero(fromH(B.h[3]) - o - eu - ev)) return 0;
  const V3 n = cross(eu, ev); const Q uu = dot(eu, eu), vv = dot(ev, ev), uv = dot(eu, ev), den = uu * vv - uv * uv; if (den.sign() == 0) return 0;
  // the larger patch: the control points of the surface of H, put on the plane, lie in it (and the patch of aux does)
  Q lo[2] = {Q(0), Q(0)}, hi[2] = {Q(1), Q(1)};
  for (const BezierPatch& bp : T.surfaces[(size_t)H.surf]) for (const H4& h : bp.h) { if (h[3].sign() <= 0) return 0; const V3 w = fromH(h) - o;
    const Q c[2] = {(dot(w, eu) * vv - dot(w, ev) * uv) / den, (dot(w, ev) * uu - dot(w, eu) * uv) / den}; for (int k = 0; k < 2; ++k) { if (c[k] < lo[k]) lo[k] = c[k]; if (hi[k] < c[k]) hi[k] = c[k]; } }
  CrossWide wide; const Q eighth(BigInt(1), BigInt(8));
  for (int k = 0; k < 2; ++k) { const Q m = (hi[k] - lo[k]) * eighth; lo[k] = lo[k] - m; hi[k] = hi[k] + m; }
  wide.u0 = lo[0]; wide.ulen = hi[0] - lo[0]; wide.v0 = lo[1]; wide.vlen = hi[1] - lo[1];
  { const V3 o2 = o + eu * lo[0] + ev * lo[1], eu2 = eu * wide.ulen, ev2 = ev * wide.vlen; auto H1 = [](const V3& x) { return H4{x[0], x[1], x[2], Q(1)}; };
    wide.patch = B; wide.patch.h[0] = H1(o2); wide.patch.h[2] = H1(o2 + eu2); wide.patch.h[1] = H1(o2 + ev2); wide.patch.h[3] = H1(o2 + eu2 + ev2); }
  TbSolid W = T; std::vector<char> reach; { Ctx C0(T); reach = reachedPatches(C0, H); }
  try { crossPair(W, H.surf, H, aux, {}, opt, &wide, &reach, nullptr); }
  catch (const BoolError& e) { if (e.stage == "internal" && !crossRetraced(e)) throw; if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: planeSideWide: surface %d, plane %d: %s%c", H.surf, aux, e.what(), 10); return 0; }
  catch (const std::runtime_error& e) { if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: planeSideWide: surface %d, plane %d: %s%c", H.surf, aux, e.what(), 10); return 0; }
  if (wide.cuts) { if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: planeSideWide: surface %d, plane %d: a piece of the curve is inside the face%c", H.surf, aux, 10); return 0; }
  Ctx C(T); int side = 0;
  for (const TbUse& u : H.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; int sg = 0;
    if (otherSurface(e, H.surf) == aux) sg = u.side;
    else { const TbPair& pr = C.pair(e.si, e.sj); const bool first = H.surf == e.si; const int base = first ? 0 : 2;
      for (const TbStep& st : e.steps) for (int nd : {st.n0, st.n1}) { const SsiNode& x = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)nd]; const int p = first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b]; Z P[3];
        if (!boxInSpace(C.I(H.surf, p).f, zOf(x.x[base]), zOf(x.x[base + 1]), P)) continue;
        Z f = thin(0.0); for (int c = 0; c < 3; ++c) f = f + zOf(n[c]) * (P[c] - zOf(o[c])); const int one = sgn(f); if (one == 2 || one == 0) continue;
        if (sg && sg != one) return 0; sg = one; } }
    if (!sg || (side && side != sg)) { if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: planeSideWide: surface %d, plane %d: an edge on the side %d, the others on %d%c", H.surf, aux, sg, side, 10); return 0; }
    side = sg; }
  return side;
}
// ---- a face covered by boxes (2026-12-16; docs/DESIGN.md, "面を覆う箱")
// Rectangles of the patches of its surface - closed, with their boxes in space (boxInSpace: intervals rounded
// outwards, the piece of the patch lies in the box) - whose union holds every point of the face H, its edges included.
//  - Every arc of every edge of H is enclosed: by the tubes in which it was followed (SsiOptions::tubesOut - the pair
//    of patches is traced once more for them; the piece of a tube on H's own patch is a rectangle (u, v)), or, for an
//    arc of two flat patches - a straight line between its two ends -, by boxes round the pieces of that line (in
//    (u, v) where the patch is a parallelogram, in space otherwise).
//  - A rectangle of a patch that meets none of the enclosures of the arcs on that patch ("free") holds no point of an
//    edge of H: connected, it lies inside H as a whole or outside H as a whole. (A point of an edge inside a patch
//    lies on an arc of that patch. A point of an edge on a side of a patch is a point where an arc of that patch
//    ends - the curve crosses the side there, nurbs_ssi.hpp -; the other things an edge can do at a side are refused
//    by faceLines, and a vertex or a turning point whose box reaches a side of its patch ends the cover: `ok` false.)
//    Free rectangles of one patch with a common piece of a side are one such set.
//  - Where such a set reaches a side of the patch, lineStatus at the middle of the piece of the side - no point of an
//    edge: the question tbCheck asks of every border - tells which. A set proved outside is left out; everything else
//    is kept: the rectangles that are not free, the free ones inside, and those of which nothing is told.
// So a point of H lies in a rectangle that is kept: a point of an edge in one that is not free; a point of the inside
// in one that is not free or in a free one that is, with its set, inside H - and that set is not proved outside.
// The rectangles that are not free are quartered, level by level, until there are more than `cap` of them.
// ok = false: no cover is made (a weight that is not positive, a face whose sides are not told, an arc that is not
// enclosed); nothing is claimed.
// (A rectangle that is not free is quartered once more where it comes near a rectangle of another face's cover -
//  coversApart -, and what is free of its quarters is told inside or outside by the free rectangles it is joined to:
//  for that the cover keeps the enclosures and all its free rectangles, those left out too.)
struct CoverCell { int p = 0; double u0 = 0, u1 = 1, v0 = 0, v1 = 1; Z X[3]; };
struct CoverEnc { bool space = false; double u0 = 0, u1 = 0, v0 = 0, v1 = 0; Z X[3]; };
struct CoverLeaf { CoverCell c; bool free = false; int status = -1; std::vector<int> near; };  // status: 1 inside the face, 0 outside, -1 not told; near: the enclosures it meets
struct FaceCover { bool ok = false; const TbFace* H = nullptr; FaceLines L; std::vector<std::vector<CoverEnc>> enc; std::vector<CoverLeaf> open, done; Z hull[3]; int lines = 6; bool askLines = false; bool hopeful = false; long long skipped = 0; int* pool = nullptr; bool quickLines = false; };  // (hopeful: a free rectangle of which nothing is told is left out and counted in `skipped` - a first look that proves nothing where it counted one, tbSolidsApart; pool: lines that all the covers of one question may still ask together; quickLines: a line is asked only the quick way - the points on it by the side of the patch alone, lineAcrossIn - and tells nothing where that way does not: the other way intersects whole patches, a second for one line)
//  // (lines: how many lines across a patch may still be asked - coverByLine; askLines: a free quarter of which nothing is told is asked by such a line where two covers are held together - cellsApart, cellOffBox: set by tbSolidsApart only)
// (for the measurements: the two rectangles at which cellsApart last gave up at its deepest level - surface, patch, the middle of each)
struct CoverDeepest { bool have = false; int s[2] = {0, 0}, p[2] = {0, 0}; double u[2] = {0, 0}, v[2] = {0, 0}, size[2] = {0, 0}; int status[2] = {0, 0}; bool free[2] = {false, false}; };
inline CoverDeepest& tbCoverDeepest() { static CoverDeepest d; return d; }
inline bool zBoxApart(const Z a[3], const Z b[3]) { for (int k = 0; k < 3; ++k) if (a[k].hi < b[k].lo || b[k].hi < a[k].lo) return true; return false; }
inline double zBoxSize(const Z a[3]) { double s = 0; for (int k = 0; k < 3; ++k) s = std::max(s, a[k].hi - a[k].lo); return s; }
// (a flat patch whose map (u, v) -> point is affine: a parallelogram with equal weights)
inline bool affinePatch(const BezierPatch& B) {
  if (!(B.du == 1 && B.dv == 1 && B.h[0][3] == B.h[1][3] && B.h[0][3] == B.h[2][3] && B.h[0][3] == B.h[3][3]) || B.h[0][3].sign() <= 0) return false;
  const V3 o = fromH(B.h[0]); return isZero(fromH(B.h[3]) - o - (fromH(B.h[2]) - o) - (fromH(B.h[1]) - o));
}
// The tubes of one pair of patches of two surfaces of the solid, traced again as it stands (with the vertices on its curve).
struct PairTubes { bool ok = false; PatchIntersection now; Arcs A; std::vector<SsiArcTubes> tubes; };
typedef std::map<std::array<int, 4>, PairTubes> TubeCache;
inline const PairTubes& pairTubes(Ctx& C, TubeCache& cache, int si, int sj, int a, int b, const SsiOptions& opt) {
  const std::array<int, 4> key{si, sj, a, b}; const auto it = cache.find(key); if (it != cache.end()) return it->second;
  PairTubes pt; const TbPair& pr = C.pair(si, sj);
  try { TbTick tick("check.cross.cover.tubes"); std::vector<SsiNode> ex; const auto xt = pr.extras.find({a, b}); if (xt != pr.extras.end()) ex = xt->second;
    // (with the numbers of the searches as they were when the pair was made - those of the front that is kept: then
    //  the two patches are not searched again, only followed; and a search with another budget may choose the
    //  turning points of another function - nurbs_ssi.hpp, step 2 -, which retrace takes for a contradiction)
    SsiOptions o = opt; { const auto kept = pr.fronts.find({a, b}); const std::shared_ptr<const SsiFront> fr = kept != pr.fronts.end() ? kept->second : pr.I.pairs[(size_t)a][(size_t)b].front;
      if (fr) { o.turnCoord = fr->turnCoord; o.maxBoxes = fr->maxBoxes; o.maxTubes = fr->maxTubes; o.minWidth = fr->minWidth; o.minStep = fr->minStep; } }
    o.tubesOut = &pt.tubes; pt.now = retrace(C.T, si, sj, pr, a, b, ex, o); pt.A = arcsOf(pt.now); pt.ok = true; }
  catch (const std::runtime_error& er) { if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: cover: surfaces %d %d, patches %d %d: no tubes: %s%c", si, sj, a, b, er.what(), 10); pt.ok = false; }
  return cache.emplace(key, std::move(pt)).first->second;
}
// (which of the enclosures `from` of its patch a rectangle meets; none: free. false: its box in space is not had)
inline bool coverClassify(Ctx& C, const FaceCover& cov, CoverLeaf& lf, const std::vector<int>& from) {
  const CoverCell& c = lf.c; const std::vector<CoverEnc>& E = cov.enc[(size_t)c.p]; bool boxed = false; lf.near.clear();
  for (int k : from) { const CoverEnc& x = E[(size_t)k];
    if (!x.space) { if (!(x.u1 < c.u0 || c.u1 < x.u0 || x.v1 < c.v0 || c.v1 < x.v0)) lf.near.push_back(k); continue; }
    if (!boxed) { if (!boxInSpace(C.I(cov.H->surf, c.p).f, Z{c.u0, c.u1}, Z{c.v0, c.v1}, lf.c.X)) return false; boxed = true; }
    if (!zBoxApart(lf.c.X, x.X)) lf.near.push_back(k); }
  lf.free = lf.near.empty(); return true;
}
// (a free rectangle on a side of its patch: inside the face or outside, by the middle of its piece of that side)
inline void coverBySide(Ctx& C, FaceCover& cov, CoverLeaf& lf) {
  const CoverCell& c = lf.c;
  const struct { bool on; int c, e; double r; } sides[4] = {{c.u0 == 0.0, 0, 0, 0.5 * (c.v0 + c.v1)}, {c.u1 == 1.0, 0, 1, 0.5 * (c.v0 + c.v1)}, {c.v0 == 0.0, 1, 0, 0.5 * (c.u0 + c.u1)}, {c.v1 == 1.0, 1, 1, 0.5 * (c.u0 + c.u1)}};
  for (const auto& sd : sides) { if (!sd.on || lf.status >= 0) continue;
    try { lf.status = lineStatus(C, *cov.H, cov.L, c.p, sd.c, sd.e, Iv{sd.r, sd.r}) ? 1 : 0; } catch (const BoolError& er) { if (er.stage == "internal") throw; } catch (const std::runtime_error&) {} }
}
// (two rectangles of one patch with a common piece of a side - more than a point)
inline bool coverJoined(const CoverCell& a, const CoverCell& b) {
  if (a.p != b.p) return false;
  const double ul = std::max(a.u0, b.u0), uh = std::min(a.u1, b.u1), vl = std::max(a.v0, b.v0), vh = std::min(a.v1, b.v1);
  return (ul == uh && vl < vh) || (vl == vh && ul < uh);
}
inline FaceCover faceCover(Ctx& C, const TbFace& H, int cap, TubeCache& cache, const SsiOptions& opt) {
  FaceCover out; const TbSolid& T = C.T; const int s = H.surf; const size_t nS = T.surfaces[(size_t)s].size();
  for (const BezierPatch& bp : T.surfaces[(size_t)s]) for (const H4& h : bp.h) if (h[3].sign() <= 0) return out;
  out.H = &H; out.enc.assign(nS, std::vector<CoverEnc>()); std::vector<std::vector<CoverEnc>>& enc = out.enc; typedef CoverEnc Enc; typedef CoverLeaf Leaf; std::vector<Leaf> &open = out.open, &done = out.done;
  auto finish = [&]() { for (int k = 0; k < 3; ++k) out.hull[k] = Z{std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
    for (const std::vector<Leaf>* v : {&out.open, &out.done}) for (const Leaf& lf : *v) if (!lf.free || lf.status != 0) for (int k = 0; k < 3; ++k) { out.hull[k].lo = std::min(out.hull[k].lo, lf.c.X[k].lo); out.hull[k].hi = std::max(out.hull[k].hi, lf.c.X[k].hi); }
    out.ok = true; };
  if (H.uses.empty()) {  // (a face without an edge: its whole surface)
    for (size_t p = 0; p < nS; ++p) { Leaf lf; lf.c.p = (int)p; lf.free = true; lf.status = 1; if (!boxInSpace(C.I(s, (int)p).f, Z{0.0, 1.0}, Z{0.0, 1.0}, lf.c.X)) return FaceCover(); done.push_back(lf); }
    finish(); return out; }
  FaceLines& L = out.L;
  try { L = faceLines(C, H); } catch (const BoolError& er) { if (er.stage == "internal") throw; return FaceCover(); }
  // ---- the enclosures of the arcs, per patch of the face's surface
  for (const TbUse& u : H.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; const TbPair& pr = C.pair(e.si, e.sj); const bool first = s == e.si; const int base = first ? 0 : 2;
    for (const TbStep& st : e.steps) {
      const int pOwn = first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b], pOth = first ? pr.pb[(size_t)st.b] : pr.pa[(size_t)st.a];
      const PatchIntersection& PI = pr.I.pairs[(size_t)st.a][(size_t)st.b];
      for (int n : {st.n0, st.n1}) { const SsiNode& nd = PI.nodes[(size_t)n]; if (nd.kind == 0) continue;  // (a vertex or a turning point in a side of its patch: not here)
        if (!(nd.x[base].lo > 0 && nd.x[base].hi < 1 && nd.x[base + 1].lo > 0 && nd.x[base + 1].hi < 1)) return FaceCover(); }
      const BezierPatch& own = T.surfaces[(size_t)s][(size_t)pOwn]; const BezierPatch& oth = T.surfaces[(size_t)otherSurface(e, s)][(size_t)pOth];
      if (flatPatch(own).flat && flatPatch(oth).flat) {
        // (two planes: the arc is the straight line between its two ends, each end in its box - in (u, v) when the
        //  patch is a parallelogram, in space otherwise; cut in 8 pieces, each in the box of its two ends)
        const SsiNode &n0 = PI.nodes[(size_t)st.n0], &n1 = PI.nodes[(size_t)st.n1]; const bool aff = affinePatch(own); Z A[3], B[3];
        if (aff) { A[0] = zOf(n0.x[base]); A[1] = zOf(n0.x[base + 1]); B[0] = zOf(n1.x[base]); B[1] = zOf(n1.x[base + 1]); A[2] = B[2] = thin(0.0); }
        else if (!boxInSpace(C.I(s, pOwn).f, zOf(n0.x[base]), zOf(n0.x[base + 1]), A) || !boxInSpace(C.I(s, pOwn).f, zOf(n1.x[base]), zOf(n1.x[base + 1]), B)) return FaceCover();
        for (int k = 0; k < 8; ++k) { const Z t{k / 8.0, (k + 1) / 8.0}; Enc x; x.space = !aff; for (int c = 0; c < 3; ++c) { x.X[c] = A[c] + t * (B[c] - A[c]); if (!fin(x.X[c])) return FaceCover(); }
          if (aff) { x.u0 = x.X[0].lo; x.u1 = x.X[0].hi; x.v0 = x.X[1].lo; x.v1 = x.X[1].hi; }
          enc[(size_t)pOwn].push_back(x); }
        continue; }
      const PairTubes& pt = pairTubes(C, cache, e.si, e.sj, st.a, st.b, opt); if (!pt.ok) return FaceCover();
      std::vector<TbStep> r; try { r = remap(pt.A, pt.now, st); } catch (const std::runtime_error&) { return FaceCover(); }
      for (const TbStep& x : r) { bool any = false;
        for (const SsiArcTubes& tb : pt.tubes) { if (!((tb.from == x.n0 && tb.to == x.n1) || (tb.from == x.n1 && tb.to == x.n0))) continue; any = true;
          for (const auto& bx : tb.boxes) { Enc y; y.u0 = bx[(size_t)base].lo; y.u1 = bx[(size_t)base].hi; y.v0 = bx[(size_t)base + 1].lo; y.v1 = bx[(size_t)base + 1].hi; enc[(size_t)pOwn].push_back(y); } }
        if (!any) return FaceCover(); }
    } }
  // ---- per patch: the rectangles, quartered where they are not free
  auto classify = [&](Leaf& lf, const std::vector<int>& from) -> bool { return coverClassify(C, out, lf, from); };
  for (size_t p = 0; p < nS; ++p) { Leaf lf; lf.c.p = (int)p; std::vector<int> all(enc[p].size()); for (size_t k = 0; k < all.size(); ++k) all[k] = (int)k;
    if (!classify(lf, all)) return FaceCover(); (lf.free ? done : open).push_back(std::move(lf)); }
  for (int level = 0; level < 20 && !open.empty() && (int)open.size() <= cap; ++level) {
    std::vector<Leaf> next;
    for (const Leaf& lf : open) { const CoverCell& c = lf.c; const double um = 0.5 * (c.u0 + c.u1), vm = 0.5 * (c.v0 + c.v1);
      for (int k = 0; k < 4; ++k) { Leaf q; q.c = c; if (k & 1) q.c.u0 = um; else q.c.u1 = um; if (k & 2) q.c.v0 = vm; else q.c.v1 = vm;
        if (!classify(q, lf.near)) return FaceCover(); (q.free ? done : next).push_back(std::move(q)); } }
    open.swap(next); }
  // ---- the free rectangles on a side of their patch: inside H or outside, by that side; then those joined to them
  for (Leaf& lf : done) coverBySide(C, out, lf);
  { std::vector<size_t> front; for (size_t k = 0; k < done.size(); ++k) if (done[k].status >= 0) front.push_back(k);
    while (!front.empty()) { const size_t k = front.back(); front.pop_back();
      for (size_t m = 0; m < done.size(); ++m) if (done[m].status < 0 && coverJoined(done[k].c, done[m].c)) { done[m].status = done[k].status; front.push_back(m); } } }
  for (Leaf& lf : open) if (!boxInSpace(C.I(s, lf.c.p).f, Z{lf.c.u0, lf.c.u1}, Z{lf.c.v0, lf.c.v1}, lf.c.X)) return FaceCover();
  for (Leaf& lf : done) if (lf.status != 0 && !boxInSpace(C.I(s, lf.c.p).f, Z{lf.c.u0, lf.c.u1}, Z{lf.c.v0, lf.c.v1}, lf.c.X)) return FaceCover();
  finish(); return out;
}
inline void coverByLine(Ctx& C, FaceCover& cov, CoverLeaf& lf);
// Two rectangles of the covers of two faces, their boxes not apart: the larger is quartered. Of a rectangle that is
// not free, the quarters are asked again which enclosures they meet; a quarter that is free is inside the face or
// outside as the free rectangles of the cover that it is joined to (or its side of the patch, or a free quarter next
// to it) - one proved outside holds no point of the face and is left out. A free rectangle is quartered as it is.
// true: the parts of the two faces in the two rectangles have no common point. false: not told.
// (2026-12-21: the two faces may be faces of two solids - CA the solid of A's face, CB that of B's; tb_boolean.hpp, tbSolidsApart)
inline bool cellsApart(Ctx& CA, FaceCover& A, const CoverLeaf& a, Ctx& CB, FaceCover& B, const CoverLeaf& b, int depth, int& budget) {
  if (zBoxApart(a.c.X, b.c.X)) return true;
  if (depth <= 0) { { CoverDeepest& d = tbCoverDeepest(); d.have = true; const CoverLeaf* l[2] = {&a, &b}; const FaceCover* m[2] = {&A, &B}; for (int k = 0; k < 2; ++k) { d.s[k] = m[k]->H->surf; d.p[k] = l[k]->c.p; d.u[k] = 0.5 * (l[k]->c.u0 + l[k]->c.u1); d.v[k] = 0.5 * (l[k]->c.v0 + l[k]->c.v1); d.size[k] = zBoxSize(l[k]->c.X); d.status[k] = l[k]->status; d.free[k] = l[k]->free; } }
    if (std::getenv("GEONEL_TBDBG2")) std::fprintf(stderr, "dbg: cover: deepest: patch %d [%.9g %.9g]x[%.9g %.9g] free %d status %d near %zu box x %.9g %.9g y %.9g %.9g z %.9g %.9g | patch %d [%.9g %.9g]x[%.9g %.9g] free %d status %d near %zu box x %.9g %.9g y %.9g %.9g z %.9g %.9g%c", a.c.p, a.c.u0, a.c.u1, a.c.v0, a.c.v1, (int)a.free, a.status, a.near.size(), a.c.X[0].lo, a.c.X[0].hi, a.c.X[1].lo, a.c.X[1].hi, a.c.X[2].lo, a.c.X[2].hi, b.c.p, b.c.u0, b.c.u1, b.c.v0, b.c.v1, (int)b.free, b.status, b.near.size(), b.c.X[0].lo, b.c.X[0].hi, b.c.X[1].lo, b.c.X[1].hi, b.c.X[2].lo, b.c.X[2].hi, 10); return false; }
  const bool splitA = !(zBoxSize(a.c.X) < zBoxSize(b.c.X)); FaceCover& M = splitA ? A : B; Ctx& C = splitA ? CA : CB; const CoverLeaf& big = splitA ? a : b;
  const double um = 0.5 * (big.c.u0 + big.c.u1), vm = 0.5 * (big.c.v0 + big.c.v1); CoverLeaf q[4];
  for (int k = 0; k < 4; ++k) { q[k].c = big.c; if (k & 1) q[k].c.u0 = um; else q[k].c.u1 = um; if (k & 2) q[k].c.v0 = vm; else q[k].c.v1 = vm;
    if (big.free) { q[k].free = true; q[k].status = big.status; }
    else { if (!coverClassify(C, M, q[k], big.near)) return false;
      if (q[k].free) { coverBySide(C, M, q[k]); if (q[k].status < 0) for (const CoverLeaf& d : M.done) if (d.status >= 0 && coverJoined(d.c, q[k].c)) { q[k].status = d.status; break; } } } }
  if (!big.free) for (int pass = 0; pass < 3; ++pass) for (int k = 0; k < 4; ++k) for (int m = 0; m < 4; ++m) if (q[k].free && q[m].free && q[k].status < 0 && q[m].status >= 0 && coverJoined(q[k].c, q[m].c)) q[k].status = q[m].status;
  if (!big.free && M.askLines) for (int k = 0; k < 4; ++k) if (q[k].free && q[k].status < 0 && M.lines > 0) { coverByLine(C, M, q[k]); if (q[k].status >= 0) for (int pass = 0; pass < 3; ++pass) for (int x = 0; x < 4; ++x) for (int m = 0; m < 4; ++m) if (q[x].free && q[m].free && q[x].status < 0 && q[m].status >= 0 && coverJoined(q[x].c, q[m].c)) q[x].status = q[m].status; }
  for (int k = 0; k < 4; ++k) { if (q[k].free && q[k].status == 0) continue;
    if (q[k].free && q[k].status < 0 && M.hopeful) { ++M.skipped; continue; }
    if (--budget < 0 || !boxInSpace(C.I(M.H->surf, q[k].c.p).f, Z{q[k].c.u0, q[k].c.u1}, Z{q[k].c.v0, q[k].c.v1}, q[k].c.X)) return false;
    if (!(splitA ? cellsApart(CA, A, q[k], CB, B, b, depth - 1, budget) : cellsApart(CA, A, a, CB, B, q[k], depth - 1, budget))) return false; }
  return true;
}
// (the faces of the two covers have no common point: every rectangle of the one apart from every rectangle of the other)
// (budget: the boxes that may still be made, counted down - one number for all the pairs of faces of one question
//  where the caller holds it. A cover with askLines: a free rectangle of which nothing is told is asked by a line
//  across its patch when it is first met. A cover with `hopeful`: such a rectangle is left out and counted.)
inline bool coversApartIn(Ctx& C, Ctx& CB, FaceCover& A, FaceCover& B, int& budget) {
  if (!A.ok || !B.ok) return false;
  if (zBoxApart(A.hull, B.hull)) return true;
  for (std::vector<CoverLeaf>* va : {&A.open, &A.done}) for (size_t ia = 0; ia < va->size(); ++ia) { { const CoverLeaf& a0 = (*va)[ia]; if ((a0.free && a0.status == 0) || zBoxApart(a0.c.X, B.hull)) continue; }
    if (A.askLines && (*va)[ia].free && (*va)[ia].status < 0) coverByLine(C, A, (*va)[ia]);
    const CoverLeaf& a = (*va)[ia]; if (a.free && a.status == 0) continue;
    if (a.free && a.status < 0 && A.hopeful) { ++A.skipped; continue; }
    for (std::vector<CoverLeaf>* vb : {&B.open, &B.done}) for (size_t ib = 0; ib < vb->size(); ++ib) { { const CoverLeaf& b0 = (*vb)[ib]; if ((b0.free && b0.status == 0) || zBoxApart(a.c.X, b0.c.X)) continue; }
      if (B.askLines && (*vb)[ib].free && (*vb)[ib].status < 0) coverByLine(CB, B, (*vb)[ib]);
      const CoverLeaf& b = (*vb)[ib]; if (b.free && b.status == 0) continue;
      if (b.free && b.status < 0 && B.hopeful) { ++B.skipped; continue; }
      if (!cellsApart(C, A, a, CB, B, b, 16, budget)) {
        if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: cover: surfaces %d %d not apart (budget left %d): patch %d [%g %g]x[%g %g] free %d status %d box x %.6g %.6g y %.6g %.6g z %.6g %.6g | patch %d [%g %g]x[%g %g] free %d status %d box x %.6g %.6g y %.6g %.6g z %.6g %.6g%c", A.H->surf, B.H->surf, budget, a.c.p, a.c.u0, a.c.u1, a.c.v0, a.c.v1, (int)a.free, a.status, a.c.X[0].lo, a.c.X[0].hi, a.c.X[1].lo, a.c.X[1].hi, a.c.X[2].lo, a.c.X[2].hi, b.c.p, b.c.u0, b.c.u1, b.c.v0, b.c.v1, (int)b.free, b.status, b.c.X[0].lo, b.c.X[0].hi, b.c.X[1].lo, b.c.X[1].hi, b.c.X[2].lo, b.c.X[2].hi, 10);
        return false; } } }
  return true;
}
inline bool coversApart(Ctx& C, Ctx& CB, FaceCover& A, FaceCover& B, int budget = 3000) { return coversApartIn(C, CB, A, B, budget); }
inline bool coversApart(Ctx& C, FaceCover& A, FaceCover& B) { return coversApart(C, C, A, B); }
// (2026-12-21) A box in space and the part of a face in a rectangle of its cover have no common point: the rectangle is
// quartered as cellsApart quarters it (a quarter proved outside the face is left out), until the box of every quarter
// that is kept is apart from the box. true: proved. false: not told. boxOffCover: the whole face.
inline bool cellOffBox(Ctx& C, FaceCover& M, const CoverLeaf& big, const Z X[3], int depth, int& budget) {
  if (zBoxApart(big.c.X, X)) return true;
  if (depth <= 0) return false;
  const double um = 0.5 * (big.c.u0 + big.c.u1), vm = 0.5 * (big.c.v0 + big.c.v1); CoverLeaf q[4];
  for (int k = 0; k < 4; ++k) { q[k].c = big.c; if (k & 1) q[k].c.u0 = um; else q[k].c.u1 = um; if (k & 2) q[k].c.v0 = vm; else q[k].c.v1 = vm;
    if (big.free) { q[k].free = true; q[k].status = big.status; }
    else { if (!coverClassify(C, M, q[k], big.near)) return false;
      if (q[k].free) { coverBySide(C, M, q[k]); if (q[k].status < 0) for (const CoverLeaf& d : M.done) if (d.status >= 0 && coverJoined(d.c, q[k].c)) { q[k].status = d.status; break; } } } }
  if (!big.free) for (int pass = 0; pass < 3; ++pass) for (int k = 0; k < 4; ++k) for (int m = 0; m < 4; ++m) if (q[k].free && q[m].free && q[k].status < 0 && q[m].status >= 0 && coverJoined(q[k].c, q[m].c)) q[k].status = q[m].status;
  if (!big.free && M.askLines) for (int k = 0; k < 4; ++k) if (q[k].free && q[k].status < 0 && M.lines > 0) { coverByLine(C, M, q[k]); if (q[k].status >= 0) for (int pass = 0; pass < 3; ++pass) for (int x = 0; x < 4; ++x) for (int m = 0; m < 4; ++m) if (q[x].free && q[m].free && q[x].status < 0 && q[m].status >= 0 && coverJoined(q[x].c, q[m].c)) q[x].status = q[m].status; }
  for (int k = 0; k < 4; ++k) { if (q[k].free && q[k].status == 0) continue;
    if (--budget < 0 || !boxInSpace(C.I(M.H->surf, q[k].c.p).f, Z{q[k].c.u0, q[k].c.u1}, Z{q[k].c.v0, q[k].c.v1}, q[k].c.X)) return false;
    if (!cellOffBox(C, M, q[k], X, depth - 1, budget)) return false; }
  return true;
}
inline bool boxOffCover(Ctx& C, FaceCover& M, const Z X[3], int budget = 3000) {
  if (!M.ok) return false;
  if (zBoxApart(M.hull, X)) return true;
  for (const std::vector<CoverLeaf>* v : {&M.open, &M.done}) for (const CoverLeaf& lf : *v) { if (lf.free && lf.status == 0) continue; if (!cellOffBox(C, M, lf, X, 30, budget)) return false; }
  return true;
}
// A free rectangle of which nothing is told by a side of its patch (the edges of the face run round it: the bottom of
// a box in its large patch): inside the face or outside, by the line u = the middle of the rectangle across its
// patch - the points where the edges of the face cross that line, in order, each with the side on which the face goes
// on, and whether the line starts in the face (lineAcross and lineStatus, as tbCheck asks them of two faces of one
// surface). The middle of the rectangle is no point of an edge and lies apart from every crossing: it is inside if
// the last crossing before it says so (or, with none before it, if the line starts inside). Then the whole rectangle
// is, and every free rectangle joined to it. Where the line does not tell, nothing is told.
inline void coverByLine(Ctx& C, FaceCover& cov, CoverLeaf& lf) {
  if (!lf.free || lf.status >= 0 || cov.H->uses.empty() || cov.lines <= 0) return;
  if (cov.pool) { if (*cov.pool <= 0) return; --*cov.pool; }
  --cov.lines;
  const CoverCell& c = lf.c; const double um = 0.5 * (c.u0 + c.u1), vm = 0.5 * (c.v0 + c.v1);
  const bool dbg = std::getenv("GEONEL_TBDBG2") != nullptr;
  try { std::vector<LineNode> v; std::string why; if (cov.quickLines && !tbShortcuts()) return;
    if (!(cov.quickLines ? lineAcrossIn(C, *cov.H, c.p, um, v, why, true, 0) : lineAcross(C, *cov.H, c.p, um, v, why, 0))) { if (dbg) std::fprintf(stderr, "dbg: coverByLine: surface %d patch %d u = %.9g: the line does not tell: %s%c", cov.H->surf, c.p, um, why.c_str(), 10); return; }
    const bool base = lineStatus(C, *cov.H, cov.L, c.p, 1, 0, Iv{um, um});
    int below = -1; for (size_t k = 0; k < v.size(); ++k) { if (v[k].r.hi < vm) below = (int)k; else if (!(vm < v[k].r.lo)) { if (dbg) std::fprintf(stderr, "dbg: coverByLine: surface %d patch %d u = %.9g: a crossing at the middle %.9g of the rectangle%c", cov.H->surf, c.p, um, vm, 10); return; } }
    lf.status = (below >= 0 ? v[(size_t)below].up : base) ? 1 : 0; }
  catch (const BoolError& er) { if (er.stage == "internal") throw; if (dbg) std::fprintf(stderr, "dbg: coverByLine: surface %d patch %d u = %.9g: %s%c", cov.H->surf, c.p, um, er.what(), 10); return; } catch (const std::runtime_error& er) { if (dbg) std::fprintf(stderr, "dbg: coverByLine: surface %d patch %d u = %.9g: %s%c", cov.H->surf, c.p, um, er.what(), 10); return; }
  for (bool more = true; more;) { more = false;
    for (std::vector<CoverLeaf>* va : {&cov.open, &cov.done}) for (CoverLeaf& a : *va) { if (!a.free || a.status >= 0) continue; int st = -1;
      for (const std::vector<CoverLeaf>* vb : {&cov.open, &cov.done}) for (const CoverLeaf& b : *vb) if (st < 0 && b.free && b.status >= 0 && coverJoined(a.c, b.c)) st = b.status;
      if (st >= 0) { a.status = st; more = true; } } }
}
// A point at which the face of the cover A passes through the face of the cover B, proved. For a rectangle a of A and
// a rectangle b of B that are free and inside their faces (status 1: every point of the rectangle but points of its
// rim is a point of the inside of the face - no edge runs there), Newton's steps from the middles of the two (plain
// numbers: a guess), then, with the coordinate k along which the curve of the two surfaces runs fastest held at its
// value, Krawczyk's test for the other three in a small box Y round the guess: true - the two patches have exactly one
// common point with that value of coordinate k in Y, and the three columns of the Jacobian of S(u, v) - P(s, t) for
// the other coordinates are independent there. With the box strictly inside a x b: that point is a point of the
// inside of both faces, and there the tangent planes of the two surfaces differ (were they one plane, the four columns
// S_u, S_v, P_s, P_t would span two dimensions only) - through the point runs a line of the one face that goes from
// one side of the other face to the other side. The shell crosses itself: no solid. (The weights are positive: a
// cover is made of such patches only, so a zero of the homogeneous equations is a common point.)
// false: nothing is told. `tries`: pairs of rectangles tried.
inline bool coverWitness(Ctx& C, FaceCover& A, FaceCover& B, int tries) {
  if (!A.ok || !B.ok || zBoxApart(A.hull, B.hull)) return false; const int sA = A.H->surf, sB = B.H->surf;
  for (int side = 0; side < 2; ++side) { FaceCover& M = side ? B : A; const FaceCover& O = side ? A : B;
    for (std::vector<CoverLeaf>* v : {&M.done, &M.open}) for (size_t i = 0; i < v->size(); ++i) { CoverLeaf& lf = (*v)[i]; if (lf.free && lf.status < 0 && M.lines > 0 && !zBoxApart(lf.c.X, O.hull)) coverByLine(C, M, lf); } }
  for (const std::vector<CoverLeaf>* va : {&A.done, &A.open}) for (const CoverLeaf& a : *va) { if (!a.free || a.status != 1 || zBoxApart(a.c.X, B.hull)) continue;
    for (const std::vector<CoverLeaf>* vb : {&B.done, &B.open}) for (const CoverLeaf& b : *vb) { if (!b.free || b.status != 1 || zBoxApart(a.c.X, b.c.X)) continue;
      if (--tries < 0) return false;
      const IPatch& P = C.I(sA, a.c.p); const IPatch& Q_ = C.I(sB, b.c.p);
      const double lo[4] = {a.c.u0, a.c.v0, b.c.u0, b.c.v0}, hi[4] = {a.c.u1, a.c.v1, b.c.u1, b.c.v1}; double x[4]; for (int i = 0; i < 4; ++i) x[i] = 0.5 * (lo[i] + hi[i]);
      bool conv = false;
      for (int it = 0; it < 30 && !conv; ++it) {
        Z X[4]; for (int i = 0; i < 4; ++i) X[i] = thin(x[i]); const FJ r = evalF(P, Q_, X, 1); double f[3], J[3][4], M[3][3]; bool finite = true;
        for (int i = 0; i < 3; ++i) { f[i] = mid(r.F[i]); if (!fin(r.F[i])) finite = false; for (int c = 0; c < 4; ++c) { J[i][c] = mid(r.J[i][c]); if (!fin(r.J[i][c])) finite = false; } }
        if (!finite) break;
        // (the shortest step: dx = - J^T (J J^T)^-1 f)
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { M[i][j] = 0; for (int c = 0; c < 4; ++c) M[i][j] += J[i][c] * J[j][c]; }
        const double det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
        if (!(std::fabs(det) > 0) || !std::isfinite(det)) break;
        double y[3]; for (int j = 0; j < 3; ++j) { double N[3][3]; for (int i = 0; i < 3; ++i) for (int c = 0; c < 3; ++c) N[i][c] = c == j ? f[i] : M[i][c];
          y[j] = (N[0][0] * (N[1][1] * N[2][2] - N[1][2] * N[2][1]) - N[0][1] * (N[1][0] * N[2][2] - N[1][2] * N[2][0]) + N[0][2] * (N[1][0] * N[2][1] - N[1][1] * N[2][0])) / det; }
        double step = 0; bool left = false;
        for (int c = 0; c < 4; ++c) { double dx = 0; for (int i = 0; i < 3; ++i) dx -= J[i][c] * y[i]; x[c] += dx; step = std::max(step, std::fabs(dx)); if (!(x[c] > lo[c] - (hi[c] - lo[c]) && x[c] < hi[c] + (hi[c] - lo[c]))) left = true; }
        if (left || !std::isfinite(step)) break;
        if (step < 1e-13) conv = true;
      }
      if (!conv) continue;
      bool in = true; for (int c = 0; c < 4; ++c) if (!(lo[c] < x[c] && x[c] < hi[c])) in = false; if (!in) continue;
      Z X[4]; for (int i = 0; i < 4; ++i) X[i] = thin(x[i]); const FJ fc = evalF(P, Q_, X, 1); Z Ti[4]; tangent(fc, Ti);
      int k = 0; for (int c = 0; c < 4; ++c) if (std::fabs(mid(Ti[c])) > std::fabs(mid(Ti[k]))) k = c;
      if (!(std::fabs(mid(Ti[k])) > 0)) continue;
      int fr[3], m = 0; for (int c = 0; c < 4; ++c) if (c != k) fr[m++] = c;
      for (double rho : {1e-10, 1e-8, 1e-6}) {
        double c3[3]; Z Y[3], Xb[4]; Xb[k] = thin(x[k]); bool inside = true;
        for (int j = 0; j < 3; ++j) { const int c = fr[j]; c3[j] = x[c]; Y[j] = Z{x[c] - rho, x[c] + rho}; Xb[c] = Y[j]; if (!(lo[c] < Y[j].lo && Y[j].hi < hi[c])) inside = false; }
        if (!inside) break;
        const FJ fx = evalF(P, Q_, Xb, 1); Z Gc[6], D[6][6], K[6];
        for (int i = 0; i < 3; ++i) { Gc[i] = fc.F[i]; for (int j = 0; j < 3; ++j) D[i][j] = fx.J[i][fr[j]]; }
        if (krawczyk(3, c3, Y, Gc, D, K)) return true;
      }
    } }
  return false;
}
// Every surface without a border that has one face, with every other surface that has a face.
// Two patches proved to have no common point, by their control points alone (exact): a patch with positive weights
// lies in the box of its control points; halved in u and in v (de Casteljau at 1/2, in homogeneous coordinates) it is
// the four patches of the halves, each in its own smaller box. The larger of the two is halved, down to `depth`
// times and with at most `cap` pairs of boxes looked at (`tests` counts them). true: no common point. false: not told.
struct CrossBox { int du = 0, dv = 0; std::vector<H4> h; };
inline bool crossBoxOf(const CrossBox& A, std::array<Q, 6>& bx) {
  bool any = false;
  for (const H4& h : A.h) { if (h[3].sign() <= 0) return false; const V3 x = fromH(h);
    for (int k = 0; k < 3; ++k) { if (!any || x[k] < bx[(size_t)k]) bx[(size_t)k] = x[k]; if (!any || bx[(size_t)(3 + k)] < x[k]) bx[(size_t)(3 + k)] = x[k]; } any = true; }
  return any;
}
inline std::array<CrossBox, 4> crossQuarters(const CrossBox& A) {
  const Q half(1, 2); const int nu = A.du + 1, nv = A.dv + 1;
  auto halve = [&](std::vector<H4> c, std::vector<H4>& L, std::vector<H4>& R) { const int n = (int)c.size() - 1; L.assign(c.size(), H4{}); R.assign(c.size(), H4{}); L[0] = c[0]; R[(size_t)n] = c[(size_t)n];
    for (int r = 1; r <= n; ++r) { for (int i = 0; i <= n - r; ++i) for (int k = 0; k < 4; ++k) c[(size_t)i][(size_t)k] = (c[(size_t)i][(size_t)k] + c[(size_t)(i + 1)][(size_t)k]) * half; L[(size_t)r] = c[0]; R[(size_t)(n - r)] = c[(size_t)(n - r)]; } };
  // in u: every column j
  CrossBox U[2]; for (CrossBox& x : U) { x.du = A.du; x.dv = A.dv; x.h.assign(A.h.size(), H4{}); }
  for (int j = 0; j < nv; ++j) { std::vector<H4> c((size_t)nu), L, R; for (int i = 0; i < nu; ++i) c[(size_t)i] = A.h[(size_t)(i * nv + j)]; halve(c, L, R);
    for (int i = 0; i < nu; ++i) { U[0].h[(size_t)(i * nv + j)] = L[(size_t)i]; U[1].h[(size_t)(i * nv + j)] = R[(size_t)i]; } }
  std::array<CrossBox, 4> out;
  for (int a = 0; a < 2; ++a) { CrossBox V[2]; for (CrossBox& x : V) { x.du = A.du; x.dv = A.dv; x.h.assign(A.h.size(), H4{}); }
    for (int i = 0; i < nu; ++i) { std::vector<H4> c((size_t)nv), L, R; for (int j = 0; j < nv; ++j) c[(size_t)j] = U[a].h[(size_t)(i * nv + j)]; halve(c, L, R);
      for (int j = 0; j < nv; ++j) { V[0].h[(size_t)(i * nv + j)] = L[(size_t)j]; V[1].h[(size_t)(i * nv + j)] = R[(size_t)j]; } }
    out[(size_t)(2 * a)] = V[0]; out[(size_t)(2 * a + 1)] = V[1]; }
  return out;
}
inline bool crossApart(const CrossBox& A, const CrossBox& B, int depth, int cap, int& tests) {
  std::array<Q, 6> a, b; if (++tests > cap || !crossBoxOf(A, a) || !crossBoxOf(B, b)) return false;
  for (int k = 0; k < 3; ++k) if (a[(size_t)(3 + k)] < b[(size_t)k] || b[(size_t)(3 + k)] < a[(size_t)k]) return true;
  if (depth <= 0) return false;
  Q ea(0), eb(0); for (int k = 0; k < 3; ++k) { const Q x = a[(size_t)(3 + k)] - a[(size_t)k], y = b[(size_t)(3 + k)] - b[(size_t)k]; if (ea < x) ea = x; if (eb < y) eb = y; }
  const bool splitA = !(ea < eb);
  for (const CrossBox& c : crossQuarters(splitA ? A : B)) if (!(splitA ? crossApart(c, B, depth - 1, cap, tests) : crossApart(A, c, depth - 1, cap, tests))) return false;
  return true;
}
// (how far the patches are halved, and how many pairs of boxes are looked at for one pair of patches)
inline int& tbCrossHalvings() { static int n = [] { const char* e = std::getenv("GEONEL_TB_CROSS_HALVINGS"); return e && *e >= '0' && *e <= '9' ? std::atoi(e) : 6; }(); return n; }
inline void crossCheck(const TbSolid& T, const std::vector<const TbFace*>& regions, const SsiOptions& opt0) {
  TbTick tick("check.cross"); Ctx C0(T);
  const SsiOptions& opt = opt0; int asked = 0; int gaveUp = 0;  // (pairs whose curve could not be worked out: tbCrossGiveUp())
  std::map<int, std::vector<const TbFace*>> onS; for (const TbFace* r : regions) onS[r->surf].push_back(r);
  // (the box of a surface's control points, exact: the surface lies in it, the weights being positive)
  std::map<int, std::pair<bool, std::array<Q, 6>>> boxes;
  auto boxOf = [&](int s) -> const std::pair<bool, std::array<Q, 6>>& {
    const auto it = boxes.find(s); if (it != boxes.end()) return it->second;
    std::pair<bool, std::array<Q, 6>> bx; bx.first = true; bool any = false;
    for (const BezierPatch& bp : T.surfaces[(size_t)s]) for (const H4& h : bp.h) { if (h[3].sign() <= 0) { bx.first = false; break; } const V3 x = fromH(h);
      for (int k = 0; k < 3; ++k) { if (!any || x[k] < bx.second[(size_t)k]) bx.second[(size_t)k] = x[k]; if (!any || bx.second[(size_t)(3 + k)] < x[k]) bx.second[(size_t)(3 + k)] = x[k]; } any = true; }
    if (!any) bx.first = false;
    return boxes.emplace(s, bx).first->second;
  };
  std::map<std::pair<int, size_t>, std::pair<bool, std::array<Q, 6>>> pboxes;
  auto patchBox = [&](int sf, size_t pt) -> const std::pair<bool, std::array<Q, 6>>& {
    const auto it = pboxes.find({sf, pt}); if (it != pboxes.end()) return it->second;
    std::pair<bool, std::array<Q, 6>> bx; bx.first = true; bool any = false;
    for (const H4& h : T.surfaces[(size_t)sf][pt].h) { if (h[3].sign() <= 0) { bx.first = false; break; } const V3 x = fromH(h);
      for (int k = 0; k < 3; ++k) { if (!any || x[k] < bx.second[(size_t)k]) bx.second[(size_t)k] = x[k]; if (!any || bx.second[(size_t)(3 + k)] < x[k]) bx.second[(size_t)(3 + k)] = x[k]; } any = true; }
    if (!any) bx.first = false;
    return pboxes.emplace(std::make_pair(sf, pt), bx).first->second;
  };
  // (per face, made once: its cover, and the patches it reaches)
  std::map<const TbFace*, FaceCover> covers; std::map<const TbFace*, std::vector<char>> reaches; TubeCache tubes;
  auto coverOf = [&](const TbFace* H) -> FaceCover& { const auto it = covers.find(H); if (it != covers.end()) return it->second;
    FaceCover c; try { c = faceCover(C0, *H, tbCrossCoverCap(), tubes, opt); } catch (const BoolError& er) { if (er.stage == "internal") throw; c = FaceCover(); } catch (const std::runtime_error&) { c = FaceCover(); }
    return covers.emplace(H, std::move(c)).first->second; };
  // (a point where the face passes through one of the faces Gs, proved - coverWitness -: the file is refused)
  auto witness = [&](const TbFace* F, const std::vector<const TbFace*>& Gs) { if (!tbCrossWitness() || tbCrossCoverCap() <= 0) return; TbTick tick("check.cross.witness");
    FaceCover& cF = coverOf(F); if (!cF.ok) return;
    for (const TbFace* G : Gs) if (coverWitness(C0, cF, coverOf(G), 200)) throw refuse("a face of a surface without a border passes through another face (a point where their two surfaces cross lies inside both: the solid crosses itself there; a face that looks the wrong way is, by its edges, the rest of its surface)"); };
  auto reachOf = [&](const TbFace* H) -> const std::vector<char>& { const auto it = reaches.find(H); if (it != reaches.end()) return it->second; return reaches.emplace(H, reachedPatches(C0, *H)).first->second; };
  for (const auto& kv : onS) {
    if (kv.second.size() != 1) continue; const int S = kv.first;
    bool border = false; for (const auto& sides : C0.seam(S)) for (const SideMate& mt : sides) if (!mt.point && mt.patch < 0) border = true; if (border) continue;
    const auto& bS = boxOf(S); std::vector<char> reachF; bool haveReachF = false;
    for (const auto& kq : onS) {
      const int P = kq.first; if (P == S) continue;
      // Two surfaces that touch along an edge. With no common point outside the auxiliary surface through that edge
      // (TbTouch::only, proved from what the two are) their only common points are those of the curve along which they
      // touch: there the two do not pass through one another (docs/DESIGN.md) - nothing to ask. With more common
      // points (a pipe that runs on into its bend), their curve is not traced here (it has a double line). Then the
      // plane through the edge must part the two: the auxiliary surface is a plane, the face lies in one of its
      // closed half spaces and every face of the other surface in the other (planeSide) - two faces in the two
      // closed half spaces of a plane do not pass through one another. Anything else: refused.
      { const auto tc = T.touch.find({std::min(S, P), std::max(S, P)});
        if (tc != T.touch.end()) { if (tc->second.only && !tc->second.cross) continue;
          if (tbCrossScope() >= 2 && tbCrossPairs() > 0 && ++asked > tbCrossPairs()) return;
          bool parted = false;
          int sF = 0, sG = 0;
          if (!tc->second.cross) { auto sideOf = [&](const TbFace& H) { const int cheap = planeSide(C0, H, tc->second.aux); return cheap ? cheap : planeSideWide(T, H, tc->second.aux, opt); };
            sF = sideOf(*kv.second[0]); parted = sF != 0; for (const TbFace* G : kq.second) if (parted && (sG = sideOf(*G)) != -sF) parted = false; }
          if (!parted && std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: cross: sides of the plane: the face %d, a face of the other surface %d%c", sF, sG, 10);
          if (!parted && std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: cross: touch pair %d %d, aux %d (%zu patches, flat %d), cross %d: not parted%c", S, P, tc->second.aux, tc->second.aux >= 0 ? T.surfaces[(size_t)tc->second.aux].size() : 0, tc->second.aux >= 0 ? (int)flatPatch(T.surfaces[(size_t)tc->second.aux][0]).flat : -1, (int)tc->second.cross, 10);
          if (parted) continue;
          witness(kv.second[0], kq.second);
          if (tbCrossScope() >= 2) continue;
          throw refuse("that a face of a surface without a border does not pass through another face is not proved: its surface touches the other along an edge and meets it elsewhere too, and the plane through that edge does not part the faces (or there is none)"); } }
      const auto& bP = boxOf(P);
      if (bS.first && bP.first) { bool apart = false; for (int k = 0; k < 3; ++k) if (bS.second[(size_t)(3 + k)] < bP.second[(size_t)k] || bP.second[(size_t)(3 + k)] < bS.second[(size_t)k]) apart = true; if (apart) continue; }
      // (The faces covered by boxes - faceCover: a face of the other surface whose cover is apart from the cover of
      //  the face has no common point with it, and nothing is asked of it. Two faces with a common edge or vertex
      //  are not asked this way. What is left of the faces of the other surface goes on.)
      std::vector<const TbFace*> Gs = kq.second;
      if (tbCrossCoverCap() > 0) { TbTick tick("check.cross.cover"); const TbFace& F = *kv.second[0];
        FaceCover& cF = coverOf(&F);
        if (cF.ok) { std::set<int> vF; std::set<int> eF; for (const TbUse& u : F.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; eF.insert(u.edge); if (!e.closed) { vF.insert(tbSame(T, e.v0)); vF.insert(tbSame(T, e.v1)); } }
          std::vector<const TbFace*> left;
          for (const TbFace* G : Gs) { bool common = false; for (const TbUse& u : G->uses) { const TbEdge& e = T.edges[(size_t)u.edge]; if (eF.count(u.edge) || (!e.closed && (vF.count(tbSame(T, e.v0)) || vF.count(tbSame(T, e.v1))))) common = true; }
            if (common || !coversApart(C0, cF, coverOf(G))) { left.push_back(G);
              if (std::getenv("GEONEL_TBDBG")) { std::fprintf(stderr, "dbg: cover: kept %d %d (common %d): F edges:", S, P, (int)common); for (const TbUse& u : F.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; std::fprintf(stderr, " [%d: %d|%d c%d tw%d v %d %d]", u.edge, otherSurface(e, S), (int)e.steps.size(), (int)e.closed, tbTwin(T, u.edge), e.closed ? -1 : tbSame(T, e.v0), e.closed ? -1 : tbSame(T, e.v1)); }
                std::fprintf(stderr, " G edges:"); for (const TbUse& u : G->uses) { const TbEdge& e = T.edges[(size_t)u.edge]; std::fprintf(stderr, " [%d: %d|%d c%d tw%d v %d %d]", u.edge, otherSurface(e, P), (int)e.steps.size(), (int)e.closed, tbTwin(T, u.edge), e.closed ? -1 : tbSame(T, e.v0), e.closed ? -1 : tbSame(T, e.v1)); } std::fprintf(stderr, "%c", 10); } } }
          Gs.swap(left); }
        if (Gs.empty()) continue; }
      std::vector<char> reachGsaved, liveFsaved; std::set<std::pair<int, int>> livePairs;
      // (the patches the face reaches and those the faces of the other surface reach: no two of them with boxes that
      //  meet - a face lies in the patches it reaches, a patch in the box of its control points - and the faces have
      //  no common point)
      { if (!haveReachF) { reachF = reachOf(kv.second[0]); haveReachF = true; }
        std::vector<char>& reachG = reachGsaved; reachG.assign(T.surfaces[(size_t)P].size(), 0); for (const TbFace* G : Gs) { const std::vector<char>& r = reachOf(G); for (size_t q = 0; q < r.size(); ++q) if (r[q]) reachG[q] = 1; }
        // (then the same with the patches halved - crossApart: a pair of patches proved to have no common point has no
        //  piece of the curve. A patch all of whose pairs are so proved is left out of the search for the curve like
        //  a patch the face does not reach: the curve on it is empty.)
        bool meet = false; std::vector<char> liveF(reachF.size(), 0), liveG(reachG.size(), 0); livePairs.clear();
        { TbTick tick("check.cross.boxes");
          for (size_t a = 0; a < reachF.size(); ++a) { if (!reachF[a]) continue; const auto& ba = patchBox(S, a); for (size_t b = 0; b < reachG.size(); ++b) { if (!reachG[b]) continue; const auto& bb = patchBox(P, b);
              bool apart = false; if (ba.first && bb.first) for (int k = 0; k < 3; ++k) if (ba.second[(size_t)(3 + k)] < bb.second[(size_t)k] || bb.second[(size_t)(3 + k)] < ba.second[(size_t)k]) apart = true;
              if (!apart && tbCrossHalvings() > 0) { const BezierPatch& pa = T.surfaces[(size_t)S][a]; const BezierPatch& pb = T.surfaces[(size_t)P][b]; int tests = 0;
                apart = crossApart(CrossBox{pa.du, pa.dv, pa.h}, CrossBox{pb.du, pb.dv, pb.h}, tbCrossHalvings(), 64, tests); }
              if (!apart) { meet = true; liveF[a] = 1; liveG[b] = 1; livePairs.insert({(int)a, (int)b}); } } } }
        if (!meet) continue;
        reachGsaved = liveG; liveFsaved = liveF; }
      if (tbCrossScope() >= 2 && tbCrossPairs() > 0 && ++asked > tbCrossPairs()) return;
      try { TbSolid W = T; crossPair(W, S, *kv.second[0], P, Gs, opt, nullptr, &liveFsaved, &reachGsaved, &livePairs); }  // (a copy of the solid for each pair: the curve, its points and the second P are put into it)
      catch (const BoolError& e) { if (e.stage == "internal" && !crossRetraced(e)) throw; std::string m = e.what(); if (m.find("passes through another face") != std::string::npos) throw;
        if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: cross: surfaces %d (%zu patches) and %d (%zu patches, %zu faces): %s%c", S, T.surfaces[(size_t)S].size(), P, T.surfaces[(size_t)P].size(), kq.second.size(), m.c_str(), 10);
        witness(kv.second[0], Gs);
        if (tbCrossScope() >= 2) { if (tbCrossGiveUp() > 0 && ++gaveUp >= tbCrossGiveUp()) return; continue; }
        for (const char* pre : {"unsupported: ", "trimmed B-rep: "}) if (m.find(pre) == 0) m = m.substr(std::string(pre).size());
        throw refuse("that a face of a surface without a border does not pass through another face is not proved: " + m); }
      catch (const std::runtime_error& er) { if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: cross: surfaces %d (%zu patches) and %d (%zu patches, %zu faces): %s%c", S, T.surfaces[(size_t)S].size(), P, T.surfaces[(size_t)P].size(), kq.second.size(), er.what(), 10);
        witness(kv.second[0], Gs);
        if (tbCrossScope() >= 2) { if (tbCrossGiveUp() > 0 && ++gaveUp >= tbCrossGiveUp()) return; continue; }
        throw refuse(std::string("that a face of a surface without a border does not pass through another face is not proved: ") + er.what()); }
    }
  }
}
}  // namespace tb_detail

inline TbCounts tbCounts(const TbSolid& T) {
  TbCounts c; c.edges = T.edges.size(); c.faces = T.faces.size();
  std::set<int> surf, vert; for (const TbFace& f : T.faces) surf.insert(f.surf);
  for (size_t k = 0; k < T.edges.size(); ++k) { const TbEdge& e = T.edges[k]; if (tbTwin(T, (int)k) > (int)k) { --c.edges; continue; }  // (a tangent edge: its two halves are one edge)
    c.arcs += e.steps.size(); if (!e.closed) { vert.insert(tbSame(T, e.v0)); vert.insert(tbSame(T, e.v1)); } }
  c.surfaces = surf.size(); c.vertices = vert.size();
  // the rings of a face: the edges joined at their ends
  for (const TbFace& f : T.faces) {
    std::map<int, int> next; size_t open = 0;  // from the vertex where an edge ends to the one where it started (any pairing will do for the count)
    for (const TbUse& u : f.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; if (e.closed) ++c.rings; else { ++open; next[tbSame(T, tb_detail::runs(T, f, u) > 0 ? e.v0 : e.v1)] = tbSame(T, tb_detail::runs(T, f, u) > 0 ? e.v1 : e.v0); } }
    std::set<int> seen; for (const auto& kv : next) { if (seen.count(kv.first)) continue; ++c.rings; int v = kv.first; for (size_t g = 0; g <= open && !seen.count(v); ++g) { seen.insert(v); const auto it = next.find(v); if (it == next.end()) break; v = it->second; } }
  }
  return c;
}

// The checks of the head of this file, all of them; throws BoolError("unsupported") with the reason. (deep: also the
// search for points where two edges of one face cross away from their vertices.)
namespace tb_detail {
typedef std::map<std::array<int, 6>, std::vector<TriplePoint>> TbTriples;  // {three surfaces, rising; the patch of each} -> all their common points (triplePointsFor)
inline void tbCheckIn(Ctx& C, const SsiOptions& opt, bool deep, const TbTriples* seed);
}
// (counts, for the tests and the measurements - tbCheck, two edges of a face, a common point of the three surfaces that
//  is a point of the list of vertices: [0] passed as the common end of the two edges, [1] passed because its node on
//  the curve of one edge is on no arc of that edge, [2] asked like a point that is no vertex; and of the points asked
//  that meet a vertex on the curve in which the edge does not end: [3] on an arc of the edge, [4] on none.)
inline std::array<long long, 5>& tbDeepListed() { static std::array<long long, 5> n{{0, 0, 0, 0, 0}}; return n; }
inline void tbCheck(const TbSolid& T, const SsiOptions& opt = SsiOptions(), bool deep = true) { tb_detail::Ctx C(T); tb_detail::tbCheckIn(C, opt, deep, nullptr); }
// (seed: common points of three patches of this solid that are known already - what triplePointsFor gives for them,
//  with the solid's own `touch`: tbBuild has them from its vertices. They are not searched for a second time.)
inline void tb_detail::tbCheckIn(Ctx& C, const SsiOptions& opt, bool deep, const TbTriples* seed) {
  const TbSolid& T = C.T; C.opt = opt; TbTick tickAll("check");
  // every edge: two faces, on its two surfaces, in opposite directions; its arcs chained from v0 to v1
  std::vector<std::vector<std::pair<int, int>>> usesOf(T.edges.size());
  for (size_t f = 0; f < T.faces.size(); ++f) for (const TbUse& u : T.faces[f].uses) {
    if (u.edge < 0 || u.edge >= (int)T.edges.size() || (u.side != 1 && u.side != -1)) throw BoolError("internal", "trimmed B-rep: a face with an edge that is none");
    const TbEdge& e = T.edges[(size_t)u.edge]; if (T.faces[f].surf != e.si && T.faces[f].surf != e.sj) throw BoolError("internal", "trimmed B-rep: a face with an edge of two other surfaces");
    usesOf[(size_t)u.edge].push_back({(int)f, runs(T, T.faces[f], u)});
  }
  std::set<std::array<int, 6>> arcOnce;  // (every arc of every curve in one edge at most: two edges of one pair of surfaces then have no common point but a vertex)
  for (size_t k = 0; k < T.edges.size(); ++k) {
    const TbEdge& e = T.edges[k];
    if (tbTwin(T, (int)k) >= 0) twinCheck(T, (int)k, usesOf);  // (one half of a tangent edge: one face here, the other on its twin)
    else {
    if (usesOf[k].size() != 2) throw refuse("an edge with " + std::to_string(usesOf[k].size()) + " faces (the boundary is not closed)");
    if (T.faces[(size_t)usesOf[k][0].first].surf == T.faces[(size_t)usesOf[k][1].first].surf) throw refuse("an edge whose two faces lie on one surface");
    if (usesOf[k][0].second == usesOf[k][1].second) throw refuse("the two faces of an edge run it in the same direction (the boundary has no inside)");
    }
    if (e.steps.empty() || e.closed != (e.v0 < 0) || e.closed != (e.v1 < 0)) throw BoolError("internal", "trimmed B-rep: an edge without arcs, or with one end");
    Walker W(C, e.si, e.sj);
    for (size_t s = 0; s < e.steps.size(); ++s) {
      const TbStep& st = e.steps[s]; if (C.A(e.si, e.sj, st.a, st.b).nxt[(size_t)st.n0] != st.n1) throw BoolError("internal", "trimmed B-rep: an arc of an edge that is no arc of its curve");
      if (tbOverlapScope() && !arcOnce.insert({e.si, e.sj, st.a, st.b, st.n0, st.n1}).second) throw refuse("an arc of the curve of two surfaces lies in two edges, or twice in one (two edges are one curve there)");
      int a = st.a, b = st.b, n = st.n1; const bool last = s + 1 == e.steps.size(); const TbStep& nx = e.steps[last ? 0 : s + 1];
      if (last && !e.closed) { if (W.node(a, b, n).kind != 2 || W.node(a, b, n).coord != e.v1 || W.node(e.steps[0].a, e.steps[0].b, e.steps[0].n0).kind != 2 || W.node(e.steps[0].a, e.steps[0].b, e.steps[0].n0).coord != e.v0) throw BoolError("internal", "trimmed B-rep: an edge does not end in its vertices"); continue; }
      if (!W.across(a, b, n) || a != nx.a || b != nx.b || n != nx.n0) throw BoolError("internal", "trimmed B-rep: the arcs of an edge are not a chain");
    }
  }
  // every face at every vertex: as many edges arrive as leave, one of each
  for (const TbFace& F : T.faces) {
    std::map<int, std::array<int, 2>> deg;
    for (const TbUse& u : F.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; if (e.closed) continue; const int r = runs(T, F, u); ++deg[tbSame(T, r > 0 ? e.v0 : e.v1)][0]; ++deg[tbSame(T, r > 0 ? e.v1 : e.v0)][1]; }
    for (const auto& kv : deg) if (kv.second[0] != 1 || kv.second[1] != 1) throw refuse("the edges of a face do not close up at a vertex (" + std::to_string(kv.second[0]) + " leave it, " + std::to_string(kv.second[1]) + " arrive)");
  }
  // every vertex: the sign stored is the sign proved
  { std::set<int> used; for (const TbEdge& e : T.edges) if (!e.closed) { used.insert(e.v0); used.insert(e.v1); }
    for (int v : used) if (v < 0 || v >= (int)T.vertices.size() || vertexDet(C, T.vertices[(size_t)v]) != T.vertices[(size_t)v].det) throw BoolError("internal", "trimmed B-rep: a vertex whose sign is not the one proved"); }
  // every vertex of four or more surfaces: its vertices are one point, known exactly, and every surface passes through it
  for (const TbCorner& K : T.corners) cornerCheck(T, K);
  // Faces of one surface that look the same way and have a vertex in common (a region of the surface that narrows to
  // a point there, held as one face for each part: every face still has one edge that arrives and one that leaves at
  // each of its vertices, above) are ONE region for what follows: together they must be what one face must be - inside
  // and outside in turn along the sides of the patches, and no two of all their edges with a common point that is not
  // a vertex of both. So two such faces do not run into one another. (Where no two faces of one surface that look the
  // same way have a vertex in common, nothing changes here: every face is asked by itself, in the same order.)
  std::vector<TbFace> joined; std::vector<const TbFace*> regions; std::vector<std::vector<size_t>> groups;
  { std::map<std::pair<int, int>, std::vector<size_t>> on; for (size_t f = 0; f < T.faces.size(); ++f) on[{T.faces[f].surf, T.faces[f].sign}].push_back(f);
    std::vector<char> inJoin(T.faces.size(), 0);
    for (const auto& kv : on) { if (kv.second.size() < 2) continue; std::map<int, size_t> owner; bool meet = false;
      // (flat surfaces only: the faces of a curved surface that meet in a vertex - where two faces touch, tb_tangent.hpp - are asked one by one, as before)
      { bool flat = true; for (const BezierPatch& bp : T.surfaces[(size_t)kv.first.first]) if (!flatPatch(bp).flat) flat = false; if (!flat) continue; }
      for (size_t f : kv.second) for (const TbUse& u : T.faces[f].uses) { const TbEdge& e = T.edges[(size_t)u.edge]; if (e.closed) continue;
        for (int v : {e.v0, e.v1}) { const auto it = owner.emplace(tbSame(T, v), f).first; if (it->second != f) meet = true; } }
      if (!meet) continue;
      groups.push_back(kv.second); for (size_t f : kv.second) inJoin[f] = 1; }
    joined.reserve(groups.size());
    for (const auto& g : groups) { TbFace J; J.surf = T.faces[g[0]].surf; J.sign = T.faces[g[0]].sign; for (size_t f : g) J.uses.insert(J.uses.end(), T.faces[f].uses.begin(), T.faces[f].uses.end()); joined.push_back(std::move(J)); }
    for (size_t f = 0; f < T.faces.size(); ++f) if (!inJoin[f]) regions.push_back(&T.faces[f]);
    for (const TbFace& J : joined) regions.push_back(&J); }
  // every face along the sides of its patches: alternately inside and outside, and outside on the free borders
  std::vector<FaceLines> linesOf(regions.size());  // (kept: the faces of one surface are asked about each other's edges below)
  for (size_t ri = 0; ri < regions.size(); ++ri) { const TbFace& F = *regions[ri];
    TbTick tick("check.sides"); FaceLines& L = linesOf[ri] = faceLines(C, F); const auto& M = C.seam(F.surf); bool freeSide = false;
    for (size_t p = 0; p < M.size(); ++p) for (int k = 0; k < 4; ++k) {
      int c, e; lineOfSide(k, c, e); const SideMate& mt = M[p][(size_t)k]; const auto it = L.at.find({(int)p, c, e});
      if (mt.point) { if (it != L.at.end()) throw refuse("an edge through a pole of a surface"); continue; }
      if (mt.patch >= 0) {
        // the crossings of a seam are the same on its two patches
        int c2, e2; lineOfSide(mt.side, c2, e2); const auto jt = L.at.find({mt.patch, c2, e2});
        if ((it == L.at.end() ? 0 : it->second.size()) != (jt == L.at.end() ? 0 : jt->second.size())) throw refuse("an edge crosses a seam on one of its two patches only");
        continue;
      }
      if (it != L.at.end()) throw refuse("an edge of a face reaches the border of its surface (the surface ends where the face goes on: not an intersection curve)");
      if (lineStatus(C, F, L, (int)p, c, e, Iv{0.5, 0.5})) throw refuse("a face reaches beyond the border of its surface (its rings do not bound a region of the surface)"); freeSide = true;
    }
    // (a flat face whose border is outside the SOLID: that it is outside the FACE was taken from that just now -
    //  lineStatus, frameOutside. Proved here, from the sides of the face's own edges: at the vertex of the face that
    //  lies farthest along a direction, or by a line across the patch that starts outside the face. tbFlatProof, flatInside.)
    if (tbFlatProof() && !F.uses.empty() && L.at.empty() && frameOutside(C, F.surf) && flatInside(C, F) != 0) throw refuse("a flat face that is the rest of its plane (by the sides of its edges it lies outside its rings: the face looks the wrong way)");
    // Every face BY ITSELF - the faces of a group above too, each with its own rings: one outer ring, and its holes
    // inside it (faceRings). A group passes what is asked of it above whichever of its faces a ring is given to: the
    // hole of a face held as a face of its own (a face that is the rest of its plane), or given to another face of the
    // group, is refused here. (Where an edge crosses a side of a patch, nothing is asked here: as before.)
    if (tbRingProof() && !F.uses.empty() && L.at.empty()) {
      const size_t firstJoined = regions.size() - joined.size(); const bool border = freeSide;  // (a side of a patch that is a border of the surface was told to be outside the face or the group just now, and no edge crosses a side: so every side is outside it, and outside every face of the group)
      try {
        if (ri < firstJoined) faceRings(C, F, border);
        else for (size_t f : groups[ri - firstJoined]) { const TbFace& G = T.faces[f]; if (G.uses.empty()) continue; ++tbRingAsked()[2];
          if (ringsOfFace(T, G).size() >= 2) faceRings(C, G, border);
          else if (border && flatInside(C, G) != 0) throw refuse("a flat face that is the rest of its plane (by the sides of its edges it lies outside its one ring: a hole of another face held as a face)"); }
      } catch (const BoolError& er) { if (er.stage != "internal") ++tbRingAsked()[3]; throw; }
    }
    // A face whose edges cross sides of its patches (the wall of a cylinder round its seams, a face of a sphere, a cone,
    // a torus, of a surface of several patches): the sides say ONE thing at every corner and across every seam
    // (sidesAgree), and every ring that crosses no side has the face on the side they say (innerRings). A group of
    // flat faces is asked as the one region it is (which of its faces holds a ring: not asked here).
    // tbRingOne: and the face is ONE connected part of its surface (innerRings, ringNet) - asked of a face by itself,
    // not of a group of flat faces (the faces of a group are several parts by what they are; a flat surface of
    // several patches only).
    if (!F.uses.empty() && !L.at.empty()) { if (tbSideProof()) sidesAgree(C, F, L); if (tbRingProof()) innerRings(C, F, L, nullptr, tbRingOneAsked() && ri < regions.size() - joined.size()); }
  }
  // the points where three surfaces are said to have their one common point (TbSolid::kiss): the vertices of that
  // class are the given point, and the three surfaces are among theirs (so all three pass through it)
  for (const auto& kv : T.kiss) {
    const TbKiss& ks = kv.second; if (ks.v < 0 || ks.v >= (int)T.vertices.size()) throw BoolError("internal", "trimmed B-rep: three surfaces with one common point: the vertex");
    TbCorner K; K.X = ks.X; std::set<int> ss; const int c = tbSame(T, ks.v);
    for (size_t w = 0; w < T.vertices.size(); ++w) if (tbSame(T, (int)w) == c) { K.vertices.push_back((int)w); for (int k = 0; k < 3; ++k) ss.insert(T.vertices[w].s[k]); }
    K.surfaces.assign(ss.begin(), ss.end());
    for (int sf : kv.first) if (!ss.count(sf)) throw refuse("three surfaces said to have one common point: no vertex of that point lies on one of them");
    if (K.surfaces.size() < 4) throw refuse("three surfaces said to have one common point: the vertices there are not those of two triples of surfaces");
    cornerCheck(T, K);
  }
  if (!deep) return;
  TbTick tickDeep("check.deep");
  // two edges of one face meet only in their vertices: every point of the three surfaces on the patches both run through is a vertex of both, or lies on one of them at most
  TbTriples found; if (seed) found = *seed;
  // (whether a point of three patches lies on an edge - on its arcs on the two of the three patches that are its own:
  //  {edge, the pair of patches, the three patches, which of their points} -> {state, vertex}. One point is asked
  //  about from each of the faces of its three surfaces, of the same edges: answered once.)
  std::map<std::array<int, 10>, std::pair<int, int>> told;
  std::set<std::array<int, 10>> toldIn;  // (of those with the state 2: the box of the end vertex on the edge's curve lies INSIDE the box in which the point of the three patches is the only one)
  std::set<std::array<int, 6>> quick;  // (the keys of `found` whose points are the exact ones of three planes, in their own boxes: triplePointsToAsk)
  // The faces of ONE surface (tbOverlapScope: of a surface without a border) are asked together once more, after each
  // by itself: an edge of the one and an edge of the other have no common point either that is not a vertex of both -
  // the same question about the same three surfaces, of two edges that are not edges of one face. (`multi`: per such
  // surface with two or more faces, their numbers in `regions`. A face without an edge is its whole surface: with
  // another face on it the two lie in one another.)
  std::vector<std::vector<size_t>> multi; std::vector<TbFace> unions; std::vector<std::vector<int>> unionReg;
  if (tbOverlapScope()) { std::map<int, std::vector<size_t>> onS; for (size_t r = 0; r < regions.size(); ++r) onS[regions[r]->surf].push_back(r);
    for (const auto& kv : onS) { if (kv.second.size() < 2) continue;
      if (tbOverlapScope() == 1) { bool border = false; for (const auto& sides : C.seam(kv.first)) for (const SideMate& mt : sides) if (!mt.point && mt.patch < 0) border = true; if (border) continue; }
      for (size_t r : kv.second) if (regions[r]->uses.empty()) throw refuse("a face without an edge (its whole surface) and another face on the same surface: the two lie in one another");
      multi.push_back(kv.second); } }
  // (2026-12-19) The faces that an operation made as the parts of ONE face (TbFace::whole, tbSplitRegions) are asked
  // together too, on whatever surface: before that day they were one face, and every two of its edges were asked.
  // The same pairs of edges are asked now - those of one part with the part, those of two parts here. (`whole` proves
  // nothing; it only says which faces are asked this too. Faces without it are asked as they were.)
  std::vector<std::vector<size_t>> asked = multi;
  { std::set<int> inMulti; for (const auto& g : multi) inMulti.insert(regions[g[0]]->surf);
    std::map<std::pair<int, int>, std::vector<size_t>> parts; if (tbPartsTogether()) for (size_t r = 0; r < regions.size(); ++r) if (regions[r]->whole >= 0 && !inMulti.count(regions[r]->surf)) parts[{regions[r]->surf, regions[r]->whole}].push_back(r);
    for (const auto& kv : parts) if (kv.second.size() >= 2) asked.push_back(kv.second); }
  { unions.reserve(asked.size());
    for (const auto& g : asked) { TbFace U; U.surf = regions[g[0]]->surf; U.sign = 1; std::vector<int> reg; for (size_t r : g) for (const TbUse& u : regions[r]->uses) { U.uses.push_back(u); reg.push_back((int)r); } unions.push_back(std::move(U)); unionReg.push_back(std::move(reg)); } }
  for (size_t unit = 0; unit < regions.size() + unions.size(); ++unit) { const bool together = unit >= regions.size(); const TbFace& F = together ? unions[unit - regions.size()] : *regions[unit];
    struct On { int edge, other, pOwn, pOth, a, b, reg; };
    std::vector<On> on;
    for (size_t ui = 0; ui < F.uses.size(); ++ui) { const TbUse& u = F.uses[ui]; const TbEdge& e = T.edges[(size_t)u.edge]; const TbPair& pr = C.pair(e.si, e.sj); const bool first = F.surf == e.si; std::set<std::pair<int, int>> done; const int reg = together ? unionReg[unit - regions.size()][ui] : 0;
      for (const TbStep& st : e.steps) if (done.insert({st.a, st.b}).second) on.push_back(On{u.edge, otherSurface(e, F.surf), first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b], first ? pr.pb[(size_t)st.b] : pr.pa[(size_t)st.a], st.a, st.b, reg}); }
    for (size_t x = 0; x < on.size(); ++x) for (size_t y = x + 1; y < on.size(); ++y) {
      const On &X = on[x], &Y = on[y]; if (X.other == Y.other || X.pOwn != Y.pOwn) continue;
      if (together && X.reg == Y.reg) continue;  // (two edges of one face: asked above)
      { // two edges whose other faces lie in one plane (two flat faces of the solid in the same plane): on a flat face they
        // are pieces of one line, and they must be apart along it; in parallel planes they have no common point.
        // The same where the face and the two other faces are three planes round one direction (their normals in one
        // plane): the two edges lie on parallel lines, or on one line - a corner of the face where its boundary runs
        // straight on (at a vertex of four or more surfaces).
        // Apart along the line: the ends of the one all before the ends of the other (the boxes of the vertices); or,
        // where the two end in one point (one vertex, or two vertices that are one point: tbSame), the other end of
        // the one before that point and the other end of the other after it.
        const auto &SX = T.surfaces[(size_t)X.other], &SY = T.surfaces[(size_t)Y.other], &SA = T.surfaces[(size_t)F.surf];
        const FlatPatch fx = SX.size() == 1 ? flatPatch(SX[0]) : FlatPatch(), fy = SY.size() == 1 ? flatPatch(SY[0]) : FlatPatch();
        bool oneLine = false; FlatPatch fa;
        if (fx.flat && fy.flat && isZero(cross(fx.n, fy.n))) {
          int k = 0; while (fx.n[k].sign() == 0) ++k;
          if (fx.d * fy.n[k] != fy.d * fx.n[k]) continue;
          fa = SA.size() == 1 ? flatPatch(SA[0]) : FlatPatch();
          if (!fa.flat) throw refuse("two edges of a curved face lie in one plane (two flat faces of the solid in the same plane): that they do not overlap is not proved (not yet)");
          oneLine = true;
        } else if (fx.flat && fy.flat && SA.size() == 1 && (fa = flatPatch(SA[0])).flat && dot(fa.n, cross(fx.n, fy.n)).sign() == 0) {
          const V3 dir = cross(fa.n, fx.n); const Q det = dot(fa.n, cross(fx.n, dir)); if (det.sign() == 0) throw BoolError("internal", "trimmed B-rep: an edge of two parallel planes");
          const V3 P0 = (cross(fx.n, dir) * fa.d + cross(dir, fa.n) * fx.d) * (Q(1) / det);  // (a point of the line of the first edge)
          if (dot(fy.n, P0) != fy.d) continue;  // (two parallel lines)
          oneLine = true;
        }
        if (oneLine) {
          const V3 dir = cross(fa.n, fx.n); const TbEdge* ed[2] = {&T.edges[(size_t)X.edge], &T.edges[(size_t)Y.edge]};
          if (ed[0]->closed || ed[1]->closed) throw BoolError("internal", "trimmed B-rep: a closed edge of two planes");
          auto along = [&](int v) { const TbVertex& V = T.vertices[(size_t)v]; Z P[3]; if (!boxInSpace(C.I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), P)) throw refuse("a vertex whose place is not enclosed");
            return zOf(dir[0]) * P[0] + zOf(dir[1]) * P[1] + zOf(dir[2]) * P[2]; };
          const int ex[2] = {ed[0]->v0, ed[0]->v1}, ey[2] = {ed[1]->v0, ed[1]->v1}; int shared = 0, sx = -1, sy = -1;
          for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) if (tbSame(T, ex[a]) == tbSame(T, ey[b])) { ++shared; sx = a; sy = b; }
          bool apart = false;
          if (shared == 0) { Z tt[2]; for (int i = 0; i < 2; ++i) { const Z a = along(i ? ey[0] : ex[0]), b = along(i ? ey[1] : ex[1]); tt[i] = Z{std::min(a.lo, b.lo), std::max(a.hi, b.hi)}; }
            apart = tt[0].hi < tt[1].lo || tt[1].hi < tt[0].lo; }
          else if (shared == 1) { const Z a = along(ex[sx]), b = along(ey[sy]), fX = along(ex[1 - sx]), fY = along(ey[1 - sy]); const double lo = std::min(a.lo, b.lo), hi = std::max(a.hi, b.hi);
            apart = (fX.hi < lo && hi < fY.lo) || (fY.hi < lo && hi < fX.lo); }
          if (!apart) throw refuse("two edges of a face on one line overlap, or cannot be told apart");
          continue;
        }
      }
      { const auto tc = T.touch.find({std::min(X.other, Y.other), std::max(X.other, Y.other)});  // (the other faces of the two edges touch: no transversal point of the three surfaces to look for)
        if (tc != T.touch.end() && !tc->second.cross) { TbTick tick("check.deep.touch"); touchApart(C, F, X.edge, X.a, X.b, Y.edge, Y.a, Y.b, tc->second, found, opt); continue; } }  // (two surfaces that CROSS along their twins - TbTouch::cross - have points of three surfaces in general position with the face's surface: looked for below, as for any other two)
      { // The three surfaces have one common point only, where their curves touch (TbSolid::kiss): the two edges can
        // meet in that point at most. An edge that ends there has it as a vertex; an edge that does not end there
        // must be known not to pass through it: the point is a node of the edge's curve (a vertex of its class lies
        // on that curve), and no arc of the edge starts or ends in that node.
        std::array<int, 3> ks{F.surf, X.other, Y.other}; std::sort(ks.begin(), ks.end()); const auto kt = T.kiss.find(ks);
        if (kt != T.kiss.end()) {
          const int c = tbSame(T, kt->second.v); int state[2] = {0, 0}, side = 0;  // 1: ends there; 2: passes through it; 3: is known to stay away; 0: not known
          for (const On* o : {&X, &Y}) { const int me = side++; const TbEdge& e = T.edges[(size_t)o->edge]; const TbPair& pr = C.pair(e.si, e.sj);
            if (!e.closed && (tbSame(T, e.v0) == c || tbSame(T, e.v1) == c)) { state[me] = 1; continue; }
            bool known = false, through = false;
            for (size_t a = 0; a < pr.I.pairs.size(); ++a) for (size_t b = 0; b < pr.I.pairs[a].size(); ++b) { const auto& nodes = pr.I.pairs[a][b].nodes;
              for (size_t n = 0; n < nodes.size(); ++n) { if (nodes[n].kind != 2 || tbSame(T, nodes[n].coord) != c) continue; known = true;
                for (const TbStep& st : e.steps) if (st.a == (int)a && st.b == (int)b && (st.n0 == (int)n || st.n1 == (int)n)) through = true; } }
            state[me] = through ? 2 : known ? 3 : 0; }
          if (state[0] == 0 || state[1] == 0) throw refuse("two edges of a face on curves that touch in one point: whether an edge that does not end there passes through that point is not known (no vertex of the point lies on its curve)");
          if (state[0] != 3 && state[1] != 3 && (state[0] == 2 || state[1] == 2)) throw refuse("two edges of a face on curves that touch in one point: one passes through the point where the other ends, or both pass through it");
          continue;
        } }
      int s[3] = {F.surf, X.other, Y.other}, p[3] = {X.pOwn, X.pOth, Y.pOth};
      for (int a = 0; a < 3; ++a) for (int b = a + 1; b < 3; ++b) if (s[b] < s[a]) { std::swap(s[a], s[b]); std::swap(p[a], p[b]); }
      const std::array<int, 6> key{s[0], s[1], s[2], p[0], p[1], p[2]}; auto it = found.find(key);
      if (it == found.end()) {
        std::vector<TriplePoint> tp; TbTick tick("check.deep.triple"); bool exact = false;
        try { tp = triplePointsToAsk(!T.touch.empty(), T.surfaces[(size_t)s[0]][(size_t)p[0]], T.surfaces[(size_t)s[1]][(size_t)p[1]], T.surfaces[(size_t)s[2]][(size_t)p[2]], opt, &exact); }
        catch (const BoolError& e) { throw; }
        catch (const std::runtime_error& e) {
          if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: two edges of a face: surfaces %d %d %d, patches %d %d %d (the face's surface %d, edges %d %d): %s%c", s[0], s[1], s[2], p[0], p[1], p[2], F.surf, X.edge, Y.edge, e.what(), 10);
          throw refuse(std::string("the points where two edges of a face could cross: ") + e.what()); }
        it = found.emplace(key, tp).first; if (exact) quick.insert(key);
      }
      // (The exact point of three planes answers the two questions that nearly every three planes end with: there is
      //  no common point inside the patches; or there is one, and it is a vertex - a vertex of these three patches
      //  holds the point in its box, and so does the box round the exact point in which it is the only one, whichever
      //  box that is. A point that is NO vertex is worked with below, by its box: then the points are asked for as
      //  they were before, by the search, and everything from here on is what it was.)
      if (quick.count(key)) {
        bool allKnown = true;
        for (const TriplePoint& t : it->second) { bool known = false;
          for (const TbVertex& V : T.vertices) { if (V.s[0] != s[0] || V.s[1] != s[1] || V.s[2] != s[2] || V.p[0] != p[0] || V.p[1] != p[1] || V.p[2] != p[2]) continue; bool in = true; for (int c = 0; c < 6; ++c) if (V.pt.x[c].hi < t.unique[c].lo || V.pt.x[c].lo > t.unique[c].hi) in = false; if (in) known = true; }
          if (!known) allKnown = false; }
        if (!allKnown) {
          TbTick tick("check.deep.triple");
          try { it->second = triplePointsFor(!T.touch.empty(), T.surfaces[(size_t)s[0]][(size_t)p[0]], T.surfaces[(size_t)s[1]][(size_t)p[1]], T.surfaces[(size_t)s[2]][(size_t)p[2]], opt); }
          catch (const BoolError& e) { throw; }
          catch (const std::runtime_error& e) { throw refuse(std::string("the points where two edges of a face could cross: ") + e.what()); }
          quick.erase(key);
        }
      }
      int tIndex = -1;
      for (const TriplePoint& t : it->second) {
        ++tIndex; std::vector<int> listedAs;  // (the points of the list of vertices that are this point: the same three patches, their boxes meet the box in which it is the only one)
        for (size_t vi = 0; vi < T.vertices.size(); ++vi) { const TbVertex& V = T.vertices[vi]; if (V.s[0] != s[0] || V.s[1] != s[1] || V.s[2] != s[2] || V.p[0] != p[0] || V.p[1] != p[1] || V.p[2] != p[2]) continue; bool in = true; for (int c = 0; c < 6; ++c) if (V.pt.x[c].hi < t.unique[c].lo || V.pt.x[c].lo > t.unique[c].hi) in = false; if (in) listedAs.push_back((int)vi); }
        // A point of the list of vertices. (Until 2026-12-17 it was passed over here, whatever it was: "a vertex". But
        // the list of a solid that an operation has made holds points in which NO edge ends, and a vertex in which
        // other edges end is no end of these two: two edges that cross in such a point - a face that crosses itself -
        // were not seen. docs/DESIGN.md, "面の 2 辺が交わりうる点が頂点の表にあるとき".)
        // The two edges have no common point here that is not a vertex of both when
        //  - both END in the point (in a vertex of its class: their common vertex), or
        //  - one of them does not pass through it: the point is a node of that edge's curve on these two patches (the
        //    node of the listed point itself: an arc of a curve runs from a node to the next one, so a node lies on
        //    an edge only as an end of one of its arcs), and no arc of the edge starts or ends in that node.
        // Anything else is asked as a point that is no vertex is, below (with the listed point's own boxes).
        bool listedApart = false;
        if (!listedAs.empty()) { int ends = 0; std::set<int> cls; for (int v : listedAs) cls.insert(tbSame(T, v));
          for (const On* o : {&X, &Y}) { const TbEdge& e = T.edges[(size_t)o->edge];
            if (!e.closed && (cls.count(tbSame(T, e.v0)) || cls.count(tbSame(T, e.v1)))) { ++ends; continue; }
            const TbPair& pr = C.pair(e.si, e.sj); const auto& nodes = pr.I.pairs[(size_t)o->a][(size_t)o->b].nodes; bool has = false, through = false;
            for (size_t n = 0; n < nodes.size(); ++n) { if (nodes[n].kind != 2 || !cls.count(tbSame(T, nodes[n].coord))) continue; has = true;
              for (const TbStep& st : e.steps) if (st.a == o->a && st.b == o->b && (st.n0 == (int)n || st.n1 == (int)n)) through = true; }
            if (has && !through) listedApart = true; }
          if (ends == 2) listedApart = true;
          ++tbDeepListed()[listedApart ? (ends == 2 ? 0 : 1) : 2]; }
        if (listedApart) continue;
        // a point of the three surfaces that is not known to be harmless: on both edges it would be a crossing
        // (on an edge: 1; not on it: 0; not to be told from the vertex w in which the edge ends: 2, and w)
        TbVertex V; for (int k = 0; k < 3; ++k) { V.s[k] = s[k]; V.p[k] = p[k]; } V.pt = listedAs.empty() ? t : T.vertices[(size_t)listedAs[0]].pt; int hits = 0, state[2] = {0, 0}, at[2] = {-1, -1}, side = 0; bool in[2] = {false, false};
        for (const On* o : {&X, &Y}) {
          const int me = side++;
          const std::array<int, 10> ask{o->edge, o->a, o->b, key[0], key[1], key[2], key[3], key[4], key[5], tIndex}; const auto was = told.find(ask);
          if (was != told.end() && tbShortcuts()) { state[me] = was->second.first; at[me] = was->second.second; in[me] = toldIn.count(ask) > 0; if (state[me]) ++hits; continue; }
          const TbEdge& e = T.edges[(size_t)o->edge]; const TbPair& pr = C.pair(e.si, e.sj);
          std::vector<SsiNode> ex; const auto xt = pr.extras.find({o->a, o->b}); if (xt != pr.extras.end()) ex = xt->second;
          const SsiNode mine = vertexNode(V, -7, e.si, e.sj); int clash = -1, other = -1, others = 0; bool inside = false, onArc = false;
          { const auto& olds = pr.I.pairs[(size_t)o->a][(size_t)o->b].nodes;
            for (size_t n = 0; n < olds.size(); ++n) { const SsiNode& old = olds[n]; if (old.kind != 2) continue; bool meet = true, within = true; for (int c = 0; c < 4; ++c) { if (mine.x[c].hi < old.x[c].lo || old.x[c].hi < mine.x[c].lo) meet = false; if (!(mine.unique[c].lo <= old.x[c].lo && old.x[c].hi <= mine.unique[c].hi)) within = false; }
              if (!meet) continue;
              if (old.coord == e.v0 || old.coord == e.v1) { clash = old.coord; inside = within; continue; }  // (an end of this edge: told below, whatever else the point meets)
              // (2026-12-17: a vertex on the curve in which this edge does not END may still lie ON it - a point of the
              //  list in which no edge ends, in the middle of the edge: an arc of the edge starts or ends in its node)
              other = old.coord; ++others; for (const TbStep& st : e.steps) if (st.a == o->a && st.b == o->b && (st.n0 == (int)n || st.n1 == (int)n)) onArc = true; } }
          if (clash >= 0 || others > 0) {
            if (onArc) { state[me] = 1; ++hits; ++tbDeepListed()[3]; }
            else if (clash >= 0) { state[me] = 2; at[me] = clash; in[me] = inside; if (inside) toldIn.insert(ask); ++hits; }
            else {
              // (2026-12-18) The point meets the node of ONE vertex w on this curve that is no end of the edge and no
              // end of an arc of it. That the point IS w is not known (their boxes meet: no more), so "the edge
              // does not reach w" says nothing of the point yet. Proved instead as for a point that meets no node:
              // the curve is traced again with the node of w put where the point is (w's own place given up - the
              // arcs of this edge end in other nodes, they stay what they are). The point is on the edge exactly
              // when an arc of the edge is cut in two by it. Not traced: the point counts as on the edge.
              // docs/DESIGN.md, "表に無い点が、辺の弧に無い頂点の節とぶつかったとき".
              ++tbDeepListed()[4]; bool on = true;
              if (others == 1) { std::vector<SsiNode> ex2 = ex; int q = -1; for (size_t k = 0; k < ex2.size(); ++k) if (ex2[k].coord == other) q = q < 0 ? (int)k : -2;
                if (q >= 0) { SsiNode moved = mine; moved.coord = other; ex2[(size_t)q] = moved;
                  try { TbTick tick("check.deep.retrace"); const PatchIntersection now = retrace(T, e.si, e.sj, pr, o->a, o->b, ex2, opt); const Arcs A = arcsOf(now); on = false;
                    for (const TbStep& st : e.steps) if (st.a == o->a && st.b == o->b && remap(A, now, st).size() > 1) on = true; }
                  catch (const BoolError&) { on = true; } catch (const std::runtime_error&) { on = true; } } }
              if (on) { state[me] = 1; ++hits; } }
            told[ask] = {state[me], at[me]}; continue; }
          ex.push_back(mine);
          TbTick tick("check.deep.retrace"); PatchIntersection now; try { now = retrace(T, e.si, e.sj, pr, o->a, o->b, ex, opt); } catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { throw refuse(std::string("the points where two edges of a face could cross: ") + er.what()); }
          const Arcs A = arcsOf(now); bool onEdge = false;
          for (const TbStep& st : e.steps) if (st.a == o->a && st.b == o->b && remap(A, now, st).size() > 1) onEdge = true;
          if (onEdge) { ++hits; state[me] = 1; }
          told[ask] = {state[me], at[me]};
        }
        if (hits == 2 && state[0] == 2 && state[1] == 2 && at[0] == at[1]) continue;  // (their common vertex)
        // (Their common POINT, in two vertices of other triples of surfaces - where a ridge held as two halves ends, a
        //  face's two edges end in the vertices of the faces across them, with the ridge's auxiliary surface. The two
        //  vertices are one point P by the books (`same`: proved where the solid is made). P lies on the face's surface
        //  and on the other surface of either edge, and its parameters on the three patches - those of the one vertex
        //  and of the other - lie inside the box in which the point asked about is the ONLY common point of the three
        //  patches: the point is P, the end of both edges.)
        if (hits == 2 && state[0] == 2 && state[1] == 2 && at[0] != at[1] && tbSame(T, at[0]) == tbSame(T, at[1]) && in[0] && in[1]) continue;
        if (hits == 2 && std::getenv("GEONEL_TBDBG")) std::printf("dbg: deep: face on surface %d, edges %d (s %d %d, v %d %d) and %d (s %d %d, v %d %d), point of surfaces %d %d %d: states %d %d at %d %d\n", F.surf, X.edge, T.edges[(size_t)X.edge].si, T.edges[(size_t)X.edge].sj, T.edges[(size_t)X.edge].v0, T.edges[(size_t)X.edge].v1, Y.edge, T.edges[(size_t)Y.edge].si, T.edges[(size_t)Y.edge].sj, T.edges[(size_t)Y.edge].v0, T.edges[(size_t)Y.edge].v1, s[0], s[1], s[2], state[0], state[1], at[0], at[1]);
        if (hits == 2) throw refuse(state[0] == 1 && state[1] == 1 ? (together ? "two edges of two faces of one surface cross (the faces lie in one another)" : "two edges of one face cross away from their vertices") : (together ? "an edge of a face passes through a vertex of an edge of another face of its surface, or cannot be told apart from doing so" : "an edge of a face passes through a vertex of another edge of that face, or cannot be told apart from doing so"));
      }
    }
  }
  // ... and no edge of the one runs INSIDE the other: one point of every edge, strictly between its ends, is proved to
  // lie outside every other face of the surface. The edge meets no edge of that face but in a vertex of both (above),
  // so all of it between its ends lies outside. (Then the two faces have no point in common: a part of the surface in
  // both would be bounded by points of the edges of the one inside the other - there are none - or by vertices alone,
  // and a region of a surface that is bounded by finitely many points is the whole surface but for them: a face
  // without an edge. docs/DESIGN.md.)
  // The point: where the edge crosses a side of a patch (the other face is asked there as it is asked about its own
  // border: lineStatus); for an edge that crosses none, where it crosses a line u = c across its patch (the crossings
  // of the other face's edges with that line, and whether the line starts in the face: lineAcross, as pieceByLine).
  for (const auto& g : multi) for (size_t r : g) { const TbFace& F = *regions[r]; TbTick tick("check.overlap");
    const char* const inside = "two faces of one surface lie in one another (an edge of the one runs inside the other: a face that looks the wrong way is, by its edges, the rest of its surface)";
    for (const TbUse& u : F.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; bool done = false;
      for (const auto& kv : linesOf[r].at) { for (const LineNode& x : kv.second) { if (x.edge != u.edge) continue;
          for (size_t o : g) if (o != r && lineStatus(C, *regions[o], linesOf[o], kv.first[0], kv.first[1], kv.first[2], x.r)) throw refuse(inside);
          done = true; break; }
        if (done) break; }
      if (done) continue;
      std::string last = "no point of the edge to draw a line through";
      for (int pass = 0; pass < 4 && !done; ++pass) {  // (the lines of frameBySplit's grid through the edge's points; through its straight arcs; finer ones: fineLines; lines v = c)
        if (!((tbOverlapLines() >> pass) & 1)) continue;
        std::vector<LineCand> cands; if (pass == 0) lineCands(C, e.si, e.sj, e.steps, F.surf == e.si, cands); else if (pass == 1) lineCandsStraight(C, e.si, e.sj, e.steps, F.surf == e.si, cands); else fineLines(C, e, F.surf == e.si, cands, pass - 2);
        int tried = 0; std::set<std::pair<int, long long>> seenC;
        for (const LineCand& cd : cands) {
          const long long grid = std::llround(cd.u * 4096); if (pass < 2 && (grid < 64 || grid > 4032 || !seenC.insert({cd.patch, pass == 0 ? grid / 64 : grid}).second)) continue;
          if (++tried > 6) break;
          const double cD = pass < 2 ? (double)grid / 4096 : cd.u; const int p = cd.patch, ax = cd.ax; std::vector<LineNode> vF; if (!lineAcross(C, F, p, cD, vF, last, ax)) continue;
          const LineNode* mine = nullptr; for (const LineNode& x : vF) if (x.edge == u.edge) { mine = &x; break; }
          if (!mine) { last = "the line misses the edge"; continue; }
          bool all = true;
          for (size_t o : g) { if (o == r) continue; const TbFace& G = *regions[o]; std::vector<LineNode> vG; if (!lineAcross(C, G, p, cD, vG, last, ax)) { all = false; break; }
            const bool base = lineStatus(C, G, linesOf[o], p, 1 - ax, 0, Iv{cD, cD});  // (the point of the side v = 0 - of the side u = 0 - where the line starts)
            if (!vG.empty() && vG.front().up == base) throw refuse("a line across a patch starts on another side of the face than the side of the patch it starts on (the rings do not bound a region)");
            int below = -1; bool apart = true;
            for (size_t k = 0; k < vG.size(); ++k) { if (ivBelow(vG[k].r, mine->r)) below = (int)k; else if (!ivBelow(mine->r, vG[k].r)) apart = false; }
            if (!apart) { last = "the edge crosses the line closer to an edge of the other face than can be told apart"; all = false; break; }
            if (below >= 0 ? vG[(size_t)below].up : base) throw refuse(inside); }
          if (all) { done = true; break; }
        }
      }
      if (!done && std::getenv("GEONEL_TBDBG")) { const TbPair& pr = C.pair(e.si, e.sj); const size_t base = F.surf == e.si ? 0 : 2; std::fprintf(stderr, "dbg: overlap: face on surface %d (%zu patches), edge %d (surfaces %d %d, closed %d, %zu steps):", F.surf, T.surfaces[(size_t)F.surf].size(), u.edge, e.si, e.sj, (int)e.closed, e.steps.size());
        for (const TbStep& st : e.steps) { const auto sm = arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C.A(e.si, e.sj, st.a, st.b), st.n0, st.n1); std::fprintf(stderr, " [patch %d, %zu points: (%.6f %.6f) .. (%.6f %.6f)]", F.surf == e.si ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b], sm.size(), sm.front()[base], sm.front()[base + 1], sm.back()[base], sm.back()[base + 1]); }
        std::fprintf(stderr, " last: %s%c", last.c_str(), 10); }
      if (!done) throw refuse("two faces of one surface: that an edge of the one does not run inside the other is not told by a side of a patch nor by a line across one: " + last);
    }
  }
  // A face that is the only one of a surface without a border passes through no other face.
  if (tbCrossScope() == 1 || tbCrossScope() == 3 || (tbCrossScope() == 2 && tbFromFileDepth() > 0)) crossCheck(T, regions, opt);
}

// Every face of T that is several connected parts of its surface - the cap of a cut through two legs, the wall of a
// cylinder with a groove round it, a plate with an island in a hole - is held as one face for each part: an outer
// ring with its holes, or what the net of the sides of the patches joins (tb_detail::faceRings, innerRings: which
// rings bound one part is proved there, with lines across the patches and the crossings of the sides - no tolerance).
// The edges, the vertices and the sides of the edges stay as they are: the solid is the same set of points, and so
// is every part. A face whose parts are not told (a ring through which no line across the patch tells) is left as it
// is - tbCheck then refuses it or not, as it did. Nothing is done where the edges of a face do not close up at a
// vertex (tbCheck refuses that). Returns how many faces there are more.
// The parts of one face are put where the face was, in the order in which the STEP writer writes them (below), each with its
// edges in the order they had; `whole` names the face they were and `place` where each edge was in it (TbFace,
// tbJoinRegions: the parts put together again are the face as it was, edge for edge).
inline size_t tbSplitRegions(TbSolid& T, const SsiOptions& opt = SsiOptions()) {
  using namespace tb_detail; TbTick tick("split.regions");
  for (const TbFace& F : T.faces) { std::map<int, std::array<int, 2>> deg;
    for (const TbUse& u : F.uses) { if (u.edge < 0 || u.edge >= (int)T.edges.size()) return 0; const TbEdge& e = T.edges[(size_t)u.edge]; if (e.closed) continue; if (F.surf != e.si && F.surf != e.sj) return 0; const int r = runs(T, F, u); ++deg[tbSame(T, r > 0 ? e.v0 : e.v1)][0]; ++deg[tbSame(T, r > 0 ? e.v1 : e.v0)][1]; }
    for (const auto& kv : deg) if (kv.second[0] != 1 || kv.second[1] != 1) return 0; }
  int next = 0; for (const TbFace& F : T.faces) next = std::max(next, F.whole + 1);
  Ctx C(T); C.opt = opt; std::vector<TbFace> out; out.reserve(T.faces.size()); size_t more = 0;
  for (const TbFace& F : T.faces) {
    const std::vector<std::vector<size_t>> rings = ringsOfFace(T, F); if (rings.size() < 2) { out.push_back(F); continue; }
    ++tbSplitAsked()[0]; std::vector<int> part;
    bool flatByLines = false;
    try { FaceLines L = faceLines(C, F); if (L.at.empty()) { faceRings(C, F, false, &part); flatByLines = true; } else innerRings(C, F, L, &part); }
    catch (const BoolError& e) { if (e.stage == "internal") throw; ++tbSplitAsked()[3]; ++tbSplitWhy()[std::string(e.what()).substr(0, 200)]; if (std::getenv("GEONEL_TB_SPLITDBG")) std::fprintf(stderr, "split: a face of %zu rings on surface %d not told: %s\n", rings.size(), F.surf, e.what()); out.push_back(F); continue; }
    catch (const std::runtime_error& e) { ++tbSplitAsked()[3]; ++tbSplitWhy()[std::string(e.what()).substr(0, 200)]; if (std::getenv("GEONEL_TB_SPLITDBG")) std::fprintf(stderr, "split: a face of %zu rings on surface %d not told: %s\n", rings.size(), F.surf, e.what()); out.push_back(F); continue; }
    if (part.size() != rings.size()) throw BoolError("internal", "trimmed B-rep: the parts of a face, not one for every ring");
    std::vector<int> partOfUse(F.uses.size(), -1); for (size_t r = 0; r < rings.size(); ++r) for (size_t k : rings[r]) partOfUse[k] = part[r];
    std::vector<int> order; for (int p : partOfUse) if (std::find(order.begin(), order.end(), p) == order.end()) order.push_back(p);  // (the parts, by the first of their edges)
    if (order.size() < 2) { out.push_back(F); continue; }
    // The order of the parts is the order in which the STEP writer (tb_step_out.hpp) has always written the parts of a
    // face: the rings counted with the closed edges first, then the others by the first of their edges; a flat face's
    // parts by their outer rings, the parts of any other face by the first of their rings. (So a file written of the
    // solid is, byte for byte, the file that was written while the face was one. Nothing else hangs on the order.)
    { const size_t nu = F.uses.size(); auto keyOfRing = [&](size_t r) { const bool closed = rings[r].size() == 1 && T.edges[(size_t)F.uses[rings[r][0]].edge].closed; return (closed ? 0 : nu) + rings[r][0]; };
      const std::vector<BezierPatch>& S = T.surfaces[(size_t)F.surf]; const bool flatFace = flatByLines && S.size() == 1 && flatPatch(S[0]).flat;
      std::map<int, size_t> key; for (size_t r = 0; r < rings.size(); ++r) { const size_t k = keyOfRing(r); const auto it = key.find(part[r]); if (it == key.end()) key[part[r]] = k; else if (k < it->second) it->second = k; }
      if (flatFace) for (auto& kv : key) if (kv.first >= 0 && (size_t)kv.first < rings.size()) kv.second = keyOfRing((size_t)kv.first);
      std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return key[a] < key[b]; }); }
    const bool placed = F.whole >= 0 && F.place.size() == F.uses.size(); const int id = F.whole >= 0 ? F.whole : next++;  // (a part of a face that is itself several parts: they stay parts of that face)
    for (int p : order) { TbFace G; G.surf = F.surf; G.sign = F.sign; G.whole = id; for (size_t k = 0; k < F.uses.size(); ++k) if (partOfUse[k] == p) { G.uses.push_back(F.uses[k]); G.place.push_back(placed ? F.place[k] : (int)k); } out.push_back(std::move(G)); }
    ++tbSplitAsked()[1]; tbSplitAsked()[2] += (long long)order.size(); more += order.size() - 1;
  }
  T.faces = std::move(out); return more;
}
// The faces that tbSplitRegions made of one face (TbFace::whole), as that one face again - at the place of the first of
// them, their edges one after the other. false, and `out` left alone: there are none. (For the operations, which take
// a solid as they made it before 2026-12-19 - a face in as many parts as it likes - and give every part a face of its
// own only at their end. The number is a note, not a proof: faces with one number on different surfaces or with
// different signs are left as they are, and what an operation makes of the faces put together is proved by tbCheck
// like everything else.)
inline bool tbJoinRegions(const TbSolid& T, TbSolid& out) {
  bool any = false; for (const TbFace& F : T.faces) if (F.whole >= 0) any = true; if (!any) return false;
  std::vector<TbFace> faces; std::map<std::array<int, 3>, size_t> at; std::vector<char> placed;
  for (const TbFace& F : T.faces) {
    if (F.whole < 0) { faces.push_back(F); placed.push_back(0); continue; }
    const bool ok = F.place.size() == F.uses.size(); const auto it = at.find({F.whole, F.surf, F.sign});
    if (it == at.end()) { at[{F.whole, F.surf, F.sign}] = faces.size(); faces.push_back(F); faces.back().whole = -1; placed.push_back(ok ? 1 : 0); if (!ok) faces.back().place.clear(); continue; }
    TbFace& J = faces[it->second]; J.uses.insert(J.uses.end(), F.uses.begin(), F.uses.end());
    if (ok && placed[it->second]) J.place.insert(J.place.end(), F.place.begin(), F.place.end()); else { placed[it->second] = 0; J.place.clear(); }
  }
  for (size_t f = 0; f < faces.size(); ++f) { TbFace& J = faces[f]; if (!placed[f]) continue;  // (the edges in the order they had in the one face)
    std::vector<size_t> ix(J.uses.size()); for (size_t k = 0; k < ix.size(); ++k) ix[k] = k; std::stable_sort(ix.begin(), ix.end(), [&](size_t a, size_t b) { return J.place[a] < J.place[b]; });
    std::vector<TbUse> us; us.reserve(ix.size()); for (size_t k : ix) us.push_back(J.uses[k]); J.uses = std::move(us); J.place.clear(); }
  out = T; out.faces = std::move(faces); return true;
}
// What an operation ends with: every connected part of a face a face of its own (tbRegionSplit), and the solid proved.
inline void tbFinish(TbSolid& R, const SsiOptions& opt) { if (tbRegionSplit()) tbSplitRegions(R, opt); tbCheck(R, opt, true); }

// The volume, three ways (doubles; a check). Each of the three is the flux of one coordinate through all faces.
namespace tb_detail { inline TbVolume tbVolumeIn(Ctx& C); }
inline TbVolume tbVolume(const TbSolid& T) { tb_detail::Ctx C(T); return tb_detail::tbVolumeIn(C); }
inline TbVolume tb_detail::tbVolumeIn(Ctx& C) {
  const TbSolid& T = C.T; TbVolume V;
  double o[3] = {0, 0, 0};
  for (const auto& S : T.surfaces) if (!S.empty()) { for (int k = 0; k < 3; ++k) o[k] = S[0].h[0][k].toDouble() / S[0].h[0][3].toDouble(); break; }
  // (the flux through the part of a face along one of its edges)
  auto alongEdge = [&](const TbFace& F, const TbUse& u) {
      const TbEdge& e = T.edges[(size_t)u.edge]; const TbPair& pr = C.pair(e.si, e.sj); const bool first = F.surf == e.si; const int base = first ? 0 : 2, r = runs(T, F, u);
      for (const TbStep& st : e.steps) {
        const PairD pq{&C.D(e.si, pr.pa[(size_t)st.a]), &C.D(e.sj, pr.pb[(size_t)st.b])}; const PatchD& own = first ? *pq.P : *pq.Q_;
        const std::vector<std::array<double, 4>> pts = dense(pq, arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C.A(e.si, e.sj, st.a, st.b), st.n0, st.n1), 0.02);
        for (size_t k = 0; k + 1 < pts.size(); ++k) {
          int fix = 0; double len = 0; for (int c = 0; c < 4; ++c) { const double d = std::fabs(pts[k + 1][(size_t)c] - pts[k][(size_t)c]); if (d > len) { len = d; fix = c; } }
          if (!(len > 0)) continue;
          const double dfix = pts[k + 1][(size_t)fix] - pts[k][(size_t)fix];
          for (const auto& g : nsolid_detail::gauss()) {
            std::array<double, 4> y; for (int c = 0; c < 4; ++c) y[(size_t)c] = pts[k][(size_t)c] + (pts[k + 1][(size_t)c] - pts[k][(size_t)c]) * g.first;
            newton(pq, y, fix); double Tg[4]; tangentD(pq, y, Tg); if (!(std::fabs(Tg[fix]) > 0)) continue;
            double P[3]; fluxBelow(own, y[(size_t)base], y[(size_t)base + 1], o, P);
            const double dudt = Tg[base] / Tg[fix] * dfix;  // du along the arc, per unit of the Gauss parameter
            for (int c = 0; c < 3; ++c) V.v[c] += r * (-P[c]) * dudt * g.second;
          }
        }
      }
  };
  // (the pieces of the side v = 1 of patch p that lie in the face, and the flux below them)
  auto sideIn = [&](const TbFace& F, FaceLines& L, int p, std::vector<std::pair<double, double>>& in) {
      const auto it = L.at.find({p, 1, 1});
      if (it == L.at.end()) { if (lineStatus(C, F, L, p, 1, 1, Iv{0.5, 0.5})) in.push_back({0.0, 1.0}); }
      else { const std::vector<LineNode>& v = it->second; auto m = [](const LineNode& x) { return 0.5 * (x.r.lo + x.r.hi); };
        if (!v[0].up) in.push_back({0.0, m(v[0])});
        for (size_t k = 0; k < v.size(); ++k) if (v[k].up) in.push_back({m(v[k]), k + 1 < v.size() ? m(v[k + 1]) : 1.0}); }
  };
  auto belowSide = [&](const TbFace& F, int p, const std::vector<std::pair<double, double>>& in) {
      const PatchD& D = C.D(F.surf, p);
      for (const auto& ab : in) { const int cut = std::max(1, (int)std::ceil((ab.second - ab.first) * 8));
        for (int q = 0; q < cut; ++q) for (const auto& g : nsolid_detail::gauss()) { const double u = ab.first + (ab.second - ab.first) * (q + g.first) / cut; double P[3]; fluxBelow(D, u, 1.0, o, P); for (int c = 0; c < 3; ++c) V.v[c] += F.sign * P[c] * g.second * (ab.second - ab.first) / cut; } }
  };
  for (size_t f = 0; f < T.faces.size();) {
    const TbFace& F = T.faces[f]; const int nP = (int)T.surfaces[(size_t)F.surf].size();
    // The faces that were ONE face of several parts (TbFace::whole, tbSplitRegions; they stand one after the other):
    // their terms are summed in the order they had in that one face - the edges by their place in it, the pieces of
    // every side by where they lie along it. Every term is that of the face it belongs to NOW (its own edges, where
    // its own sides are in it): the sum is the same number as before the face was held in parts, to the last bit,
    // exactly when the parts are that face - and the solid's volume whichever way.
    size_t g = f + 1; if (F.whole >= 0 && F.place.size() == F.uses.size()) while (g < T.faces.size() && T.faces[g].whole == F.whole && T.faces[g].surf == F.surf && T.faces[g].sign == F.sign && T.faces[g].place.size() == T.faces[g].uses.size()) ++g;
    if (g == f + 1) {
      FaceLines L = faceLines(C, F);
      for (const TbUse& u : F.uses) alongEdge(F, u);
      // the sides v = 1 of the patches, where they lie in the face
      for (int p = 0; p < nP; ++p) { std::vector<std::pair<double, double>> in; sideIn(F, L, p, in); belowSide(F, p, in); }
    } else {
      std::vector<FaceLines> Ls; std::vector<std::array<size_t, 2>> us;  // (face, use)
      for (size_t h = f; h < g; ++h) { Ls.push_back(faceLines(C, T.faces[h])); for (size_t k = 0; k < T.faces[h].uses.size(); ++k) us.push_back({h, k}); }
      std::stable_sort(us.begin(), us.end(), [&](const std::array<size_t, 2>& a, const std::array<size_t, 2>& b) { return T.faces[a[0]].place[a[1]] < T.faces[b[0]].place[b[1]]; });
      for (const auto& x : us) alongEdge(T.faces[x[0]], T.faces[x[0]].uses[x[1]]);
      for (int p = 0; p < nP; ++p) { std::vector<std::pair<double, double>> in; for (size_t h = f; h < g; ++h) sideIn(T.faces[h], Ls[h - f], p, in);
        std::stable_sort(in.begin(), in.end(), [](const std::pair<double, double>& a, const std::pair<double, double>& b) { return a.first < b.first; }); belowSide(F, p, in); }
    }
    f = g;
  }
  return V;
}

namespace tb_detail {
// (for the measurements only: what kind of surface a list of patches looks like - a plane, a rational surface of degree
// 2 x 1 (cylinder, cone) or 2 x 2 (sphere, torus), or any other (a free-form surface, with its degrees))
inline std::string surfaceKind(const std::vector<BezierPatch>& S) {
  if (S.empty()) return "none"; if (S.size() == 1 && flatPatch(S[0]).flat) return "plane";
  const BezierPatch& B = S[0]; bool rat = false; for (const BezierPatch& b : S) for (const H4& c : b.h) if (c[3] != b.h[0][3]) rat = true;
  const int lo = std::min(B.du, B.dv), hi = std::max(B.du, B.dv);
  if (rat && hi == 2 && lo == 1) return "quadric21"; if (rat && hi == 2 && lo == 2) return "quadric22";
  return std::string(rat ? "ratfree" : "free") + std::to_string(B.du) + "x" + std::to_string(B.dv);
}
}
// A B-rep from its description. Throws BoolError("unsupported") with the reason where it cannot be built and proved.
// volumeOut: the volume of the solid as tbVolume gives it (it is measured here anyway: who wants it need not measure again).
// (tbBuildParts: the books of a description as tbBuild makes them - the vertices, the curves, the edges put on them -
//  WITHOUT the checks and without the volume: NOT a solid. For tbBuild, and for the tests that ask what tbCheck says of
//  a description that tbBuild refuses (a face that crosses itself). Nothing else may take what it returns for a solid.)
namespace tb_detail { inline TbSolid tbBuildParts(const TbSpec& spec, const SsiOptions& opt, std::vector<int>* edgeMap, TbTriples& triples); }
inline TbSolid tbBuild(const TbSpec& spec, const SsiOptions& opt = SsiOptions(), std::vector<int>* edgeMap = nullptr, TbVolume* volumeOut = nullptr) {  // edgeMap: for every edge of the description, its number in the solid
  using namespace tb_detail; TbTick tickBuild("build"); TbTriples triples; const TbSolid T = tbBuildParts(spec, opt, edgeMap, triples);
  // (checked and measured with one book of what is found on the way: where a face lies that crosses no side of a
  //  patch - frameBySplit, a search of its own for every such face - is asked by both)
  Ctx C3(T); C3.keepSplit = tbShortcuts(); tbCheckIn(C3, opt, true, tbShortcuts() ? &triples : nullptr);
  TbTick tickVol("build.volume"); C3.opt = SsiOptions();  // (tbVolume asks with the options as they come)
  const TbVolume vol = tbVolumeIn(C3);
  if (!(vol.mean() > 0)) throw refuse("the faces look into the solid (its volume is not positive)");
  if (volumeOut) *volumeOut = vol;
  return T;
}
inline TbSolid tb_detail::tbBuildParts(const TbSpec& spec, const SsiOptions& opt, std::vector<int>* edgeMap, TbTriples& triples) {
  TbSolid T; T.surfaces = spec.surfaces;
  for (const auto& f : spec.faces) { if (f.first < 0 || f.first >= (int)T.surfaces.size() || (f.second != 1 && f.second != -1)) throw BoolError("input", "trimmed B-rep: a face on a surface that is none"); TbFace F; F.surf = f.first; F.sign = f.second; T.faces.push_back(F); }
  Ctx C(T);
  auto wrap = [](const std::runtime_error& e, const char* what) { return refuse(std::string(what) + ": " + e.what()); };
  // the boxes of the patches (doubles, widened): a sieve
  std::vector<std::vector<std::array<double, 6>>> box(T.surfaces.size());
  for (size_t s = 0; s < T.surfaces.size(); ++s) for (const BezierPatch& bp : T.surfaces[s]) {
    std::array<double, 6> bx{1e300, 1e300, 1e300, -1e300, -1e300, -1e300};
    for (const H4& c : bp.h) { const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { const double x = c[k].toDouble() / w; bx[(size_t)k] = std::min(bx[(size_t)k], x); bx[(size_t)k + 3] = std::max(bx[(size_t)k + 3], x); } }
    box[s].push_back(bx);
  }
  auto nearBox = [&](int s, int p, const std::array<double, 3>& x, double pad) { const auto& b = box[(size_t)s][(size_t)p]; for (int k = 0; k < 3; ++k) if (x[(size_t)k] < b[(size_t)k] - pad || x[(size_t)k] > b[(size_t)k + 3] + pad) return false; return true; };
  // ---- the vertices: the point of the three surfaces of the edges that end there
  std::vector<std::set<int>> surfAt(spec.verts.size());
  auto surfB = [&](const TbSpecEdge& e) { return e.aux >= 0 ? e.aux : T.faces[(size_t)e.f1].surf; };  // (the second surface of an edge: of its second face, or the auxiliary surface of one half of a tangent edge)
  for (const TbSpecEdge& e : spec.edges) {
    if (e.f0 < 0 || e.f0 >= (int)T.faces.size() || (e.aux < 0 ? (e.f1 < 0 || e.f1 >= (int)T.faces.size()) : e.aux >= (int)T.surfaces.size()) || (e.v0 < 0) != (e.v1 < 0)) throw BoolError("input", "trimmed B-rep: an edge without its faces, or with one end");
    if (T.faces[(size_t)e.f0].surf == surfB(e)) throw refuse("an edge between two faces of one surface (not an intersection curve)");
    for (int v : {e.v0, e.v1}) if (v >= 0) { if (v >= (int)spec.verts.size()) throw BoolError("input", "trimmed B-rep: an edge to a vertex that is none"); surfAt[(size_t)v].insert(T.faces[(size_t)e.f0].surf); surfAt[(size_t)v].insert(surfB(e)); }
  }
  if (!spec.triples.empty()) {
    if (spec.triples.size() != spec.verts.size()) throw BoolError("input", "trimmed B-rep: the list of the three surfaces of the vertices");
    for (size_t v = 0; v < spec.verts.size(); ++v) { const auto& t = spec.triples[v]; if (t[0] < 0 || surfAt[v].empty()) continue;
      for (int s : t) if (s < 0 || s >= (int)T.surfaces.size()) throw BoolError("input", "trimmed B-rep: a vertex of a surface that is none");
      for (int s : surfAt[v]) if (s != t[0] && s != t[1] && s != t[2]) throw BoolError("input", "trimmed B-rep: an edge ends in a vertex of three other surfaces");
      surfAt[v] = std::set<int>(t.begin(), t.end()); }
  }
  // ---- a vertex of four or more surfaces (a corner). Its vertices - points of three of its surfaces each, all of
  // them one point, which is proved (cornerCheck) - are: (1) for every face there, the point of its own surface and the
  // other surfaces of its two edges that end there (the corner of the face: what tbCheck looks for where it asks
  // whether two edges of a face cross) - unless those three are planes round one line (the two edges then run on
  // along one line, and tbCheck tells them apart along it); (2) for every edge that ends there, a vertex of its two
  // surfaces and a third one that crosses it: one of (1) where there is one, or the first other surface of the corner
  // that gives a point. An edge ends in ONE vertex (two vertices at one point cannot be put on one curve): onlyOn.
  struct CornerPlan { std::vector<std::array<int, 3>> triples; std::vector<std::pair<int, int>> pairs; std::map<std::pair<int, int>, int> ofPair; std::map<std::array<int, 3>, int> made; std::vector<int> vertex; };
  std::map<size_t, CornerPlan> plans;
  auto planesRoundALine = [&](const std::array<int, 3>& t) {  // three planes whose normals lie in one plane (exact)
    FlatPatch f[3]; for (int k = 0; k < 3; ++k) { if (T.surfaces[(size_t)t[(size_t)k]].size() != 1) return false; f[k] = flatPatch(T.surfaces[(size_t)t[(size_t)k]][0]); if (!f[k].flat) return false; }
    return dot(f[0].n, cross(f[1].n, f[2].n)).sign() == 0; };
  for (size_t v = 0; v < spec.verts.size(); ++v) {
    if (surfAt[v].size() < 4) continue;
    CornerPlan pl; std::map<int, std::vector<int>> othersOf;  // per face: the other surfaces of its edges here
    for (const TbSpecEdge& e : spec.edges) {
      if (e.v0 != (int)v && e.v1 != (int)v) continue;
      if (e.aux >= 0) throw refuse("a vertex where " + std::to_string(surfAt[v].size()) + " surfaces meet at the end of a tangent edge (not yet)");
      if (e.v0 == e.v1) throw refuse("an edge from a vertex of four or more surfaces round to itself (not yet)");
      const int sa = T.faces[(size_t)e.f0].surf, sb = T.faces[(size_t)e.f1].surf; othersOf[e.f0].push_back(sb); othersOf[e.f1].push_back(sa);
      const std::pair<int, int> key{std::min(sa, sb), std::max(sa, sb)}; if (std::find(pl.pairs.begin(), pl.pairs.end(), key) == pl.pairs.end()) pl.pairs.push_back(key);
    }
    for (const auto& kv : othersOf) {
      const int sf = T.faces[(size_t)kv.first].surf;
      if (kv.second.size() != 2) throw refuse("a vertex where " + std::to_string(surfAt[v].size()) + " surfaces meet: a face with " + std::to_string(kv.second.size()) + " edges that end there (two are asked)");
      if (kv.second[0] == kv.second[1]) continue;  // (both edges to one other surface - two faces of that surface meet in this point: the edges run on along one curve)
      std::array<int, 3> t{sf, kv.second[0], kv.second[1]}; std::sort(t.begin(), t.end());
      if (!planesRoundALine(t) && std::find(pl.triples.begin(), pl.triples.end(), t) == pl.triples.end()) pl.triples.push_back(t);
    }
    plans.emplace(v, std::move(pl));
  }
  // ---- the corners: the exact point (given, or the point of three flat surfaces among them)
  auto cornerAt = [&](size_t v) {
    TbCorner K; K.surfaces.assign(surfAt[v].begin(), surfAt[v].end());
    const std::string pre = "a vertex where " + std::to_string(K.surfaces.size()) + " surfaces meet: ";
    std::vector<FlatPatch> fl; for (int s : K.surfaces) fl.push_back(T.surfaces[(size_t)s].size() == 1 ? flatPatch(T.surfaces[(size_t)s][0]) : FlatPatch());
    const auto given = spec.points.find((int)v); bool have = given != spec.points.end(); if (have) K.X = given->second;
    for (size_t a = 0; a < fl.size() && !have; ++a) for (size_t b = a + 1; b < fl.size() && !have; ++b) for (size_t c = b + 1; c < fl.size() && !have; ++c) {
      if (!fl[a].flat || !fl[b].flat || !fl[c].flat) continue; const Q det = dot(fl[a].n, cross(fl[b].n, fl[c].n)); if (det.sign() == 0) continue;
      K.X = (cross(fl[b].n, fl[c].n) * fl[a].d + cross(fl[c].n, fl[a].n) * fl[b].d + cross(fl[a].n, fl[b].n) * fl[c].d) * (Q(1) / det); have = true; }
    if (!have) throw refuse(pre + "no three flat surfaces in general position among them, and no exact point is given (curved surfaces through one point: not yet)");
    for (size_t a = 0; a < fl.size(); ++a) if (fl[a].flat && dot(fl[a].n, K.X) != fl[a].d) {
      char buf[96]; std::snprintf(buf, sizeof buf, " (a plane misses the point of the others by %.3g)", std::fabs((dot(fl[a].n, K.X) - fl[a].d).toDouble()) / std::sqrt(dot(fl[a].n, fl[a].n).toDouble()));
      throw refuse(pre + "the surfaces do not pass through one point" + buf); }
    return K;
  };
  // (Whether a corner has such a point, and whether its planes pass through it, depends on the surfaces alone - not
  //  on the vertices, which are searched for next and can take minutes. A corner that will be refused for its point
  //  is refused here, with the same words.)
  if (tbShortcuts() && tbShortcutOrder()) for (const auto& kv : plans) cornerAt(kv.first);
  if (tbShortcuts() && tbShortcutOrder()) for (size_t v = 0; v < spec.verts.size(); ++v) if (!surfAt[v].empty() && !plans.count(v) && surfAt[v].size() != 3) throw refuse("a vertex where " + std::to_string(surfAt[v].size()) + " surfaces meet (three are asked: a point of three surfaces in general position)");
  std::vector<int> vertexOf(spec.verts.size(), -1);
  std::map<int, std::set<std::pair<int, int>>> onlyOn;  // a vertex at a corner: the curves it is a point of (none but those of the edges that end in it)
  // the point of the surfaces s (three, rising) at the place of vertex v of the description: proved, with its sign
  // (all the common points of three patches, as found for a vertex: two vertices on the same three patches ask once,
  //  and tbCheck, which asks for the same points where it proves that two edges of a face do not cross, is given them)
  const bool crop = !spec.touch.empty();
  std::set<std::array<int, 6>> spent;  // (three patches whose search ran out of its budget once: it would again - the same search)
  auto pointAt = [&](size_t v, const std::vector<int>& s) {
    std::vector<TbVertex> hits;
    for (int p0 = 0; p0 < (int)T.surfaces[(size_t)s[0]].size(); ++p0) { if (!nearBox(s[0], p0, spec.verts[v], spec.tol)) continue;
      for (int p1 = 0; p1 < (int)T.surfaces[(size_t)s[1]].size(); ++p1) { if (!nearBox(s[1], p1, spec.verts[v], spec.tol)) continue;
        for (int p2 = 0; p2 < (int)T.surfaces[(size_t)s[2]].size(); ++p2) { if (!nearBox(s[2], p2, spec.verts[v], spec.tol)) continue;
          std::vector<TriplePoint> tp; TbTick tick("build.vertex.triple");
          const std::array<int, 6> key{s[0], s[1], s[2], p0, p1, p2}; const bool rising = s[0] < s[1] && s[1] < s[2]; const auto had = rising ? triples.find(key) : triples.end();
          if (had != triples.end() && tbShortcuts()) tp = had->second; else
          try {
            if (tbShortcuts() && rising && spent.count(key)) { TbTick again("build.vertex.spent"); throw std::runtime_error("the common points of three patches: the search ran out of its budget"); }
            tp = triplePointsFor(crop, T.surfaces[(size_t)s[0]][(size_t)p0], T.surfaces[(size_t)s[1]][(size_t)p1], T.surfaces[(size_t)s[2]][(size_t)p2], opt); if (rising) triples.emplace(key, tp); }
          catch (const BoolError&) { throw; }
          catch (const std::runtime_error& e) {
            if (rising && std::string(e.what()).find("ran out of its budget") != std::string::npos) spent.insert(key);
            // (a small surface and two large ones - a narrow rounding between wide faces: the search over the whole
            // patches runs out of its budget. Then the points near the given place only: of the part of every patch
            // round its point nearest to that place. A common point there is a common point of the three surfaces.)
            if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: vertex %zu (%.9g %.9g %.9g) of surfaces %d %d %d, patches %d %d %d: %s\n", v, spec.verts[v][0], spec.verts[v][1], spec.verts[v][2], s[0], s[1], s[2], p0, p1, p2, e.what());
            if (std::string(e.what()).find("ran out of its budget") == std::string::npos) throw wrap(e, "a vertex");
            const int ss[3] = {s[0], s[1], s[2]}, pp[3] = {p0, p1, p2};
            try { tp = triplePointsNear(C, ss, pp, spec.verts[v], opt); } catch (const BoolError&) { throw; } catch (const std::runtime_error& e2) { throw wrap(e2, "a vertex"); }
          }
          for (const TriplePoint& t : tp) { TbVertex V; V.s[0] = s[0]; V.s[1] = s[1]; V.s[2] = s[2]; V.p[0] = p0; V.p[1] = p1; V.p[2] = p2; V.pt = t;
            const std::array<double, 3> X = pointOf(C, V); double d = 0; for (int k = 0; k < 3; ++k) d += (X[(size_t)k] - spec.verts[v][(size_t)k]) * (X[(size_t)k] - spec.verts[v][(size_t)k]);
            if (std::sqrt(d) <= spec.tol) hits.push_back(V); }
        } } }
    if (hits.size() != 1) throw refuse(hits.empty() ? "a vertex: the three surfaces have no common point there" : "a vertex: the three surfaces have more than one common point there");
    hits[0].det = vertexDet(C, hits[0]); return hits[0];
  };
  std::unique_ptr<TbTick> tickStage(new TbTick("build.vertices"));
  for (size_t v = 0; v < spec.verts.size(); ++v) {
    if (surfAt[v].empty()) continue;
    const auto plan = plans.find(v);
    if (plan == plans.end()) {
      if (surfAt[v].size() != 3) throw refuse("a vertex where " + std::to_string(surfAt[v].size()) + " surfaces meet (three are asked: a point of three surfaces in general position)");
      const TbVertex V = pointAt(v, std::vector<int>(surfAt[v].begin(), surfAt[v].end())); vertexOf[v] = (int)T.vertices.size(); T.vertices.push_back(V); continue;
    }
    CornerPlan& pl = plan->second;
    auto make = [&](const std::array<int, 3>& t) { const TbVertex V = pointAt(v, std::vector<int>(t.begin(), t.end())); pl.made[t] = (int)T.vertices.size(); pl.vertex.push_back((int)T.vertices.size()); T.vertices.push_back(V); return pl.made[t]; };
    for (const auto& t : pl.triples) make(t);
    for (const auto& pr2 : pl.pairs) {
      int got = -1;
      for (const auto& t : pl.triples) if (got < 0 && std::find(t.begin(), t.end(), pr2.first) != t.end() && std::find(t.begin(), t.end(), pr2.second) != t.end()) got = pl.made.at(t);
      std::string last = "none of the other surfaces there";
      for (int z : surfAt[v]) { if (got >= 0) break; if (z == pr2.first || z == pr2.second) continue;
        std::array<int, 3> t{pr2.first, pr2.second, z}; std::sort(t.begin(), t.end()); if (planesRoundALine(t)) continue;
        const auto had = pl.made.find(t); if (had != pl.made.end()) { got = had->second; break; }
        try { got = make(t); } catch (const BoolError& e) { if (e.stage == "internal") throw; last = e.what(); } }
      if (got < 0) throw refuse("a vertex where " + std::to_string(surfAt[v].size()) + " surfaces meet: an edge that ends there is crossed by no third surface of the vertex in a point that can be proved (" + last + ")");
      pl.ofPair[pr2] = got; onlyOn[got];
    }
    for (int w : pl.vertex) onlyOn[w];
    for (const auto& kv : pl.ofPair) onlyOn[kv.second].insert(kv.first);
  }
  // (the vertex an edge of the description ends in)
  auto endOf = [&](const TbSpecEdge& e, int v) { const auto plan = plans.find((size_t)v); if (plan == plans.end()) return vertexOf[(size_t)v];
    const int sa = T.faces[(size_t)e.f0].surf, sb = T.faces[(size_t)e.f1].surf; return plan->second.ofPair.at({std::min(sa, sb), std::max(sa, sb)}); };
  for (auto& kv : plans) { TbCorner K = cornerAt(kv.first); K.vertices = kv.second.vertex;
    T.corners.push_back(std::move(K));
  }
  // ---- the vertices that are one point (as the description says - proved by whoever made it -, and those of a corner)
  if (!spec.same.empty() || !T.corners.empty()) {
    if (!spec.same.empty() && spec.same.size() != spec.verts.size()) throw BoolError("input", "trimmed B-rep: the list of vertices that are one point");
    std::vector<int> cls(T.vertices.size()); for (size_t v = 0; v < cls.size(); ++v) cls[v] = (int)v;
    std::function<int(int)> top = [&](int x) { return cls[(size_t)x] == x ? x : cls[(size_t)x] = top(cls[(size_t)x]); };
    for (size_t v = 0; v < spec.same.size(); ++v) { const int w = spec.same[v]; if (w < 0 || w >= (int)spec.verts.size() || vertexOf[v] < 0 || vertexOf[(size_t)w] < 0) continue; const int a = top(vertexOf[v]), b = top(vertexOf[(size_t)w]); if (a != b) cls[(size_t)std::max(a, b)] = std::min(a, b); }
    for (const TbCorner& K : T.corners) for (int w : K.vertices) { const int a = top(K.vertices[0]), b = top(w); if (a != b) cls[(size_t)std::max(a, b)] = std::min(a, b); }  // (the vertices of a corner: one point - proved by tbCheck, cornerCheck)
    T.same.resize(cls.size()); for (size_t v = 0; v < cls.size(); ++v) T.same[v] = top((int)v);
    // (The end of a tangent edge - two or more vertices at one point, of different triples of surfaces: each is a point
    //  of the curves of the edges that end in it, and of no other curve. Where the auxiliary surface of the tangent
    //  edge carries a face too - a plane put together with a face's plane, tb_flush.hpp - an edge of that face may
    //  pass through the point: two vertices at one place could not be put on its curve, and it needs neither.)
    if (!spec.same.empty()) { std::vector<int> many(cls.size(), 0); for (size_t v = 0; v < cls.size(); ++v) ++many[(size_t)T.same[v]];
      std::map<int, std::set<std::pair<int, int>>> ends;
      for (const TbSpecEdge& e : spec.edges) { const int a = T.faces[(size_t)e.f0].surf, b = surfB(e); for (int v : {e.v0, e.v1}) { if (v < 0 || plans.count((size_t)v)) continue; const int tv = vertexOf[(size_t)v]; if (tv >= 0 && many[(size_t)T.same[(size_t)tv]] > 1) ends[tv].insert({std::min(a, b), std::max(a, b)}); } }
      for (const auto& kv : ends) if (!onlyOn.count(kv.first)) onlyOn[kv.first] = kv.second; }
  }
  // (A corner whose vertices are not the one point of the description is refused by tbCheck - after the curves of
  //  every two surfaces, which is where the time goes. Whether it is so is known here already: the vertices, the
  //  point and the books of what is one point are all there. Asked now, with the same words; tbCheck asks again.)
  if (tbShortcuts() && tbShortcutOrder()) for (const TbCorner& K : T.corners) { try { cornerCheck(T, K); } catch (const BoolError& e) { if (e.stage != "internal") throw; } }
  // ---- the curves of every two surfaces with an edge between them: of the patches near the edges' points
  std::map<std::pair<int, int>, std::vector<size_t>> edgesOfPair; tickStage.reset();
  for (size_t k = 0; k < spec.edges.size(); ++k) { const int a = T.faces[(size_t)spec.edges[k].f0].surf, b = surfB(spec.edges[k]); edgesOfPair[{std::min(a, b), std::max(a, b)}].push_back(k); }
  typedef std::pair<const std::pair<int, int>, std::vector<size_t>> PairEdges;
  std::map<std::pair<int, int>, std::shared_ptr<TbPair>> pairOf;
  for (const auto& kv : edgesOfPair) {
    const int i = kv.first.first, j = kv.first.second; auto pr = std::make_shared<TbPair>(); pairOf[kv.first] = pr;
    auto nearGuide = [&](int s, int p) {  // (the box of the patch meets the box of two neighbouring points of an edge)
      const auto& bx = box[(size_t)s][(size_t)p];
      for (size_t k : kv.second) { const auto& g = spec.edges[k].guide; const size_t m = g.size();
        for (size_t q = 0; q < m; ++q) { const auto& x = g[q]; const auto& y = g[(q + 1) % m]; bool meet = true;
          const double gt = std::max(spec.tol, spec.edges[k].guideTol); for (int c = 0; c < 3; ++c) if (std::max(x[(size_t)c], y[(size_t)c]) < bx[(size_t)c] - gt || std::min(x[(size_t)c], y[(size_t)c]) > bx[(size_t)c + 3] + gt) meet = false;
          if (meet) return true; } }
      return false; };
    for (int p = 0; p < (int)T.surfaces[(size_t)i].size(); ++p) if (nearGuide(i, p)) pr->pa.push_back(p);
    for (int p = 0; p < (int)T.surfaces[(size_t)j].size(); ++p) if (nearGuide(j, p)) pr->pb.push_back(p);
  }
  auto curvesOf = [&](const PairEdges& kv) {
    const int i = kv.first.first, j = kv.first.second; const std::shared_ptr<TbPair> pr = pairOf.at(kv.first); TbTick tickPairs("build.pairs");
    std::vector<BezierPatch> A, B; for (int p : pr->pa) A.push_back(T.surfaces[(size_t)i][(size_t)p]); for (int p : pr->pb) B.push_back(T.surfaces[(size_t)j][(size_t)p]);
    for (size_t a = 0; a < pr->pa.size(); ++a) for (size_t b = 0; b < pr->pb.size(); ++b) for (size_t v = 0; v < T.vertices.size(); ++v) {
      const TbVertex& V = T.vertices[v]; int ki = -1, kj = -1; for (int k = 0; k < 3; ++k) { if (V.s[k] == i) ki = k; if (V.s[k] == j) kj = k; }
      if (!(ki >= 0 && kj >= 0 && V.p[ki] == pr->pa[a] && V.p[kj] == pr->pb[b])) continue;
      const auto only = onlyOn.find((int)v); if (only != onlyOn.end() && !only->second.count({i, j})) continue;  // (a vertex at a corner of four or more surfaces: on the curves of its own edges only)
      pr->extras[{(int)a, (int)b}].push_back(vertexNode(V, (int)v, i, j));
    }
    TbTick tick(tbProf().on ? "build.pair:" + surfaceKind(T.surfaces[(size_t)i]) + "*" + surfaceKind(T.surfaces[(size_t)j]) : std::string());
    try { pr->I = intersectSurfaces(A, B, opt, [&](int a, int b) { const auto it = pr->extras.find({a, b}); return it == pr->extras.end() ? std::vector<SsiNode>() : it->second; }); }
    catch (const BoolError&) { throw; } catch (const std::runtime_error& e) { if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: the curve of surfaces %d %d (%zu and %zu patches near the edges): %s%c", i, j, A.size(), B.size(), e.what(), 10); throw wrap(e, "the curve of two surfaces with an edge between them"); }
    T.pairs[{i, j}] = pr;
  };
  tickStage.reset();
  // ---- the edges: the piece of those curves that the points of each edge lie on
  struct EdgeFound { size_t k; TbEdge e; };
  Ctx C2(T); std::vector<int> edgeOf(spec.edges.size(), -1); std::map<std::pair<int, int>, std::vector<EdgeFound>> edgesFound;
  auto edgesOn = [&](const PairEdges& kv) {
    const int i = kv.first.first, j = kv.first.second; TbTick tickEdges("build.edges"); std::vector<EdgeFound>& made = edgesFound[kv.first];
    const std::vector<Chain> chains = chainsOf(C2, i, j, [](int) { return true; });
    std::vector<std::vector<EdgePt>> lines; std::vector<char> taken(chains.size(), 0);
    for (const Chain& ch : chains) { TbEdge e; e.si = i; e.sj = j; e.steps = ch.steps; lines.push_back(ch.dead ? std::vector<EdgePt>() : edgePts(C2, e)); }
    if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg: surfaces %d %d: patches %zu x %zu, %zu chains:", i, j, T.pairs.at({i, j})->pa.size(), T.pairs.at({i, j})->pb.size(), chains.size()); for (const Chain& ch : chains) std::printf(" [closed %d dead %d v %d %d arcs %zu]", (int)ch.closed, (int)ch.dead, ch.v0, ch.v1, ch.steps.size()); std::printf("\n"); }
    for (size_t k : kv.second) {
      const TbSpecEdge& se = spec.edges[k]; const bool closed = se.v0 < 0; int hit = -1; bool reversedEnds = false;
      for (size_t c = 0; c < chains.size(); ++c) {
        const Chain& ch = chains[c]; if (ch.dead || ch.closed != closed || lines[c].empty()) continue;
        bool rev = false;
        if (!closed) {
          const int a = endOf(se, se.v0), b = endOf(se, se.v1); if (ch.v0 == a && ch.v1 == b) rev = false; else if (ch.v0 == b && ch.v1 == a) rev = true;
          else {
            // (Two vertices of one point on one curve - the corners of two faces at the end of a tangent edge, each
            //  the point of another three surfaces, both of them with the two surfaces of this curve: the branch ends
            //  in the first of them it comes to, and that need not be the one the description names for this edge.
            //  It is the same point: the edge ends in the vertex the branch ends in. Not for an edge whose two ends
            //  are one point: the piece between two vertices of one point is no edge.)
            const int pa = tbSame(T, a), pb = tbSame(T, b), p0 = tbSame(T, ch.v0), p1 = tbSame(T, ch.v1); if (pa == pb) continue;
            if (p0 == pa && p1 == pb) rev = false; else if (p0 == pb && p1 == pa) rev = true; else continue;
          }
        }
        // (the given points lie on the branch; and the branch lies along the polygon of the given points - as near as that polygon is to its own points)
        bool ok = !se.guide.empty(); const double gt = std::max(spec.tol, se.guideTol);
        for (const auto& g : se.guide) if (distToCurve(g, lines[c]) > gt) { ok = false; break; }
        double sag = 0; { const size_t m = se.guide.size(); for (size_t q = 0; q < m && m > 2; ++q) { if (!closed && (q == 0 || q + 1 == m)) continue; sag = std::max(sag, distToPolyline(se.guide[q], {se.guide[(q + m - 1) % m], se.guide[(q + 1) % m]}, false)); } }
        for (size_t q = 0; q < lines[c].size() && ok; ++q) if (distToPolyline(lines[c][q].X, se.guide, closed) > gt + sag) ok = false;
        if (std::getenv("GEONEL_TBDBG")) { double dg = 0, dl = 0; for (size_t gi = 0; gi < se.guide.size(); ++gi) { const double dd = distToCurve(se.guide[gi], lines[c]); if (dd > spec.tol) std::printf("dbg:   guide %zu of %zu (%.6g %.6g %.6g): %.3g\n", gi, se.guide.size(), se.guide[gi][0], se.guide[gi][1], se.guide[gi][2], dd); dg = std::max(dg, dd); } for (const auto& x : lines[c]) dl = std::max(dl, distToPolyline(x.X, se.guide, closed)); std::printf("dbg: edge %zu of surfaces %d %d, chain %zu (closed %d, %zu arcs): guide to curve %.3g, curve to guide %.3g (tol %.3g, sag %.3g)\n", k, i, j, c, (int)ch.closed, ch.steps.size(), dg, dl, spec.tol, sag); }
        if (!ok) continue;
        if (hit >= 0) throw refuse("an edge: two branches of the intersection of its two surfaces lie along its points");
        hit = (int)c; reversedEnds = rev;
      }
      (void)reversedEnds;
      if (hit < 0 && std::getenv("GEONEL_TBDBG")) { auto cl = [&](int tv) { for (size_t sv = 0; sv < vertexOf.size(); ++sv) if (vertexOf[sv] == tv) { int r = (int)sv; if (!spec.same.empty()) for (int n = 0; n < 8 && spec.same[(size_t)r] != r && spec.same[(size_t)r] >= 0; ++n) r = spec.same[(size_t)r]; return vertexOf[(size_t)r]; } return tv; };
        std::printf("dbg: NO BRANCH for edge %zu (closed %d) of surfaces %d %d: its ends %d %d (points %d %d);", k, (int)closed, i, j, closed ? -1 : endOf(se, se.v0), closed ? -1 : endOf(se, se.v1), closed ? -1 : cl(endOf(se, se.v0)), closed ? -1 : cl(endOf(se, se.v1)));
        for (const Chain& ch : chains) std::printf(" [%d %d (points %d %d)%s%s]", ch.v0, ch.v1, ch.v0 < 0 ? -1 : cl(ch.v0), ch.v1 < 0 ? -1 : cl(ch.v1), ch.dead ? " dead" : "", ch.closed ? " closed" : ""); std::printf("\n"); }
      if (hit < 0) throw refuse("an edge: no branch of the intersection of its two surfaces lies along its points (within the tolerance), from its first vertex to its second");
      if (taken[(size_t)hit]) throw refuse("two edges on one branch of an intersection");
      taken[(size_t)hit] = 1;
      TbEdge e; e.si = i; e.sj = j; e.steps = chains[(size_t)hit].steps; e.closed = chains[(size_t)hit].closed; e.v0 = chains[(size_t)hit].v0; e.v1 = chains[(size_t)hit].v1;
      made.push_back(EdgeFound{k, std::move(e)});
    }
  };
  // The curves of a pair of surfaces are the costly step (seconds, for two curved surfaces that cross at a small
  // angle), and whether the edges of the description lie on them is only known afterwards. So each pair has its
  // edges looked for as soon as its curves are there, and the pairs that are cheap come first: a solid with an edge
  // that lies on no branch is then refused before the costly curves of its other pairs are made. The solid is the
  // same in whatever order its pairs are solved (the edges get their numbers below, in the order of the pairs).
  // (cheap: few patches of low degree; a plane counts as nothing. A guess at the cost, no more.)
  if (!tbShortcuts() || !tbShortcutOrder()) { for (const auto& kv : edgesOfPair) curvesOf(kv); for (const auto& kv : edgesOfPair) edgesOn(kv); }
  else {
    auto weight = [&](int sf) { const std::vector<BezierPatch>& S = T.surfaces[(size_t)sf]; if (S.size() == 1 && flatParallelogram(S[0])) return 1.0; double w = 1; for (const BezierPatch& b : S) w = std::max(w, (double)(b.du + 1) * (b.dv + 1)); return w * w; };
    std::vector<std::pair<double, const PairEdges*>> order;
    for (const auto& kv : edgesOfPair) { const TbPair& pr = *pairOf.at(kv.first); order.push_back({weight(kv.first.first) * weight(kv.first.second) * (double)std::max<size_t>(1, pr.pa.size() * pr.pb.size()), &kv}); }
    std::stable_sort(order.begin(), order.end(), [](const std::pair<double, const PairEdges*>& x, const std::pair<double, const PairEdges*>& y) { return x.first < y.first; });
    for (const auto& o : order) { curvesOf(*o.second); edgesOn(*o.second); }
  }
  for (const auto& kv : edgesOfPair) for (EdgeFound& f : edgesFound[kv.first]) {
    const TbSpecEdge& se = spec.edges[f.k];
    T.faces[(size_t)se.f0].uses.push_back(TbUse{(int)T.edges.size(), se.side0}); if (se.aux < 0) T.faces[(size_t)se.f1].uses.push_back(TbUse{(int)T.edges.size(), se.side1});
    edgeOf[f.k] = (int)T.edges.size(); T.edges.push_back(std::move(f.e));
  }
  // (tangent edges: the twins, the vertices that are one point, the surfaces that touch - as the description says; proved by whoever made it)
  for (size_t k = 0; k < spec.edges.size(); ++k) if (spec.edges[k].aux >= 0) {
    const int t = spec.edges[k].twin; if (t < 0 || t >= (int)spec.edges.size() || spec.edges[(size_t)t].twin != (int)k || spec.edges[(size_t)t].aux != spec.edges[k].aux) throw BoolError("input", "trimmed B-rep: one half of a tangent edge without its twin");
    if (T.twin.empty()) T.twin.assign(T.edges.size(), -1);
    T.twin[(size_t)edgeOf[k]] = edgeOf[(size_t)t];
  }
  T.touch = spec.touch; if (edgeMap) *edgeMap = edgeOf;
  for (const auto& kv : spec.kiss) { std::array<int, 3> ks = kv.first; std::sort(ks.begin(), ks.end());
    if (kv.second < 0 || kv.second >= (int)spec.verts.size() || vertexOf[(size_t)kv.second] < 0 || ks[0] < 0 || ks[2] >= (int)T.surfaces.size() || ks[0] == ks[1] || ks[1] == ks[2]) throw BoolError("input", "trimmed B-rep: three surfaces with one common point: the surfaces, or the vertex");
    const auto px = spec.points.find(kv.second); if (px == spec.points.end()) throw BoolError("input", "trimmed B-rep: three surfaces with one common point: the point is not given");
    T.kiss[ks] = TbKiss{vertexOf[(size_t)kv.second], px->second}; }
  tickStage.reset();
  return T;
}

// The plane n . x = d as one flat patch with its normal X_u x X_v along n: a rectangle round the point of the plane
// nearest to `mid`, reaching at least `reach` from it on every side. salt: another number for every plane of one
// solid makes their rectangles of different sizes (so that a side of one does not meet a side of another on the line
// in which the two planes meet).
inline BezierPatch tbPlane(const V3& n, const Q& d, const V3& mid, double reach, int salt = 0) {
  using namespace tb_detail;
  if (isZero(n)) throw BoolError("input", "trimmed B-rep: a plane without a normal");
  int ax = 0; for (int k = 1; k < 3; ++k) if (std::fabs(n[k].toDouble()) < std::fabs(n[ax].toDouble())) ax = k;
  V3 axis(Q(0), Q(0), Q(0)); axis[ax] = Q(1);
  const V3 e1 = cross(n, axis), e2 = cross(n, e1); const V3 c0 = mid - n * ((dot(n, mid) - d) / dot(n, n));
  auto len = [&](const V3& e) { const double l = std::sqrt(dot(e, e).toDouble()); int ex; (void)std::frexp(reach / l, &ex); return Q::fromDouble(std::ldexp(1.0, ex)) * Q(BigInt(29), BigInt(16)); };  // (not a round number: the sides of the patch pass through nothing special)
  const V3 a1 = e1 * (len(e1) * Q(BigInt(38 + salt % 36), BigInt(37))), a2 = e2 * (len(e2) * Q(BigInt(42 + salt % 40), BigInt(41)));
  BezierPatch P; P.du = P.dv = 1; P.u0 = P.v0 = Q(0); P.u1 = P.v1 = Q(1);
  P.h = {toH(c0 - a1 - a2, Q(1)), toH(c0 - a1 + a2, Q(1)), toH(c0 + a1 - a2, Q(1)), toH(c0 + a1 + a2, Q(1))};
  const FlatPatch fl = flatPatch(P); if (!fl.flat || fl.orient * dot(fl.n, n).sign() <= 0) throw BoolError("internal", "trimmed B-rep: the patch of a plane");
  return P;
}

// The two parts of a B-rep on the two sides of the plane n . x = d: [0] where n . x < d, [1] where n . x > d. A part
// without faces: the solid does not reach that side. Throws BoolError("unsupported") with the reason where the cut
// cannot be proved (see the head of this file).
inline std::array<TbSolid, 2> tbCut(const TbSolid& Tgiven, const V3& n, const Q& d, const SsiOptions& opt = SsiOptions()) {
  using namespace tb_detail;
  if (isZero(n)) throw BoolError("input", "trimmed B-rep: a plane without a normal");
  TbSolid joinedT; const TbSolid& T0 = tbJoinRegions(Tgiven, joinedT) ? joinedT : Tgiven;  // (the parts of a face that an operation made: one face again, as before 2026-12-19)
  TbSolid W = T0; const int ip = (int)W.surfaces.size();
  auto wrap = [](const std::runtime_error& e, const char* what) { return refuse(std::string(what) + ": " + e.what()); };
  for (const TbCorner& K : T0.corners) if (dot(n, K.X) == d) throw refuse("the plane passes through a vertex of four or more surfaces");  // (exact: the point is a rational one)
  // ---- the plane as one flat patch, larger than the solid, its normal X_s x X_t along n
  // (the size of the solid: the patches of its curved faces, the points of the edges of its flat ones)
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  { Ctx C0(T0); std::set<int> withFace; for (const TbFace& F : T0.faces) withFace.insert(F.surf);
    auto grow = [&](const double* x) { for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], x[k]); hi[k] = std::max(hi[k], x[k]); } };
    for (int s : withFace) for (const BezierPatch& bp : T0.surfaces[(size_t)s]) {
      const FlatPatch fl = flatPatch(bp);
      if (fl.flat && isZero(cross(fl.n, n))) { int k = 0; while (fl.n[k].sign() == 0) ++k; if (fl.d * n[k] == d * fl.n[k]) throw refuse("the plane of the cut is the plane of a face"); }
      if (fl.flat) continue;
      // (a side of a curved patch that lies in the plane - the equator of a sphere, a seam of a cylinder: the curve
      //  of the plane on the surface runs along it and is not found as a curve inside patches; the face would be
      //  taken whole on the side of its edges. A curve of a patch lies in a plane exactly when its control points do.)
      for (int side = 0; side < 4; ++side) {
        const int m = side < 2 ? bp.dv : bp.du; bool all = true, onePoint = true;
        for (int t = 0; t <= m && all; ++t) { const H4& h = side == 0 ? bp.at(0, t) : side == 1 ? bp.at(bp.du, t) : side == 2 ? bp.at(t, 0) : bp.at(t, bp.dv);
          const H4& h0 = side == 0 ? bp.at(0, 0) : side == 1 ? bp.at(bp.du, 0) : side == 2 ? bp.at(0, 0) : bp.at(0, bp.dv);
          if ((n[0] * h[0] + n[1] * h[1] + n[2] * h[2] - d * h[3]).sign() != 0) all = false;
          if (!isZero(fromH(h) - fromH(h0))) onePoint = false; }
        if (all && !onePoint) throw refuse("the plane holds a side of a patch of a curved surface (the equator of a sphere, a seam): the curve of the plane along it is not made (not yet)");
      }
      for (const H4& c : bp.h) { const double w = c[3].toDouble(); const double x[3] = {c[0].toDouble() / w, c[1].toDouble() / w, c[2].toDouble() / w}; grow(x); }
    }
    for (const TbEdge& e : T0.edges) for (const auto& x : edgePolyline(C0, e, 0.25)) grow(x.data());
    if (!(lo[0] <= hi[0])) throw BoolError("input", "trimmed B-rep: a solid without faces"); }
  { const V3 mid(Q::fromDouble(0.5 * (lo[0] + hi[0])), Q::fromDouble(0.5 * (lo[1] + hi[1])), Q::fromDouble(0.5 * (lo[2] + hi[2])));
    const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
    W.surfaces.push_back({tbPlane(n, d, mid, diag, ip)}); }
  Ctx C(W);
  // ---- the points of the plane on the edges: points of three surfaces, on the pairs of patches the edges run through
  const size_t oldV = W.vertices.size(); std::map<std::array<int, 4>, char> donePair;
  std::map<std::array<int, 4>, std::vector<int>> newOn;  // {i, j, a, b} -> the new vertices on that pair of patches
  for (const TbEdge& e : T0.edges) for (const TbStep& st : e.steps) {
    if (!donePair.emplace(std::array<int, 4>{e.si, e.sj, st.a, st.b}, 1).second) continue;
    const TbPair& pr = C.pair(e.si, e.sj); const int pa = pr.pa[(size_t)st.a], pb = pr.pb[(size_t)st.b];
    std::vector<TriplePoint> tp;
    try { tp = triplePointsFor(!W.touch.empty(), W.surfaces[(size_t)e.si][(size_t)pa], W.surfaces[(size_t)e.sj][(size_t)pb], W.surfaces[(size_t)ip][0], opt); }
    catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { throw wrap(er, "the points of the plane on an edge"); }
    for (const TriplePoint& t : tp) { TbVertex V; V.s[0] = e.si; V.s[1] = e.sj; V.s[2] = ip; V.p[0] = pa; V.p[1] = pb; V.p[2] = 0; V.pt = t; V.det = vertexDet(C, V); newOn[{e.si, e.sj, st.a, st.b}].push_back((int)W.vertices.size()); W.vertices.push_back(V); }
  }
  // ---- those pairs of patches traced again through the new points; every edge there in terms of the new arcs
  std::set<std::pair<int, int>> cloned;
  for (const auto& kv : newOn) {
    const int i = kv.first[0], j = kv.first[1], a = kv.first[2], b = kv.first[3];
    if (cloned.insert({i, j}).second) W.pairs[{i, j}] = std::make_shared<TbPair>(*W.pairs.at({i, j}));
    const std::shared_ptr<TbPair> pr = W.pairs.at({i, j}); std::vector<SsiNode>& ex = pr->extras[{a, b}];
    for (int v : kv.second) ex.push_back(vertexNode(W.vertices[(size_t)v], v, i, j));
    PatchIntersection now;
    try { now = retrace(W, i, j, *pr, a, b, ex, opt); } catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { throw wrap(er, "an edge through the points of the plane on it"); }
    const Arcs A = arcsOf(now);
    for (TbEdge& e : W.edges) { if (e.si != i || e.sj != j) continue; std::vector<TbStep> steps;
      for (const TbStep& st : e.steps) { if (st.a != a || st.b != b) { steps.push_back(st); continue; } const std::vector<TbStep> r = remap(A, now, st); steps.insert(steps.end(), r.begin(), r.end()); }
      e.steps = std::move(steps); }
    pr->I.pairs[(size_t)a][(size_t)b] = std::move(now);
  }
  Ctx C1(W);
  // ---- the pieces of every edge, and the side of the plane of each
  struct Piece { int parent; TbEdge e; int side; };
  std::vector<Piece> pieces; std::vector<std::vector<int>> piecesOf(W.edges.size());
  const FlatPatch flP = flatPatch(W.surfaces[(size_t)ip][0]);
  auto nodeSide = [&](const TbEdge& e, const TbStep& st, int node) {  // the side of the plane of a node of an edge: +1, -1, or 0 (not decided)
    const TbPair& pr = C1.pair(e.si, e.sj); const SsiNode& nd = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)node];
    Z X[3]; if (!boxInSpace(C1.I(e.si, pr.pa[(size_t)st.a]).f, zOf(nd.x[0]), zOf(nd.x[1]), X)) return 0;
    const Z g = zOf(n[0]) * X[0] + zOf(n[1]) * X[1] + zOf(n[2]) * X[2] - zOf(d); const int s = sgn(g); return s == 2 ? 0 : s;
  };
  for (size_t k = 0; k < W.edges.size(); ++k) {
    const TbEdge& e = W.edges[k]; const TbPair& pr = C1.pair(e.si, e.sj);
    std::vector<size_t> cuts;  // the steps that end in a new vertex
    for (size_t s = 0; s < e.steps.size(); ++s) { const SsiNode& nd = pr.I.pairs[(size_t)e.steps[s].a][(size_t)e.steps[s].b].nodes[(size_t)e.steps[s].n1]; if (nd.kind == 2 && nd.coord >= (int)oldV) cuts.push_back(s); }
    auto vertexAfter = [&](size_t s) { return pr.I.pairs[(size_t)e.steps[s].a][(size_t)e.steps[s].b].nodes[(size_t)e.steps[s].n1].coord; };
    auto check = [&](const Piece& p) {  // (the nodes of a piece, where the plane's side is decided with intervals, are on the piece's side)
      bool any = false;
      for (size_t s = 0; s < p.e.steps.size(); ++s) for (int nd : {p.e.steps[s].n0, p.e.steps[s].n1}) {
        const SsiNode& x = pr.I.pairs[(size_t)p.e.steps[s].a][(size_t)p.e.steps[s].b].nodes[(size_t)nd]; if (x.kind == 2 && x.coord >= (int)oldV) continue;
        const int sd = nodeSide(p.e, p.e.steps[s], nd); if (sd == 0) continue; any = true;
        if (sd != p.side) throw BoolError("internal", "trimmed B-rep: a piece of an edge on the other side of the plane than its end says");
      }
      return any;
    };
    if (cuts.empty()) {
      Piece p; p.parent = (int)k; p.e = e; p.side = 0;
      for (size_t s = 0; s < e.steps.size() && p.side == 0; ++s) for (int nd : {e.steps[s].n0, e.steps[s].n1}) { const int sd = nodeSide(e, e.steps[s], nd); if (sd != 0) { p.side = sd; break; } }
      if (p.side == 0) throw refuse("an edge that the plane does not cross: its side of the plane is not decided (the plane passes through a vertex, or along the edge)");
      check(p); piecesOf[k].push_back((int)pieces.size()); pieces.push_back(std::move(p)); continue;
    }
    if (e.closed && cuts.size() % 2) throw refuse("a closed edge crosses the plane an odd number of times (it touches the plane)");
    // the pieces: from each cut (or the edge's start) to the next (or the edge's end); a closed edge from cut to cut, round
    const size_t nc = cuts.size(), np = e.closed ? nc : nc + 1;
    for (size_t q = 0; q < np; ++q) {
      Piece p; p.parent = (int)k; p.e.si = e.si; p.e.sj = e.sj; p.e.closed = false;
      size_t from, to;  // steps from .. to (inclusive), round the end for a closed edge
      if (e.closed) { from = (cuts[q] + 1) % e.steps.size(); to = cuts[(q + 1) % nc]; p.e.v0 = vertexAfter(cuts[q]); p.e.v1 = vertexAfter(cuts[(q + 1) % nc]); }
      else { from = q == 0 ? 0 : cuts[q - 1] + 1; to = q == nc ? e.steps.size() - 1 : cuts[q]; p.e.v0 = q == 0 ? e.v0 : vertexAfter(cuts[q - 1]); p.e.v1 = q == nc ? e.v1 : vertexAfter(cuts[q]); }
      for (size_t s = from;; s = (s + 1) % e.steps.size()) { p.e.steps.push_back(e.steps[s]); if (s == to) break; }
      // the side: beyond the cut it starts in, the edge is where its direction through that point leads; before the cut it ends in, on the other side
      int sideA = 0, sideB = 0;
      if (e.closed || q > 0) sideA = crossSign(e.si, e.sj, W.vertices[(size_t)p.e.v0]);
      if (e.closed || q < nc) sideB = -crossSign(e.si, e.sj, W.vertices[(size_t)p.e.v1]);
      if (sideA && sideB && sideA != sideB) throw refuse("a piece of an edge between two points of the plane leaves it and comes back to it on different sides (the edge touches the plane)");
      p.side = sideA ? sideA : sideB; check(p);
      piecesOf[k].push_back((int)pieces.size()); pieces.push_back(std::move(p));
    }
  }
  // ---- tangent edges: the new points on the two halves of one are the same points (paired by their boxes in space: the
  //      halves are one curve, so the plane meets both in the same points), and so the pieces of the halves are twins
  std::vector<int> twinPiece(pieces.size(), -1);
  if (!T0.twin.empty()) {
    W.same.resize(W.vertices.size()); for (size_t v = 0; v < W.vertices.size(); ++v) if (v >= oldV || v >= T0.same.size()) W.same[v] = (int)v;
    auto boxOf = [&](int v, Z X[3]) { const TbVertex& V = W.vertices[(size_t)v]; if (!boxInSpace(C1.I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X)) throw refuse("a point of the plane on a tangent edge: its place is not enclosed"); };
    for (size_t k = 0; k < W.edges.size(); ++k) {
      const int t = tbTwin(T0, (int)k); if (t < (int)k) continue;
      std::set<int> va, vb;
      for (int q : piecesOf[k]) for (int v : {pieces[(size_t)q].e.v0, pieces[(size_t)q].e.v1}) if (v >= (int)oldV) va.insert(v);
      for (int q : piecesOf[(size_t)t]) for (int v : {pieces[(size_t)q].e.v0, pieces[(size_t)q].e.v1}) if (v >= (int)oldV) vb.insert(v);
      if (va.size() != vb.size()) throw refuse("the plane meets the two halves of a tangent edge in different numbers of points");
      std::set<int> taken;
      for (int a : va) { Z A[3]; boxOf(a, A); int hit = -1;
        for (int b : vb) { Z B[3]; boxOf(b, B); bool meet = true; for (int c = 0; c < 3; ++c) if (A[c].hi < B[c].lo || B[c].hi < A[c].lo) meet = false; if (!meet) continue; if (hit >= 0) throw refuse("two points of the plane on a tangent edge cannot be told apart"); hit = b; }
        if (hit < 0 || !taken.insert(hit).second) throw refuse("the points of the plane on the two halves of a tangent edge do not pair up");
        W.same[(size_t)std::max(a, hit)] = std::min(a, hit); }
      for (int qa : piecesOf[k]) { const Piece& pa = pieces[(size_t)qa]; int hit = -1;
        for (int qb : piecesOf[(size_t)t]) { const Piece& pb = pieces[(size_t)qb]; if (pb.side != pa.side) continue;
          const int a0 = tbSame(W, pa.e.v0), a1 = tbSame(W, pa.e.v1), b0 = tbSame(W, pb.e.v0), b1 = tbSame(W, pb.e.v1);
          if (!((a0 == b0 && a1 == b1) || (a0 == b1 && a1 == b0))) continue;
          if (hit >= 0) throw refuse("the pieces of the two halves of a tangent edge do not pair up (two between the same points on one side)");
          hit = qb; }
        if (hit < 0 || twinPiece[(size_t)hit] >= 0) throw refuse("the pieces of the two halves of a tangent edge do not pair up");
        twinPiece[(size_t)qa] = hit; twinPiece[(size_t)hit] = qa; }
    }
  }
  // ---- the curve of the plane on every surface with a face, through the new points on that surface
  // (only the points in which an edge is cut. The curve of two surfaces runs on beyond the edge that lies on it, and
  //  the plane meets it there as well: such a point bounds no piece of the plane's curve in any face. Where two edges
  //  of a face lie on one line - three planes round it, at a vertex of four or more - the point of the plane on the
  //  one edge is such a point for the other: two vertices in one place, that the curve could not be traced through.)
  std::set<int> onPiece; for (const Piece& p : pieces) for (int v : {p.e.v0, p.e.v1}) if (v >= (int)oldV) onPiece.insert(v);
  std::set<int> withFace; for (const TbFace& F : W.faces) withFace.insert(F.surf);
  for (int s : withFace) {
    auto pr = std::make_shared<TbPair>(); const int nP = (int)W.surfaces[(size_t)s].size();
    for (int p = 0; p < nP; ++p) pr->pa.push_back(p); pr->pb.push_back(0);
    for (size_t v = oldV; v < W.vertices.size(); ++v) { if (!onPiece.count((int)v)) continue; const TbVertex& V = W.vertices[v]; for (int k = 0; k < 2; ++k) if (V.s[k] == s) pr->extras[{V.p[k], 0}].push_back(vertexNode(V, (int)v, s, ip)); }
    try { pr->I = intersectSurfaces(W.surfaces[(size_t)s], W.surfaces[(size_t)ip], opt, [&](int a, int b) { const auto it = pr->extras.find({a, b}); return it == pr->extras.end() ? std::vector<SsiNode>() : it->second; }); }
    catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { throw wrap(er, "the curve of the plane on a surface"); }
    W.pairs[{s, ip}] = pr;
  }
  Ctx C2(W); C2.opt = opt;
  // ---- per face: the pieces of the plane's curve inside it
  struct Inside { int face; TbEdge e; };
  std::vector<Inside> inside;
  for (size_t f = 0; f < W.faces.size(); ++f) {
    const TbFace& F = W.faces[f];
    std::map<int, int> sideAt;  // a new vertex on an edge of this face -> the side of that edge's other surface on which the face lies
    for (const TbUse& u : F.uses) for (int q : piecesOf[(size_t)u.edge]) for (int v : {pieces[(size_t)q].e.v0, pieces[(size_t)q].e.v1}) if (v >= (int)oldV) sideAt[v] = u.side;
    const std::vector<Chain> chains = chainsOf(C2, F.surf, ip, [&](int v) { return sideAt.count(v) != 0; });
    FaceLines L; bool haveLines = false;
    for (const Chain& ch : chains) {
      int in = -1;  // 1 inside, 0 outside
      auto say = [&](int x) { if (in >= 0 && in != x) throw refuse("a piece of the plane's curve on a face is inside the face at one end and outside at the other"); in = x; };
      if (ch.v0 >= 0) say(crossSign(F.surf, ip, W.vertices[(size_t)ch.v0]) == sideAt.at(ch.v0) ? 1 : 0);
      if (ch.v1 >= 0) say(-crossSign(F.surf, ip, W.vertices[(size_t)ch.v1]) == sideAt.at(ch.v1) ? 1 : 0);
      if (in < 0) {
        // no edge of the face crossed: by a point where the piece crosses a side of a patch of the face's surface -
        // or runs out of the patch of the cutting plane, whose sides are outside the solid (frameOutside)
        const TbPair& pr = C2.pair(F.surf, ip); bool placed = false;
        if (!haveLines) { L = faceLines(C2, F); haveLines = true; }
        for (const TbStep& st : ch.steps) { for (int nd : {st.n0, st.n1}) {
            const SsiNode& x = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)nd]; if (x.kind != 0) continue;
            if (x.exact) {  // (two flat patches: the node says on which side of which patch it lies)
              if (x.onP >= 0 && x.onP < 4) { int c, e; lineOfSide(x.onP, c, e); in = lineStatus(C2, F, L, pr.pa[(size_t)st.a], c, e, x.x[1 - c]) ? 1 : 0; placed = true; break; }
              if (x.onQ >= 0 && x.onQ < 4 && frameOutside(C2, ip)) { in = 0; placed = true; break; }
              continue;
            }
            if (x.coord2 >= 0) continue;
            if (x.coord >= 2) { if (!frameOutside(C2, ip)) continue; in = 0; placed = true; break; }
            in = lineStatus(C2, F, L, pr.pa[(size_t)st.a], x.coord, x.side, x.x[1 - x.coord]) ? 1 : 0; placed = true; break; }
          if (placed) break; }
        if (!placed) {
          if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg: face %zu on surface %d (%zu patches, %zu edges), a piece of the plane's curve (closed %d dead %d, %zu arcs):", f, F.surf, W.surfaces[(size_t)F.surf].size(), F.uses.size(), (int)ch.closed, (int)ch.dead, ch.steps.size()); for (const TbStep& st : ch.steps) for (int nd : {st.n0, st.n1}) { const SsiNode& x = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)nd]; std::printf(" [%d,%d n%d kind %d coord %d side %d coord2 %d seam %d exact %d onP %d onQ %d cross %d]", st.a, st.b, nd, x.kind, x.coord, x.side, x.coord2, x.seam, (int)x.exact, x.onP, x.onQ, x.cross); } std::printf("; cut at:"); for (const auto& kv : sideAt) std::printf(" %d", kv.first); std::printf("; edges:"); for (const TbUse& u : F.uses) { std::printf(" %d(s %d %d:", u.edge, W.edges[(size_t)u.edge].si, W.edges[(size_t)u.edge].sj); for (int q : piecesOf[(size_t)u.edge]) std::printf(" %d-%d", pieces[(size_t)q].e.v0, pieces[(size_t)q].e.v1); std::printf(")"); } std::printf("\n"); }
          in = F.uses.empty() ? 1 : pieceByLine(C2, F, L, ip, ch.steps);
        }
      }
      if (ch.dead) { if (in == 1) throw refuse("the plane's curve inside a face runs out of the face's surface"); continue; }
      if (in == 1) { Inside x; x.face = (int)f; x.e.si = F.surf; x.e.sj = ip; x.e.steps = ch.steps; x.e.closed = ch.closed; x.e.v0 = ch.v0; x.e.v1 = ch.v1; inside.push_back(std::move(x)); }
    }
  }
  // ---- the two parts
  std::array<TbSolid, 2> out;
  for (int part = 0; part < 2; ++part) {
    const int K = part ? 1 : -1; TbSolid& R = out[(size_t)part]; R.surfaces = W.surfaces; R.vertices = W.vertices; R.pairs = W.pairs; R.same = W.same; R.touch = W.touch; R.kiss = W.kiss;
    for (const TbCorner& cn : W.corners) if ((dot(n, cn.X) - d).sign() == K) R.corners.push_back(cn);  // (the corners on this side)
    std::vector<int> pieceNo(pieces.size(), -1);
    for (size_t q = 0; q < pieces.size(); ++q) if (pieces[q].side == K) { pieceNo[q] = (int)R.edges.size(); R.edges.push_back(pieces[q].e); }
    if (!T0.twin.empty()) { R.twin.assign(R.edges.size(), -1); for (size_t q = 0; q < pieces.size(); ++q) if (pieceNo[q] >= 0 && twinPiece[q] >= 0) R.twin[(size_t)pieceNo[q]] = pieceNo[(size_t)twinPiece[q]]; }
    std::vector<int> insideNo; for (const Inside& x : inside) { insideNo.push_back((int)R.edges.size()); R.edges.push_back(x.e); }
    if (!R.twin.empty()) R.twin.resize(R.edges.size(), -1);
    TbFace cap; cap.surf = ip; cap.sign = -K;
    for (size_t f = 0; f < W.faces.size(); ++f) {
      const TbFace& F = W.faces[f]; TbFace G; G.surf = F.surf; G.sign = F.sign; bool cut = false;
      for (const TbUse& u : F.uses) for (int q : piecesOf[(size_t)u.edge]) if (pieceNo[(size_t)q] >= 0) G.uses.push_back(TbUse{pieceNo[(size_t)q], u.side});
      for (size_t x = 0; x < inside.size(); ++x) if (inside[x].face == (int)f) { cut = true; G.uses.push_back(TbUse{insideNo[x], K}); cap.uses.push_back(TbUse{insideNo[x], -F.sign}); }
      if (G.uses.empty()) {
        // a face without edges on this side: none of it is here - or all of it (a face without edges, on a closed surface the plane misses)
        if (!F.uses.empty() || cut) continue;
        // (every corner of every patch on the one side: where the plane holds a side of a patch - the equator of a
        //  sphere - no curve of the plane on the surface is found above, and one corner alone would put the whole
        //  face on its side)
        int sd = 0;
        for (const BezierPatch& bp : W.surfaces[(size_t)F.surf]) for (const size_t c : {(size_t)0, (size_t)bp.dv, (size_t)bp.du * (size_t)(bp.dv + 1), bp.h.size() - 1}) {
          const int sc = (dot(n, fromH(bp.h[c])) - d).sign();
          if (sc == 0) throw refuse("a face without edges that the plane touches in a corner of a patch");
          if (sd != 0 && sc != sd) throw refuse("a face without edges with corners of its patches on both sides of the plane, and no curve of the plane on it (the plane along sides of its patches)");
          sd = sc;
        }
        if (sd != K) continue;
      }
      R.faces.push_back(std::move(G));
    }
    if (!cap.uses.empty()) R.faces.push_back(std::move(cap));
    if (R.faces.empty()) { R = TbSolid(); continue; }
    tbFinish(R, opt);  // (every connected part of a face - of the cap, of a face cut in two - a face of its own; then the checks)
  }
  return out;
}

}  // namespace geonel::exact
