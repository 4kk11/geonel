// tb_any.hpp — one entrance for the two kinds of solids of the kernel (docs/DESIGN.md, "1 つの入口（tb_any.hpp）"):
//
//   MixedSolid   the engine so far (mixed.hpp, generic.hpp, ...): vertices are expressions in one algebraic number;
//                boolean(), splitByPlane(), volume().
//   TbSolid      the B-rep of trimmed faces (tb.hpp): vertices are proved boxes; tbBoolean(), tbCut(), tbVolume().
//
// A TbSolid cannot become a MixedSolid in general (a proved box is no expression). The other way round can be done
// for some solids (tbOfMixed, below): the MixedSolid is described anew - its exact surfaces as rational patches, its
// edges and vertices as points in doubles that only choose the branch and the point - and tbBuild proves everything
// again or refuses. Nothing of the MixedSolid's own topology is trusted.
//
//   tbSolidOfBrepAny   one solid of a STEP file as a TbSolid: step_tb.hpp's way, and where that stops at a tangent edge
//                      step_tb_tangent.hpp's way (the two ways are disjoint: tbSpecOfBrep refuses every solid with a
//                      tangent edge by that reason, and ttSolidOfBrep is made for those), and that way too where a
//                      circle touches a line in a vertex (ttKissInBrep: the rim of a countersink on the side of a
//                      hexagonal block) - the same turn as tools/tb/tb_tangent_step.cpp takes.
//   anyOfBrep          one solid of a STEP file: first exactly what solidsOfStep (step.hpp) does for it - a solid that
//                      was read so far is the same solid, bit for bit - and only where that refuses, as a TbSolid.
//   anySolidsOfStep    every solid of a file that way (a solid neither way reads: an entry with the two reasons).
//   anyVolume, anyClosed, anyCut, anyBoolean
//                      the operations on either kind. A Boolean of two MixedSolids is boolean(); of two TbSolids
//                      tbBoolean(); of one of each: the MixedSolid is made a TbSolid (tbOfMixed) where that can be
//                      done, and refused with the reason where not.
//
// Refused (BoolError "unsupported"), never answered wrongly: what the engines below refuse; a Boolean with a TbSolid
// (a solid with tangent edges is an operand too since 2026-12-08); a MixedSolid that tbOfMixed cannot describe (a
// cylinder, cone or sphere whose radius is not rational or whose axis has no rational unit vector, edges and faces on
// free-form patches, boxed vertices).
#pragma once
#include "step_tb_tangent.hpp"
#include "tb_boolean.hpp"
#include "generic.hpp"
#include <variant>

namespace geonel::exact {

// ---- the tolerance of reading: ONE place for every entrance (docs/DESIGN.md, "読み込みの許容差"; docs/DECISIONS.md
// 2026-12-22). A tolerance of reading is a LENGTH: how far the numbers of the file may be from the exact solid that
// is made of them. The reader so far (healBrep, step.hpp) took "the simplest rational number within a quarter of the
// tolerance" for every radius, coordinate and offset, so the tolerance is also how far a dimension may MOVE. A fixed
// length in the units of the file - it was 1e-5 - is 1e-5 of a solid of the size 1 and a third of a per cent of a ball
// of 3 mm in a file in metres: that ball was read with the radius 2/667 m for 0.003 m, and the kernel answered
// "solved" with a volume off by 1e-4 of itself. So the default is a part of the size of the solid:
//   readSizeOfBrep   the size of a solid of a file: the diagonal of the box of the points of its edges, and of its
//                    whole spheres and tori (tbBoxOfBrep - what the reading as trimmed faces measures it by); where
//                    that tells nothing, looseSize (step.hpp). 0: nothing to measure by.
//   readRel          the default part: 1e-5, the same as the reading as trimmed faces has always used (there it is
//                    how far the points of the file may lie off the surfaces; nothing is rounded by it).
//   readRounding     the reader so far is asked with this part of it, 0.1 (so: 1e-6 of the size), because for that
//                    reader the tolerance is a width of ROUNDING. Measured on the 1193 solids of real parts it read
//                    (2026-12-22): at 1e-6 it reads 2 fewer and 1 more than at 1e-5, and its volumes differ from
//                    the reading as trimmed faces by more than 1e-5 on 15 solids, not 170 (docs/DECISIONS.md).
//   readTolOfBrep    the tolerance for the reader so far: tol where the caller gives a length of its own (> 0), else
//                    readRounding * rel * readSizeOfBrep. GEONEL_READ_ABS_TOL=<length> in the environment: that fixed
//                    length where the caller gave none, whatever the size - the tolerance until 2026-12-22 is
//                    GEONEL_READ_ABS_TOL=1e-5 (for comparing only; with GEONEL_HEAL_SIMPLEST, heal.hpp, the reading of then).
// What this does not do: a length that is no decimal number in the file (heal.hpp, lengthNear), a direction and the
// slope of a cone are still the simplest number within a quarter of the tolerance, so a face may still move by 2.5e-7
// of the size of the solid. That is what a tolerance of reading means here; its size is now told in terms of the solid.
inline double readRel() { return 1e-5; }
inline double readRounding() { return 0.1; }
inline double readCoarsest() { return 1e-4; }  // (a length given by a caller: at most this part of the size of the solid)
inline double readSizeOfBrep(const LooseBrep& b) {
  double lo[3], hi[3];
  if (tbBoxOfBrep(b, lo, hi)) { const double d = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])); if (std::isfinite(d) && d > 0) return d; }
  double byCurves = 0; const double s = looseSize(b, &byCurves); if (std::isfinite(s) && s > 0) return s;
  return std::isfinite(byCurves) && byCurves > 0 ? byCurves : 0;
}
inline double readTolOfSize(double size, double tol = 0, double rel = readRel()) {  // (for a caller that has measured the solid itself)
  if (tol > 0) return tol;
  if (const char* e = std::getenv("GEONEL_READ_ABS_TOL")) { const double t = std::atof(e); if (t > 0) return t; }
  return std::isfinite(size) && size > 0 ? readRounding() * rel * size : 0;
}
inline double readTolOfBrep(const LooseBrep& b, double tol = 0, double rel = readRel()) { return readTolOfSize(readSizeOfBrep(b), tol, rel); }

// ---- reading: one solid of a file as a TbSolid, by either way
struct TbReadInfo {
  std::string via;          // "tb" (step_tb.hpp) or "tangent" (step_tb_tangent.hpp); empty: not read
  std::string why, whyTangent;  // the reasons of the two ways (whyTangent: empty where the second was not tried)
  double diag = 0, tol = 0; // the size of the solid as tbBoxOfBrep measures it, and the tolerance of reading used
};
inline bool tbHasTangent(const TbSolid& T) { for (int t : T.twin) if (t >= 0) return true; return !T.touch.empty(); }

// Solid `b` of a file as a B-rep of trimmed faces. rel: the tolerance of reading as a part of the size of the solid
// (the box of its edge points, and of its spheres and tori without edges: tbBoxOfBrep). First tbSolidOfBrep; where
// that refuses the solid for a tangent edge, or the solid has a vertex in which three curves touch (ttKissInBrep),
// ttSolidOfBrep. false, with the reasons in `info`: not read.
// With a list of the surfaces of the solids of the same file read before (tbShared, step_tb.hpp): the surfaces of this
// solid that are surfaces of the list are taken from it, and a solid refused so is read again without the list - by
// each of the two ways in its turn, so that the way a solid is read by and the reasons told are those without a list.
inline bool tbSolidOfBrepAny(const LooseBrep& b, double rel, TbSolid& out, TbReadInfo& info, const SsiOptions& opt = SsiOptions()) {
  info = TbReadInfo(); double lo[3], hi[3];
  if (!tbBoxOfBrep(b, lo, hi)) { info.why = "no edges and no sphere or torus (nothing to measure the solid by)"; return false; }
  info.diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])); info.tol = rel * info.diag;
  if (tbReadShared([&]() -> bool { info.why.clear(); return tbSolidOfBrep(b, info.tol, out, info.why, opt); })) { info.via = "tb"; return true; }
  // (the second way: for a solid with a tangent edge, and for one with a vertex in which a circle touches a line -
  // ttKissInBrep, a look in doubles that only chooses the way: no tangent EDGE says so there, tbSolidOfBrep refuses
  // the vertex for whatever its search finds first, and ttSolidOfBrep proves the vertex (TbSpec::kiss) or refuses)
  // (2026-12-10, and for a solid that tbSolidOfBrep refuses for the points of an edge - "not on the surfaces of its two
  // faces", "no branch ... lies along its points": the test of the points comes before the tangent edges there, so a
  // solid WITH tangent edges whose file writes an edge as a spline a little off its surfaces was refused here and never
  // came to ttSolidOfBrep - which reads it: the surfaces put to touch exactly, the points of spline edges taken as
  // hints within 16 tolerances in its second reading (stt_detail::wideHints, 2026-12-09). Which reader tries is all
  // this decides; what ttSolidOfBrep returns it has proved as before.)
  const bool offPoints = info.why.find("a point of an edge is not on the surfaces of its two faces") != std::string::npos || info.why.find("no branch of the intersection of its two surfaces lies along its points") != std::string::npos;
  if (info.why.find("tangent edge") == std::string::npos && !offPoints && !ttKissInBrep(b, info.tol)) return false;
  if (tbReadShared([&]() -> bool { info.whyTangent.clear(); return ttSolidOfBrep(b, info.tol, out, info.whyTangent, opt); })) { info.via = "tangent"; return true; }
  return false;
}

// ---- a solid of either kind
struct AnySolid {
  std::variant<MixedSolid, TbSolid> v;
  AnySolid() = default;
  AnySolid(MixedSolid m) : v(std::move(m)) {}
  AnySolid(TbSolid t) : v(std::move(t)) {}
  bool isTb() const { return v.index() == 1; }
  const MixedSolid& mixed() const { return std::get<MixedSolid>(v); }
  const TbSolid& tb() const { return std::get<TbSolid>(v); }
  bool empty() const { return isTb() ? tb().faces.empty() : mixed().faces.empty(); }
};

namespace any_detail {
inline BoolError refuse(const std::string& m) { return BoolError("unsupported", "one entrance: " + m); }
}

// One solid of a file the way solidsOfStep (step.hpp) takes it in - the same calls in the same order, so that what
// was read so far is the same solid, bit for bit (tests_tb_any compares the two). false with the reason: refused.
// `way`: "heal", "solid of revolution", "whole free-form surfaces", "prism", "whole solids and a formula".
inline bool mixedOfBrep(const LooseBrep& b, double tol, MixedSolid& out, std::string& way, std::string& why) {
  try { out = healBrep(b, tol); way = "heal"; return true; }
  catch (const BoolError& e) {
    if (e.stage == "internal") throw;
    bool freeform = false; for (const LooseSurface& S : b.surfs) if (S.nurbs) freeform = true;
    NurbsSolid ns; std::string w1; MixedSolid m;
    if (!freeform) { std::string w4 = "not tried"; if (revolvedReader() && revolvedReader()(b, tol, m, w4)) { out = std::move(m); way = "solid of revolution"; return true; } why = std::string(e.what()) + " | as a solid of revolution: " + w4; return false; }
    if (wholeNurbsSolidOfBrep(b, tol, ns, w1)) { out = toMixed(ns); way = "whole free-form surfaces"; return true; }
    std::string w2 = "not tried", w3 = "not tried", w4 = "not tried";
    if (prismReader() && prismReader()(b, tol, m, w3)) { out = std::move(m); way = "prism"; return true; }
    if (trimmedReader() && trimmedReader()(b, tol, m, w2)) { out = std::move(m); way = "whole solids and a formula"; return true; }
    if (revolvedReader() && revolvedReader()(b, tol, m, w4)) { out = std::move(m); way = "solid of revolution"; return true; }
    why = std::string(e.what()) + " | as whole free-form surfaces: " + w1 + " | as a prism: " + w3 + " | as whole solids and a formula: " + w2 + " | as a solid of revolution: " + w4; return false;
  }
}

struct AnyRead {
  bool ok = false; AnySolid solid;
  std::string way;   // of the reader so far (empty: it refused)
  std::string why;   // why the reader so far refused
  TbReadInfo tb;     // of the reading as a TbSolid (tried only where the reader so far refused)
  double tol = 0;    // the tolerance the reader so far was asked with (a length; 0: it was not asked)
  bool ownUnit = false;  // (anySolidsOfStep: read in its own unit of length, after the unit of the file refused it)
  StepLength length;     // (anySolidsOfStep: the unit of length the file states for the solid - to write it with: TbStepOptions::length)
};
// One solid of a file: by the reader so far, and only where that refuses, as a B-rep of trimmed faces.
// rel: the tolerance of reading as a part of the size of the solid - of both readings (readTolOfBrep, above).
// tol: 0 (the default) - the reader so far is asked with readRounding() * rel times the size of the solid; > 0 - a length of the
// caller's own, in the units of the file. Such a length is used only where it is not coarser than readCoarsest() of
// the size of the solid: beyond that the reader so far is not asked at all (it would be free to move a radius by a
// quarter of that - the ball of 3 mm in a file in metres, read at 1e-5 with another radius, 2026-12-22), the reason
// is told in `why`, and the solid is read as trimmed faces or not at all.
// What the reader so far throws that is no refusal of its own (anything but BoolError) counts as its refusal too.
inline AnyRead anyOfBrep(const LooseBrep& b, double tol = 0, double rel = readRel(), const SsiOptions& opt = SsiOptions()) {
  AnyRead r; MixedSolid m; const double size = readSizeOfBrep(b), t = readTolOfBrep(b, tol, rel);
  if (!(t > 0)) r.why = "nothing to measure the solid by (no tolerance of reading)";
  else if (!std::getenv("GEONEL_READ_ABS_TOL") && size > 0 && t > readCoarsest() * size) { char buf[200]; std::snprintf(buf, sizeof buf, "the tolerance given (%.3g) is %.3g of the size of the solid (%.3g): too coarse to read it by (at most %.3g of the size)", t, t / size, size, readCoarsest()); r.why = buf; }
  else {
    r.tol = t;
    try { if (mixedOfBrep(b, t, m, r.way, r.why)) { r.ok = true; r.solid = AnySolid(std::move(m)); return r; } }
    catch (const BoolError& e) { if (e.stage == "internal") throw; r.why = e.what(); }
    catch (const std::bad_alloc&) { throw; }
    catch (const std::exception& e) { r.why = e.what(); }
  }
  r.way.clear(); TbSolid T;
  try { if (tbSolidOfBrepAny(b, rel, T, r.tb, opt)) { r.ok = true; r.solid = AnySolid(std::move(T)); } }
  catch (const BoolError& e) { if (e.stage == "internal") throw; r.tb.why = e.what(); }
  catch (const std::bad_alloc&) { throw; }
  catch (const std::exception& e) { r.tb.why = e.what(); }
  return r;
}
// Every solid of a STEP file, in the order of the file; a solid that neither way reads is an entry with ok = false.
// The solids of ONE file are read in ONE unit of length (tbReadUnit, step_tb.hpp: the power of two below the size of
// the largest of them): a plane or a cylinder of the file that two of its solids share is then the same rational
// surface in both, and faces that are flush in the file are flush - in each solid's own unit they are rounded apart
// by 1e-12 of a unit, which no operation solves. A file of one solid is read as before, bit for bit (its own unit).
// (The unit is a global of the reader: set here and set back on every way out. The reader so far - MixedSolid - has
// no unit: it rounds lengths as absolute numbers.)
// A solid that is refused in the unit of the file and is smaller than that unit is read once more in its own unit
// (ownUnit = true: its planes need not be those of its neighbours then). The coarser unit moves a small solid more -
// of the 1,700 solids of the corpus, 4 that are read in their own unit were refused in the unit of their file.
namespace any_detail {
inline bool tbAgainInOwnUnit(const LooseBrep& b, double rel, TbSolid& T, TbReadInfo& info, const SsiOptions& opt) {
  const double file = tbReadUnit(); if (!(file > 0)) return false;
  double lo[3], hi[3]; if (!tbBoxOfBrep(b, lo, hi)) return false;
  const double d = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
  if (!std::isfinite(d) || !(d > 0) || tbUnitOf(d) == file) return false;  // (the same unit: the same refusal)
  struct Own { double file; TbShared* list; explicit Own(double f) : file(f), list(tbShared()) { tbReadUnit() = 0; tbShared() = nullptr; } ~Own() { tbReadUnit() = file; tbShared() = list; } } own(file);  // (in its own unit: without the list of the file's surfaces)
  TbSolid T2; TbReadInfo i2; bool ok = false;
  try { ok = tbSolidOfBrepAny(b, rel, T2, i2, opt); }
  catch (const BoolError& e) { if (e.stage == "internal") throw; }
  if (ok) { T = std::move(T2); info = std::move(i2); }  // (refused again: the reasons of the first reading stay)
  return ok;
}
struct UnitOfFile { double before; explicit UnitOfFile(const std::vector<LooseBrep>& bs) : before(tbReadUnit()) {
    if (before > 0) return;  // (a caller that has set a unit of its own: kept)
    double size = 0; for (const LooseBrep& b : bs) { double lo[3], hi[3]; if (!tbBoxOfBrep(b, lo, hi)) continue; const double d = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])); if (std::isfinite(d)) size = std::max(size, d); }
    if (bs.size() > 1 && size > 0) tbReadUnit() = tbUnitOf(size); }
  ~UnitOfFile() { tbReadUnit() = before; }
  UnitOfFile(const UnitOfFile&) = delete; UnitOfFile& operator=(const UnitOfFile&) = delete; };
// The list of the exact surfaces of the solids of one file read so far (TbShared, step_tb.hpp): a later solid takes a
// surface it shares with an earlier one from it. Made after UnitOfFile (the unit is that of the file), for a file of
// two solids or more; a caller's own list is kept. (GEONEL_TB_NOSHARED in the environment: no list - for comparing.)
struct SharedOfFile { TbShared list; TbShared* before; explicit SharedOfFile(size_t solids) : before(tbShared()) {
    if (before || solids < 2 || !(tbReadUnit() > 0) || std::getenv("GEONEL_TB_NOSHARED")) return;
    list.eps = tbSharedEps(tbReadUnit()); tbShared() = &list; }
  ~SharedOfFile() { tbShared() = before; }
  SharedOfFile(const SharedOfFile&) = delete; SharedOfFile& operator=(const SharedOfFile&) = delete; };
}
inline std::vector<AnyRead> anySolidsOfStep(const std::string& text, double tol = 0, double rel = readRel(), bool placed = false) {  // (tol, rel: as anyOfBrep)
  const std::vector<LooseBrep> bs = readStep(text, placed); const any_detail::UnitOfFile unit(bs); const any_detail::SharedOfFile shared(bs.size());
  std::vector<AnyRead> out;
  for (const LooseBrep& b : bs) { AnyRead r = anyOfBrep(b, tol, rel); r.length = b.length;
    if (!r.ok) { TbSolid T; if (any_detail::tbAgainInOwnUnit(b, rel, T, r.tb, SsiOptions())) { r.ok = true; r.ownUnit = true; r.solid = AnySolid(std::move(T)); } }
    out.push_back(std::move(r)); }
  return out;
}
// Every solid of a STEP file as a B-rep of trimmed faces (tbSolidOfBrepAny; the reader so far is not asked), in the
// order of the file and in one unit of length. ok = false with the reasons in `tb`: not read.
struct TbRead { bool ok = false; TbSolid solid; TbReadInfo tb; bool ownUnit = false; StepLength length; };  // (ownUnit, length: as in AnyRead)
inline std::vector<TbRead> tbSolidsOfStepAny(const std::string& text, double rel = readRel(), bool placed = false, const SsiOptions& opt = SsiOptions()) {
  const std::vector<LooseBrep> bs = readStep(text, placed); const any_detail::UnitOfFile unit(bs); const any_detail::SharedOfFile shared(bs.size()); std::vector<TbRead> out;
  for (const LooseBrep& b : bs) { TbRead r; r.length = b.length;
    try { r.ok = tbSolidOfBrepAny(b, rel, r.solid, r.tb, opt); }
    catch (const BoolError& e) { if (e.stage == "internal") throw; r.tb.why = e.what(); }
    if (!r.ok && any_detail::tbAgainInOwnUnit(b, rel, r.solid, r.tb, opt)) { r.ok = true; r.ownUnit = true; }
    out.push_back(std::move(r)); }
  return out;
}

// ---- a MixedSolid as a TbSolid
// The solid is written as a file would give it (writeStep: its surfaces by their kinds, its edges and vertices as
// numbers with 17 digits) and read as a B-rep of trimmed faces (tbSolidOfBrepAny), which proves all of it anew or
// refuses. The numbers pass through doubles once: the TbSolid is the MixedSolid up to the rounding of that (the planes
// and axes of a solid with short rational numbers come back as they were; nothing here says so in general). As a
// check, the volumes of the two must agree to 1e-9 of the solid's size cubed - else refused.
// false with the reason: not done (what writeStep or the reading refuses - above all tangent edges on cones, a
// vertex of four surfaces, and whatever of the free-form side has no surface a file can hold).
inline bool tbOfMixed(const MixedSolid& m, TbSolid& out, std::string& why, double rel = 1e-9, const SsiOptions& opt = SsiOptions()) {
  if (m.faces.empty()) { out = TbSolid(); return true; }
  if (hasBoxedVertices(m)) { why = "a solid whose vertices are known only as boxes"; return false; }
  std::vector<LooseBrep> bs;
  try { bs = readStep(writeStep(m, "operand")); }
  catch (const BoolError& e) { if (e.stage == "internal") throw; why = std::string("the solid cannot be written as a file would give it: ") + e.what(); return false; }
  if (bs.size() != 1) { why = "the solid written as a file would give it is not one solid there (" + std::to_string(bs.size()) + ")"; return false; }
  TbReadInfo info; TbSolid T;
  try { if (!tbSolidOfBrepAny(bs[0], rel, T, info, opt)) { why = "as a B-rep of trimmed faces: " + info.why + (info.whyTangent.empty() ? "" : " | with tangent edges: " + info.whyTangent); return false; } }
  catch (const BoolError& e) { if (e.stage == "internal") throw; why = std::string("as a B-rep of trimmed faces: ") + e.what(); return false; }
  const double vm = volume(m), vt = tbVolume(T).mean();
  if (!(std::fabs(vm - vt) <= 1e-9 * std::max(info.diag * info.diag * info.diag, std::fabs(vm)))) { why = "the solid as a B-rep of trimmed faces has another volume (" + std::to_string(vt) + " for " + std::to_string(vm) + ")"; return false; }
  out = std::move(T); return true;
}

// ---- the operations
inline double anyVolume(const AnySolid& s) { if (s.empty()) return 0; return s.isTb() ? tbVolume(s.tb()).mean() : volume(s.mixed()); }
// Is the boundary closed? MixedSolid: every edge used once each way (analyze). TbSolid: tbCheck proves it anew (every
// edge two faces in opposite directions, the rings close, every face a region of its surface).
inline bool anyClosed(const AnySolid& s) {
  if (s.empty()) return true;
  if (!s.isTb()) return analyze(s.mixed()).closed;
  try { tbCheck(s.tb()); } catch (const BoolError& e) { if (e.stage == "internal") throw; return false; }
  const TbVolume v = tbVolume(s.tb()); return v.spread() <= 1e-3 * std::fabs(v.mean());
}
// The two parts of a solid on either side of the plane n.x = d: [0] where n.x <= d, [1] the rest. The parts are of
// the kind of the solid.
inline std::array<AnySolid, 2> anyCut(const AnySolid& s, const V3& n, const Q& d, const SsiOptions& opt = SsiOptions()) {
  if (s.isTb()) { std::array<TbSolid, 2> p = tbCut(s.tb(), n, d, opt); return {AnySolid(std::move(p[0])), AnySolid(std::move(p[1]))}; }
  SolidSplit p = splitByPlane(s.mixed(), Plane{n, d}); return {AnySolid(std::move(p.below)), AnySolid(std::move(p.above))};
}
// A op B. Two MixedSolids: boolean(), the result a MixedSolid. Otherwise the result is a TbSolid: tbBoolean of the two
// as TbSolids (a MixedSolid among them through tbOfMixed). Refused with the reason where that cannot be done.
inline AnySolid anyBoolean(const AnySolid& A, const AnySolid& B, Op op, const SsiOptions& opt = SsiOptions()) {
  if (!A.isTb() && !B.isTb()) return AnySolid(boolean(A.mixed(), B.mixed(), op));
  TbSolid ta, tb; std::string why;
  if (!A.isTb()) { if (!tbOfMixed(A.mixed(), ta, why, 1e-9, opt)) throw any_detail::refuse("the first solid is of the engine so far, the second a B-rep of trimmed faces, and the first cannot be made one: " + why); }
  if (!B.isTb()) { if (!tbOfMixed(B.mixed(), tb, why, 1e-9, opt)) throw any_detail::refuse("the second solid is of the engine so far, the first a B-rep of trimmed faces, and the second cannot be made one: " + why); }
  const TbSolid& a = A.isTb() ? A.tb() : ta; const TbSolid& b = B.isTb() ? B.tb() : tb;
  return AnySolid(tbBoolean(a, b, op, opt));
}

}  // namespace geonel::exact
