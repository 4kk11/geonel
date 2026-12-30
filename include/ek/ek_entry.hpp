// ek_entry.hpp — the thin entrance for someone who USES the kernel (docs/USAGE.md; docs/DECISIONS.md 2026-12-22):
//
//   ekReadPair     one solid of each of two STEP files, read the way the measurements of real parts read two solids
//                  (tools/tb/tb_bool_step.cpp `pair`, tools/tb/tb_pair_out.cpp, tools/tb/tb_tool_step.cpp): as B-reps of
//                  trimmed faces, both in ONE unit of length (planes that the two share are then the same planes),
//                  the second with the list of the surfaces of the first. A solid refused so is read once more in its
//                  own unit, and after that by the reader so far (mixedOfBrep, tb_any.hpp). Which way read a solid is
//                  told (EkOperand::via) and need not be known: ekBoolean takes either kind.
//   ekReadOne      one solid of a file, alone.
//   ekBoolean      anyBoolean (tb_any.hpp) of two operands. Nothing of the operations is changed here.
//   ekClassify     a refusal - the stage and the text of a BoolError, or the reason a reader gave - as one of a few
//                  kinds for the user. The table is below, in this one place; tools/corpus/ek_refusal_census.py holds it
//                  against every refusal of the records of real parts (samples/realcorpus_v1_records/).
//
// Nothing here answers where the engines refuse: a refusal stays a refusal, with its text as it was.
#pragma once
#include "ek_label.hpp"
#include "tb_step_out.hpp"
#include <cstring>

namespace ek {

// ---- the kinds of refusal
// cat: the kind (what the user is told); sub: what within it (for tables). The kinds:
//   input_unreadable   a solid of a file is not read (sub: no_solid, tangent_freeform, tangent, freeform, budget,
//                      accuracy, unsupported, near, other; mixed: read only by the reader so far, and the
//                      other solid is one of trimmed faces - anyBoolean cannot bring the two together; the tool adds: file, units)
//   near_contact       the two solids nearly touch, or surfaces nearly pass through one point: not decided exactly
//   unsupported_config a placement that is not solved yet (sub: flush, tangent, patch_border, other)
//   not_a_solid        the result would not be a solid (two parts of it touch along an edge only)
//   budget             a search ran out of its budget
//   timeout            the limit of time (the tool's)
//   output_refused     the result is not written as a STEP file (the writer refuses it)
//   internal           a check of the kernel's own did not pass (a result is never passed on then)
//   other              none of the above (counted, never hidden)
enum class EkPhase { Read, Boolean, Write };

namespace entry_detail {
// The table: the first rule of the phase whose needle (and `also`, when given) is part of the text. Order matters.
struct Rule { EkPhase phase; const char* needle; const char* also; const char* cat; const char* sub; };
inline const std::vector<Rule>& rules() {
  static const std::vector<Rule> R = {
    // -- reading a solid of a file
    {EkPhase::Read, "holds no solid", nullptr, "input_unreadable", "no_solid"},
    {EkPhase::Read, "a tangent edge", "free-form", "input_unreadable", "tangent_freeform"},
    {EkPhase::Read, "a tangent edge", "B-spline", "input_unreadable", "tangent_freeform"},
    {EkPhase::Read, "a tangent edge", nullptr, "input_unreadable", "tangent"},
    {EkPhase::Read, "its two faces touch", nullptr, "input_unreadable", "tangent"},
    {EkPhase::Read, "of the kind B_SPLINE_SURFACE", nullptr, "input_unreadable", "freeform"},
    {EkPhase::Read, "of the kind SURFACE_OF_", nullptr, "input_unreadable", "freeform"},
    {EkPhase::Read, "OFFSET_SURFACE", nullptr, "input_unreadable", "freeform"},
    {EkPhase::Read, "free-form", nullptr, "input_unreadable", "freeform"},
    {EkPhase::Read, "ran out of its budget", nullptr, "input_unreadable", "budget"},
    {EkPhase::Read, "is not on the surfaces of its two faces", nullptr, "input_unreadable", "accuracy"},
    {EkPhase::Read, "do not pass through one point", nullptr, "input_unreadable", "accuracy"},
    {EkPhase::Read, "no branch of the intersection of its two surfaces", nullptr, "input_unreadable", "accuracy"},
    {EkPhase::Read, "further away than the tolerance", nullptr, "input_unreadable", "accuracy"},
    {EkPhase::Read, "have no common point", nullptr, "input_unreadable", "accuracy"},
    {EkPhase::Read, "does not say clearly", nullptr, "input_unreadable", "accuracy"},
    {EkPhase::Read, "the exact surfaces do not cross", nullptr, "input_unreadable", "accuracy"},
    {EkPhase::Read, "is not the curve of its two surfaces", nullptr, "input_unreadable", "accuracy"},
    {EkPhase::Read, "cannot be put through one point", nullptr, "input_unreadable", "accuracy"},
    {EkPhase::Read, "not yet)", nullptr, "input_unreadable", "unsupported"},
    {EkPhase::Read, "not taken in", nullptr, "input_unreadable", "unsupported"},
    {EkPhase::Read, "lies on an edge of a patch", nullptr, "input_unreadable", "unsupported"},
    {EkPhase::Read, "shared by more than two patches", nullptr, "input_unreadable", "unsupported"},
    {EkPhase::Read, "no proof at the smallest", nullptr, "input_unreadable", "near"},
    {EkPhase::Read, "can be told apart", nullptr, "input_unreadable", "near"},
    {EkPhase::Read, "", nullptr, "input_unreadable", "other"},
    // -- the Boolean (and a cut by a plane)
    {EkPhase::Boolean, "cannot be made one", nullptr, "input_unreadable", "mixed"},  // (anyBoolean: a solid that only the reader so far reads, with one of trimmed faces)
    {EkPhase::Boolean, "ran out of its budget", nullptr, "budget", ""},
    {EkPhase::Boolean, "(the result is not a solid there)", nullptr, "not_a_solid", ""},
    {EkPhase::Boolean, "flush faces", nullptr, "unsupported_config", "flush"},
    {EkPhase::Boolean, "a plane touches a cylinder", nullptr, "unsupported_config", "tangent"},
    {EkPhase::Boolean, "the plane of the cut is the plane of a face", nullptr, "unsupported_config", "flush"},
    {EkPhase::Boolean, "a pole of a patch", nullptr, "unsupported_config", "patch_border"},
    {EkPhase::Boolean, "runs along a side of a patch", nullptr, "unsupported_config", "patch_border"},
    {EkPhase::Boolean, "(not yet)", "tangent edge", "unsupported_config", "tangent"},
    {EkPhase::Boolean, "(not yet)", "touch", "unsupported_config", "tangent"},
    {EkPhase::Boolean, "(not yet)", "in the plane of a face", "unsupported_config", "flush"},
    {EkPhase::Boolean, "(not yet)", nullptr, "unsupported_config", "other"},
    {EkPhase::Boolean, "cannot be told apart", nullptr, "near_contact", ""},
    {EkPhase::Boolean, "than can be told apart", nullptr, "near_contact", ""},
    {EkPhase::Boolean, "no proof at the smallest", nullptr, "near_contact", ""},
    {EkPhase::Boolean, "(no proof that they cross)", nullptr, "near_contact", ""},
    {EkPhase::Boolean, "is not decided", nullptr, "near_contact", ""},
    {EkPhase::Boolean, "is not told by a line across the patch", nullptr, "near_contact", ""},
    {EkPhase::Boolean, "tangent edge", nullptr, "unsupported_config", "tangent"},
    {EkPhase::Boolean, "lies on an edge of a patch", nullptr, "unsupported_config", "patch_border"},
    {EkPhase::Boolean, "an edge of a patch lies in", nullptr, "unsupported_config", "patch_border"},
    {EkPhase::Boolean, "shared by more than two patches", nullptr, "unsupported_config", "patch_border"},
    {EkPhase::Boolean, "inside a face at one end and outside at the other", nullptr, "unsupported_config", "other"},
    {EkPhase::Boolean, "do not close up at a vertex", nullptr, "internal", "check"},
    {EkPhase::Boolean, "reaches beyond the border of its surface", nullptr, "internal", "check"},
    {EkPhase::Boolean, "", nullptr, "other", ""},
    // -- writing the result
    {EkPhase::Write, "", nullptr, "output_refused", ""},
  };
  return R;
}
}  // namespace entry_detail

// stage: BoolError::stage ("" where there is none: a reader's reason). "internal" is always the kind internal.
inline EkClass ekClassify(EkPhase phase, const std::string& stage, const std::string& why) {
  if (stage == "internal") return {"internal", ""};
  for (const entry_detail::Rule& r : entry_detail::rules()) {
    if (r.phase != phase) continue;
    if (why.find(r.needle) == std::string::npos) continue;
    if (r.also && why.find(r.also) == std::string::npos) continue;
    return {r.cat, r.sub};
  }
  return {"other", ""};
}

// ---- reading
struct EkOperand {
  bool ok = false; AnySolid solid;
  std::string via;        // "tb", "tangent" (B-rep of trimmed faces), "mixed" (the reader so far); empty: not read
  std::string why;        // not read: the reasons, as the readers gave them
  bool ownUnit = false;   // read in its own unit of length, after the unit of the pair refused it
  size_t fileFaces = 0, faces = 0; double volume = 0, seconds = 0;
  StepLength length;      // the unit of length its file states
};

namespace entry_detail {
inline double clock() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
// the box of the points of a solid's edges, as tools/tb/tb_bool_step.cpp `sizeOf` measures it (the tolerance of reading
// is a part of its diagonal)
inline bool sizeOf(const LooseBrep& b, double lo[3], double hi[3]) {
  for (int c = 0; c < 3; ++c) { lo[c] = 1e300; hi[c] = -1e300; }
  for (const LooseBFace& fc : b.faces) for (const auto& l : fc.loops) for (const LooseUse& u : l) { if (u.edge < 0 || u.edge >= (int)b.edges.size()) continue; const LooseEdge& e = b.edges[(size_t)u.edge]; if (e.v0 < 0 || e.v1 < 0) continue; for (const auto& x : steptrim_detail::edgePoints(b, e, 32)) for (size_t c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], x[c]); hi[c] = std::max(hi[c], x[c]); } }
  if (!(lo[0] <= hi[0])) return tbBoxOfBrep(b, lo, hi);  // (a solid without edges: a whole sphere or torus)
  return true;
}
inline double diagOf(const LooseBrep& b) { double lo[3], hi[3]; if (!sizeOf(b, lo, hi)) return 0; const double d = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])); return std::isfinite(d) ? d : 0; }
// tools/tb/tb_bool_step.cpp `readSolid`, line for line: tbSolidOfBrep, then (a tangent edge, points of an edge off its
// surfaces, a vertex in which curves touch) ttSolidOfBrep - each with the list of the pair's surfaces, then without.
inline bool readTb(const LooseBrep& b, double tol, TbSolid& T, std::string& why, std::string& via) {
  via = "tb"; if (tbReadShared([&]() -> bool { why.clear(); return tbSolidOfBrep(b, tol, T, why); })) return true;
  const bool offPoints = why.find("a point of an edge is not on the surfaces of its two faces") != std::string::npos || why.find("no branch of the intersection of its two surfaces lies along its points") != std::string::npos;
  if (why.find("tangent edge") == std::string::npos && !offPoints && !ttKissInBrep(b, tol)) { via.clear(); return false; }
  std::string why2; via = "tangent"; if (tbReadShared([&]() -> bool { why2.clear(); return ttSolidOfBrep(b, tol, T, why2); })) return true;
  why += " | with tangent edges: " + why2; via.clear(); return false;
}
inline void measure(EkOperand& o) {
  if (o.solid.isTb()) { o.faces = tbCounts(o.solid.tb()).faces; o.volume = tbVolume(o.solid.tb()).mean(); }
  else { o.faces = o.solid.mixed().faces.size(); o.volume = volume(o.solid.mixed()); }
}
// one solid, in the unit of length and with the list that are set now (none: its own unit)
inline EkOperand readOperand(const LooseBrep& b, double rel) {
  EkOperand o; o.fileFaces = b.faces.size(); o.length = b.length; const double t0 = clock(), diag = diagOf(b);
  if (!(diag > 0)) { o.why = "nothing to measure the solid by (no edges, and no whole sphere or torus)"; o.seconds = clock() - t0; return o; }
  TbSolid T; bool ok = false;
  try { ok = readTb(b, rel * diag, T, o.why, o.via); }
  catch (const BoolError& e) { if (e.stage == "internal") throw; o.why = e.what(); o.via.clear(); }
  if (!ok) {  // (as tbSolidsOfStepAny: once more in its own unit, where that is another unit)
    TbReadInfo info; try { if (any_detail::tbAgainInOwnUnit(b, rel, T, info, SsiOptions())) { ok = true; o.ownUnit = true; o.via = info.via; } } catch (const BoolError& e) { if (e.stage == "internal") throw; }
  }
  if (ok) { o.ok = true; o.why.clear(); o.solid = AnySolid(std::move(T)); measure(o); o.seconds = clock() - t0; return o; }
  // (the reader so far. Its tolerance is a LENGTH: a tenth (readRounding) of the part of the size of the solid above - not 1e-5 of
  //  whatever unit the file has, which is 0.3% of a ball of 3 mm in a file in metres: that ball was read with
  //  another radius, 2/667 m for 0.003 m, and the volume of a result was off by 1e-4 of itself (2026-12-22; found by
  //  Rhino's volume in tools/rhino/geonel_rhino_test.py, kept as samples/geonel/rhino8_ball_m.step in tests_geonel).
  //  The rule is tb_any.hpp's, in one place: readTolOfSize - with the size as it is measured here.)
  MixedSolid m; std::string way, whyM;
  try { if (mixedOfBrep(b, readTolOfSize(diag, 0, rel), m, way, whyM)) { o.ok = true; o.via = "mixed"; o.why.clear(); o.solid = AnySolid(std::move(m)); measure(o); o.seconds = clock() - t0; return o; } }
  catch (const BoolError& e) { if (e.stage == "internal") throw; }
  catch (const std::bad_alloc&) { throw; }
  catch (const std::exception&) {}
  o.via.clear(); o.seconds = clock() - t0; return o;  // (why: the reasons of the reading as trimmed faces - what the kinds are told from)
}
}  // namespace entry_detail

// One solid of a file, alone (in its own unit of length). rel: the tolerance of reading as a part of its size.
inline EkOperand ekReadOne(const LooseBrep& b, double rel = readRel()) {
  struct Alone { double unit; TbShared* list; Alone() : unit(tbReadUnit()), list(tbShared()) { tbReadUnit() = 0; tbShared() = nullptr; } ~Alone() { tbReadUnit() = unit; tbShared() = list; } } alone;
  return entry_detail::readOperand(b, rel);
}
// One solid of each of two files (or two solids of one file), for a Boolean of the two. The files must state the same
// unit of length - the numbers are taken as they stand (the caller checks: EkOperand::length).
inline void ekReadPair(const LooseBrep& a, const LooseBrep& b, EkOperand& A, EkOperand& B, double rel = readRel()) {
  struct Pair { double unit; TbShared* list; TbShared mine; Pair() : unit(tbReadUnit()), list(tbShared()) {} ~Pair() { tbReadUnit() = unit; tbShared() = list; } } pair;
  const double size = std::max(entry_detail::diagOf(a), entry_detail::diagOf(b));
  if (size > 0) tbReadUnit() = tbUnitOf(size);
  if (tbReadUnit() > 0) { pair.mine.eps = tbSharedEps(tbReadUnit()); tbShared() = &pair.mine; }
  A = entry_detail::readOperand(a, rel);
  B = entry_detail::readOperand(b, rel);
}
// A op B, whatever the kinds of the two (anyBoolean). Throws BoolError where the engines refuse.
inline AnySolid ekBoolean(const EkOperand& A, const EkOperand& B, Op op) {
  if (!A.ok || !B.ok) throw BoolError("input", "an operand that was not read");
  return anyBoolean(A.solid, B.solid, op);
}

}  // namespace ek
