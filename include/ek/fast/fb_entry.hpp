// fast/fb_entry.hpp — two STEP texts in, the STEP text of the Boolean out: the fast engine as an entrance uses it
// (tools/geonel.cpp asks this first and the exact engine only where it does not answer).
//
// An answer counts only when all of this holds (each costs about as much as the Boolean itself: milliseconds):
//   fastCheck   (inside fastBoolean) the result is a closed solid on its surfaces
//   one solid   its shells share no material, a void lies in the material, each face of a closed surface has its material inside (fcheck::oneSolidFault)
//   sums        the companion operation is solved too, and |A u B| + |A n B| = |A| + |B|, |A - B| + |A n B| = |A| within
//               `sums` of |A| + |B|. A companion that is refused is said (FastAnswer::sums = -1), it does not refuse the result
//   bounds      the volume lies between what is possible for the operation
//   read back   the text, read by the reader again: as many faces, the same volume
// It never throws: `ok` false and why.
//
// fastManyAnswer: the same for any number of solids (fb_many.hpp): ALL solids of the files `a`, and of the files `b`.
//   Union          everything of a and b, one
//   Intersection   without b: what is common to all of a; with b: of each solid of a what lies in some solid of b
//   Difference     each solid of a without any solid of b
// Several solids of a stay several solids (as Rhino's BooleanDifference keeps them), but for the union.
#pragma once
#include "fb_boolean.hpp"
#include "fb_chamfer.hpp"
#include "fb_fillet_fit.hpp"
#include "fb_fillet_vary.hpp"
#include "fb_make.hpp"
#include "fb_par.hpp"
#include "fb_many.hpp"
#include "fb_split.hpp"
#include "fb_step_in.hpp"
#include "fb_step_out.hpp"
#include "fb_swallow.hpp"
#include "fb_volume.hpp"

namespace fb {

// a solid in another unit of length: the same body in other numbers. false, and nothing done: one of the units is not known
inline bool toUnit(Solid& S, double metres, const std::string& name) { const double m = S.unitInMetres; if (!(m > 0) || !(metres > 0)) return false; if (std::fabs(m - metres) > 1e-12 * metres) S = moved(S, Frame(), m / metres); S.unitInMetres = metres; S.unit = name; return true; }

struct FastLimits { double sums = 1e-5, back = 1e-5; int merge = 1; bool contacts = false; };  // merge: Options::merge (1: neighbours on one plane become one face). contacts: Options::contacts, a result that touches itself is given and the places told (fastAnswer only)
struct FastOperand { bool read = false; size_t faces = 0; double volume = 0; std::string why; };
struct FastAnswer {
  bool ok = false, empty = false; std::string kind, why;         // not ok: kind as FastError::kind, or read / solid / units / sums / back
  FastOperand a, b; std::string unit; double unitInMetres = 0; bool unitStated = true, placesDiffer[2] = {false, false};
  size_t faces = 0; double volume = 0, sums = -1; bool touching = false; std::string text;  // sums: how far the volumes miss the identity, of |A| + |B|; -1: not told. touching: the union of two that only touch, both as they are
  double tRead = 0, tBool = 0, tWrite = 0, tCheck = 0;
  bool untold = false;  // contacts were asked for, and not every place of touch is among them
  std::vector<Contact> contacts; std::vector<size_t> facesOf;  // the places where the result touches itself, in the unit of a; their faces are counted through the solids of the text one after the other, facesOf: how many each of those has
  std::string notOne; };  // notOne: the result is not one solid (fcheck::oneSolidFault), as an operand was not either: said, not refused

// can the file place a solid at all (an assembly usage, a mapped item, a transformation between representations)
inline bool mayPlace(const std::string& t) { return t.find("MAPPED_ITEM") != std::string::npos || t.find("ITEM_DEFINED_TRANSFORMATION") != std::string::npos || t.find("NEXT_ASSEMBLY_USAGE_OCCURRENCE") != std::string::npos; }

namespace fentry {
// how finely the companion is measured, whose volume is only compared with the sum of the others: no piece of an edge is off by more than a 100,000th
// of what is let pass there. (The result, and the result read back, are measured as finely as ever: whether a shell holds anything is told by that)
inline double fineFor(double pass, double sum, double size) { return std::min(1e-9, std::max(1e-13, 1e-5 * pass * sum / (size * size * size))); }
struct Compared { fvol::Memo* const M = fvol::Memo::now(); const double was; explicit Compared(double fine) : was(M ? M->fine : 0) { if (M) M->fine = std::max(was, fine); } ~Compared() { if (M) M->fine = was; } Compared(const Compared&) = delete; Compared& operator=(const Compared&) = delete; };
// while it stands, a face that is in every number one of those is not measured again (fvol::Twins)
struct Like { fvol::Memo* const M = fvol::Memo::now(); explicit Like(const fvol::Twins& t) { if (M) M->twins = &t; } ~Like() { if (M) M->twins = nullptr; } Like(const Like&) = delete; Like& operator=(const Like&) = delete; };
inline double inMillimetres(double metres) { const double k = metres * 1000; return std::fabs(k - 1) <= 1e-12 ? 1 : k; }  // (as fout::Writer::all)
// the volume of S from the point c, both told in another unit: S stays as it is, so that what was measured of it holds
inline double volumeIn(const Solid& S, double metres, const P3& c, double size) { const double k = S.unitInMetres > 0 ? metres / S.unitInMetres : 1; if (std::fabs(k - 1) <= 1e-12) return volumeFrom(S, c, size); return volumeFrom(S, c * k, size * k) / (k * k * k); }
}
inline FastAnswer fastAnswer(const std::string& ta, const std::string& tb, size_t ka, size_t kb, Op op, bool placed = false, const FastLimits& L = {}) { Curve::Seen::forget();
  FastAnswer r; auto clock = [] { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
  auto no = [&](const char* kind, const std::string& why) { r.ok = false; r.kind = kind; r.why = why; r.text.clear(); return r; };
  try {
    double t = clock(); ReadOptions O; O.placed = placed; Solid S[2]; const std::string* text[2] = {&ta, &tb}; const size_t k[2] = {ka, kb}; FastOperand* w[2] = {&r.a, &r.b};
    fvol::Memo memo; struct In { std::vector<StepSolid> v; bool differ = false; decltype(fvol::Memo::seen) seen; } in[2];  // (what the reading measures is not measured again: most faces go into the results as they are)
    auto read = [&](int i) { std::vector<StepSolid>& v = in[i].v; { fvol::Memo own(true); v = readStepFast(*text[i], O); in[i].seen = std::move(own.seen); } if (k[i] >= v.size()) return;  // (each its own, a before b: the same whichever is read first)
      if (!placed && mayPlace(*text[i])) { ReadOptions Q; Q.placed = true; const std::vector<StepSolid> p = readStepFast(*text[i], Q); bool d = p.size() != v.size();
        for (size_t j = 0; j < p.size() && !d; ++j) if (p[j].ok && v[j].ok) { const Box x = fvol::edgeBox(p[j].s), y = fvol::edgeBox(v[j].s); d = dist(x.lo, y.lo) + dist(x.hi, y.hi) > 1e-9 * y.size(); }
        in[i].differ = d; } };
    par::Task second([&] { read(1); }); read(0);  // (side by side; what is wrong with a is told first)
    for (int i = 0; i < 2; ++i) { if (i) second.wait(); memo.seen.merge(in[i].seen); if (k[i] >= in[i].v.size()) return no("solid", "no such solid in the file"); StepSolid& s = in[i].v[k[i]]; r.placesDiffer[i] = in[i].differ;
      if (!s.ok) { w[i]->why = s.why; return no("read", std::string(i ? "solid b: " : "solid a: ") + s.why); }
      S[i] = std::move(s.s); const double V = s.volume; if (!(V > 0) || !std::isfinite(V)) return no("read", std::string(i ? "solid b" : "solid a") + ": its volume is not told"); w[i]->read = true; w[i]->faces = S[i].f.size(); w[i]->volume = V;
      if (!(S[i].unitInMetres > 0)) { S[i].unitInMetres = 0.001; S[i].unit = "millimetre"; r.unitStated = false; } }
    if (std::fabs(S[0].unitInMetres - S[1].unitInMetres) > 1e-12 * S[0].unitInMetres) { if (!r.unitStated) return no("units", "the two files are of different units of length, one of them does not state its own"); toUnit(S[1], S[0].unitInMetres, S[0].unit); r.b.volume = fastVolume(S[1]); }  // (all in the unit of a)
    r.unit = S[0].unit; r.unitInMetres = S[0].unitInMetres; r.tRead = clock() - t;
    t = clock(); Also also; also.op = op == Op::Intersection ? Op::Difference : Op::Intersection;  // the companion for the check, from the same sections
    Options bo; bo.merge = L.merge; bo.apart = &r.touching; if (L.contacts) { bo.contacts = &r.contacts; bo.untold = &r.untold; } Solid R = fastBoolean(S[0], S[1], op, bo, &also); r.tBool = clock() - t; r.empty = R.f.empty(); r.faces = R.f.size();
    const double VA = r.a.volume, VB = r.b.volume, sum = VA + VB, eps = L.sums * sum;
    t = clock(); r.volume = r.empty ? 0 : fastVolume(R); if (!std::isfinite(r.volume) || (!r.empty && !(r.volume > 0))) return no("check", "the volume of the result is not told");
    // one solid: asked of the result and of it read back (fastCheck in fastBoolean asks this only where told to). Where an operand is not one solid
    // either (shells that lie in one another, in a file as it is), the result is not refused for it: said in notOne
    bool one = true; if (!r.empty) { const std::string w = fcheck::oneSolidFault(R); if (!w.empty()) { std::string in; for (int i = 0; i < 2; ++i) { const std::string x = fcheck::oneSolidFault(S[i]); if (!x.empty()) in += std::string(in.empty() ? "" : "; ") + (i ? "b: " : "a: ") + x; }
        if (in.empty()) return no("check", "the result is not one solid: " + w); r.notOne = w + " (as the operands: " + in + ")"; one = false; } }
    const double lo = op == Op::Union ? std::max(VA, VB) : op == Op::Difference ? std::max(0.0, VA - VB) : 0, hi = op == Op::Union ? sum : op == Op::Difference ? VA : std::min(VA, VB);
    if (r.volume < lo - eps || r.volume > hi + eps) return no("sums", "the volume of the result is not possible for this operation");
    // two checks side by side: the companion is measured (on another thread, ahead) while the result is written and read back here
    const Middle M = middle({&S[0], &S[1]}); struct Side { Solid C; std::unique_ptr<fvol::Ahead> c, a, b; bool ok = false; } side; fvol::Known known; known.fine = fentry::fineFor(L.sums, sum, M.size);
    par::Task companion([&] { try { side.C = also.ok ? std::move(also.s) : [&] { std::vector<Contact> l; Options co; if (L.contacts) co.contacts = &l; return fastBoolean(S[0], S[1], also.op, co); }(); } catch (const FastError&) { return; }
      auto ahead = [&](const Solid& Q) { return std::make_unique<fvol::Ahead>(Q, M.c, M.size, false, &known); }; side.c = ahead(side.C); side.a = ahead(S[0]); if (op == Op::Union) side.b = ahead(S[1]); side.ok = true; });
    double tw = 0; bool toFace = true; std::string bad; std::exception_ptr thrown;
    auto back = [&] {  // the result as a text, and that text read again; bad: why it is not the same
      const double t0 = clock(); WriteOptions W; W.name = "geonel result"; W.toFace = toFace; WriteReport rep; r.text = writeStepFast(R, W, &rep); r.faces = rep.faces; tw += clock() - t0;  // (slivers below 1e-7 m are not written: fb_tidy.hpp)
      size_t nf = 0; double v = 0; bad.clear(); Solid again; r.facesOf.clear(); const double want = volumeFrom(R, M.c, M.size); const fvol::Twins twins({&R}, fentry::inMillimetres(R.unitInMetres), M.size); const fentry::Like like(twins); try { for (StepSolid& s : readStepFast(r.text)) { if (!s.ok) { bad = "the file of the result is not read back: " + s.why; break; } if (!R.contacts.empty()) { toUnit(s.s, R.unitInMetres, R.unit); ftouch::share(R, {&s.s}); } if (one) { const std::string x = fcheck::oneSolidFault(s.s); if (!x.empty()) { bad = "the file of the result, read back, is not one solid: " + x; break; } } nf += s.s.f.size(); v += fentry::volumeIn(s.s, R.unitInMetres, M.c, M.size); if (!R.contacts.empty()) { r.facesOf.push_back(s.s.f.size()); again = beside(std::move(again), s.s); again.contacts.clear(); } }
        if (bad.empty() && !R.contacts.empty()) { r.contacts = R.contacts; try { ftouch::follow(R, again, r.contacts, R.tol); } catch (const FastError&) { bad = "the file of the result, read back, does not touch itself where the result does"; } } } catch (const FastError& e) { bad = std::string("the file of the result is not read back: ") + e.what(); }
      if (bad.empty() && (nf != r.faces || !(std::fabs(v - want) <= L.back * sum))) bad = "the file of the result, read back, is another solid"; };
    if (!r.empty) { if (R.unit.empty()) R.unit = r.unit; if (!(R.unitInMetres > 0)) R.unitInMetres = r.unitInMetres; try { back(); } catch (...) { thrown = std::current_exception(); } }
    companion.wait();
    if (side.ok) { const fentry::Compared compared(known.fine); const double v = volumeFrom(side.C, *side.c), a = volumeFrom(S[0], *side.a), want = op == Op::Union ? a + volumeFrom(S[1], *side.b) : a;  // (all from one point: where edges lie a little off their faces the volume depends on it)
      if (std::isfinite(v)) { r.sums = std::fabs(volumeFrom(R, M.c, M.size) + v - want) / sum; if (r.sums > L.sums) { char m[160]; std::snprintf(m, sizeof m, "the volumes of the result and of its companion miss the sum by %.2g of the two solids", r.sums); return no("sums", m); } } }
    if (thrown) std::rethrow_exception(thrown);
    if (!bad.empty()) { toFace = false; back(); }  // (a file that is not read back as the same solid: once more with its surfaces as they are)
    r.tWrite = tw; r.tCheck = clock() - t - tw; if (!bad.empty()) return no("back", bad);
    r.ok = true; return r;
  } catch (const FastError& e) { return no(e.kind.c_str(), e.what()); } catch (const std::exception& e) { return no("internal", e.what()); }
}

struct FastPart { size_t faces = 0; double volume = 0; int from = -1, side = 0; };  // from: the solid of a it is a part of (-1: of all); side: of the surface that cut it (fastSplitAnswer)
struct FastManyAnswer {
  bool ok = false, empty = false; std::string kind, why; std::vector<FastOperand> a, b; std::string unit; double unitInMetres = 0; bool unitStated = true, placesDiffer = false;
  std::vector<FastPart> parts; size_t faces = 0, solids = 0; double volume = 0, sums = 0; int steps = 0, putOff = 0, touching = 0, unchecked = 0; std::string text; double tRead = 0, tBool = 0, tWrite = 0, tCheck = 0;
  FilletFits fits; double tFit = 0; std::vector<P3> ridgeAt, choiceAt; std::vector<std::vector<int>> choiceOrder; std::vector<std::string> choiceKinds; struct Beyond { bool wider = false; size_t swallowed = 0, cutEdges = 0, cutFaces = 0; double cutDeep = 0; P3 cutAt; bool any() const { return wider || swallowed || cutEdges || cutFaces; } } beyond; };  // choiceAt: corners of a fillet whose shape depends on which edge is rounded first (FilletReport::choiceAt), in the unit of the file. choiceOrder: of each, the edges in the order that makes the shape given (empty: not known); choiceKinds: the same, + an edge that stands out, - a hollow one. ridgeAt: where a fillet (a chamfer) used up a narrow face and its two blends meet in a sharp line nobody asked for, a place each (FilletReport::ridgeAt), in the unit of the file. beyond: what a chamfer cut that nobody asked for (ChamferReport); of a fillet, the edges and faces nobody asked for that the ball cut or ran past (FilletReport::cutEdges), and wider where the ball is wider than a face beside an edge and that face is gone (filletOver, fb_swallow.hpp; swallowed: how many). fits: (of a fillet that is refused: the radii that were solved instead, in the unit of the file)

namespace fentry {

inline double clock() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
struct No { std::string kind, why; };

// all solids of the texts; one that is not read: No
inline std::vector<Solid> solidsOf(const std::vector<std::string>& texts, bool placed, const char* which, FastManyAnswer& r, std::vector<FastOperand>& told) {
  std::vector<Solid> out; ReadOptions O; O.placed = placed;
  for (size_t i = 0; i < texts.size(); ++i) { std::vector<StepSolid> v = readStepFast(texts[i], O); if (!placed && mayPlace(texts[i])) r.placesDiffer = true;
    for (size_t k = 0; k < v.size(); ++k) { StepSolid& q = v[k]; const std::string nm = std::string("file ") + std::to_string(i + 1) + " of " + which + ", solid " + std::to_string(k); told.push_back({}); FastOperand& w = told.back(); if (!q.ok) { w.why = q.why; throw No{"read", nm + ": " + q.why}; }
      if (!(q.volume > 0) || !std::isfinite(q.volume)) throw No{"read", nm + ": its volume is not told"}; w.read = true; w.faces = q.s.f.size(); w.volume = q.volume;
      if (!(q.s.unitInMetres > 0)) { q.s.unitInMetres = 0.001; q.s.unit = "millimetre"; r.unitStated = false; }
      if (!(r.unitInMetres > 0)) { r.unitInMetres = q.s.unitInMetres; r.unit = q.s.unit; } else if (std::fabs(r.unitInMetres - q.s.unitInMetres) > 1e-12 * r.unitInMetres) { if (!r.unitStated) throw No{"units", "the files are of different units of length, one of them does not state its own"}; toUnit(q.s, r.unitInMetres, r.unit); w.volume = fastVolume(q.s); }
      out.push_back(std::move(q.s)); } }
  return out; }

// the parts written, read back and counted

inline void put(FastManyAnswer& r, std::vector<Solid>& parts, const FastLimits& L, double sum, const char* name) {
  double t = clock(); for (size_t i = 0; i < parts.size(); ++i) { Solid& s = parts[i]; if (s.unit.empty()) s.unit = r.unit; if (!(s.unitInMetres > 0)) s.unitInMetres = r.unitInMetres; const double v = fastVolume(s); if (!(v > 0) || !std::isfinite(v)) throw No{"check", "the volume of a part is not told"}; r.parts[i].volume = v; r.parts[i].faces = s.f.size(); r.volume += v; }
  r.tCheck += clock() - t; r.empty = parts.empty(); if (r.empty) return;
  Box b; std::vector<const Solid*> as; for (const Solid& s : parts) { as.push_back(&s); const Box q = fvol::edgeBox(s); b.add(q.lo); b.add(q.hi); } const P3 c = (b.lo + b.hi) * 0.5; double want = 0; for (const Solid& s : parts) want += volumeFrom(s, c, b.size());
  const fvol::Twins twins(as, inMillimetres(r.unitInMetres), b.size());
  for (bool toFace : {true, false}) { t = clock(); WriteOptions W; W.name = name; W.toFace = toFace; WriteReport rep; r.text = writeStepFast(parts, W, &rep); r.faces = rep.faces; r.solids = rep.solids; r.tWrite += clock() - t; t = clock();
    size_t nf = 0; double v = 0; std::string bad; const Like like(twins); try { for (StepSolid& s : readStepFast(r.text)) { if (!s.ok) { bad = "the file of the result is not read back: " + s.why; break; } nf += s.s.f.size(); v += volumeIn(s.s, r.unitInMetres, c, b.size()); } } catch (const FastError& e) { bad = std::string("the file of the result is not read back: ") + e.what(); }
    r.tCheck += clock() - t; if (bad.empty() && (nf != r.faces || !(std::fabs(v - want) <= L.back * sum))) bad = "the file of the result, read back, is another solid"; if (bad.empty()) return; if (!toFace) throw No{"back", bad}; } }

template <class F> FastManyAnswer guarded(F f) {
  const fvol::Memo memo; FastManyAnswer r; auto no = [&](const std::string& k, const std::string& w) { r.ok = false; r.kind = k; r.why = w; r.text.clear(); };
  try { f(r); r.ok = true; } catch (const No& e) { no(e.kind, e.why); } catch (const FastError& e) { no(e.kind, e.what()); } catch (const std::exception& e) { no("internal", e.what()); }
  return r; }

}  // namespace fentry

inline FastManyAnswer fastManyAnswer(const std::vector<std::string>& ta, const std::vector<std::string>& tb, Op op, bool placed = false, const FastLimits& L = {}) { Curve::Seen::forget();
  return fentry::guarded([&](FastManyAnswer& r) {
    double t = fentry::clock(); std::vector<Solid> A = fentry::solidsOf(ta, placed, "a", r, r.a), B = fentry::solidsOf(tb, placed, "b", r, r.b); r.tRead = fentry::clock() - t; if (A.empty()) throw fentry::No{"input", "no solid is given"};
    double sum = 0; for (const FastOperand& q : r.a) sum += q.volume; for (const FastOperand& q : r.b) sum += q.volume;
    t = fentry::clock(); ManyOptions M; M.bo.merge = L.merge; M.sums = L.sums; std::vector<Solid> out;
    auto take = [&](Many m, int from) { r.steps += m.steps; r.putOff += m.putOff; r.touching += m.touching; r.unchecked += m.unchecked; r.sums = std::max(r.sums, m.worst); for (Solid& s : m.s) { FastPart q; q.from = from; r.parts.push_back(q); out.push_back(std::move(s)); } };
    if (op == Op::Union) { for (Solid& s : B) A.push_back(std::move(s)); take(uniteMany(A, M), -1); }
    else if (op == Op::Intersection && B.empty()) take(commonMany(A, M), -1);
    else for (size_t i = 0; i < A.size(); ++i) take(op == Op::Difference ? subtractMany(A[i], B, M) : cutMany(A[i], B, M), (int)i);
    r.tBool = fentry::clock() - t; fentry::put(r, out, L, sum, "geonel result"); }); }

// every solid of the files `a` cut by the open surfaces and the closed solids of the files `b`, one cutter after the other
// (fb_split.hpp). keep 0: all parts; +1 / -1: only the parts on the side to which the normals of the cutter point / on the
// other. The volumes of the parts of each cut have to add up to what was cut.
inline FastManyAnswer fastSplitAnswer(const std::vector<std::string>& ta, const std::vector<std::string>& tb, int keep, bool placed = false, const FastLimits& L = {}) { Curve::Seen::forget();
  return fentry::guarded([&](FastManyAnswer& r) {
    double t = fentry::clock(); std::vector<Solid> A = fentry::solidsOf(ta, placed, "a", r, r.a), B; if (A.empty()) throw fentry::No{"input", "no solid is given"}; ReadOptions O; O.placed = placed;
    for (size_t i = 0; i < tb.size(); ++i) { const std::string nm = "file " + std::to_string(i + 1) + " of the cutters"; if (!placed && mayPlace(tb[i])) r.placesDiffer = true; std::vector<StepSolid> v, w; std::string none; try { v = readSheetsFast(tb[i], O); } catch (const FastError& e) { none = e.what(); } try { w = readStepFast(tb[i], O); } catch (const FastError&) {} for (StepSolid& q : w) v.push_back(std::move(q));
      if (v.empty()) throw fentry::No{"input", nm + " holds neither an open surface nor a solid" + (none.empty() ? "" : " (" + none + ")")};
      for (StepSolid& q : v) { r.b.push_back({}); FastOperand& o = r.b.back(); if (!q.ok) { o.why = q.why; throw fentry::No{"read", nm + ": " + q.why}; } o.read = true; o.faces = q.s.f.size(); o.volume = q.volume; const double um = q.s.unitInMetres > 0 ? q.s.unitInMetres : 0.001; if (!(q.s.unitInMetres > 0)) r.unitStated = false; if (std::fabs(um - r.unitInMetres) > 1e-12 * r.unitInMetres) { if (!r.unitStated) throw fentry::No{"units", "the files are of different units of length, one of them does not state its own"}; const double k = um / r.unitInMetres; toUnit(q.s, r.unitInMetres, r.unit); o.volume *= k * k * k; } B.push_back(std::move(q.s)); } }
    r.tRead = fentry::clock() - t; t = fentry::clock(); Options bo; bo.merge = L.merge; double sum = 0; std::vector<Solid> out;
    for (size_t i = 0; i < A.size(); ++i) { sum += r.a[i].volume; std::vector<std::pair<Solid, int>> P; P.push_back({std::move(A[i]), 0});
      for (const Solid& b : B) { std::vector<std::pair<Solid, int>> next; for (auto& p : P) { std::vector<SplitPart> q = fastSplit(p.first, b, bo); ++r.steps; for (const SplitPart& x : q) { const double y = fastVolume(x.s); if (!(y > 0) || !std::isfinite(y)) throw fentry::No{"check", "the volume of a part is not told"}; }
          const double miss = splitOff(p.first, q); r.sums = std::max(r.sums, miss); if (!(miss <= L.sums)) throw fentry::No{"sums", "the volumes of the parts are not the volume of the solid"};
          for (SplitPart& x : q) { if (keep && x.side == 0) throw fentry::No{"config", q.size() < 2 ? "the cutter does not cut a solid: it has no side (all parts can be given back)" : "a part has no one side of the cutter (all parts can be given back)"}; if (!keep || x.side == keep) next.push_back({std::move(x.s), x.side}); } } P = std::move(next); }
      for (auto& p : P) { FastPart q; q.from = (int)i; q.side = p.second; r.parts.push_back(q); out.push_back(std::move(p.first)); } }
    r.tBool = fentry::clock() - t; fentry::put(r, out, L, sum, "geonel part"); }); }

// edges of the solid k of a file rounded with a constant radius (fb_fillet.hpp). Which: by number (as filletEdges and
// `geonel edges` count them; r 0: `radius`), the sharp edge nearest to a point, all convex, all concave ones. An edge brings
// those it goes on to smoothly. Checked: a closed solid; less volume where only convex edges are rounded, more where only
// concave ones are; the file read back. sums is not told (-1); steps: the rounds it took. fit: when it is refused, look for radii that do,
// for at most so many seconds (0: do not). They are told in `fits` and nothing is made with them. to: more than 0, and one edge is asked
// for: the radius changes along it from `radius` where it begins to `to` where it ends (fb_fillet_vary.hpp; no radii are looked for then).
struct FilletWant { double radius = 0; std::vector<FilletPick> edges; std::vector<P3> near; bool convex = false, concave = false; double fit = 0, to = 0; };
inline FastManyAnswer fastFilletAnswer(const std::string& text, size_t k, const FilletWant& w, bool placed = false, const FastLimits& L = {}) { Curve::Seen::forget();
  return fentry::guarded([&](FastManyAnswer& r) {
    double t = fentry::clock(); ReadOptions O; O.placed = placed; std::vector<StepSolid> v = readStepFast(text, O); if (!placed && mayPlace(text)) r.placesDiffer = true; if (k >= v.size()) throw fentry::No{"input", "no such solid in the file: it has " + std::to_string(v.size())};
    StepSolid& q = v[k]; r.a.push_back({}); if (!q.ok) { r.a[0].why = q.why; throw fentry::No{"read", q.why}; } if (!(q.volume > 0) || !std::isfinite(q.volume)) throw fentry::No{"read", "the volume of the solid is not told"}; Solid& A = q.s; r.a[0].read = true; r.a[0].faces = A.f.size(); r.a[0].volume = q.volume;
    if (!(A.unitInMetres > 0)) { A.unitInMetres = 0.001; A.unit = "millimetre"; r.unitStated = false; } r.unit = A.unit; r.unitInMetres = A.unitInMetres; r.tRead = fentry::clock() - t;
    t = fentry::clock(); const std::vector<EdgeInfo> E = filletEdges(A); std::map<int, double> m; auto add = [&](int e, double x) { const auto i = m.insert({e, x}); if (!i.second && i.first->second != x) throw fentry::No{"pick", "edge " + std::to_string(e) + " is given with two radii"}; };
    for (const FilletPick& p : w.edges) { if (p.edge < 0 || p.edge >= (int)E.size()) throw fentry::No{"pick", "no edge " + std::to_string(p.edge) + ": the solid has " + std::to_string(E.size())}; add(p.edge, p.r > 0 ? p.r : w.radius); }
    for (const P3& p : w.near) { int b = -1; double best = 0; for (size_t e = 0; e < E.size(); ++e) { if (std::abs(E[e].kind) != 1) continue; double d; closestOnCurve(A.e[e].c, A.e[e].t0, A.e[e].t1, p, &d); if (b < 0 || d < best) { b = (int)e; best = d; } } if (b < 0) throw fentry::No{"pick", "the solid has no sharp edge"}; add(b, w.radius); }
    if (w.convex || w.concave) { for (size_t e = 0; e < E.size(); ++e) if ((w.convex && E[e].kind == 1) || (w.concave && E[e].kind == -1)) m.insert({(int)e, w.radius}); }  // (one given by itself keeps its radius)
    if (m.empty()) throw fentry::No{"pick", "the solid has no such edge"}; std::vector<FilletPick> P; bool up = true, down = true; for (const auto& x : m) { P.push_back({x.first, x.second}); up = up && E[(size_t)x.first].kind == 1; down = down && E[(size_t)x.first].kind == -1; }
    FilletReport rep; std::vector<Solid> out; if (w.to > 0 && P.size() != 1) throw fentry::No{"pick", "a radius that changes is for one edge, not " + std::to_string(P.size())};
    if (w.to > 0) { VaryPick y; y.edge = P[0].edge; y.r0 = P[0].r; y.r1 = w.to; out.push_back(fastFilletVary(A, y, &rep)); } else try { std::vector<int> over; out.push_back(filletOver(A, P, {}, &rep, &over)); { r.beyond.wider = !over.empty(); r.beyond.swallowed = over.size(); r.beyond.cutEdges = rep.cutEdges.size(); r.beyond.cutFaces = rep.cutFaces.size(); r.beyond.cutDeep = rep.cutDeep; r.beyond.cutAt = rep.cutAt; } } catch (const FastError& e) { r.tBool = fentry::clock() - t; if (w.fit > 0 && e.kind != "pick" && e.kind != "smooth") { try { r.fits = filletFits(A, P, {}, w.fit); } catch (const std::exception&) {} r.tFit = r.fits.seconds; } throw; } r.steps = rep.rounds; r.ridgeAt = rep.ridgeAt; r.choiceAt = rep.choiceAt; r.choiceOrder = rep.choiceOrder; for (const auto& l : rep.choiceOrder) { std::string s; for (int e : l) s += E[(size_t)e].kind > 0 ? '+' : '-'; r.choiceKinds.push_back(s); } r.sums = -1; r.tBool = fentry::clock() - t; r.parts.push_back({}); r.parts[0].from = (int)k; fentry::put(r, out, L, q.volume, "geonel fillet");
    const double gone = q.volume - r.volume, eps = 1e-12 * q.volume; if ((up && gone < -eps) || (down && gone > eps)) throw fentry::No{"check", "the volume of the result is not possible for these edges"}; }); }

// edges of the solid k of a file cut off flat, `radius` from the edge on both sides (fb_chamfer.hpp). Which: as for a fillet (`fit` and `to` are not read)
inline FastManyAnswer fastChamferAnswer(const std::string& text, size_t k, const FilletWant& w, bool placed = false, const FastLimits& L = {}) { Curve::Seen::forget();
  return fentry::guarded([&](FastManyAnswer& r) {
    double t = fentry::clock(); ReadOptions O; O.placed = placed; std::vector<StepSolid> v = readStepFast(text, O); if (!placed && mayPlace(text)) r.placesDiffer = true; if (k >= v.size()) throw fentry::No{"input", "no such solid in the file: it has " + std::to_string(v.size())};
    StepSolid& q = v[k]; r.a.push_back({}); if (!q.ok) { r.a[0].why = q.why; throw fentry::No{"read", q.why}; } if (!(q.volume > 0) || !std::isfinite(q.volume)) throw fentry::No{"read", "the volume of the solid is not told"}; Solid& A = q.s; r.a[0].read = true; r.a[0].faces = A.f.size(); r.a[0].volume = q.volume;
    if (!(A.unitInMetres > 0)) { A.unitInMetres = 0.001; A.unit = "millimetre"; r.unitStated = false; } r.unit = A.unit; r.unitInMetres = A.unitInMetres; r.tRead = fentry::clock() - t;
    t = fentry::clock(); const std::vector<EdgeInfo> E = filletEdges(A); std::map<int, double> m; auto add = [&](int e, double x) { const auto i = m.insert({e, x}); if (!i.second && i.first->second != x) throw fentry::No{"pick", "edge " + std::to_string(e) + " is given with two distances"}; };
    for (const FilletPick& p : w.edges) { if (p.edge < 0 || p.edge >= (int)E.size()) throw fentry::No{"pick", "no edge " + std::to_string(p.edge) + ": the solid has " + std::to_string(E.size())}; add(p.edge, p.r > 0 ? p.r : w.radius); }
    for (const P3& p : w.near) { int b = -1; double best = 0; for (size_t e = 0; e < E.size(); ++e) { if (std::abs(E[e].kind) != 1) continue; double d; closestOnCurve(A.e[e].c, A.e[e].t0, A.e[e].t1, p, &d); if (b < 0 || d < best) { b = (int)e; best = d; } } if (b < 0) throw fentry::No{"pick", "the solid has no sharp edge"}; add(b, w.radius); }
    for (size_t e = 0; e < E.size(); ++e) if ((w.convex && E[e].kind == 1) || (w.concave && E[e].kind == -1)) m.insert({(int)e, w.radius});
    if (m.empty()) throw fentry::No{"pick", "the solid has no such edge"}; std::vector<ChamferPick> P; bool up = true, down = true; for (const auto& x : m) { P.push_back({x.first, x.second}); up = up && E[(size_t)x.first].kind == 1; down = down && E[(size_t)x.first].kind == -1; }
    ChamferReport rep; std::vector<Solid> out; out.push_back(fastChamfer(A, P, {}, &rep)); r.steps = 1; r.ridgeAt = rep.ridgeAt; r.beyond.wider = rep.beyond; r.beyond.swallowed = rep.swallowed.size(); r.beyond.cutEdges = rep.cutEdges.size(); r.beyond.cutFaces = rep.cutFaces.size(); r.beyond.cutDeep = rep.cutDeep; r.beyond.cutAt = rep.cutAt;
    r.sums = -1; r.tBool = fentry::clock() - t; r.parts.push_back({}); r.parts[0].from = (int)k; fentry::put(r, out, L, q.volume, "geonel chamfer");
    const double gone = q.volume - r.volume, eps = 1e-12 * q.volume; if ((up && gone < -eps) || (down && gone > eps)) throw fentry::No{"check", "the volume of the result is not possible for these edges"}; }); }

}  // namespace fb
