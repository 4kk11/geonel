// fast/fb_wirecut.hpp — solids and sheets cut by a curve that is drawn through them like a wire (Rhino: WireCut), what two share (CutVolume), and what edges there are (ShowEdges).
//
//   wireTool(curve, room, how)      what cuts: the curve drawn along how.dir (an open one: a wall; a closed one: a post), and an open one along how.second as well: a block
//   wireCut(S, curve, how)          the parts. S an open sheet: its parts; a solid: solids
//   withoutPart(parts, p)           all but the one that p lies on (the part to be cut away)
//   planeNormal(curve)              the direction across a flat curve, upwards rather than down; none for a straight one or one that is not flat (FastError "input")
//   cutVolume(A, B)                 the volume that two solids share. Nothing is made
//   edgeKinds(S)                    the edges by how many faces they have: free (one), inner (two), crowded (more), seam (one face, twice)
//
// Refused (FastError): input; miss: the curve does not cut through; and as fb_split.hpp and fb_many.hpp refuse
#pragma once
#include "fb_extrude.hpp"
#include "fb_many.hpp"
#include "fb_split.hpp"
#include "fb_trim.hpp"

namespace fb {

struct WireCut { P3 dir; double depth = 0; bool both = true; P3 second; double depth2 = 0; };
// dir: 0 0 0: across the curve's own plane. depth: 0: all the way through; else so far along dir (both: to either side). second: 0 0 0: none; depth2: 0: all the way

inline P3 planeNormal(const Path& p) {
  std::vector<P3> l; for (const Strand& s : p) for (int i = 0; i <= 24; ++i) l.push_back(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 24)); if (l.empty()) throw FastError("input", "no curve is given"); P3 a = l[0], b = a, n; double far = 0; for (const P3& q : l) if (dist(q, a) > far) { far = dist(q, a); b = q; } for (const P3& q : l) { const P3 c = cross(b - a, q - a); if (norm(c) > norm(n)) n = c; } if (!(norm(n) > 1e-9 * far * far)) throw FastError("input", "a straight line lies in many planes: a direction is needed"); n = unit(n); for (const P3& q : l) if (std::fabs(dot(q - a, n)) > 1e-6 * far) throw FastError("input", "the curve is not flat: a direction is needed");
  return n.z < -1e-12 || (std::fabs(n.z) <= 1e-12 && (n.y < -1e-12 || (std::fabs(n.y) <= 1e-12 && n.x < 0))) ? n * -1 : n; }

inline std::vector<Solid> wireTool(const Path& curve, const Box& room, const WireCut& how) {
  if (curve.empty()) throw FastError("input", "no curve is given"); if (!(how.depth >= 0) || !(how.depth2 >= 0)) throw FastError("input", "a depth below 0"); Box all = room; { const Box b = wireBox(curve); all.add(b.lo); all.add(b.hi); } const double far = 2 * all.size(); const P3 d = norm(how.dir) > 0 ? unit(how.dir) : planeNormal(curve); const bool shut = wireClosed(curve);
  const double hi = how.depth > 0 ? how.depth : far, lo = how.depth > 0 ? (how.both ? -hi : 0) : -far; const P3 o = fsweep::first(curve[0]); const Path rail = linePath({o + d * lo, o + d * hi}), start = movedWire(curve, Frame{d * lo, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}); ExtrudeOptions walls; walls.lids = false;
  if (shut) return extrudeCurves({start}, rail); if (!(norm(how.second) > 0)) return extrudeCurves({start}, rail, walls);
  const P3 e = unit(how.second); if (norm(cross(d, e)) < 1e-9) throw FastError("input", "the two directions are one"); const std::vector<Solid> band = extrudeCurves({start}, linePath({o + d * lo, o + d * lo + e * (how.depth2 > 0 ? how.depth2 : far)}), walls); std::vector<Solid> r; for (const Solid& b : band) r.push_back(extrudeSheet(b, rail)); return r; }

inline std::vector<Solid> wireCut(const Solid& S, const Path& curve, const WireCut& how = {}, const Options& opt = {}) {
  if (S.f.empty()) throw FastError("input", "there is no face"); std::vector<int> n(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; const bool open = std::find(n.begin(), n.end(), 1) != n.end(); const std::vector<Solid> T = wireTool(curve, fvol::edgeBox(S), how); if (open) return splitSheet(S, T, opt);
  const bool wall = !wireClosed(curve) && !(norm(how.second) > 0); std::vector<Solid> r; if (wall) { Solid all = T[0]; for (size_t i = 1; i < T.size(); ++i) all = beside(std::move(all), T[i]); Options o = opt; o.merge = 1; for (SplitPart& p : fastSplit(S, all, o)) for (Solid& x : asSolids(p.s)) r.push_back(std::move(x)); }
  else { ManyOptions o; o.bo = opt; o.bo.merge = 1; const Many in = cutMany(S, T, o); if (in.s.empty()) throw FastError("miss", "the curve does not reach the solid"); const Many out = subtractMany(S, T, o); for (const Many* m : {&in, &out}) for (const Solid& s : m->s) for (Solid& x : asSolids(s)) r.push_back(std::move(x)); }
  if (r.size() < 2) throw FastError("miss", "the curve does not cut through"); return r; }

inline std::vector<Solid> withoutPart(std::vector<Solid> parts, const P3& p) { if (parts.size() < 2) throw FastError("input", "nothing would be left"); parts.erase(parts.begin() + (long long)pieceAt(parts, p)); return parts; }

inline double cutVolume(const Solid& A, const Solid& B) { ManyOptions o; double v = 0; for (const Solid& s : commonMany({A, B}, o).s) v += fastVolume(s); return v; }

struct EdgeKinds { std::vector<int> free, inner, crowded, seam; };
inline EdgeKinds edgeKinds(const Solid& S) {
  std::vector<std::vector<int>> of(S.e.size()); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) of[(size_t)h.e].push_back((int)f); EdgeKinds k; for (size_t e = 0; e < of.size(); ++e) { const auto& l = of[e]; if (l.size() == 1) k.free.push_back((int)e); else if (l.size() == 2) (l[0] == l[1] ? k.seam : k.inner).push_back((int)e); else if (l.size() > 2) k.crowded.push_back((int)e); } return k; }

}  // namespace fb
