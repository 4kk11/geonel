// fast/fb_reedge.hpp — a face that has got another surface near the old one, cut along its old border again (Rhino: ReTrim of FitSrf, Rebuild of trimmed surfaces).
//
//   Solid reedged(S, surface, &off)      S: a sheet of one face. Its surface is replaced, every ring of its border is laid on the new one (nearest points) and
//                                        cuts it, and the part where the old face was is kept. off: how far the border moved at most
// The new surface is carried on a little past its ends before it is cut (its own polynomials), so that a border that ran along an end still has something to cut.
// Refused (FastError): trim: the border does not lie over the new surface in one piece, or does not cut it; and what fb_pull.hpp and fb_trim.hpp refuse
#pragma once
#include "fb_patches.hpp"
#include "fb_pull.hpp"
#include "fb_trim.hpp"

namespace fb {

inline Solid reedged(const Solid& S, const Surf& surface, double* off = nullptr) {
  if (S.f.size() != 1) throw FastError("joined", "a face of something with several faces"); const double size = fpatch::roomOf(S).size(); Surf s = nurbs::clamped(surface); const double du = 0.03 * (s.ku.hi() - s.ku.lo()), dv = 0.03 * (s.kv.hi() - s.kv.lo()); { Surf z = s; try { if (!s.closedU) z = nurbs::partAlong(z, 0, s.ku.lo() - du, s.ku.hi() + du, true); if (!s.closedV) z = nurbs::partAlong(z, 1, s.kv.lo() - dv, s.kv.hi() + dv, true); if (!foldsBack(z)) s = z; } catch (const FastError&) {} } const Solid W = sheetOf(s);
  std::vector<Path> cut; double far = 0; for (const Ring& r : S.f[0].rings) { if (r.h.empty()) continue; std::vector<int> n(S.e.size(), 0); for (const Half& h : r.h) ++n[(size_t)h.e]; Path p; for (const Half& h : r.h) if (n[(size_t)h.e] == 1) p.push_back(strandOf(S.e[(size_t)h.e], h.rev)); if (p.empty()) continue; for (const Path& q : joinWires([&] { std::vector<Path> l; for (const Strand& x : p) l.push_back({x}); return l; }(), std::max(4 * S.tol, 1e-6 * size))) { const std::vector<Path> on = pullWire(q, W, 0); if (on.size() != 1) throw FastError("trim", "the border does not lie over the surface in one piece"); cut.push_back(on[0]); for (const Strand& x : on[0]) for (int i = 0; i <= 8; ++i) far = std::max(far, fsweep::nearTo(q, x.c.eval(x.t0 + (x.t1 - x.t0) * i / 8)).d); } }
  if (cut.empty()) return W; const Domain D = faceDomain(S, 0); UV q; P3 p; if (!D.inside(q, p)) throw FastError("trim", "the inside of the face is not found"); const std::vector<Solid> parts = piecesOf(cutByCurves(W, cut, 1e-6 * size)); if (parts.size() < 2) throw FastError("trim", "the border does not cut the surface"); const UV z = s.nearest(p); Solid R = parts[pieceAt(parts, s.eval(z.u, z.v))];
  if (!(std::fabs(fastArea(R) - fastArea(S)) <= 0.2 * fastArea(S))) throw FastError("trim", "what is cut out is not where the face was"); if (off) *off = far; return R; }

}  // namespace fb
