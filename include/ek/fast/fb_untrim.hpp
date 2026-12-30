// fb_untrim.hpp - the trims of one face of a solid or of a joined sheet taken away (Rhino: Untrim, UntrimAll, UntrimBorder, UntrimHoles). For one face by itself see fb_local.hpp.
//
//   untrimHolesIn(S, face, keep)     the holes of the face are closed. What stood in them goes with them, as far as the next face that it is a hole of, and that is closed too: a hole through a
//                                    box leaves the box. keep: it stays, as sheets of its own
//   untrimRingIn(S, edge, keep)      the hole this edge is on the border of; of a sheet of one face: the ring, whichever it is
//   untrimBorderIn(S, face, keep), untrimAllIn(S, face, keep)      the face as large as its surface (with its holes, without), by itself: joined to nothing any more. keep: the others stay
// The first of the result is what the face belongs to. Refused (FastError): input; miss: there is nothing to take away; shared: the edge is on the outside of both its faces;
// hangs: what stands in the hole goes on round the face, so that it cannot be told from the rest
#pragma once
#include "fb_local.hpp"
#include "fb_split.hpp"
#include <map>
#include <set>

namespace fb {

namespace funtrim {
inline Solid part(const Solid& S, const std::vector<char>& take) { Solid R = S; R.f.clear(); for (size_t f = 0; f < S.f.size(); ++f) if (take[f]) R.f.push_back(S.f[f]); ftidy::compact(R); return R; }
inline void pieces(const Solid& S, const std::vector<char>& take, std::vector<Solid>& out) { bool any = false; for (char c : take) any = any || c; if (any) for (Solid& s : fsplit::pieces(part(S, take))) out.push_back(std::move(s)); }

struct Rings {  // which rings go round their face from outside, asked once for each face
  const Solid& S; std::vector<std::vector<char>> o; explicit Rings(const Solid& s) : S(s), o(s.f.size()) {}
  bool outside(int f, size_t r) { auto& q = o[(size_t)f]; if (q.empty()) q = flocal::outer(faceSheet(S, f)); return q[r] != 0; }
  size_t at(int f, int e) const { const Face& F = S.f[(size_t)f]; for (size_t r = 0; r < F.rings.size(); ++r) for (const Half& h : F.rings[r].h) if (h.e == e) return r; throw FastError("input", "no such edge"); } };

inline std::vector<Solid> close(const Solid& S, int face, const std::set<size_t>& want, bool keep) {
  if (want.empty()) throw FastError("miss", "the face has no hole"); const auto ef = ftidy::facesOf(S); Rings Q(S); std::vector<char> in(S.f.size(), 0); std::set<std::pair<int, size_t>> mouth; std::vector<int> todo; auto other = [&](int e, int f) { return ef[(size_t)e][0] == f ? ef[(size_t)e][1] : ef[(size_t)e][0]; };
  for (size_t r : want) { mouth.insert({face, r}); for (const Half& h : S.f[(size_t)face].rings[r].h) { const int g = other(h.e, face); if (g >= 0 && g != face && !in[(size_t)g]) { in[(size_t)g] = 1; todo.push_back(g); } } }
  while (!todo.empty()) { const int g = todo.back(); todo.pop_back(); for (const Ring& r : S.f[(size_t)g].rings) for (const Half& h : r.h) { const int k = other(h.e, g); if (k < 0 || k == g || in[(size_t)k]) continue; const size_t at = Q.at(k, h.e); if (!Q.outside(k, at)) { mouth.insert({k, at}); continue; } if (k == face) throw FastError("hangs", "what stands in the hole goes on round the face"); in[(size_t)k] = 1; todo.push_back(k); } }
  for (const auto& m : mouth) { if (in[(size_t)m.first]) continue; for (const Half& h : S.f[(size_t)m.first].rings[m.second].h) { const int g = other(h.e, m.first); if (g >= 0 && !in[(size_t)g]) throw FastError("hangs", "what stands in the hole goes on round the face"); } }
  Solid R = S; for (size_t f = 0; f < R.f.size(); ++f) { std::vector<Ring> l; for (size_t r = 0; r < S.f[f].rings.size(); ++r) if (!mouth.count({(int)f, r})) l.push_back(S.f[f].rings[r]); R.f[f].rings = std::move(l); }
  std::vector<char> stay(S.f.size(), 0); for (size_t f = 0; f < S.f.size(); ++f) stay[f] = !in[f]; Solid main = part(R, stay); flocal::sound(main); std::vector<Solid> out{std::move(main)}; if (keep) pieces(S, in, out); return out; }

inline std::vector<Solid> widened(const Solid& S, int face, bool holes, bool keep) {
  const Solid one = faceSheet(S, face); std::vector<Solid> out{holes ? untrimBorder(one) : untrimAll(one)}; if (keep) { std::vector<char> rest(S.f.size(), 1); rest[(size_t)face] = 0; pieces(S, rest, out); } return out; }
inline void known(const Solid& S, int face) { if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); }
}  // namespace funtrim

inline std::vector<Solid> untrimHolesIn(const Solid& S, int face, bool keep = false) { funtrim::known(S, face); const auto o = flocal::outer(faceSheet(S, face)); std::set<size_t> l; for (size_t r = 0; r < o.size(); ++r) if (!o[r]) l.insert(r); return funtrim::close(S, face, l, keep); }
inline std::vector<Solid> untrimBorderIn(const Solid& S, int face, bool keep = true) { funtrim::known(S, face); return funtrim::widened(S, face, true, keep); }
inline std::vector<Solid> untrimAllIn(const Solid& S, int face, bool keep = true) { funtrim::known(S, face); return funtrim::widened(S, face, false, keep); }
inline std::vector<Solid> untrimRingIn(const Solid& S, int edge, bool keep = false) {
  if (edge < 0 || edge >= (int)S.e.size()) throw FastError("input", "no such edge"); if (S.f.size() == 1) return {untrimEdge(S, edge)}; const auto ef = ftidy::facesOf(S); funtrim::Rings Q(S); int free = -1, sides = 0;
  for (int k = 0; k < 2; ++k) { const int f = ef[(size_t)edge][k]; if (f < 0) continue; const size_t r = Q.at(f, edge); if (!Q.outside(f, r)) return funtrim::close(S, f, {r}, keep); free = f; ++sides; }
  if (sides == 1) return funtrim::widened(S, free, true, true); throw FastError("shared", "the edge is on the outside of both its faces"); }

}  // namespace fb
