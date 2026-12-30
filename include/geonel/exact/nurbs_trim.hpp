// nurbs_trim.hpp — trimmed solids in the Boolean of several free-form solids (the second step of "faces cut out of
// their surfaces", docs/DESIGN.md "切り取られた自由曲面の面"; docs/DECISIONS.md 2026-12-08)
//
// Included by nurbs_csg.hpp (after booleanMany, before NurbsExpr); not meant to be included by itself.
//
// A trimmed solid T is given by
//   * carriers: whole closed solids C_0 .. C_{m-1} (NurbsSolid), each holding the surface of some faces of T as a
//     part of its boundary - closed up any way at all; and
//   * for every carrier a table: which cells of its boundary are faces of T. A cell is a piece of a patch between the
//     curves of the other carriers; in the arrangement of the carriers it is named by "inside / outside each other
//     carrier" (bits) - and, on a flat patch, by its plane (CellKey) - and the table maps that name to +1 (a face of T,
//     T's inside is the carrier's inside there) or -1 (a face of T the other way round). Not in the table: no face.
// So the faces of T are pieces of whole patches bounded by proved curves of two surfaces and by sides of patches - a
// patch with its trimming loops - and T is NOT a formula in "inside C_i": where a carrier goes on beyond the face it
// carries, nothing is said about the space there. A formula F in whole solids is the special case
// table_k(bits) = F(bits | k) - F(bits & ~k).
//
// What makes this an operand of the Boolean (booleanMany draws every solid's curves on every other solid's patches,
// and that does not change): for a cell of ANOTHER solid, "inside T or outside" is not read off the carriers but
// handed on from T's own faces. Along a curve of a carrier C_k with a patch of another solid, the two cells of C_k
// are faces of T or they are not (both: they differ in no carrier of T). Where they are, the other solid's cell on
// the inner side of C_k is inside T (table +1; outside for -1) and the one across is not; where they are not, the two
// cells of the other solid lie on the same side of T. Across every other edge the side of T is the same. A whole
// component of another solid's boundary that no face of T crosses is outside T when one of its patches has a
// corner outside the box of T's carriers; otherwise it is refused (it would take a point classified against T).
//
// Checked here, exactly (combinatorially, on the proved arrangement): along no curve of two carriers are more than
// two of the four cells faces of T - two faces of T do not cross each other away from an edge. Every pair of carriers
// is in the arrangement, so a crossing of two faces of T on different carriers IS such a curve.
// Refused (Unsupported): a carrier flush with another carrier or with another solid where it matters, an edge of T
// along a seam or in a flat face of another solid, a boundary that does not meet T's and has no corner outside T's box.
#pragma once
#include <functional>
#include <map>
#include <set>
#include <vector>

namespace geonel::exact {

// The name of a cell of a carrier's boundary: inside which other carriers it lies (bit m: inside carrier solids[m]; its
// own bit 0), and - a cell on a FLAT patch - the plane it lies in: (n, d) of n . x = d, scaled so that the first
// component of n that is not zero is 1 (all zero for a cell on a curved patch). The plane tells the faces of a block
// apart: the face a solid was cut by, and the block's own sides that pass through the solid and are no faces of it.
// (Exact, and the same however the arrangement cuts the patches up.)
using CellKey = std::pair<std::array<Q, 4>, unsigned>;
inline CellKey cellKey(unsigned bits) { return CellKey{std::array<Q, 4>{Q(0), Q(0), Q(0), Q(0)}, bits}; }
struct CsgGroup {
  std::vector<int> solids;                   // the carriers: numbers of solids of the arrangement
  std::vector<std::map<CellKey, int>> keep;  // per carrier: the name of a cell -> +1 / -1
};

namespace ntrim_detail {
// the bits of a cell of carrier `me` of group g: inside which other carriers of the group it lies
inline unsigned bitsIn(const CsgFace& c, const CsgGroup& g, int me) {
  unsigned b = 0;
  for (size_t m = 0; m < g.solids.size(); ++m) {
    if ((int)m == me) continue; const int st = c.side[(size_t)g.solids[m]];
    if (st == 2 || st == 3) throw ncut_detail::Unsupported("a trimmed solid: two of its carriers are flush where a face lies (not yet)");
    if (st == 0) throw BoolError("internal", "a trimmed solid: a cell whose side of a carrier is not known");
    if (st == 1) b |= 1u << m;
  }
  return b;
}
// every edge with the cells along it (a cell once, even where it runs the edge twice)
inline std::map<int, std::vector<int>> usersOf(const NurbsCsg& C) {
  std::map<int, std::vector<int>> u;
  for (size_t f = 0; f < C.faces.size(); ++f) for (int e : C.faces[f].edges) { std::vector<int>& v = u[e]; if (v.empty() || v.back() != (int)f) v.push_back((int)f); }
  return u;
}
// the name of a cell of carrier `me` of group g
inline CellKey keyOf(const NurbsCsg& C, const CsgFace& c, const CsgGroup& g, int me) {
  CellKey k = cellKey(bitsIn(c, g, me));
  const nbool_detail::FlatPatch F = nbool_detail::flatPatch(C.patches[(size_t)c.solid][(size_t)c.patch]);
  if (F.flat) { Q s(0); for (int i = 0; i < 3 && s.sign() == 0; ++i) s = F.n[i]; if (s.sign() != 0) k.first = {F.n[0] / s, F.n[1] / s, F.n[2] / s, F.d / s}; }
  return k;
}
}  // namespace ntrim_detail

// The cells that the formula keeps (as a CsgPick answers), the solids of `groups` being trimmed solids.
inline std::vector<int> pickWithGroups(const NurbsCsg& C, int nS, const std::function<bool(unsigned)>& formula, const std::vector<CsgGroup>& groups) {
  using ncut_detail::Unsupported;
  const int nF = (int)C.faces.size(), nG = (int)groups.size();
  std::vector<int> groupOf((size_t)nS, -1), memberOf((size_t)nS, -1);
  for (int g = 0; g < nG; ++g) {
    if (groups[(size_t)g].keep.size() != groups[(size_t)g].solids.size()) throw BoolError("internal", "a trimmed solid: one table for every carrier");
    for (size_t m = 0; m < groups[(size_t)g].solids.size(); ++m) {
      const int s = groups[(size_t)g].solids[m]; if (s < 0 || s >= nS || groupOf[(size_t)s] >= 0) throw BoolError("internal", "a trimmed solid: a carrier that is no solid of the arrangement, or a carrier of two");
      groupOf[(size_t)s] = g; memberOf[(size_t)s] = (int)m;
    }
  }
  // ---- the cells of every carrier that are faces of its trimmed solid
  std::vector<int> keepOf((size_t)nF, 0);
  for (int f = 0; f < nF; ++f) {
    const CsgFace& c = C.faces[(size_t)f]; const int g = groupOf[(size_t)c.solid]; if (g < 0) continue;
    const std::map<CellKey, int>& tb = groups[(size_t)g].keep[(size_t)memberOf[(size_t)c.solid]];
    const auto it = tb.find(ntrim_detail::keyOf(C, c, groups[(size_t)g], memberOf[(size_t)c.solid])); if (it != tb.end()) keepOf[(size_t)f] = it->second;
  }
  const std::map<int, std::vector<int>> users = ntrim_detail::usersOf(C);
  // ---- every other cell: inside (+1) or outside (-1) each trimmed solid
  std::vector<std::vector<int>> inT((size_t)nG, std::vector<int>((size_t)nF, 0));
  for (int g = 0; g < nG; ++g) {
    std::vector<int> uf((size_t)nF); for (int i = 0; i < nF; ++i) uf[(size_t)i] = i;
    auto find = [&](int v) { while (uf[(size_t)v] != v) v = uf[(size_t)v] = uf[(size_t)uf[(size_t)v]]; return v; };
    std::vector<int> seed((size_t)nF, 0);
    for (const auto& [e, U] : users) {
      (void)e;
      std::vector<int> mine, rest; int kept = 0, sign = 0; bool oneSign = true;
      for (int f : U) {
        if (groupOf[(size_t)C.faces[(size_t)f].solid] != g) { rest.push_back(f); continue; }
        mine.push_back(f); if (keepOf[(size_t)f] != 0) { ++kept; if (sign != 0 && sign != keepOf[(size_t)f]) oneSign = false; sign = keepOf[(size_t)f]; }
      }
      // (two faces of the trimmed solid that cross: more than two of the cells along one curve of its carriers)
      if (rest.empty()) { if (kept > 2) throw Unsupported("a trimmed solid whose faces cross each other away from its edges"); continue; }
      auto joinRest = [&]() { for (size_t x = 0; x < rest.size(); ++x) for (size_t y = x + 1; y < rest.size(); ++y) if (C.faces[(size_t)rest[x]].solid == C.faces[(size_t)rest[y]].solid) uf[(size_t)find(rest[x])] = find(rest[y]); };
      if (kept == 0) { joinRest(); continue; }
      // a curve of one carrier with one other solid: two cells of each, the carrier's both faces of the trimmed solid
      const bool plain = mine.size() == 2 && rest.size() == 2 && kept == 2 && oneSign && C.faces[(size_t)mine[0]].solid == C.faces[(size_t)mine[1]].solid && C.faces[(size_t)rest[0]].solid == C.faces[(size_t)rest[1]].solid;
      if (!plain) throw Unsupported("an edge of a trimmed solid in a special position (along a seam, in a face of another solid, or through an edge of the trimmed solid: not yet)");
      const int carrier = C.faces[(size_t)mine[0]].solid;
      for (int f : rest) {
        const int st = C.faces[(size_t)f].side[(size_t)carrier];
        if (st != 1 && st != -1) throw Unsupported("a face of another solid flush with a face of a trimmed solid (not yet)");
        const int v = ((st == 1) == (sign > 0)) ? 1 : -1;
        if (seed[(size_t)f] != 0 && seed[(size_t)f] != v) throw Unsupported("a trimmed solid: the faces along a cell of another solid disagree about its side");
        seed[(size_t)f] = v;
      }
    }
    std::map<int, int> status;
    for (int f = 0; f < nF; ++f) {
      if (groupOf[(size_t)C.faces[(size_t)f].solid] == g || seed[(size_t)f] == 0) continue; const int r = find(f); const auto it = status.find(r);
      if (it != status.end() && it->second != seed[(size_t)f]) throw Unsupported("a trimmed solid: a region of another solid's boundary lies on both sides of it (its faces do not close up)");
      status[r] = seed[(size_t)f];
    }
    // (the box of the carriers: of their control points - a patch lies in the hull of its control points, the weights being positive)
    Q lo[3], hi[3]; bool first = true, boxOk = true;
    for (int s : groups[(size_t)g].solids) for (const BezierPatch& bp : C.patches[(size_t)s]) for (const H4& h : bp.h) {
      if (h[3].sign() <= 0) { boxOk = false; continue; }
      for (int c = 0; c < 3; ++c) { const Q x = h[c] / h[3]; if (first || x < lo[c]) lo[c] = x; if (first || hi[c] < x) hi[c] = x; } first = false;
    }
    std::map<int, int> byBox;
    for (int f = 0; f < nF; ++f) {
      const CsgFace& c = C.faces[(size_t)f]; if (groupOf[(size_t)c.solid] == g) continue;
      const int r = find(f); if (status.count(r) || byBox.count(r) || !boxOk || first) continue;
      const BezierPatch& bp = C.patches[(size_t)c.solid][(size_t)c.patch];
      for (int i : {0, bp.du}) for (int j : {0, bp.dv}) { const H4& h = bp.at(i, j); if (h[3].sign() <= 0) continue; for (int k = 0; k < 3; ++k) { const Q x = h[k] / h[3]; if (x < lo[k] || hi[k] < x) byBox[r] = -1; } }
    }
    for (int f = 0; f < nF; ++f) {
      if (groupOf[(size_t)C.faces[(size_t)f].solid] == g) continue; const int r = find(f);
      const auto it = status.find(r); if (it != status.end()) { inT[(size_t)g][(size_t)f] = it->second; continue; }
      const auto ib = byBox.find(r); if (ib != byBox.end()) { inT[(size_t)g][(size_t)f] = ib->second; continue; }
      throw Unsupported("a boundary that does not meet the boundary of a trimmed solid, and has no corner outside the box of its carriers: which side of the trimmed solid it lies on is not known (not yet)");
    }
  }
  // ---- the formula: the points just behind a cell (inside its own solid) and just in front of it
  std::vector<int> out((size_t)nF, 0);
  for (int f = 0; f < nF; ++f) {
    const CsgFace& c = C.faces[(size_t)f]; const int g = groupOf[(size_t)c.solid];
    if (g >= 0 && keepOf[(size_t)f] == 0) continue;  // (no face of its trimmed solid: no face of anything made of it)
    unsigned behind = 0, front = 0; bool doubled = false;
    for (int o = 0; o < nS; ++o) {
      const int go = groupOf[(size_t)o];
      if (go >= 0) {
        if (go == g) { if (keepOf[(size_t)f] > 0) behind |= 1u << o; else front |= 1u << o; }
        else if (inT[(size_t)go][(size_t)f] > 0) { behind |= 1u << o; front |= 1u << o; }
        continue;
      }
      if (o == c.solid) { behind |= 1u << o; continue; }
      const int st = c.side[(size_t)o];
      if ((st == 2 || st == 3) && g >= 0) throw Unsupported("a face of a trimmed solid flush with a face of another solid (not yet)");
      if (st == 1 || st == 2) behind |= 1u << o; if (st == 1 || st == 3) front |= 1u << o; if ((st == 2 || st == 3) && o < c.solid) doubled = true;
    }
    const bool in1 = formula(behind), in0 = formula(front);
    if (in1 != in0 && !doubled) out[(size_t)f] = in1 ? 1 : -1;
  }
  return out;
}

}  // namespace geonel::exact
