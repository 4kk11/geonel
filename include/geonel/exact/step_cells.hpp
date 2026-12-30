// step_cells.hpp — a STEP solid with trimmed faces as a TRIMMED solid (nurbs_trim.hpp): whole carriers, and of
// their boundaries the cells that the file's own loops bound (the second step of "faces cut out of their surfaces",
// docs/DESIGN.md "切り取られた自由曲面の面").
//
// Included by step_trimmed.hpp, in the middle (it uses that file's Foot and its small vector helpers, and is used by
// its trimmedSolidOfBrepWith); not meant to be included by itself.
//
// The reader of step_trimmed.hpp reads a FORMULA off the file: "inside the solid" as a function of "inside whole
// solid i". That takes whole solids that tell the inside from the outside everywhere - also where they go on beyond
// the faces they carry. Here nothing is asked of the carriers but to be closed and to hold the file's surfaces: the
// carriers are arranged (booleanMany: every curve of two carriers proved, every point of three), and of the cells of
// that arrangement those are faces which the file's loops say:
//   * a piece of a curve of two carriers that runs along an edge of the file (within delta, at three of its points)
//     has the file's face on one side - the left of the loop, seen against the face's normal - and not on the other:
//     the cell of the carrier on that side is a face, the cell across is none;
//   * across every other piece of curve, and across the seams of a carrier, two cells are both faces or both none;
//   * cells that no edge of the file reaches this way are none (what a carrier was closed up with);
//   * and a cell that is a face must lie on a surface of the file (its patch, looked at in three points).
// All of that is read in doubles and is a guess, as the formula was. What is exact: the arrangement; the table made of
// the marks (per carrier: inside / outside the other carriers -> face); that no two faces cross away from an edge
// (pickWithGroups); that the faces close up (booleanMany's count of the edges). And the result is compared with the
// file as before: every curve of it along an edge of the file, every edge of the file covered, as many shells.
// Refused: marks that disagree around a cell or across a curve that is no edge of the file (the file's edges are not
// where the carriers meet), one combination of carriers that holds a face and a piece that is none (the table cannot
// tell them apart), and whatever the arrangement refuses (surfaces that touch, four through a point).
#pragma once

namespace geonel::exact {
namespace steptrim_detail {

// An open free-form surface as a solid, like thickSheet - the surface, walls from its four sides down to a plane, and
// that plane - but "down" is any direction: against the mean of the surface's normals, made a vector of small rational
// numbers. (thickSheet goes down along a coordinate axis and refuses a surface whose normals lean less than 0.1 to
// every axis; this one refuses only a surface that folds over, seen along its own mean normal.)
inline bool thickSheetAlong(const step_detail::RawSurface& R, const std::vector<D3>& normals, const D3& lo, const D3& hi, double margin, std::vector<NurbsSurface>& out, int nth = 0) {
  D3 avg{0, 0, 0}; for (const D3& n : normals) avg = avg + n; if (normals.empty() || !(lenD(avg) > 0)) return false;
  const D3 u = unitD(avg); for (const D3& n : normals) if (!(dotD(n, u) > 0.1)) return false;
  // (the direction: the mean normal with its largest component 1 and the others multiples of 1/16 - near enough, and no long numbers)
  size_t big = 0; for (size_t k = 1; k < 3; ++k) if (std::fabs(u[k]) > std::fabs(u[big])) big = k;
  V3 a(Q(0), Q(0), Q(0)); for (size_t k = 0; k < 3; ++k) a[(int)k] = k == big ? Q(u[big] > 0 ? 1 : -1) : Q::fromDouble(std::round(16 * u[k] / std::fabs(u[big])) / 16);
  const D3 ad{a[0].toDouble(), a[1].toDouble(), a[2].toDouble()}; const double al = lenD(ad);
  for (const D3& n : normals) if (!(dotD(n, ad) > 0.05 * al)) return false;
  // the plane a.x = level: beyond everything, on the side the normals point away from
  double far = 1e300; for (int kc = 0; kc < 8; ++kc) { const D3 x{(kc & 1) ? hi[0] : lo[0], (kc & 2) ? hi[1] : lo[1], (kc & 4) ? hi[2] : lo[2]}; far = std::min(far, dotD(ad, x)); }
  auto grid = [](double x) { return Q::fromDouble(std::ldexp(std::round(std::ldexp(x, 8)), -8)); };
  double unit = 1; { const double d = lenD(hi - lo); if (d > 0 && d < 1) { int e2; std::frexp(d, &e2); unit = std::ldexp(1.0, e2); } }  // (the grid follows the size of the model)
  auto gridU = [&](double x) { return grid(x / unit) * Q::fromDouble(unit); };
  const Q level = gridU(far - margin * al), aa = dot(a, a);
  const Q spread = Q(1) + Q(BigInt(7 + 3 * nth), BigInt(100)); V3 centre(Q(0), Q(0), Q(0));
  for (int k = 0; k < 3; ++k) centre[k] = gridU(0.5 * (lo[(size_t)k] + hi[(size_t)k]));
  auto down = [&](const V3& p) { const V3 q = centre + (p - centre) * spread; return q - a * ((dot(a, q) - level) / aa); };
  const size_t nu = (size_t)R.nu, nv = (size_t)R.nv;
  try {
    out.push_back(NurbsSurface::make(R.du, R.dv, R.ku, R.kv, R.pts, R.w));
    for (int side = 0; side < 4; ++side) {
      std::vector<size_t> idx; const bool alongU = side == 0 || side == 2, back = side >= 2;
      if (alongU) for (size_t i = 0; i < nu; ++i) idx.push_back(i * nv + (side == 0 ? 0 : nv - 1));
      else for (size_t j = 0; j < nv; ++j) idx.push_back((side == 1 ? nu - 1 : 0) * nv + j);
      std::vector<Q> kn = alongU ? R.ku : R.kv;
      if (back) { std::reverse(idx.begin(), idx.end()); const Q sum = kn.front() + kn.back(); std::reverse(kn.begin(), kn.end()); for (Q& k : kn) k = sum - k; }
      std::vector<V3> pts; std::vector<Q> w;
      for (size_t k : idx) { pts.push_back(R.pts[k]); pts.push_back(down(R.pts[k])); if (!R.w.empty()) { w.push_back(R.w[k]); w.push_back(R.w[k]); } }
      out.push_back(NurbsSurface::make(alongU ? R.du : R.dv, 1, kn, std::vector<Q>{Q(0), Q(0), Q(1), Q(1)}, pts, w));
    }
  } catch (const BoolError&) { out.clear(); return false; }
  return true;
}

// An edge of the file between faces of two carriers: its points (densely, from its first vertex to its second), and
// for each of its two faces the carrier, the surface, whether the face's loop runs the edge forward, and whether the
// face's normal is the surface's.
struct CellEdge { std::vector<D3> pts; D3 lo{{0, 0, 0}}, hi{{0, 0, 0}}; int prim[2] = {-1, -1}, surf[2] = {-1, -1}; bool fwd[2] = {true, true}, same[2] = {true, true}; };

// The cells of the arrangement of the carriers that are faces of the file's solid (as a CsgPick answers), and the
// trimmed solid they make: all the carriers, with the tables read off the marks.
// Throws Unsupported with the reason where the marks disagree or the tables cannot tell a face from a piece that is none.
inline std::vector<int> cellsOfFile(const NurbsCsg& C, const std::vector<CellEdge>& edges, const std::vector<Foot>& feet, const std::vector<std::vector<int>>& surfsOf, double delta, CsgGroup& group) {
  using ncut_detail::Unsupported;
  const int nF = (int)C.faces.size(), nS = (int)C.patches.size();
  std::vector<std::vector<nbool_detail::DPatch>> dp((size_t)nS);
  for (int s = 0; s < nS; ++s) for (const BezierPatch& p : C.patches[(size_t)s]) dp[(size_t)s].push_back(nbool_detail::toD(p));
  // the point of a cell's patch at (s, t), and the patch's own normal dX/ds x dX/dt there
  auto at = [&](const CsgFace& c, const std::array<double, 2>& st, D3& x, D3& n) {
    double N[4], Ns[4], Nt[4]; nbool_detail::evalD(dp[(size_t)c.solid][(size_t)c.patch], st[0], st[1], N, Ns, Nt);
    x = D3{N[0] / N[3], N[1] / N[3], N[2] / N[3]};
    const D3 xs{(Ns[0] - x[0] * Ns[3]) / N[3], (Ns[1] - x[1] * Ns[3]) / N[3], (Ns[2] - x[2] * Ns[3]) / N[3]}, xt{(Nt[0] - x[0] * Nt[3]) / N[3], (Nt[1] - x[1] * Nt[3]) / N[3], (Nt[2] - x[2] * Nt[3]) / N[3]};
    n = crossD(xs, xt);
  };
  // the distance of a point from an edge of the file, and where along it (the index of the segment)
  auto distTo = [&](const CellEdge& E, const D3& p, size_t& seg) {
    double d2 = 0; for (size_t k = 0; k < 3; ++k) { const double d = std::max(0.0, std::max(E.lo[k] - p[k], p[k] - E.hi[k])); d2 += d * d; }
    if (d2 > delta * delta) return 1e300;
    double best = 1e300;
    for (size_t k = 0; k + 1 < E.pts.size(); ++k) {
      const D3 ab = E.pts[k + 1] - E.pts[k]; const double L = dotD(ab, ab), t = L > 0 ? std::min(1.0, std::max(0.0, dotD(p - E.pts[k], ab) / L)) : 0, d = lenD(p - (E.pts[k] + ab * t));
      if (d < best) { best = d; seg = k; }
    }
    return best;
  };
  const std::map<int, std::vector<int>> users = ntrim_detail::usersOf(C);
  std::vector<int> uf((size_t)nF); for (int i = 0; i < nF; ++i) uf[(size_t)i] = i;
  auto find = [&](int v) { while (uf[(size_t)v] != v) v = uf[(size_t)v] = uf[(size_t)uf[(size_t)v]]; return v; };
  // mark[f]: 0 nothing said, +1 / -1 a face (its solid's inside is the carrier's inside / outside), 2 no face
  std::vector<int> mark((size_t)nF, 0);
  auto say = [&](int f, int v) {
    if (mark[(size_t)f] != 0 && mark[(size_t)f] != v) throw Unsupported("the edges of the file around a cell of the whole surfaces disagree about it (a face on one side, none on another: the file's edges are not where its surfaces meet)");
    mark[(size_t)f] = v;
  };
  std::map<std::pair<int, int>, int> fileEdgeOf;  // (edge of the arrangement, solid) -> the edge of the file it runs along, or -1
  for (int f = 0; f < nF; ++f) {
    const CsgFace& c = C.faces[(size_t)f]; const int nP = (int)c.polygon.size(), nL = (int)c.edges.size();
    for (int i = 0; i < nL; ++i) {
      const int e = c.edges[(size_t)i]; const std::vector<int>& U = users.at(e);
      bool others = false; for (int g : U) if (C.faces[(size_t)g].solid != c.solid) others = true;
      const bool curve = c.onSide.size() == c.edges.size() && !c.onSide[(size_t)i];
      if (!curve || !others) {  // a piece of a seam: the cells across it go together
        for (int g : U) if (C.faces[(size_t)g].solid == c.solid) uf[(size_t)find(g)] = find(f);
        continue;
      }
      // three points of the piece, and the direction in which this cell runs it at the middle one
      const int from = c.first[(size_t)i], next = i + 1 < nL ? c.first[(size_t)i + 1] : nP + c.first[0], span = next - from;
      auto param = [&](double w) { const double pos = from + w * span; int j = (int)std::floor(pos); if (j >= next) j = next - 1; const double fr = pos - j; const auto& a = c.polygon[(size_t)(j % nP)]; const auto& b = c.polygon[(size_t)((j + 1) % nP)]; return std::array<double, 2>{a[0] + (b[0] - a[0]) * fr, a[1] + (b[1] - a[1]) * fr}; };
      D3 x[3], nrm[3]; const double ws[3] = {0.5, 0.25, 0.75}; for (int k = 0; k < 3; ++k) at(c, param(ws[k]), x[k], nrm[k]);
      D3 xa, xb, na, nb; at(c, param(0.45), xa, na); at(c, param(0.55), xb, nb); const D3 along = xb - xa;
      int match = -1; size_t seg = 0;
      const auto known = fileEdgeOf.find({e, c.solid});
      if (known != fileEdgeOf.end()) { match = known->second; if (match >= 0) distTo(edges[(size_t)match], x[0], seg); }
      else {
        for (size_t k = 0; k < edges.size() && match < 0; ++k) {
          const CellEdge& E = edges[k]; if (E.prim[0] != c.solid && E.prim[1] != c.solid) continue;
          size_t s0 = 0, s1 = 0, s2 = 0; if (distTo(E, x[0], s0) <= delta && distTo(E, x[1], s1) <= delta && distTo(E, x[2], s2) <= delta) { match = (int)k; seg = s0; }
        }
        fileEdgeOf[{e, c.solid}] = match;
      }
      if (match < 0) {  // no edge of the file: the two cells of this solid along the curve go together
        for (int g : U) if (C.faces[(size_t)g].solid == c.solid) uf[(size_t)find(g)] = find(f);
        continue;
      }
      // the file's face on this carrier along that edge: its normal at the point, the way its loop runs, the side it lies on
      const CellEdge& E = edges[(size_t)match]; int u = -1; D3 nf{0, 0, 0}; const double nl = lenD(nrm[0]);
      for (int w = 0; w < 2; ++w) {
        if (E.prim[w] != c.solid) continue; D3 foot, n;
        if (!feet[(size_t)E.surf[w]].at(x[0], foot, n) || !(nl > 0)) continue;
        if (std::fabs(dotD(n, nrm[0])) > 0.9 * nl && lenD(foot - x[0]) <= 4 * delta) { u = w; nf = E.same[w] ? n : n * -1.0; }
      }
      if (u < 0) {  // (the edge of the file lies on another surface of this carrier: no word about this cell from it)
        for (int g : U) if (C.faces[(size_t)g].solid == c.solid) uf[(size_t)find(g)] = find(f);
        continue;
      }
      const size_t k0 = seg > 0 ? seg - 1 : 0, k1 = std::min(E.pts.size() - 1, seg + 2);
      D3 d = unitD(E.pts[k1] - E.pts[k0]); if (!E.fwd[u]) d = d * -1.0;
      const D3 intoFace = crossD(nf, d), intoCell = crossD(nrm[0], along);
      const double li = lenD(intoFace) * lenD(intoCell), cs = li > 0 ? dotD(intoFace, intoCell) / li : 0;
      if (std::fabs(cs) < 0.3) throw Unsupported("a cell of the whole surfaces along an edge of the file whose side of the edge is not clear");
      const bool out = (bool)C.flip[(size_t)c.solid][(size_t)c.patch];  // (the carrier's outward normal is -(dX/ds x dX/dt))
      if (cs > 0) say(f, (dotD(nf, nrm[0]) > 0) != out ? 1 : -1); else say(f, 2);
    }
  }
  // the marks of the cells that go together
  std::map<int, int> cls;
  for (int f = 0; f < nF; ++f) {
    if (mark[(size_t)f] == 0) continue; const int r = find(f); const auto it = cls.find(r);
    if (it != cls.end() && it->second != mark[(size_t)f]) throw Unsupported("cells of the whole surfaces that no edge of the file parts are a face of the file here and none there (the file's edges are not where its surfaces meet, or its faces are not all between them)");
    cls[r] = mark[(size_t)f];
  }
  std::vector<int> keep((size_t)nF, 0); size_t kept = 0;
  for (int f = 0; f < nF; ++f) { const auto it = cls.find(find(f)); if (it != cls.end() && it->second != 2) { keep[(size_t)f] = it->second; ++kept; } }
  if (std::getenv("GEONEL_STEPDBG")) { int m[4] = {0, 0, 0, 0}; for (int f = 0; f < nF; ++f) ++m[mark[(size_t)f] == 2 ? 2 : mark[(size_t)f] == 0 ? 0 : mark[(size_t)f] > 0 ? 1 : 3]; std::fprintf(stderr, "dbg cells: %d cells of %d solids; marked by an edge: %d faces (+), %d faces (-), %d none, %d unmarked; faces in all: %zu\n", nF, nS, m[1], m[3], m[2], m[0], kept); }
  if (kept == 0) throw Unsupported("no cell of the whole surfaces lies along an edge of the file");
  // every face lies on a surface of the file: its patch does - at three points inside the patch a surface of the file
  // that its carrier holds passes through the point, with the same normal up to the sign. (What a carrier was closed
  // up with - the far cap of a tube, the walls under a sheet - is no face, whatever the marks say. In doubles, at
  // those points only: a patch is a piece of one surface.)
  { std::map<std::pair<int, int>, bool> onFile;
    for (int f = 0; f < nF; ++f) {
      if (keep[(size_t)f] == 0) continue; const CsgFace& c = C.faces[(size_t)f]; const auto key = std::make_pair(c.solid, c.patch);
      auto it = onFile.find(key);
      if (it == onFile.end()) {
        bool all = true; const double ps[3][2] = {{0.31, 0.42}, {0.5, 0.5}, {0.73, 0.61}};
        for (int k = 0; k < 3 && all; ++k) {
          D3 x, n; at(c, std::array<double, 2>{ps[k][0], ps[k][1]}, x, n); const double nl = lenD(n); if (!(nl > 0)) { all = false; break; }
          bool on = false;
          for (int si : surfsOf[(size_t)c.solid]) { D3 foot, m; if (feet[(size_t)si].at(x, foot, m) && lenD(foot - x) <= 4 * delta && std::fabs(dotD(m, n)) > 0.9 * nl) { on = true; break; } }
          all = on;
        }
        it = onFile.emplace(key, all).first;
      }
      if (!it->second) throw Unsupported("a cell that the file's loops make a face lies on no surface of the file (on what a whole solid was closed up with)");
    } }
  // ---- the trimmed solid: every carrier, and its table
  group.solids.clear(); group.keep.assign((size_t)nS, {}); for (int s = 0; s < nS; ++s) group.solids.push_back(s);
  for (int pass = 0; pass < 2; ++pass) for (int f = 0; f < nF; ++f) {
    const CsgFace& c = C.faces[(size_t)f]; if ((keep[(size_t)f] != 0) != (pass == 0)) continue;
    const CellKey bits = ntrim_detail::keyOf(C, c, group, c.solid); std::map<CellKey, int>& tb = group.keep[(size_t)c.solid]; const auto it = tb.find(bits);
    if (pass == 0) { if (it != tb.end() && it->second != keep[(size_t)f]) throw Unsupported("one combination of the whole solids holds faces of the file that look both ways"); tb[bits] = keep[(size_t)f]; }
    else if (it != tb.end()) throw Unsupported("a face of the file and a piece of the same surface that is none lie inside the same whole solids (the table cannot tell them apart: not yet)");
  }
  const std::vector<int> out = pickWithGroups(C, nS, [](unsigned b) { return (b & 1u) != 0; }, std::vector<CsgGroup>{group});
  for (int f = 0; f < nF; ++f) if (out[(size_t)f] != keep[(size_t)f]) throw BoolError("internal", "a trimmed solid: its table does not give back the cells it was made of");
  return out;
}

}  // namespace steptrim_detail
}  // namespace geonel::exact
