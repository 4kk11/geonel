// nurbs_faces.hpp - the part of a cutting surface inside a NURBS solid as faces (M5; docs/M5_NURBS.md).
//
// For a surface that is a sphere - or a sphere less two points that lie outside the solid, like an infinite cylinder,
// whose two ends are at infinity. The rim's loops (simple and disjoint) cut such a surface into loops + 1 regions,
// alternately inside and outside the solid, and the regions form a tree. Rooted at the region of a point P off the
// rim (a pole of the sphere; the end at infinity of the cylinder), every other region lies on the far side of exactly
// one loop, so   faces = [P inside] + the number of loops whose far side (from P) is inside,   chi = 2 faces - loops
// (every loop bounds exactly one face). Which side of a loop is far from P is read off meridians: curves on the
// surface from P to the opposite point, cut out by rational planes through the axis. Walking down one from P, the
// side changes at every crossing of the rim, and before the first crossing of a loop one is still on P's side of it.
// Exact throughout: the crossings are vertices of the arrangement of the surface's cut and the plane's cut on a patch;
// which half of the plane's curve a crossing is on, and the order of the crossings down the meridian (by their height
// along the axis, against rationals), are signs of rational polynomials at one such vertex each; a crossing is told
// from a touching point by the sides of the plane on which the rim's two pieces there run. Planes are tried until
// every loop has been met.
#pragma once
#include "nurbs_point.hpp"
#include <cstdio>
#include <cstdlib>
#include <functional>

namespace geonel::exact {

struct SurfaceFaces {
  int faces = 0, loops = 0; long long chi = 0; int poleInside = 0, planes = 0;
  // per face: the loops of the rim that bound it (numbered as rimLoops numbers them on the surface's own arrangement:
  // RimLoops::loopOfNode). A disc has one, a band two; a whole sphere none.
  std::vector<std::vector<int>> faceLoops;
};

// A crossing of a meridian with the rim that is not on a patch (an arc across a cap): on which half of the plane's
// curve it lies (the sign of h . X, h = ed x m), its height along the axis ed . (X - c0) = alpha + beta sqrt(kappa)
// (rationals; kappa >= 0), and the loop of the rim it belongs to.
struct ExtraCrossing { int half; Q alpha, beta, kappa; int loop; };
using ExtraCrossings = std::function<std::vector<ExtraCrossing>(const V3& m, const V3& h)>;

namespace nfaces_detail {
// the sign of (alpha + beta sqrt(kappa)) - rho, exactly
inline int signAgainst(const Q& alpha, const Q& beta, const Q& kappa, const Q& rho) {
  const Q t = alpha - rho; const int st = t.sign(), sb = beta.sign() * (kappa.sign() > 0 ? 1 : 0);
  if (sb == 0) return st;
  if (st == 0 || st == sb) return sb;
  const int c = cmp(t * t, beta * beta * kappa);  // opposite signs: the larger magnitude wins
  return c > 0 ? st : c < 0 ? sb : 0;
}
// baseCads: the arrangement of the surface's cut alone on every patch; bl: the loops of its rim (simple; with the
// pieces across caps, if any). extra: the crossings of a meridian with those pieces (nothing: no such pieces). eqS: the surface; G: its equation at a homogeneous point (sign: -1 inside the
// cutting body). ed: the direction of the axis, pointing at P; c0: a point of the axis; normals: the planes to try, as
// normals at right angles to ed; rootInside: +1 / -1, where P lies; hasFarPole: the surface has a point opposite P
// through which the rim may pass (a sphere).
inline SurfaceFaces facesOnSurface(const NurbsSolid& A, const std::vector<Cad>& baseCads, const RimLoops& bl,
                                   const SurfaceEq& eqS, const std::function<Q(const H4&)>& G, const V3& ed, const V3& c0, const std::vector<V3>& normals, int rootInside, bool hasFarPole, const ExtraCrossings& extra = {}) {
  using namespace ncut_detail;
  const int L = bl.loops;
  SurfaceFaces F; F.loops = L; F.poleInside = rootInside;
  if (L == 0) { F.faces = rootInside > 0 ? 1 : 0; F.chi = 2 * F.faces; if (F.faces) F.faceLoops.push_back({}); return F; }  // the whole sphere, or nothing
  const int nP = (int)A.patches.size();
  std::vector<PatchChart> charts; std::vector<PatchD> pds; for (const BezierPatch& p : A.patches) { charts.push_back(chartOf(p)); pds.emplace_back(p); }
  auto linear = [&](int p, const V3& n, const Q& d) { const PatchChart& ch = charts[p]; return scaled(ch.N[0], n[0]) + scaled(ch.N[1], n[1]) + scaled(ch.N[2], n[2]) - scaled(ch.D, d); };  // (n.X - d) D
  std::vector<char> decided(L, 0), farInside(L, 0); int nDecided = 0;
  // the regions of the sphere: 0 is P's, 1 + j the one on the far side of loop j; nearOf[j]: the region on P's side of loop j
  std::vector<int> nearOf(L, -1);
  for (const V3& m : normals) {
    if (nDecided == L) break;
    const Q dm = dot(m, c0); const V3 hv = cross(ed, m); ++F.planes;
    try {
      std::vector<Cad> cads; std::vector<std::vector<std::vector<int>>> side; std::vector<BiPoly> rawP;
      for (int p = 0; p < nP; ++p) {
        const PatchCut cs = cutOnPatch(charts[p], eqS), cp = cutOnPatch(charts[p], equationOf(m, dm));
        if (cp.onSurface) throw Unsupported("a patch lies in the meridian's plane");
        rawP.push_back(cp.raw); Cad cad;
        try { cad = arrangeOnPatch({cs, cp}); } catch (const Unsupported&) { throw; } catch (const PatchArrangeError&) { throw Unsupported("the meridian's plane shares a curve with the cut on a patch"); }  // (another plane)
        std::vector<std::vector<int>> sd;
        for (size_t s = 0; s + 1 < cad.walls.size(); ++s) { const CadSlab& sl = cad.slabs[s]; std::vector<int> row;
          for (size_t g = 0; g + 1 < sl.order.size(); ++g) { const int sg = G(A.patches[p].evalH(sl.xs, sl.gapY(g))).sign(); if (sg == 0) throw PatchArrangeError("a cell's sample point lies on the sphere (internal error)"); row.push_back(sg); }
          sd.push_back(std::move(row)); }
        cads.push_back(std::move(cad)); side.push_back(std::move(sd));
      }
      const RimLoops rl = rimLoops(A, cads, side);
      if (!extra && (rl.loops != L || !rl.simple)) throw PatchArrangeError("the rim has other loops in the finer arrangement (internal error)");
      // the name of each loop: that of a vertex it shares with the coarse arrangement (found by exact comparison)
      // (with pieces across caps, a loop may fall into several chains of pieces on the patches: they get the same name)
      std::vector<int> canon(rl.loops, -1);
      for (int p = 0; p < nP; ++p) for (size_t v = 0; v < cads[p].verts.size(); ++v) {
        const int n = rl.nodeOfVertex[p][v]; if (n < 0 || canon[rl.loopOfNode[n]] >= 0) continue;
        const CadVertex& cv = cads[p].verts[v];
        for (size_t b = 0; b < baseCads[p].verts.size(); ++b) { const int bn = bl.nodeOfVertex[p][b]; if (bn < 0) continue;
          const CadVertex& bv = baseCads[p].verts[b];
          if (AlgReal::cmp(cv.xw, bv.xw) == 0 && AlgReal::cmp(cv.y, bv.y) == 0) { canon[rl.loopOfNode[n]] = bl.loopOfNode[bn]; break; } }
      }
      { std::vector<char> seen(L, 0); for (int j = 0; j < rl.namedLoops; ++j) { if (canon[j] < 0 || (!extra && seen[canon[j]])) throw Unsupported("a loop could not be named"); seen[canon[j]] = 1; } }
      // the points of the rim in the plane, each once (by its node), with the sides of the plane of the rim's pieces that end there
      struct Cr { int loop = -1, p = -1, v = -1, nsg = 0, sg[2] = {0, 0}, half = 0; double u = 0; bool ext = false; Q alpha, beta, kappa; };
      std::map<int, Cr> at;
      for (int p = 0; p < nP; ++p) for (int pc : rl.rimPieces[p]) {
        const Cad& cad = cads[p]; const CadPiece& c = cad.pieces[pc];
        int sp = 2;  // the side of the plane on which the piece runs (computed when needed)
        for (int v : {c.vS, c.vE}) {
          if (signAt(rawP[p], cad.verts[v].x, cad.verts[v].y) != 0) continue;
          if (sp == 2) {
            if (c.curve >= 0) { const Pt2 q2 = cad.pointOn(pc); sp = signAt(rawP[p], q2.x, q2.y); }
            else sp = signAt(rawP[p], cad.walls[c.wall], AlgReal(AlgReal::between(cad.verts[c.vS].y, cad.verts[c.vE].y)));  // a piece of a line s = const
          }
          Cr& cr = at[rl.nodeOfVertex[p][v]]; cr.loop = canon[rl.loopOfNode[rl.nodeOfVertex[p][v]]]; cr.p = p; cr.v = v;
          if (cr.nsg >= 2 || sp == 0) throw Unsupported("the meridian meets the rim in a special position");
          cr.sg[cr.nsg++] = sp;
        }
      }
      std::vector<Cr> half[2];
      for (auto& [n, cr] : at) {
        if (cr.nsg != 2) throw Unsupported("the meridian meets the rim in a special position");  // (also: a point where the rim leaves the patches for a cap)
        const CadVertex& cv = cads[cr.p].verts[cr.v];
        cr.half = signAt(linear(cr.p, hv, dot(hv, c0)), cv.x, cv.y);
        double x, y; cv.doubles(x, y); D3 X, Xs, Xt; pds[cr.p].at(x, y, X, Xs, Xt); cr.u = dotD(toD(ed), X - toD(c0));
        if (cr.half == 0) {
          // on the axis: the rim passes through the pole opposite P (P itself is off the boundary). Every meridian ends
          // there, still on the side of that loop it came from: the point goes last on both halves.
          if (signAt(linear(cr.p, ed, dot(ed, c0)), cv.x, cv.y) >= 0) throw PatchArrangeError("the rim passes through the pole that was classified (internal error)");
          if (!hasFarPole) throw PatchArrangeError("a point of the rim on the axis (internal error)");
          half[0].push_back(cr); half[1].push_back(cr); continue;
        }
        if (cr.sg[0] == cr.sg[1]) continue;  // the meridian touches the rim there: no change of side
        half[cr.half > 0].push_back(cr);
      }
      if (extra) for (const ExtraCrossing& x : extra(m, hv)) {
        if (x.half == 0 || x.loop < 0 || x.loop >= L) throw PatchArrangeError("a crossing across a cap is not in order (internal error)");
        Cr cr; cr.loop = x.loop; cr.half = x.half; cr.ext = true; cr.alpha = x.alpha; cr.beta = x.beta; cr.kappa = x.kappa; cr.u = x.alpha.toDouble() + x.beta.toDouble() * std::sqrt(x.kappa.toDouble());
        half[cr.half > 0].push_back(cr);
      }
      // the sign of (the height of a crossing) - rho
      auto above = [&](const Cr& cr, const Q& rho) {
        if (cr.ext) return signAgainst(cr.alpha, cr.beta, cr.kappa, rho);
        const CadVertex& cv = cads[cr.p].verts[cr.v]; return signAt(linear(cr.p, ed, dot(ed, c0) + rho), cv.x, cv.y);
      };
      struct Found { int loop; bool far; int nearRegion; };  // (far: the loop's far side is inside); applied only when the whole plane went through
      std::vector<Found> found;
      for (std::vector<Cr>& hs : half) {
        std::sort(hs.begin(), hs.end(), [](const Cr& a, const Cr& b) { return a.u > b.u; });  // down from P
        for (size_t i = 0; i + 1 < hs.size(); ++i) {  // the order, exactly: a rational height between each two neighbours
          if (!(hs[i].u - hs[i + 1].u > 1e-9)) throw Unsupported("two crossings of a meridian are too close");
          const Q rho = nearQ(0.5 * (hs[i].u + hs[i + 1].u));
          if (above(hs[i], rho) <= 0 || above(hs[i + 1], rho) >= 0) throw Unsupported("the order of two crossings of a meridian could not be confirmed");
        }
        int status = rootInside, cur = 0; std::map<int, int> nearHere;
        for (const Cr& cr : hs) {
          if (cur == 1 + cr.loop) {  // back across a loop met before on this meridian
            if (cr.half == 0) continue;
            cur = nearHere.at(cr.loop); status = -status; continue;
          }
          found.push_back({cr.loop, status < 0, cur}); nearHere[cr.loop] = cur;
          if (cr.half != 0) { cur = 1 + cr.loop; status = -status; }  // (the point at the opposite pole is the end of the walk, not a crossing)
        }
      }
      for (const Found& f : found) {
        if (!decided[f.loop]) { decided[f.loop] = 1; farInside[f.loop] = f.far; nearOf[f.loop] = f.nearRegion; ++nDecided; }
        else if (farInside[f.loop] != (char)f.far || nearOf[f.loop] != f.nearRegion) throw PatchArrangeError("two meridians disagree about a loop of the rim (internal error)");
      }
    } catch (const Unsupported& e) { if (std::getenv("GEONEL_SF_DEBUG")) std::fprintf(stderr, "  plane %d: %s\n", F.planes, e.what()); continue; } catch (const CadError& e) { if (std::getenv("GEONEL_SF_DEBUG")) std::fprintf(stderr, "  plane %d: %s\n", F.planes, e.what()); continue; }
  }
  if (nDecided < L) throw Unsupported("faces on the cutting surface: some loops of the rim were met by none of the meridians tried");
  F.faces = rootInside > 0 ? 1 : 0; for (int j = 0; j < L; ++j) F.faces += farInside[j];
  F.chi = 2LL * F.faces - L;
  for (int reg = 0; reg <= L; ++reg) {
    const bool in = reg == 0 ? rootInside > 0 : farInside[reg - 1] != 0; if (!in) continue;
    std::vector<int> ls; if (reg > 0) ls.push_back(reg - 1);
    for (int j = 0; j < L; ++j) if (nearOf[j] == reg) { if (farInside[j]) throw PatchArrangeError("a loop of the rim has the solid on both sides (internal error)"); ls.push_back(j); }
    F.faceLoops.push_back(std::move(ls));
  }
  if ((int)F.faceLoops.size() != F.faces) throw PatchArrangeError("the faces of the sphere's part do not add up (internal error)");
  return F;
}
}  // namespace nfaces_detail

}  // namespace geonel::exact
