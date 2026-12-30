// tests_boxes.cpp — the boxes of faces that the Booleans prune with (generic.hpp faceBoxes, mixed.hpp: the box of a
// face's edges) and the pruning itself (faces far from the other operand are passed through; a curve is in a chart
// only where two boxes meet). A box that is too small would let a crossing go unseen, so:
//  1. every box holds its face. The judge is the display mesh (tessellate, an independent walk along the edges and
//     over the surfaces): every corner of every triangle of a face, at two finenesses, and the exact vertices of the
//     face's edges, lie in the face's box; no corner lies in the hole of a box that has one.
//     (On planes, cylinders, cones and tori the corners lie on the face itself, and the room given is 1e-9. The mesh of
//     a face on a sphere overshoots the face's edges - measured: by 1.4 % of the radius at 37 steps a turn - so there
//     the room is a quarter of the mesh's step, and the sharp judges for spheres are three others. Where a box was cut
//     short of a pole of the sphere, the pole is looked up in the mesh: it must not lie in the face. Points spread
//     over each sphere are classified by PointLocator just inside and just outside the sphere: a point where the two
//     answers differ lies on the solid's boundary, on a face of that sphere, and must be in the box of one of them.
//     And the same on circles of the sphere 0.002 and 0.02 radii past every side where a box was cut short.)
//     Over some hundreds of
//     solids: random Booleans of blocks, cylinders, balls, cones and rings about upright and slanted axes, rounded rims
//     (faces of a cone between two circles of a torus), and a screw. To show that the test can fail: shrunk by 2 % the
//     boxes lose points of most faces.
//  2. the result of a Boolean does not depend on the pruning: with all of it switched off (GEONEL_NOPASSTORIC, GEONEL_WIDEARCS,
//     GEONEL_NOHOLES) the same Booleans give the same volume and the same number of faces: 42 where a pin or a ball goes
//     through the hole of a rounded rim, a bead or a groove (boxes that meet but for the hole), and some hundreds of
//     random ones of blocks, cylinders, balls, cones and rings.
// Mutations of the box code, run once by hand on 2026-12-03 (not part of the suite): every pole of a sphere taken as
// outside the face - 9488 checks of part 1 fail; an arc's box from its ends only - 1128; a cone's face never holding
// the apex - 12; the hole 5 % too wide - 58.
#include "geonel/exact/ops.hpp"
#include "geonel/exact/display.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <random>
#ifdef _WIN32  // (the Windows C runtime has no setenv / unsetenv; std::getenv reads what _putenv_s writes, and an empty value removes the name)
static inline int setenv(const char* k, const char* v, int) { return _putenv_s(k, v); }
static inline int unsetenv(const char* k) { return _putenv_s(k, ""); }
#endif
using namespace geonel::exact;
static int g_checks = 0, g_fail = 0;
#define CHECK(c) do { ++g_checks; if (!(c)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #c); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const V3 O3(q(0), q(0), q(0));
// how many random solids and Booleans (the short runs, make test-fast and make sanitize, take a tenth and do not ask for the counts)
#ifdef GENERIC_FAST
enum { PLAIN_SOLIDS = 30, RINGED_SOLIDS = 12, PLAIN_PAIRS = 6, RINGED_PAIRS = 2, FULL = 0 };
#else
enum { PLAIN_SOLIDS = 260, RINGED_SOLIDS = 90, PLAIN_PAIRS = 150, RINGED_PAIRS = 40, FULL = 1 };
#endif

// axes of length one with rational coordinates: upright, along x and y, and slanted
static V3 axisNo(int i) {
  switch (i % 6) {
    case 0: return V3(q(0), q(0), q(1));
    case 1: return V3(q(1), q(0), q(0));
    case 2: return V3(q(1, 3), q(2, 3), q(2, 3));
    case 3: return V3(q(2, 7), q(3, 7), q(6, 7));
    case 4: return V3(q(3, 5), q(4, 5), q(0));
    default: return V3(q(0), q(1), q(0));
  }
}
struct Rng {
  std::mt19937 g; explicit Rng(unsigned s) : g(s) {}
  int n(int lo, int hi) { return lo + (int)(g() % (unsigned)(hi - lo + 1)); }
  Q frac(int lo, int hi, int den) { return q(n(lo * den, hi * den), den); }  // a multiple of 1/den in [lo, hi]
};
// a random primitive about the axis a through a point near the origin; kind 0 block, 1 cylinder, 2 ball, 3 cone, 4 ring
static MixedSolid primitive(Rng& r, int kind, const V3& a) {
  const V3 c(r.frac(-2, 2, 4), r.frac(-2, 2, 4), r.frac(-2, 2, 4));
  switch (kind) {
    case 0: { const Q x = r.frac(-3, 1, 4), y = r.frac(-3, 1, 4), z = r.frac(-3, 1, 4); return toMixed(makeBox(x, y, z, x + r.frac(1, 4, 4), y + r.frac(1, 4, 4), z + r.frac(1, 4, 4))); }
    case 1: { const Q rad = r.frac(1, 3, 4), h = r.frac(-3, 0, 4); return toMixed(CylinderSolid{Cylinder{c, a, rad * rad}, h, h + r.frac(1, 5, 4)}); }
    case 2: { const Q rad = r.frac(1, 3, 4); return toMixed(BallSolid{Sphere{c, rad * rad}}); }
    case 3: { const Q sl = r.frac(1, 3, 4), t0 = r.n(0, 2) ? r.frac(1, 2, 4) : q(0); return toMixed(ConeSolid{Cone{c, r.n(0, 1) ? a : a * q(-1), sl * sl}, t0, t0 + r.frac(1, 3, 4)}); }
    default: { const Q R = r.frac(1, 3, 4) + q(1, 2), rr = r.frac(1, 2, 8); return toMixed(TorusSolid{Torus{c, a, R, R > rr ? rr : R * q(1, 2)}}); }
  }
}
// the frustum about the axis a through o between the circles (rho1, z1) and (rho2, z2)
static MixedSolid frustum(const V3& o, const V3& a, Q rho1, Q z1, Q rho2, Q z2) {
  const Q zv = z1 - rho1 * (z2 - z1) / (rho2 - rho1); const int up = (z1 - zv).sign(); const Q k = ((rho2 - rho1) / (z2 - z1)) * ((rho2 - rho1) / (z2 - z1));
  const Q t1 = (z1 - zv) * Q(up), t2 = (z2 - zv) * Q(up);
  return toMixed(ConeSolid{Cone{o + a * zv, a * Q(up), k}, std::min(t1, t2), std::max(t1, t2)});
}
// a pin with a domed end and a rounded rim about the axis a (the face on the cone lies between two circles of the torus
// until the ring is added), with collars on a thinner shaft and, on the upright axis, a recess in the dome
static std::vector<MixedSolid> screws(const V3& o, const V3& a, int collars, bool recess) {
  std::vector<MixedSolid> out;
  MixedSolid s = toMixed(CylinderSolid{Cylinder{o, a, q(9)}, q(0), q(9, 2)});
  s = boolean(s, frustum(o, a, q(3), q(9, 2), q(14, 5), q(51, 10)), Op::Union);
  s = boolean(s, boolean(toMixed(BallSolid{Sphere{o + a * q(3), q(49, 4)}}), toMixed(CylinderSolid{Cylinder{o, a, q(10000)}, q(51, 10), q(10)}), Op::Intersection), Op::Union);
  s = boolean(s, toMixed(CylinderSolid{Cylinder{o, a, q(1)}, q(-14), q(0)}), Op::Union);
  for (int i = 0; i < collars; ++i) { const Q z = q(-2 - 2 * i); s = boolean(s, frustum(o, a, q(1), z - q(1, 2), q(3, 2), z), Op::Union); s = boolean(s, frustum(o, a, q(3, 2), z, q(1), z + q(1, 2)), Op::Union); }
  if (recess) s = boolean(s, toMixed(makeBox(o[0] - q(1, 2), o[1] - q(1, 2), o[2] + q(11, 2), o[0] + q(1, 2), o[1] + q(1, 2), o[2] + q(10))), Op::Difference);
  out.push_back(s);
  const MixedSolid ring = torusSegment(Torus{o + a * q(9, 2), a, q(2), q(1)}, q(1), q(0), q(4, 5), q(3, 5), true);
  out.push_back(ring);
  out.push_back(boolean(s, ring, Op::Union));
  return out;
}

// the distance of p from the triangle a b c
static double distTri(const double* p, const double* a, const double* b, const double* c) {
  auto sub3 = [](const double* x, const double* y, double* o) { for (int i = 0; i < 3; ++i) o[i] = x[i] - y[i]; };
  auto dot3 = [](const double* x, const double* y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; };
  auto seg = [&](const double* u, const double* v) { double d[3], w[3]; sub3(v, u, d); sub3(p, u, w); const double dd = dot3(d, d); double t = dd > 0 ? dot3(w, d) / dd : 0; t = std::max(0.0, std::min(1.0, t)); double s2 = 0; for (int i = 0; i < 3; ++i) { const double x = w[i] - t * d[i]; s2 += x * x; } return std::sqrt(s2); };
  double ab[3], ac[3], ap[3]; sub3(b, a, ab); sub3(c, a, ac); sub3(p, a, ap);
  const double n[3] = {ab[1] * ac[2] - ab[2] * ac[1], ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]}, nn = dot3(n, n);
  double best = std::min(seg(a, b), std::min(seg(b, c), seg(c, a)));
  if (nn > 0) {  // the foot of p in the plane of the triangle, if it lies inside
    const double h = dot3(ap, n) / nn; double f[3]; for (int i = 0; i < 3; ++i) f[i] = ap[i] - h * n[i];
    const double d00 = dot3(ab, ab), d01 = dot3(ab, ac), d11 = dot3(ac, ac), d20 = dot3(f, ab), d21 = dot3(f, ac), den = d00 * d11 - d01 * d01;
    if (den > 0) { const double v = (d11 * d20 - d01 * d21) / den, w = (d00 * d21 - d01 * d20) / den; if (v >= 0 && w >= 0 && v + w <= 1) best = std::min(best, std::fabs(h) * std::sqrt(nn)); }
  }
  return best;
}
struct BoxStats { int sphereAsked = 0, sphereOn = 0, pastAsked = 0, pastOn = 0, sphereNear = 0; int polesCut = 0, polesAway = 0, polesNearEdge = 0; int solids = 0, faces = 0, unbounded = 0, corners = 0, holes = 0, noApex = 0, sphereCut = 0, arcs = 0, shrunkLoses = 0, shrunkAsked = 0; };
// Every corner of the display mesh of a face in the face's box, none in its hole; the vertices of its edges in the box of
// its edges. B: any second operand (the boxes do not depend on it).
static void checkBoxes(const MixedSolid& m, BoxStats& st) {
  static const MixedSolid far = toMixed(makeBox(q(1000), q(1000), q(1000), q(1001), q(1001), q(1001)));
  std::vector<detail::GenBooler::TestBox> bx;
  try { bx = faceBoxesForTest(m, far); } catch (const BoolError&) { return; }
  std::vector<const detail::GenBooler::TestBox*> of(m.faces.size(), nullptr);
  for (const auto& b : bx) if (b.solid == 0 && b.face >= 0 && b.face < (int)m.faces.size()) of[b.face] = &b;
  ++st.solids;
  bool all = true; for (size_t i = 0; i < m.faces.size(); ++i) all = all && of[i];
  CHECK(all);
  if (!all) return;
  double ext = 1; for (const MVertex& v : m.verts) for (int c = 0; c < 3; ++c) ext = std::max(ext, std::fabs(v.p[c]));
  const double eps = 1e-9 * ext;
  auto room = [&](int f, int per) { const MFace& ff = m.faces[f]; return ff.sph >= 0 ? eps + std::sqrt(m.sphs[ff.sph].r2.toDouble()) * 6.2831853 / per / 4 : eps; };
  // points of each sphere that lie on the boundary of the solid (by the kernel's point classification, a little inside and a little outside the sphere).
  // The classification must not lean on the boxes under test: it uses none of faces on curved surfaces (insideRat without qbox_), and the boxes of
  // planar faces' edges are made the old way for it (GEONEL_WIDEARCS while the locator takes the solid in: every arc in the box of its whole circle).
  // (A point where another face passes - a plane that touches the sphere, say - is on the boundary without being on a face of the sphere: such
  // points are left out, by the distance to the other faces in the mesh.)
  const DisplayMesh fine = tessellate(m, 96);
  std::unique_ptr<PointLocator> loc;
  if (!m.sphs.empty()) { setenv("GEONEL_WIDEARCS", "1", 1); try { loc.reset(new PointLocator(m)); } catch (const BoolError&) {} unsetenv("GEONEL_WIDEARCS"); }
  for (size_t si = 0; si < m.sphs.size() && loc; ++si) {
    std::vector<const detail::GenBooler::TestBox*> bs; for (size_t i = 0; i < m.faces.size(); ++i) if (m.faces[i].sph == (int)si) bs.push_back(of[i]);
    if (bs.empty()) continue;
    const Sphere& sp = m.sphs[si]; const double rad = std::sqrt(sp.r2.toDouble()), cx[3] = {sp.c[0].toDouble(), sp.c[1].toDouble(), sp.c[2].toDouble()}, delta = 1e-5 * rad, slack = 1e-3 * rad;
    unsigned long long lcg = 88172645463325252ull + si * 7919 + (unsigned long long)st.solids * 104729;
    auto next = [&]() { lcg ^= lcg << 13; lcg ^= lcg >> 7; lcg ^= lcg << 17; return (double)(lcg >> 11) / 9007199254740992.0; };
    auto onBoundaryInABox = [&](const double* u) {  // 0: could not be classified, 1: not on the boundary of the solid, 2: on it and in a box, 3: on it and in no box, 4: another face is near
      int side[2] = {0, 0};
      try { for (int j = 0; j < 2; ++j) { const double rr = rad + (j ? delta : -delta); side[j] = loc->at(V3(Q::fromDouble(cx[0] + rr * u[0]), Q::fromDouble(cx[1] + rr * u[1]), Q::fromDouble(cx[2] + rr * u[2]))); } } catch (const BoolError&) { return 0; }
      if (side[0] == side[1]) return 1;
      const double P[3] = {cx[0] + rad * u[0], cx[1] + rad * u[1], cx[2] + rad * u[2]};
      for (size_t t = 0; t < fine.face.size(); ++t) { const int f = fine.face[t]; if (f >= 0 && f < (int)m.faces.size() && m.faces[f].sph != (int)si && distTri(P, &fine.pos[9 * t], &fine.pos[9 * t + 3], &fine.pos[9 * t + 6]) < 0.01 * rad) return 4; }
      bool in = false;
      for (const auto* b : bs) { bool here = !b->empty; for (int c = 0; c < 3 && here; ++c) { const double x = cx[c] + rad * u[c]; here = b->inf || (x >= b->lo[c] - slack && x <= b->hi[c] + slack); } in = in || here; }
      if (!in) {
        std::printf("    solid %d: a point of sphere %zu (centre %.6f %.6f %.6f, radius %.6f) on the boundary of the solid, in no box: %.6f %.6f %.6f\n", st.solids, si, cx[0], cx[1], cx[2], rad, cx[0] + rad * u[0], cx[1] + rad * u[1], cx[2] + rad * u[2]);
        for (const auto* b : bs) std::printf("      face %d: box [%.6f %.6f] [%.6f %.6f] [%.6f %.6f]\n", b->face, b->lo[0], b->hi[0], b->lo[1], b->hi[1], b->lo[2], b->hi[2]);
      }
      return in ? 2 : 3;
    };
    // just beyond every side where a box was cut short of the pole: circles of the sphere 0.002 and 0.02 radii past the cut
    for (const auto* b : bs) if (!b->inf && !b->empty) for (int c = 0; c < 3; ++c) for (int sg : {-1, 1}) {
      const double cutAt = sg > 0 ? b->hi[c] : b->lo[c];
      if (sg > 0 ? !(cutAt < cx[c] + rad - 1e-6 * rad) : !(cutAt > cx[c] - rad + 1e-6 * rad)) continue;
      for (double past : {0.002, 0.02}) {
        const double h = (cutAt - cx[c]) / rad + sg * past; if (std::fabs(h) >= 1) continue;
        const double w = std::sqrt(1 - h * h), ph0 = 6.2831853 * next();
        for (int k = 0; k < 16; ++k) {
          double u[3]; u[c] = h; u[(c + 1) % 3] = w * std::cos(ph0 + k * 0.3926991); u[(c + 2) % 3] = w * std::sin(ph0 + k * 0.3926991);
          const int r = onBoundaryInABox(u); if (!r) continue;
          ++st.pastAsked; if (r == 2 || r == 3) ++st.pastOn; if (r == 4) ++st.sphereNear; CHECK(r != 3);
        }
      }
    }
    for (int k = 0; k < 126; ++k) {
      double u[3];
      if (k < 6) { u[0] = u[1] = u[2] = 0; u[k / 2] = k % 2 ? 1 : -1; }                                   // the poles
      else if (k < 66) { const int c = (k - 6) % 3, sg = (k / 3) % 2 ? 1 : -1; const double t = 0.02 + 0.3 * next(), ph = 6.2831853 * next(); u[c] = sg * std::cos(t); u[(c + 1) % 3] = std::sin(t) * std::cos(ph); u[(c + 2) % 3] = std::sin(t) * std::sin(ph); }  // near a pole
      else { const double z = 2 * next() - 1, ph = 6.2831853 * next(), w = std::sqrt(std::max(0.0, 1 - z * z)); u[0] = w * std::cos(ph); u[1] = w * std::sin(ph); u[2] = z; }  // anywhere
      const int r = onBoundaryInABox(u); if (!r) continue;
      ++st.sphereAsked; if (r == 2 || r == 3) ++st.sphereOn; if (r == 4) ++st.sphereNear; CHECK(r != 3);
    }
  }
  std::vector<char> bad(m.faces.size(), 0), inHole(m.faces.size(), 0), lost(m.faces.size(), 0), badEdge(m.faces.size(), 0), any(m.faces.size(), 0);
  for (int per : {96, 37}) {
    const DisplayMesh d = per == 96 ? fine : tessellate(m, per);
    for (size_t t = 0; t < d.face.size(); ++t) {
      const int f = d.face[t]; if (f < 0 || f >= (int)m.faces.size()) continue;
      const auto& b = *of[f]; if (b.inf) continue;
      const double eps = room(f, per);
      for (int k = 0; k < 3; ++k) {
        const double* p = &d.pos[9 * t + 3 * k]; ++st.corners; any[f] = 1;
        if (b.empty) { bad[f] = 1; continue; }
        for (int c = 0; c < 3; ++c) {
          if (p[c] < b.lo[c] - eps || p[c] > b.hi[c] + eps) bad[f] = 1;
          const double mid = 0.5 * (b.lo[c] + b.hi[c]), half = 0.49 * (b.hi[c] - b.lo[c]);  // (the box shrunk by 2 %)
          if (p[c] < mid - half || p[c] > mid + half) lost[f] = 1;
        }
        if (b.hole) { double w[3], along = 0, d2 = 0; for (int c = 0; c < 3; ++c) { w[c] = p[c] - b.ho[c]; along += w[c] * b.ha[c]; } for (int c = 0; c < 3; ++c) { const double u = w[c] - along * b.ha[c]; d2 += u * u; } 
          // (a corner of the mesh of a face on a torus may be off the torus - measured: by 2.6e-4 at 37 steps a turn, along edges - and is then that much nearer the axis at most)
          double off = 0; if (m.faces[f].tor >= 0) { const Torus& T = m.tori[m.faces[f].tor]; off = std::fabs(std::sqrt((std::sqrt(d2) - T.R.toDouble()) * (std::sqrt(d2) - T.R.toDouble()) + along * along) - T.r.toDouble()); }
          if (std::sqrt(d2) < b.hr - eps - off) inHole[f] = 1; }
      }
    }
  }
  for (size_t i = 0; i < m.faces.size(); ++i) {
    const MFace& f = m.faces[i]; const auto& b = *of[i];
    ++st.faces; if (b.inf) { ++st.unbounded; continue; }
    if (b.hole) ++st.holes;
    if (b.noApex) ++st.noApex;
    bool poleIn = false;
    if (f.sph >= 0 && !f.loops.empty()) {
      const Sphere& sp = m.sphs[f.sph]; const double rad = std::sqrt(sp.r2.toDouble()), h = rad * (6.2831853 / 96) * (6.2831853 / 96) / 4; bool cut = false;
      for (int c = 0; c < 3; ++c) for (int sg : {-1, 1}) {
        const double top = sp.c[c].toDouble() + sg * rad;
        if (sg > 0 ? !(b.hi[c] < top - 1e-6 * rad) : !(b.lo[c] > top + 1e-6 * rad)) continue;  // (the box reaches this pole)
        cut = true; ++st.polesCut;
        // the pole in the mesh: how far from this face, how far from the others
        double pole[3] = {sp.c[0].toDouble(), sp.c[1].toDouble(), sp.c[2].toDouble()}; pole[c] = top; double own = 1e300, other = 1e300;
        for (size_t t = 0; t < fine.face.size(); ++t) { const double dd = distTri(pole, &fine.pos[9 * t], &fine.pos[9 * t + 3], &fine.pos[9 * t + 6]); if (fine.face[t] == (int)i) own = std::min(own, dd); else other = std::min(other, dd); }
        if (own > 20 * h) ++st.polesAway;                 // not in the face, clearly: the cut is right
        else if (own < 2 * h && other > 20 * h) poleIn = true;  // in the face, clearly: the box is too small
        else ++st.polesNearEdge;                          // an edge of the face passes within the mesh's reach of the pole: the mesh cannot tell
      }
      st.sphereCut += cut;
    }
    CHECK(!poleIn);
    if (b.edges) for (const auto& l : f.loops) for (const HalfEdge& e : l) {
      if (e.kind == EKind::Arc) ++st.arcs;
      if (e.kind == EKind::Closed) continue;
      std::vector<const double*> pts{m.verts[e.from].p, m.verts[e.to].p};
      if (e.kind == EKind::Quartic && e.mid >= 0) pts.push_back(m.verts[e.mid].p);
      for (const double* p : pts) for (int c = 0; c < 3; ++c) if (p[c] < b.elo[c] - eps || p[c] > b.ehi[c] + eps || p[c] < b.lo[c] - eps || p[c] > b.hi[c] + eps) badEdge[i] = 1;
    }
    CHECK(!bad[i]); CHECK(!inHole[i]); CHECK(!badEdge[i]);
    if (bad[i] || inHole[i] || badEdge[i]) std::printf("    face %zu (planar %d cyl %d sph %d cone %d tor %d): box %d hole %d edges %d\n", i, (int)f.planar, f.cyl, f.sph, f.cone, f.tor, (int)bad[i], (int)inHole[i], (int)badEdge[i]);
    if (any[i]) { ++st.shrunkAsked; st.shrunkLoses += lost[i]; }
  }
}

// random solids: a primitive, then up to three Booleans with further primitives about the same axis (blocks stay upright)
static std::vector<MixedSolid> randomSolids(unsigned seed, int count, bool withRings, int* refused) {
  std::vector<MixedSolid> out; Rng r(seed);
  for (int i = 0; i < count; ++i) {
    const V3 a = axisNo(r.n(0, 5)); const int kinds = withRings ? 4 : 3;
    MixedSolid s = primitive(r, r.n(0, kinds), a);
    const int steps = r.n(1, 3);
    for (int j = 0; j < steps; ++j) {
      const MixedSolid t = primitive(r, r.n(0, kinds), a); const Op op = r.n(0, 2) == 0 ? Op::Union : r.n(0, 1) ? Op::Difference : Op::Intersection;
      try { MixedSolid n = boolean(s, t, op); if (!n.faces.empty()) s = std::move(n); } catch (const BoolError&) { if (refused) ++*refused; }
    }
    out.push_back(std::move(s));
  }
  return out;
}

static void testBoxesHoldFaces() {
  std::printf("[every face in its box: the corners of the display mesh, the vertices of the edges]\n");
  BoxStats st; int refused = 0;
  for (const MixedSolid& m : randomSolids(20261203u, PLAIN_SOLIDS, false, &refused)) checkBoxes(m, st);  // blocks, cylinders, balls, cones
  for (const MixedSolid& m : randomSolids(77u, RINGED_SOLIDS, true, &refused)) checkBoxes(m, st);            // ... and rings
  int rims = 0;
  for (int ai = 0; ai < 6; ++ai) {
    const V3 a = axisNo(ai), o(q(ai, 3), q(-ai, 5), q(1, 7));
    try { for (const MixedSolid& m : screws(o, a, ai % 3, ai == 0)) { checkBoxes(m, st); ++rims; } } catch (const BoolError& e) { std::printf("    screw about axis %d: %s\n", ai, e.what()); CHECK(false); }
    // rounded rims of other kinds: a frustum's top rim (cone and plane), a bead round a shaft, a groove
    try {
      MixedSolid s = boolean(frustum(o, a, q(6), q(0), q(33, 10), q(18, 5)), frustum(o, a, q(33, 10), q(18, 5), q(5, 2), q(4)), Op::Union); checkBoxes(s, st);
      const MixedSolid ring = torusSegment(Torus{o + a * q(3), a, q(5, 2), q(1)}, q(4, 5), q(3, 5), q(0), q(1), true); checkBoxes(ring, st);
      checkBoxes(boolean(s, ring, Op::Union), st);
      const MixedSolid shaft = toMixed(CylinderSolid{Cylinder{o, a, q(9)}, q(0), q(6)});
      checkBoxes(boolean(shaft, torusSegment(Torus{o + a * q(3), a, q(12, 5), q(1)}, q(3, 5), q(4, 5), q(3, 5), q(-4, 5), false), Op::Union), st);
      checkBoxes(boolean(shaft, torusSegment(Torus{o + a * q(3), a, q(18, 5), q(1)}, q(-3, 5), q(4, 5), q(-3, 5), q(-4, 5), true), Op::Difference), st);
      rims += 5;
    } catch (const BoolError& e) { std::printf("    rims about axis %d: %s\n", ai, e.what()); CHECK(false); }
  }
  std::printf("  %d solids (%d of them rims and screws; %d Booleans refused while building), %d faces (%d without a bound), %d corners of triangles\n", st.solids, rims, refused, st.faces, st.unbounded, st.corners);
  std::printf("  among them: %d arcs of conics, %d faces of spheres with a box smaller than the sphere, %d faces of cones without the apex, %d boxes with a hole\n", st.arcs, st.sphereCut, st.noApex, st.holes);
  std::printf("  poles of spheres that a box was cut short of: %d; in the mesh %d lie clearly outside the face, %d so near an edge of it that the mesh cannot tell, none in it\n", st.polesCut, st.polesAway, st.polesNearEdge);
  std::printf("  points of spheres classified inside and outside: %d, of them on the boundary of the solid (and in a box of a face of that sphere): %d\n", st.sphereAsked, st.sphereOn);
  std::printf("  points of spheres just past a cut of a box: %d, of them on the boundary of the solid (on another face of that sphere, in its box): %d; left out of both counts, because another face passes within a hundredth of the radius: %d\n", st.pastAsked, st.pastOn, st.sphereNear);
  std::printf("  shrunk by 2 %% the boxes lose a corner of %d of %d faces\n", st.shrunkLoses, st.shrunkAsked);
  if (FULL) { CHECK(st.solids >= 300 && st.arcs > 200 && st.sphereCut > 20 && st.noApex > 10 && st.holes > 10); CHECK(st.polesAway > 100); CHECK(st.sphereOn > 2000); CHECK(st.pastAsked > 2000); }
  CHECK(st.shrunkLoses * 10 > st.shrunkAsked * 8);  // (the boxes are tight: the test would see one that is too small)
}

// The same Boolean with the pruning as it is and with all of it switched off.
static void testPruningChangesNothing(bool holesOnly) {
  std::printf("[the same Booleans with and without the pruning]\n");
  struct Off { Off() { setenv("GEONEL_NOPASSTORIC", "1", 1); setenv("GEONEL_WIDEARCS", "1", 1); setenv("GEONEL_NOHOLES", "1", 1); setenv("GEONEL_NORAYBOX", "1", 1); } ~Off() { unsetenv("GEONEL_NOPASSTORIC"); unsetenv("GEONEL_WIDEARCS"); unsetenv("GEONEL_NOHOLES"); unsetenv("GEONEL_NORAYBOX"); } };
  int done = 0, both = 0, refusedBoth = 0, oneSided = 0, oneSidedInternal = 0, withTorus = 0, passed = 0, holeSaved = 0; long long holePairs = 0; double worst = 0, tOn = 0, tOff = 0;
  const int only = std::getenv("GEONEL_ONLY") ? std::atoi(std::getenv("GEONEL_ONLY")) : 0; int asked = 0;  // (GEONEL_ONLY=n: the n-th comparison alone)
  double worstToric = 0; int sameShape = 0;
  // the faces of a solid by kind of surface, number of loops and number of edges
  auto shape = [](const MixedSolid& m) { std::vector<std::array<int, 3>> v; for (const MFace& f : m.faces) { int e = 0; for (const auto& l : f.loops) e += (int)l.size(); v.push_back({f.planar ? 0 : f.cyl >= 0 ? 1 : f.sph >= 0 ? 2 : f.cone >= 0 ? 3 : 4, (int)f.loops.size(), e}); } std::sort(v.begin(), v.end()); return v; };
  auto compare = [&](const MixedSolid& A, const MixedSolid& B, Op op) {
    if (++asked != only && only) return;
    MixedSolid r1, r2; bool ok1 = true, ok2 = true; std::string why1, why2;
    const unsigned long long p0 = g_engine.passedBesideTorus; const auto t0 = std::chrono::steady_clock::now();
    try { r1 = boolean(A, B, op); } catch (const BoolError& e) { ok1 = false; why1 = e.what(); }
    const auto t1 = std::chrono::steady_clock::now(); passed += g_engine.passedBesideTorus > p0;
    { Off off; try { r2 = boolean(A, B, op); } catch (const BoolError& e) { ok2 = false; why2 = e.what(); } }
    const auto t2 = std::chrono::steady_clock::now(); tOn += std::chrono::duration<double>(t1 - t0).count(); tOff += std::chrono::duration<double>(t2 - t1).count();
    ++done; withTorus += !A.tori.empty() || !B.tori.empty();
    // pairs of faces, one of each solid, whose boxes meet but for the hole of one of them (the same test as FBox::meets)
    try {
      const auto bx = faceBoxesForTest(A, B); long long n = 0;
      auto inHole = [](const detail::GenBooler::TestBox& x, const detail::GenBooler::TestBox& h) {
        if (!h.hole || x.inf || x.empty) return false;
        for (int m = 0; m < 8; ++m) { double w[3], t = 0, d2 = 0; for (int c = 0; c < 3; ++c) { w[c] = ((m >> c) & 1 ? x.hi[c] : x.lo[c]) - h.ho[c]; t += w[c] * h.ha[c]; } for (int c = 0; c < 3; ++c) { const double u = w[c] - t * h.ha[c]; d2 += u * u; } if (!(d2 < h.hr * h.hr)) return false; }
        return true; };
      for (const auto& x : bx) for (const auto& y : bx) if (x.solid == 0 && y.solid == 1 && !x.inf && !y.inf && !x.empty && !y.empty) {
        bool apart = false; for (int c = 0; c < 3; ++c) apart = apart || x.hi[c] < y.lo[c] || y.hi[c] < x.lo[c];
        if (!apart && (inHole(x, y) || inHole(y, x))) ++n;
      }
      holePairs += n; holeSaved += n > 0;
    } catch (const BoolError&) {}
    if (std::getenv("GEONEL_PROGRESS")) std::fprintf(stderr, "  %d: %.2f s with, %.2f s without (faces %zu and %zu, tori %zu %zu)\n", done, std::chrono::duration<double>(t1 - t0).count(), std::chrono::duration<double>(t2 - t1).count(), A.faces.size(), B.faces.size(), A.tori.size(), B.tori.size());
    if (!ok1 && !ok2) { ++refusedBoth; if (std::getenv("GEONEL_PROGRESS")) std::fprintf(stderr, "    refused: %s | %s\n", why1.c_str(), why2.c_str()); return; }
    if (ok1 != ok2) {
      // Solved one way only. The other way gave up with an internal error (never an answer): the pruning then did not change
      // an answer, it kept the engine away from a place where it fails (docs/STATUS.md lists these). The one answer there is
      // is checked by itself: with a second operation of the same two solids, solved the same way, the volumes must add up
      // (I + D = A, U - D = B, U + I = A + B). Anything else - a refusal that is not internal, an identity that cannot be
      // had or does not hold - counts as a difference.
      const std::string& why = ok1 ? why2 : why1; const MixedSolid& r = ok1 ? r1 : r2; bool checked = false; double off = 0;
      if (why.find("internal") != std::string::npos) {
        const double vA = volume(A), vB = volume(B), v = volume(r);
        auto other = [&](Op o, double& out) { try { if (ok1) out = volume(boolean(A, B, o)); else { Off f; out = volume(boolean(A, B, o)); } return true; } catch (const BoolError&) { return false; } };
        double w = 0;
        if (op == Op::Intersection) { if (other(Op::Difference, w)) { checked = true; off = v + w - vA; } else if (other(Op::Union, w)) { checked = true; off = w + v - vA - vB; } }
        else if (op == Op::Difference) { if (other(Op::Intersection, w)) { checked = true; off = w + v - vA; } else if (other(Op::Union, w)) { checked = true; off = w - v - vB; } }
        else { if (other(Op::Difference, w)) { checked = true; off = v - w - vB; } else if (other(Op::Intersection, w)) { checked = true; off = v + w - vA - vB; } }
        if (checked && std::fabs(off) <= 1e-6 * std::max(vA, vB)) { ++oneSidedInternal; std::printf("    comparison %d: solved only %s the pruning (the other way: %s); the one answer adds up with a second operation to %.1e\n", asked, ok1 ? "with" : "without", why.c_str(), off); return; }
      }
      ++oneSided; std::printf("    comparison %d: solved only %s the pruning (the other way: %s)%s\n", asked, ok1 ? "with" : "without", why.c_str(), checked ? "; the one answer does NOT add up" : ""); return;
    }
    ++both;
    // (the volume of a solid with arcs on a torus is integrated along sample points of the arcs - mixed.hpp volume(): good to about 1e-5 of the
    // volume next to the arc before extrapolation - so it follows where the arcs were cut; without such arcs the two must agree to rounding)
    const bool toric = !r1.torics.empty() || !r2.torics.empty();
    const double v1 = volume(r1), v2 = volume(r2), rel = std::fabs(v1 - v2) / std::max(1.0, std::fabs(v2)), tol = toric ? 1e-6 : 1e-9;
    (toric ? worstToric : worst) = std::max(toric ? worstToric : worst, rel);
    const bool same = shape(r1) == shape(r2); sameShape += same;
    CHECK(rel <= tol); CHECK(r1.faces.size() == r2.faces.size()); CHECK(analyze(r1).closed == analyze(r2).closed);
    if (rel > tol || r1.faces.size() != r2.faces.size() || !same) std::printf("    comparison %d: volumes %.12g %.12g, faces %zu %zu, the faces' loops and edges %s\n", asked, v1, v2, r1.faces.size(), r2.faces.size(), same ? "the same" : "differ");
  };
  auto report = [&]() {
    std::printf("  in %d of the Booleans a hole kept boxes apart that meet otherwise (%lld pairs of faces)\n", holeSaved, holePairs);
    std::printf("  %d Booleans (%d with a torus; in %d of them faces were passed through beside one): %d solved both ways, %d refused both ways, %d one way only (and %d where the other way was an internal error and the one answer adds up); %.1f s with the pruning, %.1f s without\n",
                done, withTorus, passed, both, refusedBoth, oneSided, oneSidedInternal, tOn, tOff);
    std::printf("  worst volume difference (relative): %.1e without arcs on a torus in the result, %.1e with; the same faces by surface, loops and edges in %d of %d\n", worst, worstToric, sameShape, both);
  };
  // Through the hole: a rounded rim (a face of a cone between two circles of the torus), a bead round a shaft and a groove in one (faces cut out
  // of a torus). A pin or a ball on the axis changes the middle only: its faces lie in the hole of the boxes of the faces on and beside the torus.
  // (A whole ring with a web across its hole would be the plainest case; its second Boolean is refused - "an edge of an operand whose curve is
  // not known" - with and without the pruning.)
  for (int ai = 0; ai < 6; ++ai) {
    const V3 a = axisNo(ai), o(q(ai, 3), q(-ai, 5), q(1, 7));
    try {
      const MixedSolid rounded = boolean(boolean(frustum(o, a, q(6), q(0), q(33, 10), q(18, 5)), frustum(o, a, q(33, 10), q(18, 5), q(5, 2), q(4)), Op::Union),
                                         torusSegment(Torus{o + a * q(3), a, q(5, 2), q(1)}, q(4, 5), q(3, 5), q(0), q(1), true), Op::Union);
      const MixedSolid shaft = toMixed(CylinderSolid{Cylinder{o, a, q(9)}, q(0), q(6)});
      const MixedSolid bead = boolean(shaft, torusSegment(Torus{o + a * q(3), a, q(12, 5), q(1)}, q(3, 5), q(4, 5), q(3, 5), q(-4, 5), false), Op::Union);
      const MixedSolid groove = boolean(shaft, torusSegment(Torus{o + a * q(3), a, q(18, 5), q(1)}, q(-3, 5), q(4, 5), q(-3, 5), q(-4, 5), true), Op::Difference);
      auto pin = [&](Q z0, Q z1) { return toMixed(CylinderSolid{Cylinder{o, a, q(1, 4)}, z0, z1}); };
      compare(rounded, pin(q(3), q(5)), Op::Union); compare(rounded, pin(q(-1), q(5)), Op::Difference);
      compare(rounded, toMixed(BallSolid{Sphere{o + a * q(4), q(1)}}), ai % 2 ? Op::Union : Op::Difference);
      compare(bead, pin(q(-1), q(7)), Op::Difference); compare(bead, pin(q(5), q(7)), Op::Union);
      compare(groove, pin(q(-1), q(7)), Op::Difference); compare(groove, toMixed(BallSolid{Sphere{o + a * q(6), q(1)}}), ai % 2 ? Op::Difference : Op::Union);
    } catch (const BoolError& e) { std::printf("    through the hole, axis %d: %s\n", ai, e.what()); CHECK(false); }
  }
  const int holesFirst = holeSaved;
  if (holesOnly) { report(); return; }
  // solids of blocks, cylinders, balls and cones against a ring, a rounded rim's ring, or another such solid
  Rng r(4711u);
  const std::vector<MixedSolid> plain = randomSolids(99u, PLAIN_PAIRS, false, nullptr), ringed = randomSolids(1234u, RINGED_PAIRS, true, nullptr);
  for (size_t i = 0; i < plain.size(); ++i) {
    const MixedSolid& A = plain[i]; const V3 a = axisNo((int)i); const Op op = i % 3 == 0 ? Op::Union : i % 3 == 1 ? Op::Difference : Op::Intersection;
    if (i % 2 == 0) compare(A, primitive(r, 4, a), op);                                  // a whole ring
    else { const Q R = r.frac(1, 2, 4) + q(1); compare(A, torusSegment(Torus{V3(r.frac(-1, 1, 4), r.frac(-1, 1, 4), r.frac(-1, 1, 4)), a, R, q(1, 2)}, q(1, 2), q(0), q(3, 10), q(2, 5), true), op); }  // a piece of a ring: faces cut out of a torus
    compare(A, plain[(i * 7 + 3) % plain.size()], op);                                   // no torus: the special-purpose code and its boxes of edges
  }
  for (size_t i = 0; i < ringed.size(); ++i) compare(ringed[i], plain[(i * 5 + 1) % plain.size()], i % 2 ? Op::Union : Op::Difference);  // faces on tori on the first side
  report();
  // (Until 2026-12-05: one comparison, 221, solved one way only, and 15 refused both ways with internal errors - a crossing
  // lost on the other nappe of a cone, see tests_generic testOtherNappe. What is left is refused both ways as unsupported:
  // "an edge of an operand whose curve is not known", comparisons 344 and 367.)
  CHECK(oneSided == 0); CHECK(oneSidedInternal == 0);
  if (FULL && !only) { CHECK(both >= 250); CHECK(passed >= 20); CHECK(refusedBoth <= 2); }
  if (!only) CHECK(holesFirst >= 20);
}

// A screw cut along its axis and square to it. (The boxes at work in the point classification of an operand with faces
// on a torus - a ray is only followed into the charts of the faces whose boxes it passes, generic.hpp insideGen - and
// in the choice of the pairs of surfaces whose curve is looked at, mixed.hpp: a closed conic's box is its disc's.)
// Known: a solid of revolution is halved by a plane through its axis. Judges: the two parts add up to the solid, the
// display mesh, and the same cut with all the pruning off.
static void testCutsAlongTheAxis() {
  std::printf("[a screw cut along its axis: rays against the boxes of the faces]\n");
  struct Off { Off() { setenv("GEONEL_NOPASSTORIC", "1", 1); setenv("GEONEL_WIDEARCS", "1", 1); setenv("GEONEL_NOHOLES", "1", 1); setenv("GEONEL_NORAYBOX", "1", 1); } ~Off() { unsetenv("GEONEL_NOPASSTORIC"); unsetenv("GEONEL_WIDEARCS"); unsetenv("GEONEL_NOHOLES"); unsetenv("GEONEL_NORAYBOX"); } };
  int cuts = 0, gapped = 0; double tOn = 0, tOff = 0, worst = 0, worstHalf = 0; const unsigned long long s0 = g_engine.raySurfacesSkipped, p0 = g_engine.rayPointsSkipped, l0 = g_engine.rayPointsLocated;
  unsigned long long locOff = 0;
  for (int ai : {0, 3, 5}) {
    const V3 a = axisNo(ai), o(q(ai, 3), q(-ai, 5), q(1, 7));
    MixedSolid screw;
    try { screw = screws(o, a, FULL ? 6 : 3, false)[2]; } catch (const BoolError& e) { std::printf("    the screw about axis %d: %s\n", ai, e.what()); CHECK(false); continue; }
    const double V = volume(screw);
    const V3 side = cross(a, V3(q(1), q(0), q(0))), n1 = isZero(side) ? V3(q(0), q(1), q(0)) : side, n2 = cross(a, n1) * q(3) + n1 * q(4);
    struct Cut { Plane pl; bool half; };
    const std::vector<Cut> list{{Plane{n1, dot(n1, o)}, true}, {Plane{n2, dot(n2, o)}, true},   // through the axis: through the apex of every cone
                                {Plane{a, dot(a, o) - q(2)}, false},                           // square to it, in the plane of the circle between the two flanks of a collar
                                {Plane{a, dot(a, o) + q(9, 2)}, false}};                       // ... and in the plane of the middle circle of the rounded rim's torus
    for (const Cut& c : list) {
      ++cuts;
      try {
        const auto t0 = std::chrono::steady_clock::now();
        const SolidSplit sp = splitByPlane(screw, c.pl);
        const auto t1 = std::chrono::steady_clock::now(); const unsigned long long la = g_engine.rayPointsLocated;
        SolidSplit so; { Off off; so = splitByPlane(screw, c.pl); }
        const auto t2 = std::chrono::steady_clock::now(); locOff += g_engine.rayPointsLocated - la; g_engine.rayPointsLocated = la;
        tOn += std::chrono::duration<double>(t1 - t0).count(); tOff += std::chrono::duration<double>(t2 - t1).count();
        const double vb = volume(sp.below), va = volume(sp.above);
        worst = std::max(worst, std::fabs(vb + va - V) / V); CHECK(std::fabs(vb + va - V) <= 1e-6 * V);
        if (c.half) { worstHalf = std::max(worstHalf, std::fabs(vb - va) / V); CHECK(std::fabs(vb - va) <= 1e-6 * V); }
        for (const MixedSolid* m : {&sp.below, &sp.above}) {
          CHECK(analyze(*m).closed);
          const DisplayMesh d = tessellate(*m, 96); const size_t gaps = meshGaps(d), gapsOff = meshGaps(tessellate(m == &sp.below ? so.below : so.above, 96));
          // (About the slanted axis the display mesh of the halves has gaps - 110 and 82 on 2026-12-03, the same with the pruning off; the solids
          // are closed and their volumes right. Not looked into: a matter of the display, counted here so that it is not forgotten.)
          if (gaps) { ++gapped; std::printf("    axis %d, cut %d: %zu gaps in the display mesh (with the pruning off: %zu)\n", ai, cuts, gaps, gapsOff); }
          CHECK(gaps == gapsOff); CHECK(std::fabs(meshVolume(d) - volume(*m)) <= 3e-3 * V);
        }
        CHECK(std::fabs(volume(so.below) - vb) <= 1e-6 * V && std::fabs(volume(so.above) - va) <= 1e-6 * V);
        CHECK(so.below.faces.size() == sp.below.faces.size() && so.above.faces.size() == sp.above.faces.size());
      } catch (const BoolError& e) { std::printf("    axis %d, cut %d: %s\n", ai, cuts, e.what()); CHECK(false); }
    }
  }
  const unsigned long long surf = g_engine.raySurfacesSkipped - s0, pts = g_engine.rayPointsSkipped - p0, loc = g_engine.rayPointsLocated - l0;
  std::printf("  %d cuts: the parts add up to %.1e of the volume, the halves agree to %.1e; %.1f s, with all the pruning off %.1f s\n", cuts, worst, worstHalf, tOn, tOff);
  std::printf("  rays: %llu surfaces left out by their boxes, %llu points left out, %llu points looked up in a chart (with the pruning off: %llu)\n", surf, pts, loc, locOff);
  std::printf("  parts with gaps in the display mesh: %d\n", gapped);
  CHECK(surf > 0 && pts > 0); CHECK(loc < locOff);
}

int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  const char* part = std::getenv("GEONEL_PART");  // (1 or 2: one half only, 3: of the second half the Booleans through a hole only - for work on the test itself)
  try { if (!part || part[0] == '1') testBoxesHoldFaces(); if (!part || part[0] == '4') testCutsAlongTheAxis(); if (!part || part[0] == '2' || part[0] == '3') testPruningChangesNothing(part && part[0] == '3'); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
