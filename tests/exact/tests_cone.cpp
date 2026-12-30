// tests_cone.cpp — cones in the mixed kernel (M4, cones): solids with conical faces against planar solids
// and against each other.
//
// Judges: closed-form volumes, numerical slice integrals (independent of the kernel's own volume), exact
// identities between the three operations, the display mesh, and pyramids inside and around every cone through the
// exact planar kernel.
#include "geonel/exact/display.hpp"
#include <chrono>
#include <cstdio>
#include <random>
using namespace geonel::exact;

#ifndef CONE_N
#define CONE_N 16
#endif
#ifndef CONE_SEED
#define CONE_SEED 2236
#endif
#ifndef CONEPAIR_N
#define CONEPAIR_N 8
#endif
#ifndef CONEPAIR_SEED
#define CONEPAIR_SEED 1732
#endif

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
static bool near(double a, double b, double eps = 1e-9) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static Solid box(long long x0, long long y0, long long z0, long long x1, long long y1, long long z1) { return makeBox(q(x0), q(y0), q(z0), q(x1), q(y1), q(z1)); }
static const V3 X(q(1), q(0), q(0)), Y(q(0), q(1), q(0)), Z(q(0), q(0), q(1)), O3(q(0), q(0), q(0));
static ConeSolid zcone(Q k, Q t0, Q t1) { return ConeSolid{Cone{O3, Z, k}, t0, t1}; }
static double coneVol(const ConeSolid& c) {
  double al = 0; for (int k = 0; k < 3; ++k) al += std::pow(c.cone.a[k].toDouble(), 2);
  double h0 = c.t0.toDouble() * std::sqrt(al), h1 = c.t1.toDouble() * std::sqrt(al);
  return PI * c.cone.k.toDouble() * (h1 * h1 * h1 - h0 * h0 * h0) / 3;
}
static double vol(const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); }
static bool meshOk(const MixedSolid& s, double tol = 2e-3) {
  if (s.faces.empty()) return true;
  double v = volume(s);
  return std::fabs(meshVolume(tessellate(s, 256)) - v) <= tol * std::max(1.0, std::fabs(v)) && meshGaps(tessellate(s, 24)) == 0;
}
static bool sameTopo(const MixedSolid& x, const MixedSolid& y) {
  MTopo a = analyze(x), b = analyze(y);
  return a.V == b.V && a.E == b.E && a.F == b.F && a.R == b.R && a.S == b.S && a.closedCurves == b.closedCurves && a.genus == b.genus;
}
static void show(const char* name, const MixedSolid& m) {
  MTopo t = analyze(m); size_t cf = 0;
  for (auto& f : m.faces) cf += f.cone >= 0;
  std::printf("  %-44s V=%zu E=%zu circles=%zu F=%zu (cone %zu) S=%zu closed=%d genus=%lld vol=%.10f\n", name, t.V, t.E, t.closedCurves, t.F, cf, t.S, t.closed, t.genus, vol(m));
}
struct Four { MixedSolid I, D, U, E; };  // A and B, A minus B, A or B, B minus A
static Four all4(const MixedSolid& A, const MixedSolid& B) { return {boolean(A, B, Op::Intersection), boolean(A, B, Op::Difference), boolean(A, B, Op::Union), boolean(B, A, Op::Difference)}; }
// the identities every pair of solids must satisfy, the display mesh, and putting the pieces together again
static void identities(const MixedSolid& A, const MixedSolid& B, const Four& r) {
  const double va = volume(A), vb = volume(B), vi = vol(r.I);
  CHECK(near(vi + vol(r.D), va, 1e-8)); CHECK(near(volume(r.U), va + vb - vi, 1e-8)); CHECK(near(vi + vol(r.E), vb, 1e-8));
  CHECK(analyze(r.I).closed && analyze(r.D).closed && analyze(r.U).closed && analyze(r.E).closed);
  CHECK(meshOk(r.I) && meshOk(r.D) && meshOk(r.U) && meshOk(r.E));
  if (!r.I.faces.empty() && !r.D.faces.empty()) { MixedSolid back = boolean(r.D, r.I, Op::Union); CHECK(sameTopo(back, boolean(A, A, Op::Union)) && near(volume(back), va, 1e-8)); }
  if (!r.I.faces.empty() && !r.E.faces.empty()) { MixedSolid back = boolean(r.E, r.I, Op::Union); CHECK(sameTopo(back, boolean(B, B, Op::Union)) && near(volume(back), vb, 1e-8)); }
}
// Volume of the part n.X <= d of the solid cone (apex 0, axis z, radius sqrt(k)*z, z0 <= z <= z1), by slices:
// an independent number (Simpson's rule over the areas of the cut discs).
static double coneHalfVol(double k, double z0, double z1, const double* n, double d) {
  auto area = [&](double z) {
    const double R = std::sqrt(k) * z, len = std::hypot(n[0], n[1]), rhs = d - n[2] * z;
    if (len < 1e-300) return rhs >= 0 ? PI * R * R : 0.0;
    const double del = rhs / len;  // the half plane reaches from the centre of the disc as far as del
    if (del >= R) return PI * R * R;
    if (del <= -R) return 0.0;
    return PI * R * R - (R * R * std::acos(del / R) - del * std::sqrt(R * R - del * del));
  };
  const int N = 200000; double s = area(z0) + area(z1);
  for (int i = 1; i < N; ++i) s += (i % 2 ? 4 : 2) * area(z0 + (z1 - z0) * i / N);
  return s * (z1 - z0) / (3 * N);
}
// A pyramid (r0 = 0) or a truncated pyramid over an n-gon: exactly planar faces, the two rings are one polygon in two sizes.
static Solid ngonFrustum(int n, double r0, double r1, const Q& z0, const Q& z1, double phase) {
  Solid s; std::vector<std::pair<Q, Q>> dirs;
  for (int i = 0; i < n; ++i) dirs.push_back({Q::fromDouble(std::cos(2 * PI * i / n + phase)), Q::fromDouble(std::sin(2 * PI * i / n + phase))});
  const Q R0 = Q::fromDouble(r0), R1 = Q::fromDouble(r1); std::vector<int> bot, top;
  if (r0 == 0) { bot.push_back(0); s.verts.push_back(V3(q(0), q(0), z0)); }
  else for (int i = 0; i < n; ++i) { bot.push_back((int)s.verts.size()); s.verts.push_back(V3(R0 * dirs[i].first, R0 * dirs[i].second, z0)); }
  for (int i = 0; i < n; ++i) { top.push_back((int)s.verts.size()); s.verts.push_back(V3(R1 * dirs[i].first, R1 * dirs[i].second, z1)); }
  for (int i = 0; i < n; ++i) {
    int j = (i + 1) % n;
    if (r0 == 0) addFace(s, {{bot[0], top[j], top[i]}}); else addFace(s, {{bot[i], bot[j], top[j], top[i]}});
  }
  addFace(s, {top});
  if (r0 != 0) addFace(s, {std::vector<int>(bot.rbegin(), bot.rend())});
  return s;
}

static void testConeKnown() {
  std::printf("[cones: known configurations]\n");
  ConeSolid c = zcone(q(1), q(0), q(2)), fr = zcone(q(1), q(1, 2), q(2));
  MixedSolid C = toMixed(c), F = toMixed(fr);
  {  // the primitives themselves
    MTopo t = analyze(C), tf = analyze(F);
    show("pointed cone", C); show("truncated cone", F);
    CHECK(t.manifold && t.F == 2 && t.V == 0 && t.closedCurves == 1 && t.genus == 0 && near(volume(C), coneVol(c)) && near(coneVol(c), PI * 8 / 3) && meshOk(C));
    CHECK(tf.manifold && tf.F == 3 && tf.closedCurves == 2 && near(volume(F), PI * (8 - 1.0 / 8) / 3) && meshOk(F));
    ConeSolid sc{Cone{V3(q(1), q(2), q(3)), V3(q(0), q(-3), q(0)), q(1, 3)}, q(1, 3), q(1)};  // any length of the axis vector; an opening with an irrational slope
    CHECK(near(volume(toMixed(sc)), PI / 3 * (27 - 1) / 3) && meshOk(toMixed(sc)));
  }
  {  // a slab across: circles
    Four r = all4(C, toMixed(box(-3, -3, 1, 3, 3, 4)));
    show("cone and slab z >= 1", r.I); show("cone minus slab", r.D);
    identities(C, toMixed(box(-3, -3, 1, 3, 3, 4)), r);
    CHECK(near(vol(r.I), PI * 7 / 3) && near(vol(r.D), PI / 3) && analyze(r.D).F == 2 && analyze(r.I).F == 3 && r.D.cones.size() == 1);
  }
  {  // a plane through the axis: two rulings that meet in the apex; a quarter: the same twice
    Four h = all4(C, toMixed(box(0, -3, -1, 3, 3, 3))), qd = all4(C, toMixed(box(0, 0, -1, 3, 3, 3)));
    show("half cone", h.I); show("quarter cone", qd.I);
    identities(C, toMixed(box(0, -3, -1, 3, 3, 3)), h); identities(C, toMixed(box(0, 0, -1, 3, 3, 3)), qd);
    MTopo t = analyze(h.I), tq = analyze(qd.I);
    CHECK(near(vol(h.I), PI * 4 / 3) && t.manifold && t.F == 3 && t.V == 3 && t.E == 4);
    CHECK(near(vol(qd.I), PI * 2 / 3) && tq.manifold && tq.F == 4 && tq.V == 4);
    size_t rays = 0; for (auto& f : h.I.faces) for (auto& l : f.loops) for (auto& e : l) rays += e.kind == EKind::Line && e.ray;
    CHECK(rays == 4);  // two rulings, each seen from the planar face and from the conical one
  }
  {  // a plane parallel to the axis: one branch of a hyperbola
    MixedSolid B = toMixed(box(1, -3, -1, 3, 3, 3)); Four r = all4(C, B);
    show("cone and x >= 1/2 ... (hyperbola)", r.I);
    identities(C, B, r);
    const double n[3] = {-1, 0, 0};
    CHECK(near(vol(r.I), coneHalfVol(1, 0, 2, n, -1), 1e-7));
    bool hyp = false; for (auto& k : r.I.conics) hyp = hyp || k.type == ConicType::Hyperbola;
    CHECK(hyp && analyze(r.I).manifold && analyze(r.I).F == 3);
  }
  {  // a plane parallel to a ruling: a parabola. The cone r = 4z/3 has the ruling (4, 0, 3); the box is turned so that its z axis is that ruling
    ConeSolid c2 = zcone(q(16, 9), q(0), q(3)); MixedSolid C2 = toMixed(c2);
    Mat R = rotation(1, q(1, 2));  // (0,0,1) -> (4/5, 0, 3/5), (1,0,0) -> (3/5, 0, -4/5)
    MixedSolid B = toMixed(transformed(box(-10, -10, -10, -1, 10, 10), R)); Four r = all4(C2, B);  // the half space (3x - 4z)/5 <= -1
    show("cone and a half space (parabola)", r.I);
    identities(C2, B, r);
    const double n[3] = {0.6, 0, -0.8};
    CHECK(near(vol(r.I), coneHalfVol(16.0 / 9, 0, 3, n, -1), 1e-7));
    bool par = false; for (auto& k : r.I.conics) par = par || k.type == ConicType::Parabola;
    CHECK(par && analyze(r.I).manifold);
    // the other side of the same plane, and a plane a little steeper and a little flatter (hyperbola, ellipse)
    for (Q t : {q(1, 2), q(11, 20), q(9, 20)}) {
      Mat R2 = rotation(1, t); MixedSolid B2 = toMixed(transformed(box(-1, -10, -10, 10, 10, 10), R2)); Four r2 = all4(C2, B2);
      const double c0 = ((q(1) - t * t) / (q(1) + t * t)).toDouble(), s0 = (q(2) * t / (q(1) + t * t)).toDouble(), n2[3] = {-c0, 0, s0};
      identities(C2, B2, r2);
      CHECK(near(vol(r2.I), coneHalfVol(16.0 / 9, 0, 3, n2, 1), 1e-7));
    }
  }
  {  // an oblique plane cuts the tip off: an ellipse; the tip is an oblique cone with volume area * height / 3
    Mat R = rotation(0, q(1, 8)); MixedSolid B = toMixed(transformed(box(-10, -10, -10, 10, 10, 1), R)); Four r = all4(C, B);
    show("tip cut off by an oblique plane (ellipse)", r.I);
    identities(C, B, r);
    const double c0 = 63.0 / 65, s0 = 16.0 / 65, n[3] = {0, -s0, c0};
    CHECK(near(vol(r.I), coneHalfVol(1, 0, 2, n, 1), 1e-7) && analyze(r.I).F == 2 && analyze(r.I).closedCurves == 1);
    const Conic* el = nullptr; for (auto& k : r.I.conics) if (k.type == ConicType::Ellipse) el = &k;
    CHECK(el && near(vol(r.I), PI * std::sqrt(el->semiMinor2.toDouble() * el->semiMajor2.toDouble()) / 3));  // distance of the plane from the apex: 1
  }
  {  // a block inside the cone, the cone inside a block, apart
    MixedSolid in = toMixed(makeBox(q(-1, 4), q(-1, 4), q(1), q(1, 4), q(1, 4), q(3, 2)));
    Four r = all4(C, in); identities(C, in, r);
    CHECK(near(vol(r.I), 0.125) && analyze(r.D).S == 2 && r.E.faces.empty() && sameTopo(r.U, C));
    MixedSolid big = toMixed(box(-3, -3, -1, 3, 3, 3)); Four r2 = all4(C, big); identities(C, big, r2);
    CHECK(sameTopo(r2.I, C) && r2.D.faces.empty() && analyze(r2.E).S == 2 && near(vol(r2.E), 144 - PI * 8 / 3));
    MixedSolid far = toMixed(box(5, 5, 5, 6, 6, 6)); Four r3 = all4(C, far);
    CHECK(r3.I.faces.empty() && analyze(r3.U).S == 2 && sameTopo(r3.D, C));
  }
  {  // a countersink: a plate minus a cone standing on its tip below the plate
    MixedSolid plate = toMixed(box(-3, -3, 0, 3, 3, 1)); ConeSolid tool{Cone{V3(q(0), q(0), q(-1, 2)), Z, q(1)}, q(0), q(3)};
    MixedSolid D = boolean(plate, tool, Op::Difference);
    show("countersunk plate", D); MTopo t = analyze(D);
    CHECK(t.manifold && t.genus == 1 && t.F == 7 && D.cones.size() == 1 && near(volume(D), 36 - PI * (27.0 / 8 - 1.0 / 8) / 3) && meshOk(D));
    bool inward = false; for (auto& f : D.faces) if (f.cone >= 0) inward = !f.outward;
    CHECK(inward);
  }
  {  // two solids on the same cone
    ConeSolid a = zcone(q(1), q(0), q(2)), b = zcone(q(1), q(1), q(3));
    MixedSolid I = boolean(a, b, Op::Intersection), D = boolean(a, b, Op::Difference), U = boolean(a, b, Op::Union), E = boolean(b, a, Op::Difference);
    show("cone 0..2 and cone 1..3 (same surface)", I);
    CHECK(sameTopo(I, toMixed(zcone(q(1), q(1), q(2)))) && near(volume(I), PI * 7 / 3) && sameTopo(D, toMixed(zcone(q(1), q(0), q(1)))) && near(volume(D), PI / 3));
    CHECK(sameTopo(U, toMixed(zcone(q(1), q(0), q(3)))) && near(volume(U), PI * 9) && U.cones.size() == 1 && sameTopo(E, toMixed(zcone(q(1), q(2), q(3)))) && near(volume(E), PI * 19 / 3));
    CHECK(meshOk(I) && meshOk(D) && meshOk(U) && meshOk(E));
    MixedSolid S = boolean(a, a, Op::Intersection), N = boolean(a, a, Op::Difference);
    CHECK(sameTopo(S, toMixed(a)) && N.faces.empty() && sameTopo(boolean(a, a, Op::Union), toMixed(a)));
    // the same cone written with another axis vector
    ConeSolid a2{Cone{O3, Z * q(3), q(1)}, q(0), q(2, 3)};
    CHECK(sameTopo(boolean(a, a2, Op::Intersection), toMixed(a)) && boolean(a, a2, Op::Difference).faces.empty());
  }
}

static void testConeDegenerate() {
  std::printf("[cones: degenerate contacts]\n");
  ConeSolid c = zcone(q(1), q(0), q(2)); MixedSolid C = toMixed(c);
  auto pair = [&](const char* name, const MixedSolid& A, const MixedSolid& B) { Four r = all4(A, B); show(name, r.U); identities(A, B, r); return r; };
  {  // the apex on a face, on an edge, in a corner of a block - from outside (the tip touches) and from inside
    Four r = pair("tip standing on a block", C, toMixed(box(-1, -1, -1, 1, 1, 0)));
    CHECK(r.I.faces.empty() && analyze(r.U).S == 2 && near(volume(r.U), 4 + PI * 8 / 3) && sameTopo(r.D, C));
    Four r1 = pair("tip on an edge of a block", C, toMixed(box(0, -1, -1, 1, 1, 0)));
    CHECK(r1.I.faces.empty() && near(volume(r1.U), 2 + PI * 8 / 3));
    Four r2 = pair("tip in a corner of a block", C, toMixed(box(0, 0, -1, 1, 1, 0)));
    CHECK(r2.I.faces.empty() && near(volume(r2.U), 1 + PI * 8 / 3));
    Four r3 = pair("block whose floor passes through the apex", C, toMixed(box(-1, -1, 0, 1, 1, 1)));
    CHECK(near(vol(r3.I), PI / 3) && analyze(r3.I).F == 2 && near(vol(r3.E), 4 - PI / 3));
    Four r4 = pair("block with an edge through the apex", C, toMixed(box(0, -1, 0, 1, 1, 1)));
    CHECK(near(vol(r4.I), PI / 6));
    Four r5 = pair("block with a corner in the apex", C, toMixed(box(0, 0, 0, 1, 1, 1)));
    CHECK(near(vol(r5.I), PI / 12));
    Four r6 = pair("apex inside a block", C, toMixed(box(-1, -1, -1, 1, 1, 1)));
    CHECK(near(vol(r6.I), PI / 3) && near(vol(r6.E), 8 - PI / 3));
  }
  {  // the base flush with a face of a block: on the same side, and on opposite sides
    Four r = pair("base flush with the top of a block", C, toMixed(box(-3, -3, 1, 3, 3, 2)));
    CHECK(near(vol(r.I), PI * 7 / 3) && near(vol(r.D), PI / 3) && analyze(r.I).F == 3);
    Four r2 = pair("block standing on the base", C, toMixed(box(-1, -1, 2, 1, 1, 3)));
    CHECK(r2.I.faces.empty() && analyze(r2.U).S == 1 && near(volume(r2.U), 4 + PI * 8 / 3));
    Four r3 = pair("wide block standing on the base", C, toMixed(box(-3, -3, 2, 3, 3, 3)));
    CHECK(r3.I.faces.empty() && analyze(r3.U).S == 1 && near(volume(r3.U), 36 + PI * 8 / 3));
  }
  {  // corners and edges of a block exactly on the cone: (1, 0, 1) is on it, so is the edge point (0, 1, 1); edges tangent to it
    Four r = pair("corner of a block on the cone, from outside", C, toMixed(box(1, 0, 0, 2, 1, 1)));
    CHECK(r.I.faces.empty());
    Four r2 = pair("corner of a block on the cone, from inside", C, toMixed(makeBox(q(0), q(0), q(1), q(1), q(1, 2), q(3, 2))));
    CHECK(vol(r2.I) > 0.1);
    Four r3 = pair("edge of a block touching the cone", C, toMixed(box(1, -1, 0, 2, 1, 1)));  // the edge x = 1, z = 1 touches the circle of height 1
    CHECK(r3.I.faces.empty() && near(volume(r3.U), 2 + PI * 8 / 3));
    Four r4 = pair("edge of a block touching the cone from inside", C, toMixed(box(-1, -1, 1, 1, 1, 3)));  // four bottom edges touch that circle
    CHECK(near(vol(r4.I) + vol(r4.D), PI * 8 / 3));
  }
  {  // a face that touches the cone along a ruling; an edge that runs along a ruling (cone r = 4z/3, block turned into the ruling (4, 0, 3))
    ConeSolid c2 = zcone(q(16, 9), q(0), q(3)); MixedSolid C2 = toMixed(c2); Mat R = rotation(1, q(1, 2));
    Four r = pair("block touching the cone along a ruling", C2, toMixed(transformed(box(0, -2, -1, 1, 2, 6), R)));  // its face x' = 0 is the tangent plane
    CHECK(r.I.faces.empty() && near(volume(r.U), coneVol(c2) + 28) && sameTopo(r.D, C2));
    Four r2 = pair("block cutting in from that tangent plane", C2, toMixed(transformed(box(-1, -10, -10, 0, 10, 10), R)));
    const double n[3] = {0.6, 0, -0.8};
    CHECK(near(vol(r2.I), coneHalfVol(16.0 / 9, 0, 3, n, 0) - coneHalfVol(16.0 / 9, 0, 3, n, -1), 1e-7));
    Four r3 = pair("block with an edge along a ruling", C2, toMixed(transformed(box(-1, 0, -10, 0, 10, 10), R)));  // the edge x' = 0, y' = 0
    CHECK(near(vol(r3.I), vol(r2.I) / 2, 1e-7));
    Four r4 = pair("block with an edge along a ruling, outside", C2, toMixed(transformed(box(0, 0, -1, 1, 2, 6), R)));
    CHECK(r4.I.faces.empty());
    Four r5 = pair("a ruling through the inside of a face... (plane y = 0)", C2, toMixed(transformed(box(-1, 0, 1, 1, 2, 2), R)));
    CHECK(vol(r5.I) > 0);
  }
  {  // results with rulings, hyperbolas and the apex as a vertex, fed back in
    MixedSolid h = boolean(C, toMixed(box(0, -3, -1, 3, 3, 3)), Op::Intersection);  // half cone
    Four r = pair("half cone and a slab", h, toMixed(box(-3, -3, 1, 3, 3, 4)));
    CHECK(near(vol(r.I), PI * 7 / 6) && near(vol(r.D), PI / 6));
    Four r2 = pair("half cone and a block across the cut", h, toMixed(makeBox(q(-1), q(-1, 2), q(1, 2), q(1), q(1, 2), q(3, 2))));
    CHECK(vol(r2.I) > 0.3);
    MixedSolid hy = boolean(C, toMixed(box(1, -3, -1, 3, 3, 3)), Op::Difference);  // cone with a hyperbolic flat
    Four r3 = pair("cone with a flat and a second flat", hy, toMixed(box(-3, 1, -1, 3, 3, 3)));
    const double n1[3] = {1, 0, 0};
    CHECK(near(vol(r3.D) + vol(r3.I), coneHalfVol(1, 0, 2, n1, 1), 1e-7));
    Four r4 = pair("cone with a flat and the half space through the axis", hy, toMixed(box(-3, 0, -1, 3, 3, 3)));
    CHECK(near(vol(r4.I), coneHalfVol(1, 0, 2, n1, 1) / 2, 1e-7));
    // cutting in two steps and in one: the same solid
    MixedSolid two = boolean(boolean(C, toMixed(box(1, -3, -1, 3, 3, 3)), Op::Difference), toMixed(box(-3, 1, -1, 3, 3, 3)), Op::Difference);
    MixedSolid one = boolean(C, boolean(toMixed(box(1, -3, -1, 3, 3, 3)), toMixed(box(-3, 1, -1, 3, 3, 3)), Op::Union), Op::Difference);
    CHECK(sameTopo(two, one) && near(volume(two), volume(one)) && meshOk(two));
  }
}

static void testConeRandom() {
  std::printf("[cones: random configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(CONE_SEED);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-4, 4), ki(0, 5), t0i(0, 2), t1i(0, 2), sz(1, 4);
  const Q ks[6] = {q(1, 4), q(1), q(16, 9), q(1, 3), q(2), q(9, 16)}, t0s[3] = {q(0), q(0), q(1, 2)}, t1s[3] = {q(2), q(5, 2), q(3)};
  int done = 0, cut = 0; double worst = 0;
  auto t0c = std::chrono::steady_clock::now();
  for (int it = 0; done < CONE_N && it < 40 * CONE_N; ++it) {
    Mat M = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Q k = ks[ki(rng)], t0 = t0s[t0i(rng)], t1 = t1s[t1i(rng)], sc = q(it % 3 == 0 ? -3 : 1, it % 2 ? 2 : 1);
    Mat T = M * translation(q(pc(rng), 2), q(pc(rng), 2), q(pc(rng), 2)); V3 v, a;
    for (int r = 0; r < 3; ++r) { v[r] = T[r][3]; a[r] = T[r][2] * (sc.sign() < 0 ? Q(0) - sc : sc); }
    const Q as = sc.sign() < 0 ? Q(0) - sc : sc;
    ConeSolid cs{Cone{v, a, k}, t0 / as, t1 / as};
    // a block in another rotated frame, placed near the axis of the cone so that it is cut most of the time
    Mat MB = M * rotation(it % 3, q(num(rng), den(rng))) * rotation((it + 1) % 3, q(num(rng), den(rng)));
    Q bx = q(pc(rng), 2), by = q(pc(rng), 2), bz = q(pc(rng) + 3, 2);
    Solid A = transformed(makeBox(bx - q(sz(rng), 2), by - q(sz(rng), 2), bz - q(sz(rng), 2), bx + q(sz(rng), 2), by + q(sz(rng), 2), bz + q(sz(rng), 2)), MB);
    MixedSolid MA = toMixed(A), MC = toMixed(cs);
    Four r = all4(MA, MC);
    ++done; cut += !r.I.faces.empty() && !r.D.faces.empty();
    identities(MA, MC, r);
    CHECK(near(volume(MC), coneVol(cs), 1e-8));
    const int NG = 32; const double sk = std::sqrt(k.toDouble()), a0 = t0.toDouble() * sk, a1 = t1.toDouble() * sk, in = 1 - 1e-9, out = (1 + 1e-9) / std::cos(PI / NG);
    Solid Pin = transformed(ngonFrustum(NG, a0 * in, a1 * in, t0, t1, 0.217), T), Pout = transformed(ngonFrustum(NG, a0 * out, a1 * out, t0, t1, 0.217), T);
    const double vd = vol(r.D), vlo = volume(boolean(A, Pout, Op::Difference)).toDouble(), vhi = volume(boolean(A, Pin, Op::Difference)).toDouble();
    CHECK(vd >= vlo - 1e-9 && vd <= vhi + 1e-9);
    worst = std::max(worst, vhi - vlo);
    // a second cut of the result by another block, in two steps and in one
    Solid A2 = transformed(makeBox(bx - q(1), by - q(3), bz - q(3), bx + q(1, 2), by + q(3), bz + q(3)), MB * rotation(2, q(1, 3)));
    MixedSolid two = boolean(boolean(MC, MA, Op::Difference), toMixed(A2), Op::Difference), one = boolean(MC, boolean(A, A2, Op::Union), Op::Difference);
    CHECK(analyze(two).closed && sameTopo(two, one) && near(vol(two), vol(one), 1e-8) && meshOk(two));
  }
  CHECK(done == CONE_N);
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0c).count();
  std::printf("  %d configurations (%d with the block cutting the cone), widest volume bracket %.4f  (%.0f ms)\n", done, cut, worst, ms);
}

// ---- cones against cylinders, balls and other cones
static Solid latLong(int nLat, int nLon, double radius) {  // exactly planar faces, vertices just inside the sphere of that radius
  Solid s; const double shrink = 1 - 1e-12;
  std::vector<std::pair<Q, Q>> dirs;
  for (int i = 0; i < nLon; ++i) dirs.push_back({Q::fromDouble(std::cos(2 * PI * i / nLon + 0.31)), Q::fromDouble(std::sin(2 * PI * i / nLon + 0.31))});
  std::vector<std::vector<int>> ring(nLat + 1);
  s.verts.push_back(V3(q(0), q(0), Q::fromDouble(radius * shrink))); ring[0] = {0};
  for (int k = 1; k < nLat; ++k) {
    Q rho = Q::fromDouble(radius * shrink * std::sin(PI * k / nLat)), z = Q::fromDouble(radius * shrink * std::cos(PI * k / nLat));
    for (int i = 0; i < nLon; ++i) { ring[k].push_back((int)s.verts.size()); s.verts.push_back(V3(rho * dirs[i].first, rho * dirs[i].second, z)); }
  }
  ring[nLat] = {(int)s.verts.size()}; s.verts.push_back(V3(q(0), q(0), Q::fromDouble(-radius * shrink)));
  for (int i = 0; i < nLon; ++i) {
    int i1 = (i + 1) % nLon;
    addFace(s, {{ring[0][0], ring[1][i], ring[1][i1]}});
    for (int k = 1; k + 1 < nLat; ++k) addFace(s, {{ring[k][i], ring[k + 1][i], ring[k + 1][i1], ring[k][i1]}});
    addFace(s, {{ring[nLat][0], ring[nLat - 1][i1], ring[nLat - 1][i]}});
  }
  return s;
}
// A tool (cone, cylinder or ball) with a polyhedron inside it and one around it, all in the same place.
struct Tool { MixedSolid m; Solid in, out; };
static Mat frameOf(const V3& o, const V3& axis) {  // a rigid motion taking the origin to o and the z axis to the direction of `axis` (one of the coordinate directions, or any direction reachable by rational rotations given as a matrix elsewhere)
  Mat T = identity();
  if (axis[0].sign() != 0 && axis[1].sign() == 0 && axis[2].sign() == 0) T = rotation(1, axis[0].sign() > 0 ? q(1) : q(-1));
  else if (axis[1].sign() != 0 && axis[0].sign() == 0 && axis[2].sign() == 0) T = rotation(0, axis[1].sign() > 0 ? q(-1) : q(1));
  else if (axis[2].sign() < 0 && axis[0].sign() == 0 && axis[1].sign() == 0) T = rotation(0, q(1)) * rotation(0, q(1));
  return translation(o[0], o[1], o[2]) * T;
}
static Tool coneTool(const Mat& T, Q k, Q t0, Q t1, int NG = 32, double phase = 0.217) {
  V3 v, a; for (int r = 0; r < 3; ++r) { v[r] = T[r][3]; a[r] = T[r][2]; }
  const double sk = std::sqrt(k.toDouble()), a0 = t0.toDouble() * sk, a1 = t1.toDouble() * sk, in = 1 - 1e-9, out = (1 + 1e-9) / std::cos(PI / NG);
  return Tool{toMixed(ConeSolid{Cone{v, a, k}, t0, t1}), transformed(ngonFrustum(NG, a0 * in, a1 * in, t0, t1, phase), T), transformed(ngonFrustum(NG, a0 * out, a1 * out, t0, t1, phase), T)};
}
static Tool cylTool(const Mat& T, Q r2, Q h0, Q h1, int NG = 32, double phase = 0.123) {
  V3 c, a; for (int r = 0; r < 3; ++r) { c[r] = T[r][3]; a[r] = T[r][2]; }
  const double rad = std::sqrt(r2.toDouble());
  return Tool{toMixed(CylinderSolid{Cylinder{c, a, r2}, h0, h1}), transformed(makeNgonPrism(NG, rad, h0, h1, phase), T), transformed(makeNgonPrism(NG, rad / std::cos(PI / NG), h0, h1, phase), T)};
}
static Tool ballTool(const V3& c, Q r2) {
  const double rad = std::sqrt(r2.toDouble()); Solid in = latLong(12, 16, rad); double dmin = 1e300;
  for (const auto& f : in.faces) { double n2 = 0; for (int k = 0; k < 3; ++k) n2 += std::pow(f.pl.n[k].toDouble(), 2); dmin = std::min(dmin, f.pl.d.toDouble() / std::sqrt(n2)); }
  Mat T = translation(c[0], c[1], c[2]);
  return Tool{toMixed(BallSolid{Sphere{c, r2}}), transformed(in, T), transformed(latLong(12, 16, rad * rad / dmin * (1 + 1e-9)), T)};
}
// all four operations with the identities, and the common part between the common parts of the polyhedra
static Four toolPair(const char* name, const Tool& A, const Tool& B, double expectI = -1) {
  Four r = all4(A.m, B.m); show(name, r.U); identities(A.m, B.m, r);
  const double vi = vol(r.I), lo = volume(boolean(A.in, B.in, Op::Intersection)).toDouble(), hi = volume(boolean(A.out, B.out, Op::Intersection)).toDouble();
  CHECK(vi >= lo - 1e-9 && vi <= hi + 1e-9);
  if (expectI >= 0) CHECK(near(vi, expectI, 1e-7));
  return r;
}

static void testConePairsKnown() {
  std::printf("[cones against cylinders, balls and cones: known configurations]\n");
  const Mat I0 = identity();
  Tool C = coneTool(I0, q(1), q(0), q(3));
  {  // a countersunk hole: the cone and the hole meet in a circle. Its plane is rational here (auxiliary plane) ...
    MixedSolid plate = toMixed(box(-2, -2, 0, 2, 2, 1)); CylinderSolid hole{Cylinder{O3, Z, q(1, 4)}, q(-1), q(2)};
    for (Q z0 : {q(-1, 2), q(0), q(1, 4)}) {  // the circle lies in the bottom face of the plate, in the middle, higher up
      ConeSolid sink{Cone{V3(q(0), q(0), z0), Z, q(1)}, q(0), q(3)};
      MixedSolid a = boolean(boolean(plate, hole, Op::Difference), sink, Op::Difference), b = boolean(boolean(plate, sink, Op::Difference), hole, Op::Difference), c = boolean(plate, boolean(hole, sink, Op::Union), Op::Difference);
      const double zc = z0.toDouble() + 0.5, top = 1 - z0.toDouble(), expect = 16 - PI / 4 * std::max(0.0, zc) - PI * (top * top * top - std::pow(std::max(0.5, -z0.toDouble()), 3)) / 3;
      if (z0 == q(0)) show("countersunk hole", a);
      CHECK(analyze(a).manifold && analyze(a).genus == 1 && near(volume(a), expect) && sameTopo(a, b) && sameTopo(a, c) && near(volume(b), expect) && near(volume(c), expect) && meshOk(a));
      MixedSolid back = boolean(boolean(a, boolean(plate, hole, Op::Intersection), Op::Union), boolean(plate, sink, Op::Intersection), Op::Union);
      CHECK(sameTopo(back, boolean(plate, plate, Op::Union)) && back.cones.empty() && back.cyls.empty() && near(volume(back), 16));
    }
  }
  {  // ... and not rational here (radius^2 = 1/2): the same curve, as a curve between the two surfaces
    const double r = std::sqrt(0.5);
    Four f = toolPair("cone and a hole on its axis, r^2 = 1/2", C, cylTool(I0, q(1, 2), q(-1), q(4)), PI * r * r * r / 3 + PI * 0.5 * (3 - r));
    CHECK(analyze(f.I).F == 3 && analyze(f.D).F == 3);
  }
  toolPair("cone and a cylinder across its axis", C, cylTool(frameOf(V3(q(0), q(0), q(2)), X), q(1, 4), q(-4), q(4)));
  toolPair("cone and a cylinder across, beside the axis", C, cylTool(frameOf(V3(q(0), q(1, 3), q(2)), X), q(1, 4), q(-4), q(4)));
  toolPair("cone and a parallel cylinder beside the axis", C, cylTool(translation(q(1), q(1, 3), q(0)), q(1, 4), q(-1), q(4)));
  toolPair("cone and a ball on its axis", C, ballTool(O3, q(2)), 2 * PI / 3 * 2 * std::sqrt(2.0) * (1 - std::sqrt(0.5)));
  toolPair("cone and a ball beside the axis", C, ballTool(V3(q(1), q(0), q(2)), q(1)));
  { Four f = toolPair("ball inside the cone", C, ballTool(V3(q(0), q(0), q(2)), q(1, 4)), PI / 6); CHECK(analyze(f.D).S == 2 && f.E.faces.empty()); }
  toolPair("two cones that cross", C, coneTool(frameOf(V3(q(-3), q(0), q(2)), X), q(1, 4), q(0), q(6)));
  toolPair("two cones facing each other on one axis", C, coneTool(frameOf(V3(q(0), q(0), q(4)), Z * q(-1)), q(1), q(0), q(4)), 5 * PI);
  toolPair("two cones side by side", C, coneTool(translation(q(1), q(0), q(0)), q(1), q(0), q(3)));  // the same opening: all common points lie in one plane (a hyperbola)
  {  // the same cone moved along its axis: no common point; the two halves of one double cone: only the apex
    Tool up = coneTool(translation(q(0), q(0), q(1)), q(1), q(0), q(2));
    Four f = all4(C.m, up.m); identities(C.m, up.m, f);
    CHECK(sameTopo(f.I, up.m) && near(vol(f.I), volume(up.m)) && f.E.faces.empty());
    Tool down = coneTool(frameOf(O3, Z * q(-1)), q(1), q(0), q(2));
    Four g = all4(C.m, down.m); identities(C.m, down.m, g);
    show("the two halves of a double cone", g.U);
    CHECK(g.I.faces.empty() && near(volume(g.U), 9 * PI + 8 * PI / 3) && g.U.cones.size() == 2);
  }
  {  // a ball sitting in the cone: they touch along a circle (a double plane in their pencil)
    Tool B = ballTool(V3(q(0), q(0), q(2)), q(2));
    Four f = toolPair("ball sitting in the cone", C, B);
    const double R = std::sqrt(2.0), cap = PI * (R - 1) * (R - 1) * (3 * R - (R - 1)) / 3;  // the part of the ball below the circle z = 1
    CHECK(near(vol(f.I), 4 * PI / 3 * R * R * R - cap, 1e-7) && near(vol(f.D), 9 * PI - 4 * PI / 3 * R * R * R + cap, 1e-7));
    MixedSolid low = boolean(f.D, toMixed(box(-3, -3, 1, 3, 3, 4)), Op::Difference);  // ... cut by a block whose face is the plane of that circle
    CHECK(analyze(low).closed && near(volume(low), PI / 3 - cap) && meshOk(low));
  }
  {  // three surfaces through one point: a cone, a hole along its axis line and a ball; a cone and two crossing holes
    MixedSolid R = boolean(boolean(C.m, toMixed(BallSolid{Sphere{V3(q(1, 2), q(0), q(2)), q(1)}}), Op::Difference), CylinderSolid{Cylinder{V3(q(1, 4), q(1, 4), q(0)), Z, q(1, 4)}, q(-1), q(4)}, Op::Difference);
    MixedSolid R2 = boolean(boolean(C.m, CylinderSolid{Cylinder{V3(q(1, 4), q(1, 4), q(0)), Z, q(1, 4)}, q(-1), q(4)}, Op::Difference), toMixed(BallSolid{Sphere{V3(q(1, 2), q(0), q(2)), q(1)}}), Op::Difference);
    show("cone minus a ball minus a hole", R);
    CHECK(analyze(R).closed && sameTopo(R, R2) && near(volume(R), volume(R2), 1e-8) && meshOk(R));
  }
}

static void testConePairsSpecial() {
  std::printf("[cones against cylinders, balls and cones: special positions]\n");
  const Mat I0 = identity();
  Tool C = coneTool(I0, q(1), q(0), q(3));
  // the apex of a cone on another surface: the curve passes through the apex, which becomes a vertex
  toolPair("cylinder through the apex (cone axis on it)", C, cylTool(translation(q(1, 2), q(0), q(0)), q(1, 4), q(-1), q(4)), 3 * PI / 4 - 4.0 / 9);
  { Four f = toolPair("ball touching the apex from below", C, ballTool(V3(q(0), q(0), q(-1)), q(1)), 0); CHECK(f.I.faces.empty() && analyze(f.U).S == 2); }
  toolPair("ball through the apex", C, ballTool(V3(q(0), q(0), q(1)), q(1)), PI);
  toolPair("ball through the apex, beside the axis", C, ballTool(V3(q(1, 2), q(0), q(1)), q(5, 4)));
  { Four f = toolPair("apex of a second cone on the first, outside", C, coneTool(frameOf(V3(q(1), q(0), q(1)), X), q(1, 4), q(0), q(3)), 0); CHECK(f.I.faces.empty()); }
  toolPair("apex of a second cone on the first, pointing in", C, coneTool(frameOf(V3(q(2), q(0), q(2)), X * q(-1)), q(1, 4), q(0), q(3)));
  {  // the apex of each on the other; the apex on the other half of the double cone (a special position of the algebra only)
    MixedSolid c2 = toMixed(ConeSolid{Cone{V3(q(1), q(0), q(1)), V3(q(-1), q(0), q(1)), q(1)}, q(0), q(3, 2)});
    Four f = all4(C.m, c2); identities(C.m, c2, f); show("each apex on the other cone", f.U);
    MixedSolid c3 = toMixed(ConeSolid{Cone{V3(q(1), q(0), q(-1)), V3(q(0), q(1), q(3)), q(1, 4)}, q(0), q(2)});
    Four g = all4(C.m, c3); identities(C.m, c3, g); show("apex on the other half of the double cone", g.U);
    CHECK(vol(g.I) > 1);
  }
  // a cylinder parallel to a ruling of the cone: one point on each of its rulings, the curve runs to infinity
  {
    Tool C2 = coneTool(I0, q(16, 9), q(0), q(3));  // its ruling (4, 0, 3) is the z axis turned by rotation(1, 1/2)
    toolPair("cylinder parallel to a ruling", C2, cylTool(translation(q(1), q(0), q(2)) * rotation(1, q(1, 2)), q(1, 4), q(-3), q(3)));
    toolPair("cylinder parallel to a ruling, through the axis", C2, cylTool(translation(q(0), q(0), q(2)) * rotation(1, q(1, 2)), q(1, 4), q(-3), q(3)));
  }
  // two cones on one axis with the same opening: opening the same way they never meet (a funnel wall); facing each
  // other they share the circle half-way between the apexes
  toolPair("funnel: cones on one axis, same opening", C, coneTool(translation(q(0), q(0), q(1, 2)), q(1), q(0), q(3)), PI * 2.5 * 2.5 * 2.5 / 3);
  toolPair("cones facing each other on one axis", C, coneTool(translation(q(0), q(0), q(4)) * rotation(1, q(1)) * rotation(1, q(1)), q(1), q(0), q(3)), 14 * PI / 3);
  { Four f = toolPair("cones facing each other, apart", C, coneTool(translation(q(0), q(0), q(10)) * rotation(1, q(1)) * rotation(1, q(1)), q(1), q(0), q(3)), 0); CHECK(f.I.faces.empty()); }
  toolPair("ball through the apex, touching the cone along a ruling there", C, ballTool(V3(q(1), q(0), q(1)), q(2)));  // the curve has a cusp in the apex
  // straight lines shared by two surfaces: on both they are rulings, between the vertices where planes and other curves meet them
  {
    Four f = toolPair("two cones with one apex that cross (two common rulings)", C, coneTool(rotation(1, q(1, 4)), q(1, 4), q(0), q(2)));
    size_t rays = 0; for (auto& fc : f.I.faces) for (auto& l : fc.loops) for (auto& e : l) rays += e.kind == EKind::Line && e.ray;
    CHECK(rays == 4 && analyze(f.I).manifold);  // two rulings, each seen from both conical faces
    Four g = toolPair("two cones with one apex, one inside the other", C, coneTool(rotation(1, q(1, 8)), q(1, 9), q(0), q(2)));
    CHECK(g.E.faces.empty() && near(vol(g.I), volume(coneTool(rotation(1, q(1, 8)), q(1, 9), q(0), q(2)).m)));
    Four h = toolPair("two cones with one apex, apart", C, coneTool(frameOf(O3, X), q(1, 4), q(0), q(2)), 0);
    CHECK(h.I.faces.empty() && analyze(h.U).S == 2);
    Four t = toolPair("cone inside a cone, touching along a ruling", C, coneTool(translation(q(1), q(0), q(1)), q(1), q(0), q(2)));  // the same opening, its apex on the first
    CHECK(t.E.faces.empty() && near(vol(t.I), PI * 8 / 3));
    // a block cut by two cones with one apex, in either order
    MixedSolid B = toMixed(box(-2, -2, 1, 2, 2, 3)), c2 = coneTool(rotation(1, q(1, 4)), q(1, 4), q(0), q(4)).m;
    MixedSolid R1 = boolean(boolean(B, C.m, Op::Difference), c2, Op::Difference), R2 = boolean(boolean(B, c2, Op::Difference), C.m, Op::Difference), R3 = boolean(B, boolean(C.m, c2, Op::Union), Op::Difference);
    show("block minus two cones with one apex", R1);
    CHECK(analyze(R1).closed && sameTopo(R1, R2) && sameTopo(R1, R3) && near(vol(R1), vol(R2), 1e-8) && near(vol(R1), vol(R3), 1e-8) && meshOk(R1));
  }
  {
    Tool C2 = coneTool(I0, q(16, 9), q(0), q(3)); const Mat R = rotation(1, q(1, 2));  // the ruling (4, 0, 3) again
    toolPair("cylinder with a ruling along a ruling of the cone, crossing", C2, cylTool(translation(q(0), q(1, 2), q(0)) * R, q(1, 4), q(-1, 2), q(3)));
    toolPair("cylinder touching the cone along a ruling, outside", C2, cylTool(translation(q(3, 10), q(0), q(-4, 10)) * R, q(1, 4), q(-1, 2), q(3)), 0);
    toolPair("cylinder touching the cone along a ruling, inside", C2, cylTool(translation(q(-3, 10), q(0), q(4, 10)) * R, q(1, 4), q(-1, 2), q(3)));
  }
}

static void testConePairsRandom() {
  std::printf("[cones against cylinders, balls and cones: random configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(CONEPAIR_SEED);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-3, 3), ki(0, 4), kind(0, 5);
  const Q ks[5] = {q(1, 4), q(1), q(16, 9), q(1, 3), q(9, 16)}, r2s[4] = {q(1, 4), q(9, 16), q(1), q(25, 16)};
  int done = 0, crossing = 0, withQuartic = 0; double worst = 0;
  auto t0c = std::chrono::steady_clock::now();
  for (int it = 0; done < CONEPAIR_N && it < 40 * CONEPAIR_N; ++it) {
    Mat M = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    if (it % 2) M = identity();  // every other one on the half-integer grid: special positions come up there
    Tool T1 = coneTool(M * translation(q(pc(rng), 2), q(pc(rng), 2), q(-1)), ks[ki(rng)], it % 3 == 0 ? q(1, 2) : q(0), q(3));
    const int kd = kind(rng); const Mat turn[3] = {rotation(1, q(1)), rotation(0, q(1)), identity()};
    const Mat T = M * translation(q(pc(rng), 2), q(pc(rng), 2), q(pc(rng) + 2, 2)) * turn[rng() % 3] * (kd % 2 ? rotation(0, q(num(rng), 8)) : identity());
    Tool T2 = kd <= 1 ? coneTool(T, ks[ki(rng)], q(0), q(3), 32, 0.4) : kd <= 3 ? cylTool(T, r2s[rng() % 4], q(-3), q(3)) : ballTool(V3(T[0][3], T[1][3], T[2][3]), r2s[rng() % 4]);
    Four r;
    try { r = all4(T1.m, T2.m); }
    catch (const BoolError& e) { CHECK(e.stage == "unsupported"); continue; }  // (shared straight lines and the like: counted by the fuzzer)
    ++done; crossing += !r.I.faces.empty() && !r.D.faces.empty() && !r.E.faces.empty(); withQuartic += !r.U.quartics.empty();
    identities(T1.m, T2.m, r);
    const double vi = vol(r.I), lo = volume(boolean(T1.in, T2.in, Op::Intersection)).toDouble(), hi = volume(boolean(T1.out, T2.out, Op::Intersection)).toDouble();
    CHECK(vi >= lo - 1e-9 && vi <= hi + 1e-9);
    worst = std::max(worst, hi - lo);
    // a block cut by both, in either order and at once
    Solid A = transformed(box(-2, -2, 0, 2, 2, 2), M); MixedSolid MA = toMixed(A);
    MixedSolid R1 = boolean(boolean(MA, T1.m, Op::Difference), T2.m, Op::Difference), R2 = boolean(boolean(MA, T2.m, Op::Difference), T1.m, Op::Difference), R3 = boolean(MA, r.U, Op::Difference);
    CHECK(analyze(R1).closed && sameTopo(R1, R2) && sameTopo(R1, R3) && near(vol(R1), vol(R2), 1e-8) && near(vol(R1), vol(R3), 1e-8) && meshOk(R1));
    const double vlo = volume(boolean(boolean(A, T1.out, Op::Difference), T2.out, Op::Difference)).toDouble(), vhi = volume(boolean(boolean(A, T1.in, Op::Difference), T2.in, Op::Difference)).toDouble();
    CHECK(vol(R1) >= vlo - 1e-9 && vol(R1) <= vhi + 1e-9);
    MixedSolid back = boolean(R1, boolean(MA, r.U, Op::Intersection), Op::Union);
    CHECK(sameTopo(back, boolean(MA, MA, Op::Union)) && back.cones.empty() && back.cyls.empty() && back.sphs.empty() && near(volume(back), 32, 1e-8));
  }
  CHECK(done == CONEPAIR_N);
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0c).count();
  std::printf("  %d configurations (%d with the two tools cutting each other, %d with a curve of degree four), widest volume bracket %.4f  (%.0f ms)\n", done, crossing, withQuartic, worst, ms);
}

int main() {
  try { testConeKnown(); testConeDegenerate(); testConeRandom(); testConePairsKnown(); testConePairsSpecial(); testConePairsRandom(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\ngeneric engine: needed for %llu of %llu Booleans, solved %llu of them (%.0f s)\n", g_engine.fallbacks, g_engine.calls, g_engine.solved, g_engine.fallbackMs / 1000);
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
