// tests.cpp — verification suite for the exact planar B-rep Boolean kernel.
#include "geonel/exact/brep.hpp"
#include <chrono>
#include <cstdio>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)

static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static Solid box(long long x0, long long y0, long long z0, long long x1, long long y1, long long z1) {
  return makeBox(q(x0), q(y0), q(z0), q(x1), q(y1), q(z1));
}
static void show(const char* name, const Solid& s) {
  Topo t = analyze(s);
  std::printf("  %-28s V=%zu E=%zu F=%zu R=%zu S=%zu closed=%d manifold=%d genus=%lld vol=%s\n", name, t.V, t.E, t.F, t.R, t.S,
              t.closed, t.manifold, t.genus, volume(s).str().c_str());
}

// exact invariants that must hold for any pair of solids
static void invariants(const Solid& A, const Solid& B, std::mt19937& rng, int samples) {
  Solid U = boolean(A, B, Op::Union), I = boolean(A, B, Op::Intersection), D = boolean(A, B, Op::Difference),
        D2 = boolean(B, A, Op::Difference);
  Q va = volume(A), vb = volume(B);
  CHECK(volume(U) + volume(I) == va + vb);
  CHECK(volume(D) == va - volume(I));
  CHECK(volume(D2) == vb - volume(I));
  for (const Solid* s : {&U, &I, &D, &D2}) CHECK(analyze(*s).closed);
  // recomposition: (A-B) u (A n B) == A, compared exactly by volume and by re-subtraction
  Solid back = boolean(D, I, Op::Union);
  CHECK(volume(back) == va);
  CHECK(boolean(back, A, Op::Difference).faces.empty());
  CHECK(boolean(A, back, Op::Difference).faces.empty());
  // pointwise membership check with independent exact classification
  SolidLocator la(A), lb(B), lu(U), li(I), ld(D);
  std::uniform_int_distribution<int> d(-4096, 4096);
  for (int s = 0; s < samples; ++s) {
    V3 p(q(d(rng), 1024), q(d(rng), 1024), q(d(rng), 1024));
    int a = la.classify(p), b = lb.classify(p);
    if (a == 0 || b == 0) continue;
    bool ia = a > 0, ib = b > 0;
    int cu = lu.classify(p), ci = li.classify(p), cd = ld.classify(p);
    CHECK(cu == ((ia || ib) ? 1 : -1));
    CHECK(ci == ((ia && ib) ? 1 : -1));
    CHECK(cd == ((ia && !ib) ? 1 : -1));
  }
}

static void testBigInt() {
  std::printf("[bigint]\n");
  std::mt19937_64 r(1);
  for (int it = 0; it < 20000; ++it) {
    long long a = (long long)r() >> (3 + r() % 40), b = (long long)r() >> (3 + r() % 40);
    if (b == 0) b = 3;
    __int128 p = (__int128)a * b;
    BigInt P = BigInt(a) * BigInt(b);
    BigInt hi((long long)(p >> 62)), lo((long long)(p & ((((__int128)1) << 62) - 1)));
    CHECK(P == hi * BigInt::pow2(62) + lo);
    CHECK(BigInt(a) / BigInt(b) == BigInt(a / b));
    CHECK(BigInt(a) % BigInt(b) == BigInt(a % b));
    CHECK(BigInt(a) + BigInt(b) == BigInt(a + b));
    CHECK(BigInt(a) - BigInt(b) == BigInt(a - b));
  }
  for (int it = 0; it < 3000; ++it) {  // multi-limb division: a == q*b + r, |r| < |b|
    BigInt a(1), b(1);
    int na = 1 + r() % 9, nb = 1 + r() % 5;
    for (int k = 0; k < na; ++k) a = a * BigInt((long long)r() | 1) + BigInt((long long)(r() % 1000));
    for (int k = 0; k < nb; ++k) b = b * BigInt((long long)(r() >> (r() % 33)) | 1);
    if (r() & 1) a = -a;
    if (r() & 1) b = -b;
    BigInt qq, rr; BigInt::divMod(a, b, qq, rr);
    CHECK(qq * b + rr == a);
    BigInt ar = rr.sign() < 0 ? -rr : rr, ab = b.sign() < 0 ? -b : b;
    CHECK(cmp(ar, ab) < 0);
    BigInt g = BigInt::gcd(a, b);
    CHECK((a % g).isZero() && (b % g).isZero());
    CHECK(g == BigInt::gcdEuclid(a, b));
    BigInt k((long long)(r() | 1)); k = k * k * k;
    CHECK(BigInt::gcd(a * k, b * k) == BigInt::gcdEuclid(a * k, b * k));
  }
  CHECK((q(1, 3) + q(1, 6)) == q(1, 2));
  CHECK(Q::fromDouble(0.1) != q(1, 10));
  CHECK(Q::fromDouble(0.375) == q(3, 8));
  CHECK(BigInt(1234567890123456789LL).str() == "1234567890123456789");
  CHECK((BigInt(1000000000LL) * BigInt(1000000000LL) * BigInt(1000000000LL)).str() == "1000000000000000000000000000");
}

static void testBasics() {
  std::printf("[basic and degenerate configurations]\n");
  {  // overlapping boxes
    Solid A = box(0, 0, 0, 2, 2, 2), B = box(1, 1, 1, 3, 3, 3);
    Solid U = boolean(A, B, Op::Union), I = boolean(A, B, Op::Intersection), D = boolean(A, B, Op::Difference);
    show("overlap union", U); show("overlap intersection", I); show("overlap difference", D);
    Topo t = analyze(U);
    CHECK(volume(U) == q(15) && volume(I) == q(1) && volume(D) == q(7));
    CHECK(t.manifold && t.genus == 0 && t.F == 12 && t.V == 20 && t.E == 30);
    Topo ti = analyze(I); CHECK(ti.F == 6 && ti.V == 8 && ti.E == 12);
    Topo td = analyze(D); CHECK(td.manifold && td.genus == 0 && td.F == 9 && td.V == 14);
  }
  {  // boxes sharing a full face: union must collapse to a single clean box
    Solid A = box(0, 0, 0, 1, 1, 1), B = box(1, 0, 0, 2, 1, 1);
    Solid U = boolean(A, B, Op::Union);
    show("face-sharing union", U);
    Topo t = analyze(U);
    CHECK(t.F == 6 && t.V == 8 && t.E == 12 && t.manifold && volume(U) == q(2));
    CHECK(boolean(A, B, Op::Intersection).faces.empty());
    Solid D = boolean(A, B, Op::Difference);
    CHECK(analyze(D).F == 6 && volume(D) == q(1));
    bool merged = false;  // lineage: some face must come from both A and B
    for (auto& f : U.faces) { bool a = false, b = false; for (auto& o : f.origins) (o.solid ? b : a) = true; merged |= a && b; }
    CHECK(merged);
    for (auto& f : U.faces) CHECK(!f.origins.empty());
  }
  {  // partially overlapping with coplanar faces on four sides
    Solid U = boolean(box(0, 0, 0, 2, 2, 2), box(1, 0, 0, 3, 2, 2), Op::Union);
    Topo t = analyze(U); CHECK(t.F == 6 && t.V == 8 && volume(U) == q(12));
  }
  {  // identical solids
    Solid A = box(0, 0, 0, 3, 2, 1);
    Solid U = boolean(A, A, Op::Union), I = boolean(A, A, Op::Intersection), D = boolean(A, A, Op::Difference);
    CHECK(analyze(U).F == 6 && volume(U) == q(6));
    CHECK(analyze(I).F == 6 && volume(I) == q(6));
    CHECK(D.faces.empty() && D.verts.empty());
  }
  {  // through hole -> genus 1, faces with inner loops
    Solid R = boolean(box(0, 0, 0, 4, 4, 4), box(1, 1, -1, 2, 2, 5), Op::Difference);
    show("through hole", R);
    Topo t = analyze(R);
    CHECK(t.manifold && t.genus == 1 && t.F == 10 && t.R == 2 && t.V == 16 && t.E == 24 && volume(R) == q(60));
  }
  {  // internal cavity -> two shells
    Solid R = boolean(box(0, 0, 0, 4, 4, 4), box(1, 1, 1, 2, 2, 2), Op::Difference);
    show("cavity", R);
    Topo t = analyze(R);
    CHECK(t.manifold && t.S == 2 && t.F == 12 && t.genus == 0 && volume(R) == q(63));
    // filling the cavity again restores the original box exactly
    Solid F = boolean(R, box(1, 1, 1, 2, 2, 2), Op::Union);
    CHECK(analyze(F).F == 6 && analyze(F).V == 8 && volume(F) == q(64));
  }
  {  // blind pocket -> one ring
    Solid R = boolean(box(0, 0, 0, 4, 4, 4), box(1, 1, 3, 2, 2, 5), Op::Difference);
    Topo t = analyze(R);
    CHECK(t.manifold && t.genus == 0 && t.F == 11 && t.R == 1 && t.V == 16 && t.E == 24 && volume(R) == q(63));
  }
  {  // pocket flush with a side face (coplanar cutter face)
    Solid R = boolean(box(0, 0, 0, 4, 4, 4), box(0, 1, 3, 2, 2, 4), Op::Difference);
    Topo t = analyze(R); show("flush notch", R);
    CHECK(t.manifold && t.genus == 0 && volume(R) == q(62));
  }
  {  // contact along an edge: closed but non-manifold, reported as such
    Solid R = boolean(box(0, 0, 0, 1, 1, 1), box(1, 1, 0, 2, 2, 1), Op::Union);
    show("edge contact (non-manifold)", R);
    Topo t = analyze(R); CHECK(t.closed && !t.manifold && volume(R) == q(2));
  }
  {  // contact at a single vertex
    Solid R = boolean(box(0, 0, 0, 1, 1, 1), box(1, 1, 1, 2, 2, 2), Op::Union);
    Topo t = analyze(R); CHECK(t.closed && !t.manifold && t.V == 15 && volume(R) == q(2));
  }
  {  // disjoint and nested
    Solid A = box(0, 0, 0, 1, 1, 1), B = box(5, 5, 5, 6, 6, 6), C = box(-1, -1, -1, 2, 2, 2);
    CHECK(analyze(boolean(A, B, Op::Union)).S == 2);
    CHECK(boolean(A, B, Op::Intersection).faces.empty());
    CHECK(volume(boolean(A, C, Op::Union)) == q(27) && analyze(boolean(A, C, Op::Union)).F == 6);
    CHECK(boolean(A, C, Op::Difference).faces.empty());
    CHECK(volume(boolean(A, C, Op::Intersection)) == q(1));
  }
  {  // prism with a hole (input faces with inner loops), cut by a slab
    std::vector<std::pair<Q, Q>> outer = {{q(0), q(0)}, {q(6), q(0)}, {q(6), q(6)}, {q(0), q(6)}};
    std::vector<std::pair<Q, Q>> hole = {{q(2), q(2)}, {q(2), q(4)}, {q(4), q(4)}, {q(4), q(2)}};
    Solid P = makePrism({outer, hole}, q(0), q(2));
    Topo tp = analyze(P); CHECK(tp.manifold && tp.genus == 1 && volume(P) == q(64));
    Solid R = boolean(P, box(3, -1, -1, 7, 7, 1), Op::Difference);
    show("holed prism minus slab", R);
    CHECK(analyze(R).closed && volume(R) == q(64) - q(3 * 6 - 1 * 2));
    std::mt19937 rng(7); invariants(P, box(3, -1, -1, 7, 7, 1), rng, 300);
  }
  {  // input validation: structured errors instead of garbage
    Solid open = box(0, 0, 0, 1, 1, 1); open.faces.pop_back();
    bool threw = false;
    try { boolean(open, box(0, 0, 0, 1, 1, 1), Op::Union); } catch (const BoolError& e) { threw = e.stage == "input"; }
    CHECK(threw);
  }
}

static void testRotated() {
  std::printf("[exact rational rotations, random pairs]\n");
  std::mt19937 rng(42);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), sh(-3, 3);
  auto t0 = std::chrono::steady_clock::now();
  const int N = 40;
  for (int it = 0; it < N; ++it) {
    Mat M = translation(q(sh(rng), 2), q(sh(rng), 2), q(sh(rng), 2)) * rotation(0, q(num(rng), den(rng))) *
            rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid A = box(-2, -2, -2, 2, 2, 2), B = transformed(box(-2, -1, -3, 1, 2, 2), M);
    CHECK(volume(B) == q(45));
    invariants(A, B, rng, 60);
  }
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d random pairs x 6 Booleans each: %.0f ms\n", N, ms);
}

static void testChain() {
  std::printf("[chained Booleans: results stay exact]\n");
  std::mt19937 rng(5);
  const Solid base0 = box(-3, -3, -3, 3, 3, 3);
  Solid R = base0;
  SolidLocator base(base0);
  std::vector<std::pair<Solid, Op>> steps;
  std::uniform_int_distribution<int> num(-5, 5), den(1, 6);
  for (int it = 0; it < 8; ++it) {
    Mat M = rotation(it % 3, q(num(rng), den(rng))) * rotation((it + 1) % 3, q(num(rng), den(rng)));
    Solid T = transformed(box(-4, -1, -1, 4, 1, 2), M);
    Op op = it % 3 == 0 ? Op::Difference : (it % 3 == 1 ? Op::Union : Op::Intersection);
    if (op == Op::Intersection) T = transformed(box(-3, -3, -2, 3, 3, 3), M);
    R = boolean(R, T, op);
    CHECK(analyze(R).closed);
    steps.push_back({T, op});
  }
  show("after 8 chained ops", R);
  size_t maxLimbs = 0;
  for (auto& v : R.verts) for (int c = 0; c < 3; ++c) maxLimbs = std::max(maxLimbs, std::max(v[c].n.limbs(), v[c].d.limbs()));
  std::printf("  largest coordinate: %zu x 32-bit limbs (bounded by input planes, no drift)\n", maxLimbs);
  // membership must equal the composed predicate
  SolidLocator lr(R); std::vector<SolidLocator> ls;
  for (auto& s : steps) ls.emplace_back(s.first);
  std::uniform_int_distribution<int> d(-4096, 4096);
  int tested = 0;
  for (int s = 0; s < 1500; ++s) {
    V3 p(q(d(rng), 1024), q(d(rng), 1024), q(d(rng), 1024));
    int c = base.classify(p); bool on = c == 0, in = c > 0;
    for (size_t k = 0; k < steps.size() && !on; ++k) {
      int ck = ls[k].classify(p); if (ck == 0) { on = true; break; }
      bool b = ck > 0;
      in = steps[k].second == Op::Union ? (in || b) : steps[k].second == Op::Intersection ? (in && b) : (in && !b);
    }
    if (on) continue;
    ++tested; CHECK(lr.classify(p) == (in ? 1 : -1));
  }
  std::printf("  %d random points agree with the composed predicate\n", tested);
}

static void testStress() {
  std::printf("[stress: crossing 48-gon prisms, vertices from doubles]\n");
  Solid A = makeNgonPrism(48, 1.0, q(-2), q(2), 0.1);
  Mat sw = identity();  // cyclic axis permutation x->y->z->x (a proper rotation)
  for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) sw[a][b] = Q(((a + 1) % 3) == b ? 1 : 0);
  Solid B = transformed(makeNgonPrism(48, 0.8, q(-2), q(2), 0.37), sw);
  for (Op op : {Op::Union, Op::Intersection, Op::Difference}) {
    BoolReport rep; auto t0 = std::chrono::steady_clock::now();
    Solid R = boolean(A, B, op, &rep);
    double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    Topo t = analyze(R);
    std::printf("  %-12s F=%zu V=%zu E=%zu manifold=%d genus=%lld  %.0f ms  planes=%zu trapezoids=%zu cells=%zu rays=%zu  predicates: %.2f%% decided by interval filter\n",
                op == Op::Union ? "union" : op == Op::Intersection ? "intersection" : "difference", t.F, t.V, t.E, t.manifold, t.genus, ms,
                rep.planes, rep.trapezoids, rep.cells, rep.rays, 100.0 * rep.pred.fast / (double)(rep.pred.fast + rep.pred.exact));
    CHECK(t.closed && t.manifold);
  }
  Solid U = boolean(A, B, Op::Union), I = boolean(A, B, Op::Intersection);
  CHECK(volume(U) + volume(I) == volume(A) + volume(B));
  CHECK(analyze(boolean(A, B, Op::Difference)).genus == 1);
  std::vector<Tri> tris = tessellate(U);
  double area = 0;
  for (auto& T : tris) {
    double e1[3], e2[3];
    for (int c = 0; c < 3; ++c) { e1[c] = T.p[1][c] - T.p[0][c]; e2[c] = T.p[2][c] - T.p[0][c]; }
    double cx = e1[1] * e2[2] - e1[2] * e2[1], cy = e1[2] * e2[0] - e1[0] * e2[2], cz = e1[0] * e2[1] - e1[1] * e2[0];
    area += 0.5 * std::sqrt(cx * cx + cy * cy + cz * cz);
  }
  std::printf("  tessellation of the union: %zu triangles, surface area %.6f\n", tris.size(), area);
  CHECK(!tris.empty());
  FILE* f = std::fopen("union.obj", "w");
  if (f) { std::string o = toObj(tris); std::fwrite(o.data(), 1, o.size(), f); std::fclose(f); }
}

// A corner of one solid on an edge of the other, where the faces around that corner cut only one of the two faces
// along the edge: the edge must be cut at that point in both faces. (Found by the cone fuzzer through the pyramids it
// uses as judges, 2026-11-29: the other face used to keep the edge whole, and the result was refused as not closed.)
static void testCornerOnEdge() {
  std::printf("[a corner on an edge of the other solid]\n");
  Solid A = makeBox(q(-3), q(-2), q(-1), q(3), q(2), q(1));
  const V3 tips[3][3] = {{V3(q(3), q(1), q(-2)), V3(q(1), q(1), q(-2)), V3(q(2), q(1), q(2))},
                         {V3(q(3), q(0), q(-2)), V3(q(1), q(0), q(-2)), V3(q(2), q(0), q(2))},
                         {V3(q(5, 2), q(0), q(-2)), V3(q(1), q(0), q(-3, 2)), V3(q(2), q(0), q(1, 2))}};
  for (int v = 0; v < 3; ++v)
    for (int place = 0; place < 2; ++place) {  // the apex on the edge y = -2, z = -1, and in the corner (3, -2, -1)
      Solid P; const Q sh = place ? q(1) : q(0);
      P.verts = {V3(q(2) + sh, q(-2), q(-1)), tips[v][0] + V3(sh, q(0), q(0)), tips[v][1] + V3(sh, q(0), q(0)), tips[v][2] + V3(sh, q(0), q(0))};
      addFace(P, {{0, 2, 1}}); addFace(P, {{0, 1, 3}}); addFace(P, {{0, 3, 2}}); addFace(P, {{1, 2, 3}});
      Solid I = boolean(A, P, Op::Intersection), D = boolean(A, P, Op::Difference), U = boolean(A, P, Op::Union), E = boolean(P, A, Op::Difference);
      CHECK(analyze(I).closed && analyze(D).closed && analyze(U).closed && analyze(E).closed);
      CHECK(volume(I) + volume(D) == volume(A) && volume(U) + volume(I) == volume(A) + volume(P) && volume(I) + volume(E) == volume(P));
      CHECK(volume(boolean(D, I, Op::Union)) == volume(A) && analyze(boolean(D, I, Op::Union)).F == 6);
    }
}

int main() {
  try {
    testBigInt(); testBasics(); testRotated(); testChain(); testStress(); testCornerOnEdge();
  } catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
