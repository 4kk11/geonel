// tests_curved.cpp — verification of the algebraic-number layer and of exact
// plane x cylinder intersection / trimming.
#include "geonel/exact/curved.hpp"
#include <cstdio>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static Poly P(std::initializer_list<long long> c) { std::vector<Q> v; for (long long x : c) v.push_back(q(x)); return Poly(v); }
static bool near(double a, double b, double eps = 1e-12) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }

static void testAlg() {
  std::printf("[real algebraic numbers]\n");
  auto r2 = AlgReal::roots(P({-2, 0, 1}));
  CHECK(r2.size() == 2 && near(r2[1].toDouble(), std::sqrt(2.0)) && near(r2[0].toDouble(), -std::sqrt(2.0)));
  CHECK(r2[1].cmp(q(141421356, 100000000)) > 0 && r2[1].cmp(q(141421357, 100000000)) < 0);
  auto r4 = AlgReal::roots(P({-4, 0, 0, 0, 1}));  // x^4 - 4: real roots are +-sqrt(2) again
  CHECK(r4.size() == 2 && AlgReal::cmp(r4[1], r2[1]) == 0 && AlgReal::cmp(r4[0], r2[0]) == 0 && AlgReal::cmp(r4[0], r2[1]) < 0);
  auto r3 = AlgReal::roots(P({-3, 0, 1}));
  CHECK(AlgReal::cmp(r2[1], r3[1]) < 0 && AlgReal::cmp(r3[1], r2[1]) > 0);
  AlgReal one_plus = r2[1].affine(q(1), q(1));  // 1 + sqrt(2), a root of x^2 - 2x - 1
  auto rq = AlgReal::roots(P({-1, -2, 1}));
  CHECK(AlgReal::cmp(one_plus, rq[1]) == 0 && AlgReal::cmp(one_plus, rq[0]) > 0);
  AlgReal neg = r2[1].affine(q(3), q(-2));  // 3 - 2 sqrt(2) = 0.1715...
  CHECK(neg.sign() > 0 && near(neg.toDouble(), 3 - 2 * std::sqrt(2.0)) && neg.cmp(q(1716, 10000)) < 0);
  auto r6 = AlgReal::roots(P({-6, 11, -6, 1}));  // (x-1)(x-2)(x-3)
  CHECK(r6.size() == 3 && r6[0].cmp(q(1)) == 0 && r6[1].cmp(q(2)) == 0 && r6[2].cmp(q(3)) == 0);
  auto r5 = AlgReal::roots(P({-1, -1, 0, 0, 0, 1}));  // x^5 - x - 1
  CHECK(r5.size() == 1 && near(r5[0].toDouble(), 1.1673039782614187));
  auto rs = AlgReal::roots(P({-2, 0, 1}) * P({-2, 0, 1}) * P({-1, 1}));  // repeated factors
  CHECK(rs.size() == 3 && rs[1].cmp(q(1)) == 0 && AlgReal::cmp(rs[2], r2[1]) == 0);
  CHECK(AlgReal::roots(P({1, 0, 1})).empty());
  // Wilkinson-like: 12 roots at 1..12, isolated exactly
  Poly w = P({1});
  for (int k = 1; k <= 12; ++k) w = w * P({-k, 1});
  auto rw = AlgReal::roots(w);
  CHECK(rw.size() == 12);
  for (int k = 0; k < (int)rw.size(); ++k) CHECK(rw[k].cmp(q(k + 1)) == 0);
  // near-coincident irrational roots: (x^2-2)(x^2-2-10^-30) are separated and ordered
  Poly close = P({-2, 0, 1}) * Poly({q(-2) - Q(BigInt(1), BigInt(1000000000000000LL) * BigInt(1000000000000000LL)), q(0), q(1)});
  auto rc = AlgReal::roots(close);
  CHECK(rc.size() == 4 && AlgReal::cmp(rc[2], rc[3]) < 0 && AlgReal::cmp(rc[2], r2[1]) == 0 && AlgReal::cmp(rc[3], r2[1]) > 0);
}

static void testPlaneCylinder() {
  std::printf("[plane x cylinder classification]\n");
  Cylinder cy{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1)};
  auto pl = [](long long a, long long b, long long c, Q d) { return Plane{V3(q(a), q(b), q(c)), d}; };
  Conic k = planeCylinder(pl(0, 0, 1, q(0)), cy);
  CHECK(k.type == ConicType::Circle && k.semiMinor2 == q(1) && k.semiMajor2 == q(1) && cmpV(k.center, V3(q(0), q(0), q(0))) == 0);
  k = planeCylinder(pl(1, 0, 1, q(3)), cy);
  CHECK(k.type == ConicType::Ellipse && k.semiMinor2 == q(1) && k.semiMajor2 == q(2) && cmpV(k.center, V3(q(0), q(0), q(3))) == 0);
  k = planeCylinder(pl(1, 0, 0, q(1)), cy);
  CHECK(k.type == ConicType::TangentLine && cmpV(k.base, V3(q(1), q(0), q(0))) == 0);
  k = planeCylinder(pl(1, 0, 0, q(1, 2)), cy);
  CHECK(k.type == ConicType::TwoLines);
  auto s34 = AlgReal::roots(Poly({q(-3, 4), q(0), q(1)}));
  CHECK(AlgReal::cmp(k.offset, s34[1]) == 0 && near(k.offset.toDouble(), std::sqrt(0.75)));
  CHECK(planeCylinder(pl(1, 0, 0, q(2)), cy).type == ConicType::Empty);
  // a tangent plane that is only distinguishable from a secant one exactly
  Q eps(BigInt(1), BigInt(1000000000000000LL) * BigInt(1000000000000000LL));
  CHECK(planeCylinder(pl(1, 0, 0, q(1) - eps), cy).type == ConicType::TwoLines);
  CHECK(planeCylinder(pl(1, 0, 0, q(1) + eps), cy).type == ConicType::Empty);
  // skew cylinder: 3-4-5 direction, tangent plane found exactly
  Cylinder sk{V3(q(1), q(2), q(3)), V3(q(3), q(4), q(0)), q(25)};
  CHECK(planeCylinder(Plane{V3(q(0), q(0), q(1)), q(8)}, sk).type == ConicType::TangentLine);
  CHECK(planeCylinder(Plane{V3(q(4), q(-3), q(0)), q(-2 + 25)}, sk).type == ConicType::TangentLine);

  auto t = lineCylinder(cy, V3(q(-2), q(0), q(0)), V3(q(1), q(0), q(0)));
  CHECK(t.size() == 2 && t[0].cmp(q(1)) == 0 && t[1].cmp(q(3)) == 0);
  t = lineCylinder(cy, V3(q(-2), q(1, 2), q(0)), V3(q(1), q(0), q(5)));
  CHECK(t.size() == 2 && near(t[0].toDouble(), 2 - std::sqrt(0.75)) && near(t[1].toDouble(), 2 + std::sqrt(0.75)));
  t = lineCylinder(cy, V3(q(-2), q(1), q(0)), V3(q(1), q(0), q(0)));
  CHECK(t.size() == 1 && t[0].cmp(q(2)) == 0);
  CHECK(lineCylinder(cy, V3(q(-2), q(1) + eps, q(0)), V3(q(1), q(0), q(0))).empty());
  CHECK(lineCylinder(cy, V3(q(-2), q(1) - eps, q(0)), V3(q(1), q(0), q(0))).size() == 2);
  CHECK(cylinderSide(cy, V3(q(3, 5), q(4, 5), q(7))) == 0 && cylinderSide(cy, V3(q(1, 2), q(1, 2), q(0))) < 0);
}

static int topFace(const Solid& s) {  // the face whose normal is +z
  for (size_t i = 0; i < s.faces.size(); ++i)
    if (s.faces[i].pl.n[0].sign() == 0 && s.faces[i].pl.n[1].sign() == 0 && s.faces[i].pl.n[2].sign() > 0) return (int)i;
  return -1;
}

static void testTrimExact() {
  std::printf("[conic arcs inside a face: exact special positions]\n");
  Cylinder cy{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1)};
  auto run = [&](Solid s) { return conicInFace(s, topFace(s), cy); };
  auto B = [](Q x0, Q y0, Q x1, Q y1) { return makeBox(x0, y0, q(0), x1, y1, q(1)); };
  FaceCurve c = run(B(q(-2), q(-2), q(2), q(2)));
  CHECK(c.closed && c.boundaryPoints == 0 && c.arcs.empty());
  c = run(B(q(0), q(-2), q(2), q(2)));  // half disc
  CHECK(!c.closed && c.arcs.size() == 1 && c.touches.empty());
  if (c.arcs.size() == 1) {
    CHECK(near(c.arcs[0].from.xyz[0], 0) && near(std::fabs(c.arcs[0].from.xyz[1]), 1) && near(c.arcs[0].from.xyz[1] + c.arcs[0].to.xyz[1], 0));
  }
  c = run(B(q(-1), q(-1), q(1), q(1)));  // inscribed circle: 4 tangencies, still one closed curve
  CHECK(c.closed && c.touches.size() == 4 && c.arcs.empty());
  c = run(B(q(-3, 5), q(-4, 5), q(3, 5), q(4, 5)));  // all four corners exactly on the circle
  CHECK(!c.closed && c.arcs.empty() && c.touches.size() == 4);
  c = run(B(q(-1), q(-2), q(1), q(2)));  // two tangent edges
  CHECK(c.closed && c.touches.size() == 2);
  c = run(B(q(-1), q(-2), q(1, 2), q(2)));  // one tangency plus one cut
  CHECK(!c.closed && c.arcs.size() == 1 && c.touches.size() == 1);
  c = run(B(q(3, 5), q(-2), q(2), q(4, 5)));  // the curve leaves through a vertex lying on the circle
  CHECK(!c.closed && c.arcs.size() == 1 && c.boundaryPoints == 2);
  c = run(B(q(3, 5), q(4, 5), q(2), q(2)));  // only a corner touches from outside
  CHECK(!c.closed && c.arcs.empty() && c.touches.size() == 1);
  c = run(B(q(2), q(2), q(3), q(3)));
  CHECK(!c.closed && c.arcs.empty() && c.boundaryPoints == 0);
  Q eps(BigInt(1), BigInt(1000000000000000LL) * BigInt(1000000000000000LL));
  c = run(B(q(-2), q(-2), q(1) - eps, q(2)));  // 1e-30 short of tangency: a real cut
  CHECK(!c.closed && c.arcs.size() == 1 && c.touches.empty());
  c = run(B(q(-2), q(-2), q(1) + eps, q(2)));  // 1e-30 beyond: no contact at all
  CHECK(c.closed && c.boundaryPoints == 0);
  // face with a hole: annulus-like face around the circle, then a hole that cuts it
  std::vector<std::pair<Q, Q>> outer = {{q(-3), q(-3)}, {q(3), q(-3)}, {q(3), q(3)}, {q(-3), q(3)}};
  std::vector<std::pair<Q, Q>> h1 = {{q(-1, 2), q(-1, 2)}, {q(-1, 2), q(1, 2)}, {q(1, 2), q(1, 2)}, {q(1, 2), q(-1, 2)}};
  std::vector<std::pair<Q, Q>> h2 = {{q(1, 2), q(-1, 2)}, {q(1, 2), q(1, 2)}, {q(2), q(1, 2)}, {q(2), q(-1, 2)}};
  c = run(makePrism({outer, h1}, q(0), q(1)));
  CHECK(c.closed && c.boundaryPoints == 0);
  c = run(makePrism({outer, h2}, q(0), q(1)));
  CHECK(!c.closed && c.arcs.size() == 1 && c.boundaryPoints == 2);
  // the disc centre lies in the hole of an outer loop that the circle misses entirely
  std::vector<std::pair<Q, Q>> h3 = {{q(-2), q(-2)}, {q(-2), q(2)}, {q(2), q(2)}, {q(2), q(-2)}};
  c = run(makePrism({outer, h3}, q(0), q(1)));
  CHECK(!c.closed && c.arcs.empty() && c.boundaryPoints == 0);
}

// numeric reference: sample the conic densely and count maximal runs inside the face
static int numericRuns(const Solid& s, const Face& f, const Conic& k, int N, bool& all) {
  double C[3], U[3], W[3], lu = 0, lw = 0;
  for (int c = 0; c < 3; ++c) { C[c] = k.center[c].toDouble(); U[c] = k.u[c].toDouble(); W[c] = k.w[c].toDouble(); lu += U[c] * U[c]; lw += W[c] * W[c]; }
  double b = std::sqrt(k.semiMinor2.toDouble()) / std::sqrt(lu), a = std::sqrt(k.semiMajor2.toDouble()) / std::sqrt(lw);
  int kx = 0; for (int c = 1; c < 3; ++c) if (std::fabs(f.pl.n[c].toDouble()) > std::fabs(f.pl.n[kx].toDouble())) kx = c;
  int i = (kx + 1) % 3, j = (kx + 2) % 3;
  std::vector<char> in(N);
  for (int m = 0; m < N; ++m) {
    double th = 2 * std::acos(-1.0) * (m + 0.5) / N, p[3];
    for (int c = 0; c < 3; ++c) p[c] = C[c] + b * std::cos(th) * U[c] + a * std::sin(th) * W[c];
    bool ins = false;
    for (const auto& l : f.loops)
      for (size_t e = 0; e < l.v.size(); ++e) {
        const V3& A = s.verts[l.v[e]]; const V3& Bv = s.verts[l.v[(e + 1) % l.v.size()]];
        double ax = A[i].toDouble(), ay = A[j].toDouble(), bx = Bv[i].toDouble(), by = Bv[j].toDouble();
        if ((ay > p[j]) != (by > p[j]) && p[i] < ax + (p[j] - ay) * (bx - ax) / (by - ay)) ins = !ins;
      }
    in[m] = ins;
  }
  int runs = 0; all = true;
  for (int m = 0; m < N; ++m) { all = all && in[m]; if (in[m] && !in[(m + N - 1) % N]) ++runs; }
  return runs;
}

static void testTrimRandom() {
  std::printf("[conic arcs inside a face: random rotated solids vs dense numeric sampling]\n");
  std::mt19937 rng(11);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), co(-6, 6), rr(1, 30);
  int faces = 0, arcs = 0, closedCurves = 0, resampled = 0;
  for (int it = 0; it < 120; ++it) {
    Mat M = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid S;
    if (it % 3 == 0) {
      std::vector<std::pair<Q, Q>> outer = {{q(-3), q(-2)}, {q(1), q(-3)}, {q(3), q(0)}, {q(1), q(1)}, {q(2), q(3)}, {q(-2), q(2)}};
      std::vector<std::pair<Q, Q>> hole = {{q(-1), q(-1)}, {q(-1), q(1)}, {q(0), q(1)}, {q(0), q(-1)}};
      S = transformed(makePrism({outer, hole}, q(-1), q(1)), M);
    } else S = transformed(makeBox(q(-2), q(-1), q(-2), q(1), q(2), q(2)), M);
    V3 ax(q(co(rng)), q(co(rng)), q(co(rng)));
    if (isZero(ax)) ax = V3(q(1), q(2), q(3));
    Cylinder cy{V3(q(co(rng), 4), q(co(rng), 4), q(co(rng), 4)), ax, q(rr(rng), 8)};
    for (size_t fi = 0; fi < S.faces.size(); ++fi) {
      if (dot(S.faces[fi].pl.n, cy.a).sign() == 0) continue;  // line case is not part of stage 1
      FaceCurve c = conicInFace(S, (int)fi, cy);
      ++faces; arcs += (int)c.arcs.size(); closedCurves += c.closed;
      bool all; int N = 4000; int runs = numericRuns(S, S.faces[fi], c.conic, N, all);
      int expectRuns = c.closed ? 0 : (int)c.arcs.size();
      if (!(all == c.closed && (all || runs == expectRuns))) { ++resampled; N = 400000; runs = numericRuns(S, S.faces[fi], c.conic, N, all); }
      CHECK(all == c.closed);
      if (!all) CHECK(runs == expectRuns);
      for (const auto& a : c.arcs)  // endpoints really are on the cylinder (numerically) and on the boundary
        for (const CurvePoint* p : {&a.from, &a.to}) {
          double w[3], d[3], A[3], n2 = 0, a2 = 0;
          for (int k = 0; k < 3; ++k) { d[k] = p->xyz[k] - cy.c[k].toDouble(); A[k] = cy.a[k].toDouble(); a2 += A[k] * A[k]; }
          w[0] = d[1] * A[2] - d[2] * A[1]; w[1] = d[2] * A[0] - d[0] * A[2]; w[2] = d[0] * A[1] - d[1] * A[0];
          for (int k = 0; k < 3; ++k) n2 += w[k] * w[k];
          CHECK(std::fabs(n2 / a2 - cy.r2.toDouble()) < 1e-9);
          CHECK(p->t.cmp(q(0)) >= 0 && p->t.cmp(q(1)) < 0);
        }
    }
  }
  std::printf("  %d faces, %d arcs, %d closed curves; %d needed finer sampling to confirm\n", faces, arcs, closedCurves, resampled);
}

static void testSignOf() {
  std::printf("[sign of a polynomial at one algebraic number; elimination for two quadratics]\n");
  AlgReal s2 = AlgReal::roots(Poly({q(-2), q(0), q(1)}))[1];  // sqrt(2)
  CHECK(s2.signOf(Poly({q(-2), q(0), q(1)})) == 0 && s2.signOf(Poly({q(-3), q(0), q(1)})) < 0 && s2.signOf(Poly({q(0), q(-2), q(0), q(1)})) == 0);
  CHECK(s2.signOf(Poly({q(-141421356, 100000000), q(1)})) > 0 && s2.signOf(Poly({q(-141421357, 100000000), q(1)})) < 0);
  CHECK(s2.signOf(Poly({q(-4), q(0), q(0), q(0), q(1)})) == 0 && s2.signOf(Poly({q(-5), q(0), q(0), q(0), q(0), q(1)})) > 0 && s2.signOf(Poly({q(7)})) > 0 && s2.signOf(Poly()) == 0);
  AlgReal b = s2.affine(q(3), q(-2));  // 3 - 2 sqrt(2) = 0.1715..., a root of x^2 - 6x + 1
  CHECK(b.signOf(Poly({q(1), q(-6), q(1)})) == 0 && b.signOf(Poly({q(-1, 6), q(1)})) > 0 && b.signOf(Poly({q(-3, 100), q(0), q(1)})) < 0);
  AlgReal g = AlgReal::roots(Poly({q(1), q(0), q(-10), q(0), q(1)})).back();  // sqrt(2) + sqrt(3)
  CHECK(g.signOf(Poly({q(1), q(0), q(-10), q(0), q(1)})) == 0 && g.signOf(Poly({q(-10), q(0), q(1)})) < 0 && g.signOf(Poly({q(-98, 10), q(0), q(1)})) > 0);
  CHECK(g.signOf(Poly({q(1), q(0), q(-10), q(0), q(1)}) * Poly({q(-3), q(1)})) == 0);
  CHECK(AlgReal(q(1, 2)).signOf(Poly({q(-1), q(2)})) == 0 && AlgReal(q(1, 2)).signOf(Poly({q(-1), q(3)})) > 0);
  std::mt19937 rng(99); std::uniform_int_distribution<int> co(-9, 9); int compared = 0;
  for (int it = 0; it < 400; ++it) {
    Poly f({q(co(rng)), q(co(rng)), q(co(rng)), q(1)}), gp({q(co(rng), 3), q(co(rng)), q(co(rng), 2), q(co(rng)), q(co(rng))});
    for (AlgReal& r : AlgReal::roots(f)) {
      AlgReal x = r.affine(q(co(rng), 4), q(1 + std::abs(co(rng)), 3)); double xd = x.toDouble(), v = 0;
      for (size_t i = gp.c.size(); i-- > 0;) v = v * xd + gp.c[i].toDouble();
      int sg = x.signOf(gp);
      if (std::fabs(v) > 1e-6) { ++compared; CHECK(sg == (v > 0 ? 1 : -1)); }
      CHECK(x.signOf(gp * gp) == (sg == 0 ? 0 : 1));
    }
  }
  CHECK(compared > 300);
  {  // two circles: u^2 + v^2 = 4 and (u-1)^2 + (v-1)^2 = 4; the common points lie on the line u + v = 1
    Poly one({q(1)}), zero, a0({q(-4), q(0), q(1)}), b1({q(-2)}), b0({q(-2), q(-2), q(1)});
    QuadPair e = eliminate(one, zero, a0, one, b1, b0);
    auto us = AlgReal::roots(e.res);
    CHECK(us.size() == 2 && e.res.deg() == 2);
    for (AlgReal& u : us) {
      CHECK(u.signOf(e.den) != 0);
      // v = num/den: substitute into both quadratics, cleared of denominators
      Poly va = e.num * e.num + a0 * e.den * e.den, vb = e.num * e.num + b1 * e.num * e.den + b0 * e.den * e.den;
      CHECK(u.signOf(va) == 0 && u.signOf(vb) == 0);
      CHECK(u.signOf(e.num + scaled(e.den, q(-1)) * Poly({q(1), q(-1)})) == 0);  // v = 1 - u
    }
  }
  {  // a circle and an ellipse in general position: four common points, of degree 4
    Poly one({q(1)}), zero, a0({q(-4), q(0), q(1)}), b2({q(3)}), b1({q(1), q(1)}), b0({q(-5), q(-1), q(1)});  // v^2 + u^2 - 4,  3v^2 + (u+1)v + u^2 - u - 5
    QuadPair e = eliminate(one, zero, a0, b2, b1, b0);
    auto us = AlgReal::roots(e.res); int real = 0;
    CHECK(e.res.deg() == 4);
    for (AlgReal& u : us) {
      if (u.signOf(e.den) == 0) continue;
      Poly va = e.num * e.num + a0 * e.den * e.den, vb = b2 * e.num * e.num + b1 * e.num * e.den + b0 * e.den * e.den;
      CHECK(u.signOf(va) == 0 && u.signOf(vb) == 0); ++real;
      double ud = u.toDouble(), nd = 0, dd = 0;
      for (size_t i = e.num.c.size(); i-- > 0;) nd = nd * ud + e.num.c[i].toDouble();
      for (size_t i = e.den.c.size(); i-- > 0;) dd = dd * ud + e.den.c[i].toDouble();
      double vd = nd / dd;
      CHECK(near(ud * ud + vd * vd, 4, 1e-9) && std::fabs(3 * vd * vd + (ud + 1) * vd + ud * ud - ud - 5) < 1e-8);
    }
    CHECK(real >= 2);
  }
}

static void testConicConic() {
  const double PI = std::acos(-1.0);
  std::printf("[numbers of higher degree in one field; common points of two conics]\n");
  auto circle = [](long long a, long long b, long long r2) { return Quad2{{q(1), q(0), q(1), q(-2 * a), q(-2 * b), q(a * a + b * b - r2)}}; };
  auto ellipse = [](long long a, long long b, long long p, long long r) {  // (u-a)^2/p + (v-b)^2/r = 1
    return Quad2{{q(r), q(0), q(p), q(-2 * a * r), q(-2 * b * p), q(a * a * r + b * b * p - p * r)}};
  };
  auto onBoth = [](const Quad2& A, const Quad2& B, const ConicPair& cp) { bool ok = true; for (auto& pt : cp.pts) ok = ok && evalQuad(A, pt).sign() == 0 && evalQuad(B, pt).sign() == 0; return ok; };
  {  // two circles: two points on the line u + v = 1
    Quad2 A = circle(0, 0, 4), B = circle(1, 1, 4); ConicPair cp = conicConic(A, B);
    CHECK(!cp.overlap && cp.pts.size() == 2 && onBoth(A, B, cp));
    for (auto& pt : cp.pts) CHECK(AlgReal::sum(pt.u, pt.v).cmp(q(1)) == 0);
  }
  {  // a circle and an ellipse about the same centre: four points, two for each u (a sheared direction is needed)
    Quad2 A = circle(0, 0, 4), B = ellipse(0, 0, 9, 1); ConicPair cp = conicConic(A, B);
    CHECK(cp.pts.size() == 4 && onBoth(A, B, cp));
    AlgReal s58 = AlgReal::roots(Poly({q(-5, 8), q(0), q(1)}))[1]; int pos = 0, neg = 0;
    for (auto& pt : cp.pts) {
      CHECK(AlgReal::times(pt.u, pt.u).cmp(q(27, 8)) == 0 && AlgReal::times(pt.v, pt.v).cmp(q(5, 8)) == 0);
      int c1 = AlgReal::cmp(pt.v, s58), c2 = AlgReal::cmp(pt.v, s58.affine(q(0), q(-1)));  // against an independently built sqrt(5/8)
      CHECK((c1 == 0) != (c2 == 0)); pos += c1 == 0; neg += c2 == 0;
      CHECK(near(pt.u.toDouble() * pt.u.toDouble(), 27.0 / 8, 1e-12) && near(pt.v.toDouble() * pt.v.toDouble(), 5.0 / 8, 1e-12));
    }
    CHECK(pos == 2 && neg == 2);
    for (size_t i = 0; i < 4; ++i) for (size_t j = i + 1; j < 4; ++j) CHECK(AlgReal::cmp(cp.pts[i].u, cp.pts[j].u) != 0 || AlgReal::cmp(cp.pts[i].v, cp.pts[j].v) != 0);
  }
  {  // touching, disjoint, identical
    ConicPair t = conicConic(circle(0, 0, 1), circle(2, 0, 1));
    CHECK(t.pts.size() == 1 && t.pts[0].u.cmp(q(1)) == 0 && t.pts[0].v.cmp(q(0)) == 0);
    CHECK(conicConic(circle(0, 0, 1), circle(5, 0, 1)).pts.empty() && conicConic(circle(0, 0, 1), circle(0, 0, 4)).pts.empty());
    CHECK(conicConic(circle(1, 2, 3), circle(1, 2, 3)).overlap);
    ConicPair in = conicConic(circle(0, 0, 4), ellipse(0, 0, 4, 1));  // an ellipse touching the circle from inside at (+-2, 0)
    CHECK(in.pts.size() == 2 && onBoth(circle(0, 0, 4), ellipse(0, 0, 4, 1), in));
  }
  {  // random pairs of ellipses: every point lies exactly on both, and the number agrees with a numerical count
    std::mt19937 rng(4242); std::uniform_int_distribution<int> ce(-1, 1), ax(1, 9), sh(-2, 2); int total = 0, four = 0;
    for (int it = 0; it < 120; ++it) {
      Quad2 A = ellipse(ce(rng), ce(rng), ax(rng), ax(rng)), B = ellipse(ce(rng), ce(rng), ax(rng), ax(rng));
      int k = sh(rng); B.c[1] = q(k) * (B.c[0] < B.c[2] ? B.c[0] : B.c[2]) * q(1, 2);  // turn B a little (stays an ellipse: |c1| <= min, so c1^2 < 4 c0 c2)
      ConicPair cp = conicConic(A, B);
      if (cp.overlap) continue;
      CHECK(onBoth(A, B, cp));
      // numerical count: walk around A and count the sign changes of B
      double a0 = -A.c[3].toDouble() / (2 * A.c[0].toDouble()), b0 = -A.c[4].toDouble() / (2 * A.c[2].toDouble());
      double k0 = A.c[0].toDouble() * a0 * a0 + A.c[2].toDouble() * b0 * b0 - A.c[5].toDouble(), ru = std::sqrt(k0 / A.c[0].toDouble()), rv = std::sqrt(k0 / A.c[2].toDouble());
      auto fB = [&](double t) { double u = a0 + ru * std::cos(t), v = b0 + rv * std::sin(t); return B.c[0].toDouble() * u * u + B.c[1].toDouble() * u * v + B.c[2].toDouble() * v * v + B.c[3].toDouble() * u + B.c[4].toDouble() * v + B.c[5].toDouble(); };
      // (values within rounding of zero are skipped: where the curves touch, B keeps its sign along A, and the walk would
      // count the noise as crossings - found on libc++, whose random stream gives two concentric ellipses touching twice)
      std::vector<double> val; const int N = 20000; double minAbs = 1e300, scale = 0;
      for (int i = 0; i <= N; ++i) { val.push_back(fB(2 * PI * i / N)); minAbs = std::min(minAbs, std::fabs(val.back())); scale = std::max(scale, std::fabs(val.back())); }
      int changes = 0, prevSign = 0, firstSign = 0;
      for (double cur : val) { if (std::fabs(cur) <= 1e-9 * scale) continue; const int sg = cur > 0 ? 1 : -1; if (prevSign && sg != prevSign) ++changes; if (!firstSign) firstSign = sg; prevSign = sg; }
      bool tangentLike = (int)cp.pts.size() > changes && minAbs < 1e-6;  // a touching pair is seen by the exact solver, not by the walk
      CHECK((int)cp.pts.size() == changes || tangentLike);
      total += (int)cp.pts.size(); four += cp.pts.size() == 4;
      for (auto& pt : cp.pts) CHECK(std::fabs(fB(std::atan2((pt.v.toDouble() - b0) / rv, (pt.u.toDouble() - a0) / ru))) < 1e-7);
    }
    std::printf("  %d common points in 120 random pairs, %d pairs with four\n", total, four);
    CHECK(total > 100 && four > 5);
  }
}

// ---- three quadrics through one point: all coordinates on one algebraic number of degree up to eight
static void testRulingTriple() {
  std::printf("[three surfaces through one point, on the rulings of a cylinder]\n");
  V3 O(q(0), q(0), q(0)), X(q(1), q(0), q(0)), Y(q(0), q(1), q(0)), Z(q(0), q(0), q(1));
  auto check = [&](const std::vector<RulingPoint>& pts, const HForm& f2, const HForm& f3, const Q& gu, const Q& gv, const Q& K) {
    bool ok = true;
    for (const RulingPoint& p : pts) {
      for (const HForm* f : {&f2, &f3}) {
        AlgReal bb = AlgReal::combine(f->b[0], f->b[1], p.u, f->b[2], p.v, Q(0), p.u), uu = AlgReal::times(p.u, p.u), uv = AlgReal::times(p.u, p.v), vv = AlgReal::times(p.v, p.v);
        AlgReal cc = AlgReal::combine(Q(0), Q(1), AlgReal::combine(f->c[5], f->c[0], uu, f->c[1], uv, f->c[2], vv), f->c[3], p.u, f->c[4], p.v);
        ok = ok && AlgReal::combine(Q(0), f->A, AlgReal::times(p.h, p.h), Q(2), AlgReal::times(bb, p.h), Q(1), cc).sign() == 0;
      }
      ok = ok && AlgReal::combine(Q(0) - K, gu, AlgReal::times(p.u, p.u), gv, AlgReal::times(p.v, p.v), Q(0), p.u).sign() == 0;
    }
    return ok;
  };
  {  // three cylinders along x, y, z through one point (the symmetric case): x^2 + y^2 = 1, y^2 + z^2 = 2, x^2 + z^2 = 3/2
    HForm f2 = hformQuadric(O, X, Y, Z, O, &X, q(2)), f3 = hformQuadric(O, X, Y, Z, O, &Y, q(3, 2));
    auto pts = rulingTriple(q(1), q(1), q(1), f2, f3);
    CHECK(pts.size() == 8 && check(pts, f2, f3, q(1), q(1), q(1)));
    int cnt = 0; for (auto& p : pts) cnt += AlgReal::times(p.u, p.u).cmp(q(1, 4)) == 0 && AlgReal::times(p.v, p.v).cmp(q(3, 4)) == 0 && AlgReal::times(p.h, p.h).cmp(q(5, 4)) == 0;
    CHECK(cnt == 8);  // (+-1/2, +-sqrt(3)/2, +-sqrt(5)/2)
    // too thin to reach: no common point; a sphere and two cylinders through its centre
    CHECK(rulingTriple(q(1), q(1), q(1), hformQuadric(O, X, Y, Z, O, &X, q(1, 9)), f3).empty());
    HForm s3 = hformQuadric(O, X, Y, Z, O, nullptr, q(2));  // x^2 + y^2 + z^2 = 2 -> z^2 = 1, then y^2 + 1 = 3/2
    auto ps = rulingTriple(q(1), q(1), q(1), hformQuadric(O, X, Y, Z, O, &X, q(3, 2)), s3);
    CHECK(ps.size() == 8 && check(ps, hformQuadric(O, X, Y, Z, O, &X, q(3, 2)), s3, q(1), q(1), q(1)));
  }
  // random cylinders and spheres against a numerical count: sign changes of the resultant along the circle
  std::mt19937 rng(4242); std::uniform_int_distribution<int> num(-4, 4), den(1, 3), rr(1, 6);
  int total = 0, with8 = 0, done = 0;
  for (int it = 0; it < 80; ++it) {
    V3 a(q(num(rng)), q(num(rng)), q(num(rng))); if (isZero(a)) continue;
    int m = 0; for (int i = 1; i < 3; ++i) if (std::fabs(a[i].toDouble()) < std::fabs(a[m].toDouble())) m = i;
    V3 e1 = cross(a, V3(q(m == 0), q(m == 1), q(m == 2))), e2 = cross(a, e1), c(q(num(rng), 2), q(num(rng), 2), q(num(rng), 2));
    Q r2 = q(rr(rng), 2), gu = dot(e1, e1), gv = dot(e2, e2);
    HForm f[2]; bool bad = false;
    for (int k = 0; k < 2; ++k) {
      V3 oc = c + V3(q(num(rng), 4 * den(rng)), q(num(rng), 4 * den(rng)), q(num(rng), 4 * den(rng))), oa(q(num(rng)), q(num(rng)), q(num(rng))); Q orr = q(rr(rng) + 2, 2);
      bool sphere = (it + k) % 3 == 0;
      if (!sphere && isZero(cross(oa, a))) bad = true;
      f[k] = sphere ? hformQuadric(c, e1, e2, a, oc, nullptr, orr) : hformQuadric(c, e1, e2, a, oc, &oa, orr * dot(oa, oa));
    }
    if (bad) continue;
    std::vector<RulingPoint> pts;
    try { pts = rulingTriple(gu, gv, r2, f[0], f[1]); } catch (const std::exception& e) { std::printf("  it=%d: %s\n", it, e.what()); CHECK(false); continue; }
    CHECK(check(pts, f[0], f[1], gu, gv, r2));
    // numerically: u = R cos / sqrt(gu), v = R sin / sqrt(gv)
    auto resAt = [&](double th) {
      double u = std::sqrt(r2.toDouble() / gu.toDouble()) * std::cos(th), v = std::sqrt(r2.toDouble() / gv.toDouble()) * std::sin(th), A[2], B[2], C[2];
      for (int k = 0; k < 2; ++k) { A[k] = f[k].A.toDouble(); B[k] = f[k].b[0].toDouble() + f[k].b[1].toDouble() * u + f[k].b[2].toDouble() * v;
        C[k] = f[k].c[0].toDouble() * u * u + f[k].c[1].toDouble() * u * v + f[k].c[2].toDouble() * v * v + f[k].c[3].toDouble() * u + f[k].c[4].toDouble() * v + f[k].c[5].toDouble(); }
      double N = A[0] * C[1] - A[1] * C[0], M = A[0] * B[1] - A[1] * B[0], S = B[0] * C[1] - B[1] * C[0];
      return N * N - 4 * M * S;
    };
    int changes = 0; const int STEPS = 40000; double prev = resAt(0), minAbs = 1e300, scale = 0;
    for (int i = 1; i <= STEPS; ++i) { double cur = resAt(2 * std::acos(-1.0) * i / STEPS); changes += (prev < 0) != (cur < 0); scale = std::max(scale, std::fabs(cur)); prev = cur; }
    (void)minAbs;
    // (a resultant that touches zero without changing sign would be a tangential contact: not expected for random input)
    CHECK((int)pts.size() == changes);
    total += (int)pts.size(); with8 += pts.size() == 8; ++done;
  }
  std::printf("  %d random triples, %d common points in all (%d triples with all eight real)\n", done, total, with8);
  // (whether a random triple has all eight points real depends on the standard library's random stream: 0 of 80 with
  // libc++. The case of eight is the known example above.)
  CHECK(done > 40 && total > 100);
}

// ---- cone: plane sections, line intersections, the ordering of rulings (the algebra for the next surface type)
static AlgReal sectionValue(const ConeSection& x, const AlgReal& s, const AlgReal& t) {  // zero exactly on the curve
  AlgReal ss = AlgReal::times(s, s), tt = AlgReal::times(t, t);
  if (x.type == SectionType::Parabola) return AlgReal::combine(Q(0), Q(1), tt, Q(0) - x.p, s, Q(0), s);
  return AlgReal::combine(Q(-1), Q(1) / x.a2, ss, (x.type == SectionType::Hyperbola ? Q(-1) : Q(1)) / x.b2, tt, Q(0), ss);
}
static void testCone() {
  std::printf("[cone: plane sections and rulings]\n");
  V3 O(q(0), q(0), q(0));
  Cone c{O, V3(q(0), q(0), q(1)), q(1)};  // x^2 + y^2 = z^2
  auto sec = [&](const Cone& cc, long long nx, long long ny, long long nz, Q d) { return planeCone(Plane{V3(q(nx), q(ny), q(nz)), d}, cc); };
  {  // known sections of the 90-degree cone
    ConeSection s1 = sec(c, 0, 0, 1, q(2));     // z = 2: circle of radius 2
    CHECK(s1.type == SectionType::Circle && s1.conic.type == ConicType::Circle && s1.conic.semiMinor2 == q(4) && s1.conic.semiMajor2 == q(4) && isZero(s1.o - V3(q(0), q(0), q(2))));
    ConeSection s2 = sec(c, 1, 0, 2, q(2));     // x + 2z = 2: ellipse through (-2,0,2) and (2/3,0,2/3)
    CHECK(s2.type == SectionType::Ellipse && isZero(s2.o - V3(q(-2, 3), q(0), q(4, 3))) && s2.conic.semiMajor2 == q(80, 9) / q(4) && s2.conic.semiMinor2 == q(4, 3));
    ConeSection s3 = sec(c, 1, 0, 1, q(2));     // x + z = 2: parabola with vertex (1,0,1): y^2 = 4 - 4x
    CHECK(s3.type == SectionType::Parabola && isZero(s3.o - V3(q(1), q(0), q(1))) && sectionAsymptotes(s3, c).empty());
    ConeSection s4 = sec(c, 1, 0, 0, q(3));     // x = 3: hyperbola z^2 - y^2 = 9
    CHECK(s4.type == SectionType::Hyperbola && isZero(s4.o - V3(q(3), q(0), q(0))) && s4.a2 * dot(s4.w, s4.w) == q(9) && s4.b2 * dot(s4.u, s4.u) == q(9) && sectionAsymptotes(s4, c).size() == 2);
    CHECK(sec(c, 0, 0, 1, q(0)).type == SectionType::Point && sec(c, 1, 0, 3, q(0)).type == SectionType::Point);  // through the apex, missing the rest
    ConeSection s5 = sec(c, 1, 0, 1, q(0));     // x + z = 0 touches along the ruling (1,0,-1)
    CHECK(s5.type == SectionType::Ruling && isZero(cross(s5.w, V3(q(1), q(0), q(-1)))) && coneForm(c, s5.w).sign() == 0);
    ConeSection s6 = sec(c, 1, 0, 0, q(0));     // x = 0: the rulings y = +-z
    CHECK(s6.type == SectionType::TwoRulings && isZero(s6.o) && AlgReal::cmp(AlgReal::times(s6.slope, s6.slope), AlgReal(dot(s6.w, s6.w) / dot(s6.u, s6.u))) == 0);
    CHECK(coneSide(c, V3(q(0), q(0), q(1))) < 0 && coneSide(c, V3(q(0), q(0), q(-5))) < 0 && coneSide(c, V3(q(1), q(0), q(0))) > 0 && coneSide(c, V3(q(3), q(4), q(5))) == 0 && coneSide(c, O) == 0);
    CHECK(lineCone(c, V3(q(0), q(0), q(1)), V3(q(1), q(0), q(0))).size() == 2 && lineCone(c, V3(q(1), q(0), q(0)), V3(q(0), q(1), q(0))).empty() && lineCone(c, V3(q(0), q(0), q(1)), V3(q(1), q(0), q(1))).size() == 1);  // the last one is parallel to a ruling
    CHECK(lineConePoly(c, V3(q(3), q(4), q(5)), V3(q(3), q(4), q(5))).deg() < 0 && lineCone(c, O + V3(q(1), q(1), q(0)), V3(q(1), q(-1), q(0))).size() == 0 && lineCone(c, V3(q(1), q(0), q(1)), V3(q(0), q(1), q(0))).size() == 1);  // a ruling; a miss; a tangent line
  }
  // random cones and planes in rotated frames, against two independent checks:
  //  (1) the type from the angles, in floating point (when the configuration is not within 1e-6 of a change of type),
  //  (2) points of the section found another way - random lines in the plane cut with the cone - satisfy the reported equation exactly.
  std::mt19937 rng(777); std::uniform_int_distribution<int> num(-6, 6), den(1, 5), kk(1, 9);
  int types[7] = {0, 0, 0, 0, 0, 0, 0}, pts = 0, exact = 0;
  for (int it = 0; it < 600; ++it) {
    Mat M = it % 3 == 0 ? identity() : rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    auto mv = [&](const V3& x) { V3 o; for (int r = 0; r < 3; ++r) o[r] = M[r][0] * x[0] + M[r][1] * x[1] + M[r][2] * x[2]; return o; };
    Q tn = q(kk(rng), den(rng));  // the tangent of the half angle is rational here, so the cone has rational rulings
    Cone cn{V3(q(num(rng), 2), q(num(rng), 2), q(num(rng), 2)), mv(V3(q(0), q(0), q(1 + it % 3))), tn * tn};
    Plane pl;
    const int mode = it % 6;
    if (mode < 3) {  // a plane in general position
      pl.n = V3(q(num(rng)), q(num(rng)), q(num(rng))); if (isZero(pl.n)) pl.n = V3(q(1), q(2), q(3));
      pl.d = mode == 0 ? dot(pl.n, cn.v) : q(num(rng), den(rng));
    } else {  // exactly degenerate: at a right angle to the axis, or parallel to a rational ruling (touching the cone along it when through the apex)
      // a ruling: tn * (cos, sin) + axis with a rational point (cos, sin) of the unit circle
      Q tpar = q(num(rng), den(rng)), cs = (q(1) - tpar * tpar) / (q(1) + tpar * tpar), sn = q(2) * tpar / (q(1) + tpar * tpar);
      V3 r = mv(V3(tn * cs, tn * sn, q(1)));
      if (mode == 3) pl.n = cn.a * q(1 + it % 4);
      else { V3 gr; for (int i = 0; i < 3; ++i) { V3 e(q(i == 0), q(i == 1), q(i == 2)); gr[i] = coneBilinear(cn, r, e); } pl.n = gr; CHECK(coneForm(cn, r).sign() == 0); }
      pl.d = mode == 5 ? dot(pl.n, cn.v) : dot(pl.n, cn.v) + q(1 + kk(rng), den(rng));
      ++exact;
    }
    ConeSection x = planeCone(pl, cn); ++types[(int)x.type];
    // (1) the type
    double an[3], aa[3], la = 0, ln = 0, dn = 0; for (int i = 0; i < 3; ++i) { an[i] = pl.n[i].toDouble(); aa[i] = cn.a[i].toDouble(); la += aa[i] * aa[i]; ln += an[i] * an[i]; dn += an[i] * aa[i]; }
    const double phi = std::asin(std::min(1.0, std::fabs(dn) / std::sqrt(la * ln))), theta = std::atan(tn.toDouble());  // plane against the axis; half angle
    const bool through = (pl.d - dot(pl.n, cn.v)).sign() == 0;
    if (mode == 3) CHECK(x.type == (through ? SectionType::Point : SectionType::Circle));
    else if (mode >= 4) CHECK(x.type == (through ? SectionType::Ruling : SectionType::Parabola));
    else if (std::fabs(phi - theta) > 1e-6 && std::fabs(phi - std::acos(-1.0) / 2) > 1e-6)
      CHECK(x.type == (phi > theta ? (through ? SectionType::Point : SectionType::Ellipse) : (through ? SectionType::TwoRulings : SectionType::Hyperbola)));
    // the frame lies in the plane, o is on it, and the numbers have the right signs
    CHECK(dot(pl.n, x.u).sign() == 0 && dot(pl.n, x.w).sign() == 0 && dot(x.u, x.w).sign() == 0 && dot(pl.n, x.o) == pl.d);
    if (x.type == SectionType::Circle || x.type == SectionType::Ellipse || x.type == SectionType::Hyperbola) CHECK(x.a2.sign() > 0 && x.b2.sign() > 0);
    if (x.type == SectionType::Hyperbola) {  // one branch on each nappe; the asymptote directions lie on the cone
      V3 v1 = x.o - cn.v;  // the centre; the vertices are o +- sqrt(a2) w
      CHECK(coneSide(cn, x.o) > 0);
      auto as = sectionAsymptotes(x, cn); CHECK(as.size() == 2 && AlgReal::cmp(as[0], as[1].affine(Q(0), Q(-1))) == 0);
      (void)v1;
    }
    if (x.type == SectionType::Parabola) CHECK(x.p.sign() != 0 && coneSide(cn, x.o) == 0 && coneForm(cn, x.w).sign() == 0);
    if (x.type == SectionType::Ruling) CHECK(coneForm(cn, x.w).sign() == 0 && isZero(x.o - cn.v));
    if (x.type == SectionType::TwoRulings) {  // E(w + slope u) = E(w) + slope^2 E(u) = 0
      AlgReal e = AlgReal::times(x.slope, x.slope).affine(coneForm(cn, x.w), coneForm(cn, x.u)); CHECK(e.sign() == 0 && x.slope.sign() > 0);
    }
    // (2) points on the section from random lines in the plane
    if (x.type == SectionType::Point || x.type == SectionType::Ruling || x.type == SectionType::TwoRulings) continue;
    for (int j = 0; j < 4; ++j) {
      Q s0 = q(num(rng), den(rng)), t0 = q(num(rng), den(rng)), ds = q(num(rng)), dt = q(1 + kk(rng) % 4);
      V3 p0 = x.o + x.w * s0 + x.u * t0, d = x.w * ds + x.u * dt;
      Poly f = lineConePoly(cn, p0, d);
      std::vector<AlgReal> rs = AlgReal::roots(f);
      // the same count from the section's own equation, restricted to the line (s, t) = (s0 + r ds, t0 + r dt)
      Poly S({s0, ds}), T({t0, dt}), g = x.type == SectionType::Parabola ? T * T + scaled(S, Q(0) - x.p) : scaled(S * S, Q(1) / x.a2) + scaled(T * T, (x.type == SectionType::Hyperbola ? Q(-1) : Q(1)) / x.b2) + Poly({Q(-1)});
      CHECK(AlgReal::roots(g).size() == rs.size());
      for (AlgReal& r : rs) {
        AlgReal sv = r.affine(s0, ds), tv = r.affine(t0, dt);
        CHECK(sectionValue(x, sv, tv).sign() == 0); ++pts;
        if (x.type == SectionType::Circle || x.type == SectionType::Ellipse) {  // and the form shared with cylinders and spheres: x^2/alpha + y^2/beta = 1
          const Conic& k = x.conic; AlgReal xx = tv.affine(Q(0), dot(k.u, k.u)), yy = sv.affine(Q(0), dot(k.w, k.w));
          CHECK(AlgReal::combine(Q(-1), Q(1) / k.alpha, AlgReal::times(xx, xx), Q(1) / k.beta, AlgReal::times(yy, yy), Q(0), xx).sign() == 0);
        }
        // the ruling through the point: its point on the reference plane lies on the cone, on that plane, and in line with the apex
        std::array<AlgReal, 3> X, Y; for (int i = 0; i < 3; ++i) X[i] = r.affine(p0[i], d[i]);
        Y = coneRulingPoint(cn, X);
        AlgReal ya = AlgReal::combine(Q(0) - dot(cn.v, cn.a), cn.a[0], Y[0], cn.a[1], Y[1], cn.a[2], Y[2]);
        CHECK(ya.cmp(dot(cn.a, cn.a)) == 0);
        AlgReal w[3], e = AlgReal(Q(0)); for (int i = 0; i < 3; ++i) w[i] = Y[i].affine(Q(0) - cn.v[i], Q(1));
        AlgReal ww = AlgReal::combine(Q(0), Q(1), AlgReal::times(w[0], w[0]), Q(1), AlgReal::times(w[1], w[1]), Q(1), AlgReal::times(w[2], w[2]));
        CHECK(ww.cmp((Q(1) + cn.k) * dot(cn.a, cn.a)) == 0);  // |Y - v|^2 = (1 + k) a.a: on the cone, given the plane
        for (int i = 0; i < 3; ++i) { int i1 = (i + 1) % 3, i2 = (i + 2) % 3;
          AlgReal cr = AlgReal::combine(Q(0), Q(1), AlgReal::times(w[i1], X[i2].affine(Q(0) - cn.v[i2], Q(1))), Q(-1), AlgReal::times(w[i2], X[i1].affine(Q(0) - cn.v[i1], Q(1))), Q(0), w[i1]);
          CHECK(cr.sign() == 0); }
      }
    }
  }
  std::printf("  600 random cones and planes (%d exactly degenerate): point %d, ruling %d, two rulings %d, circle %d, ellipse %d, parabola %d, hyperbola %d; %d section points verified exactly\n",
              exact, types[0], types[1], types[2], types[3], types[4], types[5], types[6], pts);
  CHECK(types[0] > 0 && types[1] > 0 && types[2] > 0 && types[3] > 0 && types[4] > 0 && types[5] > 0 && types[6] > 0 && pts > 1000);
}

// Comparing algebraic numbers that are equal, or that share a factor without being equal (AlgReal::cmp, exact path).
// Numbers that are polynomials in a root (coordinates of points computed through a chart), compared with numbers
// from another field: only one side is brought to its own polynomial.
static void testCmpGeneral() {
  std::printf("[comparison of polynomials in a root with numbers of another field]\n");
  AlgReal r4 = AlgReal::roots(P({-2, 0, 0, 0, 1}))[1], r8 = AlgReal::roots(P({-2, 0, 0, 0, 0, 0, 0, 0, 1}))[1];  // 2^(1/4), 2^(1/8)
  AlgReal s2 = AlgReal::roots(P({-2, 0, 1}))[1];
  const AlgReal a = r4.apply(P({0, 0, 1})), b = r8.apply(P({0, 0, 0, 0, 1})), c = r8.apply(P({1, 0, 0, 0, 1, 0, 1}));  // sqrt 2, sqrt 2, 1 + sqrt 2 + 2^(3/4)
  bool ok = true;
  for (int i = 0; i < 50; ++i) ok = ok && AlgReal::cmp(a, s2) == 0 && AlgReal::cmp(s2, a) == 0 && AlgReal::cmp(a, b) == 0 && AlgReal::cmp(b, a) == 0;
  CHECK(ok);
  const AlgReal d = r4.apply(P({1, 0, 1, 1}));  // 1 + sqrt 2 + 2^(3/4), in the other field
  CHECK(AlgReal::cmp(c, d) == 0 && AlgReal::cmp(d, c) == 0);
  // nearly equal: sqrt(2) against a root of x^2 - 2 - 10^-30, and against the general number shifted by 10^-30
  Q eps(BigInt(1), BigInt(10)); { Q e(1); for (int i = 0; i < 30; ++i) e = e * eps; eps = e; }
  AlgReal near2 = AlgReal::roots(Poly({Q(-2) - eps, Q(0), Q(1)}))[1];
  CHECK(AlgReal::cmp(a, near2) < 0 && AlgReal::cmp(near2, b) > 0);
  CHECK(AlgReal::cmp(c, d.affine(eps, Q(1))) < 0 && AlgReal::cmp(d.affine(Q(0) - eps, Q(1)), c) < 0);
  CHECK(AlgReal::cmp(a, c) < 0 && AlgReal::cmp(c, s2) > 0);
}
static void testCmpEqual() {
  std::printf("[comparison of equal algebraic numbers]\n");
  // known: sqrt(2) as a root of three different polynomials; compared many times, the intervals must stay coarse
  auto a = AlgReal::roots(P({-2, 0, 1})), b = AlgReal::roots(P({-2, 0, 1}) * P({-3, 0, 1})), c = AlgReal::roots(P({-2, 0, 1}) * P({-1, -1, 0, 0, 0, 1}));
  bool ok = true;
  for (int i = 0; i < 400; ++i) ok = ok && AlgReal::cmp(a[1], b[2]) == 0 && AlgReal::cmp(b[2], c[2]) == 0 && AlgReal::cmp(c[2], a[1]) == 0 && AlgReal::cmp(b[1], a[0]) == 0;
  CHECK(ok);
  CHECK(a[1].hi().d.limbs() <= 8 && b[2].hi().d.limbs() <= 8 && c[2].hi().d.limbs() <= 8);  // 1200 comparisons each: no shrinking
  // degenerate: the polynomials share a factor, the numbers are different roots of it, or roots of different factors
  CHECK(AlgReal::cmp(a[0], b[2]) < 0 && AlgReal::cmp(b[2], a[0]) > 0 && AlgReal::cmp(b[3], c[2]) > 0 && AlgReal::cmp(c[1], b[3]) < 0);
  // near but different: sqrt(2) against the roots of x^2 - 2 - 10^-k (shares no factor) and of (x^2 - 2)(x^2 - 2 - 10^-k)
  for (int k = 6; k <= 30; k += 6) {
    Q e(BigInt(1), BigInt(1)); for (int i = 0; i < k; ++i) e = e * q(1, 10);
    Poly near2({Q(-2) - e, Q(0), Q(1)});
    auto n = AlgReal::roots(near2), m = AlgReal::roots(P({-2, 0, 1}) * near2);
    CHECK(AlgReal::cmp(a[1], n[1]) < 0 && AlgReal::cmp(n[0], a[0]) < 0);
    CHECK(m.size() == 4 && AlgReal::cmp(m[2], a[1]) == 0 && AlgReal::cmp(m[3], a[1]) > 0 && AlgReal::cmp(m[3], n[1]) == 0 && AlgReal::cmp(m[2], n[1]) < 0 && AlgReal::cmp(m[1], n[0]) > 0);
  }
  // random, with an independent referee: the roots of f*g and of f*h against the roots of f*g*h (one polynomial, where
  // the order of the roots is the order of isolation and equal roots are one root)
  std::mt19937 rng(20261129);
  auto rnd = [&](int deg) { std::vector<Q> cf; for (int i = 0; i <= deg; ++i) cf.push_back(q((long long)(rng() % 7) - 3)); if (cf.back().sign() == 0) cf.back() = q(1); return Poly(cf); };
  int pairs = 0, equal = 0, bad = 0;
  for (int it = 0; it < 60; ++it) {
    Poly f = rnd(2 + it % 3), g = rnd(1 + it % 3), h = rnd(2);
    auto all = AlgReal::roots(f * g * h), x = AlgReal::roots(f * g), y = AlgReal::roots(f * h);
    auto where = [&](const AlgReal& r) { int at = -1; for (size_t i = 0; i < all.size(); ++i) if (AlgReal::cmp(r, all[i]) == 0) { if (at >= 0) ++bad; at = (int)i; } if (at < 0) ++bad; return at; };
    std::vector<int> ix, iy; for (auto& r : x) ix.push_back(where(r)); for (auto& r : y) iy.push_back(where(r));
    for (int rep = 0; rep < 3; ++rep) for (size_t i = 0; i < x.size(); ++i) for (size_t j = 0; j < y.size(); ++j) {
      int c1 = AlgReal::cmp(x[i], y[j]), want = ix[i] < iy[j] ? -1 : ix[i] > iy[j] ? 1 : 0;
      ++pairs; equal += want == 0; if (c1 != want || AlgReal::cmp(y[j], x[i]) != -want) ++bad;
    }
  }
  std::printf("  %d random pairs (%d equal), %d wrong\n", pairs, equal, bad);
  CHECK(bad == 0 && equal > 100 && pairs > 1000);
}

// The resultant in integers (ipoly::resultant, behind detail::resultantQ) against known answers, degenerate pairs and
// two independent referees: the remainders in fractions it replaced (resultantQEuclid), and the product of the
// differences of the roots for polynomials built from their roots.
static void testResultant() {
  std::printf("[the resultant in integers]\n");
  using detail::resultantQ; using detail::resultantQEuclid;
  // known answers: res(x^2 - 2, x - 1) = f(1) = -1, either way round (an even product of degrees); res(ax + b, cx + d) = ad - bc
  CHECK(resultantQ(P({-2, 0, 1}), P({-1, 1})) == q(-1) && resultantQ(P({-1, 1}), P({-2, 0, 1})) == q(-1));
  CHECK(resultantQ(P({5, 3}), P({7, 2})) == q(3 * 7 - 5 * 2));
  // the discriminant of a x^2 + b x + c: res(f, f') = -a (b^2 - 4ac)
  CHECK(resultantQ(P({3, 5, 2}), derivative(P({3, 5, 2}))) == q(-2 * (25 - 24)));
  // res(x^3 - 1, x^2 + x + 1) = 0 (a common factor), and with a constant: c^deg
  CHECK(resultantQ(P({-1, 0, 0, 1}), P({1, 1, 1})) == q(0) && resultantQ(P({1, 1, 1}), P({-1, 0, 0, 1})) == q(0));
  CHECK(resultantQ(P({-1, 0, 0, 1}), P({7})) == q(343) && resultantQ(P({7}), P({-1, 0, 0, 1})) == q(343) && resultantQ(P({7}), P({-3})) == q(1));
  CHECK(resultantQ(Poly(), P({1, 1})) == q(0) && resultantQ(P({1, 1}), Poly()) == q(0));
  // both of odd degree: the other way round changes the sign; x^3 and x + 1: (0 + 1)^3 = 1, and (-1)^3 = -1
  CHECK(resultantQ(P({0, 0, 0, 1}), P({1, 1})) == q(1) && resultantQ(P({1, 1}), P({0, 0, 0, 1})) == q(-1));
  std::mt19937 rng(20261205);
  auto pick = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); };  // (the same on every compiler: no std distribution)
  auto randPoly = [&](int d, bool fractions) { std::vector<Q> c; for (int i = 0; i <= d; ++i) c.push_back(q(pick(-9, 9), fractions ? pick(1, 7) : 1)); if (c.back().sign() == 0) c.back() = q(1, fractions ? pick(1, 7) : 1); return Poly(c); };
  // against the remainders in fractions: every pair of degrees 0..8, integers and fractions, with gaps in the degrees (zero coefficients are common in -9..9)
  int same = 0, all = 0, zeros = 0;
  for (int it = 0; it < 1200; ++it) {
    const Poly a = randPoly(pick(0, 8), it % 2), b = randPoly(pick(0, 8), it % 3 == 0);
    const Q r = resultantQ(a, b), e = resultantQEuclid(a, b); ++all; same += r == e; zeros += r.sign() == 0;
    if (!(r == e)) std::printf("  it=%d: %s against %s\n", it, r.str().c_str(), e.str().c_str());
  }
  CHECK(same == all);
  // with a common factor (the resultant is 0), and a multiple of the polynomial itself
  for (int it = 0; it < 100; ++it) {
    const Poly g = randPoly(1 + it % 3, it % 2), a = g * randPoly(pick(0, 8), false), b = g * randPoly(pick(0, 8), it % 4 == 0);
    CHECK(resultantQ(a, b).sign() == 0 && resultantQ(a, scaled(a, q(3, 7))).sign() == 0);
  }
  // from the roots: res(prod (x - a_i), prod (x - b_j)) = prod (a_i - b_j); scaled by s and t: times s^deg(b) t^deg(a)
  for (int it = 0; it < 200; ++it) {
    const int na = 1 + it % 6, nb = 1 + (it / 6) % 6; std::vector<Q> ra, rb; Poly a({q(1)}), b({q(1)});
    for (int i = 0; i < na; ++i) { ra.push_back(q(pick(-6, 6), pick(1, 7))); a = a * Poly({Q(0) - ra.back(), q(1)}); }
    for (int i = 0; i < nb; ++i) { rb.push_back(q(pick(-6, 6), pick(1, 7))); b = b * Poly({Q(0) - rb.back(), q(1)}); }
    Q want(1); for (const Q& x : ra) for (const Q& y : rb) want = want * (x - y);
    const Q s = q(pick(1, 9) * (it % 2 ? -1 : 1), pick(1, 7)), t = q(3, pick(1, 7)); Q sc(1);
    for (int i = 0; i < nb; ++i) sc = sc * s;
    for (int i = 0; i < na; ++i) sc = sc * t;
    CHECK(resultantQ(a, b) == want && resultantQ(scaled(a, s), scaled(b, t)) == want * sc);
  }
  // long numbers (what the common points of three surfaces of a real file ask for): degree 8 against 7, numerators of 200 bits
  { auto big = [&] { return BigInt((long long)(rng() % 2000000000u) - 1000000000LL) * BigInt((long long)(rng() % 2000000000u) + 1); };
    int longOnes = 0;
    for (int it = 0; it < 6; ++it) {
      std::vector<Q> ca, cb;
      for (int i = 0; i <= 8; ++i) ca.push_back(Q(big() * big() * big() + BigInt(1), BigInt((long long)(rng() % 1000000u) + 1)));
      for (int i = 0; i <= 7; ++i) cb.push_back(Q(big() * big() + BigInt(1), BigInt(1 + it)));
      const Q r = resultantQ(Poly(ca), Poly(cb)); longOnes += r == resultantQEuclid(Poly(ca), Poly(cb)) && r.sign() != 0;
    }
    CHECK(longOnes == 6); }
  std::printf("  %d random pairs agree with the remainders in fractions (%d of them zero)\n", same, zeros);
}

// The common points of three surfaces, remembered (rulingTriple) against computed (rulingTripleCompute): the same
// points in the same order, each coordinate the same number; asked twice, found the second time; a refusal is not kept.
static void testTripleMemo() {
  std::printf("[the common points of three surfaces, remembered]\n");
  V3 O(q(0), q(0), q(0)), X(q(1), q(0), q(0)), Y(q(0), q(1), q(0)), Z(q(0), q(0), q(1));
  auto sameNumbers = [](const std::vector<RulingPoint>& a, const std::vector<RulingPoint>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) if (AlgReal::cmp(a[i].u, b[i].u) != 0 || AlgReal::cmp(a[i].v, b[i].v) != 0 || AlgReal::cmp(a[i].h, b[i].h) != 0) return false;
    return true; };
  TripleMemo& M = tripleMemo(); M.known.clear();
  const unsigned long long asked0 = M.asked, found0 = M.found;
  // known answer: three cylinders along x, y, z - (+-1/2, +-sqrt(3)/2, +-sqrt(5)/2), eight points, the second time from the memory
  { const HForm f2 = hformQuadric(O, X, Y, Z, O, &X, q(2)), f3 = hformQuadric(O, X, Y, Z, O, &Y, q(3, 2));
    const auto a = rulingTriple(q(1), q(1), q(1), f2, f3); CHECK(M.asked == asked0 + 1 && M.found == found0 && M.known.size() == 1);
    const auto b = rulingTriple(q(1), q(1), q(1), f2, f3); CHECK(M.asked == asked0 + 2 && M.found == found0 + 1 && M.known.size() == 1);
    const auto c = rulingTripleCompute(q(1), q(1), q(1), f2, f3);
    CHECK(a.size() == 8 && sameNumbers(a, b) && sameNumbers(a, c));
    int cnt = 0; for (auto& p : b) cnt += AlgReal::times(p.u, p.u).cmp(q(1, 4)) == 0 && AlgReal::times(p.v, p.v).cmp(q(3, 4)) == 0 && AlgReal::times(p.h, p.h).cmp(q(5, 4)) == 0;
    CHECK(cnt == 8);
    // the two forms the other way round are another question (another entry), with as many points
    const auto d = rulingTriple(q(1), q(1), q(1), f3, f2); CHECK(M.known.size() == 2 && d.size() == 8);
    // no common point: the empty answer is remembered too
    const HForm thin = hformQuadric(O, X, Y, Z, O, &X, q(1, 9));
    CHECK(rulingTriple(q(1), q(1), q(1), thin, f3).empty() && rulingTriple(q(1), q(1), q(1), thin, f3).empty() && M.known.size() == 3);
  }
  // degenerate: the same surface twice shares a curve - refused, both times, and nothing is kept
  { const HForm f = hformQuadric(O, X, Y, Z, O, &X, q(2)); const size_t n0 = M.known.size(); int thrown = 0;
    for (int k = 0; k < 2; ++k) { try { rulingTriple(q(1), q(1), q(1), f, f); } catch (const std::runtime_error&) { ++thrown; } }
    CHECK(thrown == 2 && M.known.size() == n0); }
  // random cylinders and spheres (as in testRulingTriple): remembered = computed, also when asked in another order in between
  std::mt19937 rng(4242);
  auto pick = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); };
  struct Ask { Q gu, gv, r2; HForm f[2]; }; std::vector<Ask> asks;
  for (int it = 0; it < 40; ++it) {
    V3 a(q(pick(-4, 4)), q(pick(-4, 4)), q(pick(-4, 4))); if (isZero(a)) continue;
    int m = 0; for (int i = 1; i < 3; ++i) if (std::fabs(a[i].toDouble()) < std::fabs(a[m].toDouble())) m = i;
    V3 e1 = cross(a, V3(q(m == 0), q(m == 1), q(m == 2))), e2 = cross(a, e1), c(q(pick(-4, 4), 2), q(pick(-4, 4), 2), q(pick(-4, 4), 2));
    Ask A; A.r2 = q(pick(1, 6), 2); A.gu = dot(e1, e1); A.gv = dot(e2, e2); bool bad = false;
    for (int k = 0; k < 2; ++k) {
      V3 oc = c + V3(q(pick(-4, 4), 4 * pick(1, 3)), q(pick(-4, 4), 4 * pick(1, 3)), q(pick(-4, 4), 4 * pick(1, 3))), oa(q(pick(-4, 4)), q(pick(-4, 4)), q(pick(-4, 4))); Q orr = q(pick(1, 6) + 2, 2);
      const bool sphere = (it + k) % 3 == 0;
      if (!sphere && isZero(cross(oa, a))) bad = true;
      A.f[k] = sphere ? hformQuadric(c, e1, e2, a, oc, nullptr, orr) : hformQuadric(c, e1, e2, a, oc, &oa, orr * dot(oa, oa));
    }
    if (!bad) asks.push_back(A);
  }
  int agree = 0, points = 0, refusals = 0; const unsigned long long f1 = M.found;
  for (int round = 0; round < 3; ++round) for (size_t i = 0; i < asks.size(); ++i) {
    const Ask& A = asks[round == 1 ? asks.size() - 1 - i : i];
    std::vector<RulingPoint> a, b; bool ta = false, tb = false;
    try { a = rulingTriple(A.gu, A.gv, A.r2, A.f[0], A.f[1]); } catch (const std::runtime_error&) { ta = true; }
    try { b = rulingTripleCompute(A.gu, A.gv, A.r2, A.f[0], A.f[1]); } catch (const std::runtime_error&) { tb = true; }
    agree += ta == tb && sameNumbers(a, b); points += (int)a.size(); refusals += ta;
  }
  CHECK(agree == 3 * (int)asks.size() && points > 0 && M.found - f1 == 2 * asks.size() - 2 * (size_t)(refusals / 3));
  // the bound on the memory: full, it is emptied and filled again (the answers stay right)
  { const HForm f3 = hformQuadric(O, X, Y, Z, O, &Y, q(3, 2)); size_t most = 0; bool shrank = false, prevBig = false;
    for (int k = 0; k < 4200; ++k) { rulingTriple(q(1), q(1), q(1), hformQuadric(O, X, Y, Z, O, &X, q(1, 1000 + k)), f3); most = std::max(most, M.known.size()); if (prevBig && M.known.size() < 100) shrank = true; prevBig = M.known.size() >= 4096; }  // (too thin to reach: no points, quick)
    CHECK(most == 4096 && shrank);
    const HForm f2 = hformQuadric(O, X, Y, Z, O, &X, q(2)); CHECK(sameNumbers(rulingTriple(q(1), q(1), q(1), f2, f3), rulingTripleCompute(q(1), q(1), q(1), f2, f3))); }
  std::printf("  %zu random triples: remembered and computed agree in %d of %d askings (%d points, %d refusals)\n", asks.size(), agree, 3 * (int)asks.size(), points, refusals);
}

int main() {
  try { testAlg(); testCmpEqual(); testCmpGeneral(); testSignOf(); testConicConic(); testRulingTriple(); testResultant(); testTripleMemo(); testCone(); testPlaneCylinder(); testTrimExact(); testTrimRandom(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
