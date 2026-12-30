// tests_nurbs.cpp — NURBS surfaces with rational data and their exact decomposition into rational Bezier patches
// (nurbs.hpp; docs/M5_NURBS.md, N0). Every comparison here is exact (rationals).
#include "geonel/exact/nurbs.hpp"
#include <cstdio>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static bool same(const V3& a, const V3& b) { return a[0] == b[0] && a[1] == b[1] && a[2] == b[2]; }
static bool sameH(const H4& a, const H4& b) { return a[0] == b[0] && a[1] == b[1] && a[2] == b[2] && a[3] == b[3]; }

// ---- polynomials in (s, t) as coefficient tables, for identities that must hold for every parameter
using P2 = std::vector<std::vector<Q>>;
static P2 mul(const P2& a, const P2& b) {
  P2 r(a.size() + b.size() - 1, std::vector<Q>(a[0].size() + b[0].size() - 1));
  for (size_t i = 0; i < a.size(); ++i) for (size_t j = 0; j < a[0].size(); ++j) for (size_t k = 0; k < b.size(); ++k) for (size_t l = 0; l < b[0].size(); ++l) r[i + k][j + l] = r[i + k][j + l] + a[i][j] * b[k][l];
  return r;
}
static P2 add(const P2& a, const P2& b, const Q& fb = Q(1)) {
  P2 r(std::max(a.size(), b.size()), std::vector<Q>(std::max(a[0].size(), b[0].size())));
  for (size_t i = 0; i < a.size(); ++i) for (size_t j = 0; j < a[0].size(); ++j) r[i][j] = r[i][j] + a[i][j];
  for (size_t i = 0; i < b.size(); ++i) for (size_t j = 0; j < b[0].size(); ++j) r[i][j] = r[i][j] + b[i][j] * fb;
  return r;
}
static bool zero(const P2& a) { for (auto& r : a) for (auto& c : r) if (c.sign() != 0) return false; return true; }
static Q evalP(const P2& a, const Q& s, const Q& t) { Q r; for (size_t i = a.size(); i-- > 0;) { Q row; for (size_t j = a[0].size(); j-- > 0;) row = row * t + a[i][j]; r = r * s + row; } return r; }

// ---- exact circles: the quarter circle with rational weights (1, 1, 2), and the full circle as four of them.
// The homogeneous points of each quarter are scaled by 2 against the one before, so that shared points have one weight.
struct Circle { std::vector<Q> knots; std::vector<std::array<Q, 2>> p; std::vector<Q> w; };
static Circle fullCircle(const Q& r) {
  Circle c; c.knots = qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4});
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  for (int i = 0; i < 9; ++i) { c.p.push_back({r * q(X[i]), r * q(Y[i])}); c.w.push_back(q(W[i])); }
  return c;
}
static Circle halfCircle(const Q& r) {  // from (0, -r) over (r, 0) to (0, r): the profile of a sphere about the y axis of the plane
  Circle c; c.knots = qs({0, 0, 0, 1, 1, 2, 2, 2});
  const long long X[5] = {0, 1, 1, 1, 0}, Y[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  for (int i = 0; i < 5; ++i) { c.p.push_back({r * q(X[i]), r * q(Y[i])}); c.w.push_back(q(W[i])); }
  return c;
}
// profile (rho, z) revolved about the z axis: control point (rho x_j, rho y_j, z), weight w_profile * w_circle
static NurbsSurface revolve(const Circle& prof, const Q& shift) {
  Circle c = fullCircle(q(1));
  std::vector<V3> pts; std::vector<Q> w;
  for (size_t i = 0; i < prof.p.size(); ++i) for (size_t j = 0; j < c.p.size(); ++j) {
    const Q rho = prof.p[i][0] + shift;
    pts.push_back(V3(rho * c.p[j][0], rho * c.p[j][1], prof.p[i][1])); w.push_back(prof.w[i] * c.w[j]);
  }
  return NurbsSurface::make(2, 2, prof.knots, c.knots, pts, w);
}
// NOTE: revolving a weighted profile point (rho, z; w) needs rho itself, not w rho, in every circle point; the product of
// the weights is right because the homogeneous point is w_p w_c (rho x, rho y, z).

static void testKnown() {
  std::printf("[known surfaces]\n");
  {  // a bilinear patch is its own Bezier patch
    std::vector<V3> pts = {V3(q(0), q(0), q(0)), V3(q(0), q(1), q(1)), V3(q(1), q(0), q(2)), V3(q(1), q(1), q(5))};
    NurbsSurface s = NurbsSurface::make(1, 1, qs({0, 0, 1, 1}), qs({0, 0, 1, 1}), pts);
    auto ps = s.patches();
    CHECK(ps.size() == 1 && ps[0].h.size() == 4);
    bool ok = ps.size() == 1; for (int i = 0; ok && i < 4; ++i) ok = sameH(ps[0].h[i], s.h[i]);
    CHECK(ok);
    CHECK(same(s.eval(q(1, 2), q(1, 2)), V3(q(1, 2), q(1, 2), q(2))));
  }
  {  // cylinder of radius 3/2: the full circle times a segment. 4 patches; each satisfies x^2 + y^2 = r^2 w^2 identically
    const Q r = q(3, 2); Circle c = fullCircle(r);
    std::vector<V3> pts; std::vector<Q> w;
    for (int i = 0; i < 9; ++i) for (int j = 0; j < 2; ++j) { pts.push_back(V3(c.p[i][0], c.p[i][1], q(j ? 5 : -1))); w.push_back(c.w[i]); }
    NurbsSurface s = NurbsSurface::make(2, 1, c.knots, qs({0, 0, 1, 1}), pts, w);
    auto ps = s.patches();
    CHECK(ps.size() == 4);
    bool ident = true;
    for (auto& p : ps) { auto pw = p.power(); ident = ident && zero(add(add(mul(pw[0], pw[0]), mul(pw[1], pw[1])), mul(pw[3], pw[3]), -(r * r))); }
    CHECK(ident);
    CHECK(same(s.eval(q(0), q(0)), V3(r, q(0), q(-1))) && same(s.eval(q(1), q(1)), V3(q(0), r, q(5))) && same(s.eval(q(4), q(1, 2)), V3(r, q(0), q(2))));
    CHECK(same(s.eval(q(1, 2), q(0)), V3(r * q(3, 5), r * q(4, 5), q(-1))));  // t = 1/2 on the first quarter: the point (3/5, 4/5)
  }
  {  // sphere of radius 2 (half circle revolved; both poles are edges collapsed to a point): 2 x 4 patches
    const Q r = q(2); NurbsSurface s = revolve(halfCircle(r), q(0));
    auto ps = s.patches();
    CHECK(ps.size() == 8);
    bool ident = true;
    for (auto& p : ps) { auto pw = p.power(); ident = ident && zero(add(add(add(mul(pw[0], pw[0]), mul(pw[1], pw[1])), mul(pw[2], pw[2])), mul(pw[3], pw[3]), -(r * r))); }
    CHECK(ident);
    bool pole = true; for (int k = 0; k <= 8; ++k) pole = pole && same(s.eval(q(0), q(k, 2)), V3(q(0), q(0), -r)) && same(s.eval(q(2), q(k, 2)), V3(q(0), q(0), r));
    CHECK(pole);
  }
  {  // torus R = 2, r = 1/2: 4 x 4 patches; each satisfies (|X|^2 + (R^2 - r^2) w^2)^2 = 4 R^2 (x^2 + y^2) w^2 identically
    const Q R = q(2), r = q(1, 2); NurbsSurface s = revolve(fullCircle(r), R);
    auto ps = s.patches();
    CHECK(ps.size() == 16);
    bool ident = true;
    for (auto& p : ps) {
      auto pw = p.power();
      P2 xy = add(mul(pw[0], pw[0]), mul(pw[1], pw[1])), ww = mul(pw[3], pw[3]);
      P2 a = add(add(xy, mul(pw[2], pw[2])), ww, R * R - r * r);
      ident = ident && zero(add(mul(a, a), mul(xy, ww), -(q(4) * R * R)));
    }
    CHECK(ident);
    CHECK(same(s.eval(q(0), q(0)), V3(R + r, q(0), q(0))) && same(s.eval(q(2), q(1)), V3(q(0), R - r, q(0))) && same(s.eval(q(1), q(0)), V3(R, q(0), r)));
  }
  {  // control points given as doubles are exact rationals: 0.1 is not 1/10, and the surface goes through the double exactly
    std::vector<V3> pts; const double xs[3] = {0.1, 0.7, 1.3};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 2; ++j) pts.push_back(V3(Q::fromDouble(xs[i]), Q::fromDouble(0.3 * j), Q::fromDouble(xs[i] * xs[i])));
    NurbsSurface s = NurbsSurface::make(2, 1, qs({0, 0, 0, 1, 1, 1}), qs({0, 0, 1, 1}), pts);
    CHECK(s.eval(q(0), q(0))[0] == Q::fromDouble(0.1) && s.eval(q(0), q(0))[0] != q(1, 10) && s.eval(q(1), q(1))[1] == Q::fromDouble(0.3));
    CHECK(s.patches().size() == 1);
  }
}

static void testDegenerate() {
  std::printf("[degenerate and invalid input]\n");
  auto grid = [](int nu, int nv) { std::vector<V3> p; for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) p.push_back(V3(q(i), q(j), q(i * i - j))); return p; };
  auto refuses = [&](int du, int dv, std::vector<Q> ku, std::vector<Q> kv, int nu, int nv, std::vector<Q> w = {}) {
    try { NurbsSurface::make(du, dv, ku, kv, grid(nu, nv), w); } catch (const BoolError& e) { return e.stage == "input"; }
    return false;
  };
  CHECK(refuses(2, 1, qs({0, 0, 0, 1, 1}), qs({0, 0, 1, 1}), 3, 2));               // too few knots
  CHECK(refuses(2, 1, qs({0, 0, 0, 2, 1, 3, 3, 3}), qs({0, 0, 1, 1}), 5, 2));      // decreasing knots
  CHECK(refuses(2, 1, qs({0, 0, 0, 1, 1, 1, 2, 2, 2}), qs({0, 0, 1, 1}), 6, 2));   // inner knot of multiplicity 3 at degree 2: two separate surfaces
  CHECK(refuses(1, 1, qs({0, 0, 0, 0}), qs({0, 0, 1, 1}), 2, 2));                  // empty domain
  CHECK(refuses(1, 1, qs({0, 0, 1, 1}), qs({0, 0, 1, 1}), 2, 2, qs({1, 1, 0, 1})));   // weight zero
  CHECK(refuses(1, 1, qs({0, 0, 1, 1}), qs({0, 0, 1, 1}), 2, 2, qs({1, 1, -2, 1})));  // negative weight
  CHECK(refuses(0, 1, qs({0, 1, 2}), qs({0, 0, 1, 1}), 2, 2));                     // degree 0
  {  // an inner knot that already has full multiplicity: nothing to insert, and the control points come back unchanged
    NurbsSurface s = NurbsSurface::make(2, 1, qs({0, 0, 0, 1, 1, 3, 3, 3}), qs({0, 0, 1, 1}), grid(5, 2));
    auto ps = s.patches();
    CHECK(ps.size() == 2 && ps[0].u1 == q(1) && ps[1].u0 == q(1) && ps[1].u1 == q(3));
    bool ok = ps.size() == 2;
    for (int i = 0; ok && i < 3; ++i) for (int j = 0; j < 2; ++j) ok = ok && sameH(ps[0].at(i, j), s.at(i, j)) && sameH(ps[1].at(i, j), s.at(i + 2, j));
    CHECK(ok);
  }
  {  // knots that are not clamped (uniform): the domain is the middle part, the patches cover exactly that
    NurbsSurface s = NurbsSurface::make(3, 2, qs({0, 1, 2, 3, 4, 5, 6, 7, 8, 9}), qs({-2, -1, 0, 1, 2, 3, 4}), grid(6, 4));
    CHECK(s.uMin() == q(3) && s.uMax() == q(6) && s.vMin() == q(0) && s.vMax() == q(2));
    auto ps = s.patches();
    CHECK(ps.size() == 6 && ps.front().u0 == q(3) && ps.front().v0 == q(0) && ps.back().u1 == q(6) && ps.back().v1 == q(2));
    bool ok = true;
    for (auto& p : ps) for (int a = 0; a <= 3; ++a) for (int b = 0; b <= 3; ++b) {
      Q sl = q(a, 3), tl = q(b, 3);
      ok = ok && sameH(p.evalH(sl, tl), s.evalH(p.u0 + sl * (p.u1 - p.u0), p.v0 + tl * (p.v1 - p.v0)));
    }
    CHECK(ok);
    bool out = false; try { s.eval(q(5, 2), q(1)); } catch (const std::domain_error&) { out = true; }
    CHECK(out);  // outside the domain, though inside the knot range
  }
}

// Random surfaces, three evaluators that share no code path beyond the rationals: de Boor on the surface as given,
// de Casteljau on the patch, and the patch's polynomials. Neighbouring patches must share their boundary control points.
static void testRandom() {
  std::printf("[random surfaces: de Boor against the Bezier patches]\n");
  std::mt19937 rng(20261129);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  // deg + 1 knots on the left (equal when clamped, increasing otherwise), n - deg - 1 inner knots in runs of at most deg
  // equal ones, deg + 1 knots on the right
  auto knots = [&](int deg, int n, bool clamped) {
    std::vector<Q> k; Q x = q(0);
    for (int i = 0; i <= deg; ++i) { k.push_back(x); if (!clamped && i < deg) x = x + rq(0, 1, 3) + q(1, 7); }
    for (int left = n - deg - 1; left > 0;) {
      x = x + rq(0, 2, 4) + q(1, 5);
      int run = 1 + (int)(rng() % (unsigned)deg); if (run > left) run = left;
      for (int i = 0; i < run; ++i) k.push_back(x);
      left -= run;
    }
    x = x + rq(0, 1, 2) + q(1, 3);
    for (int i = 0; i <= deg; ++i) { k.push_back(x); if (!clamped) x = x + rq(0, 1, 3) + q(1, 9); }
    return k;
  };
  int surfaces = 0, patches = 0, points = 0, bad = 0, joins = 0, unclamped = 0, repeated = 0;
  for (int it = 0; it < 60; ++it) {
    const int du = 1 + it % 3, dv = 1 + (it / 3) % 3, nu = du + 1 + (int)(rng() % 4), nv = dv + 1 + (int)(rng() % 4);
    const bool cu = rng() % 3 != 0, cv = rng() % 3 != 0;
    std::vector<Q> ku = knots(du, nu, cu), kv = knots(dv, nv, cv);
    std::vector<V3> pts; std::vector<Q> w;
    for (int i = 0; i < nu * nv; ++i) { pts.push_back(V3(rq(-5, 5, 4), rq(-5, 5, 4), rq(-5, 5, 4))); w.push_back(it % 4 == 0 ? q(1) : rq(0, 3, 4) + q(1, 4)); }
    NurbsSurface s;
    try { s = NurbsSurface::make(du, dv, ku, kv, pts, w); } catch (const BoolError&) { ++bad; continue; }
    ++surfaces; unclamped += !cu || !cv;
    for (int i = du + 1; i + 1 < nu; ++i) if (ku[i] == ku[i + 1]) { ++repeated; break; }
    auto ps = s.patches();
    patches += (int)ps.size();
    // the patches tile the domain
    Q area; for (auto& p : ps) area = area + (p.u1 - p.u0) * (p.v1 - p.v0);
    if (area != (s.uMax() - s.uMin()) * (s.vMax() - s.vMin())) ++bad;
    for (auto& p : ps) {
      auto pw = p.power();
      for (int k = 0; k < 6; ++k) {
        const Q sl = k == 0 ? q(0) : k == 1 ? q(1) : rq(0, 1, 16), tl = k == 0 ? q(1) : k == 1 ? q(0) : rq(0, 1, 16);
        const H4 a = s.evalH(p.u0 + sl * (p.u1 - p.u0), p.v0 + tl * (p.v1 - p.v0)), b = p.evalH(sl, tl);
        H4 c; for (int x = 0; x < 4; ++x) c[x] = evalP(pw[x], sl, tl);
        ++points; if (!sameH(a, b) || !sameH(a, c)) ++bad;
      }
    }
    // neighbours share their boundary control points exactly (what a closed solid will need)
    for (auto& p : ps) for (auto& o : ps) {
      if (p.u1 == o.u0 && p.v0 == o.v0) { ++joins; for (int j = 0; j <= dv; ++j) if (!sameH(p.at(du, j), o.at(0, j))) ++bad; }
      if (p.v1 == o.v0 && p.u0 == o.u0) { ++joins; for (int i = 0; i <= du; ++i) if (!sameH(p.at(i, dv), o.at(i, 0))) ++bad; }
    }
  }
  std::printf("  %d surfaces (%d with knots not clamped, %d with repeated inner knots), %d patches, %d points by three evaluators, %d shared edges, %d wrong\n",
              surfaces, unclamped, repeated, patches, points, joins, bad);
  CHECK(bad == 0 && surfaces == 60 && patches > 200 && points > 1000 && joins > 100 && unclamped > 10 && repeated > 5);
}

// ---- curves, extrusion, revolution
static NurbsCurve circleCurve(const Q& cx, const Q& cz, const Q& r) {  // a full circle in the plane y = 0, about (cx, 0, cz)
  Circle c = fullCircle(r); std::vector<V3> pts;
  for (auto& p : c.p) pts.push_back(V3(cx + p[0], q(0), cz + p[1]));
  return NurbsCurve::make(2, c.knots, pts, c.w);
}
static Q dist2ToAxis(const V3& X, const V3& c, const V3& a) { const V3 w = X - c; return dot(w, w) - dot(w, a) * dot(w, a) / dot(a, a); }
static void testCurves() {
  std::printf("[curves, extrusion, revolution]\n");
  const V3 O(q(0), q(0), q(0)), EZ(q(0), q(0), q(1));
  {  // a curve: pieces against de Boor; the circle is a circle
    NurbsCurve c = circleCurve(q(3), q(1), q(1, 2));
    auto ps = c.pieces(); CHECK(ps.size() == 4);
    bool ok = true;
    for (auto& b : ps) for (int i = 0; i <= 6; ++i) {
      const Q sl = q(i, 6); const V3 X = b.eval(sl), Y = c.eval(b.u0 + sl * (b.u1 - b.u0));
      ok = ok && X[0] == Y[0] && X[1] == Y[1] && X[2] == Y[2] && (X[0] - q(3)) * (X[0] - q(3)) + (X[2] - q(1)) * (X[2] - q(1)) == q(1, 4) && X[1].sign() == 0;
    }
    CHECK(ok);
  }
  {  // extrusion: S(u, v) = C(u) + v d, exactly; the extruded circle is a cylinder
    NurbsCurve c = circleCurve(q(0), q(0), q(2)); const V3 d(q(1), q(5), q(-1, 2));
    NurbsSurface s = extrude(c, d);
    CHECK(s.du == 2 && s.dv == 1 && s.patches().size() == 4);
    bool ok = true;
    for (int i = 0; i <= 16; ++i) for (int j = 0; j <= 4; ++j) { const Q u = q(i, 4), v = q(j, 4); const V3 X = s.eval(u, v), Y = c.eval(u) + d * v; ok = ok && X[0] == Y[0] && X[1] == Y[1] && X[2] == Y[2]; }
    CHECK(ok);
    bool thrown = false; try { extrude(c, O); } catch (const BoolError& e) { thrown = e.stage == "input"; }
    CHECK(thrown);
  }
  {  // revolution of known profiles about the z axis: every patch satisfies the equation of the surface identically
    // a segment parallel to the axis: cylinder of radius 3/2
    NurbsCurve seg = NurbsCurve::make(1, qs({0, 0, 1, 1}), {V3(q(3, 2), q(0), q(-1)), V3(q(3, 2), q(0), q(2))});
    bool ident = true; auto ps = revolve(seg, O, EZ).patches(); CHECK(ps.size() == 4);
    for (auto& p : ps) { auto pw = p.power(); ident = ident && zero(add(add(mul(pw[0], pw[0]), mul(pw[1], pw[1])), mul(pw[3], pw[3]), q(-9, 4))); }
    CHECK(ident);
    // a slanted segment through the axis point (0, 0, 1): the cone x^2 + y^2 = (z - 1)^2 / 4, with the apex as a pole
    NurbsCurve sl = NurbsCurve::make(1, qs({0, 0, 1, 1}), {V3(q(0), q(0), q(1)), V3(q(1), q(0), q(3))});
    ident = true; ps = revolve(sl, O, EZ).patches();
    for (auto& p : ps) { auto pw = p.power(); P2 zw = add(pw[2], pw[3], q(-1)); ident = ident && zero(add(add(mul(pw[0], pw[0]), mul(pw[1], pw[1])), mul(zw, zw), q(-1, 4))); }
    CHECK(ident);
    // a circle off the axis: the torus R = 3, r = 1/2 about (0, 0, 1)
    const Q R = q(3), r = q(1, 2);
    ident = true; ps = revolve(circleCurve(R, q(1), r), O, EZ).patches(); CHECK(ps.size() == 16);
    for (auto& p : ps) {
      auto pw = p.power(); P2 zw = add(pw[2], pw[3], q(-1));
      P2 xy = add(mul(pw[0], pw[0]), mul(pw[1], pw[1])), ww = mul(pw[3], pw[3]);
      P2 a = add(add(xy, mul(zw, zw)), ww, R * R - r * r);
      ident = ident && zero(add(mul(a, a), mul(xy, ww), -(q(4) * R * R)));
    }
    CHECK(ident);
  }
  {  // axes: a slanted one of rational length is accepted, (1, 1, 1) is refused (its length is irrational), zero is invalid
    NurbsCurve seg = NurbsCurve::make(1, qs({0, 0, 1, 1}), {V3(q(1), q(2), q(3)), V3(q(2), q(0), q(5))});
    auto stage = [&](const V3& a) { try { revolve(seg, O, a); } catch (const BoolError& e) { return e.stage; } return std::string("ok"); };
    CHECK(stage(V3(q(3), q(4), q(0))) == "ok" && stage(V3(q(2), q(3), q(6))) == "ok" && stage(V3(q(1, 3), q(0), q(0))) == "ok");
    CHECK(stage(V3(q(1), q(1), q(1))) == "unsupported" && stage(V3(q(1), q(1), q(0))) == "unsupported" && stage(O) == "input");
  }
  // random profiles (degree 1 to 3, weights, any rational axis of rational length): every point of the surface has the
  // distance from the axis and the height along it of the profile point with the same u; a quarter turn maps the profile
  // to the next quarter (the surface at v = 1 is the profile turned by 90 degrees: |X|, height and X.profile = 0 about the axis)
  std::mt19937 rng(77);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  const long long AX[5][3] = {{0, 0, 1}, {3, 4, 0}, {2, 3, 6}, {1, 4, 8}, {-2, 1, 2}};
  int pts = 0, bad = 0;
  for (int it = 0; it < 40; ++it) {
    const int deg = 1 + it % 3, n = deg + 1 + (int)(rng() % 3);
    std::vector<Q> k; for (int i = 0; i <= deg; ++i) k.push_back(q(0)); for (int i = 1; i < n - deg; ++i) k.push_back(q(i)); for (int i = 0; i <= deg; ++i) k.push_back(q(n - deg));
    std::vector<V3> cp; std::vector<Q> w; for (int i = 0; i < n; ++i) { cp.push_back(V3(rq(-3, 3, 4), rq(-3, 3, 4), rq(-3, 3, 4))); w.push_back(it % 2 ? rq(0, 2, 3) + q(1, 3) : q(1)); }
    NurbsCurve c = NurbsCurve::make(deg, k, cp, w);
    const V3 a(q(AX[it % 5][0]), q(AX[it % 5][1]), q(AX[it % 5][2])), ctr(rq(-1, 1, 2), rq(-1, 1, 2), rq(-1, 1, 2));
    NurbsSurface s = revolve(c, ctr, a);
    if (s.patches().size() != 4 * c.pieces().size()) ++bad;
    for (int j = 0; j < 12; ++j) {
      const Q u = c.uMin() + (c.uMax() - c.uMin()) * rq(0, 1, 16), v = j <= 4 ? q(j) : rq(0, 4, 16);
      const V3 P = c.eval(u), X = s.eval(u, v);
      ++pts;
      if (dist2ToAxis(X, ctr, a) != dist2ToAxis(P, ctr, a) || dot(X - ctr, a) != dot(P - ctr, a)) ++bad;
      if (j == 0 || j == 4) { if (!(X[0] == P[0] && X[1] == P[1] && X[2] == P[2])) ++bad; }  // v = 0 and v = 4: the profile itself
      if (j == 1) {  // a quarter turn: perpendicular to the profile point, seen from the axis
        const V3 rp = (P - ctr) - a * (dot(P - ctr, a) / dot(a, a)), rx = (X - ctr) - a * (dot(X - ctr, a) / dot(a, a));
        if (dot(rp, rx).sign() != 0) ++bad;
      }
      if (j == 2) {  // a half turn: opposite
        const V3 rp = (P - ctr) - a * (dot(P - ctr, a) / dot(a, a)), rx = (X - ctr) - a * (dot(X - ctr, a) / dot(a, a));
        if (!isZero(rp + rx)) ++bad;
      }
    }
  }
  std::printf("  40 random profiles turned round 5 axes: %d points, %d wrong\n", pts, bad);
  CHECK(bad == 0 && pts == 480);
}

int main() {
  try { testKnown(); testDegenerate(); testRandom(); testCurves(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
