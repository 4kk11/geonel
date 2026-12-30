// fast/fb.hpp — the FAST B-rep: doubles and a tolerance, no proofs (docs/DECISIONS.md, 2026-12-22 "許容差で解く").
//
// The types that the reader (fb_step_in.hpp), the Boolean (fb_boolean.hpp), the writer (fb_step_out.hpp) and the checks
// share. Nothing here includes an exact header: this engine stands alone, the exact ones judge it in the tests.
//
//   surface   a point and a normal at (u, v), and the parameters of the point nearest to a given one. Its own normal is
//             Su x Sv. Angles are radians. A plane, a cylinder, a cone, a sphere, a torus: closed formulas. Everything
//             else (free form, extruded, revolved) is a rational B-spline.
//   curve     a point at t. An intersection curve is a chain of points ON both surfaces (Curve::Chain): between two of
//             them the straight chord is moved back onto the two surfaces (chainPoint), so it is as good as they are.
//   solid     faces (surface, sign, rings of oriented edges), edges (curve, range, two vertices), vertices. An edge is
//             used by exactly two half-edges, in opposite directions. A ring keeps the face on its LEFT seen from
//             outside the solid. A ring may run along a seam twice (the same edge, both ways). Vertices and edges have a
//             tolerance of their own (>= the solid's): how far what meets there really is apart, as measured.
#pragma once
#include <algorithm>
#include <atomic>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace fb {

constexpr double PI = 3.14159265358979323846, TWO_PI = 2 * PI;

// a loop of a few turns written out by the compiler (the same operations in the same order)
#if defined(__clang__)
#define FB_UNROLL _Pragma("unroll 4")
#elif defined(__GNUC__)
#define FB_UNROLL _Pragma("GCC unroll 4")
#else
#define FB_UNROLL
#endif

struct P3 { double x = 0, y = 0, z = 0; };
inline P3 operator+(const P3& a, const P3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline P3 operator-(const P3& a, const P3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline P3 operator*(const P3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(const P3& a, const P3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline P3 cross(const P3& a, const P3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double norm(const P3& a) { return std::sqrt(dot(a, a)); }
inline double dist(const P3& a, const P3& b) { return norm(a - b); }
inline P3 unit(const P3& a) { const double n = norm(a); return n > 0 ? a * (1 / n) : a; }
struct UV { double u = 0, v = 0; };

// the cosine and the sine of one angle, what std::cos and std::sin say to the last bit. (WebAssembly: its library halves the angle down once for the two; elsewhere the compiler sees to that)
inline void cosSin(double a, double& c, double& s) {
#if defined(__EMSCRIPTEN__)
  struct Last { double a = 0, c = 1, s = 0; }; static thread_local Last T[256]; unsigned long long b, o; std::memcpy(&b, &a, sizeof b); Last& x = T[(b * 0x9e3779b97f4a7c15ull) >> 56]; std::memcpy(&o, &x.a, sizeof o); if (o != b || !b) { x.a = a; ::sincos(a, &x.s, &x.c); } c = x.c; s = x.s;
#else
  c = std::cos(a); s = std::sin(a);
#endif
}
// those of the slant of a cone, and its tangent: asked for again and again for the same few cones
struct Slant { double a = 0, c = 1, s = 0, t = 0; };
inline Slant slantOf(double a) { static thread_local Slant T[4]; unsigned long long b, h; std::memcpy(&b, &a, sizeof b); h = b * 0xff51afd7ed558ccdull; Slant& x = T[h >> 62]; unsigned long long o; std::memcpy(&o, &x.a, sizeof o); if (o != b) x = {a, std::cos(a), std::sin(a), std::tan(a)}; return x; }

// two numbers side by side: + and * of each by itself, rounded as ever, so that what is summed in pairs is the same to the last bit
// (with -msimd128 in WebAssembly, and always on x86-64 and ARM64, one instruction for the two)
#if defined(__GNUC__) || defined(__clang__)
typedef double Pack2 __attribute__((vector_size(16)));
inline Pack2 pack2(double a, double b) { return Pack2{a, b}; }
#else
struct Pack2 { double a, b; double operator[](int i) const { return i ? b : a; } };
inline Pack2 pack2(double a, double b) { return {a, b}; }
inline Pack2 operator+(const Pack2& p, const Pack2& q) { return {p.a + q.a, p.b + q.b}; }
inline Pack2 operator*(const Pack2& p, const Pack2& q) { return {p.a * q.a, p.b * q.b}; }
#endif
// a point and a weight, summed
struct Pack4 { Pack2 p = pack2(0, 0), q = pack2(0, 0);
  void add(const Pack2& a, const Pack2& b, double k) { const Pack2 f = pack2(k, k); p = p + a * f; q = q + b * f; }
  void add(const Pack4& o, double k) { add(o.p, o.q, k); }
  P3 xyz() const { return {p[0], p[1], q[0]}; } double w() const { return q[1]; } };

// refused: `kind` is one of input / config / near / check / budget (the caller then asks the exact engine)
struct FastError : std::runtime_error { std::string kind; FastError(const std::string& k, const std::string& m) : std::runtime_error(m), kind(k) {} };

struct Box { P3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
  void add(const P3& p) { lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)}; hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)}; }
  void grow(double d) { lo = lo - P3{d, d, d}; hi = hi + P3{d, d, d}; }
  bool meets(const Box& b) const { return lo.x <= b.hi.x && b.lo.x <= hi.x && lo.y <= b.hi.y && b.lo.y <= hi.y && lo.z <= b.hi.z && b.lo.z <= hi.z; }
  double size() const { return lo.x > hi.x ? 0 : norm(hi - lo); } };

// a right-handed frame: origin, x, y, z (z: the axis)
struct Frame { P3 o, x{1, 0, 0}, y{0, 1, 0}, z{0, 0, 1};
  P3 at(double a, double b, double c) const { return o + x * a + y * b + z * c; }
  P3 local(const P3& p) const { const P3 d = p - o; return {dot(d, x), dot(d, y), dot(d, z)}; } };

// one direction of a B-spline: degree and the full knot vector (multiplicities written out, clamped or not)
struct Knots { int deg = 1; std::vector<double> t;
  int count() const { return (int)t.size() - deg - 1; }  // control points
  double lo() const { return t[(size_t)deg]; }
  double hi() const { return t[t.size() - 1 - (size_t)deg]; }
  int span(double u) const { const int n = count(); if (n == deg + 1) return deg; if (u >= t[(size_t)n]) { int s = n - 1; while (s > deg && t[(size_t)s] >= t[(size_t)n]) --s; return s; }
    if (u <= t[(size_t)deg]) { int s = deg; while (s < n - 1 && t[(size_t)s + 1] <= t[(size_t)deg]) ++s; return s; }
    if (n - deg <= 8) { int i = deg; while (i < n && !(u < t[(size_t)i])) ++i; return i - 1; }  // (what upper_bound finds)
    return (int)(std::upper_bound(t.begin() + deg, t.begin() + n, u) - t.begin()) - 1; }
  // the deg + 1 basis functions at u and their first two derivatives (B[k][j], k = 0, 1, 2); deg <= 25. der: false: none, 1: the first alone
  void basis(int s, double u, double B[3][26], bool der = true) const { der ? basisTo<2>(s, u, B) : basisTo<0>(s, u, B); }
  template <int L> void basisTo(int s, double u, double B[3][26]) const {
    switch (deg) { case 1: return basisOf<1, L>(s, u, B); case 2: return basisOf<2, L>(s, u, B); case 3: return basisOf<3, L>(s, u, B); case 4: return basisOf<4, L>(s, u, B); case 5: return basisOf<5, L>(s, u, B); case 6: return basisOf<6, L>(s, u, B); default: return basisOf<0, L>(s, u, B); } }
  // the same, with the degree known when compiled (P > 0; 0: deg) and how many derivatives (L): the same operations in the same order, to the last bit
  template <int P, int L> void basisOf(int s, double u, double B[3][26]) const {
    double l[26], r[26], *N = B[0], A[26], C[26]; const int p = P > 0 ? P : deg; N[0] = 1; const double* T = t.data() + s;  // (degree by degree in place; A, C: N / its knot difference, of the last degree but one, but two)
    FB_UNROLL for (int j = 1; j <= p; ++j) { l[j] = u - T[1 - j]; r[j] = T[j] - u; double sv = 0; double* const Q = L == 0 || j == p ? A : C;
      FB_UNROLL for (int k = 0; k < j; ++k) { const double w = r[k + 1] + l[j - k], q = w != 0 ? N[k] / w : 0; Q[k] = q; N[k] = sv + r[k + 1] * q; sv = l[j - k] * q; }
      N[j] = sv; }
    if (L == 0) return;
    FB_UNROLL for (int k = 0; k <= p; ++k) { B[1][k] = p * ((k > 0 ? A[k - 1] : 0) - (k < p ? A[k] : 0)); if (L > 1) B[2][k] = 0; }
    if (L < 2 || p < 2) return;
    double D[26]; FB_UNROLL for (int k = 0; k < p; ++k) { const double w = r[k + 1] + l[p - k]; D[k] = w != 0 ? (p - 1) * ((k > 0 ? C[k - 1] : 0) - (k < p - 1 ? C[k] : 0)) / w : 0; }
    FB_UNROLL for (int k = 0; k <= p; ++k) B[2][k] = p * ((k > 0 ? D[k - 1] : 0) - (k < p ? D[k] : 0)); } };

struct Surf {
  enum Kind { Plane, Cylinder, Cone, Sphere, Torus, BSpline } kind = Plane;
  Frame f;              // plane: (u, v) along x, y. Cylinder, cone, torus: axis z, u the angle from x. Sphere: u the longitude, v the latitude
  double r = 0, r2 = 0; // cylinder, sphere: r. Cone: r the radius at v = 0, r2 the half angle (v along the axis; radius r + v tan r2). Torus: r major, r2 minor (v its angle)
  Knots ku, kv; std::vector<P3> cp; std::vector<double> w;  // BSpline: cp[i * kv.count() + j]; w empty: all 1
  bool closedU = false, closedV = false;                     // BSpline only: the two sides are one line in space

  bool periodicU() const { return kind == BSpline ? closedU : kind != Plane; }
  bool periodicV() const { return kind == BSpline ? closedV : kind == Torus; }
  double periodU() const { return kind == BSpline ? ku.hi() - ku.lo() : TWO_PI; }
  double periodV() const { return kind == BSpline ? kv.hi() - kv.lo() : TWO_PI; }

  // the point and, where asked, the derivatives: d[0] = Su, d[1] = Sv, d[2] = Suu, d[3] = Suv, d[4] = Svv
  P3 eval(double u, double v, P3* d = nullptr) const {
    if (kind == Plane) { if (d) { d[0] = f.x; d[1] = f.y; d[2] = d[3] = d[4] = P3{}; } return f.at(u, v, 0); }
    if (kind == BSpline) return evalB(u, v, d);
    double c, s; cosSin(u, c, s); const P3 e = f.x * c + f.y * s, g = f.y * c - f.x * s;
    if (kind == Cylinder || kind == Cone) { const double k = kind == Cone ? slantOf(r2).t : 0, q = r + v * k;
      if (d) { d[0] = g * q; d[1] = f.z + e * k; d[2] = e * -q; d[3] = g * k; d[4] = P3{}; } return f.o + e * q + f.z * v; }
    double cv, sv; cosSin(v, cv, sv); const double R = kind == Torus ? r : 0, m = kind == Torus ? r2 : r, q = R + m * cv;
    if (d) { d[0] = g * q; d[1] = e * (-m * sv) + f.z * (m * cv); d[2] = e * -q; d[3] = g * (-m * sv); d[4] = e * (-m * cv) - f.z * (m * sv); }
    return f.o + e * q + f.z * (m * sv); }

  P3 normal(double u, double v) const {
    if (kind == Plane) return f.z;
    if (kind != BSpline) { double c, s; cosSin(u, c, s); const P3 e = f.x * c + f.y * s;
      if (kind == Cylinder) return e;
      if (kind == Cone) { const Slant k = slantOf(r2); const double sg = r + v * k.t < 0 ? -1 : 1; return (e * k.c - f.z * k.s) * sg; }
      double cv, sv; cosSin(v, cv, sv); return e * cv + f.z * sv; }
    P3 d[2]; evalB1(u, v, d); P3 n = cross(d[0], d[1]);
    const double lu = norm(d[0]) * (ku.hi() - ku.lo()), lv = norm(d[1]) * (kv.hi() - kv.lo());
    if (norm(n) <= 1e-12 * (norm(d[0]) + 1e-300) * (norm(d[1]) + 1e-300) || norm(n) == 0 || std::min(lu, lv) <= 1e-11 * std::max(lu, lv)) {  // (a pole: a little inside. One of the two derivatives is nothing there but for round-off, which would point anywhere)
      const double um = 0.5 * (ku.lo() + ku.hi()), vm = 0.5 * (kv.lo() + kv.hi()); evalB1(u + 1e-6 * (um - u), v + 1e-6 * (vm - v), d); n = cross(d[0], d[1]); }
    return unit(n); }

  // nearest(p, &q or nullptr) into q, with the point and the normal there: the same to the last bit, each sine and cosine taken once
  void foot(const P3& p, bool hint, UV& q, P3& x, P3& n) const {
    q = nearest(p, hint ? &q : nullptr); if (kind == Plane || kind == BSpline) { x = eval(q.u, q.v); n = normal(q.u, q.v); return; }
    double c, s; cosSin(q.u, c, s); const P3 e = f.x * c + f.y * s;
    if (kind == Cylinder) { x = f.o + e * (r + q.v * 0.0) + f.z * q.v; n = e; return; }
    if (kind == Cone) { const Slant k = slantOf(r2); const double w = r + q.v * k.t; x = f.o + e * w + f.z * q.v; n = (e * k.c - f.z * k.s) * (w < 0 ? -1 : 1); return; }
    double cv, sv; cosSin(q.v, cv, sv); const double m = kind == Torus ? r2 : r; x = f.o + e * ((kind == Torus ? r : 0) + m * cv) + f.z * (m * sv); n = e * cv + f.z * sv; }

  bool footPlain(const P3& p, P3& x, P3& n) const {
    if (kind == BSpline) return false; const P3 d = p - f.o; if (kind == Plane) { n = f.z; x = p - f.z * dot(d, f.z); return true; }
    const double a = dot(d, f.x), b = dot(d, f.y), z = dot(d, f.z), h = std::sqrt(a * a + b * b); if (!(h > 1e-9 * (r + std::fabs(z)))) return false; const P3 e = (f.x * a + f.y * b) * (1 / h);
    if (kind == Cylinder) { x = f.o + e * r + f.z * z; n = e; return true; }
    if (kind == Cone) { const Slant k = slantOf(r2); const double v = ((h - r) * k.s + z * k.c) * k.c, w = r + v * k.t, q2 = ((-h - r) * k.s + z * k.c) * k.c; if (w <= 0 || r + q2 * k.t < 0) return false; x = f.o + e * w + f.z * v; n = e * k.c - f.z * k.s; return true; }
    const double g = kind == Torus ? h - r : h, m = std::sqrt(g * g + z * z); if (!(m > 1e-9 * r)) return false; const double cv = g / m, sv = z / m, R = kind == Torus ? r2 : r; x = f.o + e * ((kind == Torus ? r : 0) + R * cv) + f.z * (R * sv); n = e * cv + f.z * sv; return true; }

  // signed distance along the own normal: exact for the analytic kinds, first order for BSpline (through nearest)
  double side(const P3& p, UV* hint = nullptr) const {
    if (kind == Plane) return dot(p - f.o, f.z);
    if (kind == BSpline) { const UV q = nearest(p, hint); if (hint) *hint = q; return dot(p - evalB(q.u, q.v, nullptr), normal(q.u, q.v)); }
    const P3 l = f.local(p); const double h = std::hypot(l.x, l.y);
    if (kind == Cylinder) return h - r;
    if (kind == Cone) { const Slant k = slantOf(r2); return (h - r - l.z * k.t) * k.c; }
    if (kind == Sphere) return norm(l) - r;
    return std::hypot(h - r, l.z) - r2; }

  // parameters of the nearest point. Periodic ones come in [0, 2 pi) (BSpline: its range); with a hint, next to the hint
  UV nearest(const P3& p, const UV* hint = nullptr) const {
    if (kind == BSpline) return nearestB(p, hint);
    const P3 l = f.local(p); if (kind == Plane) return {l.x, l.y};  // (of a cylinder h only tells whether p is on the axis)
    const double h = kind == Cylinder ? std::fabs(l.x) + std::fabs(l.y) : std::hypot(l.x, l.y); UV q; q.u = h > 0 ? std::atan2(l.y, l.x) : hint ? hint->u : 0;
    if (kind == Cylinder) q.v = l.z;
    else if (kind == Cone) { const Slant k = slantOf(r2); const double c = k.c, s = k.s; q.v = ((h - r) * s + l.z * c) * c; 
      const double q2 = ((-h - r) * s + l.z * c) * c; if (r + q.v * k.t < 0 || (r + q2 * k.t < 0 && std::fabs(-h - r - l.z * k.t) < std::fabs(h - r - l.z * k.t))) { q.u += PI; q.v = q2; } }
    else if (kind == Sphere) q.v = std::atan2(l.z, h);
    else q.v = std::atan2(l.z, h - r);
    if (hint) { q.u += TWO_PI * std::round((hint->u - q.u) / TWO_PI); if (kind == Torus) q.v += TWO_PI * std::round((hint->v - q.v) / TWO_PI); }
    else { if (q.u < 0) q.u += TWO_PI; if (kind == Torus && q.v < 0) q.v += TWO_PI; }
    return q; }

  // (evalB1: the first two derivatives alone, d[0] and d[1], for whoever asks for no more; what it gives is the same to the last bit)
  P3 evalB(double u, double v, P3* d) const { return d ? evalTo<2>(u, v, d) : evalTo<0>(u, v, nullptr); }
  P3 evalB1(double u, double v, P3* d) const { return evalTo<1>(u, v, d); }
  template <int L> P3 evalTo(double u, double v, P3* d) const {
    if (closedU) { const double T = periodU(); u -= T * std::floor((u - ku.lo()) / T); }
    if (closedV) { const double T = periodV(); v -= T * std::floor((v - kv.lo()) / T); }
    u = std::min(std::max(u, ku.lo()), ku.hi()); v = std::min(std::max(v, kv.lo()), kv.hi());
    return w.empty() ? evalIn<L, false>(u, v, d) : evalIn<L, true>(u, v, d); }
  template <int L, bool RAT> P3 evalIn(double u, double v, P3* d) const {
    if (ku.deg >= 1 && ku.deg <= 3 && kv.deg >= 1 && kv.deg <= 3) switch (ku.deg * 4 + kv.deg) {
      case 5: return evalAt<1, 1, L, RAT>(u, v, d); case 6: return evalAt<1, 2, L, RAT>(u, v, d); case 7: return evalAt<1, 3, L, RAT>(u, v, d);
      case 9: return evalAt<2, 1, L, RAT>(u, v, d); case 10: return evalAt<2, 2, L, RAT>(u, v, d); case 11: return evalAt<2, 3, L, RAT>(u, v, d);
      case 13: return evalAt<3, 1, L, RAT>(u, v, d); case 14: return evalAt<3, 2, L, RAT>(u, v, d); default: return evalAt<3, 3, L, RAT>(u, v, d); }
    return evalAt<0, 0, L, RAT>(u, v, d); }
  // (u, v) in the range already. PU, PV > 0: the degrees known when compiled (0: ku.deg, kv.deg); L: how many derivatives; RAT: with weights. The same operations in the same order, to the last bit
  template <int PU, int PV, int L, bool RAT> P3 evalAt(double u, double v, P3* d) const {
    const int pu = PU > 0 ? PU : ku.deg, pv = PV > 0 ? PV : kv.deg;
    const int su = ku.span(u), sv = kv.span(v), nv = kv.count(); double Bu[3][26], Bv[3][26]; if (PU > 0) ku.basisOf<PU, L>(su, u, Bu); else ku.basisTo<L>(su, u, Bu); if (PV > 0) kv.basisOf<PV, L>(sv, v, Bv); else kv.basisTo<L>(sv, v, Bv);
    const P3* const C = cp.data(); const double* const G = RAT ? w.data() : nullptr;
    if (L == 0) { Pack4 a; FB_UNROLL for (int i = 0; i <= pu; ++i) { const size_t row = (size_t)((su - pu + i) * nv + sv - pv); FB_UNROLL for (int j = 0; j <= pv; ++j) { const P3& q = C[row + (size_t)j]; const double c = RAT ? Bu[0][i] * Bv[0][j] * G[row + (size_t)j] : Bu[0][i] * Bv[0][j]; a.add(pack2(q.x, q.y), pack2(q.z, 1), c); } } return a.xyz() * (1 / a.w()); }
    // along v first, then the rows along u; the order: S, u, v, uu, uv, vv
    Pack4 H[6];
    FB_UNROLL for (int i = 0; i <= pu; ++i) { const size_t row = (size_t)((su - pu + i) * nv + sv - pv); Pack4 a, b, c;
      FB_UNROLL for (int j = 0; j <= pv; ++j) { const P3& q = C[row + (size_t)j]; const double g = RAT ? G[row + (size_t)j] : 1; const Pack2 m = pack2(q.x, q.y), n = pack2(q.z, 1); a.add(m, n, RAT ? Bv[0][j] * g : Bv[0][j]); b.add(m, n, RAT ? Bv[1][j] * g : Bv[1][j]); if (L > 1) c.add(m, n, RAT ? Bv[2][j] * g : Bv[2][j]); }
      const double x = Bu[0][i], y = Bu[1][i]; H[0].add(a, x); H[1].add(a, y); H[2].add(b, x); if (L > 1) { H[3].add(a, Bu[2][i]); H[4].add(b, y); H[5].add(c, x); } }
    if (!RAT) { for (int k = 0; k < (L > 1 ? 5 : 2); ++k) d[k] = H[k + 1].xyz(); return H[0].xyz(); }
    P3 A[6]; double W[6]; for (int k = 0; k < (L > 1 ? 6 : 3); ++k) { A[k] = H[k].xyz(); W[k] = H[k].w(); }
    const P3 S = A[0] * (1 / W[0]); const double iw = 1 / W[0];
    d[0] = (A[1] - S * W[1]) * iw; d[1] = (A[2] - S * W[2]) * iw; if (L < 2) return S; d[2] = (A[3] - d[0] * (2 * W[1]) - S * W[3]) * iw;
    d[3] = (A[4] - d[1] * W[1] - d[0] * W[2] - S * W[4]) * iw; d[4] = (A[5] - d[1] * (2 * W[2]) - S * W[5]) * iw; return S; }

  // Newton from a start; false where it does not settle. off: where told, how far from p the last place looked at is (q is one tiny step on, no farther)
  bool newtonB(const P3& p, UV& q, double* off = nullptr) const {
    const double Lu = periodU(), Lv = periodV(); double best = 1e300; UV bq = q;
    for (int it = 0; it < 30; ++it) { P3 d[5]; const P3 S = evalB(q.u, q.v, d), e = S - p; const double ee = dot(e, e); if (ee < best) { best = ee; bq = q; }
      const double g0 = dot(e, d[0]), g1 = dot(e, d[1]), g00 = dot(d[0], d[0]), g11 = dot(d[1], d[1]), g01 = dot(d[0], d[1]);
      double a = g00 + dot(e, d[2]), b = g01 + dot(e, d[3]), c = g11 + dot(e, d[4]); bool full = true; if (!(a > 0 && a * c - b * b > 1e-12 * a * std::fabs(c))) { a = g00 * (1 + 1e-9) + 1e-300; b = g01; c = g11 * (1 + 1e-9) + 1e-300; full = false; }
      const double D = a * c - b * b; if (!(std::fabs(D) > 0)) break; double du = -(g0 * c - g1 * b) / D, dv = -(a * g1 - b * g0) / D;
      // at a side and on outwards: the rest of a step cut off there leads nowhere (it came to rest where nothing is least). Each of the two by itself, the one at the side only inwards
      { const bool su = !closedU && ((q.u <= ku.lo() && du < 0) || (q.u >= ku.hi() && du > 0)), sv = !closedV && ((q.v <= kv.lo() && dv < 0) || (q.v >= kv.hi() && dv > 0)); if (su || sv) { full = false; du = a > 0 ? -g0 / a : 0; dv = c > 0 ? -g1 / c : g11 > 0 ? -g1 / g11 : 0;
          // (what leads out over the side is none: left in, a long one cut the step along the side short with it below, and that crept)
          if (!closedU && ((q.u <= ku.lo() && du < 0) || (q.u >= ku.hi() && du > 0))) du = 0; if (!closedV && ((q.v <= kv.lo() && dv < 0) || (q.v >= kv.hi() && dv > 0))) dv = 0; } }
      const double lim = std::max(std::fabs(du) / Lu, std::fabs(dv) / Lv); if (lim > 0.25) { du *= 0.25 / lim; dv *= 0.25 / lim; }
      const UV o = q; q.u += du; q.v += dv; if (!closedU) q.u = std::min(std::max(q.u, ku.lo()), ku.hi()); if (!closedV) q.v = std::min(std::max(q.v, kv.lo()), kv.hi());
      if (full && it > 0 && lim <= 1e-9 && ee <= best) { if (off) *off = std::sqrt(ee); return true; }  // (a whole Newton step this short leaves its square: another would only look)
      if (std::fabs(q.u - o.u) <= 1e-14 * Lu && std::fabs(q.v - o.v) <= 1e-14 * Lv) { const double e2 = dist(evalB(q.u, q.v, nullptr), p); if (e2 * e2 > best) q = bq; return true; } }
    q = bq; P3 d[2]; const P3 e = evalB1(q.u, q.v, d) - p; return std::fabs(dot(e, d[0])) <= 1e-7 * norm(d[0]) * (norm(e) + 1e-300) && std::fabs(dot(e, d[1])) <= 1e-7 * norm(d[1]) * (norm(e) + 1e-300); }

  // the same for a surface like a needle, a hundred times longer than wide: a step far out across it, cut short, cut the step along it as well, and the search came to rest where nothing is least. Each step here is the
  // least of the square within the surface (and a quarter of it each way), taken half as far as long as it does not come nearer
  void newtonIn(const P3& p, UV& q) const {
    const double Lu = periodU(), Lv = periodV(); for (int it = 0; it < 60; ++it) { P3 d[2]; const P3 e = evalB1(q.u, q.v, d) - p; const double ee = dot(e, e), g0 = dot(e, d[0]), g1 = dot(e, d[1]), a = dot(d[0], d[0]) + 1e-300, c = dot(d[1], d[1]) + 1e-300, b = dot(d[0], d[1]);
      const double lu = closedU ? -0.25 * Lu : std::max(-0.25 * Lu, ku.lo() - q.u), hu = closedU ? 0.25 * Lu : std::min(0.25 * Lu, ku.hi() - q.u), lv = closedV ? -0.25 * Lv : std::max(-0.25 * Lv, kv.lo() - q.v), hv = closedV ? 0.25 * Lv : std::min(0.25 * Lv, kv.hi() - q.v);
      double du = 0, dv = 0, low = 0; auto offer = [&](double x, double y) { x = std::min(std::max(x, lu), hu); y = std::min(std::max(y, lv), hv); const double f = g0 * x + g1 * y + 0.5 * (a * x * x + c * y * y) + b * x * y; if (f < low) { low = f; du = x; dv = y; } }; const double D = a * c - b * b; if (D > 1e-14 * a * c) offer(-(g0 * c - g1 * b) / D, -(a * g1 - b * g0) / D); for (double x : {lu, hu}) offer(x, -(g1 + b * x) / c); for (double y : {lv, hv}) offer(-(g0 + b * y) / a, y);
      bool nearer = false; for (int k = 0; k < 30 && low < 0; ++k) { const P3 x = evalB(q.u + du, q.v + dv, nullptr) - p; if (dot(x, x) < ee) { nearer = true; break; } du *= 0.5; dv *= 0.5; } if (!nearer) return; q.u += du; q.v += dv; if (std::fabs(du) <= 1e-14 * Lu && std::fabs(dv) <= 1e-14 * Lv) return; } }

  // Newton that ran into a side drawn together to a point stays there: along that side nothing moves. From a small ring round the point instead
  bool offPole(const P3& p, UV& q) const {
    const bool v0 = q.v == kv.lo(), v1 = q.v == kv.hi(), u0 = q.u == ku.lo(), u1 = q.u == ku.hi(); if (!v0 && !v1 && !u0 && !u1) return false; const std::shared_ptr<const NearGrid> G = nearGrid();
    for (int s = 0; s < 4; ++s) { if (!(s == 0 ? v0 : s == 1 ? v1 : s == 2 ? u0 : u1) || !G->pole[s]) continue; const Knots &a = s < 2 ? ku : kv, &r = s < 2 ? kv : ku; const double end = s % 2 ? r.hi() : r.lo(), in = s % 2 ? -1 : 1, d0 = dist(evalB(q.u, q.v, nullptr), p); if (d0 <= 1e-10 * std::sqrt(G->step2)) return false;
      double bd = 1e300; UV b = q; const int n = 24; for (int i = 0; i < n; ++i) { UV z; const double x = a.lo() + (a.hi() - a.lo()) * (i + 0.5) / n; (s < 2 ? z.u : z.v) = x; (s < 2 ? z.v : z.u) = end; P3 d[2]; evalB1(z.u, z.v, d); const double g = norm(d[s < 2 ? 1 : 0]); if (!(g > 0)) continue; (s < 2 ? z.v : z.u) = end + in * std::min(d0 / g, 0.2 * (r.hi() - r.lo())); const double e = dist(evalB(z.u, z.v, nullptr), p); if (e < bd) { bd = e; b = z; } }
      if (bd >= 1e300) return false; newtonB(p, b); if (dist(evalB(b.u, b.v, nullptr), p) < d0 * (1 - 1e-9)) { q = b; return true; } }
    return false; }

  struct NearGrid;
  static double toTriangle(const P3& p, const P3& a, const P3& b, const P3& c) {  // (the square)
    auto side = [&](const P3& x, const P3& y) { const P3 w = y - x, e = p - x; const double n = dot(w, w), t = n > 0 ? std::min(1.0, std::max(0.0, dot(e, w) / n)) : 0; const P3 r = e - w * t; return dot(r, r); };
    const P3 u = b - a, v = c - a, e = p - a, n = cross(u, v); const double nn = dot(n, n); if (nn > 0) { const double y = dot(cross(u, e), n), x = dot(cross(e, v), n); if (x >= 0 && y >= 0 && x + y <= nn) { const double h = dot(e, n); return h * h / nn; } }
    return std::min({side(a, b), side(b, c), side(c, a)}); }
  // a piece of the surface in Bezier form, seen from p: q = w (P - p), a + 1 by b + 1 of them. All of the piece lies within the hull of the q / w, and its derivatives within those of theirs
  struct Hom { P3 q; double w; };
  struct Span3 { P3 c; double r; };  // a ball
  static Span3 round3(const P3* x, int n) { P3 l = x[0], h = x[0]; for (int i = 1; i < n; ++i) { l = {std::min(l.x, x[i].x), std::min(l.y, x[i].y), std::min(l.z, x[i].z)}; h = {std::max(h.x, x[i].x), std::max(h.y, x[i].y), std::max(h.z, x[i].z)}; } Span3 b{(l + h) * 0.5, 0}; for (int i = 0; i < n; ++i) { const P3 d = x[i] - b.c; b.r = std::max(b.r, dot(d, d)); } b.r = std::sqrt(b.r); return b; }
  // the least of g h + k h h / 2 for h from lo to hi
  static double drop(double g, double k, double lo, double hi) { const double h = std::min(std::max(-g / k, lo), hi); return g * h + 0.5 * k * h * h; }
  // is every point of the piece near or more away from p? F = q . q - near^2 w^2 (no less than 0 where it is) is a polynomial, twice the degrees of the piece, and lies between the least and the greatest of its Bernstein
  // coefficients; so do its second derivatives. Yes only where that is sure: no coefficient is below 0; or F is convex all over the piece, and then the slope at one point tells how low it can get anywhere. Else the piece is
  // halved; left: how many may still be looked at; sx, sy: where in the piece F is likely the least
  static bool allFar(const Hom* H, int a, int b, double near, int& left, double sx = 0.5, double sy = 0.5) {
    static const auto choose = [] { std::array<std::array<double, 16>, 16> c{}; for (size_t n = 0; n < 16; ++n) { c[n][0] = 1; for (size_t k = 1; k <= n; ++k) c[n][k] = c[n - 1][k - 1] + (k < n ? c[n - 1][k] : 0); } return c; }();
    struct Part { double x0, x1, y0, y1; double F[225]; }; static thread_local std::vector<Part> st; const int na = a + 1, nb = b + 1, da = 2 * a, db = 2 * b, m = db + 1; const double n2 = near * near; double big = 0; size_t top = 0; if (st.size() < 64) st.resize(64);
    { Part& P = st[top++]; P.x0 = P.y0 = 0; P.x1 = P.y1 = 1; for (int k = 0; k < (da + 1) * m; ++k) P.F[k] = 0; Hom h[64]; const auto &ca = choose[(size_t)a], &cb = choose[(size_t)b]; for (int i = 0; i < na; ++i) for (int j = 0; j < nb; ++j) { const Hom& x = H[i * nb + j]; if (!(x.w > 0)) return false; const double f = ca[(size_t)i] * cb[(size_t)j]; h[i * nb + j] = {x.q * f, x.w * f}; big = std::max(big, dot(x.q, x.q) + n2 * x.w * x.w); }
      for (int i = 0; i < na * nb; ++i) for (int j = i; j < na * nb; ++j) P.F[(i / nb + j / nb) * m + i % nb + j % nb] += (i == j ? 1 : 2) * (dot(h[i].q, h[j].q) - n2 * h[i].w * h[j].w); for (int i = 0; i <= da; ++i) for (int j = 0; j <= db; ++j) P.F[i * m + j] /= choose[(size_t)da][(size_t)i] * choose[(size_t)db][(size_t)j]; }
    const double noise = 1e-14 * big; while (top) { if (--left < 0) return false; Part& P = st[top - 1]; const double* F = P.F; double lo = 1e300; for (int k = 0; k < (da + 1) * m; ++k) lo = std::min(lo, F[k]); if (lo >= noise) { --top; continue; } if (std::min({F[0], F[db], F[da * m], F[da * m + db]}) < -noise) return false;
      double A = 1e300, C = 1e300, B0 = 1e300, B1 = -1e300, A1 = 0, C1 = 0; for (int i = 0; i <= da; ++i) for (int j = 0; j <= db; ++j) { const double* f = F + i * m + j; if (i + 2 <= da) { const double z = f[0] - 2 * f[m] + f[2 * m]; A = std::min(A, z); A1 = std::max(A1, std::fabs(z)); } if (j + 2 <= db) { const double z = f[0] - 2 * f[1] + f[2]; C = std::min(C, z); C1 = std::max(C1, std::fabs(z)); } if (i < da && j < db) { const double z = f[0] - f[1] - f[m] + f[m + 1]; B0 = std::min(B0, z); B1 = std::max(B1, z); } }
      A *= da * (da - 1); C *= db * (db - 1); const double B = da * db * std::max(std::fabs(B0), std::fabs(B1)), hx = P.x1 - P.x0, hy = P.y1 - P.y0;
      if (A > 100 * noise && C > 100 * noise && B < (1 - 1e-6) * std::sqrt(A) * std::sqrt(C)) { const double f = 1 - B / (std::sqrt(A) * std::sqrt(C)); double x = std::min(1.0, std::max(0.0, (sx - P.x0) / hx)), y = std::min(1.0, std::max(0.0, (sy - P.y0) / hy)); bool sure = false;
        for (int it = 0; it < 12 && !sure; ++it) { double N[3][8], M[3][8]; bernstein(a, P.x0 + hx * x, N); bernstein(b, P.y0 + hy * y, M); Hom d[6]; for (Hom& z : d) z = {{0, 0, 0}, 0}; static const int o[6][2] = {{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}}; const double sc[6] = {1, hx, hy, hx * hx, hx * hy, hy * hy}; for (int k = 0; k < 6; ++k) for (int i = 0; i < na; ++i) for (int j = 0; j < nb; ++j) { const double z = N[o[k][0]][i] * M[o[k][1]][j] * sc[k]; d[k].q = d[k].q + H[i * nb + j].q * z; d[k].w += H[i * nb + j].w * z; }
          auto in = [&](int k, int l) { return dot(d[k].q, d[l].q) - n2 * d[k].w * d[l].w; }; const double v = in(0, 0), g0 = 2 * in(0, 1), g1 = 2 * in(0, 2); if (v < 0) return false; if (v + drop(g0, f * A, -x, 1 - x) + drop(g1, f * C, -y, 1 - y) >= 0) { sure = true; break; }
          const double h0 = 2 * (in(1, 1) + in(0, 3)), h1 = 2 * (in(1, 2) + in(0, 4)), h2 = 2 * (in(2, 2) + in(0, 5)), det = h0 * h2 - h1 * h1; if (!(h0 > 0 && h2 > 0 && det > 0)) break; const bool fx = (x <= 0 && g0 > 0) || (x >= 1 && g0 < 0), fy = (y <= 0 && g1 > 0) || (y >= 1 && g1 < 0); x += fx ? 0 : fy ? -g0 / h0 : -(g0 * h2 - g1 * h1) / det; y += fy ? 0 : fx ? -g1 / h2 : -(h0 * g1 - h1 * g0) / det; x = std::min(1.0, std::max(0.0, x)); y = std::min(1.0, std::max(0.0, y)); }
        if (!sure) return false; --top; continue; }
      // all but nothing across and long the other way: F is a mean of its columns of coefficients, each of them a polynomial along the piece, and where those are convex, none of them below 0 will do
      auto lines = [&](int deg, int n, int step, int line, double k, double t0) { for (int j = 0; j < n; ++j) { const double* f = F + j * line; double t = t0; bool sure = false; for (int it = 0; it < 12 && !sure; ++it) { double c[16], g = 0, h = 0; for (int i = 0; i <= deg; ++i) c[i] = f[i * step]; for (int r = deg; r > 0; --r) { if (r == 2) h = (c[0] - 2 * c[1] + c[2]) * deg * (deg - 1); if (r == 1) g = deg * (c[1] - c[0]); for (int i = 0; i < r; ++i) c[i] += t * (c[i + 1] - c[i]); }
            if (c[0] < noise) return false; if (c[0] + drop(g, k, -t, 1 - t) >= noise) { sure = true; break; } if (!(h > 0)) return false; t = std::min(1.0, std::max(0.0, t - g / h)); } if (!sure) return false; } return true; };
      if ((A > 100 * noise && lines(da, db + 1, m, 1, A, std::min(1.0, std::max(0.0, (sx - P.x0) / hx)))) || (C > 100 * noise && lines(db, da + 1, 1, m, C, std::min(1.0, std::max(0.0, (sy - P.y0) / hy))))) { --top; continue; }
      // halved the way F bends more
      if (top + 1 > st.size() || std::min(hx, hy) < 1e-6) return false; const bool half = A1 * da * (da - 1) >= C1 * db * (db - 1); Part &L = st[top - 1], &R = st[top++]; R = L; const int deg = half ? da : db, many = half ? db + 1 : da + 1, step = half ? m : 1, line = half ? 1 : m; for (int j = 0; j < many; ++j) { double *l = L.F + j * line, *r = R.F + j * line; for (int k = 0; k < deg; ++k) for (int i = deg; i > k; --i) l[i * step] = 0.5 * (l[i * step] + l[(i - 1) * step]); double t[16], x[16]; for (int i = 0; i <= deg; ++i) x[i] = r[i * step]; for (int k = 0; k <= deg; ++k) { t[deg - k] = x[deg - k]; for (int i = 0; i < deg - k; ++i) x[i] = 0.5 * (x[i] + x[i + 1]); } for (int i = 0; i <= deg; ++i) r[i * step] = t[i]; }
      if (half) L.x1 = R.x0 = 0.5 * (L.x0 + L.x1); else L.y1 = R.y0 = 0.5 * (L.y0 + L.y1); }
    return true; }
  // the Bernstein polynomials of degree n at t, and their first two derivatives
  static void bernstein(int n, double t, double (*N)[8]) { double x[3][8] = {{0}}; x[0][0] = 1; for (int d = 1; d <= n; ++d) { for (int k = 2; k > 0; --k) for (int i = 0; i < 8; ++i) x[k][i] = x[k - 1][i]; for (int i = d; i >= 0; --i) x[0][i] = (i < d ? x[0][i] * (1 - t) : 0) + (i ? x[0][i - 1] * t : 0); }
    for (int i = 0; i <= n; ++i) { auto at = [&](int k, int j) { return j < 0 || j > n - k ? 0.0 : x[k][j]; }; N[0][i] = x[0][i]; N[1][i] = n * (at(1, i - 1) - at(1, i)); N[2][i] = n < 2 ? 0 : n * (n - 1) * (at(2, i - 2) - 2 * at(2, i - 1) + at(2, i)); } }

  // a point beside a surface like a needle (the middle of a ball that rolls along it): may the foot found next to the hint, E away, be kept? Only where no place of the surface is nearer than part of that: every piece lies
  // within r of the two triangles on its corners, and one that is not far enough (always the one of the foot, and those beside it) is asked for itself, allFar. Asked anew all over, such a point took a hundred times as
  // long, and the answer was this one nearly always. All of it is taken from the control points and holds for the whole of a piece; guessed from a few points of it, some were taken for farther than they are
  // (far from the origin and close to the surface, the distances are but the rounding of the coordinates: never sure)
  // Asked again from close by (the ball goes on by a little), only the pieces that were not far off the last time are looked at: all others can have come nearer by no more than p has moved
  bool noneNearer(const P3& p, double E, const NearGrid& G, double part = 1 - 1e-9, int most = 200, const UV* foot = nullptr) const {
    const std::shared_ptr<const Pieces> C = pieces(G); const int ns = C->across; if (C->r.empty() || E < 1e-12 * std::max({std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)})) return false; const double near = E * part;
    auto clear = [&](size_t k, double near) { const P3 z = p - C->mid[k]; const double far = near + C->wide[k]; if (dot(z, z) > far * far) return true; for (const Slab& t : C->slab[k]) { const double x = dot(p - cp[0], t.n); if (x < t.lo - near || x > t.hi + near) return true; } const size_t c = k / (size_t)ns * (size_t)(ns + 1) + k % (size_t)ns; const P3 *a = &C->p[c], *b = a + ns + 1; const double f = near + C->r[k]; return toTriangle(p, a[0], a[1], b[1]) > f * f && toTriangle(p, a[0], b[1], b[0]) > f * f; };
    struct Last { long long id = 0; P3 p; double far = 0; int n = 0; size_t k[96]; }; static thread_local Last last[4]; static thread_local unsigned turn = 0; int at = 0; while (at < 4 && last[at].id != C->id) ++at; if (at == 4) at = (int)(turn++ & 3); Last& W = last[at];  // (the two sides of a ball take turns)
    if (W.id != C->id || !((near + dist(p, W.p)) * (1 + 1e-9) < W.far)) { W.id = 0; W.p = p; W.far = 1.5 * near; W.n = 0; bool all = true;
      for (size_t b = 0; b < C->ball.size() && all; ++b) { const P3 z = p - C->ball[b]; const double far = W.far + C->round[b]; if (dot(z, z) > far * far) continue; for (size_t k = b * 16; k < std::min(C->r.size(), b * 16 + 16); ++k) { if (clear(k, W.far)) continue; if (W.n == 96) { all = false; break; } W.k[W.n++] = k; } }
      if (all) W.id = C->id; else { W.n = 0; W.far = 0; for (size_t b = 0; b < C->ball.size(); ++b) { const P3 z = p - C->ball[b]; const double far = near + C->round[b]; if (dot(z, z) > far * far) continue; for (size_t k = b * 16; k < std::min(C->r.size(), b * 16 + 16); ++k) { if (clear(k, near)) continue; if (W.n == 96) return false; W.k[W.n++] = k; } } } }
    for (int i = 0; i < W.n; ++i) { const size_t k = W.k[i]; if (clear(k, near)) continue; Hom H[64]; const size_t l = k / (size_t)ns, m = k % (size_t)ns; double x = 0.5, y = 0.5; if (foot) { const double a = G.needle != 2 ? foot->v : foot->u, b = G.needle != 2 ? foot->u : foot->v; x = (a - C->x[l]) / (C->x[l + 1] - C->x[l]); y = (b - C->y[m]) / (C->y[m + 1] - C->y[m]); }
      net(*C, G.needle != 2, (int)l, (int)m, p, H); if (!allFar(H, C->dl, C->ds, near, most, x, y)) return false; }
    return true; }

  // q, E away from p: is no place of the surface nearer than half of that? Yes only where that is sure (asked of a surface that is no needle only from the fiftieth time on: the pieces take as long to make as so many searches)
  // (the faces on both sides of an edge, and every solid that has the edge, ask for the same points: what was sure once is kept, by each thread for itself, by a hash of the surface, the point and E. 0.6 MB)
  bool noneHalfAsNear(const P3& p, const UV& q, double E) const {
    const std::shared_ptr<const NearGrid> G = nearGrid(); if (!worthPieces(*G)) return false; struct Sure { long long id = 0; double x = 0, y = 0, z = 0, E = 0; }; static thread_local std::vector<Sure> T(16384); const long long id = pieces(*G)->id;
    unsigned long long h = 0x9e3779b97f4a7c15ull ^ (unsigned long long)id, b; for (double v : {p.x, p.y, p.z, E}) { std::memcpy(&b, &v, sizeof b); h = (h ^ b) * 0xff51afd7ed558ccdull; h ^= h >> 32; } Sure& a = T[(size_t)(h >> 7) & 16383]; if (a.id == id && a.x == p.x && a.y == p.y && a.z == p.z && a.E == E) return true;
    if (!noneNearer(p, E, *G, 0.5, 120, &q)) return false; a = {id, p.x, p.y, p.z, E}; return true; }
  static bool worthPieces(const NearGrid& G) { return G.needle || std::atomic_load(&G.cut) || G.asked.fetch_add(1) >= 50; }
  // held at a side of the surface, off which it would come nearer still
  bool atSide(const P3& p, const UV& q) const { const bool u0 = !closedU && q.u <= ku.lo(), u1 = !closedU && q.u >= ku.hi(), v0 = !closedV && q.v <= kv.lo(), v1 = !closedV && q.v >= kv.hi(); if (!u0 && !u1 && !v0 && !v1) return false; P3 d[2]; const P3 e = evalB1(q.u, q.v, d) - p; const double gu = dot(e, d[0]), gv = dot(e, d[1]), a = 1e-6 * norm(e) * norm(d[0]), b = 1e-6 * norm(e) * norm(d[1]); return (u0 && gu > a) || (u1 && gu < -a) || (v0 && gv > b) || (v1 && gv < -b); }

  UV nearestB(const P3& p, const UV* hint) const {
    UV foot; double held = -1;  // held: how far the foot by the hint is, where it did settle and could not be told at once to be the nearest
    auto beside = [&](UV q) { if (offPole(p, q)) { if (closedU) q.u += periodU() * std::round((hint->u - q.u) / periodU()); if (closedV) q.v += periodV() * std::round((hint->v - q.v) / periodV()); } return q; };
    if (hint) { UV q = *hint; bool there = newtonB(p, q); if (there) { const std::shared_ptr<const NearGrid> M = nearGrid(); const P3 e = evalB(q.u, q.v, nullptr) - p;
        // (at a side, as well: from a point beside a strip the other side of it may be the nearer)
        if (dot(e, e) > 1e-10 * M->step2 && (M->needle || atSide(p, q))) { there = worthPieces(*M) && noneNearer(p, norm(e), *M, 1 - 1e-9, 200, &q); if (!there) { foot = q; held = norm(e); } } } if (there) return beside(q); }
    // the best few of a grid, then Newton from each. The grid is made once a surface; blocks of 8 x 8 points with boxes
    const std::shared_ptr<const NearGrid> G = nearGrid(); struct C { double d; int k; }; static thread_local std::vector<C> bl; auto fill = [&]() { bl.clear(); for (size_t b = 0; b < G->box.size(); ++b) { const P3 &l = G->box[b][0], &h = G->box[b][1]; const double x = std::max({l.x - p.x, p.x - h.x, 0.0}), y = std::max({l.y - p.y, p.y - h.y, 0.0}), z = std::max({l.z - p.z, p.z - h.z, 0.0}); bl.push_back({x * x + y * y + z * z, (int)b}); } };
    C top[24]; int n = 0; const int nv = (int)G->gv.size(), nu = (int)G->gu.size(), bv = (nv + 7) / 8; auto less = [](const C& a, const C& b) { return a.d > b.d; };
    auto pick = [&](const int N) { fill(); n = 0; std::make_heap(bl.begin(), bl.end(), less); while (!bl.empty()) { std::pop_heap(bl.begin(), bl.end(), less); const C b = bl.back(); bl.pop_back(); if (n == N && b.d >= top[N - 1].d) break; const int i0 = b.k / bv * 8, j0 = b.k % bv * 8; for (int i = i0; i < std::min(nu, i0 + 8); ++i) for (int j = j0; j < std::min(nv, j0 + 8); ++j) { const P3 e = G->p[(size_t)(i * nv + j)] - p; const double d = dot(e, e); if (n == N && d >= top[N - 1].d) continue; int k = n < N ? n++ : N - 1; while (k > 0 && top[k - 1].d > d) { top[k] = top[k - 1]; --k; } top[k] = {d, i * nv + j}; } } };
    pick(6);
    UV best{G->gu[(size_t)(top[0].k / nv)], G->gv[(size_t)(top[0].k % nv)]}; double bd = 1e300; for (int i = 0; i < n; ++i) { UV q{G->gu[(size_t)(top[i].k / nv)], G->gv[(size_t)(top[i].k % nv)]}; newtonB(p, q); offPole(p, q); const P3 e = evalB(q.u, q.v, nullptr) - p; if (dot(e, e) < bd) { bd = dot(e, e); best = q; } if (bd <= 1e-20 * G->step2) break; }  // (as good as on the surface: no other place is nearer)
    const bool sure = G->needle && bd > 1e-10 * G->step2 && noneNearer(p, std::sqrt(bd), *G, 1 - 1e-9, 200, &best);  // (then there is no more to look for)
    // the six may all lie on the next turn of a spring (00000531): those that are no neighbours of theirs, as far as they can be nearer
    if (!sure && bd > 1e-10 * G->step2) { int used[24], m = 6; const int n0 = n; for (int i = 0; i < n0; ++i) used[i] = top[i].k; if (n0 == 6) { pick(24); const double far = std::sqrt(bd) + std::sqrt(G->step2); for (int i = 6; i < n && top[i].d < far * far; ++i) { bool by = false; for (int j = 0; j < m && !by; ++j) by = std::abs(used[j] / nv - top[i].k / nv) <= 2 && std::abs(used[j] % nv - top[i].k % nv) <= 2; if (by) continue; used[m++] = top[i].k; UV q{G->gu[(size_t)(top[i].k / nv)], G->gv[(size_t)(top[i].k % nv)]}; newtonB(p, q); offPole(p, q); const P3 e = evalB(q.u, q.v, nullptr) - p; if (dot(e, e) < bd * (1 - 1e-9)) { bd = dot(e, e); best = q; } } } }
    // a side drawn together to a point: the points of the grid round it may all be farther than those round another such side, and there are as many of those
    if (!sure && bd > 1e-10 * G->step2) for (int i = 0; i < 4; ++i) { if (!G->pole[i]) continue; UV q{i == 2 ? ku.lo() : i == 3 ? ku.hi() : best.u, i == 0 ? kv.lo() : i == 1 ? kv.hi() : best.v}; P3 e = evalB(q.u, q.v, nullptr) - p; if (!(dot(e, e) < bd * (1 - 1e-9))) continue; offPole(p, q); e = evalB(q.u, q.v, nullptr) - p; bd = dot(e, e); best = q; }
    // The nearest points of the grid may all lie on one side of a thin body, and the foot on the other; or a bend lies between two of them. So from every
    // point of the grid (a finer one, where that has few points to a span) that is nearer than those beside it one way or the other, as far as its foot can be nearer than what is found
    if (!sure && bd > 1e-10 * G->step2) { const std::shared_ptr<const FullGrid> A = fullGrid(*G); const int mu = A->p.empty() ? 0 : (int)A->u.size(), mv = (int)A->v.size(); static thread_local std::vector<double> D; D.resize(A->p.size()); for (size_t i = 0; i < D.size(); ++i) { const P3 e = A->p[i] - p; D[i] = dot(e, e); }
      C low[12]; int m = 0; const double far = std::sqrt(bd) + A->step; for (int i = 0; i < mu; ++i) for (int j = 0; j < mv; ++j) { const double d = D[(size_t)(i * mv + j)]; if (d > far * far || (m == 12 && d >= low[11].d)) continue; auto less = [&](int x, int y) { if (closedU) x = x < 0 ? x + mu - 1 : x >= mu ? x - mu + 1 : x; if (closedV) y = y < 0 ? y + mv - 1 : y >= mv ? y - mv + 1 : y; return x >= 0 && y >= 0 && x < mu && y < mv && D[(size_t)(x * mv + y)] < d; };
        if ((less(i - 1, j) || less(i + 1, j)) && (less(i, j - 1) || less(i, j + 1))) continue; int k = m < 12 ? m++ : 11; while (k > 0 && low[k - 1].d > d) { low[k] = low[k - 1]; --k; } low[k] = {d, i * mv + j}; }
      for (int i = 0; i < m; ++i) { UV q{A->u[(size_t)(low[i].k / mv)], A->v[(size_t)(low[i].k % mv)]}; if (std::fabs(q.u - best.u) <= 1e-3 * periodU() && std::fabs(q.v - best.v) <= 1e-3 * periodV()) continue; newtonB(p, q); offPole(p, q); const P3 e = evalB(q.u, q.v, nullptr) - p; if (dot(e, e) < bd * (1 - 1e-9)) { bd = dot(e, e); best = q; if (bd <= 1e-20 * G->step2) break; } } }
    // close to the surface and yet not on it: another part of it may run by a little beside the one that was found (a wall that all but closes on itself), and the point lie on that. Every cell of the grid that comes as near is asked
    if (!sure && bd > 1e-10 * G->step2 && bd < G->step2) { struct Cell { double d; int i, j; }; std::vector<Cell> c; const double r = std::sqrt(bd); fill(); for (const C& b : bl) { const double w = dist(G->box[(size_t)b.k][0], G->box[(size_t)b.k][1]); if (b.d > (r + w) * (r + w) && b.d > 4 * G->step2) continue; const int i0 = b.k / bv * 8, j0 = b.k % bv * 8; for (int i = i0; i < std::min(nu - 1, i0 + 8); ++i) for (int j = j0; j < std::min(nv - 1, j0 + 8); ++j) { Box x; for (int a = 0; a < 4; ++a) x.add(G->p[(size_t)((i + (a & 1)) * nv + j + (a >> 1))]); x.grow(0.35 * x.size()); const double dx = std::max({x.lo.x - p.x, p.x - x.hi.x, 0.0}), dy = std::max({x.lo.y - p.y, p.y - x.hi.y, 0.0}), dz = std::max({x.lo.z - p.z, p.z - x.hi.z, 0.0}); if (dx * dx + dy * dy + dz * dz <= bd) { const P3 m = (x.lo + x.hi) * 0.5 - p; c.push_back({dot(m, m), i, j}); } } }
      const size_t most = std::min<size_t>(32, c.size()); std::partial_sort(c.begin(), c.begin() + (long long)most, c.end(), [](const Cell& a, const Cell& b) { return a.d < b.d; }); for (size_t k = 0; k < most && bd > 1e-10 * G->step2; ++k) { UV q; double qd = 1e300; const double u0 = G->gu[(size_t)c[k].i], v0 = G->gv[(size_t)c[k].j], du = G->gu[(size_t)c[k].i + 1] - u0, dv = G->gv[(size_t)c[k].j + 1] - v0; for (double a : {0.17, 0.5, 0.83}) for (double b : {0.17, 0.5, 0.83}) { const UV z{u0 + a * du, v0 + b * dv}; const P3 e = evalB(z.u, z.v, nullptr) - p; if (dot(e, e) < qd) { qd = dot(e, e); q = z; } } newtonB(p, q); const P3 e = evalB(q.u, q.v, nullptr) - p; if (dot(e, e) < bd * (1 - 1e-9)) { bd = dot(e, e); best = q; } } }
    // straight one way (a curve drawn to a point, or to another curve) and wound like a spring: the grid has two points to a line, and its nearest ones lie on other turns. Line by line then, and from the few lines that come nearest
    if (!sure && bd > 1e-10 * G->step2 && ((kv.deg == 1 && kv.count() == 2 && nu > 60) || (ku.deg == 1 && ku.count() == 2 && nv > 60))) { const bool alongV = kv.deg == 1 && kv.count() == 2; const int m = alongV ? nu : nv, l = alongV ? nv : nu; static thread_local std::vector<std::pair<double, double>> D; D.resize((size_t)m); const std::vector<double>& x = alongV ? G->gv : G->gu; const double x0 = x.front(), dx = x.back() - x0, t0 = ((alongV ? kv : ku).lo() - x0) / dx, t1 = ((alongV ? kv : ku).hi() - x0) / dx;  // (the rows at a point lie a little inside)
      for (int i = 0; i < m; ++i) { const P3 &a = G->p[(size_t)(alongV ? i * nv : i)], &b = G->p[(size_t)(alongV ? i * nv + l - 1 : (l - 1) * nv + i)], d = b - a, e = p - a; const double t = dot(d, d) > 0 ? std::min(t1, std::max(t0, dot(e, d) / dot(d, d))) : 0; const P3 r = e - d * t; D[(size_t)i] = {dot(r, r), t}; }
      std::vector<std::pair<double, int>> low; for (int i = 0; i < m; ++i) if ((i == 0 || D[(size_t)i].first <= D[(size_t)i - 1].first) && (i + 1 == m || D[(size_t)i].first <= D[(size_t)i + 1].first)) low.push_back({D[(size_t)i].first, i}); std::sort(low.begin(), low.end()); for (size_t k = 0; k < low.size() && k < 12 && bd > 1e-20 * G->step2; ++k) { const size_t i = (size_t)low[k].second; const double y = x0 + D[i].second * dx; UV q = alongV ? UV{G->gu[i], y} : UV{y, G->gv[i]}; newtonB(p, q); offPole(p, q); const P3 e = evalB(q.u, q.v, nullptr) - p; if (dot(e, e) < bd * (1 - 1e-9)) { bd = dot(e, e); best = q; } } }
    if (!sure && G->needle && bd > 1e-20 * G->step2) for (int k = -1; k < 3; ++k) { UV q = best; if (k >= 0) { (G->needle == 1 ? q.v : q.u) = G->needle == 1 ? kv.lo() + periodV() * (0.2 + 0.3 * k) : ku.lo() + periodU() * (0.2 + 0.3 * k); } newtonIn(p, q); const P3 e = evalB(q.u, q.v, nullptr) - p; if (dot(e, e) < bd * (1 - 1e-9)) { bd = dot(e, e); best = q; } if (bd <= 1e-20 * G->step2) break; }
    if (held >= 0 && std::sqrt(bd) >= held * (1 - 1e-9)) return beside(foot);  // (the same foot whether the pieces were asked or all was searched: when they are made hangs on how many asked before, and so on the threads)
    if (hint) { P3 d[2]; evalB1(best.u, best.v, d);  // a side drawn together to a point: the parameter along it is not told by the point, that of the hint is kept
      const bool pu = norm(d[0]) * periodU() < 1e-7 * norm(d[1]) * periodV(), pv = norm(d[1]) * periodV() < 1e-7 * norm(d[0]) * periodU(); if (pu != pv) { UV q = best; (pu ? q.u : q.v) = pu ? hint->u : hint->v; if (!closedU) q.u = std::min(std::max(q.u, ku.lo()), ku.hi()); if (!closedV) q.v = std::min(std::max(q.v, kv.lo()), kv.hi()); UV z = q; if (closedU) z.u -= periodU() * std::floor((z.u - ku.lo()) / periodU()); if (closedV) z.v -= periodV() * std::floor((z.v - kv.lo()) / periodV()); const P3 e = evalB(z.u, z.v, nullptr) - p; if (std::sqrt(dot(e, e)) <= std::sqrt(bd) + 1e-7 * std::sqrt(G->step2)) return q; } }
    if (closedU) { const double T = periodU(); best.u -= T * std::floor((best.u - ku.lo()) / T); if (hint) best.u += T * std::round((hint->u - best.u) / T); }
    if (closedV) { const double T = periodV(); best.v -= T * std::floor((best.v - kv.lo()) / T); if (hint) best.v += T * std::round((hint->v - best.v) / T); }
    return best; }
  struct FullGrid { std::vector<double> u, v; std::vector<P3> p; double step = 0; };
  // cut across at x (and lengthwise into strips, at y); p: the corners, line by line across; mid: the middle of the hull of a piece, all of it within wide of that, and within r of the two triangles on its corners. ball, round: round
  // sixteen pieces, one after another. slab: across the lines of a piece one way and the other, a direction in the surface and the reach of the hull along it (pieces side by side, narrow and bent the long way, are told apart by that at once). ml, ms: what makes the Bezier points of a piece out of the control points from sl, ss on (degrees dl, ds; l: along x).
  struct Slab { P3 n; double lo, hi; }; struct Pieces { std::vector<std::array<Slab, 2>> slab; std::vector<double> x, y, r, wide, round, ml, ms; std::vector<P3> p, mid, ball; std::vector<int> sl, ss; int across = 0, dl = 0, ds = 0; long long id = 0; };
  struct NearGrid { std::vector<double> gu, gv; std::vector<P3> p; std::vector<std::array<P3, 2>> box; double step2 = 0; int needle = 0;  // 1: far longer along v than along u, 2: along u
    double range[4] = {0, 0, 0, 0}; bool pole[4] = {false, false, false, false}; mutable std::shared_ptr<const FullGrid> full; mutable std::shared_ptr<const Pieces> cut; mutable std::atomic<int> asked{0}; std::array<P3, 3> mark; size_t n = 0; };  // mark, n: what surface it was made of (a changed copy makes its own)
  // (made when it is first asked for, by any thread: whoever copies the surface meanwhile must not read it half written)
  struct GridOf { std::shared_ptr<const NearGrid> p; GridOf() {} GridOf(const GridOf& o) : p(std::atomic_load(&o.p)) {} GridOf(GridOf&& o) noexcept : p(std::move(o.p)) {} GridOf& operator=(const GridOf& o) { if (this != &o) p = std::atomic_load(&o.p); return *this; } GridOf& operator=(GridOf&& o) noexcept { p = std::move(o.p); return *this; } };
  mutable GridOf ng;
  // the grid if it is made already, and of this surface as it is now
  std::shared_ptr<const NearGrid> gridMade() const {
    const std::array<P3, 3> m{cp[0], cp[cp.size() / 2], cp.back()}; std::shared_ptr<const NearGrid> g = std::atomic_load(&ng.p); if (g && g->n == cp.size() && g->range[0] == ku.lo() && g->range[1] == ku.hi() && g->range[2] == kv.lo() && g->range[3] == kv.hi()) { bool same = true; for (size_t i = 0; i < 3; ++i) if (m[i].x != g->mark[i].x || m[i].y != g->mark[i].y || m[i].z != g->mark[i].z) same = false; if (same) return g; } return nullptr; }
  std::shared_ptr<const NearGrid> nearGrid() const {
    if (auto g = gridMade()) return g; const std::array<P3, 3> m{cp[0], cp[cp.size() / 2], cp.back()};
    auto G = std::make_shared<NearGrid>(); G->mark = m; G->n = cp.size(); auto axis = [](const Knots& k) { std::vector<double> x = grid(k); int spans = 0; for (int i = k.deg; i < k.count(); ++i) if (k.t[(size_t)i + 1] > k.t[(size_t)i]) ++spans; const int m0 = 2 * std::max(1, k.deg - 1), m1 = spans > 40 ? 2 : spans > 12 ? 4 : m0; if (m1 >= m0) return x; std::vector<double> y; for (int i = k.deg; i < k.count(); ++i) { const double a = k.t[(size_t)i], b = k.t[(size_t)i + 1]; if (b > a) for (int j = 0; j < m1; ++j) y.push_back(a + (b - a) * j / m1); } y.push_back(k.hi()); return y; };
    G->gu = axis(ku); G->gv = axis(kv); G->range[0] = ku.lo(); G->range[1] = ku.hi(); G->range[2] = kv.lo(); G->range[3] = kv.hi();
    // a side drawn together to a point: its row is one point many times over, and no search gets away from there. A row a little inside instead
    { const int cu = ku.count(), cv = kv.count(); double all = 0; for (const P3& q : cp) all = std::max(all, dist(q, cp[0])); auto one = [&](bool alongU, int fix) { const P3 a = alongU ? cp[(size_t)fix] : cp[(size_t)(fix * cv)]; for (int i = 0; i < (alongU ? cu : cv); ++i) if (dist(alongU ? cp[(size_t)(i * cv + fix)] : cp[(size_t)(fix * cv + i)], a) > 1e-7 * all) return false; return true; };
      auto in = [](std::vector<double>& x, bool low) { const size_t k = x.size(); if (k < 2) return; if (low) x[0] += 0.3 * (x[1] - x[0]); else x[k - 1] -= 0.3 * (x[k - 1] - x[k - 2]); }; bool* P = G->pole; P[0] = one(true, 0); P[1] = one(true, cv - 1); P[2] = one(false, 0); P[3] = one(false, cu - 1); if (P[0]) in(G->gv, true); if (P[1]) in(G->gv, false); if (P[2]) in(G->gu, true); if (P[3]) in(G->gu, false); }  // pole: v low, v high, u low, u high
    const int nu = (int)G->gu.size(), nv = (int)G->gv.size(), nc = kv.count(); G->p.resize((size_t)nu * (size_t)nv); std::vector<double> bv((size_t)nv * 26); std::vector<int> sv((size_t)nv); double B[3][26]; for (int j = 0; j < nv; ++j) { sv[(size_t)j] = kv.span(G->gv[(size_t)j]); kv.basis(sv[(size_t)j], G->gv[(size_t)j], B, false); std::copy(B[0], B[0] + kv.deg + 1, bv.begin() + j * 26); }
    std::vector<P3> row((size_t)nc); std::vector<double> rw((size_t)nc); for (int i = 0; i < nu; ++i) { const int su = ku.span(G->gu[(size_t)i]); ku.basis(su, G->gu[(size_t)i], B, false); for (int c = 0; c < nc; ++c) { P3 a; double z = 0; for (int k = 0; k <= ku.deg; ++k) { const size_t id = (size_t)((su - ku.deg + k) * nc + c); const double q = B[0][k] * (w.empty() ? 1 : w[id]); a = a + cp[id] * q; z += q; } row[(size_t)c] = a; rw[(size_t)c] = z; }
      for (int j = 0; j < nv; ++j) { P3 a; double z = 0; for (int k = 0; k <= kv.deg; ++k) { const size_t c = (size_t)(sv[(size_t)j] - kv.deg + k); const double q = bv[(size_t)(j * 26 + k)]; a = a + row[c] * q; z += rw[c] * q; } G->p[(size_t)(i * nv + j)] = a * (1 / z); } }
    double big = 0; for (int i = 0; i < nu; i += 8) for (int j = 0; j < nv; j += 8) { P3 l{1e300, 1e300, 1e300}, h{-1e300, -1e300, -1e300}; for (int a = i; a < std::min(nu, i + 8); ++a) for (int b = j; b < std::min(nv, j + 8); ++b) { const P3& q = G->p[(size_t)(a * nv + b)]; l = {std::min(l.x, q.x), std::min(l.y, q.y), std::min(l.z, q.z)}; h = {std::max(h.x, q.x), std::max(h.y, q.y), std::max(h.z, q.z)}; } G->box.push_back({l, h}); }
    for (int i = 0; i + 1 < nu; ++i) for (int j = 0; j + 1 < nv; ++j) { const P3 e = G->p[(size_t)(i * nv + j)] - G->p[(size_t)((i + 1) * nv + j + 1)]; big += dot(e, e); } G->step2 = big / std::max(1, (nu - 1) * (nv - 1)); { double lu = 0, lv = 0; for (int j = 0; j < nv; ++j) { double l = 0; for (int i = 0; i + 1 < nu; ++i) l += dist(G->p[(size_t)(i * nv + j)], G->p[(size_t)((i + 1) * nv + j)]); lu = std::max(lu, l); } for (int i = 0; i < nu; ++i) { double l = 0; for (int j = 0; j + 1 < nv; ++j) l += dist(G->p[(size_t)(i * nv + j)], G->p[(size_t)(i * nv + j + 1)]); lv = std::max(lv, l); } G->needle = lv > 100 * lu ? 1 : lu > 100 * lv ? 2 : 0; } std::shared_ptr<const NearGrid> r = G; std::atomic_store(&ng.p, r); return r; }
  // all of the points once more, four to a span or more, for the search that asks every one of them (made when that is first needed); none of a surface with very many
  std::shared_ptr<const FullGrid> fullGrid(const NearGrid& N) const {
    if (auto g = std::atomic_load(&N.full)) return g; auto A = std::make_shared<FullGrid>(); auto dense = [](const Knots& k) { std::vector<double> y; const int m = std::max(4, 2 * (k.deg - 1)); for (int i = k.deg; i < k.count(); ++i) { const double a = k.t[(size_t)i], b = k.t[(size_t)i + 1]; if (b > a) for (int j = 0; j < m; ++j) y.push_back(a + (b - a) * j / m); } y.push_back(k.hi()); return y; }; A->u = dense(ku); A->v = dense(kv);
    if (A->u.size() * A->v.size() <= 4000) { if (A->u.size() == N.gu.size() && A->v.size() == N.gv.size() && !N.pole[0] && !N.pole[1] && !N.pole[2] && !N.pole[3]) A->p = N.p; else for (double u : A->u) for (double v : A->v) A->p.push_back(evalB(u, v, nullptr)); const size_t mv = A->v.size(); for (size_t i = 0; i + mv < A->p.size(); ++i) if ((i + 1) % mv) A->step = std::max({A->step, dist(A->p[i], A->p[i + mv + 1]), dist(A->p[i + 1], A->p[i + mv])}); }
    std::shared_ptr<const FullGrid> r = A; std::atomic_store(&N.full, r); return r; }

  void net(const Pieces& C, bool alongV, int l, int s, const P3& p, Hom* H) const {
    const int a = C.dl + 1, b = C.ds + 1, nc = kv.count(), i0 = C.sl[(size_t)l], j0 = C.ss[(size_t)s]; const double *A = &C.ml[(size_t)(l * a * a)], *B = &C.ms[(size_t)(s * b * b)]; Hom T[64];
    for (int i = 0; i < a; ++i) for (int j = 0; j < b; ++j) { const size_t id = (size_t)(alongV ? (j0 + j) * nc + i0 + i : (i0 + i) * nc + j0 + j); const double z = w.empty() ? 1 : w[id]; T[i * b + j] = {(cp[id] - p) * z, z}; } Hom X[64];
    for (int i = 0; i < a; ++i) for (int j = 0; j < b; ++j) { Hom x{{0, 0, 0}, 0}; for (int k = 0; k < a; ++k) { x.q = x.q + T[k * b + j].q * A[i * a + k]; x.w += T[k * b + j].w * A[i * a + k]; } X[i * b + j] = x; }
    for (int i = 0; i < a; ++i) for (int j = 0; j < b; ++j) { Hom x{{0, 0, 0}, 0}; for (int k = 0; k < b; ++k) { x.q = x.q + X[i * b + k].q * B[j * b + k]; x.w += X[i * b + k].w * B[j * b + k]; } H[i * b + j] = x; } if (w.empty()) for (int i = 0; i < a * b; ++i) H[i].w = 1; }

  std::shared_ptr<const Pieces> pieces(const NearGrid& N) const {
    if (auto g = std::atomic_load(&N.cut)) return g; auto C = std::make_shared<Pieces>(); const bool alongV = N.needle != 2; const Knots &kl = alongV ? kv : ku, &ks = alongV ? ku : kv; C->dl = kl.deg; C->ds = ks.deg;
    auto cuts = [](const Knots& k, int m) { std::vector<double> y; for (int i = k.deg; i < k.count(); ++i) { const double a = k.t[(size_t)i], b = k.t[(size_t)i + 1]; if (b > a) for (int j = 0; j < m; ++j) y.push_back(a + (b - a) * j / m); } y.push_back(k.hi()); return y; };
    auto bezier = [](const Knots& k, const std::vector<double>& x, std::vector<double>& M, std::vector<int>& from) { const int d = k.deg; M.clear(); from.clear(); for (size_t c = 0; c + 1 < x.size(); ++c) { const int s = k.span(0.5 * (x[c] + x[c + 1])); from.push_back(s - d); for (int i = 0; i <= d; ++i) { double v[8][8] = {{0}}; for (int j = 0; j <= d; ++j) v[j][j] = 1; for (int r = 1; r <= d; ++r) { const double t = r <= d - i ? x[c] : x[c + 1]; for (int j = d; j >= r; --j) { const double lo = k.t[(size_t)(s - d + j)], hi = k.t[(size_t)(s + 1 + j - r)], z = (t - lo) / (hi - lo); for (int q = 0; q <= d; ++q) v[j][q] = (1 - z) * v[j - 1][q] + z * v[j][q]; } } for (int q = 0; q <= d; ++q) M.push_back(v[d][q]); } } };
    // finer until no piece bends by more than about a sixteenth of its length (half a radian), or an eighth of its width (twice as much, where they would be too many)
    if (kl.deg < 8 && ks.deg < 8) { int ml = std::max(1, kl.deg - 1), ms = std::max(1, ks.deg - 1); double big = 0; for (const P3& q : cp) big = std::max({big, std::fabs(q.x), std::fabs(q.y), std::fabs(q.z)}); const int a = C->dl, b = C->ds;
      for (;;) { C->x = cuts(kl, ml); C->y = cuts(ks, ms); const size_t nl = C->x.size() - 1, ns = C->y.size() - 1, many = nl * ns; C->r.clear(); C->slab.clear(); C->wide.clear(); C->mid.clear(); if (many > 8000) break; C->across = (int)ns; bezier(kl, C->x, C->ml, C->sl); bezier(ks, C->y, C->ms, C->ss); C->p.assign((nl + 1) * (ns + 1), P3{}); double bl = 0, bs = 0; bool good = true;
        for (size_t l = 0; l < nl && good; ++l) for (size_t s = 0; s < ns; ++s) { Hom H[64]; P3 e[64]; net(*C, alongV, (int)l, (int)s, cp[0], H); for (int i = 0; i < (a + 1) * (b + 1); ++i) { good = good && H[i].w > 0; e[i] = H[i].q * (1 / H[i].w) + cp[0]; } if (!good) break; auto at = [&](int i, int j) { return e[i * (b + 1) + j]; }; const P3 a0 = at(0, 0), a1 = at(0, b), b0 = at(a, 0), b1 = at(a, b); P3* c = &C->p[l * (ns + 1) + s]; c[0] = a0; c[1] = a1; c[ns + 1] = b0; c[ns + 2] = b1;
          double off = 0, of2 = 0, far = 0; for (int i = 0; i <= a; ++i) for (int j = 0; j <= b; ++j) { const double x = (double)i / a, y = (double)j / b; off = std::max(off, dist(at(i, j), at(0, j) * (1 - x) + at(a, j) * x)); of2 = std::max(of2, dist(at(i, j), at(i, 0) * (1 - y) + at(i, b) * y)); far = std::max(far, dist(at(i, j), a0 * ((1 - x) * (1 - y)) + a1 * ((1 - x) * y) + b0 * (x * (1 - y)) + b1 * (x * y))); }
          const double ll = std::max(dist(a0, b0), dist(a1, b1)) + 1e-300, ls = std::max(dist(a0, a1), dist(b0, b1)) + 1e-300; bl = std::max(bl, 0.6 * off / ll); bs = std::max(bs, 0.6 * of2 / ls); const Span3 h = round3(e, (a + 1) * (b + 1)); const double noise = 1e-14 * big; C->mid.push_back(h.c); C->wide.push_back(h.r + noise);
          { const P3 u = (b0 - a0) + (b1 - a1), v = (a1 - a0) + (b1 - b0), m = cross(u, v); std::array<Slab, 2> t; for (int k = 0; k < 2; ++k) { const P3 x = cross(m, k ? v : u); const double z = norm(x); t[(size_t)k] = {z > 0 ? x * (1 / z) : P3{0, 0, 0}, 1e300, -1e300}; for (int i = 0; i < (a + 1) * (b + 1); ++i) { const double y = dot(e[i] - cp[0], t[(size_t)k].n); t[(size_t)k].lo = std::min(t[(size_t)k].lo, y - noise); t[(size_t)k].hi = std::max(t[(size_t)k].hi, y + noise); } } C->slab.push_back(t); }
          C->r.push_back(far + (w.empty() ? 0.25 : 0.5) * norm(a0 - a1 - b0 + b1) + noise); }  // (the bilinear face on the corners is within a quarter of its twist of the triangles; with weights the points of the hull mix it by another half at most)
        if (!good) { C->r.clear(); break; } const bool l2 = bl > 1.0 / 16, s2 = bs > 1.0 / 8; if ((l2 || s2) && !(many * (l2 ? 2 : 1) * (s2 ? 2 : 1) > 8000 && bl <= 1.0 / 8 && bs <= 1.0 / 4)) { if (l2) ml *= 2; if (s2) ms *= 2; continue; } break; } }
    const size_t ns = (size_t)C->across; for (size_t b = 0; b < C->r.size(); b += 16) { const size_t e = std::min(C->r.size(), b + 16); P3 c; for (size_t k = b; k < e; ++k) c = c + C->mid[k] * (1.0 / (double)(e - b)); double w0 = 0; for (size_t k = b; k < e; ++k) { const size_t q = k / ns * (ns + 1) + k % ns; double z = dist(C->mid[k], c) + C->wide[k], y = 0; for (size_t i : {q, q + 1, q + ns + 1, q + ns + 2}) y = std::max(y, dist(C->p[i], c) + C->r[k]); w0 = std::max(w0, std::min(z, y)); } C->ball.push_back(c); C->round.push_back(w0); }
    static std::atomic<long long> made{0}; C->id = ++made; std::shared_ptr<const Pieces> r = C; std::atomic_store(&N.cut, r); return r; }

  static std::vector<double> grid(const Knots& k) { std::vector<double> g; const int m = 2 * std::max(1, k.deg - 1); for (int i = k.deg; i < k.count(); ++i) { const double a = k.t[(size_t)i], b = k.t[(size_t)i + 1]; if (b > a) for (int j = 0; j < m; ++j) g.push_back(a + (b - a) * j / m); } g.push_back(k.hi()); return g; }
};

struct Curve {
  enum Kind { Line, Circle, Ellipse, BSpline, Chain } kind = Line;
  Frame f;                 // Line: o + t x (x of length 1). Circle, ellipse: o + r cos t x + r2 sin t y
  double r = 0, r2 = 0;
  Knots k; std::vector<P3> cp; std::vector<double> w;  // BSpline
  std::vector<P3> pts;     // Chain: t = i at pts[i]; a closed chain repeats its first point at the end
  Surf sa, sb;             // Chain: the two surfaces it lies on
  std::vector<UV> qa, qb;  // Chain, may be empty: the parameters of pts on sa and sb (where to start from; free form is slow without)

  // the point; the derivative too where asked (Chain: of the chord)
  P3 eval(double t, P3* d = nullptr) const {
    if (kind == Line) { if (d) *d = f.x; return f.o + f.x * t; }
    if (kind == Circle || kind == Ellipse) { double c, s; cosSin(t, c, s); if (d) *d = f.x * (-r * s) + f.y * (r2 * c); return f.o + f.x * (r * c) + f.y * (r2 * s); }
    if (kind == BSpline) { t = std::min(std::max(t, k.lo()), k.hi()); const int s = k.span(t); double B[3][26]; d ? k.basisTo<1>(s, t, B) : k.basisTo<0>(s, t, B); P3 A, D; double W = 0, E = 0;
      for (int i = 0; i <= k.deg; ++i) { const size_t id = (size_t)(s - k.deg + i); const double q = w.empty() ? 1 : w[id]; A = A + cp[id] * (B[0][i] * q); W += B[0][i] * q; if (d) { D = D + cp[id] * (B[1][i] * q); E += B[1][i] * q; } }
      const P3 p = A * (1 / W); if (d) *d = (D - p * E) * (1 / W); return p; }
    const int n = (int)pts.size() - 1; const int i = std::min(std::max((int)std::floor(t), 0), n - 1); const double a = t - i; const P3 c = pts[(size_t)i + 1] - pts[(size_t)i];
    if (d) *d = c; const P3 p = pts[(size_t)i] + c * a; if (a == 0 || a == 1) return p;
    // (the faces on both sides of an edge, and those of the companion operation, ask for the same points)
    Seen* const at = Seen::of(*this, (size_t)i, t); if (at && at->have) return at->p;
    const P3 z = between((size_t)i, a, p, c); if (at) { at->p = z; at->have = true; } return z; }

  // The points of chains found already in this operation (forget: a new one begins). A stretch between two points of a chain is told by all that its points
  // are made of, to the last bit; a point by its stretch and t. Each thread keeps the last of them, by hashes (2.7 MB)
  struct Stretch { double k[45]; const void* g[2] = {nullptr, nullptr}; std::weak_ptr<const Surf::NearGrid> keep[2]; unsigned long long no = 0; unsigned age = 0; Stretch() { std::fill(k, k + 45, 0.0); } };  // (a free form is told by its grid. keep: no other grid can come to lie at that address; the grid itself goes when its surface goes)
  struct Seen { unsigned long long no = 0; double t = 0; P3 p; bool have = false;
    struct Table { std::vector<Stretch> s; std::vector<Seen> p; unsigned long long last = 0; Table() : s(2048), p(32768) {} };
    static std::atomic<unsigned>& age() { static std::atomic<unsigned> a{0}; return a; }
    static void forget() { age().fetch_add(1, std::memory_order_relaxed); }
    static unsigned long long bits(double x) { unsigned long long b; std::memcpy(&b, &x, sizeof b); return b; }
    static unsigned long long mix(unsigned long long h, unsigned long long x) { h = (h ^ x) * 0xff51afd7ed558ccdull; return h ^ (h >> 32); }
    template <class F> static void parts(const Curve& c, size_t i, F&& f) { const bool q = c.qa.size() == c.pts.size() && c.qb.size() == c.pts.size(); auto p3 = [&](const P3& x) { f(x.x); f(x.y); f(x.z); }; f(q ? 1.0 : 0.0); p3(c.pts[i]); p3(c.pts[i + 1]);
      for (int s = 0; s < 2; ++s) { const Surf& S = s ? c.sb : c.sa; f(1 + (double)S.kind); if (S.kind == Surf::BSpline) for (int j = 0; j < 14; ++j) f(0.0); else { p3(S.f.o); p3(S.f.x); p3(S.f.y); p3(S.f.z); f(S.r); f(S.r2); }
        for (size_t j = i; j < i + 2; ++j) { const UV x = q ? (s ? c.qb : c.qa)[j] : UV{0, 0}; f(x.u); f(x.v); } } }
    // where the point at t is kept, found or not. nullptr: it can not be told what it is made of (a free form without a grid yet)
    static Seen* of(const Curve& c, size_t i, double t) { std::shared_ptr<const Surf::NearGrid> G[2]; for (int s = 0; s < 2; ++s) { const Surf& S = s ? c.sb : c.sa; if (S.kind == Surf::BSpline && !(G[s] = S.gridMade())) return nullptr; }
      static thread_local Table T; const P3 &a = c.pts[i], &b = c.pts[i + 1]; unsigned long long h = 0x9e3779b97f4a7c15ull; for (double x : {a.x, a.y, a.z, b.x, b.y, b.z}) h = mix(h, bits(x));
      Stretch& z = T.s[(size_t)(h >> 7) & 2047]; const unsigned now = age().load(std::memory_order_relaxed); bool same = z.no && z.age == now && z.g[0] == G[0].get() && z.g[1] == G[1].get(); if (same) { unsigned long long d = 0; const double* k = z.k; parts(c, i, [&](double x) { d |= bits(x) ^ bits(*k++); }); same = d == 0; }
      if (!same) { double* k = z.k; parts(c, i, [&](double x) { *k++ = x; }); for (int s = 0; s < 2; ++s) { z.g[s] = G[s].get(); z.keep[s] = G[s]; } z.no = ++T.last; z.age = now; }
      Seen& w = T.p[(size_t)(mix(mix(0x9e3779b97f4a7c15ull, z.no), bits(t)) >> 7) & 32767]; if (w.no != z.no || bits(w.t) != bits(t)) { w.no = z.no; w.t = t; w.have = false; } return &w; } };

  // p: on the chord c between pts[i] and the next, at a in (0, 1)
  P3 between(size_t i, double a, const P3& p, const P3& c) const {
    if (qa.size() != pts.size() || qb.size() != pts.size()) return onBoth(sa, sb, p, nullptr, nullptr, &c);
    if (sa.kind != Surf::BSpline && sb.kind != Surf::BSpline) { const P3 z = onBoth(sa, sb, p, nullptr, nullptr, &c); if (dist(z, p) <= 0.3 * norm(c)) return z; }
    // the search is begun between the parameters of the two ends: from one end alone it may run to another fold of a free form
    auto mix = [&](const Surf& g, const UV& x, UV y) { if (g.periodicU()) y.u += g.periodU() * std::round((x.u - y.u) / g.periodU()); if (g.periodicV()) y.v += g.periodV() * std::round((x.v - y.v) / g.periodV()); return UV{x.u + a * (y.u - x.u), x.v + a * (y.v - x.v)}; };
    UV ha = mix(sa, qa[(size_t)i], qa[(size_t)i + 1]), hb = mix(sb, qb[(size_t)i], qb[(size_t)i + 1]); if (sa.kind == Surf::BSpline || sb.kind == Surf::BSpline) { P3 y = p; UV x = ha, w = hb; if (together(sa, sb, y, x, w, &c) && dist(y, p) <= 0.1 * norm(c)) return y; }
    const P3 z = onBoth(sa, sb, p, &ha, &hb, &c); const double far = dist(z, p); if (far <= 0.3 * norm(c)) return z;
    P3 best = z; double bd = far; for (int k = 0; k < 2; ++k) { ha = qa[(size_t)(i + k)]; hb = qb[(size_t)(i + k)]; const P3 y = onBoth(sa, sb, p, &ha, &hb, &c); if (dist(y, p) < bd) { bd = dist(y, p); best = y; } } return best; }

  // Which point of the curve belongs to a point p0 of a chord: the one straight across from it (in the plane through p0 square to the chord).
  // Told by p0 alone, whichever way it is found, so that the points along the curve come in the order of those along the chord
  static P3 slid(const P3& p, const P3& p0, const P3& chord, const P3& T) { const double x = dot(chord, T); return x * x > 0.01 * dot(chord, chord) * dot(T, T) ? p + T * (dot(chord, p0 - p) / x) : p; }

  // the same with the parameters of the two moved along with the point, one evaluation of each a step (the way below looks for the nearest
  // point of each anew every time). Only from close by, as between two points of a chain. False where it does not settle at once: a side of a surface, a fold, two that touch
  static bool together(const Surf& a, const Surf& b, P3& p, UV& qa, UV& qb, const P3* chord = nullptr) {
    const Surf* S[2] = {&a, &b}; UV* q[2] = {&qa, &qb}; const P3 p0 = p; double last = 1e300;
    for (int it = 0; it < 8; ++it) { P3 x[2], n[2], d[2][2]; double off[2], len[2] = {0, 0};
      for (int k = 0; k < 2; ++k) { const Surf& s = *S[k]; if (s.kind == Surf::BSpline) { x[k] = s.evalB1(q[k]->u, q[k]->v, d[k]); n[k] = cross(d[k][0], d[k][1]); const double lu = norm(d[k][0]), lv = norm(d[k][1]), m = norm(n[k]); if (!(m > 1e-4 * lu * lv)) return false; n[k] = n[k] * (1 / m); len[k] = std::min(lu * s.periodU(), lv * s.periodV()); } else { s.foot(p, true, *q[k], x[k], n[k]); len[k] = s.kind == Surf::Plane ? 1e300 : s.kind == Surf::Torus ? s.r2 : s.kind == Surf::Cone ? 0 : s.r; } off[k] = dot(p - x[k], n[k]); }
      const double c = dot(n[0], n[1]), D = 1 - c * c; if (D < 1e-6) return false; const P3 z = n[0] * ((off[0] - c * off[1]) / D) + n[1] * ((off[1] - c * off[0]) / D); p = p - z; if (chord) p = slid(p, p0, *chord, cross(n[0], n[1]));
      bool done = true; double far = 0; for (int k = 0; k < 2; ++k) { const Surf& s = *S[k]; const P3 e = p - x[k]; const double m = s.kind == Surf::BSpline ? norm(e) : std::fabs(off[k]); far = std::max(far, m); if (m > std::max(1e-8 * len[k] * std::sqrt(D), 1e-14 * (1 + norm(p)))) done = false; if (s.kind != Surf::BSpline) continue;
        const P3 &u = d[k][0], &v = d[k][1]; const double g00 = dot(u, u), g01 = dot(u, v), g11 = dot(v, v), gu = dot(e, u), gv = dot(e, v), w = g00 * g11 - g01 * g01, du = (gu * g11 - gv * g01) / w, dv = (gv * g00 - gu * g01) / w; if (!(std::fabs(du) <= 0.1 * s.periodU() && std::fabs(dv) <= 0.1 * s.periodV())) return false; q[k]->u += du; q[k]->v += dv;
        if ((!s.closedU && (q[k]->u < s.ku.lo() || q[k]->u > s.ku.hi())) || (!s.closedV && (q[k]->v < s.kv.lo() || q[k]->v > s.kv.hi()))) return false; }
      if (done) return std::isfinite(dot(p - p0, p - p0)); if (it > 1 && far > 0.5 * last) return false; last = far; }  // (what is left after a step goes as the square of it)
    return false; }

  // the point of both surfaces nearest to p (first order steps); where the two do not cross there, p itself
  // ha, hb: in, where to start from; out, the parameters found
  static P3 onBoth(const Surf& a, const Surf& b, P3 p, UV* ha = nullptr, UV* hb = nullptr, const P3* chord = nullptr) {
    const P3 p0 = p; UV qa, qb; bool haveA = false, haveB = false; if (ha) qa = *ha; if (hb) qb = *hb;
    for (int it = 0; it < 12; ++it) { P3 xa, xb, na, nb; if (!a.footPlain(p, xa, na)) { a.foot(p, haveA || ha, qa, xa, na); haveA = true; } if (!b.footPlain(p, xb, nb)) { b.foot(p, haveB || hb, qb, xb, nb); haveB = true; } const double da = dot(p - xa, na), db = dot(p - xb, nb);
      const double c = dot(na, nb), D = 1 - c * c; if (D < 1e-14) break; const P3 s = na * ((da - c * db) / D) + nb * ((db - c * da) / D); const P3 o = p; p = p - s; if (chord) p = slid(p, p0, *chord, cross(na, nb)); if (dist(p, o) <= 1e-14 * (1 + norm(p))) break; }
    if (ha) *ha = haveA ? qa : a.nearest(p, ha);
    if (hb) *hb = haveB ? qb : b.nearest(p, hb);
    return p; }
};

struct Vertex { P3 p; double tol = 0; };
// The feet of the points of a curve that runs straight over the parameters of a free form, at an even pace: a side of the surface, a line of it, the edges of what is extruded, lofted or swept. From one foot the way the curve
// goes there tells all the others, and each is only looked at: where the surface at the parameters told is the point itself, to what rounding leaves of a point (nothing can be nearer), that is the foot. Where it is not,
// a few steps lead there from the last ones; the first that does not come to lie on the surface ends it, and from there on every foot is searched for as ever: what is told here is told by the point of the surface, never by the curve being thought to run straight
struct Follow { const Surf& s; const Curve* c = nullptr; double eps; bool on = false, bent = false; double t0 = 0; UV q0, m; UV last, prev, old; double tl = 0, tp = 0, to = 0; int seen = 0;
  explicit Follow(const Surf& s_) : s(s_), eps(0) { if (s.kind != Surf::BSpline) return; double big = 0; for (const P3& p : s.cp) big = std::max({big, std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)}); eps = 16 * 2.220446049250313e-16 * big; }
  bool is(const UV& q, const P3& p) const { return s.kind == Surf::BSpline && dist(s.evalB(q.u, q.v, nullptr), p) <= eps; }
  // q: the foot of the point of the curve at t
  void from(const Curve& g, double t, const UV& q) { c = &g; on = bent = false; if (s.kind != Surf::BSpline || g.kind == Curve::Chain) return; P3 d, S[2]; g.eval(t, &d); s.evalB1(q.u, q.v, S);
    const double a = dot(S[0], S[0]), b = dot(S[0], S[1]), e = dot(S[1], S[1]), D = a * e - b * b, x = dot(d, S[0]), y = dot(d, S[1]); if (!(D > 1e-8 * a * e)) return; m = {(x * e - y * b) / D, (a * y - b * x) / D};
    const P3 off = S[0] * m.u + S[1] * m.v - d; if (!(dot(off, off) <= 1e-16 * dot(d, d))) return;
    // (what rounding leaves of no way at all, and of the pace of the surface itself)
    if (std::fabs(m.u) * s.periodV() <= 1e-12 * std::fabs(m.v) * s.periodU()) m.u = 0; if (std::fabs(m.v) * s.periodU() <= 1e-12 * std::fabs(m.u) * s.periodV()) m.v = 0; for (double* z : {&m.u, &m.v}) if (std::fabs(std::fabs(*z) - 1) <= 1e-12) *z = *z > 0 ? 1 : -1;
    t0 = tl = t; q0 = last = q; seen = 1; tp = t - 1; prev = {q.u - m.u, q.v - m.v}; on = g.kind == Curve::BSpline || g.kind == Curve::Line; bent = !on; }
  bool told() const { return on || bent; }
  // the foot of p, the point of the curve at t; false: not told. Where the curve does not run straight (a circle, the sides of a rational surface): a few steps from the feet before it, each with the first derivatives alone,
  // till the point of the surface is the point itself
  bool at(double t, const P3& p, UV& q) { if (!on && !bent) return false; UV z;
    if (on) { z = {q0.u + m.u * (t - t0), q0.v + m.v * (t - t0)}; if (within(z) && is(z, p)) { q = keep(z, t); return true; } on = false; bent = true; }
    const double f = t == tl || tl == tp ? 0 : (t - tl) / (tl - tp); z = {last.u + f * (last.u - prev.u), last.v + f * (last.v - prev.v)}; if (seen > 2 && t != tl) { const double a = (t - tl) * (t - tp) / ((to - tl) * (to - tp)); z.u += a * (old.u - (last.u + (to - tl) / (tl - tp) * (last.u - prev.u))); z.v += a * (old.v - (last.v + (to - tl) / (tl - tp) * (last.v - prev.v))); }  // (through the last three feet)
    if (std::fabs(z.u - last.u) > 0.1 * s.periodU() || std::fabs(z.v - last.v) > 0.1 * s.periodV()) z = last; const double lu = s.periodU(), lv = s.periodV(); keepIn(z);
    for (int it = 0; it < 6; ++it) { P3 S[2]; const P3 e = s.evalB1(z.u, z.v, S) - p; if (dot(e, e) <= eps * eps) { q = keep(z, t); return true; }
      const double a = dot(S[0], S[0]), b = dot(S[0], S[1]), h = dot(S[1], S[1]), D = a * h - b * b, x = dot(e, S[0]), y = dot(e, S[1]); if (!(D > 1e-8 * a * h)) break; const double du = -(x * h - y * b) / D, dv = -(a * y - b * x) / D; if (std::fabs(du) > 0.2 * lu || std::fabs(dv) > 0.2 * lv) break; z.u += du; z.v += dv; keepIn(z); }
    return bent = false; }
 private:
  bool within(const UV& z) const { return (s.closedU || (z.u >= s.ku.lo() - 1e-12 * s.periodU() && z.u <= s.ku.hi() + 1e-12 * s.periodU())) && (s.closedV || (z.v >= s.kv.lo() - 1e-12 * s.periodV() && z.v <= s.kv.hi() + 1e-12 * s.periodV())); }
  void keepIn(UV& q) const { if (!s.closedU) q.u = std::min(std::max(q.u, s.ku.lo()), s.ku.hi()); if (!s.closedV) q.v = std::min(std::max(q.v, s.kv.lo()), s.kv.hi()); }
  UV keep(UV z, double t) { keepIn(z); if (t != tl) { if (t != tp) { old = prev; to = tp; ++seen; } prev = last; tp = tl; last = z; tl = t; } return z; }
};

struct Edge { int v0 = -1, v1 = -1; Curve c; double t0 = 0, t1 = 1; double tol = 0; };  // t0 < t1; closed: v0 == v1
struct Half { int e = -1; bool rev = false; };
struct Ring { std::vector<Half> h; int pole = -1; };  // no half-edges and pole >= 0: the ring is one vertex (the apex of a cone, the pole of a sphere)
struct Face { Surf s; bool flip = false; std::vector<Ring> rings; };  // flip: the outer normal is minus the surface's own. No rings: the whole closed surface
// a place where two faces of a solid touch without hanging together there: the point p, or (line) the stretch t0 .. t1 of c. tol: how far apart the two may be there
struct Contact { bool line = false; P3 p; Curve c; double t0 = 0, t1 = 0; int fa = -1, fb = -1; double tol = 0; };
struct Solid { std::vector<Vertex> v; std::vector<Edge> e; std::vector<Face> f; double tol = 0; std::string unit; double unitInMetres = 0;
  std::vector<Contact> contacts; };  // only from a Boolean that was asked to give such a solid (fb_boolean.hpp, Options::contacts); else such a result is refused, and the list is empty

enum class Op { Union, Intersection, Difference };

}  // namespace fb
