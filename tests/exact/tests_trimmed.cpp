// tests_trimmed.cpp - STEP solids whose free-form face is a PART of its surface, cut off by a plane that lies in the
// plane of the surface's own end (step_trimmed.hpp: trimmedSolidOfBrep, the way "cutPlanes"; docs/DESIGN.md,
// "切り取られた自由曲面の面"; docs/DECISIONS.md 2026-12-07). The first solids of the real-model corpus with a trimmed
// free-form face that are taken in (00000500, 00000501: a bent pipe standing with both feet on one plane, written with
// the surface of the whole pipe, which goes on below the plane).
// The files are written here by hand, the way the corpus files are written: one B-spline surface for the tube (round
// it: a rational circle of nine points; along it: any clamped B-spline), one face on it with two loops, each loop one
// closed edge with one vertex; the edge at the surface's own end a CIRCLE or a B-spline curve, the edge of the cut a
// cubic B-spline curve through points of the section found here in doubles - an approximation, as in a real file; two
// planar faces. The kernel's own writer never writes such a file.
// The judges share nothing with the reader: (1) closed formulas (Pappus) for a pipe that is a part of a torus;
// (2) the flux of (0, 0, z) through the part of the surface the file shows, by Gauss quadrature on this file's own
// evaluation of the surface in doubles (the two flat faces lie in z = 0 and add nothing; the end cap is an ellipse);
// (3) for the cuts by a plane along z, the same flux over the part on one side (a midpoint sum).
#include "geonel/exact/display.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/step.hpp"
#include "geonel/exact/step_trimmed.hpp"
#include <cstdio>
#include <functional>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
using P3 = std::array<double, 3>;
static P3 operator+(const P3& a, const P3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
static P3 operator-(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static P3 operator*(const P3& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
static double dot3(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static P3 cross3(const P3& a, const P3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
static double len3(const P3& a) { return std::sqrt(dot3(a, a)); }
static bool relNear(double a, double b, double eps) { return std::fabs(a - b) <= eps * std::fabs(b); }

// ---------------------------------------------------------------- the tube (this file's own, in doubles)
// Station j: the ellipse c + cos a + sin b. Round the tube the nine points and weights of a rational circle; along it
// the stations are the control points of a B-spline of degree dv with the knots kv (clamped) and the weights wv.
struct Station { P3 c, a, b; double w = 1; };
struct Tube {
  int dv = 3; std::vector<double> kv; std::vector<Station> st;
  double v0() const { return kv[(size_t)dv]; }
  double v1() const { return kv[st.size()]; }
};
static const double CX[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, CY[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0};
static const std::vector<double>& roundKnots() { static const std::vector<double> k{0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}; return k; }
static double roundWeight(int i) { return i % 2 ? std::sqrt(0.5) : 1.0; }
static P3 controlPoint(const Tube& T, int i, int j) { const Station& s = T.st[(size_t)j]; return s.c + s.a * CX[i] + s.b * CY[i]; }
static void basisFns(const std::vector<double>& k, int p, int n, double t, int& span, double* N) {  // (the usual recurrence)
  span = p; while (span < n - 1 && t >= k[(size_t)span + 1]) ++span;
  double left[8], right[8]; N[0] = 1;
  for (int j = 1; j <= p; ++j) {
    left[j] = t - k[(size_t)(span + 1 - j)]; right[j] = k[(size_t)(span + j)] - t; double saved = 0;
    for (int r = 0; r < j; ++r) { const double den = right[r + 1] + left[j - r], tmp = den != 0 ? N[r] / den : 0; N[r] = saved + right[r + 1] * tmp; saved = left[j - r] * tmp; }
    N[j] = saved;
  }
}
static P3 at(const Tube& T, double u, double v) {
  int su, sv; double Nu[8], Nv[8]; basisFns(roundKnots(), 2, 9, u, su, Nu); basisFns(T.kv, T.dv, (int)T.st.size(), v, sv, Nv);
  double h[4] = {0, 0, 0, 0};
  for (int a = 0; a <= 2; ++a) for (int b = 0; b <= T.dv; ++b) {
    const int i = su - 2 + a, j = sv - T.dv + b; const double w = Nu[a] * Nv[b] * roundWeight(i) * T.st[(size_t)j].w; const P3 p = controlPoint(T, i, j);
    for (int k = 0; k < 3; ++k) h[k] += w * p[(size_t)k]; h[3] += w;
  }
  return {h[0] / h[3], h[1] / h[3], h[2] / h[3]};
}
// d/du x d/dv (central differences inside one span of the knots)
static P3 normalAt(const Tube& T, double u, double v) {
  const double hu = 1e-5, hv = 1e-5 * (T.v1() - T.v0());
  double ua = u - hu, ub = u + hu, va = v - hv, vb = v + hv;
  if (std::floor(ua) != std::floor(u) || ua < 0) ua = u; if (std::floor(ub) != std::floor(u) || ub > 4) ub = u;
  if (va < T.v0()) va = v; if (vb > T.v1()) vb = v;
  const P3 du = (at(T, ub, v) - at(T, ua, v)) * (1 / (ub - ua)), dv = (at(T, u, vb) - at(T, u, va)) * (1 / (vb - va));
  return cross3(du, dv);
}
// where the tube comes down through z = 0 again: the first v beyond `from` with z < 0, on the line u
static double cutAt(const Tube& T, double u, double from) {
  const int n = 4000; double a = from, b = -1;
  for (int i = 1; i <= n; ++i) { const double v = from + (T.v1() - from) * i / n; if (at(T, u, v)[2] < 0) { b = v; break; } a = v; }
  if (b < 0) return -1;
  for (int it = 0; it < 80; ++it) { const double m = 0.5 * (a + b); if (at(T, u, m)[2] < 0) b = m; else a = m; }
  return 0.5 * (a + b);
}
static const double GX[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
static const double GW[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620, 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
// the integral of z (dS/du x dS/dv)_z over u in [0, 4], v in [lo(u), hi(u)] (Gauss, piece by piece of the knots)
template <class Lo, class Hi> static double fluxZ(const Tube& T, Lo lo, Hi hi, int sub = 12) {
  double sum = 0; std::vector<double> kn; for (double k : T.kv) if (kn.empty() || k > kn.back()) kn.push_back(k);
  for (int span = 0; span < 4; ++span) for (int s = 0; s < sub; ++s) for (int g = 0; g < 8; ++g) {
    const double ua = span + (double)s / sub, ub = span + (double)(s + 1) / sub, u = 0.5 * (ua + ub) + 0.5 * (ub - ua) * GX[g], wu = 0.5 * (ub - ua) * GW[g];
    const double a = lo(u), b = hi(u); double row = 0;
    std::vector<double> cuts{a}; for (double k : kn) if (k > a && k < b) cuts.push_back(k); cuts.push_back(b);
    for (size_t c = 0; c + 1 < cuts.size(); ++c) for (int s2 = 0; s2 < 4; ++s2) for (int g2 = 0; g2 < 8; ++g2) {
      const double va = cuts[c] + (cuts[c + 1] - cuts[c]) * s2 / 4, vb = cuts[c] + (cuts[c + 1] - cuts[c]) * (s2 + 1) / 4, v = 0.5 * (va + vb) + 0.5 * (vb - va) * GX[g2];
      row += 0.5 * (vb - va) * GW[g2] * at(T, u, v)[2] * normalAt(T, u, v)[2];
    }
    sum += wu * row;
  }
  return sum;
}
struct Judge { double arch = 0, tail = 0, whole = 0; bool ok = false; };
// the volumes of the part from the start to the cut (above z = 0), of the part from the cut to the end, and of both
static Judge judge(const Tube& T, double from) {
  Judge J; if (cutAt(T, 0.3, from) < 0) return J;
  const double s = normalAt(T, 0.5, T.v0() + 0.01 * (T.v1() - T.v0()))[2] * 0 + 1;  (void)s;
  const double A = fluxZ(T, [&](double) { return T.v0(); }, [&](double u) { return cutAt(T, u, from); });
  const double B = fluxZ(T, [&](double u) { return cutAt(T, u, from); }, [&](double) { return T.v1(); });
  // the end cap: the ellipse of the last station; its normal out of the tube is along the way the tube runs there
  const Station& e = T.st.back(); const P3 n = cross3(e.a, e.b); const P3 run = at(T, 0.5, T.v1()) - at(T, 0.5, T.v1() - 1e-4 * (T.v1() - T.v0()));
  // the surface's own normal d/du x d/dv against the outward one: at the start, away from the first station's centre
  const P3 p0 = at(T, 0.5, T.v0() + 0.02 * (T.v1() - T.v0())), n0 = normalAt(T, 0.5, T.v0() + 0.02 * (T.v1() - T.v0()));
  const double sg = dot3(n0, p0 - T.st[0].c - (T.st[1].c - T.st[0].c) * 0) > 0 ? 1 : -1;
  const double cap = (dot3(n, run) > 0 ? 1 : -1) * PI * n[2] * e.c[2];
  J.arch = sg * A; J.tail = sg * B + cap; J.whole = J.arch + J.tail; J.ok = J.arch > 0 && J.tail > 0;
  return J;
}

// ---------------------------------------------------------------- the file
struct Placing { double R[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, t[3] = {0, 0, 0}, s = 1; };
static Placing turned(int which, double s = 1) {  // rigid placements with rational directions, and a scale
  Placing P; P.s = s;
  if (which == 1) { const double R[3][3] = {{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 3; P.t[0] = 7.25 * s; P.t[1] = -3.5 * s; P.t[2] = 11 * s; }
  if (which == 2) { const double R[3][3] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j]; P.t[0] = -2 * s; P.t[1] = 0.125 * s; P.t[2] = 4 * s; }
  if (which == 3) { const double R[3][3] = {{3, 0, 4}, {0, 5, 0}, {-4, 0, 3}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 5; P.t[0] = 0.3 * s; P.t[1] = 0.7 * s; P.t[2] = -1.9 * s; }
  return P;
}
struct Opt {
  int piece = 0;            // 0: from the start to the cut (the arch); 1: from the cut to the end (the tail)
  bool onePlane = false;    // the two flat faces of the arch on ONE PLANE of the file (the corpus files have two)
  bool flipPlanes = false;  // the planes with their normals into the solid (the faces say so)
  bool circleStart = true;  // the edge at the start as a CIRCLE (the first station must be a circle); else a B-spline curve
  double cutScale = 1;      // the edge of the cut blown up about its middle (a file whose edge is not the section)
  double cutShift = 0;      // ... or moved along x
  double planeLift = 0;     // the plane of the cut face moved along z (its edge stays)
  double noise = 0;         // every control point of the cut's curve moved by up to this much
  bool turnCutLoop = false; // the cut's edge run the same way by both faces (a file whose loops disagree)
  int samples = 240;
};
static std::string writeTube(const Tube& T, double from, const Placing& P = Placing(), const Opt& o = Opt()) {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('tube.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n"; int next = 1; char buf[64];
  auto add = [&](const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; };
  auto num = [&](double v) { std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); s.insert(e, "."); } return s; };
  auto ref = [](int i) { return "#" + std::to_string(i); };
  auto pt = [&](const P3& x) { double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = P.s * (P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]) + P.t[k]; return add("CARTESIAN_POINT('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); };
  auto dr = [&](const P3& x) { const double l = len3(x); double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = (P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]) / l; return add("DIRECTION('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); };
  auto axis = [&](const P3& o3, const P3& z) { P3 x = cross3(z, P3{0, 0, 1}); if (len3(x) < 1e-6 * len3(z)) x = P3{1, 0, 0}; const int a = pt(o3), b = dr(z), c = dr(x); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); };
  auto knotLists = [&](const std::vector<double>& k, std::string& mu, std::string& kn) { mu.clear(); kn.clear(); size_t i = 0; while (i < k.size()) { size_t j = i; while (j < k.size() && k[j] == k[i]) ++j; mu += (mu.empty() ? "" : ",") + std::to_string(j - i); kn += (kn.empty() ? "" : ",") + num(k[i]); i = j; } };
  // a closed cubic B-spline curve through the points (uniform knots, the first three control points again at the end);
  // its first point is Q[1]. One closed edge with one vertex.
  std::mt19937 rng(12345); std::uniform_real_distribution<double> un(-1, 1);
  auto closedEdge = [&](const std::vector<P3>& Qs, double noise) {
    const size_t n = Qs.size(); std::vector<P3> C = Qs;
    for (int it = 0; it < 80; ++it) for (size_t i = 0; i < n; ++i) C[i] = (Qs[i] * 6 - C[(i + n - 1) % n] - C[(i + 1) % n]) * 0.25;
    if (noise > 0) for (P3& c : C) c = c + P3{un(rng), un(rng), 0} * noise;
    std::string pts, mu, kn;
    for (size_t i = 0; i < n + 3; ++i) pts += (i ? "," : "") + ref(pt(C[i % n]));
    for (size_t i = 0; i < n + 7; ++i) { mu += i ? ",1" : "1"; kn += (i ? "," : "") + num((double)i); }
    const P3 first = (C[0] + C[1] * 4 + C[2]) * (1.0 / 6);
    const int v = add("VERTEX_POINT(''," + ref(pt(first)) + ")"), c = add("B_SPLINE_CURVE_WITH_KNOTS('',3,(" + pts + "),.UNSPECIFIED.,.T.,.F.,(" + mu + "),(" + kn + "),.UNSPECIFIED.)");
    return add("EDGE_CURVE(''," + ref(v) + "," + ref(v) + "," + ref(c) + ",.T.)");
  };
  auto ring = [&](const std::function<double(double)>& vOf) { std::vector<P3> r; for (int k = 0; k < o.samples; ++k) { const double u = 4.0 * k / o.samples; r.push_back(at(T, u, vOf(u))); } return r; };
  auto areaVec = [](const std::vector<P3>& r) { P3 a{0, 0, 0}; for (size_t i = 0; i < r.size(); ++i) a = a + cross3(r[i], r[(i + 1) % r.size()]) * 0.5; return a; };
  // the surface
  int surf;
  { const int m = (int)T.st.size(); std::string cps, ws, mu, kn; knotLists(T.kv, mu, kn);
    for (int i = 0; i < 9; ++i) { cps += std::string(i ? "," : "") + "("; ws += std::string(i ? "," : "") + "(";
      for (int j = 0; j < m; ++j) { cps += (j ? "," : "") + ref(pt(controlPoint(T, i, j))); ws += (j ? "," : "") + num(roundWeight(i) * T.st[(size_t)j].w); }
      cps += ")"; ws += ")"; }
    surf = add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(2," + std::to_string(T.dv) + ",(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(" + mu + "),(0.,1.,2.,3.,4.),(" + kn + "),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())"); }
  const double vs = T.v0() + 0.02 * (T.v1() - T.v0());
  const bool same = dot3(normalAt(T, 0.5, vs), at(T, 0.5, vs) - T.st[0].c) > 0;  // (the surface's own normal points out of the tube)
  // the cut: the section with z = 0, as the file gives it
  std::vector<P3> cut = ring([&](double u) { return cutAt(T, u, from); });
  { P3 mid{0, 0, 0}; for (const P3& x : cut) mid = mid + x * (1.0 / cut.size()); for (P3& x : cut) x = mid + (x - mid) * o.cutScale + P3{o.cutShift, 0, 0}; }
  const int eCut = closedEdge(cut, o.noise); const double aCut = areaVec(cut)[2];  // (> 0: the curve runs counter-clockwise seen from +z)
  auto oriented = [&](int e, bool fwd) { return add("ORIENTED_EDGE('',*,*," + ref(e) + (fwd ? ",.T.)" : ",.F.)")); };
  auto bound = [&](int e, bool fwd, bool outer) { const int loop = add("EDGE_LOOP('',(" + ref(oriented(e, fwd)) + "))"); return ref(add(std::string(outer ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(loop) + ",.T.)")); };
  auto planeFace = [&](const P3& o3, const P3& outward, const std::string& bounds, int shared = -1) {
    const int pl = shared >= 0 ? shared : add("PLANE(''," + ref(axis(o3, o.flipPlanes ? outward * -1.0 : outward)) + ")");
    return std::make_pair(add("ADVANCED_FACE('',(" + bounds + ")," + ref(pl) + (o.flipPlanes ? ",.F.)" : ",.T.)")), pl);
  };
  std::vector<int> faces;
  if (o.piece == 0) {
    // the start: the circle of the first station (counter-clockwise seen from +z when run forward), or a B-spline curve
    int eStart; double aStart;
    if (o.circleStart) { const Station& s = T.st[0]; const int v = add("VERTEX_POINT(''," + ref(pt(s.c + s.a)) + ")"), c = add("CIRCLE(''," + ref(axis(s.c, P3{0, 0, 1})) + "," + num(P.s * len3(s.a)) + ")");
      eStart = add("EDGE_CURVE(''," + ref(v) + "," + ref(v) + "," + ref(c) + ",.T.)"); aStart = 1; }
    else { const std::vector<P3> r = ring([&](double) { return T.v0(); }); eStart = closedEdge(r, 0); aStart = areaVec(r)[2]; }
    // the flat faces look down (-z): their loops run clockwise seen from +z; the tube's face runs each edge the other way
    const auto f0 = planeFace(T.st[0].c, P3{0, 0, -1}, bound(eStart, aStart < 0, true));
    const auto f2 = planeFace(P3{cut[0][0], cut[0][1], o.planeLift}, P3{0, 0, -1}, bound(eCut, aCut < 0, true), o.onePlane ? f0.second : -1);
    faces.push_back(f0.first);
    faces.push_back(add("ADVANCED_FACE('',(" + bound(eCut, o.turnCutLoop ? aCut < 0 : aCut > 0, true) + "," + bound(eStart, aStart > 0, false) + ")," + ref(surf) + (same ? ",.T.)" : ",.F.)")));
    faces.push_back(f2.first);
  } else {
    const std::vector<P3> rim = ring([&](double) { return T.v1(); }); const int eEnd = closedEdge(rim, 0);
    const Station& e = T.st.back(); P3 n = cross3(e.a, e.b); if (dot3(n, at(T, 0.5, T.v1()) - at(T, 0.5, T.v1() - 1e-4 * (T.v1() - T.v0()))) < 0) n = n * -1.0;  // out of the tube's end
    const double aEnd = dot3(areaVec(rim) - cross3(e.c, P3{0, 0, 0}), n);  // (> 0: counter-clockwise seen from outside)
    const auto f0 = planeFace(P3{cut[0][0], cut[0][1], o.planeLift}, P3{0, 0, 1}, bound(eCut, aCut > 0, true));
    const auto f2 = planeFace(e.c, n, bound(eEnd, aEnd > 0, true));
    faces.push_back(f0.first);
    faces.push_back(add("ADVANCED_FACE('',(" + bound(eCut, o.turnCutLoop ? aCut > 0 : aCut < 0, true) + "," + bound(eEnd, aEnd < 0, false) + ")," + ref(surf) + (same ? ",.T.)" : ",.F.)")));
    faces.push_back(f2.first);
  }
  std::string fl; for (size_t i = 0; i < faces.size(); ++i) fl += (i ? "," : "") + ref(faces[i]);
  add("MANIFOLD_SOLID_BREP('tube'," + ref(add("CLOSED_SHELL('',(" + fl + "))")) + ")");
  return out + "ENDSEC;\nEND-ISO-10303-21;\n";
}

// ---------------------------------------------------------------- the tubes
// three quarters of a torus round the y axis (path radius R, tube radius r): from the plane z = 0 at x = R over the top,
// down through z = 0 at x = -R, on to the bottom, where it ends in the plane x = 0. Exact (degree 2, rational).
static Tube torusPipe(double R, double r) {
  Tube T; T.dv = 2; T.kv = {0, 0, 0, 1, 1, 2, 2, 3, 3, 3};
  const double X[7] = {1, 1, 0, -1, -1, -1, 0}, Z[7] = {0, 1, 1, 1, 0, -1, -1};
  for (int j = 0; j < 7; ++j) { Station s; s.c = P3{R * X[j], 0, R * Z[j]}; s.a = P3{r * X[j], 0, r * Z[j]}; s.b = P3{0, r, 0}; s.w = j % 2 ? std::sqrt(0.5) : 1; T.st.push_back(s); }
  return T;
}
// a bent tube of degree 3 along: stations over an arch that starts in z = 0, comes down through z = 0 at a slant and
// ends below; the sections are ellipses that turn and change size on the way
static Tube archTube(std::mt19937& rng, int stations) {
  std::uniform_real_distribution<double> un(-1, 1);
  Tube T; T.dv = 3; const int m = stations;
  for (int i = 0; i <= 3; ++i) T.kv.push_back(0); for (int i = 1; i < m - 3; ++i) T.kv.push_back(i); for (int i = 0; i <= 3; ++i) T.kv.push_back(m - 3);
  const double R = 4 + un(rng), H = 2.5 + 0.8 * un(rng), r0 = 0.55 + 0.1 * un(rng), sweep = PI * (1.22 + 0.08 * un(rng)), lean = 0.25 * un(rng);
  for (int j = 0; j < m; ++j) {
    Station s; const double th = sweep * j / (m - 1), rr = r0 * (1 + 0.25 * std::sin(2.1 * th + un(rng) * 0.3));
    s.c = P3{R * std::cos(th), lean * std::sin(th) * R * 0.3 + (j > 1 ? 0.08 * un(rng) : 0), H * std::sin(th)};
    const P3 tang{-R * std::sin(th), lean * std::cos(th) * R * 0.3, H * std::cos(th)}; P3 e2{0, 1, 0}; P3 e1 = cross3(e2, tang); e1 = e1 * (1 / len3(e1)); e2 = cross3(tang, e1); e2 = e2 * (1 / len3(e2));
    s.a = e1 * rr; s.b = e2 * (rr * (j > 1 ? 1 + 0.2 * un(rng) : 1));
    if (j == 0) { s.c = P3{R, 0, 0}; s.a = P3{r0, 0, 0}; s.b = P3{0, r0, 0}; }  // the start: a circle in z = 0
    if (j == 1) { s.c = P3{R - 0.02 * un(rng), 0, 0.45 * H}; s.a = P3{r0, 0, 0}; s.b = P3{0, r0, 0}; }  // (leaving the plane steeply)
    T.st.push_back(s);
  }
  return T;
}

// reads the one solid of the text; < 0: refused (why says it). The solid must come with what it is made of.
static double readVolume(const std::string& txt, double tol, std::string& why, MixedSolid* keep = nullptr) {
  std::vector<LooseBrep> bs; try { bs = readStep(txt); } catch (const BoolError& e) { why = std::string("readStep: ") + e.what(); return -1; }
  if (bs.size() != 1) { why = "not one solid in the file"; return -1; }
  MixedSolid m; if (!trimmedSolidOfBrep(bs[0], tol, m, why)) return -1;
  const MTopo t = analyze(m); if (!t.closed || t.S != 1 || !m.freeform) { why = "read, but not one closed solid with its formula"; return -2; }
  if (keep) *keep = m; return volume(m);
}

// ---------------------------------------------------------------- 1. known solutions: a pipe that is a part of a torus
static void testTorusPipe() {
  std::printf("[a part of a torus, cut by the plane of its own start: Pappus]\n");
  const double R = 3, r = 0.75; const Tube T = torusPipe(R, r); const double archV = PI * PI * r * r * R, tailV = archV / 2;
  { const Judge J = judge(T, 0.5); CHECK(J.ok && relNear(J.arch, archV, 1e-9) && relNear(J.tail, tailV, 1e-9));
    std::printf("  the judge against the formula: arch %.2e, tail %.2e\n", std::fabs(J.arch - archV) / archV, std::fabs(J.tail - tailV) / tailV); }
  double worst = 0; int read = 0;
  struct Case { int piece, turn; double s; bool onePlane, flip, circle; };
  for (const Case& c : {Case{0, 0, 1, false, false, true}, Case{1, 0, 1, false, false, true}, Case{0, 1, 1, false, false, true}, Case{1, 3, 1, false, false, true},
                        Case{0, 0, 0.01, false, false, true}, Case{1, 2, 0.01, false, false, true}, Case{0, 3, 1, true, false, true}, Case{0, 0, 1, false, true, true},
                        Case{0, 2, 1, false, false, false}, Case{1, 1, 0.0254, false, true, true}}) {
    Opt o; o.piece = c.piece; o.onePlane = c.onePlane; o.flipPlanes = c.flip; o.circleStart = c.circle;
    std::string why; const double want = (c.piece ? tailV : archV) * c.s * c.s * c.s, v = readVolume(writeTube(T, 0.5, turned(c.turn, c.s), o), 1e-6 * c.s, why);
    CHECK(v > 0); if (!(v > 0)) { std::printf("    piece %d, placing %d, scale %g: %s\n", c.piece, c.turn, c.s, why.c_str()); continue; }
    ++read; worst = std::max(worst, std::fabs(v - want) / want); CHECK(relNear(v, want, 1e-6));
  }
  std::printf("  %d files read (both parts; turned, in millimetres and inches, one PLANE for both flat faces, planes turned over, the start as a B-spline curve): the formula to %.1e\n", read, worst);
  // the two parts of one tube add up to the whole tube
  { std::string w1, w2; Opt b; b.piece = 1; const double va = readVolume(writeTube(T, 0.5), 1e-6, w1), vb = readVolume(writeTube(T, 0.5, Placing(), b), 1e-6, w2);
    CHECK(va > 0 && vb > 0 && relNear(va + vb, 1.5 * archV, 1e-6)); }
}

// ---------------------------------------------------------------- 2. files that must be refused (and files within the tolerance that must be read)
static void testRefused() {
  std::printf("[files that are not what they say]\n");
  const Tube T = torusPipe(3, 0.75); const double archV = PI * PI * 0.75 * 0.75 * 3; int refused = 0, read = 0;
  auto mustRefuse = [&](const char* what, const Opt& o) {
    std::string why; const double v = readVolume(writeTube(T, 0.5, Placing(), o), 1e-6, why);
    CHECK(v < 0); if (v < 0) ++refused; else std::printf("    %s: read with the volume %.9f\n", what, v);
    return why;
  };
  { Opt o; o.cutScale = 1.03; mustRefuse("the cut's edge 3% too large", o); }
  { Opt o; o.cutShift = 0.2; mustRefuse("the cut's edge moved along the plane", o); }
  { Opt o; o.cutShift = 60; const std::string why = mustRefuse("the cut's face far beside the tube (the corpus case of 2026-12-03)", o); CHECK(why.find("one whole solid, but") == 0); }
  { Opt o; o.planeLift = 0.4; mustRefuse("the cut's plane 0.4 above its edge", o); }
  { Opt o; o.turnCutLoop = true; mustRefuse("the cut's edge run the same way by both faces", o); }
  { Opt o; o.piece = 1; o.cutScale = 0.95; mustRefuse("the tail, its cut edge 5% too small", o); }
  // within the tolerance: read, with the same solid
  { Opt o; o.noise = 2e-6; std::string why; const double v = readVolume(writeTube(T, 0.5, Placing(), o), 1e-6, why); CHECK(v > 0 && relNear(v, archV, 1e-6)); if (v > 0) ++read; else std::printf("    noise: %s\n", why.c_str()); }
  { Opt o; o.cutScale = 1.0002; std::string why; const double v = readVolume(writeTube(T, 0.5, Placing(), o), 1e-6, why); CHECK(v > 0 && relNear(v, archV, 1e-6)); if (v > 0) ++read; else std::printf("    a little large: %s\n", why.c_str()); }
  { Opt o; o.samples = 48; std::string why; const double v = readVolume(writeTube(T, 0.5, Placing(), o), 1e-6, why); CHECK(v > 0 && relNear(v, archV, 1e-6)); if (v > 0) ++read; else std::printf("    a coarse curve: %s\n", why.c_str()); }
  std::printf("  %d refused, %d read (an edge off by less than the reader's bound: the solid is the exact section all the same)\n", refused, read);
  // a tube that comes up through the plane a second time: the half-space holds two pieces of it, the file shows one.
  // Refused, or the one piece - never both.
  { Tube S; S.dv = 3; const int m = 9; for (int i = 0; i <= 3; ++i) S.kv.push_back(0); for (int i = 1; i < m - 3; ++i) S.kv.push_back(i); for (int i = 0; i <= 3; ++i) S.kv.push_back(m - 3);
    const double xs[9] = {4, 4, 2.5, 0.5, -1, -2.5, -4, -5.5, -5.5}, zs[9] = {0, 1.5, 2.5, 0.5, -1.5, -2.5, -1, 0.6, 1.8};
    for (int j = 0; j < m; ++j) { Station s; s.c = P3{xs[j], 0, zs[j]}; const P3 tg = j == 0 ? P3{0, 0, 1} : j == m - 1 ? P3{0, 0, 1} : P3{xs[j + 1] - xs[j - 1], 0, zs[j + 1] - zs[j - 1]};
      P3 e1 = cross3(P3{0, 1, 0}, tg); e1 = e1 * (0.5 / len3(e1)); s.a = e1; s.b = P3{0, 0.5, 0}; S.st.push_back(s); }
    const Judge J = judge(S, 0.5); std::string why; const double v = readVolume(writeTube(S, 0.5), 1e-6, why);
    CHECK(J.ok && (v < 0 || relNear(v, J.arch, 1e-5)));
    std::printf("  a tube through the plane three times, the file showing the first arch: %s\n", v < 0 ? "refused" : "the first arch is read"); if (v < 0) std::printf("    (%s)\n", why.substr(0, 200).c_str()); }
}

// ---------------------------------------------------------------- 3. bent tubes at random, against the flux; and cut again
static void testRandomTubes() {
  std::printf("[bent tubes of degree 3, cut at a slant by the plane of their start]\n");
  std::mt19937 rng(20261207); int read = 0, cuts = 0, boxes = 0; double worst = 0, worstCut = 0, worstSum = 0, worstId = 0; const int N = 10;
  for (int it = 0; it < N; ++it) {
    const Tube T = archTube(rng, 7 + it % 3); const Judge J = judge(T, 0.5 * (T.v1() - T.v0())); CHECK(J.ok); if (!J.ok) continue;
    const int piece = it % 3 == 2 ? 1 : 0; const double s = it % 4 == 1 ? 0.001 : 1; const Placing P = it % 5 == 3 ? turned(1 + it % 3, s) : turned(0, s);
    Opt o; o.piece = piece; o.circleStart = it % 2 == 0;
    std::string why; MixedSolid A; const double want = (piece ? J.tail : J.arch) * s * s * s, v = readVolume(writeTube(T, 0.5 * (T.v1() - T.v0()), P, o), 1e-6 * s, why, &A);
    CHECK(v > 0); if (!(v > 0)) { std::printf("    tube %d: %s\n", it, why.c_str()); continue; }
    ++read; worst = std::max(worst, std::fabs(v - want) / want); CHECK(relNear(v, want, 2e-6));
    if (piece != 0 || it % 5 == 3) continue;
    // the arch cut again by the plane x = c (along z: the new flat face adds nothing to the flux of (0, 0, z))
    const double c = (0.37 + 0.11 * (it % 3)) * s;
    try {
      const SolidSplit sp = splitByPlane(A, Plane{V3(q(1), q(0), q(0)), Q::fromDouble(c)});
      const double below = volume(sp.below), above = volume(sp.above);
      CHECK(analyze(sp.below).closed && analyze(sp.above).closed && relNear(below + above, v, 1e-8)); worstSum = std::max(worstSum, std::fabs(below + above - v) / v);
      // the judge: a midpoint sum of the flux over the part of the surface with x <= c
      const int nu = 1600, nv = 1600; double sum = 0; const double from = 0.5 * (T.v1() - T.v0());
      for (int i = 0; i < nu; ++i) { const double u = 4.0 * (i + 0.5) / nu, ve = cutAt(T, u, from);
        for (int j = 0; j < nv; ++j) { const double vv = T.v0() + (ve - T.v0()) * (j + 0.5) / nv; const P3 x = at(T, u, vv); if (x[0] * s <= c) sum += x[2] * normalAt(T, u, vv)[2] * (4.0 / nu) * ((ve - T.v0()) / nv); } }
      const double wantBelow = std::fabs(sum) * s * s * s;
      ++cuts; worstCut = std::max(worstCut, std::fabs(below - wantBelow) / want); CHECK(std::fabs(below - wantBelow) <= 5e-4 * want);
    } catch (const BoolError& e) { std::printf("    tube %d, the cut: %s\n", it, e.what()); CHECK(false); }
    // and a box: union + intersection = solid + box, difference + intersection = solid
    if (it % 2 == 0) try {
      const MixedSolid B = toMixed(makeBox(Q::fromDouble(-1.3 * s), Q::fromDouble(-0.41 * s), Q::fromDouble(0.9 * s), Q::fromDouble(2.1 * s), Q::fromDouble(3.3 * s), Q::fromDouble(4.7 * s)));
      const double vb = volume(B), vu = volume(boolean(A, B, Op::Union)), vi = volume(boolean(A, B, Op::Intersection)), vd = volume(boolean(A, B, Op::Difference));
      const double id = std::max(std::fabs(vu + vi - v - vb) / (v + vb), std::fabs(vd + vi - v) / v);
      ++boxes; worstId = std::max(worstId, id); CHECK(vi > 0 && id < 1e-8);
    } catch (const BoolError& e) { std::printf("    tube %d, the box: %s\n", it, e.what()); CHECK(false); }
  }
  std::printf("  %d of %d read: the flux to %.1e. %d cut again by a plane: the parts add up to %.1e, the lower part against the flux %.1e. %d with a box: the identities to %.1e\n", read, N, worst, cuts, worstSum, worstCut, boxes, worstId);
}

// ---------------------------------------------------------------- 4. operations on the torus pipe, against Pappus
static void testOperations() {
  std::printf("[the arch of the torus pipe as an operand]\n");
  const double R = 3, r = 0.75; const Tube T = torusPipe(R, r); const double archV = PI * PI * r * r * R;
  std::string why; MixedSolid A; const double v = readVolume(writeTube(T, 0.5), 1e-6, why, &A); CHECK(v > 0); if (!(v > 0)) { std::printf("    %s\n", why.c_str()); return; }
  // a plane through the torus's axis (the y axis) at the angle atan(4/3): the parts are sectors of the torus
  try { const SolidSplit sp = splitByPlane(A, Plane{V3(q(4), q(0), q(-3)), q(0)});  // 4x - 3z <= 0: the far side, angles from atan(4/3) to pi
    const double th = std::atan2(4.0, 3.0), far = PI * r * r * R * (PI - th), nearV = PI * r * r * R * th;
    CHECK(analyze(sp.below).closed && analyze(sp.above).closed && relNear(volume(sp.below), far, 1e-6) && relNear(volume(sp.above), nearV, 1e-6));
    std::printf("  cut through the axis: the sectors to %.1e and %.1e\n", std::fabs(volume(sp.below) - far) / far, std::fabs(volume(sp.above) - nearV) / nearV);
    // a part cut once more (the result of a cut is an operand)
    const MixedSolid B2 = toMixed(makeBox(q(-5), q(-1, 3), q(-1), q(-2), q(2), q(7, 3)));
    const double i2 = volume(boolean(sp.below, B2, Op::Intersection)), d2 = volume(boolean(sp.below, B2, Op::Difference));
    CHECK(i2 > 0 && d2 > 0 && relNear(i2 + d2, far, 1e-8)); std::printf("  the far sector with a box: intersection + difference = sector to %.1e\n", std::fabs(i2 + d2 - far) / far);
  } catch (const BoolError& e) { std::printf("    the cut: %s\n", e.what()); CHECK(false); }
  try { const MixedSolid B = toMixed(makeBox(q(-1), q(-2), q(1, 3), q(5, 2), q(1, 4), q(5)));
    const double vb = volume(B), vu = volume(boolean(A, B, Op::Union)), vi = volume(boolean(A, B, Op::Intersection)), vd = volume(boolean(A, B, Op::Difference));
    CHECK(vi > 0 && relNear(vu + vi, v + vb, 1e-8) && relNear(vd + vi, v, 1e-8));
    std::printf("  with a box: union + intersection = solid + box to %.1e, difference + intersection = solid to %.1e (the arch: %.1e from Pappus)\n", std::fabs(vu + vi - v - vb) / (v + vb), std::fabs(vd + vi - v) / v, std::fabs(v - archV) / archV);
  } catch (const BoolError& e) { std::printf("    the box: %s\n", e.what()); CHECK(false); }
}

// ================================================================ cones, rings, and ruled strips with ends that are not flat
// (step_trimmed.hpp: roundPrim, closeRuled; docs/DECISIONS.md 2026-12-07 "円錐・トーラスの担い手と、平らでない端")
// Three kinds of solids, written here by hand as a system writes them after a Boolean - every face with the whole
// surface it was cut from, every edge of a cut a cubic B-spline curve through points of the section (an
// approximation, found here from closed formulas):
//   * a pencil: a straight tube with an elliptic section (a B-spline surface, not a cylinder) sharpened by a cone whose
//     axis is beside the tube's - the edge between them is not flat;
//   * a grooved rod: the same tube with a groove turned into it, a part of a torus;
//   * a shaft with a cross hole whose two ends are chamfered: the chamfers are ruled B-spline strips between a curve on
//     the shaft's cylinder and a curve on the hole's, closed round with knots that are not clamped, as the files of the
//     real-model corpus have them (00000290). No end of such a strip is flat.
// The judges share nothing with the reader: closed formulas, and integrals over the section by the trapezoid rule
// round the axis (periodic and smooth: exact to rounding) with closed forms or Gauss along the radius.
struct StepFile {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('part.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
  int next = 1; Placing P;
  explicit StepFile(const Placing& p) : P(p) {}
  int add(const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; }
  static std::string num(double v) { char buf[64]; std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); s.insert(e, "."); } return s; }
  static std::string ref(int i) { return "#" + std::to_string(i); }
  int pt(const P3& x) { double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = P.s * (P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]) + P.t[k]; return add("CARTESIAN_POINT('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); }
  int dr(const P3& x) { const double l = len3(x); double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = (P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]) / l; return add("DIRECTION('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); }
  int axis(const P3& o3, const P3& z) { P3 x = cross3(z, P3{0, 0, 1}); if (len3(x) < 1e-6 * len3(z)) x = P3{1, 0, 0}; const int a = pt(o3), b = dr(z), c = dr(x); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); }
  // the control points of the closed cubic B-spline curve (uniform knots) through the points
  static std::vector<P3> controls(const std::vector<P3>& Qs) { const size_t n = Qs.size(); std::vector<P3> C = Qs; for (int it = 0; it < 80; ++it) for (size_t i = 0; i < n; ++i) C[i] = (Qs[i] * 6 - C[(i + n - 1) % n] - C[(i + 1) % n]) * 0.25; return C; }
  // one closed edge with one vertex on that curve (the first three control points again at the end)
  int closedEdge(const std::vector<P3>& C) {
    const size_t n = C.size(); std::string pts, mu, kn;
    for (size_t i = 0; i < n + 3; ++i) pts += (i ? "," : "") + ref(pt(C[i % n]));
    for (size_t i = 0; i < n + 7; ++i) { mu += i ? ",1" : "1"; kn += (i ? "," : "") + num((double)i); }
    const P3 first = (C[0] + C[1] * 4 + C[2]) * (1.0 / 6);
    const int v = add("VERTEX_POINT(''," + ref(pt(first)) + ")"), c = add("B_SPLINE_CURVE_WITH_KNOTS('',3,(" + pts + "),.UNSPECIFIED.,.T.,.F.,(" + mu + "),(" + kn + "),.UNSPECIFIED.)");
    return add("EDGE_CURVE(''," + ref(v) + "," + ref(v) + "," + ref(c) + ",.T.)");
  }
  // a whole circle round the axis z through c, from the point `start` on it
  int circleEdge(const P3& c, const P3& z, const P3& start) {
    const int v = add("VERTEX_POINT(''," + ref(pt(start)) + ")"), cv = add("CIRCLE(''," + ref(axis(c, z)) + "," + num(P.s * len3(start - c)) + ")");
    return add("EDGE_CURVE(''," + ref(v) + "," + ref(v) + "," + ref(cv) + ",.T.)");
  }
  // a loop of one closed edge for a face: the edge runs from p0 towards p1 when taken forward; n is the normal out of
  // the solid there and `into` points from the edge into the face. The face is on the left of its loop, seen from outside.
  std::string bound(int e, const P3& p0, const P3& p1, const P3& n, const P3& into, bool outer, bool turn = false) {
    const bool fwd = (dot3(cross3(n, p1 - p0), into) > 0) != turn;
    const int oe = add("ORIENTED_EDGE('',*,*," + ref(e) + (fwd ? ",.T.)" : ",.F.)")), loop = add("EDGE_LOOP('',(" + ref(oe) + "))");
    return ref(add(std::string(outer ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(loop) + ",.T.)"));
  }
  int face(const std::string& bounds, int surf, bool same) { return add("ADVANCED_FACE('',(" + bounds + ")," + ref(surf) + (same ? ",.T.)" : ",.F.)")); }
  int plane(const P3& o3, const P3& n) { return add("PLANE(''," + ref(axis(o3, n)) + ")"); }
  // the tube with the elliptic section x^2 / a^2 + y^2 / b^2 = 1 from z = 0 to z = L: a rational B-spline surface of degree (2, 1); its own normal points out
  int ellipticTube(double a, double b, double L) {
    std::string cps, ws;
    for (int i = 0; i < 9; ++i) { cps += std::string(i ? "," : "") + "(" + ref(pt(P3{a * CX[i], b * CY[i], 0})) + "," + ref(pt(P3{a * CX[i], b * CY[i], L})) + ")"; ws += std::string(i ? "," : "") + "(" + num(roundWeight(i)) + "," + num(roundWeight(i)) + ")"; }
    return add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(2,1,(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())");
  }
  // (for the files with edges on ELLIPSEs, below: vertices, edges on a curve, loops of several edges)
  int vertex(const P3& p) { return add("VERTEX_POINT(''," + ref(pt(p)) + ")"); }
  int ellipse(const P3& c, const P3& z, const P3& x, double r1, double r2) { const int a = pt(c), b = dr(z), d = dr(x), ax = add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(d) + ")"); return add("ELLIPSE(''," + ref(ax) + "," + num(P.s * r1) + "," + num(P.s * r2) + ")"); }
  int line(const P3& a, const P3& b) { const int p = pt(a), d = dr(b - a), v = add("VECTOR(''," + ref(d) + ",1.)"); return add("LINE(''," + ref(p) + "," + ref(v) + ")"); }
  int edge(int v0, int v1, int curve, bool same = true) { return add("EDGE_CURVE(''," + ref(v0) + "," + ref(v1) + "," + ref(curve) + (same ? ",.T.)" : ",.F.)")); }
  std::string loop(const std::vector<std::pair<int, bool>>& es, bool outer = true) {
    std::string l; for (const auto& u : es) { const int oe = add("ORIENTED_EDGE('',*,*," + ref(u.first) + (u.second ? ",.T.)" : ",.F.)")); l += (l.empty() ? "" : ",") + ref(oe); }
    const int el = add("EDGE_LOOP('',(" + l + "))"); return ref(add(std::string(outer ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(el) + ",.T.)"));
  }
  std::string finish(const std::vector<int>& faces) {
    std::string fl; for (size_t i = 0; i < faces.size(); ++i) fl += (i ? "," : "") + ref(faces[i]);
    add("MANIFOLD_SOLID_BREP('part'," + ref(add("CLOSED_SHELL('',(" + fl + "))")) + ")");
    return out + "ENDSEC;\nEND-ISO-10303-21;\n";
  }
};
template <class F> static std::vector<P3> ringOf(int n, F f) { std::vector<P3> r; for (int k = 0; k < n; ++k) r.push_back(f(2 * PI * k / n)); return r; }
template <class F> static double roundSum(int n, F f) { double s = 0; for (int k = 0; k < n; ++k) s += f(2 * PI * (k + 0.5) / n); return s * 2 * PI / n; }  // (the trapezoid rule over a whole turn)

// ---- the pencil: the tube, below the cone with its apex at (cx, cy, H), its axis along z, tan(half angle) = t
struct Pencil { double a = 1, b = 0.8, cx = 0.13, cy = -0.07, H = 2.1, t = 0.9, L = 2.6; };
// (rim: how the edge at the foot of the tube is written. 0: a B-spline curve through points of it; 1: the ELLIPSE it
// is; 2: that ELLIPSE with its smaller half axis first; 3: an ELLIPSE with the two half axes exchanged - not the
// tube's; 4: an ELLIPSE 2% too large)
struct PencilOpt { double edgeScale = 1, angleFactor = 1, apexLift = 0; bool turnLoop = false; int samples = 96; int rim = 0; };
static double pencilVolume(const Pencil& p) {
  // the integral of H - rho / t over the ellipse, rho the distance from the cone's axis: round that axis, to the ellipse at R(th): H R^2 / 2 - R^3 / (3 t)
  return roundSum(4096, [&](double th) { const double c = std::cos(th), s = std::sin(th), A = c * c / (p.a * p.a) + s * s / (p.b * p.b), B = 2 * (p.cx * c / (p.a * p.a) + p.cy * s / (p.b * p.b)), C = p.cx * p.cx / (p.a * p.a) + p.cy * p.cy / (p.b * p.b) - 1;
    const double R = (-B + std::sqrt(B * B - 4 * A * C)) / (2 * A); return p.H * R * R / 2 - R * R * R / (3 * p.t); });
}
static std::string writePencil(const Pencil& p, const Placing& P = Placing(), const PencilOpt& o = PencilOpt()) {
  StepFile F(P);
  auto zOf = [&](double x, double y) { return p.H - std::hypot(x - p.cx, y - p.cy) / p.t; };
  const std::vector<P3> rim = ringOf(o.samples, [&](double f) { return P3{p.a * std::cos(f), p.b * std::sin(f), 0}; });
  std::vector<P3> sec = ringOf(o.samples, [&](double f) { const double x = p.a * std::cos(f), y = p.b * std::sin(f); return P3{x, y, zOf(x, y)}; });
  { P3 mid{0, 0, 0}; for (const P3& x : sec) mid = mid + x * (1.0 / sec.size()); for (P3& x : sec) x = mid + (x - mid) * o.edgeScale; }
  int eRim = -1;
  if (o.rim == 0) eRim = F.closedEdge(StepFile::controls(rim));
  else { const int v = F.vertex(rim[0]); const double f = o.rim == 4 ? 1.02 : 1;
    eRim = F.edge(v, v, o.rim == 2 ? F.ellipse(P3{0, 0, 0}, P3{0, 0, 1}, P3{0, 1, 0}, p.b, p.a) : o.rim == 3 ? F.ellipse(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, p.b, p.a) : F.ellipse(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, p.a * f, p.b * f)); }
  const int eSec = F.closedEdge(StepFile::controls(sec));
  const int tube = F.ellipticTube(p.a, p.b, p.L);
  // the cone: CONICAL_SURFACE(position, radius there, half angle), the radius growing along the axis: from 0.3 below the apex, downward
  const double h0 = 0.3; const int cone = F.add("CONICAL_SURFACE(''," + StepFile::ref(F.axis(P3{p.cx, p.cy, p.H + o.apexLift - h0}, P3{0, 0, -1})) + "," + StepFile::num(P.s * h0 * p.t) + "," + StepFile::num(std::atan(p.t) * o.angleFactor) + ")");
  const P3 r0 = rim[0], r1 = rim[1], s0 = sec[0], s1 = sec[1], out0{1, 0, 0};  // (at the angle 0 the tube's normal is +x)
  std::vector<int> faces;
  faces.push_back(F.face(F.bound(eRim, r0, r1, P3{0, 0, -1}, P3{-1, 0, 0}, true), F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true));
  faces.push_back(F.face(F.bound(eRim, r0, r1, out0, P3{0, 0, 1}, true) + "," + F.bound(eSec, s0, s1, out0, P3{0, 0, -1}, false), tube, true));
  { const P3 apex{p.cx, p.cy, p.H}, up = apex - s0, radial = P3{s0[0] - p.cx, s0[1] - p.cy, 0} * (1 / std::hypot(s0[0] - p.cx, s0[1] - p.cy)), n = radial * (1 / std::sqrt(1 + p.t * p.t)) + P3{0, 0, 1} * (p.t / std::sqrt(1 + p.t * p.t));
    faces.push_back(F.face(F.bound(eSec, s0, s1, n, up, true, o.turnLoop), cone, true)); }
  return F.finish(faces);
}

// ---- the grooved rod: the tube from z = 0 to L, less the ring round the z axis at the height zc (R the radius of its circle, r of its tube)
struct Groove { double a = 1, b = 0.8, L = 3, zc = 1.4, R = 1.3, r = 0.6; };
static double grooveVolume(const Groove& g) {
  // what the ring takes away: over the ellipse, 2 sqrt(r^2 - (rho - R)^2) where rho > R - r; along rho in closed form (u = (rho - R) / r)
  auto F1 = [](double u) { return 0.5 * (u * std::sqrt(std::max(0.0, 1 - u * u)) + std::asin(u)); }; auto F2 = [](double u) { return -std::pow(std::max(0.0, 1 - u * u), 1.5) / 3; };
  const double cut = roundSum(4096, [&](double th) { const double c = std::cos(th), s = std::sin(th), re = g.a * g.b / std::sqrt(g.b * g.b * c * c + g.a * g.a * s * s), u1 = (re - g.R) / g.r;
    return u1 <= -1 ? 0.0 : 2 * g.r * g.r * (g.R * (F1(u1) - F1(-1)) + g.r * (F2(u1) - F2(-1))); });
  return PI * g.a * g.b * g.L - cut;
}
static std::string writeGroove(const Groove& g, const Placing& P = Placing(), double ringScale = 1, int samples = 96) {
  StepFile F(P);
  auto pt = [&](double f, double sg) { const double x = g.a * std::cos(f), y = g.b * std::sin(f), d = std::hypot(x, y) - g.R; return P3{x, y, g.zc + sg * std::sqrt(g.r * g.r - d * d)}; };
  const std::vector<P3> rim0 = ringOf(samples, [&](double f) { return P3{g.a * std::cos(f), g.b * std::sin(f), 0}; }), rim1 = ringOf(samples, [&](double f) { return P3{g.a * std::cos(f), g.b * std::sin(f), g.L}; });
  const std::vector<P3> lo = ringOf(samples, [&](double f) { return pt(f, -1); }), hi = ringOf(samples, [&](double f) { return pt(f, 1); });
  const int e0 = F.closedEdge(StepFile::controls(rim0)), e1 = F.closedEdge(StepFile::controls(rim1)), eLo = F.closedEdge(StepFile::controls(lo)), eHi = F.closedEdge(StepFile::controls(hi));
  const int tube = F.ellipticTube(g.a, g.b, g.L);
  const int ring = F.add("TOROIDAL_SURFACE(''," + StepFile::ref(F.axis(P3{0, 0, g.zc}, P3{0, 0, 1})) + "," + StepFile::num(P.s * g.R * ringScale) + "," + StepFile::num(P.s * g.r) + ")");
  const P3 out0{1, 0, 0}; std::vector<int> faces;
  faces.push_back(F.face(F.bound(e0, rim0[0], rim0[1], P3{0, 0, -1}, P3{-1, 0, 0}, true), F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true));
  faces.push_back(F.face(F.bound(e0, rim0[0], rim0[1], out0, P3{0, 0, 1}, true) + "," + F.bound(eLo, lo[0], lo[1], out0, P3{0, 0, -1}, false), tube, true));
  { // the ring's face: the solid is outside the ring, so its normal out of the solid points to the middle of the ring's tube
    const P3 c0{g.R, 0, g.zc}, mid{g.R - g.r, 0, g.zc};
    faces.push_back(F.face(F.bound(eLo, lo[0], lo[1], c0 - lo[0], mid - lo[0], true) + "," + F.bound(eHi, hi[0], hi[1], c0 - hi[0], mid - hi[0], false), ring, false)); }
  faces.push_back(F.face(F.bound(eHi, hi[0], hi[1], out0, P3{0, 0, 1}, true) + "," + F.bound(e1, rim1[0], rim1[1], out0, P3{0, 0, -1}, false), tube, true));
  faces.push_back(F.face(F.bound(e1, rim1[0], rim1[1], P3{0, 0, 1}, P3{-1, 0, 0}, true), F.plane(P3{0, 0, g.L}, P3{0, 0, 1}), true));
  return F.finish(faces);
}

// ---- the shaft: a cylinder round the y axis (radius RA, from y = 0 to L) with a hole along z through (0, yh) (radius
// rB), both ends of the hole chamfered: a ruled strip from the curve at the radius r0 on the shaft's cylinder down to
// the curve on the hole's cylinder, d below where the hole would meet the shaft
struct Shaft { double RA = 1, L = 4, yh = 1.7, rB = 0.3, r0 = 0.42, d = 0.12; };
static double shaftVolume(const Shaft& s) {
  auto gauss = [](double a, double b, const std::function<double(double)>& f) { double sum = 0; const int m = 6; for (int i = 0; i < m; ++i) for (int g = 0; g < 8; ++g) { const double x0 = a + (b - a) * i / m, x1 = a + (b - a) * (i + 1) / m; sum += 0.5 * (x1 - x0) * GW[g] * f(0.5 * (x0 + x1) + 0.5 * (x1 - x0) * GX[g]); } return sum; };
  const double hole = roundSum(2048, [&](double f) { const double c = std::cos(f); return gauss(0, s.rB, [&](double rho) { return 2 * std::sqrt(s.RA * s.RA - rho * rho * c * c) * rho; }); });
  const double chamfer = !(s.r0 > s.rB) ? 0.0 : roundSum(2048, [&](double f) { const double c = std::cos(f), z0 = std::sqrt(s.RA * s.RA - s.r0 * s.r0 * c * c), z1 = std::sqrt(s.RA * s.RA - s.rB * s.rB * c * c) - s.d;
    return gauss(s.rB, s.r0, [&](double rho) { return (std::sqrt(s.RA * s.RA - rho * rho * c * c) - (z1 + (rho - s.rB) / (s.r0 - s.rB) * (z0 - z1))) * rho; }); });
  return PI * s.RA * s.RA * s.L - hole - 2 * chamfer;
}
// (the hole's radius as the file states it, times; the strips' outer rows moved off the shaft. 12 points round each
// edge: a strip has a patch for every span, and the time of the read grows with their number squared - 21 s with 12,
// 37 s with 16, measured 2026-12-07; the strips of the corpus have 15 spans)
struct ShaftOpt { double holeInFile = 1, outerLift = 0; int samples = 12; };
static std::string writeShaft(const Shaft& s, const Placing& P = Placing(), const ShaftOpt& o = ShaftOpt()) {
  StepFile F(P);
  auto outer = [&](double f, double sg) { const double c = std::cos(f); return P3{s.r0 * c, s.yh + s.r0 * std::sin(f), sg * (std::sqrt(s.RA * s.RA - s.r0 * s.r0 * c * c) + o.outerLift)}; };
  auto inner = [&](double f, double sg) { const double c = std::cos(f); return P3{s.rB * c, s.yh + s.rB * std::sin(f), sg * (std::sqrt(s.RA * s.RA - s.rB * s.rB * c * c) - s.d)}; };
  const int cylA = F.add("CYLINDRICAL_SURFACE(''," + StepFile::ref(F.axis(P3{0, 0, 0}, P3{0, 1, 0})) + "," + StepFile::num(P.s * s.RA) + ")");
  const int cylB = F.add("CYLINDRICAL_SURFACE(''," + StepFile::ref(F.axis(P3{0, s.yh, 0}, P3{0, 0, 1})) + "," + StepFile::num(P.s * s.rB * o.holeInFile) + ")");
  const P3 a0{s.RA, 0, 0}, a1{s.RA * std::cos(0.1), 0, -s.RA * std::sin(0.1)};  // (a circle round +y runs from +x towards -z)
  const int eC0 = F.circleEdge(P3{0, 0, 0}, P3{0, 1, 0}, a0), eC1 = F.circleEdge(P3{0, s.L, 0}, P3{0, 1, 0}, a0 + P3{0, s.L, 0});
  std::vector<int> faces; std::string onA = F.bound(eC0, a0, a1, P3{1, 0, 0}, P3{0, 1, 0}, true) + "," + F.bound(eC1, a0, a1, P3{1, 0, 0}, P3{0, -1, 0}, false), onB;
  faces.push_back(F.face(F.bound(eC0, a0, a1, P3{0, -1, 0}, P3{-1, 0, 0}, true), F.plane(P3{0, 0, 0}, P3{0, -1, 0}), true));
  faces.push_back(F.face(F.bound(eC1, a0, a1, P3{0, 1, 0}, P3{-1, 0, 0}, true), F.plane(P3{0, s.L, 0}, P3{0, 1, 0}), true));
  for (double sg : {1.0, -1.0}) {
    const std::vector<P3> C0 = StepFile::controls(ringOf(o.samples, [&](double f) { return outer(f, sg); })), C1 = StepFile::controls(ringOf(o.samples, [&](double f) { return inner(f, sg); }));
    const int eO = F.closedEdge(C0), eI = F.closedEdge(C1); const size_t n = C0.size();
    // the strip: degree (1, 3), the rows the control points of its two edges, the knots round it running on (not clamped)
    std::string r0, r1, mu, kn;
    for (size_t i = 0; i < n + 3; ++i) { r0 += (i ? "," : "") + StepFile::ref(F.pt(C0[i % n])); r1 += (i ? "," : "") + StepFile::ref(F.pt(C1[i % n])); }
    for (size_t i = 0; i < n + 7; ++i) { mu += i ? ",1" : "1"; kn += (i ? "," : "") + StepFile::num((double)i); }
    const int strip = F.add("B_SPLINE_SURFACE_WITH_KNOTS('',1,3,((" + r0 + "),(" + r1 + ")),.UNSPECIFIED.,.F.,.T.,.F.,(2,2),(" + mu + "),(0.,1.),(" + kn + "),.UNSPECIFIED.)");
    // (the curves start at the angle 2 pi / samples: the first point of a closed B-spline curve through Q is Q[1])
    const double f0 = 2 * PI / o.samples, f1 = 2 * f0; const P3 o0 = outer(f0, sg), o1 = outer(f1, sg), i0 = inner(f0, sg), i1 = inner(f1, sg);
    const P3 rad{std::cos(f0), std::sin(f0), 0}, across = i0 - o0, round = o1 - o0;  // the strip's own normal: d/du x d/dv = across x round
    P3 nrm = cross3(across, round); const bool same = dot3(nrm, rad) < 0; if (!same) nrm = nrm * -1.0;  // out of the solid: towards the hole's axis
    const P3 nA{o0[0] / s.RA, 0, o0[2] / s.RA};
    faces.push_back(F.face(F.bound(eO, o0, o1, nrm, across, true) + "," + F.bound(eI, i0, i1, nrm, across * -1.0, false), strip, same));
    onA += "," + F.bound(eO, o0, o1, nA, rad, false);
    onB += std::string(onB.empty() ? "" : ",") + F.bound(eI, i0, i1, rad * -1.0, P3{0, 0, -sg}, onB.empty());
  }
  faces.push_back(F.face(onA, cylA, true));
  faces.push_back(F.face(onB, cylB, false));
  return F.finish(faces);
}

// ---------------------------------------------------------------- 5. known solutions
static void testRoundKnown() {
  std::printf("[a cone, a ring, and chamfers that are ruled strips: known volumes]\n");
  // a round pencil with the cone on its axis: pi a^2 (H - 2 a / (3 t)). The judge against it, and the reader (the
  // section is a flat circle here - the degenerate member of the family, a solid of revolution: this reader leaves it
  // to the reader of solids of revolution, which must then take it in, with that volume)
  { Pencil p; p.a = p.b = 0.75; p.cx = p.cy = 0; p.H = 2; p.t = 0.75; const double want = PI * p.a * p.a * (p.H - 2 * p.a / (3 * p.t));
    CHECK(relNear(pencilVolume(p), want, 1e-12));
    std::string why; const std::string txt = writePencil(p); const double v = readVolume(txt, 1e-6, why); CHECK(v < 0 || relNear(v, want, 1e-6));
    if (v < 0) { MixedSolid m; std::string w; const bool rev = revolvedSolidOfBrep(readStep(txt)[0], 1e-6, m, w); CHECK(rev && relNear(volume(m), want, 1e-6));
      std::printf("  a round pencil, the cone on its axis: left to the reader of solids of revolution, which %s\n", rev ? "reads it, the formula holds" : ("refuses it (" + w.substr(0, 160) + ")").c_str()); }
    else std::printf("  a round pencil, the cone on its axis: read, the formula to %.1e\n", std::fabs(v - want) / want); }
  // the judges of the other two against solids the kernel makes itself, of its own exact primitives (boolean())
  { Groove g; g.a = g.b = 0.9;  // a round rod: the kernel's cylinder less the kernel's ring
    const MixedSolid rod = toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(81, 100)}, q(0), q(3)}), ring = toMixed(TorusSolid{Torus{V3(q(0), q(0), q(7, 5)), V3(q(0), q(0), q(1)), q(13, 10), q(3, 5)}});
    try { const double v = volume(boolean(rod, ring, Op::Difference)); CHECK(relNear(grooveVolume(g), v, 1e-7)); std::printf("  the judge of the grooved rod against the kernel's own cylinder less its own ring: %.1e\n", std::fabs(grooveVolume(g) - v) / v); }
    catch (const BoolError& e) { std::printf("    the kernel's own rod less its ring: %s\n", e.what()); CHECK(false); } }
  { Shaft s; s.r0 = s.rB; s.d = 0;  // no chamfer: the kernel's cylinder less the kernel's cylinder
    const MixedSolid A = toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), V3(q(0), q(1), q(0)), q(1)}, q(0), q(4)}), B = toMixed(CylinderSolid{Cylinder{V3(q(0), q(17, 10), q(0)), V3(q(0), q(0), q(1)), q(9, 100)}, q(-2), q(2)});
    try { const double v = volume(boolean(A, B, Op::Difference)); CHECK(relNear(shaftVolume(s), v, 1e-7)); std::printf("  the judge of the shaft, without chamfers, against the kernel's own cylinder less its own cylinder: %.1e\n", std::fabs(shaftVolume(s) - v) / v); }
    catch (const BoolError& e) { std::printf("    the kernel's own shaft less its hole: %s\n", e.what()); CHECK(false); } }
  // the three solids as files, placed and scaled
  double worst = 0; int read = 0, files = 0;
  auto one = [&](const char* what, const std::string& txt, double want, double tol, double eps) {
    std::string why; ++files; const double v = readVolume(txt, tol, why); CHECK(v > 0);
    if (!(v > 0)) { std::printf("    %s: %s\n", what, why.substr(0, 300).c_str()); return; }
    ++read; worst = std::max(worst, std::fabs(v - want) / want); CHECK(relNear(v, want, eps)); if (!relNear(v, want, eps)) std::printf("    %s: %.3e from the judge\n", what, std::fabs(v - want) / want);
  };
  { const Pencil p; const double V = pencilVolume(p);
    one("the pencil", writePencil(p), V, 1e-6, 2e-6);
    one("the pencil, turned", writePencil(p, turned(1)), V, 1e-6, 2e-6);
    one("the pencil, in millimetres, turned", writePencil(p, turned(3, 0.001)), V * 1e-9, 1e-9, 2e-6); }
  { const Groove g; const double V = grooveVolume(g);
    one("the grooved rod", writeGroove(g), V, 1e-6, 2e-6);
    one("the grooved rod, turned, in inches", writeGroove(g, turned(2, 0.0254)), V * 0.0254 * 0.0254 * 0.0254, 2.54e-8, 2e-6); }
  { const Shaft s; const double V = shaftVolume(s);
    one("the shaft", writeShaft(s), V, 1e-6, 5e-6);
    one("the shaft, turned, in millimetres", writeShaft(s, turned(1, 0.001)), V * 1e-9, 1e-9, 5e-6); }
  std::printf("  %d of %d files read (a pencil, a grooved rod, a shaft with a chamfered cross hole; turned, in millimetres and inches): the judges to %.1e\n", read, files, worst);
}

// ---------------------------------------------------------------- 6. files that must be refused
static void testRoundRefused() {
  std::printf("[cones, rings and strips that are not where the edges are]\n");
  int refused = 0, read = 0;
  auto mustRefuse = [&](const char* what, const std::string& txt) { std::string why; const double v = readVolume(txt, 1e-6, why); CHECK(v < 0); if (v < 0) ++refused; else std::printf("    %s: read with the volume %.9f\n", what, v); };
  auto mustRead = [&](const char* what, const std::string& txt, double want) { std::string why; const double v = readVolume(txt, 1e-6, why); CHECK(v > 0 && relNear(v, want, 2e-5)); if (v > 0) ++read; else std::printf("    %s: %s\n", what, why.substr(0, 300).c_str()); };
  const Pencil p; const Groove g; const Shaft s;
  { PencilOpt o; o.edgeScale = 1.03; mustRefuse("the pencil's edge 3% too large", writePencil(p, Placing(), o)); }
  { PencilOpt o; o.angleFactor = 1.05; mustRefuse("the cone's angle 5% larger than the edge says", writePencil(p, Placing(), o)); }
  { PencilOpt o; o.apexLift = 0.08; mustRefuse("the cone 0.08 above its edge", writePencil(p, Placing(), o)); }
  { PencilOpt o; o.turnLoop = true; mustRefuse("the cone's face running its edge the wrong way", writePencil(p, Placing(), o)); }
  mustRefuse("the ring 4% larger than its edges say", writeGroove(g, Placing(), 1.04));
  { ShaftOpt o; o.holeInFile = 1.1; mustRefuse("the hole 10% wider than the strips' inner edges", writeShaft(s, Placing(), o)); }
  { ShaftOpt o; o.outerLift = 0.05; mustRefuse("the strips' outer edges 0.05 above the shaft", writeShaft(s, Placing(), o)); }
  // within the reader's bound: read, and the solid is the exact one all the same (the cone and the ring are the file's surfaces, the edges only tell where)
  { PencilOpt o; o.edgeScale = 1.0002; mustRead("the pencil's edge a little large", writePencil(p, Placing(), o), pencilVolume(p)); }
  { PencilOpt o; o.samples = 24; mustRead("the pencil's edge a coarse curve", writePencil(p, Placing(), o), pencilVolume(p)); }
  std::printf("  %d refused, %d read\n", refused, read);
}

// ---------------------------------------------------------------- 7. families at random, against the judges; and as operands
static void testRoundRandom() {
  std::printf("[pencils, grooved rods and shafts at random]\n");
  std::mt19937 rng(20261208); std::uniform_real_distribution<double> un(-1, 1);
  int read = 0, files = 0, ops = 0; double worst = 0, worstId = 0, worstCut = 0;
  auto operand = [&](const MixedSolid& A, double v, double s, const P3& c) {
    // a box over a corner of the solid, and a plane: union + intersection = solid + box, difference + intersection = solid, the two parts of a cut = solid
    try {
      const MixedSolid B = toMixed(makeBox(Q::fromDouble((c[0] - 0.71) * s), Q::fromDouble((c[1] - 0.33) * s), Q::fromDouble((c[2] - 0.27) * s), Q::fromDouble((c[0] + 0.52) * s), Q::fromDouble((c[1] + 1.9) * s), Q::fromDouble((c[2] + 2.3) * s)));
      const double vb = volume(B), vu = volume(boolean(A, B, Op::Union)), vi = volume(boolean(A, B, Op::Intersection)), vd = volume(boolean(A, B, Op::Difference));
      const double id = std::max(std::fabs(vu + vi - v - vb) / (v + vb), std::fabs(vd + vi - v) / v); worstId = std::max(worstId, id); CHECK(vi > 0 && vd > 0 && id < 1e-8);
      const SolidSplit sp = splitByPlane(A, Plane{V3(q(3), q(1), q(2)), Q::fromDouble((3 * c[0] + c[1] + 2 * c[2] + 0.37) * s)});
      const double cut = std::fabs(volume(sp.below) + volume(sp.above) - v) / v; worstCut = std::max(worstCut, cut); CHECK(analyze(sp.below).closed && analyze(sp.above).closed && volume(sp.below) > 0 && volume(sp.above) > 0 && cut < 1e-8);
      ++ops;
    } catch (const BoolError& e) { std::printf("    as an operand: %s\n", e.what()); CHECK(false); }
  };
  auto one = [&](const char* what, int it, const std::string& txt, double want, double tol, double eps, MixedSolid* keep) {
    std::string why; ++files; const double v = readVolume(txt, tol, why, keep); CHECK(v > 0);
    if (!(v > 0)) { std::printf("    %s %d: %s\n", what, it, why.substr(0, 300).c_str()); return -1.0; }
    ++read; worst = std::max(worst, std::fabs(v - want) / want); CHECK(relNear(v, want, eps)); if (!relNear(v, want, eps)) std::printf("    %s %d: %.3e from the judge\n", what, it, std::fabs(v - want) / want);
    return v;
  };
  for (int it = 0; it < 6; ++it) {
    Pencil p; p.a = 1 + 0.2 * un(rng); p.b = 0.75 + 0.15 * un(rng); p.cx = 0.25 * un(rng); p.cy = 0.2 * un(rng); p.t = 0.8 + 0.35 * un(rng); p.H = (p.a + std::hypot(p.cx, p.cy)) / p.t + 0.4 + 0.2 * un(rng); p.L = p.H + 0.5;  // (H: the cone meets the tube above its bottom all round)
    const double s = it % 3 == 1 ? 0.001 : 1; const Placing P = it % 2 ? turned(1 + it % 3, s) : turned(0, s); MixedSolid A;
    const double v = one("pencil", it, writePencil(p, P), pencilVolume(p) * s * s * s, 1e-6 * s, 2e-6, &A);
    if (v > 0 && it == 0) operand(A, v, s, P3{0, 0, 1.2});
  }
  for (int it = 0; it < 3; ++it) {
    Groove g; g.a = 1 + 0.1 * un(rng); g.b = 0.8 + 0.08 * un(rng); g.R = 1.32 + 0.05 * un(rng); g.r = 0.62 + 0.04 * un(rng); g.zc = 1.5 + 0.3 * un(rng); MixedSolid A;
    const double v = one("grooved rod", it, writeGroove(g, it == 1 ? turned(3) : Placing()), grooveVolume(g), 1e-6, 2e-6, &A);
    if (v > 0 && it == 0) operand(A, v, 1, P3{0, 0, 1.1});
  }
  for (int it = 0; it < 2; ++it) {
    Shaft s; s.RA = 1 + 0.1 * un(rng); s.rB = 0.3 + 0.05 * un(rng); s.r0 = s.rB + 0.12 + 0.04 * un(rng); s.d = 0.12 + 0.04 * un(rng); s.yh = 1.8 + 0.4 * un(rng);
    if (it == 1) { s.rB = 0.12; s.r0 = 0.45; s.d = 0.3; }  // (a wide chamfer on a narrow hole: its rulings would meet a little below the hole's edge)
    MixedSolid A; const double v = one("shaft", it, writeShaft(s, it == 1 ? turned(2) : Placing()), shaftVolume(s), 1e-6, 5e-6, &A);
    if (v > 0 && it == 0) operand(A, v, 1, P3{0, 1.1, 0});
  }
  std::printf("  %d of %d read: the judges to %.1e. %d as operands (a box, a plane): the identities to %.1e, the parts of a cut add up to %.1e\n", read, files, worst, ops, worstId, worstCut);
}

// ---------------------------------------------------------------- 8. edges on ELLIPSEs
// The readers of this file sample the edges of the file (step_trimmed.hpp: edgePoints) to compare them with the edges
// of what they build, and to measure the caps of a prism. An edge on an ELLIPSE was sampled as a circle - its first
// vertex turned round the axis - so that a file with such an edge was refused (its "edge" stood off the solid by up
// to the difference of the half axes), and a file whose ELLIPSE lay off a circle of the solid was not found out
// (docs/DECISIONS.md, 2026-12-08). Files written by hand:
//   * the pencil of section 5, the edge at the foot of its tube written as the ELLIPSE it is (trimmedSolidOfBrep);
//   * a tube of elliptic section cut along by a plane - a prism over the part of an ellipse on one side of a chord,
//     the edges of its caps arcs of ELLIPSEs (prismSolidOfBrep: the wall is cut, the stepped prism reads it);
//   * a cylinder whose top edge is written as an ELLIPSE of 1 by 0.8 though the surfaces meet in a circle
//     (revolvedSolidOfBrep: every edge must be a circle round the axis).
// Known solutions: the judge of the pencil (section 5), the area of a segment of an ellipse times the height, and the
// same prism made by the kernel from its own exact parts - whose section is a circle (the degenerate member: a = b).
struct Dee { double a = 1.3, b = 0.8, L = 2, c = 0.4; bool right = false; };  // the part x <= c of the tube (right: x >= c)
static double deeVolume(const Dee& d) { const double u = d.c / d.a, left = PI - std::acos(u) + u * std::sqrt(1 - u * u); return d.L * d.a * d.b * (d.right ? PI - left : left); }
// (ell: 1 the ELLIPSEs as they are, 2 the smaller half axis first, 3 the edges against their curves, 4 an ELLIPSE 3% too large, 5 the two half axes exchanged)
static std::string writeDee(const Dee& d, const Placing& P = Placing(), int ell = 1) {
  StepFile F(P); const double phi = std::acos(d.c / d.a), a0 = d.right ? -phi : phi, a1 = d.right ? phi : 2 * PI - phi, f = ell == 4 ? 1.03 : 1;
  auto at = [&](double ang, double z) { return P3{d.a * std::cos(ang), d.b * std::sin(ang), z}; };
  const P3 S0 = at(a0, 0), E0 = at(a1, 0), S1 = at(a0, d.L), E1 = at(a1, d.L);
  const int vS0 = F.vertex(S0), vE0 = F.vertex(E0), vS1 = F.vertex(S1), vE1 = F.vertex(E1);
  auto curve = [&](double z) { return ell == 2 ? F.ellipse(P3{0, 0, z}, P3{0, 0, 1}, P3{0, 1, 0}, d.b, d.a) : ell == 5 ? F.ellipse(P3{0, 0, z}, P3{0, 0, 1}, P3{1, 0, 0}, d.b, d.a) : F.ellipse(P3{0, 0, z}, P3{0, 0, 1}, P3{1, 0, 0}, d.a * f, d.b * f); };
  // the arcs from S to E, counter-clockwise seen from +z (`fwd`: whether the edge itself runs that way)
  const bool fwd = ell != 3; const int c0 = curve(0), c1 = curve(d.L);
  const int arc0 = fwd ? F.edge(vS0, vE0, c0) : F.edge(vE0, vS0, c0, false), arc1 = fwd ? F.edge(vS1, vE1, c1) : F.edge(vE1, vS1, c1, false);
  const int chord0 = F.edge(vE0, vS0, F.line(E0, S0)), chord1 = F.edge(vE1, vS1, F.line(E1, S1)), upS = F.edge(vS0, vS1, F.line(S0, S1)), upE = F.edge(vE0, vE1, F.line(E0, E1));
  const int tube = F.ellipticTube(d.a, d.b, d.L); std::vector<int> faces;
  faces.push_back(F.face(F.loop({{arc0, fwd}, {upE, true}, {arc1, !fwd}, {upS, false}}), tube, true));
  faces.push_back(F.face(F.loop({{chord0, true}, {upS, true}, {chord1, false}, {upE, false}}), F.plane(P3{d.c, 0, 0}, P3{d.right ? -1.0 : 1.0, 0, 0}), true));
  faces.push_back(F.face(F.loop({{arc0, !fwd}, {chord0, false}}), F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true));
  faces.push_back(F.face(F.loop({{arc1, fwd}, {chord1, true}}), F.plane(P3{0, 0, d.L}, P3{0, 0, 1}), true));
  return F.finish(faces);
}
// the tube of elliptic section (a by b) from z = 0, cut by the plane z = H + k x: its volume is pi a b H
struct Slanted { double a = 1, b = 0.8, H = 2, k = 0.5, L = 4; };
// (ell: 1 the ELLIPSE of the cut as it is, 2 its smaller half axis first, 4 an ELLIPSE 3% too large, 5 the two half axes exchanged)
static std::string writeSlanted(const Slanted& t, const Placing& P = Placing(), int ell = 1) {
  StepFile F(P); const double ra = t.a * std::sqrt(1 + t.k * t.k), f = ell == 4 ? 1.03 : 1;
  const P3 A{t.a, 0, 0}, A1{t.a * std::cos(0.1), t.b * std::sin(0.1), 0}, B{t.a, 0, t.H + t.k * t.a}, B1{t.a * std::cos(0.1), t.b * std::sin(0.1), t.H + t.k * t.a * std::cos(0.1)}, top{0, 0, t.H}, n{-t.k, 0, 1}, nu = n * (1 / len3(n));
  const int vA = F.vertex(A), vB = F.vertex(B), eRim = F.edge(vA, vA, F.ellipse(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, t.a, t.b));
  const int eCut = F.edge(vB, vB, ell == 2 ? F.ellipse(top, n, P3{0, 1, 0}, t.b, ra) : ell == 5 ? F.ellipse(top, n, P3{1, 0, t.k}, t.b, ra) : F.ellipse(top, n, P3{1, 0, t.k}, ra * f, t.b * f));
  const int tube = F.ellipticTube(t.a, t.b, t.L); const P3 out0{1, 0, 0}; std::vector<int> faces;
  faces.push_back(F.face(F.bound(eRim, A, A1, P3{0, 0, -1}, P3{-1, 0, 0}, true), F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true));
  faces.push_back(F.face(F.bound(eRim, A, A1, out0, P3{0, 0, 1}, true) + "," + F.bound(eCut, B, B1, out0, P3{0, 0, -1}, false), tube, true));
  faces.push_back(F.face(F.bound(eCut, B, B1, nu, P3{-1, 0, -t.k}, true), F.plane(top, n), true));
  return F.finish(faces);
}
static void testEllipseEdges() {
  std::printf("[edges on ELLIPSEs: the foot of the pencil, a prism over a part of an ellipse, a cylinder whose circle is written as an ellipse]\n");
  // ---- the pencil, the foot of its tube an ELLIPSE
  { const Pencil p; const double V = pencilVolume(p); int read = 0, files = 0; double worst = 0;
    auto one = [&](const char* what, const std::string& txt, double want, double tol) {
      std::string why; ++files; const double v = readVolume(txt, tol, why); CHECK(v > 0);
      if (!(v > 0)) { std::printf("    %s: %s\n", what, why.substr(0, 300).c_str()); return; }
      ++read; worst = std::max(worst, std::fabs(v - want) / want); CHECK(relNear(v, want, 2e-6)); if (!relNear(v, want, 2e-6)) std::printf("    %s: %.3e from the judge\n", what, std::fabs(v - want) / want);
    };
    { PencilOpt o; o.rim = 1; one("the pencil, its foot an ELLIPSE", writePencil(p, Placing(), o), V, 1e-6); one("the pencil, its foot an ELLIPSE, turned", writePencil(p, turned(1), o), V, 1e-6); one("the pencil, its foot an ELLIPSE, in millimetres, turned", writePencil(p, turned(3, 0.001), o), V * 1e-9, 1e-9); }
    { PencilOpt o; o.rim = 2; one("the pencil, its foot an ELLIPSE with the smaller half axis first", writePencil(p, Placing(), o), V, 1e-6); one("the same, turned", writePencil(p, turned(2), o), V, 1e-6); }
    // the degenerate member: a round tube with the cone off its axis, the foot an ELLIPSE with two equal half axes
    { Pencil r; r.a = r.b = 0.9; PencilOpt o; o.rim = 1; one("a round pencil, its foot an ELLIPSE with two equal half axes", writePencil(r, Placing(), o), pencilVolume(r), 1e-6); }
    std::printf("  %d of %d pencils whose foot is an ELLIPSE read: the judge to %.1e\n", read, files, worst);
  }
  // ---- the tube cut at a slant by a plane: an ELLIPSE between a free-form surface and a plane that is no end of it
  { const Slanted t; const double V = PI * t.a * t.b * t.H; int read = 0, files = 0; double worst = 0;
    for (int ell : {1, 2}) for (int pl = 0; pl < 4; ++pl) {
      const Placing P = pl == 3 ? turned(3, 25.4) : turned(pl); std::string why; ++files; const double v = readVolume(writeSlanted(t, P, ell), 1e-6 * P.s, why), want = V * P.s * P.s * P.s; CHECK(v > 0);
      if (!(v > 0)) { std::printf("    the tube cut at a slant (%d, placement %d): %s\n", ell, pl, why.substr(0, 300).c_str()); continue; }
      ++read; worst = std::max(worst, std::fabs(v - want) / want); CHECK(relNear(v, want, 2e-6));
    }
    { Slanted u; u.k = -1.1; u.a = 0.6; u.b = 1.1; u.H = 1.4; std::string why; ++files; const double v = readVolume(writeSlanted(u, turned(2), 1), 1e-6, why), want = PI * u.a * u.b * u.H; CHECK(v > 0 && relNear(v, want, 2e-6));
      if (v > 0) { ++read; worst = std::max(worst, std::fabs(v - want) / want); } else std::printf("    another tube cut at a slant: %s\n", why.substr(0, 300).c_str()); }
    std::printf("  %d of %d tubes cut at a slant read: pi a b H to %.1e\n", read, files, worst);
    // the file's ELLIPSE is not the cut (3% too large; its half axes exchanged): refused
    for (int ell : {4, 5}) for (int pl : {0, 1}) { std::string why; const double v = readVolume(writeSlanted(t, turned(pl), ell), 1e-6, why); CHECK(v < 0); if (!(v < 0)) std::printf("    a tube whose cut is written as another ellipse (%d) was read, with the volume %.9g (pi a b H: %.9g)\n", ell, v, V); }
  }
  // ---- the prism over a part of an ellipse
  { int read = 0, files = 0; double worst = 0;
    auto one = [&](const char* what, const Dee& d, const Placing& P, int ell, double tol) {
      const double want = deeVolume(d) * P.s * P.s * P.s; ++files;
      std::vector<LooseBrep> bs = readStep(writeDee(d, P, ell)); MixedSolid m; std::string why; const bool ok = bs.size() == 1 && prismSolidOfBrep(bs[0], tol, m, why); CHECK(ok);
      if (!ok) { std::printf("    %s: %s\n", what, why.substr(0, 300).c_str()); return; }
      const MTopo t = analyze(m); const double v = volume(m); CHECK(t.closed && t.S == 1); CHECK(relNear(v, want, 1e-8)); ++read; worst = std::max(worst, std::fabs(v - want) / want);
      if (!relNear(v, want, 1e-8)) std::printf("    %s: the volume %.12g, the formula %.12g\n", what, v, want);
    };
    for (int ell : {1, 2, 3}) for (int right = 0; right < 2; ++right) {
      Dee d; d.right = right == 1; one("the prism over a part of an ellipse", d, Placing(), ell, 1e-6); one("the same, turned", d, turned(1), ell, 1e-6); one("the same, in millimetres, turned", d, turned(3, 0.001), ell, 1e-9);
      Dee e; e.a = 0.7; e.b = 1.9; e.c = -0.2; e.L = 0.6; e.right = right == 1; one("a prism over a part of an upright ellipse", e, turned(2), ell, 1e-6);
    }
    // the degenerate member, and the kernel's own: a = b, the tube a round cylinder (a B-spline surface in the file) - the kernel's cylinder cut along by a plane
    // (no prism for prismSolidOfBrep - "no free-form face": the tube is taken for the cylinder it is, and healBrep reads the file)
    { Dee d; d.a = d.b = 1; d.c = 0.5; d.L = 2;
      try { const MixedSolid h = healBrep(readStep(writeDee(d))[0], 1e-6); CHECK(analyze(h).closed && relNear(volume(h), deeVolume(d), 1e-9)); }
      catch (const BoolError& e) { std::printf("    a prism over a part of a circle, its edges ELLIPSEs with two equal half axes: %s\n", e.what()); CHECK(false); }
      try { const MixedSolid k = splitByPlane(toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1)}, q(0), q(2)}), Plane{V3(q(1), q(0), q(0)), q(1, 2)}).below; CHECK(relNear(volume(k), deeVolume(d), 1e-9)); }
      catch (const BoolError& e) { std::printf("    the kernel's own cylinder cut along: %s\n", e.what()); CHECK(false); } }
    std::printf("  %d of %d prisms over a part of an ellipse read: the formula to %.1e\n", read, files, worst);
    // ELLIPSEs that are not the edges of the tube: refused
    for (int ell : {4, 5}) for (int pl : {0, 1}) { std::vector<LooseBrep> bs = readStep(writeDee(Dee(), turned(pl), ell)); MixedSolid m; std::string why; const bool ok = bs.size() == 1 && prismSolidOfBrep(bs[0], 1e-6, m, why); CHECK(!ok); if (ok) std::printf("    a prism whose edges are other ellipses (%d) was read, with the volume %.9g (the tube's: %.9g)\n", ell, volume(m), deeVolume(Dee())); }
  }
  // ---- a cylinder as a solid of revolution: its top edge a CIRCLE (read), an ELLIPSE of 1 by 0.8 with its centre on the axis (refused: no circle round the axis)
  for (int bad = 0; bad < 2; ++bad) for (int pl : {0, 1}) {
    StepFile F(turned(pl)); const P3 A{1, 0, 0}, B{1, 0, 3}; const int vA = F.vertex(A), vB = F.vertex(B);
    const int e0 = F.edge(vA, vA, F.ellipse(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, 1, 1)), e1 = F.edge(vB, vB, F.ellipse(P3{0, 0, 3}, P3{0, 0, 1}, P3{1, 0, 0}, 1, bad ? 0.8 : 1));
    const int cyl = F.add("CYLINDRICAL_SURFACE(''," + StepFile::ref(F.axis(P3{0, 0, 0}, P3{0, 0, 1})) + ",1.)");
    const std::string txt = F.finish({F.face(F.loop({{e0, true}}) + "," + F.loop({{e1, false}}, false), cyl, true), F.face(F.loop({{e0, false}}), F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true), F.face(F.loop({{e1, true}}), F.plane(P3{0, 0, 3}, P3{0, 0, 1}), true)});
    MixedSolid m; std::string why; const bool ok = revolvedSolidOfBrep(readStep(txt)[0], 1e-6, m, why);
    if (!bad) { CHECK(ok && relNear(volume(m), 3 * PI, 1e-9)); if (!ok) std::printf("    a cylinder as a solid of revolution: %s\n", why.substr(0, 300).c_str()); }
    else { CHECK(!ok); if (ok) std::printf("    a cylinder whose top edge is written as an ellipse of 1 by 0.8 was read as a solid of revolution (volume %.9g)\n", volume(m)); }
  }
}

int main() {
  std::setvbuf(stdout, nullptr, _IONBF, 0);  // (a suite that is stopped has printed what it did until then)
  if (std::getenv("TESTS_TRIMMED_ONLY_ELLIPSES")) { testEllipseEdges(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }  // (for looking into this section alone)
  testTorusPipe();
  testRefused();
  testRandomTubes();
  testOperations();
  testRoundKnown();
  testRoundRefused();
  testRoundRandom();
  testEllipseEdges();
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
