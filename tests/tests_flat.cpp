// tests_fast_flat — a face curved two ways laid flat, and back (include/ek/fast/fb_flat.hpp: Smash, Squish, SquishBack).
//   FBF_N=n   random faces (default 24)   FBF_SEED=s   FBF_ONLY="random 7"   that one alone
// The referees, none of them the way the pattern is made:
//   flat faces      every two corners as far apart in the pattern as on the face (congruent)
//   cylinders       the unrolled rectangle: two points of the face (u, v) are hypot(r du, dv) apart in the pattern
//   cones           the unrolled sector: the law of cosines with the slant heights and the angle u sin(half angle)
//   a cap of a ball round its pole: the best pattern turned round the pole, found as a curve of one variable (the radius in the pattern
//                   of the circle of geodesic radius rho) by its own small linear system, against Squish's energy and rim
//   any face        stretch and compression measured again from the corners (the singular values of the map of each triangle on the face to that in
//                   the pattern), no triangle turned over, no two pieces of the border crossing (all pairs), the energy of Squish no
//                   more than that of Smash and of the azimuthal equidistant map of the face; points and curves there and back again,
//                   and what comes back lies on the surface by its own formula
#include "fast/fb_flat.hpp"
#include "fast/fb_boolean.hpp"
#include "fast/fb_local.hpp"
#include "fast/fb_trim.hpp"
#include "tests_fast_shapes.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
static int g_n = 0, g_bad = 0; static unsigned g_seed = 7; static const char* g_only = std::getenv("FBF_ONLY");
static bool turn(const char* kind, int i) { rng.seed(g_seed * 1000003u + (unsigned)i * 97u + (unsigned)kind[0]); return !g_only || g_only == std::string(kind) + " " + std::to_string(i); }
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 80) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.10g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e, w + ": " + num(a) + ", expected " + num(b) + " (within " + num(e) + ")"); }
template <class F> static void refused(const std::string& w, const std::string& kind, F f) { try { f(); ok(false, w + ": not refused"); } catch (const FastError& e) { ok(e.kind == kind, w + ": refused as " + e.kind + " (" + e.what() + ")"); } }
static P3 any3(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static P3 way3() { for (;;) { const P3 p = any3(1); if (norm(p) > 0.1 && norm(p) < 1) return unit(p); } }
static Frame anyFrame(double r) { return frameZ(any3(r), way3(), way3()); }
static Surf surfOf(Surf::Kind k, const Frame& f, double r, double r2 = 0) { Surf s; s.kind = k; s.f = f; s.r = r; s.r2 = r2; return s; }

// ---- the referees ----
struct Judge { double maxS = 0, maxC = 0, drapeS = 0, drapeC = 0, energy = 0, area3 = 0, area2 = 0; int folded = 0; };
// from the corners alone: s1, s2 the singular values of the map of each triangle on the face to that in the pattern
// how long an edge is along the surface: the chord cut in 16, each point put on the surface (its nearest point), the broken line through them
static double polyOn(const Surf& s, const P3& a, const P3& b, int n) { P3 last = a; double L = 0; UV h = s.nearest(a); for (int k = 1; k <= n; ++k) { const P3 c = a + (b - a) * ((double)k / n); h = s.nearest(c, &h); const P3 x = k == n ? b : s.eval(h.u, h.v); L += dist(last, x); last = x; } return L; }
// the length along the surface: the polylines of 16 and 32 pieces, whose shortfall goes as the square of the piece, extrapolated (Richardson)
static double onSurface(const Surf& s, const P3& a, const P3& b) { if (s.kind == Surf::Plane) return dist(a, b); const double l16 = polyOn(s, a, b, 16), l32 = polyOn(s, a, b, 32); return (4 * l32 - l16) / 3; }
// from the corners alone: each triangle with its sides as long as they are along the surface (onSurface) laid in a plane, and s1, s2 the
// singular values of the map from it to the triangle of the pattern
static Judge judge(const Flat& F, const std::vector<UV>* other = nullptr) {
  const std::vector<UV>& q = other ? *other : F.q; Judge J; std::map<std::pair<int, int>, double> len; auto L = [&](int a, int b) { const auto k = std::make_pair(std::min(a, b), std::max(a, b)); const auto it = len.find(k); if (it != len.end()) return it->second; return len[k] = onSurface(F.s, F.p[(size_t)a], F.p[(size_t)b]); };
  for (size_t t = 0; t + 2 < F.tri.size(); t += 3) { const int i0 = F.tri[t], i1 = F.tri[t + 1], i2 = F.tri[t + 2]; const UV &x = q[(size_t)i0], &y = q[(size_t)i1], &z = q[(size_t)i2];
    double a = L(i0, i1), b = L(i0, i2), c = L(i1, i2); double S[3] = {a, b, c}; std::sort(S, S + 3); const double k = (S[2] + (S[1] + S[0])) * (S[0] - (S[2] - S[1])) * (S[0] + (S[2] - S[1])) * (S[2] + (S[1] - S[0]));
    double ex = a, fx = (a * a + b * b - c * c) / (2 * a), fy = k > 0 ? 0.5 * std::sqrt(k) / a : 0;  // the triangle on the face: (0, 0), (ex, 0), (fx, fy)
    if (!(fy > 0)) { const P3 e = F.p[(size_t)i1] - F.p[(size_t)i0], f = F.p[(size_t)i2] - F.p[(size_t)i0]; ex = norm(e); fx = dot(e, f) / ex; fy = norm(cross(e, f)) / ex; }
    const double px = y.u - x.u, py = y.v - x.v, rx = z.u - x.u, ry = z.v - x.v, turned = px * ry - py * rx, A = 0.5 * ex * fy;
    // the map of the triangle on the face to that of the pattern, J = [p r] [(ex, 0) (fx, fy)]^-1, and its singular values by one turn of
    // Jacobi on its columns (no Gram matrix: that squares how thin a sliver is into the error)
    double c1x = px / ex, c1y = py / ex, c2x = (rx - fx * c1x) / fy, c2y = (ry - fx * c1y) / fy; const double al = c1x * c1x + c1y * c1y, be = c2x * c2x + c2y * c2y, ga = c1x * c2x + c1y * c2y;
    if (ga != 0) { const double ze = (be - al) / (2 * ga), tn = (ze >= 0 ? 1 : -1) / (std::fabs(ze) + std::sqrt(1 + ze * ze)), cs = 1 / std::sqrt(1 + tn * tn), sn = cs * tn;
      const double ax = cs * c1x - sn * c2x, ay = cs * c1y - sn * c2y, bx = sn * c1x + cs * c2x, by = sn * c1y + cs * c2y; c1x = ax; c1y = ay; c2x = bx; c2y = by; }
    const double n1 = std::hypot(c1x, c1y), n2 = std::hypot(c2x, c2y), s1 = std::max(n1, n2), s2 = std::min(n1, n2);
    if (!(turned > 0)) ++J.folded; J.maxS = std::max(J.maxS, s1 - 1); J.maxC = std::max(J.maxC, 1 - s2); if (s2 > 0) J.drapeS = std::max(J.drapeS, 1 / s2 - 1); if (s1 > 0) J.drapeC = std::max(J.drapeC, 1 - 1 / s1); J.energy += A * ((s1 - 1) * (s1 - 1) + (s2 - 1) * (s2 - 1)); J.area3 += A; J.area2 += 0.5 * turned; }
  J.energy /= J.area3; return J; }

static int crossings(const Flat& F) {  // every pair of pieces of the border
  std::vector<std::array<UV, 2>> s; std::vector<std::array<int, 2>> id; for (const auto& L : F.border) for (size_t i = 0; i < L.size(); ++i) { const int a = L[i], b = L[(i + 1) % L.size()]; s.push_back({F.q[(size_t)a], F.q[(size_t)b]}); id.push_back({a, b}); }
  auto side = [](const UV& p, const UV& q, const UV& r) { return (q.u - p.u) * (r.v - p.v) - (q.v - p.v) * (r.u - p.u); }; int n = 0;
  for (size_t i = 0; i < s.size(); ++i) for (size_t j = i + 1; j < s.size(); ++j) { if (id[i][0] == id[j][0] || id[i][0] == id[j][1] || id[i][1] == id[j][0] || id[i][1] == id[j][1]) continue;
      const double d1 = side(s[j][0], s[j][1], s[i][0]), d2 = side(s[j][0], s[j][1], s[i][1]), d3 = side(s[i][0], s[i][1], s[j][0]), d4 = side(s[i][0], s[i][1], s[j][1]); if (d1 * d2 < 0 && d3 * d4 < 0) ++n; }
  return n; }

// how far a point is from the surface, by the formula of the surface (a free form: by many of its points)
static double offSurface(const Surf& s, const P3& p) {
  const P3 l = s.f.local(p); const double h = std::hypot(l.x, l.y);
  switch (s.kind) { case Surf::Plane: return std::fabs(l.z); case Surf::Cylinder: return std::fabs(h - s.r); case Surf::Sphere: return std::fabs(norm(l) - s.r); case Surf::Torus: return std::fabs(std::hypot(h - s.r, l.z) - s.r2);
    case Surf::Cone: { const double c = std::cos(s.r2), sn = std::sin(s.r2); return std::fabs((h - s.r) * c - l.z * sn); }  // (one nappe, the side of positive radius)
    default: {  // from each of the 8 nearest points of a grid (where the surface comes near itself the nearest may be on the wrong part), down to the least
      const int n = 60; std::vector<std::array<double, 3>> g; for (int i = 0; i <= n; ++i) for (int j = 0; j <= n; ++j) { const double u = s.ku.lo() + (s.ku.hi() - s.ku.lo()) * i / n, v = s.kv.lo() + (s.kv.hi() - s.kv.lo()) * j / n; g.push_back({dist(s.eval(u, v), p), u, v}); }
      std::partial_sort(g.begin(), g.begin() + 8, g.end()); double all = 1e300;
      for (int k = 0; k < 8; ++k) { double best = g[(size_t)k][0], bu = g[(size_t)k][1], bv = g[(size_t)k][2], hu = (s.ku.hi() - s.ku.lo()) / n, hv = (s.kv.hi() - s.kv.lo()) / n;
        for (int it = 0; it < 200 && hu > 1e-5 * (s.ku.hi() - s.ku.lo()); ++it) { bool moved = false; for (int a = -1; a <= 1; ++a) for (int b = -1; b <= 1; ++b) { const double u = std::min(std::max(bu + a * hu, s.ku.lo()), s.ku.hi()), v = std::min(std::max(bv + b * hv, s.kv.lo()), s.kv.hi()); const double d = dist(s.eval(u, v), p); if (d < best) { best = d; bu = u; bv = v; moved = true; } } if (!moved) { hu *= 0.5; hv *= 0.5; } }
        // then Gauss-Newton on |S(u, v) - p|^2, the derivatives by differences, a step taken only if it comes nearer (a narrow valley slows the steps above)
        for (int it = 0; it < 30; ++it) { const double e = 1e-6; auto at = [&](double u, double v) { return s.eval(std::min(std::max(u, s.ku.lo()), s.ku.hi()), std::min(std::max(v, s.kv.lo()), s.kv.hi())); };
          const P3 su = (at(bu + e, bv) - at(bu - e, bv)) * (0.5 / e), sv = (at(bu, bv + e) - at(bu, bv - e)) * (0.5 / e), r = p - at(bu, bv);
          const double a = dot(su, su), b = dot(su, sv), c = dot(sv, sv), det = a * c - b * b; if (!(det > 0)) break; const double ru = dot(su, r), rv = dot(sv, r), du = (c * ru - b * rv) / det, dv = (a * rv - b * ru) / det;
          const double u = std::min(std::max(bu + du, s.ku.lo()), s.ku.hi()), v = std::min(std::max(bv + dv, s.kv.lo()), s.kv.hi()), d = dist(s.eval(u, v), p); if (!(d < best)) break; best = d; bu = u; bv = v; }
        all = std::min(all, best); }
      return all; } } }

// the best pattern of a cap of a ball (radius R, angular radius a round the pole) turned round the pole: f(rho), the radius in the pattern of
// the circle of geodesic radius rho; (f' - 1)^2 + (f / (R sin(rho / R)) - 1)^2 over the area, least, by linear elements on K pieces
static void capOptimum(double R, double a, double& energy, double& rim, std::vector<double>* fOut = nullptr) {
  const int K = 4000; const double T = R * a, h = T / K; std::vector<double> d((size_t)K + 1, 0), o((size_t)K + 1, 0), r((size_t)K + 1, 0);  // d: diagonal, o[k]: between k and k + 1
  for (int k = 0; k < K; ++k) { const double m = (k + 0.5) * h, g = R * std::sin(m / R), w = TWO_PI * g, c = w * h / (4 * g * g);
    d[(size_t)k] += w / h + c; d[(size_t)k + 1] += w / h + c; o[(size_t)k] += -w / h + c; r[(size_t)k] -= w; r[(size_t)k + 1] += w; r[(size_t)k] += 2 * c * g; r[(size_t)k + 1] += 2 * c * g; }
  // f(0) = 0: solve for 1..K (Thomas)
  std::vector<double> cp((size_t)K + 1, 0), dp((size_t)K + 1, 0), f((size_t)K + 1, 0); for (int k = 1; k <= K; ++k) { const double lo = k > 1 ? o[(size_t)k - 1] : 0, den = d[(size_t)k] - lo * cp[(size_t)k - 1]; cp[(size_t)k] = k < K ? o[(size_t)k] / den : 0; dp[(size_t)k] = (r[(size_t)k] - lo * dp[(size_t)k - 1]) / den; }
  for (int k = K; k >= 1; --k) f[(size_t)k] = dp[(size_t)k] - (k < K ? cp[(size_t)k] * f[(size_t)k + 1] : 0);
  double E = 0, A = 0; for (int k = 0; k < K; ++k) { const double m = (k + 0.5) * h, g = R * std::sin(m / R), w = TWO_PI * g, sr = (f[(size_t)k + 1] - f[(size_t)k]) / h, sc = 0.5 * (f[(size_t)k] + f[(size_t)k + 1]) / g; E += w * h * ((sr - 1) * (sr - 1) + (sc - 1) * (sc - 1)); A += w * h; }
  energy = E / A; rim = f[(size_t)K]; if (fOut) *fOut = f; }

// the azimuthal equidistant map of the face round the corner nearest to its middle (a pattern made by a formula, to be beaten by Squish)
static std::vector<UV> equidistant(const Flat& F) {
  P3 c; for (const P3& p : F.p) c = c + p * (1.0 / (double)F.p.size()); size_t m = 0; for (size_t i = 0; i < F.p.size(); ++i) if (dist(F.p[i], c) < dist(F.p[m], c)) m = i;
  const UV h = F.s.nearest(F.p[m]); const P3 n = F.s.normal(h.u, h.v), o = F.p[m]; P3 x = cross(n, P3{0.3, 0.5, 0.8}); x = unit(x); const P3 y = cross(n, x); std::vector<UV> q;
  // geodesic distance on the ball by its formula; elsewhere only for balls (else empty)
  if (F.s.kind != Surf::Sphere) return q; const double R = F.s.r; const P3 O = F.s.f.o;
  for (const P3& p : F.p) { const P3 a = unit(o - O), b = unit(p - O); const double ang = std::atan2(norm(cross(a, b)), dot(a, b)), rho = R * ang; P3 t = (p - o) - n * dot(p - o, n); const double l = norm(t); q.push_back(l > 0 ? UV{rho * dot(t, x) / l, rho * dot(t, y) / l} : UV{0, 0}); }
  return q; }

// ---- the common checks of a pattern ----
static void sound(const std::string& w, const Flat& F, double tolStrain) {
  const Judge J = judge(F); ok(J.folded == 0, w + ": no triangle turned over (" + std::to_string(J.folded) + ")"); ok(crossings(F) == 0, w + ": the border does not cross itself");
  near(w + ": the largest stretch measured again", F.strain.maxStretch, J.maxS, tolStrain); near(w + ": the largest compression measured again", F.strain.maxCompress, J.maxC, tolStrain);
  near(w + ": Rhino's stretch (the cloth laid back over the face) measured again", F.strain.drapeStretch, J.drapeS, tolStrain / ((1 - J.maxC) * (1 - J.maxC - tolStrain)));  // (1 / (1 - x) carries the error of x so far)
  near(w + ": Rhino's compression measured again", F.strain.drapeCompress, J.drapeC, tolStrain);
  near(w + ": the area of the pattern", F.strain.area2, J.area2, 1e-9 * J.area2); ok(F.strain.area3 > 0 && std::fabs(F.strain.area3 - J.area3) <= 1e-4 * J.area3, w + ": the area of the face " + num(F.strain.area3) + " against its triangles measured again " + num(J.area3));
  ok(!F.border.empty() && F.tri.size() % 3 == 0 && F.q.size() == F.p.size(), w + ": a pattern"); }

// points there and back again: from the pattern (a random point of a random triangle) and from the corners of the face
static void roundTrip(const std::string& w, const Flat& F, int n) {
  double worst = 0, off = 0, worst2 = 0; for (int i = 0; i < n; ++i) { const size_t t = (size_t)(rng() % (F.tri.size() / 3)); double a = U(0, 1), b = U(0, 1); if (a + b > 1) { a = 1 - a; b = 1 - b; } const UV &x = F.q[(size_t)F.tri[3 * t]], &y = F.q[(size_t)F.tri[3 * t + 1]], &z = F.q[(size_t)F.tri[3 * t + 2]];
    const P3 q = F.world({x.u + a * (y.u - x.u) + b * (z.u - x.u), x.v + a * (y.v - x.v) + b * (z.v - x.v)}); try { const P3 p = squishBack(F, q); off = std::max(off, offSurface(F.s, p)); worst = std::max(worst, dist(squishPoint(F, p), q)); } catch (const FastError& e) { ok(false, w + ": a point of the pattern refused: " + e.what()); return; } }
  for (size_t i = 0; i < F.p.size(); i += std::max<size_t>(1, F.p.size() / (size_t)n)) { try { const UV h = F.s.nearest(F.p[i]); const P3 foot = F.s.eval(h.u, h.v); worst2 = std::max(worst2, dist(squishBack(F, squishPoint(F, foot)), foot)); } catch (const FastError& e) { ok(false, w + ": a corner refused: " + e.what()); return; } }
  ok(worst <= 1e-9 * F.size, w + ": pattern -> face -> pattern, off by " + num(worst)); ok(off <= 1e-9 * F.size, w + ": the points brought back lie on the surface, off by " + num(off)); ok(worst2 <= 1e-9 * F.size, w + ": face -> pattern -> face, off by " + num(worst2)); }

// a straight line of the pattern on the face and back: the curve on the face lies on the surface, and laid flat again it is the line
static void curveTrip(const std::string& w, const Flat& F, int n) {
  int done = 0; for (int i = 0; i < 4 * n && done < n; ++i) { auto pick = [&]() { const size_t t = (size_t)(rng() % (F.tri.size() / 3)); double p = U(0.05, 0.9), r = U(0.05, 0.9); if (p + r > 0.95) { p = 0.95 - p; r = 0.95 - r; } const UV &x = F.q[(size_t)F.tri[3 * t]], &y = F.q[(size_t)F.tri[3 * t + 1]], &z = F.q[(size_t)F.tri[3 * t + 2]]; return F.world({x.u + p * (y.u - x.u) + r * (z.u - x.u), x.v + p * (y.v - x.v) + r * (z.v - x.v)}); };
    // from a point of the pattern towards another, at most 0.3 of the size (on a pattern of few triangles too)
    const P3 a = pick(); P3 b = pick(); const double ab = dist(a, b); if (ab > 0.3 * F.size) b = a + (b - a) * (0.3 * F.size * U(0.2, 1) / ab); Path back; std::vector<P3> pts; bool got = false;  // (a line that leaves the pattern, as on a thin band, halved towards a, up to 6 times)
    for (int h = 0; h < 6 && !got && dist(a, b) >= 0.005 * F.size; ++h) { try { back = squishBackWire(F, linePath({a, b}), &pts); got = true; } catch (const FastError& e) { if (e.kind == "miss") { b = a + (b - a) * 0.5; continue; } ok(false, w + ": a line refused as " + e.kind + ": " + e.what()); return; } }
    if (!got) continue;
    ++done; double off = 0; for (const P3& p : pts) off = std::max(off, offSurface(F.s, p)); ok(off <= 1e-9 * F.size, w + ": the points of the curve on the face lie on the surface, off by " + num(off));
    double offc = 0; const Strand& s = back[0]; for (int k = 0; k <= 200; ++k) offc = std::max(offc, offSurface(F.s, s.c.eval(s.t0 + (s.t1 - s.t0) * k / 200))); ok(offc <= 2 * F.sag, w + ": the curve through them, off the surface by " + num(offc));
    std::vector<P3> flat; Path again; try { again = squishWire(F, back, &flat); } catch (const FastError& e) { ok(false, w + ": the curve on the face, laid flat again, refused: " + e.what()); continue; } double far = 0; const P3 d = b - a; for (const P3& p : flat) { const double t = std::min(1.0, std::max(0.0, dot(p - a, d) / dot(d, d))); far = std::max(far, dist(a + d * t, p)); }
    ok(far <= 4 * F.sag, w + ": laid flat again, off the line by " + num(far)); near(w + ": as long again", wireLength(again), dist(a, b), 1e-3 * dist(a, b) + 4 * F.sag); }
  ok(done > 0, w + ": some line lies in the pattern"); }

// ---- answers that are known ----
static void flatFaces() {
  for (int i = 0; i < 6; ++i) { if (!turn("flat", i)) continue; const Frame f = anyFrame(3); const double a = U(0.5, 4), b = U(0.5, 4); const std::string w = "flat " + std::to_string(i);
    Solid S; double area = a * b; if (i % 2 == 0) S = naturalSheet(surfOf(Surf::Plane, f, 0), 0, a, 0, b);
    else { const double h1 = U(0.1, 0.3) * a, h2 = U(0.1, 0.3) * b; const Path outer = outlinePath(f, {{0, 0}, {a, 0}, {a, b}, {0, b}}), hole1 = outlinePath(f, {{0.1 * a, 0.1 * b}, {0.1 * a + h1, 0.1 * b}, {0.1 * a + h1, 0.1 * b + h2}, {0.1 * a, 0.1 * b + h2}}), hole2 = outlinePath(f, {{0.6 * a, 0.5 * b}, {0.6 * a + 0.3 * a, 0.5 * b}, {0.6 * a + 0.3 * a, 0.9 * b}, {0.6 * a, 0.9 * b}});
      const auto l = planarSheets({outer, hole1, hole2}); ok(l.size() == 1, w + ": a plate with two holes"); if (l.size() != 1) continue; S = l[0]; area -= h1 * h2 + 0.3 * a * 0.4 * b; }
    for (int sq = 0; sq < 2; ++sq) { const std::string v = w + (sq ? " squish" : " smash"); Flat F; try { F = sq ? squishFace(S, 0) : smashFace(S, 0); } catch (const FastError& e) { ok(false, v + ": refused " + e.what()); continue; }
      sound(v, F, 1e-9); double worst = 0; for (size_t x = 0; x < F.p.size(); ++x) for (size_t y = x + 1; y < F.p.size(); ++y) worst = std::max(worst, std::fabs(std::hypot(F.q[x].u - F.q[y].u, F.q[x].v - F.q[y].v) - dist(F.p[x], F.p[y])));
      ok(worst <= 1e-9 * F.size, v + ": congruent, every two corners as far apart, off by " + num(worst)); near(v + ": the area", F.strain.area2, area, 1e-9 * area); ok(F.border.size() == (i % 2 ? 3u : 1u), v + ": its holes");
      // laid on the plane's own (u, v), turned so: the corners as the face's own coordinates, moved
      const Face& Fc = S.f[0]; const P3 X = Fc.s.f.x, Y = Fc.s.f.y * (Fc.flip ? -1.0 : 1.0); double off = 0; for (size_t x = 1; x < F.p.size(); ++x) off = std::max(off, std::hypot((F.q[x].u - F.q[0].u) - dot(F.p[x] - F.p[0], X), (F.q[x].v - F.q[0].v) - dot(F.p[x] - F.p[0], Y)));
      ok(off <= 1e-9 * F.size, v + ": lies as the face's own plane, off by " + num(off)); ok(F.strain.maxStretch <= 1e-9 && F.strain.maxCompress <= 1e-9 && F.marks.empty() == (F.strain.longest <= 0 && F.strain.shortest <= 0) , v + ": no stretch");
      roundTrip(v, F, 40); curveTrip(v, F, 3); } } }

// two points of the face (u, v) and how far apart they are in its pattern (the cut, if any, at u = 0)
static void cylinders() {
  for (int i = 0; i < 8; ++i) { if (!turn("cylinder", i)) continue; const Frame f = anyFrame(2); const double r = U(0.3, 3), h = U(0.2, 4); const bool band = i % 4 == 3; const double u0 = band ? 0 : U(0, 6), du = band ? TWO_PI : U(0.3, 4), v0 = U(-1, 1);
    const Surf s = surfOf(Surf::Cylinder, f, r); const Solid S = naturalSheet(s, u0, u0 + du, v0, v0 + h, i % 2 == 1); const std::string w = "cylinder " + std::to_string(i) + (band ? " (a band)" : "");
    for (int sq = 0; sq < 2; ++sq) { const std::string v = w + (sq ? " squish" : " smash"); Flat F; try { F = sq ? squishFace(S, 0) : smashFace(S, 0); } catch (const FastError& e) { ok(false, v + ": refused " + e.what()); continue; }
      sound(v, F, 2e-3); ok(F.cuts == (band ? 1 : 0), v + ": cut at the seam " + std::to_string(F.cuts)); near(v + ": the area", F.strain.area2, r * du * h, 1e-6 * r * du * h);
      ok(F.strain.maxStretch <= 1e-6 && F.strain.maxCompress <= 1e-6, v + ": hardly any stretch: " + num(F.strain.maxStretch) + ", " + num(F.strain.maxCompress));
      double worst = 0; for (int k = 0; k < 60; ++k) { const double a1 = u0 + du * U(0.001, 0.999), a2 = u0 + du * U(0.001, 0.999), b1 = v0 + h * U(0, 1), b2 = v0 + h * U(0, 1); try { worst = std::max(worst, std::fabs(dist(squishPoint(F, s.eval(a1, b1)), squishPoint(F, s.eval(a2, b2))) - std::hypot(r * (a1 - a2), b1 - b2))); } catch (const FastError& e) { ok(false, v + ": a point refused: " + e.what()); break; } }
      ok(worst <= 0.05 * F.sag, v + ": two points as far apart as unrolled, off by " + num(worst) + " (sag " + num(F.sag) + ")");
      roundTrip(v, F, 40); curveTrip(v, F, 3); }
    if (band) { FlatOptions o; o.splitSeams = false; refused(w + ": not to be cut at the seam", "config", [&] { squishFace(S, 0, o); }); } } }

static void cones() {
  for (int i = 0; i < 8; ++i) { if (!turn("cone", i)) continue; const Frame f = anyFrame(2); const double r = U(0.5, 2), al = U(0.15, 0.9), ta = std::tan(al), apex = -r / ta; const bool tip = i % 3 == 2; const double v0 = tip ? apex : U(apex * 0.7, 0), v1 = U(0.3, 2);
    const bool round = i % 4 == 1; const double u0 = round ? 0 : U(0, 6), du = round ? TWO_PI : U(0.3, std::min(3.0, PI / std::sin(al) * 0.9)); const Surf s = surfOf(Surf::Cone, f, r, al); const Solid S = naturalSheet(s, u0, u0 + du, v0, v1); const std::string w = "cone " + std::to_string(i) + (tip ? " (to its apex)" : "") + (du == TWO_PI ? " (round)" : "");
    auto slant = [&](double v) { return (r + v * ta) / std::sin(al); }; const double sLo = slant(v0), area = 0.5 * du * std::sin(al) * (slant(v1) * slant(v1) - sLo * sLo);
    for (int sq = 0; sq < 2; ++sq) { const std::string v = w + (sq ? " squish" : " smash"); Flat F; try { F = sq ? squishFace(S, 0) : smashFace(S, 0); } catch (const FastError& e) { ok(false, v + ": refused " + e.what()); continue; }
      sound(v, F, 2e-3); near(v + ": the area against the sector", F.strain.area2, area, 2e-3 * area);
      // the border, each corner unrolled by the formula (the angle followed along the loop), as a polygon: its area, and the area of the pattern
      double poly = 0; for (const auto& L0 : F.border) { std::vector<int> L = L0; for (size_t k = 0; k < L.size(); ++k) { const P3 l = f.local(F.p[(size_t)L[k]]); if (std::hypot(l.x, l.y) <= 1e-9 * F.size) { std::rotate(L.begin(), L.begin() + (long long)k, L.end()); break; } }  /* begun at the apex, if the loop has it */
        std::vector<std::array<double, 2>> z; double last = 0; bool first = true; for (int x : L) { const P3 l = f.local(F.p[(size_t)x]); const double h = std::hypot(l.x, l.y), sl = h / std::sin(al); double u = std::atan2(l.y, l.x);
          if (h <= 1e-9 * F.size) { z.push_back({0, 0}); first = true; continue; }  /* the apex: the pattern is cut there; each run from it back to it is a polygon of its own with the apex, its area the same however it is turned */ if (!first) u += TWO_PI * std::round((last - u) / TWO_PI); first = false; last = u; z.push_back({sl * std::cos(u * std::sin(al)), sl * std::sin(u * std::sin(al))}); }
        double a2 = 0; for (size_t k = 0; k < z.size(); ++k) { const auto &p0 = z[k], &p1 = z[(k + 1) % z.size()]; a2 += p0[0] * p1[1] - p0[1] * p1[0]; } poly += 0.5 * std::fabs(a2); }
      if (sq) near(v + ": the area against the border unrolled by the formula", F.strain.area2, poly, 1e-6 * poly);
      if (sq) ok(F.strain.maxStretch <= 1e-5 && F.strain.maxCompress <= 1e-5, v + ": hardly any stretch: " + num(F.strain.maxStretch) + ", " + num(F.strain.maxCompress));
      double worst = 0; int asked = 0; for (int k = 0; k < 200 && asked < 60; ++k) { const double a1 = u0 + du * U(0.001, 0.999), a2 = u0 + du * U(0.001, 0.999), b1 = v0 + (v1 - v0) * U(0.001, 1), b2 = v0 + (v1 - v0) * U(0.001, 1);
        const double s1 = slant(b1), s2 = slant(b2), ph = (a1 - a2) * std::sin(al); const double X1 = s1, Y1 = 0, X2 = s2 * std::cos(ph), Y2 = s2 * std::sin(ph); const double dx = X2 - X1, dy = Y2 - Y1, t = std::min(1.0, std::max(0.0, -(X1 * dx + Y1 * dy) / (dx * dx + dy * dy)));
        if (std::hypot(X1 + t * dx, Y1 + t * dy) < sLo * (1 + 1e-9) + 1e-12) continue;  // the straight way leaves the sector past its inner rim
        ++asked; try { worst = std::max(worst, std::fabs(dist(squishPoint(F, s.eval(a1, b1)), squishPoint(F, s.eval(a2, b2))) - std::hypot(dx, dy))); } catch (const FastError& e) { ok(false, v + ": a point refused: " + e.what()); break; } }
      ok(worst <= (sq ? 0.05 * F.sag : 0.02 * F.size), v + ": two points as far apart as unrolled, off by " + num(worst) + " of " + std::to_string(asked) + " pairs (sag " + num(F.sag) + ")");
      roundTrip(v, F, 40); curveTrip(v, F, 3); } } }

static void caps() {
  for (int i = 0; i < 6; ++i) { if (!turn("cap", i)) continue; const Frame f = anyFrame(2); const double R = U(0.5, 5), a = U(0.2, 1.2); const Surf s = surfOf(Surf::Sphere, f, R); const Solid S = naturalSheet(s, 0, TWO_PI, PI / 2 - a, PI / 2); const std::string w = "cap " + std::to_string(i) + " of " + num(a) + " rad";
    double E1, rim; capOptimum(R, a, E1, rim); Flat F, G; try { F = squishFace(S, 0); G = smashFace(S, 0); } catch (const FastError& e) { ok(false, w + ": refused " + e.what()); continue; }
    sound(w + " squish", F, 2e-3); sound(w + " smash", G, 2e-3); const int JG0 = 0; ok(F.cuts == 0, w + ": Squish does not cut a cap"); ok(G.cuts == 1, w + ": Smash cuts it at its seam");
    // against the best turned round the pole: the energy, the rim, the radius of a circle half way
    // (the triangles cannot do better than the best of all; with the default triangles a small cap comes out up to some per cent above it, from the
    //  triangles alone: ten times finer triangles are asked to come within 1 %)
    ok(F.strain.energy >= E1 * (1 - 1e-3) && F.strain.energy <= E1 * 1.05, w + ": the energy " + num(F.strain.energy) + " against the best turned round the pole " + num(E1));
    { FlatOptions o; o.sag = 1e-5 * F.size; const Flat H = squishFace(S, 0, o); ok(H.strain.energy >= E1 * (1 - 1e-3) && H.strain.energy <= E1 * 1.01, w + ": finer triangles: the energy " + num(H.strain.energy) + " against the best " + num(E1)); }
    size_t pole = 0; const P3 top = s.eval(0, PI / 2); for (size_t k = 0; k < F.p.size(); ++k) if (dist(F.p[k], top) < dist(F.p[pole], top)) pole = k; ok(dist(F.p[pole], top) <= 1e-9 * R, w + ": a corner at the pole");
    double lo = 1e300, hi = 0; for (int v : F.border[0]) { const double d = std::hypot(F.q[(size_t)v].u - F.q[pole].u, F.q[(size_t)v].v - F.q[pole].v); lo = std::min(lo, d); hi = std::max(hi, d); }
    ok(lo >= rim * (1 - 2e-3) && hi <= rim * (1 + 2e-3), w + ": the rim at " + num(lo) + " .. " + num(hi) + " from the pole, the best " + num(rim));
    const Judge JF = judge(F); (void)JG0;
    const std::vector<UV> e = equidistant(F); const Judge JE = judge(F, &e); ok(JF.energy <= JE.energy * (1 + 1e-6), w + ": Squish stretches less than the azimuthal equidistant map: " + num(JF.energy) + " against " + num(JE.energy));
    roundTrip(w + " squish", F, 40); roundTrip(w + " smash", G, 20); curveTrip(w + " squish", F, 3); } }

// the flat sheet of a pattern: one face on the plane of the pattern; its border goes through the corners of the triangles on it, so its area is
// that of the triangles give or take what a curve through two corners may bulge past their chord (at most a fifth of the chord either way:
// area 0.1 l^2 for each side l); `edges`: how many edges it has (-1: not told)
static void sheetOf(const std::string& w, const Flat& F, int edges) {
  Solid P; try { P = flatSheet(F); } catch (const FastError& e) { ok(false, w + ": no flat sheet: " + e.what()); return; }
  ok(P.f.size() == 1 && P.f[0].s.kind == Surf::Plane && std::fabs(dot(unit(P.f[0].s.f.z), F.at.z)) >= 1 - 1e-12 && std::fabs(dot(P.f[0].s.f.o - F.at.o, F.at.z)) <= 1e-9 * F.size, w + ": the sheet is one face on the plane of the pattern");
  double slack = 0; for (const auto& L : F.border) for (size_t k = 0; k < L.size(); ++k) { const UV &x = F.q[(size_t)L[k]], &y = F.q[(size_t)L[(k + 1) % L.size()]]; slack += 0.1 * ((x.u - y.u) * (x.u - y.u) + (x.v - y.v) * (x.v - y.v)); }
  near(w + ": the area of the sheet", measureSolid(P).area, F.strain.area2, slack + 1e-9 * F.strain.area2);
  if (edges >= 0) ok((int)P.e.size() == edges, w + ": the sheet has " + std::to_string(P.e.size()) + " edges, " + std::to_string(edges) + " expected"); }

// a ball cut by a circle lying on it: a patch with a round hole
static void holes() {
  for (int i = 0; i < 4; ++i) { if (!turn("hole", i)) continue; const Frame f = anyFrame(1); const double R = U(1, 3); const Surf s = surfOf(Surf::Sphere, f, R); const Solid A = naturalSheet(s, 0.2, 1.6, -0.6, 0.7); const std::string w = "hole " + std::to_string(i);
    const double uc = U(0.7, 1.1), vc = U(-0.1, 0.2), rr = R * U(0.1, 0.25); const P3 c = s.eval(uc, vc), n = s.normal(uc, vc); const double back = std::sqrt(R * R - rr * rr); Frame cf = frameZ(f.o + n * back, n); const Path circle = circlePath(cf, rr);
    std::vector<Solid> pieces; try { pieces = piecesOf(cutByCurves(A, {circle}, 1e-9 * R)); } catch (const FastError& e) { ok(false, w + ": the hole could not be cut: " + e.what()); continue; }
    const Solid* P = nullptr; for (const Solid& x : pieces) if (x.f.size() == 1 && x.f[0].rings.size() == 2) P = &x; ok(P != nullptr, w + ": a patch with a hole"); if (!P) continue; (void)c;
    for (int sq = 0; sq < 2; ++sq) { const std::string v = w + (sq ? " squish" : " smash"); Flat F; try { F = sq ? squishFace(*P, 0) : smashFace(*P, 0); } catch (const FastError& e) { ok(false, v + ": refused " + e.what()); continue; }
      sound(v, F, 2e-3); ok(F.border.size() == 2, v + ": the hole is there");
      // the hole as long round as it is on the face, give or take the stretch
      double L2 = 0; const auto& h = F.border[1]; for (size_t k = 0; k < h.size(); ++k) { const UV &x = F.q[(size_t)h[k]], &y = F.q[(size_t)h[(k + 1) % h.size()]]; L2 += std::hypot(x.u - y.u, x.v - y.v); }
      const double L3 = TWO_PI * rr; ok(L2 >= L3 * (1 - F.strain.maxCompress) * (1 - 1e-3) && L2 <= L3 * (1 + F.strain.maxStretch) * (1 + 1e-3), v + ": round the hole " + num(L2) + ", on the face " + num(L3));
      roundTrip(v, F, 40); curveTrip(v, F, 3); sheetOf(v, F, 5); }
    // the same on a cylinder: a curve lying on it cuts a hole that is laid out as long as it is
    { const Surf cy = surfOf(Surf::Cylinder, f, R); const Solid B = naturalSheet(cy, 0, 2, 0, 3); std::vector<P3> pts; for (int k = 0; k < 48; ++k) { const double t = TWO_PI * k / 48; pts.push_back(cy.eval(1 + 0.5 * std::cos(t), 1.5 + 0.7 * std::sin(t))); }
      const Path loop = interpPath(pts, true); std::vector<Solid> pc; try { pc = piecesOf(cutByCurves(B, {loop}, 1e-3 * R)); } catch (const FastError& e) { ok(false, w + ": cylinder: the hole could not be cut: " + e.what()); continue; }
      const Solid* P2 = nullptr; for (const Solid& x : pc) if (x.f.size() == 1 && x.f[0].rings.size() == 2) P2 = &x; ok(P2 != nullptr, w + ": a cylinder with a hole"); if (!P2) continue;
      const Flat F = squishFace(*P2, 0); sound(w + " cylinder", F, 2e-3); ok(F.strain.maxStretch <= 1e-5 && F.strain.maxCompress <= 1e-5, w + " cylinder: hardly any stretch");
      // the edge of the hole, on the face and in the pattern
      double L3 = 0, L2 = 0; for (const Ring& rg : P2->f[0].rings) { double l = 0; for (const Half& hh : rg.h) { const Edge& e = P2->e[(size_t)hh.e]; P3 last = e.c.eval(e.t0); for (int k = 1; k <= 400; ++k) { const P3 x = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 400); l += dist(x, last); last = x; } } if (rg.h.size() == 1 || l < 9) L3 = l; }
      const auto& h = F.border[1]; for (size_t k = 0; k < h.size(); ++k) { const UV &x = F.q[(size_t)h[k]], &y = F.q[(size_t)h[(k + 1) % h.size()]]; L2 += std::hypot(x.u - y.u, x.v - y.v); }
      near(w + " cylinder: round the hole in the pattern (chords) against the curve", L2, L3, 2e-3 * L3); roundTrip(w + " cylinder", F, 30); } } }

// what is not done is refused, and what is degenerate still goes
static void edges() {
  const Frame F0; const Solid ball = makeSphere(F0, 2), ring = makeTorus(F0, 3, 1), rod = makeCylinder(F0, 1, 2);
  refused("no such face", "input", [&] { squishFace(rod, 7); }); refused("a whole ball", "input", [&] { squishFace(ball, 0); }); refused("a whole ring", "input", [&] { smashFace(ring, 0); });
  { FlatOptions o; o.turn = 0; refused("a turn of nothing", "input", [&] { squishFace(rod, 0, o); }); o = {}; o.budget = 10; refused("too many triangles", "budget", [&] { squishFace(naturalSheet(surfOf(Surf::Sphere, F0, 2), 0, 1, 0, 1), 0, o); }); }
  int side = -1; for (size_t f = 0; f < rod.f.size(); ++f) if (rod.f[f].s.kind == Surf::Cylinder) side = (int)f;
  { const Flat F = squishFace(rod, side); ok(F.cuts == 1, "the side of a rod is cut at its seam"); near("the side of a rod, its area", F.strain.area2, TWO_PI * 2, 1e-6 * TWO_PI * 2);
    refused("off the plane of the pattern", "input", [&] { squishBack(F, F.at.at(0, 0, 0.1)); }); refused("beside the pattern", "miss", [&] { squishBack(F, F.at.at(100, 0, 0)); }); refused("not on the face", "miss", [&] { squishPoint(F, {0, 0, 9}); });
    refused("no curve", "input", [&] { squishBackWire(F, Path{}); }); }
  { const Solid lid = makeCylinder(F0, 1, 2); int top = -1; for (size_t f = 0; f < lid.f.size(); ++f) if (lid.f[f].s.kind == Surf::Plane) top = (int)f; const Flat F = smashFace(lid, top); near("a round lid, its area (chords of the circle)", F.strain.area2, PI, 2e-3 * PI); sound("a round lid", F, 1e-9); }
  // thin, small, large and far: the same pattern, to scale
  const Surf s = surfOf(Surf::Sphere, F0, 2); const Solid A = naturalSheet(s, 0.1, 1.2, -0.3, 0.6); const Flat F0f = squishFace(A, 0);
  for (double k : {1e-3, 1e4}) for (int far = 0; far < 2; ++far) { Frame m = frameZ(far ? P3{3e4 * k, -2e4 * k, 1e4 * k} : P3{}, {0.3, -0.4, 0.8}, {1, 0.2, 0}); const Solid B = moved(A, m, k); const std::string w = "scaled by " + num(k) + (far ? ", far away" : "");
    Flat G, F; try { G = squishFace(B, 0); F = squishFace(moved(A, frameZ({}, m.z, m.x), 1), 0); } catch (const FastError& e) { ok(false, w + ": refused " + e.what()); continue; } sound(w, G, 2e-3);
    near(w + ": the same stretch", G.strain.maxStretch, F.strain.maxStretch, 1e-3 * F.strain.maxStretch + 1e-6); near(w + ": the same energy", G.strain.energy, F.strain.energy, 2e-3 * F.strain.energy); near(w + ": the area to scale", G.strain.area2, F.strain.area2 * k * k, 2e-4 * F.strain.area2 * k * k); roundTrip(w, G, 20); }
  { const Solid T = naturalSheet(surfOf(Surf::Cylinder, F0, 2), 0, 2, 0, 0.002); const Flat G = squishFace(T, 0); sound("a thin strip", G, 2e-3); near("a thin strip, its area", G.strain.area2, 4 * 0.002, 1e-6 * 0.008); roundTrip("a thin strip", G, 20); }
  { const Solid T = naturalSheet(surfOf(Surf::Sphere, F0, 2), 0, 2, 1.2, 1.5707963); const Flat G = squishFace(T, 0); sound("a thin wedge to near the pole", G, 2e-3); roundTrip("a thin wedge to near the pole", G, 20); }
  // a long thin band of a ring (the Mac's patch 18 of seed 7): Squish must come to its least, below Smash
  { const Solid T = naturalSheet(surfOf(Surf::Torus, F0, 2.85333, 0.943113), 0, TWO_PI, -1.82862, -0.704951); const Flat G = squishFace(T, 0), H = smashFace(T, 0); FlatOptions o; o.rounds = 20000; o.settle = 1e-14; const Flat L = squishFace(T, 0, o);
    sound("a thin band of a ring", G, 2e-3); ok(G.settled, "a thin band of a ring: settled in " + std::to_string(G.rounds) + " rounds"); ok(judge(G).energy <= judge(H).energy, "a thin band of a ring: no more than Smash: " + num(judge(G).energy) + " against " + num(judge(H).energy));
    ok(G.strain.energy <= L.strain.energy * (1 + 1e-3), "a thin band of a ring: at its least: " + num(G.strain.energy) + " against " + num(L.strain.energy)); }
  // a ball with a hole round its north pole whose border crosses the seam three times (the Mac's seed 7, random 89, in a form of its own):
  // cut all along the seam, the strip between two of the crossings fell off; the seam is cut only as far as it has to be
  { const Solid ball1 = makeSphere(F0, 1); const Surf& sb = ball1.f[0].s; std::vector<P3> p; for (int i = 0; i < 600; ++i) { const double t = TWO_PI * i / 600; p.push_back(sb.eval(t + 1.2 * std::sin(t) + PI, 0.8 + 0.3 * std::sin(t))); }
    std::vector<Solid> pieces; try { pieces = piecesOf(cutByCurves(ball1, {interpPath(p, true)}, 1e-6)); } catch (const FastError& e) { ok(false, std::string("a ball with a crooked hole: not cut: ") + e.what()); }
    const Solid* P = nullptr; for (const Solid& x : pieces) if (x.f.size() == 1 && measureSolid(x).area > 2 * PI) P = &x; ok(P != nullptr, "a ball with a crooked hole: the larger piece");
    if (P) for (int sq = 0; sq < 2; ++sq) { const std::string v = std::string("a ball with a crooked hole ") + (sq ? "squish" : "smash"); try { const Flat G = sq ? squishFace(*P, 0) : smashFace(*P, 0); sound(v, G, 2e-3); ok(G.border.size() == 1, v + ": one border"); roundTrip(v, G, 20); } catch (const FastError& e) { ok(false, v + ": refused " + e.kind + " " + e.what()); } } }
  // a ball with a small hole: the face is as large as the ball, not as its border (random 67 of seed 7, N 240, once made 404,878 triangles and was refused as budget)
  { const Solid ball1 = makeSphere(F0, 1); const Surf& sb = ball1.f[0].s; std::vector<P3> p; for (int i = 0; i < 200; ++i) p.push_back(sb.eval(TWO_PI * i / 200, 1.3));
    std::vector<Solid> pieces; try { pieces = piecesOf(cutByCurves(ball1, {interpPath(p, true)}, 1e-6)); } catch (const FastError& e) { ok(false, std::string("a ball with a small hole: not cut: ") + e.what()); }
    const Solid* P = nullptr; for (const Solid& x : pieces) if (x.f.size() == 1 && measureSolid(x).area > 2 * PI) P = &x; ok(P != nullptr, "a ball with a small hole: the larger piece");
    if (P) for (int sq = 0; sq < 2; ++sq) { const std::string v = std::string("a ball with a small hole ") + (sq ? "squish" : "smash");
      try { const Flat G = sq ? squishFace(*P, 0) : smashFace(*P, 0); ok(G.size > 3, v + ": the size of the ball, " + num(G.size)); ok(G.tri.size() / 3 < 150000, v + ": not too many triangles, " + std::to_string(G.tri.size() / 3)); sound(v, G, 2e-3); }
      catch (const FastError& e) { ok(e.kind == "check", v + ": refused as " + e.kind + " " + e.what()); } } }
  // Natural takes the straighter lines: on a cylinder those of one u (along its axis)
  { const Flat G = smashFace(naturalSheet(surfOf(Surf::Cylinder, F0, 2), 0, 2, 0, 3), 0); ok(G.line == FlatLine::U, "Natural on a cylinder: the lines along the axis"); FlatOptions o; o.line = FlatLine::V; const Flat H = smashFace(naturalSheet(surfOf(Surf::Cylinder, F0, 2), 0, 2, 0, 3), 0, o); ok(H.line == FlatLine::V, "V as asked"); sound("a cylinder smashed along its circles", H, 2e-3); }
  // a flat sheet of the pattern
  sheetOf("the flat sheet of a patch of a ball", F0f, 4); sheetOf("the flat sheet of a cap of a ball", squishFace(naturalSheet(s, 0, TWO_PI, 0.7, PI / 2), 0), 1);
  sheetOf("the flat sheet of a band of a ball, cut at its seam", squishFace(naturalSheet(s, 0, TWO_PI, -0.4, 0.5), 0), 4); }

// handles of a face, counted on its own triangles: corners at one place made one, triangles with two corners at one place dropped, then
// genus = (2 - loops of the border - (corners - edges + triangles)) / 2
static int handles(const Solid& S, int f) {
  Solid T = S; T.f = {S.f[(size_t)f]}; const SolidMesh M = meshSolid(T, MeshOptions{}); const FaceMesh& m = M.f[0]; if (!m.ok || m.p.empty()) return -1;
  P3 lo = m.p[0], hi = m.p[0]; for (const P3& x : m.p) { lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)}; hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)}; } const double h = 1e-7 * std::max(dist(lo, hi), 1e-300);
  std::map<std::array<long long, 3>, int> at; std::vector<int> id(m.p.size()); for (size_t i = 0; i < m.p.size(); ++i) { const std::array<long long, 3> k{std::llround((m.p[i].x - lo.x) / h), std::llround((m.p[i].y - lo.y) / h), std::llround((m.p[i].z - lo.z) / h)}; const auto it = at.find(k); id[i] = it != at.end() ? it->second : (at[k] = (int)at.size()); }
  std::map<std::pair<int, int>, int> uses; long long F = 0; std::map<int, int> used; for (size_t t = 0; t + 2 < m.tri.size(); t += 3) { const int a = id[(size_t)m.tri[t]], b = id[(size_t)m.tri[t + 1]], c = id[(size_t)m.tri[t + 2]]; if (a == b || b == c || a == c) continue; ++F; for (int v : {a, b, c}) used[v] = 1; for (auto e : {std::make_pair(a, b), std::make_pair(b, c), std::make_pair(c, a)}) ++uses[{std::min(e.first, e.second), std::max(e.first, e.second)}]; }
  std::map<int, std::vector<int>> nb; for (const auto& e : uses) if (e.second == 1) { nb[e.first.first].push_back(e.first.second); nb[e.first.second].push_back(e.first.first); }
  long long loops = 0; std::map<int, int> seen; for (const auto& x : nb) { if (seen[x.first]) continue; ++loops; std::vector<int> st{x.first}; while (!st.empty()) { const int v = st.back(); st.pop_back(); if (seen[v]) continue; seen[v] = 1; for (int w : nb[v]) if (!seen[w]) st.push_back(w); } }
  const long long chi = (long long)used.size() - (long long)uses.size() + F; return (int)((2 - loops - chi) / 2); }

// ---- random faces ----
static Shape someone(int i) { const Shape a = any(i % 9, anyFrame(0.4), 0, rng() % 2 != 0); if (i % 3 == 0) return a; const Shape b = any((int)(rng() % 9), anyFrame(0.7), 0, rng() % 2 != 0); try { Shape r; r.s = fastBoolean(a.s, b.s, (Op)(rng() % 3)); r.name = a.name + " with " + b.name; return r; } catch (const FastError&) { return a; } }
static void randoms(int N, int& done, int& refusedN, std::map<std::string, int>& why) {
  // refused as "check" (laid out, but not well enough to be given) only for these reasons, and not often: Squish (ARAP has no bar against a
  // fold, docs/LIMITS.md) on at most a twelfth of the faces, Smash (its lines of the surface may not lie side by side) on at most a sixth
  int checkSq = 0, checkSm = 0;
  auto allowed = [](bool sq, const std::string& m) { for (const char* k : {"folds over itself", "runs into itself", "touches itself"}) if (m.find(k) != std::string::npos) return true; return !sq && m.find("go round a pole inside the face") != std::string::npos; };
  for (int i = 0; i < N; ++i) { if (!turn("random", i)) continue; const Shape S = someone(i); if (S.s.f.empty()) continue; const int f = (int)(rng() % S.s.f.size()); const std::string w = "random " + std::to_string(i) + " (" + S.name + ", face " + std::to_string(f) + ")";
    for (int sq = 0; sq < 2; ++sq) { const std::string v = w + (sq ? " squish" : " smash"); Flat F; try { F = sq ? squishFace(S.s, f) : smashFace(S.s, f); } catch (const FastError& e) { ++refusedN; ++why[std::string(sq ? "squish " : "smash ") + e.kind + ": " + e.what()]; if (e.kind == "check") { ++(sq ? checkSq : checkSm); ok(allowed(sq != 0, e.what()), v + ": refused as check for a reason not allowed: " + e.what()); }
          ok(e.kind == "input" || e.kind == "check", v + ": refused as " + e.kind + " " + e.what()); if (e.kind == "input") { std::map<int, int> use; for (const Ring& rg : S.s.f[(size_t)f].rings) for (const Half& hh : rg.h) ++use[hh.e]; bool closed = true; for (const auto& x : use) closed = closed && x.second == 2; const std::string why = e.what(); if (why.find("handle") != std::string::npos) { const int g = handles(S.s, f); ok(g > 0, v + ": refused as having a handle, and it has " + std::to_string(g)); } else ok(closed, v + ": refused as closed, and it is"); } continue; }
      ++done; sound(v, F, 2e-3); roundTrip(v, F, 20); curveTrip(v, F, 2);
      if (sq) { try { const Flat G = smashFace(S.s, f); ok(judge(F).energy <= judge(G).energy * (1 + 1e-6) + 1e-12, v + ": stretches no more than Smash: " + num(judge(F).energy) + " against " + num(judge(G).energy)); } catch (const FastError&) {} } } }
  ok(checkSq <= std::max(1, N / 12), "random faces: Squish refused " + std::to_string(checkSq) + " as check, at most " + std::to_string(std::max(1, N / 12))); ok(checkSm <= std::max(1, N / 6), "random faces: Smash refused " + std::to_string(checkSm) + " as check, at most " + std::to_string(std::max(1, N / 6))); }

// random patches of the round surfaces and free forms
static void patches(int N, int& done) {
  for (int i = 0; i < N; ++i) { if (!turn("patch", i)) continue; const Frame f = anyFrame(3); Solid S; std::string name; const int k = i % 5; double exact = -1, tube = 0;  // a piece of a ring: its area by the formula
    try { switch (k) {
        case 0: { const double R = U(0.5, 4), v0 = U(-1.4, 0.9), u0 = U(0, 6); S = naturalSheet(surfOf(Surf::Sphere, f, R), u0, u0 + U(0.3, 3), v0, std::min(PI / 2, v0 + U(0.2, 1.2))); name = "ball"; break; }
        case 1: { const double R = U(2, 5), q = U(0.3, 1.5), u0 = U(0, 6), v0 = U(-3, 3), du = U(0.3, 2.5), dv = U(0.3, 2.5); S = naturalSheet(surfOf(Surf::Torus, f, R, q), u0, u0 + du, v0, v0 + dv); name = "ring";
          exact = q * du * (R * dv + q * (std::sin(v0 + dv) - std::sin(v0))); tube = q; break; }
        case 2: { const double R = U(0.5, 4), v0 = U(-1.3, 0.5); S = naturalSheet(surfOf(Surf::Sphere, f, R), 0, TWO_PI, v0, v0 + U(0.2, 0.8)); name = "band of a ball"; break; }
        case 3: { const double R = U(2, 5), q = U(0.3, 1.5), v0 = U(-3, 3); S = naturalSheet(surfOf(Surf::Torus, f, R, q), 0, TWO_PI, v0, v0 + U(0.3, 1.5)); name = "band of a ring"; break; }
        default: { std::array<double, 16> h; for (double& x : h) x = U(0.5, 1.6); const Solid B = makeBumpy(f, U(0.8, 2), U(0.8, 2), h); for (size_t j = 0; j < B.f.size(); ++j) if (B.f[j].s.kind == Surf::BSpline) { S = B; S.f = {B.f[j]}; } name = "free form"; break; } } }
    catch (const FastError& e) { ok(false, "patch " + std::to_string(i) + ": could not be made: " + e.what()); continue; }
    const std::string w = "patch " + std::to_string(i) + " (" + name + ")"; Flat F, G;
    try { F = squishFace(S, 0); G = smashFace(S, 0); } catch (const FastError& e) { ok(false, w + ": refused " + e.kind + " " + e.what()); continue; }
    // the triangles have their corners on the face and are within the sag of it: what they lack of the area is at most 2 sag / (the least
    // radius of curvature, here the tube) of it (a chord of an arc of radius r that stands off it by e: 1 - cos = e / r, two ways)
    if (exact > 0) near(w + ": the area of the face against the formula of a ring", F.strain.area3, exact, 4 * F.sag / tube * exact);
    ++done; sound(w + " squish", F, 2e-3); sound(w + " smash", G, 2e-3); const Judge JF = judge(F), JG = judge(G); ok(JF.energy <= JG.energy * (1 + 1e-6) + 1e-12, w + ": Squish stretches no more than Smash: " + num(JF.energy) + " against " + num(JG.energy));
    // stopped near the least: settled (not at the cap of rounds), and solved again with 50 times the rounds and a far finer stop, no lower by 1e-3
    { ok(F.settled, w + ": Squish settled (took " + std::to_string(F.rounds) + " rounds)"); FlatOptions o; o.rounds = 20000; o.settle = 1e-14; const Flat H = squishFace(S, 0, o);
      ok(F.strain.energy <= H.strain.energy * (1 + 1e-3), w + ": Squish at its least: " + num(F.strain.energy) + " against " + num(H.strain.energy) + " solved for longer"); }
    if (k == 0) { const std::vector<UV> e = equidistant(F); const Judge JE = judge(F, &e); ok(JF.energy <= JE.energy * (1 + 1e-6), w + ": no more than the azimuthal equidistant map: " + num(JF.energy) + " against " + num(JE.energy)); }
    roundTrip(w + " squish", F, 30); roundTrip(w + " smash", G, 15); curveTrip(w + " squish", F, 2); } }


// ---- the stretch measured on a grid of the surface: (n + 1)^2 points of (u, v) taken onto the pattern (squishPoint), each cell two triangles
// one way and two the other, each triangle by its chords on the face and in the pattern; the mean by area of (s1 - 1)^2 + (s2 - 1)^2. The
// triangles of the pattern play no part but through squishPoint, so a pattern on triangles too coarse for the face shows here (the Mac's
// measure, M5, by which Rhino's patterns were measured too)
static double gridEnergy(const Flat& F, const Surf& s, double u0, double u1, double v0, double v1, int n = 40) {
  std::vector<P3> P((size_t)((n + 1) * (n + 1))), Q(P.size());
  for (int i = 0; i <= n; ++i) for (int j = 0; j <= n; ++j) { const P3 x = s.eval(u0 + (u1 - u0) * i / n, v0 + (v1 - v0) * j / n); P[(size_t)(i * (n + 1) + j)] = x; Q[(size_t)(i * (n + 1) + j)] = F.at.local(squishPoint(F, x)); }
  double tot = 0, area = 0;
  auto tri = [&](int a, int b, int c) { const P3 e1 = P[(size_t)b] - P[(size_t)a], e2 = P[(size_t)c] - P[(size_t)a]; const double l1 = norm(e1), x2 = dot(e2, e1) / l1, y2 = norm(cross(e1, e2)) / l1, A = 0.5 * l1 * y2; if (!(A > 0)) return;
    const double q1x = Q[(size_t)b].x - Q[(size_t)a].x, q1y = Q[(size_t)b].y - Q[(size_t)a].y, q2x = Q[(size_t)c].x - Q[(size_t)a].x, q2y = Q[(size_t)c].y - Q[(size_t)a].y;
    const double j11 = q1x / l1, j21 = q1y / l1, j12 = (q2x - j11 * x2) / y2, j22 = (q2y - j21 * x2) / y2;  // (l1, 0) -> q1, (x2, y2) -> q2
    // singular values of the 2 x 2 map: s1 + s2 and s1 - s2 from its conformal and anticonformal parts
    const double sp = std::hypot(j11 + j22, j21 - j12), sm = std::hypot(j11 - j22, j21 + j12), s1 = 0.5 * (sp + sm), s2 = 0.5 * std::fabs(sp - sm);
    tot += A * ((s1 - 1) * (s1 - 1) + (s2 - 1) * (s2 - 1)); area += A; };
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) { const int a = i * (n + 1) + j, b = a + n + 1, c = b + 1, d = a + 1; tri(a, b, c); tri(a, c, d); tri(a, b, d); tri(b, c, d); }
  return tot / area; }
static Surf bilinear(const P3& a, const P3& b, const P3& c, const P3& d) {  // S(0,0) = a, S(1,0) = b, S(1,1) = c, S(0,1) = d
  Surf s; s.kind = Surf::BSpline; s.ku.deg = 1; s.ku.t = {0, 0, 1, 1}; s.kv = s.ku; s.cp = {a, d, b, c}; return s; }
// a Squish at the given sides and at half of them (both bounds: by the size and by the curvature): the stretch on the grid comes to the same (the triangles are fine enough for the face)
static void converges(const std::string& w, const Solid& S, const Surf& s, double u0, double u1, double v0, double v1, bool squish, double part, double* at = nullptr) {
  try { const Flat F = squish ? squishFace(S, 0) : smashFace(S, 0); FlatOptions o; o.side = 0.5 * fb::fflat::kSide * F.size; o.bend = 0.5 * fb::fflat::kBend; const Flat G = squish ? squishFace(S, 0, o) : smashFace(S, 0, o);
    const double a = gridEnergy(F, s, u0, u1, v0, v1), b = gridEnergy(G, s, u0, u1, v0, v1); if (at) *at = a;
    ok(G.tri.size() > F.tri.size(), w + ": half the sides make more triangles");
    ok(std::fabs(a - b) <= part * std::max(a, b) + 1e-8, w + ": the stretch on the grid " + num(a) + " with the triangles, " + num(b) + " with half their sides (" + std::to_string(F.tri.size() / 3) + ", " + std::to_string(G.tri.size() / 3) + ")"); }
  catch (const FastError& e) { ok(false, w + ": refused " + e.kind + " " + e.what()); } }

// the faces Rhino 8.38 laid out (M3): the stretch on the grid no more than that of Rhino's pattern, measured the same way on the Mac (M5).
// Not to come near Rhino's shape: what makes the least of this cannot be above any other pattern, Rhino's too
static void rhinoFaces() {
  const double D = PI / 180; const Frame F0; const Surf sp = surfOf(Surf::Sphere, F0, 10), to = surfOf(Surf::Torus, F0, 20, 5);
  const Surf fs = bilinear({0, 0, 0}, {10, 0, 4}, {10, 10, 0}, {0, 10, 4});
  struct Case { const char* name; Surf s; double u0, u1, v0, v1, rhino; };
  const Case cs[] = {{"A", sp, -30 * D, 30 * D, -30 * D, 30 * D, 8.77e-4}, {"B", sp, -60 * D, 60 * D, 0, 60 * D, 1.94e-3}, {"C", to, -30 * D, 30 * D, -60 * D, 60 * D, 1.41e-3}, {"D", to, -30 * D, 30 * D, 120 * D, 240 * D, 2.14e-3}, {"F", fs, 0, 1, 0, 1, 2.39e-4}};
  for (const Case& c : cs) { const std::string w = std::string("Rhino's face ") + c.name; const Solid S = naturalSheet(c.s, c.u0, c.u1, c.v0, c.v1);
    double e = 1e300; converges(w + " squish", S, c.s, c.u0, c.u1, c.v0, c.v1, true, 0.03, &e);
    ok(e <= c.rhino, w + ": the stretch on the grid " + num(e) + ", Rhino's pattern " + num(c.rhino)); }
  // F, a twisted square with straight borders: its pattern bends them (Rhino's: the middles of two opposite borders 10.0587 apart, the corners 10.5886)
  { const Solid S = naturalSheet(fs, 0, 1, 0, 1); const Flat F = squishFace(S, 0); const double side = dist(squishPoint(F, fs.eval(0, 0)), squishPoint(F, fs.eval(1, 0))), mid = dist(squishPoint(F, fs.eval(0, 0.5)), squishPoint(F, fs.eval(1, 0.5)));
    ok(mid < side - 0.2, "Rhino's face F: the straight borders bend in the pattern: " + num(mid) + " between their middles, " + num(side) + " between the corners");
    converges("Rhino's face F smash", S, fs, 0, 1, 0, 1, false, 0.05); } }

// faces curved two ways with straight borders (fb_mesh may lay long triangles along them): twisted squares and free forms of degree 3
static void ruled(int N, int& done) {
  const int n = std::max(2, N / 6); int refusedR = 0;
  // a square of side L, its corners moved up and down by up to 0.4 L and to the sides by up to 0.15 L (a free form: its inner control points by up to 0.25 L)
  for (int i = 0; i < n; ++i) { if (!turn("ruled", i)) continue; const double L = U(1, 20); const Frame fr = anyFrame(L); auto pt = [&](double x, double y) { return fr.at((x + U(-0.15, 0.15)) * L, (y + U(-0.15, 0.15)) * L, U(-0.4, 0.4) * L); };
    const P3 a = pt(0, 0), b = pt(1, 0), c = pt(1, 1), d = pt(0, 1); Surf s; std::string name;
    if (i % 2 == 0) { s = bilinear(a, b, c, d); name = "twisted square"; }
    else { s.kind = Surf::BSpline; s.ku.deg = 3; s.ku.t = {0, 0, 0, 0, 1, 1, 1, 1}; s.kv = s.ku; s.cp.resize(16); P3 nrm = unit(cross(c - a, d - b)); if (!(norm(nrm) > 0.5)) nrm = {0, 0, 1};
      for (int x = 0; x < 4; ++x) for (int y = 0; y < 4; ++y) { const double p = x / 3.0, q = y / 3.0; P3 v = a * ((1 - p) * (1 - q)) + b * (p * (1 - q)) + c * (p * q) + d * ((1 - p) * q);
          if (x > 0 && x < 3 && y > 0 && y < 3) v = v + nrm * (U(-0.25, 0.25) * L); s.cp[(size_t)(x * 4 + y)] = v; }
      name = "free form with straight borders"; }
    const std::string w = "ruled " + std::to_string(i) + " (" + name + ")"; const Solid S = naturalSheet(s, 0, 1, 0, 1); Flat F, G;
    try { F = squishFace(S, 0); G = smashFace(S, 0); } catch (const FastError& e) { ++refusedR; ok(e.kind == "check" && (std::string(e.what()).find("folds over itself") != std::string::npos || std::string(e.what()).find("runs into itself") != std::string::npos), w + ": refused " + e.kind + " " + e.what()); continue; }
    ++done; sound(w + " squish", F, 2e-3); sound(w + " smash", G, 2e-3); ok(F.settled, w + ": Squish settled"); ok(judge(F).energy <= judge(G).energy * (1 + 1e-6) + 1e-12, w + ": Squish stretches no more than Smash");
    converges(w + " squish", S, s, 0, 1, 0, 1, true, 0.03); converges(w + " smash", S, s, 0, 1, 0, 1, false, 0.05); roundTrip(w + " squish", F, 20); curveTrip(w + " squish", F, 2); }
  ok(refusedR <= std::max(1, n / 12), "straight borders: refused " + std::to_string(refusedR) + " of " + std::to_string(n) + ", at most " + std::to_string(std::max(1, n / 12))); }

int main() {
  if (const char* s = std::getenv("FBF_SEED")) g_seed = (unsigned)std::atoi(s); const char* n = std::getenv("FBF_N"); const int N = n ? std::atoi(n) : 24; const auto t0 = std::chrono::steady_clock::now();
  if (!g_only) { flatFaces(); cylinders(); cones(); caps(); holes(); edges(); rhinoFaces(); } else { flatFaces(); cylinders(); cones(); caps(); holes(); }
  int done = 0, refusedN = 0, pd = 0, rd = 0; std::map<std::string, int> why; randoms(N, done, refusedN, why); patches(N, pd); ruled(N, rd);
  std::printf("random faces: %d laid out, %d refused; random patches: %d; straight borders: %d\n", done, refusedN, pd, rd); for (const auto& x : why) std::printf("  refused %d: %s\n", x.second, x.first.c_str());
  std::printf("tests_fast_flat: %d checks, %d failed (seed %u, N %d, %.1f s)\n", g_n, g_bad, g_seed, N, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); return g_bad != 0; }
