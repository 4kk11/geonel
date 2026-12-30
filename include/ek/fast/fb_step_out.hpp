// fast/fb_step_out.hpp — solids of the fast B-rep as a STEP file (AP214).
//
//   std::string writeStepFast(S, options, &report)        one solid (every shell of it that is outside: a solid of the file)
//   std::string writeStepFast({S...}, options, &report)
//
// Surfaces stay what they are: planes, cylinders, cones, spheres, tori, rational B-splines. Lines, circles and ellipses
// too; a B-spline curve is cut to the part the edge uses; a chain of points becomes the line or the circle it is, else one
// cubic B-spline through points of both surfaces, within `fit` of the size as measured (fb_fit.hpp).
//
// Every face has a surface entity of its own, and its parameters start where the face is NOT: Rhino 8 reads a face that
// crosses the start of the turn of a torus or of a closed free-form surface as the whole surface, and fails with faces of
// a sphere close to a pole (found with the exact writer, docs/DECISIONS.md 2026-12-09, 12-11, 12-21). So the turn is started in the
// widest part that no edge enters and that is not inside the face; a sphere is turned as a whole. A face whose ring
// runs along a seam (the same edge both ways) keeps the start it has: its seam is there.
// Where rings go all the way round and leave no such part, the start is put where only they cross it: Rhino 8 loses the pieces of a
// cylinder whose start runs through a hole in its side (2026-12-23).
//
// Edges and faces far below the tolerance of the reader are left out first (sliver): Rhino 8, which works at 1e-6 m, reads a
// cylinder face 1e-8 m wide as a whole patch, or its edges as open.
//
// A shell that goes round no material (its volume is negative) is a void of the smallest solid whose box holds it.
#pragma once
#include "fb_par.hpp"
#include "fb.hpp"
#include "fb_fit.hpp"
#include "fb_tidy.hpp"
#include "fb_volume.hpp"
#include <array>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <map>
#include <numeric>
#include <set>

namespace fb {

struct WriteOptions { std::string name = "solid"; double fit = 1e-9; bool turn = true; double sliver = 1e-7; bool millimetres = true, toFace = true; double stated = 1e-6, aside = 1e-5; int halves = 1; bool tube = true; };  // fit: of the size; an edge that does not come out within it is tried 10, 100, 1000 times looser. sliver, in metres (at most 2e-5 of the size): edges shorter, faces narrower than this are left out (dropSlivers); 0: none. millimetres: the file is in them whatever the unit of the solid (Rhino 8 joins the faces of a file in metres more loosely). toFace: B-spline surfaces are cut to (or carried on past) their faces. stated, in metres (at most a 1000th of the size): the uncertainty the file states (Rhino 8 closes most with 0.001 mm: tighter, it opens at the gaps of the parts themselves; looser, it takes thin faces for nothing: a 10th of it where a pair of edges with the same ends is thinner than that); 0: what was measured, WriteReport::uncertainty. aside, of the size: how far the edges may be off a B-spline surface that toFace changes. halves: edges that close on themselves or share both ends with another are written in two (2: circles of plain holes too). tube: a face of a torus across the start of the turn of its tube as a rational B-spline
struct WriteReport { size_t solids = 0, voids = 0, faces = 0, edges = 0, splines = 0; double fitError = 0, uncertainty = 0; int turned = 0, tidied = 0; size_t sheets = 0, wires = 0; int kept = 0; };  // sheets, wires: open faces and curves (fb_step_open.hpp). kept: solids written with their slivers, as without them they were another solid

namespace fout {

// the part [a, b] of a B-spline curve, its ends clamped (homogeneous points; knots put in by Boehm's rule)
struct Net { Knots k; std::vector<std::array<double, 4>> c; };  // one direction
inline void putKnot(Net& n, double u) { const int p = n.k.deg; const int s = (int)(std::upper_bound(n.k.t.begin(), n.k.t.end(), u) - n.k.t.begin()) - 1; std::vector<std::array<double, 4>> q; q.reserve(n.c.size() + 1);
  for (int i = 0; i <= (int)n.c.size(); ++i) { if (i <= s - p) q.push_back(n.c[(size_t)i]); else if (i > s) q.push_back(n.c[(size_t)i - 1]); else { const double lo = n.k.t[(size_t)i], hi = n.k.t[(size_t)(i + p)], a = hi > lo ? (u - lo) / (hi - lo) : 0; if (i < 1 || (i == (int)n.c.size() && a > 0)) throw FastError("input", "STEP out: a knot outside the B-spline"); if (!(a > 0)) { q.push_back(n.c[(size_t)i - 1]); continue; } std::array<double, 4> x; for (int j = 0; j < 4; ++j) x[(size_t)j] = n.c[(size_t)i - 1][(size_t)j] * (1 - a) + n.c[(size_t)i][(size_t)j] * a; q.push_back(x); } }
  n.k.t.insert(n.k.t.begin() + s + 1, u); n.c = std::move(q); }
inline Net part(Net n, double a, double b) { const int p = n.k.deg; if (p < 1 || (int)n.c.size() != n.k.count() || (int)n.c.size() <= p) throw FastError("input", "STEP out: a B-spline whose numbers do not fit"); const double w = n.k.hi() - n.k.lo(); for (double t : n.k.t) { if (std::fabs(t - a) < 1e-12 * w) a = t; if (std::fabs(t - b) < 1e-12 * w) b = t; }
  for (double u : {a, b}) { int m = (int)std::count(n.k.t.begin(), n.k.t.end(), u); while (m < p && u > n.k.t.front() && u < n.k.t.back()) { putKnot(n, u); ++m; } }
  Net r; r.k.deg = p; std::vector<double> in; for (double t : n.k.t) if (t > a && t < b) in.push_back(t);
  // the first control point of the part: the one that the curve goes through at a
  const int ia = (int)(std::upper_bound(n.k.t.begin(), n.k.t.end(), a) - n.k.t.begin()) - 1 - p; const int cnt = (int)in.size() + p + 1; r.k.t.assign((size_t)p + 1, a); r.k.t.insert(r.k.t.end(), in.begin(), in.end()); r.k.t.insert(r.k.t.end(), (size_t)p + 1, b);
  if (ia < 0 || !(b > a) || ia + cnt > (int)n.c.size()) throw FastError("input", "STEP out: a B-spline whose knots do not hold the part that is used"); r.c.assign(n.c.begin() + ia, n.c.begin() + ia + cnt); return r; }

// what the edges of a face leave of a turn: the middle of the widest part that is not inside the face, or none
struct Step { double u, v, du, dv; };
inline bool freeStart(const std::vector<Step>& q, double T, bool wrapV, double TV, bool flip, double& at, double& width, bool any = false) {  // any: the inside of the face will do
  std::vector<std::pair<double, double>> cov, mg; for (const Step& s : q) { double lo = std::fmod(std::min(s.u, s.u + s.du), T); if (lo < 0) lo += T; cov.push_back({lo, lo + std::fabs(s.du)}); } if (cov.empty()) return false; std::sort(cov.begin(), cov.end());
  for (int k = 0; k < 2; ++k) for (const auto& c : cov) { const double a = c.first + k * T, b = c.second + k * T; if (!mg.empty() && a <= mg.back().second + 1e-9 * T) mg.back().second = std::max(mg.back().second, b); else mg.push_back({a, b}); }
  const Step* tr = nullptr; for (const Step& s : q) if (std::fabs(s.dv) > 0 && (!tr || std::fabs(s.dv) * std::hypot(tr->du, tr->dv) > std::fabs(tr->dv) * std::hypot(s.du, s.dv))) tr = &s; if (!tr) return false; const double v0 = tr->v + 0.5 * tr->dv; bool found = false; width = 2e-4 * T;
  for (size_t i = 0; i + 1 < mg.size(); ++i) { const double a = mg[i].second, w = mg[i + 1].first - a; if (!(a < T * (1 + 1e-9)) || !(w > width)) continue; const double s = a + 0.5 * w; double first = 1e300, dir = 0;
    for (const Step& g : q) { if (!(std::fabs(g.dv) > 0)) continue; double d = v0 - g.v; if (wrapV) d -= TV * std::round(d / TV); const double t = d / g.dv; if (!(t >= 0 && t < 1)) continue; double x = std::fmod(g.u + t * g.du - s, T); if (x < 0) x += T; if (x < first) { first = x; dir = g.dv; } }
    if (!any && first < 1e300 && (flip ? -dir : dir) > 0) continue;  // (the first edge met from the gap has the face on the side of the gap)
    width = w; at = std::fmod(s, T); found = true; }
  return found; }

// a B-spline surface as rows of homogeneous points along u (or v), and back
typedef std::vector<std::vector<std::array<double, 4>>> Rows;
inline Rows rowsOf(const Surf& s, bool u) { const int nu = s.ku.count(), nv = s.kv.count(), n = u ? nu : nv, m = u ? nv : nu; Rows r((size_t)m); for (auto& x : r) x.reserve((size_t)n + 4); for (int j = 0; j < m; ++j) for (int i = 0; i < n; ++i) { const size_t id = (size_t)(u ? i * nv + j : j * nv + i); const double q = s.w.empty() ? 1 : s.w[id]; r[(size_t)j].push_back({s.cp[id].x * q, s.cp[id].y * q, s.cp[id].z * q, q}); } return r; }
inline void setRows(Surf& s, bool u, const Rows& rows, const Knots& nk) { const int m = (int)rows.size(), nn = (int)rows[0].size(); std::vector<P3> cp((size_t)nn * m); std::vector<double> w(cp.size()); for (int j = 0; j < m; ++j) for (int i = 0; i < nn; ++i) { const auto& h = rows[(size_t)j][(size_t)i]; const size_t id = (size_t)(u ? i * m + j : j * nn + i); cp[id] = {h[0] / h[3], h[1] / h[3], h[2] / h[3]}; w[id] = h[3]; } s.cp = std::move(cp); s.w = std::move(w); (u ? s.ku : s.kv) = nk; }
// all rows of a B-spline surface at once, as one curve whose points are m homogeneous points each: c[(i m + j) 4 ..] is point i of row j. putKnot, part and Writer::carryOn for all the rows, number for number
struct Band { Knots k; size_t m = 0; std::vector<double> c; size_t wide() const { return 4 * m; } size_t count() const { return c.size() / (4 * m); } };
inline Band bandOf(const Surf& s, bool u) { const size_t nv = (size_t)s.kv.count(), n = u ? (size_t)s.ku.count() : nv; Band b; b.k = u ? s.ku : s.kv; b.m = u ? nv : (size_t)s.ku.count(); b.c.resize(4 * n * b.m); double* o = b.c.data(); for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < b.m; ++j, o += 4) { const size_t id = u ? i * nv + j : j * nv + i; const double q = s.w.empty() ? 1 : s.w[id]; const P3& p = s.cp[id]; o[0] = p.x * q; o[1] = p.y * q; o[2] = p.z * q; o[3] = q; } return b; }
inline void setBand(Surf& s, bool u, const Band& b) { const size_t n = b.count(), m = b.m; s.cp.resize(n * m); s.w.resize(n * m); const double* h = b.c.data(); for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < m; ++j, h += 4) { const size_t id = u ? i * m + j : j * n + i; s.cp[id] = {h[0] / h[3], h[1] / h[3], h[2] / h[3]}; s.w[id] = h[3]; } (u ? s.ku : s.kv) = b.k; }
inline void putKnot(Band& b, double u) { const int p = b.k.deg, n = (int)b.count(); const size_t w = b.wide(); const std::vector<double>& t = b.k.t; const int s = (int)(std::upper_bound(t.begin(), t.end(), u) - t.begin()) - 1; std::vector<double> q((size_t)(n + 1) * w);
  for (int i = 0; i <= n; ++i) { double* o = &q[(size_t)i * w]; const double* c = b.c.data(); if (i <= s - p) { std::copy(c + (size_t)i * w, c + (size_t)(i + 1) * w, o); continue; } double a = 0; if (i <= s) { const double lo = t[(size_t)i], hi = t[(size_t)(i + p)]; a = hi > lo ? (u - lo) / (hi - lo) : 0; if (i < 1 || (i == n && a > 0)) throw FastError("input", "STEP out: a knot outside the B-spline"); }
    const double* x = c + (size_t)(i - 1) * w; if (!(a > 0)) { std::copy(x, x + w, o); continue; } const double* y = x + w; for (size_t j = 0; j < w; ++j) o[j] = x[j] * (1 - a) + y[j] * a; }
  b.k.t.insert(b.k.t.begin() + s + 1, u); b.c = std::move(q); }
inline Band part(Band n, double a, double b) { const int p = n.k.deg; if (p < 1 || (int)n.count() != n.k.count() || (int)n.count() <= p) throw FastError("input", "STEP out: a B-spline whose numbers do not fit"); const double w = n.k.hi() - n.k.lo(); for (double t : n.k.t) { if (std::fabs(t - a) < 1e-12 * w) a = t; if (std::fabs(t - b) < 1e-12 * w) b = t; }
  for (double u : {a, b}) { int m = (int)std::count(n.k.t.begin(), n.k.t.end(), u); while (m < p && u > n.k.t.front() && u < n.k.t.back()) { putKnot(n, u); ++m; } }
  std::vector<double> t((size_t)p + 1, a); for (double x : n.k.t) if (x > a && x < b) t.push_back(x); t.insert(t.end(), (size_t)p + 1, b);
  const int ia = (int)(std::upper_bound(n.k.t.begin(), n.k.t.end(), a) - n.k.t.begin()) - 1 - p, cnt = (int)t.size() - p - 1; if (ia < 0 || !(b > a) || ia + cnt > (int)n.count()) throw FastError("input", "STEP out: a B-spline whose knots do not hold the part that is used");
  const size_t W = n.wide(); n.c.erase(n.c.begin() + (long long)((size_t)(ia + cnt) * W), n.c.end()); n.c.erase(n.c.begin(), n.c.begin() + (long long)((size_t)ia * W)); n.k.t = std::move(t); return n; }

struct Writer {
  const WriteOptions& O; WriteReport& R; std::string out; int next = 1; int lu = 0, ctx3 = 0; double worst = 0, mm = 1; Writer(const WriteOptions& o, WriteReport& r) : O(o), R(r) {}
  // an entity, put together from its parts at the end of the text itself: letters, numbers of other entities (Id), numbers
  struct Id { int i; };
  static void count(std::string& t, int i) { char b[12]; char* e = b + 12; char* o = e; unsigned n = i < 0 ? 0u - (unsigned)i : (unsigned)i; do { *--o = (char)('0' + n % 10); n /= 10; } while (n); if (i < 0) *--o = '-'; t.append(o, (size_t)(e - o)); }
  static void put1(std::string& t, const char* a) { t += a; }
  static void put1(std::string& t, const std::string& a) { t += a; }
  static void put1(std::string& t, char a) { t += a; }
  static void put1(std::string& t, Id a) { t += '#'; count(t, a.i); }
  static void put1(std::string& t, double a) { char b[48]; t.append(b, digits(a, b)); }
  template <class... A> int add(const A&... a) { out += '#'; count(out, next); out += '='; (put1(out, a), ...); out += ";\n"; return next++; }
  static void listed(std::string& t, int i) { if (!t.empty()) t += ','; put1(t, Id{i}); }
  // a number to 17 digits as "%.17g" has it, and with a point in it always. Most of what a file is made of are these: between 1e-9 and 1e16 the digits are told by whole numbers (the 53 bits of v times a power of five fit into 128, and nothing is
  // lost before the last digit is rounded), the same ones to the last; whatever else goes to printf
  static std::string num(double v) { char b[48]; return std::string(b, digits(v, b)); }
  static size_t digits(double v, char* b) { if (!std::isfinite(v)) throw FastError("input", "STEP out: a number that is not finite"); if (const size_t n = quick(v, b)) return n; return printed(v, b); }
  static size_t printed(double v, char* b) { std::snprintf(b, 40, "%.17g", v); std::string s = b; if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); if (e == std::string::npos) s += '.'; else s.insert(e, "."); } for (char& c : s) if (c == 'e') c = 'E'; std::copy(s.begin(), s.end(), b); return s.size(); }
  static const unsigned long long* fives() { static const std::array<unsigned long long, 28> t = [] { std::array<unsigned long long, 28> a; a[0] = 1; for (size_t i = 1; i < 28; ++i) a[i] = a[i - 1] * 5; return a; }(); return t.data(); }
  static size_t quick(double v, char* b) { char* o = b; if (std::signbit(v)) { *o++ = '-'; v = -v; } if (v == 0) { *o++ = '0'; *o++ = '.'; return (size_t)(o - b); }
#ifdef __SIZEOF_INT128__
    __extension__ typedef unsigned __int128 Wide; if (!(v >= 1e-4 && v < 1e16)) return 0; unsigned long long m; std::memcpy(&m, &v, 8); const int e2 = (int)(m >> 52) - 1075; m = (m & 0xfffffffffffffull) | 0x10000000000000ull;  // v = m 2^e2
    static const double ten[17] = {1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16}; int x = 0; if (v >= 1) { while (v >= ten[x + 1]) ++x; } else { x = v >= 1e-1 ? -1 : v >= 1e-2 ? -2 : v >= 1e-3 ? -3 : -4; }  // (below 1 the powers of ten are no doubles: put right by the digits themselves)
    unsigned long long q = 0; for (int again = 0; again < 3; ++again) { const int k = 16 - x; const unsigned long long five = fives()[k]; Wide n = (Wide)m * five; const int down = -(e2 + k); if (down <= 0) { if (down < -8) return 0; n <<= -down; } else if (down >= 127) return 0; else { const Wide half = (Wide)1 << (down - 1), rest = n & ((half << 1) - 1); n >>= down; if (rest > half || (rest == half && (n & 1))) ++n; }
      if (n >= (Wide)100000000000000000ull) { ++x; continue; } if (n < (Wide)10000000000000000ull) { --x; continue; } q = (unsigned long long)n; break; } if (!q || x < -4 || x > 15) return 0;
    char d[17]; for (int i = 16; i >= 0; --i) { d[i] = (char)('0' + q % 10); q /= 10; } int last = 16; while (last > 0 && d[last] == '0') --last;
    if (x < 0) { *o++ = '0'; *o++ = '.'; for (int i = -1; i > x; --i) *o++ = '0'; for (int i = 0; i <= last; ++i) *o++ = d[i]; return (size_t)(o - b); }
    for (int i = 0; i <= x; ++i) *o++ = d[i]; *o++ = '.'; for (int i = x + 1; i <= last; ++i) *o++ = d[i]; return (size_t)(o - b);
#else
    return 0;
#endif
  }
  static std::string ref(int i) { return "#" + std::to_string(i); }
  static std::string clean(const std::string& n) { std::string s; for (char c : n) if (std::isalnum((unsigned char)c) || c == '_' || c == '-' || c == '.' || c == ' ') s += c; return s.empty() ? "solid" : s; }
  int pt(const P3& p) { char b[200]; size_t n = 0; auto put = [&](const char* t) { while (*t) b[n++] = *t++; }; put("=CARTESIAN_POINT('',("); n += digits(p.x * mm, b + n); b[n++] = ','; n += digits(p.y * mm, b + n); b[n++] = ','; n += digits(p.z * mm, b + n); put("));\n"); out += '#'; count(out, next); out.append(b, n); return next++; }
  int dr(const P3& p) { const P3 d = unit(p); return add("DIRECTION('',(", d.x, ',', d.y, ',', d.z, "))"); }
  int place(const Frame& f) { const int a = pt(f.o), b = dr(f.z), c = dr(f.x); return add("AXIS2_PLACEMENT_3D('',", Id{a}, ',', Id{b}, ',', Id{c}, ')'); }
  int length(double m, const std::string& name) { static const struct { const char* p; double f; } pre[] = {{"$", 1}, {".MILLI.", 1e-3}, {".CENTI.", 1e-2}, {".DECI.", 1e-1}, {".MICRO.", 1e-6}, {".NANO.", 1e-9}, {".KILO.", 1e3}}; if (!(m > 0)) m = 1e-3;
    for (const auto& k : pre) if (std::fabs(m - k.f) <= 1e-12 * k.f) return add(std::string("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(") + k.p + ",.METRE.))");
    std::string n = clean(name); for (char& c : n) c = (char)std::toupper((unsigned char)c); const int mm = add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))"), w = add("LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(" + num(m * 1000) + ")," + ref(mm) + ")"), d = add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)");
    return add("(CONVERSION_BASED_UNIT('" + n + "'," + ref(w) + ")LENGTH_UNIT()NAMED_UNIT(" + ref(d) + "))"); }
  static void knots(const Knots& k, std::string& mu, std::string& kn) { mu = "("; kn = "("; for (size_t i = 0; i < k.t.size();) { size_t j = i; while (j < k.t.size() && k.t[j] == k.t[i]) ++j; if (i) { mu += ','; kn += ','; } count(mu, (int)(j - i)); put1(kn, k.t[i]); i = j; } mu += ')'; kn += ')'; }

  int spline(const Knots& k, const std::vector<P3>& cp, const std::vector<double>& w) { std::string c, ws, mu, kn; bool rat = false; for (double x : w) rat = rat || std::fabs(x - w[0]) > 1e-15 * std::fabs(w[0]); for (size_t i = 0; i < cp.size(); ++i) { listed(c, pt(cp[i])); if (rat) { if (i) ws += ','; put1(ws, w[i] / w[0]); } } knots(k, mu, kn); const std::string d = std::to_string(k.deg); ++R.splines;
    const char *const t = "),.UNSPECIFIED.,.F.,.F.", *const n = ",.UNSPECIFIED.";
    return rat ? add("(BOUNDED_CURVE() B_SPLINE_CURVE(", d, ",(", c, t, ") B_SPLINE_CURVE_WITH_KNOTS(", mu, ',', kn, n, ") CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((", ws, ")) REPRESENTATION_ITEM(''))") : add("B_SPLINE_CURVE_WITH_KNOTS('',", d, ",(", c, t, ',', mu, ',', kn, n, ')'); }

  // curveOfSurfaces (fb_fit.hpp) up to where it has found a line or a circle, the same steps one by one: fitted() takes no spline
  // from it, and the spline it would fit after that was the most of the time of writing a solid with chains
  static bool lineOrCircle(const Surf& a, const Surf& b, const Curve& g, double t0, double t1, const P3& from, const P3& to, double move, double eps, Curve& out, double& s0, double& s1) {
    const double least = 0.1; UV ha, hb; bool have = false; const double dt = t1 - t0; auto at = [&](double t, P3& p, P3& d) { P3 gd; const P3 q = t <= t0 ? from : t >= t1 ? to : g.eval(t, &gd); if (t <= t0 || t >= t1) g.eval(t, &gd); if (!have) { ha = a.nearest(q); hb = b.nearest(q); have = true; } p = Curve::onBoth(a, b, q, &ha, &hb); if (!(dist(p, q) <= move)) return false;
      if (dist(a.eval(ha.u, ha.v), p) > 1e-2 * move + eps || dist(b.eval(hb.u, hb.v), p) > 1e-2 * move + eps) return false; const P3 n = cross(a.normal(ha.u, ha.v), b.normal(hb.u, hb.v)); if (!(norm(n) > least)) return false; d = unit(n); const double c = dot(d, unit(gd)); if (std::fabs(c) < 0.7) return false; if (c < 0) d = d * -1; return true; };
    std::vector<P3> p, d; const int N = 12; for (int i = 0; i <= N; ++i) { P3 x, y; if (!at(t0 + dt * i / N, x, y)) return false; p.push_back(x); d.push_back(y); }
    for (int i = 0; i < N; ++i) if (!(dot(p[(size_t)i + 1] - p[(size_t)i], d[(size_t)i]) > 0)) return false;
    if (dist(p.back(), p[0]) > 0.5 * dist(p[6], p[0])) { bool line = true; const P3 u = unit(p.back() - p[0]); for (const P3& q : p) if (norm(cross(q - p[0], u)) > 0.1 * eps) line = false; if (line) { out = Curve(); out.f.o = p[0]; out.f.x = u; out.f.y = unit(cross(u, std::fabs(u.x) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0})); out.f.z = cross(out.f.x, out.f.y); s0 = 0; s1 = dist(p.back(), p[0]); return s1 > 0; } }
    { const P3 A = p[4] - p[0], B = p[8] - p[0], n = cross(A, B); const double nn = dot(n, n); if (nn > 1e-12 * dot(A, A) * dot(B, B)) { const P3 c = p[0] + (cross(n, A) * dot(B, B) + cross(B, n) * dot(A, A)) * (1 / (2 * nn)); const double r = dist(c, p[0]); P3 z = unit(n); bool round = r > 0 && r < 1e6 * norm(A); for (const P3& q : p) if (std::fabs(dist(q, c) - r) > 0.1 * eps || std::fabs(dot(q - c, z)) > 0.1 * eps) round = false;
        if (round) { out = Curve(); out.kind = Curve::Circle; out.r = out.r2 = r; out.f.o = c; out.f.z = z; out.f.x = unit(p[0] - c); if (dot(cross(z, out.f.x), d[0]) < 0) out.f.z = z * -1; out.f.y = cross(out.f.z, out.f.x); double t = 0; for (int i = 1; i <= N; ++i) { const P3 l = out.f.local(p[(size_t)i]); double u = std::atan2(l.y, l.x); while (u <= t) u += TWO_PI; t = u; } s0 = 0; s1 = t; return t <= TWO_PI * (1 + 1e-9); } } }
    return false; }
  // a chain as a line, a circle or a spline: c, from t0 to t1; off: how far it may be from the chain, error: how far the spline was
  struct Fit { bool ok = false; Curve c; double t0 = 0, t1 = 0, off = 0, error = 0; };
  Fit fitted(const Edge& e, double size) const { Fit F; Curve& c = F.c; double &t0 = F.t0, &t1 = F.t1; t0 = e.t0; t1 = e.t1; const Curve& g = e.c; const P3 a = g.eval(e.t0), b = g.eval(e.t1);
    // along the curve of the two surfaces where they cross, along the chords where they touch
    auto at = [&](double t, P3& p, P3& d) { P3 ch; p = g.eval(t, &ch); const double h = 0.05; const double u0 = std::max(e.t0, t - h), u1 = std::min(e.t1, t + h); const int i = std::min(std::max((int)std::floor(t), 0), (int)g.pts.size() - 2); UV ha, hb; const bool hint = g.qa.size() == g.pts.size() && g.qb.size() == g.pts.size(); if (hint) { ha = g.qa[(size_t)i]; hb = g.qb[(size_t)i]; }
      ha = g.sa.nearest(p, hint ? &ha : nullptr); hb = g.sb.nearest(p, hint ? &hb : nullptr); const P3 n = cross(g.sa.normal(ha.u, ha.v), g.sb.normal(hb.u, hb.v)); if (norm(n) > 1e-3) { d = unit(n);
        // (which way: by the chord, where the two places beside t lie on it too and the curve goes along it. Each lies straight across from its place on the chord, no farther than 0.3 of it: what goes from the one to the other can not point the other way)
        const double w = dot(d, ch); if (u0 >= i && u1 <= i + 1 && std::fabs(w) > 0.98 * norm(ch)) { if (w < 0) d = d * -1; return std::isfinite(p.x + p.y + p.z); } }
      const P3 far = g.eval(u1) - g.eval(u0); if (!(norm(n) > 1e-3)) d = unit(far); if (dot(d, far) < 0) d = d * -1; return norm(d) > 0.5 && std::isfinite(p.x + p.y + p.z); };
    std::vector<double> br; const int lo = (int)std::floor(e.t0), hi = (int)std::ceil(e.t1), st = std::max(1, (hi - lo) / 6); br.push_back(e.t0); for (int i = lo + st; i < hi; i += st) if (i > e.t0 + 1e-3 && i < e.t1 - 1e-3) br.push_back(i); br.push_back(e.t1); if (br.size() == 2) br.insert(br.begin() + 1, 0.5 * (e.t0 + e.t1));
    for (double k = 1; k < 2000; k *= 10) { const double eps = std::max(O.fit * size * k, 1e-14 * norm(a)); if (k == 1 && lineOrCircle(g.sa, g.sb, g, e.t0, e.t1, a, b, 1e-6 * size, eps, c, t0, t1)) { F.off = 0.1 * eps; F.ok = true; return F; }
      double off = 0; if (fitCurve(at, br, eps, c, &off, 3000, true) && off <= eps) { t0 = c.k.lo(); t1 = c.k.hi(); F.off = F.error = off; F.ok = true; return F; } }
    throw FastError("config", "STEP out: an edge that no smooth curve follows"); }
  // the chains of a solid, fitted ahead by several threads (fb_par.hpp). One that throws is tried again in edge(), and throws there
  std::vector<Fit> fits;
  void fitAhead(const Solid& S, double size) { fits.assign(S.e.size(), {}); std::vector<std::pair<double, size_t>> w; std::vector<char> used(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) used[(size_t)h.e] = 1;
    for (size_t i = 0; i < S.e.size(); ++i) if (used[i] && S.e[i].c.kind == Curve::Chain) w.push_back({S.e[i].t0 - S.e[i].t1, i}); if (w.size() < 2 || par::threads() < 2) return; std::sort(w.begin(), w.end());  // (the long ones first)
    par::each(w.size(), [&](size_t j) { try { fits[w[j].second] = fitted(S.e[w[j].second], size); } catch (...) {} }); }

  // the spline edges that go more than half way round the tube of a torus: written in two (Rhino 8 loses its way on them)
  std::vector<char> half;
  void roundTube(const Solid& S, const Face& F) { for (const Ring& r : F.rings) for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; if ((e.c.kind != Curve::BSpline && e.c.kind != Curve::Chain) || e.v0 == e.v1) continue; double run = 0, a0 = 0; for (int i = 0; i <= 32; ++i) { const P3 d = F.s.f.local(e.c.eval(e.t0 + (e.t1 - e.t0) * i / 32)); const double a = std::atan2(d.z, std::hypot(d.x, d.y) - F.s.r); if (i) run += (a - a0) - TWO_PI * std::round((a - a0) / TWO_PI); a0 = a; } if (std::fabs(run) > 0.5 * TWO_PI) half[(size_t)h.e] = 1; } }

  // the edges that close on themselves, or run between the same two points as another edge: in two as well. Rhino 8 tells edges by their
  // ends and a point between; a cap and a tube that share one closed edge came apart, and its volume of a face with two such edges failed
  void twins(const Solid& S) { std::map<std::pair<int, int>, std::vector<int>> g; std::vector<char> plain(S.e.size(), 1); for (size_t i = 0; i < S.e.size(); ++i) g[{std::min(S.e[i].v0, S.e[i].v1), std::max(S.e[i].v0, S.e[i].v1)}].push_back((int)i);
    auto round = [&](int e) { return S.e[(size_t)e].c.kind == Curve::Line || S.e[(size_t)e].c.kind == Curve::Circle; };
    for (const Face& f : S.f) { bool p = f.s.kind == Surf::Plane || f.s.kind == Surf::Cylinder || f.s.kind == Surf::Cone; if (f.s.kind != Surf::Plane) for (const Ring& r : f.rings) for (const Half& h : r.h) p = p && round(h.e); if (!p) for (const Ring& r : f.rings) for (const Half& h : r.h) plain[(size_t)h.e] = 0; }
    for (const auto& q : g) { if (q.second.size() < 2 && q.first.first != q.first.second) continue; bool all = O.halves < 2;  // (the circle of a hole stays one, and two half circles two)
      for (int e : q.second) all = all && plain[(size_t)e] && round(e); if (!all) for (int e : q.second) if (S.e[(size_t)e].c.kind != Curve::Line) half[(size_t)e] = 1;
      for (size_t i = 1; i < q.second.size(); ++i) for (size_t j = 0; j < i; ++j) { const Edge &A = S.e[(size_t)q.second[i]], &B = S.e[(size_t)q.second[j]]; std::vector<P3> b; for (int k = 0; k <= 32; ++k) b.push_back(B.c.eval(B.t0 + (B.t1 - B.t0) * k / 32)); double far = 0;
        for (int k = 2; k < 16; k += 2) { const P3 p = A.c.eval(A.t0 + (A.t1 - A.t0) * k / 16); double d = 1e300; for (size_t n = 0; n + 1 < b.size(); ++n) { const P3 x = b[n + 1] - b[n]; const double t = dot(p - b[n], x) / std::max(dot(x, x), 1e-300); d = std::min(d, dist(p, b[n] + x * std::max(0.0, std::min(1.0, t)))); } far = std::max(far, d); } thin = std::min(thin, far); } } }
  double thin = 1e300;  // the width of the narrowest pair of edges with the same ends

  std::vector<int> edge(const Solid& S, int ei, double size, std::vector<int>& vs) { const Edge& e = S.e[(size_t)ei]; Curve fit; double t0 = e.t0, t1 = e.t1; { const auto b = begin.find(ei); if (b != begin.end()) { t0 = b->second; t1 = t0 + TWO_PI; } } const Curve* c = &e.c; if (c->kind == Curve::Chain) { Fit F = fits[(size_t)ei].ok ? std::move(fits[(size_t)ei]) : fitted(e, size); fits[(size_t)ei].ok = false; worst = std::max(worst, F.off); R.fitError = std::max(R.fitError, F.error); fit = std::move(F.c); t0 = F.t0; t1 = F.t1; c = &fit; } int id; worst = std::max(worst, e.tol);
    auto vertex = [&](int v) { int& r = vs[(size_t)v]; if (r < 0) { r = add("VERTEX_POINT('',", Id{pt(put.count(v) ? put[v] : S.v[(size_t)v].p)}, ')'); worst = std::max(worst, S.v[(size_t)v].tol); } return r; };
    if (c->kind == Curve::Line) { const int p = pt(c->f.o), d = dr(c->f.x), v = add("VECTOR('',", Id{d}, ",1.)"); id = add("LINE('',", Id{p}, ',', Id{v}, ')'); }
    else if (c->kind == Curve::Circle) { Frame f = c->f; const P3 x = f.x * std::cos(t0) + f.y * std::sin(t0); f.y = f.y * std::cos(t0) - f.x * std::sin(t0); f.x = x; id = add("CIRCLE('',", Id{place(f)}, ',', c->r * mm, ')'); }
    else if (c->kind == Curve::Ellipse) { Frame f = c->f; double a = c->r, b = c->r2; if (b > a) { std::swap(a, b); const P3 x = f.y; f.y = f.x * -1; f.x = x; } id = add("ELLIPSE('',", Id{place(f)}, ',', a * mm, ',', b * mm, ')'); }
    else { Net n; n.k = c->k; for (size_t i = 0; i < c->cp.size(); ++i) { const double w = c->w.empty() ? 1 : c->w[i]; n.c.push_back({c->cp[i].x * w, c->cp[i].y * w, c->cp[i].z * w, w}); } 
      if (half[(size_t)ei]) { const double tm = 0.5 * (t0 + t1); auto one = [&](const Net& q) { std::vector<P3> cp; std::vector<double> w; for (const auto& h : q.c) { if (!(std::fabs(h[3]) > 0)) throw FastError("input", "STEP out: a weight of nothing"); cp.push_back({h[0] / h[3], h[1] / h[3], h[2] / h[3]}); w.push_back(h[3]); } return spline(q.k, cp, w); };
        const int i0 = one(part(n, t0, tm)), i1 = one(part(n, tm, t1)), a = vertex(e.v0), m = add("VERTEX_POINT('',", Id{pt(c->eval(tm))}, ')'), b = vertex(e.v1); R.edges += 2; const int x = add("EDGE_CURVE('',", Id{a}, ',', Id{m}, ',', Id{i0}, ",.T.)"), y = add("EDGE_CURVE('',", Id{m}, ',', Id{b}, ',', Id{i1}, ",.T.)"); return {x, y}; }
      n = part(std::move(n), t0, t1); std::vector<P3> cp; std::vector<double> w; for (const auto& h : n.c) { if (!(std::fabs(h[3]) > 0)) throw FastError("input", "STEP out: a weight of nothing"); cp.push_back({h[0] / h[3], h[1] / h[3], h[2] / h[3]}); w.push_back(h[3]); } id = spline(n.k, cp, w); }
    const int a = vertex(e.v0), b = vertex(e.v1); if (half[(size_t)ei]) { const int m = add("VERTEX_POINT('',", Id{pt(c->eval(0.5 * (t0 + t1)))}, ')'); R.edges += 2; const int x = add("EDGE_CURVE('',", Id{a}, ',', Id{m}, ',', Id{id}, ",.T.)"), y = add("EDGE_CURVE('',", Id{m}, ',', Id{b}, ',', Id{id}, ",.T.)"); return {x, y}; }
    ++R.edges; return {add("EDGE_CURVE('',", Id{a}, ',', Id{b}, ',', Id{id}, ",.T.)")}; }

  // the points along the edge as its half runs
  static std::vector<P3> along(const Solid& S, const Half& h) { const Edge& e = S.e[(size_t)h.e]; std::vector<P3> q; const Curve& c = e.c; const int n = c.kind == Curve::Line ? 6 : c.kind == Curve::Chain ? std::max(8, std::min(200, (int)std::ceil(e.t1 - e.t0))) : c.kind == Curve::BSpline ? std::max(16, std::min(200, 4 * c.k.count())) : std::max(6, (int)std::ceil((e.t1 - e.t0) * 8)); q.reserve((size_t)n); for (int i = 0; i < n; ++i) { const double x = (double)i / n; q.push_back(c.eval(e.t0 + (e.t1 - e.t0) * (h.rev ? 1 - x : x))); } return q; }

  static void turnTo(Frame& f, double a) { const P3 x = f.x * std::cos(a) + f.y * std::sin(a); f.y = f.y * std::cos(a) - f.x * std::sin(a); f.x = x; }

  // a B-spline surface that is said to be closed, but whose two sides lie a few tolerances apart (a band laid once round an edge that was measured from both
  // ends): who reads the file sees two sides, takes it for open, and the rings that go round it hold nothing. Both sides go half the way, with the row beside
  // each, so that the way across stays. What a reader calls closed anyway (1e-8 of the surface) is left as it is, to the last bit, and so is what lies far apart
  static void shut(Surf& s, double tol) { if (s.kind != Surf::BSpline || !(s.closedU || s.closedV)) return; Box b; for (const P3& p : s.cp) b.add(p); const int nu = s.ku.count(), nv = s.kv.count();
    for (int d = 0; d < 2; ++d) { if (!(d ? s.closedV : s.closedU)) continue; const int n = d ? nv : nu, m = d ? nu : nv; if (n < 5) continue; auto at = [&](int k, int j) { return d ? (size_t)j * (size_t)nv + (size_t)k : (size_t)k * (size_t)nv + (size_t)j; };
      double far = 0; bool even = true; for (int j = 0; j < m; ++j) { far = std::max(far, dist(s.cp[at(0, j)], s.cp[at(n - 1, j)])); if (!s.w.empty()) even = even && std::fabs(s.w[at(0, j)] - s.w[at(n - 1, j)]) <= 1e-12 * std::fabs(s.w[at(0, j)]); } if (!even || !(far > 0.5e-8 * b.size()) || !(far <= 10 * tol)) continue;
      for (int j = 0; j < m; ++j) { const P3 h = (s.cp[at(n - 1, j)] - s.cp[at(0, j)]) * 0.5; s.cp[at(0, j)] = s.cp[at(0, j)] + h; s.cp[at(1, j)] = s.cp[at(1, j)] + h; s.cp[at(n - 2, j)] = s.cp[at(n - 2, j)] - h; s.cp[at(n - 1, j)] = s.cp[at(0, j)]; } } }

  // the surface of a face, started where the face is not
  struct Turns { int n = 0; bool meet = false; };  // turned how often; meet: meetStart is to be asked
  Surf aimed(const Solid& S, const Face& F, Turns& T) const { Surf s = F.s; shut(s, S.tol); if (s.kind != Surf::Cone && (!O.turn || s.kind == Surf::Plane || (s.kind == Surf::BSpline && !s.closedU && !s.closedV))) return s; std::vector<std::vector<P3>> loops; std::vector<int> es; double tv = 0; bool seam = false; for (const Ring& r : F.rings) { std::vector<P3> l; for (const Half& h : r.h) { es.push_back(h.e); const auto q = along(S, h); l.insert(l.end(), q.begin(), q.end()); } if (!l.empty()) loops.push_back(std::move(l)); } std::sort(es.begin(), es.end()); for (size_t i = 1; i < es.size(); ++i) seam = seam || es[i] == es[i - 1];
    if (s.kind == Surf::Cone) {  // the radius of the file at the wide end of the face: more than 0; the half angle too
      double best = 0; for (const auto& l : loops) for (const P3& p : l) { const double v = s.f.local(p).z, q = s.r + v * std::tan(s.r2); if (std::fabs(q) > std::fabs(best)) { best = q; tv = v; } } s.f.o = s.f.o + s.f.z * tv; s.r = best; if (s.r < 0) { s.r = -s.r; s.r2 = -s.r2; s.f.x = s.f.x * -1; s.f.y = s.f.y * -1; } if (s.r2 < 0) { s.r2 = -s.r2; s.f.z = s.f.z * -1; s.f.y = s.f.y * -1; } }
    if (!O.turn || seam || loops.empty() || s.kind == Surf::Plane || (s.kind == Surf::BSpline && !s.closedU && !s.closedV)) return s;
    if (s.kind == Surf::Sphere) { aim(s, loops, T); return s; }
    const bool flip = F.flip != (dot(cross(s.f.x, s.f.y), s.f.z) < 0); std::vector<Step> q, holes; const double TU = s.periodU(), TV = s.periodV();
    for (const auto& l : loops) { std::vector<UV> w; UV h; bool have = false; for (const P3& p : l) { h = s.nearest(p, have ? &h : nullptr); have = true; w.push_back(h); } const size_t q0 = q.size(); double run = 0;
      for (size_t i = 0; i < w.size(); ++i) { const UV a = w[i], b = w[(i + 1) % w.size()]; Step x{a.u, a.v, b.u - a.u, b.v - a.v}; if (s.periodicU()) x.du -= TU * std::round(x.du / TU); if (s.periodicV()) x.dv -= TV * std::round(x.dv / TV); q.push_back(x); run += x.du; } if (std::fabs(run) < 0.5 * TU) holes.insert(holes.end(), q.begin() + (long long)q0, q.end()); }
    double at = 0, wd = 0; if (s.kind != Surf::BSpline) { if (freeStart(q, TWO_PI, s.kind == Surf::Torus, TWO_PI, flip, at, wd)) { turnTo(s.f, at); ++T.n; } else if (holes.size() < q.size() && !holes.empty() && !inFree(holes, TWO_PI) && freeStart(holes, TWO_PI, s.kind == Surf::Torus, TWO_PI, flip, at, wd, true)) { turnTo(s.f, at); ++T.n; T.meet = true; } return s; }
    const double ulo = s.ku.lo(), vlo = s.kv.lo(); for (Step& x : q) { x.u -= ulo; x.v -= vlo; }
    if (s.closedU && !inFree(q, TU) && freeStart(q, TU, s.closedV, TV, flip, at, wd)) { startAt(s, true, ulo + at); ++T.n; }
    if (s.closedV) { for (Step& x : q) { std::swap(x.u, x.v); std::swap(x.du, x.dv); } if (!inFree(q, TV) && freeStart(q, TV, s.closedU, TU, !flip, at, wd)) { startAt(s, false, vlo + at); ++T.n; } }
    return s; }
  // full circles round a surface whose start was turned begin there too: Rhino 8 runs the seam through where they begin
  std::map<int, double> begin; std::map<int, P3> put;
  void meetStart(const Solid& S, const Face& F, const Surf& s) { for (const Ring& r : F.rings) { if (r.h.size() != 1) continue; const int e = r.h[0].e; const Edge& E = S.e[(size_t)e]; if (E.c.kind != Curve::Circle || E.v0 != E.v1 || uses[(size_t)E.v0] != 2 || begin.count(e)) continue; const P3 d = E.c.f.local(s.f.o + s.f.x * (E.c.r + s.r)); begin[e] = std::atan2(d.y, d.x); put[E.v0] = E.c.eval(begin[e]); } }
  std::set<std::pair<const Solid*, int>> sewn;  // faces written with a seam of their own making: sewn()
  std::vector<int> uses;  // of a vertex: ends of edges, single points
  std::vector<Surf> aims;

  // no edge comes across the start as it is (a free-form surface then stays as the file has it)
  static bool inFree(const std::vector<Step>& q, double T) { for (const Step& s : q) { double a = std::fmod(std::min(s.u, s.u + s.du), T); if (a < 0) a += T; if (a + std::fabs(s.du) > T * (1 + 1e-9)) return false; } return true; }

  static void startAt(Surf& s, bool u, double at) { const Knots k = u ? s.ku : s.kv; const double T = k.hi() - k.lo(); for (double t : k.t) if (std::fabs(t - at) < 0.05 * T && t > k.lo() && t < k.hi()) { at = t; break; }
    Knots nk; Rows rows; for (const auto& c : rowsOf(s, u)) { Net a; a.k = k; a.c = c;
      const Net A = part(a, at, k.hi()); Net B = part(a, k.lo(), at); const double f = A.c.back()[3] / B.c.front()[3]; std::vector<std::array<double, 4>> r = A.c; for (size_t i = 1; i < B.c.size(); ++i) { auto h = B.c[i]; for (double& x : h) x *= f; r.push_back(h); }
      if (rows.empty()) { nk.deg = k.deg; nk.t.assign(A.k.t.begin(), A.k.t.end() - 1); for (size_t i = (size_t)k.deg + 1; i < B.k.t.size(); ++i) nk.t.push_back(B.k.t[i] + T); } rows.push_back(std::move(r)); }
    setRows(s, u, rows, nk); }

  // the last (or first) span carried on to `to`: the same polynomial, by its blossom
  static bool carryOn(Net& n, bool end, double to) { const int p = n.k.deg, m = (int)n.c.size(); std::vector<double> t = n.k.t; if (end) for (double& x : t) { if (x == n.k.t.back()) x = to; } else for (double& x : t) if (x == n.k.t.front()) x = to;
    int k = end ? m - 1 : p; while (end && !(n.k.t[(size_t)k + 1] > n.k.t[(size_t)k])) --k; while (!end && !(n.k.t[(size_t)k + 1] > n.k.t[(size_t)k])) ++k;
    auto c = n.c; for (int i = 0; i < m; ++i) { bool touched = false; for (int r = 1; r <= p; ++r) touched = touched || t[(size_t)(i + r)] != n.k.t[(size_t)(i + r)]; if (!touched) continue; if (i < k - p || i > k) return false;
      std::vector<std::array<double, 4>> d(n.c.begin() + (k - p), n.c.begin() + k + 1); for (int r = 1; r <= p; ++r) for (int j = p; j >= r; --j) { const double lo = n.k.t[(size_t)(j + k - p)], hi = n.k.t[(size_t)(j + 1 + k - r)], a = (t[(size_t)(i + r)] - lo) / (hi - lo); for (int q = 0; q < 4; ++q) d[(size_t)j][(size_t)q] = (1 - a) * d[(size_t)j - 1][(size_t)q] + a * d[(size_t)j][(size_t)q]; }
      if (!(d[(size_t)p][3] > 0)) return false; c[(size_t)i] = d[(size_t)p]; }
    n.c = std::move(c); n.k.t = std::move(t); return true; }

  static bool carryOn(Band& n, bool end, double to) { const int p = n.k.deg, m = (int)n.count(); const std::vector<double>& t0 = n.k.t; const size_t w = n.wide(); std::vector<double> t = t0; if (end) for (double& x : t) { if (x == t0.back()) x = to; } else for (double& x : t) if (x == t0.front()) x = to;
    int k = end ? m - 1 : p; while (end && !(t0[(size_t)k + 1] > t0[(size_t)k])) --k; while (!end && !(t0[(size_t)k + 1] > t0[(size_t)k])) ++k;
    std::vector<double> d, got; std::vector<int> at; for (int i = 0; i < m; ++i) { bool touched = false; for (int r = 1; r <= p; ++r) touched = touched || t[(size_t)(i + r)] != t0[(size_t)(i + r)]; if (!touched) continue; if (i < k - p || i > k) return false;
      d.assign(n.c.begin() + (long long)((size_t)(k - p) * w), n.c.begin() + (long long)((size_t)(k + 1) * w)); for (int r = 1; r <= p; ++r) for (int j = p; j >= r; --j) { const double lo = t0[(size_t)(j + k - p)], hi = t0[(size_t)(j + 1 + k - r)], a = (t[(size_t)(i + r)] - lo) / (hi - lo); const double* x = &d[(size_t)(j - 1) * w]; double* y = &d[(size_t)j * w]; for (size_t q = 0; q < w; ++q) y[q] = (1 - a) * x[q] + a * y[q]; }
      const double* o = &d[(size_t)p * w]; for (size_t q = 3; q < w; q += 4) if (!(o[q] > 0)) return false; at.push_back(i); got.insert(got.end(), o, o + w); }
    for (size_t i = 0; i < at.size(); ++i) std::copy(got.begin() + (long long)(i * w), got.begin() + (long long)((i + 1) * w), n.c.begin() + (long long)((size_t)at[i] * w)); n.k.t = std::move(t); return true; }

  // What comesBack asks about: the surface but for the 10th of its length beside the side that is carried on. All of it lies within the hulls of the control points of its pieces (with positive weights): where a box or
  // a plane keeps each of these more than r from p, no point of it is within r, whichever the search would find, and there is nothing to search for. Where that cannot be told, the search tells it as ever
  struct Rest { struct Bit { Box b; P3 mid; }; mutable std::vector<Bit> piece; mutable std::vector<P3> c; mutable Surf t; mutable int halved = 0; double big = 0; bool sure = false;
    Rest(const Surf& s, int d, int end) { for (const P3& q : s.cp) big = std::max({big, std::fabs(q.x), std::fabs(q.y), std::fabs(q.z)}); for (double x : s.w) if (!(x > 0)) return; const Knots& k = d ? s.kv : s.ku; const double T = k.hi() - k.lo(), at = end ? k.hi() - (0.1 - 1e-9) * T : k.lo() + (0.1 - 1e-9) * T;
      try { t.ku = s.ku; t.kv = s.kv; setBand(t, d == 0, part(bandOf(s, d == 0), end ? k.lo() : at, end ? at : k.hi())); } catch (const FastError&) { return; } sure = true; for (double x : t.w) sure = sure && x > 0; if (sure) cut(); sure = sure && !piece.empty(); }
    void cut() const { piece.clear(); c.clear(); const int nv = t.kv.count(); for (int i = t.ku.deg; i < t.ku.count(); ++i) { if (!(t.ku.t[(size_t)i] < t.ku.t[(size_t)i + 1])) continue; for (int j = t.kv.deg; j < nv; ++j) { if (!(t.kv.t[(size_t)j] < t.kv.t[(size_t)j + 1])) continue; Bit x; for (int a = i - t.ku.deg; a <= i; ++a) for (int e = j - t.kv.deg; e <= j; ++e) { c.push_back(t.cp[(size_t)a * (size_t)nv + (size_t)e]); x.b.add(c.back()); } x.mid = (x.b.lo + x.b.hi) * 0.5; piece.push_back(x); } } }
    // (long pieces of a bent surface hold much besides it: halved the way they are longer, a few times at most. Only within the parameters of the surface: the knots of a closed one go on past them, and none can be put in there)
    bool finer() const { if (halved == 4 || piece.size() > 100) return false; ++halved; double l[2] = {0, 0}; const size_t m = c.size() / piece.size(), nv = (size_t)t.kv.deg + 1; for (size_t i = 0; i < piece.size(); ++i) { const P3* q = &c[i * m]; l[0] += dist(q[0], q[m - nv]); l[1] += dist(q[0], q[nv - 1]); }
      const bool u = l[1] > l[0] ? false : true; Band a = bandOf(t, u); const std::vector<double> x = a.k.t; const double lo = a.k.lo(), hi = a.k.hi(); for (size_t i = 0; i + 1 < x.size(); ++i) if (x[i] < x[i + 1] && x[i] >= lo && x[i + 1] <= hi) putKnot(a, 0.5 * (x[i] + x[i + 1])); setBand(t, u, a); cut();
      return true; }
    bool off(size_t i, const P3& p, const P3& along, double r) const { const Bit& x = piece[i]; const size_t m = c.size() / piece.size(); const Box& b = x.b; const double dx = std::max({b.lo.x - p.x, 0.0, p.x - b.hi.x}), dy = std::max({b.lo.y - p.y, 0.0, p.y - b.hi.y}), dz = std::max({b.lo.z - p.z, 0.0, p.z - b.hi.z}); if (dx * dx + dy * dy + dz * dz > r * r) return true;
      const P3 g = p - x.mid; const double n = norm(g); for (const P3& u : {along, n > 0 ? g * (1 / n) : P3{}}) { double least = 1e300; for (size_t k = i * m; k < (i + 1) * m && least > r; ++k) least = std::min(least, dot(p - c[k], u)); if (least > r) return true; } return false; }
    // along: the way p was reached, the first plane tried
    bool apart(const P3& p, const P3& along, double r) const { while (sure) { bool all = true; for (size_t i = 0; i < piece.size() && all; ++i) all = off(i, p, along, r); if (all) return true; if (!finer()) return false; } return false; } };

  // carried on so far, does it come to lie on or close by another part of itself: what is turned nearly all the way round, or a side that goes on into the other. A point there would be read as one of two places
  static bool comesBack(const Surf& s, int d, int end, double on, double near, const Rest& rest, Band* carried = nullptr) { const Knots &k = d ? s.kv : s.ku, &c = d ? s.ku : s.kv; const double at = end ? k.hi() : k.lo(), to = end ? at + on : at - on; if (carried) carried->c.clear(); Band b = bandOf(s, d == 0); if (!carryOn(b, end == 1, to)) return false; Surf t; t.kind = s.kind; t.f = s.f; t.closedU = s.closedU; t.closedV = s.closedV; (d ? t.ku : t.kv) = c; setBand(t, d == 0, b); if (carried) *carried = std::move(b);  // (carried: the rows as they were carried on, for toFace, which does so next)
   
    for (int i = 0; i < 7; ++i) { const double x = c.lo() + (c.hi() - c.lo()) * (i + 0.5) / 7; const P3 p = d ? t.evalB(x, to, nullptr) : t.evalB(to, x, nullptr), q = d ? s.evalB(x, at, nullptr) : s.evalB(at, x, nullptr); const double w = dist(p, q); if (!(w > near)) continue; if (rest.apart(p, w > 0 ? (p - q) * (1 / w) : P3{}, 0.5 * w + 1e-9 * w + 1e-12 * rest.big)) continue; const UV n = s.nearest(p); if (dist(s.eval(n.u, n.v), p) < 0.5 * w && std::fabs((d ? n.v : n.u) - at) > 0.1 * (k.hi() - k.lo())) return true; } return false; }

  // a B-spline surface a 20th of its face wider than the face on every side, no less and not much more. Rhino 8 takes an edge that runs
  // nearly along the side of the surface, or across from one side to the other, for a line of the surface and loses its ends. The surface stays
  // the same one: what is not needed is cut off, a side on which the face ends is carried on, by a quarter of its last span at most. A face with edges off its surface is left as it is
  static void toFace(const Solid& S, const Face& F, Surf& s, double near) { double b[4] = {1e300, -1e300, 1e300, -1e300}; if (F.rings.empty()) return;
    Follow line(s); for (const Ring& r : F.rings) { if (r.h.empty()) return; UV h; bool have = false; for (const Half& e : r.h) { const Edge& E = S.e[(size_t)e.e]; const std::vector<P3> pts = along(S, e); for (size_t i = 0; i < pts.size(); ++i) { const P3& p = pts[i]; const double x = (double)i / (double)pts.size(), t = E.t0 + (E.t1 - E.t0) * (e.rev ? 1 - x : x); const bool told = i && line.at(t, p, h); if (!told) { if (!have || !line.is(h, p)) h = s.nearest(p, have ? &h : nullptr); if (!i) line.from(E.c, t, h); } have = true; if (!(told && line.eps <= near) && !(dist(s.eval(h.u, h.v), p) <= near)) { h = s.nearest(p, nullptr); if (!(dist(s.eval(h.u, h.v), p) <= near)) return; } b[0] = std::min(b[0], h.u); b[1] = std::max(b[1], h.u); b[2] = std::min(b[2], h.v); b[3] = std::max(b[3], h.v); } } }
    // a ring that goes round a side drawn together to a point: the face goes on to that point, where no edge tells of it
    if (s.closedU != s.closedV) { bool deg[4]; double all = 0; for (const P3& p : s.cp) all = std::max(all, dist(p, s.cp[0])); fvol::degenerateSides(s, 1e-9 * all + fvol::roundOff(s), deg); if (deg[0] || deg[1] || deg[2] || deg[3]) { Face G = F; G.s = s; const fvol::FaceMeasure M = fvol::measureAnew(S, G, s.cp[0], all, false, 1e-3); if (!M.ok) return; const double q[4] = {M.ulo, M.uhi, M.vlo, M.vhi}; for (int i = s.closedU ? 2 : 0, n = i + 2; i < n; ++i) b[i] = i % 2 ? std::max(b[i], q[i]) : std::min(b[i], q[i]);
        // (a face that holds such a point without a ring round it, as the rest of a ball that a corner was cut out of: the measure above gives the
        // turns of its rings only. Where the face is at the point is asked of the face itself)
        const size_t fi = (size_t)(&F - S.f.data()); if (fi < S.f.size()) { const auto L = faceArcs(S, (int)fi); Box ab; for (const auto& l : L) for (const Arc& a : l) { const Box c = curveBox(*a.c, a.t0, a.t1); ab.add(c.lo); ab.add(c.hi); } const Domain D(s, F.flip, L, std::max(defaultSag(ab), 0.5 * S.tol));
          for (int i = s.closedU ? 2 : 0, n = i + 2; i < n; ++i) { if (!deg[i]) continue; const Knots& K = i < 2 ? s.ku : s.kv, &O = i < 2 ? s.kv : s.ku; const double at = i % 2 ? K.hi() : K.lo(), in = at + (i % 2 ? -1e-7 : 1e-7) * (K.hi() - K.lo()), m = O.lo() + 0.4371 * (O.hi() - O.lo()); const UV w = i < 2 ? UV{in, m} : UV{m, in}; if (D.whereUV(w, s.eval(w.u, w.v), 0) > 0) b[i] = at; } } } }
    // (an open side whose knots go on past the range: ended there first, the same surface. What is carried on is moved by its last knot, and that is not the end of the range otherwise)
    for (int d = 0; d < 2; ++d) { if (d ? s.closedV : s.closedU) continue; { const Knots& q = d ? s.kv : s.ku; if (q.t.front() < q.lo() || q.t.back() > q.hi()) { try { setBand(s, d == 0, part(bandOf(s, d == 0), q.lo(), q.hi())); } catch (const FastError&) { continue; } } } Knots k = d ? s.kv : s.ku; const double T = k.hi() - k.lo(), more = 0.05 * (b[2 * d + 1] - b[2 * d]); double lo = b[2 * d] - more, hi = b[2 * d + 1] + more; if (!(more > 1e-7 * T)) continue;
      for (int end = 0; end < 2; ++end) { const double at = end ? k.hi() : k.lo(); if (std::fabs(b[2 * d + end] - at) > 1e-6 * T) continue; double span = T; for (double t : k.t) if (t != at) span = std::min(span, std::fabs(t - at)); double on = std::min(more, 0.25 * span); const Rest rest(s, d, end); Band carried;
        for (int less = 0; less < 6 && comesBack(s, d, end, on, near, rest, &carried); ++less) on *= less < 5 ? 0.5 : 0; if (!(on > 0)) continue;
        if (carried.c.empty()) continue; double run = 0, ran = 0, with = 0; P3 last, past; const size_t m = carried.m, n = carried.count(), nv = (size_t)s.kv.count(); for (size_t j = 0; j < m; ++j) { const size_t i = end ? n - 1 : 0, id = d ? j * nv + i : i * nv + j; const double w = s.w.empty() ? 1 : s.w[id]; const double h[4] = {s.cp[id].x * w, s.cp[id].y * w, s.cp[id].z * w, w}, *g = &carried.c[(i * m + j) * 4]; const P3 q{h[0] / h[3], h[1] / h[3], h[2] / h[3]}, z{g[0] / g[3], g[1] / g[3], g[2] / g[3]}; if (j) { run += dist(q, last); ran += dist(z, past); with += dot(z - past, q - last); } last = q; past = z; }
        // (narrower on the far side, or turned round there: the surface comes to a point just past its side, and folds)
        if (run > 1e3 * near && ran > 0.9 * run && with > 0) setBand(s, d == 0, carried); }  // (a side of no length, as the tip of a cone, stays)
      k = d ? s.kv : s.ku; if (lo < k.lo() + 1e-3 * T) lo = k.lo(); if (hi > k.hi() - 1e-3 * T) hi = k.hi(); if (lo == k.lo() && hi == k.hi()) continue;
      try { setBand(s, d == 0, part(bandOf(s, d == 0), lo, hi)); } catch (const FastError&) {} } }

  // does the face use all of a B-spline surface: every edge runs along a side of it, or twice along a seam
  static bool untrimmed(const Solid& S, const Face& F) { const Surf& s = F.s; std::vector<int> e; for (const Ring& r : F.rings) for (const Half& h : r.h) e.push_back(h.e); std::sort(e.begin(), e.end()); const double eu = 1e-7 * s.periodU(), ev = 1e-7 * s.periodV();
    for (const Ring& r : F.rings) for (const Half& h : r.h) { if (std::upper_bound(e.begin(), e.end(), h.e) - std::lower_bound(e.begin(), e.end(), h.e) > 1) continue; bool on[4] = {!s.closedU, !s.closedU, !s.closedV, !s.closedV}; UV q; bool have = false; for (const P3& p : along(S, h)) { q = s.nearest(p, have ? &q : nullptr); have = true; const double d[4] = {q.u - s.ku.lo(), s.ku.hi() - q.u, q.v - s.kv.lo(), s.kv.hi() - q.v}; for (int i = 0; i < 4; ++i) on[i] = on[i] && d[i] <= (i < 2 ? eu : ev); } if (!on[0] && !on[1] && !on[2] && !on[3]) return false; }
    return !F.rings.empty(); }

  // the part of a torus that the face uses, as the same surface in rational quadratics: where the face crosses the outer circle, the start
  // of the turn of the tube. Of a torus in a STEP file that start cannot be moved, and Rhino 8 breaks small faces that run across it
  static bool tubePatch(const Solid& S, const Face& F, Surf& s) { if (!(s.r > s.r2)) return false; Frame g = s.f; g.y = cross(g.z, g.x); Surf t = s; t.f = g; double b[4] = {1e300, -1e300, 1e300, -1e300}; bool first = true, across = false; double turn = 0;
    for (const Ring& r : F.rings) { if (r.h.empty()) continue; std::vector<UV> w; for (const Half& e : r.h) for (const P3& p : along(S, e)) { UV h = t.nearest(p, nullptr); if (!w.empty()) { h.u -= TWO_PI * std::round((h.u - w.back().u) / TWO_PI); h.v -= TWO_PI * std::round((h.v - w.back().v) / TWO_PI); } w.push_back(h); }
      if (w.size() < 3 || std::fabs(w.back().u - w[0].u) > 0.5 * TWO_PI || std::fabs(w.back().v - w[0].v) > 0.5 * TWO_PI) return false;  // (goes round)
      double mu = 0, mv = 0; if (!first) { mu = TWO_PI * std::round((w[0].u - 0.5 * (b[0] + b[1])) / TWO_PI); mv = TWO_PI * std::round((w[0].v - 0.5 * (b[2] + b[3])) / TWO_PI); } first = false;
      for (size_t i = 0; i < w.size(); ++i) { const UV &h = w[i], &n = w[(i + 1) % w.size()]; turn += (h.u - w[0].u) * (n.v - w[0].v) - (n.u - w[0].u) * (h.v - w[0].v); b[0] = std::min(b[0], h.u - mu); b[1] = std::max(b[1], h.u - mu); b[2] = std::min(b[2], h.v - mv); b[3] = std::max(b[3], h.v - mv); } }
    if (first || !(F.flip ? turn < 0 : turn > 0)) return false;  // (the face is what is outside its ring)
    for (int k = -2; k <= 2; ++k) across = across || (b[2] < k * TWO_PI - 1e-6 && b[3] > k * TWO_PI + 1e-6); if (!across) return false;
    for (int d = 0; d < 4; d += 2) { const double m = 0.05 * (b[d + 1] - b[d]); b[d] -= m; b[d + 1] += m; if (b[d + 1] - b[d] > 0.9 * TWO_PI) return false; }
    // the arc from a to b: its control points (cos, sin, over the weight) and weights
    auto arc = [](double a, double e, Knots& k, std::vector<std::array<double, 3>>& q) { const int n = std::max(1, (int)std::ceil((e - a) / (0.25 * TWO_PI) - 1e-9)); const double st = (e - a) / n, c = std::cos(0.5 * st); k.deg = 2; k.t = {a, a, a}; q.clear(); q.push_back({std::cos(a), std::sin(a), 1});
      for (int i = 0; i < n; ++i) { const double m = a + (i + 0.5) * st, z = i + 1 == n ? e : a + (i + 1) * st; q.push_back({std::cos(m) / c, std::sin(m) / c, c}); q.push_back({std::cos(z), std::sin(z), 1}); k.t.push_back(z); k.t.push_back(z); } k.t.push_back(e); };
    Surf o; o.kind = Surf::BSpline; o.f = Frame(); std::vector<std::array<double, 3>> U, V; arc(b[0], b[1], o.ku, U); arc(b[2], b[3], o.kv, V);
    for (const auto& u : U) for (const auto& v : V) { o.cp.push_back(g.o + (g.x * u[0] + g.y * u[1]) * (s.r + s.r2 * v[0]) + g.z * (s.r2 * v[1])); o.w.push_back(u[2] * v[2]); }
    s = std::move(o); return true; }

  // a sphere: its poles, and the half circle between them, away from every edge. OCCT makes the edge in the parameters of the sphere anew from a few points, and where a circle passes within 13 degrees of a pole
  // that one strayed by up to 2.4 mm, and with it the volume (2026-12-29): 0.35 is well clear of that. (Rhino 8 was content with 0.05.)
  static constexpr double clear = 0.35;
  // away: where no such half circle leaves the poles that clear, the frame with the poles farthest from the edges, for a face that is given its seam (sewOne); false where there is no need of it
  static bool aim(Surf& s, const std::vector<std::vector<P3>>& loops, Turns& T, Frame* away = nullptr) { std::vector<std::vector<P3>> dirs; for (const auto& l : loops) { std::vector<P3> d; for (const P3& p : l) d.push_back(unit(p - s.f.o)); dirs.push_back(std::move(d)); }
    struct Told { double pole = 1e300, at0 = -1, mid = 0, half = 0; };
    // (the same for every frame: the normal of the great circle through two points one after the other, and its length)
    std::vector<std::vector<std::pair<P3, double>>> cut(dirs.size()); for (size_t k = 0; k < dirs.size(); ++k) { const auto& d = dirs[k]; for (size_t i = 0; i < d.size(); ++i) { const P3 n = cross(d[i], d[(i + 1) % d.size()]); cut[k].push_back({n, norm(n)}); } }
    std::vector<double> lon;
    // bound: the pole is all that is wanted when it comes to no more than that (the answer then says nothing of the turn, and its pole no more than that it is at most bound)
    auto tell = [&](const Frame& f, double bound) { Told t; for (size_t k = 0; k < dirs.size(); ++k) { const auto& d = dirs[k]; for (size_t i = 0; i < d.size(); ++i) { const P3 &a = d[i], &b = d[(i + 1) % d.size()], &n = cut[k][i].first; t.pole = std::min(t.pole, std::acos(std::min(1.0, std::fabs(dot(a, f.z))))); const double nl = cut[k][i].second;
          if (nl > 1e-12) { const double h = dot(f.z, n) / nl; const P3 m = f.z - n * (h / nl); const double u = dot(cross(a, m), n), w = dot(cross(m, b), n); if (norm(m) > 1e-12 && ((u > 0 && w > 0) || (u < 0 && w < 0))) t.pole = std::min(t.pole, std::asin(std::min(1.0, std::fabs(h)))); }
          if (t.pole <= bound) return t; } }
      std::vector<std::pair<double, double>> cov, mg; for (const auto& d : dirs) { lon.resize(d.size()); for (size_t i = 0; i < d.size(); ++i) lon[i] = std::atan2(dot(d[i], f.y), dot(d[i], f.x));
        for (size_t i = 0; i < d.size(); ++i) { const double la = lon[i]; double x = lon[(i + 1) % d.size()] - la; x -= TWO_PI * std::round(x / TWO_PI); double lo = std::fmod(std::min(la, la + x), TWO_PI); if (lo < 0) lo += TWO_PI; cov.push_back({lo, lo + std::fabs(x)}); } }
      std::sort(cov.begin(), cov.end()); for (int k = 0; k < 2; ++k) for (const auto& c : cov) { const double a = c.first + k * TWO_PI, b = c.second + k * TWO_PI; if (!mg.empty() && a <= mg.back().second + 1e-9) mg.back().second = std::max(mg.back().second, b); else mg.push_back({a, b}); }
      for (size_t i = 0; i + 1 < mg.size(); ++i) { const double a = mg[i].second, b = mg[i + 1].first; if (!(a < TWO_PI + 1e-9)) continue; if (0.5 * (b - a) > t.half) { t.half = 0.5 * (b - a); t.mid = 0.5 * (a + b); } for (double z : {0.0, TWO_PI}) if (z > a && z < b) t.at0 = std::max(t.at0, std::min(z - a, b - z)); }
      return t; };
    const Told t0 = tell(s.f, -1e300); if (std::min(t0.pole, t0.at0) >= clear) return false; double best = 1e-3, far = 0; Frame bf = s.f, ff = s.f; bool found = false;
    // (a frame whose pole comes to best or less cannot be better, min(pole, half) being no more than the pole: its turn is not looked at, and what it gives
    // back is that pole so far, no less than the true one and no more than best; for the first three below best is less than 0.05 all the time)
    auto consider = [&](Frame f) { const Told t = tell(f, best); if (t.pole > far) { far = t.pole; ff = f; } if (t.pole <= best) return t.pole; const double sc = std::min(t.pole, t.half); if (sc > best) { best = sc; turnTo(f, t.mid); bf = f; found = true; } return sc; };
    Frame f1 = s.f, f2 = s.f; f1.x = s.f.y; f1.y = s.f.z; f1.z = s.f.x; f2.x = s.f.z; f2.y = s.f.x; f2.z = s.f.y; if (consider(s.f) < clear && consider(f1) < clear && consider(f2) < clear) for (int i = 0; i < 300; ++i) { const double z = 1 - 2 * (i + 0.5) / 300, q = std::sqrt(std::max(0.0, 1 - z * z)), a = i * 2.399963229728653; Frame f; f.o = s.f.o; f.z = {q * std::cos(a), q * std::sin(a), z}; f.x = unit(cross(std::fabs(f.z.x) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0}, f.z)); f.y = cross(f.z, f.x); consider(f); }
    if (away) { *away = ff; return best < clear && far > 1.5 * best && far > 0.1; }
    if (!found || best < 0.05) { if (far > std::max(t0.pole, best)) { s.f = ff; ++T.n; } else if (found) { s.f = bf; ++T.n; } return false; } s.f = bf; ++T.n; return false; }  // (no half circle free of edges, as with one round the whole of it: the poles as far from them as can be)

  int surface(const Surf& s) {
    if (s.kind == Surf::Plane) return add("PLANE('',", Id{place(s.f)}, ')');
    if (s.kind == Surf::Cylinder) return add("CYLINDRICAL_SURFACE('',", Id{place(s.f)}, ',', s.r * mm, ')');
    if (s.kind == Surf::Cone) return add("CONICAL_SURFACE('',", Id{place(s.f)}, ',', s.r * mm, ',', s.r2, ')');
    if (s.kind == Surf::Sphere) return add("SPHERICAL_SURFACE('',", Id{place(s.f)}, ',', s.r * mm, ')');
    if (s.kind == Surf::Torus) return add("TOROIDAL_SURFACE('',", Id{place(s.f)}, ',', s.r * mm, ',', s.r2 * mm, ')');
    std::string cps, ws, mu, ku, mv, kv; bool rat = false; for (double x : s.w) rat = rat || std::fabs(x - s.w[0]) > 1e-15 * std::fabs(s.w[0]); const int nu = s.ku.count(), nv = s.kv.count();
    for (int i = 0; i < nu; ++i) { cps += i ? ",(" : "("; ws += i ? ",(" : "("; for (int j = 0; j < nv; ++j) { const size_t id = (size_t)(i * nv + j); if (j) cps += ','; put1(cps, Id{pt(s.cp[id])}); if (rat) { if (j) ws += ','; put1(ws, s.w[id] / s.w[0]); } } cps += ')'; ws += ')'; }
    knots(s.ku, mu, ku); knots(s.kv, mv, kv); const std::string deg = std::to_string(s.ku.deg) + "," + std::to_string(s.kv.deg), fl = std::string(",.UNSPECIFIED.,") + (s.closedU ? ".T.," : ".F.,") + (s.closedV ? ".T.," : ".F.,") + ".F."; const char* const un = ",.UNSPECIFIED.";
    if (!rat) return add("B_SPLINE_SURFACE_WITH_KNOTS('',", deg, ",(", cps, ')', fl, ',', mu, ',', mv, ',', ku, ',', kv, un, ')');
    return add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(", deg, ",(", cps, ')', fl, ") B_SPLINE_SURFACE_WITH_KNOTS(", mu, ',', mv, ',', ku, ',', kv, un, ") GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((", ws, ")) REPRESENTATION_ITEM('') SURFACE())"); }

  // sheet: faces that need not close (fb_step_open.hpp): no inside and no voids, what hangs together is a shell, open where an edge has one face only
  void solid(const Solid& S, std::vector<int>& items, bool sheet = false) { if (S.f.empty()) return; const SolidMeasure M = measureSolid(S, false); const double size = M.box.size(); const std::string name = clean(O.name);
    std::vector<int> g(S.f.size()), of(S.e.size(), -1); std::iota(g.begin(), g.end(), 0); auto root = [&](int i) { while (g[(size_t)i] != i) i = g[(size_t)i] = g[(size_t)g[(size_t)i]]; return i; };
    for (size_t i = 0; i < S.f.size(); ++i) for (const Ring& r : S.f[i].rings) for (const Half& h : r.h) { int& o = of[(size_t)h.e]; if (o < 0) o = (int)i; else g[(size_t)root((int)i)] = root(o); }
    struct Shell { std::vector<int> f; double vol = 0; Box box; int in = -1; }; std::vector<Shell> sh; std::vector<int> at(S.f.size(), -1);
    for (size_t i = 0; i < S.f.size(); ++i) { int& a = at[(size_t)root((int)i)]; if (a < 0) { a = (int)sh.size(); sh.push_back({}); } Shell& s = sh[(size_t)a]; s.f.push_back((int)i); s.vol += M.faces[i].vol3 / 3; s.box.add(M.faces[i].box.lo); s.box.add(M.faces[i].box.hi); }
    std::vector<int> voids, outer; for (size_t i = 0; i < sh.size(); ++i) (sh[i].vol < 0 && sh.size() > 1 && !sheet ? voids : outer).push_back((int)i);
    // (a void is placed by the points of its edges: the box of a free-form face is that of all its surface, which may stand out of the solid)
    for (int v : voids) { Box b; for (int fi : sh[(size_t)v].f) { const Face& F = S.f[(size_t)fi]; bool edged = false; for (const Ring& r : F.rings) { if (r.pole >= 0) b.add(S.v[(size_t)r.pole].p); for (const Half& h : r.h) { edged = true; const Edge& e = S.e[(size_t)h.e]; for (int k = 0; k <= 8; ++k) b.add(e.c.eval(e.t0 + (e.t1 - e.t0) * k / 8.0)); } } if (!edged) { b.add(M.faces[(size_t)fi].box.lo); b.add(M.faces[(size_t)fi].box.hi); } } b.grow(-1e-6 * size); int best = -1; for (int o : outer) { const Box& c = sh[(size_t)o].box; if (c.lo.x <= b.lo.x && c.lo.y <= b.lo.y && c.lo.z <= b.lo.z && c.hi.x >= b.hi.x && c.hi.y >= b.hi.y && c.hi.z >= b.hi.z && (best < 0 || sh[(size_t)o].vol < sh[(size_t)best].vol)) best = o; } if (best < 0) throw FastError("input", "STEP out: a void outside every solid"); sh[(size_t)v].in = best; }
    std::vector<std::vector<int>> ec(S.e.size()); std::vector<int> vs(S.v.size(), -1); begin.clear(); put.clear(); aims.clear(); uses.assign(S.v.size(), 0); for (const Edge& e : S.e) { ++uses[(size_t)e.v0]; ++uses[(size_t)e.v1]; } for (const Face& f : S.f) for (const Ring& r : f.rings) if (r.pole >= 0) ++uses[(size_t)r.pole]; aims.resize(S.f.size()); std::vector<Turns> turns(S.f.size()); auto aim1 = [&](size_t i) { const Face& f = S.f[i]; aims[i] = aimed(S, f, turns[i]); if (f.s.kind == Surf::BSpline && O.toFace && !sewn.count({&S, (int)i}) && !(sheet && untrimmed(S, f))) toFace(S, f, aims[i], O.aside * size); };
    { double w = 0; for (const Face& f : S.f) w += fvol::effort(S, f); if (w > 150) par::each(S.f.size(), aim1); else for (size_t i = 0; i < S.f.size(); ++i) aim1(i); }
    for (size_t i = 0; i < S.f.size(); ++i) { R.turned += turns[i].n; if (turns[i].meet) meetStart(S, S.f[i], aims[i]); if (S.f[i].s.kind == Surf::Torus && O.tube) tubePatch(S, S.f[i], aims[i]); } fitAhead(S, size); half.assign(S.e.size(), 0); for (size_t i = 0; i < S.f.size(); ++i) if (S.f[i].s.kind == Surf::Torus && O.turn) roundTube(S, S.f[i]); if (O.halves) twins(S);
    auto shell = [&](const Shell& s, bool isVoid, const char* kind = "CLOSED_SHELL") { std::string faces; for (int fi : s.f) { const Face& F = S.f[(size_t)fi]; const int sf = surface(aims[(size_t)fi]); std::string bounds; int outerRing = -1;
        if (F.s.kind == Surf::Plane) { double best = 0; for (size_t k = 0; k < F.rings.size(); ++k) { P3 A, p0; bool have = false; P3 prev; for (const Half& h : F.rings[k].h) for (const P3& p : along(S, h)) { if (!have) { p0 = prev = p; have = true; } A = A + cross(prev - p0, p - p0); prev = p; } const double a = dot(A, F.s.f.z) * (F.flip ? -1 : 1); if (a > best) { best = a; outerRing = (int)k; } } }
        std::vector<int> order; if (outerRing >= 0) order.push_back(outerRing); for (int k = 0; k < (int)F.rings.size(); ++k) if (k != outerRing) order.push_back(k);
        auto bound = [&](int lp, bool out1) { listed(bounds, add(out1 ? "FACE_OUTER_BOUND" : "FACE_BOUND", "('',", Id{lp}, isVoid ? ",.F.)" : ",.T.)")); };
        bool edged = false; for (const Ring& r : F.rings) edged = edged || !r.h.empty();
        const bool bare = F.s.kind == Surf::Torus && F.s.r > F.s.r2;  // a torus has no pole: the lone point is how its file wrote it whole, and says nothing once the face has edges (Rhino 8 breaks the face at it)
        for (int k : order) { const Ring& r = F.rings[(size_t)k]; if (r.h.empty()) { if (r.pole < 0 || (bare && edged)) continue; int& v = vs[(size_t)r.pole]; if (v < 0) v = add("VERTEX_POINT('',", Id{pt(S.v[(size_t)r.pole].p)}, ')'); bound(add("VERTEX_LOOP('',", Id{v}, ')'), false); continue; }
          std::string oe; for (const Half& h : r.h) { std::vector<int>& c = ec[(size_t)h.e]; if (c.empty()) c = edge(S, h.e, size, vs); for (size_t q = 0; q < c.size(); ++q) listed(oe, add("ORIENTED_EDGE('',*,*,", Id{c[h.rev ? c.size() - 1 - q : q]}, h.rev ? ",.F.)" : ",.T.)")); } bound(add("EDGE_LOOP('',(", oe, "))"), k == outerRing); }
        if (bounds.empty()) { const int v = add("VERTEX_POINT('',", Id{pt(F.s.eval(0.5, 0.5))}, ')'); bound(add("VERTEX_LOOP('',", Id{v}, ')'), false); }
        listed(faces, add("ADVANCED_FACE('',(", bounds, "),", Id{sf}, F.flip == isVoid ? ",.T.)" : ",.F.)")); ++R.faces; }
      return add(kind, "('',(", faces, "))"); };
    if (sheet) { std::vector<int> n(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; std::string l; for (const Shell& s : sh) { bool shut = true; for (int f : s.f) for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) shut = shut && n[(size_t)h.e] == 2; l += (l.empty() ? "" : ",") + ref(shell(s, false, shut ? "CLOSED_SHELL" : "OPEN_SHELL")); } items.push_back(add("SHELL_BASED_SURFACE_MODEL('" + name + "',(" + l + "))")); ++R.sheets; top = std::max(top, size); return; }
    for (int o : outer) { const int s = shell(sh[(size_t)o], false); std::string v; for (int k : voids) if (sh[(size_t)k].in == o) { const int c = shell(sh[(size_t)k], true); v += (v.empty() ? "" : ",") + ref(add("ORIENTED_CLOSED_SHELL('',*," + ref(c) + ",.F.)")); ++R.voids; }
      items.push_back(v.empty() ? add("MANIFOLD_SOLID_BREP('" + name + "'," + ref(s) + ")") : add("BREP_WITH_VOIDS('" + name + "'," + ref(s) + ",(" + v + "))")); ++R.solids; }
    top = std::max(top, size); }
  double top = 0;

  std::string all(const std::vector<const Solid*>& S) { const std::string n = clean(O.name); double m = 1e-3; std::string un = "MM"; for (const Solid* s : S) if (s->unitInMetres > 0) { m = s->unitInMetres; un = s->unit; break; }
    for (const Solid* s : S) if (s->unitInMetres > 0 && std::fabs(s->unitInMetres - m) > 1e-12 * m) throw FastError("input", "STEP out: solids in different units");
    if (O.millimetres) { mm = m * 1000; m = 1e-3; un = "MM"; if (std::fabs(mm - 1) < 1e-12) mm = 1; } std::vector<int> items{place(Frame())}; for (const Solid* s : S) solid(*s, items);
    return file(n, m, un, {{"ADVANCED_BREP_SHAPE_REPRESENTATION", items}}); }
  // what is written so far, as a file: items of each kind in a representation of their own (more than one: all of one product, tied to a plain one)
  std::string file(const std::string& n, double m, const std::string& un, const std::vector<std::pair<std::string, std::vector<int>>>& reps) {
    const int ctx = add("APPLICATION_CONTEXT('core data for automotive mechanical design processes')"); add("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000," + ref(ctx) + ")");
    const int pc = add("PRODUCT_CONTEXT(''," + ref(ctx) + ",'mechanical')"), pr = add("PRODUCT('" + n + "','" + n + "','',(" + ref(pc) + "))"), pf = add("PRODUCT_DEFINITION_FORMATION('',''," + ref(pr) + ")"), dc = add("PRODUCT_DEFINITION_CONTEXT('part definition'," + ref(ctx) + ",'design')"), pd = add("PRODUCT_DEFINITION('design',''," + ref(pf) + "," + ref(dc) + ")"), ps = add("PRODUCT_DEFINITION_SHAPE('',''," + ref(pd) + ")");
    lu = length(m, un); const int au = add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))"), su = add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
    // how far apart the parts of the file may stand: twice what was measured, one digit, rounded up
    double c = std::max(2 * worst, 1e-9 * top); c *= mm; if (!(c > 0)) c = 1e-9; const double p = std::pow(10.0, std::floor(std::log10(c))); c = std::ceil(c / p * (1 - 1e-12)) * p; R.uncertainty = c / mm; double said = O.stated > 0 ? std::min(O.stated / m, top > 0 ? 1e-3 * top * mm : 1e300) : c; if (O.stated > 0 && thin * mm < said) said *= 0.1;  // (Rhino 8 takes two edges nearer than this for one)
     char b[40]; std::snprintf(b, sizeof b, "%.1E", said);
    const int un2 = add(std::string("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(") + b + ")," + ref(lu) + ",'distance_accuracy_value','')"), g = add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((" + ref(un2) + "))GLOBAL_UNIT_ASSIGNED_CONTEXT((" + ref(lu) + "," + ref(au) + "," + ref(su) + "))REPRESENTATION_CONTEXT('',''))");
    std::vector<int> rs; for (const auto& r : reps) { std::string l; for (int i : r.second) l += (l.empty() ? "" : ",") + ref(i); rs.push_back(add(r.first + "('',(" + l + ")," + ref(g) + ")")); }
    int sr = rs[0]; if (rs.size() > 1) { sr = add("SHAPE_REPRESENTATION('',(" + ref(reps[0].second[0]) + ")," + ref(g) + ")"); for (int r : rs) add("SHAPE_REPRESENTATION_RELATIONSHIP('',''," + ref(sr) + "," + ref(r) + ")"); } add("SHAPE_DEFINITION_REPRESENTATION(" + ref(ps) + "," + ref(sr) + ")");
    std::string t; t.reserve(out.size() + n.size() + 600); t += "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('geonel'),'2;1');\nFILE_NAME('"; t += n; t += ".step','2026-12-22T00:00:00',(''),(''),'geonel','geonel','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n"; t += out; t += "ENDSEC;\nEND-ISO-10303-21;\n"; return t; } };

}  // namespace fout

namespace fout {
// the solid without what is far too small for a reader: S itself, or T
// (a face in more pieces than one has more outer borders than one, which a file cannot say: a face a piece)
inline const Solid& inPieces(const Solid& S, Solid& T) { for (size_t f = 0; f < S.f.size(); ++f) { if (S.f[f].rings.size() < 2) continue; const std::vector<int> p = ftidy::piecesOf(S, (int)f); if (*std::max_element(p.begin(), p.end()) < 1) continue; if (&S != &T) T = S; ftidy::splitPieces(T); return T; } return S; }
inline const Solid& forReader(const Solid& S, const WriteOptions& O, WriteReport& R, Solid& T) { if (!(O.sliver > 0)) return S; Box b; for (const Vertex& v : S.v) b.add(v.p); const double len = std::min(O.sliver / (S.unitInMetres > 0 ? S.unitInMetres : 1e-3), 2e-5 * b.size()); bool any = false; for (const Edge& e : S.e) if (!any && e.v0 != e.v1 && ftidy::shorter(e, len)) any = true; for (const Face& f : S.f) if (f.rings.size() == 1 && f.rings[0].h.size() == 2) any = true;
  if (!any) return S; T = S; if (!dropSlivers(T, len)) return S;
  // (a closed solid thinner than that all through, as a thin strip swept: what is left is another solid. Its volume, measured, tells: then the solid as it is)
  bool closed = true; { std::vector<int> n(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; for (int k : n) if (k != 2) closed = false; }
  if (closed) { const double a = bareVolume(S), c = bareVolume(T); if (std::isfinite(a) && !(std::fabs(c - a) <= 1e-6 * std::fabs(a))) { ++R.kept; return S; } }
  ++R.tidied; return T; }
// A closed free-form face that holds a pole of its surface, as an egg with a hole in its side: which side of its rings is meant is told by their direction alone, and OCCT reads the other side (an egg without a small
// hole became the small hole: 2026-12-29; where a ring goes round the other pole, now and then). So it is written with its seam, from pole to pole or to the ring that goes round, as others write it: where the fewest
// rings lie across it, cut at each ring it meets. Where no such line meets each ring clear of its corners, twice (one that goes round: once), the face stays as it is. sewn: the faces done
struct Across { double v, t, tol; int e; P3 p; };
inline bool sewOne(Solid& S, int f, double size) { const Face F = S.f[(size_t)f]; Surf s = F.s; const bool ball = s.kind == Surf::Sphere; if (F.rings.empty() || !(ball || (s.kind == Surf::BSpline && s.closedU != s.closedV))) return false; const bool cu = ball || s.closedU; { std::set<int> once; for (const Ring& r : F.rings) { if (r.h.empty()) return false; for (const Half& h : r.h) if (!once.insert(h.e).second) return false; } }
  const double eps = 1e-9 * size + fvol::roundOff(s); bool deg[4] = {false, false, true, true}; if (!ball) fvol::degenerateSides(s, eps, deg); const bool tip[2] = {deg[cu ? 2 : 0], deg[cu ? 3 : 1]}; if (!tip[0] && !tip[1]) return false; bool in[2] = {false, false};
  const auto flat = [](double a, double b) { Knots k; k.deg = 1; k.t = {a, a, b, b}; return k; }; const Knots K = ball ? flat(0, TWO_PI) : cu ? s.ku : s.kv, L = ball ? flat(-0.5 * PI, 0.5 * PI) : cu ? s.kv : s.ku; const double T = K.hi() - K.lo(), H = L.hi() - L.lo(); auto uv = [&](double a, double b) { return cu ? UV{a, b} : UV{b, a}; }; const P3 pole[2] = {s.eval(uv(K.lo(), L.lo()).u, uv(K.lo(), L.lo()).v), s.eval(uv(K.lo(), L.hi()).u, uv(K.lo(), L.hi()).v)};
  { const Domain D = faceDomain(S, f); for (int i = 0; i < 2; ++i) { const UV w = uv(K.lo() + 0.4371 * T, i ? L.hi() - 1e-7 * H : L.lo() + 1e-7 * H); in[i] = tip[i] && D.whereUV(w, s.eval(w.u, w.v), 0) > 0; } if (!in[0] && !in[1] && !ball) return false; }
  auto wrap = [&](double x) { return x - T * std::round(x / T); }; struct At { double t, a; UV q; }; struct Run { int ring, e; std::vector<At> at; }; std::vector<Run> runs;
  std::vector<double> round(F.rings.size(), 0); for (size_t r = 0; r < F.rings.size(); ++r) for (const Half& h : F.rings[r].h) { const Edge& E = S.e[(size_t)h.e]; Run u; u.ring = (int)r; u.e = h.e; bool fine = false; double run = 0;
    for (int n = 96; n < 7000 && !fine; n *= 8) { u.at.clear(); UV q; for (int i = 0; i <= n; ++i) { const double t = E.t0 + (E.t1 - E.t0) * i / n; const P3 p = E.c.eval(t); q = s.nearest(p, i ? &q : nullptr); if ((tip[0] && dist(p, pole[0]) < 1e-4 * size) || (tip[1] && dist(p, pole[1]) < 1e-4 * size)) return false; u.at.push_back({t, cu ? q.u : q.v, q}); }
      fine = true; run = 0; for (size_t i = 1; i < u.at.size(); ++i) { const double d = wrap(u.at[i].a - u.at[i - 1].a); run += d; fine = fine && std::fabs(d) < 0.2 * T; } } if (!fine) return false; round[r] += h.rev ? -run : run; runs.push_back(std::move(u)); }
  // the line: of 60 (and of the knots beside them, where the surface is cut best) the one with the fewest rings across, then the one farthest from the corners and from where an edge only comes near it
  double best = 1e300, at = 0; for (int i = 0; i < 60; ++i) { double c = K.lo() + T * (i + 0.5) / 60; for (double k : K.t) if (std::fabs(k - c) < 0.05 * T && k > K.lo() && k < K.hi()) { c = k; break; } std::map<int, int> n; double clear = T; for (const Run& r : runs) { clear = std::min({clear, std::fabs(wrap(r.at.front().a - c)), std::fabs(wrap(r.at.back().a - c))}); for (size_t j = 1; j < r.at.size(); ++j) { const double a = wrap(r.at[j - 1].a - c), b = wrap(r.at[j].a - c); if ((a > 0) != (b > 0) && std::fabs(a - b) < 0.5 * T) ++n[r.ring]; else if (j + 1 < r.at.size()) { const double d = wrap(r.at[j + 1].a - c); if (std::fabs(b) < std::fabs(a) && std::fabs(b) <= std::fabs(d)) clear = std::min(clear, std::fabs(b)); } } }
    int all = 0; bool twice = true; for (const auto& x : n) { all += x.second; twice = twice && x.second == (std::fabs(round[(size_t)x.first]) > 0.5 * T ? 1 : 2); } if (!twice || !(clear > 1e-3 * T)) continue; const double q = all - std::min(1.0, clear / T); if (q < best) { best = q; at = c; } }
  if (!(best < 1e299)) return false;
  std::vector<Across> X; for (const Run& r : runs) for (size_t j = 1; j < r.at.size(); ++j) { double a = wrap(r.at[j - 1].a - at), b = wrap(r.at[j].a - at); if ((a > 0) == (b > 0) || std::fabs(a - b) >= 0.5 * T) continue; double t0 = r.at[j - 1].t, t1 = r.at[j].t; UV q = r.at[j].q; P3 p; const Curve& c = S.e[(size_t)r.e].c; for (int k = 0; k < 60 && t1 > t0; ++k) { const double t = 0.5 * (t0 + t1); p = c.eval(t); q = s.nearest(p, &q); const double w = wrap((cu ? q.u : q.v) - at); if (t == t0 || t == t1) break; if ((w > 0) == (a > 0)) t0 = t; else t1 = t; }
      const double v = cu ? q.v : q.u; const UV w = uv(at, v); X.push_back({v, 0.5 * (t0 + t1), dist(p, s.eval(w.u, w.v)), r.e, p}); }
  std::sort(X.begin(), X.end(), [](const Across& a, const Across& b) { return a.v < b.v; }); if ((X.size() % 2 == 0) != (in[0] == in[1])) return false; for (size_t i = 0; i < X.size(); ++i) { if ((i && !(X[i].v - X[i - 1].v > 1e-4 * H)) || X[i].tol > 1e-5 * size) return false; }
  // (inside the face and outside of it by turns)
  { const Domain D = faceDomain(S, f); for (size_t i = 0; i <= X.size(); ++i) { const double v = 0.5 * ((i ? X[i - 1].v : L.lo()) + (i < X.size() ? X[i].v : L.hi())); const UV w = uv(at, v); if ((D.whereUV(w, s.eval(w.u, w.v), 0) > 0) != ((i % 2 == 0) == in[0])) return false; } }
  Solid R = S; if (ball) Writer::turnTo(s.f, at); else try { Writer::startAt(s, cu, at); } catch (const FastError&) { return false; } const Knots M = ball ? L : cu ? s.kv : s.ku;
  // the edges cut where the line meets them, in every ring that has them
  std::vector<int> corner(X.size()); std::map<int, std::vector<size_t>> by; for (size_t i = 0; i < X.size(); ++i) { corner[i] = (int)R.v.size(); R.v.push_back({X[i].p, std::max(S.tol, 2 * X[i].tol)}); by[X[i].e].push_back(i); }
  for (auto& b : by) { std::sort(b.second.begin(), b.second.end(), [&](size_t i, size_t j) { return X[i].t < X[j].t; }); const Edge E = R.e[(size_t)b.first]; std::vector<int> part{b.first}; for (size_t k = 0; k <= b.second.size(); ++k) { Edge P = E; if (k) { P.v0 = corner[b.second[k - 1]]; P.t0 = X[b.second[k - 1]].t; } if (k < b.second.size()) { P.v1 = corner[b.second[k]]; P.t1 = X[b.second[k]].t; } if (!(P.t1 > P.t0)) return false; if (!k) R.e[(size_t)b.first] = P; else { part.push_back((int)R.e.size()); R.e.push_back(P); } }
    for (Face& q : R.f) for (Ring& r : q.rings) { bool has = false; for (const Half& h : r.h) has = has || h.e == b.first; if (!has) continue; std::vector<Half> l; for (const Half& h : r.h) { if (h.e != b.first) { l.push_back(h); continue; } for (size_t k = 0; k < part.size(); ++k) l.push_back({part[h.rev ? part.size() - 1 - k : k], h.rev}); } r.h = std::move(l); } }
  // the line itself, a piece between each two corners, and the rings run on along it
  int end[2] = {-1, -1}; for (int i = 0; i < 2; ++i) if (in[i]) { end[i] = (int)R.v.size(); R.v.push_back({pole[i], S.tol}); } Curve line; if (ball) { Frame g; g.o = s.f.o; g.x = s.f.x; g.y = s.f.z; g.z = cross(g.x, g.y); line.kind = Curve::Circle; line.f = g; line.r = line.r2 = s.r; } else { line.kind = Curve::BSpline; line.k = M; bool rat = false; const size_t nv = (size_t)s.kv.count(), n = (size_t)M.count(); for (size_t i = 0; i < n; ++i) { const size_t id = cu ? i : i * nv; line.cp.push_back(s.cp[id]); if (!s.w.empty()) { line.w.push_back(s.w[id]); rat = true; } } if (!rat) line.w.clear(); }
  std::map<int, Half> on; std::vector<int> piece; for (size_t i = in[0] ? 0 : 1; i <= X.size(); i += 2) { Edge E; E.c = line; E.tol = S.tol; E.t0 = i ? X[i - 1].v : M.lo(); E.t1 = i < X.size() ? X[i].v : M.hi(); E.v0 = i ? corner[i - 1] : end[0]; E.v1 = i < X.size() ? corner[i] : end[1]; const int e = (int)R.e.size(); R.e.push_back(E); piece.push_back(e); on[E.v0] = {e, false}; on[E.v1] = {e, true}; } if (piece.empty()) return false;  // (on: the half that leaves this corner)
  Face& Q = R.f[(size_t)f]; Q.s = s; struct Link { Half h; int next; }; std::vector<Link> l; std::map<int, int> leave; std::vector<int> from; for (const Ring& r : Q.rings) { const int b = (int)l.size(), n = (int)r.h.size(); for (int i = 0; i < n; ++i) l.push_back({r.h[(size_t)i], b + (i + 1) % n}); } auto first = [&](const Half& h) { const Edge& E = R.e[(size_t)h.e]; return h.rev ? E.v1 : E.v0; }; auto last = [&](const Half& h) { const Edge& E = R.e[(size_t)h.e]; return h.rev ? E.v0 : E.v1; };
  std::map<std::pair<int, bool>, int> id; for (int e : piece) for (bool r : {false, true}) { id[{e, r}] = (int)l.size(); l.push_back({{e, r}, -1}); } const size_t rings = l.size() - 2 * piece.size(); for (size_t i = 0; i < rings; ++i) { const int v = last(l[i].h); const auto o = on.find(v); if (o == on.end()) continue; const int back = id[{o->second.e, !o->second.rev}]; if (l[(size_t)back].next >= 0) return false; l[(size_t)back].next = l[i].next; l[i].next = id[{o->second.e, o->second.rev}]; }
  for (int v : end) if (v >= 0) { const Half h = on[v]; l[(size_t)id[{h.e, !h.rev}]].next = id[{h.e, h.rev}]; } for (const Link& x : l) if (x.next < 0 || last(x.h) != first(l[(size_t)x.next].h)) return false;
  std::vector<Ring> out; std::vector<char> seen(l.size(), 0); for (size_t k = 0; k < l.size(); ++k) { const size_t i = (rings + k) % l.size(); if (seen[i]) continue; Ring r; size_t j = i; while (!seen[j]) { seen[j] = 1; r.h.push_back(l[j].h); j = (size_t)l[j].next; } if (j != i) return false; out.push_back(std::move(r)); }
  int with = 0; for (const Ring& r : out) for (const Half& h : r.h) if (h.e == piece[0]) { ++with; break; } if (with != 1) return false; for (const Half& h : out[0].h) from.push_back(h.e); for (int e : piece) if (std::count(from.begin(), from.end(), e) != 2) return false;
  Q.rings = std::move(out); S = std::move(R); return true; }
// a face of a sphere that no axis suits, a band or one close to a half: any half circle from pole to pole that keeps clear of its edges has its poles close beside them, where OCCT loses the edge (by 2.4 mm in a part). The poles
// go as far from the edges as they can, and the face has its seam
inline void sewBall(const Solid& S, Solid& T, int f, std::set<std::pair<const Solid*, int>>& done) { const Face& F = S.f[(size_t)f]; std::vector<std::vector<P3>> l; Box b; for (const Ring& r : F.rings) { std::vector<P3> q; for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; for (int i = 0; i < 48; ++i) { const double x = i / 48.0; q.push_back(e.c.eval(e.t0 + (e.t1 - e.t0) * (h.rev ? 1 - x : x))); b.add(q.back()); } } if (q.empty()) return; l.push_back(std::move(q)); }
  Surf s = F.s; Writer::Turns t; Frame away; if (!Writer::aim(s, l, t, &away)) return; const bool fresh = !done.count({&T, -1}); Solid R = fresh ? S : T; R.f[(size_t)f].s.f = away; for (const Vertex& v : S.v) b.add(v.p); b.add(s.f.o + P3{s.r, s.r, s.r}); b.add(s.f.o - P3{s.r, s.r, s.r}); if (!sewOne(R, f, b.size())) return; T = std::move(R); done.insert({&T, -1}); done.insert({&T, f}); }
inline const Solid& sewn(const Solid& S, Solid& T, std::set<std::pair<const Solid*, int>>& done) { double size = 0; for (size_t f = 0; f < S.f.size(); ++f) { const Surf& s = S.f[f].s; if (s.kind == Surf::Sphere) { sewBall(S, T, (int)f, done); continue; } if (s.kind != Surf::BSpline || s.closedU == s.closedV || S.f[f].rings.empty()) continue; if (!(size > 0)) { Box b; for (const Vertex& v : S.v) b.add(v.p); for (const P3& p : s.cp) b.add(p); size = b.size(); } if (done.count({&T, -1}) == 0) { bool d[4]; fvol::degenerateSides(s, 1e-9 * size + fvol::roundOff(s), d); if (!(s.closedU ? d[2] || d[3] : d[0] || d[1])) continue; if (&S != &T) T = S; done.insert({&T, -1}); } if (sewOne(T, (int)f, size)) done.insert({&T, (int)f}); } return done.count({&T, -1}) ? T : S; }
}  // namespace fout

inline std::string writeStepFast(const std::vector<Solid>& S, const WriteOptions& O = {}, WriteReport* rep = nullptr) { WriteReport R; fout::Writer W(O, R); std::vector<Solid> T(S.size()); std::vector<const Solid*> p; for (size_t i = 0; i < S.size(); ++i) p.push_back(&fout::sewn(fout::inPieces(fout::forReader(S[i], O, R, T[i]), T[i]), T[i], W.sewn)); std::string t = W.all(p); if (rep) *rep = R; return t; }
inline std::string writeStepFast(const Solid& S, const WriteOptions& O = {}, WriteReport* rep = nullptr) { WriteReport R; fout::Writer W(O, R); Solid T; std::string t = W.all({&fout::sewn(fout::inPieces(fout::forReader(S, O, R, T), T), T, W.sewn)}); if (rep) *rep = R; return t; }

}  // namespace fb
