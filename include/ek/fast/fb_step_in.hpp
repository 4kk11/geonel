// fast/fb_step_in.hpp — the text of a STEP file (AP203, AP214, AP242: ISO 10303-21) as solids of the fast engine.
//
//   readStepFast(text, options) -> one StepSolid for every solid of the file (or for every place of it in an assembly):
//                                  the fb::Solid, or why it could not be read
//   readSheetsFast(text, options) -> the shells of the SHELL_BASED_SURFACE_MODELs, one StepSolid each, in the order of the file
//                                  (open or closed; an edge of the rim has one face, volume is 0). None: an empty list, no error
//   solidsOfStepFast(text)      -> the solids alone; throws FastError where one cannot be read
//
// The topology is the file's own, the surfaces too. Edges that lie loose beside their surfaces (many files: 1e-5 to 1e-4
// of the size) are replaced by the curve of the two surfaces where that is clear (ReadOptions::tighten). How far a vertex or an edge is from what it
// should lie on is measured and becomes its tolerance (Vertex::tol, Edge::tol).
//   surfaces  plane, cylinder, cone, sphere, torus; B-splines of any kind; extruded and revolved ones: the analytic
//             surface where they are one, else the exact rational B-spline; offset ones of analytic surfaces. A
//             B-spline that is a plane, cylinder, cone, sphere or torus within 2e-9 of its size becomes that.
//   curves    line, circle, ellipse, parabola, hyperbola, B-splines, polylines; trimmed, surface, seam and
//             composite curves: what they stand for.
//   solids    MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS, FACETED_BREP, in the order of their numbers (as step.hpp).
//   units     The numbers stay the file's (Solid::unitInMetres says what one is). Angles become radians.
//   placed    ReadOptions::placed: every solid once for each place where the file uses it (assembly usages and mapped
//             items), moved there. false: once, where its own part has it.
//   mended    A shell that looks the wrong way, faces that disagree with their neighbours, a flag of a face against its
//             rings, an edge that is written once for each of its two faces, a line told backwards,
//             a hole of a plane face told as a second outer border (turnHoles).
// The text is not trusted: numbers must be finite, degrees and knots must fit, references may be missing, wrong or run
// in circles, and what is built is bounded (ReadOptions::most...). A bad entity costs the solids that use it.
#pragma once
#include "fb.hpp"
#include "fb_face.hpp"
#include "fb_fit.hpp"
#include "fb_volume.hpp"
#include <cstring>
#include <cfloat>
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <string_view>
#include <unordered_map>
#include <unordered_set>

namespace fb {

struct ReadOptions {
  bool placed = false;          // every place of an assembly
  bool recognise = true;        // B-splines that are analytic surfaces become them
  double tol = 1e-8;            // Solid::tol as a part of the size
  double tighten = 1e-7;        // an edge farther than this part of the size from one of its two surfaces: the curve of the two in its place, and the corner of three in the place of a vertex (0: never)
  double gapMost = 1e-2;        // an edge farther than this part of the size from its surface: the solid is not read
  size_t mostPoints = 30000000; // control points built for one file
  size_t mostSolids = 100000;   // solids after the placing
};
struct StepSolid { bool ok = false; std::string why; Solid s; int id = 0; std::string name; int fileFaces = 0; double volume = 0; double gap = 0, fileGap = 0; int mended = 0, tightened = 0; };  // gap: the largest tolerance measured, fileGap: before any edge was tightened

namespace fin {
using sv = std::string_view;
struct Bad { std::string m; };
[[noreturn]] inline void bad(const std::string& m) { throw Bad{m}; }

// ---- the text: records and their parameters, flat
struct Par { char t = '$'; double d = 0; int a = 0, b = 0; };  // n number, r reference (a), e enumeration and s string (a, b: where in the text), l list and y typed (a..b in File::p), $ and *
struct Rec { sv type; int a = 0, b = 0, next = -1; };
struct File { sv x; std::vector<Par> p; std::vector<Rec> r; std::vector<std::pair<int, int>> ents; std::vector<int> dense; std::unordered_map<int, int> sparse;
  int head(int id) const { if (!dense.empty()) return id >= 0 && (size_t)id < dense.size() ? dense[(size_t)id] : -1; auto i = sparse.find(id); return i == sparse.end() ? -1 : i->second; }
  const Rec* rec(int id, sv type) const { for (int i = head(id); i >= 0; i = r[(size_t)i].next) if (r[(size_t)i].type == type) return &r[(size_t)i]; return nullptr; }
  const Rec* first(int id) const { const int i = head(id); return i < 0 ? nullptr : &r[(size_t)i]; }
  Par arg(const Rec& q, int i) const { return i >= 0 && i < q.b - q.a ? p[(size_t)(q.a + i)] : Par(); }
  sv text(const Par& q) const { return (q.t == 'e' || q.t == 's') ? x.substr((size_t)q.a, (size_t)(q.b - q.a)) : sv(); } };

// m times ten to the ex, by long double and then rounded
inline double decimalLong(uint64_t m, int ex) {
  static const long double T[28] = {1e0L, 1e1L, 1e2L, 1e3L, 1e4L, 1e5L, 1e6L, 1e7L, 1e8L, 1e9L, 1e10L, 1e11L, 1e12L, 1e13L, 1e14L, 1e15L, 1e16L, 1e17L, 1e18L, 1e19L, 1e20L, 1e21L, 1e22L, 1e23L, 1e24L, 1e25L, 1e26L, 1e27L};
  long double r = (long double)m; if (m != 0) { if (ex >= 0 && ex < 28) r *= T[ex]; else if (ex < 0 && ex > -28) r /= T[-ex]; else r = r * powl(10.0L, (long double)ex); }
  return (double)r; }
// the same, to the last bit. Where long double is 113 bits made of whole numbers (WebAssembly: some 100 times as slow as double) it is done in double as far as that
// tells the result: a quotient or product of two numbers of 53 bits rounded to 106 bits or more first comes to the same (Figueroa; Roux 2014), and of a longer
// m the rest of the division is carried along, and what comes too near the middle between two doubles is left to long double
inline double decimal(uint64_t m, int ex) {
#if LDBL_MANT_DIG >= 108
  static const double T[23] = {1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};
  if (m <= (uint64_t)1 << 53) { if (ex == 0) return (double)m; if (ex > 0 && ex <= 22) return (double)m * T[ex]; if (ex < 0 && ex >= -22) return (double)m / T[-ex]; }
  else if (ex < 0 && ex >= -22) { const double h = (double)(m >> 11) * 2048, l = (double)(m & 2047), t = T[-ex], q = h / t; auto high = [](double x) { const double c = 134217729.0 * x; return c - (c - x); };
    const double p = q * t, qh = high(q), ql = q - qh, th = high(t), tl = t - th, off = ((qh * th - p) + qh * tl + ql * th) + ql * tl;  // (p + off is q t, exactly: Dekker)
    const double more = (((h - p) - off) + l) / t, r = q + more, left = (q - r) + more, eps = q * 1e-28; if (r + (left + eps) == r && r + (left - eps) == r) return r; }
#endif
  return decimalLong(m, ex); }

struct Parser { File& F; const char* c; const char* e; const char* b0; std::vector<Par> st;
  Parser(File& f) : F(f), c(f.x.data()), e(f.x.data() + f.x.size()), b0(f.x.data()) {}
  void skip() { while (c < e) { if ((unsigned char)*c <= ' ') ++c; else if (*c == '/' && c + 1 < e && c[1] == '*') { c += 2; while (c + 1 < e && !(c[0] == '*' && c[1] == '/')) ++c; c = std::min(e, c + 2); } else break; } }
  static bool digit(char q) { return q >= '0' && q <= '9'; }
  bool word(sv& w) { const char* s = c; while (c < e && ((*c >= 'A' && *c <= 'Z') || (*c >= 'a' && *c <= 'z') || digit(*c) || *c == '_' || *c == '-' || *c == '!')) ++c; w = sv(s, (size_t)(c - s)); return c > s; }
  bool integer(int& v) { long long n = 0; const char* s = c; while (c < e && digit(*c)) { n = n * 10 + (*c - '0'); if (n > 2000000000) return false; ++c; } v = (int)n; return c > s; }
  bool number(double& v) {
    const char* s = c; bool neg = false; if (c < e && (*c == '-' || *c == '+')) neg = *c++ == '-'; uint64_t m = 0; int ex = 0, nd = 0; bool any = false, cut = false;
    while (c < e && digit(*c)) { any = true; if (nd < 19) { m = m * 10 + (uint64_t)(*c - '0'); if (m) ++nd; } else { ++ex; cut = true; } ++c; }
    if (c < e && *c == '.') { ++c; while (c < e && digit(*c)) { any = true; if (nd < 19) { m = m * 10 + (uint64_t)(*c - '0'); if (m) ++nd; --ex; } else cut = true; ++c; } }
    if (!any) return false; (void)cut;
    if (c < e && (*c == 'E' || *c == 'e' || *c == 'D' || *c == 'd')) { const char* k = c++; bool en = false; if (c < e && (*c == '-' || *c == '+')) en = *c++ == '-'; int q = 0; if (c < e && digit(*c)) { while (c < e && digit(*c)) { if (q < 100000) q = q * 10 + (*c - '0'); ++c; } ex += en ? -q : q; } else c = k; }
    v = decimal(m, ex); if (neg) v = -v; return c > s; }
  bool string(Par& q) { ++c; q.t = 's'; q.a = (int)(c - b0); for (;;) { while (c < e && *c != '\'') ++c; if (c >= e) return false; if (c + 1 < e && c[1] == '\'') { c += 2; continue; } break; } q.b = (int)(c - b0); ++c; return true; }
  bool list(Par& q, int depth) {  // after the opening bracket
    const size_t base = st.size(); q.t = q.t == 'y' ? 'y' : 'l'; skip(); if (c < e && *c == ')') { ++c; q.a = q.b = (int)F.p.size(); return true; }
    for (;;) { Par v; if (!value(v, depth + 1)) { st.resize(base); return false; } st.push_back(v); skip(); if (c >= e) { st.resize(base); return false; } if (*c == ',') { ++c; continue; } if (*c == ')') { ++c; break; } st.resize(base); return false; }
    q.a = (int)F.p.size(); F.p.insert(F.p.end(), st.begin() + (long long)base, st.end()); q.b = (int)F.p.size(); st.resize(base); return true; }
  bool value(Par& q, int depth) {
    if (depth > 24) return false; skip(); if (c >= e) return false; const char h = *c;
    if (h == '#') { ++c; q.t = 'r'; return integer(q.a); }
    if (h == '(') { ++c; return list(q, depth); }
    if (h == '\'') return string(q);
    if (h == '$' || h == '*') { q.t = h; ++c; return true; }
    if (h == '.' && c + 1 < e && !digit(c[1])) { ++c; q.t = 'e'; q.a = (int)(c - b0); while (c < e && *c != '.' && *c != ',' && *c != ')') ++c; q.b = (int)(c - b0); if (c < e && *c == '.') ++c; return true; }
    if (h == '"') { ++c; while (c < e && *c != '"') ++c; if (c < e) ++c; q.t = '$'; return true; }
    if (digit(h) || h == '-' || h == '+' || h == '.') { q.t = 'n'; return number(q.d); }
    sv w; if (!word(w)) return false; skip(); if (c < e && *c == '(') { ++c; q.t = 'y'; return list(q, depth); } q.t = '$'; return true; }
  bool record(Rec& q) { sv w; skip(); if (!word(w)) return false; q.type = w; skip(); if (c >= e || *c != '(') return false; ++c; Par l; if (!list(l, 0)) return false; q.a = l.a; q.b = l.b; return true; }
  void toEnd() { while (c < e && *c != ';') { if (*c == '\'') { Par q; if (!string(q)) { c = e; return; } } else ++c; } if (c < e) ++c; }
  void run() {
    const size_t at = F.x.find("DATA"); if (at == sv::npos) bad("no DATA section"); c = b0 + at; toEnd(); F.p.reserve(F.x.size() / 12); F.r.reserve(F.x.size() / 60); int top = 0; std::vector<sv> text;
    for (;;) { skip(); if (c >= e) break; if (*c != '#') { toEnd(); continue; }
      ++c; int id = 0; if (!integer(id)) { toEnd(); continue; } skip(); if (c >= e || *c != '=') { toEnd(); continue; } ++c; skip(); if (c >= e) break;
      const int h = (int)F.r.size(); bool ok = true; const char* from = c;
      if (*c == '(') { ++c; int last = -1; for (;;) { skip(); if (c < e && *c == ')') { ++c; break; } Rec q; if (!record(q)) { ok = false; break; } F.r.push_back(q); if (last >= 0) F.r[(size_t)last].next = (int)F.r.size() - 1; last = (int)F.r.size() - 1; } if (last < 0) ok = false; }
      else { Rec q; ok = record(q); if (ok) F.r.push_back(q); }
      if (!ok) { F.r.resize((size_t)h); st.clear(); toEnd(); continue; }
      F.ents.push_back({id, h}); text.push_back(sv(from, (size_t)(c - from))); top = std::max(top, id); toEnd(); }
    bool rising = true; for (size_t i = 1; i < F.ents.size() && rising; ++i) rising = F.ents[i - 1].first < F.ents[i].first; if (!rising) {  // (as most files are: every number once, one after the other)
    std::vector<size_t> o(F.ents.size()); for (size_t i = 0; i < o.size(); ++i) o[i] = i; std::stable_sort(o.begin(), o.end(), [&](size_t a, size_t b) { return F.ents[a].first < F.ents[b].first; });
    { std::vector<std::pair<int, int>> E(o.size()); std::vector<sv> T(o.size()); for (size_t i = 0; i < o.size(); ++i) { E[i] = F.ents[o[i]]; T[i] = text[o[i]]; } F.ents.swap(E); text.swap(T); }
    // a number given to two records: neither is taken, what refers to it is not read (the first was taken, and a solid that is not sound was read).
    // The same record written twice (the same but for spaces) is one
    auto same = [](sv a, sv b) { size_t i = 0, j = 0; for (;;) { while (i < a.size() && std::isspace((unsigned char)a[i])) ++i; while (j < b.size() && std::isspace((unsigned char)b[j])) ++j; if (i == a.size() || j == b.size()) return i == a.size() && j == b.size(); if (a[i++] != b[j++]) return false; } };
    { size_t k = 0; for (size_t i = 0; i < F.ents.size();) { size_t j = i + 1; bool one = true; while (j < F.ents.size() && F.ents[j].first == F.ents[i].first) { one = one && same(text[i], text[j]); ++j; } if (one) F.ents[k++] = F.ents[i]; i = j; } F.ents.resize(k); } }
    if ((size_t)top < 16 * F.ents.size() + 1000000) { F.dense.assign((size_t)top + 1, -1); for (const auto& q : F.ents) F.dense[(size_t)q.first] = q.second; } else for (const auto& q : F.ents) F.sparse[q.first] = q.second; }
};

// ---- B-splines made of other things
struct Spline { Knots k; std::vector<P3> cp; std::vector<double> w; };
inline Spline fullTurn(const P3& c, const P3& x, const P3& y) {  // c + cos x + sin y, once round
  static const int X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}; Spline s; s.k.deg = 2; const double q = 0.5 * PI; s.k.t = {0, 0, 0, q, q, 2 * q, 2 * q, 3 * q, 3 * q, 4 * q, 4 * q, 4 * q};
  for (int i = 0; i < 9; ++i) { s.cp.push_back(c + x * X[i] + y * Y[i]); s.w.push_back(i % 2 ? std::sqrt(0.5) : 1); } return s; }
inline bool closedCurve(const Curve& c, double eps) { return c.kind == Curve::BSpline && dist(c.eval(c.k.lo()), c.eval(c.k.hi())) <= eps; }
// the curve clamped to its range: the ends of the knots written deg + 1 times (Boehm)
inline void insertKnot(Spline& s, double u, int times) {
  for (; times > 0; --times) { const int p = s.k.deg, n = s.k.count(); int k = -1; for (int i = 0; i + 1 < (int)s.k.t.size(); ++i) if (s.k.t[(size_t)i] <= u && u < s.k.t[(size_t)i + 1]) k = i; if (k < 0) return;
    std::vector<std::array<double, 4>> h((size_t)n), q((size_t)n + 1); for (int i = 0; i < n; ++i) { const double w = s.w.empty() ? 1 : s.w[(size_t)i]; const P3 a = s.cp[(size_t)i] * w; h[(size_t)i] = {a.x, a.y, a.z, w}; }
    for (int i = 0; i <= n; ++i) { double a = i <= k - p ? 1 : i > k ? 0 : (u - s.k.t[(size_t)i]) / (s.k.t[(size_t)(i + p)] - s.k.t[(size_t)i]); for (int c = 0; c < 4; ++c) q[(size_t)i][(size_t)c] = (i < n ? a * h[(size_t)i][(size_t)c] : 0) + (i > 0 ? (1 - a) * h[(size_t)i - 1][(size_t)c] : 0); }
    s.k.t.insert(s.k.t.begin() + k + 1, u); s.cp.resize((size_t)n + 1); if (!s.w.empty()) s.w.resize((size_t)n + 1);
    for (int i = 0; i <= n; ++i) { const double w = q[(size_t)i][3]; s.cp[(size_t)i] = P3{q[(size_t)i][0], q[(size_t)i][1], q[(size_t)i][2]} * (1 / w); if (!s.w.empty()) s.w[(size_t)i] = w; } } }
inline void clampEnds(Spline& s) {
  const int p = s.k.deg; const double a = s.k.lo(), b = s.k.hi(); int ma = 0, mb = 0; for (double t : s.k.t) { if (t == a) ++ma; if (t == b) ++mb; } if (ma >= p + 1 && mb >= p + 1) return;
  if (ma < p) insertKnot(s, a, p - ma);
  if (mb < p) insertKnot(s, b, p - mb);
  // (now a and b stand p times or more: cut to them)
  size_t i = 0; while (s.k.t[i] != a) ++i; size_t ia = i; while (i < s.k.t.size() && s.k.t[i] == a) ++i; const size_t la = i - 1; size_t fb_ = i; while (s.k.t[fb_] != b) ++fb_;
  const size_t c0 = la - (size_t)p, c1 = fb_ - 1; (void)ia; std::vector<double> t((size_t)p + 1, a); for (size_t j = la + 1; j < fb_; ++j) t.push_back(s.k.t[j]); for (int j = 0; j <= p; ++j) t.push_back(b);
  if (c1 >= s.cp.size() || c0 > c1) return; s.cp = std::vector<P3>(s.cp.begin() + (long long)c0, s.cp.begin() + (long long)c1 + 1); if (!s.w.empty()) s.w = std::vector<double>(s.w.begin() + (long long)c0, s.w.begin() + (long long)c1 + 1); s.k.t = t; }
// Two double knots as near as the last digit (00000472), or one too many: the piece between them has no length. Where the points on both sides are one, one is left out
inline void mendKnots(Curve& c) {
  const int p = c.k.deg; const double w = 1e-12 * (c.k.hi() - c.k.lo()); double size = 0; for (const P3& q : c.cp) size = std::max(size, dist(q, c.cp[0]));
  for (int i = 1; i + p < (int)c.k.t.size() && i < c.k.count(); ++i) { std::vector<double>& t = c.k.t; const size_t z = (size_t)i; if (!(t[z] > c.k.lo() + w && t[z + (size_t)p] < c.k.hi() - w && t[z + (size_t)p] - t[z] <= w) || dist(c.cp[z - 1], c.cp[z]) > 1e-9 * size) continue;
    if (!c.w.empty()) { if (std::fabs(c.w[z] - c.w[z - 1]) > 1e-9 * std::fabs(c.w[z])) continue; c.w.erase(c.w.begin() + i); } c.cp.erase(c.cp.begin() + i); const double x = t[z]; t.erase(t.begin() + i); for (size_t k = z; k < z + (size_t)p; ++k) t[k] = x; --i; } }
inline Curve twiceRound(const Curve& c) {  // a closed B-spline curve, run two times
  Spline s{c.k, c.cp, c.w}; clampEnds(s); const double T = s.k.hi() - s.k.lo(); Curve r; r.kind = Curve::BSpline; r.k.deg = s.k.deg; r.cp = s.cp; r.w = s.w; const int p = s.k.deg;
  r.k.t.assign(s.k.t.begin(), s.k.t.end() - 1); for (size_t i = (size_t)p + 1; i < s.k.t.size(); ++i) r.k.t.push_back(s.k.t[i] + T);
  const double q = s.w.empty() ? 1 : s.w.back() / s.w.front(); for (size_t i = 1; i < s.cp.size(); ++i) { r.cp.push_back(s.cp[i]); if (!s.w.empty()) r.w.push_back(s.w[i] * q); } return r; }

// the parameter of the point of the curve nearest to p
inline double nearestOnSpline(const Curve& c, const P3& p) {
  const double lo = c.k.lo(), hi = c.k.hi(); std::vector<double> g = Surf::grid(c.k); std::vector<double> d(g.size()); for (size_t i = 0; i < g.size(); ++i) { const P3 e = c.eval(g[i]) - p; d[i] = dot(e, e); }
  std::vector<size_t> o; for (size_t i = 0; i < g.size(); ++i) if ((i == 0 || d[i] <= d[i - 1]) && (i + 1 == g.size() || d[i] <= d[i + 1])) o.push_back(i);
  std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return d[a] < d[b]; }); if (o.size() > 5) o.resize(5); double best = lo, bd = 1e300;
  for (size_t i : o) { double a = g[i ? i - 1 : 0], b = g[std::min(i + 1, g.size() - 1)], t = g[i]; auto f = [&](double x) { P3 D; const P3 e = c.eval(x, &D) - p; return dot(e, D); };
    // (the root of (C - p) . C' between the neighbours: secant steps kept in the bracket)
    double fa = f(a), fb = f(b); if (fa >= 0) t = a; else if (fb <= 0) t = b; else for (int it = 0; it < 60 && b - a > 1e-15 * (hi - lo); ++it) { const double ft = f(t); if (ft < 0) { a = t; fa = ft; } else { b = t; fb = ft; } if (ft == 0) break; double n = a - fa * (b - a) / (fb - fa); if (it % 3 == 2 || !(n > a && n < b)) n = 0.5 * (a + b); if (std::fabs(n - t) <= 1e-16 * (hi - lo)) break; t = n; }
    for (double x : {t, g[i]}) { const double q = dist(c.eval(x), p); if (q < bd) { bd = q; best = x; } } }
  for (double x : {lo, hi}) if (dist(c.eval(x), p) <= bd * (1 + 1e-12)) { bd = dist(c.eval(x), p); best = x; }
  return best; }

// ---- small linear algebra
// symmetric: the eigenvalues to the diagonal of A, the vectors to the columns of V (Jacobi). one (N = 3): only the largest value and its column are asked for, and they come out to the last bit as they
// would without it: what is left of the turns would only stir the other two, where they are rounding all of them.
//   A turn is told by the entry above the diagonal, h: t = h / (the difference), and moves an entry a of that column by t at most; a stays a where that is less than half its last place. The h of
//   the turns to come is no larger. A turn of the other two keeps the length of the two entries that couple them to it: both stand above the diagonal where the largest is the first or the
//   last. Where it is the one between, each is mixed with one from below, where rounding of 1e-17 stays for good: as much of that comes in as the other two are turned. They
//   turn less each time only if they stand nearly free of one another already, below the diagonal too (else they may go on turning for good: 41 of 20,000,000 were off by a last place)
template <int N> inline void eigen(double A[N][N], double V[N][N], bool one = false) {
  for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) V[i][j] = i == j;
  double wasA[N][N], wasV[N][N];  // (rounding mostly keeps `off` above the bound. A turn that changes nothing any more is the last: all after it would do the same)
  for (int sw = 0; sw < 60; ++sw) { double off = 0, di = 0; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) (i == j ? di : off) += A[i][j] * A[i][j]; if (off <= 1e-34 * di || off == 0) break;
    if (one && N == 3) { int k = 0; for (int i = 1; i < N; ++i) if (A[i][i] > A[k][k]) k = i; const int p = k == 0 ? 1 : 0, q = k == 2 ? 1 : 2; const double top = A[k][k], a = std::min({std::fabs(V[0][k]), std::fabs(V[1][k]), std::fabs(V[2][k])}); double h = std::fabs(A[std::min(p, k)][std::max(p, k)]) + std::fabs(A[std::min(q, k)][std::max(q, k)]); bool still = std::fabs(A[p][p]) < 1e-3 * top && std::fabs(A[q][q]) < 1e-3 * top;
      if (k == 1) { const double w = std::fabs(A[p][p] - A[q][q]), g = std::fabs(A[p][q]), low = std::fabs(A[1][0]) + std::fabs(A[2][1]), more = h / top * (low + h); still = still && w > 0 && g + std::fabs(A[q][p]) + 4 * more < 1e-3 * w; if (still) h += 4 * (g + more) / w * low; } if (still && h <= 6e-18 * a * top) break; }
    std::memcpy(wasA, A, sizeof wasA); std::memcpy(wasV, V, sizeof wasV);
    for (int p = 0; p < N; ++p) for (int q = p + 1; q < N; ++q) { if (A[p][q] == 0) continue; const double th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = (th >= 0 ? 1 : -1) / (std::fabs(th) + std::sqrt(th * th + 1)), c = 1 / std::sqrt(t * t + 1), s = t * c;
      for (int k = 0; k < N; ++k) { const double a = A[k][p], b = A[k][q]; A[k][p] = c * a - s * b; A[k][q] = s * a + c * b; } for (int k = 0; k < N; ++k) { const double a = A[p][k], b = A[q][k]; A[p][k] = c * a - s * b; A[q][k] = s * a + c * b; } for (int k = 0; k < N; ++k) { const double a = V[k][p], b = V[k][q]; V[k][p] = c * a - s * b; V[k][q] = s * a + c * b; } }
    if (std::memcmp(wasA, A, sizeof wasA) == 0 && std::memcmp(wasV, V, sizeof wasV) == 0) break; } }
// is every eigenvalue of the symmetric A surely more than least: A - least I has square roots all the way down (Cholesky), with a margin far above its rounding
template <int N> inline bool allMore(const double (&A)[N][N], double least) { double tr = 0, L[N][N]; for (int i = 0; i < N; ++i) tr += A[i][i]; const double by = least + 1e-13 * tr; if (!(tr > 0)) return false;
  for (int i = 0; i < N; ++i) for (int j = 0; j <= i; ++j) { double x = A[i][j] - (i == j ? by : 0); for (int k = 0; k < j; ++k) x -= L[i][k] * L[j][k]; if (i == j) { if (!(x > 1e-14 * tr)) return false; L[i][i] = std::sqrt(x); } else L[i][j] = x / L[j][j]; } return true; }
inline P3 anyPerp(const P3& z) { const double x = std::fabs(z.x), y = std::fabs(z.y), w = std::fabs(z.z); return unit(cross(z, x <= y && x <= w ? P3{1, 0, 0} : y <= w ? P3{0, 1, 0} : P3{0, 0, 1})); }
inline Frame frameOf(const P3& o, P3 z, const P3* x = nullptr) { Frame f; f.o = o; f.z = norm(z) > 0 ? unit(z) : P3{0, 0, 1}; P3 a = x ? *x - f.z * dot(*x, f.z) : P3{}; f.x = norm(a) > 1e-9 * (x ? norm(*x) : 1) && norm(a) > 0 ? unit(a) : anyPerp(f.z); f.y = cross(f.z, f.x); return f; }

// a B-spline surface that is an analytic one: that one. neg: its normal is the other way
inline bool recognise(const Surf& s, Surf& out, bool& neg) {
  Box b; for (const P3& p : s.cp) b.add(p); const double size = b.size(), eps = 2e-9 * size; if (!(size > 0)) return false;
  std::vector<double> gu, gv; auto params = [](const Knots& k, std::vector<double>& g) { int n = 0; for (int i = k.deg; i < k.count(); ++i) if (k.t[(size_t)i + 1] > k.t[(size_t)i]) ++n; const int m = n >= 12 ? 1 : n >= 5 ? 2 : n >= 3 ? 3 : 5; for (int i = k.deg; i < k.count(); ++i) { const double a = k.t[(size_t)i], d = k.t[(size_t)i + 1] - a; if (d > 0) for (int j = 0; j < m; ++j) g.push_back(a + d * (j + 0.37) / m); } while (g.size() > 48) { std::vector<double> h; for (size_t i = 0; i < g.size(); i += 2) h.push_back(g[i]); g.swap(h); } };
  params(s.ku, gu); params(s.kv, gv);
  auto take = [&](Surf& a) { // every sample on it, its normal along the surface's, one way throughout
    int way = 0; for (double u : gu) for (double v : gv) { P3 d[2]; const P3 p = s.evalB1(u, v, d); if (!(std::fabs(a.side(p)) <= eps)) return false; const P3 n = cross(d[0], d[1]); if (norm(n) <= 1e-9 * norm(d[0]) * norm(d[1])) continue; const UV q = a.nearest(p); const double c = dot(unit(n), a.normal(q.u, q.v)); if (std::fabs(c) < 1 - 1e-5) return false; const int w = c > 0 ? 1 : -1; if (way && w != way) return false; way = w; }
    if (!way) return false; for (int i = 0; i <= 1; ++i) for (int j = 0; j <= 1; ++j) if (!(std::fabs(a.side(s.evalB(i ? s.ku.hi() : s.ku.lo(), j ? s.kv.hi() : s.kv.lo(), nullptr))) <= eps)) return false;
    neg = way < 0; out = a; return true; };
  struct S { P3 p, n; }; std::vector<S> q; for (double u : gu) for (double v : gv) { P3 d[2]; const P3 p = s.evalB1(u, v, d), n = cross(d[0], d[1]); if (norm(n) > 1e-9 * norm(d[0]) * norm(d[1])) q.push_back({p, unit(n)}); } if (q.size() < 6) return false;
  const P3 c0 = (b.lo + b.hi) * 0.5; const double inv = 1 / size;
  { bool flat = true; const P3 n = q[0].n; for (const P3& p : s.cp) if (std::fabs(dot(p - q[0].p, n)) > eps) { flat = false; break; } if (flat) { Surf a; a.f = frameOf(q[0].p, n); if (take(a)) return true; } }
  { // sphere: p - rho n = c (four unknowns, by least squares, about the means)
    P3 mp, mn; for (const S& x : q) { mp = mp + x.p; mn = mn + x.n; } mp = mp * (1.0 / (double)q.size()); mn = mn * (1.0 / (double)q.size()); double a = 0, d = 0; for (const S& x : q) { a += dot(x.p - mp, x.n - mn); d += dot(x.n - mn, x.n - mn); }
    if (d > 1e-12 * (double)q.size()) { const double r = a / d; Surf t; t.kind = Surf::Sphere; t.r = std::fabs(r); t.f.o = mp - mn * r; if (t.r > 1e-6 * size && t.r < 1e4 * size && take(t)) return true; } }
  { // cylinder, cone: the normals lie on a plane; its direction is the axis
    P3 mn; for (const S& x : q) mn = mn + x.n; mn = mn * (1.0 / (double)q.size()); double A[3][3] = {}, V[3][3]; for (const S& x : q) { const P3 e = x.n - mn; const double w[3] = {e.x, e.y, e.z}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[i][j] += w[i] * w[j]; } eigen<3>(A, V); int k = 0; for (int i = 1; i < 3; ++i) if (A[i][i] < A[k][k]) k = i; const double tr = A[0][0] + A[1][1] + A[2][2]; double mid = tr; for (int i = 0; i < 3; ++i) if (i != k) mid = std::min(mid, A[i][i]);
    if (A[k][k] <= 1e-12 * tr && mid > 1e-10 * tr && tr > 1e-12) { P3 ax{V[0][k], V[1][k], V[2][k]}; double h = dot(mn, ax); if (h < 0) { ax = ax * -1; h = -h; }
      if (h < 1e-7) { // cylinder: in the plane across the axis p = c + r n
        P3 mp, m2; for (const S& x : q) { mp = mp + (x.p - ax * dot(x.p - c0, ax)); m2 = m2 + x.n; } mp = mp * (1.0 / (double)q.size()); m2 = m2 * (1.0 / (double)q.size()); double a = 0, d = 0; for (const S& x : q) { const P3 pp = x.p - ax * dot(x.p - c0, ax) - mp, nn = x.n - m2; a += dot(pp, nn); d += dot(nn, nn); }
        const double r = a / d; Surf t; t.kind = Surf::Cylinder; t.r = std::fabs(r); t.f = frameOf(mp - m2 * r, ax); if (t.r < 1e4 * size && take(t)) return true; }
      else if (h < 1 - 1e-9) { // cone: n . (p - apex) = 0
        double N[3][4] = {}; for (const S& x : q) { const double w[3] = {x.n.x, x.n.y, x.n.z}, r = dot(x.n, x.p - c0); for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) N[i][j] += w[i] * w[j]; N[i][3] += w[i] * r; } } bool ok = true;
        for (int c = 0; c < 3 && ok; ++c) { int pv = c; for (int i = c + 1; i < 3; ++i) if (std::fabs(N[i][c]) > std::fabs(N[pv][c])) pv = i; if (std::fabs(N[pv][c]) < 1e-13 * (double)q.size()) { ok = false; break; } if (pv != c) for (int j = 0; j < 4; ++j) std::swap(N[pv][j], N[c][j]); for (int i = 0; i < 3; ++i) if (i != c) { const double f = N[i][c] / N[c][c]; for (int j = c; j < 4; ++j) N[i][j] -= f * N[c][j]; } }
        if (ok) { const P3 apex = c0 + P3{N[0][3] / N[0][0], N[1][3] / N[1][1], N[2][3] / N[2][2]}; P3 mp; for (const S& x : q) mp = mp + x.p; mp = mp * (1.0 / (double)q.size()); if (dot(mp - apex, ax) < 0) ax = ax * -1; const double ang = std::asin(std::min(1.0, h)), z = dot(mp - apex, ax); Surf t; t.kind = Surf::Cone; t.r2 = ang; t.r = z * std::tan(ang); t.f = frameOf(apex + ax * z, ax); if (z > 0 && z < 1e4 * size && take(t)) return true; } } } }
  { // torus: every normal line meets the axis: a . (p x n) + m . n = 0
    double A[6][6] = {}, V[6][6]; for (const S& x : q) { const P3 r = cross((x.p - c0) * inv, x.n); const double w[6] = {r.x, r.y, r.z, x.n.x, x.n.y, x.n.z}; for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) A[i][j] += w[i] * w[j]; } double all = 0; for (int i = 0; i < 6; ++i) all += A[i][i]; if (allMore(A, 1e-12 * all)) return false; eigen<6>(A, V); int k = 0; double tr = 0; for (int i = 0; i < 6; ++i) { tr += A[i][i]; if (A[i][i] < A[k][k]) k = i; }
    if (A[k][k] <= 1e-12 * tr) { P3 a{V[0][k], V[1][k], V[2][k]}, m{V[3][k], V[4][k], V[5][k]}; const double l = norm(a); if (l > 1e-4) { a = a * (1 / l); m = m * (1 / l); const P3 o = c0 + cross(a, m) * size;  // (the line through o along a has the moment o x a = m)
        double sh = 0, sz = 0, snh = 0, snz = 0; struct T { double h, z, nh, nz; }; std::vector<T> t; bool ok = true; for (const S& x : q) { const P3 d = x.p - o; const double z = dot(d, a); const P3 rr = d - a * z; const double h = norm(rr); if (h < 1e-9 * size) { ok = false; break; } t.push_back({h, z, dot(x.n, rr) / h, dot(x.n, a)}); sh += h; sz += z; snh += t.back().nh; snz += t.back().nz; }
        if (ok) { const double n = (double)t.size(); sh /= n; sz /= n; snh /= n; snz /= n; double p = 0, d = 0; for (const T& x : t) { p += (x.h - sh) * (x.nh - snh) + (x.z - sz) * (x.nz - snz); d += (x.nh - snh) * (x.nh - snh) + (x.nz - snz) * (x.nz - snz); } if (d > 1e-12 * n) { const double r = p / d; Surf y; y.kind = Surf::Torus; y.r2 = std::fabs(r); y.r = sh - r * snh; y.f = frameOf(o + a * (sz - r * snz), a); if (y.r > y.r2 && y.r < 1e4 * size && take(y)) return true; } } } } }
  return false; }

inline void findClosed(Surf& s, double eps) {
  s.closedU = s.closedV = false; auto same = [&](bool u) { double far = 0; const Knots& K = u ? s.kv : s.ku; P3 first, last; for (int i = 0; i <= 12; ++i) { const double t = K.lo() + (K.hi() - K.lo()) * i / 12.0; const P3 a = u ? s.evalB(s.ku.lo(), t, nullptr) : s.evalB(t, s.kv.lo(), nullptr), b = u ? s.evalB(s.ku.hi(), t, nullptr) : s.evalB(t, s.kv.hi(), nullptr); if (dist(a, b) > eps) return false; if (!i) first = a; far = std::max(far, dist(first, a)); }
    if (far <= eps) return false; double mid = 0; const Knots& O = u ? s.ku : s.kv;
    // (across, at the middle and then at the twelfths along the seam: a loft whose middle section is a circle of 2e-7 was not closed, and its read volume was 16.76 for 10.05)
    for (int j = 0; j <= 12 && !(mid > 10 * eps); ++j) { const double t = j == 0 ? 0.5 * (K.lo() + K.hi()) : K.lo() + (K.hi() - K.lo()) * j / 12.0; last = u ? s.evalB(O.lo(), t, nullptr) : s.evalB(t, O.lo(), nullptr); for (int i = 1; i < 4; ++i) { const double x = O.lo() + (O.hi() - O.lo()) * i / 4.0; mid = std::max(mid, dist(last, u ? s.evalB(x, t, nullptr) : s.evalB(t, x, nullptr))); } } return mid > 10 * eps; };
  const bool a = same(true), b = same(false); s.closedU = a; s.closedV = b; }

// the surface at the distance d along the own normal of a B-spline surface: a polynomial of degree 7 a piece, through
// points of the exact one (Chebyshev - Lobatto; neighbours share the points of their common side), pieces halved until
// it is within eps between them
inline Surf offsetSpline(const Surf& b, double d, double eps, size_t most) {
  constexpr int D = 7; double x[D + 1], M[D + 1][D + 1]; for (int i = 0; i <= D; ++i) x[i] = 0.5 * (1 - std::cos(PI * i / D));
  { double A[D + 1][2 * (D + 1)] = {}; for (int i = 0; i <= D; ++i) { double c = 1; for (int j = 0; j <= D; ++j) { A[i][j] = c * std::pow(x[i], j) * std::pow(1 - x[i], D - j); c = c * (D - j) / (j + 1); } A[i][D + 1 + i] = 1; }  // (Bernstein polynomials at the points, inverted)
    for (int c = 0; c <= D; ++c) { int pv = c; for (int i = c + 1; i <= D; ++i) if (std::fabs(A[i][c]) > std::fabs(A[pv][c])) pv = i; if (pv != c) for (int j = 0; j < 2 * (D + 1); ++j) std::swap(A[pv][j], A[c][j]); const double q = 1 / A[c][c]; for (int j = 0; j < 2 * (D + 1); ++j) A[c][j] *= q; for (int i = 0; i <= D; ++i) if (i != c) { const double f = A[i][c]; for (int j = 0; j < 2 * (D + 1); ++j) A[i][j] -= f * A[c][j]; } }
    for (int i = 0; i <= D; ++i) for (int j = 0; j <= D; ++j) M[i][j] = A[i][D + 1 + j]; }
  // (at a pole one derivative is nothing but round-off, and so would be the normal: there it is told by how that derivative grows on the way in)
  const double wu = b.ku.hi() - b.ku.lo(), wv = b.kv.hi() - b.kv.lo();
  auto at = [&](double u, double v) { P3 q[5]; const P3 p = b.evalB(u, v, q); const double lu = norm(q[0]) * wu, lv = norm(q[1]) * wv; P3 n; if (lv < 1e-11 * lu) n = cross(q[0], q[3]) * (u - b.ku.lo() < b.ku.hi() - u ? 1.0 : -1.0); else if (lu < 1e-11 * lv) n = cross(q[3], q[1]) * (v - b.kv.lo() < b.kv.hi() - v ? 1.0 : -1.0); else return p + b.normal(u, v) * d;
    return p + (norm(n) > 0 ? unit(n) : b.normal(u, v)) * d; };
  auto breaks = [](const Knots& k) { std::vector<double> t; for (int i = k.deg; i <= k.count(); ++i) if (t.empty() || k.t[(size_t)i] > t.back()) t.push_back(k.t[(size_t)i]); return t; };
  std::vector<double> tu = breaks(b.ku), tv = breaks(b.kv); Surf s; s.kind = Surf::BSpline; s.ku.deg = s.kv.deg = D;
  for (int round = 0;; ++round) { const size_t mu = tu.size() - 1, mv = tv.size() - 1, nu = D * mu + 1, nv = D * mv + 1; if (nu * nv > most) bad("an offset of a free-form surface that takes too many points"); std::vector<P3> g(nu * nv); s.cp.assign(nu * nv, P3{});
    auto par = [&](const std::vector<double>& t, size_t i) { const size_t k = std::min(i / D, t.size() - 2); const size_t r = i - k * D; return r == D ? t[k + 1] : t[k] + (t[k + 1] - t[k]) * x[r]; };
    for (size_t i = 0; i < nu; ++i) for (size_t j = 0; j < nv; ++j) g[i * nv + j] = at(par(tu, i), par(tv, j));
    for (size_t a = 0; a < mu; ++a) for (size_t c = 0; c < mv; ++c) for (int i = 0; i <= D; ++i) for (int j = 0; j <= D; ++j) { P3 q; for (int k = 0; k <= D; ++k) for (int l = 0; l <= D; ++l) q = q + g[(a * D + (size_t)k) * nv + c * D + (size_t)l] * (M[i][k] * M[j][l]); s.cp[(a * D + (size_t)i) * nv + c * D + (size_t)j] = q; }
    auto kn = [](const std::vector<double>& t) { std::vector<double> k; k.push_back(t[0]); for (double q : t) k.insert(k.end(), (size_t)D, q); k.push_back(t.back()); return k; }; s.ku.t = kn(tu); s.kv.t = kn(tv);
    std::vector<char> hu(mu, 0), hv(mv, 0); bool any = false; for (size_t a = 0; a < mu; ++a) for (size_t c = 0; c < mv; ++c) { const double um = tu[a] + 0.46 * (tu[a + 1] - tu[a]), vm = tv[c] + 0.46 * (tv[c + 1] - tv[c]); if (dist(s.evalB(um, vm, nullptr), at(um, vm)) <= eps) continue; any = true; if (dist(s.evalB(um, tv[c], nullptr), at(um, tv[c])) > 0.3 * eps) hu[a] = 1; if (dist(s.evalB(tu[a], vm, nullptr), at(tu[a], vm)) > 0.3 * eps) hv[c] = 1; if (!hu[a] && !hv[c]) hu[a] = hv[c] = 1; }
    if (!any || round >= 6) return s; auto cut = [](std::vector<double>& t, const std::vector<char>& h) { std::vector<double> r; for (size_t i = 0; i + 1 < t.size(); ++i) { r.push_back(t[i]); if (h[i]) r.push_back(0.5 * (t[i] + t[i + 1])); } r.push_back(t.back()); t.swap(r); }; cut(tu, hu); cut(tv, hv); } }

// ---- a rigid move with a scale (the unit of a part in the unit of what it stands in)
struct Move { P3 x{1, 0, 0}, y{0, 1, 0}, z{0, 0, 1}, o; double k = 1;
  P3 dir(const P3& d) const { return x * d.x + y * d.y + z * d.z; } P3 at(const P3& p) const { return o + dir(p) * k; }
  void frame(Frame& f) const { f.o = at(f.o); f.x = dir(f.x); f.y = dir(f.y); f.z = dir(f.z); }
  void surf(Surf& s) const { frame(s.f); s.r *= k; if (s.kind == Surf::Torus) s.r2 *= k; for (P3& p : s.cp) p = at(p); }
  void solid(Solid& s) const { for (Vertex& v : s.v) { v.p = at(v.p); v.tol *= k; } for (Edge& e : s.e) { e.tol *= k; Curve& c = e.c; if (c.kind == Curve::Line) { e.t0 *= k; e.t1 *= k; } frame(c.f); c.r *= k; c.r2 *= k; for (P3& p : c.cp) p = at(p); for (P3& p : c.pts) p = at(p); if (c.kind == Curve::Chain) { surf(c.sa); surf(c.sb); } } for (Face& f : s.f) surf(f.s); s.tol *= k; } };
inline Move then(const Move& a, const Move& b) { Move r; r.x = a.dir(b.x); r.y = a.dir(b.y); r.z = a.dir(b.z); r.k = a.k * b.k; r.o = a.at(b.o); return r; }  // a after b
inline Move ofFrame(const Frame& f) { Move m; m.x = f.x; m.y = f.y; m.z = f.z; m.o = f.o; return m; }
inline Move inverse(const Move& a) { Move r; r.x = {a.x.x, a.y.x, a.z.x}; r.y = {a.x.y, a.y.y, a.z.y}; r.z = {a.x.z, a.y.z, a.z.z}; r.k = 1 / a.k; r.o = r.dir(a.o) * (-r.k); return r; }

struct Units { double metres = 0, radians = 1; std::string name; };

struct Builder { const File& F; const ReadOptions& O; size_t points = 0; Units U;
  struct Made { Surf s; bool neg = false; }; std::unordered_map<int, Made> made;  // surfaces that do not depend on the face
  Builder(const File& f, const ReadOptions& o) : F(f), O(o) {}

  const Rec& need(int id, sv type) const { const Rec* r = F.rec(id, type); if (!r) bad("#" + std::to_string(id) + " is no " + std::string(type)); return *r; }
  int ref(const Rec& r, int i) const { const Par p = F.arg(r, i); if (p.t != 'r') bad(std::string(r.type) + ": a reference is missing"); return p.a; }
  double num(const Par& p, int depth = 0) const { if (p.t == 'n' && std::isfinite(p.d)) return p.d; if (p.t == 'y' && p.b == p.a + 1 && depth < 4) return num(F.p[(size_t)p.a], depth + 1); bad("a number is missing"); }
  double num(const Rec& r, int i) const { return num(F.arg(r, i)); }
  double positive(const Rec& r, int i) const { const double v = num(r, i); if (!(v > 0) || !(v < 1e100)) bad(std::string(r.type) + ": a length that is not positive"); return v; }
  bool flag(const Par& p) const { return !(p.t == 'e' && F.text(p) == "F"); }
  P3 triple(const Rec& r) const { const Par l = F.arg(r, 1); if (l.t != 'l' || l.b - l.a < 2) bad(std::string(r.type) + " without coordinates"); double x[3] = {0, 0, 0}; for (int i = 0; i < 3 && i < l.b - l.a; ++i) x[i] = num(F.p[(size_t)(l.a + i)]); for (double v : x) if (!(std::fabs(v) < 1e100)) bad("a coordinate out of all bounds"); return {x[0], x[1], x[2]}; }
  P3 point(int id) const { return triple(need(id, "CARTESIAN_POINT")); }
  P3 direction(int id) const { const P3 d = triple(need(id, "DIRECTION")); if (!(norm(d) > 0)) bad("a direction of length 0"); return unit(d); }
  Frame placement(int id) const { const Rec* r = F.rec(id, "AXIS2_PLACEMENT_3D"); if (!r) { r = F.rec(id, "AXIS1_PLACEMENT"); if (!r) bad("#" + std::to_string(id) + " is no placement"); }
    const P3 o = point(ref(*r, 1)); const Par a = F.arg(*r, 2), b = F.arg(*r, 3); const P3 z = a.t == 'r' ? direction(a.a) : P3{0, 0, 1}, x = b.t == 'r' ? direction(b.a) : P3{1, 0, 0}; return frameOf(o, z, &x); }

  std::vector<double> numbers(const Par& l, size_t most) const { if (l.t != 'l' || (size_t)(l.b - l.a) > most) bad("a list of numbers is missing"); std::vector<double> v; v.reserve((size_t)(l.b - l.a)); for (int i = l.a; i < l.b; ++i) v.push_back(num(F.p[(size_t)i])); return v; }
  Knots knots(int deg, int count, const Par& mult, const Par& val) const {
    const std::vector<double> m = numbers(mult, 10000000), v = numbers(val, 10000000); if (m.size() != v.size() || v.size() < 2) bad("knots and multiplicities do not fit"); Knots k; k.deg = deg; const size_t want = (size_t)count + (size_t)deg + 1;
    for (size_t i = 0; i < v.size(); ++i) { if (!(m[i] >= 1) || m[i] > (double)want || (i && !(v[i] >= v[i - 1]))) bad("knots that do not rise"); const int n = (int)m[i]; if (k.t.size() + (size_t)n > want) bad("more knots than control points take"); k.t.insert(k.t.end(), (size_t)n, v[i]); }
    if (k.t.size() != want) bad("knots and control points do not fit"); if (!(k.hi() > k.lo())) bad("a spline without a range"); for (int i = 1; i <= count - 1; ++i) if (k.t[(size_t)i + (size_t)deg] <= k.t[(size_t)i] && deg > 0 && k.t[(size_t)i] > k.lo() && k.t[(size_t)i] < k.hi()) bad("a spline that is torn at a knot"); return k; }
  Knots plainKnots(int deg, int count, sv kind) const { Knots k; k.deg = deg; const size_t n = (size_t)count + (size_t)deg + 1;
    if (kind.substr(0, 7) == "UNIFORM") { for (size_t i = 0; i < n; ++i) k.t.push_back((double)i - deg); return k; }
    if (kind.substr(0, 6) == "BEZIER") { if ((count - 1) % deg) bad("a Bezier curve with a wrong number of points"); const int s = (count - 1) / deg; k.t.push_back(0); for (int i = 0; i <= s; ++i) k.t.insert(k.t.end(), (size_t)deg, (double)i); k.t.push_back(s); return k; }
    for (int i = 0; i <= deg; ++i) k.t.push_back(0); for (int i = 1; i < count - deg; ++i) k.t.push_back(i); for (int i = 0; i <= deg; ++i) k.t.push_back(count - deg); return k; }
  int degree(const Par& p) const { const double d = num(p); if (!(d >= 1 && d <= 25)) bad("a spline of degree " + std::to_string((int)std::min(1e6, std::max(-1.0, d)))); return (int)d; }
  void spend(size_t n) { points += n; if (points > O.mostPoints) bad("more control points than allowed"); }
  static void even(std::vector<double>& w) { for (double x : w) if (!(x > 0) || !(x < 1e100)) bad("a weight that is not positive"); bool same = true; for (double x : w) if (std::fabs(x - w[0]) > 1e-14 * w[0]) same = false; if (same) w.clear(); }

  // a spline curve, whichever way it is written
  bool splineCurve(int id, Curve& c) {
    const Rec* b = nullptr, *k = nullptr, *w = nullptr; sv kind; bool whole = false;
    for (int i = F.head(id); i >= 0; i = F.r[(size_t)i].next) { const Rec& r = F.r[(size_t)i]; if (r.type == "B_SPLINE_CURVE") b = &r; else if (r.type == "B_SPLINE_CURVE_WITH_KNOTS") { k = &r; kind = r.type; } else if (r.type == "RATIONAL_B_SPLINE_CURVE") w = &r; else if (r.type == "BEZIER_CURVE" || r.type == "UNIFORM_CURVE" || r.type == "QUASI_UNIFORM_CURVE") { kind = r.type; if (!k) k = &r; } }
    if (!b) { if (!k || F.r[(size_t)F.head(id)].next >= 0) return false; b = k; whole = true; }
    const int s = whole ? 1 : 0; const int deg = degree(F.arg(*b, s)); const Par l = F.arg(*b, s + 1); if (l.t != 'l' || l.b - l.a < deg + 1) bad("a spline curve with too few points"); spend((size_t)(l.b - l.a)); c = Curve(); c.kind = Curve::BSpline;
    for (int i = l.a; i < l.b; ++i) { const Par& q = F.p[(size_t)i]; if (q.t != 'r') bad("a control point is missing"); c.cp.push_back(point(q.a)); }
    if (kind == "B_SPLINE_CURVE_WITH_KNOTS") { const int o = whole ? 6 : 0; c.k = knots(deg, (int)c.cp.size(), F.arg(*k, o), F.arg(*k, o + 1)); } else c.k = plainKnots(deg, (int)c.cp.size(), kind);
    if (w) { c.w = numbers(F.arg(*w, 0), 10000000); if (c.w.size() != c.cp.size()) bad("weights and control points do not fit"); even(c.w); }
    mendKnots(c); return true; }
  bool splineSurface(int id, Surf& f) {
    const Rec* b = nullptr, *k = nullptr, *w = nullptr; sv kind; bool whole = false;
    for (int i = F.head(id); i >= 0; i = F.r[(size_t)i].next) { const Rec& r = F.r[(size_t)i]; if (r.type == "B_SPLINE_SURFACE") b = &r; else if (r.type == "B_SPLINE_SURFACE_WITH_KNOTS") { k = &r; kind = r.type; } else if (r.type == "RATIONAL_B_SPLINE_SURFACE") w = &r; else if (r.type == "BEZIER_SURFACE" || r.type == "UNIFORM_SURFACE" || r.type == "QUASI_UNIFORM_SURFACE") { kind = r.type; if (!k) k = &r; } }
    if (!b) { if (!k || F.r[(size_t)F.head(id)].next >= 0) return false; b = k; whole = true; }
    const int s = whole ? 1 : 0; const int du = degree(F.arg(*b, s)), dv = degree(F.arg(*b, s + 1)); const Par l = F.arg(*b, s + 2); if (l.t != 'l' || l.b - l.a < du + 1) bad("a spline surface with too few points"); const int nu = l.b - l.a; int nv = -1; f = Surf(); f.kind = Surf::BSpline;
    for (int i = l.a; i < l.b; ++i) { const Par& q = F.p[(size_t)i]; if (q.t != 'l' || (nv >= 0 && q.b - q.a != nv)) bad("rows of control points that do not fit"); nv = q.b - q.a; if (nv < dv + 1) bad("a spline surface with too few points"); spend((size_t)nv); for (int j = q.a; j < q.b; ++j) { const Par& z = F.p[(size_t)j]; if (z.t != 'r') bad("a control point is missing"); f.cp.push_back(point(z.a)); } }
    if (kind == "B_SPLINE_SURFACE_WITH_KNOTS") { const int o = whole ? 8 : 0; f.ku = knots(du, nu, F.arg(*k, o), F.arg(*k, o + 2)); f.kv = knots(dv, nv, F.arg(*k, o + 1), F.arg(*k, o + 3)); } else { f.ku = plainKnots(du, nu, kind); f.kv = plainKnots(dv, nv, kind); }
    if (w) { const Par m = F.arg(*w, 0); if (m.t != 'l' || m.b - m.a != nu) bad("weights and control points do not fit"); for (int i = m.a; i < m.b; ++i) { const std::vector<double> r = numbers(F.p[(size_t)i], 10000000); if ((int)r.size() != nv) bad("weights and control points do not fit"); f.w.insert(f.w.end(), r.begin(), r.end()); } even(f.w); }
    return true; }

  // ---- curves. rev: it runs the other way than the entity; lo, hi: the part a trimmed curve is (cut: there is one)
  struct Cv { Curve c; bool rev = false, cut = false; P3 a, b; int conic = 0; Frame f; double p = 0, q = 0; };  // conic 1 parabola (p: focal distance), 2 hyperbola (p, q: half axes): the spline is made when the ends are known
  Cv curve(int id, int depth = 0) {
    if (depth > 12) bad("curves that refer to each other without end"); Cv r; if (splineCurve(id, r.c)) return r; const Rec* q = F.first(id); if (!q) bad("#" + std::to_string(id) + " is missing"); Curve& c = r.c;
    if ((q = F.rec(id, "LINE"))) { c.kind = Curve::Line; c.f.o = point(ref(*q, 1)); c.f.x = direction(ref(need(ref(*q, 2), "VECTOR"), 1)); return r; }
    if ((q = F.rec(id, "CIRCLE"))) { c.kind = Curve::Circle; c.f = placement(ref(*q, 1)); c.r = c.r2 = positive(*q, 2); return r; }
    if ((q = F.rec(id, "ELLIPSE"))) { c.kind = Curve::Ellipse; c.f = placement(ref(*q, 1)); c.r = positive(*q, 2); c.r2 = positive(*q, 3); if (c.r == c.r2) c.kind = Curve::Circle; return r; }
    if ((q = F.rec(id, "PARABOLA"))) { r.conic = 1; r.f = placement(ref(*q, 1)); r.p = positive(*q, 2); return r; }
    if ((q = F.rec(id, "HYPERBOLA"))) { r.conic = 2; r.f = placement(ref(*q, 1)); r.p = positive(*q, 2); r.q = positive(*q, 3); return r; }
    if ((q = F.rec(id, "POLYLINE"))) { const Par l = F.arg(*q, 1); if (l.t != 'l' || l.b - l.a < 2) bad("a polyline without points"); spend((size_t)(l.b - l.a)); c.kind = Curve::BSpline; c.k.deg = 1; double t = 0; c.k.t.push_back(0); for (int i = l.a; i < l.b; ++i) { if (F.p[(size_t)i].t != 'r') bad("a point is missing"); const P3 p = point(F.p[(size_t)i].a); if (!c.cp.empty()) { const double d = dist(p, c.cp.back()); if (!(d > 0)) continue; t += d; } c.cp.push_back(p); c.k.t.push_back(t); } if (c.cp.size() < 2) bad("a polyline without a length"); c.k.t.push_back(t); return r; }
    if ((q = F.rec(id, "TRIMMED_CURVE"))) { r = curve(ref(*q, 1), depth + 1); const bool s = flag(F.arg(*q, 4)); P3 e[2]; bool have[2] = {false, false}; for (int i = 0; i < 2; ++i) { const Par l = F.arg(*q, 2 + i); if (l.t != 'l') continue; for (int j = l.a; j < l.b; ++j) { const Par& z = F.p[(size_t)j]; if (z.t == 'r') { if (const Rec* pt = F.rec(z.a, "CARTESIAN_POINT")) { e[i] = triple(*pt); have[i] = true; break; } } } if (!have[i]) for (int j = l.a; j < l.b; ++j) { const Par& z = F.p[(size_t)j]; if (z.t == 'y' && !r.conic) { double t = num(z); if (r.c.kind == Curve::Circle || r.c.kind == Curve::Ellipse) t *= U.radians; if (r.c.kind == Curve::Line) { const Rec* li = F.rec(ref(*q, 1), "LINE"); if (!li) break; t *= num(need(ref(*li, 2), "VECTOR"), 2); } e[i] = r.c.eval(t); have[i] = true; } } }
      if (have[0] && have[1]) { r.cut = true; r.a = e[0]; r.b = e[1]; } if (!s) r.rev = !r.rev; return r; }
    for (sv t : {sv("SURFACE_CURVE"), sv("SEAM_CURVE"), sv("INTERSECTION_CURVE")}) if ((q = F.rec(id, t))) return curve(ref(*q, 1), depth + 1);
    if ((q = F.rec(id, "COMPOSITE_CURVE")) || (q = F.rec(id, "COMPOSITE_CURVE_ON_SURFACE")) || (q = F.rec(id, "BOUNDARY_CURVE"))) { const Par l = F.arg(*q, 1); if (l.t != 'l' || l.b == l.a || l.b - l.a > 100000) bad("a composite curve without parts"); std::vector<Curve> parts;
      for (int i = l.a; i < l.b; ++i) { if (F.p[(size_t)i].t != 'r') bad("a part of a composite curve is missing"); const Rec& g = need(F.p[(size_t)i].a, "COMPOSITE_CURVE_SEGMENT"); Cv p = curve(ref(g, 2), depth + 1); if (l.b - l.a == 1) { if (!flag(F.arg(g, 1))) p.rev = !p.rev; return p; } bool rv = p.rev; if (!flag(F.arg(g, 1))) rv = !rv; if (!p.cut && p.c.kind != Curve::BSpline) bad("a part of a composite curve without ends"); Edge e; P3 a = p.a, b = p.b; if (!p.cut) { a = p.c.eval(p.c.k.lo()); b = p.c.eval(p.c.k.hi()); } if (p.rev) std::swap(a, b); if (p.conic) conicSpline(p, a, b); e.c = p.c; range(e, a, b, dist(a, b) == 0, 0); parts.push_back(piece(e, rv)); }
      r.c = joined(parts); return r; }
    if (F.rec(id, "OFFSET_CURVE_3D")) bad("OFFSET_CURVE_3D is not taken in"); if (F.rec(id, "PCURVE")) bad("a curve that is given on a surface only");
    bad(std::string(F.first(id)->type) + " is no curve that is taken in"); }

  // the arc of a parabola or a hyperbola from near a to near b as a rational quadratic (exact)
  static void conicSpline(Cv& r, const P3& a, const P3& b) {
    const P3 A = r.f.local(a), B = r.f.local(b); double t0, t1; if (r.conic == 1) { t0 = A.y / (2 * r.p); t1 = B.y / (2 * r.p); } else { t0 = std::asinh(A.y / r.q); t1 = std::asinh(B.y / r.q); }
    if (t0 > t1) std::swap(t0, t1); { const double d = 1e-3 * (t1 - t0); t0 -= d; t1 += d; } if (!(t1 > t0) || !(t1 - t0 < 200)) bad("an arc of a conic without a length"); Curve& c = r.c; c = Curve(); c.kind = Curve::BSpline; c.k.deg = 2; c.k.t = {t0, t0, t0, t1, t1, t1}; const double m = 0.5 * (t0 + t1), h = 0.5 * (t1 - t0);
    if (r.conic == 1) { const double f = r.p; c.cp = {r.f.at(f * t0 * t0, 2 * f * t0, 0), r.f.at(f * t0 * t1, f * (t0 + t1), 0), r.f.at(f * t1 * t1, 2 * f * t1, 0)}; }
    else { const double w = std::cosh(h); c.cp = {r.f.at(r.p * std::cosh(t0), r.q * std::sinh(t0), 0), r.f.at(r.p * std::cosh(m) / w, r.q * std::sinh(m) / w, 0), r.f.at(r.p * std::cosh(t1), r.q * std::sinh(t1), 0)}; c.w = {1, w, 1}; } r.conic = 0; }

  // the part of an edge as a clamped spline from 0 to 1, run backwards where told
  static Curve piece(const Edge& e, bool rev) { Curve r; r.kind = Curve::BSpline; const Curve& c = e.c;
    if (c.kind == Curve::Line) { r.k.deg = 1; r.k.t = {0, 0, 1, 1}; r.cp = {c.eval(e.t0), c.eval(e.t1)}; }
    else if (c.kind != Curve::BSpline) { const int n = std::max(1, (int)std::ceil((e.t1 - e.t0) / (0.5 * PI) - 1e-9)); const double d = (e.t1 - e.t0) / n, w = std::cos(0.5 * d); r.k.deg = 2; r.k.t = {0, 0, 0}; for (int i = 0; i < n; ++i) { const double a = e.t0 + d * i, m = a + 0.5 * d; if (!i) { r.cp.push_back(c.eval(a)); r.w.push_back(1); } r.cp.push_back(c.f.o + c.f.x * (c.r * std::cos(m) / w) + c.f.y * (c.r2 * std::sin(m) / w)); r.w.push_back(w); r.cp.push_back(c.eval(a + d)); r.w.push_back(1); for (int k = 0; k < (i + 1 < n ? 2 : 3); ++k) r.k.t.push_back((double)(i + 1) / n); } }
    else { Spline s{c.k, c.cp, c.w}; clampEnds(s); for (double x : {e.t0, e.t1}) if (x > s.k.lo() && x < s.k.hi()) { int m = 0; for (double t : s.k.t) if (t == x) ++m; insertKnot(s, x, s.k.deg - m); }
      size_t i = 0; std::vector<double>& t = s.k.t; const size_t p = (size_t)s.k.deg; for (size_t j = 0; j < t.size(); ++j) if (t[j] <= e.t0) i = j; size_t j = i + 1; while (j + 1 < t.size() && t[j] < e.t1) ++j; const size_t c0 = i - p, c1 = std::min(j - 1, s.cp.size() - 1); r.k.deg = (int)p; r.k.t.assign(p + 1, 0); for (size_t k = i + 1; k < j; ++k) r.k.t.push_back((t[k] - e.t0) / (e.t1 - e.t0)); r.k.t.insert(r.k.t.end(), p + 1, 1); r.cp.assign(s.cp.begin() + (long long)c0, s.cp.begin() + (long long)c1 + 1); if (!s.w.empty()) r.w.assign(s.w.begin() + (long long)c0, s.w.begin() + (long long)c1 + 1); }
    if (rev) { std::reverse(r.cp.begin(), r.cp.end()); std::reverse(r.w.begin(), r.w.end()); std::reverse(r.k.t.begin(), r.k.t.end()); for (double& t : r.k.t) t = 1 - t; } return r; }
  static void raise(Curve& c) {  // one degree more, span by span (after making it Bezier spans)
    Spline s{c.k, c.cp, c.w}; if (s.w.empty()) s.w.assign(s.cp.size(), 1); std::vector<double> in; for (double t : s.k.t) if (t > s.k.lo() && t < s.k.hi() && (in.empty() || t > in.back())) in.push_back(t);
    for (double x : in) { int m = 0; for (double t : s.k.t) if (t == x) ++m; insertKnot(s, x, s.k.deg - m); } const int p = s.k.deg; Curve r; r.kind = Curve::BSpline; r.k.deg = p + 1; std::vector<double> br; br.push_back(s.k.lo()); br.insert(br.end(), in.begin(), in.end()); br.push_back(s.k.hi());
    for (size_t g = 0; g + 1 < br.size(); ++g) for (int i = g ? 1 : 0; i <= p + 1; ++i) { const double a = (double)i / (p + 1); const size_t b = g * (size_t)p; const double w0 = i > 0 ? s.w[b + (size_t)i - 1] : 0, w1 = i <= p ? s.w[b + (size_t)i] : 0, w = a * w0 + (1 - a) * w1; P3 q; if (i > 0) q = q + s.cp[b + (size_t)i - 1] * (a * w0); if (i <= p) q = q + s.cp[b + (size_t)i] * ((1 - a) * w1); r.cp.push_back(q * (1 / w)); r.w.push_back(w); }
    r.k.t.push_back(br[0]); for (double t : br) r.k.t.insert(r.k.t.end(), (size_t)p + 1, t); r.k.t.push_back(br.back()); c = r; }
  static Curve joined(std::vector<Curve>& v) { int d = 1; for (const Curve& c : v) d = std::max(d, c.k.deg); Curve r; r.kind = Curve::BSpline; r.k.deg = d; bool first = true; double t = 0;
    for (Curve& c : v) { while (c.k.deg < d) raise(c); if (c.w.empty()) c.w.assign(c.cp.size(), 1); const double q = first ? 1 : r.w.back() / c.w.front(); if (first) r.k.t.assign((size_t)d + 1, 0); for (size_t i = first ? 0 : 1; i < c.cp.size(); ++i) { r.cp.push_back(c.cp[i]); r.w.push_back(c.w[i] * q); } for (size_t i = (size_t)d + 1; i + 1 < c.k.t.size(); ++i) r.k.t.push_back(t + c.k.t[i]); t += 1; first = false; }
    r.k.t.push_back(t); return r; }

  // ---- the range of an edge whose curve runs from near a to near b. true: it had to be taken the other way round
  static bool range(Edge& e, const P3& a, const P3& b, bool closed, double small) { Curve& c = e.c;
    if (c.kind == Curve::Line) { double s = dot(a - c.f.o, c.f.x), t = dot(b - c.f.o, c.f.x); if (t < s) { c.f.x = c.f.x * -1; s = -s; t = -t; } if (!(t > s)) bad("a straight edge without a length"); c.f.o = c.f.o + c.f.x * s; e.t0 = 0; e.t1 = t - s; return false; }
    if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { auto at = [&](const P3& p) { const P3 l = c.f.local(p); double t = std::atan2(l.y / c.r2, l.x / c.r); for (int i = 0; i < 8 && c.kind == Curve::Ellipse; ++i) { P3 d; const P3 q = c.eval(t, &d) - p; const P3 d2 = (c.eval(t) - c.f.o) * -1; const double g = dot(q, d), h = dot(d, d) + dot(q, d2); const double st = h > 0 ? g / h : g / dot(d, d); t -= st; if (std::fabs(st) < 1e-16) break; } return t; };
      e.t0 = at(a); if (closed) { e.t1 = e.t0 + TWO_PI; return false; } e.t1 = at(b); while (e.t1 <= e.t0) e.t1 += TWO_PI; while (e.t1 > e.t0 + TWO_PI) e.t1 -= TWO_PI;
      if ((e.t0 + TWO_PI - e.t1) * std::max(c.r, c.r2) <= small) { e.t1 -= TWO_PI; std::swap(e.t0, e.t1); if (!(e.t1 > e.t0)) bad("an arc without a length"); return true; } return false; }
    const double lo = c.k.lo(), hi = c.k.hi(); const P3 L = c.eval(lo), H = c.eval(hi); const double len = std::max(dist(L, H), small); const bool ring = dist(L, H) <= std::max(small, 1e-6 * extent(c));
    double s = nearestOnSpline(c, a), t = nearestOnSpline(c, b); const double T = hi - lo; auto snap = [&](double x) { return x - lo <= 1e-12 * T ? lo : hi - x <= 1e-12 * T ? hi : x; }; s = snap(s); t = snap(t); (void)len;
    if (ring) { if (s == hi || dist(c.eval(lo), a) <= dist(c.eval(s), a) + 1e-3 * small) s = lo; if (closed) { if (s == lo) { e.t0 = lo; e.t1 = hi; return false; } c = twiceRound(c); e.t0 = s; e.t1 = s + T; return false; }
      if (t == lo || dist(c.eval(hi), b) <= dist(c.eval(t), b) + 1e-3 * small) t = hi; if (t > s) { e.t0 = s; e.t1 = t; return false; } c = twiceRound(c); e.t0 = s; e.t1 = t + T; return false; }
    if (closed) bad("a closed edge on a curve that is not closed");
    if (t < s) { e.t0 = t; e.t1 = s; return true; } if (!(t > s)) bad("an edge without a length"); e.t0 = s; e.t1 = t; return false; }
  static double extent(const Curve& c) { Box b; for (const P3& p : c.cp) b.add(p); return b.size(); }

  // ---- surfaces. near: points of the border of the face (an extruded or revolved line has no end of its own)
  static Curve whole(Cv& v, const std::vector<P3>& near) {  // the curve of a swept surface as a spline
    if (v.conic) { if (v.cut) conicSpline(v, v.a, v.b); else bad("a swept parabola or hyperbola without ends"); } (void)near; Curve& c = v.c;
    if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { const Spline s = fullTurn(c.f.o, c.f.x * c.r, c.f.y * c.r2); Curve r; r.kind = Curve::BSpline; r.k = s.k; r.cp = s.cp; r.w = s.w; return r; } return c; }
  void finish(Surf& s, bool& neg) const { if (s.kind != Surf::BSpline) return; Surf a; bool n = false; if (O.recognise && recognise(s, a, n)) { s = a; if (n) neg = !neg; return; } Box b; for (const P3& p : s.cp) b.add(p); findClosed(s, 1e-8 * b.size()); }
  Made surface(int id, const std::vector<P3>& near, bool& general, int depth = 0) {
    if (depth > 8) bad("surfaces that refer to each other without end"); { const auto it = made.find(id); if (it != made.end()) { spend(it->second.s.cp.size()); return it->second; } } Made m; Surf& s = m.s; const Rec* q = F.first(id); if (!q) bad("#" + std::to_string(id) + " is missing");
    if ((q = F.rec(id, "PLANE"))) { s.kind = Surf::Plane; s.f = placement(ref(*q, 1)); }
    else if ((q = F.rec(id, "CYLINDRICAL_SURFACE"))) { s.kind = Surf::Cylinder; s.f = placement(ref(*q, 1)); s.r = positive(*q, 2); }
    else if ((q = F.rec(id, "SPHERICAL_SURFACE"))) { s.kind = Surf::Sphere; s.f = placement(ref(*q, 1)); s.r = positive(*q, 2); }
    else if ((q = F.rec(id, "CONICAL_SURFACE"))) { s.kind = Surf::Cone; s.f = placement(ref(*q, 1)); s.r = num(*q, 2); double a = num(*q, 3) * U.radians; if (std::fabs(a) >= 0.5 * PI) a = num(*q, 3) * PI / 180; if (!(s.r >= 0) || !(std::fabs(a) < 0.5 * PI) || a == 0) bad("a cone with an impossible angle or radius"); s.r2 = a; }
    else if ((q = F.rec(id, "TOROIDAL_SURFACE")) || (q = F.rec(id, "DEGENERATE_TOROIDAL_SURFACE"))) { s.kind = Surf::Torus; s.f = placement(ref(*q, 1)); s.r = num(*q, 2); s.r2 = positive(*q, 3); if (!(s.r >= 0)) bad("a torus with a radius below 0"); 
      if (s.r <= s.r2) { general = true; bool out = true; for (const P3& p : near) if (std::fabs(s.side(p)) > 1e-5 * (s.r + s.r2)) out = false; if (!out || near.empty()) { if (near.empty()) bad("a torus that cuts itself"); lemon(s, near); } else if (s.r == 0) { s.kind = Surf::Sphere; s.r = s.r2; } } }
    else if ((q = F.rec(id, "SURFACE_OF_LINEAR_EXTRUSION"))) { general = true; extruded(curve(ref(*q, 1)), direction(ref(need(ref(*q, 2), "VECTOR"), 1)), near, m); }
    else if ((q = F.rec(id, "SURFACE_OF_REVOLUTION"))) { general = true; const Rec& ax = need(ref(*q, 2), "AXIS1_PLACEMENT"); const Par z = F.arg(ax, 2); revolved(curve(ref(*q, 1)), point(ref(ax, 1)), z.t == 'r' ? direction(z.a) : P3{0, 0, 1}, near, m); }
    else if ((q = F.rec(id, "OFFSET_SURFACE"))) { m = surface(ref(*q, 1), near, general, depth + 1); const double d = num(*q, 2) * (m.neg ? -1 : 1); if (s.kind == Surf::Plane) s.f.o = s.f.o + s.f.z * d; else if (s.kind == Surf::Cylinder || s.kind == Surf::Sphere) s.r += d; else if (s.kind == Surf::Cone) s.r += d / std::cos(s.r2); else if (s.kind == Surf::Torus) s.r2 += d; else { Box b; for (const P3& p : s.cp) b.add(p); if (d != 0) { s = offsetSpline(s, d, 1e-9 * b.size(), 400000); spend(s.cp.size()); finish(s, m.neg); } } if (!(s.r >= 0) || (s.kind == Surf::Torus && !(s.r2 > 0))) bad("an offset beyond the centre"); }
    else if ((q = F.rec(id, "RECTANGULAR_TRIMMED_SURFACE")) || (q = F.rec(id, "CURVE_BOUNDED_SURFACE"))) { m = surface(ref(*q, 1), near, general, depth + 1); }
    else if (splineSurface(id, s)) finish(s, m.neg);
    else bad(std::string(F.first(id)->type) + " is no surface that is taken in");
    if (!general) made[id] = m; return m; }
  static void lemon(Surf& s, const std::vector<P3>& near) {  // the inner part of a torus that cuts itself: the smaller arc about the axis
    const double h = std::acos(std::min(1.0, s.r / s.r2)); (void)near; Edge e; e.c.kind = Curve::Circle; e.c.f.o = s.f.at(s.r, 0, 0); e.c.f.x = s.f.x; e.c.f.y = s.f.z; e.c.f.z = s.f.y * -1; e.c.r = e.c.r2 = s.r2; e.t0 = PI - h; e.t1 = PI + h; const Curve p = piece(e, false); s = spin(p, s.f.o, s.f.z); }
  static Surf spin(const Curve& p, const P3& o, const P3& a) { Surf s; s.kind = Surf::BSpline; s.kv = p.k; const size_t n = p.cp.size(); s.cp.resize(9 * n); s.w.resize(9 * n);
    for (size_t j = 0; j < n; ++j) { const P3 c = o + a * dot(p.cp[j] - o, a), x = p.cp[j] - c, y = cross(a, x); const Spline t = fullTurn(c, x, y); if (!j) s.ku = t.k; for (size_t i = 0; i < 9; ++i) { s.cp[i * n + j] = t.cp[i]; s.w[i * n + j] = t.w[i] * (p.w.empty() ? 1 : p.w[j]); } } return s; }
  void extruded(Cv v, const P3& d, const std::vector<P3>& near, Made& m) { Surf& s = m.s; if (v.rev) m.neg = !m.neg; Curve& c = v.c;
    if (!v.conic && c.kind == Curve::Line) { const P3 n = cross(c.f.x, d); if (!(norm(n) > 1e-9)) bad("a line extruded along itself"); s.kind = Surf::Plane; s.f = frameOf(c.f.o, n); return; }
    if (!v.conic && c.kind == Curve::Circle && norm(cross(c.f.z, d)) < 1e-10) { s.kind = Surf::Cylinder; s.f = c.f; s.r = c.r; if (dot(c.f.z, d) < 0) m.neg = !m.neg; return; }
    const Curve p = whole(v, near); if (near.empty()) bad("an extruded surface without a border"); double a = 1e300, b = -1e300, l = 1e300, h = -1e300; for (const P3& q : near) { a = std::min(a, dot(q, d)); b = std::max(b, dot(q, d)); } for (const P3& q : p.cp) { l = std::min(l, dot(q, d)); h = std::max(h, dot(q, d)); }
    double v0 = a - h, v1 = b - l; const double pad = 0.01 * (v1 - v0) + 1e-6 * extent(p); v0 -= pad; v1 += pad; if (!(v1 > v0)) bad("an extruded surface without a height");
    s = Surf(); s.kind = Surf::BSpline; s.ku = p.k; s.kv.deg = 1; s.kv.t = {v0, v0, v1, v1}; spend(2 * p.cp.size()); for (size_t i = 0; i < p.cp.size(); ++i) { s.cp.push_back(p.cp[i] + d * v0); s.cp.push_back(p.cp[i] + d * v1); if (!p.w.empty()) { s.w.push_back(p.w[i]); s.w.push_back(p.w[i]); } } finish(s, m.neg); }
  void revolved(Cv v, const P3& o, const P3& a, const std::vector<P3>& near, Made& m) { Surf& s = m.s; if (v.rev) m.neg = !m.neg; Curve& c = v.c; Box nb; for (const P3& q : near) nb.add(q); const double size = nb.size();
    auto facing = [&](const P3& p, const P3& tangent) { const UV q = s.nearest(p); if (dot(cross(cross(a, p - o), tangent), s.normal(q.u, q.v)) < 0) m.neg = !m.neg; };
    auto axisDist = [&](const P3& p) { return norm(p - o - a * dot(p - o, a)); };
    if (!v.conic && c.kind == Curve::Line) { const P3 d = c.f.x; const double da = dot(d, a); P3 p = c.f.o; if (axisDist(p) < 1e-3 * size) p = c.f.o + d * size; if (axisDist(p) < 1e-3 * size) p = c.f.o + d * (2 * size);
      if (norm(cross(d, a)) < 1e-10) { s.kind = Surf::Cylinder; s.f = frameOf(o, a); s.r = axisDist(p); if (!(s.r > 0)) bad("a line revolved about itself"); facing(p, d); return; }
      if (std::fabs(da) < 1e-10) { s.kind = Surf::Plane; s.f = frameOf(p, a); facing(p, d); return; }
      const P3 n = cross(d, a); if (std::fabs(dot(c.f.o - o, unit(n))) <= 1e-9 * (size + 1e-300)) { const P3 r0 = c.f.o - o, dp = d - a * da; const double t = -dot(r0 - a * dot(r0, a), dp) / dot(dp, dp); const P3 apex = c.f.o + d * t; const double k = norm(dp) / std::fabs(da); double z = 0; for (const P3& q : near) { const double h = dot(q - apex, a); if (std::fabs(h) > std::fabs(z)) z = h; } if (z == 0) z = size; const P3 ax = z > 0 ? a : a * -1; z = std::fabs(z); s.kind = Surf::Cone; s.r2 = std::atan(k); s.r = z * k; s.f = frameOf(apex + ax * z, ax); const double tt = z / std::fabs(da) * ((z > 0) == (dot(ax, d) > 0) ? 1 : -1); facing(apex + d * tt, d); return; }
      if (near.empty()) bad("a revolved line without a border"); double l = 1e300, h = -1e300; for (const P3& q : near) { const double t = dot(q - c.f.o, a) / da; l = std::min(l, t); h = std::max(h, t); } const double pad = 0.01 * (h - l) + 1e-6 * size; Edge e; e.c = c; e.t0 = l - pad; e.t1 = h + pad; s = spin(piece(e, false), o, a); spend(s.cp.size()); finish(s, m.neg); return; }
    if (!v.conic && c.kind == Curve::Circle && std::fabs(dot(c.f.z, a)) < 1e-10 && std::fabs(dot(c.f.o - o, c.f.z)) <= 1e-9 * c.r) { const double R = axisDist(c.f.o); double t = 0; P3 tg; bool ball = R <= 1e-9 * c.r; s.f = frameOf(o + a * dot(c.f.o - o, a), a);
      if (ball) { s.kind = Surf::Sphere; s.r = c.r; } else { s.kind = Surf::Torus; s.r = R; s.r2 = c.r; }
      if (ball || R > c.r) { P3 p; if (v.cut) { Edge e; e.c = c; range(e, v.a, v.b, false, 0); t = 0.5 * (e.t0 + e.t1); } p = c.eval(t, &tg); for (int i = 1; i < 8 && axisDist(p) < 0.1 * c.r; ++i) p = c.eval(t + 0.1 * i, &tg); facing(p, tg); return; } }
    Curve p; if (v.cut && c.kind != Curve::BSpline && !v.conic) { Edge e; e.c = c; range(e, v.a, v.b, dist(v.a, v.b) == 0, 0); p = piece(e, false); } else p = whole(v, near);
    s = spin(p, o, a); spend(s.cp.size()); finish(s, m.neg); }

  // ---- one solid
  struct Shell { std::vector<int> f; bool isVoid = false; };
  struct Out { Solid S; std::vector<int> shellOf; std::unordered_map<int, int> vert, edge; std::vector<char> swapped; std::map<std::pair<int, int>, int> poly; std::vector<std::array<int, 2>> one; int mended = 0; };  // one: two vertices that are one point (an edge of no length between them)
  int vertexOf(Out& w, int id) { auto i = w.vert.find(id); if (i != w.vert.end()) return i->second; const Rec* r = F.rec(id, "VERTEX_POINT"); const P3 p = r ? point(ref(*r, 1)) : point(id); w.S.v.push_back({p, 0}); return w.vert[id] = (int)w.S.v.size() - 1; }
  int edgeOf(Out& w, int id, double small) { auto i = w.edge.find(id); if (i != w.edge.end()) return i->second; const Rec* r = F.rec(id, "EDGE_CURVE"); if (!r) bad("#" + std::to_string(id) + " is no EDGE_CURVE"); Edge e; e.v0 = vertexOf(w, ref(*r, 1)); e.v1 = vertexOf(w, ref(*r, 2)); const bool same = flag(F.arg(*r, 4)); const Par g = F.arg(*r, 3); bool sw = false;
    if (g.t != 'r') { e.c.kind = Curve::Line; e.c.f.o = w.S.v[(size_t)e.v0].p; e.c.f.x = unit(w.S.v[(size_t)e.v1].p - e.c.f.o); range(e, w.S.v[(size_t)e.v0].p, w.S.v[(size_t)e.v1].p, false, small); }
    else { Cv v = curve(g.a); if (same == v.rev) { std::swap(e.v0, e.v1); sw = true; } const P3 a = w.S.v[(size_t)e.v0].p, b = w.S.v[(size_t)e.v1].p; if (v.conic) conicSpline(v, a, b); e.c = std::move(v.c); const bool closed = e.v0 == e.v1; if (closed && e.c.kind == Curve::Line) bad("a closed edge on a line");
      // a straight edge from a point to the same point, told as two vertices (to the last digits of the numbers): it is left out, and the two are one
      if (!closed && e.c.kind == Curve::Line && dist(a, b) <= 1e-14 * (norm(a) + norm(b))) { w.one.push_back({e.v0, e.v1}); ++w.mended; return w.edge[id] = -1; }
      if (range(e, a, b, closed, small)) { std::swap(e.v0, e.v1); sw = !sw; ++w.mended; } }
    w.S.e.push_back(std::move(e)); w.swapped.push_back(sw); return w.edge[id] = (int)w.S.e.size() - 1; }
  bool ringOf(Out& w, int id, bool fwd, Ring& R, double small) {
    if (const Rec* r = F.rec(id, "VERTEX_LOOP")) { R.pole = vertexOf(w, ref(*r, 1)); return true; }
    if (const Rec* r = F.rec(id, "EDGE_LOOP")) { const Par l = F.arg(*r, 1); if (l.t != 'l' || l.a == l.b) bad("an EDGE_LOOP without edges");
      for (int i = l.a; i < l.b; ++i) { if (F.p[(size_t)i].t != 'r') bad("an edge is missing"); int e = F.p[(size_t)i].a; bool o = true; for (int d = 0; d < 4; ++d) { const Rec* q = F.rec(e, "ORIENTED_EDGE"); if (!q) break; if (!flag(F.arg(*q, 4))) o = !o; e = ref(*q, 3); } const int k = edgeOf(w, e, small); if (k < 0) continue; R.h.push_back({k, o == (bool)w.swapped[(size_t)k]}); }
      if (R.h.empty()) bad("a ring of edges without a length");
      // (one edge twice the same way round: no ring. 131,072 times round took a minute)
      std::vector<std::pair<int, bool>> u; u.reserve(R.h.size()); for (const Half& h : R.h) u.push_back({h.e, h.rev}); std::sort(u.begin(), u.end()); if (std::adjacent_find(u.begin(), u.end()) != u.end()) bad("an edge that a ring runs along twice the same way"); }
    else if (const Rec* q = F.rec(id, "POLY_LOOP")) { const Par l = F.arg(*q, 1); if (l.t != 'l' || l.b - l.a < 3) bad("a POLY_LOOP without corners"); std::vector<int> c; for (int i = l.a; i < l.b; ++i) { if (F.p[(size_t)i].t != 'r') bad("a corner is missing"); c.push_back(vertexOf(w, F.p[(size_t)i].a)); }
      for (size_t i = 0; i < c.size(); ++i) { const int a = c[i], b = c[(i + 1) % c.size()]; if (a == b) continue; const std::pair<int, int> k{std::min(a, b), std::max(a, b)}; auto it = w.poly.find(k); if (it == w.poly.end()) { Edge e; e.v0 = k.first; e.v1 = k.second; e.c.f.o = w.S.v[(size_t)e.v0].p; e.c.f.x = unit(w.S.v[(size_t)e.v1].p - e.c.f.o); range(e, w.S.v[(size_t)e.v0].p, w.S.v[(size_t)e.v1].p, false, small); w.S.e.push_back(e); w.swapped.push_back(0); it = w.poly.emplace(k, (int)w.S.e.size() - 1).first; } R.h.push_back({it->second, a != k.first}); } }
    else bad("#" + std::to_string(id) + " is no loop that is taken in");
    if (!fwd) { std::reverse(R.h.begin(), R.h.end()); for (Half& h : R.h) h.rev = !h.rev; } return true; }
  // a plane or a cylinder placed 10,000 times its face's size away from the face (a file may place them anywhere along themselves): the place
  // moved to by the face, where the parameters of the face are not numbers that have lost their last digits (a plane placed 1e29 away was
  // read, and its edges were off it by 4e7 tolerances for all else)
  static void nearer(Surf& s, const std::vector<P3>& near) { if ((s.kind != Surf::Plane && s.kind != Surf::Cylinder) || near.empty()) return; Box b; for (const P3& p : near) b.add(p); const P3 c = (b.lo + b.hi) * 0.5;
    const double far = std::max(b.size(), s.kind == Surf::Cylinder ? s.r : 0.0) * 1e4; if (!(dist(c, s.f.o) > far)) return;
    if (s.kind == Surf::Plane) s.f.o = c - s.f.z * dot(c - s.f.o, s.f.z); else s.f.o = s.f.o + s.f.z * dot(c - s.f.o, s.f.z); }
  void face(Out& w, int id, bool fwd, int shell, double small) {
    const Rec* r = nullptr; for (int d = 0; d < 4; ++d) { r = F.rec(id, "ORIENTED_FACE"); if (!r) break; if (!flag(F.arg(*r, 3))) fwd = !fwd; id = ref(*r, 2); }
    r = F.rec(id, "ADVANCED_FACE"); if (!r) r = F.rec(id, "FACE_SURFACE"); const bool plain = !r; if (!r) r = F.rec(id, "FACE"); if (!r) bad("#" + std::to_string(id) + " is no face that is taken in"); Face f; const Par l = F.arg(*r, 1);
    std::unordered_set<int> seen;  // (a bound written twice is taken once: 131,072 times took a minute)
    if (l.t == 'l') for (int i = l.a; i < l.b; ++i) { if (F.p[(size_t)i].t != 'r') bad("a bound is missing"); if (!seen.insert(F.p[(size_t)i].a).second) { ++w.mended; continue; } const Rec* b = F.rec(F.p[(size_t)i].a, "FACE_OUTER_BOUND"); if (!b) b = F.rec(F.p[(size_t)i].a, "FACE_BOUND"); if (!b) bad("a bound is missing"); Ring R; ringOf(w, ref(*b, 1), flag(F.arg(*b, 2)) == fwd, R, small); f.rings.push_back(std::move(R)); }
    std::vector<P3> near; for (const Ring& q : f.rings) { if (q.pole >= 0) near.push_back(w.S.v[(size_t)q.pole].p); for (const Half& h : q.h) { const Edge& e = w.S.e[(size_t)h.e]; for (int i = 0; i <= 8; ++i) near.push_back(e.c.eval(e.t0 + (e.t1 - e.t0) * i / 8.0)); } }
    if (plain) { P3 n, c; for (const P3& p : near) c = c + p; if (near.empty()) bad("a face without corners"); c = c * (1.0 / (double)near.size()); for (const Ring& q : f.rings) for (const Half& h : q.h) { const Edge& e = w.S.e[(size_t)h.e]; const P3 a = w.S.v[(size_t)(h.rev ? e.v1 : e.v0)].p - c, b = w.S.v[(size_t)(h.rev ? e.v0 : e.v1)].p - c; n = n + cross(a, b); } f.s.f = frameOf(c, n); f.flip = false; }
    else { bool general = false; Made m = surface(ref(*r, 2), near, general); f.s = std::move(m.s); f.flip = (flag(F.arg(*r, 3)) == fwd) == m.neg; nearer(f.s, near); }
    w.S.f.push_back(std::move(f)); w.shellOf.push_back(shell); }
  void shell(Out& w, int id, bool fwd, int k, double small) { const Rec* r = nullptr; for (int d = 0; d < 4; ++d) { r = F.rec(id, "ORIENTED_CLOSED_SHELL"); if (!r) r = F.rec(id, "ORIENTED_OPEN_SHELL"); if (!r) break; if (!flag(F.arg(*r, 3))) fwd = !fwd; id = ref(*r, 2); }
    r = F.rec(id, "CLOSED_SHELL"); if (!r) r = F.rec(id, "OPEN_SHELL"); if (!r) bad("a shell is missing"); const Par l = F.arg(*r, 1); if (l.t != 'l' || l.a == l.b) bad("a shell without faces"); if (w.S.f.empty()) { const size_t n = (size_t)std::min(l.b - l.a, 4096); w.S.f.reserve(n); w.S.e.reserve(3 * n); w.S.v.reserve(2 * n); } std::unordered_set<int> seen;  // (a face written twice is taken once)
    for (int i = l.a; i < l.b; ++i) { if (F.p[(size_t)i].t != 'r') bad("a face is missing"); if (!seen.insert(F.p[(size_t)i].a).second) { ++w.mended; continue; } face(w, F.p[(size_t)i].a, fwd, k, small); } }

  static void turnFace(Face& f) { f.flip = !f.flip; for (Ring& r : f.rings) { std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; } }

  // vertices that are one point though the file has them twice; edges that are one though every face has its own
  static void sew(Out& w, double small) { Solid& S = w.S; std::vector<int> to(S.v.size()); std::vector<size_t> o(S.v.size()); for (size_t i = 0; i < o.size(); ++i) { o[i] = i; to[i] = (int)i; } std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return S.v[a].p.x < S.v[b].p.x; });
    for (size_t i = 0; i < o.size(); ++i) for (size_t j = i + 1; j < o.size() && S.v[o[j]].p.x - S.v[o[i]].p.x <= small; ++j) if (to[o[j]] == (int)o[j] && dist(S.v[o[i]].p, S.v[o[j]].p) <= small) to[o[j]] = to[o[i]];
    for (Edge& e : S.e) { e.v0 = to[(size_t)e.v0]; e.v1 = to[(size_t)e.v1]; } for (Face& f : S.f) for (Ring& r : f.rings) if (r.pole >= 0) r.pole = to[(size_t)r.pole];
    std::map<std::pair<int, int>, std::vector<int>> by; for (size_t i = 0; i < S.e.size(); ++i) by[{std::min(S.e[i].v0, S.e[i].v1), std::max(S.e[i].v0, S.e[i].v1)}].push_back((int)i); std::vector<int> et(S.e.size()); std::vector<char> back(S.e.size(), 0); for (size_t i = 0; i < et.size(); ++i) et[i] = (int)i;
    for (auto& g : by) for (size_t i = 0; i < g.second.size(); ++i) for (size_t j = i + 1; j < g.second.size(); ++j) { const int a = g.second[i], b = g.second[j]; if (et[(size_t)a] != a || et[(size_t)b] != b) continue; const Edge&x = S.e[(size_t)a], &y = S.e[(size_t)b]; const bool closed = x.v0 == x.v1; const P3 m = y.c.eval(0.5 * (y.t0 + y.t1)); double best = 1e300; for (int k = 0; k <= 64; ++k) best = std::min(best, dist(m, x.c.eval(x.t0 + (x.t1 - x.t0) * k / 64.0)));
        double len = 0; { P3 q = x.c.eval(x.t0); for (int k = 1; k <= 64; ++k) { const P3 z = x.c.eval(x.t0 + (x.t1 - x.t0) * k / 64.0); len = std::max(len, dist(q, z)); q = z; } } if (best > 0.51 * len + small) continue; // (then the nearest point properly)
        { double l = x.t0, h = x.t1; int bk = 0; double bd = 1e300; for (int k = 0; k <= 64; ++k) { const double d = dist(m, x.c.eval(l + (h - l) * k / 64.0)); if (d < bd) { bd = d; bk = k; } } double p = l + (h - l) * std::max(0, bk - 1) / 64.0, q = l + (h - l) * std::min(64, bk + 1) / 64.0; for (int it = 0; it < 80; ++it) { const double u = p + (q - p) / 3, v = q - (q - p) / 3; if (dist(m, x.c.eval(u)) < dist(m, x.c.eval(v))) q = v; else p = u; } if (dist(m, x.c.eval(0.5 * (p + q))) > small) continue; }
        bool rev = x.v0 != y.v0; if (closed) { P3 d; const P3 p = y.c.eval(y.t0 + 0.1 * (y.t1 - y.t0)); double t = 0, bd = 1e300; for (int k = 0; k <= 64; ++k) { const double u = x.t0 + (x.t1 - x.t0) * k / 64.0; if (dist(p, x.c.eval(u)) < bd) { bd = dist(p, x.c.eval(u)); t = u; } } (void)d; rev = t - x.t0 > 0.5 * (x.t1 - x.t0); } et[(size_t)b] = a; back[(size_t)b] = rev; ++w.mended; }
    for (Face& f : S.f) for (Ring& r : f.rings) for (Half& h : r.h) if (et[(size_t)h.e] != h.e) { if (back[(size_t)h.e]) h.rev = !h.rev; h.e = et[(size_t)h.e]; } }
  // each edge by two halves, one each way
  static std::string count(const Out& w, std::vector<std::array<int, 2>>& n) { n.assign(w.S.e.size(), {0, 0}); for (const Face& f : w.S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e][h.rev]; size_t once = 0, twice = 0, many = 0; for (const auto& x : n) { const int t = x[0] + x[1]; if (t == 1) ++once; else if (t == 2 && x[0] != 1) ++twice; else if (t > 2) ++many; }
    if (many) return "an edge of more than two faces (" + std::to_string(many) + " edges)"; if (once) return "not closed: " + std::to_string(once) + " edges of one face only"; if (twice) return "faces that disagree which way they look (" + std::to_string(twice) + " edges)"; return ""; }
  // A hole that is told as a second outer border: on a plane, a ring inside the largest one that runs the same way as that one, with no other
  // ring between them. As it stands, what the hole cuts out would count twice. The ring is turned, and with it the faces that hang on it; only
  // where every edge still has its two ways after that. (An island in a hole lies in two rings, a part beside the first in none: both stay.)
  static int turnHoles(Solid& S) {
    std::vector<std::vector<char>> bad_(S.f.size()); bool any = false;
    for (size_t f = 0; f < S.f.size(); ++f) { const Face& F = S.f[f]; bad_[f].assign(F.rings.size(), 0); if (F.s.kind != Surf::Plane || F.rings.size() < 2) continue;
      std::vector<std::vector<UV>> q(F.rings.size()); std::vector<double> A(F.rings.size(), 0), len(F.rings.size(), 0); size_t top = 0;
      for (size_t r = 0; r < q.size(); ++r) { for (const Half& h : F.rings[r].h) { const Edge& e = S.e[(size_t)h.e]; const int n = e.c.kind == Curve::Line ? 1 : 24; for (int i = 0; i < n; ++i) { const double x = (double)i / n; const P3 l = F.s.f.local(e.c.eval(e.t0 + (e.t1 - e.t0) * (h.rev ? 1 - x : x))); q[r].push_back({l.x, l.y}); } }
        const size_t n = q[r].size(); for (size_t i = 0; i < n; ++i) { const UV &a = q[r][i], &b = q[r][(i + 1) % n], &o = q[r][0]; A[r] += 0.5 * ((a.u - o.u) * (b.v - o.v) - (a.v - o.v) * (b.u - o.u)); len[r] += std::hypot(b.u - a.u, b.v - a.v); } if (std::fabs(A[r]) > std::fabs(A[top])) top = r; }
      auto in = [&](size_t r, size_t o) { const auto& c = q[o]; const size_t n = c.size(); for (const UV& p : q[r]) { bool x = false; for (size_t i = 0; i < n; ++i) { const UV &a = c[i], &b = c[(i + 1) % n]; if ((a.v > p.v) != (b.v > p.v) && p.u < a.u + (b.u - a.u) * (p.v - a.v) / (b.v - a.v)) x = !x; } if (!x) return false; } return true; };
      for (size_t r = 0; r < q.size(); ++r) { if (r == top || q[r].size() < 2 || (A[r] > 0) != (A[top] > 0) || std::fabs(A[r]) < 1e-3 * len[r] * len[r] || !in(r, top)) continue; bool between = false; for (size_t o = 0; o < q.size() && !between; ++o) between = o != r && o != top && std::fabs(A[o]) > std::fabs(A[r]) && in(r, o); if (!between) bad_[f][r] = 1, any = true; } }
    if (!any) return 0;
    std::vector<std::vector<std::array<int, 2>>> ef(S.e.size()); for (size_t f = 0; f < S.f.size(); ++f) for (size_t r = 0; r < S.f[f].rings.size(); ++r) for (const Half& h : S.f[f].rings[r].h) ef[(size_t)h.e].push_back({(int)f, (int)r});
    auto turned = [](Ring& r) { std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; };
    // each lot of faces that hangs on such rings alone; one that is met by a ring of another kind belongs to the rest, and is left
    int n = 0; std::vector<char> face(S.f.size(), 0); std::vector<std::vector<char>> done = bad_; for (auto& d : done) std::fill(d.begin(), d.end(), 0);
    for (size_t f0 = 0; f0 < S.f.size(); ++f0) for (size_t r0 = 0; r0 < bad_[f0].size(); ++r0) { if (!bad_[f0][r0] || done[f0][r0]) continue; std::vector<std::array<int, 2>> rings, st{{(int)f0, (int)r0}}; std::vector<int> faces; done[f0][r0] = 1; bool sound = true;
        while (!st.empty()) { const auto x = st.back(); st.pop_back(); const bool hole = bad_[(size_t)x[0]][(size_t)x[1]]; if (hole) rings.push_back(x);
          for (const Half& h : S.f[(size_t)x[0]].rings[(size_t)x[1]].h) for (const auto& o : ef[(size_t)h.e]) { if (done[(size_t)o[0]][(size_t)o[1]]) continue; if (bad_[(size_t)o[0]][(size_t)o[1]]) { done[(size_t)o[0]][(size_t)o[1]] = 1; st.push_back(o); continue; }
              bool mixed = false; for (char b : bad_[(size_t)o[0]]) mixed = mixed || b; if (mixed) { sound = false; continue; } if (!face[(size_t)o[0]]) { face[(size_t)o[0]] = 1; faces.push_back(o[0]); } for (size_t r = 0; r < S.f[(size_t)o[0]].rings.size(); ++r) if (!done[(size_t)o[0]][r]) { done[(size_t)o[0]][r] = 1; st.push_back({o[0], (int)r}); } } }
        if (!sound) continue; for (const auto& x : rings) turned(S.f[(size_t)x[0]].rings[(size_t)x[1]]); for (int f : faces) turnFace(S.f[(size_t)f]); n += (int)rings.size(); }
    return n; }
  // An edge that a face of a sphere or a torus runs both ways (its seam) lies within that face. Where it does not, the face as it stands is the rest
  // of the surface beyond its rings: the rings have the way of the shell, so it is the normal that is the other way. (The lip of a cup, a quarter of
  // a tube, in a shell whose other faces are all told inside out: its ring was turned with them, its normal kept, and the other three quarters read)
  static int turnSeams(Solid& S) { int n = 0;
    for (size_t f = 0; f < S.f.size(); ++f) { Face& F = S.f[f]; if (F.s.kind != Surf::Sphere && F.s.kind != Surf::Torus) continue; std::map<int, int> way; for (const Ring& r : F.rings) for (const Half& h : r.h) way[h.e] |= h.rev ? 2 : 1;
      int in = 0, out = 0; std::unique_ptr<Domain> D; for (const auto& w : way) { if (w.second != 3) continue; if (!D) D.reset(new Domain(faceDomain(S, (int)f))); const Edge& e = S.e[(size_t)w.first]; for (double x : {0.29, 0.5, 0.71}) { const int k = D->where(e.c.eval(e.t0 + (e.t1 - e.t0) * x), std::max(S.tol, e.tol)); if (k > 0) ++in; else if (k < 0) ++out; } }
      if (out && in) bad("a seam that is partly beyond the border of its face"); if (out) { F.flip = !F.flip; ++n; } }
    return n; }
  // an edge of 2 n halves: n edges, the halves paired round it (each face with the next one, material between them)
  static bool split(Out& w) { Solid& S = w.S; std::vector<std::vector<std::array<int, 3>>> u(S.e.size()); for (size_t f = 0; f < S.f.size(); ++f) for (size_t r = 0; r < S.f[f].rings.size(); ++r) for (size_t h = 0; h < S.f[f].rings[r].h.size(); ++h) u[(size_t)S.f[f].rings[r].h[h].e].push_back({(int)f, (int)r, (int)h});
    const size_t n = S.e.size(); for (size_t e = 0; e < n; ++e) { if (u[e].size() <= 2) continue; if (u[e].size() % 2) return false; P3 d; const Edge E = S.e[e]; const double t = E.t0 + 0.47 * (E.t1 - E.t0); const P3 p = E.c.eval(t), p2 = E.c.eval(t + 1e-6 * (E.t1 - E.t0)); d = unit(p2 - p); P3 x = anyPerp(d), y = cross(d, x); struct A { double a; bool rev; std::array<int, 3> k; }; std::vector<A> v;
      for (const auto& k : u[e]) { const Face& f = S.f[(size_t)k[0]]; const bool rev = f.rings[(size_t)k[1]].h[(size_t)k[2]].rev; const UV q = f.s.nearest(p); const P3 nn = f.s.normal(q.u, q.v) * (f.flip ? -1.0 : 1.0), in = cross(nn, d * (rev ? -1.0 : 1.0)); v.push_back({std::atan2(dot(in, y), dot(in, x)), rev, k}); }
      std::sort(v.begin(), v.end(), [](const A& a, const A& b) { return a.a < b.a; }); size_t s = 0; while (s < v.size() && !v[s].rev) ++s; if (s == v.size()) return false; // (material lies behind the outer normal: counterclockwise about d after a face run along d backwards)
      for (size_t i = 0; i < v.size(); i += 2) { const A&a = v[(s + i) % v.size()], &b = v[(s + i + 1) % v.size()]; if (!a.rev || b.rev) return false; if (!i) continue; S.e.push_back(E); w.swapped.push_back(0); for (const A* q : {&a, &b}) S.f[(size_t)q->k[0]].rings[(size_t)q->k[1]].h[(size_t)q->k[2]].e = (int)S.e.size() - 1; } }
    return true; }

  // places inside the pieces of a B-spline edge between its knots: degree + 1 in each where there are few pieces, fewer where there are many, at
  // least the middle of each (as many as 512 in all, evenly). Seven places along the edge do not see a control point that runs off between them (a
  // file with one point far off was read as sound, its volume 1e27 for 48), nor an edge of a real file that is 8 times as far off its face
  // between them (rhino_made4/loft_turned_diff_box.step)
  static std::vector<double> between(const Edge& e) { std::vector<double> m; if (e.c.kind != Curve::BSpline) return m; const std::vector<double>& t = e.c.k.t; std::vector<double> b; double last = e.t0; b.push_back(last);
    for (size_t i = 0; i < t.size(); ++i) { if (!(t[i] > last)) continue; last = std::min(t[i], e.t1); b.push_back(last); if (!(last < e.t1)) break; } if (last < e.t1) b.push_back(e.t1);
    const size_t spans = b.size() - 1; const int n = std::max(1, std::min(e.c.k.deg + 1, (int)(48 / spans))); if (spans <= 1 && n <= 3) return m;
    for (size_t i = 0; i < spans; ++i) for (int j = 0; j < n; ++j) m.push_back(b[i] + (b[i + 1] - b[i]) * (j + 0.5) / n);
    if (m.size() > 512) { std::vector<double> q; for (size_t i = 0; i < 512; ++i) q.push_back(m[i * m.size() / 512]); m.swap(q); } return m; }
  // how often a ring goes round the axis of a cylinder or a cone (+ the way of the frame); false when it comes too near the axis to tell. On a
  // cylinder the rings of a face go round as often one way as the other; on a cone, but for one ring, when the face holds the apex
  static bool turnsRound(const Solid& S, const Surf& s, const Ring& r, double small, int& turns) {
    double sum = 0; bool ok = true; auto angle = [&](const Edge& e, double t, double& a) { const P3 d = e.c.eval(t) - s.f.o; const double x = dot(d, s.f.x), y = dot(d, s.f.y); if (!(std::fabs(x) > small || std::fabs(y) > small || std::hypot(x, y) > small)) ok = false; a = std::atan2(y, x); };
    auto step = [&](auto&& step, const Edge& e, double t0, double t1, double a0, double a1, int depth) -> void {
      double d = std::remainder(a1 - a0, TWO_PI); if (std::fabs(d) > TWO_PI / 3 && depth < 12 && ok) { double am; const double tm = 0.5 * (t0 + t1); angle(e, tm, am); step(step, e, t0, tm, a0, am, depth + 1); step(step, e, tm, t1, am, a1, depth + 1); return; } sum += d; };
    for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; std::vector<double> t = between(e); for (int k = 0; k <= 16; ++k) t.push_back(e.t0 + (e.t1 - e.t0) * k / 16.0); std::sort(t.begin(), t.end());
      std::vector<double> a(t.size()); for (size_t i = 0; i < t.size(); ++i) angle(e, t[i], a[i]); if (!ok) return false;
      const double before = sum; for (size_t i = 0; i + 1 < t.size(); ++i) step(step, e, t[i], t[i + 1], a[i], a[i + 1], 0); if (h.rev) sum = 2 * before - sum; }
    if (!ok) return false; const double w = sum / TWO_PI; turns = (int)std::lround(w); return std::fabs(w - turns) < 0.25; }
  // how far p is from a point of the surface, found by a few Gauss-Newton steps from q (moved there), done as soon as that is no more than
  // enough: never less than the distance of p from the surface
  static double above(const Surf& s, const P3& p, UV& q, double enough) { if (s.kind != Surf::BSpline) return std::fabs(s.side(p)); double d = 1e300;
    for (int it = 0;; ++it) { P3 D[5]; const P3 e = s.evalB(q.u, q.v, it < 4 ? D : nullptr) - p; d = norm(e); if (d <= enough || it == 4) return d;
      const double a = dot(D[0], D[0]), b = dot(D[0], D[1]), c = dot(D[1], D[1]), g0 = dot(e, D[0]), g1 = dot(e, D[1]), det = a * c - b * b; if (!(det > 1e-14 * a * c)) return d;
      q.u -= (g0 * c - g1 * b) / det; q.v -= (a * g1 - b * g0) / det;
      if (s.closedU) q.u = s.ku.lo() + std::fmod(std::fmod(q.u - s.ku.lo(), s.periodU()) + s.periodU(), s.periodU()); if (s.closedV) q.v = s.kv.lo() + std::fmod(std::fmod(q.v - s.kv.lo(), s.periodV()) + s.periodV(), s.periodV());
      q.u = std::min(std::max(q.u, s.ku.lo()), s.ku.hi()); q.v = std::min(std::max(q.v, s.kv.lo()), s.kv.hi()); } }
  // the tolerances, as measured. (The places between the seven: where a point of the surface near by is no farther than what was measured, the
  // nearest point need not be looked for; the same as looking for it everywhere, and far quicker. On a free-form surface also two places for every
  // span of its knots the edge passes: how far a surface that was fitted is off goes up and down from span to span, and a straight edge has no knots
  // of its own to tell: 5e-8 was measured for 5e-7)
  static double measure(Solid& S) { double gap = 0; for (Vertex& v : S.v) v.tol = S.tol; auto raise = [](double& a, double b) { a = std::max(a, b); };
    for (Edge& e : S.e) { e.tol = S.tol; raise(S.v[(size_t)e.v0].tol, dist(e.c.eval(e.t0), S.v[(size_t)e.v0].p)); raise(S.v[(size_t)e.v1].tol, dist(e.c.eval(e.t1), S.v[(size_t)e.v1].p)); }
    for (Face& f : S.f) { const fvol::Finder fi(f.s, S.tol); UV hint; bool have = false; Follow line(f.s); auto off = [&](const P3& p) { if (f.s.kind != Surf::BSpline) return std::fabs(f.s.side(p)); if (!have || !line.is(hint, p)) hint = fi.at(p, have ? &hint : nullptr); have = true; return dist(f.s.evalB(hint.u, hint.v, nullptr), p); };
      for (const Ring& r : f.rings) { have = false; if (r.pole >= 0) raise(S.v[(size_t)r.pole].tol, off(S.v[(size_t)r.pole].p)); for (const Half& h : r.h) { Edge& e = S.e[(size_t)h.e]; double d = 0; const std::vector<double> mid = between(e); size_t k = h.rev ? mid.size() : 0; UV was; double tw = 0;
          for (int i = 0; i <= 6; ++i) { const double x = i / 6.0, t = e.t0 + (e.t1 - e.t0) * (h.rev ? 1 - x : x); const P3 pt = e.c.eval(t); const bool told = i && line.at(t, pt, hint); const double q = told ? line.eps : off(pt); if (!i && line.eps <= S.tol) line.from(e.c, t, hint); raise(d, q); if (i == 0) raise(S.v[(size_t)(h.rev ? e.v1 : e.v0)].tol, q); if (i == 6) raise(S.v[(size_t)(h.rev ? e.v0 : e.v1)].tol, q);
            const UV hk = hint; const bool hv = have; const size_t k0 = k; UV lh = hint; auto more = [&](double x) { const P3 p = e.c.eval(x); if (line.at(x, p, lh)) return; if (have) { const double top = std::max(d, e.tol); if (above(f.s, p, lh, top) <= top) return; } raise(d, off(p)); lh = hint; };
            if (h.rev) for (; k > 0 && mid[k - 1] >= t - (e.t1 - e.t0) / 6.0; --k) more(mid[k - 1]); else for (; k < mid.size() && mid[k] <= t + (e.t1 - e.t0) / 6.0; ++k) more(mid[k]);
            if (i > 0 && f.s.kind == Surf::BSpline) { auto spans = [](const Knots& K, double a, double b) { if (a > b) std::swap(a, b); return (int)(std::lower_bound(K.t.begin(), K.t.end(), b) - std::upper_bound(K.t.begin(), K.t.end(), a)); };
              const int n = 2 * (std::min(24, std::max(0, spans(f.s.ku, was.u, hk.u)) + std::max(0, spans(f.s.kv, was.v, hk.v))) + 1); if (n > (int)(k > k0 ? k - k0 : k0 - k)) { lh = was; for (int j = 0; j < n; ++j) more(tw + (t - tw) * (j + 0.5) / n); } }
            was = hk; tw = t; hint = hk; have = hv; } raise(e.tol, d); } } }
    for (const Vertex& v : S.v) raise(gap, v.tol); for (const Edge& e : S.e) raise(gap, e.tol); return gap; }

  // loose edges and vertices: onto their surfaces, where that is clear. Returns how many edges were replaced
  int tighten(Solid& S, double size) const {
    const double loose = O.tighten * size, eps = std::min(1e-9, 0.1 * O.tighten) * size; std::vector<std::array<int, 2>> ef(S.e.size(), {-1, -1}); std::vector<std::vector<int>> vf(S.v.size()), ve(S.v.size());
    for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) { if (r.pole >= 0) vf[(size_t)r.pole].push_back((int)f); for (const Half& h : r.h) { ef[(size_t)h.e][ef[(size_t)h.e][0] >= 0] = (int)f; for (int v : {S.e[(size_t)h.e].v0, S.e[(size_t)h.e].v1}) if (std::find(vf[(size_t)v].begin(), vf[(size_t)v].end(), (int)f) == vf[(size_t)v].end()) vf[(size_t)v].push_back((int)f); } }
    for (size_t e = 0; e < S.e.size(); ++e) { ve[(size_t)S.e[e].v0].push_back((int)e); if (S.e[e].v1 != S.e[e].v0) ve[(size_t)S.e[e].v1].push_back((int)e); }
    std::vector<char> moved(S.v.size(), 0), redo(S.e.size(), 0); std::vector<P3> to(S.v.size()); for (size_t e = 0; e < S.e.size(); ++e) redo[e] = S.e[e].tol > loose && ef[e][0] != ef[e][1] && ef[e][1] >= 0;
    for (size_t v = 0; v < S.v.size(); ++v) { to[v] = S.v[v].p; if (!(S.v[v].tol > loose) || vf[v].size() < 2) continue; P3 p = S.v[v].p; std::vector<UV> h(vf[v].size()); bool first = true; double far = 0;  // (the least step onto all the surfaces, by the eigenvectors of the sum of n n^T; a direction no surface tells is left alone)
      for (int it = 0; it < 12; ++it) { double A[3][3] = {}, V[3][3], b[3] = {0, 0, 0}; far = 0; for (size_t i = 0; i < vf[v].size(); ++i) { const Surf& s = S.f[(size_t)vf[v][i]].s; h[i] = s.nearest(p, first ? nullptr : &h[i]); const P3 n = s.normal(h[i].u, h[i].v); const double d = dot(p - s.eval(h[i].u, h[i].v), n), w[3] = {n.x, n.y, n.z}; far = std::max(far, std::fabs(d)); for (int a = 0; a < 3; ++a) { b[a] -= w[a] * d; for (int c = 0; c < 3; ++c) A[a][c] += w[a] * w[c]; } }
        first = false; if (far <= 1e-3 * eps) break; eigen<3>(A, V); const double top = std::max(A[0][0], std::max(A[1][1], A[2][2])); double st[3] = {0, 0, 0}; for (int k = 0; k < 3; ++k) if (A[k][k] > 1e-3 * top) { const double q = (V[0][k] * b[0] + V[1][k] * b[1] + V[2][k] * b[2]) / A[k][k]; for (int a = 0; a < 3; ++a) st[a] += q * V[a][k]; } p = p + P3{st[0], st[1], st[2]}; }
      if (far <= 10 * eps && dist(p, S.v[v].p) <= 5 * S.v[v].tol) { to[v] = p; moved[v] = 1; } }
    int n = 0; for (size_t i = 0; i < S.e.size(); ++i) { Edge& e = S.e[i]; if (!redo[i]) continue; const P3 a = to[(size_t)e.v0], b = to[(size_t)e.v1]; Curve c; double s0 = 0, s1 = 0; if (!curveOfSurfaces(S.f[(size_t)ef[i][0]].s, S.f[(size_t)ef[i][1]].s, e.c, e.t0, e.t1, a, b, 5 * std::max(e.tol, std::max(S.v[(size_t)e.v0].tol, S.v[(size_t)e.v1].tol)), eps, c, s0, s1)) continue; e.c = std::move(c); e.t0 = s0; e.t1 = s1; ++n; redo[i] = 2; }
    // (a vertex moves only with all its edges: one that stays as it was must still end there)
    for (size_t v = 0; v < S.v.size(); ++v) { if (!moved[v]) continue; for (int k : ve[v]) { Edge& e = S.e[(size_t)k]; if (redo[(size_t)k] == 2) continue; if (e.v0 == e.v1 && e.c.kind != Curve::Circle && e.c.kind != Curve::Ellipse) continue; Edge q = e; try { if (range(q, to[(size_t)e.v0], to[(size_t)e.v1], e.v0 == e.v1, 0) || std::fabs((q.t1 - q.t0) - (e.t1 - e.t0)) > 0.1 * (e.t1 - e.t0)) continue; e = std::move(q); } catch (const Bad&) {} } S.v[v].p = to[v]; }
    return n; }

  // sheet: an edge of one face is a piece of the rim; the shell keeps the way it looks in the file, and has no volume
  void check(Out& w, StepSolid& R, bool sheet = false) { Solid& S = w.S; if (!w.one.empty()) { std::vector<int> to(S.v.size()); for (size_t i = 0; i < to.size(); ++i) to[i] = (int)i; auto root = [&](int i) { while (to[(size_t)i] != i) i = to[(size_t)i]; return i; }; for (const auto& o : w.one) { const int a = root(o[0]), b = root(o[1]); to[(size_t)std::max(a, b)] = std::min(a, b); } for (Edge& e : S.e) { e.v0 = root(e.v0); e.v1 = root(e.v1); } for (Face& f : S.f) for (Ring& r : f.rings) if (r.pole >= 0) r.pole = root(r.pole); }
    const Box B = fvol::edgeBox(S); const double size = B.size(); if (!(size > 0) || !std::isfinite(size)) bad("a solid without a size"); S.tol = O.tol * size;
    std::vector<std::array<int, 2>> n; std::string open = count(w, n);
    auto broken = [&]() { for (const Face& f : S.f) for (const Ring& r : f.rings) for (size_t i = 0; i < r.h.size(); ++i) { const Half&a = r.h[i], &b = r.h[(i + 1) % r.h.size()]; const Edge&x = S.e[(size_t)a.e], &y = S.e[(size_t)b.e]; if ((a.rev ? x.v0 : x.v1) != (b.rev ? y.v1 : y.v0)) return true; } return false; };
    // (a sheet whose rings hang together: sewn only where that makes a sheet. Walls that touch in a line, as those of a curve that passes a point twice, are written with an edge each, and stay so)
    const bool held = sheet && open.substr(0, 3) == "not" && !broken(); Out was; if (held) was = w;
    if (open.substr(0, 3) == "not" || broken()) { for (double k : {1e-7, 1e-6, 1e-5}) { sew(w, k * size); open = count(w, n); if ((sheet || open.substr(0, 3) != "not") && !broken()) break; } if (broken()) bad("a ring of edges that do not meet"); }
    if (held && open.substr(0, 3) == "an ") { w = std::move(was); open = count(w, n); }
    if (open.substr(0, 3) == "an ") { if (split(w)) open = count(w, n); }
    // the faces of one shell, joined over their edges; each looks as its neighbour does. What disagrees is the way round of the rings: a face of a
    // sphere or a torus keeps the way it looks (its normal), for the test by the parameters below does not see it there, and a ring turned with
    // its normal would be the rest of the surface beyond the ring (a torus less a box: 3,336 for 6,534 from one flag of a bound)
    std::vector<std::vector<std::pair<int, bool>>> ef(S.e.size()); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) ef[(size_t)h.e].push_back({(int)f, h.rev});
    std::vector<int> comp(S.f.size(), -1); std::vector<char> turn(S.f.size(), 0); int nc = 0;  // (turn: unused but for the walk)
    for (size_t s = 0; s < S.f.size(); ++s) if (comp[s] < 0) { std::vector<int> st{(int)s}; comp[s] = nc; while (!st.empty()) { const int f = st.back(); st.pop_back(); for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) for (const auto& o : ef[(size_t)h.e]) if (o.first != f && comp[(size_t)o.first] < 0) { comp[(size_t)o.first] = nc; turn[(size_t)o.first] = turn[(size_t)f] ^ (o.second == h.rev); st.push_back(o.first); } } ++nc; }
    if (sheet && open.substr(0, 3) == "not") { bool two = false; for (const auto& x : n) two = two || (x[0] + x[1] == 2 && x[0] != 1); open = two ? "faces that disagree" : ""; }
    if (open.substr(0, 3) == "fac") { // ring by ring (a bound told the wrong way is one ring): the fewer of each lot that hangs together are turned
      std::vector<size_t> first(S.f.size() + 1, 0); for (size_t f = 0; f < S.f.size(); ++f) first[f + 1] = first[f] + S.f[f].rings.size(); const size_t nr = first.back();
      std::vector<std::vector<std::pair<int, bool>>> er(S.e.size()); for (size_t f = 0; f < S.f.size(); ++f) for (size_t r = 0; r < S.f[f].rings.size(); ++r) for (const Half& h : S.f[f].rings[r].h) er[(size_t)h.e].push_back({(int)(first[f] + r), h.rev});
      std::vector<int> rc(nr, -1); std::vector<char> rt(nr, 0); std::vector<int> many, all; std::vector<size_t> ringFace(nr); for (size_t f = 0; f < S.f.size(); ++f) for (size_t r = first[f]; r < first[f + 1]; ++r) ringFace[r] = f;
      for (size_t s0 = 0; s0 < nr; ++s0) if (rc[s0] < 0) { const int c = (int)many.size(); many.push_back(0); all.push_back(0); std::vector<size_t> st{s0}; rc[s0] = c;
          while (!st.empty()) { const size_t x = st.back(); st.pop_back(); ++all[(size_t)c]; many[(size_t)c] += rt[x]; const size_t f = ringFace[x]; for (const Half& h : S.f[f].rings[x - first[f]].h) for (const auto& o : er[(size_t)h.e]) if (rc[(size_t)o.first] < 0) { rc[(size_t)o.first] = c; rt[(size_t)o.first] = rt[x] ^ (o.second == h.rev); st.push_back((size_t)o.first); } } }
      // which side of each lot is turned: the fewer rings; as many on both sides, the one that leaves fewer faces with some rings turned and some
      // not (a cone between two planes, one ring each way round on either side of it)
      std::vector<int> split1(many.size(), 0), split0(many.size(), 0); for (size_t f = 0; f < S.f.size(); ++f) { std::map<int, std::array<int, 2>> in; for (size_t r = first[f]; r < first[f + 1]; ++r) ++in[rc[r]][rt[r]]; const int n = (int)(first[f + 1] - first[f]);
        for (const auto& q : in) { if (q.second[1] > 0 && q.second[1] < n) ++split1[(size_t)q.first]; if (q.second[0] > 0 && q.second[0] < n) ++split0[(size_t)q.first]; } }
      for (size_t x = 0; x < nr; ++x) { const size_t c = (size_t)rc[x]; if (2 * many[c] > all[c] || (2 * many[c] == all[c] && split0[c] < split1[c])) rt[x] ^= 1; }
      // as many on both sides, and a cylinder or a cone tells: the side after which its rings go round no more than they may (a cone between two
      // planes with the flag of one of its own two rings told the wrong way: the plane was turned, and the cone read as 32.99 for 32.46)
      { std::vector<std::vector<size_t>> of(many.size()); for (size_t x = 0; x < nr; ++x) if (2 * many[(size_t)rc[x]] == all[(size_t)rc[x]]) of[(size_t)rc[x]].push_back(x);
        std::vector<int> wr(nr, 0); std::vector<char> wk(S.f.size(), 0); bool any = false; for (const auto& o : of) any = any || !o.empty();
        // and a plane whose rings go round its normal (as the file tells it) the right way is not turned (a ball cut by a plane, the flag of the
        // ring of the ball told the wrong way: the disc was turned, and the cap cut off was read for the ball, 0.072 for 0.184)
        std::vector<double> area(any ? nr : 0, 0.0); if (any) for (size_t f = 0; f < S.f.size(); ++f) { const Face& F = S.f[f]; if (F.s.kind != Surf::Plane) continue; wk[f] = 3; const P3 up = F.flip ? F.s.f.z * -1 : F.s.f.z;
            for (size_t r = first[f]; r < first[f + 1]; ++r) { P3 nw{0, 0, 0}; P3 last{0, 0, 0}; bool started = false; P3 p0{0, 0, 0}; for (const Half& h : F.rings[r - first[f]].h) { const Edge& e = S.e[(size_t)h.e]; std::vector<double> t = between(e); for (int k = 0; k <= 16; ++k) t.push_back(e.t0 + (e.t1 - e.t0) * k / 16.0); std::sort(t.begin(), t.end()); if (h.rev) std::reverse(t.begin(), t.end());
                for (double x : t) { const P3 q = e.c.eval(x); if (!started) { p0 = q; started = true; } else nw = nw + cross(last - p0, q - p0); last = q; } } area[r] = 0.5 * dot(nw, up); } }
        if (any) for (size_t f = 0; f < S.f.size(); ++f) { const Surf& s = S.f[f].s; if (s.kind != Surf::Cylinder && s.kind != Surf::Cone) continue; bool known = true; for (size_t r = first[f]; r < first[f + 1]; ++r) known = known && turnsRound(S, s, S.f[f].rings[r - first[f]], 1e-9 * size, wr[r]); wk[f] = known ? (s.kind == Surf::Cylinder ? 1 : 2) : 0; }
        auto off = [&](size_t f) { if (!wk[f]) return 0; if (wk[f] == 3) { double t = 0; for (size_t r = first[f]; r < first[f + 1]; ++r) t += rt[r] ? -area[r] : area[r]; return t > 0 ? 0 : 1; } int t = 0; for (size_t r = first[f]; r < first[f + 1]; ++r) t += rt[r] ? -wr[r] : wr[r]; return (wk[f] == 1 ? t != 0 : std::abs(t) >= 2) ? 1 : 0; };
        for (const auto& o : of) { if (o.empty()) continue; std::vector<size_t> fs; for (size_t x : o) if (wk[ringFace[x]]) fs.push_back(ringFace[x]); if (fs.empty()) continue; std::sort(fs.begin(), fs.end()); fs.erase(std::unique(fs.begin(), fs.end()), fs.end());
          int was = 0; for (size_t f : fs) was += off(f); for (size_t x : o) rt[x] ^= 1; int now = 0; for (size_t f : fs) now += off(f); if (!(now < was)) for (size_t x : o) rt[x] ^= 1; } }
      for (size_t f = 0; f < S.f.size(); ++f) { size_t k = 0; for (size_t r = first[f]; r < first[f + 1]; ++r) k += rt[r]; if (!k) continue; ++w.mended;
        if (k == S.f[f].rings.size() && S.f[f].s.kind != Surf::Sphere && S.f[f].s.kind != Surf::Torus) { turnFace(S.f[f]); continue; }  // (all of it: as it was; the test by the parameters puts its normal right)
        for (size_t r = first[f]; r < first[f + 1]; ++r) if (rt[r]) { Ring& q = S.f[f].rings[r - first[f]]; std::reverse(q.h.begin(), q.h.end()); for (Half& h : q.h) h.rev = !h.rev; } }
      open = count(w, n); if (sheet && open.substr(0, 3) == "not") { bool two = false; for (const auto& x : n) two = two || (x[0] + x[1] == 2 && x[0] != 1); open = two ? "a sheet of one side only" : ""; } }
    if (!open.empty()) bad(open);
    if (!sheet) w.mended += turnHoles(S);
    // the rings of a face of a cylinder go round it as often one way as the other, of a cone too but for one when the face holds the apex
    for (const Face& f : S.f) if (f.s.kind == Surf::Cylinder || f.s.kind == Surf::Cone) { int t = 0; bool known = true; for (const Ring& r : f.rings) { int k = 0; if (r.h.empty() || !turnsRound(S, f.s, r, 1e-9 * size, k)) { known = false; break; } t += k; }
      if (known && (f.s.kind == Surf::Cylinder ? t != 0 : std::abs(t) >= 2)) bad("rings that go round a cylinder or a cone the same way"); }
    { // an edge that runs far beyond what the box of the solid was taken from, along its surfaces (a control point 1e29 away along the axis of a cylinder)
      Box D = B; for (const Edge& e : S.e) for (double x : between(e)) D.add(e.c.eval(x)); if (!(D.size() <= 2 * size)) bad("an edge that runs far beyond the rest of the solid");
      // and a free-form surface whose control points stand 10,000 times as far off: what it holds cannot be measured (a sphere with one point 2e9 away)
      const P3 c = (B.lo + B.hi) * 0.5; for (const Face& f : S.f) for (const P3& p : f.s.cp) if (!(dist(p, c) <= 1e4 * size)) bad("a free-form surface that runs far beyond the solid"); }
    double gap = measure(S); R.fileGap = gap; if (O.tighten > 0 && gap > O.tighten * size) { R.tightened = tighten(S, size); if (R.tightened) { for (Edge& e : S.e) if (e.c.kind == Curve::BSpline) mendKnots(e.c); } if (R.tightened) gap = measure(S); }
    R.gap = gap; if (!(gap <= O.gapMost * size)) bad("an edge or a vertex " + std::to_string(gap / size) + " of the size of the solid away from its surface");
    if (!sheet) w.mended += turnSeams(S);
    // the volume of each shell: the outer one looks out, the voids look in
    const P3 c = (B.lo + B.hi) * 0.5; std::vector<double> vol((size_t)nc, 0), big((size_t)nc, 0); fvol::Ahead A(S, c, size); double gross = 0; P3 out{0, 0, 0}; for (size_t f = 0; f < S.f.size(); ++f) { const fvol::FaceMeasure m = A.at(f); if (!m.ok) bad("a face that cannot be measured: " + std::string(m.why)); vol[(size_t)comp[f]] += m.vol3 / 3; gross += std::fabs(m.vol3 / 3); out = out + m.n; if (m.uv < 0 && S.f[f].s.kind != Surf::Sphere && S.f[f].s.kind != Surf::Torus) { S.f[f].flip = !S.f[f].flip; ++w.mended; } }
    // the outer normals of a closed solid add up to nothing (what the faces hold is shut): more than its gaps can give is a face whose rings do not
    // hold what was meant (a sphere of two halves, one with its pole moved off: read 93,276 for 91,952)
    if (!sheet) { double gaps = 0; for (const Edge& e : S.e) { P3 p = e.c.eval(e.t0); for (int k = 1; k <= 8; ++k) { const P3 q = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 8.0); gaps += dist(p, q) * e.tol; p = q; } }
      if (!(norm(out) <= 1e-4 * size * size + 4 * gaps)) bad("faces whose outer normals do not add up to nothing: what they hold is not shut"); }
    if (!sheet) {
    size_t outer = 0; for (size_t i = 1; i < vol.size(); ++i) if (std::fabs(vol[i]) > std::fabs(vol[outer])) outer = i; std::vector<char> back((size_t)nc, 0); bool voids = false; for (int k : w.shellOf) if (k > 0) voids = true;
    std::vector<int> first((size_t)nc, 1 << 30); for (size_t f = 0; f < S.f.size(); ++f) first[(size_t)comp[f]] = std::min(first[(size_t)comp[f]], w.shellOf[f]);
    if (voids) for (size_t i = 0; i < vol.size(); ++i) back[i] = first[i] > 0 ? vol[i] > 0 : vol[i] < 0; else if (vol[outer] < 0) for (char& b : back) b = 1;
    double V = 0; for (size_t i = 0; i < vol.size(); ++i) V += back[i] ? -vol[i] : vol[i]; bool any = false; for (size_t f = 0; f < S.f.size(); ++f) if (back[(size_t)comp[f]]) { turnFace(S.f[f]); any = true; } if (any) ++w.mended;
    if (!(V > 1e-9 * gross) || !(V > 1e-12 * size * size * size)) bad("a solid without a volume"); /* (and no more than a sliver far thinner than its tolerance: a whole torus of one face, its seams told the other way, was read as 1e-17) */ /* (what the faces add up to is no more than their round-off: 2e-15 was read, from a face of a sphere told the other way) */ R.volume = V; }
    // a free form that is a ball, read as one, with its seam from pole to pole a ring of its own: that lies anywhere on the ball now, a slit that bounds nothing
    for (Face& f : S.f) if (f.s.kind == Surf::Sphere) f.rings.erase(std::remove_if(f.rings.begin(), f.rings.end(), [&](const Ring& r) { if (r.h.empty()) return false; std::map<int, int> n; for (const Half& h : r.h) n[h.e] += h.rev ? -1 : 1; for (const auto& q : n) if (q.second) return false;
        for (const auto& q : n) { const Edge& e = S.e[(size_t)q.first]; for (int k = 1; k <= 5; ++k) { const P3 p = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 6); if (dist(f.s.eval(0, f.s.nearest(p, nullptr).v), p) > std::max(e.tol, 1e-7 * size)) return true; } } return false; }), f.rings.end());
    // a closed surface with nothing but a point for a border is the whole surface
    for (Face& f : S.f) { bool e = false; for (const Ring& r : f.rings) if (!r.h.empty()) e = true; if (!e) f.rings.clear(); }
    std::vector<int> used(S.v.size(), -1); auto mark = [&](int v) { used[(size_t)v] = 0; }; for (const Edge& e : S.e) { mark(e.v0); mark(e.v1); } for (const Face& f : S.f) for (const Ring& r : f.rings) if (r.pole >= 0) mark(r.pole);
    std::vector<int> eu(S.e.size(), -1); { std::vector<Edge> ke; for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) eu[(size_t)h.e] = 0; for (size_t i = 0; i < S.e.size(); ++i) if (!eu[i]) { eu[i] = (int)ke.size(); ke.push_back(std::move(S.e[i])); } S.e.swap(ke); for (Face& f : S.f) for (Ring& r : f.rings) for (Half& h : r.h) h.e = eu[(size_t)h.e]; }
    std::vector<Vertex> kv; for (size_t i = 0; i < S.v.size(); ++i) if (!used[i]) { used[i] = (int)kv.size(); kv.push_back(S.v[i]); } S.v.swap(kv); for (Edge& e : S.e) { e.v0 = used[(size_t)e.v0]; e.v1 = used[(size_t)e.v1]; } for (Face& f : S.f) for (Ring& r : f.rings) if (r.pole >= 0) r.pole = used[(size_t)r.pole]; }

  void solid(const Rec& r, StepSolid& R) { Out w; double small = 0; if (r.type == "BREP_WITH_VOIDS" && F.arg(r, 1).t == 'r' && F.arg(r, 2).t == 'l') { shell(w, ref(r, 1), true, 0, small); const Par l = F.arg(r, 2); int k = 1; for (int i = l.a; i < l.b; ++i) if (F.p[(size_t)i].t == 'r') shell(w, F.p[(size_t)i].a, true, k++, small); } else shell(w, ref(r, 1), true, 0, small);
    R.fileFaces = (int)w.S.f.size(); check(w, R); R.mended = w.mended; R.s = std::move(w.S); R.s.unitInMetres = U.metres; R.s.unit = U.name; }
  void sheet(int shellId, StepSolid& R) { Out w; shell(w, shellId, true, 0, 0); R.fileFaces = (int)w.S.f.size(); check(w, R, true); R.mended = w.mended; R.s = std::move(w.S); R.s.unitInMetres = U.metres; R.s.unit = U.name; }
};

// ---- units
inline double unitValue(const File& F, int id, bool angle, std::string& name, int depth = 0) {  // in metres or radians; 0: no such unit
  if (depth > 6) return 0; const Rec* si = F.rec(id, "SI_UNIT"); const Rec* cv = F.rec(id, "CONVERSION_BASED_UNIT"); if (!F.rec(id, angle ? "PLANE_ANGLE_UNIT" : "LENGTH_UNIT") && !(si && depth)) return 0;
  if (cv) { const Par m = F.arg(*cv, 1); if (m.t != 'r') return 0; for (int i = F.head(m.a); i >= 0; i = F.r[(size_t)i].next) { const Rec& q = F.r[(size_t)i]; if (q.b - q.a < 2) continue; Par v = F.arg(q, 0); if (v.t == 'y' && v.b == v.a + 1) v = F.p[(size_t)v.a]; const Par u = F.arg(q, 1); if (v.t != 'n' || u.t != 'r') continue; std::string in; const double b = unitValue(F, u.a, angle, in, depth + 1); if (b > 0 && v.d > 0 && std::isfinite(v.d * b)) { name = std::string(F.text(F.arg(*cv, 0))); for (char& c : name) if (c >= 'A' && c <= 'Z') c = (char)(c - 'A' + 'a'); return v.d * b; } } return 0; }
  if (!si) return 0; const Par p = F.arg(*si, 0); const sv u = F.text(F.arg(*si, 1)); if (u != (angle ? "RADIAN" : "METRE")) return 0; if (p.t != 'e') { name = angle ? "radian" : "metre"; return 1; }
  static const struct { const char* n; const char* s; double v; } T[] = {{"MILLI", "millimetre", 1e-3}, {"CENTI", "centimetre", 1e-2}, {"DECI", "decimetre", 1e-1}, {"MICRO", "micrometre", 1e-6}, {"NANO", "nanometre", 1e-9}, {"KILO", "kilometre", 1e3}, {"HECTO", "hectometre", 1e2}, {"DECA", "decametre", 10}, {"PICO", "picometre", 1e-12}};
  for (const auto& t : T) if (F.text(p) == t.n) { name = t.s; return t.v; } return 0; }
inline Units unitsOf(const File& F, int context) { Units u; const Rec* g = F.rec(context, "GLOBAL_UNIT_ASSIGNED_CONTEXT"); if (!g) return u; const Par l = F.arg(*g, 0); if (l.t != 'l') return u;
  for (int i = l.a; i < l.b; ++i) if (F.p[(size_t)i].t == 'r') { std::string n; double v = unitValue(F, F.p[(size_t)i].a, false, n); if (v > 0) { u.metres = v; u.name = n; } v = unitValue(F, F.p[(size_t)i].a, true, n); if (v > 0) u.radians = v; } return u; }

// ---- where the solids stand
struct Places { // (a DRAUGHTING_MODEL holds a saved view or a drawing: it shows the parts again, mapped as parts are, and gives them no place)
  const File& F; std::unordered_map<int, std::vector<int>> repsOf; std::unordered_map<int, int> contextOf, same; std::unordered_map<int, std::vector<std::pair<int, Move>>> up;  // a representation -> what it stands in, and how
  std::unordered_map<int, Units> units; Units any;
  int root(int x) { for (;;) { auto i = same.find(x); if (i == same.end() || i->second == x) return x; x = i->second; } }
  static bool isRep(const Rec& r) { return r.type.find("REPRESENTATION") != sv::npos && r.type.find("RELATIONSHIP") == sv::npos && r.type.find("CONTEXT") == sv::npos && r.type.find("ITEM") == sv::npos && r.type.find("DEFINITION") == sv::npos && r.type.find("MAP") == sv::npos; }
  Units of(int rep) { auto i = contextOf.find(rep); if (i == contextOf.end()) return any; auto u = units.find(i->second); Units q = u != units.end() ? u->second : (units[i->second] = unitsOf(F, i->second)); return q.metres > 0 ? q : any; }
  Units ofItem(int item) { auto i = repsOf.find(item); if (i != repsOf.end()) for (int r : i->second) { const Units u = of(r); if (u.metres > 0) return u; } return any; }
  Places(const File& f, bool placed, const Builder& B) : F(f) {
    std::vector<std::pair<int, int>> mapped; std::unordered_map<int, int> pdOf;
    for (const auto& en : F.ents) for (int i = en.second; i >= 0; i = F.r[(size_t)i].next) { const Rec& r = F.r[(size_t)i];
      if (isRep(r) && F.arg(r, 1).t == 'l') { const Par l = F.arg(r, 1); for (int j = l.a; j < l.b; ++j) if (F.p[(size_t)j].t == 'r') { repsOf[F.p[(size_t)j].a].push_back(en.first); if (placed && !F.rec(en.first, "DRAUGHTING_MODEL") && F.rec(F.p[(size_t)j].a, "MAPPED_ITEM")) mapped.push_back({en.first, F.p[(size_t)j].a}); } if (F.arg(r, 2).t == 'r') contextOf[en.first] = F.arg(r, 2).a; }
      else if (r.type == "GLOBAL_UNIT_ASSIGNED_CONTEXT" && !(any.metres > 0)) any = unitsOf(F, en.first);
      else if (placed && r.type == "SHAPE_REPRESENTATION_RELATIONSHIP" && F.r[(size_t)en.second].next < 0 && F.arg(r, 2).t == 'r' && F.arg(r, 3).t == 'r') { const int a = root(F.arg(r, 2).a), b = root(F.arg(r, 3).a); if (a != b) same[a] = b; }
      else if (placed && r.type == "SHAPE_DEFINITION_REPRESENTATION" && F.arg(r, 0).t == 'r' && F.arg(r, 1).t == 'r') { const Rec* p = F.rec(F.arg(r, 0).a, "PRODUCT_DEFINITION_SHAPE"); if (p && F.arg(*p, 2).t == 'r') pdOf[F.arg(r, 1).a] = F.arg(*p, 2).a; } }
    if (!placed) return;
    auto scale = [&](int child, int parent) { const double a = of(child).metres, b = of(parent).metres; return a > 0 && b > 0 ? a / b : 1.0; };
    auto in = [&](int item, int rep) { auto i = repsOf.find(item); return i != repsOf.end() && std::find(i->second.begin(), i->second.end(), rep) != i->second.end(); };
    for (const auto& en : F.ents) { const Rec* cd = F.rec(en.first, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"); if (!cd || F.arg(*cd, 0).t != 'r' || F.arg(*cd, 1).t != 'r') continue; const int rel = F.arg(*cd, 0).a; const Rec* rr = F.rec(rel, "REPRESENTATION_RELATIONSHIP"), *wt = F.rec(rel, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"), *ps = F.rec(F.arg(*cd, 1).a, "PRODUCT_DEFINITION_SHAPE"); if (!rr || !wt || !ps || F.arg(*wt, 0).t != 'r' || F.arg(*rr, 2).t != 'r' || F.arg(*rr, 3).t != 'r' || F.arg(*ps, 2).t != 'r') continue;
      const Rec* us = F.rec(F.arg(*ps, 2).a, "NEXT_ASSEMBLY_USAGE_OCCURRENCE"), *it = F.rec(F.arg(*wt, 0).a, "ITEM_DEFINED_TRANSFORMATION"); if (!it || F.arg(*it, 2).t != 'r' || F.arg(*it, 3).t != 'r') continue; const int r1 = F.arg(*rr, 2).a, r2 = F.arg(*rr, 3).a; int child = r1; if (us && F.arg(*us, 4).t == 'r') { auto b = pdOf.find(r2); auto a = pdOf.find(r1); if (!(a != pdOf.end() && a->second == F.arg(*us, 4).a) && b != pdOf.end() && b->second == F.arg(*us, 4).a) child = r2; }
      const int parent = child == r1 ? r2 : r1; int a1 = F.arg(*it, 2).a, a2 = F.arg(*it, 3).a; const bool p1 = in(a1, parent), p2 = in(a2, parent), c2 = in(a2, child); if ((p1 && !p2) || (c2 && !p2 && !p1)) std::swap(a1, a2);
      Move k; k.k = scale(child, parent); up[root(child)].push_back({parent, then(then(ofFrame(B.placement(a2)), k), inverse(ofFrame(B.placement(a1))))}); }
    for (const auto& m : mapped) { const Rec* mi = F.rec(m.second, "MAPPED_ITEM"); if (F.arg(*mi, 1).t != 'r' || F.arg(*mi, 2).t != 'r') continue; const Rec* mp = F.rec(F.arg(*mi, 1).a, "REPRESENTATION_MAP"); if (!mp || F.arg(*mp, 0).t != 'r' || F.arg(*mp, 1).t != 'r') continue; const int child = F.arg(*mp, 1).a, to = F.arg(*mi, 2).a; Move t; const Rec* op = F.rec(to, "CARTESIAN_TRANSFORMATION_OPERATOR_3D");
      if (op) { // name, description?, axis1, axis2, origin, scale, axis3 (written whole or in parts): by what the references are
        const Rec* q = op; std::vector<int> dirs; int org = -1; double s = 1; std::vector<const Rec*> parts; for (int i = F.head(to); i >= 0; i = F.r[(size_t)i].next) parts.push_back(&F.r[(size_t)i]); (void)q; for (const Rec* z : parts) for (int i = z->a; i < z->b; ++i) { const Par& v = F.p[(size_t)i]; if (v.t == 'r') { if (F.rec(v.a, "DIRECTION")) dirs.push_back(v.a); else if (F.rec(v.a, "CARTESIAN_POINT")) org = v.a; } else if (v.t == 'n' && v.d > 0) s = v.d; } if (org < 0) continue; Frame f; f.o = B.point(org); if (dirs.size() >= 3) { const P3 x = B.direction(dirs[0]); f = frameOf(f.o, B.direction(dirs[2]), &x); } t = ofFrame(f); t.k = s; }
      else if (F.rec(to, "AXIS2_PLACEMENT_3D")) t = ofFrame(B.placement(to)); else continue;
      if (isCamera(F.arg(*mp, 0).a)) continue;  // a saved view of the part, mapped as a part is, from a camera where a part has its placement: it moves nothing, and what it shows is read where it stands
      Move k; k.k = scale(child, m.first); up[root(child)].push_back({m.first, then(then(t, k), inverse(ofFrame(B.placement(F.arg(*mp, 0).a))))}); } }
  bool isCamera(int id) const { for (int i = F.head(id); i >= 0; i = F.r[(size_t)i].next) if (F.r[(size_t)i].type.substr(0, 12) == "CAMERA_MODEL") return true; return false; }
  void walk(int rep, const Move& m, int depth, size_t most, std::vector<std::pair<int, Move>>& out) { if (out.size() >= most) return; auto i = up.find(root(rep)); if (i == up.end() || depth > 32) { out.push_back({rep, m}); return; } for (const auto& p : i->second) walk(p.first, then(p.second, m), depth + 1, most, out); }
};

inline std::vector<StepSolid> readAll(const std::string& text, const ReadOptions& O, bool sheets) {
  if (text.size() > 2000000000) throw FastError("input", "a STEP file of more than 2 GB"); File F; F.x = text; std::vector<StepSolid> out;
  try { Parser(F).run(); Builder B(F, O); std::unique_ptr<Places> P; try { P = std::make_unique<Places>(F, O.placed, B); } catch (const Bad& e) { throw FastError("input", "STEP: the assembly cannot be followed: " + e.m); }
    double angle = -1;
    for (const auto& en : F.ents) { const Rec* s = nullptr; for (int i = en.second; i >= 0; i = F.r[(size_t)i].next) { const Rec& r = F.r[(size_t)i]; if (sheets) { if (r.type == "SHELL_BASED_SURFACE_MODEL") s = &r; } else if (r.type == "MANIFOLD_SOLID_BREP" || r.type == "FACETED_BREP") { if (!s) s = &r; } else if (r.type == "BREP_WITH_VOIDS") s = &r; } if (!s) continue;
     std::vector<int> shells; if (sheets) { const Par l = F.arg(*s, 1); if (l.t == 'l') for (int i = l.a; i < l.b; ++i) if (F.p[(size_t)i].t == 'r') shells.push_back(F.p[(size_t)i].a); } else shells.push_back(-1);
     for (int sh : shells) {
      if (out.size() >= O.mostSolids) throw FastError("budget", "STEP: more solids than allowed"); StepSolid R; R.id = en.first; if (F.arg(*s, 0).t == 's') R.name = std::string(F.text(F.arg(*s, 0))); B.U = P->ofItem(en.first); if (B.U.radians != angle) { B.made.clear(); angle = B.U.radians; }
      try { if (sheets) B.sheet(sh, R); else B.solid(*s, R); R.ok = true; } catch (const Bad& e) { R.why = e.m; R.s = Solid(); } catch (const FastError& e) { R.why = e.what(); R.s = Solid(); }
      if (!O.placed || !R.ok) { out.push_back(std::move(R)); continue; }
      std::vector<std::pair<int, Move>> at; auto ri = P->repsOf.find(en.first); if (ri != P->repsOf.end()) for (int rp : ri->second) if (P->up.count(P->root(rp))) { P->walk(rp, Move(), 0, O.mostSolids - out.size() + 1, at); break; }
      if (at.empty()) { out.push_back(std::move(R)); continue; } if (out.size() + at.size() > O.mostSolids) throw FastError("budget", "STEP: more solids than allowed"); size_t cps = 0; for (const Face& f : R.s.f) cps += f.s.cp.size() + 1; for (const Edge& e : R.s.e) cps += e.c.cp.size() + 1;
      for (const auto& a : at) { B.points += cps; if (B.points > O.mostPoints) throw FastError("budget", "STEP: more is placed than allowed"); StepSolid Q = R; a.second.solid(Q.s); Q.volume *= a.second.k * a.second.k * a.second.k; Q.gap *= a.second.k; const Units u = P->of(a.first); if (u.metres > 0) { Q.s.unitInMetres = u.metres; Q.s.unit = u.name; } out.push_back(std::move(Q)); } } }
  } catch (const Bad& e) { throw FastError("input", "STEP: " + e.m); }
  return out; }
}  // namespace fin

inline std::vector<StepSolid> readStepFast(const std::string& text, const ReadOptions& O = {}) { std::vector<StepSolid> out = fin::readAll(text, O, false);
  if (out.empty()) throw FastError("input", "STEP: the file holds no solid (no MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS or FACETED_BREP)");
  return out; }

inline std::vector<StepSolid> readSheetsFast(const std::string& text, const ReadOptions& O = {}) { return fin::readAll(text, O, true); }

inline std::vector<Solid> solidsOfStepFast(const std::string& text, const ReadOptions& O = {}) { std::vector<Solid> r; for (StepSolid& s : readStepFast(text, O)) { if (!s.ok) throw FastError("input", "STEP: solid #" + std::to_string(s.id) + ": " + s.why); r.push_back(std::move(s.s)); } return r; }

}  // namespace fb
