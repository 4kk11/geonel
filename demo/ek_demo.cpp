// ek_demo.cpp - the fast engine for the demo in a browser (demo/README.md): the solids stay in the module, triangles come out.
// (Texts in, texts out, for a program: tools/wasm/.) demo/worker.js is the only one that calls this.
//
//   ek_put(side, kind, fit, p, n)   a (0) or b (1): kind 0 a STEP file (its first solid), else a simple solid. Its middle goes to the
//                                   origin; fit > 0: scaled to that size
//   ek_sweep(side, d, n)            a or b by a sweep, not moved: d: rails (1, 2), corners, closed, section, size, twist (radians), keep the height, points
//                                   of a rail, their coordinates one rail after the other
//   ek_solve(op, m)                 a op b, b moved by m: origin, x, y, z, scale (13 doubles). op: 0 union, 1 intersection, 2 difference, 3 a alone
//   ek_fillet(p, n, r)              n edges of the result of ek_solve rounded
//   ek_mesh(what)                   0 a, 1 b, 2 the result, 3 the rounded result: the triangles and the edges (ek_data)
//   ek_write(what)                  as a STEP file: ek_data(6)
// Each answers 1 or 0; ek_json: what is told of it.
#include "fast/fb_entry.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_sweep.hpp"
#include <chrono>
#include <cstring>
#include <emscripten/emscripten.h>
using namespace fb;

namespace {
Solid g_s[4]; std::vector<int> g_from[4]; std::string g_json, g_text;  // g_from: of every face, 0 from a, 1 from b, 2 a blend
std::vector<float> g_p, g_n, g_l; std::vector<unsigned> g_t, g_le; std::vector<unsigned char> g_o;

double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
std::string str(const std::string& s) { std::string o = "\""; for (unsigned char c : s) { if (c == '"' || c == '\\') { o += '\\'; o += (char)c; } else if (c < 32) o += ' '; else o += (char)c; } return o + "\""; }
std::string num(double v) { if (!std::isfinite(v)) return "null"; char b[40]; std::snprintf(b, sizeof b, "%.12g", v); return b; }
int no(const std::string& kind, const std::string& why) { g_json = "{\"ok\": false, \"kind\": " + str(kind) + ", \"why\": " + str(why) + "}"; return 0; }
template <class F> int guarded(F f) { try { return f(); } catch (const FastError& e) { return no(e.kind, e.what()); } catch (const std::exception& e) { return no("internal", e.what()); } }

bool same(const P3& a, const P3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
bool same(const Surf& a, const Surf& b) { return a.kind == b.kind && a.r == b.r && a.r2 == b.r2 && a.cp.size() == b.cp.size() && (a.kind == Surf::BSpline ? same(a.cp[0], b.cp[0]) && same(a.cp.back(), b.cp.back()) && same(a.cp[a.cp.size() / 2], b.cp[b.cp.size() / 2]) : same(a.f.o, b.f.o) && same(a.f.z, b.f.z) && same(a.f.x, b.f.x)); }

Solid simple(int kind) {
  const Frame F; switch (kind) {
    case 1: return makeBox(F, 20, 20, 16);
    case 2: return makeCylinder(F, 6, 26);
    case 3: return makeCone(F, 10, 3, 20);
    case 4: return makeSphere(F, 9);
    case 5: return makeTorus(F, 9, 3.5);
    case 6: return makeBumpy(F, 24, 24, {8, 14, 3, 9, 12, 22, 2, 10, 5, 0, 24, 13, 9, 6, 15, 7});
    case 7: return makePrism(F, {{0, 0}, {26, 0}, {26, 10}, {10, 10}, {10, 26}, {0, 26}}, {}, 0, 12);
    case 8: return makePrism(F, {{0, 0}, {24, 0}, {24, 12}, {0, 12}}, {0, 1, 0, 1}, 0, 8);
    default: throw FastError("input", "no such solid"); } }
// a section that stands at the start of the rail (its middle on it), or from one rail to the other
Path section(int kind, const Frame& f, double r) {
  switch (kind) {
    case 0: return circlePath(f, r);
    case 1: return outlinePath(f, {{-r, -r}, {r, -r}, {r, r}, {-r, r}});
    case 2: return outlinePath(f, {{-r, -0.4 * r}, {r, -0.4 * r}, {r, 0.4 * r}, {-r, 0.4 * r}}, {0, 1, 0, 1});
    case 3: { std::vector<P3> c; for (int i = 0; i < 10; ++i) { const double q = (i % 2 ? 0.55 : 1.2) * r, a = i * PI / 5; c.push_back(f.at(q * std::cos(a), q * std::sin(a), 0)); } return splinePath(c, 3, true); }
    default: return outlinePath(f, {{-r, -r}, {r, -r}, {r, -0.4 * r}, {-0.4 * r, -0.4 * r}, {-0.4 * r, r}, {-r, r}}); } }
Path between(int kind, const Frame& f, double w, double h) {  // from (0, 0) to (w, 0), of the height h
  switch (kind) {
    case 0: { const double b = std::min(0.95, 2 * h / w); return outlinePath(f, {{0, 0}, {w, 0}}, {0, b}); }
    case 1: return outlinePath(f, {{0, 0}, {w, 0}, {w, h}, {0, h}});
    case 2: { const double b = std::min(1.0, h / w); return outlinePath(f, {{0, 0}, {w, 0}}, {b, b}); }
    default: { Path p = splinePath({f.at(w, 0, 0), f.at(0.75 * w, 2 * h, 0), f.at(0.5 * w, -1.2 * h, 0), f.at(0.25 * w, 2 * h, 0), f.at(0, 0, 0)}); const Path q = linePath({f.at(0, 0, 0), f.at(0, -0.8 * h, 0), f.at(w, -0.8 * h, 0), f.at(w, 0, 0)}); p.insert(p.end(), q.begin(), q.end()); return p; } } }
Box seen(const Solid& S) { Box b; const SolidMesh M = meshSolid(S); for (const FaceMesh& f : M.f) for (const P3& p : f.p) b.add(p); return b; }
std::string told(const Solid& S, double volume) { size_t e = 0; for (const Edge& x : S.e) e += x.v0 >= 0 || x.v1 >= 0; return "\"faces\": " + std::to_string(S.f.size()) + ", \"edges\": " + std::to_string(e) + ", \"volume\": " + num(volume); }
}  // namespace

extern "C" {
EMSCRIPTEN_KEEPALIVE const char* ek_json() { return g_json.data(); }
EMSCRIPTEN_KEEPALIVE size_t ek_json_size() { return g_json.size(); }

EMSCRIPTEN_KEEPALIVE int ek_put(int side, int kind, double fit, const char* p, size_t n) {
  return guarded([&] {
    if (side < 0 || side > 1) return no("input", "no such side"); Solid S; size_t many = 1; double metres = 0.001; std::string unit = "millimetre";
    if (kind == 0) { std::vector<StepSolid> v = readStepFast(std::string(p, n)); many = v.size(); std::string why = "the file holds no solid"; bool have = false; for (StepSolid& s : v) if (s.ok && !have) { S = std::move(s.s); have = true; } else if (!s.ok) why = s.why; if (!have) return no("read", why); if (S.unitInMetres > 0) { metres = S.unitInMetres; unit = S.unit; } }
    else S = simple(kind);
    const Box b = seen(S); Frame m; const double k = fit > 0 && b.size() > 0 ? fit / b.size() : 1; m.o = (b.lo + b.hi) * (-0.5 * k); S = moved(S, m, k); S.unitInMetres = metres; S.unit = unit;
    const double v = fastVolume(S); if (!(v > 0)) return no("read", "its volume is not told"); g_s[side] = std::move(S); g_from[side].assign(g_s[side].f.size(), side);
    g_json = "{\"ok\": true, \"solids\": " + std::to_string(many) + ", \"unit\": " + str(unit) + ", \"size\": " + num(b.size() * k) + ", " + told(g_s[side], v) + "}"; return 1; }); }

EMSCRIPTEN_KEEPALIVE int ek_sweep(int side, const double* d, int n) {
  return guarded([&] {
    if (side < 0 || side > 1 || n < 8) return no("input", "no such side"); const int rails = (int)d[0], m = (int)d[7]; const bool corners = d[1] != 0, closed = d[2] != 0; const int kind = (int)d[3]; const double r = d[4]; SweepOptions o; o.twist = d[5]; o.keepHeight = d[6] != 0; if (rails < 1 || rails > 2 || m < 2 || n != 8 + 3 * rails * m || !(r > 0)) return no("input", "the points do not agree with their number");
    std::vector<P3> c[2]; for (int k = 0; k < rails; ++k) for (int i = 0; i < m; ++i) { const double* q = d + 8 + 3 * (k * m + i); c[k].push_back({q[0], q[1], q[2]}); } Path a[2]; for (int k = 0; k < rails; ++k) { a[k] = corners ? linePath(c[k], closed) : splinePath(c[k], 3, closed); if (a[k].empty()) return no("input", "a rail of too few points"); }
    const P3 T = fsweep::way(a[0][0], false), p = fsweep::first(a[0][0]); SweepReport q; Solid S; double ms = 0; auto run = [&](auto f) { const double t = now(); S = f(); ms = now() - t; };
    if (rails == 1) { if (corners && closed) { const P3 h = (fsweep::first(a[0][0]) + fsweep::last(a[0][0])) * 0.5; const Path z = section(kind, frameZ(h, T, {0, 0, 1}), r); run([&] { return fastSweep1(a[0], z, o, &q); }); } else { const Path z = section(kind, frameZ(p, T, {0, 0, 1}), r); run([&] { return fastSweep1(a[0], z, o, &q, 0); }); } }
    else { o.twist = 0; const P3 b = fsweep::first(a[1][0]), g = T + fsweep::way(a[1][0], false); const double w = dist(p, b); if (!(w > 1e-9)) return no("rails", "the rails start at one point"); Frame f; f.o = p; f.x = (b - p) * (1 / w); f.z = g - f.x * dot(g, f.x); if (!(norm(f.z) > 1e-6)) return no("rails", "no direction leads the section"); f.z = unit(f.z); f.y = cross(f.z, f.x); const Path z = between(kind, f, w, r); run([&] { return fastSweep2(a[0], a[1], z, o, &q); }); }
    const double v = fastVolume(S); if (!(v > 0)) return no("check", "its volume is not told"); S.unit = "millimetre"; S.unitInMetres = 0.001; g_s[side] = std::move(S); g_from[side].assign(g_s[side].f.size(), side); std::string line = "["; for (int k = 0; k < rails; ++k) for (const Strand& x : a[k]) { const int h = x.c.kind == Curve::Line ? 1 : 80; for (int i = 0; i < h; ++i) for (int e = 0; e < 2; ++e) { const P3 y = x.c.eval(x.t0 + (x.t1 - x.t0) * (i + e) / h); line += (line.size() > 1 ? "," : "") + num(y.x) + "," + num(y.y) + "," + num(y.z); } }
    g_json = "{\"ok\": true, \"solids\": 1, \"unit\": \"millimetre\", \"size\": 34, \"sweepMs\": " + num(ms) + ", \"spans\": " + std::to_string(q.spans) + ", " + told(g_s[side], v) + ", \"rails\": " + line + "]}"; return 1; }); }

EMSCRIPTEN_KEEPALIVE int ek_solve(int op, const double* m) {
  g_s[2] = g_s[3] = Solid(); g_from[2].clear();
  return guarded([&] {
    if (op == 3) { if (g_s[0].f.empty()) return no("input", "there is no solid"); g_s[2] = g_s[0]; g_from[2] = g_from[0]; std::string e; for (const EdgeInfo& x : filletEdges(g_s[2])) e += (e.empty() ? "" : ", ") + std::to_string(x.kind); g_json = "{\"ok\": true, \"empty\": false, " + told(g_s[2], fastVolume(g_s[2])) + ", \"kinds\": [" + e + "]}"; return 1; }
    if (op < 0 || op > 2) return no("input", "no such operation"); const Op o = op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference; const Solid& A = g_s[0]; if (A.f.empty() || g_s[1].f.empty()) return no("input", "two solids are expected");
    Frame f; f.o = {m[0], m[1], m[2]}; f.x = {m[3], m[4], m[5]}; f.y = {m[6], m[7], m[8]}; f.z = {m[9], m[10], m[11]}; const Solid B = moved(g_s[1], f, m[12]);
    const double t0 = now(); bool touching = false; Options bo; bo.merge = 1; bo.apart = &touching; Also also; also.op = o == Op::Intersection ? Op::Difference : Op::Intersection; Solid R = fastBoolean(A, B, o, bo, &also); const double t1 = now();
    // the checks of fb_entry.hpp that need no file: what is possible, and the sum with the companion
    const Middle M = middle({&A, &B}); const double VA = volumeFrom(A, M.c, M.size), VB = volumeFrom(B, M.c, M.size), sum = VA + VB, eps = 1e-5 * sum, v = R.f.empty() ? 0 : volumeFrom(R, M.c, M.size), lo = o == Op::Union ? std::max(VA, VB) : o == Op::Difference ? std::max(0.0, VA - VB) : 0, hi = o == Op::Union ? sum : o == Op::Difference ? VA : std::min(VA, VB);
    if (!std::isfinite(v) || v < lo - eps || v > hi + eps) return no("sums", "the volume of the result is not possible for this operation");
    double off = -1; if (also.ok) { const double c = also.s.f.empty() ? 0 : volumeFrom(also.s, M.c, M.size); off = std::fabs(v + c - (o == Op::Union ? sum : VA)) / sum; if (!(off <= 1e-5)) return no("sums", "the volumes of the result and of its companion miss the sum"); }
    const double t2 = now(); R.unit = A.unit; R.unitInMetres = A.unitInMetres; for (const Face& q : R.f) { int from = 0; for (const Face& b : B.f) if (same(q.s, b.s)) from = 1; for (const Face& a : A.f) if (same(q.s, a.s)) from = 0; g_from[2].push_back(from); }
    g_s[2] = std::move(R); std::string e = "["; if (!g_s[2].f.empty()) for (const EdgeInfo& x : filletEdges(g_s[2])) e += (e.size() > 1 ? ", " : "") + std::to_string(x.kind); 
    g_json = std::string("{\"ok\": true, \"empty\": ") + (g_s[2].f.empty() ? "true" : "false") + ", \"touching\": " + (touching ? "true" : "false") + ", " + told(g_s[2], v) + ", \"sums\": " + num(off) + ", \"ms\": " + num(t1 - t0) + ", \"checkMs\": " + num(t2 - t1) + ", \"kinds\": " + e + "]}"; return 1; }); }

EMSCRIPTEN_KEEPALIVE int ek_fillet(const int* e, int n, double r) {
  g_s[3] = Solid(); g_from[3].clear();
  return guarded([&] {
    const Solid& A = g_s[2]; if (A.f.empty()) return no("input", "there is no solid"); std::vector<FilletPick> P; for (int i = 0; i < n; ++i) P.push_back({e[i], r}); FilletReport q; const double t0 = now(); Solid R = fastFillet(A, P, {}, &q); const double t1 = now(), v = fastVolume(R); if (!(v > 0)) return no("check", "the volume of the result is not told");
    R.unit = A.unit; R.unitInMetres = A.unitInMetres; for (size_t f = 0; f < R.f.size(); ++f) { int from = f < q.blend.size() && q.blend[f] ? 2 : 0; if (!from) for (size_t a = 0; a < A.f.size(); ++a) if (same(A.f[a].s, R.f[f].s)) from = g_from[2][a]; g_from[3].push_back(from); }
    g_s[3] = std::move(R); g_json = "{\"ok\": true, " + told(g_s[3], v) + ", \"rounded\": " + std::to_string(q.edges) + ", \"ms\": " + num(t1 - t0) + "}"; return 1; }); }

EMSCRIPTEN_KEEPALIVE int ek_mesh(int what) {
  return guarded([&] {
    if (what < 0 || what > 3) return no("input", "no such solid"); const Solid& S = g_s[what]; const double t0 = now(); const SolidMesh M = meshSolid(S); const double t1 = now(); g_p.clear(); g_n.clear(); g_l.clear(); g_t.clear(); g_le.clear(); g_o.clear(); int failed = 0;
    for (size_t f = 0; f < M.f.size(); ++f) { const FaceMesh& m = M.f[f]; failed += !m.ok; const unsigned b = (unsigned)(g_p.size() / 3); for (size_t i = 0; i < m.p.size(); ++i) { for (double x : {m.p[i].x, m.p[i].y, m.p[i].z}) g_p.push_back((float)x); for (double x : {m.n[i].x, m.n[i].y, m.n[i].z}) g_n.push_back((float)x); g_o.push_back((unsigned char)g_from[what][f]); } for (int i : m.tri) g_t.push_back(b + (unsigned)i); }
    std::vector<char> seam(S.e.size(), 0); for (const Face& f : S.f) { std::map<int, int> u; for (const Ring& r : f.rings) for (const Half& h : r.h) if (++u[h.e] == 2) seam[(size_t)h.e] = 1; }  // (the seam of a cylinder is no line one sees)
    for (size_t e = 0; e < M.e.size(); ++e) { if (seam[e]) continue; const auto& l = M.e[e]; for (size_t i = 1; i < l.size(); ++i) { for (const P3& p : {l[i - 1], l[i]}) for (double x : {p.x, p.y, p.z}) g_l.push_back((float)x); g_le.push_back((unsigned)e); } }
    g_json = "{\"ok\": true, \"triangles\": " + std::to_string(g_t.size() / 3) + ", \"failed\": " + std::to_string(failed) + ", \"ms\": " + num(t1 - t0) + "}"; return 1; }); }

EMSCRIPTEN_KEEPALIVE int ek_write(int what) {
  return guarded([&] {
    if (what < 0 || what > 3 || g_s[what].f.empty()) return no("input", "there is no solid"); const Solid& S = g_s[what]; WriteOptions W; W.name = "geonel demo"; WriteReport q; g_text = writeStepFast(S, W, &q); double v = 0; size_t n = 0; for (StepSolid& s : readStepFast(g_text)) { if (!s.ok) return no("back", s.why); n += s.s.f.size(); toUnit(s.s, S.unitInMetres, S.unit); v += fastVolume(s.s); }
    const double want = fastVolume(S); if (n != q.faces || !(std::fabs(v - want) <= 1e-5 * want)) return no("back", "the file, read back, is another solid"); g_json = "{\"ok\": true, \"faces\": " + std::to_string(n) + "}"; return 1; }); }

// 0 points, 1 normals, 2 triangles, 3 where the face of a point is from, 4 pieces of edges, 5 the edge of each, 6 the text of ek_write. In bytes
EMSCRIPTEN_KEEPALIVE const void* ek_data(int k) { return k == 0 ? (const void*)g_p.data() : k == 1 ? (const void*)g_n.data() : k == 2 ? (const void*)g_t.data() : k == 3 ? (const void*)g_o.data() : k == 4 ? (const void*)g_l.data() : k == 5 ? (const void*)g_le.data() : (const void*)g_text.data(); }
EMSCRIPTEN_KEEPALIVE size_t ek_data_size(int k) { return k == 0 ? 4 * g_p.size() : k == 1 ? 4 * g_n.size() : k == 2 ? 4 * g_t.size() : k == 3 ? g_o.size() : k == 4 ? 4 * g_l.size() : k == 5 ? 4 * g_le.size() : g_text.size(); }
}
