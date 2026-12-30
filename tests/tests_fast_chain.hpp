// tests_fast_chain.hpp — the machinery of tools/fb/fb_chain.cpp and tests/tests_fast_chain.cpp: one solid through operations chosen
// at random, each step checked against referees that are not the engine (see tools/fb/fb_chain.cpp for what is looked at).
#pragma once
#include "fast/fb_affine.hpp"
#include "fast/fb_ballsheet.hpp"
#include "fast/fb_blendedge.hpp"
#include "fast/fb_boss.hpp"
#include "fast/fb_boolean.hpp"
#include "fast/fb_chamfer.hpp"
#include "fast/fb_check.hpp"
#include "fast/fb_coons.hpp"
#include "fast/fb_deform.hpp"
#include "fast/fb_extrude.hpp"
#include "fast/fb_feature.hpp"
#include "fast/fb_fillet.hpp"
#include "fast/fb_fillet_vary.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_local.hpp"
#include "fast/fb_many.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_moments.hpp"
#include "fast/fb_offset.hpp"
#include "fast/fb_push.hpp"
#include "fast/fb_revolve.hpp"
#include "fast/fb_shadow.hpp"
#include "fast/fb_split.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_sweep.hpp"
#include "fast/fb_volume.hpp"
#include "../tools/fb/fb_parts.hpp"
#include "vary_judge.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>
using namespace fb;

namespace chain {

struct Rng { unsigned long long s; explicit Rng(unsigned long long x) : s(x) { s = next() ^ 0x632be59bd9b4e019ull; next(); }
  unsigned long long next() { unsigned long long z = (s += 0x9e3779b97f4a7c15ull); z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull; z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; return z ^ (z >> 31); }
  double u() { return (double)(next() >> 11) * 0x1p-53; }
  double U(double a, double b) { const double t = u(); return a + (b - a) * t; }
  int I(int n) { return n <= 0 ? 0 : (int)(next() % (unsigned long long)n); }
  bool coin(double p) { return u() < p; }
  P3 dir() { for (;;) { const double x = U(-1, 1); const double y = U(-1, 1); const double z = U(-1, 1); const double n = std::sqrt(x * x + y * y + z * z); if (n > 0.2 && n <= 1) return P3{x / n, y / n, z / n}; } } };

// a formula of the inside: < 0 inside, > 0 outside, |f| at most the distance to the surface; 0: not known here
typedef std::function<double(const P3&)> Field;

inline Frame frameOf(Rng& g, bool square) {  // a random right-handed frame, or one along the axes (turned by quarters)
  Frame f; if (square) { const int k = g.I(6); const P3 a[6] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {-1, 0, 0}, {0, -1, 0}, {0, 0, -1}}; f.z = a[k]; const int j = g.I(4); P3 x = a[(k + 1 + (j % 2)) % 3]; if (j >= 2) x = x * -1.0; f.x = x; f.y = cross(f.z, f.x); return f; }
  const P3 z = g.dir(); const P3 h = g.dir(); return frameZ({0, 0, 0}, z, std::fabs(dot(h, z)) > 0.95 ? cross(z, P3{1, 0, 0}) : h); }

struct Prim { Solid s; Field f; double vol = 0; std::string name; };
inline Prim p_box(const Frame& f, double a, double b, double c) { Prim r; r.s = makeBox(f, a, b, c); r.vol = a * b * c; r.name = "box"; r.f = [=](const P3& p) { const P3 l = f.local(p); return std::max({-l.x, l.x - a, -l.y, l.y - b, -l.z, l.z - c}); }; return r; }
inline Prim p_cone(const Frame& f, double r0, double r1, double h, bool seam) { Prim r; r.s = makeCone(f, r0, r1, h, seam); r.vol = PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3; r.name = r0 == r1 ? "cylinder" : r1 == 0 ? "cone" : "frustum"; const double k = (r1 - r0) / h, c = 1 / std::sqrt(1 + k * k); r.f = [=](const P3& p) { const P3 l = f.local(p); return std::max({-l.z, l.z - h, (std::hypot(l.x, l.y) - r0 - k * l.z) * c}); }; return r; }
inline Prim p_ball(const Frame& f, double R, bool seam) { Prim r; r.s = makeSphere(f, R, seam); r.vol = 4 * PI * R * R * R / 3; r.name = "ball"; r.f = [=](const P3& p) { return dist(p, f.o) - R; }; return r; }
inline Prim p_ring(const Frame& f, double R, double q, bool seam) { Prim r; r.s = makeTorus(f, R, q, seam); r.vol = 2 * PI * PI * R * q * q; r.name = "ring"; r.f = [=](const P3& p) { const P3 l = f.local(p); return std::hypot(std::hypot(l.x, l.y) - R, l.z) - q; }; return r; }
inline Prim p_slot(const Frame& f, double L, double q, double h) { Prim r; r.s = makePrism(f, {{0, -q}, {L, -q}, {L, q}, {0, q}}, {0, 1, 0, 1}, 0, h); r.vol = (2 * q * L + PI * q * q) * h; r.name = "slot"; r.f = [=](const P3& p) { const P3 l = f.local(p); const double x = l.x < 0 ? l.x : l.x > L ? l.x - L : 0; return std::max({-l.z, l.z - h, std::hypot(x, l.y) - q}); }; return r; }
inline Prim p_bumpy(const Frame& f, double a, double b, const std::array<double, 16>& h) { Prim r; r.s = makeBumpy(f, a, b, h); double m = 0; for (double x : h) m += x / 16; r.vol = m * a * b; r.name = "bumpy";
  // the top is a Bezier patch; its slope is bounded by 3 * (largest jump of neighbouring heights) / (side / 3): the height difference over that is at most the distance
  double jump = 0; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) { if (i < 3) jump = std::max(jump, std::fabs(h[(size_t)(4 * i + j)] - h[(size_t)(4 * i + 4 + j)]) * 3 / a); if (j < 3) jump = std::max(jump, std::fabs(h[(size_t)(4 * i + j)] - h[(size_t)(4 * i + j + 1)]) * 3 / b); }
  const double c = 1 / std::sqrt(1 + 2 * jump * jump);
  r.f = [=](const P3& p) { const P3 l = f.local(p); const double u = std::min(std::max(l.x / a, 0.0), 1.0), v = std::min(std::max(l.y / b, 0.0), 1.0); const double bu[4] = {(1 - u) * (1 - u) * (1 - u), 3 * u * (1 - u) * (1 - u), 3 * u * u * (1 - u), u * u * u}, bv[4] = {(1 - v) * (1 - v) * (1 - v), 3 * v * (1 - v) * (1 - v), 3 * v * v * (1 - v), v * v * v}; double z = 0; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) z += h[(size_t)(4 * i + j)] * bu[i] * bv[j]; return std::max({-l.x, l.x - a, -l.y, l.y - b, -l.z, c * (l.z - z)}); }; return r; }

// a primitive of size about `z` (the solid's size), placed in the box b; square: along the axes and on a grid of z / 8, so that
// faces fall on faces of what is there (where Booleans meet their hardest cases)
inline Prim primitive(Rng& g, const Box& b, bool square, std::string& said) {
  const double z = b.size(); const double grid = z / 8; auto q = [&](double lo, double hi) { double x = g.U(lo, hi) * z; if (square) x = std::max(grid, grid * std::round(x / grid)); return x; };
  Frame f = frameOf(g, square); P3 o; { const double tx = g.U(0.2, 0.8); const double ty = g.U(0.2, 0.8); const double tz = g.U(0.2, 0.8); o = {b.lo.x + (b.hi.x - b.lo.x) * tx, b.lo.y + (b.hi.y - b.lo.y) * ty, b.lo.z + (b.hi.z - b.lo.z) * tz}; if (square) { o.x = grid * std::round(o.x / grid); o.y = grid * std::round(o.y / grid); o.z = grid * std::round(o.z / grid); } }
  const int kind = g.I(8); const bool seam = g.coin(0.3); Prim p; char m[200];
  switch (kind) {
    case 0: { const double a = q(.15, .6); const double c = q(.15, .6); const double h = q(.15, .6); f.o = o - f.x * (a / 2) - f.y * (c / 2) - f.z * (h / 2); if (square && g.coin(0.5)) f.o = o; p = p_box(f, a, c, h); std::snprintf(m, sizeof m, "box %.4g %.4g %.4g", a, c, h); break; }
    case 1: { const double r = q(.08, .35); const double h = q(.2, .9); f.o = o - f.z * (h / 2); p = p_cone(f, r, r, h, seam); std::snprintf(m, sizeof m, "cylinder r %.4g h %.4g", r, h); break; }
    case 2: { double r0 = q(.1, .35); double r1 = q(.03, .3); if (r1 == r0) r1 = 0.5 * r0; const double h = q(.2, .8); f.o = o - f.z * (h / 2); p = p_cone(f, r0, r1, h, seam); std::snprintf(m, sizeof m, "frustum %.4g %.4g h %.4g", r0, r1, h); break; }
    case 3: { const double r = q(.1, .35); const double h = q(.2, .8); f.o = o - f.z * (h / 2); p = p_cone(f, r, 0, h, seam); std::snprintf(m, sizeof m, "cone r %.4g h %.4g", r, h); break; }
    case 4: { const double r = q(.1, .4); f.o = o; p = p_ball(f, r, seam); std::snprintf(m, sizeof m, "ball r %.4g", r); break; }
    case 5: { const double R = q(.15, .4); const double r = std::min(q(.04, .15), 0.7 * R); f.o = o; p = p_ring(f, R, r, seam); std::snprintf(m, sizeof m, "ring %.4g %.4g", R, r); break; }
    case 6: { const double L = q(.15, .6); const double r = q(.05, .2); const double h = q(.15, .6); f.o = o - f.z * (h / 2); p = p_slot(f, L, r, h); std::snprintf(m, sizeof m, "slot %.4g %.4g %.4g", L, r, h); break; }
    default: { const double a = q(.2, .6); const double c = q(.2, .6); std::array<double, 16> h; for (double& x : h) x = g.U(.15, .5) * z; f.o = o - f.x * (a / 2) - f.y * (c / 2) - f.z * (0.3 * z); p = p_bumpy(f, a, c, h); std::snprintf(m, sizeof m, "bumpy %.4g %.4g", a, c); break; }
  }
  char w[120]; std::snprintf(w, sizeof w, " at %.4g %.4g %.4g%s", o.x, o.y, o.z, square ? " square" : ""); said = std::string(m) + w; return p; }

// "do not know" zones: capsules around polylines
struct Zone { std::vector<std::pair<P3, P3>> seg; std::vector<double> r; std::vector<std::pair<P3, double>> ball; std::vector<std::pair<Box, int>> box;
  bool in(const P3& p) const {
    for (size_t i = 0; i < seg.size(); ++i) { const P3 a = seg[i].first, d = seg[i].second - a; const double L = dot(d, d); double t = L > 0 ? dot(p - a, d) / L : 0; t = std::min(std::max(t, 0.0), 1.0); if (dist(p, a + d * t) < r[i]) return true; }
    for (const auto& b : ball) if (dist(p, b.first) < b.second) return true;
    for (const auto& b : box) if (p.x >= b.first.lo.x && p.x <= b.first.hi.x && p.y >= b.first.lo.y && p.y <= b.first.hi.y && p.z >= b.first.lo.z && p.z <= b.first.hi.z) return true;
    return false; } };
inline Field unknownIn(Field f, std::shared_ptr<Zone> z) { return [=](const P3& p) { return z->in(p) ? 0.0 : f(p); }; }
inline void edgeZone(Zone& z, const Solid& S, int e, double r) { const Edge& E = S.e[(size_t)e]; P3 a = E.c.eval(E.t0); z.ball.push_back({a, 2.5 * r}); for (int i = 1; i <= 24; ++i) { const P3 b = E.c.eval(E.t0 + (E.t1 - E.t0) * i / 24); z.seg.push_back({a, b}); z.r.push_back(r); a = b; } z.ball.push_back({a, 2.5 * r}); }

inline Box bbox(const Solid& S) { return fvol::edgeBox(S); }

// winding number of the mesh at p (a triangle mesh of the solid: its own sides, the referee)
struct Tri { P3 a, b, c; };
inline double winding(const std::vector<Tri>& T, const P3& p) {
  double w = 0; for (const Tri& t : T) { const P3 a = t.a - p, b = t.b - p, c = t.c - p; const double la = norm(a), lb = norm(b), lc = norm(c); const double det = dot(a, cross(b, c)); const double den = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb; w += 2 * std::atan2(det, den); }
  return w / (4 * PI); }
inline bool meshOf(const Solid& S, std::vector<Tri>& T) { T.clear(); MeshOptions o; o.turn = 0.05; o.most = 200; const SolidMesh M = meshSolid(S, o);  // (turn 0.05: a chord of a circle is off it by 3e-4 of the radius; the default 0.2 is off by 5e-3, more than the margin)
  for (const FaceMesh& f : M.f) { if (!f.ok) return false; for (size_t i = 0; i + 2 < f.tri.size(); i += 3) T.push_back({f.p[(size_t)f.tri[i]], f.p[(size_t)f.tri[i + 1]], f.p[(size_t)f.tri[i + 2]]}); } return !T.empty(); }

// the same question asked quickly: how often a ray (one fixed slanted way for all) crosses the mesh. Many places of one mesh; where the answer is held against a solid, winding is asked too
struct Rays { Frame f = frameZ({0, 0, 0}, unit(P3{0.3217, 0.5341, 0.7819})); struct Flat { double x0, x1, y0, y1, z1; P3 a, b, c; }; std::vector<Flat> t; std::vector<Tri> T; static constexpr int N = 128; double gx = 1e300, gy = 1e300, sx = 1, sy = 1; std::vector<std::vector<int>> cell;  // (cells across the ray: the triangles over each)
  Rays() {} explicit Rays(std::vector<Tri> m) : T(std::move(m)) { auto to = [&](const P3& p) { return P3{dot(p, f.x), dot(p, f.y), dot(p, f.z)}; }; for (const Tri& q : T) { Flat k; k.a = to(q.a); k.b = to(q.b); k.c = to(q.c); k.x0 = std::min({k.a.x, k.b.x, k.c.x}); k.x1 = std::max({k.a.x, k.b.x, k.c.x}); k.y0 = std::min({k.a.y, k.b.y, k.c.y}); k.y1 = std::max({k.a.y, k.b.y, k.c.y}); k.z1 = std::max({k.a.z, k.b.z, k.c.z}); t.push_back(k); }
    double hx = -1e300, hy = -1e300; for (const Flat& k : t) { gx = std::min(gx, k.x0); gy = std::min(gy, k.y0); hx = std::max(hx, k.x1); hy = std::max(hy, k.y1); } if (t.empty()) return; sx = N / std::max(hx - gx, 1e-300); sy = N / std::max(hy - gy, 1e-300); cell.resize((size_t)(N * N));
    for (size_t i = 0; i < t.size(); ++i) for (int a = col(t[i].x0, gx, sx); a <= col(t[i].x1, gx, sx); ++a) for (int b = col(t[i].y0, gy, sy); b <= col(t[i].y1, gy, sy); ++b) cell[(size_t)(a * N + b)].push_back((int)i); }
  static int col(double x, double g, double s) { return (int)std::min(std::max((x - g) * s, 0.0), N - 1.0); }
  bool in(const P3& p) const { const double x = dot(p, f.x), y = dot(p, f.y), z = dot(p, f.z); int n = 0; if (cell.empty()) return false; for (int i : cell[(size_t)(col(x, gx, sx) * N + col(y, gy, sy))]) { const Flat& k = t[(size_t)i]; if (x < k.x0 || x > k.x1 || y < k.y0 || y > k.y1 || z > k.z1) continue; auto side = [&](const P3& a, const P3& b) { return (b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x); }; const double u = side(k.b, k.c), v = side(k.c, k.a), w = side(k.a, k.b), d = u + v + w; if (d == 0 || (d > 0 ? u < 0 || v < 0 || w < 0 : u > 0 || v > 0 || w > 0)) continue; if ((u * k.a.z + v * k.b.z + w * k.c.z) / d > z) ++n; } return n & 1; }
  bool sure(const P3& p) const { return std::fabs(winding(T, p)) > 0.5; } };

// a hole moved: R is to be W (the solid without the hole) less what filled the hole in P, carried on by d. The volume does not have to stay: carried partly into another hole, a pocket or past
// a border it takes less away. So: places in and around the hole, before and after, and all over: in R where in W and not in what was W and not P, d further back (a place where the
// meshes are told apart by less than h is not held against it); and the volume, by how much of the hole's places lie in W after the move (as near as so many places tell it)
struct HoleMoved { std::string why; double share = 0; int plug = 0; };  // share: how much of the hole cuts into something at the new place
inline HoleMoved movedJudge(const Solid& P, const Solid& W, const Solid& R, const std::vector<int>& hole, const P3& d, unsigned long long seed, int points = 400) {
  HoleMoved J; std::vector<Tri> tp, tw, tr; if (!meshOf(P, tp) || !meshOf(W, tw)) { J.why = "no mesh of the part"; return J; } if (!meshOf(R, tr)) { J.why = "no mesh of the result"; return J; } const Rays TP(std::move(tp)), TW(std::move(tw)), TR(std::move(tr));
  auto plug = [&](const P3& p) { return TW.in(p) && !TP.in(p); }; auto want = [&](const P3& p) { return TW.in(p) && !plug(p - d); }; auto surely = [&](const P3& p) { return TW.sure(p) && !(TW.sure(p - d) && !TP.sure(p - d)); };
  const Box all = bbox(W); Box b; { Solid H = P; H.f.clear(); for (int f : hole) H.f.push_back(P.f[(size_t)f]); ftidy::compact(H); std::vector<Tri> T; if (!meshOf(H, T)) { J.why = "no mesh of the hole"; return J; } for (const Tri& t : T) { b.add(t.a); b.add(t.b); b.add(t.c); } }
  const double h = 1e-3 * all.size(); b.grow(4 * h); Rng g(seed); auto at = [&](const Box& c) { const double x = g.U(c.lo.x, c.hi.x); const double y = g.U(c.lo.y, c.hi.y); const double z = g.U(c.lo.z, c.hi.z); return P3{x, y, z}; };
  int bad = 0, stay = 0; char m[240] = ""; for (int i = 0; i < 5 * points; ++i) { const P3 q = at(i % 5 == 4 ? all : b); const P3 p = i % 5 < 3 ? q + d : q;
    if (i % 5 < 3 && plug(q)) { ++J.plug; if (TW.in(p)) ++stay; } bool w = want(p); if (TR.in(p) == w) continue; w = surely(p); if (TR.sure(p) == w) continue;
    bool near = false; for (int k = 0; k < 6 && !near; ++k) { P3 x = p; (k / 2 == 0 ? x.x : k / 2 == 1 ? x.y : x.z) += k % 2 ? h : -h; near = surely(x) != w; } if (near) continue;
    if (!bad) std::snprintf(m, sizeof m, "(%.6g %.6g %.6g) is %s", p.x, p.y, p.z, w ? "out, not in" : "in, not out"); ++bad; }
  if (bad) { char x[320]; std::snprintf(x, sizeof x, "the hole moved: %d of %d places on the wrong side, first %s", bad, 5 * points, m); J.why = x; return J; } if (J.plug < 20) { J.why = "the hole is not found again"; return J; }
  J.share = (double)stay / J.plug; const double vw = fastVolume(W), hole1 = vw - fastVolume(P), took = (vw - fastVolume(R)) / hole1, off = 5 * std::sqrt(std::max(J.share * (1 - J.share), 1.0 / J.plug) / J.plug);
  if (!(hole1 > 0) || std::fabs(took - J.share) > off) { std::snprintf(m, sizeof m, "the hole moved takes away %.4g of its volume, %.4g +- %.2g of it lies in the solid", took, J.share, off); J.why = m; } return J; }

// the solids side by side as one (the parts of a split on one side)
inline Solid joinAll(const std::vector<Solid>& L) { Solid R; for (const Solid& s : L) { const int v0 = (int)R.v.size(), e0 = (int)R.e.size(); for (const Vertex& v : s.v) R.v.push_back(v); for (Edge e : s.e) { e.v0 += v0; e.v1 += v0; R.e.push_back(e); } for (Face f : s.f) { for (Ring& r : f.rings) { for (Half& h : r.h) h.e += e0; if (r.pole >= 0) r.pole += v0; } R.f.push_back(f); } R.tol = std::max(R.tol, s.tol); R.unit = s.unit; R.unitInMetres = s.unitInMetres; } return R; }

inline Solid sheetAt(const P3& o, const P3& n, double half) { const Frame f = frameZ(o, n); Frame g = f; g.o = f.at(-half, -half, 0); Solid S = makeBox(g, 2 * half, 2 * half, 1); std::vector<Face> k{S.f[0]}; S.f = k; ftidy::compact(S); for (Face& F : S.f) { F.flip = !F.flip; for (Ring& r : F.rings) { std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; } } return S; }

// the side of the plane (o, n) a part of a split lies on. fastSplit gives side 0 to a part the sheet does not touch (a lump of
// the solid all on one side): its side is that of its vertex farthest from the plane, or of a point of its first face
inline int sideOf(const SplitPart& p, const P3& o, const P3& n) {
  if (p.side) return p.side; double far = 0; for (const Vertex& v : p.s.v) { const double d = dot(v.p - o, n); if (std::fabs(d) > std::fabs(far)) far = d; }
  if (far == 0 && !p.s.f.empty()) { const Surf& q = p.s.f[0].s; const bool b = q.kind == Surf::BSpline; far = dot(q.eval(b ? 0.5 * (q.ku.lo() + q.ku.hi()) : 0.3, b ? 0.5 * (q.kv.lo() + q.kv.hi()) : 0.2) - o, n); }
  return far > 0 ? 1 : -1; }

// a ring of a face that goes along an edge and straight back along it (a spur), where it turns round at a vertex that is not
// the apex of a cone or a pole of a sphere or a side of a free form drawn together to a point. fastCheck lets it through (every
// edge is used once each way); it is the seam of a cone with its tip cut off, carried on past the face (M3). "" if none
inline bool tipOf(const Surf& s, const P3& p, double tol) {
  if (s.kind == Surf::Cone) return dist(p, s.f.at(0, 0, -s.r / std::tan(s.r2))) <= tol;
  if (s.kind == Surf::Sphere) return dist(p, s.f.o + s.f.z * s.r) <= tol || dist(p, s.f.o - s.f.z * s.r) <= tol;
  if (s.kind == Surf::BSpline) { for (int side = 0; side < 4; ++side) { const bool u = side < 2; const double at = u ? (side ? s.ku.hi() : s.ku.lo()) : (side == 3 ? s.kv.hi() : s.kv.lo()); bool one = true; P3 q0; for (int i = 0; i <= 8 && one; ++i) { const double t = u ? s.kv.lo() + (s.kv.hi() - s.kv.lo()) * i / 8 : s.ku.lo() + (s.ku.hi() - s.ku.lo()) * i / 8; const P3 q = u ? s.eval(at, t) : s.eval(t, at); if (!i) q0 = q; else one = dist(q, q0) <= tol; } if (one && dist(p, q0) <= tol) return true; } }
  return false; }
inline std::string spur(const Solid& S, bool ballSeams = false) {
  const double tol = 1e-6 * fvol::edgeBox(S).size();
  for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) { const size_t n = r.h.size(); if (n < 2) continue;
      for (size_t i = 0; i < n; ++i) { const Half& a = r.h[i]; const Half& b = r.h[(i + 1) % n]; if (a.e != b.e || a.rev == b.rev) continue; const Edge& e = S.e[(size_t)a.e]; const int v = a.rev ? e.v0 : e.v1;
        if (tipOf(S.f[f].s, S.v[(size_t)v].p, std::max(tol, S.v[(size_t)v].tol))) continue;
        if (ballSeams && S.f[f].s.kind == Surf::Sphere) continue;  // after a STEP round trip a ball may come back on another axis (E12, no harm: tests/chain_cases/e12)
        char m[200]; std::snprintf(m, sizeof m, "spur: face %zu (kind %d) goes along edge %d and back, turning at vertex %d, which is no tip", f, (int)S.f[f].s.kind, a.e, v); return m; } }
  return ""; }

// the edges that go on smoothly from the ones given (through vertices where their tangents meet straight): a rounding, a chamfer
// or a blend runs along all of them (as in Rhino), so the "do not know" zone must too
inline std::vector<int> tangentChain(const Solid& S, std::vector<int> l) {
  auto dir = [&](int e, bool end) { const Edge& E = S.e[(size_t)e]; const double h = 1e-6 * (E.t1 - E.t0); const P3 a = end ? E.c.eval(E.t1 - h) : E.c.eval(E.t0), b = end ? E.c.eval(E.t1) : E.c.eval(E.t0 + h); const P3 d = b - a; const double n = norm(d); return n > 0 ? d * (1 / n) : d; };
  for (size_t k = 0; k < l.size(); ++k) { const int e = l[k]; for (int end = 0; end < 2; ++end) { const int v = end ? S.e[(size_t)e].v1 : S.e[(size_t)e].v0; const P3 t = dir(e, end == 1);
      for (size_t g = 0; g < S.e.size(); ++g) { if (std::find(l.begin(), l.end(), (int)g) != l.end()) continue; for (int ge = 0; ge < 2; ++ge) { if ((ge ? S.e[g].v1 : S.e[g].v0) != v) continue; const P3 u = dir((int)g, ge == 1); if (std::fabs(dot(t, u)) > 0.999) { l.push_back((int)g); break; } } } } }
  return l; }

// the distance from p to a triangle (brute force judges of offsets: tests/chain_cases, Run::offsetJudge)
inline double triDistance(const P3& p, const Tri& t) {
  auto seg = [&](const P3& a, const P3& b) { const P3 ab = b - a; const double L = dot(ab, ab); const double s = L > 0 ? std::max(0.0, std::min(1.0, dot(p - a, ab) / L)) : 0; return dist(p, a + ab * s); };
  P3 n = cross(t.b - t.a, t.c - t.a); const double L = std::sqrt(dot(n, n)); if (!(L > 0)) return std::min({seg(t.a, t.b), seg(t.b, t.c), seg(t.c, t.a)}); n = n * (1 / L); const double h = dot(p - t.a, n); const P3 q = p - n * h;
  auto inside = [&](const P3& a, const P3& b) { return dot(cross(b - a, q - a), n) >= 0; };
  if (inside(t.a, t.b) && inside(t.b, t.c) && inside(t.c, t.a)) return std::fabs(h); return std::min({seg(t.a, t.b), seg(t.b, t.c), seg(t.c, t.a)}); }

// the distance from p to a surface (unbounded, as far as the surface goes); NaN where the nearest place of a free form lies on its border
// (the face may go on beyond there: the distance is not told)
inline double surfDistance(const Surf& s, const P3& p, bool raw = false) {
  const UV q = s.nearest(p); if (s.kind == Surf::BSpline && !raw) { const double eu = 1e-7 * (s.ku.hi() - s.ku.lo()), ev = 1e-7 * (s.kv.hi() - s.kv.lo()); if (q.u <= s.ku.lo() + eu || q.u >= s.ku.hi() - eu || q.v <= s.kv.lo() + ev || q.v >= s.kv.hi() - ev) return std::nan(""); }
  return dist(s.eval(q.u, q.v), p); }
// the normal of a surface at the place nearest p (a mesh's normals are averaged: off by the bend times the size of a triangle)
inline P3 surfNormal(const Surf& s, const P3& p) { const UV q = s.nearest(p); return unit(s.normal(q.u, q.v)); }
inline double segDistance(const P3& p, const P3& a, const P3& b) { const P3 ab = b - a; const double L = dot(ab, ab); const double t = L > 0 ? std::max(0.0, std::min(1.0, dot(p - a, ab) / L)) : 0; return dist(p, a + ab * t); }

// a ball of a radius between lo and hi that touches p with the normal n there (on either side) and two other things, whose distances from a
// point dA and dB tell (NaN: not told). Gives how far off the best such ball is (NaN: nothing told), and its radius. The referee of all the
// roundings of mix 3: a point of a rounding lies on a ball that touches both things it rounds, of a radius it may have there.
struct BallFit { double off = std::nan(""), rho = 0; P3 c{0, 0, 0}; bool untold = false; };
template <class DA, class DB> BallFit fitBall(const P3& p, const P3& n, double lo, double hi, DA dA, DB dB) {
  BallFit best; bool untold = false; for (int sg = -1; sg <= 1; sg += 2) {
    auto err = [&](double r) { const P3 c = p + n * (sg * r); const double a = dA(c), b = dB(c); return std::max(std::fabs(a - r), std::fabs(b - r)); };
    double r0 = lo, e0 = err(lo); if (hi > lo) { const int k = 60; const double h = (hi - lo) / k; for (int i = 1; i <= k; ++i) { const double r = lo + h * i; const double e = err(r); if (e < e0 || std::isnan(e0)) { e0 = e; r0 = r; } }
      double a = std::max(lo, r0 - h), b = std::min(hi, r0 + h); for (int it = 0; it < 40; ++it) { const double m1 = a + (b - a) / 3, m2 = b - (b - a) / 3; if (err(m1) <= err(m2)) b = m2; else a = m1; } const double e = err(0.5 * (a + b)); if (e < e0) { e0 = e; r0 = 0.5 * (a + b); } }
    if (std::isnan(e0)) untold = true; else if (std::isnan(best.off) || e0 < best.off) { best.off = e0; best.rho = r0; best.c = p + n * (sg * r0); } }
  // a side whose distances are not told (the nearest place of a free form on its border) may be the right one: then only a fit tells
  if (untold) best.untold = true; return best; }

// every point of a sheet that rounds two things (distances from a point: da, db) on a ball of a radius lo .. hi that touches both
template <class DA, class DB> std::string sheetJudge(const Solid& T, double lo, double hi, DA da, DB db, double tol) {
  MeshOptions q; q.turn = 0.1; q.most = 60; const SolidMesh N = meshSolid(T, q); int bad = 0, asked = 0; char w[200] = "";
  for (size_t fi = 0; fi < N.f.size(); ++fi) { const FaceMesh& fm = N.f[fi]; if (!fm.ok) continue; const size_t step = std::max<size_t>(1, fm.p.size() / 30); for (size_t i = 0; i < fm.p.size(); i += step) { const BallFit f = fitBall(fm.p[i], surfNormal(T.f[fi].s, fm.p[i]), lo, hi, da, db); if (std::isnan(f.off) || (f.untold && f.off > tol)) continue; ++asked; if (f.off > tol) { if (!bad) std::snprintf(w, sizeof w, "(%.6g %.6g %.6g) off %.3g", fm.p[i].x, fm.p[i].y, fm.p[i].z, f.off); ++bad; } } }
  if (!asked) return "no point of the sheet told"; if (!bad) return std::string(); char x[300]; std::snprintf(x, sizeof x, "%d of %d points of the sheet lie on no ball that touches both, first %s", bad, asked, w); return std::string(x); }

// a rounding between two things with a radius that changes, whose rows across are arcs of the balls (not the circles along which each ball
// touches what all of them sweep: VariableFilletSrf as Rhino has it): each row of a free form, one way or the other, is an arc whose centre is
// as far from both things as its radius, a radius between lo and hi. Its circle comes from three points of the row and nothing else
template <class DA, class DB> std::string rowJudge(const Solid& T, double lo, double hi, DA da, DB db, double tol, const std::vector<std::array<double, 2>>* radii = nullptr, const P3* along = nullptr) {
  for (size_t fi = 0; fi < T.f.size(); ++fi) { const Surf& s = T.f[fi].s; if (s.kind != Surf::BSpline) continue; double worst[2] = {0, 0}; char w[2][200] = {"", ""};
    auto at = [&](int dir, double x, double t) { return dir == 0 ? s.eval(s.ku.lo() + x * (s.ku.hi() - s.ku.lo()), s.kv.lo() + t * (s.kv.hi() - s.kv.lo())) : s.eval(s.ku.lo() + t * (s.ku.hi() - s.ku.lo()), s.kv.lo() + x * (s.kv.hi() - s.kv.lo())); };
    auto circle = [&](int dir, double x, P3& c) { const P3 a = at(dir, x, 0), m = at(dir, x, 0.5), b = at(dir, x, 1); const P3 ab = b - a, am = m - a, n = cross(am, ab); if (!(dot(n, n) > 0)) return -1.0; c = a + (cross(n, am) * dot(ab, ab) + cross(ab, n) * dot(am, am)) * (0.5 / dot(n, n)); return dist(c, a); };
    for (int dir = 0; dir < 2; ++dir) for (int k = 0; k <= 20; ++k) { const double x = k / 20.0; P3 c; const double r = circle(dir, x, c); if (r < 0) { worst[dir] = 1e300; continue; }
      double e = std::max(std::fabs(dist(at(dir, x, 0.25), c) - r), std::fabs(dist(at(dir, x, 0.75), c) - r)); const double d1 = da(c), d2 = db(c); if (!std::isnan(d1)) e = std::max(e, std::fabs(d1 - r)); if (!std::isnan(d2)) e = std::max(e, std::fabs(d2 - r)); e = std::max(e, std::max(lo - r, r - hi));
      if (e > worst[dir]) { worst[dir] = e; std::snprintf(w[dir], sizeof w[dir], "row %d: an arc of radius %.5g (asked %.4g .. %.4g), its centre %.5g and %.5g from the two", k, r, lo, hi, d1, d2); } }
    const int dir = worst[0] <= worst[1] ? 0 : 1;
    if (worst[dir] > tol) { char m[300]; std::snprintf(m, sizeof m, "face %zu of the sheet: no way across are its rows arcs of balls that touch both (off %.3g; %s)", fi, worst[dir], w[dir]); return m; }
    // the radius at either end of the strip the one asked for there (it may run either way), and between two flat faces by the way along
    // the line where they meet (the centres of the balls seen along it), as the law of a radius that changes has it (vary_judge.hpp)
    if (radii && radii->size() > 1 && T.f.size() == 1) { P3 c0, c1; const double e0 = circle(dir, 0, c0), e1 = circle(dir, 1, c1); const double a = radii->front()[1], b = radii->back()[1]; const bool fwd = std::fabs(e0 - a) + std::fabs(e1 - b) <= std::fabs(e0 - b) + std::fabs(e1 - a);
      const double off = fwd ? std::max(std::fabs(e0 - a), std::fabs(e1 - b)) : std::max(std::fabs(e0 - b), std::fabs(e1 - a));
      if (off > tol) { char m[300]; std::snprintf(m, sizeof m, "the strip goes from radius %.6g to %.6g; asked for %.6g to %.6g", e0, e1, a, b); return m; }
      if (along) { VaryPick law; law.r0 = a; law.r1 = b; for (size_t q = 1; q + 1 < radii->size(); ++q) law.mid.push_back((*radii)[q]); const double p0 = dot(fwd ? c0 : c1, *along), p1 = dot(fwd ? c1 : c0, *along); double worstLaw = 0, wx = 0;
        if (std::fabs(p1 - p0) > 1e-6 * dist(c0, c1)) for (int k = 0; k <= 40; ++k) { P3 c; const double r = circle(dir, k / 40.0, c); const double x = std::min(1.0, std::max(0.0, (dot(c, *along) - p0) / (p1 - p0))); const double e = std::fabs(r - vj::radius(law, x)); if (e > worstLaw) { worstLaw = e; wx = x; } }
        if (worstLaw > tol) { char m[300]; std::snprintf(m, sizeof m, "the radius along the strip is off the law by %.3g (at %.3g of the way)", worstLaw, wx); return m; } } } }
  return ""; }

// what a mesh of R tells of a point: inside or out, and how far at least from its border (the mesh lies within 2e-3 of the size of the
// surface; 0: too near to tell). The field after a map of space, for the steps after it
inline Field meshField(const Solid& R) {
  auto T = std::make_shared<std::vector<Tri>>(); if (!meshOf(R, *T)) return [](const P3&) { return 0.0; }; auto B = std::make_shared<std::vector<Box>>(); for (const Tri& t : *T) { Box b; b.add(t.a); b.add(t.b); b.add(t.c); B->push_back(b); } const double slack = 2e-3 * bbox(R).size();
  return [T, B, slack](const P3& p) { double d = 1e300; for (size_t k = 0; k < T->size(); ++k) { const Box& q = (*B)[k]; const double dx = std::max({q.lo.x - p.x, 0.0, p.x - q.hi.x}), dy = std::max({q.lo.y - p.y, 0.0, p.y - q.hi.y}), dz = std::max({q.lo.z - p.z, 0.0, p.z - q.hi.z});
      if (dx * dx + dy * dy + dz * dz < d * d) d = std::min(d, triDistance(p, (*T)[k])); }
    const double e = std::max(d - slack, 0.0); return std::fabs(winding(*T, p)) > 0.5 ? -e : e; }; }

// the ball of a place of a rounding whose rows across are arcs about the centres of the balls (fb_fillet_vary since main 3f7d858, Rhino 8):
// a centre c as far from both faces as from p, p in the plane through c and the two places nearest c on the faces, on the arc between them.
// Found by Gauss-Newton from a few starts; off: how far the best is from all that (NaN: nothing told, a place of a free form on its border)
struct ArcBall { double off = std::nan(""), rho = 0; P3 c{0, 0, 0}; };
inline ArcBall arcBall(const P3& p, const P3& n, const Surf& A, const Surf& B, double lo, double hi, double z) {
  auto foot = [](const Surf& s, const P3& c, P3& f) { const UV q = s.nearest(c); if (s.kind == Surf::BSpline) { const double eu = 1e-7 * (s.ku.hi() - s.ku.lo()), ev = 1e-7 * (s.kv.hi() - s.kv.lo()); if (q.u <= s.ku.lo() + eu || q.u >= s.ku.hi() - eu || q.v <= s.kv.lo() + ev || q.v >= s.kv.hi() - ev) return false; } f = s.eval(q.u, q.v); return true; };
  auto res = [&](const P3& c, double r[3]) { P3 fa, fb; if (!foot(A, c, fa) || !foot(B, c, fb)) return false; const double da = dist(c, fa), db = dist(c, fb); r[0] = da - db; r[1] = dist(p, c) - 0.5 * (da + db); const P3 m = cross(fa - c, fb - c); const double L = norm(m); if (!(L > 1e-12 * z * z)) return false; r[2] = dot(p - c, m * (1 / L)); return std::isfinite(r[0] + r[1] + r[2]); };
  ArcBall best; const double h = 1e-7 * z;
  for (int sg = -1; sg <= 1; sg += 2) for (double t : {0.0, 0.5, 1.0}) { P3 c = p + n * (sg * (lo + (hi - lo) * t)); double r[3]; bool okc = res(c, r);
    for (int it = 0; it < 40 && okc; ++it) { double J[3][3]; bool fine = true; for (int k = 0; k < 3 && fine; ++k) { P3 d = c; (k == 0 ? d.x : k == 1 ? d.y : d.z) += h; double q[3]; if (!res(d, q)) { fine = false; break; } for (int i = 0; i < 3; ++i) J[i][k] = (q[i] - r[i]) / h; } if (!fine) { okc = false; break; }
      const double D = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) - J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) + J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]); if (!(std::fabs(D) > 0)) break;
      double x[3]; for (int k = 0; k < 3; ++k) { double M[3][3]; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M[i][j] = j == k ? r[i] : J[i][j]; x[k] = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])) / D; }
      P3 st{x[0], x[1], x[2]}; const double L = norm(st); if (L > 0.5 * hi) st = st * (0.5 * hi / L); c = c - st; okc = res(c, r); if (okc && std::max({std::fabs(r[0]), std::fabs(r[1]), std::fabs(r[2])}) < 1e-12 * z) break; }
    if (!okc) continue; P3 fa, fb; foot(A, c, fa); foot(B, c, fb); const P3 u = unit(fa - c), v = unit(fb - c), w = unit(p - c);
    const double around = std::fabs(std::acos(std::max(-1.0, std::min(1.0, dot(u, w)))) + std::acos(std::max(-1.0, std::min(1.0, dot(w, v)))) - std::acos(std::max(-1.0, std::min(1.0, dot(u, v)))));
    const double off = std::max({std::fabs(r[0]), std::fabs(r[1]), std::fabs(r[2]), around * dist(p, c)}); if (std::isnan(best.off) || off < best.off) { best.off = off; best.rho = 0.5 * (dist(c, fa) + dist(c, fb)); best.c = c; } }
  return best; }

// the faces of R that lie on no face of S: what a rounding made (a point of each, its inside, away from the border, tells)
inline std::vector<int> newFaces(const Solid& S, const Solid& R, const SolidMesh& M, double tol) {
  std::vector<int> l; for (size_t f = 0; f < R.f.size() && f < M.f.size(); ++f) { const FaceMesh& m = M.f[f]; if (!m.ok || m.p.empty()) continue; std::vector<P3> pick; const size_t step = std::max<size_t>(1, m.p.size() / 7); for (size_t i = 0; i < m.p.size(); i += step) pick.push_back(m.p[i]);
    bool on = false; for (const Face& F : S.f) { bool all = true; for (const P3& q : pick) { const double d = surfDistance(F.s, q, true); if (!(d <= tol)) { all = false; break; } } if (all) { on = true; break; } } if (!on) l.push_back((int)f); }
  return l; }

// where a sharp offset by d (OffsetOptions::round false) may differ from the points at distance d: round the edges that bend the way
// (bend 1 convex: outwards; -1 concave: inwards and shells; 0 both) the moved surfaces are carried on to where they meet, up to d / cos(half the angle
// between the normals) from the edge (1.5 times that, and balls of 1.5 times that along it, for the corners)
// the zone of a rounded edge, as wide at each point as the set back there: 1.6 r tan(a / 2), a the angle between the normals of the two
// faces at that point (it may change along an edge: E14, withdrawn), never narrower than 1.6 r
inline void roundZone(Zone& z, const Solid& S, int e, int f0, int f1, double r, double mg) {
  const Edge& E = S.e[(size_t)e]; if (f0 < 0 || f1 < 0) { edgeZone(z, S, e, 1.6 * r * std::tan(0.5 * 2.2) + mg); return; } const Face& A0 = S.f[(size_t)f0]; const Face& A1 = S.f[(size_t)f1];
  P3 a{}; double ra = 0; for (int i = 0; i <= 48; ++i) { const P3 b = E.c.eval(E.t0 + (E.t1 - E.t0) * i / 48); const UV q0 = A0.s.nearest(b), q1 = A1.s.nearest(b);
    const double c = std::max(-1.0, std::min(1.0, dot(A0.s.normal(q0.u, q0.v), A1.s.normal(q1.u, q1.v)) * (A0.flip == A1.flip ? 1 : -1)));
    const double t = std::sqrt((1 - c) / std::max(1 + c, 2.5e-3)); const double rb = 1.6 * r * std::max(1.0, t) + mg;
    if (i) { z.seg.push_back({a, b}); z.r.push_back(std::max(ra, rb)); } if (i == 0 || i == 48) z.ball.push_back({b, 2.5 * rb}); a = b; ra = rb; } }

inline std::shared_ptr<Zone> sharpZone(const Solid& S, double d, int bend, double mg) {
  std::vector<EdgeInfo> info; try { info = filletEdges(S); } catch (const FastError&) {} auto zone = std::make_shared<Zone>(); 
        for (size_t e = 0; e < info.size(); ++e) { if (!(info[e].kind == bend || info[e].kind == 3 || (bend == 0 && info[e].kind == -1) || (bend == 0 && info[e].kind == 1)) || info[e].f0 < 0 || info[e].f1 < 0) continue; const Edge& E = S.e[e]; const Face& A0 = S.f[(size_t)info[e].f0]; const Face& A1 = S.f[(size_t)info[e].f1]; P3 a = E.c.eval(E.t0); double ra = 0;
          for (int i = 0; i <= 32; ++i) { const P3 b = E.c.eval(E.t0 + (E.t1 - E.t0) * i / 32); const UV q0 = A0.s.nearest(b), q1 = A1.s.nearest(b); const double c = dot(A0.s.normal(q0.u, q0.v), A1.s.normal(q1.u, q1.v)) * (A0.flip == A1.flip ? 1 : -1);
            const double ch = std::sqrt(std::max(0.5 * (1 + std::min(c, 1.0)), 0.0)); const double rb = 1.5 * std::fabs(d) / std::max(ch, 0.25) + mg;
            if (i) { zone->seg.push_back({a, b}); zone->r.push_back(std::max(ra, rb)); } zone->ball.push_back({b, 1.5 * rb}); a = b; ra = rb; }
          if (std::getenv("CHAIN_TRACE")) std::fprintf(stderr, "sharp zone: edge %zu kind %d, radius at the end %.4g (d %.4g)\n", e, info[e].kind, ra, d); }
        if (info.size() != S.e.size()) zone->box.push_back({bbox(S), 0}); return zone; }

struct Step { std::string op, args, result, why; double vol = 0, ms = 0; size_t faces = 0; };

// how much of a volume the solid's own tolerance leaves open: over all of its skin. For a sliver that can be more than 1e-5 of the volume. (Never more than 1e-6 of the size deep, whatever it says)
inline double skinOpen(const Solid& S) { Box b; for (const Tri& t : [&] { std::vector<Tri> T; meshOf(S, T); return T; }()) { b.add(t.a); b.add(t.b); b.add(t.c); } return areaMoments(S).m * std::min(S.tol, b.size() > 0 ? 1e-6 * b.size() : 0.0); }

// is q where the map takes some other place that lies in the solid (the mesh T): a bend is one place to one only near what it bends; far beyond its axis two places come to lie on one
inline bool alsoFrom(const SpaceMap& M, const std::vector<Tri>& T, const P3& q, double z) {
  std::vector<std::pair<double, P3>> l; const size_t step = std::max<size_t>(1, T.size() / 4000); for (size_t i = 0; i < T.size(); i += step) { const P3 c = (T[i].a + T[i].b + T[i].c) * (1.0 / 3); l.push_back({dist(M.at(c), q), c}); } std::sort(l.begin(), l.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  for (size_t i = 0; i < l.size() && i < 12; ++i) { P3 x = l[i].second; const double h = 1e-6 * z; for (int it = 0; it < 40; ++it) { const P3 r = M.at(x) - q; if (norm(r) < 1e-10 * z) { if (std::fabs(winding(T, x)) > 0.5) return true; break; } const P3 a = (M.at(x + P3{h, 0, 0}) - M.at(x - P3{h, 0, 0})) * (0.5 / h), b = (M.at(x + P3{0, h, 0}) - M.at(x - P3{0, h, 0})) * (0.5 / h), c = (M.at(x + P3{0, 0, h}) - M.at(x - P3{0, 0, h})) * (0.5 / h); const double D = dot(a, cross(b, c)); if (!(std::fabs(D) > 1e-9)) break; x = x - P3{dot(r, cross(b, c)) / D, dot(a, cross(r, c)) / D, dot(a, cross(b, r)) / D}; } }
  return false; }

struct Run {
  Rng g; int steps = 0, points = 160; bool quiet = false, slow = true; /* slow false: no offset and shell (seconds each) */ int mix = 0; /* 1: also many and nurbs; 2: also profiles extruded or turned, and a split by a round sheet (other tables of draws: other chains) */ Solid S; Field F; double V = 0; std::vector<Step> log; int wrong = 0; std::function<void(const P3&)> explain; /* CHAIN_TRACE: more about the first point the referee finds wrong */
  bool readBack = false; /* during the check of a STEP round trip */
  explicit Run(unsigned long long seed) : g(seed) {}

  double clockMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

  // the referee: points in and around the result's box, against the field
  std::string referee(const Solid& R, const Field& f, int* asked = nullptr) {
    std::vector<Tri> T; if (!meshOf(R, T)) return "";  // (a mesh that fails is not a verdict)
    const Box b = bbox(R); const double z = b.size(); const double margin = 3e-3 * z; Rng h(g.next());
    int bad = 0, n = 0; P3 first; double fv = 0, wv = 0;
    for (int i = 0; i < points; ++i) { const double tx = h.U(-0.1, 1.1); const double ty = h.U(-0.1, 1.1); const double tz = h.U(-0.1, 1.1); const P3 p{b.lo.x + (b.hi.x - b.lo.x) * tx, b.lo.y + (b.hi.y - b.lo.y) * ty, b.lo.z + (b.hi.z - b.lo.z) * tz};
      const double v = f(p); if (!(std::fabs(v) > margin)) continue; ++n; const double w = winding(T, p); const bool in = std::fabs(w) > 0.5; if (in != (v < 0)) { if (!bad) { first = p; fv = v; wv = w; } ++bad; } }
    if (asked) *asked = n; if (!bad) return "";
    if (std::getenv("CHAIN_TRACE")) { FastInside in(R); std::fprintf(stderr, "referee: point (%.17g %.17g %.17g) formula %.6g winding %.6g; the engine's own inside test of the result %d; the input: formula %.6g, inside %d\n", first.x, first.y, first.z, fv, wv, (int)in(first), F(first), S.f.empty() ? -1 : (int)FastInside(S)(first)); if (explain) explain(first); }
    char m[240]; std::snprintf(m, sizeof m, "%d of %d points on the wrong side, first (%.6g %.6g %.6g) formula %.3g winding %.3g", bad, n, first.x, first.y, first.z, fv, wv); return m; }

  // checks of every result: sound, its volume, written and read back
  std::string sound(const Solid& R, double& vol) {
    std::string why; if (!fastCheck(R, &why)) return "fastCheck: " + why; why = spur(R, readBack); if (!why.empty()) return why;
    vol = fastVolume(R); if (!(vol > 0) || !std::isfinite(vol)) return "volume not told";
    // a face without an area (a sliver between two edges that lie on each other): fastCheck lets it through, but its way round is not told
    // and the next operation may turn it the wrong way (a mirror: "the border runs the wrong way round")
    { const SolidMeasure M = measureSolid(R); const double z = bbox(R).size(); for (size_t i = 0; i < M.faces.size(); ++i) if (M.faces[i].ok && M.faces[i].area < 1e-14 * z * z) { char m[120]; std::snprintf(m, sizeof m, "face %zu has no area (%.3g)", i, M.faces[i].area); return m; } }
    try { WriteReport rep; const std::string t = writeStepFast(R, WriteOptions(), &rep); const std::vector<StepSolid> back = readStepFast(t); size_t nf = 0; double v = 0;
      for (const StepSolid& s : back) { if (!s.ok) return "STEP read back: " + s.why; nf += s.s.f.size(); v += fastVolume(s.s); }
      if (nf != rep.faces) { char m[120]; std::snprintf(m, sizeof m, "STEP read back: %zu faces, %zu written", nf, rep.faces); return m; }
      if (!(std::fabs(v - vol) <= std::max(1e-5 * vol, skinOpen(R)))) { char m[120]; std::snprintf(m, sizeof m, "STEP read back: volume %.9g, was %.9g", v, vol); return m; } }
    catch (const FastError& e) { return std::string("STEP round trip threw ") + e.kind + ": " + e.what(); }
    return ""; }

  void put(Step& s) { if (quiet) { log.push_back(s); return; } std::printf("%s | %s | %s", s.op.c_str(), s.args.c_str(), s.result.c_str()); if (s.result == "ok") std::printf(" | v %.9g f %zu", s.vol, s.faces); if (!s.why.empty()) std::printf(" | %s", s.why.c_str()); std::printf(" # %.1f ms\n", s.ms); std::fflush(stdout); log.push_back(s); }

  // the start: one primitive, of size 1..2
  void start() { Box b; b.add({0, 0, 0}); b.add({2, 2, 2}); std::string said; const bool sq = g.coin(0.5); Prim p = primitive(g, b, sq, said); S = p.s; F = p.f; V = fastVolume(S); Step s; s.op = "start"; s.args = said; s.result = "ok"; s.vol = V; s.faces = S.f.size(); put(s); }

  bool accept(Step& st, Solid R, Field f, double vol, double t0, int expect = 0, double want = -1, double wantTol = 0) {
    // expect: +1 the volume grows, -1 it shrinks; want >= 0: the volume it must have
    st.ms = clockMs() - t0; std::string why = sound(R, vol);
    if (why.empty() && expect && (expect > 0 ? vol < V * (1 - 1e-9) : vol > V * (1 + 1e-9))) { char m[160]; std::snprintf(m, sizeof m, "volume went %s: %.9g -> %.9g", expect > 0 ? "down" : "up", V, vol); why = m; }
    if (why.empty() && want >= 0 && !(std::fabs(vol - want) <= wantTol)) { char m[160]; std::snprintf(m, sizeof m, "volume %.9g, the identity wants %.9g (off %.3g)", vol, want, std::fabs(vol - want) / std::max(want, V)); why = m; }
    if (why.empty()) why = referee(R, f);
    if (!why.empty()) { st.result = "wrong"; st.why = why; ++wrong; put(st); return false; }
    st.result = "ok"; st.vol = vol; st.faces = R.f.size(); S = std::move(R); F = std::move(f); V = vol; put(st); return true; }

  void refused(Step& st, const FastError& e, double t0) { st.ms = clockMs() - t0; st.result = "refused"; st.why = e.kind + ": " + e.what(); put(st); }

  void boolean() {
    Step st; st.op = "boolean"; const Box b = bbox(S); const bool sq = g.coin(0.4); std::string said; Prim T = primitive(g, b, sq, said); const double kr = g.u(); const int k = kr < 0.4 ? 0 : kr < 0.8 ? 1 : 2; const Op op = k == 0 ? Op::Union : k == 1 ? Op::Difference : Op::Intersection;
    st.args = std::string(k == 0 ? "union " : k == 1 ? "difference " : "intersection ") + said; const double t0 = clockMs();
    combine(st, T, op, t0); }

  // S op T, checked by the identity with the companion Boolean (Also, or done again) and by the formula
  void combine(Step& st, const Prim& T, Op op, double t0) {
    explain = [&T](const P3& p) { std::fprintf(stderr, "  the other solid: formula %.6g, inside %d\n", T.f(p), (int)FastInside(T.s)(p)); };
    struct Off { std::function<void(const P3&)>& e; ~Off() { e = nullptr; } } off{explain};
    try { Options o; o.merge = 1; Also also; also.op = op == Op::Intersection ? Op::Difference : Op::Intersection; Solid R = fastBoolean(S, T.s, op, o, &also);
      Solid C; bool haveC = false; if (also.ok) { C = std::move(also.s); haveC = true; } else { try { C = fastBoolean(S, T.s, also.op, o); haveC = true; } catch (const FastError&) {} }
      const double VT = fastVolume(T.s); const double vc = haveC ? (C.f.empty() ? 0 : fastVolume(C)) : -1; const double want = !haveC ? -1 : op == Op::Union ? V + VT - vc : V - vc;
      Field f = op == Op::Union ? Field([A = F, B = T.f](const P3& p) { return std::min(A(p), B(p)); }) : op == Op::Intersection ? Field([A = F, B = T.f](const P3& p) { return std::max(A(p), B(p)); }) : Field([A = F, B = T.f](const P3& p) { return std::max(A(p), -B(p)); });
      if (R.f.empty()) { st.ms = clockMs() - t0; if (haveC && std::fabs(want) > 1e-5 * (V + VT)) { st.result = "wrong"; char m[120]; std::snprintf(m, sizeof m, "empty, but the identity wants %.9g", want); st.why = m; ++wrong; put(st); return; } st.result = "empty"; put(st); S = Solid(); return; }
      accept(st, std::move(R), f, 0, t0, 0, want, 1e-5 * (V + VT)); }
    catch (const FastError& e) { refused(st, e, t0); } }

  // edges of a kind (1 convex, -1 concave), not too short, between faces not too sharp
  std::vector<int> edgesOf(int kind, double minLen, std::vector<EdgeInfo>& info) { info = filletEdges(S); std::vector<int> l; for (size_t i = 0; i < info.size(); ++i) if (info[i].kind == kind && info[i].length > minLen && info[i].angle < 2.2) l.push_back((int)i); return l; }

  void round(int how) {  // 0 fillet, 1 chamfer, 2 blend
    Step st; st.op = how == 0 ? "fillet" : how == 1 ? "chamfer" : "blend"; const Box b = bbox(S); const double z = b.size(); std::vector<EdgeInfo> info; const int kind = g.coin(0.75) ? 1 : -1;
    std::vector<int> l = edgesOf(kind, 0.05 * z, info); if (l.empty()) { st.args = kind > 0 ? "convex" : "concave"; st.result = "none"; put(st); return; }
    const int n = 1 + g.I(std::min(4, (int)l.size())); std::vector<int> pick; for (int i = 0; i < n; ++i) { const int e = l[(size_t)g.I((int)l.size())]; if (std::find(pick.begin(), pick.end(), e) == pick.end()) pick.push_back(e); }
    double shortest = 1e300; for (int e : pick) shortest = std::min(shortest, info[(size_t)e].length); const double r1 = g.U(0.03, 0.25) * shortest; const double r2 = g.U(0.01, 0.08) * z; const double r = std::min(r1, r2);  // (two draws in one expression would be taken in an order the compiler chooses)
    char m[200]; std::snprintf(m, sizeof m, "%s r %.4g edges", kind > 0 ? "convex" : "concave", r); st.args = m; for (int e : pick) st.args += " " + std::to_string(e);
    if (std::getenv("CHAIN_TRACE")) std::fprintf(stderr, "%s: r %.17g\n", st.op.c_str(), r);
    auto zone = std::make_shared<Zone>(); const double t0 = clockMs();
    try { Solid R; std::vector<int> along = pick;
      if (how == 0) { std::vector<FilletPick> P; for (int e : pick) P.push_back({e, r}); FilletReport rep; R = fastFillet(S, P, {}, &rep); for (int e : rep.along) if (e >= 0 && e < (int)S.e.size() && std::find(along.begin(), along.end(), e) == along.end()) along.push_back(e); }
      else if (how == 1) { std::vector<ChamferPick> P; for (int e : pick) { ChamferPick c; c.edge = e; c.a = r; P.push_back(c); } R = fastChamfer(S, P); }
      else { std::vector<FilletPick> P; for (int e : pick) P.push_back({e, r}); R = blendEdges(S, P); }
      along = tangentChain(S, along); for (int e : along) roundZone(*zone, S, e, info[(size_t)e].f0, info[(size_t)e].f1, r, 3e-3 * z);
      accept(st, std::move(R), unknownIn(F, zone), 0, t0, kind > 0 ? -1 : +1); }
    catch (const FastError& e) { refused(st, e, t0); } }

  void split() {
    Step st; st.op = "split"; const Box b = bbox(S); const double z = b.size(); const bool sq = g.coin(0.4); P3 n = sq ? frameOf(g, true).z : g.dir();
    const double tx = g.U(0.15, 0.85); const double ty = g.U(0.15, 0.85); const double tz = g.U(0.15, 0.85); P3 o{b.lo.x + (b.hi.x - b.lo.x) * tx, b.lo.y + (b.hi.y - b.lo.y) * ty, b.lo.z + (b.hi.z - b.lo.z) * tz};
    if (sq) { const double grid = z / 8; o.x = grid * std::round(o.x / grid); o.y = grid * std::round(o.y / grid); o.z = grid * std::round(o.z / grid); }
    const int side = g.coin(0.5) ? 1 : -1; const bool bigger = g.coin(0.7); char m[200]; std::snprintf(m, sizeof m, "plane at %.4g %.4g %.4g normal %.4g %.4g %.4g keep %d%s", o.x, o.y, o.z, n.x, n.y, n.z, side, sq ? " square" : ""); st.args = m; const double t0 = clockMs();
    try { Options op; op.merge = 1; const Solid sheet = sheetAt(o, n, 2 * z); std::vector<SplitPart> P = fastSplit(S, sheet, op); double sum = 0; std::vector<Solid> keep, other; for (SplitPart& p : P) { sum += fastVolume(p.s); const int ps = sideOf(p, o, n);
        (ps == side ? keep : other).push_back(p.s); }
      if (P.size() >= 2 && !(std::fabs(sum - V) <= 1e-5 * V)) { st.ms = clockMs() - t0; st.result = "wrong"; std::snprintf(m, sizeof m, "the parts add up to %.9g, the solid is %.9g", sum, V); st.why = m; ++wrong; put(st); return; }
      int s = side; if (bigger && !keep.empty() && !other.empty()) { double a = 0, c = 0; for (const Solid& q : keep) a += fastVolume(q); for (const Solid& q : other) c += fastVolume(q); if (c > a) { std::swap(keep, other); s = -side; } } if (keep.empty()) { keep = other; s = -side; } if (keep.empty()) { st.ms = clockMs() - t0; st.result = "none"; put(st); return; } st.args += " kept " + std::to_string(s) + " of " + std::to_string(P.size());
      // side -1: behind the sheet; the sheet's own normal is that of the turned box face, n
      Field f = P.size() < 2 ? F : Field([A = F, o, n, s](const P3& p) { const double d = dot(p - o, n); return std::max(A(p), s < 0 ? d : -d); });
      accept(st, joinAll(keep), f, 0, t0); }
    catch (const FastError& e) { refused(st, e, t0); } }

  void mirror() {
    Step st; st.op = "mirror"; const Box b = bbox(S); const P3 c = (b.lo + b.hi) * 0.5; const bool sq = g.coin(0.5); const P3 n = sq ? frameOf(g, true).z : g.dir(); const double off = g.U(-0.3, 0.3) * b.size(); const P3 o = c + n * off;
    char m[160]; std::snprintf(m, sizeof m, "plane at %.4g %.4g %.4g normal %.4g %.4g %.4g", o.x, o.y, o.z, n.x, n.y, n.z); st.args = m; const double t0 = clockMs();
    try { Solid R = mirrored(S, o, n); Field f = [A = F, o, n](const P3& p) { return A(p - n * (2 * dot(p - o, n))); }; accept(st, std::move(R), f, 0, t0, 0, V, 1e-5 * V); }
    catch (const FastError& e) { refused(st, e, t0); } }

  void move(bool scale) {
    Step st; st.op = scale ? "scale" : "move"; const Box b = bbox(S); const double z = b.size(); const double t0 = clockMs();
    if (!scale) { Frame m = frameOf(g, g.coin(0.5)); const P3 d = g.dir(); const double far = g.U(0, 2) * z; m.o = d * far; const double k = g.coin(0.3) ? g.U(0.7, 1.4) : 1.0;
      char t[200]; std::snprintf(t, sizeof t, "x %.4g %.4g %.4g z %.4g %.4g %.4g by %.4g %.4g %.4g k %.4g", m.x.x, m.x.y, m.x.z, m.z.x, m.z.y, m.z.z, m.o.x, m.o.y, m.o.z, k); st.args = t;
      try { Solid R = moved(S, m, k); Field f = [A = F, m, k](const P3& p) { const P3 l = m.local(p); return k * A(l * (1 / k)); }; accept(st, std::move(R), f, 0, t0, 0, V * k * k * k, 1e-5 * V * k * k * k); }
      catch (const FastError& e) { refused(st, e, t0); } return; }
    Frame f0; f0.o = bbox(S).lo; if (g.coin(0.5)) { Frame q = frameOf(g, false); f0.x = q.x; f0.y = q.y; f0.z = q.z; } const double a = g.U(0.6, 1.5); const double bb = g.U(0.6, 1.5); const double c = g.U(0.6, 1.5);
    char t[160]; std::snprintf(t, sizeof t, "%.4g %.4g %.4g in x %.4g %.4g %.4g z %.4g %.4g %.4g", a, bb, c, f0.x.x, f0.x.y, f0.x.z, f0.z.x, f0.z.y, f0.z.z); st.args = t;
    try { Solid R = mapped(S, scaleMap(f0, a, bb, c)); const double sm = std::min({a, bb, c}); Field f = [A = F, f0, a, bb, c, sm](const P3& p) { const P3 l = f0.local(p); return sm * A(f0.at(l.x / a, l.y / bb, l.z / c)); }; accept(st, std::move(R), f, 0, t0, 0, V * a * bb * c, 1e-5 * V * a * bb * c); }
    catch (const FastError& e) { refused(st, e, t0); } }

  void push() {
    Step st; st.op = "push"; std::vector<int> flat; for (size_t i = 0; i < S.f.size(); ++i) if (S.f[i].s.kind == Surf::Plane) flat.push_back((int)i);
    if (flat.empty()) { st.result = "none"; put(st); return; } const int f = flat[(size_t)g.I((int)flat.size())]; Box fb; for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; for (int i = 0; i <= 16; ++i) fb.add(e.c.eval(e.t0 + (e.t1 - e.t0) * i / 16)); }
    const double z = bbox(S).size(); const double d = g.U(-0.25, 0.25) * std::min(fb.size(), z); const int how = g.I(3); char m[120]; std::snprintf(m, sizeof m, "face %d by %.4g %s", f, d, how == 0 ? "auto" : how == 1 ? "extend" : "extrude"); st.args = m;
    if (std::getenv("CHAIN_TRACE")) { std::fprintf(stderr, "push face %d by %.17g\n", f, d); std::fflush(stderr); }  // (the line above has 4 digits only)
    auto zone = std::make_shared<Zone>(); Box zb = fb; const double grow = 2 * std::fabs(d) + 3e-3 * z; zb.lo = zb.lo - P3{grow, grow, grow}; zb.hi = zb.hi + P3{grow, grow, grow}; zone->box.push_back({zb, 0}); const double t0 = clockMs();
    try { Solid R = pushFace(S, f, d, how == 0 ? Push::Auto : how == 1 ? Push::Extend : Push::Extrude); accept(st, std::move(R), unknownIn(F, zone), 0, t0, how == 2 ? (d > 0 ? 1 : -1) : 0); }
    catch (const FastError& e) { refused(st, e, t0); } }

  // offsets and shells, judged by the distance to a fine mesh of the solid they were made from (not by the formula, which after a scale
  // knows little). Only what holds although small roundings and holes are left out first and corners are sharp: outwards, the solid is in
  // and what is farther than d is out; inwards, what is outside is out and what is deeper than d is in; a shell has nothing outside and its
  // hollow deeper than d. "Farther" and "deeper" only away from every edge that is not smooth (chain::sharpZone of both kinds). Its points come from a generator
  // of their own (the seed and the step): the chain stays the same.
  std::string offsetJudge(const Solid& A, const Solid& R, double d, bool shell, int n) {
    std::vector<Tri> TA, TR; if (!meshOf(A, TA) || !meshOf(R, TR)) return ""; const Box b = bbox(A); const double z = b.size(); const double mg = 3e-3 * z, t = std::fabs(d);
    std::vector<Box> tb(TA.size()); for (size_t k = 0; k < TA.size(); ++k) { tb[k].add(TA[k].a); tb[k].add(TA[k].b); tb[k].add(TA[k].c); }
    const auto zone = sharpZone(A, d, 0, mg); Rng h((seed + 1) * 0x9e3779b97f4a7c15ull ^ (unsigned long long)log.size()); int bad = 0, asked = 0; char m[260] = "";
    for (int i = 0; i < n; ++i) { const double tx = h.U(-0.1, 1.1); const double ty = h.U(-0.1, 1.1); const double tz = h.U(-0.1, 1.1); const P3 p{b.lo.x + (b.hi.x - b.lo.x) * tx, b.lo.y + (b.hi.y - b.lo.y) * ty, b.lo.z + (b.hi.z - b.lo.z) * tz};
      const bool inA = std::fabs(winding(TA, p)) > 0.5; int want = -1;
      if (!shell && d > 0 && inA) want = 1; else if ((shell || d < 0) && !inA) want = 0;
      else if (inA == (shell || d < 0) && !zone->in(p)) { const double far = t + mg; bool near = false;
        for (size_t k = 0; k < TA.size() && !near; ++k) { const Box& q = tb[k]; const double dx = std::max({q.lo.x - p.x, 0.0, p.x - q.hi.x}), dy = std::max({q.lo.y - p.y, 0.0, p.y - q.hi.y}), dz = std::max({q.lo.z - p.z, 0.0, p.z - q.hi.z});
          if (dx * dx + dy * dy + dz * dz < far * far && triDistance(p, TA[k]) < far) near = true; }
        if (!near) want = shell ? 0 : d > 0 ? 0 : 1; }
      if (want < 0) continue; ++asked; const bool inR = std::fabs(winding(TR, p)) > 0.5; if (inR == (want == 1)) continue;
      if (!bad) std::snprintf(m, sizeof m, "(%.6g %.6g %.6g), %s the solid it was made from, %s", p.x, p.y, p.z, inA ? "in" : "out of", inR ? "is in" : "is out"); ++bad; }
    if (!bad) return ""; char w[400]; std::snprintf(w, sizeof w, "distance judge: %d of %d points on the wrong side, first %s", bad, asked, m); return w; }

  void offset(bool shell) {
    Step st; st.op = shell ? "shell" : "offset"; const double z = bbox(S).size(); const double d = shell ? g.U(0.01, 0.06) * z : g.U(-0.04, 0.06) * z; std::vector<int> open; if (shell && g.coin(0.5) && !S.f.empty()) open.push_back(g.I((int)S.f.size()));
    char m[120]; std::snprintf(m, sizeof m, "%.17g%s", d, open.empty() ? "" : (" open " + std::to_string(open[0])).c_str()); st.args = m; if (std::getenv("CHAIN_TRACE")) { std::fprintf(stderr, "%s %s\n", st.op.c_str(), m); std::fflush(stderr); } const double t0 = clockMs(); const double mg = 3e-3 * z;
    try { Solid R = shell ? shellSolid(S, d, open) : offsetSolid(S, d);
      Field f = shell ? Field([A = F, d, mg](const P3& p) { const double v = A(p); return v > 0 ? v : v < -d - mg ? -(v + d) : 0.0; })
                      : Field([A = F, d, mg](const P3& p) { const double v = A(p); if (d > 0) return v < 0 ? v - d : v > d + mg ? v - d : 0.0; return v > 0 ? v - d : v < d - mg ? v - d : 0.0; });
      // (shell: the inside down to the wall is not known, the hollow is outside; a face left open lies in the band of the wall)
      // Corners are sharp (OffsetOptions::round is false): where two faces meet at an edge their moved surfaces are carried on to where they
      // meet, farther from the edge than d (d / cos of half the angle between the normals). So outwards, round convex edges, a point farther
      // than d may be in it; inwards and in a shell, round concave edges, a point deeper than d may be left out. There nothing is known.
      f = unknownIn(f, sharpZone(S, d, shell || d < 0 ? -1 : 1, mg));
      { const std::string why = offsetJudge(S, R, d, shell, 1200); if (!why.empty()) { st.ms = clockMs() - t0; st.result = "wrong"; st.why = why; ++wrong; put(st); return; } }
      const int kept = points; points *= 8; accept(st, std::move(R), f, 0, t0, shell ? -1 : (d > 0 ? 1 : -1)); points = kept; }  // (8 times the points: what is known is a thin band or a hollow; the referee draws them from its own generator, the chain stays the same)
    catch (const FastError& e) { refused(st, e, t0); } }

  void step() {
    Step st; st.op = "step"; const double t0 = clockMs();
    try { WriteReport rep; const std::string t = writeStepFast(S, WriteOptions(), &rep); std::vector<StepSolid> back = readStepFast(t); std::vector<Solid> l; for (StepSolid& s : back) { if (!s.ok) throw FastError("read", s.why); l.push_back(std::move(s.s)); }
      char m[80]; std::snprintf(m, sizeof m, "%zu bytes, %zu solids", t.size(), l.size()); st.args = m; if (l.empty()) throw FastError("read", "nothing read back");
      Solid R = l.size() == 1 ? std::move(l[0]) : joinAll(l); if (R.unitInMetres > 0 && S.unitInMetres > 0 && std::fabs(R.unitInMetres - S.unitInMetres) > 1e-12) { const double k = R.unitInMetres / S.unitInMetres; R = moved(R, Frame(), k); R.unitInMetres = S.unitInMetres; R.unit = S.unit; }
      readBack = true; accept(st, std::move(R), F, 0, t0, 0, V, std::max(1e-5 * V, skinOpen(S))); readBack = false; }
    catch (const FastError& e) { refused(st, e, t0); } }

  // CHAIN_DUMP=<dir>: the solid that goes into every step, as STEP (<dir>/<seed>_<step>.step; the one of a step that went
  // well is removed again), for a repro of a step that is wrong, refused or crashes: read it, do the step's operation
  const char* dump = std::getenv("CHAIN_DUMP"); unsigned long long seed = 0; std::string kept;
  void before(int i) { if (!dump || S.f.empty()) return; if (!kept.empty()) std::remove(kept.c_str()); kept = std::string(dump) + "/" + std::to_string(seed) + "_" + std::to_string(i) + ".step"; try { const std::string t = writeStepFast(S); FILE* f = std::fopen(kept.c_str(), "wb"); if (f) { std::fwrite(t.data(), 1, t.size(), f); std::fclose(f); } } catch (const FastError&) {} }
  void after() { if (dump && !kept.empty() && !log.empty() && !std::getenv("CHAIN_KEEP_ALL") && log.back().result != "wrong" && !(std::getenv("CHAIN_KEEP_REFUSED") && log.back().result == "refused")) std::remove(kept.c_str()); kept.clear(); }

  // several primitives at once (fb_many): A without all of them, or the union of all. Also done one Boolean after another: where both
  // give an answer, the volumes must agree (the many path puts steps off and takes tools that lie apart in one step: another order)
  void many() {
    Step st; st.op = "many"; const Box b = bbox(S); const bool sub = g.coin(0.6); const int n = 2 + g.I(3); std::vector<Prim> T; st.args = sub ? "subtract" : "unite";
    for (int i = 0; i < n; ++i) { const bool sq = g.coin(0.4); std::string said; T.push_back(primitive(g, b, sq, said)); st.args += " [" + said + "]"; }
    const double t0 = clockMs();
    try { ManyOptions o; o.bo.merge = 1; std::vector<Solid> tools; for (const Prim& t : T) tools.push_back(t.s);
      Many M; if (sub) M = subtractMany(S, tools, o); else { std::vector<Solid> all{S}; for (const Solid& t : tools) all.push_back(t); M = uniteMany(all, o); }
      std::vector<Field> fs; for (const Prim& t : T) fs.push_back(t.f);
      Field f = sub ? Field([A = F, fs](const P3& p) { double v = A(p); for (const Field& q : fs) v = std::max(v, -q(p)); return v; }) : Field([A = F, fs](const P3& p) { double v = A(p); for (const Field& q : fs) v = std::min(v, q(p)); return v; });
      double want = -1, tol = 0; try { Options bo; bo.merge = 1; Solid Q = S; for (const Solid& t : tools) { if (Q.f.empty()) break; Q = fastBoolean(Q, t, sub ? Op::Difference : Op::Union, bo); } want = Q.f.empty() ? 0 : fastVolume(Q); double sz = V; for (const Solid& t : tools) sz += fastVolume(t); tol = 1e-5 * sz; } catch (const FastError&) {}
      if (M.s.empty()) { st.ms = clockMs() - t0; if (want > tol) { st.result = "wrong"; char m[120]; std::snprintf(m, sizeof m, "empty, but one Boolean after another gives %.9g", want); st.why = m; ++wrong; put(st); return; } st.result = "empty"; put(st); S = Solid(); return; }
      accept(st, joinAll(M.s), f, 0, t0, sub ? -1 : +1, want, tol); }
    catch (const FastError& e) { refused(st, e, t0); } }

  // the same shape with every face as a NURBS surface (planes too, or not): the volume stays, and every later step works on NURBS
  void nurbs() {
    Step st; st.op = "nurbs"; const bool planes = g.coin(0.5); st.args = planes ? "planes too" : "planes stay"; const double t0 = clockMs();
    try { Solid R = nurbsSolid(S, planes); accept(st, std::move(R), F, 0, t0, 0, V, 1e-5 * V); }
    catch (const FastError& e) { refused(st, e, t0); } }

  // a flat polygon (star shaped about a point: simple), signed distance in its plane (exact)
  static double poly2(const std::vector<std::pair<double, double>>& q, double x, double y) {
    double d = 1e300; bool in = false; const size_t n = q.size();
    for (size_t i = 0, j = n - 1; i < n; j = i++) { const double ax = q[j].first, ay = q[j].second, bx = q[i].first, by = q[i].second; const double ex = bx - ax, ey = by - ay;
      const double t = std::max(0.0, std::min(1.0, ((x - ax) * ex + (y - ay) * ey) / (ex * ex + ey * ey))); const double dx = x - ax - ex * t, dy = y - ay - ey * t; d = std::min(d, dx * dx + dy * dy);
      if ((ay > y) != (by > y) && x < ax + (bx - ax) * (y - ay) / (by - ay)) in = !in; }
    return in ? -std::sqrt(d) : std::sqrt(d); }
  std::vector<std::pair<double, double>> star(double cx, double cy, double r) {
    const int k = 3 + g.I(6); std::vector<double> a; for (int i = 0; i < k; ++i) a.push_back(g.U(0, TWO_PI)); std::sort(a.begin(), a.end());
    for (int i = 0; i < k; ++i) { const double next = i + 1 < k ? a[(size_t)i + 1] : a[0] + TWO_PI; if (next - a[(size_t)i] < 0.15) a[(size_t)i] = -1; } a.erase(std::remove(a.begin(), a.end(), -1.0), a.end());
    std::vector<std::pair<double, double>> q; for (double t : a) { const double rr = g.U(0.4, 1.0) * r; q.push_back({cx + rr * std::cos(t), cy + rr * std::sin(t)}); } return q; }

  // a solid made from a profile (fb_extrude: a polygon pushed straight out; fb_revolve: a polygon beside an axis turned once round),
  // then one Boolean with it, as boolean() does
  void profile() {
    Step st; st.op = "profile"; const Box b = bbox(S); const double z = b.size(); const bool turn = g.coin(0.5); const bool sq = g.coin(0.4); Frame f = frameOf(g, sq);
    const double tx = g.U(0.1, 0.9); const double ty = g.U(0.1, 0.9); const double tz = g.U(0.1, 0.9); f.o = P3{b.lo.x + (b.hi.x - b.lo.x) * tx, b.lo.y + (b.hi.y - b.lo.y) * ty, b.lo.z + (b.hi.z - b.lo.z) * tz};
    const double r = g.U(0.15, 0.5) * z; const double h = g.U(0.2, 0.8) * z; const double kr = g.u(); const int k = kr < 0.4 ? 0 : kr < 0.8 ? 1 : 2; const Op op = k == 0 ? Op::Union : k == 1 ? Op::Difference : Op::Intersection;
    std::vector<std::pair<double, double>> q = turn ? star(0, 0, 1) : star(0, 0, r); if (q.size() < 3) { st.args = "too few corners"; st.result = "none"; put(st); return; }
    if (turn) { const double rc = g.U(0.25, 0.6) * z; const double rs = g.U(0.1, 0.9) * rc; for (auto& c : q) { c.first = rc + rs * c.first; c.second = rs * c.second; } }  // (r, height) beside the axis, never on it
    char m[200]; std::snprintf(m, sizeof m, "%s %s %zu corners at %.4g %.4g %.4g z %.4g %.4g %.4g%s", k == 0 ? "union" : k == 1 ? "difference" : "intersection", turn ? "revolve" : "extrude", q.size(), f.o.x, f.o.y, f.o.z, f.z.x, f.z.y, f.z.z, sq ? " square" : ""); st.args = m;
    const double t0 = clockMs(); Prim T;
    try { if (turn) { std::vector<P3> pts; for (auto& c : q) pts.push_back(f.at(c.first, 0, c.second)); T.s = fastRevolve(linePath(pts, true), f.o, f.z);
          T.f = [f, q](const P3& p) { const P3 l = f.local(p); return poly2(q, std::sqrt(l.x * l.x + l.y * l.y), l.z); }; }
        else { std::vector<P3> pts; for (auto& c : q) pts.push_back(f.at(c.first, c.second, -0.5 * h)); std::vector<Solid> L = extrudeCurves({linePath(pts, true)}, linePath({f.at(0, 0, -0.5 * h), f.at(0, 0, 0.5 * h)}));
          if (L.size() != 1) throw FastError("input", "the extrusion gave " + std::to_string(L.size()) + " solids"); T.s = L[0];
          T.f = [f, q, h](const P3& p) { const P3 l = f.local(p); return std::max(poly2(q, l.x, l.y), std::fabs(l.z) - 0.5 * h); }; } }
    catch (const FastError& e) { st.args += " (making it)"; refused(st, e, t0); return; }
    { double A = 0, cx = 0; for (size_t i = 0, j = q.size() - 1; i < q.size(); j = i++) { const double c = q[j].first * q[i].second - q[i].first * q[j].second; A += c; cx += (q[j].first + q[i].first) * c; } cx /= 3 * A; A *= 0.5;  // (shoelace; Pappus for the turned one)
      const double want = turn ? TWO_PI * cx * std::fabs(A) : std::fabs(A) * h; const double got = fastVolume(T.s);
      if (!(std::fabs(got - want) <= 1e-6 * want)) { st.ms = clockMs() - t0; st.result = "wrong"; char w[160]; std::snprintf(w, sizeof w, "the %s has volume %.9g, the profile wants %.9g", turn ? "revolve" : "extrusion", got, want); st.why = w; ++wrong; put(st); return; } }
    combine(st, T, op, t0); }

  // split by a round sheet: the walls of a circle pushed straight out, through the whole solid (fb_extrude, lids off); keep the parts
  // inside the circle or those outside
  void roundSplit() {
    Step st; st.op = "roundsplit"; const Box b = bbox(S); const double z = b.size(); const bool sq = g.coin(0.4); Frame f = frameOf(g, sq);
    const double tx = g.U(0.2, 0.8); const double ty = g.U(0.2, 0.8); const double tz = g.U(0.2, 0.8); f.o = P3{b.lo.x + (b.hi.x - b.lo.x) * tx, b.lo.y + (b.hi.y - b.lo.y) * ty, b.lo.z + (b.hi.z - b.lo.z) * tz};
    const double R = g.U(0.1, 0.45) * z; const bool inner = g.coin(0.5); char m[200]; std::snprintf(m, sizeof m, "r %.4g at %.4g %.4g %.4g z %.4g %.4g %.4g keep %s%s", R, f.o.x, f.o.y, f.o.z, f.z.x, f.z.y, f.z.z, inner ? "inside" : "outside", sq ? " square" : ""); st.args = m; const double t0 = clockMs();
    try { ExtrudeOptions eo; eo.lids = false; Frame c = f; c.o = f.at(0, 0, -2 * z); std::vector<Solid> W = extrudeCurves({circlePath(c, R)}, linePath({f.at(0, 0, -2 * z), f.at(0, 0, 2 * z)}), eo); if (W.size() != 1) throw FastError("input", "the sheet came out as " + std::to_string(W.size()));
      Options op; op.merge = 1; std::vector<SplitPart> P = fastSplit(S, W[0], op); double sum = 0; std::vector<Solid> keep;
      for (SplitPart& p : P) { sum += fastVolume(p.s); std::vector<Tri> T; meshOf(p.s, T); double far = 0; for (const Tri& t : T) for (const P3& v : {t.a, t.b, t.c}) { const P3 l = f.local(v); const double d = std::sqrt(l.x * l.x + l.y * l.y) - R; if (std::fabs(d) > std::fabs(far)) far = d; }
        if ((far < 0) == inner) keep.push_back(p.s); }
      if (P.size() >= 2 && !(std::fabs(sum - V) <= 1e-5 * V)) { st.ms = clockMs() - t0; st.result = "wrong"; std::snprintf(m, sizeof m, "the parts add up to %.9g, the solid is %.9g", sum, V); st.why = m; ++wrong; put(st); return; }
      st.args += " kept " + std::to_string(keep.size()) + " of " + std::to_string(P.size()); if (keep.empty()) { st.ms = clockMs() - t0; st.result = "none"; put(st); return; }
      Field fl = P.size() < 2 ? F : Field([A = F, f, R, inner](const P3& p) { const P3 l = f.local(p); const double d = std::sqrt(l.x * l.x + l.y * l.y) - R; return std::max(A(p), inner ? d : -d); });
      accept(st, joinAll(keep), fl, 0, t0); }
    catch (const FastError& e) { refused(st, e, t0); } }

  // mix 3. A rounding whose radius changes along one edge (fb_fillet_vary): r0 where the edge begins, r1 where it ends, radii on the way.
  // closed: an edge that closes (the rim of a cylinder, a hole), r1 = r0. Checked: the volume goes one way, the zone of the edge (as wide as
  // the largest radius), every point of the new faces on a ball that touches both faces of the edge with a radius of the law (between the
  // least and the largest asked for), with one radius the same volume as fastFillet, and a STEP round trip
  void vary(bool closed) {
    Step st; st.op = closed ? "varyclosed" : "vary"; const Box b = bbox(S); const double z = b.size(); std::vector<EdgeInfo> info; const int kind = g.coin(0.75) ? 1 : -1;
    std::vector<int> l0 = edgesOf(kind, 0.05 * z, info), l; for (int e : l0) if ((S.e[(size_t)e].v0 == S.e[(size_t)e].v1) == closed) l.push_back(e);
    if (l.empty()) { st.args = kind > 0 ? "convex" : "concave"; st.result = "none"; put(st); return; }
    const int e = l[(size_t)g.I((int)l.size())]; const double top = std::min(0.25 * info[(size_t)e].length, 0.08 * z); const bool one = g.coin(0.25);
    VaryPick P; P.edge = e; P.r0 = g.U(0.3, 1.0) * top; P.r1 = closed || one ? P.r0 : g.U(0.3, 1.0) * top; const int nm = one ? 0 : g.I(3); double at = 0;
    for (int i = 0; i < nm; ++i) { const double step = g.U(0.1, 0.8) * (1 - at) / (nm - i + 0.5); at += step; const double rr = g.U(0.3, 1.0) * top; if (at < 0.95) P.mid.push_back({at, rr}); }
    double lo = std::min(P.r0, P.r1), hi = std::max(P.r0, P.r1); for (const auto& m : P.mid) { lo = std::min(lo, m[1]); hi = std::max(hi, m[1]); }
    char m[240]; std::snprintf(m, sizeof m, "%s edge %d r %.4g .. %.4g", kind > 0 ? "convex" : "concave", e, P.r0, P.r1); st.args = m; for (const auto& q : P.mid) { std::snprintf(m, sizeof m, " (%.3g: %.4g)", q[0], q[1]); st.args += m; }
    if (std::getenv("CHAIN_TRACE")) { std::fprintf(stderr, "vary: edge %d r0 %.17g r1 %.17g", e, P.r0, P.r1); for (const auto& q : P.mid) std::fprintf(stderr, " (%.17g %.17g)", q[0], q[1]); std::fprintf(stderr, "\n"); }
    auto zone = std::make_shared<Zone>(); const double t0 = clockMs();
    try { FilletReport rep; Solid R = fastFilletVary(S, P, &rep); std::vector<int> along{e}; along = tangentChain(S, along); for (int x : along) roundZone(*zone, S, x, info[(size_t)x].f0, info[(size_t)x].f1, hi, 3e-3 * z);
      std::vector<int> chainOf{e}; try { chainOf = varyAlong(S, e); } catch (const FastError&) {} std::string why = varyJudge(R, chainOf, info, lo, hi, z);
      if (why.empty() && one) { try { FilletReport r2; const Solid Q = fastFillet(S, {{e, P.r0}}, {}, &r2); bool alone = true; for (int x : r2.along) if (x != e) alone = false;
          if (alone) { const double v1 = fastVolume(R), v2 = fastVolume(Q); const double tol = std::max(3e-6 * V, 2e-3 * std::fabs(V - v2)); if (!(std::fabs(v1 - v2) <= tol)) { std::snprintf(m, sizeof m, "one radius: volume %.9g, fastFillet %.9g (off %.3g)", v1, v2, std::fabs(v1 - v2)); why = m; } } }
        catch (const FastError&) {} }
      if (why.empty()) { try { const std::vector<StepSolid> back = readStepFast(writeStepFast(R)); double v2 = 0; for (const StepSolid& x : back) { if (!x.ok) why = "STEP read back: " + x.why; else v2 += fastVolume(x.s); } const double v1 = fastVolume(R);
          if (why.empty() && (back.empty() || !(std::fabs(v1 - v2) <= 1e-5 * v1))) { std::snprintf(m, sizeof m, "STEP read back: %zu solids, volume %.9g, was %.9g", back.size(), v2, v1); why = m; } }
        catch (const FastError& x) { why = std::string("STEP round trip refused: ") + x.what(); } }
      if (!why.empty()) { st.ms = clockMs() - t0; st.result = "wrong"; st.why = why; ++wrong; put(st); return; }
      accept(st, std::move(R), unknownIn(F, zone), 0, t0, kind > 0 ? -1 : +1); }
    catch (const FastError& x) { refused(st, x, t0); } }

  // the rounding of a chain of edges (vary, varyclosed, varychain): every point of the faces it made on the arc of a ball that touches the two
  // faces beside the nearest edge of the chain (or of an edge next to it), of a radius between the least and the largest asked for; past an
  // end of an open chain (the ball's centre beyond it) the radius may go on beyond those
  std::string varyJudge(const Solid& R, const std::vector<int>& edges, const std::vector<EdgeInfo>& info, double lo, double hi, double z) {
    MeshOptions o; o.turn = 0.1; o.most = 60; const SolidMesh M = meshSolid(R, o); const double tol = 1e-4 * z; const std::vector<int> nf = newFaces(S, R, M, 1e-6 * z); if (nf.empty()) return "no face of the rounding found";
    std::map<int, int> uses; for (int e : edges) { ++uses[S.e[(size_t)e].v0]; ++uses[S.e[(size_t)e].v1]; } std::vector<std::pair<P3, P3>> ends;
    for (int e : edges) { const Edge& E = S.e[(size_t)e]; const double h = 1e-4 * (E.t1 - E.t0); if (E.v0 == E.v1) continue; if (uses[E.v0] == 1) ends.push_back({E.c.eval(E.t0), E.c.eval(E.t0) - E.c.eval(E.t0 + h)}); if (uses[E.v1] == 1) ends.push_back({E.c.eval(E.t1), E.c.eval(E.t1) - E.c.eval(E.t1 - h)}); }
    int bad = 0, asked = 0; char w[360] = "";
    for (int f : nf) { const FaceMesh& fm = M.f[(size_t)f]; const size_t step = std::max<size_t>(1, fm.p.size() / 24); for (size_t i = 0; i < fm.p.size(); i += step) { const P3 p = fm.p[i]; const P3 n = surfNormal(R.f[(size_t)f].s, p);
        std::vector<std::pair<double, int>> near; for (int e : edges) { const Edge& E = S.e[(size_t)e]; double d = 1e300; for (int k = 0; k <= 64; ++k) d = std::min(d, dist(p, E.c.eval(E.t0 + (E.t1 - E.t0) * k / 64))); near.push_back({d, e}); } std::sort(near.begin(), near.end());
        ArcBall best; bool told = false, touch = false; for (size_t c = 0; c < near.size() && c < 3; ++c) { const EdgeInfo& I = info[(size_t)near[c].second]; if (I.f0 < 0 || I.f1 < 0) continue;
          // a point on a line of touch tells nothing of its ball (any ball through it that touches the other face holds); then the ball of another edge, that it does not fit, is not held against it
          if (!(surfDistance(S.f[(size_t)I.f0].s, p, true) > 0.02 * lo) || !(surfDistance(S.f[(size_t)I.f1].s, p, true) > 0.02 * lo)) { if (near[c].first < 2.5 * hi) touch = true; continue; } const ArcBall b = arcBall(p, n, S.f[(size_t)I.f0].s, S.f[(size_t)I.f1].s, lo, hi, z); if (std::isnan(b.off)) continue; told = true;
          bool past = false; for (const auto& en : ends) if (dot(b.c - en.first, en.second) > 0) past = true; const double off = past ? b.off : std::max(b.off, std::max(lo * (1 - 1e-3) - b.rho, b.rho - hi * (1 + 1e-3)));
          if (std::isnan(best.off) || off < best.off) { best = b; best.off = off; } }
        if (!told || (touch && best.off > tol)) continue; ++asked; if (best.off > tol) { if (!bad) std::snprintf(w, sizeof w, "the rounding (face %d) at (%.6g %.6g %.6g) lies on the arc of no ball of a radius %.4g .. %.4g between the faces: off %.3g (radius %.4g)", f, p.x, p.y, p.z, lo, hi, best.off, best.rho); ++bad; if (std::getenv("CHAIN_TRACE")) { std::fprintf(stderr, "vary: face %d kind %d (%.6g %.6g %.6g) off %.4g radius %.4g; edges", f, (int)R.f[(size_t)f].s.kind, p.x, p.y, p.z, best.off, best.rho); for (size_t c = 0; c < near.size() && c < 3; ++c) { const EdgeInfo& I = info[(size_t)near[c].second]; std::fprintf(stderr, " %d at %.4g (faces %.3g %.3g away)", near[c].second, near[c].first, surfDistance(S.f[(size_t)I.f0].s, p, true), surfDistance(S.f[(size_t)I.f1].s, p, true)); } std::fprintf(stderr, "\n"); } } } }
    if (!bad) return ""; char m[460]; std::snprintf(m, sizeof m, "%d of %d points: %s", bad, asked, w); return m; }

  // mix 3. Roundings that give a sheet and leave the chain's solid as it was: between two faces (FilletSrf, VariableFilletSrf), between a face
  // and a line (FilletSrfCrv), the ball held by three faces (SphereTangentToThreeSurfaces). Checked: the sheet sound, its two long sides on
  // mix 3: a rounding between two sheets made for it (not faces of the chain's solid): two planes at a slant, a plane and a pipe, two free
  // forms, faces of different width with leaning borders, a floor with a slanted border; along a line over a plane, a pipe, a free form,
  // a line that rises, a circle. Anywhere, at the sizes 1, 1e-2, 1e2. The chain's solid is not touched
  void builtSheet(int how) {
    Step st; st.op = how == 0 ? "ballsheet" : "curvesheet"; const int kind = g.I(5); const double ks[3] = {1, 1e-2, 1e2}; const double k = ks[g.I(3)]; const P3 o0 = g.dir(); const P3 zz = g.dir(); const P3 xx = g.dir(); const Frame W = frameZ(o0 * (3 * k), zz, xx);
    auto at = [&](double x, double y, double z) { return W.at(x * k, y * k, z * k); }; auto vec = [&](const P3& v) { return W.x * v.x + W.y * v.y + W.z * v.z; }; auto sheet = [&](const std::vector<P3>& q) { std::vector<P3> l; for (const P3& p : q) l.push_back(at(p.x, p.y, p.z)); return cornerSheet(l); };
    auto pipe = [&](const P3& axis, double R) { const Solid C = moved(makeCylinder(frameZ({0, 0, -3}, axis), R, 10), W, k); for (size_t f = 0; f < C.f.size(); ++f) if (C.f[f].s.kind != Surf::Plane) return faceSheet(C, (int)f); return C; };
    auto waves = [&](double h, bool upright) { std::vector<P3> q; for (int a = 0; a < 17; ++a) for (int b = 0; b < 5; ++b) { const double x = upright ? -6 + 0.75 * a : -8 + a, t = upright ? std::sin(0.9 * b) * h : std::sin(0.8 * a + b) * h; q.push_back(upright ? at(x, t, -2 + 2.0 * b) : at(x, -6 + 3.0 * b, t)); } return gridSheet(q, 5, {}, true); };
    char m[300]; const double t0 = clockMs(); const double tol = 1e-4 * 10 * k; static const char* names[2][5] = {{"slant", "pipe", "waves", "widths", "border"}, {"over a plane", "beside a pipe", "over waves", "rising", "a circle"}};
    auto sound = [&](const Solid& T) { std::string why; CheckOptions c; c.sheet = true; return fastCheck(T, &why, c) ? std::string() : "fastCheck: " + why; };
    auto onEdges = [&](const Solid& T, auto da, auto db) { bool onA = false, onB = false; for (const Edge& E : T.e) { double ma = 0, mb = 0; for (int i = 0; i <= 8; ++i) { const P3 q = E.c.eval(E.t0 + (E.t1 - E.t0) * i / 8); const double a = da(q), c = db(q); ma = std::max(ma, std::isnan(a) ? 1e300 : a); mb = std::max(mb, std::isnan(c) ? 1e300 : c); } if (ma <= tol) onA = true; if (mb <= tol) onB = true; } return onA && onB; };
    auto done = [&](const std::string& why, size_t faces) { st.ms = clockMs() - t0; if (why.empty()) { st.result = "ok"; st.faces = faces; } else { st.result = "wrong"; st.why = why; ++wrong; } put(st); };
    if (how == 0) {
      Solid A, B; P3 pa, pb; P3 alongLine{0, 0, 0}; bool flat = false; const double t = g.U(0.6, 2.5); const double c = std::cos(t), sn = std::sin(t);
      if (kind == 0) { A = sheet({{-6, -6, 0}, {6, -6, 0}, {6, 6, 0}, {-6, 6, 0}}); B = sheet({{-6, -c, -sn}, {6, -c, -sn}, {6, 6 * c, 6 * sn}, {-6, 6 * c, 6 * sn}}); pa = at(0, 3, 0); pb = at(0, 3 * c, 3 * sn); flat = true; }
      else if (kind == 1) { const double R = g.U(1.5, 3); const double lx = g.U(-0.3, 0.3); const double ly = g.U(-0.3, 0.3); const P3 ax = unit(P3{lx, ly, 1}); A = sheet({{-9, -9, 0}, {9, -9, 0}, {9, 9, 0}, {-9, 9, 0}}); B = pipe(ax, R); pa = at(R + 4, 0, 0); const P3 perp = unit(P3{1, 0, 0} - ax * ax.x); const P3 q = ax * (3 / ax.z) + perp * R; pb = at(q.x, q.y, q.z); }
      else if (kind == 2) { const double h = g.U(0.05, 0.25); const double h2 = g.coin(0.5) ? 0.0 : g.U(0.05, 0.25); A = waves(h, false); B = waves(h2, true); pa = at(0, 3, 0); pb = at(0, 0, 3); }
      else if (kind == 3) { const double x0 = g.U(-9, -3), x1 = g.U(3, 9), y0 = g.U(-9, -3), y1 = g.U(3, 9); const double a0 = g.U(-0.25, 0.25), a1 = g.U(-0.25, 0.25), b0 = g.U(-0.25, 0.25), b1 = g.U(-0.25, 0.25); const double h = 7;
        A = sheet({{x0, 0, 0}, {x1, 0, 0}, {x1 + a1 * h, h, 0}, {x0 + a0 * h, h, 0}}); B = sheet({{y0, 0, 0}, {y1, 0, 0}, {y1 + b1 * h, h * c, h * sn}, {y0 + b0 * h, h * c, h * sn}}); pa = at(0, 0.7 * h, 0); pb = at(0, 0.7 * h * c, 0.7 * h * sn); flat = true; }
      else { const double s0 = g.U(-2, 2), s1 = g.U(-2, 2); A = sheet({{-6, 0, 0}, {5, 0, 0}, {5 + s1, 6, 0}, {-6 + s0, 6, 0}}); B = sheet({{-7, -c, -sn}, {7, -c, -sn}, {7, 6 * c, 6 * sn}, {-7, 6 * c, 6 * sn}}); pa = at(0, 3, 0); pb = at(0, 3 * c, 3 * sn); flat = true; }
      if (flat) alongLine = unit(vec(P3{1, 0, 0}));
      const int nr = 1 + g.I(3); std::vector<std::array<double, 2>> radii; for (int i = 0; i < nr; ++i) { const double rr = g.U(0.3, kind == 2 ? 0.9 : 1.2) * k; const double sh = nr == 1 ? 0.0 : i == 0 ? 0.0 : i == nr - 1 ? 1.0 : g.U(0.3, 0.7); radii.push_back({sh, rr}); }
      double lo = 1e300, hi = 0; for (const auto& q : radii) { lo = std::min(lo, q[1]); hi = std::max(hi, q[1]); } const bool swap = g.coin(0.5);
      std::snprintf(m, sizeof m, "built %s, size %g%s, radii", names[0][kind], k, swap ? ", swapped" : ""); st.args = m; for (const auto& q : radii) { std::snprintf(m, sizeof m, " %.4g", q[1] / k); st.args += m; }
      const Surf& SA = A.f[0].s; const Surf& SB = B.f[0].s; auto da = [&](const P3& q) { return surfDistance(SA, q); }; auto db = [&](const P3& q) { return surfDistance(SB, q); };
      if (std::getenv("CHAIN_TRACE")) { std::fprintf(stderr, "builtsheet: kind %d k %g radii", kind, k); for (const auto& q : radii) std::fprintf(stderr, " %.17g %.17g", q[0], q[1]); std::fprintf(stderr, "\n"); }
      try { const Solid T = swap ? ballFillet(B, 0, pb, A, 0, pa, radii) : ballFillet(A, 0, pa, B, 0, pb, radii); std::string why = sound(T);
        if (why.empty() && !onEdges(T, [&](const P3& q) { return surfDistance(SA, q, true); }, [&](const P3& q) { return surfDistance(SB, q, true); })) why = "the sheet has no side on each face";
        if (why.empty()) why = radii.size() == 1 || T.f[0].s.kind != Surf::BSpline ? sheetJudge(T, lo * (1 - 1e-3), hi * (1 + 1e-3), da, db, tol) : rowJudge(T, lo * (1 - 1e-3), hi * (1 + 1e-3), da, db, tol, &radii, flat ? &alongLine : nullptr);
        if (why.empty() && radii.size() > 1 && T.f[0].s.kind != Surf::BSpline && T.f[0].s.kind != Surf::Cone) why = "radii that change on a surface of one kind";
        done(why, T.f.size()); }
      catch (const FastError& x) { refused(st, x, t0); } }
    else {
      Solid A; Path line; std::function<double(const P3&)> dl; P3 pa; const double r = g.U(0.5, 1.4) * k; const double hh = g.U(0.3, 1.6);
      if (kind == 0 || kind == 3) { const double h0 = hh * r / k; const double h1 = kind == 3 ? g.U(0.3, 1.6) * r / k : h0; A = sheet({{-6, -6, 0}, {6, -6, 0}, {6, 6, 0}, {-6, 6, 0}}); const P3 a = at(-4, 0, h0), b = at(4, 0, h1); line = linePath({a, b}); dl = [a, b](const P3& q) { return segDistance(q, a, b); }; pa = at(0, g.coin(0.5) ? 3 : -3, 0); }
      else if (kind == 1) { const double R = g.U(2, 3); A = pipe({0, 0, 1}, R); const double d = R + hh * r / k; const P3 a = at(d, 0, -1), b = at(d, 0, 5); line = linePath({a, b}); dl = [a, b](const P3& q) { return segDistance(q, a, b); }; const double an = g.coin(0.5) ? 0.6 : -0.6; pa = at(R * std::cos(an), R * std::sin(an), 2); }
      else if (kind == 2) { A = waves(g.U(0.03, 0.15), false); const double h0 = hh * r / k; const P3 a = at(-5, 0, h0), b = at(5, 0, h0); line = linePath({a, b}); dl = [a, b](const P3& q) { return segDistance(q, a, b); }; pa = at(0, 3, 0); }
      else { A = sheet({{-8, -8, 0}, {8, -8, 0}, {8, 8, 0}, {-8, 8, 0}}); const double R = g.U(2, 4); const double h0 = hh * r / k; Frame cf = W; cf.o = at(0, 0, h0); line = circlePath(cf, R * k); const P3 co = cf.o; const P3 cz = W.z; const double RR = R * k;
        dl = [co, cz, RR](const P3& q) { const P3 d = q - co; const double zc = dot(d, cz); const P3 pl = d - cz * zc; return std::sqrt((norm(pl) - RR) * (norm(pl) - RR) + zc * zc); }; pa = at(R + 2, 0, 0); }
      std::snprintf(m, sizeof m, "built %s, size %g, r %.4g, height %.3g r", names[1][kind], k, r / k, hh); st.args = m;
      const Surf& SA = A.f[0].s; auto da = [&](const P3& q) { return surfDistance(SA, q); };
      try { const Solid T = curveFillet(A, 0, pa, line, r); std::string why = sound(T); if (why.empty() && !onEdges(T, [&](const P3& q) { return surfDistance(SA, q, true); }, dl)) why = "the sheet has no side on the face and one on the line";
        if (why.empty()) why = sheetJudge(T, r, r, da, dl, tol); done(why, T.f.size()); }
      catch (const FastError& x) { refused(st, x, t0); } } }

  // what it rounds, each point of it on a ball that touches both (of the radius asked for); the ball as far as r from all three faces
  void sheets(int how) {
    Step st; st.op = how == 0 ? "ballsheet" : how == 1 ? "curvesheet" : "heldball"; const Box b = bbox(S); const double z = b.size(); std::vector<EdgeInfo> info; try { info = filletEdges(S); } catch (const FastError&) {}
    MeshOptions o; o.turn = 0.2; o.most = 40; const SolidMesh M = meshSolid(S, o); for (const FaceMesh& f : M.f) if (!f.ok) { st.result = "none"; st.args = "no mesh"; put(st); return; }
    char m[300]; const double t0 = clockMs(); const double tol = 1e-4 * z;
    // a point of face f about d from p (of its mesh: within its border)
    auto onFace = [&](int f, const P3& p, double d) { const FaceMesh& fm = M.f[(size_t)f]; P3 best = fm.p.empty() ? p : fm.p[0]; double e = 1e300; for (const P3& q : fm.p) { const double x = std::fabs(dist(q, p) - d); if (x < e) { e = x; best = q; } } return best; };
    auto sound = [&](const Solid& T) { std::string why; CheckOptions c; c.sheet = true; return fastCheck(T, &why, c) ? std::string() : "fastCheck: " + why; };
    // the edges of the sheet: one that lies on a, one on b (distances from a point)
    auto sides = [&](const Solid& T, auto da, auto db) { bool onA = false, onB = false; for (const Edge& E : T.e) { double ma = 0, mb = 0; for (int i = 0; i <= 8; ++i) { const P3 q = E.c.eval(E.t0 + (E.t1 - E.t0) * i / 8); const double a = da(q), c = db(q); ma = std::max(ma, std::isnan(a) ? 1e300 : a); mb = std::max(mb, std::isnan(c) ? 1e300 : c); } if (ma <= tol) onA = true; if (mb <= tol) onB = true; } return onA && onB; };
    auto balls = [&](const Solid& T, double lo, double hi, auto da, auto db) { return sheetJudge(T, lo, hi, da, db, tol); };
    auto done = [&](const std::string& why, size_t faces) { st.ms = clockMs() - t0; if (why.empty()) { st.result = "ok"; st.faces = faces; st.vol = 0; } else { st.result = "wrong"; st.why = why; ++wrong; } put(st); };
    if (how < 2 && g.coin(0.75)) { for (int k = 0; k < 3; ++k) builtSheet(how); return; }
    if (how == 0) {
      std::vector<int> l; for (size_t e = 0; e < info.size(); ++e) if ((info[e].kind == 1 || info[e].kind == -1) && info[e].f0 >= 0 && info[e].f1 >= 0 && info[e].f0 != info[e].f1 && info[e].length > 0.05 * z) l.push_back((int)e);
      if (l.empty()) { st.result = "none"; put(st); return; } const int e = l[(size_t)g.I((int)l.size())]; const EdgeInfo& I = info[(size_t)e]; const double top = std::min(0.25 * I.length, 0.08 * z);
      const int nr = 1 + g.I(3); std::vector<std::array<double, 2>> radii; for (int i = 0; i < nr; ++i) { const double rr = g.U(0.3, 1.0) * top; radii.push_back({nr == 1 ? 0.0 : (double)i / (nr - 1), rr}); }
      double lo = 1e300, hi = 0; for (const auto& q : radii) { lo = std::min(lo, q[1]); hi = std::max(hi, q[1]); }
      // a point of each face, across the edge from its middle into the face (the other face's normal tells which way: convex, away from it)
      auto into = [&](int f, int o2) { const Face& A = S.f[(size_t)f]; const Face& O = S.f[(size_t)o2]; const Edge& E = S.e[(size_t)e]; const double tm = 0.5 * (E.t0 + E.t1), h = 1e-4 * (E.t1 - E.t0); const P3 t = unit(E.c.eval(tm + h) - E.c.eval(tm - h));
        const UV q = A.s.nearest(I.m), q2 = O.s.nearest(I.m); const P3 n = A.s.normal(q.u, q.v) * (A.flip ? -1.0 : 1.0), n2 = O.s.normal(q2.u, q2.v) * (O.flip ? -1.0 : 1.0); P3 d = unit(cross(t, n)); if (dot(d, n2) * I.kind > 0) d = d * -1.0;
        const double far = std::min(3 * hi, 0.3 * I.length); const UV w = A.s.nearest(I.m + d * far); return A.s.eval(w.u, w.v); };
      const P3 pa = into(I.f0, I.f1), pb = into(I.f1, I.f0); std::snprintf(m, sizeof m, "faces %d %d by edge %d, radii", I.f0, I.f1, e); st.args = m; for (const auto& q : radii) { std::snprintf(m, sizeof m, " %.4g", q[1]); st.args += m; }
      const Surf& A = S.f[(size_t)I.f0].s; const Surf& B = S.f[(size_t)I.f1].s; auto da = [&](const P3& c) { return surfDistance(A, c); }; auto db = [&](const P3& c) { return surfDistance(B, c); };
      if (std::getenv("CHAIN_TRACE")) { std::fprintf(stderr, "ballsheet: pa %.17g %.17g %.17g pb %.17g %.17g %.17g radii", pa.x, pa.y, pa.z, pb.x, pb.y, pb.z); for (const auto& q : radii) std::fprintf(stderr, " %.17g %.17g", q[0], q[1]); std::fprintf(stderr, "\n"); }
      try { const Solid T = ballFillet(faceSheet(S, I.f0), 0, pa, faceSheet(S, I.f1), 0, pb, radii); std::string why = sound(T); if (why.empty() && !sides(T, [&](const P3& c) { return surfDistance(A, c, true); }, [&](const P3& c) { return surfDistance(B, c, true); })) why = "the sheet has no side on each face";
        // one radius: the normal of the sheet points to the centre of the ball; radii that change: its rows are arcs of the balls (rowJudge)
        if (why.empty()) why = radii.size() == 1 || T.f[0].s.kind != Surf::BSpline ? balls(T, lo * (1 - 1e-3), hi * (1 + 1e-3), da, db) : rowJudge(T, lo * (1 - 1e-3), hi * (1 + 1e-3), da, db, tol); done(why, T.f.size()); }
      catch (const FastError& x) { refused(st, x, t0); } }
    else if (how == 1) {
      const int f = g.I((int)S.f.size()); const FaceMesh& fm = M.f[(size_t)f]; if (fm.p.empty()) { st.result = "none"; put(st); return; } const size_t k = (size_t)g.I((int)fm.p.size()); const P3 c = fm.p[k]; const P3 n = unit(fm.n[k]);
      P3 t = cross(n, g.dir()); if (norm(t) < 1e-3) t = cross(n, P3{1, 0, 0}); t = unit(t); const double r = g.U(0.02, 0.08) * z; const double h = g.U(0.3, 1.6) * r; const double L = g.U(0.1, 0.3) * z;
      const P3 a = c + n * h - t * L, e2 = c + n * h + t * L; const P3 pa = onFace(f, c + cross(n, t) * (3 * r), 0); std::snprintf(m, sizeof m, "face %d, a line %.3g long %.3g over it, r %.4g", f, 2 * L, h, r); st.args = m;
      const Surf& A = S.f[(size_t)f].s; auto da = [&](const P3& q) { return surfDistance(A, q); }; auto dl = [&](const P3& q) { return segDistance(q, a, e2); };
      if (std::getenv("CHAIN_TRACE")) std::fprintf(stderr, "curvesheet: face %d pa %.17g %.17g %.17g line %.17g %.17g %.17g %.17g %.17g %.17g r %.17g\n", f, pa.x, pa.y, pa.z, a.x, a.y, a.z, e2.x, e2.y, e2.z, r);
      try { const Solid T = curveFillet(faceSheet(S, f), 0, pa, linePath({a, e2}), r); std::string why = sound(T); if (why.empty() && !sides(T, [&](const P3& c) { return surfDistance(A, c, true); }, dl)) why = "the sheet has no side on the face and one on the line";
        if (why.empty()) why = balls(T, r, r, da, dl); done(why, T.f.size()); }
      catch (const FastError& x) { refused(st, x, t0); } }
    else {
      std::vector<std::vector<int>> at(S.v.size()); std::vector<double> shortest(S.v.size(), 1e300);
      for (size_t e = 0; e < info.size() && e < S.e.size(); ++e) for (int v : {S.e[e].v0, S.e[e].v1}) { for (int f : {info[e].f0, info[e].f1}) if (f >= 0 && std::find(at[(size_t)v].begin(), at[(size_t)v].end(), f) == at[(size_t)v].end()) at[(size_t)v].push_back(f); shortest[(size_t)v] = std::min(shortest[(size_t)v], info[e].length); }
      std::vector<int> l; for (size_t v = 0; v < at.size(); ++v) if (at[v].size() == 3) l.push_back((int)v); if (l.empty()) { st.result = "none"; put(st); return; }
      const int v = l[(size_t)g.I((int)l.size())]; const double r = std::min(g.U(0.05, 0.3) * shortest[(size_t)v], 0.08 * z); const P3 p = S.v[(size_t)v].p;
      std::snprintf(m, sizeof m, "vertex %d faces %d %d %d r %.4g", v, at[(size_t)v][0], at[(size_t)v][1], at[(size_t)v][2], r); st.args = m;
      try { std::array<Solid, 3> sh; for (int i = 0; i < 3; ++i) sh[(size_t)i] = faceSheet(S, at[(size_t)v][(size_t)i]); const Ball3 B = heldBall(sh, {p, p, p}, r); std::string why;
        for (int i = 0; i < 3 && why.empty(); ++i) { const Surf& s = S.f[(size_t)at[(size_t)v][(size_t)i]].s; const double d = surfDistance(s, B.c), on = surfDistance(s, B.at[(size_t)i]);
          if (!std::isnan(d) && std::fabs(d - r) > tol) { std::snprintf(m, sizeof m, "the ball is %.6g from face %d, not r %.4g", d, at[(size_t)v][(size_t)i], r); why = m; }
          else if (!std::isnan(on) && on > tol) { std::snprintf(m, sizeof m, "where it touches face %d is %.3g off it", at[(size_t)v][(size_t)i], on); why = m; }
          else if (std::fabs(dist(B.at[(size_t)i], B.c) - r) > tol) { std::snprintf(m, sizeof m, "where it touches face %d is %.6g from its centre", at[(size_t)v][(size_t)i], dist(B.at[(size_t)i], B.c)); why = m; } }
        size_t faces = 0; if (why.empty()) { const Solid W = ballBetween(B, false), Pc = ballBetween(B, true); const double vw = fastVolume(W), want = 4 * PI / 3 * r * r * r; if (!(std::fabs(vw - want) <= 1e-6 * want)) { std::snprintf(m, sizeof m, "the whole ball: volume %.9g, wants %.9g", vw, want); why = m; } else why = sound(Pc); faces = Pc.f.size(); }
        done(why, faces); }
      catch (const FastError& x) { refused(st, x, t0); } } }

  // mix 4. Edges that go on smoothly in one another rounded with radii that change (fastFilletVary with several picks: each its own
  // chain). Checked as vary: the arcs of the balls, the volume one way, the zones of all the edges of the chains
  void varyChain() {
    Step st; st.op = "varychain"; const Box b = bbox(S); const double z = b.size(); std::vector<EdgeInfo> info; const int kind = g.coin(0.75) ? 1 : -1; std::vector<int> l = edgesOf(kind, 0.03 * z, info);
    if (l.empty()) { st.args = kind > 0 ? "convex" : "concave"; st.result = "none"; put(st); return; }
    std::vector<VaryPick> picks; std::vector<int> all; std::set<int> used; const int want = 1 + (g.coin(0.3) ? 1 : 0); char m[200]; st.args = kind > 0 ? "convex" : "concave"; double lo = 1e300, hi = 0;
    for (int tries = 0; tries < 6 && (int)picks.size() < want; ++tries) { const int e = l[(size_t)g.I((int)l.size())]; std::vector<int> ch; bool closed = false; try { ch = varyAlong(S, e, &closed); } catch (const FastError&) { continue; }
      std::set<int> vs; double shortest = 1e300; for (int x : ch) { vs.insert(S.e[(size_t)x].v0); vs.insert(S.e[(size_t)x].v1); shortest = std::min(shortest, info[(size_t)x].length); } bool clash = false; for (int v : vs) if (used.count(v)) clash = true; if (clash) continue;
      double total = 0; for (int x : ch) total += info[(size_t)x].length; const double top = std::min(0.25 * total, 0.08 * z); VaryPick P; P.edge = e; P.r0 = g.U(0.3, 1.0) * top; P.r1 = closed ? P.r0 : g.U(0.3, 1.0) * top; const int nm = g.I(3); double at = 0;
      for (int i = 0; i < nm; ++i) { at += g.U(0.1, 0.8) * (1 - at) / (nm - i + 0.5); const double rr = g.U(0.3, 1.0) * top; if (at < 0.95) P.mid.push_back({at, rr}); }
      lo = std::min({lo, P.r0, P.r1}); hi = std::max({hi, P.r0, P.r1}); for (const auto& q : P.mid) { lo = std::min(lo, q[1]); hi = std::max(hi, q[1]); }
      for (int v : vs) used.insert(v); for (int x : ch) all.push_back(x); picks.push_back(P); std::snprintf(m, sizeof m, " [edge %d of %zu%s r %.4g .. %.4g, %zu on the way]", e, ch.size(), closed ? " closed" : "", P.r0, P.r1, P.mid.size()); st.args += m; }
    if (picks.empty()) { st.result = "none"; put(st); return; }
    auto zone = std::make_shared<Zone>(); const double t0 = clockMs();
    try { Solid R = fastFilletVary(S, picks); std::vector<int> along = tangentChain(S, all); for (int x : along) roundZone(*zone, S, x, info[(size_t)x].f0, info[(size_t)x].f1, hi, 3e-3 * z);
      const std::string why = varyJudge(R, all, info, lo, hi, z); if (!why.empty()) { st.ms = clockMs() - t0; st.result = "wrong"; st.why = why; ++wrong; put(st); return; }
      accept(st, std::move(R), unknownIn(F, zone), 0, t0, kind > 0 ? -1 : +1); }
    catch (const FastError& x) { refused(st, x, t0); } }

  // mix 4. A map of space (a bend, a soft move: fb_deform). Checked: points of the old solid that are known to be in or out (the field) must
  // be so in the new one where the map takes them, and no point of the new one may lie in it twice (a fold: winding 2). Afterwards the
  // field is told by a mesh of the new solid
  void deform(bool soft) {
    Step st; st.op = soft ? "soft" : "bend"; const Box b = bbox(S); const double z = b.size(); const P3 c = (b.lo + b.hi) * 0.5; SpaceMap M; char m[240];
    try { if (!soft) { const int ax = g.I(3); P3 d{0, 0, 0}; (ax == 0 ? d.x : ax == 1 ? d.y : d.z) = 1; const double len = ax == 0 ? b.hi.x - b.lo.x : ax == 1 ? b.hi.y - b.lo.y : b.hi.z - b.lo.z; const double t = g.U(0.1, 0.6); const P3 o = c - d * (len * (0.5 - t)); const P3 e = o + d * (len * g.U(0.3, 0.8)); P3 side = cross(d, g.dir()); if (norm(side) < 1e-3) side = cross(d, P3{0.3, 0.5, 0.8}); side = unit(side); const double an = g.U(0.15, 1.0); const bool both = g.coin(0.3);
          M = bendMap(o, e, side, an, both); std::snprintf(m, sizeof m, "axis %d from %.3g by %.3g, angle %.3g%s", ax, t, dist(o, e), an, both ? ", both ways" : ""); }
        else { MeshOptions o; o.turn = 0.3; o.most = 30; const SolidMesh SM = meshSolid(S, o); std::vector<P3> pts, nrm; for (const FaceMesh& f : SM.f) for (size_t i = 0; i < f.p.size(); ++i) { pts.push_back(f.p[i]); nrm.push_back(f.n[i]); } if (pts.empty()) { st.result = "none"; put(st); return; }
          const size_t k = (size_t)g.I((int)pts.size()); const double r = g.U(0.2, 0.6) * z; const double h = g.U(0.03, 0.2) * r * (g.coin(0.5) ? 1 : -1); const P3 d = unit(nrm[k]) * h; M = softMap(pts[k], r, d); std::snprintf(m, sizeof m, "at (%.3g %.3g %.3g) r %.3g by %.3g", pts[k].x, pts[k].y, pts[k].z, r, h); } }
    catch (const FastError& e) { st.args = m; refused(st, e, clockMs()); return; }
    st.args = m; const double t0 = clockMs();
    try { Solid R = deformed(S, M); st.ms = clockMs() - t0; double vol = 0; std::string why = sound(R, vol); std::vector<Tri> TR; if (why.empty() && !meshOf(R, TR)) why = "no mesh of the result";
      if (why.empty()) { const double mg = 2 * 3e-3 * z; int bad = 0, asked = 0, folds = 0; char w[240] = ""; Rng h((seed + 7) * 0x9e3779b97f4a7c15ull ^ (unsigned long long)log.size()); std::vector<Tri> TS;
        for (int i = 0; i < 2 * points; ++i) { const double tx = h.U(-0.05, 1.05); const double ty = h.U(-0.05, 1.05); const double tz = h.U(-0.05, 1.05); const P3 p{b.lo.x + (b.hi.x - b.lo.x) * tx, b.lo.y + (b.hi.y - b.lo.y) * ty, b.lo.z + (b.hi.z - b.lo.z) * tz};
          const double f = F(p); if (!(std::fabs(f) > mg)) continue; const P3 q = M.at(p); const double wn = winding(TR, q); ++asked; if (wn > 1.5 || wn < -0.5) { ++folds; if (!bad && !folds) {} }
          const bool in = std::fabs(wn) > 0.5; if (in && f > 0 && wn < 1.5) { if (TS.empty()) meshOf(S, TS); if (alsoFrom(M, TS, q, z)) continue; } if (in != (f < 0) || wn > 1.5 || wn < -0.5) { if (!bad) std::snprintf(w, sizeof w, "(%.6g %.6g %.6g) %s, taken to (%.6g %.6g %.6g): winding %.3g", p.x, p.y, p.z, f < 0 ? "in" : "out", q.x, q.y, q.z, wn); ++bad; } }
        if (bad) { char x[400]; std::snprintf(x, sizeof x, "%d of %d points on the wrong side after the map (%d where it lies on itself), first %s", bad, asked, folds, w); why = x; } }
      if (!why.empty()) { st.result = "wrong"; st.why = why; ++wrong; put(st); return; }
      st.result = "ok"; st.vol = vol; st.faces = R.f.size(); S = std::move(R); F = meshField(S); V = vol; put(st); }
    catch (const FastError& e) { refused(st, e, t0); } }

  // mix 4. A rib carried down onto the solid (ribOnto: a line above it, a width, half to either side or all to one) and fins on a flat face
  // (finsOn: heights at the ends, or three places). The rib: the volume grows by what it tells, nothing of the solid goes, nothing appears
  // away from the column under the line. The fins: sheets, sound, standing on the line, as high as told: their area, with two heights
  // L (h0 + h1) / 2, with three between L times the least and the largest; every point over the face, no higher than the largest
  void rib() {
    Step st; st.op = "rib"; const Box b = bbox(S); const double z = b.size(); const double x0 = b.lo.x + (b.hi.x - b.lo.x) * g.U(0.15, 0.85); const double y0 = b.lo.y + (b.hi.y - b.lo.y) * g.U(0.15, 0.85); const double x1 = b.lo.x + (b.hi.x - b.lo.x) * g.U(0.15, 0.85); const double y1 = b.lo.y + (b.hi.y - b.lo.y) * g.U(0.15, 0.85);
    const double top = b.hi.z + 0.2 * z; const P3 a{x0, y0, top}, e{x1, y1, top}; const double w = g.U(0.02, 0.08) * z; BossOptions o; o.side = g.I(3) - 1; char m[200]; std::snprintf(m, sizeof m, "from (%.3g %.3g) to (%.3g %.3g) at %.3g, width %.3g, side %d", x0, y0, x1, y1, top, w, o.side); st.args = m;
    if (dist(a, e) < 0.05 * z) { st.result = "none"; put(st); return; } const double t0 = clockMs();
    try { BossReport rep; Solid R = ribOnto(S, linePath({a, e}), w, o, &rep); const double reach = (o.side == 0 ? 0.5 : 1.0) * w + 3e-3 * z;
      Field f = [Fo = F, a, e, reach](const P3& p) { const double v = Fo(p); const P3 pa{a.x, a.y, 0}, pe{e.x, e.y, 0}, pp{p.x, p.y, 0}; if (segDistance(pp, pa, pe) < reach) return v < 0 ? v : 0.0; return v; };
      accept(st, std::move(R), f, 0, t0, +1, rep.added > 0 ? V + rep.added : -1, 1e-5 * (V + std::fabs(rep.added))); }
    catch (const FastError& x) { refused(st, x, t0); } }

  void fins() {
    Step st; st.op = "fins"; const double z = bbox(S).size(); std::vector<int> flat; for (size_t f = 0; f < S.f.size(); ++f) if (S.f[f].s.kind == Surf::Plane) flat.push_back((int)f); if (flat.empty()) { st.result = "none"; put(st); return; }
    const int f = flat[(size_t)g.I((int)flat.size())]; MeshOptions mo; mo.turn = 0.3; mo.most = 40; const SolidMesh SM = meshSolid(S, mo); if (f >= (int)SM.f.size() || !SM.f[(size_t)f].ok || SM.f[(size_t)f].tri.size() < 6) { st.result = "none"; put(st); return; }
    const FaceMesh& fm = SM.f[(size_t)f]; const int nt = (int)fm.tri.size() / 3; auto cen = [&](int t) { return (fm.p[(size_t)fm.tri[3 * t]] + fm.p[(size_t)fm.tri[3 * t + 1]] + fm.p[(size_t)fm.tri[3 * t + 2]]) * (1.0 / 3); };
    const P3 a = cen(g.I(nt)); const P3 e = cen(g.I(nt)); const double L = dist(a, e); if (L < 0.05 * z) { st.result = "none"; put(st); return; }
    const bool three = g.coin(0.4); std::vector<std::array<double, 2>> hs{{0, g.U(0.03, 0.2) * z}}; if (three) hs.push_back({g.U(0.3, 0.7), g.U(0.03, 0.2) * z}); hs.push_back({1, g.U(0.03, 0.2) * z});
    double hlo = 1e300, hhi = 0; for (const auto& q : hs) { hlo = std::min(hlo, q[1]); hhi = std::max(hhi, q[1]); } char m[200]; std::snprintf(m, sizeof m, "face %d, %.3g long, heights", f, L); st.args = m; for (const auto& q : hs) { std::snprintf(m, sizeof m, " %.3g", q[1]); st.args += m; }
    const Face& F0 = S.f[(size_t)f]; const UV q0 = F0.s.nearest(a); const P3 n = unit(F0.s.normal(q0.u, q0.v)) * (F0.flip ? -1.0 : 1.0); const double t0 = clockMs(); const double tol = 1e-5 * z;
    try { const std::vector<Solid> l = finsOn(S, f, linePath({a, e}), hs); std::string why; double area = 0;
      for (const Solid& T : l) { std::string w; CheckOptions c; c.sheet = true; if (!fastCheck(T, &w, c)) { why = "fastCheck: " + w; break; } area += areaMoments(T).m;
        for (const Vertex& v : T.v) { const double up = dot(v.p - a, n); const P3 flatp = v.p - n * up; if (up < -tol || up > hhi + tol || segDistance(flatp, a, e) > tol) { char x[200]; std::snprintf(x, sizeof x, "a corner of a fin at (%.6g %.6g %.6g) is %.4g over the face and %.3g off the line", v.p.x, v.p.y, v.p.z, up, segDistance(flatp, a, e)); why = x; break; } } if (!why.empty()) break; }
      if (why.empty()) { const double want = (hs.front()[1] + hs.back()[1]) * 0.5 * L; if (!three ? std::fabs(area - want) > 1e-6 * want + tol * L : (area < L * hlo * (1 - 1e-6) || area > L * hhi * (1 + 1e-6))) { char x[200]; std::snprintf(x, sizeof x, "the fins have an area of %.9g; %s %.9g", area, three ? "between L times the heights: up to" : "the heights want", three ? L * hhi : want); why = x; } }
      st.ms = clockMs() - t0; if (why.empty()) { st.result = "ok"; st.faces = l.size(); } else { st.result = "wrong"; st.why = why; ++wrong; } put(st); }
    catch (const FastError& x) { refused(st, x, t0); } }

  // mix 4. A part made as a real one (tools/fb/fb_parts.hpp): a hole, a slot or a countersunk hole taken out again (withoutFeature), held
  // against the same part made without that step (replay); a hole moved (withHoles), held against that part less the hole at its new place (movedJudge). The chain's solid
  // is not touched
  void feature() {
    Step st; st.op = "feature"; const unsigned ps = (unsigned)(g.next() & 0xffffffu); char m[200]; const double t0 = clockMs(); fparts::Part P;
    try { P = fparts::makePart(ps); } catch (const FastError& e) { std::snprintf(m, sizeof m, "part %u", ps); st.args = m; refused(st, e, t0); return; }
    std::vector<int> ks; for (size_t k = 0; k < P.steps.size(); ++k) { const auto& q = P.steps[k]; if (q.done && !q.faces.empty() && (q.kind == "hole" || q.kind == "blind" || q.kind == "sink" || q.kind == "slot" || q.kind == "split") && fparts::aloneOf(P, (int)k)) ks.push_back((int)k); }
    if (ks.empty()) { std::snprintf(m, sizeof m, "part %u: nothing alone", ps); st.args = m; st.result = "none"; put(st); return; }
    const int k = ks[(size_t)g.I((int)ks.size())]; const int f = P.steps[(size_t)k].faces[0]; const bool move = g.coin(0.4) && P.steps[(size_t)k].kind != "slot"; std::snprintf(m, sizeof m, "part %u (%zu faces), %s %s of step %d, face %d", ps, P.s.f.size(), move ? "move" : "without", P.steps[(size_t)k].kind.c_str(), k, f); st.args = m;
    const double V0 = fastVolume(P.s); const double t1 = clockMs();
    try { std::string why; size_t faces = 0;
      if (!move) { std::vector<int> gone; const Solid R = withoutFeature(P.s, f, &gone); faces = R.f.size(); std::string w; if (!fastCheck(R, &w)) why = "fastCheck: " + w;
        else {
          // featureAt may take more than the step (the faces of other steps beside it, over curved faces): then the part made without all the steps whose
          // faces went is the referee, when they went whole and none of the block did; else what went is only told as wider
          std::set<int> skip; bool block = false; for (int x : gone) { const int s2 = P.made[(size_t)x]; if (s2 < 0) block = true; else skip.insert(s2); } bool whole = !block; for (int s2 : skip) for (int x : P.steps[(size_t)s2].faces) if (std::find(gone.begin(), gone.end(), x) == gone.end()) whole = false;
          if (skip.size() > 1) { std::snprintf(m, sizeof m, ", wider: %zu faces of %zu steps%s", gone.size(), skip.size(), block ? " and of the block" : ""); st.args += m; }
          bool same = true; if (whole) { const Solid W = fparts::replay(P, skip, &same); if (same) { const double v1 = fastVolume(R), v2 = fastVolume(W); if (!(std::fabs(v1 - v2) <= 1e-5 * v2)) { std::snprintf(m, sizeof m, "without the %s (%zu steps): volume %.9g, the part made without them %.9g", P.steps[(size_t)k].kind.c_str(), skip.size(), v1, v2); why = m; } } } } }
      else { const Hole H = holeAt(P.s, f); const P3 dir = P.steps[(size_t)k].dir; P3 d = cross(norm(dir) > 0 ? unit(dir) : P3{0, 0, 1}, g.dir()); if (norm(d) < 1e-3) d = P3{1, 0, 0}; d = unit(d) * (g.U(0.02, 0.08) * bbox(P.s).size()); Affine A = stillMap(); A.o = d; Affine B = stillMap(); B.o = d * -1.0;
        const std::vector<Solid> R = withHoles(P.s, H, {A}, false); if (R.size() != 1) why = "moved: " + std::to_string(R.size()) + " solids"; else { std::string w; if (!fastCheck(R[0], &w)) why = "fastCheck: " + w; faces = R[0].f.size();
          if (why.empty()) {
            // the solid without the hole: the part made without its steps, where they are the hole and nothing else; else the hole filled (the engine's own: told)
            std::set<int> skip; bool whole = true; for (int x : H.faces) { const int s2 = P.made[(size_t)x]; if (s2 < 0) whole = false; else skip.insert(s2); } for (int s2 : skip) for (int x : P.steps[(size_t)s2].faces) if (std::find(H.faces.begin(), H.faces.end(), x) == H.faces.end()) whole = false;
            bool same = false; Solid W; if (whole) try { W = fparts::replay(P, skip, &same); } catch (const FastError&) { same = false; } if (!same) W = filled(P.s, H);
            const HoleMoved J = movedJudge(P.s, W, R[0], H.faces, d, ps); why = J.why; const double v1 = fastVolume(R[0]); std::snprintf(m, sizeof m, ", by %.3g, %.3g of it cuts%s, volume %+.3g", norm(d), J.share, same ? "" : " (held against the filled solid)", v1 - V0); st.args += m; } } }
      st.ms = clockMs() - t1; if (why.empty()) { st.result = "ok"; st.faces = faces; } else { st.result = "wrong"; st.why = why; ++wrong; } put(st); }
    catch (const FastError& x) { refused(st, x, t1); } }

  // mix 4. The solid pressed flat along x, y or z (pressedFlat): sheets in the plane, their area that of the shadow of a mesh of the solid
  // (its triangles laid on a grid of 256 x 256 cells: what the grid cannot tell is the cells along the border)
  void press() {
    Step st; st.op = "press"; const Box b = bbox(S); const double z = b.size(); const int ax = g.I(3); const double lo = ax == 0 ? b.lo.x : ax == 1 ? b.lo.y : b.lo.z; const double val = lo - 0.1 * z; char m[100]; std::snprintf(m, sizeof m, "along %c", "xyz"[ax]); st.args = m; const double t0 = clockMs();
    try { const std::vector<Solid> l = pressedFlat(S, ax, val); double area = 0; std::string why; auto co = [&](const P3& p) { return ax == 0 ? p.x : ax == 1 ? p.y : p.z; };
      for (const Solid& T : l) { std::string w; CheckOptions c; c.sheet = true; if (!fastCheck(T, &w, c)) { why = "fastCheck: " + w; break; } area += areaMoments(T).m; for (const Vertex& v : T.v) if (std::fabs(co(v.p) - val) > 1e-6 * z) { why = "a corner off the plane"; break; } }
      st.ms = clockMs() - t0;
      if (why.empty()) { std::vector<Tri> TS; if (meshOf(S, TS)) { auto uu = [&](const P3& p) { return ax == 0 ? p.y : p.x; }; auto vv = [&](const P3& p) { return ax == 2 ? p.y : p.z; }; double u0 = 1e300, u1 = -1e300, v0 = 1e300, v1 = -1e300;
          // the grid over the mesh itself: the box of the corners misses what bulges out between them
          for (const Tri& t : TS) for (const P3& q : {t.a, t.b, t.c}) { u0 = std::min(u0, uu(q)); u1 = std::max(u1, uu(q)); v0 = std::min(v0, vv(q)); v1 = std::max(v1, vv(q)); }
          const int N = 256; const double du = (u1 - u0) / N, dv = (v1 - v0) / N; std::vector<char> cov((size_t)N * N, 0);
          for (const Tri& t : TS) { const double a0 = uu(t.a), a1 = vv(t.a), b0 = uu(t.b), b1 = vv(t.b), c0 = uu(t.c), c1 = vv(t.c); const double ar = (b0 - a0) * (c1 - a1) - (c0 - a0) * (b1 - a1); if (!(std::fabs(ar) > 0)) continue;
            const int i0 = std::max(0, (int)((std::min({a0, b0, c0}) - u0) / du)), i1 = std::min(N - 1, (int)((std::max({a0, b0, c0}) - u0) / du)), j0 = std::max(0, (int)((std::min({a1, b1, c1}) - v0) / dv)), j1 = std::min(N - 1, (int)((std::max({a1, b1, c1}) - v0) / dv));
            for (int i = i0; i <= i1; ++i) for (int j = j0; j <= j1; ++j) { const double x = u0 + (i + 0.5) * du, y = v0 + (j + 0.5) * dv; const double w0 = (b0 - x) * (c1 - y) - (c0 - x) * (b1 - y), w1 = (c0 - x) * (a1 - y) - (a0 - x) * (c1 - y), w2 = (a0 - x) * (b1 - y) - (b0 - x) * (a1 - y);
                if ((w0 >= 0 && w1 >= 0 && w2 >= 0) || (w0 <= 0 && w1 <= 0 && w2 <= 0)) cov[(size_t)i * N + j] = 1; } }
          long long in = 0, edge = 0; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) { if (!cov[(size_t)i * N + j]) continue; ++in; bool border = i == 0 || j == 0 || i == N - 1 || j == N - 1; for (int di = -1; di <= 1 && !border; ++di) for (int dj = -1; dj <= 1; ++dj) if (!cov[(size_t)(i + di) * N + j + dj]) border = true; edge += border; }
          const double A = (double)in * du * dv, slack = (double)edge * du * dv + 1e-3 * A; if (std::fabs(area - A) > slack) { char x[200]; std::snprintf(x, sizeof x, "the sheets have an area of %.6g, the shadow of the mesh %.6g (cells along the border %.3g)", area, A, (double)edge * du * dv); why = x; } } }
      if (why.empty()) { st.result = "ok"; st.faces = l.size(); } else { st.result = "wrong"; st.why = why; ++wrong; } put(st); }
    catch (const FastError& x) { refused(st, x, t0); } }

  void go(int n) {
    start(); steps = n;
    for (int i = 1; i < n && !S.f.empty(); ++i) { const double r = g.u(); if (!quiet) std::printf("%d ", i); before(i);
      if (std::getenv("CHAIN_TRACE")) { std::fprintf(stderr, "step %d r %.4f\n", i, r); std::fflush(stderr); }
      if (mix == 4) { if (r < 0.14) boolean(); else if (r < 0.17) many(); else if (r < 0.20) roundSplit(); else if (r < 0.25) round(0); else if (r < 0.28) round(1); else if (r < 0.38) varyChain(); else if (r < 0.45) deform(false); else if (r < 0.51) deform(true); else if (r < 0.56) rib(); else if (r < 0.61) fins(); else if (r < 0.67) feature(); else if (r < 0.71) press(); else if (r < 0.76) split(); else if (r < 0.79) mirror(); else if (r < 0.82) move(false); else if (r < 0.86) push(); else if (r < 0.88) nurbs(); else step(); }
      else if (mix == 3) { if (r < 0.17) boolean(); else if (r < 0.21) many(); else if (r < 0.27) profile(); else if (r < 0.31) roundSplit(); else if (r < 0.37) round(0); else if (r < 0.41) round(1); else if (r < 0.43) round(2); else if (r < 0.49) vary(false); else if (r < 0.53) vary(true); else if (r < 0.58) sheets(0); else if (r < 0.62) sheets(1); else if (r < 0.66) sheets(2); else if (r < 0.70) split(); else if (r < 0.73) mirror(); else if (r < 0.76) move(false); else if (r < 0.78) move(true); else if (r < 0.83) push(); else if (r < 0.86) nurbs(); else if (r < 0.88 && slow) offset(false); else if (r < 0.90 && slow) offset(true); else step(); }
      else if (mix == 2) { if (r < 0.20) boolean(); else if (r < 0.26) many(); else if (r < 0.34) profile(); else if (r < 0.40) roundSplit(); else if (r < 0.48) round(0); else if (r < 0.54) round(1); else if (r < 0.57) round(2); else if (r < 0.62) split(); else if (r < 0.66) mirror(); else if (r < 0.70) move(false); else if (r < 0.73) move(true); else if (r < 0.79) push(); else if (r < 0.84) nurbs(); else if (r < 0.87 && slow) offset(false); else if (r < 0.90 && slow) offset(true); else step(); }
      else if (mix == 1) { if (r < 0.25) boolean(); else if (r < 0.33) many(); else if (r < 0.43) round(0); else if (r < 0.50) round(1); else if (r < 0.54) round(2); else if (r < 0.61) split(); else if (r < 0.65) mirror(); else if (r < 0.70) move(false); else if (r < 0.73) move(true); else if (r < 0.79) push(); else if (r < 0.85) nurbs(); else if (r < 0.88 && slow) offset(false); else if (r < 0.91 && slow) offset(true); else step(); }
      else if (r < 0.30) boolean(); else if (r < 0.42) round(0); else if (r < 0.50) round(1); else if (r < 0.55) round(2); else if (r < 0.63) split(); else if (r < 0.68) mirror(); else if (r < 0.74) move(false); else if (r < 0.78) move(true); else if (r < 0.86) push(); else if (r < 0.90 && slow) offset(false); else if (r < 0.93 && slow) offset(true); else step();
      after();
      if (!S.f.empty() && bbox(S).size() > 50) break; } }
};

}  // namespace chain

