// tools/fb/fb_parts.hpp — solids that look like real parts, made from a seed: for tests and tools of every lane (heal, Booleans, roundings, checks).
//
//   fparts::Part p = fparts::makePart(seed, options)    a plate, a box with a pocket, or a bracket (an L) with holes through and blind, countersunk holes, bosses, ribs, slots,
//                                                       roundings of several radii and chamfers. Every kind the options allow is tried on every part; what the engine refuses is
//                                                       left out (Step::done = false) and the rest goes on.
//   p.s                                                 the solid
//   p.steps[k]                                          what was done, in order: its kind, the volume before and after it, its own faces (Step::faces, of p.s)
//   p.made[f]                                           which step the face f of p.s came from: -1 the block it began with
//   fparts::replay(p, skip)                             the same part made again without the steps of `skip`, the rest as they were (the same places and edges, told by where they
//                                                       are, not by number). This is what is left when those steps are taken out again: the referee of withoutFeature and the like
//   fparts::aloneOf(p, k)                               no later step touches the faces of step k (no face of a later step shares an edge with them): then the volume without k is
//                                                       p's volume minus what step k added (Step::after - Step::before)
//
// The block it begins with: a plate, a box with a pocket, or a bracket (an L seen from the side). Its deck (Part::deck): the top of the plate, the floor of the pocket, the foot of
// the bracket; holes, posts and slots go there. Then, in this order, as in a real part: what goes into the deck and what stands on it; roundings, the large ones first; chamfers.
// Kinds of steps (Step::kind):
//   hole      a round hole through                     blind   one with a flat floor            sink    a hole through with a countersink (a cone at its mouth)
//   split     a hole through whose wall is two halves of a cylinder, as STEP files have it
//   boss      a round post on the deck                 rib     a thin wall on the deck          slot    a groove with round ends (half cylinders)
//   corner    the three convex edges at a corner, one radius: a ball where three roundings meet
//   upright   the upright outer edges of the block, one large radius        pocket   the upright inner edges of the pocket
//   rim       then the edges of the top round about: as large (a ball in each corner) or smaller (roundings of two radii run into one another)
//   floor     the edges of the floor of the pocket round about: they go round the roundings of the upright edges
//   ribup     the upright edges of a rib               foot    the foot of a post or of a rib (concave): it goes round the upright roundings of what stands
//   cap       the top of a post or of a rib rounded    net     all the convex edges of one flat face, one radius: a net of roundings with its corners
//   round     one convex edge (and what goes on smoothly from it)           chamfer  one convex edge cut off flat
// A part has 50 to 300 faces mostly (15 to 70 steps tried); one takes about a second.
// The random numbers are its own (splitmix64): the same seed gives the same part with any compiler or standard library.
#pragma once
#include "fast/fb_boolean.hpp"
#include "fast/fb_chamfer.hpp"
#include "fast/fb_check.hpp"
#include "fast/fb_fillet.hpp"
#include "fast/fb_hole.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_tidy.hpp"
#include "fast/fb_volume.hpp"
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>
#include <vector>

namespace fparts {
using namespace fb;

// its own random numbers: the same everywhere
struct Rand {
  std::uint64_t x = 0;
  explicit Rand(std::uint64_t s) : x(s) { x = next() ^ 0x632BE59BD9B4E019ull; next(); }   // (the seed mixed first: seeds next to one another give unlike rows)
  std::uint64_t next() { std::uint64_t z = (x += 0x9E3779B97F4A7C15ull); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }
  double u() { return (double)(next() >> 11) * (1.0 / 9007199254740992.0); }
  double u(double a, double b) { return a + (b - a) * u(); }
  int i(int a, int b) { return a + (int)(next() % (std::uint64_t)(b - a + 1)); }
  bool p(double q) { return u() < q; }
};

struct PartOptions { int features = -1; bool fillets = true, chamfers = true, holes = true, standing = true; int without = -1; };      // features < 0: from the seed (15 to 70). without: the step of this number is left out (a part as it was before the engine could do it)

// what a step does, told so that it can be done again on another solid: places, and edges by a point on them
struct Step {
  std::string kind;
  P3 at, dir; double r = 0, r2 = 0, h = 0, w = 0, len = 0;   // where and how large (each kind uses some)
  std::vector<P3> picks; std::vector<double> radii;          // roundings and chamfers: a point on each edge, and its radius or size
  bool done = false; double before = 0, after = 0; std::vector<int> faces;
};
struct Part { Solid s; std::vector<Step> steps; std::vector<int> made; std::string base; P3 lo, hi; unsigned seed = 0;
  double deck = 0; P3 dlo, dhi; };   // deck: the height of the flat face the holes, posts and slots go into (the top of a plate, the floor of a box, the foot of a bracket), within dlo..dhi

namespace detail {
inline bool sameSurf(const Surf& a, const Surf& b, double e) {
  if (a.kind != b.kind) return false; auto close = [&](const P3& p, const P3& q) { return dist(p, q) <= e; };
  if (a.kind == Surf::BSpline) { if (a.cp.size() != b.cp.size()) return false; for (size_t i = 0; i < a.cp.size(); ++i) if (!close(a.cp[i], b.cp[i])) return false; return true; }
  if (std::fabs(a.r - b.r) > e || std::fabs(a.r2 - b.r2) > 1e-9 * (1 + std::fabs(a.r2))) return false;
  if (a.kind == Surf::Plane) return std::fabs(std::fabs(dot(a.f.z, b.f.z)) - 1) < 1e-12 && std::fabs(dot(b.f.o - a.f.o, a.f.z)) <= e;
  if (std::fabs(std::fabs(dot(a.f.z, b.f.z)) - 1) > 1e-12) return false; const P3 d = b.f.o - a.f.o;
  if (a.kind == Surf::Cylinder) return norm(d - a.f.z * dot(d, a.f.z)) <= e;
  return close(a.f.o, b.f.o) || (a.kind == Surf::Sphere && close(a.f.o, b.f.o)); }
// the edge of S nearest to p, within e; -1: none
inline int edgeAt(const Solid& S, const P3& p, double e) { int best = -1; double bd = e; for (size_t k = 0; k < S.e.size(); ++k) { const Edge& E = S.e[k]; double d = 0; closestOnCurve(E.c, E.t0, E.t1, p, &d); if (d < bd) { bd = d; best = (int)k; } } return best; }
inline P3 midOf(const Edge& E) { return E.c.eval(0.5 * (E.t0 + E.t1)); }
inline double sizeOf(const Solid& S) { return boxOf(S).size(); }
inline int topFace(const Solid& S, double z) { for (size_t f = 0; f < S.f.size(); ++f) { const Surf& s = S.f[f].s; if (s.kind == Surf::Plane && std::fabs(s.f.z.z) > 1 - 1e-12 && std::fabs(s.f.o.z - z) < 1e-9 && ((s.f.z.z > 0) != S.f[f].flip)) return (int)f; } return -1; }
}  // namespace detail

// one step done to S; false: refused, S as it was
inline bool apply(Solid& S, Step& st, const Part& P) {
  const double size = detail::sizeOf(S), e = 1e-6 * size; Solid R;
  try {
    const std::string& k = st.kind;
    if (k == "hole" || k == "blind" || k == "sink" || k == "split") {
      const int top = detail::topFace(S, P.deck); if (top < 0) return false; HoleWant w; if (k == "blind") w.depth = st.h;
      if (k == "split") { Frame f; f.o = st.at + P3{0, 0, 1}; const double r = st.r; Solid t = makePrism(f, {{r, 0}, {-r, 0}}, {1, 1}, -(P.deck - P.lo.z) - 2, 0); R = fastBoolean(S, t, Op::Difference); }
      else { std::vector<Solid> tools{roundTool(S, top, st.at, st.r, w)};
        if (k == "sink") { Frame m; m.o = st.at + P3{0, 0, 1}; m.x = {1, 0, 0}; m.y = {0, -1, 0}; m.z = {0, 0, -1}; tools.push_back(makeCone(m, st.r2 + 1, 0, st.r2 + 1)); }  // (a quarter turn wide, the mouth r2)
        const std::vector<Solid> l = cutHoles(S, tools); if (l.size() != 1) return false; R = l[0]; } }
    else if (k == "boss") { const double d = std::min(0.5 * st.h, 0.5 * (P.deck - P.lo.z)); Frame f; f.o = st.at - P3{0, 0, d}; R = fastBoolean(S, makeCylinder(f, st.r, st.h + d), Op::Union); }
    else if (k == "rib") { const double d = std::min(0.5 * st.h, 0.5 * (P.deck - P.lo.z)); Frame f; f.o = st.at - P3{0, 0, d}; f.x = unit(st.dir); f.y = cross(f.z, f.x); f.o = f.o - f.y * (0.5 * st.w); R = fastBoolean(S, makeBox(f, st.len, st.w, st.h + d), Op::Union); }
    else if (k == "slot") { Frame f; f.o = st.at; f.x = unit(st.dir); f.y = cross(f.z, f.x); const double r = 0.5 * st.w, L = st.len; Solid t = makePrism(f, {{0, -r}, {L, -r}, {L, r}, {0, r}}, {0, 1, 0, 1}, -st.h, 1); R = fastBoolean(S, t, Op::Difference); }
    else if (k == "chamfer") { std::vector<ChamferPick> c; for (size_t i = 0; i < st.picks.size(); ++i) { const int ed = detail::edgeAt(S, st.picks[i], e); if (ed < 0) return false; ChamferPick q; q.edge = ed; q.a = st.radii[i]; c.push_back(q); } R = fastChamfer(S, c); }
    else { std::vector<FilletPick> c; for (size_t i = 0; i < st.picks.size(); ++i) { const int ed = detail::edgeAt(S, st.picks[i], e); if (ed < 0) return false; c.push_back({ed, st.radii[i]}); } if (c.empty()) return false; R = fastFillet(S, c); }
  } catch (const FastError& x) { if (std::getenv("FBP_WHY")) std::fprintf(stderr, "step %s refused: %s %s\n", st.kind.c_str(), x.kind.c_str(), x.what()); return false; }
  std::string why; if (!fastCheck(R, &why)) return false; if (asSolids(R).size() != 1) return false;
  const double v0 = fastVolume(S), v1 = fastVolume(R); if (!(std::fabs(v1 - v0) > 1e-9 * std::fabs(v0))) return false;
  st.before = v0; st.after = v1; S = std::move(R); return true; }

namespace detail {
// which step every face came from: a face is new if its surface was in none of the faces before
inline void tell(const Solid& before, const std::vector<int>& was, const Solid& after, int step, std::vector<int>& now) {
  const double e = 1e-9 * sizeOf(after); now.assign(after.f.size(), step); for (size_t f = 0; f < after.f.size(); ++f) for (size_t g = 0; g < before.f.size(); ++g) if (sameSurf(after.f[f].s, before.f[g].s, e)) { now[f] = was[g]; break; } }
// edges of S that are convex lines between two flat faces, with a point on each and its length
struct Cand { P3 m, a, b; double len; int f0, f1; };
inline std::vector<Cand> convexLines(const Solid& S, int kind) { std::vector<Cand> r; const std::vector<EdgeInfo> in = filletEdges(S); for (size_t e = 0; e < in.size(); ++e) { if (in[e].kind != kind || in[e].f0 < 0 || in[e].f1 < 0) continue; if (S.f[(size_t)in[e].f0].s.kind != Surf::Plane || S.f[(size_t)in[e].f1].s.kind != Surf::Plane) continue; if (S.e[e].c.kind != Curve::Line) continue; r.push_back({in[e].m, in[e].a, in[e].b, in[e].length, in[e].f0, in[e].f1}); } return r; }
}  // namespace detail

namespace detail {
// the block it begins with: a plate, a box with a pocket, a bracket (an L seen from the side)
inline Solid base(Rand& g, Part& P) {
  const int type = g.i(0, 2); const double L = g.u(60, 160), W = g.u(40, 110), T = type == 0 ? g.u(8, 20) : g.u(20, 45); Solid S;
  if (type == 0) { P.base = "plate"; S = makeBox(P3{0, 0, 0}, P3{L, W, T}); P.deck = T; P.dlo = {0, 0, T}; P.dhi = {L, W, T}; }
  else if (type == 1) { P.base = "box"; const double wall = g.u(4, 8), floor = g.u(4, 0.5 * T); S = fastBoolean(makeBox(P3{0, 0, 0}, P3{L, W, T}), makeBox(P3{wall, wall, floor}, P3{L - wall, W - wall, T + 1}), Op::Difference); P.deck = floor; P.dlo = {wall, wall, floor}; P.dhi = {L - wall, W - wall, floor}; }
  else { P.base = "bracket"; const double t = g.u(6, 14); Frame f; f.x = {1, 0, 0}; f.y = {0, 0, 1}; f.z = {0, -1, 0}; f.o = {0, W, 0}; S = makePrism(f, {{0, 0}, {L, 0}, {L, t}, {t, t}, {t, T}, {0, T}}, {}, 0, W); P.deck = t; P.dlo = {t, 0, t}; P.dhi = {L, W, t}; }
  P.lo = boxOf(S).lo; P.hi = boxOf(S).hi; return S; }
}  // namespace detail

inline Part makePart(unsigned seed, const PartOptions& opt = {}) {
  Rand g(seed); Part P; P.seed = seed; Solid S = detail::base(g, P); std::vector<int> made(S.f.size(), -1);
  const double L = P.dhi.x - P.dlo.x, W = P.dhi.y - P.dlo.y, x0 = P.dlo.x, y0 = P.dlo.y, deep = P.deck - P.lo.z, room = std::min(L, W), e9 = 1e-9 * (P.hi - P.lo).x;
  const int n = opt.features >= 0 ? opt.features : g.i(15, 70);
  // (a countersink whose mouth falls where something was taken off already has no cone: it is left out, as what the engine refuses)
  auto run = [&](Step& st) { const Solid before = S; st.done = (int)P.steps.size() != opt.without && apply(S, st, P); if (st.done) { std::vector<int> now; detail::tell(before, made, S, (int)P.steps.size(), now); bool cone = false; for (size_t f = 0; f < now.size(); ++f) cone = cone || (now[f] == (int)P.steps.size() && S.f[f].s.kind == Surf::Cone); if (st.kind == "sink" && !cone) { S = before; st.done = false; } else made = now; } P.steps.push_back(st); };
  auto onBox = [&](const P3& p) { return std::fabs(p.x - P.lo.x) < e9 || std::fabs(p.x - P.hi.x) < e9 || std::fabs(p.y - P.lo.y) < e9 || std::fabs(p.y - P.hi.y) < e9; };
  // 1. what goes into the deck and what stands on it, in the order of the seed
  std::vector<int> standing; const int nh = opt.holes ? (int)(0.45 * n) : 0, ns = opt.standing ? (int)(0.15 * n) + 1 : 0, nl = opt.holes ? (int)(0.1 * n) : 0; std::vector<int> order; for (int k = 0; k < nh; ++k) order.push_back(0); for (int k = 0; k < ns; ++k) order.push_back(1); for (int k = 0; k < nl; ++k) order.push_back(2);
  for (size_t k = order.size(); k > 1; --k) std::swap(order[k - 1], order[(size_t)g.i(0, (int)k - 1)]);
  for (int what : order) { Step st;
    if (what == 0) { const int kk = g.i(0, 3); st.kind = kk == 0 ? "hole" : kk == 1 ? "blind" : kk == 2 ? "sink" : "split"; st.r = g.u(1, std::max(1.5, 0.06 * room)); st.r2 = st.r * g.u(1.4, 2.0); st.h = g.u(0.2, 0.8) * deep; const double m = st.r2 + 2; st.at = {x0 + g.u(m, L - m), y0 + g.u(m, W - m), P.deck}; }
    else if (what == 1) { st.kind = g.p(0.6) ? "boss" : "rib"; st.r = g.u(2, std::max(3.0, 0.08 * room)); st.h = g.u(4, 15); st.w = g.u(2, 5); st.len = std::min(g.u(10, 0.5 * L), 0.8 * room); const double a = g.u(0, PI); st.dir = {std::cos(a), std::sin(a), 0}; const double m = st.r + 3;
      if (st.kind == "boss") st.at = {x0 + g.u(m, L - m), y0 + g.u(m, W - m), P.deck}; else st.at = {x0 + 3 + st.len * std::max(0.0, -st.dir.x) + g.u(0, std::max(0.0, L - 6 - st.len * std::fabs(st.dir.x))), y0 + 3 + st.len * std::max(0.0, -st.dir.y) + g.u(0, std::max(0.0, W - 6 - st.len * std::fabs(st.dir.y))), P.deck}; }
    else { st.kind = "slot"; st.w = g.u(3, 10); st.len = std::min(g.u(8, 0.4 * L), 0.7 * room); st.h = g.u(1, 0.5 * deep); const double a = g.u(0, PI); st.dir = {std::cos(a), std::sin(a), 0}; st.at = {x0 + st.w + 2 + st.len * std::max(0.0, -st.dir.x) + g.u(0, std::max(0.0, L - 2 * st.w - 4 - st.len * std::fabs(st.dir.x))), y0 + st.w + 2 + st.len * std::max(0.0, -st.dir.y) + g.u(0, std::max(0.0, W - 2 * st.w - 4 - st.len * std::fabs(st.dir.y))), P.deck}; }
    run(st); if (st.done && what == 1) standing.push_back((int)P.steps.size() - 1); }
  if (opt.fillets) {
    const double big = g.u(2, std::max(2.5, 0.2 * std::min(room, P.hi.z - P.lo.z)));
    // 2. a corner where three roundings of one radius meet, before the upright edges are rounded
    for (int c = g.i(0, 4); c > 0; --c) { Step st; st.kind = "corner"; const auto l = detail::convexLines(S, 1); if (l.empty()) break; const auto& e0 = l[(size_t)g.i(0, (int)l.size() - 1)]; const P3 v = g.p(0.5) ? e0.a : e0.b; for (const auto& e : l) if (dist(e.a, v) < e9 || dist(e.b, v) < e9) st.picks.push_back(e.m); if (st.picks.size() != 3) continue; st.radii.assign(3, g.u(0.5, 0.6 * big)); run(st); }
    // 3. the upright edges of the block (the outside, and the inside of a pocket), one large radius; then the top round about with a smaller one
    if (g.p(0.75)) { Step st; st.kind = "upright"; for (const auto& e : detail::convexLines(S, 1)) if (std::fabs(e.a.z - e.b.z) > 0.5 * e.len && onBox(e.m)) st.picks.push_back(e.m); if (!st.picks.empty()) { st.radii.assign(st.picks.size(), big); run(st); } }
    if (P.base == "box" && g.p(0.8)) { Step st; st.kind = "pocket"; for (const auto& e : detail::convexLines(S, -1)) if (std::fabs(e.a.z - e.b.z) > 0.5 * e.len && !onBox(e.m)) st.picks.push_back(e.m); if (!st.picks.empty()) { st.radii.assign(st.picks.size(), g.u(0.6, 0.9) * big); run(st); } }
    if (g.p(0.6)) { Step st; st.kind = "rim"; for (const auto& e : detail::convexLines(S, 1)) if (std::fabs(e.a.z - P.hi.z) < e9 && std::fabs(e.b.z - P.hi.z) < e9 && onBox(e.m)) { st.picks.push_back(e.m); break; } if (!st.picks.empty()) { st.radii = {g.p(0.4) ? big : g.u(0.3, 0.8) * big}; run(st); } }   // (as large as the upright ones: a ball in each corner)
    if (P.base == "box" && g.p(0.7)) { Step st; st.kind = "floor"; const std::vector<EdgeInfo> in = filletEdges(S); for (size_t e = 0; e < in.size(); ++e) if (in[e].kind == -1 && std::fabs(in[e].m.z - P.deck) < e9 * 1e3 && !onBox(in[e].m) && in[e].m.x < P.dlo.x + 1e-6 * L + 0.5 * big) { st.picks.push_back(in[e].m); break; } if (!st.picks.empty()) { st.radii = {g.u(0.3, 0.8) * big}; run(st); } }
    // 4. the upright edges of a rib, then the foot of what stands: it goes round them
    for (int k : standing) { const Step s0 = P.steps[(size_t)k]; const double rr = s0.kind == "rib" ? 0.45 * s0.w : g.u(0.6, 0.5 * s0.r + 0.6);
      if (s0.kind == "rib" && g.p(0.6)) { Step st; st.kind = "ribup"; for (const auto& e : detail::convexLines(S, 1)) if (std::fabs(e.a.z - e.b.z) > 0.5 * e.len && std::min(e.a.z, e.b.z) > P.deck - 1e-6 * L && std::min(e.a.z, e.b.z) < P.deck + 1e-6 * L + 0.01 && dist(P3{e.m.x, e.m.y, 0}, P3{s0.at.x, s0.at.y, 0}) < s0.len + s0.w) st.picks.push_back(e.m); if (!st.picks.empty()) { st.radii.assign(st.picks.size(), rr); run(st); } }
      if (g.p(0.7)) { Step st; st.kind = "foot"; const std::vector<EdgeInfo> in = filletEdges(S); for (size_t e = 0; e < in.size(); ++e) if (in[e].kind == -1 && std::fabs(in[e].m.z - P.deck) < 1e-6 * L && dist(P3{in[e].m.x, in[e].m.y, 0}, P3{s0.at.x, s0.at.y, 0}) < (s0.kind == "rib" ? s0.len + s0.w : s0.r + 1e-3)) { st.picks.push_back(in[e].m); break; } if (!st.picks.empty()) { st.radii = {g.u(0.4, 0.9) * rr}; run(st); } } }
    // 5. the top of what stands rounded (a ring round a post, the top edges of a rib); then all the convex edges of one face, one radius (a net of roundings with its corners)
    for (int k : standing) { const Step s0 = P.steps[(size_t)k]; if (!g.p(0.5)) continue; Step st; st.kind = "cap"; const double top = P.deck + s0.h; const std::vector<EdgeInfo> in = filletEdges(S);
      for (size_t e = 0; e < in.size(); ++e) if (in[e].kind == 1 && std::fabs(in[e].a.z - top) < 1e-6 * L && std::fabs(in[e].b.z - top) < 1e-6 * L && dist(P3{in[e].m.x, in[e].m.y, 0}, P3{s0.at.x, s0.at.y, 0}) < (s0.kind == "rib" ? s0.len + s0.w : s0.r + 1e-3)) st.picks.push_back(in[e].m);
      if (st.picks.empty()) continue; st.radii.assign(st.picks.size(), g.u(0.2, 0.45) * (s0.kind == "rib" ? s0.w : s0.r)); run(st); }
    for (int c = g.i(0, 2); c > 0; --c) { Step st; st.kind = "net"; const std::vector<EdgeInfo> in = filletEdges(S); std::vector<int> fs; for (size_t f = 0; f < S.f.size(); ++f) if (S.f[f].s.kind == Surf::Plane) fs.push_back((int)f); if (fs.empty()) break; const int f = fs[(size_t)g.i(0, (int)fs.size() - 1)];
      for (size_t e = 0; e < in.size() && st.picks.size() < 10; ++e) if (in[e].kind == 1 && (in[e].f0 == f || in[e].f1 == f)) st.picks.push_back(in[e].m); if (st.picks.empty()) continue; st.radii.assign(st.picks.size(), g.u(0.4, 0.4 * big)); run(st); }
    // 6. single edges here and there
    for (int c = g.i(0, 3); c > 0; --c) { Step st; st.kind = "round"; const auto l = detail::convexLines(S, 1); if (l.empty()) break; st.picks = {l[(size_t)g.i(0, (int)l.size() - 1)].m}; st.radii = {g.u(0.5, 0.5 * big)}; run(st); } }
  if (opt.chamfers) for (int c = g.i(0, 3); c > 0; --c) { Step st; st.kind = "chamfer"; const auto l = detail::convexLines(S, 1); if (l.empty()) break; st.picks = {l[(size_t)g.i(0, (int)l.size() - 1)].m}; st.radii = {g.u(0.5, 2.5)}; run(st); }
  P.s = S; P.made = made; for (size_t f = 0; f < made.size(); ++f) if (made[f] >= 0) P.steps[(size_t)made[f]].faces.push_back((int)f); return P; }

inline Solid replay(const Part& P, const std::set<int>& skip, bool* same = nullptr) {
  Rand g(P.seed); Part Q; Solid S = detail::base(g, Q);
  bool ok = true; for (size_t k = 0; k < P.steps.size(); ++k) { if (!P.steps[k].done || skip.count((int)k)) continue; Step st = P.steps[k]; if (!apply(S, st, P)) ok = false; }
  if (same) *same = ok; return S; }

inline bool aloneOf(const Part& P, int k) {
  const auto ef = ftidy::facesOf(P.s); for (const auto& e : ef) { if (e[0] < 0 || e[1] < 0) continue; const int a = P.made[(size_t)e[0]], b = P.made[(size_t)e[1]]; if ((a == k && b > k) || (b == k && a > k)) return false; } return true; }

}  // namespace fparts
