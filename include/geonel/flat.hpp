// fast/fb_flat.hpp — one open face, curved two ways, laid flat (Rhino: Smash, Squish, SquishBack).
//
//   smashFace(S, face, options) -> Flat     roughly: the lines of the surface of one direction are taken to be straight and
//                                           laid side by side, each as long as it is, at the distance and the angle the lines
//                                           across them give (FlatLine: Natural = the straighter one of the two, U, V)
//   squishFace(S, face, options) -> Flat    the stretch and the compression made as small as they go: on triangles of the face, each
//                                           triangle as near to a turned copy of itself as the others let it be (as-rigid-as-possible:
//                                           a conformal start, then quasi-Newton steps on that energy, each begun from the Laplacian of
//                                           the triangles). Flat::strain says by how much it stretches and compresses; Flat::settled
//                                           whether it came to the least (else it stopped at FlatOptions::rounds)
//   squishBack(flat, p)                     a point of the pattern (in space, on the plane of Flat::at) on the face again
//   squishBackWire(flat, path)              a curve of the pattern on the face again, as one cubic curve through points of it
//   squishPoint(flat, p), squishWire(flat, path)    the other way: a point or a curve of the face onto the pattern
//   flatSheet(flat)                         the pattern as a flat sheet (its border and holes as smooth curves broken at the corners of the face)
//
// How: the face is cut into triangles (fb_mesh.hpp, finer than for the eye: sag 1e-4 of its size by default; on what is not a plane, a
// cylinder or a cone, needle-thin pairs turned and sides longer than FlatOptions::side, or than 0.05 / sqrt|K| (K: the Gaussian curvature), cut, so
// that a straight border can bend and the pattern does not hang on how the face was cut) and the triangles are
// laid flat; a point goes between face and pattern by the triangle it is in, at the same weights of the three corners, and then onto
// the face along the normal of the surface (so there and back again is the same point to round-off, inside the triangles).
// A face that goes all the way round (a band of a cylinder) is cut along the seam of its surface (splitSeams; Rhino's SplitSeams);
// a face round a pole (a cap of a ball) is not cut for Squish. Trims and holes stay what they are.
//
// Refused (FastError): input (no such face, a closed surface, a face with a handle, a point not on the plane of the pattern); config (it goes round and
// splitSeams is off); check (the triangles cannot be made, do not hang together, are not one disc with holes once cut, the pattern folds
// over or runs into itself, or Smash meets a pole inside the face); miss (a point that is not on the face or the pattern); budget (too many triangles).
// Not done (docs/LIMITS.md): Rhino's Deformation (bias to stretch or to compress), PreserveBoundary, Material, Smash's
// RelativeTolerance; no bar against a fold (Squish refuses one). Compared with Rhino 8 on six faces only (docs/LIMITS.md).
#pragma once
#include "fb_cap.hpp"
#include "fb_mesh.hpp"
#include <complex>
#include <functional>
#include <numeric>
#include <map>
#include <unordered_map>
#include <unordered_set>

namespace fb {

enum class FlatLine { Natural, U, V };  // Smash: which lines of the surface are taken to be straight (U: those of one u, running along v)
struct FlatOptions {
  double sag = 0;           // the triangles are within this of the face; 0: 1e-4 of its size
  double turn = 0.1;        // radians between neighbouring points of the triangles at most
  int most = 128;           // steps of the grid of a free form in one direction at most
  bool splitSeams = true;   // a face that goes all the way round is cut along the seam of its surface
  FlatLine line = FlatLine::Natural;
  int lines = 0;            // Smash: how many strips (0: by the sag)
  int rounds = 400;         // Squish: rounds at most
  double settle = 1e-7;     // Squish: stop when what the next round foresees to take off (about twice what is left above the least) is less than this part of the energy
  double side = 0;          // sides of the triangles at most this long (but on a plane, a cylinder and a cone); 0: 0.03 of the size of the face
  double bend = 0;          // and at most this over the square root of the Gaussian curvature, but not below a third of side; 0: 0.05
  size_t budget = 300000;   // triangles at most
  Frame at;                 // where the pattern lies: in the plane x, y of this frame, its middle (of area) at the origin
};
// stretch and compression of the pattern against the face: s1 >= s2 are how much a triangle is drawn out in its two main directions
struct FlatStrain {
  double maxStretch = 0, maxCompress = 0;    // the largest s1 - 1 and 1 - s2 (0.05: 5 %), 0 where there is none
  double meanStretch = 0, meanCompress = 0;  // of max(s1 - 1, 0) and max(1 - s2, 0), by area
  double stretched = 0, compressed = 0;      // the part of the area whose triangles are larger, smaller than on the face (by more than 1e-9)
  double longest = 0, shortest = 0;          // edges: the largest flat / true - 1, and 1 - the smallest
  double area3 = 0, area2 = 0;               // the area of the triangles on the face and in the pattern
  double energy = 0;                         // mean of (s1 - 1)^2 + (s2 - 1)^2 by area: what Squish makes small
  // the same the way Rhino tells it (its "stretch" and "compression"): the flat cloth laid back over the face must be stretched by
  // drapeStretch = 1 / min s2 - 1 where the pattern is smaller, and drawn in by drapeCompress = 1 - 1 / max s1 where it is larger
  double drapeStretch = 0, drapeCompress = 0;
};
struct FlatMark { P3 at; double change = 0; };  // an edge that changes much: its middle on the pattern, flat / true - 1
struct Flat {
  Surf s; bool flip = false; Frame at; double size = 0, sag = 0; bool squished = false; int cuts = 0; FlatLine line = FlatLine::Natural;
  double reach = 0;                        // how far the triangles may stand off the face: 4 sag, or twice what the edges do if more (fb_mesh can make long edges on a free form's border)
  int rounds = 0; bool settled = true;     // Squish: the rounds it took; settled: it stopped near the least (by `settle`), not at FlatOptions::rounds
  std::vector<P3> p;                       // the corners on the face
  std::vector<UV> q, uv;                   // the corners in the pattern (x, y of `at`); their parameters on the surface
  std::vector<int> tri;                    // three corners a triangle, counter-clockwise in the pattern seen from +z of `at`
  std::vector<std::vector<int>> border;    // closed loops of corners, the outer one first
  std::vector<double> s1, s2;              // of every triangle
  FlatStrain strain; std::vector<FlatMark> marks;  // at most 10, the largest changes first
  struct Grid { double x0 = 0, y0 = 0, z0 = 0, h = 1; int nx = 1, ny = 1, nz = 1; std::vector<int> start, item; };
  Grid g2, g3;                             // the triangles by where they are in the pattern, in space
  P3 world(const UV& x) const { return at.at(x.u, x.v, 0); }
};

namespace fflat {

constexpr double kBend = 0.05;  // sides of the triangles at most this over the square root of the Gaussian curvature (refine)
constexpr double kSide = 0.03;  // sides of the triangles at most this part of the size of the face, but on a plane, a cylinder and a cone (refine)
struct Net { std::vector<P3> p; std::vector<UV> uv; std::vector<int> pole, t; };  // pole: 1 the u of the point says nothing (Su = 0 there), 2 the v
struct Topo { std::vector<std::vector<int>> loops; long long edges = 0; };

inline double sizeOfFace(const Solid& S, const Face& F) {
  Box b; for (const Ring& r : F.rings) { if (r.pole >= 0) b.add(S.v[(size_t)r.pole].p); for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; for (int i = 0; i <= 16; ++i) b.add(e.c.eval(e.t0 + (e.t1 - e.t0) * i / 16)); } }
  return b.size(); }

inline long long key(long long a, long long b, long long n) { return a * n + b; }

// points that are one (the pole of a ball comes as many) made one; triangles of no area left out, and points no triangle has
inline Net weld(const FaceMesh& m, double size) {
  const size_t n = m.p.size(); std::vector<int> o(n), up(n); std::iota(o.begin(), o.end(), 0); std::iota(up.begin(), up.end(), 0); const double eps = 1e-9 * size;
  std::function<int(int)> top = [&](int i) { while (up[(size_t)i] != i) i = up[(size_t)i] = up[(size_t)up[(size_t)i]]; return i; };
  std::sort(o.begin(), o.end(), [&](int a, int b) { return m.p[(size_t)a].x < m.p[(size_t)b].x; });
  for (size_t i = 0; i < n; ++i) for (size_t j = i + 1; j < n && m.p[(size_t)o[j]].x - m.p[(size_t)o[i]].x <= eps; ++j) if (dist(m.p[(size_t)o[i]], m.p[(size_t)o[j]]) <= eps) { const int a = top(o[i]), b = top(o[j]); if (a != b) up[(size_t)std::max(a, b)] = std::min(a, b); }
  Net N; std::vector<int> id(n, -1);
  for (size_t k = 0; k + 2 < m.tri.size(); k += 3) { int v[3]; for (int i = 0; i < 3; ++i) v[i] = top(m.tri[k + (size_t)i]); if (v[0] == v[1] || v[1] == v[2] || v[2] == v[0]) continue;
    for (int x : v) { if (id[(size_t)x] < 0) { id[(size_t)x] = (int)N.p.size(); N.p.push_back(m.p[(size_t)x]); } N.t.push_back(id[(size_t)x]); } }
  // a triangle of no area (three points on a line in space, though not in (u, v): beside an apex, along a straight line of a cone):
  // the triangle across its longest side is cut in two at the middle point, then it is taken away (no gap is left)
  auto flat = [&](size_t t) { const P3 &a = N.p[(size_t)N.t[t]], &b = N.p[(size_t)N.t[t + 1]], &c = N.p[(size_t)N.t[t + 2]]; const double L = std::max({dist(a, b), dist(b, c), dist(c, a)}); return !(norm(cross(b - a, c - a)) > 1e-12 * L * L); };
  for (int pass = 0; pass < 256; ++pass) { const long long nn = (long long)N.p.size(); std::unordered_map<long long, size_t> half; for (size_t t = 0; t < N.t.size(); t += 3) for (int j = 0; j < 3; ++j) half[key(N.t[t + (size_t)j], N.t[t + (size_t)((j + 1) % 3)], nn)] = t;
    std::vector<char> gone(N.t.size() / 3, 0); std::vector<int> more; bool any = false;
    for (size_t t = 0; t < N.t.size(); t += 3) { if (gone[t / 3] || !flat(t)) continue; int j = 0; double L = -1; for (int k = 0; k < 3; ++k) { const double l = dist(N.p[(size_t)N.t[t + (size_t)k]], N.p[(size_t)N.t[t + (size_t)((k + 1) % 3)]]); if (l > L) { L = l; j = k; } }
      const int x = N.t[t + (size_t)j], y = N.t[t + (size_t)((j + 1) % 3)], mid = N.t[t + (size_t)((j + 2) % 3)]; any = true; const auto it = half.find(key(y, x, nn));
      if (it == half.end()) { gone[t / 3] = 1; continue; }  // (on the border: its two short sides become the border)
      if (gone[it->second / 3]) continue;                    // (the one across was cut in this round already: in the next)
      gone[t / 3] = 1; const size_t u = it->second; gone[u / 3] = 1; int w = -1; for (int k = 0; k < 3; ++k) { const int c = N.t[u + (size_t)k]; if (c != x && c != y) w = c; }
      if (w == mid) continue; more.insert(more.end(), {y, mid, w, mid, x, w}); }
    if (!any) break; std::vector<int> t2; for (size_t t = 0; t < N.t.size(); t += 3) if (!gone[t / 3]) t2.insert(t2.end(), {N.t[t], N.t[t + 1], N.t[t + 2]}); t2.insert(t2.end(), more.begin(), more.end()); N.t = t2; }
  { std::vector<int> t2; for (size_t t = 0; t < N.t.size(); t += 3) if (!flat(t)) t2.insert(t2.end(), {N.t[t], N.t[t + 1], N.t[t + 2]}); N.t = t2; }
  // points that no triangle has any more
  { std::vector<int> nid(N.p.size(), -1); std::vector<P3> p; for (int& x : N.t) { if (nid[(size_t)x] < 0) { nid[(size_t)x] = (int)p.size(); p.push_back(N.p[(size_t)x]); } x = nid[(size_t)x]; } N.p = p; }
  return N; }


// edges, the border, and that the triangles are one oriented piece
inline Topo topoOf(const Net& N) {
  const long long n = (long long)N.p.size(); const size_t nt = N.t.size() / 3; std::unordered_map<long long, int> half; half.reserve(N.t.size() * 2);
  for (size_t t = 0; t < nt; ++t) for (int i = 0; i < 3; ++i) { const int a = N.t[3 * t + (size_t)i], b = N.t[3 * t + (size_t)((i + 1) % 3)]; if (!half.insert({key(a, b, n), (int)t}).second) throw FastError("check", "two triangles run the same way along one edge: the triangles of the face are not one sheet"); }
  std::vector<int> up(nt); std::iota(up.begin(), up.end(), 0); auto top = [&](int i) { while (up[(size_t)i] != i) i = up[(size_t)i] = up[(size_t)up[(size_t)i]]; return i; };
  Topo T; std::vector<int> next((size_t)n, -1); long long inner = 0, outer = 0;
  for (size_t t = 0; t < nt; ++t) for (int i = 0; i < 3; ++i) { const int a = N.t[3 * t + (size_t)i], b = N.t[3 * t + (size_t)((i + 1) % 3)]; const auto it = half.find(key(b, a, n));
    if (it != half.end()) { ++inner; const int x = top((int)t), y = top(it->second); if (x != y) up[(size_t)std::max(x, y)] = std::min(x, y); continue; }
    ++outer; if (next[(size_t)a] >= 0) throw FastError("check", "the border of the triangles touches itself at a corner"); next[(size_t)a] = b; }
  int parts = 0; for (size_t t = 0; t < nt; ++t) if (top((int)t) == (int)t) ++parts;
  if (parts != 1) throw FastError("check", "the triangles of the face fall apart into " + std::to_string(parts) + " pieces");
  T.edges = inner / 2 + outer; std::vector<char> seen((size_t)n, 0);
  for (long long a = 0; a < n; ++a) { if (next[(size_t)a] < 0 || seen[(size_t)a]) continue; std::vector<int> l; int x = (int)a; while (!seen[(size_t)x]) { seen[(size_t)x] = 1; l.push_back(x); x = next[(size_t)x]; if (x < 0) throw FastError("check", "the border of the triangles is not closed"); } T.loops.push_back(l); }
  return T; }

inline void disc(const Net& N, const Topo& T, bool given) {  // given: the face as it came (a handle is its own), else as cut here
  const long long chi = (long long)N.p.size() - T.edges + (long long)(N.t.size() / 3), b = (long long)T.loops.size();
  if (b == 0) throw FastError("input", "the face is closed: it has no border to be laid out from");
  if (chi != 2 - b) throw FastError(given ? "input" : "check", given ? "the face is not one disc with holes (it has a handle): it would have to be cut more than at its seams" : "cut at its seams, the face is still not one disc with holes"); }

inline double period(const Surf& s, int d) { return d ? s.periodV() : s.periodU(); }
inline double seamAt(const Surf& s, int d) { return s.kind == Surf::BSpline ? (d ? s.kv.lo() : s.ku.lo()) : 0; }
inline bool periodic(const Surf& s, int d) { return d ? s.periodicV() : s.periodicU(); }
inline double& co(UV& x, int d) { return d ? x.v : x.u; }
inline double co(const UV& x, int d) { return d ? x.v : x.u; }

// the surface at (u, v) beyond its range where it is closed (a free form: brought back into it)
inline P3 evalAt(const Surf& s, double u, double v, P3* d) {
  if (s.kind == Surf::BSpline) { if (s.closedU) u = s.ku.lo() + std::fmod(std::fmod(u - s.ku.lo(), s.periodU()) + s.periodU(), s.periodU()); if (s.closedV) v = s.kv.lo() + std::fmod(std::fmod(v - s.kv.lo(), s.periodV()) + s.periodV(), s.periodV());
    u = std::min(std::max(u, s.ku.lo()), s.ku.hi()); v = std::min(std::max(v, s.kv.lo()), s.kv.hi()); }
  return s.eval(u, v, d); }

inline void params(Net& N, const Surf& s, double size) {
  N.uv.resize(N.p.size()); N.pole.assign(N.p.size(), 0);
  for (size_t i = 0; i < N.p.size(); ++i) { N.uv[i] = s.nearest(N.p[i]); P3 d[5]; s.eval(N.uv[i].u, N.uv[i].v, d); if (norm(d[0]) <= 1e-9 * size) N.pole[i] |= 1; if (norm(d[1]) <= 1e-9 * size) N.pole[i] |= 2; } }

// how many times a loop goes round in the direction d
inline long long turns(const Net& N, const std::vector<int>& l, int d, double P) {
  std::vector<double> c; for (int v : l) if (!(N.pole[(size_t)v] & (1 << d))) c.push_back(co(N.uv[(size_t)v], d)); if (c.size() < 2) return 0;
  double sum = 0; for (size_t i = 0; i < c.size(); ++i) { double x = c[(i + 1) % c.size()] - c[i]; x -= P * std::round(x / P); sum += x; } return std::llround(sum / P); }

// cut along the seams where the face goes round: in d where at least `least` loops of the border go round
inline int cut(Net& N, const Surf& s, const Topo& T, bool split, int least) {
  bool need[2] = {false, false};
  for (int d = 0; d < 2; ++d) { if (!periodic(s, d)) continue; int k = 0; for (const auto& l : T.loops) if (turns(N, l, d, period(s, d)) != 0) ++k; need[d] = k >= least; }
  if (!need[0] && !need[1]) return 0;
  if (!split) throw FastError("config", "the face goes all the way round: it can be laid flat only cut along its seam (splitSeams)");
  std::unordered_map<long long, int> made; Net M; const long long n = (long long)N.p.size();
  for (size_t t = 0; t < N.t.size() / 3; ++t) { long long idx[3][2] = {{0, 0}, {0, 0}, {0, 0}};
    for (int d = 0; d < 2; ++d) { if (!need[d]) continue; const double P = period(s, d), c0 = seamAt(s, d); double a[3]; int base = -1, cnt = 0; double m = 0;
      for (int i = 0; i < 3; ++i) { const int v = N.t[3 * t + (size_t)i]; a[i] = co(N.uv[(size_t)v], d); if (!(N.pole[(size_t)v] & (1 << d)) && base < 0) base = i; }
      if (base < 0) continue;
      for (int i = 0; i < 3; ++i) { const int v = N.t[3 * t + (size_t)i]; if (N.pole[(size_t)v] & (1 << d)) continue; a[i] += P * std::round((a[base] - a[i]) / P); m += a[i]; ++cnt; }
      m /= cnt; const double sh = P * std::floor((m - c0) / P);
      for (int i = 0; i < 3; ++i) { const int v = N.t[3 * t + (size_t)i]; if (N.pole[(size_t)v] & (1 << d)) continue; const double own = co(N.uv[(size_t)v], d) - P * std::floor((co(N.uv[(size_t)v], d) - c0) / P); idx[i][d] = std::llround((a[i] - sh - own) / P); } }
    for (int i = 0; i < 3; ++i) { const int v = N.t[3 * t + (size_t)i]; const long long k = ((idx[i][0] + 4) * 9 + (idx[i][1] + 4)) * n + v; auto it = made.find(k);
      if (it == made.end()) { it = made.insert({k, (int)M.p.size()}).first; M.p.push_back(N.p[(size_t)v]); M.uv.push_back(N.uv[(size_t)v]); M.pole.push_back(N.pole[(size_t)v]); }
      M.t.push_back(it->second); } }
  // a border that comes back over the seam: cut all along it, the seam cuts a piece off. Pieces are joined again along one run of the
  // seam at a time (two discs joined along one run are one disc), until there is one (disc() then looks at what came out)
  { const size_t nt = M.t.size() / 3; const long long m = (long long)M.p.size(); std::vector<int> up(nt); std::iota(up.begin(), up.end(), 0);
    std::function<int(int)> top = [&](int i) { while (up[(size_t)i] != i) i = up[(size_t)i] = up[(size_t)up[(size_t)i]]; return i; };
    std::unordered_map<long long, int> hm; for (size_t t = 0; t < nt; ++t) for (int i = 0; i < 3; ++i) hm[key(M.t[3 * t + (size_t)i], M.t[3 * t + (size_t)((i + 1) % 3)], m)] = (int)t;
    for (size_t t = 0; t < nt; ++t) for (int i = 0; i < 3; ++i) { const auto it = hm.find(key(M.t[3 * t + (size_t)((i + 1) % 3)], M.t[3 * t + (size_t)i], m)); if (it != hm.end()) { const int x = top((int)t), y = top(it->second); if (x != y) up[(size_t)std::max(x, y)] = std::min(x, y); } }
    int parts = 0; for (size_t t = 0; t < nt; ++t) if (top((int)t) == (int)t) ++parts;
    if (parts > 1) {
      struct Cut { int a, b, ma, mb, na, nb; };  // the edge a b of N, its copies in the two triangles beside it
      std::map<std::pair<int, int>, std::vector<Cut>> by; std::unordered_map<long long, int> hn; for (size_t t = 0; t < nt; ++t) for (int i = 0; i < 3; ++i) hn[key(N.t[3 * t + (size_t)i], N.t[3 * t + (size_t)((i + 1) % 3)], n)] = (int)t;
      for (size_t t = 0; t < nt; ++t) for (int i = 0; i < 3; ++i) { const int a = N.t[3 * t + (size_t)i], b = N.t[3 * t + (size_t)((i + 1) % 3)]; if (a > b) continue; const auto it = hn.find(key(b, a, n)); if (it == hn.end()) continue;
        const size_t u = (size_t)it->second; int ua = -1, ub = -1; for (int k = 0; k < 3; ++k) { if (N.t[3 * u + (size_t)k] == a) ua = M.t[3 * u + (size_t)k]; if (N.t[3 * u + (size_t)k] == b) ub = M.t[3 * u + (size_t)k]; }
        const int ma = M.t[3 * t + (size_t)i], mb = M.t[3 * t + (size_t)((i + 1) % 3)]; if (ma == ua && mb == ub) continue;
        const int x = top((int)t), y = top((int)u); if (x == y) continue; by[{std::min(x, y), std::max(x, y)}].push_back({a, b, ma, mb, ua, ub}); }
      std::vector<int> vu((size_t)m); std::iota(vu.begin(), vu.end(), 0); auto vtop = [&](int i) { while (vu[(size_t)i] != i) i = vu[(size_t)i] = vu[(size_t)vu[(size_t)i]]; return i; };
      auto glue = [&](int x, int y) { x = vtop(x); y = vtop(y); if (x != y) vu[(size_t)std::max(x, y)] = std::min(x, y); };
      std::vector<int> pu(nt); std::iota(pu.begin(), pu.end(), 0); auto ptop = [&](int i) { while (pu[(size_t)i] != i) i = pu[(size_t)i] = pu[(size_t)pu[(size_t)i]]; return i; };
      for (auto& g : by) { const int x = ptop(g.first.first), y = ptop(g.first.second); if (x == y) continue; pu[(size_t)std::max(x, y)] = std::min(x, y);
        // one run: the edges that hang together through their corners, from the first
        const std::vector<Cut>& l = g.second; std::vector<char> in(l.size(), 0); std::unordered_set<int> ends{l[0].a, l[0].b}; in[0] = 1; for (bool more = true; more;) { more = false; for (size_t k = 0; k < l.size(); ++k) if (!in[k] && (ends.count(l[k].a) || ends.count(l[k].b))) { in[k] = 1; ends.insert(l[k].a); ends.insert(l[k].b); more = true; } }
        for (size_t k = 0; k < l.size(); ++k) if (in[k]) { glue(l[k].ma, l[k].na); glue(l[k].mb, l[k].nb); } }
      std::vector<int> nid((size_t)m, -1); Net R; for (int& x : M.t) { const int r = vtop(x); if (nid[(size_t)r] < 0) { nid[(size_t)r] = (int)R.p.size(); R.p.push_back(M.p[(size_t)r]); R.uv.push_back(M.uv[(size_t)r]); R.pole.push_back(M.pole[(size_t)r]); } R.t.push_back(nid[(size_t)r]); }
      M = std::move(R); } }
  N = std::move(M); return (need[0] ? 1 : 0) + (need[1] ? 1 : 0); }

// the parameters made to go on from point to point (no jump of a period between neighbours); a point at a pole takes the middle of its neighbours
inline void unwrap(Net& N, const Surf& s) {
  std::vector<std::vector<int>> nb(N.p.size()); for (size_t t = 0; t < N.t.size() / 3; ++t) for (int i = 0; i < 3; ++i) { const int a = N.t[3 * t + (size_t)i], b = N.t[3 * t + (size_t)((i + 1) % 3)]; nb[(size_t)a].push_back(b); nb[(size_t)b].push_back(a); }
  for (int d = 0; d < 2; ++d) { const int bit = 1 << d;
    if (periodic(s, d)) { const double P = period(s, d); std::vector<char> seen(N.p.size(), 0);
      for (size_t s0 = 0; s0 < N.p.size(); ++s0) { if (seen[s0] || (N.pole[s0] & bit)) continue; std::vector<int> st{(int)s0}; seen[s0] = 1;
        while (!st.empty()) { const int a = st.back(); st.pop_back(); for (int b : nb[(size_t)a]) { if (seen[(size_t)b] || (N.pole[(size_t)b] & bit)) continue; seen[(size_t)b] = 1; double& x = co(N.uv[(size_t)b], d); x += P * std::round((co(N.uv[(size_t)a], d) - x) / P); st.push_back(b); } } } }
    for (size_t i = 0; i < N.p.size(); ++i) if (N.pole[i] & bit) { double m = 0; int k = 0; for (int b : nb[i]) if (!(N.pole[(size_t)b] & bit)) { m += co(N.uv[(size_t)b], d); ++k; } if (k) co(N.uv[i], d) = m / k; } } }

// the parameters of the two ends of an edge: at a pole as the other end's, and round a closed direction the nearer way (an edge of a face
// that is not cut, a cap round a pole, may join two corners a whole turn apart in their parameters)
inline void ends(const Net& N, const Surf& s, int a, int b, UV& x, UV& y) {
  x = N.uv[(size_t)a]; y = N.uv[(size_t)b]; for (int d = 0; d < 2; ++d) { if (N.pole[(size_t)a] & (1 << d)) co(x, d) = co(y, d); if (N.pole[(size_t)b] & (1 << d)) co(y, d) = co(x, d);
    if (periodic(s, d)) { const double P = period(s, d); co(y, d) = co(x, d) + (co(y, d) - co(x, d)) - P * std::round((co(y, d) - co(x, d)) / P); } } }

// a side between two triangles is turned to join the other two corners where the two angles across it make more than a half turn
// (Delaunay, by the angles in space), so that no needle-thin triangle is left where a better pair is at hand; not where the two would fold
inline void flips(Net& N, const Surf& s) {
  // a side along a seam is not turned: the face is cut there (cut), along sides of triangles, and a turned one would make that line zigzag
  auto onSeam = [&](int v, int d) { if (N.pole[(size_t)v] & (1 << d)) return true; const double P = period(s, d), x = co(N.uv[(size_t)v], d) - seamAt(s, d); return std::fabs(x - P * std::round(x / P)) <= 1e-9 * P; };
  auto seamSide = [&](int a, int b) { for (int d = 0; d < 2; ++d) if (periodic(s, d) && onSeam(a, d) && onSeam(b, d)) return true; return false; };
  const long long n = (long long)N.p.size(); std::unordered_map<long long, int> half; half.reserve(N.t.size() * 2);
  for (size_t t = 0; t < N.t.size() / 3; ++t) for (int i = 0; i < 3; ++i) half[key(N.t[3 * t + (size_t)i], N.t[3 * t + (size_t)((i + 1) % 3)], n)] = (int)t;
  auto angle = [&](int o, int x, int y) { const P3 a = N.p[(size_t)x] - N.p[(size_t)o], b = N.p[(size_t)y] - N.p[(size_t)o]; return std::atan2(norm(cross(a, b)), dot(a, b)); };
  for (int pass = 0; pass < 100; ++pass) { size_t done = 0;
    for (size_t t = 0; t < N.t.size() / 3; ++t) for (int i = 0; i < 3; ++i) { const int a = N.t[3 * t + (size_t)i], b = N.t[3 * t + (size_t)((i + 1) % 3)], c = N.t[3 * t + (size_t)((i + 2) % 3)];
      const auto it = half.find(key(b, a, n)); if (it == half.end()) continue; const size_t u = (size_t)it->second; int d = -1; for (int k = 0; k < 3; ++k) { const int x = N.t[3 * u + (size_t)k]; if (x != a && x != b) d = x; }
      if (d < 0 || d == c || half.count(key(c, d, n)) || half.count(key(d, c, n)) || seamSide(a, b)) continue;
      if (!(angle(c, a, b) + angle(d, b, a) > PI + 1e-9)) continue;
      const P3 &A = N.p[(size_t)a], &B = N.p[(size_t)b], &C = N.p[(size_t)c], &D = N.p[(size_t)d]; const P3 nn = cross(B - A, C - A) + cross(A - B, D - B), m1 = cross(D - A, C - A), m2 = cross(B - D, C - D);
      if (!(dot(m1, nn) > 0 && dot(m2, nn) > 0 && dot(m1, nn) > 1e-3 * norm(m1) * norm(nn) && dot(m2, nn) > 1e-3 * norm(m2) * norm(nn))) continue;
      for (const size_t x : {t, u}) for (int k = 0; k < 3; ++k) half.erase(key(N.t[3 * x + (size_t)k], N.t[3 * x + (size_t)((k + 1) % 3)], n));
      N.t[3 * t] = a; N.t[3 * t + 1] = d; N.t[3 * t + 2] = c; N.t[3 * u] = d; N.t[3 * u + 1] = b; N.t[3 * u + 2] = c;
      for (const size_t x : {t, u}) for (int k = 0; k < 3; ++k) half[key(N.t[3 * x + (size_t)k], N.t[3 * x + (size_t)((k + 1) % 3)], n)] = (int)x;
      ++done; break; }
    if (!done) return; } }

// sides of triangles longer than h cut at the middle (inside: the middle of the chord brought onto the surface, from the middle of the parameters; on the border: the middle of the parameters), round after round, every triangle in 2, 3 or 4
// as many of its sides are cut (so that neighbours keep their corners in common). The triangles of fb_mesh are made only to lie near the
// face: where it is straight one way (a ruled surface, the straight border of a free form) they can be as long as the face, and the
// pattern cannot bend there (a border stays straight) however small the sag
// |K|, the Gaussian curvature, at (u, v) (0 where the surface has no normal)
inline double gaussAt(const Surf& s, double u, double v) { P3 d[5]; evalAt(s, u, v, d); const P3 nn = cross(d[0], d[1]); const double w = norm(nn); if (!(w > 0)) return 0; const P3 n = nn * (1 / w);
  const double E = dot(d[0], d[0]), F = dot(d[0], d[1]), G = dot(d[1], d[1]), L = dot(d[2], n), M = dot(d[3], n), Nn = dot(d[4], n), den = E * G - F * F; return den > 0 ? std::fabs((L * Nn - M * M) / den) : 0; }
inline double gaussAt(const Surf& s, const UV& x) { return gaussAt(s, x.u, x.v); }
inline void refine(Net& N, const Surf& s, double h, double bend, double size, size_t budget) {
  for (int round = 0; round < 40; ++round) { const long long n0 = (long long)N.p.size(); std::unordered_map<long long, int> mid, uses;
    for (size_t t = 0; t < N.t.size(); t += 3) for (int k = 0; k < 3; ++k) { const int a = N.t[t + (size_t)k], b = N.t[t + (size_t)((k + 1) % 3)]; ++uses[key(std::min(a, b), std::max(a, b), n0)]; }
    for (size_t t = 0; t < N.t.size(); t += 3) for (int k = 0; k < 3; ++k) { const int a = N.t[t + (size_t)k], b = N.t[t + (size_t)((k + 1) % 3)]; const long long kk = key(std::min(a, b), std::max(a, b), n0);
      if (mid.count(kk)) continue; const double l = dist(N.p[(size_t)a], N.p[(size_t)b]); UV x, y; ends(N, s, std::min(a, b), std::max(a, b), x, y); const UV h0{0.5 * (x.u + y.u), 0.5 * (x.v + y.v)};
      if (!(l > h) && !(l > h / 3 && l * l * gaussAt(s, h0) > bend * bend)) continue;  // (by the curvature not below a third of h: a face far more curved than it is large would take too many)
      const UV m = uses[kk] < 2 ? h0 : s.nearest((N.p[(size_t)a] + N.p[(size_t)b]) * 0.5, &h0);  /* (on the border: the middle of the parameters, on a border of the surface itself exactly on it) */ P3 d[5]; const P3 q = evalAt(s, m.u, m.v, d); int pole = 0; if (norm(d[0]) <= 1e-9 * size) pole |= 1; if (norm(d[1]) <= 1e-9 * size) pole |= 2;
      mid[kk] = (int)N.p.size(); N.p.push_back(q); N.uv.push_back(m); N.pole.push_back(pole); }
    if (mid.empty()) return; std::vector<int> t2; t2.reserve(N.t.size() * 2);
    for (size_t t = 0; t < N.t.size(); t += 3) { int v[3], m[3], cnt = 0; for (int k = 0; k < 3; ++k) v[k] = N.t[t + (size_t)k];
      for (int k = 0; k < 3; ++k) { const auto it = mid.find(key(std::min(v[k], v[(k + 1) % 3]), std::max(v[k], v[(k + 1) % 3]), n0)); m[k] = it == mid.end() ? -1 : it->second; cnt += m[k] >= 0; }
      if (cnt == 0) { t2.insert(t2.end(), {v[0], v[1], v[2]}); continue; }
      if (cnt == 3) { t2.insert(t2.end(), {v[0], m[0], m[2], m[0], v[1], m[1], m[2], m[1], v[2], m[0], m[1], m[2]}); continue; }
      int k = 0; if (cnt == 1) { while (m[k] < 0) ++k; t2.insert(t2.end(), {v[k], m[k], v[(k + 2) % 3], m[k], v[(k + 1) % 3], v[(k + 2) % 3]}); continue; }
      while (m[k] >= 0) ++k;  // two cut: k is the side not cut; the corner between the two cut sides is v[(k + 2) % 3]
      const int a = v[k], b = v[(k + 1) % 3], c = v[(k + 2) % 3], mb = m[(k + 1) % 3], mc = m[(k + 2) % 3];  // mb on b c, mc on c a
      t2.insert(t2.end(), {mc, mb, c}); if (dist(N.p[(size_t)a], N.p[(size_t)mb]) <= dist(N.p[(size_t)b], N.p[(size_t)mc])) t2.insert(t2.end(), {a, b, mb, a, mb, mc}); else t2.insert(t2.end(), {a, b, mc, b, mb, mc}); }
    N.t = std::move(t2); if (N.t.size() / 3 > budget) throw FastError("budget", "too many triangles: " + std::to_string(N.t.size() / 3)); } }

// how long an edge is along the face, not its chord (else a band of a cylinder is laid out as long as its chords: a stretch of sag / (3 r))
inline double along(const Net& N, const Surf& s, int a, int b) {
  const double c = dist(N.p[(size_t)a], N.p[(size_t)b]); if (s.kind == Surf::Plane || !(c > 0)) return c;
  UV x, y; ends(N, s, a, b, x, y);
  // on a ball it is the arc of the great circle over the chord, exactly (a sliver at a pole needs its sides to the last digit: there an
  // error of 1e-9 in a long side turns the triangle by 1e-3)
  if (s.kind == Surf::Sphere) return 2 * s.r * std::asin(std::min(1.0, c / (2 * s.r)));
  // a cylinder and a cone unroll: there the way along the face is known exactly (a straight line of the unrolled surface)
  if (s.kind == Surf::Cylinder) return std::hypot(s.r * (y.u - x.u), y.v - x.v);
  if (s.kind == Surf::Cone) { const double sa = std::sin(s.r2), ta = std::tan(s.r2), s1 = (s.r + x.v * ta) / sa, s2 = (s.r + y.v * ta) / sa, ph = (y.u - x.u) * sa; if (s1 >= 0 && s2 >= 0 && std::fabs(ph) < 1) return std::sqrt(std::max(0.0, (s1 - s2) * (s1 - s2) + 4 * s1 * s2 * std::sin(0.5 * ph) * std::sin(0.5 * ph))); }
  // any other: the chord laid on the surface (each of its points to the nearest of the surface, begun from the parameters straight between
  // the two ends), as broken lines of 4 and 8 pieces whose shortfall goes as the square of the piece, extrapolated. Near enough the
  // shortest way on the face that a thin triangle keeps its shape (its shape from its sides carries their error times the square of how
  // thin it is: the curve straight in (u, v), or the bend at the middle of the edge alone, were 1e-5 off on a free form and turned a
  // thin triangle by 1e-2)
  // (the points of the broken line of 4 are those of 8 at even places: asked once)
  const P3 &A = N.p[(size_t)a], &B = N.p[(size_t)b]; P3 z[9]; z[0] = A; z[8] = B; for (int k = 1; k < 8; ++k) { const double t = (double)k / 8; UV h{x.u + (y.u - x.u) * t, x.v + (y.v - x.v) * t}; const UV f = s.nearest(A + (B - A) * t, &h); z[k] = evalAt(s, f.u, f.v, nullptr); }
  auto broken = [&](int n) { double L = 0; for (int k = 1; k <= n; ++k) L += dist(z[(k - 1) * 8 / n], z[k * 8 / n]); return L; };
  const double l4 = broken(4), l8 = broken(8); return std::max(c, (4 * l8 - l4) / 3); }
// the lengths along the face asked so far, by the two corners in their order (b, a is not a, b to the last digit)
struct Along { const Net* N = nullptr; std::unordered_map<unsigned long long, double> m; double operator()(const Net& n, const Surf& s, int a, int b) { if (&n != N) { m.clear(); N = &n; } const unsigned long long k = (unsigned long long)(unsigned)a << 32 | (unsigned)b; auto it = m.find(k); if (it != m.end()) return it->second; const double L = along(n, s, a, b); m.emplace(k, L); return L; } };

// a triangle in a plane of its own: corners (0, 0), (x1, 0), (x2, y2) with the sides as long as they are along the face; its area and the cotangents of its angles
struct Tri { double x1 = 0, x2 = 0, y2 = 0, area = 0, cot[3] = {0, 0, 0}; };
inline std::vector<Tri> trisOf(const Net& N, const Surf& s, Along* memo = nullptr) {
  std::vector<Tri> T(N.t.size() / 3);
  for (size_t t = 0; t < T.size(); ++t) { const int i0 = N.t[3 * t], i1 = N.t[3 * t + 1], i2 = N.t[3 * t + 2]; Tri& r = T[t];
    const P3 e = N.p[(size_t)i1] - N.p[(size_t)i0], f = N.p[(size_t)i2] - N.p[(size_t)i0]; r.x1 = norm(e); r.x2 = dot(f, e) / r.x1; r.y2 = norm(cross(e, f)) / r.x1;  // the chords: from the corners (a sliver stays exact)
    if (s.kind != Surf::Plane) { auto len = [&](int i, int j) { return memo ? (*memo)(N, s, i, j) : along(N, s, i, j); }; const double l01 = len(i0, i1), l02 = len(i0, i2), l12 = len(i1, i2); double L[3] = {l01, l02, l12}; std::sort(L, L + 3);
      const double a = L[2], b = L[1], c = L[0], k = (a + (b + c)) * (c - (a - b)) * (c + (a - b)) * (a + (b - c));  // Heron as Kahan wrote it
      if (k > 0) { const double area = 0.25 * std::sqrt(k); r.x1 = l01; r.x2 = (l01 * l01 + l02 * l02 - l12 * l12) / (2 * l01); r.y2 = 2 * area / l01; } }
    r.area = 0.5 * r.x1 * r.y2;
    const double X[3] = {0, r.x1, r.x2}, Y[3] = {0, 0, r.y2}; for (int k = 0; k < 3; ++k) { const int i = (k + 1) % 3, j = (k + 2) % 3; const double ux = X[i] - X[k], uy = Y[i] - Y[k], vx = X[j] - X[k], vy = Y[j] - Y[k]; r.cot[k] = (ux * vx + uy * vy) / std::fabs(ux * vy - uy * vx); } }
  return T; }

// the conformal start at once: M U = 0 with the held points put in, M = sum over the triangles of conj(w_i) w_j, Hermitian and positive (once two points are held).
// Factored as L L^H in the envelope of the reverse Cuthill-McKee order (as rigid() does with its real matrix). False: it is too large, or not positive: then by
// conjugate gradients. w: three complex numbers a triangle (x, y), u: the held values in place
template <class C> inline bool directConformal(const Net& N, const std::vector<Tri>& T, const C* w, const std::vector<C>& u, const std::vector<char>& held, std::vector<UV>& out) {
  const size_t n = N.p.size(), m = T.size(); std::vector<std::vector<int>> nb(n); for (size_t t = 0; t < m; ++t) for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) { const int i = N.t[3 * t + (size_t)a], j = N.t[3 * t + (size_t)b]; if (i != j && !held[(size_t)i] && !held[(size_t)j]) nb[(size_t)i].push_back(j); }
  for (auto& v : nb) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); }
  std::vector<int> ord, pos(n, -1); { std::vector<char> seen(n, 0); for (size_t i = 0; i < n; ++i) if (held[i]) seen[i] = 1;
    for (;;) { int s0 = -1; for (size_t i = 0; i < n; ++i) if (!seen[i] && (s0 < 0 || nb[i].size() < nb[(size_t)s0].size())) s0 = (int)i; if (s0 < 0) break; size_t h = ord.size(); ord.push_back(s0); seen[(size_t)s0] = 1;
      while (h < ord.size()) { const int a = ord[h++]; std::vector<int> nx; for (int e : nb[(size_t)a]) if (!seen[(size_t)e]) { seen[(size_t)e] = 1; nx.push_back(e); } std::stable_sort(nx.begin(), nx.end(), [&](int x, int y) { return nb[(size_t)x].size() < nb[(size_t)y].size(); }); ord.insert(ord.end(), nx.begin(), nx.end()); } }
    std::reverse(ord.begin(), ord.end()); for (size_t i = 0; i < ord.size(); ++i) pos[(size_t)ord[i]] = (int)i; }
  const size_t k = ord.size(); std::vector<size_t> first(k), at(k + 1, 0); for (size_t i = 0; i < k; ++i) { size_t f = i; for (int e : nb[(size_t)ord[i]]) f = std::min(f, (size_t)pos[(size_t)e]); first[i] = f; at[i + 1] = at[i] + (i - f + 1); }
  if (at[k] > (size_t)2e7) return false;
  std::vector<C> L(at[k]); std::vector<C> rhs(k); auto el = [&](size_t i, size_t j) -> C& { return L[at[i] + (j - first[i])]; };
  for (size_t t = 0; t < m; ++t) for (int a = 0; a < 3; ++a) { const int i = N.t[3 * t + (size_t)a]; if (held[(size_t)i]) continue; const size_t pi = (size_t)pos[(size_t)i]; const C& wi = w[3 * t + (size_t)a];
      for (int b = 0; b < 3; ++b) { const int j = N.t[3 * t + (size_t)b]; const C& wj = w[3 * t + (size_t)b]; const double re = wi.x * wj.x + wi.y * wj.y, im = wi.x * wj.y - wi.y * wj.x;  // conj(w_i) w_j
        if (held[(size_t)j]) { const C& h = u[(size_t)j]; rhs[pi].x -= re * h.x - im * h.y; rhs[pi].y -= re * h.y + im * h.x; continue; } const size_t pj = (size_t)pos[(size_t)j]; if (pj <= pi) { C& o = el(pi, pj); o.x += re; o.y += im; } } }
  for (size_t i = 0; i < k; ++i) for (size_t j = first[i]; j <= i; ++j) { double sx = el(i, j).x, sy = el(i, j).y; const size_t k0 = std::max(first[i], first[j]);
      for (size_t q = k0; q < j; ++q) { const C &a = el(i, q), &b = el(j, q); sx -= a.x * b.x + a.y * b.y; sy -= a.y * b.x - a.x * b.y; }  // L_iq conj(L_jq)
      if (j < i) { const double d = el(j, j).x; el(i, j) = {sx / d, sy / d}; } else { if (!(sx > 0) || !std::isfinite(sx)) return false; el(i, i) = {std::sqrt(sx), 0}; } }
  std::vector<C> y(k); for (size_t i = 0; i < k; ++i) { double sx = rhs[i].x, sy = rhs[i].y; for (size_t q = first[i]; q < i; ++q) { const C& a = el(i, q); sx -= a.x * y[q].x - a.y * y[q].y; sy -= a.x * y[q].y + a.y * y[q].x; } y[i] = {sx / el(i, i).x, sy / el(i, i).x}; }
  for (size_t i = k; i-- > 0;) { y[i].x /= el(i, i).x; y[i].y /= el(i, i).x; const C yi = y[i]; for (size_t q = first[i]; q < i; ++q) { const C& a = el(i, q); y[q].x -= a.x * yi.x + a.y * yi.y; y[q].y -= a.x * yi.y - a.y * yi.x; } }  // conj(L_iq) y_i
  out.assign(n, UV{}); for (size_t i = 0; i < n; ++i) { if (held[i]) { out[i] = {u[i].x, u[i].y}; continue; } const C& v = y[(size_t)pos[i]]; if (!std::isfinite(v.x) || !std::isfinite(v.y)) return false; out[i] = {v.x, v.y}; } return true; }

// the conformal start (least squares conformal map): two points held, the rest by conjugate gradients on the normal equations
// (complex numbers written out as two doubles, each product in the order std::complex takes it, so the same to the last bit: std::complex<double> asks after
// every product whether it came out NaN, and that was half of what a Squish took)
inline std::vector<UV> conformal(const Net& N, const std::vector<Tri>& T) {
  struct C { double x = 0, y = 0; }; const size_t n = N.p.size(); int a = N.t[0], b = a; double far = -1; for (size_t i = 0; i < n; ++i) { const double d = dist(N.p[i], N.p[(size_t)a]); if (d > far) { far = d; b = (int)i; } }
  std::vector<C> U(n), W(T.size() * 3); std::vector<double> diag(n, 0); std::vector<char> held(n, 0); held[(size_t)a] = held[(size_t)b] = 1; U[(size_t)b] = {far, 0};
  for (size_t t = 0; t < T.size(); ++t) { const Tri& r = T[t]; const C z[3] = {{0, 0}, {r.x1, 0}, {r.x2, r.y2}}; const double w = 1 / std::sqrt(r.area); for (int j = 0; j < 3; ++j) { const C &e = z[(j + 2) % 3], &f = z[(j + 1) % 3]; C& o = W[3 * t + (size_t)j]; o = {(e.x - f.x) * w, (e.y - f.y) * w}; diag[(size_t)N.t[3 * t + (size_t)j]] += o.x * o.x + o.y * o.y; } }
  const int* tt = N.t.data(); const size_t m = T.size();
  if (std::vector<UV> q; directConformal(N, T, W.data(), U, held, q)) return q;
  auto apply = [&](const std::vector<C>& x, std::vector<C>& y) { std::fill(y.begin(), y.end(), C{}); for (size_t t = 0; t < m; ++t) { const int* v = tt + 3 * t; const C* w = W.data() + 3 * t; double sx = 0, sy = 0;
      for (int j = 0; j < 3; ++j) { const C& u = x[(size_t)v[j]]; sx += w[j].x * u.x - w[j].y * u.y; sy += w[j].x * u.y + w[j].y * u.x; }
      for (int j = 0; j < 3; ++j) { C& o = y[(size_t)v[j]]; o.x += w[j].x * sx + w[j].y * sy; o.y += w[j].x * sy - w[j].y * sx; } } };
  std::vector<C> r(n), z(n), p(n), Ap(n); apply(U, Ap); for (size_t i = 0; i < n; ++i) r[i] = held[i] ? C{} : C{-Ap[i].x, -Ap[i].y};
  auto pre = [&]() { for (size_t i = 0; i < n; ++i) z[i] = held[i] ? C{} : C{r[i].x / diag[i], r[i].y / diag[i]}; }; auto dotRZ = [&]() { double q = 0; for (size_t i = 0; i < n; ++i) q += r[i].x * z[i].x + r[i].y * z[i].y; return q; };
  pre(); p = z; double rz = dotRZ(), r0 = 0; for (size_t i = 0; i < n; ++i) r0 += r[i].x * r[i].x + r[i].y * r[i].y;
  const double stop = 1e-16 * std::max(r0, 1e-300); for (size_t it = 0; it < 4 * n + 2000 && rz > 0; ++it) { apply(p, Ap); double pAp = 0; for (size_t i = 0; i < n; ++i) if (!held[i]) pAp += p[i].x * Ap[i].x + p[i].y * Ap[i].y; if (!(pAp > 0)) break; const double al = rz / pAp; double rr = 0;
    for (size_t i = 0; i < n; ++i) { if (held[i]) continue; U[i].x += al * p[i].x; U[i].y += al * p[i].y; r[i].x -= al * Ap[i].x; r[i].y -= al * Ap[i].y; rr += r[i].x * r[i].x + r[i].y * r[i].y; } if (rr <= stop) break; pre(); const double rz2 = dotRZ(); const double be = rz2 / rz; rz = rz2; for (size_t i = 0; i < n; ++i) p[i] = {z[i].x + be * p[i].x, z[i].y + be * p[i].y}; }
  std::vector<UV> q(n); for (size_t i = 0; i < n; ++i) q[i] = {U[i].x, U[i].y}; return q; }

inline void sv(const Tri& r, const UV& a, const UV& b, const UV& c, double& s1, double& s2, double* turnOf = nullptr) {
  // J = [b - a, c - a] [ (x1, 0), (x2, y2) ]^-1
  const double ex = b.u - a.u, ey = b.v - a.v, fx = c.u - a.u, fy = c.v - a.v; const double j11 = ex / r.x1, j21 = ey / r.x1, j12 = (fx - r.x2 * j11) / r.y2, j22 = (fy - r.x2 * j21) / r.y2;
  const double E = 0.5 * (j11 + j22), F = 0.5 * (j11 - j22), G = 0.5 * (j21 + j12), H = 0.5 * (j21 - j12); const double Q = std::hypot(E, H), R = std::hypot(F, G);
  s1 = Q + R; s2 = std::fabs(Q - R); if (Q < R) s2 = -s2;  // (negative: the triangle is turned over)
  if (turnOf) *turnOf = std::atan2(H, E); }

inline double energyOf(const std::vector<Tri>& T, const Net& N, const std::vector<UV>& q) {
  double e = 0, A = 0; for (size_t t = 0; t < T.size(); ++t) { double a, b; sv(T[t], q[(size_t)N.t[3 * t]], q[(size_t)N.t[3 * t + 1]], q[(size_t)N.t[3 * t + 2]], a, b); e += T[t].area * ((a - 1) * (a - 1) + (b - 1) * (b - 1)); A += T[t].area; } return e / A; }

// as rigid as possible: by turns the best turn of every triangle, and every corner at once by the Laplacian of the cotangents
struct RigidRun { int rounds = 0; bool settled = false; double energy = 0; };
inline RigidRun rigid(const Net& N, const std::vector<Tri>& T, std::vector<UV>& q, int rounds, double settle) {
  const size_t n = N.p.size(); std::vector<std::vector<std::pair<int, double>>> row(n);
  auto addw = [&](int i, int j, double w) { for (auto& x : row[(size_t)i]) if (x.first == j) { x.second += w; return; } row[(size_t)i].push_back({j, w}); };
  std::vector<double> diag(n, 0);
  for (size_t t = 0; t < T.size(); ++t) for (int k = 0; k < 3; ++k) { const int i = N.t[3 * t + (size_t)((k + 1) % 3)], j = N.t[3 * t + (size_t)((k + 2) % 3)]; const double w = T[t].cot[k]; diag[(size_t)i] += w; diag[(size_t)j] += w; addw(i, j, -w); addw(j, i, -w); }
  for (size_t i = 0; i < n; ++i) if (!(diag[i] > 0)) diag[i] = 1;
  const size_t held = (size_t)N.t[0]; std::vector<double> bx(n), by(n), xs(n);
  // the matrix does not change: factored once (Cholesky in the envelope of the reverse Cuthill-McKee order), the corner `held` kept where it is
  std::vector<int> ord, pos(n, -1); { std::vector<int> deg(n); for (size_t i = 0; i < n; ++i) deg[i] = (int)row[i].size(); std::vector<char> seen(n, 0);
    for (;;) { int s0 = -1; for (size_t i = 0; i < n; ++i) if (!seen[i] && (s0 < 0 || deg[i] < deg[(size_t)s0])) s0 = (int)i; if (s0 < 0) break; size_t h = ord.size(); ord.push_back(s0); seen[(size_t)s0] = 1;
      while (h < ord.size()) { const int a = ord[h++]; std::vector<int> nb; for (const auto& e : row[(size_t)a]) if (!seen[(size_t)e.first]) { seen[(size_t)e.first] = 1; nb.push_back(e.first); } std::sort(nb.begin(), nb.end(), [&](int x, int y) { return deg[(size_t)x] < deg[(size_t)y]; }); ord.insert(ord.end(), nb.begin(), nb.end()); } }
    std::reverse(ord.begin(), ord.end()); for (size_t i = 0; i < n; ++i) pos[(size_t)ord[i]] = (int)i; }
  std::vector<size_t> first(n), at(n + 1, 0); for (size_t i = 0; i < n; ++i) { size_t f = i; const size_t v = (size_t)ord[i]; if (v != held) for (const auto& e : row[v]) if ((size_t)e.first != held) f = std::min(f, (size_t)pos[(size_t)e.first]); first[i] = f; at[i + 1] = at[i] + (i - f + 1); }
  const bool direct = at[n] <= (size_t)6e7; std::vector<double> Lf(direct ? at[n] : 0, 0.0);
  auto el = [&](size_t i, size_t j) -> double& { return Lf[at[i] + (j - first[i])]; };  // j in [first[i], i]
  if (direct) { for (size_t i = 0; i < n; ++i) { const size_t v = (size_t)ord[i]; if (v == held) { el(i, i) = 1; continue; } el(i, i) = diag[v]; for (const auto& e : row[v]) { if ((size_t)e.first == held) continue; const size_t j = (size_t)pos[(size_t)e.first]; if (j < i) el(i, j) += e.second; } }
    for (size_t i = 0; i < n; ++i) { for (size_t j = first[i]; j <= i; ++j) { double s = el(i, j); const size_t k0 = std::max(first[i], first[j]); for (size_t k = k0; k < j; ++k) s -= el(i, k) * el(j, k);
        if (j < i) el(i, j) = s / el(j, j); else { if (!(s > 0)) throw FastError("check", "the triangles cannot be laid out (a matrix of theirs is not positive)"); el(i, i) = std::sqrt(s); } } } }
  std::vector<double> r(n), z(n), p(n), Ap(n), y(n);
  auto apply = [&](const std::vector<double>& x, std::vector<double>& o) { for (size_t i = 0; i < n; ++i) { double s = diag[i] * x[i]; for (const auto& e : row[i]) s += e.second * x[(size_t)e.first]; o[i] = i == held ? 0 : s; } };
  auto solve = [&](std::vector<double> b, std::vector<double>& x) {
    if (direct) { const double xh = x[held]; for (const auto& e : row[held]) b[(size_t)e.first] -= e.second * xh; b[held] = xh;  // (the matrix is symmetric: the column of held is its row)
      for (size_t i = 0; i < n; ++i) { double s = b[(size_t)ord[i]]; for (size_t k = first[i]; k < i; ++k) s -= el(i, k) * y[k]; y[i] = s / el(i, i); }
      for (size_t i = n; i-- > 0;) { y[i] /= el(i, i); const double yi = y[i]; for (size_t k = first[i]; k < i; ++k) y[k] -= el(i, k) * yi; }
      for (size_t i = 0; i < n; ++i) x[(size_t)ord[i]] = y[i]; x[held] = xh; return; }
    apply(x, Ap); double r0 = 0; for (size_t i = 0; i < n; ++i) { r[i] = i == held ? 0 : b[i] - Ap[i]; r0 += b[i] * b[i]; }
    double rz = 0; for (size_t i = 0; i < n; ++i) { z[i] = r[i] / diag[i]; rz += r[i] * z[i]; } p = z; const double stop = 1e-24 * std::max(r0, 1e-300);
    for (size_t it = 0; it < 10 * n + 100; ++it) { double rr = 0; for (size_t i = 0; i < n; ++i) rr += r[i] * r[i]; if (rr <= stop) break; apply(p, Ap); double pAp = 0; for (size_t i = 0; i < n; ++i) pAp += p[i] * Ap[i]; if (!(pAp > 0)) break; const double al = rz / pAp;
      for (size_t i = 0; i < n; ++i) { x[i] += al * p[i]; r[i] -= al * Ap[i]; } double rz2 = 0; for (size_t i = 0; i < n; ++i) { z[i] = r[i] / diag[i]; rz2 += r[i] * z[i]; } const double be = rz2 / rz; rz = rz2; for (size_t i = 0; i < n; ++i) p[i] = z[i] + be * p[i]; } };
  // the energy of the method, f = sum over triangles of 1/2 sum cot |(u_i - u_j) - R (x_i - x_j)|^2 with each R the best turn, and its
  // gradient L x - b(R) (R being best, its change adds nothing): one sweep
  std::vector<double> gx(n), gy(n);
  auto fg = [&](const std::vector<UV>& x, bool grad) {
    double f = 0; if (grad) { std::fill(bx.begin(), bx.end(), 0); std::fill(by.begin(), by.end(), 0); }
    for (size_t t = 0; t < T.size(); ++t) { const Tri& R = T[t]; const double X[3] = {0, R.x1, R.x2}, Y[3] = {0, 0, R.y2}; double a = 0, b = 0, c = 0, d = 0;
      for (int k = 0; k < 3; ++k) { const int i = (k + 1) % 3, j = (k + 2) % 3; const UV &ui = x[(size_t)N.t[3 * t + (size_t)i]], &uj = x[(size_t)N.t[3 * t + (size_t)j]]; const double w = R.cot[k], du = ui.u - uj.u, dv = ui.v - uj.v, dx = X[i] - X[j], dy = Y[i] - Y[j]; a += w * du * dx; b += w * du * dy; c += w * dv * dx; d += w * dv * dy; }
      const double th = std::atan2(c - b, a + d), cs = std::cos(th), sn = std::sin(th);
      for (int k = 0; k < 3; ++k) { const int i = (k + 1) % 3, j = (k + 2) % 3; const double w = R.cot[k], dx = X[i] - X[j], dy = Y[i] - Y[j], rx = cs * dx - sn * dy, ry = sn * dx + cs * dy; const size_t vi = (size_t)N.t[3 * t + (size_t)i], vj = (size_t)N.t[3 * t + (size_t)j];
        const double ex = x[vi].u - x[vj].u - rx, ey = x[vi].v - x[vj].v - ry; f += 0.5 * w * (ex * ex + ey * ey); if (grad) { bx[vi] += w * rx; by[vi] += w * ry; bx[vj] -= w * rx; by[vj] -= w * ry; } } }
    if (grad) { for (size_t i = 0; i < n; ++i) xs[i] = x[i].u; apply(xs, gx); for (size_t i = 0; i < n; ++i) xs[i] = x[i].v; apply(xs, gy); for (size_t i = 0; i < n; ++i) { gx[i] = i == held ? 0 : gx[i] - bx[i]; gy[i] = i == held ? 0 : gy[i] - by[i]; } }
    return f; };
  // H0 r = L^-1 r (the corner held where it is): the plain method is exactly the step -H0 grad
  auto h0 = [&](std::vector<double>& rx, std::vector<double>& ry) { rx[held] = ry[held] = 0; std::vector<double> zx(n, 0.0), zy(n, 0.0); solve(rx, zx); solve(ry, zy); zx[held] = zy[held] = 0; rx.swap(zx); ry.swap(zy); };
  // the plain method creeps on a long thin face (each round takes off a small part of what is left; a band of a ring 12 % above the least
  // after 400 rounds): quasi-Newton (L-BFGS, the last 8 steps, begun from L as in Liu et al. 2017), each step backed off until the energy
  // falls enough (Armijo), so that it never goes up. It stops when what the next step foresees to take off (about twice what is
  // left above the least) is no more than `settle` of the energy.
  const int M = 8; std::vector<std::vector<double>> Sx, Sy, Yx, Yy; std::vector<double> rho;
  RigidRun run; double f = fg(q, true); std::vector<UV> trial(n); std::vector<double> ogx, ogy, dx(n), dy(n);
  for (int round = 0; round < rounds; ++round) {
    run.rounds = round + 1;
    // d = -H grad by the two loops
    for (size_t i = 0; i < n; ++i) { dx[i] = gx[i]; dy[i] = gy[i]; } const size_t m = Sx.size(); std::vector<double> al(m);
    for (size_t j = m; j-- > 0;) { double z = 0; for (size_t i = 0; i < n; ++i) z += Sx[j][i] * dx[i] + Sy[j][i] * dy[i]; al[j] = rho[j] * z; for (size_t i = 0; i < n; ++i) { dx[i] -= al[j] * Yx[j][i]; dy[i] -= al[j] * Yy[j][i]; } }
    h0(dx, dy);
    for (size_t j = 0; j < m; ++j) { double z = 0; for (size_t i = 0; i < n; ++i) z += Yx[j][i] * dx[i] + Yy[j][i] * dy[i]; const double be = rho[j] * z; for (size_t i = 0; i < n; ++i) { dx[i] += (al[j] - be) * Sx[j][i]; dy[i] += (al[j] - be) * Sy[j][i]; } }
    double slope = 0; for (size_t i = 0; i < n; ++i) { dx[i] = -dx[i]; dy[i] = -dy[i]; slope += gx[i] * dx[i] + gy[i] * dy[i]; }
    if (!(slope < 0)) { Sx.clear(); Sy.clear(); Yx.clear(); Yy.clear(); rho.clear(); for (size_t i = 0; i < n; ++i) { dx[i] = gx[i]; dy[i] = gy[i]; } h0(dx, dy); slope = 0; for (size_t i = 0; i < n; ++i) { dx[i] = -dx[i]; dy[i] = -dy[i]; slope += gx[i] * dx[i] + gy[i] * dy[i]; } if (!(slope < 0)) { run.settled = true; break; } }
    if (-slope <= settle * f || f <= 1e-300) { run.settled = true; break; }  // what the step foresees to gain (about twice what is left) is under `settle` of it
    double t = 1, ft = 0; bool fell = false; for (int k = 0; k < 40; ++k, t *= 0.5) { for (size_t i = 0; i < n; ++i) trial[i] = {q[i].u + t * dx[i], q[i].v + t * dy[i]}; ft = fg(trial, false); if (ft <= f + 1e-4 * t * slope) { fell = true; break; } }
    if (!fell) { run.settled = true; break; }  // (no step lowers it: at the least, to rounding)
    ogx = gx; ogy = gy; q.swap(trial); const double fOld = f; f = fg(q, true);
    std::vector<double> sx(n), sy(n), yx(n), yy(n); double sy_ = 0; for (size_t i = 0; i < n; ++i) { sx[i] = t * dx[i]; sy[i] = t * dy[i]; yx[i] = gx[i] - ogx[i]; yy[i] = gy[i] - ogy[i]; sy_ += sx[i] * yx[i] + sy[i] * yy[i]; }
    if (sy_ > 1e-300) { Sx.push_back(sx); Sy.push_back(sy); Yx.push_back(yx); Yy.push_back(yy); rho.push_back(1 / sy_); if ((int)Sx.size() > M) { Sx.erase(Sx.begin()); Sy.erase(Sy.begin()); Yx.erase(Yx.begin()); Yy.erase(Yy.begin()); rho.erase(rho.begin()); } }
    (void)fOld; }
  const double last = energyOf(T, N, q);
  run.energy = last; return run; }

// Smash: the lines of one direction straight, each as long as it is, laid side by side
inline std::vector<UV> smash(const Net& N, const Surf& s, FlatLine& line, int lines, double sag, double size, bool flip) {
  double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (size_t i = 0; i < N.p.size(); ++i) for (int d = 0; d < 2; ++d) { const double x = co(N.uv[i], d); lo[d] = std::min(lo[d], x); hi[d] = std::max(hi[d], x); }
  for (int d = 0; d < 2; ++d) if (!(hi[d] > lo[d])) throw FastError("check", "the face has no width in its parameters");
  auto at = [&](double u, double v, P3* der) { return evalAt(s, u, v, der); };
  // which lines are the straighter: the largest distance of a line from its chord, by its length
  auto bend = [&](int along) { double worst = 0; for (int i = 0; i <= 8; ++i) { const double c = lo[1 - along] + (hi[1 - along] - lo[1 - along]) * i / 8; std::vector<P3> p; double L = 0;
      for (int j = 0; j <= 32; ++j) { const double a = lo[along] + (hi[along] - lo[along]) * j / 32; p.push_back(along ? at(c, a, nullptr) : at(a, c, nullptr)); if (j) L += dist(p[(size_t)j], p[(size_t)j - 1]); }
      if (!(L > 1e-12 * size)) continue; const P3 e = p.back() - p[0]; const double k = norm(e); for (const P3& x : p) worst = std::max(worst, (k > 1e-9 * L ? norm(cross(x - p[0], e)) / k : dist(x, p[0])) / L); }
    return worst; };
  if (line == FlatLine::Natural) line = bend(1) <= bend(0) * (1 + 1e-9) ? FlatLine::U : FlatLine::V;
  const int A = line == FlatLine::U ? 1 : 0, B = 1 - A;  // along A (the straight lines run in it), across B
  auto pt = [&](double b, double a, P3* d) { P3 e[5]; const P3 x = A ? at(b, a, e) : at(a, b, e); if (d) { d[0] = e[A]; d[1] = e[B]; } return x; };  // d[0]: along, d[1]: across
  const int m = lines > 0 ? lines : std::min(1024, std::max(16, (int)std::ceil(2 * std::sqrt(size / sag)))), nA = 512;
  static const double gx[3] = {-0.7745966692414834, 0, 0.7745966692414834}, gw[3] = {5.0 / 9, 8.0 / 9, 5.0 / 9};
  std::vector<std::vector<double>> sl((size_t)m + 1, std::vector<double>((size_t)nA + 1, 0));
  for (int i = 0; i <= m; ++i) { const double b = lo[B] + (hi[B] - lo[B]) * i / m; for (int j = 0; j < nA; ++j) { const double a0 = lo[A] + (hi[A] - lo[A]) * j / nA, h = (hi[A] - lo[A]) / nA; double L = 0; for (int g = 0; g < 3; ++g) { P3 d[2]; pt(b, a0 + h * 0.5 * (1 + gx[g]), d); L += gw[g] * 0.5 * h * norm(d[0]); } sl[(size_t)i][(size_t)j + 1] = sl[(size_t)i][(size_t)j] + L; } }
  const int nS = 64;  // where the strips are fitted
  std::vector<UV> O((size_t)m + 1), E((size_t)m + 1); O[0] = {0, 0}; E[0] = {1, 0};
  auto along = [&](int i, double j) { const double x = std::min(std::max(j, 0.0), (double)nA); const int k = std::min(nA - 1, (int)x); const double w = x - k; return sl[(size_t)i][(size_t)k] * (1 - w) + sl[(size_t)i][(size_t)k + 1] * w - 0.5 * sl[(size_t)i][(size_t)nA]; };
  for (int i = 0; i < m; ++i) { const double b0 = lo[B] + (hi[B] - lo[B]) * i / m, b1 = lo[B] + (hi[B] - lo[B]) * (i + 1) / m; double dth = 0; UV o1, e1;
    for (int pass = 0; pass < 3; ++pass) { std::vector<UV> Y; std::vector<double> t;
      for (int j = 0; j <= nS; ++j) { const double a = lo[A] + (hi[A] - lo[A]) * j / nS; P3 d0[2], d1[2]; pt(b0, a, d0); pt(b1, a, d1); double D = 0; for (int g = 0; g < 3; ++g) { P3 d[2]; pt(b0 + (b1 - b0) * 0.5 * (1 + gx[g]), a, d); D += gw[g] * 0.5 * (b1 - b0) * norm(d[1]); }
        const P3 n0 = cross(d0[0], d0[1]), n1 = cross(d1[0], d1[1]); const bool l0 = norm(d0[0]) > 1e-12 * size && norm(d0[1]) > 1e-12 * size, l1 = norm(d1[0]) > 1e-12 * size && norm(d1[1]) > 1e-12 * size;
        double ph = 0.5 * PI; int k = 0; double sum = 0; P3 nrm = s.normal(A ? b0 : a, A ? a : b0) * (flip ? -1 : 1);
        if (l0) { sum += std::atan2(norm(n0), dot(d0[0], d0[1])) * (dot(n0, nrm) >= 0 ? 1 : -1); ++k; }
        if (l1) { sum += std::atan2(norm(n1), dot(d1[0], d1[1])) * (dot(n1, nrm) >= 0 ? 1 : -1); ++k; }
        if (k) ph = sum / k; const double an = std::atan2(E[(size_t)i].v, E[(size_t)i].u) + ph + 0.5 * dth; const UV P0 = {O[(size_t)i].u + E[(size_t)i].u * along(i, (double)j * nA / nS), O[(size_t)i].v + E[(size_t)i].v * along(i, (double)j * nA / nS)};
        Y.push_back({P0.u + D * std::cos(an), P0.v + D * std::sin(an)}); t.push_back(along(i + 1, (double)j * nA / nS)); }
      // the straight line nearest to the targets, with its points at their lengths: o + e t
      double tm = 0, ym[2] = {0, 0}; for (size_t j = 0; j < Y.size(); ++j) { tm += t[j]; ym[0] += Y[j].u; ym[1] += Y[j].v; } tm /= (double)Y.size(); ym[0] /= (double)Y.size(); ym[1] /= (double)Y.size();
      double cx = 0, cy = 0; for (size_t j = 0; j < Y.size(); ++j) { cx += (t[j] - tm) * (Y[j].u - ym[0]); cy += (t[j] - tm) * (Y[j].v - ym[1]); }
      const double th = std::hypot(cx, cy) > 1e-14 * size * size ? std::atan2(cy, cx) : std::atan2(E[(size_t)i].v, E[(size_t)i].u); e1 = {std::cos(th), std::sin(th)}; o1 = {ym[0] - e1.u * tm, ym[1] - e1.v * tm};
      double d = th - std::atan2(E[(size_t)i].v, E[(size_t)i].u); d -= TWO_PI * std::round(d / TWO_PI); dth = d; }
    O[(size_t)i + 1] = o1; E[(size_t)i + 1] = e1; }
  std::vector<UV> q(N.p.size());
  for (size_t v = 0; v < N.p.size(); ++v) { const double x = (co(N.uv[v], B) - lo[B]) / (hi[B] - lo[B]) * m, y = (co(N.uv[v], A) - lo[A]) / (hi[A] - lo[A]) * nA; const int i = std::min(m - 1, std::max(0, (int)x)); const double w = std::min(1.0, std::max(0.0, x - i));
    const double s0 = along(i, y), s1 = along(i + 1, y); q[v] = {(O[(size_t)i].u + E[(size_t)i].u * s0) * (1 - w) + (O[(size_t)i + 1].u + E[(size_t)i + 1].u * s1) * w, (O[(size_t)i].v + E[(size_t)i].v * s0) * (1 - w) + (O[(size_t)i + 1].v + E[(size_t)i + 1].v * s1) * w}; }
  return q; }

inline void gridOf(Flat::Grid& g, const std::vector<std::array<P3, 2>>& box, double grow) {
  P3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300}; for (const auto& b : box) { lo = {std::min(lo.x, b[0].x), std::min(lo.y, b[0].y), std::min(lo.z, b[0].z)}; hi = {std::max(hi.x, b[1].x), std::max(hi.y, b[1].y), std::max(hi.z, b[1].z)}; }
  // (flat: the boxes all lie in z = 0, the pattern. Asked after growing them, it was never so, and the grid of the pattern was one of 4e6 thin cells in space)
  const bool flat = !(hi.z - lo.z > 0); lo = lo - P3{grow, grow, grow}; hi = hi + P3{grow, grow, grow}; const P3 w = hi - lo; const double vol = std::max(w.x, 1e-300) * std::max(w.y, 1e-300) * std::max(w.z > 0 ? w.z : 1.0, 1e-300); g.h = std::max(1e-300, flat ? std::sqrt(w.x * w.y / std::max<size_t>(1, box.size())) : std::cbrt(vol / std::max<size_t>(1, box.size()))) * 1.5; g.h = std::max(g.h, 1e-9 * norm(w));
  g.x0 = lo.x; g.y0 = lo.y; g.z0 = lo.z; g.nx = std::max(1, (int)std::ceil(w.x / g.h)); g.ny = std::max(1, (int)std::ceil(w.y / g.h)); g.nz = flat ? 1 : std::max(1, (int)std::ceil(w.z / g.h));
  while ((double)g.nx * g.ny * g.nz > 4e6) { g.h *= 1.5; g.nx = std::max(1, (int)std::ceil(w.x / g.h)); g.ny = std::max(1, (int)std::ceil(w.y / g.h)); g.nz = flat ? 1 : std::max(1, (int)std::ceil(w.z / g.h)); }
  const size_t cells = (size_t)g.nx * (size_t)g.ny * (size_t)g.nz; g.start.assign(cells + 1, 0);
  auto range = [&](const std::array<P3, 2>& b, int* r) { r[0] = (int)std::floor((b[0].x - grow - g.x0) / g.h); r[1] = (int)std::floor((b[1].x + grow - g.x0) / g.h); r[2] = (int)std::floor((b[0].y - grow - g.y0) / g.h); r[3] = (int)std::floor((b[1].y + grow - g.y0) / g.h); r[4] = flat ? 0 : (int)std::floor((b[0].z - grow - g.z0) / g.h); r[5] = flat ? 0 : (int)std::floor((b[1].z + grow - g.z0) / g.h);
    r[0] = std::max(0, r[0]); r[2] = std::max(0, r[2]); r[4] = std::max(0, r[4]); r[1] = std::min(g.nx - 1, r[1]); r[3] = std::min(g.ny - 1, r[3]); r[5] = std::min(g.nz - 1, r[5]); };
  for (int pass = 0; pass < 2; ++pass) { std::vector<int> fill; if (pass) { for (size_t c = 0; c < cells; ++c) g.start[c + 1] += g.start[c]; g.item.assign((size_t)g.start[cells], 0); fill.assign(g.start.begin(), g.start.end() - 1); }
    for (size_t t = 0; t < box.size(); ++t) { int r[6]; range(box[t], r); for (int i = r[0]; i <= r[1]; ++i) for (int j = r[2]; j <= r[3]; ++j) for (int k = r[4]; k <= r[5]; ++k) { const size_t c = ((size_t)k * (size_t)g.ny + (size_t)j) * (size_t)g.nx + (size_t)i; if (pass) g.item[(size_t)fill[c]++] = (int)t; else ++g.start[c + 1]; } } } }

inline const int* cell(const Flat::Grid& g, const P3& p, int& count) {
  const int i = (int)std::floor((p.x - g.x0) / g.h), j = (int)std::floor((p.y - g.y0) / g.h), k = g.nz == 1 ? 0 : (int)std::floor((p.z - g.z0) / g.h); count = 0;
  if (i < 0 || j < 0 || k < 0 || i >= g.nx || j >= g.ny || k >= g.nz) return nullptr; const size_t c = ((size_t)k * (size_t)g.ny + (size_t)j) * (size_t)g.nx + (size_t)i; count = g.start[c + 1] - g.start[c]; return g.item.data() + g.start[c]; }

inline bool segsCross(const UV& a, const UV& b, const UV& c, const UV& d) {
  auto turn = [](const UV& p, const UV& q, const UV& r) { return (q.u - p.u) * (r.v - p.v) - (q.v - p.v) * (r.u - p.u); };
  const double d1 = turn(c, d, a), d2 = turn(c, d, b), d3 = turn(a, b, c), d4 = turn(a, b, d); return ((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0)); }

// the end of both ways: orientation, no fold, no overlap of the border; placed; strain; the grids
inline Flat finish(const Net& N, const std::vector<Tri>& T, std::vector<UV> q, const Surf& s, bool flip, const FlatOptions& o, double size, double sag, Along* memo = nullptr) {
  Flat F; F.s = s; F.flip = flip; F.at = o.at; F.size = size; F.sag = sag; const size_t nt = T.size();
  double signedArea = 0; for (size_t t = 0; t < nt; ++t) { const UV &a = q[(size_t)N.t[3 * t]], &b = q[(size_t)N.t[3 * t + 1]], &c = q[(size_t)N.t[3 * t + 2]]; signedArea += (b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u); }
  if (signedArea < 0) for (UV& x : q) x.v = -x.v;
  // placed: the middle of area at the origin, turned to lie as the face is seen along its mean normal (a flat face: on its own (u, v))
  P3 nm, cm; double A3 = 0; for (size_t t = 0; t < nt; ++t) { const P3 &a = N.p[(size_t)N.t[3 * t]], &b = N.p[(size_t)N.t[3 * t + 1]], &c = N.p[(size_t)N.t[3 * t + 2]]; const P3 n = cross(b - a, c - a); nm = nm + n; A3 += 0.5 * norm(n); cm = cm + (a + b + c) * (0.5 * norm(n) / 3); }
  cm = cm * (1 / A3); nm = unit(nm); P3 du[5]; size_t mid = 0; double best = 1e300; for (size_t i = 0; i < N.p.size(); ++i) { const double d = dist(N.p[i], cm); if (d < best) { best = d; mid = i; } }
  s.eval(N.uv[mid].u, N.uv[mid].v, du); P3 x = du[0] - nm * dot(du[0], nm); if (norm(x) < 1e-6 * norm(du[0]) || !(norm(du[0]) > 0)) x = du[1] - nm * dot(du[1], nm); if (!(norm(x) > 0)) x = P3{1, 0, 0} - nm * nm.x; if (norm(x) < 1e-6) x = P3{0, 1, 0} - nm * nm.y; x = unit(x); const P3 y = cross(nm, x);
  std::vector<double> w(N.p.size(), 0); for (size_t t = 0; t < nt; ++t) for (int k = 0; k < 3; ++k) w[(size_t)N.t[3 * t + (size_t)k]] += T[t].area / 3;
  double W = 0; UV qm; for (size_t i = 0; i < q.size(); ++i) { W += w[i]; qm.u += w[i] * q[i].u; qm.v += w[i] * q[i].v; } qm.u /= W; qm.v /= W;
  double sc = 0, ss = 0; for (size_t i = 0; i < q.size(); ++i) { const double px = dot(N.p[i] - cm, x), py = dot(N.p[i] - cm, y), qx = q[i].u - qm.u, qy = q[i].v - qm.v; sc += w[i] * (qx * px + qy * py); ss += w[i] * (qx * py - qy * px); }
  const double th = std::atan2(ss, sc), cs = std::cos(th), sn = std::sin(th); for (UV& z : q) { const double a = z.u - qm.u, b = z.v - qm.v; z = {cs * a - sn * b, sn * a + cs * b}; }
  F.p = N.p; F.q = q; F.uv = N.uv; F.tri = N.t;
  // no fold
  int folded = 0; F.s1.resize(nt); F.s2.resize(nt); double e = 0;
  for (size_t t = 0; t < nt; ++t) { sv(T[t], q[(size_t)N.t[3 * t]], q[(size_t)N.t[3 * t + 1]], q[(size_t)N.t[3 * t + 2]], F.s1[t], F.s2[t]); if (!(F.s2[t] > 1e-9)) ++folded; }
  if (folded) throw FastError("check", "the pattern folds over itself in " + std::to_string(folded) + " of " + std::to_string(nt) + " triangles");
  // the border: loops, the outer one first; no two of its pieces cross
  { Topo Tp = topoOf(N); std::vector<std::pair<double, size_t>> by; for (size_t l = 0; l < Tp.loops.size(); ++l) { double a = 0; const auto& L = Tp.loops[l]; for (size_t i = 0; i < L.size(); ++i) { const UV &p = q[(size_t)L[i]], &r = q[(size_t)L[(i + 1) % L.size()]]; a += p.u * r.v - p.v * r.u; } by.push_back({-std::fabs(a), l}); }
    std::sort(by.begin(), by.end()); for (const auto& b : by) F.border.push_back(Tp.loops[b.second]);
    std::vector<std::array<int, 2>> seg; std::vector<std::array<P3, 2>> box; for (const auto& L : F.border) for (size_t i = 0; i < L.size(); ++i) { const int a = L[i], b = L[(i + 1) % L.size()]; seg.push_back({a, b}); const UV &p = q[(size_t)a], &r = q[(size_t)b]; box.push_back({P3{std::min(p.u, r.u), std::min(p.v, r.v), 0}, P3{std::max(p.u, r.u), std::max(p.v, r.v), 0}}); }
    Flat::Grid g; gridOf(g, box, 0); int crossing = 0;
    for (size_t c = 0; c + 1 < g.start.size() && !crossing; ++c) for (int i = g.start[c]; i < g.start[c + 1] && !crossing; ++i) for (int j = i + 1; j < g.start[c + 1]; ++j) { const auto &a = seg[(size_t)g.item[(size_t)i]], &b = seg[(size_t)g.item[(size_t)j]]; if (a[0] == b[0] || a[0] == b[1] || a[1] == b[0] || a[1] == b[1]) continue; if (segsCross(q[(size_t)a[0]], q[(size_t)a[1]], q[(size_t)b[0]], q[(size_t)b[1]])) { crossing = 1; break; } }
    if (crossing) throw FastError("check", "laid flat, the border of the face runs into itself"); }
  // strain
  FlatStrain& S = F.strain; A3 = 0; for (const Tri& r : T) A3 += r.area; S.area3 = A3; S.longest = -1e300; S.shortest = 1e300;
  for (size_t t = 0; t < nt; ++t) { const double a = T[t].area, s1 = F.s1[t], s2 = F.s2[t]; e += a * ((s1 - 1) * (s1 - 1) + (s2 - 1) * (s2 - 1)); S.maxStretch = std::max(S.maxStretch, s1 - 1); S.maxCompress = std::max(S.maxCompress, 1 - s2);
    S.meanStretch += a * std::max(s1 - 1, 0.0); S.meanCompress += a * std::max(1 - s2, 0.0); if (s1 * s2 > 1 + 1e-9) S.stretched += a; if (s1 * s2 < 1 - 1e-9) S.compressed += a; }
  S.area2 = 0; for (size_t t = 0; t < nt; ++t) { const UV &a = q[(size_t)N.t[3 * t]], &b = q[(size_t)N.t[3 * t + 1]], &c = q[(size_t)N.t[3 * t + 2]]; S.area2 += 0.5 * ((b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u)); }
  S.meanStretch /= A3; S.meanCompress /= A3; S.stretched /= A3; S.compressed /= A3; S.energy = e / A3;
  S.drapeStretch = 1 / (1 - S.maxCompress) - 1; S.drapeCompress = 1 - 1 / (1 + S.maxStretch);  // (s2 > 1e-9 everywhere: no fold)
  F.reach = 4 * sag; std::vector<std::array<double, 4>> ch; double rlo = 1e300, rhi = -1e300;
  for (size_t t = 0; t < nt; ++t) for (int k = 0; k < 3; ++k) { const int a = N.t[3 * t + (size_t)k], b = N.t[3 * t + (size_t)((k + 1) % 3)]; const double L3 = memo ? (*memo)(N, s, a, b) : along(N, s, a, b), L2 = std::hypot(q[(size_t)a].u - q[(size_t)b].u, q[(size_t)a].v - q[(size_t)b].v), r = L2 / L3 - 1;
    { const double c = dist(N.p[(size_t)a], N.p[(size_t)b]); F.reach = std::max(F.reach, 2 * std::sqrt(std::max(0.0, 0.375 * c * (L3 - c)))); }
    rhi = std::max(rhi, r); rlo = std::min(rlo, r); ch.push_back({-std::fabs(r), r, (double)a, (double)b}); }
  S.longest = rhi; S.shortest = -rlo; std::sort(ch.begin(), ch.end());
  for (size_t i = 0; i < ch.size() && F.marks.size() < 10; ++i) { if (ch[i][0] == 0) break; const int a = (int)ch[i][2], b = (int)ch[i][3]; const UV m{0.5 * (q[(size_t)a].u + q[(size_t)b].u), 0.5 * (q[(size_t)a].v + q[(size_t)b].v)}; bool near = false;
    for (const FlatMark& k : F.marks) { const P3 l = F.at.local(k.at); if (std::hypot(l.x - m.u, l.y - m.v) < 0.05 * size) near = true; } if (near) continue;
    F.marks.push_back({F.world(m), ch[i][1]}); }
  // the grids
  std::vector<std::array<P3, 2>> b2(nt), b3(nt);
  for (size_t t = 0; t < nt; ++t) { Box x, y; for (int k = 0; k < 3; ++k) { const int v = N.t[3 * t + (size_t)k]; x.add({q[(size_t)v].u, q[(size_t)v].v, 0}); y.add(N.p[(size_t)v]); } b2[t] = {x.lo, x.hi}; b3[t] = {y.lo, y.hi}; }
  gridOf(F.g2, b2, 1e-9 * size); gridOf(F.g3, b3, 4 * sag + 1e-9 * size);
  return F; }

inline Flat make(const Solid& S, int face, const FlatOptions& o, bool squish) {
  if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face");
  const Face& Fc = S.f[(size_t)face]; if (Fc.rings.empty()) throw FastError("input", "the face is a whole closed surface: it has no border to be laid out from");
  if (!(o.sag >= 0) || !(o.side >= 0) || !(o.bend >= 0) || !(o.turn > 0) || o.most < 2 || o.rounds < 0 || !(o.settle >= 0)) throw FastError("input", "options out of range");
  double size = sizeOfFace(S, Fc); if (!(size > 0) || !std::isfinite(size)) throw FastError("input", "a face of no size");
  Solid T; T.v = S.v; T.e = S.e; T.f = {Fc}; T.tol = S.tol; MeshOptions mo; mo.sag = o.sag > 0 ? o.sag : 1e-4 * size; mo.turn = o.turn; mo.most = o.most;
  SolidMesh M = meshSolid(T, mo);
  // the size of the face is that of its triangles, not only of its border (a ball with a small hole is as large as the ball): measured again, and cut again at that size
  if (M.f[0].ok) { Box w; for (const P3& q : M.f[0].p) w.add(q); const double whole = w.size(); if (std::isfinite(whole) && whole > 1.5 * size) { size = whole; if (!(o.sag > 0)) { mo.sag = 1e-4 * size; M = meshSolid(T, mo); } } }
  const double sag = mo.sag; const FaceMesh& m = M.f[0];
  if (!m.ok) throw FastError("check", "the face cannot be cut into triangles: " + m.why);
  if (m.crossed) throw FastError("check", "the border of the face crosses itself in its triangles");
  if (m.tri.size() / 3 > o.budget) throw FastError("budget", "too many triangles: " + std::to_string(m.tri.size() / 3));
  Net N = weld(m, size); if (N.t.empty()) throw FastError("check", "no triangle of the face has an area");
  params(N, Fc.s, size);
  Topo Tp = topoOf(N); disc(N, Tp, true);
  // Squish leaves a face round a smooth pole whole (a cap of a ball); round a sharp point (the apex of a cone: what is missing of the full turn
  // round it is more than 0.3 rad) it cuts as Smash does
  bool sharp = false; { std::vector<char> rim(N.p.size(), 0); for (const auto& l : Tp.loops) for (int v : l) rim[(size_t)v] = 1; std::vector<double> sum(N.p.size(), 0);
    for (size_t t = 0; t < N.t.size(); t += 3) for (int k = 0; k < 3; ++k) { const int v = N.t[t + (size_t)k]; if (!N.pole[(size_t)v] || rim[(size_t)v]) continue; const P3 a = N.p[(size_t)N.t[t + (size_t)((k + 1) % 3)]] - N.p[(size_t)v], b = N.p[(size_t)N.t[t + (size_t)((k + 2) % 3)]] - N.p[(size_t)v]; sum[(size_t)v] += std::atan2(norm(cross(a, b)), dot(a, b)); }
    for (size_t v = 0; v < N.p.size(); ++v) if (N.pole[v] && !rim[v] && TWO_PI - sum[v] > 0.3) sharp = true; }
  const int cuts = cut(N, Fc.s, Tp, o.splitSeams, squish && !sharp ? 2 : 1);
  // finer triangles where the face is not a plane, a cylinder or a cone, once it is cut (the seam is then a border: no side across it is turned)
  const bool finer = Fc.s.kind != Surf::Plane && Fc.s.kind != Surf::Cylinder && Fc.s.kind != Surf::Cone;
  if (finer) { flips(N, Fc.s); refine(N, Fc.s, o.side > 0 ? o.side : kSide * size, o.bend > 0 ? o.bend : kBend, size, o.budget); flips(N, Fc.s); }
  if (cuts || finer) { Tp = topoOf(N); disc(N, Tp, cuts == 0); }
  // Smash lays the lines of the surface side by side: round a pole inside the face (not on its border once cut) they are closed and cannot be
  if (!squish) { std::vector<char> rim(N.p.size(), 0); for (const auto& l : Tp.loops) for (int v : l) rim[(size_t)v] = 1;
    for (size_t v = 0; v < N.p.size(); ++v) if (N.pole[v] && !rim[v]) throw FastError("check", "Smash: the lines of the surface go round a pole inside the face and no border opens them there (Squish lays it flat)"); }
  unwrap(N, Fc.s);
  Along memo; const std::vector<Tri> Tr = trisOf(N, Fc.s, &memo); FlatLine line = o.line; std::vector<UV> q; RigidRun run; run.settled = true;
  if (squish) { q = conformal(N, Tr); double a2 = 0, a3 = 0; for (size_t t = 0; t < Tr.size(); ++t) { const UV &a = q[(size_t)N.t[3 * t]], &b = q[(size_t)N.t[3 * t + 1]], &c = q[(size_t)N.t[3 * t + 2]]; a2 += 0.5 * ((b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u)); a3 += Tr[t].area; }
    if (a2 < 0) { for (UV& x : q) x.v = -x.v; a2 = -a2; } if (a2 > 0) { const double k = std::sqrt(a3 / a2); for (UV& x : q) x = {x.u * k, x.v * k}; } run = rigid(N, Tr, q, o.rounds, o.settle); }
  else q = smash(N, Fc.s, line, o.lines, sag, size, Fc.flip);
  Flat F = finish(N, Tr, q, Fc.s, Fc.flip, o, size, sag, &memo); F.squished = squish; F.cuts = cuts; F.line = line; F.rounds = run.rounds; F.settled = run.settled; return F; }

// the triangle of the pattern a point (x, y) is in, and its weights; -1: none within `reach`
inline int locate2(const Flat& F, const UV& x, double w[3], double reach) {
  int cnt = 0; const int* it = cell(F.g2, {x.u, x.v, 0}, cnt); int best = -1; double far = 1e300;
  auto ask = [&](int t) { const UV &a = F.q[(size_t)F.tri[3 * (size_t)t]], &b = F.q[(size_t)F.tri[3 * (size_t)t + 1]], &c = F.q[(size_t)F.tri[3 * (size_t)t + 2]]; const double D = (b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u);
    double l1 = ((x.u - a.u) * (c.v - a.v) - (x.v - a.v) * (c.u - a.u)) / D, l2 = ((b.u - a.u) * (x.v - a.v) - (b.v - a.v) * (x.u - a.u)) / D, l0 = 1 - l1 - l2;
    const double out = std::max({-l0, -l1, -l2, 0.0}); if (out == 0) { if (far > 0) { far = 0; best = t; w[0] = l0; w[1] = l1; w[2] = l2; } return; }
    // outside: the nearest point of the triangle
    const UV P[3] = {a, b, c}; for (int k = 0; k < 3; ++k) { const UV &p = P[k], &r = P[(k + 1) % 3]; const double dx = r.u - p.u, dy = r.v - p.v, L = dx * dx + dy * dy; const double s = L > 0 ? std::min(1.0, std::max(0.0, ((x.u - p.u) * dx + (x.v - p.v) * dy) / L)) : 0; const double d = std::hypot(p.u + s * dx - x.u, p.v + s * dy - x.v);
      if (d < far && d <= reach) { far = d; best = t; double ww[3] = {0, 0, 0}; ww[k] = 1 - s; ww[(k + 1) % 3] = s; w[0] = ww[0]; w[1] = ww[1]; w[2] = ww[2]; } } };
  for (int i = 0; i < cnt; ++i) ask(it[i]);
  if (best < 0 && reach > 0) { const double h = F.g2.h; for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy) { if (!dx && !dy) continue; int c2 = 0; const int* i2 = cell(F.g2, {x.u + dx * std::min(h, reach), x.v + dy * std::min(h, reach), 0}, c2); for (int i = 0; i < c2; ++i) ask(i2[i]); } }
  return best; }

}  // namespace fflat

inline Flat smashFace(const Solid& S, int face, const FlatOptions& o = {}) { return fflat::make(S, face, o, false); }
inline Flat squishFace(const Solid& S, int face, const FlatOptions& o = {}) { return fflat::make(S, face, o, true); }

// a point of the pattern on the face again
inline P3 squishBack(const Flat& F, const P3& p) {
  const P3 l = F.at.local(p); if (!(std::fabs(l.z) <= 1e-7 * F.size)) throw FastError("input", "the point is not on the plane of the pattern");
  double w[3]; const int t = fflat::locate2(F, {l.x, l.y}, w, 2 * F.sag); if (t < 0) throw FastError("miss", "the point is not on the pattern");
  P3 m; UV h; double most = -1; for (int k = 0; k < 3; ++k) { const int v = F.tri[3 * (size_t)t + (size_t)k]; m = m + F.p[(size_t)v] * w[k]; if (w[k] > most) { most = w[k]; h = F.uv[(size_t)v]; } }
  const UV q = F.s.nearest(m, &h); return F.s.eval(q.u, q.v); }

// a point of the face onto the pattern: the triangle that the normal of the surface through it meets
inline P3 squishPoint(const Flat& F, const P3& p) {
  const UV f = F.s.nearest(p); const P3 X = F.s.eval(f.u, f.v), n = F.s.normal(f.u, f.v); if (!(dist(X, p) <= 1e-6 * F.size + F.reach)) throw FastError("miss", "the point is not on the face");
  int cnt = 0; const int* it = fflat::cell(F.g3, X, cnt); int best = -1; double bt = 1e300, w[3] = {0, 0, 0}, far = 1e300;
  for (int i = 0; i < cnt; ++i) { const size_t t = (size_t)it[i]; const P3 &a = F.p[(size_t)F.tri[3 * t]], &b = F.p[(size_t)F.tri[3 * t + 1]], &c = F.p[(size_t)F.tri[3 * t + 2]]; const P3 nt = cross(b - a, c - a); const double A2 = norm(nt), dn = dot(n, nt);
    if (std::fabs(dn) > 0.2 * A2) { const double s = dot(a - X, nt) / dn; const P3 Y = X + n * s; const double l0 = dot(cross(b - Y, c - Y), nt) / (A2 * A2), l1 = dot(cross(c - Y, a - Y), nt) / (A2 * A2), l2 = 1 - l0 - l1;
      if (l0 >= -1e-12 && l1 >= -1e-12 && l2 >= -1e-12 && std::fabs(s) < bt && std::fabs(s) <= F.reach + 1e-9 * F.size) { bt = std::fabs(s); best = (int)t; w[0] = l0; w[1] = l1; w[2] = l2; far = 0; continue; } }
    if (best >= 0 && far == 0) continue;
    // beside the triangles (between the true border and its chords): the nearest point of a triangle, if near enough
    const P3 P[3] = {a, b, c}; for (int k = 0; k < 3; ++k) { const P3 &u = P[k], &v = P[(k + 1) % 3]; const P3 d = v - u; const double L = dot(d, d), s = L > 0 ? std::min(1.0, std::max(0.0, dot(X - u, d) / L)) : 0; const double e = dist(u + d * s, X);
      if (e < far && e <= F.reach + 1e-9 * F.size) { far = e; best = (int)t; double ww[3] = {0, 0, 0}; ww[k] = 1 - s; ww[(k + 1) % 3] = s; w[0] = ww[0]; w[1] = ww[1]; w[2] = ww[2]; } } }
  if (best < 0) throw FastError("miss", "the point is not on the face");
  UV q; for (int k = 0; k < 3; ++k) { const UV& z = F.q[(size_t)F.tri[3 * (size_t)best + (size_t)k]]; q.u += w[k] * z.u; q.v += w[k] * z.v; } return F.world(q); }

namespace fflat {
// points of a curve taken over by `map` (pattern -> face, or face -> pattern), so many that the chords of what comes out are within tol of it
template <class M> std::vector<P3> mapped(const Path& p, M map, double tol) {
  std::vector<P3> r; for (const Strand& s : p) { auto at = [&](double t) { return s.c.eval(s.rev ? s.t1 - (t - s.t0) : t); }; const int n0 = 16; P3 a = map(at(s.t0)); if (r.empty() || dist(r.back(), a) > 0) r.push_back(a);
    std::function<void(double, double, const P3&, const P3&, int)> go = [&](double ta, double tb, const P3& A, const P3& B, int depth) { const double tm = 0.5 * (ta + tb); const P3 Mm = map(at(tm));
      if (depth < 24 && dist(Mm, (A + B) * 0.5) > tol) { if (r.size() > 200000) throw FastError("budget", "the curve needs too many points"); go(ta, tm, A, Mm, depth + 1); go(tm, tb, Mm, B, depth + 1); return; } r.push_back(Mm); r.push_back(B); };
    for (int i = 0; i < n0; ++i) { const double ta = s.t0 + (s.t1 - s.t0) * i / n0, tb = s.t0 + (s.t1 - s.t0) * (i + 1) / n0; const P3 B = map(at(tb)); go(ta, tb, a, B, 0); a = B; } }
  return r; }
inline Path through(std::vector<P3> p, bool closed, double size) {
  std::vector<P3> r; for (const P3& x : p) if (r.empty() || dist(r.back(), x) > 1e-9 * size) r.push_back(x); if (closed && r.size() > 2 && dist(r[0], r.back()) <= 1e-9 * size) r.pop_back();
  if (r.size() < 2) throw FastError("input", "the curve is no longer than a point"); return interpPath(r, closed && r.size() >= 3); }
}  // namespace fflat

// a curve of the pattern on the face again: points of it, each on the face, and the cubic curve through them
inline Path squishBackWire(const Flat& F, const Path& p, std::vector<P3>* points = nullptr) {
  if (p.empty()) throw FastError("input", "no curve"); const std::vector<P3> r = fflat::mapped(p, [&](const P3& x) { return squishBack(F, x); }, 0.25 * F.sag); if (points) *points = r; return fflat::through(r, wireClosed(p), F.size); }

// a curve of the face onto the pattern
inline Path squishWire(const Flat& F, const Path& p, std::vector<P3>* points = nullptr) {
  if (p.empty()) throw FastError("input", "no curve"); const std::vector<P3> r = fflat::mapped(p, [&](const P3& x) { return squishPoint(F, x); }, 0.25 * F.sag); if (points) *points = r; return fflat::through(r, wireClosed(p), F.size); }

// the pattern as a flat sheet. Its border and holes: smooth curves through the corners of the triangles on them, broken only where
// the border turns by more than 0.35 radians at a point (a corner of the face), so that a loop is one edge or one edge from corner to corner;
// where that does not make one flat sheet, broken lines through them (an edge for every side of a triangle)
inline Solid flatSheet(const Flat& F) {
  CapOptions o; o.tol = 1e-9 * F.size;
  auto make = [&](bool smooth) { std::vector<Path> l; for (const auto& L : F.border) { std::vector<P3> p; for (int v : L) p.push_back(F.world(F.q[(size_t)v])); const size_t n = p.size();
      if (!smooth || n < 4) { l.push_back(linePath(p, true)); continue; }
      std::vector<size_t> c; for (size_t i = 0; i < n; ++i) { const P3 a = p[i] - p[(i + n - 1) % n], b = p[(i + 1) % n] - p[i]; if (std::atan2(norm(cross(a, b)), dot(a, b)) > 0.35) c.push_back(i); }
      if (c.empty()) { l.push_back(interpPath(p, true)); continue; }
      Path w; for (size_t k = 0; k < c.size(); ++k) { std::vector<P3> q; for (size_t i = c[k];; i = (i + 1) % n) { q.push_back(p[i]); if (i == c[(k + 1) % c.size()] && q.size() > 1) break; }
        const Path piece = q.size() == 2 ? linePath(q) : interpPath(q); w.insert(w.end(), piece.begin(), piece.end()); }
      l.push_back(w); }
    return planarSheets(l, o); };
  std::vector<Solid> r; try { r = make(true); } catch (const FastError&) { r.clear(); } if (r.size() == 1) return r[0];
  r = make(false); if (r.size() != 1) throw FastError("check", "the pattern does not make one flat sheet (" + std::to_string(r.size()) + ")"); return r[0]; }

}  // namespace fb
