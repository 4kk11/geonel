// geonel/infill.hpp — a solid that is hollow inside but for a gyroid: the solid stays a B-rep, what fills it stays a formula, and triangles are made only when asked for.
// An experiment beside the kernel (docs/DECISIONS.md, 2027-01-01): nothing else includes it, and no answer of the kernel goes through it.
//
//   Infill F                the formula: a sheet of the thickness `wall` along the gyroid of the period `cell`, in the frame f; `skin`: how thick the solid stays along its faces
//   Filled X{S, F}          the two together. Cut, drill or round X.s as any solid: F need not change, and a new hole has a skin of its own, for the skin is told by the distance
//   moved(X, m, k)          both carried
//   X.in, X.seam            regions: the first Region{where, fill} that holds a point says what is there, X.fill where none does. `where` is any closed solid, it may overlap others and stick
//                           out of X.s. `full`: no hollows at all. Between two regions stands a wall of the thickness `seam`, half of it on either side, so what is in one never meets what is in
//                           the next. Each has a cell, a wall and a skin of its own
//   partsOf(X)              the regions as solids: X.in[0], X.in[1], ..., the rest. They fill X.s without gaps (told by the volume); one that lies outside is a solid without faces
//   FilledMesh M = meshOf(X, options)    the triangles, closed: M.m. The outside is that of meshOf(X.s), sharp edges and all; only the hollows come from a grid
//
// The hollows are where it is deeper than `skin` and farther than wall / 2 from the gyroid. They are an APPROXIMATION by a grid (options.step), and it is told how good: FilledMesh::skin,
// the least distance from the corners of the hollows to the faces, and ::wallLeast, ::wallMost, the sheet measured at those corners (samples all, no proof); ::seam, twice the least distance to where two regions meet; ::of tells the same for every region.
// Every region has a grid of its own, as fine as its own sizes ask for: a small fine one does not make the whole part slow.
// Which points are outside matters only for those farther than `skin` from every face: neighbours among them lie on one side (the step is less than that), so few are asked.
//
// Nothing in a hollow can get out (powder, resin): there are no drain holes unless the solid is cut through after it was meshed. FilledMesh::hollows tells how many there are.
//
// Refused (Error): input: not closed, sizes that are none, a mirror, a wall too thick for its cell, a step too coarse for the wall or the skin; many: more points than options.most;
// thin: a hollow came nearer to a face than 0.8 of the skin, or to another region than 0.8 of its half of the seam; loose: a piece of the sheet that holds on to nothing; leak: the triangles do not close
#pragma once
#include "boolean.hpp"
#include "gap.hpp"
#include "polymesh.hpp"
#include "volume.hpp"

namespace geonel {

struct Infill { Frame f; double cell = 10, wall = 1, skin = 1.5; };
struct Region { Solid where; Infill fill; bool full = false; };
struct Filled { Solid s; Infill fill; bool full = false; std::vector<Region> in; double seam = 1; };
struct FillOptions { double step = 0; size_t most = 30000000; PolyOptions outside; double parts = 3; };  // step 0: the thinnest of wall, skin and seam in so many parts (2 at least), a sixteenth of the cell at most; each region its own
struct FillLook { double hollow = 0, step = 0, skin = 0, wallLeast = 0, wallMost = 0, seam = 0; size_t hollows = 0, points = 0, asked = 0; };  // hollow: the volume that is empty; 0 for a measure: nothing to measure
struct FilledMesh : FillLook { PolyMesh m; double volume = 0; std::vector<FillLook> of; };  // asked: how many points were asked whether they are inside

inline Filled moved(const Filled& x, const Frame& m, double k = 1) {
  if (!(k > 0)) throw Error("input", "a mirror turns a gyroid into the other one"); Filled r = x; r.s = moved(x.s, m, k); r.seam *= k; const P3 o = m.at(0, 0, 0);
  auto at = [&](const P3& p) { return m.at(p.x * k, p.y * k, p.z * k); }; auto dir = [&](const P3& d) { return unit(m.at(d.x, d.y, d.z) - o); };
  auto carry = [&](Infill& F) { const Frame f = F.f; F.f.o = at(f.o); F.f.x = dir(f.x); F.f.y = dir(f.y); F.f.z = dir(f.z); F.cell *= k; F.wall *= k; F.skin *= k; }; carry(r.fill); for (Region& q : r.in) { q.where = moved(q.where, m, k); carry(q.fill); } return r; }

inline std::vector<Solid> partsOf(const Filled& X) {
  std::vector<Solid> r; Solid rest = X.s; const double all = volume(X.s); double sum = 0; for (const Region& q : X.in) { if (rest.f.empty()) { r.push_back(Solid()); continue; } r.push_back(boolean(rest, q.where, Op::Intersection)); rest = boolean(rest, q.where, Op::Difference); } r.push_back(std::move(rest));
  for (const Solid& s : r) sum += s.f.empty() ? 0 : volume(s); if (!(std::fabs(sum - all) <= 1e-6 * all)) throw Error("volume", "the regions do not add up to the solid"); return r; }

namespace ffill {
// sin x cos y + sin y cos z + sin z cos x in the frame of the infill, and its slope in space, per unit of length
inline double gyroid(const Infill& F, const P3& p, P3& slope) {
  const P3 l = F.f.local(p); const double w = TWO_PI / F.cell, a = std::sin(w * l.x), b = std::sin(w * l.y), c = std::sin(w * l.z), d = std::cos(w * l.x), e = std::cos(w * l.y), g = std::cos(w * l.z);
  slope = F.f.x * (w * (d * e - c * a)) + F.f.y * (w * (e * g - a * b)) + F.f.z * (w * (g * d - b * c)); return a * e + b * g + c * d; }
// about how far it is to the gyroid: down the slope to it, three steps (good for what is near; far from it a number that is not small)
inline double toSheet(const Infill& F, const P3& p) {
  P3 q = p, s; double v = gyroid(F, q, s); const double far = 0.25 * F.cell; for (int i = 0; i < 3; ++i) { const double n = dot(s, s); if (!(n > 0) || std::fabs(v) > far * std::sqrt(n)) return far; q = q - s * (v / std::sqrt(n) / std::sqrt(n)); if (dist(p, q) > far) return far; v = gyroid(F, q, s); } return dist(p, q); }

struct Grid { P3 o; double h = 0; int n[3] = {0, 0, 0}; size_t id(int i, int j, int k) const { return ((size_t)k * (size_t)n[1] + (size_t)j) * (size_t)n[0] + (size_t)i; } P3 at(int i, int j, int k) const { return {o.x + i * h, o.y + j * h, o.z + k * h}; } };

// where v passes zero, v < 0 inside: every cube as six tetrahedra about one diagonal, the same way in all of them. Closed wherever v > 0 on the border of the grid
// sides, where given: the two grid points each corner lies between
inline PolyMesh zeroOf(const Grid& g, const std::vector<float>& v, std::vector<std::array<size_t, 2>>* sides = nullptr) {
  static const int C[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}, T[6][4] = {{0, 1, 2, 6}, {0, 2, 3, 6}, {0, 3, 7, 6}, {0, 7, 4, 6}, {0, 4, 5, 6}, {0, 5, 1, 6}};
  PolyMesh M; std::unordered_map<std::uint64_t, int, fpoly::Pair> made;
  for (int k = 0; k + 1 < g.n[2]; ++k) for (int j = 0; j + 1 < g.n[1]; ++j) for (int i = 0; i + 1 < g.n[0]; ++i) {
    size_t id[8]; P3 p[8]; double w[8]; int in = 0; for (int c = 0; c < 8; ++c) { id[c] = g.id(i + C[c][0], j + C[c][1], k + C[c][2]); w[c] = v[id[c]]; in += w[c] < 0; } if (in == 0 || in == 8) continue; for (int c = 0; c < 8; ++c) p[c] = g.at(i + C[c][0], j + C[c][1], k + C[c][2]);
    for (const auto& t : T) {
      int a[4], b[4], na = 0, nb = 0; for (int q : t) { if (w[q] < 0) a[na++] = q; else b[nb++] = q; } if (!na || !nb) continue;
      // (kept off the ends, so that no two corners fall on one grid point)
      auto on = [&](int x, int y) { if (id[x] > id[y]) std::swap(x, y); const auto r = made.try_emplace(fpoly::key((int)id[x], (int)id[y]), (int)M.v.size()); if (r.second) { M.v.push_back(p[x] + (p[y] - p[x]) * std::min(0.99, std::max(0.01, w[x] / (w[x] - w[y])))); if (sides) sides->push_back({{id[x], id[y]}}); } return r.first->second; };
      const P3 e1 = p[t[1]] - p[t[0]], e2 = p[t[2]] - p[t[0]], e3 = p[t[3]] - p[t[0]]; P3 out = cross(e2, e3) * (w[t[1]] - w[t[0]]) + cross(e3, e1) * (w[t[2]] - w[t[0]]) + cross(e1, e2) * (w[t[3]] - w[t[0]]); if (dot(e1, cross(e2, e3)) < 0) out = out * -1.0;
      auto put = [&](int x, int y, int z) { if (dot(cross(M.v[(size_t)y] - M.v[(size_t)x], M.v[(size_t)z] - M.v[(size_t)x]), out) < 0) std::swap(y, z); M.f.push_back({{x, y, z, -1}}); };
      if (na == 1) put(on(a[0], b[0]), on(a[0], b[1]), on(a[0], b[2])); else if (nb == 1) put(on(b[0], a[0]), on(b[0], a[1]), on(b[0], a[2]));
      else { const int c0 = on(a[0], b[0]), c1 = on(a[0], b[1]), c2 = on(a[1], b[1]), c3 = on(a[1], b[0]); put(c0, c1, c2); put(c0, c2, c3); } } }
  return M; }

// the shells of a mesh, and what each encloses
inline std::vector<double> shells(const PolyMesh& M, std::vector<int>& of) {
  std::vector<int> up(M.v.size()); std::iota(up.begin(), up.end(), 0); auto root = [&](int a) { while (up[(size_t)a] != a) a = up[(size_t)a] = up[(size_t)up[(size_t)a]]; return a; }; for (const auto& f : M.f) { up[(size_t)root(f[1])] = root(f[0]); up[(size_t)root(f[2])] = root(f[0]); }
  std::vector<int> name(M.v.size(), -1); std::vector<double> r; std::vector<P3> from; of.clear(); for (const auto& f : M.f) { int& n = name[(size_t)root(f[0])]; if (n < 0) { n = (int)r.size(); r.push_back(0); from.push_back(M.v[(size_t)f[0]]); } const P3& o = from[(size_t)n]; r[(size_t)n] += dot(M.v[(size_t)f[0]] - o, cross(M.v[(size_t)f[1]] - o, M.v[(size_t)f[2]] - o)) / 6; of.push_back(n); } return r; }

// how far a point has to keep from the faces of a solid, and on which side of them it has to be
struct Keep { const Solid* s; const NearestPlace* p; bool in; double off; };

// The hollows of one region, as triangles that look outwards: the points that keep from all of `keep` what is asked and lie farther than wall / 2 from the gyroid
inline PolyMesh hollows(const std::vector<Keep>& keep, const Infill& F, const Box& box, double h, size_t most, FillLook& R) {
  Grid g; g.h = h; const double lo[3] = {box.lo.x, box.lo.y, box.lo.z}, hi[3] = {box.hi.x, box.hi.y, box.hi.z}; double all = 1; for (int c = 0; c < 3; ++c) { const double n = std::ceil((hi[c] - lo[c]) / h) + 3; all *= n; if (!(all <= (double)std::min<size_t>(most, 2000000000))) throw Error("many", "the grid would have more points than are allowed: a longer step, or options.most"); g.n[c] = (int)n; } R.points = (size_t)all;
  g.o = {lo[0] - 0.5 * (h * (g.n[0] - 1) - (hi[0] - lo[0])), lo[1] - 0.5 * (h * (g.n[1] - 1) - (hi[1] - lo[1])), lo[2] - 0.5 * (h * (g.n[2] - 1) - (hi[2] - lo[2]))};
  // room: by how much a point keeps farther from everything than it has to, told between -2 h and 2 h
  const double cut = 2 * h; std::vector<float> room(R.points, (float)cut), v(R.points); const int B = 8; const int m[3] = {(g.n[0] + B - 1) / B, (g.n[1] + B - 1) / B, (g.n[2] + B - 1) / B}; const double half = 0.5 * (B - 1) * std::sqrt(3.0) * h;
  for (const Keep& K : keep) { const NearestPlace& P = *K.p; const double off = K.off;
    // Blocks of points that lie wholly on this or that side of the band are asked once
    par::each((size_t)m[0] * (size_t)m[1] * (size_t)m[2], [&](size_t b) { const int a[3] = {(int)(b % (size_t)m[0]) * B, (int)(b / (size_t)m[0] % (size_t)m[1]) * B, (int)(b / (size_t)m[0] / (size_t)m[1]) * B}; const P3 c = g.at(a[0], a[1], a[2]) + P3{1, 1, 1} * (0.5 * (B - 1) * h);
      const double d = P(c, off + cut + half).d; const bool far = d >= off + cut + half, near = d + half <= off - cut;
      for (int k = a[2]; k < std::min(a[2] + B, g.n[2]); ++k) for (int j = a[1]; j < std::min(a[1] + B, g.n[1]); ++j) for (int i = a[0]; i < std::min(a[0] + B, g.n[0]); ++i) v[g.id(i, j, k)] = (float)(far ? cut : near ? -cut : std::max(-cut, std::min(cut, P(g.at(i, j, k), off + cut).d - off))); });
    // the points that are far enough, one lot after the other: outside or inside, the whole lot
    Inside in(*K.s); std::vector<char> side(R.points, 0); std::vector<std::array<int, 3>> st; for (int k = 0; k < g.n[2]; ++k) for (int j = 0; j < g.n[1]; ++j) for (int i = 0; i < g.n[0]; ++i) { const size_t z = g.id(i, j, k); if (side[z] || v[z] < 0) continue; ++R.asked; const char s = in(g.at(i, j, k)) == K.in ? 1 : 2; side[z] = s; st.push_back({{i, j, k}});
      while (!st.empty()) { const auto c = st.back(); st.pop_back(); for (int q = 0; q < 6; ++q) { auto e = c; e[(size_t)(q / 2)] += q % 2 ? 1 : -1; const int x = e[(size_t)(q / 2)]; if (x < 0 || x >= g.n[q / 2]) continue; const size_t y = g.id(e[0], e[1], e[2]); if (side[y] || v[y] < 0) continue; side[y] = s; st.push_back(e); } } }
    // A point near the faces may lie on the far side of them while its neighbour already keeps the distance, where that is less than the diagonal of a cube (never for a skin, with a seam often): it lacks more than
    // its distance tells, and is asked too (not one that lies on them: there both are the same)
    if (const double over = std::sqrt(3.0) * h - off; over > 0) for (int k = 0; k < g.n[2]; ++k) for (int j = 0; j < g.n[1]; ++j) for (int i = 0; i < g.n[0]; ++i) { const size_t z = g.id(i, j, k); if (v[z] >= 0 || v[z] + off > over || v[z] + off < 1e-3 * h) continue; bool by = false;
      for (int c = std::max(k - 1, 0); !by && c < std::min(k + 2, g.n[2]); ++c) for (int b = std::max(j - 1, 0); !by && b < std::min(j + 2, g.n[1]); ++b) for (int a = std::max(i - 1, 0); !by && a < std::min(i + 2, g.n[0]); ++a) by = side[g.id(a, b, c)] == 1;
      if (by) { ++R.asked; if (in(g.at(i, j, k)) != K.in) v[z] = (float)std::max(-cut, -(v[z] + off) - off); } }
    for (size_t z = 0; z < R.points; ++z) room[z] = std::min(room[z], side[z] == 2 ? (float)-cut : v[z]); }
  // w < 0: in a hollow
  auto field = [&](double r, const P3& p) { return std::max(-r, r <= -h ? -cut : std::max(-cut, std::min(cut, 0.5 * F.wall - toSheet(F, p)))); };
  std::vector<float> w(R.points); par::each((size_t)g.n[2], [&](size_t k) { for (int j = 0; j < g.n[1]; ++j) for (int i = 0; i < g.n[0]; ++i) { const size_t z = g.id(i, j, (int)k); w[z] = (float)field(room[z], g.at(i, j, (int)k)); } });
  std::vector<std::array<size_t, 2>> sides; PolyMesh H = zeroOf(g, w, &sides);
  // The line between two grid points is not where the sheet is: it is thin, and the far one can lie past its middle. The corner is sought again along that line (the room between
  // the two as on a straight line, the formula as it is): halved, as many times as a thousandth of the step asks for
  { auto point = [&](size_t z) { return g.at((int)(z % (size_t)g.n[0]), (int)(z / (size_t)g.n[0] % (size_t)g.n[1]), (int)(z / (size_t)g.n[0] / (size_t)g.n[1])); }; const size_t lot = 4096;
    par::each(H.v.size() / lot + 1, [&](size_t b) { for (size_t i = b * lot; i < std::min(H.v.size(), (b + 1) * lot); ++i) { size_t x = sides[i][0], y = sides[i][1]; if (!(w[x] < 0)) std::swap(x, y); const P3 a = point(x), d = point(y) - a; double l = 0, u = 1; for (int n = 0; n < 10; ++n) { const double t = 0.5 * (l + u); (field(room[x] + (room[y] - room[x]) * t, a + d * t) < 0 ? l : u) = t; } H.v[i] = a + d * std::min(0.99, std::max(0.01, 0.5 * (l + u))); } }); }
  // specks: what is smaller than a cube of the grid is noise, in a hollow or of the sheet; a larger piece of the sheet without a hold would rattle
  { std::vector<int> of; const std::vector<double> vol = shells(H, of); for (double x : vol) { if (x < -h * h * h) throw Error("loose", "a piece of the sheet holds on to nothing"); if (x > h * h * h) ++R.hollows; if (std::fabs(x) > h * h * h) R.hollow += x; }
    PolyMesh K; K.v.swap(H.v); for (size_t i = 0; i < H.f.size(); ++i) if (std::fabs(vol[(size_t)of[i]]) > h * h * h) K.f.push_back(H.f[i]); fpoly::compact(K); H = std::move(K); }
  // what came of it, at some of the corners. (keep[0] is the solid itself, the others are where regions meet)
  if (H.v.empty()) return H; double skin = 1e300, seam = 1e300, least = 1e300; const size_t every = H.v.size() / 20000 + 1; std::vector<std::array<double, 4>> seen((H.v.size() - 1) / every + 1);
  par::each(seen.size(), [&](size_t i) { const P3& p = H.v[i * every]; double a = 0, b = 1e300, r = 1e300; for (size_t k = 0; k < keep.size(); ++k) { const double d = (*keep[k].p)(p, keep[k].off + cut).d; if (k) b = std::min(b, 2 * d); else a = d; r = std::min(r, d - keep[k].off); } seen[i] = {{a, b, r, 2 * toSheet(F, p)}}; });
  for (const auto& x : seen) { skin = std::min(skin, x[0]); seam = std::min(seam, x[1]); if (x[2] > h) { least = std::min(least, x[3]); R.wallMost = std::max(R.wallMost, x[3]); } } R.skin = skin; if (seam < 1e299) R.seam = seam; if (least < 1e299) R.wallLeast = least;
  if (skin < 0.8 * keep[0].off || (keep.size() > 1 && seam < 1.6 * keep[1].off)) throw Error("thin", "a hollow came nearer to a face, or to another region, than it may: a shorter step");
  return H; }
}  // namespace ffill

inline FilledMesh meshOf(const Filled& X, const FillOptions& opt = {}) {
  using namespace ffill; const Solid& S = X.s; if (S.f.empty() || !fgap::shut(S)) throw Error("input", "only a closed solid is filled"); const size_t n = X.in.size(); auto some = [](double x) { return x > 0 && x < 1e300; };
  auto asked = [&](const Infill& F) { if (!some(F.cell) || !some(F.wall) || !some(F.skin)) throw Error("input", "cell, wall and skin have to be more than nothing"); if (F.wall > 0.25 * F.cell) throw Error("input", "the wall is more than a quarter of the cell"); };
  if (n && !some(X.seam)) throw Error("input", "the wall between two regions has to be more than nothing"); for (const Region& q : X.in) { if (q.where.f.empty() || !fgap::shut(q.where)) throw Error("input", "a region is told by a closed solid"); if (!q.full) asked(q.fill); } if (!X.full) asked(X.fill);
  // all steps first: nothing is counted for an order that is refused
  std::vector<double> step(n + 1, 0); auto fill = [&](size_t i) -> const Infill* { return i < n ? (X.in[i].full ? nullptr : &X.in[i].fill) : X.full ? nullptr : &X.fill; }; double thin = 1e300;
  for (size_t i = 0; i <= n; ++i) if (const Infill* F = fill(i)) { const double least = std::min({F->wall, F->skin, n ? X.seam : 1e300}); step[i] = opt.step > 0 ? opt.step : std::min(least / std::max(opt.parts, 1e-9), F->cell / 16); thin = std::min(thin, F->skin); if (step[i] > 0.5 * least * (1 + 1e-9)) throw Error("input", "the step is more than half of the wall, the skin or the seam: they would be lost between the points"); }
  const Box box = fmeet::boxOfAll(S); PolyOptions o = opt.outside; if (!(o.sag > 0)) o.sag = std::min(4e-4 * box.size(), 0.05 * thin); else if (o.sag > 0.2 * thin) throw Error("input", "the outside would be off its faces by more than a fifth of the skin");

  FilledMesh R; const NearestPlace P(S); std::vector<std::unique_ptr<NearestPlace>> Q; for (const Region& q : X.in) Q.push_back(std::make_unique<NearestPlace>(q.where)); R.m = triangled(meshOf(S, o)); R.skin = R.seam = R.wallLeast = R.step = 1e300; size_t left = opt.most;
  for (size_t i = 0; i <= n; ++i) { R.of.push_back({}); FillLook& L = R.of.back(); const Infill* F = fill(i); if (!F) continue; L.step = step[i]; R.step = std::min(R.step, L.step);
    Box b = box; if (i < n) { const Box q = fmeet::boxOfAll(X.in[i].where); b.lo = {std::max(b.lo.x, q.lo.x), std::max(b.lo.y, q.lo.y), std::max(b.lo.z, q.lo.z)}; b.hi = {std::min(b.hi.x, q.hi.x), std::min(b.hi.y, q.hi.y), std::min(b.hi.z, q.hi.z)}; if (!(b.lo.x < b.hi.x && b.lo.y < b.hi.y && b.lo.z < b.hi.z)) continue; }
    std::vector<Keep> keep{{&S, &P, true, F->skin}}; for (size_t j = 0; j < std::min(i + 1, n); ++j) keep.push_back({&X.in[j].where, Q[j].get(), j == i, 0.5 * X.seam});
    const PolyMesh H = flipped(hollows(keep, *F, b, L.step, left, L)); left -= L.points; const int at = (int)R.m.v.size(); R.m.v.insert(R.m.v.end(), H.v.begin(), H.v.end()); for (auto f : H.f) { for (int c = 0; c < 3; ++c) f[(size_t)c] += at; R.m.f.push_back(f); }
    R.hollow += L.hollow; R.hollows += L.hollows; R.points += L.points; R.asked += L.asked; if (L.skin > 0) R.skin = std::min(R.skin, L.skin); if (L.seam > 0) R.seam = std::min(R.seam, L.seam); if (L.wallLeast > 0) R.wallLeast = std::min(R.wallLeast, L.wallLeast); R.wallMost = std::max(R.wallMost, L.wallMost); }
  for (double* x : {&R.skin, &R.seam, &R.wallLeast, &R.step}) if (*x > 1e299) *x = 0;
  const PolyLook L = lookedAt(R.m); if (!L.closed) throw Error("leak", "the triangles do not close"); R.volume = L.volume; return R; }

}  // namespace geonel
