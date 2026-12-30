// fast/fb_shadow.hpp — a body pressed flat along one axis (Rhino: ProjectToCPlane and SetPt of surfaces and solids).
//
//   Path pressedFlat(path, axis, value)           a curve, with its control points
//   vector<Solid> pressedFlat(S, axis, value)     what S covers, seen along x, y or z (axis 0, 1, 2), as flat sheets where that coordinate has the value: one for each part that hangs together,
//                                                 with holes where one sees through. (Rhino presses the control points: of a solid that leaves faces that lie on one another, which it calls not
//                                                 valid itself; of a sheet that nowhere turns back over itself it is the same area)
//
// How. The border of what is covered lies on the lines where faces turn away and on free edges (fb_silhouette.hpp). They are pressed flat and cut wherever they meet (fb_wire_cells.hpp); every cell between
// them is covered or not as a whole, which one place in it tells, asked of the triangles of the body (finer ones where the cell is narrow beside them).
// Last the answer is held against the body, line by line over both their triangles: where one covers and the other does not, a line of the border must be near (three times what the triangles may be off, and 3e-4 of the size of the shadow at least: the lines are off themselves, by up to 4e-5 as measured).
// Refused (FastError): empty: nothing of it has an area, seen that way; check: a part is missing or too much; and what those two refuse
#pragma once
#include "fb_coons.hpp"
#include "fb_mesh.hpp"
#include "fb_silhouette.hpp"
#include "fb_wire_cells.hpp"
#include "fb_cap.hpp"

namespace fb {

namespace fshadow {
inline P3 flat(P3 p, int axis, double v) { (axis == 0 ? p.x : axis == 1 ? p.y : p.z) = v; return p; }
struct Cover {  // the triangles, seen along the axis, in a net of boxes
  std::vector<std::array<double, 6>> t; std::vector<std::vector<int>> box; double x0 = 0, y0 = 0, w = 1; int n = 1; static std::array<double, 2> two(const P3& p, int a) { return a == 0 ? std::array<double, 2>{p.y, p.z} : a == 1 ? std::array<double, 2>{p.z, p.x} : std::array<double, 2>{p.x, p.y}; }
  Cover(const Solid& S, int axis, double sag) { MeshOptions o; o.sag = sag; const SolidMesh M = meshSolid(S, o); double x1 = -1e300, y1 = -1e300; x0 = y0 = 1e300; for (const FaceMesh& f : M.f) for (size_t i = 0; i + 2 < f.tri.size(); i += 3) { std::array<double, 6> q; for (size_t k = 0; k < 3; ++k) { const auto p = two(f.p[(size_t)f.tri[i + k]], axis); q[2 * k] = p[0]; q[2 * k + 1] = p[1]; x0 = std::min(x0, p[0]); y0 = std::min(y0, p[1]); x1 = std::max(x1, p[0]); y1 = std::max(y1, p[1]); } t.push_back(q); }
    if (t.empty()) return; n = std::min(400, std::max(1, (int)std::sqrt((double)t.size()))); w = std::max(x1 - x0, y1 - y0) / n; if (!(w > 0)) { w = 1; n = 1; } box.resize((size_t)n * (size_t)n); auto in = [&](double v) { return std::min(n - 1, std::max(0, (int)std::floor(v / w))); }; for (size_t i = 0; i < t.size(); ++i) { const auto& q = t[i]; const int a = in(std::min({q[0], q[2], q[4]}) - x0), b = in(std::max({q[0], q[2], q[4]}) - x0), c = in(std::min({q[1], q[3], q[5]}) - y0), d = in(std::max({q[1], q[3], q[5]}) - y0); for (int x = a; x <= b; ++x) for (int y = c; y <= d; ++y) box[(size_t)(x * n + y)].push_back((int)i); } }
  bool over(const P3& p, int axis) const { const auto q = two(p, axis); const double x = q[0], y = q[1]; if (t.empty() || x < x0 || y < y0 || x > x0 + n * w || y > y0 + n * w) return false; const int i = std::min(n - 1, (int)((x - x0) / w)), j = std::min(n - 1, (int)((y - y0) / w)); for (int k : box[(size_t)(i * n + j)]) { const auto& s = t[(size_t)k]; const double a = (s[2] - s[0]) * (y - s[1]) - (s[3] - s[1]) * (x - s[0]), b = (s[4] - s[2]) * (y - s[3]) - (s[5] - s[3]) * (x - s[2]), c = (s[0] - s[4]) * (y - s[5]) - (s[1] - s[5]) * (x - s[4]); if ((a >= 0 && b >= 0 && c >= 0) || (a <= 0 && b <= 0 && c <= 0)) return true; } return false; } };
// a place in a cell as far from its border as is found: from the middles of its pieces to the left; far: how far that is at least
inline bool within(const WireMap& m, int k, P3& at, double& far) {
  far = 0; const WireCell& c = m.cell[(size_t)k]; std::vector<Path> rim; for (const auto& b : c.border) for (int h : b) rim.push_back(fwx::halfOf(m, h)); auto off = [&](const P3& p) { double d = 1e300; for (const Path& w : rim) { double e; wireFoot(w, p, &e); d = std::min(d, e); } return d; }; std::vector<size_t> pick; const size_t step = std::max<size_t>(1, rim.size() / 12); for (size_t i = 0; i < rim.size(); i += step) pick.push_back(i); const double wide = std::sqrt(std::fabs(c.area));
  for (size_t i : pick) for (double u : {0.5, 0.23, 0.81}) { P3 T; const P3 p = wireAt(rim[i], u * (double)rim[i].size(), &T); if (!(norm(T) > 0)) continue; const P3 side = unit(cross(m.f.z, T)); for (double d = 0.7 * wide; d > 1e-9 * m.size; d *= 0.5) { if (0.5 * d <= far) break; const P3 q = p + side * d; if (cellAt(m, q) != k) continue; const double e = off(q); if (e > far) { far = e; at = q; } break; } }
  return far > 0; }
// on `rows` lines across, the stretches that the triangles cover
inline std::vector<std::vector<std::array<double, 2>>> stretches(const std::vector<const Cover*>& l, double y0, double dy, int rows) {
  std::vector<std::vector<std::array<double, 2>>> r((size_t)rows); for (const Cover* c : l) for (const auto& q : c->t) { const double lo = std::min({q[1], q[3], q[5]}), hi = std::max({q[1], q[3], q[5]}); const int a = (int)std::max(0.0, std::ceil((lo - y0) / dy)), b = (int)std::min(rows - 1.0, std::floor((hi - y0) / dy));
    for (int i = a; i <= b; ++i) { const double y = y0 + i * dy; double x0 = 1e300, x1 = -1e300; for (int k = 0; k < 3; ++k) { const double *p = &q[(size_t)(2 * k)], *e = &q[(size_t)(2 * ((k + 1) % 3))]; if ((p[1] < y && e[1] < y) || (p[1] > y && e[1] > y)) continue; if (p[1] == e[1]) { x0 = std::min({x0, p[0], e[0]}); x1 = std::max({x1, p[0], e[0]}); continue; } const double x = p[0] + (e[0] - p[0]) * (y - p[1]) / (e[1] - p[1]); x0 = std::min(x0, x); x1 = std::max(x1, x); } if (x1 > x0) r[(size_t)i].push_back({x0, x1}); } }
  for (auto& v : r) { std::sort(v.begin(), v.end()); size_t n = 0; for (const auto& s : v) { if (n && s[0] <= v[n - 1][1]) v[n - 1][1] = std::max(v[n - 1][1], s[1]); else v[n++] = s; } v.resize(n); } return r; }
// is there a place that one of the two covers and the other does not, with none of the lines near: the triangles are off by sag at most, and the border of either lies on the lines
inline bool differs(const Cover& body, const std::vector<Solid>& l, const std::vector<Path>& lines, int axis, double value, double sag, P3* where = nullptr) {
  std::vector<Cover> own; own.reserve(l.size()); for (const Solid& s : l) own.emplace_back(s, axis, sag); std::vector<const Cover*> b; for (const Cover& c : own) b.push_back(&c); double lo = 1e300, hi = -1e300, left = 1e300, right = -1e300; auto span = [&](const Cover& c) { for (const auto& q : c.t) for (int k = 1; k < 6; k += 2) { lo = std::min(lo, q[(size_t)k]); hi = std::max(hi, q[(size_t)k]); left = std::min(left, q[(size_t)k - 1]); right = std::max(right, q[(size_t)k - 1]); } }; span(body); for (const Cover& c : own) span(c);
  const double size = std::hypot(right - left, hi - lo); if (!(size > 0)) return false; const double off = std::max(sag, 1e-4 * size), h = std::max(4 * off, size / 600); const int rows = std::max(1, (int)std::floor((hi - lo) / h)); const double dy = (hi - lo) / rows, y0 = lo + 0.5 * dy; const auto A = stretches({&body}, y0, dy, rows), B = stretches(b, y0, dy, rows); std::vector<Box> bx; for (const Path& w : lines) { Box g; for (const Strand& s : w) { const Box c = curveBox(s.c, s.t0, s.t1); g.add(c.lo); g.add(c.hi); } bx.push_back(g); }
  auto apart = [&](const P3& p) { for (size_t i = 0; i < lines.size(); ++i) { double g = 0; for (int k = 0; k < 3; ++k) { const double x = k == 0 ? p.x : k == 1 ? p.y : p.z, a = k == 0 ? bx[i].lo.x : k == 1 ? bx[i].lo.y : bx[i].lo.z, c = k == 0 ? bx[i].hi.x : k == 1 ? bx[i].hi.y : bx[i].hi.z; g = std::max({g, a - x, x - c}); } if (g > 3 * off) continue; double d; wireFoot(lines[i], p, &d); if (d <= 3 * off) return false; } return true; };
  for (int i = 0; i < rows; ++i) for (int way = 0; way < 2; ++way) { const auto &a = way ? B[(size_t)i] : A[(size_t)i], &c = way ? A[(size_t)i] : B[(size_t)i]; size_t k = 0; for (const auto& s : a) { double x = s[0]; while (x < s[1]) { while (k < c.size() && c[k][1] <= x) ++k; const double e = k < c.size() ? std::min(s[1], std::max(x, c[k][0])) : s[1];
        if (e - x > 4 * off) for (int j = 1; j < 8; ++j) { const double u = x + (e - x) * j / 8, y = y0 + i * dy; const P3 p = axis == 0 ? P3{value, u, y} : axis == 1 ? P3{y, value, u} : P3{u, y, value}; if (apart(p)) { if (where) *where = p; return true; } } if (k >= c.size() || c[k][0] >= s[1]) break; x = c[k][1]; } } }
  return false; }
}  // namespace fshadow

// a curve: its control points pressed. What becomes a point goes
inline Path pressedFlat(const Path& w, int axis, double value) {
  Path p; const double size = wireBox(w).size(); for (const Strand& s : w) { const fin::Spline q = fsweep::splineOf(s); Curve c; c.kind = Curve::BSpline; c.k = q.k; c.cp = q.cp; c.w = q.w; for (P3& x : c.cp) x = fshadow::flat(x, axis, value); bool dot = true; for (const P3& x : c.cp) dot = dot && dist(x, c.cp[0]) <= 1e-9 * size; if (!dot) p.push_back(strandOf(fpatch::edgeOf(c, 1e-7 * size))); } if (p.empty()) throw FastError("input", "seen that way the curve is a point"); return p; }

inline std::vector<Solid> pressedFlat(const Solid& S, int axis, double value) {
  using namespace fshadow; if (axis < 0 || axis > 2 || !std::isfinite(value)) throw FastError("input", "an axis and a value are needed"); if (S.f.empty()) throw FastError("input", "nothing is given"); const P3 z = axis == 0 ? P3{1, 0, 0} : axis == 1 ? P3{0, 1, 0} : P3{0, 0, 1}; std::vector<Path> l; double size = 0; { const Box b = fvol::edgeBox(S); size = b.size(); for (const Face& f : S.f) if (f.rings.empty()) size = std::max(size, surfBox(f.s).size()); }
  for (const Path& w : silhouette(S, View(z))) { Path p; for (const Strand& s : plainWire(w)) { bool point = true; const P3 a = flat(s.c.eval(s.t0), axis, value); for (int i = 1; i <= 8 && point; ++i) point = dist(flat(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 8), axis, value), a) <= 1e-7 * size; if (point) continue; for (const Strand& q : pressedFlat(Path{s}, axis, value)) p.push_back(q); } for (const Strand& s : p) l.push_back({s}); }
  if (l.empty()) throw FastError("empty", "seen that way it has no area"); WireMap m; try { m = wireMap(l); } catch (const FastError& e) { if (e.kind != "input") throw; } if (m.cell.empty()) throw FastError("empty", "seen that way it has no area"); double sag = 4e-4 * size; std::unique_ptr<Cover> c(new Cover(S, axis, sag)); std::vector<int> pick; struct Thin { int k; P3 p; double far; }; std::vector<Thin> thin;
  for (size_t k = 0; k < m.cell.size(); ++k) { P3 p; double far; if (!within(m, (int)k, p, far)) continue; if (far < 2 * sag) { thin.push_back({(int)k, p, far}); continue; } if (c->over(p, axis)) pick.push_back((int)k); }
  if (!thin.empty()) { std::sort(thin.begin(), thin.end(), [](const Thin& a, const Thin& b) { return a.far > b.far; }); for (const Thin& t : thin) { while (t.far < 2 * sag && sag > 1e-6 * size) { sag = std::max(0.99e-6 * size, std::min(sag / 8, t.far / 2)); c.reset(new Cover(S, axis, sag)); } if (c->over(t.p, axis)) pick.push_back(t.k); } }
  if (pick.empty()) throw FastError("empty", "seen that way it has no area"); std::sort(pick.begin(), pick.end()); std::vector<Solid> r = planarSheets(cellOutline(m, pick, true)); if (differs(*c, r, l, axis, value, sag)) throw FastError("check", "what is covered and what is found are not the same"); return r; }

}  // namespace fb
