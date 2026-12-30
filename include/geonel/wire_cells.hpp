// fast/fb_wire_cells.hpp — the areas that flat curves enclose, all of them at once (Rhino: CurveBoolean).
//
//   WireMap m = wireMap(paths, options)     the curves cut wherever they meet (fb_wire_cross.hpp), and the cells between them. All in one plane, else
//                                           refused ("flat"). What encloses nothing (loose ends) belongs to no cell
//     m.path       the curves; where one of them turns back within a piece of it, in two pieces.    m.f: the plane
//     m.piece[i]   a part of path[path] from u0 to u1, between two knots of the net
//     m.cell[k]    its area and its borders: the outer one first, then those of what lies within it. A border is a row of half-pieces
//                  (2 * piece + 1 where it is run backwards), the cell on its left
//   cellAt(m, p)                            which cell holds a point of the plane; -1: none
//   cellOutline(m, chosen, combine)         closed curves round the chosen cells, each for itself or all together
//   cellRest(m, used)                       the paths without the pieces that `used` cells have on their outline (loose ends stay)
//
// How. Ends within a few tol are one knot. Pieces that lie on one another count once. Round a knot the pieces are put in order where they leave a circle
// so small that each leaves it once: so two that touch there are told apart by where they go, not by their directions. Then every border is
// followed with the cell on the left; one that runs the other way round is the outside of a group, and belongs to the smallest cell round it.
// Where a curve turns back on itself (a spike: out and home the same way) the two ways are looked at as two curves, since crossSelf leaves neighbours alone:
// what they share counts once and is a loose end. At last it is counted over: every group has one outside; and how often the closed curves go round the
// cells is the same from whichever side it is told, and gives their own areas. What does not come out so is refused ("check").
#pragma once
#include "fb_wire_cross.hpp"

namespace fb {

struct WirePiece { int path = 0; double u0 = 0, u1 = 0; int a = 0, b = 0; Path w; int on = -1; };  // a, b: its knots. on: the piece it lies on, which stands for it
struct WireCell { double area = 0; std::vector<std::vector<int>> border; };
struct WireMap { Frame f; double tol = 0, size = 0; std::vector<Path> path; std::vector<P3> knot; std::vector<WirePiece> piece; std::vector<WireCell> cell; std::vector<int> side; std::vector<std::vector<int>> round; };  // side: the cell left of each half-piece (-1: none). round: what leaves each knot, counterclockwise

namespace fwx {

inline Path halfOf(const WireMap& m, int h) { const Path& w = m.piece[(size_t)h / 2].w; return h % 2 ? fsweep::backwards(w) : w; }
inline Path borderOf(const WireMap& m, const std::vector<int>& b) { Path r; for (int h : b) { const Path w = halfOf(m, h); r.insert(r.end(), w.begin(), w.end()); } return r; }

// the area on the left of a closed curve in the plane of a frame, less that on its right
inline double areaOf(const Path& p, const Frame& f) {
  static const double X[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363}, W[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620, 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
  double all = 0; const P3 o = fsweep::first(p[0]); for (size_t i = 0; i < p.size(); ++i) { std::vector<Arc> l; arcsOf(p[i], i, {}, l); double s = 0; for (const Arc& a : l) for (int g = 0; g < 8; ++g) { const fsweep::Jet j = fsweep::jet(p[i].c, 0.5 * (a.a + a.b) + 0.5 * (a.b - a.a) * X[g]); s += 0.5 * (a.b - a.a) * W[g] * dot(cross(j.p - o, j.d), f.z); } all += p[i].rev ? -0.5 * s : 0.5 * s; } return all; }

// how often a closed curve goes round a point that is not on it: seen from outside the box of an arc, the arc turns by the angle between its ends
inline int turnsRound(const Path& p, const Frame& f, const P3& x) {
  double all = 0; auto turn = [&](auto&& go, const Bit& b, int deep) -> double { double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (const P3& q : b.p) { const double y[2] = {dot(q - x, f.x), dot(q - x, f.y)}; for (int k = 0; k < 2; ++k) { lo[k] = std::min(lo[k], y[k]); hi[k] = std::max(hi[k], y[k]); } } if (lo[0] > 0 || hi[0] < 0 || lo[1] > 0 || hi[1] < 0 || b.sag == 0 || deep > 50) { const P3 u = b.p[0] - x, v = b.p.back() - x; return std::atan2(dot(cross(u, v), f.z), dot(u, v)); } Bit L, R; halve(b, L, R); return go(go, L, deep + 1) + go(go, R, deep + 1); };
  for (size_t i = 0; i < p.size(); ++i) { std::vector<Arc> l; arcsOf(p[i], i, {}, l); double t = 0; for (const Arc& a : l) t += turn(turn, whole(a, 0), 0); all += p[i].rev ? -t : t; } return (int)std::lround(all / TWO_PI); }

// the plane of curves: square to what they go round, or to any two directions in them
inline Frame planeOfWires(const std::vector<Path>& l, double tol) {
  std::vector<P3> q; for (const Path& p : l) for (const Strand& s : p) for (int i = 0; i <= 16; ++i) q.push_back(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 16)); P3 c; for (const P3& p : q) c = c + p * (1.0 / (double)q.size()); P3 a, n; for (const P3& p : q) if (norm(p - c) > norm(a)) a = p - c; for (const P3& p : q) { const P3 k = cross(a, p - c); if (norm(k) > norm(n)) n = k; } if (!(norm(n) > 0)) throw FastError("input", "the curves enclose nothing"); n = unit(n);
  // (upwards; a plane that stands: to the front)
  if (n.z < -1e-9 || (std::fabs(n.z) <= 1e-9 && (n.y > 1e-9 || (std::fabs(n.y) <= 1e-9 && n.x < 0)))) n = n * -1; for (const P3& p : q) if (std::fabs(dot(p - c, n)) > 10 * tol) throw FastError("flat", "the curves do not lie in one plane"); return frameZ(c, n, a); }

// which way a piece sets out from its start, or comes from at its end (seen from there). {}: of no length
inline P3 legOf(const Strand& s, bool end) {
  std::vector<Arc> l; arcsOf(s, 0, {}, l); std::vector<P3> p; for (const Arc& a : l) for (const H& h : a.h) p.push_back(real(h)); if (end != s.rev) std::reverse(p.begin(), p.end()); double all = 0; for (const P3& x : p) all = std::max(all, dist(x, p[0])); for (const P3& x : p) if (dist(x, p[0]) > 1e-9 * all) return unit(x - p[0]); return {}; }
inline bool against(const P3& a, const P3& b) { return dot(a, b) > 0.9; }  // two legs that leave one point the same way, or nearly

// a path in whose pieces nothing turns back: cut there where it does (at a knot, or in a curve that is a straight line run to and fro)
inline Path unfolded(const Path& p) {
  Path r; for (const Strand& s : p) { std::vector<double> t; if (s.c.kind == Curve::BSpline) { std::vector<Arc> l; arcsOf(s, 0, {}, l); Box all; double away = 0; for (const Arc& a : l) for (const H& h : a.h) { all.add(real(h)); away = std::max(away, norm(real(h))); } const double blur = 1e-12 * all.size() + 1e-14 * away; /* (the arcs next to a turn are tiny) */ for (size_t i = 0; i < l.size(); ++i) { std::vector<P3> q; for (const H& h : l[i].h) q.push_back(real(h));
        if (i) { std::vector<P3> o; for (const H& h : l[i - 1].h) o.push_back(real(h)); P3 a, b; for (size_t k = o.size(); k-- > 0 && !(norm(a) > 0);) if (dist(o[k], q[0]) > 1e-9 * dist(o[0], o.back())) a = o[k] - q[0]; for (size_t k = 1; k < q.size() && !(norm(b) > 0); ++k) if (dist(q[k], q[0]) > 1e-9 * dist(q[0], q.back())) b = q[k] - q[0]; if (norm(a) > 0 && norm(b) > 0 && against(unit(a), unit(b))) t.push_back(l[i].a); }
        P3 d; for (const P3& x : q) if (norm(x - q[0]) > norm(d)) d = x - q[0]; bool line = q.size() > 2 && norm(d) > 0, back = false; for (size_t k = 0; k < q.size() && line; ++k) { line = norm(cross(d, q[k] - q[0])) <= norm(d) * (1e-9 * norm(d) + blur); back = back || (k && dot(q[k] - q[k - 1], d) < 0); } if (!line || !back) continue;
        auto way = [&](double x) { P3 v; s.c.eval(x, &v); return dot(v, d); }; double x = l[i].a + (l[i].b - l[i].a) * 1e-6, w = way(x); for (int g = 1; g <= 64; ++g) { double y = l[i].a + (l[i].b - l[i].a) * std::min(1 - 1e-6, g / 64.0); const double z = way(y); if (w * z < 0) { double a = x, b = y; for (int k = 0; k < 60; ++k) { const double m = 0.5 * (a + b); (way(m) * w > 0 ? a : b) = m; } t.push_back(0.5 * (a + b)); } x = y; if (z != 0) w = z; } } }
    if (p.size() == 1 && t.empty() && wireClosed(p) && against(legOf(s, false), legOf(s, true))) t.push_back(0.5 * (s.t0 + s.t1)); if (t.empty()) { r.push_back(s); continue; }
    std::sort(t.begin(), t.end()); t.insert(t.begin(), s.t0); t.push_back(s.t1); Path q; for (size_t k = 0; k + 1 < t.size(); ++k) if (t[k + 1] - t[k] > 1e-9 * (s.t1 - s.t0)) { Strand x = s; x.t0 = t[k]; x.t1 = t[k + 1]; q.push_back(x); } if (s.rev) std::reverse(q.begin(), q.end()); r.insert(r.end(), q.begin(), q.end()); }
  return r; }

// a path that turns back at a joint: every place where its pieces meet, each held against each (crossSelf takes what goes on from the tip, or lies
// close to it, for the neighbourhood of one point)
inline bool foldsOf(const Path& p, const CrossOptions& o, std::vector<double>& at) {
  const size_t n = p.size(); if (n < 2) return false; const bool closed = wireClosed(p); auto before = [&](size_t i) { return (i + n - 1) % n; }; std::vector<char> turns(n, 0); bool any = false; for (size_t i = closed ? 0 : 1; i < n; ++i) { turns[i] = against(legOf(p[before(i)], true), legOf(p[i], false)); any = any || turns[i]; } if (!any) return false; any = false; std::vector<double> l;
  std::vector<Box> bx; for (const Strand& s : p) { bx.push_back(curveBox(s.c, s.t0, s.t1)); bx.back().grow(o.tol); }
  for (size_t j = 0; j < n; ++j) for (size_t i = j + 1; i < n; ++i) { const bool on = i == j + 1, over = closed && j == 0 && i + 1 == n, next = on || over; if ((next && !((on && turns[i]) || (over && turns[0]))) || !bx[j].meets(bx[i])) continue; for (const WireCross& c : crossWires({p[j]}, {p[i]}, o)) { if (next && !c.overlap) continue; any = any || (next && c.overlap); for (double x : {(double)j + c.u0, (double)j + c.u1, (double)i + c.v0, (double)i + c.v1}) l.push_back(x); } }
  if (any) at.insert(at.end(), l.begin(), l.end()); return any; }

inline void recount(const WireMap& m, const std::vector<char>& live, size_t outsides);

}  // namespace fwx

inline WireMap wireMap(const std::vector<Path>& in, const CrossOptions& opt = {}) {
  WireMap m; Box all; for (const Path& p : in) { if (p.empty()) throw FastError("input", "no curve is given"); m.path.push_back(fwx::unfolded(plainWire(p))); const Box b = wireBox(m.path.back()); all.add(b.lo); all.add(b.hi); } if (in.empty()) throw FastError("input", "no curve is given"); m.size = all.size(); m.tol = opt.tol > 0 ? opt.tol : 1e-6 * m.size; m.f = fwx::planeOfWires(m.path, m.tol); CrossOptions o; o.tol = m.tol;
  // cut everywhere
  const size_t n = m.path.size(); std::vector<std::vector<double>> at(n); std::vector<char> folds(n, 0); std::vector<Box> bx; for (const Path& p : m.path) { Box b; for (const Strand& s : p) { const Box c = curveBox(s.c, s.t0, s.t1); b.add(c.lo); b.add(c.hi); } b.grow(m.tol); bx.push_back(b); }
  for (size_t i = 0; i < n; ++i) { folds[i] = fwx::foldsOf(m.path[i], o, at[i]); for (const WireCross& c : crossSelf(m.path[i], o)) for (double x : {c.u0, c.u1, c.v0, c.v1}) at[i].push_back(x); for (size_t j = i + 1; j < n; ++j) if (bx[i].meets(bx[j])) for (const WireCross& c : crossWires(m.path[i], m.path[j], o)) { at[i].push_back(c.u0); at[j].push_back(c.v0); if (c.overlap) { at[i].push_back(c.u1); at[j].push_back(c.v1); } } }
  // what turns back passes a place more than once: cut it there every time
  for (size_t i = 0; i < n; ++i) if (folds[i]) { std::vector<P3> q; for (double u : wirePlaces(m.path[i], at[i])) q.push_back(wireAt(m.path[i], u)); for (size_t k = 0; k < m.path[i].size(); ++k) { const Path one{m.path[i][k]}; const Box b = curveBox(one[0].c, one[0].t0, one[0].t1); for (const P3& x : q) { Box y; y.add(x); y.grow(2 * m.tol); double d; if (!y.meets(b)) continue; const double u = wireFoot(one, x, &d); if (d <= 2 * m.tol) at[i].push_back((double)k + u); } } }
  auto knot = [&](const P3& p) { for (size_t k = 0; k < m.knot.size(); ++k) if (dist(m.knot[k], p) <= 4 * m.tol) return (int)k; m.knot.push_back(p); return (int)m.knot.size() - 1; };
  for (size_t i = 0; i < n; ++i) { const Path& p = m.path[i]; std::vector<double> u = wirePlaces(p, at[i]); const bool closed = wireClosed(p); const double end = (double)p.size(); if (closed && u.empty()) u.push_back(0); if (!closed) { u.insert(u.begin(), 0.0); u.push_back(end); } for (size_t k = 0; k + (closed ? 0 : 1) < u.size(); ++k) { WirePiece q; q.path = (int)i; q.u0 = u[k]; q.u1 = u[(k + 1) % u.size()]; if (closed && k + 1 == u.size()) q.u1 += end; q.w = wirePart(p, u[k], u[(k + 1) % u.size()]); q.a = knot(wireAt(p, q.u0)); q.b = knot(wireAt(p, q.u1 > end ? q.u1 - end : q.u1)); m.piece.push_back(q); } }
  // what is of no length, and what lies on another, counts for nothing
  std::vector<char> live(m.piece.size(), 1); for (size_t i = 0; i < m.piece.size(); ++i) { const WirePiece& p = m.piece[i]; if (p.a == p.b && wireLength(p.w) <= 20 * m.tol) live[i] = 0; for (size_t j = 0; j < i && live[i]; ++j) { const WirePiece& q = m.piece[j]; if (!live[j] || !((p.a == q.a && p.b == q.b) || (p.a == q.b && p.b == q.a))) continue; bool on = true; for (double f : {0.21, 0.5, 0.83}) { double d; wireFoot(q.w, wireAt(p.w, f * (double)p.w.size()), &d); on = on && d <= 4 * m.tol; } if (on) { live[i] = 0; m.piece[i].on = (int)j; } } }
  // loose ends
  for (bool more = true; more;) { more = false; std::vector<int> deg(m.knot.size(), 0); for (size_t i = 0; i < m.piece.size(); ++i) if (live[i]) { ++deg[(size_t)m.piece[i].a]; ++deg[(size_t)m.piece[i].b]; } for (size_t i = 0; i < m.piece.size(); ++i) if (live[i] && (deg[(size_t)m.piece[i].a] < 2 || deg[(size_t)m.piece[i].b] < 2)) { live[i] = 0; more = true; } }
  // round every knot
  m.round.resize(m.knot.size()); m.side.assign(2 * m.piece.size(), -1); for (size_t i = 0; i < m.piece.size(); ++i) if (live[i]) { m.round[(size_t)m.piece[i].a].push_back(2 * (int)i); m.round[(size_t)m.piece[i].b].push_back(2 * (int)i + 1); }
  for (size_t k = 0; k < m.knot.size(); ++k) { auto& l = m.round[k]; if (l.size() < 2) continue; const P3 c = m.knot[k]; std::vector<double> reach; double r = 1e300;
    // the farthest that each of them goes away from here before it turns back
    for (int h : l) { const Path w = fwx::halfOf(m, h); double far = 0; bool out = true; for (size_t i = 0; i < w.size() && out; ++i) { std::vector<fwx::Arc> a; fwx::arcsOf(w[i], 0, {}, a); if (w[i].rev) std::reverse(a.begin(), a.end()); for (const auto& x : a) for (int g = 1; g <= 16 && out; ++g) { const double t = w[i].rev ? x.b - (x.b - x.a) * g / 16 : x.a + (x.b - x.a) * g / 16; const P3 p = w[i].c.eval(t); const double d = dist(p, c); if (d < far - 1e-3 * m.tol) { out = false; break; } far = std::max(far, d); } } r = std::min(r, far); reach.push_back(far); }
    auto at = [&](size_t i, double far) { const Path w = fwx::halfOf(m, l[i]); double u0 = 0, u1 = (double)w.size(); for (int g = 1; g <= 64 * (int)w.size(); ++g) { const double u = g / 64.0; if (dist(wireAt(w, u), c) > far) { u1 = u; break; } u0 = u; } for (int g = 0; g < 60; ++g) { const double x = 0.5 * (u0 + u1); (dist(wireAt(w, x), c) > far ? u1 : u0) = x; } return m.f.local(wireAt(w, 0.5 * (u0 + u1))) - m.f.local(c); };
    r *= 0.5; std::vector<P3> spot; std::vector<double> ang; for (size_t i = 0; i < l.size(); ++i) { spot.push_back(at(i, r)); ang.push_back(std::atan2(spot.back().y, spot.back().x)); }
    std::vector<size_t> o; for (size_t i = 0; i < l.size(); ++i) o.push_back(i); std::sort(o.begin(), o.end(), [&](size_t x, size_t y) { return ang[x] < ang[y]; });
    // those that have not come apart there yet (they touch here, and a third one is short): by where they have, farther on
    auto close = [&](size_t x, size_t y) { return dist(spot[x], spot[y]) <= 8 * m.tol && dot(spot[x], spot[y]) > 0; }; auto before = [&](size_t x, size_t y) { const double most = 0.98 * std::min(reach[x], reach[y]); double way = 0; for (double far = 2 * r; way == 0; far *= 2) { const double z = std::min(far, most); const P3 a = at(x, z), b = at(y, z); if (dist(a, b) > 8 * m.tol || z >= most) way = a.x * b.y - a.y * b.x; if (z >= most) break; } return way != 0 ? way > 0 : ang[x] < ang[y]; };
    { const size_t z = o.size(); size_t gap = z; for (size_t i = 0; i < z && gap == z; ++i) if (!close(o[(i + z - 1) % z], o[i])) gap = i; if (gap < z) { std::rotate(o.begin(), o.begin() + (long long)gap, o.end()); for (size_t i = 0; i < z;) { size_t j = i + 1; while (j < z && close(o[j - 1], o[j])) ++j; for (size_t a = i + 1; a < j; ++a) for (size_t b = a; b > i && before(o[b], o[b - 1]); --b) std::swap(o[b], o[b - 1]); i = j; } } }
    std::vector<int> s; for (size_t i : o) s.push_back(l[i]); l = s; }
  // borders: at the end of a half-piece on along the next one clockwise from where it came
  auto next = [&](int h) { const int t = h ^ 1; const WirePiece& p = m.piece[(size_t)h / 2]; const auto& l = m.round[(size_t)(h % 2 ? p.a : p.b)]; size_t i = 0; while (l[i] != t) ++i; return l[(i + l.size() - 1) % l.size()]; };
  std::vector<char> seen(2 * m.piece.size(), 0); struct Out { std::vector<int> b; double area; }; std::vector<Out> outside; for (size_t h = 0; h < seen.size(); ++h) { if (seen[h] || !live[h / 2]) continue; std::vector<int> b; for (int x = (int)h; !seen[(size_t)x]; x = next(x)) { seen[(size_t)x] = 1; b.push_back(x); } const double a = fwx::areaOf(fwx::borderOf(m, b), m.f); if (a > 0) { for (int x : b) m.side[(size_t)x] = (int)m.cell.size(); m.cell.push_back({a, {b}}); } else outside.push_back({b, a}); }
  // the outside of a group is a border of the smallest cell round it
  const size_t cells = m.cell.size(); for (const Out& x : outside) { const Path& w = m.piece[(size_t)x.b[0] / 2].w; const P3 p = wireAt(w, 0.37 * (double)w.size()); int best = -1; for (size_t k = 0; k < cells; ++k) { if (m.cell[k].area <= -x.area * (1 + 1e-12)) continue; bool own = false; for (int h : m.cell[k].border[0]) for (int g : x.b) own = own || h / 2 == g / 2; if (own) continue; if ((best < 0 || m.cell[k].area < m.cell[(size_t)best].area) && fwx::turnsRound(fwx::borderOf(m, m.cell[k].border[0]), m.f, p) > 0) best = (int)k; } if (best >= 0) { m.cell[(size_t)best].border.push_back(x.b); for (int h : x.b) m.side[(size_t)h] = best; } }
  for (WireCell& c : m.cell) for (size_t i = 1; i < c.border.size(); ++i) c.area += fwx::areaOf(fwx::borderOf(m, c.border[i]), m.f); fwx::recount(m, live, outside.size()); return m; }

// the map held against what it was made of
inline void fwx::recount(const WireMap& m, const std::vector<char>& live, size_t outsides) {
  auto bad = [](const char* w) { throw FastError("check", w); }; std::vector<int> up(m.knot.size()); std::vector<char> there(up.size(), 0); for (size_t k = 0; k < up.size(); ++k) up[k] = (int)k; auto root = [&](int k) { while (up[(size_t)k] != k) k = up[(size_t)k] = up[(size_t)up[(size_t)k]]; return k; };
  for (size_t i = 0; i < live.size(); ++i) if (live[i]) { there[(size_t)m.piece[i].a] = there[(size_t)m.piece[i].b] = 1; up[(size_t)root(m.piece[i].a)] = root(m.piece[i].b); } size_t groups = 0; for (size_t k = 0; k < up.size(); ++k) groups += there[k] && root((int)k) == (int)k; if (groups != outsides) bad("the areas do not fit together round the curves");
  // (Euler: one that is taken in the wrong order round a knot runs two areas into one)
  if ((size_t)std::count(live.begin(), live.end(), 1) + 2 * groups != (size_t)std::count(there.begin(), there.end(), 1) + m.cell.size() + outsides) bad("the areas are not as many as the curves make");
  // how much oftener one is gone round on the left of a piece than on its right, every closed curve taken the way in which it goes round something
  std::vector<int> turn(m.path.size(), 0), more(live.size(), 0); double all = 0, length = 0; for (size_t i = 0; i < m.path.size(); ++i) { length += wireLength(m.path[i]); if (!wireClosed(m.path[i])) continue; const double a = areaOf(m.path[i], m.f); turn[i] = a < 0 ? -1 : 1; all += std::fabs(a); }
  for (size_t k = 0; k < live.size(); ++k) { const int t = turn[(size_t)m.piece[k].path]; if (!t) continue; size_t z = k; while (m.piece[z].on >= 0) z = (size_t)m.piece[z].on; if (z == k) { more[k] += t; continue; }
    const Path &a = m.piece[k].w, &b = m.piece[z].w; const double x = 0.5 * (double)a.size(), e = 0.02; double u = wireFoot(b, wireAt(a, x - e)), v = wireFoot(b, wireAt(a, x + e)); if (wireClosed(b) && std::fabs(v - u) > 0.5 * (double)b.size()) std::swap(u, v); more[z] += v > u ? t : -t; }
  const int none = 1 << 28; std::vector<int> w(m.cell.size(), none), row; std::vector<std::vector<int>> by(m.cell.size()); auto of = [&](int c) { return c < 0 ? 0 : w[(size_t)c]; }; auto tell = [&](int h) { const int a = m.side[(size_t)h], b = m.side[(size_t)(h ^ 1)]; if (a >= 0 && w[(size_t)a] == none && of(b) != none) { w[(size_t)a] = of(b) + (h % 2 ? -1 : 1) * more[(size_t)h / 2]; row.push_back(a); } };
  // (a curve that is open may close an area with others: it changes nothing for those counted here)
  for (size_t h = 0; h < m.side.size(); ++h) if (m.side[h] >= 0) { by[(size_t)m.side[h]].push_back((int)h); if (m.side[h ^ 1] < 0) tell((int)h); } for (size_t i = 0; i < row.size(); ++i) for (int h : by[(size_t)row[i]]) if (m.side[(size_t)(h ^ 1)] >= 0) tell(h ^ 1);
  for (size_t k = 0; k < live.size(); ++k) if (live[k] ? of(m.side[2 * k]) == none || of(m.side[2 * k + 1]) == none || of(m.side[2 * k]) - of(m.side[2 * k + 1]) != more[k] : more[k] != 0 && m.piece[k].on < 0 && wireLength(m.piece[k].w) > 20 * m.tol) bad("the areas do not tell how often the curves go round them");
  double sum = 0; for (size_t c = 0; c < w.size(); ++c) sum += w[c] * m.cell[c].area; if (std::fabs(sum - all) > 20 * m.tol * length + 1e-9 * m.size * m.size) bad("the areas do not come to what the curves enclose"); }

inline int cellAt(const WireMap& m, const P3& p) { for (size_t k = 0; k < m.cell.size(); ++k) { int n = 0; for (const auto& b : m.cell[k].border) n += fwx::turnsRound(fwx::borderOf(m, b), m.f, p); if (n > 0) return (int)k; } return -1; }

namespace fwx {
inline bool oneCurve(const Curve& a, const Curve& b) { auto same = [](const P3& x, const P3& y) { return x.x == y.x && x.y == y.y && x.z == y.z; }; if (a.kind != b.kind || a.r != b.r || a.r2 != b.r2 || a.cp.size() != b.cp.size() || a.k.t != b.k.t || a.w != b.w) return false; for (size_t i = 0; i < a.cp.size(); ++i) if (!same(a.cp[i], b.cp[i])) return false; return same(a.f.o, b.f.o) && same(a.f.x, b.f.x) && same(a.f.y, b.f.y); }
}
// pieces of one curve that go on in one another become one again; a closed one begins at a corner, if it has one
inline Path tidyWire(const Path& p) {
  auto on = [](const Strand& a, const Strand& b) { if (a.rev != b.rev || !fwx::oneCurve(a.c, b.c)) return false; const double e = 1e-9 * (a.t1 - a.t0 + b.t1 - b.t0); return std::fabs(a.rev ? a.t0 - b.t1 : a.t1 - b.t0) <= e; }; auto round = [](const Strand& a) { return a.c.kind == Curve::Circle || a.c.kind == Curve::Ellipse; };
  Path q = p; const bool closed = wireClosed(p); if (closed && q.size() > 1) { size_t s = 0; for (size_t i = 0; i < q.size(); ++i) { const Strand &a = q[(i + q.size() - 1) % q.size()], &b = q[i]; bool goes = on(a, b); if (!goes && round(a) && a.rev == b.rev && fwx::oneCurve(a.c, b.c)) goes = std::fabs(std::remainder(a.rev ? a.t0 - b.t1 : a.t1 - b.t0, TWO_PI)) <= 1e-9; if (!goes) { s = i; break; } } std::rotate(q.begin(), q.begin() + (long long)s, q.end()); }
  Path r; for (Strand s : q) { if (!r.empty()) { Strand& l = r.back(); if (round(l) && l.rev == s.rev && fwx::oneCurve(l.c, s.c)) { const double k = TWO_PI * std::round(((l.rev ? l.t0 : l.t1) - (s.rev ? s.t1 : s.t0)) / TWO_PI); s.t0 += k; s.t1 += k; } if (on(l, s) && (!round(l) || l.t1 - l.t0 + s.t1 - s.t0 <= TWO_PI * (1 + 1e-9))) { if (l.rev) l.t0 = s.t0; else l.t1 = s.t1; if (round(l) && l.t1 - l.t0 > TWO_PI) l.t1 = l.t0 + TWO_PI; continue; } } r.push_back(s); } return r; }

inline std::vector<Path> cellOutline(const WireMap& m, const std::vector<int>& chosen, bool combine = true) {
  if (chosen.empty()) throw FastError("input", "no area is chosen"); for (int c : chosen) if (c < 0 || c >= (int)m.cell.size()) throw FastError("input", "no such area"); std::vector<Path> r; if (!combine) { for (int c : chosen) for (const auto& b : m.cell[(size_t)c].border) r.push_back(tidyWire(fwx::borderOf(m, b))); return r; }
  std::vector<char> in(m.cell.size() + 1, 0); for (int c : chosen) in[(size_t)c] = 1; auto edge = [&](int h) { const int a = m.side[(size_t)h], b = m.side[(size_t)(h ^ 1)]; return a >= 0 && in[(size_t)a] && !(b >= 0 && in[(size_t)b]); }; std::vector<char> seen(m.side.size(), 0);
  for (size_t h = 0; h < m.side.size(); ++h) { if (seen[h] || !edge((int)h)) continue; std::vector<int> b; int x = (int)h; while (!seen[(size_t)x]) { seen[(size_t)x] = 1; b.push_back(x); const WirePiece& p = m.piece[(size_t)x / 2]; const auto& l = m.round[(size_t)(x % 2 ? p.a : p.b)]; size_t i = 0; while (l[i] != (x ^ 1)) ++i; size_t k = 1; while (k <= l.size() && !edge(l[(i + l.size() - k % l.size()) % l.size()])) ++k; if (k > l.size()) throw FastError("check", "an outline that does not close"); x = l[(i + l.size() - k % l.size()) % l.size()]; } r.push_back(tidyWire(fwx::borderOf(m, b))); }
  return r; }

inline std::vector<Path> cellRest(const WireMap& m, const std::vector<int>& used, bool combine = true) {
  std::vector<char> in(m.cell.size(), 0); for (int c : used) in[(size_t)c] = 1; std::vector<Path> r; for (size_t i = 0; i < m.path.size(); ++i) { const Path& p = m.path[i]; std::vector<const WirePiece*> l; std::vector<char> gone; for (size_t k = 0; k < m.piece.size(); ++k) if (m.piece[k].path == (int)i) { const size_t z = m.piece[k].on < 0 ? k : (size_t)m.piece[k].on; const int a = m.side[2 * z], b = m.side[2 * z + 1]; const bool x = a >= 0 && in[(size_t)a], y = b >= 0 && in[(size_t)b]; l.push_back(&m.piece[k]); gone.push_back(combine ? x != y : x || y); }
    std::vector<double> cut, away; bool any = false, every = true; for (size_t k = 0; k < l.size(); ++k) { cut.push_back(l[k]->u0); cut.push_back(l[k]->u1); if (gone[k]) { any = true; away.push_back(0.5 * (l[k]->u0 + l[k]->u1)); } else every = false; } if (!any) { r.push_back(p); continue; } if (every) continue; for (Path& q : trimWire(p, cut, away)) r.push_back(std::move(q)); } return r; }

}  // namespace fb
