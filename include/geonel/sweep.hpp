// fast/fb_sweep.hpp — a section moved along one rail or between two (Rhino: Sweep1, Sweep2).
//
//   Solid fastSweep1(rail, section, options, &report)            Solid fastSweep2(railA, railB, section, options, &report)
//
// Paths are curves of the fast B-rep one after the other (lines, arcs, splines; corners are allowed), the section where it stands in
// space: it need not touch the rail of a sweep1; that of a sweep2 has to reach from one rail to the other. A closed flat section gives a
// solid (caps at the ends of an open rail), an open one a sheet: a Solid with edges of one face, as fastSplit takes it.
//
// How. The section is carried by an affine map M(v) = (o, x, y, z), and a B-spline curve under an affine map is that of its mapped control
// points. So only M is fitted along the rail (cubic pieces, value and derivative), never the surface: the work does not grow with the
// section, along the section the surface is exact, and caps, walls and edges are made of the same points: they meet to the last digit however coarse the fit.
//   sweep1   x, y without turning about the rail (double reflection; Wang, Juettler, Zheng, Liu 2008), or square to `up`. A closed rail: what is
//            missing after once round is spread over the length. `twist`: that many radians from end to end
//   sweep2   x from rail to rail, y square to it and to the middle of the two directions; the height goes with the width unless keepHeight.
//            The rails are run at the same share of their lengths, from corner to corner where they have as many corners. Where they meet: a pole
//   corner   the section in the plane that halves the angle, the same for both sides. Between straight pieces that is the mitre exactly; a bent piece
//            goes over into it within a few widths of the section
//   exact    a straight piece is ruled, a piece round an axis rational: planes, cylinders, cones, spheres, rings come out as such
// Refused rather than returned wrong (FastError::kind): input; radius: the rail bends more than the section allows (it would fold); corner: it turns
// back too sharply; cross: the sweep, or the section, runs through itself; rails: they do not lead the section; budget; check.
#pragma once
#include "fb_outline.hpp"

namespace fb {

namespace fsweep { struct Drawn { struct One { double la, lb, ua, ub; bool line; }; std::vector<One> on; }; }  // how far from every corner a sweep was drawn over to the mitre

struct SweepOptions { double tol = 0; double twist = 0; P3 up{}; bool keepHeight = false, asGiven = false, cross = true, check = true, plain = false; fsweep::Drawn* drawn = nullptr; };  // tol 0: 1e-5 of the size: how far the surface may be from the true sweep. asGiven: rail b is not turned round to run along rail a. cross, check: look for a sweep through itself, and at the solid. plain: the section was looked at (plainSection). drawn: for what is hollow, the outside first and then its holes with the same (empty) one: they are drawn over to the mitres alike, or the wall between them would grow thin there
struct SweepReport { int pieces = 0, exact = 0, spans = 0, corners = 0; double off = 0, miss = 0, closing = 0; bool sheet = false, closed = false; };  // off: the largest distance measured. miss: how far the section stands off the rails (sweep2). closing: the turn spread over a closed rail

namespace fsweep {

// a flat sheet that lies over itself: no part of it pierces another, but its border crosses itself
inline bool liesOver(const Solid& S) {
  std::vector<int> used(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++used[(size_t)h.e]; std::vector<std::vector<P3>> l; std::vector<P3> all; Box b;
  // (uneven places, so that two parts that are alike do not cross exactly at a place looked at)
  for (size_t e = 0; e < S.e.size(); ++e) { const Edge& d = S.e[e]; const int n = d.c.kind == Curve::Line ? 1 : d.c.kind == Curve::BSpline ? (d.c.k.deg == 1 && d.c.k.count() == 2 ? 1 : 17 * std::max(1, d.c.k.count() - d.c.k.deg)) : 127; std::vector<P3> p; for (int i = 0; i <= n; ++i) { p.push_back(d.c.eval(d.t0 + (d.t1 - d.t0) * i / n)); b.add(p.back()); } all.insert(all.end(), p.begin(), p.end()); if (used[e] == 1) l.push_back(std::move(p)); }
  if (all.empty()) return false; const double size = b.size(), eps = 1e-7 * size; P3 far, nn; for (const P3& q : all) if (norm(q - all[0]) > norm(far)) far = q - all[0]; for (const P3& q : all) { const P3 c = cross(far, q - all[0]); if (norm(c) > norm(nn)) nn = c; } if (!(norm(nn) > 1e-12 * size * size)) return false; nn = unit(nn); for (const P3& q : all) if (std::fabs(dot(q - all[0], nn)) > eps) return false;
  const P3 x = unit(far), y = cross(nn, x); struct Seg { double a[2], b[2]; }; std::vector<Seg> g; std::vector<Box> bx; for (const auto& p : l) for (size_t i = 0; i + 1 < p.size(); ++i) { const P3 u = p[i] - all[0], v = p[i + 1] - all[0]; if (!(dist(u, v) > 1e-9 * size)) continue; g.push_back({{dot(u, x), dot(u, y)}, {dot(v, x), dot(v, y)}}); Box q; q.add({g.back().a[0], g.back().a[1], 0}); q.add({g.back().b[0], g.back().b[1], 0}); bx.push_back(q); }
  auto side = [&](const Seg& s, const double* q) { const double u = s.b[0] - s.a[0], v = s.b[1] - s.a[1], d = (u * (q[1] - s.a[1]) - v * (q[0] - s.a[0])) / std::hypot(u, v); return d > eps ? 1 : d < -eps ? -1 : 0; };
  Bvh T; T.build(bx); bool over = false; for (size_t i = 0; i < g.size() && !over; ++i) T.query(bx[i], [&](int j) { const Seg &s = g[i], &t = g[(size_t)j]; if (j > (int)i && side(s, t.a) * side(s, t.b) < 0 && side(t, s.a) * side(t, s.b) < 0) over = true; }); return over; }

struct Joint { size_t j; double v0, v1; };                                                  // one smooth stretch: which piece of the sweep, from where to where

// ---- the map along the rails, before the corners are seen to
struct Mover { double len = 0; bool closed = false; std::vector<double> brk; virtual ~Mover() {} virtual Map at(size_t j, double v) const = 0; virtual bool bent(size_t j) const = 0; virtual const Strand* round(size_t j) const = 0; virtual void spots(size_t j, std::vector<double>& v) const = 0; };  // spots: where the rail may bend most, the knots among them

struct One : Mover {
  Rail R; P3 up; double rate = 0, closing = 0; struct Node { double s; P3 p, T, U; }; std::vector<std::vector<Node>> N;
  static P3 carry(const Node& a, const P3& p, const P3& T) { const P3 d = p - a.p; const double c = dot(d, d); if (!(c > 0)) { const P3 u = a.U - T * dot(a.U, T); return unit(u); } const P3 u = a.U - d * (2 * dot(d, a.U) / c), t = a.T - d * (2 * dot(d, a.T) / c), e = T - t; const double k = dot(e, e); const P3 r = k > 0 ? u - e * (2 * dot(e, u) / k) : u; return unit(r - T * dot(r, T)); }
  static P3 turned(const P3& u, const P3& a, const P3& b) { const P3 x = cross(a, b); const double c = dot(a, b); if (c < -0.999999) return u; return u * c + cross(x, u) + x * (dot(x, u) / (1 + c)); }
  One(const Clean& c, const SweepOptions& o) : R(c), up(o.up) {
    len = R.len; closed = R.closed; brk.push_back(0); for (const auto& p : R.piece) brk.push_back(p.s1); if (norm(up) > 0) { up = unit(up); return; }
    P3 T, U; for (size_t j = 0; j < R.piece.size(); ++j) { std::vector<Node> n; const auto& P = R.piece[j]; for (size_t k = P.c0; k <= P.c1; ++k) { const double s = k < P.c1 ? R.cell[k].s0 : P.s1; const Rail::At a = R.at(j, s); Node x{s, a.p, a.T, {}}; if (k == P.c0) { if (!j) { const P3 e = std::fabs(a.T.z) < 0.9 ? P3{0, 0, 1} : P3{0, 1, 0}; x.U = unit(cross(e, a.T)); } else x.U = unit(turned(U, T, a.T)); } else x.U = carry(n.back(), a.p, a.T); n.push_back(x); } T = n.back().T; U = n.back().U; N.push_back(std::move(n)); }
    if (closed) { const P3 T0 = N[0][0].T, V0 = cross(T0, N[0][0].U), W = turned(U, T, T0); closing = std::atan2(dot(W, V0), dot(W, N[0][0].U)); const double full = o.twist; rate = (std::remainder(full, TWO_PI) != 0 && std::fabs(std::remainder(full, TWO_PI)) > 1e-9 ? throw FastError("input", "a closed rail: the twist has to be whole turns") : full - closing) / len; if (std::fabs(rate) * len < 1e-9) rate = 0; } else rate = o.twist / len; }
  bool bent(size_t j) const override { return R.piece[j].s.c.kind != Curve::Line; }
  const Strand* round(size_t j) const override { return R.piece[j].s.c.kind == Curve::Circle && rate == 0 ? &R.piece[j].s : nullptr; }
  void spots(size_t j, std::vector<double>& v) const override { for (size_t i = R.piece[j].c0; i < R.piece[j].c1; ++i) { v.push_back(R.cell[i].s0); v.push_back(0.5 * (R.cell[i].s0 + R.cell[i].s1)); } }
  Map at(size_t j, double v) const override {
    const Rail::At a = R.at(j, v); Map r; r.m.o = a.p; r.d.o = a.d; r.m.z = a.T; r.d.z = a.K; P3 U, dU;
    if (norm(up) > 0) { const P3 g = up - a.T * dot(up, a.T), dg = (a.K * dot(up, a.T) + a.T * dot(up, a.K)) * -1; const double l = norm(g); if (!(l > 1e-3)) throw FastError("rails", "the rail runs along the upward direction"); const P3 y = g * (1 / l), dy = (dg - y * dot(y, dg)) * (1 / l); r.m.y = y; r.d.y = dy; r.m.x = cross(y, a.T); r.d.x = cross(dy, a.T) + cross(y, a.K); return r; }
    const auto& n = N[j]; size_t k = 0; { size_t lo = 0, hi = n.size() - 1; while (lo < hi) { const size_t m = (lo + hi + 1) / 2; if (n[m].s <= v) lo = m; else hi = m - 1; } k = lo; } U = n[k].s == v ? n[k].U : carry(n[k], a.p, a.T); dU = a.T * -dot(a.K, U); const P3 V = cross(a.T, U), dV = a.T * -dot(a.K, V); const double f = rate * v, c = std::cos(f), s = std::sin(f);
    r.m.x = U * c + V * s; r.m.y = V * c - U * s; r.d.x = dU * c + dV * s + r.m.y * rate; r.d.y = dV * c - dU * s - r.m.x * rate; return r; } };

struct Two : Mover {
  Rail A, B; bool keep; double w0 = 1; std::vector<std::array<double, 3>> k;  // k: v, where on a, where on b
  static std::vector<double> corners(const Rail& R) { std::vector<double> c{0}; for (size_t j = 1; j < R.piece.size(); ++j) if (angle(way(R.piece[j - 1].s, true), way(R.piece[j].s, false)) > CORNER) c.push_back(R.piece[j].s0); c.push_back(R.len); return c; }
  Two(const Clean& a, const Clean& b, const SweepOptions& o) : A(a), B(b), keep(o.keepHeight) {
    closed = A.closed && B.closed; len = 0.5 * (A.len + B.len); std::vector<double> ca = corners(A), cb = corners(B); if (ca.size() != cb.size()) { ca = {0, A.len}; cb = {0, B.len}; }
    // every place where one of them changes, once
    std::vector<std::array<double, 3>> z; double run = 0; for (size_t i = 0; i + 1 < ca.size(); ++i) { const double la = ca[i + 1] - ca[i], lb = cb[i + 1] - cb[i], l = 0.5 * (la + lb); std::vector<double> f; for (const auto& p : A.piece) if (p.s0 > ca[i] + 1e-7 * A.len && p.s0 < ca[i + 1] - 1e-7 * A.len) f.push_back((p.s0 - ca[i]) / la); for (const auto& p : B.piece) if (p.s0 > cb[i] + 1e-7 * B.len && p.s0 < cb[i + 1] - 1e-7 * B.len) f.push_back((p.s0 - cb[i]) / lb); std::sort(f.begin(), f.end()); z.push_back({run, ca[i], cb[i]}); for (double x : f) if (run + x * l > z.back()[0] + 1e-7 * len) z.push_back({run + x * l, ca[i] + x * la, cb[i] + x * lb}); run += l; }
    z.push_back({run, A.len, B.len}); len = run; k = z; for (const auto& x : k) brk.push_back(x[0]);
    auto snap = [](const Rail& R, double& s) { for (const auto& p : R.piece) if (std::fabs(p.s0 - s) <= 2e-7 * R.len) s = p.s0; }; for (auto& x : k) { snap(A, x[1]); snap(B, x[2]); } }
  size_t on(const Rail& R, double a, double b) const { return R.pieceAt(0.5 * (a + b)); }
  bool bent(size_t j) const override { return A.piece[on(A, k[j][1], k[j + 1][1])].s.c.kind != Curve::Line || B.piece[on(B, k[j][2], k[j + 1][2])].s.c.kind != Curve::Line; }
  const Strand* round(size_t j) const override { const Strand &a = A.piece[on(A, k[j][1], k[j + 1][1])].s, &b = B.piece[on(B, k[j][2], k[j + 1][2])].s; return a.c.kind == Curve::Circle && b.c.kind == Curve::Circle ? &a : nullptr; }
  void spots(size_t j, std::vector<double>& v) const override { const auto &p = k[j], &q = k[j + 1]; for (int s = 1; s < 3; ++s) { const Rail& R = s == 1 ? A : B; const size_t z = s; for (const auto& c : R.cell) if (c.s1 > p[z] && c.s0 < q[z]) for (double x : {c.s0, 0.5 * (c.s0 + c.s1)}) if (x > p[z] && x < q[z]) v.push_back(p[0] + (x - p[z]) / (q[z] - p[z]) * (q[0] - p[0])); } }
  Map at(size_t j, double v) const override {
    const auto &p = k[j], &q = k[j + 1]; const double h = q[0] - p[0], f = (v - p[0]) / h, ra = (q[1] - p[1]) / h, rb = (q[2] - p[2]) / h; const Rail::At a = A.at(on(A, p[1], q[1]), p[1] + f * (q[1] - p[1])), b = B.at(on(B, p[2], q[2]), p[2] + f * (q[2] - p[2]));
    Map r; r.m.o = a.p; r.d.o = a.d * ra; const P3 D = b.p - a.p, dD = b.d * rb - a.d * ra; const double w = norm(D); P3 x, dx; if (w > 1e-9 * len) { x = D * (1 / w); dx = (dD - x * dot(x, dD)) * (1 / w); } else { const double l = norm(dD), sg = f < 0.5 ? 1 : -1; if (!(l > 1e-6)) throw FastError("rails", "the rails run together"); const P3 e = dD * (1 / l), g = (b.dd * (rb * rb) - a.dd * (ra * ra)) * 0.5; x = e * sg; dx = (g - e * dot(e, g)) * (sg / l); }
    const P3 s = a.T + b.T, ds = a.K * ra + b.K * rb; const double xs = dot(x, s); const P3 g = s - x * xs, dg = ds - dx * xs - x * (dot(dx, s) + dot(x, ds)); const double l = norm(g); if (!(l > 0.05)) throw FastError("rails", "the rails run apart, or towards one another: no direction leads the section"); const P3 t = g * (1 / l), dt = (dg - t * dot(t, dg)) * (1 / l), y = cross(t, x), dy = cross(dt, x) + cross(t, dx);
    const double c = keep ? w0 : w, dc = keep ? 0 : dot(x, dD); r.m.x = D; r.d.x = dD; r.m.y = y * c; r.d.y = dy * c + y * dc; r.m.z = t * c; r.d.z = dt * c + t * dc; return r; } };

struct Row { Aff m; double w = 1; };
struct Rows { Knots k; std::vector<Row> r; int kind = 0; P3 o, a; double turn = 0; int spans = 1; };  // kind: 0 fitted, 1 straight, 2 round the axis (o, a) by `turn`

inline bool segTri(const P3& p, const P3& q, const P3& a, const P3& b, const P3& c) { const P3 d = q - p, e = b - a, f = c - a, h = cross(d, f); const double D = dot(e, h); if (std::fabs(D) < 1e-300) return false; const P3 s = p - a; const double u = dot(s, h) / D; if (!(u >= 0 && u <= 1)) return false; const P3 g = cross(s, e); const double v = dot(d, g) / D; if (!(v >= 0 && u + v <= 1)) return false; const double t = dot(f, g) / D; return t >= 0 && t <= 1; }

// where two stretches meet at a corner, the map there lies in the mitre plane, half way between that of the one and that of the other
inline Aff mitre(const Aff& a, const Aff& c) { const P3 ta = unit(a.z), tc = unit(c.z), g = unit(ta + tc); auto on = [&](const P3& x, const P3& t) { return x - t * (dot(g, x) / dot(g, t)); }; Aff s; s.o = (a.o + c.o) * 0.5; s.x = (on(a.x, ta) + on(c.x, tc)) * 0.5; s.y = (on(a.y, ta) + on(c.y, tc)) * 0.5; s.z = g * (0.5 * (norm(a.z) + norm(c.z))); return s; }

struct Sweeper {
  Mover& M; const SweepOptions& opt; SweepReport& rep; double tol = 0, size = 0, stand = -1; Clean sec; std::vector<fin::Spline> crv; std::vector<P3> corner;  // corner: the ends of the curves of the section, in its own coordinates. stand: where the one section stands
  std::vector<P3> line, hull; std::vector<int> part; P3 e1, e2, mid; bool flat = false, straight = false; std::vector<Aff> st; std::vector<Rows> rows; std::vector<char> pole;
  Sweeper(Mover& m, const SweepOptions& o, SweepReport& r) : M(m), opt(o), rep(r) {}

  size_t stretches() const { return M.brk.size() - 1; }
  size_t stations() const { return M.closed ? stretches() : stretches() + 1; }

  // the section in the coordinates of M0: its curves, a polyline of it, whether it is flat, its hull
  void take(const Clean& c, const Aff& M0) {
    sec = c; const double xx = dot(M0.x, M0.x), yy = dot(M0.y, M0.y), zz = dot(M0.z, M0.z); auto local = [&](const P3& p) { const P3 d = p - M0.o; return P3{dot(d, M0.x) / xx, dot(d, M0.y) / yy, dot(d, M0.z) / zz}; };
    if (sec.closed && sec.p.size() == 1 && angle(way(sec.p[0], true), way(sec.p[0], false)) > CORNER) { Strand a = sec.p[0], b = a; const double m = 0.5 * (a.t0 + a.t1); a.t1 = b.t0 = m; if (a.rev) std::swap(a, b); sec.p = {a, b}; }
    if (sec.closed) turnRight(M0);
    for (const Strand& s : sec.p) { fin::Spline q = splineOf(s); for (P3& p : q.cp) p = local(p); crv.push_back(q); } const size_t n = crv.size(); for (size_t i = 0; i < n; ++i) { corner.push_back(crv[i].cp.front()); crv[i].cp.back() = i + 1 < n ? crv[i + 1].cp.front() : sec.closed ? crv[0].cp.front() : crv[i].cp.back(); } if (!sec.closed) corner.push_back(crv.back().cp.back());
    for (size_t i = 0; i < n; ++i) { const fin::Spline& q = crv[i]; Curve g; g.kind = Curve::BSpline; g.k = q.k; g.cp = q.cp; g.w = q.w; const int m = q.k.deg == 1 ? 1 : q.w.empty() ? 2 * q.k.deg : 6; for (int a = q.k.deg; a < q.k.count(); ++a) { const double u = q.k.t[(size_t)a], w = q.k.t[(size_t)a + 1] - u; if (w > 0) for (int h = 0; h < m; ++h) { line.push_back(g.eval(u + w * h / m)); part.push_back((int)i); } } } if (!sec.closed) { line.push_back(corner.back()); part.push_back((int)n); }
    Box b; for (const P3& p : line) b.add(p); mid = {}; for (const P3& p : line) mid = mid + p * (1.0 / (double)line.size()); P3 far; for (const P3& p : line) if (norm(p - mid) > norm(far)) far = p - mid; e1 = unit(far); P3 nn; double most = 0; for (const P3& p : line) { const P3 x = cross(e1, p - mid); if (norm(x) > most) { most = norm(x); nn = x; } }
    if (most <= 1e-7 * b.size()) { flat = false; straight = true; hull = line; if (sec.closed) throw FastError("input", "the section has no area"); return; } nn = unit(nn); if (nn.z < 0) nn = nn * -1; e2 = cross(nn, e1); double off = 0; for (const fin::Spline& q : crv) for (const P3& p : q.cp) off = std::max(off, std::fabs(dot(p - mid, nn))); flat = off <= 1e-7 * b.size(); if (!flat) { if (sec.closed) throw FastError("input", "a closed section has to be flat"); hull = line; return; }
    // the hull in the plane (e1, e2)
    std::vector<std::pair<double, double>> q; for (const P3& p : line) q.push_back({dot(p - mid, e1), dot(p - mid, e2)}); std::vector<size_t> o(q.size()); for (size_t i = 0; i < o.size(); ++i) o[i] = i; std::sort(o.begin(), o.end(), [&](size_t i, size_t j) { return q[i] < q[j]; }); auto t = [&](size_t a, size_t c, size_t d) { return (q[c].first - q[a].first) * (q[d].second - q[a].second) - (q[c].second - q[a].second) * (q[d].first - q[a].first); }; std::vector<size_t> h; for (int s = 0; s < 2; ++s) { const size_t k0 = h.size(); for (size_t i : o) { while (h.size() >= k0 + 2 && t(h[h.size() - 2], h.back(), i) <= 0) h.pop_back(); h.push_back(i); } h.pop_back(); std::reverse(o.begin(), o.end()); } for (size_t i : h) hull.push_back(line[i]);
    if (sec.closed) crossesItself(q); }
  // counterclockwise seen against the way of the rail
  void turnRight(const Aff& M0) { std::vector<P3> l; for (const Strand& s : sec.p) for (int i = 0; i < 24; ++i) { const double f = i / 24.0; l.push_back(s.c.eval(s.rev ? s.t1 - f * (s.t1 - s.t0) : s.t0 + f * (s.t1 - s.t0))); } P3 a; for (size_t i = 0; i < l.size(); ++i) a = a + cross(l[i] - l[0], l[(i + 1) % l.size()] - l[0]); double s = 0; for (const P3& p : l) s = std::max(s, dist(p, l[0])); if (!(norm(a) > 1e-7 * s * s)) throw FastError("input", "the section has no area"); const double c = dot(unit(a), unit(M0.z)); if (std::fabs(c) < 0.02) throw FastError("rails", "the section lies along the rail"); if (c < 0) { std::reverse(sec.p.begin(), sec.p.end()); for (Strand& x : sec.p) x.rev = !x.rev; } }
  void crossesItself(const std::vector<std::pair<double, double>>& q) const { const size_t n = q.size(); auto t = [&](size_t a, size_t c, size_t d) { return (q[c].first - q[a].first) * (q[d].second - q[a].second) - (q[c].second - q[a].second) * (q[d].first - q[a].first); }; std::vector<size_t> o(n); auto lo = [&](size_t i) { return std::min(q[i].first, q[(i + 1) % n].first); }; auto hi = [&](size_t i) { return std::max(q[i].first, q[(i + 1) % n].first); }; for (size_t i = 0; i < n; ++i) o[i] = i; std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return lo(a) < lo(b); });
    for (size_t x = 0; x < n; ++x) for (size_t y = x + 1; y < n && lo(o[y]) <= hi(o[x]); ++y) { const size_t i = o[x], j = o[y], a = (i + 1) % n, b = (j + 1) % n; if (i == b || j == a) continue; const double p1 = t(i, a, j), p2 = t(i, a, b), p3 = t(j, b, i), p4 = t(j, b, a); if ((p1 > 0) != (p2 > 0) && (p3 > 0) != (p4 > 0)) throw FastError("cross", "the section crosses itself"); } }

  // ---- where stretches meet: one map for both sides
  void join() {
    const size_t n = stretches(), m = stations(); st.resize(n + 1); pole.assign(n + 1, 0); size = 0; Box b;
    for (size_t j = 0; j <= n; ++j) { if (j == n && M.closed) { st[n] = st[0]; pole[n] = pole[0]; break; } const bool in = j < m && (M.closed || (j > 0 && j < n)); if (!in) { st[j] = M.at(j ? n - 1 : 0, M.brk[j]).m; }
      else { const Aff a = M.at(j ? j - 1 : n - 1, j ? M.brk[j] : M.brk[n]).m, c = M.at(j, M.brk[j]).m; const P3 ta = unit(a.z), tc = unit(c.z); const double w = angle(ta, tc); if (w <= CORNER) st[j] = c; else { if (w > 2.7) throw FastError("corner", "the rail turns back on itself at a corner"); ++rep.corners; st[j] = mitre(a, c); } }
      for (const P3& p : hull) b.add(st[j].at(p)); double w = 0; for (const P3& p : hull) w = std::max(w, norm(st[j].dir(p - hull[0]))); pole[j] = w <= 1e-9 * M.len; }
    size = std::max(b.size(), M.len / 4); if (opt.tol > 0) tol = opt.tol; else tol = 1e-5 * size;
    for (size_t j = 0; j <= n; ++j) if (pole[j]) { if (j && j < n) throw FastError("rails", "the rails meet on the way"); const P3 p = st[j].at(hull[0]); st[j] = Aff(); st[j].o = p; } }

  // the map on a stretch, drawn over to the joints at its ends
  struct Blend { Aff a, b; bool ga = false, gb = false, line = true; double v0 = 0, v1 = 0, la = 0, lb = 0, ua = -1, ub = -1; };  // ua, ub: not below 0: up to that share of la (lb) evenly, then slower and slower: for little room
  Map at(size_t j, double v, const Blend& B) const {
    Map r = M.at(j, v); auto add = [&](const Aff& d, double k, double dk) { r.m = r.m + d * k; r.d = r.d + d * dk; }; const double h = B.v1 - B.v0; if (B.line) { if (B.ga) add(B.a, (B.v1 - v) / h, -1 / h); if (B.gb) add(B.b, (v - B.v0) / h, 1 / h); return r; }
    auto s = [](double x, double l, double e, double& k, double& d) { const double u = std::min(1.0, x / l); if (e >= 0) { const double m = 2 / (1 + e); if (u <= e) { k = 1 - m * u; d = -m / l; } else { k = m * (1 - u) * (1 - u) / (2 * (1 - e)); d = -m * (1 - u) / ((1 - e) * l); } return; } k = 1 - u * u * (3 - 2 * u); d = -6 * u * (1 - u) / l; }; double k, d; if (B.ga) { s(v - B.v0, B.la, B.ua, k, d); add(B.a, k, d); } if (B.gb) { s(B.v1 - v, B.lb, B.ub, k, d); add(B.b, k, -d); } return r; }
  // what draws the sheet over to a mitre has to be over where a section stands. e: the mitre is at the end of the stretch (else at its beginning), v: where the section stands.
  // share: how much of its way from the mitre to the section a point is drawn back. From 1 on the section itself stands across the mitre
  double share(const Blend& B, bool e, const Aff& mv, const Aff& mc, const P3& p) const { const P3 T = unit(mv.z) * (e ? -1 : 1); const double way = dot(mv.at(p) - mc.at(p), T), s = dot((e ? B.b : B.a).at(p), T); return s <= 0 ? 0 : way > 0 ? s / way : 1e9; }
  static void within(Blend& B, bool e, double l, double most) { (e ? B.lb : B.la) = l; (e ? B.ub : B.ua) = most > 0.4 ? 2 / std::min(2.0, 0.5 * (1 + 1 / std::min(most, MOST))) - 1 : -1; }
  static constexpr double MOST = 0.999;
  // as the outside was drawn; or this is the outside, and it is kept for the holes
  bool likeOutside(size_t j, Blend& B) const { if (!opt.drawn || opt.drawn->on.size() != stretches()) return false; const Drawn::One& q = opt.drawn->on[j]; B.la = q.la; B.lb = q.lb; B.ua = q.ua; B.ub = q.ub; B.line = q.line; return true; }
  double apart(const Aff& d) const { double w = 0; for (const P3& p : hull) w = std::max(w, norm(d.at(p))); return w; }

  // does the section go forward everywhere: the velocity of every point of it against its plane
  void forward(const Map& q) const {
    double lo = 1e300, hi = 0; if (flat) { P3 n = cross(q.m.dir(e1), q.m.dir(e2)); const double l = norm(n); if (!(l > 0)) return; n = n * (1 / l); for (const P3& p : hull) { const P3 v = q.d.at(p); lo = std::min(lo, dot(v, n)); hi = std::max(hi, norm(v)); } }
    else { const P3 n = unit(q.m.z);
      // (a straight section may slide along itself, and that would hide that a part of it goes back across itself: between the two, a place of it stands still)
      if (straight) { const P3 e = unit(q.m.dir(e1)); double a = 1e300, b = -1e300, top = 0; P3 va, vb; for (const P3& p : line) { const double h = dot(q.m.dir(p), e); P3 v = q.d.at(p); top = std::max(top, norm(v)); v = v - e * dot(v, e); if (h < a) { a = h; va = v; } if (h > b) { b = h; vb = v; } } const P3 d = vb - va; const double dd = dot(d, d), t = dd > 0 ? std::min(1.0, std::max(0.0, -dot(va, d) / dd)) : 0; if (top > 0 && std::max(norm(va), norm(vb)) <= 1e-9 * top) throw FastError("along", "the section runs along the rail: a sweep of no width"); if (!(norm(va + d * t) > 1e-3 * top)) throw FastError("radius", "the rail bends more than the width of the section allows: the sweep would fold over"); }
      for (const P3& p : hull) { const P3 v = q.d.at(p); lo = std::min(lo, dot(v, n)); hi = std::max(hi, norm(v)); } } if (!(lo > 1e-3 * hi)) throw FastError("radius", "the rail bends more than the width of the section allows: the sweep would fold over"); }

  void fit() {
    std::vector<Drawn::One> kept; const size_t n = stretches(); double wide = 0; for (const P3& p : hull) wide = std::max(wide, norm(st[0].dir(p))); for (size_t j = 0; j < n; ++j) {
      Blend B; B.v0 = M.brk[j]; B.v1 = M.brk[j + 1]; const double L = B.v1 - B.v0; B.line = !M.bent(j); B.a = st[j] - M.at(j, B.v0).m; B.b = st[j + 1] - M.at(j, B.v1).m; if (pole[j]) B.a = Aff(); if (pole[j + 1]) B.b = Aff(); const double da = apart(B.a), db = apart(B.b); B.ga = da > 1e-11 * size; B.gb = db > 1e-11 * size; B.la = std::min(L, 4 * da + wide); B.lb = std::min(L, 4 * db + wide);
      // (a section across the mitre stays as it is: what is swept is cut there)
      if (!likeOutside(j, B) && !B.line && stand > B.v0 && stand < B.v1) for (int e = 0; e < 2; ++e) if (e ? B.gb : B.ga) { const double l = std::fabs(stand - (e ? B.v1 : B.v0)); if (l >= (e ? B.lb : B.la) || !(l > 1e-7 * M.len)) continue; const Aff mv = M.at(j, stand).m, mc = M.at(j, e ? B.v1 : B.v0).m; double most = 0; for (const P3& p : line) most = std::max(most, share(B, e != 0, mv, mc, p)); if (most <= MOST) within(B, e != 0, l, most); }
      kept.push_back({B.la, B.lb, B.ua, B.ub, B.line}); Rows R; auto map = [&](double v) { return at(j, v, B); };
      // straight, or round an axis: exactly
      { double off = 0; for (double f : {0.21, 0.5, 0.83}) off = std::max(off, apart(map(B.v0 + f * L).m - (st[j] * (1 - f) + st[j + 1] * f))); if (off <= 1e-10 * size) { R.kind = 1; R.k.deg = 1; R.k.t = {0, 0, 1, 1}; R.r = {{st[j], 1}, {st[j + 1], 1}}; Map q; q.d = st[j + 1] - st[j]; for (double f : {0.0, 0.5, 1.0}) { q.m = st[j] * (1 - f) + st[j + 1] * f; if (!(pole[j] && f == 0) && !(pole[j + 1] && f == 1)) forward(q); } ++rep.exact; rows.push_back(R); continue; } }
      if (const Strand* s = M.round(j)) { const P3 a = s->c.f.z * (s->rev ? -1 : 1), o = s->c.f.o; const double all = roundBy(j, B, a, o); if (all > 0) { ring(j, a, o, all, R); for (double f : {0.0, 0.37, 0.71}) forward(map(B.v0 + f * L)); ++rep.exact; rows.push_back(R); continue; } }
      // cubic pieces, each as long as the one before says
      std::vector<double> br{B.v0}; if (!B.line) { if (B.ga && B.la < L) br.push_back(B.v0 + B.la); if (B.gb && B.lb < L) br.push_back(B.v1 - B.lb); if (B.ga && B.ua > 0) br.push_back(B.v0 + B.ua * B.la); if (B.gb && B.ub > 0) br.push_back(B.v1 - B.ub * B.lb); } br.push_back(B.v1); std::sort(br.begin(), br.end()); std::vector<double> v{B.v0}; std::vector<Map> m{map(B.v0)}; m[0].m = st[j]; double h = std::min(L, 0.5 * wide + 0.05 * L);
      for (size_t k = 0; k + 1 < br.size(); ++k) { if (br[k + 1] - br[k] < 1e-9 * L) continue; const double end = br[k + 1]; while (v.back() < end) { const double a = v.back(), rest = end - a; double z = h >= rest * 0.999 ? rest : h > 0.5 * rest ? 0.5 * rest : h; Map q; double off = 0; for (int tries = 0;; ++tries) { if (tries > 40 || v.size() > 4000) throw FastError("budget", "a rail of too many pieces"); const double b = z == rest ? end : a + z; q = map(b); if (b == B.v1) q.m = st[j + 1]; const Map& p = m.back(); off = 0; for (double u : {0.5, 0.23, 0.77}) { const double w = 1 - u; const Aff c = p.m * (w * w * (1 + 2 * u)) + p.d * (w * w * u * z) + q.m * (u * u * (3 - 2 * u)) - q.d * (u * u * w * z); off = std::max(off, apart(map(a + u * z).m - c)); }
              if (off <= 0.5 * tol) break; z *= std::min(0.8, std::max(0.15, 0.85 * std::pow(0.5 * tol / off, 0.25))); if (z < 1e-7 * L) throw FastError("radius", "the rail bends without end at a point"); }
            v.push_back(z == rest ? end : a + z); m.push_back(q); rep.off = std::max(rep.off, off); h = z * std::min(3.0, 0.85 * std::pow(0.5 * tol / std::max(off, 1e-12 * tol), 0.25)); } }
      if (M.closed && n == 1) { m.back().m = m[0].m; m.back().d = m[0].d; }
      for (size_t i = 0; i < m.size(); ++i) { if (!(pole[j] && !i) && !(pole[j + 1] && i + 1 == m.size())) forward(m[i]); if (i + 1 < m.size()) forward(map(0.5 * (v[i] + v[i + 1]))); }
      { std::vector<double> z; M.spots(j, z); for (double x : z) if (x > B.v0 && x < B.v1) forward(map(x)); }
      R.k.deg = 3; R.k.t.assign(4, 0.0); for (size_t i = 1; i + 1 < v.size(); ++i) R.k.t.insert(R.k.t.end(), 2, (v[i] - B.v0) / L); R.k.t.insert(R.k.t.end(), 4, 1.0); R.r.push_back({m[0].m, 1}); for (size_t i = 0; i + 1 < v.size(); ++i) { const double z = (v[i + 1] - v[i]) / 3; R.r.push_back({m[i].m + m[i].d * z, 1}); R.r.push_back({m[i + 1].m - m[i + 1].d * z, 1}); } R.r.push_back({m.back().m, 1}); R.spans = (int)v.size() - 1; rep.spans += R.spans; rows.push_back(std::move(R)); } if (opt.drawn && opt.drawn->on.empty()) opt.drawn->on = kept; rep.pieces = (int)n; }

  static P3 spin(const P3& p, const P3& a, double f) { const double c = std::cos(f), s = std::sin(f); return p * c + cross(a, p) * s + a * (dot(a, p) * (1 - c)); }
  static Aff spin(const Aff& m, const P3& a, const P3& o, double f) { return {o + spin(m.o - o, a, f), spin(m.x, a, f), spin(m.y, a, f), spin(m.z, a, f)}; }
  double roundBy(size_t j, const Blend& B, const P3& a, const P3& o) const {  // by how much the stretch turns round the axis; 0: it is no such turn
    const Strand* s = M.round(j); const double L = B.v1 - B.v0, all = M.closed && stretches() == 1 ? TWO_PI : (s->t1 - s->t0) * L / roundLen(j); if (!(all > 0) || all > TWO_PI + 1e-9) return 0; for (double f : {0.29, 0.5, 0.81, 1.0}) if (apart((f == 1 ? st[j + 1] : at(j, B.v0 + f * L, B).m) - spin(st[j], a, o, f * all)) > 1e-9 * size) return 0; return all; }
  double roundLen(size_t j) const { const Strand* s = M.round(j); const double f = std::fabs(s->c.r) * (s->t1 - s->t0); if (const One* q = dynamic_cast<const One*>(&M)) { (void)q; return f; } const Two& t = static_cast<const Two&>(M); return f * (t.brk[j + 1] - t.brk[j]) / std::max(1e-300, t.k[j + 1][1] - t.k[j][1]); }
  void ring(size_t j, const P3& a, const P3& o, double all, Rows& R) const {
    const int n = std::max(1, (int)std::ceil(all / (0.5 * PI) - 1e-9)); const double h = all / (2 * n), w = std::cos(h); R.kind = 2; R.o = o; R.a = a; R.turn = all; R.spans = n; R.k.deg = 2; R.k.t = {0, 0, 0}; auto out = [&](const P3& p) { const P3 z = a * dot(a, p); return z + (p - z) * (1 / w); };
    for (int i = 0; i < n; ++i) { R.r.push_back({i ? spin(st[j], a, o, 2 * i * h) : st[j], 1}); const Aff m = spin(st[j], a, o, (2 * i + 1) * h); R.r.push_back({{o + out(m.o - o), out(m.x), out(m.y), out(m.z)}, w}); if (i) R.k.t.insert(R.k.t.end(), 2, (double)i / n); } R.r.push_back({st[j + 1], 1}); R.k.t.insert(R.k.t.end(), 3, 1.0); }

  // ---- does it run through itself: slices of it, those that no plane between them tells apart looked at closely
  void crosses() const {
    struct Slice { size_t j; double u; }; std::vector<Aff> m; for (size_t j = 0; j < rows.size(); ++j) { const Rows& R = rows[j]; std::vector<double> g; for (int i = R.k.deg; i < R.k.count(); ++i) { const double a = R.k.t[(size_t)i], b = R.k.t[(size_t)i + 1]; if (b > a) { const int q = R.kind == 1 ? 1 : 4; for (int h = 0; h < q; ++h) g.push_back(a + (b - a) * h / q); } } if (j + 1 == rows.size()) g.push_back(1); for (double u : g) { double B[3][26]; const int s = R.k.span(u); R.k.basis(s, u, B, false); Aff z{}; double w = 0; for (int i = 0; i <= R.k.deg; ++i) { const Row& r = R.r[(size_t)(s - R.k.deg + i)]; z = z + r.m * (B[0][i] * r.w); w += B[0][i] * r.w; } m.push_back(z * (1 / w)); } }
    const int n = (int)m.size() - 1; if (n < 3) return; std::vector<Box> bx((size_t)n); for (int i = 0; i < n; ++i) for (int k = 0; k < 2; ++k) for (const P3& p : hull) bx[(size_t)i].add(m[(size_t)(i + k)].at(p)); Bvh T; T.build(bx); struct Pl { P3 o, n; double back, front; }; std::vector<Pl> pl; for (int i = 0; i <= n; ++i) { Pl q; q.o = m[(size_t)i].at(mid); q.n = flat ? cross(m[(size_t)i].dir(e1), m[(size_t)i].dir(e2)) : m[(size_t)i].z; const double l = norm(q.n); q.n = l > 0 ? q.n * (1 / l) : P3(); auto reach = [&](int a, double sg) { double w = 1e300; if (a >= 0 && a <= n) for (const P3& p : hull) w = std::min(w, sg * dot(m[(size_t)a].at(p) - q.o, q.n)); return w; }; q.back = reach(i - 1, -1); q.front = reach(i + 1, 1); pl.push_back(q); }
    const double eps = 1e-9 * size; auto ahead = [&](const Pl& q, int s, double sg) { for (int k = 0; k < 2; ++k) for (const P3& p : hull) if (!(sg * dot(m[(size_t)(s + k)].at(p) - q.o, q.n) > eps)) return false; return true; }; const size_t np = line.size() - (sec.closed ? 0 : 1);
    for (int i = 0; i < n; ++i) T.query(bx[(size_t)i], [&](int j) { if (j <= i + 1 || (M.closed && i == 0 && j == n - 1)) return; const Pl &a = pl[(size_t)(i + 1)], &b = pl[(size_t)j]; if ((a.back > -eps && ahead(a, j, 1)) || (b.front > -eps && ahead(b, i, -1))) return; const Pl &c = pl[(size_t)i], &d = pl[(size_t)(j + 1)]; if ((c.front > -eps && ahead(c, j, -1)) || (d.back > -eps && ahead(d, i, 1))) return;
      struct Q { P3 a, b, c, d; Box x; }; auto quads = [&](int s) { std::vector<Q> v; for (size_t k = 0; k < np; ++k) { const P3 &p = line[k], &q = line[(k + 1) % line.size()]; Q z{m[(size_t)s].at(p), m[(size_t)s].at(q), m[(size_t)(s + 1)].at(p), m[(size_t)(s + 1)].at(q), {}}; for (const P3* g : {&z.a, &z.b, &z.c, &z.d}) z.x.add(*g); if (z.x.meets(bx[(size_t)(s == i ? j : i)])) v.push_back(z); } return v; }; const std::vector<Q> x = quads(i), y = quads(j);
      auto pierce = [](const Q& p, const Q& q) { const P3* e[5][2] = {{&p.a, &p.b}, {&p.a, &p.c}, {&p.b, &p.d}, {&p.c, &p.d}, {&p.b, &p.c}}; for (auto& s : e) if (segTri(*s[0], *s[1], q.a, q.b, q.c) || segTri(*s[0], *s[1], q.b, q.d, q.c)) return true; return false; }; for (const Q& p : x) for (const Q& q : y) if (p.x.meets(q.x) && (pierce(p, q) || pierce(q, p))) throw FastError("cross", "the sweep runs through itself"); }); }

  // ---- the solid
  Curve placed(const Strand& s, const fin::Spline& q, const Aff& m, const Aff& M0, double& t0, double& t1) const {  // a curve of the section at a station
    const double l = norm(m.x) / norm(M0.x); auto even = [&](const P3& a, const P3& b, double k) { return std::fabs(dot(a, b) - k) <= 1e-12 * dot(m.x, m.x) + 1e-300; }; if (s.c.kind != Curve::BSpline && !s.rev && s.c.kind != Curve::Chain && norm(m.x) > 0) { const double k = l * l; if (even(m.x, m.y, 0) && even(m.x, m.z, 0) && even(m.y, m.z, 0) && even(m.y, m.y, k * dot(M0.y, M0.y)) && even(m.z, m.z, k * dot(M0.z, M0.z))) { auto dir = [&](const P3& d) { return unit(m.x * (dot(d, M0.x) / dot(M0.x, M0.x)) + m.y * (dot(d, M0.y) / dot(M0.y, M0.y)) + m.z * (dot(d, M0.z) / dot(M0.z, M0.z))); }; Curve c = s.c; const P3 d = s.c.f.o - M0.o; c.f.o = m.at({dot(d, M0.x) / dot(M0.x, M0.x), dot(d, M0.y) / dot(M0.y, M0.y), dot(d, M0.z) / dot(M0.z, M0.z)}); c.f.x = dir(s.c.f.x); c.f.y = dir(s.c.f.y); c.f.z = dir(s.c.f.z); c.r *= l; c.r2 *= l; t0 = s.t0; t1 = s.t1; if (c.kind == Curve::Line) { t0 *= l; t1 *= l; } return c; } }
    if (q.k.deg == 1 && q.cp.size() == 2) { const P3 a = m.at(q.cp[0]), b = m.at(q.cp[1]); t0 = 0; t1 = dist(a, b); return lineCurve(a, b); } Curve c; c.kind = Curve::BSpline; c.k = q.k; c.w = q.w; for (const P3& p : q.cp) c.cp.push_back(m.at(p)); t0 = 0; t1 = 1; return c; }
  Solid build(const Aff& M0) {
    Solid S; const size_t nj = stretches(), ns = stations(), nc = crv.size(), nv = corner.size(); const bool ringS = sec.closed && nc == 1, ringR = M.closed && nj == 1; S.tol = 1e-7 * size; std::vector<std::vector<int>> V(ns), E(ns), L(nj); auto nextS = [&](size_t j) { return (j + 1) % ns; }; auto nextC = [&](size_t i) { return sec.closed ? (i + 1) % nv : i + 1; };
    if (!(ringS && ringR)) for (size_t j = 0; j < ns; ++j) for (size_t i = 0; i < nv; ++i) { if (pole[j] && i) { V[j].push_back(V[j][0]); continue; } V[j].push_back((int)S.v.size()); S.v.push_back({st[j].at(corner[i]), 0}); }
    if (!ringR) for (size_t j = 0; j < ns; ++j) for (size_t i = 0; i < nc; ++i) { if (pole[j]) { E[j].push_back(-1); continue; } Edge e; e.c = placed(sec.p[i], crv[i], st[j], M0, e.t0, e.t1); e.v0 = V[j][i]; e.v1 = V[j][nextC(i)]; E[j].push_back((int)S.e.size()); S.e.push_back(std::move(e)); }
    if (!ringS) for (size_t j = 0; j < nj; ++j) for (size_t i = 0; i < nv; ++i) { const Rows& R = rows[j]; Edge e; const P3 p = st[j].at(corner[i]), q = st[j + 1].at(corner[i]); if (R.kind == 1) { e.c = lineCurve(p, q); e.t1 = dist(p, q); } else if (R.kind == 2) { const P3 o = R.o + R.a * dot(p - R.o, R.a); Frame f; f.o = o; f.z = R.a; f.x = unit(p - o); f.y = cross(f.z, f.x); e.c = circleCurve(f, dist(p, o)); e.t1 = R.turn; } else { e.c.kind = Curve::BSpline; e.c.k = R.k; for (const Row& r : R.r) e.c.cp.push_back(r.m.at(corner[i])); } e.v0 = V[j][i]; e.v1 = V[nextS(j)][i]; L[j].push_back((int)S.e.size()); S.e.push_back(std::move(e)); }
    for (size_t j = 0; j < nj; ++j) for (size_t i = 0; i < nc; ++i) { Face F; const Rows& R = rows[j]; const fin::Spline& q = crv[i]; Surf& s = F.s; s.kind = Surf::BSpline; s.ku = q.k; s.kv = R.k; const bool rat = !q.w.empty() || R.kind == 2; s.cp.reserve(q.cp.size() * R.r.size()); for (size_t a = 0; a < q.cp.size(); ++a) for (const Row& r : R.r) { s.cp.push_back(r.m.at(q.cp[a])); if (rat) s.w.push_back((q.w.empty() ? 1 : q.w[a]) * r.w); } s.closedU = ringS; s.closedV = ringR;
      if (R.kind) { Surf a; bool neg = false; if (fin::recognise(s, a, neg)) { s = a; F.flip = neg; } }
      const size_t k = nextS(j); if (!(ringS && ringR)) { if (ringS) { for (int end = 0; end < 2; ++end) { const size_t x = end ? k : j; const size_t at = end ? j + 1 : j; Ring r; if (pole[at]) r.pole = V[x][0]; else r.h = {{E[x][0], end == 1}}; F.rings.push_back(r); } } else if (ringR) { F.rings.push_back(Ring{{{L[j][nextC(i)], false}}, -1}); F.rings.push_back(Ring{{{L[j][i], true}}, -1}); } else { Ring r; if (E[j][i] >= 0) r.h.push_back({E[j][i], false}); r.h.push_back({L[j][nextC(i)], false}); if (E[k][i] >= 0) r.h.push_back({E[k][i], true}); r.h.push_back({L[j][i], true}); F.rings.push_back(r); } }
      S.f.push_back(std::move(F)); }
    if (sec.closed && !M.closed) for (int end = 0; end < 2; ++end) { const size_t j = end ? nj : 0; if (pole[j]) continue; Face F; F.s.kind = Surf::Plane; F.s.f = frameZ(st[j].at(mid), cross(st[j].dir(e1), st[j].dir(e2)), unit(st[j].dir(e1))); F.flip = !end; Ring r; for (size_t i = 0; i < nc; ++i) r.h.push_back({E[j][end ? i : nc - 1 - i], !end}); F.rings = {r}; S.f.push_back(std::move(F)); }
    if (sec.closed && opt.check) { std::string why; if (!fastCheck(S, &why)) throw FastError("check", "the sweep is no sound solid: " + why); }
    if (!sec.closed && opt.check) { Box b; for (const Edge& e : S.e) { const Box q = edgeBox(e); b.add(q.lo); b.add(q.hi); } if (!(fastArea(S) > 1e-10 * b.size() * b.size())) throw FastError("along", "the section runs along the rail: a sweep of no width"); } if (!sec.closed && opt.cross && liesOver(S)) throw FastError("cross", "the sweep lies over itself"); return S; }

  Solid run(const Clean& c, const Aff& M0) { take(c, M0); join(); rep.closed = M.closed; rep.sheet = !sec.closed; fit(); if (opt.cross) crosses(); return build(M0); }
};

inline size_t stretchOf(const Mover& M, double v) { size_t j = 0; while (j + 2 < M.brk.size() && v >= M.brk[j + 1]) ++j; return j; }

}  // namespace fsweep

// at < 0: where the rail crosses the plane of the section (or is nearest to it); else at that share of its length
inline Solid fastSweep1(const Path& rail, const Path& section, const SweepOptions& opt = {}, SweepReport* report = nullptr, double at = -1) {
  using namespace fsweep; SweepReport rep; double tr = opt.tol, ts = opt.tol; const Clean r = clean(rail, "the rail", true, tr), s = clean(section, "the section", false, ts); if (!opt.plain) plainSection(s); One M(r, opt); rep.closing = M.closing; auto point = [&](double v) { return M.R.point(v); }; const Plane q = planeOf(s); double v = at >= 0 ? std::min(1.0, at) * M.len : q.is ? crossing(q, M.brk, point, M.len) : -1; if (v < 0) v = closest(q.o, M.brk, point);
  Sweeper W(M, opt, rep); W.stand = v; const Aff M0 = M.at(stretchOf(M, v), v).m; Solid S = W.run(s, M0); if (report) *report = rep; return S; }

inline Solid fastSweep2(const Path& railA, const Path& railB, const Path& section, const SweepOptions& opt = {}, SweepReport* report = nullptr) {
  using namespace fsweep; SweepReport rep; double t = opt.tol, ts = opt.tol; Clean a = clean(railA, "rail a", true, t); t = opt.tol; Clean b = clean(railB, "rail b", true, t); const Clean s = clean(section, "the section", false, ts); if (!opt.plain) plainSection(s); if (a.closed != b.closed) throw FastError("rails", "one rail is closed and the other is not"); if (opt.twist != 0) throw FastError("input", "a sweep along two rails has no twist");
  if (a.closed) {  // both rails start where the section touches them, and run the same way
    const Plane q = planeOf(s); const P3 e0 = first(s.p[0]), e1 = last(s.p.back()); P3 ta = e0, tb = e1; if (!s.closed && nearTo(a.p, e1).d + nearTo(b.p, e0).d < nearTo(a.p, e0).d + nearTo(b.p, e1).d) std::swap(ta, tb); if (s.closed && !q.is) throw FastError("input", "a closed section has to be flat");
    a.p = startAt(a.p, s.closed ? crossing(a.p, q) : nearTo(a.p, ta)); b.p = startAt(b.p, s.closed ? crossing(b.p, q) : nearTo(b.p, tb));
    if (!opt.asGiven) { auto area = [&](const Path& z) { P3 n; const P3 o = first(z[0]); P3 l = o; for (const Strand& y : z) for (int i = 1; i <= 24; ++i) { const double f = i / 24.0; const P3 e = y.c.eval(y.rev ? y.t1 - f * (y.t1 - y.t0) : y.t0 + f * (y.t1 - y.t0)); n = n + cross(l - o, e - o); l = e; } return n; }; if (dot(area(a.p), area(b.p)) < 0) b.p = backwards(b.p); } }
  else if (!opt.asGiven) { const P3 a0 = first(a.p[0]), a1 = last(a.p.back()), b0 = first(b.p[0]), b1 = last(b.p.back()); if (dist(a0, b1) + dist(a1, b0) < dist(a0, b0) + dist(a1, b1)) b.p = backwards(b.p); }
  Two M(a, b, opt); auto pa = [&](double v) { const size_t j = stretchOf(M, v); const auto &p = M.k[j], &q = M.k[j + 1]; return M.A.point(p[1] + (v - p[0]) / (q[0] - p[0]) * (q[1] - p[1])); }; auto pb = [&](double v) { const size_t j = stretchOf(M, v); const auto &p = M.k[j], &q = M.k[j + 1]; return M.B.point(p[2] + (v - p[0]) / (q[0] - p[0]) * (q[2] - p[2])); };
  // where it stands on each of them
  double va, vb; const Plane q = planeOf(s); Clean c = s; if (!s.closed) { const P3 e0 = first(s.p[0]), e1 = last(s.p.back()); const double x0 = closest(e0, M.brk, pa), x1 = closest(e1, M.brk, pb), y0 = closest(e1, M.brk, pa), y1 = closest(e0, M.brk, pb); if (dist(pa(y0), e1) + dist(pb(y1), e0) < dist(pa(x0), e0) + dist(pb(x1), e1)) { c.p = backwards(c.p); va = y0; vb = y1; } else { va = x0; vb = x1; } }
  else { if (!q.is) throw FastError("input", "a closed section has to be flat"); va = crossing(q, M.brk, pa, M.len); vb = crossing(q, M.brk, pb, M.len); if (va < 0 || vb < 0) throw FastError("rails", "the section does not lie across both rails"); }
  if (M.closed) { if (va > 0.999999 * M.len) va = 0; if (vb > 0.999999 * M.len) vb = 0; }
  if (std::fabs(va - vb) > 1e-3 * M.len) throw FastError("rails", "the section stands at different places along the two rails"); const double v = std::fabs(va - vb) <= 1e-7 * M.len ? va : 0.5 * (va + vb); const size_t j = stretchOf(M, v); const double wide = dist(pa(v), pb(v)); if (!(wide > 1e-6 * M.len)) throw FastError("rails", "the section stands where the rails meet"); M.w0 = wide;
  rep.miss = 0; if (!s.closed) rep.miss = std::max(dist(first(c.p[0]), pa(v)), dist(last(c.p.back()), pb(v))); if (rep.miss > 0.05 * wide) throw FastError("rails", "the section does not reach from one rail to the other"); Sweeper W(M, opt, rep); W.stand = v; Aff M0 = M.at(j, v).m; if (va != vb) { M0.o = pa(va); M0.x = pb(vb) - M0.o; const P3 x = unit(M0.x), z = unit(M0.z - x * dot(M0.z, x)); M0.z = z * norm(M0.x); M0.y = cross(z, x) * norm(M0.x); }  // (a hair apart: it stands on both all the same)
  Solid S = W.run(c, M0); if (report) *report = rep; return S; }

}  // namespace fb
