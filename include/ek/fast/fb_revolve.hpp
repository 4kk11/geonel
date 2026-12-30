// fast/fb_revolve.hpp — a profile turned round an axis; it may touch the axis (Rhino: Revolve, RailRevolve).
//
//   Solid fastRevolve(profile, o, z, angle, options)           round the axis through o along z, by `angle` radians (below 0: the other way), 2 pi at most
//   Solid fastRailRevolve(profile, rail, o, z, options)        as it turns it grows and shrinks, so that it stays on the rail
//
// The profile is a Path (fb_wire.hpp) that stands anywhere beside the axis. A closed one gives a solid, with flat ends where it is not turned all the way; so does an
// open one that begins and ends on the axis, turned all the way. Any other open one gives a sheet. Pieces of a profile that lie on the axis make no face.
//
// How. A point of the profile is o + x X + y Y + z Z, X from the axis towards the profile. The place v of the rail moves it by an affine map M(v) that is linear in the
// points of the rail, so the surface is a tensor product of the two curves: exact for every profile and every rail, nothing is fitted.
//   on the axis    all places of the rail give one point: a vertex. The side of the surface there is drawn together to it (a free form all the way
//                  round has a seam from there, as it has in a STEP file)
//   exact kinds    a straight piece gives a plane, a cylinder, a cone, an arc round a point of the axis a ball, any other arc a ring
//   scaleHeight    (a rail that rises and falls) heights grow with those of the rail, measured from o; otherwise the profile moves up and down with it
// Refused (FastError::kind): input; axis: it crosses the axis, or touches it where it goes on; cross: the profile runs through itself, or touches itself; rails: the rail
// does not go round the axis one way, or misses the plane of the profile; check.
#pragma once
#include "fb_patches.hpp"
#include "fb_sweep.hpp"
#include "fb_tidy.hpp"
#include "fb_wire.hpp"

namespace fb {

struct RevolveOptions { double tol = 0; bool scaleHeight = false, check = true; };          // tol 0: 1e-7 of the size: what is nearer than that to the axis is on it
struct RevolveReport { bool closed = false, sheet = false; int poles = 0; };                // closed: all the way round. poles: vertices on the axis

namespace frev {
using fsweep::Aff;

struct Turner {
  const RevolveOptions& O; Frame f; double size = 0, eps = 0; bool round = false, plane = true;  // f: the axis, x towards the profile. round: the rail is a circle about the axis. plane: the profile lies in a plane through the axis
  bool shut = false;                                                                         // the profile is closed
  struct Piece { Strand s; fin::Spline q; int a = 0, b = 0; bool axis = false; };            // q: in the coordinates of f. a, b: its corners
  std::vector<Piece> pc; std::vector<P3> corner; std::vector<char> on;                        // on: that corner is on the axis
  Path rail; bool whole = false; std::vector<fsweep::Rows> rows; std::vector<Aff> st; double r0 = 1, h0 = 0;
  Turner(const RevolveOptions& o) : O(o) {}
  static double rad(const P3& p) { return std::hypot(p.x, p.y); }

  static std::vector<double> places(const Strand& s) {  // where to look at a curve: closer together towards its ends
    std::vector<double> b{s.t0}; if (s.c.kind == Curve::BSpline) for (double k : s.c.k.t) if (k > b.back() + 1e-9 * (s.t1 - s.t0) && k < s.t1 - 1e-9 * (s.t1 - s.t0)) b.push_back(k); if (s.c.kind == Curve::Circle || s.c.kind == Curve::Ellipse) for (int i = 1; i < 4; ++i) b.push_back(s.t0 + (s.t1 - s.t0) * i / 4); b.push_back(s.t1);
    const int n = s.c.kind == Curve::Line ? 4 : 16; std::vector<double> t; for (size_t i = 0; i + 1 < b.size(); ++i) for (int k = 0; k < n; ++k) t.push_back(b[i] + (b[i + 1] - b[i]) * k / n); t.push_back(s.t1); const double L = t[1] - t[0], R = t[t.size() - 1] - t[t.size() - 2]; for (double e : {0.5, 0.1, 0.01, 1e-3}) { t.push_back(s.t0 + e * L); t.push_back(s.t1 - e * R); } std::sort(t.begin(), t.end()); return t; }

  // ---- the profile: cut where it has corners, what is on the axis marked, turned to have the material on its right side
  void profile(const Path& in) {
    double t = O.tol; const fsweep::Clean c = fsweep::clean(in, "the profile", false, t); shut = c.closed; Path q = c.p;
    { P3 far, foot; double r = -1; Box b; for (const Strand& s : q) for (double x : places(s)) { const P3 p = s.c.eval(x), l = f.local(p); b.add(p); b.add(f.at(0, 0, l.z)); if (rad(l) > r) { r = rad(l); far = p; foot = f.at(0, 0, l.z); } } size = b.size(); eps = O.tol > 0 ? O.tol : 1e-7 * size; if (!(r > 10 * eps)) throw FastError("axis", "the profile lies on the axis"); f = frameZ(f.o, f.z, far - foot); }
    if (shut && q.size() == 1) { Strand a = q[0], b = a; const double m = 0.5 * (a.t0 + a.t1); a.t1 = b.t0 = m; if (fsweep::angle(fsweep::way(q[0], true), fsweep::way(q[0], false)) > fsweep::CORNER) { if (a.rev) std::swap(a, b); q = {a, b}; } }
    for (const Strand& s : q) for (double x : places(s)) if (std::fabs(f.local(s.c.eval(x)).y) > eps) plane = false;
    std::vector<P3> l; std::vector<std::pair<size_t, double>> from; for (size_t i = 0; i < q.size(); ++i) { std::vector<double> x = places(q[i]); if (q[i].rev) std::reverse(x.begin(), x.end()); x.pop_back(); for (double y : x) { P3 p = f.local(q[i].c.eval(y)); if (plane) p.y = 0; l.push_back(p); from.push_back({i, y}); } }
    if (!shut) { P3 p = f.local(fsweep::last(q.back())); if (plane) p.y = 0; l.push_back(p); }
    if (plane) for (const P3& p : l) if (p.x < -eps) throw FastError("axis", "the profile crosses the axis");
    // pieces on the axis; corners on it
    std::vector<char> ax; for (const Strand& s : q) { bool all = true; for (double x : places(s)) all = all && rad(f.local(s.c.eval(x))) <= eps; ax.push_back(all); }
    if (!shut) { size_t a = 0, b = q.size(); while (a < b && ax[a]) ++a; while (b > a && ax[b - 1]) --b; q = Path(q.begin() + (long long)a, q.begin() + (long long)b); ax.assign(ax.begin() + (long long)a, ax.begin() + (long long)b); for (char x : ax) if (x) throw FastError("axis", "the profile runs along the axis on its way"); }
    const size_t n = q.size(); for (size_t i = 0; i < n; ++i) { Piece p; p.s = q[i]; p.axis = ax[i] != 0; p.a = (int)i; p.b = shut ? (int)((i + 1) % n) : (int)i + 1; corner.push_back(f.local(fsweep::first(q[i]))); pc.push_back(p); } if (!shut) corner.push_back(f.local(fsweep::last(q.back())));
    for (P3& p : corner) { if (plane) p.y = 0; on.push_back(rad(p) <= eps); if (on.back()) p.x = p.y = 0; }
    // between its corners it keeps off the axis: the places where it is nearest
    for (const Piece& p : pc) { if (p.axis) continue; const std::vector<double> x = places(p.s); auto r = [&](double t) { return rad(f.local(p.s.c.eval(t))); }; for (size_t i = 1; i + 1 < x.size(); ++i) if (r(x[i]) <= r(x[i - 1]) && r(x[i]) <= r(x[i + 1])) { double a = x[i - 1], b = x[i + 1]; for (int k = 0; k < 60; ++k) { const double u = a + (b - a) * 0.382, v = a + (b - a) * 0.618; if (r(u) < r(v)) b = v; else a = u; } const double m = 0.5 * (a + b); if (r(m) > eps) continue; const double L = p.s.t1 - p.s.t0; if (on[(size_t)(p.s.rev ? p.b : p.a)] && m - p.s.t0 < 1e-4 * L) continue; if (on[(size_t)(p.s.rev ? p.a : p.b)] && p.s.t1 - m < 1e-4 * L) continue; throw FastError("axis", "the profile touches the axis on its way"); } }
    if (shut && n == 1 && on[0]) throw FastError("axis", "the profile touches the axis on its way");
    for (size_t i = 0; i < corner.size(); ++i) { if (!on[i]) continue; const bool in1 = shut || i > 0, out = shut || i + 1 < corner.size(); if (in1 && out && !pc[(i + pc.size() - 1) % pc.size()].axis && !pc[i].axis && (whole || !shut)) throw FastError("axis", "the profile touches the axis at one point: its parts would hang together there"); }
    crosses(l); int poles = 0; for (char o : on) poles += o; if (shut || (poles == 2 && !shut)) direct(l); }

  void direct(const std::vector<P3>& l) {  // round the material so that the surface looks outwards: clockwise in (distance, height)
    double a = 0, far = 0; for (size_t i = 0; i < l.size(); ++i) { const P3 &p = l[i], &q = l[(i + 1) % l.size()]; a += rad(p) * (q.z - l[0].z) - rad(q) * (p.z - l[0].z); far = std::max(far, dist(p, l[0])); } if (!(std::fabs(a) > 1e-9 * far * far)) throw FastError("input", "the profile has no area"); if (a < 0) return;
    std::vector<Piece> r; for (size_t i = pc.size(); i-- > 0;) { Piece p = pc[i]; std::swap(p.a, p.b); p.s.rev = !p.s.rev; r.push_back(p); } pc = r; }

  // in (distance from the axis, height) no two parts of it meet but where they follow one another
  void crosses(const std::vector<P3>& l) const {
    const size_t n = l.size(), m = shut ? n : n - 1; struct S { double x0, x1, y0, y1; size_t i; }; std::vector<S> v; auto X = [&](size_t i) { return rad(l[i % n]); }; auto Y = [&](size_t i) { return l[i % n].z; }; std::vector<char> ax(m, 0); for (size_t i = 0; i < m; ++i) ax[i] = X(i) <= eps && X(i + 1) <= eps;
    for (size_t i = 0; i < m; ++i) v.push_back({std::min(X(i), X(i + 1)) - eps, std::max(X(i), X(i + 1)) + eps, std::min(Y(i), Y(i + 1)) - eps, std::max(Y(i), Y(i + 1)) + eps, i}); std::sort(v.begin(), v.end(), [](const S& a, const S& b) { return a.x0 < b.x0; });
    auto away = [&](size_t p, size_t i) { const double ux = X(i + 1) - X(i), uy = Y(i + 1) - Y(i), wx = X(p) - X(i), wy = Y(p) - Y(i), dd = ux * ux + uy * uy, k = dd > 0 ? unit01((wx * ux + wy * uy) / dd) : 0; return std::hypot(wx - k * ux, wy - k * uy); }; auto side = [&](size_t a, size_t b, size_t c) { return (X(b) - X(a)) * (Y(c) - Y(a)) - (Y(b) - Y(a)) * (X(c) - X(a)); };
    auto next = [&](size_t p, size_t i) { for (size_t k : {i, i + 1}) { size_t d = p > k ? p - k : k - p; if (shut) d = std::min(d % n, n - d % n); if (d <= 1) return true; } return false; };
    // (the samples crowd towards the ends of each piece: two of them a few places apart along the profile are near without its touching itself. A touch is
    // where it comes back after going away: so a point and a piece nearer than 0.5 eps count only if the way between them along the profile is longer than 2 eps)
    std::vector<double> run(n + 1, 0.0); for (size_t i = 0; i < n; ++i) run[i + 1] = run[i] + (shut || i + 1 < n ? std::hypot(X(i + 1) - X(i), Y(i + 1) - Y(i)) : 0.0);
    auto along = [&](size_t p, size_t k) { p %= n; k %= n; const double d = std::fabs(run[p] - run[k]); return shut ? std::min(d, run[n] - d) : d; };
    auto near = [&](size_t p, size_t i) { return away(p, i) <= 0.5 * eps && std::min(along(p, i), along(p, i + 1)) > 2 * eps; };
    for (size_t a = 0; a < v.size(); ++a) for (size_t b = a + 1; b < v.size() && v[b].x0 <= v[a].x1; ++b) { if (v[a].y1 < v[b].y0 || v[b].y1 < v[a].y0) continue; const size_t i = v[a].i, j = v[b].i; if (i == j || next(i, j) || next(j, i)) continue;
        const bool x = (side(i, i + 1, j) > 0) != (side(i, i + 1, j + 1) > 0) && (side(j, j + 1, i) > 0) != (side(j, j + 1, i + 1) > 0); if (x || near(i, j) || near(i + 1, j) || near(j, i) || near(j + 1, i)) throw FastError(ax[i] || ax[j] ? "axis" : "cross", ax[i] || ax[j] ? "the profile touches the axis on its way" : "the profile runs through itself, or touches itself"); } }

  // ---- the rail: round the axis one way
  void circle(double angle) { round = true; rail = {strandOf(circleCurve(f, 1), 0, whole ? TWO_PI : angle)}; }
  void along(const Path& in) {
    double t = O.tol; const fsweep::Clean c = fsweep::clean(in, "the rail", false, t); rail = c.p; whole = c.closed; if (whole && rail.size() == 1 && fsweep::angle(fsweep::way(rail[0], true), fsweep::way(rail[0], false)) > fsweep::CORNER) { Strand a = rail[0], b = a; const double m = 0.5 * (a.t0 + a.t1); a.t1 = b.t0 = m; if (a.rev) std::swap(a, b); rail = {a, b}; } Box b; for (const Strand& s : rail) for (double x : places(s)) b.add(s.c.eval(x)); int way = 0; const double small = 1e-7 * b.size(); double turn = 0, lo = 1e300, hi = -1e300; P3 was; bool any = false;
    if (whole && rail.size() == 1 && rail[0].c.kind == Curve::Circle) { const P3 c = f.local(rail[0].c.f.o); if (rad(c) <= small && norm(cross(rail[0].c.f.z, f.z)) <= 1e-9) round = true; }  // (a circle about the axis: it does nothing that turning does not)
    for (const Strand& s : rail) { std::vector<double> x = places(s); if (s.rev) std::reverse(x.begin(), x.end()); for (double y : x) { const fsweep::Jet j = fsweep::jet(s.c, y); const P3 p = f.local(j.p); const double r = rad(p); if (!(r > 10 * small)) throw FastError("rails", "the rail meets the axis"); lo = std::min(lo, p.z); hi = std::max(hi, p.z); const double a = dot(cross(j.p - f.o, j.d), f.z) * (s.rev ? -1 : 1), d = norm(j.d); if (d > 0) { const int w = a > 1e-7 * r * d ? 1 : a < -1e-7 * r * d ? -1 : 0; if (!w || (way && w != way)) throw FastError("rails", "the rail does not go round the axis one way"); way = w; } if (any) turn += std::atan2(was.x * p.y - was.y * p.x, was.x * p.x + was.y * p.y); was = p; any = true; } }
    if (std::fabs(turn) > TWO_PI * (1 + 1e-9) || (whole && std::fabs(std::fabs(turn) - TWO_PI) > 1e-6)) throw FastError("rails", "the rail goes round the axis more than once, or not at all"); if (way < 0) rail = fsweep::backwards(rail); flatRail = hi - lo <= 1e-9 * b.size(); }
  bool flatRail = true;
  // where the rail passes the plane of the profile: how far from the axis it is there, and how high
  void meet() {
    double best = 1e300; P3 hit; const double tolr = 1e-6; for (const Strand& s : rail) { const std::vector<double> x = places(s); auto g = [&](double t) { return f.local(s.c.eval(t)).y; }; auto look = [&](double t) { const P3 p = f.local(s.c.eval(t)); if (p.x > 0 && std::fabs(p.y) < best) { best = std::fabs(p.y); hit = p; } }; for (size_t i = 0; i < x.size(); ++i) { look(x[i]); if (i + 1 < x.size() && (g(x[i]) > 0) != (g(x[i + 1]) > 0)) { double a = x[i], b = x[i + 1]; const bool up = g(a) > 0; for (int k = 0; k < 60; ++k) { const double m = 0.5 * (a + b); ((g(m) > 0) == up ? a : b) = m; } look(0.5 * (a + b)); } } }
    if (!(best <= tolr * norm(hit) + 1e-300)) throw FastError("rails", "the rail does not pass the plane of the profile"); r0 = hit.x; h0 = hit.z; if (!flatRail && O.scaleHeight && !(std::fabs(h0) > 1e-6 * r0)) throw FastError("rails", "heights cannot grow with the rail: it is as high as the origin of the axis"); }
  Aff map(const P3& p) const {  // M where the rail is at p; linear in p
    const P3 l = f.local(p), X = (f.x * l.x + f.y * l.y) * (1 / r0), Y = (f.y * l.x - f.x * l.y) * (1 / r0); Aff m; m.x = X; m.y = Y; if (round || flatRail) { m.o = f.o; m.z = f.z; return m; } if (O.scaleHeight) { m.o = f.o; m.z = f.z * (l.z / h0); } else { m.o = f.o + f.z * (l.z - h0); m.z = f.z; } return m; }
  void stations() {
    for (const Strand& s : rail) { const fin::Spline q = fsweep::splineOf(s); fsweep::Rows R; R.k = q.k; R.kind = round ? 2 : q.k.deg == 1 && q.cp.size() == 2 ? 1 : 0; for (size_t i = 0; i < q.cp.size(); ++i) R.r.push_back({map(q.cp[i]), q.w.empty() ? 1 : q.w[i]}); rows.push_back(R); st.push_back(map(fsweep::first(s))); } st.push_back(whole ? st[0] : map(fsweep::last(rail.back()))); if (whole) rows.back().r.back().m = st[0];
    bool any = false; for (char o : on) any = any || o; if (any && !round && !flatRail && !O.scaleHeight) throw FastError("axis", "the profile touches the axis and the rail is not level: heights have to grow with it (scaleHeight)"); }

  // ---- the parts
  bool straight(const Piece& p) const { return p.q.k.deg == 1 && p.q.cp.size() == 2; }
  Curve placed(const Piece& p, const Aff& m, double& t0, double& t1) const {  // the profile where the rail is at m: turned only, it stays what it is
    if (straight(p)) { const P3 a = m.at(p.q.cp[0]), b = m.at(p.q.cp[1]); t0 = 0; t1 = dist(a, b); return lineCurve(a, b); }
    if (round && p.s.c.kind != Curve::BSpline) { Curve c = p.s.c; auto dir = [&](const P3& d) { return unit(m.dir({dot(d, f.x), dot(d, f.y), dot(d, f.z)})); }; c.f.o = m.at(f.local(c.f.o)); c.f.x = dir(c.f.x); c.f.y = dir(c.f.y); c.f.z = cross(c.f.x, c.f.y); t0 = p.s.t0; t1 = p.s.t1; return c; }
    Curve c; c.kind = Curve::BSpline; c.k = p.q.k; c.w = p.q.w; for (const P3& x : p.q.cp) c.cp.push_back(m.at(x)); t0 = 0; t1 = 1; return c; }
  bool curveTurned(const Piece& p) const { return !straight(p) && round && p.s.c.kind != Curve::BSpline && p.s.rev; }  // the placed curve runs against the piece

  // turned round, lines and arcs give known surfaces. false: none; sf, flip otherwise
  bool known(const Piece& p, Surf& s, bool& flip) const {
    if (!round || !plane) return false; const P3 a = p.q.cp.front(), b = p.q.cp.back(); s = Surf(); s.f = f; P3 out, m;  // out: Su x Sv at m, in the plane of the profile
    if (straight(p)) { const double dx = b.x - a.x, dz = b.z - a.z; m = (a + b) * 0.5; out = {-dz, 0, dx}; if (std::fabs(dz) <= 1e-3 * eps) { s.f.o = f.at(0, 0, a.z); } else if (std::fabs(dx) <= 1e-3 * eps) { s.kind = Surf::Cylinder; s.r = 0.5 * (a.x + b.x); } else { const P3& w = a.x > b.x ? a : b; const P3& n = a.x > b.x ? b : a; s.kind = Surf::Cone; s.f.o = f.at(0, 0, w.z); s.r = w.x; s.r2 = std::atan((w.x - n.x) / (w.z - n.z)); } }
    else if (p.s.c.kind == Curve::Circle) { const P3 c = f.local(p.s.c.f.o); const double r = std::fabs(p.s.c.r); if (std::fabs(c.x) <= 1e-3 * eps) { s.kind = Surf::Sphere; s.r = r; } else if (c.x > r * 1.0001) { s.kind = Surf::Torus; s.r = c.x; s.r2 = r; } else return false; s.f.o = f.at(0, 0, c.z); const fsweep::Jet j = fsweep::jet(p.s.c, p.s.t0 + 0.43 * (p.s.t1 - p.s.t0)); m = f.local(j.p); const double k = p.s.rev ? -1 : 1; out = {-dot(j.d, f.z) * k, 0, dot(j.d, f.x) * k}; }
    else return false;
    const UV q = s.nearest(f.at(m.x, 0, m.z)); flip = dot(s.normal(q.u, q.v), f.x * out.x + f.z * out.z) < 0; return true; }

  Solid build(RevolveReport& rep) {
    for (Piece& p : pc) { p.q = fsweep::splineOf(p.s); for (P3& x : p.q.cp) { x = f.local(x); if (plane) x.y = 0; } p.q.cp.front() = corner[(size_t)p.a]; p.q.cp.back() = corner[(size_t)p.b]; }
    Solid S; const size_t nj = rows.size(), ns = whole ? nj : nj + 1, np = pc.size(), nv = corner.size(); const bool ring = whole && nj == 1; auto nextS = [&](size_t j) { return (j + 1) % ns; };
    std::vector<char> used(nv, 0); for (const Piece& p : pc) if (!p.axis || !whole) used[(size_t)p.a] = used[(size_t)p.b] = 1;
    const bool lone = shut && np == 1; std::vector<std::vector<int>> V(ns, std::vector<int>(nv, -1)), E(ns, std::vector<int>(np, -1)), L(nj, std::vector<int>(nv, -1));
    for (size_t i = 0; i < nv; ++i) { if (!used[i] || (lone && ring)) continue; int pole = -1; for (size_t j = 0; j < ns; ++j) { if (on[i] && pole >= 0) { V[j][i] = pole; continue; } V[j][i] = (int)S.v.size(); S.v.push_back({st[j].at(corner[i]), 0}); if (on[i]) { pole = V[j][i]; ++rep.poles; } } }
    // free forms all the way round that end on the axis: with a seam
    std::vector<Surf> sf(np * nj); std::vector<char> fl(np * nj, 0), seam(np, 0); for (size_t i = 0; i < np; ++i) { const Piece& p = pc[i]; if (p.axis) continue; Surf k; bool neg = false; const bool is = known(p, k, neg); for (size_t j = 0; j < nj; ++j) { Surf& s = sf[i * nj + j]; if (is) { s = k; fl[i * nj + j] = neg; continue; } const fsweep::Rows& R = rows[j]; s.kind = Surf::BSpline; s.ku = p.q.k; s.kv = R.k; const bool rat = !p.q.w.empty() || [&] { for (const auto& r : R.r) if (r.w != 1) return true; return false; }(); for (size_t a = 0; a < p.q.cp.size(); ++a) for (const fsweep::Row& r : R.r) { s.cp.push_back(r.m.at(p.q.cp[a])); if (rat) s.w.push_back((p.q.w.empty() ? 1 : p.q.w[a]) * r.w); } s.closedU = lone; s.closedV = ring;
        Surf a; bool n = false; if (fin::recognise(s, a, n)) { s = a; fl[i * nj + j] = n; } }
      if (ring && (on[(size_t)p.a] || on[(size_t)p.b]) && sf[i * nj].kind == Surf::BSpline) seam[i] = 1; }
    // the profile at every station (all the way round: only as a seam), the ways of its corners
    for (size_t j = 0; j < ns; ++j) for (size_t i = 0; i < np; ++i) { const Piece& p = pc[i]; if (p.axis || (ring && !seam[i])) continue; Edge e; e.c = placed(p, st[j], e.t0, e.t1); const bool rev = curveTurned(p); e.v0 = V[j][(size_t)(rev ? p.b : p.a)]; e.v1 = V[j][(size_t)(rev ? p.a : p.b)]; E[j][i] = (int)S.e.size(); S.e.push_back(std::move(e)); }
    if (!lone) for (size_t j = 0; j < nj; ++j) for (size_t i = 0; i < nv; ++i) { if (!used[i] || on[i]) continue; const fsweep::Rows& R = rows[j]; Edge e; const P3 a = st[j].at(corner[i]), b = st[j + 1].at(corner[i]); if (R.kind == 2) { Frame g = f; g.o = f.at(0, 0, corner[i].z); g.x = unit(a - g.o); g.y = cross(g.z, g.x); e.c = circleCurve(g, rad(corner[i])); e.t1 = rail[0].t1 - rail[0].t0; } else if (R.kind == 1) { e.c = lineCurve(a, b); e.t1 = dist(a, b); } else { e.c.kind = Curve::BSpline; e.c.k = R.k; for (const fsweep::Row& r : R.r) { e.c.cp.push_back(r.m.at(corner[i])); e.c.w.push_back(r.w); } e.t0 = R.k.lo(); e.t1 = R.k.hi(); } e.v0 = V[j][i]; e.v1 = V[nextS(j)][i]; L[j][i] = (int)S.e.size(); S.e.push_back(std::move(e)); }
    for (size_t j = 0; j < nj; ++j) for (size_t i = 0; i < np; ++i) { const Piece& p = pc[i]; if (p.axis) continue; Face F; F.s = sf[i * nj + j]; F.flip = fl[i * nj + j]; const int la = L[j][(size_t)p.a], lb = L[j][(size_t)p.b]; const size_t k = nextS(j);
      if (ring && !seam[i]) { if (!lone) { for (int end = 0; end < 2; ++end) { const int l = end ? la : lb, c = end ? p.a : p.b; Ring r; if (l >= 0) r.h = {{l, end == 1}}; else if (F.s.kind == Surf::Cone) r.pole = V[0][(size_t)c]; else continue; F.rings.push_back(r); } } }
      else if (lone) { const bool rv = curveTurned(p); F.rings = {Ring{{{E[j][i], rv}}, -1}, Ring{{{E[k][i], !rv}}, -1}}; }
      else { Ring r; const bool rv = curveTurned(p); r.h.push_back({E[j][i], rv}); if (lb >= 0) r.h.push_back({lb, false}); r.h.push_back({E[k][i], !rv}); if (la >= 0) r.h.push_back({la, true}); F.rings = {r}; }
      S.f.push_back(std::move(F)); }
    if (shut && !whole) {  // the two flat ends; what is on the axis is an edge of both
      std::vector<int> ax(np, -1); for (size_t i = 0; i < np; ++i) if (pc[i].axis) { const int a = V[0][(size_t)pc[i].a], b = V[0][(size_t)pc[i].b]; ax[i] = (int)S.e.size(); S.e.push_back(lineEdge(a, b, S.v[(size_t)a].p, S.v[(size_t)b].p)); }
      P3 n0{0, 1, 0}, mid; if (!plane) { const fsweep::Plane q = fsweep::planeOf(fsweep::Clean{[&] { Path x; for (const Piece& p : pc) x.push_back(p.s); return x; }(), true, 0}); if (!q.is) throw FastError("input", "a closed profile that is not flat has no ends"); n0 = {dot(q.n, f.x), dot(q.n, f.y), dot(q.n, f.z)}; if (std::fabs(n0.y) < 0.02) throw FastError("input", "the profile lies along its way round"); if (n0.y < 0) n0 = n0 * -1; } for (const P3& p : corner) mid = mid + p * (1.0 / (double)nv); P3 h = cross(n0, {0, 0, 1}); if (norm(h) < 0.1) h = {1, 0, 0}; h = unit(h - n0 * dot(h, n0)); const P3 g = cross(n0, h);
      for (int end = 0; end < 2; ++end) { const Aff& m = st[end ? nj : 0]; const size_t j = end ? nj : 0; Face F; F.s.f = frameZ(m.at(mid), cross(m.dir(h), m.dir(g)), m.dir(h)); F.flip = !end; Ring r; for (size_t z = 0; z < np; ++z) { const size_t i = end ? z : np - 1 - z; const bool rv = ax[i] < 0 && curveTurned(pc[i]); r.h.push_back({ax[i] >= 0 ? ax[i] : E[j][i], (!end) != rv}); } F.rings = {r}; S.f.push_back(std::move(F)); } }
    int poles = 0; for (char o : on) poles += o; rep.closed = whole; rep.sheet = !(shut || (whole && poles == 2)); ftidy::compact(S); setTol(S); if (O.check) for (const Face& f : S.f) if (foldsBack(f.s)) throw FastError("fold", "what is turned turns over"); if (!rep.sheet && O.check) { std::string why; if (!fastCheck(S, &why)) throw FastError("check", "what is turned is no sound solid: " + why); if (!(fastVolume(S) > 0)) throw FastError("check", "what is turned holds nothing"); } return S; }
};
}  // namespace frev

inline Solid fastRevolve(const Path& profile, const P3& o, const P3& z, double angle = TWO_PI, const RevolveOptions& opt = {}, RevolveReport* report = nullptr) {
  if (!(norm(z) > 0) || !std::isfinite(norm(z) + norm(o))) throw FastError("input", "an axis needs a direction"); if (!(std::fabs(angle) > 1e-9) || !(std::fabs(angle) <= TWO_PI * (1 + 1e-9))) throw FastError("input", "the angle has to be more than nothing and at most once round");
  RevolveReport rep; frev::Turner T(opt); T.f = frameZ(o, z); T.whole = std::fabs(angle) > TWO_PI * (1 - 1e-12); if (angle < 0) T.f.z = T.f.z * -1; T.profile(profile); T.circle(std::fabs(angle)); T.stations(); Solid S = T.build(rep); if (report) *report = rep; return S; }

inline Solid fastRailRevolve(const Path& profile, const Path& rail, const P3& o, const P3& z, const RevolveOptions& opt = {}, RevolveReport* report = nullptr) {
  if (!(norm(z) > 0) || !std::isfinite(norm(z) + norm(o))) throw FastError("input", "an axis needs a direction");
  RevolveReport rep; frev::Turner T(opt); T.f = frameZ(o, z); T.along(rail); T.profile(profile); if (T.round) T.circle(TWO_PI); else T.meet(); T.stations(); Solid S = T.build(rep); if (report) *report = rep; return S; }

}  // namespace fb
