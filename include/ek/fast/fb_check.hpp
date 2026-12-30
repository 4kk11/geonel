// fast/fb_check.hpp — is a solid of the fast B-rep sound? Cheap, and with doubles: what a wrong Boolean would break.
//
//   fastCheck(S, why, opt)   true: nothing found. Looked at:
//     every edge is used twice, once each way; the ends of every edge are at its vertices; the edges of a ring follow
//     one another; an edge lies on both its faces (three points of it, within max(tol, its own) x slack);
//     the border of a face runs the right way round (on a plane, a cylinder, a cone: outside at infinity) and its
//     parts do not cross each other (the polylines in (u, v), beyond what they are off);
//     two faces do not hang together by one vertex only (a vertex with two fans);
//     where there are several shells (faces that hang together by their edges): each holds some volume (more than the tolerance
//     times about its area), and each lies where the others leave it: a point of an outer shell is in no material of the others,
//     a point of a void in material of the others (a ray, along which every face is met clearly; where none is, nothing is said)
//     two walls do not lie on one another, turned against each other (a spike that goes out and back along one line, made thick: every edge
//     and the volume are right, and yet there is nothing between them). See fcheck::doubledFault for what it finds and what it leaves
//   opt.sheet: faces that need not close: an edge may have one face, and parts may hang together by a vertex
//   opt.faces: only these faces get the costly part (borders); null: all.
#pragma once
#include "fb_face.hpp"
#include "fb_par.hpp"
#include "fb_ssi.hpp"
#include "fb_volume.hpp"

namespace fb {

struct CheckOptions { const std::vector<char>* faces = nullptr; double slack = 4; bool fans = true; const std::vector<const Domain*>* domains = nullptr; bool sheet = false; bool one = false; };  // domains: a face's own faceDomain where the caller has it already, to the last bit; nullptr: not (a face with a seam must be left out)
// one: the solid is to be one solid (as a Boolean gives): its shells share no material, a void lies in it, and each face of a closed surface has its material
// on its inner side (fcheck::oneSolidFault). Not so by default: some make several solids in one, that may lie in one another (capHoles: a cup without
// its rim, taken as the two parts it is)

// pieces of the border that come nearer to one another than they may be off, so that they cannot tell whether the curves cross
struct Near { std::vector<std::vector<char>> hit, still; bool any = false, last = false;  // hit[loop][piece]. still (or empty): no better however fine it is drawn, for the edge lies that far off the surface
  static bool fine(double dev, double tol) { return dev <= 0.8 * tol; }  // (as good as it gets: Domain::go down to half the tolerance)
  bool as(double dev, double tol, int l, int i) const { return fine(dev, tol) || (!still.empty() && still[(size_t)l][(size_t)i]); }  // as good as it gets
  bool good(double dev, double tol, int l, int i) const { return last || as(dev, tol, l, i); }  // last: all are taken as they are
  void add(const Domain& D, int l, int i) { if (hit.empty()) for (const auto& x : D.loops) hit.emplace_back(x.seg.size(), 0); hit[(size_t)l][(size_t)i] = 1; any = true; } };

// do two pieces of the border cross in the inside of both. With near: only what pieces as good as the tolerance say counts, the others that come too near are listed there
// two circles of one plane that keep more than 2 tol from each other all round, one within the other or side by side: arcs of them do not cross, however near their polylines
// come (a ring as thin as a hair would be drawn finer and finer to see it)
inline bool circlesApart(const Curve& a, const Curve& b, double tol) {
  if (a.kind != Curve::Circle || b.kind != Curve::Circle) return false; const double R = std::max(a.r, b.r); if (!(norm(cross(a.f.z, b.f.z)) * R <= 0.1 * tol)) return false;
  const P3 w = b.f.o - a.f.o; const double h = dot(w, a.f.z), d = std::sqrt(std::max(0.0, dot(w, w) - h * h)); if (!(std::fabs(h) <= tol)) return false;
  return std::fabs(a.r - b.r) - d > 2 * tol || d - a.r - b.r > 2 * tol; }

inline bool ringsCross(const Domain& D, double tol, UV& at, Near* near = nullptr) {
  struct S { double x0, x1, y0, y1; const UV *a, *b; double dev; int loop, i, n; double sx; }; std::vector<S> v; const double Tx = D.Tx;
  for (size_t li = 0; li < D.loops.size(); ++li) { const auto& l = D.loops[li]; const int n = (int)l.seg.size(); for (int i = 0; i < n; ++i) { const UV &a = l.q[(size_t)i], &b = l.q[(size_t)i + 1]; if (l.seg[(size_t)i].arc < 0) continue; double k = Tx > 0 ? -Tx * std::floor(std::min(a.u, b.u) / Tx) : 0; double wide = D.s->kind == Surf::Plane ? l.seg[(size_t)i].dev : 0, high = wide; if (near && !(wide > 0) && l.seg[(size_t)i].dev > 0) { double E = 1, F = 0, G = 1; D.metric(D.uvOf(0.5 * (a.u + b.u), 0.5 * (a.v + b.v)), E, F, G); const double w = E * G - F * F; if (w > 0) { wide = l.seg[(size_t)i].dev * std::sqrt(G / w); high = l.seg[(size_t)i].dev * std::sqrt(E / w); } } for (int c = 0; c < 2; ++c) { v.push_back({std::min(a.u, b.u) + k - wide, std::max(a.u, b.u) + k + wide, std::min(a.v, b.v) - high, std::max(a.v, b.v) + high, &a, &b, l.seg[(size_t)i].dev, (int)li, i, n, k}); if (!(Tx > 0 && std::max(a.u, b.u) + k > Tx)) break; k -= Tx; } } }
  std::sort(v.begin(), v.end(), [](const S& a, const S& b) { return a.x0 < b.x0; });
  // (swept along u, in stripes of v that hold about as many pieces each: long borders have many over one u. Closed in v: one stripe)
  std::vector<double> cut; if (D.Ty == 0 && v.size() > 64) { std::vector<double> y; for (const S& s : v) y.push_back(0.5 * (s.y0 + s.y1)); std::sort(y.begin(), y.end()); const size_t m = std::min<size_t>(256, (size_t)std::sqrt((double)y.size())); for (size_t i = 1; i < m; ++i) { const double z = y[i * y.size() / m]; if (cut.empty() || z > cut.back()) cut.push_back(z); } }
  const int ns = (int)cut.size() + 1; auto stripe = [&](double y) { return (int)(std::upper_bound(cut.begin(), cut.end(), y) - cut.begin()); };
  double E = 1, F = 0, G = 1;
  // They cross close to a corner of the polylines (a circle may meet a line in its corners all round): walk along the one both ways until it is clear of the other, and
  // see whether that is on either side. Two edges of one ring are followed to their ends only, where they may meet; two rings all the way round
  // Edges that lie on one another for a long way within the limit may cross hundreds of times there, and the walks from all these places run together: how a walk goes on from the
  // start of a piece is kept (way: 0 down, 1 up; side: 0 no crossing; by: the ends of q it left the other beside, 1 the first, 2 the last), and holds for the same limit, or where both pieces are as good as the tolerance
  struct Walk { int ql, pa, qa, side, by; double sx, sy, lim; }; std::vector<Walk> walks;
  // What all the places along such edges ask of one ring is kept for all of them: which walks go over a piece, how far the edge of a piece goes on both ways, and the boxes of 32 corners at a time
  struct Block { double u0 = 1e300, u1 = -1e300, v0 = 1e300, v1 = -1e300; }; struct Ringed { bool made = false; std::vector<std::vector<int>> over[2]; std::vector<int> down, up; std::vector<Block> box; }; std::vector<Ringed> ringed(D.loops.size());
  auto mod = [](int i, int n) { return ((i % n) + n) % n; };
  auto pt = [&](const Domain::Loop& l, int n, int i) { const int m = mod(i, n), t = (i - m) / n; return UV{l.q[(size_t)m].u + t * (l.q[(size_t)n].u - l.q[0].u), l.q[(size_t)m].v + t * (l.q[(size_t)n].v - l.q[0].v)}; };
  auto ring = [&](int li) -> Ringed& { Ringed& R = ringed[(size_t)li]; if (R.made) return R; const auto& l = D.loops[(size_t)li]; const int n = (int)l.seg.size(); R.made = true; for (auto& o : R.over) o.resize((size_t)n); R.down.assign((size_t)n, 0); R.up.assign((size_t)n, 0); R.box.resize((size_t)(3 * n / 32 + 5));
    auto same = [&](int i, int j) { return l.seg[(size_t)mod(i, n)].arc == l.seg[(size_t)mod(j, n)].arc; };  // (pieces of the same edge before it, and from it on; n - 1 and n: all round)
    for (int i = -n; i < n; ++i) { int& d = R.down[(size_t)mod(i, n)]; d = same(i, i - 1) ? std::min(n - 1, R.down[(size_t)mod(i - 1, n)] + 1) : 0; } for (int i = 2 * n - 1; i >= 0; --i) { int& d = R.up[(size_t)mod(i, n)]; d = same(i, i + 1) ? std::min(n, R.up[(size_t)mod(i + 1, n)] + 1) : 1; } return R; };
  // the edge of piece i of a ring, or the whole ring: its pieces b to e. True where that is all round
  auto reach = [&](int li, int i, bool whole, int& b, int& e) { const int n = (int)D.loops[(size_t)li].seg.size(); if (whole) return true; const Ringed& R = ring(li); if (R.down[(size_t)i] + R.up[(size_t)i] >= n) return true; b = i - R.down[(size_t)i]; e = i + R.up[(size_t)i]; return false; };
  // Is x, on piece i of the one ring, no farther from piece j of the other than the two are off there? They may be drawn rougher than the pieces the walk began at (lim is told by those): what is off the other then has not left it.
  // Not so a piece that gets no better however fine it is drawn: that is the border as it is
  auto offAt = [&](int li, int i) { const auto& l = D.loops[(size_t)li]; const int m = mod(i, (int)l.seg.size()); const double dev = l.seg[(size_t)m].dev; return near && near->as(dev, tol, li, m) ? std::min(dev, 0.8 * tol) : dev; };
  auto beside = [&](int li, int i, int lj, int j, double d) { return d <= 3 * (offAt(li, i) + offAt(lj, j)) + 6 * tol; };
  // the place of pieces b to e of a ring nearest to x: how far, on which side of it x lies, whether it is an end of them, and which piece (hint: one that may be near). Within lim it is only told that it is: found from the hint on, a piece at a time, before all are looked at
  struct Foot { double best = 1e300; int s = 0; bool end = false; UV at; int piece = 0; };
  auto foot = [&](int li, int b, int e, bool shut, const UV& x, int hint, int hint2, double E, double F, double G, double lim) {
    const auto& Q = D.loops[(size_t)li]; const int n = (int)Q.seg.size(); Ringed& R = ring(li); Foot o; o.piece = hint; double lf = 0; UV last;
    auto off = [&](int m) { const UV y = pt(Q, n, m), z = pt(Q, n, m + 1); const double ux = z.u - y.u, uy = z.v - y.v, wx = x.u - y.u, wy = x.v - y.v, dd = E * ux * ux + 2 * F * ux * uy + G * uy * uy; if (!(dd > 0)) return 1e300; const double f = std::min(std::max((E * wx * ux + F * (wx * uy + wy * ux) + G * wy * uy) / dd, 0.0), 1.0), ex = wx - f * ux, ey = wy - f * uy; return std::sqrt(std::max(0.0, E * ex * ex + 2 * F * ex * ey + G * ey * ey)); };
    if (hint >= b && hint < e) { int m = hint; double d = off(m); for (int go : {1, -1}) for (int i = 0; i < 64 && d > lim * (1 - 1e-9) && m + go >= b && m + go < e; ++i) { const double z = off(m + go); if (!(z < d)) break; d = z; m += go; } if (d <= lim * (1 - 1e-9)) { o.best = d; o.piece = m; return o; } hint = m; }
    auto block = [&](int a) -> const Block& { Block& B = R.box[(size_t)(a + n / 32 + 2)]; if (B.u0 > B.u1) for (int m = 32 * a; m <= 32 * a + 32; ++m) { const UV y = pt(Q, n, m); B.u0 = std::min(B.u0, y.u); B.u1 = std::max(B.u1, y.u); B.v0 = std::min(B.v0, y.v); B.v1 = std::max(B.v1, y.v); } return B; };
    // (in blocks of 32: one that lies farther off than a corner known does not tell. How far at least: by the way in u alone, and by that in v alone, less what the rounding may be; no square root of a
    // difference, which a surface with one direction a million times the other loses. Of a block passed over the last piece with a length is told all the same: a corner after it asks which way that ran)
    double known = 1e300; for (int m : {hint, hint2}) { const UV y = pt(Q, n, m); const double wx = x.u - y.u, wy = x.v - y.v; known = std::min(known, E * wx * wx + 2 * F * wx * wy + G * wy * wy); }
    const double det = std::max(0.0, E * G - F * F - 1e-14 * E * G), pu = G > 0 ? det / G : 0, pv = E > 0 ? det / E : 0;
    auto far = [&](const Block& B) { const double gx = std::max({0.0, B.u0 - x.u, x.u - B.u1}), gy = std::max({0.0, B.v0 - x.v, x.v - B.v1}), nu = 1e-13 * (std::fabs(x.u) + std::fabs(B.u0) + std::fabs(B.u1)), nv = 1e-13 * (std::fabs(x.v) + std::fabs(B.v0) + std::fabs(B.v1)); return std::max(pu * gx * gx, pv * gy * gy) * (1 - 1e-6) > known + E * nu * nu + G * nv * nv; };
    for (int m = b; m < e; ++m) { const int a = (m - mod(m, 32)) / 32; if ((m == b || m == 32 * a) && far(block(a))) { const int to1 = std::min(e, 32 * a + 32); for (int l = to1 - 1; l >= m; --l) { const UV y = pt(Q, n, l), z = pt(Q, n, l + 1); const double ux = z.u - y.u, uy = z.v - y.v, dd = E * ux * ux + 2 * F * ux * uy + G * uy * uy; if (!(dd > 0)) continue; last = {ux, uy}; lf = std::min(std::max((E * (x.u - y.u) * ux + F * ((x.u - y.u) * uy + (x.v - y.v) * ux) + G * (x.v - y.v) * uy) / dd, 0.0), 1.0); break; } m = to1 - 1; continue; }
      const UV y = pt(Q, n, m), z = pt(Q, n, m + 1); const double ux = z.u - y.u, uy = z.v - y.v, wx = x.u - y.u, wy = x.v - y.v, dd = E * ux * ux + 2 * F * ux * uy + G * uy * uy; if (!(dd > 0)) continue; const double f = std::min(std::max((E * wx * ux + F * (wx * uy + wy * ux) + G * wy * uy) / dd, 0.0), 1.0), ex = wx - f * ux, ey = wy - f * uy, d = std::sqrt(std::max(0.0, E * ex * ex + 2 * F * ex * ey + G * ey * ey));
      double c = ux * wy - uy * wx; if (d < o.best * (1 - 1e-12)) { o.best = d; o.piece = m; o.at = {y.u + f * ux, y.v + f * uy}; o.s = c > 0 ? 1 : c < 0 ? -1 : 0; o.end = !shut && ((m == b && f <= 0) || (m + 1 == e && f >= 1)); } else if (d <= o.best * (1 + 1e-12) && f <= 0 && lf >= 1) { const double turn = last.u * uy - last.v * ux; if (turn != 0) o.s = turn > 0 ? -1 : 1; } last = {ux, uy}; lf = f; }  // (nearest to a corner of it: outside the corner)
    return o; };
  // The tip of a wedge: corner c of loop Q, that lies on edge (or, of another loop, ring) pa of loop P. Do the two edges that meet there go off to the same side of it? Not so where the
  // border goes through, and not where one of the two lies on P all its way: a hair, that the border goes out and comes back on, or a tooth with its back on P. (sx, sy: what is added to a place of Q to come beside P)
  struct Tip { int pl, pa, ql, c; double sx, sy, lim; bool is; }; std::vector<Tip> tips;
  auto wedge = [&](int pl, int pi, int ql, int c, double sx, double sy, double lim) {
    const auto &P = D.loops[(size_t)pl], &Q = D.loops[(size_t)ql]; const int np = (int)P.seg.size(), nq = (int)Q.seg.size(), pa = P.seg[(size_t)pi].arc; const bool apart = pl != ql; for (const Tip& t : tips) if (t.pl == pl && (apart || t.pa == pa) && t.ql == ql && t.c == c && t.sx == sx && t.sy == sy && t.lim == lim) return t.is;
    int b = 0, e = 0, hint = pi; const bool shut = reach(pl, pi, apart, b, e); if (shut) { b = pi - np; e = pi + np + 1; }
    int side[2] = {0, 0}; for (int k = 0; k < 2; ++k) { UV a = pt(Q, nq, c); a.u += sx; a.v += sy; int of = -1; for (int j = 0; j < nq && !side[k]; ++j) { const int is = Q.seg[(size_t)mod(k ? c + j : c - 1 - j, nq)].arc; if (of < 0) of = is; if (is != of || (!apart && is == pa)) break;
      UV to = pt(Q, nq, k ? c + 1 + j : c - 1 - j); to.u += sx; to.v += sy; double E, F, G; D.metric(D.uvOf(to.u, to.v), E, F, G); auto dot = [&](double x, double y, double z, double w) { return E * x * z + F * (x * w + y * z) + G * y * w; }; const double gu = to.u - a.u, gv = to.v - a.v, len = std::sqrt(std::max(0.0, dot(gu, gv, gu, gv))); bool lost = false;
      for (double go = 2 * lim; !side[k]; go *= 2) { const double h = go < len ? go / len : 1; const UV x{a.u + h * gu, a.v + h * gv}; const Foot t = foot(pl, b, e, shut, x, hint, pi, E, F, G, lim); hint = t.piece;
        if (t.best > lim && !beside(ql, k ? c + j : c - 1 - j, pl, t.piece, t.best)) { if (t.end || !t.s) { lost = true; break; } side[k] = t.s; } if (go >= len) break; }
      if (lost) break; a = to; } }
    tips.push_back({pl, pa, ql, c, sx, sy, lim, side[0] != 0 && side[0] == side[1]}); return tips.back().is; };
  auto pass = [&](const S& p, const S& q, double sy, double lim) {
    const auto &P = D.loops[(size_t)p.loop], &Q = D.loops[(size_t)q.loop]; const bool apart = p.loop != q.loop; const int pa = P.seg[(size_t)p.i].arc, qa = Q.seg[(size_t)q.i].arc;
    int b = 0, e = 0, hint = q.i; const bool shut = reach(q.loop, q.i, apart, b, e); if (shut) { const bool winds = Q.q[(size_t)q.n].u != Q.q[0].u || Q.q[(size_t)q.n].v != Q.q[0].v; b = q.i - (winds ? q.n : q.n / 2); e = winds ? q.i + q.n + 1 : b + q.n + 1; }  // (all of it, with the place in the middle: one that goes round the surface lies elsewhere a turn on)
    auto keep = [&](int way, int n, int is, int by) { if (n < 2) return; const int lo = way ? p.i + 1 : p.i - n + 1; for (int m = lo; m < lo + n - 1; ++m) ring(p.loop).over[way][(size_t)mod(m, p.n)].push_back((int)walks.size()); walks.push_back({q.loop, pa, qa, is, by, p.sx - q.sx, sy, lim}); };  // (n pieces from p.i on, that one not from its start)
    int side[2] = {0, 0}; const double brim = lim / 3;
    const UV a0 = pt(P, p.n, p.i), a1 = pt(P, p.n, p.i + 1), c0 = pt(Q, q.n, q.i), c1 = pt(Q, q.n, q.i + 1); const double sx = p.sx - q.sx, du = a1.u - a0.u, dv = a1.v - a0.v, qu = c1.u - c0.u, qv = c1.v - c0.v, det = du * qv - dv * qu, tx = det != 0 ? std::min(1.0, std::max(0.0, ((c0.u - a0.u - sx) * qv - (c0.v - a0.v + sy) * qu) / det)) : 0.5; const UV mid{a0.u + sx + tx * du, a0.v - sy + tx * dv}; UV at0;  // where they cross
    for (int k = 0; k < 2; ++k) { bool clear = false; double tip[2] = {1e300, 1e300}; const UV E0 = pt(Q, q.n, b), E1 = pt(Q, q.n, e);  // tip: how near the walk came to the two ends of q
      // (an end of q that goes through by no more than the drawing is off and the tolerance only touches, where it is the tip of a wedge. How far it goes through is how far it lies from p, not how far along q the walk left it:
      // an edge that crosses the next one close to their corner is left beside the end as well)
      auto touches = [&](int by) { return ((by & 1) && tip[0] <= brim && wedge(p.loop, p.i, q.loop, b, q.sx - p.sx, sy, lim)) || ((by & 2) && tip[1] <= brim && wedge(p.loop, p.i, q.loop, e, q.sx - p.sx, sy, lim)); };
      for (int j = 0; j < p.n && !clear; ++j) { const int i = k ? p.i + 1 + j : p.i - j, over = k ? i - 1 : i; if (j && !apart && P.seg[(size_t)mod(over, p.n)].arc != pa) { keep(k, j, 0, 0); return false; }
      if (j) { bool known = false; for (const int wi : ring(p.loop).over[k][(size_t)mod(over, p.n)]) { const Walk w = walks[(size_t)wi]; if (w.ql == q.loop && (apart || (w.pa == pa && w.qa == qa)) && (lim == w.lim || std::max(lim, w.lim) <= 11 * tol) && std::fabs(w.sx - sx) + std::fabs(w.sy - sy) <= 1e-9 * (D.Tx + D.Ty)) { if (w.side && touches(w.by)) return false; side[k] = w.side; keep(k, j, w.side, w.by); known = true; break; } } if (known) { if (!side[k]) return false; clear = true; break; } }
      UV to = pt(P, p.n, i); to.u += p.sx - q.sx; to.v -= sy; if (!j) at0 = mid; D.metric(D.uvOf(to.u, to.v), E, F, G); const double gu = to.u - at0.u, gv = to.v - at0.v, len = std::sqrt(std::max(0.0, E * gu * gu + 2 * F * gu * gv + G * gv * gv));
       for (double go = 2 * lim; !clear; go *= 2) { const double h = go < len ? go / len : 1; const UV x{at0.u + h * gu, at0.v + h * gv}; if (!shut) for (int m = 0; m < 2; ++m) { const UV& y = m ? E1 : E0; const double ux = x.u - at0.u, uy = x.v - at0.v, wx = y.u - at0.u, wy = y.v - at0.v, dd = E * ux * ux + 2 * F * ux * uy + G * uy * uy, f = dd > 0 ? std::min(std::max((E * wx * ux + F * (wx * uy + wy * ux) + G * wy * uy) / dd, 0.0), 1.0) : 0, ex = wx - f * ux, ey = wy - f * uy; tip[m] = std::min(tip[m], std::sqrt(std::max(0.0, E * ex * ex + 2 * F * ex * ey + G * ey * ey))); }
        if (go >= len) at0 = to;  // (a long piece may cross the other again further on: small steps first)
        const Foot t = foot(q.loop, b, e, shut, x, hint, q.i, E, F, G, lim); hint = t.piece;
        if (t.best > lim && !beside(p.loop, over, q.loop, t.piece, t.best)) { int by = 0; if (!shut && !t.end) for (int m = 0; m < 2; ++m) { const UV& y = m ? E1 : E0; const double wx = t.at.u - y.u, wy = t.at.v - y.v; if (E * wx * wx + 2 * F * wx * wy + G * wy * wy <= brim * brim) by |= 1 << m; }
          if (t.end || !t.s) { keep(k, j + 1, 0, 0); return false; } if (touches(by)) return false; side[k] = t.s; clear = true; keep(k, j + 1, t.s, by); } if (go >= len) break; } } if (!clear) return false; }
    return side[0] != side[1]; };
  // one edge with itself: the two places solved for on the curve, so that a border that only comes near to itself is none
  auto loops = [&](const S& p, const S& q, double f, double g) { const auto &P = D.loops[(size_t)p.loop].seg[(size_t)p.i], &Q = D.loops[(size_t)q.loop].seg[(size_t)q.i]; const Arc& a = D.arcs[(size_t)P.arc]; if (a.c->kind == Curve::Line || a.c->kind == Curve::Circle || a.c->kind == Curve::Ellipse) return false; const double lo = std::min(a.t0, a.t1), hi = std::max(a.t0, a.t1), T = hi - lo; double s = P.ta + f * (P.tb - P.ta), t = Q.ta + g * (Q.tb - Q.ta); P3 ds, dt, x, y;
    for (int k = 0; k < 12; ++k) { x = a.c->eval(s, &ds); y = a.c->eval(t, &dt); const P3 r = y - x; const double A = dot(ds, ds), B = -dot(ds, dt), C = dot(dt, dt), u = dot(ds, r), w = -dot(dt, r), det = A * C - B * B; if (!(det > 1e-8 * A * C)) return false; const double a1 = (u * C - w * B) / det, b1 = (w * A - u * B) / det; s = std::min(hi, std::max(lo, s + a1)); t = std::min(hi, std::max(lo, t + b1)); if (std::fabs(a1) + std::fabs(b1) < 1e-13 * T) break; }
    x = a.c->eval(s, &ds); y = a.c->eval(t, &dt); if (dist(x, y) > 0.5 * tol || !(norm(cross(ds, dt)) > 1e-4 * norm(ds) * norm(dt)) || std::fabs(s - t) < 1e-6 * T || std::fabs(s - t) > (1 - 1e-6) * T) return false; double far = 0; for (double m : {0.25, 0.5, 0.75}) far = std::max(far, dist(a.c->eval(s + m * (t - s)), x)); if (!(far > 20 * tol)) return false; if (dist(a.c->eval(lo), a.c->eval(hi)) > 20 * tol) return true;  // (closed: what lies the other way round has to be a loop too, not the place where its end meets its start)
    far = 0; const double b0 = std::min(s, t), b1 = std::max(s, t), rest = T - (b1 - b0); for (double m : {0.25, 0.5, 0.75}) { double z = b1 + m * rest; if (z > hi) z -= T; far = std::max(far, dist(a.c->eval(z), x)); } return far > 20 * tol; };
  std::vector<std::vector<size_t>> acts((size_t)ns); for (size_t j = 0; j < v.size(); ++j) { const S& q = v[j]; const int k0 = stripe(q.y0), k1 = stripe(q.y1); for (int k = k0; k <= k1; ++k) { std::vector<size_t>& act = acts[(size_t)k]; size_t w = 0; for (size_t z = 0; z < act.size(); ++z) { const S& p = v[act[z]]; if (p.x1 < q.x0) continue; act[w++] = act[z]; if (ns > 1 && k != std::max(k0, stripe(p.y0))) continue; if (p.y1 < q.y0 || q.y1 < p.y0) { if (D.Ty == 0) continue; }
      if (p.loop == q.loop && (std::abs(p.i - q.i) <= 1 || std::abs(p.i - q.i) == p.n - 1)) continue; const bool self = D.loops[(size_t)p.loop].seg[(size_t)p.i].arc == D.loops[(size_t)q.loop].seg[(size_t)q.i].arc;
      if (near && !self && D.s->kind == Surf::Plane && circlesApart(*D.arcs[(size_t)D.loops[(size_t)p.loop].seg[(size_t)p.i].arc].c, *D.arcs[(size_t)D.loops[(size_t)q.loop].seg[(size_t)q.i].arc].c, tol)) continue;
      double sy = 0; if (D.Ty > 0) { sy = D.Ty * std::round((p.y0 + p.y1 - q.y0 - q.y1) / 2 / D.Ty); }
      const double ax = p.a->u + p.sx, ay = p.a->v, bx = p.b->u + p.sx, by = p.b->v, cx = q.a->u + q.sx, cy = q.a->v + sy, dx = q.b->u + q.sx, dy = q.b->v + sy; auto o = [](double x1, double y1, double x2, double y2, double x3, double y3) { return (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1); };
      // how deep: the least distance of an end from the other segment
      auto seg = [&](double px, double py, double x0, double y0, double x1, double y1) { const double ux = x1 - x0, uy = y1 - y0, wx = px - x0, wy = py - y0; const double dd = E * ux * ux + 2 * F * ux * uy + G * uy * uy, da = E * wx * ux + F * (wx * uy + wy * ux) + G * wy * uy; const double f = dd > 0 ? std::min(std::max(da / dd, 0.0), 1.0) : 0; const double ex = wx - f * ux, ey = wy - f * uy; return std::sqrt(std::max(0.0, E * ex * ex + 2 * F * ex * ey + G * ey * ey)); };
      auto ends = [&] { D.metric(D.uvOf(ax, ay), E, F, G); return std::min({seg(ax, ay, cx, cy, dx, dy), seg(bx, by, cx, cy, dx, dy), seg(cx, cy, ax, ay, bx, by), seg(dx, dy, ax, ay, bx, by)}); };
      auto rough = [&] { return !near->good(p.dev, tol, p.loop, p.i) || !near->good(q.dev, tol, q.loop, q.i); }; auto list = [&] { if (!near->good(p.dev, tol, p.loop, p.i)) near->add(D, p.loop, p.i); if (!near->good(q.dev, tol, q.loop, q.i)) near->add(D, q.loop, q.i); };
      // the pieces beside a corner: between them only the bit from the end of the one edge to the start of the next
      auto corner = [&] { if (p.loop != q.loop) return false; const int g = std::abs(p.i - q.i); if (g != 2 && g != p.n - 2) return false; const auto& l = D.loops[(size_t)p.loop]; const size_t m = (size_t)((g == 2 ? std::min(p.i, q.i) + 1 : std::max(p.i, q.i) + 1) % p.n); const double x = l.q[m + 1].u - l.q[m].u, y = l.q[m + 1].v - l.q[m].v; return std::sqrt(std::max(0.0, E * x * x + 2 * F * x * y + G * y * y)) <= 8 * tol; };
      const double o1 = o(ax, ay, bx, by, cx, cy), o2 = o(ax, ay, bx, by, dx, dy), o3 = o(cx, cy, dx, dy, ax, ay), o4 = o(cx, cy, dx, dy, bx, by); if (!((o1 > 0) != (o2 > 0) && (o3 > 0) != (o4 > 0))) {
        // (an edge that comes back over itself by less than the chords are off: the chords do not cross, the edge does)
        if (self && D.s->kind == Surf::Plane && p.dev + q.dev > 0 && std::abs(p.i - q.i) > 2 && loops(p, q, 0.5, 0.5)) { at = D.uvOf(ax, ay); return true; } if (near && !self && rough() && ends() <= p.dev + q.dev && !corner()) list(); continue; }
      if (self) { if (loops(p, q, o3 / (o3 - o4), o1 / (o1 - o2))) { at = D.uvOf(ax, ay); return true; } continue; }
      const double deep = ends(), lim = 3 * (p.dev + q.dev) + 6 * tol; const bool later = near && rough(); if (later && !corner()) { list(); continue; } if (deep > lim || pass(p, q, sy, lim) || pass(q, p, -sy, lim)) { if (!later) { at = D.uvOf(ax, ay); return true; } list(); } }
    act.resize(w); act.push_back(j); } }
  return false; }

// The polylines may cross where the curves only go by each other, and curves that cross may be drawn as polylines that do not, both where they are nearer than the
// polylines are off. So the pieces that come that near are drawn finer, sixteen times at a turn, till they can tell or are as good as the tolerance.
// A piece that gets no better by it stays as it is: its edge lies off the surface (a loose file, a border that was tried and is wrong), and cut on and on it would be four times as many at each turn
inline bool borderCrosses(const Domain& D, double tol, UV& at) {
  Near n; if (ringsCross(D, tol, at, &n)) return true; if (!n.any) return false; Domain F = D; std::vector<std::vector<char>> still; for (const auto& l : F.loops) still.emplace_back(l.seg.size(), 0);
  for (int turn = 0; turn < 8; ++turn) { bool cut = false;
    for (size_t l = 0; l < F.loops.size(); ++l) { Domain::Loop& O = F.loops[l]; std::vector<UV> q{O.q[0]}; std::vector<Domain::Seg> g; std::vector<char> st;
      for (size_t i = 0; i < O.seg.size(); ++i) { const Domain::Seg& z = O.seg[i]; if (!n.hit[l][i]) { q.push_back(O.q[i + 1]); g.push_back(z); st.push_back(still[l][i]); continue; }
        std::vector<UV> x{F.uvOf(O.q[i].u, O.q[i].v)}; std::vector<Domain::Seg> y; F.sag = std::max(z.dev / 25.6, 0.5 * tol); const Arc& A = F.arcs[(size_t)z.arc]; F.go(A, z.arc, z.loop, z.ta, z.tb, A.c->eval(z.ta), A.c->eval(z.tb), F.uvOf(O.q[i + 1].u, O.q[i + 1].v), 0, x, y); cut = true;
        const auto stays = [&](const Domain::Seg& w) { return !Near::fine(w.dev, tol) && w.dev > 0.25 * z.dev; }; if (std::all_of(y.begin(), y.end(), stays)) { q.push_back(O.q[i + 1]); g.push_back(z); st.push_back(1); continue; }
        for (size_t k = 0; k < y.size(); ++k) { q.push_back(F.xyOf(x[k + 1])); g.push_back(y[k]); st.push_back(stays(y[k])); } }
      O.q = std::move(q); O.seg = std::move(g); still[l] = std::move(st); }
    if (!cut) break; n = Near(); n.still = still; if (ringsCross(F, tol, at, &n)) return true; if (!n.any) return false; }
  n = Near(); n.still = still; n.last = true; return ringsCross(F, tol, at, &n); }

// f(i) gives what is wrong with part i, or nothing; the answer is that of the first part with a fault (or it throws what that part threw), as in a plain loop
template <class F> std::string firstFault(size_t n, bool worth, F f) {
  if (!worth || n < 2 || par::threads() < 2) { for (size_t i = 0; i < n; ++i) { std::string m = f(i); if (!m.empty()) return m; } return {}; }
  struct Fault { std::string m; }; try { par::each(n, [&](size_t i) { std::string m = f(i); if (!m.empty()) throw Fault{std::move(m)}; }); } catch (const Fault& x) { return x.m; } return {}; }


namespace fcheck {

// the shells: faces that hang together by their edges (a face without edges is one by itself). at[f]: the shell of face f; gives how many
inline int shellsOf(const Solid& S, std::vector<int>& at) {
  std::vector<int> g(S.f.size()), of(S.e.size(), -1); for (size_t i = 0; i < g.size(); ++i) g[i] = (int)i; auto root = [&](int i) { while (g[(size_t)i] != i) i = g[(size_t)i] = g[(size_t)g[(size_t)i]]; return i; };
  for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) { if (h.e < 0 || (size_t)h.e >= S.e.size()) continue; int& o = of[(size_t)h.e]; if (o < 0) o = (int)f; else g[(size_t)root((int)f)] = root(o); }
  at.assign(S.f.size(), -1); std::vector<int> id(S.f.size(), -1); int n = 0; for (size_t f = 0; f < S.f.size(); ++f) { int& k = id[(size_t)root((int)f)]; if (k < 0) k = n++; at[f] = k; } return n; }

// the faces of a solid as lines meet them
struct Rays {
  const Solid& S; double tol; std::vector<Box> box; std::vector<std::unique_ptr<std::pair<Domain, Patch>>> c;
  Rays(const Solid& s, double t) : S(s), tol(t), c(s.f.size()) { std::vector<Box> eb; for (const Edge& e : S.e) eb.push_back(edgeBox(e)); for (size_t f = 0; f < S.f.size(); ++f) { box.push_back(faceBox(S, (int)f, &eb)); box.back().grow(2 * tol); } }
  const std::pair<Domain, Patch>& at(int f) { auto& q = c[(size_t)f]; if (!q) { q.reset(new std::pair<Domain, Patch>()); q->first = faceDomain(S, f, 0, true); q->second.s = &S.f[(size_t)f].s; q->second.box = box[(size_t)f]; patchRange(q->first, q->second); } return *q; }
  // is p inside the shell of the faces F (how often a ray crosses them): 1 in, 0 out, -1 no ray from the direction `from` on meets all of them clearly
  int in(const std::vector<int>& F, const P3& p, int from) {
    static const P3 D[6] = {{0.5377, 0.6318, 0.5583}, {-0.7131, 0.2713, 0.6464}, {0.2117, -0.8893, 0.4053}, {0.3301, 0.1709, -0.9284}, {-0.4513, -0.5519, -0.7013}, {0.9107, -0.3307, 0.2473}};
    Box all; for (int f : F) { all.add(box[(size_t)f].lo); all.add(box[(size_t)f].hi); } { Box q; q.add(p); if (!q.meets(all)) return 0; } const double L = all.size() * 1.5 + 10 * tol;
    for (int k = from; k < 6; ++k) { const P3 d = unit(D[k]); Curve l; l.kind = Curve::Line; l.f.o = p; l.f.x = d; int n = 0; bool bad = false;
      for (int f : F) { double a = 0, b = L; if (!clipLine(p, d, box[(size_t)f], a, b)) continue; const auto& q = at(f); const CurveHits H = curveSurf(l, 0, L, q.second, tol); if (H.on) { bad = true; break; }
        for (const CurveHit& h : H.h) { const int w = q.first.where(h.p, 1.5 * tol); if (w < 0) continue; if (w == 0 || h.touch || h.t < 2 * tol) { bad = true; break; } ++n; } if (bad) break; }
      if (!bad) return n & 1; }
    return -1; } };

// what is wrong with the shells of a closed solid, or nothing (see fastCheck). Faces that cannot be measured: nothing is said here
// made: where to leave the rays (the faces as regions, their boxes) for whoever asks more of the same solid, or to take them from
typedef std::unique_ptr<Rays> RaysOf;
inline std::string shellFault(const Solid& S, RaysOf* made = nullptr) {
  std::vector<int> at; const int n = shellsOf(S, at); if (n < 2) return {};
  const Box b = fvol::edgeBox(S); const P3 c = (b.lo + b.hi) * 0.5; const double size = b.size(), tol = S.tol > 0 ? S.tol : 1e-7 * size;
  std::vector<double> vol((size_t)n, 0), area((size_t)n, 0); std::vector<Box> box((size_t)n); std::vector<std::vector<int>> faces((size_t)n);
  for (size_t f = 0; f < S.f.size(); ++f) { const fvol::FaceMeasure m = fvol::measureFace(S, S.f[f], c, size); if (!m.ok) return {}; const size_t k = (size_t)at[f]; vol[k] += m.vol3 / 3; faces[k].push_back((int)f);
    if (m.box.lo.x <= m.box.hi.x) { box[k].add(m.box.lo); box[k].add(m.box.hi); } else { const Box q = faceBox(S, (int)f); box[k].add(q.lo); box[k].add(q.hi); } }
  // (a shell said by its faces: "shell 1 (faces 4, 5, 9 and 3 more)")
  auto said = [&](int k) { std::string t = "shell " + std::to_string(k) + " (face" + (faces[(size_t)k].size() > 1 ? "s " : " "); for (size_t i = 0; i < faces[(size_t)k].size() && i < 3; ++i) t += (i ? ", " : "") + std::to_string(faces[(size_t)k][i]);
    if (faces[(size_t)k].size() > 3) t += " and " + std::to_string(faces[(size_t)k].size() - 3) + " more"; return t + ")"; };
  // (no volume: less than a 1000th of the tolerance times the surface of its box, thinner than that all over: a sheet and its back hold what rounding leaves.
  // A lens thinner than the tolerance is still one. A shell all within 100 tolerances is a speck, left to the tidying up of the Boolean)
  std::vector<char> speck((size_t)n, 0); for (int k = 0; k < n; ++k) { const P3 e = box[(size_t)k].hi - box[(size_t)k].lo; area[(size_t)k] = 2 * (e.x * e.y + e.y * e.z + e.z * e.x); speck[(size_t)k] = !(box[(size_t)k].size() > 100 * tol); }
  for (int k = 0; k < n; ++k) if (!speck[(size_t)k] && !(std::fabs(vol[(size_t)k]) > 1e-3 * tol * area[(size_t)k])) return said(k) + " holds no volume";
  bool near = false; for (int i = 0; i < n && !near; ++i) for (int j = 0; j < i && !near; ++j) { Box x = box[(size_t)i]; x.grow(2 * tol); near = x.meets(box[(size_t)j]); }
  if (!near) { for (int k = 0; k < n; ++k) if (vol[(size_t)k] < 0 && !speck[(size_t)k]) return said(k) + ", a void, lies outside every solid"; return {}; }
  RaysOf own; RaysOf& at0 = made ? *made : own; if (!at0) at0.reset(new Rays(S, tol)); Rays& R = *at0;
  // points of each shell: one well inside each face, larger faces first, then a grid over each face; only those in the box of another shell
  // are asked (at most 32 a shell: shells that cross are told by a point of the one in the material of the other)
  for (int j = 0; j < n; ++j) { if (speck[(size_t)j]) continue; const int want = vol[(size_t)j] > 0 ? 0 : 1; std::vector<int> F = faces[(size_t)j]; std::sort(F.begin(), F.end(), [&](int a, int e) { return R.box[(size_t)a].size() > R.box[(size_t)e].size(); });  // (larger faces first)
    std::vector<int> others; for (int i = 0; i < n; ++i) { if (i == j || speck[(size_t)i]) continue; Box x = box[(size_t)i]; x.grow(2 * tol); if (x.meets(box[(size_t)j])) others.push_back(i); } if (others.empty()) continue;
    auto inOther = [&](const P3& p) { for (int i : others) { Box x = box[(size_t)i]; x.grow(2 * tol); Box y; y.add(p); if (x.meets(y)) return true; } return false; };
    std::vector<P3> pts; for (int f : F) { UV q; P3 p; if (R.at(f).first.inside(q, p) && inOther(p)) pts.push_back(p); } const size_t well = pts.size();
    for (int f : F) { if (pts.size() >= 400) break; bool meets = false; for (int i : others) { Box x = box[(size_t)i]; x.grow(2 * tol); if (x.meets(R.box[(size_t)f])) meets = true; } if (!meets) continue; const Domain& D = R.at(f).first; double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
      const Surf& sf = *D.s; const bool whole = D.loops.empty();  // (a face with no border: all of a closed surface)
      if (whole) { if (sf.kind == Surf::Sphere) { lo[0] = 0; hi[0] = TWO_PI; lo[1] = -0.5 * PI; hi[1] = 0.5 * PI; } else if (sf.kind == Surf::Torus) { lo[0] = lo[1] = 0; hi[0] = hi[1] = TWO_PI; } else if (sf.kind == Surf::BSpline) { lo[0] = sf.ku.lo(); hi[0] = sf.ku.hi(); lo[1] = sf.kv.lo(); hi[1] = sf.kv.hi(); } }
      else { for (const auto& l : D.loops) for (const UV& q : l.q) { lo[0] = std::min(lo[0], q.u); hi[0] = std::max(hi[0], q.u); lo[1] = std::min(lo[1], q.v); hi[1] = std::max(hi[1], q.v); } if (D.Tx > 0) hi[0] = lo[0] + D.Tx; if (D.Ty > 0) hi[1] = lo[1] + D.Ty; }  // (round the whole turn: the face may be the other side of its borders)
      if (!(hi[0] > lo[0] && hi[1] > lo[1])) continue;
      for (int a = 0; a < 7; ++a) for (int b = 0; b < 7; ++b) { const double x = lo[0] + (hi[0] - lo[0]) * (a + 0.5) / 7, y = lo[1] + (hi[1] - lo[1]) * (b + 0.5) / 7; const UV w = whole ? UV{x, y} : D.uvOf(x, y); const P3 p = sf.eval(w.u, w.v); if (inOther(p) && (whole || D.whereUV(w, p, 2 * tol) > 0)) pts.push_back(p); } }
    const size_t step = std::max<size_t>(1, (pts.size() - std::min(pts.size(), well)) / 16); int tried = 0;
    for (size_t k = 0; k < pts.size() && tried < 32; k += k < well ? 1 : step) { const P3 p = pts[k]; ++tried;
      auto material = [&](int from) { int w = 0; for (int i : others) { Box x = box[(size_t)i]; x.grow(2 * tol); Box y; y.add(p); if (!x.meets(y)) continue; const int r = R.in(faces[(size_t)i], p, from); if (r < 0) return -99; w += r * (vol[(size_t)i] > 0 ? 1 : -1); } return w; };
      const int w = material(0); if (w == want) continue; const int w2 = w == -99 ? w : material(3); if (w2 == want) continue;  // (two rays of other directions say it)
      // a place where the shell only touches another, at a point or along a line: the point is on that one as well, and which side it is on is rounding. Eight points round it, so far off that
      // the two have parted by more than the tolerance unless they bend alike: where all of them are on the other one too, the two lie on one another there, and that is no touch,
      // but for two solids back to back: their faces look at one another there, and they share nothing. (No ray may tell a side at all where faces lie on one another: then this alone says it)
      const double off = std::max(1e-3 * size, 4 * std::sqrt(size * tol)); bool touch = false, upon = false; for (int i : others) for (int f : faces[(size_t)i]) { if (touch) break; Box y; y.add(p); if (!y.meets(R.box[(size_t)f])) continue; const Surf& sf = S.f[(size_t)f].s; const UV q = sf.nearest(p); if (!(dist(sf.eval(q.u, q.v), p) <= 2 * tol) || R.at(f).first.where(p, 2 * tol) < 0) continue;
        const Surf* own_ = nullptr; bool turned = false; for (int g : faces[(size_t)j]) { const Surf& sg = S.f[(size_t)g].s; const UV u = sg.nearest(p); if (dist(sg.eval(u.u, u.v), p) <= 2 * tol && R.at(g).first.where(p, 2 * tol) >= 0) { own_ = &sg; turned = dot(sg.normal(u.u, u.v) * (S.f[(size_t)g].flip ? -1 : 1), sf.normal(q.u, q.v) * (S.f[(size_t)f].flip ? -1 : 1)) < -0.999; break; } } if (!own_) continue;
        if (turned && vol[(size_t)i] > 0 && vol[(size_t)j] > 0) { touch = true; break; }
        const P3 m = sf.normal(q.u, q.v), ex = unit(cross(m, std::fabs(m.x) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0})), ey = cross(m, ex); for (int k8 = 0; k8 < 8 && !touch; ++k8) { const double w8 = 0.3 + k8 * PI / 4; P3 x = p + (ex * std::cos(w8) + ey * std::sin(w8)) * off; const UV u = own_->nearest(x); x = own_->eval(u.u, u.v); const UV v = sf.nearest(x); touch = dist(sf.eval(v.u, v.v), x) > 2 * tol; } if (!touch) upon = true; }
      if (touch || (w2 == -99 && !upon)) continue; if (w2 == -99) return said(j) + " lies on the walls of another shell";
      return vol[(size_t)j] > 0 ? said(j) + " lies in material of the others" : said(j) + ", a void, lies outside the material of the others"; } }
  return {}; }

// a face of a closed surface (a sphere, a torus, a free form closed round) has its region told by its flag alone: turned, it is the rest of the
// surface, and its edges are as good. Just inside such a face there is material, just outside none (rays as above, over all the faces); up to
// 12 of them, the largest first. (A solid all inside out, as a ball turned that a split gives as a part, is so at every face: its volume is
// below 0 and tells of it, not this)
inline std::string sideFault(const Solid& S, RaysOf* made = nullptr) {
  std::vector<int> F; const Box b = fvol::edgeBox(S); const double size = b.size(), tol = S.tol > 0 ? S.tol : 1e-7 * size; if (!(size > 0)) return {};
  for (size_t f = 0; f < S.f.size(); ++f) { const Surf& s = S.f[f].s; if (s.kind == Surf::Sphere || s.kind == Surf::Torus || (s.kind == Surf::BSpline && (s.closedU || s.closedV))) F.push_back((int)f); } if (F.empty()) return {};
  RaysOf own; RaysOf& at0 = made ? *made : own; if (!at0) at0.reset(new Rays(S, tol)); Rays& R = *at0; F.erase(std::remove_if(F.begin(), F.end(), [&](int f) { return !(R.box[(size_t)f].size() > 100 * tol); }), F.end());  // (specks: left to the tidying up)
  std::sort(F.begin(), F.end(), [&](int a, int e) { return R.box[(size_t)a].size() > R.box[(size_t)e].size(); }); if (F.size() > 12) F.resize(12);
  std::vector<int> all(S.f.size()); for (size_t f = 0; f < all.size(); ++f) all[f] = (int)f; const double far = std::min(50 * tol, 1e-3 * size);
  // how far from p, on the face `own`, along d the next face is (of its own face beyond 2 tolerances: p is on it), up to `far`
  auto gap = [&](int own, const P3& p, const P3& d) { double g = far; Curve l; l.kind = Curve::Line; l.f.o = p; l.f.x = d; Box q; q.add(p); q.add(p + d * far); q.grow(2 * tol);
    for (size_t f = 0; f < S.f.size(); ++f) { if (!q.meets(R.box[f])) continue; const auto& c = R.at((int)f); const CurveHits H = curveSurf(l, 0, far, c.second, tol); if (H.on && (int)f != own) return 0.0;
      for (const CurveHit& h : H.h) if (h.t < g && ((int)f != own || h.t > 2 * tol) && c.first.where(h.p, 1.5 * tol) >= 0) g = h.t; } return g; };
  for (int f : F) { UV q; P3 p; if (!R.at(f).first.inside(q, p)) continue; P3 n = S.f[(size_t)f].s.normal(q.u, q.v); if (S.f[(size_t)f].flip) n = n * -1.0; if (!(norm(n) > 0.5)) continue;
    auto wrong = [&](int from, double d) { const int i = R.in(all, p - n * d, from), o = R.in(all, p + n * d, from); return i < 0 || o < 0 ? -1 : (i == 1 && o == 0 ? 0 : 1); };
    const double d = 0.5 * std::min(gap(f, p, n * -1.0), gap(f, p, n)); if (!(d > 2 * tol)) continue;  // (halfway to the next face on either side; a part thinner than that is not told here)
    if (wrong(0, d) == 1 && wrong(3, d) == 1) { const double v = fastVolume(S); if (v < 0) return {}; return "face " + std::to_string(f) + " faces the wrong way: its material is not on its inner side"; } }
  return {}; }

// Two faces on one another within a quarter of the tolerance (not all of it: a Boolean leaves a true skin of 0.36 of it where the operands are that far off, and it is no fault), turned against each other. Of planes, cylinders, cones, balls and rings the surfaces themselves are compared first (few pairs
// are left), then a grid of points of the one is looked for in the other: found where they share more than about a 7th of the smaller either way. Where a free form is one of
// the two, the point farthest from the border of either is looked for in the other (spot): two that overlap only in part may get by. Such a point must be well away from the
// borders of both, for two sound faces that close to an edge like a blade come within the tolerance of one another beside it.
// A wall of two tolerances is a wall. Two shells of one solid may touch (a union of two that only do so gives them as they are): not told, unless the solid is to be one
struct Spot { P3 p; UV q; double clear = -1; UV lo{-1e300, -1e300}, hi{1e300, 1e300}; };  // lo, hi: the parameters the face goes over
struct Doubles {
  const Solid& S; const CheckOptions& opt; double tol; std::vector<Spot> spot; std::vector<Box> box, eb; std::vector<char> want, boxed; std::vector<int> at; std::vector<std::unique_ptr<Domain>> made; P3 c; bool any = false; double band = 0, near = 0;
  bool look(size_t f) const { return !opt.faces || (*opt.faces)[f]; }
  static bool free(const Face& f) { return f.s.kind == Surf::BSpline; }
  Doubles(const Solid& s, const CheckOptions& o) : S(s), opt(o), tol(s.tol), want(s.f.size(), 0), made(s.f.size()) { if (S.f.size() < 2) return; if (!(tol > 0)) tol = 1e-7 * fvol::edgeBox(S).size(); near = 0.25 * tol; c = S.v.empty() ? S.f[0].s.f.o : S.v[0].p;
    bool fr = false; for (const Face& f : S.f) fr = fr || free(f); if (!fr) return; Box all; eb.resize(S.e.size()); for (size_t e = 0; e < S.e.size(); ++e) { eb[e] = edgeBox(S.e[e]); all.add(eb[e].lo); all.add(eb[e].hi); } band = std::sqrt(8 * tol * all.size()); for (size_t f = 0; f < S.f.size(); ++f) boxAt(f);
    for (size_t f = 0; f < S.f.size(); ++f) if (free(S.f[f])) for (size_t g = 0; g < S.f.size(); ++g) { if (g == f || (!look(f) && !look(g)) || (want[f] && want[g])) continue; if (wide(shared(box[f], box[g]), band)) want[f] = want[g] = 1; }
    spot.resize(S.f.size()); any = true; }
  const Box& boxAt(size_t f) { if (box.empty()) { box.resize(S.f.size()); boxed.assign(S.f.size(), 0); } if (!boxed[f]) { boxed[f] = 1; const Face& F = S.f[f]; box[f] = F.s.kind == Surf::Sphere || F.s.kind == Surf::Torus ? surfBox(F.s) : faceBox(S, (int)f, eb.empty() ? nullptr : &eb); } return box[f]; }
  // what two boxes share; two faces that share an area do so over more than one of its sides (neighbours along a straight edge share a line)
  Box shared(const Box& x, const Box& y) const { Box m; m.lo = {std::max(x.lo.x, y.lo.x) - tol, std::max(x.lo.y, y.lo.y) - tol, std::max(x.lo.z, y.lo.z) - tol}; m.hi = {std::min(x.hi.x, y.hi.x) + tol, std::min(x.hi.y, y.hi.y) + tol, std::min(x.hi.z, y.hi.z) + tol}; return m; }
  static bool wide(const Box& m, double d) { const P3 e = m.hi - m.lo; if (!(e.x > 0 && e.y > 0 && e.z > 0)) return false; return (e.x > d) + (e.y > d) + (e.z > d) > 1; }
  // a point well inside: as Domain::inside, over fewer lines
  static bool well(const Domain& D, Spot& x) { x.clear = -1; if (!D.loops.empty() && D.Tx == 0 && D.Ty == 0) { double lo = 1e300, hi = -1e300; for (const auto& l : D.loops) for (const UV& q : l.q) { lo = std::min(lo, q.u); hi = std::max(hi, q.u); }
      std::vector<Domain::Cross> r; for (double f : {0.4871, 0.2713, 0.7391}) { const double at = lo + f * (hi - lo); D.lines(at, r); double a = 0, b = 0; for (size_t i = 0; i + 1 < r.size(); ++i) if (r[i].dir * D.left > 0 && r[i + 1].dir * D.left < 0 && r[i + 1].y - r[i].y > b - a) { a = r[i].y; b = r[i + 1].y; } if (!(b > a)) continue; const UV q{at, 0.5 * (a + b)}; const double c = D.clearance(q); if (c > x.clear) { x.clear = c; x.q = D.uvOf(q.u, q.v); } }
      if (x.clear > 0) { x.p = D.s->eval(x.q.u, x.q.v); return true; } }
    if (!D.inside(x.q, x.p, &x.clear)) x.clear = -1; return x.clear > 0; }
  void take(size_t f, const Domain& D) { if (!any || !want[f]) return; well(D, spot[f]); if (!free(S.f[f]) || D.loops.empty() || D.Tx > 0 || D.Ty > 0) return; Spot& x = spot[f]; UV a{1e300, 1e300}, b{-1e300, -1e300}; for (const auto& l : D.loops) for (const UV& y : l.q) { const UV q = D.uvOf(y.u, y.v); a = {std::min(a.u, q.u), std::min(a.v, q.v)}; b = {std::max(b.u, q.u), std::max(b.v, q.v)}; }
    const double du = 0.05 * (b.u - a.u), dv = 0.05 * (b.v - a.v); x.lo = {a.u - du, a.v - dv}; x.hi = {b.u + du, b.v + dv}; }  // (while the domain is at hand)
  const Domain& dom(size_t f) { if (opt.domains && (*opt.domains)[f]) return *(*opt.domains)[f]; auto& d = made[f]; if (!d) d.reset(new Domain(faceDomain(S, (int)f, 0, true))); return *d; }
  void own(size_t f, Domain&& D) { made[f].reset(new Domain(std::move(D))); }  // (the same that dom() would make: of the same face, as fine)
  P3 out(size_t f, const UV& q) const { const P3 n = S.f[f].s.normal(q.u, q.v); return S.f[f].flip ? n * -1.0 : n; }
  // may p be within the tolerance of the free form of face g: each piece of it between knots lies in the box of its own control points (its weights are above 0). The pieces are those the face goes over
  struct Net { Knots k[2]; int n[2]; std::vector<std::array<double, 4>> c; std::array<double, 4>& at(int i, int j) { return c[(size_t)(i * n[1] + j)]; } };
  typedef std::array<double, 4> H4; struct Bit { Box b; std::vector<P3> c; int i = 0, j = 0; std::vector<H4> z; }; std::vector<std::vector<Bit>> hull; std::vector<Net> whole;  // c: the control points, seen from the middle of the box, where there are any
  bool nearFree(const P3& p, size_t g) { if (hull.empty()) { hull.resize(S.f.size()); whole.resize(S.f.size()); } auto& h = hull[g]; const Surf& s = S.f[g].s;
    if (h.empty()) { for (double w : s.w) if (!(w > 0)) { h.push_back({box[g], {}}); h[0].b.grow(tol); return true; } const Spot& x = spot[g]; const double lo[2] = {x.lo.u, x.lo.v}, hi[2] = {x.hi.u, x.hi.v};
      Net N; N.k[0] = s.ku; N.k[1] = s.kv; N.n[0] = s.ku.count(); N.n[1] = s.kv.count(); N.c.resize(s.cp.size()); for (size_t i = 0; i < s.cp.size(); ++i) { const double w = s.w.empty() ? 1 : s.w[i]; N.c[i] = {s.cp[i].x * w, s.cp[i].y * w, s.cp[i].z * w, w}; }
      auto in = [&](int d, int i) { const auto& t = N.k[d].t; return t[(size_t)i + 1] > t[(size_t)i] && !(t[(size_t)i] > hi[d]) && !(t[(size_t)i + 1] < lo[d]); };
      const int pu = N.k[0].deg, pv = N.k[1].deg; for (int i = pu; i < N.n[0]; ++i) if (in(0, i)) for (int j = pv; j < N.n[1]; ++j) if (in(1, j)) { Bit x; for (int a = i - pu; a <= i; ++a) for (int e = j - pv; e <= j; ++e) { const auto& q = N.at(a, e); x.c.push_back(P3{q[0], q[1], q[2]} * (1 / q[3])); x.b.add(x.c.back()); } const P3 m = (x.b.lo + x.b.hi) * 0.5; for (P3& q : x.c) q = q - m; x.b.grow(1.001 * tol); x.i = i; x.j = j; h.push_back(std::move(x)); } if (h.empty()) { h.push_back({box[g], {}}); h[0].b.grow(tol); } whole[g] = std::move(N); }
    // (in the box, and all the same on one side of a plane with every control point on the other, more than the tolerance off: across the way from the middle to p, and across the thinnest way of the piece)
    for (Bit& x : h) { const Box& b = x.b; if (!(p.x >= b.lo.x && p.x <= b.hi.x && p.y >= b.lo.y && p.y <= b.hi.y && p.z >= b.lo.z && p.z <= b.hi.z)) continue; if (x.c.empty()) return true; const P3 e = p - (b.lo + b.hi) * 0.5, c = cross(x.c.back() - x.c.front(), x.c[(size_t)S.f[g].s.kv.deg] - x.c[x.c.size() - 1 - (size_t)S.f[g].s.kv.deg]); bool off = false;
      for (const P3& d : {c, e}) { const double n = norm(d); if (!(n > 0)) continue; double lo = 1e300, hi = -1e300; for (const P3& q : x.c) { const double y = dot(q, d); lo = std::min(lo, y); hi = std::max(hi, y); } const double y = dot(e, d), z = (1.001 * tol + 1e-14 * (norm(b.lo) + norm(b.hi))) * n; if (y > hi + z || y < lo - z) { off = true; break; } } if (!off && !split(x, whole[g], p)) return true; } return false; }
  // Where the hull of a piece does not tell, the hulls of its parts may: it is halved the way it is longer, as a Bezier piece, and so again where p may still be in a part. Yes only where every part keeps p more than the tolerance off
  // (then the nearest place is farther than that, too). 40 parts at most: a point that is on it is soon left to the search
  static void bezier(const Knots& k, int span, const H4* q, size_t step, H4* o) { const int p = k.deg; const double *t = k.t.data(), a = t[span], b = t[span + 1]; H4 d[26]; for (int j = 0; j <= p; ++j) { for (int i = 0; i <= p; ++i) d[i] = q[(size_t)i * step]; for (int r = 1; r <= p; ++r) { const double x = r <= p - j ? a : b; for (int i = p; i >= r; --i) { const int at = span - p + i; const double f = (x - t[at]) / (t[at + p - r + 1] - t[at]); for (size_t z = 0; z < 4; ++z) d[i][z] = (1 - f) * d[i - 1][z] + f * d[i][z]; } } o[(size_t)j * step] = d[p]; } }
  bool split(Bit& x, Net& N, const P3& p) const { const size_t nu = (size_t)N.k[0].deg + 1, nv = (size_t)N.k[1].deg + 1, m = nu * nv; if (m > 64) return false; if (x.z.empty()) { std::vector<H4> a(m), b(m); x.z.resize(m); for (size_t i = 0; i < nu; ++i) for (size_t j = 0; j < nv; ++j) a[i * nv + j] = N.at(x.i - (int)nu + 1 + (int)i, x.j - (int)nv + 1 + (int)j); for (size_t i = 0; i < nu; ++i) bezier(N.k[1], x.j, &a[i * nv], 1, &b[i * nv]); for (size_t j = 0; j < nv; ++j) bezier(N.k[0], x.i, &b[j], nv, &x.z[j]); }
    H4 st[8][64]; int depth[8], n = 1, left = 40; std::copy(x.z.begin(), x.z.end(), st[0]); depth[0] = 0; const double far = 1.001 * tol, eps = 1e-14 * (norm(x.b.lo) + norm(x.b.hi) + norm(p));
    while (n) { if (!left--) return false; const H4* const c = st[--n]; const int deep = depth[n]; P3 q[64]; Box b; for (size_t i = 0; i < m; ++i) { if (!(c[i][3] > 0)) return false; q[i] = P3{c[i][0], c[i][1], c[i][2]} * (1 / c[i][3]); b.add(q[i]); } const double r = far + eps; if (p.x < b.lo.x - r || p.x > b.hi.x + r || p.y < b.lo.y - r || p.y > b.hi.y + r || p.z < b.lo.z - r || p.z > b.hi.z + r) continue;
      const P3 e = p - (b.lo + b.hi) * 0.5, w = cross(q[m - 1] - q[0], q[nv - 1] - q[m - nv]); bool off = false; for (const P3& d : {w, e}) { const double l = norm(d); if (!(l > 0)) continue; double lo = 1e300, hi = -1e300; for (size_t i = 0; i < m; ++i) { const double y = dot(q[i] - p, d); lo = std::min(lo, y); hi = std::max(hi, y); } if (lo > r * l || hi < -r * l) { off = true; break; } } if (off) continue;
      if (deep == 6 || n + 2 > 8) return false; double lu = 0, lv = 0; for (size_t j = 0; j < nv; ++j) lu = std::max(lu, dist(q[j], q[m - nv + j])); for (size_t i = 0; i < nu; ++i) lv = std::max(lv, dist(q[i * nv], q[i * nv + nv - 1])); const bool alongV = lv >= lu; const size_t k = alongV ? nv : nu, step = alongV ? 1 : nv, rows = alongV ? nu : nv, over = alongV ? nv : 1; H4 A[64], B[64];
      for (size_t i = 0; i < rows; ++i) { H4 d[64]; for (size_t j = 0; j < k; ++j) d[j] = c[i * over + j * step]; for (size_t j = 0; j < k; ++j) { A[i * over + j * step] = d[0]; B[i * over + (k - 1 - j) * step] = d[k - 1 - j]; for (size_t h = 0; h + 1 < k - j; ++h) for (size_t z = 0; z < 4; ++z) d[h][z] = 0.5 * (d[h][z] + d[h + 1][z]); } }
      std::copy(A, A + m, st[n]); depth[n++] = deep + 1; std::copy(B, B + m, st[n]); depth[n++] = deep + 1; } return true; }
  // is the point p of face f, with the normal n, on the face g and there turned against it, more than `band` from its border
  bool on(const P3& p, const P3& n, size_t g, double band) { const Surf& s = S.f[g].s; if (free(S.f[g]) && !nearFree(p, g)) return false; const UV w = s.nearest(p); if (!(dist(s.eval(w.u, w.v), p) <= near) || !(dot(out(g, w), n) < -0.999)) return false; return dom(g).whereUV(w, p, band) > 0; }
  bool one(size_t f, size_t g) { if (opt.one) return true; if (at.empty()) shellsOf(S, at); return at[f] == at[g]; }
  // the surfaces, not free, are one within the tolerance as far as the box b goes
  bool same(const Surf& a, const Surf& b, const Box& w) const { if (a.kind != b.kind) return false; const P3 m = (w.lo + w.hi) * 0.5; const double h = 0.5 * w.size(), lean = norm(cross(a.f.z, b.f.z)) * h; auto axis = [&] { const P3 x = a.f.o + a.f.z * dot(m - a.f.o, a.f.z), d = x - b.f.o; return norm(d - b.f.z * dot(d, b.f.z)) <= near && lean <= near; };
    switch (a.kind) { case Surf::Plane: { const P3 x = m - a.f.z * dot(m - a.f.o, a.f.z); return std::fabs(dot(x - b.f.o, b.f.z)) <= near && lean <= near; }
      case Surf::Cylinder: return std::fabs(a.r - b.r) <= near && axis(); case Surf::Sphere: return std::fabs(a.r - b.r) <= near && dist(a.f.o, b.f.o) <= near; case Surf::Torus: return std::fabs(a.r - b.r) <= near && std::fabs(a.r2 - b.r2) <= near && dist(a.f.o, b.f.o) <= near && norm(cross(a.f.z, b.f.z)) * a.r <= near;
      case Surf::Cone: { const P3 p = a.f.o - a.f.z * (a.r / std::tan(a.r2)), q = b.f.o - b.f.z * (b.r / std::tan(b.r2)); return dist(p, q) <= near && std::fabs(std::fabs(a.r2) - std::fabs(b.r2)) * (dist(p, m) + h) <= near && norm(cross(a.f.z, b.f.z)) * (dist(p, m) + h) <= near; } default: return false; } }
  static double key(const Surf& s, const P3& c) { return s.kind == Surf::Plane ? std::fabs(dot(c - s.f.o, s.f.z)) : s.kind == Surf::Cone ? std::fabs(s.r2) : s.r; }
  // places spread over the face; whether one is in it, clear of its border, is asked only when it matters (in: -1 not asked yet)
  struct Dot { P3 p; UV q; int in; }; std::vector<std::unique_ptr<std::vector<Dot>>> dots;
  std::vector<Dot>& over(size_t f) { if (dots.empty()) dots.resize(S.f.size()); if (dots[f]) return *dots[f]; dots[f].reset(new std::vector<Dot>()); auto& r = *dots[f]; const Domain& D = dom(f); Spot x; if (well(D, x) && x.clear > 4 * tol) r.push_back({x.p, x.q, 1}); if (D.loops.empty()) return r;
    double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (const auto& l : D.loops) for (const UV& x : l.q) { lo[0] = std::min(lo[0], x.u); hi[0] = std::max(hi[0], x.u); lo[1] = std::min(lo[1], x.v); hi[1] = std::max(hi[1], x.v); } if (D.Tx > 0) hi[0] = std::min(hi[0], lo[0] + D.Tx); if (D.Ty > 0) hi[1] = std::min(hi[1], lo[1] + D.Ty);
    for (int a = 0; a < 7; ++a) for (int b = 0; b < 7; ++b) { const UV z = D.uvOf(lo[0] + (hi[0] - lo[0]) * (a + 0.5) / 7, lo[1] + (hi[1] - lo[1]) * (b + 0.5) / 7); r.push_back({D.s->eval(z.u, z.v), z, -1}); } return r; }
  bool grid(size_t f, size_t g, const Box& w) { for (Dot& d : over(f)) { Box b; b.add(d.p); if (d.in == 0 || !b.meets(w)) continue; if (d.in < 0) d.in = dom(f).whereUV(d.q, d.p, 4 * tol) > 0; if (d.in && on(d.p, out(f, d.q), g, 4 * tol)) return true; } return false; }
  std::string fault() { if (S.f.size() < 2) return {}; auto said = [](size_t f, size_t g) { return "faces " + std::to_string(std::min(f, g)) + " and " + std::to_string(std::max(f, g)) + " lie on one another, turned against each other"; };
    struct K { int kind; double k; size_t f; }; std::vector<K> v; for (size_t f = 0; f < S.f.size(); ++f) if (!free(S.f[f])) v.push_back({(int)S.f[f].s.kind, key(S.f[f].s, c), f}); std::sort(v.begin(), v.end(), [](const K& a, const K& b) { return a.kind != b.kind ? a.kind < b.kind : a.k != b.k ? a.k < b.k : a.f < b.f; });
    for (size_t i = 0; i < v.size(); ++i) { const double w = v[i].kind == Surf::Cone ? 1e-6 : 10 * tol; for (size_t j = i + 1; j < v.size() && v[j].kind == v[i].kind && v[j].k - v[i].k <= w; ++j) { const size_t f = v[i].f, g = v[j].f; if (!look(f) && !look(g)) continue; const Surf &a = S.f[f].s, &b = S.f[g].s;
        if (a.kind == Surf::Plane && dot(a.f.z, b.f.z) * (S.f[f].flip != S.f[g].flip ? -1 : 1) > -0.999) continue; const Box m = shared(boxAt(f), boxAt(g)); if (!wide(m, 8 * tol) || !same(a, b, m) || !one(f, g)) continue; if (grid(f, g, m) || grid(g, f, m)) return said(f, g); } }
    if (any) { for (size_t f = 0; f < S.f.size(); ++f) { const Spot& x = spot[f]; if (!(x.clear > band)) continue; const P3 n = out(f, x.q); Box b; b.add(x.p); b.grow(tol); for (size_t g = 0; g < S.f.size(); ++g) if (g != f && (free(S.f[f]) || free(S.f[g])) && b.meets(box[g]) && on(x.p, n, g, band) && one(f, g)) return said(f, g); } }
    return {}; } };

// what is wrong with S as one solid (CheckOptions::one), or nothing
inline std::string oneSolidFault(const Solid& S) { RaysOf R; std::string bad = shellFault(S, &R); if (bad.empty()) bad = sideFault(S, &R); return bad; }
}  // namespace fcheck

inline bool fastCheck(const Solid& S, std::string* why = nullptr, const CheckOptions& opt = {}) {
  auto no = [&](const std::string& m) { if (why) *why = m; return false; }; auto num = [](size_t i) { return std::to_string(i); };
  std::vector<int> use[2] = {std::vector<int>(S.e.size(), -1), std::vector<int>(S.e.size(), -1)};  // the half-edge that runs with / against the edge
  struct H { int e; bool rev; int next, face; }; std::vector<H> h; double tol = S.tol;
  for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) { if (r.h.empty()) { if (r.pole < 0 || (size_t)r.pole >= S.v.size()) return no("face " + num(f) + ": an empty ring"); continue; } const int b = (int)h.size(), n = (int)r.h.size();
      for (int i = 0; i < n; ++i) { const Half& x = r.h[(size_t)i]; if (x.e < 0 || (size_t)x.e >= S.e.size()) return no("face " + num(f) + ": no such edge"); if (use[x.rev][(size_t)x.e] >= 0) return no("edge " + num((size_t)x.e) + " is used twice the same way"); use[x.rev][(size_t)x.e] = b + i; h.push_back({x.e, x.rev, b + (i + 1) % n, (int)f}); } }
  auto from = [&](const H& x) { const Edge& e = S.e[(size_t)x.e]; return x.rev ? e.v1 : e.v0; }; auto to = [&](const H& x) { const Edge& e = S.e[(size_t)x.e]; return x.rev ? e.v0 : e.v1; };
  for (size_t e = 0; e < S.e.size(); ++e) { if (!opt.sheet && (use[0][e] < 0) != (use[1][e] < 0)) return no("edge " + num(e) + " is used once"); if (use[0][e] < 0 && use[1][e] < 0) return no("edge " + num(e) + " is not used"); }
  for (const H& x : h) if (to(x) != from(h[(size_t)x.next])) return no("face " + num((size_t)x.face) + ": a ring does not hang together");
  // a ring that only goes along its edges and back (each of them in it as often one way as the other): it bounds nothing, though each edge is used twice.
  // Not so the seam of a closed surface (a ball bounded by its seam: down one side of it, up the other): every edge of the ring lies on a seam
  for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) {
    if (r.h.empty() || r.h.size() % 2) continue;
    bool back = true; for (const Half& x : r.h) { int fw = 0, bw = 0; for (const Half& y : r.h) if (y.e == x.e) ++(y.rev ? bw : fw); if (fw != bw) { back = false; break; } }
    if (!back) continue;
    const Surf& sf = S.f[f].s; const double size = fvol::edgeBox(S).size(); bool seam = sf.periodicU() || sf.periodicV();
    for (const Half& x : r.h) { const Edge& e = S.e[(size_t)x.e]; const double tol = std::max(e.tol, 1e-7 * size);
      for (int k = 1; k <= 5 && seam; ++k) { const P3 p = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 6); const UV q = sf.nearest(p, nullptr);
        const bool onU = sf.periodicU() && dist(sf.eval(sf.kind == Surf::BSpline ? sf.ku.lo() : 0.0, q.v), p) <= tol;
        const bool onV = sf.periodicV() && dist(sf.eval(q.u, sf.kind == Surf::BSpline ? sf.kv.lo() : 0.0), p) <= tol;
        seam = onU || onV; } }
    if (seam) continue;
    return no("face " + num(f) + ": a ring only goes along its edges and back"); }
  const std::vector<char>* only = opt.faces; auto look = [&](int f) { return f >= 0 && (!only || (*only)[(size_t)f]); };
  double cost = 0; for (size_t f = 0; f < S.f.size(); ++f) if (look((int)f)) for (const Ring& r : S.f[f].rings) cost += (double)r.h.size() * (S.f[f].s.kind == Surf::BSpline ? 30 : 2); const bool worth = cost > 200;  // (microseconds, roughly)
  std::string bad = firstFault(S.e.size(), worth, [&](size_t e) -> std::string { const int fa = use[0][e] < 0 ? -1 : h[(size_t)use[0][e]].face, fb_ = use[1][e] < 0 ? -1 : h[(size_t)use[1][e]].face; if (!look(fa) && !look(fb_)) return {}; const Edge& E = S.e[e]; const double lim = opt.slack * std::max(tol, E.tol); if (!(E.t1 > E.t0)) return ("edge " + num(e) + ": an empty range");
    if (dist(E.c.eval(E.t0), S.v[(size_t)E.v0].p) > opt.slack * std::max({tol, E.tol, S.v[(size_t)E.v0].tol}) || dist(E.c.eval(E.t1), S.v[(size_t)E.v1].p) > opt.slack * std::max({tol, E.tol, S.v[(size_t)E.v1].tol})) return ("edge " + num(e) + ": an end is not at its vertex");
    for (int f : {fa, fb_}) { if (!look(f)) continue; const Surf& sf = S.f[(size_t)f].s; Follow line(sf); UV q; bool have = false; for (double k : {0.21, 0.5, 0.83}) { const double t = E.t0 + k * (E.t1 - E.t0); const P3 p = E.c.eval(t); if (have && line.at(t, p, q)) continue; q = sf.nearest(p, have ? &q : nullptr); double d = dist(sf.eval(q.u, q.v), p); if (!(d <= lim) && have) { q = sf.nearest(p); d = dist(sf.eval(q.u, q.v), p); } // (from far away the search may end in another valley. On a face like a needle even the search from everywhere may: then from where other places of the edge are)
        for (double z : {0.5, 0.35, 0.65, 0.1, 0.9}) { if (d <= lim) break; const P3 y = E.c.eval(E.t0 + z * (E.t1 - E.t0)); UV w = sf.nearest(y); if (dist(sf.eval(w.u, w.v), y) > lim) continue; for (int i = 1; i <= 8; ++i) w = sf.nearest(E.c.eval(E.t0 + (z + (k - z) * i / 8) * (E.t1 - E.t0)), &w); const double e2 = dist(sf.eval(w.u, w.v), p); if (e2 < d) { d = e2; q = w; } } have = true;
      if (!(d <= lim)) return ("edge " + num(e) + " is off face " + num((size_t)f) + " by " + std::to_string(d / tol) + " tol"); if (!line.c && line.eps <= lim) line.from(E.c, t, q); } } return {}; });
  if (!bad.empty()) return no(bad);
  // a point that stands for a side of a face: the tip of a cone, a pole. No edge ends there, so nothing above has looked at it
  for (size_t f = 0; f < S.f.size(); ++f) if (look((int)f)) for (const Ring& r : S.f[f].rings) if (r.h.empty()) { const Vertex& v = S.v[(size_t)r.pole]; const Surf& s = S.f[f].s; double d; if (s.kind == Surf::Cone) d = dist(v.p, s.f.o - s.f.z * (s.r / std::tan(s.r2))); else if (s.kind == Surf::Sphere) d = std::min(dist(v.p, s.f.o + s.f.z * s.r), dist(v.p, s.f.o - s.f.z * s.r)); else { const UV q = s.nearest(v.p); d = dist(s.eval(q.u, q.v), v.p); } if (!(d <= opt.slack * std::max(tol, v.tol))) return no("vertex " + num((size_t)r.pole) + ": the tip of face " + num(f) + " is not there"); }
  // a cone on both sides of its tip: two cones that touch there, no face
  for (size_t f = 0; f < S.f.size(); ++f) if (look((int)f) && S.f[f].s.kind == Surf::Cone) { const Surf& s = S.f[f].s; const double k = std::tan(s.r2); double lo = 0, hi = 0, lim = opt.slack * tol; for (const Ring& r : S.f[f].rings) for (const Half& x : r.h) { const Edge& E = S.e[(size_t)x.e]; lim = std::max(lim, opt.slack * E.tol); for (double q : {0.0, 0.35, 0.7}) { const double w = s.r + k * s.f.local(E.c.eval(E.t0 + q * (E.t1 - E.t0))).z; lo = std::min(lo, w); hi = std::max(hi, w); } } if (lo < -4 * lim && hi > 4 * lim) return no("face " + num(f) + ": a cone on both sides of its tip"); }
  if (opt.fans && !opt.sheet) {  // the half-edges that leave a vertex, one fan: next of the twin of ...
    std::vector<int> prev(h.size()); for (size_t i = 0; i < h.size(); ++i) prev[(size_t)h[i].next] = (int)i; std::vector<int> deg(S.v.size(), 0), first(S.v.size(), -1); for (size_t i = 0; i < h.size(); ++i) { const int v = from(h[i]); ++deg[(size_t)v]; first[(size_t)v] = (int)i; }
    for (const Face& f : S.f) for (const Ring& r : f.rings) if (r.h.empty() && deg[(size_t)r.pole] > 0) return no("vertex " + num((size_t)r.pole) + ": two parts touch at a point");
    for (size_t v = 0; v < S.v.size(); ++v) { if (deg[v] == 0) continue; int n = 0, i = first[v]; do { const int p = prev[(size_t)i]; i = use[!h[(size_t)p].rev][(size_t)h[(size_t)p].e]; ++n; } while (i != first[v] && n <= deg[v]); if (n != deg[v]) return no("vertex " + num(v) + ": two parts touch at a point"); } }
  std::unique_ptr<fcheck::Doubles> twice; if (!opt.sheet) twice.reset(new fcheck::Doubles(S, opt));
  bad = firstFault(S.f.size(), worth, [&](size_t f) -> std::string { if (!look((int)f) || S.f[f].rings.empty()) return {}; const Domain* const had = opt.domains ? (*opt.domains)[f] : nullptr; Domain mine; if (!had) mine = faceDomain(S, (int)f, 0, true); const Domain* now = had ? had : &mine; if (now->loops.empty()) return {}; const Surf::Kind k = S.f[f].s.kind; const bool plain = k == Surf::Plane || k == Surf::Cylinder || (k == Surf::Cone && S.f[f].s.r2 > 0) || (k == Surf::BSpline && now->Ty == 0 && now->yHigh() > 1e299);
    const double rough = now->sag; for (double finer : {rough / 64, rough / 4096}) if (!now->settled || (plain && now->topIn)) { mine = faceDomain(S, (int)f, finer, true); now = &mine; if (mine.loops.empty()) return {}; } const Domain& D = *now;  // (a sickle flatter than the polylines are good for)
    if (D.Ty == 0 && D.Tx > 0) { int w = 0; for (const Domain::Loop& l : D.loops) w += std::abs(l.wx); const bool above = D.topIn, below = D.topIn != (w % 2 == 1); if ((above && D.yHigh() > 1e299) || (below && D.yLow() < -1e299)) return ("face " + num(f) + ": the border runs the wrong way round"); }  // (a face that goes on above or below all of its border: only where the surface comes to a point there)
    if (!D.settled) return ("face " + num(f) + ": the border runs both ways round"); double lt = tol; auto wide = [&](int e) { const Edge& E = S.e[(size_t)e]; lt = std::max({lt, E.tol, S.v[(size_t)E.v0].tol, S.v[(size_t)E.v1].tol}); }; if (&D == had) { for (const Ring& r : S.f[f].rings) for (const Half& x : r.h) wide(x.e); } else for (const Arc& a : D.arcs) wide(a.id);  // (at a vertex the edges may run past each other by as much as they miss it)
    if (k == Surf::Cylinder || k == Surf::Torus) { int wx = 0, wy = 0; for (const Domain::Loop& l : D.loops) { wx += l.wx; wy += l.wy; } if (wx || wy) return ("face " + num(f) + ": the border goes round the surface"); }  // (what bounds a piece of such a surface goes round it as often one way as the other)
    if (plain && D.topIn) return ("face " + num(f) + ": the border runs the wrong way round");
    { int w = 0; for (const auto& l : D.loops) w += l.wx; if (w != 0 && (k == Surf::Cylinder || k == Surf::Torus || k == Surf::BSpline)) { bool polar = false; if (k == Surf::BSpline) for (const auto& l : D.loops) for (const auto& s : l.seg) if (s.arc < 0) polar = true; if (!polar && k != Surf::BSpline) return ("face " + num(f) + ": the border does not close round the surface"); } }
    // several rings, each sound by itself: a hole that lies beside the face and not in it. On the left of every ring is the face, on its right is none (asked in the middle of its longest pieces, a little aside; one that says no twice more is believed)
    if (D.loops.size() > 1 && D.loops.size() < 3000) for (size_t i = 0; i < D.loops.size(); ++i) { const Domain::Loop& l = D.loops[i]; std::vector<std::pair<double, size_t>> g; for (size_t j = 0; j < l.seg.size(); ++j) if (l.seg[j].arc >= 0) g.push_back({-std::hypot(l.q[j + 1].u - l.q[j].u, l.q[j + 1].v - l.q[j].v), j}); const size_t m = std::min<size_t>(3, g.size()); std::partial_sort(g.begin(), g.begin() + (long long)m, g.end()); size_t no_ = 0;  // (aside: square to the ring on the surface, not among the parameters)
        for (size_t k = 0; k < m && no_ == k; ++k) { const UV &a = l.q[g[k].second], &b = l.q[g[k].second + 1]; const Domain::Seg& e = l.seg[g[k].second]; const UV mid = D.uvOf(0.5 * (a.u + b.u), 0.5 * (a.v + b.v)), o = D.xyOf(S.f[f].s.nearest(D.arcs[(size_t)e.arc].c->eval(0.5 * (e.ta + e.tb)), &mid)); double E = 1, F = 0, G = 1; D.metric(D.uvOf(o.u, o.v), E, F, G); const double du = b.u - a.u, dv = b.v - a.v, w = std::sqrt(std::max(0.0, E * G - F * F)); if (!(w > 0)) continue; const double len = std::sqrt(std::max(0.0, E * du * du + 2 * F * du * dv + G * dv * dv)); bool wrong = false; for (const double as : {0.02, 5e-4, 1e-5}) { if (as * len < 20 * lt) break; const double h = as * D.left / w; wrong = true; for (int side : {1, -1}) { const UV x = D.uvOf(o.u - side * h * (F * du + G * dv), o.v + side * h * (E * du + F * dv)); if ((D.whereUV(x, S.f[f].s.eval(x.u, x.v), 0) > 0) == (side > 0)) wrong = false; } if (!wrong) break; } no_ += wrong; }  // (wrong is both ways round only: of a wall thinner than the step one side alone looks so. And nearer and nearer)
        if (m && no_ == m) return ("face " + num(f) + ": a ring lies the wrong way round, or a hole beside the face"); }
    UV at; if (borderCrosses(D, lt, at)) return ("face " + num(f) + ": the border crosses itself"); if (twice) { twice->take(f, D); if (now == &mine && mine.sag == rough) twice->own(f, std::move(mine)); } return {}; });
  if (!bad.empty()) return no(bad);
  if (twice) { bad = twice->fault(); if (!bad.empty()) return no(bad); }
  if (!opt.sheet && opt.one) { bad = fcheck::oneSolidFault(S); if (!bad.empty()) return no(bad); }
  return true; }

}  // namespace fb
