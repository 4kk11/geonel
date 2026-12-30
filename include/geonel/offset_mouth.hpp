// fast/fb_offset_mouth.hpp — how thick the walls of a hollowed solid are beside the faces left out (used by shellSolid of fb_offset.hpp, which reads this file at its end).
//   ShellReport q; OffsetOptions o; o.told = &q; shellSolid(S, t, open, o);   q.thin: beside a face left out a wall is thinner than told; q.share: how thick at its thinnest, as a share of what was told;
//                                                                            q.at: there, on the new face; q.wall: across the wall, on the border of the old one
// Where the border of a face left out bends in, the wall of the face beside it ends in the plane of the one left out (foff::Ended), and the hollow goes on behind it. The wall of a third face may
// pass that border nearer than it is thick: a step lower than the walls are thick leaves (thickness - step) between the hollow and the border. That is the shape the rule tells, and it is given back
// with this said of it. The same measure anywhere else is a wall made too thin: refused (keptThick).
//   What counts: a place x of a new face and the nearest place q of a kept old one, nothing but material between them, less than the thickness apart. At the opening: q lies on such a border (or on an end
// of it), and x behind the face left out. Seen from q the new face runs along the border: within 30 degrees (one that stands across it only begins there: a corner of the opening; so does one whose border ends beside q).
#pragma once
#include "fb_offset.hpp"

namespace fb {
namespace foff {

struct Mouth {
  const Solid &S, &R; const std::vector<char>& out; const double t, size, least; const Ended ended; mutable FastInside in; std::vector<int> skin; std::vector<std::vector<Spot>> spot; std::vector<Box> fb, eb, sb; std::vector<int> half; std::vector<std::unique_ptr<Domain>> D, DR; std::vector<char> beside;
  static std::vector<double> moves(const std::vector<char>& out, double t) { std::vector<double> by; for (char o : out) by.push_back(o ? 0 : -t); return by; }
  Mouth(const Mouth&) = delete;
  Mouth(const Solid& S_, const std::vector<char>& out_, const Solid& R_, double t_) : S(S_), R(R_), out(out_), t(t_), size(boxOf(S_).size()), least(t_ - 1e-5 * size), ended(S_, moves(out_, t_)), in(R_), D(S_.f.size()), DR(R_.f.size()), beside(S_.f.size(), 0) { if (!ended.any) return;
    for (size_t f = 0; f < S.f.size(); ++f) { Box b = faceBox(S, (int)f); b.grow(t); fb.push_back(b); half.push_back(halfOf(S, (int)f)); if (!S.f[f].rings.empty()) D[f].reset(new Domain(faceDomain(S, (int)f))); } for (const Edge& e : S.e) eb.push_back(edgeBox(e));
    // the faces that a left-out one goes on in: their walls end square to themselves, and are not asked
    const auto ef = ftidy::facesOf(S); for (size_t e = 0; e < S.e.size(); ++e) { const int a = ef[e][0], b = ef[e][1]; if (a < 0 || b < 0 || a == b || out[(size_t)a] == out[(size_t)b]) continue; const P3 p = ftidy::along(S.e[e], 0.5); if (norm(cross(ended.out(a, p), ended.out(b, p))) < 0.02) beside[(size_t)(out[(size_t)a] ? b : a)] = 1; }
    for (size_t g = 0; g < R.f.size(); ++g) { std::vector<Spot> l; for (const Spot& z : gridOn(R, (int)g, 9, 9, false, size)) if (z.on) l.push_back(z); if (l.empty() || had(l)) continue; Box b = faceBox(R, (int)g); b.grow(t); skin.push_back((int)g); sb.push_back(b); spot.push_back(std::move(l)); if (!R.f[g].rings.empty()) DR[g].reset(new Domain(faceDomain(R, (int)g))); } }
  static bool off(const Box& b, const P3& x) { return x.x < b.lo.x || x.y < b.lo.y || x.z < b.lo.z || x.x > b.hi.x || x.y > b.hi.y || x.z > b.hi.z; }
  // what the solid had before (it may be of several of its faces, made one), or lies in the surface of a face left out (the rim, and the end of a wall). By most of its places: one may lie a hair past the border of the old face
  bool had(const std::vector<Spot>& l) const { size_t old = 0; for (const Spot& z : l) { const P3& x = z.f.o; bool on = false; for (size_t f = 0; f < S.f.size() && !on; ++f) { if (!out[f] && off(fb[f], x)) continue; const Surf& s = S.f[f].s; const UV q = s.nearest(x); const P3 y = s.eval(q.u, q.v);
      on = dist(x, y) < 1e-6 * size && (out[f] || ((!D[f] || D[f]->whereUV(q, y, 1e-6 * size) >= 0) && dot(ended.out((int)f, x), z.f.z) > 0)); } old += on; } return 2 * old >= l.size(); }
  // nothing but material from x to q? (a little behind the face left out, in whose surface the way may lie)
  bool through(const P3& x, const P3& q, const P3& back) const { int yes = 0, no = 0; const double h = std::max(1e-3 * t, 3 * in.j.tol); for (double k : {0.1, 0.3, 0.5, 0.7, 0.9}) try { ++(in(x + (q - x) * k + back * h) ? yes : no); } catch (const FastError&) {} return yes >= no; }
  // Every place of the new faces against all kept ones: too near one only over the border of the opening. Throws
  void keptThick() const { if (!ended.any) return; const double hair = 2e-5 * size;  // (a place of the grid may lie that far past the border of its face: the border is asked for itself)
    const auto mouth = [&](const P3& y, int f) { for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) if (ended.on[(size_t)h.e] >= 0) { const Edge& e = S.e[(size_t)h.e]; double d; fmeet::nearestOn(e.c, e.t0, e.t1, y, &d); if (d < hair) return true; } return false; };  // on the border of the opening: measure() tells of it
    for (size_t i = 0; i < skin.size(); ++i) { std::vector<P3> p; for (const Spot& z : spot[i]) if (!DR[(size_t)skin[i]] || DR[(size_t)skin[i]]->whereUV(R.f[(size_t)skin[i]].s.nearest(z.f.o), z.f.o, hair) > 0) p.push_back(z.f.o); for (const Ring& r : R.f[(size_t)skin[i]].rings) for (const Half& h : r.h) for (double k : {0.0, 0.3, 0.7}) p.push_back(ftidy::along(R.e[(size_t)h.e], k));
      for (const P3& x : p) for (size_t f = 0; f < S.f.size(); ++f) { if (out[f] || beside[f] || off(fb[f], x)) continue; const Surf& s = S.f[f].s; const UV u = nearestHalf(s, x, half[f]); const P3 y = s.eval(u.u, u.v); if (dist(x, y) < least && (!D[f] || D[f]->whereUV(u, y, 1e-6 * size) > 0) && !mouth(y, (int)f) && through(x, y, {0, 0, 0})) throw FastError("gone", "a wall would be thinner than told"); } } }
  // the thinnest place at the border of the opening
  void measure(ShellReport& r) const { r = {}; if (!ended.any) return; double best = least; int be = -1, bs = -1; double bk = 0; P3 bx, bq;
    // the place of a new face nearest to the place k of the edge e, if it tells of a wall
    auto ask = [&](int e, size_t i, double k, P3& x, P3& q) { const Edge& E = S.e[(size_t)e]; q = ftidy::along(E, k); const Face& F = R.f[(size_t)skin[i]]; if (off(sb[i], q)) return 1e300; const int o = ended.on[(size_t)e]; const P3 no = ended.out(o, q), way = unit(ftidy::along(E, std::min(1.0, k + 1e-3)) - ftidy::along(E, std::max(0.0, k - 1e-3))); double d = 1e300;
      auto take = [&](const P3& y, bool end) { const double l = dist(y, q); if (l < d && l < least && ended.behind(o, y) && std::fabs(dot(y - q, way)) <= (end ? 1e-6 : 0.5) * l) { d = l; x = y; } }; const UV u = F.s.nearest(q); const P3 y = F.s.eval(u.u, u.v); if (!DR[(size_t)skin[i]] || DR[(size_t)skin[i]]->whereUV(u, y, 1e-6 * size) >= 0) take(y, false);
      for (const Ring& g : F.rings) for (const Half& h : g.h) { const Edge& B = R.e[(size_t)h.e]; const double b = fmeet::nearestOn(B.c, B.t0, B.t1, q), w = 1e-6 * (B.t1 - B.t0); take(B.c.eval(b), b < B.t0 + w || b > B.t1 - w); } return d < 1e300 && through(x, q, no * -1 + way) && through(x, q, no * -1 - way) ? d : 1e300; };
    const int n = 32; for (size_t e = 0; e < S.e.size(); ++e) { if (ended.on[e] < 0) continue; for (size_t i = 0; i < skin.size(); ++i) { Box b = eb[e]; bool far = b.lo.x > sb[i].hi.x || b.lo.y > sb[i].hi.y || b.lo.z > sb[i].hi.z || b.hi.x < sb[i].lo.x || b.hi.y < sb[i].lo.y || b.hi.z < sb[i].lo.z; if (far) continue; for (int k = 0; k <= n; ++k) { P3 x, q; const double d = ask((int)e, i, (double)k / n, x, q); if (d < best * (1 - 1e-12)) { best = d; be = (int)e; bs = (int)i; bk = (double)k / n; bx = x; bq = q; } } } }
    if (be < 0) return; double w = 1.0 / n; for (int j = 0; j < 40; ++j) { bool nearer = false; for (double s : {-w, w}) { const double k = bk + s; if (k < 0 || k > 1) continue; P3 x, q; const double d = ask(be, (size_t)bs, k, x, q); if (d < best) { best = d; bk = k; bx = x; bq = q; nearer = true; break; } } if (!nearer) w *= 0.5; }
    r.thin = true; r.share = best / t; r.at = bx; r.wall = bq; } };

inline void atTheMouth(const Solid& S, const std::vector<int>& open, const Solid& R, double t, ShellReport* told) { if (!(t > 0) || open.empty()) return; std::vector<char> out(S.f.size(), 0); for (int f : open) out[(size_t)f] = 1; if (!Ended(S, Mouth::moves(out, t)).any) return; const Mouth m(S, out, R, t); m.keptThick(); if (told) m.measure(*told); }

}  // namespace foff
}  // namespace fb
