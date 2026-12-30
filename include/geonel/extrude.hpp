// fast/fb_extrude.hpp — curves and faces moved without being turned: straight, along a curve, or drawn together to a point
// (Rhino: ExtrudeCrv, ExtrudeCrvAlongCrv, ExtrudeCrvToPoint, ExtrudeSrf, ExtrudeSrfAlongCrv, ExtrudeSrfToPoint).
//
//   extrudeSheet(S, rail, options)       a sheet along a path (linePath({a, b}): straight): the sheet, its copy at the other end, a wall over every free edge
//   extrudeSheetTo(S, tip, options)      the sheet, and walls from its free edges to the point
//   extrudeCurves(curves, rail, options), extrudeCurvesTo(curves, tip, options)     closed flat curves: solids, those inside others are holes
//                                        (planarSheets, fb_cap.hpp); the others, or all with options.lids = false: walls, one sheet for each curve
//
// The rail says how far and which way: the thing stays where it is and goes from the first point of the rail to its last. Walls are exact: the sum of
// two rational B-splines is one (points added, weights multiplied), and what is a plane, a cylinder, a cone ... comes out as such. At a corner of the rail
// the walls end and begin anew, nothing is cut to a mitre. A closed rail joins on to its beginning.
// What is closed looks outwards. Refused (FastError): input; along: an edge that runs along the way, whose wall would have no width; cross: the
// result runs through itself: a sheet that the way does not leave on the same side everywhere (a rail that comes back; more than half a ball), a wall
// that folds over; touch: a sheet with a hole drawn to a point; check.
#pragma once
#include "fb_cap.hpp"

namespace fb {

struct ExtrudeOptions { double tol = 0; bool lids = true, cross = true, check = true; };  // tol: how flat a curve has to be (CapOptions::tol). lids: closed at both ends; false: the walls alone

namespace fextrude {

inline Solid shifted(const Solid& S, const P3& d) { Frame m; m.o = d; return moved(S, m); }
inline Curve shifted(Curve c, const P3& d) { c.f.o = c.f.o + d; for (P3& p : c.cp) p = p + d; for (P3& p : c.pts) p = p + d; for (Surf* s : {&c.sa, &c.sb}) { s->f.o = s->f.o + d; for (P3& p : s->cp) p = p + d; } return c; }

// the edges of a curve as a sheet without a face: way[e]: how the curve runs along each
struct Base { Solid s; std::vector<int> use; };  // use of an edge: 0 inside the sheet, no wall. 1, -1: a wall, that runs with the edge or against it
inline Base baseOf(const Solid& S) {
  Base b{S, std::vector<int>(S.e.size(), 0)}; std::vector<int> n(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) { ++n[(size_t)h.e]; b.use[(size_t)h.e] = h.rev ? 1 : -1; } for (size_t e = 0; e < n.size(); ++e) { if (n[e] > 2) throw FastError("input", "an edge has more than two faces"); if (n[e] != 1) b.use[e] = 0; } return b; }
inline Base baseOf(const Path& p, double size) {
  double t = 0; const fsweep::Clean c = fsweep::clean(p, "the curve", false, t); Base b; b.s.tol = 1e-7 * size; const int n = (int)c.p.size(); for (const Strand& s : c.p) b.s.v.push_back({fsweep::first(s), 0}); if (!c.closed) b.s.v.push_back({fsweep::last(c.p.back()), 0}); const int nv = (int)b.s.v.size();
  for (int i = 0; i < n; ++i) { const Strand& s = c.p[(size_t)i]; Edge e; e.c = s.c; e.t0 = s.t0; e.t1 = s.t1; const int a = i, z = (i + 1) % nv; e.v0 = s.rev ? z : a; e.v1 = s.rev ? a : z; b.s.e.push_back(std::move(e)); b.use.push_back(s.rev ? -1 : 1); } return b; }

inline fin::Spline ofEdge(const Edge& e) { if (e.c.kind == Curve::Chain) throw FastError("input", "a chain of points has to be made a curve first"); return fsweep::splineOf(strandOf(e)); }

// chains of points become curves: the walls stand on them
inline void smooth(Base& b, double tol) {
  for (size_t i = 0; i < b.s.e.size(); ++i) { Edge& e = b.s.e[i]; if (!b.use[i] || e.c.kind != Curve::Chain) continue; double t = tol; const fsweep::Clean c = fsweep::clean({strandOf(e)}, "an edge", false, t); if (c.p.size() != 1) throw FastError("input", "a free edge with a corner in it"); e.c = c.p[0].c; e.t0 = c.p[0].t0; e.t1 = c.p[0].t1; e.tol = std::max(e.tol, 0.1 * tol); } }

struct Maker {
  int tipped = 0;  // how many borders of the sheet were drawn to one point
  bool round = false;  // the way is closed
  const Base& B; Solid S; double size = 0; std::vector<char> free; explicit Maker(const Base& b) : B(b), free(b.s.v.size(), 0) { Box x; for (size_t e = 0; e < b.s.e.size(); ++e) { const Box q = edgeBox(b.s.e[e]); x.add(q.lo); x.add(q.hi); if (b.use[e]) free[(size_t)b.s.e[e].v0] = free[(size_t)b.s.e[e].v1] = 1; } size = x.size(); }

  // a surface whose own normal is du x dv of the wall, or not (flip)
  void wall(std::vector<Half> ring, Surf s, bool flip, bool turn, const Ring* pole = nullptr) { Face f; f.s = std::move(s); f.flip = flip; f.rings.push_back(Ring{std::move(ring), -1}); if (pole) f.rings.push_back(*pole); if (turn) fcap::turn(f); S.f.push_back(std::move(f)); }

  static Surf swept(const fin::Spline& a, const fin::Spline& b, const P3& o, bool ca, bool cb, bool& neg) {
    Surf s; s.kind = Surf::BSpline; s.ku = a.k; s.kv = b.k; const bool rat = !a.w.empty() || !b.w.empty(); for (size_t i = 0; i < a.cp.size(); ++i) for (size_t j = 0; j < b.cp.size(); ++j) { s.cp.push_back(a.cp[i] + (b.cp[j] - o)); if (rat) s.w.push_back((a.w.empty() ? 1 : a.w[i]) * (b.w.empty() ? 1 : b.w[j])); } s.closedU = ca; s.closedV = cb; Surf q; neg = false; if (fin::recognise(s, q, neg)) return q; neg = false; return s; }

  // along a rail of pieces k: stations 0 .. n, of a closed rail n is 0 again
  void along(const std::vector<Strand>& rail, bool closed, bool lids) {
    round = closed; const size_t n = rail.size(), ns = closed ? n : n + 1; const P3 o = fsweep::first(rail[0]); const int nv = (int)B.s.v.size(), ne = (int)B.s.e.size(); std::vector<P3> d; for (size_t j = 0; j < ns; ++j) d.push_back(j < n ? fsweep::first(rail[j]) - o : fsweep::last(rail.back()) - o);
    for (size_t j = 0; j < ns; ++j) { const Solid q = shifted(B.s, d[j]); S.v.insert(S.v.end(), q.v.begin(), q.v.end()); for (Edge e : q.e) { e.v0 += (int)j * nv; e.v1 += (int)j * nv; S.e.push_back(std::move(e)); } }
    std::vector<std::vector<int>> R(n, std::vector<int>((size_t)nv, -1)); for (size_t k = 0; k < n; ++k) { const int a = (int)k * nv, b = (int)((k + 1) % ns) * nv; for (int v = 0; v < nv; ++v) { if (!free[(size_t)v]) continue; const Strand& r = rail[k]; Edge e; e.c = shifted(r.c, B.s.v[(size_t)v].p - o); e.t0 = r.t0; e.t1 = r.t1; e.v0 = (r.rev ? b : a) + v; e.v1 = (r.rev ? a : b) + v; e.tol = B.s.v[(size_t)v].tol; R[k][(size_t)v] = (int)S.e.size(); S.e.push_back(std::move(e)); } }
    for (size_t k = 0; k < n; ++k) { const Strand& r = rail[k]; const bool straight = r.c.kind == Curve::Line; const P3 w = fsweep::last(r) - fsweep::first(r); const fin::Spline q = fsweep::splineOf(r); const bool shutV = closed && n == 1; const int a = (int)k * ne, b = (int)((k + 1) % ns) * ne;
      for (int e = 0; e < ne; ++e) { if (!B.use[(size_t)e]) continue; const Edge& E = B.s.e[(size_t)e]; const Curve& c = E.c; const P3 p = c.eval(E.t0) + (fsweep::first(r) - o); Surf s; bool neg = false; const bool shutU = E.v0 == E.v1;
        if (straight && c.kind == Curve::Line) { const P3 x = cross(c.f.x, w); if (!(norm(x) > 1e-9 * norm(w))) throw FastError("along", "an edge runs along the way it is moved"); s = planeSurf(p, x, c.f.x); }
        else if (straight && c.kind == Curve::Circle && norm(cross(c.f.z, w)) <= 1e-13 * norm(w)) { s.kind = Surf::Cylinder; s.f = c.f; s.f.o = s.f.o + (fsweep::first(r) - o); s.r = c.r; neg = dot(c.f.z, w) < 0; }
        else { flatWall(E, r); s = swept(ofEdge(E), q, o, shutU, shutV, neg); }
        const Half up{R[k][(size_t)E.v1], r.rev}, down{R[k][(size_t)E.v0], !r.rev}; const bool turn = B.use[(size_t)e] < 0; std::vector<Half> h;
        if (shutU && shutV) { Face f; f.s = std::move(s); f.flip = neg; if (turn) f.flip = !f.flip; S.f.push_back(std::move(f)); continue; }
        if (shutU) { Face f; f.s = std::move(s); f.flip = neg; f.rings = {Ring{{{a + e, false}}, -1}, Ring{{{b + e, true}}, -1}}; if (turn) fcap::turn(f); S.f.push_back(std::move(f)); continue; }
        if (shutV) { Face f; f.s = std::move(s); f.flip = neg; f.rings = {Ring{{up}, -1}, Ring{{down}, -1}}; if (turn) fcap::turn(f); S.f.push_back(std::move(f)); continue; }
        wall({{a + e, false}, up, {b + e, true}, down}, std::move(s), neg, turn); } }
    if (!closed && lids) for (const bool top : {false, true}) { const size_t j = top ? ns - 1 : 0; const Solid q = shifted(B.s, d[j]); for (Face f : q.f) { for (Ring& r : f.rings) { if (r.pole >= 0) r.pole += (int)j * nv; for (Half& h : r.h) h.e += (int)j * ne; } if (top) fcap::turn(f); S.f.push_back(std::move(f)); } } }

  // a wall without a width: the edge and the rail run the same way all along
  static void flatWall(const Edge& e, const Strand& r) { double most = 0; for (double a : {0.13, 0.5, 0.87}) for (double b : {0.13, 0.5, 0.87}) { P3 x = fsweep::jet(e.c, e.t0 + a * (e.t1 - e.t0)).d, y = fsweep::jet(r.c, r.t0 + b * (r.t1 - r.t0)).d; if (norm(x) > 0 && norm(y) > 0) most = std::max(most, norm(cross(unit(x), unit(y)))); } if (!(most > 1e-9)) throw FastError("along", "an edge runs along the way it is moved"); }

  void to(const P3& tip, bool lids) {
    S.v = B.s.v; S.e = B.s.e; const int t = (int)S.v.size(); S.v.push_back({tip, 0}); std::vector<int> R(B.s.v.size(), -1); for (size_t v = 0; v < B.s.v.size(); ++v) if (free[v]) { const P3 p = B.s.v[v].p; if (!(dist(p, tip) > 1e-9 * size)) throw FastError("input", "the point lies on the edge"); R[v] = (int)S.e.size(); S.e.push_back(lineEdge((int)v, t, p, tip)); S.e.back().tol = B.s.v[v].tol; }
    for (size_t i = 0; i < B.s.e.size(); ++i) { if (!B.use[i]) continue; const Edge& E = B.s.e[i]; const Curve& c = E.c; const bool shut = E.v0 == E.v1, turn = B.use[i] < 0; Surf s; bool neg = false; const P3 a = c.eval(E.t0);
      if (c.kind == Curve::Line) { const P3 x = cross(c.f.x, tip - a); if (!(norm(x) > 1e-9 * dist(tip, a))) throw FastError("along", "an edge points at the tip"); s = planeSurf(a, x, c.f.x); }
      else if (c.kind == Curve::Circle && norm(cross(c.f.z, tip - c.f.o)) <= 1e-13 * dist(tip, a) && std::fabs(dot(c.f.z, tip - c.f.o)) > 1e-9 * c.r) { const double h = dot(c.f.z, tip - c.f.o); neg = h < 0; s.kind = Surf::Cone; s.f = c.f; if (neg) { s.f.z = s.f.z * -1; s.f.y = s.f.y * -1; } s.r = c.r; s.r2 = -std::atan2(c.r, std::fabs(h)); }
      else { const fin::Spline q = ofEdge(E); s.kind = Surf::BSpline; s.ku = q.k; s.kv.deg = 1; s.kv.t = {0, 0, 1, 1}; for (size_t k = 0; k < q.cp.size(); ++k) { s.cp.push_back(q.cp[k]); s.cp.push_back(tip); if (!q.w.empty()) { s.w.push_back(q.w[k]); s.w.push_back(q.w[k]); } } s.closedU = shut; Surf z; if (fin::recognise(s, z, neg)) s = z; else neg = false; }
      if (shut) { Ring p; p.pole = t; if (s.kind == Surf::Plane) throw FastError("input", "the point lies in the plane of the curve"); wall({{(int)i, false}}, std::move(s), neg, turn, &p); continue; }
      wall({{(int)i, false}, {R[(size_t)E.v1], false}, {R[(size_t)E.v0], true}}, std::move(s), neg, turn); }
    if (lids && !B.s.f.empty()) { for (const Face& f : B.s.f) S.f.push_back(f); tipped = (int)fcap::openings(B.s, fcap::partsOf(B.s)).size(); } }

  // a face goes on from every place of the sheet to the same side of it, or the result lies over itself: true where the sheet is flat (then that is all there is to ask)
  bool leaves(const std::vector<P3>& ways, const P3* tip) const {
    int way = 0; bool flat = true; P3 n0; for (size_t f = 0; f < B.s.f.size(); ++f) { const Face& F = B.s.f[f]; const double sg = F.flip ? -1 : 1; std::vector<std::pair<P3, P3>> at; if (F.s.kind == Surf::Plane) at.push_back({F.s.f.o, F.s.f.z * sg}); else { const Domain D = faceDomain(B.s, (int)f); Patch P; P.s = &F.s; patchRange(D, P); for (int i = 0; i < 24; ++i) for (int j = 0; j < 24; ++j) { const UV q{P.lo.u + (P.hi.u - P.lo.u) * (i + 0.5) / 24, P.lo.v + (P.hi.v - P.lo.v) * (j + 0.5) / 24}; const P3 p = F.s.eval(q.u, q.v); if (D.whereUV(q, p, 0) > 0) at.push_back({p, F.s.normal(q.u, q.v) * sg}); } }
      for (const auto& a : at) { if (F.s.kind != Surf::Plane || (norm(n0) > 0 && norm(cross(n0, a.second)) > 1e-9)) flat = false; n0 = a.second; int here = 0; for (const P3& w : tip ? std::vector<P3>{*tip - a.first} : ways) { const double d = dot(unit(w), a.second); const int s = d > 1e-7 ? 1 : d < -1e-7 ? -1 : 0; if (!s) continue; if (way && s != way) throw FastError("cross", "the way goes through the sheet: what is made would lie over itself"); here = way = s; } if (!here && F.s.kind == Surf::Plane) throw FastError("along", "the sheet is moved along itself"); } }  // (level in one place, as at the end of a quarter of a circle: allowed)
    if (!way) throw FastError("along", "the sheet is moved along itself"); return flat; }
  // the walls of a sheet bend over nowhere: where the normals at two neighbouring places look apart, they turn quickly between them, or at once
  void folds() const {
    for (const Face& F : S.f) { if (F.s.kind != Surf::BSpline) continue; const Surf& s = F.s; auto g = [&](const Knots& k) { std::vector<double> x; for (int i = k.deg; i < k.count(); ++i) { const double a = k.t[(size_t)i], b = k.t[(size_t)i + 1]; if (b > a) for (int j = 0; j < 8; ++j) x.push_back(a + (b - a) * (j + 0.5) / 8); } return x; }; auto N = [&](const UV& q) { P3 d[5]; s.evalB(q.u, q.v, d); return unit(cross(d[0], d[1])); };
      auto over = [&](UV a, UV b, P3 na, P3 nb) { for (int i = 0; i < 40; ++i) { if (dot(na, nb) >= 0) return false; const UV m{0.5 * (a.u + b.u), 0.5 * (a.v + b.v)}; const P3 nm = N(m); if (norm(nm) == 0) return true; if (dot(na, nm) < dot(nm, nb)) { b = m; nb = nm; } else { a = m; na = nm; } } return true; };
      // (a place without a normal, as where a curve that is moved along itself runs the way it is moved, says nothing: the last one before it that has one is asked)
      const auto U = g(s.ku), V = g(s.kv); struct At { UV q; P3 n; }; std::vector<At> below(V.size()); for (double u : U) { At left; for (size_t j = 0; j < V.size(); ++j) { const At x{{u, V[j]}, N({u, V[j]})}; if (norm(x.n) == 0) continue; for (const At* o : {&left, &below[j]}) if (norm(o->n) > 0 && over(o->q, x.q, o->n, x.n)) throw FastError("cross", "a wall folds over"); left = below[j] = x; } } } }

  Solid done(const ExtrudeOptions& opt, bool simple) {
    ftidy::compact(S); Box b; for (const Edge& e : S.e) { const Box q = edgeBox(e); b.add(q.lo); b.add(q.hi); } for (const Face& f : S.f) if (f.rings.empty()) for (const P3& p : f.s.cp) b.add(p);  // (closed both ways: no edge tells the size)
    S.tol = std::max(B.s.tol, 1e-7 * b.size()); S.unit = B.s.unit; S.unitInMetres = B.s.unitInMetres;
    if (tipped > 1) throw FastError("touch", "the walls of the holes meet the others in one point: no solid"); std::vector<int> n(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; bool shut = true; for (int k : n) shut = shut && k == 2;
    if (shut) { const double v = fastVolume(S); if (v < 0) for (Face& f : S.f) fcap::turn(f); if (round || !(std::fabs(v) > 1e-12 * b.size() * b.size() * b.size())) throw FastError("cross", "what is made encloses nothing: a closed curve along a closed way runs through itself"); }
    if (opt.check) { std::string why; CheckOptions o; o.sheet = !shut; if (!fastCheck(S, &why, o)) throw FastError(why.find("crosses itself") != std::string::npos || why.find("both ways round") != std::string::npos ? "cross" : "check", "what is made is not sound: " + why); }
    if (!shut) folds(); if (opt.cross && !simple) { std::vector<int> l(S.f.size()); std::iota(l.begin(), l.end(), 0); if (facesCross(S, l)) throw FastError("cross", "what is made runs through itself"); }
    return std::move(S); } };

inline void railOf(const Path& rail, std::vector<Strand>& r, bool& closed) { double t = 0; fsweep::Clean c = fsweep::clean(rail, "the rail", false, t); r = c.p; closed = c.closed; }
inline Solid run(Base b, const Path* rail, const P3* tip, const ExtrudeOptions& opt) {
  bool any = false; for (int u : b.use) any = any || u; if (!any) throw FastError("input", "there is no free edge"); smooth(b, 1e-6 * fcap::sizeOf(b.s)); Maker M(b); bool simple = true; const bool full = opt.lids && !b.s.f.empty();
  if (tip) { if (full) simple = M.leaves({}, tip); M.to(*tip, opt.lids); } else { std::vector<Strand> r; bool closed; railOf(*rail, r, closed); std::vector<P3> ways; for (const Strand& s : r) { const int n = s.c.kind == Curve::Line ? 1 : 64; for (int i = 0; i <= n; ++i) { const P3 d = fsweep::jet(s.c, s.t0 + (s.t1 - s.t0) * i / n).d; if (norm(d) > 0) ways.push_back(d * (s.rev ? -1 : 1)); } } if (full) { simple = M.leaves(ways, nullptr);
      // (level in one place is no harm; a whole piece of the way in the plane of a flat sheet lays the walls on the sheet and on one another)
      for (const Face& f : b.s.f) if (f.s.kind == Surf::Plane) for (const Strand& s : r) { bool level = true; for (int i = 0; i <= 8 && level; ++i) { const P3 d = fsweep::jet(s.c, s.t0 + (s.t1 - s.t0) * i / 8).d; level = !(norm(d) > 0) || std::fabs(dot(unit(d), f.s.f.z)) <= 1e-7; } if (level) throw FastError("along", "a piece of the way lies in the plane of the sheet"); } }
    M.along(r, closed, opt.lids); }
  return M.done(opt, simple || !full); }

inline std::vector<Solid> curves(const std::vector<Path>& in, const Path* rail, const P3* tip, const ExtrudeOptions& opt) {
  if (in.empty()) throw FastError("input", "no curve is given"); std::vector<Path> flat, other; if (!opt.lids) other = in; else for (const Path& p : in) { bool is = false; if (wireClosed(p)) { CapOptions o; o.tol = opt.tol; try { planarSheets({p}, o); is = true; } catch (const FastError& e) { if (e.kind != "flat") throw; } } (is ? flat : other).push_back(p); }
  std::vector<Solid> out; if (!flat.empty()) { CapOptions o; o.tol = opt.tol; for (const Solid& s : planarSheets(flat, o)) out.push_back(run(baseOf(s), rail, tip, opt)); } for (const Path& p : other) out.push_back(run(baseOf(p, wireBox(p).size()), rail, tip, opt)); return out; }

}  // namespace fextrude

inline Solid extrudeSheet(const Solid& S, const Path& rail, const ExtrudeOptions& opt = {}) { return fextrude::run(fextrude::baseOf(S), &rail, nullptr, opt); }
inline Solid extrudeSheetTo(const Solid& S, const P3& tip, const ExtrudeOptions& opt = {}) { return fextrude::run(fextrude::baseOf(S), nullptr, &tip, opt); }
inline std::vector<Solid> extrudeCurves(const std::vector<Path>& curves, const Path& rail, const ExtrudeOptions& opt = {}) { return fextrude::curves(curves, &rail, nullptr, opt); }
inline std::vector<Solid> extrudeCurvesTo(const std::vector<Path>& curves, const P3& tip, const ExtrudeOptions& opt = {}) { return fextrude::curves(curves, nullptr, &tip, opt); }

}  // namespace fb
