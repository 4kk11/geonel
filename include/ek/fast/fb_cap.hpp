// fast/fb_cap.hpp — flat faces inside closed curves, and over the flat openings of a sheet (Rhino: PlanarSrf, Cap).
//
//   planarSheets(outlines, options)     a sheet of one face for every closed flat curve; a curve wholly inside another is a hole of it, one inside
//                                       the hole a face again. Curves that cross each other bound a face each. Normals: upwards (nearest to +z)
//   capHoles(S, options, &report)       every opening of a sheet whose edges lie in one plane gets a face; two openings of one plane, the one inside
//                                       the other (the end of a tube), one face with a hole. What is closed then is a solid that looks outwards
//                                       (it is turned round where it did not). Openings that are not flat stay (report.left)
//
//   planeSheet(frame, w, d)             the rectangle 0 .. w by 0 .. d in the plane x, y of a frame (Plane)
//   planeThrough(points)                the rectangle round points in the plane nearest to them (PlaneThroughPt)
//   planeAcross(box, a, b, up)          the plane that holds the line a b and the direction up, a little larger than the box (CutPlane)
//
// The edges of a cap are those of the sheet, so nothing is sewn: the two faces meet to the last digit. Flat: within options.tol of one plane
// (0: 1e-6 of the size); how far the edges are off it becomes their tolerance.
// Refused (FastError): unclosed: a curve that does not close; flat: a curve, or every opening, that is not flat; cross: a curve that crosses itself, a cap that the
// sheet comes back through, or two that lie over one another; doubled: a curve that runs over itself (out and home the same way: what is extruded from
// it has two walls in one place); miss: no opening at all; check.
#pragma once
#include "fb_cross.hpp"
#include "fb_outline.hpp"
#include "fb_sweep.hpp"
#include "fb_tidy.hpp"
#include "fb_wire.hpp"

namespace fb {

struct CapOptions { double tol = 0; bool cross = true, check = true, together = false, doubled = false; };  // doubled: a curve that runs over itself is taken too (planarSheets), for a face that is only measured: out and home add up to nothing. cross: look for a cap that something goes through. together: openings of parts that do not hang together may bound one face
struct CapReport { int caps = 0, left = 0, solids = 0; double off = 0; };                  // caps: faces made. left: openings that stay. solids: parts that are closed now. off: the largest distance of an edge from its cap

namespace fcap {

struct Loop { std::vector<Half> h; std::vector<P3> p; P3 n, o; double area = 0, off = 0, size = 0; int part = 0; bool flat = false; int in = -1, depth = 0; double sign = 0; };  // p: points along it as it runs. n: the unit normal it runs round to the left, o: its middle. in: the loop round it. sign: the way it runs against the plane it is grouped in

inline void along(const Edge& e, bool rev, std::vector<P3>& p) {  // without its last point
  Samples s; Box b = edgeBox(e); sampleCurve(e.c, e.t0, e.t1, 1e-4 * b.size(), s); if (s.p.size() < 4 && e.c.kind != Curve::Line) { s.p.clear(); for (int i = 0; i <= 8; ++i) s.p.push_back(e.c.eval(e.t0 + (e.t1 - e.t0) * i / 8)); } if (rev) std::reverse(s.p.begin(), s.p.end()); p.insert(p.end(), s.p.begin(), s.p.end() - 1); }

inline void lookAt(Loop& l, const Solid& S, double tol) {
  l.p.clear(); for (const Half& h : l.h) along(S.e[(size_t)h.e], h.rev, l.p); Box b; for (const P3& q : l.p) b.add(q); l.size = b.size(); l.o = {}; for (const P3& q : l.p) l.o = l.o + q * (1.0 / (double)l.p.size());
  P3 a; for (size_t i = 0; i < l.p.size(); ++i) a = a + cross(l.p[i] - l.o, l.p[(i + 1) % l.p.size()] - l.o); a = a * 0.5; l.area = norm(a); if (!(l.area > 1e-9 * l.size * l.size)) return; l.n = unit(a);
  // (the plane that the points lie nearest to, where they are not quite in one: the middle between the outermost)
  double lo = 1e300, hi = -1e300; for (const P3& q : l.p) { const double d = dot(q - l.o, l.n); lo = std::min(lo, d); hi = std::max(hi, d); } l.o = l.o + l.n * (0.5 * (lo + hi)); l.off = 0.5 * (hi - lo); l.flat = l.off <= tol; }

struct Flat { P3 o, x, y, n; std::array<double, 2> at(const P3& p) const { const P3 d = p - o; return {dot(d, x), dot(d, y)}; } };
inline Flat flatOf(const P3& o, const P3& n) { const Frame f = frameZ(o, n); return {o, f.x, f.y, f.z}; }

inline bool inside(const std::array<double, 2>& z, const std::vector<std::array<double, 2>>& q) { const size_t n = q.size(); bool in = false; for (size_t i = 0; i < n; ++i) { const auto &u = q[i], &v = q[(i + 1) % n]; if ((u[1] > z[1]) != (v[1] > z[1]) && z[0] < u[0] + (v[0] - u[0]) * (z[1] - u[1]) / (v[1] - u[1])) in = !in; } return in; }
inline double farFrom(const std::array<double, 2>& z, const std::vector<std::array<double, 2>>& q) { double best = 1e300; for (size_t i = 0; i < q.size(); ++i) { const auto &u = q[i], &v = q[(i + 1) % q.size()]; const double dx = v[0] - u[0], dy = v[1] - u[1], l = dx * dx + dy * dy, t = l > 0 ? std::min(1.0, std::max(0.0, ((z[0] - u[0]) * dx + (z[1] - u[1]) * dy) / l)) : 0; best = std::min(best, std::hypot(z[0] - u[0] - t * dx, z[1] - u[1] - t * dy)); } return best; }
// a lies wholly inside b: every point of a that is not on b itself (two may touch) is inside it, and none of b is inside a
inline bool within(const Loop& a, const Loop& b, const Flat& F) {
  if (!(a.area < b.area)) return false; std::vector<std::array<double, 2>> q; for (const P3& p : b.p) q.push_back(F.at(p)); size_t in = 0, out = 0; const double eps = 1e-3 * std::min(a.size, b.size);
  for (const P3& p : a.p) { const auto z = F.at(p); if (farFrom(z, q) <= eps) continue; if (inside(z, q)) ++in; else ++out; } return in > 0 && out == 0; }

// which loops lie inside which (of those in one plane): in, depth
inline void nest(std::vector<Loop*>& g, const Flat& F) {
  std::sort(g.begin(), g.end(), [](const Loop* a, const Loop* b) { return a->area > b->area; }); for (size_t i = 0; i < g.size(); ++i) { g[i]->in = -1; g[i]->depth = 0; for (size_t j = i; j-- > 0;) if (within(*g[i], *g[j], F)) { g[i]->in = (int)j; g[i]->depth = g[j]->depth + 1; break; } } }

// a flat face with these borders: they run round it to the left seen from `n`
inline Face faceOf(const Loop& outer, const std::vector<const Loop*>& holes, const P3& n) { Face f; f.s.kind = Surf::Plane; f.s.f = frameZ(outer.o, n); f.rings.push_back(Ring{outer.h, -1}); for (const Loop* l : holes) f.rings.push_back(Ring{l->h, -1}); return f; }

inline void widen(Solid& S, const Face& f) {  // edges that are off the plane say by how much
  for (const Ring& r : f.rings) for (const Half& h : r.h) { Edge& e = S.e[(size_t)h.e]; double d = 0; const int n = e.c.kind == Curve::Line ? 1 : 16; for (int i = 0; i <= n; ++i) d = std::max(d, std::fabs(f.s.side(e.c.eval(e.t0 + (e.t1 - e.t0) * i / n)))); if (d > S.tol) e.tol = std::max(e.tol, 1.05 * d); for (int v : {e.v0, e.v1}) { const double w = std::fabs(f.s.side(S.v[(size_t)v].p)); if (w > S.tol) S.v[(size_t)v].tol = std::max(S.v[(size_t)v].tol, 1.05 * w); } } }

inline void turn(Face& f) { fin::Builder::turnFace(f); }

// the faces that hang together over edges: a number for each
inline std::vector<int> partsOf(const Solid& S) { std::vector<int> g(S.f.size()), first(S.e.size(), -1); std::iota(g.begin(), g.end(), 0); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) { int& x = first[(size_t)h.e]; if (x < 0) x = (int)f; else g[(size_t)ftidy::rootOf(g, (int)f)] = ftidy::rootOf(g, x); } for (size_t f = 0; f < g.size(); ++f) g[f] = ftidy::rootOf(g, (int)f); return g; }

// the openings of a sheet: rings of free edges, run the other way than the faces run them. Round a vertex with several openings the faces tell which follows which
inline std::vector<Loop> openings(const Solid& S, const std::vector<int>& part) {
  struct H { Half h; int face, prev; }; std::vector<H> h; std::vector<int> use[2] = {std::vector<int>(S.e.size(), -1), std::vector<int>(S.e.size(), -1)};
  for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) { const int b = (int)h.size(), n = (int)r.h.size(); for (int i = 0; i < n; ++i) { const Half& x = r.h[(size_t)i]; if (use[x.rev][(size_t)x.e] >= 0) throw FastError("input", "an edge has more than two faces, or two that disagree"); use[x.rev][(size_t)x.e] = b + i; h.push_back({x, (int)f, b + (i + n - 1) % n}); } }
  std::vector<Loop> out; std::vector<char> done(h.size(), 0); auto free = [&](int i) { return use[!h[(size_t)i].h.rev][(size_t)h[(size_t)i].h.e] < 0; };
  for (size_t s = 0; s < h.size(); ++s) { if (done[s] || !free((int)s)) continue; Loop l; l.part = part[(size_t)h[s].face]; int i = (int)s; do { done[(size_t)i] = 1; l.h.push_back({h[(size_t)i].h.e, !h[(size_t)i].h.rev}); int p = h[(size_t)i].prev; size_t guard = 0; while (!free(p)) { p = h[(size_t)use[!h[(size_t)p].h.rev][(size_t)h[(size_t)p].h.e]].prev; if (++guard > h.size()) throw FastError("input", "the faces round a vertex do not hang together"); } i = p; } while (i != (int)s && !done[(size_t)i]); if (i != (int)s) throw FastError("input", "the free edges do not close"); out.push_back(std::move(l)); }
  return out; }

inline double sizeOf(const Solid& S) { return fvol::edgeBox(S).size(); }  // (whole balls and rings, which have no edge, as well)

}  // namespace fcap

inline Solid planeSheet(const Frame& f, double w, double d) {
  if (!(w > 0) || !(d > 0) || !std::isfinite(w * d)) throw FastError("input", "a rectangle needs a width and a depth"); Solid S; S.tol = 1e-7 * std::hypot(w, d); const P3 c[4] = {f.o, f.at(w, 0, 0), f.at(w, d, 0), f.at(0, d, 0)}; Ring r; for (int i = 0; i < 4; ++i) { S.v.push_back({c[i], 0}); S.e.push_back(lineEdge(i, (i + 1) % 4, c[i], c[(i + 1) % 4])); r.h.push_back({i, false}); }
  Face q; q.s.f = f; q.rings = {r}; S.f = {q}; return S; }
inline Solid planeThrough(const std::vector<P3>& p) {
  if (p.size() < 3) throw FastError("input", "a plane needs three points"); P3 o; for (const P3& q : p) o = o + q * (1.0 / (double)p.size()); double A[3][3] = {}, V[3][3], size = 0; for (const P3& q : p) { const P3 e = q - o; size = std::max(size, norm(e)); } if (!(size > 0)) throw FastError("input", "the points are one"); for (const P3& q : p) { const P3 e = (q - o) * (1 / size); const double w[3] = {e.x, e.y, e.z}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[i][j] += w[i] * w[j]; }
  fin::eigen<3>(A, V); int k[3] = {0, 1, 2}; std::sort(k, k + 3, [&](int a, int b) { return A[a][a] > A[b][b]; }); if (!(A[k[1]][k[1]] > 1e-12 * A[k[0]][k[0]])) throw FastError("input", "the points lie in one line"); auto col = [&](int c) { return unit(P3{V[0][c], V[1][c], V[2][c]}); }; P3 n = col(k[2]); if (n.z < -1e-9 || (std::fabs(n.z) <= 1e-9 && n.x + 1e-3 * n.y < 0)) n = n * -1;
  Frame f = frameZ(o, n, col(k[0])); double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (const P3& q : p) { const P3 l = f.local(q); lo[0] = std::min(lo[0], l.x); hi[0] = std::max(hi[0], l.x); lo[1] = std::min(lo[1], l.y); hi[1] = std::max(hi[1], l.y); } f.o = f.at(lo[0], lo[1], 0); return planeSheet(f, hi[0] - lo[0], hi[1] - lo[1]); }
inline Solid planeAcross(const Box& b, const P3& a, const P3& e, const P3& up) {
  const P3 d = e - a, y = unit(up); const double size = b.size(); P3 x = d - y * dot(d, y); if (!(norm(x) > 1e-9 * norm(d)) || !(norm(d) > 0) || !(size > 0)) throw FastError("input", "the line gives no plane"); x = unit(x); Frame f; f.o = a; f.x = x; f.y = y; f.z = cross(x, y); double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
  for (int i = 0; i < 8; ++i) { const P3 l = f.local({i & 1 ? b.hi.x : b.lo.x, i & 2 ? b.hi.y : b.lo.y, i & 4 ? b.hi.z : b.lo.z}); lo[0] = std::min(lo[0], l.x); hi[0] = std::max(hi[0], l.x); lo[1] = std::min(lo[1], l.y); hi[1] = std::max(hi[1], l.y); } const double m = 0.05 * size; f.o = f.at(lo[0] - m, lo[1] - m, 0); return planeSheet(f, hi[0] - lo[0] + 2 * m, hi[1] - lo[1] + 2 * m); }

namespace fcap {

// closed flat curves as edges of S, a loop each that runs round its inside to the left seen from above
inline void borders(const std::vector<Path>& outlines, const CapOptions& opt, Solid& S, std::vector<Loop>& L, double& tol, CapReport& rep) {
  if (outlines.empty()) throw FastError("input", "no curve is given"); Box all; for (const Path& p : outlines) { if (p.empty()) throw FastError("input", "an empty curve"); const Box b = wireBox(p); all.add(b.lo); all.add(b.hi); } const double size = all.size(); if (!(size > 0) || !std::isfinite(size)) throw FastError("input", "a curve of no length"); tol = opt.tol > 0 ? opt.tol : 1e-6 * size; S.tol = 1e-7 * size;
  for (const Path& p : outlines) { double t = tol; const fsweep::Clean c = fsweep::clean(p, "the outline", false, t); if (!c.closed) throw FastError("unclosed", "the curve is not closed"); Loop l; const int v0 = (int)S.v.size(), n = (int)c.p.size(); for (const Strand& s : c.p) S.v.push_back({fsweep::first(s), 0});
    for (int i = 0; i < n; ++i) { const Strand& s = c.p[(size_t)i]; Edge e; e.c = s.c; e.t0 = s.t0; e.t1 = s.t1; const int a = v0 + i, b = v0 + (i + 1) % n; e.v0 = s.rev ? b : a; e.v1 = s.rev ? a : b; for (int k = 0; k < 2; ++k) { Vertex& w = S.v[(size_t)(k ? e.v1 : e.v0)]; const double d = dist(w.p, s.c.eval(k ? s.t1 : s.t0)); if (d > S.tol) w.tol = std::max(w.tol, d); } l.h.push_back({(int)S.e.size(), s.rev}); S.e.push_back(std::move(e)); }
    lookAt(l, S, tol); if (!(l.area > 0) || norm(l.n) == 0) throw FastError("input", "the curve goes round no area"); if (!opt.doubled) plainOutline(c.p, S.tol, "doubled"); /* (within what the solid itself takes for one place: narrower than that two walls are one) */ if (!l.flat) throw FastError("flat", "the curve is not flat"); if (l.n.z < -1e-9 || (std::fabs(l.n.z) <= 1e-9 && l.n.x + 1e-3 * l.n.y < 0)) { std::reverse(l.h.begin(), l.h.end()); for (Half& h : l.h) h.rev = !h.rev; lookAt(l, S, tol); } rep.off = std::max(rep.off, l.off); L.push_back(std::move(l)); } }
// those of each plane, and which lies in which
inline std::vector<std::vector<Loop*>> planes(std::vector<Loop>& L, double tol) {
  std::vector<std::vector<Loop*>> out; std::vector<char> used(L.size(), 0); for (size_t i = 0; i < L.size(); ++i) { if (used[i]) continue; std::vector<Loop*> g; for (size_t j = i; j < L.size(); ++j) { const double r = std::max(L[i].size, dist(L[i].o, L[j].o) + L[j].size); if (used[j] || norm(cross(L[i].n, L[j].n)) * r > 2 * tol || std::fabs(dot(L[j].o - L[i].o, L[i].n)) > 2 * tol) continue; used[j] = 1; g.push_back(&L[j]); } nest(g, flatOf(L[i].o, L[i].n)); out.push_back(std::move(g)); } return out; }

}  // namespace fcap

inline std::vector<Solid> planarSheets(const std::vector<Path>& outlines, const CapOptions& opt = {}, CapReport* report = nullptr) {
  using namespace fcap; CapReport rep; Solid S; std::vector<Loop> L; double tol = 0; borders(outlines, opt, S, L, tol, rep); std::vector<Solid> out;
  for (auto& g : planes(L, tol)) for (size_t a = 0; a < g.size(); ++a) { if (g[a]->depth % 2) continue; std::vector<Loop> turned; for (const Loop* l : g) if (l->in == (int)a) { turned.push_back(*l); std::reverse(turned.back().h.begin(), turned.back().h.end()); for (Half& h : turned.back().h) h.rev = !h.rev; } std::vector<const Loop*> holes; for (const Loop& l : turned) holes.push_back(&l);
      Solid T = S; T.f.push_back(faceOf(*g[a], holes, g[a]->n)); widen(T, T.f[0]); ftidy::compact(T); if (opt.check) { std::string why; CheckOptions o; o.sheet = true; if (!fastCheck(T, &why, o)) throw FastError(why.find("crosses itself") != std::string::npos || why.find("both ways round") != std::string::npos || why.find("wrong way") != std::string::npos ? "cross" : "check", "the flat face is not sound: " + why); } out.push_back(std::move(T)); ++rep.caps; }
  if (report) *report = rep; return out; }

inline Solid capHoles(const Solid& in, const CapOptions& opt = {}, CapReport* report = nullptr) {
  using namespace fcap; if (in.f.empty()) throw FastError("input", "there is no face"); CapReport rep; Solid S = in; const std::vector<int> part = partsOf(S); std::vector<Loop> L = openings(S, part); if (L.empty()) throw FastError("miss", "there is no open edge");
  const double size = sizeOf(S), tol = opt.tol > 0 ? opt.tol : std::max(1e-6 * size, 2 * S.tol); if (!(S.tol > 0)) S.tol = 1e-7 * size; for (Loop& l : L) lookAt(l, S, tol); const int nf = (int)S.f.size(); std::vector<char> used(L.size(), 0);
  for (size_t i = 0; i < L.size(); ++i) { if (used[i]) continue; if (!L[i].flat) { ++rep.left; continue; } std::vector<Loop*> g; for (size_t j = i; j < L.size(); ++j) { const double r = std::max(L[i].size, dist(L[i].o, L[j].o) + L[j].size); if (used[j] || !L[j].flat || (!opt.together && L[j].part != L[i].part) || norm(cross(L[i].n, L[j].n)) * r > 2 * tol || std::fabs(dot(L[j].o - L[i].o, L[i].n)) > 2 * tol) continue; used[j] = 1; g.push_back(&L[j]); }
    const Flat F = flatOf(L[i].o, L[i].n); nest(g, F); for (Loop* l : g) l->sign = dot(l->n, F.n) > 0 ? 1 : -1;
    for (size_t a = 0; a < g.size(); ++a) if (g[a]->in >= 0 && g[a]->sign == g[(size_t)g[a]->in]->sign) throw FastError("cross", "two openings of one plane lie over one another");
    for (size_t a = 0; a < g.size(); ++a) { if (g[a]->depth % 2) continue; std::vector<const Loop*> holes; for (const Loop* l : g) if (l->in == (int)a) holes.push_back(l); S.f.push_back(faceOf(*g[a], holes, g[a]->n)); widen(S, S.f.back()); ++rep.caps; for (const Loop* l : holes) rep.off = std::max(rep.off, l->off); rep.off = std::max(rep.off, g[a]->off); } }
  if (!rep.caps) throw FastError("flat", "no opening is flat");
  // parts that are closed look outwards
  const std::vector<int> now = partsOf(S); std::vector<int> n(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; std::map<int, bool> shut; for (size_t f = 0; f < S.f.size(); ++f) { bool& z = shut.insert({now[f], true}).first->second; for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) z = z && n[(size_t)h.e] == 2; }
  bool all = true; for (const auto& q : shut) { if (!q.second) { all = false; continue; } ++rep.solids; } if (rep.solids) { const SolidMeasure M = measureSolid(S, false); for (const auto& q : shut) { if (!q.second) continue; double v = 0; for (size_t f = 0; f < S.f.size(); ++f) if (now[f] == q.first) { if (!M.faces[f].ok) throw FastError("check", std::string("a face cannot be measured: ") + M.faces[f].why); v += M.faces[f].vol3; } if (v < 0) for (size_t f = 0; f < S.f.size(); ++f) if (now[f] == q.first) turn(S.f[f]); } }
  if (opt.check) { std::string why; CheckOptions o; o.sheet = !all; if (!fastCheck(S, &why, o)) throw FastError(why.find("crosses itself") != std::string::npos || why.find("both ways round") != std::string::npos ? "cross" : "check", "what is capped is not sound: " + why); }
  if (opt.cross) { std::vector<int> l; for (int f = nf; f < (int)S.f.size(); ++f) l.push_back(f); Crossing c; if (facesCross(S, l, &c, opt.together ? nullptr : &now)) throw FastError("cross", "something goes through the cap"); }
  if (report) *report = rep; return S; }

}  // namespace fb
