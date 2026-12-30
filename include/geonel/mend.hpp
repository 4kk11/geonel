// fast/fb_mend.hpp — edges and faces that something is wrong with (Rhino: RebuildEdges, RemoveAllNakedMicroEdges, ReplaceEdge, ExtractBadSrf).
//
//   badFaces(S, &why)                     the faces that are not sound taken by themselves
//   rebuildEdges(S, options, &report)     edges that lie off the surfaces of their faces go back on to them: a free edge to the nearest place of its
//                                         surface, one between two faces to where the two surfaces meet. Edges on their surfaces stay as they are
//   dropMicroEdges(S, length, &report)    free edges shorter than that are taken out: the two corners become one; what is only a tiny ring goes
//   replaceEdge(S, edges, how, path)      a run of free edges next to one another in one ring taken out and the ring closed anew: by a line between the ends, by
//                                         the edges on either side going on until they meet, or by a curve (between the ends, or across the two edges on either side)
//
// Refused (FastError): input; miss: there is nothing to do; near: an edge between two faces whose surfaces do not cross there; far: what is to close the ring
// does not reach, or leaves the surface; check: what comes out is not sound.
#pragma once
#include "fb_local.hpp"
#include "fb_pull.hpp"

namespace fb {

inline std::vector<int> badFaces(const Solid& S, std::vector<std::string>* why = nullptr) {
  std::vector<int> r; for (int f = 0; f < (int)S.f.size(); ++f) { std::string w; bool good = false; try { const Solid T = faceSheet(S, f); CheckOptions o; o.sheet = !T.e.empty(); good = fastCheck(T, &w, o); } catch (const std::exception& x) { w = x.what(); } if (!good) { r.push_back(f); if (why) why->push_back(w); } } return r; }

struct MendOptions { double tol = 0; };                                    // tol: how far an edge may be off (0: 1e-7 of the size)
struct MendReport { int moved = 0, left = 0; double most = 0, off = 0; };  // moved, left: edges put right, and not. most: the farthest one was off; off: what is off now

namespace fmend {

// how far a curve is from surfaces
inline double offOf(const Curve& c, double t0, double t1, const std::vector<const Surf*>& s, int n = 24) { double d = 0; for (int i = 0; i <= n; ++i) { const P3 p = c.eval(t0 + (t1 - t0) * i / n); for (const Surf* q : s) { const UV h = q->nearest(p); d = std::max(d, dist(q->eval(h.u, h.v), p)); } } return d; }

// the point of all these surfaces nearest to p, by steps: false where there is none close by
inline bool onAll(const std::vector<const Surf*>& s, P3& p, double tol) {
  const P3 p0 = p; double was = 0; for (int it = 0; it < 40; ++it) {
    struct N { P3 n; double d; }; std::vector<N> l; double far = 0; for (const Surf* q : s) { const UV h = q->nearest(p); const P3 x = q->eval(h.u, h.v), w = p - x; P3 n = q->normal(h.u, h.v); if (!(norm(n) > 0.5)) n = norm(w) > 0 ? unit(w) : P3{0, 0, 1}; if (norm(w) > 0.1 * tol && std::fabs(dot(w, n)) < 0.9 * norm(w)) n = unit(w); l.push_back({n, dot(w, n)}); far = std::max(far, std::fabs(l.back().d)); }  // (beside its border the way to a surface is not square to it)
    if (!it) was = far;
    if (dist(p, p0) > 100 * was + tol) return false;  // (two that all but touch: where they meet says nothing about where the edge was)
    if (far <= 1e-14 * norm(p) + 1e-9 * tol || (it > 30 && far <= 1e-3 * tol)) break;
    std::sort(l.begin(), l.end(), [](const N& a, const N& b) { return std::fabs(a.d) > std::fabs(b.d); });
    std::vector<N> u; for (N x : l) { double d = x.d; P3 n = x.n; for (const N& y : u) { const double c = dot(n, y.n); n = n - y.n * c; d -= c * y.d; } const double m = norm(n); if (m < 1e-3 || u.size() == 3) continue; u.push_back({n * (1 / m), d / m}); }
    P3 z; for (const N& x : u) z = z + x.n * x.d; p = p - z; if (!std::isfinite(dot(p, p))) return false; }
  double far = 0; for (const Surf* q : s) { const UV h = q->nearest(p); far = std::max(far, dist(q->eval(h.u, h.v), p)); } return far <= tol; }

// how a curve through points sets out from the first of them: the slope there of the quartic through the first five, by the lengths of the chords
inline P3 setOut(const std::vector<P3>& p, bool end) {
  const size_t m = p.size(), k = std::min<size_t>(5, m); auto q = [&](size_t i) { return p[end ? m - 1 - i : i]; }; double t[5] = {0}; for (size_t i = 1; i < k; ++i) t[i] = t[i - 1] + dist(q(i - 1), q(i)); P3 r;
  for (size_t j = 1; j < k; ++j) { double w = 1 / t[j]; for (size_t i = 1; i < k; ++i) if (i != j) w *= t[i] / (t[i] - t[j]); r = r + (q(j) - q(0)) * w; } return end ? r * -1 : r; }

// a curve from a to b on all the surfaces along E: a line or a circle where it is one, else a cubic through as many points as it takes
inline bool along(const Edge& E, const std::vector<const Surf*>& s, const P3& a, const P3& b, bool closed, double tol, Edge& out) {
  const P3 da = a - E.c.eval(E.t0), db = b - E.c.eval(E.t1); auto at = [&](double k, P3& p) { p = E.c.eval(E.t0 + k * (E.t1 - E.t0)) + da * (1 - k) + db * k; if (k <= 0) p = a; else if (k >= 1) p = b; else return onAll(s, p, tol); return true; };
  P3 q[25]; for (int i = 0; i <= 24; ++i) if (!at(i / 24.0, q[i])) return false; const double few = 0.1 * tol; auto fits = [&](const Edge& e) { for (const P3& p : q) { double d; closestOnCurve(e.c, e.t0, e.t1, p, &d); if (d > few) return false; } return offOf(e.c, e.t0, e.t1, s) <= few; };
  out.v0 = E.v0; out.v1 = E.v1; if (!closed && dist(a, b) > 0) { Edge e = lineEdge(E.v0, E.v1, a, b); if (fits(e)) { out = e; return true; } }
  { const P3 m = q[closed ? 8 : 12], z = closed ? q[16] : b, x = m - a, y = z - a, n = cross(x, y); const double nn = dot(n, n); if (nn > 1e-12 * dot(x, x) * dot(y, y)) { const P3 c = a + (cross(n, x) * dot(y, y) + cross(y, n) * dot(x, x)) * (0.5 / nn); Frame f; f.o = c; f.x = unit(a - c); f.z = unit(n); f.y = cross(f.z, f.x); double t = std::atan2(dot(b - c, f.y), dot(b - c, f.x)); if (t <= 0 || closed) t += TWO_PI; if (closed) t = TWO_PI; Edge e; e.v0 = E.v0; e.v1 = E.v1; e.c = circleCurve(f, dist(a, c)); e.t0 = 0; e.t1 = t; if (fits(e)) { out = e; return true; } } }
  for (int n = 24; n <= 1536; n *= 2) { std::vector<P3> p; for (int i = 0; i <= n; ++i) { P3 x; if (!at((double)i / n, x)) return false; p.push_back(x); } const bool smooth = closed && dot(unit(p[1] - p[0]), unit(p[(size_t)n] - p[(size_t)n - 1])) > 0.9; if (smooth) p.pop_back(); const P3 s0 = setOut(p, false), s1 = setOut(p, true); const Path w = smooth ? interpPath(p, true) : interpPath(p, false, &s0, &s1); if (w.size() != 1 || w[0].rev) return false; Edge e; e.v0 = E.v0; e.v1 = E.v1; e.c = w[0].c; e.t0 = w[0].t0; e.t1 = w[0].t1;
    if (offOf(e.c, e.t0, e.t1, s, 3 * n + 1) > few) continue; bool good = true; for (int i = 0; i < 2 * n && good; ++i) { P3 x; if (!at((i + 0.5) / (2 * n), x)) return false; double d; closestOnCurve(e.c, e.t0, e.t1, x, &d); good = d <= 3 * tol; } if (good) { out = e; return true; } }
  return false; }

inline std::vector<std::vector<int>> facesOf(const Solid& S) { std::vector<std::vector<int>> r(S.e.size()); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& g : S.f[f].rings) for (const Half& h : g.h) { auto& l = r[(size_t)h.e]; if (l.empty() || l.back() != (int)f) l.push_back((int)f); } return r; }
}  // namespace fmend

inline Solid rebuildEdges(const Solid& in, const MendOptions& opt = {}, MendReport* report = nullptr) {
  using namespace fmend; Solid S = in; const double tol = opt.tol > 0 ? opt.tol : 1e-7 * fcap::sizeOf(S); const auto of = facesOf(S); MendReport R; std::vector<std::vector<const Surf*>> se(S.e.size()), sv(S.v.size()); std::vector<double> off(S.e.size(), 0);
  auto add = [](std::vector<const Surf*>& l, const Surf* s) { if (std::find(l.begin(), l.end(), s) == l.end()) l.push_back(s); }; for (size_t e = 0; e < S.e.size(); ++e) { const Edge& E = S.e[e]; for (int f : of[e]) { add(se[e], &in.f[(size_t)f].s); add(sv[(size_t)E.v0], &in.f[(size_t)f].s); add(sv[(size_t)E.v1], &in.f[(size_t)f].s); } off[e] = offOf(E.c, E.t0, E.t1, se[e]); for (int k = 0; k < 2; ++k) off[e] = std::max(off[e], dist(E.c.eval(k ? E.t1 : E.t0), S.v[(size_t)(k ? E.v1 : E.v0)].p)); R.most = std::max(R.most, off[e]); }
  std::vector<char> do_(S.e.size(), 0); bool any = false; for (size_t e = 0; e < S.e.size(); ++e) if (off[e] > tol) { do_[e] = 1; any = true; } if (!any) throw FastError("miss", "every edge lies on its surfaces");
  // corners first: one goes where all the surfaces round it meet, and takes the ends of its edges along. Where they do not meet, the edges there stay
  std::set<int> poles; for (const Face& f : S.f) for (const Ring& r : f.rings) if (r.pole >= 0) poles.insert(r.pole); std::vector<char> stuck(S.v.size(), 0); for (size_t v = 0; v < S.v.size(); ++v) { bool near = false; for (size_t e = 0; e < S.e.size(); ++e) if (do_[e] && (S.e[e].v0 == (int)v || S.e[e].v1 == (int)v)) near = true; if (!near || poles.count((int)v)) continue; P3 p = S.v[v].p; if (onAll(sv[v], p, tol)) S.v[v].p = p; else stuck[v] = 1; }
  for (size_t e = 0; e < S.e.size(); ++e) for (int v : {S.e[e].v0, S.e[e].v1}) if (dist(S.v[(size_t)v].p, in.v[(size_t)v].p) > tol) do_[e] = 1;
  for (size_t e = 0; e < S.e.size(); ++e) { if (!do_[e]) continue; Edge& E = S.e[e]; Edge x; if (stuck[(size_t)E.v0] || stuck[(size_t)E.v1] || !along(E, se[e], S.v[(size_t)E.v0].p, S.v[(size_t)E.v1].p, E.v0 == E.v1, tol, x)) { if (off[e] > tol) ++R.left; for (int v : {E.v0, E.v1}) S.v[(size_t)v].tol = std::max(S.v[(size_t)v].tol, 1.05 * dist(S.v[(size_t)v].p, in.v[(size_t)v].p) + in.v[(size_t)v].tol); R.off = std::max(R.off, off[e]); continue; } E = x; const double d = offOf(E.c, E.t0, E.t1, se[e]); E.tol = d > S.tol ? 1.05 * d : 0; R.off = std::max(R.off, d); ++R.moved; }
  for (size_t v = 0; v < S.v.size(); ++v) { bool all = true; for (size_t e = 0; e < S.e.size(); ++e) if ((S.e[e].v0 == (int)v || S.e[e].v1 == (int)v) && !do_[e]) all = false; if (all && !stuck[v] && !R.left) S.v[v].tol = 0; }
  if (!R.moved) throw FastError("near", "the surfaces on either side of the edges that are off do not meet there"); flocal::sound(S); if (report) *report = R; return S; }

inline Solid dropMicroEdges(const Solid& in, double length = 0, MendReport* report = nullptr) {
  Solid S = in; const double len = length > 0 ? length : 1e-5 * fcap::sizeOf(S); const auto n = flocal::uses(S); MendReport R; std::vector<char> tiny(S.e.size(), 0); std::vector<double> L(S.e.size(), 0); for (size_t e = 0; e < S.e.size(); ++e) if (n[e] == 1) { L[e] = wireLength({strandOf(S.e[e])}); tiny[e] = L[e] <= len; if (tiny[e]) R.most = std::max(R.most, L[e]); }
  std::vector<char> gone(S.e.size(), 0); std::vector<int> g(S.v.size()); std::iota(g.begin(), g.end(), 0);
  for (Face& f : S.f) { std::vector<Ring> keep; for (Ring& r : f.rings) { if (r.h.empty()) { keep.push_back(r); continue; } bool all = true; for (const Half& h : r.h) all = all && tiny[(size_t)h.e]; if (all) { for (const Half& h : r.h) { gone[(size_t)h.e] = 1; ++R.moved; } continue; }
      // (two edges of one ring have to stay, or one that is closed: a sliver whose corners are all near one another is no face any more)
      std::vector<Half> l; for (const Half& h : r.h) { if (!tiny[(size_t)h.e]) { l.push_back(h); continue; } const Edge& E = S.e[(size_t)h.e]; const int a = ftidy::rootOf(g, E.v0), b = ftidy::rootOf(g, E.v1); if (a != b) { g[(size_t)std::max(a, b)] = std::min(a, b); } gone[(size_t)h.e] = 1; ++R.moved; } r.h = std::move(l); keep.push_back(std::move(r)); }
    if (keep.empty()) throw FastError("input", "a whole face is smaller than that"); f.rings = std::move(keep); }
  if (!R.moved) throw FastError("miss", "no free edge is that short"); std::vector<P3> sum(S.v.size()); std::vector<int> m(S.v.size(), 0); for (size_t v = 0; v < S.v.size(); ++v) { const size_t r = (size_t)ftidy::rootOf(g, (int)v); sum[r] = sum[r] + S.v[v].p; ++m[r]; } std::vector<P3> was; for (const Vertex& v : S.v) was.push_back(v.p);
  for (size_t v = 0; v < S.v.size(); ++v) if (m[v] > 1) S.v[v].p = sum[v] * (1.0 / m[v]); for (size_t v = 0; v < S.v.size(); ++v) { const size_t r = (size_t)ftidy::rootOf(g, (int)v); if (m[r] > 1) S.v[r].tol = std::max(S.v[r].tol, S.v[v].tol + 1.05 * dist(S.v[r].p, was[v])); }
  for (size_t e = 0; e < S.e.size(); ++e) if (!gone[e]) { Edge& E = S.e[e]; const int a = ftidy::rootOf(g, E.v0), b = ftidy::rootOf(g, E.v1); if (a == b && E.v0 != E.v1 && wireLength({strandOf(E)}) <= 4 * len) throw FastError("input", "a whole face is smaller than that"); E.v0 = a; E.v1 = b; } for (Face& f : S.f) for (Ring& r : f.rings) if (r.pole >= 0) r.pole = ftidy::rootOf(g, r.pole);
  ftidy::compact(S); flocal::sound(S); if (report) *report = R; return S; }

enum class Refill { Line, Extend, Curve };

namespace fmend {
struct Stop { size_t i = 0; double t = 0; P3 p; };  // a place of a path: its piece, the parameter
inline double lengthTo(const Path& w, const Stop& s) { double l = 0; for (size_t i = 0; i < s.i; ++i) l += wireLength({w[i]}); Strand q = w[s.i]; (q.rev ? q.t0 : q.t1) = s.t; return l + (q.t1 > q.t0 ? wireLength({q}) : 0); }
inline Path upTo(const Path& w, const Stop& s) { Path r(w.begin(), w.begin() + (long long)s.i + 1); Strand& q = r.back(); (q.rev ? q.t0 : q.t1) = s.t; if (!(q.t1 - q.t0 > 1e-12 * (std::fabs(q.t0) + std::fabs(q.t1) + 1))) r.pop_back(); return r; }
inline Path from(const Path& w, const Stop& s) { Path r(w.begin() + (long long)s.i, w.end()); Strand& q = r.front(); (q.rev ? q.t1 : q.t0) = s.t; if (!(q.t1 - q.t0 > 1e-12 * (std::fabs(q.t0) + std::fabs(q.t1) + 1))) r.erase(r.begin()); return r; }

// every place where two paths meet, as places of the first
inline std::vector<std::pair<Stop, Stop>> meets(const Path& a, const Path& b, double tol) {
  std::vector<std::pair<Stop, Stop>> r; for (size_t i = 0; i < a.size(); ++i) { const Strand& s = a[i]; auto d = [&](double t) { return fsweep::nearTo(b, s.c.eval(t)).d; }; const int n = s.c.kind == Curve::Line && b.size() == 1 && b[0].c.kind == Curve::Line ? 8 : 200; std::vector<double> v; const double h = (s.t1 - s.t0) / n; for (int k = 0; k <= n; ++k) v.push_back(d(s.t0 + h * k));
    for (int k = 0; k <= n; ++k) { if ((k > 0 && v[(size_t)k - 1] < v[(size_t)k]) || (k < n && v[(size_t)k + 1] < v[(size_t)k])) continue; double lo = s.t0 + h * std::max(0, k - 1), hi = s.t0 + h * std::min(n, k + 1); const double w = 0.3819660112501051; double x = lo + w * (hi - lo), y = hi - w * (hi - lo), fx = d(x), fy = d(y); for (int it = 0; it < 80 && hi - lo > 1e-15 * (std::fabs(lo) + std::fabs(hi) + (s.t1 - s.t0)); ++it) { if (fx <= fy) { hi = y; y = x; fy = fx; x = lo + w * (hi - lo); fx = d(x); } else { lo = x; x = y; fx = fy; y = hi - w * (hi - lo); fy = d(y); } }
      double t = 0.5 * (lo + hi); for (double e : {s.t0, s.t1}) if (d(e) <= d(t)) t = e; const P3 p = s.c.eval(t); const fsweep::Place q = fsweep::nearTo(b, p); if (q.d > tol) continue; bool dup = false; for (const auto& o : r) dup = dup || dist(o.first.p, p) <= 10 * tol; if (!dup) r.push_back({{i, t, p}, {q.i, q.t, b[q.i].c.eval(q.t)}}); } }
  return r; }

// the strand s (its end) going on, `far` long: a line and a circle as such, others along their direction there
inline Path onwards(const Strand& s, double far) {
  if (s.c.kind == Curve::Line) { Strand q = s; if (s.rev) { q.t1 = s.t0; q.t0 = s.t0 - far; } else { q.t0 = s.t1; q.t1 = s.t1 + far; } return {q}; }
  if (s.c.kind == Curve::Circle) { const double left = TWO_PI - (s.t1 - s.t0); if (!(left > 1e-9)) return {}; Strand q = s; if (s.rev) { q.t1 = s.t0; q.t0 = s.t0 - left; } else { q.t0 = s.t1; q.t1 = s.t1 + left; } return {q}; }
  const P3 p = fsweep::last(s); return linePath({p, p + fsweep::way(s, true) * far}); }
}  // namespace fmend

inline Solid replaceEdge(const Solid& in, std::vector<int> edges, Refill how, const Path& path = {}, Path* old = nullptr) {
  using namespace fmend; if (edges.empty()) throw FastError("input", "no edge is chosen"); std::sort(edges.begin(), edges.end()); edges.erase(std::unique(edges.begin(), edges.end()), edges.end()); const auto n = flocal::uses(in); for (int e : edges) if (e < 0 || e >= (int)n.size()) throw FastError("input", "no such edge"); else if (n[(size_t)e] != 1) throw FastError("input", "an edge between two faces"); auto chosen = [&](const Half& h) { return std::binary_search(edges.begin(), edges.end(), h.e); };
  int f = -1; size_t ri = 0; for (size_t i = 0; i < in.f.size(); ++i) for (size_t r = 0; r < in.f[i].rings.size(); ++r) for (const Half& h : in.f[i].rings[r].h) if (h.e == edges[0]) { f = (int)i; ri = r; } if (f < 0) throw FastError("input", "no such edge"); Solid S = in; std::vector<Half> h = S.f[(size_t)f].rings[ri].h; const size_t m = h.size(), k = edges.size(); size_t c = 0; for (const Half& x : h) c += chosen(x); if (c != k) throw FastError("input", "the edges are not of one ring");
  const Surf& s = in.f[(size_t)f].s; const double size = fcap::sizeOf(S), tol = std::max(S.tol, 1e-7 * size); const fpull::Puller P(in, f, tol, size, true); auto strand = [&](const Half& x) { return strandOf(S.e[(size_t)x.e], x.rev); };
  auto pulled = [&](const Path& w, bool closed) { Path r; for (const Strand& x : w) { if (offOf(x.c, x.t0, x.t1, {&s}) <= 1e-9 * size) { r.push_back(x); continue; } Path q = P.pulledAll(x.c, x.t0, x.t1, 0.1 * tol, closed && w.size() == 1); if (x.rev) q = fsweep::backwards(q); r.insert(r.end(), q.begin(), q.end()); } for (const Strand& x : r) if (offOf(x.c, x.t0, x.t1, {&s}, 60) > tol) throw FastError("far", "the curve leaves the surface"); return r; };
  auto vertex = [&](const P3& p) { S.v.push_back({p, 0}); return (int)S.v.size() - 1; }; auto put = [&](const Path& w, int a, int b, std::vector<Half>& out) { for (size_t i = 0; i < w.size(); ++i) { const int z = i + 1 == w.size() ? b : vertex(fsweep::last(w[i])); Edge e; e.c = w[i].c; e.t0 = w[i].t0; e.t1 = w[i].t1; e.v0 = w[i].rev ? z : a; e.v1 = w[i].rev ? a : z; for (int q = 0; q < 2; ++q) { Vertex& v = S.v[(size_t)(q ? e.v1 : e.v0)]; const double d = dist(v.p, e.c.eval(q ? e.t1 : e.t0)); if (d > S.tol) v.tol = std::max(v.tol, 1.05 * d); } out.push_back({(int)S.e.size(), w[i].rev}); S.e.push_back(e); a = z; } };
  std::vector<Half> now; if (old) old->clear();
  if (k == m) {  // the whole ring: a closed curve in its place, or one corner that the run begins and ends in
    if (how != Refill::Curve || path.empty() || dist(fsweep::first(path[0]), fsweep::last(path.back())) > tol) throw FastError("input", "a whole ring needs a closed curve in its place"); if (old) for (const Half& x : h) old->push_back(strand(x)); Path w = pulled(path, true); const int v = vertex(fsweep::first(w[0]));
    // it has to run round the same way as the old one: told by the area either makes
    auto turn = [&](const Path& q) { P3 a; const P3 o = fsweep::first(q[0]); P3 l = o; for (const Strand& x : q) for (int i = 1; i <= 48; ++i) { const double t = i / 48.0; const P3 e = x.c.eval(x.rev ? x.t1 - t * (x.t1 - x.t0) : x.t0 + t * (x.t1 - x.t0)); a = a + cross(l - o, e - o); l = e; } return a; }; Path was; for (const Half& x : h) was.push_back(strand(x)); if (dot(turn(was), turn(w)) < 0) w = fsweep::backwards(w); put(w, v, v, now); }
  else {
    size_t a = 0; while (!(chosen(h[a]) && !chosen(h[(a + m - 1) % m]))) ++a; std::rotate(h.begin(), h.begin() + (long long)a, h.end()); for (size_t i = 0; i < k; ++i) if (!chosen(h[i])) throw FastError("input", "the edges do not follow one another"); if (old) for (size_t i = 0; i < k; ++i) old->push_back(strand(h[i]));
    const P3 A = fsweep::first(strand(h[0])), B = fsweep::last(strand(h[k - 1])); const int va = h[0].rev ? S.e[(size_t)h[0].e].v1 : S.e[(size_t)h[0].e].v0, vb = h[k - 1].rev ? S.e[(size_t)h[k - 1].e].v0 : S.e[(size_t)h[k - 1].e].v1; const Half hp = h[m - 1], hn = h[k]; std::vector<Half> rest(h.begin() + (long long)k, h.end());
    const Path L0{strand(hp)}, R0 = fsweep::backwards({strand(hn)}); const double far = 4 * size;  // the edges on either side, each running towards the gap
    auto wide = [&](const Path& w) { Path r = w; if (n[(size_t)(&w == &L0 ? hp : hn).e] != 1) return r; for (Strand q : onwards(w.back(), far)) { if (offOf(q.c, q.t0, q.t1, {&s}) > 1e-9 * size) { if (s.kind == Surf::Plane || q.c.kind == Curve::Circle) continue; q.t1 = q.t0 + 0.5 * size; try { for (const Strand& z : P.pulledAll(q.c, q.t0, q.t1, 0.1 * tol, false)) r.push_back(z); } catch (const FastError&) {} continue; } r.push_back(q); } return r; };
    Path nl, nr, fill; const Path L = wide(L0), Rr = wide(R0); Stop sl{0, 0, A}, sr{0, 0, B}; bool ml = false, mr = false;
    if (how == Refill::Line) { if (dist(A, B) <= tol) throw FastError("input", "the edges begin and end in one place"); fill = pulled(linePath({A, B}), false); }
    else if (how == Refill::Extend) {  // where both go on beyond their ends
      double best = 1e300; for (const auto& q : meets(L, Rr, tol)) { if (q.first.i == 0 || q.second.i == 0) continue; const double d = lengthTo(L, q.first) + lengthTo(Rr, q.second); if (d < best) { best = d; sl = q.first; sr = q.second; ml = mr = true; } } if (!ml) throw FastError("far", "the edges on either side do not meet"); }
    else {
      if (path.empty()) throw FastError("input", "no curve is given"); Path w = pulled(path, false); const bool shut = dist(fsweep::first(w[0]), fsweep::last(w.back())) <= tol; if (!shut && dist(fsweep::first(w[0]), A) + dist(fsweep::last(w.back()), B) > dist(fsweep::first(w[0]), B) + dist(fsweep::last(w.back()), A)) w = fsweep::backwards(w);
      if (!shut && dist(fsweep::first(w[0]), A) <= tol && dist(fsweep::last(w.back()), B) <= tol) fill = w;
      else { auto best = [&](const Path& side, const P3& end, Stop& on, Stop& at) { double b = 1e300; for (const auto& q : meets(side, w, tol)) { const double d = dist(q.first.p, end); if (d < b) { b = d; on = q.first; at = q.second; } } return b < 1e300; }; Stop wa, wb; if (!best(L, A, sl, wa) || !best(Rr, B, sr, wb)) throw FastError("far", "the curve does not reach the edges on either side"); if (dist(wa.p, wb.p) <= tol) throw FastError("far", "the curve does not close the gap");
        if (shut) {  // of the two ways round from the one side to the other the one that keeps nearer to what goes
          auto way = [&](const Path& z, const Stop& x, const Stop& y) { const bool on = x.i < y.i || (x.i == y.i && (z[x.i].rev ? x.t > y.t : x.t < y.t)); Path r; if (on) return from(upTo(z, y), Stop(x)); r = from(z, x); const Path e = upTo(z, y); r.insert(r.end(), e.begin(), e.end()); return r; }; const Path back = fsweep::backwards(w); auto other = [&](Stop x) { x.i = w.size() - 1 - x.i; return x; }; const Path a = way(w, wa, wb), b = way(back, other(wa), other(wb));
          Path was; for (size_t i = 0; i < k; ++i) was.push_back(strand(h[i])); auto off = [&](const Path& z) { double d = 0; for (int i = 1; i < 8; ++i) { const Strand& q = z[z.size() * (size_t)i / 8]; d += fsweep::nearTo(was, q.c.eval(q.t0 + (q.t1 - q.t0) * i / 8)).d; } return d; }; fill = off(a) <= off(b) ? a : b; }
        else { if (wa.i > wb.i || (wa.i == wb.i && (w[wa.i].rev ? wa.t < wb.t : wa.t > wb.t))) { w = fsweep::backwards(w); wa.i = w.size() - 1 - wa.i; wb.i = w.size() - 1 - wb.i; } fill = from(upTo(w, wb), wa); } ml = mr = true; } }
    // the edges on either side, as long as they are now
    int a1 = va, b1 = vb; auto side = [&](const Path& w, const Stop& at, const Half& x, bool left, int& v) { if (dist(at.p, left ? A : B) <= tol) return std::vector<Half>{x}; if (n[(size_t)x.e] != 1) throw FastError("input", "the edge next to it joins another face and has to stay"); v = vertex(at.p); const Edge E = S.e[(size_t)x.e]; const int o = left ? (x.rev ? E.v1 : E.v0) : (x.rev ? E.v0 : E.v1); Path q = upTo(w, at); if (q.empty()) throw FastError("far", "nothing is left of the edge next to it"); if (q.size() == 2 && q[0].rev == q[1].rev && (q[0].c.kind == Curve::Line || q[0].c.kind == Curve::Circle) && w[1].c.kind == q[0].c.kind) { if (q[0].rev) q[0].t0 = q[1].t0; else q[0].t1 = q[1].t1; q.pop_back(); } std::vector<Half> r; if (left) put(q, o, v, r); else put(fsweep::backwards(q), v, o, r); return r; };
    if (ml && how == Refill::Extend) { if (dist(sl.p, sr.p) > 2 * tol) throw FastError("far", "the edges on either side do not meet"); }
    if (rest.size() == 1 && ml) {  // one edge is on both sides: it goes from the one end to the other
      if (n[(size_t)hp.e] != 1) throw FastError("input", "the edge next to it joins another face and has to stay"); const Strand z = strand(hp); const bool in0 = sl.i == 0, in1 = sr.i == 0; if (how == Refill::Extend || !in0 || !in1) { if (z.c.kind != Curve::Circle && how == Refill::Extend) throw FastError("far", "the edges on either side do not meet"); }
      if (!in0 || !in1) throw FastError("far", "the curve does not reach the edges on either side"); Strand y = z; const double ta = sl.t, tb = sr.t; if (z.rev) { y.t0 = ta; y.t1 = tb; } else { y.t0 = tb; y.t1 = ta; } if (!(y.t1 > y.t0)) throw FastError("far", "nothing is left of the edge next to it"); a1 = vertex(sl.p); b1 = vertex(sr.p); put(fill, a1, b1, now); put({y}, b1, a1, now); }
    else {
      std::vector<Half> x, y; if (ml) { x = side(L, sl, hp, true, a1); if (how == Refill::Extend) { const size_t nv = S.v.size(); y = side(Rr, sr, hn, false, b1); if (S.v.size() > nv && b1 != a1) { for (Edge& e : S.e) { if (e.v0 == b1) e.v0 = a1; if (e.v1 == b1) e.v1 = a1; } } } else y = side(Rr, sr, hn, false, b1); }
      else { x = {hp}; y = {hn}; }
      if (!fill.empty()) put(fill, a1, b1, now); now.insert(now.end(), y.begin(), y.end()); now.insert(now.end(), rest.begin() + 1, rest.end() - 1); now.insert(now.end(), x.begin(), x.end()); } }
  S.f[(size_t)f].rings[ri].h = std::move(now); ftidy::compact(S); flocal::sound(S); return S; }

}  // namespace fb
