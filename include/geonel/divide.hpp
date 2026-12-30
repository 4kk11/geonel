// fb_divide.hpp - faces cut along the knots of their surfaces, whatever they are trimmed to and joined to (Rhino: ConvertToBeziers, ConvertToSingleSpans, DivideAlongCreases).
//
//   cutAtKnots(S, Divide::Spans)       every face in the pieces of its spans, each a sheet by itself on a surface of one span (a Bezier patch). Planes, cylinders ... are told as B-splines first
//   cutAtKnots(S, Divide::Creases)     where a surface has an edge in itself the face gets one; all stays joined
//   cutAtKnots(S, Divide::Tangents)    the same, and where two pieces of it only go on in one another (a knot as often as the degree)
//   knotOutIn(S, face, r, &off)        a knot of one face of several taken out (Rhino: RemoveKnot): joined still, if that changes nothing; else the face by itself, and the others
// The shape and the borders stay as they are. Refused (FastError): input; miss: there is nothing to cut; budget; and what cutting a face refuses
#pragma once
#include "fb_moments.hpp"
#include "fb_rework.hpp"
#include "fb_trim.hpp"
#include "fb_untrim.hpp"

namespace fb {

enum class Divide { Spans, Creases, Tangents };

namespace fdivide {
// is there an edge (or only a joint) across the surface at a knot x of the one direction?
inline bool joint(const Surf& s, int dir, double x, Divide how) {
  const Knots &k = dir ? s.kv : s.ku, &o = dir ? s.ku : s.kv; if (how == Divide::Spans) return true; int m = 0; for (double t : k.t) m += std::fabs(t - x) <= 1e-12 * (k.hi() - k.lo()); if (m < k.deg) return false; if (how == Divide::Tangents) return true;
  const double h = 1e-7 * (k.hi() - k.lo()); for (int i = 0; i <= 24; ++i) { const double y = o.lo() + (o.hi() - o.lo()) * (i + 0.37) / 25; P3 a[5], b[5]; if (dir) { s.eval(y, x - h, a); s.eval(y, x + h, b); } else { s.eval(x - h, y, a); s.eval(x + h, y, b); } const P3 p = a[dir], q = b[dir]; if (norm(cross(p, q)) > 1e-5 * norm(p) * norm(q) || dot(p, q) < 0) return true; } return false; }
inline std::vector<double> cuts(const Surf& s, int dir, Divide how) { const Knots& k = dir ? s.kv : s.ku; std::vector<double> r; const double e = 1e-9 * (k.hi() - k.lo()); for (double x : k.t) if (x > k.lo() + e && x < k.hi() - e && (r.empty() || x > r.back() + e) && joint(s, dir, x, how)) r.push_back(x); return r; }
// the surface of a face as a B-spline that looks the same way
inline Surf splineAt(const Solid& S, int f) { const Surf& a = S.f[(size_t)f].s; if (a.kind == Surf::BSpline) return nurbs::clamped(a); Surf s; if (!wholeFace(S, f, s)) s = nurbsOf(S, f); const double u = s.ku.lo() + 0.43 * s.periodU(), v = s.kv.lo() + 0.45 * s.periodV(); const UV q = a.nearest(s.eval(u, v)); if (dot(s.normal(u, v), a.normal(q.u, q.v)) < 0) s = nurbs::swapped(s); return s; }
}  // namespace fdivide

inline std::vector<Solid> cutAtKnots(const Solid& in, Divide how) {
  Solid S = in; const double size = fcap::sizeOf(S); int cut = 0; if (S.f.empty()) throw FastError("input", "nothing is given"); const size_t most = 2000;
  for (size_t f = 0; f < S.f.size(); ++f) { if (how != Divide::Spans && S.f[f].s.kind != Surf::BSpline) continue; Surf s = fdivide::splineAt(S, (int)f); std::vector<double> c[2] = {fdivide::cuts(s, 0, how), fdivide::cuts(s, 1, how)}; if (c[0].empty() && c[1].empty()) { if (how == Divide::Spans) S.f[f].s = s; continue; } if ((c[0].size() + 1) * (c[1].size() + 1) > most) throw FastError("budget", "more than two thousand pieces"); 
    const double mark = 3.0 * ((double)f + 1) * s.periodU(); for (double& t : s.ku.t) t += mark; for (double& x : c[0]) x += mark; S.f[f].s = s;  // (told from other faces of the same surface by its range, till it is cut)
    Drawn d; d.off = 1e-6 * size; for (int k = 0; k < 2; ++k) { std::vector<double> at = c[k]; if (!at.empty() && (k ? s.closedV : s.closedU)) at.insert(at.begin(), (k ? s.kv : s.ku).lo()); const Knots& o = k ? s.ku : s.kv; for (double x : at) { const Edge e = flocal::isoEdge(s, 1 - k, x, o.lo(), o.hi()); if (edgeBox(e).size() > 1e-9 * size) d.w.push_back({strandOf(e)}); } }
    const size_t before = S.f.size(); try { S = splitFace(S, (int)f, d); } catch (const FastError& e) { if (e.kind != "miss") throw; } cut += S.f.size() > before; if (S.f.size() > most) throw FastError("budget", "more than two thousand pieces");
    // each piece on its own part of the surface
    for (Face& F : S.f) { if (F.s.kind != Surf::BSpline || F.s.cp.size() != s.cp.size() || F.s.ku.t != s.ku.t || F.s.kv.t != s.kv.t) continue; Solid one = S; one.f = {F}; ftidy::compact(one); UV q; P3 p; if (faceDomain(one, 0).inside(q, p)) q = s.nearest(p); else { q = {0, 0}; int n = 0; for (const Half& h : F.rings.at(0).h) for (double t : {0.21, 0.5, 0.83}) { const UV z = s.nearest(ftidy::along(S.e[(size_t)h.e], t)); q.u += z.u; q.v += z.v; ++n; } q.u /= n; q.v /= n; }  // (a sliver: its cell is a rectangle, and has the mean of its border in it)
      double lo[2], hi[2]; for (int k = 0; k < 2; ++k) { const Knots& K = k ? s.kv : s.ku; const double x = k ? q.v : q.u; lo[k] = K.lo(); hi[k] = K.hi(); for (double t : c[k]) { if (t <= x) lo[k] = std::max(lo[k], t); else hi[k] = std::min(hi[k], t); } }
      const bool cu = s.closedU && c[0].empty(), cv = s.closedV && c[1].empty(); Surf z = nurbs::part(s, lo[0], hi[0], lo[1], hi[1]); z.closedU = cu; z.closedV = cv; for (double& t : z.ku.t) t -= mark; F.s = std::move(z); } }
  if (!cut && !(how == Divide::Spans && in.f.size() > 1)) throw FastError("miss", how == Divide::Spans ? "it is one piece already" : "there is no crease in it");
  std::string why; CheckOptions o; o.sheet = !fmom::shut(S); if (!fastCheck(S, &why, o)) throw FastError("check", why); if (how != Divide::Spans) return {S}; std::vector<Solid> r; for (int f = 0; f < (int)S.f.size(); ++f) r.push_back(faceSheet(S, f)); return r; }

inline std::vector<Solid> knotOutIn(const Solid& S, int face, const Rework& r, double* off = nullptr) {
  if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); double d = 0; const Solid one = reworked(faceSheet(S, face), 0, r, &d); if (off) *off = d; if (S.f.size() == 1) return {one};
  if (d <= 1e-9 * fcap::sizeOf(S)) { Solid R = S; R.f[(size_t)face].s = one.f[0].s; R.f[(size_t)face].flip = one.f[0].flip; std::string why; CheckOptions o; o.sheet = !fmom::shut(R); if (fastCheck(R, &why, o)) return {R}; }
  std::vector<Solid> out{one}; std::vector<char> rest(S.f.size(), 1); rest[(size_t)face] = 0; funtrim::pieces(S, rest, out); return out; }

// a curve cut where it turns and where two pieces of it only go on in one another (a knot as often as the degree)
inline std::vector<Path> dividedAtJoints(const Path& p) {
  std::vector<Path> r; for (const Strand& s : p) { if (s.c.kind != Curve::BSpline) { r.push_back({s}); continue; } const fin::Spline q = fsweep::splineOf(s); Curve c; c.kind = Curve::BSpline; c.k = q.k; c.cp = q.cp; c.w = q.w; std::vector<double> t{c.k.lo()}; const double e = 1e-9 * (c.k.hi() - c.k.lo()); for (double x : c.k.t) { if (x <= t.back() + e || x >= c.k.hi() - e) continue; int m = 0; for (double y : c.k.t) m += std::fabs(y - x) <= e; if (m >= c.k.deg) t.push_back(x); } t.push_back(c.k.hi()); for (size_t i = 0; i + 1 < t.size(); ++i) { const Curve z = nurbs::part(c, t[i], t[i + 1]); r.push_back({strandOf(z, z.k.lo(), z.k.hi())}); } }
  if (r.size() < 2) throw FastError("miss", "it is one piece already"); return r; }

}  // namespace fb
