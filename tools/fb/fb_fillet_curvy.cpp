// fb_fillet_curvy.cpp - edges that bend a lot, or lie beside faces that do, rounded with fastFillet: solved, refused, wrong, how long. One JSON line a task. (tools/fb/fb_fillet_curvy.py)
//   fb_fillet_curvy shape <family> <seed> [from]      a solid made from a seed; families: see made()
//   fb_fillet_curvy file <file.step> <seed> [from]    every sound solid of a file, of the first 8
//   env CURVY_KEEP=<folder>: the solid and every result as STEP. CURVY_INPUT=1: the solids only. CURVY_ONLY=<task>: that one only. CURVY_LIMIT=<seconds, 20>
//   CURVY_PLACES=<16>: at how many places of a blend the judge looks (a touch that leaps over a sharp bend shows in a hundredth of its length)
// Up to 4 edges of a solid, those that bend most first, each with the radius 0.15, 0.4, 0.7, 0.9, 1.3 times the least radius of curvature there (but no more than 0.15 of the solid):
//   edge    the least radius of curvature of the edge (and what goes on from it) itself        face    that of the two faces beside it, where they bend round the ball
//   jump    the largest step of the curvature where one edge of the chain goes on in the next, as a share of the larger one
//   fits    told without fastFillet, by a ball at 64 places of each edge of the chain and where its faces bend most, grown from nothing to the radius: "yes" it touches both faces within their borders and lies clear of
//           all others (but those the chain ends at); "none" no ball touches both; "bend" a face beside the edge bends more than the ball; "off" the ball runs over the border of a face;
//           "hits" another face lies in its way. at: the share of the places where it is not "yes". The first and the last twentieth of an open chain do not count
// A refusal where it says "yes" is one too many. Where it does not, the ball does not simply roll along: what is asked for is not told by the rolling alone, and is counted apart.
#include "fast/fb_curvature.hpp"
#include "fast/fb_extrude.hpp"
#include "fast/fb_revolve.hpp"
#include "fast/fb_skin.hpp"
#include "fast/fb_step_open.hpp"
#include "fast/fb_step_out.hpp"
#include "fillet_judge.hpp"
#include <atomic>
#include <chrono>
#include <fstream>
#include <map>
#include <sstream>
#include <thread>
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
static double cpu() { FILETIME a, b, k, u; GetProcessTimes(GetCurrentProcess(), &a, &b, &k, &u); auto f = [](const FILETIME& t) { return ((unsigned long long)t.dwHighDateTime << 32 | t.dwLowDateTime) * 1e-7; }; return f(k) + f(u); }
#else
#include <ctime>
static double cpu() { return (double)std::clock() / CLOCKS_PER_SEC; }
#endif
using namespace fb;
static double wall() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }
struct Dice { std::mt19937 g; explicit Dice(unsigned s) : g(s) {} double operator()(double a, double b) { return a + (b - a) * (g() / 4294967296.0); } int pick(int n) { return (int)(g() % (unsigned)n); } };

static Solid standing(const Path& p, double h) { const std::vector<Solid> l = extrudeCurves({p}, linePath({{0, 0, 0}, {0, 0, h}})); if (l.size() != 1) throw FastError("shape", "not one solid"); return l[0]; }
static Frame at(const P3& o, const P3& z) { return frameZ(o, unit(z)); }
static Solid slanted(const Solid& S, Dice& U, double z) { const P3 n = unit(P3{U(-0.6, 0.6), U(-0.6, 0.6), 1}); Frame f = at({0, 0, z}, n); f.o = f.o - f.x * 60 - f.y * 60; return fastBoolean(S, makeBox(f, 120, 120, 60), Op::Difference); }  // cut off above a leaning plane
static Solid made(const std::string& w, unsigned seed) {
  unsigned h = seed * 2654435761u; for (char c : w) h = h * 131u + (unsigned char)c; Dice U(h);
  if (w == "lobes") {       // a post whose outline is a free curve with narrow lobes and tight hollows
    const int n = 4 + U.pick(4); std::vector<P3> p; for (int i = 0; i < 2 * n; ++i) { const double a = PI * (i + U(-0.25, 0.25)) / n, r = i % 2 ? U(4, 7) : U(8, 11); p.push_back({r * std::cos(a), r * std::sin(a), 0}); } const Solid S = standing(interpPath(p, true), U(6, 10)); return U.pick(2) ? S : slanted(S, U, 5); }
  if (w == "ellipse") {     // a flat ellipse, cut straight or leaning
    const double a = U(6, 12); const Solid S = standing(ellipsePath(Frame(), a, a * U(0.12, 0.7)), U(5, 9)); return U.pick(3) ? slanted(S, U, 4) : S; }
  if (w == "corners") {     // a polygon whose corners are small arcs: the curvature leaps from nothing to a lot
    const int n = 3 + U.pick(4); std::vector<P3> p; for (int i = 0; i < n; ++i) { const double a = TWO_PI * (i + U(-0.2, 0.2)) / n, r = U(8, 12); p.push_back({r * std::cos(a), r * std::sin(a), 0}); } const Solid S = standing(filletCorners(linePath(p, true), U(0.3, 2.5)), U(5, 9)); return U.pick(2) ? S : slanted(S, U, 4); }
  if (w == "cross") {       // two posts through one another, or one bored through the other: the edge is where they cross
    const double R = U(4, 6), r = R * U(0.35, 0.97), lean = U(0, 0.6), off = U.pick(2) ? U(0, 1) * (R - r) : 0; const Solid A = makeCylinder(at({0, 0, -15}, {0, 0, 1}), R, 30), B = makeCylinder(at(P3{0, off, 0} - unit(P3{std::cos(lean), 0, std::sin(lean)}) * 15, {std::cos(lean), 0, std::sin(lean)}), r, 30); return fastBoolean(A, B, U.pick(2) ? Op::Union : Op::Difference); }
  if (w == "round") {       // a ball, a cone or a ring with a bore or a post that runs near its border
    const int k = U.pick(3); const double r = U(1, 3); const Solid A = k == 0 ? makeSphere(Frame(), 7) : k == 1 ? makeCone(at({0, 0, -6}, {0, 0, 1}), 8, U(2, 4), 12) : makeTorus(Frame(), 9, U(2.5, 4)); const double x = k == 0 ? U(0, 5) : k == 1 ? U(0, 4) : U(7, 11); const P3 n = unit(P3{U(-0.4, 0.4), U(-0.4, 0.4), 1}); const Solid B = makeCylinder(at(P3{x, 0, 0} - n * (U.pick(2) ? 15 : 0), n), r, 15); return fastBoolean(A, B, U.pick(2) ? Op::Union : Op::Difference); }
  if (w == "neck") {        // a turned free form with a narrow neck, cut off beside its axis or bored across
    std::vector<P3> p; const double lo = U(1, 2.5); const double z[7] = {-9, -6, -2.5, 0, 2.5, 6, 9}, r[7] = {U(5, 7), U(5, 8), lo * U(1.1, 1.8), lo, lo * U(1.1, 1.8), U(5, 8), U(5, 7)}; for (int i = 0; i < 7; ++i) p.push_back({r[i], 0, z[i]}); Path q = linePath({{0, 0, -9}, p[0]}); for (const Strand& s : interpPath(p)) q.push_back(s); q.push_back(linePath({p[6], {0, 0, 9}})[0]);
    const Solid S = fastRevolve(q, {0, 0, 0}, {0, 0, 1}); if (U.pick(2)) return slanted(S, U, U(-1, 6)); return fastBoolean(S, makeCylinder(at({-15, 0, U(-7, 7)}, {1, 0, U(-0.3, 0.3)}), lo * U(0.3, 0.9), 30), Op::Difference); }
  if (w == "wavy") {        // a block with a waving top, with a bore, a post, or a pocket of small corners
    std::array<double, 16> hh; for (double& x : hh) x = U(3, 11); const Solid S = makeBumpy(Frame(), 14, 14, hh); const int k = U.pick(3); if (k == 0) return S; const P3 c{U(4, 10), U(4, 10), 2}; if (k == 1) return fastBoolean(S, makeCylinder(at(c, {U(-0.3, 0.3), U(-0.3, 0.3), 1}), U(0.8, 3), 20), U.pick(2) ? Op::Union : Op::Difference);
    std::vector<P3> p; const double a = U(1.5, 3.5), b = U(1.5, 3.5); for (int i = 0; i < 4; ++i) p.push_back({c.x + (i == 1 || i == 2 ? a : -a), c.y + (i > 1 ? b : -b), 0}); Frame up; up.o = {0, 0, 2}; return fastBoolean(S, moved(standing(filletCorners(linePath(p, true), U(0.3, 1.2)), 20), up), Op::Difference); }
  if (w == "loft") {        // from an ellipse to a lobed outline
    std::vector<P3> p, q; for (int i = 0; i < 10; ++i) { const double a = TWO_PI * i / 10, r = U(4, 8); p.push_back({r * std::cos(a), r * std::sin(a), 9}); q.push_back({8 * std::cos(a), 5 * std::sin(a), 0}); } const Solid S = fastLoft({interpPath(q, true), interpPath(p, true)}); return U.pick(2) ? S : slanted(S, U, 6); }
  throw FastError("input", "no such family"); }

struct Seen { double edge = 1e300, face = 1e300, jump = 0; };
static std::vector<int> chainOf(const Solid& A, int e, double r) { ffil::Body B; B.s = A; for (size_t i = 0; i < A.f.size(); ++i) B.from.push_back((int)i); ffil::Work W(B, {}, 1e-7, nullptr); std::vector<int> l; for (const ffil::Link& x : W.chainOf(e, r).l) l.push_back(x.e); return l; }
static void sides(const Solid& A, const EdgeInfo& I, ffil::Side s[2]) { const int f[2] = {I.f0, I.f1}; for (int k = 0; k < 2; ++k) { const Face& F = A.f[(size_t)f[k]]; s[k].s = &F.s; s[k].face = f[k]; s[k].sg = (I.kind > 0 ? -1 : 1) * (F.flip ? -1 : 1); } }
// how much the face on this side bends round the ball at a place
static double round1(const ffil::Side& x, const UV& q) { const FaceBend f = bendAt(*x.s, false, q); return f.ok ? x.sg > 0 ? f.k1 : -f.k2 : 0; }
// where along an edge something is greatest: the peaks of 256 places, each closed in on (a free curve may bend sharply over a thousandth of its length)
static std::vector<std::pair<double, double>> peaks(const Edge& g, const std::function<double(double)>& f) { const int N = 256; std::vector<double> y; for (int i = 0; i <= N; ++i) y.push_back(f(g.t0 + (g.t1 - g.t0) * i / N)); std::vector<std::pair<double, double>> l;
  for (int i = 0; i <= N; ++i) { if ((i && y[(size_t)i - 1] > y[(size_t)i]) || (i < N && y[(size_t)i + 1] >= y[(size_t)i])) continue; double a = std::max(0, i - 1), b = std::min(N, i + 1); auto at = [&](double x) { return g.t0 + (g.t1 - g.t0) * x / N; }; for (int k = 0; k < 40; ++k) { const double u = a + (b - a) / 3, v = b - (b - a) / 3; (f(at(u)) < f(at(v)) ? a : b) = f(at(u)) < f(at(v)) ? u : v; } const double x = at(0.5 * (a + b)), z = f(x); l.push_back(z > y[(size_t)i] ? std::make_pair(z, x) : std::make_pair(y[(size_t)i], at(i))); }
  std::sort(l.rbegin(), l.rend()); return l; }
static Seen bends(const Solid& A, const std::vector<EdgeInfo>& E, const std::vector<int>& chain) {
  Seen r; std::vector<std::pair<P3, double>> ends; for (int e : chain) { const Edge& g = A.e[(size_t)e]; ffil::Side s[2]; sides(A, E[(size_t)e], s); auto own = [&](double t) { const CurveBend b = curveBend(g.c, t); return b.ok ? b.k : 0; }; { const auto l = peaks(g, own); if (!l.empty() && l[0].first > 0) r.edge = std::min(r.edge, 1 / l[0].first); }
    for (double t : {g.t0, g.t1}) { const P3 p = g.c.eval(t); const double k = own(t); for (const auto& q : ends) if (dist(q.first, p) < 10 * A.tol && std::max(q.second, k) > 0) r.jump = std::max(r.jump, std::fabs(q.second - k) / std::max(q.second, k)); ends.push_back({p, k}); }
    for (const ffil::Side& x : s) { const auto l = peaks(g, [&](double t) { return round1(x, x.s->nearest(g.c.eval(t))); }); if (!l.empty() && l[0].first > 0) r.face = std::min(r.face, 1 / l[0].first); } }
  return r; }
// How far the lines of touch of the free-form blends are off the faces of A, in tolerances, looked at in every piece of the blend by itself: a touch that leaps over a sharp bend does so in a piece a thousandth of the
// radius long, which places taken at random do not find (of 15 that were known, 400 places a blend found none)
static double leap(const Solid& A, const Solid& R, const std::vector<char>& blend, double r) {
  std::vector<Surf> w; std::vector<Box> bx; for (size_t f = 0; f < A.f.size(); ++f) { w.push_back(A.f[f].s); ffil::goOn(w.back(), 4 * r, A.tol); bx.push_back(faceBox(A, (int)f)); bx.back().grow(2 * r); } double worst = 0;
  for (size_t f = 0; f < R.f.size(); ++f) { const Surf& s = R.f[f].s; if (blend[f] != 1 || s.kind != Surf::BSpline || s.ku.deg != 2 || s.ku.t.size() != 6) continue; const Domain D = faceDomain(R, (int)f);
    for (size_t i = 0; i + 1 < s.kv.t.size(); ++i) { const double a = s.kv.t[i], b = s.kv.t[i + 1]; if (!(b > a)) continue; const UV in{0.5, 0.5 * (a + b)}; if (D.whereUV(in, s.eval(in.u, in.v), R.tol) <= 0) continue;
      for (double u : {0.0, 1.0}) for (double k : {0.25, 0.5, 0.75}) { const P3 p = s.eval(u, a + k * (b - a)); double d = 1e300; for (int all = 0; all < 2 && d > A.tol; ++all) for (size_t g = 0; g < w.size() && d > A.tol; ++g) { const Box& q = bx[g]; if (!all && (p.x < q.lo.x || p.y < q.lo.y || p.z < q.lo.z || p.x > q.hi.x || p.y > q.hi.y || p.z > q.hi.z)) continue; const UV e = w[g].nearest(p); d = std::min(d, dist(w[g].eval(e.u, e.v), p)); } if (d < 1e299) worst = std::max(worst, d / A.tol); } } }
  return worst; }

static std::string fits(const Solid& A, const fj::Faces& X, const std::vector<EdgeInfo>& E, const std::vector<int>& chain, double r, double& bad) {
  std::map<int, int> n; for (int e : chain) for (int v : {A.e[(size_t)e].v0, A.e[(size_t)e].v1}) ++n[v]; std::vector<char> end(A.f.size(), 0); bool open = false; for (const auto& x : n) if (x.second == 1) { open = true; for (size_t e = 0; e < A.e.size(); ++e) if (A.e[e].v0 == x.first || A.e[e].v1 == x.first) for (int f : {E[e].f0, E[e].f1}) if (f >= 0) end[(size_t)f] = 1; }
  std::map<std::string, int> c; int all = 0; for (int e : chain) { const Edge& g = A.e[(size_t)e]; ffil::Side s[2]; sides(A, E[(size_t)e], s); std::vector<char> skip = end; skip[(size_t)s[0].face] = skip[(size_t)s[1].face] = 1; std::vector<char> beside(A.f.size(), 1); beside[(size_t)s[0].face] = beside[(size_t)s[1].face] = 0;
    std::vector<double> at; for (int i = 0; i < 64; ++i) at.push_back((i + 0.5) / 64); for (const ffil::Side& q : s) { const auto l = peaks(g, [&](double t) { return round1(q, q.s->nearest(g.c.eval(t))); }); for (size_t i = 0; i < l.size() && i < 4; ++i) if (l[i].first * r > 0.5) at.push_back((l[i].second - g.t0) / (g.t1 - g.t0)); }  // (and where the faces bend most)
    // and where the place it touches bends most: closed in on between the places beside it (that is not where the edge does)
    auto touch = [&](double x) { const double t = g.t0 + (g.t1 - g.t0) * x; const P3 p = g.c.eval(t), d = curveBend(g.c, t).t; ffil::Ball b; b.qa = s[0].s->nearest(p); b.qb = s[1].s->nearest(p); double was = 0; for (int k = 1; k <= 12; ++k) { const double y = r * k / 12; P3 m; if (k == 1) { if (!ffil::solve3(s[0].s->normal(b.qa.u, b.qa.v), s[1].s->normal(b.qb.u, b.qb.v), d, {s[0].sg * y, s[1].sg * y, 0}, m)) return 1e300; b.c = p + m; } else b.c = p + (b.c - p) * (y / was); was = y; if (!ffil::ballIn(s[0], s[1], y, p, d, b, A.tol, true)) return 1e300; } return std::max(round1(s[0], b.qa), round1(s[1], b.qb)) * r; };
    { std::vector<double> y; const int M = 256; for (int i = 0; i < M; ++i) y.push_back(touch((i + 0.5) / M)); for (int i = 0; i < M; ++i) { if (!(y[(size_t)i] > 0.7 && y[(size_t)i] < 1e299) || (i && y[(size_t)i - 1] > y[(size_t)i]) || (i < M - 1 && y[(size_t)i + 1] > y[(size_t)i])) continue; double a = std::max(0.0, (i - 0.5) / M), b = std::min(1.0, (i + 1.5) / M); for (int k = 0; k < 24; ++k) { const double u = a + (b - a) / 3, v = b - (b - a) / 3; (touch(u) < touch(v) ? a : b) = touch(u) < touch(v) ? u : v; } at.push_back(0.5 * (a + b)); } }
    for (double x : at) { if (open && ((n[g.v0] == 1 && x < 0.05) || (n[g.v1] == 1 && x > 0.95))) continue; ++all; const double t = g.t0 + (g.t1 - g.t0) * x; const P3 p = g.c.eval(t), d = curveBend(g.c, t).t; ffil::Ball b; b.c = p; b.qa = s[0].s->nearest(p); b.qb = s[1].s->nearest(p); const P3 na = s[0].s->normal(b.qa.u, b.qa.v), nb = s[1].s->normal(b.qb.u, b.qb.v); std::string w; double was = 0; bool ok = true;
      for (int k = 1; k <= 24 && ok; ++k) { const double y = r * k / 24; P3 m; if (k == 1) { ok = ffil::solve3(na, nb, d, {s[0].sg * y, s[1].sg * y, 0}, m); if (ok) b.c = p + m; } else b.c = p + (b.c - p) * (y / was); was = y; ok = ok && ffil::ballIn(s[0], s[1], y, p, d, b, A.tol, true); }
      if (!ok) w = "none"; else if (round1(s[0], b.qa) * r > 1 - 1e-6 || round1(s[1], b.qb) * r > 1 - 1e-6 || X.nearest(b.c, &beside) < r * (1 - 1e-6) - 20 * A.tol) w = "bend"; else if (X.D[(size_t)s[0].face].where(b.a, 20 * A.tol) < 0 || X.D[(size_t)s[1].face].where(b.b, 20 * A.tol) < 0) w = "off"; else if (X.nearest(b.c, &skip) < r * (1 - 1e-6) - 20 * A.tol) w = "hits"; if (!w.empty()) ++c[w]; } }
  int sum = 0, most = 0; std::string w = "yes"; for (const auto& x : c) { sum += x.second; if (x.second > most) { most = x.second; w = x.first; } } bad = all ? (double)sum / all : 0; return w; }

static std::atomic<double> since{-1};
static int run(const Solid& A, const std::string& head, unsigned seed, int base, int from, const std::string& name) {
  const double L = fvol::edgeBox(A).size(); const std::vector<EdgeInfo> E = filletEdges(A); const char *keep = std::getenv("CURVY_KEEP"), *only = std::getenv("CURVY_ONLY"); auto put = [&](const Solid& S, const std::string& n) { if (keep) try { std::ofstream(std::string(keep) + "/" + n + ".step", std::ios::binary) << writeStepFast(S); } catch (const std::exception&) {} };
  // the chains, each by its first edge, those that bend most first; of the later ones a few by chance
  struct One { int e; Seen s; std::vector<int> l; double r; }; std::vector<One> all; std::vector<char> had(E.size(), 0); int looked = 0; for (size_t e = 0; e < E.size() && looked < 400; ++e) { if (std::abs(E[e].kind) != 1 || had[e]) continue; ++looked; One o; o.e = (int)e; try { o.l = chainOf(A, (int)e, 1e-3 * L); o.s = bends(A, E, o.l); } catch (const std::exception&) { continue; } for (int x : o.l) had[(size_t)x] = 1; o.r = std::min(o.s.edge, o.s.face); if (o.r < 0.5 * L && o.r > 1e-5 * L) all.push_back(o); }
  std::sort(all.begin(), all.end(), [](const One& a, const One& b) { return a.r < b.r; }); Dice U(seed * 7919u + (unsigned)A.f.size()); while (all.size() > 4) all.erase(all.begin() + 2 + U.pick((int)all.size() - 2)); if (all.empty()) return 0; if (from <= base) put(A, name); const fj::Faces X(A); const double va = fastVolume(A); const double K[5] = {0.15, 0.4, 0.7, 0.9, 1.3};
  for (size_t i = 0; i < all.size(); ++i) for (int k = 0; k < 5; ++k) { const int id = base + (int)i * 5 + k; if (id < from || (only && std::atoi(only) != id)) continue; const One& o = all[i]; const double r = std::min(o.r * K[k], 0.15 * L); if (k && r == std::min(o.r * K[k - 1], 0.15 * L)) continue; double bad = 0; std::string w; const EdgeInfo& e = E[(size_t)o.e];
      std::printf("{%s, \"task\": %d, \"e\": %d, \"kind\": %d, \"chain\": %d, \"at\": [%.17g, %.17g, %.17g], \"r\": %.17g, \"L\": %.6g, \"va\": %.17g, \"edge\": %.6g, \"face\": %.6g, \"jump\": %.3g, ", head.c_str(), id, o.e, e.kind, (int)o.l.size(), e.m.x, e.m.y, e.m.z, r, L, va, o.s.edge, o.s.face, o.s.jump); std::fflush(stdout); since = wall(); try { w = fits(A, X, E, o.l, r, bad); } catch (const std::exception& x) { w = "untold"; } std::printf("\"fits\": \"%s\", \"bad\": %.3g, ", w.c_str(), bad); std::fflush(stdout);
      since = wall(); const double c0 = cpu(), w0 = wall(); std::string st = "solved", kind, why; Solid R; FilletReport q; try { R = fastFillet(A, {{o.e, r}}, {}, &q); } catch (const FastError& x) { st = "refused"; kind = x.kind; why = x.what(); } catch (const std::exception& x) { st = "refused"; kind = "error"; why = x.what(); } const double ms = (cpu() - c0) * 1e3; std::printf("\"ms\": %.1f, \"wall\": %.1f, ", ms, (wall() - w0) * 1e3); std::fflush(stdout);
      static const int places = std::getenv("CURVY_PLACES") ? std::max(1, std::atoi(std::getenv("CURVY_PLACES"))) : 16;
      if (st == "solved") { since = wall(); std::vector<std::pair<int, double>> p; for (int x : o.l) p.push_back({x, r}); const fj::Judged j = fj::judge(A, R, q.blend, p, places); const double d = va - fastVolume(R); std::string bad2; const bool sound = fastCheck(R, &bad2); const std::string in = q.creases ? fj::movedIn(A, R, q, r) : ""; if (!sound || (q.creases ? !in.empty() : j.lone * 50 > j.places || (j.lone && j.miss > 0.02)) || j.kept || d * e.kind < -1e-7 * std::fabs(va)) { st = "wrong"; why = bad2 + " " + in + " " + j.say(); } std::printf("\"took\": %.10g, \"faces\": %d, \"places\": %d, \"lone\": %d, \"miss\": %.3g, \"leap\": %.3g, ", d, (int)R.f.size(), j.places, j.lone, j.lone ? j.miss : 0.0, leap(A, R, q.blend, r)); if (!std::getenv("CURVY_INPUT")) put(R, name + "_" + std::to_string(id)); }
      since = -1; std::printf("\"status\": \"%s\", \"why\": \"%s\"}\n", st.c_str(), esc(kind + ": " + why).c_str()); std::fflush(stdout); }
  return 0; }
int main(int n, char** v) {
  if (n < 4) { std::fprintf(stderr, "fb_fillet_curvy shape <family> <seed> [from] | file <file.step> <seed> [from]\n"); return 2; } const char* z = std::getenv("CURVY_LIMIT"); const double limit = z ? std::atof(z) : 20; const int from = n > 4 ? std::atoi(v[4]) : 0; const unsigned seed = (unsigned)std::atoi(v[3]);
  std::thread([limit] { for (;;) { std::this_thread::sleep_for(std::chrono::milliseconds(50)); const double s = since; if (s >= 0 && wall() - s > limit) { std::printf("\"status\": \"timeout\", \"why\": \"timeout: \"}\n"); std::fflush(stdout); std::_Exit(3); } } }).detach();
  if (!std::strcmp(v[1], "shape")) { Solid S; const std::string h = std::string("\"src\": \"") + v[2] + "\", \"seed\": " + v[3]; try { S = made(v[2], seed); if (!fastCheck(S)) throw FastError("shape", "not sound"); } catch (const std::exception& e) { std::printf("{%s, \"unmade\": \"%s\"}\n", h.c_str(), esc(e.what()).c_str()); return 0; } return run(S, h, seed, 0, from, std::string(v[2]) + "_" + v[3]); }
  std::ifstream f(v[2], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); std::vector<StepSolid> S; try { if (ss.str().empty()) return 4; S = readStepFast(ss.str()); } catch (const std::exception&) { return 0; } std::string stem = v[2]; stem = stem.substr(stem.find_last_of("/\\") + 1); stem = stem.substr(0, stem.find_last_of('.'));
  for (size_t k = 0; k < S.size() && k < 8; ++k) { if (!S[k].ok || !fastCheck(S[k].s) || 20 * (int)k + 19 < from) continue; try { run(S[k].s, "\"src\": \"" + esc(stem) + "\", \"seed\": " + std::to_string(k), seed, 20 * (int)k, from, stem + "_" + std::to_string(k)); } catch (const std::exception&) {} }
  return 0; }
