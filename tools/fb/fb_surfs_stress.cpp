// fb_surfs_stress.cpp - the operations that make faces (loft, sweep, revolve, extrude, pipe, deform, unroll), run on extreme inputs: sections that
// gather almost to a point, rails that turn sharply, very thin, lengths in the ratio 1e4, many points. What it answers is held against referees that
// do not use the engine's own sums:
//   vol    the volume from the triangles (fb_mesh) against fastVolume, and a formula where there is one (Pappus, prisms, maps that keep the volume)
//   pierce two triangles of the mesh that do not share a corner run through one another (written here, not fb_patches' runsThroughItself)
//   bool   a box through its middle: V(A u B) + V(A n B) = V(A) + V(B), and A - B = A - (A n B)
//   step   written and read again: the same volume
// A refusal (FastError) is fine; an answer that one of the referees calls wrong is not. Prints one line a case and the sum at the end.
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o build/fb_surfs_stress tools/fb/fb_surfs_stress.cpp -pthread && build/fb_surfs_stress [only]
#include "fast/fb_entry.hpp"
#include "fast/fb_skin.hpp"
#include "fast/fb_revolve.hpp"
#include "fast/fb_extrude.hpp"
#include "fast/fb_multi.hpp"
#include "fast/fb_deform.hpp"
#include "fast/fb_unroll.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_wire.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_devloft.hpp"
#include "fast/fb_coons.hpp"
#include "fast/fb_split.hpp"
#include "fast/fb_offset.hpp"
#include "fast/fb_cap.hpp"
#include <random>
#include <chrono>
#include <cstdio>
#include <functional>
#include <unordered_map>
using namespace fb;

static int g_cases = 0, g_ok = 0, g_refused = 0, g_wrong = 0;
static const char* g_only = nullptr;

// ---- the triangles' own referee: does a segment pass through the inside of a triangle
static bool segTri(const P3& p, const P3& q, const P3& a, const P3& b, const P3& c, double eps) {  // eps: a length; p, q have to be on either side of the plane by more
  const P3 n0 = cross(b - a, c - a); const double nn = norm(n0); if (!(nn > 0)) return false; const P3 n = n0 * (1 / nn); const double dp = dot(p - a, n), dq = dot(q - a, n);
  if (!((dp > eps && dq < -eps) || (dp < -eps && dq > eps))) return false; const P3 x = p + (q - p) * (dp / (dp - dq));
  const double A = dot(cross(b - a, x - a), n), B = dot(cross(c - b, x - b), n), C = dot(cross(a - c, x - c), n), m = 1e-9 * nn; return A > m && B > m && C > m;
}
struct Tri { P3 p[3]; };
static size_t pierces(const SolidMesh& M, double size, std::string& where) {
  std::vector<Tri> T; for (const FaceMesh& f : M.f) for (size_t i = 0; i + 2 < f.tri.size(); i += 3) T.push_back({{f.p[(size_t)f.tri[i]], f.p[(size_t)f.tri[i + 1]], f.p[(size_t)f.tri[i + 2]]}});
  if (T.empty()) return 0; double L = 0; for (const Tri& t : T) L += dist(t.p[0], t.p[1]) + dist(t.p[1], t.p[2]) + dist(t.p[2], t.p[0]); L = std::max(3 * L / (3.0 * (double)T.size()), 1e-12 * size);
  const double same = 1e-7 * size; std::unordered_map<long long, std::vector<int>> cell; auto key = [](long long x, long long y, long long z) { return (x * 73856093LL) ^ (y * 19349663LL) ^ (z * 83492791LL); };
  for (size_t i = 0; i < T.size(); ++i) { P3 lo = T[i].p[0], hi = lo; for (int k = 1; k < 3; ++k) { lo = {std::min(lo.x, T[i].p[k].x), std::min(lo.y, T[i].p[k].y), std::min(lo.z, T[i].p[k].z)}; hi = {std::max(hi.x, T[i].p[k].x), std::max(hi.y, T[i].p[k].y), std::max(hi.z, T[i].p[k].z)}; }
    const long long x0 = (long long)std::floor(lo.x / L), x1 = (long long)std::floor(hi.x / L), y0 = (long long)std::floor(lo.y / L), y1 = (long long)std::floor(hi.y / L), z0 = (long long)std::floor(lo.z / L), z1 = (long long)std::floor(hi.z / L);
    if ((x1 - x0 + 1) * (y1 - y0 + 1) * (z1 - z0 + 1) > 4096) continue;
    for (long long x = x0; x <= x1; ++x) for (long long y = y0; y <= y1; ++y) for (long long z = z0; z <= z1; ++z) cell[key(x, y, z)].push_back((int)i); }
  size_t n = 0; std::vector<std::pair<int, int>> seen;
  for (auto& kv : cell) { const auto& v = kv.second; for (size_t a = 0; a < v.size(); ++a) for (size_t b = a + 1; b < v.size(); ++b) { const Tri &A = T[(size_t)v[a]], &B = T[(size_t)v[b]];
        bool share = false; for (int i = 0; i < 3 && !share; ++i) for (int j = 0; j < 3; ++j) if (dist(A.p[i], B.p[j]) < same) { share = true; break; } if (share) continue;
        bool hit = false; for (int i = 0; i < 3 && !hit; ++i) hit = segTri(A.p[i], A.p[(i + 1) % 3], B.p[0], B.p[1], B.p[2], 1e-9 * size) || segTri(B.p[i], B.p[(i + 1) % 3], A.p[0], A.p[1], A.p[2], 1e-9 * size);
        if (hit) { if (!n) { char s[160]; std::snprintf(s, sizeof s, "near (%.6g %.6g %.6g)", A.p[0].x, A.p[0].y, A.p[0].z); where = s; } ++n; } } }
  return n;
}

struct Judge { bool wrong = false; std::string text; void bad(const std::string& w) { wrong = true; text += " WRONG:" + w; } void note(const std::string& w) { text += " " + w; } };

static std::string num(double x) { char s[40]; std::snprintf(s, sizeof s, "%.4g", x); return s; }

static void judge(Judge& J, const Solid& S, bool sheet, double want, double wantTol) {
  std::string why; CheckOptions co; co.sheet = sheet; if (!fastCheck(S, &why, co)) J.bad("check(" + why + ")");
  const Box B = fvol::edgeBox(S); const double size = B.size(); MeshOptions mo; mo.sag = (std::getenv("SAG") ? std::atof(std::getenv("SAG")) : 1e-4) * size; mo.turn = 0.1; mo.most = 1500; const SolidMesh M = meshSolid(S, mo); const MeshReport mr = checkMesh(M);
  if (mr.failed) J.bad("mesh(" + mr.why + ")");
  std::string at; const size_t np = pierces(M, size, at); if (np) J.bad("pierce " + std::to_string(np) + " " + at);
  if (sheet) { J.note("sheet f=" + std::to_string(S.f.size()) + " tri=" + std::to_string(mr.triangles)); const double A = fastArea(S); double tA = 0; for (const FaceMesh& f : M.f) for (size_t k = 0; k + 2 < f.tri.size(); k += 3) tA += 0.5 * norm(cross(f.p[(size_t)f.tri[k + 1]] - f.p[(size_t)f.tri[k]], f.p[(size_t)f.tri[k + 2]] - f.p[(size_t)f.tri[k]]));
    J.note("A=" + num(A)); if (!(A > 0)) J.bad("area " + num(A)); else if (double rim = 0; [&] { for (const Edge& e : S.e) { P3 l = e.c.eval(e.t0); for (int k = 1; k <= 64; ++k) { const P3 q = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 64); rim += dist(l, q); l = q; } } return std::fabs(tA - A) > 2e-3 * A + 4 * mo.sag * rim; }()) J.bad("mesh area " + num(tA) + " vs " + num(A)); if (want > 0 && std::fabs(A - want) > wantTol * want) J.bad("formula area " + num(want) + " rel " + num((A - want) / want)); return; }
  const double V = fastVolume(S), A = fastArea(S); J.note("V=" + num(V) + " f=" + std::to_string(S.f.size()));
  if (!(V > 0)) J.bad("volume " + num(V));
  if (!mr.failed && !mr.open) { const double sag = 1e-4 * size, tol = 2 * sag * A + 1e-9 * size * size * size; if (std::fabs(mr.volume - V) > tol) J.bad("mesh volume " + num(mr.volume) + " vs " + num(V)); } else if (mr.open) J.bad("mesh open " + std::to_string(mr.open));
  if (want > 0 && std::fabs(V - want) > wantTol * want) J.bad("formula " + num(want) + " rel " + num((V - want) / want));
  // the box through its middle
  const P3 c = (B.lo + B.hi) * 0.5, d = B.hi - B.lo; const Solid X = makeBox(c + P3{-0.13 * d.x, 0.011 * d.y, -0.07 * d.z}, B.hi + d * 0.1); const double VX = fastVolume(X);
  try { Options q; const double u = fastVolume(fastBoolean(S, X, Op::Union, q)); const Solid I = fastBoolean(S, X, Op::Intersection, q); const double i = I.f.empty() ? 0 : fastVolume(I);
    const Solid D = fastBoolean(S, X, Op::Difference, q); const double dv = D.f.empty() ? 0 : fastVolume(D); const double big = std::max(V, VX);
    if (std::fabs(u + i - V - VX) > 1e-6 * big + 1e-12 * size * size * size) J.bad("bool u+i " + num((u + i - V - VX) / big));
    if (std::fabs(dv - (V - i)) > 1e-6 * big + 1e-12 * size * size * size) J.bad("bool d " + num((dv - V + i) / big)); else J.note("bool ok");
  } catch (const FastError& e) { J.note("bool-refused(" + e.kind + (std::getenv("BOOLWHY") ? std::string(": ") + e.what() : std::string()) + ")"); }
  if (std::getenv("CHAIN")) {  // used on: cut by a slanted plane (the parts add up to it), and hollowed (sound, less than it, the mesh agrees)
    try { Frame pf = frameZ(c + P3{0.03 * d.x, -0.02 * d.y, 0.01 * d.z}, unit(P3{0.2, 0.3, 1})); pf.o = pf.o - pf.x * (1.5 * size) - pf.y * (1.5 * size); /* (planeSheet starts at its corner) */ const std::vector<SplitPart> P = fastSplit(S, planeSheet(pf, 3 * size, 3 * size)); double sum = 0; std::string w2; for (const SplitPart& q : P) { sum += fastVolume(q.s); if (!fastCheck(q.s, &w2)) J.bad("split part (" + w2 + ")"); }
      if (std::fabs(sum - V) > 1e-6 * V) J.bad("split " + std::to_string(P.size()) + " parts sum " + num((sum - V) / V)); else J.note("split " + std::to_string(P.size()));
    } catch (const FastError& e) { J.note("split-refused(" + e.kind + (std::getenv("BOOLWHY") ? std::string(": ") + e.what() : std::string()) + ")"); }
    try { const double th = 0.02 * std::cbrt(std::max(V, 1e-300)); const Solid H = shellSolid(S, th); std::string w2; const double vh = fastVolume(H); if (!fastCheck(H, &w2)) J.bad("shell (" + w2 + ")"); else if (!(vh > 0 && vh < V)) J.bad("shell volume " + num(vh) + " of " + num(V));
      else { MeshOptions m2 = mo; m2.sag = 1e-4 * size; const SolidMesh M2 = meshSolid(H, m2); const MeshReport r2 = checkMesh(M2); if (!r2.failed && !r2.open && std::fabs(r2.volume - vh) > 2 * m2.sag * fastArea(H) + 1e-9 * size * size * size) J.bad("shell mesh volume " + num(r2.volume) + " vs " + num(vh)); else J.note("shell ok"); }
    } catch (const FastError& e) { J.note("shell-refused(" + e.kind + ")"); } }
  try { const std::string t = writeStepFast(S); const auto r = readStepFast(t); if (r.size() != 1 || !r[0].ok) { J.bad("step read"); if (std::getenv("STEPDUMP")) { std::printf("  read %zu solids, why: %s\n", r.size(), r.empty() ? "-" : r[0].why.c_str()); if (FILE* fo = std::fopen(std::getenv("STEPDUMP"), "w")) { std::fputs(t.c_str(), fo); std::fclose(fo); } } } else { const double v2 = fastVolume(r[0].s); if (std::fabs(v2 - V) > 1e-7 * std::max(V, 1e-300) + 1e-12 * size * size * size) J.bad("step volume " + num((v2 - V) / V)); } } catch (const FastError& e) { J.note("step-refused(" + e.kind + ")"); }
}

// a case: make() gives the solid, or throws
static void run(const std::string& name, std::function<Solid()> make, bool sheet = false, double want = -1, double wantTol = 1e-4) {
  if (g_only && name.find(g_only) == std::string::npos) return; ++g_cases; Judge J; const auto t0 = std::chrono::steady_clock::now(); double ms = 0;
  try { const Solid S = make(); ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (std::getenv("EDGECHK")) { double worst = 0; int we = -1, wf = -1; for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& rg : S.f[f].rings) for (const Half& h : rg.h) { const Edge& e = S.e[(size_t)h.e]; for (int k = 0; k <= 64; ++k) { const P3 p = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 64); const Surf& sf = S.f[f].s; UV q = sf.nearest(p); double d = dist(sf.eval(q.u, q.v), p); if (d > 1e-6 && sf.kind == Surf::BSpline) { for (int a = 0; a <= 200; ++a) for (int b = 0; b <= 200; ++b) { const double u = sf.ku.lo() + (sf.ku.hi() - sf.ku.lo()) * a / 200, v = sf.kv.lo() + (sf.kv.hi() - sf.kv.lo()) * b / 200; const double z = dist(sf.eval(u, v), p); if (z < d) { d = z; q = {u, v}; } } UV g = q; sf.newtonB(p, g); d = std::min(d, dist(sf.eval(g.u, g.v), p)); } if (d > worst) { worst = d; we = h.e; wf = (int)f; } } }
      std::printf("  edges from their faces: worst %.3g (edge %d, face %d kind %d, edge kind %d)\n", worst, we, wf, wf >= 0 ? (int)S.f[(size_t)wf].s.kind : -1, we >= 0 ? (int)S.e[(size_t)we].c.kind : -1); }  // a referee of its own: every edge on every face it bounds
    if (std::getenv("STEPHASH")) { const std::string t = writeStepFast(S); unsigned long long h = 1469598103934665603ULL; for (unsigned char ch : t) { h ^= ch; h *= 1099511628211ULL; } ++g_ok; std::printf("%-44s hash %016llx %8.1f ms\n", name.c_str(), h, ms); std::fflush(stdout); return; }  // to see that two versions answer to the last bit
    judge(J, S, sheet, want, wantTol);
    if (J.wrong) ++g_wrong; else ++g_ok; std::printf("%-44s %s %8.1f ms%s\n", name.c_str(), J.wrong ? "WRONG  " : "ok     ", ms, J.text.c_str());
  } catch (const FastError& e) { ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); ++g_refused; std::printf("%-44s refused %8.1f ms %s: %s\n", name.c_str(), ms, e.kind.c_str(), e.what()); }
  catch (const std::exception& e) { ++g_wrong; std::printf("%-44s CRASH   %s\n", name.c_str(), e.what()); }
  std::fflush(stdout);
}

static P3 at0(const Path& r) { return r.front().rev ? r.front().c.eval(r.front().t1) : r.front().c.eval(r.front().t0); }
static P3 dir0(const Path& r) { P3 d; if (r.front().rev) { r.front().c.eval(r.front().t1, &d); return d * -1.0; } r.front().c.eval(r.front().t0, &d); return d; }
static Frame up(double z) { return frameZ({0, 0, z}, {0, 0, 1}); }
static Path rectPath(const Frame& f, double a, double b) { return linePath({f.at(-a / 2, -b / 2, 0), f.at(a / 2, -b / 2, 0), f.at(a / 2, b / 2, 0), f.at(-a / 2, b / 2, 0)}, true); }
static Path manyCircle(const Frame& f, double r, int n, double wob = 0) { std::vector<P3> p; for (int i = 0; i < n; ++i) { const double a = TWO_PI * i / n, rr = r * (1 + wob * std::sin(5 * a)); p.push_back(f.at(rr * std::cos(a), rr * std::sin(a), 0)); } return interpPath(p, true); }


// ---- random shapes whose volume a formula knows, if the answer does not run through itself (each answer says it does not)
static unsigned long long g_state = 88172645463325252ULL;
static double R01() { g_state ^= g_state << 13; g_state ^= g_state >> 7; g_state ^= g_state << 17; return (double)(g_state >> 11) * (1.0 / 9007199254740992.0); }  // the same on every machine
static double RU(double a, double b) { return a + (b - a) * R01(); }
static double pathLength(const Path& p) { double L = 0; for (const Strand& s : p) { P3 last = s.c.eval(s.t0); for (int i = 1; i <= 4000; ++i) { const P3 q = s.c.eval(s.t0 + (s.t1 - s.t0) * i / 4000); L += dist(last, q); last = q; } } return L; }
static bool name_has(int i) { return std::getenv("RAILZ") && std::atoi(std::getenv("RAILZ")) == i; }
static void fuzz(int n) {
  for (int i = 0; i < n; ++i) {  // a tube along a random spline: Pappus, pi r^2 L
    std::vector<P3> p; P3 at{0, 0, 0}; const int m = 3 + (int)(R01() * 5); const double scale = std::pow(10.0, RU(-3, 3)); for (int k = 0; k < m; ++k) { p.push_back(at * scale); const double x = RU(0.5, 2), y = RU(-1, 1), z = RU(-1, 1); at = at + P3{x, y, z}; }
    const Path rail = interpPath(p); const double r = scale * std::pow(10.0, RU(-4, -0.5)); const double L = pathLength(rail);
    run("fuzz tube " + std::to_string(i) + " r/scale " + num(r / scale), [&] { return fastSweep1(rail, circlePath(frameZ(p[0], dir0(rail)), r)); }, false, PI * r * r * L, 2e-4); }
  for (int i = 0; i < n; ++i) {  // a random star round a point off the axis, turned once round: Pappus, 2 pi x A
    const int m = 3 + (int)(R01() * 30); const double cx = RU(0.2, 5), rr = RU(0.01, 0.19) * cx * 5 > cx ? cx * 0.9 : RU(0.01, 0.19) * cx * 5; std::vector<P3> q; for (int k = 0; k < m; ++k) { const double a = TWO_PI * k / m + RU(0, 0.5 / m), d = rr * RU(0.2, 1); q.push_back({cx + d * std::cos(a), 0, d * std::sin(a)}); }
    double A = 0, Mx = 0; for (int k = 0; k < m; ++k) { const P3 &a = q[(size_t)k], &b = q[(size_t)((k + 1) % m)]; const double c = a.x * b.z - b.x * a.z; A += c; Mx += (a.x + b.x) * c; } A *= 0.5; Mx /= 6;  // Mx = integral of x over the polygon
    const bool spline = R01() < 0.5; Path prof = spline ? Path{} : linePath(q, true);
    if (spline && std::getenv("CROSSCHK")) {  // does the closed spline cross itself? polyline of 20000 pieces, every pair of pieces that do not touch
      const Path c = interpPath(q, true); std::vector<P3> s; for (const Strand& st : c) for (int k = 0; k < 20000 / (int)c.size(); ++k) s.push_back(st.c.eval(st.t0 + (st.t1 - st.t0) * k / (20000 / (int)c.size())));
      const size_t N = s.size(); int hits = 0; P3 at{}; auto cr = [](const P3& o, const P3& a, const P3& b) { return (a.x - o.x) * (b.z - o.z) - (a.z - o.z) * (b.x - o.x); };
      for (size_t a = 0; a < N; ++a) for (size_t b = a + 2; b < N; ++b) { if (a == 0 && b == N - 1) continue; const P3 &p1 = s[a], &p2 = s[(a + 1) % N], &p3 = s[b], &p4 = s[(b + 1) % N];
        if (std::max(p1.x, p2.x) < std::min(p3.x, p4.x) || std::max(p3.x, p4.x) < std::min(p1.x, p2.x) || std::max(p1.z, p2.z) < std::min(p3.z, p4.z) || std::max(p3.z, p4.z) < std::min(p1.z, p2.z)) continue;
        if (cr(p1, p2, p3) * cr(p1, p2, p4) < 0 && cr(p3, p4, p1) * cr(p3, p4, p2) < 0) { ++hits; at = p1; } }
      std::printf("spline %d: %d crossings of the polyline, last near (%.4g %.4g)\n", i, hits, at.x, at.z); }
    if (spline) { run("fuzz revolve spline " + std::to_string(i), [&] { return fastRevolve(interpPath(q, true), {0, 0, 0}, {0, 0, 1}); }); continue; }
    run("fuzz revolve polygon " + std::to_string(i) + " n " + std::to_string(m), [&] { return fastRevolve(prof, {0, 0, 0}, {0, 0, 1}); }, false, TWO_PI * std::fabs(Mx), 1e-7); }
  for (int i = 0; i < n; ++i) {  // a random closed spline pushed along a random way: A times the height
    const int m = 4 + (int)(R01() * 40); std::vector<P3> q; for (int k = 0; k < m; ++k) { const double a = TWO_PI * k / m, d = RU(0.5, 1); q.push_back({d * std::cos(a), d * std::sin(a), 0}); } const Path c = linePath(q, true);
    double A = 0; for (int k = 0; k < m; ++k) { const P3 &a = q[(size_t)k], &b = q[(size_t)((k + 1) % m)]; A += 0.5 * (a.x * b.y - b.x * a.y); }
    const double h = std::pow(10.0, RU(-4, 2)); std::vector<P3> w{{0, 0, 0}}; for (int k = 1; k <= 3; ++k) w.push_back({RU(-1, 1) * h, RU(-1, 1) * h, h * k / 3});
    if (std::getenv("RAILZ") && name_has(i)) { const Path r = interpPath(w); double zmin = 1e300; for (const Strand& st : r) for (int k = 0; k <= 2000; ++k) { P3 dd; st.c.eval(st.t0 + (st.t1 - st.t0) * k / 2000, &dd); zmin = std::min(zmin, dd.z / norm(dd)); } std::printf("rail %d: least dz/ds %.4g\n", i, zmin); }
    run("fuzz extrude " + std::to_string(i) + " h " + num(h), [&] { return extrudeCurves({c}, interpPath(w)).at(0); }, false, A * h, 1e-7);
    if (std::getenv("RAILZ") && name_has(i)) {  // every point of a wall, less the rail at its height, has to be on the outline
      const Path r = interpPath(w); auto railAt = [&](double z) { for (const Strand& st : r) { double a = st.t0, b = st.t1; if (z < st.c.eval(a).z - 1e-12 || z > st.c.eval(b).z + 1e-12) continue; for (int k = 0; k < 200; ++k) { const double m = 0.5 * (a + b); (st.c.eval(m).z < z ? a : b) = m; } return st.c.eval(0.5 * (a + b)); } return P3{NAN, NAN, NAN}; };
      auto toOutline = [&](double x, double y) { double best = 1e300; for (int k = 0; k < m; ++k) { const P3 &a = q[(size_t)k], &b = q[(size_t)((k + 1) % m)]; const double ex = b.x - a.x, ey = b.y - a.y, t = std::clamp(((x - a.x) * ex + (y - a.y) * ey) / (ex * ex + ey * ey), 0.0, 1.0); best = std::min(best, std::hypot(x - a.x - t * ex, y - a.y - t * ey)); } return best; };
      const Solid S = extrudeCurves({c}, interpPath(w)).at(0); int fi = 0;
      for (const Face& F : S.f) { double worst = 0; const Surf& u = F.s; if (u.kind == Surf::BSpline) for (int a = 0; a <= 60; ++a) for (int b = 0; b <= 60; ++b) { const P3 pt = u.eval(u.ku.lo() + (u.ku.hi() - u.ku.lo()) * a / 60, u.kv.lo() + (u.kv.hi() - u.kv.lo()) * b / 60); const P3 o = railAt(pt.z); worst = std::max(worst, toOutline(pt.x - o.x, pt.y - o.y)); }
        std::printf("face %d kind %d worst %.3g\n", fi++, (int)u.kind, worst); } }
    const double dx = RU(-1, 1) * h, dy = RU(-1, 1) * h; const P3 d{dx, dy, h};
    run("fuzz loft translated " + std::to_string(i) + " h " + num(h), [&] { return fastLoft({c, movedWire(c, frameZ(d, {0, 0, 1})), movedWire(c, frameZ(d * 2, {0, 0, 1}))}); }, false, A * 2 * h, 1e-7); }
}

int main(int argc, char** argv) {
  if (argc > 1) g_only = argv[1]; if (argc > 2) { fuzz(std::atoi(argv[2])); std::printf("\n%d cases: %d ok, %d refused, %d WRONG\n", g_cases, g_ok, g_refused, g_wrong); return g_wrong ? 1 : 0; }
  // ---------------- loft
  run("loft pinch to 1e-4", [] { return fastLoft({circlePath(up(0), 2), circlePath(up(2), 2e-4), circlePath(up(4), 2)}); });
  run("loft pinch to 1e-7", [] { return fastLoft({circlePath(up(0), 2), circlePath(up(2), 2e-7), circlePath(up(4), 2)}); });
  run("loft near sections 1e-5", [] { return fastLoft({rectPath(up(0), 2, 1), rectPath(up(1e-5), 2, 1), rectPath(up(3), 2, 1)}); }, false, 6, 1e-6);
  run("loft near sections 1e-5 straight", [] { LoftOptions o; o.style = LoftOptions::Straight; return fastLoft({rectPath(up(0), 2, 1), rectPath(up(1e-5), 1.5, 1), rectPath(up(3), 2, 1)}, o); });
  run("loft ratio 1e4 rect", [] { return fastLoft({rectPath(up(0), 1e4, 1), rectPath(up(5), 1e4, 1)}); }, false, 5e4, 1e-6);
  run("loft ratio 1e4 thin height", [] { return fastLoft({circlePath(up(0), 1e4), circlePath(up(1), 1e4)}); }, false, PI * 1e8, 1e-6);
  run("loft ratio 1e4 thin turned", [] { return fastLoft({rectPath(up(0), 1e4, 1), rectPath(frameZ({0, 0, 3}, {0, 0, 1}, {std::cos(0.3), std::sin(0.3), 0}), 1e4, 1), rectPath(up(6), 1e4, 1)}); });
  run("loft 400 points", [] { return fastLoft({manyCircle(up(0), 2, 400, 0.1), manyCircle(up(2), 1.5, 400, 0.2), manyCircle(up(4), 2, 400, 0.05)}); });
  run("loft 2000 points", [] { return fastLoft({manyCircle(up(0), 2, 2000, 0.1), manyCircle(up(2), 1.5, 2000, 0.2)}); });
  run("loft polygon 500", [] { return fastLoft({polygonPath(up(0), 500, 2), polygonPath(up(3), 500, 1)}); });
  run("loft twisted 170", [] { std::vector<Path> p; for (int k = 0; k < 4; ++k) { const double a = k * 170 * PI / 180; p.push_back(rectPath(frameZ({0, 0, 1.0 * k}, {0, 0, 1}, {std::cos(a), std::sin(a), 0}), 2, 1)); } LoftOptions o; o.asGiven = true; return fastLoft(p, o); });
  run("loft twisted 179 tight", [] { std::vector<Path> p; for (int k = 0; k < 3; ++k) { const double a = k * 179 * PI / 180; p.push_back(rectPath(frameZ({0, 0, 0.05 * k}, {0, 0, 1}, {std::cos(a), std::sin(a), 0}), 2, 1)); } LoftOptions o; o.asGiven = true; return fastLoft(p, o); });
  run("loft scale 1e-4", [] { return fastLoft({circlePath(up(0), 2e-4), circlePath(frameZ({1e-4, 0, 2e-4}, {0.3, 0, 1}), 1e-4), circlePath(up(4e-4), 2e-4)}); });
  run("loft scale 1e4", [] { return fastLoft({circlePath(up(0), 2e4), circlePath(frameZ({1e4, 0, 2e4}, {0.3, 0, 1}), 1e4), circlePath(up(4e4), 2e4)}); });
  run("loft zigzag sections", [] { std::vector<Path> p; for (int k = 0; k < 8; ++k) p.push_back(circlePath(frameZ({(k % 2) * 3.0, 0, 0.5 * k}, {0, 0, 1}), 1)); return fastLoft(p); });
  run("loft zigzag sections uniform", [] { std::vector<Path> p; for (int k = 0; k < 8; ++k) p.push_back(circlePath(frameZ({(k % 2) * 3.0, 0, 0.5 * k}, {0, 0, 1}), 1)); LoftOptions o; o.style = LoftOptions::Uniform; return fastLoft(p, o); });
  run("loft overshoot spacing", [] { return fastLoft({circlePath(up(0), 1), circlePath(up(0.01), 3), circlePath(up(0.02), 1), circlePath(up(5), 1)}); });
  run("loft closed tight ring", [] { std::vector<Path> p; for (int i = 0; i < 12; ++i) { const double a = TWO_PI * i / 12; const P3 e{std::cos(a), std::sin(a), 0}; p.push_back(circlePath(frameZ(e * 1.0, {-e.y, e.x, 0}, e), 0.97)); } LoftOptions o; o.closed = true; return fastLoft(p, o); });
  run("loft closed ring too fat", [] { std::vector<Path> p; for (int i = 0; i < 12; ++i) { const double a = TWO_PI * i / 12; const P3 e{std::cos(a), std::sin(a), 0}; p.push_back(circlePath(frameZ(e * 1.0, {-e.y, e.x, 0}, e), 1.2)); } LoftOptions o; o.closed = true; return fastLoft(p, o); });
  run("loft to tip near", [] { const P3 tip{0, 0, 1e-5}; LoftOptions o; o.to = &tip; return fastLoft({circlePath(up(0), 2)}, o); }, false, PI * 4 * 1e-5 / 3, 1e-4);
  run("loft square to circle", [] { return fastLoft({rectPath(up(0), 2, 2), circlePath(up(1e-3), 1)}); });
  run("loft sections tilted crossing", [] { return fastLoft({circlePath(frameZ({0, 0, 0}, {1, 0, 1}), 2), circlePath(frameZ({0, 0, 0.5}, {-1, 0, 1}), 2)}); });
  run("loft open sheets near", [] { return fastLoft({linePath({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}), linePath({{0, 0, 1e-6}, {1, 0, 1e-6}, {1, 1, 1e-6}}), linePath({{0, 0, 1}, {1, 0, 1}, {1, 1, 1}})}); }, true);
  // ---------------- sweep1
  auto tube = [](double R, double r, double th) { return [=] { const Path rail = arcPath(up(0), R, 0, th); const P3 s = at0(rail); return fastSweep1(rail, circlePath(frameZ(s, {0, 1, 0}, {1, 0, 0}), r)); }; };
  run("sweep arc r/R 0.9", tube(1, 0.9, 3), false, PI * 0.81 * 3, 1e-4);
  run("sweep arc r/R 0.999", tube(1, 0.999, 3), false, PI * 0.998001 * 3, 1e-4);
  run("sweep arc r/R 1.1 (crosses)", tube(1, 1.1, 3));
  run("sweep arc r/R 1e-4", tube(1, 1e-4, 3), false, PI * 1e-8 * 3, 1e-4);
  run("sweep arc nearly round", tube(1, 0.2, TWO_PI - 1e-6), false, PI * 0.04 * (TWO_PI - 1e-6), 1e-4);
  run("sweep arc round past", tube(1, 0.2, TWO_PI + 0.3));
  auto helixTube = [](double r, double turns, double pitch) { return [=] { const Path rail = helixPath(up(0), 1, 1, pitch * turns, turns); const P3 s = at0(rail); const P3 d = dir0(rail); return fastSweep1(rail, circlePath(frameZ(s, d), r)); }; };
  { const double L = 10 * std::hypot(TWO_PI, 0.5); run("sweep helix tube", helixTube(0.2, 10, 0.5), false, PI * 0.04 * L, 3e-4); }
  run("sweep helix touching coils", helixTube(0.26, 4, 0.5));
  run("sweep helix 1e-3 tube 50 turns", helixTube(1e-3, 50, 0.1), false, PI * 1e-6 * 50 * std::hypot(TWO_PI, 0.1), 3e-4);
  auto cornerRail = [](double deg, double r) { return [=] { const double a = deg * PI / 180; const Path rail = linePath({{0, 0, 0}, {5, 0, 0}, {5 + 5 * std::cos(a), 5 * std::sin(a), 0}}); return fastSweep1(rail, circlePath(frameZ({0, 0, 0}, {1, 0, 0}), r)); }; };
  run("sweep corner 90", cornerRail(90, 0.5));
  run("sweep corner 170", cornerRail(170, 0.5));
  run("sweep corner 179.9", cornerRail(179.9, 0.5));
  run("sweep corner 1e-4", cornerRail(1e-4, 0.5));
  run("sweep square corner 150", [] { const double a = 150 * PI / 180; return fastSweep1(linePath({{0, 0, 0}, {5, 0, 0}, {5 + 5 * std::cos(a), 5 * std::sin(a), 0}}), rectPath(frameZ({0, 0, 0}, {1, 0, 0}), 1, 0.5)); });
  run("sweep tight spline", [] { const Path rail = interpPath({{0, 0, 0}, {1, 0, 0}, {1.1, 0.1, 0}, {1, 0.2, 0}, {0, 0.2, 0}}); const P3 d = dir0(rail); return fastSweep1(rail, circlePath(frameZ({0, 0, 0}, d), 0.05)); });
  run("sweep tight spline crossing", [] { const Path rail = interpPath({{0, 0, 0}, {1, 0, 0}, {1.1, 0.1, 0}, {1, 0.2, 0}, {0, 0.2, 0}}); const P3 d = dir0(rail); return fastSweep1(rail, circlePath(frameZ({0, 0, 0}, d), 0.15)); });
  run("sweep rail 300 points", [] { std::vector<P3> p; for (int i = 0; i < 300; ++i) { const double t = i / 299.0; p.push_back({10 * t, std::sin(20 * t), 0.5 * std::cos(13 * t)}); } const Path rail = interpPath(p); const P3 d = dir0(rail); return fastSweep1(rail, circlePath(frameZ(p[0], d), 0.05)); });
  run("sweep long 1e4 tiny section", [] { const Path rail = interpPath({{0, 0, 0}, {3e3, 1e3, 0}, {6e3, -1e3, 500}, {1e4, 0, 0}}); const P3 d = dir0(rail); return fastSweep1(rail, circlePath(frameZ({0, 0, 0}, d), 1)); });
  run("sweep twist 20 turns", [] { SweepOptions o; o.twist = 20 * TWO_PI; return fastSweep1(linePath({{0, 0, 0}, {0, 0, 5}}), rectPath(up(0), 2, 0.3), o); }, false, 3, 1e-4);
  run("sweep closed rail ring", [] { const Path rail = circlePath(up(0), 1); return fastSweep1(rail, rectPath(frameZ({1, 0, 0}, {0, 1, 0}, {1, 0, 0}), 0.3, 0.2)); }, false, 0.06 * TWO_PI, 1e-6);
  run("sweep thin section 1e-5", [] { return fastSweep1(interpPath({{0, 0, 0}, {2, 1, 0}, {4, 0, 1}}), rectPath(frameZ({0, 0, 0}, {1, 0.5, 0}), 1, 1e-5)); });
  run("sweep open section sheet", [] { return fastSweep1(interpPath({{0, 0, 0}, {2, 1, 0}, {4, 0, 1}}), arcPath(frameZ({0, 0, 0}, {1, 0.5, 0}), 1, 0, 3)); }, true);
  // ---------------- sweep2
  run("sweep2 rails meet nearly", [] { return fastSweep2(linePath({{0, -1, 0}, {5, -1e-5, 0}}), linePath({{0, 1, 0}, {5, 1e-5, 0}}), arcPath(frameZ({0, 0, 0}, {1, 0, 0}, {0, 1, 0}), 1, 0, PI)); }, true);
  run("sweep2 closed section narrowing", [] { return fastSweep2(linePath({{0, -1, 0}, {5, -1e-3, 0}}), linePath({{0, 1, 0}, {5, 1e-3, 0}}), circlePath(frameZ({0, 0, 0}, {1, 0, 0}, {0, 1, 0}), 1)); });
  run("sweep2 wild rails", [] { return fastSweep2(interpPath({{0, -1, 0}, {2, -3, 1}, {4, -0.2, 0}, {6, -1, 2}}), interpPath({{0, 1, 0}, {2, 0.2, 0}, {4, 3, -1}, {6, 1, 0}}), circlePath(frameZ({0, 0, 0}, {1, 0, 0}, {0, 1, 0}), 1)); });
  // ---------------- revolve
  run("revolve near axis 1e-6", [] { return fastRevolve(rectPath(frameZ({1e-6 + 0.5, 0, 0}, {0, 1, 0}), 1, 2), {0, 0, 0}, {0, 0, 1}); }, false, TWO_PI * (0.5 + 1e-6) * 2, 1e-6);
  run("revolve near axis 1e-9", [] { return fastRevolve(rectPath(frameZ({1e-9 + 0.5, 0, 0}, {0, 1, 0}), 1, 2), {0, 0, 0}, {0, 0, 1}); }, false, TWO_PI * 0.5 * 2, 1e-6);
  run("revolve thin 1e-5", [] { return fastRevolve(rectPath(frameZ({3, 0, 0}, {0, 1, 0}), 1e-5, 2), {0, 0, 0}, {0, 0, 1}); }, false, TWO_PI * 3 * 2e-5, 1e-6);
  run("revolve angle 1e-4", [] { return fastRevolve(rectPath(frameZ({3, 0, 0}, {0, 1, 0}), 1, 2), {0, 0, 0}, {0, 0, 1}, 1e-4); }, false, 1e-4 * 3 * 2, 1e-6);
  run("revolve angle 2pi-1e-6", [] { return fastRevolve(rectPath(frameZ({3, 0, 0}, {0, 1, 0}), 1, 2), {0, 0, 0}, {0, 0, 1}, TWO_PI - 1e-6); }, false, (TWO_PI - 1e-6) * 3 * 2, 1e-6);
  run("revolve 400 points", [] { return fastRevolve(manyCircle(frameZ({3, 0, 0}, {0, 1, 0}), 1, 400, 0.2), {0, 0, 0}, {0, 0, 1}); });
  run("revolve circle radius 1e4", [] { return fastRevolve(circlePath(frameZ({1e4, 0, 0}, {0, 1, 0}), 1), {0, 0, 0}, {0, 0, 1}); }, false, TWO_PI * 1e4 * PI, 1e-6);
  run("revolve circle touching axis", [] { return fastRevolve(circlePath(frameZ({1, 0, 0}, {0, 1, 0}), 1 - 1e-8), {0, 0, 0}, {0, 0, 1}); }, false, TWO_PI * PI * (1 - 1e-8) * (1 - 1e-8), 1e-6);
  run("revolve half disc on axis", [] { Path p = arcPath(frameZ({0, 0, 0}, {0, -1, 0}, {0, 0, -1}), 1, 0, PI); const Path l = linePath({{0, 0, 1}, {0, 0, -1}}); p.insert(p.end(), l.begin(), l.end()); return fastRevolve(p, {0, 0, 0}, {0, 0, 1}); }, false, 4 * PI / 3, 1e-6);
  run("revolve tilted axis", [] { return fastRevolve(rectPath(frameZ({3, 0, 0}, {0, 1, 0}), 1, 2), {0, 0, 0}, {1e-3, 0, 1}); });
  // ---------------- extrude
  run("extrude polygon 1000 thin", [] { return extrudeCurves({polygonPath(up(0), 1000, 1)}, linePath({{0, 0, 0}, {0, 0, 1e-5}})).at(0); }, false, 1000 * 0.5 * std::sin(TWO_PI / 1000) * 1e-5, 1e-6);
  run("extrude ratio 1e4", [] { return extrudeCurves({rectPath(up(0), 1e4, 1)}, linePath({{0, 0, 0}, {0, 0, 1}})).at(0); }, false, 1e4, 1e-6);
  run("extrude spline 2000", [] { return extrudeCurves({manyCircle(up(0), 1, 2000, 0.3)}, linePath({{0, 0, 0}, {0, 0, 1}})).at(0); });
  run("extrude along curve", [] { return extrudeCurves({circlePath(up(0), 1)}, interpPath({{0, 0, 0}, {3, 0, 1}, {0, 3, 2}, {1, 1, 3}})).at(0); }, false, PI * 3, 1e-6);
  run("extrude along curve back", [] { return extrudeCurves({circlePath(up(0), 1)}, interpPath({{0, 0, 0}, {3, 0, 2}, {0, 3, 1}})).at(0); });
  run("extrude oblique 1e-3", [] { return extrudeCurves({circlePath(up(0), 1)}, linePath({{0, 0, 0}, {10, 0, 1e-3}})).at(0); }, false, PI * 1e-3, 1e-6);
  run("extrude to point near", [] { return extrudeCurvesTo({circlePath(up(0), 1)}, {0, 0, 1e-6}).at(0); }, false, PI * 1e-6 / 3, 1e-6);
  run("extrude nested holes", [] { return extrudeCurves({circlePath(up(0), 3), circlePath(frameZ({1, 0, 0}, {0, 0, 1}), 1), circlePath(frameZ({-1.5, 0, 0}, {0, 0, 1}), 0.4999)}, linePath({{0, 0, 0}, {0, 0, 1}})).at(0); }, false, PI * (9 - 1 - 0.4999 * 0.4999), 1e-6);
  // ---------------- pipe
  run("pipe radii 1e-3 to 1", [] { return pipeAlong(interpPath({{0, 0, 0}, {3, 1, 0}, {6, 0, 2}}), {{0, 1e-3}, {1, 1}}); });
  run("pipe tip", [] { return pipeAlong(linePath({{0, 0, 0}, {0, 0, 4}}), {{0, 0}, {1, 1}}); }, false, PI * 4 / 3, 1e-4);
  run("pipe round ends tight", [] { ManyOptions1 o; o.round = true; return pipeAlong(interpPath({{0, 0, 0}, {1, 0.5, 0}, {1.2, 0.2, 0.3}}), {{0, 0.3}, {1, 0.3}}, o); });
  run("pipe many radii", [] { std::vector<std::pair<double, double>> r; for (int i = 0; i <= 40; ++i) r.push_back({i / 40.0, 0.2 + 0.15 * std::sin(i)}); return pipeAlong(interpPath({{0, 0, 0}, {3, 1, 0}, {6, 0, 2}, {9, 2, 1}}), r); });
  // ---------------- deform
  run("twist box 10 turns", [] { return deformed(makeBox(frameZ({-1, -0.5, 0}, {0, 0, 1}), 2, 1, 10), twistMap({0, 0, 0}, {0, 0, 10}, 10 * TWO_PI, true)); }, false, 20, 1e-4);
  run("twist box 2 turns short", [] { return deformed(makeBox(frameZ({-1, -0.5, 0}, {0, 0, 1}), 2, 1, 1), twistMap({0, 0, 0}, {0, 0, 1}, 2 * TWO_PI, true)); }, false, 2, 1e-4);
  run("bend box 350", [] { return deformed(makeBox(frameZ({0, -0.1, -0.1}, {0, 0, 1}), 10, 0.2, 0.2), bendMap({0, 0, 0}, {10, 0, 0}, {0, 1, 0}, 350 * PI / 180)); }, false, 0.4, 1e-4);
  run("bend box 359.9 thick", [] { return deformed(makeBox(frameZ({0, -0.7, -0.1}, {0, 0, 1}), 4, 1.4, 0.2), bendMap({0, 0, 0}, {4, 0, 0}, {0, 1, 0}, 359.9 * PI / 180)); });
  run("taper cylinder 1e-3", [] { return deformed(makeCylinder(up(0), 1, 5), taperMap({0, 0, 0}, {0, 0, 5}, 1e-3)); });
  run("stretch box 1e3", [] { return deformed(makeBox(frameZ({0, 0, 0}, {0, 0, 1}), 1, 1, 1), stretchMap({0, 0, 0}, {0, 0, 1}, 1e3)); });
  run("stretch box 0.4", [] { return deformed(makeBox(frameZ({0, 0, 0}, {0, 0, 1}), 1, 1, 3), stretchMap({0, 0, 0.5}, {0, 0, 2.5}, 0.4)); });
  run("twist sphere", [] { return deformed(makeSphere(up(0), 1), twistMap({0, 0, -1}, {0, 0, 1}, 3 * PI)); }, false, 4 * PI / 3, 1e-4);
  run("swirl box", [] { return deformed(makeBox(frameZ({-1, -1, 0}, {0, 0, 1}), 2, 2, 0.5), swirlMap({0, 0, 0}, {0, 0, 1}, 2, 0, 4 * PI)); });
  run("soft move cylinder far", [] { return deformed(makeCylinder(up(0), 1, 2), softMap({1, 0, 1}, 0.8, {3, 0, 0})); });
  // ---------------- sheets: developable loft (area of a frustum or of a band), four edges, unrolled (the same area, flat, nothing over anything)
  auto frustum = [](double r1, double r2, double h) { return PI * (r1 + r2) * std::sqrt(h * h + (r1 - r2) * (r1 - r2)); };
  run("devloft frustum", [] { return developLoft(circlePath(up(0), 1), circlePath(up(1), 0.5)); }, true, frustum(1, 0.5, 1), 1e-5);
  run("devloft frustum near apex 1e-4", [] { return developLoft(circlePath(up(0), 1), circlePath(up(1), 1e-4)); }, true, frustum(1, 1e-4, 1), 1e-5);
  run("devloft frustum flat 1e-5", [] { return developLoft(circlePath(up(0), 1), circlePath(up(1e-5), 0.5)); }, true, frustum(1, 0.5, 1e-5), 1e-5);
  run("devloft frustum ratio 1e4", [] { return developLoft(circlePath(up(0), 1e4), circlePath(up(1), 1e4 - 1)); }, true, frustum(1e4, 1e4 - 1, 1), 1e-5);
  run("devloft circles off centre", [] { return developLoft(circlePath(up(0), 1), circlePath(frameZ({0.4, 0, 1}, {0, 0, 1}), 0.5)); }, true);
  { const std::vector<P3> w{{0, 0, 0}, {1, 0.5, 0}, {2, -0.3, 0}, {3, 0.2, 0}}; const Path a = interpPath(w); const double L = pathLength(a);
    for (double h : {1e-4, 1.0, 1e4}) run("devloft band h " + num(h), [&] { std::vector<P3> u = w; for (P3& q : u) q.z += h; return developLoft(a, interpPath(u)); }, true, L * h, 1e-5);
    run("devloft band 400 points", [&] { std::vector<P3> u, v; for (int i = 0; i < 400; ++i) { const double x = 3.0 * i / 399; u.push_back({x, 0.3 * std::sin(5 * x), 0}); v.push_back({x, 0.3 * std::sin(5 * x), 0.5}); } double l = 0; for (int i = 1; i < 400; ++i) l += dist(u[(size_t)i], u[(size_t)i - 1]); (void)l; return developLoft(interpPath(u), interpPath(v)); }, true); }
  run("devloft skew lines", [] { return developLoft(linePath({{0, 0, 0}, {1, 0, 0}}), linePath({{0, 0, 1}, {0, 1, 1}})); }, true);
  run("edges square", [] { return edgeSheet({linePath({{0, 0, 0}, {1, 0, 0}}), linePath({{1, 0, 0}, {1, 1, 0}}), linePath({{1, 1, 0}, {0, 1, 0}}), linePath({{0, 1, 0}, {0, 0, 0}})}); }, true, 1, 1e-9);
  run("edges thin 1e4", [] { return edgeSheet({linePath({{0, 0, 0}, {1e4, 0, 0}}), linePath({{1e4, 0, 0}, {1e4, 1, 0}}), linePath({{1e4, 1, 0}, {0, 1, 0}}), linePath({{0, 1, 0}, {0, 0, 0}})}); }, true, 1e4, 1e-9);
  run("edges three", [] { return edgeSheet({linePath({{0, 0, 0}, {1, 0, 0}}), linePath({{1, 0, 0}, {0, 1, 0}}), linePath({{0, 1, 0}, {0, 0, 0}})}); }, true, 0.5, 1e-6);
  run("edges saddle", [] { return edgeSheet({linePath({{0, 0, 0}, {1, 0, 1}}), linePath({{1, 0, 1}, {1, 1, 0}}), linePath({{1, 1, 0}, {0, 1, 1}}), linePath({{0, 1, 1}, {0, 0, 0}})}); }, true);
  run("edges curves 1e-5 apart", [] { return edgeSheet({interpPath({{0, 0, 0}, {0.5, 0.2, 0}, {1, 0, 0}}), linePath({{1, 0, 0}, {1, 1e-5, 0}}), interpPath({{1, 1e-5, 0}, {0.5, 0.2 + 1e-5, 0}, {0, 1e-5, 0}}), linePath({{0, 1e-5, 0}, {0, 0, 0}})}); }, true, 1e-5, 1e-3);
  auto unrollRun = [&](const std::string& name, std::function<Solid()> make) {  // the area kept, all on z = 0, and no two triangles of it over one another
    run(name, [&] { const Solid S = make(); const Unrolled U = unrollSheet(S); double a = 0; Box B; for (const Solid& q : U.sheets) { a += fastArea(q); B.add(fvol::edgeBox(q).lo); B.add(fvol::edgeBox(q).hi); }
      const double a0 = fastArea(S); if (std::fabs(a - a0) > 1e-6 * a0) throw std::runtime_error("unrolled area " + num(a) + " of " + num(a0));
      if (std::fabs(B.lo.z) > 1e-9 * B.size() || std::fabs(B.hi.z) > 1e-9 * B.size()) throw std::runtime_error("not flat: z " + num(B.lo.z) + " .. " + num(B.hi.z));
      std::vector<std::array<P3, 3>> T; for (const Solid& q : U.sheets) { MeshOptions mo; mo.sag = 1e-4 * B.size(); const SolidMesh M = meshSolid(q, mo); for (const FaceMesh& f : M.f) for (size_t k = 0; k + 2 < f.tri.size(); k += 3) T.push_back({f.p[(size_t)f.tri[k]], f.p[(size_t)f.tri[k + 1]], f.p[(size_t)f.tri[k + 2]]}); }
      std::mt19937_64 g(7); std::uniform_real_distribution<double> X(B.lo.x, B.hi.x), Y(B.lo.y, B.hi.y); int over = 0; const double e = 1e-7 * B.size();
      auto inside = [&](const std::array<P3, 3>& t, double x, double y) { double s = 0; for (int k = 0; k < 3; ++k) { const P3 &p = t[(size_t)k], &q = t[(size_t)(k + 1) % 3]; const double c = (q.x - p.x) * (y - p.y) - (q.y - p.y) * (x - p.x), l = std::hypot(q.x - p.x, q.y - p.y); if (std::fabs(c) <= e * l) return 0; s += c > 0 ? 1 : -1; } return std::fabs(s) == 3 ? 1 : 0; };
      for (int k = 0; k < 4000; ++k) { const double x = X(g), y = Y(g); int n = 0; for (const auto& t : T) n += inside(t, x, y); if (n > 1) ++over; }
      if (over) throw std::runtime_error("unrolled sheets over one another at " + std::to_string(over) + " of 4000 points");
      return U.sheets.empty() ? Solid{} : U.sheets[0]; }, true); };
  if (const char* fz = std::getenv("DEVFUZZ")) for (int i = 0, n = std::atoi(fz); i < n; ++i) {  // two random open curves, the second turned and moved up: a sheet that lies flat, and laid flat
    const int m = 3 + (int)(R01() * 6); std::vector<P3> a, b; const double h = std::pow(10.0, RU(-3, 2)), turn = RU(-0.6, 0.6), sc = RU(0.3, 2); for (int k = 0; k < m; ++k) { const double x = k + RU(-0.3, 0.3), y = RU(-1, 1); a.push_back({x, y, RU(-0.2, 0.2)}); b.push_back({sc * (x * std::cos(turn) - y * std::sin(turn)) + RU(-0.2, 0.2), sc * (x * std::sin(turn) + y * std::cos(turn)) + RU(-0.2, 0.2), h + RU(-0.2, 0.2) * h}); }
    run("fuzz devloft " + std::to_string(i) + " h " + num(h), [&] { return developLoft(interpPath(a), interpPath(b)); }, true);
    if (std::getenv("DEVPROBE") && std::atoi(std::getenv("DEVPROBE")) == i) {  // where fb_patches' runsThroughItself sees its crossing (the same test, written out again, with the faces told)
      DevLoftOptions dop; DevLoftReport drep; Solid S; try { S = developLoft(interpPath(a), interpPath(b), dop, &drep); std::printf("  creases %d, the sharpest %.4g rad\n", drep.creases, drep.angle); } catch (const FastError& e) { std::printf("  refused: %s\n", e.what()); continue; }
      const Box all = fvol::edgeBox(S); for (double sg : {4e-4, 4e-5, 5e-6}) { MeshOptions o; o.sag = sg * all.size(); o.turn = sg < 1e-4 ? 0.08 : 0.2; o.most = sg < 1e-4 ? 256 : 96; const SolidMesh M = meshSolid(S, o);
        struct T { P3 p[3]; int f; }; std::vector<T> t; for (size_t fi = 0; fi < M.f.size(); ++fi) { const FaceMesh& f = M.f[fi]; for (size_t k = 0; k + 2 < f.tri.size(); k += 3) t.push_back({{f.p[(size_t)f.tri[k]], f.p[(size_t)f.tri[k + 1]], f.p[(size_t)f.tri[k + 2]]}, (int)fi}); }
        auto pierce = [](const P3& p, const P3& q, const T& x, double* uvw) { const P3 d = q - p, e = x.p[1] - x.p[0], f = x.p[2] - x.p[0], h = cross(d, f); const double D = dot(e, h); if (!(std::fabs(D) > 1e-12 * norm(d) * norm(e) * norm(f))) return false; const P3 s = p - x.p[0]; const double u = dot(s, h) / D; const P3 g = cross(s, e); const double v = dot(d, g) / D, w = dot(f, g) / D; uvw[0] = u; uvw[1] = v; uvw[2] = w; return u >= 0 && v >= 0 && u + v <= 1 && w >= 0 && w <= 1; };
        const double near = 1e-9 * all.size(); int shown = 0, hits = 0;
        for (size_t x = 0; x < t.size(); ++x) for (size_t y = x + 1; y < t.size(); ++y) { bool share = false; for (const P3& p : t[x].p) for (const P3& q : t[y].p) share = share || dist(p, q) <= near; if (share) continue;
          for (int k = 0; k < 6; ++k) { const T& A = k < 3 ? t[x] : t[y]; const T& Bt = k < 3 ? t[y] : t[x]; double uvw[3]; if (pierce(A.p[k % 3], A.p[(k + 1) % 3], Bt, uvw)) { const double z = 1e-9; if ((uvw[2] <= z || uvw[2] >= 1 - z) && (uvw[0] <= z || uvw[1] <= z || uvw[0] + uvw[1] >= 1 - z)) continue; ++hits; if (shown++ < 3) std::printf("  sag %g: faces %d %d  u %.3g v %.3g w %.3g  at (%.6g %.6g %.6g)\n", sg, A.f, Bt.f, uvw[0], uvw[1], uvw[2], A.p[k % 3].x, A.p[k % 3].y, A.p[k % 3].z); break; } } }
        std::printf("  sag %g: %d crossing pairs\n", sg, hits); } }
    unrollRun("fuzz unroll devloft " + std::to_string(i), [&] { return developLoft(interpPath(a), interpPath(b)); }); }
  unrollRun("unroll cone", [] { return makeCone(up(0), 1, 0.5, 1); });
  unrollRun("unroll cone near apex 1e-3", [] { return makeCone(up(0), 1, 1e-3, 1); });
  unrollRun("unroll cylinder long 1e4", [] { return makeCylinder(up(0), 1e-2, 100); });
  unrollRun("unroll cylinder flat 1e-4", [] { return makeCylinder(up(0), 100, 1e-2); });
  unrollRun("unroll devloft band", [] { return developLoft(interpPath({{0, 0, 0}, {1, 0.5, 0}, {2, -0.3, 0}, {3, 0.2, 0}}), interpPath({{0, 0, 1}, {1, 0.5, 1}, {2, -0.3, 1}, {3, 0.2, 1}})); });
  unrollRun("unroll devloft frustum", [] { return developLoft(circlePath(up(0), 1), circlePath(up(1), 0.5)); });
  std::printf("\n%d cases: %d ok, %d refused, %d WRONG\n", g_cases, g_ok, g_refused, g_wrong);
  return g_wrong ? 1 : 0;
}
