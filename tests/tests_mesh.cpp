// tests_fast_mesh — the triangles for the eye (include/ek/fast/fb_mesh.hpp). The referees: the triangles close without a gap (every
// side is used once each way), and the volume they enclose is the one of the solid (fastVolume, another way to get at it).
// Of a random result smaller than 1 the volume may be farther off (it is thin beside the sag): counted, at most 1 in 100. Nothing else is let through.
//   tests_fast_mesh [file.step ...]   with files: those instead, one line a solid, no judgement
//   FBM_N=n   random Booleans (default 300)   FBM_SEED=s   FBM_VERBOSE=1   FBM_KEEP=i   the result of number i to kept.step
#include "fast/fb_fillet.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_check.hpp"
#include "fast/fb_local.hpp"
#include "fast/fb_moments.hpp"
#include "fast/fb_affine.hpp"
#include "fast/fb_prim.hpp"
#include "fast/fb_revolve.hpp"
#include "fast/fb_volume.hpp"
#include "fast/fb_affine.hpp"
#include "fast/fb_boolean.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include <functional>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <sstream>
using namespace fb;
static int g_n = 0, g_bad = 0, g_flaw = 0; static bool g_loose = false;
static void ok(bool c, const std::string& what) { ++g_n; if (!c && g_loose) { ++g_flaw; if (std::getenv("FBM_VERBOSE")) std::printf("flaw %s\n", what.c_str()); } else if (!c) { ++g_bad; if (g_bad < 60) std::printf("FAILED %s\n", what.c_str()); } }
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string read(const std::string& p) { std::ifstream f(p, std::ios::binary); std::stringstream s; s << f.rdbuf(); return s.str(); }
static std::string told(const MeshReport& r, double v, double ms) { char b[300]; std::snprintf(b, sizeof b, "%zu triangles, %zu open, %zu failed, %zu crossed, volume %.6g of %.6g (%.2g off), %.1f ms %s", r.triangles, r.open, r.failed, r.crossed, r.volume, v, std::fabs(r.volume / v - 1), ms, r.why.c_str()); return b; }
static void one(const std::string& name, const Solid& S, double most = 0.012, bool say = false) {
  const double t = now(); const SolidMesh M = meshSolid(S); const double ms = (now() - t) * 1e3; const MeshReport r = checkMesh(M); const double v = fastVolume(S); const std::string w = name + ": " + told(r, v, ms); if (say) std::printf("%s\n", w.c_str());
  { const bool was = g_loose; g_loose = false; ok(r.failed == 0 && r.open == 0, "closed    " + w); g_loose = was; if (v > 1) g_loose = false; ok(std::fabs(r.volume - v) <= most * v, "volume    " + w); g_loose = was; }  // (of a sliver the triangles are allowed to miss more)
  double worst = 1; for (const FaceMesh& f : M.f) for (size_t i = 0; i < f.tri.size(); i += 3) { const P3 &a = f.p[(size_t)f.tri[i]], &b = f.p[(size_t)f.tri[i + 1]], &c = f.p[(size_t)f.tri[i + 2]]; const P3 n = cross(b - a, c - a); const double l = std::max({dist(a, b), dist(b, c), dist(c, a)}); if (norm(n) < 0.02 * l * l) continue; worst = std::min(worst, dot(unit(n), unit(f.n[(size_t)f.tri[i]] + f.n[(size_t)f.tri[i + 1]] + f.n[(size_t)f.tri[i + 2]]))); }
  { const bool was = g_loose; g_loose = false; ok(worst > 0.5, "a triangle looks another way than the surface    " + w + " " + std::to_string(worst)); g_loose = was; } }
// a ring (R 1, tube 0.3) of which a hair is cut off at its outer equator, by the plane x = c with c = R + q - e q: a face of the ring with a tiny
// hole and a tiny flat face. Built here (a Boolean may give back the whole ring where the cut is thinner than it can tell)
static Solid hairCut(double e) {
  const double R = 1, q = 0.3, c = R + q - e * q; Solid S; const Surf ring = makeTorus(Frame{}, R, q).f[0].s; Surf flat; flat.kind = Surf::Plane; flat.f = frameZ({c, -5, -5}, {1, 0, 0}, {0, 1, 0});
  const int n = 64; Curve k; k.kind = Curve::Chain; k.sa = ring; k.sb = flat;
  for (int i = 0; i <= n; ++i) { const double t = 2 * 3.14159265358979323846 * (i % n) / n, cy = std::cos(t), sz = -std::sin(t); auto f = [&](double r) { const double a = std::sqrt(c * c + r * r * cy * cy) - R; return a * a + r * r * sz * sz - q * q; };
    double lo = 0, hi = 1; for (int j = 0; j < 200; ++j) { const double m = 0.5 * (lo + hi); (f(m) < 0 ? lo : hi) = m; } k.pts.push_back({c, lo * cy, lo * sz}); }
  S.v.push_back(Vertex{}); S.v[0].p = k.pts[0]; Edge E; E.v0 = E.v1 = 0; E.c = k; E.t0 = 0; E.t1 = n; S.e.push_back(E);
  Face a; a.s = ring; a.rings.push_back(Ring{{Half{0, false}}, -1}); Face b; b.s = flat; b.rings.push_back(Ring{{Half{0, true}}, -1}); S.f.push_back(a); S.f.push_back(b); S.tol = 1e-9; return S; }

int main(int argc, char** argv) {
  if (argc > 1) { for (int i = 1; i < argc; ++i) { int k = 0; std::vector<StepSolid> v; try { v = readStepFast(read(argv[i])); } catch (const std::exception& e) { std::printf("%s: %s\n", argv[i], e.what()); continue; } for (const StepSolid& s : v) { const std::string nm = std::string(argv[i]) + " [" + std::to_string(k++) + "]"; if (s.ok) one(nm, s.s, 0.012, true); else std::printf("%s not read: %s\n", nm.c_str(), s.why.c_str()); } } std::printf("%d checks, %d failed\n", g_n, g_bad); return 0; }
  const Frame F; const std::array<double, 16> h{8, 11, 6, 9, 10, 15, 4, 8, 7, 5, 14, 10, 9, 8, 11, 7}; std::vector<std::pair<std::string, Solid>> P;
  for (bool seam : {false, true}) { const std::string s = seam ? " with a seam" : ""; P.push_back({"cylinder" + s, makeCylinder(F, 6, 18, seam)}); P.push_back({"wire" + s, makeCylinder(F, 0.3, 60, seam)}); P.push_back({"frustum" + s, makeCone(F, 8, 3, 14, seam)}); P.push_back({"cone" + s, makeCone(F, 8, 0, 14, seam)}); P.push_back({"ball" + s, makeSphere(F, 7, seam)}); P.push_back({"ring" + s, makeTorus(F, 9, 3, seam)}); }
  P.push_back({"box", makeBox(F, 20, 14, 10)}); P.push_back({"bumpy", makeBumpy(F, 20, 20, h)}); P.push_back({"slot", makePrism(F, {{0, 0}, {20, 0}, {20, 8}, {0, 8}}, {0, 1, 0, 1}, 0, 6)}); P.push_back({"hollow", makePrism(F, {{0, 0}, {20, 0}, {20, 12}, {0, 12}}, {0, 0, -0.4, 0}, 0, 6)});
  for (const auto& x : P) one(x.first, x.second);
  // an edge that bends to and fro has its middle on the chord: drawn within the sag all the same
  { Edge e; e.c.kind = Curve::BSpline; e.c.k.deg = 3; e.c.k.t = {0, 0, 0, 0, 1, 1, 1, 1}; e.c.cp = {{0, 0, 0}, {1, 2, 0}, {2, -2, 0}, {3, 0, 0}}; e.t0 = 0; e.t1 = 1; const Samples d = fmesh::sampleEdge(Solid(), e, 1e-3, 0.2); double off = 0; for (int i = 0; i <= 200; ++i) { const P3 x = e.c.eval(i / 200.0); double b = 1e300; for (size_t k = 0; k + 1 < d.p.size(); ++k) { const P3 g = d.p[k + 1] - d.p[k]; b = std::min(b, dist(x, d.p[k] + g * std::min(1.0, std::max(0.0, dot(x - d.p[k], g) / dot(g, g))))); } off = std::max(off, b); } ok(d.p.size() > 5 && off < 2e-3, "an S is drawn as one: " + std::to_string(d.p.size()) + " points, off " + std::to_string(off)); }
  // every bar of a polygon with a narrow neck can be laid (one of its corners hangs on the outermost triangle)
  { const std::vector<UV> q{{0, 0}, {24, 0}, {24, 12}, {16.98, 12}, {18.31, 1.871}, {4.344, 0.0317}, {2.768, 12}, {0, 12}}; for (int turn = 0; turn < 24; ++turn) { std::vector<UV> p; const double a = 0.2618 * turn + 0.01; for (const UV& x : q) p.push_back({x.u * std::cos(a) - x.v * std::sin(a), x.u * std::sin(a) + x.v * std::cos(a)}); fmesh::Cdt C(p); int bad = 0; for (int i = 0; i < 8; ++i) bad += !C.constrain(i, (i + 1) % 8); ok(bad == 0, "a narrow neck, turned " + std::to_string(turn) + ": " + std::to_string(bad)); } }
  // the border runs through the poles of a sphere, the apex of a cone: no triangle goes across the ball (it did: the points of the great circle were laid out twice)
  { auto off = [](const std::string& w, const Solid& R, const std::function<double(const P3&)>& d, Surf::Kind kind, double size) { const SolidMesh M = meshSolid(R); double most = 0; int n = 0; for (size_t f = 0; f < R.f.size(); ++f) if (R.f[f].s.kind == kind) { ++n; const FaceMesh& g = M.f[f]; for (size_t i = 0; i < g.tri.size(); i += 3) most = std::max(most, d((g.p[(size_t)g.tri[i]] + g.p[(size_t)g.tri[i + 1]] + g.p[(size_t)g.tri[i + 2]]) * (1.0 / 3))); } ok(n > 0 && most <= 0.02 * size, w + ": a triangle is off the surface by " + std::to_string(most / size)); };
    const Solid B = makeBox({-9, 0, -9}, {9, 9, 9}); int k = 0; for (double r : {0.5, 2.0, 7.0}) for (const P3& z : {P3{0, 0, 1}, P3{0, 0, -1}, P3{1, 0, 0}, P3{0.6, 0, 0.8}, P3{0.6, 1e-9, 0.8}, P3{0.6, 1e-5, -0.8}, P3{0, 1, 0}, P3{0.3, 0.7, 0.2}}) for (bool seam : {false, true}) for (Op o : {Op::Intersection, Op::Difference, Op::Union}) {
          const std::string w = "ball " + std::to_string(k++) + " through its poles"; Solid R; try { R = fastBoolean(B, makeSphere(frameZ({0, 0, 0}, unit(z)), r, seam), o); } catch (const FastError& e) { ok(false, w + ": " + e.what()); continue; } const double half = 2 * PI / 3 * r * r * r, all = 18.0 * 9 * 18; ok(std::fabs(fastVolume(R) - (o == Op::Intersection ? half : o == Op::Difference ? all - half : all + half)) < 1e-9 * all, w + ": volume"); one(w, R); off(w, R, [&](const P3& p) { return std::fabs(norm(p) - r); }, Surf::Sphere, r); }
    // a quarter and an eighth: two great circles meet in the poles
    for (const P3& z : {P3{0, 0, 1}, P3{1, 0, 0}, P3{0, 1, 0}}) for (const Solid& C : {makeBox({0, 0, -9}, {9, 9, 9}), makeBox({0, 0, 0}, {9, 9, 9})}) for (Op o : {Op::Intersection, Op::Difference}) { const std::string w = "part of a ball " + std::to_string(k++); const Solid R = fastBoolean(o == Op::Intersection ? makeSphere(frameZ({0, 0, 0}, z), 2) : C, o == Op::Intersection ? C : makeSphere(frameZ({0, 0, 0}, z), 2), o); one(w, R); off(w, R, [&](const P3& p) { return std::fabs(norm(p) - 2); }, Surf::Sphere, 2); }
    // cones cut along the axis, and beside it
    for (double y : {0.0, 1e-9, 0.4}) for (bool seam : {false, true}) for (Op o : {Op::Intersection, Op::Difference}) { const std::string w = "cone cut along its axis " + std::to_string(k++); const Solid C = makeCone(frameZ({0, y, -3}, {0, 0, 1}), 3, 0, 6, seam); const Solid R = o == Op::Intersection ? fastBoolean(C, B, o) : fastBoolean(B, C, o); one(w, R); off(w, R, [&](const P3& p) { return std::fabs(std::hypot(p.x, p.y - y) - 0.5 * (3 - p.z)); }, Surf::Cone, 3); } }
  // free forms with a pole that the edges run a hair past (a part of a file, bent): the last point of an edge came out half a turn away, the border ran to and fro over it, half of a face was missing
  { int k = 0, hard = 0, no = 0; for (double r : {1.0, 3.2}) for (double h : {0.8, 3.0}) for (double y : {-20.0, 0.0}) for (double past : {0.0, 1e-6, 5e-6, 2e-5}) { Solid S = nurbsSolid(fastBoolean(makeBox({-20, y, -8}, {20, y + 20, 0}), makeCone(frameZ({3, 0, 0}, {0, 0, -1}), r, 0, h), Op::Difference)); const P3 tip{3, 0, -h}; S.tol = std::max(S.tol, past);
        for (Edge& e : S.e) for (int end = 0; end < 2; ++end) { P3& p = end ? e.c.cp.back() : e.c.cp.front(); if (e.c.kind != Curve::BSpline || dist(p, tip) > 1e-9 || e.c.cp.size() < 2) continue; const P3 q = end ? e.c.cp[e.c.cp.size() - 2] : e.c.cp[1]; p = p + unit(p - q) * past; e.tol = std::max(e.tol, past); ++hard; }
        for (Vertex& v : S.v) if (dist(v.p, tip) < 1e-9) v.tol = std::max(v.tol, past);
        if (!fastCheck(S)) { ++no; ++k; continue; }  // (two of them: the border as it is lifted winds round the tip twice too often, and the check says so)
        for (double sag : {0.0, 1e-3, 1e-4, 1e-5}) { MeshOptions o; o.sag = sag * 45; const SolidMesh M = meshSolid(S, o); for (size_t f = 0; f < S.f.size(); ++f) { double a = 0; const FaceMesh& g = M.f[f]; for (size_t i = 0; i < g.tri.size(); i += 3) a += 0.5 * norm(cross(g.p[(size_t)g.tri[i + 1]] - g.p[(size_t)g.tri[i]], g.p[(size_t)g.tri[i + 2]] - g.p[(size_t)g.tri[i]])); const double e = areaMoments(faceSheet(S, (int)f)).m; ok(g.ok && std::fabs(a - e) <= 0.08 * e, "tip " + std::to_string(k) + " past " + std::to_string(past * 1e6) + "e-6, face " + std::to_string(f) + ": the triangles are " + std::to_string(a) + " large, the face " + std::to_string(e)); } } ++k; } ok(hard >= 32 && no <= 2, "edges at the tip: " + std::to_string(hard) + ", solids the check refuses: " + std::to_string(no)); }
  // edges rounded
  for (const auto& x : {P[0], P[12], P[14]}) { const std::vector<EdgeInfo> E = filletEdges(x.second); std::vector<FilletPick> k; for (size_t e = 0; e < E.size(); ++e) if (E[e].kind == 1) k.push_back({(int)e, 1.0}); try { one(x.first + " rounded", fastFillet(x.second, k)); } catch (const FastError& e) { ok(false, x.first + " rounded: refused: " + e.what()); } }
  // an edge that ends in two points all but on one another (a chain from the intersections may): both faces beside it take the same points, the
  // triangles close (before 2026-12-25: 95 of these 144 had sides with one triangle, far from the origin as well as near to it)
  { int open = 0, near = 0, n = 0; for (int e = 0; e < 12; ++e) for (double d : {1e-12, 1e-10, 1e-8}) for (int far = 0; far < 2; ++far) for (int end = 0; end < 2; ++end) { Frame G; if (far) G.o = {3e5, -4e5, 2e5}; Solid S = makeBox(G, 2, 1.5, 1); Edge& E = S.e[(size_t)e]; const P3 a = E.c.eval(E.t0), b = E.c.eval(E.t1), u = unit(b - a), w = unit(cross(u, std::fabs(u.x) < 0.9 ? P3{1, 0, 0} : P3{0, 1, 0}));
      Curve c; c.kind = Curve::BSpline; c.k.deg = 1; c.k.t = {0, 0, 1, 2, 3, 3}; c.cp = end ? std::vector<P3>{a, a + (b - a) * 0.5, b + w * d, b} : std::vector<P3>{a, a + w * d, a + (b - a) * 0.5, b}; E.c = c; E.t0 = 0; E.t1 = 3;
      const Samples q = fmesh::sampleEdge(S, E, 1e-3, 0.2); for (size_t i = 0; i + 1 < q.p.size(); ++i) if (dist(q.p[i], q.p[i + 1]) < 1e-6) { ++near; break; } const MeshReport r = checkMesh(meshSolid(S)); ++n; open += r.open || r.failed; }
    ok(open == 0 && near == 0, "an edge that ends in two points on one another: " + std::to_string(open) + " of " + std::to_string(n) + " open, " + std::to_string(near) + " with points nearer than the sag can tell"); }
  // a thin slice of a big round face: its grid went round the whole way and stopped at 256 steps, so the slice was 5 times coarser than asked.
  // Now the steps are counted in the part that the border holds (before 2026-12-25: 3.2 to 5.6 sags off; the referee is the distance to the axis)
  { int bad = 0; for (double r : {300.0, 3000.0}) { const Solid S = fastBoolean(makeCylinder(F, r, 10), makeBox({r - 10, -20, -1}, {r + 10, 20, 11}), Op::Intersection); MeshOptions o; o.sag = 4e-5 * 46.0; o.turn = 0.08; const SolidMesh M = meshSolid(S, o); double worst = 0;
      for (size_t f = 0; f < M.f.size(); ++f) { if (S.f[f].s.kind != Surf::Cylinder) continue; const FaceMesh& m = M.f[f]; for (size_t i = 0; i + 2 < m.tri.size(); i += 3) { const P3 &a = m.p[(size_t)m.tri[i]], &b = m.p[(size_t)m.tri[i + 1]], &c = m.p[(size_t)m.tri[i + 2]]; for (const P3& q : {(a + b + c) * (1.0 / 3), (a + b) * 0.5, (b + c) * 0.5, (c + a) * 0.5}) worst = std::max(worst, std::fabs(std::hypot(q.x, q.y) - r)); } }
      if (!(worst <= 2.5 * o.sag) || checkMesh(M).open) { ++bad; std::printf("  a slice of radius %g: %.3g sags off\n", r, worst / o.sag); } }
    ok(bad == 0, "thin slices of a big round face: " + std::to_string(bad) + " coarser than asked"); }
  // the ring with a hair cut off (M8): the size of the solid was taken from the box of its edges, the tiny hole, so the sag was tiny and the
  // ring came out in 131,000 triangles, more slowly the smaller the hole (1e-10: more than 40 s); and with the steps counted in the part of the
  // ring that the border reaches, as if the face were inside its border, 16 times finer each way still. The referees: the volume of the whole
  // ring by formula (the cut takes off less than 1e-6 of it), the triangles of the ring without a cut
  { int bad = 0; const SolidMesh W = meshSolid(makeTorus(Frame{}, 1, 0.3)); const size_t whole = checkMesh(W).triangles; const double v = 2 * 3.14159265358979323846 * 3.14159265358979323846 * 0.09;
    for (double e : {1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10}) { const double t0 = now(); const SolidMesh M = meshSolid(hairCut(e)); const double t = now() - t0; const MeshReport r = checkMesh(M);
      if (r.open || r.failed || r.triangles > 2 * whole || std::fabs(r.volume / v - 1) > 0.015 || t > 5) { ++bad; std::printf("  a hair %g cut off a ring: %zu triangles (the whole ring %zu), %zu open, %zu failed, volume %.6g of %.6g, %.2f s\n", e, r.triangles, whole, r.open, r.failed, r.volume, v, t); } }
    ok(bad == 0, "a ring with a hair cut off: " + std::to_string(bad) + " too fine, slow or open"); }
  // the same with the tiny sag given (as small as the hole): the grid stops at its most, 256 x 256, and not at 16 times that each way, as if the
  // face were inside its border (794,646 triangles in 17 s for a hair of 1e-4, and no end for less)
  { const Solid S = hairCut(1e-4); MeshOptions o; o.sag = 4e-4 * fvol::edgeBox(S).size(); const MeshReport r = checkMesh(meshSolid(S, o));
    ok(r.triangles <= 150000 && r.open == 0 && r.failed == 0, "a ring with a hair cut off, drawn with a sag as small as the hole: " + std::to_string(r.triangles) + " triangles, " + std::to_string(r.open) + " open"); }
  // a rectangle turned round an axis that it almost touches: the hole in the two flat ends is tiny, its points lie much closer than the hair that
  // keeps the triangulation from ties, and moved by it they came out of order (before 2026-12-25: 76 to 310 sides open between 5e-7 and 2e-5)
  { int bad = 0; for (double r : {1e-3, 1e-4, 3e-5, 2e-5, 1.5e-5, 1e-5, 7e-6, 5e-6, 3e-6, 2e-6, 1.5e-6, 1e-6, 7e-7, 5e-7, 3e-7, 2e-7, 1e-7}) { const Solid S = fastRevolve(linePath({{r, 0, -1}, {1 + r, 0, -1}, {1 + r, 0, 1}, {r, 0, 1}}, true), {0, 0, 0}, {0, 0, 1}); MeshOptions o; o.sag = 1e-4 * fvol::edgeBox(S).size(); o.turn = 0.1; o.most = 1500; const MeshReport m = checkMesh(meshSolid(S, o)); const double v = 2 * PI * ((1 + r) * (1 + r) - r * r);
      if (m.open || m.failed || m.crossed || std::fabs(m.volume / v - 1) > 0.002) { ++bad; std::printf("  turned round an axis %g away: %zu open, %zu crossed, volume %.6g of %.6g\n", r, m.open, m.crossed, m.volume, v); } }
    ok(bad == 0, "rings round an axis they almost touch: " + std::to_string(bad) + " with a gap"); }
  // the same on free forms with creases (a ring and a rod made rational splines, knots twice at each quarter: the grid has lines there too).
  // Before 2026-12-25 the slice of radius 300 was 93 sags off; and with the steps of a thin slice counted 16 times at most, the one of radius
  // 3000 had lines 11 apart in it, 2.8 sags off. The ring with a hair cut off: 19,000 triangles and 123 sides open for a hair of 1e-10
  { int bad = 0; for (double R : {300.0, 3000.0}) { Solid S = fastBoolean(makeCylinder(F, R, 10), makeBox({R - 10, -20, -1}, {R + 10, 20, 11}), Op::Intersection); int side = -1; for (size_t f = 0; f < S.f.size(); ++f) if (S.f[f].s.kind == Surf::Cylinder) side = (int)f;
      if (side < 0) { ++bad; continue; } S.f[(size_t)side].s = nurbsOf(S.f[(size_t)side].s, 0, 2 * PI, -1, 11); MeshOptions o; o.sag = 1.6e-3; const SolidMesh M = meshSolid(S, o); const FaceMesh& f = M.f[(size_t)side]; double worst = 0;
      for (size_t i = 0; i + 2 < f.tri.size(); i += 3) { const P3 m = (f.p[(size_t)f.tri[i]] + f.p[(size_t)f.tri[i + 1]] + f.p[(size_t)f.tri[i + 2]]) * (1.0 / 3); worst = std::max(worst, R - std::hypot(m.x, m.y)); }
      if (!(worst <= 2.5 * o.sag) || checkMesh(M).open) { ++bad; std::printf("  a free-form slice of radius %g: %.3g sags off\n", R, worst / o.sag); } }
    for (double e : {1e-4, 1e-7, 1e-10}) { Solid S = hairCut(e); S.f[0].s = nurbsOf(S.f[0].s, 0, 2 * PI, 0, 2 * PI); const MeshReport r = checkMesh(meshSolid(S)); if (r.open || r.failed || r.triangles > 8000) { ++bad; std::printf("  a free-form ring with a hair %g cut off: %zu triangles, %zu open\n", e, r.triangles, r.open); } }
    ok(bad == 0, "thin slices and tiny holes of free forms with creases: " + std::to_string(bad) + " coarse, fine or open"); }
  // random Booleans of any two
  const char* q = std::getenv("FBM_N"); const int n = q ? std::atoi(q) : 300; q = std::getenv("FBM_SEED"); std::mt19937 g(q ? (unsigned)std::atoi(q) : 1u); auto U = [&](double a, double b) { return a + (b - a) * (g() / 4294967296.0); }; int solved = 0, refused = 0; g_loose = true;
  for (int i = 0; i < n; ++i) { const size_t a = g() % P.size(), b = g() % P.size(), o = g() % 3; const P3 z{U(-1, 1), U(-1, 1), U(-1, 1)}; if (norm(z) < 0.1) continue; Frame m = frameZ({U(-6, 6), U(-6, 6), U(-2, 10)}, z); const Solid B = moved(P[b].second, m, U(0.5, 1.2)); Solid R; try { R = fastBoolean(P[a].second, B, o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference); } catch (const FastError&) { ++refused; continue; } if (R.f.empty()) continue; ++solved; if (const char* w = std::getenv("FBM_KEEP")) if (std::atoi(w) == i) std::ofstream("kept.step", std::ios::binary) << writeStepFast(R);
    one("random " + std::to_string(i) + " " + P[a].first + (o == 0 ? " + " : o == 1 ? " & " : " - ") + P[b].first, R, 0.05); }
  g_loose = false; ok(100 * g_flaw <= solved, "too many flaws: " + std::to_string(g_flaw) + " of " + std::to_string(solved)); std::printf("tests_fast_mesh: %d Booleans, %d refused, %d with a flaw; %d checks, %d failed\n", solved, refused, g_flaw, g_n, g_bad); return g_bad ? 1 : 0; }
