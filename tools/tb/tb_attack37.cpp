// tb_attack37 — arrangements made to attack the places where a Boolean or a cut of B-reps of trimmed faces decides
// "all of it inside, or all of it outside" by ONE point (docs/DECISIONS.md, 2026-12-20 "審判の洗い出し"):
//   tbBooleanApart   a face without edges that no curve runs through (a point of its surface);
//                    a lot of edges none of which is cut (Mix::whereIs: a point of an edge)
//   tb_flush.hpp     the same two for solids with faces in one plane or on one curved surface
//   tbCut            a face without edges on a closed surface the plane misses (the corners of its patches)
// The arrangements: a whole ball, torus, ellipsoid, cylinder that TOUCHES a face of the other solid (in a pole, on a
// side of a patch, in a general point, along a circle that is a side of patches), passes through an edge, has its rims
// or vertices ON the other's surface, sits in a hollow of the other, shares a face with it while one is inside.
// An experiment, not a test. Every answer is judged by a closed formula of the volume (where there is one) and by
// POINTS (tests/exact/tb_judge.hpp: random ones and points just inside and outside the faces of both solids).
//   "right"  solved, formula and points agree;  "WRONG"  solved, and one of them disagrees;  "refused: ..."
//
//   tb_attack37 [name ...]     without names: every arrangement.  -l: the names.  TB_ATTACK_POINTS=<n> (default 40 + 40)
//
// build (Windows, llvm-mingw):
//   clang++ -std=c++17 -O2 -Iinclude tools/tb/tb_attack37.cpp -o build/tb_attack37.exe -Wl,--stack,8388608
#include "geonel/exact/step_tb_tangent.hpp"
#include "geonel/exact/tb_boolean.hpp"
#include "geonel/exact/tb_any.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/nurbs_csg.hpp"
#include "../../tests/exact/tb_judge.hpp"
#include <chrono>
#include <cstdio>
#include <cstring>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const double PI = std::acos(-1.0);
static const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1)), O0 = v3(q(0), q(0), q(0));
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
typedef std::array<double, 3> P3;
static P3 d3(const V3& v) { return {v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; }
// (the solids: as in tests/exact/tests_tb_boolean.cpp and tools/tb/tb_seam36.cpp)
static NurbsCurve circleAt(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static int signFrom(const std::vector<BezierPatch>& S, const P3& in) {
  const tb_detail::PatchD D(S[0]); double X[3], Xu[3], Xv[3]; D.eval(0.4, 0.6, X, Xu, Xv);
  const double N[3] = {Xu[1] * Xv[2] - Xu[2] * Xv[1], Xu[2] * Xv[0] - Xu[0] * Xv[2], Xu[0] * Xv[1] - Xu[1] * Xv[0]};
  return N[0] * (X[0] - in[0]) + N[1] * (X[1] - in[1]) + N[2] * (X[2] - in[2]) > 0 ? 1 : -1;
}
static std::vector<P3> circlePts(const P3& c, const P3& e1, const P3& e2, double r, int n = 64) {
  std::vector<P3> g; for (int i = 0; i < n; ++i) { const double t = 2 * PI * i / n, cs = r * std::cos(t), sn = r * std::sin(t); g.push_back({c[0] + cs * e1[0] + sn * e2[0], c[1] + cs * e1[1] + sn * e2[1], c[2] + cs * e1[2] + sn * e2[2]}); }
  return g;
}
static TbSpecEdge closedEdge(int f0, int f1, int s0, int s1, const std::vector<P3>& g) { TbSpecEdge e; e.f0 = f0; e.f1 = f1; e.side0 = s0; e.side1 = s1; e.guide = g; return e; }
static TbSolid tbCylinder(const V3& c, int ax, const Q& r, const Q& h0, const Q& h1, int salt = 0) {
  const V3 E[3] = {EX, EY, EZ}; const V3 a = E[ax], e1 = E[(ax + 1) % 3], e2 = E[(ax + 2) % 3]; TbSpec sp; const double rd = r.toDouble();
  sp.surfaces.push_back(extrude(circleAt(c + a * (h0 - r), e1, e2, r), a * (h1 - h0 + r * q(2))).patches());
  sp.surfaces.push_back({tbPlane(a, dot(a, c) + h0, c, 3 * rd, 1 + salt)}); sp.surfaces.push_back({tbPlane(a, dot(a, c) + h1, c, 3 * rd, 2 + salt)});
  const int sg = signFrom(sp.surfaces[0], d3(c + a * ((h0 + h1) * q(1, 2))));
  sp.faces = {{0, sg}, {1, -1}, {2, 1}}; sp.tol = 1e-7 * rd;
  sp.edges.push_back(closedEdge(0, 1, 1, -sg, circlePts(d3(c + a * h0), d3(e1), d3(e2), rd)));
  sp.edges.push_back(closedEdge(0, 2, -1, -sg, circlePts(d3(c + a * h1), d3(e1), d3(e2), rd)));
  return tbBuild(sp);
}
static NurbsCurve halfEllipseAt(const V3& c, const Q& a, const Q& cz, const V3& e1 = EX, const V3& ax = EZ) {  // from the south pole to the north pole
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + e1 * (a * q(X[i])) + ax * (cz * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static TbSolid tbEllipsoid(const V3& c, const Q& a, const Q& cz) {  // half axes a, a, cz round the vertical through c: one face without edges
  TbSpec sp; sp.surfaces.push_back(revolve(halfEllipseAt(c, a, cz), c, EZ).patches()); sp.faces = {{0, signFrom(sp.surfaces[0], d3(c))}}; return tbBuild(sp);
}
static TbSolid tbBall(const V3& c, const Q& r) { return tbEllipsoid(c, r, r); }
// the same solids of revolution round the vertical through c, their patches turned: the profile starts in the direction e1 (a unit vector in the plane z = 0)
static TbSolid tbEllipsoidDir(const V3& c, const Q& a, const Q& cz, const V3& e1) {
  TbSpec sp; sp.surfaces.push_back(revolve(halfEllipseAt(c, a, cz, e1, EZ), c, EZ).patches()); sp.faces = {{0, signFrom(sp.surfaces[0], d3(c))}}; return tbBuild(sp);
}
static TbSolid tbTorusDir(const V3& c, const Q& R, const Q& r, const V3& e1) {
  TbSpec sp; sp.surfaces.push_back(revolve(circleAt(c + e1 * R, e1, EZ, r), c, EZ).patches());
  const tb_detail::PatchD D(sp.surfaces[0][0]); double X[3]; D.eval(0.4, 0.6, X); const P3 cd = d3(c); const double rho = std::hypot(X[0] - cd[0], X[1] - cd[1]), Rd = R.toDouble();
  sp.faces = {{0, signFrom(sp.surfaces[0], {cd[0] + Rd * (X[0] - cd[0]) / rho, cd[1] + Rd * (X[1] - cd[1]) / rho, cd[2]})}}; return tbBuild(sp);
}
static TbSolid tbBallX(const V3& c, const Q& r) {  // the same ball on other patches: its poles on the line through c along x
  TbSpec sp; sp.surfaces.push_back(revolve(halfEllipseAt(c, r, r, EY, EX), c, EX).patches()); sp.faces = {{0, signFrom(sp.surfaces[0], d3(c))}}; return tbBuild(sp);
}
static TbSolid tbFrustum(const V3& c, int ax, const Q& m, const Q& t0, const Q& t1, int salt = 0) {  // (tests/exact/tests_tb_boolean.cpp) the cone of radius m t at the height t from c, between t0 and t1
  const V3 E[3] = {EX, EY, EZ}; const V3 a = E[ax], e1 = E[(ax + 1) % 3], e2 = E[(ax + 2) % 3]; TbSpec sp; const Q T = t1 * q(10, 7); const double rd = (m * t1).toDouble() + t1.toDouble();
  sp.surfaces.push_back(revolve(NurbsCurve::make(1, {q(0), q(0), q(1), q(1)}, {c, c + a * T + e1 * (m * T)}, {q(1), q(1)}), c, a).patches());
  const int sg = signFrom(sp.surfaces[0], d3(c + a * ((t0 + t1) * q(1, 2)))); sp.faces.push_back({0, sg}); sp.tol = 1e-7 * rd;
  if (t0.sign() > 0) { sp.surfaces.push_back({tbPlane(a, dot(a, c) + t0, c + a * t0, 3 * rd, 1 + salt)}); sp.faces.push_back({(int)sp.surfaces.size() - 1, -1});
    sp.edges.push_back(closedEdge(0, (int)sp.surfaces.size() - 1, 1, -sg, circlePts(d3(c + a * t0), d3(e1), d3(e2), (m * t0).toDouble()))); }
  sp.surfaces.push_back({tbPlane(a, dot(a, c) + t1, c + a * t1, 3 * rd, 2 + salt)}); sp.faces.push_back({(int)sp.surfaces.size() - 1, 1});
  sp.edges.push_back(closedEdge(0, (int)sp.surfaces.size() - 1, -1, -sg, circlePts(d3(c + a * t1), d3(e1), d3(e2), (m * t1).toDouble())));
  return tbBuild(sp);
}
// a whole torus round the line through c along the coordinate axis `ax`: one face without edges
static TbSolid tbTorus(const V3& c, int ax, const Q& R, const Q& r) {
  const V3 E[3] = {EX, EY, EZ}; const V3 a = E[ax], e1 = E[(ax + 1) % 3]; TbSpec sp; sp.surfaces.push_back(revolve(circleAt(c + e1 * R, e1, a, r), c, a).patches());
  const tb_detail::PatchD D(sp.surfaces[0][0]); double X[3]; D.eval(0.4, 0.6, X); const P3 cd = d3(c), ad = d3(a); double w[3], h = 0; for (int k = 0; k < 3; ++k) h += (X[k] - cd[k]) * ad[k];
  double rho = 0; for (int k = 0; k < 3; ++k) { w[k] = X[k] - cd[k] - h * ad[k]; rho += w[k] * w[k]; } rho = std::sqrt(rho); const double Rd = R.toDouble();
  sp.faces = {{0, signFrom(sp.surfaces[0], {cd[0] + Rd * w[0] / rho, cd[1] + Rd * w[1] / rho, cd[2] + Rd * w[2] / rho})}}; return tbBuild(sp);
}
static TbSolid box(const Q& x0, const Q& y0, const Q& z0, const Q& x1, const Q& y1, const Q& z1) { return tbBox(v3(x0, y0, z0), v3(x1, y1, z1)); }
static TbSolid tbBlock(const V3& o, const V3& U0, const V3& V0, const V3& W0) {  // (tests/exact/tests_tb_boolean.cpp, by tbOfMixed)
  const MixedSolid m = toMixed(dot(cross(U0, V0), W0).sign() > 0 ? detail::makeBlock(o, U0, V0, W0) : detail::makeBlock(o, V0, U0, W0));
  TbSolid T; std::string why; if (!tbOfMixed(m, T, why)) throw std::runtime_error("a block is not made: " + why); return T;
}

static int g_rand = 40, g_near = 40;
static bool g_list = false;
static bool want(int argc, char** argv, const char* name) { if (g_list) { std::printf("%s%c", name, 10); return false; } int names = 0; for (int i = 1; i < argc; ++i) if (argv[i][0] != '-') { ++names; if (!std::strcmp(argv[i], name)) return true; } return names == 0; }
static std::string shortWhy(const std::string& w0) { std::string w = w0; const size_t c = w.find("trimmed B-rep: "); if (c != std::string::npos) w = w.substr(c + 15); return w.substr(0, 150); }
static int g_right = 0, g_wrong = 0, g_refused = 0, g_internal = 0;
static std::vector<std::string> g_wrongNames;
static double vol(const TbSolid& T) { return T.faces.empty() ? 0.0 : tbVolume(T).mean(); }
// the three Booleans of A and B; `should`: the volumes by a formula (< 0: none)
static void three(const char* name, const char* what, const TbSolid& A, const TbSolid& B, double eu, double en, double ed) {
  std::printf("== %s: %s%c", name, what, 10); std::fflush(stdout);
  static const char* ops[3] = {"union       ", "intersection", "difference  "}; const double should[3] = {eu, en, ed};
  TbSolid R[3]; bool have[3] = {false, false, false}, okF[3] = {true, true, true}; double v[3] = {0, 0, 0}, sec[3] = {0, 0, 0}; std::string why[3];
  for (int o = 0; o < 3; ++o) { const Op op = o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference; const double t0 = now();
    try { R[o] = tbBoolean(A, B, op); have[o] = true; v[o] = vol(R[o]); okF[o] = should[o] < 0 || std::fabs(v[o] - should[o]) <= 1e-7 * std::max(1.0, std::fabs(should[o])); }
    catch (const BoolError& e) { why[o] = std::string(e.stage == "internal" ? "INTERNAL: " : "refused: ") + shortWhy(e.what()); if (e.stage == "internal") ++g_internal; }
    catch (const std::exception& e) { why[o] = std::string("EXCEPTION: ") + e.what(); ++g_internal; }
    sec[o] = now() - t0; }
  TbJudge j[3]; unsigned seed = 2026122000u; for (const char* c = name; *c; ++c) seed = seed * 31u + (unsigned char)*c;
  for (int o = 0; o < 3; ++o) if (have[o]) { try { tbJudgeOps(j[o], A, B, o == 0 ? &R[0] : nullptr, o == 1 ? &R[1] : nullptr, o == 2 ? &R[2] : nullptr, g_rand, g_near, seed, name); }
    catch (const std::exception& e) { std::printf("   (the points: %s)%c", e.what(), 10); } }
  for (int o = 0; o < 3; ++o) {
    if (!have[o]) { ++g_refused; std::printf("   %s %s  (%.1f s)%c", ops[o], why[o].c_str(), sec[o], 10); continue; }
    const bool ok = okF[o] && j[o].wrong == 0; ++(ok ? g_right : g_wrong); if (!ok) g_wrongNames.push_back(std::string(name) + " " + ops[o]);
    std::printf("   %s %s (volume %.10g%s, faces %zu, edges %zu; points: %d wrong of %d told, %d asked; %.1f s, the points %.1f s)", ops[o], ok ? "right" : "WRONG", v[o], should[o] < 0 ? "" : okF[o] ? " = formula" : " NOT the formula", R[o].faces.size(), R[o].edges.size(), j[o].wrong, j[o].told, j[o].asked, sec[o], j[o].sec);
    if (!okF[o]) std::printf(" [formula %.10g]", should[o]); std::printf("%c", 10); }
  if (have[0] && have[1] && have[2]) { const double va = vol(A), vb = vol(B), i1 = v[0] + v[1] - va - vb, i2 = v[2] + v[1] - va; std::printf("   (identities: %.1e %.1e)%c", i1, i2, 10);
    if (std::fabs(i1) > 1e-7 * std::max(1.0, va + vb) || std::fabs(i2) > 1e-7 * std::max(1.0, va + vb)) { ++g_wrong; g_wrongNames.push_back(std::string(name) + " (the identities)"); std::printf("   WRONG: the identities do not hold%c", 10); } }
  std::fflush(stdout);
}
// both orders
static void pair(int argc, char** argv, const char* name, const char* what, const std::function<TbSolid()>& mkA, const std::function<TbSolid()>& mkB, double eu, double en, double edab, double edba) {
  const std::string swapped = std::string(name) + "/swapped"; const bool w1 = want(argc, argv, name), w2 = want(argc, argv, swapped.c_str()); if (!w1 && !w2) return;
  try { const TbSolid A = mkA(), B = mkB(); if (w1) three(name, what, A, B, eu, en, edab); if (w2) three(swapped.c_str(), "the same, the second solid first", B, A, eu, en, edba); }
  catch (const std::exception& e) { std::printf("== %s: EXCEPTION while making the solids: %s%c", name, e.what(), 10); }
}
// the cut of T by the plane n . x = d; `should`: the volumes of the two parts (< 0: none)
static void cutOf(int argc, char** argv, const char* name, const char* what, const std::function<TbSolid()>& mk, const V3& n, const Q& d, double e0, double e1) {
  if (!want(argc, argv, name)) return;
  std::printf("== %s: %s%c", name, what, 10); std::fflush(stdout); const double t0 = now();
  try { const TbSolid T = mk(); const std::array<TbSolid, 2> P = tbCut(T, n, d); const double v0 = vol(P[0]), v1 = vol(P[1]), sec = now() - t0;
    TbJudge j; unsigned seed = 2026122001u; for (const char* c = name; *c; ++c) seed = seed * 31u + (unsigned char)*c;
    tbJudgeCut(j, T, n, d, P, g_rand, g_near, seed, name);
    const bool okF = (e0 < 0 || std::fabs(v0 - e0) <= 1e-7 * std::max(1.0, e0)) && (e1 < 0 || std::fabs(v1 - e1) <= 1e-7 * std::max(1.0, e1)) && std::fabs(v0 + v1 - vol(T)) <= 1e-7 * std::max(1.0, vol(T));
    const bool ok = okF && j.wrong == 0; ++(ok ? g_right : g_wrong); if (!ok) g_wrongNames.push_back(name);
    std::printf("   cut          %s (volumes %.10g and %.10g, faces %zu and %zu; formula %.10g and %.10g%s; points: %d wrong of %d told, %d asked; %.1f s, the points %.1f s)%c", ok ? "right" : "WRONG", v0, v1, P[0].faces.size(), P[1].faces.size(), e0, e1, okF ? "" : " NOT the formula", j.wrong, j.told, j.asked, sec, j.sec, 10); }
  catch (const BoolError& e) { ++g_refused; if (e.stage == "internal") ++g_internal; std::printf("   cut          %s%s  (%.1f s)%c", e.stage == "internal" ? "INTERNAL: " : "refused: ", shortWhy(e.what()).c_str(), now() - t0, 10); }
  catch (const std::exception& e) { ++g_internal; std::printf("   cut          EXCEPTION: %s%c", e.what(), 10); }
  std::fflush(stdout);
}
static double vball(double r) { return 4 * PI / 3 * r * r * r; }
int main(int argc, char** argv) {
  geonel::exact::tbProfFromEnv(); if (const char* e = std::getenv("TB_ATTACK_POINTS")) g_rand = g_near = std::atoi(e);
  for (int i = 1; i < argc; ++i) if (!std::strcmp(argv[i], "-l")) g_list = true;
  const Q h = q(1, 2); const double vb = vball(0.5), vr = 2 * PI * PI * 0.0625;
  auto unit = [] { return box(q(-1), q(-1), q(-1), q(1), q(1), q(1)); };
  auto ball = [&] { return tbBall(O0, h); };
  auto ring = [] { return tbTorus(O0, 2, q(1), q(1, 4)); };
  auto hollow = [&] { return tbBoolean(box(q(-1), q(-1), q(-1), q(1), q(1), q(1)), tbBall(O0, h), Op::Difference); };  // a cube with a round hollow: two shells
  // -selftest: does the referee by points see a wrong answer of the kind of the 36th version? The box z in [0, 1] and the
  // ball round the origin (the plane z = 0 cuts the ball in its equator); the wrong answers are the ones that put the
  // whole ball inside the box (union = the box, intersection = the ball) or outside it (intersection = nothing,
  // difference = the box). Both are closed solids, and the identities of the volumes hold for them.
  for (int i = 1; i < argc; ++i) if (!std::strcmp(argv[i], "-selftest")) {
    const TbSolid A = box(q(-1), q(-1), q(0), q(1), q(1), q(1)), B = ball(), none; TbJudge in, out;
    tbJudgeOps(in, A, B, &A, &B, nullptr, g_rand, g_near, 37u, "selftest: the ball put inside"); tbJudgeOps(out, A, B, nullptr, &none, &A, g_rand, g_near, 37u, "selftest: the ball put outside");
    std::printf("selftest: the ball put inside the box: %d wrong of %d told; put outside: %d wrong of %d told: %s%c", in.wrong, in.told, out.wrong, out.told, in.wrong > 0 && out.wrong > 0 ? "the referee sees both" : "THE REFEREE IS BLIND", 10);
    return in.wrong > 0 && out.wrong > 0 ? 0 : 1; }
#define PAIR(name, what, A, B, eu, en, edab, edba) pair(argc, argv, name, what, [&]() -> TbSolid { return A; }, [&]() -> TbSolid { return B; }, eu, en, edab, edba)
  // ---- (1) a whole ball inside a box (a face without edges that no curve runs through), TOUCHING it
  PAIR("ball-in-box", "the cube [-1, 1]^3 and a ball of radius 1/2 inside it, touching nothing", unit(), tbBall(v3(q(1, 7), q(1, 9), q(1, 11)), h), 8, vb, 8 - vb, 0);
  PAIR("ball-in-box-pole", "the cube and a ball of radius 1/2 round (0, 0, 1/2): it touches the face z = 1 from inside in its pole", unit(), tbBall(v3(q(0), q(0), h), h), 8, vb, 8 - vb, 0);
  PAIR("ball-in-box-equator", "the cube and a ball round (1/2, 0, 0): it touches the face x = 1 in a point of its equator where patches meet", unit(), tbBall(v3(h, q(0), q(0)), h), 8, vb, 8 - vb, 0);
  PAIR("ball-in-box-equator-y", "the cube and a ball round (0, 1/2, 0): it touches the face y = 1 in a point of its equator", unit(), tbBall(v3(q(0), h, q(0)), h), 8, vb, 8 - vb, 0);
  PAIR("ball-in-box-six", "the cube [-1/2, 1/2]^3 and the ball of radius 1/2 in it: it touches all six faces (poles and points of the equator)", box(q(-1, 2), q(-1, 2), q(-1, 2), h, h, h), ball(), 1, vb, 1 - vb, 0);
  { const V3 U = v3(q(6), q(-4), q(0)), V = v3(q(6), q(0), q(-2)), W = v3(q(2), q(3), q(6)), o = v3(q(-6), q(2), q(-3));  // (U x V = (8, 12, 24): the top is a plane with the normal (2, 3, 6))
    const V3 c = o + (U + V) * h + W - v3(q(2, 7), q(3, 7), q(6, 7));
    PAIR("ball-in-block-general", "a slanted block and a ball of radius 1 inside it that touches its top (normal (2, 3, 6)) in a point inside a patch", tbBlock(o, U, V, W), tbBall(c, q(1)), 196, vball(1), 196 - vball(1), 0);
    PAIR("ball-on-block-general", "the same block and a ball of radius 1 OUTSIDE it that touches its top in a point inside a patch", tbBlock(o, U, V, W), tbBall(c + v3(q(4, 7), q(6, 7), q(12, 7)), q(1)), 196 + vball(1), 0, 196, vball(1)); }
  PAIR("ball-on-box-pole", "a box up to z = -1/2 and the ball: they touch from outside in the pole", box(q(-2), q(-2), q(-2), q(2), q(2), q(-1, 2)), ball(), 24 + vb, 0, 24, vb);
  PAIR("ball-on-box-equator", "a box from x = 1/2 and the ball: they touch from outside in a point of the equator", box(h, q(-2), q(-2), q(2), q(2), q(2)), ball(), 24 + vb, 0, 24, vb);
  PAIR("ball-edge", "the ball of radius 1 and a box [3/5, 2] x [4/5, 2] x [-1, 1]: its edge touches the ball in (3/5, 4/5, 0), on the equator", tbBall(O0, q(1)), box(q(3, 5), q(4, 5), q(-1), q(2), q(2), q(1)), vball(1) + 1.4 * 1.2 * 2, 0, vball(1), 1.4 * 1.2 * 2);
  PAIR("ball-edge-high", "the same, the box from z = 1/3: the edge touches the ball in its end's neighbourhood, not on the equator... (3/5, 4/5, 0) is below the box: apart", tbBall(O0, q(1)), box(q(3, 5), q(4, 5), q(1, 3), q(2), q(2), q(1)), -1, 0, vball(1), -1);
  PAIR("box-in-ball-vertices", "the ball of radius 1 and the box of half sides 2/7, 3/7, 6/7: its eight vertices are on the sphere", tbBall(O0, q(1)), box(q(-2, 7), q(-3, 7), q(-6, 7), q(2, 7), q(3, 7), q(6, 7)), vball(1), 8 * 36.0 / 343, vball(1) - 8 * 36.0 / 343, 0);
  PAIR("box-in-ball", "the ball of radius 1 and a box inside it, touching nothing", tbBall(O0, q(1)), box(q(-2, 7), q(-3, 7), q(-5, 7), q(2, 7), q(3, 7), q(5, 7)), vball(1), 8 * 30.0 / 343, vball(1) - 8 * 30.0 / 343, 0);
  // ---- (2) edges none of which is cut, ON the other solid's surface
  PAIR("box-in-cylinder-edges", "a cylinder of radius 1 (z from -1 to 1) and a box of half sides 3/5, 4/5, 1/2: its four upright edges lie in the tube", tbCylinder(O0, 2, q(1), q(-1), q(1)), box(q(-3, 5), q(-4, 5), q(-1, 2), q(3, 5), q(4, 5), h), 2 * PI, 0.96, 2 * PI - 0.96, 0);
  PAIR("cylinder-in-ball-rims", "the ball of radius 1 and a cylinder of radius 3/5 from z = -4/5 to 4/5: its two rims lie on the sphere", tbBall(O0, q(1)), tbCylinder(O0, 2, q(3, 5), q(-4, 5), q(4, 5)), vball(1), PI * 0.36 * 1.6, vball(1) - PI * 0.36 * 1.6, 0);
  PAIR("cylinder-in-ball", "the ball of radius 1 and a cylinder of radius 1/2 from z = -1/2 to 1/2 inside it", tbBall(O0, q(1)), tbCylinder(O0, 2, h, q(-1, 2), h), vball(1), PI * 0.25, vball(1) - PI * 0.25, 0);
  PAIR("ball-in-cylinder-tube", "a cylinder of radius 1/2 (z from -1 to 1) and the ball of radius 1/2: the sphere touches the tube along its equator, a side of patches", tbCylinder(O0, 2, h, q(-1), q(1)), ball(), PI / 2, vb, PI / 2 - vb, 0);
  PAIR("ball-in-cylinder-caps", "a cylinder of radius 1 (z from -1/2 to 1/2) and the ball: it touches the two caps in its poles", tbCylinder(O0, 2, q(1), q(-1, 2), h), ball(), PI, vb, PI - vb, 0);
  PAIR("ball-in-cylinder-all", "a cylinder of radius 1/2 from z = -1/2 to 1/2 and the ball: it touches the caps and the tube", tbCylinder(O0, 2, h, q(-1, 2), h), ball(), PI / 4, vb, PI / 4 - vb, 0);
  // ---- (3) two whole solids without edges
  PAIR("ball-in-ball", "the ball of radius 1 and a ball of radius 1/2 inside it", tbBall(O0, q(1)), tbBall(v3(q(1, 7), q(1, 9), q(1, 11)), h), vball(1), vb, vball(1) - vb, 0);
  PAIR("ball-in-ball-concentric", "two balls round one centre, radii 1 and 1/2 (the same patches, scaled)", tbBall(O0, q(1)), ball(), vball(1), vb, vball(1) - vb, 0);
  PAIR("ball-in-ball-pole", "the ball of radius 1 and a ball of radius 1/2 round (0, 0, 1/2): they touch from inside in the pole of both", tbBall(O0, q(1)), tbBall(v3(q(0), q(0), h), h), vball(1), vb, vball(1) - vb, 0);
  PAIR("ball-in-ball-equator", "the same round (1/2, 0, 0): they touch in a point of both equators", tbBall(O0, q(1)), tbBall(v3(h, q(0), q(0)), h), vball(1), vb, vball(1) - vb, 0);
  PAIR("ball-in-ball-general", "the same round (1/7, 3/14, 3/7): they touch in (2/7, 3/7, 6/7), inside patches", tbBall(O0, q(1)), tbBall(v3(q(1, 7), q(3, 14), q(3, 7)), h), vball(1), vb, vball(1) - vb, 0);
  PAIR("ball-on-ball-pole", "the ball of radius 1 and a ball of radius 1/2 round (0, 0, 3/2): they touch from outside in their poles", tbBall(O0, q(1)), tbBall(v3(q(0), q(0), q(3, 2)), h), vball(1) + vb, 0, vball(1), vb);
  PAIR("ellipsoid-in-ball-equator", "the ball of radius 1/2 and an ellipsoid of half axes 1/2, 1/2, 1/4: they touch along the equator of both (a side of patches of both)", ball(), tbEllipsoid(O0, h, q(1, 4)), vb, vb / 2, vb / 2, 0);
  PAIR("ball-in-ellipsoid-equator", "an ellipsoid of half axes 1/2, 1/2, 1 and the ball of radius 1/2: they touch along the equator", tbEllipsoid(O0, h, q(1)), ball(), 2 * vb, vb, vb, 0);
  PAIR("ellipsoid-in-ball-poles", "the ball of radius 1 and an ellipsoid of half axes 1/2, 1/2, 1: they touch in the two poles", tbBall(O0, q(1)), tbEllipsoid(O0, h, q(1)), vball(1), 2 * vb, vball(1) - 2 * vb, 0);
  PAIR("ellipsoid-in-ball-moved", "the ball of radius 1 and an ellipsoid of half axes 1/2, 1/2, 1/4 round (1/4, 0, 0): it touches... nothing (inside)", tbBall(O0, q(1)), tbEllipsoid(v3(q(1, 4), q(0), q(0)), h, q(1, 4)), vball(1), vb / 2, vball(1) - vb / 2, 0);
  // ---- (4) the torus (R 1, r 1/4)
  PAIR("ball-in-hole", "the torus and the ball of radius 1/2 in its hole: apart, though neither box is outside the other", ring(), ball(), vr + vb, 0, vr, vb);
  PAIR("ball-in-hole-touch", "the torus and a ball of radius 3/4: it touches the torus along its inner circle (a side of patches of both)", ring(), tbBall(O0, q(3, 4)), vr + vball(0.75), 0, vr, vball(0.75));
  PAIR("torus-in-ball", "a ball of radius 2 and the torus inside it", tbBall(O0, q(2)), ring(), vball(2), vr, vball(2) - vr, 0);
  PAIR("torus-in-ball-touch", "a ball of radius 5/4 and the torus: it touches the sphere along its outer circle", tbBall(O0, q(5, 4)), ring(), vball(1.25), vr, vball(1.25) - vr, 0);
  PAIR("torus-in-box", "a box and the torus inside it", box(q(-2), q(-2), q(-1), q(2), q(2), q(1)), ring(), 32, vr, 32 - vr, 0);
  PAIR("torus-in-box-top", "a box up to z = 1/4 and the torus inside it: it touches the top along its upper circle (a side of patches)", box(q(-2), q(-2), q(-1), q(2), q(2), q(1, 4)), ring(), 20, vr, 20 - vr, 0);
  PAIR("torus-on-box", "a box up to z = -1/4 and the torus: it lies on the box, touching along its lower circle", box(q(-2), q(-2), q(-1), q(2), q(2), q(-1, 4)), ring(), 12 + vr, 0, 12, vr);
  PAIR("torus-box-side", "a box from x = 5/4 and the torus: they touch in the point (5/4, 0, 0)", box(q(5, 4), q(-2), q(-1), q(2), q(2), q(1)), ring(), 6 + vr, 0, 6, vr);
  PAIR("cylinder-in-hole", "the torus and a cylinder of radius 1/2 through its hole: apart", ring(), tbCylinder(O0, 2, h, q(-1), q(1)), vr + PI / 2, 0, vr, PI / 2);
  PAIR("cylinder-in-hole-touch", "the torus and a cylinder of radius 3/4 through its hole: the tube touches the torus along its inner circle", ring(), tbCylinder(O0, 2, q(3, 4), q(-1), q(1)), vr + PI * 9 / 8, 0, vr, PI * 9 / 8);
  PAIR("tori-linked", "the torus and a second one round the line through (1, 0, 0) along y: linked, apart", ring(), tbTorus(v3(q(1), q(0), q(0)), 1, q(1), q(1, 4)), 2 * vr, 0, vr, vr);
  PAIR("torus-in-torus", "a torus (R 1, r 1/2) and the torus (R 1, r 1/4) inside its tube: the same core circle", tbTorus(O0, 2, q(1), h), ring(), 4 * vr, vr, 3 * vr, 0);
  // ---- (5) a hollow: a cube with a round hollow of radius 1/2 (two shells; the inner one a face without edges)
  { const double vh = 8 - vb;
    PAIR("hollow-small-ball", "the hollow cube and a ball of radius 1/4 in the hollow, touching nothing", hollow(), tbBall(v3(q(1, 16), q(1, 18), q(1, 20)), q(1, 4)), vh + vball(0.25), 0, vh, vball(0.25));
    PAIR("hollow-concentric-ball", "the hollow cube and a ball of radius 1/4 round the same centre as the hollow", hollow(), tbBall(O0, q(1, 4)), vh + vball(0.25), 0, vh, vball(0.25));
    PAIR("hollow-touching-ball", "the hollow cube and a ball of radius 1/4 round (0, 0, 1/4): it touches the wall of the hollow in the pole", hollow(), tbBall(v3(q(0), q(0), q(1, 4)), q(1, 4)), vh + vball(0.25), 0, vh, vball(0.25));
    PAIR("hollow-same-ball", "the hollow cube and the ball that fills the hollow exactly (the same sphere)", hollow(), ball(), 8, 0, vh, vb);
    PAIR("hollow-larger-ball", "the hollow cube and a ball of radius 3/4 round the same centre: it covers the hollow", hollow(), tbBall(O0, q(3, 4)), 8, vball(0.75) - vb, 8 - vball(0.75), vb);
    PAIR("hollow-larger-ball-moved", "the hollow cube and a ball of radius 3/4 round (1/8, 1/9, 1/10): it covers the hollow", hollow(), tbBall(v3(q(1, 8), q(1, 9), q(1, 10)), q(3, 4)), 8, vball(0.75) - vb, 8 - vball(0.75), vb);
    PAIR("hollow-small-box", "the hollow cube and a small box in the hollow", hollow(), box(q(-1, 8), q(-1, 9), q(-1, 10), q(1, 8), q(1, 9), q(1, 10)), -1, 0, vh, -1);
    PAIR("hollow-box-vertices", "the hollow cube and a box of half sides 1/7, 3/14, 3/7 in the hollow: its vertices are on the wall", hollow(), box(q(-1, 7), q(-3, 14), q(-3, 7), q(1, 7), q(3, 14), q(3, 7)), vh + 8 * 9.0 / 686, 0, vh, 8 * 9.0 / 686);
    PAIR("hollow-crossing-ball", "the hollow cube and a ball of radius 1/2 round (1/2, 0, 0): it crosses the wall of the hollow and nothing else", hollow(), tbBall(v3(h, q(0), q(0)), h), -1, -1, -1, -1);
    PAIR("hollow-big-box", "the hollow cube and a box that holds it", hollow(), box(q(-2), q(-2), q(-2), q(2), q(2), q(2)), 64, vh, 0, 64 - vh);
    PAIR("hollow-in-ball", "the hollow cube and a ball of radius 2 that holds it", hollow(), tbBall(O0, q(2)), vball(2), vh, 0, vball(2) - vh); }
  // ---- (6) faces in one plane, or on one surface, and a whole solid besides (tb_flush.hpp)
  { auto halfBall = [&] { return tbBoolean(box(q(-2), q(-2), q(-1), q(2), q(2), q(0)), tbBall(O0, h), Op::Intersection); };  // the half z < 0 of the ball
    PAIR("half-ball-in-box", "half a ball (z < 0) and a box up to z = 0 that holds it: the flat face of the half in the top of the box", box(q(-1), q(-1), q(-1), q(1), q(1), q(0)), halfBall(), 4, vb / 2, 4 - vb / 2, 0);
    PAIR("half-ball-under-box", "half a ball (z < 0) and a box from z = 0: the flat face of the half in the bottom of the box, from outside", box(q(-1), q(-1), q(0), q(1), q(1), q(1)), halfBall(), 4 + vb / 2, 0, 4, vb / 2);
    PAIR("half-ball-in-ball", "the ball and its half: the same sphere, one inside the other", ball(), halfBall(), vb, vb / 2, vb / 2, 0);
    PAIR("half-ball-in-hollow", "the hollow cube and half a ball that fills half the hollow", hollow(), halfBall(), 8 - vb / 2, 0, 8 - vb, vb / 2); }
  { auto two = [&](const V3& c) { return tbBoolean(tbBall(c, h), box(q(2), q(-2), q(-1), q(3), q(2), q(1)), Op::Union); };  // a ball and a box: two parts
    auto big = [] { return box(q(-2), q(-2), q(-1), q(2), q(2), q(1)); };
    PAIR("flush-ball-inside", "a box and a solid of two parts: a box beside it (a face in common) and a ball inside the first", big(), two(v3(q(1, 7), q(1, 9), q(1, 11))), 40, vb, 32 - vb, 8);
    PAIR("flush-ball-inside-touch", "the same, the ball round (0, 0, 1/2): it touches the top of the first box from inside", big(), two(v3(q(0), q(0), h)), 40, vb, 32 - vb, 8);
    PAIR("flush-ball-outside", "the same, the ball round (0, 0, 3): outside both", big(), two(v3(q(0), q(0), q(3))), 40 + vb, 0, 32, 8 + vb);
    PAIR("flush-ball-outside-touch", "the same, the ball round (0, 0, 3/2): it touches the top of the first box from outside", big(), two(v3(q(0), q(0), q(3, 2))), 40 + vb, 0, 32, 8 + vb);
    PAIR("flush-ball-in-second", "a box [1, 4] x [-2, 2] x [-1, 1] (it holds the box of the two parts, faces in common) and the two parts, the ball outside it", box(q(1), q(-2), q(-1), q(4), q(2), q(1)), two(O0), 24 + vb, 8, 16, vb); }
  PAIR("cylinder-in-box-flush", "the cube and a cylinder of radius 1 from z = -1 to 0: its cap in the bottom of the cube, its tube touching four faces along lines", unit(), tbCylinder(O0, 2, q(1), q(-1), q(0)), 8, PI, 8 - PI, 0);
  PAIR("cylinder-in-box-caps", "the cube and a cylinder of radius 1/2 from z = -1 to 1: both caps in faces of the cube", unit(), tbCylinder(O0, 2, h, q(-1), q(1)), 8, PI / 2, 8 - PI / 2, 0);
  PAIR("cylinder-in-cylinder-same", "a cylinder of radius 1/2 from z = -1 to 1 and one of the same radius from -1/2 to 1/2: the same tube, one inside the other", tbCylinder(O0, 2, h, q(-1), q(1)), tbCylinder(O0, 2, h, q(-1, 2), h), PI / 2, PI / 4, PI / 4, 0);
  PAIR("box-in-box-face", "the cube and a box inside it with one face in a face of the cube", unit(), box(q(-1, 2), q(-1, 3), q(-1), q(1, 2), q(1, 3), q(0)), 8, 2.0 / 3, 8 - 2.0 / 3, 0);
  PAIR("box-in-box-three", "the cube and a box inside it in a corner: three faces in common", unit(), box(q(-1), q(-1), q(-1), q(0), q(1, 3), q(1, 2)), 8, 2.0, 6, 0);
  // ---- (8) the surfaces cross, the faces do not: a closed curve of the two surfaces OUTSIDE a face (in a hole of it, or
  //      on the part of the surface beyond its edges). Put inside the face by mistake it is an edge of the result; left
  //      out rightly, the whole face without edges is decided by its one point.
  { auto plate = [&] { return tbBoolean(box(q(-2), q(-2), q(-1, 2), q(2), q(2), h), tbCylinder(O0, 2, q(1), q(-1), q(1)), Op::Difference); }; const double vp = 16 - PI;  // a plate with a hole of radius 1
    PAIR("hole-ball-in-mouth", "a plate with a hole and a ball of radius 1/2 round (0, 0, 1/2), in the mouth of the hole: the sphere crosses the plane of the top inside the hole", plate(), tbBall(v3(q(0), q(0), h), h), vp + vb, 0, vp, vb);
    PAIR("hole-ball-in-hole", "the plate and a ball of radius 3/8 in the middle of the hole", plate(), tbBall(O0, q(3, 8)), vp + vball(0.375), 0, vp, vball(0.375));
    PAIR("hole-ball-around", "the plate and a ball of radius 3/2 round (0, 0, 1/2): the sphere crosses the two planes round the hole, and the tube of the hole only beyond its rims", plate(), tbBall(v3(q(0), q(0), h), q(3, 2)), vp + vball(1.5) - PI * 11 / 12, PI * 11 / 12, vp - PI * 11 / 12, vball(1.5) - PI * 11 / 12);
    PAIR("hole-ball-in-material", "the plate and a ball of radius 1/4 round (3/2, 0, 0), inside the material", plate(), tbBall(v3(q(3, 2), q(0), q(0)), q(1, 4)), vp, vball(0.25), vp - vball(0.25), 0);
    PAIR("hole-cylinder-through", "the plate and a cylinder of radius 1/2 through the hole, touching nothing", plate(), tbCylinder(O0, 2, h, q(-2), q(2), 3), vp + PI, 0, vp, PI); }
  PAIR("cylinder-ball-beyond-rim", "a cylinder of radius 1 from z = 0 to 2 and a ball of radius 1/2 round (9/10, 0, 13/5): the sphere crosses the tube's surface beyond the rim, not the cylinder", tbCylinder(O0, 2, q(1), q(0), q(2)), tbBall(v3(q(9, 10), q(0), q(13, 5)), h), 2 * PI + vb, 0, 2 * PI, vb);
  { const double vf = PI / 12 * 7;  // the frustum: radius = height / 2, from the height 1 to 2
    PAIR("frustum-ball-beyond-rim", "a frustum and a ball of radius 3/10 round (5/4, 0, 5/2): the sphere crosses the cone beyond the upper rim", tbFrustum(O0, 2, h, q(1), q(2)), tbBall(v3(q(5, 4), q(0), q(5, 2)), q(3, 10)), vf + vball(0.3), 0, vf, vball(0.3));
    PAIR("frustum-ball-at-tip", "the frustum and a ball of radius 1/2 round the tip of its cone (below the frustum)", tbFrustum(O0, 2, h, q(1), q(2)), tbBall(O0, h), vf + vb, 0, vf, vb);
    PAIR("frustum-ball-near-tip", "the frustum and a ball of radius 1/4 round (1/8, 0, 1/2): the sphere crosses the cone below the frustum, away from the axis", tbFrustum(O0, 2, h, q(1), q(2)), tbBall(v3(q(1, 8), q(0), h), q(1, 4)), vf + vball(0.25), 0, vf, vball(0.25)); }
  { auto zone = [&] { return tbBoolean(tbBall(O0, q(1)), box(q(-2), q(-2), q(-1, 2), q(2), q(2), h), Op::Intersection); }; const double vz = 11 * PI / 12;  // the ball of radius 1 between z = -1/2 and 1/2
    PAIR("zone-ball-at-pole", "a zone of the ball of radius 1 and a ball of radius 2/5 round (0, 0, 11/10): the spheres cross in a circle round the pole, beyond the zone", zone(), tbBall(v3(q(0), q(0), q(11, 10)), q(2, 5)), vz + vball(0.4), 0, vz, vball(0.4));
    PAIR("zone-ball-over-pole", "the zone and a ball of radius 2/5 round (1/10, 1/10, 11/10): the circle goes round the pole, not centred on it", zone(), tbBall(v3(q(1, 10), q(1, 10), q(11, 10)), q(2, 5)), vz + vball(0.4), 0, vz, vball(0.4));
    PAIR("zone-ball-beside-pole", "the zone and a ball of radius 1/5 round (3/5, 0, 9/10): the circle is beyond the zone, away from the pole, across a side of patches", zone(), tbBall(v3(q(3, 5), q(0), q(9, 10)), q(1, 5)), vz + vball(0.2), 0, vz, vball(0.2)); }
  { auto dimple = [&] { return tbBoolean(box(q(-1), q(-1), q(-1), q(1), q(1), q(0)), tbBall(O0, h), Op::Difference); }; const double vd = 4 - vb / 2;  // a box with a round dimple in its top
    PAIR("dimple-ball-in", "a box with a dimple of radius 1/2 in its top and a ball of radius 1/4 round the same centre: the sphere crosses the plane of the top inside the dimple", dimple(), tbBall(O0, q(1, 4)), vd + vball(0.25), 0, vd, vball(0.25));
    PAIR("dimple-ball-under", "the box with the dimple and a ball of radius 1/8 round (0, 0, -3/16): in the dimple, below the plane of the top", dimple(), tbBall(v3(q(0), q(0), q(-3, 16)), q(1, 8)), vd + vball(0.125), 0, vd, vball(0.125));
    PAIR("dimple-ball-over", "the box with the dimple and a ball of radius 3/4 round the same centre: it covers the dimple", dimple(), tbBall(O0, q(3, 4)), vd + vball(0.75) - (vball(0.75) - vb) / 2, (vball(0.75) - vb) / 2, vd - (vball(0.75) - vb) / 2, vball(0.75) - (vball(0.75) - vb) / 2);
    PAIR("dimple-ball-same", "the box with the dimple and the ball of the dimple (the same sphere)", dimple(), ball(), 4 + vb / 2, 0, vd, vb); }
  { auto halfBall = [&] { return tbBoolean(box(q(-2), q(-2), q(-1), q(2), q(2), q(0)), tbBall(O0, h), Op::Intersection); };
    PAIR("half-ball-ball-above", "half a ball (z < 0) and a ball of radius 1/4 round (0, 0, 1/2): the spheres cross round the pole that the half does not have", halfBall(), tbBall(v3(q(0), q(0), h), q(1, 4)), vb / 2 + vball(0.25), 0, vb / 2, vball(0.25)); }
  // ---- (9) the same sphere on other patches (the poles on another line)
  PAIR("ball-same-other-axis", "the ball and the same ball with its poles on the x axis: one solid twice, on different patches", ball(), tbBallX(O0, h), vb, vb, 0, 0);
  PAIR("ball-in-ball-other-axis", "the ball of radius 1 and a ball of radius 1/2 round the same centre with its poles on the x axis", tbBall(O0, q(1)), tbBallX(O0, h), vball(1), vb, vball(1) - vb, 0);
  PAIR("hollow-same-ball-other-axis", "the hollow cube and the ball that fills the hollow, with its poles on the x axis", hollow(), tbBallX(O0, h), 8, 0, 8 - vb, vb);
  PAIR("ball-other-axis-in-box-touch", "the cube and a ball with its poles on the x axis round (0, 0, 1/2): it touches the top in a point of its equator", unit(), tbBallX(v3(q(0), q(0), h), h), 8, vb, 8 - vb, 0);
  PAIR("ball-other-axis-crossing", "the ball of radius 1/2 and a ball of radius 1/2 round (0, 0, 1/2) with its poles along x: a lens (the two spheres on different patches)", ball(), tbBallX(v3(q(0), q(0), h), h), 2 * vb - PI * 5 / 96, PI * 5 / 96, vb - PI * 5 / 96, vb - PI * 5 / 96);
  // ---- (11) ONE surface of both solids on DIFFERENT patches (the same torus, the same ellipsoid, turned about its axis):
  //      the two surfaces have no curve in common - they are one surface -, and a whole face without edges is then
  //      decided by a point of it, which may lie where the other solid has no face on that surface.
  { const V3 e1 = v3(q(3, 5), q(4, 5), q(0)); const Q a = q(3, 4), cz = q(5, 4); const double ve = 4 * PI / 3 * 0.75 * 0.75 * 1.25;
    auto ringT = [&] { return tbTorusDir(O0, q(1), q(1, 4), e1); };
    auto partRing = [&] { return tbBoolean(ring(), box(q(1, 8), q(-2), q(-1), q(2), q(2), q(1)), Op::Intersection); };  // the part x > 1/8 of the torus
    auto partRingSmall = [&] { return tbBoolean(ring(), box(q(-2), q(-2), q(-1), q(-7, 8), q(2), q(1)), Op::Intersection); };  // the part x < -7/8 of the torus
    auto egg = [&] { return tbEllipsoid(O0, a, cz); }; auto eggT = [&] { return tbEllipsoidDir(O0, a, cz, e1); };
    auto partEgg = [&] { return tbBoolean(egg(), box(q(-2), q(-2), q(1, 8), q(2), q(2), q(2)), Op::Intersection); };   // the part z > 1/8 of the ellipsoid
    auto partEggSide = [&] { return tbBoolean(egg(), box(q(1, 8), q(-2), q(-2), q(2), q(2), q(2)), Op::Intersection); };  // the part x > 1/8
    PAIR("same-torus-turned", "the torus and the same torus on patches turned about the axis: one solid twice", ring(), ringT(), vr, vr, 0, 0);
    PAIR("part-torus-torus", "the part x > 1/8 of the torus and the whole torus (the same patches)", partRing(), ring(), vr, -1, 0, -1);
    PAIR("part-torus-torus-turned", "the part x > 1/8 of the torus and the whole torus on turned patches", partRing(), ringT(), vr, -1, 0, -1);
    PAIR("small-part-torus-torus-turned", "the part x < -7/8 of the torus and the whole torus on turned patches", partRingSmall(), ringT(), vr, -1, 0, -1);
    PAIR("same-ellipsoid-turned", "an ellipsoid (3/4, 3/4, 5/4) and the same on patches turned about the axis", egg(), eggT(), ve, ve, 0, 0);
    PAIR("part-ellipsoid-ellipsoid", "the part z > 1/8 of the ellipsoid and the whole ellipsoid (the same patches)", partEgg(), egg(), ve, -1, 0, -1);
    PAIR("part-ellipsoid-ellipsoid-turned", "the part z > 1/8 of the ellipsoid and the whole ellipsoid on turned patches", partEgg(), eggT(), ve, -1, 0, -1);
    PAIR("side-ellipsoid-ellipsoid-turned", "the part x > 1/8 of the ellipsoid and the whole ellipsoid on turned patches", partEggSide(), eggT(), ve, -1, 0, -1);
    PAIR("part-ball-ball-other-axis", "the part z > 1/8 of the ball of radius 1 and the whole ball with its poles on the x axis", tbBoolean(tbBall(O0, q(1)), box(q(-2), q(-2), q(1, 8), q(2), q(2), q(2)), Op::Intersection), tbBallX(O0, q(1)), vball(1), -1, 0, -1);
    PAIR("part-ellipsoid-part-turned", "the part z > 1/8 of the ellipsoid and the part x > 1/8 of the same ellipsoid on turned patches", partEgg(), tbBoolean(eggT(), box(q(1, 8), q(-2), q(-2), q(2), q(2), q(2)), Op::Intersection), -1, -1, -1, -1); }
  // ---- (10) random placements of a whole ball, box, cylinder or torus against solids for which the kernel has no other
  //      engine as a referee (two shells, a hole, a dimple, a zone, a torus, an ellipsoid, two parts): points and the identities
  for (int k = 0; k < 64; ++k) { char nm[32], what[200]; std::snprintf(nm, sizeof nm, "rand-%03d", k); std::mt19937 rng(37000u + (unsigned)k); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    const int ka = k % 8, kb = ri(0, 3), ax = ri(0, 2); const V3 c = v3(q(ri(-110, 110), 101), q(ri(-110, 110), 103), q(ri(-90, 90), 107)); const Q r = q(ri(20, 95), 97), R = q(ri(45, 95), 89), a1 = q(ri(15, 90), 83), a2 = q(ri(15, 90), 79), a3 = q(ri(15, 90), 73);
    static const char* const na[8] = {"the hollow cube", "a plate with a hole", "a box with a dimple", "a zone of a ball", "half a ball", "the torus", "an ellipsoid", "a ball and a box (two parts)"}; static const char* const nb[4] = {"ball", "box", "cylinder", "torus"};
    std::snprintf(what, sizeof what, "%s and a %s at (%.3f, %.3f, %.3f)", na[ka], nb[kb], c[0].toDouble(), c[1].toDouble(), c[2].toDouble());
    auto mkA = [&]() -> TbSolid { switch (ka) {
      case 0: return hollow();
      case 1: return tbBoolean(box(q(-2), q(-2), q(-1, 2), q(2), q(2), h), tbCylinder(O0, 2, q(1), q(-1), q(1)), Op::Difference);
      case 2: return tbBoolean(box(q(-1), q(-1), q(-1), q(1), q(1), q(0)), tbBall(O0, h), Op::Difference);
      case 3: return tbBoolean(tbBall(O0, q(1)), box(q(-2), q(-2), q(-1, 2), q(2), q(2), h), Op::Intersection);
      case 4: return tbBoolean(box(q(-2), q(-2), q(-1), q(2), q(2), q(1, 9)), tbBall(O0, q(1)), Op::Intersection);
      case 5: return ring();
      case 6: return tbEllipsoid(O0, q(3, 4), q(5, 4));
      default: return tbBoolean(tbBall(O0, h), box(q(1), q(-1), q(-1), q(2), q(1), q(1)), Op::Union); } };
    auto mkB = [&]() -> TbSolid { switch (kb) {
      case 0: return tbBall(c, r);
      case 1: return box(c[0] - a1, c[1] - a2, c[2] - a3, c[0] + a1, c[1] + a2, c[2] + a3);
      case 2: return tbCylinder(c, ax, r * q(2, 3), q(0) - a1, a2, k);
      default: return tbTorus(c, ax, R, R * q(ri(15, 45), 100)); } };
    pair(argc, argv, nm, what, mkA, mkB, -1, -1, -1, -1); }
  // ---- (13) almost touching: a gap or an overlap of 2^-k. With the overlap there must be an edge (a small circle); with
  //      the gap none. The volumes cannot tell (the cap is far below the accuracy) and neither can the points: read the
  //      numbers of faces and edges that are printed.
  for (int k = 10; k <= 40; k += 10) for (int sgn = -1; sgn <= 1; sgn += 2) { const Q e = q(sgn) / q(1LL << k); char nm[64], what[200]; const char* const w = sgn > 0 ? "over" : "gap";
    const double ed = e.toDouble(), cap = sgn > 0 ? PI * ed * ed * (1.5 - ed) / 3 : 0, no = sgn > 0 ? -1 : 0;  // the cap of the ball beyond the plane; `no`: no formula with the overlap
    std::snprintf(nm, sizeof nm, "near-ball-box-pole-%s-%d", w, k); std::snprintf(what, sizeof what, "the cube and the ball round (0, 0, 1/2 %c 2^-%d): its pole %s the top", sgn > 0 ? '+' : '-', k, sgn > 0 ? "through" : "under");
    PAIR(nm, what, unit(), tbBall(v3(q(0), q(0), h + e), h), 8 + cap, vb - cap, 8 - vb + cap, cap);
    std::snprintf(nm, sizeof nm, "near-ball-box-equator-%s-%d", w, k); std::snprintf(what, sizeof what, "the cube and the ball round (1/2 %c 2^-%d, 0, 0): a point of its equator %s the side", sgn > 0 ? '+' : '-', k, sgn > 0 ? "through" : "inside");
    PAIR(nm, what, unit(), tbBall(v3(h + e, q(0), q(0)), h), 8 + cap, vb - cap, 8 - vb + cap, cap);
    std::snprintf(nm, sizeof nm, "near-ball-ball-%s-%d", w, k); std::snprintf(what, sizeof what, "the ball of radius 1 and the ball of radius 1/2 round (1/7, 3/14, 3/7) (1 %c 2^-%d): %s", sgn > 0 ? '+' : '-', k, sgn > 0 ? "through the large sphere" : "inside it");
    PAIR(nm, what, tbBall(O0, q(1)), tbBall(v3(q(1, 7), q(3, 14), q(3, 7)) * (q(1) + e), h), no < 0 ? -1 : vball(1), no < 0 ? -1 : vb, no < 0 ? -1 : vball(1) - vb, no);
    std::snprintf(nm, sizeof nm, "near-torus-box-%s-%d", w, k); std::snprintf(what, sizeof what, "a box up to z = 1/4 %c 2^-%d and the torus: its upper circle %s the top", sgn > 0 ? '-' : '+', k, sgn > 0 ? "through" : "under");
    PAIR(nm, what, box(q(-2), q(-2), q(-1), q(2), q(2), q(1, 4) - e), ring(), no < 0 ? -1 : 16 * (1.25 - ed), no < 0 ? -1 : vr, no < 0 ? -1 : 16 * (1.25 - ed) - vr, no); }
  // ---- (12) random planes through solids with faces without edges, holes, two shells, two parts (tbCut): points, and the two volumes add up
  for (int k = 0; k < 64; ++k) { char nm[32], what[200]; std::snprintf(nm, sizeof nm, "randcut-%03d", k); std::mt19937 rng(37500u + (unsigned)k); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    const int ka = k % 8, kind = ri(0, 2); const V3 n = kind == 0 ? v3(q(ri(-9, 9)), q(ri(-9, 9)), q(ri(1, 9))) : kind == 1 ? (ri(0, 1) ? EZ : EX) : v3(q(ri(-3, 3)), q(1), q(0)); const Q d = q(ri(-60, 60), 97) * q(kind == 0 ? 6 : 1);
    static const char* const na[8] = {"the hollow cube", "a plate with a hole", "a box with a dimple", "a zone of a ball", "the ball of radius 1/2 in a ball of radius 1 taken away (a shell)", "the torus", "an ellipsoid", "a ball and a box (two parts)"};
    std::snprintf(what, sizeof what, "%s cut by the plane (%.0f, %.0f, %.0f) . x = %.4f", na[ka], n[0].toDouble(), n[1].toDouble(), n[2].toDouble(), d.toDouble());
    cutOf(argc, argv, nm, what, [&]() -> TbSolid { switch (ka) {
      case 0: return hollow();
      case 1: return tbBoolean(box(q(-2), q(-2), q(-1, 2), q(2), q(2), h), tbCylinder(O0, 2, q(1), q(-1), q(1)), Op::Difference);
      case 2: return tbBoolean(box(q(-1), q(-1), q(-1), q(1), q(1), q(0)), tbBall(O0, h), Op::Difference);
      case 3: return tbBoolean(tbBall(O0, q(1)), box(q(-2), q(-2), q(-1, 2), q(2), q(2), h), Op::Intersection);
      case 4: return tbBoolean(tbBall(O0, q(1)), tbBall(O0, h), Op::Difference);
      case 5: return ring();
      case 6: return tbEllipsoid(O0, q(3, 4), q(5, 4));
      default: return tbBoolean(tbBall(O0, h), box(q(1), q(-1), q(-1), q(2), q(1), q(1)), Op::Union); } }, n, d, -1, -1); }
  // ---- (7) the cut by a plane (tbCut)
  cutOf(argc, argv, "cut-ball-pole", "the ball cut by the plane z = 1/2 that touches it in the pole", ball, EZ, h, vb, 0);
  cutOf(argc, argv, "cut-ball-equator-point", "the ball cut by the plane x = 1/2 that touches it in a point of the equator", ball, EX, h, vb, 0);
  cutOf(argc, argv, "cut-ball-general", "the ball cut by the plane 2x + 3y + 6z = 7/2 that touches it in (1/7, 3/14, 3/7)", ball, v3(q(2), q(3), q(6)), q(7, 2), vb, 0);
  cutOf(argc, argv, "cut-ball-general-below", "the ball cut by the plane 2x + 3y + 6z = -7/2 that touches it from the other side", ball, v3(q(2), q(3), q(6)), q(-7, 2), 0, vb);
  cutOf(argc, argv, "cut-ball-miss", "the ball cut by the plane z = 3/4 that misses it", ball, EZ, q(3, 4), vb, 0);
  cutOf(argc, argv, "cut-torus-top", "the torus cut by the plane z = 1/4 that touches it along its upper circle", ring, EZ, q(1, 4), vr, 0);
  cutOf(argc, argv, "cut-torus-side", "the torus cut by the plane x = 5/4 that touches it in a point", ring, EX, q(5, 4), vr, 0);
  cutOf(argc, argv, "cut-torus-inner", "the torus cut by the plane x = 3/4 that touches its inner circle in a point and cuts it besides", ring, EX, q(3, 4), -1, -1);
  cutOf(argc, argv, "cut-torus-miss", "the torus cut by the plane z = 1 that misses it", ring, EZ, q(1), vr, 0);
  cutOf(argc, argv, "cut-torus-hole", "the torus cut by the plane x = 1/8 through its hole", ring, EX, q(1, 8), -1, -1);
  cutOf(argc, argv, "cut-cylinder-line", "a cylinder of radius 1/2 cut by the plane x = 1/2 that touches the tube along a line", [&] { return tbCylinder(O0, 2, h, q(-1), q(1)); }, EX, h, PI / 2, 0);
  cutOf(argc, argv, "cut-box-edge", "the cube [0, 1]^3 cut by the plane x + y = 0 through one of its edges", [] { return box(q(0), q(0), q(0), q(1), q(1), q(1)); }, v3(q(1), q(1), q(0)), q(0), 0, 1);
  cutOf(argc, argv, "cut-box-vertex", "the cube [0, 1]^3 cut by the plane x + y + z = 0 through one of its vertices", [] { return box(q(0), q(0), q(0), q(1), q(1), q(1)); }, v3(q(1), q(1), q(1)), q(0), 0, 1);
  cutOf(argc, argv, "cut-box-face", "the cube [0, 1]^3 cut by the plane z = 1 of one of its faces", [] { return box(q(0), q(0), q(0), q(1), q(1), q(1)); }, EZ, q(1), 1, 0);
  cutOf(argc, argv, "cut-hollow-miss", "the hollow cube cut by the plane z = 3/4 that misses the hollow", hollow, EZ, q(3, 4), 7 - vb, 1);
  cutOf(argc, argv, "cut-hollow-touch", "the hollow cube cut by the plane z = 1/2 that touches the hollow in its pole", hollow, EZ, h, 6 - vb, 2);
  cutOf(argc, argv, "cut-hollow-touch-general", "the hollow cube cut by the plane 2x + 3y + 6z = 7/2 that touches the hollow inside a patch", hollow, v3(q(2), q(3), q(6)), q(7, 2), -1, -1);
  cutOf(argc, argv, "cut-hollow-through", "the hollow cube cut by the plane z = 1/4 through the hollow", hollow, EZ, q(1, 4), -1, -1);
  cutOf(argc, argv, "cut-hollow-equator", "the hollow cube cut by the plane z = 0 through the equator of the hollow (a side of patches)", hollow, EZ, q(0), 4 - vb / 2, 4 - vb / 2);
  { auto two = [&] { return tbBoolean(tbBall(O0, h), box(q(2), q(-2), q(-1), q(3), q(2), q(1)), Op::Union); };
    cutOf(argc, argv, "cut-two-between", "a ball and a box (one solid of two parts) cut by the plane x = 1 between them", two, EX, q(1), vb, 8);
    cutOf(argc, argv, "cut-two-box", "the same cut by the plane x = 5/2 through the box only", two, EX, q(5, 2), vb + 4, 4);
    cutOf(argc, argv, "cut-two-touch", "the same cut by the plane x = 1/2 that touches the ball", two, EX, h, vb, 8);
    cutOf(argc, argv, "cut-two-face", "the same cut by the plane x = 2 of a face of the box", two, EX, q(2), vb, 8);
    cutOf(argc, argv, "cut-two-ball", "the same cut by the plane z = 1/4 through both", two, EZ, q(1, 4), -1, -1); }
  cutOf(argc, argv, "cut-ellipsoid-pole", "an ellipsoid (1/2, 1/2, 1) cut by the plane z = 1 that touches it in the pole", [&] { return tbEllipsoid(O0, h, q(1)); }, EZ, q(1), 2 * vb, 0);
  cutOf(argc, argv, "cut-ellipsoid-side", "the ellipsoid cut by the plane y = -1/2 that touches it in a point of the equator", [&] { return tbEllipsoid(O0, h, q(1)); }, EY, q(-1, 2), 0, 2 * vb);
  if (g_list) return 0;
  std::printf("right %d, WRONG %d, refused %d (of them internal errors: %d)%c", g_right, g_wrong, g_refused, g_internal, 10);
  for (const std::string& s : g_wrongNames) std::printf("  WRONG: %s%c", s.c_str(), 10);
  return g_wrong ? 1 : 0;
}
