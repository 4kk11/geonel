// tb_judge.hpp — a referee by POINTS for the Booleans and the cuts of B-reps of trimmed faces (tests and tools only).
//
// Why (docs/DECISIONS.md, 2026-12-20 "審判の洗い出し"): a result in which a whole solid, or a whole face without edges,
// is put on the wrong side of the other solid is a closed, right description (tbCheck passes) and it satisfies the
// identities |A u B| + |A n B| = |A| + |B| and |A - B| + |A n B| = |A|. Only a formula, another engine, or points see it.
//
// The referee knows nothing of the operation: the same rational point is asked of the two operands and of the result
// (tbPointInSolid), and the three answers must agree with the operation (a | b, a & b, a & !b). The points:
//   random   in the box of both solids (every second one in the box of the smaller solid: where the two meet)
//   near     just inside and just outside the faces of BOTH solids: a point of the display mesh (the middle of a
//            triangle; doubles, and it decides nothing) moved along the triangle's normal by +-diag/64 and +-diag/1024.
//            Where a face is put on the wrong side, or a piece of a face is kept that should not be, these points see it.
// A point that tbPointInSolid refuses for one of the solids (on the boundary, or too near to tell) is counted and left out.
//
//   TbJudge j; tbJudgeOps(j, A, B, &U, &N, &D, nRandom, nNear, seed, "name"); CHECK(j.wrong == 0);
//   TbJudge j; tbJudgeCut(j, T, n, d, parts, nRandom, nNear, seed, "name");   CHECK(j.wrong == 0);
// (a result that was refused: pass nullptr.)  TB_JUDGE_POINTS=<percent> in the environment scales every count (0: off).
#pragma once
#include "geonel/exact/tb_boolean.hpp"
#include "geonel/exact/tb_mesh.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>

namespace geonel::exact {

struct TbJudge {
  int asked = 0, told = 0, wrong = 0, refusedPts = 0, nearSites = 0, noMesh = 0; double sec = 0;
  void add(const TbJudge& o) { asked += o.asked; told += o.told; wrong += o.wrong; refusedPts += o.refusedPts; nearSites += o.nearSites; noMesh += o.noMesh; sec += o.sec; }
};
namespace tbj_detail {
inline double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
inline int scaled(int n) { static const int pc = [] { const char* e = std::getenv("TB_JUDGE_POINTS"); return e ? std::atoi(e) : 100; }(); return pc == 100 ? n : (int)(((long long)n * pc + 99) / 100); }
inline bool boxOf(const TbSolid& T, double lo[3], double hi[3]) { if (T.faces.empty()) return false; tb_detail::Ctx C(T); return tbb_detail::solidBox(C, lo, hi); }
// the points to ask
inline std::vector<V3> sites(TbJudge& j, const std::vector<const TbSolid*>& solids, int nRandom, int nNear, unsigned seed) {
  std::vector<V3> pts; std::mt19937 rng(seed);
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}, slo[3] = {0, 0, 0}, shi[3] = {0, 0, 0}, small = 1e300; bool any = false;
  for (const TbSolid* T : solids) { double l[3], h[3]; if (!T || !boxOf(*T, l, h)) continue; any = true;
    for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], l[k]); hi[k] = std::max(hi[k], h[k]); }
    const double sz = (h[0] - l[0]) * (h[1] - l[1]) * (h[2] - l[2]); if (sz < small) { small = sz; for (int k = 0; k < 3; ++k) { slo[k] = l[k]; shi[k] = h[k]; } } }
  if (!any) return pts;
  const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
  for (int k = 0; k < 3; ++k) { const double pad = 0.03125 * (hi[k] - lo[k]), sp = 0.03125 * (shi[k] - slo[k]); lo[k] -= pad; hi[k] += pad; slo[k] -= sp; shi[k] += sp; }
  for (int n = 0; n < nRandom; ++n) { const double* l = n % 2 ? slo : lo; const double* h = n % 2 ? shi : hi; Q c[3];
    for (int k = 0; k < 3; ++k) c[k] = Q::fromDouble(l[k]) + (Q::fromDouble(h[k]) - Q::fromDouble(l[k])) * Q(BigInt((long long)(rng() % 4095u) + 1), BigInt(4096));
    pts.push_back(V3(c[0], c[1], c[2])); }
  if (nNear <= 0) return pts;
  // (near the faces: the middles of triangles of the display mesh, face by face in turn so that every face gets its share)
  struct Site { double x[3], n[3]; }; std::vector<std::vector<Site>> byFace;
  for (const TbSolid* T : solids) { if (!T || T->faces.empty()) continue;
    try { const TbMesh M = tbMesh(*T, 4); std::vector<std::vector<Site>> of(T->faces.size());
      for (size_t t = 0; t + 2 < M.tri.size(); t += 3) { const double* p[3] = {&M.pos[(size_t)M.tri[t] * 3], &M.pos[(size_t)M.tri[t + 1] * 3], &M.pos[(size_t)M.tri[t + 2] * 3]};
        double u[3], v[3]; for (int k = 0; k < 3; ++k) { u[k] = p[1][k] - p[0][k]; v[k] = p[2][k] - p[0][k]; }
        Site s; s.n[0] = u[1] * v[2] - u[2] * v[1]; s.n[1] = u[2] * v[0] - u[0] * v[2]; s.n[2] = u[0] * v[1] - u[1] * v[0];
        const double len = std::sqrt(s.n[0] * s.n[0] + s.n[1] * s.n[1] + s.n[2] * s.n[2]); if (!(len > 1e-12 * diag * diag)) continue;
        for (int k = 0; k < 3; ++k) { s.n[k] /= len; s.x[k] = (p[0][k] + p[1][k] + p[2][k]) / 3; }
        const size_t f = (size_t)M.face[t / 3]; if (f < of.size()) of[f].push_back(s); }
      for (auto& v : of) if (!v.empty()) byFace.push_back(std::move(v)); }
    catch (const BoolError& e) { if (e.stage == "internal") throw; ++j.noMesh; } catch (const std::runtime_error&) { ++j.noMesh; } }
  if (byFace.empty()) return pts;
  for (int n = 0, f = 0; n < nNear; ++f) { const std::vector<Site>& v = byFace[(size_t)f % byFace.size()]; const Site& s = v[rng() % v.size()]; ++j.nearSites;
    const double eps = diag / ((n / 2) % 2 ? 1024.0 : 64.0);
    for (int side = -1; side <= 1 && n < nNear; side += 2, ++n) pts.push_back(V3(Q::fromDouble(s.x[0] + side * eps * s.n[0]), Q::fromDouble(s.x[1] + side * eps * s.n[1]), Q::fromDouble(s.x[2] + side * eps * s.n[2]))); }
  return pts;
}
inline int ask(const TbSolid& T, const V3& p) {  // 1 / 0, or -1: not told
  if (T.faces.empty()) return 0;
  try { return tbPointInSolid(T, p); } catch (const BoolError& e) { if (e.stage == "internal") throw; return -1; } catch (const std::runtime_error&) { return -1; }
}
}  // namespace tbj_detail

// The three results of A and B (nullptr: not solved) at nRandom + nNear points. j.wrong: the points where a result is not the operation.
inline void tbJudgeOps(TbJudge& j, const TbSolid& A, const TbSolid& B, const TbSolid* U, const TbSolid* N, const TbSolid* D, int nRandom, int nNear, unsigned seed, const char* what = "") {
  using namespace tbj_detail; nRandom = scaled(nRandom); nNear = scaled(nNear); if (nRandom + nNear <= 0 || (!U && !N && !D)) return;
  const double t0 = now(); const TbSolid* R[3] = {U, N, D}; static const char* const names[3] = {"union", "intersection", "difference"};
  for (const V3& p : sites(j, {&A, &B}, nRandom, nNear, seed)) {
    ++j.asked; const int a = ask(A, p), b = ask(B, p); if (a < 0 || b < 0) { ++j.refusedPts; continue; }
    const int want[3] = {a | b, a & b, a & (1 - b)}; bool told = false;
    for (int k = 0; k < 3; ++k) { if (!R[k]) continue; const int r = ask(*R[k], p); if (r < 0) continue; told = true;
      if (r != want[k]) { ++j.wrong; std::printf("    WRONG POINT %s, %s: (%.9g, %.9g, %.9g) is %s the result; in the first solid %d, in the second %d%c", what, names[k], p[0].toDouble(), p[1].toDouble(), p[2].toDouble(), r ? "in" : "not in", a, b, 10); } }
    if (told) ++j.told; else ++j.refusedPts;
  }
  j.sec += now() - t0;
}
inline void tbJudgeOp(TbJudge& j, const TbSolid& A, const TbSolid& B, const TbSolid& R, Op op, int nRandom, int nNear, unsigned seed, const char* what = "") {
  tbJudgeOps(j, A, B, op == Op::Union ? &R : nullptr, op == Op::Intersection ? &R : nullptr, op == Op::Difference ? &R : nullptr, nRandom, nNear, seed, what);
}
// The two parts of T cut by the plane n . x = d ([0]: n . x < d, [1]: n . x > d).
inline void tbJudgeCut(TbJudge& j, const TbSolid& T, const V3& n, const Q& d, const std::array<TbSolid, 2>& parts, int nRandom, int nNear, unsigned seed, const char* what = "") {
  using namespace tbj_detail; nRandom = scaled(nRandom); nNear = scaled(nNear); if (nRandom + nNear <= 0) return;
  const double t0 = now();
  for (const V3& p : sites(j, {&T, &parts[0], &parts[1]}, nRandom, nNear, seed)) {
    ++j.asked; const int side = (dot(n, p) - d).sign(); const int a = side == 0 ? -1 : ask(T, p); if (a < 0) { ++j.refusedPts; continue; }
    const int want[2] = {side < 0 ? a : 0, side > 0 ? a : 0}; bool told = false;
    for (int k = 0; k < 2; ++k) { const int r = ask(parts[(size_t)k], p); if (r < 0) continue; told = true;
      if (r != want[k]) { ++j.wrong; std::printf("    WRONG POINT %s, the part %s the plane: (%.9g, %.9g, %.9g) is %s it; in the solid %d%c", what, k ? "above" : "below", p[0].toDouble(), p[1].toDouble(), p[2].toDouble(), r ? "in" : "not in", a, 10); } }
    if (told) ++j.told; else ++j.refusedPts;
  }
  j.sec += now() - t0;
}
// One per test suite: counts, and a seed that moves on. Each call returns "no point was wrong" (for CHECK).
struct TbJudgeSuite {
  TbJudge all; int judged = 0; unsigned seed = 20261220u;
  bool ops(const TbSolid& A, const TbSolid& B, const TbSolid* U, const TbSolid* N, const TbSolid* D, const char* what, int nRandom = 6, int nNear = 10);
  bool op(const TbSolid& A, const TbSolid& B, const TbSolid& R, Op o, const char* what, int nRandom = 6, int nNear = 10) { return ops(A, B, o == Op::Union ? &R : nullptr, o == Op::Intersection ? &R : nullptr, o == Op::Difference ? &R : nullptr, what, nRandom, nNear); }
  bool cut(const TbSolid& T, const V3& n, const Q& d, const std::array<TbSolid, 2>& parts, const char* what, int nRandom = 6, int nNear = 10);
  void end() const;
};
inline void tbJudgeReport(const char* name, const TbJudge& j) {
  std::printf("  %-44s points: %d asked (%d near faces), %d told, %d not told, %d WRONG%s  (%.1f s)%c", name, j.asked, 2 * j.nearSites, j.told, j.refusedPts, j.wrong, j.noMesh ? "; a solid without a mesh" : "", j.sec, 10); std::fflush(stdout);
}

}  // namespace geonel::exact

namespace geonel::exact {
inline bool TbJudgeSuite::ops(const TbSolid& A, const TbSolid& B, const TbSolid* U, const TbSolid* N, const TbSolid* D, const char* what, int nRandom, int nNear) {
  TbJudge j; bool ok = true;
  try { tbJudgeOps(j, A, B, U, N, D, nRandom, nNear, ++seed, what); } catch (const BoolError& e) { ok = false; std::printf("    %s, the points: %s%c", what, e.what(), 10); }
  all.add(j); judged += (U ? 1 : 0) + (N ? 1 : 0) + (D ? 1 : 0); return ok && j.wrong == 0;
}
inline bool TbJudgeSuite::cut(const TbSolid& T, const V3& n, const Q& d, const std::array<TbSolid, 2>& parts, const char* what, int nRandom, int nNear) {
  TbJudge j; bool ok = true;
  try { tbJudgeCut(j, T, n, d, parts, nRandom, nNear, ++seed, what); } catch (const BoolError& e) { ok = false; std::printf("    %s, the points: %s%c", what, e.what(), 10); }
  all.add(j); ++judged; return ok && j.wrong == 0;
}
inline void TbJudgeSuite::end() const { if (all.asked) { std::printf("%c[the referee by points, where nothing else judged: %d operations and cuts]%c", 10, judged, 10); tbJudgeReport("points", all); } }
}  // namespace geonel::exact
