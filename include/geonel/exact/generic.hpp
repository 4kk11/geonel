// generic.hpp — the Boolean through the generic engine (docs/GENERIC_ENGINE.md): every surface gets rational
// charts (patches), every other surface becomes an algebraic curve in each chart, and the arrangement of those
// curves (cad.hpp) is classified and turned into faces. No case distinctions for tangencies, cusps, common
// points of many curves, shared curves: they are all "vertices with some arcs on the left and some on the right".
//
// It reuses the exact membership tests of MixBooler (point in face, point in solid) and writes the same kind of
// result (MixedSolid with straight edges, conic arcs and arcs of curves between two quadrics).
// Limits (the header of docs/GENERIC_ENGINE.md has the list): a surface needs a rational chart - a cylinder or
// cone whose circle of rulings has a rational point, a sphere with a rational radius.
#pragma once
#include <array>
#include <chrono>
#include <cstdlib>
#include "cad.hpp"
#include "mixed.hpp"
#include "nurbs_solid.hpp"

namespace geonel::exact {

struct NoChart : std::runtime_error { explicit NoChart(const std::string& m) : std::runtime_error("generic engine: " + m) {} };

namespace detail {

// a polynomial in the three coordinates, as a list of terms
struct Tri { std::vector<std::pair<std::array<int, 3>, Q>> t; int deg = 0; };
inline Tri triOf(const V3& n, const Q& d) {
  Tri r; r.deg = 1;
  for (int k = 0; k < 3; ++k) if (n[k].sign() != 0) { std::array<int, 3> e{0, 0, 0}; e[k] = 1; r.t.push_back({e, n[k]}); }
  r.t.push_back({{0, 0, 0}, Q(0) - d});
  return r;
}
inline Tri triOf(const Quadric& g) {
  Tri r; r.deg = 2;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) if (g.m[i][j].sign() != 0) { std::array<int, 3> e{0, 0, 0}; ++e[i]; ++e[j]; r.t.push_back({e, g.m[i][j]}); }
  for (int k = 0; k < 3; ++k) if (g.l[k].sign() != 0) { std::array<int, 3> e{0, 0, 0}; e[k] = 1; r.t.push_back({e, g.l[k] * Q(2)}); }
  r.t.push_back({{0, 0, 0}, g.k});
  return r;
}
// G(N0/D, N1/D, N2/D) * D^deg
inline BiPoly pullBack(const Tri& G, const BiPoly N[3], const BiPoly& D) {
  std::vector<BiPoly> pw[4];
  for (int k = 0; k < 4; ++k) { const BiPoly& b = k < 3 ? N[k] : D; pw[k].push_back(BiPoly::constant(Q(1))); for (int i = 1; i <= G.deg; ++i) pw[k].push_back(pw[k].back() * b); }
  BiPoly r;
  for (const auto& [e, c] : G.t) r = r + scaled(pw[0][e[0]] * pw[1][e[1]] * pw[2][e[2]] * pw[3][G.deg - e[0] - e[1] - e[2]], c);
  return r;
}
// polynomials in the three coordinates by their terms (for building the equation of a torus)
struct TriMap {
  std::map<std::array<int, 3>, Q> t;
  static TriMap constant(const Q& c) { TriMap r; if (c.sign() != 0) r.t[{0, 0, 0}] = c; return r; }
  static TriMap linear(const V3& n, const Q& c0) { TriMap r = constant(c0); for (int k = 0; k < 3; ++k) if (n[k].sign() != 0) { std::array<int, 3> e{0, 0, 0}; e[k] = 1; r.t[e] = n[k]; } return r; }
  TriMap operator+(const TriMap& o) const { TriMap r = *this; for (auto& [e, c] : o.t) { Q& x = r.t[e]; x = x + c; if (x.sign() == 0) r.t.erase(e); } return r; }
  TriMap operator*(const TriMap& o) const { TriMap r; for (auto& [e, c] : t) for (auto& [f, d] : o.t) { std::array<int, 3> g{e[0] + f[0], e[1] + f[1], e[2] + f[2]}; Q& x = r.t[g]; x = x + c * d; } for (auto it = r.t.begin(); it != r.t.end();) it = it->second.sign() == 0 ? r.t.erase(it) : std::next(it); return r; }
  TriMap times(const Q& q) const { TriMap r; if (q.sign() != 0) for (auto& [e, c] : t) r.t[e] = c * q; return r; }
};
inline Tri triOf(const Torus& T) {
  const Q aa = dot(T.a, T.a);
  TriMap ww; for (int k = 0; k < 3; ++k) { V3 e(Q(0), Q(0), Q(0)); e[k] = Q(1); const TriMap w = TriMap::linear(e, Q(0) - T.c[k]); ww = ww + w * w; }
  const TriMap wa = TriMap::linear(T.a, Q(0) - dot(T.a, T.c)), s = (ww + TriMap::constant(T.R * T.R - T.r * T.r)).times(aa);
  const TriMap F = s * s + (ww.times(aa) + (wa * wa).times(Q(-1))).times(Q(-4) * T.R * T.R * aa);
  Tri r; r.deg = 4; for (auto& [e, c] : F.t) r.t.push_back({e, c});
  return r;
}
// (M5) The implicit equation of a rational surface X = N(s, t) / D(s, t): the polynomial G of lowest degree (up to
// maxDeg) with G(N / D) = 0 identically. Found by linear algebra - G's coefficients are the null vector of the matrix of
// its monomials at rational points of the surface - and then verified exactly (the pull-back is the zero polynomial).
// False: no equation up to that degree, or not a single one of the lowest degree (the surface is a plane curve, a point).
inline bool implicitize(const BiPoly N[3], const BiPoly& D, int maxDeg, Tri& out) {
  for (int d = 1; d <= maxDeg; ++d) {
    std::vector<std::array<int, 3>> mono;
    for (int a = 0; a <= d; ++a) for (int b = 0; a + b <= d; ++b) for (int c = 0; a + b + c <= d; ++c) mono.push_back({a, b, c});
    const int n = (int)mono.size(), rows = n + n / 4 + 6;
    // sample points: a grid of small rationals (also outside the unit square: it is the same algebraic surface)
    std::vector<std::vector<Q>> M;
    for (int k = 0, i = 0; (int)M.size() < rows && k < 4 * rows; ++k) {
      // (many different values of each parameter: with few, a polynomial of high degree in one of them vanishes on all the points)
      const Q sx(BigInt((long long)((k * 37 + 11) % 101) - 40), BigInt(23)), tx(BigInt((long long)((k * 53 + 29) % 97) - 35), BigInt(19)); (void)i;
      const Q w = D.at(sx, tx); if (w.sign() == 0) continue;
      const Q x[3] = {N[0].at(sx, tx) / w, N[1].at(sx, tx) / w, N[2].at(sx, tx) / w};
      std::vector<Q> pw[3]; for (int c = 0; c < 3; ++c) { pw[c].push_back(Q(1)); for (int e = 1; e <= d; ++e) pw[c].push_back(pw[c].back() * x[c]); }
      std::vector<Q> row; for (const auto& m : mono) row.push_back(pw[0][m[0]] * pw[1][m[1]] * pw[2][m[2]]);
      M.push_back(std::move(row));
    }
    // reduced row echelon form; the free columns span the null space
    std::vector<int> pivotCol; int r = 0;
    for (int c = 0; c < n && r < (int)M.size(); ++c) {
      int pr = -1; for (int i = r; i < (int)M.size(); ++i) if (M[i][c].sign() != 0) { pr = i; break; }
      if (pr < 0) continue;
      std::swap(M[r], M[pr]);
      const Q inv = Q(1) / M[r][c]; for (int j = c; j < n; ++j) M[r][j] = M[r][j] * inv;
      for (int i = 0; i < (int)M.size(); ++i) if (i != r && M[i][c].sign() != 0) { const Q f = M[i][c]; for (int j = c; j < n; ++j) M[i][j] = M[i][j] - f * M[r][j]; }
      pivotCol.push_back(c); ++r;
    }
    if (r == n) continue;       // only the zero polynomial of this degree
    if (n - r != 1) return false;  // more than one: a lower-dimensional image
    int fc = 0; { std::vector<char> isP(n, 0); for (int c : pivotCol) isP[c] = 1; while (isP[fc]) ++fc; }
    std::vector<Q> coef(n, Q(0)); coef[fc] = Q(1);
    for (int i = 0; i < r; ++i) coef[pivotCol[i]] = Q(0) - M[i][fc];
    Tri G; G.deg = d; for (int i = 0; i < n; ++i) if (coef[i].sign() != 0) G.t.push_back({mono[i], coef[i]});
    if (!pullBack(G, N, D).isZero()) return false;  // (the sample points were special: not an equation of the surface)
    out = G; return true;
  }
  return false;
}
// (M5) A formula from a point of a rational surface X = N(s, t) / D(s, t) back to a parameter: polynomials A, B of the
// lowest degree (up to maxDeg) with par * B(X) = A(X) on the surface (par = s or t), B not zero on it. By linear algebra
// on sample points; a use of the formula is checked by the caller (the parameters found must give the point back).
inline bool inverseParameter(const BiPoly N[3], const BiPoly& D, bool forT, int maxDeg, std::vector<std::pair<Tri, Tri>>& out) {
  struct Sample { Q par; Q x[3]; };
  std::vector<Sample> pts;
  for (int k = 0; (int)pts.size() < 400 && k < 2000; ++k) {
    const Q sx(BigInt((long long)((k * 37 + 11) % 101) - 40), BigInt(23)), tx(BigInt((long long)((k * 53 + 29) % 97) - 35), BigInt(19));
    const Q w = D.at(sx, tx); if (w.sign() == 0) continue;
    pts.push_back({forT ? tx : sx, {N[0].at(sx, tx) / w, N[1].at(sx, tx) / w, N[2].at(sx, tx) / w}});
  }
  for (int d = 1; d <= maxDeg; ++d) {
    std::vector<std::array<int, 3>> mono;
    for (int a = 0; a <= d; ++a) for (int b = 0; a + b <= d; ++b) for (int c = 0; a + b + c <= d; ++c) mono.push_back({a, b, c});
    const int n = (int)mono.size(), cols = 2 * n, rows = std::min((int)pts.size() - 4, cols + cols / 4 + 6);
    if (rows < cols) return false;
    auto monos = [&](const Sample& p) { std::vector<Q> pw[3]; for (int c = 0; c < 3; ++c) { pw[c].push_back(Q(1)); for (int e = 1; e <= d; ++e) pw[c].push_back(pw[c].back() * p.x[c]); } std::vector<Q> r; for (const auto& m : mono) r.push_back(pw[0][m[0]] * pw[1][m[1]] * pw[2][m[2]]); return r; };
    std::vector<std::vector<Q>> M;  // columns: the coefficients of A, then of B; row: par * B(X) - A(X)
    for (int i = 0; i < rows; ++i) { const std::vector<Q> mv = monos(pts[i]); std::vector<Q> row(cols); for (int j = 0; j < n; ++j) { row[j] = Q(0) - mv[j]; row[n + j] = pts[i].par * mv[j]; } M.push_back(std::move(row)); }
    std::vector<int> pivotCol; int r = 0;
    for (int c = 0; c < cols && r < (int)M.size(); ++c) {
      int pr = -1; for (int i = r; i < (int)M.size(); ++i) if (M[i][c].sign() != 0) { pr = i; break; }
      if (pr < 0) continue;
      std::swap(M[r], M[pr]);
      const Q inv = Q(1) / M[r][c]; for (int j = c; j < cols; ++j) M[r][j] = M[r][j] * inv;
      for (int i = 0; i < (int)M.size(); ++i) if (i != r && M[i][c].sign() != 0) { const Q f = M[i][c]; for (int j = c; j < cols; ++j) M[i][j] = M[i][j] - f * M[r][j]; }
      pivotCol.push_back(c); ++r;
    }
    if (r == cols) continue;
    std::vector<char> isP(cols, 0); for (int c : pivotCol) isP[c] = 1;
    // a null vector whose B does not vanish on the surface (the others are multiples of the surface's own equation); checked on the points not used above
    for (int fc = 0; fc < cols; ++fc) {
      if (isP[fc]) continue;
      std::vector<Q> coef(cols, Q(0)); coef[fc] = Q(1);
      for (int i = 0; i < r; ++i) coef[pivotCol[i]] = Q(0) - M[i][fc];
      bool ok = true, nonzero = false;
      for (size_t i = pts.size() - 4; i < pts.size() && ok; ++i) { const std::vector<Q> mv = monos(pts[i]); Q a(0), b(0); for (int j = 0; j < n; ++j) { a = a + coef[j] * mv[j]; b = b + coef[n + j] * mv[j]; } if (!(pts[i].par * b == a)) ok = false; if (b.sign() != 0) nonzero = true; }
      if (!ok || !nonzero) continue;
      Tri A, B; A.deg = B.deg = d;
      for (int j = 0; j < n; ++j) { if (coef[j].sign() != 0) A.t.push_back({mono[j], coef[j]}); if (coef[n + j].sign() != 0) B.t.push_back({mono[j], coef[n + j]}); }
      out.push_back({std::move(A), std::move(B)});
      if (out.size() >= 4) return true;
    }
    if (!out.empty()) return true;  // (several formulas of this degree: where one has 0 / 0 - a base point - another one answers)
  }
  return false;
}
inline bool tryDivide(BiPoly& F, const BiPoly& G) { try { F = biDivide(F, G); return true; } catch (const std::logic_error&) { return false; } }

class GenBooler : public MixBooler {
 public:
  GenBooler(const MixedSolid& A, const MixedSolid& B, Op op, bool localPairs = false) : MixBooler(A, B, op, 0, localPairs && !std::getenv("GEONEL_ALLPAIRS")) { shortCuts_ = localPairs && !std::getenv("GEONEL_ALLPAIRS"); }
  // Is the rational point p inside operand si? (ray casting, exact.) A point on a curved surface that carries faces of
  // the operand, or on its boundary, is refused with BoolError("degenerate").
  static unsigned long long patchLocatesAtRoots() { return foreignBelowCalls(); }
  bool pointInOperand(int si, const V3& p) {
    if (!npat_.empty()) {
      // (M5) a solid with faces on NURBS patches: its faces are known cell by cell in the charts, and a ray is followed through them
      if (!chartsOnly_) { chartsOnly_ = true; runGeneric(); }
      for (int fi : planar_[si]) { const InFace& f = F_[fi]; if ((dot(f.pl.n, p) - f.pl.d).sign() == 0) { int sl, j; for (const PD& pd : patches_) if (pd.geo.kind == 0 && pd.geo.surf == f.plane) { std::array<AlgReal, 3> X{AlgReal(p[0]), AlgReal(p[1]), AlgReal(p[2])}; try { if (locate(pd, X, sl, j) && pd.cover[si][sl][j] >= 0) throw BoolError("degenerate", "the point lies on a face of the solid"); } catch (const Degenerate&) { throw BoolError("degenerate", "the point lies on the boundary of the solid"); } } } }
      try { return insideGen(si, p, -1); }
      catch (const OnSurface&) { throw BoolError("degenerate", "the point lies on a surface of the solid"); }
      catch (const Degenerate&) { throw BoolError("degenerate", "the point lies on the boundary of the solid"); }
    }
    for (int fi : planar_[si]) { const InFace& f = F_[fi]; if ((dot(f.pl.n, p) - f.pl.d).sign() == 0 && coverPlanar(f, p) >= 0) throw BoolError("degenerate", "the point lies on a face of the solid"); }
    try { return insideRat(si, p, -1); }
    catch (const OnSurface&) { throw BoolError("degenerate", "the point lies on a surface of the solid"); }
    catch (const Degenerate&) { throw BoolError("degenerate", "the point lies on the boundary of the solid"); }
  }
  // Operand B is a sheet: faces without a solid behind them. The result is A with the sheet let into it - the faces of
  // A as they are (cut along the sheet), and every part of the sheet inside A twice, once for each side. Where the sheet
  // goes right through, A falls into pieces (pieces() in ops.hpp tells them apart); where it ends inside, it leaves a slit.
  void sheetMode() { sheet_ = true; }
  // The sheet alone is wanted: its part inside A (inside = true) or outside A, as faces with the sheet's own sides.
  // The result is a sheet again - not a closed solid.
  void trimMode(bool inside) { sheet_ = true; trim_ = inside ? 1 : -1; }
  // Both operands are sheets: A comes back, cut along the lines in which the faces of B cross it (and nothing of B).
  void sheetSheetMode() { sheet_ = true; both_ = true; }
  // The self-check (selfIntersection() below): both operands are the same solid, and no result is made. Every cell of
  // every chart that lies in a face is asked one thing - does a ray that leaves the face on its outer side cross the
  // boundary an even number of times, and one that leaves on the inner side an odd number? Where two faces cross each
  // other, one of the four parts they cut each other into has the inside of the solid on its outer side: a closed
  // boundary whose cells all pass has no two faces that cross. Cells in which two faces of the solid lie on each other
  // are found on the way (two faces cover one cell).
  // selfFound(): 0 nothing found, 1 a cell with the solid on the wrong side, 2 two faces on one cell. selfBlind(): cells
  // of which nothing could be said (a chart without rational points whose faces look both ways) - not checked.
  void selfMode() { self_ = true; allowPass_ = false; }
  struct KeepWhere { const char* w = where(); ~KeepWhere() { where() = w; } };  // (the self-check runs inside other operations: their messages keep their place)
  int selfFound() const { return selfFound_; }
  int selfBlind() const { return selfBlind_; }
  size_t selfCells() const { return selfCells_; }
  const std::string& selfWhere() const { return selfWhere_; }
  void noPassThrough() { allowPass_ = false; }       // every face gets its chart, also those far from the other operand
  bool passedThrough() const { return !farRef_.empty() || anyAside_ || shortCuts_; }  // (was any short cut taken? then a failure is tried again without)

  // (M5) Faces on NURBS patches are taken when the other operand is a planar solid (below). GEONEL_NOPATCH=1 refuses them all.
  bool patchesReady() const { return std::getenv("GEONEL_NOPATCH") == nullptr; }
  // For the tests (tests_boxes): the box of every face of the two operands, as the pruning uses it - the box of the face
  // (lo, hi; inf: no bound), its hole (no point of the face nearer than hr to the line through ho along ha), and for a
  // face that is not on a torus the box of its edges (elo, ehi: what the special-purpose code uses for planar faces).
  struct TestBox { int solid = 0, face = -1; bool inf = false, empty = false, hole = false, noApex = false; double lo[3], hi[3], ho[3], ha[3], hr = 0, elo[3], ehi[3]; bool edges = false; };
  std::vector<TestBox> boxesForTest() {
    P_ = (int)planes_.size(); faceBoxes();
    std::vector<TestBox> out;
    for (const auto& [S, boxes] : fbox_) for (size_t i = 0; i < boxes.size(); ++i) {
      const FBox& b = boxes[i]; const int ref = fboxFace_.at(S)[i]; TestBox t;
      t.solid = solidOfBox(S, i); t.face = (int)((ref >= 0 ? F_[ref].src : torFaces_[-1 - ref].f) - &S_[t.solid]->faces[0]);
      t.inf = b.inf; t.empty = b.empty; t.hole = b.hole; t.hr = b.hr;
      for (int c = 0; c < 3; ++c) { t.lo[c] = b.lo[c]; t.hi[c] = b.hi[c]; t.ho[c] = b.ho[c]; t.ha[c] = b.ha[c]; }
      if (ref >= 0) { t.edges = true; t.noApex = F_[ref].noApex; for (int c = 0; c < 3; ++c) { t.elo[c] = F_[ref].lo[c]; t.ehi[c] = F_[ref].hi[c]; } }
      out.push_back(t);
    }
    return out;
  }
  MixedSolid runGeneric() {
    for (int si = 0; si < 2; ++si)
      if (!(sheet_ && (si == 1 || both_)) && !analyze(*S_[si]).closed) throw BoolError("input", std::string("solid ") + (si ? "B" : "A") + " is not closed");
    if (sheet_ && (!tori_.empty() || toricOp_[0] || toricOp_[1])) throw BoolError("unsupported", "a sheet and a torus");
    if (!npat_.empty()) {
      if (!patchesReady()) throw BoolError("unsupported", "a solid with faces on NURBS patches (GEONEL_NOPATCH is set)");
      if (sheet_) throw BoolError("unsupported", "a sheet and a solid with faces on NURBS patches");
      bool has[2] = {false, false}; for (const PatFace& pf : patFaces_) has[pf.solid] = true;
      buildSides();
    }
    where() = " (generic engine)";
    P_ = (int)planes_.size();
    for (int c = 0; c < 3; ++c) { glo_[c] = 1e300; ghi_[c] = -1e300; }
    for (const InFace& f : F_) for (int c = 0; c < 3; ++c) if (f.lo[c] <= f.hi[c]) { glo_[c] = std::min(glo_[c], f.lo[c]); ghi_[c] = std::max(ghi_[c], f.hi[c]); }
    for (const Sphere& sp : sphs_) for (int c = 0; c < 3; ++c) { const double r = std::sqrt(sp.r2.toDouble()), m = sp.c[c].toDouble(); glo_[c] = std::min(glo_[c], m - r); ghi_[c] = std::max(ghi_[c], m + r); }
    for (const Torus& t : tori_) for (int c = 0; c < 3; ++c) { const double r = (t.R + t.r).toDouble(), m = t.c[c].toDouble(); glo_[c] = std::min(glo_[c], m - r); ghi_[c] = std::max(ghi_[c], m + r); }
    for (const BezierPatch& bp : npat_) for (const H4& h : bp.h) for (int c = 0; c < 3; ++c) { const double v = (h[c] / h[3]).toDouble(); glo_[c] = std::min(glo_[c], v); ghi_[c] = std::max(ghi_[c], v); }  // (a patch lies in the hull of its control points)
    M_.tori = tori_; M_.patches = npat_;
    if (F_.empty() && torFaces_.empty() && patFaces_.empty()) return std::move(M_);
    gsize_ = 0; for (int c = 0; c < 3; ++c) gsize_ = std::max(gsize_, ghi_[c] - glo_[c]);  // (before the padding, which has a fixed part: the size of what is there)
    if (!(gsize_ > 0) || !std::isfinite(gsize_)) gsize_ = 1;
    for (int c = 0; c < 3; ++c) { const double pad = 0.25 + 0.1 * (ghi_[c] - glo_[c]); glo_[c] -= pad; ghi_[c] += pad; }
    faceBoxes();
    planFar();
    planRelevance();
    // carriers: the surfaces that carry a face of an operand, planes first (those far from the other operand get no chart)
    std::vector<int> carriers;
    for (int i = 0; i < (int)npat_.size(); ++i) if (hasChart(NPATCH + i)) carriers.push_back(NPATCH + i);  // (first: the charts of planes take their arcs from these)
    for (int p = 0; p < P_; ++p) if (hasChart(p)) carriers.push_back(p);
    for (int q = 0; q < Q_; ++q) if (hasChart(CURVED + q)) carriers.push_back(CURVED + q);
    for (int t = 0; t < (int)tori_.size(); ++t) if (hasChart(TORUS + t)) carriers.push_back(TORUS + t);
    for (int c : carriers) for (GPatch& g : makePatches(c)) { PD pd; pd.geo = std::move(g); patches_.push_back(std::move(pd)); }
    prepareOperands();
    const bool times = std::getenv("GEONEL_TIMES") != nullptr; auto tk = std::chrono::steady_clock::now();  // GEONEL_TIMES=1: where the time goes, per stage
    auto lap = [&](const char* what) { if (!times) return; const auto t = std::chrono::steady_clock::now(); std::fprintf(stderr, "  [generic] %-18s %8.1f ms\n", what, std::chrono::duration<double, std::milli>(t - tk).count()); tk = t; };
    for (PD& pd : patches_) { buildComps(pd); planClip(pd); }
    lap("curves");
    for (PD& pd : patches_) nativeVertices(pd);
    lap("vertices");
    linkGiven();
#ifdef GEN_DEBUG
    if (getenv("DBGA")) for (const auto& [gid, surfs] : gsurfs_) { std::fprintf(stderr, "gv %d (%.4f %.4f %.4f):", gid, M_.verts[gid].c[0].toDouble(), M_.verts[gid].c[1].toDouble(), M_.verts[gid].c[2].toDouble()); for (int g : surfs) std::fprintf(stderr, " %d", g); std::fprintf(stderr, "\n"); }
#endif
    for (PD& pd : patches_) if (pd.geo.kind == 5) arrange(pd);
    for (PD& pd : patches_) if (pd.geo.kind != 5) arrange(pd);
    lap("arrangements");
    for (int si = 0; si < 2; ++si) if (toricOp_[si]) coverFlags(si);
    lap("operand faces");
    if (chartsOnly_) return MixedSolid();  // (pointInOperand: the charts and the operands' faces in them are all that is wanted)
    if (stopAtCells_) { atCells_ = true; return MixedSolid(); }  // (runToCells: the rest is finishGeneric, here or in a copy)
    return finishGeneric();
  }
  // Two operations on one arrangement (splitByPlane: the part of a solid inside a block and the part outside it). The
  // operation enters only where a cell is taken or left (apply()): the curves, the vertices, the arrangements and the
  // operands' faces in them are the same for every operation. runToCells() stops before the cells (false: the run ended
  // earlier - nothing to arrange); GenBooler(b, op) is a copy of that state for another operation; finishGeneric() makes
  // the cells and the result, in each. The copies share nothing that is written to: what an operand's faces point to is
  // the operand itself, or this object's own joined_ - those pointers are moved over to the copy's.
  bool runToCells() { stopAtCells_ = true; runGeneric(); return atCells_; }
  void takeCells(const GenBooler& o) { for (size_t i = 0; i < patches_.size() && i < o.patches_.size(); ++i) patches_[i].raw = o.patches_[i].raw; }  // (o: the run this one was copied from, finished)
  GenBooler(const GenBooler& o, Op op) : GenBooler(o) {
    op_ = op;
    for (int si = 0; si < 2; ++si) if (o.S_[si] == &o.joined_[si]) S_[si] = &joined_[si];
    auto move = [&](const MFace*& f, int si) { if (f && S_[si] != o.S_[si]) f = &S_[si]->faces[0] + (f - &o.S_[si]->faces[0]); };
    for (InFace& f : F_) move(f.src, f.solid);
    for (TorFace& f : torFaces_) move(f.f, f.solid);
    for (PatFace& f : patFaces_) move(f.f, f.solid);
    for (OpFace& f : opFaces_) move(f.f, f.solid);
  }
  MixedSolid finishGeneric() {
    if (!atCells_ && stopAtCells_) throw BoolError("internal", "finishGeneric before runToCells (generic engine)");
    where() = " (generic engine)";
    const bool times = std::getenv("GEONEL_TIMES") != nullptr; auto tk = std::chrono::steady_clock::now();
    auto lap = [&](const char* what) { if (!times) return; const auto t = std::chrono::steady_clock::now(); std::fprintf(stderr, "  [generic] %-18s %8.1f ms\n", what, std::chrono::duration<double, std::milli>(t - tk).count()); tk = t; };
    for (size_t i = 0; i < patches_.size(); ++i) { if (self_ && selfFound_) break; emitFaces(patches_[i], (int)i); }
    if (self_) return MixedSolid();  // (the self-check: the cells have been asked, nothing is built)
    if (sheet_ && trim_ == 0 && (both_ || !sheetEdges_.empty())) {
      round2_ = true;
      // a second round: now the edges on which the sheet stands are known, and the faces of A are cut along them
      seamKeys_ = sheetEdges_; M_.faces.clear();
      for (size_t i = 0; i < patches_.size(); ++i) emitFaces(patches_[i], (int)i);
    }
    lap("cells and faces");
    passFar();
    lap("far faces");
    mergeSmooth();
    mergeToric();
    if (!npat_.empty()) listPatchVertices();
    cleanup();
    lap("clean-up");
    return std::move(M_);
  }

 private:
  static constexpr int CURVED = 1000000, TORUS = 2000000, SEAM = 3000000;  // surface numbers: planes as in planes_, quadric q as CURVED + q, torus t as TORUS + t
  // (M5) NURBS patch i of npat_ is surface NPATCH + i. The sides of the patches are curves with numbers of their own,
  // PSIDE + c: a side that two patches share is one curve, and gives one name to the edge along it from either patch.
  static constexpr int NPATCH = 8000000, PSIDE = 9000000;
  static bool isPatchId(int g) { return g >= NPATCH && g < PSIDE; }
  struct PSideOf { int cid = -1; bool rev = false, point = false; };       // rev: the side runs against its curve's own direction
  std::vector<std::array<PSideOf, 4>> pside_;                               // per patch and side (numbered as in nurbs_solid.hpp)
  std::vector<std::vector<std::pair<int, int>>> sideUsers_;                 // per curve: the (patch, side) that lie on it
  void buildSides() {
    using namespace nsolid_detail;
    pside_.assign(npat_.size(), {}); std::vector<std::vector<H4>> canon;
    for (size_t i = 0; i < npat_.size(); ++i) for (int k = 0; k < 4; ++k) {
      const std::vector<H4> c = side(npat_[i], k); PSideOf& ps = pside_[i][k];
      if (isPoint(c)) { ps.point = true; continue; }
      for (size_t j = 0; j < canon.size() && ps.cid < 0; ++j) { if (sameCurve(c, canon[j])) ps.cid = (int)j; else if (sameCurve(reversed(c), canon[j])) { ps.cid = (int)j; ps.rev = true; } }
      if (ps.cid < 0) { ps.cid = (int)canon.size(); canon.push_back(c); sideUsers_.emplace_back(); }
      for (const auto& u : sideUsers_[ps.cid]) if (u.first == (int)i) throw BoolError("unsupported", "a NURBS patch that closes on itself (two of its sides are one curve)");
      sideUsers_[ps.cid].push_back({(int)i, k});
    }
  }
  // the names of side k of patch i: its curve, and the other patches along it
  std::vector<int> sideLabels(int i, int k) const {
    const PSideOf& ps = pside_[i][k]; std::vector<int> L;
    if (ps.cid < 0) return L;
    L.push_back(PSIDE + ps.cid);
    for (const auto& u : sideUsers_[ps.cid]) if (u.first != i) L.push_back(NPATCH + u.first);
    std::sort(L.begin(), L.end());
    return L;
  }
  // chart coordinates <-> parameters of the patch, and the side of the patch (numbered as in nurbs_solid.hpp) on each side of the chart
  template <class T> static std::array<T, 2> toST(int rot, const T& x, const T& y, const std::function<T(const T&)>& flip) { return rot == 0 ? std::array<T, 2>{x, y} : rot == 1 ? std::array<T, 2>{y, flip(x)} : rot == 2 ? std::array<T, 2>{flip(x), flip(y)} : std::array<T, 2>{flip(y), x}; }
  template <class T> static std::array<T, 2> fromST(int rot, const T& sx, const T& tx, const std::function<T(const T&)>& flip) { return rot == 0 ? std::array<T, 2>{sx, tx} : rot == 1 ? std::array<T, 2>{flip(tx), sx} : rot == 2 ? std::array<T, 2>{flip(sx), flip(tx)} : std::array<T, 2>{tx, flip(sx)}; }
  static std::array<double, 2> toSTd(int rot, double x, double y) { return toST<double>(rot, x, y, [](const double& a) { return 1 - a; }); }
  static std::array<AlgReal, 2> toSTa(int rot, const AlgReal& x, const AlgReal& y) { return toST<AlgReal>(rot, x, y, [](const AlgReal& a) { return a.affine(Q(1), Q(-1)); }); }
  static std::array<AlgReal, 2> fromSTa(int rot, const AlgReal& sx, const AlgReal& tx) { return fromST<AlgReal>(rot, sx, tx, [](const AlgReal& a) { return a.affine(Q(1), Q(-1)); }); }
  static int sideBottom(int rot) { return (4 - rot) % 4; }  // right: + 1, top: + 2, left: + 3 (mod 4)
  bool chartsOnly_ = false;
  bool self_ = false; mutable int selfFound_ = 0, selfBlind_ = 0; mutable size_t selfCells_ = 0; mutable std::string selfWhere_;  // (selfMode)
  bool stopAtCells_ = false, atCells_ = false;  // (runToCells / finishGeneric)
  static bool isPlaneId(int g) { return g < CURVED; }
  static bool isTorusId(int g) { return g >= TORUS && g < SEAM; }
  bool isCarrier(int g) const {
    if (g < CURVED) return g < (int)onPlane_.size() && !onPlane_[g].empty();
    if (g < TORUS) return !sig_[0][g - CURVED].empty() || !sig_[1][g - CURVED].empty();
    if (g >= NPATCH) { for (const PatFace& pf : patFaces_) if (NPATCH + pf.patch == g) return true; return false; }
    for (const TorFace& tf : torFaces_) if (tf.tor == g - TORUS) return true;
    return false;
  }
  struct GPatch {
    int surf = -1, kind = 0;           // kind: 0 plane, 1 cylinder, 2 sphere, 3 cone, 4 torus
    bool second2 = false; Q u1, v1;    // tori: the half of the small circle, and the rational point of the circle of directions about the axis
    V3 e1, e2; Q gu, gv;               // tori: the frame at a right angle to the axis
    BiPoly N[3], D;                    // the point of the chart: X_k = N[k] / D
    Q X0, X1, Y0, Y1;                  // the window
    bool hasMask = false; BiPoly mask; // cells with mask > 0 lie outside the patch (a hemisphere: the disc of the stereographic chart)
    bool seamSides = false;            // the sides x = X0, X1 are seams (real edges between two patches of one surface), not just bounds
    bool collapsedBottom = false;      // y = Y0 is one point (the apex of a cone; the pole of a NURBS patch)
    // (M5) NURBS patches: the chart is the patch's square turned by rot quarter turns, so that a side collapsed to a point
    // (a pole) is the bottom of the chart. rot 0: x = s, y = t. 1: x = 1 - t, y = s. 2: x = 1 - s, y = 1 - t. 3: x = t, y = 1 - s.
    int rot = 0;
    bool flip = false, second = false; // x was mirrored to make the chart counter-clockwise seen from outside; the second patch of its surface
    int seamPlane = -1;                // spheres: the plane of the seam. Root charts: the plane of the fold
    // Root charts, for surfaces without a rational point (docs/GENERIC_ENGINE.md, G6): X = (N + w V) / D with
    // w = sheet * sqrt(rq(x, y)); the patch is the part of the window with rq > 0, and rq = 0 is the fold where the two sheets meet.
    bool root = false; int sheet = 1; BiPoly V[3], rq;
    V3 O, p1, p2; Q u0, v0, rad;       // planes: X = O + x p1 + y p2. Cylinders and cones: the rational point of the circle of rulings. Spheres: the radius
  };
  // In a root chart the curve of another surface O is A + w B = 0. Its norm A^2 - rq B^2 is what the arrangement holds: it
  // also contains the curve of the other sheet (a ghost here). Such a label is stored as GHOST + O; which arcs are real is
  // decided arc by arc from the signs of A and B (rtest).
  static constexpr int GHOST = 4000000;
  struct GComp { BiPoly F; Poly at0; std::vector<int> labels; int kind = 0, conic = -1, qpair = -1; HalfEdge proto; };  // kind: 0 line, 1 arc, 2 quartic, 3 a curve on a torus
  struct GVLine { AlgReal x; std::vector<int> labels; bool side = false; int kind = 0; HalfEdge proto; bool clipY = false; std::vector<std::pair<Q, Q>> yact; };  // clipY: the line is only there on the y-intervals yact
  struct PD { GComp edgeLine[2];  // the bottom and the top of the window, when a real curve runs along it (labels: the surfaces through it)
              std::vector<std::vector<int>> cover[2];  // operands with faces on tori: per slab and gap, the operand's face that contains the cell (index into opFaces_), or -1
              Cad cad; std::vector<int> parent;  // the arrangement; per piece: the piece it was cut from (its cells), or itself
              std::map<int, std::pair<BiPoly, BiPoly>> rtest;  // root charts: per surface, the pair (A, B)
              std::vector<std::vector<char>> outside;          // patches with a mask: per slab and gap, the cell lies outside the patch
              std::vector<std::vector<int>> plabels;           // per piece: the surfaces that really pass along it
              std::vector<std::vector<int>> raw;               // two operations on one arrangement: per slab and gap, what decide() saw (-1: not asked)
              std::vector<Tri> others; int gsign = 1;          // root charts: the other surfaces that carry faces; the sign that turns the gradient into the reference normal
              bool clip = false; std::vector<char> actAll; std::vector<std::vector<std::pair<Q, Q>>> act;  // curves cut down to where they are needed: per curve, everywhere / its x-intervals
              // (M5) arcs from elsewhere in the chart of a plane: the pieces of the patches' charts that lie in the plane. labels: the surfaces through the arc (without the plane)
              struct FArc { std::vector<int> labels; int srcPd = -1, srcPiece = -1; };
              std::vector<FArc> farcs;
              // ... and those that run along a line the chart already has (the line of this plane and another one, which is
              // also a side of a patch): no second curve, but the pieces of that line between the arc's ends take its names
              struct OnPoly { bool vertical = false; int comp = -1; AlgReal vx; int a = -1, b = -1; std::vector<int> labels; int srcPd = -1, srcPiece = -1; };
              std::vector<OnPoly> onPoly; std::map<int, std::pair<int, int>> pieceSrc;  // pieceSrc: per such piece, the patch's chart and piece
              GPatch geo; std::vector<GComp> comps; std::vector<GVLine> vlines; std::vector<Poly> vpolys; std::vector<CadVertex> verts; std::set<int> gids; };

  int P_ = 0; double glo_[3], ghi_[3], gsize_ = 1;
  struct PatchMid { int gid, patch; Pt2 st; std::vector<int> set; bool solve = false; };  // solve: the parameters are still to be found from the point
  std::vector<PatchMid> patchMids_;  // (M5) the inner vertices of the arcs made on NURBS patches, with their parameters
  // The parameters of every vertex of the result on the patches (MixedSolid::onPatchVerts): the vertices of the patches'
  // charts, and the inner vertices of the arcs - on a side that patches share, on each of those patches.
  void listPatchVertices() {
    for (const PD& pd : patches_) if (pd.geo.kind == 5) for (const CadVertex& v : pd.cad.verts) if (v.id >= 0) {
      if (pd.geo.collapsedBottom && v.y.cmp(pd.geo.Y0) == 0) continue;  // (the pole: the point of a whole side, no parameters of its own)
      MixedSolid::VertOnPatch vp; vp.vert = v.id; vp.patch = pd.geo.surf - NPATCH; vp.st = toSTa(pd.geo.rot, v.x, v.y); M_.onPatchVerts.push_back(std::move(vp));
    }
    auto flip = [](const AlgReal& a) { return a.affine(Q(1), Q(-1)); };
    const AlgReal one(Q(1)), zero(Q(0));
    for (const PatchMid& pm : patchMids_) {
      if (pm.solve) {
        for (const PD& pd : patches_) if (pd.geo.kind == 5 && pd.geo.surf == NPATCH + pm.patch) {
          const std::set<int> on(pm.set.begin(), pm.set.end());  // (the surfaces through the arc: the point lies on their curve in this chart)
          AlgReal x, y; if (!patchToChart(pd, M_.verts[pm.gid].c, x, y, &on)) internal("the inner vertex of an arc between two NURBS patches was not found on one of them");
          MixedSolid::VertOnPatch vp; vp.vert = pm.gid; vp.patch = pm.patch; vp.st = toSTa(pd.geo.rot, x, y); M_.onPatchVerts.push_back(std::move(vp));
        }
        continue;
      }
      MixedSolid::VertOnPatch vp; vp.vert = pm.gid; vp.patch = pm.patch; vp.st = {pm.st.x, pm.st.y}; M_.onPatchVerts.push_back(vp);
      for (int g : pm.set) if (g >= PSIDE) {
        int k = -1; for (const auto& u : sideUsers_[g - PSIDE]) if (u.first == pm.patch) k = u.second;
        if (k < 0) continue;
        const AlgReal w = k == 0 ? pm.st.x : k == 1 ? pm.st.y : k == 2 ? flip(pm.st.x) : flip(pm.st.y), c = pside_[pm.patch][k].rev ? flip(w) : w;
        for (const auto& u : sideUsers_[g - PSIDE]) {
          if (u.first == pm.patch) continue;
          const int k2 = u.second; const AlgReal w2 = pside_[u.first][k2].rev ? flip(c) : c;
          MixedSolid::VertOnPatch o; o.vert = pm.gid; o.patch = u.first;
          o.st = k2 == 0 ? std::array<AlgReal, 2>{w2, zero} : k2 == 1 ? std::array<AlgReal, 2>{one, w2} : k2 == 2 ? std::array<AlgReal, 2>{flip(w2), one} : std::array<AlgReal, 2>{zero, flip(w2)};
          M_.onPatchVerts.push_back(std::move(o));
        }
      }
    }
  }
  std::vector<PD> patches_;
  std::map<int, std::set<int>> gsurfs_;                            // per vertex: the surfaces it is known to lie on
  std::map<std::tuple<int, int, int>, int> qmid_;                  // (pair, end, end) -> the inner vertex of that arc
  std::map<std::tuple<std::vector<int>, int, int>, int> qused_;    // arcs of curves between two quadrics seen so far (canonical carrier): they need different ends
  std::map<std::tuple<std::vector<int>, int, int>, int> toric_;    // arcs on a torus: (surfaces through the curve, end, end) -> index into M_.torics

  // Two arcs of one curve on a torus that meet in a vertex where nothing else ends are one arc (vertices that only an
  // earlier Boolean or the arrangement needed would otherwise pile up with every operation). The vertex stays as the
  // inner vertex of the joined arc.
  void mergeToric() {
    auto sameThrough = [](const MixedSolid::ToricArc& x, const MixedSolid::ToricArc& y) {
      if (x.tor != y.tor || x.through.size() != y.through.size()) return false;
      for (size_t i = 0; i < x.through.size(); ++i) { const auto& a = x.through[i]; const auto& b = y.through[i]; if (a.kind != b.kind || a.idx != b.idx) return false; if (a.kind == 0 && !(isZero(a.pl.n - b.pl.n) && a.pl.d == b.pl.d)) return false; }
      return true;
    };
    for (bool again = true; again;) {
      again = false;
      std::map<int, std::set<int>> inc; std::set<int> blocked; std::map<int, std::pair<int, int>> ends;
      for (const MFace& f : M_.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) {
        if (e.kind == EKind::Closed) continue;
        if (e.kind == EKind::Toric) { inc[e.from].insert(e.conic); inc[e.to].insert(e.conic); ends[e.conic] = {std::min(e.from, e.to), std::max(e.from, e.to)}; }
        else { blocked.insert(e.from); blocked.insert(e.to); }
      }
      for (const auto& [v, ids] : inc) {
        if (blocked.count(v) || ids.size() != 2) continue;
        const int i = *ids.begin(), j = *ids.rbegin();
        const MixedSolid::ToricArc ta = M_.torics[i], tb = M_.torics[j];
        if (!sameThrough(ta, tb)) continue;
        // (M5) arcs on NURBS patches carry their parameters there: joined only when both lie on the same patches
        { bool same = ta.onPatch.size() == tb.onPatch.size();
          for (size_t x = 0; x < ta.onPatch.size() && same; ++x) { bool hit = false; for (const auto& o : tb.onPatch) if (o.patch == ta.onPatch[x].patch) hit = true; same = hit; }
          if (!same) continue; }
        const int a = ends[i].first == v ? ends[i].second : ends[i].first, b = ends[j].first == v ? ends[j].second : ends[j].first;
        if (a == b || a == v || b == v) continue;
        bool taken = false;  // (an arc is named by its curve and its two ends)
        for (const auto& [k, en] : ends) if (k != i && k != j && en == std::make_pair(std::min(a, b), std::max(a, b)) && sameThrough(M_.torics[k], ta)) taken = true;
        if (taken) continue;
        MixedSolid::ToricArc tn; tn.tor = ta.tor; tn.through = ta.through; tn.mid = v;
        std::vector<std::array<double, 3>> pi = ta.pts, pj = tb.pts;
        if (!(a < v)) std::reverse(pi.begin(), pi.end());   // now from a to v
        if (!(v < b)) std::reverse(pj.begin(), pj.end());   // now from v to b
        tn.pts = pi; tn.pts.insert(tn.pts.end(), pj.begin() + 1, pj.end());
        if (a > b) std::reverse(tn.pts.begin(), tn.pts.end());
        for (const auto& oa : ta.onPatch) for (const auto& ob : tb.onPatch) {  // the parameters on each patch, joined the same way
          if (oa.patch != ob.patch) continue;
          std::vector<std::array<double, 2>> si = oa.st, sj = ob.st;
          if (!(a < v)) std::reverse(si.begin(), si.end());
          if (!(v < b)) std::reverse(sj.begin(), sj.end());
          MixedSolid::OnPatch o; o.patch = oa.patch; o.st = si; o.st.insert(o.st.end(), sj.begin() + 1, sj.end());
          if (a > b) std::reverse(o.st.begin(), o.st.end());
          tn.onPatch.push_back(std::move(o));
        }
        const int n = (int)M_.torics.size(); M_.torics.push_back(std::move(tn));
        for (MFace& f : M_.faces) for (auto& l : f.loops) {
          if (l.size() < 3) continue;
          for (size_t k = 0; k < l.size(); ++k) {
            const size_t k2 = (k + 1) % l.size(); HalfEdge& e1 = l[k]; const HalfEdge& e2 = l[k2];
            if (e1.kind != EKind::Toric || e2.kind != EKind::Toric || e1.to != v || e2.from != v) continue;
            if (!((e1.conic == i && e2.conic == j) || (e1.conic == j && e2.conic == i))) continue;
            e1.to = e2.to; e1.conic = n; l.erase(l.begin() + (long long)k2);
            break;
          }
        }
        again = true; break;
      }
    }
  }
  // An edge with the same curved surface on both sides (a seam between two patches, or a curve that turned out not
  // to bound anything there) is no edge: the two faces are one, and the loops are joined or split accordingly.
  void mergeSmooth() {
    using Key = std::tuple<int, int, int, int>;
    auto keyOf = [](const HalfEdge& e, bool& fwd) {
      if (e.kind == EKind::Line) { fwd = e.from < e.to; return Key{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)}; }
      if (e.kind == EKind::Arc) { fwd = !e.rev; return Key{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to}; }
      fwd = e.from < e.to; return Key{e.kind == EKind::Toric ? 4 : 3, e.kind == EKind::Toric ? e.conic : e.mid, std::min(e.from, e.to), std::max(e.from, e.to)};
    };
    auto sameSurface = [](const MFace& a, const MFace& b) { return !a.planar && !b.planar && a.tor < 0 && b.tor < 0 && a.patch < 0 && b.patch < 0 && a.cyl == b.cyl && a.sph == b.sph && a.cone == b.cone && a.outward == b.outward; };
    struct Ref { int f, l, i; bool fwd; };
    for (bool changed = true; changed;) {
      changed = false;
      std::map<Key, std::vector<Ref>> uses;
      for (size_t f = 0; f < M_.faces.size(); ++f) for (size_t l = 0; l < M_.faces[f].loops.size(); ++l) for (size_t i = 0; i < M_.faces[f].loops[l].size(); ++i) {
        const HalfEdge& e = M_.faces[f].loops[l][i];
        if (e.kind == EKind::Closed) continue;
        bool fwd; const Key k = keyOf(e, fwd); uses[k].push_back({(int)f, (int)l, (int)i, fwd});
      }
      for (auto& [k, u] : uses) {
        Ref a = u[0], b = u[0]; bool pair = false;
        auto wedgeOf = [&](const Ref& r) { return M_.faces[r.f].loops[r.l][r.i].wedge; };
        if (u.size() == 2) pair = u[0].fwd != u[1].fwd && sameSurface(M_.faces[u[0].f], M_.faces[u[1].f]) && wedgeOf(u[0]) == wedgeOf(u[1]), b = u[1];  // (wedge: not across a line along which a sheet cut the face)
        else if (sheet_)  // (the two sides of a sheet lie on one curve: each side joins up by itself)
          for (size_t x = 0; x < u.size() && !pair; ++x) for (size_t y = x + 1; y < u.size() && !pair; ++y) if (u[x].fwd != u[y].fwd && sameSurface(M_.faces[u[x].f], M_.faces[u[y].f]) && M_.faces[u[x].f].loops[u[x].l][u[x].i].wedge == M_.faces[u[y].f].loops[u[y].l][u[y].i].wedge) { a = u[x]; b = u[y]; pair = true; }  // (not the two parts of a face of A on either side of the sheet: their signs differ)
        if (!pair) continue;
        auto without = [](const std::vector<HalfEdge>& L, int i) { std::vector<HalfEdge> r(L.begin() + i + 1, L.end()); r.insert(r.end(), L.begin(), L.begin() + i); return r; };
        if (a.f == b.f && a.l == b.l) {  // both sides in one loop: it falls apart in two
          if (a.i > b.i) std::swap(a, b);
          auto& L = M_.faces[a.f].loops[a.l];
          std::vector<HalfEdge> x(L.begin() + a.i + 1, L.begin() + b.i), y(L.begin() + b.i + 1, L.end()); y.insert(y.end(), L.begin(), L.begin() + a.i);
          auto& loops = M_.faces[a.f].loops; loops.erase(loops.begin() + a.l);
          if (!x.empty()) loops.push_back(std::move(x));
          if (!y.empty()) loops.push_back(std::move(y));
        } else {  // two loops become one; two faces become one
          std::vector<HalfEdge> j = without(M_.faces[a.f].loops[a.l], a.i), j2 = without(M_.faces[b.f].loops[b.l], b.i);
          j.insert(j.end(), j2.begin(), j2.end());
          M_.faces[a.f].loops[a.l] = std::move(j);
          auto& bl = M_.faces[b.f].loops; bl.erase(bl.begin() + b.l);
          if (a.f != b.f) { auto& al = M_.faces[a.f].loops; al.insert(al.end(), bl.begin(), bl.end()); M_.faces.erase(M_.faces.begin() + b.f); }
          else if (M_.faces[a.f].loops[a.l > b.l ? a.l - 1 : a.l].empty()) { auto& al = M_.faces[a.f].loops; al.erase(al.begin() + (a.l > b.l ? a.l - 1 : a.l)); }
        }
        changed = true; break;
      }
    }
    // a sphere whose faces all merged into one without boundary stays as a face without loops; other faces need a boundary
    for (const MFace& f : M_.faces) if (f.loops.empty() && (f.patch >= 0 || (f.sph < 0 && f.tor < 0))) internal("a face without boundary after joining patches");  // (a whole torus arrives so when it is passed through)
  }

  // ------------------------------------------------------------ geometry of the surfaces
  Tri triSurf(int g) const { return isPatchId(g) ? patchTri(g - NPATCH) : isPlaneId(g) ? triOf(planes_[g].n, planes_[g].d) : isTorusId(g) ? triOf(tori_[g - TORUS]) : triOf(quad_[g - CURVED]); }
  // (M5) The implicit equation of the algebraic surface a NURBS patch lies on (the patch is a piece of it): with it, the
  // curve in which another patch meets this one is a polynomial curve in that patch's chart. Low degrees only.
  mutable std::map<int, Tri> patchTri_;
  static int& maxImplicitDegree() { static int v = std::getenv("GEONEL_IMPLICIT") ? std::atoi(std::getenv("GEONEL_IMPLICIT")) : 6; return v; }
  const Tri& patchTri(int i) const {
    auto it = patchTri_.find(i); if (it != patchTri_.end()) return it->second;
    const BezierPatch& bp = npat_[i]; const auto pw = bp.power(); BiPoly N[3], D;
    for (int k = 0; k < 4; ++k) { std::vector<Poly> rows; for (int b = 0; b <= bp.dv; ++b) { std::vector<Q> cs; for (int a = 0; a <= bp.du; ++a) cs.push_back(pw[k][a][b]); rows.push_back(Poly(cs)); } (k < 3 ? N[k] : D) = BiPoly(rows); }
    // (the patches of one surface - the 16 of a torus of revolution - share its equation: an equation found for another
    // patch that vanishes on this one is this one's too, both being irreducible surfaces. Checked exactly, and much
    // cheaper than the linear algebra.)
    for (const auto& known : patchTri_) if (pullBack(known.second, N, D).isZero()) { const Tri G0 = known.second; return patchTri_.emplace(i, G0).first->second; }
    Tri G; if (!implicitize(N, D, maxImplicitDegree(), G)) throw BoolError("unsupported", "a NURBS patch without an implicit equation of low degree (NURBS x NURBS)");
    return patchTri_.emplace(i, std::move(G)).first->second;
  }
  // do patches i and j belong to different operands (then their curve of intersection matters)?
  // ... or does an edge of an operand run along the curve in which the two meet (a result of an earlier Boolean of two solids with patches)?
  mutable bool patchPairsBuilt_ = false; mutable std::set<std::pair<int, int>> patchPairs_;
  bool patchesOfDifferentSolids(int i, int j) const {
    if (!patchPairsBuilt_) {
      patchPairsBuilt_ = true;
      for (int si = 0; si < 2; ++si) for (const auto& ta : S_[si]->torics) {
        std::vector<int> ps; bool side = false;
        for (const auto& r : ta.through) { if (r.kind == 7) side = true; if (r.kind == 6 && r.idx >= 0 && r.idx < (int)patMap_[si].size() && patMap_[si][r.idx] >= 0) ps.push_back(patMap_[si][r.idx]); }
        if (side) continue;
        for (int a : ps) for (int b : ps) if (a != b) patchPairs_.insert({a, b});
      }
    }
    if (patchPairs_.count({i, j})) return true;
    bool in[2][2] = {{false, false}, {false, false}};
    for (const PatFace& pf : patFaces_) { if (pf.patch == i) in[0][pf.solid] = true; if (pf.patch == j) in[1][pf.solid] = true; }
    return (in[0][0] && in[1][1]) || (in[0][1] && in[1][0]);
  }
  // The parameters, in the chart of a NURBS patch, of a point of that patch given by its coordinates (no formula: the
  // common zeros of two polynomials that vanish there - m_k(X_k) for two coordinates k, m_k a rational polynomial with
  // the coordinate as a root - of which the one that really is the point is taken). False: not a point of the patch.
  // surfs (optional): surfaces the point is known to lie on - a curve of one of them in this chart with ONE such polynomial is a much smaller system.
  // First the patch's own formulas from a point to its parameters (inverseParameter), when it has them and they do not
  // degenerate at this point; the result is accepted only if it gives the point back exactly.
  struct PatchInverse { std::vector<std::pair<Tri, Tri>> f[2]; };  // per parameter: formulas A / B
  mutable std::map<int, PatchInverse> patchInv_;
  static AlgReal triAt(const Tri& G, const std::array<AlgReal, 3>& X) {
    AlgReal r(Q(0));
    for (const auto& [e, c] : G.t) { AlgReal m(c); for (int k = 0; k < 3; ++k) for (int i = 0; i < e[k]; ++i) m = AlgReal::times(m, X[k]); r = AlgReal::sum(r, m); }
    return r;
  }
  // Can the point (in doubles, good to far better than the margin) lie on patch i? A rational Bezier patch with positive
  // weights lies in the box of its control points, and so does every piece of it after subdivision: when no piece's box
  // (widened by a margin a million times the rounding error) holds the point, the answer is a certain no.
  bool patchMayHold(int i, const double P[3]) const {
    const BezierPatch& bp = npat_[i]; const int nu = bp.du + 1, nv = bp.dv + 1;
    typedef std::vector<std::array<double, 4>> Net;
    Net net((size_t)nu * nv); for (int a = 0; a < nu; ++a) for (int b = 0; b < nv; ++b) for (int k = 0; k < 4; ++k) net[(size_t)a * nv + b][k] = bp.at(a, b)[k].toDouble();
    double size = 0; for (const auto& h : net) for (int k = 0; k < 3; ++k) size = std::max(size, std::fabs(h[k] / h[3]));
    const double margin = 1e-7 * (1 + size);
    auto holds = [&](const Net& n) { for (int k = 0; k < 3; ++k) { double lo = 1e300, hi = -1e300; for (const auto& h : n) { const double v = h[k] / h[3]; lo = std::min(lo, v); hi = std::max(hi, v); } if (P[k] < lo - margin || P[k] > hi + margin) return false; } return true; };
    auto splitU = [&](const Net& n, Net& L, Net& R) {  // de Casteljau at 1/2 in the first parameter
      L = n; R = n;
      for (int b = 0; b < nv; ++b) { std::vector<std::array<double, 4>> col(nu); for (int a = 0; a < nu; ++a) col[a] = n[(size_t)a * nv + b];
        for (int lvl = 0; lvl < nu; ++lvl) { L[(size_t)lvl * nv + b] = col[0]; R[(size_t)(nu - 1 - lvl) * nv + b] = col[nu - 1 - lvl]; for (int a = 0; a + 1 < nu - lvl; ++a) for (int k = 0; k < 4; ++k) col[a][k] = 0.5 * (col[a][k] + col[a + 1][k]); } }
    };
    auto splitV = [&](const Net& n, Net& L, Net& R) {
      L = n; R = n;
      for (int a = 0; a < nu; ++a) { std::vector<std::array<double, 4>> row(nv); for (int b = 0; b < nv; ++b) row[b] = n[(size_t)a * nv + b];
        for (int lvl = 0; lvl < nv; ++lvl) { L[(size_t)a * nv + lvl] = row[0]; R[(size_t)a * nv + nv - 1 - lvl] = row[nv - 1 - lvl]; for (int b = 0; b + 1 < nv - lvl; ++b) for (int k = 0; k < 4; ++k) row[b][k] = 0.5 * (row[b][k] + row[b + 1][k]); } }
    };
    std::vector<Net> cur{net};
    for (int depth = 0; depth < 16; ++depth) {
      std::vector<Net> next;
      for (const Net& n : cur) { if (!holds(n)) continue; Net a, b; if (depth % 2 == 0) splitU(n, a, b); else splitV(n, a, b); next.push_back(std::move(a)); next.push_back(std::move(b)); }
      if (next.empty()) return false;
      if (next.size() > 256) return true;  // (too many pieces still near the point: not settled this way)
      cur = std::move(next);
    }
    return true;
  }
  // onSurface = false: M is not known to lie on the patch's surface (a vertex of the other solid): the parameters the
  // formulas give are then accepted only if they give the point back exactly.
  bool patchToChart(const PD& pd, const std::array<AlgReal, 3>& M, AlgReal& x, AlgReal& y, const std::set<int>* surfs = nullptr, bool onSurface = true) const {
    workCheck();
    const GPatch& pt = pd.geo;
    // the curve in the chart on which the points with coordinate k equal to M's lie (M's coordinate with all its conjugates)
    auto eqOf = [&](int k) {
      BiPoly E;
      if (M[k].isRational()) E = pt.N[k] - scaled(pt.D, M[k].lo());
      else { const Poly m = squareFree(resultantY(BiPoly::ofY(M[k].basePoly()), BiPoly::X() - BiPoly::ofY(M[k].inBase()))); BiPoly r, dp = BiPoly::constant(Q(1)); for (int i = m.deg(); i >= 0; --i) { r = r * pt.N[k] + scaled(dp, m.c[i]); dp = dp * pt.D; } E = r; }
      return E;
    };
    { const double P[3] = {M[0].toDouble(), M[1].toDouble(), M[2].toDouble()}; if (!patchMayHold(pt.surf - NPATCH, P)) return false; }
    {
      auto it = patchInv_.find(pt.surf);
      if (it == patchInv_.end()) {
        PatchInverse pi;
        for (int k = 0; k < 2; ++k) {
          std::vector<std::pair<Tri, Tri>> cand; inverseParameter(pt.N, pt.D, k == 1, 3, cand);
          // kept: the formulas that are identities on the surface - x B(X(x, y)) - A(X(x, y)) is the zero polynomial (exact)
          for (auto& ab : cand) if (((k ? BiPoly::Y() : BiPoly::X()) * pullBack(ab.second, pt.N, pt.D) - pullBack(ab.first, pt.N, pt.D)).isZero()) pi.f[k].push_back(std::move(ab));
        }
        it = patchInv_.emplace(pt.surf, std::move(pi)).first;
      }
      // (numbers of a field of high degree: decided by their enclosures - an exact test for zero is slow there. A formula
      // whose denominator cannot be told from zero is not used; a parameter that cannot be told from a side of the square
      // is left to the exact way below.)
      auto apart = [](const AlgReal& v, const Q& c) { for (int i = 0; i < 40; ++i) { if (v.hi() < c) return -1; if (c < v.lo()) return 1; if (v.isRational()) return v.cmp(c); v.tighten(); } return 0; };
      AlgReal par[2]; bool got[2] = {false, false}, sure = true;
      for (int k = 0; k < 2; ++k) for (const auto& ab : it->second.f[k]) {
        const AlgReal bv = triAt(ab.second, M);
        if (apart(bv, Q(0)) == 0) continue;
        par[k] = algDivide(triAt(ab.first, M), bv); got[k] = true; break;
      }
      if (got[0] && got[1]) {
        // M is a point of the algebraic surface (every caller knows that: it lies on a curve of this patch's surface), so
        // these are its parameters there; it is a point of the patch when they lie in the square
        const Q lo[2] = {pt.X0, pt.Y0}, hi[2] = {pt.X1, pt.Y1}; bool outside = false;
        for (int k = 0; k < 2; ++k) { const int a = apart(par[k], lo[k]), b = apart(par[k], hi[k]); if (a < 0 || b > 0) outside = true; if (a == 0 || b == 0) sure = false; }
        if (outside) return false;
        if (!onSurface) {
          // (first in doubles: a point off the surface is told apart there, and the exact comparison is slow)
          const V3 Xd = pointAt(pt, Q::fromDouble(par[0].toDouble()), Q::fromDouble(par[1].toDouble()));
          for (int k = 0; k < 3; ++k) if (std::fabs(Xd[k].toDouble() - M[k].toDouble()) > 1e-6 * (1 + std::fabs(M[k].toDouble()))) return false;
          const std::array<AlgReal, 3> X = pointAt(pt, par[0], par[1]); for (int k = 0; k < 3; ++k) if (AlgReal::cmp(X[k], M[k]) != 0) return false;
        }
        if (sure) { x = par[0]; y = par[1]; return true; }
        if (par[0].cmp(lo[0]) >= 0 && par[0].cmp(hi[0]) <= 0 && par[1].cmp(lo[1]) >= 0 && par[1].cmp(hi[1]) <= 0) { x = par[0]; y = par[1]; return true; }
        return false;
      }
      // One parameter is known, the other has no formula at this point (a line along which the surface passes through
      // itself: two parameter values give one point - the node of an extruded cubic). The point lies on the line
      // "known parameter = that value" of the chart, and on a curve it is known to lie on: a small system.
      if (!onSurface) return false;  // (no formula there: such a vertex is not looked for)
      if (surfs && (got[0] != got[1])) {
        const int k = got[0] ? 0 : 1; const AlgReal& v = par[k];
        const Poly m = v.isRational() ? Poly({Q(0) - v.lo(), Q(1)}) : squareFree(resultantY(BiPoly::ofY(v.basePoly()), BiPoly::X() - BiPoly::ofY(v.inBase())));
        const BiPoly line = k == 0 ? BiPoly::ofX(m) : BiPoly::ofY(m); bool tried = false;
        // (the point also lies on the curve of each of its coordinates: with one of them as a third curve, its x is built
        // in a field of low degree - see solveSystem)
        BiPoly E3; bool has3 = false; for (int k3 = 0; k3 < 3 && !has3; ++k3) { E3 = eqOf(k3); has3 = !E3.isZero(); }
        for (const GComp& c : pd.comps) {
          bool on = false; for (int g : c.labels) if (surfs->count(g)) on = true;
          if (!on) continue;
          std::vector<Pt2> pts; try { pts = solveSystem(c.F, line, nullptr, has3 ? &E3 : nullptr); } catch (const NotCoprime&) { continue; }
          tried = true;
          for (const Pt2& q : pts) {
            if (AlgReal::cmp(k == 0 ? q.xw : q.y, v) != 0 || !inWindow(pt, q)) continue;
            const std::array<AlgReal, 3> X = pointAt(pt, q.x, q.y);
            if (AlgReal::cmp(X[0], M[0]) == 0 && AlgReal::cmp(X[1], M[1]) == 0 && AlgReal::cmp(X[2], M[2]) == 0) { x = q.x; y = q.y; return true; }
          }
        }
        if (tried) return false;
      }
    }
    if (surfs) {
      bool hinted = false;
      for (const GComp& c : pd.comps) {
        bool on = false; for (int g : c.labels) if (surfs->count(g)) on = true;
        if (!on) continue;
        hinted = true;
        for (int k = 0; k < 3; ++k) {
          const BiPoly E = eqOf(k);
          if (E.isZero()) continue;
          // The x of the point is a zero of the resultant for every coordinate: the zeros of this one that lie outside the
          // window are dropped, and the others are built as zeros of the common factor with the resultant for the next coordinate
          // (most of the time went there: a patch without a rational inverse - a sphere of revolution - is asked this way)
          BiPoly E2; bool has2 = false;
          for (int k2 = k + 1; k2 < 3 && !has2; ++k2) { E2 = eqOf(k2); has2 = !E2.isZero(); }
          const std::function<bool(const AlgReal&)> keep = [&](const AlgReal& xi) { return xi.cmp(pt.X0) >= 0 && xi.cmp(pt.X1) <= 0; };
          std::vector<Pt2> pts; try { pts = solveSystem(c.F, E, &keep, has2 ? &E2 : nullptr); } catch (const NotCoprime&) { continue; }
          for (const Pt2& q : pts) {
            if (!inWindow(pt, q)) continue;
            const std::array<AlgReal, 3> X = pointAt(pt, q.x, q.y);
            if (AlgReal::cmp(X[0], M[0]) == 0 && AlgReal::cmp(X[1], M[1]) == 0 && AlgReal::cmp(X[2], M[2]) == 0) { x = q.x; y = q.y; return true; }
          }
          break;  // (one coordinate that gives a finite system settles it for this curve)
        }
      }
      if (hinted) return false;
    }
    auto eq = [&](int k) {
      if (M[k].isRational()) return pt.N[k] - scaled(pt.D, M[k].lo());
      const Poly m = squareFree(resultantY(BiPoly::ofY(M[k].basePoly()), BiPoly::X() - BiPoly::ofY(M[k].inBase())));
      BiPoly r, dp = BiPoly::constant(Q(1));
      for (int i = m.deg(); i >= 0; --i) { r = r * pt.N[k] + scaled(dp, m.c[i]); dp = dp * pt.D; }
      return r;
    };
    static const int pairs[3][2] = {{0, 1}, {0, 2}, {1, 2}};
    for (const auto& pr : pairs) {
      const BiPoly E1 = eq(pr[0]), E2 = eq(pr[1]);
      if (E1.isZero() || E2.isZero()) continue;
      std::vector<Pt2> pts; try { pts = solveSystem(E1, E2); } catch (const NotCoprime&) { continue; }
      for (const Pt2& q : pts) {
        if (!inWindow(pt, q)) continue;
        const std::array<AlgReal, 3> X = pointAt(pt, q.x, q.y);
        if (AlgReal::cmp(X[0], M[0]) == 0 && AlgReal::cmp(X[1], M[1]) == 0 && AlgReal::cmp(X[2], M[2]) == 0) { x = q.x; y = q.y; return true; }
      }
      return false;
    }
    return false;
  }
  V3 normalAt(int g, const V3& X) const {  // the reference normal: of a plane its stored normal, of a curved surface away from the axis / centre
    if (isPlaneId(g)) return planes_[g].n;
    if (isTorusId(g)) { const Torus& t = tori_[g - TORUS]; const V3 w = X - t.c; const Q aa = dot(t.a, t.a); return w * (aa * (dot(w, w) + t.R * t.R - t.r * t.r)) - (w * aa - t.a * dot(w, t.a)) * (Q(2) * t.R * t.R); }
    const int q = g - CURVED;
    if (q < K_) { const Cylinder& cy = cyls_[q]; const V3 w = X - cy.c; return w * dot(cy.a, cy.a) - cy.a * dot(w, cy.a); }
    if (q < KJ_) return X - sphs_[q - K_].c;
    const Cone& co = cones_[q - KJ_]; const V3 w = X - co.v; return w * dot(co.a, co.a) - co.a * ((Q(1) + co.k) * dot(w, co.a));
  }
  void rangeOver(const V3& l, const Q& l0, double& lo, double& hi) const {  // of l0 + l.X over the box of the operands
    lo = 1e300; hi = -1e300;
    for (int m = 0; m < 8; ++m) { double v = l0.toDouble(); for (int c = 0; c < 3; ++c) v += l[c].toDouble() * ((m >> c) & 1 ? ghi_[c] : glo_[c]); lo = std::min(lo, v); hi = std::max(hi, v); }
  }
  static Q below(double v) { return Q::fromDouble(std::floor(v * 4 - 1) / 4); }
  static Q above(double v) { return Q::fromDouble(std::ceil(v * 4 + 1) / 4); }
  int seamPlaneOf(const Plane& pl) {  // the number of this plane; a new plane gets its row of conics
    PKey key = canonPlane(pl);
    auto it = planeId_.find(key);
    if (it != planeId_.end()) return it->second;
    const int id = (int)planes_.size(); planes_.push_back(key); planeId_.emplace(key, id); onPlane_.emplace_back();
    return id;
  }
  static Poly mirrored(const Poly& p) { std::vector<Q> c = p.c; for (size_t i = 1; i < c.size(); i += 2) c[i] = Q(0) - c[i]; return Poly(c); }  // p(-x)
  static Poly inverted(const Poly& p, int d) { std::vector<Q> c(d + 1); for (int i = 0; i <= p.deg(); ++i) c[d - i] = (i & 1) ? Q(0) - p.c[i] : p.c[i]; return Poly(c); }  // x^d p(-1/x)

  // ------------------------------------------------------------ root charts: exact intervals
  static QI qi(const Q& v) { return QI{v, v}; }
  static QI qneg(const QI& a) { return QI{Q(0) - a.hi, Q(0) - a.lo}; }
  static QI qsub(const QI& a, const QI& b) { return a + qneg(b); }
  // G (d < 0) or its partial derivative by coordinate d, over a box
  static QI triRange(const Tri& G, const QI X[3], int d) {
    QI r = qi(Q(0));
    for (const auto& [e, c] : G.t) {
      std::array<int, 3> f = e; Q k = c;
      if (d >= 0) { if (f[d] == 0) continue; k = k * Q(f[d]); --f[d]; }
      QI m = qi(k);
      for (int a = 0; a < 3; ++a) for (int i = 0; i < f[a]; ++i) m = m * X[a];
      r = r + m;
    }
    return r;
  }
  // the same range through the mean value form about the centre of the box (tight for small boxes)
  static QI triMean(const Tri& G, const QI X[3]) {
    V3 c; for (int k = 0; k < 3; ++k) c[k] = (X[k].lo + X[k].hi) * Q::half();
    const QI C[3] = {qi(c[0]), qi(c[1]), qi(c[2])}; QI r = triRange(G, C, -1);
    for (int k = 0; k < 3; ++k) { const Q e = X[k].hi - c[k]; if (e.sign() != 0) r = r + triRange(G, X, k) * QI{Q(0) - e, e}; }
    return r;
  }
  static Q triAt(const Tri& G, const V3& p, int d) { const QI X[3] = {qi(p[0]), qi(p[1]), qi(p[2])}; return triRange(G, X, d).lo; }
  // rationals lo <= sqrt(v) <= hi with hi - lo <= 2^-bits * hi (v > 0); both with short denominators
  static QI sqrtBounds(const Q& v, int bits) {
    double s = std::sqrt(v.toDouble());
    Q a = (std::isfinite(s) && s > 0) ? Q::fromDouble(s) : (v > Q(1) ? v : Q(1));
    for (int it = 0; it < 200; ++it) {
      a = (a + v / a) * Q::half();  // (now a >= sqrt(v) >= v / a)
      Q lo = v / a, hi = a;
      int e = 0; std::frexp(hi.toDouble(), &e);
      const int m = std::max(0, bits + 3 - e);
      const BigInt sc = BigInt::pow2((unsigned)m);
      lo = Q((lo.n * sc) / lo.d, sc); hi = Q((hi.n * sc) / hi.d + BigInt(1), sc);  // rounded outwards to m binary places
      if (!((hi - lo) * Q(BigInt::pow2((unsigned)bits), BigInt(1)) > hi)) return QI{lo, hi};
      a = hi;
    }
    internal("no enclosure of a square root");
  }
  // +1 / -1: normalAt is a positive / negative multiple of the gradient of the surface's polynomial
  int gradSign(int g) const {
    const Tri G = triSurf(g);
    for (int j = 1; j < 40; ++j) {
      const V3 Y(Q(j) + Q(1, 3), Q(2 * j) - Q(1, 7), Q(3 * j) + Q(2, 5)); const V3 n = normalAt(g, Y);
      const int sg = (n[0] * triAt(G, Y, 0) + n[1] * triAt(G, Y, 1) + n[2] * triAt(G, Y, 2)).sign();
      if (sg != 0) return sg;
    }
    internal("no regular point found for a surface");
  }
  // Is the root chart counter-clockwise seen from outside? Decided at one rational chart point with exact intervals.
  int rootChartSign(const GPatch& pt) const {
    const Tri G = triSurf(pt.surf); const int gs = gradSign(pt.surf);
    // The points tried: first fixed parts of the window; then points that close in on the middle of the window, each
    // round at half the distance. (The window is wider than the part where the chart is defined - the radicand rq is
    // positive there - by a fixed 1/4 .. 1/2 of a unit (above()), whatever the size of the surface: of a ball or a
    // cylinder much smaller than that, the fixed parts all fall outside. The middle of the window in x - of a ball
    // also in y - is the middle of that part, and rq does not depend on y otherwise: every root chart has the form
    // rq = c - a x^2 (- y^2) with c, a > 0; so the rounds reach it, however small. Which point is taken changes
    // nothing in the answer: the sign is the same over the whole chart, and it is decided exactly at the point.)
    const Q xc = (pt.X0 + pt.X1) * Q::half(), yc = (pt.Y0 + pt.Y1) * Q::half(); Q sc(1);
    for (int att = 0; att < 40 + 2 * 1100; ++att) {
      Q x, y;
      if (att < 40) { x = pt.X0 + (pt.X1 - pt.X0) * Q(5 + att, 13 + 2 * att); y = pt.Y0 + (pt.Y1 - pt.Y0) * Q(4 + att, 13 + 3 * att); }
      else {
        if (att % 2 == 0) sc = sc * Q::half();
        x = xc + (pt.X1 - pt.X0) * sc * (att % 2 ? Q(-2, 7) : Q(3, 11)); y = yc + (pt.Y1 - pt.Y0) * sc * (att % 2 ? Q(3, 13) : Q(-2, 9));
      }
      const Q q0 = pt.rq.at(x, y), d = pt.D.at(x, y);
      if (q0.sign() <= 0 || d.sign() == 0) continue;
      const Q dx = pt.D.dX().at(x, y), dy = pt.D.dY().at(x, y), qx = pt.rq.dX().at(x, y), qy = pt.rq.dY().at(x, y);
      for (int bits = 40; bits <= 640; bits *= 2) {
        QI w = sqrtBounds(q0, bits); if (pt.sheet < 0) w = qneg(w);
        QI Tx[3], Ty[3], X[3];
        for (int k = 0; k < 3; ++k) {
          const Q n = pt.N[k].at(x, y), v = pt.V[k].at(x, y);
          const QI P = qi(n) + w * qi(v);
          // 2 w D^2 times the partial derivative of X (a positive multiple for both, taken together)
          Tx[k] = (qi(Q(2)) * w) * qsub((qi(pt.N[k].dX().at(x, y)) + w * qi(pt.V[k].dX().at(x, y))) * qi(d), P * qi(dx)) + qi(qx * v * d);
          Ty[k] = (qi(Q(2)) * w) * qsub((qi(pt.N[k].dY().at(x, y)) + w * qi(pt.V[k].dY().at(x, y))) * qi(d), P * qi(dy)) + qi(qy * v * d);
          X[k] = P * qi(Q(1) / d);
        }
        QI s = qi(Q(0));
        for (int k = 0; k < 3; ++k) { const int i = (k + 1) % 3, j = (k + 2) % 3; s = s + qsub(Tx[i] * Ty[j], Tx[j] * Ty[i]) * triRange(G, X, k); }
        if (excludesZero(s)) return (s.lo.sign() > 0 ? 1 : -1) * gs;
      }
    }
    internal("no regular point found in a chart");
  }
  // The point of a root chart at (x, y) is not rational. Two rational points next to it, one on either side of the
  // surface, such that no surface that carries a face separates them from it: `above` on the side of the reference normal.
  // (A box around the point in which the surface is a graph over two coordinates, checked with exact intervals.)
  bool rootProxies(const PD& pd, const Q& x, const Q& y, V3& below, V3& above) const {
    const GPatch& pt = pd.geo; const Q q0 = pt.rq.at(x, y), d = pt.D.at(x, y);
    if (q0.sign() <= 0 || d.sign() == 0) return false;
    V3 P0, V0; Q vmax(0);
    for (int k = 0; k < 3; ++k) { P0[k] = pt.N[k].at(x, y) / d; V0[k] = pt.V[k].at(x, y) / d; const Q a = V0[k].sign() < 0 ? Q(0) - V0[k] : V0[k]; if (a > vmax) vmax = a; }
    const Tri G = triSurf(pt.surf); const int gs = pd.gsign;
    // (the first box: 1/64 of the size of the operands, then 1/8 of the last one each round. The size, not the padded box
    // nor at least 1: with operands much smaller than the unit every round would be spent on boxes larger than the operands.)
    const double scale = gsize_;
    for (int it = 0; it < 24; ++it) {
      const Q eps = Q::fromDouble(std::ldexp(scale, -6 - 3 * it));
      QI w; for (int bits = 24 + 3 * it;; bits += 16) { w = sqrtBounds(q0, bits); if (!((w.hi - w.lo) * vmax * Q(64) > eps)) break; if (bits > 4000) return false; }
      if (pt.sheet < 0) w = qneg(w);
      const Q wm = (w.lo + w.hi) * Q::half();
      V3 Xc; QI B[3];
      for (int k = 0; k < 3; ++k) Xc[k] = P0[k] + wm * V0[k];
      int kk = 0; double best = -1; int sk = 0;
      for (int k = 0; k < 3; ++k) { const Q gk = triAt(G, Xc, k); const double a = std::fabs(gk.toDouble()); if (a > best) { best = a; kk = k; sk = gk.sign() * gs; } }
      if (sk == 0) continue;
      // the box is long in the direction kk in which the surface is steepest, and narrow in the other two: the surface cannot reach its two ends
      for (int k = 0; k < 3; ++k) { const Q e = k == kk ? eps : eps * Q(1, 8); B[k] = QI{Xc[k] - e, Xc[k] + e}; }
      if (!excludesZero(triRange(G, B, kk))) continue;                      // a graph over the other two coordinates
      QI F[3] = {B[0], B[1], B[2]};
      const Q out = Xc[kk] + (sk > 0 ? eps : Q(0) - eps), in = Xc[kk] - (sk > 0 ? eps : Q(0) - eps);
      F[kk] = qi(out); { const QI r = triMean(G, F); if (!(gs > 0 ? r.lo.sign() > 0 : r.hi.sign() < 0)) continue; }  // the whole face on the outer side
      F[kk] = qi(in); { const QI r = triMean(G, F); if (!(gs > 0 ? r.hi.sign() < 0 : r.lo.sign() > 0)) continue; }   // the whole face on the inner side
      bool clear = true;
      for (const Tri& O : pd.others) if (!excludesZero(triMean(O, B))) { clear = false; break; }
      if (!clear) continue;
      above = Xc; above[kk] = out; below = Xc; below[kk] = in;
      return true;
    }
    return false;
  }
  // G((N + w V) / D) * D^deg = A + w B, with w^2 = rq
  static void pullBackRoot(const Tri& G, const GPatch& pt, BiPoly& A, BiPoly& B) {
    struct Pr { BiPoly a, b; };
    auto mul = [&](const Pr& x, const Pr& y) { return Pr{x.a * y.a + pt.rq * x.b * y.b, x.a * y.b + x.b * y.a}; };
    std::vector<Pr> pw[3]; std::vector<BiPoly> pd{BiPoly::constant(Q(1))};
    for (int k = 0; k < 3; ++k) { pw[k].push_back(Pr{BiPoly::constant(Q(1)), BiPoly()}); for (int i = 1; i <= G.deg; ++i) pw[k].push_back(mul(pw[k].back(), Pr{pt.N[k], pt.V[k]})); }
    for (int i = 1; i <= G.deg; ++i) pd.push_back(pd.back() * pt.D);
    A = BiPoly(); B = BiPoly();
    for (const auto& [e, c] : G.t) {
      const Pr m = mul(mul(pw[0][e[0]], pw[1][e[1]]), pw[2][e[2]]); const BiPoly& dd = pd[G.deg - e[0] - e[1] - e[2]];
      A = A + scaled(m.a * dd, c); B = B + scaled(m.b * dd, c);
    }
  }
  // A point of a root chart: which of the surfaces in `labels` really pass through it on this sheet, and its coordinates.
  // False: the point is outside the patch, or `labels` is not empty and all of them are ghosts.
  bool rootVertex(const PD& pd, const AlgReal& x, const AlgReal& y, const std::vector<int>& labels, std::vector<int>& real, std::array<AlgReal, 3>* X, bool force = false) const {
    const GPatch& pt = pd.geo; const int sq = signAt(pt.rq, x, y);
    if (sq < 0) return false;
    bool haveW = sq == 0; AlgReal w(Q(0));
    for (int g : labels) {
      if (g < GHOST) { real.push_back(g); continue; }
      const int o = g - GHOST; const auto& ab = pd.rtest.at(o); const int sA = signAt(ab.first, x, y);
      if (sq == 0) { if (sA == 0) real.push_back(o); continue; }
      const int sB = signAt(ab.second, x, y);
      if (sB == 0) { if (sA == 0) real.push_back(o); continue; }  // (both sheets pass through the surface here)
      if (sA * sB != -pt.sheet) continue;
      real.push_back(o);
      if (!haveW && X) { w = algDivide(valueAt(ab.first, x, y), valueAt(ab.second, x, y)).affine(Q(0), Q(-1)); haveW = true; }
    }
    std::sort(real.begin(), real.end()); real.erase(std::unique(real.begin(), real.end()), real.end());
    if (!labels.empty() && real.empty() && !force) return false;
    if (!X) return true;
    AlgReal xx = x, yy = y; AlgReal v[3]; bool flat = true;
    for (int k = 0; k < 3; ++k) { v[k] = valueAt(pt.V[k], xx, yy); if (v[k].sign() != 0) flat = false; }
    if (flat) w = AlgReal(Q(0));  // (the apex of a cone: the same point on every ruling)
    else if (!haveW) {            // no surface gives w as a quotient: the square root joins the field of the point
      if (!withSqrt(valueAt(pt.rq, xx, yy), pt.sheet, {&xx, &yy}, w)) internal("a point of a chart outside its patch");
      for (int k = 0; k < 3; ++k) v[k] = valueAt(pt.V[k], xx, yy);
    }
    const AlgReal inv = algInverse(valueAt(pt.D, xx, yy));
    for (int k = 0; k < 3; ++k) (*X)[k] = AlgReal::times(AlgReal::sum(valueAt(pt.N[k], xx, yy), AlgReal::times(w, v[k])), inv);
    return true;
  }
  // a point strictly inside a piece
  Pt2 sampleOn(const PD& pd, int piece) const {
    const Cad& cad = pd.cad; const CadPiece& pc = cad.pieces[piece]; Pt2 m;
    auto mid = [](const AlgReal& a, const AlgReal& b) { return AlgReal(AlgReal::cmp(a, b) < 0 ? AlgReal::between(a, b) : AlgReal::between(b, a)); };
    if (pc.curve < 0) { m.x = m.xw = cad.walls[pc.wall]; m.y = mid(cad.verts[pc.vS].y, cad.verts[pc.vE].y); }
    else if (windowLine(pd, piece)) { m.x = m.xw = mid(cad.verts[pc.vS].xw, cad.verts[pc.vE].xw); m.y = AlgReal(pc.curve == cad.top ? pd.geo.Y1 : pd.geo.Y0); }
    else m = cad.pointOn(piece);  // (also an arc from elsewhere: its height function answers)
    return m;
  }
  // the point of the surface at a chart point inside a piece
  std::array<AlgReal, 3> pointOnPiece(const PD& pd, int piece, const Pt2& m) const {
    if (!pd.geo.root) return pointAt(pd.geo, m.x, m.y);
    std::vector<int> real; std::array<AlgReal, 3> X;
    if (!rootVertex(pd, m.x, m.y, labelsOf(pd, piece), real, &X)) internal("a point of a ghost curve was asked for");
    return X;
  }

  std::vector<GPatch> makePatches(int g) {
    std::vector<GPatch> out;
    const BiPoly X = BiPoly::X(), Y = BiPoly::Y();
    auto K = [](const Q& v) { return BiPoly::constant(v); };
    if (isPlaneId(g)) {
      GPatch pt; pt.surf = g; pt.kind = 0;
      const V3& n = planes_[g].n; int ml = 0;
      for (int c = 1; c < 3; ++c) if (std::fabs(n[c].toDouble()) < std::fabs(n[ml].toDouble())) ml = c;
      pt.O = n * (planes_[g].d / dot(n, n)); pt.p1 = cross(n, V3(Q(ml == 0), Q(ml == 1), Q(ml == 2))); pt.p2 = cross(n, pt.p1);
      // scale the directions to a length near one, so that the window is not distorted
      for (V3* p : {&pt.p1, &pt.p2}) { const double len = std::sqrt(dot(*p, *p).toDouble()); int e; std::frexp(len, &e); *p = *p * Q::fromDouble(std::ldexp(1.0, -e + 1)); }
      for (int k = 0; k < 3; ++k) pt.N[k] = K(pt.O[k]) + K(pt.p1[k]) * X + K(pt.p2[k]) * Y;
      pt.D = K(Q(1));
      double lo, hi;
      rangeOver(pt.p1 * (Q(1) / dot(pt.p1, pt.p1)), Q(0) - dot(pt.O, pt.p1) / dot(pt.p1, pt.p1), lo, hi); pt.X0 = below(lo); pt.X1 = above(hi);
      rangeOver(pt.p2 * (Q(1) / dot(pt.p2, pt.p2)), Q(0) - dot(pt.O, pt.p2) / dot(pt.p2, pt.p2), lo, hi); pt.Y0 = below(lo); pt.Y1 = above(hi);
      out.push_back(std::move(pt));
      return out;
    }
    if (isPatchId(g)) {  // (M5) a NURBS patch is its own chart: X = N(s, t) / D(s, t) on the unit square, counter-clockwise for the normal dX/ds x dX/dt
      GPatch pt; pt.surf = g; pt.kind = 5; const BezierPatch& bp = npat_[g - NPATCH];
      { int poles = 0; for (int k = 0; k < 4; ++k) if (pside_[g - NPATCH][k].point) { ++poles; pt.rot = (4 - k) % 4; pt.collapsedBottom = true; }  // (the chart is turned so that the pole is its bottom)
        if (poles > 1) throw BoolError("unsupported", "a NURBS patch with two sides collapsed to points"); }
      const auto pw = bp.power();
      // s and t as polynomials of the chart's (x, y)
      const BiPoly one = K(Q(1)), Sx = pt.rot == 0 ? X : pt.rot == 1 ? Y : pt.rot == 2 ? one - X : one - Y, Tx = pt.rot == 0 ? Y : pt.rot == 1 ? one - X : pt.rot == 2 ? one - Y : X;
      for (int k = 0; k < 4; ++k) {
        BiPoly r;  // the sum of pw[k][a][b] s^a t^b, by Horner in s and in t
        for (int a = bp.du; a >= 0; --a) { BiPoly row; for (int b = bp.dv; b >= 0; --b) row = row * Tx + K(pw[k][a][b]); r = r * Sx + row; }
        (k < 3 ? pt.N[k] : pt.D) = r;
      }
      pt.X0 = Q(0); pt.X1 = Q(1); pt.Y0 = Q(0); pt.Y1 = Q(1); pt.seamSides = true;
      out.push_back(std::move(pt));
      return out;
    }
    const int q = g - CURVED;
    // a rational point on the conic gu u^2 + gv v^2 = K, and the curve through it by the slope of the line to it
    auto ratPoint = [](const Q& gu, const Q& gv, const Q& Kc, Q& u0, Q& v0) {
      static const int tries[][2] = {{1, 0}, {0, 1}, {1, 1}, {1, -1}, {1, 2}, {2, 1}, {1, -2}, {2, -1}, {1, 3}, {3, 1}, {2, 3}, {3, 2}, {1, 4}, {4, 1}, {3, 4}, {4, 3}, {1, 5}, {5, 1}, {2, 5}, {5, 2}, {1, 7}, {7, 1}, {5, 12}, {12, 5}, {8, 15}, {15, 8}};
      for (const auto& t : tries) { Q lam; if (rationalSqrt(Kc / (gu * Q(t[0] * t[0]) + gv * Q(t[1] * t[1])), lam)) { u0 = lam * Q(t[0]); v0 = lam * Q(t[1]); return true; } }
      return false;
    };
    if (isTorusId(g)) {  // a torus: both circles in two halves each
      const Torus& T = tori_[g - TORUS]; const Q aa = dot(T.a, T.a);
      // the frame must not depend on how the axis is written (a later Boolean must find the same seams): the axis direction
      // with its first non-zero coordinate equal to one
      V3 ca = T.a; for (int c = 0; c < 3; ++c) if (T.a[c].sign() != 0) { ca = T.a * (Q(1) / T.a[c]); break; }
      int ml = 0; for (int c = 1; c < 3; ++c) if (std::fabs(ca[c].toDouble()) < std::fabs(ca[ml].toDouble())) ml = c;
      const V3 e1 = cross(ca, V3(Q(ml == 0), Q(ml == 1), Q(ml == 2))), e2 = cross(ca, e1); const Q gu = dot(e1, e1), gv = dot(e2, e2);
      Q u1, v1;
      const bool ratDir = ratPoint(gu, gv, Q(1), u1, v1);
      const Poly Us0({Q(0) - gu * u1, Q(-2) * gv * v1, gv * u1}), Vs0({gu * v1, Q(-2) * gu * u1, Q(0) - gv * v1}), Ds0({gu, Q(0), gv});  // the direction (Us e1 + Vs e2) / Ds
      const Poly Xt0({Q(0) - T.r, Q(0), aa * T.r}), Yt0({Q(0), Q(-2) * T.r}), Dt0({Q(1), Q(0), aa});                                  // in the half plane: (Xt, Yt) / Dt on x^2 + aa y^2 = r^2
      if (!ratDir) {  // no rational direction: the big circle by its coordinate u along e1, in two sheets (root chart)
        const V3 n = cross(ca, e1); const int seam = seamPlaneOf(Plane{n, dot(n, T.c)});
        const Q xm = above(1 / std::sqrt(gu.toDouble()));
        for (int sh = 0; sh < 2; ++sh) for (int ht = 0; ht < 2; ++ht) {
          GPatch pt; pt.surf = g; pt.kind = 4; pt.second = sh == 1; pt.second2 = ht == 1; pt.e1 = e1; pt.e2 = e2; pt.gu = gu; pt.gv = gv;
          pt.root = true; pt.sheet = sh ? -1 : 1; pt.seamPlane = seam;
          const BiPoly Xt = BiPoly::ofY(ht ? inverted(Xt0, 2) : Xt0), Yt = BiPoly::ofY(ht ? inverted(Yt0, 2) : Yt0), Dt = BiPoly::ofY(ht ? inverted(Dt0, 2) : Dt0);
          for (int k = 0; k < 3; ++k) { pt.N[k] = K(T.c[k]) * Dt + (K(T.R) * Dt + Xt) * K(e1[k]) * X + K(T.a[k]) * Yt; pt.V[k] = (K(T.R) * Dt + Xt) * K(e2[k]); }
          pt.D = Dt; pt.rq = K(Q(1) / gv) - scaled(X * X, gu / gv); pt.hasMask = true; pt.mask = scaled(pt.rq, Q(-1));
          pt.X0 = Q(0) - xm; pt.X1 = xm; pt.Y0 = Q(-1); pt.Y1 = Q(1);
          out.push_back(std::move(pt));
        }
      } else
      for (int hs = 0; hs < 2; ++hs) for (int ht = 0; ht < 2; ++ht) {
        GPatch pt; pt.surf = g; pt.kind = 4; pt.second = hs == 1; pt.second2 = ht == 1; pt.u1 = u1; pt.v1 = v1; pt.e1 = e1; pt.e2 = e2; pt.gu = gu; pt.gv = gv;
        const BiPoly Us = BiPoly::ofX(hs ? inverted(Us0, 2) : Us0), Vs = BiPoly::ofX(hs ? inverted(Vs0, 2) : Vs0), Ds = BiPoly::ofX(hs ? inverted(Ds0, 2) : Ds0);
        const BiPoly Xt = BiPoly::ofY(ht ? inverted(Xt0, 2) : Xt0), Yt = BiPoly::ofY(ht ? inverted(Yt0, 2) : Yt0), Dt = BiPoly::ofY(ht ? inverted(Dt0, 2) : Dt0);
        for (int k = 0; k < 3; ++k) pt.N[k] = K(T.c[k]) * Ds * Dt + (K(T.R) * Dt + Xt) * (K(e1[k]) * Us + K(e2[k]) * Vs) + K(T.a[k]) * Yt * Ds;
        pt.D = Ds * Dt; pt.X0 = pt.Y0 = Q(-1); pt.X1 = pt.Y1 = Q(1); pt.seamSides = true;
        out.push_back(std::move(pt));
      }
    } else
    if (q >= K_ && q < KJ_) {  // a sphere: two hemispheres, each seen from the opposite pole
      const Sphere& sp = sphs_[q - K_]; Q r;
      const int seam = seamPlaneOf(Plane{V3(Q(0), Q(0), Q(1)), sp.c[2]});
      if (!rationalSqrt(sp.r2, r)) {  // no rational point: the two hemispheres as graphs over the plane of the seam (root chart)
        const Q xm = above(std::sqrt(sp.r2.toDouble()));
        for (int sh = 0; sh < 2; ++sh) {
          GPatch pt; pt.surf = g; pt.kind = 2; pt.second = sh == 1; pt.root = true; pt.sheet = sh ? -1 : 1; pt.seamPlane = seam;
          pt.N[0] = K(sp.c[0]) + X; pt.N[1] = K(sp.c[1]) + Y; pt.N[2] = K(sp.c[2]); pt.V[2] = K(Q(1)); pt.D = K(Q(1));
          pt.rq = K(sp.r2) - X * X - Y * Y; pt.hasMask = true; pt.mask = scaled(pt.rq, Q(-1));
          pt.X0 = pt.Y0 = Q(0) - xm; pt.X1 = pt.Y1 = xm;
          out.push_back(std::move(pt));
        }
      } else
      for (int half = 0; half < 2; ++half) {
        GPatch pt; pt.surf = g; pt.kind = 2; pt.second = half == 1; pt.rad = r; pt.seamPlane = seam;
        const BiPoly S = X * X + Y * Y; pt.D = S + K(Q(1));
        pt.N[0] = K(sp.c[0]) * pt.D + K(r * Q(2)) * X; pt.N[1] = K(sp.c[1]) * pt.D + K(r * Q(2)) * Y;
        pt.N[2] = K(sp.c[2]) * pt.D + scaled(S - K(Q(1)), half == 0 ? r : Q(0) - r);
        pt.X0 = pt.Y0 = Q(-1) - Q(1, 8); pt.X1 = pt.Y1 = Q(1) + Q(1, 8);
        pt.hasMask = true; pt.mask = S - K(Q(1));
        out.push_back(std::move(pt));
      }
    } else {  // a cylinder or a cone: the circle of rulings in two halves
      const RuledFrame& fr = frame_[q]; const bool cone = fr.cone;
      Q u0, v0; const bool found = ratPoint(fr.gu, fr.gv, fr.K, u0, v0);
      // through (u0, v0) with slope tau: u = U/Dn, v = V/Dn
      const Poly U0({Q(0) - fr.gu * u0, Q(-2) * fr.gv * v0, fr.gv * u0}), V0({fr.gu * v0, Q(-2) * fr.gu * u0, Q(0) - fr.gv * v0}), D0({fr.gu, Q(0), fr.gv});
      double lo, hi; rangeOver(fr.a * (Q(1) / fr.aa), Q(0) - dot(fr.o, fr.a) / fr.aa, lo, hi);
      if (!found) {  // no rational ruling: the circle of rulings by its coordinate u along e1, in two sheets (root chart)
        const V3 n = cross(fr.a, fr.e1); const int seam = seamPlaneOf(Plane{n, dot(n, fr.o)});
        const Q xm = above(std::sqrt((fr.K / fr.gu).toDouble()));
        for (int sh = 0; sh < 2; ++sh) {
          GPatch pt; pt.surf = g; pt.kind = cone ? 3 : 1; pt.second = sh == 1; pt.root = true; pt.sheet = sh ? -1 : 1; pt.seamPlane = seam;
          for (int k = 0; k < 3; ++k) {
            if (!cone) { pt.N[k] = K(fr.o[k]) + K(fr.e1[k]) * X + K(fr.a[k]) * Y; pt.V[k] = K(fr.e2[k]); }
            else { pt.N[k] = K(fr.o[k]) + Y * (K(fr.a[k]) + K(fr.e1[k]) * X); pt.V[k] = Y * K(fr.e2[k]); }
          }
          pt.D = K(Q(1)); pt.rq = K(fr.K / fr.gv) - scaled(X * X, fr.gu / fr.gv); pt.hasMask = true; pt.mask = scaled(pt.rq, Q(-1));
          pt.X0 = Q(0) - xm; pt.X1 = xm;
          if (cone) { pt.Y0 = Q(0); pt.Y1 = above(std::max(hi, 0.0) + 0.5); pt.collapsedBottom = true; }
          else { pt.Y0 = below(lo); pt.Y1 = above(hi); }
          out.push_back(std::move(pt));
        }
      } else
      for (int half = 0; half < 2; ++half) {
        GPatch pt; pt.surf = g; pt.kind = cone ? 3 : 1; pt.second = half == 1; pt.u0 = u0; pt.v0 = v0;
        const Poly U = half ? inverted(U0, 2) : U0, V = half ? inverted(V0, 2) : V0, Dn = half ? inverted(D0, 2) : D0;
        const BiPoly bU = BiPoly::ofX(U), bV = BiPoly::ofX(V), bD = BiPoly::ofX(Dn);
        for (int k = 0; k < 3; ++k) {
          if (!cone) pt.N[k] = K(fr.o[k]) * bD + K(fr.e1[k]) * bU + K(fr.e2[k]) * bV + K(fr.a[k]) * Y * bD;
          else pt.N[k] = K(fr.o[k]) * bD + Y * (K(fr.a[k]) * bD + K(fr.e1[k]) * bU + K(fr.e2[k]) * bV);
        }
        pt.D = bD; pt.X0 = Q(-1); pt.X1 = Q(1); pt.seamSides = true;
        if (cone) { pt.Y0 = Q(0); pt.Y1 = above(std::max(hi, 0.0) + 0.5); pt.collapsedBottom = true; }
        else { pt.Y0 = below(lo); pt.Y1 = above(hi); }
        out.push_back(std::move(pt));
      }
    }
    for (GPatch& pt : out) {  // counter-clockwise seen from outside? otherwise mirror x
      if (pt.root) {
        if (rootChartSign(pt) < 0) { pt.flip = true; for (int k = 0; k < 3; ++k) { pt.N[k] = mobiusX(pt.N[k], Q(-1), Q(0), Q(0), Q(1)); pt.V[k] = mobiusX(pt.V[k], Q(-1), Q(0), Q(0), Q(1)); } pt.D = mobiusX(pt.D, Q(-1), Q(0), Q(0), Q(1)); pt.rq = mobiusX(pt.rq, Q(-1), Q(0), Q(0), Q(1)); pt.mask = scaled(pt.rq, Q(-1)); }
        continue;
      }
      for (int att = 0;; ++att) {
        if (att > 20) internal("no regular point found in a chart");
        const Q x = pt.X0 + (pt.X1 - pt.X0) * Q(3 + att, 11 + 2 * att), y = pt.Y0 + (pt.Y1 - pt.Y0) * Q(4 + att, 13 + 3 * att);
        const Q d = pt.D.at(x, y), dx = pt.D.dX().at(x, y), dy = pt.D.dY().at(x, y); V3 tx, ty, P;
        for (int k = 0; k < 3; ++k) { const Q n = pt.N[k].at(x, y); tx[k] = pt.N[k].dX().at(x, y) * d - n * dx; ty[k] = pt.N[k].dY().at(x, y) * d - n * dy; P[k] = n / d; }
        const int s = dot(cross(tx, ty), normalAt(g, P)).sign();
        if (s == 0) continue;
        if (s < 0) { pt.flip = true; for (int k = 0; k < 3; ++k) pt.N[k] = mobiusX(pt.N[k], Q(-1), Q(0), Q(0), Q(1)); pt.D = mobiusX(pt.D, Q(-1), Q(0), Q(0), Q(1)); }
        break;
      }
    }
    return out;
  }
  V3 pointAt(const GPatch& pt, const Q& x, const Q& y) const { const Q d = pt.D.at(x, y); return V3(pt.N[0].at(x, y) / d, pt.N[1].at(x, y) / d, pt.N[2].at(x, y) / d); }
  std::array<AlgReal, 3> pointAt(const GPatch& pt, const AlgReal& x, const AlgReal& y) const {
    std::array<AlgReal, 3> r; const AlgReal inv = algInverse(valueAt(pt.D, x, y));  // (one inverse in the field for the three coordinates)
    for (int k = 0; k < 3; ++k) r[k] = AlgReal::times(valueAt(pt.N[k], x, y), inv);
    return r;
  }
  static AlgReal lin3(const std::array<AlgReal, 3>& X, const V3& l, const Q& l0) { return AlgReal::combine(l0, l[0], X[0], l[1], X[1], l[2], X[2]); }
  // the chart coordinates of a point of the surface; false: not in this patch (or the apex of the cone)
  // beyond: for a half of a sphere, also the points of the other half (they fall outside the disc of the chart, but may lie inside its window)
  bool toChart(const GPatch& pt, const std::array<AlgReal, 3>& X, AlgReal& x, AlgReal& y, bool beyond = false) const {
    if (pt.kind == 0) {
      const Q a = dot(pt.p1, pt.p1), b = dot(pt.p2, pt.p2);
      x = lin3(X, pt.p1 * (Q(1) / a), Q(0) - dot(pt.O, pt.p1) / a); y = lin3(X, pt.p2 * (Q(1) / b), Q(0) - dot(pt.O, pt.p2) / b);
    } else if (pt.kind == 2 && pt.root) {
      const Sphere& sp = sphs_[pt.surf - CURVED - K_];
      const int sz = X[2].affine(Q(0) - sp.c[2], Q(1)).sign();
      if (pt.sheet > 0 ? sz < 0 : sz > 0) return false;
      x = X[0].affine(Q(0) - sp.c[0], Q(1)); y = X[1].affine(Q(0) - sp.c[1], Q(1));
      if (pt.flip) x = x.affine(Q(0), Q(-1));
    } else if (pt.kind == 2) {
      const Sphere& sp = sphs_[pt.surf - CURVED - K_];
      const AlgReal z = X[2].affine(Q(0) - sp.c[2], Q(1)); const int sz = z.sign();
      if (!beyond && (pt.second ? sz < 0 : sz > 0)) return false;
      const AlgReal den = z.affine(pt.rad, pt.second ? Q(1) : Q(-1));
      if (den.sign() == 0) return false;  // (the centre of the projection)
      const AlgReal iden = algInverse(den);
      x = AlgReal::times(X[0].affine(Q(0) - sp.c[0], Q(1)), iden); y = AlgReal::times(X[1].affine(Q(0) - sp.c[1], Q(1)), iden);
      if (pt.flip) x = x.affine(Q(0), Q(-1));
    } else if (pt.kind == 4) {
      const Torus& T = tori_[pt.surf - TORUS]; const Q aa = dot(T.a, T.a);
      std::array<AlgReal, 3> w; for (int k = 0; k < 3; ++k) w[k] = X[k].affine(Q(0) - T.c[k], Q(1));
      const AlgReal ww = AlgReal::combine(Q(0), Q(1), AlgReal::times(w[0], w[0]), Q(1), AlgReal::times(w[1], w[1]), Q(1), AlgReal::times(w[2], w[2]));
      const AlgReal rho = ww.affine((T.R * T.R - T.r * T.r) / (Q(2) * T.R), Q(1) / (Q(2) * T.R));  // the distance from the axis (rational on the torus)
      const V3 zero(Q(0), Q(0), Q(0));
      // each circle by the slope of the line from its rational point; second half: the slope turned by a right angle
      auto slope = [&](AlgReal p, AlgReal qq, const Q& tp, const Q& tq, bool second, AlgReal& out) {
        if (p.sign() == 0 && qq.sign() == 0) { p = AlgReal(tp); qq = AlgReal(tq); }  // the point itself: the direction of the tangent
        if (!second) { if (p.sign() == 0) return false; out = algDivide(qq, p); }
        else { if (qq.sign() == 0) return false; out = algDivide(p, qq).affine(Q(0), Q(-1)); }
        return true;
      };
      const AlgReal irho = algInverse(rho);
      const AlgReal u = AlgReal::times(lin3(w, pt.e1 * (Q(1) / pt.gu), Q(0)), irho), v = AlgReal::times(lin3(w, pt.e2 * (Q(1) / pt.gv), Q(0)), irho);
      if (pt.root) { const int sv = v.sign(); if (pt.sheet > 0 ? sv < 0 : sv > 0) return false; x = u; }
      else
      if (!slope(u.affine(Q(0) - pt.u1, Q(1)), v.affine(Q(0) - pt.v1, Q(1)), Q(0) - pt.gv * pt.v1, pt.gu * pt.u1, pt.second, x)) return false;
      const AlgReal xt = rho.affine(Q(0) - T.R - T.r, Q(1)), yt = lin3(w, T.a * (Q(1) / aa), Q(0));
      if (!slope(xt, yt, Q(0), T.r, pt.second2, y)) return false;
      if (pt.flip) x = x.affine(Q(0), Q(-1));
    } else {
      const RuledFrame& fr = frame_[pt.surf - CURVED];
      AlgReal u = lin3(X, fr.e1 * (Q(1) / fr.gu), Q(0) - dot(fr.o, fr.e1) / fr.gu), v = lin3(X, fr.e2 * (Q(1) / fr.gv), Q(0) - dot(fr.o, fr.e2) / fr.gv);
      y = lin3(X, fr.a * (Q(1) / fr.aa), Q(0) - dot(fr.o, fr.a) / fr.aa);
      if (fr.cone) { if (y.sign() <= 0) return false; const AlgReal iy = algInverse(y); u = AlgReal::times(u, iy); v = AlgReal::times(v, iy); }
      if (pt.root) {
        const int sv = v.sign(); if (pt.sheet > 0 ? sv < 0 : sv > 0) return false;
        x = pt.flip ? u.affine(Q(0), Q(-1)) : u;
        return x.cmp(pt.X0) >= 0 && x.cmp(pt.X1) <= 0 && y.cmp(pt.Y0) >= 0 && y.cmp(pt.Y1) <= 0;
      }
      AlgReal p = u.affine(Q(0) - pt.u0, Q(1)), w = v.affine(Q(0) - pt.v0, Q(1));
      if (p.sign() == 0 && w.sign() == 0) { p = AlgReal(Q(0) - fr.gv * pt.v0); w = AlgReal(fr.gu * pt.u0); }  // the point itself: the direction of the tangent
      if (!pt.second) { if (p.sign() == 0) return false; x = algDivide(w, p); }
      else { if (w.sign() == 0) return false; x = algDivide(p, w).affine(Q(0), Q(-1)); }
      if (pt.flip) x = x.affine(Q(0), Q(-1));
    }
    return x.cmp(pt.X0) >= 0 && x.cmp(pt.X1) <= 0 && y.cmp(pt.Y0) >= 0 && y.cmp(pt.Y1) <= 0;
  }

  // ------------------------------------------------------------ the curves of a patch
  static std::vector<int> merged(std::vector<int> a, const std::vector<int>& b) { a.insert(a.end(), b.begin(), b.end()); std::sort(a.begin(), a.end()); a.erase(std::unique(a.begin(), a.end()), a.end()); return a; }
  // ------------------------------------------------------------ which surfaces a chart needs (docs/GENERIC_ENGINE.md, J)
  // The curve of a surface T in a chart of S can only separate two different cells in a point that lies in a face on S
  // and in a face on T. Every face gets a box that certainly contains it; T's curve is needed in the charts of S only
  // when a box of T meets a box of S. The other surfaces with faces are still asked whether they pass along a curve that
  // the chart holds (their name belongs to that curve: both faces along an edge must describe it the same way), but
  // they bring no curve of their own.
  struct FBox { double lo[3], hi[3]; bool inf = false, empty = true;
    // (a hole: no point of the face is nearer than hr to the line through ho along the unit vector ha - a face on a torus,
    // or between circles of one. A box wholly inside the hole does not meet the face.)
    bool hole = false; double ho[3], ha[3], hr = 0;
    bool inHoleOf(const FBox& b) const {
      if (!b.hole || inf || empty) return false;
      for (int m = 0; m < 8; ++m) { double w[3], t = 0, d2 = 0; for (int c = 0; c < 3; ++c) { w[c] = ((m >> c) & 1 ? hi[c] : lo[c]) - b.ho[c]; t += w[c] * b.ha[c]; } for (int c = 0; c < 3; ++c) { const double u = w[c] - t * b.ha[c]; d2 += u * u; } if (!(d2 < b.hr * b.hr)) return false; }
      return true;  // (the distance from a line is convex: largest in a corner)
    }
    void grow(const double* p) { for (int c = 0; c < 3; ++c) { if (empty || p[c] < lo[c]) lo[c] = p[c]; if (empty || p[c] > hi[c]) hi[c] = p[c]; } empty = false; }
    void grow(const FBox& b) { if (b.inf) inf = true; if (!b.empty) { grow(b.lo); grow(b.hi); } }
    void pad() { for (int c = 0; c < 3; ++c) { const double d = 1e-6 * (1 + std::fabs(lo[c]) + std::fabs(hi[c])); lo[c] -= d; hi[c] += d; } }
    bool meets(const FBox& b) const { if (inf || b.inf) return true; if (empty || b.empty) return false; for (int c = 0; c < 3; ++c) if (hi[c] < b.lo[c] || b.hi[c] < lo[c]) return false; return !inHoleOf(b) && !b.inHoleOf(*this); } };
  static void setHole(FBox& b, const Torus& t) {
    if (std::getenv("GEONEL_NOHOLES")) return;
    const double an = std::sqrt(dot(t.a, t.a).toDouble()); b.hole = true; b.hr = (t.R - t.r).toDouble() * 0.999999 - 1e-9;
    for (int c = 0; c < 3; ++c) { b.ho[c] = t.c[c].toDouble(); b.ha[c] = t.a[c].toDouble() / an; }
    if (!(b.hr > 0)) b.hole = false;
  }
  // the box of a whole torus: along each coordinate, the middle circle's reach R sqrt(1 - a_c^2 / a.a), and the tube's radius
  static FBox torusBox(const Torus& t) {
    FBox b; double lo[3], hi[3]; const double an2 = dot(t.a, t.a).toDouble(), R = t.R.toDouble() * 1.000001, r = t.r.toDouble() * 1.000001;
    for (int k = 0; k < 3; ++k) { const double ak = t.a[k].toDouble(), w = R * std::sqrt(std::max(0.0, 1 - ak * ak / an2) + 1e-12) + r; lo[k] = t.c[k].toDouble() - w; hi[k] = t.c[k].toDouble() + w; }
    b.grow(lo); b.grow(hi); return b;
  }
  static FBox ballBox(const V3& c, double r) { FBox b; double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { lo[k] = c[k].toDouble() - r; hi[k] = c[k].toDouble() + r; } b.grow(lo); b.grow(hi); return b; }
  std::map<int, std::vector<FBox>> fbox_;   // per surface with faces: a box around each face
  std::map<int, std::set<int>> inc_;        // per surface with faces: the surfaces whose curves its charts hold
  std::map<int, std::vector<int>> lab_;     // per surface with faces: surfaces that only give their name to curves that are there
  bool prune_ = true;
  std::map<int, std::vector<int>> fboxFace_;  // per box: its face (index into F_, or -1 - index into torFaces_)
  // Faces far from the other operand. A face whose box meets no box of a face of the other operand is not touched by the
  // other operand's boundary: it lies wholly inside or wholly outside it, and one point decides whether it stays, turns
  // round or goes. A surface all of whose faces are such gets no chart at all (docs/GENERIC_ENGINE.md, J').
  std::set<int> farRef_; bool allowPass_ = true;  // the faces passed through (index into F_, or -1 - index into torFaces_)
  std::map<int, std::vector<FBox>> nbox_;         // per surface: the boxes of its other faces - only these are looked at in its charts
  // The faces of a surface that its charts look at, each with its operand. A planar face with holes far from the other
  // operand has those loops set aside (J''): the chart works with the face as if the holes were filled, and the loops are
  // put back, unchanged, into the piece of the result that holds them. For such a face `edges` are boxes around the
  // edges that stay: a face of the same operand meets it only along those.
  struct NFace { FBox box; int solid = 0; std::vector<FBox> edges; };
  std::map<int, std::vector<NFace>> nface_; bool anyAside_ = false;
  std::vector<FBox> sbox_[2];  // per operand: the boxes of all its faces
  bool both_ = false, round2_ = false;  // both_: A is a sheet as well; round2_: the faces of B have been seen, now those of A are made
  bool shortCuts_ = false, sheet_ = false; int trim_ = 0;  // trim_: 0 the sheet goes into A; +1 / -1 only the sheet's part inside / outside A comes back
  std::map<std::tuple<int, int, int, int>, int> seamKeys_, sheetEdges_;  // sheet mode: the edges of the sheet's faces in the result (found in a first round)
  std::vector<int> groupsOf_[2];
  std::vector<int> copiedVid_[2];  // per operand: its vertices that were copied into the result (-1: not yet)
  // every pair (box on the side of the chart of S, box of a face on g) that can matter
  template <class Fn> void forPairs(int S, int g, Fn fn) const {
    const auto is = nface_.find(S); const auto ig = fbox_.find(g);
    if (is == nface_.end() || ig == fbox_.end()) return;
    for (const NFace& nf : is->second) for (size_t j = 0; j < ig->second.size(); ++j) {
      if (!nf.edges.empty() && solidOfBox(g, j) == nf.solid) { for (const FBox& e : nf.edges) fn(e, ig->second[j]); }
      else fn(nf.box, ig->second[j]);
    }
  }
  // boxes around the edges of a loop of a planar face (false: an edge that is not bounded here)
  bool loopBoxes(const InFace& in, const std::vector<HalfEdge>& l, std::vector<FBox>& out) const {
    for (const HalfEdge& e : l) {
      if (e.kind == EKind::Line) {
        const double* a = vert(in.solid, e.from).p; const double* b = vert(in.solid, e.to).p;
        const int n = 8;  // (in pieces: a slanted edge would otherwise claim the whole rectangle)
        for (int i = 0; i < n; ++i) { double u[3], v[3]; for (int c = 0; c < 3; ++c) { u[c] = a[c] + (b[c] - a[c]) * i / n; v[c] = a[c] + (b[c] - a[c]) * (i + 1) / n; } FBox x; x.grow(u); x.grow(v); x.pad(); out.push_back(x); }
      } else if (e.kind == EKind::Arc || e.kind == EKind::Closed) {
        const Conic& k = conicAt(e.conic);
        if (!closedConic(k.type)) return false;
        // (a vector in the plane of the conic, no longer than the major half axis, reaches at most rm * sqrt(1 - n_c^2 / n.n) along coordinate c)
        const double rm = std::sqrt(k.semiMajor2.toDouble()) * 1.000001; double lo[3], hi[3];
        const V3& pn = planes_[in.plane].n; const double nn = dot(pn, pn).toDouble();
        for (int c = 0; c < 3; ++c) { const double nc = pn[c].toDouble(), f = std::sqrt(std::max(0.0, 1 - nc * nc / nn)) * 1.000001 + 1e-9; lo[c] = k.center[c].toDouble() - rm * f; hi[c] = k.center[c].toDouble() + rm * f; }
        FBox x; x.grow(lo); x.grow(hi); x.pad(); out.push_back(x);
      } else return false;
    }
    return !out.empty();
  }
  // which loops of a near planar face are set aside; fills the record of the face
  void planAside(int S, size_t i, NFace& nf) {
    const int fi = fboxFace_.at(S)[i];
    if (fi < 0 || !isPlaneId(S) || std::getenv("GEONEL_NOASIDE")) return;
    const InFace& in = F_[fi]; const size_t n = in.loops.size();
    if (!in.planar || n < 2) return;
    std::vector<std::vector<FBox>> eb(n); std::vector<FBox> lb(n);
    for (size_t l = 0; l < n; ++l) { if (!loopBoxes(in, in.loops[l], eb[l])) return; for (const FBox& b : eb[l]) lb[l].grow(b); }
    // the outer loop: the one whose box holds all the others (no doubt allowed)
    // (up to the slack of the boxes themselves; two loops that both qualify leave the face as it is)
    int outer = -1;
    for (size_t l = 0; l < n; ++l) {
      bool holds = true;
      for (size_t m = 0; m < n && holds; ++m) for (int c = 0; c < 3 && holds; ++c) { const double eps = 1e-5 * (1 + std::fabs(lb[l].lo[c]) + std::fabs(lb[l].hi[c])); holds = lb[l].lo[c] <= lb[m].lo[c] + eps && lb[l].hi[c] >= lb[m].hi[c] - eps; }
      if (holds) { if (outer >= 0) return; outer = (int)l; }
    }
    if (outer < 0) return;
    std::vector<char> aside(n, 0); bool any = false;
    for (size_t l = 0; l < n; ++l) {
      if ((int)l == outer) continue;
      bool meets = false;
      for (const FBox& b : sbox_[1 - in.solid]) if (lb[l].meets(b)) { meets = true; break; }
      if (!meets) { aside[l] = 1; any = true; }
    }
    if (!any) return;
    in.asideLoop = aside; anyAside_ = true;
    for (size_t l = 0; l < n; ++l) if (!aside[l]) nf.edges.insert(nf.edges.end(), eb[l].begin(), eb[l].end());
  }
  bool hasChart(int g) const { return isCarrier(g) && (!prune_ || nbox_.count(g) > 0); }
  bool farFace(int fi) const { return !farRef_.empty() && farRef_.count(fi) > 0; }
  int solidOfBox(int S, size_t i) const { const int r = fboxFace_.at(S)[i]; return r >= 0 ? F_[r].solid : torFaces_[-1 - r].solid; }
  void planFar() {
    farRef_.clear(); nbox_ = fbox_; nface_.clear(); anyAside_ = false;
    sbox_[0].clear(); sbox_[1].clear();
    for (const auto& [S, boxes] : fbox_) for (size_t i = 0; i < boxes.size(); ++i) sbox_[solidOfBox(S, i)].push_back(boxes[i]);
    for (const auto& [S, boxes] : fbox_) for (size_t i = 0; i < boxes.size(); ++i) { NFace nf; nf.box = boxes[i]; nf.solid = solidOfBox(S, i); nface_[S].push_back(nf); }
    // (An operand with faces cut out of a torus is known cell by cell: all its faces keep their charts. The faces of the
    // other operand that are far from it are passed through all the same - since 2026-12-03; GEONEL_NOPASSTORIC=1: as before.)
    const bool toric = toricOp_[0] || toricOp_[1];
    if (!prune_ || !allowPass_ || (toricOp_[0] && toricOp_[1]) || std::getenv("GEONEL_NOPASS") || (toric && std::getenv("GEONEL_NOPASSTORIC"))) return;
    // per face: near, when its box meets the box of a face of the other operand
    std::map<int, std::vector<char>> near;
    for (const auto& [S, boxes] : fbox_) {
      std::vector<char>& n = near[S]; n.assign(boxes.size(), 0);
      for (size_t i = 0; i < boxes.size(); ++i) { const std::vector<FBox>& other = sbox_[1 - solidOfBox(S, i)]; if (toricOp_[solidOfBox(S, i)]) n[i] = 1; for (size_t j = 0; j < other.size() && !n[i]; ++j) if (boxes[i].meets(other[j])) n[i] = 1; }
    }
    // Curved faces that share an arc of a curve between two quadrics stay together: the arc carries an inner vertex that
    // both faces must agree on. (Until 2026-11-30 every curved face whose box met that of a near curved face was taken
    // along, for arcs that may be named through either surface; passFar renames those. On a block with rounded edges
    // and corners that rule made every face near: each cylinder touches a sphere, each sphere three cylinders.
    // GEONEL_WIDENEAR=1 brings the old rule back.)
    const bool wideNear = std::getenv("GEONEL_WIDENEAR") != nullptr;
    auto sharesQuartic = [&](int fa, int fb) {
      if (fa < 0 || fb < 0 || F_[fa].solid != F_[fb].solid) return fa < 0 || fb < 0;
      for (const auto& la : F_[fa].loops) for (const HalfEdge& ea : la) if (ea.kind == EKind::Quartic) for (const auto& lb : F_[fb].loops) for (const HalfEdge& eb : lb) if (eb.kind == EKind::Quartic && eb.mid == ea.mid) return true;
      return false; };
    for (bool changed = true; changed;) {
      changed = false;
      for (const auto& [S, boxes] : fbox_) {
        if (isPlaneId(S)) continue;
        for (size_t i = 0; i < boxes.size(); ++i) {
          if (near[S][i]) continue;
          bool n = false;
          for (const auto& [T, tb] : fbox_) { if (isPlaneId(T) || n) continue; for (size_t j = 0; j < tb.size() && !n; ++j) if (near[T][j] && boxes[i].meets(tb[j]) && (wideNear || sharesQuartic(fboxFace_.at(S)[i], fboxFace_.at(T)[j]))) n = true; }
          if (n) { near[S][i] = 1; changed = true; }
        }
      }
    }
    nbox_.clear(); nface_.clear();
    for (const auto& [S, boxes] : fbox_) for (size_t i = 0; i < boxes.size(); ++i) {
      if (!near[S][i]) { farRef_.insert(fboxFace_.at(S)[i]); if (toric) ++g_engine.passedBesideTorus; continue; }
      nbox_[S].push_back(boxes[i]);
      NFace nf; nf.box = boxes[i]; nf.solid = solidOfBox(S, i); if (!toric) planAside(S, i, nf); nface_[S].push_back(std::move(nf));
    }
  }
  // a rational point within 1e-9 of the face (its box keeps the other operand's faces much further away than that)
  void pointNear(int ref, double p[3]) const {
    if (ref < 0) {  // a whole torus
      const Torus& t = tori_[torFaces_[-1 - ref].tor]; double a[3], e[3] = {0, 0, 0}; int ml = 0;
      for (int c = 0; c < 3; ++c) { a[c] = t.a[c].toDouble(); if (std::fabs(a[c]) < std::fabs(a[ml])) ml = c; }
      e[ml] = 1; const double an2 = a[0] * a[0] + a[1] * a[1] + a[2] * a[2], d = a[ml] / an2; double n = 0;
      for (int c = 0; c < 3; ++c) { e[c] -= d * a[c]; n += e[c] * e[c]; }
      for (int c = 0; c < 3; ++c) p[c] = t.c[c].toDouble() + e[c] / std::sqrt(n) * (t.R + t.r).toDouble();
      return;
    }
    const InFace& in = F_[ref];
    for (const auto& l : in.loops) for (const HalfEdge& e : l) if (e.kind != EKind::Closed) { const MVertex& v = vert(in.solid, e.from); for (int c = 0; c < 3; ++c) p[c] = v.p[c]; return; }
    for (const auto& l : in.loops) for (const HalfEdge& e : l) {  // only closed curves: a point of the first one
      const Conic& k = conicAt(e.conic); const double uu = dot(k.u, k.u).toDouble(), sa = std::sqrt(k.alpha.toDouble());
      for (int c = 0; c < 3; ++c) p[c] = k.center[c].toDouble() + k.u[c].toDouble() * sa / uu;
      return;
    }
    if (!in.planar && isSph(in.surf)) { const Sphere& sp = sphs_[in.surf - K_]; for (int c = 0; c < 3; ++c) p[c] = sp.c[c].toDouble(); p[0] += std::sqrt(sp.r2.toDouble()); return; }
    internal("a face without boundary that is not a sphere or a torus");
  }
  // Can the curved surface q hold this closed conic? Its centre then lies on the axis of the cylinder, or inside
  // the sphere. False only when that is clearly not so.
  bool mayHoldCircle(int q, const Conic& k) const {
    double c[3]; for (int i = 0; i < 3; ++i) { c[i] = 0.5 * (k.center[i].lo + k.center[i].hi); if (!std::isfinite(c[i])) return true; }
    auto axisDist2 = [&](const V3& o, const V3& a, double& scale) {
      double w[3], ad[3], aa = 0, wa = 0, ww = 0;
      for (int i = 0; i < 3; ++i) { ad[i] = a[i].toDouble(); w[i] = c[i] - o[i].toDouble(); aa += ad[i] * ad[i]; wa += w[i] * ad[i]; ww += w[i] * w[i]; }
      scale = 1 + ww; return ww - wa * wa / aa;
    };
    double sc = 1;
    if (q < K_) { const double d2 = axisDist2(cyls_[q].c, cyls_[q].a, sc); return d2 <= 1e-9 * sc; }
    if (q < KJ_) { const Sphere& sp = sphs_[q - K_]; double d2 = 0; for (int i = 0; i < 3; ++i) { const double u = c[i] - sp.c[i].toDouble(); d2 += u * u; } const double r2 = sp.r2.toDouble(); return d2 <= r2 * (1 + 1e-9) + 1e-12; }
    return true;  // (a cone: the centre of a slanted section is not on its axis)
  }
  // a loop of an input face, as it is, in the tables of this run (flip: for a face that is turned round)
  std::vector<HalfEdge> copyLoop(const InFace& inf, const std::vector<HalfEdge>& l, bool flip) {
    const int si = inf.solid;
    auto vid = [&](int v) {  // (each vertex of the operand is looked up once)
      std::vector<int>& seen = copiedVid_[si];
      if (seen.empty()) seen.assign(S_[si]->verts.size(), -1);
      if (v < 0 || v >= (int)seen.size()) { const MVertex& mv = vert(si, v); return addVertexC(mv.c, mv.p); }
      if (seen[v] < 0) { const MVertex& mv = vert(si, v); seen[v] = addVertexC(mv.c, mv.p); }
      return seen[v];
    };
    std::vector<HalfEdge> L;
    for (const HalfEdge& e : l) {
      HalfEdge h;
      if (e.kind == EKind::Quartic) { h.kind = EKind::Quartic; h.conic = e.conic; h.mid = vid(e.mid); }  // (the rest of the edge was rewritten for the special-purpose code)
      else h = e;
      if (e.kind != EKind::Closed) { h.from = vid(e.from); h.to = vid(e.to); }
      if (e.kind == EKind::Arc || e.kind == EKind::Closed) {
        // The curve is named as the computed faces name it: through the surface with the smallest number that
        // contains it (a circle shared by two spheres, or by a sphere and a cylinder about one axis).
        const int pc = e.conic / Q_, q0 = e.conic % Q_; const Conic& k0 = conicAt(e.conic);
        if (closedConic(k0.type)) for (int q1 = 0; q1 < q0; ++q1) {
          if (!mayHoldCircle(q1, k0)) continue;  // (in doubles, with a wide margin: most surfaces are nowhere near)
          const Conic& k1 = conicAt(pc * Q_ + q1);
          if (!closedConic(k1.type) || !isZero(k1.center - k0.center) || !(k1.semiMajor2 == k0.semiMajor2) || !(k1.semiMinor2 == k0.semiMinor2)) continue;
          if (!(k0.semiMajor2 == k0.semiMinor2) && !isZero(cross(k1.u, k0.u))) continue;
          h.conic = pc * Q_ + q1;
          if (e.kind == EKind::Arc) { h.ka = makeKey(k1, vert(si, e.rev ? e.to : e.from)); h.kb = makeKey(k1, vert(si, e.rev ? e.from : e.to)); }
          break;
        }
      }
      L.push_back(std::move(h));
    }
    if (flip) { std::reverse(L.begin(), L.end()); for (auto& e : L) e = reversedEdge(e); }
    return L;
  }
  void passFar() {
    {
      // a box around each operand (its faces' boxes): a point outside it is outside the solid, without asking
      FBox whole[2];
      for (const auto& [S, boxes] : fbox_) for (size_t i = 0; i < boxes.size(); ++i) whole[solidOfBox(S, i)].grow(boxes[i]);
      for (int ref : farRef_) {
        const int si = ref >= 0 ? F_[ref].solid : torFaces_[-1 - ref].solid;
        const bool pos = ref >= 0 ? (F_[ref].planar ? F_[ref].sigma > 0 : F_[ref].outward) : torFaces_[-1 - ref].outward;
        double pd[3]; pointNear(ref, pd);
        bool in = false, done = (sheet_ && si == 0) || both_;  // (a face of A beside a sheet: nothing to ask)
        { const FBox& w = whole[1 - si]; if (!w.inf && !w.empty) for (int c = 0; c < 3; ++c) if (pd[c] < w.lo[c] - 1e-6 || pd[c] > w.hi[c] + 1e-6) done = true; }  // (the boxes are padded by more than the sample point moves)
        for (int att = 0; att < 40 && !done; ++att) {
          const V3 p(Q::fromDouble(pd[0] + att * 1.1e-11), Q::fromDouble(pd[1] + att * 0.7e-11), Q::fromDouble(pd[2] + att * 1.3e-11));
          try { in = toricOp_[1 - si] ? insideGen(1 - si, p, -1) : insideRat(1 - si, p, -1); done = true; } catch (const Degenerate&) {} catch (const OnSurface&) {}
        }
        if (!done) throw BoolError("classify", "no sample point for a face far from the other operand (generic engine)");
        bool bl[2], ab[2]; bl[si] = pos; ab[si] = !pos; bl[1 - si] = ab[1 - si] = in;
        const bool rb = apply(bl[0], bl[1]), ra = apply(ab[0], ab[1]);
        std::vector<int> sides;
        if (both_) { if (si == 0) sides.push_back(pos ? 1 : -1); }
        else if (sheet_ && trim_ != 0) { if (si == 1 && in == (trim_ > 0)) sides.push_back(pos ? 1 : -1); }  // (see trimMode)
        else if (sheet_) { if (si == 0) sides.push_back(pos ? 1 : -1); else if (in) { sides.push_back(1); sides.push_back(-1); } }  // (see sheetMode)
        else if (rb != ra) sides.push_back(rb ? 1 : -1);
        for (int sg : sides) {
        MFace f; f.outward = sg > 0;
        if (ref < 0) { f.planar = false; f.tor = torFaces_[-1 - ref].tor; M_.faces.push_back(std::move(f)); continue; }
        const InFace& inf = F_[ref]; f.planar = inf.planar;
        if (inf.planar) f.pl = sg > 0 ? Plane{planes_[inf.plane].n, planes_[inf.plane].d} : Plane{planes_[inf.plane].n * Q(-1), Q(0) - planes_[inf.plane].d};
        else if (inf.surf < K_) f.cyl = inf.surf; else if (inf.surf < KJ_) f.sph = inf.surf - K_; else f.cone = inf.surf - KJ_;
        for (const auto& l : inf.loops) f.loops.push_back(copyLoop(inf, l, (sg > 0) != pos));
        if (sheet_ && trim_ == 0 && !both_ && si == 1) for (auto& l : f.loops) for (HalfEdge& e : l) e.wedge = (signed char)(-sg);  // (as for the sheet's faces that come out of a chart)
        M_.faces.push_back(std::move(f));
        }
      }
    }
  }
  bool incl(int chartSurf, int g) const { if (!prune_) return true; auto it = inc_.find(chartSurf); return it != inc_.end() && it->second.count(g) > 0; }
  // The box of an arc of the curve between two cylinders or cones: the arc is followed along the rulings of its carrier
  // (as the display does), in pieces, with interval arithmetic. False when a piece gives no bound.
  bool arcBox(const InFace& in, size_t li, size_t ei, FBox& b) const {
    if (!in.src || li >= in.src->loops.size() || ei >= in.src->loops[li].size()) return false;
    const MixedSolid& S = *S_[in.solid]; const HalfEdge& e = in.src->loops[li][ei];
    if (e.kind != EKind::Quartic || e.conic < 0 || e.conic >= (int)S.quartics.size() || e.mid < 0) return false;
    const auto& pr = S.quartics[e.conic];
    try {
      detail::QuarticD qd(S, pr[0], pr[1], e.mid);
      const int lo = std::min(e.from, e.to), hi = std::max(e.from, e.to); double th0, dth;
      qd.range(S.verts.at(lo).p, S.verts.at(hi).p, S.verts.at(e.mid).p, th0, dth);
      if (!std::isfinite(th0) || !std::isfinite(dth)) return false;
      const double pad = 1e-7, t0 = (dth >= 0 ? th0 : th0 + dth) - pad, t1 = (dth >= 0 ? th0 + dth : th0) + pad; const int n = 16;
      FBox a;
      for (int i = 0; i < n; ++i) { double l3[3], h3[3]; if (!qd.boxOver(t0 + (t1 - t0) * i / n, t0 + (t1 - t0) * (i + 1) / n, l3, h3)) return false; a.grow(l3); a.grow(h3); }
      b.grow(a); return true;
    } catch (const BoolError&) { return false; }
  }
  void faceBoxes() {
    prune_ = std::getenv("GEONEL_NOPRUNE") == nullptr && npat_.empty();  // (M5: with NURBS patches every chart holds every curve, so far)
    for (int si = 0; si < 2; ++si) for (const auto& ta : S_[si]->torics) if (ta.tor < 0) prune_ = false;  // (... and with arcs named by patches: sides of flat patches that became planar faces)
    if (!prune_) return;
    auto sphereBox = [&](int q) { const Sphere& sp = sphs_[q - K_]; return ballBox(sp.c, std::sqrt(sp.r2.toDouble()) * 1.000001); };
    for (const InFace& in : F_) {
      FBox b;  // the box of the edges
      if (in.lo[0] <= in.hi[0]) { b.grow(in.lo); b.grow(in.hi); }
      for (size_t li = 0; li < in.loops.size(); ++li) for (size_t ei = 0; ei < in.loops[li].size(); ++ei) {
        const HalfEdge& e = in.loops[li][ei];
        if (e.kind == EKind::Toric) { const MixedSolid& S = *S_[in.solid]; const Torus& t = S.tori[S.torics[e.conic].tor]; b.grow(torusBox(t)); }
        else if (e.kind == EKind::Quartic) {  // on both surfaces of the pair: bounded for sure when one of them is a sphere
          const QPair& qp = qpairs_[e.conic];
          if (isSph(qp.i)) b.grow(sphereBox(qp.i)); else if (isSph(qp.j)) b.grow(sphereBox(qp.j));
          else if (!arcBox(in, li, ei, b)) b.inf = true;
        }
      }
      FBox fb;
      if (in.planar) fb = b;
      else if (isSph(in.surf)) {
        // A coordinate is largest on the face in the sphere's highest point that way, when the face holds it, or on an
        // edge. Whether it holds it is asked exactly; without an answer the whole sphere is taken, as until 2026-12-03.
        fb = sphereBox(in.surf);
        bool plain = !b.inf && !b.empty && !in.loops.empty() && !std::getenv("GEONEL_WIDEARCS");
        for (const auto& l : in.loops) for (const HalfEdge& e : l) if (e.kind != EKind::Arc && e.kind != EKind::Closed) plain = false;
        if (plain) {
          const Sphere& sp = sphs_[in.surf - K_]; std::vector<AlgReal> pm;
          try { pm = AlgReal::roots(Poly({Q(0) - sp.r2, Q(0), Q(1)})); } catch (...) { pm.clear(); }
          if (pm.size() == 2) for (int c = 0; c < 3; ++c) for (int s2 = 0; s2 < 2; ++s2) {
            V3 e(Q(0), Q(0), Q(0)); e[c] = Q(1); bool holds = true;
            try { holds = coverSphere(in, sp.c, e, pm[s2]); } catch (...) { holds = true; }
            if (!holds) { if (s2 == 0) fb.lo[c] = std::max(fb.lo[c], b.lo[c]); else fb.hi[c] = std::min(fb.hi[c], b.hi[c]); }
          }
        }
      }
      else if (b.inf || b.empty) fb.inf = true;
      else {
        // a face on a cylinder or a cone has its lowest and highest points (along the axis) on its edges, or in the apex
        const bool cone = in.surf >= KJ_; const V3& a = cone ? cones_[in.surf - KJ_].a : cyls_[in.surf].a; const V3& o = cone ? cones_[in.surf - KJ_].v : cyls_[in.surf].c;
        const double an = std::sqrt(dot(a, a).toDouble()); double h0 = 1e300, h1 = -1e300;
        for (int m = 0; m < 8; ++m) { double h = 0; for (int c = 0; c < 3; ++c) h += a[c].toDouble() / an * (((m >> c) & 1 ? b.hi[c] : b.lo[c]) - o[c].toDouble()); h0 = std::min(h0, h); h1 = std::max(h1, h); }
        if (cone) h0 = in.noApex ? std::max(h0, 0.0) : std::max(0.0, std::min(h0, 0.0));  // (from the apex on, unless the face certainly lies between its two loops)
        const double k = cone ? std::sqrt(cones_[in.surf - KJ_].k.toDouble()) : 0, r = cone ? 0 : std::sqrt(cyls_[in.surf].r2.toDouble());
        // (the circle at height h reaches rad sqrt(1 - a_c^2 / a.a) along coordinate c)
        for (double h : {h0, h1}) { const double rad = (cone ? k * std::fabs(h) : r) * 1.000001; double lo[3], hi[3]; for (int c = 0; c < 3; ++c) { const double ac = a[c].toDouble() / an, m = o[c].toDouble() + ac * h, w = rad * (std::sqrt(std::max(0.0, 1 - ac * ac)) + 1e-6); lo[c] = m - w; hi[c] = m + w; } fb.grow(lo); fb.grow(hi); }
      }
      if (!fb.inf && !fb.empty) fb.pad();
      if (in.holeTor >= 0) setHole(fb, S_[in.solid]->tori[in.holeTor]);
      fbox_[in.planar ? in.plane : CURVED + in.surf].push_back(fb); fboxFace_[in.planar ? in.plane : CURVED + in.surf].push_back((int)(&in - &F_[0]));
    }
    // (the same boxes serve the point-in-solid test of the special-purpose code: see insideRat)
    for (int si = 0; si < 2; ++si) { qbox_[si].assign(Q_, {}); qboxOk_[si].assign(Q_, 1); }
    for (const auto& [S, boxes] : fbox_) {
      if (S < CURVED || S >= TORUS) continue;
      for (size_t i = 0; i < boxes.size(); ++i) {
        const int fi = fboxFace_.at(S)[i]; const int si = F_[fi].solid; const FBox& b = boxes[i];
        if (b.inf || b.empty) { qboxOk_[si][S - CURVED] = 0; continue; }
        qbox_[si][S - CURVED].push_back({b.lo[0], b.lo[1], b.lo[2], b.hi[0], b.hi[1], b.hi[2]});
      }
    }
    for (const TorFace& tf : torFaces_) { const Torus& t = tori_[tf.tor]; FBox fb = torusBox(t); fb.pad(); setHole(fb, t); fbox_[TORUS + tf.tor].push_back(fb); fboxFace_[TORUS + tf.tor].push_back(-1 - (int)(&tf - &torFaces_[0])); }
  }
  void planRelevance() {
    if (!prune_) return;
    std::vector<int> all;
    for (int p = 0; p < P_; ++p) all.push_back(p);
    for (int q = 0; q < Q_; ++q) all.push_back(CURVED + q);
    for (int t = 0; t < (int)tori_.size(); ++t) all.push_back(TORUS + t);
    for (const auto& [S, boxes] : nbox_) {  // (the faces of S that are not passed through; of the other surfaces, all faces)
      const std::vector<FBox>* bx = &boxes; const std::vector<FBox>* const own = &boxes;  // (pointers: a structured binding is not captured in C++17)
      // a plane that passes no box of S: none of its points lies in a face on S
      auto planeMisses = [&](int g) {
        if (!isPlaneId(g)) return false;
        const PKey& P = planes_[g]; int side = 0;
        for (const FBox& b : *bx) {
          if (b.inf) return false;
          if (b.empty) continue;
          double lo = 1e300, hi = -1e300, sc = std::fabs(P.d.toDouble());
          for (int m = 0; m < 8; ++m) { double v = -P.d.toDouble(); for (int c = 0; c < 3; ++c) { const double t = P.n[c].toDouble() * ((m >> c) & 1 ? b.hi[c] : b.lo[c]); v += t; sc = std::max(sc, std::fabs(t)); } lo = std::min(lo, v); hi = std::max(hi, v); }
          const double eps = 1e-9 * (1 + sc); const int sd = lo > eps ? 1 : hi < -eps ? -1 : 0;
          if (sd == 0) return false;
          if (side != 0 && sd != side && bx == own) return false;  // (whole faces on both sides: kept. The overlaps are the places themselves: missing each of them is enough)
          side = sd;
        }
        return side != 0 || bx != own;
      };
      // the same for the other kinds of surfaces, by the ball around each box (true only when certain)
      auto surfaceMisses = [&](int g) {
        if (isPlaneId(g)) return planeMisses(g);
        for (const FBox& b : *bx) {
          if (b.inf) return false;
          if (b.empty) continue;
          double cb[3], rho = 0; for (int c = 0; c < 3; ++c) { cb[c] = 0.5 * (b.lo[c] + b.hi[c]); rho += 0.25 * (b.hi[c] - b.lo[c]) * (b.hi[c] - b.lo[c]); }
          rho = std::sqrt(rho) * 1.000001 + 1e-9;
          auto distAxis = [&](const V3& o, const V3& a, double& along) {  // distance of the ball's centre from the line o + t a, and its position along the unit direction
            const double an = std::sqrt(dot(a, a).toDouble()); double w[3], t = 0; for (int c = 0; c < 3; ++c) { w[c] = cb[c] - o[c].toDouble(); t += w[c] * a[c].toDouble() / an; }
            double d2 = 0; for (int c = 0; c < 3; ++c) { const double u = w[c] - t * a[c].toDouble() / an; d2 += u * u; } along = t; return std::sqrt(d2);
          };
          bool miss = false; double t = 0;
          if (isTorusId(g)) { const Torus& T = tori_[g - TORUS]; const double d = distAxis(T.c, T.a, t), R = T.R.toDouble(), r = T.r.toDouble();
            // the distance of the centre from the circle in the middle of the tube
            const double dc = std::sqrt((d - R) * (d - R) + t * t); miss = dc > r * 1.000001 + rho || dc + rho < r * 0.999999; }
          else { const int q = g - CURVED;
            if (q < K_) { const double d = distAxis(cyls_[q].c, cyls_[q].a, t), r = std::sqrt(cyls_[q].r2.toDouble()); miss = d > r * 1.000001 + rho || d + rho < r * 0.999999; }
            else if (q < KJ_) { const Sphere& sp = sphs_[q - K_]; double d2 = 0; for (int c = 0; c < 3; ++c) { const double u = cb[c] - sp.c[c].toDouble(); d2 += u * u; } const double d = std::sqrt(d2), r = std::sqrt(sp.r2.toDouble()); miss = d > r * 1.000001 + rho || d + rho < r * 0.999999; }
            else { distAxis(cones_[q - KJ_].v, cones_[q - KJ_].a, t); miss = t < -rho; }  // (a cone: only the side of the apex away from the nappe is certain)
          }
          if (!miss) return false;
        }
        return true;
      };
      // first the surfaces with faces that come near the faces of S: their curves are in the chart, each where the
      // two boxes overlap. `common` collects those overlaps - every place in which a curve of this chart counts.
      std::vector<FBox> common; bool everywhere = false;
      for (int g : all) {
        if (g == S || !fbox_.count(g)) continue;
        bool meet = false;
        forPairs(S, g, [&](const FBox& a, const FBox& b) {
          if (!a.meets(b)) return;
          meet = true;
          if (a.inf || b.inf || a.empty || b.empty) { everywhere = true; return; }
          FBox c; double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { lo[k] = std::max(a.lo[k], b.lo[k]); hi[k] = std::min(a.hi[k], b.hi[k]); } c.grow(lo); c.grow(hi); common.push_back(c);
        });
        if (meet) inc_[S].insert(g);
      }
      // The others can only split curves that are there, or lend them their name (three surfaces through one curve). A
      // surface that contains a curve passes through every place where that curve counts: one that misses all those
      // places is not looked at. Surfaces without faces bring their curve along; those with faces only their name.
      if (!everywhere && !std::getenv("GEONEL_WIDENAMES")) bx = &common;
      for (int g : all) {
        if (g == S || inc_[S].count(g)) continue;
        if (surfaceMisses(g)) continue;
        if (!fbox_.count(g)) inc_[S].insert(g); else lab_[S].push_back(g);
      }
    }
    // A sheet: behind its border there is no face, so nothing above brings the border's curve into the chart of the
    // sheet's own surface. The second surface through each border edge is put there by hand: the plane or curved surface
    // of an arc's conic, the auxiliary plane of a straight border (see sheetIntoSolid).
    if (sheet_) {
      using Key = std::tuple<int, int, int, int>;
      auto keyOf = [](const HalfEdge& e) { return e.kind == EKind::Line ? Key{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)} : e.kind == EKind::Arc ? Key{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to} : Key{2, e.conic, -1, -1}; };
      std::map<Key, int> uses;
      std::map<Key, int> usesA; std::set<std::pair<int, int>> borders;
      for (const InFace& f : F_) for (const auto& l : f.loops) for (const auto& e : l) ++(f.solid == 1 ? uses : usesA)[keyOf(e)];
      for (const InFace& f : F_) {
        if (f.solid != 1 && !both_) continue;
        const int S = f.planar ? f.plane : CURVED + f.surf;
        for (const auto& l : f.loops) for (const auto& e : l) {
          if ((f.solid == 1 ? uses : usesA)[keyOf(e)] != 1) continue;
          int g = -1;
          if (e.kind == EKind::Line) {
            if (!f.planar || !e.hasCarrier) throw BoolError("unsupported", "a sheet that ends along a ruling of a curved face");
            const V3 n = cross(e.ld, planes_[f.plane].n); const auto it = planeId_.find(canonPlane(Plane{n, dot(n, e.lp)}));
            if (it == planeId_.end()) internal("the plane of a sheet's border is not known");
            g = it->second;
          } else { const int pc = e.conic / Q_, cc = e.conic % Q_; g = S == pc ? CURVED + cc : pc; }
          if (g == S) continue;
          borders.insert({S, g});
        }
      }
      // ... and into every chart that holds the curve of the sheet's surface: where the sheet ends, that curve needs a vertex
      for (const auto& [S, g] : borders) {
        std::vector<int> charts{S};
        for (const auto& [T, in] : inc_) if (T != g && in.count(S)) charts.push_back(T);
        for (int T : charts) { if (T == g) continue; inc_[T].insert(g); auto& lb = lab_[T]; lb.erase(std::remove(lb.begin(), lb.end(), g), lb.end()); }
      }
    }
    int cmin = clipMin(); if (const char* e = std::getenv("GEONEL_CLIPMIN")) cmin = std::atoi(e);
    for (const auto& [S, boxes] : nbox_) { int n = 0; for (int g : inc_[S]) if (fbox_.count(g)) ++n; if (n >= cmin) clips_.insert(S); }
#ifdef GEN_DEBUG
    if (std::getenv("DBGJ")) for (const auto& [S, boxes] : nbox_) {
      std::fprintf(stderr, "surf %d: %zu boxes;", S, boxes.size());
      for (const FBox& b : boxes) { if (b.inf) std::fprintf(stderr, " [inf]"); else if (b.empty) std::fprintf(stderr, " [empty]"); else std::fprintf(stderr, " [%.3f..%.3f, %.3f..%.3f, %.3f..%.3f]", b.lo[0], b.hi[0], b.lo[1], b.hi[1], b.lo[2], b.hi[2]); }
      std::fprintf(stderr, "\n   full:"); for (int g : inc_[S]) std::fprintf(stderr, " %d", g);
      std::fprintf(stderr, "\n   name:"); for (int g : lab_[S]) std::fprintf(stderr, " %d", g);
      std::fprintf(stderr, "\n");
    }
#endif
  }

  // ---- curves cut down to where they are needed
  // In a chart with many curves, the curve of T is only kept above the part of the x-axis where it can matter: the
  // window is divided into G x G cells, each cell gets a box that certainly contains its part of the surface, and the
  // curve is needed in a cell only when that box meets the common part of a box of S and a box of T. Outside, the
  // two sides of the curve belong to the same cell of the arrangement, so no crossing has to be found there.
  std::set<int> clips_;  // the surfaces whose charts do this
  static int& clipMin() { static int v = 8; return v; }  // charts with at least this many surfaces with faces in them
  struct DI { double lo, hi; };
  static DI diEval(const BiPoly& F, const DI& x, const DI& y) {
    auto mul = [](const DI& a, const DI& b) { const double v[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi}; return DI{std::min(std::min(v[0], v[1]), std::min(v[2], v[3])), std::max(std::max(v[0], v[1]), std::max(v[2], v[3]))}; };
    const int dx = F.degX(), dy = F.degY(); DI r{0, 0}; double mag = 0;
    std::vector<DI> px(dx + 1, DI{1, 1}); for (int i = 1; i <= dx; ++i) px[i] = mul(px[i - 1], x);
    DI py{1, 1};
    for (int j = 0; j <= dy; ++j) {
      for (int i = 0; i <= F.c[j].deg(); ++i) {
        const double c = F.c[j].c[i].toDouble(); if (c == 0) continue;
        const DI t = mul(mul(px[i], py), DI{c, c}); r.lo += t.lo; r.hi += t.hi; mag += std::max(std::fabs(t.lo), std::fabs(t.hi));
      }
      py = mul(py, y);
    }
    const double pad = 1e-12 * mag + 1e-300; return DI{r.lo - pad, r.hi + pad};
  }
  static std::vector<std::pair<Q, Q>> runs(const std::vector<char>& on, const Q& lo, const Q& hi) {  // the maximal runs of cells that are on, as intervals
    const int G = (int)on.size(); std::vector<std::pair<Q, Q>> r;
    auto at = [&](int i) { return i == 0 ? lo : i == G ? hi : lo + (hi - lo) * Q((long long)i, (long long)G); };
    for (int i = 0; i < G; ++i) { if (!on[i]) continue; int j = i; while (j + 1 < G && on[j + 1]) ++j; r.push_back({at(i), at(j + 1)}); i = j; }
    return r;
  }
  void planClip(PD& pd) {
    const GPatch& pt = pd.geo; const int nC = (int)pd.comps.size();
    if (!prune_ || pt.root || !clips_.count(pt.surf)) return;
    const int G = 32;
    pd.clip = true; pd.actAll.assign(nC, 0); pd.act.assign(nC, {});
    const double x0 = pt.X0.toDouble(), x1 = pt.X1.toDouble(), y0 = pt.Y0.toDouble(), y1 = pt.Y1.toDouble();
    std::vector<FBox> cell(G * G);
    for (int i = 0; i < G; ++i) for (int j = 0; j < G; ++j) {
      const double e = 1e-9;
      const DI x{x0 + (x1 - x0) * (i - e) / G, x0 + (x1 - x0) * (i + 1 + e) / G}, y{y0 + (y1 - y0) * (j - e) / G, y0 + (y1 - y0) * (j + 1 + e) / G};
      FBox& b = cell[i * G + j]; const DI d = diEval(pt.D, x, y);
      if (d.lo <= 0 && d.hi >= 0) { b.inf = true; continue; }
      double lo[3], hi[3];
      for (int k = 0; k < 3; ++k) { const DI n = diEval(pt.N[k], x, y); const double v[4] = {n.lo / d.lo, n.lo / d.hi, n.hi / d.lo, n.hi / d.hi}; lo[k] = std::min(std::min(v[0], v[1]), std::min(v[2], v[3])); hi[k] = std::max(std::max(v[0], v[1]), std::max(v[2], v[3])); }
      b.grow(lo); b.grow(hi); b.pad();
    }
    std::map<int, std::vector<char>> cache;  // per surface: the cells in which its curve is needed (empty: everywhere)
    auto cellsOf = [&](int g) -> const std::vector<char>& {
      auto it = cache.find(g);
      if (it != cache.end()) return it->second;
      std::vector<char>& on = cache[g];
      std::vector<FBox> common; bool everywhere = false;
      forPairs(pt.surf, g, [&](const FBox& a, const FBox& b) {
        if (!a.meets(b)) return;
        if (a.inf && b.inf) { everywhere = true; return; }
        if (a.inf || a.empty) { common.push_back(b); return; }
        if (b.inf || b.empty) { common.push_back(a); return; }
        FBox c; double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { lo[k] = std::max(a.lo[k], b.lo[k]); hi[k] = std::min(a.hi[k], b.hi[k]); } c.lo[0] = lo[0]; c.lo[1] = lo[1]; c.lo[2] = lo[2]; c.hi[0] = hi[0]; c.hi[1] = hi[1]; c.hi[2] = hi[2]; c.empty = false;
        common.push_back(c);
      });
      if (everywhere) return on;
      on.assign(G * G, 0);
      for (int k = 0; k < G * G; ++k) for (const FBox& c : common) if (cell[k].meets(c)) { on[k] = 1; break; }
      return on;
    };
    // the cells of a set of surfaces; false: everywhere
    auto cellsOfLabels = [&](const std::vector<int>& labels, std::vector<char>& on) {
      on.assign(G * G, 0);
      for (int g0 : labels) {
        const int g = (g0 >= GHOST && g0 < NPATCH) ? g0 - GHOST : g0;
        if (g == pt.seamPlane) return false;  // (the bound of the patch: all of it)
        if (!fbox_.count(g)) { if (incl(pt.surf, g) || g == pt.seamPlane || g >= SEAM) return false; continue; }  // (a surface without faces whose curve is in the chart: all of it)
        if (!incl(pt.surf, g)) continue;                                                                          // (only a name)
        const std::vector<char>& c = cellsOf(g);
        if (c.empty()) return false;
        for (int k = 0; k < G * G; ++k) if (c[k]) on[k] = 1;
      }
      return true;
    };
    for (int i = 0; i < nC; ++i) {
      std::vector<char> on;
      if (!cellsOfLabels(pd.comps[i].labels, on)) { pd.actAll[i] = 1; continue; }
      std::vector<char> col(G, 0); for (int a = 0; a < G; ++a) for (int b = 0; b < G; ++b) if (on[a * G + b]) col[a] = 1;
      pd.act[i] = runs(col, pt.X0, pt.X1);
    }
    for (GVLine& v : pd.vlines) {
      if (v.side || v.labels.empty()) continue;
      std::vector<char> on;
      if (!cellsOfLabels(v.labels, on)) continue;
      std::vector<char> row(G, 0);
      for (int a = 0; a < G; ++a) {  // the columns that the line runs in (two when it lies on a line of the grid)
        const Q xa = a == 0 ? pt.X0 : pt.X0 + (pt.X1 - pt.X0) * Q((long long)a, (long long)G), xb = a + 1 == G ? pt.X1 : pt.X0 + (pt.X1 - pt.X0) * Q((long long)(a + 1), (long long)G);
        if (v.x.cmp(xa) < 0 || v.x.cmp(xb) > 0) continue;
        for (int b = 0; b < G; ++b) if (on[a * G + b]) row[b] = 1;
      }
      if (!v.x.isRational()) continue;  // (the arrangement cuts vertical lines at rational x only)
      v.clipY = true; v.yact = runs(row, pt.Y0, pt.Y1);
    }
  }
  bool inAct(const PD& pd, int i, const AlgReal& x) const {
    if (!pd.clip || pd.actAll[i]) return true;
    for (const auto& ab : pd.act[i]) if (x.cmp(ab.first) >= 0 && x.cmp(ab.second) <= 0) return true;
    return false;
  }
  bool actMeet(const PD& pd, int i, int j) const {
    if (!pd.clip) return true;
    if (pd.actAll[i]) return pd.actAll[j] || !pd.act[j].empty();
    if (pd.actAll[j]) return !pd.act[i].empty();
    for (const auto& a : pd.act[i]) for (const auto& b : pd.act[j]) if (!(a.second < b.first) && !(b.second < a.first)) return true;
    return false;
  }

  void addVLine(PD& pd, const AlgReal& x, const std::vector<int>& labels, bool side) {
    for (GVLine& v : pd.vlines) if (AlgReal::cmp(v.x, x) == 0) { v.labels = merged(v.labels, labels); v.side = v.side || side; return; }
    GVLine v; v.x = x; v.labels = labels; v.side = side; pd.vlines.push_back(std::move(v));
  }
  void buildComps(PD& pd) {
    const GPatch& pt = pd.geo;
    std::vector<int> sources;
    for (int p = 0; p < P_; ++p) if (p != pt.surf && (incl(pt.surf, p) || p == pt.seamPlane)) sources.push_back(p);  // (the plane of the seam always: its curve bounds the patch, wherever that plane's own faces are)
    if (pt.seamPlane >= P_) sources.push_back(pt.seamPlane);
    for (int q = 0; q < Q_; ++q) if (CURVED + q != pt.surf && incl(pt.surf, CURVED + q)) sources.push_back(CURVED + q);
    for (int t = 0; t < (int)tori_.size(); ++t) if (TORUS + t != pt.surf && incl(pt.surf, TORUS + t)) sources.push_back(TORUS + t);
    if (pt.kind == 5) for (int j = 0; j < (int)npat_.size(); ++j) if (NPATCH + j != pt.surf && patchesOfDifferentSolids(pt.surf - NPATCH, j)) sources.push_back(NPATCH + j);  // (M5: NURBS x NURBS, through the other patch's implicit equation)
    const size_t nFull = sources.size();  // the rest only give their names to curves that are already there
    if (prune_) { auto it = lab_.find(pt.surf); if (it != lab_.end()) for (int g : it->second) if (g != pt.seamPlane) sources.push_back(g); }
    addVLine(pd, AlgReal(pt.X0), {}, true); addVLine(pd, AlgReal(pt.X1), {}, true);
    if (pt.kind == 5) {  // the four sides are real curves (a pole, at the bottom, has no name: its side is a point)
      const int i = pt.surf - NPATCH, b = sideBottom(pt.rot);
      pd.vlines[0].labels = sideLabels(i, (b + 3) % 4); pd.vlines[1].labels = sideLabels(i, (b + 1) % 4);
      pd.edgeLine[0].labels = sideLabels(i, b); pd.edgeLine[1].labels = sideLabels(i, (b + 2) % 4);
    }
    if (pt.root) {
      pd.gsign = gradSign(pt.surf);
      // every other surface with faces, whether its curve is in the chart or not: the points next to a cell must not lie beyond one
      for (const auto& [g, boxes] : fbox_) { if (g == pt.surf) continue; BiPoly A, B; pullBackRoot(triSurf(g), pt, A, B); if (!(A.isZero() && B.isZero())) pd.others.push_back(triSurf(g)); }
      if (!prune_) { pd.others.clear(); }
      // (M5) ... and the NURBS patches: the algebraic surface each lies on (more than the patch itself: the points next to a cell are then only chosen more carefully)
      for (int i = 0; i < (int)npat_.size(); ++i) if (isCarrier(NPATCH + i)) pd.others.push_back(patchTri(i));
    }
    for (size_t si = 0; si < sources.size(); ++si) {
      const int g = sources[si]; const bool nameOnly = si >= nFull;
      // the curves of this surface in the chart: (curve, the label it gets)
      std::vector<std::pair<BiPoly, int>> parts;
      if (!pt.root) parts.push_back({pullBack(triSurf(g), pt.N, pt.D), g});
      else {
        BiPoly A, B; pullBackRoot(triSurf(g), pt, A, B);
        if (A.isZero() && B.isZero()) continue;  // (the other half of the same double cone)
        if (!prune_ && isCarrier(g)) pd.others.push_back(triSurf(g));
        if (!isConstant(pt.D)) for (;;) { BiPoly a = A, b = B; if ((A.isZero() || tryDivide(a, pt.D)) && (B.isZero() || tryDivide(b, pt.D)) && !(isConstant(a) && isConstant(b))) { A = a; B = b; } else break; }
        if (B.isZero()) parts.push_back({A, g});                    // the same curve on both sheets
        else if (A.isZero()) parts.push_back({B * pt.rq, g});       // w B = 0: the fold, and the curve B = 0 on both sheets
        else {
          const BiPoly g0 = biGcd(A, B);
          if (!isConstant(g0)) { parts.push_back({g0, g}); A = biDivide(A, g0); B = biDivide(B, g0); }
          pd.rtest[g] = {A, B}; parts.push_back({A * A - pt.rq * B * B, GHOST + g});
        }
      }
      for (auto& part : parts) {
      BiPoly F = part.first; const int g = part.second;
      if (F.isZero() && pt.kind == 5 && g < NPATCH) {
        // (M5) the whole patch lies on this surface. If the surface carries a face of the OTHER solid, faces of the two
        // solids may coincide there - on two different charts, which the engine cannot bring together yet.
        const int me = pt.surf - NPATCH; bool mine[2] = {false, false};
        for (const PatFace& pf : patFaces_) if (pf.patch == me) mine[pf.solid] = true;
        for (int sj = 0; sj < 2; ++sj) {
          if (mine[sj] && !mine[1 - sj]) {
            bool other = false; const int so = 1 - sj;
            if (g < CURVED) { if (g < (int)onPlane_.size()) for (int fi : onPlane_[g]) if (F_[fi].solid == so) other = true; }
            else if (g < TORUS) other = !sig_[so][g - CURVED].empty();
            else for (const TorFace& tf : torFaces_) if (tf.tor == g - TORUS && tf.solid == so) other = true;
            if (other) throw BoolError("unsupported", "a NURBS patch that lies on a surface of the other solid (faces that may coincide)");
          }
        }
      }
      if (F.isZero()) continue;  // (the other half of the same double cone)
      if (!pt.root && !isConstant(pt.D)) while (!isConstant(F) && tryDivide(F, pt.D)) {}
      const Poly cx = contentX(F);
      if (cx.deg() >= 1) {
        F = divideX(F, cx);
        std::vector<AlgReal> rs = AlgReal::roots(cx); bool any = false;
        for (AlgReal& r : rs) if (r.cmp(pt.X0) >= 0 && r.cmp(pt.X1) <= 0) {
          if (nameOnly) { for (GVLine& v : pd.vlines) if (!v.labels.empty() && AlgReal::cmp(v.x, r) == 0) { v.labels = merged(v.labels, {g}); any = true; } continue; }
          addVLine(pd, r, {g}, false); any = true;
        }
        if (any) pd.vpolys.push_back(squareFree(cx));
      }
      if (pt.collapsedBottom) stripY(F, Poly({Q(0), Q(1)}));
      if (pt.kind == 5) {
        // (M5) a factor in t alone without a root in the square is no curve: the weight of a rational patch (1 + t^2) comes
        // out of a plane square to the axis of a solid of revolution. Left in, it would share a factor with everything.
        const BiPoly S = F.swapXY(); const Poly gy = contentX(S);
        if (gy.deg() >= 1) { bool root = false; for (const AlgReal& a : AlgReal::roots(gy)) if (a.cmp(pt.Y0) >= 0 && a.cmp(pt.Y1) <= 0) root = true; if (!root) F = divideX(S, gy).swapXY(); }
      }
      F = squareFree(F);
      if (isConstant(F)) continue;
      // A common factor of F and a curve of the chart shows on the line x = x0 as a common root, when F keeps its
      // degree in y there (the factor then keeps its own): most pairs are told apart by that, without a gcd in two variables.
      static const Q x0 = Q(BigInt(5), BigInt(17));
      Poly f0 = F.atX(x0); bool pre = F.degY() >= 1 && f0.deg() == F.degY();
      for (size_t i = 0; i < pd.comps.size() && !isConstant(F); ++i) {
        if (pre && polyGcd(f0, pd.comps[i].at0).deg() < 1) continue;
        const BiPoly h = biGcd(F, pd.comps[i].F);
        if (isConstant(h)) continue;
        const BiPoly rest = biDivide(pd.comps[i].F, h); F = biDivide(F, h);
        f0 = F.atX(x0); pre = F.degY() >= 1 && f0.deg() == F.degY();
        const std::vector<int> L = merged(pd.comps[i].labels, {g});
        if (isConstant(rest)) pd.comps[i].labels = L;
        else { pd.comps[i].F = rest; pd.comps[i].at0 = rest.atX(x0); GComp c; c.F = h; c.at0 = h.atX(x0); c.labels = L; pd.comps.push_back(std::move(c)); }
      }
      if (!isConstant(F) && !nameOnly) { GComp c; c.F = F; c.at0 = f0; c.labels = {g}; pd.comps.push_back(std::move(c)); }
      }
    }
    // a curve along the bottom or the top of the window: it is the window's line (the arrangement holds that line once)
    for (int side = 0; side < 2; ++side) {
      const BiPoly line = BiPoly::Y() - BiPoly::constant(side ? pt.Y1 : pt.Y0);
      for (size_t i = 0; i < pd.comps.size(); ++i) {
        const BiPoly h = biGcd(line, pd.comps[i].F);
        if (isConstant(h)) continue;
        pd.edgeLine[side].labels = merged(pd.edgeLine[side].labels, pd.comps[i].labels);
        const BiPoly rest = biDivide(pd.comps[i].F, h);
        if (isConstant(rest)) { pd.comps.erase(pd.comps.begin() + i); --i; } else pd.comps[i].F = rest;
      }
      GComp& e = pd.edgeLine[side];
      if (!e.labels.empty() && !pt.root) describe(pt, e.labels, false, e.kind, e.conic, e.qpair, e.proto);
    }
    if (pt.root) return;  // (which surfaces really pass along a curve is known arc by arc only: described when the edges are made)
    for (GComp& c : pd.comps) describe(pt, c.labels, false, c.kind, c.conic, c.qpair, c.proto);
    for (GVLine& v : pd.vlines) { int cn, qp; describe(pt, v.labels, true, v.kind, cn, qp, v.proto); }
  }
  // What kind of edge a curve of the patch gives: from the set of all surfaces through it.
  void describe(const GPatch& pt, const std::vector<int>& labels, bool vertical, int& kind, int& conic, int& qpair, HalfEdge& proto) {
    // (M5) a curve on a NURBS patch, or along a side of one, has no formula of its own: it is named by the surfaces through it
    { bool patchy = pt.kind == 5; for (int g : labels) if (g >= NPATCH) patchy = true;
      if (patchy) { kind = 3; conic = qpair = -1; proto = HalfEdge(); proto.kind = EKind::Toric; return; } }
    std::vector<int> pl, cu; bool torus = false;
    for (int g : merged(labels, {pt.surf})) { if (isTorusId(g)) { torus = true; continue; } (isPlaneId(g) ? pl : cu).push_back(g < CURVED ? g : g - CURVED); }
    kind = 0; conic = qpair = -1; proto = HalfEdge(); proto.kind = EKind::Line;
    if (torus && !(pl.size() >= 2 || (pl.size() == 1 && !cu.empty()) || cu.size() >= 2)) { kind = 3; proto.kind = EKind::Toric; return; }  // a curve that only the torus and one more surface (or a seam) describe
    auto ruling = [&](int q) { proto.hasCarrier = false; if (q < K_) proto.ld = cyls_[q].a; else { proto.ray = true; proto.lp = cones_[q - KJ_].v; proto.ld = cones_[q - KJ_].a; } };
    if (pl.size() >= 2) {  // the line of two planes
      const V3& n0 = planes_[pl[0]].n; const V3& n1 = planes_[pl[1]].n; const V3 d = cross(n0, n1);
      proto.hasCarrier = true; proto.ld = d; proto.lp = cross(n1 * planes_[pl[0]].d - n0 * planes_[pl[1]].d, d) * (Q(1) / dot(d, d));
      return;
    }
    if (pl.size() == 1 && !cu.empty()) {
      const int q = cu[0]; const PKey& P = planes_[pl[0]];
      if (q < K_ && dot(P.n, cyls_[q].a).sign() == 0) { ruling(q); return; }                       // a plane along the axis: rulings
      if (q >= KJ_ && dot(P.n, cones_[q - KJ_].v) == P.d) { ruling(q); return; }                    // a plane through the apex: rulings
      kind = 1; conic = pl[0] * Q_ + q; proto.kind = EKind::Arc; proto.conic = conic;
      return;
    }
    if (pl.empty() && cu.size() >= 2) {
      const int c = pt.kind == 4 ? cu[0] : pt.surf - CURVED; int o = -1; for (int g : cu) if (g != c && o < 0) o = g;
      if (vertical) { ruling(isRuled(c) ? c : o); return; }  // a straight line that two surfaces share
      int i = c, j = o; if (!isRuled(i)) std::swap(i, j);
      if (!isRuled(i)) { kind = -1; return; }  // two spheres outside their common plane: at most a point where they touch, never an edge
      auto it = qpairId_.find({std::min(i, j), std::max(i, j)});
      if (it == qpairId_.end()) { it = qpairId_.emplace(std::make_pair(std::min(i, j), std::max(i, j)), (int)qpairs_.size()).first; qpairs_.push_back(QPair{i, j, false}); M_.quartics.push_back({i, j}); qverts_.emplace_back(); }
      kind = 2; qpair = it->second; proto.kind = EKind::Quartic; proto.conic = qpair;
      return;
    }
    if (pl.empty() && cu.size() == 1 && vertical && isRuled(cu[0])) { ruling(cu[0]); return; }  // a seam of a cylinder or a cone
    kind = -1;  // a bound of the window: never an edge
  }

  // ------------------------------------------------------------ vertices
  bool inWindow(const GPatch& pt, const Pt2& p) const { return p.xw.cmp(pt.X0) >= 0 && p.xw.cmp(pt.X1) <= 0 && p.y.cmp(pt.Y0) >= 0 && p.y.cmp(pt.Y1) <= 0; }
  // A vertex of the patch at the chart point p. surfs: the surfaces (other than the patch's own) through it, when the
  // point matters outside this chart; nullptr for points that only the arrangement of this chart needs.
  // force: the point lies on a real line of the chart (a seam), so it is a vertex even when every curve through it is a ghost.
  void addV(PD& pd, const Pt2& p, const std::vector<int>* surfs, int gid = -1, bool force = false) {
    const GPatch& pt = pd.geo;
    if (!inWindow(pt, p)) {
      // Outside this chart's window, but the point may lie inside the window of a chart that left it to this one (the
      // windows do not cover the same part of space: a cone's chart reaches beyond the box of the operands, where the
      // planes' charts end). It becomes a vertex all the same, and every chart places it if it sees it.
      // (Only where the patches of the surface do not cover it between them: a plane, and a cylinder or a cone beyond
      // the ends of its window along the axis. A point outside the window of one patch of a sphere or a torus, or of
      // one half of a cylinder, lies in the window of another patch, which finds it itself.)
      // (A cone's chart is one nappe, y > 0; the curve of the cone in another chart is the curve of both. A point with
      // y < 0 lies on the other nappe, in no patch of the cone, and must go the same way: until 2026-12-05 it was
      // dropped, and two curves then crossed without a vertex in the chart that had left the point to the cone's.)
      const bool open = pt.kind == 0 || ((pt.kind == 1 || pt.kind == 3) && p.xw.cmp(pt.X0) >= 0 && p.xw.cmp(pt.X1) <= 0);
      if (surfs && gid < 0 && !pt.root && !pt.hasMask && open) {
        const int id = addVertexC(pointAt(pt, p.x, p.y));
        auto& s = gsurfs_[id]; s.insert(pt.surf); for (int g : *surfs) if (g < P_ || g >= CURVED) s.insert(g);
      }
      // (The same in a root chart of a cylinder or a cone - the other nappe, or beyond the ends of the window along the
      // axis: the point of this sheet, with the surfaces that really pass through it. Inside the window in x: outside
      // it the two sheets have no points.)
      if (surfs && gid < 0 && pt.root && (pt.kind == 1 || pt.kind == 3) && p.xw.cmp(pt.X0) >= 0 && p.xw.cmp(pt.X1) <= 0) {
        std::vector<int> real; std::array<AlgReal, 3> X;
        if (rootVertex(pd, p.x, p.y, *surfs, real, &X)) { const int id = addVertexC(X); auto& s = gsurfs_[id]; s.insert(pt.surf); for (int g : real) if (g < P_ || g >= CURVED) s.insert(g); }
      }
      return;
    }
    if (surfs && gid < 0 && pt.root) {
      std::vector<int> real; std::array<AlgReal, 3> X;
      if (rootVertex(pd, p.x, p.y, *surfs, real, &X, force)) {
        gid = addVertexC(X);
        auto& s = gsurfs_[gid]; s.insert(pt.surf); for (int g : real) if (g < P_ || g >= CURVED) s.insert(g);
      }
    } else
    if (surfs && gid < 0 && !(pt.hasMask && signAt(pt.mask, p.x, p.y) > 0)) {
      gid = addVertexC(pointAt(pt, p.x, p.y));
      auto& s = gsurfs_[gid]; s.insert(pt.surf); for (int g : *surfs) if (g < P_ || g >= CURVED) s.insert(g);
    }
    const double px = p.x.toDouble(), py = p.y.toDouble();
    for (CadVertex& v : pd.verts) {
      double vx, vy; v.doubles(vx, vy);
      if (std::fabs(vx - px) > 1e-7 * (1 + std::fabs(px)) || std::fabs(vy - py) > 1e-7 * (1 + std::fabs(py))) continue;
      if (AlgReal::cmp(v.xw, p.xw) != 0 || AlgReal::cmp(v.y, p.y) != 0) continue;
      if (gid >= 0) { if (v.id >= 0 && v.id != gid) internal("one chart point with two vertices"); v.id = gid; pd.gids.insert(gid); }
      return;
    }
    CadVertex v; v.x = p.x; v.y = p.y; v.xw = p.xw; v.id = gid; pd.verts.push_back(std::move(v));
    if (gid >= 0) pd.gids.insert(gid);
  }
  // ------------------------------------------------------------ (M5) NURBS patches and the charts of planes
  // the arc from elsewhere that a piece is (its index into pd.farcs), or -1
  static int foreignOf(const PD& pd, int piece) { const int c = pd.cad.pieces[piece].curve, n = (int)pd.cad.curves.size(); return c >= n ? c - n : -1; }
  static bool windowLine(const PD& pd, int piece) { const int c = pd.cad.pieces[piece].curve; return c == pd.cad.bottom || c == pd.cad.top; }
  const PD* chartOfPlane(int g) const { for (const PD& o : patches_) if (o.geo.kind == 0 && o.geo.surf == g) return &o; return nullptr; }
  // On the patch `pat`, the chart coordinate x of the chart `S` of another surface is a ratio A / B of two polynomials
  // (planes: linear over constant; cylinders and cones: the slope of the line from the chart's rational ruling; spheres:
  // the stereographic coordinate). False: that chart has no such formula here (a root chart, a torus).
  bool chartXOnPatch(const GPatch& S, const GPatch& pat, BiPoly& A, BiPoly& B) const {
    auto lin = [&](const V3& l, const Q& l0) { return scaled(pat.N[0], l[0]) + scaled(pat.N[1], l[1]) + scaled(pat.N[2], l[2]) + scaled(pat.D, l0); };
    if (S.root) {
      // Root charts (a surface without a rational point: two sheets over a plane, meeting in a fold): x is a coordinate
      // of that plane - linear in X. Which sheet a point lies on is the chart's own business (toChart).
      if (S.kind == 2) { const Sphere& sp = sphs_[S.surf - CURVED - K_]; A = lin(V3(Q(1), Q(0), Q(0)), Q(0) - sp.c[0]); B = pat.D; }
      else if (S.kind == 1 || S.kind == 3) {
        const RuledFrame& fr = frame_[S.surf - CURVED];
        A = lin(fr.e1 * (Q(1) / fr.gu), Q(0) - dot(fr.o, fr.e1) / fr.gu);
        B = fr.cone ? lin(fr.a * (Q(1) / fr.aa), Q(0) - dot(fr.o, fr.a) / fr.aa) : pat.D;
      } else return false;
      if (S.flip) A = scaled(A, Q(-1));
      return true;
    }
    if (S.kind == 0) { const Q a = dot(S.p1, S.p1); A = lin(S.p1, Q(0) - dot(S.O, S.p1)); B = scaled(pat.D, a); return true; }
    if (S.kind == 2) {
      const Sphere& sp = sphs_[S.surf - CURVED - K_];
      A = lin(V3(Q(1), Q(0), Q(0)), Q(0) - sp.c[0]);
      B = scaled(pat.D, S.rad) + scaled(lin(V3(Q(0), Q(0), Q(1)), Q(0) - sp.c[2]), S.second ? Q(1) : Q(-1));
    } else if (S.kind == 1 || S.kind == 3) {
      const RuledFrame& fr = frame_[S.surf - CURVED];
      const BiPoly u = lin(fr.e1 * (Q(1) / fr.gu), Q(0) - dot(fr.o, fr.e1) / fr.gu), v = lin(fr.e2 * (Q(1) / fr.gv), Q(0) - dot(fr.o, fr.e2) / fr.gv);
      const BiPoly unit = fr.cone ? lin(fr.a * (Q(1) / fr.aa), Q(0) - dot(fr.o, fr.a) / fr.aa) : pat.D;  // (on a cone u and v are taken per unit of height)
      const BiPoly pp = u - scaled(unit, S.u0), ww = v - scaled(unit, S.v0);
      if (!S.second) { A = ww; B = pp; } else { A = scaled(pp, Q(-1)); B = ww; }
    } else if (S.kind == 4) {
      BiPoly Ay, By; return torusChartOnPatch(S, pat, A, B, Ay, By);
    } else return false;
    if (S.flip) A = scaled(A, Q(-1));
    return true;
  }
  // The same for both coordinates of a (rational) chart of a torus: x = A / B round the axis, y = Ay / By round the tube.
  // With w = X - c: the distance from the axis is rho = (w.w + R^2 - r^2) / (2 R) on the torus, the direction round the
  // axis (u, v) = (e1.w / gu, e2.w / gv) / rho, and each circle is charted by the slope of the line from its rational point.
  bool torusChartOnPatch(const GPatch& S, const GPatch& pat, BiPoly& A, BiPoly& B, BiPoly& Ay, BiPoly& By) const {
    if (S.kind != 4 || S.root) return false;
    const Torus& T = tori_[S.surf - TORUS]; const Q aa = dot(T.a, T.a);
    auto lin = [&](const V3& l, const Q& l0) { return scaled(pat.N[0], l[0]) + scaled(pat.N[1], l[1]) + scaled(pat.N[2], l[2]) + scaled(pat.D, l0); };
    BiPoly ww;  // D^2 w.w
    for (int k = 0; k < 3; ++k) { V3 e(Q(0), Q(0), Q(0)); e[k] = Q(1); const BiPoly wk = lin(e, Q(0) - T.c[k]); ww = ww + wk * wk; }
    const BiPoly D2 = pat.D * pat.D, rho = scaled(ww + scaled(D2, T.R * T.R - T.r * T.r), Q(1) / (Q(2) * T.R));  // D^2 rho
    const BiPoly lu = lin(S.e1 * (Q(1) / S.gu), Q(0) - dot(T.c, S.e1) / S.gu) * pat.D, lv = lin(S.e2 * (Q(1) / S.gv), Q(0) - dot(T.c, S.e2) / S.gv) * pat.D;  // D^2 (u rho), D^2 (v rho)
    const BiPoly pp = lu - scaled(rho, S.u1), wq = lv - scaled(rho, S.v1);
    if (!S.second) { A = wq; B = pp; } else { A = scaled(pp, Q(-1)); B = wq; }
    if (S.flip) A = scaled(A, Q(-1));
    const BiPoly xt = rho - scaled(D2, T.R + T.r), yt = lin(T.a * (Q(1) / aa), Q(0) - dot(T.c, T.a) / aa) * pat.D;
    if (!S.second2) { Ay = yt; By = xt; } else { Ay = scaled(xt, Q(-1)); By = yt; }
    return true;
  }
  // the charts (of planes, cylinders, spheres, cones) of the surfaces in a list of labels; refuses a surface whose charts have no formula for x
  std::vector<const PD*> chartsOf(const std::vector<int>& L) const {
    std::vector<const PD*> r;
    for (int g : L) { if (g >= SEAM) continue; for (const PD& o : patches_) if (o.geo.surf == g && o.geo.kind != 5) {
      if (o.geo.root && o.geo.kind == 4) throw BoolError("unsupported", "a NURBS patch crossing a torus without a rational chart");
      r.push_back(&o); } }
    return r;
  }
  // Where a curve of a patch that lies in a plane with a chart turns back in that chart's x: vertices of the patch's
  // chart, so that every piece of the curve is monotone there (an arc from elsewhere must be). A piece that runs at
  // constant x of the plane's chart is refused.
  void patchTurnings(PD& pd) {
    const GPatch& pt = pd.geo;
    auto refuse = [&] { throw BoolError("unsupported", "a curve on a NURBS patch that runs at a constant coordinate of another surface's chart"); };
    auto rat = [](const Q& x, const AlgReal& y) { Pt2 p; p.x = p.xw = AlgReal(x); p.y = y; return p; };
    auto in01 = [](const AlgReal& a) { return a.cmp(Q(0)) >= 0 && a.cmp(Q(1)) <= 0; };
    // also where the curve passes the sides of that chart's window (the seams between the two halves of a cylinder, a
    // cone): a vertex there, so that every piece lies in one chart. (x = x0 is a plane through the chart's rational
    // ruling; its other points on the curve only cut the curve once more.) For a sphere: its seam plane.
    auto seams = [&](const PD* o, const BiPoly& A, const BiPoly& B) {
      std::vector<BiPoly> r;
      if (!o->geo.root && (o->geo.kind == 1 || o->geo.kind == 3 || o->geo.kind == 4)) for (const Q& x0 : {o->geo.X0, o->geo.X1}) r.push_back(A - scaled(B, x0));
      if (o->geo.root && o->geo.seamPlane >= 0) r.push_back(pullBack(triSurf(o->geo.seamPlane), pt.N, pt.D));  // (the fold between the two sheets)
      if (o->geo.kind == 4) { BiPoly A2, B2, Ay, By; torusChartOnPatch(o->geo, pt, A2, B2, Ay, By); for (const Q& y0 : {o->geo.Y0, o->geo.Y1}) r.push_back(Ay - scaled(By, y0)); }  // (the seams round the tube)
      if (!o->geo.root && o->geo.kind == 2 && o->geo.seamPlane >= 0) r.push_back(pullBack(triSurf(o->geo.seamPlane), pt.N, pt.D));
      return r;
    };
    for (const GComp& c : pd.comps) for (const PD* o : chartsOf(c.labels)) {
      BiPoly A, B; chartXOnPatch(o->geo, pt, A, B);
      const BiPoly xs = A.dX() * B - A * B.dX(), xt = A.dY() * B - A * B.dY(), J = c.F.dX() * xt - c.F.dY() * xs;
      // (a part of the curve along which x is constant - a ruling that the patch shares with a cylinder - turns nowhere: it
      // becomes a vertical line of that chart. The rest of the curve is looked at without it.)
      if (!J.isZero()) {
        BiPoly Fr = c.F, Jr = J; const BiPoly g = biGcd(c.F, J);
        if (!isConstant(g)) { Fr = biDivide(c.F, g); Jr = Fr.dX() * xt - Fr.dY() * xs; }
        if (!isConstant(Fr)) { std::vector<Pt2> pts; try { pts = solveSystem(Fr, Jr); } catch (const NotCoprime&) { refuse(); } for (const Pt2& q : pts) addV(pd, q, &c.labels); }
      }
      for (const BiPoly& H : seams(o, A, B)) { if (H.isZero()) continue; std::vector<Pt2> hs; try { hs = solveSystem(c.F, H); } catch (const NotCoprime&) { refuse(); } for (const Pt2& q : hs) addV(pd, q, &c.labels); }
      if (o->geo.root && o->geo.seamPlane >= 0) {
        // A root chart also holds, for every other surface T, the curve of T on the OTHER sheet (a ghost: the same chart
        // point, the mirror image in the fold's plane). Where this patch's curve passes over such a ghost in the chart,
        // the arrangement needs a vertex although nothing meets in space: the points of the cut whose mirror image lies on T.
        const PKey& fp = planes_[o->geo.seamPlane]; const Q nn = dot(fp.n, fp.n);
        const BiPoly h = scaled(pt.N[0], fp.n[0]) + scaled(pt.N[1], fp.n[1]) + scaled(pt.N[2], fp.n[2]) - scaled(pt.D, fp.d);  // D (n.X - d)
        BiPoly Nm[3]; for (int k = 0; k < 3; ++k) Nm[k] = pt.N[k] - scaled(h, Q(2) * fp.n[k] / nn);
        std::set<int> others;
        for (const GComp& oc : o->comps) for (int L : oc.labels) { const int g = (L >= GHOST && L < NPATCH) ? L - GHOST : L; if (g != pt.surf && (g < P_ || (g >= CURVED && g < SEAM))) others.insert(g); }
        for (int g : others) {
          const BiPoly G = pullBack(triSurf(g), Nm, pt.D);
          if (G.isZero()) continue;
          std::vector<Pt2> hs; try { hs = solveSystem(c.F, G); } catch (const NotCoprime&) { continue; }
          for (const Pt2& q : hs) addV(pd, q, &c.labels);
        }
      }
    }
    for (int sd = 0; sd < 2; ++sd) for (const PD* o : chartsOf(pd.edgeLine[sd].labels)) {  // bottom and top: x along s
      BiPoly A, B; chartXOnPatch(o->geo, pt, A, B); const Q t0 = sd ? pt.Y1 : pt.Y0;
      const Poly g = (A.dX() * B - A * B.dX()).atY(t0);
      auto add = [&](const Poly& h) { if (h.deg() >= 1) for (AlgReal& r : AlgReal::roots(h)) if (in01(r)) { Pt2 q; q.x = q.xw = r; q.y = AlgReal(t0); addV(pd, q, &pd.edgeLine[sd].labels); } };
      add(g); for (const BiPoly& H : seams(o, A, B)) add(H.atY(t0));
    }
    for (const GVLine& v : pd.vlines) for (const PD* o : chartsOf(v.labels)) {  // lines s = const: x along t
      BiPoly A, B; chartXOnPatch(o->geo, pt, A, B); const BiPoly xt = A.dY() * B - A * B.dY();
      std::vector<BiPoly> all{xt}; for (const BiPoly& H : seams(o, A, B)) all.push_back(H);
      if (!v.x.isRational()) {  // the line s = (a root of one of the chart's polynomials in s)
        for (const Poly& vp : pd.vpolys) for (const BiPoly& G : all) {
          if (G.isZero()) continue;
          std::vector<Pt2> pts; try { pts = solveSystem(BiPoly::ofX(vp), G); } catch (const NotCoprime&) { continue; }
          for (const Pt2& q : pts) if (AlgReal::cmp(q.xw, v.x) == 0 && in01(q.y)) addV(pd, q, &v.labels);
        }
        continue;
      }
      for (const BiPoly& G : all) {
        const Poly g = G.atX(v.x.lo());
        if (g.deg() >= 1) for (AlgReal& r : AlgReal::roots(g)) if (in01(r)) addV(pd, rat(v.x.lo(), r), &v.labels);
      }
    }
  }
  // The number of roots Y of F(x, Y) with Y0 < Y < y for a point (x, y) ON the curve F (both built on one root).
  static int rankOnCurve(const BiPoly& F, const AlgReal& x, const AlgReal& y, const Q& Y0) {
    std::vector<AlgReal> g; for (const Poly& c : F.c) g.push_back(valueAt(c, x));
    auto trim = [](std::vector<AlgReal>& p) { while (!p.empty() && p.back().sign() == 0) p.pop_back(); };
    trim(g);
    if (g.size() < 2) throw Degenerate{};
    std::vector<std::vector<AlgReal>> chain{g, {}};
    for (size_t i = 1; i < g.size(); ++i) chain[1].push_back(g[i].affine(Q(0), Q((long long)i)));
    while (chain.back().size() > 1) {
      std::vector<AlgReal> r = chain[chain.size() - 2]; const std::vector<AlgReal>& d = chain.back();
      while (r.size() >= d.size()) {
        const AlgReal f = algDivide(r.back(), d.back()); const size_t sh = r.size() - d.size();
        for (size_t i = 0; i < d.size(); ++i) r[i + sh] = AlgReal::sum(r[i + sh], AlgReal::times(f, d[i]).affine(Q(0), Q(-1)));
        r.pop_back(); trim(r);
      }
      if (r.empty()) break;
      for (AlgReal& c : r) c = c.affine(Q(0), Q(-1));
      chain.push_back(std::move(r));
    }
    if (chain.back().size() > 1) throw Degenerate{};  // (a multiple root on this line: x is special for the curve)
    auto variations = [&](const AlgReal& t, bool root) {
      int v = 0, last = 0;
      for (size_t k = 0; k < chain.size(); ++k) {
        AlgReal val(Q(0)); for (size_t i = chain[k].size(); i-- > 0;) val = AlgReal::sum(AlgReal::times(val, t), chain[k][i]);
        const int sg = (k == 0 && root) ? 0 : val.sign();
        if (k == 0 && !root && sg == 0) throw Degenerate{};
        if (sg != 0) { if (last != 0 && sg != last) ++v; last = sg; }
      }
      return v;
    };
    // (Sturm: V(a) - V(b) counts the roots in (a, b]; b = y is one of them)
    return variations(AlgReal(Y0), false) - variations(y, true) - 1;
  }
  // The height, in the chart of the plane `pl`, of the piece `piece` of the patch chart `pp` above the plane chart's x = x0
  // (x0 strictly between the piece's ends there): the point of the piece on the plane {x = x0}, a third surface.
  AlgReal foreignHeight(const PD& pl, const PD& pp, int piece, const Q& x0) const {
    const Cad& cad = pp.cad; const CadPiece& pc = cad.pieces[piece]; const GPatch& pt = pp.geo;
    BiPoly HA, HB; if (!chartXOnPatch(pl.geo, pt, HA, HB)) internal("an arc from elsewhere in a chart without a formula for x");
    const BiPoly H = HA - scaled(HB, x0);
    // (x = x0 as a surface also holds other points - the chart's rational ruling, the other half: only a point that the chart itself puts at x0 counts)
    auto valid = [&](const AlgReal& sx, const AlgReal& tx) { AlgReal x, y; return toChart(pl.geo, pointAt(pt, sx, tx), x, y) && x.cmp(x0) == 0; };
    auto height = [&](const AlgReal& sx, const AlgReal& tx) { AlgReal x, y; if (!toChart(pl.geo, pointAt(pt, sx, tx), x, y)) internal("a point of an arc from elsewhere outside its chart"); return y; };
    auto strictlyBetween = [](const AlgReal& v, const AlgReal& a, const AlgReal& b) { const int c = AlgReal::cmp(a, b); return c < 0 ? (AlgReal::cmp(a, v) < 0 && AlgReal::cmp(v, b) < 0) : (AlgReal::cmp(b, v) < 0 && AlgReal::cmp(v, a) < 0); };
    if (pc.curve < 0) {  // along a line s = const
      if (!cad.walls[pc.wall].isRational()) {
        std::vector<Pt2> hits;
        for (const Poly& vp : pp.vpolys) {
          std::vector<Pt2> pts; try { pts = solveSystem(BiPoly::ofX(vp), H); } catch (const NotCoprime&) { internal("an arc from elsewhere runs along a line of the plane's chart"); }
          for (const Pt2& q : pts) if (AlgReal::cmp(q.xw, cad.walls[pc.wall]) == 0 && strictlyBetween(q.y, cad.verts[pc.vS].y, cad.verts[pc.vE].y) && valid(q.x, q.y)) hits.push_back(q);
        }
        if (hits.size() != 1) internal("an arc from elsewhere along a parameter line does not cross a line of the plane's chart once");
        return height(hits[0].x, hits[0].y);
      }
      const Q s0 = cad.walls[pc.wall].lo(); std::vector<AlgReal> hits;
      for (AlgReal& r : AlgReal::roots(H.atX(s0))) if (strictlyBetween(r, cad.verts[pc.vS].y, cad.verts[pc.vE].y) && valid(AlgReal(s0), r)) hits.push_back(r);
      if (hits.size() != 1) internal("an arc from elsewhere along a parameter line does not cross a line of the plane's chart once");
      return height(AlgReal(s0), hits[0]);
    }
    if (pc.curve == cad.bottom || pc.curve == cad.top) {  // along the bottom or the top of the square
      const Q t0 = pc.curve == cad.top ? pt.Y1 : pt.Y0; std::vector<AlgReal> hits;
      for (AlgReal& r : AlgReal::roots(H.atY(t0))) if (strictlyBetween(r, cad.verts[pc.vS].xw, cad.verts[pc.vE].xw) && valid(r, AlgReal(t0))) hits.push_back(r);
      if (hits.size() != 1) internal("an arc from elsewhere along a side of a patch does not cross a line of the plane's chart once");
      return height(hits[0], AlgReal(t0));
    }
    const BiPoly& F = pp.comps.at(pc.curve).F;
    std::vector<Pt2> pts; try { pts = solveSystem(F, H); } catch (const NotCoprime&) { internal("an arc from elsewhere runs along a line of the plane's chart"); }
    // the part of the square over which the piece runs (a piece cut by splitPiece: only up to / from the cut)
    const AlgReal sa = pc.hasLo ? AlgReal(pc.xLo) : cad.verts[pc.vS].xw, sb = pc.hasHi ? AlgReal(pc.xHi) : cad.verts[pc.vE].xw;
    std::vector<const Pt2*> cand;
    for (const Pt2& q : pts) if (AlgReal::cmp(sa, q.xw) < 0 && AlgReal::cmp(q.xw, sb) < 0 && q.y.cmp(pt.Y0) > 0 && q.y.cmp(pt.Y1) < 0 && valid(q.x, q.y)) cand.push_back(&q);
    if (cand.size() > 1) {  // other arcs of the curve run over the same part of the square: the one of this piece is told by its number from below
      const int par = pp.parent.empty() ? piece : pp.parent[piece]; std::vector<const Pt2*> mine;
      for (const Pt2* q : cand) {
        int sl = -1; for (int w = 0; w + 1 < (int)cad.walls.size() && sl < 0; ++w) { const int c0 = AlgReal::cmp(cad.walls[w], q->xw), c1 = AlgReal::cmp(q->xw, cad.walls[w + 1]); if (c0 < 0 && c1 < 0) sl = w; }
        if (sl < 0) throw BoolError("degenerate", "a line of a plane's chart meets a curve on a NURBS patch on a wall of the patch's chart");
        const int rk = rankOnCurve(F, q->x, q->y, pt.Y0);
        for (size_t k = 0; k < cad.slabs[sl].order.size(); ++k) if (cad.slabs[sl].order[k] == par && cad.slabs[sl].curve[k] == pc.curve && cad.slabs[sl].rank[k] == rk) mine.push_back(q);
      }
      cand = mine;
    }
    if (cand.size() != 1) internal("an arc from elsewhere does not cross a line of the plane's chart once");
    return height(cand[0]->x, cand[0]->y);
  }
  // A vertical line of the chart at x (if there is none yet), with the vertices the arrangement needs on it: its ends
  // and its points on every curve of the chart.
  void ensureVLine(PD& pd, const AlgReal& x) {
    const GPatch& pt = pd.geo;
    for (const GVLine& v : pd.vlines) if (AlgReal::cmp(v.x, x) == 0) return;
    addVLine(pd, x, {}, false);
    for (const Q& y : {pt.Y0, pt.Y1}) { Pt2 p; p.x = p.xw = x; p.y = AlgReal(y); addV(pd, p, nullptr); }
    if (x.isRational()) {
      for (const GComp& c : pd.comps) { const Poly g = c.F.atX(x.lo()); if (g.deg() >= 1) for (AlgReal& y : AlgReal::roots(g)) { Pt2 p; p.x = p.xw = x; p.y = y; if (inWindow(pt, p)) addV(pd, p, &c.labels); } }  // (a vertex of the solid: an edge along the curve may end here)
      return;
    }
    // a polynomial with the root x: the resultant of the polynomial of the root x is built on and X - (x as a polynomial in that root)
    const Poly vp = squareFree(resultantY(BiPoly::ofY(x.basePoly()), BiPoly::X() - BiPoly::ofY(x.inBase())));
    pd.vpolys.push_back(vp);
    for (const GComp& c : pd.comps) {
      std::vector<Pt2> pts; try { pts = solveSystem(BiPoly::ofX(vp), c.F); } catch (const NotCoprime&) { internal("a curve of a chart contains a vertical line"); }
      for (const Pt2& p : pts) if (AlgReal::cmp(p.xw, x) == 0 && inWindow(pt, p)) addV(pd, p, &c.labels);
    }
  }
  // The arcs from elsewhere of a plane's chart: every piece of a patch's chart along which the plane runs. Called when the
  // patches' charts are arranged and the vertices of this chart are in place (pd.verts).
  void addForeign(PD& pd) {
    const int me = (int)(&pd - &patches_[0]);
    std::set<std::tuple<std::vector<int>, int, int>> seen;
    for (size_t pi = 0; pi < patches_.size(); ++pi) {
      const PD& pp = patches_[pi];
      if (pp.geo.kind != 5) continue;
      for (int q = 0; q < (int)pp.cad.pieces.size(); ++q) {
        const std::vector<int>& L = pp.plabels[q];
        if (std::find(L.begin(), L.end(), pd.geo.surf) == L.end()) continue;
        const CadPiece& pc = pp.cad.pieces[q]; const int a = pp.cad.verts[pc.vS].id, b = pp.cad.verts[pc.vE].id;
        if (a < 0 || b < 0) internal("a curve of a plane on a NURBS patch ends in a point without a vertex");
        if (pd.geo.kind != 0) {  // a surface with two charts: the piece lies in one of them (it was cut at the seams)
          const Pt2 m = sampleOn(pp, q); AlgReal cx, cy;
          if (!toChart(pd.geo, pointOnPiece(pp, q, m), cx, cy)) continue;
          if (pd.geo.hasMask && signAt(pd.geo.mask, cx, cy) >= 0) continue;
        }
        std::vector<int> set = merged(L, {pp.geo.surf});
        if (!seen.insert(std::make_tuple(set, std::min(a, b), std::max(a, b))).second) continue;  // (a side that two patches share: once)
        int ia = -1, ib = -1;
        for (size_t v = 0; v < pd.verts.size(); ++v) { if (pd.verts[v].id == a) ia = (int)v; if (pd.verts[v].id == b) ib = (int)v; }
        if (ia < 0 || ib < 0) internal("an end of an arc from elsewhere is not a vertex of the plane's chart");
        const int c = CadVertex::cmpX(pd.verts[ia], pd.verts[ib]);
        PD::FArc fa; fa.srcPd = (int)pi; fa.srcPiece = q;
        for (int g : set) if (g != pd.geo.surf) fa.labels.push_back(g);
        if (c == 0) {  // along a line x = const of this chart (a ruling shared with a cylinder, ...): that line, as a vertical line of the chart
          const AlgReal xv = pd.verts[ia].xw; ensureVLine(pd, xv);
          PD::OnPoly op; op.a = a; op.b = b; op.labels = fa.labels; op.srcPd = (int)pi; op.srcPiece = q; op.vertical = true; op.vx = xv;
          pd.onPoly.push_back(std::move(op)); continue;
        }
        {  // along a curve that this chart has already? (the piece lies on a surface that names that curve: exact, from the patch's own chart)
          auto shares = [&](const std::vector<int>& names) { for (int g : names) if (g != pd.geo.surf && g < NPATCH && std::find(L.begin(), L.end(), g) != L.end()) return true; return false; };
          PD::OnPoly op; op.a = a; op.b = b; op.labels = fa.labels; op.srcPd = (int)pi; op.srcPiece = q; bool found = false;
          for (size_t ci = 0; ci < pd.comps.size() && !found; ++ci) if (shares(pd.comps[ci].labels)) { op.comp = (int)ci; found = true; }
          for (const GVLine& v : pd.vlines) if (!found && !v.side && shares(v.labels)) { op.vertical = true; op.vx = v.x; found = true; }
          if (found) { pd.onPoly.push_back(std::move(op)); continue; }
        }
        CadForeign cf; cf.vS = c < 0 ? ia : ib; cf.vE = c < 0 ? ib : ia;
        const int src = (int)pi;
        cf.yAt = [this, me, src, q](const Q& x0) { return foreignHeight(patches_[me], patches_[src], q, x0); };
        pd.farcs.push_back(std::move(fa)); pd.cad.foreign.push_back(std::move(cf));
      }
    }
  }
  void nativeVertices(PD& pd) {
    const GPatch& pt = pd.geo; const int nC = (int)pd.comps.size();
    if (pt.kind == 5) {
      patchTurnings(pd);
      // the vertices of the operands on this patch: given with their parameters
      for (int si = 0; si < 2; ++si) {
        const MixedSolid& S = *S_[si];
        if (!toricOp_[si] || patMap_[si].empty() || opV_[si].empty()) continue;
        for (const auto& vp : S.onPatchVerts) {
          if (vp.patch < 0 || vp.patch >= (int)patMap_[si].size() || NPATCH + patMap_[si][vp.patch] != pt.surf || vp.vert < 0 || vp.vert >= (int)opV_[si].size()) continue;
          const int gidv = opV_[si][vp.vert];
          if (gidv < 0) continue;  // (a vertex that no face uses)
          Pt2 q; { const auto xy = fromSTa(pt.rot, vp.st[0], vp.st[1]); q.x = q.xw = xy[0]; q.y = xy[1]; }
          if (!inWindow(pt, q)) throw BoolError("input", "a vertex lies outside the NURBS patch it is said to be on");
          { const std::array<AlgReal, 3> X = pointAt(pt, q.x, q.y); for (int k = 0; k < 3; ++k) if (AlgReal::cmp(X[k], M_.verts[gidv].c[k]) != 0) throw BoolError("input", "the parameters of a vertex on a NURBS patch do not give that vertex"); }
          addV(pd, q, nullptr, gidv);
          // every surface through that point of the chart is a surface of the vertex (the charts of those surfaces must know it)
          std::vector<int> L;
          for (const GVLine& v : pd.vlines) if (!v.labels.empty() && AlgReal::cmp(v.x, q.x) == 0) L = merged(L, v.labels);
          for (const GComp& c : pd.comps) if (signAt(c.F, q.x, q.y) == 0) L = merged(L, c.labels);
          for (int sd = 0; sd < 2; ++sd) if (!pd.edgeLine[sd].labels.empty() && q.y.cmp(sd ? pt.Y1 : pt.Y0) == 0) L = merged(L, pd.edgeLine[sd].labels);
          for (int g : L) if (g < P_ || (g >= CURVED && g < SEAM) || g >= NPATCH) gsurfs_[gidv].insert(g);
        }
      }
    }
    const BiPoly bot = BiPoly::Y() - BiPoly::constant(pt.Y0), top = BiPoly::Y() - BiPoly::constant(pt.Y1);
    auto rat = [](const Q& x, const AlgReal& y) { Pt2 p; p.x = p.xw = AlgReal(x); p.y = y; return p; };
    const std::vector<int> none;
    for (const Q& x : {pt.X0, pt.X1}) for (const Q& y : {pt.Y0, pt.Y1}) addV(pd, rat(x, AlgReal(y)), pt.kind == 4 || pt.kind == 5 ? &none : nullptr);  // (on a torus the corners are where two seams cross)
    for (const GVLine& v : pd.vlines) {  // the ends of the vertical lines (on a cone the lower end is the apex)
      const bool real = !v.side || pt.seamSides || !v.labels.empty();
      const std::vector<int> L0 = merged(v.labels, pd.edgeLine[0].labels), L1 = merged(v.labels, pd.edgeLine[1].labels);
      Pt2 p; p.x = p.xw = v.x; p.y = AlgReal(pt.Y0); addV(pd, p, pt.collapsedBottom || pt.kind == 4 || (real && !pd.edgeLine[0].labels.empty()) ? &L0 : nullptr);
      p.y = AlgReal(pt.Y1); addV(pd, p, pt.kind == 4 || (real && !pd.edgeLine[1].labels.empty()) ? &L1 : nullptr);
      if (v.clipY) for (const auto& ab : v.yact) for (const Q& e : {ab.first, ab.second}) if (!(e == pt.Y0) && !(e == pt.Y1)) { p.y = AlgReal(e); addV(pd, p, nullptr); }  // where the line begins and ends
    }
    for (int i = 0; i < nC; ++i) {
      const GComp& ci = pd.comps[i];
      if (pd.clip && !pd.actAll[i] && pd.act[i].empty()) continue;  // (needed nowhere)
      if (ci.F.degY() >= 1) for (const Pt2& p : solveSystem(ci.F, ci.F.dY())) if (inAct(pd, i, p.xw)) addV(pd, p, &ci.labels);
      if (pd.clip && !pd.actAll[i]) for (const auto& ab : pd.act[i]) for (const Q& e : {ab.first, ab.second}) {  // where the curve begins and ends
        if (e == pt.X0 || e == pt.X1) continue;
        const Poly g = ci.F.atX(e);
        if (g.deg() < 0) internal("a curve of a chart contains a vertical line");
        if (g.deg() >= 1) for (AlgReal& y : AlgReal::roots(g)) addV(pd, rat(e, y), nullptr);
      }
      for (int j = i + 1; j < nC; ++j) {
        if (!actMeet(pd, i, j)) continue;
        const std::vector<int> L = merged(ci.labels, pd.comps[j].labels);
        // A common point of two curves is a common point of three surfaces. It is found once, in a chart of the surface
        // with the smallest number among them that has charts (planes first: the curves have the lowest degrees there),
        // and comes to the other charts as a given vertex. (A root chart needs its own solution: ghosts cross there too.)
        // (With only the needed curves in each chart, that chart must hold the curves of all the others.)
        if (!pt.root && pt.kind != 5) {  // (a point on a NURBS patch is found in the patch's own chart: no other chart has both curves)
          bool elsewhere = false;
          for (int g : L) if (g < pt.surf && g < SEAM && hasChart(g) && !elsewhere && !clips_.count(g)) {  // (a chart with cut curves may not have the two curves at this point)
            bool all = incl(g, pt.surf);
            for (int h : L) if (h != g && (h < P_ || (h >= CURVED && h < SEAM)) && !incl(g, h)) all = false;
            // (The plane of this surface's own seam is in no other chart. Its crossings with the curve of a surface with a
            // smaller number were left to that surface's chart, and so were never found: a sphere and a cylinder whose
            // curve crosses the sphere's seam went wrong inside the arrangement - caught only by the checks at the end.)
            for (int h : L) if (h >= P_ && h < CURVED) all = false;
            elsewhere = all;
          }
          if (elsewhere) continue;
        }
        for (const Pt2& p : solveSystem(ci.F, pd.comps[j].F)) if (inAct(pd, i, p.xw) && inAct(pd, j, p.xw)) addV(pd, p, &L);
      }
      { const std::vector<int> L = merged(ci.labels, pd.edgeLine[0].labels); for (const Pt2& p : solveSystem(ci.F, bot)) if (inAct(pd, i, p.xw)) addV(pd, p, pt.collapsedBottom || pt.kind == 4 || !pd.edgeLine[0].labels.empty() ? &L : nullptr, -1, pt.kind == 4); }
      { const std::vector<int> L = merged(ci.labels, pd.edgeLine[1].labels); for (const Pt2& p : solveSystem(ci.F, top)) if (inAct(pd, i, p.xw)) addV(pd, p, pt.kind == 4 || !pd.edgeLine[1].labels.empty() ? &L : nullptr, -1, pt.kind == 4); }
      for (const GVLine& v : pd.vlines) {
        if (!v.x.isRational() || !inAct(pd, i, v.x)) continue;
        const bool real = !v.side || pt.seamSides || !v.labels.empty(); const std::vector<int> L = merged(ci.labels, v.labels);
        const Poly g = ci.F.atX(v.x.lo());
        if (g.deg() < 0) internal("a curve of a chart contains a vertical line");
        if (g.deg() >= 1) for (AlgReal& y : AlgReal::roots(g)) {
          if (v.clipY) { bool on = false; for (const auto& ab : v.yact) if (y.cmp(ab.first) >= 0 && y.cmp(ab.second) <= 0) on = true; if (!on) continue; }  // (where the line is cut away, the curve passes it freely)
          addV(pd, rat(v.x.lo(), y), real ? &L : nullptr);
        }
      }
      for (const Poly& vp : pd.vpolys) {
        for (const Pt2& p : solveSystem(BiPoly::ofX(vp), ci.F)) {
          if (!inAct(pd, i, p.xw)) continue;
          for (const GVLine& v : pd.vlines) if (!v.x.isRational() && AlgReal::cmp(v.x, p.xw) == 0) { const std::vector<int> L = merged(ci.labels, v.labels); addV(pd, p, &L); }
        }
      }
    }
  }

  // ------------------------------------------------------------ classification of a cell
  // What the classification of a cell rests on, without the operation: on which side of the cell each operand has its
  // inside (bit 0: A below, 1: B below, 2: A above, 3: B above), or RAW_NONE - no face of either operand there, nothing
  // of the result whatever the operation. decide() is the only place where the operation enters. For two operations on
  // one arrangement (runToCells) the first run notes this per cell it asks (PD::raw), and the second, which asks the
  // same cells, takes it from there (takeCells): the rays and the point tests are made once.
  static constexpr int RAW_NONE = 16;
  mutable int lastRaw_ = RAW_NONE;
  int fromRaw(int r) const { if (r == RAW_NONE) return 0; const bool rb = apply((r & 1) != 0, (r & 2) != 0), ra = apply((r & 4) != 0, (r & 8) != 0); return rb == ra ? 0 : (rb ? 1 : -1); }
  int decide(const bool* bl, const bool* ab) const { lastRaw_ = (bl[0] ? 1 : 0) | (bl[1] ? 2 : 0) | (ab[0] ? 4 : 0) | (ab[1] ? 8 : 0); return fromRaw(lastRaw_); }
  // +1: the cell is a face of the result with the reference normal, -1: against it, 0: no face. May throw Degenerate / OnSurface.
  int classifyGen(const GPatch& pt, const V3& p, int pdIndex, int slab, int gap) const {
    for (int c = 0; c < 3; ++c) if (p[c].hi < glo_[c] || p[c].lo > ghi_[c]) return 0;
    if (toricOp_[0] || toricOp_[1]) {  // an operand with faces on tori: its faces are known cell by cell, and rays are followed through the arrangements
      bool has[2] = {false, false}, pos[2] = {true, true}, bl[2], ab[2];
      for (int si = 0; si < 2; ++si) {
        if (toricOp_[si]) { const int c = patches_[pdIndex].cover[si][slab][gap]; if (c >= 0) { has[si] = true; pos[si] = opFaces_[c].positive; } }
        else if (pt.kind == 4) { for (const TorFace& tf : torFaces_) if (tf.solid == si && TORUS + tf.tor == pt.surf) { has[si] = true; pos[si] = tf.outward; } }
        else if (pt.kind == 5) {}  // (a NURBS patch carries faces of the operand it belongs to only)
        else if (pt.kind == 0) { for (int fi : onPlane_[pt.surf]) if (F_[fi].solid == si && !has[si] && !farFace(fi)) { const int loc = coverPlanar(F_[fi], p); if (loc == 0) throw Degenerate{}; if (loc > 0) { has[si] = true; pos[si] = F_[fi].sigma > 0; } } }
        else {
          const int q = pt.surf - CURVED; const AlgReal t0(Q(0)); const V3 d = pt.kind == 2 ? V3(Q(1), Q(2), Q(3)) : frame_[q].a;
          for (int fi : sig_[si][q]) {
            if (farFace(fi)) continue;  // (a face that is passed through is not this chart's business)
            bool c;
            if (pt.kind == 1) { ConicKey rk = refKeyOf(q, p, d, t0); c = coverSigma(F_[fi], p, d, t0, rk); }
            else if (pt.kind == 3) { ConicKey rk = coneKey(q, p, d, t0); c = coverCone(F_[fi], p, d, t0, rk); }
            else c = coverSphere(F_[fi], p, d, t0);
            if (c) { has[si] = true; pos[si] = F_[fi].outward; break; }
          }
        }
      }
      if (!has[0] && !has[1]) return 0;
      for (int si = 0; si < 2; ++si) {
        if (has[si]) { bl[si] = pos[si]; ab[si] = !bl[si]; }
        else bl[si] = ab[si] = toricOp_[si] ? insideGen(si, p, pt.surf) : insideRat(si, p, pt.kind == 4 ? TORUS_SKIP + (pt.surf - TORUS) : (pt.kind == 0 || pt.kind == 5) ? -1 : pt.surf - CURVED);
      }
      return decide(bl, ab);
    }
    int cov[2] = {-1, -1}; const int q = pt.surf - CURVED;
    if (pt.kind == 4) {  // on a torus: its faces are whole tori so far
      bool has[2] = {false, false}, out[2] = {true, true}, bl[2], ab[2];
      for (const TorFace& tf : torFaces_) if (TORUS + tf.tor == pt.surf) { has[tf.solid] = true; out[tf.solid] = tf.outward; }
      if (!has[0] && !has[1]) return 0;
      for (int si = 0; si < 2; ++si) { if (has[si]) { bl[si] = out[si]; ab[si] = !bl[si]; } else bl[si] = ab[si] = insideRat(si, p, TORUS_SKIP + (pt.surf - TORUS)); }
      return decide(bl, ab);
    }
    if (pt.kind == 0) {
      for (int fi : onPlane_[pt.surf]) {
        const InFace& f = F_[fi];
        if (cov[f.solid] >= 0 || farFace(fi)) continue;  // (a face that is passed through is not this chart's business)
        const int loc = coverPlanar(f, p, true);         // (holes that are set aside count as filled)
        if (loc == 0) throw Degenerate{};
        if (loc > 0) cov[f.solid] = fi;
      }
    } else {
      const AlgReal t0(Q(0)); const V3 d = pt.kind == 2 ? V3(Q(1), Q(2), Q(3)) : frame_[q].a;
      for (int si = 0; si < 2; ++si)
        for (int fi : sig_[si][q]) {
          if (farFace(fi)) continue;
          bool c;
          if (pt.kind == 1) { ConicKey rk = refKeyOf(q, p, d, t0); c = coverSigma(F_[fi], p, d, t0, rk); }
          else if (pt.kind == 3) { ConicKey rk = coneKey(q, p, d, t0); c = coverCone(F_[fi], p, d, t0, rk); }
          else c = coverSphere(F_[fi], p, d, t0);
          if (c) { cov[si] = fi; break; }
        }
    }
    if (cov[0] < 0 && cov[1] < 0) return 0;
    if (sheet_) {  // a face of A stays as it is; a part of the sheet counts twice (2) when it lies inside A
      if (both_) {  // (first round: the faces of B, to learn their edges; second round: those of A)
        if (cov[0] >= 0) return (pt.kind == 0 ? F_[cov[0]].sigma > 0 : F_[cov[0]].outward) ? 1 : -1;
        return round2_ ? 0 : 2;
      }
      if (trim_ != 0) {  // (a part of the sheet in a face of A lies on the boundary: it counts as neither inside nor outside)
        if (cov[1] < 0 || cov[0] >= 0) return 0;
        if (insideRat(0, p, pt.kind == 0 ? -1 : q) != (trim_ > 0)) return 0;
        return (pt.kind == 0 ? F_[cov[1]].sigma > 0 : F_[cov[1]].outward) ? 1 : -1;
      }
      if (cov[0] >= 0) return (pt.kind == 0 ? F_[cov[0]].sigma > 0 : F_[cov[0]].outward) ? 1 : -1;
      return insideRat(0, p, pt.kind == 0 ? -1 : q) ? 2 : 0;
    }
    bool bl[2], ab[2];
    for (int si = 0; si < 2; ++si) {
      if (cov[si] >= 0) { bl[si] = pt.kind == 0 ? F_[cov[si]].sigma > 0 : F_[cov[si]].outward; ab[si] = !bl[si]; }
      else bl[si] = ab[si] = insideRat(si, p, pt.kind == 0 ? -1 : q);
    }
    return decide(bl, ab);
  }

  // The self-check of one cell (selfMode). Operand 0 says which face lies here and which way it looks; operand 1 - the
  // same solid - is asked by rays. May throw Degenerate / OnSurface: the caller takes another point of the cell.
  void selfCell(const PD& pd, int pdIndex, int slab, int gap, const Q& x, const Q& y) const {
    const GPatch& pt = pd.geo;
    auto found = [&](int what, const V3& p) {
      if (selfFound_) return;
      selfFound_ = what; char b[160]; std::snprintf(b, sizeof b, "near (%.6g, %.6g, %.6g)", p[0].toDouble(), p[1].toDouble(), p[2].toDouble()); selfWhere_ = b;
    };
    auto inside = [&](const V3& p, int skipGen, int skipRat) { return toricOp_[1] ? insideGen(1, p, skipGen) : insideRat(1, p, skipRat); };
    if (pt.root) {
      V3 pb, pa;
      if (!rootProxies(pd, x, y, pb, pa)) throw Degenerate{};
      for (int c = 0; c < 3; ++c) if (pb[c].hi < glo_[c] || pb[c].lo > ghi_[c]) return;
      int n = 0; bool pos = true;
      if (toricOp_[0]) { const int c = patches_[pdIndex].cover[0][slab][gap]; if (c >= 0) { n = 1; pos = opFaces_[c].positive; } }
      const bool bl = inside(pb, -1, -1), ab = inside(pa, -1, -1);
      if (!toricOp_[0]) {
        // no face is known by its cell here: a face lies in the cell when the two sides answer differently, and it
        // looks the way all the faces of this surface look - if they agree
        if (bl == ab) return;
        int looks = 0; const int q = pt.surf - CURVED;
        if (pt.kind == 0) { for (int fi : onPlane_[pt.surf]) if (F_[fi].solid == 0) looks |= F_[fi].sigma > 0 ? 1 : 2; }
        else if (pt.kind == 4) { for (const TorFace& tf : torFaces_) if (tf.solid == 0 && TORUS + tf.tor == pt.surf) looks |= tf.outward ? 1 : 2; }
        else for (int fi : sig_[0][q]) looks |= F_[fi].outward ? 1 : 2;
        if (looks != 1 && looks != 2) { ++selfBlind_; return; }
        n = 1; pos = looks == 1;
      }
      if (n == 0) return;
      ++selfCells_;
      if (bl != pos || ab == pos) found(1, pb);
      return;
    }
    const V3 p = pointAt(pt, x, y);
    for (int c = 0; c < 3; ++c) if (p[c].hi < glo_[c] || p[c].lo > ghi_[c]) return;
    int n = 0; bool pos = true; const int q = pt.surf - CURVED;
    if (toricOp_[0]) { const int c = patches_[pdIndex].cover[0][slab][gap]; if (c >= 0) { n = 1; pos = opFaces_[c].positive; } }
    else if (pt.kind == 4) { for (const TorFace& tf : torFaces_) if (tf.solid == 0 && TORUS + tf.tor == pt.surf) { ++n; pos = tf.outward; } }
    else if (pt.kind == 0) { for (int fi : onPlane_[pt.surf]) if (F_[fi].solid == 0) { const int loc = coverPlanar(F_[fi], p); if (loc == 0) throw Degenerate{}; if (loc > 0) { ++n; pos = F_[fi].sigma > 0; } } }
    else if (pt.kind >= 1 && pt.kind <= 3) {
      const AlgReal t0(Q(0)); const V3 d = pt.kind == 2 ? V3(Q(1), Q(2), Q(3)) : frame_[q].a;
      for (int fi : sig_[0][q]) {
        bool c;
        if (pt.kind == 1) { ConicKey rk = refKeyOf(q, p, d, t0); c = coverSigma(F_[fi], p, d, t0, rk); }
        else if (pt.kind == 3) { ConicKey rk = coneKey(q, p, d, t0); c = coverCone(F_[fi], p, d, t0, rk); }
        else c = coverSphere(F_[fi], p, d, t0);
        if (c) { ++n; pos = F_[fi].outward; }
      }
    } else internal("the self-check in a chart of a kind it does not know");
    if (n == 0) return;
    ++selfCells_;
    if (n > 1) { found(2, p); return; }
    const bool in = inside(p, pt.surf, pt.kind == 4 ? TORUS_SKIP + (pt.surf - TORUS) : pt.kind == 0 ? -1 : q);
    const int sd = dot(normalAt(pt.surf, p), lastRay_).sign();  // the ray set out on the side of the reference normal (+) or against it
    if (sd == 0) throw Degenerate{};
    if (in != (sd > 0 ? !pos : pos)) found(1, p);
  }

  // The same for a cell of a root chart: its sample point is not rational, so each operand is asked at two rational points
  // next to it, just below and just above the surface (rootProxies). An operand that answers differently has a face here.
  int classifyRoot(const PD& pd, const Q& x, const Q& y) const {
    V3 pb, pa;
    if (!rootProxies(pd, x, y, pb, pa)) throw Degenerate{};
    for (int c = 0; c < 3; ++c) if (pb[c].hi < glo_[c] || pb[c].lo > ghi_[c]) return 0;
    bool bl[2], ab[2];
    for (int si = 0; si < 2; ++si) {
      bl[si] = toricOp_[si] ? insideGen(si, pb, -1) : insideRat(si, pb, -1);
      ab[si] = toricOp_[si] ? insideGen(si, pa, -1) : insideRat(si, pa, -1);
    }
    if (bl[0] == ab[0] && bl[1] == ab[1]) return 0;
    return decide(bl, ab);
  }

  // ------------------------------------------------------------ operands with faces on tori (results of earlier Booleans)
  // Their faces cannot be tested point by point (no exact crossing test with a curve on a torus), so they are located
  // in the arrangements instead: every edge of the operand is a chain of pieces, and a face is the set of cells on its
  // side of those pieces. Point-in-solid follows a ray through the arrangements of the surfaces it meets.
  struct OpFace { int solid, surf; bool positive; const MFace* f; int in; };  // surf: surface number; positive: the normal is the reference normal; in: index into F_ (-1 for faces on tori)
  std::vector<OpFace> opFaces_; std::vector<int> opV_[2]; std::set<int> opGids_[2];
  using EKey = std::tuple<int, int, int, int>;
  std::map<EKey, std::vector<int>> twin_[2];  // per operand: edge -> the faces along it
  static EKey ekey(const HalfEdge& e) {
    if (e.kind == EKind::Line) return EKey{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)};
    if (e.kind == EKind::Arc) return EKey{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to};
    if (e.kind == EKind::Quartic) return EKey{3, e.mid, std::min(e.from, e.to), std::max(e.from, e.to)};
    if (e.kind == EKind::Toric) return EKey{4, e.conic, std::min(e.from, e.to), std::max(e.from, e.to)};
    return EKey{2, e.conic, -1, -1};
  }
  void prepareOperands() {
    int inBase = 0;
    for (int si = 0; si < 2; ++si) {
      const MixedSolid& S = *S_[si]; int in = inBase;
      for (const MFace& f : S.faces) if (f.tor < 0 && f.patch < 0) ++inBase;
      if (!toricOp_[si]) continue;
      opV_[si].assign(S.verts.size(), -1);
      auto gv = [&](int vi, int surf) { if (opV_[si][vi] < 0) opV_[si][vi] = addVertexC(S.verts[vi].c); gsurfs_[opV_[si][vi]].insert(surf); opGids_[si].insert(opV_[si][vi]); return opV_[si][vi]; };
      const int nc = (int)S.cyls.size(), ns = (int)S.sphs.size();
      for (const MFace& f : S.faces) {
        OpFace of; of.solid = si; of.f = &f; of.in = -1;
        if (f.patch >= 0) { of.surf = NPATCH + patMap_[si][f.patch]; of.positive = f.outward; }
        else if (f.tor >= 0) {
          const Torus& t = S.tori[f.tor]; int id = -1;
          for (size_t j = 0; j < tori_.size() && id < 0; ++j) if (isZero(tori_[j].c - t.c) && isZero(cross(tori_[j].a, t.a)) && tori_[j].R == t.R && tori_[j].r == t.r) id = (int)j;
          of.surf = TORUS + id; of.positive = f.outward;
        } else if (f.planar) { of.surf = planeId_.at(canonPlane(f.pl)); of.positive = dot(planes_[of.surf].n, f.pl.n).sign() > 0; of.in = in++; }
        else { of.surf = CURVED + surfMap_[si][f.cone >= 0 ? nc + ns + f.cone : f.sph >= 0 ? nc + f.sph : f.cyl]; of.positive = f.outward; of.in = in++; }
        for (const auto& l : f.loops) for (const HalfEdge& e : l) {
          twin_[si][ekey(e)].push_back((int)opFaces_.size());
          if (e.kind == EKind::Closed) continue;
          gv(e.from, of.surf); gv(e.to, of.surf);
          if (e.kind == EKind::Quartic) gv(e.mid, of.surf);
          if (e.kind == EKind::Toric && S.torics[e.conic].mid >= 0) gv(S.torics[e.conic].mid, of.surf);
        }
        opFaces_.push_back(of);
      }
    }
  }
  // A vertex of an operand may lie on a surface that none of its own faces is on (the inner vertex of a seam, when a
  // face of the other operand runs along that seam). Every chart must then know it as a vertex: the surfaces whose
  // curves pass through the vertex in the charts it is in are added to its surfaces, until nothing changes.
  void linkGiven() {
    std::set<int> given; for (int si = 0; si < 2; ++si) given.insert(opGids_[si].begin(), opGids_[si].end());
    if (given.empty()) return;
    std::set<std::pair<int, int>> done;
    for (bool changed = true; changed;) {
      changed = false;
      for (size_t pi = 0; pi < patches_.size(); ++pi) {
        PD& pd = patches_[pi]; const GPatch& pt = pd.geo;
        for (int gid : given) {
          if (pt.kind == 5) {
            // (M5) a vertex of an operand that lies on a NURBS patch none of its faces is on (a corner of a box on a ruling
            // that the patch shares with two planes): found by the patch's formulas, checked exactly, and made a vertex
            // of the patch's chart - with every surface whose curve passes there, as below
            if (gsurfs_[gid].count(pt.surf) || pd.gids.count(gid) || !done.insert({(int)pi, gid}).second) continue;
            Pt2 q;
            if (!patchToChart(pd, M_.verts[gid].c, q.x, q.y, nullptr, false)) continue;
            q.xw = q.x; gsurfs_[gid].insert(pt.surf); addV(pd, q, nullptr, gid); changed = true;
            std::vector<int> labels;
            for (const GVLine& v : pd.vlines) if (!v.labels.empty() && AlgReal::cmp(v.x, q.x) == 0) labels = merged(labels, v.labels);
            for (const GComp& c : pd.comps) if (signAt(c.F, q.x, q.y) == 0) labels = merged(labels, c.labels);
            for (int sd = 0; sd < 2; ++sd) if (!pd.edgeLine[sd].labels.empty() && q.y.cmp(sd ? pt.Y1 : pt.Y0) == 0) labels = merged(labels, pd.edgeLine[sd].labels);
            for (int g : labels) if (g < P_ || (g >= CURVED && g < SEAM) || g >= NPATCH) gsurfs_[gid].insert(g);
            continue;
          }
          if (!gsurfs_[gid].count(pt.surf) || !done.insert({(int)pi, gid}).second) continue;
          AlgReal x, y;
          if (!toChart(pt, M_.verts[gid].c, x, y)) continue;
          std::vector<int> labels;
          for (const GVLine& v : pd.vlines) if (!v.labels.empty() && AlgReal::cmp(v.x, x) == 0) labels = merged(labels, v.labels);
          for (const GComp& c : pd.comps) if (signAt(c.F, x, y) == 0) labels = merged(labels, c.labels);
          for (int sd = 0; sd < 2; ++sd) if (!pd.edgeLine[sd].labels.empty() && y.cmp(sd ? pt.Y1 : pt.Y0) == 0) labels = merged(labels, pd.edgeLine[sd].labels);
          if (pt.root) { std::vector<int> real; if (!rootVertex(pd, x, y, labels, real, nullptr)) real.clear(); labels = real; }
          for (int g : labels) if ((g < P_ || (g >= CURVED && g < SEAM)) && gsurfs_[gid].insert(g).second) changed = true;
        }
      }
    }
  }
  // the seam of a torus that a piece lies on (as a pseudo surface number), or -1
  int seamOf(const PD& pd, int piece) const {
    const GPatch& pt = pd.geo; const CadPiece& pc = pd.cad.pieces[piece];
    if (pt.kind != 4) return -1;
    if (pc.curve >= (int)pd.comps.size()) return SEAM + ((pt.second2 ? pc.curve == pd.cad.bottom : pc.curve == pd.cad.top) ? 2 : 3) + (pt.second ? 8 : 0);
    if (pc.curve < 0 && pt.seamSides && (pc.wall == 0 || pc.wall + 1 == (int)pd.cad.walls.size())) { const bool right = pc.wall != 0, plus = right != pt.flip; return SEAM + ((pt.second ? !plus : plus) ? 0 : 1) + (pt.second2 ? 8 : 0); }
    return -1;
  }
  const std::vector<int>& labelsOf(const PD& pd, int piece) const {
    static const std::vector<int> none; const CadPiece& pc = pd.cad.pieces[piece];
    { const int k = foreignOf(pd, piece); if (k >= 0) return pd.farcs[k].labels; }
    if (pc.curve >= (int)pd.comps.size()) return pd.edgeLine[pc.curve == pd.cad.top].labels;
    if (pc.curve >= 0) return pd.comps[pc.curve].labels;
    for (const GVLine& v : pd.vlines) if (AlgReal::cmp(v.x, pd.cad.walls[pc.wall]) == 0) return v.labels;
    return none;
  }
  void coverFlags(int si) {
    const MixedSolid& S = *S_[si];
    for (PD& pd : patches_) { pd.cover[si].clear(); for (const CadSlab& sl : pd.cad.slabs) pd.cover[si].push_back(std::vector<int>(sl.order.size() - 1, -1)); }
    // Tables over an arrangement, made once per patch when a face first asks. Nothing is decided by them: they list, in
    // the same order, what a loop over all the pieces, slabs and links of the patch finds (GEONEL_SLOWCOVER=1: by the loops).
    // (2026-12-05, a part with 160 faces on a torus: the loops, once per edge and per cell of every face, were 150 s.)
    struct CoverIdx {
      bool made = false, flood = false;
      std::vector<std::array<int, 3>> at;                     // (piece, slab, place in the slab's order), sorted
      std::map<int, std::vector<int>> byLabel, bySeam;        // a surface / a seam: the pieces that carry it, ascending
      std::vector<std::vector<std::array<int, 3>>> toR, toL;  // per wall, sorted: (gap on the left, gap on the right, the vertical piece between them or -1: no piece there); (right, left, piece)
    };
    std::vector<CoverIdx> cidx(patches_.size());
    const bool slowCover = std::getenv("GEONEL_SLOWCOVER") != nullptr;
    auto indexOf = [&](int pi) -> CoverIdx& {
      CoverIdx& ix = cidx[pi]; if (ix.made) return ix;
      ix.made = true; const PD& pd = patches_[pi];
      for (size_t s = 0; s < pd.cad.slabs.size(); ++s) for (size_t k = 0; k < pd.cad.slabs[s].order.size(); ++k) ix.at.push_back({pd.cad.slabs[s].order[k], (int)s, (int)k});
      std::sort(ix.at.begin(), ix.at.end());
      for (int p = 0; p < (int)pd.cad.pieces.size(); ++p) {
        const int sm = seamOf(pd, p); if (sm >= 0) ix.bySeam[sm].push_back(p);
        for (int l : pd.plabels[p]) { auto& v = ix.byLabel[l]; if (v.empty() || v.back() != p) v.push_back(p); }
      }
      return ix;
    };
    for (size_t fi = 0; fi < opFaces_.size(); ++fi) {
      const OpFace& F = opFaces_[fi];
      if (F.solid != si) continue;
      std::vector<int> pidx; for (size_t i = 0; i < patches_.size(); ++i) if (patches_[i].geo.surf == F.surf) pidx.push_back((int)i);
      if (F.f->loops.empty()) { for (int pi : pidx) for (auto& row : patches_[pi].cover[si]) for (int& c : row) c = (int)fi; continue; }
      // boundary pieces and the cells on the face's side of them
      std::map<int, std::vector<char>> bnd; std::map<int, std::vector<std::pair<int, int>>> seeds;
      for (int pi : pidx) bnd[pi].assign(patches_[pi].cad.pieces.size(), 0);
      auto mark = [&](int pi, int piece, bool forward) {  // the piece is run through from vS to vE (forward) or back; the face lies on the left seen along its own normal
        PD& pd = patches_[pi]; const CadPiece& pc = pd.cad.pieces[piece]; const int par = pc.curve >= 0 ? pd.parent[piece] : piece;
        bnd[pi][par] = 1; bnd[pi][piece] = 1;
        const bool leftInChart = forward == F.positive;
#ifdef GEN_DEBUG
        if (getenv("DBGM")) std::fprintf(stderr, "  mark face %zu patch %d piece %d (par %d) curve %d wall %d  %d>%d forward %d left %d\n", fi, pi, piece, par, pc.curve, pc.wall, pd.cad.verts[pc.vS].id, pd.cad.verts[pc.vE].id, (int)forward, (int)leftInChart);
#endif
        if (pc.curve < 0) { if (leftInChart ? pc.gapL >= 0 : pc.gapR >= 0) seeds[pi].push_back(leftInChart ? std::make_pair(pc.wall - 1, pc.gapL) : std::make_pair(pc.wall, pc.gapR)); return; }
        if (slowCover) { for (size_t s = 0; s < pd.cad.slabs.size(); ++s) for (size_t k = 0; k < pd.cad.slabs[s].order.size(); ++k) if (pd.cad.slabs[s].order[k] == par) {
          const int gap = leftInChart ? (int)k : (int)k - 1;
          if (gap >= 0 && gap + 1 < (int)pd.cad.slabs[s].order.size()) seeds[pi].push_back({(int)s, gap});
        } return; }
        const auto& at = indexOf(pi).at;
        for (auto it = std::lower_bound(at.begin(), at.end(), std::array<int, 3>{par, -1, -1}); it != at.end() && (*it)[0] == par; ++it) {
          const int s = (*it)[1], gap = leftInChart ? (*it)[2] : (*it)[2] - 1;
          if (gap >= 0 && gap + 1 < (int)pd.cad.slabs[s].order.size()) seeds[pi].push_back({s, gap});
        }
      };
      const std::vector<std::vector<HalfEdge>>* inLoops = F.in >= 0 ? &F_[F.in].loops : nullptr;
      for (size_t li = 0; li < F.f->loops.size(); ++li) for (size_t ei = 0; ei < F.f->loops[li].size(); ++ei) {
        const HalfEdge& e = F.f->loops[li][ei];
        // the other surface through the edge: the surface of the face on its other side; for a seam of a torus, the seam
        int other = -1;
        { const auto& tw = twin_[si].at(ekey(e)); for (int o : tw) if (o != (int)fi) other = opFaces_[o].surf; if (other < 0 && tw.size() == 2) other = F.surf; }
        if (other == F.surf) {
          other = -1;
          if (e.kind == EKind::Toric) for (const auto& r : S.torics[e.conic].through) {
            if (r.kind == 5 && r.idx < 16) other = SEAM + r.idx;
            if (r.kind == 0 && other < 0) { auto it = planeId_.find(canonPlane(r.pl)); if (it != planeId_.end()) other = it->second; }  // (the fold of a root chart: a plane)
          }
        }
        if (other < 0) throw BoolError("unsupported", "an edge of an operand whose curve is not known (generic engine)");
        struct Cand { int pi, piece; };
        std::vector<Cand> cand;
        if (slowCover) for (int pi : pidx) { const PD& pd = patches_[pi]; for (int p = 0; p < (int)pd.cad.pieces.size(); ++p) {
          if (other >= SEAM && other < GHOST) { if (seamOf(pd, p) == other) cand.push_back({pi, p}); continue; }  // (another surface may pass along the seam as well)
          const auto& L = pd.plabels[p]; if (std::find(L.begin(), L.end(), other) != L.end()) cand.push_back({pi, p});
        } }
        else for (int pi : pidx) {
          const CoverIdx& ix = indexOf(pi); const auto& tab = other >= SEAM && other < GHOST ? ix.bySeam : ix.byLabel;  // (another surface may pass along the seam as well)
          const auto it = tab.find(other); if (it != tab.end()) for (int p : it->second) cand.push_back({pi, p});
        }
        auto gid = [&](const Cand& c, bool end) { const CadPiece& pc = patches_[c.pi].cad.pieces[c.piece]; return patches_[c.pi].cad.verts[end ? pc.vE : pc.vS].id; };
        if (e.kind == EKind::Arc || e.kind == EKind::Closed) {
          // (a face on a torus has no entry in the special-purpose tables: its circle is taken as the operand has it -
          // the keys of an arc are positions in the frame of that conic, whichever table it stands in)
          const HalfEdge& ce = inLoops ? (*inLoops)[li][ei] : e; const Conic k = inLoops ? conicAt(ce.conic) : S.conics.at((size_t)e.conic);
          for (const Cand& c : cand) {
            const PD& pd = patches_[c.pi]; const CadPiece& pc = pd.cad.pieces[c.piece];
            if (gid(c, false) < 0 || gid(c, true) < 0) continue;
            Pt2 m;
            m = sampleOn(pd, c.piece); (void)pc;
            MVertex mv; mv.c = pointOnPiece(pd, c.piece, m); ConicKey km = makeKey(k, mv), ka = ce.ka, kb = ce.kb;
            // The two surfaces may meet in more than this conic (a cylinder and a coaxial cone: one circle on each nappe; a
            // plane and a torus: two circles in one plane), and all those pieces carry the other surface's name: only the
            // pieces that lie on the edge's own conic bound the face.
            if (closedConic(k.type) || openConic(k.type)) {
              const V3 kn = cross(k.u, k.w);
              if (!isZero(kn) && mv.lin(Q(0) - dot(k.center, kn), kn).sign() != 0) continue;  // (not in the conic's plane)
              const AlgReal kx = mv.lin(Q(0) - dot(k.center, k.u), k.u), ky = mv.lin(Q(0) - dot(k.center, k.w), k.w);
              if (closedConic(k.type) && AlgReal::combine(Q(-1), Q(1) / k.alpha, AlgReal::times(kx, kx), Q(1) / k.beta, AlgReal::times(ky, ky), Q(0), AlgReal(Q(0))).sign() != 0) continue;  // (another circle in the same plane)
              if (k.type == ConicType::Hyperbola && ky.sign() <= 0) continue;  // (the branch on the other nappe)
            }
            if (e.kind == EKind::Arc && !keyBetween(ka, km, kb)) continue;
            ConicKey kS = makeKey(k, M_.verts[gid(c, false)]), kE = makeKey(k, M_.verts[gid(c, true)]);
            const bool ccwForward = openConic(k.type) ? keyLess(kS, kE) : keyBetween(kS, km, kE);
            mark(c.pi, c.piece, ccwForward == !e.rev);
          }
          continue;
        }
        // a path of pieces from one end to the other (through the inner vertex, where the edge has one), not through other vertices of the operand
        const int a = opV_[si][e.from], b = opV_[si][e.to];
#ifdef GEN_DEBUG
        if (getenv("DBGM")) std::fprintf(stderr, " edge of face %zu kind %d: %d>%d other %d cands %zu\n", fi, (int)e.kind, a, b, other, cand.size());
#endif
        int mid = -1;
        if (e.kind == EKind::Quartic) mid = opV_[si][e.mid];
        if (e.kind == EKind::Toric && S.torics[e.conic].mid >= 0) mid = opV_[si][S.torics[e.conic].mid];
        std::map<int, std::vector<std::pair<int, int>>> endsAt;  // a vertex: the candidates that end there (candidate, which end), in the order of the loop over all
        if (!slowCover) for (size_t ci = 0; ci < cand.size(); ++ci) for (int dir = 0; dir < 2; ++dir) endsAt[gid(cand[ci], dir == 1)].push_back({(int)ci, dir});
        auto path = [&](int from, int to, const std::set<int>& avoid, std::vector<std::pair<int, bool>>& out, int only) {  // (candidate, forward); only: pieces of this patch (-1: of any)
          std::map<int, std::pair<int, std::pair<int, bool>>> prev; std::vector<int> queue{from}; prev[from] = {-1, {-1, false}};
          for (size_t h = 0; h < queue.size(); ++h) {
            const int u = queue[h];
            if (u == to) break;
            if (u != from && (avoid.count(u) || (opGids_[si].count(u) && u != mid))) continue;
            if (!slowCover) {
              const auto eu = endsAt.find(u); if (eu == endsAt.end()) continue;
              for (const auto& [ci, dir] : eu->second) {
                if (only >= 0 && cand[ci].pi != only) continue;
                const int v = gid(cand[ci], dir == 0);
                if (v < 0 || prev.count(v)) continue;
                prev[v] = {u, {ci, dir == 0}}; queue.push_back(v);
              }
              continue;
            }
            for (size_t ci = 0; ci < cand.size(); ++ci) for (int dir = 0; dir < 2; ++dir) {
              if ((only >= 0 && cand[ci].pi != only) || gid(cand[ci], dir == 1) != u) continue;
              const int v = gid(cand[ci], dir == 0);
              if (v < 0 || prev.count(v)) continue;
              prev[v] = {u, {(int)ci, dir == 0}}; queue.push_back(v);
            }
          }
          if (!prev.count(to)) return false;
          for (int v = to; v != from; v = prev[v].first) out.push_back(prev[v].second);
          return true;
        };
        auto whole = [&](int only, std::vector<std::pair<int, bool>>& chain) {
          chain.clear();
          if (mid < 0) return path(a, b, {}, chain, only);
          std::vector<std::pair<int, bool>> c1, c2;
          if (!path(a, mid, {}, c1, only)) return false;
          std::set<int> used; for (auto& st : c1) { used.insert(gid(cand[st.first], false)); used.insert(gid(cand[st.first], true)); } used.erase(mid); used.erase(b);
          if (a == b) used.erase(a);
          if (!path(mid, b, used, c2, only)) return false;
          chain = c1; chain.insert(chain.end(), c2.begin(), c2.end());
          return true;
        };
        // An edge along a seam lies in two patches (as a side of each): it is marked in both - the face is on the inner
        // side in one of them only. Otherwise the edge may run through several patches, from seam to seam.
        std::vector<std::pair<int, bool>> chain; bool any = false;
        for (int pi : pidx) if (whole(pi, chain)) { any = true; for (auto& st : chain) mark(cand[st.first].pi, cand[st.first].piece, st.second); }
        if (!any) {
          if (!whole(-1, chain)) throw BoolError("internal", "an edge of an operand was not found in the arrangement (generic engine)");
          for (auto& st : chain) mark(cand[st.first].pi, cand[st.first].piece, st.second);
        }
      }
      // spread from the seeds over the cells, stopping at the boundary pieces
      for (int pi : pidx) {
        PD& pd = patches_[pi]; const Cad& cad = pd.cad; const int W = (int)cad.walls.size();
        if (pd.geo.hasMask && pd.outside.empty()) {  // the cells of the window that lie outside the patch: nothing spreads through them
          for (size_t s = 0; s < cad.slabs.size(); ++s) {
            pd.outside.push_back(std::vector<char>(cad.slabs[s].order.size() - 1, 0));
            for (size_t j = 0; j + 1 < cad.slabs[s].order.size(); ++j)
              for (int att = 0;; ++att) { if (att > 40) internal("no sample point in a cell of a chart"); Q x, y; cad.gapPoint((int)s, (int)j, att, x, y); const int m = pd.geo.mask.at(x, y).sign(); if (m == 0) continue; pd.outside[s][j] = m > 0; break; }
          }
        }
        std::vector<std::pair<int, int>> stack = seeds[pi];
        std::vector<std::vector<std::pair<int, int>>> links(slowCover ? W : 0);
        if (slowCover) for (int w = 1; w + 1 < W; ++w) links[w] = cad.wallIsCurve[w] ? cad.wallOpen[w] : cad.wallLinks(w);  // (a vertical line that is cut: the gaps touch where it is not there)
        CoverIdx& ix = indexOf(pi);
        if (!slowCover && !ix.flood) {  // across a wall: where the gaps touch, and through a vertical piece (which stops a face it bounds)
          ix.flood = true; ix.toR.assign(W, {}); ix.toL.assign(W, {});
          for (int w = 1; w + 1 < W; ++w) for (auto& [gl, gr] : cad.wallIsCurve[w] ? cad.wallOpen[w] : cad.wallLinks(w)) { ix.toR[w].push_back({gl, gr, -1}); ix.toL[w].push_back({gr, gl, -1}); }
          for (int p = 0; p < (int)cad.pieces.size(); ++p) {
            const CadPiece& pc = cad.pieces[p];
            if (pc.curve >= 0 || pc.gapL < 0 || pc.gapR < 0 || pc.wall <= 0 || pc.wall + 1 >= W || !cad.wallIsCurve[pc.wall]) continue;
            ix.toR[pc.wall].push_back({pc.gapL, pc.gapR, p}); ix.toL[pc.wall].push_back({pc.gapR, pc.gapL, p});
          }
          for (auto* t : {&ix.toR, &ix.toL}) for (auto& v : *t) std::sort(v.begin(), v.end());
        }
        while (!stack.empty()) {
          const auto [s, j] = stack.back(); stack.pop_back();
          int& c = pd.cover[si][s][j];
          if (c == (int)fi || (!pd.outside.empty() && pd.outside[s][j])) continue;
          if (c >= 0) internal("two faces of an operand over one cell");
          c = (int)fi;
          const auto& ord = cad.slabs[s].order;
          if (j + 2 < (int)ord.size() && !bnd[pi][ord[j + 1]]) stack.push_back({s, j + 1});
          if (j >= 1 && !bnd[pi][ord[j]]) stack.push_back({s, j - 1});
          for (int w : {s, s + 1}) {
            if (w <= 0 || w + 1 >= W) continue;
            if (!slowCover) {
              const auto& t = w == s + 1 ? ix.toR[w] : ix.toL[w];
              for (auto it = std::lower_bound(t.begin(), t.end(), std::array<int, 3>{j, -1, -1}); it != t.end() && (*it)[0] == j; ++it)
                if ((*it)[2] < 0 || !bnd[pi][(*it)[2]]) stack.push_back({w == s + 1 ? s + 1 : s - 1, (*it)[1]});
              continue;
            }
            for (auto& [gl, gr] : links[w]) { if (w == s + 1 && gl == j) stack.push_back({s + 1, gr}); if (w == s && gr == j) stack.push_back({s - 1, gl}); }
            if (!cad.wallIsCurve[w]) continue;
            for (int p = 0; p < (int)cad.pieces.size(); ++p) {
              const CadPiece& pc = cad.pieces[p];
              if (pc.curve >= 0 || pc.wall != w || bnd[pi][p] || pc.gapL < 0 || pc.gapR < 0) continue;
              if (w == s + 1 && pc.gapL == j) stack.push_back({s + 1, pc.gapR});
              if (w == s && pc.gapR == j) stack.push_back({s - 1, pc.gapL});
            }
          }
        }
      }
#ifdef GEN_DEBUG
      if (getenv("DBGM")) for (int pi : pidx) { const Cad& cad = patches_[pi].cad; std::fprintf(stderr, " patch %d walls %zu\n", pi, cad.walls.size());
        for (size_t sI = 0; sI < cad.slabs.size(); ++sI) { std::fprintf(stderr, "   slab %zu [%.4f..%.4f]:", sI, cad.walls[sI].toDouble(), cad.walls[sI + 1].toDouble()); const auto& ord = cad.slabs[sI].order; for (size_t k = 0; k < ord.size(); ++k) { std::fprintf(stderr, " %d%s", ord[k], bnd[pi][ord[k]] ? "*" : ""); if (k + 1 < ord.size()) std::fprintf(stderr, " (%d)", patches_[pi].cover[si][sI][k] == (int)fi); } std::fprintf(stderr, "\n"); }
        for (auto& sd : seeds[pi]) std::fprintf(stderr, "   seed slab %d gap %d\n", sd.first, sd.second); }
      { std::fprintf(stderr, "cover face %zu surf=%d loops=%zu:", fi, F.surf, F.f->loops.size()); for (int pi : pidx) { int n = 0, tot = 0; for (auto& row : patches_[pi].cover[si]) for (int c : row) { ++tot; n += c == (int)fi; } int nb = 0; for (char x : bnd[pi]) nb += x; std::fprintf(stderr, " [patch %d(second=%d,second2=%d): seeds %zu bnd %d cells %d/%d]", pi, patches_[pi].geo.second, patches_[pi].geo.second2, seeds[pi].size(), nb, n, tot); } std::fprintf(stderr, "\n"); }
#endif
      // a hemisphere that the boundary of the face does not reach lies in the face or outside as the cells along the seam on the other hemisphere do
      if (F.surf >= CURVED && F.surf < TORUS && pidx.size() == 2 && patches_[pidx[0]].geo.kind == 2)
        for (int h = 0; h < 2; ++h) {
          PD& none = patches_[pidx[h]]; const PD& oth = patches_[pidx[1 - h]];
          bool any = false; for (char x : bnd[pidx[h]]) any = any || x;
          if (any) continue;
          bool inside = false, found = false;
          for (size_t s = 0; s < oth.cad.slabs.size() && !found; ++s) for (size_t k = 0; k + 1 < oth.cad.slabs[s].order.size() && !found; ++k) {
            const int p = oth.cad.slabs[s].order[k]; if (oth.cad.pieces[p].curve < 0 || oth.cad.pieces[p].curve >= (int)oth.comps.size()) continue;
            const auto& L = oth.comps[oth.cad.pieces[p].curve].labels; if (std::find(L.begin(), L.end(), oth.geo.seamPlane) == L.end()) continue;
            for (int gap : {(int)k - 1, (int)k}) { if (gap < 0) continue; Q x, y; oth.cad.gapPoint((int)s, gap, 0, x, y); if (oth.geo.mask.at(x, y).sign() < 0) { inside = oth.cover[si][s][gap] == (int)fi; found = true; } }
          }
          if (found && inside) for (size_t s = 0; s < none.cad.slabs.size(); ++s) for (size_t j = 0; j < none.cover[si][s].size(); ++j) { Q x, y; none.cad.gapPoint((int)s, (int)j, 0, x, y); if (none.geo.mask.at(x, y).sign() < 0) none.cover[si][s][j] = (int)fi; }
        }
    }
  }
  // the number of real roots Y of F(x, Y) with Y0 < Y < y, for x and y that are rational or built on one root: a Sturm
  // sequence over the field of that root. Throws Degenerate when the point lies on the curve or x is special for it.
  static int rootsBelow(const BiPoly& F, const AlgReal& x, const AlgReal& y, const Q& Y0) {
    if (F.c.size() == 2 && x.isRational() && y.isRational()) {  // a line a(x) y + b(x) through rational points: one root, placed by two signs
      const Q xq = x.lo(), yq = y.lo(), a = F.c[1].eval(xq), b = F.c[0].eval(xq);
      if (a.sign() == 0) { if (b.sign() == 0) throw Degenerate{}; return 0; }
      const int sy = (a * yq + b).sign() * a.sign(), s0 = (a * Y0 + b).sign() * a.sign();  // > 0: above the root
      if (sy == 0 || s0 == 0) throw Degenerate{};
      return (sy > 0 && s0 < 0) ? 1 : (sy < 0 && s0 > 0) ? -1 : 0;
    }
    std::vector<AlgReal> g; for (const Poly& c : F.c) g.push_back(valueAt(c, x));
    auto trim = [](std::vector<AlgReal>& p) { while (!p.empty() && p.back().sign() == 0) p.pop_back(); };
    trim(g);
    if (g.empty()) throw Degenerate{};
    if (g.size() == 1) return 0;
    std::vector<std::vector<AlgReal>> chain{g, {}};
    for (size_t i = 1; i < g.size(); ++i) chain[1].push_back(g[i].affine(Q(0), Q((long long)i)));
    while (chain.back().size() > 1) {
      std::vector<AlgReal> r = chain[chain.size() - 2]; const std::vector<AlgReal>& d = chain.back();
      while (r.size() >= d.size()) {
        const AlgReal f = algDivide(r.back(), d.back()); const size_t sh = r.size() - d.size();
        for (size_t i = 0; i < d.size(); ++i) r[i + sh] = AlgReal::sum(r[i + sh], AlgReal::times(f, d[i]).affine(Q(0), Q(-1)));
        r.pop_back(); trim(r);
      }
      if (r.empty()) break;
      for (AlgReal& c : r) c = c.affine(Q(0), Q(-1));
      chain.push_back(std::move(r));
    }
    auto variations = [&](const AlgReal& t) {
      int v = 0, last = 0;
      for (size_t k = 0; k < chain.size(); ++k) {
        AlgReal val(Q(0)); for (size_t i = chain[k].size(); i-- > 0;) val = AlgReal::sum(AlgReal::times(val, t), chain[k][i]);
        const int sg = val.sign();
        if (k == 0 && sg == 0) throw Degenerate{};
        if (sg != 0) { if (last != 0 && sg != last) ++v; last = sg; }
      }
      return v;
    };
    return variations(AlgReal(Y0)) - variations(y);
  }
  // the cell of a patch that contains the point X of its surface. False: X is not in this patch. Throws Degenerate when X lies on a wall, a curve or a seam.
  bool locate(const PD& pd, const std::array<AlgReal, 3>& X, int& slab, int& gap) const {
    AlgReal x, y;
    if (pd.geo.kind == 5) internal("a point of a NURBS patch has no formula for its parameters");
    if (!toChart(pd.geo, X, x, y)) return false;
    return locateAt(pd, x, y, slab, gap);
  }
  // The number of points of the patches' curves on this chart's surface that the chart puts at x, below y (x not
  // rational: a point where a ray met a quadric). On a patch they are the points of the cut F with m(A / B) = 0, m a
  // rational polynomial with the root x and A / B the chart's x there - a system with rational coefficients; of its
  // solutions those count that the chart really puts at x. Throws Degenerate when one of them lies at the height y.
  static unsigned long long& foreignBelowCalls() { static unsigned long long n = 0; return n; }  // (for tests: how often this path was taken)
  int foreignBelow(const PD& pd, const AlgReal& x, const AlgReal& y) const {
    const Poly m = squareFree(resultantY(BiPoly::ofY(x.basePoly()), BiPoly::X() - BiPoly::ofY(x.inBase())));
    int below = 0; ++foreignBelowCalls();
    for (const PD& pp : patches_) {
      if (pp.geo.kind != 5) continue;
      const GPatch& pt = pp.geo; BiPoly A, B; bool have = false; BiPoly M;
      auto system = [&] {  // B^deg m(A / B), by Horner
        if (have) return; have = true;
        if (!chartXOnPatch(pd.geo, pt, A, B)) internal("a chart without a formula for x");
        BiPoly r, bp = BiPoly::constant(Q(1));
        for (int i = m.deg(); i >= 0; --i) { r = r * A + scaled(bp, m.c[i]); bp = bp * B; }
        M = r;
      };
      auto count = [&](const AlgReal& sx, const AlgReal& tx) {
        AlgReal cx, cy;
        if (!toChart(pd.geo, pointAt(pt, sx, tx), cx, cy) || AlgReal::cmp(cx, x) != 0) return;
        if (pd.geo.hasMask && signAt(pd.geo.mask, cx, cy) >= 0) return;
        const int c = AlgReal::cmp(cy, y);
        if (c == 0) throw Degenerate{};
        if (c < 0) ++below;
      };
      auto has = [&](const std::vector<int>& L) { return std::find(L.begin(), L.end(), pd.geo.surf) != L.end(); };
      auto in01 = [](const AlgReal& a) { return a.cmp(Q(0)) >= 0 && a.cmp(Q(1)) <= 0; };
      for (const GComp& c : pp.comps) {
        if (!has(c.labels)) continue;
        system();
        std::vector<Pt2> pts; try { pts = solveSystem(c.F, M); } catch (const NotCoprime&) { throw Degenerate{}; }
        for (const Pt2& q : pts) if (in01(q.xw) && in01(q.y)) count(q.x, q.y);
      }
      for (int sd = 0; sd < 2; ++sd) if (has(pp.edgeLine[sd].labels)) { system(); const Q t0 = sd ? pt.Y1 : pt.Y0; const Poly g = M.atY(t0); if (g.deg() < 0) throw Degenerate{}; if (g.deg() >= 1) for (AlgReal& r : AlgReal::roots(g)) if (in01(r)) count(r, AlgReal(t0)); }
      for (const GVLine& v : pp.vlines) if (has(v.labels)) {
        system();
        if (!v.x.isRational()) throw Degenerate{};
        const Poly g = M.atX(v.x.lo()); if (g.deg() < 0) throw Degenerate{};
        if (g.deg() >= 1) for (AlgReal& r : AlgReal::roots(g)) if (in01(r)) count(AlgReal(v.x.lo()), r);
      }
    }
    return below;
  }
  bool locateAt(const PD& pd, const AlgReal& x, const AlgReal& y, int& slab, int& gap) const {
    const Cad& cad = pd.cad; const GPatch& pt = pd.geo;
    if (x.cmp(pt.X0) == 0 || x.cmp(pt.X1) == 0 || y.cmp(pt.Y0) == 0 || y.cmp(pt.Y1) == 0) throw Degenerate{};
    if (pt.hasMask) { const int m = signAt(pt.mask, x, y); if (m == 0) throw Degenerate{}; if (m > 0) return false; }
    slab = -1;
    for (int w = 0; w + 1 < (int)cad.walls.size() && slab < 0; ++w) {
      const int c0 = AlgReal::cmp(cad.walls[w], x), c1 = AlgReal::cmp(x, cad.walls[w + 1]);
      if (c0 == 0 || c1 == 0) throw Degenerate{};
      if (c0 < 0 && c1 < 0) slab = w;
    }
    if (slab < 0) return false;
    gap = 0;
    for (int i = 0; i < (int)pd.comps.size(); ++i) if (inAct(pd, i, x)) gap += rootsBelow(pd.comps[i].F, x, y, pt.Y0);  // (a curve that is cut away above x has no arc in this slab)
    if (!cad.foreign.empty() && !x.isRational()) gap += foreignBelow(pd, x, y);  // (M5) the arcs from elsewhere below the point, at an x that is not rational
    else
    for (size_t k = 0; k < cad.foreign.size(); ++k) {  // (M5) the arcs from elsewhere that run through this slab
      const CadForeign& f = cad.foreign[k];
      if (!(cad.wallOf[f.vS] <= slab && slab < cad.wallOf[f.vE])) continue;
      const int c = AlgReal::cmp(f.yAt(x.lo()), y);
      if (c == 0) throw Degenerate{};
      if (c < 0) ++gap;
    }
    if (gap + 1 >= (int)cad.slabs[slab].order.size()) internal("a point above the top of a chart");
    return true;
  }
  // Point-in-solid for an operand with faces on tori. skipSurf: the surface on which p lies (its root 0 on the ray does not count), or -1.
  // The boxes of an operand's faces, per surface (faceBoxes: every box holds its face - tests_boxes), for the rays of
  // insideGen: a ray that passes none of the boxes on a surface crosses no face there, and a point of the ray outside
  // all of them lies in no face. Only surfaces whose faces all have a box are listed. Both tests are made in doubles on
  // the safe side (the ray, the point and the boxes widened by far more than the rounding): what they do not drop is
  // decided exactly as before. Measured on a screw cut along its axis (docs/DECISIONS.md, 2026-12-03): 64 surfaces a ray,
  // 29 points located in a chart, of which 0.3 lay in a face. GEONEL_NORAYBOX=1: every point is located.
  mutable std::map<int, std::vector<FBox>> rayBox_[2]; mutable bool rayBoxReady_ = false;
  void rayBoxes() const {
    rayBoxReady_ = true;
    if (!prune_ || fbox_.empty() || std::getenv("GEONEL_NORAYBOX")) return;
    for (int si = 0; si < 2; ++si) {
      std::map<int, int> faces; for (const OpFace& F : opFaces_) if (F.solid == si) ++faces[F.surf];
      for (const auto& [g, n] : faces) {
        const auto it = fbox_.find(g); if (it == fbox_.end()) continue;
        std::vector<FBox> bs; for (size_t i = 0; i < it->second.size(); ++i) if (solidOfBox(g, i) == si) bs.push_back(it->second[i]);
        bool ok = (int)bs.size() == n; for (const FBox& b : bs) if (b.inf) ok = false;
        if (ok) rayBox_[si][g] = std::move(bs);
      }
    }
  }
  // does the ray p + t d, t >= 0, certainly miss the box (widened by eps)?
  static bool rayMissesWide(const double* p, const double* d, const FBox& b, double eps) {
    if (b.empty) return true;
    double t0 = 0, t1 = std::numeric_limits<double>::infinity();
    for (int c = 0; c < 3; ++c) {
      const double lo = b.lo[c] - eps, hi = b.hi[c] + eps;
      if (!(std::isfinite(p[c]) && std::isfinite(lo) && std::isfinite(hi))) return false;
      if (d[c] == 0) { if (p[c] < lo || p[c] > hi) return true; continue; }
      double a = (lo - p[c]) / d[c], e = (hi - p[c]) / d[c]; if (a > e) std::swap(a, e);
      t0 = std::max(t0, a); t1 = std::min(t1, e);
    }
    return t0 > t1 * (1 + 1e-9) + 1e-300;
  }
  bool insideGen(int si, const V3& p, int skipSurf) const {
    std::set<int> surfs; for (const OpFace& F : opFaces_) if (F.solid == si) surfs.insert(F.surf);
    if (!rayBoxReady_) rayBoxes();
    const double pd[3] = {p[0].toDouble(), p[1].toDouble(), p[2].toDouble()};
    double scale = 1; for (int c = 0; c < 3; ++c) scale = std::max({scale, std::fabs(pd[c]), std::fabs(glo_[c]), std::fabs(ghi_[c])});
    const double eps = 1e-9 * scale;  // (the boxes carry a margin of 1e-6 (1 + |lo| + |hi|) themselves: FBox::pad)
    for (int di = 0; di < 64; ++di) {
      auto dI = rayDir(di + 7); const V3 d{Q(dI[0]), Q(dI[1]), Q(dI[2])}; bool in = false;
      const double dd[3] = {(double)dI[0], (double)dI[1], (double)dI[2]};
      try {
        for (int g : surfs) {
          const auto rb = rayBox_[si].find(g); const std::vector<FBox>* boxes = rb == rayBox_[si].end() ? nullptr : &rb->second;
          if (boxes) { bool miss = true; for (const FBox& b : *boxes) if (!rayMissesWide(pd, dd, b, eps)) { miss = false; break; } if (miss) { ++g_engine.raySurfacesSkipped; continue; } }
          std::vector<AlgReal> mus;
          if (isPatchId(g)) {
            // (M5) the points of the patch on the ray: on two planes through it, each a curve in the patch's chart
            const PD* pp = nullptr; for (const PD& pd : patches_) if (pd.geo.surf == g) pp = &pd;
            if (!pp) internal("a NURBS patch without its chart");
            const GPatch& pt = pp->geo; V3 e(Q(1), Q(0), Q(0)); if (isZero(cross(d, e))) e = V3(Q(0), Q(1), Q(0));
            if (pt.collapsedBottom) {  // p is the pole itself (a plane that touches the patch there leaves no curve, and so no vertex, in the pole): a point of the surface
              const std::array<AlgReal, 3> pole = pointAt(pt, AlgReal(Q(1, 2)), AlgReal(pt.Y0));
              if (pole[0].cmp(p[0]) == 0 && pole[1].cmp(p[1]) == 0 && pole[2].cmp(p[2]) == 0) { if (g == skipSurf) continue; throw OnSurface{}; }
            }
            const V3 n1 = cross(d, e), n2 = cross(d, n1);
            auto pull = [&](const V3& n) { return scaled(pt.N[0], n[0]) + scaled(pt.N[1], n[1]) + scaled(pt.N[2], n[2]) - scaled(pt.D, dot(n, p)); };
            const BiPoly H1 = pull(n1), H2 = pull(n2), Jac = H1.dX() * H2.dY() - H1.dY() * H2.dX();
            std::vector<Pt2> hits; try { hits = solveSystem(H1, H2); } catch (const NotCoprime&) { throw Degenerate{}; }
            for (const Pt2& q : hits) {
              const int cx0 = q.xw.cmp(pt.X0), cx1 = q.xw.cmp(pt.X1), cy0 = q.y.cmp(pt.Y0), cy1 = q.y.cmp(pt.Y1);
              if (cx0 < 0 || cx1 > 0 || cy0 < 0 || cy1 > 0) continue;
              const std::array<AlgReal, 3> X = pointAt(pt, q.x, q.y);
              const int sm = lin3(X, d, Q(0) - dot(d, p)).sign();  // the sign of the ray's parameter there
              if (sm < 0 || (sm == 0 && g == skipSurf)) continue;
              if (sm == 0) throw OnSurface{};
              if (cx0 == 0 || cx1 == 0 || cy0 == 0 || cy1 == 0) throw Degenerate{};  // (through a side of the patch)
              if (signAt(Jac, q.x, q.y) == 0) throw Degenerate{};                    // (the ray touches the patch)
              int sl, j;
              if (locateAt(*pp, q.x, q.y, sl, j) && pp->cover[si][sl][j] >= 0) in = !in;
            }
            continue;
          }
          if (g < CURVED) { const Q den = dot(planes_[g].n, d), num = planes_[g].d - dot(planes_[g].n, p); if (den.sign() == 0) { if (num.sign() == 0 && g != skipSurf) throw Degenerate{}; continue; } mus.push_back(AlgReal(num / den)); }
          else if (g < TORUS) { bool tg = false; mus = lineRoots(g - CURVED, p, d, &tg); if (tg) throw Degenerate{}; }
          else { const Poly f = lineTorusPoly(tori_[g - TORUS], p, d); if (squareFree(f).deg() != f.deg()) throw Degenerate{}; mus = AlgReal::roots(f); }
          for (AlgReal& mu : mus) {
            const int sm = mu.sign();
            if (sm < 0 || (sm == 0 && g == skipSurf)) continue;
            if (sm == 0) throw OnSurface{};  // (p itself lies on this surface, whatever the direction: the caller takes another point)
            if (boxes) {  // the point in doubles, in an interval that holds it: outside every box, it is in no face
              mu.toDouble();  // (narrows the enclosure)
              const double ml = mu.lo().toDouble(), mh = mu.hi().toDouble(); bool out = std::isfinite(ml) && std::isfinite(mh);
              if (out) for (const FBox& b : *boxes) {
                bool apart = b.empty;
                for (int c = 0; c < 3 && !apart; ++c) { const double x0 = pd[c] + dd[c] * ml, x1 = pd[c] + dd[c] * mh, w = eps + 1e-12 * (std::fabs(x0) + std::fabs(x1)); apart = std::max(x0, x1) + w < b.lo[c] || std::min(x0, x1) - w > b.hi[c]; }
                if (!apart) { out = false; break; }
              }
              if (out) { ++g_engine.rayPointsSkipped; continue; }
            }
            ++g_engine.rayPointsLocated;
            std::array<AlgReal, 3> X; for (int k = 0; k < 3; ++k) X[k] = mu.affine(p[k], d[k]);
            for (const PD& pd : patches_) {
              if (pd.geo.surf != g) continue;
              int s, j;
              if (!locate(pd, X, s, j)) continue;
              if (pd.cover[si][s][j] >= 0) in = !in;
              break;
            }
          }
        }
        lastRay_ = d; return in;
      } catch (const Degenerate&) {}
    }
    throw BoolError("classify", "ray casting stayed degenerate for 64 directions (generic engine)");
  }

  static double evalD(const BiPoly& F, double x, double y) { double r = 0; for (size_t j = F.c.size(); j-- > 0;) { double c = 0; for (size_t i = F.c[j].c.size(); i-- > 0;) c = c * x + F.c[j].c[i].toDouble(); r = r * y + c; } return r; }
  // Sample points of a piece, from its end vS to its end vE (for the display and the volume). The points of an arc lie
  // exactly on the curve: on vertical lines with short rational x, each the root with the arc's number there.
  // st (optional): the chart coordinates of the same points (for a NURBS patch: its parameters).
  std::vector<std::array<double, 3>> samples(const Cad& cad, const PD& pd, int p, int par, std::vector<std::array<double, 2>>* st = nullptr) const {
    const GPatch& pt = pd.geo; const CadPiece& pc = cad.pieces[p];
    std::vector<std::array<double, 3>> out;
    if (st) st->clear();
    auto at = [&](double x, double y) {
      if (st) st->push_back({x, y});
      const double d = evalD(pt.D, x, y), w = pt.root ? pt.sheet * std::sqrt(std::max(0.0, evalD(pt.rq, x, y))) : 0.0;
      std::array<double, 3> r; for (int k = 0; k < 3; ++k) r[k] = (evalD(pt.N[k], x, y) + (pt.root ? w * evalD(pt.V[k], x, y) : 0.0)) / d;
      out.push_back(r);
    };
    auto end = [&](int v) { const MVertex& mv = M_.verts[cad.verts[v].id]; out.push_back({mv.p[0], mv.p[1], mv.p[2]}); if (st) st->push_back({cad.verts[v].x.toDouble(), cad.verts[v].y.toDouble()}); };
    end(pc.vS);
    const double xa = cad.verts[pc.vS].x.toDouble(), xb = cad.verts[pc.vE].x.toDouble(), ya = cad.verts[pc.vS].y.toDouble(), yb = cad.verts[pc.vE].y.toDouble();
    if (pc.curve < 0) { const int N = 96; for (int i = 1; i < N; ++i) at(xa, ya + (yb - ya) * i / N); }
    else if (pc.curve == cad.bottom || pc.curve == cad.top) {
      const int N = 96;  // (in a root chart the point runs fast in x near the fold: equal steps of the angle there)
      for (int i = 1; i < N; ++i) at(xa + (xb - xa) * (pt.root ? 0.5 * (1 - std::cos(std::acos(-1.0) * i / N)) : (double)i / N), ya);
    }
    else {
      // a skeleton of exact points, then points in between by Newton's method in doubles (kept only when they stay close)
      const int N = 12; std::vector<std::array<double, 2>> ch{{xa, ya}};
      Q last = Q(0); bool have = false;
      // The points of the skeleton are set on a grid (simple numbers): 1/4096 for an arc that is 1/64 and more across
      // in x, and in that proportion to the power of two at or below its width for a shorter one. (It was 1/4096 for
      // every arc. On an arc much shorter than that - a torus of the size 2^-16, or a short arc of a larger solid -
      // the points all went to the one grid point inside it; the points before it in x were then dropped, the
      // stretch up to it stayed one chord, the points in between found by Newton's method from the middle of that
      // chord landed too far off and were thrown away: the arc was stored cut short across the bend (254 points for
      // 353, a chord of 1.37 radii of the tube), the volume() of the solid was 29.5 for 41.6, and the Boolean threw
      // "the faces of the result do not meet along their edges". tests_scale, docs/DECISIONS.md 2026-12-08.)
      double grid = 4096; { const double span = std::fabs(xb - xa); if (span > 0 && span < 1.0 / 64 && std::isfinite(span)) grid = std::ldexp(1.0, 6 - (int)std::floor(std::log2(span))); }
      for (int i = 1; i < N; ++i) {
        const double xd = xa + (xb - xa) * 0.5 * (1 - std::cos(std::acos(-1.0) * i / N));
        Q x = Q::fromDouble(std::round(xd * grid) / grid);
        if (!(cad.verts[pc.vS].x.cmp(x) < 0 && cad.verts[pc.vE].x.cmp(x) > 0) || (have && !(last < x))) x = Q::fromDouble(xd);
        if (!(cad.verts[pc.vS].x.cmp(x) < 0 && cad.verts[pc.vE].x.cmp(x) > 0) || (have && !(last < x))) continue;
        int sl = -1; for (int w = 0; w + 1 < (int)cad.walls.size() && sl < 0; ++w) if (cad.walls[w].cmp(x) < 0 && cad.walls[w + 1].cmp(x) > 0) sl = w;
        if (sl < 0) continue;  // (on a wall)
        int rank = -1;
        if (sl == pc.s0) rank = pc.rank0;
        else for (size_t k = 0; k < cad.slabs[sl].order.size(); ++k) if (cad.slabs[sl].order[k] == par) rank = cad.slabs[sl].rank[k];
        if (rank < 0) continue;
        ch.push_back({x.toDouble(), cad.arcAt(pc.curve, rank, x).toDouble()}); last = x; have = true;
      }
      ch.push_back({xb, yb});
      const BiPoly& F = pd.comps[pc.curve].F; const BiPoly Fx = F.dX(), Fy = F.dY();
      for (int level = 0; level < 4; ++level) {
        std::vector<std::array<double, 2>> nx{ch[0]};
        for (size_t i = 0; i + 1 < ch.size(); ++i) {
          double x = 0.5 * (ch[i][0] + ch[i + 1][0]), y = 0.5 * (ch[i][1] + ch[i + 1][1]); const double gx = x, gy = y, len = std::hypot(ch[i + 1][0] - ch[i][0], ch[i + 1][1] - ch[i][1]);
          bool ok = false;
          for (int it = 0; it < 12; ++it) {
            const double f = evalD(F, x, y), fx = evalD(Fx, x, y), fy = evalD(Fy, x, y), g2 = fx * fx + fy * fy;
            if (!(g2 > 0)) break;
            const double dx = -f * fx / g2, dy = -f * fy / g2; x += dx; y += dy;  // towards the curve along the gradient
            // (the step cannot get below the rounding noise of F, which grows with the size of the coordinates: a bound
            // of 1e-14 failed for curves a few units away from the origin, and whole stretches were left with the
            // twelve points of the skeleton only - the check volume of such faces was off by up to 3e-3)
            if (std::hypot(dx, dy) < 1e-11 * (1 + std::fabs(x) + std::fabs(y))) { ok = true; break; }
          }
          if (ok && std::isfinite(x) && std::isfinite(y) && std::hypot(x - gx, y - gy) < 0.4 * len) nx.push_back({x, y});
          nx.push_back(ch[i + 1]);
        }
        ch = std::move(nx);
      }
      for (size_t i = 1; i + 1 < ch.size(); ++i) at(ch[i][0], ch[i][1]);
    }
    end(pc.vE);
    return out;
  }

  // ------------------------------------------------------------ one patch: arrangement, cells, faces
  void arrange(PD& pd) {
    const GPatch& pt = pd.geo; const int nC = (int)pd.comps.size();
    // vertices found elsewhere that lie on this surface
    for (const auto& [gid, surfs] : gsurfs_) {
      if (!surfs.count(pt.surf) || pd.gids.count(gid)) continue;
      Pt2 p;
      if (pt.kind == 5) {  // (no formula from a point to its parameters: solved for. Needed for the vertices that another patch's chart put on a common curve)
        if (pt.collapsedBottom) { const std::array<AlgReal, 3> pole = pointAt(pt, AlgReal(Q(1, 2)), AlgReal(pt.Y0)); if (AlgReal::cmp(pole[0], M_.verts[gid].c[0]) == 0 && AlgReal::cmp(pole[1], M_.verts[gid].c[1]) == 0 && AlgReal::cmp(pole[2], M_.verts[gid].c[2]) == 0) continue; }
        if (patchToChart(pd, M_.verts[gid].c, p.x, p.y, &surfs)) { p.xw = p.x; addV(pd, p, nullptr, gid); }
        continue;
      }
      if (pt.kind == 2 && !pt.root && !toChart(pt, M_.verts[gid].c, p.x, p.y)) {
        // A point of the other half of the sphere: outside the disc of this chart, but the window is a square around the
        // disc, and the curves cross in its corners too - the arrangement needs every crossing inside the window.
        // (Such crossings were lost when they had been left to the chart of another surface.)
        if (toChart(pt, M_.verts[gid].c, p.x, p.y, true)) { p.xw = p.x; addV(pd, p, nullptr); }
        continue;
      }
      if (!toChart(pt, M_.verts[gid].c, p.x, p.y)) continue;
      p.xw = p.x; addV(pd, p, nullptr, gid);
    }
    Cad& cad = pd.cad;
    const bool times = std::getenv("GEONEL_TIMES") != nullptr; auto tk = std::chrono::steady_clock::now();
    auto lap = [&](const char* what) { if (!times) return; const auto t = std::chrono::steady_clock::now(); std::fprintf(stderr, "      [arrange surf %d] %-14s %8.1f ms\n", pt.surf, what, std::chrono::duration<double, std::milli>(t - tk).count()); tk = t; };
    lap("given vertices");
    if (pt.kind != 5 && !(pt.root && pt.kind == 4) && !npat_.empty()) addForeign(pd);  // (before the vertical lines go to the arrangement: it may add some)
    for (const GComp& c : pd.comps) cad.curves.push_back(c.F);
    cad.setWindow(pt.X0, pt.X1, pt.Y0, pt.Y1);
    for (const GVLine& v : pd.vlines) if (!v.side) cad.verticals.push_back(v.x);
    if (pd.clip) {
      cad.clipped.assign(nC, 0); cad.active.assign(nC, {});
      for (int i = 0; i < nC; ++i) if (!pd.actAll[i]) { cad.clipped[i] = 1; cad.active[i] = pd.act[i]; for (const auto& ab : pd.act[i]) { cad.extraWalls.push_back(ab.first); cad.extraWalls.push_back(ab.second); } }
      cad.vclipped.assign(2, 0); cad.vactive.assign(2, {});  // (the two sides of the window come first)
      for (const GVLine& v : pd.vlines) if (!v.side) { cad.vclipped.push_back(v.clipY); cad.vactive.push_back(v.yact); }
    }
    cad.verts = pd.verts;
    try { cad.build(); } catch (const CadError& e) { throw BoolError("internal", std::string(e.what()) + where()); }
    lap("build");
    auto gidOf = [&](int v) { return cad.verts[v].id; };
    // the surfaces that really pass along each piece (in a root chart the arrangement also holds the curves of the other sheet)
    pd.plabels.assign(cad.pieces.size(), {});
    for (int p = 0; p < (int)cad.pieces.size(); ++p) {
      const std::vector<int>& raw = labelsOf(pd, p);
      if (!pt.root || foreignOf(pd, p) >= 0) { pd.plabels[p] = raw; continue; }  // (an arc from elsewhere is what it is called, in a root chart too)
      if (raw.empty()) continue;
      const Pt2 m = sampleOn(pd, p);
      rootVertex(pd, m.x, m.y, raw, pd.plabels[p], nullptr);
    }
    if (pt.kind == 5) {
      // (M5, NURBS x NURBS) The curve of another patch here is the curve of the whole algebraic surface that patch lies
      // on: it runs on beyond the patch (a ghost there), and all patches of one surface give one curve. Which patches
      // really pass along each piece is decided by a point of the piece (the pieces end where the curve crosses the
      // sides of those patches: those points come from the other patches' charts as vertices).
      const int me = pt.surf - NPATCH;
      for (int p = 0; p < (int)cad.pieces.size(); ++p) {
        bool any = false; for (int g : pd.plabels[p]) if (isPatchId(g) && patchesOfDifferentSolids(me, g - NPATCH)) any = true;
        if (!any) continue;
        const Pt2 m = sampleOn(pd, p); const std::array<AlgReal, 3> M = pointOnPiece(pd, p, m); const double Md[3] = {M[0].toDouble(), M[1].toDouble(), M[2].toDouble()};
        std::vector<int> keep; const std::set<int> mine{pt.surf};
        for (int g : pd.plabels[p]) {
          if (!(isPatchId(g) && patchesOfDifferentSolids(me, g - NPATCH))) { keep.push_back(g); continue; }
          // far outside the hull of the other patch's control points: not on it
          const BezierPatch& ob = npat_[g - NPATCH]; bool far = false;
          for (int c = 0; c < 3 && !far; ++c) { double lo = 1e300, hi = -1e300; for (const H4& h : ob.h) { const double v = (h[c] / h[3]).toDouble(); lo = std::min(lo, v); hi = std::max(hi, v); } if (Md[c] < lo - 1e-6 || Md[c] > hi + 1e-6) far = true; }
          if (far) continue;
          const PD* op = nullptr; for (const PD& o : patches_) if (o.geo.surf == g) op = &o;
          AlgReal ox, oy;
          if (op && patchToChart(*op, M, ox, oy, &mine)) {
            keep.push_back(g);
            // ... and along a side of that patch (an inner point of the piece on the side: the piece runs along it - the
            // sides of both solids' patches on one line): the side's own name too, as that patch's chart calls the piece
            const GPatch& og = op->geo; const int ob2 = sideBottom(og.rot); int k = -1;
            if (ox.cmp(og.X0) == 0) k = (ob2 + 3) % 4; else if (ox.cmp(og.X1) == 0) k = (ob2 + 1) % 4; else if (oy.cmp(og.Y0) == 0) k = ob2; else if (oy.cmp(og.Y1) == 0) k = (ob2 + 2) % 4;
            if (k >= 0 && pside_[g - NPATCH][k].cid >= 0) keep.push_back(PSIDE + pside_[g - NPATCH][k].cid);
          }
        }
        std::sort(keep.begin(), keep.end()); keep.erase(std::unique(keep.begin(), keep.end()), keep.end());
        pd.plabels[p] = keep;
      }
    }
    for (const PD::OnPoly& o : pd.onPoly) {  // (M5) a side of a NURBS patch along a line of this chart: its piece of the line
      bool any = false;
      for (int p = 0; p < (int)cad.pieces.size(); ++p) {
        const CadPiece& pc = cad.pieces[p];
        if (o.vertical ? !(pc.curve < 0 && AlgReal::cmp(cad.walls[pc.wall], o.vx) == 0) : pc.curve != o.comp) continue;
        const int ga = gidOf(pc.vS), gb = gidOf(pc.vE);
        if (!((ga == o.a && gb == o.b) || (ga == o.b && gb == o.a))) continue;
        pd.plabels[p] = merged(pd.plabels[p], o.labels); pd.pieceSrc[p] = {o.srcPd, o.srcPiece}; any = true;
      }
      if (!any) internal("a side of a NURBS patch along a line of a plane's chart is not one piece of that line");
    }
    const bool canonicalFor = true;
    // arcs of one curve between two quadrics need different pairs of ends: cut the later ones once more
    std::vector<int>& parent = pd.parent;
    {
      const int np0 = (int)cad.pieces.size();
      for (int p = 0; p < np0; ++p) {
        const CadPiece& pc = cad.pieces[p];
        if (pc.curve < 0 || pc.curve >= nC) continue;
        if (pt.root) {
          if (pd.plabels[p].empty()) continue;
          int kind, cn, qp; HalfEdge proto; describe(pt, pd.plabels[p], false, kind, cn, qp, proto);
          if (kind != 2 && kind != 3) continue;
        } else if (pd.comps[pc.curve].kind != 2 && pd.comps[pc.curve].kind != 3) continue;
        const int a = gidOf(pc.vS), b = gidOf(pc.vE);
        if (a < 0 || b < 0) continue;
        const std::vector<int> set = merged(pd.plabels[p], {pt.surf});
        int minCarrier = pt.surf; for (int g : set) if (g < minCarrier && hasChart(g) && incl(g, pt.surf)) minCarrier = g;  // (an arc that becomes an edge is in the charts of both its surfaces, cut or not)
        auto key = std::make_tuple(set, std::min(a, b), std::max(a, b));
        if (minCarrier != pt.surf) continue;  // (the other surface has made them different already)
        const Pt2 m = cad.pointOn(p);
        // (a piece outside the disc of a sphere's chart is a piece of the other half, seen again in the corners of this
        // window: it is counted in its own chart. Counted here too, an arc with both ends on the rim of the disc - a
        // curve that touches the plane between the halves twice - was taken for a second arc between its ends.)
        if (pt.hasMask && signAt(pt.mask, m.x, m.y) > 0) continue;
        if (qused_.insert({key, 1}).second) continue;
        const int gid = addVertexC(pointOnPiece(pd, p, m));
        auto& s = gsurfs_[gid]; for (int g : set) s.insert(g);
        CadVertex v; v.x = m.x; v.y = m.y; v.xw = m.xw; v.id = gid; cad.verts.push_back(v); pd.gids.insert(gid);
        const int left = cad.splitPiece(p, (int)cad.verts.size() - 1);
        qused_.insert({std::make_tuple(set, std::min(a, gid), std::max(a, gid)), 1}); qused_.insert({std::make_tuple(set, std::min(b, gid), std::max(b, gid)), 1});
        (void)left;
      }
      parent.resize(cad.pieces.size());
      for (size_t p = 0; p < cad.pieces.size(); ++p) parent[p] = (int)p;
      for (size_t p = np0; p < cad.pieces.size(); ++p) {  // a left part: the piece with the same first slab and number that still crosses the sample line
        for (int o = 0; o < np0; ++o) if (cad.pieces[o].curve == cad.pieces[p].curve && cad.pieces[o].s0 == cad.pieces[p].s0 && cad.pieces[o].rank0 == cad.pieces[p].rank0) parent[p] = o;
        pd.plabels.push_back(pd.plabels[parent[p]]);
      }
    }
    (void)canonicalFor;
    lap("labels, splits");
  }
  void emitFaces(PD& pd, int pdIndex) {
    const GPatch& pt = pd.geo; const int nC = (int)pd.comps.size();
    Cad& cad = pd.cad; const std::vector<int>& parent = pd.parent;
    auto gidOf = [&](int v) { return cad.verts[v].id; };
    // cells
    const int W = (int)cad.walls.size(), nP = (int)cad.pieces.size();
    std::vector<int> below(nP, 0), above(nP, 0), belowCell(nP, -1), aboveCell(nP, -1), arcSlab(nP, -1), arcPos(nP, -1); std::vector<char> seen(nP, 0);
    std::vector<std::vector<int>> gapSel(W - 1);
    // The gaps of the slabs that touch across a wall are one cell: one sample point decides for all of them.
    // (GEONEL_PARANOID, as a macro or in the environment: every gap gets its own sample point, and they must agree.)
#ifdef GEONEL_PARANOID
    const bool paranoid = true;
#else
    const bool paranoid = sheet_ || std::getenv("GEONEL_PARANOID") != nullptr;  // (with a sheet: always - a border that is not in the arrangement must not pass)
#endif
    std::vector<int> off(W, 0); for (int s = 0; s + 1 < W; ++s) off[s + 1] = off[s] + (int)cad.slabs[s].order.size() - 1;
    std::vector<int> uf(off[W - 1]), cellSel(off[W - 1], 2);  // (2: not yet known)
    const bool shareCells = stopAtCells_ && !sheet_ && !std::getenv("GEONEL_NOCELLSHARE");  // (two operations on one arrangement: see decide())
    for (size_t k = 0; k < uf.size(); ++k) uf[k] = (int)k;
    auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
    const bool joinCells = !(toricOp_[0] || toricOp_[1]);  // (operands with faces on tori are asked cell by cell: the answer names the gap)
    if (joinCells) for (int w = 1; w + 1 < W; ++w) for (auto& [gl, gr] : cad.wallIsCurve[w] ? cad.wallOpen[w] : cad.wallLinks(w)) uf[find(off[w - 1] + gl)] = find(off[w] + gr);
    for (int s = 0; s + 1 < W; ++s) {
      const CadSlab& sl = cad.slabs[s]; const int n = (int)sl.order.size();
      gapSel[s].assign(n - 1, 0);
      for (int j = 0; j + 1 < n; ++j) {
        const int lo = sl.order[j], up = sl.order[j + 1]; const int cell = find(off[s] + j);
        if (!paranoid) {
          if (cellSel[cell] != 2) { gapSel[s][j] = cellSel[cell]; continue; }
          if (seen[lo]) { gapSel[s][j] = cellSel[cell] = above[lo]; continue; }
          if (seen[up]) { gapSel[s][j] = cellSel[cell] = below[up]; continue; }
        }
        const bool known = shareCells && !pd.raw.empty() && pd.raw[s][j] >= 0;  // (asked by the run with the other operation)
        if (known) { gapSel[s][j] = fromRaw(pd.raw[s][j]); ++g_engine.cellsTaken; }
        else for (int att = 0;; ++att) {
          if (att >= 24) throw BoolError("classify", "samples of a cell stayed degenerate (generic engine)");
          Q x, y; cad.gapPoint(s, j, att, x, y); lastRaw_ = RAW_NONE;
          if (pt.hasMask && pt.mask.at(x, y).sign() >= 0) { if (pt.mask.at(x, y).sign() == 0) continue; gapSel[s][j] = 0; break; }
          if (pt.collapsedBottom && y.sign() <= 0) continue;
          if (self_) { try { selfCell(pd, pdIndex, s, j, x, y); gapSel[s][j] = 0; break; } catch (const Degenerate&) {} catch (const OnSurface&) {} continue; }
          try { gapSel[s][j] = pt.root ? classifyRoot(pd, x, y) : classifyGen(pt, pointAt(pt, x, y), pdIndex, s, j); break; } catch (const Degenerate&) {} catch (const OnSurface&) {}
        }
        if (shareCells && !known) { if (pd.raw.empty()) for (const CadSlab& sl2 : cad.slabs) pd.raw.push_back(std::vector<int>(sl2.order.size() - 1, -1)); pd.raw[s][j] = lastRaw_; }
        if (cellSel[cell] != 2 && cellSel[cell] != gapSel[s][j]) internal("the classification is not the same all over a cell");
        cellSel[cell] = gapSel[s][j];
      }
      for (int k = 0; k < n; ++k) {
        const int p = sl.order[k], bl = k > 0 ? gapSel[s][k - 1] : 0, ab = k + 1 < n ? gapSel[s][k] : 0;
        if (seen[p] && (below[p] != bl || above[p] != ab)) internal("the classification of the cells is not constant along a curve");
        seen[p] = 1; below[p] = bl; above[p] = ab; belowCell[p] = k > 0 ? find(off[s] + k - 1) : -1; aboveCell[p] = k + 1 < n ? find(off[s] + k) : -1; arcSlab[p] = s; arcPos[p] = k;
      }
    }
#ifdef GEN_DEBUG
    { int sel = 0, tot = 0; for (auto& g : gapSel) for (int x : g) { ++tot; sel += x != 0; }
      std::fprintf(stderr, "patch surf=%d kind=%d second=%d flip=%d: %zu comps, %zu vlines, %zu verts, %d walls, %d pieces, cells %d selected of %d\n", pt.surf, pt.kind, pt.second, pt.flip, pd.comps.size(), pd.vlines.size(), cad.verts.size(), W, nP, sel, tot);
      { int loc = 0, cc = 0, cv = 0; for (auto& v : cad.verts) loc += v.id < 0; if (pd.clip) for (char a : pd.actAll) cc += !a; for (auto& v : pd.vlines) cv += v.clipY; std::fprintf(stderr, "   clip=%d: %d local vertices, %d cut curves, %d cut vertical lines\n", (int)pd.clip, loc, cc, cv); }
      for (auto& v : pd.vlines) { std::fprintf(stderr, "   vline x=%.4f side=%d labels:", v.x.toDouble(), (int)v.side); if (v.clipY) for (auto& ab : v.yact) std::fprintf(stderr, " [%.3f..%.3f]", ab.first.toDouble(), ab.second.toDouble()); for (int l : v.labels) std::fprintf(stderr, " %d", l); std::fprintf(stderr, "\n"); }
      for (int sd = 0; sd < 2; ++sd) if (!pd.edgeLine[sd].labels.empty()) { std::fprintf(stderr, "   edgeLine %d labels:", sd); for (int l : pd.edgeLine[sd].labels) std::fprintf(stderr, " %d", l); std::fprintf(stderr, "\n"); }
      for (size_t ci = 0; ci < pd.comps.size(); ++ci) { auto& c = pd.comps[ci]; std::fprintf(stderr, "   comp deg(%d,%d) kind=%d", c.F.degX(), c.F.degY(), c.kind); if (pd.clip && !pd.actAll[ci]) for (auto& ab : pd.act[ci]) std::fprintf(stderr, " [%.3f..%.3f]", ab.first.toDouble(), ab.second.toDouble()); std::fprintf(stderr, " labels:"); for (int l : c.labels) std::fprintf(stderr, " %d", l); std::fprintf(stderr, "\n"); } }
#endif
    if (self_) return;  // (the self-check asks the cells and makes no faces)
    // Loops that were set aside (holes of a planar face far from the other operand): the cell that holds each of them.
    // Any point of the loop or of the hole will do: nothing that separates two faces of the result runs through there.
    struct AsideAt { int fi, li, slab, gap; };
    std::vector<AsideAt> asideAt;
    if (pt.kind == 0 && anyAside_) for (int fi : onPlane_[pt.surf]) {
      const InFace& inf = F_[fi];
      if (farFace(fi) || inf.asideLoop.empty()) continue;
      for (size_t li = 0; li < inf.loops.size(); ++li) {
        if (!inf.asideLoop[li]) continue;
        bool found = false;
        auto tryAt = [&](const std::array<AlgReal, 3>& X) {
          int slab = -1, gap = -1;
          try { if (locate(pd, X, slab, gap)) { asideAt.push_back({fi, (int)li, slab, gap}); found = true; } } catch (const Degenerate&) {}
        };
        for (size_t ei = 0; ei < inf.loops[li].size() && !found; ++ei) {
          const HalfEdge& e = inf.loops[li][ei];
          if (e.kind == EKind::Closed) {
            const Conic& k = conicAt(e.conic); const Q uu = dot(k.u, k.u); const double sa = std::sqrt(k.alpha.toDouble());
            for (double fr : {0.0, 0.37, -0.41, 0.23, -0.19, 0.53}) { if (found) break; const Q x = Q::fromDouble(std::ldexp(std::round(std::ldexp(sa * fr, 20)), -20)) / uu; tryAt({AlgReal(k.center[0] + k.u[0] * x), AlgReal(k.center[1] + k.u[1] * x), AlgReal(k.center[2] + k.u[2] * x)}); }
            continue;
          }
          const MVertex& a = vert(inf.solid, e.from); const MVertex& b = vert(inf.solid, e.to);
          tryAt(a.c);
          if (!found && e.kind == EKind::Arc && a.c[0].isRational() && a.c[1].isRational() && a.c[2].isRational() && b.c[0].isRational() && b.c[1].isRational() && b.c[2].isRational()) {
            // an arc of a circle with rational ends: the mirror image of an end in a line through the centre is a
            // rational point of the circle; those that lie on the arc are points of the loop
            const Conic& k = conicAt(e.conic);
            if (closedConic(k.type) && k.semiMajor2 == k.semiMinor2) {
              const V3 A(a.c[0].lo(), a.c[1].lo(), a.c[2].lo()), B(b.c[0].lo(), b.c[1].lo(), b.c[2].lo()), ra = A - k.center, rb = B - k.center;
              for (const auto& w : {std::pair<Q, Q>{Q(1), Q(1)}, {Q(2), Q(1)}, {Q(1), Q(2)}, {Q(3), Q(1)}, {Q(1), Q(3)}, {Q(1), Q(-1)}, {Q(2), Q(-1)}, {Q(1), Q(-2)}, {Q(5), Q(2)}, {Q(2), Q(5)}}) {
                if (found) break;
                for (const V3& other : {rb, cross(planes_[inf.plane].n, ra)}) {  // (the second: for ends that lie opposite each other)
                  if (found) break;
                  const V3 d = ra * w.first + other * w.second; const Q dd = dot(d, d);
                  if (dd.sign() == 0) continue;
                  const V3 X = k.center + d * (Q(2) * dot(ra, d) / dd) - ra;
                  MVertex mv; for (int c = 0; c < 3; ++c) { mv.c[c] = AlgReal(X[c]); mv.p[c] = X[c].toDouble(); }
                  ConicKey key = makeKey(k, mv), ka = e.ka, kb = e.kb;
                  if (keyEq(key, ka) || keyEq(key, kb) || !keyBetween(ka, key, kb)) continue;
                  tryAt(mv.c);
                }
              }
            }
          }
          if (!found && e.kind == EKind::Line && a.c[0].isRational() && a.c[1].isRational() && a.c[2].isRational() && b.c[0].isRational() && b.c[1].isRational() && b.c[2].isRational())
            for (const Q& t : {Q(1, 2), Q(1, 3), Q(2, 5)}) { if (found) break; tryAt({AlgReal(a.c[0].lo() + (b.c[0].lo() - a.c[0].lo()) * t), AlgReal(a.c[1].lo() + (b.c[1].lo() - a.c[1].lo()) * t), AlgReal(a.c[2].lo() + (b.c[2].lo() - a.c[2].lo()) * t)}); }
        }
        if (!found) {
          // None of the handy points would do (all on lines of the arrangement, or the loop has no rational point at
          // hand). Any rational point of the chart that lies inside the loop serves as well: tried along the segments
          // from the middle of the loop's vertices to its vertices and to the middles of its edges, and tested exactly.
          InFace only; only.solid = inf.solid; only.planar = true; only.plane = inf.plane; only.sigma = inf.sigma; only.pl = inf.pl; only.loops.push_back(inf.loops[li]);
          for (int c = 0; c < 3; ++c) { only.lo[c] = inf.lo[c]; only.hi[c] = inf.hi[c]; }
          std::vector<std::array<double, 2>> pts;
          for (const HalfEdge& e : inf.loops[li]) {
            if (e.kind == EKind::Closed) continue;
            AlgReal x, y;
            if (toChart(pt, vert(inf.solid, e.from).c, x, y)) pts.push_back({x.toDouble(), y.toDouble()});
          }
          if (!pts.empty()) {
            double cx = 0, cy = 0; for (auto& a : pts) { cx += a[0] / pts.size(); cy += a[1] / pts.size(); }
            std::vector<std::array<double, 2>> ends = pts;
            for (size_t i = 0; i < pts.size(); ++i) { const auto& a = pts[i]; const auto& b = pts[(i + 1) % pts.size()]; ends.push_back({0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])}); }
            auto grid = [](double v) { return Q::fromDouble(std::ldexp(std::round(std::ldexp(v, 24)), -24)); };
            for (double lam : {0.0, 0.31, 0.57, 0.83, 0.93, 0.98, 1.02, 1.1}) for (const auto& b : ends) {
              if (found) break;
              const Q x = grid(cx + (b[0] - cx) * lam + 1e-3 * (b[1] - cy)), y = grid(cy + (b[1] - cy) * lam - 1e-3 * (b[0] - cx));
              if (x <= pt.X0 || x >= pt.X1 || y <= pt.Y0 || y >= pt.Y1) continue;
              const V3 P = pointAt(pt, x, y);
              try { if (coverPlanar(only, P) <= 0) continue; } catch (const Degenerate&) { continue; }
              tryAt({AlgReal(P[0]), AlgReal(P[1]), AlgReal(P[2])});
              if (lam == 0.0) break;  // (the middle itself: once)
            }
          }
        }
        if (!found) internal("no cell found for a loop that was set aside");
      }
    }
    // faces of both orientations
    const int q = pt.surf - CURVED;
    if (sheet_ && pt.root) throw BoolError("unsupported", "a sheet and a surface without a rational chart");
    // edges
    auto edge = [&](int p, int d) -> HalfEdge {
        const CadPiece& pc = cad.pieces[p]; const bool isArc = pc.curve >= 0;
        HalfEdge h; int kind = -1, cn = -1, qp = -1;
        const int fk = foreignOf(pd, p);  // (M5) an arc from elsewhere: named by the surfaces through it
        int srcPd = fk >= 0 ? pd.farcs[fk].srcPd : -1, srcPiece = fk >= 0 ? pd.farcs[fk].srcPiece : -1;  // the piece of a patch's chart that this piece is
        if (fk < 0) { const auto it = pd.pieceSrc.find(p); if (it != pd.pieceSrc.end()) { srcPd = it->second.first; srcPiece = it->second.second; } }
        if (srcPd >= 0) { kind = 3; h.kind = EKind::Toric; }
        else if (isArc && pc.curve < nC) { const GComp& c = pd.comps[pc.curve]; h = c.proto; kind = c.kind; cn = c.conic; qp = c.qpair; }
        else if (!isArc) { for (const GVLine& v : pd.vlines) if (AlgReal::cmp(v.x, cad.walls[pc.wall]) == 0) { h = v.proto; kind = v.kind; cn = h.conic; } if (kind == 2) internal("a curve between two quadrics along a line of a chart"); }
        else if (!pd.edgeLine[pc.curve == cad.top].labels.empty()) { const GComp& c = pd.edgeLine[pc.curve == cad.top]; h = c.proto; kind = c.kind; cn = c.conic; qp = c.qpair; }  // a real curve along the window
        else if (pc.curve == cad.bottom && pt.collapsedBottom) kind = -2;  // the apex, drawn out to a line in the chart
        else if (pt.kind == 4) { kind = 3; h.kind = EKind::Toric; }             // a seam of a torus along its bottom or top
        const std::vector<int>& PL = pd.plabels[p];
        if (pt.root) {
          kind = -1; h = HalfEdge();
          if (!PL.empty()) { describe(pt, PL, !isArc, kind, cn, qp, h); if (kind == 2 && !isArc) internal("a curve between two quadrics along a line of a chart"); }
          else if (isArc && pc.curve == cad.bottom && pt.collapsedBottom) kind = -2;
          else if (isArc && pc.curve >= nC && pt.kind == 4) { kind = 3; h.kind = EKind::Toric; }
          if (kind == -1 && !PL.empty()) internal("an edge of the result along a curve that makes no edge");
        }
        if (kind == -1) internal("a face of the result reaches the bounds of a chart");
        const int a = gidOf(d > 0 ? pc.vS : pc.vE), b = gidOf(d > 0 ? pc.vE : pc.vS);
        if (kind == -2) { h.kind = EKind::Line; h.from = h.to = a >= 0 ? a : b; return h; }
        if (a < 0 || b < 0) internal("an edge of the result ends in a point without a vertex");
        h.from = a; h.to = b;
        if (kind == 1) {
          const Conic& k = conicAt(cn); ConicKey kf = makeKey(k, M_.verts[a]), kt = makeKey(k, M_.verts[b]); bool fw;
          if (openConic(k.type)) fw = keyLess(kf, kt);
          else {
            const Pt2 m = sampleOn(pd, p);
            MVertex mv; mv.c = pointOnPiece(pd, p, m); ConicKey km = makeKey(k, mv); fw = keyBetween(kf, km, kt);
          }
          h.rev = !fw; h.ka = fw ? kf : kt; h.kb = fw ? kt : kf;
        } else if (kind == 2) {
          auto key = std::make_tuple(qp, std::min(a, b), std::max(a, b)); auto it = qmid_.find(key);
          if (it == qmid_.end()) { const Pt2 m = cad.pointOn(p); it = qmid_.emplace(key, addVertexC(pointOnPiece(pd, p, m))).first; }
          h.mid = it->second;
        } else if (kind == 3) {
          // the curve is named by the surfaces through it; a seam of the torus by its circle
          std::vector<int> set{pt.surf};
          if (srcPd >= 0 || pt.kind == 5) set = merged(set, PL);
          else if (pt.root && !PL.empty()) {
            set = merged(set, PL);
            // (the fold of a torus between two crossings of the other seams: two arcs of one circle with the same ends, one in each half of the tube)
            if (!isArc && pt.kind == 4) set.push_back(SEAM + 16 + (pt.second2 ? 1 : 0));
          } else
          if (isArc && pc.curve < nC) set = merged(set, pd.comps[pc.curve].labels);
          else if (isArc && !pd.edgeLine[pc.curve == cad.top].labels.empty()) set = merged(set, pd.edgeLine[pc.curve == cad.top].labels);
          else if (isArc) set.push_back(SEAM + ((pt.second2 ? pc.curve == cad.bottom : pc.curve == cad.top) ? 2 : 3) + (pt.second ? 8 : 0));  // (which circle, and which half of it)
          else {
            for (const GVLine& v : pd.vlines) if (AlgReal::cmp(v.x, cad.walls[pc.wall]) == 0) set = merged(set, v.labels);
            if (set.size() == 1) { const bool right = pc.wall != 0, plus = right != pt.flip; set.push_back(SEAM + ((pt.second ? !plus : plus) ? 0 : 1) + (pt.second2 ? 8 : 0)); }
          }
          auto key = std::make_tuple(set, std::min(a, b), std::max(a, b)); auto it = toric_.find(key);
#ifdef GEN_DEBUG
          std::fprintf(stderr, "toric edge patch(second=%d,second2=%d,flip=%d) piece %d curve=%d wall=%d set:", pt.second, pt.second2, pt.flip, p, pc.curve, pc.wall); for (int g : set) std::fprintf(stderr, " %d", g); std::fprintf(stderr, "  %d-%d %s\n", a, b, it == toric_.end() ? "new" : "found");
#endif
          if (it == toric_.end()) {
            MixedSolid::ToricArc ta; ta.tor = -1; for (int g : set) if (isTorusId(g) && ta.tor < 0) ta.tor = g - TORUS;
            for (int g : set) {
              MixedSolid::SurfRef r;
              if (g < CURVED) { r.kind = 0; r.pl = Plane{planes_[g].n, planes_[g].d}; }
              else if (g < TORUS) { const int qq = g - CURVED; r.kind = qq < K_ ? 1 : qq < KJ_ ? 2 : 3; r.idx = qq < K_ ? qq : qq < KJ_ ? qq - K_ : qq - KJ_; }
              else if (g < SEAM) { r.kind = 4; r.idx = g - TORUS; }
              else if (g >= PSIDE) { const auto& u = sideUsers_.at(g - PSIDE).front(); r.kind = 7; r.idx = u.first; r.side = u.second; }
              else if (g >= NPATCH) { r.kind = 6; r.idx = g - NPATCH; }
              else { r.kind = 5; r.idx = g - SEAM; }
              ta.through.push_back(r);
            }
            {  // a vertex strictly inside the arc (M5: on a NURBS patch it is taken in the patch's chart, where its parameters are known)
              const PD& sp = srcPd >= 0 ? patches_[srcPd] : pd; const int sq = srcPd >= 0 ? srcPiece : p;
              const Pt2 m = sampleOn(sp, sq);
              ta.mid = addVertexC(pointOnPiece(sp, sq, m));
              if (sp.geo.kind == 5) { Pt2 mst; const auto stv = toSTa(sp.geo.rot, m.x, m.y); mst.x = mst.xw = stv[0]; mst.y = stv[1]; patchMids_.push_back({ta.mid, sp.geo.surf - NPATCH, mst, std::vector<int>(set.begin(), set.end())}); }
            }
            if (srcPd >= 0 || pt.kind == 5) {
              // (M5) the sample points come from the patch's chart, with their parameters; a side shared with other
              // patches gets the parameters on each of them (the same curve with the same parameter, forwards or backwards)
              const PD& sp = srcPd >= 0 ? patches_[srcPd] : pd; const int sq = srcPd >= 0 ? srcPiece : p;
              const CadPiece& spc = sp.cad.pieces[sq]; std::vector<std::array<double, 2>> st;
              ta.pts = samples(sp.cad, sp, sq, sp.parent[sq], &st);
              for (auto& x : st) x = toSTd(sp.geo.rot, x[0], x[1]);  // (from the chart to the patch's own parameters)
              if (sp.cad.verts[spc.vS].id > sp.cad.verts[spc.vE].id) { std::reverse(ta.pts.begin(), ta.pts.end()); std::reverse(st.begin(), st.end()); }
              const int me = sp.geo.surf - NPATCH;
              ta.onPatch.push_back(MixedSolid::OnPatch{me, st});
              for (int g : set) if (g >= PSIDE) {
                int k = -1; for (const auto& u : sideUsers_[g - PSIDE]) if (u.first == me) k = u.second;
                if (k < 0) continue;
                for (const auto& u : sideUsers_[g - PSIDE]) {
                  if (u.first == me) continue;
                  MixedSolid::OnPatch o; o.patch = u.first; const int k2 = u.second;
                  for (const auto& x : st) {
                    const double w = k == 0 ? x[0] : k == 1 ? x[1] : k == 2 ? 1 - x[0] : 1 - x[1];            // along side k of this patch
                    const double c = pside_[me][k].rev ? 1 - w : w, w2 = pside_[u.first][k2].rev ? 1 - c : c;  // along the curve, along the other side
                    o.st.push_back(k2 == 0 ? std::array<double, 2>{w2, 0} : k2 == 1 ? std::array<double, 2>{1, w2} : k2 == 2 ? std::array<double, 2>{1 - w2, 1} : std::array<double, 2>{0, 1 - w2});
                  }
                  ta.onPatch.push_back(std::move(o));
                }
              }
            } else {
            ta.pts = samples(cad, pd, p, parent[p]);
            if (gidOf(pc.vS) > gidOf(pc.vE)) std::reverse(ta.pts.begin(), ta.pts.end());
            }
            it = toric_.emplace(key, (int)M_.torics.size()).first; M_.torics.push_back(std::move(ta));
          }
          h.conic = it->second;
          if (pt.kind == 5) {
            bool mine = false; for (const auto& o : M_.torics[h.conic].onPatch) if (o.patch == pt.surf - NPATCH) mine = true;
            if (!mine) {
              // The arc was made in the chart of the other patch through this curve (NURBS x NURBS): its sample points get
              // their parameters on this patch by Newton's method in doubles, each from the nearest sample point of this
              // chart's own piece. (For the display and the check volume only: no decision rests on them.)
              MixedSolid::ToricArc& arc = M_.torics[h.conic];
              std::vector<std::array<double, 2>> own; const std::vector<std::array<double, 3>> opts = samples(cad, pd, p, parent[p], &own);
              const BiPoly Nx[3] = {pt.N[0].dX(), pt.N[1].dX(), pt.N[2].dX()}, Ny[3] = {pt.N[0].dY(), pt.N[1].dY(), pt.N[2].dY()}; const BiPoly Dx = pt.D.dX(), Dy = pt.D.dY();
              MixedSolid::OnPatch o; o.patch = pt.surf - NPATCH;
              for (const auto& P : arc.pts) {
                size_t best = 0; double bd = 1e300;
                for (size_t k = 0; k < opts.size(); ++k) { const double d = std::fabs(opts[k][0] - P[0]) + std::fabs(opts[k][1] - P[1]) + std::fabs(opts[k][2] - P[2]); if (d < bd) { bd = d; best = k; } }
                double x = own[best][0], y = own[best][1];
                for (int it = 0; it < 30; ++it) {
                  const double d = evalD(pt.D, x, y), dx = evalD(Dx, x, y), dy = evalD(Dy, x, y); double r[3], jx[3], jy[3];
                  for (int k = 0; k < 3; ++k) { const double n = evalD(pt.N[k], x, y), X = n / d; r[k] = X - P[k]; jx[k] = (evalD(Nx[k], x, y) - X * dx) / d; jy[k] = (evalD(Ny[k], x, y) - X * dy) / d; }
                  const double a = jx[0] * jx[0] + jx[1] * jx[1] + jx[2] * jx[2], b = jx[0] * jy[0] + jx[1] * jy[1] + jx[2] * jy[2], c = jy[0] * jy[0] + jy[1] * jy[1] + jy[2] * jy[2];
                  const double g0 = jx[0] * r[0] + jx[1] * r[1] + jx[2] * r[2], g1 = jy[0] * r[0] + jy[1] * r[1] + jy[2] * r[2], det = a * c - b * b;
                  if (!(std::fabs(det) > 1e-300)) break;
                  const double sx = -(c * g0 - b * g1) / det, sy = -(a * g1 - b * g0) / det;
                  x = std::min(1.0, std::max(0.0, x + sx)); y = std::min(1.0, std::max(0.0, y + sy));
                  if (std::fabs(sx) + std::fabs(sy) < 1e-15) break;
                }
                o.st.push_back(toSTd(pt.rot, x, y));
              }
              // the two ends are vertices of this chart: their own coordinates
              { const int ga = gidOf(pc.vS), gb = gidOf(pc.vE); const CadVertex& lo = cad.verts[ga < gb ? pc.vS : pc.vE]; const CadVertex& hi = cad.verts[ga < gb ? pc.vE : pc.vS];
                if (!o.st.empty()) { o.st.front() = toSTd(pt.rot, lo.x.toDouble(), lo.y.toDouble()); o.st.back() = toSTd(pt.rot, hi.x.toDouble(), hi.y.toDouble()); } }
              arc.onPatch.push_back(std::move(o));
              // ... and the arc's inner vertex gets its exact parameters here when the result is put together (listPatchVertices)
              patchMids_.push_back({arc.mid, pt.surf - NPATCH, Pt2(), std::vector<int>(set.begin(), set.end()), true});
            }
          }
        }
        return h;
      };
    // The passes: one per orientation. With a sheet (2: a cell of the sheet, part of the result with either side), the
    // cells of one orientation are further told apart along the edges on which the sheet stands (seamKeys_): there a
    // face of A is cut in two although both sides stay.
    auto cellOf = [&](int s, int j) { return find(off[s] + j); };
    using EK4 = std::tuple<int, int, int, int>;
    auto keyOfEdge = [](const HalfEdge& e) {
      if (e.kind == EKind::Line) return EK4{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)};
      if (e.kind == EKind::Arc) return EK4{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to};
      if (e.kind == EKind::Quartic) return EK4{3, e.mid, std::min(e.from, e.to), std::max(e.from, e.to)};
      if (e.kind == EKind::Toric) return EK4{4, e.conic, std::min(e.from, e.to), std::max(e.from, e.to)};
      return EK4{2, e.conic, -1, -1};
    };
    struct Pass { int sg; int group; };
    std::vector<Pass> passes;
    std::set<int> aSurf;  // (two sheets, first round: the surfaces that carry faces of A)
    if (both_ && !round2_) for (const InFace& f : F_) if (f.solid == 0) aSurf.insert(f.planar ? f.plane : CURVED + f.surf);
    auto onASurface = [&](int p) {
      const CadPiece& pc = cad.pieces[p]; const std::vector<int>* L = nullptr;
      if (pc.curve >= 0 && pc.curve < nC) L = &pd.comps[pc.curve].labels;
      else if (pc.curve >= 0) L = &pd.edgeLine[pc.curve == cad.top].labels;
      else for (const GVLine& v : pd.vlines) if (AlgReal::cmp(v.x, cad.walls[pc.wall]) == 0) L = &v.labels;
      if (L) for (int g : *L) if (aSurf.count(g >= GHOST ? g - GHOST : g)) return true;
      return false;
    };
    if (sheet_ && (!seamKeys_.empty() || (both_ && !round2_))) {
      for (int sg : {1, -1}) {
        auto on = [sg](int v) { return v == sg || v == 2; };
        std::vector<int> g(uf.size()); for (size_t k = 0; k < g.size(); ++k) g[k] = (int)k;
        auto gf = [&](int x) { while (g[x] != x) x = g[x] = g[g[x]]; return x; };
        for (int p = 0; p < nP; ++p) {
          const CadPiece& pc = cad.pieces[p]; int ca = -1, cb = -1;
          if (pc.curve >= 0) { const int o = parent[p]; if (!seen[o] || !on(above[o]) || !on(below[o])) continue; ca = aboveCell[o]; cb = belowCell[o]; }
          else { if (pc.gapL < 0 || pc.gapR < 0 || !on(gapSel[pc.wall - 1][pc.gapL]) || !on(gapSel[pc.wall][pc.gapR])) continue; ca = cellOf(pc.wall - 1, pc.gapL); cb = cellOf(pc.wall, pc.gapR); }
          if (ca < 0 || cb < 0 || gf(ca) == gf(cb)) continue;
          bool seam = false;
          if (both_ && !round2_) seam = onASurface(p);
          else try { const HalfEdge h = edge(p, 1); seam = h.from != h.to && seamKeys_.count(keyOfEdge(h)) > 0; } catch (const BoolError&) {}
          if (!seam) g[gf(ca)] = gf(cb);
        }
        std::set<int> roots;
        for (int sl = 0; sl + 1 < W; ++sl) for (size_t j = 0; j < gapSel[sl].size(); ++j) if (on(gapSel[sl][j])) { const int r = gf(cellOf(sl, (int)j)); if (roots.insert(r).second) passes.push_back({sg, r}); }
        groupsOf_[sg > 0 ? 0 : 1].assign(g.size(), -1); for (size_t k = 0; k < g.size(); ++k) groupsOf_[sg > 0 ? 0 : 1][k] = gf((int)k);
      }
    } else { passes.push_back({1, -1}); passes.push_back({-1, -1}); }
    for (const Pass& pass : passes) {
      const int sg = pass.sg;
      const std::vector<int>& grp = groupsOf_[sg > 0 ? 0 : 1];
      auto pick = [&](int cls, int cell) { if (!(cls == sg || cls == 2)) return false; return pass.group < 0 || (cell >= 0 && grp[cell] == pass.group); };
      auto selA = [&](int o) { return pick(above[o], aboveCell[o]); };
      auto selB = [&](int o) { return pick(below[o], belowCell[o]); };
      auto selG = [&](int sl, int j) { return pick(gapSel[sl][j], cellOf(sl, j)); };
      std::vector<int> dir(nP, 0); bool any = false;
      for (int p = 0; p < nP; ++p) {
        const CadPiece& pc = cad.pieces[p];
        if (pc.curve >= 0) { const int o = parent[p]; if (!seen[o]) internal("a piece that no sample line crosses"); const bool ab = selA(o), bl = selB(o); if (ab != bl) dir[p] = ab ? 1 : -1; }
        else { const bool l = pc.gapL >= 0 && selG(pc.wall - 1, pc.gapL), r = pc.gapR >= 0 && selG(pc.wall, pc.gapR); if (l != r) dir[p] = l ? 1 : -1; }
        if (dir[p]) any = true;
      }
      if (!any) { for (const AsideAt& a : asideAt) if (selG(a.slab, a.gap)) internal("a loop that was set aside lies in a face without boundary"); continue; }
      std::map<int, int> faceOfRoot;
      // loops
      std::vector<int> loopOf(nP, -1); std::vector<std::vector<std::pair<int, int>>> loops;  // (piece, direction)
      for (int p0 = 0; p0 < nP; ++p0) {
        if (dir[p0] == 0 || loopOf[p0] >= 0) continue;
        std::vector<std::pair<int, int>> L; int p = p0; int guard = 0;
        do {
          if (loopOf[p] >= 0 || ++guard > nP) internal("loop tracing failed");
          loopOf[p] = (int)loops.size(); L.push_back({p, dir[p]});
          const int v = dir[p] > 0 ? cad.pieces[p].vE : cad.pieces[p].vS; const bool arriveAtE = dir[p] > 0;
          const auto& R = cad.rot[v]; const int n = (int)R.size(); int at = -1;
          for (int i = 0; i < n; ++i) if (R[i].piece == p && R[i].atE == arriveAtE) at = i;
          if (at < 0) internal("piece end missing from a vertex rotation");
          int nxt = -1;
          for (int st = 1; st <= n && nxt < 0; ++st) { const CadEnd& e = R[((at - st) % n + n) % n]; if (dir[e.piece] != 0 && (dir[e.piece] > 0) == !e.atE) nxt = e.piece; }
          if (nxt < 0) internal("open boundary while tracing a loop");
          p = nxt;
        } while (p != p0);
        loops.push_back(std::move(L));
      }
      std::vector<int> uf(loops.size()); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
      std::map<int, int> outer; std::vector<int> sheetLoops;
      for (int s = 0; s + 1 < W; ++s) {
        const auto& gs = gapSel[s]; const auto& ord = cad.slabs[s].order;
        for (size_t j = 0; j < gs.size(); ++j) {
          if (!selG(s, (int)j) || (j > 0 && selG(s, (int)j - 1))) continue;
          size_t j1 = j; while (j1 + 1 < gs.size() && selG(s, (int)j1 + 1)) ++j1;
          const int lb = loopOf[ord[j]], lt = loopOf[ord[j1 + 1]];
          if (lb < 0 || lt < 0) internal("selected cell without boundary");
          unite(uf, lb, lt);
          if (sheet_) for (size_t k = j; k <= j1; ++k) if (gs[k] == 2) { sheetLoops.push_back(lb); break; }
        }
      }
      std::set<int> rootHasSheet; for (int l : sheetLoops) rootHasSheet.insert(findRoot(uf, l));
      for (int s = 0; s + 1 < W; ++s) {  // the lowest boundary of a face on any sample line lies on its outer loop
        const auto& gs = gapSel[s]; const auto& ord = cad.slabs[s].order; std::set<int> done;
        for (size_t j = 0; j < gs.size(); ++j) if (selG(s, (int)j) && (j == 0 || !selG(s, (int)j - 1))) { const int l = loopOf[ord[j]], r = findRoot(uf, l); if (done.insert(r).second) outer.emplace(r, l); }
      }
      std::vector<std::vector<HalfEdge>> L(loops.size());
      // on which side of the sheet's surface T does the cell on the chosen side of piece p lie? (a rational point of it)
      auto sideOfPiece = [&](int p, int d, int T) {
        const CadPiece& pc = cad.pieces[p]; int sl, j;
        if (pc.curve >= 0) { const int o = parent[p]; sl = arcSlab[o]; j = d > 0 ? arcPos[o] : arcPos[o] - 1; }
        else { sl = d > 0 ? pc.wall - 1 : pc.wall; j = d > 0 ? pc.gapL : pc.gapR; }
        if (sl < 0 || j < 0 || j >= (int)gapSel[sl].size()) internal("no cell beside an edge along a sheet");
        for (int att = 0; att < 24; ++att) {
          Q x, y; cad.gapPoint(sl, j, att, x, y);
          if (pt.hasMask && pt.mask.at(x, y).sign() >= 0) continue;
          if (pt.collapsedBottom && y.sign() <= 0) continue;
          const V3 X = pointAt(pt, x, y);
          const int sd = isPlaneId(T) ? (dot(planes_[T].n, X) - planes_[T].d).sign() : quad_[T - CURVED].at(X).sign();
          if (sd != 0) return sd;
        }
        internal("no side found for an edge along a sheet");
      };
      for (size_t i = 0; i < loops.size(); ++i) for (auto& [p, d] : loops[i]) {
        HalfEdge h = edge(p, d);
        if (h.from == h.to) continue;
        if (sheet_ && !seamKeys_.empty()) { const auto it = seamKeys_.find(keyOfEdge(h)); if (it != seamKeys_.end() && it->second != pt.surf) h.wedge = (signed char)sideOfPiece(p, d, it->second); }
        L[i].push_back(std::move(h));
      }
      for (size_t i = 0; i < loops.size(); ++i) {
        if (findRoot(uf, (int)i) != (int)i) continue;
        MFace f; f.planar = pt.kind == 0; f.outward = sg > 0;
        if (pt.kind == 0) f.pl = sg > 0 ? Plane{planes_[pt.surf].n, planes_[pt.surf].d} : Plane{planes_[pt.surf].n * Q(-1), Q(0) - planes_[pt.surf].d};
        else if (pt.kind == 4) f.tor = pt.surf - TORUS;
        else if (pt.kind == 5) f.patch = pt.surf - NPATCH;
        else if (pt.kind == 1) f.cyl = q; else if (pt.kind == 2) f.sph = q - K_; else f.cone = q - KJ_;
        auto put = [&](size_t j) {
          if (L[j].empty()) return;
          std::vector<HalfEdge> l = L[j];
          if (sg < 0) { std::reverse(l.begin(), l.end()); for (auto& e : l) e = reversedEdge(e); }
          f.loops.push_back(std::move(l));
        };
        auto it = outer.find((int)i);
        if (it == outer.end()) internal("loop not reached by the sample lines");
        put((size_t)it->second);
        for (size_t j = 0; j < loops.size(); ++j) if (findRoot(uf, (int)j) == (int)i && (int)j != it->second) put(j);
        if (f.loops.empty()) internal("a face without boundary in a chart");
        faceOfRoot[(int)i] = (int)M_.faces.size();
        if (sheet_ && rootHasSheet.count((int)i)) for (auto& l : f.loops) for (HalfEdge& e : l) { sheetEdges_.emplace(keyOfEdge(e), pt.surf); if (trim_ == 0) e.wedge = (signed char)(-sg); }  // (the solid lies behind the face)
        M_.faces.push_back(std::move(f));
      }
      // the loops that were set aside go, unchanged, into the face whose cell holds them
      for (const AsideAt& a : asideAt) {
        if (!selG(a.slab, a.gap)) continue;
        int j0 = a.gap; while (j0 > 0 && selG(a.slab, j0 - 1)) --j0;
        const int lb = loopOf[cad.slabs[a.slab].order[j0]];
        if (lb < 0) internal("selected cell without boundary");
        const auto it = faceOfRoot.find(findRoot(uf, lb));
        if (it == faceOfRoot.end()) internal("a loop that was set aside found no face");
        const InFace& inf = F_[a.fi];
        M_.faces[it->second].loops.push_back(copyLoop(inf, inf.loops[a.li], (sg > 0) != (inf.sigma > 0)));
      }
    }
  }
};

}  // namespace detail

// (M5) Faces of m on NURBS patches that lie exactly on a cylinder, a sphere, a cone or a torus of `other` become faces
// on that surface (added to m's own table), and faces that then lie on one surface on both sides of an edge are joined.
// Faces of the two solids that coincide are then faces on one surface with one chart - which the engine knows - instead
// of a patch lying on a surface of the other solid. The edges stay what they are (arcs named by the surfaces through them).
inline MixedSolid withPatchesOnSurfacesOf(const MixedSolid& m, const MixedSolid& other) {
  if (!hasPatchFaces(m) || (other.cyls.empty() && other.sphs.empty() && other.cones.empty() && other.tori.empty())) return m;
  MixedSolid r = m;
  struct Cand { int kind, idx; detail::Tri eq; };  // kind 1 cylinder, 2 sphere, 3 cone, 4 torus (index into other's table)
  std::vector<Cand> cands;
  for (size_t i = 0; i < other.cyls.size(); ++i) cands.push_back({1, (int)i, detail::triOf(quadricOf(other.cyls[i]))});
  for (size_t i = 0; i < other.sphs.size(); ++i) cands.push_back({2, (int)i, detail::triOf(quadricOf(other.sphs[i]))});
  for (size_t i = 0; i < other.cones.size(); ++i) cands.push_back({3, (int)i, detail::triOf(quadricOf(other.cones[i]))});
  for (size_t i = 0; i < other.tori.size(); ++i) cands.push_back({4, (int)i, detail::triOf(other.tori[i])});
  std::map<int, std::pair<int, bool>> onOf;  // per patch: the candidate it lies on (-1: none), and whether the patch's normal is the surface's outward one
  std::map<int, int> mine;                   // candidate -> index in r's own table
  bool changed = false;
  for (MFace& f : r.faces) {
    if (f.patch < 0) continue;
    auto it = onOf.find(f.patch);
    if (it == onOf.end()) {
      const BezierPatch& bp = r.patches[f.patch]; const auto pw = bp.power(); BiPoly N[3], D;
      for (int k = 0; k < 4; ++k) { std::vector<Poly> rows; for (int b = 0; b <= bp.dv; ++b) { std::vector<Q> cs; for (int a = 0; a <= bp.du; ++a) cs.push_back(pw[k][a][b]); rows.push_back(Poly(cs)); } (k < 3 ? N[k] : D) = BiPoly(rows); }
      int hit = -1; bool along = true;
      for (size_t c = 0; c < cands.size() && hit < 0; ++c) if (detail::pullBack(cands[c].eq, N, D).isZero()) hit = (int)c;
      if (hit >= 0) {
        // the patch's normal against the gradient of the surface's equation (which points away from the axis / the centre / the tube), at the patch's middle: exact
        const Q h(BigInt(1), BigInt(2)); Q v[4], vs[4], vt[4];
        for (int k = 0; k < 4; ++k) { v[k] = vs[k] = vt[k] = Q(0); for (int a = bp.du; a >= 0; --a) { Q rr(0), rt(0); for (int b = bp.dv; b >= 0; --b) { rt = rt * h + rr; rr = rr * h + pw[k][a][b]; } vs[k] = vs[k] * h + v[k]; v[k] = v[k] * h + rr; vt[k] = vt[k] * h + rt; } }
        const V3 X(v[0] / v[3], v[1] / v[3], v[2] / v[3]), Xs(vs[0] * v[3] - v[0] * vs[3], vs[1] * v[3] - v[1] * vs[3], vs[2] * v[3] - v[2] * vs[3]), Xt(vt[0] * v[3] - v[0] * vt[3], vt[1] * v[3] - v[1] * vt[3], vt[2] * v[3] - v[2] * vt[3]);
        V3 grad(Q(0), Q(0), Q(0));
        for (const auto& [e, c] : cands[hit].eq.t) for (int k = 0; k < 3; ++k) { if (e[k] == 0) continue; Q term = c * Q((long long)e[k]); for (int j = 0; j < 3; ++j) for (int i = 0; i < e[j] - (j == k ? 1 : 0); ++i) term = term * X[j]; grad[k] = grad[k] + term; }
        const int sg = dot(grad, cross(Xs, Xt)).sign();
        if (sg == 0) hit = -1; else along = sg > 0;
      }
      it = onOf.emplace(f.patch, std::make_pair(hit, along)).first;
    }
    const int hit = it->second.first; if (hit < 0) continue;
    auto mi = mine.find(hit);
    if (mi == mine.end()) {
      const Cand& c = cands[hit]; int idx;
      if (c.kind == 1) { idx = (int)r.cyls.size(); r.cyls.push_back(other.cyls[c.idx]); } else if (c.kind == 2) { idx = (int)r.sphs.size(); r.sphs.push_back(other.sphs[c.idx]); }
      else if (c.kind == 3) { idx = (int)r.cones.size(); r.cones.push_back(other.cones[c.idx]); } else { idx = (int)r.tori.size(); r.tori.push_back(other.tori[c.idx]); }
      mi = mine.emplace(hit, idx).first;
    }
    const int kind = cands[hit].kind; f.outward = f.outward == it->second.second; f.patch = -1;
    if (kind == 1) f.cyl = mi->second; else if (kind == 2) f.sph = mi->second; else if (kind == 3) f.cone = mi->second; else f.tor = mi->second;
    changed = true;
  }
  if (!changed) return m;
  // join the faces that lie on one of these surfaces on both sides of an edge
  auto same = [](const MFace& a, const MFace& b) { return !a.planar && !b.planar && a.patch < 0 && b.patch < 0 && a.cyl == b.cyl && a.sph == b.sph && a.cone == b.cone && a.tor == b.tor && a.outward == b.outward; };
  using Key = std::tuple<int, int, int>;
  struct Ref { int f, l, i; bool fwd; };
  for (bool again = true; again;) {
    again = false;
    std::map<Key, std::vector<Ref>> uses;
    for (size_t f = 0; f < r.faces.size(); ++f) for (size_t l = 0; l < r.faces[f].loops.size(); ++l) for (size_t i = 0; i < r.faces[f].loops[l].size(); ++i) {
      const HalfEdge& e = r.faces[f].loops[l][i]; if (e.kind != EKind::Toric) continue;
      uses[Key{e.conic, std::min(e.from, e.to), std::max(e.from, e.to)}].push_back({(int)f, (int)l, (int)i, e.from < e.to});
    }
    for (auto& [k, u] : uses) {
      if (u.size() != 2 || u[0].fwd == u[1].fwd || !same(r.faces[u[0].f], r.faces[u[1].f])) continue;
      Ref a = u[0], b = u[1];
      auto without = [](const std::vector<HalfEdge>& L, int i) { std::vector<HalfEdge> x(L.begin() + i + 1, L.end()); x.insert(x.end(), L.begin(), L.begin() + i); return x; };
      if (a.f == b.f && a.l == b.l) {
        if (a.i > b.i) std::swap(a, b);
        auto& L = r.faces[a.f].loops[a.l];
        std::vector<HalfEdge> x(L.begin() + a.i + 1, L.begin() + b.i), y(L.begin() + b.i + 1, L.end()); y.insert(y.end(), L.begin(), L.begin() + a.i);
        auto& loops = r.faces[a.f].loops; loops.erase(loops.begin() + a.l);
        if (!x.empty()) loops.push_back(std::move(x));
        if (!y.empty()) loops.push_back(std::move(y));
      } else {
        std::vector<HalfEdge> j = without(r.faces[a.f].loops[a.l], a.i), j2 = without(r.faces[b.f].loops[b.l], b.i);
        j.insert(j.end(), j2.begin(), j2.end());
        r.faces[a.f].loops[a.l] = std::move(j);
        auto& bl = r.faces[b.f].loops; bl.erase(bl.begin() + b.l);
        if (a.f != b.f) { auto& al = r.faces[a.f].loops; al.insert(al.end(), bl.begin(), bl.end()); r.faces.erase(r.faces.begin() + b.f); }
        else if (r.faces[a.f].loops[a.l > b.l ? a.l - 1 : a.l].empty()) { auto& al = r.faces[a.f].loops; al.erase(al.begin() + (a.l > b.l ? a.l - 1 : a.l)); }
      }
      again = true; break;
    }
  }
  for (const MFace& f : r.faces) if (f.loops.empty() && f.sph < 0 && f.tor < 0) return m;  // (a face without boundary that is not a whole sphere or torus: left as it was)
  return r;
}

// The Boolean through the generic engine. Throws NoChart when a surface has no rational chart.
// (for the tests: see GenBooler::boxesForTest. Empty when the pruning is off - operands with NURBS patches.)
inline std::vector<detail::GenBooler::TestBox> faceBoxesForTest(const MixedSolid& A, const MixedSolid& B) { detail::GenBooler g(A, B, Op::Union, true); return g.boxesForTest(); }
inline MixedSolid booleanGenericRun(const MixedSolid& A, const MixedSolid& B, Op op, bool pass, bool* passed);
// Faces far from the other operand are passed through without a chart. Should the result built that way fail
// (an edge named differently by a copied face and a computed one), the Boolean is done once more with every chart.
inline MixedSolid booleanGeneric(const MixedSolid& A0, const MixedSolid& B0, Op op) {
  // (M5) patches that lie on a curved surface of the other solid are read as faces on that surface
  const bool pa = hasPatchFaces(A0), pb = hasPatchFaces(B0);
  const MixedSolid A1 = pa ? withPatchesOnSurfacesOf(A0, B0) : MixedSolid(), B1 = pb ? withPatchesOnSurfacesOf(B0, pa ? A1 : A0) : MixedSolid();
  const MixedSolid& A = pa ? A1 : A0; const MixedSolid& B = pb ? B1 : B0;
  bool passed = false;
  try { return booleanGenericRun(A, B, op, true, &passed); }
  catch (const BoolError& e) { if (!passed || e.stage == "input") throw; if (std::getenv("GEONEL_TIMES")) std::fprintf(stderr, "  [generic] with faces passed through: %s - once more without\n", e.what()); }
  ++g_engine.passRetries;
  return booleanGenericRun(A, B, op, false, nullptr);
}
// boolean(A, B, op1) and boolean(A, B, op2) from one arrangement (GenBooler::runToCells): the same faces as two runs,
// each result checked as a run of its own checks it. False: not made this way (the run failed, or one of the results
// did not pass) - the caller makes them one by one, which also tries again without the short cuts. No patches here.
inline bool booleanGenericPair(const MixedSolid& A, const MixedSolid& B, Op op1, Op op2, MixedSolid& r1, MixedSolid& r2) {
  if (hasPatchFaces(A) || hasPatchFaces(B)) return false;
  try {
    detail::GenBooler b(A, B, op1, true);
    if (!b.runToCells()) return false;
    detail::GenBooler c(b, op2);
    MixedSolid x = b.finishGeneric(); c.takeCells(b);
    MixedSolid y = c.finishGeneric();
    for (MixedSolid* r : {&x, &y}) {
      splitPinchedVertices(*r);
      if (!analyze(*r).closed || !meshSound(*r)) return false;
    }
    r1 = std::move(x); r2 = std::move(y); return true;
  } catch (const std::exception&) { return false; }  // (whatever it was: the one-by-one way meets it again and says so)
}
// Do faces of the solid cross each other, or lie on each other? Exact, by the generic engine (GenBooler::selfMode):
// the arrangement of the solid's surfaces on each of them, as for a Boolean of the solid with itself, and one question
// per cell. A boundary that crosses itself is no solid, and the Boolean does not notice it: it never looks at two
// faces of one operand (an offset whose faces had run into each other came back as a solid until 2026-12-08).
//   Clean     no two faces cross and no two lie on each other. Faces may still touch - in a point, or along a line
//             where neither passes through the other: that is not found, and is not what is asked.
//   Crossing  the boundary crosses itself, or a shell lies the wrong way round inside another, or is inside out
//   Overlap   two faces lie on each other over an area
//   Unknown   not decided: faces on NURBS patches, vertices known only in boxes, an open boundary, a position the
//             engine refuses (`what` says which)
struct SelfCheck { enum Verdict { Clean, Crossing, Overlap, Unknown } verdict = Unknown; std::string what; size_t cells = 0; };
inline SelfCheck selfIntersection(const MixedSolid& m) {
  SelfCheck r;
  if (m.faces.empty()) { r.verdict = SelfCheck::Clean; return r; }
  if (hasPatchFaces(m)) { r.what = "faces on NURBS patches"; return r; }
  if (!analyze(m).closed) { r.what = "the boundary is not closed"; return r; }
  detail::GenBooler::KeepWhere keep;
  try {
    detail::GenBooler b(m, m, Op::Union, true);
    b.selfMode();
    try { b.runGeneric(); } catch (const std::out_of_range& e) { throw BoolError("internal", std::string("a table was asked for an entry it does not hold (generic engine): ") + e.what()); }
    r.cells = b.selfCells();
    if (b.selfFound() == 1) { r.verdict = SelfCheck::Crossing; r.what = "the solid lies on the outer side of one of its faces " + b.selfWhere(); }
    else if (b.selfFound() == 2) { r.verdict = SelfCheck::Overlap; r.what = "two faces lie on each other " + b.selfWhere(); }
    else if (b.selfBlind() > 0) r.what = "cells of a surface without rational points whose faces look both ways";
    else r.verdict = SelfCheck::Clean;
  } catch (const BoolError& e) { r.what = std::string("[") + e.stage + "] " + e.what(); }
  catch (const NoChart& e) { r.what = e.what(); }
  return r;
}
#ifdef GEONEL_SELFX_AUDIT
// The audit of a test run (compile a suite with -DGEONEL_SELFX_AUDIT): every result of boolean() goes through
// selfIntersection (the solids the readers put together do not). A result that is not clean is printed (stderr: "SELFX-AUDIT ..."), and
// the counts are printed when the program ends. GEONEL_SELFX_AUDIT_MAXFACES (environment): solids with more faces are
// counted as skipped (default 400).
namespace detail {
struct SelfxAudit { long long clean = 0, bad = 0, unknown = 0, skipped = 0; double seconds = 0; std::map<std::string, long long> why;
  ~SelfxAudit() { std::fprintf(stderr, "SELFX-AUDIT total: clean %lld, crossing or overlap %lld, not decided %lld, skipped %lld, %.1f s\n", clean, bad, unknown, skipped, seconds); for (const auto& [w, n] : why) std::fprintf(stderr, "SELFX-AUDIT not decided x %lld: %s\n", n, w.c_str()); } };
inline SelfxAudit& selfxAuditCounts() { static SelfxAudit a; return a; }
inline void selfxAudit(const MixedSolid& r, const char* where) {
  static bool inside = false; if (inside || r.faces.empty()) return;
  static const size_t maxFaces = std::getenv("GEONEL_SELFX_AUDIT_MAXFACES") ? (size_t)std::atoll(std::getenv("GEONEL_SELFX_AUDIT_MAXFACES")) : 400;
  SelfxAudit& a = selfxAuditCounts();
  if (r.faces.size() > maxFaces) { ++a.skipped; return; }
  if (hasPatchFaces(r)) { ++a.unknown; ++a.why["faces on NURBS patches"]; return; }
  if (!analyze(r).closed) { ++a.unknown; ++a.why["the boundary is not closed"]; return; }
  inside = true; const auto t0 = std::chrono::steady_clock::now();
  SelfCheck c; try { c = selfIntersection(r); } catch (const std::exception& e) { c.what = std::string("exception: ") + e.what(); }
  const double took = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); a.seconds += took; inside = false;
  if (took > 30) std::fprintf(stderr, "SELFX-AUDIT slow: %.0f s for %zu faces (%zu cylinders, %zu spheres, %zu cones, %zu tori, %zu conics, %zu curves of two cylinders, %zu vertices)\n", took, r.faces.size(), r.cyls.size(), r.sphs.size(), r.cones.size(), r.tori.size(), r.conics.size(), r.quartics.size(), r.verts.size());
  if ((a.clean + a.bad + a.unknown) % 200 == 199) std::fprintf(stderr, "SELFX-AUDIT so far: clean %lld, crossing or overlap %lld, not decided %lld, skipped %lld, %.1f s\n", a.clean, a.bad, a.unknown, a.skipped, a.seconds);
  if (c.verdict == SelfCheck::Clean) { ++a.clean; return; }
  if (c.verdict == SelfCheck::Unknown) { ++a.unknown; std::string w = c.what; for (char& ch : w) if (ch >= '0' && ch <= '9') ch = '#'; ++a.why[w.substr(0, 160)]; return; }
  ++a.bad; std::fprintf(stderr, "SELFX-AUDIT %s: %s, %zu faces, volume %.9g: %s\n", where, c.verdict == SelfCheck::Crossing ? "CROSSING" : "OVERLAP", r.faces.size(), volume(r), c.what.c_str());
}
}  // namespace detail
#endif
namespace detail {
// the border of a sheet gets its auxiliary planes (see sheetIntoSolid)
inline MixedSolid withBorderPlanes(const MixedSolid& sheetIn) {
  MixedSolid sheet = sheetIn;
  using Key = std::tuple<int, int, int, int>;
  std::map<Key, int> uses;
  auto keyOf = [](const HalfEdge& e) { return e.kind == EKind::Line ? Key{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)} : e.kind == EKind::Arc ? Key{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to} : e.kind == EKind::Closed ? Key{2, e.conic, -1, -1} : Key{3, e.kind == EKind::Toric ? -2 - e.conic : e.mid, std::min(e.from, e.to), std::max(e.from, e.to)}; };
  for (const MFace& f : sheet.faces) for (const auto& l : f.loops) for (const auto& e : l) ++uses[keyOf(e)];
  for (const MFace& f : sheet.faces) for (const auto& l : f.loops) for (const auto& e : l) {
    if (uses[keyOf(e)] != 1) continue;
    if (e.kind == EKind::Quartic || e.kind == EKind::Toric) throw BoolError("unsupported", "a sheet that ends along a curve between two curved surfaces");
    if (e.kind != EKind::Line) continue;
    if (!f.planar || !e.hasCarrier) throw BoolError("unsupported", "a sheet that ends along a ruling of a curved face");
    const V3 n = cross(e.ld, f.pl.n);
    sheet.auxPlanes.push_back(Plane{n, dot(n, e.lp)});
  }
  return sheet;
}
}  // namespace detail
// The part of a sheet inside (or outside) a solid, as a sheet. Parts of the sheet that lie in a face of the solid belong
// to neither. The result is open; what can be checked here is checked by the caller (see trimSheet in ops.hpp).
inline MixedSolid sheetTrimmedBySolid(const MixedSolid& sheetIn, const MixedSolid& A, bool inside) {
  ++g_engine.calls;
  const MixedSolid sheet = detail::withBorderPlanes(sheetIn);
  for (int attempt = 0; attempt < 2; ++attempt) {
    detail::GenBooler b(A, sheet, Op::Union, attempt == 0);
    if (attempt) b.noPassThrough();
    b.trimMode(inside);
    try {
      try { return b.runGeneric(); } catch (const std::out_of_range& e) { throw BoolError("internal", std::string("a table was asked for an entry it does not hold (generic engine): ") + e.what()); }
    } catch (const BoolError& e) { if (attempt || e.stage == "input" || e.stage == "unsupported") throw; ++g_engine.passRetries; }
  }
  throw BoolError("internal", "unreachable");
}
// A sheet cut along the lines in which the faces of another sheet cross it. The result is the first sheet with those
// lines as edges; along them its parts carry the side of the other sheet on which they lie (HalfEdge::wedge), so that
// they can be told apart (sheetParts in ops.hpp).
inline MixedSolid sheetCutBySheet(const MixedSolid& AIn, const MixedSolid& BIn) {
  ++g_engine.calls;
  const MixedSolid A = detail::withBorderPlanes(AIn), B = detail::withBorderPlanes(BIn);
  for (int attempt = 0; attempt < 2; ++attempt) {
    detail::GenBooler b(A, B, Op::Union, attempt == 0);
    if (attempt) b.noPassThrough();
    b.sheetSheetMode();
    try {
      try { return b.runGeneric(); } catch (const std::out_of_range& e) { throw BoolError("internal", std::string("a table was asked for an entry it does not hold (generic engine): ") + e.what()); }
    } catch (const BoolError& e) { if (attempt || e.stage == "input" || e.stage == "unsupported") throw; ++g_engine.passRetries; }
  }
  throw BoolError("internal", "unreachable");
}
// A solid with a sheet let into it (see GenBooler::sheetMode). The result is closed: the parts of the sheet inside the
// solid are there twice, back to back.
inline MixedSolid sheetIntoSolid(const MixedSolid& A, const MixedSolid& sheetIn) {
  ++g_engine.calls;
  // The border of the sheet: edges used once. In an arrangement every edge lies where two surfaces of the run meet,
  // and behind a border there is no second face. A straight border gets a plane through it (at a right angle to its
  // face) as an auxiliary plane; an arc of a conic already names its plane and its curved surface.
  const MixedSolid sheet = detail::withBorderPlanes(sheetIn);
  for (int attempt = 0; attempt < 2; ++attempt) {
    detail::GenBooler b(A, sheet, Op::Union, attempt == 0);
    if (attempt) b.noPassThrough();
    b.sheetMode();
    try {
      MixedSolid r;
      try { r = b.runGeneric(); } catch (const std::out_of_range& e) { throw BoolError("internal", std::string("a table was asked for an entry it does not hold (generic engine): ") + e.what()); }
      if (!analyze(r).closed) throw BoolError("verify", "result failed the closedness check (internal error)");
      if (!meshSound(r)) throw BoolError("verify", "the faces of the result do not meet along their edges (internal error)");
      return r;
    } catch (const BoolError& e) { if (attempt || e.stage == "input" || e.stage == "unsupported") throw; ++g_engine.passRetries; }
  }
  throw BoolError("internal", "unreachable");
}
inline MixedSolid booleanGenericRun(const MixedSolid& A, const MixedSolid& B, Op op, bool pass, bool* passed) {
  detail::GenBooler b(A, B, op, pass);  // (the run without short cuts also looks at every pair of surfaces)
  if (!pass) b.noPassThrough();
  struct Note { detail::GenBooler& b; bool* out; ~Note() { if (out) *out = b.passedThrough(); } } note{b, passed};
  MixedSolid r;
  try { r = b.runGeneric(); }
  catch (const std::out_of_range& e) { throw BoolError("internal", std::string("a table was asked for an entry it does not hold (generic engine): ") + e.what()); }
#ifdef GEN_DEBUG
  if (!analyze(r).closed) {
    std::map<std::tuple<int, int, int, int>, int> em;
    for (auto& f : r.faces) for (auto& l : f.loops) for (auto& e : l) {
      if (e.kind == EKind::Line) em[{0, -1, std::min(e.from, e.to), std::max(e.from, e.to)}] += e.from < e.to ? 1 : -1;
      else if (e.kind == EKind::Arc) em[{1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to}] += e.rev ? -1 : 1;
      else if (e.kind == EKind::Quartic) em[{3, e.mid, std::min(e.from, e.to), std::max(e.from, e.to)}] += e.from < e.to ? 1 : -1;
      else if (e.kind == EKind::Toric) em[{4, e.conic, std::min(e.from, e.to), std::max(e.from, e.to)}] += e.from < e.to ? 1 : -1;
    }
    for (auto& [k, c] : em) if (c) { std::fprintf(stderr, "unmatched edge kind=%d id=%d %d-%d (%+d)", std::get<0>(k), std::get<1>(k), std::get<2>(k), std::get<3>(k), c);
      for (int v : {std::get<2>(k), std::get<3>(k)}) std::fprintf(stderr, "  (%.4f %.4f %.4f)", r.verts[v].p[0], r.verts[v].p[1], r.verts[v].p[2]);
      if (std::get<0>(k) == 4) { const auto& ta = r.torics[std::get<1>(k)]; std::fprintf(stderr, " mid %d through:", ta.mid); for (auto& t : ta.through) std::fprintf(stderr, " (%d,%d)", t.kind, t.idx); }
      std::fprintf(stderr, "\n"); }
    for (size_t i = 0; i < r.faces.size(); ++i) { auto& f = r.faces[i]; std::fprintf(stderr, "face %zu planar=%d cyl=%d sph=%d cone=%d out=%d:", i, f.planar, f.cyl, f.sph, f.cone, f.outward); for (auto& l : f.loops) { std::fprintf(stderr, " ["); for (auto& e : l) std::fprintf(stderr, "%d:%d>%d ", (int)e.kind, e.from, e.to); std::fprintf(stderr, "]"); } std::fprintf(stderr, "\n"); }
  }
#endif
  splitPinchedVertices(r);
  if (!analyze(r).closed) throw BoolError("verify", "result failed the closedness check (generic engine, internal error)");
  if (!meshSound(r)) throw BoolError("verify", "the faces of the result do not meet along their edges (generic engine, internal error)");
  return r;
}

}  // namespace geonel::exact
