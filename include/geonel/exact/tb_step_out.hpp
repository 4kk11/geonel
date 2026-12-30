// tb_step_out.hpp — a B-rep of trimmed faces (tb.hpp) as the text of a STEP file (AP214, MANIFOLD_SOLID_BREP of
// ADVANCED_FACEs), and a solid of either kind (tb_any.hpp) that way (docs/DESIGN.md, "STEP への書き出し（tb_step_out.hpp）").
//
// The topology of the file is the solid's own, as it is proved (tbCheck): its faces, its edges - the two halves of a
// tangent edge are ONE edge of the file, shared by the two faces that touch along it -, its vertices - the vertices that
// are one point (TbSolid::same: a corner of four or more surfaces, the end of a tangent edge) are ONE vertex. Nothing
// here decides anything about the solid: what follows is doubles, for the numbers of the file only.
//
//   surfaces  A TbSolid knows a surface only as its rational patches. A flat patch is written as a PLANE (its exact
//             plane). Patches that are a cylinder, a sphere, a cone or a torus within 1e-11 of their size - at 13 x 13
//             points of every patch, with the normal on one side throughout - are written as that surface
//             (step.hpp's recognize finds the candidate; the test here is of the surface that is written). Anything
//             else is written as ONE B_SPLINE_SURFACE_WITH_KNOTS (rational where the weights are not all equal): the
//             patches as they are, laid in their grid, every inner knot with the multiplicity of the degree - the
//             exact rational control points as doubles with 17 digits. Patches that are no grid are refused.
//             A free-form surface that goes on beyond an edge of its faces along one of its iso-lines is written only
//             as far as that edge (the part is cut out of the patches exactly, at the parameter as a double): a
//             surface of a file ends where its face ends, and the kernel's readers take a tangent edge on a
//             free-form surface only along a border of the surface. Only towards a border of the surface that is a
//             curve of its own: not towards a pole, not on a surface that closes (TbStepOptions::trim: not at all).
//   edges     Points of the exact curve of the two surfaces: the proved arcs, made dense, every point brought onto
//             BOTH surfaces by Newton's method with the shortest step (it does not divide by the angle of the two
//             surfaces: also where they all but touch) - at least nine points an edge. Where they lie on a line, a
//             circle or an ellipse within 1e-11 of the size of the solid, that curve is written (LINE, CIRCLE,
//             ELLIPSE). Any other curve - of two curved surfaces, of a plane and a free-form surface - is written as a
//             cubic B_SPLINE_CURVE_WITH_KNOTS through points of the exact curve with the exact curve's tangents there;
//             how far that spline is from the exact curve is MEASURED (three points of every span against the nearest
//             point of the exact arc of that span), every span that is farther off than 1e-9 of the size of the
//             solid is halved until none is, and the largest distance is written into the file as its uncertainty and
//             returned (TbStepReport). A spline farther off than 1e-6 of the size is refused.
//   faces     One ADVANCED_FACE for every REGION of a face: a TbFace is a part of its surface that may be several
//             regions (the cut face of a solid with two legs), a face of a file is one. Which rings of a face bound
//             one region is PROVED, as tbSplitRegions and tbCheck prove it (tb.hpp: faceRings along lines of a flat
//             face, innerRings on a curved one) - not read off the display mesh, as it was until 2026-12-21: the
//             mesh of the wall of a shaft with two windows had an island along one window, that window was written
//             as the one bound of a face of its own, and the file was another solid (a real part, 00000171, less a
//             turned block). Where the parts are not proved, nothing is written. The proof says which rings go
//             together; which ring of a flat region is the outer one is told from its area in the plane (doubles),
//             and a region where not exactly one ring runs counter-clockwise is refused. Every face on a cylinder
//             or a cone is looked at once more as it is written, in the unrolled surface (doubles): rings that do
//             not go round the axis must close in what lies to their left, and on a cylinder the turns of the rings
//             that go round must add to nothing - a hole without its face is refused. The display mesh is asked
//             only where a solid has several shells and a face several regions (which triangles belong to which
//             region; a mesh that does not agree with the proof: refused), and with TbStepOptions::prove = false
//             (as until 2026-12-21). A whole cylinder, sphere or torus has no seam edge - the rings are written as
//             they are, each a bound of its own, as writeStep (step.hpp) does it; a face without edges gets a
//             VERTEX_LOOP.
//   poles     A sphere is the same surface whatever its axis and reference direction. They are taken so that no
//             edge of a face of the sphere comes near a pole or the half circle from pole to pole where the turn
//             starts (see there: Rhino 8 fails to trim some faces that cross it, and gives an open shell and a whole
//             sphere). Where no half circle is free it stays as it was. TbStepOptions::poles = false: as it was.
//   read back tbStepReadBack (at the end): the file read by the kernel's own reader and held against the solid
//             - the number of faces, the volume, points in and out. The writer does not call it (reading costs
//             many times the writing); the tools that write files of results do (tools/tb/tb_pair_out.cpp, TB_BACK).
//   seams     A free-form surface that closes is the same surface wherever it starts. Where a face crosses its start
//             without going round it, the surface is written from another start that no such face crosses (see
//             there: Rhino 8 does not trim a face across the start). TbStepOptions::seam = false: as it is.
//   turns     A torus is the same surface whatever direction its turn starts from (the reference direction of its
//             placement). It is taken through the middle of the widest part of the turn that no face of the torus
//             lies in, so that no face crosses the circle where the turn starts and ends (see there: Rhino 8 cuts
//             a face that crosses it without going round in two at that circle, and fails with some).
//             Where no part is free the direction stays as it was. TbStepOptions::turn = false: as it was.
//   units     The numbers are the solid's own. The unit of length the file states is TbStepOptions::length
//             (millimetres unless told; step.hpp's readStep gives the unit of a file that is read). The accuracy the
//             file states (UNCERTAINTY_MEASURE_WITH_UNIT) is twice the largest distance measured here, one digit.
//   shells    The regions that share edges. One shell: the solid. Several: each shell that looks outward is a
//             MANIFOLD_SOLID_BREP of its own; shells that look inward are the voids of the one outer shell
//             (BREP_WITH_VOIDS; several outer shells with voids are refused, as by writeStep).
//
// Refused (BoolError: "input" for a solid without faces, "unsupported" for the rest), never written wrongly: an empty
// solid; a free-form surface whose patches are no grid; a spline farther from its curve than 1e-6 of the size; a
// face whose regions are not proved; a face on a cylinder or a cone whose bounds do not close it in; a solid that
// looks inward; several outer shells with voids.
// A solid that is not what it says (an edge that is not run once each way by two faces, rings that do not close, the
// halves of a tangent edge that are not one curve or do not name each other) is no file either: BoolError("internal").
// Not checked here: that another system reads the file (the tests: the file is read back by the kernel's own
// readers, its volume is taken from its surfaces and curves alone, and its flat faces are checked to be one region
// each. Rhino 8 is asked from outside: tools/tb/tb_out_rhino.py, docs/DESIGN.md).
#pragma once
#include "tb_any.hpp"
#include "tb_mesh.hpp"
#include <chrono>

namespace geonel::exact {

struct TbStepReport {
  size_t solids = 0, voids = 0;   // MANIFOLD_SOLID_BREPs (or the one BREP_WITH_VOIDS) and the voids of it
  size_t faces = 0, tbFaces = 0;  // ADVANCED_FACEs written; faces of the solid (fewer where a face is several regions)
  size_t splitFaces = 0;          // faces of the solid written as more than one ADVANCED_FACE
  size_t edges = 0, vertices = 0; // EDGE_CURVEs (a tangent edge: one) and VERTEX_POINTs (closed edges get one each)
  size_t surfaces[6] = {0, 0, 0, 0, 0, 0};  // PLANE, CYLINDRICAL_, SPHERICAL_, CONICAL_, TOROIDAL_SURFACE, B_SPLINE_SURFACE
  size_t curves[4] = {0, 0, 0, 0};          // LINE, CIRCLE, ELLIPSE, B_SPLINE_CURVE
  size_t splineSpans = 0;         // the spans of all B_SPLINE_CURVEs
  double lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0};  // the box that `size` is the diagonal of
  double size = 0;                // the diagonal of the box of the solid's edge points (and of its curved surfaces' control points where it has no edges)
  double splineError = 0;         // measured: the largest distance of a written spline from the exact curve
  double conicError = 0;          // measured: the largest distance of a point of an exact curve from the LINE, CIRCLE or ELLIPSE written for it
  double surfaceError = 0;        // measured: the largest distance of a point of the patches from the cylinder, sphere, cone or torus written for them
  double vertexError = 0;         // the largest distance of an end of an edge's exact curve from the vertex point written
  bool meshed = false;            // the display mesh was needed (a face with several rings, or several shells)
  double pairError = 0;           // the most that the two surfaces of an edge stay apart at a point taken for the edge (doubles)
  double uncertainty = 0;         // the accuracy the file states (UNCERTAINTY_MEASURE_WITH_UNIT), in its unit of length
  size_t trimmedSides = 0;        // directions of free-form surfaces written only as far as an edge along an iso-line
  size_t movedSeams = 0;          // free-form surfaces that close, written from another start: a face crossed the start without going round
  size_t turned = 0;              // tori written with the start of their turn (the reference direction) in the widest part that no face of them lies in
  size_t aimed = 0;               // spheres written with another axis and reference direction: a face crossed the half circle from pole to pole, or held a pole
  size_t poleFaces = 0;           // spheres on which no half circle from pole to pole is free of their faces' edges (left as they were)
  size_t seamFaces = 0;           // faces that cross the start of a closing free-form surface without going round it, where no other start is free of them (Rhino 8 does not trim such a face)
};
struct TbStepOptions {
  double fit = 1e-11;         // a curve is a line, circle or ellipse, a surface a cylinder, sphere, cone or torus: within this part of the size
  double spline = 1e-9;       // the spline of an edge: made denser until it is within this part of the size of the solid
  double splineMost = 1e-6;   // ... and refused when it stays farther off than this
  bool analytic = true;       // false: every curved surface as a B-spline surface
  bool regions = true;        // false: one ADVANCED_FACE per face of the solid, whatever its regions (the kernel's own readers take that; another system may not)
  int meshN = 8;              // the display mesh the regions are told from: parts per side of a patch
  bool trim = true;           // false: a free-form surface is written whole, also where it goes on beyond an edge along one of its iso-lines
  StepLength length;          // the unit of length the file is to state (the numbers are the solid's own, whatever the unit: millimetres unless told - give the unit of the file the solid was read from, LooseBrep::length)
  bool seam = true;           // false: a free-form surface that closes is written from its first patch, also where a face crosses that start without going round
  bool turn = true;           // false: the turn of a torus starts at a direction that depends on its axis alone, also where a face crosses that start without going round
  bool poles = true;          // false: every sphere with its axis along z and its reference direction along x, also where a face crosses the half circle from pole to pole
  bool prove = true;          // false: which rings of a face bound one connected part of it is told from doubles (a flat face in its plane, any other from the display mesh), as until 2026-12-21 - that wrote a WRONG file where the mesh was not the face (for the tests, and to measure)
};

namespace tbout_detail {
using namespace tb_detail;
typedef std::array<double, 3> D3;
inline BoolError noWrite(const std::string& m) { return BoolError("unsupported", "trimmed B-rep, STEP out: " + m); }
inline D3 operator+(const D3& a, const D3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline D3 operator-(const D3& a, const D3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline D3 operator*(const D3& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
inline double dotD(const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline D3 crossD(const D3& a, const D3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
inline double lenD(const D3& a) { return std::sqrt(dotD(a, a)); }
inline D3 unitD(const D3& a) { const double l = lenD(a); return l > 0 ? a * (1 / l) : a; }
inline D3 anyPerpD(const D3& z) { int s = 0; for (int k = 1; k < 3; ++k) if (std::fabs(z[(size_t)k]) < std::fabs(z[(size_t)s])) s = k; D3 e{{0, 0, 0}}; e[(size_t)s] = 1; return unitD(crossD(z, e)); }

// ---- an edge as points of its exact curve: the knots (with the curve's unit tangent in each) and the spans between
struct Span { PairD pq; std::array<double, 4> y0, y1; int pa = 0, pb = 0; };  // pa, pb: the patches of the edge's two surfaces
struct Samples { std::vector<D3> P, Tg; std::vector<Span> spans; double gap = 0; };  // gap: the most that the two surfaces are apart at a point of the edge
// A point of the curve of two patches, made exact in doubles: the parameters (u, v, s, t) are moved by the shortest
// step that brings the two points X(u, v) and Y(s, t) together (three equations, four unknowns), a few times. Where
// the surfaces all but touch along the curve this still goes to the curve (the step is the least one; nothing is
// divided by the angle of the surfaces). Returns how far apart the two points stay.
inline double polish(const PairD& pq, std::array<double, 4>& y) {
  double gap = 1e300;
  for (int it = 0; it < 8; ++it) {
    double X[3], Xu[3], Xv[3], Y[3], Ys[3], Yt[3]; pq.P->eval(y[0], y[1], X, Xu, Xv); pq.Q_->eval(y[2], y[3], Y, Ys, Yt);
    const double r[3] = {X[0] - Y[0], X[1] - Y[1], X[2] - Y[2]}; const double g = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    if (!(g < gap)) break;
    gap = g; if (g == 0) break;
    const double* J[4] = {Xu, Xv, Ys, Yt}; const double sg[4] = {1, 1, -1, -1};
    double A[3][4]; double tr = 0;
    for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) { A[i][j] = 0; for (int c = 0; c < 4; ++c) A[i][j] += J[c][i] * J[c][j]; } tr += A[i][i]; A[i][3] = -r[i]; }
    for (int i = 0; i < 3; ++i) A[i][i] += 1e-24 * tr;  // (where the surfaces touch the three equations are two)
    bool ok = true;
    for (int c = 0; c < 3 && ok; ++c) { int pv = c; for (int i = c + 1; i < 3; ++i) if (std::fabs(A[i][c]) > std::fabs(A[pv][c])) pv = i;
      if (!(std::fabs(A[pv][c]) > 0)) { ok = false; break; }
      if (pv != c) for (int j = 0; j < 4; ++j) std::swap(A[pv][j], A[c][j]);
      for (int i = 0; i < 3; ++i) if (i != c) { const double f = A[i][c] / A[c][c]; for (int j = c; j < 4; ++j) A[i][j] -= f * A[c][j]; } }
    if (!ok) break;
    const double w[3] = {A[0][3] / A[0][0], A[1][3] / A[1][1], A[2][3] / A[2][2]};
    std::array<double, 4> z = y; bool fin = true;
    for (int c = 0; c < 4; ++c) { z[(size_t)c] += sg[c] * (J[c][0] * w[0] + J[c][1] * w[1] + J[c][2] * w[2]); if (!std::isfinite(z[(size_t)c]) || std::fabs(z[(size_t)c] - y[(size_t)c]) > 0.1) fin = false; }
    if (!fin) break;
    double X2[3], Y2[3]; pq.P->eval(z[0], z[1], X2); pq.Q_->eval(z[2], z[3], Y2);
    const double g2 = std::sqrt((X2[0] - Y2[0]) * (X2[0] - Y2[0]) + (X2[1] - Y2[1]) * (X2[1] - Y2[1]) + (X2[2] - Y2[2]) * (X2[2] - Y2[2]));
    if (!(g2 < g)) break;
    y = z; gap = g2;
  }
  return gap;
}
inline Samples sampleEdge(Ctx& C, const TbEdge& e, double h) {
  Samples S; const TbPair& pr = C.pair(e.si, e.sj);
  auto knot = [&](const PairD& pq, const std::array<double, 4>& y) {
    double X[3], Xu[3], Xv[3], T4[4]; pq.P->eval(y[0], y[1], X, Xu, Xv); tangentD(pq, y, T4);
    { double Y[3]; pq.Q_->eval(y[2], y[3], Y); S.gap = std::max(S.gap, lenD(D3{X[0] - Y[0], X[1] - Y[1], X[2] - Y[2]})); }
    S.P.push_back({X[0], X[1], X[2]}); S.Tg.push_back(unitD(D3{Xu[0] * T4[0] + Xv[0] * T4[1], Xu[1] * T4[0] + Xv[1] * T4[1], Xu[2] * T4[0] + Xv[2] * T4[1]}));
  };
  for (size_t s = 0; s < e.steps.size(); ++s) {
    const TbStep& st = e.steps[s]; const PairD pq{&C.D(e.si, pr.pa[(size_t)st.a]), &C.D(e.sj, pr.pb[(size_t)st.b])};
    std::vector<std::array<double, 4>> ys = dense(pq, arcSamples(C.PI(e.si, e.sj, st.a, st.b), C.A(e.si, e.sj, st.a, st.b), st.n0, st.n1), h);
    for (std::array<double, 4>& y : ys) polish(pq, y);
    for (size_t j = 0; j + 1 < ys.size(); ++j) {
      bool moved = false; for (size_t c = 0; c < 4; ++c) if (ys[j][c] != ys[j + 1][c]) moved = true;
      if (!moved) continue;
      knot(pq, ys[j]); S.spans.push_back(Span{pq, ys[j], ys[j + 1], pr.pa[(size_t)st.a], pr.pb[(size_t)st.b]});
    }
    if (s + 1 == e.steps.size() && !ys.empty()) knot(pq, ys.back());
  }
  if (S.spans.empty() || S.P.size() != S.spans.size() + 1) throw BoolError("internal", "trimmed B-rep, STEP out: an edge without points");
  // (the tangents along the way the points run; where the two surfaces all but touch: the chord)
  const size_t n = S.P.size();
  for (size_t i = 0; i < n; ++i) {
    const D3 ch = unitD(S.P[std::min(n - 1, i + 1)] - S.P[i > 0 ? i - 1 : 0]);
    if (!(lenD(S.Tg[i]) > 0.5) || !std::isfinite(S.Tg[i][0])) S.Tg[i] = ch; else if (dotD(S.Tg[i], ch) < 0) S.Tg[i] = S.Tg[i] * -1.0;
  }
  return S;
}
// every span in two (an edge that is short in the parameters of its patches comes with two points only: no curve can be told from two points)
inline void halveAll(Samples& S) {
  Samples N; N.gap = S.gap;
  for (size_t i = 0; i < S.spans.size(); ++i) {
    N.P.push_back(S.P[i]); N.Tg.push_back(S.Tg[i]); const Span& sp = S.spans[i]; std::array<double, 4> ym{};
    int fix = 0; for (int c = 1; c < 4; ++c) if (std::fabs(sp.y1[(size_t)c] - sp.y0[(size_t)c]) > std::fabs(sp.y1[(size_t)fix] - sp.y0[(size_t)fix])) fix = c;
    for (size_t c = 0; c < 4; ++c) ym[c] = 0.5 * (sp.y0[c] + sp.y1[c]);
    newton(sp.pq, ym, fix); const double g = polish(sp.pq, ym);
    if (ym == sp.y0 || ym == sp.y1) { N.spans.push_back(sp); continue; }
    double X[3], Xu[3], Xv[3], T4[4]; sp.pq.P->eval(ym[0], ym[1], X, Xu, Xv); tangentD(sp.pq, ym, T4); N.gap = std::max(N.gap, g);
    D3 tg = unitD(D3{Xu[0] * T4[0] + Xv[0] * T4[1], Xu[1] * T4[0] + Xv[1] * T4[1], Xu[2] * T4[0] + Xv[2] * T4[1]}); const D3 ch = unitD(S.P[i + 1] - S.P[i]);
    if (!(lenD(tg) > 0.5) || !std::isfinite(tg[0])) tg = ch; else if (dotD(tg, ch) < 0) tg = tg * -1.0;
    Span a2 = sp, b2 = sp; a2.y1 = ym; b2.y0 = ym; N.spans.push_back(a2); N.P.push_back(D3{X[0], X[1], X[2]}); N.Tg.push_back(tg); N.spans.push_back(b2);
  }
  N.P.push_back(S.P.back()); N.Tg.push_back(S.Tg.back()); S = std::move(N);
}
// the cubic of one span: from P0 to P1 with the unit tangents T0 and T1 (control points P0, c1, c2, P1)
inline void spanControls(const D3& P0, const D3& T0, const D3& P1, const D3& T1, D3& c1, D3& c2) { const double L = lenD(P1 - P0) / 3; c1 = P0 + T0 * L; c2 = P1 - T1 * L; }
inline D3 cubicAt(const D3& a, const D3& b, const D3& c, const D3& d, double t) { const double s = 1 - t; return a * (s * s * s) + b * (3 * s * s * t) + c * (3 * s * t * t) + d * (t * t * t); }
// how far the spline of span i is from the exact curve: at three points of the span, the distance to the nearest
// point of the exact arc of that span (a search along the arc; every point of it by Newton's method)
inline double spanError(const Samples& S, size_t i) {
  const Span& sp = S.spans[i]; D3 c1, c2; spanControls(S.P[i], S.Tg[i], S.P[i + 1], S.Tg[i + 1], c1, c2); double worst = 0;
  int fix = 0; for (int c = 1; c < 4; ++c) if (std::fabs(sp.y1[(size_t)c] - sp.y0[(size_t)c]) > std::fabs(sp.y1[(size_t)fix] - sp.y0[(size_t)fix])) fix = c;
  for (double t : {0.25, 0.5, 0.75}) {
    const D3 g = cubicAt(S.P[i], c1, c2, S.P[i + 1], t);
    auto dist = [&](double s) { std::array<double, 4> y; for (size_t c = 0; c < 4; ++c) y[c] = sp.y0[c] + (sp.y1[c] - sp.y0[c]) * s; newton(sp.pq, y, fix); polish(sp.pq, y); double X[3]; sp.pq.P->eval(y[0], y[1], X); return lenD(D3{X[0] - g[0], X[1] - g[1], X[2] - g[2]}); };
    double a = 0, b = 1; for (int it = 0; it < 40; ++it) { const double m1 = a + (b - a) / 3, m2 = b - (b - a) / 3; if (dist(m1) < dist(m2)) b = m2; else a = m1; }
    worst = std::max(worst, dist(0.5 * (a + b)));
  }
  return worst;
}
// The spans whose spline is farther than `target` from the exact curve are halved (a new point of the exact curve in
// the middle of the span, with the curve's tangent there) until none is left, or `most` spans. Returns the largest
// distance that is left - measured, of every span.
inline double refineSpline(Samples& S, double target, size_t most = 20000) {
  std::vector<double> err(S.spans.size()); for (size_t i = 0; i < err.size(); ++i) err[i] = spanError(S, i);
  for (int round = 0; round < 16; ++round) {
    Samples N; std::vector<double> ne; bool any = false;
    for (size_t i = 0; i < S.spans.size(); ++i) {
      N.P.push_back(S.P[i]); N.Tg.push_back(S.Tg[i]); const Span& sp = S.spans[i];
      bool split = err[i] > target && S.spans.size() + N.spans.size() < most; std::array<double, 4> ym{};
      if (split) { int fix = 0; for (int c = 1; c < 4; ++c) if (std::fabs(sp.y1[(size_t)c] - sp.y0[(size_t)c]) > std::fabs(sp.y1[(size_t)fix] - sp.y0[(size_t)fix])) fix = c;
        for (size_t c = 0; c < 4; ++c) ym[c] = 0.5 * (sp.y0[c] + sp.y1[c]); newton(sp.pq, ym, fix); polish(sp.pq, ym); if (ym == sp.y0 || ym == sp.y1) split = false; }
      if (!split) { N.spans.push_back(sp); ne.push_back(err[i]); continue; }
      double X[3], Xu[3], Xv[3], T4[4]; sp.pq.P->eval(ym[0], ym[1], X, Xu, Xv); tangentD(sp.pq, ym, T4);
      D3 tg = unitD(D3{Xu[0] * T4[0] + Xv[0] * T4[1], Xu[1] * T4[0] + Xv[1] * T4[1], Xu[2] * T4[0] + Xv[2] * T4[1]}); const D3 ch = unitD(S.P[i + 1] - S.P[i]);
      if (!(lenD(tg) > 0.5) || !std::isfinite(tg[0])) tg = ch; else if (dotD(tg, ch) < 0) tg = tg * -1.0;
      Span a = sp, b = sp; a.y1 = ym; b.y0 = ym; N.spans.push_back(a); ne.push_back(-1); N.P.push_back(D3{X[0], X[1], X[2]}); N.Tg.push_back(tg); N.spans.push_back(b); ne.push_back(-1); any = true;
    }
    N.P.push_back(S.P.back()); N.Tg.push_back(S.Tg.back());
    if (!any) break;
    S = std::move(N); err = std::move(ne); for (size_t i = 0; i < err.size(); ++i) if (err[i] < 0) err[i] = spanError(S, i);
  }
  double worst = 0; for (double e : err) worst = std::max(worst, e); return worst;
}

// ---- the line, circle or ellipse that points lie on (doubles; least squares, then the distance of every point)
struct CurveFit { int kind = -1; D3 o{{0, 0, 0}}, n{{0, 0, 1}}, x{{1, 0, 0}}; double ra = 0, rb = 0, dev = 0; };  // 0 line (o, direction x), 1 circle, 2 ellipse (centre o, axis n, first half axis along x: ra >= rb)
inline bool fitLine(const std::vector<D3>& P, double eps, CurveFit& F) {
  const D3 d = P.back() - P.front(); const double l = lenD(d); if (!(l > 0)) return false;
  const D3 u = d * (1 / l); double dev = 0;
  for (const D3& p : P) { const D3 w = p - P.front(); dev = std::max(dev, lenD(w - u * dotD(w, u))); }
  if (!(dev <= eps)) return false;
  F.kind = 0; F.o = P.front(); F.x = u; F.dev = dev; return true;
}
inline bool fitConic(const std::vector<D3>& P, double eps, CurveFit& F) {
  const size_t M = P.size(); if (M < 6) return false;
  D3 m{{0, 0, 0}}; for (const D3& p : P) m = m + p * (1.0 / (double)M);
  double L = 0; for (const D3& p : P) L = std::max(L, lenD(p - m)); if (!(L > 0)) return false;
  double A[4][4] = {{0}}, V[4][4], ev[4];
  for (const D3& p : P) { const D3 w = (p - m) * (1 / L); for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[i][j] += w[(size_t)i] * w[(size_t)j] / (double)M; }
  step_detail::jacobi(3, A, V, ev);
  if (!(ev[1] > 1e-12 * ev[2])) return false;  // (points on one line)
  D3 n{{V[0][0], V[1][0], V[2][0]}}, e1 = unitD(D3{V[0][2], V[1][2], V[2][2]}); n = unitD(n); const D3 e2 = crossD(n, e1);
  double off = 0; std::vector<std::array<double, 2>> q(M);
  for (size_t i = 0; i < M; ++i) { const D3 w = P[i] - m; off = std::max(off, std::fabs(dotD(w, n))); q[i] = {dotD(w, e1) / L, dotD(w, e2) / L}; }
  if (!(off <= eps)) return false;
  // the way round: the axis so that the points run counter-clockwise about it
  auto turned = [&](const D3& c, D3 ax) { D3 w{{0, 0, 0}}; for (size_t i = 0; i + 1 < M; ++i) w = w + crossD(P[i] - c, P[i + 1] - c); return dotD(w, ax) < 0 ? ax * -1.0 : ax; };
  { // a circle: x^2 + y^2 = 2 cx x + 2 cy y + k
    std::vector<double> G(9, 0), b(3, 0), s;
    for (const auto& p : q) { const double row[3] = {2 * p[0], 2 * p[1], 1}, z = p[0] * p[0] + p[1] * p[1]; for (int i = 0; i < 3; ++i) { b[(size_t)i] += row[i] * z; for (int j = 0; j < 3; ++j) G[(size_t)i * 3 + j] += row[i] * row[j]; } }
    if (step_detail::solveV(3, G, b, s)) {
      const double rr = s[2] + s[0] * s[0] + s[1] * s[1];
      if (rr > 0) { const double r = std::sqrt(rr); double dev = 0; for (const auto& p : q) dev = std::max(dev, std::fabs(std::hypot(p[0] - s[0], p[1] - s[1]) - r));
        if (std::hypot(dev * L, off) <= eps && r * L < 1e6 * L) { F.kind = 1; F.o = m + e1 * (s[0] * L) + e2 * (s[1] * L); F.n = turned(F.o, n); F.x = unitD(P.front() - F.o); F.x = unitD(F.x - F.n * dotD(F.x, F.n)); F.ra = F.rb = r * L; F.dev = std::hypot(dev * L, off); return true; } }
    }
  }
  { // an ellipse: the conic through the points
    std::vector<double> G(36, 0), W, gw;
    for (const auto& p : q) { const double row[6] = {p[0] * p[0], p[0] * p[1], p[1] * p[1], p[0], p[1], 1}; for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) G[(size_t)i * 6 + j] += row[i] * row[j] / (double)M; }
    step_detail::jacobiV(6, G, W, gw);
    const double a = W[0], b = W[6], c = W[12], d = W[18], e = W[24], f = W[30];
    const double disc = 4 * a * c - b * b; if (!(disc > 1e-14 * (a * a + b * b + c * c))) return false;
    const double x0 = (b * e - 2 * c * d) / disc, y0 = (b * d - 2 * a * e) / disc, f0 = a * x0 * x0 + b * x0 * y0 + c * y0 * y0 + d * x0 + e * y0 + f;
    const double tr = a + c, df = std::sqrt((a - c) * (a - c) + b * b), l1 = 0.5 * (tr - df), l2 = 0.5 * (tr + df);  // (eigenvalues of [[a, b/2], [b/2, c]]; the same sign)
    if (!(-f0 / l1 > 0) || !(-f0 / l2 > 0)) return false;
    double r1 = std::sqrt(-f0 / l1), r2 = std::sqrt(-f0 / l2);  // (half axes along the eigenvectors of l1 and l2)
    double th = 0.5 * std::atan2(b, a - c);  // (the eigenvector of the larger eigenvalue l2 is (cos th, sin th))
    D3 d2 = e1 * std::cos(th) + e2 * std::sin(th), d1 = crossD(n, d2) * -1.0;  // d1: the eigenvector of l1
    D3 major = d1, minor = d2; double ra = r1, rb = r2; if (std::fabs(l1) > std::fabs(l2)) { std::swap(major, minor); std::swap(ra, rb); }
    const D3 o = m + e1 * (x0 * L) + e2 * (y0 * L); ra *= L; rb *= L;
    if (!(rb > 0) || !(ra < 1e6 * L) || !(rb > 1e-6 * ra)) return false;
    double dev = 0;
    for (const D3& p : P) { const D3 w = p - o; const double X = dotD(w, major), Y = dotD(w, minor), t = std::atan2(Y / rb, X / ra); dev = std::max(dev, std::hypot(X - ra * std::cos(t), Y - rb * std::sin(t))); }
    if (!(std::hypot(dev, off) <= eps)) return false;
    F.kind = 2; F.o = o; F.n = turned(o, n); F.x = major; F.ra = ra; F.rb = rb; F.dev = std::hypot(dev, off); return true;
  }
}

// is the point g inside the polygon O? (doubles; the crossings of a ray)
inline bool flatInside(const std::vector<std::array<double, 2>>& O, const std::array<double, 2>& g) {
  bool in = false; for (size_t i = 0, j = O.size() - 1; i < O.size(); j = i++) if ((O[i][1] > g[1]) != (O[j][1] > g[1]) && g[0] < (O[j][0] - O[i][0]) * (g[1] - O[i][1]) / (O[j][1] - O[i][1]) + O[i][0]) in = !in;
  return in;
}

// ---- a surface of the solid as a surface of a file
// kind 0 to 4: ls holds the plane, cylinder, sphere, cone or torus (flip: the patches' normal X_u x X_v is against the
// normal that kind has in a file). 5: one B-spline surface - the patches in their grid.
struct OutSurface { int kind = -1; LooseSurface ls; bool flip = false; double dev = 0;
  int nu = 0, nv = 0; std::vector<int> grid; std::vector<Q> scale;  // grid[i * nv + j]: the patch; scale: the factor of its homogeneous points
  double range[2][2] = {{0, 0}, {0, 0}};  // the part of the grid that is written: [range[0][0], range[0][1]] x [range[1][0], range[1][1]] of [0, nu] x [0, nv] - or, of a surface that closes, [s, s + nu]: once round from s
  bool hasRef = false; D3 ref{{1, 0, 0}};  // (a torus, a sphere) the reference direction of its placement, where it is chosen (else: anyPerpD of its axis; a sphere: x)
  D3 axis{{0, 0, 1}};  // (a sphere) the axis of its placement, where it is chosen
  Q wrap[2] = {Q(1), Q(1)}; };  // the factor of the homogeneous points of the first patches against the last ones, where the surface closes and is written from another start
inline D3 naturalNormal(const LooseSurface& S, const D3& p) {
  const D3 a = unitD(D3{S.a[0], S.a[1], S.a[2]}), w = p - D3{S.o[0], S.o[1], S.o[2]};
  if (S.kind == 0) return a;
  if (S.kind == 2) return unitD(w);
  const double h = dotD(w, a); const D3 rad = unitD(w - a * h);
  if (S.kind == 1) return rad;
  if (S.kind == 3) return rad * std::cos(S.ang) - a * std::sin(S.ang);
  return unitD(w - rad * S.r);
}
// n x n points of every patch with the unit normal X_u x X_v there (has: false at a pole, or on a side of a patch that
// is one point - a derivative that is nothing but rounding)
struct SurfPoint { D3 p, n; bool has; };
inline std::vector<SurfPoint> surfacePoints(const std::vector<PatchD>& pd, int n) {
  struct Raw { D3 p, xu, xv; }; std::vector<Raw> raw; double mu = 0, mv = 0;
  for (const PatchD& D : pd) for (int i = 0; i <= n; ++i) for (int j = 0; j <= n; ++j) { double X[3], Xu[3], Xv[3]; D.eval((double)i / n, (double)j / n, X, Xu, Xv); Raw r{{{X[0], X[1], X[2]}}, {{Xu[0], Xu[1], Xu[2]}}, {{Xv[0], Xv[1], Xv[2]}}}; mu = std::max(mu, lenD(r.xu)); mv = std::max(mv, lenD(r.xv)); raw.push_back(r); }
  std::vector<SurfPoint> out; out.reserve(raw.size());
  for (const Raw& r : raw) { const D3 N = crossD(r.xu, r.xv); const double l = lenD(N), lu = lenD(r.xu), lv = lenD(r.xv);
    const bool has = lu > 1e-6 * mu && lv > 1e-6 * mv && l > 1e-6 * lu * lv && std::isfinite(l); out.push_back(SurfPoint{r.p, has ? N * (1 / l) : N, has}); }
  return out;
}
// Is the surface of these patches the candidate `ls` (a cylinder, sphere, cone or torus) within eps? At 13 x 13 points
// of every patch: the distance, and the normal on one side of the candidate's throughout.
inline bool isThatSurface(const std::vector<PatchD>& pd, const LooseSurface& ls, double eps, bool& flip, double& dev) {
  int side = 0; dev = 0;
  for (const SurfPoint& sp : surfacePoints(pd, 12)) {
    const D3& p = sp.p; const double d = looseSurfaceDistance(ls, p.data()); if (!(d <= eps)) return false; dev = std::max(dev, d);
    if (ls.kind == 3) { const D3 a = unitD(D3{ls.a[0], ls.a[1], ls.a[2]}); const double h = dotD(p - D3{ls.o[0], ls.o[1], ls.o[2]}, a); if (!(ls.r + h * std::tan(ls.ang) > -eps)) return false; }  // (the other nappe)
    if (!sp.has) continue;
    const double c = dotD(sp.n, naturalNormal(ls, p)); if (!(std::fabs(c) > 0.999999)) return false;
    const int s = c > 0 ? 1 : -1; if (side == 0) side = s; else if (side != s) return false;
  }
  if (side == 0) return false;
  flip = side < 0; return true;
}
// The patches of a surface as one grid: patch (i, j) has patch (i + 1, j) across its side u = 1 and (i, j + 1) across
// v = 1, each with the same parameters along the common side. Empty `why`: done.
inline void gridOf(const std::vector<BezierPatch>& S, const std::vector<std::array<SideMate, 4>>& M, OutSurface& O, std::string& why) {
  const int n = (int)S.size(); why.clear();
  for (const BezierPatch& b : S) if (b.du != S[0].du || b.dv != S[0].dv) { why = "patches of different degrees"; return; }
  // (side 0: v = 0, 1: u = 1, 2: v = 1, 3: u = 0, each run counter-clockwise: two patches of a grid run their common side in opposite directions)
  auto across = [&](int p, int k) { const SideMate& m = M[(size_t)p][(size_t)k]; return (m.patch >= 0 && m.side == (k + 2) % 4 && !m.same) ? m.patch : -1; };
  auto mated = [&](int p, int k) { return M[(size_t)p][(size_t)k].patch >= 0; };
  int p0 = 0;
  for (int g = 0; g < n; ++g) { const int q = across(p0, 3); if (q < 0 || q == 0) break; p0 = q; }
  { const int start = p0; for (int g = 0; g < n; ++g) { const int q = across(p0, 0); if (q < 0 || q == start) break; p0 = q; } }
  std::vector<int> row0; { int p = p0; for (int g = 0; g <= n; ++g) { row0.push_back(p); const int q = across(p, 1); if (q < 0 || q == p0) break; p = q; } }
  std::vector<std::vector<int>> cols;
  for (int p : row0) { std::vector<int> col; int q = p; for (int g = 0; g <= n; ++g) { col.push_back(q); const int r = across(q, 2); if (r < 0 || r == p) break; q = r; } cols.push_back(col); }
  O.nu = (int)cols.size(); O.nv = (int)cols[0].size();
  for (const auto& c : cols) if ((int)c.size() != O.nv) { why = "the patches are no grid (columns of different lengths)"; return; }
  if (O.nu * O.nv != n) { why = "the patches are no grid (" + std::to_string(n) + " patches, " + std::to_string(O.nu) + " x " + std::to_string(O.nv) + " reached)"; return; }
  O.grid.assign((size_t)n, -1); std::vector<char> seen((size_t)n, 0);
  for (int i = 0; i < O.nu; ++i) for (int j = 0; j < O.nv; ++j) { const int p = cols[(size_t)i][(size_t)j]; if (seen[(size_t)p]) { why = "the patches are no grid (a patch reached twice)"; return; } seen[(size_t)p] = 1; O.grid[(size_t)i * O.nv + j] = p; }
  auto at = [&](int i, int j) { return O.grid[(size_t)i * O.nv + j]; };
  for (int i = 0; i < O.nu; ++i) for (int j = 0; j < O.nv; ++j) {
    if (i + 1 < O.nu && across(at(i, j), 1) != at(i + 1, j)) { why = "the patches are no grid (rows that do not fit)"; return; }
    if (j + 1 < O.nv && across(at(i, j), 2) != at(i, j + 1)) { why = "the patches are no grid (columns that do not fit)"; return; }
    // (a side with a patch across it that is not its neighbour in the grid - other than where the surface closes up)
    if (mated(at(i, j), 1) && i + 1 < O.nu && across(at(i, j), 1) < 0) { why = "the patches are no grid (two patches that do not run their common side the same way)"; return; }
    if (mated(at(i, j), 2) && j + 1 < O.nv && across(at(i, j), 2) < 0) { why = "the patches are no grid (two patches that do not run their common side the same way)"; return; }
  }
  // the homogeneous points of neighbours agree up to one factor per patch: carried along the first row, then up every column
  O.scale.assign((size_t)n, Q(1)); const int du = S[0].du, dv = S[0].dv;
  for (int i = 0; i < O.nu; ++i) for (int j = 0; j < O.nv; ++j) {
    if (i == 0 && j == 0) continue;
    const int p = at(i, j), q = j > 0 ? at(i, j - 1) : at(i - 1, j);
    const H4& mine = S[(size_t)p].at(0, 0); const H4& theirs = j > 0 ? S[(size_t)q].at(0, dv) : S[(size_t)q].at(du, 0);
    if (mine[3].sign() <= 0 || theirs[3].sign() <= 0) { why = "a weight that is not positive"; return; }
    O.scale[(size_t)p] = O.scale[(size_t)q] * theirs[3] / mine[3];
  }
  auto same = [&](int p, const H4& a, int q, const H4& b) { for (int c = 0; c < 4; ++c) if (a[c] * O.scale[(size_t)p] != b[c] * O.scale[(size_t)q]) return false; return true; };
  for (int i = 0; i < O.nu; ++i) for (int j = 0; j < O.nv; ++j) {
    const int p = at(i, j);
    if (i + 1 < O.nu) for (int b = 0; b <= dv; ++b) if (!same(p, S[(size_t)p].at(du, b), at(i + 1, j), S[(size_t)at(i + 1, j)].at(0, b))) { why = "the weights of two patches do not fit along their common side"; return; }
    if (j + 1 < O.nv) for (int a = 0; a <= du; ++a) if (!same(p, S[(size_t)p].at(a, dv), at(i, j + 1), S[(size_t)at(i, j + 1)].at(a, 0))) { why = "the weights of two patches do not fit along their common side"; return; }
  }
}
inline OutSurface surfaceOut(const std::vector<BezierPatch>& S, const std::vector<std::array<SideMate, 4>>& mates, const TbStepOptions& opt) {
  OutSurface O; if (S.empty()) throw BoolError("internal", "trimmed B-rep, STEP out: a surface without patches");
  if (S.size() == 1) { const FlatPatch f = flatPatch(S[0]);
    if (f.flat) { O.kind = 0; const double nn = dot(f.n, f.n).toDouble(), d = f.d.toDouble(), l = std::sqrt(nn);
      for (int k = 0; k < 3; ++k) { const double c = f.n[k].toDouble(); O.ls.o[k] = c * d / nn; O.ls.a[k] = f.orient * c / l; }
      O.ls.kind = 0; return O; } }
  std::vector<PatchD> pd; for (const BezierPatch& b : S) pd.emplace_back(b);
  if (opt.analytic) {
    LooseSurface ls; D3 lo{{1e300, 1e300, 1e300}}, hi{{-1e300, -1e300, -1e300}};
    for (const SurfPoint& sp : surfacePoints(pd, 6)) { for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], sp.p[k]); hi[k] = std::max(hi[k], sp.p[k]); } if (sp.has) { ls.pts.push_back(sp.p); ls.nrm.push_back(sp.n); } }
    const double ext = lenD(hi - lo), eps = opt.fit * ext; bool flip = false, f2 = false; double dev = 0;
    if (ext > 0 && step_detail::recognize(ls, 1e3 * eps, flip) && ls.kind >= 0 && ls.kind <= 4 && isThatSurface(pd, ls, eps, f2, dev)) { O.kind = ls.kind; O.ls = ls; O.flip = f2; O.dev = dev; O.ls.pts.clear(); O.ls.nrm.clear(); return O; }
  }
  std::string why; gridOf(S, mates, O, why);
  if (!why.empty()) throw noWrite("a free-form surface of " + std::to_string(S.size()) + " patches that cannot be written as one B-spline surface: " + why);
  O.kind = 5; O.range[0][0] = O.range[1][0] = 0; O.range[0][1] = O.nu; O.range[1][1] = O.nv; return O;
}
}  // namespace tbout_detail

// The solid as the text of a STEP file (see the head of this file). name: of the product and of the solids.
// rep (when asked for): what was written, and the measured distances.
inline std::string tbWriteStep(const TbSolid& T, const std::string& name = "part", TbStepReport* rep = nullptr, const TbStepOptions& opt = TbStepOptions()) {
  using namespace tbout_detail;
  if (T.faces.empty()) throw BoolError("input", "trimmed B-rep, STEP out: a solid without faces (nothing to write)");
  Ctx C(T); TbStepReport R; R.tbFaces = T.faces.size();
  const int nE = (int)T.edges.size(), nF = (int)T.faces.size();
  // ---- the edges of the file: an edge of the solid, or the two halves of a tangent edge
  std::vector<int> canon((size_t)nE), rel((size_t)nE, 1);
  for (int e = 0; e < nE; ++e) { const int t = tbTwin(T, e); canon[(size_t)e] = t >= 0 ? std::min(e, t) : e; }
  std::vector<char> used((size_t)nE, 0); for (const TbFace& F : T.faces) for (const TbUse& u : F.uses) { if (u.edge < 0 || u.edge >= nE) throw BoolError("internal", "trimmed B-rep, STEP out: a face with an edge that is none"); used[(size_t)u.edge] = 1; }
  // ---- the points of the solid: vertices that are one point are one
  std::map<int, D3> vpos;
  auto vclass = [&](int v) { return tbSame(T, v); };
  for (const TbCorner& K : T.corners) if (!K.vertices.empty()) vpos[vclass(K.vertices[0])] = D3{K.X[0].toDouble(), K.X[1].toDouble(), K.X[2].toDouble()};
  for (const auto& kv : T.kiss) if (kv.second.v >= 0) vpos[vclass(kv.second.v)] = D3{kv.second.X[0].toDouble(), kv.second.X[1].toDouble(), kv.second.X[2].toDouble()};
  auto vertexPos = [&](int v) { const int c = vclass(v); const auto it = vpos.find(c); if (it != vpos.end()) return it->second; return vpos[c] = pointOf(C, T.vertices[(size_t)c]); };
  // ---- the size
  D3 lo{{1e300, 1e300, 1e300}}, hi{{-1e300, -1e300, -1e300}};
  auto grow = [&](const D3& x) { for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], x[k]); hi[k] = std::max(hi[k], x[k]); } };
  struct OutEdge { Samples S, raw; bool closed = false; int va = -1, vb = -1; CurveFit fit; bool spline = false; double err = 0; int ref = -1; int uses = 0, sum = 0; };
  std::vector<OutEdge> OE((size_t)nE);
  for (int e = 0; e < nE; ++e) { if (!used[(size_t)e] || canon[(size_t)e] != e) continue;
    const TbEdge& ed = T.edges[(size_t)e]; OutEdge& o = OE[(size_t)e]; o.closed = ed.closed; if (!ed.closed) { o.va = vclass(ed.v0); o.vb = vclass(ed.v1); }
    o.S = sampleEdge(C, ed, 0.05); for (int g = 0; g < 4 && o.S.P.size() < 9; ++g) halveAll(o.S);
    for (const D3& x : o.S.P) grow(x); }
  { std::set<int> withFace; for (const TbFace& F : T.faces) withFace.insert(F.surf);
    if (!(lo[0] <= hi[0])) for (int s : withFace) for (const BezierPatch& b : T.surfaces[(size_t)s]) for (const H4& c : b.h) grow(D3{(c[0] / c[3]).toDouble(), (c[1] / c[3]).toDouble(), (c[2] / c[3]).toDouble()}); }
  const double size = lenD(hi - lo); if (!(size > 0) || !std::isfinite(size)) throw BoolError("internal", "trimmed B-rep, STEP out: a solid without a size");
  R.size = size; for (size_t k = 0; k < 3; ++k) { R.lo[k] = lo[k]; R.hi[k] = hi[k]; }
  // ---- the other half of a tangent edge: along its twin, or against it
  std::vector<Samples> half((size_t)nE);  // (its own points: on its own surface)
  // (is the point g on the curve through the points P? Measured to the chords: the points of a curve are far apart, a
  // quarter of a chord is what an arc may stand off its chord here. The twin is given by the solid: this only finds the direction and catches a solid that is not what it says)
  auto nearOn = [&](const std::vector<D3>& P, const D3& g, size_t& best, double& bd) { bd = 1e300; best = 0; double tol = 0;
    for (size_t i = 0; i + 1 < P.size(); ++i) { const D3 ab = P[i + 1] - P[i]; const double l2 = dotD(ab, ab); double t = l2 > 0 ? dotD(g - P[i], ab) / l2 : 0; t = std::max(0.0, std::min(1.0, t));
      const double d = lenD(g - (P[i] + ab * t)); if (d < bd) { bd = d; best = t < 0.5 ? i : i + 1; tol = 0.25 * std::sqrt(l2) + 1e-6 * size; } }
    return bd <= tol; };
  for (int e = 0; e < nE; ++e) { if (!used[(size_t)e] || canon[(size_t)e] == e) continue;
    const TbEdge &a = T.edges[(size_t)e], &c = T.edges[(size_t)canon[(size_t)e]];
    if (!used[(size_t)canon[(size_t)e]] || a.closed != c.closed) throw BoolError("internal", "trimmed B-rep, STEP out: the two halves of a tangent edge do not fit");
    if (tbTwin(T, canon[(size_t)e]) != e) throw BoolError("internal", "trimmed B-rep, STEP out: the two halves of a tangent edge do not name each other");
    if (!a.closed) { const bool al = vclass(a.v0) == vclass(c.v0) && vclass(a.v1) == vclass(c.v1), ag = vclass(a.v0) == vclass(c.v1) && vclass(a.v1) == vclass(c.v0);
      half[(size_t)e] = sampleEdge(C, a, 0.05);
      if (al == ag) { // (both ends in one point, or neither way: by the points)
        const Samples& s = half[(size_t)e]; const std::vector<D3>& P = OE[(size_t)canon[(size_t)e]].S.P; const D3 g = s.P[s.P.size() / 2]; size_t best = 0; double bd = 1e300;
        if (!nearOn(P, g, best, bd)) throw BoolError("internal", "trimmed B-rep, STEP out: the two halves of a tangent edge are not one curve");
        rel[(size_t)e] = dotD(s.Tg[s.P.size() / 2], OE[(size_t)canon[(size_t)e]].S.Tg[best]) > 0 ? 1 : -1; }
      else rel[(size_t)e] = al ? 1 : -1; }
    else { half[(size_t)e] = sampleEdge(C, a, 0.05); const Samples& s = half[(size_t)e]; const OutEdge& o = OE[(size_t)canon[(size_t)e]]; const D3 g = s.P[s.P.size() / 2]; size_t best = 0; double bd = 1e300;
      if (!nearOn(o.S.P, g, best, bd)) throw BoolError("internal", "trimmed B-rep, STEP out: the two halves of a closed tangent edge are not one curve");
      rel[(size_t)e] = dotD(s.Tg[s.P.size() / 2], o.S.Tg[best]) > 0 ? 1 : -1; } }
  // ---- the curve of every edge: a line, a circle, an ellipse, or a spline with its measured distance
  const double eps = opt.fit * size;
  for (int e = 0; e < nE; ++e) { if (!used[(size_t)e] || canon[(size_t)e] != e) continue;
    OutEdge& o = OE[(size_t)e]; o.raw = o.S; const TbEdge& ed = T.edges[(size_t)e];
    R.pairError = std::max(R.pairError, o.S.gap);
    if (!(o.S.gap <= opt.splineMost * size)) { char b[160]; std::snprintf(b, sizeof b, "an edge whose points stay %.3g off one of its two surfaces (%.3g of the size)", o.S.gap, o.S.gap / size); throw noWrite(b); }
    auto pin = [&](Samples& S) { if (o.closed) return; const D3 a = vertexPos(ed.v0), b = vertexPos(ed.v1); R.vertexError = std::max(R.vertexError, std::max(lenD(S.P.front() - a), lenD(S.P.back() - b))); S.P.front() = a; S.P.back() = b; };
    pin(o.S);
    if (!(R.vertexError <= 1e-6 * size)) throw BoolError("internal", "trimmed B-rep, STEP out: an edge does not end in its vertex");
    if ((!o.closed && fitLine(o.S.P, eps, o.fit)) || fitConic(o.S.P, eps, o.fit)) { R.conicError = std::max(R.conicError, o.fit.dev); ++R.curves[o.fit.kind]; continue; }
    o.spline = true; o.err = refineSpline(o.S, opt.spline * size);
    if (!(o.err <= opt.splineMost * size)) { char b[160]; std::snprintf(b, sizeof b, "an edge whose spline stays %.3g from the exact curve (%.3g of the size) with %zu spans", o.err, o.err / size, o.S.spans.size()); throw noWrite(b); }
    R.splineError = std::max(R.splineError, o.err); R.splineSpans += o.S.spans.size(); ++R.curves[3]; }
  // ---- the rings of every face: its edges joined at their ends, each run so that the face is on its left
  struct Ring { std::vector<std::pair<int, bool>> es; std::vector<size_t> at; };  // (edge of the file, along it); at: where each stands among the edges of the face (TbFace::uses)
  std::vector<std::vector<Ring>> rings((size_t)nF);
  for (int f = 0; f < nF; ++f) { const TbFace& F = T.faces[(size_t)f];
    struct U { int e; bool along; int from, to; size_t at; }; std::vector<U> us; std::map<int, int> leave;
    for (size_t ui = 0; ui < F.uses.size(); ++ui) { const TbUse& u = F.uses[ui]; const int c = canon[(size_t)u.edge]; const bool along = runs(T, F, u) * rel[(size_t)u.edge] > 0; const OutEdge& o = OE[(size_t)c];
      if (o.closed) { Ring r; r.es.push_back({c, along}); r.at.push_back(ui); rings[(size_t)f].push_back(r); continue; }
      U x{c, along, along ? o.va : o.vb, along ? o.vb : o.va, ui}; if (!leave.emplace(x.from, (int)us.size()).second) throw BoolError("internal", "trimmed B-rep, STEP out: two edges of a face leave one vertex"); us.push_back(x); }
    std::vector<char> done(us.size(), 0);
    for (size_t s = 0; s < us.size(); ++s) { if (done[s]) continue; Ring r; int k = (int)s;
      for (size_t g = 0; g <= us.size(); ++g) { if (done[(size_t)k]) throw BoolError("internal", "trimmed B-rep, STEP out: the edges of a face do not close up"); done[(size_t)k] = 1; r.es.push_back({us[(size_t)k].e, us[(size_t)k].along}); r.at.push_back(us[(size_t)k].at);
        if (us[(size_t)k].to == us[s].from) break; const auto it = leave.find(us[(size_t)k].to); if (it == leave.end()) throw BoolError("internal", "trimmed B-rep, STEP out: the edges of a face do not close up"); k = it->second; }
      rings[(size_t)f].push_back(r); } }
  for (int f = 0; f < nF; ++f) for (const Ring& r : rings[(size_t)f]) for (const auto& x : r.es) { ++OE[(size_t)x.first].uses; OE[(size_t)x.first].sum += x.second ? 1 : -1; }
  for (int e = 0; e < nE; ++e) if (used[(size_t)e] && canon[(size_t)e] == e && (OE[(size_t)e].uses != 2 || OE[(size_t)e].sum != 0)) throw BoolError("internal", "trimmed B-rep, STEP out: an edge that is not run once each way by two faces");
  // ---- the regions of every face (the rings that bound one connected part of it), from the display mesh
  struct Region { int face; std::vector<int> rings; };
  std::vector<Region> regions; std::vector<std::vector<int>> regionsOf((size_t)nF);
  TbMesh mesh; bool haveMesh = false; std::vector<int> triRegion;
  auto getMesh = [&]() { if (haveMesh) return;
    try { mesh = tbMesh(T, opt.meshN); } catch (const BoolError& e) { if (e.stage == "internal") throw; throw noWrite(std::string("the regions of the faces cannot be told: no display mesh (") + e.what() + ")"); }
    haveMesh = true; R.meshed = true; triRegion.assign(mesh.tri.size() / 3, -1); };
  std::vector<std::vector<int>> trisOf((size_t)nF);
  struct FlatTold { D3 n, e1, e2; std::vector<std::vector<std::array<double, 2>>> poly; std::vector<int> outer, region; };  // a flat face of several regions told in its plane: the rings there, and the outer ring of every region
  std::map<int, FlatTold> flatTold;
  auto meshPoint = [&](int i) { return D3{mesh.pos[(size_t)i * 3], mesh.pos[(size_t)i * 3 + 1], mesh.pos[(size_t)i * 3 + 2]}; };
  // The parts of face f as its display mesh shows them (doubles): the triangles that share a side are one part - a
  // number for each -, and every ring is at the part whose border runs along it. Refused where that is not told.
  // NOT a proof of the parts of the face: the mesh may show a face as it is not. Used to tell which shell a triangle
  // of a face of several proved parts counts for (the sign of the volume of a shell), and with TbStepOptions::prove off.
  std::set<int> provedSplit;  // faces on curved surfaces with several proved parts
  auto byMesh = [&](int f, std::vector<int>& rootOfRing, std::vector<int>& rootOfTri) {
    const size_t nr = rings[(size_t)f].size(); rootOfRing.assign(nr, -1);
    if (!haveMesh) { getMesh(); for (size_t t = 0; t < mesh.face.size(); ++t) { const int g = mesh.face[t]; if (g >= 0 && g < nF) trisOf[(size_t)g].push_back((int)t); } }
    // the triangles of the face that share a side are one region
    const std::vector<int>& ts = trisOf[(size_t)f]; std::vector<int> uf(ts.size()); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
    std::function<int(int)> find = [&](int x) { return uf[(size_t)x] == x ? x : uf[(size_t)x] = find(uf[(size_t)x]); };
    std::map<std::pair<int, int>, std::vector<int>> sides;
    for (size_t i = 0; i < ts.size(); ++i) { const int* v = &mesh.tri[(size_t)ts[i] * 3]; if (v[0] == v[1] || v[1] == v[2] || v[0] == v[2]) continue; for (int k = 0; k < 3; ++k) { const int a = v[k], b = v[(k + 1) % 3]; sides[{std::min(a, b), std::max(a, b)}].push_back((int)i); } }
    struct Seg { D3 a, b; int tri; }; std::vector<Seg> border;
    for (const auto& kv : sides) { if (kv.second.size() == 1) border.push_back(Seg{meshPoint(kv.first.first), meshPoint(kv.first.second), kv.second[0]}); else for (size_t k = 1; k < kv.second.size(); ++k) uf[(size_t)find(kv.second[k])] = find(kv.second[0]); }
    for (size_t k = 0; k < nr; ++k) {
      // A point inside every edge of the ring, and the border of the mesh nearest to it: the ring bounds the region
      // of the mesh whose border runs ALONG it - no farther from the point than the points of the edge and of the
      // mesh's border stand apart there (half of each chord), and every edge of the ring at the same region. (Until
      // 2026-12-09 "near" was 5 % of the size of the solid, for the first edge alone: a ring whose own part of the
      // mesh was nothing - a sliver - was given to the nearest other region. See the flat faces above.)
      int ringRoot = -1;
      for (const auto& x : rings[(size_t)f][k].es) {
        const OutEdge& o = OE[(size_t)x.first]; const size_t mid = (o.raw.P.size() - 1) / 2; const D3 g = (o.raw.P[mid] + o.raw.P[mid + 1]) * 0.5; const double chord = lenD(o.raw.P[mid + 1] - o.raw.P[mid]);
        std::map<int, std::pair<double, double>> near;  // per region of the mesh: how far its border is, and how long the piece of it that is nearest
        for (const Seg& s : border) { const D3 ab = s.b - s.a; const double l2 = dotD(ab, ab), t = l2 > 0 ? std::min(1.0, std::max(0.0, dotD(g - s.a, ab) / l2)) : 0, d = lenD(s.a + ab * t - g); const int root = find(s.tri);
          const auto it = near.find(root); if (it == near.end()) near.emplace(root, std::make_pair(d, std::sqrt(l2))); else if (d < it->second.first) it->second = std::make_pair(d, std::sqrt(l2)); }
        double d1 = 1e300, d2 = 1e300, l1 = 0; int r1 = -1;
        for (const auto& kv : near) { if (kv.second.first < d1) { d2 = d1; d1 = kv.second.first; l1 = kv.second.second; r1 = kv.first; } else d2 = std::min(d2, kv.second.first); }
        if (r1 < 0 || !(d1 <= 0.5 * (l1 + chord) + 1e-9 * size) || !(d2 > 2 * d1 + 1e-9 * size) || (ringRoot >= 0 && r1 != ringRoot)) throw noWrite("the regions of a face with " + std::to_string(nr) + " rings cannot be told from its display mesh");
        ringRoot = r1;
      }
      rootOfRing[k] = ringRoot;
    }
    rootOfTri.assign(ts.size(), -1);
    for (size_t i = 0; i < ts.size(); ++i) { const int* v = &mesh.tri[(size_t)ts[i] * 3]; if (v[0] == v[1] || v[1] == v[2] || v[0] == v[2]) continue; rootOfTri[i] = find((int)i); }
  };
  for (int f = 0; f < nF; ++f) {
    const size_t nr = rings[(size_t)f].size();
    if (nr <= 1 || !opt.regions) { Region r; r.face = f; for (size_t k = 0; k < nr; ++k) r.rings.push_back((int)k); regionsOf[(size_t)f].push_back((int)regions.size()); regions.push_back(r); continue; }
    // A flat face with one ring that runs round it to the left and every other ring inside that one: one region, told
    // in its plane - not from the display mesh. (That mesh may fold where it found no ear to cut off, TbMesh::forced:
    // on two real parts, 00000179 and 00000400 with a box, it showed a rectangle with a hole as the whole rectangle
    // and a second part over the hole, and the face was refused as "a flat face without an outer ring".)
    // Several such rings: every ring that runs round its inside to the left is the outer ring of a region of its own,
    // and every other ring is a hole of the region whose outer ring it lies in (the innermost one). Told only where
    // every ring lies wholly inside or wholly outside every other; anything else goes on to the display mesh.
    // (Found by Rhino on a real part, 00000345 with a box: a disc cut by two planes of the box into two caps, one of
    // them 0.17 mm wide. The mesh showed the small cap as nothing, its ring was given to the large cap as a hole -
    // a hole that is not inside its outer ring -, and Rhino read an open shell.)
    // (2026-12-21) Which rings bound one connected part is PROVED, as tbCheck and tbSplitRegions prove it (tb.hpp:
    // faceRings for a face whose edges cross no side of a patch, innerRings for any other - lines across the patches
    // and the crossings of the sides, no tolerance). Until this date it was told from doubles - a flat face in its
    // plane, any other face from the display mesh: "the ring bounds the region of the mesh whose border runs along
    // it". That holds only while the mesh is the face. On a real part (00000171 less a turned block: the wall of a
    // cylinder with a circle at either end and two windows) the mesh covered one window with triangles of their own,
    // an island whose border runs along the window's ring - and that ring was written as the one bound of a face of
    // its own: a file of 14 faces for a solid of 13, another solid (Rhino 8: closed, its volume the negative; the
    // kernel's own reader refused it). A face whose parts are not proved is refused, not guessed.
    std::vector<int> part(nr, -1); bool proved = false; std::string notTold;
    if (opt.prove) { const TbFace& F = T.faces[(size_t)f];
      try { const std::vector<std::vector<size_t>> rs = ringsOfFace(T, F); std::vector<int> p; FaceLines L = faceLines(C, F);
        if (L.at.empty()) faceRings(C, F, false, &p); else innerRings(C, F, L, &p);
        if (p.size() != rs.size()) throw BoolError("internal", "trimmed B-rep, STEP out: the parts of a face, not one for every ring");
        std::vector<int> ringOfUse(F.uses.size(), -1); for (size_t r = 0; r < rs.size(); ++r) for (size_t k : rs[r]) ringOfUse[k] = (int)r;
        for (size_t k = 0; k < nr; ++k) { int r = -1; for (size_t at : rings[(size_t)f][k].at) { const int r2 = ringOfUse[at]; if (r2 < 0 || (r >= 0 && r2 != r)) throw BoolError("internal", "trimmed B-rep, STEP out: the rings of a face are not the rings its parts were proved of"); r = r2; }
          if (r < 0) throw BoolError("internal", "trimmed B-rep, STEP out: a ring without an edge"); part[k] = p[(size_t)r]; }
        proved = true; }
      catch (const BoolError& e) { if (e.stage == "internal") throw; notTold = e.what(); }
      catch (const std::runtime_error& e) { notTold = e.what(); }
      if (!proved) throw noWrite("which of the " + std::to_string(nr) + " rings of a face bound one connected part of it is not proved (" + notTold + ")"); }
    { const TbFace& F = T.faces[(size_t)f]; const std::vector<BezierPatch>& S = T.surfaces[(size_t)F.surf]; bool told = false;
      if (S.size() == 1) { const FlatPatch fp = flatPatch(S[0]);
        if (fp.flat) { FlatTold FT; FT.n = unitD(D3{{fp.n[0].toDouble(), fp.n[1].toDouble(), fp.n[2].toDouble()}}) * ((double)fp.orient * (double)F.sign); FT.e1 = anyPerpD(FT.n); FT.e2 = crossD(FT.n, FT.e1);
          std::vector<std::vector<std::array<double, 2>>>& poly = FT.poly; poly.resize(nr); std::vector<double> area(nr, 0); std::vector<int> outers; bool ok = true;
          for (size_t k = 0; k < nr; ++k) {
            for (const auto& x : rings[(size_t)f][k].es) { std::vector<D3> q = OE[(size_t)x.first].raw.P; if (!x.second) std::reverse(q.begin(), q.end()); if (q.size() > 1) q.pop_back(); for (const D3& g : q) poly[k].push_back({dotD(g, FT.e1), dotD(g, FT.e2)}); }
            const size_t m = poly[k].size(); for (size_t i = 0; i < m; ++i) { const auto& a = poly[k][i]; const auto& b = poly[k][(i + 1) % m]; area[k] += 0.5 * (a[0] * b[1] - a[1] * b[0]); }
            if (area[k] > 0) outers.push_back((int)k); else if (!(area[k] < 0) || poly[k].empty()) ok = false; }
          // (is ring b inside ring a? 1: every point of it, 0: none, -1: some)
          auto within = [&](int a, int b) { size_t in = 0; for (const auto& g : poly[(size_t)b]) in += flatInside(poly[(size_t)a], g) ? 1 : 0; return in == poly[(size_t)b].size() ? 1 : in == 0 ? 0 : -1; };
          std::vector<int> owner(nr, -1); if (outers.empty()) ok = false;
          if (proved) {  // (the parts are proved: the doubles here only name the outer ring of each - the one that runs round its inside to the left -, for the order of the bounds)
            std::map<int, int> outerOf; for (int o : outers) if (!outerOf.emplace(part[(size_t)o], o).second) ok = false;
            for (size_t k = 0; k < nr && ok; ++k) { const auto it = outerOf.find(part[k]); if (it == outerOf.end()) ok = false; else if (!(area[k] > 0)) owner[k] = it->second; }
            if (!ok) throw noWrite("a flat face whose rings do not run as its proved parts say (not one ring round each part to the left)"); }
          else for (size_t k = 0; k < nr && ok; ++k) { if (area[k] > 0) continue; int best = -1;
            for (int o : outers) { const int w = within(o, (int)k); if (w < 0) { ok = false; break; } if (w == 0 || !(area[(size_t)o] > -area[k])) continue;
              if (best < 0) { best = o; continue; }
              const int in1 = within(best, o), in2 = within(o, best); if (in1 == 1 && in2 == 0) best = o; else if (!(in2 == 1 && in1 == 0)) { ok = false; break; } }  // (two outer rings round it: one inside the other)
            if (best < 0) ok = false; owner[k] = best; }
          // (an outer ring inside another: only inside one of that one's holes)
          if (!proved) for (size_t i = 0; i < outers.size() && ok; ++i) for (size_t j = 0; j < outers.size() && ok; ++j) { if (i == j) continue; const int w = within(outers[i], outers[j]); if (w < 0) ok = false;
            if (w == 1) { bool inHole = false; for (size_t k = 0; k < nr; ++k) if (owner[k] == outers[i] && within((int)k, outers[j]) == 1) inHole = true; if (!inHole) ok = false; } }
          if (ok) { told = true;
            for (int o : outers) { Region r; r.face = f; r.rings.push_back(o); for (size_t k = 0; k < nr; ++k) if (owner[k] == o) r.rings.push_back((int)k); FT.outer.push_back(o); FT.region.push_back((int)regions.size()); regionsOf[(size_t)f].push_back((int)regions.size()); regions.push_back(r); }
            if (outers.size() > 1) { ++R.splitFaces; flatTold.emplace(f, std::move(FT)); } } } }
      if (told) continue; }
    if (proved) {  // (any other face: the parts as they are proved, in the order of the first ring of each)
      std::map<int, int> regionOfPart;
      for (size_t k = 0; k < nr; ++k) { auto it = regionOfPart.find(part[k]); if (it == regionOfPart.end()) { it = regionOfPart.emplace(part[k], (int)regions.size()).first; Region r; r.face = f; regionsOf[(size_t)f].push_back((int)regions.size()); regions.push_back(r); }
        regions[(size_t)it->second].rings.push_back((int)k); }
      if (regionsOf[(size_t)f].size() > 1) { ++R.splitFaces; provedSplit.insert(f); }
      continue; }
    std::vector<int> rootOfRing, rootOfTri; byMesh(f, rootOfRing, rootOfTri); const std::vector<int>& ts = trisOf[(size_t)f];
    std::map<int, int> regionOfRoot;
    for (size_t k = 0; k < nr; ++k) {
      auto it = regionOfRoot.find(rootOfRing[k]); if (it == regionOfRoot.end()) { it = regionOfRoot.emplace(rootOfRing[k], (int)regions.size()).first; Region r; r.face = f; regionsOf[(size_t)f].push_back((int)regions.size()); regions.push_back(r); }
      regions[(size_t)it->second].rings.push_back((int)k);
    }
    for (size_t i = 0; i < ts.size(); ++i) { if (rootOfTri[i] < 0) continue; const auto it = regionOfRoot.find(rootOfTri[i]); if (it == regionOfRoot.end()) throw noWrite("a face has a part that none of its rings bounds (as its display mesh shows it)"); triRegion[(size_t)ts[i]] = it->second; }
    if (regionsOf[(size_t)f].size() > 1) ++R.splitFaces;
  }
  // ---- the shells: the regions that share edges
  const int nR = (int)regions.size(); std::vector<int> sh((size_t)nR); for (int i = 0; i < nR; ++i) sh[(size_t)i] = i;
  std::function<int(int)> sfind = [&](int x) { return sh[(size_t)x] == x ? x : sh[(size_t)x] = sfind(sh[(size_t)x]); };
  { std::map<int, int> first; for (int r = 0; r < nR; ++r) for (int k : regions[(size_t)r].rings) for (const auto& x : rings[(size_t)regions[(size_t)r].face][(size_t)k].es) { const auto it = first.find(x.first); if (it == first.end()) first.emplace(x.first, r); else sh[(size_t)sfind(r)] = sfind(it->second); } }
  std::vector<int> roots; for (int r = 0; r < nR; ++r) if (sfind(r) == r) roots.push_back(r);
  std::map<int, double> shellVolume;
  if (roots.size() == 1) { const TbVolume v = tbVolume(T); if (!(v.mean() > 0)) throw noWrite("a solid that looks inward (its volume is not positive)"); shellVolume[roots[0]] = v.mean(); }
  else {
    if (!opt.regions) throw noWrite("several shells, and the regions of the faces are not asked for (TbStepOptions::regions)");
    getMesh(); const D3 o = meshPoint(mesh.tri[0]);
    for (size_t t = 0; t < mesh.tri.size() / 3; ++t) { const int* v = &mesh.tri[t * 3]; if (v[0] == v[1] || v[1] == v[2] || v[0] == v[2]) continue;
      int r = triRegion[t]; if (r < 0) { const int f = mesh.face[t]; if (f < 0 || f >= nF) throw BoolError("internal", "trimmed B-rep, STEP out: a triangle of no face");
        const auto ft = flatTold.find(f);
        if (ft != flatTold.end()) {  // a flat face of several regions told in its plane: the region whose outer ring the middle of the triangle lies in (the innermost)
          const FlatTold& FT = ft->second; const D3 m = (meshPoint(v[0]) + meshPoint(v[1]) + meshPoint(v[2])) * (1.0 / 3); const std::array<double, 2> g{{dotD(m, FT.e1), dotD(m, FT.e2)}}; int best = -1;
          for (size_t i = 0; i < FT.outer.size(); ++i) if (flatInside(FT.poly[(size_t)FT.outer[i]], g) && (best < 0 || flatInside(FT.poly[(size_t)FT.outer[(size_t)best]], FT.poly[(size_t)FT.outer[i]][0]))) best = (int)i;
          if (best < 0) continue;  // (a triangle of the mesh outside every ring: the mesh folds there - it counts for no shell)
          r = FT.region[(size_t)best]; }
        else if (provedSplit.count(f)) {  // a face of several proved parts on a curved surface: the part whose rings the mesh has this triangle's piece at (asked once for the face)
          std::vector<int> rootOfRing, rootOfTri; byMesh(f, rootOfRing, rootOfTri); std::map<int, int> regionOfRoot;
          for (int g : regionsOf[(size_t)f]) for (int k : regions[(size_t)g].rings) { const auto it = regionOfRoot.emplace(rootOfRing[(size_t)k], g).first; if (it->second != g) throw noWrite("several shells, and the display mesh does not show the proved parts of a face apart (which shell is the outer one is not told)"); }
          const std::vector<int>& ts = trisOf[(size_t)f];
          for (size_t i = 0; i < ts.size(); ++i) { if (rootOfTri[i] < 0) continue; const auto it = regionOfRoot.find(rootOfTri[i]); if (it == regionOfRoot.end()) throw noWrite("several shells, and a face has a part that none of its rings bounds (as its display mesh shows it)"); triRegion[(size_t)ts[i]] = it->second; }
          provedSplit.erase(f); r = triRegion[t]; if (r < 0) throw BoolError("internal", "trimmed B-rep, STEP out: a triangle of no region"); }
        else { if (regionsOf[(size_t)f].size() != 1) throw BoolError("internal", "trimmed B-rep, STEP out: a triangle of no region"); r = regionsOf[(size_t)f][0]; } }
      const D3 a = meshPoint(v[0]) - o, b = meshPoint(v[1]) - o, c = meshPoint(v[2]) - o; shellVolume[sfind(r)] += dotD(a, crossD(b, c)) / 6; }
    for (int r : roots) if (!(std::fabs(shellVolume[r]) > 0)) throw noWrite("a shell without a volume");
  }
  std::vector<int> outer, voids; for (int r : roots) (shellVolume[r] > 0 ? outer : voids).push_back(r);
  if (outer.empty()) throw noWrite("a solid without an outer shell (every shell looks inward)");
  if (outer.size() > 1 && !voids.empty()) throw noWrite("several pieces with voids (which piece a void is in is not told here)");
  // ---- the surfaces
  std::map<int, OutSurface> surfs;
  for (const TbFace& F : T.faces) if (!surfs.count(F.surf)) { if (F.surf < 0 || F.surf >= (int)T.surfaces.size()) throw BoolError("internal", "trimmed B-rep, STEP out: a face without a surface");
    OutSurface O = surfaceOut(T.surfaces[(size_t)F.surf], C.seam(F.surf), opt); ++R.surfaces[O.kind]; if (O.kind >= 1 && O.kind <= 4) R.surfaceError = std::max(R.surfaceError, O.dev); surfs.emplace(F.surf, std::move(O)); }

  // ---- a last look at every face that is to be written on a cylinder or a cone (doubles; cheap, on every file)
  // A cylinder and a cone have no end: a face of a file on one must be closed in by its bounds. Rolled out - the
  // turn round the axis against the height along it -, the bounds of a face that do not go round the axis go round
  // an area to the LEFT in all (seen from the side the face looks to: one outer bound, less its holes), and where
  // bounds go round a cylinder's axis, as many go round one way as the other (a band between two of them).
  // A face whose bounds say otherwise - a hole alone, which was what the file of 2026-12-21 had (see the regions
  // above) - would be the rest of its surface, without end: refused. This asks the points of the edges and nothing
  // of what told the parts of the face: a second witness, not a proof. Not asked: planes (asked as they are
  // written, below: a flat face without an outer ring), spheres and tori (the rest of one is a face that can be),
  // free-form surfaces, a cone with a point of an edge on its axis.
  for (int r = 0; r < (int)regions.size(); ++r) { const Region& G = regions[(size_t)r]; if (G.rings.empty()) continue;
    const TbFace& F = T.faces[(size_t)G.face]; const OutSurface& O = surfs.at(F.surf); if (O.kind != 1 && O.kind != 3) continue;
    const double TAU = 6.283185307179586476925286766559;
    const D3 o{{O.ls.o[0], O.ls.o[1], O.ls.o[2]}}, z = unitD(D3{{O.ls.a[0], O.ls.a[1], O.ls.a[2]}}), x0 = anyPerpD(z), y0 = crossD(z, x0);
    double area = 0; int round = 0, rounds = 0; bool ok = true;
    for (int k : G.rings) { std::vector<std::array<double, 2>> q; double turn = 0;
      for (const auto& xe : rings[(size_t)G.face][(size_t)k].es) { std::vector<D3> P = OE[(size_t)xe.first].raw.P; if (!xe.second) std::reverse(P.begin(), P.end()); if (P.size() > 1) P.pop_back();
        for (const D3& g : P) { const D3 w = g - o; const double cx = dotD(w, x0), cy = dotD(w, y0); if (!(std::hypot(cx, cy) > 1e-9 * size)) { ok = false; break; }
          double th = std::atan2(cy, cx); if (!q.empty()) { double d = std::fmod(th - q.back()[0], TAU); if (d > 0.5 * TAU) d -= TAU; if (d <= -0.5 * TAU) d += TAU; th = q.back()[0] + d; }
          q.push_back({th, dotD(w, z)}); }
        if (!ok) break; }
      if (!ok || q.empty()) { ok = false; break; }
      { double d = std::fmod(q[0][0] - q.back()[0], TAU); if (d > 0.5 * TAU) d -= TAU; if (d <= -0.5 * TAU) d += TAU; turn = (q.back()[0] + d - q[0][0]) / TAU; }
      const int w = (int)std::lround(turn); if (std::fabs(turn - w) > 1e-6) { ok = false; break; }
      if (w != 0) { round += w; ++rounds; continue; }
      for (size_t i = 0; i < q.size(); ++i) { const auto& a = q[i]; const auto& b = q[(i + 1) % q.size()]; area += 0.5 * (a[0] * b[1] - a[1] * b[0]); } }
    if (!ok) continue;
    const bool same = (F.sign > 0) != O.flip;  // (the face looks the way the cylinder or cone of the file does: away from the axis)
    if (rounds == 0 && !((same ? area : -area) > 0)) throw noWrite(std::string("a face on a ") + (O.kind == 1 ? "cylinder" : "cone") + " whose bounds do not close it in (they go round nothing to the left: a hole without the face around it)");
    if (rounds > 0 && O.kind == 1 && round != 0) throw noWrite("a face on a cylinder whose bounds go round its axis more often one way than the other (they do not close it in)");
  }

  // ---- a free-form surface that goes on beyond an edge along one of its iso-lines is written as far as that edge
  // (a reader meets the surface as a system writes it: ending where its face ends. The kernel's own readers make such
  // a surface longer again - and a tangent edge on a free-form surface is read only along a border of the surface.
  // The part is cut out exactly, at the parameter of the iso-line as a double.)
  for (auto& kv : surfs) { OutSurface& O = kv.second; if (O.kind != 5 || !opt.trim) continue; const int sf = kv.first;
    std::vector<std::array<int, 2>> where(O.grid.size()); for (int i = 0; i < O.nu; ++i) for (int j = 0; j < O.nv; ++j) where[(size_t)O.grid[(size_t)i * O.nv + j]] = {i, j};
    double mn[2] = {1e300, 1e300}, mx[2] = {-1e300, -1e300}; std::vector<std::pair<int, double>> isos;
    for (const TbFace& F : T.faces) { if (F.surf != sf) continue;
      for (const TbUse& u : F.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; const bool first = F.surf == e.si; const Samples& S = canon[(size_t)u.edge] == u.edge ? OE[(size_t)u.edge].raw : half[(size_t)u.edge];
        double emn[2] = {1e300, 1e300}, emx[2] = {-1e300, -1e300};
        for (const Span& sp : S.spans) { const int pch = first ? sp.pa : sp.pb; for (const std::array<double, 4>* y : {&sp.y0, &sp.y1}) for (int d = 0; d < 2; ++d) { const double g = where[(size_t)pch][(size_t)d] + (*y)[(size_t)((first ? 0 : 2) + d)]; emn[d] = std::min(emn[d], g); emx[d] = std::max(emx[d], g); } }
        for (int d = 0; d < 2; ++d) { mn[d] = std::min(mn[d], emn[d]); mx[d] = std::max(mx[d], emx[d]); if (emx[d] - emn[d] <= 1e-9) isos.push_back({d, 0.5 * (emn[d] + emx[d])}); }
        if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: out: surface %d edge %d (%s): u %.12g .. %.12g, v %.12g .. %.12g\n", sf, u.edge, first ? "first" : "second", emn[0], emx[0], emn[1], emx[1]); } }
    if (!(mn[0] <= mx[0])) continue;
    if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg: out: free-form surface %d (%d x %d patches): faces in u %.12g .. %.12g, v %.12g .. %.12g; edges along iso-lines:", sf, O.nu, O.nv, mn[0], mx[0], mn[1], mx[1]); for (const auto& is : isos) std::printf(" %c=%.12g", is.first ? 'v' : 'u', is.second); std::printf("\n"); }
    // Only towards a border that is a curve of its own. Where the border is one point (a pole) or meets the border
    // across (a surface that closes), a face can lie beyond the outermost of its edges with no edge there - round
    // the pole, across the seam: all its edges on the one side of the iso-line say nothing then. (Found on a real
    // part: a face round a pole, all its edges below u = 0.595. The file with the surface cut there was wrong; its
    // readers refused it.) Towards a border that is a curve of its own a face ends at an edge before it.
    std::vector<PatchD> pds; for (const BezierPatch& b : T.surfaces[(size_t)sf]) pds.emplace_back(b);
    const auto border = [&](int d, bool high) { std::vector<D3> P; const int n = d == 0 ? O.nv : O.nu, at = high ? (d == 0 ? O.nu : O.nv) - 1 : 0;
      for (int k = 0; k < n; ++k) for (int g = 0; g <= 16; ++g) { const int pch = O.grid[(size_t)(d == 0 ? at * O.nv + k : k * O.nv + at)]; const double w = high ? 1 : 0, t = g / 16.0; double X[3], Xu[3], Xv[3];
        pds[(size_t)pch].eval(d == 0 ? w : t, d == 0 ? t : w, X, Xu, Xv); P.push_back(D3{{X[0], X[1], X[2]}}); }
      return P; };
    for (int d = 0; d < 2; ++d) { const double top = d == 0 ? O.nu : O.nv; double lo2 = 0, hi2 = top;
      const std::vector<D3> B0 = border(d, false), B1 = border(d, true); bool own[2] = {false, false}; double apart = 1e300;
      for (const D3& a : B0) for (const D3& b : B1) apart = std::min(apart, lenD(a - b));
      for (int h = 0; h < 2; ++h) { const std::vector<D3>& B = h ? B1 : B0; double ext = 0; for (const D3& a : B) ext = std::max(ext, lenD(a - B[0])); own[h] = ext > 1e-6 * size && apart > 1e-6 * size && std::isfinite(ext) && std::isfinite(apart); }
      for (const auto& is : isos) if (is.first == d) { if (own[0] && is.second <= mn[d] + 1e-9 && is.second > 1e-9) lo2 = std::max(lo2, is.second); if (own[1] && is.second >= mx[d] - 1e-9 && is.second < top - 1e-9) hi2 = std::min(hi2, is.second); }
      if (std::fabs(lo2 - std::round(lo2)) <= 1e-9) lo2 = std::round(lo2);
      if (std::fabs(hi2 - std::round(hi2)) <= 1e-9) hi2 = std::round(hi2);
      if (hi2 - lo2 > 1e-6) { if (lo2 > 0 || hi2 < top) ++R.trimmedSides; O.range[d][0] = lo2; O.range[d][1] = hi2; } } }

  // ---- a free-form surface that closes (its last patches meet its first ones) starts where its faces are not
  // A face that crosses the line where the surface of the file starts and ends, without going round the surface, is
  // a face that some systems cannot trim: Rhino 8 reads such a face as the WHOLE surface, and the shell comes out
  // open (found on real parts, 00000471 and 00000548 with a box: a bent pipe cut along its length). The surface is
  // the same wherever it starts: it is written from a line that no such face crosses - a border between two patches
  // where there is one, else through the middle of the widest part that is free (the patch there is cut in two
  // exactly). Faces that go round the surface cross any start; they are read. Where no line is free, the surface
  // stays as it is and the faces that cross are counted (TbStepReport::seamFaces).
  for (auto& kv : surfs) { OutSurface& O = kv.second; if (O.kind != 5 || !opt.seam) continue; const int sf = kv.first;
    const std::vector<BezierPatch>& S = T.surfaces[(size_t)sf]; const int du = S[0].du, dv = S[0].dv;
    std::vector<std::array<int, 2>> where(O.grid.size()); for (int i = 0; i < O.nu; ++i) for (int j = 0; j < O.nv; ++j) where[(size_t)O.grid[(size_t)i * O.nv + j]] = {i, j};
    for (int d = 0; d < 2; ++d) { const int n = d == 0 ? O.nu : O.nv, m = d == 0 ? O.nv : O.nu;
      if (O.range[d][0] != 0 || O.range[d][1] != n) continue;
      // does it close this way? The points of the last border are those of the first one, by one factor.
      Q lam(1); bool closes = true, haveLam = false;
      for (int k = 0; k < m && closes; ++k) { const int pl = O.grid[(size_t)(d == 0 ? (n - 1) * O.nv + k : k * O.nv + (n - 1))], pf = O.grid[(size_t)(d == 0 ? k : k * O.nv)];
        for (int b = 0; b <= (d == 0 ? dv : du) && closes; ++b) { const H4& hl = d == 0 ? S[(size_t)pl].at(du, b) : S[(size_t)pl].at(b, dv); const H4& hf = d == 0 ? S[(size_t)pf].at(0, b) : S[(size_t)pf].at(b, 0);
          if (!nsolid_detail::samePoint(hl, hf) || hf[3].sign() == 0) { closes = false; break; }
          const Q l = hl[3] * O.scale[(size_t)pl] / (hf[3] * O.scale[(size_t)pf]); if (!haveLam) { lam = l; haveLam = true; } else if (l != lam) closes = false; } }
      if (!closes || !haveLam || lam.sign() <= 0) continue;
      // every face of the surface: the part of the way round that its edges cover, and what is free of them
      typedef std::pair<double, double> Iv; std::vector<std::vector<Iv>> freeOf; std::vector<double> ends; size_t crossing = 0;
      auto inFree = [&](const std::vector<Iv>& fr, double s, double margin) { for (const Iv& a : fr) for (double sh : {-(double)n, 0.0, (double)n}) if (s + sh >= a.first + margin && s + sh <= a.second - margin) return true; return false; };
      for (const TbFace& F : T.faces) { if (F.surf != sf) continue; std::vector<Iv> cov;
        for (const TbUse& u : F.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; const bool first = F.surf == e.si; const Samples& Sm = canon[(size_t)u.edge] == u.edge ? OE[(size_t)u.edge].raw : half[(size_t)u.edge];
          for (const Span& sp : Sm.spans) { const int pch = first ? sp.pa : sp.pb; const double g0 = where[(size_t)pch][(size_t)d] + sp.y0[(size_t)((first ? 0 : 2) + d)], g1 = where[(size_t)pch][(size_t)d] + sp.y1[(size_t)((first ? 0 : 2) + d)]; cov.push_back({std::min(g0, g1), std::max(g0, g1)}); } }
        if (cov.empty()) continue;
        // (parts closer than 1e-6 of a patch are one: the points of an edge at a border of a patch are doubles)
        std::sort(cov.begin(), cov.end()); std::vector<Iv> mg; for (const Iv& a : cov) { if (!mg.empty() && a.first <= mg.back().second + 1e-6) mg.back().second = std::max(mg.back().second, a.second); else mg.push_back(a); }
        std::vector<Iv> fr;  // (the free parts, each from the end of one covered part to the start of the next - the last one over the start of the surface)
        for (size_t i = 0; i + 1 < mg.size(); ++i) fr.push_back({mg[i].second, mg[i + 1].first});
        if (mg.back().second - n < mg.front().first - 1e-6) fr.push_back({mg.back().second - n, mg.front().first});
        if (fr.empty()) continue;  // (it goes round)
        if (!inFree(fr, 0, 0)) ++crossing;
        for (const Iv& a : fr) { ends.push_back(a.first); ends.push_back(a.second); } freeOf.push_back(std::move(fr)); }
      if (crossing == 0) continue;
      auto freeForAll = [&](double s, double margin) { for (const auto& fr : freeOf) if (!inFree(fr, s, margin)) return false; return true; };
      double start = -1;
      for (int k = 1; k < n && start < 0; ++k) if (freeForAll(k, 0)) start = k;
      if (start < 0) { for (double& x : ends) { x = std::fmod(x, (double)n); if (x < 0) x += n; } std::sort(ends.begin(), ends.end()); double best = 1e-6;
        for (size_t i = 0; i < ends.size(); ++i) { const double a = ends[i], b = i + 1 < ends.size() ? ends[i + 1] : ends[0] + n, mid = 0.5 * (a + b), w = b - a; if (w > best && freeForAll(mid, 0.25 * w)) { best = w; start = mid;
            for (double g = 2; g <= 1024; g *= 2) { const double q = std::round(mid * g) / g; if (std::fabs(q - mid) <= 0.2 * w) { start = q; break; } }  // (a number of few digits near the middle: the patch is cut there exactly)
            if (start >= n) start -= n; } } }
      if (!(start > 0) || !(start < n)) { R.seamFaces += crossing; continue; }
      O.range[d][0] = start; O.range[d][1] = start + n; O.wrap[d] = lam; ++R.movedSeams;
      if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: out: free-form surface %d closes in %c: %zu face(s) cross its start; written from %.12g\n", sf, d ? 'v' : 'u', crossing, start);
    } }

  // ---- a torus starts its turn where its faces are not
  // The turn of a TOROIDAL_SURFACE starts and ends at the circle through the reference direction of its placement. A
  // face that crosses that circle without going round the torus is cut in two there by Rhino 8, and with some such
  // faces it fails: the face comes out as the WHOLE torus, a closed Brep of its own, and the shell is left open
  // (found on a real part, 00000380: two fillets that cross the start by 3.35 degrees; with the start elsewhere the
  // same file is one closed solid with as many faces as were written, 2026-12-11). The torus is the same surface
  // whatever the direction: it is taken through the middle of the widest part of the turn that no face of this torus
  // lies in. Doubles, for the choice of a number of the file only - a direction chosen badly is still the same torus.
  //   the part of the turn the EDGES cover: the angles of their points (raw: of the exact curves), step by step the
  //     short way. What is left are the gaps: rings of the torus that no edge enters.
  //   a gap lies wholly inside one face or in none (no edge in it). Which: from the middle of the gap round the
  //     torus (at the height of a point of the face's edges where they run across the turn), the first edge of the
  //     face that is met - a ring runs with its face on its left, seen from outside: met from the face's side, the
  //     gap is inside the face (a pipe bend between two circles round the tube: its edges cover two angles only).
  // Faces that go round the torus leave no gap; then, and where every gap is inside a face, nothing is changed.
  if (opt.turn) for (auto& kv : surfs) { OutSurface& O = kv.second; if (O.kind != 4) continue; const int sf = kv.first;
    const double TAU = 6.283185307179586476925286766559;
    const D3 o{{O.ls.o[0], O.ls.o[1], O.ls.o[2]}}, z = unitD(D3{{O.ls.a[0], O.ls.a[1], O.ls.a[2]}}), x0 = anyPerpD(z), y0 = crossD(z, x0);
    auto wrap = [&](double a) { a = std::fmod(a, TAU); if (a > 0.5 * TAU) a -= TAU; if (a <= -0.5 * TAU) a += TAU; return a; };  // (-pi, pi]
    struct Seg { double u, v, du, dv; }; struct FaceUV { std::vector<Seg> segs; double sigma; };
    std::vector<FaceUV> fuv; std::vector<std::pair<double, double>> cov; bool ok = true, whole = false;
    for (int f = 0; f < nF && ok; ++f) { const TbFace& F = T.faces[(size_t)f]; if (F.surf != sf) continue;
      if (rings[(size_t)f].empty()) { whole = true; break; }
      FaceUV fu; fu.sigma = ((F.sign > 0) != O.flip) ? 1.0 : -1.0;
      for (const Ring& r : rings[(size_t)f]) { std::vector<std::array<double, 2>> q;
        for (const auto& xe : r.es) { std::vector<D3> P = OE[(size_t)xe.first].raw.P; if (!xe.second) std::reverse(P.begin(), P.end()); if (P.size() > 1) P.pop_back();
          for (const D3& g : P) { const D3 w = g - o; const double cx = dotD(w, x0), cy = dotD(w, y0), rr = std::hypot(cx, cy), h = dotD(w, z);
            if (!(rr > 1e-9 * size) || !std::isfinite(rr)) { ok = false; break; }  // (a point on the axis: no torus that is written here has one)
            q.push_back({std::atan2(cy, cx), std::atan2(h, rr - O.ls.r)}); }
          if (!ok) break; }
        if (!ok) break;
        for (size_t i = 0; i < q.size(); ++i) { const auto& a = q[i]; const auto& b = q[(i + 1) % q.size()]; const Seg s{a[0], a[1], wrap(b[0] - a[0]), wrap(b[1] - a[1])};
          fu.segs.push_back(s); double lo2 = std::fmod(std::min(s.u, s.u + s.du), TAU); if (lo2 < 0) lo2 += TAU; cov.push_back({lo2, lo2 + std::fabs(s.du)}); } }
      fuv.push_back(std::move(fu)); }
    if (!ok || whole || cov.empty()) continue;
    // the gaps: what the edges leave of the turn (the covered parts merged, once round and on over the start)
    std::sort(cov.begin(), cov.end()); std::vector<std::pair<double, double>> mg;
    for (int turnNo = 0; turnNo < 2; ++turnNo) for (const auto& c : cov) { const double a = c.first + turnNo * TAU, b = c.second + turnNo * TAU; if (!mg.empty() && a <= mg.back().second + 1e-9) mg.back().second = std::max(mg.back().second, b); else mg.push_back({a, b}); }
    double best = 1e-3, at = 0; bool found = false;  // (a gap narrower than 1e-3 of a radian is none)
    for (size_t i = 0; i + 1 < mg.size(); ++i) { const double a = mg[i].second, b = mg[i + 1].first, wdt = b - a; if (!(a < TAU + 1e-9) || !(wdt > best)) continue;
      const double s = 0.5 * (a + b); bool inside = false;
      for (const FaceUV& fu : fuv) {
        // (the height to go round at: the middle of the step of the face's edges that runs most across the turn)
        const Seg* tr = nullptr; for (const Seg& sg : fu.segs) if (std::fabs(sg.dv) > 1e-9 && (!tr || std::fabs(sg.dv) * std::hypot(tr->du, tr->dv) > std::fabs(tr->dv) * std::hypot(sg.du, sg.dv))) tr = &sg;
        if (!tr) continue;  // (every edge along the turn: such a face goes round, and leaves no gap)
        const double v0 = tr->v + 0.5 * tr->dv; double first = 1e300, dvFirst = 0;
        for (const Seg& sg : fu.segs) { if (!(std::fabs(sg.dv) > 0)) continue; const double t = wrap(v0 - sg.v) / sg.dv; if (!(t >= 0 && t < 1)) continue;
          double d = std::fmod(sg.u + t * sg.du - s, TAU); if (d < 0) d += TAU; if (d < first) { first = d; dvFirst = sg.dv; } }
        if (first < 1e300 && fu.sigma * dvFirst > 0) { inside = true; break; } }
      if (inside) continue;
      best = wdt; at = s; found = true; }
    if (!found) continue;
    O.ref = unitD(x0 * std::cos(at) + y0 * std::sin(at)); O.hasRef = true; ++R.turned;
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: out: torus %d: the turn starts at %.6f (the middle of a free part %.6f wide)\n", sf, at, best);
  }

  // ---- a sphere has its poles, and the half circle between them, where its faces are not
  // A SPHERICAL_SURFACE of a file is the same sphere whatever its placement: the axis says where the two poles are,
  // the reference direction where the half circle from pole to pole lies at which the turn starts and ends. A reader
  // that trims a face in the parameters of the sphere has to cut it at that half circle and to close it at a pole
  // it holds - and Rhino 8 fails with some such faces: it gives the WHOLE sphere as a closed Brep of its own, or a
  // face on both sides of a ring that goes round the axis, and the shell is left open (found on real parts with a
  // ball as the tool, 2026-12-21: 33 files of 603; the same files with the spheres turned are one closed solid each,
  // with the faces that were written and the volume of the solid. Of 784 files with spheres that Rhino read as
  // written, 241 had no ring across the half circle; of the 34 that it did not, none).
  // Until this date every sphere was written with its axis along z and its reference direction along x. Now: as it
  // was, where no edge of a face of the sphere comes within 0.05 of a radian of that half circle; else the first of
  // z, x and y as the axis that has a half circle so far from every edge - the middle of the widest part of the turn
  // that the edges leave -, else the best of 300 directions spread over the sphere. Where no half circle is free
  // (the faces' edges go round the sphere every way) it stays as it was, and is counted (TbStepReport::poleFaces).
  // Doubles, for the choice of two directions of the file only: chosen badly, it is still the same sphere.
  if (opt.poles) for (auto& kv : surfs) { OutSurface& O = kv.second; if (O.kind != 2) continue; const int sf = kv.first;
    const double TAU = 6.283185307179586476925286766559, want = 0.05; const D3 o{{O.ls.o[0], O.ls.o[1], O.ls.o[2]}};
    std::vector<std::vector<D3>> loops; bool whole = false;
    for (int f = 0; f < nF && !whole; ++f) { if (T.faces[(size_t)f].surf != sf) continue;
      if (rings[(size_t)f].empty()) { whole = true; break; }
      for (const Ring& r : rings[(size_t)f]) { std::vector<D3> q;
        for (const auto& xe : r.es) { std::vector<D3> P = OE[(size_t)xe.first].raw.P; if (!xe.second) std::reverse(P.begin(), P.end()); if (P.size() > 1) P.pop_back();
          for (const D3& g : P) { const D3 w = g - o; if (lenD(w) > 0 && std::isfinite(lenD(w))) q.push_back(unitD(w)); } }
        if (!q.empty()) loops.push_back(std::move(q)); } }
    if (whole || loops.empty()) continue;
    // with the axis p and the turn counted from e1: how near an edge comes to a pole (pole), how far the half circle
    // at the turn 0 is from every edge (at0; -1: an edge crosses it), the middle and half the width of the widest part of the turn that the edges leave
    struct Told { double pole, at0, mid, half; };
    auto tell = [&](const D3& p, const D3& e1) { const D3 e2 = crossD(p, e1); Told t{1e300, -1, 0, 0}; std::vector<std::pair<double, double>> cov;
      for (const std::vector<D3>& q : loops) for (size_t i = 0; i < q.size(); ++i) { const D3 &a = q[i], &b = q[(i + 1) % q.size()];
        t.pole = std::min(t.pole, std::acos(std::min(1.0, std::fabs(dotD(a, p)))));
        { const D3 n = crossD(a, b); const double nl = lenD(n);  // (... and the arc from a to b between its ends: where the pole, put into the plane of the arc, lies between them)
          if (nl > 1e-12) { const double h = dotD(p, n) / nl; const D3 m = p - n * (h / nl); const double u = dotD(crossD(a, m), n), w = dotD(crossD(m, b), n); if (lenD(m) > 1e-12 && ((u > 0 && w > 0) || (u < 0 && w < 0))) t.pole = std::min(t.pole, std::asin(std::min(1.0, std::fabs(h)))); } }
        const double la = std::atan2(dotD(a, e2), dotD(a, e1)); double d = std::fmod(std::atan2(dotD(b, e2), dotD(b, e1)) - la, TAU); if (d > 0.5 * TAU) d -= TAU; if (d <= -0.5 * TAU) d += TAU;
        double lo2 = std::fmod(std::min(la, la + d), TAU); if (lo2 < 0) lo2 += TAU; cov.push_back({lo2, lo2 + std::fabs(d)}); }
      std::sort(cov.begin(), cov.end()); std::vector<std::pair<double, double>> mg;
      for (int turnNo = 0; turnNo < 2; ++turnNo) for (const auto& c : cov) { const double a = c.first + turnNo * TAU, b = c.second + turnNo * TAU; if (!mg.empty() && a <= mg.back().second + 1e-9) mg.back().second = std::max(mg.back().second, b); else mg.push_back({a, b}); }
      for (size_t i = 0; i + 1 < mg.size(); ++i) { const double a = mg[i].second, b = mg[i + 1].first; if (!(a < TAU + 1e-9)) continue;
        if (0.5 * (b - a) > t.half) { t.half = 0.5 * (b - a); t.mid = 0.5 * (a + b); }
        for (double z : {0.0, TAU}) if (z > a && z < b) t.at0 = std::max(t.at0, std::min(z - a, b - z)); }
      return t; };
    const D3 ez{{0, 0, 1}}, ex{{1, 0, 0}}, ey{{0, 1, 0}};
    { const Told t = tell(ez, ex); if (std::min(t.pole, t.at0) >= want) continue; }  // (as it was)
    double best = -1; D3 bestAxis = ez, bestRef = ex;
    auto consider = [&](const D3& p, const D3& e1) { const Told t = tell(p, e1); const double sc = std::min(t.pole, t.half); if (sc > best) { best = sc; bestAxis = p; bestRef = unitD(e1 * std::cos(t.mid) + crossD(p, e1) * std::sin(t.mid)); } return sc; };
    if (consider(ez, ex) < want && consider(ex, ey) < want && consider(ey, ez) < want)
      for (int i = 0; i < 300; ++i) { const double z = 1 - 2 * (i + 0.5) / 300, r = std::sqrt(std::max(0.0, 1 - z * z)), a = i * 2.399963229728653; const D3 p{{r * std::cos(a), r * std::sin(a), z}}; consider(p, anyPerpD(p)); }
    if (!(best > 1e-3)) { ++R.poleFaces; continue; }
    O.axis = bestAxis; O.ref = bestRef; O.hasRef = true; ++R.aimed;
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: out: sphere %d: axis %.6f %.6f %.6f, the turn starts %.6f from every edge\n", sf, bestAxis[0], bestAxis[1], bestAxis[2], best);
  }

  // ================================================================================================ the text
  std::string out; int next = 1; char buf[256];
  auto add = [&](const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; };
  auto num = [&](double v) { std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); s.insert(e, "."); } return s; };
  auto ref = [](int i) { return "#" + std::to_string(i); };
  auto pt = [&](const D3& p) { return add("CARTESIAN_POINT('',(" + num(p[0]) + "," + num(p[1]) + "," + num(p[2]) + "))"); };
  auto dr = [&](const D3& d) { const D3 u = unitD(d); return add("DIRECTION('',(" + num(u[0]) + "," + num(u[1]) + "," + num(u[2]) + "))"); };
  auto placement = [&](const D3& o, const D3& z, const D3& x) { const int a = pt(o), b = dr(z), c = dr(x); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); };
  out += "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('geonel'),'2;1');\nFILE_NAME('" + name + ".step','2026-12-09T00:00:00',(''),(''),'geonel','geonel','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
  const int ctx = add("APPLICATION_CONTEXT('core data for automotive mechanical design processes')");
  add("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000," + ref(ctx) + ")");
  const int pctx = add("PRODUCT_CONTEXT(''," + ref(ctx) + ",'mechanical')");
  const int prod = add("PRODUCT('" + name + "','" + name + "','',(" + ref(pctx) + "))");
  const int pdf = add("PRODUCT_DEFINITION_FORMATION('',''," + ref(prod) + ")");
  const int pdc = add("PRODUCT_DEFINITION_CONTEXT('part definition'," + ref(ctx) + ",'design')");
  const int pd = add("PRODUCT_DEFINITION('design',''," + ref(pdf) + "," + ref(pdc) + ")");
  const int pds = add("PRODUCT_DEFINITION_SHAPE('',''," + ref(pd) + ")");
  const int lu = step_detail::writeLengthUnit(opt.length, add), au = add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))"), su = add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
  // The accuracy the file states, in its unit of length: how far its own parts may stand apart - an edge's curve
  // from the two surfaces, a vertex from its edges. Twice the largest of the distances measured here (the splines,
  // the conics, the analytic surfaces, the vertices, the two surfaces of an edge at its points: measured at points,
  // not bounded - hence twice), never less than 1e-9 of the size (the numbers themselves are doubles of 17 digits),
  // as ONE digit rounded up: no more is known. A reader may take it for the tolerance to work with, so it must not
  // be large either: Rhino 8 made the same Brep of a part of the size 0.08 m with 2e-10 m and with 1e-6 m here, a
  // looser one (edges 0.05 mm off, the volume 5e-5 off) with 1e-3 m, and an open shell with 1e-2 m (2026-12-09).
  { const double worst = std::max(std::max(std::max(R.splineError, R.conicError), std::max(R.surfaceError, R.vertexError)), R.pairError); double claim = std::max(2 * worst, 1e-9 * size);
    const double p10 = std::pow(10.0, std::floor(std::log10(claim))); claim = std::ceil(claim / p10 * (1 - 1e-12)) * p10; R.uncertainty = claim; std::snprintf(buf, sizeof buf, "%.0E", claim);
    std::string t = buf; const size_t e = t.find('E'); if (e != std::string::npos && t.find('.') == std::string::npos) t.insert(e, "."); std::snprintf(buf, sizeof buf, "%s", t.c_str()); }
  const int unc = add(std::string("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(") + buf + ")," + ref(lu) + ",'distance_accuracy_value','')");
  const int gctx = add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((" + ref(unc) + "))GLOBAL_UNIT_ASSIGNED_CONTEXT((" + ref(lu) + "," + ref(au) + "," + ref(su) + "))REPRESENTATION_CONTEXT('',''))");
  std::map<int, int> vref;
  auto vertexAt = [&](const D3& p) { ++R.vertices; return add("VERTEX_POINT(''," + ref(pt(p)) + ")"); };
  auto vertex = [&](int cls) { const auto it = vref.find(cls); if (it != vref.end()) return it->second; return vref[cls] = vertexAt(vpos.at(cls)); };
  auto edgeRef = [&](int e) {
    OutEdge& o = OE[(size_t)e]; if (o.ref >= 0) return o.ref;
    int cv;
    if (!o.spline && o.fit.kind == 0) { const int p0 = pt(o.fit.o), dd = dr(o.fit.x), vec = add("VECTOR(''," + ref(dd) + ",1.)"); cv = add("LINE(''," + ref(p0) + "," + ref(vec) + ")"); }
    else if (!o.spline && o.fit.kind == 1) cv = add("CIRCLE(''," + ref(placement(o.fit.o, o.fit.n, o.fit.x)) + "," + num(o.fit.ra) + ")");
    else if (!o.spline) cv = add("ELLIPSE(''," + ref(placement(o.fit.o, o.fit.n, o.fit.x)) + "," + num(o.fit.ra) + "," + num(o.fit.rb) + ")");
    else {
      const std::vector<D3>& P = o.S.P; const int N = (int)P.size() - 1; std::string pts, mults = "4", knots = "0.";
      for (int i = 0; i <= N; ++i) {
        if (i > 0) { D3 c1, c2; spanControls(P[(size_t)i - 1], o.S.Tg[(size_t)i - 1], P[(size_t)i], o.S.Tg[(size_t)i], c1, c2); pts += "," + ref(pt(c1)) + "," + ref(pt(c2)) + ","; mults += i < N ? ",3" : ",4"; knots += "," + num((double)i); }
        pts += ref(pt(P[(size_t)i]));
      }
      cv = add("B_SPLINE_CURVE_WITH_KNOTS('',3,(" + pts + "),.UNSPECIFIED.,.F.,.F.,(" + mults + "),(" + knots + "),.UNSPECIFIED.)");
    }
    int va, vb; if (o.closed) va = vb = vertexAt(o.S.P.front()); else { va = vertex(o.va); vb = vertex(o.vb); }
    ++R.edges; return o.ref = add("EDGE_CURVE(''," + ref(va) + "," + ref(vb) + "," + ref(cv) + ",.T.)");
  };
  std::map<int, int> surfRef;
  auto surfaceRef = [&](int s) {
    const auto it = surfRef.find(s); if (it != surfRef.end()) return it->second;
    const OutSurface& O = surfs.at(s); const LooseSurface& ls = O.ls; int id; const D3 o{{ls.o[0], ls.o[1], ls.o[2]}}, z{{ls.a[0], ls.a[1], ls.a[2]}};
    if (O.kind == 0) id = add("PLANE(''," + ref(placement(o, z, anyPerpD(z))) + ")");
    else if (O.kind == 1) id = add("CYLINDRICAL_SURFACE(''," + ref(placement(o, z, anyPerpD(z))) + "," + num(ls.r) + ")");
    else if (O.kind == 2) id = add("SPHERICAL_SURFACE(''," + ref(placement(o, O.hasRef ? O.axis : D3{0, 0, 1}, O.hasRef ? O.ref : D3{1, 0, 0})) + "," + num(ls.r) + ")");
    else if (O.kind == 3) id = add("CONICAL_SURFACE(''," + ref(placement(o, z, anyPerpD(z))) + "," + num(ls.r) + "," + num(ls.ang) + ")");
    else if (O.kind == 4) id = add("TOROIDAL_SURFACE(''," + ref(placement(o, z, O.hasRef ? O.ref : anyPerpD(z))) + "," + num(ls.r) + "," + num(ls.r2) + ")");
    else {
      const std::vector<BezierPatch>& S = T.surfaces[(size_t)s]; const int du = S[0].du, dv = S[0].dv;
      // (a surface that closes may start anywhere, range[d] = [s, s + n]: the pieces past its last patch are its first
      // patches again - `at` counts on, `i` is the patch -, their homogeneous points by the factor of the way round)
      struct Piece { int i; int at; double lo, hi; bool past; };  // patch i of a row or column, where it stands (the knots: at + lo, at + hi), the part [lo, hi] of it that is written
      auto pieces = [](double a, double b, int n) { std::vector<Piece> out; for (int i = (int)std::floor(a); i < b; ++i) { const double lo = std::max(a - i, 0.0), hi = std::min(b - i, 1.0); if (hi - lo > 1e-12) out.push_back(Piece{i % n, i, lo, hi, i >= n}); } return out; };
      const std::vector<Piece> pu = pieces(O.range[0][0], O.range[0][1], O.nu), pv = pieces(O.range[1][0], O.range[1][1], O.nv);
      if (pu.empty() || pv.empty()) throw BoolError("internal", "trimmed B-rep, STEP out: a free-form surface of which nothing is written");
      const int NU = (int)pu.size() * du + 1, NV = (int)pv.size() * dv + 1;
      std::vector<H4> net((size_t)NU * NV);
      for (size_t i = 0; i < pu.size(); ++i) for (size_t j = 0; j < pv.size(); ++j) { const int p = O.grid[(size_t)pu[i].i * O.nv + pv[j].i]; BezierPatch B = S[(size_t)p];
        if (pu[i].lo > 0 || pu[i].hi < 1 || pv[j].lo > 0 || pv[j].hi < 1) { const Q lo2[2] = {Q::fromDouble(pu[i].lo), Q::fromDouble(pv[j].lo)}, hi2[2] = {Q::fromDouble(pu[i].hi), Q::fromDouble(pv[j].hi)}; B = partOf(B, lo2, hi2); }
        Q sc = O.scale[(size_t)p]; if (pu[i].past) sc = sc * O.wrap[0]; if (pv[j].past) sc = sc * O.wrap[1];
        for (int a = 0; a <= du; ++a) for (int b = 0; b <= dv; ++b) { H4 h = B.at(a, b); for (int c = 0; c < 4; ++c) h[c] = h[c] * sc; net[(size_t)((int)i * du + a) * NV + ((int)j * dv + b)] = h; } }
      bool rational = false; for (const H4& h : net) if (h[3] != net[0][3]) rational = true;
      bool closedU = true, closedV = true;
      for (int b = 0; b < NV && closedU; ++b) if (!nsolid_detail::samePoint(net[(size_t)b], net[(size_t)(NU - 1) * NV + b])) closedU = false;
      for (int a = 0; a < NU && closedV; ++a) if (!nsolid_detail::samePoint(net[(size_t)a * NV], net[(size_t)a * NV + NV - 1])) closedV = false;
      std::string cps, ws;
      for (int a = 0; a < NU; ++a) { cps += (a ? ",(" : "("); ws += (a ? ",(" : "(");
        for (int b = 0; b < NV; ++b) { const H4& h = net[(size_t)a * NV + b]; const D3 c{{(h[0] / h[3]).toDouble(), (h[1] / h[3]).toDouble(), (h[2] / h[3]).toDouble()}}; cps += (b ? "," : "") + ref(pt(c)); ws += (b ? "," : "") + num((h[3] / net[0][3]).toDouble()); }
        cps += ")"; ws += ")"; }
      auto knotsOf = [&](const std::vector<Piece>& ps, int d, std::string& mu, std::string& kn) { const int n = (int)ps.size(); mu = "("; kn = "("; for (int k = 0; k <= n; ++k) { mu += (k ? "," : "") + std::to_string(k == 0 || k == n ? d + 1 : d); kn += (k ? "," : "") + num(k == 0 ? ps[0].at + ps[0].lo : ps[(size_t)k - 1].at + ps[(size_t)k - 1].hi); } mu += ")"; kn += ")"; };
      std::string mu, ku, mv, kv; knotsOf(pu, du, mu, ku); knotsOf(pv, dv, mv, kv);
      const std::string deg = std::to_string(du) + "," + std::to_string(dv), flags = std::string(",.UNSPECIFIED.,") + (closedU ? ".T.," : ".F.,") + (closedV ? ".T.," : ".F.,") + ".F.", kn = mu + "," + mv + "," + ku + "," + kv + ",.UNSPECIFIED.";
      if (!rational) id = add("B_SPLINE_SURFACE_WITH_KNOTS(''," + deg + ",(" + cps + ")" + flags + "," + kn + ")");
      else id = add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(" + deg + ",(" + cps + ")" + flags + ") B_SPLINE_SURFACE_WITH_KNOTS(" + kn + ") GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())");
    }
    return surfRef[s] = id;
  };
  // the area a ring goes round, as a vector (its points in the order the ring runs)
  auto ringArea = [&](int f, int k) { D3 A{{0, 0, 0}}; std::vector<D3> poly;
    for (const auto& x : rings[(size_t)f][(size_t)k].es) { std::vector<D3> q = OE[(size_t)x.first].S.P; if (!x.second) std::reverse(q.begin(), q.end()); poly.insert(poly.end(), q.begin(), q.end()); }
    for (size_t i = 0; i < poly.size(); ++i) A = A + crossD(poly[i] - poly[0], poly[(i + 1) % poly.size()] - poly[0]) * 0.5;
    return A; };
  auto shellRef = [&](int root, bool isVoid) {
    std::string faces;
    for (int r = 0; r < nR; ++r) { if (sfind(r) != root) continue;
      const Region& G = regions[(size_t)r]; const TbFace& F = T.faces[(size_t)G.face]; const OutSurface& O = surfs.at(F.surf); std::string bounds;
      // (the outer bound of a flat region: the ring that goes round the most area, seen from outside)
      int outerRing = -1;
      if (O.kind == 0 && !G.rings.empty()) { const D3 nrm = D3{O.ls.a[0], O.ls.a[1], O.ls.a[2]} * (double)F.sign; double best = 0;
        for (int k : G.rings) { const double a = dotD(ringArea(G.face, k), nrm); if (a > best) { best = a; outerRing = k; } }
        if (outerRing < 0) throw noWrite("a flat face without an outer ring (no ring runs round it to the left)"); }
      std::vector<int> order; if (outerRing >= 0) order.push_back(outerRing); for (int k : G.rings) if (k != outerRing) order.push_back(k);
      for (int k : order) { std::string oes;
        for (const auto& x : rings[(size_t)G.face][(size_t)k].es) { const int ec = edgeRef(x.first); const int oe = add("ORIENTED_EDGE('',*,*," + ref(ec) + (x.second ? ",.T.)" : ",.F.)")); oes += (oes.empty() ? "" : ",") + ref(oe); }
        const int lp = add("EDGE_LOOP('',(" + oes + "))");
        const int fb = add(std::string(k == outerRing ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(lp) + (isVoid ? ",.F.)" : ",.T.)")); bounds += (bounds.empty() ? "" : ",") + ref(fb); }
      if (G.rings.empty()) {  // a whole sphere or torus: a point as its only bound
        double X[3]; C.D(F.surf, 0).eval(0.5, 0.5, X); const int v = vertexAt(D3{X[0], X[1], X[2]}), vl = add("VERTEX_LOOP(''," + ref(v) + ")"), fb = add("FACE_BOUND(''," + ref(vl) + ",.T.)"); bounds = ref(fb); }
      const bool same = (F.sign > 0) != O.flip;
      const int sf = surfaceRef(F.surf), af = add("ADVANCED_FACE('',(" + bounds + ")," + ref(sf) + ((same != isVoid) ? ",.T.)" : ",.F.)"));
      faces += (faces.empty() ? "" : ",") + ref(af); ++R.faces;
    }
    return add("CLOSED_SHELL('',(" + faces + "))");
  };
  std::vector<int> outerShells, voidShells;
  for (int r : outer) outerShells.push_back(shellRef(r, false));
  for (int r : voids) voidShells.push_back(shellRef(r, true));
  std::string items = ref(placement(D3{0, 0, 0}, D3{0, 0, 1}, D3{1, 0, 0}));
  if (voidShells.empty()) for (int s : outerShells) items += "," + ref(add("MANIFOLD_SOLID_BREP('" + name + "'," + ref(s) + ")"));
  else { std::string vs; for (int s : voidShells) { const int os = add("ORIENTED_CLOSED_SHELL('',*," + ref(s) + ",.F.)"); vs += (vs.empty() ? "" : ",") + ref(os); } items += "," + ref(add("BREP_WITH_VOIDS('" + name + "'," + ref(outerShells[0]) + ",(" + vs + "))")); }
  const int shape = add("ADVANCED_BREP_SHAPE_REPRESENTATION('',(" + items + ")," + ref(gctx) + ")");
  add("SHAPE_DEFINITION_REPRESENTATION(" + ref(pds) + "," + ref(shape) + ")");
  out += "ENDSEC;\nEND-ISO-10303-21;\n";
  R.solids = voidShells.empty() ? outerShells.size() : 1; R.voids = voidShells.size();
  if (rep) *rep = R;
  return out;
}

// A solid of either kind as the text of a STEP file: a MixedSolid by writeStep (step.hpp), a TbSolid by tbWriteStep.
// rep (when asked for) is filled in for a TbSolid only.
inline std::string anyWriteStep(const AnySolid& s, const std::string& name = "part", TbStepReport* rep = nullptr, const TbStepOptions& opt = TbStepOptions()) {
  if (rep) *rep = TbStepReport();
  if (s.empty()) throw BoolError("input", "STEP out: an empty solid (nothing to write)");
  return s.isTb() ? tbWriteStep(s.tb(), name, rep, opt) : writeStep(s.mixed(), name, opt.length);
}

// A file that tbWriteStep wrote of T, READ BACK by the kernel's own reader and held against T: the referee of the
// writer that needs no other system (2026-12-21). What is asked: every solid of the file is read; as many faces as
// were written (rep, of the same call of tbWriteStep); the volume, within 1e-6 of T's (the reader puts numbers of a
// file right within its own tolerances: 1e-8 was seen on real parts between a solid and its file read back); and
// `points` points of the box of T - rational, the same for the same box - are inside the one exactly when they are
// inside the other (tbPointInSolid of both, exact; a point of which either is not told is not counted; asking stops
// after pointSeconds).
//   verdict  1: read back as the same solid, by all that was asked.
//            0: NOT READ BACK - the reader refused the file or a solid of it. No verdict: the reader refuses solids
//               that are right (tangent edges it cannot place, 33 of 870 files of real parts on 2026-12-21), and it
//               refused the one wrong file that the writer is known to have written (see the regions, above).
//           -1: read back as ANOTHER solid: the file is wrong, or the reader is. Never to be passed on unseen.
// It costs what reading costs - on the 870 files of real parts the reading took 15 times as long as the writing
// (median 2 s, the longest 290 s) -, so tbWriteStep does not do it by itself: the tools that write files for others
// do (tools/tb/tb_pair_out.cpp, TB_BACK; tools/tb/tb_out_step.cpp), and the tests.
struct TbStepBack { int verdict = 0; std::string why; size_t solids = 0, read = 0, faces = 0; double volume = 0, rel = 0; int asked = 0, told = 0, wrong = 0; double seconds = 0, pointSeconds = 0; };
inline TbStepBack tbStepReadBack(const TbSolid& T, const std::string& text, const TbStepReport& rep, int points = 16, double pointSeconds = 20) {
  TbStepBack B; const auto t0 = std::chrono::steady_clock::now();
  auto since = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
  std::vector<TbRead> back;
  try { back = tbSolidsOfStepAny(text); } catch (const std::exception& e) { B.why = std::string("the file is not read: ") + e.what(); B.seconds = since(); return B; }
  B.solids = back.size();
  for (const TbRead& r : back) { if (!r.ok) { if (B.why.empty()) B.why = r.tb.why + (r.tb.whyTangent.empty() ? "" : " | with tangent edges: " + r.tb.whyTangent); continue; }
    ++B.read; B.volume += tbVolume(r.solid).mean(); B.faces += tbCounts(r.solid).faces; }
  if (back.empty() || B.read != back.size()) { if (B.why.empty()) B.why = "no solid in the file"; B.seconds = since(); return B; }
  const double v = tbVolume(T).mean(); B.rel = std::fabs(B.volume - v) / std::fabs(v); char buf[200];
  if (B.faces != rep.faces) { std::snprintf(buf, sizeof buf, "%zu faces written, %zu read back", rep.faces, B.faces); B.verdict = -1; B.why = buf; B.seconds = since(); return B; }
  if (!(B.rel <= 1e-6)) { std::snprintf(buf, sizeof buf, "the volume read back is %.17g, the solid's %.17g", B.volume, v); B.verdict = -1; B.why = buf; B.seconds = since(); return B; }
  const double p0 = since(); unsigned long long seed = 0x9E3779B97F4A7C15ull;
  for (int i = 0; i < points && since() - p0 < pointSeconds; ++i) { V3 p(Q(0), Q(0), Q(0)); double pd[3];
    for (int k = 0; k < 3; ++k) { seed = seed * 6364136223846793005ull + 1442695040888963407ull; const double t = (double)((seed >> 33) % 1021 + 1) / 1023.0; pd[k] = rep.lo[k] + (rep.hi[k] - rep.lo[k]) * t; p[k] = Q::fromDouble(pd[k]); }
    ++B.asked; int a = -1, b = 0;
    try { a = tbPointInSolid(T, p); for (const TbRead& r : back) b = std::max(b, tbPointInSolid(r.solid, p)); } catch (const BoolError& e) { if (e.stage == "internal") throw; continue; } catch (const std::runtime_error&) { continue; }
    ++B.told; if (a != b) { ++B.wrong; if (B.why.empty()) { std::snprintf(buf, sizeof buf, "the point %.17g, %.17g, %.17g is %s the solid and %s the file read back", pd[0], pd[1], pd[2], a ? "inside" : "outside", b ? "inside" : "outside"); B.why = buf; } } }
  B.pointSeconds = since() - p0; B.verdict = B.wrong ? -1 : 1; B.seconds = since(); return B;
}

}  // namespace geonel::exact
