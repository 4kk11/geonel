// fast/fb_moments.hpp — centroids and moments of a solid, of faces, of what flat closed curves enclose
// (Rhino: VolumeCentroid, VolumeMoments, AreaCentroid, AreaMoments, Hydrostatics).
//
//   MassProps volumeMoments(S)        of the inside of a closed solid
//   MassProps areaMoments(S)          of the faces of a solid or a sheet (thin plates of one thickness)
//   MassProps wireAreaMoments(paths)  of the flat regions inside closed curves (fb_cap.hpp, planarSheets: what lies within another is a hole)
//   MassProps together(list)          several of them as one
//   .m the volume or the area, .c the centroid, .s the second moments about the centroid (the integrals of x x, y y, z z, x y, y z, z x)
//   .about(p)                         the second moments about another point
//   .inertia(p)                       the matrix of inertia about axes through p, along x, y, z: xx = the integral of y y + z z, xy = that of x y, ...
//   .principal(axes, moments)         the axes about which there are no products, the least moment of inertia first
//   Floating afloat(S, z)             a solid in water up to the height z: what is displaced, where its centre is, the plane of the water
//
// How. By the divergence theorem every one of them is an integral over the faces, and that one an integral along their edges: the machinery of
// the volume (fb_volume.hpp, measureAnew) with other densities. Taken about a point in the middle of the body, then brought to the centroid.
#pragma once
#include "fb_cap.hpp"
#include "fb_split.hpp"

namespace fb {

struct MassProps {
  double m = 0; P3 c; std::array<double, 6> s{};
  std::array<double, 6> about(const P3& p) const { const P3 d = c - p; return {s[0] + m * d.x * d.x, s[1] + m * d.y * d.y, s[2] + m * d.z * d.z, s[3] + m * d.x * d.y, s[4] + m * d.y * d.z, s[5] + m * d.z * d.x}; }
  std::array<double, 6> inertia(const P3& p) const { const auto q = about(p); return {q[1] + q[2], q[2] + q[0], q[0] + q[1], q[3], q[4], q[5]}; }
  void principal(P3 axes[3], double moments[3]) const {  // turned till nothing is left beside the diagonal (Jacobi)
    double A[3][3] = {{s[0], s[3], s[5]}, {s[3], s[1], s[4]}, {s[5], s[4], s[2]}}, V[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; for (int it = 0; it < 60; ++it) { int p = 0, q = 1; for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) if (std::fabs(A[i][j]) > std::fabs(A[p][q])) { p = i; q = j; } if (std::fabs(A[p][q]) <= 1e-17 * (std::fabs(A[0][0]) + std::fabs(A[1][1]) + std::fabs(A[2][2]))) break;
      const double w = 0.5 * std::atan2(2 * A[p][q], A[p][p] - A[q][q]), co = std::cos(w), si = std::sin(w); for (int k = 0; k < 3; ++k) { const double x = A[k][p], y = A[k][q]; A[k][p] = co * x + si * y; A[k][q] = co * y - si * x; } for (int k = 0; k < 3; ++k) { const double x = A[p][k], y = A[q][k]; A[p][k] = co * x + si * y; A[q][k] = co * y - si * x; } for (int k = 0; k < 3; ++k) { const double x = V[k][p], y = V[k][q]; V[k][p] = co * x + si * y; V[k][q] = co * y - si * x; } }
    int o[3] = {0, 1, 2}; std::sort(o, o + 3, [&](int a, int b) { return A[a][a] > A[b][b]; }); const double all = A[0][0] + A[1][1] + A[2][2]; for (int i = 0; i < 3; ++i) { axes[i] = unit({V[0][o[i]], V[1][o[i]], V[2][o[i]]}); moments[i] = all - A[o[i]][o[i]]; } axes[2] = cross(axes[0], axes[1]); } };

inline MassProps together(const std::vector<MassProps>& l) { MassProps r; for (const MassProps& q : l) { r.m += q.m; r.c = r.c + q.c * q.m; } if (r.m == 0) return r; r.c = r.c * (1 / r.m); for (const MassProps& q : l) { const auto a = q.about(r.c); for (size_t i = 0; i < 6; ++i) r.s[i] += a[i]; } return r; }

namespace fmom {

// 0 x . N (three times the volume), 1 |N|, 2 the area in (u, v), 3 .. 11 the volume with x y z xx yy zz xy yz zx, 12 .. 20 the area with them
struct Form {
  static constexpr int N = 21, W = 21, LOOK[15] = {0, 1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}; static double scale(int k, double size) { return k == 0 ? 1 : k == 1 ? size : k < 6 ? 1 / size : k < 12 ? 1 / (size * size) : k < 15 ? 1 : 1 / size; }
  const Surf& s; const P3 c; const bool turned; double from = 0; Form(const Surf& s_, const P3& c_, bool turned_, bool) : s(s_), c(c_), turned(turned_) {}

  void density(double u, double v, double w, double o[N]) const {
    P3 d[5]; const P3 x = s.eval(u, v, d) - c, n = cross(d[0], d[1]); const double h = w * dot(x, n), a = w * norm(n); o[0] += h; o[1] += a; o[2] += w; const double p[9] = {x.x, x.y, x.z, x.x * x.x, x.y * x.y, x.z * x.z, x.x * x.y, x.y * x.z, x.z * x.x}; for (int i = 0; i < 9; ++i) { o[3 + i] += h * p[i] * (i < 3 ? 0.25 : 0.2); o[12 + i] += a * p[i]; } }
  // the places between a and b where one polynomial (or a quarter of a turn) goes over into the next
  static std::vector<double> cuts(const Surf& s, bool alongU, double a, double b) {
    std::vector<double> r{a}; if (s.kind == Surf::BSpline) { const Knots& k = alongU ? s.ku : s.kv; const double T = k.hi() - k.lo(); const bool shut = alongU ? s.closedU : s.closedV; for (double z = shut ? std::floor((a - k.lo()) / T) : 0; z <= (shut ? std::floor((b - k.lo()) / T) : 0); z += 1) for (int i = k.deg; i <= k.count(); ++i) { const double t = k.t[(size_t)i] + z * T; if (t > r.back() + 1e-12 * T && t < b - 1e-12 * T) r.push_back(t); } }
    else if (s.kind != Surf::Plane && (alongU || s.kind == Surf::Sphere || s.kind == Surf::Torus)) { const int n = (int)std::ceil((b - a) / 0.8); for (int i = 1; i < n; ++i) r.push_back(a + (b - a) * i / n); } r.push_back(b); return r; }
  static int points(const Surf& s, bool alongU) { if (s.kind != Surf::BSpline) return s.kind == Surf::Plane || (!alongU && (s.kind == Surf::Cylinder || s.kind == Surf::Cone)) ? 4 : 12; const int d = alongU ? s.ku.deg : s.kv.deg; return std::min(23, s.w.empty() ? (5 * d) / 2 + 4 : 3 * d + 8); }

  mutable int side = 0;  // as in fvol::Form: at a knot, which side of it is meant
  void sided(int x) const { side = x; }
  bool corner(double u, double v) const { return s.kind == Surf::BSpline && fvol::atKnot(turned ? s.kv : s.ku, turned ? s.closedV : s.closedU, turned ? v : u); }
  void at(double u, double v, double o[N]) const {
    for (int i = 0; i < N; ++i) o[i] = 0; if (side && corner(u, v)) { const Knots& K = turned ? s.kv : s.ku; double& x = turned ? v : u; fvol::atKnot(K, turned ? s.closedV : s.closedU, x, &x); x += side * 1e-12 * (K.hi() - K.lo()); } const double t = turned ? u : v; double a = std::min(from, t), b = std::max(from, t); if (!(b > a)) return; const std::vector<double> k = cuts(s, turned, a, b); const int n = points(s, turned); const std::vector<double>&gx = fvol::gaussTable().x[n], &gw = fvol::gaussTable().w[n]; const double sg = t < from ? -1 : 1;
    for (size_t i = 0; i + 1 < k.size(); ++i) for (int g = 0; g < n; ++g) { const double y = k[i] + (k[i + 1] - k[i]) * gx[(size_t)g]; density(turned ? y : u, turned ? v : y, sg * gw[(size_t)g] * (k[i + 1] - k[i]), o); } }
  void whole(double o[N]) const {
    for (int i = 0; i < N; ++i) o[i] = 0; const bool free = s.kind == Surf::BSpline; const double u0 = free ? s.ku.lo() : 0, u1 = free ? s.ku.hi() : TWO_PI, v0 = free ? s.kv.lo() : s.kind == Surf::Sphere ? -0.5 * PI : 0, v1 = free ? s.kv.hi() : s.kind == Surf::Sphere ? 0.5 * PI : TWO_PI; const std::vector<double> a = cuts(s, true, u0, u1), b = cuts(s, false, v0, v1); const int n = points(s, true), m = points(s, false);
    for (size_t i = 0; i + 1 < a.size(); ++i) for (size_t j = 0; j + 1 < b.size(); ++j) for (int g = 0; g < n; ++g) for (int h = 0; h < m; ++h) density(a[i] + (a[i + 1] - a[i]) * fvol::gaussTable().x[n][(size_t)g], b[j] + (b[j + 1] - b[j]) * fvol::gaussTable().x[m][(size_t)h], (a[i + 1] - a[i]) * (b[j + 1] - b[j]) * fvol::gaussTable().w[n][(size_t)g] * fvol::gaussTable().w[m][(size_t)h], o); } };

inline MassProps from(double m, const double* p, const P3& c) { MassProps r; r.m = m; if (m == 0) { r.c = c; return r; } const P3 d = P3{p[0], p[1], p[2]} * (1 / m); r.c = c + d; r.s = {p[3] - m * d.x * d.x, p[4] - m * d.y * d.y, p[5] - m * d.z * d.z, p[6] - m * d.x * d.y, p[7] - m * d.y * d.z, p[8] - m * d.z * d.x}; return r; }
inline void sum(const Solid& S, double A[Form::N], P3& c) {
  if (S.f.empty()) throw FastError("input", "there is nothing to measure"); const Box b = fvol::edgeBox(S); c = (b.lo + b.hi) * 0.5; const double size = b.size(); if (!(size > 0)) throw FastError("input", "there is nothing to measure"); std::vector<std::array<double, Form::N>> q(S.f.size()); std::vector<std::string> bad(S.f.size());
  auto one = [&](size_t i) { const fvol::FaceMeasure m = fvol::measureAnew<Form>(S, S.f[i], c, size, true, 1e-12, q[i].data()); if (!m.ok) bad[i] = m.why; if (S.f[i].flip) for (int k = 12; k < 21; ++k) q[i][(size_t)k] = -q[i][(size_t)k]; if (S.f[i].flip) q[i][1] = -q[i][1]; }; if (par::threads() > 1 && S.f.size() > 1) par::each(S.f.size(), one); else for (size_t i = 0; i < S.f.size(); ++i) one(i);
  for (int k = 0; k < Form::N; ++k) { A[k] = 0; for (const auto& x : q) A[k] += x[(size_t)k]; } for (const std::string& w : bad) if (!w.empty()) throw FastError("check", "a face cannot be measured: " + w); }
inline bool shut(const Solid& S) { std::vector<int> u(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++u[(size_t)h.e]; for (int k : u) if (k == 1) return false; return !S.f.empty(); }

}  // namespace fmom

inline MassProps volumeMoments(const Solid& S) { if (!fmom::shut(S)) throw FastError("sheet", "only a closed solid has a volume"); double A[fmom::Form::N]; P3 c; fmom::sum(S, A, c); MassProps r = fmom::from(A[0] / 3, A + 3, c); if (!(r.m > 0)) throw FastError("check", "the solid has no volume, or is inside out"); return r; }
inline MassProps areaMoments(const Solid& S) { double A[fmom::Form::N]; P3 c; fmom::sum(S, A, c); return fmom::from(A[1], A + 12, c); }
inline MassProps wireAreaMoments(const std::vector<Path>& l) { std::vector<MassProps> r; CapOptions c; c.doubled = true; for (const Solid& s : planarSheets(l, c)) r.push_back(areaMoments(s)); if (r.empty()) throw FastError("input", "no flat closed curve"); return together(r); }

// water: the flat faces at its height, wet: the faces below it (their area)
struct Floating { MassProps body, water; double wet = 0, volume = 0; };
inline Floating afloat(const Solid& S, double z) {
  Floating F; F.volume = fastVolume(S); const Box b = [&] { Box q; for (int f = 0; f < (int)S.f.size(); ++f) { const Box x = faceBox(S, f); q.add(x.lo); q.add(x.hi); } return q; }(); const double size = b.size(), tol = 1e-7 * size; std::vector<Solid> under; if (z >= b.hi.z - tol && S.f.size()) under.push_back(S); else { if (z <= b.lo.z + tol) throw FastError("miss", "the solid stands above the water"); Frame f; f.o = {0.5 * (b.lo.x + b.hi.x), 0.5 * (b.lo.y + b.hi.y), z}; const double r = size; Solid P; const P3 p[4] = {f.at(-r, -r, 0), f.at(r, -r, 0), f.at(r, r, 0), f.at(-r, r, 0)}; for (const P3& q : p) P.v.push_back({q, 0}); Face w; w.s.kind = Surf::Plane; w.s.f = f; Ring g; for (int i = 0; i < 4; ++i) { P.e.push_back(lineEdge(i, (i + 1) % 4, p[i], p[(i + 1) % 4])); g.h.push_back({i, false}); } w.rings = {g}; P.f.push_back(w);
    for (SplitPart& q : fastSplit(S, P)) { bool low = false; if (q.side == 0) low = areaMoments(q.s).c.z < z; else low = q.side < 0; if (low) under.push_back(std::move(q.s)); } if (under.empty()) throw FastError("miss", "nothing of the solid is under water"); }
  std::vector<MassProps> body, water; for (const Solid& u : under) { body.push_back(volumeMoments(u)); Solid w = u, d = u; auto flat = [&](const Face& f) { if (f.s.kind != Surf::Plane || std::fabs(std::fabs(f.s.f.z.z) - 1) > 1e-9) return false; const double up = f.s.f.z.z * (f.flip ? -1 : 1); return up > 0 && std::fabs(f.s.f.o.z - z) <= 10 * tol; }; w.f.clear(); d.f.clear(); for (const Face& f : u.f) (flat(f) ? w : d).f.push_back(f); if (!w.f.empty() && under.size() && z < b.hi.z - tol) { ftidy::compact(w); water.push_back(areaMoments(w)); } else if (!w.f.empty()) d = u; if (!d.f.empty()) { ftidy::compact(d); F.wet += areaMoments(d).m; } }
  F.body = together(body); F.water = together(water); return F; }

}  // namespace fb
