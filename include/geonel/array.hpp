// fast/fb_array.hpp — where copies go when a thing is set out in rows, in a line, round an axis (Rhino: Array, ArrayLinear, ArrayPolar). Along curves and on faces: fb_place.hpp.
//
//   gridPlaces(nx, ny, nz, step, fill, f)     nx x ny x nz of them along the axes of f, x first, then y, then z. step: from one to the next; fill: step is all the way, from the first to the last
//   rowPlaces(n, way, fill)                   n in a line. way: from one to the next; fill: from the first to the last
//   ringPlaces(o, axis, n, options)           n round the axis through o
//   laid(things, places)                      the copies: for every place all the things (solids and sheets, or curves)
//
// Every place is a rigid move as moved() of fb_make.hpp takes it; the first is none (the thing where it stands). Refused (FastError): input
#pragma once
#include "fb_place.hpp"
#include "fb_wire.hpp"

namespace fb {

struct RingOptions { double angle = TWO_PI; bool each = false; double rise = 0; bool turn = true; P3 about; };
// angle, radians: from the first to the last, or all the way round (then the first is not given twice). each: from one to the next. rise: along the axis from one to the next.
// turn: they turn as they go; else they keep the way they face, and `about` (their middle) goes round

namespace farray {
inline Frame shift(const P3& d) { return {d, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; }
inline double part(double step, int i, int n, bool fill) { return fill ? (n > 1 ? step * i / (n - 1) : 0) : step * i; }
inline void count(double n) { if (!(n >= 1) || n > 100000) throw FastError("input", "from one to 100000 places"); }
}  // namespace farray

inline std::vector<Frame> gridPlaces(int nx, int ny, int nz, const P3& step, bool fill = false, const Frame& f = {}) {
  using namespace farray; for (int n : {nx, ny, nz}) count(n); count((double)nx * ny * nz); if (!std::isfinite(dot(step, step))) throw FastError("input", "a distance is missing"); std::vector<Frame> r; for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) r.push_back(shift(f.x * part(step.x, i, nx, fill) + f.y * part(step.y, j, ny, fill) + f.z * part(step.z, k, nz, fill))); return r; }

inline std::vector<Frame> rowPlaces(int n, const P3& way, bool fill = false) { using namespace farray; count(n); if (!(norm(way) > 0) || !std::isfinite(norm(way))) throw FastError("input", "a direction is missing"); std::vector<Frame> r; for (int i = 0; i < n; ++i) r.push_back(shift(way * part(1, i, n, fill))); return r; }

inline std::vector<Frame> ringPlaces(const P3& o, const P3& axis, int n, const RingOptions& opt = {}) {
  farray::count(n); if (!(norm(axis) > 0) || !std::isfinite(opt.angle + opt.rise)) throw FastError("input", "an axis is missing"); const P3 z = unit(axis); const bool whole = std::fabs(opt.angle) >= TWO_PI * (1 - 1e-12); const double a = opt.each ? opt.angle : whole ? opt.angle / n : n > 1 ? opt.angle / (n - 1) : 0; std::vector<Frame> r;
  for (int i = 0; i < n; ++i) { const double c = std::cos(a * i), s = std::sin(a * i); auto t = [&](const P3& v) { return i ? v * c + cross(z, v) * s + z * (dot(z, v) * (1 - c)) : v; }; const P3 up = z * (opt.rise * i); if (opt.turn) r.push_back({o - t(o) + up, t({1, 0, 0}), t({0, 1, 0}), t({0, 0, 1})}); else r.push_back(farray::shift(o + t(opt.about - o) - opt.about + up)); } return r; }

inline std::vector<Solid> laid(const std::vector<Solid>& s, const std::vector<Frame>& f) { std::vector<Solid> r; for (const Frame& q : f) for (const Solid& x : s) r.push_back(moved(x, q)); return r; }
inline std::vector<Path> laid(const std::vector<Path>& s, const std::vector<Frame>& f) { std::vector<Path> r; for (const Frame& q : f) for (const Path& x : s) r.push_back(movedWire(x, q)); return r; }

}  // namespace fb
