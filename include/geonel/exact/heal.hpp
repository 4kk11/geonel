// heal.hpp — taking in data that is not exact (M6, first step): solids with planar faces whose corners are given in
// doubles, each face with its own copy of the corners, so that neighbouring faces do not quite meet.
//
// What counts as the right answer (decided 2026-11-30, docs/DECISIONS.md):
//   The file is taken at its word for the TOPOLOGY (which faces there are, in which order their corners come, which
//   corners of different faces are the same point - those closer together than the tolerance) and for the SURFACES up
//   to the tolerance. The exact solid is then built from the surfaces alone:
//     1. every face gets an exact plane: the plane fitted to its corners, moved - within the tolerance - to the plane
//        with the simplest rational coefficients (designed parts have such planes; noise does not);
//     2. every corner is the exact intersection point of the planes of the faces that meet there;
//     3. the result must be a closed solid whose corners all lie within the tolerance of the corners in the file.
//   If the planes that meet in a corner do not pass through one point exactly, or a corner would have to move further
//   than the tolerance, the data is refused with BoolError("heal") and a description of the place - it is never
//   patched up silently. The gaps disappear by construction: an edge is where two exact planes meet.
#pragma once
#include "curved.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>

namespace geonel::exact {

struct LooseFace { std::vector<std::vector<std::array<double, 3>>> loops; };  // loops[0]: the outer loop, counter-clockwise seen from outside
struct LooseSolid { std::vector<LooseFace> faces; };
struct HealReport {
  size_t corners = 0, points = 0;  // corners in the file, and the different points they were welded to
  double maxMove = 0;              // the furthest that a corner of the file lies from its exact point
  double maxGap = 0;               // the widest distance between two corners of the file that were taken as one point
  size_t snapped = 0;              // faces whose plane has coefficients with denominators up to 1000 (a sign of a designed plane)
};

namespace heal_detail {
// the simplest rational within tol of x
inline Q simplestNear(double x, double tol) {
  if (std::fabs(x) <= tol) return Q(0);
  return AlgReal::simplestBetween(Q::fromDouble(x - tol), Q::fromDouble(x + tol));
}
// A LENGTH that a file states - a radius, a coordinate of a centre, the offset of a plane - as an exact number
// (docs/DESIGN.md "読み込みの許容差"; docs/DECISIONS.md 2026-12-22):
//   1. a short decimal number, with or without noise on it - 0.003, 0.0030000000001124 (Rhino's fit of a ball of
//      3 mm), -0.088899999999998994, 0.00025000000000004 (real parts), 5.0000000435 (a file with noise of 1e-7,
//      read at the tolerance 1e-5) - is that decimal number: the number of d digits next to x, the first of
//      d = 1 .. 9 that is within tol AND within 10^-(d+3) of x itself - a thousand times nearer than a number of d
//      digits lies to a double by chance (all d together: about one double in a hundred passes by chance, and is
//      then taken as a decimal number within tol of it - which is all that 3 promises either).
//   2. else the number the file wrote, where it wrote a decimal number of at most 12 digits: a STEP file is text,
//      and such a number is the only one of 12 digits that reads as this double (decimalOf: the double printed with
//      12 digits reads back as itself). 0.0116056680 (ABC writes metres with ten decimals), 0.4866996790 are such
//      numbers. Taken as it stands - a rational with a power of ten below - whatever the tolerance.
//   3. any other - the result of a computation: the simplest rational within tol, as before.
// 1 comes before 2 because the tolerance says how much of the file is noise: a file whose numbers were shaken by
// 1e-7 and written with ten digits has "decimal numbers" too, and they are 5 and 3, not 5.0000000435 (tests_step:
// the solid read back is the solid written). A decimal number of the file is moved by 1 only where one of at least
// three digits fewer lies within the tolerance of it.
// Why 1 at all: "the simplest rational" is the one with the smallest denominator, and next to a short decimal there is
// often one - 1/3999 beside 0.00025 = 1/4000, 113/1271 beside 0.0889, 2/667 beside 0.003 - within the tolerance. A
// plate of 38.1 mm, 2.7 m long, was read 6 micrometres thicker (ABC 00000429: the volume 3e-4 off), every fillet of
// 0.25 mm of a part of 30 mm with the radius 1/3999.
// Until 2026-12-22 every length went by 3 alone, and the simplest rational within a quarter of the tolerance of
// reading is not the number of the file as soon as something simpler lies in that width: 0.011605668 was read as
// 0.01160541586... (6/517). Of the 1193 solids of the corpus of real parts read at the tolerance 1e-5 of the file's
// unit, 749 had a radius moved by more than 1e-5 of itself; at 1e-5 of the size of the solid still 461.
// (Numbers without a unit - directions, slopes - do not come here: they are ratios, which the file does not state.
// Why 12 digits and not 15: about one double in twenty that is NOT a short decimal reads back from 15 digits by
// chance, and a number with noise on it that is kept as it is no longer meets its neighbour that was put to 3/1000;
// from 12 digits it is one in some ten thousand. A double that passes by chance is taken as the decimal next to
// it, less than a last place away - no other number than the file's either.)
// GEONEL_HEAL_SIMPLEST in the environment: 3 alone, as it was (for comparing).
inline bool& fileLengthsKept() { static bool on = std::getenv("GEONEL_HEAL_SIMPLEST") == nullptr; return on; }
inline bool decimalOf(double x, Q& out) {
  if (!std::isfinite(x)) return false;
  if (x == 0) { out = Q(0); return true; }
  char buf[48]; std::snprintf(buf, sizeof buf, "%.11e", x);   // (12 digits: d.ddddddddddde+XX)
  if (std::strtod(buf, nullptr) != x) return false;
  const char* p = buf; const bool neg = *p == '-'; if (neg) ++p;
  long long m = 0; int frac = 0; bool dot = false;
  for (; *p && *p != 'e' && *p != 'E'; ++p) { if (*p == '.') { dot = true; continue; } if (*p < '0' || *p > '9') return false; m = m * 10 + (*p - '0'); if (dot) ++frac; }
  if (!*p) return false;
  int e = std::atoi(p + 1) - frac;
  while (m && m % 10 == 0) { m /= 10; ++e; }
  BigInt pw(1); const BigInt ten(10); for (int i = 0; i < (e < 0 ? -e : e); ++i) pw = pw * ten;
  out = e < 0 ? Q(BigInt(neg ? -m : m), pw) : Q(BigInt(neg ? -m : m) * pw, BigInt(1));
  return true;
}
inline Q lengthNear(double x, double tol) {
  if (std::fabs(x) <= tol) return Q(0);
  if (fileLengthsKept()) {
    Q f; double chance = 1e-4;  // (10^-(d+3))
    for (int d = 1; d <= 9; ++d, chance *= 0.1) {
      char buf[48]; std::snprintf(buf, sizeof buf, "%.*e", d - 1, x); const double c = std::strtod(buf, nullptr);
      if (std::fabs(c - x) <= std::min(tol, chance * std::fabs(x)) && decimalOf(c, f)) return f;
    }
    if (decimalOf(x, f)) return f;
  }
  return simplestNear(x, tol);
}
inline bool solve3(const V3& n1, const Q& d1, const V3& n2, const Q& d2, const V3& n3, const Q& d3, V3& x) {
  const Q det = dot(n1, cross(n2, n3));
  if (det.sign() == 0) return false;
  x = (cross(n2, n3) * d1 + cross(n3, n1) * d2 + cross(n1, n2) * d3) * (Q(1) / det);
  return true;
}
}  // namespace heal_detail

// tol: the largest distance by which the file may be off (corners of one point apart, a corner off its plane). Lengths
// in the units of the file.
inline Solid healPlanar(const LooseSolid& in, double tol, HealReport* report = nullptr) {
  using heal_detail::simplestNear;
  if (!(tol > 0)) throw BoolError("input", "heal: the tolerance must be positive");
  HealReport rep;
  // 1. weld the corners: union-find over a grid of cells of the size of the tolerance
  struct Corner { double p[3]; int face, loop, idx; };
  std::vector<Corner> cs;
  for (size_t f = 0; f < in.faces.size(); ++f) for (size_t l = 0; l < in.faces[f].loops.size(); ++l) for (size_t i = 0; i < in.faces[f].loops[l].size(); ++i) {
    const auto& p = in.faces[f].loops[l][i];
    if (!(std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]))) throw BoolError("input", "heal: a corner that is not a number");
    cs.push_back({{p[0], p[1], p[2]}, (int)f, (int)l, (int)i});
  }
  rep.corners = cs.size();
  std::vector<int> uf(cs.size()); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  {
    std::map<std::array<long long, 3>, std::vector<int>> grid;
    auto cell = [&](const double* p) { return std::array<long long, 3>{(long long)std::floor(p[0] / tol), (long long)std::floor(p[1] / tol), (long long)std::floor(p[2] / tol)}; };
    for (size_t i = 0; i < cs.size(); ++i) grid[cell(cs[i].p)].push_back((int)i);
    for (size_t i = 0; i < cs.size(); ++i) {
      const auto c = cell(cs[i].p);
      for (long long dx = -1; dx <= 1; ++dx) for (long long dy = -1; dy <= 1; ++dy) for (long long dz = -1; dz <= 1; ++dz) {
        const auto it = grid.find({c[0] + dx, c[1] + dy, c[2] + dz});
        if (it == grid.end()) continue;
        for (int j : it->second) {
          if (j <= (int)i) continue;
          const double d = std::sqrt(std::pow(cs[i].p[0] - cs[j].p[0], 2) + std::pow(cs[i].p[1] - cs[j].p[1], 2) + std::pow(cs[i].p[2] - cs[j].p[2], 2));
          if (d <= tol) { uf[find((int)i)] = find(j); rep.maxGap = std::max(rep.maxGap, d); }
        }
      }
    }
  }
  std::map<int, int> pointOf; std::vector<std::vector<int>> members;
  for (size_t i = 0; i < cs.size(); ++i) { const int r = find((int)i); auto it = pointOf.find(r); if (it == pointOf.end()) { it = pointOf.emplace(r, (int)members.size()).first; members.emplace_back(); } members[it->second].push_back((int)i); }
  rep.points = members.size();
  auto pid = [&](size_t i) { return pointOf.at(find((int)i)); };
  // 2. a plane for every face: fitted (Newell's normal through the centre of its corners), then the simplest rational
  //    plane within the tolerance. The normal is scaled so that its largest component is 1; a component may move by
  //    tol / extent (which moves no corner by more than about tol), the offset by tol.
  std::vector<V3> N(in.faces.size()); std::vector<Q> D(in.faces.size());
  {
    size_t k = 0;
    for (size_t f = 0; f < in.faces.size(); ++f) {
      const auto& L = in.faces[f].loops;
      if (L.empty() || L[0].size() < 3) throw BoolError("input", "heal: a face needs an outer loop of at least 3 corners");
      double n[3] = {0, 0, 0}, c[3] = {0, 0, 0}; size_t cnt = 0;
      for (const auto& l : L) for (const auto& p : l) { for (int a = 0; a < 3; ++a) c[a] += p[a]; ++cnt; }
      for (int a = 0; a < 3; ++a) c[a] /= (double)cnt;
      for (const auto& l : L) for (size_t i = 0; i < l.size(); ++i) {
        const auto& p = l[i]; const auto& r = l[(i + 1) % l.size()];
        n[0] += (p[1] - r[1]) * (p[2] + r[2] - 2 * c[2]); n[1] += (p[2] - r[2]) * (p[0] + r[0] - 2 * c[0]); n[2] += (p[0] - r[0]) * (p[1] + r[1] - 2 * c[1]);
      }
      int big = 0; for (int a = 1; a < 3; ++a) if (std::fabs(n[a]) > std::fabs(n[big])) big = a;
      if (!(std::fabs(n[big]) > 0)) throw BoolError("heal", "face " + std::to_string(f) + " has no area");
      double ext = 0; for (const auto& l : L) for (const auto& p : l) for (int a = 0; a < 3; ++a) ext = std::max(ext, std::fabs(p[a] - c[a]));
      const double sgn = n[big] > 0 ? 1 : -1;
      V3 nq(Q(0), Q(0), Q(0));
      for (int a = 0; a < 3; ++a) nq[a] = a == big ? Q(sgn > 0 ? 1 : -1) : simplestNear(n[a] / std::fabs(n[big]), 0.5 * tol / std::max(ext, tol));
      double nd[3]; for (int a = 0; a < 3; ++a) nd[a] = nq[a].toDouble();
      double dsum = 0; for (const auto& l : L) for (const auto& p : l) dsum += nd[0] * p[0] + nd[1] * p[1] + nd[2] * p[2];
      const Q dq = simplestNear(dsum / (double)cnt, 0.5 * tol);
      N[f] = nq; D[f] = dq;
      auto small = [](const Q& v) { return v == Q(0) || Q(BigInt(1), v.d) >= Q(1, 1000); }; bool simple = small(dq); for (int a = 0; a < 3; ++a) simple = simple && small(nq[a]);
      rep.snapped += simple; (void)k;
    }
  }
  // 3. every point: the exact meeting point of the planes of its faces
  Solid out; out.verts.resize(members.size());
  for (size_t p = 0; p < members.size(); ++p) {
    std::vector<int> fs; for (int i : members[p]) if (std::find(fs.begin(), fs.end(), cs[i].face) == fs.end()) fs.push_back(cs[i].face);
    const double* at = cs[members[p][0]].p;
    auto where = [&] { return " near (" + std::to_string(at[0]) + ", " + std::to_string(at[1]) + ", " + std::to_string(at[2]) + ")"; };
    if (fs.size() < 3) throw BoolError("heal", "fewer than three faces meet in a corner" + where() + ": the faces around it do not close up within the tolerance");
    // the best-conditioned triple of planes (largest determinant of the normals, in doubles)
    double best = 0; int bi = -1, bj = -1, bk = -1;
    for (size_t i = 0; i < fs.size(); ++i) for (size_t j = i + 1; j < fs.size(); ++j) for (size_t k = j + 1; k < fs.size(); ++k) {
      const double det = std::fabs(dot(N[fs[i]], cross(N[fs[j]], N[fs[k]])).toDouble());
      if (det > best) { best = det; bi = (int)i; bj = (int)j; bk = (int)k; }
    }
    V3 x;
    if (bi < 0 || !heal_detail::solve3(N[fs[bi]], D[fs[bi]], N[fs[bj]], D[fs[bj]], N[fs[bk]], D[fs[bk]], x)) throw BoolError("heal", "the faces that meet in a corner" + where() + " have no single point in common (their planes are parallel or share a line)");
    for (int f : fs) if (!(dot(N[f], x) == D[f])) throw BoolError("heal", std::to_string(fs.size()) + " faces meet in a corner" + where() + ", but their exact planes do not pass through one point");
    for (int i : members[p]) { const double d = std::sqrt(std::pow(x[0].toDouble() - cs[i].p[0], 2) + std::pow(x[1].toDouble() - cs[i].p[1], 2) + std::pow(x[2].toDouble() - cs[i].p[2], 2)); rep.maxMove = std::max(rep.maxMove, d); }
    if (rep.maxMove > 4 * tol) throw BoolError("heal", "a corner" + where() + " would have to move by more than the tolerance allows");
    out.verts[p] = x;
  }
  // 4. the faces, with exact corners (addFace checks that each is planar - it is, by construction - and computes its plane)
  {
    size_t i = 0;
    for (size_t f = 0; f < in.faces.size(); ++f) {
      std::vector<std::vector<int>> loops;
      for (const auto& l : in.faces[f].loops) {
        std::vector<int> ids;
        for (size_t k = 0; k < l.size(); ++k, ++i) { const int v = pid(i); if (ids.empty() || ids.back() != v) ids.push_back(v); }
        while (ids.size() > 1 && ids.front() == ids.back()) ids.pop_back();
        if (ids.size() < 3) throw BoolError("heal", "a loop of face " + std::to_string(f) + " shrinks to fewer than 3 points within the tolerance");
        loops.push_back(std::move(ids));
      }
      addFace(out, loops);
      if (dot(out.faces.back().pl.n, N[f]).sign() <= 0) throw BoolError("heal", "face " + std::to_string(f) + " turned over");
    }
  }
  if (!analyze(out).closed) throw BoolError("heal", "the faces do not close up: an edge of one face has no partner in a neighbouring face (a missing face, or corners further apart than the tolerance)");
  if (report) *report = rep;
  return out;
}

// the same solid as it might come out of a file: every face with its own corners, in doubles (for tests and export)
inline LooseSolid loosened(const Solid& s) {
  LooseSolid out;
  for (const Face& f : s.faces) {
    LooseFace lf;
    for (const auto& l : f.loops) { std::vector<std::array<double, 3>> pts; for (int v : l.v) pts.push_back({s.verts[v][0].toDouble(), s.verts[v][1].toDouble(), s.verts[v][2].toDouble()}); lf.loops.push_back(std::move(pts)); }
    out.faces.push_back(std::move(lf));
  }
  return out;
}

}  // namespace geonel::exact
