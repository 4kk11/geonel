// fast/fb_fillet_fit.hpp — a fillet was refused: what radius would do? Nothing is estimated. Every radius told here was solved
// with (fastFillet, and the result is a closed solid whose volume changed the right way), and is told with three digits, as solved.
//   each edge asked for is tried by itself first. Those that fail get the largest radius found for them alone; then all are tried
//   together, the others as asked. If that fails too, or every edge is right by itself, all the radii are made smaller alike.
// The largest: of ten steps down from the radius asked for, then of eight between that and the step above it, until that is within
// 2.5 percent. Where smaller radii
// fail and larger ones do not, a still larger one may do: it is a radius that fits, not a bound.
#pragma once
#include "fb_fillet.hpp"
#include "fb_check.hpp"
#include "fb_volume.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>

namespace fb {

struct FilletFit { int edge = 0; double asked = 0, radius = 0; };   // radius: smaller than asked, or the same (where together)
// together: solved with all the edges asked for at once, those not in the list with the radius asked for. Else each only by itself.
// late: the time ran out before all was tried (what is told is solved for all the same)
struct FilletFits { std::vector<FilletFit> each; bool together = false, late = false; int solves = 0; double seconds = 0; };

namespace ffil {

// down to three digits: what is told is what was tried
inline double threeDigits(double r) { if (!(r > 0) || !std::isfinite(r)) return 0; char b[40]; const double p = std::pow(10.0, std::floor(std::log10(r)) - 2); std::snprintf(b, sizeof b, "%.3g", std::floor(r / p * (1 + 1e-12)) * p); return std::strtod(b, nullptr); }

struct Fitting {
  const Solid& A; const FilletOptions& opt; double until, va; std::vector<EdgeInfo> E; std::atomic<int> n{0}; std::atomic<bool> late{false};
  static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
  bool solves(const std::vector<FilletPick>& p) {
    if (late || now() > until) { late = true; return false; } ++n;
    try { FilletOptions o = opt; o.ridge = false; /* (a radius that is told leaves no sharp line that nobody asked for) */ const Solid R = fastFillet(A, p, o); std::string why; if (!fastCheck(R, &why)) return false; bool up = true, down = true; for (const FilletPick& x : p) { up = up && E[(size_t)x.edge].kind == 1; down = down && E[(size_t)x.edge].kind == -1; } const double v = fastVolume(R), eps = 1e-12 * va; return v > 0 && std::isfinite(v) && !(up && v > va + eps) && !(down && v < va - eps); }
    catch (const std::exception&) { return false; } }
  // the largest of the steps that is solved, of the radii p times it. 0: none. top: the radius the digits are of
  double largest(const std::vector<FilletPick>& p, double top) {
    auto with = [&](double k) { const double r = threeDigits(k * top); std::vector<FilletPick> q = p; for (FilletPick& x : q) x.r = x.r == top ? r : x.r * (r / top); return std::make_pair(r, q); };
    auto first = [&](const std::vector<double>& k, double& r) { return firstOf(k.size(), r, [&](size_t i) { const auto w = with(k[i]); if (!(w.first > 0) || !solves(w.second)) throw FastError("radius", "too large"); return w.first; }); };
    const std::vector<double> steps{.85, .7, .55, .4, .3, .2, .1, .05, .02, .01}; double r = 0; if (!first(steps, r)) return 0;
    double above = 1; for (double s : steps) { if (threeDigits(s * top) <= r) break; above = s; }
    for (int pass = 0; pass < 3 && above * top > 1.025 * r; ++pass) { const double low = r / top, step = (above - low) / 9; std::vector<double> fine; for (int i = 8; i > 0; --i) if (threeDigits((low + step * i) * top) > r) fine.push_back(low + step * i); double z = 0; if (fine.empty()) break; if (!first(fine, z)) { above = fine.back(); continue; } r = z; double up = above; for (double k : fine) { if (threeDigits(k * top) <= z) break; up = k; } above = up; }
    return r; }
};

}  // namespace ffil

// seconds: how long it may take at most (a solve that has begun is finished)
inline FilletFits filletFits(const Solid& A, const std::vector<FilletPick>& picks, const FilletOptions& opt = {}, double seconds = 2) {
  FilletFits o; const double t0 = ffil::Fitting::now(); ffil::Fitting F{A, opt, t0 + seconds, fastVolume(A), filletEdges(A), {}, {}};
  auto done = [&] { o.solves = F.n; o.late = F.late; o.seconds = ffil::Fitting::now() - t0; return o; };
  // edges that go on into one another smoothly are one: asked once
  std::vector<std::vector<FilletPick>> group; { ffil::Body B; B.s = A; for (size_t f = 0; f < A.f.size(); ++f) B.from.push_back((int)f); const double tol = opt.tol > 0 ? opt.tol : A.tol > 0 ? A.tol : 1e-7 * boxOf(A).size(); ffil::Work W(B, opt, tol, nullptr); std::map<int, size_t> of;
    for (const FilletPick& p : picks) { const auto i = of.find(p.edge); if (i != of.end()) { group[i->second].push_back(p); continue; } of[p.edge] = group.size(); group.push_back({p}); try { for (const ffil::Link& l : W.chainOf(p.edge, p.r).l) of.insert({l.e, group.size() - 1}); } catch (const FastError&) {} } }
  std::vector<double> fits(group.size(), 0); std::vector<char> bad(group.size(), 0);
  if (group.size() == 1) bad[0] = 1; else par::each(group.size(), [&](size_t i) { bad[i] = !F.solves(group[i]); }); if (F.late) return done();
  par::each(group.size(), [&](size_t i) { if (bad[i]) fits[i] = F.largest(group[i], group[i][0].r); });
  bool all = true, any = false; for (size_t i = 0; i < group.size(); ++i) { all = all && (!bad[i] || fits[i] > 0); any = any || bad[i]; }
  std::vector<FilletPick> q; for (size_t i = 0; i < group.size(); ++i) for (const FilletPick& p : group[i]) q.push_back({p.edge, bad[i] ? fits[i] : p.r});
  auto tell = [&] { for (size_t i = 0; i < group.size(); ++i) if (bad[i] && fits[i] > 0) for (const FilletPick& p : group[i]) o.each.push_back({p.edge, p.r, fits[i]}); };
  if (group.size() == 1) { tell(); o.together = !o.each.empty(); return done(); }
  if (all && any && F.solves(q)) { tell(); o.together = true; return done(); }
  // smaller alike. From the radii that fit by themselves, where there are such
  std::vector<FilletPick> s = all && any ? q : picks; double top = 0; for (const FilletPick& p : s) top = std::max(top, p.r); const double r = F.largest(s, top);
  if (r > 0) { std::map<int, double> was; for (const FilletPick& p : picks) was[p.edge] = p.r; for (const FilletPick& p : s) o.each.push_back({p.edge, was[p.edge], p.r == top ? r : p.r * (r / top)}); o.together = true; return done(); }
  tell(); return done(); }

}  // namespace fb
