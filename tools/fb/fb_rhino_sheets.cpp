// fb_rhino_sheets.cpp - sheets cut by sheets and curves made anew, as numbers to hold against what RhinoCommon makes of the same points (tools/rhino/compare_sheets.py).
//   clang++ -std=c++17 -O2 -Iinclude/ek -o build/rhino_sheets tools/fb/fb_rhino_sheets.cpp && build/rhino_sheets
#include "fast/fb_extrude.hpp"
#include "fast/fb_refit.hpp"
#include "fast/fb_trim.hpp"
#include <cstdio>
#include <functional>
using namespace fb;
int main() {
  const Frame W; auto wall = [](std::vector<P3> p, double h) { ExtrudeOptions o; o.lids = false; return extrudeCurves({linePath(p)}, linePath({{0, 0, 0}, {0, 0, h}}), o)[0]; }; auto rect = [](double x, double y, double z, double a, double b) { return planeSheet({{x, y, z}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, a, b); };
  auto cut = [&](const char* n, const Solid& s, const std::vector<Solid>& by) { std::printf("%s:", n); try { std::vector<double> a; for (const Solid& p : splitSheet(s, by)) a.push_back(fastArea(p)); std::sort(a.begin(), a.end()); for (double x : a) std::printf(" %.8g", x); std::printf("\n"); } catch (const FastError& e) { std::printf(" refused %s\n", e.kind.c_str()); } };
  const Solid plate = rect(0, 0, 0, 10, 10), box = makeBox(W, 4, 4, 4);
  cut("L_through", plate, {wall({{5, -1, -1}, {5, 5, -1}, {11, 5, -1}}, 2)}); cut("L_ends_within", plate, {wall({{5, -1, -1}, {5, 5, -1}, {8, 5, -1}}, 2)}); cut("L_two_that_meet", plate, {wall({{5, -1, -1}, {5, 5, -1}, {8, 5, -1}}, 2), wall({{8, 5, -1}, {8, 11, -1}}, 2)}); cut("L_corner_on_edge", plate, {wall({{5, -1, -1}, {5, 10, -1}, {11, 10, -1}}, 2)});
  cut("box_by_plane_of_its_top", box, {rect(-1, -1, 4, 6, 6)}); cut("box_by_part_of_its_top", box, {rect(1, 1, 4, 2, 2)}); cut("box_by_part_over_an_edge", box, {rect(2, 1, 4, 4, 2)}); cut("sheet_by_sheet_in_its_plane", plate, {rect(5, 3, 0, 10, 4)}); cut("box_by_middle_plane", box, {rect(-1, -1, 2, 6, 6)});
  const Solid step = extrudeCurves({linePath({{0, 0, 0}, {6, 0, 0}, {6, 0, 2}, {3, 0, 2}, {3, 0, 5}, {0, 0, 5}}, true)}, linePath({{0, 0, 0}, {0, 4, 0}}))[0]; auto slant = [](P3 o, P3 u, P3 v, double a, double b) { return planeSheet({o, unit(u), unit(v), unit(cross(u, v))}, a, b); };
  cut("box_by_its_top_exactly", box, {rect(0, 0, 4, 4, 4)}); cut("box_by_part_up_to_an_edge", box, {rect(2, 1, 4, 2, 2)}); cut("box_by_plane_ending_at_an_edge", box, {rect(4, -1, 4, 3, 6)}); cut("box_by_slant_through_an_edge", box, {slant({3, -1, 5}, {1, 0, -1}, {0, 1, 0}, 3, 6)}); cut("step_by_plane_of_its_tread", step, {rect(-1, -1, 2, 9, 6)}); cut("step_by_tread_going_in", step, {rect(1, -1, 2, 9, 6)}); cut("step_by_tread_going_out", step, {rect(3, -1, 2, 9, 6)}); cut("step_by_slant_in_the_corner", step, {slant({1, -1, 4}, {1, 0, -1}, {0, 1, 0}, 4, 6)});
  auto row = [&](const char* n, const std::function<Path(RefitReport&)>& f) { RefitReport r; try { const Path p = f(r); std::printf("%s: pieces %zu length %.8g off %.3g\n", n, p.size(), wireLength(p), r.off); } catch (const FastError& e) { std::printf("%s: refused %s\n", n, e.kind.c_str()); } };
  std::vector<P3> z; for (int i = 0; i <= 60; ++i) z.push_back({0.2 * i, std::sin(0.35 * i * 0.2) * 3 + (i % 2 ? 0.02 : -0.02), 0}); for (double t : {0.01, 0.05, 0.2}) row(("reduce_" + std::to_string(t).substr(0, 4)).c_str(), [&](RefitReport& r) { return reducePolyline(linePath(z), t, &r); });
  row("simplify_square_with_points", [&](RefitReport& r) { return simplified(linePath({{2, 0, 0}, {4, 0, 0}, {4, 1, 0}, {4, 4, 0}, {0, 4, 0}, {0, 0, 0}}, true), 1e-3, &r); });
  row("simplify_arcs_as_splines", [&](RefitReport& r) { Path p; for (const Strand& s : Path{strandOf(lineCurve({0, 0, 0}, {4, 0, 0}), 0, 4), strandOf(circleCurve({{4, 1, 0}, {0, -1, 0}, {1, 0, 0}, {0, 0, 1}}, 1), 0, PI)}) { const fin::Spline q = fsweep::splineOf(s); Curve c; c.kind = Curve::BSpline; c.k = q.k; c.cp = q.cp; c.w = q.w; p.push_back(strandOf(c, c.k.lo(), c.k.hi())); } return simplified(p, 1e-3, &r); });
}
