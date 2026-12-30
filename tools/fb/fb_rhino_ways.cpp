// fb_rhino_ways.cpp - where Rhino may go another way than we do: how far a chamfer of two curves goes, which place of one rail belongs to which of the other, lofts of sections of lines
// and arcs that go on in one another, what stays when a trim is taken away, faces cut at their knots, extrusions up to another thing, the corner of chamfered edges, ribs and bosses.
// What goes in and what comes out as STEP files (i_NAME_k, o_NAME_k) and numbers (ways.jsonl), for tools/rhino/ways.py.
//   c++ -std=c++17 -O2 -Iinclude/ek -o build/rhino_ways tools/fb/fb_rhino_ways.cpp && mkdir -p build/ways && build/rhino_ways build/ways
//   then python3 tools/rhino/mac_rhino.py run tools/rhino/ways.py build/ways
#include "fast/fb_boolean.hpp"
#include "fast/fb_step_open.hpp"
#include "fast/fb_wire_fillet.hpp"
#include "fast/fb_skin.hpp"
#include "fast/fb_multi.hpp"
#include "fast/fb_trim.hpp"
#include "fast/fb_untrim.hpp"
#include "fast/fb_divide.hpp"
#include "fast/fb_upto.hpp"
#include "fast/fb_chamfer.hpp"
#include "fast/fb_boss.hpp"
#include "fast/fb_moments.hpp"
#include "fast/fb_region.hpp"
#include <cstdio>
#include <fstream>
#include <functional>
using namespace fb;
static std::string D; static std::ofstream J;
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.15g", v); return b; }
static std::string pt(const P3& p) { return "[" + num(p.x) + "," + num(p.y) + "," + num(p.z) + "]"; }
static void file(const std::string& n, const Solid& s0) { Solid s = s0; s.unitInMetres = 1e-3; s.unit = "MM"; StepParts P; (fmom::shut(s) ? P.solids : P.sheets).push_back(s); std::ofstream(D + "/" + n + ".step") << writeStepParts(P); }
static void file(const std::string& n, const Path& w) { StepParts P; P.wires = {w}; std::ofstream(D + "/" + n + ".step") << writeStepParts(P); }
template <class T> static void in(const std::string& n, const std::vector<T>& l) { for (size_t i = 0; i < l.size(); ++i) file("i_" + n + "_" + std::to_string(i), l[i]); }
static std::string said(const Solid& s) { const bool shut = fmom::shut(s); return "{\"faces\":" + std::to_string(s.f.size()) + ",\"solid\":" + (shut ? "true" : "false") + ",\"area\":" + num(fastArea(s)) + ",\"volume\":" + num(shut ? fastVolume(s) : 0) + "}"; }
static void out(const std::string& n, const std::function<std::vector<Solid>()>& f, const std::string& more = "") {
  std::string l; try { const std::vector<Solid> r = f(); for (size_t i = 0; i < r.size(); ++i) { file("o_" + n + "_" + std::to_string(i), r[i]); l += (i ? "," : "") + said(r[i]); } J << "{\"name\":\"" << n << "\",\"made\":[" << l << "]" << more << "}\n"; std::printf("%s: %zu\n", n.c_str(), r.size()); }
  catch (const std::exception& e) { const FastError* q = dynamic_cast<const FastError*>(&e); J << "{\"name\":\"" << n << "\",\"refused\":\"" << (q ? q->kind : std::string("?")) << "\"" << more << "}\n"; std::printf("%s: refused: %s\n", n.c_str(), e.what()); } }
static int faceAt(const Solid& S, const P3& p, const P3& n) { for (size_t f = 0; f < S.f.size(); ++f) { const Surf& s = S.f[f].s; if (s.kind == Surf::Plane && std::fabs(s.side(p)) < 1e-9 && dot(s.f.z * (S.f[f].flip ? -1 : 1), n) > 0.9) return (int)f; } return -1; }

int main(int argc, char** argv) {
  D = argc > 1 ? argv[1] : "build/ways"; J.open(D + "/ways.jsonl"); const Frame F; auto up = [](double x, double y, double z) { return frameZ({x, y, z}, {0, 0, 1}, {1, 0, 0}); };
  // --- Chamfer: the two ends of the straight piece. pick: a place on the part that stays
  auto bevel = [&](const std::string& n, const Path& a, P3 pa, const Path& b, P3 pb, double da, double db, How how = How::Natural) { in<Path>("ch_" + n, {a, b}); std::string m = ",\"pick\":[" + pt(pa) + "," + pt(pb) + "],\"by\":[" + num(da) + "," + num(db) + "]"; const double u = wireFoot(a, pa), v = wireFoot(b, pb);
    try { const auto z = connectWires(a, true, b, true, how, u, v); m += ",\"corner\":" + pt(fsweep::last(z[0].back())); const auto r = chamferWires(a, true, b, true, da, db, how, u, v); J << "{\"name\":\"ch_" << n << "\",\"ends\":[" << pt(fsweep::first(r[1][0])) << "," << pt(fsweep::last(r[1].back())) << "]" << m << "}\n"; } catch (const FastError& e) { J << "{\"name\":\"ch_" << n << "\",\"refused\":\"" << e.kind << ": " << e.what() << "\"" << m << "}\n"; } };
  const Path arc = fsweep::backwards(arcPath(F, 5, 0.1, 2.9)), sp = splinePath({{0, 0, 0}, {3, 5, 0}, {7, -3, 0}, {10, 4, 0}, {14, 6, 0}});
  bevel("lines", linePath({{0, 0, 0}, {10, 0, 0}}), {4, 0, 0}, linePath({{12, 12, 0}, {12, 3, 0}}), {12, 8, 0}, 2, 3); bevel("lines_slanted", linePath({{0, 0, 0}, {14, 0, 0}}), {4, 0, 0}, linePath({{4, 9, 0}, {13, -1, 0}}), {5.8, 7, 0}, 2, 3);
  bevel("arc_line", arc, {0, 5, 0}, linePath({{12, 3, 0}, {2, 3, 0}}), {10, 3, 0}, 3, 2); bevel("line_arc", linePath({{12, 3, 0}, {2, 3, 0}}), {10, 3, 0}, arc, {0, 5, 0}, 3, 2);
  bevel("arcs", arc, {0, 5, 0}, movedWire(arcPath(F, 5, 0.3, 3.0), up(7, 0, 0)), {7, 5, 0}, 3, 4); bevel("spline_line", sp, wireAt(sp, 0.3), linePath({{9, 12, 0}, {9, -4, 0}}), {9, 9, 0}, 4, 2); bevel("arc_longer", arcPath(F, 5, 0.9, 2.2), wireAt(arcPath(F, 5, 0.9, 2.2), 0.4), linePath({{-12, 1, 0}, {-7, 1, 0}}), {-10, 1, 0}, 2.5, 1.5);
  // --- Sweep2: rails that are run at another pace
  auto two = [&](const std::string& n, const Path& a, const Path& b, const Path& s) { in<Path>("s2_" + n, {a, b, s}); out("s2_" + n, [&] { return std::vector<Solid>{fastSweep2(a, b, s)}; }); };
  const Path bow = splinePath({{0, 0, 0}, {0, 3, 4}, {0, 7, 4}, {0, 10, 0}}); const Path A = linePath({{0, 0, 0}, {20, 0, 0}});
  two("line_line", A, linePath({{0, 10, 0}, {24, 16, 6}}), bow); two("line_uneven_line", A, splinePath({{0, 10, 0}, {2, 10.5, 0.5}, {4, 11, 1}, {24, 16, 6}}), bow); two("line_spline", A, splinePath({{0, 10, 0}, {2, 18, 0}, {4, 6, 0}, {12, 9, 2}, {20, 14, 4}}), bow);
  two("line_arc", A, fsweep::backwards(arcPath(up(10, -10, 0), std::sqrt(500.0), std::atan2(20, 10), std::atan2(20, -10))), bow); two("line_humped", A, splinePath({{0, 10, 0}, {1, 15, 0}, {6, 16, 0}, {9, 12, 0}, {20, 12, 0}}), bow); two("corners", linePath({{0, 0, 0}, {6, 0, 0}, {20, -4, 0}}), linePath({{0, 10, 0}, {14, 10, 0}, {22, 14, 0}}), bow);
  { std::vector<Path> l{interpPath({{0, 0, 0}, {5, 1, 2}, {12, -1, 3}, {20, 0, 0}}), interpPath({{0, 10, 0}, {3, 12, 1}, {15, 9, 2}, {20, 13, 5}})}; two("splines", l[0], l[1], bow); }
  // --- Sweep1
  auto one = [&](const std::string& n, const Path& r, const Path& s) { in<Path>("s1_" + n, {r, s}); out("s1_" + n, [&] { return std::vector<Solid>{fastSweep1(r, s)}; }); };
  one("plane_curve", splinePath({{0, 0, 0}, {10, 0, 0}, {12, 12, 0}, {24, 12, 0}}), circlePath(frameZ({0, 0, 0}, {1, 0, 0}, {0, 1, 0}), 1.5)); one("space_curve", interpPath({{0, 0, 0}, {10, 8, 0}, {20, 0, 5}, {32, 4, 10}}), circlePath(frameZ({0, 0, 0}, unit(P3{10, 13, -2}), {0, 0, 1}), 1.5)); one("arc", arcPath(F, 10, 0, 2), linePath({{8, 0, 0}, {12, 0, 0}, {12, 0, 2}, {8, 0, 2}}, true));
  // --- Loft: sections whose lines and arcs go on in one another
  auto pill = [&](double a, double r, double z) { return outlinePath(up(0, 0, z), {{-a, -r}, {a, -r}, {a, r}, {-a, r}}, {0, 1, 0, 1}); };
  auto round = [&](double a, double b, double r, double z) { const double q = std::tan(PI / 8); return outlinePath(up(0, 0, z), {{-a + r, -b}, {a - r, -b}, {a, -b + r}, {a, b - r}, {a - r, b}, {-a + r, b}, {-a, b - r}, {-a, -b + r}}, {0, q, 0, q, 0, q, 0, q}); };
  auto loft = [&](const std::string& n, const std::vector<Path>& l) { in<Path>("lo_" + n, l); for (auto s : {LoftOptions::Normal, LoftOptions::Straight}) { LoftOptions o; o.style = s; out("lo_" + n + (s == LoftOptions::Normal ? "_normal" : "_straight"), [&] { return std::vector<Solid>{fastLoft(l, o)}; }); } };
  loft("pill_pill", {pill(4, 3, 0), pill(4, 2, 8), pill(4, 3, 16)}); loft("pill_other_share", {pill(4, 3, 0), pill(1, 4, 10)}); loft("pill_circle", {pill(4, 3, 0), circlePath(up(0, 0, 10), 4)}); loft("pill_circle_pill", {pill(4, 3, 0), circlePath(up(0, 0, 10), 4), pill(4, 3, 20)}); loft("round_circle", {round(6, 4, 1.5, 0), circlePath(up(0, 0, 10), 4)}); loft("round_round", {round(6, 4, 1.5, 0), round(5, 5, 3, 10)});
  { const Path a = linePath({{0, 0, 0}, {6, 0, 0}}), b = arcPath(frameZ({6, 3, 0}, {0, 0, 1}, {0, -1, 0}), 3, 0, PI / 2); Path m = a; m.push_back(b[0]); loft("open_line_arc_spline", {m, splinePath({{0, 0, 8}, {4, 2, 8}, {7, -1, 8}, {10, 4, 8}})}); Path k = linePath({{0, 0, 8}, {2, 0, 8}}); k.push_back(arcPath(frameZ({2, 6, 8}, {0, 0, 1}, {0, -1, 0}), 6, 0, PI / 2)[0]); loft("open_line_arc_both", {m, k}); }
  // --- Untrim
  const Solid plate = fastBoolean(makeBox(F, 20, 20, 6), makeCylinder(up(7, 8, -1), 3, 9), Op::Difference), ell = makePrism(F, {{0, 0}, {10, 0}, {10, 4}, {4, 4}, {4, 10}, {0, 10}}, {}, 0, 5); const P3 Z{0, 0, 1};
  in<Solid>("ut_plate", {plate}); const int top = faceAt(plate, {1, 1, 6}, Z); for (bool k : {false, true}) { const std::string w = k ? "_keep" : ""; out("ut_plate_holes" + w, [&] { return untrimHolesIn(plate, top, k); }); out("ut_plate_border" + w, [&] { return untrimBorderIn(plate, top, k); }); out("ut_plate_all" + w, [&] { return untrimAllIn(plate, top, k); }); }
  in<Solid>("ut_ell", {ell}); const int lid = faceAt(ell, {1, 1, 5}, Z); for (bool k : {false, true}) out(std::string("ut_ell_all") + (k ? "_keep" : ""), [&] { return untrimAllIn(ell, lid, k); });
  // --- ConvertToBeziers: a face of 3 x 2 spans with a hole across the knots; a tube
  { const Solid net = fastLoft({splinePath({{0, 0, 0}, {4, 0, 3}, {8, 0, -1}, {12, 0, 2}, {16, 0, 1}, {20, 0, 0}}), splinePath({{0, 5, 1}, {4, 5, 2}, {8, 5, 3}, {12, 5, 0}, {16, 5, 2}, {20, 5, 1}}), splinePath({{0, 12, 0}, {4, 12, 1}, {8, 12, 2}, {12, 12, 4}, {16, 12, 0}, {20, 12, 1}})}); const Solid tool = makeCylinder(up(9, 6, -20), 3, 40);
    const auto cut = splitSheet(net, {tool}); const Solid* big = nullptr; for (const Solid& s : cut) if (!big || fastArea(s) > fastArea(*big)) big = &s; in<Solid>("bz_net", {*big}); in<Solid>("bz_whole", {net}); in<Solid>("bz_plate", {plate}); out("bz_net", [&] { return cutAtKnots(*big, Divide::Spans); }); out("bz_whole", [&] { return cutAtKnots(net, Divide::Spans); }); out("bz_plate", [&] { return cutAtKnots(plate, Divide::Spans); }); }
  // --- ExtrudeCrv ToBoundary
  { auto upto = [&](const std::string& n, const Path& c, const Solid& T, bool lids) { file("i_tb_" + n + "_0", c); file("i_tb_" + n + "_1", T); UpToOptions o; o.lids = lids; out("tb_" + n, [&] { return extrudeCurvesUpTo({c}, Z, T, o); }, std::string(",\"lids\":") + (lids ? "true" : "false")); };
    const Solid ball = makeSphere(up(0, 0, 12), 5), slope = planeSheet(frameZ({-10, -10, 8}, unit(P3{-0.3, 0.2, 1})), 30, 30), box = makeBox(up(-6, -6, -4), 12, 12, 14); const Path ring = circlePath(up(1, 0, 0), 2), sq = linePath({{-2, -2, 0}, {3, -2, 0}, {3, 2, 0}, {-2, 2, 0}}, true);
    upto("ring_ball", ring, ball, true); upto("ring_ball_open", ring, ball, false); upto("square_slope", sq, slope, true); upto("inside_box", ring, box, true); { file("i_tb_inside_box_up_0", ring); file("i_tb_inside_box_up_1", box); UpToOptions o; o.way = 1; out("tb_inside_box_up", [&] { return extrudeCurvesUpTo({ring}, Z, box, o); }, ",\"lids\":true"); } upto("line_ball", linePath({{-2, 1, 0}, {3, 0, 0}}), ball, true); upto("ring_past_ball", circlePath(up(3, 0, 0), 4), ball, true); }
  // --- ChamferEdge: the corner
  { const Solid b = makeBox(F, 20, 30, 10); in<Solid>("ce_box", {b}); std::vector<ChamferPick> three, all; for (int i = 0; i < (int)b.e.size(); ++i) { const Edge& e = b.e[(size_t)i]; all.push_back({i, 2}); if (dist(e.c.eval(e.t0), {20, 30, 10}) < 1e-9 || dist(e.c.eval(e.t1), {20, 30, 10}) < 1e-9) three.push_back({i, 2}); } out("ce_three", [&] { return std::vector<Solid>{fastChamfer(b, three)}; }); out("ce_all", [&] { return std::vector<Solid>{fastChamfer(b, all)}; }); }
  // --- Boss, Rib
  { const Solid base = makeBox(up(-15, -15, 0), 30, 30, 4), step = fastBoolean(base, makeBox(up(-15, -15, 4), 6, 30, 14), Op::Union); in<Solid>("bo_base", {base}); in<Solid>("bo_step", {step}); const Path ring = circlePath(up(2, 1, 12), 3); file("i_bo_ring_0", ring); const Path low = circlePath(up(2, 1, 2), 3); file("i_bo_low_0", low);
    out("bo_straight", [&] { return std::vector<Solid>{bossOnto(base, {ring})}; }); { BossOptions o; o.angle = 10 * PI / 180; out("bo_draft", [&] { return std::vector<Solid>{bossOnto(base, {ring}, o)}; }); } for (int w : {0, 1, -1}) { BossOptions o; o.way = w; out(std::string("bo_inside") + (w > 0 ? "_up" : w < 0 ? "_down" : ""), [&] { return std::vector<Solid>{bossOnto(base, {low}, o)}; }); }
    const Path ridge = linePath({{-9, 0, 14}, {10, 0, 4}}); file("i_rb_ridge_0", ridge); BossOptions o; o.upright = true; out("rb_ridge", [&] { return std::vector<Solid>{ribOnto(step, ridge, 2, o)}; }); o.angle = 5 * PI / 180; out("rb_ridge_draft", [&] { return std::vector<Solid>{ribOnto(step, ridge, 2, o)}; }); const Path bent = linePath({{-9, 0, 14}, {0, 0, 10}, {10, 0, 4}}); file("i_rb_bent_0", bent); { BossOptions b; b.upright = true; out("rb_bent", [&] { return std::vector<Solid>{ribOnto(step, bent, 2, b)}; }); } const Path plan = linePath({{-9, 0, 12}, {10, 3, 12}}); file("i_rb_plan_0", plan); BossOptions q; out("rb_plan", [&] { return std::vector<Solid>{ribOnto(step, plan, 2, q)}; }); q.angle = 5 * PI / 180; out("rb_plan_draft", [&] { return std::vector<Solid>{ribOnto(step, plan, 2, q)}; }); }
}
