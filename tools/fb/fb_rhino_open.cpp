// fb_rhino_open.cpp - open faces, curves and points written by fast/fb_step_open.hpp, one STEP file for every case, and what each of them is (ours.jsonl), for
// tools/rhino/open_step.py to read in Rhino 8 and to compare: how many, areas, lengths, free edges, places and the side a face looks to.
//   c++ -std=c++17 -O2 -Iinclude/ek -o build/rhino_open tools/fb/fb_rhino_open.cpp && mkdir -p build/open && build/rhino_open build/open
//   then python3 tools/rhino/mac_rhino.py run tools/rhino/open_step.py build/open     (starts a Rhino of its own, and closes only that)
#include "fast/fb_boolean.hpp"
#include "fast/fb_step_open.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_feature.hpp"
#include "fast/fb_skin.hpp"
#include "fast/fb_sew.hpp"
#include "fast/fb_wire_conic.hpp"
#include <cstdio>
#include <fstream>
#include <functional>
using namespace fb;
static std::string D; static std::ofstream J; static int g_made = 0, g_failed = 0;
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.15g", v); return b; }
static std::string pt(const P3& p) { return "[" + num(p.x) + "," + num(p.y) + "," + num(p.z) + "]"; }
static P3 at(const Strand& s, double k) { return s.c.eval(s.rev ? s.t1 - k * (s.t1 - s.t0) : s.t0 + k * (s.t1 - s.t0)); }
static Solid without(Solid S, std::vector<int> faces) { std::sort(faces.rbegin(), faces.rend()); for (int f : faces) S.f.erase(S.f.begin() + f); ftidy::compact(S); return S; }
static Solid only(const Solid& S, const std::function<bool(const Face&)>& take) { std::vector<int> l; for (size_t i = 0; i < S.f.size(); ++i) if (!take(S.f[i])) l.push_back((int)i); return without(S, l); }
static double rim(const Solid& S) { std::vector<int> n(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++n[(size_t)h.e]; double l = 0; for (size_t i = 0; i < n.size(); ++i) if (n[i] == 1) l += wireLength({strandOf(S.e[i])}); return l; }
// places inside the faces with the normal there: the middles of some triangles, put on the surface
static std::string spots(const Solid& S) {
  std::string r; const SolidMesh M = meshSolid(S);
  for (size_t f = 0; f < M.f.size(); ++f) { const FaceMesh& m = M.f[f]; const size_t n = m.tri.size() / 3, step = std::max<size_t>(1, n / 12); const Surf& s = S.f[f].s;
    for (size_t i = 0; i < n; i += step) { const P3 c = (m.p[(size_t)m.tri[3 * i]] + m.p[(size_t)m.tri[3 * i + 1]] + m.p[(size_t)m.tri[3 * i + 2]]) * (1.0 / 3); const UV q = s.nearest(c); r += (r.empty() ? "[" : ",[") + pt(s.eval(q.u, q.v)) + "," + pt(s.normal(q.u, q.v) * (S.f[f].flip ? -1.0 : 1.0)) + "]"; } }
  return "[" + r + "]"; }
static std::string sheetOf(const Solid& S) { return "{\"faces\":" + std::to_string(S.f.size()) + ",\"shells\":" + std::to_string(fsplit::pieces(S).size()) + ",\"area\":" + num(fastArea(S)) + ",\"rim\":" + num(rim(S)) + ",\"spots\":" + spots(S) + "}"; }
static std::string wireOf(const Path& p) { std::string l; const int n = 24; for (const Strand& s : p) for (int k = 0; k <= n; ++k) l += (l.empty() ? "" : ",") + pt(at(s, (double)k / n)); return "{\"pieces\":" + std::to_string(p.size()) + ",\"length\":" + num(wireLength(p)) + ",\"closed\":" + (wireClosed(p) ? "true" : "false") + ",\"at\":[" + l + "]}"; }
static void put(const std::string& name, const std::function<StepParts()>& make) {
  try { StepParts P = make(); for (auto* l : {&P.solids, &P.sheets}) for (Solid& s : *l) s.unitInMetres = P.unitInMetres;
    const std::string t = writeStepParts(P); std::ofstream(D + "/" + name + ".step") << t; std::string a, b, c; for (const Solid& s : P.sheets) a += (a.empty() ? "" : ",") + sheetOf(s); for (const Path& w : P.wires) b += (b.empty() ? "" : ",") + wireOf(w); for (const P3& p : P.points) c += (c.empty() ? "" : ",") + pt(p);
    std::string v; for (const Solid& s : P.solids) v += (v.empty() ? "" : ",") + num(fastVolume(s)); J << "{\"name\":\"" << name << "\",\"unit\":" << num(P.unitInMetres) << ",\"solids\":[" << v << "],\"sheets\":[" << a << "],\"wires\":[" << b << "],\"points\":[" << c << "]}\n"; ++g_made; }
  catch (const std::exception& e) { ++g_failed; std::printf("%s: not made: %s\n", name.c_str(), e.what()); } }
static void sheet(const std::string& n, const std::function<Solid()>& f) { put(n, [&] { StepParts P; P.sheets = {f()}; return P; }); }
static void wire(const std::string& n, const Path& w) { put(n, [&] { StepParts P; P.wires = {w}; return P; }); }

int main(int argc, char** argv) {
  D = argc > 1 ? argv[1] : "build/open"; J.open(D + "/ours.jsonl"); const Frame F, T = frameZ({3, -2, 5}, {1, 2, 2}, {1, 0, 1});
  auto plane = [](const Face& f) { return f.s.kind == Surf::Plane; }; auto bent = [](const Face& f) { return f.s.kind != Surf::Plane; };
  const std::array<double, 16> h{1, 2, 1, 3, 2, 4, 1, 2, 1, 1, 3, 2, 2, 1, 2, 1};
  for (int k = 0; k < 2; ++k) { const Frame& f = k ? T : F; const std::string w = k ? "_tilted" : ""; const Solid box = makeBox(f, 2, 3, 4), ball = makeSphere(f, 5);
    sheet("plane" + w, [&] { return without(box, {0, 2, 3, 4, 5}); });
    sheet("cylinder" + w, [&] { return without(makeCylinder(f, 2, 5), {0, 1}); });
    sheet("cylinder_seam" + w, [&] { return without(makeCylinder(f, 2, 5, true), {0, 1}); });
    sheet("cone" + w, [&] { return without(makeCone(f, 3, 1, 2), {0, 1}); });
    sheet("cone_tip" + w, [&] { return without(makeCone(f, 3, 0, 4), {0}); });
    sheet("ball_cut" + w, [&] { return only(fastBoolean(ball, makeBox({f.at(-9, -9, 3), f.x, f.y, f.z}, 18, 18, 9), Op::Difference), bent); });
    sheet("ball_quarter_cap" + w, [&] { return only(fastBoolean(ball, makeBox({f.at(0, 0, 3), f.x, f.y, f.z}, 9, 9, 9), Op::Intersection), bent); });
    sheet("ring_half" + w, [&] { return only(fastBoolean(makeTorus(f, 5, 1), makeBox({f.at(-9, 0, -3), f.x, f.y, f.z}, 18, 9, 9), Op::Intersection), bent); });
    sheet("freeform" + w, [&] { return without(makeBumpy(f, 6, 4, h), {0, 2, 3, 4, 5}); });
    sheet("box_no_lid" + w, [&] { return without(box, {1}); });
    sheet("box_no_lid_turned" + w, [&] { Solid s = without(box, {1}); for (Face& q : s.f) fin::Builder::turnFace(q); return s; });
    sheet("cup" + w, [&] { return without(makeCylinder(f, 2, 5), {1}); });
    sheet("two_apart_in_one" + w, [&] { return without(box, {2, 3, 4, 5}); });
    sheet("plane_hole" + w, [&] { return only(fastBoolean(makeBox(f, 10, 10, 1), makeCylinder({f.at(5, 5, -1), f.x, f.y, f.z}, 3, 9), Op::Difference), [&](const Face& q) { return plane(q) && q.rings.size() == 2 && q.flip == false; }); });
    sheet("cylinder_hole" + w, [&] { const Solid s = fastBoolean(makeCylinder(f, 5, 12), makeCylinder({f.at(0, 0, 6), f.y, f.z, f.x}, 2, 9), Op::Difference); return only(s, [&](const Face& q) { return q.s.kind == Surf::Cylinder && std::fabs(q.s.r - 5) < 1e-9; }); });
    sheet("freeform_hole" + w, [&] { const Solid s = fastBoolean(makeBumpy(f, 6, 4, h), makeCylinder({f.at(3, 2, -5), f.x, f.y, f.z}, 1, 20), Op::Difference); return only(s, [](const Face& q) { return q.s.kind == Surf::BSpline; }); });
    sheet("joined_freeform_and_walls" + w, [&] { return without(makeBumpy(f, 6, 4, h), {0}); });
    sheet("closed_ball_as_sheet" + w, [&] { return ball; }); }
  sheet("loft_open", [&] { LoftOptions o; o.cap = false; return fastLoft({circlePath(F, 5), circlePath(frameZ({2, 0, 10}, {0, 0, 1}), 3), circlePath(frameZ({0, 0, 20}, {0, 0, 1}), 6)}, o); });
  sheet("wall_over_spline", [&] { return fastSweep1(linePath({{0, 0, 0}, {0, 0, 4}}), splinePath({{0, 0, 0}, {3, 4, 0}, {6, -2, 0}, {9, 1, 0}}), {}, nullptr, 0); });
  put("many_sheets", [&] { StepParts P; for (int i = 0; i < 5; ++i) P.sheets.push_back(without(makeCylinder(frameZ({12.0 * i, 0, 0}, {0, 0, 1}), 2 + 0.5 * i, 5), i % 2 ? std::vector<int>{1} : std::vector<int>{0, 1})); return P; });
  for (int k = 0; k < 2; ++k) { const Frame& f = k ? T : F; const std::string w = k ? "_tilted" : "";
    wire("line" + w, linePath({f.at(1, 2, 3), f.at(-4, 0, 9)})); wire("line_back" + w, {strandOf(lineCurve(f.o, f.at(1, 1, 1)), 0.2, 1.1, true)});
    wire("circle" + w, circlePath(f, 3)); wire("circle_begun_elsewhere" + w, {strandOf(circleCurve(f, 3), 1, 1 + TWO_PI)}); wire("circle_back" + w, {strandOf(circleCurve(f, 3), 1, 1 + TWO_PI, true)});
    wire("arc" + w, arcPath(f, 3, 0.7, 5.1)); wire("arc_past_start" + w, {strandOf(circleCurve(f, 3), 5, 8)}); wire("arc_back" + w, {strandOf(circleCurve(f, 3), 1, 3, true)});
    wire("ellipse" + w, ellipsePath(f, 5, 3)); wire("ellipse_tall" + w, ellipsePath(f, 3, 5)); { const Curve c = ellipsePath(f, 3, 5)[0].c; wire("ellipse_part" + w, {strandOf(c, 0.4, 3)}); wire("ellipse_part_back" + w, {strandOf(c, 0.4, 3, true)}); }
    const std::vector<P3> q{f.at(0, 0, 0), f.at(3, 4, 0), f.at(6, -2, 1), f.at(9, 1, 3), f.at(11, 5, 0)}; const Path sp = splinePath(q); wire("spline" + w, sp); wire("spline_part_back" + w, {strandOf(sp[0].c, 0.31, 1.7, true)}); wire("spline_closed" + w, splinePath(q, 3, true)); wire("spline_rational" + w, splinePath(q, 2, false, {1, 2, 0.5, 1, 3}));
    wire("parabola" + w, parabolaThrough(q[0], q[1], q[2], Third::Vertex)); wire("polyline" + w, linePath(q)); wire("polyline_closed" + w, linePath(q, true)); wire("outline_lines_arcs" + w, outlinePath(f, {{0, 0}, {9, 0}, {9, 5}, {0, 5}}, {0, 0.5, 0, -0.3})); wire("outline_back" + w, fsweep::backwards(outlinePath(f, {{0, 0}, {9, 0}, {9, 5}, {0, 5}}, {0, 0.5, 0, -0.3})));
    wire("through_points" + w, interpPath(q)); wire("helix" + w, helixPath(f, 3, 2, 9, 4)); Path mix = linePath({q[0], q[1]}); for (const Strand& s : splinePath({q[1], f.at(5, 9, 2), f.at(8, 3, 1), q[4]})) mix.push_back(s); wire("line_then_spline" + w, mix); }
  { const Solid s = fastBoolean(makeSphere(F, 5), makeCylinder(frameZ({2, 0, -9}, {0, 0, 1}), 2, 18), Op::Difference); int k = 0; for (const Edge& e : s.e) if (e.c.kind == Curve::Chain) wire("chain_" + std::to_string(k++), {strandOf(e)}); }
  auto mixed = [&](double unit) { StepParts P; P.unitInMetres = unit; P.solids = {makeBox(F, 1, 2, 3), makeSphere(frameZ({9, 0, 0}, {0, 0, 1}), 2)}; P.sheets = {without(makeCylinder(T, 2, 5), {0, 1}), without(makeBox(F, 2, 3, 4), {1})}; P.wires = {circlePath(F, 7), linePath({{0, 0, 0}, {1, 1, 1}, {2, 0, 0}}), splinePath({{0, 0, 9}, {3, 4, 9}, {6, -2, 9}, {9, 1, 9}})}; P.points = {{1, 2, 3}, {-4, 5, 6.5}}; return P; };
  put("points", [&] { StepParts P; P.points = {{1, 2, 3}, {-4, 5, 6.5}, {0, 0, 0}}; return P; }); put("mixed_mm", [&] { return mixed(1e-3); }); put("mixed_m", [&] { return mixed(1); }); put("mixed_inch", [&] { return mixed(0.0254); });
  std::printf("%d files, %d not made\n", g_made, g_failed); return g_failed ? 1 : 0; }
