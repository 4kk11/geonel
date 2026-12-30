// tests_fast_units — what is made of a solid in inches is in inches. An operation that forgets the unit gives numbers that are right and a file that is not: writeStepFast takes a
// solid without a unit for millimetres. Every operation on one block (and on a sheet of it), asked for its unit, and the file read back against the volume in cubic metres.
#include "fast/fb_affine.hpp"
#include "fast/fb_boolean.hpp"
#include "fast/fb_cap.hpp"
#include "fast/fb_chamfer.hpp"
#include "fast/fb_connect.hpp"
#include "fast/fb_corners.hpp"
#include "fast/fb_extend.hpp"
#include "fast/fb_extrude.hpp"
#include "fast/fb_feature.hpp"
#include "fast/fb_fillet_vary.hpp"
#include "fast/fb_local.hpp"
#include "fast/fb_many.hpp"
#include "fast/fb_mend.hpp"
#include "fast/fb_offset.hpp"
#include "fast/fb_offset_parts.hpp"
#include "fast/fb_push.hpp"
#include "fast/fb_sew.hpp"
#include "fast/fb_split.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_taper.hpp"
#include "fast/fb_trim.hpp"
#include "fast/fb_volume.hpp"
#include <cstdio>
#include <functional>
#include <map>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c) { ++g_bad; std::printf("FAILED %s\n", w.c_str()); } }
static Solid inches(Solid S) { S.unit = "INCH"; S.unitInMetres = 0.0254; return S; }
static int faceTo_(const Solid& S, const P3& n) { for (size_t f = 0; f < S.f.size(); ++f) { const Face& F = S.f[f]; if (F.s.kind == Surf::Plane && dot(F.s.f.z, n) * (F.flip ? -1 : 1) > 1 - 1e-9) return (int)f; } return -1; }

int main() {
  const Solid B = inches(makeBox({0, 0, 0}, {4, 3, 2})), C = inches(makeCylinder(frameZ({2, 1.5, 1}, {0, 0, 1}), 0.5, 3)), D = inches(fastBoolean(B, C, Op::Difference)); const int top = faceTo_(B, {0, 0, 1}), side = faceTo_(B, {1, 0, 0}); const Solid sheet = faceSheet(B, top);
  Frame turn = frameZ({7, 8, 9}, {1, 2, 3});
  struct Case { const char* name; std::function<std::vector<Solid>()> f; }; auto one = [](Solid S) { return std::vector<Solid>{std::move(S)}; };
  const std::vector<Case> l = {
    {"union", [&] { return one(fastBoolean(B, C, Op::Union)); }}, {"intersection", [&] { return one(fastBoolean(B, C, Op::Intersection)); }}, {"difference", [&] { return one(fastBoolean(B, C, Op::Difference)); }},
    {"moved", [&] { return one(moved(B, turn)); }}, {"mirrored", [&] { return one(mirrored(D, {9, 0, 0}, {1, 0, 0})); }}, {"as B-splines", [&] { return one(nurbsSolid(D)); }},
    {"fillet", [&] { return one(fastFillet(B, {{0, 0.2}})); }}, {"chamfer", [&] { std::vector<ChamferPick> p(1); p[0].edge = 0; p[0].a = p[0].b = 0.2; return one(fastChamfer(B, p)); }},
    {"offset outwards", [&] { return one(offsetSolid(B, 0.2)); }}, {"offset inwards", [&] { return one(offsetSolid(D, -0.1)); }}, {"offset by parts", [&] { return one(offsetByParts(D, -0.1)); }},
    {"shell, closed", [&] { return one(shellSolid(B, 0.2)); }}, {"shell, open", [&] { return one(shellSolid(B, 0.2, {top})); }}, {"shell outwards", [&] { return one(shellSolid(B, -0.2)); }}, {"shell of a bored block", [&] { return one(shellSolid(D, 0.1)); }}, {"shell by parts", [&] { return one(shellByParts(D, 0.1)); }},
    {"offset of a sheet", [&] { return one(offsetSheet(sheet, 0.2)); }}, {"thickened", [&] { return one(thicken(sheet, 0.2)); }}, {"extruded", [&] { return one(extrudeSheetTo(sheet, {2, 1, 9})); }}, {"tapered", [&] { return one(taperSheet(sheet, 1, 0.1)); }},
    {"a face pushed", [&] { return one(pushFace(B, side, 0.5)); }}, {"a face slid", [&] { return one(slideFaces(B, {side}, {0.3, 0, 0})); }},
    {"pieces", [&] { return fsplit::pieces(D); }}, {"as solids", [&] { return asSolids(D); }}, {"one face", [&] { return one(sheet); }}, {"thickened to both sides", [&] { OffsetOptions o; o.both = true; return one(thicken(sheet, 0.2, o)); }}, {"a wall on both sides of a block", [&] { OffsetOptions o; o.both = true; return one(thicken(B, 0.2, o)); }}, {"sheets joined", [&] { return joinSheets(explodeSheet(B)); }}, {"exploded", [&] { return explodeSheet(B); }},
    {"a face left out", [&] { return deleteFaces(B, {top}); }}, {"holes capped", [&] { return one(capHoles(deleteFaces(B, {top})[0])); }}, {"edges merged", [&] { return one(mergeEdges(splitEdge(B, 0, B.e[0].c.eval(0.5 * (B.e[0].t0 + B.e[0].t1))))); }}, {"an edge of a sheet drawn out", [&] { return one(extendEdge(sheet, 0, 0.5)); }},
    {"a sheet split", [&] { return splitSheet(sheet, {C}); }}, {"a feature left out", [&] { int f = 0; while (D.f[(size_t)f].s.kind != Surf::Cylinder) ++f; return one(withoutFeature(D, f)); }},
  };
  for (const Case& c : l) { std::vector<Solid> r; try { r = c.f(); } catch (const FastError& e) { ok(false, std::string(c.name) + ": refused: " + e.kind + ": " + e.what()); continue; } ok(!r.empty(), std::string(c.name) + ": nothing");
    for (const Solid& S : r) { ok(std::fabs(S.unitInMetres - 0.0254) < 1e-15 && S.unit == "INCH", std::string(c.name) + ": the unit is \"" + S.unit + "\", " + std::to_string(S.unitInMetres) + " m"); std::map<int, int> uses; for (const Face& f : S.f) for (const Ring& q : f.rings) for (const Half& h : q.h) ++uses[h.e]; bool closed = !S.f.empty(); for (const auto& u : uses) closed = closed && u.second == 2; if (!closed) continue;
      double v = 0; for (const StepSolid& s : readStepFast(writeStepFast(S))) v += fastVolume(s.s) * std::pow(s.s.unitInMetres > 0 ? s.s.unitInMetres : 1e-3, 3); const double want = fastVolume(S) * std::pow(0.0254, 3); ok(std::fabs(v - want) <= 1e-6 * want, std::string(c.name) + ": the file holds " + std::to_string(v * 1e6) + " cm3, not " + std::to_string(want * 1e6)); } }
  std::printf("tests_fast_units: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
