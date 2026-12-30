// fb_rhino_edit.cpp - solids and what fb_offset.hpp, fb_push.hpp, fb_place.hpp make of them, as STEP files, for tools/rhino/compare_edit.py to do the same in Rhino 8.
//   clang++ -std=c++17 -O2 -Iinclude/ek -o build/rhino_edit tools/fb/fb_rhino_edit.cpp && mkdir -p build/rhino_edit_check && build/rhino_edit build/rhino_edit_check
//   then compare_edit.py in Rhino (MCP run_python), D set to that folder. It works in a document without a window and leaves the open ones alone.
#include "fast/fb_entry.hpp"
#include "fast/fb_push.hpp"
#include "fast/fb_prim.hpp"
#include "fast/fb_step_open.hpp"
#include <cstdio>
#include <fstream>
using namespace fb;
static std::string D; static FILE* J;
static void put(const std::string& n, Solid S) { S.unitInMetres = 0.001; S.unit = "millimetre"; std::ofstream(D + "/" + n + ".step") << (foff::isOpen(S) ? [&] { StepParts P; P.sheets = {S}; return writeStepParts(P); }() : writeStepFast(S)); }
template <class F> static void ours(const std::string& n, F f) { try { const Solid S = f(); put("o_" + n, S); std::fprintf(J, "{\"name\": \"%s\", \"faces\": %zu, \"area\": %.12g, \"volume\": %.12g}\n", n.c_str(), S.f.size(), fastArea(S), foff::isOpen(S) ? 0 : fastVolume(S)); } catch (const FastError& e) { std::fprintf(J, "{\"name\": \"%s\", \"refused\": \"%s: %s\"}\n", n.c_str(), e.kind.c_str(), e.what()); } }
static int faceAt(const Solid& S, const P3& p, const P3& n) { for (size_t f = 0; f < S.f.size(); ++f) { const Surf& s = S.f[f].s; if (s.kind == Surf::Plane && std::fabs(s.side(p)) < 1e-9 && dot(s.f.z * (S.f[f].flip ? -1 : 1), n) > 0.9) return (int)f; } return -1; }
int main(int, char** v) { D = v[1]; J = std::fopen((D + "/ours.jsonl").c_str(), "w"); const Frame F; const Solid box = makeBox({0, 0, 0}, {10, 20, 30}); std::vector<FilletPick> all; for (int i = 0; i < 12; ++i) all.push_back({i, 2}); const Solid soft = fastFillet(box, all), ball = fastBoolean(makeBox({-18, 19, 0}, {2, 39, 16}), makeSphere(frameZ({0, 36, 16}, {0, 0, 1}), 9), Op::Union), bump = makeBumpy(F, 10, 10, {3, 4, 3, 2, 4, 6, 4, 3, 3, 4, 5, 3, 2, 3, 4, 3}), sheet = faceSheet(bump, 1), L = makePrism(F, {{0, 0}, {10, 0}, {10, 4}, {4, 4}, {4, 10}, {0, 10}}, {}, 0, 5), pyr = makePyramid(F, 4, 6, 3, 4), rod = makeCylinder(F, 5, 10);
  put("i_box", box); put("i_soft", soft); put("i_ball", ball); put("i_bump", bump); put("i_sheet", sheet); put("i_L", L); put("i_pyr", pyr); put("i_rod", rod); const P3 Z{0, 0, 1}; const int st = faceAt(soft, {5, 10, 30}, Z), bt = faceAt(ball, {-15, 22, 16}, Z);
  ours("shell_soft_thick_open", [&] { return shellSolid(soft, 2.5, {st}); }); ours("shell_soft_thin_open", [&] { return shellSolid(soft, 1, {st}); }); ours("shell_ball_open", [&] { return shellSolid(ball, 1, {bt}); }); ours("shell_box_open", [&] { return shellSolid(box, 1, {1}); }); ours("shell_box_out", [&] { return shellSolid(box, -1, {1}); }); ours("shell_bump_open", [&] { return shellSolid(bump, 0.5, {0}); }); ours("shell_pyr_open", [&] { return shellSolid(pyr, 0.5, {1}); });
  OffsetOptions r; r.round = true; ours("offset_box_sharp", [&] { return offsetSolid(box, 1); }); ours("offset_box_round", [&] { return offsetSolid(box, 1, r); }); ours("offset_L_round", [&] { return offsetSolid(L, 1, r); }); ours("offset_bump_sharp", [&] { return offsetSolid(bump, 0.5); }); ours("offset_bump_round", [&] { return offsetSolid(bump, 0.5, r); }); ours("offset_sheet", [&] { return offsetSheet(sheet, 0.5); }); ours("offset_sheet_solid", [&] { return thicken(sheet, 0.5); });
  ours("move_box_up", [&] { return moveParts(box, {{1}, {}, {}}, P3{0, 0, 5}); }); ours("move_box_slant", [&] { return moveParts(box, {{1}, {}, {}}, P3{3, 0, 5}); }); ours("move_pyr_down", [&] { return moveParts(pyr, {{1}, {}, {}}, P3{0, 0, -1}); }); for (bool line : {false, true}) for (int e = 0; e < 4; ++e) ours(std::string("extend_") + (line ? "line_" : "smooth_") + std::to_string(e), [&] { ExtendOptions o; o.straight = line; return extendSheet(sheet, e, 1.5, o); });
  std::fclose(J);
  // the frames on the face, where Rhino gives one: u, v of the surface as it stands in the file
  FILE* g = std::fopen((D + "/frames.txt").c_str(), "w"); for (const Spot& s : gridOn(sheet, 0, 4, 3)) std::fprintf(g, "%.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g\n", s.f.o.x, s.f.o.y, s.f.o.z, s.f.x.x, s.f.x.y, s.f.x.z, s.f.z.x, s.f.z.y, s.f.z.z); std::fclose(g); }
