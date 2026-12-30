// tb_pair_out — two solids of ONE STEP file, read as the measurement of pairs reads them (tools/tb/tb_bool_step.cpp
// `pair`: one unit of length for both, the second with the list of the surfaces of the first), one Boolean of the two
// (tb_boolean.hpp), and the two solids and the result WRITTEN as STEP files (tb_step_out.hpp) in the unit of length of
// the file they came from - for another system to judge (Rhino: tools/tb/tb_pair_rhino.py, tools/rhino/rhino_pairbool.py).
// Prints one line of JSON. The file is only read as text.
//
//   tb_pair_out <file> <k1> <k2> <op> <prefix>        op: 0 union, 1 intersection, 2 difference (k1 - k2)
//       writes <prefix>_a.step (solid k1), <prefix>_b.step (solid k2) and <prefix>_r.step (the result; not when the
//       result is empty: "result": {"faces": 0, ...}). A file that is there already is written again.
//   TB_PAIR_NO_OPERANDS=1: only the result is written (the operands of a pair are the same for its three operations).
//   TB_BACK=n: every file written is read back by the kernel's own reader and held against its solid (tb_step_out.hpp,
//   tbStepReadBack: the faces, the volume, n points; TB_BACK_LIMIT seconds for the points, default 20): "back" in the JSON.
//   A file read back as ANOTHER solid is not kept ("write": "withdrawn").
//
// build (Windows, llvm-mingw):
//   clang++ -std=c++17 -O2 -Iinclude tools/tb/tb_pair_out.cpp -o build/tb_pair_out.exe -Wl,--stack,8388608
#include "geonel/exact/tb_step_out.hpp"
#include "geonel/exact/step_tb_tangent.hpp"
#include "geonel/exact/tb_boolean.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
namespace pairtool {
#define main tb_bool_step_main
#include "tb_bool_step.cpp"
#undef main
}
#pragma GCC diagnostic pop
using namespace geonel::exact;
using pairtool::esc; using pairtool::now;

// one solid written: what the writer reports, the box of the solid, and the file
static std::string writeOne(const char* key, const TbSolid& T, const std::string& path, const StepLength& length, bool keep) {
  char buf[1200]; std::string js = std::string(", \"") + key + "\": {";
  if (T.faces.empty()) return js + "\"faces\": 0, \"volume\": 0, \"volume_spread\": 0}";
  const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
  std::snprintf(buf, sizeof buf, "\"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"volume\": %.17g, \"volume_spread\": %.3g, \"tangent\": %s", c.faces, c.edges, c.vertices, v.mean(), v.spread(), tbHasTangent(T) ? "true" : "false"); js += buf;
  if (!keep) return js + "}";
  std::string text; TbStepReport R; const double t0 = now();
  try { TbStepOptions o; o.length = length; if (std::getenv("TB_STEP_OLD")) o.prove = o.poles = false;  // (TB_STEP_OLD: the parts of a face from the display mesh, every sphere along z, as until 2026-12-21 - to see what the checks of the writer catch)
    text = tbWriteStep(T, key, &R, o); }
  catch (const BoolError& e) { return js + ", \"write\": \"" + (e.stage == "internal" ? "error" : "refused") + "\", \"why\": \"" + esc(e.what()) + "\"}"; }
  catch (const std::exception& e) { return js + ", \"write\": \"error\", \"why\": \"" + esc(e.what()) + "\"}"; }
  const double tw = now() - t0; std::string backJs; bool withdrawn = false;
  // TB_BACK=n: the file is read back by the kernel's own reader and held against the solid (tbStepReadBack: faces,
  // volume, n points). Read back as ANOTHER solid: the file is not kept ("write": "withdrawn").
  if (const char* nb = std::getenv("TB_BACK")) { const char* lim = std::getenv("TB_BACK_LIMIT");
    try { const TbStepBack B = tbStepReadBack(T, text, R, std::atoi(nb), lim ? std::atof(lim) : 20.0);
      char bb[400]; std::snprintf(bb, sizeof bb, ", \"back\": {\"verdict\": \"%s\", \"solids\": %zu, \"read\": %zu, \"faces\": %zu, \"volume\": %.17g, \"rel\": %.3g, \"asked\": %d, \"told\": %d, \"wrong\": %d, \"seconds\": %.3f, \"point_seconds\": %.3f, \"why\": \"",
                                 B.verdict > 0 ? "same" : B.verdict == 0 ? "not read back" : "ANOTHER SOLID", B.solids, B.read, B.faces, B.volume, B.rel, B.asked, B.told, B.wrong, B.seconds, B.pointSeconds);
      backJs = bb + esc(B.why) + "\"}"; withdrawn = B.verdict < 0; }
    catch (const std::exception& e) { backJs = ", \"back\": {\"verdict\": \"error\", \"why\": \"" + esc(e.what()) + "\"}"; } }
  if (withdrawn) { std::remove(path.c_str()); return js + ", \"write\": \"withdrawn\", \"why\": \"the file read back is another solid\"" + backJs + "}"; }
  std::ofstream(path, std::ios::binary) << text; js += backJs;
  std::snprintf(buf, sizeof buf, ", \"write\": \"written\", \"write_seconds\": %.3f, \"box\": [%.9g, %.9g, %.9g, %.9g, %.9g, %.9g], \"written\": {\"solids\": %zu, \"voids\": %zu, \"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"surfaces\": [%zu, %zu, %zu, %zu, %zu, %zu], \"curves\": [%zu, %zu, %zu, %zu], \"spline_error\": %.3g, \"conic_error\": %.3g, \"surface_error\": %.3g, \"vertex_error\": %.3g, \"pair_error\": %.3g, \"seam_faces\": %zu, \"aimed\": %zu, \"pole_faces\": %zu, \"uncertainty\": %.3g, \"unit\": \"%s\", \"unit_metres\": %.17g}",
                tw, R.lo[0], R.lo[1], R.lo[2], R.hi[0], R.hi[1], R.hi[2], R.solids, R.voids, R.faces, R.edges, R.vertices, R.surfaces[0], R.surfaces[1], R.surfaces[2], R.surfaces[3], R.surfaces[4], R.surfaces[5], R.curves[0], R.curves[1], R.curves[2], R.curves[3], R.splineError, R.conicError, R.surfaceError, R.vertexError, R.pairError, R.seamFaces, R.aimed, R.poleFaces, R.uncertainty, length.name.c_str(), length.metres);
  return js + buf + ", \"path\": \"" + esc(path) + "\"}";
}

int main(int argc, char** argv) {
  if (argc < 6) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  std::ifstream f(argv[1], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf(); const std::string prefix = argv[5]; const bool operands = !std::getenv("TB_PAIR_NO_OPERANDS");
  try {
    const std::vector<LooseBrep> bs = readStep(ss.str());
    const size_t k[2] = {(size_t)std::atoi(argv[2]), (size_t)std::atoi(argv[3])}; if (k[0] >= bs.size() || k[1] >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    const int opArg = std::atoi(argv[4]); const Op op = opArg == 0 ? Op::Union : opArg == 1 ? Op::Intersection : Op::Difference;
    // ---- reading: exactly the lines of twoSolids() of tools/tb/tb_bool_step.cpp for `pair`
    TbSolid T[2]; double lo[3], hi[3]; geonel::exact::TbShared fileSurfaces; double size = 0;
    for (int i = 0; i < 2; ++i) { if (!pairtool::sizeOf(bs[k[i]], lo, hi)) continue; size = std::max(size, std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]))); }
    if (size > 0 && !std::getenv("GEONEL_TB_OWNUNIT")) geonel::exact::tbReadUnit() = geonel::exact::tbUnitOf(size);
    if (geonel::exact::tbReadUnit() > 0 && !std::getenv("GEONEL_TB_NOSHARED")) { fileSurfaces.eps = geonel::exact::tbSharedEps(geonel::exact::tbReadUnit()); geonel::exact::tbShared() = &fileSurfaces; }
    std::printf("{\"mode\": \"pair out\"");
    for (int i = 0; i < 2; ++i) {
      const LooseBrep& b = bs[k[i]];
      if (!pairtool::sizeOf(b, lo, hi)) { std::printf(", \"status\": \"not read\", \"which\": %d, \"why\": \"nothing to measure\"}\n", i); return 0; }
      const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
      std::string why; const char* via = "tb";
      if (!pairtool::readSolid(b, 1e-5 * diag, T[i], why, via)) { std::printf(", \"status\": \"not read\", \"which\": %d, \"why\": \"%s\"}\n", i, esc(why).c_str()); return 0; }
      std::printf(", \"via%d\": \"%s\"", i, via); std::fflush(stdout);
    }
    geonel::exact::tbReadUnit() = 0; geonel::exact::tbShared() = nullptr;
    const StepLength length = bs[k[0]].length;
    std::printf(", \"unit\": \"%s\", \"unit_metres\": %.17g, \"unit_stated\": %s", length.name.c_str(), length.metres, length.stated ? "true" : "false");
    std::printf("%s", writeOne("a", T[0], prefix + "_a.step", length, operands).c_str());
    std::printf("%s", writeOne("b", T[1], prefix + "_b.step", length, operands).c_str()); std::fflush(stdout);
    const double t0 = now(); TbSolid R; geonel::exact::tbFlushContact() = -1;
    try { R = tbBoolean(T[0], T[1], op); }
    catch (const BoolError& e) { std::printf(", \"status\": \"%s\", \"stage\": \"%s\", \"seconds\": %.3f, \"why\": \"%s\"}\n", e.stage == "internal" ? "error" : "refused", esc(e.stage).c_str(), now() - t0, esc(e.what()).c_str()); return 0; }
    std::printf(", \"seconds\": %.3f, \"contact\": %d", now() - t0, geonel::exact::tbFlushContact()); std::fflush(stdout);
    std::printf("%s", writeOne("result", R, prefix + "_r.step", length, true).c_str());
    std::printf(", \"cusps\": %d", geonel::exact::tbCusps(R));  // (tangent edges of the result whose two faces lie on one side of the auxiliary plane: tb.hpp, tbCusp)
    std::printf(", \"status\": \"solved\"}\n");
  } catch (const std::exception& e) { std::printf(", \"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 1; }
  return 0;
}
