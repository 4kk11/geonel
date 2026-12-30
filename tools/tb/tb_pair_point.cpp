// tb_pair_point — points asked of the kernel: two solids of ONE STEP file read as tools/tb/tb_pair_out.cpp reads them, one
// Boolean of the two, and for every point given: is it in the first solid, in the second, in the result
// (tbPointInSolid of tb_boolean.hpp: exact; 1 in, 0 out, "refused" when the point is on the boundary or too near)?
// For a point on which Rhino's IsPointInside and the kernel's result differ (tools/tb/tb_pair_rhino.py compare, column c).
//
//   tb_pair_point <file> <k1> <k2> <op> <scale> x y z [x y z ...]
//       op: 0 union, 1 intersection, 2 difference. The coordinates are multiplied by <scale> (Rhino brings a file in
//       metres in as millimetres: 0.001).
//
// build (Windows, llvm-mingw):
//   clang++ -std=c++17 -O2 -Iinclude -Itools/tb tools/tb/tb_pair_point.cpp -o build/tb_pair_point.exe -Wl,--stack,8388608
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
using pairtool::esc;

static std::string ask(const TbSolid& T, const V3& p) {
  try { return std::to_string(tbPointInSolid(T, p)); }
  catch (const std::exception& e) { return std::string("\"refused: ") + esc(e.what()) + "\""; }
}

int main(int argc, char** argv) {
  if (argc < 9 || (argc - 6) % 3) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  std::ifstream f(argv[1], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf();
  try {
    const std::vector<LooseBrep> bs = readStep(ss.str());
    const size_t k[2] = {(size_t)std::atoi(argv[2]), (size_t)std::atoi(argv[3])}; if (k[0] >= bs.size() || k[1] >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    const int opArg = std::atoi(argv[4]); const Op op = opArg == 0 ? Op::Union : opArg == 1 ? Op::Intersection : Op::Difference;
    const double scale = std::atof(argv[5]);
    // ---- reading: the lines of tools/tb/tb_pair_out.cpp
    TbSolid T[2]; double lo[3], hi[3]; geonel::exact::TbShared fileSurfaces; double size = 0;
    for (int i = 0; i < 2; ++i) { if (!pairtool::sizeOf(bs[k[i]], lo, hi)) continue; size = std::max(size, std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]))); }
    if (size > 0) geonel::exact::tbReadUnit() = geonel::exact::tbUnitOf(size);
    if (geonel::exact::tbReadUnit() > 0) { fileSurfaces.eps = geonel::exact::tbSharedEps(geonel::exact::tbReadUnit()); geonel::exact::tbShared() = &fileSurfaces; }
    for (int i = 0; i < 2; ++i) {
      const LooseBrep& b = bs[k[i]];
      if (!pairtool::sizeOf(b, lo, hi)) { std::printf("{\"status\": \"not read\"}\n"); return 0; }
      const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
      std::string why; const char* via = "tb";
      if (!pairtool::readSolid(b, 1e-5 * diag, T[i], why, via)) { std::printf("{\"status\": \"not read\", \"why\": \"%s\"}\n", esc(why).c_str()); return 0; }
    }
    geonel::exact::tbReadUnit() = 0; geonel::exact::tbShared() = nullptr;
    const TbSolid R = tbBoolean(T[0], T[1], op);
    std::printf("{\"status\": \"solved\", \"volume\": %.17g, \"points\": [", R.faces.empty() ? 0.0 : tbVolume(R).mean());
    for (int i = 6; i + 2 < argc; i += 3) {
      const V3 p(Q::fromDouble(std::atof(argv[i]) * scale), Q::fromDouble(std::atof(argv[i + 1]) * scale), Q::fromDouble(std::atof(argv[i + 2]) * scale));
      std::printf("%s{\"p\": [%.17g, %.17g, %.17g], \"in_a\": %s, \"in_b\": %s, \"in_result\": %s}", i > 6 ? ", " : "", std::atof(argv[i]) * scale, std::atof(argv[i + 1]) * scale, std::atof(argv[i + 2]) * scale,
                  ask(T[0], p).c_str(), ask(T[1], p).c_str(), ask(R, p).c_str());
      std::fflush(stdout);
    }
    std::printf("]}\n");
  } catch (const std::exception& e) { std::printf("{\"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 1; }
  return 0;
}
