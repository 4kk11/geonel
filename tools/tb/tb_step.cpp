// tb_step — one solid of a STEP file as a B-rep of trimmed faces (tb.hpp, step_tb.hpp), in a process of its own.
// Prints one line of JSON. The file is only read as text; nothing in it is run.
//
//   tb_step count <file>                     how many solids the file holds
//   tb_step read  <file> <k> [reltol]        read solid k (tbSolidOfBrep): faces, edges, vertices, the volume three ways
//                                            (refused for an edge away from its surfaces, and no reltol given: what
//                                            ten times the tolerance would read is told beside, as "loose")
//   tb_step cut   <file> <k> <axis> <frac> [reltol]
//                                            read it, then cut it by the plane x_axis = lo + frac (hi - lo) of its
//                                            bounding box (tbCut): the two parts, their volumes, the sum against the whole
//   tb_step cut2  <file> <k> <axis> <frac> <axis2> <frac2> [reltol]
//                                            the part below of the first cut, cut again
// reltol: the tolerance of reading as a part of the size of the solid (default 1e-5). The volumes are in the file's units.
#include "geonel/exact/step_tb.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
using namespace geonel::exact;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(const std::string& s) { std::string o; for (char c : s) { if (c == '"' || c == 92) o += (char)92; if ((unsigned char)c >= 32) o += c; } return o; }
static void volume(const char* name, const TbSolid& T) {
  if (T.faces.empty()) { std::printf(", \"%s\": null", name); return; }
  const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
  std::printf(", \"%s\": {\"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"rings\": %zu, \"arcs\": %zu, \"volume\": %.17g, \"volume_spread\": %.3g}", name, c.faces, c.edges, c.vertices, c.rings, c.arcs, v.mean(), v.spread());
}
int main(int argc, char** argv) {
  if (argc < 3) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  const std::string mode = argv[1];
  std::ifstream f(argv[2], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf();
  try {
    const std::vector<LooseBrep> bs = readStep(ss.str());
    if (mode == "count") { std::printf("{\"status\": \"count\", \"solids\": %zu, \"faces\": [", bs.size()); for (size_t i = 0; i < bs.size(); ++i) std::printf("%s%zu", i ? ", " : "", bs[i].faces.size()); std::printf("]}\n"); return 0; }
    const size_t k = argc > 3 ? (size_t)std::atoi(argv[3]) : 0; if (k >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    const LooseBrep& b = bs[k];
    const int nCut = mode == "cut" ? 1 : mode == "cut2" ? 2 : 0; const int relArg = 4 + 2 * nCut;
    if (argc < relArg) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
    const double rel = argc > relArg ? std::atof(argv[relArg]) : 1e-5;
    double lo[3], hi[3]; const bool boxed = tbBoxOfBrep(b, lo, hi);
    const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), tol = rel * diag;
    if (!boxed) { std::printf("{\"file_faces\": %zu, \"status\": \"not read\", \"seconds\": 0, \"why\": \"no edges (a solid of faces without edges: not yet)\"}\n", b.faces.size()); return 0; }
    std::printf("{\"file_faces\": %zu, \"diag\": %.6g, \"tol\": %.3g", b.faces.size(), diag, tol); std::fflush(stdout);
    { std::map<std::string, int> kinds; for (const LooseBFace& fc : b.faces) { const LooseSurface& ls = b.surfs[(size_t)fc.surf]; ++kinds[ls.kind == 0 ? "PLANE" : ls.type.empty() ? "?" : ls.type]; }
      std::printf(", \"surfaces\": {"); bool first = true; for (const auto& kv : kinds) { std::printf("%s\"%s\": %d", first ? "" : ", ", esc(kv.first).c_str(), kv.second); first = false; } std::printf("}"); }
    TbSolid T; std::string why; double t0 = now();
    if (!tbSolidOfBrep(b, tol, T, why)) {
      std::printf(", \"status\": \"not read\", \"seconds\": %.3f, \"why\": \"%s\"", now() - t0, esc(why).c_str());
      // (a file whose own curves are approximations, farther from its surfaces than the tolerance: what a tolerance
      //  ten times as large would read is told beside the refusal - the status stays "not read")
      if (argc <= relArg && nCut == 0 && why.find("a point of an edge is not on the surfaces") == 0) {
        std::fflush(stdout); TbSolid L; std::string w2; t0 = now();
        if (tbSolidOfBrep(b, 10 * tol, L, w2)) { std::printf(", \"loose_reltol\": %.3g, \"loose_seconds\": %.3f", 10 * rel, now() - t0); volume("loose", L); }
        else std::printf(", \"loose_reltol\": %.3g, \"loose_why\": \"%s\"", 10 * rel, esc(w2).c_str());
      }
      std::printf("}\n"); return 0; }
    std::printf(", \"read_seconds\": %.3f", now() - t0); volume("solid", T); std::fflush(stdout);
    if (nCut == 0) { std::printf(", \"status\": \"read\"}\n"); return 0; }
    TbSolid cur = T;
    for (int c = 0; c < nCut; ++c) {
      const int ax = std::atoi(argv[4 + 2 * c]); const double fr = std::atof(argv[5 + 2 * c]);
      V3 n(Q(0), Q(0), Q(0)); n[ax] = Q(1); const Q d = Q::fromDouble(lo[ax] + fr * (hi[ax] - lo[ax]));
      t0 = now(); std::array<TbSolid, 2> parts;
      try { parts = tbCut(cur, n, d); }
      catch (const BoolError& e) { if (e.stage == "internal") throw; std::printf(", \"status\": \"cut %d refused\", \"cut_seconds\": %.3f, \"why\": \"%s\"}\n", c + 1, now() - t0, esc(e.what()).c_str()); return 0; }
      std::printf(", \"cut%d_seconds\": %.3f", c + 1, now() - t0);
      volume(c ? "below2" : "below", parts[0]); volume(c ? "above2" : "above", parts[1]); std::fflush(stdout);
      cur = parts[0]; if (cur.faces.empty()) break;
    }
    std::printf(", \"status\": \"cut\"}\n");
  } catch (const std::exception& e) { std::printf(", \"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 1; }
  return 0;
}
