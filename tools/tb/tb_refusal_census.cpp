// tb_refusal_census — for one solid of a STEP file that the readers of trimmed B-reps refuse: EVERY reason of the pass
// that tells which edges are tangent (step_tb_tangent.hpp), not only the first, counted per edge. A measurement, to
// see what a solid would still be refused for if one of its reasons were read (docs/DECISIONS.md, 2026-12-18).
// Prints one line of JSON. The file is only read as text; nothing in it is run.
//
//   tb_refusal_census <file> <k> [reltol]
//
// "written": the solid as the file gives it; "joined": with the B-spline surfaces that share a border made one
// (ttJoinFree; absent when nothing can be joined). Each: "edges": {reason: number of edges}, "after": what the making
// of the description says when no edge is refused ("" when the description is made: the solid then goes on to
// tbBuild / tbCheck / ttProve, which this tool does not run). The borders in planes are read as rails (the second
// reading of ttSolidOfBrep), so that "on a plane" is counted only where a rail is not read either.
#include "geonel/exact/step_tb_tangent.hpp"
#include <fstream>
#include <sstream>
using namespace geonel::exact;
using namespace steptrim_detail;

static std::string esc(const std::string& s) { std::string o; for (char c : s) { if (c == '"' || c == 92) o += (char)92; if ((unsigned char)c >= 32) o += c; } return o; }

static void one(const char* name, const LooseBrep& b, double tol) {
  std::map<std::string, int> cen; stt_detail::edgeCensus() = &cen; stt_detail::railPass() = true;
  TtSpec spec; std::string why; bool ok = false;
  try { ok = ttSpecOfBrep(b, tol, spec, why); } catch (const BoolError& e) { why = std::string("thrown: ") + e.what(); } catch (const std::exception& e) { why = std::string("thrown: ") + e.what(); }
  stt_detail::edgeCensus() = nullptr; stt_detail::railPass() = false;
  std::printf("\"%s\": {\"edges\": {", name); bool first = true;
  for (const auto& kv : cen) { std::printf("%s\"%s\": %d", first ? "" : ", ", esc(kv.first).c_str(), kv.second); first = false; }
  std::printf("}, \"spec\": %s, \"after\": \"%s\"}", ok ? "true" : "false", cen.empty() && !ok ? esc(why).c_str() : "");
}

int main(int argc, char** argv) {
  if (argc < 3) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  std::ifstream f(argv[1], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf();
  try {
    const std::vector<LooseBrep> bs = readStep(ss.str());
    const size_t k = (size_t)std::atoi(argv[2]); if (k >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    const LooseBrep& b = bs[k]; const double rel = argc > 3 ? std::atof(argv[3]) : 1e-5;
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const LooseBFace& fc : b.faces) for (const auto& l : fc.loops) for (const LooseUse& u : l) { const LooseEdge& e = b.edges[(size_t)u.edge]; if (e.v0 < 0 || e.v1 < 0) continue; for (const auto& x : edgePoints(b, e, 32)) for (size_t c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], x[c]); hi[c] = std::max(hi[c], x[c]); } }
    if (!(lo[0] <= hi[0])) { std::printf("{\"status\": \"no edges\"}\n"); return 0; }
    const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), tol = rel * diag;
    std::printf("{\"file_faces\": %zu, ", b.faces.size());
    one("written", b, tol);
    LooseBrep joined; const int joints = ttJoinFree(b, tol, joined);
    if (joints > 0) { std::printf(", \"joints\": %d, ", joints); one("joined", joined, tol); }
    std::printf(", \"status\": \"done\"}\n");
  } catch (const std::exception& e) { std::printf("{\"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 0; }
  return 0;
}
