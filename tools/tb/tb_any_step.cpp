// tb_any_step — one solid of a STEP file through the one entrance (tb_any.hpp), in a process of its own. Prints one
// line of JSON. The file is only read as text; nothing in it is run.
//
//   tb_any_step read <file> <k> [reltol]     solid k as a B-rep of trimmed faces by either way (tbSolidOfBrepAny:
//                                            "via": "tb" or "tangent"); then, not part of the time of reading, the faces
//                                            in one plane put together (tbMergePlanes): done / nothing to do / refused
//   tb_any_step check <file> <k> [reltol]    read it so, and ask tbCheck of what was read once more (all its checks, the
//                                            search for crossing edges too): "check": "ok", or why not
//   tb_any_step cut <file> <k> <axis> <frac> [reltol]
//                                            read it, then cut it by the plane x_axis = lo + frac (hi - lo) of its box
//   tb_any_step any <file> <k> [tol]         solid k by anyOfBrep (the reader so far first - at 1e-6 of the size of the
//                                            solid, or at the length tol where one is given; then as a TbSolid):
//                                            which kind, its volume, closed
//   tb_any_step mesh <file> <k> [n]          read it as a TbSolid and mesh it (tb_mesh.hpp), n parts per patch side:
//                                            triangles, closed or not, the volume of the mesh against the solid's
// reltol: the tolerance of reading as a part of the size of the solid (default 1e-5).
#include "geonel/exact/tb_any.hpp"
#include "geonel/exact/tb_mesh.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
using namespace geonel::exact;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(const std::string& s) { std::string o; for (char c : s) { if (c == '"' || c == 92) o += (char)92; if ((unsigned char)c >= 32 && (unsigned char)c < 127) o += c; } return o; }
static void volume(const char* name, const TbSolid& T) {
  if (T.faces.empty()) { std::printf(", \"%s\": null", name); return; }
  const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
  std::printf(", \"%s\": {\"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"rings\": %zu, \"arcs\": %zu, \"volume\": %.17g, \"volume_spread\": %.3g}", name, c.faces, c.edges, c.vertices, c.rings, c.arcs, v.mean(), v.spread());
}
int main(int argc, char** argv) {
  if (argc < 4) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  const std::string mode = argv[1];
  std::ifstream f(argv[2], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf();
  try {
    const std::vector<LooseBrep> bs = readStep(ss.str());
    const size_t k = (size_t)std::atoi(argv[3]); if (k >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    const LooseBrep& b = bs[k];
    if (mode == "any") {
      const double tol = argc > 4 ? std::atof(argv[4]) : 0; const double t0 = now();
      const AnyRead r = anyOfBrep(b, tol);
      std::printf("{\"file_faces\": %zu, \"seconds\": %.3f, \"tol\": %.6g", b.faces.size(), now() - t0, r.tol);
      if (!r.ok) { std::printf(", \"status\": \"not read\", \"why\": \"%s\", \"why_tb\": \"%s\", \"why_tangent\": \"%s\"}\n", esc(r.why).c_str(), esc(r.tb.why).c_str(), esc(r.tb.whyTangent).c_str()); return 0; }
      std::printf(", \"kind\": \"%s\", \"via\": \"%s\", \"volume\": %.17g, \"closed\": %s, \"status\": \"read\"}\n", r.solid.isTb() ? "tb" : "mixed", esc(r.solid.isTb() ? r.tb.via : r.way).c_str(), anyVolume(r.solid), anyClosed(r.solid) ? "true" : "false");
      return 0;
    }
    const int nCut = mode == "cut" ? 1 : 0; const int relArg = 4 + 2 * nCut;
    if (argc < relArg) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
    const double rel = mode != "mesh" && argc > relArg ? std::atof(argv[relArg]) : 1e-5;
    TbSolid T; TbReadInfo info; double t0 = now();
    const bool ok = tbSolidOfBrepAny(b, rel, T, info);
    std::printf("{\"file_faces\": %zu, \"diag\": %.6g, \"tol\": %.3g", b.faces.size(), info.diag, info.tol);
    if (!ok) { std::printf(", \"status\": \"not read\", \"seconds\": %.3f, \"why\": \"%s\", \"why_tangent\": \"%s\"}\n", now() - t0, esc(info.why).c_str(), esc(info.whyTangent).c_str()); return 0; }
    std::printf(", \"via\": \"%s\", \"twins\": %zu, \"cusps\": %d, \"read_seconds\": %.3f", info.via.c_str(), (size_t)std::count_if(T.twin.begin(), T.twin.end(), [](int x) { return x >= 0; }) / 2, tbCusps(T), now() - t0); volume("solid", T); std::fflush(stdout);
    if (mode == "check") {  // (cusps: the tangent edges whose two faces lie on one side of the auxiliary surface - tb.hpp, tbCusp)
      t0 = now();
      try { tbCheck(T); std::printf(", \"check\": \"ok\", \"check_seconds\": %.3f, \"status\": \"read\"}\n", now() - t0); }
      catch (const std::exception& e) { std::printf(", \"check\": \"refused\", \"check_seconds\": %.3f, \"why_check\": \"%s\", \"status\": \"read\"}\n", now() - t0, esc(e.what()).c_str()); }
      return 0;
    }
    if (mode == "read") {
      std::printf(", \"status\": \"read\"");  // (what follows is told beside: the status stands)
      std::fflush(stdout);
      if (tbHasTangent(T)) std::printf(", \"merge\": {\"status\": \"not tried (tangent edges)\"}");
      else { t0 = now(); TbSolid M;
        try { if (tbMergePlanes(T, M)) { std::printf(", \"merge\": {\"status\": \"merged\", \"seconds\": %.3f", now() - t0); volume("solid", M); std::printf("}"); } else std::printf(", \"merge\": {\"status\": \"nothing to merge\", \"seconds\": %.3f}", now() - t0); }
        catch (const std::exception& e) { std::printf(", \"merge\": {\"status\": \"refused\", \"seconds\": %.3f, \"why\": \"%s\"}", now() - t0, esc(e.what()).c_str()); } }
      std::printf("}\n"); return 0;
    }
    if (mode == "mesh") {
      const int n = argc > 4 ? std::atoi(argv[4]) : 8; t0 = now();
      try { const TbMesh M = tbMesh(T, n); const TbMeshCheck c = tbMeshCheck(M);
        std::printf(", \"mesh\": {\"n\": %d, \"triangles\": %zu, \"points\": %zu, \"closed\": %s, \"open_edges\": %zu, \"forced\": %zu, \"volume\": %.17g, \"seconds\": %.3f}, \"status\": \"meshed\"}\n", n, M.tri.size() / 3, M.pos.size() / 3, c.closed ? "true" : "false", c.open, M.forced, c.volume, now() - t0); }
      catch (const std::exception& e) { std::printf(", \"status\": \"mesh refused\", \"seconds\": %.3f, \"why\": \"%s\"}\n", now() - t0, esc(e.what()).c_str()); }
      return 0;
    }
    if (mode != "cut") { std::printf(", \"status\": \"usage\"}\n"); return 2; }
    double lo[3], hi[3]; tbBoxOfBrep(b, lo, hi);
    const int ax = std::atoi(argv[4]); const double fr = std::atof(argv[5]);
    V3 n(Q(0), Q(0), Q(0)); n[ax] = Q(1); const Q d = Q::fromDouble(lo[ax] + fr * (hi[ax] - lo[ax]));
    t0 = now(); std::array<TbSolid, 2> parts;
    try { parts = tbCut(T, n, d); }
    catch (const BoolError& e) { if (e.stage == "internal") throw; std::printf(", \"status\": \"cut refused\", \"cut_seconds\": %.3f, \"why\": \"%s\"}\n", now() - t0, esc(e.what()).c_str()); return 0; }
    std::printf(", \"cut_seconds\": %.3f", now() - t0);
    volume("below", parts[0]); volume("above", parts[1]);
    std::printf(", \"status\": \"cut\"}\n");
  } catch (const std::exception& e) { std::printf(", \"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 1; }
  return 0;
}
