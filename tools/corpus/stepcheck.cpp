// stepcheck — read STEP files and build each solid exactly (step.hpp). For every solid: taken in (faces, volume,
// furthest move of a vertex) or refused with the reason.   usage: stepcheck [-tol <length>] file.stp ...
// The tolerance: 1e-6 of the size of each solid (readTolOfBrep, tb_any.hpp); -tol: one length for every solid, in the
// units of the file (until 2026-12-22 the default was -tol 1e-5).
#include "geonel/exact/step_trimmed.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/tb_any.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
using namespace geonel::exact;
int main(int argc, char** argv) {
  double tolGiven = 0; bool placed = false; int taken = 0, refused = 0, files = 0; std::map<std::string, int> why;
  for (int i = 1; i < argc; ++i) {
    if (!std::strcmp(argv[i], "-tol") && i + 1 < argc) { tolGiven = std::atof(argv[++i]); continue; }
    if (!std::strcmp(argv[i], "-placed")) { placed = true; continue; }
    std::ifstream f(argv[i], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); ++files;
    std::printf("%s\n", argv[i]);
    std::vector<LooseBrep> bs;
    try { bs = readStep(ss.str(), placed); } catch (const BoolError& e) { std::printf("  not read: %s\n", e.what()); continue; }
    for (size_t k = 0; k < bs.size(); ++k) {
      const auto t0 = std::chrono::steady_clock::now();
      try {
        HealReport r; MixedSolid m; const double tol = readTolOfBrep(bs[k], tolGiven);
        if (!(tol > 0)) throw BoolError("input", "nothing to measure the solid by (no tolerance of reading)");
        try { m = healBrep(bs[k], tol, &r); }
        catch (const BoolError& e) {  // (free-form faces that are whole surfaces: the other way, as solidsOfStep does)
          NurbsSolid ns; std::string why; bool ff = false; for (const LooseSurface& S : bs[k].surfs) if (S.nurbs) ff = true;
          if (!ff) { std::string why4; if (!revolvedSolidOfBrep(bs[k], tol, m, why4)) throw BoolError(e.stage, std::string(e.what()) + " | as a solid of revolution: " + why4); std::printf("  (as a solid of revolution)"); }
          else if (wholeNurbsSolidOfBrep(bs[k], tol, ns, why)) { m = toMixed(ns); std::printf("  (as whole free-form surfaces)"); }
          else if (std::string why3; prismSolidOfBrep(bs[k], tol, m, why3)) std::printf("  (as a prism with free-form walls)");
          else if (std::string why2; trimmedSolidOfBrep(bs[k], tol, m, why2)) std::printf("  (as %zu whole solids and a formula)", m.freeform ? m.freeform->solids.size() : (size_t)0);
          else { std::string why4; if (!revolvedSolidOfBrep(bs[k], tol, m, why4)) throw BoolError(e.stage, std::string(e.what()) + " | as whole free-form surfaces: " + why + " | as a prism: " + why3 + " | as whole solids and a formula: " + why2 + " | as a solid of revolution: " + why4); std::printf("  (as a solid of revolution)"); }
        }
        const MTopo t = analyze(m);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}; for (const auto& v : bs[k].verts) for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], v[a]); hi[a] = std::max(hi[a], v[a]); }
        std::printf("  solid %zu '%s': taken in. %zu faces in the file -> %zu faces, %zu edges, %zu vertices; volume %.9g; furthest move %.2e (%.0f ms)", k, bs[k].name.c_str(), bs[k].faces.size(), t.F, t.E + t.closedCurves, t.V, volume(m), r.maxMove, ms);
        if (placed) std::printf("  at (%.4g %.4g %.4g)..(%.4g %.4g %.4g)", lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
        std::printf("\n");
        ++taken;
      } catch (const BoolError& e) {
        std::string w = e.what(); std::printf("  solid %zu '%s' (%zu faces): refused: %s\n", k, bs[k].name.c_str(), bs[k].faces.size(), w.c_str()); ++refused;
        const size_t a = w.find(" near ("); if (a != std::string::npos) { const size_t b = w.find(')', a); w = w.substr(0, a) + w.substr(b + 1); } ++why[w];
      }
    }
  }
  std::printf("\n%d files: %d solids taken in, %d refused\n", files, taken, refused);
  for (const auto& [w, n] : why) std::printf("  %d x %s\n", n, w.c_str());
  return 0;
}
