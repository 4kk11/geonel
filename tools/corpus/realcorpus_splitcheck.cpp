// realcorpus_splitcheck — looks into a cut that splitByPlane refused with "verify: the two parts of a split do not add up
// to the solid" (docs/REALCORPUS.md). The same solid, the same plane and the same block as splitByPlane uses, but the
// three Booleans one by one, each result measured twice: volume() and the volume of its display mesh (256 per turn; an
// independent, coarse measure). Then the same with the plane moved by 1/10000 of the box.
//   usage: realcorpus_splitcheck <file.step> <solid> <axis 0|1|2>
#include "geonel/exact/step_trimmed.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/tb_any.hpp"
#include <fstream>
#include <sstream>
using namespace geonel::exact;
static double meshVolume(const MixedSolid& m) {
  if (m.faces.empty()) return 0; const DisplayMesh d = tessellate(m, 256); double v = 0;
  for (size_t i = 0; i + 8 < d.pos.size(); i += 9) { const double* a = &d.pos[i]; const double* b = a + 3; const double* c = a + 6;
    v += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6; }
  return v;
}
int main(int argc, char** argv) {
  if (argc < 4) { std::fprintf(stderr, "usage: realcorpus_splitcheck <file.step> <solid> <axis>\n"); return 2; }
  std::ifstream f(argv[1], std::ios::binary); std::stringstream ss; ss << f.rdbuf();
  const std::vector<LooseBrep> bs = readStep(ss.str(), false); const size_t k = (size_t)std::atoi(argv[2]); const int ax = std::atoi(argv[3]) % 3;
  if (k >= bs.size()) { std::printf("no such solid\n"); return 1; }
  const MixedSolid m = healBrep(bs[k], readTolOfBrep(bs[k]), nullptr);  // (1e-6 of the size of the solid; GEONEL_READ_ABS_TOL=1e-5: the fixed length until 2026-12-22)
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  { const DisplayMesh d = tessellate(m, 16); for (size_t i = 0; i + 2 < d.pos.size(); i += 3) for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], d.pos[i + a]); hi[a] = std::max(hi[a], d.pos[i + a]); } }
  std::printf("solid %zu: %zu faces, volume %.12g (mesh %.6g), box (%.9g %.9g %.9g)..(%.9g %.9g %.9g)\n", k, m.faces.size(), volume(m), meshVolume(m), lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
  for (double frac : {0.5, 0.5001}) {
    V3 n(Q(0), Q(0), Q(0)); n[ax] = Q(1); const double at = lo[ax] + frac * (hi[ax] - lo[ax]); const Plane pl{n, Q::fromDouble(at)};
    double c[3], reach; detail::reachOf(m, c, reach); const MixedSolid half = toMixed(detail::halfBlock(pl, c, reach));
    std::printf("plane %c = %.17g (%.4f of the box), block volume %.12g\n", "xyz"[ax], at, frac, volume(half));
    const char* name[3] = {"intersection", "difference  ", "union       "}; const Op op[3] = {Op::Intersection, Op::Difference, Op::Union}; double v[3] = {0, 0, 0};
    for (int i = 0; i < 3; ++i) {
      try { const MixedSolid r = boolean(m, half, op[i]); v[i] = r.faces.empty() ? 0 : volume(r); const MTopo t = analyze(r);
            std::printf("  %s volume() %.12g   mesh %.9g   faces %zu  closed %d\n", name[i], v[i], meshVolume(r), t.F, (int)t.closed); }
      catch (const std::exception& e) { std::printf("  %s refused: %s\n", name[i], e.what()); v[i] = std::nan(""); }
    }
    std::printf("  I + D - V = %.3e   U + I - V - block = %.3e   (V = %.3e)\n", v[0] + v[1] - volume(m), v[2] + v[0] - volume(m) - volume(half), volume(m));
  }
  return 0;
}
