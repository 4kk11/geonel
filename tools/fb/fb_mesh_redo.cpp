// fb_mesh_redo — the triangles of shapes on which meshSolid draws faces again finer (flat eggs, thin ellipsoids, a loft that runs through
// itself, the same cut and turned): how many triangles, how many look the other way, how long. To set two versions side by side.
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o build/fbredo tools/fb/fb_mesh_redo.cpp && EK_FB_THREADS=1 build/fbredo [a.step ...]
// One line a shape and a setting; the STEP files given are meshed at four settings (sag of the size and turn and most).
#include "fast/fb_boolean.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_prim.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_volume.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
using namespace fb;

static int turned(const SolidMesh& M) { int n = 0; for (const FaceMesh& f : M.f) for (size_t i = 0; i + 2 < f.tri.size(); i += 3) { const P3 &a = f.p[(size_t)f.tri[i]], &b = f.p[(size_t)f.tri[i + 1]], &c = f.p[(size_t)f.tri[i + 2]]; const P3 m = cross(b - a, c - a); const double l = std::max({dist(a, b), dist(b, c), dist(c, a)}); if (norm(m) < 0.02 * l * l) continue; const P3 w = f.n[(size_t)f.tri[i]] + f.n[(size_t)f.tri[i + 1]] + f.n[(size_t)f.tri[i + 2]]; if (!(dot(m, w) > 0.5 * norm(m) * norm(w))) ++n; } return n; }

static void one(const std::string& name, const Solid& S, double k, double turn, int most) {
  MeshOptions o; o.sag = k * fvol::edgeBox(S).size(); o.turn = turn; o.most = most; const auto t0 = std::chrono::steady_clock::now(); const SolidMesh M = meshSolid(S, o); const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); const MeshReport r = checkMesh(M);
  std::printf("%-34s sag %-6g turn %-4g most %-4d tri %8zu turned %4d open %zu failed %zu  %8.1f ms\n", name.c_str(), k, turn, most, r.triangles, turned(M), r.open, r.failed, 1e3 * t); }

int main(int argc, char** argv) {
  const Frame F; const double set[4][3] = {{4e-4, 0.2, 96}, {1e-4, 0.2, 96}, {4e-5, 0.08, 256}, {5e-6, 0.08, 256}};
  for (int i = 1; i < argc; ++i) { std::ifstream in(argv[i], std::ios::binary); std::stringstream b; b << in.rdbuf(); std::vector<StepSolid> L; try { L = readStepFast(b.str()); } catch (const std::exception& e) { std::printf("%s: %s\n", argv[i], e.what()); continue; } std::string n = argv[i]; n = n.substr(n.find_last_of("/\\") + 1); for (const StepSolid& x : L) if (x.ok) for (const auto& s : set) one(n, x.s, s[0], s[1], (int)s[2]); }
  for (const P3& k : {P3{1, 0.01, 0.03}, P3{1, 0.01, 0.1}, P3{1, 0.01, 1}, P3{2, 0.02, 1.5}, P3{1, 0.003, 0.5}, P3{1, 0.05, 0.05}}) { char b[64]; std::snprintf(b, sizeof b, "ellipsoid %g %g %g", k.x, k.y, k.z); const Solid E = makeEllipsoid(F, k.x, k.y, k.z); one(b, E, 4e-4, 0.2, 96); one(b, E, 1e-4, 0.2, 96); }
  // the same cut by a box and turned: free forms with borders
  for (int i = 0; i < 3; ++i) { const double t = 0.3 + 0.4 * i; Frame g; g.o = {0.2, -0.5, -0.3}; const Solid E = makeEllipsoid(F, 1, 0.02 + 0.02 * i, 0.6); try { const Solid R = fastBoolean(E, moved(makeBox({0, 0, 0}, {1.5, 1, 1}), frameZ(g.o, unit(P3{std::sin(t), 0, std::cos(t)}))), Op::Difference); one("ellipsoid cut " + std::to_string(i), R, 4e-4, 0.2, 96); one("ellipsoid cut " + std::to_string(i), R, 1e-4, 0.2, 96); } catch (const std::exception& e) { std::printf("ellipsoid cut %d: %s\n", i, e.what()); } }
}
