// fb_mesh_bench.cpp - the triangles for the eye (fast/fb_mesh.hpp) of every solid of the STEP files of a folder, as they are and carried to the
// extremes (a thousandth, ten thousand times, a million away from the origin). One line a solid and a way: triangles, time, and what is wrong.
// The referees are other than the mesher: every side of a triangle once each way (checkMesh, by the bits of the corners), the volume of fastVolume,
// the area of every face of measureSolid (a face drawn twice over, or folded, has too much of it), and the normals of the surfaces.
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o build/mesh_bench tools/fb/fb_mesh_bench.cpp -lpthread && build/mesh_bench samples > a.txt
//   mesh_bench file.step: that one alone.  FBMB_WAYS=1: only as they are.  FBMB_REPS=n: time the meshing n times, the least (default 3).  The sum of the times goes to stderr.
#include "fast/fb_make.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_step_in.hpp"
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
using namespace fb;

static Solid carried(const Solid& S, const P3& to, double k) { Frame f; f.o = to; return moved(S, f, k); }  // p -> to + k p

int main(int argc, char** argv) {
  if (argc < 2) { std::fprintf(stderr, "usage: mesh_bench folder\n"); return 2; }
  std::vector<std::string> files; if (std::filesystem::is_regular_file(argv[1])) files.push_back(argv[1]); else for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) if (e.path().extension() == ".step" || e.path().extension() == ".stp") files.push_back(e.path().string()); std::sort(files.begin(), files.end());
  const int ways = std::getenv("FBMB_WAYS") ? std::atoi(std::getenv("FBMB_WAYS")) : 4, reps = std::getenv("FBMB_REPS") ? std::atoi(std::getenv("FBMB_REPS")) : 3;
  double all[4] = {0, 0, 0, 0}; size_t tris[4] = {0, 0, 0, 0}, wrong[4] = {0, 0, 0, 0}, n[4] = {0, 0, 0, 0};
  for (const std::string& p : files) { std::ifstream in(p, std::ios::binary); std::stringstream b; b << in.rdbuf(); std::vector<StepSolid> l; try { l = readStepFast(b.str()); } catch (const std::exception& e) { std::printf("%s read %s\n", p.c_str(), e.what()); continue; }
    int k = 0; for (const StepSolid& s : l) { ++k; if (!s.ok) continue; const Box B = fvol::edgeBox(s.s); const double z = B.size(); if (!(z > 0)) continue; const P3 c = (B.lo + B.hi) * 0.5;
      for (int w = 0; w < ways && w < 4; ++w) { const Solid S = w == 0 ? s.s : w == 1 ? carried(s.s, c * -1e-3, 1e-3) : w == 2 ? carried(s.s, c * -1e4, 1e4) : carried(s.s, P3{1e6, -2e6, 3e6} - c, 1); const double scale = w == 1 ? 1e-3 : w == 2 ? 1e4 : 1;
        double best = 1e300; SolidMesh M; for (int r = 0; r < reps; ++r) { const auto t0 = std::chrono::steady_clock::now(); SolidMesh m = meshSolid(S); const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); if (ms < best) { best = ms; M = std::move(m); } if (best > 2000) break; }
        const MeshReport R = checkMesh(M); const SolidMeasure Q = measureSolid(S, true); const double v = Q.ok ? Q.volume : std::nan(""), off = std::fabs(R.volume - v) / std::fabs(v);
        // faces: too much area (drawn twice, folded), triangles that look the other way
        size_t much = 0, turned = 0, fewer = 0; const double sag = 4e-4 * z * scale; for (size_t f = 0; f < M.f.size() && f < Q.faces.size(); ++f) { const FaceMesh& F = M.f[f]; double a = 0; for (size_t i = 0; i + 2 < F.tri.size(); i += 3) { const P3 &x = F.p[(size_t)F.tri[i]], &y = F.p[(size_t)F.tri[i + 1]], &q = F.p[(size_t)F.tri[i + 2]]; const P3 m = cross(y - x, q - x); a += 0.5 * norm(m); const double L = std::max({dist(x, y), dist(y, q), dist(q, x)}); if (norm(m) >= 0.02 * L * L && !(dot(m, F.n[(size_t)F.tri[i]] + F.n[(size_t)F.tri[i + 1]] + F.n[(size_t)F.tri[i + 2]]) > 0.5 * norm(m) * norm(F.n[(size_t)F.tri[i]] + F.n[(size_t)F.tri[i + 1]] + F.n[(size_t)F.tri[i + 2]]))) ++turned; }
          const double A = Q.faces[f].area; if (F.ok && A > 0) { if (a > A * 1.02 + 4 * sag * std::sqrt(A)) ++much; else if (a < A * 0.9 - 40 * sag * std::sqrt(A)) ++fewer; } }
        std::uint64_t h = 1469598103934665603ull; auto mix = [&](const void* x, size_t n) { const unsigned char* c = (const unsigned char*)x; for (size_t i = 0; i < n; ++i) { h ^= c[i]; h *= 1099511628211ull; } }; for (const FaceMesh& F : M.f) { mix(F.p.data(), F.p.size() * sizeof(P3)); mix(F.n.data(), F.n.size() * sizeof(P3)); mix(F.tri.data(), F.tri.size() * sizeof(int)); } for (const auto& e : M.e) mix(e.data(), e.size() * sizeof(P3));  // (the same triangles to the last bit: the same number)
        const bool bad = R.open || R.failed || much || turned || fewer || !(off < 0.05); all[w] += best; tris[w] += R.triangles; wrong[w] += bad; ++n[w];
        std::printf("%s %d w%d faces %zu tri %zu ms %.2f open %zu failed %zu crossed %zu much %zu less %zu turned %zu voloff %.2g hash %016llx%s%s\n", p.c_str(), k, w, S.f.size(), R.triangles, best, R.open, R.failed, R.crossed, much, fewer, turned, off, (unsigned long long)h, bad ? " BAD " : "", R.why.c_str()); std::fflush(stdout); } } }
  for (int w = 0; w < 4; ++w) if (n[w]) std::fprintf(stderr, "way %d: %zu solids, %zu triangles, %.1f ms, %zu with something wrong\n", w, n[w], tris[w], all[w], wrong[w]);
  return 0; }
