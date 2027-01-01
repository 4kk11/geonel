// fill_step — a STEP file to a binary STL, hollow inside but for a gyroid (include/geonel/infill.hpp; an experiment, docs/DECISIONS.md, 2027-01-01)
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude tools/fill_step.cpp -o build/fill_step -lpthread
//   build/fill_step in.step out.stl [cell 10] [wall 1] [skin 1.5] [step 0: by itself]        all in millimetres, whatever the unit of the file is
// Every solid of the file is filled by itself, by one and the same gyroid. What cannot be filled is told, and then nothing is written. Exit: 0 written, 1 refused, 4 asked wrongly
#include "geonel/infill.hpp"
#include "geonel/step_in.hpp"
#include "geonel/volume.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
using namespace geonel;
int main(int n, char** a) {
  if (n < 3 || n > 7) { std::fprintf(stderr, "fill_step in.step out.stl [cell] [wall] [skin] [step]\n"); return 4; } std::ifstream in(a[1], std::ios::binary); if (!in) { std::fprintf(stderr, "cannot read %s\n", a[1]); return 4; } std::stringstream t; t << in.rdbuf();
  double x[4] = {10, 1, 1.5, 0}; for (int i = 3; i < n; ++i) { char* e = nullptr; x[i - 3] = std::strtod(a[i], &e); if (e == a[i] || *e) { std::fprintf(stderr, "%s is no number\n", a[i]); return 4; } }
  try { std::vector<PolyMesh> out; int k = 0; for (StepSolid& s : readStep(t.str())) { ++k; if (!s.ok) throw Error("read", "solid " + std::to_string(k) + ": " + s.why);
      Filled X; X.fill.cell = x[0]; X.fill.wall = x[1]; X.fill.skin = x[2]; FillOptions o; o.step = x[3]; const double mm = s.s.unitInMetres > 0 ? 1000 * s.s.unitInMetres : 1; X.s = moved(s.s, Frame(), mm); const auto t0 = std::chrono::steady_clock::now(); const FilledMesh M = meshOf(X, o); const double v = volume(X.s);
      std::printf("solid %d: %.6g of %.6g mm3 (%.1f%%), %zu hollows, %zu triangles, step %.3g; skin at least %.4g, sheet %.4g to %.4g (sampled); %.2f s\n", k, M.volume, v, 100 * M.volume / v, M.hollows, M.m.f.size(), M.step, M.skin, M.wallLeast, M.wallMost, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); out.push_back(M.m); }
    if (out.empty()) throw Error("read", "no solid in the file"); std::vector<const PolyMesh*> l; for (const PolyMesh& m : out) l.push_back(&m); const std::string s = writeStl(l); std::ofstream f(a[2], std::ios::binary); f.write(s.data(), (std::streamsize)s.size()); f.close(); if (!f) { std::fprintf(stderr, "cannot write %s\n", a[2]); return 4; } std::printf("%s: %.1f MB\n", a[2], (double)s.size() / 1e6); return 0; }
  catch (const std::exception& e) { const Error* x = dynamic_cast<const Error*>(&e); std::fprintf(stderr, "refused (%s): %s\n", x ? x->kind.c_str() : "?", e.what()); return 1; } }
