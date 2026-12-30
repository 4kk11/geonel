// fb_read_step — the solids of STEP files as the fast reader (geonel/step_in.hpp) reads them: one line of JSON a file.
//   fb_read_step [--placed] [--raw] [--loose] <file> ...   (or the files, one a line, on stdin with "-")
// "seconds": reading the file from its text (all solids), without the disk; "ms": the same solid by solid is not told
// (the text is read once). The volume is volume.hpp's, in the numbers of the file.
#include "geonel/step_in.hpp"
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(const std::string& s) { std::string r; for (char c : s) { if (c == '"' || c == '\\') r += '\\'; if ((unsigned char)c >= 32) r += c; } return r; }
static void one(const std::string& path, const geonel::ReadOptions& O) {
  std::ifstream f(path, std::ios::binary); if (!f) { std::printf("{\"path\": \"%s\", \"status\": \"no file\"}\n", esc(path).c_str()); return; } std::stringstream ss; ss << f.rdbuf(); const std::string t = ss.str(); const double t0 = now();
  try { const std::vector<geonel::StepSolid> v = geonel::readStep(t, O); const double s = now() - t0; std::printf("{\"path\": \"%s\", \"status\": \"ok\", \"seconds\": %.6f, \"bytes\": %zu, \"solids\": [", esc(path).c_str(), s, t.size());
    for (size_t i = 0; i < v.size(); ++i) { const geonel::StepSolid& q = v[i]; int k[6] = {0, 0, 0, 0, 0, 0}; for (const geonel::Face& a : q.s.f) ++k[a.s.kind]; const geonel::Box b = geonel::fvol::edgeBox(q.s);
      if (q.ok) std::printf("%s{\"k\": %zu, \"ok\": true, \"volume\": %.17g, \"file_faces\": %d, \"size\": %.6g, \"gap\": %.3g, \"file_gap\": %.3g, \"tightened\": %d, \"mended\": %d, \"kinds\": [%d, %d, %d, %d, %d, %d]}", i ? ", " : "", i, q.volume, q.fileFaces, b.size(), q.gap, q.fileGap, q.tightened, q.mended, k[0], k[1], k[2], k[3], k[4], k[5]);
      else std::printf("%s{\"k\": %zu, \"ok\": false, \"file_faces\": %d, \"why\": \"%s\"}", i ? ", " : "", i, q.fileFaces, esc(q.why).c_str()); }
    std::printf("]}\n"); }
  catch (const std::exception& e) { std::printf("{\"path\": \"%s\", \"status\": \"not read\", \"seconds\": %.6f, \"why\": \"%s\"}\n", esc(path).c_str(), now() - t0, esc(e.what()).c_str()); }
  std::fflush(stdout); }
int main(int argc, char** argv) { geonel::ReadOptions O; for (int i = 1; i < argc; ++i) { if (!std::strcmp(argv[i], "--placed")) O.placed = true; else if (!std::strcmp(argv[i], "--raw")) O.recognise = false; else if (!std::strcmp(argv[i], "--loose")) O.tighten = 0; else if (!std::strcmp(argv[i], "-")) { std::string l; while (std::getline(std::cin, l)) { if (!l.empty() && l.back() == '\r') l.pop_back(); if (!l.empty()) one(l, O); } } else one(argv[i], O); } return 0; }
