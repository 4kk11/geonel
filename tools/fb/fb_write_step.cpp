// fb_write_step.cpp - reads STEP files with the fast reader, writes every solid with the fast writer, reads that again.
//   fb_write_step <out folder or -> <in.step>...       one JSON line per solid: volumes, faces, seconds of the writing
#include "geonel/step_in.hpp"
#include "geonel/step_out.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <cstring>
int main(int n, char** v) {
  if (n < 3) { std::fprintf(stderr, "fb_write_step <out folder or -> <in.step>...\n"); return 2; }
  const bool keep = std::strcmp(v[1], "-") != 0;
  for (int i = 2; i < n; ++i) { std::ifstream f(v[i], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); std::string id = v[i]; const size_t c = id.find_last_of("/\\"); if (c != std::string::npos) id = id.substr(c + 1); id = id.substr(0, id.find_last_of('.'));
    std::vector<geonel::StepSolid> A; try { A = geonel::readStep(ss.str()); } catch (const std::exception& e) { std::printf("{\"file\": \"%s\", \"status\": \"not read\"}\n", id.c_str()); continue; }
    for (size_t k = 0; k < A.size(); ++k) { if (!A[k].ok) continue; std::printf("{\"file\": \"%s\", \"k\": %d, \"volume\": %.17g, \"faces\": %d, \"gap\": %.3g, \"size\": %.6g, ", id.c_str(), (int)k, A[k].volume, (int)A[k].s.f.size(), A[k].gap, geonel::fvol::edgeBox(A[k].s).size()); std::fflush(stdout);
      try { geonel::WriteReport R; geonel::WriteOptions O; const auto t0 = std::chrono::steady_clock::now(); const std::string t = geonel::writeStep(A[k].s, O, &R); const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); std::string path;
        if (keep) { path = std::string(v[1]) + "/" + id + "_k" + std::to_string(k) + ".step"; std::ofstream(path, std::ios::binary) << t; }
        const auto B = geonel::readStep(t); double vol = 0; int fc = 0; std::string why; for (const auto& b : B) { if (!b.ok) why = b.why; else { const double q = A[k].s.unitInMetres > 0 && b.s.unitInMetres > 0 ? b.s.unitInMetres / A[k].s.unitInMetres : 1; vol += b.volume * q * q * q; fc += (int)b.s.f.size(); } } for (char& ch : why) if (ch == '"' || ch == '\\') ch = ' ';
        std::printf("\"status\": \"%s\", \"why\": \"%s\", \"seconds\": %.6f, \"back_volume\": %.17g, \"back_faces\": %d, \"solids\": %d, \"voids\": %d, \"turned\": %d, \"metres\": %.17g, \"path\": \"%s\", \"uncertainty\": %.3g}\n", why.empty() ? "written" : "not read back", why.c_str(), sec, vol, fc, (int)R.solids, (int)R.voids, R.turned, A[k].s.unitInMetres, path.c_str(), R.uncertainty); }
      catch (const std::exception& e) { std::string w = e.what(); for (char& ch : w) if (ch == '"' || ch == '\\') ch = ' '; std::printf("\"status\": \"not written\", \"why\": \"%s\"}\n", w.c_str()); } std::fflush(stdout); } }
}
