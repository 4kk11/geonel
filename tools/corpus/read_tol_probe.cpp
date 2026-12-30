// read_tol_probe — what the tolerance of reading does to one solid of a STEP file, for the reader so far (healBrep
// and the ways after it: mixedOfBrep, tb_any.hpp). One line of JSON; a process of its own per solid (the caller
// limits the time). The file is only read as text; nothing in it is run. (docs/DECISIONS.md 2026-12-22, "読み込みの
// 許容差を立体の大きさに合わせる".)
//
//   read_tol_probe mixed <file> <k> abs:<t>    the reader so far at the tolerance t, a length in the units of the file
//   read_tol_probe mixed <file> <k> rel:<r>    ... at r times the size of the solid (readSizeOfBrep, tb_any.hpp)
//   read_tol_probe tb <file> <k>               the same solid as a B-rep of trimmed faces (tbSolidOfBrepAny, 1e-5 of
//                                              its size; that reader rounds a number by 1e-12 of the unit of reading):
//                                              a second volume that does not pass through the rounding asked about
//
// Told beside the reading (mixed): what healBrepOnce's first rounding makes of the radii of the solid's surfaces at
// this tolerance - lengthNear(r, tol / 4), the same call (GEONEL_HEAL_SIMPLEST: as it was until 2026-12-22) - as the largest |rounded - file| / file ("radius_dev"),
// how many radii there are and how many are moved by more than 1e-9 / 1e-6 / 1e-5 / 1e-4 of themselves.
#include "geonel/exact/tb_any.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
using namespace geonel::exact;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(const std::string& s) { std::string o; for (char c : s) { if (c == '"' || c == 92) o += (char)92; if ((unsigned char)c >= 32 && (unsigned char)c < 127) o += c; } return o; }
int main(int argc, char** argv) {
  if (argc < 4) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  const std::string mode = argv[1];
  std::ifstream f(argv[2], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf();
  try {
    const std::vector<LooseBrep> bs = readStep(ss.str());
    const size_t k = (size_t)std::atoi(argv[3]); if (k >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    const LooseBrep& b = bs[k]; const double size = readSizeOfBrep(b);
    std::printf("{\"file_faces\": %zu, \"size\": %.9g, \"loose_size\": %.9g, \"unit_m\": %.9g", b.faces.size(), size, looseSize(b), b.length.metres);
    if (mode == "tb") {
      TbSolid T; TbReadInfo info; const double t0 = now(); bool ok = false; std::string why;
      try { ok = tbSolidOfBrepAny(b, 1e-5, T, info); why = info.why + (info.whyTangent.empty() ? "" : " | " + info.whyTangent); } catch (const BoolError& e) { why = e.what(); }
      if (!ok) { std::printf(", \"status\": \"not read\", \"seconds\": %.3f, \"why\": \"%s\"}\n", now() - t0, esc(why).c_str()); return 0; }
      const TbVolume v = tbVolume(T);
      std::printf(", \"status\": \"read\", \"via\": \"%s\", \"seconds\": %.3f, \"volume\": %.17g, \"volume_spread\": %.3g}\n", info.via.c_str(), now() - t0, v.mean(), v.spread()); return 0;
    }
    if (argc < 5) { std::printf(", \"status\": \"usage\"}\n"); return 2; }
    const std::string spec = argv[4]; const double x = std::atof(spec.c_str() + 4);
    const double tol = spec.compare(0, 4, "rel:") == 0 ? x * size : x;
    std::printf(", \"spec\": \"%s\", \"tol\": %.9g", esc(spec).c_str(), tol);
    if (!(tol > 0)) { std::printf(", \"status\": \"no tolerance\"}\n"); return 0; }
    // the first rounding of the radii, as healBrepOnce does it
    { std::vector<char> used(b.surfs.size(), 0); for (const LooseBFace& fc : b.faces) if (fc.surf >= 0 && fc.surf < (int)b.surfs.size()) used[(size_t)fc.surf] = 1;
      double worst = 0, worstFile = 0, worstQ = 0; int n = 0, m9 = 0, m6 = 0, m5 = 0, m4 = 0;
      auto one = [&](double r) { if (!(r > 0) || !std::isfinite(r)) return; ++n; const double q = heal_detail::lengthNear(r, 0.25 * tol).toDouble(), dev = std::fabs(q - r) / r;
        if (dev > 1e-9) ++m9; if (dev > 1e-6) ++m6; if (dev > 1e-5) ++m5; if (dev > 1e-4) ++m4; if (dev > worst) { worst = dev; worstFile = r; worstQ = q; } };
      for (size_t s = 0; s < b.surfs.size(); ++s) { if (!used[s]) continue; LooseSurface S = b.surfs[s]; bool flip = false; if (S.kind < 0 && !S.pts.empty()) step_detail::recognize(S, 0.5 * tol, flip);  /* (a B-spline that is a cylinder, sphere or torus within the tolerance: as healBrepOnce takes it) */ if (S.kind == 1 || S.kind == 2) one(S.r); else if (S.kind == 4) { one(S.r); one(S.r2); } }
      std::printf(", \"radii\": %d, \"radius_dev\": %.3g, \"radius_file\": %.17g, \"radius_read\": %.17g, \"moved_1e-9\": %d, \"moved_1e-6\": %d, \"moved_1e-5\": %d, \"moved_1e-4\": %d", n, worst, worstFile, worstQ, m9, m6, m5, m4); }
    std::fflush(stdout);
    const double t0 = now(); MixedSolid m; std::string way, why; bool ok = false;
    try { ok = mixedOfBrep(b, tol, m, way, why); }
    catch (const BoolError& e) { if (e.stage == "internal") { std::printf(", \"status\": \"internal\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 0; } why = e.what(); }
    catch (const std::bad_alloc&) { std::printf(", \"status\": \"out of memory\"}\n"); return 0; }
    catch (const std::exception& e) { why = e.what(); }
    if (!ok) { std::printf(", \"status\": \"not read\", \"seconds\": %.3f, \"why\": \"%s\"}\n", now() - t0, esc(why).c_str()); return 0; }
    std::printf(", \"status\": \"read\", \"way\": \"%s\", \"seconds\": %.3f, \"faces\": %zu, \"volume\": %.17g}\n", esc(way).c_str(), now() - t0, m.faces.size(), volume(m));
  } catch (const std::exception& e) { std::printf("{\"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); }
  return 0;
}
