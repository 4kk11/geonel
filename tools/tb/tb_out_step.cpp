// tb_out_step — one solid of a STEP file read as a B-rep of trimmed faces (tb_any.hpp), optionally cut or combined
// with a box, WRITTEN as a STEP file (tb_step_out.hpp) and read back: the round trip, in a process of its own.
// Prints lines "# stage" as it goes and one line of JSON at the end. The file is only read as text.
//
//   tb_out_step trip <file> <k> <what> [prefix]
//       what: solid        the solid as it is read
//             cut0|1|2     its two parts on either side of the plane through the middle of its box, across x, y or z
//                          (the plane of tools/corpus/realcorpus_step.cpp `tbcut`)
//             bool0|1|2    the solid u, n, - the box of tools/corpus/realcorpus_step.cpp `tbbool`
//       prefix: when given, every file written is kept as <prefix>_<name>.step
//
// For every solid written: what tbWriteStep reports (the kinds of surfaces and curves, the measured distances); the
// file read back by tbSolidsOfStepAny (how many solids, faces, the volume against the solid's own); the volume taken
// from the file's surfaces and curves alone (rv2 of tools/tb/tb_tangent_step.cpp: shares readStep with the readers and
// nothing else); and for `solid`, the three cuts of the solid read back against the same cuts of the solid written.
#include "geonel/exact/tb_step_out.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
namespace rvtool {
#define main tb_tangent_step_main
#include "tb_tangent_step.cpp"
#undef main
}
#pragma GCC diagnostic pop
using namespace geonel::exact;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(const std::string& s) { std::string o; for (char c : s) { if (c == '"' || c == 92) o += (char)92; if ((unsigned char)c >= 32 && (unsigned char)c < 127) o += c; } return o; }
static void stage(const char* s) { std::printf("# %s\n", s); std::fflush(stdout); }

static std::string roundTrip(const std::string& name, const TbSolid& T, bool cuts, const double lo[3], const double hi[3], const std::string& prefix, const StepLength& length) {
  char buf[1400]; std::string js = "{\"name\": \"" + name + "\"";
  if (T.faces.empty()) return js + ", \"status\": \"empty\"}";
  const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
  std::snprintf(buf, sizeof buf, ", \"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"volume\": %.17g, \"volume_spread\": %.3g, \"tangent\": %s", c.faces, c.edges, c.vertices, v.mean(), v.spread(), tbHasTangent(T) ? "true" : "false"); js += buf;
  stage(("write " + name).c_str());
  std::string text; TbStepReport R; double t0 = now();
  try { TbStepOptions o; o.length = length; if (std::getenv("TB_OUT_NO_TRIM")) o.trim = false; if (std::getenv("TB_OUT_NO_SEAM")) o.seam = false; if (std::getenv("TB_OUT_NO_TURN")) o.turn = false; if (std::getenv("TB_OUT_NO_ANALYTIC")) o.analytic = false; text = tbWriteStep(T, name, &R, o); }  // (TB_OUT_NO_TRIM: to tell what a reader refuses from what the writer cuts off; TB_OUT_NO_TURN: the tori with the reference direction they had until 2026-12-11; TB_OUT_NO_ANALYTIC: every curved surface as a B-spline surface)
  catch (const BoolError& e) { std::snprintf(buf, sizeof buf, ", \"status\": \"%s\", \"write_seconds\": %.3f, \"why\": \"", e.stage == "internal" ? "write error" : "write refused", now() - t0); return js + buf + esc(e.what()) + "\"}"; }
  catch (const std::exception& e) { return js + ", \"status\": \"write error\", \"why\": \"" + esc(e.what()) + "\"}"; }
  std::snprintf(buf, sizeof buf, ", \"write_seconds\": %.3f, \"bytes\": %zu, \"size\": %.6g, \"written\": {\"solids\": %zu, \"voids\": %zu, \"faces\": %zu, \"split_faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"surfaces\": [%zu, %zu, %zu, %zu, %zu, %zu], \"curves\": [%zu, %zu, %zu, %zu], \"spline_spans\": %zu, \"spline_error\": %.3g, \"conic_error\": %.3g, \"surface_error\": %.3g, \"vertex_error\": %.3g, \"pair_error\": %.3g, \"trimmed_sides\": %zu, \"moved_seams\": %zu, \"seam_faces\": %zu, \"turned\": %zu, \"uncertainty\": %.3g, \"unit\": \"%s\", \"unit_metres\": %.17g, \"meshed\": %s}",
                now() - t0, text.size(), R.size, R.solids, R.voids, R.faces, R.splitFaces, R.edges, R.vertices, R.surfaces[0], R.surfaces[1], R.surfaces[2], R.surfaces[3], R.surfaces[4], R.surfaces[5], R.curves[0], R.curves[1], R.curves[2], R.curves[3], R.splineSpans, R.splineError, R.conicError, R.surfaceError, R.vertexError, R.pairError, R.trimmedSides, R.movedSeams, R.seamFaces, R.turned, R.uncertainty, length.name.c_str(), length.metres, R.meshed ? "true" : "false"); js += buf;
  if (!prefix.empty()) std::ofstream(prefix + "_" + name + ".step", std::ios::binary) << text;
  // the volume from the file's surfaces and curves alone
  stage(("referee " + name).c_str());
  try { const std::vector<LooseBrep> bs = readStep(text); double V = 0, off = 0, gap = 0; int bad = 0;
    for (const LooseBrep& b : bs) { const rvtool::rv2::Result r = rvtool::rv2::volume(b, false, false); V += r.V; bad += r.bad; off = std::max(off, r.off); gap = std::max(gap, r.gap); }
    std::snprintf(buf, sizeof buf, ", \"referee\": {\"solids\": %zu, \"volume\": %.17g, \"bad\": %d, \"off\": %.3g, \"gap\": %.3g, \"rel\": %.3g}", bs.size(), V, bad, off, gap, std::fabs(V - v.mean()) / std::fabs(v.mean())); js += buf; }
  catch (const std::exception& e) { js += ", \"referee\": {\"error\": \"" + esc(e.what()) + "\"}"; }
  // read back
  stage(("read back " + name).c_str());
  t0 = now(); std::vector<TbRead> back;
  try { back = tbSolidsOfStepAny(text); }
  catch (const std::exception& e) { return js + ", \"status\": \"read back error\", \"why\": \"" + esc(e.what()) + "\"}"; }
  double vb = 0; size_t fb = 0, nread = 0; std::string why; bool unitBack = !back.empty();
  for (const TbRead& r : back) if (!(r.length.stated && r.length.metres == length.metres)) unitBack = false;
  for (const TbRead& r : back) { if (!r.ok) { if (why.empty()) why = r.tb.why + (r.tb.whyTangent.empty() ? "" : " | with tangent edges: " + r.tb.whyTangent); continue; } ++nread; vb += tbVolume(r.solid).mean(); fb += tbCounts(r.solid).faces; }
  std::snprintf(buf, sizeof buf, ", \"back\": {\"solids\": %zu, \"read\": %zu, \"faces\": %zu, \"volume\": %.17g, \"rel\": %.3g, \"seconds\": %.3f, \"why\": \"", back.size(), nread, fb, vb, std::fabs(vb - v.mean()) / std::fabs(v.mean()), now() - t0); js += buf + esc(why) + "\"}";
  if (nread != back.size() || back.empty()) return js + ", \"status\": \"not read back\"}";
  const bool volOk = std::fabs(vb - v.mean()) <= 1e-9 * std::fabs(v.mean()) + 2 * v.spread(), facesOk = fb == R.faces;
  js += std::string(", \"unit_back\": ") + (unitBack ? "true" : "false");
  if (!unitBack) return js + ", \"status\": \"another unit\"}";
  if (cuts && back.size() == 1) {
    js += ", \"cuts\": [";
    for (int ax = 0; ax < 3; ++ax) {
      stage(("cut " + std::to_string(ax)).c_str());
      V3 n(Q(0), Q(0), Q(0)); n[ax] = Q(1); const Q d = Q::fromDouble(0.5 * (lo[ax] + hi[ax])); std::string sa, sb; double a[2] = {0, 0}, b[2] = {0, 0};
      try { const auto p = tbCut(T, n, d); for (int i = 0; i < 2; ++i) a[i] = p[(size_t)i].faces.empty() ? 0 : tbVolume(p[(size_t)i]).mean(); sa = "cut"; } catch (const BoolError& e) { sa = e.stage == "internal" ? "error" : "refused"; } catch (const std::exception&) { sa = "refused"; }
      try { const auto p = tbCut(back[0].solid, n, d); for (int i = 0; i < 2; ++i) b[i] = p[(size_t)i].faces.empty() ? 0 : tbVolume(p[(size_t)i]).mean(); sb = "cut"; } catch (const BoolError& e) { sb = e.stage == "internal" ? "error" : "refused"; } catch (const std::exception&) { sb = "refused"; }
      std::snprintf(buf, sizeof buf, "%s{\"axis\": %d, \"solid\": \"%s\", \"back\": \"%s\", \"rel\": %.3g}", ax ? ", " : "", ax, sa.c_str(), sb.c_str(), sa == "cut" && sb == "cut" ? std::max(std::fabs(a[0] - b[0]), std::fabs(a[1] - b[1])) / std::fabs(v.mean()) : -1.0); js += buf;
    }
    js += "]";
  }
  return js + ", \"status\": \"" + (volOk && facesOk ? "same" : !volOk ? "another volume" : "another number of faces") + "\"}";
}

int main(int argc, char** argv) {
  if (argc < 5 || std::string(argv[1]) != "trip") { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  std::ifstream f(argv[2], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf(); const std::string what = argv[4], prefix = argc > 5 ? argv[5] : "";
  try {
    const std::vector<LooseBrep> bs = readStep(ss.str());
    const size_t k = (size_t)std::atoi(argv[3]); if (k >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    const LooseBrep& b = bs[k]; TbSolid T; TbReadInfo info; double lo[3], hi[3]; double t0 = now();
    stage("read");
    if (!tbSolidOfBrepAny(b, 1e-5, T, info) || !tbBoxOfBrep(b, lo, hi)) { std::printf("{\"status\": \"not read\", \"why\": \"%s\"}\n", esc(info.why + " | " + info.whyTangent).c_str()); return 0; }
    std::string js = "{\"what\": \"" + what + "\", \"via\": \"" + info.via + "\""; char buf[256]; std::snprintf(buf, sizeof buf, ", \"read_seconds\": %.3f", now() - t0); js += buf;
    std::vector<std::pair<std::string, TbSolid>> out;
    if (what == "solid") out.push_back({"solid", T});
    else if (what.rfind("cut", 0) == 0) {
      const int ax = (what[3] - '0') % 3; V3 n(Q(0), Q(0), Q(0)); n[ax] = Q(1); stage("cut"); t0 = now();
      try { auto p = tbCut(T, n, Q::fromDouble(0.5 * (lo[ax] + hi[ax]))); out.push_back({"below", std::move(p[0])}); out.push_back({"above", std::move(p[1])}); }
      catch (const BoolError& e) { std::printf("%s, \"status\": \"%s\", \"why\": \"%s\"}\n", js.c_str(), e.stage == "internal" ? "op error" : "op refused", esc(e.what()).c_str()); return 0; }
      std::snprintf(buf, sizeof buf, ", \"op_seconds\": %.3f", now() - t0); js += buf;
    } else if (what.rfind("bool", 0) == 0) {
      const int o = (what[4] - '0') % 3; const double e[3] = {hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}, sh[3] = {0.0371 * e[0], 0.0613 * e[1], 0.0457 * e[2]};
      const double b0[3] = {lo[0] + sh[0], lo[1] + sh[1], lo[2] + sh[2]}, b1[3] = {0.5 * (lo[0] + hi[0]) + sh[0], hi[1] + sh[1], hi[2] + sh[2]};
      stage("boolean"); t0 = now();
      try { const TbSolid B = tbBox(V3(Q::fromDouble(b0[0]), Q::fromDouble(b0[1]), Q::fromDouble(b0[2])), V3(Q::fromDouble(b1[0]), Q::fromDouble(b1[1]), Q::fromDouble(b1[2])));
        out.push_back({"result", tbBoolean(T, B, o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference)}); }
      catch (const BoolError& ex) { std::printf("%s, \"status\": \"%s\", \"why\": \"%s\"}\n", js.c_str(), ex.stage == "internal" ? "op error" : "op refused", esc(ex.what()).c_str()); return 0; }
      std::snprintf(buf, sizeof buf, ", \"op_seconds\": %.3f", now() - t0); js += buf;
    } else { std::printf("{\"status\": \"usage\"}\n"); return 2; }
    js += ", \"results\": [";
    for (size_t i = 0; i < out.size(); ++i) js += (i ? ", " : "") + roundTrip(out[i].first, out[i].second, what == "solid", lo, hi, prefix, b.length);
    std::printf("%s], \"status\": \"done\"}\n", js.c_str());
  } catch (const std::exception& e) { std::printf("{\"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 1; }
  return 0;
}
