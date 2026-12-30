// fb_tool_step.cpp - the fast Boolean of solids of a STEP file with the tools of tools/tb/tb_tool_step.cpp (the measure "a tool bites
// into a part"). One process, one file, as many operations as are asked for on stdin; one JSON line each.
//
//   fb_tool_step <file> [--limit 10] [--keep <folder>] [--check-points n]
//       stdin:  <k> <tool> <op> <number>...        op 0 union, 1 intersection, 2 solid - tool. The numbers: the "params" of
//                                          samples/fast_v1_records/tool_params.jsonl; m0, m1: the box of the solid
//       stdout: {"read_seconds": ..., "solids": n}, then a line per operation. "seconds": the Boolean alone.
//       FB_MERGE=1 (or 2) in the environment: Options::merge
//   Longer than the limit: {"status": "timeout"} and the process ends (the caller starts it again with the rest).
#include "fast/fb_boolean.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <thread>
using namespace fb;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::atomic<double> g_since{-1}, g_limit{10};
static void watch() { for (;;) { std::this_thread::sleep_for(std::chrono::milliseconds(20)); const double s = g_since; if (s >= 0 && now() - s > g_limit) { std::printf("\"status\": \"timeout\", \"seconds\": %.3f}\n", now() - s); std::fflush(stdout); std::_Exit(3); } } }
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }

static void rotation(P3 R[3]) { const double c1 = 3.0 / 5, s1 = 4.0 / 5, c2 = 5.0 / 13, s2 = 12.0 / 13; R[0] = {c1, s1, 0}; R[1] = {-s1 * c2, c1 * c2, s2}; R[2] = {s1 * s2, -c1 * s2, c2}; }
static bool tool(const std::string& t, const std::vector<double>& q, const Solid& A, Solid& B, double& formula) {
  P3 R[3]; rotation(R); const P3 E[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; auto need = [&](size_t n) { return q.size() >= n; }; formula = -1;
  auto cyl = [&](const P3& c, const P3& x, const P3& y, const P3& z, double r, double h0, double h1) { Frame f; f.o = c + z * h0; f.x = x; f.y = y; f.z = z; B = makeCylinder(f, r, h1 - h0); formula = PI * r * r * (h1 - h0); };
  if (t == "cx" || t == "cy" || t == "cz" || t.substr(0, 2) == "fc") { if (!need(7)) return false; const int a = (int)q[3]; if (a < 0 || a > 2) return false; cyl({q[0], q[1], q[2]}, E[(a + 1) % 3], E[(a + 2) % 3], E[a], q[4], q[5], q[6]); }
  else if (t == "co") { if (!need(6)) return false; cyl({q[0], q[1], q[2]}, R[0], R[1], R[2], q[3], q[4], q[5]); }
  else if (t == "br") { if (!need(6)) return false; Frame f; f.x = R[0]; f.y = R[1]; f.z = R[2]; f.o = P3{q[0], q[1], q[2]} - R[0] * q[3] - R[1] * q[4] - R[2] * q[5]; B = makeBox(f, 2 * q[3], 2 * q[4], 2 * q[5]); formula = 8 * q[3] * q[4] * q[5]; }
  else if (t == "bc" || t == "be" || t == "bf" || t == "fb0" || t == "fb1") { if (!need(6)) return false; B = makeBox(P3{q[0], q[1], q[2]}, P3{q[3], q[4], q[5]}); formula = (q[3] - q[0]) * (q[4] - q[1]) * (q[5] - q[2]); }
  else if (t == "s0" || t == "s1") { if (!need(4)) return false; Frame f; f.o = {q[0], q[1], q[2]}; B = makeSphere(f, q[3]); formula = 4.0 / 3 * PI * q[3] * q[3] * q[3]; }
  else if (t == "m0" || t == "m1") { if (!need(6)) return false; const P3 lo{q[0], q[1], q[2]}, hi{q[3], q[4], q[5]}, c = (lo + hi) * 0.5, d = hi - lo, s{d.x * 11 / 64, d.y * 13 / 64, d.z * 9 / 64}; Frame m; if (t == "m1") { m.x = R[0]; m.y = R[1]; m.z = R[2]; } m.o = c + s - (m.x * c.x + m.y * c.y + m.z * c.z); B = moved(A, m); }
  else return false;
  B.unit = A.unit; B.unitInMetres = A.unitInMetres; return true; }

int main(int n, char** v) {
  if (n < 2) { std::fprintf(stderr, "fb_tool_step <file> [--limit s] [--keep folder]\n"); return 2; }
  std::string keep; for (int i = 2; i + 1 < n; i += 2) { if (!std::strcmp(v[i], "--limit")) g_limit = std::atof(v[i + 1]); else if (!std::strcmp(v[i], "--keep")) keep = v[i + 1]; }
  std::ifstream f(v[1], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; } std::stringstream ss; ss << f.rdbuf(); const std::string text = ss.str(); std::string id = v[1]; { const size_t c = id.find_last_of("/\\"); if (c != std::string::npos) id = id.substr(c + 1); id = id.substr(0, id.find_last_of('.')); }
  std::thread(watch).detach(); std::vector<StepSolid> S; const double r0 = now(); std::printf("{\"file\": \"%s\", ", esc(id).c_str()); std::fflush(stdout); g_since = r0;
  try { S = readStepFast(text); } catch (const std::exception& e) { g_since = -1; std::printf("\"status\": \"not read\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 0; }
  g_since = -1; std::printf("\"status\": \"read\", \"read_seconds\": %.6f, \"solids\": %d}\n", now() - r0, (int)S.size()); std::fflush(stdout);
  std::map<int, double> va; std::string l;
  while (std::getline(std::cin, l)) { std::istringstream in(l); int k = -1, op = 0; std::string t; if (!(in >> k >> t >> op)) continue; std::vector<double> q; { std::string x; while (in >> x) q.push_back(std::strtod(x.c_str(), nullptr)); }
    std::printf("{\"k\": %d, \"tool\": \"%s\", \"op\": %d, ", k, esc(t).c_str(), op); std::fflush(stdout);
    if (k < 0 || k >= (int)S.size() || !S[(size_t)k].ok || op < 0 || op > 2) { std::printf("\"status\": \"not read\"}\n"); continue; }
    const Solid& A = S[(size_t)k].s; Solid B, R; static const Options OPT = [] { Options o; const char* m = std::getenv("FB_MERGE"); o.merge = m ? std::atoi(m) : 0; return o; }(); double formula = -1; double t0 = now(); g_since = t0;
    try { if (!tool(t, q, A, B, formula)) { g_since = -1; std::printf("\"status\": \"no tool\"}\n"); continue; } } catch (const std::exception& e) { g_since = -1; std::printf("\"status\": \"no tool\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); continue; }
    const double tt = now() - t0; if (!va.count(k)) va[k] = fastVolume(A); const double vb = formula > 0 ? formula : va[k];
    std::printf("\"faces_a\": %d, \"volume_a\": %.17g, \"volume_b\": %.17g, \"tool_seconds\": %.6f, ", (int)A.f.size(), va[k], vb, tt); std::fflush(stdout);
    t0 = now(); g_since = t0; const char* st = "solved"; std::string why, kind;
    try { R = fastBoolean(A, B, op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference, OPT); }
    catch (const FastError& e) { st = "refused"; kind = e.kind; why = e.what(); } catch (const std::exception& e) { st = "error"; why = e.what(); }
    const double sec = now() - t0; if (std::strcmp(st, "solved")) { g_since = -1; std::printf("\"status\": \"%s\", \"seconds\": %.6f, \"kind\": \"%s\", \"why\": \"%s\"}\n", st, sec, esc(kind).c_str(), esc(why).c_str()); std::fflush(stdout); continue; }
    const SolidMeasure M = measureSolid(R, false); double gap = 0; for (const Edge& e : R.e) gap = std::max(gap, e.tol); g_since = -1;
    std::printf("\"seconds\": %.6f, \"volume\": %.17g, \"result_faces\": %d, \"max_tol\": %.3g, \"metres\": %.17g, ", sec, M.ok ? M.volume : 0.0, (int)R.f.size(), gap, A.unitInMetres); if (!M.ok) std::printf("\"unmeasured\": \"%s\", ", esc(M.why).c_str());
    if (!keep.empty() && !R.f.empty()) { const std::string p = keep + "/" + id + "_k" + std::to_string(k) + "_" + t + "_" + std::to_string(op) + ".step"; try { WriteReport W; const double w0 = now(); const std::string s = writeStepFast(R, {}, &W); const double ws = now() - w0; std::ofstream(p, std::ios::binary) << s; std::printf("\"path\": \"%s\", \"write_seconds\": %.6f, \"solids\": %d, \"voids\": %d, \"faces\": %d, ", p.c_str(), ws, (int)W.solids, (int)W.voids, (int)W.faces); } catch (const std::exception& e) { std::printf("\"write_why\": \"%s\", ", esc(e.what()).c_str()); } }
    std::printf("\"status\": \"solved\"}\n"); std::fflush(stdout); }
}
