// realcorpus_step — one step of the real-model corpus (docs/REALCORPUS.md) on one STEP file, in a process of its own.
// Driven by tools/corpus/realcorpus_run.py; prints one line of JSON. The file is only read as text; nothing in it is run.
//
//   realcorpus_step count <file>              parse the file (readStep): how many solids it holds, and the faces of each
//   realcorpus_step read  <file> <k>          take solid k in, exactly as tools/corpus/stepcheck.cpp and solidsOfStep do it:
//                                             healBrep, then wholeNurbsSolidOfBrep, prismSolidOfBrep, trimmedSolidOfBrep,
//                                             revolvedSolidOfBrep
//   realcorpus_step selfx <file> <k>          the solid as `read` takes it in, then selfIntersection (generic.hpp): do its
//                                             faces cross each other? (driven by tools/corpus/selfx_corpus.py)
//   realcorpus_step cut   <file> <k> <axis>   splitByPlane (ops.hpp) by the plane x_axis = middle of the bounding box
//   realcorpus_step bool  <file> <k> <op>     boolean() with a box over the lower-x half of the bounding box, moved by
//                                             a non-round part of the box's size in x, y and z (op 0 union, 1
//                                             intersection, 2 difference solid - box)
//   realcorpus_step second <file> <k> <n>     a second operation on the result of a first one (B1: the box of `bool`;
//                                             B2: the lower-y half of the bounding box, moved by other non-round parts):
//                                             n = 0, 1, 2: cut by x / y / z, then the part below cut by y / z / x;
//                                             3: (A - B1) - B2, 4: (A - B1) n B2, 5: (A - B1) u B2, 6: (A n B1) - B2,
//                                             7: (A n B1) n B2, 8: (A u B1) - B2, 9: (A - B1) u (A n B1),
//                                             10: A - (A - B1), 11: (A - B1) n (A - B2), 12: (A u B1) n B2.
//                                             One operation with another kind of solid: 13: A - a ball in the middle,
//                                             14: A - a cylinder along z through the middle, 15: A - (B1 u B2),
//                                             16: A n (B1 - B2) (the solids of 15 and 16 are not convex),
//                                             17: A n the ball of 13, 18: A n the cylinder of 14.
//                                             A prism (as prismbool_detail::readPrism reads it) and a cylinder along the
//                                             prism's own axis, through its middle and past both ends, its radius 0.12 of
//                                             the farthest vertex from that axis: 19: A - cylinder, 20: A n cylinder,
//                                             21: (A - cylinder) - B2, 22: (A - cylinder) - a second such cylinder,
//                                             0.9 radii beside the first.
//                                             The first operation has a limit of its own; the time is the second one's.
//   realcorpus_step pair  <file> <k> <n>      two prisms with parallel axes (prismbool_detail::readPrism reads solid k as a
//                                             prism). The partner B, n / 4: 0: solid k itself, moved (as the file gives
//                                             it, in doubles, then read) by non-round parts of its size across the axis
//                                             and 0.37 of its height along it; 1: moved 0.37 of its height along the axis
//                                             only (the same outline: every wall shared); 2: moved across the axis only
//                                             (the caps at the same heights); 10 + j: solid j of the same file.
//                                             The operation, n % 4: 0 A u B, 1 A n B, 2 A - B, 3 (A - B) - B2 (the box of
//                                             `second`; the time is that of both operations).
//   realcorpus_step tbread <file> <k>        solid k as a B-rep of trimmed faces (tb_any.hpp, tbSolidOfBrepAny: the way of
//                                             step_tb.hpp, and for a solid with tangent edges that of step_tb_tangent.hpp).
//                                             The tolerance of reading: 1e-6 of the size of the solid. The driver runs it
//                                             for the solids that `read` refused or did not end.
//   realcorpus_step tbcut  <file> <k> <axis>  tbCut by the plane x_axis = middle of the box of the edge points of the solid
//                                             (tbBoxOfBrep: there is no display mesh of such a solid to take the box of)
//   realcorpus_step tbbool <file> <k> <op>    anyBoolean (tbBoolean) with a box made from that box by the rule of `bool`
// Every step has LIMIT seconds of processor time (and 4 x LIMIT on the clock): when it does not end, the process dies
// of SIGPROF / SIGALRM and the driver records a timeout. In `cut` and `bool` the solid is read again first; that part
// has a limit of its own (it ended within LIMIT in `read`) and is not part of the measured time.
// (On Windows there are no such signals: the process ends itself with exit code 155 / 142 instead, see cpuLimit below.)
#include "geonel/exact/step_trimmed.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/tb_any.hpp"
#include <array>
#include <chrono>
#include <csignal>
#include <cstring>
#include <fstream>
#include <sstream>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#define NOGDI
#include <windows.h>
#include <atomic>
#else
#include <sys/resource.h>
#include <sys/time.h>
#include <unistd.h>
#endif
using namespace geonel::exact;

static const int LIMIT = std::getenv("REALCORPUS_LIMIT") ? std::atoi(std::getenv("REALCORPUS_LIMIT")) : 60;  // (REALCORPUS_LIMIT: another limit, for looking into a step that does not end; the records of the corpus are made at 60)
// The tolerance the reader so far is asked with. The default (since 2026-12-22): readTolOfBrep (tb_any.hpp) - 1e-6 of
// the size of each solid; set in main(), told in the record ("tol"). Until then: 1e-5 in the units of the file,
// whatever the size of the solid - the records of samples/realcorpus_v1_records/kernel.jsonl were made so.
// REALCORPUS_TOL=1e-5: that fixed length again (for comparing; or any other length)
// REALCORPUS_TOL=rel:1e-6: the rule of readerTolerance (step.hpp) - that part of the size of each solid, never tighter than what the file states
static double TOL = std::getenv("REALCORPUS_TOL") ? std::atof(std::getenv("REALCORPUS_TOL")) : 0;
static const double REL = std::getenv("REALCORPUS_TOL") && !std::strncmp(std::getenv("REALCORPUS_TOL"), "rel:", 4) ? std::atof(std::getenv("REALCORPUS_TOL") + 4) : 0;

#ifdef _WIN32
// (Windows has neither ITIMER_PROF nor alarm: a watchdog thread looks every 20 ms at the processor time of the process (user + kernel of all threads, what ITIMER_PROF counts) and at the clock, and ends the process at once, nothing flushed, with exit code 155 for the processor time (128 + SIGPROF) or 142 for the clock (128 + SIGALRM). tools/corpus/realcorpus_run.py knows these two codes.)
// (The processor time: the cycles the process has run (QueryProcessCycleTime) by the rate of the processor's counter (~MHz in the registry; within about 1 % of GetProcessTimes over seconds). GetProcessTimes itself moves in steps of 1/64 s, too coarse for steps of a few ms; it is used when the rate cannot be read.)
static double cpuSeconds() {
  static const double hz = [] { DWORD m = 0, n = sizeof m; return RegGetValueA(HKEY_LOCAL_MACHINE, "HARDWARE\\DESCRIPTION\\System\\CentralProcessor\\0", "~MHz", RRF_RT_REG_DWORD, nullptr, &m, &n) == ERROR_SUCCESS ? 1e6 * (double)m : 0.0; }();
  ULONG64 cyc; if (hz > 0 && QueryProcessCycleTime(GetCurrentProcess(), &cyc)) return (double)cyc / hz;
  FILETIME c, e, k, u; GetProcessTimes(GetCurrentProcess(), &c, &e, &k, &u); return 1e-7 * ((double)(((unsigned long long)k.dwHighDateTime << 32) | k.dwLowDateTime) + (double)(((unsigned long long)u.dwHighDateTime << 32) | u.dwLowDateTime));
}
static std::atomic<double> cpuEnd{0};        // (the limit of the processor time, as cpuSeconds() counts; 0: none)
static std::atomic<long long> clockEnd{0};   // (the limit on the clock, in ms of GetTickCount64; 0: none)
static DWORD WINAPI watchdog(LPVOID) { for (;;) { Sleep(20); const double c = cpuEnd.load(); const long long w = clockEnd.load(); if (c > 0 && cpuSeconds() >= c) TerminateProcess(GetCurrentProcess(), 155); if (w && (long long)GetTickCount64() >= w) TerminateProcess(GetCurrentProcess(), 142); } }
static void watch() { static const HANDLE h = CreateThread(nullptr, 0, watchdog, nullptr, 0, nullptr); (void)h; }
static void cpuLimit(int seconds) { cpuEnd = seconds > 0 ? cpuSeconds() + seconds : 0.0; watch(); }
static unsigned alarm(unsigned seconds) { clockEnd = seconds ? (long long)GetTickCount64() + seconds * 1000LL : 0; watch(); return 0; }
#else
static double cpuSeconds() { rusage u; getrusage(RUSAGE_SELF, &u); return (double)u.ru_utime.tv_sec + (double)u.ru_stime.tv_sec + 1e-6 * ((double)u.ru_utime.tv_usec + (double)u.ru_stime.tv_usec); }
static void cpuLimit(int seconds) { itimerval t; t.it_interval.tv_sec = 0; t.it_interval.tv_usec = 0; t.it_value.tv_sec = seconds; t.it_value.tv_usec = 0; setitimer(ITIMER_PROF, &t, nullptr); }
#endif
static std::string esc(const std::string& s) { std::string o; for (char ch : s) { if (ch == '"' || ch == '\\') { o += '\\'; o += ch; } else if (ch == '\n' || ch == '\r' || ch == '\t') o += ' '; else if ((unsigned char)ch < 0x20 || (unsigned char)ch >= 0x7f) o += '?'; else o += ch; } return o; }
static double vol(const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); }

// one solid of the file, the way tools/corpus/stepcheck.cpp takes it in. way: "heal", "whole free-form surfaces", "prism", "whole solids and a formula"
static MixedSolid takeIn(const LooseBrep& b, std::string& way) {
  HealReport r;
  try { way = "heal"; return healBrep(b, TOL, &r); }
  catch (const BoolError& e) {
    const bool times = std::getenv("GEONEL_TIMES") != nullptr;  // (GEONEL_TIMES: which of the three ways the time goes to)
    if (times) std::fprintf(stderr, "[read] heal refused at %.2f s: %s\n", cpuSeconds(), e.what());
    NurbsSolid ns; std::string why; bool ff = false; for (const LooseSurface& S : b.surfs) if (S.nurbs) ff = true;
    if (!ff) {  // (no free-form face: a solid of revolution from its profile, where healBrep refuses - the torus of a rounded edge)
      MixedSolid m; std::string why4; if (revolvedSolidOfBrep(b, TOL, m, why4)) { way = "solid of revolution"; return m; }
      if (times) std::fprintf(stderr, "[read] solid of revolution refused at %.2f s: %s\n", cpuSeconds(), why4.c_str());
      throw BoolError(e.stage, std::string(e.what()) + " | as a solid of revolution: " + why4);
    }
    if (wholeNurbsSolidOfBrep(b, TOL, ns, why)) { way = "whole free-form surfaces"; return toMixed(ns); }
    if (times) std::fprintf(stderr, "[read] whole free-form surfaces refused at %.2f s: %s\n", cpuSeconds(), why.c_str());
    MixedSolid m; std::string why2, why3;
    if (prismSolidOfBrep(b, TOL, m, why3)) { way = "prism"; return m; }
    if (times) std::fprintf(stderr, "[read] prism refused at %.2f s: %s\n", cpuSeconds(), why3.c_str());
    if (trimmedSolidOfBrep(b, TOL, m, why2)) { way = steptrim_detail::weldedLast() ? "whole surfaces and bands welded" : "whole solids and a formula"; return m; }
    if (times) std::fprintf(stderr, "[read] whole solids and a formula refused at %.2f s: %s\n", cpuSeconds(), why2.c_str());
    std::string why4;
    if (!revolvedSolidOfBrep(b, TOL, m, why4)) throw BoolError(e.stage, std::string(e.what()) + " | as whole free-form surfaces: " + why + " | as a prism: " + why3 + " | as whole solids and a formula: " + why2 + " | as a solid of revolution: " + why4);
    way = "solid of revolution"; return m;
  }
}

// the bounding box (doubles): of a coarse display mesh, widened to the whole spheres and tori (as detail::reachOf does)
static bool boxOf(const MixedSolid& m, double lo[3], double hi[3]) {
  for (int k = 0; k < 3; ++k) { lo[k] = 1e300; hi[k] = -1e300; }
  DisplayMesh d = tessellate(m, 16);
  for (size_t i = 0; i + 2 < d.pos.size(); i += 3) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], (double)d.pos[i + k]); hi[k] = std::max(hi[k], (double)d.pos[i + k]); }
  for (const Sphere& sp : m.sphs) for (int k = 0; k < 3; ++k) { const double r = std::sqrt(sp.r2.toDouble()), x = sp.c[k].toDouble(); lo[k] = std::min(lo[k], x - r); hi[k] = std::max(hi[k], x + r); }
  for (const Torus& t : m.tori) for (int k = 0; k < 3; ++k) { const double r = (t.R + t.r).toDouble(), x = t.c[k].toDouble(); lo[k] = std::min(lo[k], x - r); hi[k] = std::max(hi[k], x + r); }
  return lo[0] < hi[0] && lo[1] < hi[1] && lo[2] < hi[2];
}

static void measure(const char* key, const MixedSolid& m) {
  if (m.faces.empty()) { std::printf(", \"%s\": {\"volume\": 0, \"faces\": 0, \"closed\": true}", key); return; }
  const double v = vol(m); const MTopo t = analyze(m);
  std::printf(", \"%s\": {\"volume\": %.12g, \"faces\": %zu, \"closed\": %s}", key, v, t.F, t.closed ? "true" : "false");
}

// ---- the steps on a B-rep of trimmed faces (tb_any.hpp): for the solids the reader so far does not take in
static void measureTb(const char* key, const TbSolid& T) {
  if (T.faces.empty()) { std::printf(", \"%s\": {\"volume\": 0, \"faces\": 0, \"closed\": true}", key); return; }
  // (closed: tbCut and tbBoolean prove every solid they return closed (tbCheck), or throw; here only the check in
  //  doubles is added - the fluxes seen along x, y and z agree)
  const TbVolume v = tbVolume(T); const TbCounts c = tbCounts(T);
  std::printf(", \"%s\": {\"volume\": %.12g, \"faces\": %zu, \"closed\": %s, \"volume_spread\": %.3g}", key, v.mean(), c.faces, v.spread() <= 1e-6 * std::fabs(v.mean()) ? "true" : "false", v.spread());
}
static int tbStep(const std::string& mode, const LooseBrep& b, int arg, double c0) {
  std::string stage, reason;
  auto refused = [&](const char* st) { std::printf("{\"status\": \"%s\", \"seconds\": %.4f, \"stage\": \"%s\", \"reason\": \"%s\"}\n", st, cpuSeconds() - c0, esc(stage).c_str(), esc(reason).c_str()); return 0; };
  TbSolid T; TbReadInfo info; double lo[3], hi[3];
  try {
    if (!tbSolidOfBrepAny(b, 1e-5, T, info)) { stage = "tb read"; reason = info.why + (info.whyTangent.empty() ? "" : " | with tangent edges: " + info.whyTangent); return refused("refused"); }
    if (!tbBoxOfBrep(b, lo, hi)) { stage = "tb read"; reason = "the solid has no box"; return refused("refused"); }
  }
  catch (const BoolError& e) { stage = e.stage; reason = e.what(); return refused(e.stage == "internal" ? "error" : "refused"); }
  catch (const std::bad_alloc&) { stage = "bad_alloc"; reason = "out of memory"; return refused("error"); }
  catch (const std::exception& e) { stage = "exception"; reason = e.what(); return refused("refused"); }
  if (mode == "tbread") {
    const double sec = cpuSeconds() - c0; cpuLimit(0); alarm(120);
    std::printf("{\"status\": \"read\", \"seconds\": %.4f, \"way\": \"%s\", \"tol\": %.6g, \"file_faces\": %zu", sec, info.via.c_str(), info.tol, b.faces.size()); std::fflush(stdout);
    try {
      const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
      std::printf(", \"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"closed\": true, \"volume\": %.12g, \"volume_spread\": %.3g, \"box\": [%.9g, %.9g, %.9g, %.9g, %.9g, %.9g]}\n", c.faces, c.edges, c.vertices, v.mean(), v.spread(), lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
    } catch (const std::exception& e) { std::printf(", \"measure_error\": \"%s\"}\n", esc(e.what()).c_str()); }
    return 0;
  }
  double vA = 0;
  try { vA = tbVolume(T).mean(); } catch (const std::exception& e) { stage = "prepare"; reason = e.what(); return refused("refused"); }
  cpuLimit(0); cpuLimit(LIMIT); alarm(4 * LIMIT); c0 = cpuSeconds();
  if (mode == "tbcut") {
    const int ax = arg % 3; V3 n(Q(0), Q(0), Q(0)); n[ax] = Q(1); const double mid = 0.5 * (lo[ax] + hi[ax]);
    std::array<TbSolid, 2> parts;
    try { parts = tbCut(T, n, Q::fromDouble(mid)); }
    catch (const BoolError& e) { stage = e.stage; reason = e.what(); return refused(e.stage == "internal" ? "error" : "refused"); }
    catch (const std::bad_alloc&) { stage = "bad_alloc"; reason = "out of memory"; return refused("error"); }
    catch (const std::exception& e) { stage = "exception"; reason = e.what(); return refused("refused"); }
    const double sec = cpuSeconds() - c0; cpuLimit(0); alarm(120);
    std::printf("{\"status\": \"solved\", \"seconds\": %.4f, \"at\": %.17g, \"volume_solid\": %.12g", sec, mid, vA); std::fflush(stdout);
    try { measureTb("below", parts[0]); measureTb("above", parts[1]); std::printf("}\n"); }
    catch (const std::exception& e) { std::printf(", \"measure_error\": \"%s\"}\n", esc(e.what()).c_str()); }
    return 0;
  }
  // tbbool: the box of `bool`, from the box of the edge points of the solid
  const double e[3] = {hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}, sh[3] = {0.0371 * e[0], 0.0613 * e[1], 0.0457 * e[2]};
  const double b0[3] = {lo[0] + sh[0], lo[1] + sh[1], lo[2] + sh[2]}, b1[3] = {0.5 * (lo[0] + hi[0]) + sh[0], hi[1] + sh[1], hi[2] + sh[2]};
  TbSolid B; double vB = 0;
  try { B = tbBox(V3(Q::fromDouble(b0[0]), Q::fromDouble(b0[1]), Q::fromDouble(b0[2])), V3(Q::fromDouble(b1[0]), Q::fromDouble(b1[1]), Q::fromDouble(b1[2]))); vB = tbVolume(B).mean(); }
  catch (const std::exception& ex) { stage = "prepare"; reason = ex.what(); return refused("refused"); }
  const Op op = arg == 0 ? Op::Union : arg == 1 ? Op::Intersection : Op::Difference; AnySolid res;
  c0 = cpuSeconds();
  try { res = anyBoolean(AnySolid(T), AnySolid(B), op); }
  catch (const BoolError& ex) { stage = ex.stage; reason = ex.what(); return refused(ex.stage == "internal" ? "error" : "refused"); }
  catch (const std::bad_alloc&) { stage = "bad_alloc"; reason = "out of memory"; return refused("error"); }
  catch (const std::exception& ex) { stage = "exception"; reason = ex.what(); return refused("refused"); }
  const double sec = cpuSeconds() - c0; cpuLimit(0); alarm(120);
  std::printf("{\"status\": \"solved\", \"seconds\": %.4f, \"volume_solid\": %.12g, \"volume_box\": %.12g, \"box\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]", sec, vA, vB, b0[0], b0[1], b0[2], b1[0], b1[1], b1[2]); std::fflush(stdout);
  try { measureTb("result", res.tb()); std::printf("}\n"); }
  catch (const std::exception& ex) { std::printf(", \"measure_error\": \"%s\"}\n", esc(ex.what()).c_str()); }
  return 0;
}

int main(int argc, char** argv) {
  geonel::exact::tbProfFromEnv();
  const std::string mode = argc > 1 ? argv[1] : "";
  if (std::getenv("GEONEL_STEPDBG") || std::getenv("GEONEL_TIMES")) std::setvbuf(stdout, nullptr, _IONBF, 0);  // (a step that is ended at its limit flushes nothing: what the reader printed until then must be out already)
  if (argc < 3 || (mode != "count" && argc < 4) || ((mode == "cut" || mode == "bool" || mode == "second" || mode == "pair" || mode == "tbcut" || mode == "tbbool") && argc < 5)) { std::fprintf(stderr, "usage: realcorpus_step count <file> | read <file> <k> | cut <file> <k> <axis> | bool <file> <k> <op>\n"); return 2; }
  std::ifstream f(argv[2], std::ios::binary); if (!f) { std::printf("{\"status\": \"refused\", \"stage\": \"file\", \"reason\": \"cannot open the file\"}\n"); return 0; }
  std::stringstream ss; ss << f.rdbuf(); const std::string text = ss.str();
  const size_t k = argc > 3 ? (size_t)std::atoi(argv[3]) : 0; const int arg = argc > 4 ? std::atoi(argv[4]) : 0;
  std::string status = "ok", stage, reason; double c0 = cpuSeconds();
  auto refused = [&](const char* st) { std::printf("{\"status\": \"%s\", \"seconds\": %.4f, \"stage\": \"%s\", \"reason\": \"%s\"}\n", st, cpuSeconds() - c0, esc(stage).c_str(), esc(reason).c_str()); return 0; };
  alarm(4 * LIMIT); cpuLimit(mode == "count" || mode == "read" || mode == "tbread" ? LIMIT : 2 * LIMIT);
  std::vector<LooseBrep> bs;
  try { bs = readStep(text, false); }
  catch (const BoolError& e) { stage = e.stage; reason = e.what(); return refused("refused"); }
  catch (const std::bad_alloc&) { stage = "bad_alloc"; reason = "out of memory"; return refused("error"); }
  catch (const std::exception& e) { stage = "exception"; reason = e.what(); return refused("refused"); }
  if (mode == "count") {
    std::printf("{\"status\": \"ok\", \"seconds\": %.4f, \"solids\": %zu, \"file_faces\": [", cpuSeconds() - c0, bs.size());
    for (size_t i = 0; i < bs.size(); ++i) std::printf("%s%zu", i ? "," : "", bs[i].faces.size());
    std::printf("]}\n"); return 0;
  }
  if (k >= bs.size()) { stage = "input"; reason = "no such solid in the file"; return refused("refused"); }
  if (mode == "tbread" || mode == "tbcut" || mode == "tbbool") return tbStep(mode, bs[k], arg, c0);
  if (REL > 0) TOL = readerTolerance(bs[k], stepUncertainty(text), REL);
  else if (!std::getenv("REALCORPUS_TOL")) TOL = readTolOfBrep(bs[k]);
  if (!(TOL > 0)) { stage = "input"; reason = "nothing to measure the solid by (no tolerance of reading)"; return refused("refused"); }
  if (std::getenv("REALCORPUS_SELFCHECK")) readerSelfCheck() = true;  // (the reader refuses files whose faces cross each other: off by default, see step.hpp)
  MixedSolid m; std::string way;
  try { m = takeIn(bs[k], way); }
  catch (const BoolError& e) { stage = e.stage; reason = e.what(); return refused("refused"); }
  catch (const PatchArrangeError& e) { stage = "patch arrangement"; reason = e.what(); return refused("refused"); }
  catch (const std::bad_alloc&) { stage = "bad_alloc"; reason = "out of memory"; return refused("error"); }
  catch (const std::exception& e) { stage = "exception"; reason = e.what(); return refused("refused"); }
  if (mode == "read") {
    const double sec = cpuSeconds() - c0; cpuLimit(0); alarm(120);  // (measuring is not part of the time; it has its own limit)
    std::printf("{\"status\": \"read\", \"seconds\": %.4f, \"way\": \"%s\", \"tol\": %.6g, \"file_faces\": %zu", sec, way.c_str(), TOL, bs[k].faces.size()); std::fflush(stdout);
    try {
      const MTopo t = analyze(m);
      std::printf(", \"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"shells\": %zu, \"closed\": %s, \"volume\": %.12g", t.F, t.E + t.closedCurves, t.V, t.S, t.closed ? "true" : "false", vol(m)); std::fflush(stdout);
      double lo[3], hi[3];
      if (boxOf(m, lo, hi)) std::printf(", \"box\": [%.9g, %.9g, %.9g, %.9g, %.9g, %.9g]", lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
      std::printf("}\n");
    } catch (const std::exception& e) { std::printf(", \"measure_error\": \"%s\"}\n", esc(e.what()).c_str()); }
    return 0;
  }
  if (mode == "selfx") {  // do faces of the solid that was read cross each other? (selfIntersection, generic.hpp; the time is the check's alone)
    cpuLimit(0); cpuLimit(LIMIT); alarm(4 * LIMIT); c0 = cpuSeconds();
    const SelfCheck sc = selfIntersection(m);
    static const char* names[] = {"clean", "crossing", "overlap", "unknown"};
    std::printf("{\"status\": \"checked\", \"seconds\": %.4f, \"way\": \"%s\", \"faces\": %zu, \"verdict\": \"%s\", \"cells\": %zu, \"what\": \"%s\"}\n", cpuSeconds() - c0, way.c_str(), m.faces.size(), names[sc.verdict], sc.cells, esc(sc.what).c_str());
    return 0;
  }
  // ---- cut / bool: the solid is in; now the measured step
  double lo[3], hi[3]; double vA = 0;
  try { if (!boxOf(m, lo, hi)) { stage = "input"; reason = "the solid has no bounding box"; return refused("refused"); } vA = vol(m); }
  catch (const std::exception& e) { stage = "prepare"; reason = e.what(); return refused("refused"); }
  cpuLimit(0); cpuLimit(LIMIT); alarm(4 * LIMIT); c0 = cpuSeconds();
  if (mode == "cut") {
    const int ax = arg % 3; V3 n(Q(0), Q(0), Q(0)); n[ax] = Q(1);
    const double mid = 0.5 * (lo[ax] + hi[ax]); const Plane pl{n, Q::fromDouble(mid)};
    SolidSplit s;
    try { s = splitByPlane(m, pl); }
    catch (const BoolError& e) { stage = e.stage; reason = e.what(); return refused("refused"); }
    catch (const PatchArrangeError& e) { stage = "patch arrangement"; reason = e.what(); return refused("refused"); }
    catch (const std::bad_alloc&) { stage = "bad_alloc"; reason = "out of memory"; return refused("error"); }
    catch (const std::exception& e) { stage = "exception"; reason = e.what(); return refused("refused"); }
    const double sec = cpuSeconds() - c0; cpuLimit(0); alarm(120);
    std::printf("{\"status\": \"solved\", \"seconds\": %.4f, \"at\": %.17g, \"volume_solid\": %.12g", sec, mid, vA); std::fflush(stdout);
    try { measure("below", s.below); measure("above", s.above); std::printf("}\n"); }
    catch (const std::exception& e) { std::printf(", \"measure_error\": \"%s\"}\n", esc(e.what()).c_str()); }
    return 0;
  }
  if (mode == "bool") {
    // the box: the lower-x half of the bounding box, moved by non-round parts of the box's size
    const double e[3] = {hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}, sh[3] = {0.0371 * e[0], 0.0613 * e[1], 0.0457 * e[2]};
    const double b0[3] = {lo[0] + sh[0], lo[1] + sh[1], lo[2] + sh[2]}, b1[3] = {0.5 * (lo[0] + hi[0]) + sh[0], hi[1] + sh[1], hi[2] + sh[2]};
    MixedSolid B; double vB = 0;
    try { B = toMixed(makeBox(Q::fromDouble(b0[0]), Q::fromDouble(b0[1]), Q::fromDouble(b0[2]), Q::fromDouble(b1[0]), Q::fromDouble(b1[1]), Q::fromDouble(b1[2]))); vB = vol(B); }
    catch (const std::exception& ex) { stage = "prepare"; reason = ex.what(); return refused("refused"); }
    const Op op = arg == 0 ? Op::Union : arg == 1 ? Op::Intersection : Op::Difference; MixedSolid res;
    c0 = cpuSeconds();
    try { res = boolean(m, B, op); }
    catch (const BoolError& ex) { stage = ex.stage; reason = ex.what(); return refused("refused"); }
    catch (const PatchArrangeError& ex) { stage = "patch arrangement"; reason = ex.what(); return refused("refused"); }
    catch (const std::bad_alloc&) { stage = "bad_alloc"; reason = "out of memory"; return refused("error"); }
    catch (const std::exception& ex) { stage = "exception"; reason = ex.what(); return refused("refused"); }
    const double sec = cpuSeconds() - c0; cpuLimit(0); alarm(120);
    std::printf("{\"status\": \"solved\", \"seconds\": %.4f, \"volume_solid\": %.12g, \"volume_box\": %.12g, \"box\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]", sec, vA, vB, b0[0], b0[1], b0[2], b1[0], b1[1], b1[2]); std::fflush(stdout);
    try { measure("result", res); std::printf("}\n"); }
    catch (const std::exception& ex) { std::printf(", \"measure_error\": \"%s\"}\n", esc(ex.what()).c_str()); }
    return 0;
  }
  if (mode == "pair") {
    const int partner = arg / 4, opn = arg % 4; MixedSolid B, B2, res; double vB = 0; bool parallel = false;
    try {
      prismbool_detail::Prism P; if (!prismbool_detail::readPrism(m, P)) { stage = "first: not a prism"; reason = "the solid is not read as a prism"; return refused("first_refused"); }
      const double e[3] = {hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}, s2[3] = {0.0291 * e[0], 0.0473 * e[1], 0.0539 * e[2]};
      B2 = toMixed(makeBox(Q::fromDouble(lo[0] + s2[0]), Q::fromDouble(lo[1] + s2[1]), Q::fromDouble(lo[2] + s2[2]), Q::fromDouble(hi[0] + s2[0]), Q::fromDouble(0.5 * (lo[1] + hi[1]) + s2[1]), Q::fromDouble(hi[2] + s2[2])));
      std::string way2;
      if (partner >= 10) { if ((size_t)(partner - 10) >= bs.size()) { stage = "input"; reason = "no such partner in the file"; return refused("first_refused"); } B = takeIn(bs[(size_t)(partner - 10)], way2); }
      else {
        double E[3], A1[3], A2[3], aa = 0, bb = 0; for (int i = 0; i < 3; ++i) { E[i] = P.E[i].toDouble(); A1[i] = P.a1[i].toDouble(); A2[i] = P.a2[i].toDouble(); aa += A1[i] * A1[i]; bb += A2[i] * A2[i]; }
        const double reach = 0.5 * std::sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]), across = partner == 1 ? 0 : 1, alongE = partner == 2 ? 0 : 0.37;
        double d[3]; for (int i = 0; i < 3; ++i) d[i] = across * reach * (0.23 * A1[i] / std::sqrt(aa) + 0.11 * A2[i] / std::sqrt(bb)) + alongE * E[i];
        LooseBrep b2 = bs[k];
        for (auto& v : b2.verts) for (int i = 0; i < 3; ++i) v[(size_t)i] += d[i];
        for (LooseCurve& c : b2.curves) { for (int i = 0; i < 3; ++i) c.o[i] += d[i]; for (auto& g : c.guide) for (int i = 0; i < 3; ++i) g[(size_t)i] += d[i]; }
        for (LooseSurface& S : b2.surfs) { for (int i = 0; i < 3; ++i) S.o[i] += d[i]; for (auto& q : S.pts) for (int i = 0; i < 3; ++i) q[(size_t)i] += d[i];
          if (S.nurbs) { auto nb = std::make_shared<step_detail::Nurbs>(*S.nurbs); for (auto& c : nb->cp) for (int i = 0; i < 3; ++i) c[(size_t)i] += d[i] * c[3]; for (auto& x : nb->xyz) for (int i = 0; i < 3; ++i) x[(size_t)i] += d[i]; S.nurbs = nb; } }
        B = takeIn(b2, way2);
      }
      vB = vol(B);
      { prismbool_detail::Prism PB; if (prismbool_detail::readPrism(B, PB)) parallel = isZero(cross(P.E, PB.E)); }
    }
    catch (const BoolError& ex) { stage = "first: " + ex.stage; reason = ex.what(); return refused("first_refused"); }
    catch (const std::exception& ex) { stage = "first: exception"; reason = ex.what(); return refused("first_refused"); }
    auto ways = [] { return std::array<unsigned long long, 4>{g_engine.prism, g_engine.freeform, g_engine.freeformRefused, g_engine.calls}; };
    cpuLimit(0); cpuLimit(LIMIT); alarm(4 * LIMIT); c0 = cpuSeconds(); const auto w0 = ways();
    try {
      if (opn == 3) res = boolean(boolean(m, B, Op::Difference), B2, Op::Difference);
      else res = boolean(m, B, opn == 0 ? Op::Union : opn == 1 ? Op::Intersection : Op::Difference);
    }
    catch (const BoolError& ex) { stage = ex.stage; reason = std::string(parallel ? "" : "(the partner is not read as a prism along the same axis) ") + ex.what(); return refused("refused"); }
    catch (const PatchArrangeError& ex) { stage = "patch arrangement"; reason = ex.what(); return refused("refused"); }
    catch (const std::bad_alloc&) { stage = "bad_alloc"; reason = "out of memory"; return refused("error"); }
    catch (const std::exception& ex) { stage = "exception"; reason = ex.what(); return refused("refused"); }
    const double sec = cpuSeconds() - c0; cpuLimit(0); alarm(120); const auto w1 = ways();
    std::printf("{\"status\": \"solved\", \"seconds\": %.4f, \"volume_solid\": %.12g, \"volume_partner\": %.12g, \"parallel\": %s, \"way\": \"%s\", \"boxed\": %s", sec, vA, vB, parallel ? "true" : "false",
                w1[0] > w0[0] ? "prism" : w1[1] > w0[1] ? "boxes" : "exact engines", hasBoxedVertices(res) ? "true" : "false"); std::fflush(stdout);
    try { measure("result", res); std::printf("}\n"); }
    catch (const std::exception& ex) { std::printf(", \"measure_error\": \"%s\"}\n", esc(ex.what()).c_str()); }
    return 0;
  }
  if (mode == "second") {
    const double e[3] = {hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}, sh[3] = {0.0371 * e[0], 0.0613 * e[1], 0.0457 * e[2]}, s2[3] = {0.0291 * e[0], 0.0473 * e[1], 0.0539 * e[2]};
    auto ways = [] { return std::array<unsigned long long, 4>{g_engine.prism, g_engine.freeform, g_engine.freeformRefused, g_engine.calls}; };
    MixedSolid B1, B2, first, other, res, res2; bool two = false; double vFirst = 0, sec1 = 0; std::array<unsigned long long, 4> w0{}, w1{};
    try {
      B1 = toMixed(makeBox(Q::fromDouble(lo[0] + sh[0]), Q::fromDouble(lo[1] + sh[1]), Q::fromDouble(lo[2] + sh[2]), Q::fromDouble(0.5 * (lo[0] + hi[0]) + sh[0]), Q::fromDouble(hi[1] + sh[1]), Q::fromDouble(hi[2] + sh[2])));
      B2 = toMixed(makeBox(Q::fromDouble(lo[0] + s2[0]), Q::fromDouble(lo[1] + s2[1]), Q::fromDouble(lo[2] + s2[2]), Q::fromDouble(hi[0] + s2[0]), Q::fromDouble(0.5 * (lo[1] + hi[1]) + s2[1]), Q::fromDouble(hi[2] + s2[2])));
      // the first operation (not measured; its own limit)
      if (arg >= 19) {
        prismbool_detail::Prism P; if (!prismbool_detail::readPrism(m, P)) { stage = "first: not a prism"; reason = "the solid is not read as a prism"; return refused("first_refused"); }
        const double c[3] = {0.5 * (lo[0] + hi[0]) + 0.0113 * e[0], 0.5 * (lo[1] + hi[1]) + 0.0171 * e[1], 0.5 * (lo[2] + hi[2]) + 0.0093 * e[2]};
        double E[3], A1[3], ee = 0, aa = 0; for (int i = 0; i < 3; ++i) { E[i] = P.E[i].toDouble(); A1[i] = P.a1[i].toDouble(); ee += E[i] * E[i]; aa += A1[i] * A1[i]; }
        double t0 = 1e300, t1 = -1e300, reach = 0;
        for (const MVertex& v : m.verts) { double t = 0, d = 0; for (int i = 0; i < 3; ++i) t += (v.p[i] - c[i]) * E[i]; t /= ee; for (int i = 0; i < 3; ++i) d += std::pow(v.p[i] - c[i] - t * E[i], 2); t0 = std::min(t0, t); t1 = std::max(t1, t); reach = std::max(reach, std::sqrt(d)); }
        const double rc = 0.12 * reach, h0 = t0 - 0.1 * (t1 - t0), h1 = t1 + 0.1 * (t1 - t0);
        auto cyl = [&](double beside) { return toMixed(CylinderSolid{Cylinder{V3(Q::fromDouble(c[0] + beside * A1[0] / std::sqrt(aa)), Q::fromDouble(c[1] + beside * A1[1] / std::sqrt(aa)), Q::fromDouble(c[2] + beside * A1[2] / std::sqrt(aa))), P.E, Q::fromDouble(rc * rc)}, Q::fromDouble(h0), Q::fromDouble(h1)}); };
        other = cyl(0); first = arg >= 21 ? boolean(m, other, Op::Difference) : m;
        if (arg == 22) other = cyl(0.9 * rc);
      }
      else if (arg >= 13) {  // (13 .. 16: one operation with another kind of solid; `first` is the solid itself)
        const double cx = 0.5 * (lo[0] + hi[0]) + 0.0113 * e[0], cy = 0.5 * (lo[1] + hi[1]) + 0.0171 * e[1], cz = 0.5 * (lo[2] + hi[2]) + 0.0093 * e[2], r = 0.21 * std::min(e[0], std::min(e[1], e[2])), rc = 0.17 * std::min(e[0], e[1]);
        first = m;
        if (arg == 13 || arg == 17) other = toMixed(BallSolid{Sphere{V3(Q::fromDouble(cx), Q::fromDouble(cy), Q::fromDouble(cz)), Q::fromDouble(r * r)}});
        else if (arg == 14 || arg == 18) other = toMixed(CylinderSolid{Cylinder{V3(Q::fromDouble(cx), Q::fromDouble(cy), Q(0)), V3(Q(0), Q(0), Q(1)), Q::fromDouble(rc * rc)}, Q::fromDouble(lo[2] - 0.1 * e[2]), Q::fromDouble(hi[2] + 0.1 * e[2])});
        else other = boolean(B1, B2, arg == 15 ? Op::Union : Op::Difference);
      }
      else if (arg < 3) { V3 n(Q(0), Q(0), Q(0)); n[arg] = Q(1); first = splitByPlane(m, Plane{n, Q::fromDouble(0.5 * (lo[arg] + hi[arg]))}).below; }
      else if (arg == 6 || arg == 7) first = boolean(m, B1, Op::Intersection);
      else if (arg == 8 || arg == 12) first = boolean(m, B1, Op::Union);
      else first = boolean(m, B1, Op::Difference);
      if (arg == 9) other = boolean(m, B1, Op::Intersection);
      if (arg == 11) other = boolean(m, B2, Op::Difference);
      vFirst = vol(first); sec1 = cpuSeconds() - c0;
    }
    catch (const BoolError& ex) { stage = "first: " + ex.stage; reason = ex.what(); return refused("first_refused"); }
    catch (const std::exception& ex) { stage = "first: exception"; reason = ex.what(); return refused("first_refused"); }
    cpuLimit(0); cpuLimit(LIMIT); alarm(4 * LIMIT); c0 = cpuSeconds(); w0 = ways();
    try {
      if (arg == 21) res = boolean(first, B2, Op::Difference);
      else if (arg == 22) res = boolean(first, other, Op::Difference);
      else if (arg >= 19) res = boolean(m, other, arg == 20 ? Op::Intersection : Op::Difference);
      else if (arg >= 13) res = boolean(m, other, arg >= 16 ? Op::Intersection : Op::Difference);
      else if (arg < 3) { const int ax = (arg + 1) % 3; V3 n(Q(0), Q(0), Q(0)); n[ax] = Q(1); const SolidSplit s = splitByPlane(first, Plane{n, Q::fromDouble(0.5 * (lo[ax] + hi[ax]))}); res = s.below; res2 = s.above; two = true; }
      else if (arg == 3 || arg == 6 || arg == 8) res = boolean(first, B2, Op::Difference);
      else if (arg == 4 || arg == 7 || arg == 12) res = boolean(first, B2, Op::Intersection);
      else if (arg == 5) res = boolean(first, B2, Op::Union);
      else if (arg == 9) res = boolean(first, other, Op::Union);
      else if (arg == 10) res = boolean(m, first, Op::Difference);
      else res = boolean(first, other, Op::Intersection);
    }
    catch (const BoolError& ex) { stage = ex.stage; reason = ex.what(); return refused("refused"); }
    catch (const PatchArrangeError& ex) { stage = "patch arrangement"; reason = ex.what(); return refused("refused"); }
    catch (const std::bad_alloc&) { stage = "bad_alloc"; reason = "out of memory"; return refused("error"); }
    catch (const std::exception& ex) { stage = "exception"; reason = ex.what(); return refused("refused"); }
    const double sec = cpuSeconds() - c0; cpuLimit(0); alarm(120); w1 = ways();
    std::printf("{\"status\": \"solved\", \"seconds\": %.4f, \"first_seconds\": %.4f, \"volume_solid\": %.12g, \"volume_first\": %.12g, \"volume_b1\": %.12g, \"volume_b2\": %.12g, \"way\": \"%s\", \"boxed\": %s", sec, sec1, vA, vFirst, vol(B1), vol(B2),
                w1[0] > w0[0] ? "prism" : w1[1] > w0[1] ? "boxes" : "exact engines", hasBoxedVertices(res) ? "true" : "false"); std::fflush(stdout);
    try { measure(two ? "below" : "result", res); if (two) measure("above", res2); std::printf("}\n"); }
    catch (const std::exception& ex) { std::printf(", \"measure_error\": \"%s\"}\n", esc(ex.what()).c_str()); }
    return 0;
  }
  return 2;
}
