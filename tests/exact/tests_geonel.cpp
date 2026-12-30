// tests_geonel.cpp — the entrance for a user: cli/geonel.cpp (geonel) and include/geonel/exact/entry.hpp.
//
// The tool's text is taken in whole (its main() left out): geonelbool::run is the whole of a call but the process. What
// only a process shows - the exit code as the system sees it, the limit of time, arguments with other letters than
// ASCII - is asked of the built program beside this suite (build/geonel[.exe]; `make test-geonel` builds both).
//
//   - known answers: small solids written as STEP files by the kernel (boxes, a cylinder, a ball), the Boolean by
//     geonel, the file it wrote read back (tbSolidsOfStepAny) and its volume held against the formula;
//   - the units: the same solids in millimetres and in metres (the numbers told are in the unit of the first file, the file
//     written is in millimetres), and two files of different units (the second is taken into the unit of the first);
//   - degenerate placements: flush boxes, boxes apart, an empty result (said, nothing written), a result that is no
//     solid (exit 1, its kind), a file that is no STEP file / holds no solid / is cut off / has a solid the readers
//     refuse (exit 2), arguments (exit 4), an output that is there already (exit 4; --force), nothing left behind;
//   - an independent referee on random pairs: boxes with rational corners, the volumes of the three results against
//     the volumes by formula (the common box of two boxes), and holes by cylinders against pi r^2 h;
//   - the table of kinds (classify) on fixed texts.
#include "geonel/exact/tb_step_out.hpp"
#include "geonel/exact/step_tb_tangent.hpp"
#include "geonel/exact/tb_boolean.hpp"
#include "geonel/exact/tb_any.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/nurbs_csg.hpp"
#include "geonel/exact/tb_mesh.hpp"
#include "geonel/exact/entry.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <mutex>
#include <random>
#include <sstream>
#include <thread>
#ifdef _WIN32
#include <process.h>
#else
#include <sys/wait.h>
#include <unistd.h>
#endif
// (the solids of the tools - a cylinder, a ball - are those of tools/tb/tb_tool_step.cpp: its text, its main() under another name)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
namespace tooltext {
#define main tb_tool_step_main
#include "../../tools/tb/tb_tool_step.cpp"
#undef main
}
#define GEONEL_NO_MAIN
#include "../../cli/geonel.cpp"
#pragma GCC diagnostic pop

using namespace geonel::exact;
namespace fs = std::filesystem;
#ifndef RANDOM_N
#define RANDOM_N 12
#endif

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
static bool close(double a, double b, double rel = 1e-7) { return std::fabs(a - b) <= rel * std::max(std::fabs(a), std::fabs(b)); }

static fs::path g_dir; static std::string g_exe;
static std::string u8(const fs::path& p) { return p.u8string(); }
static std::string file(const std::string& name) { return u8(g_dir / fs::u8path(name)); }
static void writeText(const std::string& name, const std::string& text) { std::ofstream f(fs::u8path(name), std::ios::binary); f << text; }
static std::string readText(const std::string& name) { std::ifstream f(fs::u8path(name), std::ios::binary); std::stringstream ss; ss << f.rdbuf(); return ss.str(); }
static bool there(const std::string& name) { return fs::exists(fs::u8path(name)); }
static void gone(const std::string& name) { std::error_code ec; fs::remove(fs::u8path(name), ec); }
static int leftBehind() { int n = 0; for (const auto& e : fs::recursive_directory_iterator(g_dir)) if (u8(e.path().filename()).find(".ek-tmp-") != std::string::npos) ++n; return n; }

static const StepLength MM = stepLengthOf(1e-3), METRE = stepLengthOf(1.0);
static std::string stepOf(const TbSolid& T, const StepLength& len) { TbStepOptions o; o.length = len; return tbWriteStep(T, "test", nullptr, o); }
static TbSolid box(const Q& s, long long x0, long long y0, long long z0, long long x1, long long y1, long long z1) { return tbBox(V3(s * q(x0), s * q(y0), s * q(z0)), V3(s * q(x1), s * q(y1), s * q(z1))); }
static TbSolid cylZ(const Q& s, const Q& cx, const Q& cy, const Q& r, const Q& z0, const Q& z1) { return tooltext::tbCylinderDir(V3(s * cx, s * cy, Q(0)), tooltext::EZ, tooltext::EX, tooltext::EY, s * r, s * z0, s * z1); }
static TbSolid ball(const Q& s, const Q& x, const Q& y, const Q& z, const Q& r) { return tooltext::tbBall(V3(s * x, s * y, s * z), s * r); }

// ---- a small reader of the JSON line: is it one object, and what is under a key (the text of a value, as written)
struct Json {
  const std::string& s; size_t i = 0; bool ok = true; std::map<std::string, std::string> top;
  explicit Json(const std::string& t) : s(t) { ws(); object(0, ""); ws(); if (i != s.size()) ok = false; }
  void ws() { while (i < s.size() && (s[i] == ' ' || s[i] == '\n' || s[i] == '\r' || s[i] == '\t')) ++i; }
  std::string string_() { std::string o; if (i >= s.size() || s[i] != '"') { ok = false; return o; } ++i; while (i < s.size() && s[i] != '"') { if ((unsigned char)s[i] < 32) ok = false; if (s[i] == '\\') { ++i; if (i >= s.size()) { ok = false; return o; } if (s[i] == 'u') { i += 4; o += '?'; } else o += s[i]; } else o += s[i]; ++i; } if (i >= s.size()) ok = false; else ++i; return o; }
  void value(int depth, const std::string& key) { ws(); const size_t a = i; if (i >= s.size()) { ok = false; return; }
    if (s[i] == '{') object(depth + 1, key); else if (s[i] == '[') { ++i; ws(); if (i < s.size() && s[i] == ']') ++i; else for (;;) { value(depth + 1, ""); ws(); if (i < s.size() && s[i] == ',') { ++i; continue; } if (i < s.size() && s[i] == ']') { ++i; break; } ok = false; return; } }
    else if (s[i] == '"') { const std::string v = string_(); if (depth <= 1 && !key.empty()) top[key] = v; return; }
    else { while (i < s.size() && (std::isalnum((unsigned char)s[i]) || s[i] == '-' || s[i] == '+' || s[i] == '.')) ++i; if (i == a) { ok = false; return; } }
    if (depth <= 1 && !key.empty()) top[key] = s.substr(a, i - a); }
  void object(int depth, const std::string& prefix) { if (i >= s.size() || s[i] != '{') { ok = false; return; } ++i; ws(); if (i < s.size() && s[i] == '}') { ++i; return; }
    for (;;) { ws(); const std::string k = string_(); ws(); if (i >= s.size() || s[i] != ':') { ok = false; return; } ++i; value(depth, prefix.empty() ? k : prefix + "." + k); ws(); if (i < s.size() && s[i] == ',') { ++i; continue; } if (i < s.size() && s[i] == '}') { ++i; return; } ok = false; return; } }
  std::string get(const std::string& k) const { auto it = top.find(k); return it == top.end() ? "" : it->second; }
  double num(const std::string& k) const { return std::atof(get(k).c_str()); }
};
struct Call { int code; Json j; std::string json, human; Call(const geonelbool::Result& r) : code(r.code), j(r.json), json(r.json), human(r.human) {} };
static Call call(std::vector<std::string> a) { a.push_back("--json"); const geonelbool::Result r = geonelbool::run(a); Call c(r); CHECK(c.j.ok); CHECK(c.j.num("exit") == c.code); if (!c.j.ok) std::printf("  not JSON: %s\n", r.json.c_str()); return c; }

// the volume of every solid of a file the tool wrote, read back as trimmed faces (-1: a solid of it is not read)
static double volumeOfFile(const std::string& name, size_t* solids = nullptr, double* metres = nullptr) {
  const std::string text = readText(name); double v = 0; const std::vector<TbRead> rs = tbSolidsOfStepAny(text); if (solids) *solids = rs.size();
  for (const TbRead& r : rs) { if (!r.ok) return -1; v += tbVolume(r.solid).mean(); if (metres) *metres = r.length.metres; }
  return rs.empty() ? -1 : v;
}
// the same in the unit of the numbers that geonel told (the fast engine writes millimetres whatever the inputs are in)
static double volumeToldUnit(const std::string& name, const Call& c) { double m = 0; const double v = volumeOfFile(name, nullptr, &m); return v < 0 ? v : v * std::pow(m / c.j.num("unit_metres"), 3); }
// a op b through the tool; the result's volume (by the tool's JSON and by the file read back) against `want`
static void expectVolume(const char* what, const std::string& a, const std::string& b, const char* op, double want, bool check = false) {
  const std::string out = file("out.step"); gone(out);
  std::vector<std::string> args = {a, b, op, out}; if (check) args.push_back("--check");
  const Call c = call(args); const bool ok = c.code == 0 && c.j.get("status") == "solved";
  CHECK(ok); if (!ok) { std::printf("  %s (%s): exit %d %s\n", what, op, c.code, c.json.c_str()); return; }
  CHECK(c.j.get("written") == "true"); CHECK(there(out));
  CHECK(close(c.j.num("result.volume"), want)); const double back = volumeToldUnit(out, c); CHECK(close(back, want, 1e-6));
  if (!close(c.j.num("result.volume"), want) || !close(back, want, 1e-6)) std::printf("  %s (%s): volume %.12g, file read back %.12g, formula %.12g\n", what, op, c.j.num("result.volume"), back, want);
  if (check) CHECK(c.json.find("\"verdict\": \"same\"") != std::string::npos);
  gone(out);
}
static void expectEmpty(const char* what, const std::string& a, const std::string& b, const char* op) {
  const std::string out = file("out.step"); gone(out); const Call c = call({a, b, op, out});
  CHECK(c.code == 0); CHECK(c.j.get("status") == "empty"); CHECK(c.j.get("written") == "false"); CHECK(!there(out));
  if (c.code != 0 || c.j.get("status") != "empty") std::printf("  %s (%s): exit %d %s\n", what, op, c.code, c.json.c_str());
}

// ---- known answers, in millimetres and in metres
static void testKnown(const StepLength& len, const Q& s, const char* tag) {
  const double k = s.toDouble(), k3 = k * k * k; const std::string t = tag;
  const std::string A = file("box_" + t + ".step"), C = file("cyl_" + t + ".step"), B = file("ball_" + t + ".step"), B2 = file("ball2_" + t + ".step"), X = file("box2_" + t + ".step"), F = file("flush_" + t + ".step"), FAR_ = file("far_" + t + ".step");
  writeText(A, stepOf(box(s, 0, 0, 0, 10, 10, 10), len));
  writeText(C, stepOf(cylZ(s, q(9, 2), q(11, 2), q(2), q(-1), q(11)), len));           // a hole through the box
  writeText(B, stepOf(ball(s, q(9, 2), q(11, 2), q(21, 4), q(3)), len));               // a ball inside the box
  writeText(B2, stepOf(ball(s, q(9), q(9, 2), q(11, 2), q(3)), len));                  // a ball through the face x = 10 (1 from its centre)
  writeText(X, stepOf(box(s, 5, 2, -1, 15, 8, 4), len));
  writeText(F, stepOf(box(s, 10, 0, 0, 20, 10, 10), len));                             // flush: shares the face x = 10
  writeText(FAR_, stepOf(box(s, 50, 50, 50, 51, 51, 51), len));
  const double vBox = 1000 * k3, vHole = PI * 4 * 10 * k3, vCyl = PI * 4 * 12 * k3, vBall = 4.0 / 3 * PI * 27 * k3, vCap = PI * 4 * 7 / 3 * k3, vX = 10 * 6 * 5 * k3, vAX = 5 * 6 * 4 * k3;
  expectVolume("box - cylinder", A, C, "difference", vBox - vHole, true);
  expectVolume("box n cylinder", A, C, "intersection", vHole);
  expectVolume("box u cylinder", A, C, "union", vBox + vCyl - vHole);
  expectVolume("box - ball inside", A, B, "difference", vBox - vBall, true);
  expectVolume("box n ball inside", A, B, "intersection", vBall);
  expectVolume("box u ball inside", A, B, "union", vBox);
  expectVolume("box - ball through a face", A, B2, "difference", vBox - (vBall - vCap));
  expectVolume("box n ball through a face", A, B2, "intersection", vBall - vCap, true);
  expectVolume("box u ball through a face", A, B2, "union", vBox + vCap);
  expectVolume("box u box", A, X, "union", vBox + vX - vAX);
  expectVolume("box n box", A, X, "intersection", vAX, true);
  expectVolume("box - box", A, X, "difference", vBox - vAX);
  expectVolume("box2 - box", X, A, "difference", vX - vAX);
  // flush boxes: one box of twice the size; nothing in common
  expectVolume("flush u", A, F, "union", 2 * vBox, true);
  expectEmpty("flush n", A, F, "intersection");
  expectVolume("flush -", A, F, "difference", vBox);
  // apart: two solids in one file; nothing in common
  expectVolume("apart u", A, FAR_, "union", vBox + k3);
  expectEmpty("apart n", A, FAR_, "intersection");
  expectVolume("apart -", A, FAR_, "difference", vBox);
  expectEmpty("box - itself", A, A, "difference");
  // the numbers told are in the unit of the inputs, the file written is in millimetres
  { const std::string out = file("unit_out.step"); gone(out); const Call c = call({A, C, "difference", out}); CHECK(c.code == 0);
    CHECK(close(c.j.num("unit_metres"), len.metres, 1e-15)); CHECK(c.j.get("unit") == len.name);
    double m = 0; size_t n = 0; const double v = volumeOfFile(out, &n, &m); CHECK(n == 1); CHECK(close(m, 1e-3, 1e-15)); CHECK(c.j.get("file_unit") == "millimetre"); CHECK(close(v * std::pow(m / len.metres, 3), vBox - vHole, 1e-6));
    CHECK(close(c.j.num("a.volume"), vBox)); CHECK(close(c.j.num("b.volume"), vCyl)); CHECK(c.j.get("a.faces") == "6"); CHECK(c.j.get("b.faces") == "3"); gone(out); }
}
static void testUnits() {
  // the same part as 10 mm and as 0.01 m: the volumes differ by 1e9 (the numbers are taken as they are), and a pair of the two is solved in the unit of the first
  const std::string mm = file("box_mm.step"), m = file("box_m.step"), cm = file("cyl_mm.step"), out = file("out.step"); gone(out);
  const Call a = call({"info", mm}), b = call({"info", m});
  CHECK(a.code == 0 && b.code == 0); CHECK(a.json.find("\"unit\": \"millimetre\"") != std::string::npos); CHECK(b.json.find("\"unit\": \"metre\"") != std::string::npos);
  auto volumeIn = [](const std::string& j) { const size_t k = j.find("\"volume\": "); return k == std::string::npos ? -1.0 : std::atof(j.c_str() + k + 10); };
  CHECK(close(volumeIn(a.json), 1000)); CHECK(close(volumeIn(b.json), 1e-6));
  const Call c = call({m, cm, "difference", out});
  CHECK(c.code == 0); CHECK(c.j.get("unit") == "metre"); CHECK(close(c.j.num("a.volume"), 1e-6)); const double cut = c.j.num("result.volume"); gone(out);
  const Call d = call({mm, cm, "difference", out}); CHECK(d.code == 0); CHECK(close(d.j.num("result.volume") * 1e-9, cut)); CHECK(close(d.j.num("b.volume") * 1e-9, c.j.num("b.volume")));
  // the result (in millimetres) and a part in metres once more
  const std::string two = file("unit_two.step"); gone(two); const Call e = call({out, m, "union", two}); CHECK(e.code == 0); CHECK(close(e.j.num("result.volume"), 1000)); gone(two); gone(out);
  const Call x = call({m, cm, "difference", out, "--engine", "exact"}); CHECK(x.code == 2); CHECK(x.j.get("sub") == "units"); CHECK(!there(out));
}

// ---- files that Rhino 8 wrote (samples/geonel/): a ball is two faces on one sphere there, which the reading as trimmed
// faces refuses and the reader so far takes. The tolerance of that reader is a part of the SIZE of the solid: with
// 1e-5 of the file's unit the ball of 3 mm in a file in metres was read with another radius (2026-12-22).
static void testRhinoFiles() {
  const fs::path dir = g_dir.parent_path().parent_path() / "samples" / "geonel"; const bool have = fs::exists(dir / "rhino8_ball_m.step"); CHECK(have); if (!have) { std::printf("  no samples/geonel beside build/\n"); return; }
  const std::string out = file("out.step");
  for (int unit = 0; unit < 2; ++unit) { const std::string t = unit ? "m" : "mm"; const double k = unit ? 1e-3 : 1.0, k3 = k * k * k;
    const std::string A = u8(dir / ("rhino8_box_" + t + ".step")), B = u8(dir / ("rhino8_ball_" + t + ".step"));
    const double vBall = 4.0 / 3 * PI * 27 * k3, vCap = PI * 4 * 7 / 3 * k3, vBox = 1000 * k3;
    const Call i = call({"info", B}); CHECK(i.code == 0); const size_t at = i.json.find("\"volume\": "); CHECK(at != std::string::npos);
    const double v = at == std::string::npos ? -1 : std::atof(i.json.c_str() + at + 10); CHECK(close(v, vBall, 1e-9)); if (!close(v, vBall, 1e-9)) std::printf("  the ball of Rhino (%s): volume %.12g for %.12g\n", t.c_str(), v, vBall);
    // (the other entrance - anySolidsOfStep, tb_any.hpp - with its default: the same ball, the same radius. It asked
    //  the reader so far with 1e-5 of the file's unit until 2026-12-22 and read the ball in metres 1.5e-3 off.)
    { std::ifstream f(dir / ("rhino8_ball_" + t + ".step"), std::ios::binary); std::stringstream ss; ss << f.rdbuf(); std::vector<AnyRead> rs;
      try { rs = anySolidsOfStep(ss.str()); } catch (const std::exception& e) { std::printf("  anySolidsOfStep on the ball of Rhino (%s): %s\n", t.c_str(), e.what()); }
      CHECK(rs.size() == 1 && rs[0].ok); if (rs.size() == 1 && rs[0].ok) { const double va = anyVolume(rs[0].solid); CHECK(close(va, vBall, 1e-9)); if (!close(va, vBall, 1e-9)) std::printf("  the ball of Rhino (%s) by anySolidsOfStep: volume %.12g for %.12g\n", t.c_str(), va, vBall);
        if (!rs[0].solid.isTb()) { const MixedSolid& m = rs[0].solid.mixed(); CHECK(m.sphs.size() == 1 && m.sphs[0].r2 == (unit ? q(9, 1000000) : q(9))); } } }
    const struct { const char* op; double want; } ops[3] = {{"union", vBox + vCap}, {"intersection", vBall - vCap}, {"difference", vBox - (vBall - vCap)}};
    for (const auto& o : ops) { gone(out); const Call c = call({A, B, o.op, out}); CHECK(c.code == 0); if (c.code != 0) { std::printf("  Rhino's box and ball (%s) %s: exit %d %s\n", t.c_str(), o.op, c.code, c.json.c_str()); continue; }
      CHECK(close(c.j.num("result.volume"), o.want)); CHECK(close(volumeToldUnit(out, c), o.want, 1e-6)); CHECK(close(c.j.num("b.volume"), vBall, 1e-9));
      if (!close(c.j.num("result.volume"), o.want)) std::printf("  Rhino's box and ball (%s) %s: %.12g for %.12g\n", t.c_str(), o.op, c.j.num("result.volume"), o.want); } }
  gone(out);
}

// ---- edges cut off flat (`geonel chamfer`), on the box of Rhino 8, 0..10
static void testChamfer() {
  const fs::path dir = g_dir.parent_path().parent_path() / "samples" / "geonel"; const std::string out = file("chamfer.step"), B = u8(dir / "rhino8_box_mm.step");
  auto solved = [&](const char* what, std::vector<std::string> a, double want, long long faces) { gone(out); a.insert(a.begin(), {"chamfer", out, B}); const Call c = call(a); size_t n = 0; const double back = c.code == 0 && there(out) ? volumeOfFile(out, &n) : -1; const bool ok = c.code == 0 && c.j.get("status") == "solved" && close(c.j.num("result.volume"), want, 1e-9) && close(back, want, 1e-6) && n == 1 && c.j.num("result.faces") == (double)faces; CHECK(ok); if (!ok) std::printf("  %s: exit %d, volume %.12g for %.12g, in the file %.12g: %s\n", what, c.code, c.j.num("result.volume"), want, back, c.json.c_str()); return c; };
  { const Call c = solved("one edge", {"--distance", "2", "--near", "10,10,5"}, 1000 - 20, 7); CHECK(c.json.find("\"beyond\"") == std::string::npos && c.j.get("warnings").empty()); } solved("a distance of its own", {"--edge", "3:1.5"}, 1000 - 11.25, 7);
  // all twelve: the inner box, six slabs, twelve prisms, and at each corner the tetrahedron between the three
  solved("all edges, flat corners", {"--distance", "1", "--all"}, 1000 - 12 * 0.5 * 8 - 8 * (1 - 1.0 / 6), 26);
  // wider than the side: what is left is a prism on a triangle, two faces are gone. That is told
  { const Call c = solved("wider than the side", {"--distance", "12", "--near", "10,10,5"}, 10 * 0.5 * 8 * 8, 5); const std::string w = c.j.get("warnings"); const bool ok = c.json.find("\"beyond\": {\"wider\": true, \"swallowed\": 2") != std::string::npos && w.find("wider than the face") != std::string::npos && w.find("2 face(s) are gone") != std::string::npos; CHECK(ok); if (!ok) std::printf("  told: %s\n", c.json.c_str()); }
  auto no = [&](const char* what, std::vector<std::string> a, int exit) { gone(out); const Call c = call(a); const bool ok = c.code == exit && !there(out); CHECK(ok); if (!ok) std::printf("  %s: exit %d for %d: %s\n", what, c.code, exit, c.json.c_str()); };
  no("nothing is left", {"chamfer", out, B, "--distance", "25", "--near", "10,10,5"}, 1); no("which edges", {"chamfer", out, B, "--distance", "1"}, 4); no("no distance", {"chamfer", out, B, "--all"}, 4); no("distance 0", {"chamfer", out, B, "--all", "--distance", "0"}, 4); no("a radius", {"chamfer", out, B, "--all", "--distance", "1", "--radius", "1"}, 4); no("--distance elsewhere", {"fillet", out, B, "--all", "--radius", "1", "--distance", "1"}, 4); no("no such edge", {"chamfer", out, B, "--distance", "1", "--edge", "12"}, 4); no("two distances", {"chamfer", out, B, "--edge", "1:1,1:2"}, 4); no("not solved exactly", {"chamfer", out, B, "--distance", "1", "--all", "--engine", "exact"}, 4);
  gone(out);
}
// ---- edges rounded (geonel/fillet.hpp by `geonel fillet`) and their numbers (`geonel edges`), on files of Rhino 8
static void testFillet() {
  const fs::path dir = g_dir.parent_path().parent_path() / "samples" / "geonel"; if (!fs::exists(dir / "rhino8_box_mm.step")) { CHECK(false); std::printf("  no samples/geonel beside build/\n"); return; }
  auto P = [&](const std::string& n) { return u8(dir / ("rhino8_" + n + ".step")); }; const std::string out = file("fillet.step"), B = P("box_mm"); auto rem = [](double r) { return (1 - PI / 4) * r * r; };
  auto solved = [&](const char* what, std::vector<std::string> a, double want, long long faces) { gone(out); a.insert(a.begin(), {"fillet", out}); const Call c = call(a); size_t n = 0; const double back = c.code == 0 && there(out) ? volumeOfFile(out, &n) : -1; const bool ok = c.code == 0 && c.j.get("status") == "solved" && close(c.j.num("result.volume"), want, 1e-9) && close(back, want, 1e-6) && n == 1 && (faces < 0 || c.j.num("result.faces") == (double)faces); CHECK(ok); if (!ok) std::printf("  %s: exit %d, volume %.12g for %.12g, in the file %.12g: %s\n", what, c.code, c.j.num("result.volume"), want, back, c.json.c_str()); };
  auto no = [&](const char* what, std::vector<std::string> a, int exit, const std::string& sub) { gone(out); const Call c = call(a); const bool ok = c.code == exit && (sub.empty() || c.j.get("sub") == sub) && !there(out); CHECK(ok); if (!ok) std::printf("  %s: exit %d for %d: %s\n", what, c.code, exit, c.json.c_str()); };
  const double r = 1, x = 10 - 2 * r, all = x * x * x + 6 * r * x * x + 3 * PI * r * r * x + 4 * PI * r * r * r / 3;  // (the box is 0..10)
  solved("one edge by a point", {B, "--radius", "2", "--near", "10,10,5"}, 1000 - 10 * rem(2), 7); solved("one edge by number", {B, "--radius", "2", "--edge", "3"}, 1000 - 10 * rem(2), 7); solved("a radius of its own", {B, "--edge", "3:1.5"}, 1000 - 10 * rem(1.5), 7);
  solved("all edges", {B, "--radius", "1", "--all"}, all, 26); solved("all convex edges", {B, "--radius", "1", "--convex"}, all, 26); solved("a point with negative numbers", {B, "--radius", "1", "--near", "-1,-1,5"}, 1000 - 10 * rem(1), 7);
  { const double R = 11, q = 2, ring = q * q * 2 * PI * (R + q / 2) - PI * q * q / 4 * 2 * PI * (R + q - 4 * q / (3 * PI)); solved("the rim of a hole", {P("cut_drilled"), "--radius", "2", "--near", "0,11,20"}, 192000 - PI * 121 * 40 - ring, -1); }
  { const Call c = call({"edges", B}); CHECK(c.code == 0); size_t n = 0; for (size_t i = 0; (i = c.json.find("\"kind\": \"convex\", \"angle\": 90", i)) != std::string::npos; ++i) ++n; CHECK(n == 12); const Call d = call({"edges", B, "--near", "10,10,5"}); const size_t m = d.json.find("\"middle\": [10, 10, 5]"), e = d.json.find("\"edge\": ", d.json.find("\"edge\": ") + 1); CHECK(d.code == 0 && m != std::string::npos && m < e); }
  // a narrow face between two edges is used up: the shape is given, and that is told
  { std::vector<int> e; const Call c = call({"edges", B}); for (const char* m : {"\"middle\": [10, 0, 5]", "\"middle\": [10, 10, 5]"}) { const size_t at = c.json.find(m); CHECK(at != std::string::npos); if (at == std::string::npos) return; e.push_back(std::atoi(c.json.c_str() + c.json.rfind("\"edge\": ", at) + 8)); }
    const double R = 7; double gone = 0; const int N = 20000; for (int k = 0; k < N; ++k) { const double y = 5 * (k + .5) / N; gone += 2 * (R - std::sqrt(R * R - (R - y) * (R - y))) * 5 / N; }  // (either round up to the middle of the face)
    const Call d = call({"fillet", out, B, "--radius", "7", "--edge", std::to_string(e[0]) + "," + std::to_string(e[1]), "--force"}); const bool ok = d.code == 0 && close(d.j.num("result.volume"), 1000 - 10 * gone, 1e-6) && d.json.find("\"ridges\": [[") != std::string::npos && d.j.get("warnings").find("sharp line") != std::string::npos; CHECK(ok); if (!ok) std::printf("  a ridge: exit %d, volume %.12g for %.12g: %s\n", d.code, d.j.num("result.volume"), 1000 - 10 * gone, d.json.c_str());
    const Call f = call({"fillet", out, B, "--radius", "2", "--edge", std::to_string(e[0]), "--force"}); CHECK(f.code == 0 && f.json.find("\"ridges\"") == std::string::npos); }
  // a ball wider than the flat strip of a chamfer goes over it, as if the strip was not there, and that is told
  { const std::string cut = file("strip.step"); gone(cut); CHECK(call({"chamfer", cut, B, "--distance", "0.5", "--near", "10,10,5"}).code == 0); const Call d = call({"fillet", out, cut, "--radius", "2", "--near", "10,9.5,5", "--force"}); const bool ok = d.code == 0 && close(d.j.num("result.volume"), 1000 - 10 * rem(2), 1e-9) && d.json.find("\"swallowed\": 1") != std::string::npos && d.json.find("the round is wider than the face beside the edge") != std::string::npos; CHECK(ok); if (!ok) std::printf("  over a strip: %s\n", d.json.c_str()); gone(cut); }
  // refused: the radii told instead do what they say, and nothing is written meanwhile
  { gone(out); const Call c = call({"fillet", out, B, "--radius", "6", "--all"}); CHECK(c.code == 1 && !there(out) && c.j.get("status") == "refused" && c.json.find("\"fits\": {\"together\": true") != std::string::npos); size_t n = 0; for (size_t i = 0; (i = c.json.find("\"asked\": 6, \"radius\": 4.9", i)) != std::string::npos; ++i) ++n; CHECK(n == 12); if (n != 12) std::printf("  %s\n", c.json.c_str()); const size_t at = c.json.find("\"radius\": 4.9"); const std::string s = at == std::string::npos ? "0" : c.json.substr(at + 10, c.json.find('}', at) - at - 10); const double q = std::atof(s.c_str()), y = 10 - 2 * q; if (q > 0) solved("the radius told", {B, "--radius", s, "--all"}, y * y * y + 6 * q * y * y + 3 * PI * q * q * y + 4 * PI * q * q * q / 3, -1);
    const Call d = call({"fillet", out, B, "--radius", "6", "--all", "--no-fit", "--force"}); CHECK(d.code == 1 && d.json.find("\"fits\"") == std::string::npos); }
  // a radius that changes along one edge: a box of 10, by the formula of a cone between two planes
  { gone(out); const Call c = call({"fillet", out, B, "--radius", "1", "--radius-to", "3", "--edge", "0"}); CHECK(c.code == 0 && there(out)); const double v = c.j.num("result.volume"), a = (1 - 3.14159265358979 / 4) * 10 * (1 + 3 + 9) / 3; CHECK(v < 1000 && std::fabs(1000 - v - a) < 0.02 * a); }
  no("--radius-to for all edges", {"fillet", out, B, "--radius", "1", "--radius-to", "3", "--all", "--force"}, 4, ""); no("--radius-to elsewhere", {"many", "union", out, B, "--radius-to", "3"}, 4, ""); no("--radius-to too large", {"fillet", out, B, "--radius", "1", "--radius-to", "12", "--edge", "0", "--force"}, 1, "");
  no("--no-fit elsewhere", {"many", "union", out, B, "--no-fit"}, 4, "");
  no("which edges", {"fillet", out, B, "--radius", "1"}, 4, ""); no("no radius", {"fillet", out, B, "--all"}, 4, ""); no("radius 0", {"fillet", out, B, "--all", "--radius", "0"}, 4, ""); no("radius nan", {"fillet", out, B, "--all", "--radius", "nan"}, 4, ""); no("no such edge", {"fillet", out, B, "--radius", "1", "--edge", "12"}, 4, ""); no("no concave edge", {"fillet", out, B, "--radius", "1", "--concave"}, 4, "");
  no("not a list", {"fillet", out, B, "--radius", "1", "--edge", "1,,2"}, 4, ""); no("not a point", {"fillet", out, B, "--radius", "1", "--near", "1,2"}, 4, ""); no("two radii", {"fillet", out, B, "--edge", "1:1,1:2"}, 4, ""); no("too large", {"fillet", out, B, "--radius", "6", "--all"}, 1, ""); no("--radius elsewhere", {"many", "union", out, B, "--radius", "1"}, 4, ""); no("no such solid", {"fillet", out, B, "--radius", "1", "--all", "--solid-a", "3"}, 2, ""); no("not solved exactly", {"fillet", out, B, "--radius", "1", "--all", "--engine", "exact"}, 4, "");
  gone(out);
}

// ---- more than two solids, and a cut by surfaces that do not close. The volumes of the cuts are Rhino 8's own (BooleanSplit)
static void testManyAndSplit() {
  const fs::path dir = g_dir.parent_path().parent_path() / "samples" / "geonel"; if (!fs::exists(dir / "rhino8_cut_box.step")) { CHECK(false); std::printf("  no samples/geonel beside build/\n"); return; }
  auto P = [&](const std::string& n) { return u8(dir / ("rhino8_" + n + ".step")); }; const std::string out = file("many.step");
  auto parts = [](const Call& c) { std::vector<double> v; size_t i = c.json.find("\"parts\": ["); if (i == std::string::npos) return v; const size_t e = c.json.find(']', i); while ((i = c.json.find("\"volume\": ", i)) != std::string::npos && i < e) { i += 10; v.push_back(std::atof(c.json.c_str() + i)); } std::sort(v.begin(), v.end()); return v; };
  auto solved = [&](const char* what, std::vector<std::string> a, size_t solids, double want, double rel = 1e-9) { gone(out); a.push_back("--check"); const Call c = call(a); CHECK(c.code == 0 && c.j.get("status") == "solved"); size_t n = 0; const double back = there(out) ? volumeOfFile(out, &n) : -1;
    const bool ok = c.code == 0 && close(c.j.num("result.volume"), want, rel) && close(back, want, std::max(rel, 1e-6)) && n == solids && parts(c).size() == solids; CHECK(ok); if (!ok) std::printf("  %s: exit %d, %zu solids in the file, volume %.12g for %.12g: %s\n", what, c.code, n, back, want, c.json.substr(0, 400).c_str()); return parts(c); };
  auto no = [&](const char* what, const std::vector<std::string>& a, int exit, const std::string& sub) { gone(out); const Call c = call(a); const bool ok = c.code == exit && (sub.empty() || c.j.get("sub") == sub) && !there(out); CHECK(ok); if (!ok) std::printf("  %s: exit %d for %d, %s\n", what, c.code, exit, c.json.substr(0, 400).c_str()); };
  const double box = 1000, ball = 4.0 / 3 * PI * 27, cap = PI * 4 * 7 / 3, big = 192000, drilled = 192000 - PI * 121 * 40;  // (box 0..10, a ball through one face of it; the block -40..40 x -30..30 x -20..20, a hole of radius 11)
  solved("union of three", {"many", "union", out, P("box_mm"), P("ball_mm"), P("box_mm")}, 1, box + cap); solved("the block less two", {"many", "difference", out, P("cut_box"), "--with", P("box_mm"), P("ball_mm")}, 1, big - box - cap);
  solved("common to three", {"many", "intersection", out, P("cut_box"), P("box_mm"), P("ball_mm")}, 1, ball - cap); solved("two, each in the block", {"many", "intersection", out, P("box_mm"), P("ball_mm"), "--with", P("cut_box")}, 2, box + ball);
  { gone(out); const Call c = call({"many", "difference", out, P("box_mm"), "--with", P("cut_box")}); CHECK(c.code == 0 && c.j.get("status") == "empty" && !there(out)); }
  solved("union of one: itself", {"many", "union", out, P("box_mm")}, 1, box); solved("two units", {"many", "union", out, P("box_mm"), P("ball_m")}, 1, box + cap); no("many with an open surface", {"many", "union", out, P("box_mm"), P("cut_plane")}, 2, "");
  const struct { const char *a, *b; double less, more; } cuts[] = {{"box", "plane", 81600, 110400},
    {"box", "tilted", 84960.075, 107039.925},
    {"box", "wave", 86102.8817, 105897.1183},
    {"box", "bent", 82250.55521, 109749.4448},
    {"box", "tube", 21237.16634, 170762.8337},
    {"drilled", "plane", 75137.74391, 101656.9476},
    {"drilled", "tilted", 77357.4201, 99437.27121},
    {"drilled", "wave", 79952.37975, 96842.31173},
    {"drilled", "bent", 75974.35593, 100820.3356},
    {"drilled", "tube", 6031.857895, 170762.8337},
    {"sphere", "plane", 38615.4097, 53336.91288},
    {"sphere", "tilted", 40657.65824, 51294.66476},
    {"sphere", "wave", 40288.85822, 51663.46529},
    {"sphere", "bent", 34821.67646, 57130.64272},
    {"sphere", "tube", 27081.03131, 64871.29127}};
  for (const auto& k : cuts) { const std::string what = std::string(k.a) + " cut by " + k.b; const double v = std::string(k.a) == "box" ? big : std::string(k.a) == "drilled" ? drilled : 4.0 / 3 * PI * 28 * 28 * 28;
    const std::string A = P(std::string("cut_") + k.a), B = P(std::string("cut_") + k.b); const std::vector<double> all = solved(what.c_str(), {"split", out, A, "--with", B}, 2, v); if (all.size() != 2) continue;
    CHECK(std::fabs(all[0] - k.less) < 3e-6 * v && std::fabs(all[1] - k.more) < 3e-6 * v);  // (Rhino: with its tolerance of 0.001 mm)
    if (!(std::fabs(all[0] - k.less) < 3e-6 * v)) std::printf("  %s: %.12g, %.12g for Rhino's %.12g, %.12g\n", what.c_str(), all[0], all[1], k.less, k.more);
    double sum = 0; std::vector<double> two; for (const char* side : {"front", "back"}) { gone(out); const Call c = call({"split", out, A, "--with", B, "--keep", side}); CHECK(c.code == 0); two.push_back(c.j.num("result.volume")); sum += two.back(); } CHECK(close(sum, v, 1e-9)); std::sort(two.begin(), two.end()); CHECK(close(two[0], all[0], 1e-9)); }
  { gone(out); const Call c = call({"split", out, P("cut_box"), "--with", P("cut_plane"), "--keep", "front"}); CHECK(close(c.j.num("result.volume"), 17.0 * 4800)); }  // (above z = 3, where the normal points)
  solved("two cutters", {"split", out, P("cut_drilled"), "--with", P("cut_plane"), P("cut_bent")}, 4, drilled); solved("two solids, one cutter that misses one", {"split", out, P("cut_box"), P("box_mm"), "--with", P("cut_bent")}, 4, big + box);
  solved("a solid as the cutter", {"split", out, P("box_mm"), "--with", P("ball_mm")}, 2, box); solved("not cut: whole", {"split", out, P("box_mm"), "--with", P("cut_wave"), "--keep", "all"}, 2, box);
  no("a surface that ends inside", {"split", out, P("cut_box"), "--with", P("cut_short")}, 1, "open"); no("--keep what", {"split", out, P("cut_box"), "--with", P("cut_plane"), "--keep", "left"}, 4, ""); no("no cutter", {"split", out, P("cut_box")}, 4, ""); no("--keep without split", {"many", "union", out, P("box_mm"), P("ball_mm"), "--keep", "front"}, 4, "");
  gone(out);
}

// ---- what is refused, and what is no input
static void testRefused() {
  const std::string out = file("out.step"); gone(out);
  // two boxes that touch along an edge only: their union is no solid there. The exact engine refuses it; the fast one (the default) leaves both as they are and says so
  const std::string E1 = file("edge1.step"), E2 = file("edge2.step");
  writeText(E1, stepOf(box(q(1), 0, 0, 0, 1, 1, 1), MM)); writeText(E2, stepOf(box(q(1), 1, 1, 0, 2, 2, 1), MM));
  { const Call c = call({E1, E2, "union", out, "--engine", "exact"}); CHECK(c.code == 1); CHECK(c.j.get("status") == "refused"); CHECK(c.j.get("kind") == "not_a_solid"); CHECK(c.j.get("written") == "false"); CHECK(!c.j.get("why").empty()); CHECK(!there(out));
    if (c.code != 1) std::printf("  boxes along an edge: exit %d %s\n", c.code, c.json.c_str());
    const geonelbool::Result h = geonelbool::run({E1, E2, "union", out, "--engine", "exact"}); CHECK(h.code == 1); CHECK(h.human.find("REFUSED [not_a_solid]") != std::string::npos); CHECK(h.human.find("Nothing was written") != std::string::npos); }
  { const Call c = call({E1, E2, "intersection", out}); CHECK(c.code == 0); CHECK(c.j.get("status") == "empty"); CHECK(!there(out)); }
  // a refusal leaves an output that was there as it was (also with --force)
  { writeText(out, "kept"); const Call c = call({E1, E2, "union", out, "--force", "--engine", "exact"}); CHECK(c.code == 1); CHECK(readText(out) == "kept");
    const Call d = call({E1, E2, "intersection", out, "--force"}); CHECK(d.code == 0); CHECK(d.j.get("status") == "empty"); CHECK(readText(out) == "kept"); gone(out); }
  { const Call c = call({E1, E2, "union", out}); CHECK(c.code == 0); CHECK(c.j.get("status") == "solved"); CHECK(c.json.find("only touch along an edge or in a point") != std::string::npos); CHECK(there(out)); CHECK(close(volumeOfFile(out), 2, 1e-9)); gone(out); }
  CHECK(leftBehind() == 0);
}
// ---- --contacts: a result that touches itself, only where it is asked for, with the places
static void testContacts() {
  const std::string out = file("out.step"), A = file("ct_box.step"), H = file("ct_hole.step"), S = file("ct_ball.step"), E = file("ct_edge.step"), F = file("ct_bent.step"); gone(out); const auto at = [](double x, double y, double z) { geonel::Frame f; f.o = {x, y, z}; return f; };
  const auto put = [](const std::string& f, geonel::Solid s) { s.unit = "millimetre"; s.unitInMetres = 1e-3; writeText(f, geonel::writeStep(s)); }; put(A, geonel::makeBox({0, 0, 0}, {20, 20, 20})); put(H, geonel::makeCylinder(at(5, 10, -5), 5, 30)); put(S, geonel::makeSphere(at(10, 10, 26), 6)); put(E, geonel::makeBox({20, 20, 0}, {25, 25, 20}));
  const double pi = std::acos(-1.0); const auto times = [](const std::string& s, const std::string& w) { int n = 0; for (size_t i = 0; (i = s.find(w, i)) != std::string::npos; ++i) ++n; return n; };
  { const Call c = call({A, H, "difference", out, "--engine", "fast"}); CHECK(c.code == 1); CHECK(!there(out)); CHECK(c.json.find("contacts") == std::string::npos); }
  { const Call c = call({A, H, "difference", out, "--contacts"}); CHECK(c.code == 0); CHECK(close(c.j.num("result.volume"), 8000 - 500 * pi)); CHECK(times(c.json, "\"type\": \"line\"") == 1); CHECK(times(c.json, "{\"solid\"") == 2); CHECK(there(out)); const auto back = geonel::readStep(readText(out)); CHECK(back.size() == 1 && back[0].ok && close(back[0].volume, 8000 - 500 * pi, 1e-9)); if (c.code) std::printf("  %s\n", c.json.c_str()); gone(out); }
  { const Call c = call({A, S, "union", out, "--contacts"}); CHECK(c.code == 0); CHECK(close(c.j.num("result.volume"), 8000 + 288 * pi)); CHECK(times(c.json, "\"type\": \"point\"") == 1); size_t n = 0; CHECK(there(out)); volumeOfFile(out, &n); CHECK(n == 2); gone(out); }
  { const Call c = call({A, H, "intersection", out, "--contacts"}); CHECK(c.code == 0); CHECK(c.json.find("\"contacts\": []") != std::string::npos); gone(out); }  // nothing touches: said as an empty list
  { const Call c = call({A, E, "union", out, "--contacts"}); CHECK(c.code == 0); CHECK(close(c.j.num("result.volume"), 8500)); CHECK(times(c.json, "\"type\": \"line\"") == 1); CHECK(times(c.json, "\"contacts_complete\": true") == 1); CHECK(c.json.find("only touch along an edge or in a point") != std::string::npos); if (c.code) std::printf("  %s\n", c.json.c_str()); gone(out); }  // two boxes along an edge: two solids, and the edge
  { geonel::Frame z; put(F, geonel::makePrism(z, {{0, 0}, {10, 0}, {10, 15}, {20, 15}, {20, 10}, {30, 10}, {30, 20}, {0, 20}}, {}, 0, 5)); put(E, geonel::makeBox({10, 0, 0}, {20, 10, 5})); const Call c = call({F, E, "union", out, "--contacts"}); CHECK(c.code == 0); CHECK(times(c.json, "\"contacts_complete\": false") == 1); gone(out); }  // not every place told: given all the same, and said
  for (const std::vector<std::string>& a : std::vector<std::vector<std::string>>{{A, H, "difference", out, "--contacts", "--engine", "exact"}, {"info", A, "--contacts"}, {"many", "union", out, A, H, "--contacts"}, {"fillet", out, A, "--radius", "1", "--all", "--contacts"}}) { const Call c = call(a); CHECK(c.code == 4); CHECK(!there(out)); }
  CHECK(leftBehind() == 0);
}
static void testInputs() {
  const std::string A = file("box_mm.step"), C = file("cyl_mm.step"), out = file("out.step"); gone(out);
  const std::string good = readText(A);
  auto expect = [&](const char* what, const std::vector<std::string>& args, int code, const char* status, const char* sub = nullptr) {
    const Call c = call(args); const bool ok = c.code == code && c.j.get("status") == status && (!sub || c.j.get("sub") == sub);
    CHECK(ok); if (!ok) std::printf("  %s: exit %d (want %d) %s\n", what, c.code, code, c.json.c_str()); CHECK(c.j.get("written") != "true"); CHECK(!there(out)); };
  // -- files that are no input: exit 2
  const std::string G = file("garbage.step"), H = file("header_only.step"), T = file("truncated.step"), Z = file("empty.step"), N = file("nosolid.step"), P = file("moved_point.step"), BIN = file("binary.step");
  writeText(G, "this is not a STEP file\n"); writeText(Z, "");
  writeText(H, "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('x','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\nENDSEC;\nEND-ISO-10303-21;\n");
  writeText(N, "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\nEND-ISO-10303-21;\n");
  writeText(T, good.substr(0, good.size() / 2));
  { std::string b = "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n"; unsigned long long x = 88172645463325252ULL; for (int i = 0; i < 20000; ++i) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; b += (char)(x & 255); } writeText(BIN, b); }
  expect("garbage", {G, C, "union", out}, 2, "unreadable", "file"); expect("garbage as b", {A, G, "union", out}, 2, "unreadable", "file");
  expect("empty file", {Z, C, "union", out}, 2, "unreadable", "file");
  expect("header only", {H, C, "union", out}, 2, "unreadable", "no_solid");
  expect("no solid", {N, C, "union", out}, 2, "unreadable", "no_solid");
  { const Call c = call({T, C, "union", out}); CHECK(c.code == 2); CHECK(c.j.get("status") == "unreadable"); CHECK(!there(out)); if (c.code != 2) std::printf("  truncated: exit %d %s\n", c.code, c.json.c_str()); }
  { const Call c = call({BIN, C, "union", out}); CHECK(c.code == 2); CHECK(!there(out)); if (c.code != 2) std::printf("  bytes: exit %d %s\n", c.code, c.json.c_str()); }
  { const Call c = call({A, C, "union", out, "--max-mb", "1"}); CHECK(c.code == 0); gone(out); std::string big = good; big.resize(1024 * 1024 + 10, ' '); const std::string L = file("large.step"); writeText(L, big);
    expect("too large", {L, C, "union", out, "--max-mb", "1"}, 2, "unreadable", "file"); gone(L); }
  // a solid that the readers refuse: a vertex of the box moved off its planes by a tenth of the box
  { std::string t = good; const std::string key = "VERTEX_POINT"; const size_t v = t.find(key); CHECK(v != std::string::npos);
    bool moved = false;
    if (v != std::string::npos) { const size_t h = t.find('#', v + key.size()); const size_t e = t.find_first_not_of("0123456789", h + 1); const std::string ref = t.substr(h, e - h) + "=CARTESIAN_POINT";
      size_t d = t.find(ref); if (d == std::string::npos) d = t.find(t.substr(h, e - h) + " = CARTESIAN_POINT");
      if (d != std::string::npos) { const size_t open = t.find("(", t.find("(", d) + 1), comma = t.find(",", open); t.replace(open + 1, comma - open - 1, "1.2345"); moved = true; } }
    CHECK(moved); writeText(P, t);
    const Call c = call({P, C, "union", out}); CHECK(c.code == 2); CHECK(c.j.get("status") == "unreadable"); CHECK(c.j.get("kind") == "input_unreadable"); CHECK(c.j.get("which") == "a"); CHECK(!c.j.get("why").empty()); CHECK(!there(out));
    if (c.code != 2) std::printf("  moved point: exit %d %s\n", c.code, c.json.c_str());
    const Call i = call({"info", P}); CHECK(i.code == 0); CHECK(i.json.find("\"read\": false") != std::string::npos); }
  // -- usage: exit 4
  expect("no such file", {file("not_there.step"), C, "union", out}, 4, "usage"); expect("no such file b", {A, file("not_there.step"), "union", out}, 4, "usage");
  expect("a folder", {u8(g_dir), C, "union", out}, 4, "usage");
  expect("operation", {A, C, "minus", out}, 4, "usage"); expect("operation, case", {A, C, "Union", out}, 4, "usage");
  expect("three arguments", {A, C, "union"}, 4, "usage"); expect("five arguments", {A, C, "union", out, "more"}, 4, "usage"); expect("none", {}, 4, "usage");
  expect("unknown option", {A, C, "union", out, "--fast"}, 4, "usage");
  expect("solid out of range", {A, C, "union", out, "--solid-a", "5"}, 4, "usage"); expect("solid b out of range", {A, C, "union", out, "--solid-b", "1"}, 4, "usage");
  expect("solid not a number", {A, C, "union", out, "--solid-a", "-1"}, 4, "usage"); expect("solid not a number", {A, C, "union", out, "--solid-a", "1x"}, 4, "usage"); expect("option without value", {A, C, "union", out, "--solid-a"}, 4, "usage");
  expect("timeout not a number", {A, C, "union", out, "--timeout", "soon"}, 4, "usage"); expect("timeout 0", {A, C, "union", out, "--timeout", "0"}, 4, "usage"); expect("timeout nan", {A, C, "union", out, "--timeout", "nan"}, 4, "usage");
  expect("output folder not there", {A, C, "union", file("no_such_folder/out.step")}, 4, "usage");
  expect("info: no file", {"info"}, 4, "usage"); expect("info: no such file", {"info", file("not_there.step")}, 4, "usage");
  { const Call c = call({"info", G}); CHECK(c.code == 2); }
  { const geonelbool::Result r = geonelbool::run({"--help"}); CHECK(r.code == 0); CHECK(r.human.find("usage:") != std::string::npos); }
  // -- the output is there already
  { writeText(out, "old"); const Call c = call({A, C, "difference", out}); CHECK(c.code == 4); CHECK(c.j.get("status") == "usage"); CHECK(readText(out) == "old");
    const Call d = call({A, C, "difference", out, "--force"}); CHECK(d.code == 0); CHECK(d.j.get("written") == "true"); CHECK(close(volumeOfFile(out), 1000 - PI * 40, 1e-6));
    // (the output may not be an input, also with --force)
    const std::string copy = file("copy.step"); writeText(copy, good); const Call e = call({copy, C, "difference", copy, "--force"}); CHECK(e.code == 4); CHECK(readText(copy) == good);
    const Call f = call({A, copy, "union", copy, "--force"}); CHECK(f.code == 4); CHECK(readText(copy) == good); gone(out); gone(copy); }
  // -- a file of two solids, and the choice of one; a name with other letters than ASCII and a blank
  { const std::string two = file("two.step"), FAR_ = file("far_mm.step"); gone(two); const Call c = call({A, FAR_, "union", two}); CHECK(c.code == 0);
    const Call i = call({"info", two}); CHECK(i.code == 0); CHECK(i.j.get("solids") == "2"); CHECK(i.j.get("read") == "2");
    const geonelbool::Result ih = geonelbool::run({"info", two}); CHECK(ih.human.find("2 solid(s)") != std::string::npos); CHECK(ih.human.find("[1]") != std::string::npos);
    const Call n = call({"info", two, "--no-read"}); CHECK(n.code == 0); CHECK(n.json.find("\"volume\"") == std::string::npos);
    // (which of the two is the small box is not promised: the two differences together tell)
    double v[2] = {0, 0}; for (int k = 0; k < 2; ++k) { gone(out); const Call d = call({two, C, "difference", out, "--solid-a", std::to_string(k)}); CHECK(d.code == 0); v[k] = d.j.num("result.volume"); }
    CHECK(close(std::max(v[0], v[1]), 1000 - PI * 40)); CHECK(close(std::min(v[0], v[1]), 1.0)); gone(out);
    const fs::path sub = g_dir / fs::u8path(u8"日本語 フォルダ"); fs::create_directories(sub);
    const std::string a2 = u8(sub / fs::u8path(u8"箱 a.step")), o2 = u8(sub / fs::u8path(u8"結果 out.step")); writeText(a2, good); gone(o2);
    const Call u = call({a2, C, "difference", o2}); CHECK(u.code == 0); CHECK(there(o2)); CHECK(close(volumeOfFile(o2), 1000 - PI * 40, 1e-6)); CHECK(u.j.get("out") == o2); }
  CHECK(leftBehind() == 0);
}

// ---- the table of kinds
static void testClassify() {
  auto is = [](Phase ph, const char* stage, const char* why, const char* cat, const char* sub) { const geonel::RefusalKind c = classify(ph, stage, why); const bool ok = std::string(c.cat) == cat && std::string(c.sub) == sub; CHECK(ok); if (!ok) std::printf("  '%s' -> %s/%s (want %s/%s)\n", why, c.cat, c.sub, cat, sub); };
  is(Phase::Boolean, "unsupported", "unsupported: trimmed B-rep: two parts of the result touch along an edge (the result is not a solid there)", "not_a_solid", "");
  is(Phase::Boolean, "unsupported", "unsupported: trimmed B-rep: the points of a surface of one solid on an edge of the other: patch arrangement: section outline (unsupported): the common points of three patches: the search ran out of its budget", "budget", "");
  is(Phase::Boolean, "unsupported", "unsupported: trimmed B-rep: the points of a surface of one solid on an edge of the other: patch arrangement: section outline (unsupported): the common points of three patches: two of the three curves touch (no proof at the smallest box)", "near_contact", "");
  is(Phase::Boolean, "unsupported", "unsupported: trimmed B-rep: two vertices on one edge cannot be told apart (four surfaces through one point: a plane through a vertex)", "near_contact", "");
  is(Phase::Boolean, "unsupported", "unsupported: trimmed B-rep: flush faces: a tangent edge along a face or an edge of the other solid (not yet)", "unsupported_config", "flush");
  is(Phase::Boolean, "unsupported", "unsupported: trimmed B-rep: the end of a tangent edge at a point of four or more planes (not yet)", "unsupported_config", "tangent");
  is(Phase::Boolean, "unsupported", "unsupported: trimmed B-rep: the points of a surface of one solid on an edge of the other: patch arrangement: section outline (unsupported): the common points of three patches: one lies on an edge of a patch", "unsupported_config", "patch_border");
  is(Phase::Boolean, "unsupported", "unsupported: trimmed B-rep: the edges of a face do not close up at a vertex (2 leave it, 1 arrive)", "internal", "check");
  is(Phase::Boolean, "internal", "internal: anything at all (not yet)", "internal", "");
  is(Phase::Boolean, "unsupported", "a text that no rule knows", "other", "");
  is(Phase::Boolean, "unsupported", "unsupported: one entrance: the first solid is of the engine so far, the second a B-rep of trimmed faces, and the first cannot be made one: as a B-rep of trimmed faces: a tangent edge (not yet)", "input_unreadable", "mixed");
  is(Phase::Read, "", "an edge where its two faces touch (a tangent edge) | with tangent edges: a tangent edge between two free-form surfaces (not yet)", "input_unreadable", "tangent_freeform");
  is(Phase::Read, "", "an edge where its two faces touch (a tangent edge) | with tangent edges: the surfaces along the tangent edges would have to move by 0.1 to touch exactly (the tolerance is 0.01)", "input_unreadable", "tangent");
  is(Phase::Read, "", "a point of an edge is not on the surfaces of its two faces (within the tolerance) (distances 1 and 2, tolerance 3; B_SPLINE_SURFACE and PLANE) | with tangent edges: a vertex where 4 surfaces meet: the surfaces do not pass through one point", "input_unreadable", "accuracy");
  is(Phase::Read, "", "a surface of the file's own kind OFFSET_SURFACE (not yet)", "input_unreadable", "freeform");
  is(Phase::Read, "", "a torus that reaches its axis (not yet)", "input_unreadable", "unsupported");
  is(Phase::Read, "", "a text that no rule knows", "input_unreadable", "other");
  is(Phase::Read, "internal", "whatever", "internal", "");
  is(Phase::Write, "unsupported", "unsupported: trimmed B-rep, STEP out: a face with a part that no ring bounds", "output_refused", "");
  for (const char* c : {"input_unreadable", "near_contact", "unsupported_config", "not_a_solid", "budget", "timeout", "output_refused", "internal", "other"}) CHECK(std::string(geonel::label(c)) != "refused");
}

// ---- random pairs against the volumes by formula
static void testRandom() {
  std::mt19937 rng(20261222); const std::string A = file("ra.step"), B = file("rb.step"), out = file("out.step");
  auto pick = [&](int lo, int hi) { return (long long)std::uniform_int_distribution<int>(lo, hi)(rng); };
  int solved = 0, refused = 0;
  for (int it = 0; it < RANDOM_N; ++it) {
    // two boxes with corners in sixteenths, overlapping in general position (no face of one in a plane of the other)
    long long a0[3], a1[3], b0[3], b1[3]; double va = 1, vb = 1, vi = 1;
    for (int c = 0; c < 3; ++c) { a0[c] = 2 * pick(0, 40); a1[c] = a0[c] + 2 * pick(20, 80); b0[c] = 2 * pick((int)(a0[c] / 2) - 30, (int)(a1[c] / 2) - 5) + 1; b1[c] = b0[c] + 2 * pick(20, 80);
      va *= (a1[c] - a0[c]) / 16.0; vb *= (b1[c] - b0[c]) / 16.0; vi *= std::max(0.0, (double)(std::min(a1[c], b1[c]) - std::max(a0[c], b0[c])) / 16.0); }
    const Q s = q(1, 16); writeText(A, stepOf(box(s, a0[0], a0[1], a0[2], a1[0], a1[1], a1[2]), MM)); writeText(B, stepOf(box(s, b0[0], b0[1], b0[2], b1[0], b1[1], b1[2]), MM));
    const struct { const char* op; double want; } ops[3] = {{"union", va + vb - vi}, {"intersection", vi}, {"difference", va - vi}};
    for (const auto& o : ops) { gone(out); const Call c = call({A, B, o.op, out});
      if (c.code == 1) { ++refused; CHECK(!there(out)); continue; }  // (a refusal is no failure; a wrong volume is)
      CHECK(c.code == 0); if (c.code != 0) { std::printf("  random boxes %d %s: exit %d %s\n", it, o.op, c.code, c.json.c_str()); continue; }
      ++solved;
      if (o.want <= 0) { CHECK(c.j.get("status") == "empty"); CHECK(!there(out)); continue; }
      CHECK(c.j.get("status") == "solved"); CHECK(close(c.j.num("result.volume"), o.want)); CHECK(close(volumeToldUnit(out, c), o.want, 1e-6));
      if (!close(c.j.num("result.volume"), o.want)) std::printf("  random boxes %d %s: %.12g for %.12g\n", it, o.op, c.j.num("result.volume"), o.want); }
    // a hole along z through the first box, inside its cross-section
    const long long cx = a0[0] + (a1[0] - a0[0]) / 2 + 1, cy = a0[1] + (a1[1] - a0[1]) / 2 - 1, r = pick(3, 9);
    writeText(B, stepOf(cylZ(s, q(cx), q(cy), q(r), q(a0[2] - 5), q(a1[2] + 7)), MM));
    const double h = (a1[2] - a0[2]) / 16.0, rr = r / 16.0, vh = PI * rr * rr * h, vc = PI * rr * rr * (h + 12 / 16.0);
    const struct { const char* op; double want; } hops[3] = {{"union", va + vc - vh}, {"intersection", vh}, {"difference", va - vh}};
    for (const auto& o : hops) { gone(out); const Call c = call({A, B, o.op, out});
      if (c.code == 1) { ++refused; CHECK(!there(out)); continue; }
      CHECK(c.code == 0); if (c.code != 0) { std::printf("  random hole %d %s: exit %d %s\n", it, o.op, c.code, c.json.c_str()); continue; }
      ++solved; CHECK(close(c.j.num("result.volume"), o.want)); CHECK(close(volumeToldUnit(out, c), o.want, 1e-6));
      if (!close(c.j.num("result.volume"), o.want)) std::printf("  random hole %d %s: %.12g for %.12g\n", it, o.op, c.j.num("result.volume"), o.want); }
  }
  gone(out); std::printf("  random: %d solved, %d refused\n", solved, refused); CHECK(solved > 0); CHECK(leftBehind() == 0);
}

// ---- the built program: exit codes as the system sees them, the limit of time, arguments of other letters
static int spawn(const std::vector<std::string>& args) {
#ifdef _WIN32
  // (no shell: the program and its arguments as a list. _wspawnv joins them with blanks, so each is put in quotes as
  //  CommandLineToArgvW reads them - none of the arguments of this suite holds a quote or ends in a backslash)
  std::vector<std::wstring> w; w.push_back(L"\"" + fs::u8path(g_exe).wstring() + L"\""); for (const std::string& a : args) w.push_back(L"\"" + fs::u8path(a).wstring() + L"\"");
  std::vector<const wchar_t*> p; for (const std::wstring& x : w) p.push_back(x.c_str()); p.push_back(nullptr);
  return (int)_wspawnv(_P_WAIT, fs::u8path(g_exe).c_str(), p.data());
#else
  std::vector<char*> p; std::string exe = g_exe; p.push_back(&exe[0]); std::vector<std::string> copy = args; for (std::string& a : copy) p.push_back(&a[0]); p.push_back(nullptr);
  const pid_t pid = fork(); if (pid == 0) { if (!std::freopen("/dev/null", "w", stdout)) _exit(126); execv(g_exe.c_str(), p.data()); _exit(127); }
  int st = 0; if (pid < 0 || waitpid(pid, &st, 0) < 0) return -1; return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#endif
}
static void testProcess() {
  const bool have = there(g_exe); CHECK(have); if (!have) { std::printf("  the program is not built: %s (make geonel)\n", g_exe.c_str()); return; }
  const std::string A = file("box_mm.step"), C = file("cyl_mm.step"), B2 = file("ball2_mm.step"), E1 = file("edge1.step"), E2 = file("edge2.step"), out = file("pout.step"); gone(out);
  std::fflush(stdout);
  CHECK(spawn({A, C, "difference", out, "--json"}) == 0); CHECK(there(out)); CHECK(close(volumeOfFile(out), 1000 - PI * 40, 1e-6));
  CHECK(spawn({A, C, "difference", out, "--json"}) == 4); CHECK(spawn({A, C, "difference", out, "--json", "--force", "--check"}) == 0); gone(out);
  CHECK(spawn({E1, E2, "union", out, "--json", "--engine", "exact"}) == 1); CHECK(!there(out)); CHECK(spawn({E1, E2, "union", out, "--json"}) == 0); CHECK(there(out)); gone(out);
  CHECK(spawn({E1, E2, "intersection", out, "--json"}) == 0); CHECK(!there(out));
  CHECK(spawn({file("garbage.step"), C, "union", out, "--json"}) == 2); CHECK(spawn({file("not_there.step"), C, "union", out, "--json"}) == 4); CHECK(spawn({A, C, "plus", out, "--json"}) == 4); CHECK(spawn({"--json"}) == 4); CHECK(spawn({A, C, "union", out, "--json", "--engine", "slow"}) == 4); CHECK(spawn({A, C, "union", out, "--json", "--merge", "some"}) == 4);
  for (const char* e : {"auto", "fast", "exact"}) for (const char* m : {"none", "planes", "all"}) CHECK(spawn({A, C, "union", out, "--json", "--force", "--engine", e, "--merge", m}) == 0); gone(out);
  CHECK(spawn({"info", A, "--json"}) == 0); CHECK(spawn({"--help"}) == 0);
  // the limit of time: a thousandth of a second is not enough for a ball through a face; nothing is written
  CHECK(spawn({A, B2, "difference", out, "--json", "--timeout", "0.001"}) == 3); CHECK(!there(out)); CHECK(leftBehind() == 0);
  // other letters than ASCII and a blank in the names, through the system's own arguments
  { const fs::path sub = g_dir / fs::u8path(u8"日本語 フォルダ"); const std::string a2 = u8(sub / fs::u8path(u8"箱 a.step")), o2 = u8(sub / fs::u8path(u8"結果 p.step")); gone(o2);
    CHECK(spawn({a2, C, "difference", o2, "--json"}) == 0); CHECK(there(o2)); CHECK(close(volumeOfFile(o2), 1000 - PI * 40, 1e-6)); }
}

int main(int argc, char** argv) {
  const fs::path self = fs::absolute(fs::path(argv[0])).lexically_normal().parent_path();
  g_dir = self / "geonel_test"; { std::error_code ec; fs::remove_all(g_dir, ec); } fs::create_directories(g_dir);
#ifdef _WIN32
  g_exe = u8(self / "geonel.exe");
#else
  g_exe = u8(self / "geonel");
#endif
  if (const char* e = std::getenv("GEONEL_EXE")) g_exe = e;
  struct T { const char* name; void (*f)(); };
  const T tests[] = {{"classify", testClassify}, {"known answers, millimetres", [] { testKnown(MM, q(1), "mm"); }}, {"known answers, metres", [] { testKnown(METRE, q(1, 1000), "m"); }}, {"units", testUnits}, {"files written by Rhino 8", testRhinoFiles}, {"many and split", testManyAndSplit}, {"fillet", testFillet}, {"chamfer", testChamfer},
                     {"refused", testRefused}, {"contacts", testContacts}, {"inputs and usage", testInputs}, {"random", testRandom}, {"the built program", testProcess}};
  const std::string only = argc > 1 ? argv[1] : "";
  for (const T& t : tests) { if (!only.empty() && only != t.name) continue; const auto t0 = std::chrono::steady_clock::now(); const int f0 = g_fail; std::printf("== %s\n", t.name); std::fflush(stdout);
    try { t.f(); } catch (const std::exception& e) { ++g_checks; ++g_fail; std::printf("  EXCEPTION %s\n", e.what()); }
    std::printf("   %s (%.1f s)\n", g_fail == f0 ? "ok" : "FAILED", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); }
  std::printf("%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
