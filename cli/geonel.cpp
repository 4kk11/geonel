// geonel — the entrance for someone who uses the kernel: one Boolean of two solids of STEP files, the result written
// as a STEP file. docs/USAGE.md has the same in Japanese, with examples.
//
//   geonel <a.step> <b.step> <union|intersection|difference> <out.step>
//           [--solid-a N] [--solid-b N] [--timeout seconds] [--json] [--check] [--force] [--placed] [--max-mb N]
//           [--engine auto|fast|exact] [--merge none|planes|all] [--contacts]
//   geonel many <union|intersection|difference> <out.step> <a.step>... [--with <b.step>...]
//   geonel split <out.step> <a.step>... --with <cutter.step>... [--keep all|front|back]
//   geonel fillet <out.step> <a.step> --radius R [--edge N[:r],...] [--near x,y,z]... [--all] [--convex] [--concave] [--solid-a N]
//   geonel chamfer <out.step> <a.step> --distance D [--edge N[:d],...] [--near x,y,z]... [--all] [--convex] [--concave] [--solid-a N]
//   geonel edges <file.step> [--solid-a N] [--near x,y,z] [--json]
//   geonel info <file.step> [--json] [--timeout seconds] [--placed] [--no-read] [--max-mb N]
//   geonel classify            (for the tables: lines "phase<TAB>stage<TAB>text" on stdin -> "kind<TAB>sub")
//   geonel --help
//
// difference: a - b. A file with several solids: --solid-a / --solid-b choose one (default 0; `info` lists them).
// The two files must state the same unit of length; the result is written in that unit, the numbers as they are.
//
// --contacts: a result that touches itself in lines or points is given too, and the places are told (geonel/contact.hpp;
// the fast engine only). Without it such a result is refused.
//
// many: ALL solids of the files (geonel/many.hpp; the fast engine only). union: of everything given. difference: each
// solid of the files before --with, without any solid of the files after it. intersection: what is common to all solids;
// with --with: of each solid before it what lies in some solid after it. <out.step> may hold several solids.
//
// split: every solid of the files before --with, cut by the open surfaces (surfaces, polysurfaces that do not close) and
// the solids of the files after it (geonel/split.hpp). All parts go into <out.step>, each a closed solid; --keep front:
// only those on the side to which the normals of the cutter point, back: only the others. A surface that ends inside
// the solid does not cut it: refused (sub "open").
//
// fillet: edges of one solid rounded by a ball of a constant radius (geonel/fillet.hpp), in the unit of the file. Which:
// --edge by number (N:r with a radius of its own), --near the sharp edge nearest to a point, --all sharp ones, all --convex
// or all --concave ones; these add up. An edge brings those it goes on to smoothly. edges: the numbers, kinds, angles, lengths
// and middles of the edges (--near: the nearest first). The numbers hold for the same file read by the same version.
// A ball wider than a face beside the edge goes past it, on to the next (geonel/swallow.hpp), and that is told: "beyond".
//
// chamfer: the same edges cut off flat, --distance from the edge on both sides (geonel/chamfer.hpp). What it cut that nobody
// asked for (a chamfer wider than the face beside its edge) is told: "beyond" in the JSON, and a note.
//
// Two engines (--engine): `fast` solves in doubles with a tolerance (include/geonel/, milliseconds), `exact` proves every
// decision. auto, the default: fast first; where it refuses, or its result does not pass its checks (geonel/entry.hpp),
// exact. The JSON says which one answered ("engine"), and why the fast one did not ("fast").
//
// --merge (the fast engine only): faces of the result that are neighbours on one plane (planes, the default), or on one
// surface of any kind (all), become one face.
//
// What is written, and when:
//   - the result, only when the operation was solved and the result is not empty; to a file beside <out.step> first,
//     which takes its name when it is whole. A refusal, a result that is empty, a limit of time: nothing is written.
//   - <out.step> that is there already is an error, unless --force is given (then it is replaced - only by a result).
//   - --check: the text to be written is read back by the kernel's own reader and held against the result
//     (tbStepReadBack: faces, volume, points). Read back as ANOTHER solid: nothing is written (exit 5).
//
// Exit codes:  0 solved (also: the result is empty - said, no file)   1 refused (the kernel cannot solve it; the kind
//   and the reason are told)   2 an input is not read (no STEP file, no such solid in it, a solid the readers refuse,
//   too large, two units of length)   3 the limit of time   4 usage (arguments, a file that is not there, <out.step>
//   that is there already or cannot be written)   5 a check of the kernel's own did not pass, or an unexpected error.
//
// Output: a few lines for a person; with --json ONE line of JSON instead (status, kind, sub, why, seconds, the
// volumes and numbers of faces of the two solids and of the result). The kinds of refusal: entry.hpp, classify.
//
// The limit of time (--timeout, default 300 s) counts reading, the operation, making the text of the file and the
// check; a watching thread of this process ends the process when it is passed (as tools/tb/tb_tool_step.cpp does).
// Paths are used as given: no shell, nothing but the two files is read, nothing but <out.step> (and the file beside
// it, "<out.step>.ek-tmp-…") is written.
//
// build (Windows, llvm-mingw; `make geonel`):
//   clang++ -std=c++17 -O2 -Iinclude cli/geonel.cpp -o build/geonel.exe -static -Wl,--stack,8388608
//
// GEONEL_FAST_ONLY: without the exact engine (no header of it is taken in; CMakeLists.txt, all platforms). auto is then the
// same as fast, --engine exact and classify are errors of usage; the options, the JSON and the exit codes stay.
#ifdef GEONEL_FAST_ONLY
#include "geonel/label.hpp"
#else
#include "geonel/exact/entry.hpp"
#endif
#include "geonel/entry.hpp"
#include "../bindings/cad/json.hpp"
#include <cstddef>
// the commands of the CAD (cad.hpp): bindings/cad/geonel_cad.cpp, a unit of its own
extern "C" {
const char* geonel_cad_json(); size_t geonel_cad_json_size(); const char* geonel_app_json(); size_t geonel_app_json_size();
int geonel_cad(const char* name, const char* arguments); void geonel_cad_schema(); int geonel_cad_open(const char* p, size_t n); int geonel_cad_import(int what, const char* p, size_t n);
int geonel_write(const double* d, int n); int geonel_export(const double* d, int n); const void* geonel_data(int k); size_t geonel_data_size(int k); void geonel_font(const unsigned char* p, size_t n);
}
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <thread>
#ifndef _WIN32
#include <unistd.h>
#endif

namespace geonelbool {
#ifndef GEONEL_FAST_ONLY
using namespace geonel::exact;
#endif
using geonel::label; using geonel::RefusalKind;
namespace fs = std::filesystem;
#ifdef GEONEL_FAST_ONLY
constexpr bool kFastOnly = true;
#else
constexpr bool kFastOnly = false;
#endif

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// ---- JSON (one line; text as UTF-8, control characters escaped)
static std::string jstr(const std::string& s) {
  std::string o = "\"";
  for (unsigned char c : s) { if (c == '"' || c == '\\') { o += '\\'; o += (char)c; } else if (c < 32) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", c); o += b; } else o += (char)c; }
  return o + "\"";
}
static std::string jnum(double v) { if (!std::isfinite(v)) return "null"; char b[40]; std::snprintf(b, sizeof b, "%.17g", v); return b; }
static std::string jsec(double v) { char b[40]; std::snprintf(b, sizeof b, "%.3f", v); return b; }
struct Obj {
  std::string s; bool first = true;
  Obj& raw(const char* k, const std::string& v) { s += first ? "" : ", "; first = false; s += "\""; s += k; s += "\": " + v; return *this; }
  Obj& str(const char* k, const std::string& v) { return raw(k, jstr(v)); }
  Obj& num(const char* k, double v) { return raw(k, jnum(v)); }
  Obj& sec(const char* k, double v) { return raw(k, jsec(v)); }
  Obj& n(const char* k, long long v) { return raw(k, std::to_string(v)); }
  Obj& b(const char* k, bool v) { return raw(k, v ? "true" : "false"); }
  std::string done() const { return "{" + s + "}"; }
};

// ---- the limit of time: the armed stretches together (reading, the operation, the text of the file, the check)
struct Clock {
  std::mutex mu; double used = 0, since = -1, limit = 0; bool json = false; std::string phase;
  void arm(const char* ph) { std::lock_guard<std::mutex> l(mu); phase = ph; since = now(); }
  void disarm() { std::lock_guard<std::mutex> l(mu); if (since >= 0) { used += now() - since; since = -1; late(); } }
  void late();
};
static Clock& theClock() { static Clock c; return c; }
[[noreturn]] static void timeUp(Clock& c) {  // (c.mu is held: the main thread is not past its last disarm, so no file is being written)
  Obj o; o.str("status", "timeout").n("exit", 3).str("kind", "timeout").str("sub", "").str("label", label("timeout")).str("phase", c.phase).num("limit", c.limit).b("written", false);
  if (c.json) std::printf("%s\n", o.done().c_str());
  else std::printf("geonel: TIMEOUT after %g s (while: %s). Nothing was written.\n", c.limit, c.phase.c_str());
  std::fflush(stdout); std::_Exit(3);
}
void Clock::late() { if (limit > 0 && used > limit) timeUp(*this); }  // (a stretch shorter than the look of watch(); mu is held)
static void watch() {
  Clock& c = theClock();
  for (;;) { std::this_thread::sleep_for(std::chrono::milliseconds(20)); std::lock_guard<std::mutex> l(c.mu); if (c.limit > 0 && c.since >= 0 && c.used + (now() - c.since) > c.limit) timeUp(c); }
}

// ---- arguments
struct Args {
  std::vector<std::string> pos; long long solidA = 0, solidB = 0; double timeout = 300; long long maxMb = 256;
  bool json = false, check = false, force = false, placed = false, noRead = false, noFit = false, help = false, contacts = false; std::string engine = "auto"; int merge = 1; long long withAt = -1; std::string keep = "all"; geonel::FilletWant fillet; double distance = 0; bool chosen = false;  // withAt: how many positions stand before --with
};
static bool wholeNumber(const std::string& s, long long most, long long& out) {
  if (s.empty() || s.size() > 9) return false; for (char c : s) if (c < '0' || c > '9') return false;
  out = std::atoll(s.c_str()); return out <= most;
}
static bool numbers(const std::string& s, size_t n, std::vector<double>& out) {  // "x,y,z": n finite numbers, nothing else
  out.clear(); size_t i = 0; while (i <= s.size()) { const size_t j = std::min(s.find(',', i), s.size()); const std::string w = s.substr(i, j - i); char* end = nullptr; const double x = std::strtod(w.c_str(), &end); if (w.empty() || *end || !std::isfinite(x)) return false; out.push_back(x); if (out.size() > n) return false; i = j + 1; }
  return out.size() == n;
}
static bool edgeList(const std::string& s, std::vector<geonel::FilletPick>& out) {  // "3,5:0.2"
  size_t i = 0; while (i <= s.size()) { const size_t j = std::min(s.find(',', i), s.size()), c = std::min(s.find(':', i), j); long long e; if (!wholeNumber(s.substr(i, c - i), 100000000, e)) return false; std::vector<double> r{0}; if (c < j && (!numbers(s.substr(c + 1, j - c - 1), 1, r) || !(r[0] > 0))) return false; out.push_back({(int)e, r[0]}); i = j + 1; }
  return true;
}
static bool parseArgs(const std::vector<std::string>& a, size_t from, Args& A, std::string& err) {
  bool onlyPos = false;
  for (size_t i = from; i < a.size(); ++i) {
    const std::string& s = a[i];
    if (onlyPos || s.empty() || s[0] != '-' || s == "-") { A.pos.push_back(s); continue; }
    if (s == "--") { onlyPos = true; continue; }
    auto value = [&](std::string& v) { if (i + 1 >= a.size()) { err = s + " needs a value"; return false; } v = a[++i]; return true; };
    std::string v;
    if (s == "--with") { if (A.withAt >= 0) { err = "--with is given twice"; return false; } A.withAt = (long long)A.pos.size(); continue; }
    if (s == "--json") A.json = true; else if (s == "--check") A.check = true; else if (s == "--force") A.force = true; else if (s == "--placed") A.placed = true; else if (s == "--contacts") A.contacts = true;
    else if (s == "--no-fit") A.noFit = true; else if (s == "--no-read") A.noRead = true; else if (s == "--help" || s == "-h") A.help = true;
    else if (s == "--solid-a") { if (!value(v)) return false; if (!wholeNumber(v, 1000000, A.solidA)) { err = "--solid-a: a whole number from 0 is expected, got '" + v + "'"; return false; } }
    else if (s == "--solid-b") { if (!value(v)) return false; if (!wholeNumber(v, 1000000, A.solidB)) { err = "--solid-b: a whole number from 0 is expected, got '" + v + "'"; return false; } }
    else if (s == "--engine") { if (!value(A.engine)) return false; if (A.engine != "auto" && A.engine != "fast" && A.engine != "exact") { err = "--engine: auto, fast or exact is expected, got '" + A.engine + "'"; return false; } if (kFastOnly && A.engine == "exact") { err = "--engine exact: this geonel was built without the exact engine"; return false; } }
    else if (s == "--merge") { std::string m; if (!value(m)) return false; if (m == "none") A.merge = 0; else if (m == "planes") A.merge = 1; else if (m == "all") A.merge = 2; else { err = "--merge: none, planes or all is expected, got '" + m + "'"; return false; } }
    else if (s == "--keep") { if (!value(A.keep)) return false; if (A.keep != "all" && A.keep != "front" && A.keep != "back") { err = "--keep: all, front or back is expected, got '" + A.keep + "'"; return false; } }
    else if (s == "--all" || s == "--convex" || s == "--concave") { A.chosen = true; if (s != "--concave") A.fillet.convex = true; if (s != "--convex") A.fillet.concave = true; }
    else if (s == "--radius") { std::vector<double> r; if (!value(v)) return false; if (!numbers(v, 1, r) || !(r[0] > 0)) { err = "--radius: a number more than 0 is expected, got '" + v + "'"; return false; } A.fillet.radius = r[0]; }
    else if (s == "--distance") { std::vector<double> r; if (!value(v)) return false; if (!numbers(v, 1, r) || !(r[0] > 0)) { err = "--distance: a number more than 0 is expected, got '" + v + "'"; return false; } A.distance = r[0]; }
    else if (s == "--radius-to") { std::vector<double> r; if (!value(v)) return false; if (!numbers(v, 1, r) || !(r[0] > 0)) { err = "--radius-to: a number more than 0 is expected, got '" + v + "'"; return false; } A.fillet.to = r[0]; }
    else if (s == "--near") { std::vector<double> p; if (!value(v)) return false; if (!numbers(v, 3, p)) { err = "--near: a point x,y,z is expected, got '" + v + "'"; return false; } A.fillet.near.push_back({p[0], p[1], p[2]}); A.chosen = true; }
    else if (s == "--edge") { if (!value(v)) return false; if (!edgeList(v, A.fillet.edges)) { err = "--edge: numbers of edges, each with or without a radius (3,5:0.2), are expected, got '" + v + "'"; return false; } A.chosen = true; }
    else if (s == "--max-mb") { if (!value(v)) return false; if (!wholeNumber(v, 65536, A.maxMb) || A.maxMb < 1) { err = "--max-mb: a whole number from 1 to 65536 is expected, got '" + v + "'"; return false; } }
    else if (s == "--timeout") { if (!value(v)) return false; char* end = nullptr; const double t = std::strtod(v.c_str(), &end); if (v.empty() || !end || *end || !std::isfinite(t) || !(t > 0) || t > 86400) { err = "--timeout: seconds, more than 0 and at most 86400, are expected, got '" + v + "'"; return false; } A.timeout = t; }
    else { err = "unknown option '" + s + "'"; return false; }
  }
  return true;
}
#define GEONEL_VERSION "0.2.0"  // of the command as it is released (`make cli-version V=x.y.z` writes it)
static const char* usageText() {
  return "usage:\n"
         "  geonel --version\n"
         "  geonel <a.step> <b.step> <union|intersection|difference> <out.step>\n"
         "          [--solid-a N] [--solid-b N] [--timeout seconds] [--json] [--check] [--force] [--placed] [--max-mb N]\n"
         "          [--engine auto|fast|exact] [--merge none|planes|all] [--contacts]\n"
         "          (--contacts: a result that touches itself in lines or points is given too, and the places are told)\n"
         "  geonel many <union|intersection|difference> <out.step> <a.step>... [--with <b.step>...]\n"
         "          (all solids of the files; options as above but --solid-a, --solid-b, --check, --engine)\n"
         "  geonel split <out.step> <a.step>... --with <cutter.step>... [--keep all|front|back]\n"
         "          (cutters: open surfaces or solids; options as for many)\n"
         "  geonel fillet <out.step> <a.step> --radius R [--edge N[:r],...] [--near x,y,z]... [--all] [--convex] [--concave]\n"
         "          [--radius-to R2]  (one edge: from R where it begins to R2 where it ends, as `geonel edges` tells them)\n"
         "          [--solid-a N] [--no-fit] (edges rounded; refused, it looks up to 2 s for smaller radii that do; options as for many)\n"
         "  geonel chamfer <out.step> <a.step> --distance D [--edge N[:d],...] [--near x,y,z]... [--all] [--convex] [--concave]\n"
         "          [--solid-a N] (edges cut off flat, D from the edge on both sides; options as for many)\n"
         "  geonel edges <file.step> [--solid-a N] [--near x,y,z] [--json]     (the numbers of the edges)\n"
         "  geonel info <file.step> [--json] [--timeout seconds] [--placed] [--no-read] [--max-mb N]\n"
         "  geonel cad <Command> ...          the commands of the CAD (curves, solids, sweeps, lofts, fillets, measures, ...): geonel cad --help\n"
         "exit codes: 0 solved (or the result is empty), 1 refused, 2 an input is not read, 3 time limit, 4 usage, 5 internal\n"
         "see docs/USAGE.md\n";
}

// ---- files
static fs::path pathOf(const std::string& utf8) { return fs::u8path(utf8); }
// 0: read. 4: not there / not a file / not opened. 2: too large, empty, or not the text of a STEP file.
static int readFile(const std::string& name, long long maxMb, std::string& text, std::string& err) {
  std::error_code ec; const fs::path p = pathOf(name);
  if (!fs::exists(p, ec) || ec) { err = "no such file: " + name; return 4; }
  if (!fs::is_regular_file(p, ec) || ec) { err = "not a file: " + name; return 4; }
  const std::uintmax_t size = fs::file_size(p, ec); if (ec) { err = "the size of the file is not told: " + name; return 4; }
  if (size > (std::uintmax_t)maxMb * 1024 * 1024) { err = "the file is larger than " + std::to_string(maxMb) + " MB (--max-mb): " + name; return 2; }
  std::ifstream f(p, std::ios::binary); if (!f) { err = "the file cannot be opened: " + name; return 4; }
  text.assign((size_t)size, '\0'); f.read(&text[0], (std::streamsize)size); text.resize((size_t)f.gcount());
  if (text.substr(0, std::min<size_t>(text.size(), 4096)).find("ISO-10303-21") == std::string::npos) { err = "not a STEP file (no ISO-10303-21 at its start): " + name; return 2; }
  return 0;
}
// The text to a file beside `out`, then that file takes the name `out`. Without force: fails where `out` is there
// (the taking of the name itself fails then - no moment between a test and the writing). false with the reason.
static bool writeOut(const std::string& out, const std::string& text, bool force, std::string& err) {
  const fs::path dst = pathOf(out); fs::path tmp = dst;
  tmp += ".ek-tmp-" + std::to_string((long long)std::chrono::steady_clock::now().time_since_epoch().count());
  std::error_code ec;
#ifdef _WIN32
  FILE* f = _wfopen(tmp.c_str(), L"wbx");
#else
  FILE* f = std::fopen(tmp.c_str(), "wbx");
#endif
  if (!f) { err = "the output cannot be written here: " + out; return false; }
  const bool wrote = std::fwrite(text.data(), 1, text.size(), f) == text.size(); const bool closed = std::fclose(f) == 0;
  if (!wrote || !closed) { fs::remove(tmp, ec); err = "the output was not written whole (disk full?): " + out; return false; }
  bool ok;
  if (force) { fs::rename(tmp, dst, ec); ok = !ec; }
  else {
#ifdef _WIN32
    ok = _wrename(tmp.c_str(), dst.c_str()) == 0;  // (fails where dst is there)
#else
    ok = ::link(tmp.c_str(), dst.c_str()) == 0; fs::remove(tmp, ec);  // (link fails where dst is there)
#endif
  }
  if (!ok) { fs::remove(tmp, ec); err = force ? "the output cannot be put in place: " + out : "the output file is there already, or cannot be put in place (--force replaces it): " + out; return false; }
  return true;
}

struct Result { int code = 0; std::string json, human; };
static Result finish(int code, Obj& o, const std::string& human) { Result r; r.code = code; o.n("exit", code); r.json = o.done(); r.human = human; return r; }
static Result usageError(const std::string& msg) { Obj o; o.str("status", "usage").str("why", msg).b("written", false); return finish(4, o, "geonel: " + msg + "\n" + usageText()); }

#ifndef GEONEL_FAST_ONLY
static std::string boxText(const LooseBrep& b) { double lo[3], hi[3]; if (!entry_detail::sizeOf(b, lo, hi)) return "null"; char buf[200]; std::snprintf(buf, sizeof buf, "[%.9g, %.9g, %.9g, %.9g, %.9g, %.9g]", lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]); return buf; }
// Does the assembly structure of the file place a solid elsewhere than its own coordinates? (readStep with and without)
static bool placedDiffers(const std::string& text, const std::vector<LooseBrep>& plain) {
  try { const std::vector<LooseBrep> pl = readStep(text, true); if (pl.size() != plain.size()) return true;
    for (size_t i = 0; i < pl.size(); ++i) { double a[3], b[3], c[3], d[3]; const bool x = entry_detail::sizeOf(pl[i], a, b), y = entry_detail::sizeOf(plain[i], c, d); if (x != y) return true; if (!x) continue;
      double sz = 0; for (int k = 0; k < 3; ++k) sz = std::max(sz, d[k] - c[k]); for (int k = 0; k < 3; ++k) if (std::fabs(a[k] - c[k]) > 1e-9 * sz || std::fabs(b[k] - d[k]) > 1e-9 * sz) return true; }
  } catch (const std::exception&) {}
  return false;
}
static std::string operandJson(const std::string& file, long long k, const PairOperand& o) {
  Obj j; j.str("file", file).n("solid", k).b("read", o.ok).n("file_faces", (long long)o.fileFaces);
  if (o.ok) j.n("faces", (long long)o.faces).num("volume", o.volume).str("via", o.via).b("own_unit", o.ownUnit);
  j.sec("seconds", o.seconds); return j.done();
}
#endif

// ---- info
static Result info(const Args& A) {
  if (A.pos.size() != 1) return usageError("info: one file is expected");
  std::string text, err; const int rc = readFile(A.pos[0], A.maxMb, text, err);
  if (rc) { const RefusalKind c{"input_unreadable", "file"}; Obj o; o.str("status", rc == 4 ? "usage" : "unreadable"); if (rc != 4) o.str("kind", c.cat).str("sub", c.sub); o.str("why", err); return finish(rc, o, "geonel: " + err + "\n"); }
  Clock& ck = theClock(); const double t0 = now(); std::string fastErr = "the file holds no solid";
  if (kFastOnly || (A.engine != "exact" && !A.noRead)) {
    ck.arm("reading the file"); std::vector<geonel::StepSolid> v, pl; geonel::ReadOptions ro; ro.placed = A.placed; bool all = false;
    try { v = geonel::readStep(text, ro); all = !v.empty(); if (!kFastOnly) for (const geonel::StepSolid& q : v) all = all && q.ok; if (all && !A.placed && geonel::mayPlace(text)) { ro.placed = true; pl = geonel::readStep(text, ro); } } catch (const std::exception& e) { all = false; fastErr = e.what(); }
    if (all) {
      const bool look = !A.placed && geonel::mayPlace(text); bool differ = look && pl.size() != v.size(); std::string list, human; char buf[600]; size_t nRead = 0, u = 0; while (u + 1 < v.size() && !v[u].ok) ++u; const bool stated = v[u].s.unitInMetres > 0;
      for (size_t k = 0; k < v.size(); ++k) {
        if (!v[k].ok) { Obj j; j.n("solid", (long long)k).str("name", v[k].name).b("read", false).str("kind", "input_unreadable").str("sub", "").str("why", v[k].why); list += (k ? ", " : "") + j.done(); human += "  [" + std::to_string(k) + "] read: NO " + v[k].why + "\n"; continue; }
        ++nRead; const geonel::Solid& q = v[k].s; const geonel::Box x = geonel::fvol::edgeBox(q); const double t1 = now(), V = v[k].volume;
        if (look && !differ && pl[k].ok) { const geonel::Box y = geonel::fvol::edgeBox(pl[k].s); differ = geonel::dist(x.lo, y.lo) + geonel::dist(x.hi, y.hi) > 1e-9 * x.size(); }
        std::snprintf(buf, sizeof buf, "[%.9g, %.9g, %.9g, %.9g, %.9g, %.9g]", x.lo.x, x.lo.y, x.lo.z, x.hi.x, x.hi.y, x.hi.z);
        Obj j; j.n("solid", (long long)k).str("name", v[k].name).n("file_faces", (long long)q.f.size()).raw("box", buf).str("unit", stated ? q.unit : "millimetre").num("unit_metres", stated ? q.unitInMetres : 0.001).b("read", true).n("faces", (long long)q.f.size()).num("volume", V).str("via", "fast").sec("seconds", now() - t1);
        list += (k ? ", " : "") + j.done(); std::snprintf(buf, sizeof buf, "  [%zu] %zu faces in the file  read: yes  %zu faces, volume %.9g\n", k, q.f.size(), q.f.size(), V); human += buf; }
      ck.disarm(); std::snprintf(buf, sizeof buf, "%s: %zu solid(s), unit of length: %s%s\n", A.pos[0].c_str(), v.size(), stated ? v[u].s.unit.c_str() : "millimetre", stated ? "" : " (not stated in the file: taken as millimetres)"); human = buf + human;
      if (differ) human += "  note: the file places its parts in an assembly; the solids above are in the coordinates of their own parts (--placed applies the places)\n";
      Obj o; o.str("status", "info").str("file", A.pos[0]).n("solids", (long long)v.size()).n("read", (long long)nRead).b("placed", A.placed).b("places_differ", differ).sec("seconds", now() - t0).raw("list", "[" + list + "]"); return finish(0, o, human); }
    ck.disarm(); }
#ifdef GEONEL_FAST_ONLY
  Obj o; o.str("status", "unreadable").str("kind", "input_unreadable").str("sub", fastErr.find("holds no solid") != std::string::npos ? "no_solid" : "file").str("why", fastErr); return finish(2, o, "geonel: the file is not read: " + fastErr + "\n");
}
#else
  std::vector<LooseBrep> bs; bool warnPlaced = false; ck.arm("reading the file");
  try { bs = readStep(text, A.placed); if (!A.placed) warnPlaced = placedDiffers(text, bs); }
  catch (const std::exception& e) { ck.disarm(); Obj o; o.str("status", "unreadable").str("kind", "input_unreadable").str("sub", std::string(e.what()).find("holds no solid") != std::string::npos ? "no_solid" : "file").str("why", e.what()); return finish(2, o, std::string("geonel: the file is not read: ") + e.what() + "\n"); }
  ck.disarm();
  if (bs.empty()) { Obj o; o.str("status", "unreadable").str("kind", "input_unreadable").str("sub", "no_solid").str("why", "the file holds no solid"); return finish(2, o, "geonel: the file holds no solid: " + A.pos[0] + "\n"); }
  std::string list, human; char buf[600]; size_t nRead = 0;
  std::snprintf(buf, sizeof buf, "%s: %zu solid(s), unit of length: %s%s\n", A.pos[0].c_str(), bs.size(), bs[0].length.name.c_str(), bs[0].length.stated ? "" : " (not stated in the file: taken as millimetres)"); human += buf;
  for (size_t k = 0; k < bs.size(); ++k) {
    Obj j; j.n("solid", (long long)k).str("name", bs[k].name).n("file_faces", (long long)bs[k].faces.size()).raw("box", boxText(bs[k])).str("unit", bs[k].length.name).num("unit_metres", bs[k].length.metres);
    std::snprintf(buf, sizeof buf, "  [%zu] %zu faces in the file", k, bs[k].faces.size()); human += buf;
    if (!A.noRead) {
      PairOperand o; std::string thrown; ck.arm("reading a solid");
      try { o = readOne(bs[k]); } catch (const std::exception& e) { thrown = e.what(); }
      ck.disarm();
      if (!thrown.empty()) { j.b("read", false).str("kind", "internal").str("sub", "").str("why", thrown); human += "  read: NO [internal] " + thrown + "\n"; }
      else if (o.ok) { ++nRead; j.b("read", true).n("faces", (long long)o.faces).num("volume", o.volume).str("via", o.via).sec("seconds", o.seconds);
        std::snprintf(buf, sizeof buf, "  read: yes  %zu faces, volume %.9g  (%.2f s)\n", o.faces, o.volume, o.seconds); human += buf; }
      else { const RefusalKind c = classify(Phase::Read, "", o.why); j.b("read", false).str("kind", c.cat).str("sub", c.sub).str("why", o.why).sec("seconds", o.seconds);
        human += std::string("  read: NO [") + c.cat + (c.sub[0] ? std::string("/") + c.sub : "") + "] " + o.why + "\n"; }
    } else human += "\n";
    list += (k ? ", " : "") + j.done();
  }
  if (warnPlaced) human += "  note: the file places its parts in an assembly; the solids above are in the coordinates of their own parts (--placed applies the places)\n";
  Obj o; o.str("status", "info").str("file", A.pos[0]).n("solids", (long long)bs.size()); if (!A.noRead) o.n("read", (long long)nRead);
  o.b("placed", A.placed).b("places_differ", warnPlaced).sec("seconds", now() - t0).raw("list", "[" + list + "]");
  return finish(0, o, human);
}
#endif

// ---- the operation
static Result boolean2(const Args& A) {
  if (A.pos.size() != 4) return usageError("four arguments are expected: <a.step> <b.step> <union|intersection|difference> <out.step>");
  const std::string &fa = A.pos[0], &fb_ = A.pos[1], &opName = A.pos[2], &out = A.pos[3];
  geonel::Op fop;
  if (opName == "union") fop = geonel::Op::Union; else if (opName == "intersection") fop = geonel::Op::Intersection; else if (opName == "difference") fop = geonel::Op::Difference;
  else return usageError("the operation must be union, intersection or difference, got '" + opName + "'");
  // (the output: not there unless --force, its folder there, and not one of the inputs)
  { std::error_code ec; const fs::path po = pathOf(out);
    if (out.empty() || (po.has_parent_path() && !fs::is_directory(po.parent_path(), ec))) return usageError("the folder of the output is not there: " + out);
    if (fs::exists(po, ec)) {
      if (!A.force) return usageError("the output file is there already (--force replaces it): " + out);
      if (!fs::is_regular_file(po, ec)) return usageError("the output is there and is not a file: " + out);
      for (const std::string* in : {&fa, &fb_}) { std::error_code e2; if (fs::exists(pathOf(*in), e2) && fs::equivalent(po, pathOf(*in), e2)) return usageError("the output is one of the inputs: " + out); }
    } }
  std::string text[2], err;
  for (int i = 0; i < 2; ++i) { const int rc = readFile(i ? fb_ : fa, A.maxMb, text[i], err);
    if (rc) { Obj o; o.str("status", rc == 4 ? "usage" : "unreadable"); if (rc != 4) o.str("kind", "input_unreadable").str("sub", "file"); o.str("which", i ? "b" : "a").str("why", err).b("written", false); return finish(rc, o, "geonel: " + err + "\n"); } }
  Clock& ck = theClock(); const double t0 = now(); std::string warnings;
  std::string fastWhy, fastNote;  // why the fast engine did not answer
  // ---- the fast engine first
  if (A.engine != "exact") {
    ck.arm("the fast engine"); geonel::Limits fl; fl.merge = A.merge; fl.contacts = A.contacts; const geonel::Answer F = geonel::answer(text[0], text[1], (size_t)A.solidA, (size_t)A.solidB, fop, A.placed, fl); ck.disarm();
    if (F.ok) {
      for (int i = 0; i < 2; ++i) if (F.placesDiffer[i]) warnings += std::string(warnings.empty() ? "" : "; ") + "file " + (i ? "b" : "a") + " places its parts in an assembly: its solids are taken in the coordinates of their own parts (--placed applies the places)";
      if (!F.unitStated) warnings += std::string(warnings.empty() ? "" : "; ") + "a file states no unit of length: taken as millimetres";
      auto side = [&](const std::string& f, long long k, const geonel::Operand& q) { Obj j; j.str("file", f).n("solid", k).b("read", true).n("file_faces", (long long)q.faces).n("faces", (long long)q.faces).num("volume", q.volume).str("via", "fast"); return j.done(); };
      Obj o; o.str("engine", "fast").raw("a", side(fa, A.solidA, F.a)).raw("b", side(fb_, A.solidB, F.b)).str("op", opName).str("unit", F.unit).num("unit_metres", F.unitInMetres).str("file_unit", "millimetre");
      char head[400]; std::snprintf(head, sizeof head, "  a: %zu faces, volume %.9g   b: %zu faces, volume %.9g   (unit: %s)\n", F.a.faces, F.a.volume, F.b.faces, F.b.volume, F.unit.c_str());
      { Obj r; r.n("faces", (long long)F.faces).num("volume", F.volume).str("kind", "fast"); o.raw("result", r.done()); }
      { Obj c; c.str("verdict", F.empty ? "empty" : "same").num("sums", F.sums).b("sums_told", F.sums >= 0); o.raw("check", c.done()); }
      auto secs = [&]() { Obj s; s.sec("read", F.tRead).sec("boolean", F.tBool).sec("write", F.tWrite).sec("check", F.tCheck).sec("total", now() - t0); return s.done(); };
      if (F.touching) warnings += std::string(warnings.empty() ? "" : "; ") + "the two solids only touch along an edge or in a point: both are left as solids of their own";
      std::string touch;  // the places where the result touches itself
      if (A.contacts) { std::string l; const auto xyz = [](const geonel::P3& p) { char b[96]; std::snprintf(b, sizeof b, "[%.17g,%.17g,%.17g]", p.x, p.y, p.z); return std::string(b); };
        for (const geonel::Contact& c : F.contacts) { Obj j; j.str("type", c.line ? "line" : "point"); if (!c.line) j.raw("at", xyz(c.p)); else { j.str("curve", c.c.kind == geonel::Curve::Line ? "line" : c.c.kind == geonel::Curve::Circle ? "circle" : "free").raw("from", xyz(geonel::ftouch::at(c, 0))).raw("middle", xyz(geonel::ftouch::at(c, 0.5))).raw("to", xyz(geonel::ftouch::at(c, 1))).num("length", geonel::ftouch::length(c.c, c.t0, c.t1)); if (c.c.kind == geonel::Curve::Circle) j.raw("centre", xyz(c.c.f.o)).raw("axis", xyz(c.c.f.z)).num("radius", c.c.r); }
          std::string fs_; for (int f : {c.fa, c.fb}) { size_t s = 0, k = (size_t)f; while (s + 1 < F.facesOf.size() && k >= F.facesOf[s]) k -= F.facesOf[s++]; Obj q; q.n("solid", (long long)s).n("face", (long long)k); fs_ += (fs_.empty() ? "" : ",") + q.done(); } j.raw("faces", "[" + fs_ + "]").num("tolerance", c.tol); l += (l.empty() ? "" : ",") + j.done();
          const geonel::P3 p = geonel::ftouch::at(c, 0), q = geonel::ftouch::at(c, 1); char b[240]; if (c.line) std::snprintf(b, sizeof b, "  touches itself in a line from %.9g,%.9g,%.9g to %.9g,%.9g,%.9g\n", p.x, p.y, p.z, q.x, q.y, q.z); else std::snprintf(b, sizeof b, "  touches itself in the point %.9g,%.9g,%.9g\n", p.x, p.y, p.z); touch += b; }
        o.raw("contacts", "[" + l + "]").b("contacts_complete", !F.untold); if (F.untold) warnings += std::string(warnings.empty() ? "" : "; ") + "the result touches itself, or may do so, in a place that cannot be told: not all are in the list"; }
      if (F.sums < 0) warnings += std::string(warnings.empty() ? "" : "; ") + "the sum of the volumes could not be checked (the companion operation is refused)";
      if (F.empty) { o.str("status", "empty").raw("seconds", secs()).b("written", false); if (!warnings.empty()) o.str("warnings", warnings); return finish(0, o, std::string("geonel: solved, and the result is EMPTY (") + opName + "). No file was written.\n" + head); }
      if (!writeOut(out, F.text, A.force, err)) { o.str("status", "usage").str("why", err).raw("seconds", secs()).b("written", false); return finish(4, o, "geonel: solved, but " + err + "\n  Nothing was written.\n"); }
      o.str("status", "solved").str("out", out).raw("seconds", secs()).b("written", true); if (!warnings.empty()) o.str("warnings", warnings);
      char line[700]; std::snprintf(line, sizeof line, "geonel: solved (%s): %zu faces, volume %.9g  ->  %s\n", opName.c_str(), F.faces, F.volume, out.c_str());
      char tl[240]; std::snprintf(tl, sizeof tl, "  check: the file read back is the same solid\n  time: read %.1f ms, operation %.1f ms, write %.1f ms, checks %.1f ms (fast engine)\n", F.tRead * 1e3, F.tBool * 1e3, F.tWrite * 1e3, F.tCheck * 1e3);
      return finish(0, o, std::string(line) + head + touch + tl + (warnings.empty() ? "" : "  note: " + warnings + "\n")); }
    { Obj j; j.str("kind", F.kind).str("why", F.why); fastWhy = j.done(); } fastNote = "  (the fast engine did not answer [" + F.kind + "]: " + F.why + ")\n";
    if (kFastOnly && F.kind == "solid") return usageError(F.why + " (geonel info lists them)");
    if (kFastOnly && F.kind == "units") { Obj o; o.raw("fast", fastWhy).str("status", "unreadable").str("kind", "input_unreadable").str("sub", "units").str("label", label("input_unreadable")).str("why", F.why).sec("seconds", now() - t0).b("written", false); return finish(2, o, "geonel: NOT READ [input_unreadable/units] " + F.why + "\n  Nothing was written.\n"); }
    if ((kFastOnly || A.engine == "fast") && F.kind != "solid" && F.kind != "units") {
      const bool rd = F.kind == "read" || F.kind == "input"; const char* kind = rd ? "input_unreadable" : F.kind == "near" ? "near_contact" : F.kind == "config" ? "unsupported_config" : F.kind == "budget" ? "budget" : "internal"; const bool in = std::string(kind) == "internal";
      Obj o; o.str("engine", "fast").str("status", rd ? "unreadable" : in ? "error" : "refused").str("kind", kind).str("sub", "").str("label", label(kind)).str("why", F.why).raw("fast", fastWhy).sec("seconds", now() - t0).b("written", false);
      return finish(rd ? 2 : in ? 5 : 1, o, std::string("geonel: ") + (rd ? "NOT READ" : in ? "ERROR" : "REFUSED") + " [" + kind + "] " + F.why + "\n  Nothing was written.\n"); }
  }
#ifdef GEONEL_FAST_ONLY
  return usageError("no engine is chosen");  // (not reached: the fast engine has answered above)
}
#else
  const Op op = fop == geonel::Op::Union ? Op::Union : fop == geonel::Op::Intersection ? Op::Intersection : Op::Difference; double tRead = 0, tBool = 0, tWrite = 0, tCheck = 0;
  auto unreadable = [&](const char* which, const char* sub, const std::string& why, const std::string& stage) {
    const RefusalKind c = sub ? RefusalKind{"input_unreadable", sub} : classify(Phase::Read, stage, why);
    Obj o; if (!fastWhy.empty()) o.raw("fast", fastWhy); o.str("status", "unreadable").str("kind", c.cat).str("sub", c.sub).str("label", label(c.cat)).str("which", which).str("why", why).sec("seconds", now() - t0).b("written", false);
    return finish(std::string(c.cat) == "internal" ? 5 : 2, o, std::string("geonel: NOT READ (solid ") + which + ") [" + c.cat + (c.sub[0] ? std::string("/") + c.sub : "") + "] " + label(c.cat) + "\n  reason: " + why + "\n" + fastNote + "  Nothing was written.\n");
  };
  // ---- the files
  std::vector<LooseBrep> bs[2];
  for (int i = 0; i < 2; ++i) {
    ck.arm(i ? "reading file b" : "reading file a");
    try { bs[i] = readStep(text[i], A.placed); if (!A.placed && placedDiffers(text[i], bs[i])) warnings += std::string(warnings.empty() ? "" : "; ") + "file " + (i ? "b" : "a") + " places its parts in an assembly: its solids are taken in the coordinates of their own parts (--placed applies the places)"; }
    catch (const std::exception& e) { ck.disarm(); return unreadable(i ? "b" : "a", std::string(e.what()).find("holds no solid") != std::string::npos ? "no_solid" : "file", e.what(), ""); }
    ck.disarm();
    if (bs[i].empty()) return unreadable(i ? "b" : "a", "no_solid", "the file holds no solid (no MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS or FACETED_BREP)", "");
    const long long k = i ? A.solidB : A.solidA;
    if ((size_t)k >= bs[i].size()) { char buf[200]; std::snprintf(buf, sizeof buf, "no solid %lld in file %s: it holds %zu solid(s), numbered from 0 (geonel info lists them)", k, i ? "b" : "a", bs[i].size()); return usageError(buf); }
  }
  const LooseBrep &ba = bs[0][(size_t)A.solidA], &bb = bs[1][(size_t)A.solidB];
  if (!(std::fabs(ba.length.metres - bb.length.metres) <= 1e-12 * ba.length.metres)) {
    char buf[300]; std::snprintf(buf, sizeof buf, "the two files state different units of length (%s, %.9g m; %s, %.9g m): write both in one unit", ba.length.name.c_str(), ba.length.metres, bb.length.name.c_str(), bb.length.metres);
    return unreadable("b", "units", buf, "");
  }
  if (!ba.length.stated || !bb.length.stated) warnings += std::string(warnings.empty() ? "" : "; ") + "a file states no unit of length: taken as millimetres";
  // ---- the two solids
  PairOperand S[2]; double t1 = now(); ck.arm("reading the two solids");
  try { readPair(ba, bb, S[0], S[1]); }
  catch (const BoolError& e) { ck.disarm(); return unreadable("a or b", nullptr, e.what(), e.stage); }
  catch (const std::exception& e) { ck.disarm(); return unreadable("a or b", nullptr, e.what(), "internal"); }
  ck.disarm(); tRead = now() - t1;
  for (int i = 0; i < 2; ++i) if (!S[i].ok) return unreadable(i ? "b" : "a", nullptr, S[i].why, "");
  Obj o; o.str("engine", "exact"); if (!fastWhy.empty()) o.raw("fast", fastWhy); o.raw("a", operandJson(fa, A.solidA, S[0])).raw("b", operandJson(fb_, A.solidB, S[1])).str("op", opName).str("unit", ba.length.name).num("unit_metres", ba.length.metres);
  char head[400]; std::snprintf(head, sizeof head, "  a: %zu faces, volume %.9g   b: %zu faces, volume %.9g   (unit: %s)\n", S[0].faces, S[0].volume, S[1].faces, S[1].volume, ba.length.name.c_str());
  auto seconds = [&]() { Obj s; s.sec("read", tRead).sec("boolean", tBool).sec("write", tWrite).sec("check", tCheck).sec("total", now() - t0); return s.done(); };
  auto refused = [&](Phase ph, const std::string& stage, const std::string& why) {
    const RefusalKind c = classify(ph, stage, why); const bool internal = std::string(c.cat) == "internal", input = std::string(c.cat) == "input_unreadable";
    o.str("status", internal ? "error" : input ? "unreadable" : "refused").str("kind", c.cat).str("sub", c.sub).str("label", label(c.cat)).str("phase", ph == Phase::Write ? "write" : "boolean").str("stage", stage).str("why", why).raw("seconds", seconds()).b("written", false);
    if (!warnings.empty()) o.str("warnings", warnings);
    return finish(internal ? 5 : input ? 2 : 1, o, std::string("geonel: ") + (internal ? "ERROR" : input ? "NOT READ" : "REFUSED") + " [" + c.cat + (c.sub[0] ? std::string("/") + c.sub : "") + "] " + label(c.cat) + "\n  reason: " + why + "\n" + fastNote + head + "  Nothing was written.\n");
  };
  // ---- the operation
  AnySolid R; t1 = now(); ck.arm("the operation");
  try { R = pairBoolean(S[0], S[1], op); }
  catch (const BoolError& e) { ck.disarm(); tBool = now() - t1; return refused(Phase::Boolean, e.stage, e.what()); }
  catch (const std::bad_alloc&) { ck.disarm(); tBool = now() - t1; return refused(Phase::Boolean, "internal", "out of memory"); }
  catch (const std::exception& e) { ck.disarm(); tBool = now() - t1; return refused(Phase::Boolean, "internal", e.what()); }
  ck.disarm(); tBool = now() - t1;
  if (R.empty()) {
    o.str("status", "empty").raw("result", "{\"faces\": 0, \"volume\": 0}").raw("seconds", seconds()).b("written", false); if (!warnings.empty()) o.str("warnings", warnings);
    return finish(0, o, std::string("geonel: solved, and the result is EMPTY (") + opName + "). No file was written.\n" + head);
  }
  // ---- the text of the file, and the check
  PairOperand res; res.ok = true; res.solid = R; std::string stepText; TbStepReport rep; t1 = now(); ck.arm("writing the result");
  try { entry_detail::measure(res); TbStepOptions so; so.length = ba.length; stepText = anyWriteStep(R, "geonel result", &rep, so); }
  catch (const BoolError& e) { ck.disarm(); tWrite = now() - t1; return refused(Phase::Write, e.stage, e.what()); }
  catch (const std::exception& e) { ck.disarm(); tWrite = now() - t1; return refused(Phase::Write, "internal", e.what()); }
  ck.disarm(); tWrite = now() - t1;
  { Obj r; r.n("faces", (long long)res.faces).num("volume", res.volume).str("kind", R.isTb() ? "tb" : "mixed"); o.raw("result", r.done()); }
  std::string checkHuman;
  if (A.check) {
    t1 = now(); ck.arm("the check of the file"); Obj cj; int verdict = 0; std::string why;
    try {
      if (R.isTb()) { const TbStepBack B = tbStepReadBack(R.tb(), stepText, rep, 16, 20); verdict = B.verdict; why = B.why; cj.n("solids", (long long)B.solids).n("read", (long long)B.read).n("faces", (long long)B.faces).num("volume", B.volume).num("rel", B.rel).n("asked", B.asked).n("told", B.told).n("wrong", B.wrong); }
      else {  // (a result of the engine so far: its file read back through the one entrance, the volumes compared)
        double v = 0; size_t n = 0, okN = 0; for (const AnyRead& r : anySolidsOfStep(stepText)) { ++n; if (r.ok) { ++okN; v += anyVolume(r.solid); } else if (why.empty()) why = r.why; }
        const double rel = std::fabs(v - res.volume) / std::fabs(res.volume); cj.n("solids", (long long)n).n("read", (long long)okN).num("volume", v).num("rel", rel);
        if (n == 0 || okN != n) { verdict = 0; if (why.empty()) why = "no solid in the file"; } else if (!(rel <= 1e-6)) { verdict = -1; why = "the volume read back is another"; } else verdict = 1;
      }
    } catch (const std::exception& e) { verdict = 0; why = std::string("the check itself stopped: ") + e.what(); }
    ck.disarm(); tCheck = now() - t1;
    cj.str("verdict", verdict > 0 ? "same" : verdict == 0 ? "not read back" : "ANOTHER SOLID").str("why", why); o.raw("check", cj.done());
    if (verdict < 0) {
      o.str("status", "error").str("kind", "internal").str("sub", "check").str("label", label("internal")).str("phase", "check").str("why", "the file read back is another solid: " + why).raw("seconds", seconds()).b("written", false);
      return finish(5, o, "geonel: ERROR [internal/check] the STEP file of the result, read back, is ANOTHER solid: " + why + "\n  Nothing was written.\n");
    }
    checkHuman = verdict > 0 ? "  check: the file read back is the same solid\n" : "  check: the file could NOT be read back by the kernel's reader (no verdict): " + why + "\n";
  }
  // ---- the file (the clock is not running: nothing ends the process while a file is written)
  if (!writeOut(out, stepText, A.force, err)) { o.str("status", "usage").str("why", err).raw("seconds", seconds()).b("written", false); return finish(4, o, "geonel: solved, but " + err + "\n  Nothing was written.\n"); }
  o.str("status", "solved").str("out", out).raw("seconds", seconds()).b("written", true); if (!warnings.empty()) o.str("warnings", warnings);
  char line[500]; std::snprintf(line, sizeof line, "geonel: solved (%s): %zu faces, volume %.9g  ->  %s\n", opName.c_str(), res.faces, res.volume, out.c_str());
  char tl[200]; std::snprintf(tl, sizeof tl, "  time: read %.2f s, operation %.2f s, write %.2f s%s\n", tRead, tBool, tWrite, A.check ? (", check " + jsec(tCheck) + " s").c_str() : "");
  return finish(0, o, std::string(line) + head + checkHuman + tl + (warnings.empty() ? "" : "  note: " + warnings + "\n"));
}
#endif

// ---- more than two solids
// is `out` a place to write to (the same questions as boolean2 asks)
static std::string outWrong(const std::string& out, bool force, const std::vector<std::string>& in) {
  std::error_code ec; const fs::path po = pathOf(out); if (out.empty()) return "the output has no name";
  const fs::path dir = po.parent_path(); if (!dir.empty() && !fs::is_directory(dir, ec)) return "no such folder for the output: " + out;
  if (fs::exists(po, ec)) { if (!force) return "the output file is there already (--force replaces it): " + out; if (!fs::is_regular_file(po, ec)) return "the output is there and is not a file: " + out; }
  for (const std::string& f : in) { std::error_code e2; if (fs::exists(po, e2) && fs::exists(pathOf(f), e2) && fs::equivalent(po, pathOf(f), e2)) return "the output is one of the inputs: " + out; }
  return ""; }
static Result answered(const Args& A, const geonel::ManyAnswer& F, const std::string& opName, const std::string& out, double t0) {
  std::string warnings, err; auto warn = [&](const std::string& w) { warnings += (warnings.empty() ? "" : "; ") + w; };
  if (F.placesDiffer) warn("a file can place its parts in an assembly: its solids are taken in the coordinates of their own parts (--placed applies the places)");
  if (!F.unitStated) warn("a file states no unit of length: taken as millimetres");
  if (F.touching) warn("solids that only touch along an edge or in a point are left as solids of their own");
  if (!F.ridgeAt.empty()) warn("a narrow face is gone, and the two " + std::string(opName == "chamfer" ? "chamfers" : "rounds") + " beside it meet in a sharp line, in " + std::to_string(F.ridgeAt.size()) + " place(s)");
  if (!F.choiceAt.empty()) { std::string s = "edges that stand out and hollow ones meet in " + std::to_string(F.choiceAt.size()) + " corner(s) where the shape depends on which is rounded first: one of the shapes is given"; for (size_t i = 0; i < F.choiceOrder.size() && i < 8; ++i) { const auto& l = F.choiceOrder[i]; s += i ? "," : ", as rounded one kind after the other:"; if (l.empty()) { s += " (order not known)"; continue; } for (size_t k = 0; k < l.size(); ++k) s += std::string(k ? " then" : "") + " edge " + std::to_string(l[k]) + (F.choiceKinds[i][k] == '+' ? " (convex)" : " (concave)"); } warn(s); }
  if (F.beyond.any()) { const std::string what = opName == "chamfer" ? "chamfer" : "round"; std::string s = "the " + what + (F.beyond.wider ? " is wider than the face beside the edge" : " cut more than was asked for"); if (F.beyond.swallowed) s += ", " + std::to_string(F.beyond.swallowed) + " face(s) are gone"; if (F.beyond.cutEdges) s += ", " + std::to_string(F.beyond.cutEdges) + " edge(s) nobody asked for are cut"; if (F.beyond.cutDeep > 0) { char d[40]; std::snprintf(d, sizeof d, ", %.4g deep", F.beyond.cutDeep); s += d; } warn(s); }
  if (F.unchecked) warn("the sum of the volumes could not be checked in " + std::to_string(F.unchecked) + " step(s)");
  auto side = [](const std::vector<geonel::Operand>& v) { std::string s = "["; for (size_t i = 0; i < v.size(); ++i) { Obj j; j.b("read", v[i].read).n("faces", (long long)v[i].faces).num("volume", v[i].volume); s += (i ? ", " : "") + j.done(); } return s + "]"; };
  Obj o; o.str("engine", "fast").raw("a", side(F.a)).raw("b", side(F.b)).str("op", opName).str("unit", F.unit).num("unit_metres", F.unitInMetres).str("file_unit", "millimetre");
  auto secs = [&]() { Obj s; s.sec("read", F.tRead).sec("boolean", F.tBool).sec("write", F.tWrite).sec("check", F.tCheck).sec("total", now() - t0); return s.done(); };
  if (!F.ok) {
    const bool filletKind = F.kind == "radius" || F.kind == "reach" || F.kind == "size" || F.kind == "end" || F.kind == "corner" || F.kind == "domain" || F.kind == "smooth";
    const bool rd = F.kind == "read" || F.kind == "input" || F.kind == "units"; const char* kind = rd ? "input_unreadable" : F.kind == "near" ? "near_contact" : F.kind == "config" || F.kind == "open" || filletKind ? "unsupported_config" : F.kind == "budget" ? "budget" : "internal"; const bool in = std::string(kind) == "internal";
    o.str("status", rd ? "unreadable" : in ? "error" : "refused").str("kind", kind).str("sub", F.kind == "units" ? "units" : F.kind == "open" || filletKind ? F.kind : "").str("label", label(kind)).str("why", F.why).raw("seconds", secs()).b("written", false); if (!warnings.empty()) o.str("warnings", warnings);
    std::string fits; if (!F.fits.each.empty()) { std::string l; for (size_t i = 0; i < F.fits.each.size(); ++i) { const geonel::FilletFit& f = F.fits.each[i]; Obj j; j.n("edge", f.edge).num("asked", f.asked); { char d[40]; std::snprintf(d, sizeof d, "%.12g", f.radius); j.raw("radius", d); } l += (i ? ", " : "") + j.done(); char b[120]; if (i < 20) { std::snprintf(b, sizeof b, "    edge %d: %.3g (asked %.6g)\n", f.edge, f.radius, f.asked); fits += b; } else if (i == 20) fits += "    ... and " + std::to_string(F.fits.each.size() - 20) + " more (--json tells all)\n"; }
      fits = std::string("  Smaller radii that were solved, ") + (F.fits.together ? "all at once" : "each edge by itself and not all at once") + " (unit: " + F.unit + "):\n" + fits; Obj j; j.b("together", F.fits.together).raw("edges", "[" + l + "]").sec("seconds", F.tFit); o.raw("fits", j.done()); }
    return finish(rd ? 2 : in ? 5 : 1, o, std::string("geonel: ") + (rd ? "NOT READ" : in ? "ERROR" : "REFUSED") + " [" + kind + "] " + F.why + "\n" + fits + "  Nothing was written.\n"); }
  { std::string s = "["; for (size_t i = 0; i < F.parts.size(); ++i) { Obj j; j.n("faces", (long long)F.parts[i].faces).num("volume", F.parts[i].volume).n("from", F.parts[i].from).n("side", F.parts[i].side); s += (i ? ", " : "") + j.done(); } o.raw("parts", s + "]"); }
  { Obj r; r.n("faces", (long long)F.faces).n("solids", (long long)F.solids).num("volume", F.volume).str("kind", "fast"); o.raw("result", r.done()); }
  if (!F.ridgeAt.empty()) { std::string s = "["; for (size_t i = 0; i < F.ridgeAt.size(); ++i) s += (i ? ", [" : "[") + jnum(F.ridgeAt[i].x) + ", " + jnum(F.ridgeAt[i].y) + ", " + jnum(F.ridgeAt[i].z) + "]"; o.raw("ridges", s + "]"); }
  if (!F.choiceAt.empty()) { std::string s = "["; for (size_t i = 0; i < F.choiceAt.size(); ++i) s += (i ? ", [" : "[") + jnum(F.choiceAt[i].x) + ", " + jnum(F.choiceAt[i].y) + ", " + jnum(F.choiceAt[i].z) + "]"; o.raw("choices", s + "]"); }
  if (!F.choiceAt.empty()) { std::string s = "["; for (size_t i = 0; i < F.choiceOrder.size(); ++i) { s += i ? ", [" : "["; for (size_t k = 0; k < F.choiceOrder[i].size(); ++k) s += (k ? ", " : "") + std::to_string(F.choiceOrder[i][k]); s += "]"; } o.raw("choice_orders", s + "]"); }
  if (F.beyond.any()) { Obj b; b.b("wider", F.beyond.wider).n("swallowed", (long long)F.beyond.swallowed).n("cut_edges", (long long)F.beyond.cutEdges).n("cut_faces", (long long)F.beyond.cutFaces).num("cut_deep", F.beyond.cutDeep); if (F.beyond.cutDeep > 0) b.raw("cut_at", "[" + jnum(F.beyond.cutAt.x) + ", " + jnum(F.beyond.cutAt.y) + ", " + jnum(F.beyond.cutAt.z) + "]"); o.raw("beyond", b.done()); }
  { Obj c; c.str("verdict", F.empty ? "empty" : "same").num("sums", F.sums).n("steps", F.steps).n("put_off", F.putOff); o.raw("check", c.done()); }
  char head[300]; std::snprintf(head, sizeof head, "  %zu solid(s) and %zu, %d step(s) (unit: %s)\n", F.a.size(), F.b.size(), F.steps, F.unit.c_str());
  if (F.empty) { o.str("status", "empty").raw("seconds", secs()).b("written", false); if (!warnings.empty()) o.str("warnings", warnings); return finish(0, o, "geonel: solved, and the result is EMPTY (" + opName + "). No file was written.\n" + head); }
  if (!writeOut(out, F.text, A.force, err)) { o.str("status", "usage").str("why", err).raw("seconds", secs()).b("written", false); return finish(4, o, "geonel: solved, but " + err + "\n  Nothing was written.\n"); }
  o.str("status", "solved").str("out", out).raw("seconds", secs()).b("written", true); if (!warnings.empty()) o.str("warnings", warnings);
  char line[160]; std::snprintf(line, sizeof line, "): %zu solid(s), %zu faces, volume %.9g  ->  ", F.solids, F.faces, F.volume);
  char tl[200]; std::snprintf(tl, sizeof tl, "  check: the file read back is the same\n  time: read %.1f ms, operation %.1f ms, write %.1f ms, checks %.1f ms (fast engine)\n", F.tRead * 1e3, F.tBool * 1e3, F.tWrite * 1e3, F.tCheck * 1e3);
  return finish(0, o, "geonel: solved (" + opName + line + out + "\n" + head + tl + (warnings.empty() ? "" : "  note: " + warnings + "\n"));
}
// the texts of the files; --max-mb holds for all of them together
static bool readFiles(const Args& A, const std::vector<std::string>& names, std::vector<std::string>& texts, long long& left, Result& bad) {
  for (const std::string& f : names) { std::string t, err; const int rc = readFile(f, std::max(1LL, (left + 1048575) / 1048576), t, err); left -= (long long)t.size(); if (!rc && left >= 0) { texts.push_back(std::move(t)); continue; }
    if (!rc) err = "the files together are larger than " + std::to_string(A.maxMb) + " MB (--max-mb)";
    Obj o; o.str("status", rc == 4 ? "usage" : "unreadable"); if (rc != 4) o.str("kind", "input_unreadable").str("sub", "file"); o.str("why", err).b("written", false); bad = finish(rc ? rc : 2, o, "geonel: " + err + "\n"); return false; }
  return true; }
static Result many(const Args& A) {
  if (A.pos.size() < 3) return usageError("many: an operation, the output and at least one file are expected");
  const std::string& opName = A.pos[0]; const std::string& out = A.pos[1]; geonel::Op op;
  if (opName == "union") op = geonel::Op::Union; else if (opName == "intersection") op = geonel::Op::Intersection; else if (opName == "difference") op = geonel::Op::Difference; else return usageError("many: the operation is union, intersection or difference, got '" + opName + "'");
  if (A.engine == "exact") return usageError("many: only the fast engine does this"); if (A.solidA || A.solidB) return usageError("many: all solids of the files are taken (--solid-a and --solid-b do not apply)");
  const size_t at = A.withAt < 0 ? A.pos.size() : (size_t)A.withAt; if (at < 3) return usageError("many: --with stands after the first files"); const std::vector<std::string> fa(A.pos.begin() + 2, A.pos.begin() + (long long)at), fb_(A.pos.begin() + (long long)at, A.pos.end());
  if (A.withAt >= 0 && fb_.empty()) return usageError("many: no file after --with"); if (op == geonel::Op::Difference && fb_.empty()) return usageError("many difference: the files of what is taken off are expected after --with");
  { std::vector<std::string> in(A.pos.begin() + 2, A.pos.end()); const std::string w = outWrong(out, A.force, in); if (!w.empty()) return usageError(w); }
  const double t0 = now(); std::vector<std::string> ta, tb; long long left = A.maxMb * 1048576; Result bad; if (!readFiles(A, fa, ta, left, bad) || !readFiles(A, fb_, tb, left, bad)) return bad;
  Clock& ck = theClock(); ck.arm("the fast engine"); geonel::Limits fl; fl.merge = A.merge; const geonel::ManyAnswer F = geonel::manyAnswer(ta, tb, op, A.placed, fl); ck.disarm(); return answered(A, F, opName, out, t0);
}

static Result split(const Args& A) {
  if (A.withAt < 2 || (size_t)A.withAt >= A.pos.size()) return usageError("split: the output, the solids, --with and the cutters are expected");
  const std::string& out = A.pos[0]; const std::vector<std::string> fa(A.pos.begin() + 1, A.pos.begin() + A.withAt), fb_(A.pos.begin() + A.withAt, A.pos.end());
  if (A.engine == "exact") return usageError("split: only the fast engine does this"); if (A.solidA || A.solidB) return usageError("split: all solids of the files are taken (--solid-a and --solid-b do not apply)");
  { std::vector<std::string> in(A.pos.begin() + 1, A.pos.end()); const std::string w = outWrong(out, A.force, in); if (!w.empty()) return usageError(w); }
  const double t0 = now(); std::vector<std::string> ta, tb; long long left = A.maxMb * 1048576; Result bad; if (!readFiles(A, fa, ta, left, bad) || !readFiles(A, fb_, tb, left, bad)) return bad;
  Clock& ck = theClock(); ck.arm("the fast engine"); geonel::Limits fl; fl.merge = A.merge; const geonel::ManyAnswer F = geonel::splitAnswer(ta, tb, A.keep == "front" ? 1 : A.keep == "back" ? -1 : 0, A.placed, fl); ck.disarm(); return answered(A, F, "split", out, t0);
}

static Result fillet(const Args& A) {
  if (A.pos.size() != 2) return usageError("fillet: the output and one file are expected"); if (A.engine == "exact") return usageError("fillet: only the fast engine does this"); if (A.solidB) return usageError("fillet: one solid is taken (--solid-a)");
  if (!A.chosen) return usageError("fillet: which edges? (--edge, --near, --all, --convex, --concave)"); bool all = A.fillet.near.empty() && !A.fillet.convex && !A.fillet.concave; for (const geonel::FilletPick& p : A.fillet.edges) all = all && p.r > 0; if (!all && !(A.fillet.radius > 0)) return usageError("fillet: --radius is expected");
  const std::string& out = A.pos[0]; { const std::string w = outWrong(out, A.force, {A.pos[1]}); if (!w.empty()) return usageError(w); }
  const double t0 = now(); std::vector<std::string> t; long long left = A.maxMb * 1048576; Result bad; if (!readFiles(A, {A.pos[1]}, t, left, bad)) return bad;
  Clock& ck = theClock(); ck.arm("the fast engine"); geonel::Limits fl; fl.merge = A.merge; geonel::FilletWant want = A.fillet; want.fit = A.noFit ? 0 : 2; const geonel::ManyAnswer F = geonel::filletAnswer(t[0], (size_t)A.solidA, want, A.placed, fl); ck.disarm();
  if (F.kind == "pick") return usageError("fillet: " + F.why); return answered(A, F, "fillet", out, t0);
}
static Result edges(const Args& A) {
  if (A.pos.size() != 1) return usageError("edges: one file is expected"); if (A.fillet.near.size() > 1) return usageError("edges: one point is expected after --near"); if (A.fillet.convex || A.fillet.concave || !A.fillet.edges.empty() || A.fillet.radius > 0) return usageError("edges: --edge, --all, --convex, --concave and --radius belong to `geonel fillet`");
  std::vector<std::string> t; long long left = A.maxMb * 1048576; Result bad; if (!readFiles(A, A.pos, t, left, bad)) return bad;
  auto no = [&](const std::string& why) { theClock().disarm(); Obj o; o.str("status", "unreadable").str("kind", "input_unreadable").str("sub", "").str("why", why); return finish(2, o, "geonel: NOT READ: " + why + "\n"); };
  theClock().arm("reading the file"); geonel::ReadOptions ro; ro.placed = A.placed; std::vector<geonel::StepSolid> v; try { v = geonel::readStep(t[0], ro); } catch (const std::exception& e) { return no(e.what()); }
  if ((size_t)A.solidA >= v.size()) return no("no such solid in the file: it has " + std::to_string(v.size())); const geonel::StepSolid& S = v[(size_t)A.solidA]; if (!S.ok) return no(S.why); std::vector<geonel::EdgeInfo> E; try { E = geonel::filletEdges(S.s); } catch (const std::exception& e) { return no(e.what()); }
  std::vector<std::pair<double, size_t>> order; for (size_t i = 0; i < E.size(); ++i) { double d = 0; if (!A.fillet.near.empty()) { const geonel::Edge& e = S.s.e[i]; geonel::closestOnCurve(e.c, e.t0, e.t1, A.fillet.near[0], &d); } order.push_back({d, i}); } std::stable_sort(order.begin(), order.end(), [](const std::pair<double, size_t>& a, const std::pair<double, size_t>& b) { return a.first < b.first; }); theClock().disarm();
  std::string list, human; const std::string unit = S.s.unitInMetres > 0 ? S.s.unit : "millimetre"; char b[400];
  for (const auto& w : order) { const geonel::EdgeInfo& e = E[w.second]; const char* k = e.kind == 1 ? "convex" : e.kind == -1 ? "concave" : e.kind == 0 ? "smooth" : e.kind == 2 ? "seam" : "mixed"; Obj j; j.n("edge", (long long)w.second).str("kind", k).num("angle", e.angle * 180 / geonel::PI).num("length", e.length).raw("middle", "[" + jnum(e.m.x) + ", " + jnum(e.m.y) + ", " + jnum(e.m.z) + "]").raw("begin", "[" + jnum(e.a.x) + ", " + jnum(e.a.y) + ", " + jnum(e.a.z) + "]").raw("end", "[" + jnum(e.b.x) + ", " + jnum(e.b.y) + ", " + jnum(e.b.z) + "]").raw("faces", "[" + std::to_string(e.f0) + ", " + std::to_string(e.f1) + "]"); if (!A.fillet.near.empty()) j.num("distance", w.first);
    list += (list.empty() ? "" : ", ") + j.done(); std::snprintf(b, sizeof b, "  %5zu  %-8s %7.2f deg  length %-12.6g middle %.6g,%.6g,%.6g  from %.6g,%.6g,%.6g\n", w.second, k, e.angle * 180 / geonel::PI, e.length, e.m.x, e.m.y, e.m.z, e.a.x, e.a.y, e.a.z); human += b; }
  Obj o; o.str("status", "ok").str("unit", unit).n("solid", A.solidA).raw("edges", "[" + list + "]"); return finish(0, o, "geonel: " + std::to_string(E.size()) + " edges of solid " + std::to_string(A.solidA) + " (unit: " + unit + "; the angle is between the normals of the two faces)\n" + human);
}

// lines "phase<TAB>stage<TAB>text" -> "kind<TAB>sub" (phase: read, boolean, write)
#ifndef GEONEL_FAST_ONLY
static int classifyLines() {
  std::string l;
  while (std::getline(std::cin, l)) {
    if (!l.empty() && l.back() == '\r') l.pop_back();
    const size_t t1 = l.find('\t'), t2 = t1 == std::string::npos ? t1 : l.find('\t', t1 + 1); if (t2 == std::string::npos) { std::printf("?\t\n"); continue; }
    const std::string ph = l.substr(0, t1); const RefusalKind c = classify(ph == "read" ? Phase::Read : ph == "write" ? Phase::Write : Phase::Boolean, l.substr(t1 + 1, t2 - t1 - 1), l.substr(t2 + 1));
    std::printf("%s\t%s\n", c.cat, c.sub);
  }
  return 0;
}
#endif

// The whole of a call but the process: the arguments (UTF-8, without the name of the program) -> the exit code and
// edges cut off flat
static Result chamfer(const Args& A) {
  if (A.pos.size() != 2) return usageError("chamfer: the output and one file are expected"); if (A.engine == "exact") return usageError("chamfer: only the fast engine does this"); if (A.solidB) return usageError("chamfer: one solid is taken (--solid-a)");
  if (!A.chosen) return usageError("chamfer: which edges? (--edge, --near, --all, --convex, --concave)"); bool all = A.fillet.near.empty() && !A.fillet.convex && !A.fillet.concave; for (const geonel::FilletPick& p : A.fillet.edges) all = all && p.r > 0; if (!all && !(A.distance > 0)) return usageError("chamfer: --distance is expected");
  const std::string& out = A.pos[0]; { const std::string w = outWrong(out, A.force, {A.pos[1]}); if (!w.empty()) return usageError(w); }
  const double t0 = now(); std::vector<std::string> t; long long left = A.maxMb * 1048576; Result bad; if (!readFiles(A, {A.pos[1]}, t, left, bad)) return bad;
  Clock& ck = theClock(); ck.arm("the fast engine"); geonel::Limits fl; fl.merge = A.merge; geonel::FilletWant want = A.fillet; want.radius = A.distance; const geonel::ManyAnswer F = geonel::chamferAnswer(t[0], (size_t)A.solidA, want, A.placed, fl); ck.disarm();
  if (F.kind == "pick") return usageError("chamfer: " + F.why); return answered(A, F, "chamfer", out, t0);
}
#include "cad.hpp"

// what is printed. `json`: whether the JSON line is what is printed. (tests/exact/tests_geonel.cpp calls this.)
static Result run(const std::vector<std::string>& a, bool* json = nullptr, double* timeout = nullptr) {
  if (a.size() == 1 && a[0] == "--version") { if (json) *json = false; Result r; r.code = 0; r.human = "geonel " GEONEL_VERSION "\n"; r.json = "{\"status\": \"version\", \"version\": \"" GEONEL_VERSION "\", \"exit\": 0}"; return r; }
  if (!a.empty() && a[0] == "cad") return cadCommand({a.begin() + 1, a.end()}, json, timeout);
  Args A; std::string err; const bool isInfo = !a.empty() && a[0] == "info", isMany = !a.empty() && a[0] == "many", isSplit = !a.empty() && a[0] == "split", isFillet = !a.empty() && a[0] == "fillet", isEdges = !a.empty() && a[0] == "edges", isChamfer = !a.empty() && a[0] == "chamfer";
  if (!parseArgs(a, isInfo || isMany || isSplit || isFillet || isEdges || isChamfer ? 1 : 0, A, err)) { if (json) *json = A.json; return usageError(err); }
  if (json) *json = A.json; if (timeout) *timeout = A.timeout;
  if (A.help || a.empty()) { Result r; r.code = a.empty() ? 4 : 0; r.human = usageText(); r.json = "{\"status\": \"usage\", \"exit\": " + std::to_string(r.code) + "}"; return r; }
  if (A.contacts && (A.engine == "exact" || isInfo || isMany || isSplit || isFillet || isEdges || isChamfer)) return usageError("--contacts belongs to the Boolean of two solids, with the fast engine"); if (A.contacts) A.engine = "fast";
  if (A.withAt >= 0 && !isMany && !isSplit) return usageError("--with belongs to `geonel many` and `geonel split`"); if (A.keep != "all" && !isSplit) return usageError("--keep belongs to `geonel split`");
  if (A.noFit && !isFillet) return usageError("--no-fit belongs to `geonel fillet`");
  if (A.fillet.to > 0 && !isFillet) return usageError("--radius-to belongs to `geonel fillet`");
  if (A.fillet.radius > 0 && !isFillet && !isEdges) return usageError("--radius belongs to `geonel fillet`"); if (A.distance > 0 && !isChamfer) return usageError("--distance belongs to `geonel chamfer`");
  if (A.chosen && !isFillet && !isEdges && !isChamfer) return usageError("--edge, --near, --all, --convex and --concave belong to `geonel fillet` and `geonel chamfer`");
  try { return isInfo ? info(A) : isMany ? many(A) : isSplit ? split(A) : isFillet ? fillet(A) : isChamfer ? chamfer(A) : isEdges ? edges(A) : boolean2(A); }
  catch (const std::exception& e) { theClock().disarm(); Obj o; o.str("status", "error").str("kind", "internal").str("sub", "").str("why", e.what()).b("written", false); return finish(5, o, std::string("geonel: ERROR (unexpected): ") + e.what() + "\n  Nothing was written.\n"); }
}
}  // namespace geonelbool

#ifndef GEONEL_NO_MAIN
#ifdef _WIN32
// (the arguments as Windows has them - UTF-16 -, whatever the code page: declared here, so that nothing of <windows.h> is taken in)
extern "C" { __declspec(dllimport) wchar_t* __stdcall GetCommandLineW(void); __declspec(dllimport) wchar_t** __stdcall CommandLineToArgvW(const wchar_t*, int*); }
#endif
int main(int argc, char** argv) {
  std::vector<std::string> a;
#ifdef _WIN32
  { int n = 0; wchar_t** w = CommandLineToArgvW(GetCommandLineW(), &n); if (w) { for (int i = 1; i < n; ++i) a.push_back(std::filesystem::path(w[i]).u8string()); } else for (int i = 1; i < argc; ++i) a.push_back(argv[i]); }
#else
  for (int i = 1; i < argc; ++i) a.push_back(argv[i]);
#endif
#ifndef GEONEL_FAST_ONLY
  if (!a.empty() && a[0] == "classify") return geonelbool::classifyLines();
#endif
  // (the limit of time is told before anything is read: the arguments are looked at twice, the first time for it alone)
  if (!a.empty() && a[0] == "cad") { geonelbool::Clock& c = geonelbool::theClock(); c.limit = 300; for (size_t i = 1; i < a.size(); ++i) { if (a[i] == "--json") c.json = true; if (a[i] == "--timeout" && i + 1 < a.size()) { const double t = std::atof(a[i + 1].c_str()); if (t > 0 && t <= 86400) c.limit = t; } } std::thread(geonelbool::watch).detach(); }
  else
  { geonelbool::Args A; std::string err; if (geonelbool::parseArgs(a, !a.empty() && (a[0] == "info" || a[0] == "many" || a[0] == "split" || a[0] == "fillet" || a[0] == "chamfer" || a[0] == "edges") ? 1 : 0, A, err)) { geonelbool::Clock& c = geonelbool::theClock(); c.limit = A.timeout; c.json = A.json; std::thread(geonelbool::watch).detach(); } }
  bool json = false; const geonelbool::Result r = geonelbool::run(a, &json);
  std::fputs(json ? (r.json + "\n").c_str() : r.human.c_str(), stdout); std::fflush(stdout);
  std::_Exit(r.code);  // (the watching thread is still there: no destructors of statics under it)
}
#endif
