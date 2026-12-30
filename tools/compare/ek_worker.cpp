// ek_worker - the fast engine (what geonel asks first) as a worker of tools/compare: one request a line on stdin, JSON lines on
// stdout. Built against the headers of this tree, or of an older version (tools/compare/kernels/ek.py): the kinds of operations that
// a version does not have are left out by __has_include, and `hello` says which there are.
//
//   hello
//   run      <id> <reps> <slow> <kind> <op> <out or -> <na> <a>... <nb> <b>...          (separated by tabs)
//   classify <id> <budget> <kind> <op> <points file> <na> <a>... <nb> <b>...
// kind: bool | many | split. slow: an operation that takes longer than this (seconds) is not repeated.
//
// op_ms       the operation alone: fastBoolean / uniteMany, subtractMany, cutMany without the checks of their steps / fastSplit
// checked_ms  the operation and everything geonel does before it lets a result go: the volumes, the companion operation (their
//             sum), the text read back. Where the version has the entrance (fb_entry.hpp) it is asked itself, and its own clock is
//             taken: the Boolean and the checks (up to run v53 the checks were made here again, the companion from the beginning,
//             which geonel does not do). Writing the text is told apart (write_ms), reading the operands too (read_ms); with
//             several threads a part of the checks runs while the text is written, and is not seen. entrance_ms: all of it
#include "fast/fb_boolean.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_volume.hpp"
#if __has_include("fast/fb_many.hpp")
#include "fast/fb_many.hpp"
#define HAS_MANY 1
#endif
#if __has_include("fast/fb_split.hpp")
#include "fast/fb_split.hpp"
#define HAS_SPLIT 1
#endif
#if __has_include("fast/fb_entry.hpp") && defined(HAS_MANY) && defined(HAS_SPLIT)
#include "fast/fb_entry.hpp"
#define HAS_ENTRANCE 1
#endif
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <functional>
#include <fstream>
#include <iostream>
#include <sstream>
using namespace fb;

static double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(const std::string& s) { std::string o; for (char c : s) o += (c == '"' || c == '\\' || (unsigned char)c < 32) ? ' ' : c; return o; }
static std::string num(double v) { if (!std::isfinite(v)) return "null"; char b[40]; std::snprintf(b, sizeof b, "%.17g", v); return b; }
static std::string slurp(const std::string& p) { std::ifstream f(p, std::ios::binary); if (!f) throw FastError("input", "a file is not there"); std::stringstream s; s << f.rdbuf(); return s.str(); }
static double median(std::vector<double> v) { std::sort(v.begin(), v.end()); const size_t n = v.size(); return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]); }
static void say(const std::string& id, const std::string& rest) { std::printf("{\"id\": \"%s\", %s}\n", esc(id).c_str(), rest.c_str()); std::fflush(stdout); }
static void phase(const std::string& id, const char* p, const std::string& more = "") { say(id, std::string("\"phase\": \"") + p + "\"" + more); }

struct Case { std::string kind, op; std::vector<std::string> a, b; std::vector<Solid> A, B; double unit = 0; std::string unitName; bool unitStated = true;
  Op o() const { return op == "union" ? Op::Union : op == "intersection" ? Op::Intersection : Op::Difference; } };

// all in the unit of the first solid of a, as the entrance does it (fb_entry.hpp: toUnit). Refused as there: units that differ where
// a file does not state its own. A version without the entrance does not mix units
static std::vector<Solid> readAll(const std::vector<std::string>& files, bool sheets, Case& c) {
  ReadOptions O; O.placed = true;  // where the file puts its parts, as the other kernels read it (a file of one part stood on end was cut lying: Air conditionning.stp of the FreeCAD library)
  std::vector<Solid> r; for (const std::string& p : files) { std::vector<StepSolid> v;
#ifdef HAS_SPLIT
    if (sheets) v = readSheetsFast(slurp(p), O); else
#endif
    v = readStepFast(slurp(p), O);
    if (v.empty()) throw FastError("input", "nothing to use in a file");
    for (StepSolid& s : v) { if (!s.ok) throw FastError("input", s.why); if (!(s.s.unitInMetres > 0)) { s.s.unitInMetres = 0.001; s.s.unit = "millimetre"; c.unitStated = false; }
      if (!(c.unit > 0)) { c.unit = s.s.unitInMetres; c.unitName = s.s.unit; }
      if (std::fabs(s.s.unitInMetres - c.unit) > 1e-12 * c.unit) {
#ifdef HAS_ENTRANCE
        if (!c.unitStated) throw FastError("units", "the files are of different units of length, one of them does not state its own");
        toUnit(s.s, c.unit, c.unitName);
#else
        throw FastError("units", "the files state different units of length");
#endif
      }
      r.push_back(std::move(s.s)); } }
  (void)sheets; return r; }

// (what an operation found before is forgotten, or a second one would be faster than any that a user asks for; the entrance does so itself. An older version has nothing to forget)
template <class C> static auto forget(int) -> decltype(C::Seen::forget()) { C::Seen::forget(); }
template <class C> static void forget(long) {}
// the operation; checked: with the checks that the entrance has made between the steps
static std::vector<Solid> solve(const Case& c, bool checked) {
  forget<Curve>(0); Options bo; bo.merge = 1; std::vector<Solid> r; (void)checked;
  if (c.kind == "bool") { Solid R = fastBoolean(c.A[0], c.B[0], c.o(), bo); if (!R.f.empty()) r.push_back(std::move(R)); }
#ifdef HAS_MANY
  else if (c.kind == "many") { ManyOptions M; M.bo = bo; M.check = checked; std::vector<Solid> all = c.A; all.insert(all.end(), c.B.begin(), c.B.end());
    if (c.op == "union") r = uniteMany(all, M).s; else for (const Solid& s : c.A) { Many m = c.op == "difference" ? subtractMany(s, c.B, M) : cutMany(s, c.B, M); for (Solid& x : m.s) r.push_back(std::move(x)); } }
#endif
#ifdef HAS_SPLIT
  else if (c.kind == "split") { for (SplitPart& p : fastSplit(c.A[0], c.B[0], bo)) r.push_back(std::move(p.s)); }
#endif
  else throw FastError("unsupported", "this version has no such operation");
  return r; }

struct Checked { std::vector<double> volumes; double total = 0; };
static Checked check(const Case& c, std::vector<Solid>& R, const std::vector<double>& va, const std::vector<double>& vb, const std::string& text) {
  Checked q; double sa = 0, sb = 0; for (double v : va) sa += v; for (double v : vb) sb += v; const double sum = sa + (c.kind == "split" ? 0 : sb);
  for (const Solid& s : R) { const double v = fastVolume(s); if (!(v > 0) || !std::isfinite(v)) throw FastError("check", "the volume of the result is not told"); q.volumes.push_back(v); q.total += v; }
  if (c.kind == "bool") { try { Options bo; bo.merge = 1; const Solid C = fastBoolean(c.A[0], c.B[0], c.op == "intersection" ? Op::Difference : Op::Intersection, bo); const double v = C.f.empty() ? 0 : fastVolume(C), want = c.op == "union" ? sum : sa;
      if (std::isfinite(v) && std::fabs(q.total + v - want) > 1e-5 * sum) throw FastError("sums", "the volumes of the result and of its companion miss the sum"); } catch (const FastError& e) { if (e.kind == "sums") throw; } }
  if (c.kind == "split" && std::fabs(q.total - sa) > 1e-5 * sum) throw FastError("sums", "the volumes of the parts are not the volume of the solid");
  if (!R.empty()) { double v = 0; for (const StepSolid& s : readStepFast(text)) { if (!s.ok) throw FastError("back", "the file of the result is not read back: " + s.why); const double k = s.s.unitInMetres > 0 ? s.s.unitInMetres / c.unit : 1; v += s.volume * k * k * k; } /* (written in millimetres, whatever the unit of the files) */ if (std::fabs(v - q.total) > 1e-5 * sum) throw FastError("back", "the file of the result, read back, is another solid"); }
  return q; }

#ifdef HAS_ENTRANCE
struct Times { double checked = 0, write = 0, all = 0; };
static Times entrance(const Case& c, const std::vector<std::string>& ta, const std::vector<std::string>& tb) {
  auto of = [](const auto& r) { if (!r.ok) throw FastError(r.kind, r.why); return Times{1e3 * (r.tBool + r.tCheck), 1e3 * r.tWrite, 1e3 * (r.tRead + r.tBool + r.tCheck + r.tWrite)}; };
  if (c.kind == "bool") return of(fastAnswer(ta[0], tb[0], 0, 0, c.o(), true)); if (c.kind == "many") return of(fastManyAnswer(ta, tb, c.o(), true)); return of(fastSplitAnswer({ta[0]}, {tb[0]}, 0, true)); }
#endif

static std::vector<std::string> split(const std::string& l) { std::vector<std::string> r; std::string x; for (char c : l) { if (c == '\t') { r.push_back(x); x.clear(); } else if (c != '\r') x += c; } r.push_back(x); return r; }
static bool files(const std::vector<std::string>& f, size_t at, Case& c) { for (auto* v : {&c.a, &c.b}) { if (at >= f.size()) return false; const int n = std::atoi(f[at++].c_str()); if (n < 0 || at + (size_t)n > f.size()) return false; for (int i = 0; i < n; ++i) v->push_back(f[at++]); } return true; }
static std::string list(const std::vector<double>& v, double k = 1) { std::string s = "["; for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + num(v[i] * k); return s + "]"; }

static void run(const std::vector<std::string>& f) {
  const std::string id = f[1]; const int reps = std::max(1, std::atoi(f[2].c_str())); const double slow = 1e3 * std::atof(f[3].c_str()); Case c; c.kind = f[4]; c.op = f[5]; const std::string out = f[6]; if (!files(f, 7, c)) { say(id, "\"done\": true, \"status\": \"error\", \"why\": \"request\""); return; }
  std::string told, stage = "input"; auto fail = [&](const char* st, const std::string& kind, const std::string& why) { say(id, "\"done\": true, \"status\": \"" + std::string(st) + "\", \"kind\": \"" + esc(kind) + "\", \"why\": \"" + esc(why) + "\"" + told); };
  try { phase(id, "read"); double t = now(); c.A = readAll(c.a, false, c); c.B = readAll(c.b, c.kind == "split", c); told = ", \"read_ms\": " + num(now() - t);
    std::vector<double> va, vb; for (const Solid& s : c.A) va.push_back(fastVolume(s)); if (c.kind != "split") for (const Solid& s : c.B) vb.push_back(fastVolume(s)); const double u3 = c.unit * c.unit * c.unit; std::vector<double> all = va; all.insert(all.end(), vb.begin(), vb.end()); told += ", \"input_volumes\": " + list(all, u3);
    stage = "refused"; phase(id, "op", told); std::vector<double> ms; std::vector<Solid> R; double first = 0;
    for (int i = 0; i <= reps; ++i) { t = now(); std::vector<Solid> r = solve(c, false); const double d = now() - t; if (!i) { first = d; R = std::move(r); if (d > slow) break; } else ms.push_back(d); }
    if (ms.empty()) ms.push_back(first); const double op = median(ms); told += ", \"first_ms\": " + num(first) + ", \"op_ms\": " + num(op) + ", \"op_all\": " + list(ms); phase(id, "check", told);
    t = now(); std::string text; WriteReport W; if (!R.empty()) { for (Solid& s : R) { s.unitInMetres = c.unit; if (s.unit.empty()) s.unit = c.A[0].unit; } WriteOptions O; O.name = "result"; text = writeStepFast(R, O, &W); } const double tw = now() - t;
    std::vector<double> ck; Checked q; double wr = tw, whole = 0; std::vector<Solid> Z; if (c.kind == "many") Z = solve(c, true); q = check(c, c.kind == "many" ? Z : R, va, vb, text);
#ifdef HAS_ENTRANCE
    { std::vector<std::string> ta, tb; for (const std::string& p : c.a) ta.push_back(slurp(p)); for (const std::string& p : c.b) tb.push_back(slurp(p)); std::vector<double> w, all; for (int i = 0; i <= reps; ++i) { const Times x = entrance(c, ta, tb); if (!i && x.checked <= slow) continue; ck.push_back(x.checked); w.push_back(x.write); all.push_back(x.all); if (x.checked > slow) break; } wr = median(w); whole = median(all); }
#else
    for (int i = 0; i < reps; ++i) { t = now(); double base = op; std::vector<Solid> S; if (c.kind == "many") { S = solve(c, true); base = 0; } (void)check(c, c.kind == "many" ? S : R, va, vb, text); ck.push_back(base + now() - t); if (ck.back() > slow) break; }
#endif
    size_t nf = 0; for (const Solid& s : R) nf += s.f.size(); told += ", \"checked_ms\": " + num(median(ck)) + ", \"write_ms\": " + num(wr) + (whole > 0 ? ", \"entrance_ms\": " + num(whole) : "");
    if (out != "-" && !text.empty()) std::ofstream(out, std::ios::binary) << text;
    say(id, std::string("\"done\": true, \"status\": \"") + (R.empty() ? "empty" : "solved") + "\", \"closed\": true, \"volume\": " + num(q.total * u3) + ", \"part_volumes\": " + list(q.volumes, u3) + ", \"solids\": " + std::to_string(R.empty() ? 0 : W.solids) + ", \"faces\": " + std::to_string(nf) + told);
  } catch (const FastError& e) { fail(stage == "input" ? "input" : "refused", e.kind, e.what()); } catch (const std::exception& e) { fail(stage == "input" ? "input" : "refused", "internal", e.what()); } }

static void classify(const std::vector<std::string>& f) {
  const std::string id = f[1]; Case c; const double budget = 1e3 * std::atof(f[2].c_str()); c.kind = f[3]; c.op = f[4]; if (!files(f, 6, c)) { say(id, "\"done\": true, \"status\": \"error\""); return; }
  try { phase(id, "read"); c.A = readAll(c.a, false, c); c.B = readAll(c.b, c.kind == "split", c); std::vector<P3> P; { std::ifstream g(f[5]); P3 p; while (g >> p.x >> p.y >> p.z) P.push_back(p * (1 / c.unit)); }
    phase(id, "points"); std::string s = "\"inputs\": ["; bool first = true; auto flags = [&](const Solid& S) { FastInside in(S); std::string r; const double end = now() + budget; for (const P3& p : P) { if (now() > end) { r += '?'; continue; } bool x = false; try { x = in(p); r += x ? '1' : '0'; } catch (const std::exception&) { r += '?'; } } return r; };
    for (const Solid& S : c.A) { s += (first ? "\"" : ", \"") + flags(S) + "\""; first = false; } if (c.kind != "split") for (const Solid& S : c.B) s += ", \"" + flags(S) + "\""; s += "]";
    try { phase(id, "op"); std::vector<Solid> R = solve(c, false); s += ", \"parts\": ["; for (size_t i = 0; i < R.size(); ++i) s += (i ? ", \"" : "\"") + flags(R[i]) + "\""; s += "]"; } catch (const std::exception&) { s += ", \"parts\": null"; }
    say(id, "\"done\": true, \"status\": \"ok\", " + s);
  } catch (const std::exception& e) { say(id, "\"done\": true, \"status\": \"input\", \"why\": \"" + esc(e.what()) + "\""); } }

int main() {
  { Frame m; m.o = {10, 10, 10}; const Solid A = makeBox({0, 0, 0}, {10, 10, 10}), B = makeSphere(m, 3); for (int i = 0; i < 5; ++i) (void)fastBoolean(A, B, Op::Union); }  // (warm)
  std::string l; while (std::getline(std::cin, l)) { const std::vector<std::string> f = split(l);
    if (f[0] == "hello") { std::string k = "[\"bool\"";
#ifdef HAS_MANY
      k += ", \"many\"";
#endif
#ifdef HAS_SPLIT
      k += ", \"split\"";
#endif
      say("hello", "\"done\": true, \"kinds\": " + k + "], \"compiler\": \"" + esc(__VERSION__) + "\""); }
    else if (f[0] == "run" && f.size() > 8) run(f); else if (f[0] == "classify" && f.size() > 7) classify(f); else say(f.size() > 1 ? f[1] : "", "\"done\": true, \"status\": \"error\", \"why\": \"request\""); } }
