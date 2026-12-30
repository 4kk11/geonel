// fb_read_fuzz.cpp - STEP text broken on purpose, made from the files of samples/, read by the fast reader (fast/fb_step_in.hpp).
// What must not happen: a crash, an exception that is not FastError, a read that does not end (the driver tools/fb/fb_read_fuzz.py kills it),
// all the memory, and a solid that is returned but is not sound. What is returned is judged by another make than the reader's own sums:
//   - fastCheck (closed, faces that agree, edges on their faces) and a volume that is a finite number above 0
//   - the volume of the triangles of meshSolid (Delaunay of the faces' own points; not the Gauss sums of fb_volume) within 1 % of the volume told
//   - for the changes that do not change the shape (another order of the records, other numbers for them, comments and spaces, another unit,
//     .T. and .F. of the faces and bounds, which the reader mends): the volume of the untouched file (its numbers stay the file's); or a refusal
//
//   fb_read_fuzz <samples-dir> <seed> <count> [first] [kind]    cases first .. count-1 (kind: only that kind of change, by its number)
//   fb_read_fuzz --one <file.step>                              one file as it is: what is read of it, and the judges
// A case is "case <k> <kind> <file>" before it is read (so that the driver knows the one that did not end), then "ok/refused/BAD ...".
// The text of every BAD case goes to $FUZZ_OUT (default ./fuzz_out); with FUZZ_DUMP set, of every case before it is read. The random numbers are mt19937_64 by itself (no distributions),
// the same on every compiler.
#include "fast/fb_check.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_step_in.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
using namespace fb;

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string slurp(const std::string& p) { std::ifstream in(p, std::ios::binary); std::stringstream b; b << in.rdbuf(); return b.str(); }

// ---- the records of the text, as places in it: "#id=" .. ";"
struct Ent { size_t at, body, end; int id; };  // at: the '#', body: after '=', end: the ';' (or the end)
static std::vector<Ent> records(const std::string& t) {
  std::vector<Ent> r; size_t d = t.find("DATA;"); if (d == std::string::npos) return r; size_t i = d + 5; const size_t n = t.size();
  while (i < n) { while (i < n && t[i] != '#') { if (t[i] == '\'') { ++i; while (i < n && t[i] != '\'') ++i; } ++i; } if (i >= n) break; size_t j = i + 1; int id = 0; bool dig = false; while (j < n && std::isdigit((unsigned char)t[j])) { if (id < 100000000) id = id * 10 + (t[j] - '0'); ++j; dig = true; }
    size_t k = j; while (k < n && (t[k] == ' ' || t[k] == '\n' || t[k] == '\r' || t[k] == '\t')) ++k; if (!dig || k >= n || t[k] != '=') { i = j; continue; }
    size_t e = k + 1; while (e < n && t[e] != ';') { if (t[e] == '\'') { ++e; while (e < n && t[e] != '\'') ++e; } ++e; } r.push_back({i, k + 1, std::min(e, n), id}); i = e + 1; }
  return r; }
static std::string typeOf(const std::string& t, const Ent& e) { size_t i = e.body; while (i < e.end && (t[i] == ' ' || t[i] == '\n' || t[i] == '\r')) ++i; size_t j = i; while (j < e.end && (std::isalnum((unsigned char)t[j]) || t[j] == '_')) ++j; return t.substr(i, j - i); }
// places in a record: references (#n not followed by '='), numbers, lists
static std::vector<std::pair<size_t, size_t>> refsIn(const std::string& t, const Ent& e) { std::vector<std::pair<size_t, size_t>> r; for (size_t i = e.body; i < e.end; ++i) { if (t[i] == '\'') { ++i; while (i < e.end && t[i] != '\'') ++i; continue; } if (t[i] == '#') { size_t j = i + 1; while (j < e.end && std::isdigit((unsigned char)t[j])) ++j; if (j > i + 1) r.push_back({i, j}); i = j - 1; } } return r; }
static std::vector<std::pair<size_t, size_t>> numbersIn(const std::string& t, const Ent& e) { std::vector<std::pair<size_t, size_t>> r;
  for (size_t i = e.body; i < e.end; ++i) { const char c = t[i]; if (c == '\'') { ++i; while (i < e.end && t[i] != '\'') ++i; continue; } if (c == '#') { ++i; while (i < e.end && std::isdigit((unsigned char)t[i])) ++i; --i; continue; }
    if ((std::isdigit((unsigned char)c) || c == '-' || c == '+' || (c == '.' && i + 1 < e.end && std::isdigit((unsigned char)t[i + 1]))) && i > 0 && (t[i - 1] == '(' || t[i - 1] == ',' || t[i - 1] == ' ')) { size_t j = i + 1; while (j < e.end && (std::isdigit((unsigned char)t[j]) || std::strchr(".-+Ee", t[j]))) ++j; r.push_back({i, j}); i = j - 1; } }
  return r; }
static std::vector<std::pair<size_t, size_t>> listsIn(const std::string& t, const Ent& e) { std::vector<std::pair<size_t, size_t>> r; std::vector<size_t> st; int depth = 0;
  for (size_t i = e.body; i < e.end; ++i) { const char c = t[i]; if (c == '\'') { ++i; while (i < e.end && t[i] != '\'') ++i; continue; } if (c == '(') { st.push_back(i); ++depth; } else if (c == ')' && !st.empty()) { const size_t a = st.back(); st.pop_back(); --depth; if (depth >= 1) r.push_back({a, i + 1}); } }
  return r; }

enum Kind { Truncate, Drop, Redirect, SelfRef, Extreme, Degree, Mult, KnotVal, EmptyList, Units, Flags, DupId, HugeList, Byte, LongDigits, Shuffle, Renumber, Spaces, SwapRefs, ZeroVec, NKinds };
static const char* kindName[NKinds] = {"truncate", "drop", "redirect", "selfref", "extreme", "degree", "mult", "knotval", "emptylist", "units", "flags", "dupid", "hugelist", "byte", "longdigits", "shuffle", "renumber", "spaces", "swaprefs", "zerovec"};
// the kinds that keep the shape: the volume must stay (in the new unit), unless refused
static bool keeps(int k) { return k == Shuffle || k == Renumber || k == Spaces || k == Flags || k == Units; }

struct Rng { std::mt19937_64 g; explicit Rng(unsigned long long s) : g(s) {} size_t operator()(size_t n) { return n ? (size_t)(g() % n) : 0; } };

static size_t pickRec(Rng& R, const std::string& t, const std::vector<Ent>& E, std::initializer_list<const char*> types) {  // a record of one of these types (npos: none)
  std::vector<size_t> c; for (size_t i = 0; i < E.size(); ++i) { const std::string ty = typeOf(t, E[i]); for (const char* w : types) if (ty == w || (w[0] == '*' && ty.find(w + 1) != std::string::npos)) { c.push_back(i); break; } } return c.empty() ? std::string::npos : c[R(c.size())]; }

// the change; scale 0: the change may change the shape after all (the sense of a face)
static std::string mutate(const std::string& t0, int kind, Rng& R, double& scale) {
  std::string t = t0; scale = 1; std::vector<Ent> E = records(t); if (E.empty()) return t.substr(0, t.size() / 2);
  auto replace = [&](size_t a, size_t b, const std::string& w) { t.replace(a, b - a, w); };
  switch (kind) {
    case Truncate: { const size_t d = t.find("DATA;"); const size_t p = d + R(t.size() - d); t.resize(p); break; }
    case Drop: { const size_t n = 1 + R(3); for (size_t k = 0; k < n && !E.empty(); ++k) { const Ent e = E[R(E.size())]; t.erase(e.at, std::min(e.end + 1, t.size()) - e.at); E = records(t); } break; }
    case Redirect: { const Ent& e = E[R(E.size())]; auto r = refsIn(t, e); if (r.empty()) break; const auto q = r[R(r.size())]; replace(q.first, q.second, "#" + std::to_string(E[R(E.size())].id)); break; }
    case SelfRef: { // a reference to itself, or two records that refer to each other
      const Ent e = E[R(E.size())]; auto r = refsIn(t, e); if (r.empty()) break; const auto q = r[R(r.size())]; const int to = std::atoi(t.c_str() + q.first + 1); if (R(2)) { replace(q.first, q.second, "#" + std::to_string(e.id)); break; }
      replace(q.first, q.second, "#" + std::to_string(e.id)); E = records(t); for (const Ent& f : E) if (f.id == to) { auto s = refsIn(t, f); if (!s.empty()) { const auto z = s[R(s.size())]; replace(z.first, z.second, "#" + std::to_string(e.id)); } break; } break; }
    case Extreme: { static const char* W[] = {"1.E308", "-1.E308", "1.E-320", "0.", "-0.", "1.E400", "-1.E400", "9.9E99999", "1.#QNAN", "NAN", "INF", "-1.", "123456789012345678901234567890.", "4.9E-324", "1.7976931348623157E308", "2.E9", "-2.E9", "1.E-30"};
      const size_t m = 1 + R(3); for (size_t k = 0; k < m; ++k) { E = records(t); const Ent& e = E[R(E.size())]; auto r = numbersIn(t, e); if (r.empty()) continue; const auto q = r[R(r.size())]; replace(q.first, q.second, W[R(sizeof W / sizeof *W)]); } break; }
    case Degree: { const size_t i = pickRec(R, t, E, {"*B_SPLINE_CURVE", "*B_SPLINE_SURFACE", "*BEZIER"}); if (i == std::string::npos) break; auto r = numbersIn(t, E[i]); if (r.empty()) break; static const char* W[] = {"0", "-1", "26", "100", "1000000", "2147483647", "1.E9", "3.5", "2.0000000001"}; const auto q = r[R(std::min<size_t>(2, r.size()))]; replace(q.first, q.second, W[R(sizeof W / sizeof *W)]); break; }
    case Mult: case KnotVal: { const size_t i = pickRec(R, t, E, {"*B_SPLINE_CURVE_WITH_KNOTS", "*B_SPLINE_SURFACE_WITH_KNOTS", "*B_SPLINE_CURVE", "*B_SPLINE_SURFACE"}); if (i == std::string::npos) break; auto L = listsIn(t, E[i]);
      // the lists of numbers only (no references, no lists in them)
      std::vector<std::pair<size_t, size_t>> nl; for (const auto& l : L) { const std::string s = t.substr(l.first, l.second - l.first); if (s.find('#') == std::string::npos && s.find('(', 1) == std::string::npos && s.size() > 2) nl.push_back(l); } if (nl.empty()) break;
      const auto l = nl[R(nl.size())]; std::vector<std::string> v; { std::string s = t.substr(l.first + 1, l.second - l.first - 2), x; for (char c : s) { if (c == ',') { v.push_back(x); x.clear(); } else x += c; } v.push_back(x); }
      const size_t j = R(v.size()); static const char* M[] = {"0", "-3", "100000", "2000000000", "1.E9", "2147483647"}; static const char* K[] = {"1.E300", "-1.E300", "NAN", "1.E-320"};
      switch (R(5)) { case 0: v[j] = kind == Mult ? M[R(6)] : K[R(4)]; break; case 1: if (j + 1 < v.size()) v[j] = v[j + 1]; break; case 2: v.insert(v.begin() + (long long)j, v[j]); break; case 3: if (v.size() > 1) v.erase(v.begin() + (long long)j); break; default: std::reverse(v.begin(), v.end()); }
      std::string s = "("; for (size_t k = 0; k < v.size(); ++k) s += (k ? "," : "") + v[k]; replace(l.first, l.second, s + ")"); break; }
    case EmptyList: { const Ent& e = E[R(E.size())]; auto L = listsIn(t, e); if (L.empty()) break; const auto l = L[R(L.size())]; replace(l.first, l.second, "()"); break; }
    case Units: { // another unit for lengths: the shape stays, in the new unit
      static const struct { const char* p; double m; } P[] = {{".MILLI.", 1e-3}, {".CENTI.", 1e-2}, {".KILO.", 1e3}, {".MICRO.", 1e-6}, {"$", 1}, {".DECI.", 0.1}};
      size_t a = t.find("SI_UNIT(.MILLI.,.METRE.)"); double was = 1e-3; if (a == std::string::npos) { a = t.find("SI_UNIT($,.METRE.)"); was = 1; } if (a == std::string::npos) { a = t.find("SI_UNIT(.CENTI.,.METRE.)"); was = 1e-2; } if (a == std::string::npos) break;
      if (t.find("CONVERSION_BASED_UNIT") != std::string::npos && t.find("LENGTH_UNIT", t.find("CONVERSION_BASED_UNIT")) != std::string::npos) break;  // (a unit made of the one changed: not this simple)
      const auto& q = P[R(6)]; const size_t b = t.find(')', a); replace(a, b + 1, std::string("SI_UNIT(") + q.p + ",.METRE.)"); (void)was; (void)q.m; break; }  // (the numbers stay the file's: so does the volume)
    case Flags: { // .T. and .F. of faces, bounds and oriented edges: the reader mends them
      const size_t i = pickRec(R, t, E, {"ADVANCED_FACE", "FACE_OUTER_BOUND", "FACE_BOUND", "ORIENTED_EDGE"}); if (i == std::string::npos) break; const Ent& e = E[i]; const size_t p = t.rfind('.', e.end - 1); if (p == std::string::npos || p < e.body + 2) break; const size_t q = t.rfind('.', p - 1); if (q + 2 != p) break; t[q + 1] = t[q + 1] == 'T' ? 'F' : 'T';
      if (typeOf(t, e) == "ADVANCED_FACE") scale = 0;  // (the sense of a face of a sphere or a torus with one ring says which of the two parts it is: the shape may change)
      break; }
    case DupId: { const Ent a = E[R(E.size())], b = E[R(E.size())]; const std::string body = t.substr(b.body, b.end - b.body); const std::string w = "\n#" + std::to_string(a.id) + "=" + body + ";"; const size_t at = R(2) ? a.at : std::min(t.size(), E.back().end + 1); t.insert(at, w); break; }
    case HugeList: { const size_t i = pickRec(R, t, E, {"*B_SPLINE", "POLYLINE", "EDGE_LOOP", "CLOSED_SHELL", "*FACE"}); if (i == std::string::npos) break; auto L = listsIn(t, E[i]); if (L.empty()) break; const auto l = L[R(L.size())]; const std::string in = t.substr(l.first + 1, l.second - l.first - 2); if (in.empty()) break; const size_t times = (size_t)1 << (4 + R(14)); std::string s = "("; s.reserve(in.size() * times + 2); for (size_t k = 0; k < times && s.size() < 50000000; ++k) { if (k) s += ','; s += in; } replace(l.first, l.second, s + ")"); break; }
    case Byte: { const size_t m = 1 + R(8); const size_t d = t.find("DATA;"); for (size_t k = 0; k < m; ++k) { const size_t p = d + 5 + R(t.size() - d - 5); t[p] = (char)(R(256)); } break; }
    case LongDigits: { const Ent& e = E[R(E.size())]; auto r = numbersIn(t, e); if (r.empty()) break; const auto q = r[R(r.size())]; std::string w = R(2) ? "1" : "0."; w.append(300 + R(5000), '0'); if (R(2)) w += "1"; if (R(2)) w += "E-" + std::to_string(R(400)); replace(q.first, q.second, w); break; }
    case Shuffle: { // the records in another order
      const size_t a = E.front().at, b = std::min(t.size(), E.back().end + 1); std::vector<std::string> L; for (const Ent& e : E) L.push_back(t.substr(e.at, e.end + 1 - e.at)); for (size_t k = L.size(); k > 1; --k) std::swap(L[k - 1], L[R(k)]); std::string s; for (const auto& x : L) s += x + "\n"; replace(a, b, s); break; }
    case Renumber: { // other numbers for the records (a permutation, the large ones too)
      std::map<int, int> to; std::vector<int> ids; for (const Ent& e : E) ids.push_back(e.id); std::vector<int> nw = ids; const int off = R(2) ? 0 : (int)(1000000 + R(100000000)); for (size_t k = nw.size(); k > 1; --k) std::swap(nw[k - 1], nw[R(k)]); for (size_t k = 0; k < ids.size(); ++k) to[ids[k]] = nw[k] + off;
      std::string s = t.substr(0, E.front().at); size_t i = E.front().at; const size_t end = t.find("ENDSEC", E.back().end); const size_t stop = end == std::string::npos ? t.size() : end;
      while (i < stop) { const char c = t[i]; if (c == '\'') { size_t j = i + 1; while (j < stop && t[j] != '\'') ++j; s += t.substr(i, j + 1 - i); i = j + 1; continue; } if (c == '#') { size_t j = i + 1; int id = 0; while (j < stop && std::isdigit((unsigned char)t[j])) { id = id * 10 + (t[j] - '0'); ++j; } auto f = to.find(id); s += "#" + std::to_string(f == to.end() ? id : f->second); i = j; continue; } s += c; ++i; }
      t = s + t.substr(std::min(stop, t.size())); break; }
    case Spaces: { // comments, spaces and line breaks between the tokens
      std::string s; s.reserve(t.size() * 2); const size_t d = t.find("DATA;") + 5; s = t.substr(0, d); bool str = false; for (size_t i = d; i < t.size(); ++i) { const char c = t[i]; if (c == '\'') str = !str; s += c; if (!str && (c == ',' || c == '(' || c == '=' || c == ';') && R(4) == 0) { static const char* W[] = {" ", "\n", "\r\n", "  /* a comment, with ; and ' */ ", "\t"}; s += W[R(5)]; } } t = s; break; }
    case SwapRefs: { const Ent& e = E[R(E.size())]; auto r = refsIn(t, e); if (r.size() < 2) break; const size_t a = R(r.size()), b = R(r.size()); if (a == b) break; const auto x = r[std::min(a, b)], y = r[std::max(a, b)]; const std::string sx = t.substr(x.first, x.second - x.first), sy = t.substr(y.first, y.second - y.first); replace(y.first, y.second, sx); replace(x.first, x.second, sy); break; }
    case ZeroVec: { // a direction or a vector of length 0, or points made one
      const size_t i = pickRec(R, t, E, {"DIRECTION", "VECTOR", "CARTESIAN_POINT"}); if (i == std::string::npos) break; const Ent& e = E[i]; const std::string ty = typeOf(t, e); if (ty == "VECTOR") { auto r = numbersIn(t, e); if (!r.empty()) replace(r.back().first, r.back().second, "0."); break; }
      auto L = listsIn(t, e); if (L.empty()) break; if (ty == "CARTESIAN_POINT" && E.size() > 1) { const size_t j = pickRec(R, t, E, {"CARTESIAN_POINT"}); auto M = listsIn(t, E[j]); if (M.empty()) break; const std::string w = t.substr(M[0].first, M[0].second - M[0].first); replace(L[0].first, L[0].second, w); break; } replace(L[0].first, L[0].second, "(0.,0.,0.)"); break; }
  }
  return t; }

// ---- the judges
struct Verdict { int solids = 0, ok = 0; double volume = 0; std::string bad; };
static Verdict judge(const std::string& text, bool placed, bool mesh) {
  Verdict v; ReadOptions O; O.placed = placed; std::vector<StepSolid> r;
  try { r = readStepFast(text, O); } catch (const FastError&) { v.solids = -1; return v; }
  v.solids = (int)r.size();
  for (const StepSolid& s : r) { if (!s.ok) continue; ++v.ok; std::string why;
    if (!std::isfinite(s.volume) || !(s.volume > 0)) { v.bad = "a volume that is no positive number"; return v; }
    v.volume += s.volume;
    const double fv = fastVolume(s.s); if (!(std::fabs(fv - s.volume) <= 1e-6 * std::fabs(s.volume))) { v.bad = "the volume told " + std::to_string(s.volume) + " is not that of the solid " + std::to_string(fv); return v; }
    if (!fastCheck(s.s, &why)) { v.bad = "returned, not sound: " + why; return v; }
    if (mesh && s.gap <= 1e-4 * fvol::edgeBox(s.s).size()) { MeshReport m;  // (edges as far off as the reader lets them be (1e-2): the triangles follow the edges, the volume the faces)
      try { m = checkMesh(meshSolid(s.s)); } catch (const std::exception& e) { continue; }
      if (!m.failed && !m.open && !m.crossed && !(std::fabs(m.volume - s.volume) <= 1e-2 * s.volume)) { v.bad = "the triangles hold " + std::to_string(m.volume) + ", the reader says " + std::to_string(s.volume); return v; } } }
  return v; }

int main(int argc, char** argv) {
  if (argc >= 3 && std::string(argv[1]) == "--one") { const std::string t = slurp(argv[2]); for (bool p : {false, true}) { const double t0 = now(); Verdict v; try { v = judge(t, p, true); } catch (const std::exception& e) { v.bad = std::string("exception ") + e.what(); } std::printf("%s placed %d: solids %d ok %d volume %.12g %.3f s %s\n", argv[2], (int)p, v.solids, v.ok, v.volume, now() - t0, v.bad.c_str()); } return 0; }
  if (argc < 4) { std::fprintf(stderr, "fb_read_fuzz <samples-dir> <seed> <count> [first] [kind]\n"); return 2; }
  std::vector<std::string> files; for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) { const std::string x = e.path().extension().string(); if (x == ".step" || x == ".stp") files.push_back(e.path().string()); } std::sort(files.begin(), files.end());
  const unsigned long long seed = std::strtoull(argv[2], nullptr, 10); const long long count = std::atoll(argv[3]), first = argc > 4 ? std::atoll(argv[4]) : 0; const int only = argc > 5 ? std::atoi(argv[5]) : -1;
  const char* od = std::getenv("FUZZ_OUT"); const std::string out = od && *od ? od : "fuzz_out"; std::filesystem::create_directories(out);
  // the untouched files, once: what they hold (the large ones are left out of the cases unless FUZZ_LARGE)
  std::map<std::string, std::string> text; std::map<std::string, Verdict> base[2]; std::vector<std::string> use; const bool large = std::getenv("FUZZ_LARGE") != nullptr;
  for (const auto& f : files) { std::string t = slurp(f); if (t.size() > 400000 && !large) continue; text[f] = t; use.push_back(f); }
  int bad = 0, refused = 0, okc = 0, slow = 0; double worst = 0; std::string worstName;
  for (long long k = first; k < count; ++k) {
    Rng R(seed * 0x9E3779B97F4A7C15ull + (unsigned long long)k); const std::string& f = use[R(use.size())]; const int kind = only >= 0 ? only : (int)R(NKinds); const bool placed = R(2);
    std::printf("case %lld %s %s\n", k, kindName[kind], f.c_str()); std::fflush(stdout);
    double scale = 1; const std::string t = mutate(text[f], kind, R, scale); if (std::getenv("FUZZ_DUMP")) std::ofstream(out + "/case_" + std::to_string(seed) + "_" + std::to_string(k) + (placed ? "_placed" : "") + ".step", std::ios::binary) << t; const double t0 = now(); Verdict v; std::string what;
    try { v = judge(t, placed, R(4) == 0); } catch (const std::exception& e) { v.bad = std::string("an exception that is not FastError: ") + e.what(); } catch (...) { v.bad = "an exception of no kind"; }
    const double dt = now() - t0; if (dt > worst) { worst = dt; worstName = std::to_string(k); } if (dt > 10) { ++slow; v.bad += (v.bad.empty() ? "" : "; ") + std::string("took ") + std::to_string(dt) + " s"; }
    if (v.bad.empty() && keeps(kind) && scale != 0 && !(kind == Units && placed) && v.solids >= 0 && v.ok > 0) { // the shape is the same: so is the volume, of the same solids
      Verdict& b = base[placed][f]; if (b.solids == 0 && b.ok == 0 && b.bad.empty()) { try { b = judge(text[f], placed, false); } catch (const std::exception& e) { b.bad = e.what(); } if (b.solids == 0) b.bad = "nothing"; }
      const double want = b.volume * scale * scale * scale; if (b.bad.empty() && v.ok == b.ok && !(std::fabs(v.volume - want) <= 1e-7 * want)) v.bad = "the shape is the same, the volume is not: " + std::to_string(v.volume) + " for " + std::to_string(want);
      if (b.bad.empty() && v.ok > b.ok) v.bad = "more solids than in the untouched file: " + std::to_string(v.ok) + " for " + std::to_string(b.ok); }
    if (!v.bad.empty()) { ++bad; std::printf("BAD %lld %s %s: %s\n", k, kindName[kind], f.c_str(), v.bad.c_str()); std::ofstream(out + "/" + kindName[kind] + "_" + std::to_string(seed) + "_" + std::to_string(k) + (placed ? "_placed" : "") + ".step", std::ios::binary) << t; }
    else if (v.solids < 0 || v.ok == 0) ++refused; else ++okc;
    std::printf("done %lld %.3f s solids %d ok %d\n", k, dt, v.solids, v.ok); std::fflush(stdout); }
  std::printf("cases %lld: read %d, refused %d, BAD %d, slow %d, slowest %.3f s (case %s)\n", count - first, okc, refused, bad, slow, worst, worstName.c_str()); return bad ? 1 : 0; }
