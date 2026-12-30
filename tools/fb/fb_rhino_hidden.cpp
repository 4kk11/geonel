// fb_rhino_hidden.cpp - drawings with their hidden lines (fast/fb_hidden.hpp) held against HiddenLineDrawing of Rhino 8 (Make2D).
//   c++ -std=c++17 -O2 -Iinclude/ek -Itests -o build/rhino_hidden tools/fb/fb_rhino_hidden.cpp && mkdir -p build/hidden
//   build/rhino_hidden make build/hidden [parts.step ...]      the bodies as STEP files, and what ours makes of them (ours.jsonl). Parts: files of one's own choice, such as those of NIST; they are not in the repository
//   python3 tools/rhino/mac_rhino.py run tools/rhino/compare_make2d.py build/hidden     the same drawings by Rhino (starts a Rhino of its own, and closes only that): lengths side by side, places of its lines (rhino.txt)
//   build/rhino_hidden judge build/hidden [the same parts]     where the two say other things of a place, triangles thrown at it tell who is right
#include "fast/fb_cap.hpp"
#include "fast/fb_fillet.hpp"
#include "fast/fb_hidden.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_open.hpp"
#include "tests_fast_shapes.hpp"
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>

struct Case { std::string name; std::vector<Solid> s; std::vector<P3> d; };
static P3 any3(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static P3 way3() { for (;;) { const P3 p = any3(1); if (norm(p) > 0.1 && norm(p) < 1) return unit(p); } }
static double total(const std::vector<Path>& l) { double s = 0; for (const Path& w : l) s += wireLength(w); return s; }
static Box boxOf(const std::vector<Solid>& l) { Box b; for (const Solid& s : l) { const Box c = fmeet::boxOfAll(s); b.add(c.lo); b.add(c.hi); } return b; }
static Solid someone(int i) { const Shape a = any(i % 9, frameZ(any3(0.4), way3(), way3()), 0, false); if (i % 3) return a.s; const Shape b = any((int)(rng() % 9), frameZ(any3(0.7), way3(), way3()), 0, false); const Op o = (Op)(rng() % 3); try { Solid r = fastBoolean(a.s, b.s, o); return r.f.empty() ? a.s : r; } catch (const FastError&) { return a.s; } }
// the waved upper face of a bumpy block, alone: an open sheet
static Solid bent() {
  std::array<double, 16> h; for (double& x : h) x = U(-0.6, 0.6); const Solid B = makeBumpy(frameZ(any3(0.6), way3(), way3()), U(1, 2.5), U(1, 2.5), h); Solid S; S.tol = B.tol; for (Face F : B.f) { if (F.s.kind != Surf::BSpline) continue; std::map<int, int> e, v; for (Ring& r : F.rings) for (Half& x : r.h) { if (!e.count(x.e)) { Edge E = B.e[(size_t)x.e]; for (int* k : {&E.v0, &E.v1}) { if (!v.count(*k)) { v[*k] = (int)S.v.size(); S.v.push_back(B.v[(size_t)*k]); } *k = v[*k]; } e[x.e] = (int)S.e.size(); S.e.push_back(E); } x.e = e[x.e]; } S.f.push_back(F); break; } return S; }

static std::vector<Case> cases(int n, char** files) {
  const P3 front{0, -1, 0}, top{0, 0, 1}, slant{1, -2, 1.3}; const std::vector<P3> V{front, top, slant}; std::vector<Case> l; auto box = [](P3 a, P3 b) { return makeBox(a, b); }; const Frame F;
  l.push_back({"box", {box({0, 0, 0}, {4, 3, 2})}, V}); l.push_back({"behind", {box({0, 0, 0}, {4, 1, 4}), box({1, 3, 1}, {2, 4, 2})}, V}); l.push_back({"behind_half", {box({0, 0, 0}, {4, 1, 4}), box({3, 3, 1}, {6, 4, 2})}, V}); l.push_back({"side_by_side", {box({0, 0, 0}, {4, 1, 4}), box({4, 3, 0}, {6, 4, 4})}, V}); l.push_back({"sunk", {box({0, 0, 0}, {4, 4, 2}), box({1, 1, 1}, {2, 2, 3})}, V}); l.push_back({"rod_through_box", {box({0, 0, 0}, {4, 4, 2}), makeCylinder(frameZ({2, -1, 1}, {0, 1, 0}), 0.6, 6)}, V});
  { Frame o; o.o = {5, 5, -1}; l.push_back({"plate_hole", {fastBoolean(box({0, 0, 0}, {10, 10, 2}), makeCylinder(o, 2, 4), Op::Difference)}, V}); } l.push_back({"rod", {makeCylinder(F, 2, 5)}, V}); l.push_back({"ball", {makeSphere(F, 3)}, V}); l.push_back({"cone", {makeCone(F, 2, 0, 5)}, V}); l.push_back({"ring", {makeTorus(F, 5, 2)}, {front, top, {1, 0, 0.5}, slant}}); l.push_back({"rounded", {rounded(F, 6, 4, 1, 2).s}, V}); l.push_back({"step", {makePrism(F, {{0, 0}, {4, 0}, {4, 1}, {2, 1}, {2, 3}, {0, 3}}, {}, 0, 5)}, {{0, 1, 0}, front, top, slant}}); l.push_back({"filleted", {fastFillet(box({0, 0, 0}, {6, 5, 4}), {{0, 0.7}, {1, 0.7}, {2, 0.7}})}, V});
  rng.seed(5); auto two = [] { const P3 a = way3(), b = way3(); return std::vector<P3>{a, b}; }; for (int i = 0; i < 12; ++i) { const Solid s = someone(i); l.push_back({"some" + std::to_string(i), {s}, two()}); } for (int i = 0; i < 6; ++i) { const Solid s = bent(); l.push_back({"sheet" + std::to_string(i), {s}, two()}); } for (int i = 0; i < 4; ++i) { const Solid a = bent(), b = someone(i + 20); l.push_back({"both" + std::to_string(i), {a, b}, two()}); }
  for (int i = 0; i < n; ++i) { std::ifstream f(files[i], std::ios::binary); std::stringstream t; t << f.rdbuf(); const std::vector<Solid> s = solidsOfStepFast(t.str()); if (s.empty()) { std::printf("%s: no solid\n", files[i]); continue; } l.push_back({"part" + std::to_string(i), s, V}); }
  return l; }
static std::string key(const Case& c, size_t v, int soft) { return c.name + " " + std::to_string(v + 1) + " " + std::to_string(soft); }
static bool drawn(const Case& c, size_t v, int soft, Drawing& D) { std::vector<const Solid*> S; for (const Solid& s : c.s) S.push_back(&s); HiddenOptions o; o.tangent = soft != 0; try { D = hiddenLines(S, c.d[v], {}, o); return true; } catch (const FastError& e) { std::printf("%s: refused, %s: %s\n", key(c, v, soft).c_str(), e.kind.c_str(), e.what()); return false; } }

static void make(const std::string& dir, const std::vector<Case>& l) {
  std::ofstream o(dir + "/ours.jsonl"); int n = 0; for (const Case& c : l) { StepParts P; for (const Solid& s : c.s) { std::vector<int> u(s.e.size(), 0); for (const Face& f : s.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++u[(size_t)h.e]; (std::count(u.begin(), u.end(), 1) ? P.sheets : P.solids).push_back(s); } std::ofstream(dir + "/" + c.name + ".step") << writeStepParts(P);
    for (size_t v = 0; v < c.d.size(); ++v) for (int soft = 0; soft < 2; ++soft) { Drawing D; if (!drawn(c, v, soft, D)) continue; char b[500]; std::snprintf(b, sizeof b, "{\"name\": \"%s\", \"view\": %zu, \"soft\": %d, \"d\": [%.17g, %.17g, %.17g], \"seen\": %.12g, \"hidden\": %.12g, \"doubled\": %.12g}\n", c.name.c_str(), v + 1, soft, c.d[v].x, c.d[v].y, c.d[v].z, total(D.seen), total(D.hidden), D.doubled); o << b; ++n; } }
  std::printf("%zu cases, %d drawings in %s\n", l.size(), n, dir.c_str()); }

struct Lines { const std::vector<Path>& l; std::vector<Box> b; explicit Lines(const std::vector<Path>& p) : l(p) { for (const Path& w : l) { Box c; for (const Strand& s : w) { const Box q = curveBox(s.c, s.t0, s.t1); c.add(q.lo); c.add(q.hi); } b.push_back(c); } } double off(const P3& q, double d) const { for (size_t i = 0; i < l.size(); ++i) { if (q.x < b[i].lo.x - d || q.x > b[i].hi.x + d || q.y < b[i].lo.y - d || q.y > b[i].hi.y + d) continue; double e; wireFoot(l[i], q, &e); d = std::min(d, e); } return d; } };
static void judge(const std::string& dir, const std::vector<Case>& l) {
  struct Dot { bool seen; double w; P3 p; }; std::map<std::string, std::vector<Dot>> of; { std::ifstream f(dir + "/rhino.txt"); std::string s, at; while (std::getline(f, s)) { if (s.rfind("case ", 0) == 0) { at = s.substr(5); of[at]; continue; } char c, kind[80]; Dot d; if (std::sscanf(s.c_str(), "%c %79s %lf %lf %lf %lf", &c, kind, &d.w, &d.p.x, &d.p.y, &d.p.z) != 6) continue; d.seen = c == 'V'; of[at].push_back(d); } }
  if (of.empty()) { std::printf("no rhino.txt in %s: run compare_make2d.py first\n", dir.c_str()); return; } int drawings = 0, ours = 0, theirs = 0; for (const Case& c : l) for (size_t v = 0; v < c.d.size(); ++v) for (int soft = 0; soft < 2; ++soft) { const auto it = of.find(key(c, v, soft)); Drawing D; if (it == of.end() || !drawn(c, v, soft, D)) continue; ++drawings; const double size = boxOf(c.s).size(), e = std::max(3e-5 * size, 3 * D.tol); const Frame f = drawingFrame(c.d[v]); const Lines A(D.seen), B(D.hidden); std::vector<std::array<P3, 3>> tri; bool meshed = false;
    auto over = [&](const P3& p, double z) { if (!meshed) { meshed = true; MeshOptions o; o.sag = 1e-5 * size; o.turn = 0.02; o.most = 400; for (const Solid& s : c.s) for (const FaceMesh& m : meshSolid(s, o).f) for (size_t i = 0; i + 2 < m.tri.size(); i += 3) { std::array<P3, 3> t; for (size_t k = 0; k < 3; ++k) { const P3 q = m.p[(size_t)m.tri[i + k]]; t[k] = {dot(q, f.x), dot(q, f.y), dot(q, f.z)}; } tri.push_back(t); } }
      for (const auto& q : tri) { if (p.x < std::min({q[0].x, q[1].x, q[2].x}) || p.x > std::max({q[0].x, q[1].x, q[2].x}) || p.y < std::min({q[0].y, q[1].y, q[2].y}) || p.y > std::max({q[0].y, q[1].y, q[2].y})) continue; const double a = (q[1].x - q[0].x) * (q[2].y - q[0].y) - (q[1].y - q[0].y) * (q[2].x - q[0].x); if (std::fabs(a) < 1e-14 * size * size) continue; const double u = ((p.x - q[0].x) * (q[2].y - q[0].y) - (p.y - q[0].y) * (q[2].x - q[0].x)) / a, w = ((q[1].x - q[0].x) * (p.y - q[0].y) - (q[1].y - q[0].y) * (p.x - q[0].x)) / a; if (u >= 0 && w >= 0 && u + w <= 1 && q[0].z + u * (q[1].z - q[0].z) + w * (q[2].z - q[0].z) > z) return true; } return false; };
    // of the length where the two differ: we are right, Rhino is right, right behind a line that is seen (within 1e-4 of the size: the look past its border is no proof), not to be told; and lines that ours has not
    double same = 0, us = 0, them = 0, close = 0, open = 0, none = 0; P3 at; for (const Dot& d : it->second) { const P3 q{dot(d.p, f.x), dot(d.p, f.y), 0}; const double a = A.off(q, 0.1 * size), b = B.off(q, 0.1 * size), z = dot(d.p, f.z); if (std::min(a, b) > e) { none += d.w; continue; } if ((d.seen ? a : b) <= e) { same += d.w; continue; } bool free_ = false, all = true; for (int k = 0; k < 16; ++k) { const P3 y = q + P3{std::cos(TWO_PI * k / 16 + 0.1), std::sin(TWO_PI * k / 16 + 0.1), 0} * (1e-4 * size); free_ = free_ || !over(y, z + 1e-5 * size); all = all && over(y, z + 1e-4 * size); } if (free_ == d.seen && (free_ || all)) { if (d.seen && a <= 1e-4 * size) close += d.w; else { them += d.w; at = q; } } else if (free_ || all) us += d.w; else open += d.w; }
    if (us + them + close + open + none > 1e-4 * size) { std::printf("%-18s same %.5g, ours right %.4g, Rhino right %.4g, right behind a seen line %.4g, not told %.4g, not in ours %.4g", it->first.c_str(), same, us, them, close, open, none); if (them > 0) std::printf("  (at %.5g %.5g)", at.x, at.y); std::printf("\n"); } ours += us > 1e-4 * size; theirs += them > 1e-4 * size; }
  std::printf("%d drawings: Rhino is wrong somewhere in %d, ours in %d\n", drawings, ours, theirs); }

int main(int n, char** v) {
  if (n < 3 || (std::strcmp(v[1], "make") && std::strcmp(v[1], "judge"))) { std::printf("rhino_hidden make|judge FOLDER [parts.step ...]\n"); return 2; }
  const std::vector<Case> l = cases(n - 3, v + 3); if (!std::strcmp(v[1], "make")) make(v[2], l); else judge(v[2], l); return 0; }
