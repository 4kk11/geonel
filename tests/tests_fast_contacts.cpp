// tests_fast_contacts — results that touch themselves in lines and points, where they are asked for (Options::contacts, fb_contact.hpp).
//   FCT_N=n   random cases (default 400)      FCT_SEED=s      FCT_VERBOSE=1   every case      FCT_ONE=i   only that random case
// The referees: the volume and the place of touch by formula (not by the engine); the STEP file read back; and, for every
// case, what the Boolean says that is not asked: it must refuse, or give a solid that touches nothing.
#include "fast/fb_affine.hpp"
#include "fast/fb_boolean.hpp"
#include "fast/fb_entry.hpp"
#include "fast/fb_fillet.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_offset.hpp"
#include "fast/fb_split.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_volume.hpp"
#include <cstdio>
#include <random>
using namespace fb;

static long long g_n = 0, g_bad = 0; static bool g_verbose = false;
static void ok(bool c, const std::string& what) { ++g_n; if (!c) { ++g_bad; if (g_bad < 200) std::printf("FAILED %s\n", what.c_str()); } }
static std::string str(double x) { char b[40]; std::snprintf(b, sizeof b, "%.12g", x); return b; }
static void part(const char* w) { std::printf("%s: %lld checks, %lld failed\n", w, g_n, g_bad); }

static Frame at(double x, double y, double z) { Frame f; f.o = {x, y, z}; return f; }
static Solid box(double x, double y, double z, double X, double Y, double Z) { return makeBox({x, y, z}, {X, Y, Z}); }
static Solid cyl(double x, double y, double z, double r, double h) { return makeCylinder(at(x, y, z), r, h); }
static Solid ball(double x, double y, double z, double r) { return makeSphere(at(x, y, z), r); }
static std::vector<Frame> poses() { Frame t = frameZ({3, -7, 2}, unit(P3{0.3, 0.7, -0.5})), f = t; f.o = {1500, -900, 1800}; return {Frame(), t, f}; }

// where it should touch: a point, or a line as three points of it and its length
struct Want { bool line; P3 a, m, b; double len; };
static Want pt(const P3& p) { return {false, p, p, p, 0}; }
static Want seg(const P3& a, const P3& b) { return {true, a, (a + b) * 0.5, b, dist(a, b)}; }

struct Told { bool solved = false, untold = false, apart = false; std::string kind, why; Solid s; std::vector<Contact> c; };
static Told ask(const Solid& A, const Solid& B, Op op, bool asked, double tol = 0) { Told t; Options o; o.merge = 1; o.tol = tol; if (asked) o.contacts = &t.c; try { t.s = fastBoolean(A, B, op, o); t.solved = true; } catch (const FastError& e) { t.kind = e.kind; t.why = e.what(); } return t; }

static double vol(const Solid& s) { return s.f.empty() ? 0 : fastVolume(s); }
// each place is on the two faces it names, by the surfaces, and the two look at each other there
static bool sound(const Solid& S) { ftouch::Faces F(S); for (const Contact& c : S.contacts) { if (c.fa == c.fb || c.fa < 0 || c.fb < 0 || c.fa >= (int)S.f.size() || c.fb >= (int)S.f.size()) return false; for (double k : {0.0, 0.3, 0.5, 0.8, 1.0}) { const P3 p = ftouch::at(c, k); for (int f : {c.fa, c.fb}) if (ftouch::offSurf(S.f[(size_t)f].s, p) > 4 * std::max(S.tol, c.tol)) return false; if (!c.line) break; if (F.on(c.fa, p, 4 * std::max(S.tol, c.tol)) > 0 && F.on(c.fb, p, 4 * std::max(S.tol, c.tol)) > 0 && dot(ftouch::outward(S.f[(size_t)c.fa], p), ftouch::outward(S.f[(size_t)c.fb], p)) > -0.99) return false; } } return true; }
static bool found(const std::vector<Contact>& l, const std::vector<Want>& w, double near) {
  if (l.size() != w.size()) return false; std::vector<char> used(l.size(), 0); for (const Want& x : w) { bool had = false; for (size_t i = 0; i < l.size() && !had; ++i) { const Contact& c = l[i]; if (used[i] || c.line != x.line) continue; if (x.line ? ftouch::away(c, x.a) > near || ftouch::away(c, x.m) > near || ftouch::away(c, x.b) > near || std::fabs(ftouch::length(c.c, c.t0, c.t1) - x.len) > 4 * near + 0.01 * x.len * (c.c.kind != Curve::Line) : dist(c.p, x.a) > near) continue; used[i] = had = true; } if (!had) return false; } return true; }

static Solid asked(const std::string& nm, const Solid& A, const Solid& B, Op op, double want, const std::vector<Want>& w, bool file = true, double rel = 1e-9) {
  const Told t = ask(A, B, op, true), u = ask(A, B, op, false); if (g_verbose) std::printf("%s: %s %s\n", nm.c_str(), t.solved ? "solved" : t.why.c_str(), u.solved ? "(unasked: solved)" : u.why.c_str());
  ok(t.solved, nm + ": " + t.why); if (!t.solved) return {}; const double v = vol(t.s); ok(std::fabs(v - want) <= rel * std::fabs(want), nm + ": the volume " + str(v) + " and not " + str(want)); std::string why; ok(t.s.f.empty() || fastCheck(t.s, &why), nm + " check: " + why); ok(t.c.size() == t.s.contacts.size(), nm + ": told as often as kept");
  if (g_verbose) for (const Contact& c : t.c) std::printf("   %s %.9g %.9g %.9g, %.9g %.9g %.9g faces %d %d\n", c.line ? "line" : "point", ftouch::at(c, 0).x, ftouch::at(c, 0).y, ftouch::at(c, 0).z, ftouch::at(c, 1).x, ftouch::at(c, 1).y, ftouch::at(c, 1).z, c.fa, c.fb);
  const double near = std::max(1e-6 * boxOf(A).size(), 20 * t.s.tol); ok(found(t.c, w, near), nm + ": " + std::to_string(t.c.size()) + " places, or not where they should be, for " + std::to_string(w.size())); ok(sound(t.s), nm + ": the places on their faces");
  ok(u.solved ? u.s.contacts.empty() && (w.empty() || op == Op::Union) : u.kind == "config" && !w.empty(), nm + ": not asked " + (u.solved ? "it is solved" : u.why));  // (two solids that touch in a corner came as two before as well)
  if (file && !t.s.f.empty()) { double back = 0; bool good = true; for (const StepSolid& s : readStepFast(writeStepFast(t.s))) { good = good && s.ok; back += s.volume; } ok(good && std::fabs(back - want) <= 10 * rel * want, nm + ": the file read back"); } return t.s; }
static void refused(const std::string& nm, const Solid& A, const Solid& B, Op op) { for (bool a : {false, true}) { const Told t = ask(A, B, op, a); ok(!t.solved && t.kind == "config", nm + (a ? " asked: " : ": ") + (t.solved ? "solved" : t.kind + " " + t.why)); } }
static std::vector<Want> in(const Frame& f, std::vector<Want> l) { for (Want& w : l) for (P3* p : {&w.a, &w.m, &w.b}) *p = f.at(p->x, p->y, p->z); return l; }

static void known() {
  int k = 0; for (const Frame& f : poses()) { const std::string s = " " + std::to_string(k++); const auto m = [&](const Solid& q) { return moved(q, f); }; const Solid b = m(box(0, 0, 0, 20, 20, 20));
    const auto go = [&](const char* nm, const Solid& A, const Solid& B, Op op, double v, const std::vector<Want>& w) { return asked(nm + s, A, B, op, v, in(f, w)); };
    go("a hole along a wall", b, m(cyl(5, 10, -5, 5, 30)), Op::Difference, 8000 - 500 * PI, {seg({0, 10, 0}, {0, 10, 20})});
    go("a hole along two walls", b, m(cyl(4, 4, 0, 4, 20)), Op::Difference, 8000 - 320 * PI, {seg({4, 0, 0}, {4, 0, 20}), seg({0, 4, 0}, {0, 4, 20})});
    go("a hole along a round wall", m(cyl(0, 0, 0, 10, 20)), m(cyl(4, 0, 5, 6, 25)), Op::Difference, 1460 * PI, {seg({10, 0, 5}, {10, 0, 20})});
    go("a hollow under a face", b, m(ball(10, 10, 14, 6)), Op::Difference, 8000 - 288 * PI, {pt({10, 10, 20})});
    go("a ball on a face", b, m(ball(10, 10, 26, 6)), Op::Union, 8000 + 288 * PI, {pt({10, 10, 20})});
    go("a short pin along a wall", b, m(cyl(-3, 10, 4, 3, 7)), Op::Union, 8000 + 63 * PI, {seg({0, 10, 4}, {0, 10, 11})});
    go("two pins side by side", m(cyl(0, 0, 0, 3, 9)), m(cyl(7, 0, 5, 4, 12)), Op::Union, (81 + 192) * PI, {seg({3, 0, 5}, {3, 0, 9})});
    go("two pins crosswise", m(cyl(0, 0, -10, 3, 20)), m(makeCylinder(frameZ({7, -10, 0}, {0, 1, 0}), 4, 20)), Op::Union, (180 + 320) * PI, {pt({3, 0, 0})});
    go("a ball filling a pipe", m(cyl(0, 0, 0, 10, 40)), m(ball(0, 0, 18, 10)), Op::Difference, 4000 * PI - 4000 * PI / 3, {{true, {10, 0, 18}, {0, 10, 18}, {-10, 0, 18}, 20 * PI}});
    go("a ring under a face", b, m(makeTorus(at(10, 10, 17), 6, 3)), Op::Difference, 8000 - 2 * PI * PI * 54, {{true, {16, 10, 20}, {10, 16, 20}, {4, 10, 20}, 12 * PI}});
    go("two balls", m(ball(0, 0, 0, 3)), m(ball(0, 0, 8, 5)), Op::Union, 4 * PI / 3 * (27 + 125), {pt({0, 0, 3})});
    go("a ball in a ball", m(ball(0, 0, 0, 5)), m(ball(0, 0, 2, 3)), Op::Difference, 4 * PI / 3 * (125 - 27), {pt({0, 0, 5})});
    // corners
    go("a cone on its tip", b, m(makeCone(frameZ({10, 10, 28}, {0, 0, -1}), 4, 0, 8)), Op::Union, 8000 + 128 * PI / 3, {pt({10, 10, 20})});
    go("two boxes in a corner", b, m(box(20, 20, 20, 25, 25, 25)), Op::Union, 8125, {pt({20, 20, 20})});
    // nothing there of what would touch
    go("a hole along a wall, what is common", b, m(cyl(5, 10, -5, 5, 30)), Op::Intersection, 500 * PI, {}); go("a ball on a face, taken off", b, m(ball(10, 10, 26, 6)), Op::Difference, 8000, {});
    // two pockets from above and from below that meet in one corner: one solid that touches itself
    const Solid one = asked("a pocket" + s, b, m(box(-1, -1, 10, 8, 8, 21)), Op::Difference, 8000 - 640, {}), two = go("two pockets in a corner", one, m(box(8, 8, -1, 21, 21, 10)), Op::Difference, 8000 - 640 - 1440, {pt({8, 8, 10})});
    ok(two.contacts.size() == 1, "one place");
    // the same as some files have it (cad-steps 00066836, 00071195, 00080409): one vertex for both corners, and no place told
    { Solid file = two; file.contacts.clear(); int a = -1, c = -1; const P3 p = f.at(8, 8, 10); for (size_t i = 0; i < file.v.size(); ++i) if (dist(file.v[i].p, p) < 1e-6) (a < 0 ? a : c) = (int)i; ok(a >= 0 && c >= 0, "two vertices in the corner"); for (Edge& e : file.e) { if (e.v0 == c) e.v0 = a; if (e.v1 == c) e.v1 = a; } std::string why; ok(!fastCheck(file, &why), "a pinched solid does not pass by itself");
      go("a pinched solid, a hole beside", file, m(cyl(16, 4, -1, 2, 30)), Op::Difference, 8000 - 640 - 1440 - 80 * PI, {pt({8, 8, 10})}); go("a pinched solid, a pin on it", file, m(cyl(16, 4, 15, 2, 30)), Op::Union, 8000 - 640 - 1440 + 100 * PI, {pt({8, 8, 10})}); go("a pinched solid, the corner cut off", file, m(box(5, 5, 5, 12, 12, 12)), Op::Difference, 8000 - 640 - 1440 - (343 - 3 * 3 * 2 - 4 * 4 * 5), {}); }
    // along edges: both as they are, and the stretches they have both
    const Solid pair = go("two boxes along an edge", b, m(box(20, 20, 0, 25, 25, 20)), Op::Union, 8500, {seg({20, 20, 0}, {20, 20, 20})}); ok(pair.f.size() == 12 && pair.e.size() == 24 && pair.v.size() == 16, "both as they are" + s);
    go("two boxes along a part of an edge", b, m(box(20, 20, 7, 25, 25, 31)), Op::Union, 8600, {seg({20, 20, 7}, {20, 20, 20})}); go("two boxes along a part inside an edge", b, m(box(20, 20, 7, 25, 25, 11)), Op::Union, 8100, {seg({20, 20, 7}, {20, 20, 11})});
    go("two boxes, edge across edge", b, m(moved(box(0, 0, 0, 30, 5, 5), [] { Frame q; const double c = std::sqrt(0.5); q.x = {0, 1, 0}; q.y = {c, 0, c}; q.z = {c, 0, -c}; q.o = {20, -5, 20}; std::swap(q.y, q.z); q.y = {c, 0, c}; q.z = cross(q.x, q.y); q.o = {20 , -5, 20}; return q; }())), Op::Union, 8750, {seg({20, 0, 20}, {20, 20, 20})});
    const Frame roof = [] { Frame q; const double c = std::sqrt(0.5); q.x = {c, 0, c}; q.y = {0, 1, 0}; q.z = {-c, 0, c}; q.o = {10, 8, 20}; return q; }();
    go("a roof on its ridge", b, m(moved(box(0, 0, 0, 4, 4, 4), roof)), Op::Union, 8064, {seg({10, 8, 20}, {10, 12, 20})}); go("a roof on its ridge, over the side", b, m(moved(box(0, 0, 0, 4, 40, 4), roof)), Op::Union, 8640, {seg({10, 8, 20}, {10, 20, 20})});
    go("a ridge across an edge", b, m(moved(box(0, 0, 0, 4, 30, 4), [] { Frame q; const double c = std::sqrt(0.5); q.y = {c, 0, -c}; q.x = {0.5, -c, 0.5}; q.z = cross(q.x, q.y); q.o = P3{20, 10, 20} - q.y * 13; return q; }())), Op::Union, 8480, {pt({20, 10, 20})});
    go("a corner on an edge", b, m(makeCone(frameZ({24, 9, 24}, {-1, 0, -1}), 1, 0, std::sqrt(32.0))), Op::Union, 8000 + PI * std::sqrt(32.0) / 3, {pt({20, 9, 20})});
    go("a pin on the rim of a pin", m(cyl(0, 0, 0, 5, 5)), m(cyl(10, 0, 5, 5, 5)), Op::Union, 250 * PI, {pt({5, 0, 5})}); go("a pipe round a pin, end on end", asked("pipe" + s, m(cyl(0, 0, 5, 9, 5)), m(cyl(0, 0, 4, 5, 9)), Op::Difference, 280 * PI, {}), m(cyl(0, 0, 0, 5, 5)), Op::Union, 405 * PI, {{true, {5, 0, 5}, {0, 5, 5}, {-5, 0, 5}, 10 * PI}});
    // three, one after the other
    const Solid three = go("a third box along the first and the second", pair, m(box(20, 0, 20, 25, 20, 26)), Op::Union, 8500 + 600, {seg({20, 20, 0}, {20, 20, 20}), seg({20, 0, 20}, {20, 20, 20}), seg({20, 20, 20}, {25, 20, 20})}); ok(three.contacts.size() == 3, "three places" + s);
    go("a third box far off", pair, m(box(40, 0, 0, 41, 1, 1)), Op::Union, 8501, {seg({20, 20, 0}, {20, 20, 20})}); go("a third box in the corner of the second", pair, m(box(25, 25, 20, 27, 27, 22)), Op::Union, 8508, {seg({20, 20, 0}, {20, 20, 20}), pt({25, 25, 20})});
    // and on: cut across, cut off, joined
    go("the two, cut across", pair, m(box(-1, -1, 12, 30, 30, 30)), Op::Difference, 8500 * 0.6, {seg({20, 20, 0}, {20, 20, 12})}); go("the two, a hole far from the edge", pair, m(cyl(8, 8, -1, 3, 30)), Op::Difference, 8500 - 180 * PI, {seg({20, 20, 0}, {20, 20, 20})}); go("the two, the edge cut off", pair, m(box(18, 18, -1, 22, 22, 21)), Op::Difference, 8500 - 160, {}); go("the two, joined over the edge", pair, m(cyl(20, 20, 0, 3, 20)), Op::Union, 8500 + 90 * PI, {});
    // one lump with four faces at an edge: no two solids to give, refused either way
    refused("one lump that hangs together along an edge" + s, asked("two pockets" + s, b, m(box(-1, -1, -1, 10, 10, 10)), Op::Difference, 7000, {}), m(box(10, 10, -1, 21, 21, 10)), Op::Difference); } }

// what comes out goes in again
static void again() {
  int k = 0; for (const Frame& f : poses()) { const std::string s = " " + std::to_string(k++); const auto m = [&](const Solid& q) { return moved(q, f); }; Solid w = asked("wall" + s, m(box(0, 0, 0, 20, 20, 20)), m(cyl(5, 10, -5, 5, 30)), Op::Difference, 8000 - 500 * PI, in(f, {seg({0, 10, 0}, {0, 10, 20})})); if (w.contacts.empty()) { ok(false, "no wall"); return; } const double a = 400 - 25 * PI;
    asked("cut across" + s, w, m(box(-1, -1, 12, 21, 21, 21)), Op::Difference, 12 * a, in(f, {seg({0, 10, 0}, {0, 10, 12})}));
    asked("a slot across" + s, w, m(box(-1, -1, 6, 21, 21, 9)), Op::Difference, 17 * a, in(f, {seg({0, 10, 0}, {0, 10, 6}), seg({0, 10, 9}, {0, 10, 20})}));
    asked("kept across" + s, w, m(box(-1, -1, 6, 21, 21, 9)), Op::Intersection, 3 * a, in(f, {seg({0, 10, 6}, {0, 10, 9})}));
    asked("the thin place cut off" + s, w, m(box(-1, -1, -1, 5, 21, 21)), Op::Difference, 20 * (300 - 12.5 * PI), {});
    asked("something far off" + s, w, m(box(30, 0, 0, 31, 1, 1)), Op::Union, 20 * a + 1, in(f, {seg({0, 10, 0}, {0, 10, 20})}));
    asked("a hole beside" + s, w, m(cyl(15, 10, -1, 2, 30)), Op::Difference, 20 * a - 80 * PI, in(f, {seg({0, 10, 0}, {0, 10, 20})}));
    asked("filled again" + s, w, m(cyl(5, 10, 0, 5, 20)), Op::Union, 8000, {});
    asked("as a tool" + s, m(box(-10, -10, -10, 30, 30, 5)), w, Op::Difference, 1600 * 15 - 5 * a, in(f, {seg({0, 10, 0}, {0, 10, 5})}));
    asked("a second hole along the same wall" + s, w, m(cyl(1.5, 18, -1, 1.5, 30)), Op::Difference, 20 * a - 45 * PI, in(f, {seg({0, 10, 0}, {0, 10, 20}), seg({0, 18, 0}, {0, 18, 20})}));
    // a block outside against the thin place: no longer thin
    { const Told t = ask(w, m(box(-3, 0, 0, 0, 20, 20)), Op::Union, true); ok(t.solved ? std::fabs(vol(t.s) - 20 * a - 1200) < 1e-6 && t.c.empty() : t.kind == "config" || t.kind == "near", "a block against the thin place" + s + ": " + t.why); }
    // moved, scaled, mirrored, stretched
    Solid big = moved(w, frameZ({1, 2, 3}, unit(P3{1, 2, 3})), 2.5); ok(sound(big) && ftouch::holds(big, big.contacts[0], big.tol) && std::fabs(ftouch::length(big.contacts[0].c, big.contacts[0].t0, big.contacts[0].t1) - 50) < 1e-4, "moved" + s); Affine g; g.x = {1.5, 0, 0}; g.y = {0, 0.7, 0}; g.z = {0.2, 0, 1}; const Solid st = mapped(w, g); ok(sound(st) && ftouch::holds(st, st.contacts[0], st.tol), "stretched" + s); const Solid mi = mirrored(w, {1, 2, 3}, {0, 1, 2}); ok(sound(mi) && ftouch::holds(mi, mi.contacts[0], mi.tol), "mirrored" + s);
    // roundings: an edge far from the place, and one that ends on it
    const P3 up = f.at(20, 10, 20), rim = f.at(0, 3, 20); int far = -1, near = -1; for (size_t e = 0; e < w.e.size(); ++e) { double d; closestOnCurve(w.e[e].c, w.e[e].t0, w.e[e].t1, up, &d); if (d < 1e-6) far = (int)e; closestOnCurve(w.e[e].c, w.e[e].t0, w.e[e].t1, rim, &d); if (d < 1e-6) near = (int)e; }
    if (far < 0 || near < 0) { ok(false, "the edges"); continue; }
    try { const Solid r = fastFillet(w, {{far, 1.0}}); ok(std::fabs(vol(r) - (20 * a - 20 * (1 - PI / 4))) < 1e-5 && r.contacts.size() == 1 && sound(r), "an edge far off rounded" + s); } catch (const FastError& e) { ok(false, "an edge far off rounded" + s + ": " + e.what()); }
    try { fastFillet(w, {{near, 1.0}}); ok(false, "an edge that runs into the place" + s); } catch (const FastError& e) { ok(e.kind == "config", "an edge that runs into the place" + s + ": " + e.what()); }
    try { offsetSolid(w, 0.1); ok(false, "an offset"); } catch (const FastError& e) { ok(e.kind == "config", "an offset is refused" + s); }
    // cut by a sheet: beside the place, and through it
    const auto sheet = [&](const Frame& q) { Solid x; x.tol = w.tol; Frame z; z.o = f.at(q.o.x, q.o.y, q.o.z); const auto d = [&](const P3& p) { return f.x * p.x + f.y * p.y + f.z * p.z; }; z.x = d(q.x); z.y = d(q.y); z.z = d(q.z); const Solid c = makeBox(z, 60, 60, 1); x = c; x.f = {c.f[0]}; ftidy::compact(x); return x; };
    Frame beside_; beside_.o = {12, -20, -20}; beside_.x = {0, 1, 0}; beside_.y = {0, 0, 1}; beside_.z = {1, 0, 0}; Frame through_; through_.o = {-20, -20, 7}; std::vector<Contact> l; Options o; o.contacts = &l;
    try { const auto p = fastSplit(w, sheet(beside_), o); size_t n = 0; double v = 0; for (const auto& q : p) { n += q.s.contacts.size(); v += vol(q.s); ok(sound(q.s), "parts" + s); } ok(p.size() == 2 && n == 1 && l.size() == 1 && std::fabs(v - 20 * a) < 1e-6, "split beside" + s); } catch (const FastError& e) { ok(false, "split beside" + s + ": " + e.what()); }
    try { fastSplit(w, sheet(through_), o); ok(false, "split through" + s); } catch (const FastError& e) { ok(e.kind == "config", "split through" + s + ": " + e.what()); }
    try { fastSplit(w, sheet(beside_)); ok(false, "split, not asked" + s); } catch (const FastError& e) { ok(e.kind == "config", "split, not asked" + s); }
    // a place that is not there
    { Solid bad = w; bad.contacts[0].fa = (bad.contacts[0].fa + 1) % 5; const Told t = ask(bad, m(cyl(15, 10, -1, 2, 30)), Op::Difference, true); ok(!t.solved, "a place that is not there" + s); } } }

// a hair apart, a hair over one another
static double cut(double r, double x) { return x >= r ? PI * r * r : r * r * (PI - std::acos(x / r)) + x * std::sqrt(r * r - x * x); }  // the disc as far as the line at x from its middle
static void hairs() {  // (not asked, it goes on with a finer tolerance, and a skin or a slit thicker than that is one)
  int solved = 0, told = 0, no = 0; for (const Frame& f : poses()) { const auto m = [&](const Solid& q) { return moved(q, f); }; const Solid b = m(box(0, 0, 0, 20, 20, 20)); const double tol = 1e-6 * 20;
    for (double g : {1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, -1e-9, -1e-8, -1e-7, -1e-6, -1e-5, -1e-4, -1e-3, -1e-2}) for (int k = 0; k < 4; ++k) {
      // g > 0: a skin of that thickness, or a gap of it
      const double r = 5, area = cut(r, r + g); const Solid t = m(k == 0 ? cyl(5 + g, 10, -5, r, 30) : k == 1 ? ball(10, 10, 15 - g, r) : k == 2 ? ball(10, 10, 25 + g, r) : cyl(-5 - g, 10, 4, r, 7)); const double h = std::max(0.0, -g), cap = PI * h * h * (3 * r - h) / 3, V = 500 * PI / 3;
      const double want = k == 0 ? 8000 - 20 * area : k == 1 ? 8000 - (V - cap) : k == 2 ? 8000 + V - cap : 8000 + 7 * area; const Op op = k < 2 ? Op::Difference : Op::Union; const Told a = ask(b, t, op, true), u = ask(b, t, op, false); const std::string nm = "a hair " + str(g) + " shape " + std::to_string(k);
      if (!a.solved) { ++no; ok(!u.solved, nm + ": refused only where it is asked: " + a.why); continue; } ++solved; if (!a.c.empty()) ++told; ok(std::fabs(vol(a.s) - want) <= 1e-6 * want, nm + ": the volume " + str(vol(a.s)) + " and not " + str(want)); ok(sound(a.s), nm + ": the places");
      ok(std::fabs(g) <= 10 * tol || a.c.empty(), nm + ": no touch so far apart"); ok(!a.c.empty() || (u.solved && vol(u.s) == vol(a.s) && u.s.f.size() == a.s.f.size()), nm + ": without a place the answer is the one not asked for"); if (!a.c.empty() && u.solved && op == Op::Difference) ok(std::fabs(g) > 1e-7, nm + ": unasked it is solved"); } }
  std::printf("  hairs: %d solved, %d of them with places, %d refused\n", solved, told, no); }

// free forms: the same shapes with every face a B-spline
static void free() {
  int k = 0, no = 0; for (const Frame& f : poses()) { const std::string s = " (free) " + std::to_string(k++); const auto m = [&](const Solid& q) { return nurbsSolid(moved(q, f), false); }; struct T { const char* n; Solid a, b; Op op; double v; std::vector<Want> w; };
    const std::vector<T> l{{"a hole along a wall", box(0, 0, 0, 20, 20, 20), cyl(5, 10, -5, 5, 30), Op::Difference, 8000 - 500 * PI, {seg({0, 10, 0}, {0, 10, 20})}}, {"a hollow under a face", box(0, 0, 0, 20, 20, 20), ball(10, 10, 14, 6), Op::Difference, 8000 - 288 * PI, {pt({10, 10, 20})}},
      {"a ball on a face", box(0, 0, 0, 20, 20, 20), ball(10, 10, 26, 6), Op::Union, 8000 + 288 * PI, {pt({10, 10, 20})}}, {"two pins crosswise", cyl(0, 0, -10, 3, 20), makeCylinder(frameZ({7, -10, 0}, {0, 1, 0}), 4, 20), Op::Union, 500 * PI, {pt({3, 0, 0})}}, {"two pins side by side", cyl(0, 0, 0, 3, 9), cyl(7, 0, 5, 4, 12), Op::Union, 273 * PI, {seg({3, 0, 5}, {3, 0, 9})}}};
    for (const T& t : l) { const Told a = ask(m(t.a), m(t.b), t.op, true); if (g_verbose) std::printf("%s%s: %s %zu\n", t.n, s.c_str(), a.solved ? "solved" : a.why.c_str(), a.c.size()); if (!a.solved) { ++no; ok(a.kind == "config" || a.kind == "near", t.n + s + ": " + a.kind + " " + a.why); continue; } ok(std::fabs(vol(a.s) - t.v) <= 1e-6 * t.v, t.n + s + ": the volume"); ok(found(a.c, in(f, t.w), 2e-3) && sound(a.s), t.n + s + ": the places, " + std::to_string(a.c.size())); } }
  std::printf("  free forms: %d of 15 refused\n", no); }

static void random(int n, unsigned seed) {
  const char* only = std::getenv("FCT_ONE");  int silent = 0; std::map<int, int> solved, refused_; for (int i = 0; i < n; ++i) { if (only && i != std::atoi(only)) continue; std::mt19937_64 g(seed * 1000003ull + (unsigned)i); const auto U = [&](double a, double b) { return a + (b - a) * (double)(g() >> 11) / 9007199254740992.0; };
    P3 z = unit(P3{U(-1, 1), U(-1, 1), U(-1, 1)}); Frame f = frameZ({U(-50, 50), U(-50, 50), U(-50, 50)}, z); { const double w = U(0, TWO_PI); const P3 x = f.x * std::cos(w) + f.y * std::sin(w); f.y = cross(f.z, x); f.x = x; } if (i % 5 == 4) f.o = f.o * 40;
    const double X = U(8, 30), Y = U(8, 30), Z = U(8, 30); const int k = i % 8; Solid A = box(0, 0, 0, X, Y, Z), B; Op op = Op::Difference; double v = X * Y * Z; std::vector<Want> w; const double r = U(1, 3.5), h = U(2, 12), z0 = U(-h * 0.8, Z * 0.9), lo = std::max(z0, 0.0), hi = std::min(z0 + h, Z), y = U(r + 0.1, Y - r - 0.1);
    if (hi - lo < 0.05) { continue; }
    if (k == 0) { B = cyl(r, y, z0, r, h); v -= PI * r * r * (hi - lo); w = {seg({0, y, lo}, {0, y, hi})}; }
    else if (k == 1) { B = cyl(-r, y, z0, r, h); op = Op::Union; v += PI * r * r * h; w = {seg({0, y, lo}, {0, y, hi})}; }
    else if (k == 2) { const double zz = U(r + 0.1, Z - r - 0.1); B = ball(r, y, zz, r); v -= 4 * PI / 3 * r * r * r; w = {pt({0, y, zz})}; }
    else if (k == 3) { const double zz = U(0.1, Z - 0.1), yy = U(0.1, Y - 0.1); B = ball(-r, yy, zz, r); op = Op::Union; v += 4 * PI / 3 * r * r * r; w = {pt({0, yy, zz})}; }
    else if (k == 4) { const double R = U(4, 9), q = U(0.5, 3.5); A = cyl(0, 0, 0, R, Z); B = cyl((R - q) * std::cos(y), (R - q) * std::sin(y), z0, q, h); v = PI * (R * R * Z - q * q * (hi - lo)); w = {seg({R * std::cos(y), R * std::sin(y), lo}, {R * std::cos(y), R * std::sin(y), hi})}; }
    else if (k == 5) { const double R = U(4, 9), q = U(0.5, 7); A = cyl(0, 0, 0, R, Z); B = cyl((R + q) * std::cos(y), (R + q) * std::sin(y), z0, q, h); op = Op::Union; v = PI * (R * R * Z + q * q * h); w = {seg({R * std::cos(y), R * std::sin(y), lo}, {R * std::cos(y), R * std::sin(y), hi})}; }
    else if (k == 6) { const double R = U(4, 9), q = U(0.5, 3.5), c = U(-0.9, 0.9), s = std::sqrt(1 - c * c); const P3 d{s * std::cos(y), s * std::sin(y), c}; A = ball(0, 0, 0, R); const bool out = g() & 1; B = makeSphere([&] { Frame o; o.o = d * (out ? R + q : R - q); return o; }(), q); op = out ? Op::Union : Op::Difference; v = 4 * PI / 3 * (R * R * R + (out ? 1 : -1) * q * q * q); w = {pt(d * R)}; }
    else { const double a = U(0.15, PI - 0.15), R = U(3, 6), q = U(1, 6), H = 40; A = cyl(0, 0, -20, R, 40); const P3 d{0, std::sin(a), std::cos(a)}; B = makeCylinder(frameZ(P3{R + q, 0, 0} - d * (H / 2), d), q, H); op = Op::Union; v = PI * (R * R * 40 + q * q * H); w = {pt({R, 0, 0})}; }
    A = moved(A, f); B = moved(B, f); const Told t = ask(A, B, op, true); const std::string nm = "random " + std::to_string(i) + " kind " + std::to_string(k); if (g_verbose) std::printf("%s: %s\n", nm.c_str(), t.solved ? "solved" : t.why.c_str()); if (!t.solved) { ++refused_[k]; ok(t.kind == "config" || t.kind == "near", nm + ": " + t.kind + " " + t.why); continue; } ++solved[k];
    ok(std::fabs(vol(t.s) - v) <= 1e-9 * v * (i % 5 == 4 ? 100 : 1), nm + ": the volume " + str(vol(t.s)) + " and not " + str(v)); ok(found(t.c, in(f, w), std::max(1e-4, 20 * t.s.tol)), nm + ": the places, " + std::to_string(t.c.size())); ok(sound(t.s), nm + ": on their faces"); const Told u = ask(A, B, op, false); if ((k == 5 || k == 7) && u.solved && std::fabs(vol(u.s) / v - 1) <= 1e-9) ++silent; else ok(!u.solved && u.kind == "config", nm + ": not asked it is refused as before: " + (u.solved ? "solved, off by " + str(vol(u.s) / v - 1) : u.kind + " " + u.why));
    // a plane through it all: as much on the one side as was, by the sum of both, and the places as well
    if (t.c.size() == 1) { const Contact& c = t.c[0]; const P3 p = ftouch::at(c, U(0.2, 0.8)); Frame q = frameZ(p, unit(c.line ? ftouch::at(c, 1) - ftouch::at(c, 0) + f.x * U(-1, 1) : P3{U(-1, 1), U(-1, 1), U(-1, 1)})); q.o = q.at(-80, -80, 0); if (!c.line) q.o = q.o + q.z * U(0.2, 0.6); const Solid half = makeBox(q, 160, 160, 160); const Told in_ = ask(t.s, half, Op::Intersection, true, t.s.tol), off = ask(t.s, half, Op::Difference, true, t.s.tol);
      if (g_verbose) for (const auto* l : {&t.c, &in_.c, &off.c}) for (const Contact& x : *l) std::printf("   %s %.9g %.9g %.9g faces %d %d tol %.2g\n", x.line ? "line" : "point", x.p.x, x.p.y, x.p.z, x.fa, x.fb, x.tol);
      if (in_.solved && off.solved) { const double sum = vol(in_.s) + vol(off.s); ok(std::fabs(sum - v) <= 1e-8 * v * (i % 5 == 4 ? 100 : 1), nm + ": the two halves"); double len = 0, all = c.line ? ftouch::length(c.c, c.t0, c.t1) : 0; for (const auto* l : {&in_.c, &off.c}) for (const Contact& x : *l) if (x.line) len += ftouch::length(x.c, x.t0, x.t1); ok(std::fabs(len - all) <= 1e-3 * (1 + all) && in_.c.size() + off.c.size() == (c.line ? 2u : 1u), nm + ": the places of the two halves, " + std::to_string(in_.c.size()) + " and " + std::to_string(off.c.size()) + " " + str(len) + " of " + str(all)); }
      else ++refused_[100 + k]; } }
  std::string l; for (const auto& s : solved) l += " " + std::to_string(s.first) + ":" + std::to_string(s.second) + "/" + std::to_string(refused_[s.first]) + "/" + std::to_string(refused_[100 + s.first]); std::printf("  random, kind: solved / refused / halves refused%s; not asked and yet solved (docs/LIMITS.md): %d\n", l.c_str(), silent); }

// what is given without being asked for is given where it is asked for too. Boxes, pins, balls, cones and prisms on a grid, so that they lie along one another in every way
static void noLess(int n, unsigned seed) {
  int both = 0, more = 0, clean = 0, untold = 0, apart = 0, placed = 0, no = 0; for (int i = 0; i < n; ++i) { std::mt19937 g(seed * 7919u + (unsigned)i); const auto R = [&](int a, int b) { return a + (int)(g() % (unsigned)(b - a + 1)); }; const Frame f = poses()[(size_t)(i % 3)];
    const auto any = [&] { const double x = R(0, 4), y = R(0, 4), z = R(0, 4); switch (R(0, 5)) { case 0: case 1: return box(x, y, z, x + R(1, 4), y + R(1, 4), z + R(1, 4)); case 2: return cyl(x, y, z, R(1, 2), R(1, 4)); case 3: return ball(x, y, z, R(1, 2)); case 4: return makeCone(at(x, y, z), R(1, 2), R(0, 1) ? 0 : 0.5, R(1, 4)); default: { Frame q = at(x, y, z); const double c = std::sqrt(0.5); q.x = {c, c, 0}; q.y = {-c, c, 0}; return makeBox(q, R(1, 3) * c, R(1, 3) * c * 2, R(1, 4)); } } };
    const Solid A = moved(any(), f), B = moved(any(), f); for (Op op : {Op::Union, Op::Difference, Op::Intersection}) { const auto run = [&](bool a) { Told t; Options o; o.merge = 1; o.apart = &t.apart; if (a) { o.contacts = &t.c; o.untold = &t.untold; } try { t.s = fastBoolean(A, B, op, o); t.solved = true; } catch (const FastError& e) { t.kind = e.kind; t.why = e.what(); } return t; };
      const Told u = run(false), t = run(true); const std::string nm = "no less " + std::to_string(i) + " op " + std::to_string((int)op); if (!u.solved && !t.solved) { ++no; continue; } ok(t.solved, nm + ": given, but refused where it is asked for: " + t.why); if (!t.solved) continue; if (g_verbose && t.untold) std::printf("%s: not every place told\n", nm.c_str());
      if (t.untold) ++untold; if (!t.c.empty()) ++placed; ok(sound(t.s), nm + ": the places on their faces"); if (!u.solved) { ++more; // (no place: a touch on an edge that both have in the result, where it hangs together all round: the volumes tell)
        ok(!t.untold, nm + ": more than was given, and not every place told"); if (t.c.empty()) { ++clean; ok(false, nm + ": nothing touches, and it has to be asked for"); const Told x = ask(A, B, op == Op::Intersection ? Op::Difference : Op::Intersection, true); const double w = vol(x.s), v = vol(t.s), a = vol(A), b_ = vol(B); ok(x.solved && std::fabs(op == Op::Union ? v + w - a - b_ : v + w - a) <= 1e-9 * (a + b_), nm + ": the sum of the volumes"); } continue; } ++both; apart += u.apart; ok(std::fabs(vol(t.s) - vol(u.s)) <= 1e-9 * vol(u.s) + 1e-12, nm + ": another volume"); ok(!u.apart || t.untold || !t.c.empty(), nm + ": two that touch, and no place told"); } }
  std::printf("  no less: %d given either way (%d of them two that touch), %d only where asked (%d of them with nothing that touches), %d refused; %d with places, %d where not every one is told\n", both, apart, more, clean, no, placed, untold); }

// two faces touch in a point on borders of both, and the result hangs together there: a sound solid with no place, given without being asked for. And what looks much the same and is as thin as
// nothing: refused, unless it is asked for
static void hanging() {
  int k = 0; for (const Frame& f : poses()) { const std::string s = " " + std::to_string(k++); const auto m = [&](const Solid& q) { return moved(q, f); }; const Solid b = m(box(0, 0, 0, 4, 4, 4));
    const auto both = [&](const std::string& nm, const Solid& t, double in_, double all) { for (int o = 0; o < 3; ++o) { const Op op = o == 0 ? Op::Union : o == 1 ? Op::Difference : Op::Intersection; const double want = o == 0 ? 64 + all - in_ : o == 1 ? 64 - in_ : in_; for (bool a : {false, true}) { const Told r = ask(b, t, op, a); const std::string n = nm + " op " + std::to_string(o) + (a ? " asked" : "") + s; std::string why; ok(r.solved && r.c.empty() && r.s.contacts.empty(), n + ": " + r.why + " places " + std::to_string(r.c.size())); if (r.solved) ok(std::fabs(vol(r.s) - want) < 1e-8 && fastCheck(r.s, &why), n + ": the volume " + str(vol(r.s)) + " and not " + str(want) + " " + why); } } };
    const double c = 4 * PI / 3, q = 4 * PI / 3; both("a cone with its tip on an edge", m(makeCone(at(4, 2, 0), 1, 0, 4)), c / 2, c); both("a cone with its tip in a corner", m(makeCone(at(4, 4, 0), 1, 0, 4)), c / 4, c);
    both("a ball that touches the floor on its edge", m(ball(4, 2, 1, 1)), q / 2, q); both("a ball that touches the floor in its corner", m(ball(4, 4, 1, 1)), q / 4, q);
    // a ball that touches an upright edge from within: what is left, one lump, is as thin as nothing there. It touches the floor on its edge as well, where nothing is amiss
    { Frame w = at(3, 1, 0); const double d = std::sqrt(0.5); w.x = {d, d, 0}; w.y = {-d, d, 0}; const Solid a = m(makeBox(w, d, 4, 4)), z = m(ball(3, 2, 1, 1)); const Told u = ask(a, z, Op::Difference, false), t = ask(a, z, Op::Difference, true); ok(!u.solved && u.kind == "config", "pinched at an edge, not asked" + s); ok(t.solved && found(t.c, in(f, {pt({3, 1, 1})}), 1e-3), "pinched at an edge, asked" + s + ": " + t.why); }
    { const Told u = ask(b, m(cyl(3, 2, 0, 1, 4)), Op::Difference, false); ok(!u.solved && u.kind == "config", "a hole that touches the wall from within, not asked" + s); } } }

// two boxes that touch in a corner or along a bit of their edges: where, by the three stretches they have both
static void boxes(int n, unsigned seed) {
  int line = 0, point = 0; for (int i = 0; i < n; ++i) { std::mt19937_64 g(seed * 104729ull + (unsigned)i); const auto U = [&](double a, double b) { return a + (b - a) * (double)(g() >> 11) / 9007199254740992.0; }; const Frame f = i % 2 ? frameZ({U(-900, 900), U(-900, 900), U(-900, 900)}, unit(P3{U(-1, 1), U(-1, 1), U(-1, 1)})) : poses()[(size_t)(i % 3)];
    double a[3], b[3], c[3], d[3], lo[3], hi[3]; const int run = (int)(g() % 4); for (int k = 0; k < 3; ++k) { a[k] = U(-5, 5); b[k] = a[k] + U(1, 20); const double l = U(1, 20); if (k == run) { c[k] = U(a[k] - 0.9 * l, b[k] - 0.1); d[k] = c[k] + l; if (d[k] < a[k] + 0.1) d[k] = a[k] + 0.1; } else if (g() & 1) { c[k] = b[k]; d[k] = c[k] + l; } else { d[k] = a[k]; c[k] = d[k] - l; } lo[k] = std::max(a[k], c[k]); hi[k] = std::min(b[k], d[k]); }
    double v = 1, w = 1; for (int k = 0; k < 3; ++k) { v *= b[k] - a[k]; w *= d[k] - c[k]; } const P3 p{lo[0], lo[1], lo[2]}, q{hi[0], hi[1], hi[2]}; ++(run < 3 ? line : point); asked("boxes " + std::to_string(i), moved(box(a[0], a[1], a[2], b[0], b[1], b[2]), f), moved(box(c[0], c[1], c[2], d[0], d[1], d[2]), f), Op::Union, v + w, in(f, {run < 3 ? seg(p, q) : pt(p)}), i % 8 == 0); }
  std::printf("  boxes: %d along edges, %d in a corner\n", line, point); }

// a place that is not a line or a point (two faces on one another, where the whole is no solid for another reason): given as it is without being asked for, and said
static void untold() {
  int k = 0; for (const Frame& f : poses()) { const std::string s = "not every place " + std::to_string(k++); const Solid A = makePrism(f, {{0, 0}, {10, 0}, {10, 15}, {20, 15}, {20, 10}, {30, 10}, {30, 20}, {0, 20}}, {}, 0, 5), B = moved(box(10, 0, 0, 20, 10, 5), f); bool apart = false, un = false; std::vector<Contact> l; Options o; o.apart = &apart; const Solid u = fastBoolean(A, B, Op::Union, o); ok(apart, s + ": given without being asked");
    o.contacts = &l; o.untold = &un; const Solid t = fastBoolean(A, B, Op::Union, o); ok(un && std::fabs(vol(t) - vol(u)) < 1e-9 && found(l, in(f, {seg({20, 10, 0}, {20, 10, 5})}), 1e-4), s + ": said, with those that can be told: " + std::to_string(l.size())); o.untold = nullptr; try { fastBoolean(A, B, Op::Union, o); ok(false, s + ": nobody to tell it to"); } catch (const FastError& e) { ok(e.kind == "config", s + ": " + e.what()); }
    FastLimits L; L.contacts = true; const FastAnswer r = fastAnswer(writeStepFast(A), writeStepFast(B), 0, 0, Op::Union, false, L); ok(r.ok && r.untold && r.touching, s + ", entrance: " + r.why); } }

// the entrance: two texts in, one out, with the places
static void entrance() {
  const Solid b = box(0, 0, 0, 20, 20, 20); const std::string a = writeStepFast(b); FastLimits L; L.contacts = true; struct T { Solid s; Op op; double v; size_t n; };
  for (const T& t : std::vector<T>{{cyl(5, 10, -5, 5, 30), Op::Difference, 8000 - 500 * PI, 1}, {ball(10, 10, 14, 6), Op::Difference, 8000 - 288 * PI, 1}, {ball(10, 10, 26, 6), Op::Union, 8000 + 288 * PI, 1}, {box(20, 20, 0, 25, 25, 20), Op::Union, 8500, 1}, {box(20, 20, 20, 25, 25, 25), Op::Union, 8125, 1}, {cyl(10, 10, -5, 5, 30), Op::Difference, 8000 - 500 * PI, 0}}) {
    const FastAnswer r = fastAnswer(a, writeStepFast(t.s), 0, 0, t.op, false, L), u = fastAnswer(a, writeStepFast(t.s), 0, 0, t.op); ok(r.ok && std::fabs(r.volume - t.v) < 1e-6 && r.contacts.size() == t.n, "entrance: " + r.why); ok(r.sums >= 0, "entrance: the sum is told"); ok(!r.untold, "entrance: every place told"); if (t.op == Op::Union) ok(u.ok && std::fabs(u.volume - t.v) < 1e-6, "entrance, not asked: both as they are"); ok(u.contacts.empty(), "entrance, not asked"); if (t.n && t.op == Op::Difference) ok(!u.ok && u.kind == "config", "entrance, not asked: refused");
    Solid whole; size_t n = 0; for (const StepSolid& s : readStepFast(r.text)) { whole = beside(std::move(whole), s.s); ++n; } if (t.n) ok(n == r.facesOf.size(), "entrance: the solids of the file"); for (const Contact& c : r.contacts) ok(ftouch::holds(whole, c, 1e-6), "entrance: the place on the faces of the file"); }
  // two that touch in a point, far from the origin: the check of the shells took the point of touch itself for one inside (2026-12-27)
  for (const Frame& f : poses()) { const FastAnswer r = fastAnswer(writeStepFast(moved(b, f)), writeStepFast(moved(ball(10, 10, 26, 6), f)), 0, 0, Op::Union); ok(r.ok && r.touching && std::fabs(r.volume - 8000 - 288 * PI) < 1e-6, "a ball on a face, not asked: " + r.why); } }

int main() {
  const char* v = std::getenv("FCT_VERBOSE"); g_verbose = v && *v && *v != '0'; const char *n = std::getenv("FCT_N"), *s = std::getenv("FCT_SEED");
  known(); part("known"); again(); part("again"); hairs(); part("hairs"); free(); part("free forms"); entrance(); part("entrance"); boxes(n ? std::atoi(n) : 400, s ? (unsigned)std::atoi(s) : 1u); part("boxes"); untold(); part("not told"); hanging(); part("hanging together"); noLess(n ? std::atoi(n) : 400, s ? (unsigned)std::atoi(s) : 1u); part("no less"); random(n ? std::atoi(n) : 400, s ? (unsigned)std::atoi(s) : 1u); part("random");
  std::printf("%lld checks, %lld failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
