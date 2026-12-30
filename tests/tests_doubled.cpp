// tests_fast_doubled — two walls of a solid on one another, turned against each other: fastCheck has to say so, and to leave alone what is only thin.
// The shapes: a plate with a spike along its outline (straight, round, slanted by a taper, as free forms), made here from faces and edges, not by an engine; beside each the
// same with the two sides of the spike apart by a little (a slit, a true solid), and shapes whose faces close to a blade or lie in one plane without covering one another.
#include "fast/fb_affine.hpp"
#include "fast/fb_boolean.hpp"
#include "fast/fb_check.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_offset.hpp"
#include <cstdio>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c) { ++g_bad; std::printf("FAILED %s\n", w.c_str()); } }
static std::string num(double x) { char b[32]; std::snprintf(b, sizeof b, "%.3g", x); return b; }
static std::string verdict(const Solid& S) { std::string w; return fastCheck(S, &w) ? "sound" : w; }
static bool doubled(const std::string& w) { return w.find("lie on one another") != std::string::npos; }

// a plate over the outline p (counterclockwise), from z = 0 to h; bend[i] != 0: the side from p[i] on is an arc about the point (0, 0), run counterclockwise (1) or back (-1)
static Solid plate(const std::vector<P3>& p, const std::vector<int>& bend, double h) {
  const int n = (int)p.size(); Solid S; for (int z = 0; z < 2; ++z) for (const P3& q : p) S.v.push_back({q + P3{0, 0, z * h}, 0});
  auto side = [&](int i, int z) { Edge e; const P3 a = S.v[(size_t)(i + z * n)].p, b = S.v[(size_t)((i + 1) % n + z * n)].p; e.v0 = i + z * n; e.v1 = (i + 1) % n + z * n; const int w = bend[(size_t)i];
    if (!w) { e.c.kind = Curve::Line; e.c.f = frameZ(a, P3{0.3, 0.5, 0.7}); e.c.f.x = unit(b - a); e.t0 = 0; e.t1 = dist(a, b); }
    else { e.c.kind = Curve::Circle; e.c.f.o = {0, 0, z * h}; e.c.f.x = unit(P3{a.x, a.y, 0}); e.c.f.z = {0, 0, (double)w}; e.c.f.y = cross(e.c.f.z, e.c.f.x); e.c.r = e.c.r2 = std::hypot(a.x, a.y); const P3 d = b - e.c.f.o; double t = std::atan2(dot(d, e.c.f.y), dot(d, e.c.f.x)); if (t <= 0) t += TWO_PI; e.t0 = 0; e.t1 = t; } return e; };
  for (int z = 0; z < 2; ++z) for (int i = 0; i < n; ++i) S.e.push_back(side(i, z));
  for (int i = 0; i < n; ++i) { Edge e; e.v0 = i; e.v1 = i + n; e.c.kind = Curve::Line; e.c.f = frameZ(p[(size_t)i], {1, 0, 0}); e.c.f.x = {0, 0, 1}; e.t0 = 0; e.t1 = h; S.e.push_back(e); }
  for (int z = 0; z < 2; ++z) { Face f; f.s = planeSurf({0, 0, z * h}, {0, 0, z ? 1.0 : -1.0}); Ring r; if (z) for (int i = 0; i < n; ++i) r.h.push_back({i + n, false}); else for (int i = n; i-- > 0;) r.h.push_back({i, true}); f.rings = {r}; S.f.push_back(f); }
  for (int i = 0; i < n; ++i) { Face f; const P3 a = p[(size_t)i], b = p[(size_t)((i + 1) % n)]; const int w = bend[(size_t)i]; if (!w) f.s = planeSurf(a, unit(cross(b - a, P3{0, 0, 1}))); else { f.s.kind = Surf::Cylinder; f.s.f = Frame(); f.s.r = std::hypot(a.x, a.y); f.flip = w < 0; }
    f.rings = {Ring{{{i, false}, {2 * n + (i + 1) % n, false}, {i + n, true}, {2 * n + i, true}}, -1}}; S.f.push_back(f); }
  return S; }

// the square with a spike from the middle of its lower side up to height `up`, w wide at the foot and at the tip (0: out and back along one line)
static Solid spike(double up, double w, double h, double lean = 0) { const double x = 0.3; return plate(w > 0 ? std::vector<P3>{{-2, -2, 0}, {x - w / 2, -2, 0}, {x - w / 2 + lean, -2 + up, 0}, {x + w / 2 + lean, -2 + up, 0}, {x + w / 2, -2, 0}, {2, -2, 0}, {2, 2, 0}, {-2, 2, 0}} : std::vector<P3>{{-2, -2, 0}, {x, -2, 0}, {x + lean, -2 + up, 0}, {x, -2, 0}, {2, -2, 0}, {2, 2, 0}, {-2, 2, 0}}, std::vector<int>(w > 0 ? 8 : 7, 0), h); }
// the same along an arc of radius 2 about (0, 0) from the side x = 0 of a square
static Solid bow(double turn, double w, double h) { auto at = [](double r, double a) { return P3{r * std::sin(a), r * std::cos(a), 0}; }; const double r = 2;
  if (w > 0) return plate({{0, 0, 0}, {3, 0, 0}, {3, 3, 0}, {0, 3, 0}, at(r + w / 2, 0), at(r + w / 2, turn), at(r - w / 2, turn), at(r - w / 2, 0)}, {0, 0, 0, 0, -1, 0, 1, 0}, h);
  return plate({{0, 0, 0}, {3, 0, 0}, {3, 3, 0}, {0, 3, 0}, at(r, 0), at(r, turn), at(r, 0)}, {0, 0, 0, 0, -1, 1, 0}, h); }

int main() {
  const struct { P3 o, z; double k; } at[] = {{{}, {0, 0, 1}, 1}, {{310, -200, 75}, {0.3, -0.5, 0.8}, 1}, {{0.02, 0.01, -0.03}, {1, 0.2, 0}, 1e-3}, {{-4e4, 9e4, 2e4}, {-0.4, 0.1, -0.7}, 1e4}};
  for (const auto& a : at) { const Frame m = frameZ(a.o, a.z, {0.3, 1, 0.2}); const std::string of = " (" + num(a.k) + ")"; auto put = [&](Solid S, double tol) { S.tol = tol; S = moved(S, m, a.k); return S; }; const double T = 1e-6 * 6;
    for (double h : {0.05, 1.0, 5.0}) for (double up : {0.2, 1.0, 3.0}) for (bool round : {false, true}) { const double turn = up * 0.4; const std::string nm = std::string(round ? "a round" : "a straight") + " spike " + num(up) + " long, " + num(h) + " high" + of; auto make = [&](double w) { return put(round ? bow(turn, w, h) : spike(up, w, h, 0.1), T); };
        const Solid S = make(0); std::string w = verdict(S); ok(doubled(w), nm + ": " + w); ok(std::fabs(fastVolume(S) / (a.k * a.k * a.k) - (round ? 9 : 16) * h) < 1e-6 * h * 16, nm + ": its volume"); 
        for (double g : {0.5, 0.9, 2.0, 3.0, 10.0, 1e3}) { w = verdict(make(g * T)); ok(w == "sound", nm + ", its sides " + num(g) + " tolerances apart: " + w); }
        const Solid N = nurbsSolid(S); w = verdict(N); ok(doubled(w), nm + ", as free forms: " + w); for (double g : {3.0, 1e3}) { w = verdict(nurbsSolid(make(g * T))); ok(w == "sound", nm + ", as free forms, its sides " + num(g) + " tolerances apart: " + w); } }
    // sound: a lens of two balls; steps whose walls lie in one plane, turned against each other, beside one another
    for (double d : {1e-2, 1e-3, 1e-4}) { try { const Solid L = fastBoolean(makeSphere(Frame(), 3), makeSphere(frameZ({0, 0, 6 - d}, {0, 0, 1}), 3), Op::Intersection); for (bool f : {false, true}) { const std::string w = verdict(put(f ? nurbsSolid(L) : L, L.tol)); ok(w == "sound", "a lens " + num(d) + " thick" + of + ": " + w); } } catch (const FastError&) {} }
    { const Solid Z = put(plate({{0, 0, 0}, {2, 0, 0}, {2, 1, 0}, {3, 1, 0}, {3, 2, 0}, {1, 2, 0}, {1, 1, 0}, {0, 1, 0}}, std::vector<int>(8, 0), 1), T); ok(verdict(Z) == "sound", "a Z: its walls at one height, turned against each other, meet at no place" + of + ": " + verdict(Z)); const Solid N = nurbsSolid(Z); ok(verdict(N) == "sound", "a Z of free forms" + of); }
    // a box less a cylinder as wide and as high, a little off: a skin as thick as that is left, thinner than the tolerance and yet what was asked for
    for (double g : {0.4, 0.5, 0.9, 1.5}) for (int sg : {-1, 1}) { const double t = 1e-5, e = sg * g * t; Solid A = makeBox({0, 0, 0}, {2, 2, 2}), B = makeCylinder(Frame{{1 + e, 1 + e, e}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, 1, 2, true); A.tol = B.tol = t; try { const Solid R = fastBoolean(A, B, Op::Difference); const std::string w = verdict(put(R, t)); ok(w == "sound", "a skin " + num(g * sg) + " tolerances thick" + of + ": " + w); } catch (const FastError& x) { ok(false, "a skin " + num(g * sg) + " tolerances thick: refused: " + x.what()); } }
    // two shells of one solid that are the same one, or a solid and a void as large: every point of the one is on the other, and that is no touch at a point or along a line (2026-12-27: it was
    // passed over for one). Along the axes as well, where no ray tells a side
    for (int kind = 0; kind < 5; ++kind) for (bool back : {false, true}) for (int fr = 0; fr < 3; ++fr) { const Frame q = fr == 0 ? frameZ({3, -2, 7}, {.3, -.5, .8}) : fr == 1 ? Frame() : Frame{{800, -650, 420}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; const Solid A = kind == 3 ? makeCone(q, 2, 0, 3) : kind == 4 ? makeTorus(q, 5, 1) : kind == 0 ? makeBox(q, 4, 3, 2) : kind == 1 ? makeCylinder(q, 2, 5) : makeSphere(q, 2); Solid R = A; foff::append(R, A, back); R.tol = 1e-6; if (a.k != 1) continue; ok(!fcheck::oneSolidFault(R).empty(), std::string(back ? "a void as large as the solid" : "a solid twice") + ", kind " + std::to_string(kind) + ", frame " + std::to_string(fr)); }
    // and where they do only touch, from outside and from within
    { Solid R = makeBox({0, 0, 0}, {4, 4, 4}); foff::append(R, makeBox({4, 1, 1}, {6, 3, 3}), false); R.tol = 1e-6; ok(fcheck::oneSolidFault(put(R, 1e-6)).empty(), "two boxes back to back" + of + ": " + fcheck::oneSolidFault(put(R, 1e-6))); }
    { Solid R = makeBox({0, 0, 0}, {4, 4, 4}); foff::append(R, makeBox({2, 1, 1}, {4, 3, 3}), false); R.tol = 1e-6; ok(!fcheck::oneSolidFault(put(R, 1e-6)).empty(), "a box in a box, on its wall" + of); }
    { Solid R = makeBox({0, 0, 0}, {4, 4, 4}); foff::append(R, makeBox({4, 1, 1}, {6, 3, 3}), true); R.tol = 1e-6; ok(!fcheck::oneSolidFault(put(R, 1e-6)).empty(), "a void beside a box, on its wall" + of); }
    { Solid R = makeBox({0, 0, 0}, {4, 4, 4}); foff::append(R, makeSphere(frameZ({2, 2, 5}, {0, 0, 1}), 1), false); R.tol = 1e-6; ok(fcheck::oneSolidFault(put(R, 1e-6)).empty(), "a ball on a box" + of + ": " + fcheck::oneSolidFault(put(R, 1e-6))); }
    { Solid R = makeBox({0, 0, 0}, {4, 4, 4}); foff::append(R, makeSphere(frameZ({2, 2, 3}, {0, 0, 1}), 1), true); R.tol = 1e-6; ok(fcheck::oneSolidFault(put(R, 1e-6)).empty(), "a hollow ball that touches the top from within" + of + ": " + fcheck::oneSolidFault(put(R, 1e-6))); }
    // two shells that touch along a face: told only where the solid is to be one
    { const Solid A = makeBox(frameZ({0, 0, 0}, {0, 0, 1}), 2, 2, 2); const Box b = boxOf(A); const Solid C = makeBox(Frame{{b.hi.x, b.lo.y, b.lo.z}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, 1, 1, 1); const Solid two = put(beside(A, C), 1e-6); ok(verdict(two) == "sound", "two boxes that touch, as they are" + of + ": " + verdict(two)); CheckOptions o; o.one = true; std::string w; ok(!fastCheck(two, &w, o), "two boxes that touch are not one solid" + of); } }
  std::printf("tests_fast_doubled: %d checks, %d failed\n", g_n, g_bad); return g_bad != 0; }
