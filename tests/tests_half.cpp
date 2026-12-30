// tests_fast_half - what is drawn of a ball cut through its axis. The border of the half runs over both poles; from 3461d7c to 8a34c5e its triangles went right across the
// inside of the ball (volume and check were right), forty thousand of them, and no suite looked. The judge: every triangle lies near the ball and they add up to the area.
//   tests_fast_half
#include "fast/fb_boolean.hpp"
#include "fast/fb_check.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_polymesh.hpp"
#include "fast/fb_volume.hpp"
#include <cstdio>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c) { ++g_bad; std::printf("FAILED %s\n", w.c_str()); } }
int main() {
  for (double r : {0.5, 2.0, 25.0}) for (int ax = 0; ax < 6; ++ax) for (double lean : {0.0, 1e-9, 1e-7, 1e-3}) for (int kind = 0; kind < 3; ++kind) {
    const P3 Z[] = {{0, 0, 1}, {0, 0, -1}, {0, 1, 0}, {1, 0, 0}, unit(P3{1, 0, 1}), unit(P3{1, 0, -2})}; const Solid S = makeSphere(frameZ({0, 0, 0}, unit(Z[ax] + P3{0, lean, 0}), ax % 2 ? P3{0, 1, 0} : P3{1, 0, 0}), r);
    const Solid B = kind < 2 ? makeBox(P3{-3 * r, 0, -3 * r}, P3{3 * r, 3 * r, 3 * r}) : makeBox(P3{0, 0, -3 * r}, P3{3 * r, 3 * r, 3 * r}); const double all = 4 * PI / 3 * r * r * r, part = kind < 2 ? all / 2 : all / 4, box = kind < 2 ? 108 * r * r * r : 54 * r * r * r;
    const std::string w = "r " + std::to_string(r) + ", axis " + std::to_string(ax) + ", lean " + std::to_string(lean * 1e9) + "e-9, " + (kind == 0 ? "half" : kind == 1 ? "the box without it" : "a quarter");
    try { const Solid R = kind == 1 ? fastBoolean(B, S, Op::Difference) : fastBoolean(B, S, Op::Intersection); const double V = fastVolume(R); ok(std::fabs(V - (kind == 1 ? box - part : part)) < 1e-8 * box, w + ": its volume");
      const SolidMesh m = meshSolid(R); double off = 0, area = 0; size_t n = 0; for (size_t f = 0; f < m.f.size(); ++f) { const FaceMesh& g = m.f[f]; ok(g.ok, w + ": a face is not drawn"); n += g.tri.size() / 3; for (size_t i = 0; i + 2 < g.tri.size(); i += 3) { const P3 a = g.p[(size_t)g.tri[i]], b = g.p[(size_t)g.tri[i + 1]], c = g.p[(size_t)g.tri[i + 2]]; area += norm(cross(b - a, c - a)) / 2; if (R.f[f].s.kind == Surf::Sphere) off = std::max(off, 1 - norm((a + b + c) * (1 / 3.0)) / r); } }
      const double A = fastArea(R); ok(off < 0.03, w + ": a triangle lies " + std::to_string(off) + " of the radius inside the ball"); ok(std::fabs(area - A) < 0.01 * A, w + ": the triangles have " + std::to_string(area) + ", the faces " + std::to_string(A)); ok(n < 6000, w + ": " + std::to_string(n) + " triangles");
      const PolyLook q = lookedAt(meshOf(R)); ok(q.closed && std::fabs(q.volume - V) < 0.01 * std::max(V, part), w + ": as a mesh");
    } catch (const FastError& e) { ok(false, w + ": " + e.kind + " " + e.what()); } }
  std::printf("tests_fast_half: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
