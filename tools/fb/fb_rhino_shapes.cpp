// fb_rhino_shapes.cpp - shapes of the fast engine written to STEP, with their area and volume, for tools/rhino/compare_shapes.py to read and to build again in Rhino 8.
//   clang++ -std=c++17 -O2 -Iinclude/ek -o build/rhino_shapes tools/fb/fb_rhino_shapes.cpp && mkdir -p build/rhino_check && build/rhino_shapes build/rhino_check
//   then run compare_shapes.py in Rhino (MCP run_python), D set to that folder. It works in documents without a window and leaves the open one alone.
#include "fast/fb_step_open.hpp"
#include "fast/fb_boolean.hpp"
#include "fast/fb_volume.hpp"
#include "fast/fb_skin.hpp"
#include "fast/fb_coons.hpp"
#include "fast/fb_multi.hpp"
#include "fast/fb_chamfer.hpp"
#include "fast/fb_extrude.hpp"
#include "fast/fb_cap.hpp"
#include "fast/fb_affine.hpp"
#include "fast/fb_revolve.hpp"
#include "fast/fb_prim.hpp"
#include "fast/fb_region.hpp"
#include "fast/fb_moments.hpp"
#include "fast/fb_curvature.hpp"
#include "fast/fb_silhouette.hpp"
#include <cstdio>
#include <functional>
#include <fstream>
using namespace fb;
int main(int argc, char** argv) {
  const std::string D = argc > 1 ? argv[1] : "build/rhino_check"; std::ofstream J(D + "/ours.jsonl"); const Frame W; auto up = [](double x, double y, double z) { return frameZ({x, y, z}, {0, 0, 1}); };
  auto sq = [](double a, double z) { return linePath({{-a, -a, z}, {a, -a, z}, {a, a, z}, {-a, a, z}}, true); };
  auto put = [&](const char* name, const std::function<Solid()>& f) { char b[600]; try { Solid s = f(); s.unitInMetres = 1e-3; s.unit = "millimetre"; const bool open = !fmom::shut(s); StepParts P; (open ? P.sheets : P.solids).push_back(s); std::ofstream(D + "/s_" + name + ".step") << writeStepParts(P);
      std::snprintf(b, sizeof b, "{\"name\": \"%s\", \"open\": %d, \"faces\": %zu, \"area\": %.12g, \"volume\": %.12g}\n", name, (int)open, s.f.size(), fastArea(s), open ? 0.0 : fastVolume(s)); } catch (const FastError& e) { std::snprintf(b, sizeof b, "{\"name\": \"%s\", \"refused\": \"%s\"}\n", name, e.kind.c_str()); } J << b; std::printf("%s", b); };
  const std::pair<const char*, LoftOptions::Style> St[] = {{"normal", LoftOptions::Normal}, {"tight", LoftOptions::Tight}, {"loose", LoftOptions::Loose}, {"straight", LoftOptions::Straight}, {"uniform", LoftOptions::Uniform}};
  for (auto& [n, s] : St) { LoftOptions o; o.style = s; put((std::string("loft_csc_") + n).c_str(), [&] { return fastLoft({circlePath(up(0, 0, 0), 5), sq(4, 10), circlePath(up(0, 0, 20), 5)}, o); }); put((std::string("loft_ccc_") + n).c_str(), [&] { return fastLoft({circlePath(up(0, 0, 0), 5), circlePath(up(2, 0, 10), 3), circlePath(up(0, 0, 20), 6)}, o); }); }
  put("edge_4arcs", [&] { auto a3 = [](P3 a, P3 m, P3 b) { const P3 n = unit(cross(m - a, b - a)), u = (a + m) * 0.5, v = (m + b) * 0.5, du = cross(n, m - a), dv = cross(n, b - m); const P3 r = v - u, c = cross(du, dv); const double t = dot(cross(r, dv), c) / dot(c, c); const P3 o = u + du * t; const Frame f = frameZ(o, n, a - o); const P3 q = b - o; double w = std::atan2(dot(q, f.y), dot(q, f.x)); if (w < 0) w += TWO_PI; return arcPath(f, dist(a, o), 0, w); };
    return edgeSheet({a3({0, 0, 0}, {5, 0, 2}, {10, 0, 0}), a3({10, 0, 0}, {10, 5, 3}, {10, 10, 0}), a3({10, 10, 0}, {5, 10, 1}, {0, 10, 0}), a3({0, 10, 0}, {0, 5, 2.5}, {0, 0, 0})}); });
  put("chamfer_box", [&] { const Solid b = makeBox(W, 20, 30, 10); std::vector<ChamferPick> p; for (int i = 0; i < (int)b.e.size(); ++i) p.push_back({i, 2}); return fastChamfer(b, p); });
  put("chamfer_two", [&] { const Solid b = makeBox(W, 20, 30, 10); std::vector<ChamferPick> p; for (int i = 0; i < (int)b.e.size(); ++i) { const Edge& e = b.e[(size_t)i]; const P3 m = e.c.eval(0.5 * (e.t0 + e.t1)); if (dist(m, {10, 0, 10}) < 1e-9 || dist(m, {0, 15, 10}) < 1e-9) p.push_back({i, 2}); } return fastChamfer(b, p); });
  put("chamfer_rim", [&] { const Solid b = makeCylinder(W, 8, 12); std::vector<ChamferPick> p; for (int i = 0; i < (int)b.e.size(); ++i) if (b.e[(size_t)i].c.kind == Curve::Circle) p.push_back({i, 1.5}); return fastChamfer(b, p); });
  for (int l = 0; l < 2; ++l) { ManyOptions1 o; o.local = l; put(l ? "pipe3_local" : "pipe3_global", [&] { return pipeAlong(interpPath({{0, 0, 0}, {10, 8, 0}, {20, 0, 5}, {32, 4, 10}}), {{0, 2}, {0.5, 3}, {1, 1}}, o); }); }
  put("extrude_along", [&] { return extrudeCurves({circlePath(W, 4)}, interpPath({{0, 0, 0}, {3, 0, 6}, {0, 4, 12}, {2, 2, 20}})).at(0); });
  put("railrevolve", [&] { return fastRailRevolve(linePath({{0, 0, 10}, {4, 0, 8}, {6, 0, 0}}), ellipsePath(W, 6, 9), {0, 0, 0}, {0, 0, 1}); });
  const Affine m = scaleMap(W, 1, 1.7, 0.6); put("nu_ball", [&] { return mapped(makeSphere(up(3, 2, 1), 7), m); }); put("nu_cyl", [&] { return mapped(makeCylinder(frameZ({1, 2, 3}, {0.3, 0.4, 1}), 5, 12), m); }); put("nu_ring", [&] { return mapped(makeTorus(frameZ({1, 2, 3}, {0.2, 0.1, 1}), 9, 3), m); });
  put("mirror", [&] { return mirrored(fastBoolean(makeBox(W, 20, 20, 16), makeCylinder(up(6, 8, -1), 4, 20), Op::Difference), {25, 0, 0}, {1, 0.2, 0}); });
  put("ellipsoid", [&] { return makeEllipsoid(frameZ({1, 2, 3}, {0.2, 0.3, 1}), 12, 9, 7); }); put("paraboloid", [&] { return makeParaboloid(W, 2, 9, true); });
  put("cap_two_tubes", [&] { std::vector<Path> none; Solid t = makeTube(W, 8, 5, 12); std::vector<Face> k; for (Face& f : t.f) if (!(f.s.kind == Surf::Plane && f.s.f.o.z > 6)) k.push_back(f); t.f = k; ftidy::compact(t); return capHoles(t); });
  { int i = 0; for (const Solid& s : planarSheets({circlePath(up(0, 0, 0), 5), circlePath(up(6, 0, 0), 5)})) { put(("cross_circles_" + std::to_string(i++)).c_str(), [&] { return s; }); } }
  { std::vector<Solid> L; Solid b = makeBox(W, 20, 10, 8); for (int f = 0; f < (int)b.f.size(); ++f) L.push_back(faceSheet(b, f)); Frame q; q.o = {8, 0, 0}; q.x = {0, 1, 0}; q.y = {0, 0, 1}; q.z = {1, 0, 0}; L.push_back(planeSheet(q, 10, 8)); int i = 0; for (const Solid& s : regionsOf(L)) put(("rooms_" + std::to_string(i++)).c_str(), [&] { return s; }); }
  { const Solid s = fastBoolean(makeBox(frameZ({1, 2, 3}, {0.3, 0.2, 1}), 20, 12, 6), makeCylinder(frameZ({6, 5, 0}, {0.3, 0.2, 1}), 2.5, 30), Op::Difference); put("moments", [&] { return s; }); const MassProps M = volumeMoments(s); P3 ax[3]; double v[3]; M.principal(ax, v); std::printf("moments c %.9g %.9g %.9g  second %.9g %.9g %.9g %.9g %.9g %.9g  principal %.9g %.9g %.9g\n", M.c.x, M.c.y, M.c.z, M.s[0], M.s[1], M.s[2], M.s[3], M.s[4], M.s[5], v[0], v[1], v[2]); }
  { const Solid s = makeSphere(W, 8); const FaceBend b = faceBend(s, 0, {8, 0, 0}); std::printf("ball k %.9g %.9g gauss %.9g mean %.9g\n", b.k1, b.k2, b.gauss(), b.mean()); const Solid e = makeEllipsoid(W, 12, 9, 7); const FaceBend c = faceBend(e, 0, {12, 0, 0}); std::printf("ellipsoid tip k %.9g %.9g\n", c.k1, c.k2); }
}
