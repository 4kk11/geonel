// rhino_pairs.cpp - writes pairs of solids as STEP files, with the kernel's own volumes of their union, intersection
// and difference, for a comparison with Rhino's Booleans of the same two files (tools/rhino/rhino_boolcheck.py, run through
// rhino-cli). Usage: build/rhino_pairs <directory> [special]   (writes <name>_A.step, <name>_B.step and manifest.json)
#include "geonel/exact/display.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/patch_boolean.hpp"
#include "geonel/exact/step.hpp"
#include <fstream>
#include <chrono>
#include <cstdio>
#include <random>
#include <string>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static NurbsCurve circle3(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static NurbsCurve halfCircleXZ(const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 5; ++i) { p.push_back(v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), p, w);
}
static NurbsCurve polyline(const std::vector<V3>& p) {
  std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1));
  return NurbsCurve::make(1, k, p);
}
static double vol(const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); }

static NurbsCurve closedCubicXY(const std::vector<std::pair<Q, Q>>& ring) {
  std::vector<V3> p; for (auto [x, y] : ring) p.push_back(v3(x, y, q(0))); p.push_back(p.front());
  const int n = (int)p.size(); std::vector<Q> k;
  for (int i = 0; i < 4; ++i) k.push_back(q(0));
  for (int i = 1; i <= n - 4; ++i) k.push_back(q(i));
  for (int i = 0; i < 4; ++i) k.push_back(q(n - 3));
  return NurbsCurve::make(3, k, p);
}
int main(int argc, char** argv) {
  const std::string dir = argc > 1 ? argv[1] : "samples/pairs";
  const V3 O = v3(q(0), q(0), q(0)), EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));
  auto box = [](long long a, long long b, long long c, long long d, long long e, long long f, long long den = 10) { return toMixed(makeBox(q(a, den), q(b, den), q(c, den), q(d, den), q(e, den), q(f, den))); };
  auto nball = [&](long long cx, long long cy, long long cz, long long r) { const V3 c = v3(q(cx, 10), q(cy, 10), q(cz, 10));
    std::vector<V3> hp; std::vector<Q> hw; const long long HX[5] = {0, 1, 1, 1, 0}, HZ[5] = {-1, -1, 0, 1, 1}, HW[5] = {1, 1, 2, 2, 4};
    for (int i = 0; i < 5; ++i) { hp.push_back(c + v3(q(r, 10) * q(HX[i]), q(0), q(r, 10) * q(HZ[i]))); hw.push_back(q(HW[i])); }
    return toMixed(solidOfRevolution(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), hp, hw), c, EZ)); };
  const MixedSolid vase = toMixed(solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ));
  const MixedSolid ntor = toMixed(solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ));
  const MixedSolid pipe = toMixed(extrusionSolid(circle3(v3(q(-4), q(1, 4), q(9, 5)), EY, EZ, q(3, 5)), v3(q(9), q(0), q(0))));
  const MixedSolid ncyl = toMixed(extrusionSolid(circle3(v3(q(1), q(-1), q(0)), EX, EY, q(2)), v3(q(0), q(0), q(3))));
  const MixedSolid ncx = toMixed(extrusionSolid(circle3(v3(q(-4), q(1, 4), q(1)), EY, EZ, q(3, 5)), v3(q(9), q(0), q(0))));
  const MixedSolid free = toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2))));
  struct Pr { const char* name; MixedSolid a, b; };
  const std::vector<Pr> prs = {
    {"box_box", box(0, 0, 0, 20, 20, 20), box(10, 7, 3, 31, 26, 14)},
    {"box_ball", box(-10, -10, -10, 10, 10, 10), toMixed(BallSolid{Sphere{v3(q(1), q(4, 5), q(3, 5)), q(1)}})},
    {"box_cylinder", box(-20, -20, 0, 20, 20, 10), toMixed(CylinderSolid{Cylinder{v3(q(3, 10), q(1, 5), q(0)), EZ, q(1)}, q(-1), q(2)})},
    {"cylinder_cylinder", toMixed(CylinderSolid{Cylinder{O, EZ, q(4)}, q(0), q(3)}), toMixed(CylinderSolid{Cylinder{v3(q(0), q(1, 4), q(1)), EX, q(9, 25)}, q(-4), q(5)})},
    {"ball_cone", toMixed(BallSolid{Sphere{O, q(4)}}), toMixed(ConeSolid{Cone{v3(q(1, 5), q(3, 10), q(-3)), EZ, q(1, 4)}, q(1), q(5)})},
    {"torus_box", toMixed(TorusSolid{Torus{O, EZ, q(2), q(1)}}), box(3, -30, -20, 40, 30, 5)},
    {"torus_ball", toMixed(TorusSolid{Torus{O, EZ, q(2), q(1)}}), toMixed(BallSolid{Sphere{v3(q(21, 10), q(3, 10), q(1, 5)), q(36, 25)}})},
    {"nurbstorus_box", ntor, box(3, -30, -20, 40, 30, 5)},
    {"nurbscyl_nurbscyl", ncyl, ncx},
    {"freeform_box", free, box(10, 10, 5, 60, 60, 30)},
    {"freeform_nurbscyl", free, ncx},
    {"vase_box", vase, box(3, -40, 14, 40, 40, 50)},
    {"vase_pipe", vase, pipe},
    {"vase_nurbsball", vase, nball(20, 3, 18, 10)},
    {"nurbstorus_nurbsball", ntor, nball(21, 3, 2, 12)},
  };
  // special positions (argv[2] = "special"): faces flush, solids touching, a tool through a seam, a pinch
  const MixedSolid atorus = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1)}}), acyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(4)}, q(0), q(3)});
  const MixedSolid nflat = toMixed(extrusionSolid(polyline({v3(q(-2), q(-2), q(0)), v3(q(2), q(-2), q(0)), v3(q(2), q(2), q(0)), v3(q(-2), q(2), q(0)), v3(q(-2), q(-2), q(0))}), v3(q(0), q(0), q(3))));
  const std::vector<Pr> special = {
    {"flush_box_box", box(0, 0, 0, 20, 20, 20), box(10, 0, 0, 30, 20, 20)},                                   // three faces in common planes
    {"box_in_corner", box(0, 0, 0, 20, 20, 20), box(0, 0, 0, 10, 10, 10)},                                    // shares a corner and three faces
    {"cylinder_flush_top", box(-20, -20, 0, 20, 20, 10), toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(1)})},  // a hole exactly as deep as the plate
    {"cylinder_tangent_face", box(-20, -20, 0, 20, 20, 10), toMixed(CylinderSolid{Cylinder{v3(q(1), q(0), q(0)), EZ, q(1)}, q(-1), q(2)})},  // touches the face x = 2 from inside
    {"ball_tangent_inside", box(-10, -10, -10, 10, 10, 10), toMixed(BallSolid{Sphere{O, q(1)}})},              // touches all six faces
    {"coaxial_same_radius", acyl, toMixed(CylinderSolid{Cylinder{O, EZ, q(4)}, q(1), q(5)})},                 // the same cylinder, shifted along the axis
    {"cross_holes_equal", toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(-3), q(3)}), toMixed(CylinderSolid{Cylinder{O, EX, q(1)}, q(-3), q(3)})},  // two equal cylinders crossing (two ellipses)
    {"torus_box_inner_equator", atorus, box(-5, -10, -15, 20, 20, 5)},                                         // the face y = -1 touches the inner equator: two lumps meeting in a point
    {"torus_box_top_plane", atorus, box(-40, -40, 10, 40, 40, 20)},                                            // touches the top circle only: nothing in common
    {"nurbscyl_box_through_seam", ncyl, box(30, -40, 5, 60, 20, 20)},                                          // the plane y = -1 contains the cylinder's seam lines
    {"flatpatchbox_nurbscyl_edge", nflat, toMixed(extrusionSolid(circle3(v3(q(2), q(-5), q(1)), EZ, EX, q(1)), EY * q(11)))},  // axis in a face of the box, touching the next face along the edge
    {"nurbscyl_nurbscyl_common_seam", toMixed(extrusionSolid(circle3(O, EX, EY, q(2)), v3(q(0), q(0), q(3)))), toMixed(extrusionSolid(circle3(v3(q(-2), q(1), q(-5)), EX, EY, q(1)), EZ * q(11)))},
    {"nurbstorus_nurbscyl_touching", ntor, toMixed(extrusionSolid(circle3(v3(q(-5), q(1, 2), q(-3, 2)), EY, EZ, q(1, 2)), EX * q(11)))},  // touches the torus in two points
    {"vase_box_flush_top", vase, box(0, 0, 30, 40, 40, 40)},                                                   // a face in the plane of the vase's top
  };
  const std::vector<Pr>& use = (argc > 2 && std::string(argv[2]) == "special") ? special : prs;
  std::ofstream man(dir + "/manifest.json"); man << "[\n"; bool first = true;
  for (const Pr& pr : use) {
    std::ofstream(dir + "/" + pr.name + "_A.step") << writeStep(pr.a, std::string(pr.name) + "_A");
    std::ofstream(dir + "/" + pr.name + "_B.step") << writeStep(pr.b, std::string(pr.name) + "_B");
    double v[3] = {-1, -1, -1}; long long g[3] = {-9, -9, -9}; size_t sh[3] = {0, 0, 0}; int k = 0;
    for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) { try { const MixedSolid r = boolean(pr.a, pr.b, op); v[k] = vol(r); g[k] = analyze(r).genus; sh[k] = analyze(r).S; } catch (const std::exception& e) { std::printf("%s op %d: %s\n", pr.name, k, e.what()); } ++k; }
    char buf[600]; std::snprintf(buf, sizeof buf, "%s {\"name\": \"%s\", \"volume_A\": %.9f, \"volume_B\": %.9f, \"union\": %.9f, \"intersection\": %.9f, \"difference\": %.9f, \"shells\": [%zu, %zu, %zu], \"genus\": [%lld, %lld, %lld]}", first ? "" : ",\n", pr.name, vol(pr.a), vol(pr.b), v[0], v[1], v[2], sh[0], sh[1], sh[2], g[0], g[1], g[2]);
    man << buf; first = false; std::printf("%s: A %.6f B %.6f | + %.9f  * %.9f  - %.9f\n", pr.name, vol(pr.a), vol(pr.b), v[0], v[1], v[2]); std::fflush(stdout);
  }
  man << "\n]\n";
}
