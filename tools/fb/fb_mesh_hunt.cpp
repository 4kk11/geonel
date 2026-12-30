// fb_mesh_hunt.cpp - looks for what is wrong with the triangles for the eye (fast/fb_mesh.hpp), the box (fast/fb_box.hpp) and the nearest
// places (fast/fb_gap.hpp) of random Booleans of shapes at the extremes: needles, thin plates, tiny ones, free forms drawn to a point, far from
// the origin. The referees are not the code they judge: every side of a triangle once each way (by the bits of the corners), the area of every face
// (measureSolid), the normals of the surfaces, the volume (fastVolume); for the box, points of the triangles; for distances, the points of the triangles.
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o build/mesh_hunt tools/fb/fb_mesh_hunt.cpp -lpthread && build/mesh_hunt [n] [seed] [only]
//   prints a line for each solid with something wrong ("BAD"), and a sum at the end. FBMH_KEEP=i: the solid of number i to kept_i.step
#include "fast/fb_boolean.hpp"
#include "fast/fb_box.hpp"
#include "fast/fb_gap.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_prim.hpp"
#include "fast/fb_step_out.hpp"
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
using namespace fb;

static std::mt19937_64 g;
static double U(double a, double b) { return a + (b - a) * (double)(g() >> 11) * 0x1p-53; }
static P3 way() { for (;;) { const double x = U(-1, 1); const double y = U(-1, 1); const double z = U(-1, 1); const P3 p{x, y, z}; if (norm(p) > 0.1 && norm(p) < 1) return unit(p); } }
static Frame somewhere(double r) { const double x = U(-r, r); const double y = U(-r, r); const double z = U(-r, r); const P3 a = way(); const P3 b = way(); return frameZ({x, y, z}, a, b); }

static Solid one(int kind, double& tiny) {
  const Frame f = somewhere(1); tiny = 1;
  // (every number drawn before it is used: the order in which a call's arguments are worked out is not the same with every compiler)
  double x[16]; for (double& v : x) v = U(0, 1); auto in = [&](int i, double lo, double hi) { return lo + (hi - lo) * x[i]; }; auto ten = [&](int i, double lo, double hi) { return std::pow(10, in(i, lo, hi)); };
  switch (kind) {
    case 0: { const double r = ten(0, -3, -1); tiny = r; return makeCylinder(f, r, in(1, 2, 10)); }                   // a needle
    case 1: { const double t = ten(0, -3, -1); tiny = t; return makeBox(f, in(1, 2, 6), in(2, 2, 6), t); }           // a thin plate
    case 2: { const double r = in(0, 1, 3), q = r * ten(1, -3, -1); tiny = q; return makeTorus(f, r, q); }          // a thin ring
    case 3: { const double a = in(0, 0.5, 2); return makeEllipsoid(f, a, a * ten(1, -2, 0), in(2, 0.5, 2)); }         // flat egg
    case 4: return makeCone(f, in(0, 0.5, 2), 0, in(1, 0.01, 5));                                                     // a flat or a long cone
    case 5: return makeSphere(f, in(0, 0.3, 2));
    case 6: return makeBox(f, in(0, 0.5, 3), in(1, 0.5, 3), in(2, 0.5, 3));
    case 7: return makeParaboloid(f, in(0, 0.1, 1), in(1, 0.5, 3));
    case 8: { std::array<double, 16> h; for (int i = 0; i < 16; ++i) h[(size_t)i] = 0.05 + 2.95 * x[i]; const double a = U(1, 3), b = U(1, 3); return makeBumpy(f, a, b, h); }
    case 9: return makeTube(f, in(0, 1, 2), in(1, 0.5, 0.99), in(2, 0.5, 3));
    case 10: return makeCone(f, in(0, 0.5, 2), in(1, 0.001, 0.05), in(2, 1, 3));                                      // a cone with a tiny top
    default: { const double a = in(0, 0.5, 2); return makeEllipsoid(f, a * ten(1, -2, 0), a * ten(2, -2, 0), a); }       // a needle-like or flat egg
  } }

int main(int argc, char** argv) {
  const int n = argc > 1 ? std::atoi(argv[1]) : 200; const unsigned long long seed = argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 1; const int only = argc > 3 ? std::atoi(argv[3]) : -1;
  int solids = 0, refused = 0, bad = 0, bboxBad = 0, gapBad = 0; double msMesh = 0, msBox = 0; size_t tris = 0;
  for (int i = 0; i < n; ++i) { g.seed(seed * 1000003ull + (unsigned long long)i); if (only >= 0 && i != only) continue;
    double ta = 1, tb = 1; const int ka = (int)(g() % 12); const int kb = (int)(g() % 12); const int op = (int)(g() % 4);
    Solid A = one(ka, ta), B = one(kb, tb); Solid R; std::string what = std::to_string(ka) + (op == 0 ? "+" : op == 1 ? "&" : op == 2 ? "-" : " alone ") + std::to_string(kb);
    try { R = op == 3 ? A : fastBoolean(A, B, op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference); } catch (const FastError&) { ++refused; continue; }
    if (R.f.empty()) continue;
    // where: scale and far away
    const int where = (int)(g() % 4); const double e1 = U(-5, -2), e2 = U(2, 5), k = where == 1 ? std::pow(10, e1) : where == 2 ? std::pow(10, e2) : 1; Frame m = somewhere(1); const double ox = U(-1, 1), oy = U(-1, 1), oz = U(-1, 1), oe = U(4, 7); if (where == 3) m.o = P3{ox, oy, oz} * std::pow(10, oe); const double home = fastVolume(R); R = moved(R, m, k);
    what += " w" + std::to_string(where);
    if (const char* w = std::getenv("FBMH_KEEP")) if (std::atoi(w) == i) std::ofstream("kept_" + std::to_string(i) + ".step", std::ios::binary) << writeStepFast(R);
    ++solids; const auto t0 = std::chrono::steady_clock::now(); MeshOptions mo; const int fine = (int)(g() % 4); if (fine == 1) { mo.sag = 4e-5 * fvol::edgeBox(R).size(); mo.turn = 0.08; } else if (fine == 2) { mo.sag = 4e-3 * fvol::edgeBox(R).size(); mo.turn = 0.6; } what += " f" + std::to_string(fine);
    SolidMesh M; try { M = meshSolid(R, mo); } catch (const std::exception& e) { std::printf("%d %s BAD mesh threw %s\n", i, what.c_str(), e.what()); ++bad; continue; }
    msMesh += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    const MeshReport r = checkMesh(M); tris += r.triangles; const SolidMeasure Q = measureSolid(R, true); const double v = Q.ok ? Q.volume : std::nan(""); const bool unsure = !(std::fabs(v - home * k * k * k) <= 1e-6 * std::fabs(home * k * k * k)); /* (the referee is not sure of itself: measured where it was made, the volume was another) */ const Box eb = fvol::edgeBox(R); const double size = eb.size(), sag = mo.sag > 0 ? mo.sag : 4e-4 * std::max(size, [&] { Box t; for (const FaceMesh& F : M.f) for (const P3& p : F.p) t.add(p); return t.size(); }()); /* (the size as the mesher takes it: a face may reach beyond the edges) */
    size_t much = 0, less = 0, turned = 0; double worstMuch = 0;
    for (size_t f = 0; f < M.f.size() && f < Q.faces.size(); ++f) { const FaceMesh& F = M.f[f]; double a = 0; for (size_t t = 0; t + 2 < F.tri.size(); t += 3) { const P3 &x = F.p[(size_t)F.tri[t]], &y = F.p[(size_t)F.tri[t + 1]], &z = F.p[(size_t)F.tri[t + 2]]; const P3 c = cross(y - x, z - x); a += 0.5 * norm(c); const double L = std::max({dist(x, y), dist(y, z), dist(z, x)}); const P3 nn = F.n[(size_t)F.tri[t]] + F.n[(size_t)F.tri[t + 1]] + F.n[(size_t)F.tri[t + 2]]; if (norm(c) >= 0.02 * L * L && !(dot(c, nn) > 0.5 * norm(c) * norm(nn))) ++turned; }
      const double A0 = Q.faces[f].area; if (F.ok && A0 > 0 && !unsure) { if (a > A0 * 1.02 + 4 * sag * std::sqrt(A0)) { ++much; worstMuch = std::max(worstMuch, a / A0); } else if (a < A0 * 0.9 - 40 * sag * std::sqrt(A0)) ++less; } }
    if (std::getenv("FBMH_FACES")) for (size_t f = 0; f < M.f.size(); ++f) { const FaceMesh& F = M.f[f]; double a = 0; for (size_t t = 0; t + 2 < F.tri.size(); t += 3) a += 0.5 * norm(cross(F.p[(size_t)F.tri[t + 1]] - F.p[(size_t)F.tri[t]], F.p[(size_t)F.tri[t + 2]] - F.p[(size_t)F.tri[t]])); std::printf("  face %zu kind %d flip %d rings %zu: %zu points %zu triangles, area %.6g of %.6g, crossed %d %s\n", f, (int)R.f[f].s.kind, (int)R.f[f].flip, R.f[f].rings.size(), F.p.size(), F.tri.size() / 3, a, f < Q.faces.size() ? Q.faces[f].area : -1.0, F.crossed, F.why.c_str()); }
    const double off = std::fabs(r.volume - home * k * k * k) / std::fabs(home * k * k * k); const bool thin = std::fabs(v) < 1e-3 * size * size * size;
    const bool wrong = r.open || r.failed || much || turned || less || !(off < (thin ? 0.3 : fine == 2 ? 0.15 : 0.05));
    // the box: no point of the triangles outside it; and every side of it touched by one, within the sag
    bool boxWrong = false; std::string bw; try { const auto t1 = std::chrono::steady_clock::now(); const Box b = exactBox(R); msBox += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t1).count(); Box mb; for (const FaceMesh& F : M.f) for (const P3& p : F.p) mb.add(p); for (const auto& l : M.e) for (const P3& p : l) mb.add(p); const double e = 1e-9 * size + 1e-12 * norm(m.o);
      const double lo[3] = {b.lo.x - mb.lo.x, b.lo.y - mb.lo.y, b.lo.z - mb.lo.z}, hi[3] = {mb.hi.x - b.hi.x, mb.hi.y - b.hi.y, mb.hi.z - b.hi.z}; for (int c = 0; c < 3; ++c) { if (lo[c] > e || hi[c] > e) { boxWrong = true; bw += " outside" + std::to_string(c) + " " + std::to_string(std::max(lo[c], hi[c]) / size); } if (-lo[c] > 2.5 * sag || -hi[c] > 2.5 * sag) { boxWrong = true; bw += " loose" + std::to_string(c) + " " + std::to_string(std::max(-lo[c], -hi[c]) / size); } } }
    catch (const std::exception& e) { boxWrong = true; bw = std::string(" threw ") + e.what(); }
    // a point near the solid: the nearest place no farther than the nearest point of the triangles, and not much nearer than them less the sag
    bool gapWrong = false; std::string gw; try { const P3 c = (eb.lo + eb.hi) * 0.5; for (int t = 0; t < 3; ++t) { const P3 w = way(); const double far = U(0.3, 1.5); const P3 p = c + w * (size * far); const Place q = closestPlace(R, p); double best = 1e300; for (const FaceMesh& F : M.f) for (size_t s = 0; s + 2 < F.tri.size(); s += 3) best = std::min(best, dist(p, fgap::onTri(p, {{F.p[(size_t)F.tri[s]], F.p[(size_t)F.tri[s + 1]], F.p[(size_t)F.tri[s + 2]]}}))); double corner = 1e300; for (const FaceMesh& F : M.f) for (int s : F.tri) corner = std::min(corner, dist(p, F.p[(size_t)s])); for (const auto& l : M.e) for (const P3& x : l) corner = std::min(corner, dist(p, x));  // (the corners lie on the skin; the triangles within the sag of it)
        if (q.d > corner + 1e-9 * size + 1e-13 * norm(m.o) || q.d < best - 2.5 * sag) { gapWrong = true; gw += " told " + std::to_string(q.d / size) + " triangles " + std::to_string(best / size); } } }
    catch (const std::exception& e) { gapWrong = true; gw = std::string(" threw ") + e.what(); }
    bad += wrong; bboxBad += boxWrong; gapBad += gapWrong; std::uint64_t h = 1469598103934665603ull; auto mix = [&](const void* x, size_t z) { const unsigned char* c = (const unsigned char*)x; for (size_t j = 0; j < z; ++j) { h ^= c[j]; h *= 1099511628211ull; } }; for (const FaceMesh& F : M.f) { mix(F.p.data(), F.p.size() * sizeof(P3)); mix(F.n.data(), F.n.size() * sizeof(P3)); mix(F.tri.data(), F.tri.size() * sizeof(int)); } for (const auto& l : M.e) mix(l.data(), l.size() * sizeof(P3)); what += " hash " + std::to_string(h);  // (the same triangles to the last bit: the same number)
    if (wrong || boxWrong || gapWrong || std::getenv("FBMH_ALL")) if (unsure) what += " VOLUME-REFEREE-OFF(" + std::to_string(v) + " here, " + std::to_string(home * k * k * k) + " at home)";
    std::printf("%d %s%s faces %zu tri %zu open %zu failed %zu crossed %zu much %zu (x%.3g) less %zu turned %zu voloff %.3g%s%s%s%s %s\n", i, what.c_str(), wrong ? " BAD" : "", R.f.size(), r.triangles, r.open, r.failed, r.crossed, much, worstMuch, less, turned, off, boxWrong ? " BOX" : "", bw.c_str(), gapWrong ? " GAP" : "", gw.c_str(), r.why.c_str());
    std::fflush(stdout); }
  std::printf("mesh_hunt: %d solids, %d refused Booleans, %d meshes wrong, %d boxes wrong, %d nearest places wrong; %zu triangles, mesh %.0f ms, box %.0f ms\n", solids, refused, bad, bboxBad, gapBad, tris, msMesh, msBox); return 0; }
