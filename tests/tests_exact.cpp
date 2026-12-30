// The fast Boolean (geonel/boolean.hpp, doubles and a tolerance) against the exact kernel (mixed.hpp boolean): the same solids - boxes,
// cylinders, balls, cones, frustums, rings - from rational numbers, all three operations, the volumes side by side.
//   FBX_N pairs (default 300), FBX_FROM the first (default 0), FBX_SECONDS: stop after that long, in the middle of an operation
//   of the exact kernel too (default 240), FBX_VERBOSE=1: every refusal
#include "geonel/boolean.hpp"
#include "geonel/make.hpp"
#include "geonel/volume.hpp"
#include "geonel/exact/mixed.hpp"
#include <chrono>
#include <cstdio>
#include <map>
#include <mutex>
#include <random>
#include <thread>
static long long g_n = 0, g_bad = 0;
static std::mt19937 rng;
static geonel::exact::Q q(long long a, long long b = 1) { return geonel::exact::Q(geonel::exact::BigInt(a), geonel::exact::BigInt(b)); }
static long long pick(long long a, long long b) { return a + (long long)(rng() % (unsigned long long)(b - a + 1)); }
static geonel::P3 p3(const geonel::exact::V3& v) { return {v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; }
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Two { geonel::exact::MixedSolid e; geonel::Solid f; std::string name; };
static Two make(int kind, const geonel::exact::Mat& M, int grid) {  // kind: 0 box, 1 cylinder, 2 ball, 3 cone, 4 frustum, 5 ring
  using namespace geonel::exact; const long long D = grid ? 4 : 16; auto size = [&](long long a, long long b) { return q(pick(a * D / 4, b * D / 4), D); }; const V3 o(q(pick(-3 * D / 4, 3 * D / 4), D), q(pick(-3 * D / 4, 3 * D / 4), D), q(pick(-3 * D / 4, 3 * D / 4), D));
  const V3 X(M[0][0], M[1][0], M[2][0]), Y(M[0][1], M[1][1], M[2][1]), Z(M[0][2], M[1][2], M[2][2]); geonel::Frame F; F.o = p3(o); F.x = p3(X); F.y = p3(Y); F.z = p3(Z); Two t;
  if (kind == 0) { const Q a = size(2, 7), b = size(2, 7), c = size(2, 7); const Q x = dot(o, X), y = dot(o, Y), z = dot(o, Z); t.e = toMixed(transformed(makeBox(x, y, z, x + a, y + b, z + c), M)); t.f = geonel::makeBox(F, a.toDouble(), b.toDouble(), c.toDouble()); t.name = "box"; }
  else if (kind == 1) { const Q r = size(1, 4), h = size(2, 9); t.e = toMixed(CylinderSolid{Cylinder{o, Z, r * r}, q(0), h}); t.f = geonel::makeCylinder(F, r.toDouble(), h.toDouble()); t.name = "cylinder"; }
  else if (kind == 2) { const Q r = size(2, 5); t.e = toMixed(BallSolid{Sphere{o, r * r}}); t.f = geonel::makeSphere(F, r.toDouble()); t.name = "ball"; }
  else if (kind == 3 || kind == 4) { const Q k = q(pick(1, 4), 4), t1 = size(4, 8), t0 = kind == 3 ? q(0) : size(1, 3); t.e = toMixed(ConeSolid{Cone{o, Z, k * k}, t0, t1}); geonel::Frame G = F; G.o = F.o + F.z * t1.toDouble(); G.z = F.z * -1.0; G.y = F.y * -1.0; const double w = k.toDouble(); t.f = geonel::makeCone(G, w * t1.toDouble(), w * t0.toDouble(), (t1 - t0).toDouble()); t.name = kind == 3 ? "cone" : "frustum"; }
  else { const Q R = size(4, 6), r = size(1, 2); t.e = toMixed(TorusSolid{Torus{o, Z, R, r}}); t.f = geonel::makeTorus(F, R.toDouble(), r.toDouble()); t.name = "ring"; }
  return t; }

int main() { std::setvbuf(stdout, nullptr, _IONBF, 0); auto env = [](const char* n, int d) { const char* e = std::getenv(n); return e && *e ? std::atoi(e) : d; }; const int N = env("FBX_N", 300), one = env("FBX_ONE", -1); const double most = env("FBX_SECONDS", 240), t0 = now(); const bool verbose = env("FBX_VERBOSE", 0) != 0;
  const int from = env("FBX_FROM", 0); std::mutex mu;
  const int kinds[12] = {0, 1, 0, 2, 1, 0, 3, 1, 4, 2, 0, 5}; std::vector<double> rel, tf, te; std::map<std::string, int> why[2]; int both = 0, asked = 0, fastOnly = 0, exactOnly = 0, none = 0, pairs = 0, off = 0;
    auto at = [](std::vector<double> v, double f) { if (v.empty()) return 0.0; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(f * (double)v.size()))]; };
  auto tell = [&]() {
  std::printf("%d pairs, %d operations: both solved %d, only fast %d, only exact %d, neither %d (%.0f s)\n", pairs, asked, both, fastOnly, exactOnly, none, now() - t0);
  std::printf("the volumes, relative to the first solid: median %.1e, 95%% %.1e, most %.1e, over 1e-6: %d\n", at(rel, .5), at(rel, .95), at(rel, 1), off);
  std::printf("seconds of the Boolean: fast median %.6f 95%% %.6f; exact median %.4f 95%% %.3f\n", at(tf, .5), at(tf, .95), at(te, .5), at(te, .95));
  for (int k = 0; k < 2; ++k) for (const auto& w : why[k]) std::printf("  %s refused %4d  %s\n", k ? "exact" : "fast", w.second, w.first.c_str());
  std::printf("%lld checks, %lld failed\n", g_n, g_bad); return g_bad ? 1 : 0; };
  std::string cur; std::thread([&]() { for (;;) { std::this_thread::sleep_for(std::chrono::milliseconds(200)); if (now() - t0 > most) { mu.lock(); std::printf("stopped by the time in %s\n", cur.c_str()); std::_Exit(tell()); } } }).detach();
  for (int i = from; i < from + N && now() - t0 < most; ++i) { if (one >= 0 && i != one) continue; rng.seed((unsigned)(i * 104729 + 7)); const int mode = i % 3; int ka = kinds[rng() % 12], kb = kinds[rng() % 12]; if (ka == 5) kb = 0; else if (kb == 5) ka = 0;  // (a ring with a curved face: minutes in the exact kernel)
    ++pairs;
    auto turn = [&]() { return geonel::exact::rotation(0, q(pick(-9, 9), 10)) * geonel::exact::rotation(1, q(pick(-9, 9), 10)) * geonel::exact::rotation(2, q(pick(-9, 9), 10)); }; auto right = [&]() { const int a = (int)pick(0, 2); return pick(0, 2) ? geonel::exact::rotation(a, q(pick(0, 1) ? 1 : -1)) : geonel::exact::identity(); };
    const Two A = make(ka, mode ? right() : turn(), mode), B = make(kb, mode ? right() : turn(), mode); const double va = geonel::volume(A.f);
    for (int o = 0; o < 3; ++o) { const std::string nm = std::to_string(i) + " (" + A.name + ", " + B.name + ") op " + std::to_string(o); mu.lock(); cur = nm; mu.unlock(); double vf = 0, ve = 0, s = 0, z = 0; bool fo = false, eo = false; std::string wf, we;
      s = now(); try { const geonel::Solid R = geonel::boolean(A.f, B.f, (geonel::Op)o); s = now() - s; vf = R.f.empty() ? 0 : geonel::volume(R); fo = true; } catch (const std::exception& x) { wf = x.what(); }
      z = now(); try { const geonel::exact::MixedSolid R = geonel::exact::boolean(A.e, B.e, o == (int)geonel::Op::Union ? geonel::exact::Op::Union : o == (int)geonel::Op::Intersection ? geonel::exact::Op::Intersection : geonel::exact::Op::Difference); z = now() - z; ve = geonel::exact::volume(R); eo = true; } catch (const std::exception& x) { we = x.what(); }
      std::lock_guard<std::mutex> lk(mu); ++asked; if (fo && eo) { ++both; const double d = std::fabs(vf - ve) / va; rel.push_back(d); tf.push_back(s); te.push_back(z); ++g_n; if (d > 1e-6) { ++g_bad; ++off; std::printf("  FAIL %s: fast %.12g, exact %.12g\n", nm.c_str(), vf, ve); } } else if (fo) ++fastOnly; else if (eo) ++exactOnly; else ++none;
      if (!fo) ++why[0][wf]; if (!eo) ++why[1][we.substr(0, 90)]; if (verbose && (!fo || !eo)) std::printf("  %s: fast %s | exact %s\n", nm.c_str(), fo ? "solved" : wf.c_str(), eo ? "solved" : we.substr(0, 100).c_str()); } }
  mu.lock(); return tell(); }
