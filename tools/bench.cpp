// Times a fixed list of representative Booleans and writes dashboard/bench.json.
//   build/bench dashboard/bench.json
// Each case runs three times (once when a run takes more than 20 s); the best time counts. The volume of every result is
// checked against the value given here, so a change that makes a case faster by making it wrong does not go unnoticed.
#include "geonel/exact/display.hpp"
#include <chrono>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>
using namespace geonel::exact;

static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const V3 O(q(0), q(0), q(0)), EX(q(1), q(0), q(0)), EY(q(0), q(1), q(0)), EZ(q(0), q(0), q(1));
static MixedSolid box(Q x0, Q x1, Q y0, Q y1, Q z0, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); }
static MixedSolid cyl(V3 c, V3 a, Q r2, Q h0, Q h1) { return toMixed(CylinderSolid{Cylinder{c, a, r2}, h0, h1}); }
static MixedSolid ball(V3 c, Q r2) { return toMixed(BallSolid{Sphere{c, r2}}); }
static MixedSolid cone(V3 v, V3 a, Q k, Q t0, Q t1) { return toMixed(ConeSolid{Cone{v, a, k}, t0, t1}); }
static MixedSolid torus(V3 c, V3 a, Q R, Q r) { return toMixed(TorusSolid{Torus{c, a, R, r}}); }

struct Case { std::string id, name, engine; std::function<MixedSolid()> run; double volume; };

int main(int argc, char** argv) {
  const char* out = argc > 1 ? argv[1] : "dashboard/bench.json";
  const double PI = std::acos(-1.0);
  // operands that are results themselves are built once, outside the clock
  const MixedSolid plate = box(q(-3), q(3), q(-3), q(3), q(-1, 4), q(1, 4)), T = torus(O, EZ, q(2), q(1, 2));
  const MixedSolid grooved = boolean(plate, T, Op::Difference);
  const MixedSolid cube = box(q(-1), q(1), q(-1), q(1), q(-1), q(1));
  const MixedSolid drilled = boolean(cube, cyl(O, EZ, q(1, 4), q(-2), q(2)), Op::Difference);
  const double vGroove = 18 - 2 * PI * 2 * 2 * (0.25 * std::asin(0.5) + 0.25 * std::sqrt(0.1875));
  // a plate with n x n square holes, each turned a little out of the grid (all planes different); built hole by hole
  auto hole = [&](int N, int n) { const int i = n / N, j = n % N; return box(q(4 * i + 1) + q(i + 2 * j, 97), q(4 * i + 3) + q(3 * i + j, 89), q(4 * j + 1) + q(i + j, 83), q(4 * j + 3) + q(2 * i + j, 79), q(-1), q(2)); };
  auto holedArea = [&](int N, int n) { const int i = n / N, j = n % N; return (2 + (3.0 * i + j) / 89 - (i + 2.0 * j) / 97) * (2 + (2.0 * i + j) / 79 - (i + j) / 83.0); };
  auto perforated = [&](int N, int count, double& v) { MixedSolid S = box(q(0), q(4 * N), q(0), q(4 * N), q(0), q(1)); v = 16.0 * N * N; for (int n = 0; n < count; ++n) { S = boolean(S, hole(N, n), Op::Difference); v -= holedArea(N, n); } return S; };
  double v15 = 0, v48 = 0, v255 = 0;
  const MixedSolid plate15 = perforated(4, 15, v15), plate48 = perforated(7, 48, v48), plate255 = perforated(16, 255, v255);
  // a plate with pairs of crossing holes of different radii (their edges are curves of degree 4); the 8th pair is the one measured
  auto crossY = [&](int i) { return cyl(V3(q(4 * i + 2), q(0), q(1)), EY, q(1, 4), q(-1), q(5)); };
  auto crossZ = [&](int i) { return cyl(V3(q(4 * i + 2), q(2), q(0)), EZ, q(1, 9), q(-1), q(3)); };
  MixedSolid cross7 = box(q(0), q(32), q(0), q(4), q(0), q(2));
  for (int i = 0; i < 7; ++i) cross7 = boolean(boolean(cross7, crossY(i), Op::Difference), crossZ(i), Op::Difference);
  const MixedSolid cross7y = boolean(cross7, crossY(7), Op::Difference);
  std::vector<Case> cases = {
    {"grid16", "穴 15 個の板に 16 個目の四角い穴（66 面 → 70 面）", "自動", [&] { return boolean(plate15, hole(4, 15), Op::Difference); }, v15 - holedArea(4, 15)},
    {"grid16_special", "同じ（専用の経路だけで）", "専用", [&] { return booleanSpecial(plate15, hole(4, 15), Op::Difference); }, v15 - holedArea(4, 15)},
    {"cross8", "交わる穴 7 組の板に、8 組目の 2 本目の穴（4 次曲線。27 面 → 30 面）", "自動", [&] { return boolean(cross7y, crossZ(7), Op::Difference); }, -1},
    {"grid256", "穴 255 個の板に 256 個目の四角い穴（1026 面 → 1030 面）", "自動", [&] { return boolean(plate255, hole(16, 255), Op::Difference); }, v255 - holedArea(16, 255)},
    {"grid49", "穴 48 個の板に 49 個目の四角い穴（198 面 → 202 面）", "自動", [&] { return boolean(plate48, hole(7, 48), Op::Difference); }, v48 - holedArea(7, 48)},
    {"box_box", "箱 − ずらした箱", "専用", [&] { return boolean(cube, box(q(0), q(2), q(0), q(2), q(0), q(2)), Op::Difference); }, 7},
    {"box_box_generic", "箱 − ずらした箱（汎用エンジンで）", "汎用", [&] { return booleanGeneric(cube, box(q(0), q(2), q(0), q(2), q(0), q(2)), Op::Difference); }, 7},
    {"hole", "箱に丸穴", "専用", [&] { return boolean(cube, cyl(O, EZ, q(1, 4), q(-2), q(2)), Op::Difference); }, 8 - PI / 2},
    {"hole_generic", "箱に丸穴（汎用エンジンで）", "汎用", [&] { return booleanGeneric(cube, cyl(O, EZ, q(1, 4), q(-2), q(2)), Op::Difference); }, 8 - PI / 2},
    {"cross_hole", "十字穴（同じ径の2本目の穴）", "専用", [&] { return boolean(drilled, cyl(O, EX, q(1, 4), q(-2), q(2)), Op::Difference); }, 8 - PI + 16.0 / 24},
    {"cross_hole_small", "径の違う2本目の穴（4次曲線）", "専用", [&] { return boolean(drilled, cyl(O, EX, q(1, 16), q(-2), q(2)), Op::Difference); }, -1},
    {"ball_hole", "球に穴（中心を通る）", "専用", [&] { return boolean(ball(O, q(1)), cyl(O, EZ, q(1, 4), q(-2), q(2)), Op::Difference); }, 4 * PI / 3 * std::pow(0.75, 1.5)},
    {"countersink", "皿穴（板 − 円錐）", "専用", [&] { return boolean(box(q(-2), q(2), q(-2), q(2), q(0), q(1)), cone(V3(q(0), q(0), q(-1, 2)), EZ, q(1), q(0), q(3)), Op::Difference); }, 16 - PI * (3.375 - 0.125) / 3},
    {"cone_apex_ball", "円錐 ∩ 頂点を通る球", "汎用", [&] { return boolean(cone(O, EZ, q(1), q(0), q(3)), ball(V3(q(1), q(0), q(0)), q(1)), Op::Intersection); }, -1},
    {"torus_block", "トーラス ∩ 箱", "汎用", [&] { return boolean(T, box(q(1), q(3), q(-1), q(1), q(-1), q(1)), Op::Intersection); }, -1},
    {"torus_drill", "トーラスに穴（8次の曲線）", "汎用", [&] { return boolean(T, cyl(O, EX, q(1, 16), q(0), q(4)), Op::Difference); }, -1},
    {"torus_groove", "板にトーラスの溝", "汎用", [&] { return boolean(plate, T, Op::Difference); }, vGroove},
    {"groove_drill", "溝つきの板に穴（結果の再入力）", "汎用", [&] { return boolean(grooved, cyl(V3(q(2), q(0), q(0)), EZ, q(1, 4), q(-2), q(2)), Op::Difference); }, -1},
    {"groove_ball", "溝つきの板 − 球（結果の再入力）", "汎用", [&] { return boolean(grooved, ball(V3(q(2), q(0), q(1, 4)), q(1, 4)), Op::Difference); }, -1},
  };
  FILE* f = std::fopen(out, "w");
  if (!f) { std::perror(out); return 1; }
  std::fprintf(f, "{\"rows\": [\n");
  int bad = 0;
  for (size_t i = 0; i < cases.size(); ++i) {
    const Case& c = cases[i]; double best = 1e300, v = 0; size_t faces = 0; std::string err;
    for (int rep = 0; rep < 3 && err.empty(); ++rep) {
      const auto t0 = std::chrono::steady_clock::now();
      try { MixedSolid r = c.run(); const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); best = std::min(best, t); v = volume(r); faces = r.faces.size(); }
      catch (const std::exception& e) { err = e.what(); }
      if (best > 20) break;
    }
    const bool ok = err.empty() && (c.volume < 0 || std::fabs(v - c.volume) <= 1e-5 * std::max(1.0, c.volume));
    if (!ok) ++bad;
    std::printf("%-18s %9.1f ms  volume %.6f  faces %zu  %s%s\n", c.id.c_str(), best * 1e3, v, faces, ok ? "ok" : "WRONG ", err.c_str());
    std::fprintf(f, "  {\"id\": \"%s\", \"name\": \"%s\", \"engine\": \"%s\", \"ms\": %.1f, \"faces\": %zu, \"volume\": %.6f, \"ok\": %s}%s\n",
                 c.id.c_str(), c.name.c_str(), c.engine.c_str(), best * 1e3, faces, v, ok ? "true" : "false", i + 1 < cases.size() ? "," : "");
    std::fflush(stdout);
  }
  std::fprintf(f, "]}\n"); std::fclose(f);
  return bad ? 1 : 0;
}
