// scale.cpp — how the time of one Boolean grows with the size of the model: a plate with an n x n grid of features,
// one Boolean per feature; prints the time of each.
//   usage: scale [kind = 0] [n = 4] [generic = 1]
//   kind: 0 square holes on the grid, 1 round holes, 2 dimples (balls that touch the lower face - a degenerate contact),
//         3 square holes each turned a little (all planes different), 4 turned square holes and round holes in turn
//   generic: 1 the generic engine, 0 the special-purpose code only
#include "geonel/exact/display.hpp"
#include <chrono>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static MixedSolid box(Q x0, Q x1, Q y0, Q y1, Q z0, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); }
static MixedSolid cyl(V3 c, V3 a, Q r2, Q h0, Q h1) { return toMixed(CylinderSolid{Cylinder{c, a, r2}, h0, h1}); }
int main(int argc, char** argv) {
  int mode = argc > 1 ? atoi(argv[1]) : 0, N = argc > 2 ? atoi(argv[2]) : 4; bool gen = argc <= 3 || atoi(argv[3]);
  const V3 EZ(q(0), q(0), q(1));
  MixedSolid S = box(q(0), q(4 * N), q(0), q(4 * N), q(0), q(1));
  double total = 0;
  for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
    MixedSolid T = mode == 0 ? box(q(4 * i + 1), q(4 * i + 3), q(4 * j + 1), q(4 * j + 3), q(-1), q(2))
                 : mode == 1 ? cyl(V3(q(4 * i + 2), q(4 * j + 2), q(0)), EZ, q(1), q(-1), q(2))
                 : mode == 2 ? toMixed(BallSolid{Sphere{V3(q(4 * i + 2), q(4 * j + 2), q(1)), q(1)}})
                 : (mode == 4 && (i + j) % 2) ? cyl(V3(q(4 * i + 2), q(4 * j + 2), q(0)), EZ, q(1), q(-1), q(2)) : box(q(4 * i + 1) + q(i + 2 * j, 97), q(4 * i + 3) + q(3 * i + j, 89), q(4 * j + 1) + q(i + j, 83), q(4 * j + 3) + q(2 * i + j, 79), q(-1), q(2));
    const auto t0 = std::chrono::steady_clock::now();
    try { S = gen ? booleanGeneric(S, T, Op::Difference) : booleanSpecial(S, T, Op::Difference); }
    catch (const std::exception& e) { printf("i=%d j=%d: %s\n", i, j, e.what()); return 1; }
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); total += t;
    if (true) { printf("hole %d faces=%zu  %.3f s  vol=%.6f\n", i * N + j + 1, S.faces.size(), t, volume(S)); fflush(stdout); }
  }
  printf("total %.2f s, pass retries %llu\n", total, g_engine.passRetries);
}
