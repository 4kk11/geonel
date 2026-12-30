// d1_libcxx_map.cpp — the same solid in memory (every vertex and every point of every chain edge alike to the last bit) gives a
// different STEP after mapped(S, scaleMap(...)) with libc++ than with libstdc++: other control points of the refitted curves
// (83,474 against 83,469 bytes). Both answers are good (same volume to 9 digits); a chain of operations then drifts apart.
// From the same solid read from STEP (B-spline edges, no chain edges) the two are alike: the difference is in what mapped() does
// with chain edges (affine.hpp, mapChain and the fit after it).
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude -o d1g tests/chain_cases/d1_libcxx_map.cpp -lpthread
//   clang++ -std=c++17 -O2 -ffp-contract=off -stdlib=libc++ -Iinclude -o d1c tests/chain_cases/d1_libcxx_map.cpp -lpthread
//   GEONEL_THREADS=1 ./d1g > a; GEONEL_THREADS=1 ./d1c > b; cmp a b      (a 2nd argument: print the solid before the map: alike)
#include "../tests_chain.hpp"
int main(int argc, char**) {
  chain::Run R(74); R.quiet = true; (void)R.g.I(26); R.go(2);  // tools/fb/fb_chain 74: a ball and a torus united (step 1)
  if (argc > 1) { for (const geonel::Edge& e : R.S.e) for (const geonel::P3& p : e.c.pts) std::printf("%.17g %.17g %.17g\n", p.x, p.y, p.z); return 0; }
  geonel::Frame f0; f0.o = chain::bbox(R.S).lo; std::printf("%s", geonel::writeStep(geonel::mapped(R.S, geonel::scaleMap(f0, 0.9797798, 1.1966, 1.1))).c_str()); }
