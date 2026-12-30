// s2_slow_mix3.cpp — two operations of tools/fb/fb_chain mix 3 that take longer than 10 s on one thread (g++ -O2, the cloud machine):
//   1. blendEdges on three convex edges (7 1 10, r 0.108): 15 s, solved (fb_chain 1006 0 0 3, step 5; the solid made in memory as the chain makes it)
//   2. ballFillet between faces 0 and 2 (radii 0.369 to 0.333): 8.8 s alone (12.5 s beside two other chains), then refused as "edge"
//      (fb_chain 1097 0 0 3, step 27)
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o s2 tests/chain_cases/s2_slow_mix3.cpp -lpthread && EK_FB_THREADS=1 ./s2
#include "../tests_fast_chain.hpp"
using namespace fb;
static double ms() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
int main() {
  { chain::Run R(1006); R.quiet = true; R.mix = 3; (void)R.g.I(26); R.go(5); const double t0 = ms(); std::string said = "solved";
    try { const Solid Q = blendEdges(R.S, {{7, 0.10818828174235694}, {1, 0.10818828174235694}, {10, 0.10818828174235694}}); said += ", v " + std::to_string(fastVolume(Q)); } catch (const FastError& e) { said = e.kind + ": " + e.what(); }
    std::printf("1. blendEdges (fb_chain 1006 step 5): %.1f s, %s\n", (ms() - t0) / 1000, said.c_str()); }
  { chain::Run R(1097); R.quiet = true; R.mix = 3; (void)R.g.I(26); R.go(27); const double t0 = ms(); std::string said = "solved";
    try { (void)ballFillet(faceSheet(R.S, 0), 0, {2.84335247270384, 3.3743494337315338, 1.5467307237430235}, faceSheet(R.S, 2), 0, {2.315271389869852, 3.2383728470752935, 0.87848615385550488}, {{0, 0.36881525862102338}, {1, 0.33275892299980697}}); }
    catch (const FastError& e) { said = e.kind + ": " + e.what(); }
    std::printf("2. ballFillet (fb_chain 1097 step 27): %.1f s, %s\n", (ms() - t0) / 1000, said.c_str()); } }
