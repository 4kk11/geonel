// fb_chain.cpp — the fast engine used as a user uses it: one solid through 5 to 30 operations chosen at random (a Boolean with a
// primitive, round, chamfer, blend, split, mirror, move, scale, push a face, offset, shell, STEP written and read back), each on what
// the one before gave. The engine is not its own referee:
//   model    every step also changes a formula of the inside (CSG of the primitives' formulas, moved, cut, with "do not know" zones
//            where a rounding, a push or an offset changes the shape in ways the formula does not follow). Points well inside or
//            well outside it (|f| > margin; |f| is at most the distance to the surface) are asked of a triangle mesh of the result
//            (winding number). One that is on the wrong side: a wrong answer.
//   volumes  Boolean: |S u T| + |S n T| = |S| + |T|, |S - T| + |S n T| = |S|; split: the parts add up; mirror and move keep it;
//            scale multiplies it; round / chamfer of convex edges only take away, of concave edges only add.
//   sound    fastCheck on everything that is returned (a broken solid that is not refused is a wrong answer)
//   STEP     every result written and read back: as many faces, the same volume (1e-5)
// One line per step (stdout, flushed): seed step op parameters -> ok|refused|wrong|empty, volume to 9 digits, faces; the time in ms
// at the end of the line after '#'. Runs that crash or do not end are caught by tools/fb/fb_chain.py, which runs one seed per process.
//   fb_chain <seed> [steps 5..30, 0: chosen by the seed] [points of the referee per step, default 160] [mix: 0, or 1 to also draw
//   many (several primitives at once, checked against one Boolean after another) and nurbs (all faces made NURBS); 2: also profile (a
//   polygon extruded or revolved, then a Boolean with it) and roundsplit (a split by the walls of an extruded circle); other chains]
// The random numbers are this file's own (splitmix64): the same on every compiler and standard library. No two draws are ever in
// one expression (the order of evaluation of arguments is not fixed in C++).
#include "../../tests/tests_fast_chain.hpp"

int main(int argc, char** argv) {
  if (argc < 2) { std::fprintf(stderr, "fb_chain <seed> [steps] [points] [mix]\n"); return 2; }
  const unsigned long long seed = std::strtoull(argv[1], nullptr, 10); chain::Run R(seed); R.seed = seed; int n = argc > 2 ? std::atoi(argv[2]) : 0; if (argc > 3 && std::atoi(argv[3]) > 0) R.points = std::atoi(argv[3]); if (argc > 4) R.mix = std::atoi(argv[4]);
  const int drawn = 5 + R.g.I(26); if (n <= 0) n = drawn;  // (drawn always: a chain cut short is the start of the whole one)
  if (R.mix) std::printf("seed %llu steps %d mix %d\n0 ", seed, n, R.mix); else std::printf("seed %llu steps %d\n0 ", seed, n); R.go(n); std::printf("end wrong %d\n", R.wrong); return R.wrong ? 1 : 0; }
