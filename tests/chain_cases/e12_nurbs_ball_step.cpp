// e12_nurbs_ball_step.cpp — a ball made NURBS (nurbsSolid), written to STEP and read back, comes back as a ball (kind Sphere) whose
// seam goes along an edge and back, turning at a vertex that is no pole (chain::spur; fastCheck passes).
// Found by tools/fb/fb_chain 498 0 0 2 (steps 0-2: a ball, nurbs, STEP).
//   g++ -std=c++17 -O2 -Iinclude/ek -o e12 tests/chain_cases/e12_nurbs_ball_step.cpp -lpthread && ./e12
#include "../tests_fast_chain.hpp"
using namespace fb;
int main() {
  chain::Run R(498); R.quiet = true; R.mix = 2; (void)R.g.I(26); R.go(1); const Solid S = R.S; const Solid N = nurbsSolid(S, true);  // the ball of fb_chain 498
  { const Box b = chain::bbox(S); std::printf("the ball: box %.17g %.17g %.17g .. %.17g %.17g %.17g\n", b.lo.x, b.lo.y, b.lo.z, b.hi.x, b.hi.y, b.hi.z); }
  const Solid B = readStepFast(writeStepFast(N)).at(0).s; std::string why;
  std::printf("ball: spur '%s'; nurbs: %zu faces kind %d, spur '%s'; read back: %zu faces kind %d, %zu edges %zu vertices, check %d, v %.9g (was %.9g), spur '%s'\n", chain::spur(S).c_str(), N.f.size(), (int)N.f[0].s.kind, chain::spur(N).c_str(),
    B.f.size(), (int)B.f[0].s.kind, B.e.size(), B.v.size(), (int)fastCheck(B, &why), fastVolume(B), fastVolume(S), chain::spur(B).c_str());
  const Surf& q = B.f[0].s; std::printf("read back: the ball's centre (%.17g %.17g %.17g) r %.17g, axis z (%.6g %.6g %.6g); poles (%.9g %.9g %.9g) (%.9g %.9g %.9g)\n", q.f.o.x, q.f.o.y, q.f.o.z, q.r, q.f.z.x, q.f.z.y, q.f.z.z,
    (q.f.o + q.f.z * q.r).x, (q.f.o + q.f.z * q.r).y, (q.f.o + q.f.z * q.r).z, (q.f.o - q.f.z * q.r).x, (q.f.o - q.f.z * q.r).y, (q.f.o - q.f.z * q.r).z);
  for (size_t i = 0; i < B.v.size(); ++i) std::printf("  vertex %zu (%.9g %.9g %.9g)\n", i, B.v[i].p.x, B.v[i].p.y, B.v[i].p.z);
  const Surf& o = S.f[0].s; std::printf("before: centre (%.17g %.17g %.17g) axis z (%.6g %.6g %.6g)\n", o.f.o.x, o.f.o.y, o.f.o.z, o.f.z.x, o.f.z.y, o.f.z.z);
  return chain::spur(B).empty() ? 0 : 1; }
