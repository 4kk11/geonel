// e14_fillet_deep.cpp — fastFillet of two convex edges (r 0.0464; edge 4 a chain edge where a ball meets a torus that was taken away,
// the normals 1.38 rad apart) takes away a point that lies 0.016 inside the solid and 0.089 from the nearest rounded edge: twice the
// radius, far beyond the set back r tan(angle / 2) = 0.038. After it the point is 0.041 outside. Found by tools/fb/fb_chain 473 0 0 2 (step 3),
// whose referee saw it only at step 8. The solid is made in memory as the chain makes it (a ball, minus a torus, plus a cylinder).
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o e14 tests/chain_cases/e14_fillet_deep.cpp -lpthread && EK_FB_THREADS=1 ./e14
#include "../tests_fast_chain.hpp"
using namespace fb;
int main() { const P3 q{1.5914308947, -0.204115537549, 1.18744910962};
  chain::Run A(473); A.quiet = true; A.mix = 2; (void)A.g.I(26); A.go(3); chain::Run B(473); B.quiet = true; B.mix = 2; (void)B.g.I(26); B.go(4);
  const Solid& S = A.S; const Solid& R = B.S; std::printf("before: f %zu, after: f %zu (%s)\n", S.f.size(), R.f.size(), B.log.back().args.c_str());
  for (int e : {9, 4}) { const Edge& E = S.e[(size_t)e]; double m = 1e9; for (int i = 0; i <= 400; ++i) m = std::min(m, dist(q, E.c.eval(E.t0 + (E.t1 - E.t0) * i / 400))); std::printf("edge %d kind %d: nearest %.4g\n", e, (int)E.c.kind, m); }
  std::vector<chain::Tri> TS, TR; chain::meshOf(S, TS); chain::meshOf(R, TR); double ds = 1e9, dr = 1e9; for (auto& t : TS) ds = std::min(ds, chain::triDistance(q, t)); for (auto& t : TR) dr = std::min(dr, chain::triDistance(q, t));
  std::printf("q: before in %d (mesh distance %.4g), after in %d (mesh distance %.4g); volumes %.9g -> %.9g\n", (int)FastInside(S)(q), ds, (int)FastInside(R)(q), dr, fastVolume(S), fastVolume(R));
  const auto inf = filletEdges(S); for (int e : {9, 4}) std::printf("edge %d: kind %d angle %.3g length %.3g\n", e, inf[(size_t)e].kind, inf[(size_t)e].angle, inf[(size_t)e].length);
  for (size_t f = 0; f < R.f.size(); ++f) std::printf("after face %zu kind %d r %.4g r2 %.4g\n", f, (int)R.f[f].s.kind, R.f[f].s.r, R.f[f].s.r2);
  return FastInside(S)(q) && !FastInside(R)(q) && std::fabs(chain::winding(TR, q)) < 0.5 ? 1 : 0; }
