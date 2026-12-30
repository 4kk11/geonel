// e8_push_step.cpp — pushFace (Push::Auto) gives a solid that fastCheck passes, but its STEP does not read back:
// "an edge without a length".  Found by tools/fb/fb_chain 8 0 0 1 (step 18; the input written by CHAIN_DUMP).
//   g++ -std=c++17 -O2 -Iinclude/ek -o e8 tests/chain_cases/e8_push_step.cpp -lpthread && ./e8 tests/chain_cases/e8_push_8.step
#include "fast/fb_check.hpp"
#include "fast/fb_push.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_volume.hpp"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
using namespace fb;
int main(int argc, char** argv) {
  std::ifstream in(argv[1]); std::stringstream ss; ss << in.rdbuf(); Solid S = readStepFast(ss.str()).at(0).s;
  const int f = argc > 2 ? std::atoi(argv[2]) : 17; const double d = argc > 3 ? std::atof(argv[3]) : 0.02088;
  Solid R = pushFace(S, f, d, Push::Auto); std::string why; const bool ok = fastCheck(R, &why);
  std::printf("in: v %.9g f %zu; push face %d by %g: v %.9g f %zu check %d %s\n", fastVolume(S), S.f.size(), f, d, fastVolume(R), R.f.size(), ok, why.c_str());
  double shortest = 1e300; int at = -1; for (size_t e = 0; e < R.e.size(); ++e) { const double l = std::sqrt(dot(R.v[R.e[e].v1].p - R.v[R.e[e].v0].p, R.v[R.e[e].v1].p - R.v[R.e[e].v0].p)); if (l < shortest) { shortest = l; at = (int)e; } }
  { const Edge& e = R.e[(size_t)at]; Box cb; for (const P3& p : e.c.cp) cb.add(p); std::printf("shortest edge (chord) %d: %.3g; solid tol %.3g; curve kind %d deg %d, %zu control points spanning %.3g, t %.17g .. %.17g of %.17g .. %.17g\n", at, shortest, R.tol, (int)e.c.kind, e.c.k.deg, e.c.cp.size(), e.c.cp.empty() ? 0.0 : cb.size(), e.t0, e.t1, e.c.cp.empty() ? 0.0 : e.c.k.lo(), e.c.cp.empty() ? 0.0 : e.c.k.hi()); }
  int bad = 0; for (const StepSolid& s : readStepFast(writeStepFast(R))) { std::printf("read back: ok %d %s v %.9g\n", (int)s.ok, s.why.c_str(), s.ok ? fastVolume(s.s) : 0.0); if (!s.ok) ++bad; }
  return bad ? 1 : 0; }
