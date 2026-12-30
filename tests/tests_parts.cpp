// tests_fast_parts — the parts made from a seed for tests and tools (tools/fb/fb_parts.hpp).
//   FBP_N=n   parts (default 10)   FBP_SEED=s   the first seed (default 1)
// What is held: the same seed gives the same part (its own random numbers, pinned here by value); every part is sound and of the size of a real one; every face is told to the step it
// came from, and that step made such a face (a hole a cylinder, a corner a ball, a foot a ring); made again without a step that stands alone, the volume is that of the part less what
// the step added: by the volume of the Boolean, not by the step.
#include "../tools/fb/fb_parts.hpp"
#include <cstdio>
#include <cstdlib>
#include <map>
using namespace fb;
static int g_n = 0, g_bad = 0;
static bool ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); return c; }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.17g", v); return b; }

int main() {
  const int N = std::getenv("FBP_N") ? std::atoi(std::getenv("FBP_N")) : 10, first = std::getenv("FBP_SEED") ? std::atoi(std::getenv("FBP_SEED")) : 1;
  { fparts::Rand r(1); const std::uint64_t a = r.next(), b = r.next(); fparts::Rand q(2); const std::uint64_t c = q.next();
    ok(a == 0x0F315D52182F06A1ull && b == 0x2F0219FAAEBE5534ull && c == 0x9AF675EF8724F7BAull, "its own random numbers: " + std::to_string(a) + " " + std::to_string(b) + " " + std::to_string(c)); }
  std::map<std::string, int> kinds; int inSize = 0, boolNo = 0, sinks = 0, cones = 0;
  for (int k = 0; k < N; ++k) {
    const unsigned seed = (unsigned)(first + k); const std::string w = "seed " + std::to_string(seed); const fparts::Part p = fparts::makePart(seed), q = fparts::makePart(seed); const Solid& S = p.s;
    std::string why; ok(fastCheck(S, &why), w + ": sound: " + why); ok(asSolids(S).size() == 1, w + ": one solid");
    const double V = fastVolume(S); ok(q.s.f.size() == S.f.size() && fastVolume(q.s) == V, w + ": the same again: " + num(V) + " " + num(fastVolume(q.s)));
    inSize += S.f.size() >= 50 && S.f.size() <= 300;
    if (!ok(p.made.size() == S.f.size(), w + ": every face told")) continue;
    for (size_t f = 0; f < S.f.size(); ++f) { const int m = p.made[f]; if (m < 0) continue; if (!ok(m < (int)p.steps.size() && p.steps[(size_t)m].done, w + ": the step of a face is done")) continue; const fparts::Step& st = p.steps[(size_t)m];
      ok(std::find(st.faces.begin(), st.faces.end(), (int)f) != st.faces.end(), w + ": the step has its face"); }
    for (size_t i = 0; i < p.steps.size(); ++i) { const fparts::Step& st = p.steps[i]; if (!st.done) { ok(st.faces.empty(), w + ": a step left out has no faces"); continue; } ++kinds[st.kind];
      ok(std::fabs(st.after - st.before) > 0, w + ": " + st.kind + " changes the volume"); bool has[6] = {false, false, false, false, false, false}; for (int f : st.faces) has[(int)S.f[(size_t)f].s.kind < 6 ? (int)S.f[(size_t)f].s.kind : 5] = true;
      if (st.kind == "corner" && !st.faces.empty()) ok(has[Surf::Sphere], w + ": a corner of three roundings of one radius has a ball");
      if (st.kind == "foot" && !st.faces.empty()) ok(has[Surf::Torus] || has[Surf::Cylinder] || has[Surf::BSpline], w + ": a foot is a rounding");
      if ((st.kind == "hole" || st.kind == "blind" || st.kind == "split") && !st.faces.empty()) ok(has[Surf::Cylinder], w + ": a hole has a cylinder"); if (st.kind == "sink") { ++sinks; cones += has[Surf::Cone]; } }  // (a later step may take the cone off again)
    { bool same = false; const Solid R = fparts::replay(p, {}, &same); ok(same && R.f.size() == S.f.size() && std::fabs(fastVolume(R) - V) <= 1e-9 * V, w + ": made again: " + num(fastVolume(R)) + " " + num(V)); }
    // made again without a hole, a post or a rounding that stands alone: the referee of what heals
    int tried = 0; for (size_t i = 0; i < p.steps.size() && tried < 2; ++i) { const fparts::Step& st = p.steps[i]; if (!st.done || st.faces.empty() || !fparts::aloneOf(p, (int)i)) continue; if (tried == 0 ? st.kind != "hole" && st.kind != "sink" && st.kind != "split" && st.kind != "blind" : st.kind != "boss" && st.kind != "foot" && st.kind != "corner" && st.kind != "cap") continue; ++tried;
      bool same = false; const Solid R = fparts::replay(p, {(int)i}, &same); if (!same) continue; const double want = V - (st.after - st.before), is = fastVolume(R); ok(std::fabs(is - want) <= 1e-6 * V, w + ": without " + st.kind + " " + std::to_string(i) + ": " + num(is) + ", expected " + num(want));
      // (the two lie on one another nearly everywhere: where the Boolean refuses that, it is told, not held against the parts)
      double d = 0; try { d = fastVolume(fastBoolean(S, R, Op::Difference)) + fastVolume(fastBoolean(R, S, Op::Difference)); } catch (const FastError& x) { ++boolNo; continue; } ok(std::fabs(d - std::fabs(st.after - st.before)) <= 1e-6 * V, w + ": what differs is the step: " + num(d) + ", expected " + num(std::fabs(st.after - st.before))); } }
  ok(cones * 5 >= sinks * 4, "countersinks with a cone: " + std::to_string(cones) + " of " + std::to_string(sinks));
  ok(inSize >= (N * 7 + 9) / 10, "faces 50 to 300 in 7 of 10 parts: " + std::to_string(inSize) + " of " + std::to_string(N));
  if (N >= 10) for (const char* k : {"hole", "blind", "sink", "split", "boss", "rib", "slot", "upright", "rim", "foot", "cap", "round"}) ok(kinds[k] > 0, std::string("some ") + k);
  std::printf("the Boolean refused %d of the differences\n", boolNo); std::printf("tests_fast_parts: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
