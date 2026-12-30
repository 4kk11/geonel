// fb_feature_parts.cpp - withoutFeature (include/ek/fast/fb_feature.hpp) on parts made from a seed (tools/fb/fb_parts.hpp): which of its ways solves it.
//   fb_feature_parts <first seed> <last seed> [every]     every: of the curved faces of a part, every 5th is asked
// A line for each face: seed face kind l w (faces of the net of one radius, and with what goes on in it whatever its radius); then the ways in the order of withoutFeature up to the first
// that is solved (net; band: the net of one radius, what else hangs on it made again; wide; one: the face alone): milliseconds and why it is refused, or how many faces go and the volume; for all but net also `off`, and the volume held against that
// of the part made without the steps whose faces went (replay; -: only some faces of a step went, or a later step touches them).
// For band, which makes the later roundings again as replay does, a later step may touch them.
// (lost: the part made again is itself not where it was far from what went: a later step names one edge and what goes on smoothly from it, and without the rounding it ran along
// it stops at the corner. It tells nothing then.)
// off: places on the faces that stay are on the answer, and places on the answer are on the solid, but for those within three radii of what went.
#include "fast/fb_feature.hpp"
#include "fast/fb_offset.hpp"
#include "fast/fb_place.hpp"
#include "fb_parts.hpp"
#include <chrono>
using namespace fb;
static double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static int off(const Solid& S, const Solid& R, const std::vector<int>& gone) {
  const double e = 1e-6 * boxOf(S).size(); std::set<int> g(gone.begin(), gone.end()); Solid B = S; B.f.clear(); double far = 0; for (int f : gone) { const Surf& s = S.f[(size_t)f].s; B.f.push_back(S.f[(size_t)f]); far = std::max(far, 3 * (s.kind == Surf::Torus ? s.r2 : s.kind == Surf::BSpline ? 0.0 : s.r)); } ftidy::compact(B);
  int n = 0; auto count = [&](const Solid& X, int f, const Solid& Y) { for (const Spot& z : gridOn(X, f, 5, 5)) if (z.on && farFrom(Y, z.f.o) > e && farFrom(B, z.f.o) > far) ++n; };
  for (size_t f = 0; f < S.f.size(); ++f) if (!g.count((int)f)) count(S, (int)f, R); for (size_t f = 0; f < R.f.size(); ++f) count(R, (int)f, S); return n; }
int main(int argc, char** argv) {
  if (argc < 3) return 2; const int every = argc > 3 ? std::atoi(argv[3]) : 5;
  for (int seed = std::atoi(argv[1]); seed <= std::atoi(argv[2]); ++seed) { const fparts::Part P = fparts::makePart((unsigned)seed); const Solid& S = P.s; int k = 0; std::map<std::set<int>, double> again;
    for (size_t f = 0; f < S.f.size(); ++f) { if (S.f[f].s.kind == Surf::Plane || k++ % every) continue;
      const std::vector<int> l = featureAt(S, (int)f), w = featureAt(S, (int)f, true); bool hole = false; try { hole = holeAt(S, (int)f).faces == l; } catch (const FastError&) {}
      std::printf("%d %zu %s l%zu w%zu", seed, f, hole ? "hole" : "row", l.size(), w.size());
      // what withoutFeature does, way by way: the next one only where the one before is refused
      bool got = false; auto way = [&](const char* name, const std::vector<int>& x, bool judge, bool band = false) { if (got) return; const double t0 = now(); Solid R; std::vector<int> went; try { R = ffeat::leftOut(S, (int)f, band ? w : x, &went); if (band) { if (went.size() != w.size()) throw FastError("redo", "flat faces go with the net"); R = ffeat::bandOnly(S, x, w, R); ffeat::sound(S, R); went = x; } } catch (const FastError& e) { std::printf(" | %s no %.0f %s: %s", name, now() - t0, e.kind.c_str(), e.what()); return; }
        const double t = now() - t0, v = fastVolume(R); got = true; std::printf(" | %s ok %.0f %zu %.10g", name, t, went.size(), v); if (!judge) return; std::printf(" off %d", off(S, R, went));
        std::set<int> st; bool whole = true; for (int g : went) if (P.made[(size_t)g] < 0) whole = false; else st.insert(P.made[(size_t)g]); size_t n = 0; for (int s : st) { n += P.steps[(size_t)s].faces.size(); whole = whole && (band || fparts::aloneOf(P, s)); }
        if (!whole || n != went.size()) { std::printf(" replay -"); return; } if (!again.count(st)) { bool same = false; const Solid Q = fparts::replay(P, st, &same); again[st] = !same ? -1 : off(S, Q, went) ? -2 : fastVolume(Q); } const double q = again[st]; std::printf(" replay %s %.10g", q == -1 ? "refused" : q == -2 ? "lost" : std::fabs(q - v) <= 1e-6 * q ? "same" : "other", q); };
      way("net", l, false); if (w.size() > l.size()) { way("band", l, true, true); way("wide", w, true); } if (l.size() > 1) way("one", {(int)f}, true); std::puts(""); std::fflush(stdout); } }
}
