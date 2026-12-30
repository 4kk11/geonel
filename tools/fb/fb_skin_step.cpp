// tools/fb/fb_skin_step.cpp - lofts, sweeps and single faces given a thickness by geonel, one job a line on stdin:   <exe> [repeats]
//   loft <straight|normal|straight-own> <path>;<path>;...       sweep <rail>;<section>        sweep2 - <rail>;<rail>;<section>        thicken <file.step> <d> <x y z>   (tabs between the words; the point is on the face; d below 0: inwards; mm)
//   holes: <that of the outside>|<that of a hole>|...: fastLoftHoled, fastSweepHoled (fb_holed.hpp); holes along another rail than the outside: made by themselves and taken off. joined: 1: put together, 0: taken off by Booleans. thicken: the points of several faces that hang together, one after the other
//   a path:  C ox oy oz nx ny nz xx xy xz r   a circle   |   x y z then  L x y z   A x y z  tx ty tz (through)   S x y z x y z x y z (a cubic: two poles and the end)
//   (the sections as they are given, like to like; -own: geonel may begin them elsewhere, as it does if nothing is said)
// SKIN_KEEP=<file>: the answer is written there (the last one, of several jobs).
// ms: the operation, the paths made too. checked_ms: with the check, the volume and the STEP file written and read back
// SKIN_STAGES=1: also `stages`, where the time of a loft or sweep with holes goes, ms: make (the outside and the holes, unchecked), cut (the holes put in, or the Booleans, unchecked), inner (what the checks of each of these
//   cost on top, as they are done unless told otherwise), check (fastCheck of the whole), volume, file (written, read back, its volume)
#include "fast/fb_entry.hpp"
#include "fast/fb_holed.hpp"
#include "fast/fb_offset.hpp"
#include "fast/fb_place.hpp"
#include "fast/fb_skin.hpp"
#include "fast/fb_wire.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
using namespace fb;
static double now() { return 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }
static double mid(std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; }
static std::vector<std::string> cutAt(const std::string& l, char c) { std::vector<std::string> w; std::stringstream s(l); std::string x; while (std::getline(s, x, c)) w.push_back(x); return w; }
static Path pathOf(const std::string& t) {
  std::stringstream s(t); std::string c; auto point = [&] { P3 p; if (!(s >> p.x >> p.y >> p.z)) throw FastError("job", "a path is cut short"); return p; }; s >> std::ws;
  if (s.peek() == 'C') { s >> c; Frame f; f.o = point(); f.z = unit(point()); f.x = unit(point()); f.y = cross(f.z, f.x); double r; s >> r; return circlePath(f, r); }
  Path r; P3 a = point(); while (s >> c) {
    if (c == "L") { const P3 b = point(); for (const Strand& x : linePath({a, b})) r.push_back(x); a = b; }
    else if (c == "A") { const P3 b = point(), m = point(), u = b - a, v = m - a, n = cross(u, v); const P3 o = a + (cross(n, u) * dot(v, v) - cross(n, v) * dot(u, u)) * (1 / (2 * dot(n, n)));  // the middle of the circle through the three
      Frame f; f.o = o; f.x = unit(a - o); f.z = unit(n) * -1; f.y = cross(f.z, f.x); const P3 q = f.local(b); double w = std::atan2(q.y, q.x); if (w <= 0) w += TWO_PI; for (const Strand& x : arcPath(f, dist(a, o), 0, w)) r.push_back(x); a = b; }
    else if (c == "S") { const P3 p = point(), q = point(), b = point(); for (const Strand& x : splinePath({a, p, q, b})) r.push_back(x); a = b; }
    else throw FastError("job", "no such piece"); }
  return r; }
int main(int argc, char** argv) {
  const int reps = argc > 1 ? std::max(1, std::atoi(argv[1])) : 3; std::string l;
  while (std::getline(std::cin, l)) { const std::vector<std::string> w = cutAt(l, '\t'); if (w.size() < 3) continue; double t0 = now();
    try {
      Solid sheet; double mm = 1, d = 0; std::vector<std::vector<std::string>> P;
      if (w[0] == "thicken") { std::ifstream f(w[1], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); auto S = readStepFast(ss.str()); if (S.size() != 1 || !S[0].ok) throw FastError("read", S.size() == 1 ? S[0].why : std::to_string(S.size()) + " solids");
        const Solid& A = S[0].s; mm = 1e3 * A.unitInMetres; d = std::atof(w[2].c_str()) / mm; std::stringstream s(w.at(3)); P3 p; std::vector<int> faces; while (s >> p.x >> p.y >> p.z) { p = p * (1 / mm); int best = -1; const double z = 1e-5 * boxOf(A).size(); double far = z;
        for (int i = 0; i < (int)A.f.size(); ++i) { const UV u = A.f[(size_t)i].s.nearest(p); const double h = dist(A.f[(size_t)i].s.eval(u.u, u.v), p); if (h < far && onFace(A, i, p)) far = h, best = i; }
        if (best < 0) throw FastError("pick", "no face there"); faces.push_back(best); } sheet = A; sheet.f.clear(); for (int f : faces) sheet.f.push_back(A.f[(size_t)f]); ftidy::compact(sheet); }
      else for (const std::string& g : cutAt(w[2], '|')) P.push_back(cutAt(g, ';'));
      bool oneRail = w[0] != "sweep2"; if (w[0] == "sweep") for (const auto& one : P) oneRail = oneRail && one.at(0) == P[0].at(0);
      const auto less = [](const Solid& A, const Solid& B, bool check) { Options o; o.merge = 0; o.check = check; return fastBoolean(A, B, Op::Difference, o); };
      const auto made = [&](const std::vector<std::string>& one, bool check) { std::vector<Path> q; for (const std::string& x : one) q.push_back(pathOf(x)); if (w[0] == "sweep2") { SweepOptions o; o.check = check; return fastSweep2(q.at(0), q.at(1), q.at(2), o); } if (w[0] == "sweep") { SweepOptions o; o.check = check; return fastSweep1(q.at(0), q.at(1), o); }
        LoftOptions o; o.check = check; o.style = w[1][0] == 's' ? LoftOptions::Straight : LoftOptions::Normal; o.asGiven = w[1].find("own") == std::string::npos; return fastLoft(q, o); };
      std::vector<double> a, b, st[5]; double V = 0; size_t faces = 0; HoledReport rep;
      for (int i = 0; i < reps; ++i) { t0 = now(); const fvol::Memo memo; Curve::Seen::forget(); Solid R;
        if (w[0] == "thicken") R = thicken(sheet, d);
        else if (P.size() == 1 || !oneRail) for (const auto& one : P) { Solid Q = made(one, true); if (R.f.empty()) R = std::move(Q); else R = less(R, Q, true); }
        else { std::vector<std::vector<Path>> q; for (const auto& one : P) { q.emplace_back(); for (const std::string& x : one) q.back().push_back(pathOf(x)); } const std::vector<Path> out = q[0]; q.erase(q.begin());
          if (w[0] == "sweep") { std::vector<Path> h; for (const auto& x : q) h.push_back(x.at(1)); R = fastSweepHoled(out.at(0), out.at(1), h, {}, &rep); } else { LoftOptions o; o.style = w[1][0] == 's' ? LoftOptions::Straight : LoftOptions::Normal; o.asGiven = w[1].find("own") == std::string::npos; R = fastLoftHoled(out, q, o, &rep); } }
        const double t1 = now(); if (!(R.unitInMetres > 0)) R.unitInMetres = 1e-3 * mm; std::string why; if (!fastCheck(R, &why)) throw FastError("check", why); V = std::fabs(fastVolume(R)); faces = R.f.size();
        const std::string file = writeStepFast(R); if (const char* k = std::getenv("SKIN_KEEP"); k && !i) std::ofstream(k, std::ios::binary) << file; double back = 0; for (const StepSolid& q : readStepFast(file)) { if (!q.ok) throw FastError("back", q.why); back += std::fabs(fastVolume(q.s)) * std::pow(q.s.unitInMetres / R.unitInMetres, 3); }
        if (std::fabs(back - V) > 1e-5 * V) throw FastError("back", "another volume when read back");
        a.push_back(t1 - t0); b.push_back(now() - t0); if (b.back() > 2000) break; }
      std::string more; if (std::getenv("SKIN_STAGES") && w[0] != "thicken") { for (int i = 0; i < reps; ++i) { const fvol::Memo memo; Curve::Seen::forget(); double c = now(); const auto lap = [&](int k) { const double t = now(); st[k].push_back(t - c); c = t; }; std::vector<Solid> Q; for (const auto& one : P) Q.push_back(made(one, false)); lap(0);
          Solid R = Q[0]; if (Q.size() > 1) { Solid T; std::string no; Q.erase(Q.begin()); if (rep.joined && fholed::joined(R, Q, T, no)) R = std::move(T); else for (const Solid& H : Q) R = less(R, H, false); } lap(1); if (!(R.unitInMetres > 0)) R.unitInMetres = 1e-3 * mm; std::string why; if (!fastCheck(R, &why)) throw FastError("check", why); lap(2); (void)fastVolume(R); lap(3); for (const StepSolid& q : readStepFast(writeStepFast(R))) (void)fastVolume(q.s); lap(4); }
        char x[200]; std::snprintf(x, sizeof x, ", \"stages\": {\"make\": %.4f, \"cut\": %.4f, \"inner\": %.4f, \"check\": %.4f, \"volume\": %.4f, \"file\": %.4f}", mid(st[0]), mid(st[1]), mid(a) - mid(st[0]) - mid(st[1]), mid(st[2]), mid(st[3]), mid(st[4])); more = x; }
      if (P.size() > 1) more += rep.joined ? ", \"joined\": 1" : ", \"joined\": 0";
      std::printf("{\"status\": \"solved\", \"volume\": %.17g, \"faces\": %zu, \"ms\": %.4f, \"checked_ms\": %.4f%s}\n", V * mm * mm * mm, faces, mid(a), mid(b), more.c_str());
    } catch (const std::exception& x) { const FastError* z = dynamic_cast<const FastError*>(&x); std::printf("{\"status\": \"refused\", \"kind\": \"%s\", \"why\": \"%s\", \"ms\": %.4f}\n", z ? z->kind.c_str() : "error", esc(x.what()).c_str(), now() - t0); }
    std::fflush(stdout); }
}
