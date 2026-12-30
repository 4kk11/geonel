// fb_wall_step [reps] — offsets, shells, cuts and chamfers by the fast engine. One job a line on stdin, tab between:
//   A.step  offset|shell  d in mm  [px py pz nx ny nz: the flat face left out, a point on its plane and its normal outwards]
//   A.step  cut  0  px py pz nx ny nz     cut by that plane: `front` (where the normal points) and `back`, the volumes of the two sides
//   A.step  chamfer  d  x y z x y z ...   the edges through those points (what goes on from them too), d along both faces
// and one JSON line each: ms, the operation alone; checked_ms: with fastCheck, the volume and the file written and read back. Medians of reps (3). Volumes in mm3. WALL_KEEP=<folder>: the answer to line n (from 0) (of a cut: both sides) written there as <n>.step (the time it takes is in checked_ms)
#include "fast/fb_entry.hpp"
#include "fast/fb_offset.hpp"
#include "fast/fb_cap.hpp"
#include "fast/fb_chamfer.hpp"
#include "fast/fb_split.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
using namespace fb;
static double now() { return 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }
static double mid(std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; }
int main(int argc, char** argv) {
  const int reps = argc > 1 ? std::max(1, std::atoi(argv[1])) : 3; std::string l; int line = -1;
  while (std::getline(std::cin, l)) { ++line;
    std::vector<std::string> w; { std::stringstream s(l); std::string x; while (std::getline(s, x, '\t')) w.push_back(x); } if (w.size() < 3) continue; double t0 = now();
    try {
      std::ifstream f(w[0], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); auto S = readStepFast(ss.str()); if (S.size() != 1) throw FastError("read", std::to_string(S.size()) + " solids"); if (!S[0].ok) throw FastError("read", S[0].why);
      const Solid& A = S[0].s; const double mm = 1e3 * A.unitInMetres, d = std::atof(w[2].c_str()) / mm; std::vector<int> open;
      if (w.size() > 3 && w[1] == "shell") { std::stringstream s(w[3]); P3 p, n; s >> p.x >> p.y >> p.z >> n.x >> n.y >> n.z; p = p * (1 / mm); const double z = 1e-4 * boxOf(A).size();
        for (size_t i = 0; i < A.f.size(); ++i) { const Face& F = A.f[i]; if (F.s.kind == Surf::Plane && dot(F.s.f.z, n) * (F.flip ? -1 : 1) > 1 - 1e-6 && std::fabs(dot(F.s.f.o - p, n)) < z) open.push_back((int)i); }
        if (open.size() != 1) throw FastError("open", std::to_string(open.size()) + " faces on that plane"); }
      std::vector<double> a, b; double V = 0; size_t faces = 0;
      if (w[1] == "cut") {
        std::stringstream s(w.at(3)); P3 p, n; s >> p.x >> p.y >> p.z >> n.x >> n.y >> n.z; p = p * (1 / mm); n = unit(n); const double L = 2 * boxOf(A).size() + 2 * dist(p, A.v.empty() ? p : A.v[0].p); Frame f = frameZ(p, n); f.o = f.at(-L, -L, 0); double side[2] = {0, 0}; size_t parts = 0;
        for (int i = 0; i < reps; ++i) { t0 = now(); const fvol::Memo memo; Curve::Seen::forget(); Options o; o.merge = 1; const std::vector<SplitPart> P = fastSplit(A, planeSheet(f, 2 * L, 2 * L), o); const double t1 = now(); side[0] = side[1] = 0; parts = P.size(); faces = 0;
          for (const SplitPart& q : P) { std::string why; if (!fastCheck(q.s, &why)) throw FastError("check", why); const double v = fastVolume(q.s); faces += q.s.f.size(); int k = q.side; if (!k) { double far = 0; for (const Edge& e : q.s.e) for (double t : {0.0, 0.3, 0.7}) { const double h = dot(e.c.eval(e.t0 + t * (e.t1 - e.t0)) - p, n); if (std::fabs(h) > std::fabs(far)) far = h; } k = far > 0 ? 1 : -1; }  // (not cut)
            side[k < 0] += v; double back = 0; Solid Q = q.s; if (!(Q.unitInMetres > 0)) { Q.unit = A.unit; Q.unitInMetres = A.unitInMetres; } for (const StepSolid& x : readStepFast(writeStepFast(Q))) { if (!x.ok) throw FastError("back", x.why); back += fastVolume(x.s) * std::pow(x.s.unitInMetres / A.unitInMetres, 3); } if (std::fabs(back - v) > 1e-5 * std::fabs(v)) throw FastError("back", "another volume when read back"); }
          a.push_back(t1 - t0); b.push_back(now() - t0); if (b.back() > 2000) break; }
        if (const char* k = std::getenv("WALL_KEEP")) { std::vector<Solid> Q; for (const SplitPart& q : fastSplit(A, planeSheet(f, 2 * L, 2 * L), [] { Options o; o.merge = 1; return o; }())) { Q.push_back(q.s); if (!(Q.back().unitInMetres > 0)) { Q.back().unit = A.unit; Q.back().unitInMetres = A.unitInMetres; } } std::ofstream(std::string(k) + "/" + std::to_string(line) + ".step", std::ios::binary) << writeStepFast(Q); }
        std::printf("{\"status\": \"solved\", \"va\": %.17g, \"front\": %.17g, \"back\": %.17g, \"parts\": %zu, \"faces\": %zu, \"ms\": %.4f, \"checked_ms\": %.4f}\n", fastVolume(A) * mm * mm * mm, side[0] * mm * mm * mm, side[1] * mm * mm * mm, parts, faces, mid(a), mid(b)); std::fflush(stdout); continue; }
      std::vector<ChamferPick> pick;
      if (w[1] == "chamfer") { std::stringstream s(w.at(3)); P3 p; const double size = boxOf(A).size(); while (s >> p.x >> p.y >> p.z) { const P3 q = p * (1 / mm); int best = -1; double far = 1e300;
          for (size_t e = 0; e < A.e.size(); ++e) { const Edge& E = A.e[e]; const double h = (E.t1 - E.t0) / 256; auto at = [&](double t) { return dist(E.c.eval(std::min(E.t1, std::max(E.t0, t))), q); }; double t = E.t0, m = 1e300; for (int k = 0; k <= 256; ++k) if (at(E.t0 + k * h) < m) m = at(t = E.t0 + k * h);
            for (double g = h; g > 1e-9 * h; g /= 2) for (double x : {t - g, t + g}) if (at(x) < m) m = at(t = x);
            if (m < far) far = m, best = (int)e; }
          if (!(far < 1e-5 * size)) throw FastError("pick", "no edge there"); bool had = false; for (const ChamferPick& x : pick) had = had || x.edge == best; if (!had) pick.push_back({best, d}); } }
      for (int i = 0; i < reps; ++i) { t0 = now(); const fvol::Memo memo; Curve::Seen::forget();  // (a face is measured once, as fastAnswer and the app have it; each time from nothing)
        Solid R = w[1] == "chamfer" ? fastChamfer(A, pick) : w[1] == "shell" ? shellSolid(A, d, open) : offsetSolid(A, d); const double t1 = now(); if (!(R.unitInMetres > 0)) { R.unit = A.unit; R.unitInMetres = A.unitInMetres; } std::string why;
        if (!fastCheck(R, &why)) throw FastError("check", why); V = fastVolume(R); faces = R.f.size();
        const std::string file = writeStepFast(R); if (const char* k = std::getenv("WALL_KEEP"); k && !i) std::ofstream(std::string(k) + "/" + std::to_string(line) + ".step", std::ios::binary) << file; double back = 0; for (const StepSolid& q : readStepFast(file)) { if (!q.ok) throw FastError("back", q.why); back += fastVolume(q.s) * std::pow(q.s.unitInMetres / A.unitInMetres, 3); }  // (the file may be in millimetres)
        if (std::fabs(back - V) > 1e-5 * std::fabs(V)) throw FastError("back", "another volume when read back");
        a.push_back(t1 - t0); b.push_back(now() - t0); if (b.back() > 2000) break; }
      std::printf("{\"status\": \"solved\", \"va\": %.17g, \"volume\": %.17g, \"faces\": %zu, \"ms\": %.4f, \"checked_ms\": %.4f}\n", fastVolume(A) * mm * mm * mm, V * mm * mm * mm, faces, mid(a), mid(b));
    } catch (const std::exception& x) { const FastError* z = dynamic_cast<const FastError*>(&x); std::printf("{\"status\": \"refused\", \"kind\": \"%s\", \"why\": \"%s\", \"ms\": %.4f}\n", z ? z->kind.c_str() : "error", esc(x.what()).c_str(), now() - t0); }
    std::fflush(stdout); }
}
