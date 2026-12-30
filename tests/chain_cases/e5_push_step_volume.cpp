// e5_push_step_volume.cpp — E5: pushFace(S, 11, -0.346..., Push::Extrude) gives a solid whose STEP reads back 2.4e-5 smaller in
// volume (relative). Per face: the part of the volume each face gives, measured from one point for both (the divergence theorem, fb_volume),
// before writing and after reading back; and a volume that is not the engine's: a fine triangle mesh (signed tetrahedra).
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o e5 tests/chain_cases/e5_push_step_volume.cpp -lpthread && EK_FB_THREADS=1 ./e5 chain
//   (./e5 tests/chain_cases/e5_push_88.step: the same input written and read back: there the two agree. ./e5 chain write: also writes
//   e5_readback.step, the pushed solid as written. ./e5 tests/chain_cases/e5_readback.step measure: fb_volume face by face against a mesh)
// Found by tools/fb/fb_chain 88 (step 7; the input written by CHAIN_DUMP). Exit 1 while the two volumes are more than 1e-5 apart.
#include "../tests_fast_chain.hpp"
#include <fstream>
#include <sstream>
using namespace fb;
static double meshVolume(const Solid& S, double turn, std::vector<double>* per = nullptr, P3 c = P3{0, 0, 0}) { MeshOptions o; o.turn = turn; o.most = 2000; const SolidMesh M = meshSolid(S, o); double v = 0;
  for (const FaceMesh& f : M.f) { double w = 0; for (size_t i = 0; i + 2 < f.tri.size(); i += 3) w += dot(f.p[(size_t)f.tri[i]] - c, cross(f.p[(size_t)f.tri[i + 1]] - c, f.p[(size_t)f.tri[i + 2]] - c)); if (per) per->push_back(w / 6); v += w; } return v / 6; }
int main(int argc, char** argv) {
  // the input: argv[1] a STEP file, or "chain": the solid of tools/fb/fb_chain 88 before step 7, made in memory (it has chain edges, which
  // the STEP file has not; only that one shows E5)
  Solid S; if (std::string(argv[1]) == "chain") { chain::Run Q(88); Q.quiet = true; (void)Q.g.I(26); Q.go(7); S = Q.S; }
  else { std::ifstream in(argv[1]); std::stringstream ss; ss << in.rdbuf(); S = readStepFast(ss.str()).at(0).s; }
  if (argc > 2 && std::string(argv[2]) == "measure") {  // only measure: fb_volume face by face against a mesh from the same point
    const Box b = fvol::edgeBox(S); const P3 c = (b.lo + b.hi) * 0.5; fvol::Ahead A(S, c, b.size()); std::vector<double> m; meshVolume(S, 0.01, &m, c); int bad = 0;
    for (size_t i = 0; i < S.f.size(); ++i) { const double x = A.at(i).vol3 / 3; if (std::fabs(x - m[i]) > 4e-5) { ++bad;  // (the mesh of a face is off by up to 2e-5 here: chords)
      std::printf("face %zu kind %d: fb_volume %.10g, mesh %.10g\n", i, (int)S.f[i].s.kind, x, m[i]); } }
    std::printf("volume %.10g, %d faces off by more than 4e-5\n", fastVolume(S), bad); return bad ? 1 : 0; }
  int chains = 0; for (const Edge& e : S.e) chains += e.c.kind == Curve::Chain; std::printf("input: v %.10g f %zu, %d chain edges\n", fastVolume(S), S.f.size(), chains);
  const Solid R = pushFace(S, 11, -0.34604547916526557, Push::Extrude);
  const std::string text = writeStepFast(R); if (argc > 2 && std::string(argv[2]) == "write") { std::ofstream o("e5_readback.step"); o << text; }
  const std::vector<StepSolid> back = readStepFast(text); const Solid& B = back.at(0).s;
  const Box b = fvol::edgeBox(R); const P3 c = (b.lo + b.hi) * 0.5; fvol::Ahead A(R, c, b.size()), C(B, c, b.size());
  std::printf("pushed: v %.10g f %zu e %zu; read back: v %.10g f %zu e %zu; off %.3g\n", fastVolume(R), R.f.size(), R.e.size(), fastVolume(B), B.f.size(), B.e.size(), (fastVolume(B) - fastVolume(R)) / fastVolume(R));
  std::vector<double> mr, mb; const double r1 = meshVolume(R, 0.01, &mr, c), b1 = meshVolume(B, 0.01, &mb, c), r2 = meshVolume(R, 0.02), b2 = meshVolume(B, 0.02);
  std::printf("a mesh of each: turn 0.02 %.10g  %.10g, turn 0.01 %.10g  %.10g, taken on to 0 (the error goes with turn^2) %.10g  %.10g\n", r2, b2, r1, b1, (4 * r1 - r2) / 3, (4 * b1 - b2) / 3);
  for (size_t i = 0; i < R.f.size() && i < B.f.size(); ++i) { const double x = A.at(i).vol3 / 3, y = C.at(i).vol3 / 3; const char* k[] = {"plane", "cylinder", "cone", "sphere", "torus", "bspline"};
    std::printf("face %2zu %-8s %-8s rings %zu/%zu halves %zu/%zu  %.10g  %.10g  diff %+.3g%s\n", i, k[(int)R.f[i].s.kind], k[(int)B.f[i].s.kind], R.f[i].rings.size(), B.f[i].rings.size(), R.f[i].rings.empty() ? 0 : R.f[i].rings[0].h.size(), B.f[i].rings.empty() ? 0 : B.f[i].rings[0].h.size(), x, y, y - x, std::fabs(y - x) > 1e-7 ? "  <--" : "");
    if (std::fabs(y - x) > 1e-7 && i < mr.size() && i < mb.size()) std::printf("        the mesh of the face (turn 0.01, from the same point): %.10g  %.10g\n", mr[i], mb[i]); }
  for (size_t i = 0; i < R.f.size() && i < B.f.size(); ++i) { if (!(std::fabs(A.at(i).vol3 - C.at(i).vol3) / 3 > 1e-7)) continue;
    for (int w = 0; w < 2; ++w) { const Solid& X = w ? B : R; std::printf("face %zu %s:\n", i, w ? "read back" : "pushed");
      for (const Half& h : X.f[i].rings[0].h) { const Edge& e = X.e[(size_t)h.e]; double off = 0; for (int k = 0; k <= 32; ++k) { const P3 p = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 32); const UV q = X.f[i].s.nearest(p); off = std::max(off, dist(X.f[i].s.eval(q.u, q.v), p)); }
        std::printf("  edge %d kind %d t %.6g..%.6g from (%.6g %.6g %.6g) to (%.6g %.6g %.6g), farthest from the face's surface %.3g\n", h.e, (int)e.c.kind, e.t0, e.t1, X.v[(size_t)e.v0].p.x, X.v[(size_t)e.v0].p.y, X.v[(size_t)e.v0].p.z, X.v[(size_t)e.v1].p.x, X.v[(size_t)e.v1].p.y, X.v[(size_t)e.v1].p.z, off); } } }
  return std::fabs(fastVolume(B) - fastVolume(R)) > 1e-5 * fastVolume(R) ? 1 : 0; }
