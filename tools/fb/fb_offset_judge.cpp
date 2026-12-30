// fb_offset_judge <seed> <d...>: offsetSolid on a fb_parts part judged without runsThroughItself: volume growth 4b - a against A d, distance of new-face points to the old faces (farFrom), winding number (fine triangles) of points either side of the old faces
#include "fast/fb_offset.hpp"
#include "fast/fb_moments.hpp"
#include "fast/fb_place.hpp"
#include "fb_parts.hpp"
#include <cstdio>
#include <cstdlib>
using namespace fb;
static double winding(const SolidMesh& M, const P3& p) { double w = 0; for (const FaceMesh& f : M.f) for (size_t i = 0; i + 2 < f.tri.size(); i += 3) { const P3 a = f.p[(size_t)f.tri[i]] - p, b = f.p[(size_t)f.tri[i + 1]] - p, c = f.p[(size_t)f.tri[i + 2]] - p; const double la = norm(a), lb = norm(b), lc = norm(c); w += 2 * std::atan2(dot(a, cross(b, c)), la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb); } return w / (4 * PI); }
int main(int argc, char** argv) {
  const fparts::Part P = fparts::makePart((unsigned)std::atoi(argv[1])); const Solid& S = P.s; const double size = boxOf(S).size(), V0 = fastVolume(S), A = areaMoments(S).m;
  for (int i = 2; i < argc; ++i) { const double d = std::atof(argv[i]); Solid R, H; try { R = offsetSolid(S, d); H = offsetSolid(S, 0.5 * d); } catch (const FastError& e) { std::printf("d %g: refused %s\n", d, e.what()); continue; }
    std::string w1, w2; CheckOptions one; one.one = true; const bool c1 = fastCheck(R, &w1), c2 = fastCheck(R, &w2, one); const double a = fastVolume(R) - V0, b = fastVolume(H) - V0;
    MeshOptions mo; mo.sag = 2e-6 * size; mo.turn = 0.08; mo.most = 256; const SolidMesh M = meshSolid(R, mo); const MeshReport mr = checkMesh(M);
    int pts = 0, on = 0, nearer = 0, farther = 0; double worst = 0; for (size_t f = 0; f < R.f.size(); ++f) for (const Spot& z : gridOn(R, (int)f, 7, 7)) { if (!z.on) continue; ++pts; const double g = farFrom(S, z.f.o), e = g - std::fabs(d); if (std::fabs(e) <= 1e-4 * std::fabs(d) + 1e-7 * size) ++on; else if (e < 0) { ++nearer; worst = std::max(worst, -e); if (-e > 1e-4) { double m = 1e300; for (const Edge& x : R.e) { double t; closestOnCurve(x.c, x.t0, x.t1, z.f.o, &t); m = std::min(m, t); } std::printf("  nearer by %.3g on face %zu (kind %d) at %g %g %g, %.3g from an edge of the answer\n", -e, f, (int)R.f[f].s.kind, z.f.o.x, z.f.o.y, z.f.o.z, m); } } else ++farther; }
    int tried = 0, rightIn = 0, wrong = 0; for (size_t f = 0; f < S.f.size(); ++f) for (const Spot& z : gridOn(S, (int)f, 5, 5)) { if (!z.on) continue; P3 n = S.f[f].s.normal(z.q.u, z.q.v); if (S.f[f].flip) n = n * -1.0; for (double k : {0.5, -0.5, 1.5}) { const P3 q = z.f.o + n * (k * d); const double g = farFrom(S, q); if (std::fabs(g - std::fabs(k * d)) > 1e-6 * size) continue; const bool want = k == 1.5 ? true : d > 0; if (k == 1.5 && d > 0) continue; if (k == -0.5 && d < 0) { /* inside the old, by half, deeper than the skin: inside */ } ++tried; const double wn = winding(M, q); const bool in = wn > 0.5; if (in == want) ++rightIn; else ++wrong; } }
    std::printf("d %g: %zu faces, check %d, check one %d, 4b-a %.6g against A d %.6g (%.2f%%), mesh volume %.8g fastVolume %.8g, new-face points %d: at |d| %d, nearer %d (most %.3g), farther %d (sharpened corners); points either side %d: right %d, wrong %d\n", d, R.f.size(), (int)c1, (int)c2, 4 * b - a, A * d, 100 * (4 * b - a - A * d) / std::fabs(A * d), mr.volume, fastVolume(R), pts, on, nearer, worst, farther, tried, rightIn, wrong); }
}
