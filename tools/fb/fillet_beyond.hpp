// tools/fb/fillet_beyond.hpp — does the ball of a fillet touch a face that nobody asked for? (a groove or a step beside the edge: the ball rolls over it
// and rests on what lies behind; the shape is the ball's all the same, but edges that were not picked are cut too)
// Every blend is looked at in some places: the ball there, and the faces of A it touches within their borders. Faces beside the edges that were
// rounded, and what goes on from those smoothly, are the asked ones.
//   beyond   places where it touches another one; faces: which
#pragma once
#include "geonel/fillet.hpp"
#include <random>
#include <set>

namespace beyond {
using namespace geonel;
struct Seen { int places = 0, beyond = 0; std::set<int> faces; };
inline Seen look(const Solid& A, const Solid& R, const std::vector<char>& blend, const std::vector<int>& edges, double r, int each = 12) {
  Seen o; const std::vector<EdgeInfo> E = filletEdges(A); std::vector<char> asked(A.f.size(), 0); std::vector<Domain> D; std::vector<Box> B; for (size_t f = 0; f < A.f.size(); ++f) { D.push_back(faceDomain(A, (int)f)); B.push_back(faceBox(A, (int)f)); }
  for (int e : edges) asked[(size_t)E[(size_t)e].f0] = asked[(size_t)E[(size_t)e].f1] = 1;
  for (bool more = true; more;) { more = false; for (const EdgeInfo& e : E) if (e.kind == 0 && e.f0 >= 0 && e.f1 >= 0 && asked[(size_t)e.f0] != asked[(size_t)e.f1]) { asked[(size_t)e.f0] = asked[(size_t)e.f1] = 1; more = true; } }
  const double tol = 20 * std::max(A.tol, R.tol); std::mt19937 g(4711); std::uniform_real_distribution<double> U(0, 1);
  for (size_t k = 0; k < R.f.size(); ++k) { if (blend[k] != 1) continue; const Domain d = faceDomain(R, (int)k); const Face& F = R.f[k]; double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300; for (const auto& l : d.loops) for (const UV& w : l.q) { x0 = std::min(x0, w.u); x1 = std::max(x1, w.u); y0 = std::min(y0, w.v); y1 = std::max(y1, w.v); }
    int got = 0; for (int i = 0; i < 60 * each && got < each; ++i) { const UV u = d.uvOf(x0 + (x1 - x0) * U(g), y0 + (y1 - y0) * U(g)); const P3 p = F.s.eval(u.u, u.v); if (d.whereUV(u, p, R.tol) <= 0) continue; ++got; ++o.places; const P3 n = F.s.normal(u.u, u.v); std::set<int> best; size_t most = 0; bool bad = false;
      for (double sg : {-1.0, 1.0}) { const P3 c = p + n * (sg * r); std::set<int> on; bool known = false; for (size_t f = 0; f < A.f.size(); ++f) { Box w = B[f]; w.grow(1.01 * r + tol); if (c.x < w.lo.x || c.y < w.lo.y || c.z < w.lo.z || c.x > w.hi.x || c.y > w.hi.y || c.z > w.hi.z) continue;
          const UV q = A.f[f].s.nearest(c); const P3 y = A.f[f].s.eval(q.u, q.v); if (std::fabs(dist(y, c) - r) > tol || D[f].where(y, A.tol) < 0) continue; on.insert((int)f); known = known || asked[f]; }
        if (known && on.size() > most) { most = on.size(); best = on; } }  // (the side of the ball: the one that touches what was asked)
      for (int f : best) if (!asked[(size_t)f]) { bad = true; o.faces.insert(f); } o.beyond += bad; } }
  return o; }
}  // namespace beyond
