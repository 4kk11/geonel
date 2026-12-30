// flux_dump.hpp — a solid of the fast engine as bare numbers, for the judge of volumes that knows nothing of the engine (flux_judge.hpp). This is the only side of it that includes the engine.
//   fluxDump(S, "solid.txt"); const P3 c = fluxFrom(S);   then: flux_judge solid.txt <c.x> <c.y> <c.z> [side] [faces ...]     c: where the engine measures from, so that fvol::FaceMeasure::vol3 / 3 can be compared face by face
#pragma once
#include "geonel/core.hpp"
#include "geonel/volume.hpp"
#include <cstdio>
#include <string>
namespace geonel {
inline P3 fluxFrom(const Solid& S) { const Box b = fvol::edgeBox(S); return (b.lo + b.hi) * 0.5; }
inline bool fluxDump(const Solid& S, const std::string& path) {
  FILE* f = std::fopen(path.c_str(), "w"); if (!f) return false; auto D = [&](double x) { std::fprintf(f, "%.17g ", x); }; auto I = [&](long long x) { std::fprintf(f, "%lld ", x); }; auto P = [&](const P3& p) { D(p.x); D(p.y); D(p.z); }; auto Fr = [&](const Frame& q) { P(q.o); P(q.x); P(q.y); P(q.z); };
  auto V = [&](const std::vector<double>& v) { I((long long)v.size()); for (double x : v) D(x); }; auto Ps = [&](const std::vector<P3>& v) { I((long long)v.size()); for (const P3& x : v) P(x); }; auto Kn = [&](const Knots& k) { I(k.deg); V(k.t); }; auto Q = [&](const std::vector<UV>& v) { I((long long)v.size()); for (const UV& x : v) { D(x.u); D(x.v); } };
  auto Su = [&](const Surf& s) { I(s.kind); Fr(s.f); D(s.r); D(s.r2); Kn(s.ku); Kn(s.kv); Ps(s.cp); V(s.w); I(s.closedU); I(s.closedV); }; auto line = [&] { std::fprintf(f, "\n"); };
  D(S.tol); line(); I((long long)S.v.size()); line(); for (const Vertex& v : S.v) { P(v.p); D(v.tol); line(); }
  I((long long)S.e.size()); line(); for (const Edge& e : S.e) { I(e.v0); I(e.v1); D(e.t0); D(e.t1); D(e.tol); I(e.c.kind); Fr(e.c.f); D(e.c.r); D(e.c.r2); Kn(e.c.k); Ps(e.c.cp); V(e.c.w); Ps(e.c.pts); Su(e.c.sa); Su(e.c.sb); Q(e.c.qa); Q(e.c.qb); line(); }
  I((long long)S.f.size()); line(); for (const Face& g : S.f) { I(g.flip); Su(g.s); I((long long)g.rings.size()); for (const Ring& r : g.rings) { I(r.pole); I((long long)r.h.size()); for (const Half& h : r.h) { I(h.e); I(h.rev); } } line(); }
  return std::fclose(f) == 0; }
}  // namespace geonel
