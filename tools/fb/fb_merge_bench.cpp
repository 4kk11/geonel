// tools/fb/fb_merge_bench.cpp — how long mergeFaces (fb_tidy.hpp) takes on many faces: a torus of facets made a solid, without and with merging
// (Rhino: MeshToNURB, then MergeAllCoplanarFaces), and a hash of each solid made (two versions that merge the same give the same hashes).
//   g++ -std=c++17 -O2 -Iinclude/ek -o mbench tools/fb/fb_merge_bench.cpp -lpthread && ./mbench [how many of the 3 sizes]   (under a minute)
#include "fast/fb_make.hpp"
#include "fast/fb_prim.hpp"
#include "fast/fb_polymesh.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
using namespace fb;
static size_t hashOf(const Solid& S) { size_t h = S.f.size() * 31 + S.e.size() * 7 + S.v.size(); auto mix = [&](double x) { h = h * 1000003u ^ std::hash<double>()(x); };
  for (const Face& f : S.f) { mix(f.s.kind); mix(f.flip); mix(f.s.f.o.x); mix(f.s.f.o.y); mix(f.s.f.o.z); mix(f.s.f.z.x); for (const Ring& r : f.rings) { mix(r.pole); mix((double)r.h.size()); for (const Half& x : r.h) { mix(x.e); mix(x.rev); } } }
  for (const Edge& e : S.e) { mix(e.v0); mix(e.v1); mix(e.t0); mix(e.t1); mix(e.c.kind); mix(e.c.f.o.x); mix(e.c.f.o.y); } for (const Vertex& v : S.v) { mix(v.p.x); mix(v.p.y); mix(v.p.z); mix(v.tol); } return h; }
int main(int argc, char** argv){ const int most = argc > 1 ? std::atoi(argv[1]) : 3; int k = 0; for(double sag:{4e-3,1.2e-3,4e-4}){ if (k++ >= most) break; PolyOptions po; po.sag=sag; const PolyMesh M=meshOf(makeTorus(Frame(),2,0.7),po); for(bool m:{false,true}){ MeshSolidOptions o; o.merge=m; o.most=1000000; auto t=std::chrono::steady_clock::now(); Solid S=solidOfMesh(M,o); std::printf("sag %g merge %d faces %zu %.0f ms hash %016zx\n",sag,m,S.f.size(),std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t).count(), hashOf(S)); std::fflush(stdout); } }
  // a cone and a cylinder made of facets, merged (the cone groups)
  for (int n : {24, 96}) { PolyOptions po; po.sag = 2.0 / n; for (int c = 0; c < 2; ++c) { Frame f; const Solid P = c ? makeCone(f, 1.0, 0.3, 2.0) : makeCylinder(f, 1.0, 2.0); const PolyMesh M = meshOf(P, po); MeshSolidOptions o; o.merge = true; o.most = 1000000; auto t = std::chrono::steady_clock::now(); Solid S = solidOfMesh(M, o); std::printf("%s sag %g faces %zu %.0f ms hash %016zx\n", c ? "cone" : "cylinder", po.sag, S.f.size(), std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t).count(), hashOf(S)); } } }
