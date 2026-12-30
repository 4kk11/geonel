// fb_rhino_meshes.cpp - meshes of the fast engine as Python data, for RhinoCommon to look at (tools/rhino/compare_meshes.py): name -> corners, faces, our volume and area.
//   clang++ -std=c++17 -O2 -Iinclude/ek -o build/rhino_meshes tools/fb/fb_rhino_meshes.cpp && build/rhino_meshes > build/rhino_meshes.py
#include "fast/fb_boolean.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_polymesh.hpp"
#include <cstdio>
using namespace fb;
int main() {
  const Frame W; PolyOptions o; o.turn = 0.5; o.sag = 0.06; std::printf("M={}\n"); auto put = [&](const char* n, const Solid& S, bool quads) { o.quads = quads; const PolyMesh M = readStl(writeStl(meshOf(S, o))), Q = quads ? meshOf(S, o) : M; const PolyLook L = lookedAt(Q); std::printf("M['%s']=([", n); for (const P3& p : Q.v) std::printf("(%.9g,%.9g,%.9g),", p.x, p.y, p.z); std::printf("],["); for (const auto& f : Q.f) if (f[3] < 0) std::printf("(%d,%d,%d),", f[0], f[1], f[2]); else std::printf("(%d,%d,%d,%d),", f[0], f[1], f[2], f[3]); std::printf("],%.12g,%.12g)\n", L.volume, L.area); };
  const Solid box = makeBox(W, 4, 3, 2), hole = fastBoolean(box, makeCylinder({{2, 1.5, -1}, W.x, W.y, W.z}, .8, 5), Op::Difference), bitten = fastBoolean(makeSphere(W, 2), makeBox({{0, 0, 0}, W.x, W.y, W.z}, 3, 3, 3), Op::Difference); put("box with a hole, STL", hole, false); put("box with a hole, quads", hole, true); put("a ring, STL", makeTorus(W, 4, 1), false); put("a ball bitten, STL", bitten, false); put("a cone, quads", makeCone(W, 2, 0, 3), true);
}
