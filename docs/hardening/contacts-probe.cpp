#include "fast/fb_make.hpp"
#include "fast/fb_boolean.hpp"
#include "fast/fb_volume.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_step_in.hpp"
using namespace fb;
static Frame at(double x, double y, double z) { Frame f; f.o = {x,y,z}; return f; }
static void go(const char* n, const Solid& a, const Solid& b, Op op, double want) { Options o; std::string why; std::printf("%s\n", n);
  for (int chk = 1; chk >= 0; --chk) { o.check = chk; try { Solid r = fastBoolean(a, b, op, o); const bool ok = fastCheck(r, &why); std::printf("  check %d: f %zu e %zu v %zu V %.10g want %.10g, %s %s\n", chk, r.f.size(), r.e.size(), r.v.size(), fastVolume(r), want, ok ? "sound" : "NOT", why.c_str());
      if (chk == 0 || ok) { try { auto t = writeStepFast(r); std::printf("  step %zu bytes\n", t.size()); } catch (const FastError& e) { std::printf("  step refused %s\n", e.what()); }
        try { Solid q = fastBoolean(r, makeBox({-50,-50,1},{50,50,2}), Op::Difference); std::printf("  next: V %.8g\n", fastVolume(q)); } catch (const FastError& e) { std::printf("  next refused %s %s\n", e.kind.c_str(), e.what()); } }
      if (ok) break; } catch (const FastError& e) { std::printf("  check %d refused %s: %s\n", chk, e.kind.c_str(), e.what()); } } }
int main() { const Solid b = makeBox({0,0,0},{20,20,20}); const double V = 8000;
  go("box - cylinder touching one wall from inside", b, makeCylinder(at(5,10,-1),5,22), Op::Difference, V - PI*25*20);
  go("box - cylinder touching two walls", b, makeCylinder(at(5,5,-1),5,22), Op::Difference, V - PI*25*20);
  go("cylinder - cylinder touching from inside", makeCylinder(at(0,0,0),10,20), makeCylinder(at(5,0,-1),5,22), Op::Difference, PI*75*20);
  go("cylinder - blind cylinder touching from inside", makeCylinder(at(0,0,0),10,20), makeCylinder(at(5,0,5),5,22), Op::Difference, PI*100*20-PI*25*15);
  go("box - ball touching a face", b, makeSphere(at(10,10,14),6), Op::Difference, V - 288*PI);
  go("box + ball on top", b, makeSphere(at(10,10,26),6), Op::Union, V + 288*PI);
  go("two boxes at an edge", b, makeBox({20,20,0},{30,30,20}), Op::Union, V + 2000);
  go("two boxes at a corner", b, makeBox({20,20,20},{30,30,30}), Op::Union, V + 1000); }
