// make_operands - writes the operands of tools/compare as STEP files, by the writer of the fast engine. Lines on stdin, by tabs:
//   tool <src.step> <k> <tool> <out a> <out b> <number>...    a solid of a part and a tool of tools/fb/fb_tool_step.cpp
//   copy <src.step> <k> <out>                                 a solid of a part
//   prim <out> box x0 y0 z0 x1 y1 z1 | cyl x y z axis r h | sph x y z r       in millimetres
//   info <file.step>                                          the box that holds the solids, in metres
// One JSON line each: "ok", "box" (metres), "unit" (metres), or "why".
#define main fb_tool_step_main
#include "../fb/fb_tool_step.cpp"
#undef main  // (that main is never called: it ends without a return)
static std::string boxText(const Solid& S) { const Box b = fastBox(S); const double u = S.unitInMetres > 0 ? S.unitInMetres : 0.001; char t[400]; std::snprintf(t, sizeof t, "\"unit\": %.17g, \"box\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]", u, b.lo.x * u, b.lo.y * u, b.lo.z * u, b.hi.x * u, b.hi.y * u, b.hi.z * u); return t; }
static void put(const Solid& S, const std::string& p) { std::ofstream f(p, std::ios::binary); f << writeStepFast(S, {}); if (!f) throw FastError("output", "not written"); }
static Solid from(const std::string& p, int k) { std::ifstream f(p, std::ios::binary); if (!f) throw FastError("input", "no file"); std::stringstream ss; ss << f.rdbuf(); std::vector<StepSolid> S = readStepFast(ss.str()); if (k < 0 || k >= (int)S.size() || !S[(size_t)k].ok) throw FastError("input", "no such solid"); return S[(size_t)k].s; }
int main() {
  std::string l; while (std::getline(std::cin, l)) { std::vector<std::string> f; { std::string x; for (char c : l) { if (c == '\t') { f.push_back(x); x.clear(); } else if (c != '\r') x += c; } f.push_back(x); }
    auto n = [&](size_t i) { return std::strtod(f.at(i).c_str(), nullptr); };
    try { std::string r;
      if (f[0] == "tool") { const Solid A = from(f.at(1), std::atoi(f.at(2).c_str())); Solid B; double v; std::vector<double> q; for (size_t i = 6; i < f.size(); ++i) q.push_back(n(i)); if (!tool(f.at(3), q, A, B, v)) throw FastError("input", "no such tool"); put(A, f.at(4)); put(B, f.at(5)); r = boxText(A); }
      else if (f[0] == "copy") { const Solid A = from(f.at(1), std::atoi(f.at(2).c_str())); put(A, f.at(3)); r = boxText(A); }
      else if (f[0] == "prim") { Solid S; const std::string k = f.at(2); if (k == "box") S = makeBox(P3{n(3), n(4), n(5)}, P3{n(6), n(7), n(8)}); else if (k == "sph") { Frame m; m.o = {n(3), n(4), n(5)}; S = makeSphere(m, n(6)); }
        else if (k == "cyl") { const std::string a = f.at(6); S = makeCylinder(frameZ({n(3), n(4), n(5)}, a == "x" ? P3{1, 0, 0} : a == "y" ? P3{0, 1, 0} : P3{0, 0, 1}), n(7), n(8)); } else throw FastError("input", "no such shape"); S.unit = "millimetre"; S.unitInMetres = 0.001; put(S, f.at(1)); r = boxText(S); }
      else if (f[0] == "info") r = boxText(from(f.at(1), 0)); else throw FastError("input", "no such request");
      std::printf("{\"ok\": true, %s}\n", r.c_str());
    } catch (const std::exception& e) { std::printf("{\"ok\": false, \"why\": \"%s\"}\n", esc(e.what()).c_str()); } std::fflush(stdout); } }
