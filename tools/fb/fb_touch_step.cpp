// tools/fb/fb_touch_step.cpp - two solids by the entrance the app has (fastAnswer), as it is and with contacts asked for:   <exe> [repeats]
//   a job a line on stdin: <a.step> TAB <b.step> TAB <union|intersection|difference> TAB <the result.step, or -> ; a line of JSON each
// ms: the whole entrance (read, operation, file written and read back, all checks), in the middle of the repeats
#include "fast/fb_entry.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
using namespace fb;
static double now() { return 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }
static std::string load(const std::string& p) { std::ifstream f(p, std::ios::binary); std::stringstream s; s << f.rdbuf(); return s.str(); }
int main(int argc, char** argv) {
  const int reps = argc > 1 ? std::max(1, std::atoi(argv[1])) : 3; std::string l;
  while (std::getline(std::cin, l)) { std::vector<std::string> w; { std::stringstream s(l); std::string x; while (std::getline(s, x, '\t')) w.push_back(x); } if (w.size() < 4) continue;
    const std::string a = load(w[0]), b = load(w[1]); const Op op = w[2] == "union" ? Op::Union : w[2] == "difference" ? Op::Difference : Op::Intersection; std::printf("{");
    for (int asked = 0; asked < 2; ++asked) { FastLimits L; L.contacts = asked != 0; FastAnswer r; std::vector<double> t; for (int i = 0; i < reps; ++i) { const double t0 = now(); r = fastAnswer(a, b, 0, 0, op, false, L); t.push_back(now() - t0); } std::sort(t.begin(), t.end());
      std::printf("%s\"%s\": {\"ok\": %s, \"kind\": \"%s\", \"why\": \"%s\", \"volume\": %.17g, \"faces\": %zu, \"untold\": %s, \"ms\": %.4f, \"contacts\": [", asked ? ", " : "", asked ? "asked" : "plain", r.ok ? "true" : "false", esc(r.kind).c_str(), esc(r.why).c_str(), r.volume * std::pow(r.unitInMetres, 3), r.faces, r.untold ? "true" : "false", t[t.size() / 2]);
      for (size_t i = 0; i < r.contacts.size(); ++i) { const Contact& c = r.contacts[i]; const P3 p = c.line ? c.c.eval(0.5 * (c.t0 + c.t1)) : c.p; const double u = r.unitInMetres; std::printf("%s[\"%s\", %.9g, %.9g, %.9g]", i ? ", " : "", c.line ? "line" : "point", p.x * u, p.y * u, p.z * u); }
      std::printf("]}"); if (asked && r.ok && w[3] != "-") std::ofstream(w[3], std::ios::binary) << r.text; }
    std::printf("}\n"); std::fflush(stdout); }
}
