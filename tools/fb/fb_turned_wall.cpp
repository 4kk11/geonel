// tools/fb/fb_turned_wall.cpp - an offset or a hollowing of one solid, turned and shifted many ways: the volume has to stay what it is, or the answer has to be a refusal (tools/fb/fb_turned_step.cpp does the same for two solids).   <exe> [turns = 24]
//   line in: name \t file \t shell|offset \t d (mm) \t open: a place on the face and its normal, or -      argument: how many turns (the first is none)      line out: json
#include "fast/fb_entry.hpp"
#include "fast/fb_offset.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
using namespace fb;
int main(int c, char** v) { const int N = c > 1 ? std::atoi(v[1]) : 24; std::string l; while (std::getline(std::cin, l)) { std::vector<std::string> w; { std::stringstream s(l); std::string x; while (std::getline(s, x, '\t')) w.push_back(x); } if (w.size() < 5) continue;
  std::printf("{\"name\": \"%s\", \"seen\": [", w[0].c_str()); try { std::ifstream f(w[1], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); auto S = readStepFast(ss.str()); if (S.size() != 1 || !S[0].ok) throw FastError("read", "not one good solid"); const Solid& A = S[0].s; const double mm = 1e3 * A.unitInMetres, d = std::atof(w[3].c_str()) / mm, size = boxOf(A).size(); std::vector<int> open;
    if (w[4] != "-") { std::stringstream s(w[4]); P3 p, n; s >> p.x >> p.y >> p.z >> n.x >> n.y >> n.z; p = p * (1 / mm); for (size_t i = 0; i < A.f.size(); ++i) { const Face& F = A.f[i]; if (F.s.kind == Surf::Plane && dot(F.s.f.z, n) * (F.flip ? -1 : 1) > 1 - 1e-6 && std::fabs(dot(F.s.f.o - p, n)) < 1e-4 * size) open.push_back((int)i); } if (open.size() != 1) throw FastError("open", "not one face on that plane"); }
    std::mt19937 g(7); auto u = [&] { return (double)g() / 4294967296.0 * 2 - 1; };  // (the same turns everywhere)
    for (int i = 0; i < N; ++i) { Solid T = A; if (i) { P3 z{u(), u(), u()}, x{u(), u(), u()}, o{u() * size, u() * size, u() * size}; if (i % 4 == 1) { const int k = (i / 4) % 6; const P3 a[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; z = a[k % 3] * (k > 2 ? -1 : 1); x = a[(k + 1) % 3]; }  /* (every fourth: only the axes changed) */ T = moved(A, frameZ(o, z, x)); }
      if (i) std::printf(", "); try { const Solid R = w[2] == "shell" ? shellSolid(T, d, open) : offsetSolid(T, d); std::string why; if (!fastCheck(R, &why)) throw FastError("check", why); std::printf("[%.12g, %zu, %zu]", fastVolume(R) * mm * mm * mm, R.f.size(), R.e.size()); } catch (const FastError& e) { std::string q = e.what(); for (char& k : q) if (k == '"' || k == '\\') k = ' '; std::printf("\"%s\"", q.c_str()); } }
  } catch (const std::exception& e) { std::printf("\"READ %s\"", e.what()); } std::printf("]}\n"); std::fflush(stdout); } }
