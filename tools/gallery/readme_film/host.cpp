// the window of the app (bindings/cad/geonel_app.cpp) as a program of this machine: questions on stdin, answers on stdout. Frames: 4 bytes length, then the bytes
#include "../../../bindings/cad/geonel_app.cpp"
#include <cstdio>
static bool rd(void* p, size_t n) { return std::fread(p, 1, n, stdin) == n; }
static void wr(const void* p, size_t n) { unsigned k = (unsigned)n; std::fwrite(&k, 4, 1, stdout); if (n) std::fwrite(p, 1, n, stdout); }
int main() { double h[4]; std::vector<double> d;  // what (0 run, 1 mesh, 2 drop), op or id, out, how many numbers
  while (rd(h, sizeof h)) { d.resize((size_t)h[3]); if (h[3] > 0 && !rd(d.data(), 8 * d.size())) break; if (h[0] == 2) { for (double x : d) geonel_drop((int)x); g_json = "{\"ok\":true}"; } else if (h[0] == 1) geonel_mesh((int)h[1]); else geonel_run((int)h[1], (int)h[2], d.data(), (int)d.size());
    wr(g_json.data(), g_json.size()); if (h[0] == 1) { wr(g_p.data(), 4 * g_p.size()); wr(g_n.data(), 4 * g_n.size()); wr(g_t.data(), 4 * g_t.size()); wr(g_tf.data(), 4 * g_tf.size()); wr(g_o.data(), g_o.size()); wr(g_l.data(), 4 * g_l.size()); wr(g_le.data(), 4 * g_le.size()); wr(g_v.data(), 4 * g_v.size()); } std::fflush(stdout); } }
