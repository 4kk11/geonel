// gallery_rhino.cpp - solids read from STEP files that Rhino 8 wrote (samples/rhino_made*), some with a further
// Boolean of the kernel on them, written to gallery/rhino/models.json for the browser viewer (gallery/rhino/index.html).
#include "geonel/exact/display.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/step_trimmed.hpp"
#include <cstdio>
#include <map>
#include <fstream>
#include <sstream>
using namespace geonel::exact;

static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::ofstream g_out; static bool g_first = true;
static void nums(const std::vector<double>& v, const char* fmt = "%.3f") {
  g_out << "[";
  char buf[32];
  for (size_t i = 0; i < v.size(); ++i) { std::snprintf(buf, sizeof buf, fmt, v[i]); double x = std::atof(buf); std::snprintf(buf, sizeof buf, "%g", x == 0 ? 0.0 : x); g_out << (i ? "," : "") << buf; }
  g_out << "]";
}
static void emit(const char* id, const char* title, const char* caption, const char* group, const MixedSolid& m, int perTurn = 24) {
  DisplayMesh d = tessellate(m, perTurn); MTopo t = analyze(m);
  size_t cyl = 0; for (auto& f : m.faces) cyl += !f.planar;
  std::vector<double> kind(d.curved.begin(), d.curved.end()), face(d.group.size() == d.face.size() ? d.group.begin() : d.face.begin(), d.group.size() == d.face.size() ? d.group.end() : d.face.end());
  g_out << (g_first ? "[\n" : ",\n") << "{\"id\":\"" << id << "\",\"title\":\"" << title << "\",\"caption\":\"" << caption << "\",\"group\":\"" << group << "\"";
  char buf[256];
  std::snprintf(buf, sizeof buf, ",\"faces\":%zu,\"cylFaces\":%zu,\"edges\":%zu,\"circles\":%zu,\"vertices\":%zu,\"shells\":%zu,\"genus\":%lld,\"volume\":%.6f,\"triangles\":%zu", t.F, cyl,
                t.E, t.closedCurves, t.V, t.S, t.genus, volume(m), d.pos.size() / 9);
  // (the triangles by numbers of their corners: a corner shared by six triangles is written once. The page puts them back.)
  std::map<std::array<long long, 6>, int> seen; std::vector<double> vp, vn, idx;
  for (size_t c = 0; c + 3 <= d.pos.size(); c += 3) {
    const std::array<long long, 6> key{llround(d.pos[c] * 1000), llround(d.pos[c + 1] * 1000), llround(d.pos[c + 2] * 1000), llround(d.nrm[c] * 100), llround(d.nrm[c + 1] * 100), llround(d.nrm[c + 2] * 100)};
    auto it = seen.find(key); if (it == seen.end()) { it = seen.emplace(key, (int)seen.size()).first; for (int k = 0; k < 3; ++k) { vp.push_back(d.pos[c + k]); vn.push_back(d.nrm[c + k]); } }
    idx.push_back(it->second);
  }
  g_out << buf << ",\"vp\":"; nums(vp); g_out << ",\"vn\":"; nums(vn, "%.2f"); g_out << ",\"idx\":"; nums(idx, "%.0f"); g_out << ",\"kind\":"; nums(kind); g_out << ",\"face\":"; nums(face); g_out << ",\"lines\":"; nums(d.lines); g_out << "}";
  g_first = false;
  std::printf("%-22s faces=%zu tris=%zu gaps=%zu closed=%d vol=%.6f meshVol=%.6f\n", id, t.F, d.pos.size() / 9, meshGaps(d), (int)t.closed, volume(m), meshVolume(d));
}

static MixedSolid readOne(const std::string& path, size_t which = 0) { std::ifstream f(path, std::ios::binary); std::stringstream ss; ss << f.rdbuf(); return solidsOfStep(ss.str(), 1e-6).at(which); }

int main(int argc, char** argv) {
  g_out.open(argc > 1 ? argv[1] : "gallery/rhino/models.json");
  const char* G1 = "Rhino が書いた立体を読む"; const char* G2 = "読んだ立体に、こちらでブーリアン";
  struct M { const char* id; const char* file; const char* title; const char* caption; };
  for (const M& m : {
      M{"loft-rounded-box", "samples/rhino_made5/loft_diff_rounded_box.step", "ロフト − 角を丸めた箱", "Rhino のブーリアンの結果。丸めた箱は、直線と 1/4 円の輪郭の押し出しとして 1 つの立体に組み直して読みます。体積は Rhino の値と 8 桁一致。"},
      M{"loft-five-tools", "samples/rhino_made5/loft_five_tools.step", "ロフトから工具 5 つ", "箱・円柱・球・横の円柱・箱を順に引いた Rhino の結果。元の立体 6 つと式に復元して読みます。"},
      M{"handle-drilled", "samples/rhino_made5/block_with_handle_drilled.step", "取っ手つきの箱に横穴", "箱に、曲線に沿ったパイプを足し、横から穴をあけた Rhino の結果。"},
      M{"three-freeform", "samples/rhino_made5/loft_or_ellipsoid_or_pipe.step", "自由曲面 3 つの和", "ロフト・楕円体・パイプを Rhino が足したもの。"},
      M{"under-wavy", "samples/rhino_made3/box_under_wavy.step", "波打つ曲面で切った箱", "箱を開いた自由曲面で切って閉じた Rhino の立体。開いた曲面は「曲面の下の立体」に直して読みます。"},
      M{"slanted-cyl", "samples/rhino_made4/loft_diff_slanted_cyl.step", "ロフト − 斜めの円柱", "座標軸に沿わない円柱で貫いた Rhino の結果。"}}) {
    try { emit(m.id, m.title, m.caption, G1, readOne(m.file)); } catch (const std::exception& e) { std::printf("%s: %s\n", m.id, e.what()); }
  }
  try {
    const MixedSolid T = readOne("samples/rhino_made3/box_under_wavy.step");
    emit("under-wavy-drilled", "波打つ箱に穴を貫く", "上の「波打つ曲面で切った箱」を読んだあと、こちらのカーネルで円柱を引いたもの。読んだ立体はそのまま次の演算に入ります。", G2,
         boolean(T, toMixed(CylinderSolid{Cylinder{V3(q(9), q(11), q(0)), V3(q(0), q(0), q(1)), q(16)}, q(-5), q(30)}), Op::Difference));
    const MixedSolid L = readOne("samples/rhino_made2/loft_diff_two.step");
    emit("loft-two-ball", "Rhino の結果から球を引く", "Rhino の（ロフト − 箱 − 円柱）を読み、こちらで球を引いたもの。元の立体は 4 つになります。", G2,
         boolean(L, toMixed(BallSolid{Sphere{V3(q(-6), q(2), q(20)), q(16)}}), Op::Difference));
  } catch (const std::exception& e) { std::printf("Boolean on a read solid: %s\n", e.what()); }
  g_out << "\n]\n";
  return 0;
}
