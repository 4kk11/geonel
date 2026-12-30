// gallery_patch.cpp - examples of Booleans with faces on NURBS patches (M5: the connection to the generic engine),
// written to gallery/patch/models.json for the same browser viewer as the main gallery (gallery/patch/index.html).
#include "geonel/exact/display.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/patch_boolean.hpp"
#include <cstdio>
#include <map>
#include <fstream>
using namespace geonel::exact;

static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static MixedSolid boxQ(Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); }
static NurbsCurve circleIn(int plane, const Q& cx, const Q& cy, const Q& r) {  // plane 0: z = 0, centre (cx, cy); plane 1: y = 0, centre (cx, 0, cy)
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(plane ? v3(cx + r * q(X[i]), q(0), cy + r * q(Y[i])) : v3(cx + r * q(X[i]), cy + r * q(Y[i]), q(0))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static NurbsCurve closedCubicXY(const std::vector<std::pair<Q, Q>>& ring) {
  std::vector<V3> p; for (auto [x, y] : ring) p.push_back(v3(x, y, q(0))); p.push_back(p.front());
  const int n = (int)p.size(); std::vector<Q> k;
  for (int i = 0; i < 4; ++i) k.push_back(q(0));
  for (int i = 1; i <= n - 4; ++i) k.push_back(q(i));
  for (int i = 0; i < 4; ++i) k.push_back(q(n - 3));
  return NurbsCurve::make(3, k, p);
}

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

int main(int argc, char** argv) {
  g_out.open(argc > 1 ? argv[1] : "gallery/patch/models.json");
  const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));
  const char* G1 = "NURBS のトーラス（16 パッチ）"; const char* G2 = "自由な輪郭の押し出し";
  const MixedSolid T = toMixed(solidOfRevolution(circleIn(1, q(2), q(0), q(1, 2)), O, EZ));
  emit("torus-whole", "NURBS のトーラス", "円を軸のまわりに回した有理 2 次の曲面 16 枚。解析的なトーラスではなく、パッチの集まりとして持っています。", G1, T);
  emit("torus-minus-box", "トーラス − 箱", "箱で一部を切り取った残り。切り口は、パッチと平面の交線（式を持たない弧）で囲まれた平面の面です。", G1, boolean(T, boxQ(q(1, 3), q(1, 5), q(-1), q(3), q(3), q(1, 7)), Op::Difference));
  emit("torus-and-box", "トーラス ∩ 箱", "上の例で切り取った側。", G1, boolean(T, boxQ(q(1, 3), q(1, 5), q(-1), q(3), q(3), q(1, 7)), Op::Intersection));
  emit("torus-bar", "トーラス − 棒", "管を貫く角棒を引いた形。", G1, boolean(T, boxQ(q(1), q(-1, 2), q(-1, 4), q(3), q(1, 2), q(1, 4)), Op::Difference));
  { const MixedSolid r1 = boolean(T, boxQ(q(1, 3), q(-3), q(-1), q(3), q(3), q(1)), Op::Difference), r2 = boolean(r1, boxQ(q(-3), q(1, 5), q(-1), q(3), q(3), q(1)), Op::Intersection);
    emit("torus-chain", "結果をもう一度切る", "トーラスを 1 枚の平面で切った残りを、さらに別の箱で切った形（結果を次の演算に入れています）。", G1, boolean(r2, boxQ(q(-3), q(-3), q(-1, 8), q(3), q(3), q(1)), Op::Difference)); }
  const MixedSolid F = toMixed(extrusionSolid(closedCubicXY({{q(0), q(0)}, {q(4), q(-1)}, {q(5), q(3)}, {q(2), q(2)}, {q(1), q(5)}, {q(-2), q(3)}}), v3(q(1), q(0), q(2))));
  emit("free-whole", "自由な輪郭の押し出し", "3 次の B スプラインの輪郭を斜めに押し出した立体（パッチ 4 枚と蓋 2 枚）。", G2, F);
  emit("free-minus-box", "押し出し − 箱", "箱で角を切り取った形。", G2, boolean(F, boxQ(q(1), q(1), q(1, 2), q(6), q(6), q(3)), Op::Difference));
  emit("free-and-box", "押し出し ∩ 箱", "箱の中に残る部分。蓋（平面）と箱の面が同じ高さで重なる配置を含みます。", G2, boolean(F, boxQ(q(-1), q(0), q(0), q(3), q(4), q(1)), Op::Intersection));
  emit("free-plus-box", "押し出し ∪ 箱", "箱と一体にした形。", G2, boolean(F, boxQ(q(1), q(1), q(1, 2), q(6), q(6), q(3)), Op::Union));
  const char* G3 = "極のあるパッチ（回転体の球）";
  { std::vector<V3> hp; std::vector<Q> hw; const long long HX[5] = {0, 1, 1, 1, 0}, HZ[5] = {-1, -1, 0, 1, 1}, HW[5] = {1, 1, 2, 2, 4};
    for (int i = 0; i < 5; ++i) { hp.push_back(v3(q(3, 2) * q(HX[i]), q(0), q(3, 2) * q(HZ[i]))); hw.push_back(q(HW[i])); }
    const MixedSolid S = toMixed(solidOfRevolution(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), hp, hw), O, EZ));
    emit("sphere-whole", "NURBS の球", "半円を軸のまわりに回した 8 枚のパッチ。北極と南極では、パッチの 1 辺が 1 点につぶれています。", G3, S);
    emit("sphere-minus-box", "球 − 箱", "箱で角を切り取った残り。", G3, boolean(S, boxQ(q(1, 3), q(1, 5), q(1, 7), q(3), q(3), q(3)), Op::Difference));
    emit("sphere-column", "球 − 柱", "北極を通る角柱を引いた形（極が箱の中に入る配置）。", G3, boolean(S, boxQ(q(-1, 2), q(-1, 2), q(0), q(1, 2), q(1, 2), q(3)), Op::Difference));
    emit("sphere-octant", "球 ∩ 箱（8 分の 1）", "中心・両極・パッチの継ぎ目を通る 3 枚の平面で切った 8 分の 1。", G3, boolean(S, boxQ(q(0), q(0), q(0), q(3), q(3), q(3)), Op::Intersection)); }
  const char* G4 = "相手も曲面・NURBS どうし";
  { const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
    auto circle3 = [&](const V3& c, const V3& e1, const V3& e2, const Q& r) { const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16}; std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); } return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w); };
    const MixedSolid cz = toMixed(extrusionSolid(circle3(v3(q(1), q(-1), q(0)), EX, EY, q(2)), v3(q(0), q(0), q(3)))), cx = toMixed(extrusionSolid(circle3(v3(q(-4), q(1, 4), q(1)), v3(q(0), q(1), q(0)), EZ, q(3, 5)), v3(q(9), q(0), q(0))));
    emit("nn-diff", "NURBS の円柱 − NURBS の円柱", "どちらもパッチの集まり（解析的な円柱ではない）。横から貫く穴の縁は、2 枚のパッチの交線です。", G4, boolean(cz, cx, Op::Difference));
    emit("nn-and", "NURBS の円柱 ∩ NURBS の円柱", "2 本の共通部分。", G4, boolean(cz, cx, Op::Intersection));
    emit("nn-union", "NURBS の円柱 ∪ NURBS の円柱", "2 本を一体にした形。", G4, boolean(cz, cx, Op::Union));
    emit("torus-ball", "NURBS のトーラス − 球", "解析的な球（カーネル自身の球面）で NURBS のトーラスを削った形。", G4, boolean(T, toMixed(BallSolid{Sphere{v3(q(2), q(1, 3), q(1, 5)), q(1)}}), Op::Difference));
    emit("free-nurbs-cyl", "自由な輪郭の押し出し − NURBS の円柱", "3 次の輪郭を押し出した立体（パッチは 3 次）を、NURBS の円柱で貫いた形。穴の縁は 3 次のパッチと 2 次のパッチの交線です（2026-12-01 から数秒で出ます）。", G4, boolean(F, cx, Op::Difference));
    { const V3 c = v3(q(-1, 2), q(2), q(-3, 2)); std::vector<V3> hp; std::vector<Q> hw; const long long HX[5] = {0, 1, 1, 1, 0}, HZ[5] = {-1, -1, 0, 1, 1}, HW[5] = {1, 1, 2, 2, 4};
      for (int i = 0; i < 5; ++i) { hp.push_back(c + v3(q(3, 2) * q(HX[i]), q(0), q(3, 2) * q(HZ[i]))); hw.push_back(q(HW[i])); }
      const MixedSolid T1 = toMixed(solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ));
      emit("torus-nurbs-ball", "NURBS のトーラス ∪ NURBS の球", "どちらも回転で作ったパッチの集まり。球のパッチは逆写像を持たない（点からパラメータへの有理式が無い）ので遅かった配置です。", G4, boolean(T1, toMixed(solidOfRevolution(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), hp, hw), c, EZ)), Op::Union)); }
    { const MixedSolid r1 = boolean(cz, cx, Op::Difference);
      emit("nn-chain", "穴を開けてから箱で切り、球で削る", "NURBS どうしの差を、さらに箱で切り、球を引いた形（結果を続けて次の演算に入れています）。", G4, boolean(boolean(r1, boxQ(q(0), q(-4), q(1, 2), q(4), q(1), q(4)), Op::Intersection), toMixed(BallSolid{Sphere{v3(q(2), q(1, 3), q(2)), q(1)}}), Op::Difference)); }
    // patches of higher degree: boolean() takes the NURBS side's way through proved boxes (patch_boolean.hpp)
    { const char* G5 = "次数の高いパッチどうし（一般の自由曲面）";
      const MixedSolid vase = toMixed(solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ));
      const MixedSolid pipe = toMixed(extrusionSolid(circle3(v3(q(-4), q(1, 4), q(9, 5)), EY, EZ, q(3, 5)), v3(q(9), q(0), q(0))));
      const V3 c = v3(q(2), q(1, 3), q(9, 5)); std::vector<V3> hp; std::vector<Q> hw; const long long HX[5] = {0, 1, 1, 1, 0}, HZ[5] = {-1, -1, 0, 1, 1}, HW[5] = {1, 1, 2, 2, 4};
      for (int i = 0; i < 5; ++i) { hp.push_back(c + v3(q(HX[i]), q(0), q(HZ[i]))); hw.push_back(q(HW[i])); }
      const MixedSolid ball = toMixed(solidOfRevolution(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), hp, hw), c, EZ));
      emit("vase-whole", "壺（3 次の母線の回転体）", "3 次の曲線を軸のまわりに回した立体。パッチは 3 × 2 次で、陰関数に直す方法では現実的に解けない次数です。", G5, vase);
      emit("vase-minus-pipe", "壺 − NURBS の円柱", "壺を NURBS の円柱で貫いた形。交線を区間演算の証明つきの箱で追う道（NURBS 側の実装）を boolean() から呼んでいます。1 演算 約 3 秒。", G5, boolean(vase, pipe, Op::Difference), 24);
      emit("vase-plus-ball", "壺 ∪ NURBS の球", "壺に NURBS の球を足した形。", G5, boolean(vase, ball, Op::Union), 20);
      emit("vase-chain", "（壺 − NURBS の円柱）− NURBS の球", "上の結果から、円柱の穴にもかかる球をさらに引いた形。結果は「元の立体と式」を覚えていて、次の演算では 3 つの立体をまとめて解きます（3 つの曲面が出会う点も証明つきで求める）。約 4 秒。", G5, boolean(boolean(vase, pipe, Op::Difference), ball, Op::Difference), 20);
      { const MixedSolid cut = boolean(boolean(vase, pipe, Op::Difference), boxQ(q(1, 3), q(-4), q(7, 5), q(4), q(4), q(5)), Op::Difference);
        emit("vase-box", "（壺 − NURBS の円柱）− 箱", "箱の道の結果を、カーネルの箱（平面の立体）で切った形。箱は平らなパッチ 6 枚の立体に直して、3 つの立体をまとめて解きます。約 1 秒。", G5, cut, 20);
        emit("vase-mixed", "さらに球と円柱を引く", "上の形から、カーネル自身の球（解析曲面）と円柱を引いた形。半径が有理数の球・円柱・トーラスは NURBS の立体に直してオペランドにできます。5 つの立体をまとめて解いています。", G5,
             boolean(boolean(cut, toMixed(BallSolid{Sphere{v3(q(-21, 10), q(3, 10), q(11, 10)), q(1)}}), Op::Difference), toMixed(CylinderSolid{Cylinder{v3(q(-3, 5), q(-8, 5), q(0)), EZ, q(1, 4)}, q(-2), q(5)}), Op::Difference), 20); }
      emit("vase-and-ball", "壺 ∩ NURBS の球", "壺と球の共通部分。厳密な汎用エンジンで解析的な球を相手に解いた答え（1 演算 4〜7 分）と、体積が 10 桁一致します。", G5, boolean(vase, ball, Op::Intersection)); }
  }
  g_out << "\n]\n";
}
