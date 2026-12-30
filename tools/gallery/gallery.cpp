// gallery.cpp — computes a set of showcase Booleans and writes gallery/models.json
// (one model per line) for the browser viewer in gallery/index.html.
#include "geonel/exact/display.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/step.hpp"
#include <cstdio>
#include <fstream>
using namespace geonel::exact;

static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static Solid box(long long x0, long long y0, long long z0, long long x1, long long y1, long long z1) { return makeBox(q(x0), q(y0), q(z0), q(x1), q(y1), q(z1)); }
static CylinderSolid zcyl(Q cx, Q cy, Q r2, Q h0, Q h1) { return CylinderSolid{Cylinder{V3(cx, cy, q(0)), V3(q(0), q(0), q(1)), r2}, h0, h1}; }

static std::ofstream g_out; static bool g_first = true;
static void nums(const std::vector<double>& v, const char* fmt = "%.3f") {  // (normals go out with two decimals: the file has a size limit where it is published)
  g_out << "[";
  char buf[32];
  for (size_t i = 0; i < v.size(); ++i) { std::snprintf(buf, sizeof buf, fmt, v[i]); double x = std::atof(buf); std::snprintf(buf, sizeof buf, "%g", x == 0 ? 0.0 : x); g_out << (i ? "," : "") << buf; }
  g_out << "]";
}
static void emit(const char* id, const char* title, const char* caption, const char* group, const MixedSolid& m, int perTurn = 0) {
  DisplayMesh d = tessellate(m, perTurn ? perTurn : !m.tori.empty() ? 24 : m.sphs.empty() ? 72 : 40); MTopo t = analyze(m);
  size_t cyl = 0; for (auto& f : m.faces) cyl += !f.planar;
  std::vector<double> kind(d.curved.begin(), d.curved.end()), face(d.group.size() == d.face.size() ? d.group.begin() : d.face.begin(), d.group.size() == d.face.size() ? d.group.end() : d.face.end());
  g_out << (g_first ? "[\n" : ",\n") << "{\"id\":\"" << id << "\",\"title\":\"" << title << "\",\"caption\":\"" << caption << "\",\"group\":\"" << group << "\"";
  char buf[256];
  std::snprintf(buf, sizeof buf, ",\"faces\":%zu,\"cylFaces\":%zu,\"edges\":%zu,\"circles\":%zu,\"vertices\":%zu,\"shells\":%zu,\"genus\":%lld,\"volume\":%.6f,\"triangles\":%zu", t.F, cyl,
                t.E, t.closedCurves, t.V, t.S, t.genus, volume(m), d.pos.size() / 9);
  g_out << buf << ",\"pos\":"; nums(d.pos); g_out << ",\"nrm\":"; nums(d.nrm, "%.2f"); g_out << ",\"kind\":"; nums(kind); g_out << ",\"face\":"; nums(face); g_out << ",\"lines\":"; nums(d.lines); g_out << "}";
  g_first = false;
  std::printf("%-22s faces=%zu tris=%zu gaps=%zu vol=%.6f meshVol=%.6f\n", id, t.F, d.pos.size() / 9, meshGaps(d), volume(m), meshVolume(d));
}

int main(int argc, char** argv) {
  g_out.open(argc > 1 ? argv[1] : "gallery/models.json");
  Solid A = box(-2, -2, -2, 2, 2, 2);
  CylinderSolid B = zcyl(q(0), q(0), q(1), q(-3), q(3));
  MixedSolid D = boolean(A, B, Op::Difference);
  emit("through-hole", "貫通穴", "箱から円柱を引いた形。穴の内側が円柱面、上下の面に円の穴が開きます。", "基本", D);
  emit("blind-pocket", "止まり穴", "円柱の底が箱の中で止まる場合。底は円柱の蓋の面です。", "基本", boolean(A, zcyl(q(0), q(0), q(1), q(0), q(3)), Op::Difference));
  emit("union-stubs", "和（上下に突き出す）", "箱と円柱の和。箱を貫いた円柱が上下に突き出します。", "基本", boolean(A, B, Op::Union));
  emit("slanted-hole", "斜めの貫通穴", "軸が (1,2,3) 方向の円柱で開けた穴。面との交線はすべて楕円です。", "基本",
       boolean(A, CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), V3(q(1), q(2), q(3)), q(1)}, q(-3), q(3)}, Op::Difference));
  emit("rounded-block", "積（角が丸い箱）", "箱より少し細い円柱との積。四隅だけが円柱面になります。", "基本", boolean(A, zcyl(q(0), q(0), q(6), q(-1), q(1)), Op::Intersection));
  emit("side-notch", "側面の半円溝", "円柱の軸がちょうど箱の側面の上にある配置。側面と円柱面が2本の母線で交わります。", "面一・接触", boolean(A, zcyl(q(2), q(1, 3), q(1), q(-1), q(3)), Op::Difference));
  emit("flush-pocket", "口が面一のポケット", "円柱の蓋が箱の底面とぴったり同じ平面にある配置。既存のカーネルが苦手とする重なりです。", "面一・接触", boolean(A, zcyl(q(0), q(0), q(1), q(-2), q(0)), Op::Difference));
  emit("tangent-hole", "面に接する穴", "穴が箱の側面にちょうど内側から接する配置。接線は辺として残らず、側面は1枚のままです。", "面一・接触", boolean(A, zcyl(q(1), q(0), q(1), q(-3), q(3)), Op::Difference));
  emit("inscribed", "内接する円柱を引く", "円柱が4つの側面すべてに接し、蓋も面一。四隅の柱だけが残ります。", "面一・接触", boolean(A, zcyl(q(0), q(0), q(4), q(-2), q(2)), Op::Difference));
  emit("edge-quarter", "辺の上の円柱", "円柱の軸が箱の縦の辺と一致する配置。4分の1だけが削られます。", "面一・接触", boolean(A, zcyl(q(2), q(2), q(1), q(-3), q(3)), Op::Difference));
  emit("chain-half", "穴あきの箱を切る", "貫通穴を開けた結果を、もう一度別の箱で切ったもの。結果を次の演算に入力しています。", "連鎖", boolean(D, box(0, -3, -3, 3, 3, 3), Op::Intersection));
  emit("chain-plug", "穴に栓を半分戻す", "貫通穴に、下半分だけ円柱を戻したもの。止まり穴と同じ形になります。", "連鎖", boolean(D, zcyl(q(0), q(0), q(1), q(-2), q(0)), Op::Union));
  emit("chain-long long-plug", "下に突き出す栓", "貫通穴に、下へはみ出す長さの栓を入れたもの。", "連鎖", boolean(D, zcyl(q(0), q(0), q(1), q(-4), q(1)), Op::Union));
  {
    MixedSolid rod = toMixed(B);
    MixedSolid slotted = boolean(rod, box(-3, 0, -1, 3, 3, 1), Op::Difference);
    emit("chain-slotted-rod", "半分えぐった棒", "円柱の中ほどを箱で半分だけ削ったもの。", "連鎖", slotted);
    emit("chain-keyhole", "えぐった棒でくり抜く", "上の棒で箱をくり抜いた結果。穴の途中に半円の棚が残ります。3段の連鎖です。", "連鎖", boolean(A, slotted, Op::Difference));
  }
  {
    std::vector<std::pair<Q, Q>> outer = {{q(-3), q(-3)}, {q(3), q(-3)}, {q(3), q(3)}, {q(-3), q(3)}};
    std::vector<std::pair<Q, Q>> hole = {{q(-1, 2), q(-1, 2)}, {q(-1, 2), q(1, 2)}, {q(1, 2), q(1, 2)}, {q(1, 2), q(-1, 2)}};
    emit("ring", "四角い穴の開いた円盤", "四角い穴のある板と、太い円柱の積。", "基本", boolean(makePrism({outer, hole}, q(-1), q(1)), zcyl(q(0), q(0), q(4), q(-2), q(2)), Op::Intersection));
  }
  {  // several cylinders with parallel axes (M4, first step)
    const char* G = "複数の円柱";
    auto drill = [](const MixedSolid& a, const CylinderSolid& b) { return boolean(a, b, Op::Difference); };
    MixedSolid P = toMixed(box(-4, -2, -1, 4, 2, 1));
    emit("multi-two-holes", "太さの違う2本の穴", "1枚の板に、半径の違う穴を2本。円柱が2本あっても、それぞれの面は厳密な円柱面のままです。", G,
         drill(drill(P, zcyl(q(-2), q(0), q(1), q(-2), q(2))), zcyl(q(2), q(0), q(1, 4), q(-2), q(2))));
    emit("multi-overlap", "重なる2つの穴", "2本の円柱が互いに食い込む配置。円柱どうしの交線（2本の直線）は座標に平方根が入りますが、厳密に扱っています。", G,
         drill(drill(P, zcyl(q(-1, 2), q(0), q(1), q(-2), q(2))), zcyl(q(1, 2), q(0), q(1), q(-2), q(2))));
    emit("multi-counterbore", "ざぐり穴", "細い貫通穴と、同じ軸の太い止まり穴。ボルトの頭を沈めるための形です。", G,
         drill(drill(P, zcyl(q(0), q(0), q(1, 4), q(-2), q(2))), zcyl(q(0), q(0), q(1), q(0), q(2))));
    {
      MixedSolid slot = boolean(boolean(toMixed(zcyl(q(-3, 2), q(0), q(1), q(-2), q(2))), zcyl(q(3, 2), q(0), q(1), q(-2), q(2)), Op::Union), makeBox(q(-3, 2), q(-1), q(-2), q(3, 2), q(1), q(2)), Op::Union);
      emit("multi-slot", "長穴", "2本の円柱と、その間をつなぐ箱を引いた形。箱の側面は両方の円柱にちょうど接しています（接する面は継ぎ目なしでつながります）。", G, boolean(P, slot, Op::Difference));
    }
    {
      MixedSolid F = toMixed(zcyl(q(0), q(0), q(16), q(0), q(1)));
      F = boolean(F, zcyl(q(0), q(0), q(4), q(0), q(2)), Op::Union);          // hub
      F = drill(F, zcyl(q(0), q(0), q(1), q(-1), q(3)));                      // bore
      for (int i = 0; i < 4; ++i) F = drill(F, zcyl(q(i == 0 ? 3 : i == 1 ? -3 : 0), q(i == 2 ? 3 : i == 3 ? -3 : 0), q(1, 4), q(-1), q(2)));
      emit("multi-flange", "フランジ", "円盤、ボス、中心の穴、ボルト穴4本。7本の円柱だけでできた部品で、9回の演算を連鎖させています。", G, F);
    }
    emit("multi-lens", "2本の円柱の共通部分", "ずらした2本の円柱の積。レンズ形の柱になります。", G,
         boolean(zcyl(q(-1, 2), q(0), q(1), q(-1), q(1)), zcyl(q(1, 2), q(0), q(1), q(-1), q(1)), Op::Intersection));
    emit("multi-three-line", "1本の線で出会う3つの穴", "3本の円柱がちょうど同じ1本の直線を通る配置。少しでもずれると形が変わる、いちばん壊れやすい種類の入力です。", G,
         drill(drill(drill(P, zcyl(q(1), q(0), q(1), q(-2), q(2))), zcyl(q(0), q(1), q(1), q(-2), q(2))), zcyl(q(-1), q(0), q(1), q(-2), q(2))));
    emit("multi-pin", "穴の壁に接するピン", "太い穴の中に、壁にちょうど接するピンを立てたもの。接しているのは1本の線だけです。", G,
         boolean(drill(P, zcyl(q(0), q(0), q(4), q(-2), q(2))), zcyl(q(1), q(0), q(1), q(-1), q(2)), Op::Union));
  }
  {  // spheres (M4, second step)
    const char* G = "球";
    auto ball = [](Q x, Q y, Q z, Q r2) { return BallSolid{Sphere{V3(x, y, z), r2}}; };
    emit("sph-dimple", "球面のくぼみ", "箱の上面を球でえぐった形。くぼみの面は厳密な球面、縁は円です。", G, boolean(A, ball(q(0), q(0), q(3), q(4)), Op::Difference));
    emit("sph-dome", "ドーム", "箱と球の和。上面から球の一部が盛り上がります。", G, boolean(A, ball(q(0), q(0), q(1), q(2)), Op::Union));
    emit("sph-rounded", "球で丸めた箱", "箱と、少し大きい球の積。6つの面が円形に残り、角と辺が球面になります。", G, boolean(A, ball(q(0), q(0), q(0), q(6)), Op::Intersection));
    emit("sph-corners", "辺に接する球を引く", "箱の12本の辺すべてにちょうど接する球を引いた形。8つの角だけが、互いに点で触れ合って残ります。", G, boolean(A, ball(q(0), q(0), q(0), q(8)), Op::Difference));
    emit("sph-lens", "2つの球の共通部分", "球どうしの交線の円は、必ず座標が有理数の平面に載ります。それを使って厳密に解いています。", G,
         boolean(ball(q(-1, 2), q(0), q(0), q(1)), ball(q(1, 2), q(0), q(0), q(1)), Op::Intersection));
    emit("sph-snowman", "3つの球の和", "大きさの違う球を3つ重ねたもの。", G,
         boolean(boolean(ball(q(0), q(0), q(-1), q(2)), ball(q(0), q(0), q(1, 2), q(1)), Op::Union), ball(q(0), q(0), q(3, 2), q(1, 4)), Op::Union));
    {
      MixedSolid shell = boolean(ball(q(0), q(0), q(0), q(4)), ball(q(0), q(0), q(0), q(9, 4)), Op::Difference);
      emit("sph-bowl", "お椀", "中空の球を半分に切ったもの。外側と内側の2枚の球面と、輪の形の平面でできています。", G, boolean(shell, box(-3, -3, -3, 3, 3, 0), Op::Intersection));
    }
    {
      MixedSolid P = boolean(toMixed(box(-4, -2, -1, 4, 2, 1)), zcyl(q(-2), q(0), q(1), q(-2), q(2)), Op::Difference);
      P = boolean(boolean(P, ball(q(1), q(0), q(1), q(1)), Op::Difference), ball(q(5, 2), q(0), q(1), q(1)), Op::Difference);
      emit("sph-plate", "穴とくぼみのある板", "円柱の穴と、重なり合う2つの球面のくぼみ。円柱と球は、互いの面が交わらない配置なら同じ部品に混ぜられます。", G, P);
    }
  }
  {  // cylinders in several directions that do not meet (M4, third step)
    const char* G = "向きの違う円柱";
    auto cylAt = [](V3 c, V3 a, Q r2, Q h0, Q h1) { return CylinderSolid{Cylinder{c, a, r2}, h0, h1}; };
    auto drill = [](const MixedSolid& a, const CylinderSolid& b) { return boolean(a, b, Op::Difference); };
    V3 X(q(1), q(0), q(0)), Y(q(0), q(1), q(0)), Z(q(0), q(0), q(1));
    MixedSolid P = toMixed(box(-4, -2, -1, 4, 2, 1));
    emit("axes-top-side", "上からの穴と横からの穴", "上面からの穴と、側面を貫く穴。2本の円柱は向きが違いますが、互いに交わらない位置にあります。", G,
         drill(drill(P, cylAt(V3(q(-2), q(-1), q(0)), Z, q(1, 4), q(-2), q(2))), cylAt(V3(q(0), q(1), q(0)), X, q(1, 4), q(-5), q(5))));
    emit("axes-three", "3方向の穴", "x・y・z の3方向から1本ずつ。互いに交わらないように配置しています。", G,
         drill(drill(drill(P, cylAt(V3(q(-2), q(-1), q(0)), Z, q(1, 4), q(-2), q(2))), cylAt(V3(q(0), q(1), q(0)), X, q(1, 4), q(-5), q(5))), cylAt(V3(q(3), q(0), q(-3, 4)), Y, q(1, 64), q(-3), q(0))));
    emit("axes-skew", "ねじれの位置の斜めの穴", "座標軸に沿わない、互いにねじれの位置にある2本の穴。", G,
         drill(drill(toMixed(box(-3, -3, -3, 3, 3, 3)), cylAt(V3(q(-3, 2), q(0), q(0)), V3(q(0), q(1), q(2)), q(1), q(-5), q(5))), cylAt(V3(q(3, 2), q(0), q(0)), V3(q(0), q(-2), q(1)), q(1, 2), q(-5), q(5))));
  }
  {  // cylinders that cross: their curve is a quartic in space (M4, fourth step)
    const char* G = "交わる円柱";
    auto cylAt = [](V3 c, V3 a, Q r2, Q h0, Q h1) { return CylinderSolid{Cylinder{c, a, r2}, h0, h1}; };
    auto drill = [](const MixedSolid& a, const CylinderSolid& b) { return boolean(a, b, Op::Difference); };
    V3 X(q(1), q(0), q(0)), Z(q(0), q(0), q(1)), O(q(0), q(0), q(0));
    MixedSolid B = toMixed(box(-2, -2, -2, 2, 2, 2));
    CylinderSolid big = cylAt(O, Z, q(1), q(-3), q(3)), small = cylAt(O, X, q(1, 4), q(-3), q(3));
    emit("cross-hole", "クロス穴", "縦の太い穴に、横から細い穴が貫通。2つの円柱面が交わる線は円でも楕円でもない4次の空間曲線で、その上の点も厳密に扱っています。", G, drill(drill(B, big), small));
    emit("cross-pipes", "交わる2本の丸棒", "太さの違う2本の円柱の和。", G, boolean(big, small, Op::Union));
    emit("cross-common", "2本の円柱の共通部分", "太い円柱と細い円柱の両方に入っている部分。", G, boolean(big, cylAt(O, X, q(9, 16), q(-3), q(3)), Op::Intersection));
    emit("cross-blind", "穴の途中で止まる横穴", "横穴が縦穴の中で終わる形（油穴などによくある形）。", G, drill(drill(B, big), cylAt(O, X, q(1, 4), q(0), q(3))));
    emit("cross-oblique", "斜めに入る横穴", "縦穴に対して斜めで、中心もずれた横穴。", G, drill(drill(B, big), cylAt(V3(q(0), q(1, 4), q(0)), V3(q(2), q(0), q(1)), q(1, 4), q(-4), q(4))));
    emit("eq-diagonal", "同じ径のクロス穴（斜め45度）", "z方向の穴と、(1,1,0)方向の同じ径の穴。2つの楕円が載る平面の係数に√2が入るので補助平面にできず、2つの2重点をもつ4次曲線として解いています。", G,
         drill(drill(B, cylAt(O, Z, q(1), q(-3), q(3))), cylAt(O, V3(q(1), q(1), q(0)), q(1), q(-3), q(3))));
    emit("cross-three", "径の違う3方向の穴", "x・y・z の3方向から、径の違う穴が1点で出会う形。3つの円柱面の交点は8次の代数的数になりますが、厳密に扱っています。", G,
         drill(drill(drill(B, cylAt(O, Z, q(1), q(-3), q(3))), cylAt(O, X, q(9, 16), q(-3), q(3))), cylAt(O, V3(q(0), q(1), q(0)), q(1, 2), q(-3), q(3))));
    emit("cross-three-skew", "ずれた3方向の穴", "中心のずれた3方向の穴。3本とも互いに交わります。", G,
         drill(drill(drill(B, cylAt(O, Z, q(1), q(-3), q(3))), cylAt(V3(q(0), q(1, 5), q(1, 7)), X, q(9, 16), q(-3), q(3))), cylAt(V3(q(1, 3), q(0), q(-1, 4)), V3(q(0), q(1), q(0)), q(1, 2), q(-3), q(3))));
    emit("cross-touch", "内側から接する横穴", "細い穴が太い穴の壁に内側から1点で接する配置。交線は接点で自分自身と交わる4次曲線。", G,
         drill(drill(B, big), cylAt(V3(q(0), q(1, 2), q(0)), X, q(1, 4), q(-3), q(3))));
    emit("cross-kiss", "外から1点で接する2つの穴", "向きの違う2つの穴が、外側から1点だけで接する配置。交線は無く、穴どうしは点でつながります。", G,
         drill(drill(B, cylAt(V3(q(-1, 2), q(0), q(0)), Z, q(9, 16), q(-3), q(3))), cylAt(V3(q(0), q(1), q(0)), X, q(1, 16), q(-3), q(3))));
    {
      V3 Y(q(0), q(1), q(0));
      CylinderSolid ez = cylAt(O, Z, q(1), q(-3), q(3)), ex = cylAt(O, X, q(1), q(-3), q(3)), ey = cylAt(O, Y, q(1), q(-3), q(3));
      emit("eq-cross-hole", "同じ径のクロス穴", "同じ太さの穴が直交。交線は2つの楕円に分かれ、2点で交わります。楕円は有理数の平面に載るので、その平面を補助にして厳密に解いています。", G, drill(drill(B, ez), ex));
      emit("eq-steinmetz", "同じ太さの2本の共通部分", "シュタインメッツの立体。体積はちょうど 16/3（半径1）。", G, boolean(ez, ex, Op::Intersection));
      emit("eq-tricylinder", "同じ太さの3本の共通部分", "3方向の円柱の共通部分。12枚の円柱面でできています。体積は 8(2−√2)。", G, boolean(boolean(ez, ex, Op::Intersection), ey, Op::Intersection));
      emit("eq-three-holes", "3方向の同じ径の穴", "x・y・z の3方向から同じ径の穴が中心で出会う形。", G, drill(drill(drill(B, ez), ex), ey));
      emit("eq-pipes", "同じ太さの丸棒の十字", "同じ太さの2本の和。", G, boolean(ez, ex, Op::Union));
    }
    {
      MixedSolid M = toMixed(box(-3, -2, -2, 3, 2, 2));
      M = drill(drill(M, cylAt(V3(q(-3, 2), q(0), q(0)), Z, q(9, 16), q(-3), q(3))), cylAt(V3(q(3, 2), q(0), q(0)), Z, q(9, 16), q(-3), q(3)));
      M = drill(drill(M, cylAt(V3(q(0), q(0), q(3, 4)), X, q(1, 4), q(-4), q(4))), cylAt(V3(q(0), q(1, 4), q(-3, 4)), X, q(1, 9), q(-4), q(4)));
      emit("cross-manifold", "マニホールド風のブロック", "縦穴2本を、横穴2本がそれぞれ貫く形。交線は4本。", G, M);
    }
  }
  {  // a sphere and a cylinder that cross, and rounded ends (M4, sixth step)
    const char* G = "球と円柱";
    auto ball = [](Q x, Q y, Q z, Q r2) { return BallSolid{Sphere{V3(x, y, z), r2}}; };
    auto cylAt = [](V3 c, V3 a, Q r2, Q h0, Q h1) { return CylinderSolid{Cylinder{c, a, r2}, h0, h1}; };
    V3 X(q(1), q(0), q(0)), Z(q(0), q(0), q(1)), O(q(0), q(0), q(0));
    emit("sc-ring", "穴のあいた球", "球の中心を貫く穴。残った輪の体積は、輪の高さだけで決まります（ナプキンリングの定理。ここでは 4π/3 に一致）。", G,
         boolean(ball(q(0), q(0), q(0), q(25, 16)), cylAt(O, Z, q(9, 16), q(-3), q(3)), Op::Difference));
    emit("sc-side", "球の脇を削る穴", "中心から外れた穴。球面と円柱面の交線は4次の空間曲線で、球面の上でも厳密に扱っています。", G,
         boolean(ball(q(0), q(0), q(0), q(1)), cylAt(V3(q(3, 4), q(1, 5), q(0)), Z, q(1, 4), q(-3), q(3)), Op::Difference));
    emit("sc-knob", "丸棒に球の頭", "丸棒と、それより大きい球の和（つまみ・ボールスタッドの形）。", G,
         boolean(ball(q(0), q(0), q(0), q(25, 16)), cylAt(O, Z, q(9, 16), q(-4), q(0)), Op::Union));
    emit("sc-capsule", "カプセル", "円柱の両端を、同じ半径の球で丸めた形。球と円柱は円に沿ってなめらかに接します。", G,
         boolean(boolean(cylAt(O, Z, q(1), q(0), q(3)), ball(q(0), q(0), q(0), q(1)), Op::Union), ball(q(0), q(0), q(3), q(1)), Op::Union));
    emit("sc-blind", "底の丸い止まり穴", "ボールエンドミルで掘った穴の形。円柱の穴の底が半球です。", G,
         boolean(toMixed(box(-2, -2, -3, 2, 2, 1)), boolean(cylAt(O, Z, q(1), q(0), q(2)), ball(q(0), q(0), q(0), q(1)), Op::Union), Op::Difference));
    {
      MixedSolid K = boolean(toMixed(box(-2, -2, -2, 2, 2, 0)), ball(q(0), q(0), q(0), q(25, 16)), Op::Union);
      emit("sc-dome", "ドームを貫く穴", "板の上の半球を、中心から外れた穴が貫通。", G, boolean(K, cylAt(V3(q(1, 4), q(0), q(0)), Z, q(1, 4), q(-3), q(3)), Op::Difference));
    }
    emit("sc-viviani", "球の中心線と表面を通る穴（ヴィヴィアーニの曲線）", "穴が球の内側から1点で接する配置。交線は8の字で、接点で自分自身と交わります。共通部分の体積は 16/9·(3π−4)·a³ に一致。", G,
         boolean(ball(q(0), q(0), q(0), q(1)), cylAt(V3(q(1, 2), q(0), q(0)), Z, q(1, 4), q(-3), q(3)), Op::Difference));
    emit("sc-viviani-core", "ヴィヴィアーニの窓の中身", "同じ配置の、球と円柱の共通部分。", G,
         boolean(ball(q(0), q(0), q(0), q(1)), cylAt(V3(q(1, 2), q(0), q(0)), Z, q(1, 4), q(-3), q(3)), Op::Intersection));
    emit("sc-cross", "十字に穴のあいた球", "球を、径の違う2本の穴が直交して貫通。球・円柱・円柱の3つの面が出会う点も厳密に求めています。", G,
         boolean(boolean(ball(q(0), q(0), q(0), q(4)), cylAt(O, Z, q(1), q(-3), q(3)), Op::Difference), cylAt(O, X, q(9, 16), q(-3), q(3)), Op::Difference));
    emit("sc-two", "2つの球を貫く穴", "重なった2つの球を、1本の穴が横から貫通。", G,
         boolean(boolean(ball(q(0), q(0), q(0), q(1)), ball(q(1), q(0), q(0), q(1)), Op::Union), cylAt(V3(q(0), q(1, 4), q(1, 5)), X, q(1, 9), q(-3), q(3)), Op::Difference));
  }
  {  // cones (M4, cones): against planar solids
    const char* G = "円錐";
    V3 Z(q(0), q(0), q(1)), O(q(0), q(0), q(0));
    auto cone = [](V3 v, V3 a, Q k, Q t0, Q t1) { return ConeSolid{Cone{v, a, k}, t0, t1}; };
    emit("cone-countersink", "皿もみ（皿穴の口）", "板に、円錐で面取りの穴をあけた形。穴の内側が円錐面です。", G,
         boolean(toMixed(box(-2, -2, 0, 2, 2, 1)), cone(V3(q(0), q(0), q(-1, 2)), Z, q(1), q(0), q(3)), Op::Difference));
    {
      std::vector<std::pair<Q, Q>> hex;
      for (int i = 0; i < 6; ++i) hex.push_back({Q::fromDouble(std::cos(std::acos(-1.0) * i / 3)), Q::fromDouble(std::sin(std::acos(-1.0) * i / 3))});
      emit("cone-pencil", "鉛筆の先", "六角柱を円錐で削った形。六角の各面と円錐面の交線は双曲線です。", G,
           boolean(toMixed(makePrism({hex}, q(0), q(5))), cone(O, Z, q(1, 4), q(0), q(6)), Op::Intersection));
    }
    emit("cone-flat", "円錐を軸に平行に切る", "円錐を、軸に平行な平面で切り落とした形。切り口は双曲線の片方の枝です。", G,
         boolean(cone(O, Z, q(1), q(0), q(2)), box(1, -3, -1, 3, 3, 3), Op::Difference));
    emit("cone-parabola", "円錐を母線に平行に切る", "母線にちょうど平行な平面で切った形。切り口は放物線です（傾きが少しでも違えば楕円か双曲線になります）。", G,
         boolean(cone(O, Z, q(16, 9), q(0), q(3)), transformed(box(-10, -10, -10, -1, 10, 10), rotation(1, q(1, 2))), Op::Difference));
    emit("cone-oblique", "円錐を斜めに切る", "斜めの平面で先端を切り落とした形。切り口は楕円です。", G,
         boolean(cone(O, Z, q(1), q(0), q(2)), transformed(box(-10, -10, -10, 10, 10, 1), rotation(0, q(1, 8))), Op::Difference));
    emit("cone-half", "頂点を通る平面で半分に", "軸を含む平面で割った形。切り口は頂点で出会う2本の母線です。", G,
         boolean(cone(O, Z, q(1), q(0), q(2)), box(0, -3, -1, 3, 3, 3), Op::Intersection));
    emit("cone-frustum-notch", "円錐台に四角い切り欠き", "円錐台の縁を箱で切り欠いた形。", G,
         boolean(cone(O, Z, q(1, 4), q(2), q(5)), makeBox(q(1), q(-1, 2), q(3), q(4), q(1, 2), q(6)), Op::Difference));
    emit("cone-point-in-block", "ブロックに円錐のくぼみ", "箱に、とがった円錐のくぼみ（センター穴の形）。くぼみの底は円錐の頂点です。", G,
         boolean(toMixed(box(-2, -2, -2, 2, 2, 0)), cone(V3(q(0), q(0), q(-3, 2)), Z, q(1), q(0), q(3)), Op::Difference));
  }
  {  // cones against cylinders, balls and cones (M4, cones, second step)
    const char* G = "円錐と他の曲面";
    V3 X(q(1), q(0), q(0)), Z(q(0), q(0), q(1)), O(q(0), q(0), q(0));
    auto cone = [](V3 v, V3 a, Q k, Q t0, Q t1) { return ConeSolid{Cone{v, a, k}, t0, t1}; };
    auto cylAt = [](V3 c, V3 a, Q r2, Q h0, Q h1) { return CylinderSolid{Cylinder{c, a, r2}, h0, h1}; };
    auto ball = [](V3 c, Q r2) { return BallSolid{Sphere{c, r2}}; };
    MixedSolid C = toMixed(cone(O, Z, q(1), q(0), q(3)));
    emit("cc-countersunk", "皿穴（下穴＋皿もみ）", "板に下穴をあけ、同じ軸の円錐で口を面取りした形。円錐面と円柱面は1つの円で出会います。", G,
         boolean(boolean(toMixed(box(-2, -2, 0, 2, 2, 1)), cylAt(O, Z, q(1, 4), q(-1), q(2)), Op::Difference), cone(O, Z, q(1), q(0), q(3)), Op::Difference));
    emit("cc-screw", "皿ねじの形", "円錐の頭に丸棒の軸を足した形（和）。", G,
         boolean(toMixed(cone(V3(q(0), q(0), q(-1, 2)), Z, q(1), q(1, 2), q(3, 2))), cylAt(O, Z, q(1, 4), q(-3), q(0)), Op::Union));
    emit("cc-cross-hole", "円錐を横から貫く穴", "円錐の軸に直交する丸穴。交線は4次の空間曲線で、円錐面の上でも厳密に扱っています。", G,
         boolean(C, cylAt(V3(q(0), q(0), q(2)), X, q(1, 4), q(-4), q(4)), Op::Difference));
    emit("cc-ball", "円錐と球の和", "円錐の脇に球が食い込んだ形。", G, boolean(C, ball(V3(q(1), q(0), q(2)), q(1)), Op::Union));
    emit("cc-seat", "円錐にはまった球", "球が円錐の内側に、円に沿ってぴったり接する配置（弁座の形）。接する円は補助平面に載る1本の曲線として扱います。", G,
         boolean(C, ball(V3(q(0), q(0), q(2)), q(2)), Op::Union));
    emit("cc-two-cones", "交わる2つの円錐", "軸が直交する2つの円錐の共通部分。", G, boolean(C, cone(V3(q(-3), q(0), q(2)), X, q(1, 4), q(0), q(6)), Op::Intersection));
    emit("cc-hourglass", "向かい合う円錐", "同じ軸で向かい合う2つの円錐の共通部分（そろばん玉の形）。", G, boolean(C, cone(V3(q(0), q(0), q(4)), Z * q(-1), q(1), q(0), q(4)), Op::Intersection));
    emit("cc-tip-on-cylinder", "頂点が円柱面の上にある円錐", "円錐の頂点がちょうど円柱の表面にある配置。交線は頂点を通り、頂点が曲線の端になります。", G,
         boolean(C, cylAt(V3(q(1, 2), q(0), q(0)), Z, q(1, 4), q(-1), q(4)), Op::Difference));
    emit("cc-nozzle", "ノズル（円錐台に穴と球のくぼみ）", "円錐台に、軸からずれた穴と、球のくぼみ。円錐・円柱・球の3つの面が出会います。", G,
         boolean(boolean(C, ball(V3(q(1, 2), q(0), q(2)), q(1)), Op::Difference), cylAt(V3(q(1, 4), q(1, 4), q(0)), Z, q(1, 4), q(-1), q(4)), Op::Difference));
  }
  {  // tori: solved by the generic engine (docs/GENERIC_ENGINE.md)
    const char* G = "トーラス";
    V3 O(q(0), q(0), q(0)), X(q(1), q(0), q(0)), Y(q(0), q(1), q(0)), Z(q(0), q(0), q(1));
    MixedSolid T = toMixed(TorusSolid{Torus{O, Z, q(2), q(1, 2)}});
    auto bx = [](Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); };
    emit("torus-half", "半分のトーラス", "軸を通る平面で切ったトーラス。切り口は2つの円です。", G, boolean(T, bx(q(0), q(-4), q(-4), q(4), q(4), q(4)), Op::Intersection));
    emit("torus-groove", "板のOリング溝", "板の上面から、半分埋まったトーラスを引いたもの。溝の底がトーラス面です。", G, boolean(bx(q(-3), q(-3), q(-1), q(3), q(3), q(0)), T, Op::Difference));
    emit("torus-notch", "ブロックで欠いたトーラス", "管をまたぐブロックを引いたもの。切り口の縁は平面とトーラスの4次曲線です。", G, boolean(T, bx(q(1), q(-1, 2), q(-1), q(3), q(1, 2), q(1)), Op::Difference));
    emit("torus-skew-cut", "斜めの平面で切ったトーラス", "中心を通る斜めの平面で切った半分。切り口は一般の位置の4次曲線です。", G,
         boolean(T, toMixed(transformed(makeBox(q(-4), q(-4), q(0), q(4), q(4), q(4)), rotation(0, q(1, 3)) * rotation(1, q(1, 5)))), Op::Intersection));
    emit("torus-inner-half", "管の内側半分", "軸の上の円柱（半径が管の中心円と同じ）との積。上下2つの円で交わります。", G, boolean(T, toMixed(CylinderSolid{Cylinder{O, Z, q(4)}, q(-2), q(2)}), Op::Intersection));
    emit("torus-ball", "球でえぐったトーラス", "管の上に置いた球を引いたもの。", G, boolean(T, toMixed(BallSolid{Sphere{V3(q(2), q(0), q(1, 2)), q(1, 4)}}), Op::Difference));
    emit("torus-cone", "円錐とトーラスの和", "軸の上の円錐が管を貫きます。", G, boolean(T, toMixed(ConeSolid{Cone{V3(q(0), q(0), q(-2)), Z, q(1)}, q(0), q(4)}), Op::Union));
    emit("torus-two", "2つのトーラスの和", "同じ軸で半径ぶんだけずらした2つのトーラス。2つの円で交わります。", G, boolean(T, toMixed(TorusSolid{Torus{V3(q(0), q(0), q(1, 2)), Z, q(2), q(1, 2)}}), Op::Union));
    emit("torus-drilled", "管に穴をあけたトーラス", "軸に向かう細い円柱で管を貫いたもの。交線は8次の空間曲線です。", G, boolean(T, toMixed(CylinderSolid{Cylinder{O, X, q(1, 16)}, q(0), q(4)}), Op::Difference));
    {  // results with faces on a torus as operands again, and surfaces without a rational point
      const MixedSolid plate = bx(q(-3), q(-3), q(-1, 4), q(3), q(3), q(1, 4)), grooved = boolean(plate, T, Op::Difference);
      emit("torus-regroove", "溝つきの板に、さらに穴", "板からトーラスを引いた結果を、もう一度入力にして円柱を引いたもの。穴は溝を横切ります。", G, boolean(grooved, toMixed(CylinderSolid{Cylinder{V3(q(2), q(0), q(0)), Z, q(1, 4)}, q(-2), q(2)}), Op::Difference));
      emit("torus-tilted", "斜めの軸のトーラスを箱で切る", "軸が (1,2,0) のトーラスと箱の共通部分。", G, boolean(toMixed(TorusSolid{Torus{O, V3(q(1), q(2), q(0)), q(2), q(1, 2)}}), bx(q(-2), q(-2), q(-2), q(2), q(2), q(2)), Op::Intersection));
      emit("skew-cylinder", "斜めの円柱で抜いた箱", "軸が (1,1,1) の円柱。円柱の上に有理数の座標の点が1つも無く、平方根つきのチャートで解きます。", G, booleanGeneric(bx(q(-2), q(-2), q(-2), q(2), q(2), q(2)), toMixed(CylinderSolid{Cylinder{O, V3(q(1), q(1), q(1)), q(1)}, q(-4), q(4)}), Op::Difference));
      emit("torus-ball7", "トーラスと、半径が無理数の球", "半径 √7/2 の球との和。", G, boolean(T, toMixed(BallSolid{Sphere{V3(q(1), q(0), q(0)), q(7, 4)}}), Op::Union));
    }
  }
  {
    // many features on one part: every Boolean sees only the curves near the new feature (docs/GENERIC_ENGINE.md, J)
    const char* G = "大きめのモデル";
    V3 Z(q(0), q(0), q(1));
    auto bx = [](Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); };
    const int N = 4;
    MixedSolid S = bx(q(0), q(0), q(0), q(4 * N), q(4 * N), q(1));
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
      const int k = (i * N + j) % 5; const V3 c(q(4 * i + 2), q(4 * j + 2), q(0));
      MixedSolid T = k == 0 ? bx(q(4 * i + 1), q(4 * j + 1), q(-1), q(4 * i + 3), q(4 * j + 3), q(2))
                   : k == 1 ? toMixed(CylinderSolid{Cylinder{c, Z, q(1)}, q(-1), q(2)})
                   : k == 2 ? toMixed(BallSolid{Sphere{V3(c[0], c[1], q(1)), q(1)}})
                   : k == 3 ? toMixed(ConeSolid{Cone{V3(c[0], c[1], q(-1, 2)), Z, q(1)}, q(0), q(3)})
                   : toMixed(TorusSolid{Torus{V3(c[0], c[1], q(1)), Z, q(1), q(1, 3)}});
      S = boolean(S, T, Op::Difference);
    }
    emit("grid-features", "16 個の加工を並べた板", "四角い穴・丸穴・球のくぼみ・皿穴・リング溝を、1つずつ引いた板（46 面）。どの演算も、新しい形の近くの曲線だけを見ます。", G, S);
    MixedSolid P = bx(q(0), q(0), q(0), q(28), q(28), q(1));
    for (int n = 0; n < 49; ++n) { const int i = n / 7, j = n % 7; P = boolean(P, bx(q(4 * i + 1) + q(i + 2 * j, 97), q(4 * j + 1) + q(i + j, 83), q(-1), q(4 * i + 3) + q(3 * i + j, 89), q(4 * j + 3) + q(2 * i + j, 79), q(2)), Op::Difference); }
    emit("grid-holes-49", "四角い穴 49 個の板", "少しずつ大きさの違う穴を 49 個（202 面）。以前の方式では 1 個あたりの時間が面の数の 3〜4 乗で伸びていました。", G, P);
    // crossing holes of different radii (their rims are curves of degree 4), pair after pair
    MixedSolid X = bx(q(0), q(0), q(0), q(24), q(4), q(2));
    for (int i = 0; i < 6; ++i) {
      X = boolean(X, toMixed(CylinderSolid{Cylinder{V3(q(4 * i + 2), q(0), q(1)), V3(q(0), q(1), q(0)), q(1, 4)}, q(-1), q(5)}), Op::Difference);
      X = boolean(X, toMixed(CylinderSolid{Cylinder{V3(q(4 * i + 2), q(2), q(0)), Z, q(1, 9)}, q(-1), q(3)}), Op::Difference);
    }
    emit("cross-holes", "交わる穴 6 組の角材", "横穴（半径 1/2）と縦穴（半径 1/3）が中で交わる穴を 6 組（24 面）。穴の縁は 4 次の空間曲線です。以前は、組が増えるたびに全部の交わりを計算し直していました（8 組目で 20 秒以上 → 0.1 秒）。", G, X, 32);
    // cut by a slanted plane (ops.hpp): the lower part of the plate with features, and its cut face on its own
    {
      MixedSolid C = bx(q(0), q(0), q(0), q(12), q(4), q(1));
      C = boolean(C, toMixed(CylinderSolid{Cylinder{V3(q(2), q(2), q(0)), Z, q(1)}, q(-1), q(2)}), Op::Difference);
      C = boolean(C, toMixed(ConeSolid{Cone{V3(q(6), q(2), q(-1, 2)), Z, q(1)}, q(0), q(3)}), Op::Difference);
      C = boolean(C, toMixed(BallSolid{Sphere{V3(q(10), q(2), q(3, 2)), q(1)}}), Op::Difference);
      const Plane pl{V3(q(1), q(3), q(0)), q(12)};
      emit("split-plate", "斜めの平面で切った板（片側）", "穴・皿穴・くぼみのある板を、平面 x + 3y = 12 で 2 つに切った片方。切り口は平面のフェイスになり、もう片方と体積を足すと元に戻ります。", G, splitByPlane(C, pl).below, 48);
    }
    // cut by a sheet (an open face): a wall that ends inside the block leaves a slit; the wall of a cone takes a plug out
    {
      MixedSolid Bk = bx(q(0), q(0), q(0), q(4), q(4), q(2));
      MixedSolid wallOf = bx(q(1), q(1), q(-3), q(9), q(7), q(5)); MixedSolid sheet = wallOf; sheet.faces.clear();
      for (const MFace& f : wallOf.faces) if (f.pl.n[0].sign() < 0) sheet.faces.push_back(f);
      emit("sheet-slit", "面で切り込みを入れた箱", "立体を持たない 1 枚の面（シート）を箱に入れた結果。面は箱の途中で終わるので、箱は 2 つに分かれず、切り込み（表裏 2 枚の面）が残ります。", G, sheetIntoSolid(Bk, sheet), 48);
      MixedSolid co = toMixed(ConeSolid{Cone{V3(q(2), q(2), q(-1)), Z, q(1, 4)}, q(0), q(4)}); MixedSolid cw = co; cw.faces.clear();
      for (const MFace& f : co.faces) if (!f.planar) cw.faces.push_back(f);
      std::vector<MixedSolid> ps = splitBySheet(Bk, cw);
      const MixedSolid& rest = volume(ps[0]) > volume(ps[1]) ? ps[0] : ps[1];
      emit("sheet-cone", "円錐の面で抜いた箱", "円錐の側面だけ（蓋のない開いた面）で箱を切り、2 つに分かれたうちの外側。内側の栓と体積を足すと元の箱になります。", G, rest, 48);
    }
  }
  {
    const char* G = "ファイルの読み書きと周りの操作";
    auto cylAt = [](Q x, Q y, Q r, Q z0, Q z1) { return toMixed(CylinderSolid{Cylinder{V3(x, y, q(0)), V3(q(0), q(0), q(1)), r * r}, z0, z1}); };
    auto rim = [](const MixedSolid& m, double x, double z, double rad) { for (size_t i = 0; i < m.conics.size(); ++i) { const Conic& k = m.conics[i]; if (k.type == ConicType::Circle && std::fabs(k.center[2].toDouble() - z) < 1e-9 && std::fabs(k.center[0].toDouble() - x) < 1e-9 && std::fabs(std::sqrt(k.semiMinor2.toDouble()) - rad) < 1e-9) for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) if (e.kind == EKind::Closed && e.conic == (int)i) return (int)i; } return -1; };
    // the sample part of the STEP files: written to a file, read back and built again exactly, then shown
    MixedSolid p = toMixed(makeBox(q(0), q(0), q(0), q(60), q(40), q(10)));
    p = boolean(p, cylAt(q(15), q(20), q(5), q(-1), q(11)), Op::Difference);
    p = boolean(p, cylAt(q(45), q(28), q(3), q(-1), q(11)), Op::Difference);
    p = boolean(p, toMixed(ConeSolid{Cone{V3(q(45), q(28), q(4)), V3(q(0), q(0), q(1)), q(1)}, q(0), q(8)}), Op::Difference);
    p = boolean(p, cylAt(q(30), q(10), q(6), q(5), q(18)), Op::Union);
    p = filletRim(p, rim(p, 30, 10, 6), q(2)); p = filletRim(p, rim(p, 30, 18, 6), q(1));
    const MixedSolid back = solidsOfStep(writeStep(p), 1e-6).at(0);
    emit("step-plate", "STEP に書いて読み戻した板", "穴・皿もみ・ボスのある板。ボスの付け根と縁は丸めてあります（トーラスの面）。いったん STEP ファイルに書き出し、それを読んで厳密な立体に作り直したものを表示しています。体積は書く前と同じです。", G, back);
    MixedSolid bar = toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(100)}, q(0), q(40)});
    bar = boolean(bar, toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(20)), V3(q(1), q(0), q(0)), q(25)}, q(-15), q(15)}), Op::Difference);
    emit("step-bar", "横穴を開けた丸棒を外側に 2 ずらしたもの", "丸棒に横から穴を開け、すべての面を外向きに 2 だけ動かした立体（棒は太く、穴は細くなります）。穴の縁は 2 つの円柱の交線で、動かしたあとの交線も厳密に作り直しています。", G, offsetSolid(bar, q(2)), 48);
    emit("hollow-box", "中をくり抜いた箱（切って中を見たところ）", "箱を肉厚 2 で中空にし、平面で半分に切って中が見えるようにしたもの。", G, splitByPlane(hollowed(toMixed(makeBox(q(0), q(0), q(0), q(30), q(20), q(15))), q(2)), Plane{V3(q(0), q(1), q(0)), q(10)}).below, 48);
  }
  g_out << "\n]\n";
  return 0;
}
