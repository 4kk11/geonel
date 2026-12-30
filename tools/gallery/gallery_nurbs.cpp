// gallery_nurbs.cpp — computes NURBS solids, whole and cut by planes, and writes gallery/nurbs/models.json (one model
// per line) for the browser viewer in gallery/nurbs/index.html. Usage: gallery_nurbs [out.json]
#include "geonel/exact/nurbs_mesh.hpp"
#include "geonel/exact/nurbs_sphere.hpp"
#include "geonel/exact/nurbs_cylinder.hpp"
#include <cstdio>
#include <fstream>
using namespace geonel::exact;

static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));
static NurbsCurve circleXZ(const Q& cx, const Q& cz, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(v3(cx + r * q(X[i]), q(0), cz + r * q(Y[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static NurbsCurve halfCircleXZ(const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 5; ++i) { p.push_back(v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), p, w);
}
static NurbsCurve polyline(const std::vector<V3>& p) {
  std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1));
  return NurbsCurve::make(1, k, p);
}

static std::ofstream g_out; static bool g_first = true;
static void nums(const std::vector<double>& v) {
  g_out << "["; char buf[32];
  for (size_t i = 0; i < v.size(); ++i) { std::snprintf(buf, sizeof buf, "%.3f", v[i]); double x = std::atof(buf); std::snprintf(buf, sizeof buf, "%g", x == 0 ? 0.0 : x); g_out << (i ? "," : "") << buf; }
  g_out << "]";
}
static int gridFor(const NurbsSolid& s) { return s.patches.size() > 20 ? 11 : s.patches.size() > 12 ? 13 : s.patches.size() > 6 ? 18 : 24; }  // (coarse enough for the page's 16 MB limit)
static const long long NO_CHI = -1000;
static void write(const char* id, const char* title, const char* caption, const char* group, const NurbsSolid& s, const DisplayMesh& d, double vol, long long genus, int loops, long long chi = NO_CHI, long long shells = -1) {
  const NTopo t = analyze(s); size_t curved = 0; for (auto& p : s.patches) curved += p.du > 1 || p.dv > 1;
  std::vector<double> kind(d.curved.begin(), d.curved.end()), face(d.face.begin(), d.face.end());
  g_out << (g_first ? "[\n" : ",\n") << "{\"id\":\"" << id << "\",\"title\":\"" << title << "\",\"caption\":\"" << caption << "\",\"group\":\"" << group << "\"";
  char buf[256];
  std::snprintf(buf, sizeof buf, ",\"faces\":%zu,\"cylFaces\":%zu,\"edges\":%zu,\"circles\":%d,\"vertices\":%zu,\"shells\":%zu,\"genus\":%lld,\"volume\":%.6f,\"triangles\":%zu", t.F, curved, t.E, loops, t.V, shells >= 0 ? (size_t)shells : t.S, genus, vol, d.pos.size() / 9);
  g_out << buf; if (chi != NO_CHI) g_out << ",\"chi\":" << chi;
  g_out << ",\"pos\":"; nums(d.pos); g_out << ",\"nrm\":"; nums(d.nrm); g_out << ",\"kind\":"; nums(kind); g_out << ",\"face\":"; nums(face); g_out << ",\"lines\":"; nums(d.lines); g_out << "}";
  g_first = false;
  std::printf("%-22s patches=%zu caps=%zu tris=%zu vol=%.6f meshVol=%.6f loops=%d chi=%lld\n", id, s.patches.size(), s.caps.size(), d.pos.size() / 9, vol, meshVolume(d), loops, chi);
}
static void whole(const char* id, const char* title, const char* caption, const NurbsSolid& s) {
  write(id, title, caption, "NURBS のソリッド", s, tessellate(s, gridFor(s)), volume(s), analyze(s).genus, -1);
}
// the part below (side -1) or above (+1) the plane; the volume and the number of loops come from the exact arrangement
static void cut(const char* id, const char* title, const char* caption, const NurbsSolid& s, const V3& n, const Q& d, int side) {
  const PlaneSplit sp = splitByPlane(s, n, d);
  // the Euler characteristic of the cut part's boundary (2: like a ball, 0: like a doughnut, 4: two pieces), where the
  // outline is made of simple loops
  // and the number of pieces and their total genus, where the outline is made of simple loops
  long long chi = NO_CHI, shells = -1, genus = -1;
  try {
    const SectionTopology t = sectionTopology(s, n, d);
    chi = side < 0 ? t.chiBelow : t.chiAbove; shells = side < 0 ? t.shellsBelow : t.shellsAbove; genus = side < 0 ? t.genusBelow : t.genusAbove;
  } catch (const ncut_detail::Unsupported&) {}
  write(id, title, caption, "平面で切る", s, tessellateSide(s, n, d, side, gridFor(s)), side < 0 ? sp.volumeBelow : sp.volumeAbove, genus, sp.sectionLoops, chi, shells);
}

// the part on the given sides of two planes; the volume comes from the exact arrangement with both cut curves
static void wedge(const char* id, const char* title, const char* caption, const NurbsSolid& s, const V3& n1, const Q& d1, int side1, const V3& n2, const Q& d2, int side2) {
  const WedgeSplit w = splitByTwoPlanes(s, n1, d1, n2, d2);
  write(id, title, caption, "2枚の平面で切る", s, tessellateWedge(s, n1, d1, side1, n2, d2, side2, gridFor(s)), w.volume[(side1 > 0 ? 1 : 0) | (side2 > 0 ? 2 : 0)], -1, -1);
}

// the part inside an axis-parallel box; the volume comes from the exact arrangements (eight corner cuts)
static void inBox(const char* id, const char* title, const char* caption, const NurbsSolid& s, const V3& lo, const V3& hi) {
  write(id, title, caption, "箱で切り抜く", s, tessellateBox(s, lo, hi, gridFor(s)), volumeInBox(s, lo, hi), -1, -1);
}

// the part inside (side -1) or outside (+1) a ball; the volume comes from the exact classification (splitBySphere),
// the picture from the rougher mesh
static void ball(const char* id, const char* title, const char* caption, const NurbsSolid& s, const V3& c, const Q& r, int side) {
  const Sphere S{c, r * r}; const SphereSplit sp = splitBySphere(s, S);
  write(id, title, caption, "球で切り抜く", s, tessellateBall(s, S, side, 14, 56, 0.5), side < 0 ? sp.volumeInside : sp.volumeOutside, -1, -1);
}

// a hole drilled by an infinite cylinder (side +1), or the plug that comes out (side -1); the volume from splitByCylinder
static void hole(const char* id, const char* title, const char* caption, const NurbsSolid& s, const Cylinder& c, int side) {
  const CylinderSplit sp = splitByCylinder(s, c);
  write(id, title, caption, "円柱で穴を開ける", s, tessellateCylinder(s, c, side, 14, 32, 0.8), side < 0 ? sp.volumeInside : sp.volumeOutside, -1, -1);
}

int main(int argc, char** argv) {
  g_out.open(argc > 1 ? argv[1] : "gallery/nurbs/models.json");
  const NurbsSolid torus = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid sphere = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid vase = solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 1, 1, 1}), {v3(q(1), q(0), q(0)), v3(q(5, 2), q(0), q(1)), v3(q(1, 4), q(0), q(2)), v3(q(1), q(0), q(3))}), O, EZ);
  const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
  // a closed free-form profile of degree 2 with weights: turned round the axis, and extruded
  std::vector<V3> fp = {v3(q(4), q(0), q(0)), v3(q(4), q(0), q(1)), v3(q(3), q(0), q(3, 2)), v3(q(2), q(0), q(1)), v3(q(5, 2), q(0), q(0)), v3(q(2), q(0), q(-1)), v3(q(3), q(0), q(-3, 2)), v3(q(4), q(0), q(-1)), v3(q(4), q(0), q(0))};
  const NurbsCurve freeform = NurbsCurve::make(2, qs({0, 0, 0, 1, 2, 3, 4, 5, 6, 7, 7, 7}), fp, {q(1), q(2), q(1), q(3), q(1), q(3), q(1), q(2), q(1)});
  const NurbsSolid ring = solidOfRevolution(freeform, O, EZ);
  const NurbsSolid bar = extrusionSolid(freeform, v3(q(1, 2), q(3), q(0)));

  whole("sphere", "球（NURBS）", "半円を軸のまわりに回して作った球。有理数の重み (1,1,2) の NURBS で、厳密に球です。極では面の辺が1点につぶれています。", sphere);
  whole("torus", "トーラス（NURBS）", "円を軸のまわりに回したトーラス。16 枚の有理ベジエパッチで、どのパッチもトーラスの式を恒等的に満たします。", torus);
  whole("vase", "壺（3次の輪郭の回転体）", "3次の曲線を軸のまわりに回した形。上下は平面の蓋です。二次曲面でもトーラスでもない、自由な回転面です。", vase);
  whole("ring", "自由な輪郭の輪", "重み付きの2次の NURBS 曲線（閉じた輪郭）を回した立体。体積はパップスの定理と照合しています。", ring);
  whole("bar", "自由な輪郭の押し出し", "同じ輪郭を斜めに押し出した棒。両端は平面の蓋です。", bar);
  whole("lbar", "L 形の棒（1次の NURBS）", "折れ線の輪郭を押し出した形。平面だけの立体も同じ仕組みで表せます。", lbar);

  cut("sphere-cap", "球を平面で切る", "斜めの平面で切った球の大きいほう。断面の輪は1つ。体積は球冠の公式と一致します。", sphere, v3(q(2), q(-1), q(2)), q(3, 2), -1);
  cut("torus-half", "トーラスを軸を含む平面で切る", "軸を含む平面で半分に。断面は2つの円（輪が2つ）。切り口は無理数の位置の線ですが、厳密に扱っています。", torus, v3(q(1), q(-1), q(0)), q(0), -1);
  cut("torus-flat", "トーラスを水平に切る", "高さ 1/4 の水平な平面より下。断面は内側と外側の2つの輪に囲まれた輪の形です。", torus, EZ, q(1, 4), -1);
  cut("torus-eight", "穴に内側から接する平面", "トーラスの穴にちょうど内側から接する平面で切った外側。断面の輪郭は 8 の字（1つにつながり、接点で交わる）になります。", torus, v3(q(1), q(0), q(0)), q(3, 2), +1);
  cut("torus-slant", "トーラスを斜めに切る", "中心を通る斜めの平面で半分に。体積はちょうど半分です。", torus, v3(q(1), q(2), q(5)), q(0), -1);
  cut("vase-slant", "壺を斜めに切る", "3次の輪郭の回転面を斜めの平面で切った下側。切り口は高い次数の曲線です。", vase, v3(q(1), q(2), q(3)), q(4), -1);
  cut("vase-half", "壺を縦に割る", "軸を含む平面で半分に。断面に輪郭の曲線がそのまま現れます。", vase, v3(q(0), q(1), q(0)), q(0), -1);
  cut("hoof", "円柱のくさび", "底面の直径を通る 45° の平面で切り取ったくさび。体積はちょうど 2/3。", cyl, v3(q(1), q(0), q(-1)), q(0), +1);
  cut("ring-cut", "自由な輪郭の輪を切る", "重み付きの NURBS の回転体を斜めの平面で切った下側。", ring, v3(q(1), q(1), q(2)), q(1), -1);
  cut("ring-half", "自由な輪郭の輪を縦に割る", "軸を含む平面で半分に。断面に輪郭が2つ現れます。", ring, v3(q(1), q(-2), q(0)), q(0), -1);
  cut("bar-cut", "自由な輪郭の棒を斜めに切る", "押し出した棒を斜めの平面で切った片側。", bar, v3(q(1), q(1), q(1)), q(5), -1);
  cut("lbar-cut", "L 形の棒を斜めに切る", "凸でない輪郭の立体を斜めの平面で切った片側。", lbar, v3(q(1), q(1), q(1)), q(2), -1);
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  wedge("sphere-quarter", "球の 4 分の 1", "中心を通る直交する2平面で切り出した 4 分の 1。体積はちょうど球の 1/4 です。", sphere, EX, q(0), -1, EY, q(0), -1);
  wedge("sphere-wedge", "球のくさび（45°）", "中心を通る 45° の2平面のあいだ。体積は球の 1/8 です。", sphere, EX, q(0), +1, v3(q(1), q(1), q(0)), q(0), -1);
  wedge("sphere-slab", "球を板で切る", "平行な2平面のあいだ（高さ −1/2 から 1/2）。", sphere, EZ, q(-1, 2), +1, EZ, q(1, 2), -1);
  wedge("torus-quarter", "トーラスの 4 分の 1", "軸を含む直交する2平面で切り出した 4 分の 1。", torus, EX, q(0), -1, EY, q(0), -1);
  wedge("torus-step", "トーラスを段に切る", "軸を含む平面と水平な平面で切り取った残り（両方の下にある部分）。", torus, v3(q(1), q(-1), q(0)), q(0), -1, EZ, q(1, 4), -1);
  wedge("vase-wedge", "壺のくさび", "3次の輪郭の回転体を、軸を含む2平面で切り出したもの。断面に輪郭の曲線が現れます。", vase, EX, q(0), +1, v3(q(1), q(-2), q(0)), q(0), +1);
  wedge("vase-corner", "壺を斜めの2平面で切る", "斜めの2平面の両方の下にある部分。", vase, v3(q(1), q(2), q(3)), q(4), -1, v3(q(2), q(-1), q(1)), q(1), -1);
  wedge("ring-quarter", "自由な輪郭の輪の 4 分の 1", "重み付きの NURBS の回転体を、軸を含む直交する2平面で切り出したもの。", ring, EX, q(0), +1, EY, q(0), +1);
  wedge("box-corner", "L 形の棒を2平面で切る", "L 形の棒を、縦の平面と斜めの平面で切った部分。", lbar, v3(q(1), q(-1), q(0)), q(0), +1, v3(q(1), q(1), q(1)), q(3), -1);
  inBox("sphere-box", "球を箱で切り抜く", "球のうち、箱の中にある部分。体積は、同じ形を解析曲面として既存のカーネルで計算した値と 13 桁一致します。", sphere, v3(q(-1, 2), q(-1), q(-2)), v3(q(1), q(1, 2), q(1, 2)));
  inBox("torus-box", "トーラスを箱で切り抜く", "管をまたぐ箱の中にある部分。体積 1.650108 は別の積分でも確かめた値です。", torus, v3(q(1), q(-1), q(-1)), v3(q(3), q(1), q(1)));
  inBox("vase-box", "壺を箱で切り抜く", "3次の輪郭の回転体のうち、箱の中にある部分。", vase, v3(q(-1, 2), q(-3), q(1, 2)), v3(q(3), q(1, 2), q(5, 2)));
  inBox("ring-box", "自由な輪郭の輪を箱で切り抜く", "重み付きの NURBS の回転体のうち、箱の中にある部分。", ring, v3(q(1), q(-2), q(-1)), v3(q(5), q(2), q(1)));
  ball("torus-bite", "トーラスを球でかじる", "トーラスから球を引いた形。球の中か外かの分類は厳密、体積は別の計算と照合しています。", torus, v3(q(2), q(0), q(1, 2)), q(3, 4), +1);
  ball("torus-core", "トーラスと中心の球", "トーラスのうち、中心に置いた半径 2 の球の中にある部分。切り口は緯線（円）になります。", torus, O, q(2), -1);
  ball("cyl-bite", "円柱の縁を球でかじる", "円柱の上の縁に中心を置いた球を引いた形。球は側面と上の蓋の両方を横切ります。", cyl, v3(q(1), q(0), q(2)), q(3, 4), +1);
  ball("lbar-ball", "L 形の棒と球", "L 形の棒のうち、内側の角に中心を置いた球の中にある部分。", lbar, v3(q(1), q(1), q(1, 2)), q(9, 10), -1);
  hole("lbar-hole", "L 形の棒に穴を開ける", "L 形の棒を、上下の蓋を突き抜ける円柱でくり抜いた形。穴は内側の角にかかっています。", lbar, Cylinder{v3(q(1), q(1), q(0)), EZ, q(1, 4)}, +1);
  hole("cyl-cross", "円柱に横穴を開ける", "円柱を、直交する細い円柱でくり抜いた形。切り口は 4 次の空間曲線です。", cyl, Cylinder{v3(q(0), q(0), q(1)), EX, q(1, 4)}, +1);
  hole("sphere-hole", "球に斜めの穴を開ける", "球を、中心を外れた斜めの円柱でくり抜いた形。球の内か外かの分類は厳密です。", sphere, Cylinder{v3(q(1, 3), q(-1, 4), q(1, 3)), v3(q(2), q(-2), q(1)), q(1, 4)}, +1);
  g_out << "\n]\n";
  return 0;
}
