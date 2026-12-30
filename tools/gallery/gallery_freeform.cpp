// gallery_freeform.cpp — examples for the viewer of Booleans of free-form solids (nurbs_boolean.hpp): the faces that an
// operation keeps, as triangles. Writes gallery/freeform/models.json (the page gallery/freeform/index.html reads it).
#include "geonel/exact/nurbs_csg.hpp"
#include <cstdio>
#include <fstream>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const V3 O = v3(q(0), q(0), q(0)), EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));
static NurbsCurve circleAt(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static NurbsSolid ball(const V3& c, const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return solidOfRevolution(NurbsCurve::make(2, k, p, w), c, EZ);
}
static NurbsSolid ring(const V3& centre, const V3& axis, const V3& e1, const Q& scale, int variant) {
  const long long px[2][6] = {{9, 13, 12, 8, 5, 6}, {8, 12, 13, 10, 6, 5}}, pz[2][6] = {{-3, -1, 3, 4, 1, -2}, {-2, -3, 1, 4, 3, 0}};
  std::vector<V3> prof; for (int i = 0; i < 8; ++i) prof.push_back(centre + e1 * (scale * q(px[variant][i % 6], 4)) + axis * (scale * q(pz[variant][i % 6], 4)));
  std::vector<Q> pk; for (int i = 0; i <= 10; ++i) pk.push_back(q(i));
  return solidOfRevolution(NurbsCurve::make(2, pk, prof), centre, axis);
}

typedef std::array<double, 2> P2;
static double area2(const std::vector<P2>& p) { double a = 0; for (size_t i = 0; i < p.size(); ++i) { const P2& u = p[i]; const P2& v = p[(i + 1) % p.size()]; a += u[0] * v[1] - v[0] * u[1]; } return a; }
// the part of a polygon on one side of a line (Sutherland-Hodgman; the cells are convex, the polygon need not be)
static std::vector<P2> clip(const std::vector<P2>& p, int axis, double bound, bool keepBelow) {
  std::vector<P2> out; const size_t n = p.size();
  for (size_t i = 0; i < n; ++i) {
    const P2& a = p[i]; const P2& b = p[(i + 1) % n]; const bool ia = keepBelow ? a[axis] <= bound : a[axis] >= bound, ib = keepBelow ? b[axis] <= bound : b[axis] >= bound;
    if (ia) out.push_back(a);
    if (ia != ib) { const double t = (bound - a[axis]) / (b[axis] - a[axis]); out.push_back({a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])}); }
  }
  return out;
}
static bool inTri(const P2& a, const P2& b, const P2& c, const P2& p) {
  const double d1 = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]), d2 = (c[0] - b[0]) * (p[1] - b[1]) - (c[1] - b[1]) * (p[0] - b[0]), d3 = (a[0] - c[0]) * (p[1] - c[1]) - (a[1] - c[1]) * (p[0] - c[0]);
  return d1 > 0 && d2 > 0 && d3 > 0;
}
static void earClip(std::vector<P2> p, std::vector<std::array<P2, 3>>& tris) {
  if (p.size() < 3) return; if (area2(p) < 0) std::reverse(p.begin(), p.end());
  for (int guard = 0; p.size() > 3 && guard < 100000; ++guard) {
    bool cut = false; const size_t n = p.size();
    for (size_t i = 0; i < n && !cut; ++i) {
      const P2& a = p[(i + n - 1) % n]; const P2& b = p[i]; const P2& c = p[(i + 1) % n];
      if ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) <= 1e-14) continue;
      bool empty = true; for (size_t j = 0; j < n && empty; ++j) if (j != i && j != (i + n - 1) % n && j != (i + 1) % n && inTri(a, b, c, p[j])) empty = false;
      if (!empty) continue;
      tris.push_back({a, b, c}); p.erase(p.begin() + i); cut = true;
    }
    if (!cut) { p.erase(p.begin()); }  // (a sliver without area: drop a point and go on)
  }
  if (p.size() == 3) tris.push_back({p[0], p[1], p[2]});
}

static std::ofstream g_out; static bool g_first = true;
static void nums(const std::vector<double>& v) {
  g_out << "["; char buf[32];
  for (size_t i = 0; i < v.size(); ++i) { std::snprintf(buf, sizeof buf, "%.3f", v[i]); double x = std::atof(buf); std::snprintf(buf, sizeof buf, "%g", x == 0 ? 0.0 : x); g_out << (i ? "," : "") << buf; }
  g_out << "]";
}
// what the page needs of a result, whichever function made it
struct ViewFace { int solid, patch; bool flipped; std::vector<P2> polygon; };
struct View { std::vector<std::vector<BezierPatch>> patches; std::vector<std::vector<char>> flip; std::vector<ViewFace> faces; size_t F = 0, E = 0, V = 0, S = 0; long long genus = 0; double volume = 0; int curves = 0; };
static View viewOf(const NurbsBoolean& B) { View v; for (int x = 0; x < 2; ++x) { v.patches.push_back(B.patches[x]); v.flip.push_back(B.flip[x]); } for (const TrimFace& f : B.faces) v.faces.push_back({f.solid, f.patch, f.flipped, f.polygon}); v.F = B.F; v.E = B.E; v.V = B.V; v.S = B.S; v.genus = B.genus; v.volume = B.volume; v.curves = B.curves; return v; }
static View viewOf(const NurbsCsg& C) { View v; v.patches = C.patches; v.flip = C.flip; for (const CsgFace& f : C.faces) v.faces.push_back({f.solid, f.patch, f.flipped, f.polygon}); v.F = C.F; v.E = C.E; v.V = C.V; v.S = C.S; v.genus = C.genus; v.volume = C.volume; v.curves = C.triples; return v; }
static void write(const char* id, const char* title, const char* caption, const char* group, const View& R, int grid) {
  using namespace nbool_detail;
  std::vector<double> pos, nrm, kind, face, lines;
  std::vector<std::vector<DPatch>> dp(R.patches.size()); for (size_t x = 0; x < R.patches.size(); ++x) for (const BezierPatch& p : R.patches[x]) dp[x].push_back(toD(p));
  auto point = [&](const ViewFace& f, const P2& st, double X[3], double N[3]) {
    double H[4], Hs[4], Ht[4]; evalD(dp[f.solid][f.patch], st[0], st[1], H, Hs, Ht);
    double S[3], T[3]; for (int c = 0; c < 3; ++c) { X[c] = H[c] / H[3]; S[c] = Hs[c] * H[3] - H[c] * Hs[3]; T[c] = Ht[c] * H[3] - H[c] * Ht[3]; }
    N[0] = S[1] * T[2] - S[2] * T[1]; N[1] = S[2] * T[0] - S[0] * T[2]; N[2] = S[0] * T[1] - S[1] * T[0];
    double l = std::sqrt(N[0] * N[0] + N[1] * N[1] + N[2] * N[2]); if (l < 1e-12) l = 1;
    const double sg = ((R.flip[f.solid][f.patch] != 0) != f.flipped) ? -1 : 1; for (int c = 0; c < 3; ++c) N[c] *= sg / l;
  };
  for (size_t fi = 0; fi < R.faces.size(); ++fi) {
    const ViewFace& f0 = R.faces[fi]; ViewFace f = f0; f.polygon.clear();
    // for display: drop points of the curves that are closer than 1/40 to the last one kept (the volume used them all)
    for (size_t k = 0; k < f0.polygon.size(); ++k) { const P2& x = f0.polygon[k]; const bool edge = x[0] == 0 || x[0] == 1 || x[1] == 0 || x[1] == 1;
      if (f.polygon.empty() || edge || std::hypot(x[0] - f.polygon.back()[0], x[1] - f.polygon.back()[1]) > 0.025) f.polygon.push_back(x); }
    const bool turn = (R.flip[f.solid][f.patch] != 0) != f.flipped;
    for (int i = 0; i < grid; ++i) {
      const std::vector<P2> col = clip(clip(f.polygon, 0, (double)i / grid, false), 0, (double)(i + 1) / grid, true);
      if (col.size() < 3) continue;
      for (int j = 0; j < grid; ++j) {
        const std::vector<P2> cell = clip(clip(col, 1, (double)j / grid, false), 1, (double)(j + 1) / grid, true);
        std::vector<std::array<P2, 3>> tris; earClip(cell, tris);
        for (auto t : tris) {
          if (turn) std::swap(t[1], t[2]);
          for (int k = 0; k < 3; ++k) { double X[3], N[3]; point(f, t[k], X, N); for (int c = 0; c < 3; ++c) { pos.push_back(X[c]); nrm.push_back(N[c]); } }
          kind.push_back(f.solid); face.push_back((double)fi);
        }
      }
    }
    for (size_t k = 0; k < f.polygon.size(); ++k) {  // the rim of the face: every step of the polygon, long ones (sides of the patch) in pieces that follow the surface
      const P2& u = f.polygon[k]; const P2& v = f.polygon[(k + 1) % f.polygon.size()]; const int parts = std::max(1, (int)std::ceil(std::hypot(v[0] - u[0], v[1] - u[1]) * 10));
      for (int e = 0; e < parts; ++e) { double A[3], B[3], N[3]; const P2 a{u[0] + (v[0] - u[0]) * e / parts, u[1] + (v[1] - u[1]) * e / parts}, c{u[0] + (v[0] - u[0]) * (e + 1) / parts, u[1] + (v[1] - u[1]) * (e + 1) / parts};
        point(f, a, A, N); point(f, c, B, N); for (double x : A) lines.push_back(x); for (double x : B) lines.push_back(x); }
    }
  }
  g_out << (g_first ? "[\n" : ",\n") << "{\"id\":\"" << id << "\",\"title\":\"" << title << "\",\"caption\":\"" << caption << "\",\"group\":\"" << group << "\"";
  char buf[256]; size_t fromB = 0; for (const ViewFace& f : R.faces) fromB += f.solid != 0;
  std::snprintf(buf, sizeof buf, ",\"faces\":%zu,\"cylFaces\":%zu,\"edges\":%zu,\"circles\":%d,\"vertices\":%zu,\"shells\":%zu,\"genus\":%lld,\"volume\":%.6f,\"triangles\":%zu", R.F, fromB, R.E, R.curves, R.V, R.S, R.genus, R.volume, pos.size() / 9);
  g_out << buf << ",\"pos\":"; nums(pos); g_out << ",\"nrm\":"; nums(nrm); g_out << ",\"kind\":"; nums(kind); g_out << ",\"face\":"; nums(face); g_out << ",\"lines\":"; nums(lines); g_out << "}";
  g_first = false;
  std::printf("%-26s faces=%zu shells=%zu genus=%lld vol=%.6f tris=%zu\n", id, R.F, R.S, R.genus, R.volume, pos.size() / 9); std::fflush(stdout);
}
static void three(const char* id, const char* what, const char* group, const NurbsSolid& A, const NurbsSolid& B, int grid = 6) {
  const std::vector<NurbsBoolean> v = booleanClosed(A, B, {Op::Difference, Op::Intersection, Op::Union});
  const char* suffix[3] = {"-diff", "-and", "-or"}; const char* jp[3] = {"差（A − B）", "積（A ∩ B）", "和（A ∪ B）"};
  for (int k = 0; k < 3; ++k) { const std::string i2 = std::string(id) + suffix[k], t2 = std::string(what) + " " + jp[k]; write(i2.c_str(), t2.c_str(), "区間演算の証明だけで求めた交線から組み立てた結果。線は残ったフェイスの縁（パッチの継ぎ目と交線）。", group, viewOf(v[k]), grid); }
}
int main(int argc, char** argv) {
  g_out.open(argc > 1 ? argv[1] : "gallery/freeform/models.json");
  const NurbsSolid r0 = ring(O, EZ, EX, q(1), 0);
  three("ring-ball", "自由曲面の輪と球", "自由曲面の輪（2 次の B スプラインの輪郭の回転体）", r0, ball(v3(q(5, 2), q(1, 5), q(3, 5)), q(1)));
  three("ring-torus", "自由曲面の輪とトーラス", "自由曲面の輪（2 次の B スプラインの輪郭の回転体）", r0, solidOfRevolution(circleAt(v3(q(5, 2), q(2), q(1, 7)), EY, EX, q(1, 2)), v3(q(5, 2), q(0), q(1, 7)), EX));
  three("ring-ring", "自由曲面の輪どうし（食い込む）", "自由曲面の輪どうし", r0, ring(v3(q(5, 4), q(0), q(1, 5)), EY, EX, q(7, 8), 1));
  three("ring-tilted", "自由曲面の輪どうし（軸が斜め）", "自由曲面の輪どうし", r0, ring(v3(q(1, 5), q(1, 7), q(1, 3)), v3(q(2, 3), q(1, 3), q(2, 3)), v3(q(1, 3), q(2, 3), q(-2, 3)), q(1), 1));
  const NurbsSolid tor = solidOfRevolution(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ);
  three("tori", "つながった 2 つのトーラス", "トーラスと球（NURBS のパッチとして）", tor, solidOfRevolution(circleAt(v3(q(2), q(2), q(1, 7)), EY, EX, q(1, 2)), v3(q(2), q(0), q(1, 7)), EX), 8);
  three("torus-ball", "トーラスと、管にかぶる球", "トーラスと球（NURBS のパッチとして）", tor, ball(v3(q(2), q(1, 5), q(1, 7)), q(1)), 8);
  // solids with caps: the caps are turned into fans of flat patches first
  { auto polyline = [&](const std::vector<V3>& p) { std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1)); return NurbsCurve::make(1, k, p); };
    const long long px[6] = {9, 13, 12, 8, 5, 6}, py[6] = {-3, -1, 3, 4, 1, -2}; std::vector<V3> prof; for (int i = 0; i < 8; ++i) prof.push_back(v3(q(px[i % 6], 4), q(py[i % 6], 4), q(0)));
    std::vector<Q> pk; for (int i = 0; i <= 10; ++i) pk.push_back(q(i));
    const NurbsSolid prism = extrusionSolid(NurbsCurve::make(2, pk, prof), v3(q(0), q(0), q(2)));
    three("prism-ball", "自由な輪郭の押し出しと、縁にかかる球", "蓋のある立体", prism, ball(v3(q(14, 5), q(1, 5), q(9, 5)), q(3, 4)), 8);
    const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
    three("cyl-ball", "円柱と、縁にかかる球", "蓋のある立体", cyl, ball(v3(q(4, 5), q(1, 7), q(9, 5)), q(3, 5)), 10);
    const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
    three("box-ball", "箱と、辺にかかる球", "蓋のある立体", box, ball(v3(q(9, 5), q(1), q(22, 5)), q(4, 5)), 10);
    // curves along seams: a face of the box lies in a plane through the axis, and holds a seam of the other solid
    auto boxAt = [&](const Q& x0, const Q& x1, const Q& y0, const Q& y1, const Q& z0, const Q& z1) { return extrusionSolid(polyline({v3(x0, y0, z0), v3(x1, y0, z0), v3(x1, y1, z0), v3(x0, y1, z0), v3(x0, y0, z0)}), v3(q(0), q(0), z1 - z0)); };
    three("seam-torus-box", "トーラスと、軸を通る面を持つ箱", "交線が継ぎ目に沿う配置", tor, boxAt(q(5, 4), q(3), q(0), q(3, 2), q(-1), q(1)), 8);
    three("seam-ring-box", "自由曲面の輪と、軸を通る面を持つ箱", "交線が継ぎ目に沿う配置", r0, boxAt(q(1, 4), q(4), q(0), q(2), q(-3), q(3)), 8); }
  // three solids at once (this is how a result is used again): the formula is evaluated on one arrangement of all three
  { const V3 c1 = v3(q(2), q(1, 5), q(1, 7)), c2 = v3(q(7, 4), q(1), q(1, 3)); const std::vector<NurbsSolid> S{tor, ball(c1, q(1)), ball(c2, q(4, 5))};
    const std::vector<NurbsCsg> v = booleanMany(S, std::vector<std::function<bool(unsigned)>>{[](unsigned b) { return b == 1; }, [](unsigned b) { return (b & 3) == 1 || (b & 4); }, [](unsigned b) { return b == 7; }});
    const char* cap = "3 つの立体を 1 回で配置して式を評価した結果（結果をもう一度演算に入れることに当たる）。3 枚の曲面が交わる点も証明つきで求めている。";
    write("three-diff", "(トーラス − 球 1) − 球 2", cap, "3 つの立体", viewOf(v[0]), 8); write("three-mixed", "(トーラス − 球 1) ∪ 球 2", cap, "3 つの立体", viewOf(v[1]), 8); write("three-and", "トーラス ∩ 球 1 ∩ 球 2", cap, "3 つの立体", viewOf(v[2]), 8); }
  g_out << "\n]\n"; g_out.close();
  return 0;
}
