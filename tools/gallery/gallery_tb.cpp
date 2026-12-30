// gallery_tb.cpp — the showcase of B-reps of trimmed faces (tb.hpp): results of cuts and Booleans of solids with
// tangent edges (rounded edges) and with free-form faces, as gallery/tb/models.json (the format of gallery/models.json,
// one model per line) for the viewer gallery/tb/index.html.
//
//   gallery_tb [out.json] [dir]     dir: every model is also kept there as <id>.step, written by tbWriteStep
//                                   (tb_step_out.hpp) - the files of samples/tb_out
//
// A tool of its own, not a part of tools/gallery/gallery.cpp: (1) gallery/models.json is at the size limit of where it is
// published (dashboard/README.md); (2) a program that includes tb_any.hpp includes patch_boolean.hpp with it, and that
// header gives boolean() the way through boxes (its last lines; detail::boxesFirst() of mixed.hpp): a torus less a
// ball then has 22 faces of NURBS patches instead of the 5 of the generic engine (the same solid; docs/DECISIONS.md,
// 2026-12-09), so the models of tools/gallery/gallery.cpp would change with these in the same file.
#include "geonel/exact/tb_step_out.hpp"
#include "geonel/exact/ops.hpp"
#include <cstdio>
#include <fstream>
#include <functional>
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
// ---- a B-rep of trimmed faces (tb.hpp): its display mesh (tb_mesh.hpp), in the format of the models above.
// The faces that pass smoothly into each other across a tangent edge get one number (one surface to the eye) and
// that edge is not drawn; the counts are those of the STEP file that tbWriteStep makes of the solid.
static std::string g_stepDir;  // (not empty: every model of trimmed faces is also kept there as <id>.step - the files of samples/tb_out)
static void emitTb(const char* id, const char* title, const char* caption, const char* group, const TbSolid& T, int n = 8) {
  const TbMesh M = tbMesh(T, n); const TbMeshCheck chk = tbMeshCheck(M); TbStepReport R; const std::string step = tbWriteStep(T, id, &R);
  if (!g_stepDir.empty()) std::ofstream(g_stepDir + "/" + id + ".step", std::ios::binary) << step;
  const size_t nt = M.tri.size() / 3, nF = T.faces.size();
  std::vector<int> grp(nF); for (size_t f = 0; f < nF; ++f) grp[f] = (int)f;
  auto root = [&](int f) { while (grp[(size_t)f] != f) f = grp[(size_t)f] = grp[(size_t)grp[(size_t)f]]; return f; };
  std::vector<int> faceOf(T.edges.size(), -1); size_t closed = 0, curved = 0;
  for (size_t f = 0; f < nF; ++f) for (const TbUse& u : T.faces[f].uses) if (tbTwin(T, u.edge) >= 0) faceOf[(size_t)u.edge] = (int)f;
  for (size_t e = 0; e < T.edges.size(); ++e) { const int t = tbTwin(T, (int)e); if (t > (int)e && faceOf[e] >= 0 && faceOf[(size_t)t] >= 0) { const int a = root(faceOf[e]), b = root(faceOf[(size_t)t]); grp[(size_t)std::max(a, b)] = std::min(a, b); } }
  std::vector<char> isCurved(nF, 0);
  for (size_t f = 0; f < nF; ++f) { const auto& S = T.surfaces[(size_t)T.faces[f].surf]; isCurved[f] = !(S.size() == 1 && nbool_detail::flatPatch(S[0]).flat); curved += isCurved[f]; }
  // the normals: of the triangles, summed per point within one smooth group of faces
  auto P = [&](int i) { return std::array<double, 3>{M.pos[(size_t)i * 3], M.pos[(size_t)i * 3 + 1], M.pos[(size_t)i * 3 + 2]}; };
  std::map<std::pair<int, int>, std::array<double, 3>> sum; std::vector<std::array<double, 3>> tn(nt);
  for (size_t t = 0; t < nt; ++t) { const auto a = P(M.tri[t * 3]), b = P(M.tri[t * 3 + 1]), c = P(M.tri[t * 3 + 2]);
    const double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
    tn[t] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
    for (int k = 0; k < 3; ++k) { auto& s = sum[{root(M.face[t]), M.tri[t * 3 + (size_t)k]}]; for (size_t d = 0; d < 3; ++d) s[d] += tn[t][d]; } }
  std::vector<double> pos, nrm, kind, face, lines;
  for (size_t t = 0; t < nt; ++t) { const int g = root(M.face[t]);
    for (int k = 0; k < 3; ++k) { const auto p = P(M.tri[t * 3 + (size_t)k]); std::array<double, 3> s = isCurved[(size_t)M.face[t]] ? sum[{g, M.tri[t * 3 + (size_t)k]}] : tn[t];
      const double l = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]); for (size_t d = 0; d < 3; ++d) { pos.push_back(p[d]); nrm.push_back(l > 0 ? s[d] / l : 0); } }
    kind.push_back(isCurved[(size_t)M.face[t]]); face.push_back(g); }
  // the edges (not those where two faces touch)
  { tb_detail::Ctx C(T); std::vector<char> used(T.edges.size(), 0); for (const TbFace& F : T.faces) for (const TbUse& u : F.uses) used[(size_t)u.edge] = 1;
    for (size_t e = 0; e < T.edges.size(); ++e) { if (!used[e] || tbTwin(T, (int)e) >= 0) continue; closed += T.edges[e].closed;
      tbout_detail::Samples S = tbout_detail::sampleEdge(C, T.edges[e], 0.05); for (int g = 0; g < 3 && S.P.size() < 9; ++g) tbout_detail::halveAll(S);
      for (size_t i = 0; i + 1 < S.P.size(); ++i) for (size_t j = 0; j < 2; ++j) for (size_t d = 0; d < 3; ++d) lines.push_back(S.P[i + j][d]); } }
  // shells and handles, from the mesh: V - E + F = 2 (shells - handles)
  std::vector<int> par(M.pos.size() / 3); for (size_t i = 0; i < par.size(); ++i) par[i] = (int)i;
  auto rp = [&](int i) { while (par[(size_t)i] != i) i = par[(size_t)i] = par[(size_t)par[(size_t)i]]; return i; };
  std::vector<char> on(par.size(), 0); for (int i : M.tri) on[(size_t)i] = 1;
  for (size_t t = 0; t < nt; ++t) for (size_t k = 1; k < 3; ++k) par[(size_t)rp(M.tri[t * 3 + k])] = rp(M.tri[t * 3]);
  long long V = 0, shells = 0; for (size_t i = 0; i < par.size(); ++i) if (on[i]) { ++V; shells += rp((int)i) == (int)i; }
  const long long genus = shells - (V - (long long)(nt * 3 / 2) + (long long)nt) / 2;
  g_out << (g_first ? "[\n" : ",\n") << "{\"id\":\"" << id << "\",\"title\":\"" << title << "\",\"caption\":\"" << caption << "\",\"group\":\"" << group << "\"";
  char buf[256]; const double vol = tbVolume(T).mean();
  std::snprintf(buf, sizeof buf, ",\"faces\":%zu,\"cylFaces\":%zu,\"edges\":%zu,\"circles\":%zu,\"vertices\":%zu,\"shells\":%lld,\"genus\":%lld,\"volume\":%.6f,\"triangles\":%zu", R.faces, curved, R.edges, closed, R.vertices, shells, genus, vol, nt);
  g_out << buf << ",\"pos\":"; nums(pos); g_out << ",\"nrm\":"; nums(nrm, "%.2f"); g_out << ",\"kind\":"; nums(kind); g_out << ",\"face\":"; nums(face); g_out << ",\"lines\":"; nums(lines); g_out << "}";
  g_first = false;
  std::printf("%-22s faces=%zu tris=%zu closed=%d forced=%zu vol=%.6f meshVol=%.6f (as a STEP file: %zu faces, %zu edges, %zu splines off by %.1e of the size)\n", id, nF, nt, (int)chk.closed, M.forced, vol, chk.volume, R.faces, R.edges, R.curves[3], R.splineError / R.size);
}
// the block [-1, 1]^2 from z = 0 up to the paraboloid z = 2 - (x^2 + y^2) / 2, as a STEP file: the lid is a B-spline
// surface, its four edges with the sides are parabolas (the solid of tests/exact/tests_tb_any.cpp)
static std::string paraboloidBlockStep() {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('hand.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n"; int next = 1;
  typedef std::array<double, 3> P3;
  auto add = [&](const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; };
  auto ref = [](int i) { return "#" + std::to_string(i); };
  auto num = [](double v) { char b[40]; std::snprintf(b, sizeof b, "%.17g", v); std::string s = b; if (s.find_first_of(".eEn") == std::string::npos) s += "."; return s; };
  auto pt = [&](const P3& x) { return add("CARTESIAN_POINT('',(" + num(x[0]) + "," + num(x[1]) + "," + num(x[2]) + "))"); };
  auto dr = [&](const P3& x) { const double l = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]); return add("DIRECTION('',(" + num(x[0] / l) + "," + num(x[1] / l) + "," + num(x[2] / l) + "))"); };
  auto vertex = [&](const P3& p) { return add("VERTEX_POINT(''," + ref(pt(p)) + ")"); };
  auto edge = [&](int v0, int v1, int c) { return add("EDGE_CURVE(''," + ref(v0) + "," + ref(v1) + "," + ref(c) + ",.T.)"); };
  auto line = [&](const P3& a, const P3& b) { const int p = pt(a), d = dr(P3{b[0] - a[0], b[1] - a[1], b[2] - a[2]}), v = add("VECTOR(''," + ref(d) + ",1.)"); return add("LINE(''," + ref(p) + "," + ref(v) + ")"); };
  auto bezier = [&](const P3& a, const P3& b, const P3& c) { const int i = pt(a), j = pt(b), k = pt(c); return add("B_SPLINE_CURVE_WITH_KNOTS('',2,(" + ref(i) + "," + ref(j) + "," + ref(k) + "),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)"); };
  auto plane = [&](const P3& o, const P3& n) { const int a = pt(o), b = dr(n), c = dr(std::fabs(n[2]) > 0.5 ? P3{1, 0, 0} : P3{-n[1], n[0], 0}); return add("PLANE(''," + ref(add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")")) + ")"); };
  auto face = [&](int surf, const std::vector<std::pair<int, bool>>& loop) { std::string es; for (const auto& u : loop) es += (es.empty() ? "" : ",") + ref(add("ORIENTED_EDGE('',*,*," + ref(u.first) + (u.second ? ",.T.)" : ",.F.)")));
    const int el = add("EDGE_LOOP('',(" + es + "))"); return add("ADVANCED_FACE('',(" + ref(add("FACE_OUTER_BOUND(''," + ref(el) + ",.T.)")) + ")," + ref(surf) + ",.T.)"); };
  const double X[4] = {-1, 1, 1, -1}, Y[4] = {-1, -1, 1, 1}; int vb[4], vt[4], eb[4], et[4], ev[4]; P3 b[4], t[4];
  for (int i = 0; i < 4; ++i) { b[i] = P3{X[i], Y[i], 0}; t[i] = P3{X[i], Y[i], 1}; vb[i] = vertex(b[i]); vt[i] = vertex(t[i]); }
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; eb[i] = edge(vb[i], vb[j], line(b[i], b[j])); ev[i] = edge(vb[i], vt[i], line(b[i], t[i])); et[i] = edge(vt[i], vt[j], bezier(t[i], P3{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 2}, t[j])); }
  int lid; { const double G[3] = {-2, 0, 2}, S[3] = {4, -4, 4}; std::string rows;
    for (int i = 0; i < 3; ++i) { std::string row; for (int j = 0; j < 3; ++j) row += (row.empty() ? "" : ",") + ref(pt(P3{G[i], G[j], 2 - (S[i] + S[j]) / 2})); rows += (rows.empty() ? "(" : ",(") + row + ")"; }
    lid = add("B_SPLINE_SURFACE_WITH_KNOTS('',2,2,(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.)"); }
  std::vector<int> faces{face(plane(P3{0, 0, 0}, P3{0, 0, -1}), {{eb[3], false}, {eb[2], false}, {eb[1], false}, {eb[0], false}}), face(lid, {{et[0], true}, {et[1], true}, {et[2], true}, {et[3], true}})};
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; faces.push_back(face(plane(b[i], P3{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 0}), {{eb[i], true}, {ev[j], true}, {et[i], false}, {ev[i], false}})); }
  std::string fs; for (int f : faces) fs += (fs.empty() ? "" : ",") + ref(f);
  add("MANIFOLD_SOLID_BREP('hand'," + ref(add("CLOSED_SHELL('',(" + fs + "))")) + ")");
  return out + "ENDSEC;\nEND-ISO-10303-21;\n";
}
// the models of trimmed faces: results of operations that only the B-rep of trimmed faces solves
static int tbModels() {
  int refused = 0;
  const char* G = "トリムされた面の B-rep（TB）";
  auto asTb = [](const MixedSolid& m) { TbSolid T; std::string why; if (!tbOfMixed(m, T, why)) throw BoolError("unsupported", "gallery: " + why); return T; };
  auto vertexAt = [](const MixedSolid& m, double x, double y, double z) { for (size_t i = 0; i < m.verts.size(); ++i) if (std::fabs(m.verts[i].p[0] - x) + std::fabs(m.verts[i].p[1] - y) + std::fabs(m.verts[i].p[2] - z) < 1e-9) return (int)i; return -1; };
  auto tried = [&](const char* id, const std::function<void()>& f) { try { f(); } catch (const std::exception& e) { ++refused; std::printf("%-22s NOT MADE: %s\n", id, e.what()); } };
  tried("tb-round-less-box", [&]() {  // tangent edges: a box with a rounded edge, less a box over one of the two edges where the faces touch
    const MixedSolid B = toMixed(box(0, 0, 0, 4, 3, 2)); const TbSolid T = asTb(filletEdge(B, vertexAt(B, 0, 0, 0), vertexAt(B, 0, 0, 2), q(1)));
    emitTb("tb-round-less-box", "辺を丸めた箱から、箱を引く", "辺を丸めた箱（丸みの面は、両隣の平らな面に接してつながります）の側面を、接している辺をまたぐ位置で箱で切り欠いたもの。面が接してつながる立体の演算です。", G,
           tbBoolean(T, tbBox(V3(q(-1), q(1, 2), q(1, 2)), V3(q(1, 3), q(7, 4), q(3, 2))), Op::Difference));
  });
  tried("tb-countersink-cut", [&]() {  // a hexagonal block with a countersunk hole, cut in two
    const double PI = std::acos(-1.0); std::vector<std::pair<Q, Q>> hex;
    for (int i = 0; i < 6; ++i) hex.push_back({Q::fromDouble(3 * std::cos(PI * i / 3)), Q::fromDouble(3 * std::sin(PI * i / 3))});
    const V3 Z(q(0), q(0), q(1)), O(q(0), q(0), q(0));
    MixedSolid m = boolean(toMixed(makePrism({hex}, q(0), q(2))), CylinderSolid{Cylinder{O, Z, q(9, 16)}, q(-1), q(3)}, Op::Difference);
    m = boolean(m, ConeSolid{Cone{V3(q(0), q(0), q(1, 2)), Z, q(1)}, q(0), q(3)}, Op::Difference);
    emitTb("tb-countersink-cut", "皿もみの六角ブロックを切る", "六角柱に穴と皿もみ（円錐の面）を入れ、斜めの平面で 2 つに切った片方。切り口には、円柱の楕円と円錐の双曲線が出ます。", G,
           tbCut(asTb(m), V3(q(3), q(1), q(1)), q(2))[0]);
  });
  // a free-form face: the block under a paraboloid
  auto block = []() { const std::vector<TbRead> rs = tbSolidsOfStepAny(paraboloidBlockStep()); if (rs.size() != 1 || !rs[0].ok) throw BoolError("unsupported", "gallery: the block under a paraboloid is not read"); return rs[0].solid; };
  tried("tb-freeform-cut", [&]() { const TbSolid P = block();
    emitTb("tb-freeform-cut", "自由曲面のふたを持つ立体を切る", "上の面が自由曲面（B スプライン曲面）の立体を、斜めの平面で切った下側。切り口の縁は、自由曲面と平面の交線です。", G, tbCut(P, V3(q(1), q(2), q(5)), q(5))[0], 24);
  });
  tried("tb-freeform-less-box", [&]() { const TbSolid P = block();
    emitTb("tb-freeform-less-box", "自由曲面のふたを持つ立体から、箱を引く", "同じ立体に、上から四角いくぼみを入れたもの。箱の面と自由曲面の交線が、くぼみの口の辺になります。", G,
           tbBoolean(P, tbBox(V3(q(-1, 2), q(-2, 5), q(1, 2)), V3(q(1, 2), q(3, 5), q(3))), Op::Difference), 24);
  });
  tried("tb-shaft-rim-quarter", [&]() {  // closed tangent edges: a shaft with a rounded rim, less a box over a quarter of it
    MixedSolid s = toMixed(zcyl(q(0), q(0), q(4), q(0), q(3))); int rim = -1;
    for (size_t i = 0; i < s.conics.size(); ++i) if (std::fabs(s.conics[i].center[2].toDouble() - 3) < 1e-12) rim = (int)i;
    emitTb("tb-shaft-rim-quarter", "縁を丸めた軸の 4 分の 1 を切り取る", "円柱の上の縁を丸め（トーラスの面が、円柱と上の平面の両方に接します）、箱で 4 分の 1 を切り取ったもの。切り口に、丸みの断面（円弧）が見えます。", G,
           tbBoolean(asTb(filletRim(s, rim, q(1, 2))), tbBox(V3(q(1, 7), q(1, 7), q(-1)), V3(q(5), q(5), q(5))), Op::Difference));
  });
  return refused;
}

int main(int argc, char** argv) {
  g_out.open(argc > 1 ? argv[1] : "gallery/tb/models.json"); if (!g_out) { std::printf("no file to write\n"); return 1; }
  if (argc > 2) g_stepDir = argv[2];
  const int refused = tbModels();
  g_out << "\n]\n";
  return refused ? 1 : 0;  // (a model that is not made is said above: the gallery is not whole)
}
