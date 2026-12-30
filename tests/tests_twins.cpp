// tests_fast_twins — what the entrance does not measure twice (fvol::Twins, fentry::volumeIn, Memo::fine in fb_volume.hpp and fb_entry.hpp),
// and the ways of counting that were made shorter without changing a digit (Knots::basisTo, Surf::evalB1, fin::decimal).
//   twins: a solid written and read back is the same in every face, and its volume is that of measuring it anew; the same with one thing changed
//          by little (a surface, an edge, its ends, a border, a side) must be measured anew wherever that changes the face
//   shorter: the ways of drawing an edge and of turning a matrix that leave out what changes nothing say what the long ways say, to the last bit
//   onto:  a point is put back on two surfaces without angles (Surf::footPlain): as near to both as with them, and the same point; where they touch, on an axis, by the tip of a cone
//   text:  a file of the result with one number changed is told to be another solid with twins just as without them
#include "fast/fb_entry.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_prim.hpp"
#include "fast/fb_reface.hpp"
#include <cstdio>
#include <functional>
#include <random>
using namespace fb;

static long long g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& what) { ++g_n; if (!c) { ++g_bad; if (g_bad < 100) std::printf("FAILED %s\n", what.c_str()); } }
static std::mt19937_64 g_r(20261227);
static double rnd(double a, double b) { return a + (b - a) * std::uniform_real_distribution<double>(0, 1)(g_r); }
static size_t pick(size_t n) { return (size_t)(g_r() % n); }
static P3 dir() { for (;;) { const P3 p{rnd(-1, 1), rnd(-1, 1), rnd(-1, 1)}; if (norm(p) > 0.2 && norm(p) <= 1) return unit(p); } }
static Frame at(double x, double y, double z) { Frame f; f.o = {x, y, z}; return f; }
static Frame tilted(double x, double y, double z) { Frame f; f.o = {x, y, z}; f.z = dir(); f.x = unit(cross(f.z, dir())); f.y = cross(f.z, f.x); return f; }

struct Case { std::string name; Solid s; };
static std::vector<Case> cases() {
  std::vector<Case> L; auto add = [&](const char* n, const Solid& s) { L.push_back({n, s}); };
  auto cut = [&](const char* n, const Solid& a, const Solid& b, Op op) { try { add(n, fastBoolean(a, b, op)); } catch (const FastError& e) { ok(false, std::string(n) + ": " + e.what()); } };
  const Solid box = makeBox({0, 0, 0}, {3, 2, 1}); std::array<double, 16> h{}; for (size_t i = 0; i < 16; ++i) h[i] = 1 + 0.2 * std::sin(1.7 * (double)i); const Solid bumpy = makeBumpy(at(0, 0, 0), 3, 3, h);
  add("box", box); add("cylinder", makeCylinder(tilted(1, 2, 3), 0.7, 2)); add("cone", makeCone(tilted(0, 0, 0), 1, 0.4, 2)); add("sphere", makeSphere(tilted(4, 1, 0), 1.3)); add("torus", makeTorus(tilted(0, 1, 0), 2, 0.5)); add("bumpy", bumpy); add("ellipsoid", makeEllipsoid(at(0, 0, 0), 1, 2, 1.5));
  cut("box - cylinder", box, makeCylinder(at(1, 1, -1), 0.4, 3), Op::Difference); cut("box - sphere", box, makeSphere(at(3, 2, 1), 0.6), Op::Difference); cut("box + cone", box, makeCone(tilted(1.5, 1, 0.5), 0.5, 0.2, 2), Op::Union);
  cut("torus - box", makeTorus(at(0, 0, 0), 2, 0.5), makeBox({0, 0, -1}, {4, 4, 1}), Op::Difference); cut("bumpy - cylinder", bumpy, makeCylinder(at(1.4, 1.6, -1), 0.5, 5), Op::Difference); cut("bumpy - box", bumpy, makeBox({-1, 1.3, -1}, {1.2, 4, 5}), Op::Difference); cut("cylinder * cylinder", makeCylinder(at(0, 0, -2), 1, 4), makeCylinder(tilted(0, 0, 0), 0.8, 4), Op::Intersection);
  return L; }

// written another way than it was: a curve fitted to a chain, a cone that narrows along its axis (turned round in the file)
static bool chained(const Solid& S, const Face& f) { if (f.s.kind == Surf::Cone && f.s.r2 < 0) return true; for (const Ring& r : f.rings) for (const Half& h : r.h) if (S.e[(size_t)h.e].c.kind == Curve::Chain) return true; return false; }
static Middle whole(const Solid& S) { return middle({&S}); }

static void twins() {
  size_t faces = 0, met = 0, changed = 0, told = 0; std::map<std::string, std::array<int, 2>> by;
  for (const Case& C : cases()) { const Solid& S = C.s;
    for (double metres : {0.001, 0.0254}) { Solid Q = S; Q.unitInMetres = metres; Q.unit = metres == 0.001 ? "millimetre" : "inch"; const Middle M = whole(Q); const std::string t = writeStepFast(Q, {}); const std::vector<StepSolid> v = readStepFast(t); ok(v.size() == 1 && v[0].ok, C.name + ": read back"); if (v.size() != 1 || !v[0].ok) continue; const Solid& R = v[0].s;
      const double k = fentry::inMillimetres(metres); const fvol::Twins T({&Q}, k, M.size);
      size_t plain = 0; for (const Face& f : Q.f) plain += !chained(Q, f); for (const Face& f : R.f) { ++faces; met += T.of(R, f).second != nullptr; }
      if (plain == Q.f.size() && Q.f.size() < 30) for (const Face& f : R.f) { bool edge = false; for (const Ring& r : f.rings) edge = edge || !r.h.empty(); if (edge) ok(T.of(R, f).second != nullptr, C.name + ": a face written and read back is not known again"); }
      // the volume: with twins, and measured anew
      double with, anew, first; { const fvol::Memo own(true); first = volumeFrom(Q, M.c, M.size); const fentry::Like like(T); with = fentry::volumeIn(R, metres, M.c, M.size); } { const fvol::Memo own(true); anew = fentry::volumeIn(R, metres, M.c, M.size); }
      ok(std::fabs(with - anew) <= 1e-11 * M.size * M.size * M.size && std::fabs(with - first) <= 1e-9 * M.size * M.size * M.size, C.name + ": the volume with twins " + std::to_string(with) + ", anew " + std::to_string(anew));
      if (metres != 0.001) continue;
      // one thing changed: what that changes is measured anew
      for (int turn = 0; turn < 60; ++turn) { Solid X = R; const double d = std::pow(10.0, rnd(-9, -2)) * M.size; const int kind = turn % 6; if ((kind == 1 || kind == 2) && X.e.empty()) continue; std::vector<int> hit; std::string what;  // hit: the faces that are others now
        if (kind == 0) { what = "surface"; const int f = (int)pick(X.f.size()); Surf& s = X.f[(size_t)f].s; if (s.kind == Surf::BSpline) { s.cp[pick(s.cp.size())] = s.cp[pick(s.cp.size())] + dir() * d; } else if (s.kind == Surf::Plane) s.f.o = s.f.o + s.f.z * d; else s.r += d; hit.push_back(f); }
        else if (kind == 1) { what = "edge"; const size_t e = pick(X.e.size()); Curve& c = X.e[e].c; if (c.kind == Curve::BSpline) for (P3& p : c.cp) p = p + dir() * d; else { P3 n = dir(); if (c.kind == Curve::Line) n = unit(cross(c.f.x, n)); c.f.o = c.f.o + n * d; } for (size_t f = 0; f < X.f.size(); ++f) for (const Ring& r : X.f[f].rings) for (const Half& h : r.h) if (h.e == (int)e) { hit.push_back((int)f); break; } }
        else if (kind == 2) { what = "end"; const size_t e = pick(X.e.size()); Edge& E = X.e[e]; if (E.v0 == E.v1) continue; const double was = E.t1 - E.t0; E.t1 -= 1e-3 * was; for (size_t f = 0; f < X.f.size(); ++f) for (const Ring& r : X.f[f].rings) for (const Half& h : r.h) if (h.e == (int)e) { hit.push_back((int)f); break; } }
        else if (kind == 3) { what = "side"; const int f = (int)pick(X.f.size()); X.f[(size_t)f].flip = !X.f[(size_t)f].flip; hit.push_back(f); }
        else if (kind == 4) { what = "border left out"; const int f = (int)pick(X.f.size()); if (X.f[(size_t)f].rings.size() < 2) continue; X.f[(size_t)f].rings.pop_back(); hit.push_back(f); }
        else { what = "border turned"; const int f = (int)pick(X.f.size()); if (X.f[(size_t)f].rings.empty() || X.f[(size_t)f].rings[0].h.empty()) continue; std::vector<Half>& h = X.f[(size_t)f].rings[0].h; std::reverse(h.begin(), h.end()); for (Half& x : h) x.rev = !x.rev; if (fvol::keyOf(X, X.f[(size_t)f]) == fvol::keyOf(R, R.f[(size_t)f])) continue; hit.push_back(f); }  // (along a seam and back is the same, turned)
        std::sort(hit.begin(), hit.end()); hit.erase(std::unique(hit.begin(), hit.end()), hit.end()); auto& n = by[what]; for (int f : hit) { ++changed; ++n[0]; if (T.of(X, X.f[(size_t)f]).second) { ok(false, C.name + ": a face is taken for the one before the change (" + what + ", " + std::to_string(d / M.size) + " of the size)"); } else { ++told; ++n[1]; ++g_n; } } } } }
  std::printf("twins: %zu faces read back, %zu known again; %zu changed, %zu told apart\n", faces, met, changed, told); for (const auto& x : by) std::printf("  %-16s %5d %5d\n", x.first.c_str(), x.second[0], x.second[1]); ok(changed > 500, "too few changes were tried"); }

// what the entrance says of a text: read, one solid, the volume that was wanted
static std::string said(const std::string& t, const Solid& Q, const Middle& M, double want, size_t nf, bool like) {
  const fvol::Memo own(true); const fvol::Twins T({&Q}, 1, M.size); std::unique_ptr<fentry::Like> l; if (like) { volumeFrom(Q, M.c, M.size); l.reset(new fentry::Like(T)); } size_t n = 0; double v = 0;
  try { for (StepSolid& s : readStepFast(t)) { if (!s.ok) return "read: " + s.why; const std::string x = fcheck::oneSolidFault(s.s); if (!x.empty()) return "one solid: " + x; n += s.s.f.size(); v += fentry::volumeIn(s.s, 0.001, M.c, M.size); } } catch (const FastError& e) { return std::string("read: ") + e.what(); }
  return n != nf ? "faces" : std::fabs(v - want) <= 1e-7 * want ? "" : "volume"; }
static void text() {
  size_t tried = 0, seen = 0, seenAnew = 0; for (const Case& C : cases()) { Solid Q = C.s; Q.unitInMetres = 0.001; Q.unit = "millimetre"; const Middle M = whole(Q); WriteReport rep; const std::string t = writeStepFast(Q, {}, &rep); const double want = volumeFrom(Q, M.c, M.size);
    ok(said(t, Q, M, want, rep.faces, true).empty(), C.name + ": the good text is refused");
    std::vector<size_t> at; const size_t data = t.find("DATA;"); for (const char* w : {"CARTESIAN_POINT(", "DIRECTION(", "CYLINDRICAL_SURFACE(", "CIRCLE(", "SPHERICAL_SURFACE(", "TOROIDAL_SURFACE(", "CONICAL_SURFACE("}) for (size_t i = t.find(w, data); i != std::string::npos; i = t.find(w, i + 1)) at.push_back(i); if (at.empty()) continue;
    for (int turn = 0; turn < 24; ++turn) { const size_t i = at[pick(at.size())], e = t.find(';', i); std::vector<size_t> num; for (size_t j = i; j < e; ++j) if (t[j] == '.' ) num.push_back(j); if (num.empty()) continue; size_t a = num[pick(num.size())], b = a; while (a > i && (std::isdigit((unsigned char)t[a - 1]) || t[a - 1] == '-')) --a; while (b < e && t[b] != ',' && t[b] != ')') ++b;
      const double x = std::strtod(t.substr(a, b - a).c_str(), nullptr), y = x + (pick(2) ? 1 : -1) * std::pow(10.0, rnd(-6, -1)) * M.size; char m[40]; std::snprintf(m, sizeof m, "%.15E", y); const std::string u = t.substr(0, a) + m + t.substr(b); ++tried;
      const std::string p = said(u, Q, M, want, rep.faces, true), q = said(u, Q, M, want, rep.faces, false); seen += !p.empty(); seenAnew += !q.empty(); ok(p == q, C.name + ": with twins \"" + p + "\", without \"" + q + "\""); } }
  std::printf("text: %zu files with one number changed, %zu refused with twins, %zu without\n", tried, seen, seenAnew); ok(tried > 200 && seen > 50, "too few files were refused to tell anything"); }

static void counting() {
  long long n = 0; for (int turn = 0; turn < 200000; ++turn) { uint64_t m = g_r(); const int digits = 1 + (int)pick(19); uint64_t top = 1; for (int i = 0; i < digits; ++i) top *= 10; m %= top; if (turn % 5 == 0) m = ((uint64_t)1 << 53) + pick(9) - 4; const int ex = (int)pick(50) - 28; n += fin::decimal(m, ex) != fin::decimalLong(m, ex); }
  ok(n == 0, "numbers read: " + std::to_string(n) + " are not what long double gives");
  for (int deg = 1; deg <= 8; ++deg) { Knots K; K.deg = deg; for (int i = 0; i <= deg; ++i) K.t.push_back(0); double t = 0; for (int i = 0; i < 6; ++i) { t += rnd(0.1, 1); for (int j = 0; j < (i % 2 && deg > 1 ? 2 : 1); ++j) K.t.push_back(t); } for (int i = 0; i <= deg; ++i) K.t.push_back(t + 1);
    for (int turn = 0; turn < 500; ++turn) { const double u = rnd(0, t + 1); const int s = K.span(u); double A[3][26] = {}, B[3][26] = {}, Z[3][26] = {}; K.basisTo<2>(s, u, A); K.basisTo<1>(s, u, B); K.basisTo<0>(s, u, Z); double sum = 0, d = 0; bool same = true; for (int k = 0; k <= deg; ++k) { sum += A[0][k]; d += A[1][k]; same = same && A[0][k] == B[0][k] && A[1][k] == B[1][k] && A[0][k] == Z[0][k]; } ok(same && std::fabs(sum - 1) < 1e-13 && std::fabs(d) < 1e-9, "the basis of degree " + std::to_string(deg)); } }
  const Solid E = makeEllipsoid(at(0, 0, 0), 1, 2, 1.5); std::array<double, 16> h{}; for (size_t i = 0; i < 16; ++i) h[i] = 1 + 0.2 * std::cos(2.3 * (double)i); const Solid W = makeBumpy(at(0, 0, 0), 3, 3, h);
  for (const Solid* S : {&E, &W}) for (const Face& f : S->f) if (f.s.kind == Surf::BSpline) for (int turn = 0; turn < 2000; ++turn) { const double u = rnd(f.s.ku.lo(), f.s.ku.hi()), v = rnd(f.s.kv.lo(), f.s.kv.hi()); P3 a[5], b[2]; const P3 p = f.s.evalB(u, v, a), q = f.s.evalB1(u, v, b), r = f.s.evalB(u, v, nullptr); auto eq = [](const P3& x, const P3& y) { return x.x == y.x && x.y == y.y && x.z == y.z; }; ok(eq(p, q) && dist(p, r) < 1e-14 * (1 + norm(p)) && eq(a[0], b[0]) && eq(a[1], b[1]), "a point of a free form with one derivative, with two and with none"); } }

static bool bits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }
static bool bits(const P3& a, const P3& b) { return bits(a.x, b.x) && bits(a.y, b.y) && bits(a.z, b.z); }
static bool bits(const Curve& a, const Curve& b) { bool g = a.kind == b.kind && bits(a.f.o, b.f.o) && bits(a.f.x, b.f.x) && bits(a.f.y, b.f.y) && bits(a.f.z, b.f.z) && bits(a.r, b.r) && a.cp.size() == b.cp.size() && a.k.t.size() == b.k.t.size(); for (size_t i = 0; g && i < a.cp.size(); ++i) g = bits(a.cp[i], b.cp[i]); for (size_t i = 0; g && i < a.k.t.size(); ++i) g = bits(a.k.t[i], b.k.t[i]); return g; }
// fin::eigen without its way out: all the turns, whatever they still change
static void allTurns(double A[3][3], double V[3][3]) {
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) V[i][j] = i == j;
  for (int sw = 0; sw < 60; ++sw) { double off = 0, di = 0; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) (i == j ? di : off) += A[i][j] * A[i][j]; if (off <= 1e-34 * di || off == 0) break;
    for (int p = 0; p < 3; ++p) for (int q = p + 1; q < 3; ++q) { if (A[p][q] == 0) continue; const double th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = (th >= 0 ? 1 : -1) / (std::fabs(th) + std::sqrt(th * th + 1)), c = 1 / std::sqrt(t * t + 1), s = t * c;
      for (int k = 0; k < 3; ++k) { const double a = A[k][p], b = A[k][q]; A[k][p] = c * a - s * b; A[k][q] = s * a + c * b; } for (int k = 0; k < 3; ++k) { const double a = A[p][k], b = A[q][k]; A[p][k] = c * a - s * b; A[q][k] = s * a + c * b; } for (int k = 0; k < 3; ++k) { const double a = V[k][p], b = V[k][q]; V[k][p] = c * a - s * b; V[k][q] = s * a + c * b; } } } }
static void shorter() {
  int bad = 0; for (int turn = 0; turn < 20000; ++turn) { const P3 a = dir(), b = turn % 3 ? dir() : unit(cross(a, dir())), c = turn % 5 ? P3{} : dir(); double A[3][3] = {}, B[3][3], V[3][3], W[3][3]; for (const P3& n : {a, b, c}) { const double w[3] = {n.x, n.y, n.z}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[i][j] += w[i] * w[j]; } std::memcpy(B, A, sizeof A); double K[3][3], Q[3][3]; std::memcpy(K, A, sizeof A); fin::eigen<3>(A, V); allTurns(B, W); if (std::memcmp(A, B, sizeof A) || std::memcmp(V, W, sizeof V)) ++bad;
    for (int again = 0; again < 2; ++again) { double k[3][3]; std::memcpy(k, K, sizeof K); freface::Maker::turned(k, Q); if (std::memcmp(k, B, sizeof k) || std::memcmp(Q, W, sizeof Q)) ++bad; } }
  ok(bad == 0, "eigenvectors: " + std::to_string(bad) + " are not those of all the turns");
  bad = 0; for (int turn = 0; turn < 20000; ++turn) { const double x = rnd(-1, 1) * std::pow(10.0, rnd(-9, 4)); double c, s; cosSin(x, c, s); const Slant k = slantOf(x), l = slantOf(x); if (!bits(c, std::cos(x)) || !bits(s, std::sin(x)) || !bits(k.c, std::cos(x)) || !bits(k.s, std::sin(x)) || !bits(k.t, std::tan(x)) || !bits(l.t, k.t) || !bits(l.c, k.c)) ++bad; } ok(bad == 0, "cosines and sines: " + std::to_string(bad));
  // two planes: the line without the guide and with it
  int told = 0, left = 0; bad = 0; for (int turn = 0; turn < 4000; ++turn) { Surf a, b; a.f = tilted(rnd(-2, 2), rnd(-2, 2), rnd(-2, 2)); b.f = tilted(rnd(-2, 2), rnd(-2, 2), rnd(-2, 2)); if (norm(cross(a.f.z, b.f.z)) < 0.05) continue; const P3 u = unit(cross(a.f.z, b.f.z)), o = Curve::onBoth(a, b, {0, 0, 0}), A = o + u * rnd(-3, 0), B = o + u * rnd(0.1, 3); const double size = 5; std::vector<P3> g; const double bent = turn % 4 == 0 ? std::pow(10.0, rnd(-12, -1)) : 0; for (int i = 0; i <= 24; ++i) g.push_back(i == 0 ? A : i == 24 ? B : A + (B - A) * (i / 24.0) + cross(u, a.f.z) * (bent * std::sin(PI * i / 24)));
    Curve c, d; double t0, t1, s0, s1; if (!freface::Maker::straight(a, b, A, B, g, size, c, t0, t1)) { ++left; continue; } ++told; const Path w = interpPath(g); if (!curveOfSurfaces(a, b, w[0].c, w[0].t0, w[0].t1, A, B, 0.25 * wireLength(w) + 0.02 * size, 1e-9 * size, d, s0, s1, 0.01, true) || !bits(c, d) || !bits(t0, s0) || !bits(t1, s1)) ++bad; }
  ok(bad == 0 && told > 2000 && left > 100, "the line of two planes: " + std::to_string(told) + " told, " + std::to_string(left) + " left to the guide, " + std::to_string(bad) + " another");
  // a curve fitted to points that are the same whenever they are asked for: not asked for more than is needed
  bad = 0; long long asked[2] = {0, 0}; for (int turn = 0; turn < 200; ++turn) { const double p = rnd(0.5, 3), q = rnd(0.5, 3), r = rnd(0, 2), z = rnd(-1, 1); Curve c[2]; double off[2]; bool good[2]; for (int k = 0; k < 2; ++k) { CurveAt f = [&](double t, P3& x, P3& d) { ++asked[k]; x = {p * std::cos(t), q * std::sin(t), z * t + r * std::sin(3 * t) * 0.1}; d = unit(P3{-p * std::sin(t), q * std::cos(t), z + 0.3 * r * std::cos(3 * t)}); return true; }; good[k] = fitCurve(f, {0, 0.7, 1.9, 3}, 1e-8, c[k], &off[k], 3000, k == 1); } if (good[0] != good[1] || (good[0] && (!bits(c[0], c[1]) || !bits(off[0], off[1])))) ++bad; }
  ok(bad == 0 && asked[1] < asked[0], "a curve fitted: " + std::to_string(bad) + " another"); std::printf("shorter: %d lines of two planes, %d left to the guide; a fit asks for %lld points instead of %lld\n", told, left, asked[1], asked[0]);
  // the edges of a solid as the writer draws them: the way along the chain by its chord or by the places beside it
  int chains = 0; for (int turn = 0; turn < 60; ++turn) { Solid R; Frame f = tilted(0.3, 0.2, 0.1); f.o = f.o - f.z * 3; try { R = fastBoolean(turn % 2 ? makeTorus(tilted(0, 0, 0), 1, 0.6) : makeSphere(tilted(0.1, 0, 0), 1.4), turn % 4 < 2 ? makeCylinder(f, 0.3, 6) : makeCone(f, 0.2, 0.5, 6), Op::Difference); } catch (const FastError&) { continue; }
    for (const Edge& e : R.e) if (e.c.kind == Curve::Chain) { ++chains; for (int k = 0; k < 20; ++k) { const double t = rnd(e.t0, e.t1); P3 ch; const P3 p = e.c.eval(t, &ch); const UV a = e.c.sa.nearest(p), b = e.c.sb.nearest(p); const P3 n = cross(e.c.sa.normal(a.u, a.v), e.c.sb.normal(b.u, b.v)), far = e.c.eval(std::min(e.t1, t + 0.05)) - e.c.eval(std::max(e.t0, t - 0.05)); if (norm(n) > 1e-3 && std::fabs(dot(unit(n), ch)) > 0.98 * norm(ch)) ok((dot(n, ch) < 0) == (dot(n, far) < 0), "the way along a chain"); } } }
  ok(chains > 40, "too few chains: " + std::to_string(chains)); }

// how far p is from a surface: its own formula, in long double, not that of the feet
static double away(const Surf& s, const P3& p) { const long double x = (long double)p.x - s.f.o.x, y = (long double)p.y - s.f.o.y, z = (long double)p.z - s.f.o.z; auto along = [&](const P3& d) { return x * d.x + y * d.y + z * d.z; }; const long double a = along(s.f.x), b = along(s.f.y), c = along(s.f.z), h = std::sqrt(a * a + b * b);
  switch (s.kind) { case Surf::Plane: return (double)std::fabs(c); case Surf::Cylinder: return (double)std::fabs(h - s.r); case Surf::Cone: return (double)std::fabs((h - s.r) * std::cos((long double)s.r2) - c * std::sin((long double)s.r2)); case Surf::Sphere: return (double)std::fabs(std::sqrt(h * h + c * c) - s.r); default: return (double)std::fabs(std::sqrt((h - s.r) * (h - s.r) + c * c) - s.r2); } }
// the way with angles (what onBoth was before)
static P3 ontoWithAngles(const Surf& a, const Surf& b, P3 p) { UV qa, qb; for (int it = 0; it < 12; ++it) { P3 xa, xb, na, nb; a.foot(p, it > 0, qa, xa, na); b.foot(p, it > 0, qb, xb, nb); const double da = dot(p - xa, na), db = dot(p - xb, nb), c = dot(na, nb), D = 1 - c * c; if (D < 1e-14) break; const P3 o = p; p = p - (na * ((da - c * db) / D) + nb * ((db - c * da) / D)); if (dist(p, o) <= 1e-14 * (1 + norm(p))) break; } return p; }
static Surf some(int kind) { Surf s; s.kind = kind == 0 ? Surf::Plane : kind == 1 ? Surf::Cylinder : kind == 2 ? Surf::Cone : kind == 3 ? Surf::Sphere : Surf::Torus; s.f = tilted(rnd(-3, 3), rnd(-3, 3), rnd(-3, 3)); s.r = kind == 4 ? rnd(1.5, 3) : rnd(0.3, 3); s.r2 = kind == 2 ? rnd(0.05, 1.3) * (pick(2) ? 1 : -1) : rnd(0.1, 1.2); return s; }
static UV place(const Surf& s) { double v = s.kind == Surf::Sphere ? rnd(-1.4, 1.4) : s.kind == Surf::Torus ? rnd(0, TWO_PI) : rnd(-2, 2); if (s.kind == Surf::Cone) while (s.r + v * std::tan(s.r2) < 0.05) v = rnd(-2, 2); return {s.kind == Surf::Plane ? rnd(-2, 2) : rnd(0, TWO_PI), v}; }
static bool finite(const P3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
static void onto() {
  const double eps = 2.3e-16; double was = 0, now = 0, apart = 0; int n = 0;
  // the foot itself: the same place and normal, near and far, inside and out
  for (int turn = 0; turn < 20000; ++turn) { const Surf s = some(1 + turn % 4); const UV q = place(s); const P3 p = s.eval(q.u, q.v) + dir() * std::pow(10, rnd(-9, 0.3)); P3 x, m, y, k; if (!s.footPlain(p, x, m)) continue; UV g; s.foot(p, false, g, y, k); const double z = norm(p) + 5;
    // (as far from two places of the surface: either is the nearest. By the middle of the tube, of the ball, by the axis what is off by round-off turns the foot round)
    const double dx = dist(p, x), dy = dist(p, y); ok(std::fabs(dx - dy) <= 40 * eps * z * 10, "foot " + std::to_string(turn) + ": as near " + std::to_string(dx - dy)); ok(away(s, x) <= 40 * eps * z, "foot " + std::to_string(turn) + ": on the surface"); if (dist(x, y) < 1e-6) ok(norm(m - k) <= 1e-5, "foot " + std::to_string(turn) + ": the normal"); }
  // onto two that cross
  for (int turn = 0; turn < 20000; ++turn) { const Surf a = some((int)pick(5)); Surf b = some((int)pick(5)); const UV qa = place(a), qb = place(b); const P3 x = a.eval(qa.u, qa.v); b.f.o = b.f.o + (x - b.eval(qb.u, qb.v)); if (norm(cross(a.normal(qa.u, qa.v), b.normal(qb.u, qb.v))) < 0.05) continue;
    const P3 p = x + dir() * std::pow(10, rnd(-8, -3)), y = Curve::onBoth(a, b, p), o = ontoWithAngles(a, b, p); const double z = norm(x) + norm(b.f.o - a.f.o) + 5, ry = std::max(away(a, y), away(b, y)) / z, ro = std::max(away(a, o), away(b, o)) / z; if (ro > 1e-13) continue; ++n; now = std::max(now, ry); was = std::max(was, ro); apart = std::max(apart, dist(y, o) / z); ok(ry <= 2 * ro + 20 * eps, "onto two, " + std::to_string(turn) + ": as near to both"); }
  std::printf("onto two: %d pairs, off at most %.3g (with angles %.3g), apart %.3g of the size\n", n, now, was, apart); ok(n > 15000, "enough pairs: " + std::to_string(n)); ok(now <= 1.5 * was, "no farther off at worst"); ok(apart <= 1e-12, "the same point");
  // where they touch the way to go is lost in round-off, with angles and without: no farther from either than it was at first, and the one is the better as often as the other
  int less = 0, more = 0; for (int turn = 0; turn < 20000; ++turn) { const Surf a = some(1 + turn % 4); const UV q = place(a); const P3 x = a.eval(q.u, q.v), m = a.normal(q.u, q.v); Surf b = some(turn % 2 ? 0 : 3); if (b.kind == Surf::Plane) { b.f.z = m; b.f.x = unit(cross(m, dir())); b.f.y = cross(b.f.z, b.f.x); b.f.o = x; } else b.f.o = x + m * b.r; const double d = std::pow(10, rnd(-10, -4)); const P3 p = x + dir() * d, y = Curve::onBoth(a, b, p), o = ontoWithAngles(a, b, p); ok(finite(y), "touching " + std::to_string(turn) + ": a point"); const double ry = std::max(away(a, y), away(b, y)), ro = std::max(away(a, o), away(b, o)); ok(ry <= d * (1 + 1e-9) + 1e-13, "touching " + std::to_string(turn) + ": no farther off"); more += ry > 2 * ro + 1e-13; less += ro > 2 * ry + 1e-13; }
  std::printf("where two touch: %d times farther off than with angles, %d times nearer\n", more, less); ok(more <= 1.3 * less + 30, "as good where two touch");
  // on the axis, in the middle, at the tip of a cone and round it: no place told without angles that is not the nearest, no point that is none
  for (int turn = 0; turn < 8000; ++turn) { const Surf s = some(1 + turn % 4); const double tip = s.kind == Surf::Cone ? -s.r / std::tan(s.r2) : 0; const double e = turn % 3 == 0 ? 0 : std::pow(10, turn % 3 == 1 ? rnd(-14, -2) : rnd(-2, 0.3)); const P3 p = s.f.o + s.f.z * (s.kind == Surf::Cone || s.kind == Surf::Sphere ? tip : rnd(-2, 2)) + dir() * e; P3 x, m; const std::string w = "at the axis " + std::to_string(turn);
    if (s.footPlain(p, x, m)) { UV g; P3 y, k; s.foot(p, false, g, y, k); ok(finite(x) && finite(m) && std::fabs(norm(m) - 1) < 1e-9, w + ": a place"); ok(dist(p, x) <= dist(p, y) + 1e-13, w + ": the nearest"); ok(away(s, x) <= 1e-13 * (1 + std::fabs(tip)), w + ": on the side of the tip that is the surface"); }
    Surf b = some(0); b.f.o = p; const P3 y = Curve::onBoth(s, b, p), o = ontoWithAngles(s, b, p); ok(finite(y) || !finite(o), w + ": put on both"); if (finite(y) && finite(o)) { const double ry = std::max(away(s, y), away(b, y)), ro = std::max(away(s, o), away(b, o)); ok(ry <= 2 * ro + 1e-12, w + ": as near to both " + std::to_string(ry) + " " + std::to_string(ro) + " kind " + std::to_string((int)s.kind)); } } }

int main() { onto(); counting(); shorter(); std::printf("counting: %lld checks, %lld failed\n", g_n, g_bad); twins(); text(); std::printf("%lld checks, %lld failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
