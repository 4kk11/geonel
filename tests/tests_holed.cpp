// tests_fast_holed — lofts and sweeps of sections with holes, made in one go (include/ek/fast/fb_holed.hpp).
//   FBL_N=n   random ones of each kind (default 40)   FBL_SEED=s
// The referees: volumes by formula; the Boolean that takes the holes off one by one; facesCross on what comes out; and for the proof that two faces are apart, the crossings of
// faces of solids thrown into one another, and points of both faces.
#include "fast/fb_holed.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_wire.hpp"
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.10g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::fabs(b), w + ": " + num(a) + ", expected " + num(b)); }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static int I(int a, int b) { return a + (int)(g() % (unsigned)(b - a + 1)); }
static P3 any(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static Frame up(double z, double x = 0, double y = 0) { Frame f; f.o = {x, y, z}; return f; }
static Path rect(const Frame& f, double a, double b, double r = 0) { std::vector<P3> p; for (const UV& s : {UV{-1, -1}, UV{1, -1}, UV{1, 1}, UV{-1, 1}}) p.push_back(f.o + f.x * (s.u * a) + f.y * (s.v * b)); const Path q = linePath(p, true); return r > 0 ? filletCorners(q, r) : q; }
static Path gon(const Frame& f, int n, double r) { std::vector<P3> p; for (int i = 0; i < n; ++i) p.push_back(f.o + f.x * (r * std::cos(TWO_PI * i / n)) + f.y * (r * std::sin(TWO_PI * i / n))); return linePath(p, true); }
static LoftOptions straight() { LoftOptions o; o.style = LoftOptions::Straight; o.asGiven = true; return o; }
static bool runs(const Solid& S) { std::vector<int> l(S.f.size()); std::iota(l.begin(), l.end(), 0); try { return facesCross(S, l); } catch (const FastError&) { return false; } }

typedef std::vector<std::vector<Path>> Holes;
// the long way: each by itself, and the holes taken off
static Solid cutOff(const std::vector<Path>& out, const Holes& in, const LoftOptions& o) { Solid R = fastLoft(out, o); Options b; b.merge = 0; for (const auto& h : in) R = fastBoolean(R, fastLoft(h, o), Op::Difference, b); return R; }
static Solid cutOff(const Path& rail, const Path& out, const std::vector<Path>& in) { Solid R = fastSweep1(rail, out); Options b; b.merge = 0; for (const Path& h : in) R = fastBoolean(R, fastSweep1(rail, h), Op::Difference, b); return R; }
// both ways: the same answer or the same refusal
template <class A, class B> static int both(const std::string& w, A one, B two, bool wantJoined, double e = 1e-12) {
  HoledReport rep; Solid R, T; std::string a, b; try { R = one(&rep); } catch (const FastError& x) { a = x.kind + ": " + x.what(); } try { T = two(); } catch (const FastError& x) { b = x.kind + ": " + x.what(); } ok(a == b, w + ": '" + a + "' and '" + b + "'"); if (!a.empty() || !b.empty()) return 0;
  if (wantJoined) ok(rep.joined, w + ": by a Boolean: " + rep.why); std::string why; ok(fastCheck(R, &why), w + ": sound: " + why); near(w + ": volume", fastVolume(R), fastVolume(T), e); ok(R.f.size() == T.f.size(), w + ": " + std::to_string(R.f.size()) + " faces, " + std::to_string(T.f.size())); if (rep.joined) ok(!runs(R), w + ": runs through itself"); return rep.joined ? 2 : 1; }

static void known() {
  { HoledReport r; const Solid S = fastLoftHoled({rect(up(0), 4, 3), rect(up(5), 4, 3)}, {{rect(up(0), 2, 1), rect(up(5), 2, 1)}}, straight(), &r); ok(r.joined, "a frame: joined"); near("a frame", fastVolume(S), 5 * (48 - 8), 1e-12); ok(S.f.size() == 10, "a frame: ten faces"); }
  { HoledReport r; const Solid S = fastLoftHoled({circlePath(up(0), 3), circlePath(up(4), 2)}, {{circlePath(up(0), 1.5), circlePath(up(4), 1)}}, straight(), &r); ok(r.joined, "a hollow cone: joined"); near("a hollow cone", fastVolume(S), PI * 4 / 3 * ((9 + 6 + 4) - (2.25 + 1.5 + 1)), 1e-12); }
  { HoledReport r; const Solid S = fastLoftHoled({rect(up(0), 6, 3), rect(up(5), 6, 3)}, {{circlePath(up(0, -3), 1), circlePath(up(5, -3), 1)}, {circlePath(up(0, 3), 1), circlePath(up(5, 3), 1)}}, straight(), &r); ok(r.joined, "two holes: joined"); near("two holes", fastVolume(S), 5 * (72 - 2 * PI), 1e-12); }
  const Path bent = filletCorners(linePath({{0, 0, 0}, {0, 0, 20}, {20, 0, 20}}), 6), sharp = linePath({{0, 0, 0}, {0, 0, 20}, {20, 0, 20}});
  { HoledReport r; const Solid S = fastSweepHoled(bent, circlePath(up(0), 2), {circlePath(up(0), 1.5)}, {}, &r); ok(r.joined, "a pipe with a bend: joined"); near("a pipe with a bend", fastVolume(S), PI * (4 - 2.25) * (28 + 3 * PI), 1e-9); }
  { HoledReport r; const Solid S = fastSweepHoled(sharp, rect(up(0), 2, 1), {rect(up(0), 1, 0.5)}, {}, &r); ok(r.joined, "a duct with a corner: joined"); near("a duct with a corner", fastVolume(S), (8 - 2) * 40, 1e-9); }
  { HoledReport r; const Solid S = fastSweepHoled(sharp, circlePath(up(0), 2), {circlePath(up(0), 1.8)}, {}, &r); ok(r.joined, "a thin pipe with a corner: joined"); near("a thin pipe with a corner", fastVolume(S), PI * (4 - 3.24) * 40, 1e-9); }
  { HoledReport r; const Solid S = fastLoftHoled({rect(up(0), 4, 3), rect(up(5), 4, 3)}, {}, straight(), &r); near("no holes", fastVolume(S), 240, 1e-12); }
  try { fastLoftHoled({rect(up(0), 4, 3), rect(up(5), 4, 3)}, {{rect(up(0), 2, 1)}}); ok(false, "a hole short of a section: not refused"); } catch (const FastError& e) { ok(e.kind == "sections", "a hole short of a section"); } }

// what must not be put together: there the Boolean has the word, whatever it says
static void never() {
  const std::vector<Path> box{rect(up(0), 4, 3), rect(up(5), 4, 3)}, waist{circlePath(up(0), 3), circlePath(up(3), 1), circlePath(up(6), 3)}; struct T { std::string n; std::vector<Path> out; Holes in; LoftOptions o; }; const LoftOptions s = straight(), n; std::vector<T> l;
  l.push_back({"a hole that touches a wall along a line", box, {{circlePath(up(0, 3), 1), circlePath(up(5, 3), 1)}}, s}); l.push_back({"a hole on a wall", box, {{rect(up(0, 3), 1, 1), rect(up(5, 3), 1, 1)}}, s}); l.push_back({"a hole through a wall", box, {{rect(up(0, 4), 1, 1), rect(up(5, 4), 1, 1)}}, s});
  l.push_back({"a hole beside it", box, {{rect(up(0, 9), 1, 1), rect(up(5, 9), 1, 1)}}, s}); l.push_back({"a hole as large as it", box, {box}, s}); l.push_back({"a hole larger than it", box, {{rect(up(0), 5, 5), rect(up(5), 5, 5)}}, s});
  l.push_back({"a hole that goes out through a wall and is in at both ends", waist, {{circlePath(up(0), 2), circlePath(up(3), 2), circlePath(up(6), 2)}}, n}); l.push_back({"a hole that touches the waist", waist, {{circlePath(up(0), 1), circlePath(up(3), 1), circlePath(up(6), 1)}}, n});
  l.push_back({"a hole from in to out", box, {{circlePath(up(0), 1), circlePath(up(5, 6), 1)}}, s}); l.push_back({"two holes in one another", box, {{circlePath(up(0), 1), circlePath(up(5), 1)}, {circlePath(up(0), 2), circlePath(up(5), 2)}}, s});
  l.push_back({"two holes that cross", box, {{circlePath(up(0), 1), circlePath(up(5), 1)}, {circlePath(up(0, 1), 1), circlePath(up(5, 1), 1)}}, s}); l.push_back({"two holes that touch", box, {{circlePath(up(0), 1), circlePath(up(5), 1)}, {circlePath(up(0, 2), 1), circlePath(up(5, 2), 1)}}, s});
  l.push_back({"two holes that change places", box, {{circlePath(up(0, -2), 0.7), circlePath(up(5, 2), 0.7)}, {circlePath(up(0, 2), 0.7), circlePath(up(5, -2), 0.7)}}, s}); l.push_back({"a hole that ends below the top", box, {{circlePath(up(0), 1), circlePath(up(4), 1)}}, s}); l.push_back({"a hole that is longer", box, {{circlePath(up(-1), 1), circlePath(up(6), 1)}}, s});
  int joined = 0, solved = 0; for (const T& t : l) { const int r = both(t.n, [&](HoledReport* q) { return fastLoftHoled(t.out, t.in, t.o, q); }, [&] { return cutOff(t.out, t.in, t.o); }, false); ok(r != 2, t.n + ": put together"); joined += r == 2; solved += r > 0; }
  std::printf("must not be put together: %zu, %d solved by the Boolean, %d put together\n", l.size(), solved, joined); }

static Path inner(int kind, const Frame& f, double r) { return kind == 0 ? circlePath(f, r) : kind == 1 ? rect(f, 0.8 * r, 0.55 * r) : kind == 2 ? gon(f, 5, r) : rect(f, 0.8 * r, 0.55 * r, 0.2 * r); }
static void random(int N) {
  int joined = 0, cut = 0, no = 0; auto count = [&](int r) { ++(r == 2 ? joined : r == 1 ? cut : no); };
  for (int i = 0; i < 2 * N; ++i) { const Frame P = frameZ(any(i % 4 == 3 ? 1000 : 1), any(1), any(1)); const double size = i % 5 == 4 ? 1e-3 : 1; const int a = I(0, 3), b = I(0, 3), n = i % 3 ? 2 : 3; std::vector<Path> out, in, in2; const double x = U(0.15, 1.1), away = U(0.5, 3.5); const bool two = i % 7 == 6; for (int k = 0; k < n; ++k) { Frame f = frameZ(P3{k ? U(-1, 1) : 0, k ? U(-1, 1) : 0, 4.0 * k}, unit(P3{0, 0, 1} + (k ? any(0.15) : P3{})), {1, 0, 0}); const double s = k ? U(0.6, 1.4) : 1; out.push_back(inner(a, f, 3 * s)); if (two) { Frame h = f; h.o = f.o + f.x * (1.2 * s); in2.push_back(inner(b, h, x * s)); h.o = f.o - f.x * (1.2 * s); in.push_back(inner(b, h, x * s)); } else { if (i % 4 == 1) f.o = f.o + f.x * (away * s); in.push_back(inner(b, f, 3 * x * s * 0.6)); } }
    auto moved = [&](std::vector<Path> l) { for (Path& p : l) p = movedWire(p, P, size); return l; }; out = moved(out); Holes H{moved(in)}; if (two) H.push_back(moved(in2)); LoftOptions o = straight(); if (i % 2) o = LoftOptions();
    count(both("loft " + std::to_string(i), [&](HoledReport* q) { return fastLoftHoled(out, H, o, q); }, [&] { return cutOff(out, H, o); }, false, i % 4 == 3 && size < 1 ? 1e-6 : 1e-9)); }
  std::printf("random lofts: %d put together, %d cut, %d refused\n", joined, cut, no); ok(joined > N / 2, "enough lofts put together"); ok(cut + no > 0, "some that must be cut"); joined = cut = no = 0;
  for (int i = 0; i < N; ++i) { std::vector<P3> r{{0, 0, 0}, {0, 0, U(8, 14)}}; P3 d{0, 0, 1}; for (int k = I(0, 2); k-- > 0;) { d = unit(cross(d, any(1)) + d * U(-0.3, 0.8)); r.push_back(r.back() + d * U(14, 20)); } Path rail = linePath(r); if (i % 2 && r.size() > 2) rail = filletCorners(rail, U(2.5, 4)); const Path out = inner(I(0, 3), up(0), 2), in = inner(I(0, 3), up(0), U(0.3, 1.9));
    count(both("sweep " + std::to_string(i), [&](HoledReport* q) { return fastSweepHoled(rail, out, {in}, {}, q); }, [&] { return cutOff(rail, out, {in}); }, false, 1e-9)); }
  std::printf("random sweeps: %d put together, %d cut, %d refused\n", joined, cut, no); ok(joined > N / 4, "enough sweeps put together"); }

// is the proof one? Solids of all kinds of faces, thrown into one another: no two faces that cross or come within the margin of one another may be told to be apart
static void proof(int N) {
  long apart = 0, crossed = 0, open = 0; std::map<int, int> kinds;
  for (int i = 0; i < N; ++i) { auto one = [&](int k) { const Frame f = frameZ(any(1.6), any(1), any(1)); switch (k) { case 0: return makeBox(f, U(1, 3), U(1, 3), U(1, 3)); case 1: return makeCylinder(f, U(0.4, 1.5), U(1, 4)); case 2: return makeCone(f, U(0.5, 1.5), U(0.1, 1.6), U(1, 3)); case 3: return makeSphere(f, U(0.5, 1.5)); case 4: return makeTorus(f, U(1, 2), U(0.2, 0.8));
        case 5: { std::vector<Path> p; for (int j = 0; j < 3; ++j) { Frame h = f; h.o = f.o + f.z * (1.2 * j) + any(0.4); p.push_back(inner(I(0, 3), h, U(0.5, 1.3))); } return fastLoft(p); }
        case 6: return fastSweep1(movedWire(filletCorners(linePath({{0, 0, 0}, {0, 0, 3}, {3, 0, 3}}), 1), f), inner(I(0, 3), f, U(0.3, 0.8))); default: return fastSweep1(movedWire(linePath({{0, 0, 0}, {0, 0, 3}, {2, 0, 4}}), f), inner(I(0, 3), f, U(0.3, 0.8))); } };
    Solid S; std::vector<int> from; try { for (int j = 0; j < 2; ++j) { const Solid B = one(I(0, 7)); const int nv = (int)S.v.size(), ne = (int)S.e.size(); S.tol = std::max(S.tol, B.tol); S.v.insert(S.v.end(), B.v.begin(), B.v.end()); for (Edge e : B.e) { e.v0 += nv; e.v1 += nv; S.e.push_back(e); } for (Face f : B.f) { for (Ring& r : f.rings) { if (r.pole >= 0) r.pole += nv; for (Half& h : r.h) h.e += ne; } S.f.push_back(f); from.push_back(j); } } } catch (const FastError&) { continue; }
    fcross::Asker Q(S); fholed::Hulls X(S, Q); for (int a = 0; a < (int)S.f.size(); ++a) for (int b = 0; b < (int)S.f.size(); ++b) { if (from[(size_t)a] || !from[(size_t)b]) continue; X.left = 1000000; const bool q = X.apart(a, b); if (!q) { ++open; continue; } ++apart; P3 p; bool c = false; if (Q.fbx[(size_t)a].meets(Q.fbx[(size_t)b])) try { c = Q.crossed(a, b, p); } catch (const FastError&) { continue; } crossed += c; ok(!c, "faces told to be apart cross: " + std::to_string(i) + ", kinds " + std::to_string((int)S.f[(size_t)a].s.kind) + " and " + std::to_string((int)S.f[(size_t)b].s.kind));
      ++kinds[(int)S.f[(size_t)a].s.kind * 10 + (int)S.f[(size_t)b].s.kind]; }
    // every piece holds the points of its face: those of the face lie in one of its boxes
    for (int a = 0; a < (int)S.f.size(); ++a) { const std::vector<int>* t = X.of(a); if (!t) continue; const std::vector<int> top = *t; UV q; P3 p; if (Q.at(a).D.inside(q, p)) for (int d = 0; d < 7; ++d) { bool in = false; std::vector<std::pair<int, int>> st; for (int k : top) st.push_back({k, 0}); while (!st.empty() && !in) { const auto z = st.back(); st.pop_back(); const auto& n = X.n[(size_t)z.first]; if (n.none) continue; Box w; w.add(p); w.grow(1e-9); if (!n.b.meets(w)) continue; bool more = false; if (z.second < d) try { more = X.split(z.first); } catch (const FastError&) {} if (!more) { in = true; break; } for (int c : X.n[(size_t)z.first].kid) st.push_back({c, z.second + 1}); } ok(in, "a place of the face in none of its pieces, depth " + std::to_string(d) + ", kind " + std::to_string((int)S.f[(size_t)a].s.kind)); } } }
  std::printf("the proof: %ld pairs of faces told to be apart, %ld of them cross; %ld not told; %zu kinds of pairs\n", apart, crossed, open, kinds.size()); ok(apart > 10 * N, "enough pairs told"); ok(open > N, "enough pairs not told"); ok(kinds.size() > 25, "all kinds of pairs"); }

int main() { std::setvbuf(stdout, nullptr, _IOLBF, 0); auto env = [](const char* n, int d) { const char* e = std::getenv(n); return e && *e ? std::atoi(e) : d; }; const int N = env("FBL_N", 40); g.seed((unsigned)env("FBL_SEED", 1)); known(); never(); random(N); proof(4 * N); std::printf("tests_fast_holed: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
