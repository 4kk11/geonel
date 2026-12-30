// tests_fast_par — the threads of the fast engine (fast/fb_par.hpp): the tools themselves, and that every answer of the
// entrance is the same, to the last bit and the last letter, with one thread and with many.
//   FBP_N random operations (default 60), FBP_SEED
#include "fast/fb_entry.hpp"
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <set>
#include <stdexcept>
using namespace fb;
static long long g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& what) { ++g_n; if (!c) { ++g_bad; if (g_bad < 100) std::printf("FAILED %s\n", what.c_str()); } }

static void tools() {
  for (int t : {1, 2, 8}) { par::most(t); const std::string w = std::to_string(t) + " threads: ";
    // every part once, also where parts have parts of their own
    for (size_t n : {0, 1, 2, 7, 1000}) { std::vector<int> k(n, 0); par::each(n, [&](size_t i) { ++k[i]; }); ok(k == std::vector<int>(n, 1), w + "every part once, " + std::to_string(n)); }
    std::vector<int> deep(16 * 16 * 16, 0); par::each(16, [&](size_t i) { par::each(16, [&](size_t j) { par::each(16, [&](size_t k) { ++deep[i * 256 + j * 16 + k]; }); }); }); ok(deep == std::vector<int>(4096, 1), w + "parts of parts");
    // what is thrown: of several the first; the caller goes on after it
    for (int r = 0; r < 200; ++r) { std::string got; try { par::each(64, [&](size_t i) { if (i % 9 == 5) throw std::runtime_error(std::to_string(i)); }); } catch (const std::runtime_error& e) { got = e.what(); } if (got != "5") { ok(false, w + "the first of what is thrown, not " + got); break; } } ok(true, "");
    // the first also where it throws last
    for (int q = 0; q < 20; ++q) { std::string got; try { par::each(8, [&](size_t i) { if (i == 1 || i > 4) { const auto t0 = std::chrono::steady_clock::now(); while (std::chrono::steady_clock::now() - t0 < std::chrono::microseconds(i == 1 ? 300 : 20)) {} throw std::runtime_error(std::to_string(i)); } }); } catch (const std::runtime_error& e) { got = e.what(); } if (got != "1") { ok(false, w + "the first throws last, not " + got); break; } } ok(true, "");
    // a thing made once, whoever asks first; where making it throws, the next one makes it
    { par::Once o; int made = 0; std::vector<int> saw(200, 0); par::each(200, [&](size_t i) { o([&] { ++made; }); saw[i] = made; }); ok(made == 1 && saw == std::vector<int>(200, 1), w + "made once"); par::Once p; int go = 0; for (int i = 0; i < 3; ++i) try { p([&] { if (++go < 2) throw 1; }); } catch (int) {} ok(go == 2, w + "made again after a throw"); }
    // a task: done at the end of wait() or of itself, and what it throws comes with wait()
    { int a = 0; par::Task x([&] { a = 1; }); x.wait(); ok(a == 1, w + "a task"); } { int a = 0; { par::Task x([&] { par::each(100, [](size_t) {}); a = 1; }); } ok(a == 1, w + "a task not waited for"); }
    { bool got = false; par::Task x([] { throw std::runtime_error("x"); }); try { x.wait(); } catch (const std::runtime_error&) { got = true; } ok(got, w + "a task that throws"); { par::Task y([] { throw std::runtime_error("y"); }); } }
    // many tasks from many threads
    { std::vector<int> k(200, 0); par::each(200, [&](size_t i) { par::Task x([&, i] { ++k[i]; }); x.wait(); ++k[i]; }); ok(k == std::vector<int>(200, 2), w + "tasks within parts"); }
    // the arithmetic of the caller: long double as wide (on Windows a new thread starts with less)
    { volatile long double one = 1, third = one / 3; std::vector<long double> v(64); par::each(64, [&](size_t i) { volatile long double a = one; const auto t0 = std::chrono::steady_clock::now(); while (std::chrono::steady_clock::now() - t0 < std::chrono::microseconds(200)) {} v[i] = a / 3; }); bool same = true; for (long double x : v) same = same && x == third; ok(same, w + "long double"); } } }

static std::mt19937_64 g_r;
static double rnd(double a, double b) { return a + (b - a) * std::uniform_real_distribution<double>(0, 1)(g_r); }
static Frame frame(const P3& o) { Frame f; const P3 z = unit(P3{rnd(-1, 1), rnd(-1, 1), rnd(0.2, 1)}), x = unit(cross(z, P3{0.3, 1, 0.1})); f.o = o; f.z = z; f.x = x; f.y = cross(z, x); return f; }
static Solid shape(int k) { const P3 o{rnd(-4, 4), rnd(-4, 4), rnd(-1, 1)}; return k == 0 ? makeSphere(frame(o), rnd(1, 3)) : k == 1 ? makeTorus(frame(o), rnd(2, 4), rnd(0.4, 1.2)) : k == 2 ? makeCylinder(frame(o), rnd(0.5, 2), rnd(4, 9)) : makeBox(o - P3{2, 2, 2}, o + P3{rnd(1, 3), rnd(1, 3), rnd(1, 3)}); }
static Solid bumpy() { Frame f; f.o = {-6, -6, -1}; std::array<double, 16> h; for (double& x : h) x = rnd(1.2, 3); return makeBumpy(f, 12, 12, h); }
static bool same(double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); }

static long long g_solved = 0, g_said = 0, g_free = 0;
static void one(const FastAnswer& x, const FastAnswer& y, const std::string& w) { ok(x.ok == y.ok && x.empty == y.empty && x.kind == y.kind && x.why == y.why && x.faces == y.faces, w + ": " + x.kind + " " + x.why + " / " + y.kind + " " + y.why); ok(same(x.volume, y.volume) && same(x.a.volume, y.a.volume) && same(x.b.volume, y.b.volume), w + ": the volumes"); ok(x.text == y.text, w + ": the text"); ok(std::fabs(x.sums - y.sums) <= 1e-12, w + ": the sums"); (x.ok ? g_solved : g_said)++; if (x.text.find("B_SPLINE_SURFACE") != std::string::npos) ++g_free; }
static void one(const FastManyAnswer& x, const FastManyAnswer& y, const std::string& w) { bool p = x.parts.size() == y.parts.size(); for (size_t i = 0; p && i < x.parts.size(); ++i) p = x.parts[i].volume == y.parts[i].volume && x.parts[i].faces == y.parts[i].faces && x.parts[i].side == y.parts[i].side; ok(x.ok == y.ok && x.kind == y.kind && x.why == y.why && p && same(x.volume, y.volume), w + ": " + x.kind + " " + x.why + " / " + y.kind + " " + y.why); ok(x.text == y.text, w + ": the text"); (x.ok ? g_solved : g_said)++; }
template <class F> static void both(F f, const std::string& w) { par::most(1); const auto x = f(); for (int t : {2, 8}) { par::most(t); one(x, f(), w + ", " + std::to_string(t) + " threads"); } }

// the operation and the check by themselves: the same solid, or refused with the same words; also for solids with several faults (the first is told)
static std::string print(const Solid& s) { std::string t = std::to_string(s.f.size()) + " " + std::to_string(s.e.size()) + " "; char b[200]; for (const Vertex& v : s.v) { std::snprintf(b, sizeof b, "%a %a %a %a;", v.p.x, v.p.y, v.p.z, v.tol); t += b; } for (const Edge& e : s.e) { std::snprintf(b, sizeof b, "%d %d %d %a %a %a %zu;", (int)e.c.kind, e.v0, e.v1, e.t0, e.t1, e.tol, e.c.pts.size()); t += b; } for (const Face& f : s.f) { t += "f"; for (const Ring& r : f.rings) { t += "r" + std::to_string(r.pole); for (const Half& h : r.h) t += (h.rev ? "-" : "+") + std::to_string(h.e); } } return t; }
static long long g_ops = 0, g_no = 0, g_fault = 0;
static void alone(const Solid& A, const Solid& B, Op op, const std::string& w) {
  auto run = [&](Solid* out) { Options o; o.retry = false; try { Solid R = fastBoolean(A, B, op, o); if (out) *out = R; return print(R); } catch (const FastError& e) { return "no: " + e.kind + " " + e.what(); } };
  par::most(1); Solid R; const std::string x = run(&R); ++(x.compare(0, 3, "no:") ? g_ops : g_no); for (int t : {2, 8}) { par::most(t); for (int k = 0; k < 2; ++k) ok(run(nullptr) == x, w + ", alone, " + std::to_string(t) + " threads"); }
  if (R.f.empty()) return; for (int k = 0; k < 4; ++k) { Solid F = R; for (int i = 0; i < 3; ++i) { if (k == 0) { if (!F.v.empty()) F.v[g_r() % F.v.size()].p.x += 0.1; }  /* (a whole ball has neither vertex nor edge) */ else if (k == 1) { Face& f = F.f[g_r() % F.f.size()]; f.s.f.o = f.s.f.o + P3{0.2, 0.1, 0.3}; for (P3& p : f.s.cp) p = p + P3{0, 0, 0.3}; } else if (k == 2) { if (!F.e.empty()) { Edge& e = F.e[g_r() % F.e.size()]; e.t1 = e.t0; } } else { Face& f = F.f[g_r() % F.f.size()]; f.flip = !f.flip; } }
    auto look = [&] { std::string why; try { return fastCheck(F, &why) ? std::string("good") : why; } catch (const std::exception& e) { return std::string("thrown: ") + e.what(); } }; par::most(1); const std::string y = look(); if (y != "good") ++g_fault; for (int t : {2, 8}) { par::most(t); ok(look() == y, w + ", the first fault, " + std::to_string(t) + " threads: " + y); } } }

static void answers(int n) { std::vector<std::string> keep;
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
  for (int i = 0; i < n; ++i) { const std::string w = "set " + std::to_string(i); Solid A = i % 2 ? makeBox({-6, -6, -1}, {6, 6, 1}) : bumpy(); for (int k = 0; k < 5; ++k) { try { A = fastBoolean(A, shape((int)(g_r() % 3)), k % 2 ? Op::Union : Op::Difference); } catch (const FastError&) {} } if (A.f.empty()) continue;
    const std::string a = writeStepFast(A), b = writeStepFast(shape((int)(g_r() % 4))), c = writeStepFast(shape((int)(g_r() % 4))); keep.push_back(a);
    both([&] { return fastAnswer(a, b, 0, 0, ops[i % 3]); }, w); if (i % 3 == 0) both([&] { return fastManyAnswer({a}, {b, c}, ops[i / 3 % 3]); }, w + ", many"); if (i % 3 == 1) both([&] { return fastSplitAnswer({a}, {b}, 0); }, w + ", split");
    { const Solid T = shape((int)(g_r() % 4)); for (Op o : ops) alone(A, T, o, w); }
    // files that are cut off: a, b, both
    if (i % 5 == 0) { const std::string a2 = a.substr(0, a.size() / 2), b2 = b.substr(0, b.size() / 3); both([&] { return fastAnswer(a2, b, 0, 0, Op::Union); }, w + ", a cut off"); both([&] { return fastAnswer(a, b2, 0, 0, Op::Union); }, w + ", b cut off"); both([&] { return fastAnswer(a2, b2, 0, 0, Op::Union); }, w + ", both cut off"); both([&] { return fastAnswer(a, b, 7, 0, Op::Union); }, w + ", no such solid"); } }
  // whole answers beside each other, as a program with threads of its own would ask
  par::most(1); std::vector<std::string> want; const std::string ball = writeStepFast(makeSphere(frame({1, 1, 0}), 2.3)); for (const std::string& a : keep) want.push_back(fastAnswer(a, ball, 0, 0, Op::Difference).text); par::most(8); std::vector<std::string> got(keep.size()); par::each(keep.size(), [&](size_t i) { got[i] = fastAnswer(keep[i], ball, 0, 0, Op::Difference).text; }); ok(got == want, "answers beside each other"); }

// what is kept so as not to be reckoned again is what would be reckoned, to the last bit
static bool bits(const P3& a, const P3& b) { return !std::memcmp(&a, &b, sizeof(P3)); }
static bool alike(const Domain& a, const Domain& b) { bool r = a.sag == b.sag && a.settled == b.settled && a.topIn == b.topIn && a.refIn == b.refIn && a.refx == b.refx && a.refy == b.refy && a.loops.size() == b.loops.size(); for (size_t i = 0; r && i < a.loops.size(); ++i) { const auto &x = a.loops[i], &y = b.loops[i]; r = x.wx == y.wx && x.wy == y.wy && x.q.size() == y.q.size() && !std::memcmp(x.q.data(), y.q.data(), x.q.size() * sizeof(UV)); for (size_t j = 0; r && j < x.seg.size(); ++j) r = x.seg[j].dev == y.seg[j].dev && x.seg[j].ta == y.seg[j].ta && x.seg[j].tb == y.seg[j].tb && x.seg[j].arc == y.seg[j].arc; } return r; }
static void kept(int n) {
  // Surf::foot against the three it stands for
  for (int i = 0; i < 400; ++i) { Surf s; s.kind = (Surf::Kind)(i % 5); s.f = frame({rnd(-3, 3), rnd(-3, 3), rnd(-3, 3)}); s.r = rnd(1, 4); s.r2 = s.kind == Surf::Cone ? rnd(-1, 1) : rnd(0.1, 0.9); bool good = true; UV q; for (int k = 0; k < 20; ++k) { const P3 p{rnd(-6, 6), rnd(-6, 6), rnd(-6, 6)}; const UV h = q; const UV w = s.nearest(p, k ? &h : nullptr); P3 x, m; s.foot(p, k > 0, q, x, m); good = good && q.u == w.u && q.v == w.v && bits(x + P3{}, s.eval(w.u, w.v) + P3{}) && bits(m + P3{}, s.normal(w.u, w.v) + P3{}); } ok(good, "foot, kind " + std::to_string(i % 5)); }
  long long chains = 0, free = 0, doms = 0;
  for (int i = 0; i < n; ++i) { const Solid A = i % 2 ? shape((int)(g_r() % 4)) : bumpy(), B = shape((int)(g_r() % 4)); fbool::Job j; j.op = Op::Union; Solid R; try { R = j.run(A, B); } catch (const FastError&) { continue; }
    // points of the section curves: kept, from a table that is empty, and of the same chain on other surfaces
    for (const Edge& e : R.e) { if (e.c.kind != Curve::Chain) continue; ++chains; if (e.c.sa.kind == Surf::BSpline || e.c.sb.kind == Surf::BSpline) ++free; Curve o = e.c; for (Surf* s : {&o.sa, &o.sb}) { s->f.o = s->f.o + P3{0.01, 0, 0}; for (P3& p : s->cp) p.x += 0.01; } bool good = true, other = true;
      for (int k = 0; k < 6; ++k) { const double t = rnd(e.t0, e.t1); const P3 a = e.c.eval(t), a2 = e.c.eval(t), b = o.eval(t); Curve::Seen::forget(); const P3 c = e.c.eval(t); Curve::Seen::forget(); const P3 d = o.eval(t); good = good && bits(a, a2) && bits(a, c); other = other && bits(b, d); } ok(good, "a point of a section, kept"); ok(other, "the same chain on moved surfaces"); }
    // the polylines a region was given when the face was cut
    for (const auto& r : j.reg) if (r.D && !r.original && !r.finer) { ++doms; ok(alike(*r.D, j.domainOf(j.S[r.side]->f[(size_t)r.face], r.loops)), "the polylines of a region"); } }
  // both operands with the same faces: which is read first must not show
  const std::string b = writeStepFast(makeBox({0, 0, 0}, {3, 2, 1})), c = writeStepFast(makeBox({1, 0, 0}, {5, 2, 1})); for (Op o : {Op::Union, Op::Intersection, Op::Difference}) both([&] { return fastAnswer(b, c, 0, 0, o); }, "faces in common"); { const fvol::Memo m; const fvol::Memo in; ok(fvol::Memo::now() == &m, "a Memo within another"); { const fvol::Memo own(true); ok(fvol::Memo::now() == &own, "a Memo apart"); } ok(fvol::Memo::now() == &m, "and the one before again"); } ok(!fvol::Memo::now(), "no Memo is left");
  ok(chains > 0 && free > 0 && doms > 0, "sections, free ones too, and regions"); std::printf("%lld section curves (%lld on free form), %lld regions\n", chains, free, doms); }

// ---- one solid at the entrance (fcheck::oneSolidFault): a void that pokes out of its solid, in a file made by hand (a reader takes it as it is).
// The operand is not one solid, so its result is not refused for that (FastAnswer::notOne says it); the answers are those the version before
// gave (the union and the difference: the writer refuses the void outside; the intersection, away from it, is solved). A box and a ball: one solid
static void appendShells(Solid& S, const Solid& T) { const int nv = (int)S.v.size(), ne = (int)S.e.size(); for (const Vertex& v : T.v) S.v.push_back(v); for (Edge e : T.e) { e.v0 += nv; e.v1 += nv; S.e.push_back(std::move(e)); }
  for (Face f : T.f) { for (Ring& r : f.rings) { for (Half& h : r.h) h.e += ne; if (r.pole >= 0) r.pole += nv; } S.f.push_back(std::move(f)); } }
static void notOne() {
  Solid A = makeCylinder(Frame(), 3, 5); Frame c; c.o = {0, 0, 1}; appendShells(A, makeCylinder(c, 2, 6)); std::string t = writeStepFast(A);  // (written as two solids)
  std::vector<size_t> at; for (size_t i = 0; (i = t.find("=MANIFOLD_SOLID_BREP('", i)) != std::string::npos; ++i) at.push_back(i); ok(at.size() == 2, "one solid: two solids written"); if (at.size() != 2) return;
  auto idAt = [&](size_t i) { size_t b = t.rfind('#', i); return t.substr(b + 1, i - b - 1); }; auto shellOf = [&](size_t i) { size_t b = t.find(",#", i) + 2; return t.substr(b, t.find(')', b) - b); };
  const std::string i0 = idAt(at[0]), i1 = idAt(at[1]), s0 = shellOf(at[0]), s1 = shellOf(at[1]); const size_t e1 = t.find(';', at[1]), e0 = t.find(';', at[0]);
  t.replace(at[1], e1 - at[1], "=ORIENTED_CLOSED_SHELL('',*,#" + s1 + ",.F.)"); t.replace(at[0], e0 - at[0], "=BREP_WITH_VOIDS('solid',#" + s0 + ",(#" + i1 + "))");
  for (const std::string& x : {",#" + i1 + ")", "(#" + i1 + ","}) { const size_t p = t.find(x); if (p != std::string::npos) { t.replace(p, x.size(), x[0] == ',' ? ")" : "("); break; } }
  const std::vector<StepSolid> R = readStepFast(t); ok(R.size() == 1 && R[0].ok && !fcheck::oneSolidFault(R[0].s).empty(), "one solid: the hand-made operand is read, and is not one solid"); (void)i0;
  const std::string b = writeStepFast(makeBox(P3{2.4, -1, -1}, P3{5, 1, 4}));
  for (int o = 0; o < 3; ++o) { const FastAnswer r = fastAnswer(t, b, 0, 0, (Op)o); const std::string w = "one solid: op " + std::to_string(o) + ": ";
    ok(r.kind != "check", w + "not refused for it: " + r.why); ok(o == 1 ? r.ok : (!r.ok && r.why.find("void outside every solid") != std::string::npos), w + "as before: " + r.kind + " " + r.why); if (o != 1) ok(!r.notOne.empty(), w + "said: not one solid"); }
  { const FastAnswer r = fastAnswer(writeStepFast(makeBox(P3{0, 0, 0}, P3{2, 2, 2})), writeStepFast(makeSphere(frameZ({2, 2, 2}, {0, 0, 1}), 1)), 0, 0, Op::Union); ok(r.ok && r.notOne.empty(), "one solid: a box and a ball united: " + r.why); } }

int main() { std::setvbuf(stdout, nullptr, _IONBF, 0); auto env = [](const char* n, int d) { const char* e = std::getenv(n); return e && *e ? std::atoi(e) : d; }; g_r.seed((unsigned long long)env("FBP_SEED", 51));
  try { tools(); kept(env("FBP_N", 60)); answers(env("FBP_N", 60)); notOne(); } catch (const std::exception& e) { ok(false, std::string("thrown: ") + e.what()); }
  ok(g_solved > 0 && g_said > 0, "answers of both kinds"); ok(g_ops > 0 && g_fault > 0, "operations alone and faults"); std::printf("%lld operations alone solved, %lld refused, %lld solids with faults\n", g_ops, g_no, g_fault); std::printf("%lld answers solved, %lld refused, %lld with free-form surfaces, up to %d threads\n%lld checks, %lld failed\n", g_solved, g_said, g_free, par::threads(), g_n, g_bad); return g_bad ? 1 : 0; }
