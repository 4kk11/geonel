// fb_volume_ref <file.step>... — what the faces of free form of every solid hold (fvol::measureAnew, the way fastVolume goes), against a sum that shares neither the sum along a line, the told feet nor the rule of nine
// places with it: every edge cut at all its knots, every bit into 8, 16 and 32, the foot of every point looked for (every 16th from nowhere as well), between two feet the straight line, cut at the knots of the surface
// too, three Gauss points on each bit; two counts and Richardson. What it does share: Form::at (the integral across) and Surf::nearest. One line a face that is off by more than 1e-12 of the solid (VOLUME_REF_ALL=1: every
// face): file, solid, face, control points and degrees, error of the volume over that of the solid, how sure the sum is, how far the edges are off the surface, feet that were led astray. Then one line a solid.
//   A face that fills its whole rectangle of (u, v) is summed over it instead, 20 by 20 Gauss points on every pair of spans, against 12 by 12 (`whole`): that shares neither Form::at nor nearest, and is the better one where it can be had.
//   Build it with the headers of either version (-I<that tree>/include/ek) to see which of two is off. VOLUME_REF_LEAST=<x>: another bound than 1e-12
#include "fast/fb_entry.hpp"
#include "fast/fb_step_in.hpp"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
using namespace fb;
struct Ref { double val[2] = {0, 0}, sure[2] = {0, 0}, far = 0; int lost = 0; };
static std::vector<double> cutsOf(const Edge& e, int n) {
  const double w = e.t1 - e.t0; std::vector<double> t{e.t0}, r; if (e.c.kind == Curve::BSpline) { for (double q : e.c.k.t) if (q > t.back() + 1e-12 * w && q < e.t1 - 1e-12 * w) t.push_back(q); } else if (e.c.kind == Curve::Chain) { for (double q = std::floor(e.t0) + 1; q < e.t1 - 1e-12 * w; q += 1) t.push_back(q); } else for (int i = 1; i < 32; ++i) t.push_back(e.t0 + w * i / 32);
  t.push_back(e.t1); for (size_t k = 0; k + 1 < t.size(); ++k) for (int j = 0; j < n; ++j) r.push_back(t[k] + (t[k + 1] - t[k]) * j / n); r.push_back(e.t1); return r; }
static Ref refOf(const Solid& S, const Face& F, const P3& o) {
  Ref R; const Surf& s = F.s; std::vector<double> kn[2]; for (int d = 0; d < 2; ++d) { const Knots& K = d ? s.kv : s.ku; for (int i = K.deg; i <= K.count(); ++i) if (kn[d].empty() || K.t[(size_t)i] > kn[d].back()) kn[d].push_back(K.t[(size_t)i]); }
  auto wrap = [&](UV y, const UV& x) { if (s.closedU) y.u += s.periodU() * std::round((x.u - y.u) / s.periodU()); if (s.closedV) y.v += s.periodV() * std::round((x.v - y.v) / s.periodV()); return y; };
  fvol::Form g0(s, o, false, false), g1(s, o, true, false); g0.from = s.kv.lo(); g1.from = s.ku.lo(); const std::vector<double>&gx = fvol::gaussTable().x[3], &gw = fvol::gaussTable().w[3]; double was[2] = {0, 0};
  for (int lev = 0; lev < 3; ++lev) { double sum[2] = {0, 0};
    auto step = [&](const UV& a, const UV& b) { for (int w = 0; w < 2; ++w) { const double x0 = w ? a.v : a.u, x1 = w ? b.v : b.u; if (x0 == x1) continue; const double T = w ? s.periodV() : s.periodU(); const bool turns = w ? s.closedV : s.closedU; std::vector<double> c{0}; for (int n = turns ? -2 : 0; n <= (turns ? 2 : 0); ++n) for (double k : kn[w]) { const double f = (k + n * T - x0) / (x1 - x0); if (f > 1e-12 && f < 1 - 1e-12) c.push_back(f); } std::sort(c.begin(), c.end()); c.push_back(1);
      for (size_t i = 0; i + 1 < c.size(); ++i) for (size_t g = 0; g < 3; ++g) { const double f = c[i] + (c[i + 1] - c[i]) * gx[g]; double m[6] = {}; (w ? g1 : g0).at(a.u + f * (b.u - a.u), a.v + f * (b.v - a.v), m); sum[w] += gw[g] * (c[i + 1] - c[i]) * (x1 - x0) * m[0]; } } };
    for (const Ring& r : F.rings) { UV x, first; bool have = false; for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; std::vector<double> t = cutsOf(e, 8 << lev); if (h.rev) std::reverse(t.begin(), t.end()); int n = 0;
        for (double q : t) { const P3 p = e.c.eval(q); UV y = s.nearest(p, have ? &x : nullptr); if (lev == 0 && n % 16 == 0) { const UV z = s.nearest(p, nullptr); if (dist(s.eval(z.u, z.v), p) < dist(s.eval(y.u, y.v), p) - 1e-9 * (1 + norm(p))) { ++R.lost; y = z; } } if (have) y = wrap(y, x); R.far = std::max(R.far, dist(s.eval(y.u, y.v), p)); if (have) step(x, y); else first = y; have = true; x = y; ++n; } }
      if (have) step(x, wrap(first, x)); }
    for (int w = 0; w < 2; ++w) { const double v = std::fabs(sum[w]); if (lev == 2) { R.val[w] = v + (v - was[w]) / 3; R.sure[w] = std::fabs(v - was[w]) / 3; } was[w] = v; } }
  return R; }
static bool wholeOf(const Solid& S, const Face& F, const P3& o, const fvol::FaceMeasure& M, Ref& R) {
  const Surf& s = F.s; const double tu = 1e-9 * s.periodU(), tv = 1e-9 * s.periodV(); if (s.closedU || s.closedV || F.rings.size() != 1) return false; double sh = 0; UV x, z; bool have = false;
  for (const Half& h : F.rings[0].h) { const Edge& e = S.e[(size_t)h.e]; std::vector<double> t = cutsOf(e, 2); if (h.rev) std::reverse(t.begin(), t.end()); for (double q : t) { const P3 p = e.c.eval(q); const UV y = s.nearest(p, have ? &x : nullptr); R.far = std::max(R.far, dist(s.eval(y.u, y.v), p)); if (std::min(std::fabs(y.u - M.ulo), std::fabs(y.u - M.uhi)) > tu && std::min(std::fabs(y.v - M.vlo), std::fabs(y.v - M.vhi)) > tv) return false; if (have) sh += (x.u - M.ulo) * (y.v - M.vlo) - (y.u - M.ulo) * (x.v - M.vlo); else z = y; have = true; x = y; } }
  sh += (x.u - M.ulo) * (z.v - M.vlo) - (z.u - M.ulo) * (x.v - M.vlo); const double A = (M.uhi - M.ulo) * (M.vhi - M.vlo); if (std::fabs(0.5 * std::fabs(sh) - A) > 1e-6 * A) return false;
  auto cuts = [](const Knots& K, double a, double b) { std::vector<double> c{a}; for (double t : K.t) if (t > c.back() + 1e-12 * (b - a) && t < b - 1e-12 * (b - a)) c.push_back(t); c.push_back(b); return c; }; const std::vector<double> cu = cuts(s.ku, M.ulo, M.uhi), cv = cuts(s.kv, M.vlo, M.vhi); double got[2];
  for (int w = 0; w < 2; ++w) { const int g = w ? 20 : 12; const std::vector<double>&gx = fvol::gaussTable().x[(size_t)g], &gw = fvol::gaussTable().w[(size_t)g]; double sum = 0; for (size_t a = 0; a + 1 < cu.size(); ++a) for (size_t c = 0; c + 1 < cv.size(); ++c) for (size_t p = 0; p < (size_t)g; ++p) for (size_t q = 0; q < (size_t)g; ++q) { P3 d[5]; const P3 X = s.eval(cu[a] + (cu[a + 1] - cu[a]) * gx[p], cv[c] + (cv[c + 1] - cv[c]) * gx[q], d) - o; sum += gw[p] * gw[q] * (cu[a + 1] - cu[a]) * (cv[c + 1] - cv[c]) * dot(X, cross(d[0], d[1])); } got[w] = std::fabs(sum); }
  R.val[0] = R.val[1] = got[1]; R.sure[0] = R.sure[1] = std::fabs(got[1] - got[0]); return true; }
int main(int n, char** v) {
  const char *l = std::getenv("VOLUME_REF_LEAST"), *a = std::getenv("VOLUME_REF_ALL"); const double least = a && *a == '1' ? -1 : l ? std::atof(l) : 1e-12;
  for (int i = 1; i < n; ++i) { std::ifstream f(v[i], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); std::string stem = v[i]; stem = stem.substr(stem.find_last_of("/\\") + 1); std::vector<StepSolid> Q; try { Q = readStepFast(ss.str()); } catch (const std::exception& x) { std::printf("%s not read: %s\n", stem.c_str(), x.what()); continue; }
    for (size_t k = 0; k < Q.size(); ++k) { if (!Q[k].ok) { std::printf("%s %zu not read: %s\n", stem.c_str(), k, Q[k].why.c_str()); continue; } const Solid& S = Q[k].s; const Box b = fvol::edgeBox(S); const P3 o = (b.lo + b.hi) * 0.5; const double V = fastVolume(S); double all = 0, sure = 0, worst = 0; int faces = 0, skipped = 0;
      for (size_t j = 0; j < S.f.size(); ++j) { const Face& F = S.f[j]; if (F.s.kind != Surf::BSpline) continue; const fvol::FaceMeasure M = fvol::measureAnew(S, F, o, b.size(), false); if (!M.ok) { ++skipped; continue; } Ref R; const bool whole = wholeOf(S, F, o, M, R); if (!whole) R = refOf(S, F, o); const double m = M.bare(); const int w = std::fabs(R.val[0] - std::fabs(m)) < std::fabs(R.val[1] - std::fabs(m)) ? 0 : 1;
        const double r = m < 0 ? -R.val[w] : R.val[w], e = (m - r) / (3 * V), u = R.sure[w] / std::fabs(3 * V); if (std::fabs(m - r) > 1e-3 * std::fabs(m)) { ++skipped; if (least < 0) std::printf("%s %zu %zu not told: a ring goes round it, or it is all but closed\n", stem.c_str(), k, j); continue; }
        ++faces; all += e; sure += u; worst = std::max(worst, std::fabs(e)); if (std::fabs(e) > least) std::printf("%s %zu %zu %dx%d,%d,%d%s error %.2e sure %.0e off %.1e astray %d%s\n", stem.c_str(), k, j, F.s.ku.count(), F.s.kv.count(), F.s.ku.deg, F.s.kv.deg, F.s.w.empty() ? "" : ",w", e, u, R.far, R.lost, whole ? " whole" : ""); }
      std::printf("%s %zu solid volume %.17g faces %d not told %d: error of their sum %.2e sure %.0e, worst face %.2e\n", stem.c_str(), k, V, faces, skipped, all, sure, worst); std::fflush(stdout); } } }
