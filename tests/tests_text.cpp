// tests_fast_text — letters of a font file as curves, faces and solids (include/ek/fast/fb_text.hpp, fb_text_font.hpp).
//   FBT_N=n   random letters (default 300) and four times as many spoilt files   FBT_SEED=s   FBT_WRITE=file   writes the font of tests/data/letters.ttf anew
// The fonts are made here, byte by byte (TrueType, CFF, collections), so the test needs no font of anybody else. The referees: areas by formula; for random letters a count of what lies inside along
// many level lines, from the points that went into the font and not from what came out of the kernel; every solid is checked. A spoilt file has to be refused or read, never more.
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_text.hpp"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.12g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::max(1e-9, std::max(std::fabs(a), std::fabs(b))), w + ": " + num(a) + ", expected " + num(b)); }
template <class F> static void refused(const std::string& w, const std::string& kind, F f) { try { f(); ok(false, w + ": not refused"); } catch (const FastError& e) { ok(e.kind == kind, w + ": refused as " + e.kind + " (" + e.what() + ")"); } }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static int N(int a, int b) { return a + (int)(g() % (unsigned)(b - a + 1)); }

// ---- a font, made byte by byte
using Text = std::string;
static void p8(Text& s, unsigned v) { s += (char)(v & 255); }
static void p16(Text& s, int v) { p8(s, (unsigned)v >> 8); p8(s, (unsigned)v); }
static void p32(Text& s, unsigned v) { p16(s, (int)(v >> 16)); p16(s, (int)(v & 0xFFFF)); }
struct Dot { int x, y, on; };                                                    // on: 1 on the curve, 0 off (TrueType: quadratic). CFF: off ones come in pairs
using Ring0 = std::vector<Dot>;
struct Part { int glyph, dx, dy; double k = 1; bool tie = false; };               // tie: dx, dy are the numbers of two points
struct Letter0 { uint32_t code; int wide; std::vector<Ring0> r; std::vector<Part> of; };
struct Font0 { std::vector<Letter0> l; int upem = 1000, cap = 700; bool cff = false, wide = false, longLoca = false, os2 = true, cid = false; };  // wide: a table of characters of kind 12

static Text glyphOf(const Letter0& q) {
  Text s; if (!q.of.empty()) { p16(s, -1); for (int i = 0; i < 4; ++i) p16(s, 0); for (size_t i = 0; i < q.of.size(); ++i) { const Part& p = q.of[i]; p16(s, 1 | (p.tie ? 0 : 2) | (p.k != 1 ? 8 : 0) | (i + 1 < q.of.size() ? 32 : 0)); p16(s, p.glyph); p16(s, p.dx); p16(s, p.dy); if (p.k != 1) p16(s, (int)std::lround(p.k * 16384)); } return s; }
  if (q.r.empty()) return s; p16(s, (int)q.r.size()); for (int i = 0; i < 4; ++i) p16(s, 0); int n = 0; for (const Ring0& r : q.r) { n += (int)r.size(); p16(s, n - 1); } p16(s, 0);
  for (const Ring0& r : q.r) for (const Dot& d : r) p8(s, (unsigned)d.on); for (const int a : {0, 1}) { int v = 0; for (const Ring0& r : q.r) for (const Dot& d : r) { const int x = a ? d.y : d.x; p16(s, x - v); v = x; } } if (s.size() % 2) p8(s, 0); return s; }

static void cffNum(Text& s, int v) { if (v >= -107 && v <= 107) p8(s, (unsigned)(v + 139)); else if (v >= 108 && v <= 1131) { p8(s, (unsigned)(247 + (v - 108) / 256)); p8(s, (unsigned)((v - 108) % 256)); } else if (v <= -108 && v >= -1131) { p8(s, (unsigned)(251 + (-v - 108) / 256)); p8(s, (unsigned)((-v - 108) % 256)); } else { p8(s, 28); p16(s, v); } }
static Text index0(const std::vector<Text>& l) { Text s; p16(s, (int)l.size()); if (l.empty()) return s; p8(s, 4); unsigned at = 1; p32(s, at); for (const Text& x : l) p32(s, at += (unsigned)x.size()); for (const Text& x : l) s += x; return s; }
// off points come in pairs (cubic). A border is drawn with all the ways there are to say it: by lot; and now and then as a call of a part (part 0 of this font: an empty one)
static Text program(const Letter0& q, std::mt19937& lot, bool plain) {
  Text s; int x = 0, y = 0; bool first = true; auto by = [&](int a) { cffNum(s, a); }; if (!plain) { by(20); by(30); p8(s, 18); by(5); by(9); p8(s, 19); p8(s, 0xC0); }  // (two hints and a mask: they draw nothing)
  for (const Ring0& r : q.r) { if (first && plain) by(q.wide - 500); first = false; const int dx = r[0].x - x, dy = r[0].y - y; if (!plain && dx == 0) { by(dy); p8(s, 4); } else if (!plain && dy == 0) { by(dx); p8(s, 22); } else { by(dx); by(dy); p8(s, 21); } x = r[0].x; y = r[0].y; const size_t n = r.size();
    for (size_t i = 1; i < n + 1;) { const Dot& a = r[i % n]; if (a.on) { if (i == n) break; const int u = a.x - x, v = a.y - y; if (!plain && v == 0) { by(u); p8(s, 6); } else if (!plain && u == 0) { by(v); p8(s, 7); } else { by(u); by(v); p8(s, 5); } x = a.x; y = a.y; ++i; if (!plain && lot() % 4 == 0) { by(-107); p8(s, 10); } continue; }
      const Dot &b = r[(i + 1) % n], &c = r[(i + 2) % n]; const int d[6] = {a.x - x, a.y - y, b.x - a.x, b.y - a.y, c.x - b.x, c.y - b.y};
      if (!plain && d[1] == 0 && d[4] == 0) { by(d[0]); by(d[2]); by(d[3]); by(d[5]); p8(s, 31); } else if (!plain && d[0] == 0 && d[5] == 0) { by(d[1]); by(d[2]); by(d[3]); by(d[4]); p8(s, 30); } else if (!plain && d[5] == 0) { if (d[1]) by(d[1]); by(d[0]); by(d[2]); by(d[3]); by(d[4]); p8(s, 27); } else if (!plain && d[4] == 0) { if (d[0]) by(d[0]); by(d[1]); by(d[2]); by(d[3]); by(d[5]); p8(s, 26); } else { for (int k : d) by(k); p8(s, 8); } x = c.x; y = c.y; i += 3; } }
  p8(s, 14); return s; }
static void dictNum(Text& s, int v) { p8(s, 29); p32(s, (unsigned)v); }
static Text cffOf(const Font0& f) {
  std::mt19937 lot(7); std::vector<Text> l{Text(1, (char)14)}; for (size_t i = 0; i < f.l.size(); ++i) l.push_back(program(f.l[i], lot, i % 2 == 0)); const Text chars = index0(l), names = index0({"T"}), none = index0({}), subrs = index0({Text(1, (char)11)});
  Text priv; dictNum(priv, 6); p8(priv, 19); Text head; p8(head, 1); p8(head, 0); p8(head, 4); p8(head, 4); Text top, fds, sel; size_t base = 0;
  for (int pass = 0; pass < 2; ++pass) { const size_t c = base, p = c + chars.size(), d = p + priv.size() + subrs.size(); top.clear(); if (f.cid) { dictNum(top, 0); dictNum(top, 0); dictNum(top, 0); p8(top, 12); p8(top, 30); } dictNum(top, (int)c); p8(top, 17); auto pr = [&](Text& s) { dictNum(s, (int)priv.size()); dictNum(s, (int)p); p8(s, 18); };
    if (f.cid) { Text a; pr(a); fds = index0({a, a}); sel.clear(); p8(sel, 3); p16(sel, 2); p16(sel, 0); p8(sel, 0); p16(sel, 2); p8(sel, 1); p16(sel, (int)l.size()); dictNum(top, (int)d); p8(top, 12); p8(top, 36); dictNum(top, (int)(d + fds.size())); p8(top, 12); p8(top, 37); } else pr(top); base = head.size() + names.size() + index0({top}).size() + 2 * none.size(); }
  return head + names + index0({top}) + none + none + chars + priv + subrs + fds + sel; }

static Text fontOf(const Font0& f, size_t shift = 0) {
  std::map<Text, Text> t; Text loca, glyf; std::vector<unsigned> at{0}; at.push_back(0); if (!f.cff) for (const Letter0& q : f.l) { glyf += glyphOf(q); at.push_back((unsigned)glyf.size()); } for (unsigned a : at) if (f.longLoca) p32(loca, a); else p16(loca, (int)(a / 2)); if (glyf.empty()) glyf = Text(2, 0);
  Text head(54, 0); head[18] = (char)(f.upem >> 8); head[19] = (char)f.upem; head[51] = f.longLoca; Text hhea(36, 0); hhea[4] = (char)(900 >> 8); hhea[5] = (char)(900 & 255); hhea[6] = (char)0xFF; hhea[7] = (char)(-100 & 255); const int n = (int)f.l.size() + 1; hhea[34] = (char)(n >> 8); hhea[35] = (char)n; Text maxp; p32(maxp, 0x10000); p16(maxp, n); Text hmtx; p32(hmtx, 500u << 16); for (const Letter0& q : f.l) { p16(hmtx, q.wide); p16(hmtx, 0); }
  std::map<uint32_t, int> code; for (size_t i = 0; i < f.l.size(); ++i) if (f.l[i].code) code[f.l[i].code] = (int)i + 1; Text sub; if (f.wide) { p16(sub, 12); p16(sub, 0); p32(sub, (unsigned)(16 + 12 * code.size())); p32(sub, 0); p32(sub, (unsigned)code.size()); for (auto& c : code) { p32(sub, c.first); p32(sub, c.first); p32(sub, (unsigned)c.second); } }
  else { const int k = (int)code.size() + 1; p16(sub, 4); p16(sub, 16 + 8 * k); p16(sub, 0); p16(sub, 2 * k); p16(sub, 0); p16(sub, 0); p16(sub, 0); for (auto& c : code) p16(sub, (int)c.first); p16(sub, 0xFFFF); p16(sub, 0); for (auto& c : code) p16(sub, (int)c.first); p16(sub, 0xFFFF); for (auto& c : code) p16(sub, c.second - (int)c.first); p16(sub, 1); for (int i = 0; i < k; ++i) p16(sub, 0); }
  Text cmap; p16(cmap, 0); p16(cmap, 1); p16(cmap, 3); p16(cmap, f.wide ? 10 : 1); p32(cmap, 12); cmap += sub; Text name, word; for (char c : Text("Test ")) { p8(word, 0); p8(word, (unsigned char)c); } p16(word, 0x5B57); p16(name, 0); p16(name, 1); p16(name, 18); p16(name, 3); p16(name, 1); p16(name, 0x409); p16(name, 4); p16(name, (int)word.size()); p16(name, 0); name += word;
  t["head"] = head; t["hhea"] = hhea; t["maxp"] = maxp; t["hmtx"] = hmtx; t["cmap"] = cmap; t["name"] = name; if (f.os2) { Text o(96, 0); o[1] = 2; o[88] = (char)(f.cap >> 8); o[89] = (char)f.cap; t["OS/2"] = o; } if (f.cff) t["CFF "] = cffOf(f); else { t["loca"] = loca; t["glyf"] = glyf; }
  Text s; if (f.cff) s = "OTTO"; else p32(s, 0x10000); p16(s, (int)t.size()); p16(s, 0); p16(s, 0); p16(s, 0); size_t o = shift + 12 + 16 * t.size(); for (auto& x : t) { s += x.first; p32(s, 0); p32(s, (unsigned)o); p32(s, (unsigned)x.second.size()); o += (x.second.size() + 3) & ~(size_t)3; } for (auto& x : t) { s += x.second; while (s.size() % 4) p8(s, 0); } return s; }
static Text collection(const std::vector<Font0>& l) { std::vector<Text> f; size_t at = 12 + 4 * l.size(); Text s = "ttcf"; p32(s, 0x10000); p32(s, (unsigned)l.size()); for (const Font0& x : l) { p32(s, (unsigned)at); f.push_back(fontOf(x, at)); at += f.back().size(); } for (const Text& x : f) s += x; return s; }
static FontFile open(const Text& s, int which = 0) { return FontFile((const unsigned char*)s.data(), s.size(), which); }

static Ring0 box(int x0, int y0, int x1, int y1, bool hole = false) { Ring0 r{{x0, y0, 1}, {x1, y0, 1}, {x1, y1, 1}, {x0, y1, 1}}; if (hole) std::reverse(r.begin(), r.end()); return r; }
static Ring0 back(Ring0 r) { std::reverse(r.begin(), r.end()); while (!r[0].on) std::rotate(r.begin(), r.begin() + 1, r.end()); return r; }

// ---- the referee: how much of a letter is inside, by level lines through the borders as they were given
struct Line0 { double x0, y0, x1, y1; };
static std::vector<Line0> lines(const std::vector<Ring0>& l, bool cubic) {
  std::vector<Line0> s; for (const Ring0& r : l) { std::vector<std::array<double, 2>> p; const size_t n = r.size(); if (cubic) { for (size_t i = 0; i < n;) { const Dot &a = r[i], &b = r[(i + 1) % n]; p.push_back({(double)a.x, (double)a.y}); if (b.on) { ++i; continue; } const Dot &c = r[(i + 2) % n], &d = r[(i + 3) % n]; for (int k = 1; k < 200; ++k) { const double t = k / 200.0, u = 1 - t; p.push_back({u * u * u * a.x + 3 * u * u * t * b.x + 3 * u * t * t * c.x + t * t * t * d.x, u * u * u * a.y + 3 * u * u * t * b.y + 3 * u * t * t * c.y + t * t * t * d.y}); } i += 3; } }
    else for (size_t i = 0; i < n; ++i) { const Dot &a = r[(i + n - 1) % n], &b = r[i], &c = r[(i + 1) % n]; if (b.on) { p.push_back({(double)b.x, (double)b.y}); continue; } const double ax = a.on ? a.x : 0.5 * (a.x + b.x), ay = a.on ? a.y : 0.5 * (a.y + b.y), cx = c.on ? c.x : 0.5 * (b.x + c.x), cy = c.on ? c.y : 0.5 * (b.y + c.y); for (int k = 0; k <= 200; ++k) { const double t = k / 200.0, u = 1 - t; p.push_back({u * u * ax + 2 * u * t * b.x + t * t * cx, u * u * ay + 2 * u * t * b.y + t * t * cy}); } }
    for (size_t i = 0; i < p.size(); ++i) { const auto &a = p[i], &b = p[(i + 1) % p.size()]; s.push_back({a[0], a[1], b[0], b[1]}); } }
  return s; }
static double inside(const std::vector<Ring0>& l, bool cubic) {
  const std::vector<Line0> s = lines(l, cubic); double lo = 1e9, hi = -1e9; for (const Line0& q : s) { lo = std::min(lo, q.y0); hi = std::max(hi, q.y0); } const int m = 4001; const double h = (hi - lo) / m; double all = 0; std::vector<std::vector<std::pair<double, int>>> at((size_t)m);
  for (const Line0& q : s) { const double a = std::min(q.y0, q.y1), b = std::max(q.y0, q.y1); for (int i = std::max(0, (int)std::ceil((a - lo) / h - 0.5)); i < m; ++i) { const double y = lo + (i + 0.5) * h; if (y >= b) break; if (y < a) continue; at[(size_t)i].push_back({q.x0 + (q.x1 - q.x0) * (y - q.y0) / (q.y1 - q.y0), q.y1 > q.y0 ? 1 : -1}); } }
  for (auto& x : at) { std::sort(x.begin(), x.end()); int w = 0; for (size_t i = 0; i + 1 < x.size(); ++i) { w += x[i].second; if (w) all += (x[i + 1].first - x[i].first) * h; } } return all; }

// one letter as curves, faces and solids: they agree with one another, the solids are sound, and the area is what it is said to be
static bool same(const std::string& w, const FontFile& F, uint32_t c, double area, int islands, double e, bool may = false) {
  try { TextOptions o; o.height = F.cap; o.at = frameZ({3, -2, 5}, {1, 2, 2}, {1, 0, 1}); TextReport R, Q; const auto S = textSolids(F, {c}, 50, o, &R); const auto T = textSheets(F, {c}, o, &Q); const auto L = textCurves(F, {c}, o); double v = 0, a = 0, l = 0; std::string why;
    for (const Solid& s : S) { v += fastVolume(s); ok(fastCheck(s, &why), w + ": sound: " + why); } for (const Solid& s : T) a += fastArea(s); for (const Path& p : L) l += fwx::areaOf(p, o.at); near(w + ": volume", v, 50 * area, e); near(w + ": area", a, area, e); near(w + ": round the curves", l, area, e);
    if (islands >= 0) ok((int)S.size() == islands && R.islands == islands && Q.islands == islands, w + ": " + std::to_string(S.size()) + " solids, expected " + std::to_string(islands)); ok(S.size() == T.size(), w + ": as many faces as solids"); return true; }
  catch (const FastError& x) { if (!may) ok(false, w + ": " + x.kind + ": " + x.what()); return false; } }

static Font0 letters() {  // tests/data/letters.ttf: drawn for this test, nobody else's
  Font0 f; auto put = [&](uint32_t c, int wide, std::vector<Ring0> r, std::vector<Part> of = {}) { f.l.push_back({c, wide, std::move(r), std::move(of)}); };
  put(' ', 300, {}); put('I', 300, {box(100, 0, 200, 700)}); put('H', 600, {box(100, 0, 200, 700), box(400, 0, 500, 700), box(150, 300, 450, 400)}); put('L', 500, {{{100, 0, 1}, {450, 0, 1}, {450, 100, 1}, {200, 100, 1}, {200, 700, 1}, {100, 700, 1}}});
  put('O', 700, {{{600, 350, 1}, {600, 700, 0}, {350, 700, 1}, {100, 700, 0}, {100, 350, 1}, {100, 0, 0}, {350, 0, 1}, {600, 0, 0}}, back({{500, 350, 1}, {500, 600, 0}, {350, 600, 1}, {200, 600, 0}, {200, 350, 1}, {200, 100, 0}, {350, 100, 1}, {500, 100, 0}})});
  put('i', 300, {box(100, 0, 200, 450), box(100, 550, 200, 700)}); put(0x53E3, 1000, {box(100, 0, 900, 800), box(200, 100, 800, 700, true)}); put(0x56DE, 1000, {box(100, 0, 900, 800), box(200, 100, 800, 700, true), box(300, 200, 700, 600), box(400, 300, 600, 500, true)}); put(0x4E2D, 1000, {box(150, 250, 850, 650), box(250, 350, 750, 550, true), box(450, 0, 550, 800)}); put(0x5415, 1000, {}, {{7, 250, 450, 0.5}, {7, 250, -20, 0.5}}); return f; }

static void known() {
  const Font0 f = letters(); const double A[] = {70000, 70000 * 2 + 20000, 95000, 0, 45000 + 15000, 280000, 280000 + 120000, 0, 2 * 0.25 * 280000}; const int K[] = {1, 1, 1, 1, 2, 1, 2, 1, 2}; const double round = 500 * 700 * 5 / 6.0 - 300 * 500 * 5 / 6.0, mid = 700 * 400 - 500 * 200 + 100 * 200 + 100 * (250 + 150);
  for (int kind = 0; kind < 4; ++kind) { Font0 q = f; q.wide = kind & 1; q.longLoca = kind & 2; q.os2 = kind != 3; const Text s = fontOf(q); const FontFile F = open(s); ok(F.count == 1 && F.upem == 1000 && F.cap == 700 && F.pitch == 1000 && F.name == "Test 字", "what the font tells of itself: " + F.name + " " + num(F.cap) + " " + num(F.pitch));
    int i = 0; for (const uint32_t c : std::vector<uint32_t>{'I', 'H', 'L', 'O', 'i', 0x53E3, 0x56DE, 0x4E2D, 0x5415}) { const double a = c == 'O' ? round : c == 0x4E2D ? mid : A[i]; same("letter " + num(c), F, c, a, K[i], 1e-9); ++i; } }
  const Text s = fontOf(f); const FontFile F = open(s);
  // the walls: a round is one, and pieces that run on straight are one
  { const auto o = textSolids(F, {'O'}, 5); ok(o.size() == 1 && o[0].f.size() == 4, "an O has a wall outside and one inside: " + std::to_string(o[0].f.size()) + " faces"); ok(textSolids(F, {'I'}, 5)[0].f.size() == 6, "an I is a box"); }
  // where letters stand: a capital is as high as told, one after the other, lines downwards
  { TextOptions o; o.height = 7; TextReport R; auto S = textSolids(F, {'I', 'I', '\n', 'L', ' ', 'I'}, 2, o, &R); ok(S.size() == 4 && R.lines == 2 && R.letters == 4, "two lines"); near("the longer line", R.width, 0.01 * (500 + 300 + 300), 1e-12); auto at = [&](size_t i) { return edgeBox(S[i].e[0]).size() > 0 ? fvol::edgeBox(S[i]) : Box(); }; near("the first letter begins", at(0).lo.x, 1, 1e-9); near("the second", at(1).lo.x, 4, 1e-9); near("the second line", at(2).lo.y, -10, 1e-9); near("after a blank", at(3).lo.x, 9, 1e-9); near("so high", at(0).hi.y, 7, 1e-9); near("so thick", at(0).hi.z, 2, 1e-9);
    o.gap = 0.5; o.pitch = 1.5; S = textSolids(F, {'I', 'I', '\n', 'I'}, -2, o, &R); near("farther apart", at(1).lo.x, 4.5, 1e-9); near("lines farther apart", at(2).lo.y, -15, 1e-9); near("downwards", at(0).lo.z, -2, 1e-9); near("no gap at the end", R.width, 6.5, 1e-12);
    o.gap = 0; o.align = 1; S = textSolids(F, {'I', 'I', '\n', 'I'}, 2, o); near("in the middle", at(0).lo.x + at(1).hi.x, 0, 1e-9); near("and the second line", at(2).lo.x + at(2).hi.x, 0, 1e-9); o.align = 2; S = textSolids(F, {'I', 'I', '\n', 'I'}, 2, o); near("on the right", at(1).hi.x, -1, 1e-9); near("and the second", at(2).hi.x, -1, 1e-9); }
  // through a file
  for (const Solid& q : textSolids(F, {0x56DE, 'O', 0x4E2D}, 3)) { const auto B = readStepFast(writeStepFast(q)); ok(B.size() == 1 && B[0].ok && std::fabs(B[0].volume - fastVolume(q)) <= 1e-9 * fastVolume(q), "a letter through a STEP file"); }
  // CFF, alone and in parts; a collection
  for (const bool cid : {false, true}) { Font0 c; c.cff = true; c.cid = cid; const double k = 0.5522847498; auto rd = [&](int x, int y, int r) { const int h = (int)std::lround(k * r); return Ring0{{x + r, y, 1}, {x + r, y + h, 0}, {x + h, y + r, 0}, {x, y + r, 1}, {x - h, y + r, 0}, {x - r, y + h, 0}, {x - r, y, 1}, {x - r, y - h, 0}, {x - h, y - r, 0}, {x, y - r, 1}, {x + h, y - r, 0}, {x + r, y - h, 0}}; };
    for (int i = 0; i < 2; ++i) { c.l.push_back({(uint32_t)('A' + 2 * i), 700, {box(100, 0, 600, 700), box(200, 100, 500, 600, true)}, {}}); c.l.push_back({(uint32_t)('B' + 2 * i), 900, {rd(400, 400, 400), back(rd(400, 400, 200))}, {}}); } const Text t = fontOf(c); const FontFile C = open(t); for (int i = 0; i < 2; ++i) { same("CFF, straight", C, 'A' + 2 * i, 200000, 1, 1e-9); same("CFF, round", C, 'B' + 2 * i, PI * 120000, 1, 1e-3); } ok(C.advance(C.glyph('B')) == 900, "CFF: how wide"); ok(textSolids(C, {'B'}, 5)[0].f.size() == 4, "CFF: a round is one wall");
    const Text z = collection({f, c}); ok(open(z).count == 2, "a collection of two"); same("the first of a collection", open(z, 0), 'I', 70000, 1, 1e-9); same("the second", open(z, 1), 'A', 200000, 1, 1e-9); refused("the third of two", "input", [&] { open(z, 2); }); }
  { Font0 q = f; q.l.push_back({'T', 500, {}, {{2, 0, 0}, {2, 1, 0, 1, true}}}); const Text t = fontOf(q); same("a letter tied by its points: beside the other", open(t), 'T', 140000, 1, 1e-9); }
}

static void awkward() {
  struct Case { const char* what; std::vector<Ring0> r; double area; int islands; }; const Ring0 bow{{0, 0, 1}, {400, 400, 1}, {400, 0, 1}, {0, 400, 1}};
  const std::vector<Case> l{
    {"one inside another the same way round: no hole", {box(0, 0, 600, 600), box(100, 100, 500, 500)}, 360000, 1}, {"the same twice", {box(0, 0, 600, 600), box(0, 0, 600, 600)}, 360000, 1}, {"a hole that is not in anything", {box(0, 0, 300, 300, true)}, 90000, 1},
    {"a bow: both wings", {bow}, 80000, 2}, {"a border that runs over itself twice round", {{{0, 0, 1}, {400, 0, 1}, {400, 400, 1}, {0, 400, 1}, {0, 0, 1}, {200, 0, 1}, {200, 200, 1}, {0, 200, 1}}}, 160000, 1},
    {"two that meet in a corner", {box(0, 0, 200, 200), box(200, 200, 400, 400)}, 80000, 2}, {"side by side with one edge", {box(0, 0, 200, 300), box(200, 0, 400, 300)}, 120000, 1}, {"with a part of an edge", {box(0, 0, 200, 300), box(200, 100, 400, 500)}, 140000, 1},
    {"a hole that touches the border with a corner", {box(0, 0, 600, 600), {{0, 300, 1}, {200, 500, 1}, {400, 300, 1}, {200, 100, 1}}}, 280000, 1}, {"a hole on the border: a notch", {box(0, 0, 600, 600), box(0, 200, 200, 400, true)}, 320000, 1}, {"two holes that meet in a corner", {box(0, 0, 600, 600), box(100, 100, 300, 300, true), box(300, 300, 500, 500, true)}, 280000, 1},
    {"a hole as large as the rest leaves a bar", {box(0, 0, 600, 300), box(0, 0, 500, 300, true)}, 30000, 1}, {"a hair of a line there and back", {box(0, 0, 300, 300), {{400, 0, 1}, {500, 500, 1}}}, 90000, 1}, {"a point", {box(0, 0, 300, 300), {{700, 0, 1}}}, 90000, 1}, {"points that are there twice", {{{0, 0, 1}, {0, 0, 1}, {300, 0, 1}, {300, 0, 1}, {300, 300, 1}, {0, 300, 1}}}, 90000, 1},
    {"a spike out of a border and back, which another border crosses", {{{0, 0, 1}, {300, 0, 1}, {300, 200, 1}, {700, 200, 1}, {300, 200, 1}, {300, 300, 1}, {0, 300, 1}}, box(500, 100, 600, 400)}, 120000, 2}, {"a spike where the border begins", {{{300, 0, 1}, {300, 300, 1}, {0, 300, 1}, {0, 0, 1}, {500, 0, 1}}, box(400, -100, 450, 100)}, 100000, 2}, {"a border that comes back past its beginning", {{{100, 0, 1}, {300, 0, 1}, {300, 300, 1}, {0, 300, 1}, {0, 0, 1}, {200, 0, 1}}}, 90000, 1}, {"a curve and the same back", {{{0, 0, 1}, {300, 0, 1}, {500, 100, 0}, {500, 300, 1}, {500, 100, 0}, {300, 0, 1}, {300, 300, 1}, {0, 300, 1}}}, 90000, 1},
    {"no point on the curve", {{{0, 0, 0}, {600, 0, 0}, {600, 600, 0}, {0, 600, 0}}}, 360000 * 5 / 6.0, 1}, {"strokes one over another", {box(0, 100, 600, 200), box(0, 400, 600, 500), box(100, 0, 200, 600), box(400, 0, 500, 600)}, 4 * 60000 - 4 * 10000, 1}, {"a stroke through a hole", {box(0, 0, 600, 600), box(100, 100, 500, 500, true), box(250, -100, 350, 700)}, 360000 - 160000 + 20000 + 40000, 1},
    {"a hole gone round twice is still a hole", {box(0, 0, 600, 600), box(100, 100, 500, 500, true), box(100, 100, 500, 500, true), box(-50, -50, 650, 650)}, 490000 - 160000, 1}, {"nested five deep", {box(0, 0, 1000, 1000), box(100, 100, 900, 900, true), box(200, 200, 800, 800), box(300, 300, 700, 700, true), box(400, 400, 600, 600)}, 1000000 - 640000 + 360000 - 160000 + 40000, 3} };
  for (const bool cff : {false, true}) { Font0 f; f.cff = cff; std::vector<const Case*> in; for (const Case& c : l) { bool curve = false; for (const Ring0& r : c.r) for (const Dot& d : r) curve = curve || !d.on; if (cff && curve) continue; in.push_back(&c); f.l.push_back({(uint32_t)(0x4E00 + in.size()), 1000, c.r, {}}); } const Text s = fontOf(f); const FontFile F = open(s); for (size_t i = 0; i < in.size(); ++i) { same(std::string(cff ? "CFF: " : "") + in[i]->what, F, (uint32_t)(0x4E01 + i), in[i]->area, in[i]->islands, 1e-9); near(std::string("the referee: ") + in[i]->what, inside(in[i]->r, false), in[i]->area, 1e-3); } }
  // nothing, and refusals
  Font0 f = letters(); f.l.push_back({'0', 500, {box(0, 0, 300, 300), box(0, 0, 300, 300, true)}, {}}); f.l.push_back({'M', 500, {}, {{(int)f.l.size() + 1, 0, 0}}}); const Text s = fontOf(f); const FontFile F = open(s); auto text = [&](std::vector<uint32_t> c, TextOptions o = {}, double d = 1) { return [&F, c, o, d] { textSolids(F, c, d, o); }; }; TextOptions o;
  refused("blanks", "empty", text({' ', ' ', '\n'})); refused("no text", "empty", text({})); refused("two that take one another away", "empty", text({'0'})); refused("a letter the font has not", "glyph", text({'I', 'Q'})); refused("a letter made of itself", "font", text({'M'})); refused("a control character", "input", text({'I', 7})); refused("no depth", "input", text({'I'}, o, 0)); o.height = 0; refused("no height", "input", text({'I'}, o)); o.height = NAN; refused("a height that is no number", "input", text({'I'}, o)); o = {}; o.pitch = -1; refused("lines upwards", "input", text({'I'}, o)); refused("too much", "budget", text(std::vector<uint32_t>(501, 'I')));
  { TextReport R; ok(textSolids(F, {'I', 0xFE00, '\r', 0x200B, 0x3000, '\t', 'I'}, 1, {}, &R).size() == 2, "what is not seen is left out, blanks that the font has not are blanks"); }
  for (const char* k : {"", "abc", "wOFF00000000000000", "wOF200000000000000", "<html><body>not a font</body></html>", "ttcf"}) refused(std::string("no font: ") + k, "font", [&] { open(k); }); { Text z = "ttcf"; p32(z, 0x10000); p32(z, 0xFFFFFFFF); z += Text(100, 0); refused("a collection without end", "font", [&] { open(z); }); }
  for (size_t n : {13u, 100u, 300u, 700u}) refused("cut off after " + num((double)n), "font", [&] { const Text z = s.substr(0, n); textSolids(open(z), {'I'}, 1); }); { FontLimits L; L.bytes = 100; refused("too large", "budget", [&] { FontFile((const unsigned char*)s.data(), s.size(), 0, L); }); L = {}; L.points = 3; const FontFile T((const unsigned char*)s.data(), s.size(), 0, L); refused("too many points", "budget", [&] { textSolids(T, {'I'}, 1); }); }
}

static void any(int n) {
  int left = 0, met = 0; const int each = 25; for (int at = 0; at < n; at += each) { Font0 f; f.cff = at / each % 2; f.cid = N(0, 1); f.wide = N(0, 1); f.longLoca = N(0, 1);
    for (int i = 0; i < each; ++i) { Letter0 q; q.code = (uint32_t)(0x3042 + i); q.wide = 1000; const int grid = i % 5 == 0 ? 100 : 1, rings = N(1, 5); auto pick = [&] { return grid * N(0, 1000 / grid); };
      for (int r = 0; r < rings; ++r) { Ring0 z; const int m = N(3, 8); if (N(0, 2)) { const int cx = N(150, 850), cy = N(150, 850), R = N(60, 140 + 300 * N(0, 1)); for (int k = 0; k < m; ++k) { const double a = TWO_PI * (k + U(0, 0.7)) / m, d = R * U(0.4, 1); z.push_back({grid * (int)std::lround((cx + d * std::cos(a)) / grid), grid * (int)std::lround((cy + d * std::sin(a)) / grid), 1}); } } else for (int k = 0; k < m; ++k) z.push_back({pick(), pick(), 1});
        if (f.cff) { Ring0 y; for (int k = 0; k < m; ++k) { y.push_back(z[(size_t)k]); if (N(0, 1)) { const Dot &a = z[(size_t)k], &b = z[(size_t)((k + 1) % m)]; for (int e : {1, 2}) y.push_back({(a.x * (3 - e) + b.x * e) / 3 + N(-90, 90), (a.y * (3 - e) + b.y * e) / 3 + N(-90, 90), 0}); } } z = y; } else for (int k = 1; k < m; ++k) z[(size_t)k].on = N(0, 2) > 0;
        if (N(0, 1)) std::reverse(z.begin(), z.end()); if (f.cff) { while (!z[0].on) std::rotate(z.begin(), z.begin() + 1, z.end()); } q.r.push_back(z); }
      f.l.push_back(q); }
    const Text s = fontOf(f); const FontFile F = open(s); for (const Letter0& q : f.l) { const double a = inside(q.r, f.cff); if (a < 100) continue; TextReport R; const std::string w = "random " + std::to_string(at) + "/" + num(q.code - 0x3042); if (!same(w, F, q.code, a, -1, 3e-3 * std::max(1.0, 100000 / a), true)) { ++left; try { textSolids(F, {q.code}, 1); } catch (const FastError& e) { std::printf("  %s left out: %s: %s\n", w.c_str(), e.kind.c_str(), e.what()); } } else { textSheets(F, {q.code}, {}, &R); met += R.mended; } } }
  std::printf("  random letters: %d, borders that met in %d, refused %d\n", n, met, left); ok(left * 100 <= n, "hardly any random letter is refused: " + std::to_string(left)); ok(met * 2 > n, "most of them have borders that meet"); }

static void spoilt(int n) {
  Font0 a = letters(), b; b.cff = true; b.cid = true; b.l.push_back({'I', 500, {box(0, 0, 300, 600), {{400, 0, 1}, {500, 0, 0}, {600, 100, 0}, {600, 300, 1}}}, {}}); const std::vector<Text> l{fontOf(a), fontOf(b), collection({a, b})}; int read = 0, no = 0;
  for (int i = 0; i < n; ++i) { Text s = l[(size_t)i % l.size()]; const int k = N(1, 6); for (int j = 0; j < k; ++j) { const size_t at = g() % s.size(); if (const int how = N(0, 3)) s[at] = (char)(how == 1 ? N(0, 255) : how == 2 ? 255 : s[at] ^ (1 << N(0, 7))); else if (N(0, 3) == 0) s.resize(std::max<size_t>(at, 1)); }
    std::vector<unsigned char> heap(s.begin(), s.end()); /* (of its very size: a sanitizer sees a step too far) */ try { const FontFile F(heap.data(), heap.size(), i % 3 == 2 ? N(0, 1) : 0); for (const uint32_t c : std::vector<uint32_t>{'I', 'O', 0x56DE, 0x5415}) { const int q = F.glyph(c); F.advance(q); for (const FontContour& z : F.outline(q)) for (const FontPiece& p : z) if (!std::isfinite(p.p[0][0])) ok(false, "a point that is no number"); } ++read; if (i % 10 == 0) textCurves(F, {'I'}); } catch (const FastError&) { ++no; } catch (const std::exception& e) { ok(false, std::string("a spoilt file: ") + e.what()); } ++g_n; }
  std::printf("  spoilt files: %d read, %d refused\n", read, no); ok(read > n / 20 && no > n / 20, "both happen"); }

int main() {
  auto env = [](const char* k, int d) { const char* s = std::getenv(k); return s ? std::atoi(s) : d; }; const int n = env("FBT_N", 300); g.seed((unsigned)env("FBT_SEED", 1));
  if (const char* w = std::getenv("FBT_WRITE")) { std::ofstream o(w, std::ios::binary); const Text s = fontOf(letters()); o.write(s.data(), (std::streamsize)s.size()); std::printf("%s: %zu bytes\n", w, s.size()); return 0; }
  known(); awkward(); any(n); spoilt(4 * n); std::printf("%s: %d checks, %d failed\n", g_bad ? "FAILED" : "ok", g_n, g_bad); return g_bad ? 1 : 0; }
