// fast/fb_text_font.hpp — the outlines of letters out of a font file: TrueType (.ttf), OpenType with CFF outlines (.otf), and collections of either (.ttc, .otc).
//
//   FontFile f(bytes, n, which)     which: of a collection, from 0. The bytes are copied nowhere: they have to stay as long as f does
//     f.count                       how many fonts the file holds.   f.name   what the font calls itself (UTF-8, may be empty)
//     f.upem, f.cap, f.pitch        units to the em; the height of a capital; from one line to the next (all in units of the font)
//     f.glyph(code)                 the number of the letter for a character, 0: the font has none
//     f.advance(glyph)              how far on the next letter stands
//     f.outline(glyph)              its closed borders, piece by piece: straight, quadratic or cubic. Filled is what they go round (nonzero winding)
//
// A font file is not to be trusted. Every number is read with its place checked against the end of the file, every count, depth and sum has a bound (FontLimits), and what does not hold is refused:
// FastError "font" (not a font, damaged, or of a kind that is not read: WOFF, bitmaps only, CFF2), "budget" (within the rules but larger than any real font).
// Not read: kerning and other rules of setting (GPOS, GSUB), the axes of a variable font (it comes in its default form), hints, colours.
#pragma once
#include "fb.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

namespace fb {

struct FontLimits { size_t bytes = 128u << 20; int tables = 512, fonts = 256, points = 20000, contours = 2000, parts = 256, depth = 8, steps = 200000; };

struct FontPiece { int deg = 1; std::array<double, 2> p[4]; };  // p[0] .. p[deg]
using FontContour = std::vector<FontPiece>;

namespace ffont {

using XY = std::array<double, 2>;
[[noreturn]] inline void bad(const std::string& why) { throw FastError("font", why); }

// a stretch of the file. Nothing outside of it can be read
struct Bytes {
  const unsigned char* p = nullptr; size_t n = 0;
  void need(size_t at, size_t k) const { if (at > n || k > n - at) bad("the file ends too early, or points outside of itself"); }
  unsigned u8(size_t at) const { need(at, 1); return p[at]; }
  unsigned u16(size_t at) const { need(at, 2); return (unsigned)p[at] << 8 | p[at + 1]; }
  int s16(size_t at) const { const int v = (int)u16(at); return v >= 0x8000 ? v - 0x10000 : v; }
  uint32_t u32(size_t at) const { need(at, 4); return (uint32_t)p[at] << 24 | (uint32_t)p[at + 1] << 16 | (uint32_t)p[at + 2] << 8 | p[at + 3]; }
  Bytes part(size_t at, size_t k) const { need(at, k); return {p + at, k}; }
  Bytes from(size_t at) const { need(at, 0); return {p + at, n - at}; }
};

// ---- CFF: an INDEX (a list of byte strings) and a DICT (numbers, then what they are for)
struct Index { Bytes b; size_t count = 0, size = 0, data = 0, end = 0;
  size_t off(size_t i) const { size_t v = 0; for (size_t k = 0; k < size; ++k) v = v << 8 | b.u8(3 + i * size + k); return v; }
  Bytes at(size_t i) const { if (i >= count) bad("a part that the file does not hold is asked for"); const size_t x = off(i), y = off(i + 1); if (x < 1 || y < x) bad("a list of the file runs backwards"); return b.part(data + x, y - x); } };
inline Index indexAt(const Bytes& b) {
  Index x; x.b = b; x.count = b.u16(0); if (!x.count) { x.end = 2; return x; } x.size = b.u8(2); if (x.size < 1 || x.size > 4) bad("a list of the file has offsets of no size"); b.need(3, (x.count + 1) * x.size); x.data = 2 + (x.count + 1) * x.size;
  const size_t last = x.off(x.count); if (last < 1) bad("a list of the file runs backwards"); x.end = x.data + last; b.need(x.end, 0); return x; }

inline std::map<int, std::vector<double>> dict(const Bytes& b) {
  std::map<int, std::vector<double>> d; std::vector<double> v; size_t i = 0;
  while (i < b.n) { const unsigned c = b.u8(i++);
    if (c <= 21) { int k = (int)c; if (c == 12) k = 1200 + (int)b.u8(i++); d[k] = v; v.clear(); continue; }
    if (c == 28) { v.push_back(b.s16(i)); i += 2; } else if (c == 29) { v.push_back((double)(int32_t)b.u32(i)); i += 4; }
    else if (c == 30) { std::string s; for (bool on = true; on;) { const unsigned h = b.u8(i++); for (const unsigned q : {h >> 4, h & 15u}) { if (q == 15) { on = false; break; } if (q < 10) s += (char)('0' + q); else if (q == 10) s += '.'; else if (q == 11) s += 'E'; else if (q == 12) s += "E-"; else if (q == 14) s += '-'; } if (s.size() > 64) bad("a number of the file does not end"); } v.push_back(std::atof(s.c_str())); }
    else if (c >= 32 && c <= 246) v.push_back((int)c - 139); else if (c >= 247 && c <= 250) v.push_back(((int)c - 247) * 256 + (int)b.u8(i++) + 108); else if (c >= 251 && c <= 254) v.push_back(-((int)c - 251) * 256 - (int)b.u8(i++) - 108); else bad("a number of an unknown kind");
    if (v.size() > 64) bad("too many numbers in a row"); }
  return d; }
inline size_t place(const std::map<int, std::vector<double>>& d, int key, size_t which = 0) { const auto i = d.find(key); if (i == d.end() || which >= i->second.size()) return 0; const double v = i->second[which]; if (!(v >= 0 && v < 4294967296.0) || v != std::floor(v)) bad("a place in the file is no whole number"); return (size_t)v; }

struct Pen { std::vector<FontContour> out; XY at{0, 0}, start{0, 0}; bool open = false; const FontLimits& lim; int pieces = 0; explicit Pen(const FontLimits& l) : lim(l) {}
  void add(const FontPiece& q) { if (++pieces > lim.points) throw FastError("budget", "a letter of too many points"); out.back().push_back(q); }
  void close() { if (open && (at[0] != start[0] || at[1] != start[1])) line(start); open = false; if (!out.empty() && out.back().empty()) out.pop_back(); }
  void move(const XY& p) { close(); if ((int)out.size() >= lim.contours) throw FastError("budget", "a letter of too many borders"); out.emplace_back(); start = at = p; open = true; }
  void need() const { if (!open) bad("a letter draws before it begins"); }
  void line(const XY& p) { need(); if (p == at) return; FontPiece q; q.p[0] = at; q.p[1] = p; add(q); at = p; }
  void quad(const XY& a, const XY& p) { need(); if (p == at && a == at) return; FontPiece q; q.deg = 2; q.p[0] = at; q.p[1] = a; q.p[2] = p; add(q); at = p; }
  void cubic(const XY& a, const XY& b, const XY& p) { need(); if (p == at && a == at && b == at) return; FontPiece q; q.deg = 3; q.p[0] = at; q.p[1] = a; q.p[2] = b; q.p[3] = p; add(q); at = p; } };

// a letter of a CFF font is a small program (Type 2 charstring) on a stack of at most 48 numbers
struct Program { const Index &global, local; Pen& pen; const FontLimits& lim; std::vector<double> v; int hints = 0, steps = 0; bool wide = false, done = false;
  void by(double dx, double dy) { pen.line({pen.at[0] + dx, pen.at[1] + dy}); }
  void curve(double a, double b, double c, double d, double e, double f) { const XY p{pen.at[0] + a, pen.at[1] + b}, q{p[0] + c, p[1] + d}; pen.cubic(p, q, {q[0] + e, q[1] + f}); }
  void width(size_t want) { if (!wide && v.size() > want) v.erase(v.begin()); wide = true; }  // (the first that clears the stack may have the width of the letter in front)
  void stems() { if (!wide && v.size() % 2) v.erase(v.begin()); wide = true; hints += (int)v.size() / 2; v.clear(); if (hints > 512) bad("a letter of too many hints"); }
  void need(size_t k) const { if (v.size() < k) bad("a letter lacks numbers"); }
  void run(const Bytes& b, int deep) {
    if (deep > 10) bad("the parts of a letter call one another too deep"); size_t i = 0;
    while (i < b.n && !done) {
      if (++steps > lim.steps) throw FastError("budget", "a letter of too many steps"); const unsigned c = b.u8(i++);
      if (c == 28) { v.push_back(b.s16(i)); i += 2; } else if (c == 255) { v.push_back((double)(int32_t)b.u32(i) / 65536.0); i += 4; } else if (c >= 32) { if (c <= 246) v.push_back((int)c - 139); else if (c <= 250) v.push_back(((int)c - 247) * 256 + (int)b.u8(i++) + 108); else v.push_back(-((int)c - 251) * 256 - (int)b.u8(i++) - 108); }
      else { const size_t n = v.size(); switch (c) {
        case 1: case 3: case 18: case 23: stems(); break;
        case 19: case 20: stems(); i += (size_t)(hints + 7) / 8; b.need(i, 0); break;
        case 21: width(2); need(2); pen.move({pen.at[0] + v[0], pen.at[1] + v[1]}); v.clear(); break;
        case 22: width(1); need(1); pen.move({pen.at[0] + v[0], pen.at[1]}); v.clear(); break;
        case 4: width(1); need(1); pen.move({pen.at[0], pen.at[1] + v[0]}); v.clear(); break;
        case 5: for (size_t k = 0; k + 2 <= n; k += 2) by(v[k], v[k + 1]); v.clear(); break;
        case 6: case 7: { bool flat = c == 6; for (size_t k = 0; k < n; ++k, flat = !flat) flat ? by(v[k], 0) : by(0, v[k]); v.clear(); break; }
        case 8: for (size_t k = 0; k + 6 <= n; k += 6) curve(v[k], v[k + 1], v[k + 2], v[k + 3], v[k + 4], v[k + 5]); v.clear(); break;
        case 24: { need(2); size_t k = 0; for (; k + 8 <= n; k += 6) curve(v[k], v[k + 1], v[k + 2], v[k + 3], v[k + 4], v[k + 5]); if (k + 2 <= n) by(v[k], v[k + 1]); v.clear(); break; }
        case 25: { need(6); size_t k = 0; for (; k + 8 <= n; k += 2) by(v[k], v[k + 1]); curve(v[k], v[k + 1], v[k + 2], v[k + 3], v[k + 4], v[k + 5]); v.clear(); break; }
        case 26: { size_t k = n % 4 ? 1 : 0; double x = k ? v[0] : 0; for (; k + 4 <= n; k += 4) { curve(x, v[k], v[k + 1], v[k + 2], 0, v[k + 3]); x = 0; } v.clear(); break; }
        case 27: { size_t k = n % 4 ? 1 : 0; double y = k ? v[0] : 0; for (; k + 4 <= n; k += 4) { curve(v[k], y, v[k + 1], v[k + 2], v[k + 3], 0); y = 0; } v.clear(); break; }
        case 30: case 31: { bool flat = c == 31; for (size_t k = 0; k + 4 <= n; k += 4, flat = !flat) { const double z = n - k == 5 ? v[k + 4] : 0; if (flat) curve(v[k], 0, v[k + 1], v[k + 2], z, v[k + 3]); else curve(0, v[k], v[k + 1], v[k + 2], v[k + 3], z); } v.clear(); break; }
        case 10: case 29: { need(1); const Index& s = c == 10 ? local : global; const double k = v.back() + (s.count < 1240 ? 107 : s.count < 33900 ? 1131 : 32768); v.pop_back(); if (!(k >= 0 && k < (double)s.count)) bad("a letter calls a part that is not there"); run(s.at((size_t)k), deep + 1); break; }
        case 11: return;
        case 14: if (n >= 4) bad("a letter made of two others in the old way"); pen.close(); done = true; return;
        case 12: { const unsigned e = b.u8(i++);
          if (e == 35) { need(12); curve(v[0], v[1], v[2], v[3], v[4], v[5]); curve(v[6], v[7], v[8], v[9], v[10], v[11]); }
          else if (e == 34) { need(7); curve(v[0], 0, v[1], v[2], v[3], 0); curve(v[4], 0, v[5], -v[2], v[6], 0); }
          else if (e == 36) { need(9); curve(v[0], v[1], v[2], v[3], v[4], 0); curve(v[5], 0, v[6], v[7], v[8], -(v[1] + v[3] + v[7])); }
          else if (e == 37) { need(11); const double x = v[0] + v[2] + v[4] + v[6] + v[8], y = v[1] + v[3] + v[5] + v[7] + v[9]; const bool flat = std::fabs(x) > std::fabs(y); curve(v[0], v[1], v[2], v[3], v[4], v[5]); curve(v[6], v[7], v[8], v[9], flat ? v[10] : -x, flat ? -y : v[10]); }
          else bad("a letter uses a step that is not read"); v.clear(); break; }
        default: bad("a letter uses a step that is not known"); } }
      if (v.size() > 48) bad("a letter piles up too many numbers"); } } };

inline void utf8(std::string& s, uint32_t c) { if (c < 0x80) s += (char)c; else if (c < 0x800) { s += (char)(0xC0 | c >> 6); s += (char)(0x80 | (c & 63)); } else if (c < 0x10000) { s += (char)(0xE0 | c >> 12); s += (char)(0x80 | (c >> 6 & 63)); s += (char)(0x80 | (c & 63)); } else { s += (char)(0xF0 | c >> 18); s += (char)(0x80 | (c >> 12 & 63)); s += (char)(0x80 | (c >> 6 & 63)); s += (char)(0x80 | (c & 63)); } }

}  // namespace ffont

class FontFile {
  using Bytes = ffont::Bytes; using XY = ffont::XY;
  FontLimits lim; std::map<uint32_t, Bytes> table; Bytes cmap_; int cmapKind = 0, glyphs = 0, metrics = 0; bool longLoca = false, cff = false, symbol = false;
  ffont::Index chars, global; std::vector<ffont::Index> local; Bytes select; int selectKind = -1;
  static constexpr uint32_t tag(const char* s) { return (uint32_t)(unsigned char)s[0] << 24 | (uint32_t)(unsigned char)s[1] << 16 | (uint32_t)(unsigned char)s[2] << 8 | (uint32_t)(unsigned char)s[3]; }
  bool has(const char* s) const { return table.count(tag(s)) > 0; }
  const Bytes& need(const char* s) const { const auto i = table.find(tag(s)); if (i == table.end()) ffont::bad(std::string("the font has no table ") + s); return i->second; }

  void readCff(const Bytes& b) {
    if (b.u8(0) != 1) ffont::bad("outlines of a kind that is not read (CFF2)"); const ffont::Index names = ffont::indexAt(b.from(b.u8(2))); size_t at = b.u8(2) + names.end; const ffont::Index tops = ffont::indexAt(b.from(at)); at += tops.end; at += ffont::indexAt(b.from(at)).end; global = ffont::indexAt(b.from(at));
    const auto top = ffont::dict(tops.at(0)); if (top.count(1206) && ffont::place(top, 1206) != 2) ffont::bad("letters of an old kind (Type 1)"); const size_t c = ffont::place(top, 17); if (!c) ffont::bad("the font has no letters"); chars = ffont::indexAt(b.from(c));
    auto subrs = [&](const std::map<int, std::vector<double>>& d) { const size_t n = ffont::place(d, 18, 0), o = ffont::place(d, 18, 1); if (!n) return ffont::Index(); const size_t s = ffont::place(ffont::dict(b.part(o, n)), 19); if (!s) return ffont::Index(); return ffont::indexAt(b.from(o).from(s)); };
    if (const size_t a = ffont::place(top, 1236)) { const ffont::Index fd = ffont::indexAt(b.from(a)); if (fd.count > 256) ffont::bad("too many parts of the font"); for (size_t i = 0; i < fd.count; ++i) local.push_back(subrs(ffont::dict(fd.at(i)))); const size_t s = ffont::place(top, 1237); if (!s) ffont::bad("the font does not tell which part a letter is of"); select = b.from(s); selectKind = (int)select.u8(0); if (selectKind != 0 && selectKind != 3) ffont::bad("the font does not tell which part a letter is of"); }
    else local.push_back(subrs(top));
    glyphs = std::min(glyphs, (int)chars.count); cff = true; }
  size_t partOf(int g) const { if (selectKind < 0) return 0; if (selectKind == 0) return select.u8(1 + (size_t)g); size_t lo = 0, hi = select.u16(1); if (!hi) ffont::bad("the font does not tell which part a letter is of"); while (hi - lo > 1) { const size_t m = (lo + hi) / 2; (select.u16(3 + 3 * m) <= (unsigned)g ? lo : hi) = m; } return select.u8(5 + 3 * lo); }

  void readCmap() {
    const Bytes& b = need("cmap"); const unsigned n = b.u16(2); int best = 0; for (unsigned i = 0; i < n; ++i) { const unsigned who = b.u16(4 + 8 * (size_t)i), how = b.u16(6 + 8 * (size_t)i); const size_t at = b.u32(8 + 8 * (size_t)i); if (at >= b.n) continue; const int kind = (int)b.u16(at); if (kind != 0 && kind != 4 && kind != 6 && kind != 12) continue;
      const bool uni = who == 0 || (who == 3 && (how == 1 || how == 10)); const int r = (uni ? 100 : who == 3 && how == 0 ? 50 : who == 1 && how == 0 ? 10 : 0); if (!r || (kind == 12 && !uni)) continue; if (r + kind > best) { best = r + kind; cmapKind = kind; cmap_ = b.from(at); symbol = r == 50; } }
    if (!best) ffont::bad("the font does not tell which letter stands for which character"); }
  int look(uint32_t c) const {
    const Bytes& b = cmap_; if (cmapKind == 0) return c < 256 ? (int)b.u8(6 + c) : 0; if (cmapKind == 6) { const unsigned a = b.u16(6), n = b.u16(8); return c >= a && c - a < n ? (int)b.u16(10 + 2 * (size_t)(c - a)) : 0; }
    if (cmapKind == 12) { size_t lo = 0, hi = b.u32(12); if (hi > b.n / 12) ffont::bad("a table of characters longer than the file"); while (lo < hi) { const size_t m = (lo + hi) / 2, at = 16 + 12 * m; if (c > b.u32(at + 4)) lo = m + 1; else if (c < b.u32(at)) hi = m; else { const uint64_t g = (uint64_t)b.u32(at + 8) + (c - b.u32(at)); return g < 65536 ? (int)g : 0; } } return 0; }
    if (c > 0xFFFF) return 0; const size_t n = b.u16(6) / 2; size_t lo = 0, hi = n; while (lo < hi) { const size_t m = (lo + hi) / 2; if (b.u16(14 + 2 * m) < c) lo = m + 1; else hi = m; } if (lo >= n) return 0;
    const size_t s = 16 + 2 * n + 2 * lo; const unsigned a = b.u16(s); if (a > c) return 0; const unsigned d = b.u16(s + 2 * n); const size_t ro = s + 4 * n; const unsigned r = b.u16(ro); if (!r) return (int)((c + d) & 0xFFFF); const unsigned g = b.u16(ro + r + 2 * (size_t)(c - a)); return g ? (int)((g + d) & 0xFFFF) : 0; }

  // TrueType: points on and off the curve; between two that are off lies one that is on
  struct Dot { XY p; bool on; }; struct Raw { std::vector<Dot> p; std::vector<size_t> end; };
  Bytes glyf(int g) const { const Bytes &l = need("loca"), &b = need("glyf"); const size_t i = (size_t)g, x = longLoca ? l.u32(4 * i) : 2 * (size_t)l.u16(2 * i), y = longLoca ? l.u32(4 * i + 4) : 2 * (size_t)l.u16(2 * i + 2); if (y < x) ffont::bad("the letters of the file run backwards"); return b.part(x, y - x); }
  void raw(int g, Raw& out, int deep, int& parts) const {
    if (g < 0 || g >= glyphs) ffont::bad("a letter that the font does not hold"); if (deep > lim.depth) ffont::bad("letters made of one another without end"); if (++parts > lim.parts) throw FastError("budget", "a letter of too many parts"); const Bytes b = glyf(g); if (!b.n) return; const int nc = b.s16(0); size_t i = 10;
    if (nc >= 0) {
      if (!nc) return; if ((int)out.end.size() + nc > lim.contours) throw FastError("budget", "a letter of too many borders"); const size_t base = out.p.size(); int last = -1; for (int k = 0; k < nc; ++k, i += 2) { const int e = (int)b.u16(i); if (e < last || (e == last && k)) ffont::bad("the borders of a letter run backwards"); last = e; out.end.push_back(base + (size_t)e + 1); }
      const size_t n = (size_t)last + 1; if (base + n > (size_t)lim.points) throw FastError("budget", "a letter of too many points"); i += 2 + b.u16(i); std::vector<unsigned char> f; while (f.size() < n) { const unsigned c = b.u8(i++); int k = c & 8 ? (int)b.u8(i++) + 1 : 1; while (k-- > 0) { if (f.size() >= n) ffont::bad("a letter has more marks than points"); f.push_back((unsigned char)c); } }
      out.p.resize(base + n); for (const int a : {0, 1}) { const unsigned small = a ? 4 : 2, same = a ? 32 : 16; int v = 0; for (size_t k = 0; k < n; ++k) { if (f[k] & small) { const int d = (int)b.u8(i++); v += f[k] & same ? d : -d; } else if (!(f[k] & same)) { v += b.s16(i); i += 2; } out.p[base + k].p[(size_t)a] = v; out.p[base + k].on = f[k] & 1; } }
      return; }
    // made of others
    const size_t mine = out.p.size(); for (unsigned fl = 32; fl & 32;) { fl = b.u16(i); const int part = (int)b.u16(i + 2); i += 4; int a1, a2; if (fl & 1) { a1 = fl & 2 ? b.s16(i) : (int)b.u16(i); a2 = fl & 2 ? b.s16(i + 2) : (int)b.u16(i + 2); i += 4; } else { a1 = (int)b.u8(i); a2 = (int)b.u8(i + 1); if (fl & 2) { if (a1 > 127) a1 -= 256; if (a2 > 127) a2 -= 256; } i += 2; }
      double m[4] = {1, 0, 0, 1}; auto f = [&] { const double x = b.s16(i) / 16384.0; i += 2; return x; }; if (fl & 8) m[0] = m[3] = f(); else if (fl & 64) { m[0] = f(); m[3] = f(); } else if (fl & 128) for (double& x : m) x = f();
      const size_t from = out.p.size(); raw(part, out, deep + 1, parts); for (size_t k = from; k < out.p.size(); ++k) { const XY q = out.p[k].p; out.p[k].p = {m[0] * q[0] + m[2] * q[1], m[1] * q[0] + m[3] * q[1]}; }
      double dx = a1, dy = a2; if (!(fl & 2)) { const size_t x = mine + (size_t)a1, y = from + (size_t)a2; if (x >= from || y >= out.p.size()) ffont::bad("a letter is tied to a point that is not there"); dx = out.p[x].p[0] - out.p[y].p[0]; dy = out.p[x].p[1] - out.p[y].p[1]; } else if ((fl & 0x800) && !(fl & 0x1000)) { dx *= std::hypot(m[0], m[1]); dy *= std::hypot(m[2], m[3]); }
      for (size_t k = from; k < out.p.size(); ++k) { out.p[k].p[0] += dx; out.p[k].p[1] += dy; } } }

  void readName() {
    if (!has("name")) return; const Bytes& b = need("name"); const size_t n = b.u16(2), text = b.u16(4); int best = 0; for (size_t i = 0; i < n; ++i) { const size_t r = 6 + 12 * i; const unsigned who = b.u16(r), lang = b.u16(r + 4), id = b.u16(r + 6), len = b.u16(r + 8), off = b.u16(r + 10); if (id != 4 || (who != 3 && who != 0)) continue; const int k = lang == 0x411 ? 3 : lang == 0x409 ? 2 : 1; if (k <= best || text + off + (size_t)len > b.n) continue;
      best = k; name.clear(); for (size_t q = 0; q + 1 < std::min<size_t>(len, 200); q += 2) { uint32_t c = b.u16(text + off + q); if (c >= 0xD800 && c < 0xDC00 && q + 3 < len) { const uint32_t d = b.u16(text + off + q + 2); if (d >= 0xDC00 && d < 0xE000) { c = 0x10000 + ((c - 0xD800) << 10) + (d - 0xDC00); q += 2; } } if (c < 32 || c == 127 || (c >= 0xD800 && c < 0xE000)) c = ' '; ffont::utf8(name, c); } } }

 public:
  int count = 1; double upem = 0, cap = 0, pitch = 0; std::string name;

  FontFile(const unsigned char* data, size_t n, int which = 0, const FontLimits& l = {}) : lim(l) {
    const Bytes all{data, n}; if (n > lim.bytes) throw FastError("budget", "a font file of more than " + std::to_string(lim.bytes >> 20) + " MB"); if (n < 12) ffont::bad("this is no font file"); size_t at = 0; uint32_t kind = all.u32(0);
    if (kind == tag("ttcf")) { const uint32_t k = all.u32(8); if (k < 1 || k > (uint32_t)lim.fonts) ffont::bad("a collection of no fonts, or of too many"); count = (int)k; if (which < 0 || which >= count) throw FastError("input", "the file holds " + std::to_string(count) + " fonts"); at = all.u32(12 + 4 * (size_t)which); kind = all.u32(at); } else if (which) throw FastError("input", "the file holds one font");
    if (kind == tag("wOFF") || kind == tag("wOF2")) ffont::bad("a packed font for web pages (WOFF): take the TTF or the OTF"); if (kind != 0x00010000 && kind != tag("OTTO") && kind != tag("true")) ffont::bad("this is no font file");
    const int nt = (int)all.u16(at + 4); if (nt > lim.tables) ffont::bad("too many tables"); for (int i = 0; i < nt; ++i) { const size_t r = at + 12 + 16 * (size_t)i; table[all.u32(r)] = all.part(all.u32(r + 8), all.u32(r + 12)); }
    const Bytes &head = need("head"), &maxp = need("maxp"), &hhea = need("hhea"); upem = head.u16(18); if (!(upem >= 16 && upem <= 16384)) ffont::bad("units of no size"); longLoca = head.s16(50) != 0; glyphs = (int)maxp.u16(4); metrics = (int)hhea.u16(34); if (metrics < 1) ffont::bad("the letters have no widths"); need("hmtx");
    if (has("CFF ")) readCff(need("CFF ")); else if (has("glyf") && has("loca")) {} else if (has("CFF2")) ffont::bad("outlines of a kind that is not read (CFF2)"); else ffont::bad("the font has no outlines, only pictures"); readCmap(); readName();
    pitch = hhea.s16(4) - hhea.s16(6) + hhea.s16(8); if (!(pitch > 0.2 * upem && pitch < 5 * upem)) pitch = 1.2 * upem;
    if (has("OS/2")) { const Bytes& o = need("OS/2"); if (o.n >= 90 && o.u16(0) >= 2) cap = o.s16(88); }
    if (!(cap > 0.2 * upem && cap < 2 * upem)) { cap = 0; try { if (const int g = glyph('H')) for (const FontContour& c : outline(g)) for (const FontPiece& q : c) cap = std::max(cap, q.p[0][1]); } catch (const FastError&) {} if (!(cap > 0.2 * upem && cap < 2 * upem)) cap = 0.7 * upem; } }

  int glyph(uint32_t c) const { int g = look(c); if (!g && symbol && c < 256) g = look(0xF000 + c); return g < glyphs ? g : 0; }
  double advance(int g) const { return need("hmtx").u16(4 * (size_t)std::min(std::max(g, 0), metrics - 1)); }

  std::vector<FontContour> outline(int g) const {
    if (g < 0 || g >= glyphs) ffont::bad("a letter that the font does not hold"); ffont::Pen pen(lim);
    if (cff) { const size_t k = partOf(g); if (k >= local.size()) ffont::bad("a letter of a part that is not there"); ffont::Program p{global, local[k], pen, lim, {}, 0, 0, false, false}; p.run(chars.at((size_t)g), 0); pen.close(); return pen.out; }
    Raw r; int parts = 0; raw(g, r, 0, parts); size_t a = 0; for (const size_t e : r.end) { const size_t n = e - a; const Dot* d = &r.p[a]; a = e; if (n < 2) continue; auto mid = [](const XY& x, const XY& y) { return XY{0.5 * (x[0] + y[0]), 0.5 * (x[1] + y[1])}; };
      size_t s = 0; while (s < n && !d[s].on) ++s; const bool none = s == n; if (none) s = 0; const XY first = none ? mid(d[n - 1].p, d[0].p) : d[s].p; pen.move(first); const XY* off = nullptr; for (size_t k = none ? 0 : 1; k < (none ? n : n + 1); ++k) { const Dot& q = d[(s + k) % n]; if (q.on) { off ? pen.quad(*off, q.p) : pen.line(q.p); off = nullptr; } else { if (off) pen.quad(*off, mid(*off, q.p)); off = &q.p; } } if (off) pen.quad(*off, first); pen.close(); }
    return pen.out; }
};

}  // namespace fb
