// fast/fb_text.hpp — writing as curves, flat faces or solids, with the letters of a font file (Rhino: TextObject). The file is read by fb_text_font.hpp.
//
//   textCurves(font, codes, options, &report)          the closed borders of all letters, each once and none across another
//   textSheets(font, codes, options, &report)          flat faces with their holes, one for every island ("i" has two)
//   textSolids(font, codes, depth, options, &report)   these made thick along z of the frame (depth < 0: the other way)
//
// codes: the characters (Unicode), '\n' begins a line. options: how high a capital is, where the first line begins (its left end, on the line the letters stand on), which way it runs (x of the
// frame), how much farther apart the letters stand, the distance of the lines, which side the lines are even on.
// Filled is what the borders of a letter go round, as the font means it (nonzero winding): strokes that lie over one another are one, a border run the same way inside another is no hole. Where borders
// meet, the areas between them are found (fb_wire_cells.hpp) and counted from the outside inwards.
// Pieces that go on in one another without a corner become one curve, so that a round has one wall. Nothing is bent for it: the curves are those of the font, to the last digit but the scale.
// The curves run with what is filled on their left.
// Refused (FastError): glyph: the font has no such letter (which one is told); font, budget: fb_text_font.hpp; input; empty: nothing but blanks.
#pragma once
#include "fb_extrude.hpp"
#include "fb_text_font.hpp"
#include "fb_wire_cells.hpp"
#include <cstdio>
#include <map>

namespace fb {

struct TextOptions { double height = 10, gap = 0, pitch = 1; int align = 0; Frame at; size_t most = 500; };  // gap: added between two letters. pitch: 1 as the font has it. align: 0 left, 1 middle, 2 right. most: how many characters
struct TextReport { int letters = 0, lines = 0, islands = 0, mended = 0; double width = 0; };                  // mended: letters whose borders ran over one another. width: of the longest line

namespace ftext {

using XY = std::array<double, 2>;
inline XY sub(const XY& a, const XY& b) { return {a[0] - b[0], a[1] - b[1]}; }
inline double cr(const XY& a, const XY& b) { return a[0] * b[1] - a[1] * b[0]; }
inline double in(const XY& a, const XY& b) { return a[0] * b[0] + a[1] * b[1]; }
inline double len(const XY& a) { return std::hypot(a[0], a[1]); }

// one border as a path in the plane z = 0, k times as large. Empty: it goes round nothing
inline Path pathOf(FontContour c, double k) {
  // what goes out and comes back the same way goes round nothing, whatever it is part of: a curve whose points lie on one line is the way between its ends; two straight pieces that turn back on one another are
  // the way from the first to the last; a curve and the same backwards are nothing. (fb_wire_cells.hpp does not see where two neighbours fold)
  for (FontPiece& q : c) if (q.deg > 1) { XY d{0, 0}; for (int i = 1; i <= q.deg; ++i) if (len(sub(q.p[i], q.p[0])) > len(d)) d = sub(q.p[i], q.p[0]); bool flat = true; for (int i = 1; i <= q.deg; ++i) flat = flat && std::fabs(cr(d, sub(q.p[i], q.p[0]))) <= 1e-12 * in(d, d); if (flat) { q.p[1] = q.p[q.deg]; q.deg = 1; } }
  { std::vector<FontPiece> r; auto back = [](const FontPiece& a, const FontPiece& b) { if (a.deg != b.deg) return false; if (a.deg == 1) { const XY x = sub(a.p[1], a.p[0]), y = sub(b.p[1], b.p[0]); return std::fabs(cr(x, y)) <= 1e-12 * len(x) * len(y) && in(x, y) < 0; } for (int i = 0; i <= a.deg; ++i) if (a.p[i] != b.p[a.deg - i]) return false; return true; };
    auto take = [&](FontPiece q) { while (true) { if (q.deg == 1 && q.p[0] == q.p[1]) return; if (r.empty() || !back(r.back(), q)) break; const XY from = r.back().p[0]; r.pop_back(); if (q.deg > 1) return; q.p[0] = from; } r.push_back(q); }; for (const FontPiece& q : c) take(q);
    while (r.size() > 1 && back(r.back(), r[0])) { FontPiece q = r[0]; r.erase(r.begin()); const XY from = r.back().p[0]; r.pop_back(); if (q.deg > 1) continue; q.p[0] = from; if (q.p[0] != q.p[1]) { if (!r.empty() && back(r.back(), q)) take(q); else r.insert(r.begin(), q); } } c = std::move(r); if (c.empty()) return {}; }
  { XY o = c[0].p[0], d{0, 0}; for (const FontPiece& q : c) for (int i = 0; i <= q.deg; ++i) if (len(sub(q.p[i], o)) > len(d)) d = sub(q.p[i], o); bool line = true; for (const FontPiece& q : c) for (int i = 0; i <= q.deg; ++i) line = line && std::fabs(cr(d, sub(q.p[i], o))) <= 1e-9 * in(d, d); if (line) return {}; }
  const size_t n = c.size(); auto goes = [&](size_t i) {  // does the piece i go on in the next as one curve
    const FontPiece &a = c[i], &b = c[(i + 1) % n]; if (n < 2 || a.deg != b.deg) return false; const XY x = sub(a.p[a.deg], a.p[a.deg - 1]), y = sub(b.p[1], b.p[0]); const double l = len(x), m = len(y); if (!(l > 0) || !(m > 0) || std::fabs(cr(x, y)) > 1e-9 * l * m || in(x, y) <= 0) return false; return a.deg == 1 || (l < 1e3 * m && m < 1e3 * l); };
  size_t s = 0; for (size_t i = 0; i < n; ++i) if (!goes(i)) { s = (i + 1) % n; break; }
  Path r; auto at = [&](const XY& p) { return P3{k * p[0], k * p[1], 0}; };
  for (size_t i = 0; i < n;) { size_t j = i; while (j + 1 < n && goes((s + j) % n)) ++j; const FontPiece &a = c[(s + i) % n], &b = c[(s + j) % n];
    if (a.deg == 1) { const P3 p = at(a.p[0]), q = at(b.p[1]); r.push_back(strandOf(lineCurve(p, q), 0, dist(p, q))); i = j + 1; continue; }
    Curve q; q.kind = Curve::BSpline; const int g = q.k.deg = a.deg; double t = 0, h = 1; q.k.t.assign((size_t)g + 1, 0.0); q.cp.push_back(at(a.p[0])); for (size_t x = i; x <= j; ++x) { const FontPiece& y = c[(s + x) % n]; if (x > i) { const FontPiece& z = c[(s + x - 1) % n]; h *= len(sub(y.p[1], y.p[0])) / len(sub(z.p[g], z.p[g - 1])); }
      t += h; for (int e = 1; e < g; ++e) q.cp.push_back(at(y.p[e])); if (x < j) q.k.t.insert(q.k.t.end(), (size_t)g - 1, t); else { q.cp.push_back(at(y.p[g])); q.k.t.insert(q.k.t.end(), (size_t)g + 1, t); } }
    r.push_back(strandOf(q, 0, t)); i = j + 1; }
  return r; }

// the borders of what closed paths in the plane z = 0 go round: those between nothing and something. mended: they met
inline std::vector<Path> filled(const std::vector<Path>& in, bool& mended) {
  mended = false; if (in.empty()) return {}; Box all; std::vector<Box> bx; for (const Path& p : in) { Box b; for (const Strand& s : p) { const Box c = curveBox(s.c, s.t0, s.t1); b.add(c.lo); b.add(c.hi); } bx.push_back(b); all.add(b.lo); all.add(b.hi); }
  CrossOptions o; o.tol = 1e-6 * all.size(); const Frame up; const size_t n = in.size(); bool meet = false;
  for (size_t i = 0; i < n && !meet; ++i) { meet = !crossSelf(in[i], o).empty(); Box a = bx[i]; a.grow(o.tol); for (size_t j = i + 1; j < n && !meet; ++j) if (a.meets(bx[j])) meet = !crossWires(in[i], in[j], o).empty(); }
  if (!meet) { std::vector<Path> r; for (size_t i = 0; i < n; ++i) { const P3 p = fsweep::first(in[i][0]); int out = 0; for (size_t j = 0; j < n; ++j) if (j != i && p.x > bx[j].lo.x && p.x < bx[j].hi.x && p.y > bx[j].lo.y && p.y < bx[j].hi.y) out += fwx::turnsRound(in[j], up, p); const bool left = fwx::areaOf(in[i], up) > 0; const int inner = out + (left ? 1 : -1); if ((out == 0) != (inner == 0)) r.push_back((inner != 0) == left ? in[i] : fsweep::backwards(in[i])); } return r; }
  mended = true; const WireMap m = wireMap(in, o); if (m.cell.empty()) return {}; const double sign = m.f.z.z > 0 ? 1 : -1;
  // how much oftener one is gone round on the left of a piece than on its right: what lies on one another counts together
  std::vector<int> more(m.piece.size(), 0); for (size_t k = 0; k < m.piece.size(); ++k) { size_t z = k; for (int guard = 0; m.piece[z].on >= 0 && guard < 1000; ++guard) z = (size_t)m.piece[z].on; if (z == k) { ++more[k]; continue; } const Path &a = m.piece[k].w, &b = m.piece[z].w; const double x = 0.5 * (double)a.size(), e = 0.02; const P3 p = wireAt(a, x - e), q = wireAt(a, x + e); double u = wireFoot(b, p), v = wireFoot(b, q); if (wireClosed(b) && std::fabs(v - u) > 0.5 * (double)b.size()) std::swap(u, v); more[z] += v > u ? 1 : -1; }
  const int far = 1 << 28; std::vector<int> w(m.cell.size(), far); auto of = [&](int c) { return c < 0 ? 0 : w[(size_t)c]; };
  for (bool on = true; on;) { on = false; for (size_t k = 0; k < m.piece.size(); ++k) { const int a = m.side[2 * k], b = m.side[2 * k + 1]; if (a < 0 && b < 0) continue; if (of(a) == far && of(b) != far) { w[(size_t)a] = of(b) + more[k]; on = true; } else if (of(b) == far && of(a) != far) { w[(size_t)b] = of(a) - more[k]; on = true; } } }
  std::vector<int> l; for (size_t k = 0; k < m.piece.size(); ++k) { const int a = m.side[2 * k], b = m.side[2 * k + 1]; if ((a >= 0 || b >= 0) && (of(a) == far || of(b) == far || of(a) - of(b) != more[k])) throw FastError("check", "the borders of a letter do not tell what is inside"); }
  // no cell is missing: each as often as it is gone round, they come to what the borders themselves enclose
  { double all0 = 0, all1 = 0; for (const Path& p : in) all0 += fwx::areaOf(p, up); for (size_t c = 0; c < w.size(); ++c) all1 += sign * w[c] * m.cell[c].area; if (std::fabs(all0 - all1) > 1e-5 * m.size * m.size) throw FastError("check", "the borders of a letter do not tell what is inside"); }
  for (size_t c = 0; c < w.size(); ++c) if (w[c]) l.push_back((int)c); if (l.empty()) return {}; std::vector<Path> r = cellOutline(m, l); if (sign < 0) for (Path& p : r) p = fsweep::backwards(p); return r; }

struct Letter { std::vector<Path> out; bool mended = false; };
struct Set { int glyph; double x, y; };  // where a letter stands, in units of the model

struct Setting {
  std::vector<Set> l; std::map<int, Letter> letter; TextReport rep; double k = 0;
  Setting(const FontFile& f, const std::vector<uint32_t>& codes, const TextOptions& o) {
    if (!(o.height > 0) || !std::isfinite(o.height) || !std::isfinite(o.gap) || !(o.pitch > 0) || !std::isfinite(o.pitch)) throw FastError("input", "a height is missing"); if (codes.size() > o.most) throw FastError("budget", "more than " + std::to_string(o.most) + " characters"); k = o.height / f.cap;
    double x = 0, y = 0, end = 0; size_t first = 0; auto line = [&] { rep.width = std::max(rep.width, end); if (o.align) for (size_t i = first; i < l.size(); ++i) l[i].x -= o.align == 1 ? 0.5 * end : end; first = l.size(); ++rep.lines; x = end = 0; y -= o.pitch * f.pitch * k; };
    for (const uint32_t c : codes) { if (c == '\n') { line(); continue; } if (c == '\r' || (c >= 0xFE00 && c <= 0xFE0F) || (c >= 0xE0100 && c <= 0xE01EF) || c == 0x200B || c == 0xFEFF) continue; const bool blank = c == ' ' || c == '\t' || c == 0xA0 || c == 0x3000; if (c < 32 && !blank) throw FastError("input", "a character that is no letter");
      const int g = f.glyph(c == '\t' ? ' ' : c); if (!g && !blank) { char b[16]; std::snprintf(b, sizeof b, "U+%04X", (unsigned)c); std::string s; ffont::utf8(s, c); throw FastError("glyph", "the font has no letter for " + s + " (" + b + ")"); }
      const double a = g ? f.advance(g) * k : (c == 0x3000 ? f.upem : 0.3 * f.upem) * k; if (g && !letter.count(g)) { Letter q; std::vector<Path> p; for (const FontContour& z : f.outline(g)) { Path w = pathOf(z, k); if (!w.empty()) p.push_back(std::move(w)); } q.out = filled(p, q.mended); letter[g] = std::move(q); }
      if (g && !letter[g].out.empty()) { l.push_back({g, x, y}); ++rep.letters; rep.mended += letter[g].mended; } end = x + a * (c == '\t' ? 4 : 1); x = end + o.gap; }
    line(); if (l.empty()) throw FastError("empty", "there is nothing but blanks"); }
  Frame place(const Set& s, const Frame& f) const { Frame m = f; m.o = f.at(s.x, s.y, 0); return m; } };

// every letter is made once and then set wherever it stands
template <class Make> std::vector<Solid> each(const FontFile& f, const std::vector<uint32_t>& codes, const TextOptions& o, TextReport* report, Make make) {
  Setting s(f, codes, o); std::map<int, std::vector<Solid>> done; std::vector<Solid> r; for (const Set& q : s.l) { auto i = done.find(q.glyph); if (i == done.end()) i = done.emplace(q.glyph, make(s.letter[q.glyph].out)).first; for (const Solid& b : i->second) { r.push_back(moved(b, s.place(q, o.at))); ++s.rep.islands; } } if (report) *report = s.rep; return r; }

}  // namespace ftext

inline std::vector<Path> textCurves(const FontFile& f, const std::vector<uint32_t>& codes, const TextOptions& o = {}, TextReport* report = nullptr) {
  ftext::Setting s(f, codes, o); std::vector<Path> r; for (const ftext::Set& q : s.l) for (const Path& p : s.letter[q.glyph].out) { r.push_back(movedWire(p, s.place(q, o.at))); s.rep.islands += fwx::areaOf(p, Frame()) > 0; } if (report) *report = s.rep; return r; }

inline std::vector<Solid> textSheets(const FontFile& f, const std::vector<uint32_t>& codes, const TextOptions& o = {}, TextReport* report = nullptr) { return ftext::each(f, codes, o, report, [](const std::vector<Path>& p) { return planarSheets(p); }); }

inline std::vector<Solid> textSolids(const FontFile& f, const std::vector<uint32_t>& codes, double depth, const TextOptions& o = {}, TextReport* report = nullptr) {
  if (!(std::fabs(depth) > 0) || !std::isfinite(depth)) throw FastError("input", "a depth is missing"); const Path way = linePath({{0, 0, 0}, {0, 0, depth}}); return ftext::each(f, codes, o, report, [&](const std::vector<Path>& p) { return extrudeCurves(p, way); }); }

}  // namespace fb
