// ek_app_text.hpp - the operation 287 of ek_app.cpp (in its nameless namespace, before run()): writing with the letters of a font file (fast/fb_text.hpp).
#pragma once

// the font file of the question that is being answered (ek_font): its bytes belong to app/kernel.js, which gives them before the question and takes them back after it
const unsigned char* g_font = nullptr; size_t g_fontSize = 0;

void runText(int op, In& in, int& next, std::string& more) {
  if (op != 287) throw FastError("input", "no such operation");
  // 0 solids 1 flat faces 2 curves, which font of a collection (from 0), the height of a capital, how thick (below 0: down; only for solids), farther apart by, the distance of the lines (1: as the font has it),
  // 0 left 1 middle 2 right, where (a frame), how many characters, and these: minus the number in Unicode (so that none of them looks like the number of a thing, app/main.js), 10 begins a line
  const int what = in.count(2), which = in.count(255); TextOptions o; o.height = in.size(); const double depth = in.get(); o.gap = in.get(); o.pitch = in.size(); o.align = in.count(2); o.at = in.frame();
  std::vector<uint32_t> l; for (int i = in.count((int)o.most); i > 0; --i) { const double c = -in.get(); if (!(c >= 0 && c <= 0x10FFFF) || c != std::floor(c)) throw FastError("input", "this is no character"); l.push_back((uint32_t)c); }
  if (!g_font) throw FastError("nofont", "no font file was given"); const FontFile f(g_font, g_fontSize, which); TextReport r;
  if (what == 2) for (Path& w : textCurves(f, l, o, &r)) keepWire(next++, std::move(w)); else for (Solid& s : what ? textSheets(f, l, o, &r) : textSolids(f, l, depth, o, &r)) keep(next++, std::move(s));
  more = ", \"letters\": " + std::to_string(r.letters) + ", \"lines\": " + std::to_string(r.lines) + ", \"islands\": " + std::to_string(r.islands) + ", \"width\": " + num(r.width) + ", \"font\": " + str(f.name) + ", \"fonts\": " + std::to_string(f.count); }
