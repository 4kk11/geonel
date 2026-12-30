// ek_app_flat.hpp - the operations 240 - 259 of ek_app.cpp (in its nameless namespace, before run()): a face laid flat (fast/fb_flat.hpp).
#pragma once

// the patterns made, by the number of their sheet: SquishBack takes what is drawn on one back to its face
std::map<int, Flat> g_flats;

void runFlat(int op, In& in, int& next, std::string& more) {
  switch (op) {
    case 240: {  // a face laid flat: the solid or sheet, the face, 0 Smash 1 Squish, Smash: which lines are straight (0 Natural, 1 U, 2 V). The pattern lies on the floor beside it
      for (auto it = g_flats.begin(); it != g_flats.end();) it = g_items.count(it->first) ? std::next(it) : g_flats.erase(it);  // (patterns no longer there)
      const Item& a = in.body(); const int f = in.count(); const bool squish = in.count(1) != 0; FlatOptions o; o.line = (FlatLine)in.count(2);
      if (f >= (int)a.s.f.size()) throw FastError("input", "no such face"); const Box b = seen(a); const double w = b.hi.x - b.lo.x, d = b.hi.y - b.lo.y, s = std::max({w, d, b.hi.z - b.lo.z});
      o.at = frameZ({b.hi.x + 0.15 * s + 0.6 * std::max(s, 1.0), 0.5 * (b.lo.y + b.hi.y), 0}, {0, 0, 1}, {1, 0, 0});
      Flat F = squish ? squishFace(a.s, f, o) : smashFace(a.s, f, o); Solid P = flatSheet(F); const int id = next++; keep(id, std::move(P)); g_flats[id] = std::move(F); const Flat& G = g_flats[id];
      more = ", \"stretch\": " + num(G.strain.drapeStretch) + ", \"compress\": " + num(G.strain.drapeCompress) + ", \"area3\": " + num(G.strain.area3) + ", \"area2\": " + num(G.strain.area2) + ", \"triangles\": " + std::to_string(G.tri.size() / 3) + ", \"settled\": " + (G.settled ? "true" : "false") + ", \"cuts\": " + std::to_string(G.cuts); break; }
    case 241: {  // curves and points of a pattern back on its face: how many, their numbers, the pattern
      std::vector<const Item*> l; for (int i = in.count(); i > 0; --i) l.push_back(&in.item()); const int pid = (int)in.get(); const auto it = g_flats.find(pid);
      if (it == g_flats.end() || !g_items.count(pid)) throw FastError("input", "this is not a pattern laid flat here"); const Flat& F = it->second; Made R;
      for (const Item* q : l) { if (q->dot) R.p.push_back(squishBack(F, q->p)); else if (q->wire) R.w.push_back(squishBackWire(F, q->w)); else throw FastError("input", "a curve or a point is expected"); }
      R.give(next, "nothing to take back"); break; }
    default: throw FastError("input", "no such operation"); } }
