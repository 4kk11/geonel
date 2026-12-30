// geonel_app_wire_edit.hpp - the operations 221 - 222 of geonel_app.cpp (in its nameless namespace, before run()): a curve taken by its points (geonel/wire_edit.hpp).
#pragma once

void runWireEdit(int op, In& in, int& next, std::string& more) {
  if (op == 222) {  // a curve by points and handles: how many, the points, the handles, which of them turn (0, 1), closed
    const int n = in.count(2000); std::vector<P3> p, h; std::vector<char> k; for (int i = 0; i < n; ++i) p.push_back(in.point()); for (int i = 0; i < n; ++i) h.push_back(in.point()); for (int i = 0; i < n; ++i) k.push_back((char)in.count(1)); keepWire(next++, handleCurve(p, h, k, in.count(1) != 0)); return; }
  // 221: what, the curve, a place on it, then: 0 the edit point nearest to it goes (where), 1 one more there, 2 a kink there, 3 straight on to another place (where, 1: the longer way round), 4 the piece there goes (by, 1: only its nearer end),
  // 5 the edit point nearest to it goes softly (by, how far along, 1: the ends stay), 6 it goes (where), and the length stays
  // 7 the points themselves, for app/points.js (nothing is made); 8 some of them at other places: how many, of each: which, where, a weight (not looked at). 9 kinks: how many, where
  const int how = in.count(9); const Path w = plainWire(in.wire()); if (how == 7) { std::string s, o, l; const auto e = editPoints(w); char b[96]; for (size_t i = 0; i < e.size(); ++i) { std::snprintf(b, sizeof b, "%s%.17g, %.17g, %.17g", i ? ", " : "", e[i].p.x, e[i].p.y, e[i].p.z); s += b; o += i ? ", 1" : "1"; l += i ? ", 0" : "0"; } more = ", \"points\": {\"p\": [" + s + "], \"w\": [" + o + "], \"line\": [], \"rim\": [" + l + "]}"; return; }
  if (how == 8) { std::vector<std::pair<size_t, P3>> m; for (int i = in.count(); i > 0; --i) { const int k = in.count(); m.push_back({(size_t)k, in.point()}); in.get(); } keepWire(next++, editPointsMoved(w, m)); return; }
  if (how == 9) { Path r = w; for (int i = in.count(1000); i > 0; --i) { const P3 q = in.point(); r = kinkAdded(r, wireFoot(r, q)); } keepWire(next++, r); return; }
  const P3 p = in.point(); const double u = wireFoot(w, p); Path r;
  if (how == 0) { const auto l = editPoints(w); size_t k = 0; for (size_t i = 0; i < l.size(); ++i) if (dist(l[i].p, p) < dist(l[k].p, p)) k = i; const P3 d = in.point(); r = editPointMoved(w, k, l[k].p + d); }
  else if (how == 1) r = editPointAdded(w, u); else if (how == 2) r = kinkAdded(w, u); else if (how == 3) { const double v = wireFoot(w, in.point()); r = lineInto(w, u, v, in.count(1) != 0); } else if (how == 4) { const P3 d = in.point(); r = segmentMoved(w, u, d, in.count(1) != 0); }
  else if (how == 5) { const P3 d = in.point(); const double s = in.size(); r = softEdited(w, p, d, s, in.count(1) != 0); } else { const P3 to = in.point(); r = lengthKept(w, u, to); }
  const auto l = editPoints(r); std::string s; if (l.size() <= 400) for (const EditPoint& e : l) for (int k = 0; k < 2; ++k) for (double x : {e.p.x, e.p.y, e.p.z}) s += (s.empty() ? "" : ", ") + num(x); more = ", \"points\": " + std::to_string(l.size()) + ", \"hair\": [" + s + "]"; keepWire(next++, std::move(r)); }
