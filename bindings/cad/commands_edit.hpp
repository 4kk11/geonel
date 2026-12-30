// commands_edit.hpp - commands that change, move and measure what is there (part of commands.hpp).
namespace cad {
inline void booleanCommands(std::vector<Command>& l) {
  l.push_back({"BooleanUnion", "The union of solids", {Of("shapes", 'S', "a")}, [](Ctx& c) { const auto a = c.shapes("shapes"); c.call(5, A(0, (int)a.size(), a, 0)); }});
  l.push_back({"BooleanIntersection", "What solids have in common", {Of("shapes", 'S', "a")}, [](Ctx& c) { const auto a = c.shapes("shapes"); c.call(5, A(1, (int)a.size(), a, 0)); }});
  l.push_back({"BooleanDifference", "`shapes` without `tools`", {Of("shapes", 'S', "a"), Of("tools", 'S', "b")}, [](Ctx& c) { const auto a = c.shapes("shapes"), b = c.shapes("tools"); c.call(5, A(2, (int)a.size(), a, (int)b.size(), b)); }});
  l.push_back({"BooleanSplit", "`shapes` cut into parts by `tools`", {Of("shapes", 'S', "a"), Of("tools", 'S', "b")}, [](Ctx& c) { const auto a = c.shapes("shapes"), b = c.shapes("tools"); c.call(6, A((int)a.size(), a, (int)b.size(), b)); }});
}

inline void solidEditCommands(std::vector<Command>& l) {
  l.push_back({"Shell", "Solids hollowed, the given faces left open", {Of("faces", 'F', "faces"), Num("thickness", 1.5, "v:t"), Yes("outward", false, "v:out")}, [](Ctx& c) {
    const auto f = c.faces("faces"); for (int id : ids(f)) { const auto mine = of(f, id); auto d = A(id, c.flag("outward") ? -c.num("thickness") : c.num("thickness"), (int)mine.size()); for (const Ref& r : mine) d.push_back(r.k); c.call(194, d); } },
    [](Ctx&, const std::vector<Json>& told) { Json thin = Json::array(); for (const Json& t : told) if (t.find("thin")) { Json q = Json::object(); q.set("thickness", t.at("thin")); q.set("asked", t.at("told")); q.set("at", t.at("thinAt")); thin.push(std::move(q)); } Json v = Json::object(); v.set("thin", std::move(thin)); return v; }});
  l.push_back({"FilletEdge", "Edges of solids rounded", {Of("edges", 'E', "edges"), Num("radius", 1.5, "v:r"), Num("endRadius", 3, "v:z"), Num("midRadius", 0, "v:m"), Yes("vary", false, "v:vary"), Yes("reverse", false, "v:back")}, [](Ctx& c) {
    const auto e = c.edges("edges"); const double r = c.num("radius"); const bool vary = c.flag("vary") || c.has("endRadius") || c.has("midRadius");
    for (int id : ids(e)) { const auto mine = of(e, id);
      if (!vary) { auto d = A(id, (int)mine.size()); for (const Ref& q : mine) put(d, A(q.k, q.valued ? q.value : r)); c.call(8, d); continue; }
      const double m = c.num("midRadius"); auto d = A(19, id, m > 0 ? 3 : 2, 0.0, r); if (m > 0) put(d, A(0.5, m)); put(d, A(1.0, c.num("endRadius"), (int)mine.size())); for (const Ref& q : mine) put(d, A(q.k, c.flag("reverse"))); c.call(158, d); } }});
  l.push_back({"ChamferEdge", "Edges of solids cut off flat", {Of("edges", 'E', "edges"), Num("distance", 1.5, "v:a"), Num("distance2", 0, "v:b"), Num("endDistance", 0, "v:to"), One("measure", "edge=0|ball=1|width=2", 0, "v:by"), Yes("flatCorners", true, "v:flat")}, [](Ctx& c) {
    const auto e = c.edges("edges"); const double a = c.num("distance"), b = c.num("distance2"), to = c.num("endDistance");
    for (int id : ids(e)) { const auto mine = of(e, id); auto d = A(id, c.choice("measure"), c.flag("flatCorners"), (int)mine.size()); for (const Ref& q : mine) put(d, A(q.k, a, std::max(0.0, b), to > 0 ? to : -1.0, to > 0 && b > 0 ? (b * to) / a : -1.0)); c.call(192, d); } }});
}

inline void moveCommands(std::vector<Command>& l) {
  const auto along = [](Ctx& c) { const P3 by = c.point("to") - c.point("from"); for (int id : c.shapes("shapes")) c.call(7, moved(id, by)); };
  l.push_back({"Move", "Moved from one point to another (new shapes; the given ones stay)", {Of("shapes", 'S', "a"), At("from", "pts:0"), At("to", "pts:1", true)}, along});
  l.push_back({"Copy", "A copy, moved from one point to another", {Of("shapes", 'S', "a"), At("from", "pts:0"), At("to", "pts:1", true)}, along});
  l.push_back({"Rotate", "Turned round an axis through a point", {Of("shapes", 'S', "a"), At("center", "pts:0"), Num("angle", 45, "v:a"), One("axis", "x=x|y=y|z=z", 2, "v:u")}, [](Ctx& c) {
    const P3 o = c.point("center"), u = axisOf(c.choice("axis")); const double a = c.num("angle") * RAD; const P3 x = turned(u, a, {1, 0, 0}), y = turned(u, a, {0, 1, 0}), z = turned(u, a, {0, 0, 1});
    for (int id : c.shapes("shapes")) c.call(7, moved(id, o - (x * o.x + y * o.y + z * o.z), x, y, z)); }});
  l.push_back({"Scale", "Made larger or smaller about a point", {Of("shapes", 'S', "a"), At("origin", "pts:0"), Num("factor", 1.5, "v:k")}, [](Ctx& c) { const P3 o = c.point("origin"); const double k = c.num("factor"); for (int id : c.shapes("shapes")) c.call(7, moved(id, o + o * -k, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, k)); }});
}

inline void measureCommands(std::vector<Command>& l) {
  const auto told = [](Ctx& c) { for (int id : c.shapes("shapes")) c.call(20, A(id)); };
  l.push_back({"Volume", "The volume of solids", {Of("shapes", 'S', "a")}, told, [](Ctx&, const std::vector<Json>& t) { Json v = Json::object(); v.set("volume", sum(t, "volume")); v.set("each", each(t, "volume")); return v; }});
  l.push_back({"Area", "The area of solids and sheets", {Of("shapes", 'S', "a")}, told, [](Ctx&, const std::vector<Json>& t) { Json v = Json::object(); v.set("area", sum(t, "area")); v.set("each", each(t, "area")); return v; }});
  l.push_back({"Length", "The length of curves and edges", {Of("curves", 'S', "curves", false), Of("edges", 'E', "edges", false)}, [](Ctx& c) {
    for (int id : c.shapes("curves")) c.call(20, A(id)); if (c.has("edges")) for (const Ref& e : c.edges("edges")) c.call(21, A(e.id)); if (c.calls.empty()) throw Usage("curves or edges are needed"); },
    [](Ctx& c, const std::vector<Json>& t) { const size_t n = c.shapes("curves").size(); std::vector<Ref> e; if (c.has("edges")) e = c.edges("edges"); Json l2 = Json::array(); double s = 0; for (size_t i = 0; i < t.size(); ++i) { const double x = i < n ? t[i].at("length").n : t[i].at("edges").a.at((size_t)e[i - n].k).a.at(1).n; s += x; l2.push(x); } Json v = Json::object(); v.set("length", s); v.set("each", std::move(l2)); return v; }});
  l.push_back({"BoundingBox", "The box round shapes: its numbers, and a solid or curves of it", {Of("shapes", 'S', "a"), Yes("combined", true, "v:one"), One("output", "solid=1|curves=2|none=0", 0, "v:out"), Of("frame", 'P', "frame", false)}, [](Ctx& c) {
    const auto a = c.shapes("shapes"); std::vector<double> d; if (c.has("frame")) { const auto p = c.points("frame"); if (p.size() != 3) throw Usage("frame: three points are expected"); d = A(1, p); } else d = A(0); const int k = c.choice("output"); put(d, A(c.flag("combined"), k == 0 ? 1 : k == 1 ? 2 : 0, (int)a.size(), a)); c.call(200, d); },
    [](Ctx&, const std::vector<Json>& t) { Json boxes = Json::array(); if (!t.empty()) for (const Json& b : t[0].at("boxes").a) { Json q = Json::object(); q.set("min", triple(b, 0)); q.set("max", triple(b, 3)); boxes.push(std::move(q)); } Json v = Json::object(); v.set("boxes", std::move(boxes)); return v; }});
}

inline void editCommands(std::vector<Command>& l) { booleanCommands(l); solidEditCommands(l); moveCommands(l); measureCommands(l); }
}  // namespace cad
