// commands_make.hpp - commands that make curves and solids (part of commands.hpp).
namespace cad {
inline void curveCommands(std::vector<Command>& l) {
  const auto curve = [](Ctx& c, std::vector<double> d) { c.call(30, std::move(d)); };
  l.push_back({"Point", "A point", {At("at", "pts:0")}, [](Ctx& c) { c.call(100, A(1, c.point("at"))); }});
  l.push_back({"Points", "Several points", {Pts("points", "pts")}, [](Ctx& c) { const auto p = c.points("points"); c.call(100, A((int)p.size(), p)); }});
  l.push_back({"Line", "A line", {At("from", "pts:0", true), At("to", "pts:1", true)}, [=](Ctx& c) { curve(c, linear({c.point("from"), c.point("to")}, false, false)); }});
  l.push_back({"Polyline", "A polyline", {Pts("points", "pts"), Yes("closed", false, "v:closed")}, [=](Ctx& c) { const auto p = c.points("points"); curve(c, linear(p, c.flag("closed") && p.size() > 2, false)); }});
  l.push_back({"Lines", "Line segments", {Pts("points", "pts"), Yes("closed", false, "v:closed")}, [=](Ctx& c) { auto p = c.points("points"); if (c.flag("closed") && p.size() > 2) p.push_back(p[0]); for (size_t i = 0; i + 1 < p.size(); ++i) curve(c, linear({p[i], p[i + 1]}, false, false)); }});
  l.push_back({"Curve", "A curve pulled by control points", {Pts("points", "pts"), Yes("closed", false, "v:closed")}, [=](Ctx& c) { const auto p = c.points("points"); curve(c, linear(p, c.flag("closed") && p.size() > 2, true)); }});
  l.push_back({"InterpCrv", "A curve through points", {Pts("points", "pts"), Yes("closed", false, "v:closed")}, [=](Ctx& c) { const auto p = c.points("points"); curve(c, A(3, c.flag("closed") && p.size() > 2, (int)p.size(), p)); }});
  l.push_back({"Circle", "A circle", {At("center", "pts:0"), Num("radius", 10, "v:r")}, [=](Ctx& c) { curve(c, A(2, at(c.point("center")), c.num("radius"), 2 * 3.141592653589793)); }});
  l.push_back({"Arc", "An arc round a centre, from a start point", {At("center", "pts:0"), At("start", "pts:1", true), Num("angle", 90, "v:a")}, [=](Ctx& c) {
    const P3 o = c.point("center"), p = c.point("start"); const double a = std::max(-360.0, std::min(360.0, c.num("angle"))) * RAD, w = std::atan2(p.y - o.y, p.x - o.x) + std::min(0.0, a);
    curve(c, A(2, o, 0.0, 0.0, 1.0, std::cos(w), std::sin(w), 0.0, flat(o, p), std::fabs(a))); }});
  l.push_back({"Ellipse", "An ellipse", {At("center", "pts:0"), At("axisEnd", "pts:1", true), Num("radius2", 5, "v:b")}, [=](Ctx& c) { const P3 o = c.point("center"), p = c.point("axisEnd"); curve(c, A(4, towards(o, p), flat(o, p), c.num("radius2"))); }});
  l.push_back({"Rectangle", "A rectangle, with round corners if wanted", {At("corner", "corner"), Num("width", 30, "v:w"), Num("depth", 20, "v:d"), Num("cornerRadius", 0, "v:r")}, [=](Ctx& c) {
    const P3 o = c.point("corner"); const double w = c.num("width"), d = c.num("depth"), r = c.num("cornerRadius"); const auto q = linear({o, {o.x + w, o.y, o.z}, {o.x + w, o.y + d, o.z}, {o.x, o.y + d, o.z}}, true, false);
    if (r > 0) { const int k = c.temp(0, 30, q); c.call(35, A(k, r)); } else curve(c, q); }});
  l.push_back({"Polygon", "A regular polygon", {At("center", "pts:0"), At("corner", "pts:1", true), Int("sides", 6, "v:n")}, [=](Ctx& c) { const P3 o = c.point("center"), p = c.point("corner"); curve(c, A(7, towards(o, p), c.whole("sides"), flat(o, p))); }});
  l.push_back({"Helix", "A helix round an upright axis", {At("base", "pts:0"), Num("radius", 8, "v:r"), Num("height", 20, "v:h"), Num("turns", 4, "v:n")}, [=](Ctx& c) { curve(c, A(5, at(c.point("base")), c.num("radius"), c.num("radius"), c.num("height"), c.num("turns"))); }});
  l.push_back({"Spiral", "A flat spiral", {At("center", "pts:0"), Num("radius", 12, "v:r"), Num("turns", 3, "v:n")}, [=](Ctx& c) { curve(c, A(5, at(c.point("center")), 0.0, c.num("radius"), 0.0, c.num("turns"))); }});
}

inline void solidCommands(std::vector<Command>& l) {
  l.push_back({"Box", "A box from its lower corner", {At("corner", "corner"), Num("width", 20, "v:w"), Num("depth", 20, "v:d"), Num("height", 15, "v:h")}, [](Ctx& c) { c.call(1, A(1, at(c.point("corner")), c.num("width"), c.num("depth"), c.num("height"))); }});
  l.push_back({"Cylinder", "An upright cylinder", {At("center", "pts:0"), Num("radius", 8, "v:r"), Num("height", 20, "v:h")}, [](Ctx& c) { c.call(1, A(2, at(c.point("center")), c.num("radius"), c.num("height"))); }});
  l.push_back({"Cone", "A cone", {At("center", "pts:0"), Num("radius", 10, "v:r"), Num("height", 20, "v:h")}, [](Ctx& c) { c.call(1, A(3, at(c.point("center")), c.num("radius"), 0.0, c.num("height"))); }});
  l.push_back({"TruncatedCone", "A truncated cone", {At("center", "pts:0"), Num("radius", 10, "v:r"), Num("topRadius", 5, "v:r2"), Num("height", 15, "v:h")}, [](Ctx& c) { c.call(1, A(3, at(c.point("center")), c.num("radius"), c.num("topRadius"), c.num("height"))); }});
  l.push_back({"Sphere", "A ball that stands on the point `base`", {At("base", "pts:0"), Num("radius", 10, "v:r")}, [](Ctx& c) { const double r = c.num("radius"); c.call(1, A(4, at(c.point("base") + P3{0, 0, r}), r)); }});
  l.push_back({"Torus", "A torus that lies on the point `base`", {At("base", "pts:0"), Num("ringRadius", 12, "v:R"), Num("pipeRadius", 3.5, "v:r")}, [](Ctx& c) { const double r = c.num("pipeRadius"); c.call(1, A(5, at(c.point("base") + P3{0, 0, r}), c.num("ringRadius"), r)); }});
  l.push_back({"Tube", "A tube", {At("center", "pts:0"), Num("radius", 10, "v:r"), Num("innerRadius", 7, "v:r2"), Num("height", 20, "v:h")}, [](Ctx& c) { c.call(1, A(6, at(c.point("center")), c.num("radius"), c.num("innerRadius"), c.num("height"))); }});
  l.push_back({"Pyramid", "A pyramid", {At("center", "pts:0"), Int("sides", 4, "v:n"), Num("radius", 12, "v:r"), Num("height", 18, "v:h")}, [](Ctx& c) { c.call(1, A(7, at(c.point("center")), c.num("radius"), 0.0, c.num("height"), c.whole("sides"))); }});
  l.push_back({"TruncatedPyramid", "A truncated pyramid", {At("center", "pts:0"), Int("sides", 6, "v:n"), Num("radius", 12, "v:r"), Num("topRadius", 7, "v:r2"), Num("height", 12, "v:h")}, [](Ctx& c) { c.call(1, A(7, at(c.point("center")), c.num("radius"), c.num("topRadius"), c.num("height"), c.whole("sides"))); }});
  l.push_back({"Plane", "A rectangular flat sheet", {At("corner", "corner"), Num("width", 30, "v:w"), Num("depth", 30, "v:d")}, [](Ctx& c) { c.call(1, A(8, at(c.point("corner")), c.num("width"), c.num("depth"))); }});
  l.push_back({"Ellipsoid", "An ellipsoid that stands on the point `base`", {At("base", "pts:0"), At("axisEnd", "pts:1", true), Num("radius2", 6, "v:b"), Num("radius3", 4, "v:h")}, [](Ctx& c) {
    const P3 o = c.point("base"), p = c.point("axisEnd"); const double h = c.num("radius3"); c.call(182, A(towards(o + P3{0, 0, h}, p), flat(o, p), c.num("radius2"), h)); }});
  l.push_back({"Paraboloid", "A paraboloid", {At("base", "pts:0"), Num("radius", 8, "v:r"), Num("height", 12, "v:h"), Yes("cap", true, "v:lid")}, [](Ctx& c) { c.call(183, A(at(c.point("base")), c.num("radius"), c.num("height"), c.flag("cap"))); }});
}

#define WAYS "auto=auto|front=along|back=against"
inline void extrudeCommands(std::vector<Command>& l) {
  l.push_back({"ExtrudeCrv", "Curves extruded straight; closed curves inside others are holes", {Of("curves", 'C', "path"), Num("height", 12, "v:h"), Yes("bothSides", false, "v:both"), Yes("cap", true, "v:lid"), Yes("closed", true, "v:closed"), Yes("smooth", false, "v:smooth"), Of("upTo", 's', "spot", false), One("direction", WAYS, 0, "v:way")}, [](Ctx& c) {
    const auto own = curves(c, c.line("curves"), c.flag("closed"), c.flag("smooth")); const int way = c.choice("direction"), n = (int)own.size();
    if (c.has("upTo")) c.call(199, A(5, way == 2 ? -1 : way, c.flag("cap"), c.shape("upTo"), 0, n, own)); else c.call(124, A(c.num("height"), c.flag("bothSides"), c.flag("cap"), n, own)); }});
  l.push_back({"ExtrudeCrvTapered", "Flat closed curves extruded with a draft angle", {Of("curves", 'S', "c"), Num("height", 10, "v:h"), Num("draftAngle", 5, "v:a"), Yes("down", false, "v:down")}, [](Ctx& c) { const auto q = c.shapes("curves"); c.call(266, A(c.flag("down") ? -c.num("height") : c.num("height"), c.num("draftAngle") * RAD, (int)q.size(), q)); }});
  l.push_back({"ExtrudeCrvAlongCrv", "Curves extruded along another curve, not turned", {Of("curves", 'S', "c"), Of("rail", 'c', "path"), Yes("cap", true, "v:lid"), Yes("smooth", false, "v:smooth")}, [](Ctx& c) { const auto q = c.shapes("curves"); c.call(125, A(c.flag("cap"), (int)q.size(), q, rail(c.line("rail"), false, c.flag("smooth")))); }});
  l.push_back({"ExtrudeCrvToPoint", "Curves extruded to a point", {Of("curves", 'S', "c"), At("to", "toPoint", true), Yes("cap", true, "v:lid")}, [](Ctx& c) { const auto q = c.shapes("curves"); c.call(126, A(c.flag("cap"), (int)q.size(), q, c.point("to"))); }});
  l.push_back({"ExtrudeSrf", "A face extruded along its normal", {Of("face", 'f', "face"), Num("distance", 8, "v:h"), Yes("bothSides", false, "v:both"), Yes("cap", true, "v:lid"), Of("upTo", 's', "spot", false), One("direction", WAYS, 0, "v:way")}, [](Ctx& c) {
    const Ref f = c.face("face"); const int way = c.choice("direction");
    if (c.has("upTo")) c.call(199, A(5, way == 2 ? -1 : way, c.flag("cap"), c.shape("upTo"), 1, f.id, f.k, f.n)); else c.call(127, A(f.id, f.k, c.flag("cap"), 0, f.n * c.num("distance"), c.flag("bothSides"))); }});
  l.push_back({"ExtrudeSrfTapered", "A flat or bent face extruded with a draft angle", {Of("face", 'f', "face"), Num("distance", 10, "v:h"), Num("draftAngle", 5, "v:a"), One("direction", "normal=face|x=x|y=y|z=z", 0, "v:up")}, [](Ctx& c) {
    const Ref f = c.face("face"); const int u = c.choice("direction"); c.call(279, A(f.id, f.k, u ? axisOf(u - 1) : f.n, c.num("distance"), c.num("draftAngle") * RAD)); }});
  l.push_back({"ExtrudeSrfAlongCrv", "A face extruded along a curve", {Of("face", 'f', "face"), Of("rail", 'c', "path"), Yes("cap", true, "v:lid"), Yes("smooth", false, "v:smooth")}, [](Ctx& c) { const Ref f = c.face("face"); c.call(127, A(f.id, f.k, c.flag("cap"), 1, rail(c.line("rail"), false, c.flag("smooth")))); }});
  l.push_back({"ExtrudeSrfToPoint", "A face extruded to a point", {Of("face", 'f', "face"), At("to", "toPoint", true), Yes("cap", true, "v:lid")}, [](Ctx& c) { const Ref f = c.face("face"); c.call(127, A(f.id, f.k, c.flag("cap"), 2, c.point("to"))); }});
  l.push_back({"Slab", "A curve offset to one side and given a height", {Of("curve", 's', "c"), At("side", "pts:0", true), Num("thickness", 2, "v:d"), Num("height", 10, "v:h"), Yes("through", false, "v:thru"), One("corner", "sharp=0|round=1|chamfer=2", 0, "v:corner"), Yes("bothSides", false, "v:both")}, [](Ctx& c) {
    c.call(264, A(c.flag("through") ? 0.0 : c.num("thickness"), c.choice("corner"), c.flag("bothSides"), c.point("side"), c.num("height"), 1, c.shape("curve"))); }});
}

inline void sweepCommands(std::vector<Command>& l) {
  l.push_back({"Revolve", "Curves turned round an axis", {Of("profile", 'C', "profile"), At("axisStart", "axisStart"), At("axisEnd", "pts:1"), Num("angle", 360, "v:a"), Yes("closed", true, "v:closed"), Yes("smooth", false, "v:smooth")}, [](Ctx& c) {
    const Line q = c.line("profile"); const P3 o = c.point("axisStart"), d = c.has("axisEnd") ? c.point("axisEnd") - o : P3{0, 0, 1}; const double a = std::min(360.0, c.num("angle")) * RAD;
    if (!q.ids.empty()) for (int id : q.ids) c.call(180, A(o, d, a, 6, id)); else c.call(180, A(o, d, a, linear(q.pts, c.flag("closed") && q.pts.size() > 2, c.flag("smooth")))); }});
  l.push_back({"RailRevolve", "A profile turned round an axis while following a rail", {Of("profile", 'c', "profile"), Of("rail", 'c', "path2"), At("axisStart", "axisStart"), At("axisEnd", "pts:1"), Yes("closed", true, "v:closed"), Yes("closedRail", true, "v:shut"), Yes("smooth", false, "v:smooth"), Yes("scaleHeight", false, "v:hs")}, [](Ctx& c) {
    const P3 o = c.point("axisStart"); const Line p = c.line("profile"), r = c.line("rail");
    c.call(181, A(c.flag("scaleHeight"), o, c.has("axisEnd") ? c.point("axisEnd") - o : P3{0, 0, 1}, rail(p, c.flag("closed"), c.flag("smooth")), rail(r, c.flag("closedRail"), c.flag("smooth")))); }});
  l.push_back({"Loft", "A surface through curves (and points at the ends)", {Of("curves", 'S', "c"), One("style", "smooth=0|loose=1|tight=2|straight=3|uniform=4", 0, "v:s"), Yes("closedLoft", false, "v:round"), Yes("cap", true, "v:cap"), Yes("keepDirections", false, "v:raw"), Of("seams", 'T', "spots", false), Yes("manualSeams", false, "v:seam"), Yes("tangentStart", false, "v:m0"), Yes("tangentEnd", false, "v:m1")}, [](Ctx& c) {
    const auto q = c.shapes("curves"); const auto seams = c.places("seams"); const int s = c.choice("style");
    std::vector<int> ends; if (c.flag("tangentStart")) ends.push_back(q.front()); if (c.flag("tangentEnd")) ends.push_back(q.back()); bool on = false; for (int id : ends) on = on || c.beside.count(id);
    const auto loft = [&](bool raw, const std::vector<int>& of) { c.call(140, A(s, c.flag("closedLoft"), c.flag("cap") && !on, raw, (int)of.size(), of)); c.met(1, ends, true); };
    if (seams.empty() && !c.flag("manualSeams")) return loft(c.flag("keepDirections"), q);
    std::vector<int> wires; for (int id : q) if (c.wire(id)) wires.push_back(id);
    std::vector<std::pair<int, Ref>> to; for (const Ref& w : seams) { const auto i = std::find(wires.begin(), wires.end(), w.id); if (i == wires.end()) throw Usage("seams: a place on one of the curves is expected"); const int k = (int)(i - wires.begin()); auto j = std::find_if(to.begin(), to.end(), [&](const std::pair<int, Ref>& z) { return z.first == k; }); if (j == to.end()) to.push_back({k, w}); else j->second = w; }
    auto d = A(7, (int)wires.size(), wires, (int)to.size()); for (const auto& z : to) { const auto one = A(z.first, z.second.p, z.second.back); put(d, one); } c.temp(0, 283, d);
    std::vector<int> as; for (int id : q) { const auto i = std::find(wires.begin(), wires.end(), id); as.push_back(i == wires.end() ? id : 900 + (int)(i - wires.begin())); } loft(true, as); }});
  l.push_back({"Sweep1", "Cross sections swept along a rail", {Of("rail", 'c', "path"), Of("sections", 'S', "sections", false), One("section", "circle=0|square=1|slot=2|lshape=3", 1, "v:s"), Num("size", 3, "v:r"), Num("twist", 0, "v:t"), Yes("upright", false, "v:up"), One("blend", "even=0|keep=1", 0, "v:blend"), Yes("closed", false, "v:closed"), Yes("smooth", true, "v:smooth")}, [](Ctx& c) {
    const auto q = c.shapes("sections"); const auto r = rail(c.line("rail"), c.flag("closed"), c.flag("smooth")); const double t = c.num("twist") * RAD;
    if (q.size() > 1) c.call(145, A(t, c.flag("upright"), c.choice("blend"), r, (int)q.size(), q)); else if (q.size() == 1) c.call(11, A(t, c.flag("upright"), r, 6, q[0])); else c.call(3, A(c.choice("section"), c.num("size"), t, c.flag("upright"), r)); }});
  l.push_back({"Sweep2", "Cross sections swept between two rails", {Of("rail1", 'c', "path"), Of("rail2", 'c', "path2"), Of("sections", 'S', "sections", false), One("section", "halfround=0|square=1|slot=2", 0, "v:s"), Num("height", 3, "v:h"), Yes("keepHeight", false, "v:keep"), One("blend", "even=0|keep=1", 0, "v:blend"), Yes("smooth", true, "v:smooth"), One("continuity", "position=0|tangent=1|curvature=2", 0, "v:met"), Yes("keepSections", false, "v:held")}, [](Ctx& c) {
    const auto q = c.shapes("sections"); const bool smooth = c.flag("smooth"); const auto a = rail(c.line("rail1"), false, smooth), b = rail(c.line("rail2"), false, smooth);
    if (!q.empty()) c.call(147, A(c.flag("keepHeight"), c.choice("blend"), a, b, (int)q.size(), q)); else c.call(4, A(c.choice("section"), c.num("height"), c.flag("keepHeight"), a, b));
    std::vector<int> rails = c.line("rail1").ids; for (int id : c.line("rail2").ids) rails.push_back(id); c.met(c.choice("continuity"), rails, !c.flag("keepSections")); }});
  l.push_back({"Pipe", "A pipe along curves", {Of("rail", 'C', "path"), Num("radius", 2.5, "v:r"), Num("endRadius", 0, "v:e"), Num("midRadius", 0, "v:m"), Of("radiiAt", 'T', "spots", false), Num("radiusThere", 4, "v:q"), Num("innerRadius", 0, "v:in"), One("cap", "flat=1|round=2|none=0", 0, "v:cap"), One("blend", "even=0|keep=1", 0, "v:blend"), Yes("closed", false, "v:closed"), Yes("smooth", true, "v:smooth")}, [](Ctx& c) {
    const Line q = c.line("rail"); const double r = c.num("radius"), e = c.num("endRadius"), m = c.num("midRadius"), in = c.num("innerRadius"); const int k = c.choice("cap"), cap = k == 0 ? 1 : k == 1 ? 2 : 0, blend = c.choice("blend"); const double wall = in > 0 ? r - in : 0, end = e > 0 ? e : r; const auto places = c.places("radiiAt");
    std::vector<std::vector<double>> rails; std::vector<int> on; if (!q.ids.empty()) for (int id : q.ids) { rails.push_back(A(6, id)); on.push_back(id); } else { rails.push_back(rail(q, c.flag("closed"), c.flag("smooth"))); on.push_back(-1); }
    for (size_t i = 0; i < rails.size(); ++i) {
      if (!places.empty()) { std::vector<double> d = A(cap, wall, blend, r, end); std::vector<Ref> here; for (const Ref& p : places) if (p.id == on[i]) here.push_back(p); d.push_back((double)here.size()); for (const Ref& p : here) { put(d, p.p); d.push_back(p.valued ? p.value : c.num("radiusThere")); } put(d, rails[i]); c.call(285, d); }
      else if (e > 0 || m > 0 || cap != 1) { auto d = A(cap, wall, blend, m > 0 ? 3 : 2, 0, r); if (m > 0) put(d, A(0.5, m)); put(d, A(1, end, rails[i])); c.call(146, d); }
      else if (in > 0) c.call(129, A(r, in, rails[i]));
      else c.call(3, A(0, r, 0, 0, rails[i])); } }});
}

inline void makeCommands(std::vector<Command>& l) { curveCommands(l); solidCommands(l); extrudeCommands(l); sweepCommands(l); }
}  // namespace cad
