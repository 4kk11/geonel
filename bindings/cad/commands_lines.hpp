// commands_lines.hpp - commands on curves and points, and cutting, arraying and telling of what is there (part of commands.hpp).
namespace cad {
inline std::vector<double> turn(int id, const P3& p, const P3& axis, double a) {  // moves: turned by a round the line through p
  const double l = norm(axis); if (!(l > 0)) throw Error("input", "a direction is missing"); const P3 u = axis * (1 / l), x = turned(u, a, {1, 0, 0}), y = turned(u, a, {0, 1, 0}), z = turned(u, a, {0, 0, 1});
  return moved(id, p - (x * p.x + y * p.y + z * p.z), x, y, z); }
inline std::vector<P3> three(Ctx& c, const char* name) { const auto p = c.points(name); if (p.size() != 3) throw Usage(std::string(name) + ": three points are expected"); return p; }
#define HOW "natural=0|line=1|arc=2|smooth=3"
#define CORNER "sharp=0|round=1|chamfer=2"
#define G012 "position=0|tangent=1|curvature=2"

inline void joinCommands(std::vector<Command>& l) {
  l.push_back({"FilletCorners", "Every corner of curves rounded", {Of("curves", 'S', "c"), Num("radius", 2, "v:r")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(35, A(id, c.num("radius"))); }});
  l.push_back({"CloseCrv", "Open curves closed", {Of("curves", 'S', "c")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(37, A(id)); }});
  l.push_back({"Join", "Curves whose ends meet, or sheets whose edges meet, become one", {Of("shapes", 'S', "c")}, [](Ctx& c) { const auto a = c.shapes("shapes"); c.call(134, A((int)a.size(), a)); }});
  l.push_back({"Explode", "Curves piece by piece, solids and sheets face by face", {Of("shapes", 'S', "c")}, [](Ctx& c) { for (int id : c.shapes("shapes")) c.call(135, A(id)); }});
  l.push_back({"DupEdge", "Edges as curves", {Of("edges", 'E', "edges")}, [](Ctx& c) { const auto e = c.edges("edges"); for (int id : ids(e)) { const auto mine = of(e, id); auto d = A(id, (int)mine.size()); for (const Ref& q : mine) d.push_back(q.k); c.call(32, d); } }});
  l.push_back({"DupFaceBorder", "The border of a face as curves", {Of("face", 'f', "face")}, [](Ctx& c) { const Ref f = c.face("face"); c.call(33, A(f.id, f.k)); }});
  l.push_back({"DupBorder", "The open edges of sheets as curves", {Of("shapes", 'S', "a")}, [](Ctx& c) { for (int id : c.shapes("shapes")) c.call(34, A(id)); }});
  l.push_back({"MergeCrv", "Curves whose ends meet as one curve", {Of("curves", 'S', "c")}, [](Ctx& c) { const auto a = c.shapes("curves"); c.call(115, A((int)a.size(), a)); }});
  l.push_back({"CrvStart", "Points at the starts of curves", {Of("curves", 'S', "c")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(101, A(id, 0)); }});
  l.push_back({"CrvEnd", "Points at the ends of curves", {Of("curves", 'S', "c")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(101, A(id, 1)); }});
}

inline void partCommands(std::vector<Command>& l) {
  l.push_back({"SubCrv", "The part of a curve between two places", {Of("curve", 's', "c"), At("from", "spot0", true), At("to", "spot1", true), One("keep", "between=0|endPoints=2|fromMiddle=3", 0, "v:m"), Num("length", 0, "v:len"), Yes("otherSide", false, "v:other")}, [](Ctx& c) {
    const int k = c.choice("keep"); c.call(103, A(c.shape("curve"), c.point("from"), c.point("to"), c.flag("otherSide"), k == 0 ? 0 : k == 1 ? 2 : 3, c.num("length"))); }});
  l.push_back({"DeleteSubCrv", "A curve without the part between two places", {Of("curve", 's', "c"), At("from", "spot0", true), At("to", "spot1", true), Yes("otherSide", false, "v:other")}, [](Ctx& c) { c.call(103, A(c.shape("curve"), c.point("from"), c.point("to"), c.flag("otherSide"), 1, 0)); }});
  l.push_back({"ExtractSubCrv", "Pieces taken out of joined curves", {Of("places", 'T', "spots"), Yes("copy", false, "v:copy")}, [](Ctx& c) { const auto p = c.places("places"); for (int id : ids(p)) { const auto mine = of(p, id); auto d = A(id, (int)mine.size()); for (const Ref& q : mine) put(d, q.p); put(d, c.flag("copy")); c.call(104, d); } }});
  l.push_back({"CurveBoolean", "The regions that curves enclose: those round `points`, or all", {Of("curves", 'S', "c"), Of("points", 'P', "pts", false), Yes("combine", true, "v:one"), Yes("allRegions", false, "v:all"), One("output", "curve=0|surface=1", 0, "v:out"), One("originals", "keep=0|delete=1|deleteUsed=2", 0, "v:del")}, [](Ctx& c) {
    const auto a = c.shapes("curves"); const bool all = c.flag("allRegions"); const auto p = all || !c.has("points") ? std::vector<P3>{} : c.points("points"); c.call(106, A(all, c.flag("combine"), c.choice("output"), c.choice("originals") == 2, (int)a.size(), a, (int)p.size(), p)); }});
  l.push_back({"Divide", "Curves and edges divided into equal parts", {Of("curves", 'E', "edges"), Num("segments", 5, "v:n"), Num("length", 0, "v:d"), Yes("chord", false, "v:chord"), Yes("fromEnd", false, "v:back"), Yes("split", false, "v:cut"), Yes("ends", true, "v:ends"), Yes("dropRest", false, "v:drop")}, [](Ctx& c) {
    const auto e = c.edges("curves"); const double d = c.num("length"); auto q = A(d > 0 ? (c.flag("chord") ? 2 : 1) : 0, d > 0 ? d : c.num("segments"), c.flag("fromEnd"), c.flag("split"), c.flag("ends"), c.flag("dropRest"), (int)e.size()); for (const Ref& r : e) put(q, A(r.id, r.k)); c.call(108, q); }});
  l.push_back({"WireCut", "Solids cut along a curve", {Of("shapes", 'S', "a"), Of("curve", 'c', "path"), One("direction", "z=0|x=1|y=2|normal=3", 0, "v:way"), Num("depth", 0, "v:depth"), Yes("bothSides", true, "v:both"), One("second", "none=0|+x=1|-x=2|+y=3|-y=4|+z=5|-z=6", 0, "v:then"), Num("secondDepth", 0, "v:depth2"), At("remove", "spot0"), Yes("smooth", false, "v:smooth")}, [](Ctx& c) {
    static const P3 WAY[] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}, {0, 0, 0}}, THEN[] = {{0, 0, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    const auto r = rail(c.line("curve"), false, c.flag("smooth")); const bool drop = c.has("remove"); const P3 p = c.point("remove");
    for (int id : c.shapes("shapes")) c.call(223, A(id, drop, p, WAY[c.choice("direction")], c.num("depth"), c.flag("bothSides"), THEN[c.choice("second")], c.num("secondDepth"), r)); }});
  l.push_back({"RoundHole", "A round hole in a face", {Of("face", 'f', "face"), Num("radius", 3, "v:r"), Num("depth", 0, "v:d"), Num("tipAngle", 180, "v:t"), One("direction", "normal=n|down=z", 0, "v:way")}, [](Ctx& c) {
    const Ref f = c.face("face"); c.call(190, A(f.id, f.k, f.p, c.choice("direction") ? P3{0, 0, -1} : P3{}, c.num("depth"), 0, 0, c.num("radius"), std::min(180.0, c.num("tipAngle")) * RAD)); }});
  l.push_back({"MakeHole", "A hole of any outline through solids", {Of("shapes", 'S', "a"), Of("curve", 'c', "path"), Num("depth", 0, "v:d"), One("direction", "down=z|normal=n|x=x|y=y|along=along", 0, "v:way"), Yes("bothSides", false, "v:both"), Of("along", 'c', "path2", false), Yes("smooth", false, "v:smooth")}, [](Ctx& c) {
    const int w = c.choice("direction"); const bool smooth = c.flag("smooth"); const auto r = rail(c.line("curve"), true, smooth);
    for (int id : c.shapes("shapes")) { if (w == 4) c.call(199, A(3, id, 2, r, rail(c.line("along"), false, smooth))); else c.call(199, A(3, id, w == 1 ? 0 : 1, w == 2 ? P3{1, 0, 0} : w == 3 ? P3{0, 1, 0} : P3{0, 0, -1}, std::max(0.0, c.num("depth")), c.flag("bothSides"), r)); } }});
  l.push_back({"MergeAllCoplanarFaces", "Faces on one plane become one", {Of("shapes", 'S', "a")}, [](Ctx& c) { for (int id : c.shapes("shapes")) c.call(9, A(id, 0, 0)); }});
  l.push_back({"MergeCoplanarFace", "A face and those that go on from it become one", {Of("face", 'f', "face")}, [](Ctx& c) { const Ref f = c.face("face"); c.call(9, A(f.id, 0, 1, f.k)); }});
}

inline void placeCommands(std::vector<Command>& l) {
  l.push_back({"Rotate3D", "Turned round the line from `from` to `to`", {Of("shapes", 'S', "a"), At("from", "pts:0"), At("to", "pts:1", true), Num("angle", 45, "v:a")}, [](Ctx& c) { const P3 o = c.point("from"), u = c.point("to") - o; for (int id : c.shapes("shapes")) c.call(7, turn(id, o, u, c.num("angle") * RAD)); }});
  l.push_back({"Orient", "Moved by two points of its own on to two others", {Of("shapes", 'S', "a"), At("from1", "pts:0", true), At("from2", "pts:1", true), At("to1", "pts:2", true), At("to2", "pts:3", true), Yes("scaleToFit", false, "v:fit")}, [](Ctx& c) {
    const P3 p = c.point("from1"), q = c.point("from2"), s = c.point("to1"), t = c.point("to2"); if (!(dist(p, q) > 0 && dist(s, t) > 0)) throw Error("input", "a direction is missing");
    const P3 a = unit(q - p), b = unit(t - s), w = cross(a, b); const double k = c.flag("scaleToFit") ? dist(s, t) / dist(p, q) : 1;
    P3 u{0, 0, 1}; double angle = 0; if (norm(w) > 1e-9) { u = unit(w); angle = std::atan2(norm(w), dot(a, b)); } else if (!(dot(a, b) > 0)) { u = unit(cross(a, std::fabs(a.z) < 0.9 ? P3{0, 0, 1} : P3{1, 0, 0})); angle = 3.141592653589793; }
    const P3 x = turned(u, angle, {1, 0, 0}), y = turned(u, angle, {0, 1, 0}), z = turned(u, angle, {0, 0, 1});
    for (int id : c.shapes("shapes")) c.call(7, moved(id, s - (x * p.x + y * p.y + z * p.z) * k, x, y, z, k)); }});
  l.push_back({"Orient3Pt", "Moved by three points of its own on to three others", {Of("shapes", 'S', "a"), Pts("from", "pts:0-3"), Pts("to", "pts:3-6")}, [](Ctx& c) {
    const auto p = three(c, "from"), q = three(c, "to");
    const auto basis = [](const std::vector<P3>& r, P3* e) { if (!(dist(r[1], r[0]) > 0 && norm(cross(r[1] - r[0], r[2] - r[0])) > 0)) throw Error("input", "three points in one line"); e[0] = unit(r[1] - r[0]); e[2] = unit(cross(e[0], r[2] - r[0])); e[1] = cross(e[2], e[0]); };
    P3 A0[3], B0[3], X[3]; basis(q, A0); basis(p, B0); const auto part = [](const P3& v, int j) { return j == 0 ? v.x : j == 1 ? v.y : v.z; };
    for (int j = 0; j < 3; ++j) X[j] = A0[0] * part(B0[0], j) + A0[1] * part(B0[1], j) + A0[2] * part(B0[2], j);
    for (int id : c.shapes("shapes")) c.call(7, moved(id, q[0] - (X[0] * p[0].x + X[1] * p[0].y + X[2] * p[0].z), X[0], X[1], X[2])); }});
  l.push_back({"ArrayLinear", "Copies in a row", {Of("shapes", 'S', "a"), At("from", "pts:0"), At("to", "pts:1", true), Int("count", 4, "v:n"), Yes("fill", false, "v:fill")}, [](Ctx& c) { const auto a = c.shapes("shapes"); c.call(225, A((int)a.size(), a, 1, c.whole("count"), c.point("to") - c.point("from"), c.flag("fill"))); }});
  l.push_back({"Array", "Copies in rows, columns and layers", {Of("shapes", 'S', "a"), Int("countX", 3, "v:nx"), Int("countY", 2, "v:ny"), Int("countZ", 1, "v:nz"), Num("x", 30, "v:x"), Num("y", 30, "v:y"), Num("z", 30, "v:z"), Yes("fill", false, "v:fill")}, [](Ctx& c) {
    const auto a = c.shapes("shapes"); c.call(225, A((int)a.size(), a, 0, c.whole("countX"), c.whole("countY"), c.whole("countZ"), c.num("x"), c.num("y"), c.num("z"), c.flag("fill"))); }});
  l.push_back({"ArrayPolar", "Copies round an axis", {Of("shapes", 'S', "a"), At("center", "pts:0"), Int("count", 6, "v:n"), Num("angle", 360, "v:a"), Yes("angleBetween", false, "v:each"), Num("rise", 0, "v:rise"), Yes("turnItems", true, "v:turn"), One("axis", "x=x|y=y|z=z", 2, "v:axis")}, [](Ctx& c) {
    const auto a = c.shapes("shapes"); c.call(225, A((int)a.size(), a, 2, c.point("center"), axisOf(c.choice("axis")), c.whole("count"), c.num("angle") * RAD, c.flag("angleBetween"), c.num("rise"), c.flag("turnItems"))); }});
}

inline void curveEditCommands(std::vector<Command>& l) {
  l.push_back({"Extend", "A curve made longer: up to `to`, or by `length`", {Of("end", 't', "spot0"), Of("to", 'S', "b", false), Num("length", 0, "v:len"), One("type", HOW, 0, "v:how")}, [](Ctx& c) {
    const Ref e = c.place("end"); const double len = c.num("length"); auto d = A(e.id, e.p, c.choice("type")); if (len != 0) put(d, A(0, len)); else { const auto b = c.shapes("to"); put(d, A(1, (int)b.size(), b)); } c.call(109, d); }});
  l.push_back({"ExtendDynamic", "A curve made longer to a point, or by a length", {Of("end", 't', "spot0"), At("to", "pts:0"), One("type", "natural=0|line=1|arc=2|smooth=3|arcTo=4|smoothTo=5", 0, "v:how"), Num("length", 0, "v:len")}, [](Ctx& c) {
    const Ref e = c.place("end"); const int how = c.choice("type"); const double len = c.num("length"); auto d = A(e.id, e.p, how > 3 ? 0 : how); if (len != 0) put(d, A(0, len)); else put(d, A(how > 3 ? how - 1 : 2, c.point("to"))); c.call(109, d); }});
  l.push_back({"Connect", "Two curves extended or cut to meet", {Of("first", 't', "spot0"), Of("second", 't', "spot1"), One("type", "natural=0|line=1", 0, "v:how"), Yes("join", true, "v:one")}, [](Ctx& c) { const Ref a = c.place("first"), b = c.place("second"); c.call(110, A(a.id, a.p, b.id, b.p, c.choice("type"), c.flag("join"))); }});
  l.push_back({"Offset", "A curve offset towards `side`", {Of("curves", 'S', "c"), At("side", "pts:0", true), Num("distance", 2, "v:d"), Yes("through", false, "v:thru"), One("corner", CORNER, 0, "v:corner"), Yes("bothSides", false, "v:both"), One("cap", "none=0|flat=1|round=2", 0, "v:cap")}, [](Ctx& c) {
    const auto a = c.shapes("curves"); c.call(111, A(c.flag("through") ? 0.0 : c.num("distance"), 1, c.choice("corner"), c.flag("bothSides"), c.choice("cap"), c.point("side"), (int)a.size(), a)); }});
  l.push_back({"OffsetMultiple", "A curve offset several times", {Of("curves", 'S', "c"), At("side", "pts:0", true), Num("distance", 2, "v:d"), Int("count", 3, "v:n"), One("corner", CORNER, 0, "v:corner"), Yes("bothSides", false, "v:both")}, [](Ctx& c) {
    const auto a = c.shapes("curves"); c.call(111, A(c.num("distance"), c.whole("count"), c.choice("corner"), c.flag("bothSides"), 0, c.point("side"), (int)a.size(), a)); }});
  const auto pair = [](Ctx& c, const std::vector<double>& what) { const Ref a = c.place("first"), b = c.place("second"); c.call(112, A(a.id, a.p, b.id, b.p, c.choice("type"), what, c.flag("trim"), c.flag("join"))); };
  l.push_back({"Fillet", "A round corner between two curves", {Of("first", 't', "spot0"), Of("second", 't', "spot1"), Num("radius", 2, "v:r"), Yes("trim", true, "v:trim"), Yes("join", true, "v:one"), One("type", "natural=0|line=1", 0, "v:how")}, [=](Ctx& c) { pair(c, A(0, c.num("radius"))); }});
  l.push_back({"Chamfer", "A flat corner between two curves", {Of("first", 't', "spot0"), Of("second", 't', "spot1"), Num("distance1", 2, "v:d"), Num("distance2", 2, "v:e"), Yes("trim", true, "v:trim"), Yes("join", true, "v:one"), One("type", "natural=0|line=1", 0, "v:how")}, [=](Ctx& c) { pair(c, A(1, c.num("distance1"), c.num("distance2"))); }});
  const auto ends = [](Ctx& c, const std::vector<double>& what) { const Ref a = c.place("first"), b = c.place("second"); c.call(113, A(a.id, a.k, a.p, b.id, b.k, b.p, what)); };
  l.push_back({"BlendCrv", "A curve that joins the ends of two curves smoothly", {Of("first", 't', "spot0"), Of("second", 't', "spot1"), One("continuity1", G012, 2, "v:g1"), Num("bulge1", 1, "v:k1"), One("continuity2", G012, 2, "v:g2"), Num("bulge2", 1, "v:k2")}, [=](Ctx& c) { ends(c, A(0, c.choice("continuity1"), c.num("bulge1"), c.choice("continuity2"), c.num("bulge2"))); }});
  l.push_back({"Blend", "A quick blend between the ends of two curves", {Of("first", 't', "spot0"), Of("second", 't', "spot1"), One("continuity", "tangent=1|curvature=2", 1, "v:g")}, [=](Ctx& c) { const int g = c.choice("continuity") + 1; ends(c, A(0, g, 1, g, 1)); }});
  l.push_back({"ArcBlend", "Two arcs between the ends of two curves", {Of("first", 't', "spot0"), Of("second", 't', "spot1"), Num("ratio", 1, "v:k")}, [=](Ctx& c) { ends(c, A(1, c.num("ratio"))); }});
  l.push_back({"Match", "An end of a curve led to the end of another", {Of("end", 't', "spot0"), Of("to", 't', "spot1"), One("continuity", G012, 2, "v:g"), Yes("keepOtherEnd", true, "v:keep"), Yes("join", false, "v:one")}, [](Ctx& c) { const Ref a = c.place("end"), b = c.place("to"); c.call(114, A(a.id, a.p, b.id, b.k, b.p, c.choice("continuity"), c.flag("keepOtherEnd"), c.flag("join"))); }});
  l.push_back({"Conic", "A conic from `start` to `end`: by rho, or through a fourth point", {At("start", "pts:0", true), At("end", "pts:1", true), At("apex", "pts:2", true), At("through", "pts:3"), Num("rho", 0, "v:rho")}, [](Ctx& c) {
    const P3 a = c.point("start"), b = c.point("end"), t = c.point("apex"); const double rho = c.num("rho"); if (rho != 0) c.call(116, A(0, a, b, t, rho)); else { if (!c.has("through")) throw Usage("rho or through is needed"); c.call(116, A(1, a, b, t, c.point("through"))); } }});
  l.push_back({"Parabola", "A parabola: vertex (or focus), focus (or way it opens), end", {Of("points", 'P', "pts"), One("startWith", "vertex=0|focus=1", 0, "v:by"), Yes("half", false, "v:half"), Yes("markFocus", false, "v:mark")}, [](Ctx& c) { c.call(116, A(c.choice("startWith") ? 3 : 2, three(c, "points"), c.flag("half"), c.flag("markFocus"))); }});
  l.push_back({"Parabola3Pt", "A parabola from end to end through (or by) a point between", {Of("points", 'P', "pts"), One("middle", "onCurve=0|vertex=1|focus=2", 0, "v:m"), Yes("markFocus", false, "v:mark")}, [](Ctx& c) { c.call(116, A(4, c.choice("middle"), three(c, "points"), c.flag("markFocus"))); }});
}

// ---- answered in numbers
inline Json one(const std::initializer_list<std::pair<const char*, Json>>& l) { Json v = Json::object(); for (const auto& p : l) v.set(p.first, p.second); return v; }
inline void askCommands(std::vector<Command>& l) {
  l.push_back({"EdgeContinuity", "How the two faces of edges meet", {Of("edges", 'E', "edges")}, [](Ctx& c) { for (const Ref& e : c.edges("edges")) { c.call(21, A(e.id)); c.call(169, A(e.id, e.k)); } },
    [](Ctx& c, const std::vector<Json>& t) { const auto e = c.edges("edges"); Json out = Json::array(); for (size_t i = 0; i < e.size() && 2 * i + 1 < t.size(); ++i) { const Json& k = t[2 * i].at("edges").a.at((size_t)e[i].k); Json q = t[2 * i + 1]; if (q.find("angle")) q.set("angle", q.at("angle").n / RAD); q.set("convexity", k.a.at(0).n == 1 ? "convex" : k.a.at(0).n == -1 ? "concave" : k.a.at(0).n == 0 ? "smooth" : k.a.at(0).n == 2 ? "seam" : "mixed"); out.push(std::move(q)); } return one({{"edges", out}}); }});
  l.push_back({"CutVolume", "The volume that two solids have in common", {Of("shapes", 'S', "a")}, [](Ctx& c) { const auto a = c.shapes("shapes"); if (a.size() != 2) throw Usage("shapes: two solids are expected"); c.call(22, A(a[0], a[1])); }, [](Ctx&, const std::vector<Json>& t) { return one({{"volume", t.at(0).at("volume")}}); }});
  l.push_back({"Check", "Whether shapes are sound", {Of("shapes", 'S', "a")}, [](Ctx& c) { for (int id : c.shapes("shapes")) c.call(20, A(id)); },
    [](Ctx&, const std::vector<Json>& t) { bool sound = true; Json out = Json::array(); for (const Json& q : t) { const bool sheet = q.at("sheet").b, good = sheet || q.at("sound").b; sound = sound && good; out.push(one({{"sheet", sheet}, {"sound", good}, {"fault", good ? Json("") : q.at("fault")}})); } return one({{"sound", sound}, {"each", out}}); }});
  l.push_back({"ShowEdges", "How many open, non-manifold and other edges there are", {Of("shapes", 'S', "a"), One("show", "naked=0|all=1", 0, "v:kind")}, [](Ctx& c) { for (int id : c.shapes("shapes")) c.call(224, A(id)); },
    [](Ctx&, const std::vector<Json>& t) { return one({{"open", sum(t, "free")}, {"nonManifold", sum(t, "crowded")}, {"inner", sum(t, "inner")}, {"seam", sum(t, "seam")}}); }});
  const auto radius = [](Ctx& c) { const Ref p = c.place("at"); c.call(107, A(2, p.id, p.k, p.p, 0)); };
  l.push_back({"Radius", "The radius of a curve at a place (null: it is straight)", {Of("at", 't', "spot0")}, radius, [](Ctx&, const std::vector<Json>& t) { const double r = t.at(0).at("r").n; return one({{"radius", r != 0 ? Json(r) : Json()}}); }});
  l.push_back({"Diameter", "The diameter of a curve at a place (null: it is straight)", {Of("at", 't', "spot0")}, radius, [](Ctx&, const std::vector<Json>& t) { const double r = t.at(0).at("r").n; return one({{"diameter", r != 0 ? Json(2 * r) : Json()}}); }});
  l.push_back({"Angle", "The angle between two lines: by points, or by places on the lines", {At("start1", "pts:0"), At("end1", "pts:1"), At("start2", "pts:2"), At("end2", "pts:3"), Of("first", 't', "spot0", false), Of("second", 't', "spot1", false)}, [](Ctx& c) {
    if (c.has("first") || c.has("second")) { const Ref a = c.place("first"), b = c.place("second"); c.call(107, A(1, a.id, a.k, a.p, b.id, b.k, b.p)); } else c.call(107, A(0, c.point("end1") - c.point("start1"), c.point("end2") - c.point("start2"))); },
    [](Ctx&, const std::vector<Json>& t) { const double a = t.at(0).at("angle").n / RAD; return one({{"angle", a}, {"rest", 180 - a}}); }});
  l.push_back({"CrvDeviation", "How far two curves are apart", {Of("curves", 'S', "c")}, [](Ctx& c) { const auto a = c.shapes("curves"); if (a.size() != 2) throw Usage("curves: two curves are expected"); c.call(107, A(4, a[0], -1, a[1], -1)); }, [](Ctx&, const std::vector<Json>& t) { return one({{"max", t.at(0).at("most")}, {"min", t.at(0).at("least")}}); }});
  l.push_back({"GCon", "How two curves meet at their ends: -1 apart, 0 G0, 1 G1, 2 G2", {Of("first", 't', "spot0"), Of("second", 't', "spot1")}, [](Ctx& c) { const Ref a = c.place("first"), b = c.place("second"); c.call(107, A(3, a.id, a.k, a.p, b.id, b.k, b.p)); },
    [](Ctx&, const std::vector<Json>& t) { const Json& q = t.at(0); return one({{"continuity", q.at("grade")}, {"gap", q.at("gap")}, {"angle", q.at("angle").n / RAD}}); }});
  l.push_back({"ShowEnds", "How many of the curves are open and how many closed", {Of("curves", 'S', "c")}, [](Ctx& c) { const auto a = c.shapes("curves"); c.call(107, A(5, (int)a.size(), a)); }, [](Ctx& c, const std::vector<Json>& t) { const double n = t.at(0).at("open").n; return one({{"open", n}, {"closed", (double)c.shapes("curves").size() - n}}); }});
}

inline void lineCommands(std::vector<Command>& l) { joinCommands(l); partCommands(l); placeCommands(l); curveEditCommands(l); askCommands(l); }
}  // namespace cad
