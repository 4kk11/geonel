// commands_surfaces.hpp - curves through points, walls and bands, flattening, cutting, faces and edges of what is there,
// and curves made anew (part of commands.hpp).
namespace cad {
// the faces of a list, shape by shape: the shape, `head`, how many, which
inline void byShape(Ctx& c, int op, const char* name, const std::function<std::vector<double>(int, int)>& head) {
  const auto f = c.faces(name); for (int id : ids(f)) { const auto mine = of(f, id); auto d = head(id, (int)mine.size()); for (const Ref& r : mine) d.push_back(r.k); c.call(op, d); } }
// beside what is there: where a pattern laid flat or a drawing is put
inline P3 besideOf(const Box& b) { return {b.hi.x + 0.1 * std::max({b.hi.x - b.lo.x, b.hi.y - b.lo.y, b.hi.z - b.lo.z}), b.lo.y, 0}; }
inline void pieces(Ctx& c, const char* name, int op, const std::vector<double>& tail) { for (int id : c.shapes(name)) c.call(op, A(id, tail)); }
#define WAY3 "auto=auto|front=along|back=against"
#define ISO "u=1|v=2|both=3"

inline void drawCommands(std::vector<Command>& l) {
  l.push_back({"Hyperbola", "A hyperbola; `points`: two that define it (by `definedBy`) and the end", {Of("points", 'P', "pts"), One("definedBy", "center=centre|coefficients=coef|foci=foci|vertex=vertex|tip=tip", 0, "v:by"), Num("a", 5, "v:a"), Num("b", 5, "v:b"), Yes("bothSides", false, "v:two"), Yes("markFocus", false, "v:mark"), Yes("asymptotes", false, "v:asym")}, [](Ctx& c) {
    static const int HOW6[] = {6, 9, 7, 8, 5}; const int by = c.choice("definedBy"); auto d = A(HOW6[by], three(c, "points")); if (by == 1) put(d, A(c.num("a"), c.num("b"))); put(d, A(c.flag("bothSides"), c.flag("markFocus"))); c.call(116, d); }});
  l.push_back({"Catenary", "A hanging chain or a standing arch, by its sag, its length or a point", {At("start", "pts:0", true), At("end", "pts:1", true), At("through", "pts:2"), One("direction", "down=down|up=up|flat=flat", 0, "v:dir"), Num("sag", 5, "v:s"), Num("length", 0, "v:len"), Yes("markLowest", false, "v:mark")}, [](Ctx& c) {
    const P3 a = c.point("start"), b = c.point("end"), p = c.point("through"), w = b - a; const int dir = c.choice("direction"); const double len = c.num("length"); const double l2 = std::hypot(w.x, w.y);
    P3 down{0, 0, dir == 1 ? 1.0 : -1.0}; if (dir == 2) { if (!(l2 > 0)) throw Error("input", "a direction is missing"); const P3 n{-w.y / l2, w.x / l2, 0}; const double side = c.has("through") && dot(p - a, n) < 0 ? -1 : 1; down = n * side; }
    auto d = A(a, b, down); if (len != 0) put(d, A(0, len)); else if (dir == 2) { if (!c.has("through")) throw Usage("through or length is needed"); put(d, A(3, p)); } else put(d, A(2, c.num("sag"))); put(d, c.flag("markLowest")); c.call(117, d); }});
  l.push_back({"MarkFoci", "Points at the foci of conics", {Of("curves", 'S', "c"), Yes("axisLines", false, "v:axis")}, [](Ctx& c) { const auto a = c.shapes("curves"); c.call(118, A(c.flag("axisLines"), (int)a.size(), a)); }});
  const auto through = [](Ctx& c) { return A(c.choice("pointsAre") ? 0 : 1, std::min(11.0, c.num("degree")), c.choice("knots")); };
  l.push_back({"CurveThroughPt", "A curve from point shapes", {Of("points", 'S', "a"), One("pointsAre", "interpolated=1|control=0", 0, "v:how"), Num("degree", 3, "v:deg"), One("knots", "chord=0|sqrtChord=1|uniform=2", 0, "v:knots"), Yes("closed", false, "v:closed")}, [=](Ctx& c) { const auto a = c.shapes("points"); c.call(260, A(through(c), c.flag("closed"), 0, (int)a.size(), a)); }});
  l.push_back({"CurveThroughPolyline", "A curve from the corners of polylines", {Of("curves", 'S', "c"), One("pointsAre", "interpolated=1|control=0", 0, "v:how"), Num("degree", 3, "v:deg"), One("knots", "chord=0|sqrtChord=1|uniform=2", 0, "v:knots")}, [=](Ctx& c) { for (int id : c.shapes("curves")) c.call(260, A(through(c), 0, 1, id)); }});
  l.push_back({"LineThroughPt", "The line that fits point shapes best", {Of("points", 'S', "a")}, [](Ctx& c) { const auto a = c.shapes("points"); c.call(261, A((int)a.size(), a)); }});
  const auto onward = [](Ctx& c, int kind) { const Ref e = c.place("end"); const auto p = c.points("points"); c.call(262, A(e.id, e.p, kind, c.flag("closed"), (int)p.size(), p)); };
  l.push_back({"ContinueCurve", "A curve drawn on with control points", {Of("end", 't', "spot0"), Pts("points", "pts"), Yes("closed", false, "v:closed")}, [=](Ctx& c) { onward(c, 0); }});
  l.push_back({"ContinueInterpCrv", "A curve drawn on through points", {Of("end", 't', "spot0"), Pts("points", "pts"), Yes("closed", false, "v:closed")}, [=](Ctx& c) { onward(c, 1); }});
  l.push_back({"Sketch", "A smooth curve with few points from a line drawn by hand", {Pts("points", "pts"), Num("tolerance", 0, "v:tol"), Yes("closed", false, "v:closed")}, [](Ctx& c) { const auto p = c.points("points"); c.call(263, A(c.num("tolerance"), c.flag("closed"), (int)p.size(), p)); }});
  l.push_back({"Ribbon", "A flat band beside a curve", {Of("curve", 's', "c"), At("side", "pts:0", true), Num("width", 2, "v:d"), Yes("through", false, "v:thru"), One("corner", CORNER, 0, "v:corner"), Yes("bothSides", false, "v:both"), Yes("offsetCurves", true, "v:line")}, [](Ctx& c) {
    c.call(265, A(c.flag("through") ? 0.0 : c.num("width"), c.choice("corner"), c.flag("bothSides"), c.point("side"), c.flag("offsetCurves"), 1, c.shape("curve"))); }});
  l.push_back({"RibbonOffset", "A band along a curve in space", {Of("curve", 's', "c"), At("side", "pts:0", true), Num("width", 2, "v:d"), Yes("through", false, "v:thru"), Yes("bothSides", false, "v:both"), One("corner", "round=round|mitre=mitre", 0, "v:corner"), Num("cornerRadius", 0, "v:r"), Num("tilt", 0, "v:tilt"), One("up", "z=z|x=x|y=y|normal=flat", 0, "v:up"), One("simplify", "none=0|tolerance=1|points=2", 0, "v:lay"), Num("tolerance", 0.01, "v:tol"), Int("pointCount", 12, "v:n")}, [](Ctx& c) {
    const int up = c.choice("up"), lay = c.choice("simplify"); auto d = A(c.flag("through") ? 0.0 : c.num("width"), c.flag("bothSides"), up == 0 ? P3{0, 0, 1} : up == 1 ? P3{1, 0, 0} : up == 2 ? P3{0, 1, 0} : P3{}, c.num("tilt") * RAD, c.choice("corner") == 0, c.num("cornerRadius"), c.point("side"), c.shape("curve"));
    if (lay) put(d, lay == 2 ? A(c.whole("pointCount"), 0) : A(0, c.num("tolerance"))); c.call(278, d); }});
  l.push_back({"TextObject", "Text as solids, surfaces or curves, with the letters of a font file", {Of("font", 'B', "font"), At("at", "pts:0"), Of("text", 'x', "v:text", false), One("output", "solid=0|surfaces=1|curves=2", 0, "v:what"), Num("height", 10, "v:h"), Num("thickness", 2, "v:d"), Num("letterSpacing", 0, "v:gap"), Num("lineSpacing", 1, "v:pitch"), One("align", "left=0|center=1|right=2", 0, "v:align"), Int("fontNumber", 1, "v:which")}, [](Ctx& c) {
    std::string s = "ABC"; if (c.has("text")) { if (c.args.at("text").type != Json::Str) throw Usage("text: a string is expected"); s = c.args.at("text").s; }
    std::vector<double> cp; bool some = false; for (size_t i = 0; i < s.size(); ) { const unsigned char b = (unsigned char)s[i]; const int n = b < 0x80 ? 1 : b < 0xe0 ? 2 : b < 0xf0 ? 3 : 4; unsigned u = n == 1 ? b : b & (0x3f >> (n - 1)); for (int k = 1; k < n && i + (size_t)k < s.size(); ++k) u = (u << 6) | ((unsigned char)s[i + (size_t)k] & 0x3f); i += (size_t)n; cp.push_back(-(double)u); some = some || (u != ' ' && u != '\n' && u != '\t' && u != '\r'); }
    const int what = c.choice("output"); if (!g_font) throw Error("nofont", "a font file is missing"); if (!some) throw Error("blank", "there is nothing to write"); if (cp.size() > 500) throw Error("long", "more than 500 characters"); if (what == 0 && c.num("thickness") == 0) throw Error("input", "a depth is missing");
    c.call(287, A(what, c.whole("fontNumber") - 1, c.num("height"), c.num("thickness"), c.num("letterSpacing"), c.num("lineSpacing"), c.choice("align"), at(c.point("at")), (int)cp.size(), cp)); }});
  l.push_back({"Boss", "Closed flat curves extruded up to a solid or sheet and joined to it", {Of("curves", 'S', "c"), Of("target", 's', "b"), Num("draftAngle", 0, "v:a"), One("direction", WAY3, 0, "v:way")}, [](Ctx& c) { const auto a = c.shapes("curves"); const int w = c.choice("direction"); c.call(268, A(w == 2 ? -1 : w, c.num("draftAngle") * RAD, c.shape("target"), (int)a.size(), a)); }});
  l.push_back({"Rib", "A curve given a thickness, extruded to a solid and joined to it", {Of("curve", 's', "c"), Of("target", 's', "b"), Num("width", 2, "v:w"), One("curveIs", "side=side|plan=plan", 0, "v:how"), One("thicken", "both=both|left=left|right=right", 0, "v:on"), Num("draftAngle", 0, "v:a"), One("direction", WAY3, 0, "v:way")}, [](Ctx& c) {
    const int w = c.choice("direction"), on = c.choice("thicken"); c.call(269, A(w == 2 ? -1 : w, c.num("draftAngle") * RAD, (c.choice("curveIs") == 0 ? 1 : 0) + (on == 1 ? 2 : on == 2 ? 4 : 0), c.num("width"), c.shape("target"), c.shape("curve"))); }});
  l.push_back({"Fin", "A wall standing on a curve on a face", {Of("curve", 's', "c"), Of("face", 'f', "face"), Num("height", 5, "v:h"), Num("endHeight", 0, "v:h2"), Of("heightsAt", 'T', "finspots", false), Yes("alongFace", false, "v:flat")}, [](Ctx& c) {
    const Ref f = c.face("face"); const double h = c.num("height"), h2 = c.num("endHeight"); const auto places = c.places("heightsAt"); if (places.size() > 6) throw Usage("heightsAt: six places at most");
    auto d = A(f.id, f.k, c.flag("alongFace"), h, h2 != 0, h2 != 0 ? h2 : h, (int)places.size()); for (const Ref& p : places) put(d, A(p.p, p.valued ? p.value : 5.0)); put(d, c.shape("curve")); c.call(270, d); }});
}

inline void flatCommands(std::vector<Command>& l) {
  const auto unroll = [](Ctx& c, int keep) { const auto a = c.shapes("shapes"); const P3 at = c.choice("placeAt") ? P3{} : besideOf(c.box(a)); const int way = keep ? c.choice("straight") : 0;
    c.call(271, A((c.flag("explode") ? 1 : 0) + (c.flag("labelEdges") ? 4 : 0) + 8 * way + keep, c.num("maxStretch") / 100, at, (int)a.size(), a)); };
  l.push_back({"UnrollSrf", "Surfaces that bend one way only laid flat, without stretching", {Of("shapes", 'S', "c"), Yes("explode", false, "v:apart"), Yes("labelEdges", false, "v:mark"), One("placeAt", "beside=side|origin=zero", 0, "v:at"), Num("maxStretch", 0.1, "v:most")}, [=](Ctx& c) { unroll(c, 0); }});
  l.push_back({"UnrollSrfUV", "As UnrollSrf, keeping the parameters", {Of("shapes", 'S', "c"), Yes("explode", false, "v:apart"), Yes("labelEdges", false, "v:mark"), One("placeAt", "beside=side|origin=zero", 0, "v:at"), Num("maxStretch", 0.1, "v:most"), One("straight", "auto=0|u=1|v=2", 0, "v:way")}, [=](Ctx& c) { unroll(c, 2); }});
  l.push_back({"FlattenSrf", "The outline of two edges of a sheet laid flat", {Of("edges", 'E', "edges")}, [](Ctx& c) { const auto e = c.edges("edges"); if (e.size() < 2) throw Usage("edges: two edges are expected"); c.call(274, A(besideOf(c.box({e[0].id})), e[0].id, e[0].k, e[1].id, e[1].k)); }});
  l.push_back({"CreateUVCrv", "The u-v rectangle of a face, and curves on it, laid flat", {Of("face", 'f', "face"), Of("curves", 'S', "c", false)}, [](Ctx& c) { const Ref f = c.face("face"); const auto a = c.shapes("curves"); c.call(272, A(f.id, f.k, besideOf(c.box({f.id})), (int)a.size(), a)); }});
  l.push_back({"ApplyCrv", "Flat curves of the u-v rectangle wound back on to a face", {Of("curves", 'S', "c"), Of("face", 'f', "face")}, [](Ctx& c) { const Ref f = c.face("face"); const auto a = c.shapes("curves"); c.call(273, A(f.id, f.k, (int)a.size(), a)); }});
}

inline void cutCommands(std::vector<Command>& l) {
  l.push_back({"IntersectSelf", "Points where curves cross themselves", {Of("curves", 'S', "c")}, [](Ctx& c) { const auto a = c.shapes("curves"); c.call(105, A((int)a.size(), a)); }});
  const auto seen = [](Ctx& c) { auto d = A(c.flag("extendCutters"), c.has("view")); if (c.has("view")) put(d, c.point("view")); return d; };
  l.push_back({"Trim", "The part of a curve or sheet at `at` cut away by `cutters`", {Of("cutters", 'S', "b"), Of("at", 't', "spot0"), Yes("extendCutters", false, "v:on"), At("view", "eye")}, [=](Ctx& c) { const auto b = c.shapes("cutters"); const Ref p = c.place("at"); c.call(131, A((int)b.size(), b, p.id, p.p, seen(c))); }});
  l.push_back({"Split", "Curves and surfaces split by `tools`, along the u/v lines of a face, or a curve at a point", {Of("shapes", 'S', "a", false), Of("tools", 'S', "b", false), Of("isoFace", 'f', "isoface", false), One("iso", "none=0|u=1|v=2|both=3", 0, "v:iso"), Of("at", 't', "atspot", false), Yes("extendCutters", false, "v:on"), At("view", "eye")}, [=](Ctx& c) {
    if (c.choice("iso")) { const Ref f = c.face("isoFace"); c.call(137, A(f.id, 8, f.k, f.p, c.choice("iso"), 1)); }
    else if (c.has("at")) { const Ref p = c.place("at"); c.call(102, A(p.id, 1, p.p)); }
    else { const auto a = c.shapes("shapes"), b = c.shapes("tools"); if (a.empty() || b.empty()) throw Usage("shapes and tools, or isoFace with iso, or at are needed"); c.call(130, A((int)a.size(), a, (int)b.size(), b, seen(c))); } }});
  l.push_back({"SplitFace", "A face divided by a curve, or along its u/v lines", {Of("face", 'f', "face"), Of("curve", 'c', "path", false), One("iso", "none=0|u=1|v=2|both=3", 0, "v:iso"), Yes("smooth", false, "v:smooth"), Yes("closed", false, "v:closed")}, [](Ctx& c) {
    const Ref f = c.face("face"); if (c.choice("iso")) c.call(137, A(f.id, 8, f.k, f.p, c.choice("iso"), 0)); else c.call(132, A(f.id, f.k, f.n, rail(c.line("curve"), c.flag("closed"), c.flag("smooth")))); }});
  const auto planar = [](Ctx& c, int how) { const auto a = c.shapes("shapes"), b = how == 2 ? c.shapes("tools") : std::vector<int>(); c.call(133, A(how, (int)a.size(), a, (int)b.size(), b)); };
  l.push_back({"PlanarUnion", "The union of flat faces of one plane", {Of("shapes", 'S', "a")}, [=](Ctx& c) { planar(c, 0); }});
  l.push_back({"PlanarDifference", "Flat faces without others of the same plane", {Of("shapes", 'S', "a"), Of("tools", 'S', "b")}, [=](Ctx& c) { planar(c, 2); }});
  l.push_back({"PlanarIntersection", "What flat faces of one plane share", {Of("shapes", 'S', "a")}, [=](Ctx& c) { planar(c, 1); }});
}

inline void faceCommands(std::vector<Command>& l) {
  l.push_back({"ExtractSrf", "Faces taken off (what stays comes first)", {Of("faces", 'F', "faces"), Yes("copy", false, "v:copy")}, [](Ctx& c) { byShape(c, 136, "faces", [&](int id, int n) { return A(id, c.flag("copy") ? 2 : 1, n); }); }});
  l.push_back({"DeleteFaces", "Faces deleted; with `fill` the faces beside close the gap", {Of("faces", 'F', "faces"), Yes("fill", false, "v:fill")}, [](Ctx& c) {
    const auto f = c.faces("faces"); for (int id : ids(f)) { const auto mine = of(f, id); if (c.flag("fill")) { auto d = A(id, mine[0].k, 4, (int)mine.size() - 1); for (size_t i = 1; i < mine.size(); ++i) d.push_back(mine[i].k); c.call(197, d); } else { auto d = A(id, 0, (int)mine.size()); for (const Ref& r : mine) d.push_back(r.k); c.call(136, d); } } }});
  l.push_back({"Flip", "Sheets turned over, curves run the other way", {Of("shapes", 'S', "a")}, [](Ctx& c) { for (int id : c.shapes("shapes")) { if (c.wire(id)) c.call(283, A(0, id)); else c.call(137, A(id, 0)); } }});
  const auto untrim = [](Ctx& c, int what) { byShape(c, 137, "faces", [&](int id, int n) { return A(id, 13, what, c.flag("keepJoined"), n); }); };
  l.push_back({"UntrimAll", "All trims of faces taken off", {Of("faces", 'F', "faces"), Yes("keepJoined", true, "v:keep")}, [=](Ctx& c) { untrim(c, 1); }});
  l.push_back({"UntrimHoles", "The holes of faces closed", {Of("faces", 'F', "faces"), Yes("keepJoined", false, "v:keep")}, [=](Ctx& c) { untrim(c, 2); }});
  l.push_back({"UntrimBorder", "The outer trim of faces taken off", {Of("faces", 'F', "faces"), Yes("keepJoined", true, "v:keep")}, [=](Ctx& c) { untrim(c, 3); }});
  l.push_back({"ShrinkTrimmedSrf", "Surfaces cut down to what their faces use", {Of("shapes", 'S', "a")}, [](Ctx& c) { pieces(c, "shapes", 137, A(4)); }});
  l.push_back({"ShrinkTrimmedSrfToEdge", "Surfaces cut down closely to their trim edges", {Of("shapes", 'S', "a")}, [](Ctx& c) { pieces(c, "shapes", 137, A(5)); }});
  l.push_back({"MergeAllEdges", "Edges that go on in one another become one", {Of("shapes", 'S', "a")}, [](Ctx& c) { pieces(c, "shapes", 137, A(6)); }});
  const auto onEdges = [](Ctx& c, int how) { const auto e = c.edges("edges"); for (int id : ids(e)) { const auto mine = of(e, id); auto d = A(id, how, (int)mine.size()); for (const Ref& r : mine) d.push_back(r.k); c.call(138, d); } };
  l.push_back({"Untrim", "The trim loop of each edge taken off", {Of("edges", 'E', "edges")}, [=](Ctx& c) { onEdges(c, 0); }});
  l.push_back({"MergeEdge", "What goes on in an edge joined to it", {Of("edges", 'E', "edges")}, [=](Ctx& c) { onEdges(c, 1); }});
  l.push_back({"UnjoinEdge", "Edges let go", {Of("edges", 'E', "edges")}, [=](Ctx& c) { onEdges(c, 2); }});
  l.push_back({"JoinEdge", "Two open edges joined whatever their distance", {Of("edges", 'E', "edges")}, [](Ctx& c) { const auto e = c.edges("edges"); if (e.size() < 2) throw Usage("edges: two edges are expected"); const Ref &a = e[e.size() - 2], &b = e.back(); c.call(139, A(a.id, a.k, b.id, b.k)); }});
  l.push_back({"ReplaceEdge", "A run of open edges replaced by a line, by the edges beside it or by a curve", {Of("edges", 'E', "edges"), One("replaceWith", "line=0|extend=1|curve=2", 0, "v:how"), Of("curve", 'c', "path", false), Yes("keepOldEdge", false, "v:keep"), Yes("smooth", false, "v:smooth"), Yes("closed", false, "v:closed")}, [](Ctx& c) {
    const auto e = c.edges("edges"); const int how = c.choice("replaceWith"); for (int id : ids(e)) { const auto mine = of(e, id); auto d = A(id, 11, (int)mine.size()); for (const Ref& r : mine) d.push_back(r.k); put(d, A(how, c.flag("keepOldEdge"))); if (how == 2) put(d, rail(c.line("curve"), c.flag("closed"), c.flag("smooth"))); c.call(137, d); } }});
  l.push_back({"RebuildEdges", "Edges put back on to their surfaces", {Of("shapes", 'S', "a")}, [](Ctx& c) { pieces(c, "shapes", 137, A(9)); }});
  l.push_back({"RemoveAllNakedMicroEdges", "Very short open edges taken out", {Of("shapes", 'S', "a"), Num("shorterThan", 0.01, "v:len")}, [](Ctx& c) { pieces(c, "shapes", 137, A(10, c.num("shorterThan"))); }});
  l.push_back({"ExtractBadSrf", "Faces that are not sound taken off", {Of("shapes", 'S', "a")}, [](Ctx& c) { pieces(c, "shapes", 137, A(12)); }});
  l.push_back({"SplitEdge", "A corner put into an edge", {Of("at", 't', "spot0")}, [](Ctx& c) { const Ref p = c.place("at"); c.call(137, A(p.id, 7, p.k, p.p)); }});
  const auto rooms = [](Ctx& c) { const auto a = c.shapes("shapes"); c.call(128, A((int)a.size(), a)); };
  l.push_back({"CreateSolid", "The solids that sheets and solids enclose", {Of("shapes", 'S', "a")}, rooms});
  l.push_back({"CreateRegions", "Every region that sheets and solids enclose", {Of("shapes", 'S', "a")}, rooms});
  l.push_back({"PlanarSrf", "Flat faces inside closed flat curves", {Of("curves", 'S', "c")}, [](Ctx& c) { const auto a = c.shapes("curves"); c.call(120, A((int)a.size(), a)); }});
  l.push_back({"Cap", "The flat openings of sheets closed", {Of("shapes", 'S', "a")}, [](Ctx& c) { pieces(c, "shapes", 121, {}); }});
  l.push_back({"PlaneThroughPt", "The plane nearest to point shapes", {Of("points", 'S', "a")}, [](Ctx& c) { const auto a = c.shapes("points"); c.call(122, A((int)a.size(), a)); }});
  l.push_back({"CutPlane", "An upright plane across shapes, through two points", {Of("shapes", 'S', "a"), At("from", "pts:0", true), At("to", "pts:1", true)}, [](Ctx& c) { const auto a = c.shapes("shapes"); c.call(123, A((int)a.size(), a, c.point("from"), c.point("to"), 0, 0, 1)); }});
}

inline void refitCommands(std::vector<Command>& l) {
  l.push_back({"SimplifyCrv", "Parts that are lines or arcs become them", {Of("curves", 'S', "c"), Num("tolerance", 0.001, "v:tol")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(220, A(0, id, c.num("tolerance"))); }});
  l.push_back({"Convert", "Curves as arcs and lines, or as a polyline", {Of("curves", 'S', "c"), One("to", "arcs=1|polyline=2", 0, "v:to"), Num("tolerance", 0.01, "v:tol"), Num("angle", 0, "v:angle"), Num("shortest", 0, "v:least"), Num("longest", 0, "v:most"), Yes("tangent", true, "v:tangent")}, [](Ctx& c) {
    for (int id : c.shapes("curves")) c.call(220, A(c.choice("to") + 1, id, c.num("tolerance"), c.num("angle") * RAD, c.num("shortest"), c.num("longest"), c.flag("tangent"))); }});
  l.push_back({"FitCrv", "Curves made anew within a tolerance", {Of("curves", 'S', "c"), Num("tolerance", 0.01, "v:tol"), Int("degree", 3, "v:deg"), Num("kinkAngle", 1, "v:angle")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(220, A(3, id, c.num("tolerance"), c.whole("degree"), c.num("kinkAngle") * RAD, 0)); }});
  l.push_back({"RebuildCrvNonUniform", "Curves rebuilt with unevenly spaced points", {Of("curves", 'S', "c"), Num("tolerance", 0.01, "v:tol"), Int("maxPoints", 20, "v:n"), Int("degree", 3, "v:deg")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(220, A(3, id, c.num("tolerance"), c.whole("degree"), RAD, c.whole("maxPoints"))); }});
}

inline void surfaceCommands(std::vector<Command>& l) { drawCommands(l); flatCommands(l); cutCommands(l); faceCommands(l); refitCommands(l); }
}  // namespace cad
