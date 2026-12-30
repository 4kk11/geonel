// commands_shapes.hpp - curves and surfaces made anew and taken by their points, knots and degrees, surfaces from curves,
// meshes (part of commands.hpp).
namespace cad {
// knots, degree and control points of a curve or a face (Rework of include/geonel/rework.hpp)
struct Rework { int f = -1; P3 p{}; int way = 3, du = 3, dv = 3, nu = 10, nv = 10; bool loose = false, smooth = true; double tol = 0, a = 0, b = 0; std::vector<double> other = {}; };
inline void rework(Ctx& c, int what, int id, const Rework& r = {}) { c.call(148, A(what, id, r.f, r.way, r.p, r.du, r.dv, r.nu, r.nv, r.loose, r.smooth, r.tol, r.a, r.b, r.other)); }
inline Json pointsOf(const std::vector<Json>& told) { Json all = Json::array(); for (const Json& t : told) { const Json& p = t.at("points").at("p"); Json l = Json::array(); for (size_t i = 0; i + 2 < p.a.size(); i += 3) l.push(triple(p, i)); all.push(std::move(l)); } Json v = Json::object(); v.set("points", std::move(all)); return v; }
inline Param Whole(const char* name, const char* from) { return {name, 'I', from}; }
inline std::vector<int> wholes(Ctx& c, const char* name) { std::vector<int> r; if (!c.has(name)) return r; for (const Json& j : c.list(name)) { if (j.type != Json::Num || j.n != std::floor(j.n) || j.n < 0 || j.n > 1e6) throw Usage(std::string(name) + ": whole numbers are expected"); r.push_back((int)j.n); } return r; }
#define WAYUV "both=3|u=1|v=2"

inline void pointCommands(std::vector<Command>& l) {
  l.push_back({"Fair", "The bending of curves evened out", {Of("curves", 'S', "c"), Num("tolerance", 0.1, "v:tol"), One("keepAtEnds", "position=0|direction=1|curvature=2", 1, "v:ends")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(220, A(4, id, c.num("tolerance"), c.choice("keepAtEnds"))); }});
  l.push_back({"ReducePolyline", "Corners of polylines taken away", {Of("curves", 'S', "c"), Num("tolerance", 0.1, "v:tol")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(220, A(5, id, c.num("tolerance"))); }});
  l.push_back({"CrvSeam", "A closed curve begins at another place; with `auto`, several are lined up", {Of("curves", 'S', "c", false), Of("at", 't', "seam", false), Yes("auto", false, "v:auto"), Yes("reverse", false, "v:back")}, [](Ctx& c) {
    if (c.flag("auto")) { const auto a = c.shapes("curves"); c.call(276, A(c.flag("reverse"), 0, (int)a.size(), a)); } else { const Ref p = c.place("at"); c.call(276, A(c.flag("reverse"), 1, p.p, 1, p.id)); } }});
  l.push_back({"MatchCrvDir", "The second curve runs as the first does", {Of("curves", 'S', "c")}, [](Ctx& c) { const auto a = c.shapes("curves"); if (a.size() != 2) throw Usage("curves: two curves are expected"); c.call(220, A(7, a[1], a[0])); }});
  l.push_back({"ModifyRadius", "Circles and arcs with another size", {Of("curves", 'S', "c"), Num("value", 5, "v:r"), One("valueIs", "radius=0|diameter=1|circumference=2|area=3", 0, "v:by")}, [](Ctx& c) {
    const double v = c.num("value"), pi = 3.141592653589793; const int by = c.choice("valueIs"); const double r = by == 0 ? v : by == 1 ? v / 2 : by == 2 ? v / (2 * pi) : std::sqrt(v / pi); for (int id : c.shapes("curves")) c.call(220, A(8, id, r)); }});
  l.push_back({"EditPtOn", "The points that curves go through", {Of("curves", 'S', "a")}, [](Ctx& c) { for (int id : c.shapes("curves")) c.call(221, A(7, id)); }, [](Ctx&, const std::vector<Json>& t) { return pointsOf(t); }});
  l.push_back({"InsertEditPoint", "A point put into a curve to take it by", {Of("at", 't', "spot0")}, [](Ctx& c) { const Ref p = c.place("at"); c.call(221, A(1, p.id, p.p)); }});
  l.push_back({"InsertKink", "Places where a curve or a face may bend", {Of("at", 'T', "kinks", false), Of("face", 'a', "kinkface", false), One("way", WAYUV, 0, "v:way")}, [](Ctx& c) {
    if (c.has("face")) { const Ref f = c.part("face"); Rework r; r.f = f.k; r.p = f.p; r.way = c.choice("way") == 0 ? 3 : c.choice("way"); r.loose = true; rework(c, 0, f.id, r); return; }
    const auto p = c.places("at"); if (p.empty()) throw Usage("at or face is needed"); for (int id : ids(p)) { const auto mine = of(p, id); auto d = A(9, id, (int)mine.size()); for (const Ref& q : mine) put(d, q.p); c.call(221, d); } }});
  l.push_back({"InsertLineIntoCrv", "A part of a curve made straight", {Of("from", 't', "spot0"), At("to", "spot1", true), Yes("longerSide", false, "v:other")}, [](Ctx& c) { const Ref p = c.place("from"); c.call(221, A(3, p.id, p.p, c.point("to"), c.flag("longerSide"))); }});
  const auto by = [](Ctx& c) { return c.point("to") - c.point("from"); };
  l.push_back({"MoveCrv", "A segment of joined curves moved", {Of("at", 't', "spot0"), At("from", "pts:0"), At("to", "pts:1", true), Yes("nearEndOnly", false, "v:end")}, [=](Ctx& c) { const Ref p = c.place("at"); c.call(221, A(4, p.id, p.p, by(c), c.flag("nearEndOnly"))); }});
  l.push_back({"SoftEditCrv", "A curve pulled softly at a place", {Of("at", 't', "spot0"), At("from", "pts:0"), At("to", "pts:1", true), Num("affected", 10, "v:r"), Yes("fixEnds", true, "v:fix")}, [=](Ctx& c) { const Ref p = c.place("at"); c.call(221, A(5, p.id, p.p, by(c), c.num("affected"), c.flag("fixEnds"))); }});
  l.push_back({"FixedLengthCrvEdit", "A curve moved at a place, keeping its length", {Of("at", 't', "spot0"), At("to", "pts:1", true)}, [](Ctx& c) { const Ref p = c.place("at"); c.call(221, A(6, p.id, p.p, c.point("to"))); }});
  l.push_back({"HandleCurve", "A curve through points with handles", {Pts("points", "anchors"), Of("handles", 'P', "handles", false), Yes("kink", false, "v:kink"), Whole("kinkAt", "turns"), Yes("closed", false, "v:closed")}, [](Ctx& c) {
    const auto p = c.points("points"); const auto h = c.has("handles") ? c.points("handles") : p; if (h.size() != p.size()) throw Usage("handles: one for each point is expected"); const auto k = wholes(c, "kinkAt"); const bool closed = c.flag("closed");
    auto d = A((int)p.size(), p, h); for (size_t i = 0; i < p.size(); ++i) put(d, (c.flag("kink") || std::find(k.begin(), k.end(), (int)i) != k.end()) && (i || closed)); put(d, closed); c.call(222, d); }});
  l.push_back({"RefitTrim", "A trimmed edge made a natural side of its surface", {Of("edges", 'E', "edges"), Num("tolerance", 0.01, "v:tol"), Int("degreeToward", 0, "v:ds"), Int("degreeAlong", 0, "v:dt")}, [](Ctx& c) {
    const auto e = c.edges("edges"); for (int id : ids(e)) c.call(226, A(id, 0, of(e, id)[0].k, c.num("tolerance"), c.whole("degreeToward"), c.whole("degreeAlong"))); }});
  l.push_back({"SplitRefitSurface", "A face cut along a curve, both parts laid down anew", {Of("face", 'f', "face"), Of("curve", 'c', "path"), One("putOnBy", "vertical=0|nearest=1", 0, "v:way"), Num("tolerance", 0.01, "v:tol"), Int("degreeToward", 0, "v:ds"), Int("degreeAlong", 0, "v:dt"), Yes("smooth", false, "v:smooth")}, [](Ctx& c) {
    const Ref f = c.face("face"); c.call(226, A(f.id, 1, P3{0, 0, c.choice("putOnBy") ? 0.0 : 1.0}, c.num("tolerance"), c.whole("degreeToward"), c.whole("degreeAlong"), rail(c.line("curve"), false, c.flag("smooth")))); }});
  l.push_back({"ExtractControlPolygon", "The control polygons of curves and surfaces", {Of("shapes", 'S', "a")}, [](Ctx& c) { pieces(c, "shapes", 227, {}); }});
  l.push_back({"Mesh", "Solids and sheets as meshes", {Of("shapes", 'S', "a"), Num("maxAngle", 12, "v:turn"), Num("maxDistance", 0, "v:sag"), Yes("quads", true, "v:quads")}, [](Ctx& c) { pieces(c, "shapes", 228, A(c.num("maxDistance"), c.num("maxAngle") * RAD, c.flag("quads"))); }});
  l.push_back({"MeshToNURB", "Meshes as surfaces", {Of("shapes", 'S', "a"), Yes("merge", true, "v:merge")}, [](Ctx& c) { pieces(c, "shapes", 229, A(c.flag("merge"))); }});
}

inline void knotCommands(std::vector<Command>& l) {
  const auto there = [](Ctx& c, int what) { const Ref p = c.part("at"); Rework r; r.f = p.k; r.p = p.p; const int w = c.choice("way"); r.way = w == 0 ? 3 : w; rework(c, what, p.id, r); };
  l.push_back({"InsertKnot", "Knots put into a curve or a face", {Of("at", 'a', "part0"), One("way", WAYUV, 0, "v:way"), Yes("symmetric", false, "v:sym"), Yes("midSpans", false, "v:mid")}, [=](Ctx& c) {
    const Ref p = c.part("at"); const int w = c.choice("way") == 0 ? 3 : c.choice("way");
    if (c.flag("midSpans")) { Rework r; r.f = p.k; r.way = w; rework(c, 1, p.id, r); } else if (c.flag("symmetric")) c.call(283, A(1, p.id, p.k, w, p.p)); else there(c, 0); }});
  l.push_back({"RemoveKnot", "A knot taken out", {Of("at", 'a', "part0"), One("way", WAYUV, 0, "v:way")}, [=](Ctx& c) { there(c, 2); }});
  l.push_back({"InsertControlPoint", "A control point put in", {Of("at", 'a', "part0"), One("way", WAYUV, 0, "v:way")}, [=](Ctx& c) { there(c, 4); }});
  l.push_back({"RemoveControlPoint", "A control point taken out", {Of("at", 'a', "part0"), One("way", WAYUV, 0, "v:way")}, [=](Ctx& c) { there(c, 5); }});
  l.push_back({"SrfSeam", "The seam of a closed surface or curve moved", {Of("at", 'a', "part0"), One("way", WAYUV, 0, "v:way")}, [=](Ctx& c) { there(c, 10); }});
  const auto each = [](Ctx& c, int what, const Rework& r) { for (int id : c.shapes("shapes")) rework(c, what, id, r); };
  l.push_back({"RemoveMultiKnot", "Multiple knots taken out", {Of("shapes", 'S', "a")}, [=](Ctx& c) { each(c, 3, {}); }});
  l.push_back({"ChangeDegree", "Curves and surfaces of another degree", {Of("shapes", 'S', "a"), Int("degree", 3, "v:du"), Int("degreeV", 3, "v:dv"), Yes("easierToDeform", false, "v:loose")}, [=](Ctx& c) { Rework r; r.du = c.whole("degree"); r.dv = c.whole("degreeV"); r.loose = c.flag("easierToDeform"); each(c, 6, r); }});
  l.push_back({"MakeUniform", "Knots made uniform", {Of("shapes", 'S', "a")}, [=](Ctx& c) { each(c, 7, {}); }});
  l.push_back({"MakeUniformUV", "The knots of one direction made uniform", {Of("shapes", 'S', "a"), One("direction", "u=1|v=2|both=3", 0, "v:way")}, [=](Ctx& c) { Rework r; r.way = c.choice("direction") + 1; each(c, 7, r); }});
  l.push_back({"MakePeriodic", "Made periodic", {Of("shapes", 'S', "a"), Yes("smooth", true, "v:smooth")}, [=](Ctx& c) { Rework r; r.smooth = c.flag("smooth"); each(c, 8, r); }});
  l.push_back({"MakeNonPeriodic", "Made not periodic", {Of("shapes", 'S', "a")}, [=](Ctx& c) { each(c, 9, {}); }});
  l.push_back({"Reparameterize", "The range of the parameters set", {Of("shapes", 'S', "a"), Yes("auto", true, "v:auto"), Num("start", 0, "v:a"), Num("end", 1, "v:b"), Yes("sameForV", true, "v:same"), Num("startV", 0, "v:a2"), Num("endV", 1, "v:b2")}, [=](Ctx& c) {
    Rework r; if (!c.flag("auto")) { r.a = c.num("start"); r.b = c.num("end"); if (!c.flag("sameForV")) r.other = A(c.num("startV"), c.num("endV")); } each(c, 11, r); }});
  l.push_back({"Rebuild", "Curves and surfaces made anew with a number of points", {Of("shapes", 'S', "a"), Int("points", 10, "v:nu"), Int("pointsV", 10, "v:nv"), Int("degree", 3, "v:du"), Int("degreeV", 3, "v:dv"), Yes("keepEndTangents", false, "v:ends")}, [](Ctx& c) {
    Rework r; r.nu = c.whole("points"); r.nv = c.whole("pointsV"); r.du = c.whole("degree"); r.dv = c.whole("degreeV");
    for (int id : c.shapes("shapes")) { if (c.flag("keepEndTangents") && c.wire(id)) c.call(283, A(3, id, r.du, r.nu)); else rework(c, 12, id, r); } }});
  l.push_back({"RebuildUV", "One direction of a surface made anew", {Of("shapes", 'S', "a"), One("direction", "u=1|v=2", 0, "v:way"), Int("points", 10, "v:n"), Int("degree", 3, "v:d")}, [=](Ctx& c) { Rework r; r.way = c.choice("direction") + 1; r.nu = r.nv = c.whole("points"); r.du = r.dv = c.whole("degree"); each(c, 12, r); }});
  l.push_back({"FitSrf", "Fewer points within a tolerance", {Of("shapes", 'S', "a"), Num("tolerance", 0.05, "v:tol")}, [=](Ctx& c) { Rework r; r.tol = c.num("tolerance"); each(c, 13, r); }});
  l.push_back({"ConvertToBeziers", "Cut into Bezier pieces", {Of("shapes", 'S', "a")}, [](Ctx& c) { for (int id : c.shapes("shapes")) c.call(149, A(0, id)); }});
  l.push_back({"ConvertToSingleSpans", "Cut at the knots", {Of("shapes", 'S', "a")}, [](Ctx& c) { for (int id : c.shapes("shapes")) c.call(149, A(1, id)); }});
  l.push_back({"DivideAlongCreases", "Cut where there are creases", {Of("shapes", 'S', "a"), Yes("atSmoothJoints", false, "v:joint")}, [](Ctx& c) { for (int id : c.shapes("shapes")) c.call(149, A(c.flag("atSmoothJoints") ? 3 : 2, id)); }});
}

#define NEXT "position=0|tangent=1|curvature=2"
inline void skinCommands(std::vector<Command>& l) {
  l.push_back({"SrfPt", "A surface from its corner points", {Pts("points", "pts")}, [](Ctx& c) { const auto p = c.points("points"); c.call(141, A((int)p.size(), p)); }});
  l.push_back({"DevLoft", "A surface between two curves that unrolls without stretching", {Of("curves", 'S', "c"), Yes("reverse", false, "v:flip"), Yes("creases", true, "v:fold"), Of("rulings", 'T', "rulings", false)}, [](Ctx& c) {
    const auto a = c.shapes("curves"); if (a.size() < 2) throw Usage("curves: two curves are expected"); const auto r = c.places("rulings"); const size_t n = 2 * (r.size() / 2); auto d = A(c.flag("reverse"), c.flag("creases"), a[0], a[1], (int)(n / 2)); for (size_t i = 0; i < n; ++i) put(d, r[i].p); c.call(275, d); }});
  const auto net = [](Ctx& c, int op) { const auto a = c.shapes("curves"); c.call(op, A((int)a.size(), a)); c.met(c.choice("continuity"), a, false); };
  l.push_back({"EdgeSrf", "A surface from two to four edge curves", {Of("curves", 'S', "c"), One("continuity", NEXT, 0, "v:met")}, [=](Ctx& c) { net(c, 142); }});
  l.push_back({"NetworkSrf", "A surface through a network of curves", {Of("curves", 'S', "c"), One("continuity", NEXT, 1, "v:met")}, [=](Ctx& c) { net(c, 144); }});
  const auto grid = [](Ctx& c, int kind) { const auto p = c.points("points"); c.call(143, A(kind, c.whole("perRow"), c.flag("closedLoft"), (int)p.size(), p)); };
  l.push_back({"SrfPtGrid", "A surface through a grid of points, row by row", {Pts("points", "pts"), Int("perRow", 4, "v:nv"), Yes("closedLoft", false, "v:round")}, [=](Ctx& c) { grid(c, 0); }});
  l.push_back({"SrfControlPtGrid", "A surface with a grid of control points, row by row", {Pts("points", "pts"), Int("perRow", 4, "v:nv"), Yes("closedLoft", false, "v:round")}, [=](Ctx& c) { grid(c, 1); }});
  l.push_back({"Patch", "A surface fitted to curves and points", {Of("curves", 'S', "c"), Int("spansU", 10, "v:su"), Int("spansV", 10, "v:sv"), Num("stiffness", 1, "v:stiff"), Num("spacing", 0, "v:gap"), Yes("trim", true, "v:trim"), Yes("innerTrims", false, "v:holes"), Yes("tangent", true, "v:met"), Of("startFace", 'f', "startface", false), Num("pull", 1, "v:pull"), Yes("keepStartEdges", false, "v:keep")}, [](Ctx& c) {
    const auto a = c.shapes("curves"); std::vector<double> b; if (c.flag("tangent")) for (int id : a) { const auto i = c.beside.find(id); if (i != c.beside.end()) { b.push_back(i->second.first); b.push_back(i->second.second); } }
    auto d = A(c.whole("spansU"), c.whole("spansV"), c.num("stiffness"), std::max(0.0, c.num("spacing")), c.flag("trim"), c.flag("trim") && c.flag("innerTrims"));
    if (c.has("startFace")) { const Ref f = c.face("startFace"); put(d, A(1, f.id, f.k, std::max(0.0, c.num("pull")), c.flag("keepStartEdges"))); } else put(d, 0);
    put(d, A((int)(b.size() / 2), b, (int)a.size(), a)); c.call(151, d); }});
  l.push_back({"Drape", "A surface let down over shapes", {Of("shapes", 'S', "a"), At("corner", "corner"), Num("width", 40, "v:w"), Num("depth", 40, "v:d"), Int("points", 30, "v:n")}, [](Ctx& c) {
    const auto a = c.shapes("shapes"); const P3 o = c.point("corner"); const double w = c.num("width"), d = c.num("depth"); const int n = c.whole("points"); const auto k = [&](double s) { return std::max(4.0, std::floor(n * s / std::max(w, d) + 0.5)); };
    c.call(152, A(o.x, o.y, w, d, k(w), k(d), (int)a.size(), a)); }});
  l.push_back({"Heightfield", "A surface whose heights are the brightness of a picture: {w, h, z: rows from the top, 0 to 1}", {Of("picture", 'G', "picture"), At("corner", "corner"), Num("width", 40, "v:w"), Num("depth", 40, "v:d"), Num("height", 5, "v:h"), Int("points", 40, "v:n"), Yes("throughPoints", false, "v:through")}, [](Ctx& c) {
    const Json& g = c.arg("picture"); const int pw = (int)g.at("w").n, ph = (int)g.at("h").n; const Json& z = g.at("z"); if (pw < 2 || ph < 2 || (double)pw * ph > 2e7 || z.a.size() != (size_t)pw * (size_t)ph) throw Usage("picture: {w, h, z} with w * h numbers is expected");
    const P3 o = c.point("corner"); const double w = c.num("width"), d = c.num("depth"), h = c.num("height"); const int n = c.whole("points"); const auto k = [&](int s) { return (int)std::max(4.0, std::floor((double)n * s / std::max(pw, ph) + 0.5)); }; const int nu = k(pw), nv = k(ph); if ((double)nu * nv > 1e6) throw Usage("points: too many");
    const auto at = [&](int i, int j) { return z.a[(size_t)j * (size_t)pw + (size_t)i].n; }; std::vector<double> q;
    for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { const double a = (double)i / (nu - 1) * (pw - 1), b = (1 - (double)j / (nv - 1)) * (ph - 1); const int i0 = (int)std::min(pw - 2.0, std::floor(a)), j0 = (int)std::min(ph - 2.0, std::floor(b)); const double s = a - i0, t = b - j0; q.push_back(h * ((1 - t) * ((1 - s) * at(i0, j0) + s * at(i0 + 1, j0)) + t * ((1 - s) * at(i0, j0 + 1) + s * at(i0 + 1, j0 + 1)))); }
    c.call(153, A(o, w, d, c.flag("throughPoints") ? 0 : 1, nu, (int)q.size(), q)); }});
  l.push_back({"MatchSrf", "An edge of a surface led to other edges; the first of `edges` is the one that moves", {Of("edges", 'E', "edges"), One("continuity", NEXT, 2, "v:k"), Yes("closestPoints", false, "v:near"), Yes("reverse", false, "v:flip"), One("keepAtOtherEnd", NEXT, 1, "v:far"), One("direction", "auto=0|keep=1|isocurves=2|perpendicular=3", 0, "v:way")}, [](Ctx& c) {
    const auto e = c.edges("edges"); if (e.size() < 2) throw Usage("edges: two or more are expected"); for (size_t i = 2; i < e.size(); ++i) if (e[i].id != e[1].id) throw Usage("edges: the others are of one shape");
    auto d = A(c.choice("continuity"), c.flag("closestPoints"), c.flag("reverse"), c.choice("keepAtOtherEnd"), c.choice("direction"), e[0].id, e[0].k, e[1].id, (int)e.size() - 1); for (size_t i = 1; i < e.size(); ++i) d.push_back(e[i].k); c.call(154, d); }});
  l.push_back({"BlendSrf", "A surface that joins two edges smoothly", {Of("edges", 'E', "edges"), One("continuity1", NEXT, 2, "v:ka"), One("continuity2", NEXT, 2, "v:kb"), Num("bulge1", 1, "v:ba"), Num("bulge2", 1, "v:bb"), Yes("reverse", false, "v:flip")}, [](Ctx& c) {
    const auto e = c.edges("edges"); if (e.size() < 2) throw Usage("edges: two or more are expected"); const int id = e[0].id; bool one = true; for (const Ref& q : e) one = one && q.id == id;
    std::vector<Ref> a, b; for (size_t i = 0; i < e.size(); ++i) (one ? i == 0 : e[i].id == id ? true : false) ? a.push_back(e[i]) : b.push_back(e[i]); if (b.empty()) throw Usage("edges: another edge is needed"); for (const Ref& q : b) if (q.id != b[0].id) throw Usage("edges: two shapes at most");
    auto d = A(c.choice("continuity1"), c.choice("continuity2"), c.num("bulge1"), c.num("bulge2"), c.flag("reverse"), id, (int)a.size()); for (const Ref& q : a) d.push_back(q.k); put(d, A(b[0].id, (int)b.size())); for (const Ref& q : b) d.push_back(q.k); c.call(155, d); }});
  l.push_back({"MergeSrf", "Two surfaces become one", {Of("shapes", 'S', "a"), Yes("smooth", true, "v:smooth"), Num("smoothing", 1, "v:k")}, [](Ctx& c) { const auto a = c.shapes("shapes"); if (a.size() != 2) throw Usage("shapes: two surfaces are expected"); c.call(156, A(c.flag("smooth") ? c.num("smoothing") : 0.0, a[0], a[1])); }});
  const auto two = [](Ctx& c, const char* name) { const auto a = c.shapes(name); if (a.size() != 2) throw Usage(std::string(name) + ": two are expected"); return a; };
  l.push_back({"TweenSurfaces", "Surfaces between two surfaces", {Of("shapes", 'S', "a"), Int("count", 1, "v:n")}, [=](Ctx& c) { const auto a = two(c, "shapes"); c.call(157, A(c.whole("count"), a)); }});
  l.push_back({"TweenCurves", "Curves between two curves", {Of("curves", 'S', "a"), Int("count", 1, "v:n"), One("method", "matchShape=0|points=1", 0, "v:how"), Int("spans", 10, "v:seg")}, [=](Ctx& c) { const auto a = two(c, "curves"); if (c.choice("method")) c.call(283, A(4, c.whole("count"), c.whole("spans"), a)); else c.call(157, A(c.whole("count"), a)); }});
  l.push_back({"EndBulge", "The bulge of the end of a curve or of an edge of a surface", {Of("edge", 'E', "edges"), Num("bulge", 1.5, "v:b"), Yes("vary", false, "v:vary"), Num("middle", 0, "v:m"), Num("end", 0.7, "v:z"), Yes("reverse", false, "v:back"), One("preserve", "tangent=1|curvature=2", 1, "v:keep")}, [](Ctx& c) {
    const Ref e = c.edges("edge")[0]; const double b = c.num("bulge"), z = c.num("end"); const int keep = c.choice("preserve") + 1;
    if (c.wire(e.id)) { if (!e.near) throw Usage("edge: near is needed to tell the end"); c.call(283, A(5, b, keep, e.id, e.p)); } else { auto d = A(286); d.clear(); if (c.flag("vary")) { const bool back = c.flag("reverse"); put(d, A(back ? z : b, back ? b : z, c.num("middle"))); } else put(d, A(b, b, 0)); put(d, A(keep, e.id, e.k)); c.call(286, d); } }});
  l.push_back({"SetSurfaceTangent", "The direction in which a surface leaves an edge", {Of("edge", 'E', "edges"), One("direction", "up=0|down=1|x=2|-x=3|y=4|-y=5", 0, "v:way")}, [](Ctx& c) {
    static const P3 D[] = {{0, 0, 1}, {0, 0, -1}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}}; const Ref e = c.edges("edge")[0]; c.call(158, A(1, D[c.choice("direction")], e.id, e.k)); }});
  const auto side = [](Ctx& c) { const P3 d = c.point("to") - c.point("from"); const double l = std::hypot(d.x, d.y); if (!(l > 0)) throw Error("input", "a direction is missing"); return P3{-d.y / l, d.x / l, 0}; };
  l.push_back({"Symmetry", "A smooth mirror image past an edge or the end of a curve", {Of("edge", 'E', "edges"), At("from", "pts:0", true), At("to", "pts:1", true), Yes("join", false, "v:one")}, [=](Ctx& c) {
    const Ref e = c.edges("edge")[0]; const P3 p = c.point("from"), n = side(c); if (c.wire(e.id)) { if (!e.near) throw Usage("edge: near is needed to tell the end"); c.call(283, A(6, p, n, c.flag("join"), e.id, e.p)); } else c.call(159, A(p, n, c.flag("join"), e.id, e.k)); }});
  l.push_back({"CSec", "Curves across profile curves, in upright planes through a line", {Of("curves", 'S', "c"), At("from", "pts:0", true), At("to", "pts:1", true), Yes("closed", false, "v:closed")}, [=](Ctx& c) { const auto a = c.shapes("curves"); c.call(150, A(1, c.point("from"), side(c), c.flag("closed"), (int)a.size(), a)); }});
  l.push_back({"Crv2View", "The curve that looks like one curve from above and like another from the side", {Of("curves", 'S', "c")}, [=](Ctx& c) { const auto a = two(c, "curves"); c.call(150, A(2, a)); }});
}

inline void shapeCommands(std::vector<Command>& l) { pointCommands(l); knotCommands(l); skinCommands(l); }
}  // namespace cad
