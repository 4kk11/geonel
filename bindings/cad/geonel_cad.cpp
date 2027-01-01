// geonel_cad.cpp - the CAD and its commands by name (cad.hpp, commands.hpp) as one unit. For WebAssembly: the functions of
// geonel_app.cpp and three of its own. For a program of this machine (the command line): cad::run().
//
//   geonel_cad(name, json)       runs a command; 1 or 0, the answer is at geonel_cad_json
//   geonel_cad_plan(name, json)  only what it would ask of geonel_run (for app/test.mjs)
//   geonel_cad_schema()          the commands and their arguments
#ifdef GEONEL_CAD_UNIT  // (beside bindings/js/geonel_wasm.cpp in one module)
#define geonel_json geonel_app_json
#define geonel_json_size geonel_app_json_size
#endif
#include "geonel_app.cpp"
#include "commands.hpp"

namespace {
// What geonel_app.cpp measured once it keeps (fvol::Memo g_measured), and from its making on everything is measured through
// it. In the module of the package the calls of geonel_wasm.cpp run beside it and have to answer as they do alone: there it
// is taken away, and put back for as long as a call of the CAD runs.
#ifdef GEONEL_CAD_UNIT
const bool g_apart = (fvol::Memo::now() = g_measured.outer, true);
#endif
struct Measured { fvol::Memo* const was = fvol::Memo::now(); Measured() { fvol::Memo::now() = &g_measured; } ~Measured() { fvol::Memo::now() = was; } };
std::string g_answer;
cad::Json triple3(const geonel::P3& p) { cad::Json l = cad::Json::array(); l.a.reserve(3); l.push(p.x); l.push(p.y); l.push(p.z); return l; }
// where a face comes from: the shapes it was made with, its number there (geonel_app_names.hpp)
cad::Json origins(const Names& l) { cad::Json r = cad::Json::array(); for (const From& q : l) { cad::Json o = cad::Json::object(); o.set("shape", q.shape); o.set("face", q.face); if (!q.off.empty()) { cad::Json b = cad::Json::array(); for (int k : q.off) b.push(k); o.set("offset", std::move(b)); } r.push(std::move(o)); } return r; }
// what was read or imported (in g_made), as the answer of a command tells what it made
int read(int ok) {
  cad::Json t; cad::Json::parse(cad::told(), t); if (!ok) { g_answer = cad::no(t.at("kind").s, t.at("why").s).dump(); return 0; }
  cad::Json r = cad::Json::object(), l = cad::Json::array(); r.set("ok", true); for (int id : g_made) { cad::Json m; cad::Json::parse(made(id), m); l.push(std::move(m)); cad::following() = std::max(cad::following(), id + 1); }
  r.set("made", std::move(l)); r.set("refused", t.at("refused")); r.set("why", t.at("why")); g_answer = r.dump(); return 1; }
template <class F> int told(int id, F f) {
  const auto it = g_items.find(id); if (it == g_items.end()) { g_answer = cad::no("input", "no such shape").dump(); return 0; }
  cad::Json r = cad::Json::object(); r.set("ok", true); const Measured m;
  try { f(it->second, r); } catch (const std::exception& e) { r = cad::no("internal", e.what()); }
  g_answer = r.dump(); return r.at("ok").b; }
}

extern "C" {
EMSCRIPTEN_KEEPALIVE const char* geonel_cad_json() { return g_answer.data(); }
EMSCRIPTEN_KEEPALIVE size_t geonel_cad_json_size() { return g_answer.size(); }
EMSCRIPTEN_KEEPALIVE int geonel_cad(const char* name, const char* text) { const Measured m; const cad::Json r = cad::run(name, text); g_answer = r.dump(); return r.at("ok").b; }
EMSCRIPTEN_KEEPALIVE int geonel_cad_plan(const char* name, const char* text) { const Measured m; const cad::Json r = cad::run(name, text, true); g_answer = r.dump(); return r.at("ok").b; }
// a file read: the things of a STEP file, or one mesh (0 STL, 1 OBJ)
EMSCRIPTEN_KEEPALIVE int geonel_cad_open(const char* p, size_t n) { const Measured m; return read(geonel_open(cad::following(), p, n)); }
EMSCRIPTEN_KEEPALIVE int geonel_cad_import(int what, const char* p, size_t n) { const Measured m; return read(geonel_import(cad::following(), what, p, n)); }
// of one shape: its box and area; its faces; its edges
EMSCRIPTEN_KEEPALIVE int geonel_cad_info(int id) { return told(id, [](const Item& a, cad::Json& r) { const Box b = seen(a); cad::Json l = triple3(b.lo); for (const cad::Json& v : triple3(b.hi).a) l.push(v); r.set("box", std::move(l)); r.set("area", a.poly ? lookedAt(a.m).area : a.wire || a.dot ? 0.0 : area(a.s)); }); }
EMSCRIPTEN_KEEPALIVE int geonel_cad_faces(int id) { return told(id, [id](const Item& a, cad::Json& r) {
  cad::Json l = cad::Json::array(); if (!a.wire && !a.dot && !a.poly) for (size_t k = 0; k < a.s.f.size(); ++k) {
    const cad::Json args = cad::Json::object(); cad::Command none{"", "", {}, {}}; cad::Ctx c{none, args, {}, {}}; cad::Json q = cad::Json::object(); q.set("shape", id); q.set("face", (int)k); const cad::Ref f = c.face(q, "face");
    cad::Json o = cad::Json::object(); o.set("face", (int)k); o.set("point", triple3(f.p)); o.set("normal", triple3(f.n)); o.set("area", area(faceSheet(a.s, (int)k))); o.set("from", origins(a.tag.names[k])); l.push(std::move(o)); }
  r.set("faces", std::move(l)); }); }
EMSCRIPTEN_KEEPALIVE int geonel_cad_edges(int id) { return told(id, [](const Item& a, cad::Json& r) {
  cad::Json l = cad::Json::array(); if (!a.wire && !a.dot && !a.poly) { l.a.reserve(a.s.e.size()); std::vector<EdgeInfo> info; if (!a.sheet) info = filletEdges(a.s); const auto beside = a.sheet ? ftidy::facesOf(a.s) : std::vector<std::array<int, 2>>();
    for (size_t i = 0; i < a.s.e.size(); ++i) { const Edge& e = a.s.e[i]; cad::Json o = cad::Json::object(); o.o.reserve(8); o.set("edge", (int)i);
      if (i < info.size()) { const EdgeInfo& k = info[i]; o.set("kind", k.kind == 1 ? "convex" : k.kind == -1 ? "concave" : k.kind == 0 ? "smooth" : k.kind == 2 ? "seam" : "mixed"); o.set("angle", k.angle / cad::RAD); } else o.set("kind", "open");
      o.set("length", wireLength({strandOf(e)})); o.set("begin", triple3(e.c.eval(e.t0))); o.set("middle", triple3(e.c.eval((e.t0 + e.t1) / 2))); o.set("end", triple3(e.c.eval(e.t1))); cad::Json two = cad::Json::array(); two.a.reserve(2); for (int f : i < info.size() ? std::array<int, 2>{info[i].f0, info[i].f1} : beside[i]) if (f >= 0) two.push(f); o.set("faces", std::move(two)); l.push(std::move(o)); } }
  r.set("edges", std::move(l)); }); }
EMSCRIPTEN_KEEPALIVE void geonel_cad_schema() { g_answer = cad::schema().dump(); }
EMSCRIPTEN_KEEPALIVE void geonel_cad_left_out() { cad::Json l = cad::Json::object(); for (const auto& q : cad::LEFT_OUT) l.set(q.first, q.second); g_answer = l.dump(); }
}
