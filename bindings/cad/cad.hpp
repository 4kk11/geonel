// cad.hpp - the commands of the CAD by name, for a program: the npm package (g.cad) and the command line (geonel cad).
// A command is its name, what it takes, and how that becomes the questions of geonel_app.cpp (operations and numbers) - the
// same questions that app/commands.js asks for the page. app/test.mjs holds the two against each other.
// Included after geonel_app.cpp, by geonel_cad.cpp alone.
//
// The arguments are one JSON object. Lengths in millimetres, angles in degrees, a point is [x, y, z]. A shape is its number.
// A face: {shape, face} or {shape, near}. An edge: {shape, edge} or {shape, near}. A place on a curve: {shape, near}.
#include "json.hpp"

#include <functional>
#include <initializer_list>

namespace cad {

struct Usage : std::runtime_error { using std::runtime_error::runtime_error; };  // a wrong argument: the caller's mistake, not an answer

// kinds: n a number, i a whole number, b yes or no, e one of some words, p a point, P points, S shapes, s one shape,
// C curves (shapes, or the points of a new one), c one curve (a shape, or points), f a face, F faces, E edges (or curves), t a place on a curve, T places,
// B the bytes of a file (handed to geonel_font, not part of the JSON), x a text
struct Param {
  const char* name; char kind; const char* from;  // from: where app/commands.js has it (app/test.mjs translates by it)
  double def = 0; const char* words = "";         // words of a choice: "name=value of app/commands.js|..."; def: which of them
  bool required = false;
};

struct Ref { int id = -1, k = -1; P3 p, n; double value = 0; bool valued = false, back = false, near = false; };  // k: face or edge (-1: a curve)
struct Line { std::vector<int> ids; std::vector<P3> pts; };  // a curve: ones that are there, or the points of a new one
struct Call { int op; std::vector<double> d; int temp; bool field = false, mesh = false; };  // field, mesh: numbers and triangles that the call gives beside its answer

inline void put(std::vector<double>& d, double v) { d.push_back(v); }
inline void put(std::vector<double>& d, int v) { d.push_back(v); }
inline void put(std::vector<double>& d, bool v) { d.push_back(v ? 1 : 0); }
inline void put(std::vector<double>& d, const P3& p) { d.push_back(p.x); d.push_back(p.y); d.push_back(p.z); }
inline void put(std::vector<double>& d, const std::vector<double>& v) { d.insert(d.end(), v.begin(), v.end()); }
inline void put(std::vector<double>& d, const std::vector<int>& v) { for (int x : v) d.push_back(x); }
inline void put(std::vector<double>& d, const std::vector<P3>& v) { for (const P3& p : v) put(d, p); }
template <class... T> std::vector<double> A(const T&... v) { std::vector<double> d; (put(d, v), ...); return d; }

struct Ctx;
struct Command {
  const char* name;  // as in Rhino and app/commands.js
  const char* help;
  std::vector<Param> params;
  std::function<void(Ctx&)> build;
  std::function<Json(Ctx&, const std::vector<Json>&)> values = {};  // of a command that answers in numbers: from what the engine told
};
inline std::vector<Command>& table();

// ---- what an argument may look like
inline bool isPoint(const Json& j) { return j.type == Json::Arr && j.a.size() == 3 && j.a[0].type == Json::Num && j.a[1].type == Json::Num && j.a[2].type == Json::Num && std::isfinite(j.a[0].n + j.a[1].n + j.a[2].n); }
inline P3 toPoint(const Json& j, const std::string& what) { if (!isPoint(j)) throw Usage(what + ": a point [x, y, z] is expected"); return {j.a[0].n, j.a[1].n, j.a[2].n}; }
inline std::vector<P3> toPoints(const Json& j, const std::string& what) { if (j.type != Json::Arr) throw Usage(what + ": points are expected"); std::vector<P3> r; for (const Json& q : j.a) r.push_back(toPoint(q, what)); return r; }
inline int toShape(const Json& j, const std::string& what) { if (j.type != Json::Num || j.n != std::floor(j.n) || j.n < 0 || j.n > 2e9 || !g_items.count((int)j.n)) throw Usage(what + ": a shape that is there is expected"); return (int)j.n; }

struct Ctx {
  const Command& cmd; const Json& args; std::vector<Call> calls;
  std::map<int, std::pair<int, int>> beside;  // a curve that stands for an edge (900 + k): of which shape, which edge
  // a curve: a shape that is one, or an edge of a solid or a sheet, {shape, edge} - then a helper is made of it, and what is
  // made of it may run on into the face beside (met)
  int curveOf(const Json& j, const std::string& what) {
    if (j.type != Json::Obj) return toShape(j, what);
    const Ref e = edge(j, what); if (e.k < 0) return e.id;
    for (const auto& b : beside) if (b.second.first == e.id && b.second.second == e.k) return b.first;
    const int k = 10 + (int)beside.size(); if (k > 89) throw Usage(what + ": too many edges"); calls.push_back({32, {(double)e.id, 1, (double)e.k}, k}); beside[900 + k] = {e.id, e.k}; return 900 + k; }
  std::vector<int> curvesOf(const Json& j, const std::string& what) { std::vector<int> r; if (j.type != Json::Arr) r.push_back(curveOf(j, what)); else for (const Json& q : j.a) r.push_back(curveOf(q, what)); return r; }
  // the surface made last made to run on into the faces beside the edges that `of` were: k 1 without a corner, 2 with the same bend; free: its other sides may move
  void met(int k, const std::vector<int>& of, bool free) {
    std::vector<double> l; for (int id : of) { const auto i = beside.find(id); if (i != beside.end()) { l.push_back(i->second.first); l.push_back(i->second.second); } }
    if (!k || l.empty() || calls.empty()) return; calls.back().temp = 99; std::vector<double> d{(double)k, free ? 1.0 : 0.0, 999, (double)(l.size() / 2)}; d.insert(d.end(), l.begin(), l.end()); calls.push_back({230, std::move(d), -1}); }
  const Param& param(const char* name) const { for (const Param& p : cmd.params) if (std::string(p.name) == name) return p; throw Error("internal", std::string("no argument ") + name); }
  bool has(const char* name) const { param(name); const Json* j = args.find(name); return j && j->type != Json::Null; }
  const Json& arg(const char* name) const { if (!has(name)) throw Usage(std::string(name) + " is needed"); return args.at(name); }
  double num(const char* name) const { if (!has(name)) return param(name).def; const Json& j = args.at(name); if (j.type != Json::Num || !std::isfinite(j.n)) throw Usage(std::string(name) + ": a number is expected"); return j.n; }
  int whole(const char* name) const { const double v = num(name); if (v != std::floor(v) || std::fabs(v) > 1e9) throw Usage(std::string(name) + ": a whole number is expected"); return (int)v; }
  bool flag(const char* name) const { if (!has(name)) return param(name).def != 0; const Json& j = args.at(name); if (j.type != Json::Bool) throw Usage(std::string(name) + ": true or false is expected"); return j.b; }
  static std::vector<std::string> words(const Param& p) { std::vector<std::string> r; const std::string s = p.words; for (size_t i = 0; i <= s.size(); ) { const size_t j = std::min(s.find('|', i), s.size()); const std::string w = s.substr(i, j - i); r.push_back(w.substr(0, w.find('='))); i = j + 1; } return r; }
  int choice(const char* name) const { const Param& p = param(name); if (!has(name)) return (int)p.def; const Json& j = args.at(name); const auto w = words(p); for (size_t i = 0; i < w.size(); ++i) if (j.type == Json::Str && j.s == w[i]) return (int)i; std::string all; for (const auto& x : w) all += (all.empty() ? "" : ", ") + x; throw Usage(std::string(name) + ": one of " + all + " is expected"); }
  P3 point(const char* name) const { if (!has(name)) { if (param(name).required) throw Usage(std::string(name) + " is needed"); return {}; } return toPoint(args.at(name), name); }
  std::vector<P3> points(const char* name) const { return toPoints(arg(name), name); }
  std::vector<int> shapes(const char* name) { if (!has(name)) { if (param(name).required) throw Usage(std::string(name) + " is needed"); return {}; } std::vector<int> r = curvesOf(args.at(name), name); if (r.empty() && param(name).required) throw Usage(std::string(name) + ": at least one shape is needed"); return r; }
  int shape(const char* name) { return curveOf(arg(name), name); }
  Line line(const char* name) {
    Line l; if (!has(name)) { if (param(name).required) throw Usage(std::string(name) + " is needed"); return l; }
    const Json& j = args.at(name); if (j.type == Json::Arr && !j.a.empty() && j.a[0].type == Json::Arr) l.pts = toPoints(j, name); else l.ids = curvesOf(j, name);
    if (l.ids.empty() && l.pts.empty()) throw Usage(std::string(name) + ": a curve or points are needed"); return l; }

  // a face, an edge, a place
  Ref face(const Json& j, const std::string& what) const {
    if (j.type != Json::Obj) throw Usage(what + ": {shape, face} or {shape, near} is expected");
    Ref r; r.id = toShape(j.at("shape"), what); const Item& a = g_items[r.id]; const bool near = j.find("near"), by = j.find("face"); if (!near && !by) throw Usage(what + ": face or near is needed");
    const P3 q = near ? toPoint(j.at("near"), what) : P3{};
    if (a.wire || a.dot || a.poly) { r.k = 0; r.p = q; r.n = {0, 0, 1}; return r; }  // (the engine says what is wrong with it)
    if (by) { const Json& f = j.at("face"); if (f.type != Json::Num || f.n != std::floor(f.n) || f.n < 0 || f.n >= (double)a.s.f.size()) throw Usage(what + ": no such face"); r.k = (int)f.n; }
    else { double best = 1e300; for (int g = 0; g < (int)a.s.f.size(); ++g) { const double d = farFrom(faceSheet(a.s, g), q); if (d < best) { best = d; r.k = g; } } if (r.k < 0) throw Usage(what + ": no face there"); }
    const Face& F = a.s.f[(size_t)r.k]; P3 e[5];
    if (near) r.p = q;  // (as a place pressed on the page)
    else { UV u; const Solid one = faceSheet(a.s, r.k); if (!faceDomain(one, 0).inside(u, r.p)) r.p = ftidy::along(one.e.at(0), 0.47); }
    const UV u = F.s.nearest(r.p); F.s.eval(u.u, u.v, e); r.n = unit(cross(e[0], e[1])) * (F.flip ? -1 : 1); if (j.find("normal")) r.n = toPoint(j.at("normal"), what);  // (of an open sheet: which side is out, where its own is not meant)
    return r; }
  Ref face(const char* name) const { return face(arg(name), name); }
  Ref edge(const Json& j, const std::string& what) const {
    if (j.type == Json::Num) { Ref r; r.id = toShape(j, what); return r; }  // (a curve)
    if (j.type != Json::Obj) throw Usage(what + ": {shape, edge} or {shape, near} is expected");
    Ref r; r.id = toShape(j.at("shape"), what); const Item& a = g_items[r.id];
    if (j.find("near")) { r.p = toPoint(j.at("near"), what); r.near = true; }
    if (a.wire || a.dot || a.poly) r.k = -1;
    else if (j.find("edge")) { const Json& e = j.at("edge"); if (e.type != Json::Num || e.n != std::floor(e.n) || e.n < 0 || e.n >= (double)a.s.e.size()) throw Usage(what + ": no such edge"); r.k = (int)e.n; }
    else { if (!r.near) throw Usage(what + ": edge or near is needed"); double best = 1e300; for (size_t i = 0; i < a.s.e.size(); ++i) { double d; closestOnCurve(a.s.e[i].c, a.s.e[i].t0, a.s.e[i].t1, r.p, &d); if (d < best) { best = d; r.k = (int)i; } } }
    if (j.find("radius")) { const Json& v = j.at("radius"); if (v.type != Json::Num || !(v.n > 0)) throw Usage(what + ": radius has to be positive"); r.value = v.n; r.valued = true; }
    return r; }
  // a place on a curve (or on an edge): {shape, near}, with edge (its number) where the shape is not a curve
  Ref place(const Json& j, const std::string& what) const {
    if (j.type != Json::Obj) throw Usage(what + ": {shape, near} is expected"); Ref q; q.id = toShape(j.at("shape"), what); q.p = toPoint(j.at("near"), what); q.near = true;
    const Item& a = g_items[q.id]; if (j.find("edge")) { const Json& e = j.at("edge"); if (e.type != Json::Num || e.n != std::floor(e.n) || e.n < -1 || e.n > 1e9) throw Usage(what + ": no such edge"); q.k = (int)e.n; }
    else if (!a.wire && !a.dot && !a.poly && !a.s.e.empty()) q.k = edge(j, what).k;
    if (j.find("value")) { const Json& v = j.at("value"); if (v.type != Json::Num) throw Usage(what + ": value has to be a number"); q.value = v.n; q.valued = true; }
    q.back = j.at("reverse").type == Json::Bool && j.at("reverse").b; return q; }
  Ref place(const char* name) const { return place(arg(name), name); }
  std::vector<Json> list(const char* name) const { const Json& j = arg(name); if (j.type != Json::Arr) return {j}; if (j.a.empty()) throw Usage(std::string(name) + ": nothing is given"); return j.a; }
  std::vector<Ref> faces(const char* name) const { std::vector<Ref> r; for (const Json& j : list(name)) r.push_back(face(j, name)); return r; }
  std::vector<Ref> edges(const char* name) const { std::vector<Ref> r; for (const Json& j : list(name)) r.push_back(edge(j, name)); return r; }
  std::vector<Ref> places(const char* name) const { std::vector<Ref> r; if (!has(name)) return r; for (const Json& j : list(name)) r.push_back(place(j, name)); return r; }

  Box box(const std::vector<int>& ids) const { Box b; for (int id : ids) { const Box q = seen(g_items[id]); b.add(q.lo); b.add(q.hi); } return b; }
  bool wire(int id) const { return beside.count(id) || g_items[id].wire; }
  // a place on a face or on a curve: {shape, near, face?}; k: the face (-1: a curve)
  Ref part(const Json& j, const std::string& what) const {
    if (j.type != Json::Obj) throw Usage(what + ": {shape, near} is expected"); Ref q; q.id = toShape(j.at("shape"), what); const Item& a = g_items[q.id];
    if (a.wire || a.dot || a.poly) { q.p = toPoint(j.at("near"), what); q.k = -1; return q; }
    if (!j.find("near")) return face(j, what); const Ref f = face(j, what); q.p = f.p; q.n = f.n; q.k = f.k; return q; }
  Ref part(const char* name) const { return part(arg(name), name); }
  void call(int op, std::vector<double> d) { calls.push_back({op, std::move(d), -1}); }
  int temp(int k, int op, std::vector<double> d) { calls.push_back({op, std::move(d), k}); return 900 + k; }
  void asked(int op, std::vector<double> d, bool mesh = false) { calls.push_back({op, std::move(d), -1, true, mesh}); }
  // a question that only tells and makes nothing, asked at once: what the next calls are made of
  Json ask(int op, const std::vector<double>& d) { const int good = geonel_run(op, 899, d.data(), (int)d.size()); Json t; if (!Json::parse(std::string(geonel_json(), geonel_json_size()), t)) throw Error("internal", "the engine told what cannot be read"); if (!good) throw Error(t.at("kind").s, t.at("why").s); return t; }
};

// ---- the run: as app/kernel.js answers a question, all or nothing
inline int& following() { static int next = 10000; return next; }  // the number of the next thing (900 - 9999: helpers)

inline std::string told() { return std::string(geonel_json(), geonel_json_size()); }

inline Json no(const std::string& kind, const std::string& why) { Json r = Json::object(); r.set("ok", false); r.set("kind", kind); r.set("why", why); return r; }

inline const Command* find(const std::string& name) {
  auto low = [](std::string s) { for (char& c : s) if (c >= 'A' && c <= 'Z') c = (char)(c + 32); return s; };
  const std::string n = low(name); for (const Command& c : table()) if (low(c.name) == n) return &c; return nullptr; }

inline void checkNames(const Command& c, const Json& args) {
  if (args.type != Json::Obj) throw Usage("the arguments are an object");
  for (const auto& kv : args.o) { bool known = false; for (const Param& p : c.params) known = known || kv.first == p.name; if (!known) throw Usage(std::string(c.name) + " has no argument '" + kv.first + "'"); } }

// plan: only the questions that would be asked (for the tests)
inline Json run(const std::string& name, const std::string& text, bool plan = false) {
  Json args; if (!Json::parse(text.empty() ? "{}" : text, args)) return no("argument", "the arguments are no JSON");
  const Command* c = find(name); if (!c) return no("argument", "no command '" + name + "'");
  std::vector<int> made, helpers;
  auto undo = [&] { for (int i : made) geonel_drop(i); };
  auto forget = [&] { for (int i : helpers) geonel_drop(i); };
  try {
    checkNames(*c, args);
    Ctx x{*c, args, {}, {}}; c->build(x);
    if (plan) { Json r = Json::object(); r.set("ok", true); Json l = Json::array(); for (const Call& q : x.calls) { Json o = Json::object(); o.set("op", q.op); if (q.temp >= 0) o.set("temp", q.temp); Json d = Json::array(); for (double v : q.d) d.push(v); o.set("args", std::move(d)); l.push(std::move(o)); } r.set("calls", std::move(l)); return r; }
    std::vector<Json> answers;
    for (const Call& q : x.calls) {
      const int out = q.temp >= 0 ? 900 + q.temp : following() + (int)made.size();
      const int good = geonel_run(q.op, out, q.d.data(), (int)q.d.size());
      Json t; if (!Json::parse(told(), t)) { forget(); undo(); return no("internal", "the engine told what cannot be read"); }
      if (!good) { forget(); undo(); return no(t.at("kind").s, t.at("why").s); }
      std::vector<int>& into = q.temp >= 0 ? helpers : made; into.insert(into.end(), g_made.begin(), g_made.end());
      if (q.temp < 0) { Json rest = Json::object(); for (auto& kv : t.o) if (kv.first != "ok" && kv.first != "ms" && kv.first != "made") rest.o.push_back(kv);
        const auto list = [](const auto& v) { Json l = Json::array(); for (auto n : v) l.push((double)n); return l; };
        if (q.field) rest.set("field", list(g_f));
        if (q.mesh) { Json m = Json::object(); m.set("positions", list(g_p)); m.set("triangles", list(g_t)); rest.set("mesh", std::move(m)); }
        answers.push_back(std::move(rest)); } }
    Json r = Json::object(); r.set("ok", true); Json list = Json::array();
    for (int id : made) { noHelpers(g_items[id].tag, id, 10000); Json m; const std::string s = ::made(id); if (!Json::parse(s, m)) m = Json::object(), m.set("id", id); list.push(std::move(m)); following() = std::max(following(), id + 1); }
    r.set("made", std::move(list));
    if (c->values) r.set("values", c->values(x, answers));
    else {  // what else the engine tells of what it made (what was cut that nobody asked for, how thin a wall is): for the reader, not fixed
      Json l = Json::array(); bool any = false; for (const Json& a : answers) { Json n = Json::object(); for (const auto& kv : a.o) if (kv.first != "hair" && kv.first != "points" && kv.first != "field" && kv.first != "mesh") n.o.push_back(kv); any = any || !n.o.empty(); l.push(std::move(n)); } if (any) r.set("notes", std::move(l)); }
    forget(); return r;
  } catch (const Usage& e) { forget(); undo(); return no("argument", e.what()); }
  catch (const Error& e) { forget(); undo(); return no(e.kind, e.what()); }
  catch (const std::bad_alloc&) { forget(); undo(); return no("memory", "out of memory"); }
  catch (const std::exception& e) { forget(); undo(); return no("internal", e.what()); }
}

// what there is: for the types of the npm package and for the help of the command
inline Json schema() {
  Json all = Json::array();
  for (const Command& c : table()) {
    Json o = Json::object(); o.set("name", c.name); o.set("help", c.help); o.set("values", (bool)c.values); Json ps = Json::array();
    for (const Param& p : c.params) { Json q = Json::object(); q.set("name", p.name); q.set("kind", std::string(1, p.kind)); q.set("from", p.from); q.set("required", p.required);
      if (p.kind == 'n' || p.kind == 'i') q.set("default", p.def); if (p.kind == 'b') q.set("default", p.def != 0);
      if (p.kind == 'e') { Json w = Json::array(), v = Json::array(); const std::string s = p.words; for (size_t i = 0; i <= s.size(); ) { const size_t j = std::min(s.find('|', i), s.size()); const std::string one = s.substr(i, j - i); const size_t eq = one.find('='); w.push(one.substr(0, eq)); v.push(eq == std::string::npos ? one : one.substr(eq + 1)); i = j + 1; } q.set("default", w.a[(size_t)p.def].s); q.set("words", std::move(w)); q.set("cad", std::move(v)); }
      ps.push(std::move(q)); }
    o.set("params", std::move(ps)); all.push(std::move(o)); }
  return all; }
}  // namespace cad
