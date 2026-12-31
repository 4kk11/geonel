// commands.hpp - the table of commands (cad.hpp). What each asks of geonel_app.cpp is what app/commands.js asks for the command of
// the same name; where the page takes places pressed with the mouse, the arguments say what is meant.
#include "cad.hpp"

namespace cad {
const double RAD = 3.141592653589793 / 180;

// ---- arguments, short
inline Param Num(const char* name, double def, const char* from) { return {name, 'n', from, def}; }
inline Param Int(const char* name, int def, const char* from) { return {name, 'i', from, (double)def}; }
inline Param Yes(const char* name, bool def, const char* from) { return {name, 'b', from, def ? 1.0 : 0.0}; }
inline Param One(const char* name, const char* words, int def, const char* from) { return {name, 'e', from, (double)def, words}; }
inline Param At(const char* name, const char* from, bool required = false) { return {name, 'p', from, 0, "", required}; }
inline Param Pts(const char* name, const char* from) { return {name, 'P', from, 0, "", true}; }
inline Param Of(const char* name, char kind, const char* from, bool required = true) { return {name, kind, from, 0, "", required}; }

// ---- numbers of the engine
inline std::vector<double> at(const P3& o) { return A(o, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0); }  // a frame upright at o
inline std::vector<double> linear(const std::vector<P3>& p, bool closed, bool smooth) { return A(smooth, closed, (int)p.size(), p); }  // a curve by its points
// a curve that is there, or a new one through the points
inline std::vector<double> rail(const Line& l, bool closed, bool smooth) { if (!l.ids.empty()) return A(6, l.ids[0]); return linear(l.pts, closed && l.pts.size() > 2, smooth); }
// the curves to work on: those that are there, or one made of the points
inline std::vector<int> curves(Ctx& c, const Line& l, bool closed, bool smooth) { if (!l.ids.empty()) return l.ids; return {c.temp(0, 30, linear(l.pts, closed && l.pts.size() > 2, smooth))}; }
inline double flat(const P3& a, const P3& b) { return std::hypot(b.x - a.x, b.y - a.y); }
inline std::vector<double> towards(const P3& o, const P3& q) { const P3 d = q - o; const double l = std::hypot(d.x, d.y); if (!(l > 0)) throw Error("input", "a direction is missing"); return A(o, 0.0, 0.0, 1.0, d.x / l, d.y / l, 0.0); }
inline std::vector<int> ids(const std::vector<Ref>& l) { std::vector<int> r; for (const Ref& q : l) if (std::find(r.begin(), r.end(), q.id) == r.end()) r.push_back(q.id); return r; }
inline std::vector<Ref> of(const std::vector<Ref>& l, int id) { std::vector<Ref> r; for (const Ref& q : l) if (q.id == id) r.push_back(q); return r; }
inline P3 axisOf(int k) { return k == 0 ? P3{1, 0, 0} : k == 1 ? P3{0, 1, 0} : P3{0, 0, 1}; }
inline std::vector<double> moved(int id, const P3& o, const P3& x = {1, 0, 0}, const P3& y = {0, 1, 0}, const P3& z = {0, 0, 1}, double k = 1) { return A(id, o, x, y, z, k); }
inline P3 turned(const P3& u, double a, const P3& e) { const double c = std::cos(a), s = std::sin(a); return e * c + cross(u, e) * s + u * (dot(u, e) * (1 - c)); }

// ---- what is told
inline double sum(const std::vector<Json>& told, const char* key) { double s = 0; for (const Json& t : told) s += t.at(key).n; return s; }
inline Json each(const std::vector<Json>& told, const char* key) { Json l = Json::array(); for (const Json& t : told) l.push(t.at(key)); return l; }
inline Json triple(const Json& l, size_t from) { Json p = Json::array(); for (size_t i = from; i < from + 3 && i < l.a.size(); ++i) p.push(l.a[i]); return p; }
}  // namespace cad

#include "commands_make.hpp"
#include "commands_edit.hpp"
#include "commands_lines.hpp"
#include "commands_surfaces.hpp"
#include "commands_shapes.hpp"
#include "commands_more.hpp"

namespace cad {
// commands of the CAD that are not in the table, and why (app/test.mjs asks for a reason for each that is missing)
inline const std::pair<const char*, const char*> LEFT_OUT[] = {
  {"Zebra", "only paints stripes on the screen: no shape and no number to give"},
  {"EMap", "only paints a reflected picture on the screen: no shape and no number to give"}};
inline std::vector<Command>& table() {
  static std::vector<Command> t = [] { std::vector<Command> l; makeCommands(l); editCommands(l); lineCommands(l); surfaceCommands(l); shapeCommands(l); moreCommands(l); return l; }();
  return t; }
}  // namespace cad
