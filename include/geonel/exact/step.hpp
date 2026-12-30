// step.hpp — STEP files (ISO 10303-21, the B-rep of AP203 / AP214 / AP242) in and out (M6).
//
//   readStep(text)            the solids of a file as loose B-reps: the topology as the file has it (vertices, edges,
//                             loops, faces, shells) and the geometry in doubles
//   healBrep(loose, tol)      the exact solid (MixedSolid) of a loose B-rep, or BoolError("heal") with the reason
//   writeStep(solid)          an exact solid as the text of a STEP file
//
// What counts as the right answer is the rule of heal.hpp (docs/DECISIONS.md, 2026-11-30): the file is taken at its
// word for the topology and for the surfaces up to the tolerance; the shape is built again from the surfaces alone.
//   1. Surfaces of the file that agree within the tolerance are one surface. Each gets exact rational data: the
//      simplest rationals within the tolerance (directions scaled to largest component 1; a cone by the tangent of its
//      half angle, so that every section at a right angle to its axis is rational).
//      1a. What the file says about two surfaces is kept exactly: surfaces that touch along an edge (a plane and a
//      cylinder, two cylinders with parallel axes), four or more planes through one corner, a curved surface through a
//      corner of planes, the rim of a cone that touches an edge. Rounding each surface for itself loses these - the
//      surfaces then miss each other or cross twice, and the corner is nowhere near the file's (docs/REALCORPUS.md,
//      2026-12-03: 364 of 829 refusals on real files). So the dependent surface is derived from the others.
//   2. Edges between two faces of the same exact surface are not edges (seams of cylinders, faces cut in two by the
//      writing system): they are taken out. A vertex left with two edges of one curve is not a vertex either.
//   3. Every remaining vertex is the exact point where its surfaces meet (on a rational line: one algebraic number);
//      every remaining edge lies on the exact curve of its two surfaces. The curve of the file only says which way
//      round an arc runs.
//   4. The result must be closed, each shell with the right sign of volume, every vertex within the tolerance of the file.
// Taken in: planes, cylinders, spheres, cones; edges on lines, circles, ellipses, rulings and arcs of hyperbolas and
// parabolas (a cone cut along its axis). Refused with the reason:
// trimmed free-form surfaces, edges along which two curved surfaces cross outside a rational plane, tori with edges.
// A surface written as a B-spline, as a curve pushed along a direction or as a curve turned about an axis is taken for
// the plane, cylinder, sphere, cone or torus it is within half the tolerance at sample points up to its borders
// (recognize, Builder::finishSwept); otherwise it is a free-form surface.
// (Free-form faces that are whole surfaces - extrusions, solids of revolution - are taken in another way, as they are:
// wholeNurbsSolidOfBrep, tried by solidsOfStep when the way above refuses.)
#pragma once
#include "heal.hpp"
#include "ops.hpp"
#include "patch_solid.hpp"
#include <memory>
#include <cstdlib>
#include <cstring>
#include <functional>

namespace geonel::exact {

namespace step_detail { struct Nurbs; }
struct LooseSurface { int kind = -1; double o[3] = {0, 0, 0}, a[3] = {0, 0, 1}; double r = 0, r2 = 0, ang = 0; std::string type; std::vector<std::array<double, 3>> pts, nrm;
                      std::shared_ptr<const step_detail::Nurbs> nurbs; };  // nurbs: a B-spline surface as the file gives it, or the one a surface of extrusion or of revolution is (whatever it was recognised as)  // pts, nrm: points and normals of a B-spline surface (kind -1), from which healBrep finds out whether it is one of the kinds above  // 0 plane, 1 cylinder, 2 sphere, 3 cone (o: where the radius is r; ang in radians), 4 torus (r, r2: major, minor); -1: not taken in
struct LooseCurve { int kind = -1; double o[3] = {0, 0, 0}, a[3] = {0, 0, 1}; std::vector<std::array<double, 3>> guide; int deg = 0; std::vector<double> knots, w; double x[3] = {0, 0, 0}, ra = 0, rb = 0; };  // x, ra, rb: of a circle or an ellipse, where the file gives them - the direction of its first half axis (unit, at right angles to a) and its two half axes (the point at angle t: o + ra cos t x + rb sin t (a x x)); ra = 0: not known  // deg, knots, w: of a B-spline curve, where the file gives them (knots with their multiplicities; w empty: not rational)
//  // 0 line (a: its direction), 1 circle or ellipse (a: its axis), 2 free-form (guide: its control points, in order); -1: anything else
struct LooseEdge { int v0 = -1, v1 = -1, curve = -1; bool same = true; };  // curve -2: the straight line between its vertices
struct LooseUse { int edge = -1; bool fwd = true; };
struct LooseBFace { int surf = -1; bool same = true; int shell = 0; std::vector<std::vector<LooseUse>> loops; };  // shell 0: the outer shell; 1...: voids
// The unit of length of a STEP file: what one unit of its numbers is. The kernel works in the numbers of the file and
// changes none of them; the unit is only carried, from the file that is read to the file that is written
// (readStep -> LooseBrep::length; writeStep and tbWriteStep take one). stated: the file said it (false: nothing
// found - millimetres are assumed, as most systems do).
struct StepLength { std::string name = "millimetre"; double metres = 1e-3; bool stated = false; };
inline StepLength stepLengthOf(double metres, const std::string& name = "") {
  StepLength u; u.metres = metres; u.stated = true; static const struct { double m; const char* n; } known[] = {{1, "metre"}, {1e-3, "millimetre"}, {1e-2, "centimetre"}, {1e-1, "decimetre"}, {1e-6, "micrometre"}, {1e-9, "nanometre"}, {1e3, "kilometre"}, {0.0254, "inch"}, {0.3048, "foot"}};
  u.name = name.empty() ? "unit" : name; for (const auto& k : known) if (std::fabs(metres - k.m) <= 1e-12 * k.m) u.name = k.n;
  return u;
}
struct LooseBrep {
  std::string name;
  StepLength length;  // the unit of length of the representation the solid stands in (readStep)
  std::vector<std::array<double, 3>> verts; std::vector<LooseCurve> curves; std::vector<LooseSurface> surfs;
  std::vector<LooseEdge> edges; std::vector<LooseBFace> faces;
};

// ---- points of an edge of the file that lies on an ELLIPSE (doubles: to guide and to compare, never to decide)
// Is c an ellipse whose two half axes the file gives, and that is no circle? (A circle - a CIRCLE, or an ELLIPSE with
// two equal half axes - is sampled by its readers as before: the edge's first vertex turned round the axis.)
inline bool looseEllipse(const LooseCurve& c) { return c.kind == 1 && c.ra > 0 && c.rb > 0 && std::fabs(c.ra - c.rb) > 1e-12 * std::max(c.ra, c.rb); }
// The angle on ellipse c (looseEllipse) of the point of it next to p - exactly: of the point where the half line from
// the centre through p (set into the ellipse's plane) meets it. against: about -c.a (an edge that runs against its curve).
inline double looseEllipseAngle(const LooseCurve& c, bool against, const double* p) {
  const double la = std::sqrt(c.a[0] * c.a[0] + c.a[1] * c.a[1] + c.a[2] * c.a[2]), s = (against ? -1 : 1) / (la > 0 ? la : 1);
  const double a[3] = {c.a[0] * s, c.a[1] * s, c.a[2] * s}, y[3] = {a[1] * c.x[2] - a[2] * c.x[1], a[2] * c.x[0] - a[0] * c.x[2], a[0] * c.x[1] - a[1] * c.x[0]};
  const double d[3] = {p[0] - c.o[0], p[1] - c.o[1], p[2] - c.o[2]};
  return std::atan2((d[0] * y[0] + d[1] * y[1] + d[2] * y[2]) / c.rb, (d[0] * c.x[0] + d[1] * c.x[1] + d[2] * c.x[2]) / c.ra);
}
inline std::array<double, 3> looseEllipsePoint(const LooseCurve& c, bool against, double t) {
  const double la = std::sqrt(c.a[0] * c.a[0] + c.a[1] * c.a[1] + c.a[2] * c.a[2]), s = (against ? -1 : 1) / (la > 0 ? la : 1);
  const double a[3] = {c.a[0] * s, c.a[1] * s, c.a[2] * s}, y[3] = {a[1] * c.x[2] - a[2] * c.x[1], a[2] * c.x[0] - a[0] * c.x[2], a[0] * c.x[1] - a[1] * c.x[0]};
  const double u = c.ra * std::cos(t), v = c.rb * std::sin(t);
  return {c.o[0] + u * c.x[0] + v * y[0], c.o[1] + u * c.x[1] + v * y[1], c.o[2] + u * c.x[2] + v * y[2]};
}
// How far point p is from surface S of the file as the file gives it (a plane, cylinder, sphere, cone or torus; 0 for
// a surface of another kind: nothing is said). Doubles - for checking a file against itself.
inline double looseSurfaceDistance(const LooseSurface& S, const double* p) {
  const double la = std::sqrt(S.a[0] * S.a[0] + S.a[1] * S.a[1] + S.a[2] * S.a[2]); if (S.kind < 0 || S.kind > 4 || !(la > 0)) return 0;
  const double d[3] = {p[0] - S.o[0], p[1] - S.o[1], p[2] - S.o[2]}, h = (d[0] * S.a[0] + d[1] * S.a[1] + d[2] * S.a[2]) / la, dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2], rho = std::sqrt(std::max(0.0, dd - h * h));
  if (S.kind == 0) return std::fabs(h);
  if (S.kind == 1) return std::fabs(rho - S.r);
  if (S.kind == 2) return std::fabs(std::sqrt(dd) - S.r);
  if (S.kind == 3) return std::fabs(rho - (S.r + h * std::tan(S.ang))) * std::cos(S.ang);  // (the nappe the radius is on; a point across the tip is further than this says)
  return std::fabs(std::hypot(rho - S.r, h) - S.r2);
}
// n + 1 points of ellipse c (looseEllipse) itself, from its point next to A to its point next to B, counter-clockwise
// about c.a (against: about -c.a); whole (or A and B at one angle): once all the way round. The readers took such an
// edge for a circle - A turned round the axis -, whose points are off the ellipse by up to the difference of its half
// axes (docs/DECISIONS.md, 2026-12-08, the edges on ellipses). step_tb.hpp (tbEdgePoints) samples in the same way.
inline std::vector<std::array<double, 3>> looseEllipseArc(const LooseCurve& c, bool against, const double* A, const double* B, bool whole, int n) {
  const double tau = 6.283185307179586, tA = looseEllipseAngle(c, against, A), tB = looseEllipseAngle(c, against, B);
  double th = std::fmod(tB - tA, tau); if (th < 0) th += tau;
  if (whole || th < 1e-9) th = tau;
  std::vector<std::array<double, 3>> out; out.reserve((size_t)n + 1);
  for (int i = 0; i <= n; ++i) out.push_back(looseEllipsePoint(c, against, tA + th * i / n));
  return out;
}

namespace step_detail {
struct Par { char t = '$'; double num = 0; std::string s; int ref = -1; std::vector<Par> l; };  // n number, s string, e enum, r reference, l list, t typed value, $ and *
struct Rec { std::string type; std::vector<Par> args; };
struct Ent { std::vector<Rec> recs; };
inline double len3(const double* a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
inline double dot3(const double* a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
[[noreturn]] inline void bad(const std::string& s) { throw BoolError("step", s); }

struct Parser {
  const std::string& s; size_t i = 0;
  explicit Parser(const std::string& text) : s(text) {}
  void ws() {
    for (;;) {
      while (i < s.size() && std::isspace((unsigned char)s[i])) ++i;
      if (i + 1 < s.size() && s[i] == '/' && s[i + 1] == '*') { const size_t e = s.find("*/", i + 2); if (e == std::string::npos) bad("a comment without an end"); i = e + 2; continue; }
      return;
    }
  }
  std::string ident() { size_t b = i; while (i < s.size() && (std::isalnum((unsigned char)s[i]) || s[i] == '_' || s[i] == '-')) ++i; return s.substr(b, i - b); }
  std::vector<Par> list() {  // after '(' ... up to and including ')'
    std::vector<Par> out; ws();
    if (i < s.size() && s[i] == ')') { ++i; return out; }
    for (;;) {
      out.push_back(item()); ws();
      if (i >= s.size()) bad("the file ends inside an entity");
      if (s[i] == ',') { ++i; continue; }
      if (s[i] == ')') { ++i; return out; }
      bad("unexpected character '" + std::string(1, s[i]) + "' in a parameter list");
    }
  }
  Par item() {
    ws(); Par p; if (i >= s.size()) bad("the file ends inside an entity");
    const char c = s[i];
    if (c == '#') { ++i; p.t = 'r'; p.ref = std::atoi(s.c_str() + i); while (i < s.size() && std::isdigit((unsigned char)s[i])) ++i; }
    else if (c == '\'') { ++i; p.t = 's'; for (;;) { if (i >= s.size()) bad("a string without an end"); if (s[i] == '\'') { if (i + 1 < s.size() && s[i + 1] == '\'') { p.s += '\''; i += 2; continue; } ++i; break; } p.s += s[i++]; } }
    else if (c == '.' && i + 1 < s.size() && std::isalpha((unsigned char)s[i + 1])) { ++i; p.t = 'e'; p.s = ident(); if (i < s.size() && s[i] == '.') ++i; }
    else if (c == '$' || c == '*') { p.t = c; ++i; }
    else if (c == '(') { ++i; p.t = 'l'; p.l = list(); }
    else if (std::isdigit((unsigned char)c) || c == '-' || c == '+' || c == '.') { char* e = nullptr; p.t = 'n'; p.num = std::strtod(s.c_str() + i, &e); if (e == s.c_str() + i) bad("a number that cannot be read"); i = (size_t)(e - s.c_str()); }
    else if (std::isalpha((unsigned char)c)) { p.t = 't'; p.s = ident(); ws(); if (i < s.size() && s[i] == '(') { ++i; p.l = list(); } }
    else bad("unexpected character '" + std::string(1, c) + "'");
    return p;
  }
};

struct File {
  std::map<int, Ent> ents;
  const Rec* rec(int id, const char* type) const {
    auto it = ents.find(id); if (it == ents.end()) return nullptr;
    for (const Rec& r : it->second.recs) if (r.type == type) return &r;
    return nullptr;
  }
  const Rec& first(int id) const { auto it = ents.find(id); if (it == ents.end() || it->second.recs.empty()) bad("entity #" + std::to_string(id) + " is referred to but not in the file"); return it->second.recs[0]; }
  const Rec& need(int id, const char* type) const { const Rec* r = rec(id, type); if (!r) bad("entity #" + std::to_string(id) + " should be a " + type + (ents.count(id) ? " but is a " + first(id).type : " but is not in the file")); return *r; }
};
inline const Par& arg(const Rec& r, size_t k) { if (k >= r.args.size()) bad(r.type + " has too few parameters"); return r.args[k]; }
inline int refOf(const Rec& r, size_t k) { const Par& p = arg(r, k); if (p.t != 'r') bad("parameter " + std::to_string(k + 1) + " of " + r.type + " should be a reference"); return p.ref; }
inline double numOf(const Rec& r, size_t k) { const Par& p = arg(r, k); if (p.t == 't' && p.l.size() == 1 && p.l[0].t == 'n') return p.l[0].num; if (p.t != 'n') bad("parameter " + std::to_string(k + 1) + " of " + r.type + " should be a number"); return p.num; }
inline bool flagOf(const Rec& r, size_t k) { const Par& p = arg(r, k); if (p.t != 'e') bad("parameter " + std::to_string(k + 1) + " of " + r.type + " should be .T. or .F."); return p.s == "T"; }

// ---- the unit of length
// Of a unit entity: an SI unit (with its prefix), or a unit based on another by a factor (CONVERSION_BASED_UNIT: the
// inch). False: not a unit of length that can be followed.
inline bool lengthUnitOf(const File& F, int id, StepLength& u, int depth = 0) {
  const auto it = F.ents.find(id); if (it == F.ents.end() || depth > 8) return false;
  const Rec* si = F.rec(id, "SI_UNIT"); const Rec* cb = F.rec(id, "CONVERSION_BASED_UNIT");
  if (si) { std::string prefix, name; for (const Par& p : si->args) if (p.t == 'e') { if (name.empty() && (p.s == "METRE" || p.s == "METER")) name = p.s; else if (name.empty()) prefix = p.s; }
    if (name.empty()) return false;  // (an SI unit of something else)
    static const struct { const char* p; double f; } pre[] = {{"", 1}, {"MILLI", 1e-3}, {"CENTI", 1e-2}, {"DECI", 1e-1}, {"MICRO", 1e-6}, {"NANO", 1e-9}, {"PICO", 1e-12}, {"DECA", 1e1}, {"HECTO", 1e2}, {"KILO", 1e3}, {"MEGA", 1e6}};
    for (const auto& k : pre) if (prefix == k.p) { u = stepLengthOf(k.f); return true; }
    return false; }
  if (cb) { std::string name; int ref = -1; for (const Par& p : cb->args) { if (p.t == 's') name = p.s; if (p.t == 'r') ref = p.ref; }
    if (ref < 0) return false; const auto mt = F.ents.find(ref); if (mt == F.ents.end()) return false;
    for (const Rec& m : mt->second.recs) { if (m.type.find("MEASURE_WITH_UNIT") == std::string::npos || m.args.size() < 2 || m.args[1].t != 'r') continue;
      const Par& v = m.args[0]; const double f = v.t == 'n' ? v.num : (v.t == 't' && v.l.size() == 1 && v.l[0].t == 'n') ? v.l[0].num : 0; StepLength base;
      if (!(f > 0) || !std::isfinite(f) || !lengthUnitOf(F, m.args[1].ref, base, depth + 1)) return false;
      for (char& c : name) c = (char)std::tolower((unsigned char)c);
      u = stepLengthOf(f * base.metres, name); return true; }
    return false; }
  return false;
}
// Of a representation context: the unit of length among its units (GLOBAL_UNIT_ASSIGNED_CONTEXT).
inline bool lengthOfContext(const File& F, int ctx, StepLength& u) {
  const Rec* g = F.rec(ctx, "GLOBAL_UNIT_ASSIGNED_CONTEXT"); if (!g || g->args.empty() || g->args[0].t != 'l') return false;
  for (const Par& p : g->args[0].l) if (p.t == 'r' && !F.rec(p.ref, "PLANE_ANGLE_UNIT") && !F.rec(p.ref, "SOLID_ANGLE_UNIT") && lengthUnitOf(F, p.ref, u)) return true;
  return false;
}
// Of every item of a representation (a solid is one): the unit of length of the representation's context. `any`: the
// unit of the first context of the file that has one - for a solid that stands in no representation.
inline std::map<int, StepLength> lengthsOfItems(const File& F, StepLength& any) {
  std::map<int, StepLength> out; bool have = false;
  for (const auto& [id, e] : F.ents) for (const Rec& r : e.recs) {
    if (r.type == "GLOBAL_UNIT_ASSIGNED_CONTEXT" && !have) { StepLength u; if (lengthOfContext(F, id, u)) { any = u; have = true; } }
    if (r.type.find("REPRESENTATION") == std::string::npos || r.type.find("RELATIONSHIP") != std::string::npos || r.args.size() < 3 || r.args[1].t != 'l' || r.args[2].t != 'r') continue;
    StepLength u; if (!lengthOfContext(F, r.args[2].ref, u)) continue;
    for (const Par& it : r.args[1].l) if (it.t == 'r') out.emplace(it.ref, u); }
  return out;
}
// The entities of a unit of length for a file that is written; add(text) gives the number of the entity it adds.
// An SI unit where the unit is one (metre, millimetre, ...), else a unit based on the millimetre by its factor.
template <class Add> inline int writeLengthUnit(const StepLength& u, Add&& add) {
  static const struct { const char* p; double f; } pre[] = {{"$", 1}, {".MILLI.", 1e-3}, {".CENTI.", 1e-2}, {".DECI.", 1e-1}, {".MICRO.", 1e-6}, {".NANO.", 1e-9}, {".KILO.", 1e3}};
  if (!(u.metres > 0) || !std::isfinite(u.metres)) throw BoolError("input", "STEP out: a unit of length that is no positive length");
  for (const auto& k : pre) if (std::fabs(u.metres - k.f) <= 1e-12 * k.f) return add(std::string("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(") + k.p + ",.METRE.))");
  std::string name; for (char c : u.name) if (std::isalnum((unsigned char)c) || c == '_' || c == ' ') name += (char)std::toupper((unsigned char)c);
  if (name.empty()) name = "UNIT";
  char buf[64]; std::snprintf(buf, sizeof buf, "%.17g", u.metres * 1000); std::string f = buf; if (f.find_first_of(".eE") == std::string::npos) f += "."; else if (f.find('.') == std::string::npos) f.insert(f.find_first_of("eE"), ".");
  const int mm = add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))"), mw = add("LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(" + f + "),#" + std::to_string(mm) + ")"), dim = add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)");
  return add("(CONVERSION_BASED_UNIT('" + name + "',#" + std::to_string(mw) + ")LENGTH_UNIT()NAMED_UNIT(#" + std::to_string(dim) + "))");
}

inline File parse(const std::string& text) {
  File f; Parser p(text);
  size_t d = text.find("DATA"); if (d == std::string::npos) bad("no DATA section: not a STEP file");
  p.i = text.find(';', d); if (p.i == std::string::npos) bad("no DATA section: not a STEP file"); ++p.i;
  for (;;) {
    p.ws(); if (p.i >= text.size()) break;
    if (text[p.i] != '#') { if (text.compare(p.i, 6, "ENDSEC") == 0) break; bad("unexpected text in the DATA section"); }
    ++p.i; const int id = std::atoi(text.c_str() + p.i); while (p.i < text.size() && std::isdigit((unsigned char)text[p.i])) ++p.i;
    p.ws(); if (p.i >= text.size() || text[p.i] != '=') bad("entity #" + std::to_string(id) + ": '=' expected"); ++p.i; p.ws();
    Ent e;
    if (p.i < text.size() && text[p.i] == '(') {  // a complex entity: ( A(...) B(...) ... )
      ++p.i;
      for (;;) { p.ws(); if (p.i >= text.size()) bad("the file ends inside an entity"); if (text[p.i] == ')') { ++p.i; break; } Rec r; r.type = p.ident(); p.ws(); if (r.type.empty() || p.i >= text.size() || text[p.i] != '(') bad("entity #" + std::to_string(id) + " cannot be read"); ++p.i; r.args = p.list(); e.recs.push_back(std::move(r)); }
    } else { Rec r; r.type = p.ident(); p.ws(); if (r.type.empty() || p.i >= text.size() || text[p.i] != '(') bad("entity #" + std::to_string(id) + " cannot be read"); ++p.i; r.args = p.list(); e.recs.push_back(std::move(r)); }
    p.ws(); if (p.i >= text.size() || text[p.i] != ';') bad("entity #" + std::to_string(id) + ": ';' expected"); ++p.i;
    f.ents[id] = std::move(e);
  }
  return f;
}

// A B-spline surface of the file, to be sampled: is it a plane, a cylinder, a cone or a sphere written as a B-spline?
struct Nurbs {
  int du = 0, dv = 0, nu = 0, nv = 0; std::vector<double> ku, kv; std::vector<std::array<double, 4>> cp;  // cp[i * nv + j]: x w, y w, z w, w
  std::vector<std::array<double, 3>> xyz; std::vector<double> w;  // the points and the weights as the file gives them (the same numbers for two surfaces that share them)
  static void basis(const std::vector<double>& k, int p, int n, double t, int& span, double* N) {
    span = p; while (span < n - 1 && t >= k[span + 1]) ++span;
    double left[8], right[8]; N[0] = 1;
    for (int j = 1; j <= p; ++j) { left[j] = t - k[span + 1 - j]; right[j] = k[span + j] - t; double saved = 0; for (int r = 0; r < j; ++r) { const double den = right[r + 1] + left[j - r], tmp = den != 0 ? N[r] / den : 0; N[r] = saved + right[r + 1] * tmp; saved = left[j - r] * tmp; } N[j] = saved; }
  }
  void eval(double u, double v, double* x) const {
    int su, sv; double Nu[8], Nv[8]; basis(ku, du, nu, u, su, Nu); basis(kv, dv, nv, v, sv, Nv); double h[4] = {0, 0, 0, 0};
    for (int a = 0; a <= du; ++a) for (int b = 0; b <= dv; ++b) { const auto& c = cp[(su - du + a) * nv + (sv - dv + b)]; for (int k = 0; k < 4; ++k) h[k] += Nu[a] * Nv[b] * c[k]; }
    for (int k = 0; k < 3; ++k) x[k] = h[k] / h[3];
  }
};
inline bool parseNurbs(const File& F, int id, const std::function<void(int, double*)>& point, Nurbs& S) {
  const Ent& e = F.ents.at(id); const Rec* base = nullptr; const Rec* knots = nullptr; const Rec* rat = nullptr;
  for (const Rec& r : e.recs) { if (r.type == "B_SPLINE_SURFACE" || (e.recs.size() == 1 && r.type.find("SURFACE") != std::string::npos)) base = &r; if (r.type == "B_SPLINE_SURFACE_WITH_KNOTS") knots = &r; if (r.type == "RATIONAL_B_SPLINE_SURFACE") rat = &r; }
  if (!base) return false;
  const size_t off = (!base->args.empty() && base->args[0].t == 's') ? 1 : 0;
  if (base->args.size() < off + 3 || base->args[off].t != 'n' || base->args[off + 1].t != 'n' || base->args[off + 2].t != 'l') return false;
  S.du = (int)base->args[off].num; S.dv = (int)base->args[off + 1].num; const auto& rows = base->args[off + 2].l;
  if (S.du < 1 || S.dv < 1 || S.du > 7 || S.dv > 7 || rows.empty() || rows[0].t != 'l') return false;
  S.nu = (int)rows.size(); S.nv = (int)rows[0].l.size(); S.cp.assign((size_t)S.nu * S.nv, {0, 0, 0, 1}); S.xyz.assign((size_t)S.nu * S.nv, {0, 0, 0}); S.w.assign((size_t)S.nu * S.nv, 1);
  for (int i = 0; i < S.nu; ++i) { if ((int)rows[i].l.size() != S.nv) return false; for (int j = 0; j < S.nv; ++j) { if (rows[i].l[j].t != 'r') return false; double q[3]; point(rows[i].l[j].ref, q); S.cp[(size_t)i * S.nv + j] = {q[0], q[1], q[2], 1}; S.xyz[(size_t)i * S.nv + j] = {q[0], q[1], q[2]}; } }
  if (rat) { const Par* w = nullptr; for (const Par& a : rat->args) if (a.t == 'l' && !a.l.empty() && a.l[0].t == 'l') w = &a; if (!w || (int)w->l.size() != S.nu) return false;
    for (int i = 0; i < S.nu; ++i) { if ((int)w->l[i].l.size() != S.nv) return false; for (int j = 0; j < S.nv; ++j) { const double ww = w->l[i].l[j].num; auto& c = S.cp[(size_t)i * S.nv + j]; if (!(ww > 0)) return false; S.w[(size_t)i * S.nv + j] = ww; c = {c[0] * ww, c[1] * ww, c[2] * ww, ww}; } } }
  auto expand = [](const Par& mu, const Par& kn, std::vector<double>& out) { if (mu.t != 'l' || kn.t != 'l' || mu.l.size() != kn.l.size()) return false; for (size_t i = 0; i < kn.l.size(); ++i) for (int c = 0; c < (int)mu.l[i].num; ++c) out.push_back(kn.l[i].num); return true; };
  auto quasi = [](int n, int p, std::vector<double>& out) { for (int i = 0; i <= p; ++i) out.push_back(0); for (int i = 1; i < n - p; ++i) out.push_back(i); for (int i = 0; i <= p; ++i) out.push_back(n - p); };
  if (knots) { const size_t ko = knots == base ? off + 7 : 0; if (knots->args.size() < ko + 4 || !expand(knots->args[ko], knots->args[ko + 2], S.ku) || !expand(knots->args[ko + 1], knots->args[ko + 3], S.kv)) return false; }
  else { quasi(S.nu, S.du, S.ku); quasi(S.nv, S.dv, S.kv); }
  return (int)S.ku.size() == S.nu + S.du + 1 && (int)S.kv.size() == S.nv + S.dv + 1;
}
// Points and unit normals of the surface: at the knots and between them, the borders of the surface included (a surface
// that leaves the kind it is taken for only near its border is not that kind: docs/DECISIONS.md, 2026-12-03).
inline void sampleNurbs(const Nurbs& S, std::vector<std::array<double, 3>>& pts, std::vector<std::array<double, 3>>& nrm) {
  auto params = [](const std::vector<double>& k, int p, int n) { std::vector<double> t; int spans = 0; for (int i = p; i < n; ++i) if (k[i + 1] > k[i]) ++spans; const int per = spans > 12 ? 2 : 4;
    for (int i = p; i < n; ++i) if (k[i + 1] > k[i]) for (int j = 0; j <= per; ++j) { const double v = j == per ? k[i + 1] : k[i] + (k[i + 1] - k[i]) * j / per; if (t.empty() || v > t.back()) t.push_back(v); } return t; };
  const std::vector<double> us = params(S.ku, S.du, S.nu), vs = params(S.kv, S.dv, S.nv);
  const double u0 = S.ku[S.du], u1 = S.ku[S.nu], v0 = S.kv[S.dv], v1 = S.kv[S.nv], hu = 1e-6 * (u1 - u0), hv = 1e-6 * (v1 - v0);
  // 2 h times the derivative: by central differences; at a border by the one-sided ones of the same order
  auto diff = [&](double u, double v, bool alongU, double* t) {
    const double h = alongU ? hu : hv, x = alongU ? u : v, lo = alongU ? u0 : v0, hi = alongU ? u1 : v1; double a[3], b[3], c[3];
    auto at = [&](double y, double* q) { if (alongU) S.eval(y, v, q); else S.eval(u, y, q); };
    if (x - h < lo) { at(x, a); at(x + h, b); at(x + 2 * h, c); for (int k = 0; k < 3; ++k) t[k] = -3 * a[k] + 4 * b[k] - c[k]; }
    else if (x + h > hi) { at(x, a); at(x - h, b); at(x - 2 * h, c); for (int k = 0; k < 3; ++k) t[k] = 3 * a[k] - 4 * b[k] + c[k]; }
    else { at(x + h, a); at(x - h, b); for (int k = 0; k < 3; ++k) t[k] = a[k] - b[k]; } };
  struct Smp { double x[3], tu[3], tv[3], lu, lv; }; std::vector<Smp> smp; double mu = 0, mv = 0;
  for (double u : us) for (double v : vs) { Smp q; S.eval(u, v, q.x); diff(u, v, true, q.tu); diff(u, v, false, q.tv); q.lu = len3(q.tu); q.lv = len3(q.tv); mu = std::max(mu, q.lu); mv = std::max(mv, q.lv); smp.push_back(q); }
  for (const Smp& q : smp) {
    const double n[3] = {q.tu[1] * q.tv[2] - q.tu[2] * q.tv[1], q.tu[2] * q.tv[0] - q.tu[0] * q.tv[2], q.tu[0] * q.tv[1] - q.tu[1] * q.tv[0]}; const double l = len3(n);
    // a pole, or a border that is a point: no normal there (the derivative along it is nothing but rounding)
    if (!(q.lu > 1e-6 * mu) || !(q.lv > 1e-6 * mv) || !(l > 1e-6 * q.lu * q.lv) || !(l > 0) || !std::isfinite(l)) continue;
    pts.push_back({q.x[0], q.x[1], q.x[2]}); nrm.push_back({n[0] / l, n[1] / l, n[2] / l});
  }
}
// How far the curves of the surface along one parameter (dir 0: u, 1: v) are from straight lines: 9 curves, 9 points each.
inline double isoBend(const Nurbs& S, int dir) {
  const double u0 = S.ku[S.du], u1 = S.ku[S.nu], v0 = S.kv[S.dv], v1 = S.kv[S.nv]; double dev = 0;
  for (int i = 0; i < 9; ++i) {
    double q[9][3]; const double s = i / 8.0;
    for (int j = 0; j < 9; ++j) { const double t = j / 8.0; if (dir == 0) S.eval(u0 + (u1 - u0) * t, v0 + (v1 - v0) * s, q[j]); else S.eval(u0 + (u1 - u0) * s, v0 + (v1 - v0) * t, q[j]); }
    const double ch[3] = {q[8][0] - q[0][0], q[8][1] - q[0][1], q[8][2] - q[0][2]}; const double lc = len3(ch);
    for (int j = 1; j < 8; ++j) { const double w[3] = {q[j][0] - q[0][0], q[j][1] - q[0][1], q[j][2] - q[0][2]}; const double c[3] = {w[1] * ch[2] - w[2] * ch[1], w[2] * ch[0] - w[0] * ch[2], w[0] * ch[1] - w[1] * ch[0]}; dev = std::max(dev, lc > 0 ? len3(c) / lc : len3(w)); }
  }
  return dev;
}
// eigenvectors of a symmetric matrix (n <= 4), by Jacobi rotations; ascending eigenvalues
inline void jacobi(int n, double A[4][4], double V[4][4], double* ev) {
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) V[i][j] = i == j;
  for (int sweep = 0; sweep < 60; ++sweep) {
    double offd = 0; for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) offd += A[i][j] * A[i][j];
    if (offd < 1e-30) break;
    for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) {
      if (std::fabs(A[p][q]) < 1e-300) continue;
      const double th = 0.5 * std::atan2(2 * A[p][q], A[q][q] - A[p][p]), c = std::cos(th), sn = std::sin(th);
      for (int k = 0; k < n; ++k) { const double akp = A[k][p], akq = A[k][q]; A[k][p] = c * akp - sn * akq; A[k][q] = sn * akp + c * akq; }
      for (int k = 0; k < n; ++k) { const double apk = A[p][k], aqk = A[q][k]; A[p][k] = c * apk - sn * aqk; A[q][k] = sn * apk + c * aqk; }
      for (int k = 0; k < n; ++k) { const double vkp = V[k][p], vkq = V[k][q]; V[k][p] = c * vkp - sn * vkq; V[k][q] = sn * vkp + c * vkq; }
    }
  }
  int ord[4] = {0, 1, 2, 3}; for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) if (A[ord[j]][ord[j]] < A[ord[i]][ord[i]]) std::swap(ord[i], ord[j]);
  double W[4][4]; for (int i = 0; i < n; ++i) { ev[i] = A[ord[i]][ord[i]]; for (int k = 0; k < n; ++k) W[k][i] = V[k][ord[i]]; }
  for (int i = 0; i < n; ++i) for (int k = 0; k < n; ++k) V[k][i] = W[k][i];
}
inline bool solve3d(double M[3][3], const double* b, double* x) {
  const double det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
  double sc = 0; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) sc = std::max(sc, std::fabs(M[i][j]));
  if (!(std::fabs(det) > 1e-12 * sc * sc * sc)) return false;
  for (int k = 0; k < 3; ++k) { double T[3][3]; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) T[i][j] = j == k ? b[i] : M[i][j]; x[k] = (T[0][0] * (T[1][1] * T[2][2] - T[1][2] * T[2][1]) - T[0][1] * (T[1][0] * T[2][2] - T[1][2] * T[2][0]) + T[0][2] * (T[1][0] * T[2][1] - T[1][1] * T[2][0])) / det; }
  return true;
}
// ---- the torus nearest to points with normals (doubles; least squares)
// eigenvectors of a symmetric matrix (any n), by Jacobi rotations; ascending eigenvalues; V[k * n + i]: component k of vector i
inline void jacobiV(int n, std::vector<double> A, std::vector<double>& V, std::vector<double>& ev) {
  V.assign((size_t)n * n, 0); for (int i = 0; i < n; ++i) V[(size_t)i * n + i] = 1;
  for (int sweep = 0; sweep < 100; ++sweep) {
    double off = 0, dg = 0; for (int i = 0; i < n; ++i) { dg += A[(size_t)i * n + i] * A[(size_t)i * n + i]; for (int j = i + 1; j < n; ++j) off += A[(size_t)i * n + j] * A[(size_t)i * n + j]; }
    if (off <= 1e-34 * dg || off == 0) break;
    for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) {
      if (std::fabs(A[(size_t)p * n + q]) < 1e-300) continue;
      const double th = 0.5 * std::atan2(2 * A[(size_t)p * n + q], A[(size_t)q * n + q] - A[(size_t)p * n + p]), c = std::cos(th), s = std::sin(th);
      for (int k = 0; k < n; ++k) { const double a = A[(size_t)k * n + p], b = A[(size_t)k * n + q]; A[(size_t)k * n + p] = c * a - s * b; A[(size_t)k * n + q] = s * a + c * b; }
      for (int k = 0; k < n; ++k) { const double a = A[(size_t)p * n + k], b = A[(size_t)q * n + k]; A[(size_t)p * n + k] = c * a - s * b; A[(size_t)q * n + k] = s * a + c * b; }
      for (int k = 0; k < n; ++k) { const double a = V[(size_t)k * n + p], b = V[(size_t)k * n + q]; V[(size_t)k * n + p] = c * a - s * b; V[(size_t)k * n + q] = s * a + c * b; }
    }
  }
  std::vector<int> ord((size_t)n); for (int i = 0; i < n; ++i) ord[(size_t)i] = i;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return A[(size_t)a * n + a] < A[(size_t)b * n + b]; });
  std::vector<double> W((size_t)n * n); ev.resize((size_t)n);
  for (int i = 0; i < n; ++i) { ev[(size_t)i] = A[(size_t)ord[(size_t)i] * n + ord[(size_t)i]]; for (int k = 0; k < n; ++k) W[(size_t)k * n + i] = V[(size_t)k * n + ord[(size_t)i]]; }
  V = W;
}
inline bool solveV(int n, std::vector<double> A, std::vector<double> b, std::vector<double>& x) {
  for (int c = 0; c < n; ++c) {
    int pv = c; for (int r = c + 1; r < n; ++r) if (std::fabs(A[(size_t)r * n + c]) > std::fabs(A[(size_t)pv * n + c])) pv = r;
    if (!(std::fabs(A[(size_t)pv * n + c]) > 1e-300)) return false;
    if (pv != c) { for (int k = 0; k < n; ++k) std::swap(A[(size_t)c * n + k], A[(size_t)pv * n + k]); std::swap(b[(size_t)c], b[(size_t)pv]); }
    for (int r = c + 1; r < n; ++r) { const double f = A[(size_t)r * n + c] / A[(size_t)c * n + c]; for (int k = c; k < n; ++k) A[(size_t)r * n + k] -= f * A[(size_t)c * n + k]; b[(size_t)r] -= f * b[(size_t)c]; }
  }
  x.assign((size_t)n, 0); for (int r = n - 1; r >= 0; --r) { double s = b[(size_t)r]; for (int k = r + 1; k < n; ++k) s -= A[(size_t)r * n + k] * x[(size_t)k]; x[(size_t)r] = s / A[(size_t)r * n + r]; }
  for (double v : x) if (!std::isfinite(v)) return false;
  return true;
}
// Levenberg-Marquardt with a numeric Jacobian: p is moved to make the sum of res(p, i)^2 over i < M least; returns the largest |res|
template <class R> inline double lmFit(std::vector<double>& p, size_t M, R res) {
  const int n = (int)p.size(); double lambda = 1e-3;
  auto cost = [&](const std::vector<double>& q) { double s = 0; for (size_t i = 0; i < M; ++i) { const double r = res(q, i); s += r * r; } return s; };
  double c0 = cost(p); if (!std::isfinite(c0)) return 1e300;
  std::vector<double> r0(M), J(M * (size_t)n);
  for (int it = 0; it < 80; ++it) {
    for (size_t i = 0; i < M; ++i) r0[i] = res(p, i);
    for (int k = 0; k < n; ++k) { std::vector<double> q = p; const double h = 1e-7 * (1 + std::fabs(p[(size_t)k])); q[(size_t)k] += h; for (size_t i = 0; i < M; ++i) J[i * n + k] = (res(q, i) - r0[i]) / h; }
    std::vector<double> A((size_t)n * n, 0), g((size_t)n, 0);
    for (size_t i = 0; i < M; ++i) for (int a = 0; a < n; ++a) { g[(size_t)a] -= J[i * n + a] * r0[i]; for (int b = 0; b < n; ++b) A[(size_t)a * n + b] += J[i * n + a] * J[i * n + b]; }
    bool better = false, done = false;
    for (int tr = 0; tr < 12 && !better; ++tr) {
      std::vector<double> B = A, dp; for (int a = 0; a < n; ++a) B[(size_t)a * n + a] += lambda * (1 + A[(size_t)a * n + a]);
      if (solveV(n, B, g, dp)) { std::vector<double> q = p; for (int a = 0; a < n; ++a) q[(size_t)a] += dp[(size_t)a]; const double c1 = cost(q);
        if (std::isfinite(c1) && c1 < c0) { const double gain = c0 - c1; p = q; c0 = c1; better = true; lambda = std::max(lambda * 0.2, 1e-12); done = gain < 1e-18 * (c1 + 1e-300) || c1 < 1e-28 * (double)M; break; } }
      lambda *= 10;
    }
    if (!better || done) break;
  }
  double mx = 0; for (size_t i = 0; i < M; ++i) mx = std::max(mx, std::fabs(res(p, i))); return mx;
}
struct TorusFit { double c[3] = {0, 0, 0}, d[3] = {0, 0, 1}, R = 0, r = 0, res = 1e300, ext = 0; };  // centre, axis (unit), the two radii, the largest distance of a point from the torus, the size of the points
// The normals of a surface of revolution all meet its axis: the axis is the line that the normal lines are in
// involution with (the smallest eigenvector of their line coordinates); round it the points are one circle in (height, radius).
inline bool fitTorus(const std::vector<std::array<double, 3>>& P0, const std::vector<std::array<double, 3>>& N, TorusFit& T) {
  typedef std::array<double, 3> D3; const size_t M = P0.size(); if (M < 8 || N.size() != M) return false;
  auto sub = [](const D3& a, const D3& b) { return D3{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }; auto mul = [](const D3& a, double s) { return D3{a[0] * s, a[1] * s, a[2] * s}; };
  auto dot = [](const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }; auto cross = [](const D3& a, const D3& b) { return D3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; };
  auto len = [&](const D3& a) { return std::sqrt(dot(a, a)); }; auto unit = [&](const D3& a) { const double l = len(a); return l > 0 ? mul(a, 1 / l) : a; };
  D3 c = {0, 0, 0}, lo = P0[0], hi = P0[0]; for (const D3& p : P0) { for (int k = 0; k < 3; ++k) { c[k] += p[k] / (double)M; lo[k] = std::min(lo[k], p[k]); hi[k] = std::max(hi[k], p[k]); } }
  const double L = len(sub(hi, lo)); if (!(L > 0) || !std::isfinite(L)) return false; T.ext = L;
  std::vector<D3> P(M); for (size_t i = 0; i < M; ++i) P[i] = mul(sub(P0[i], c), 1 / L);
  std::vector<double> G(36, 0), W, gw;
  for (size_t k = 0; k < M; ++k) { const D3 m = cross(P[k], N[k]); const double g[6] = {N[k][0], N[k][1], N[k][2], m[0], m[1], m[2]}; for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) G[(size_t)i * 6 + j] += g[i] * g[j] / (double)M; }
  jacobiV(6, G, W, gw);
  for (int col = 0; col < 6; ++col) {
    D3 db = {W[0 * 6 + col], W[1 * 6 + col], W[2 * 6 + col]}, d = {W[3 * 6 + col], W[4 * 6 + col], W[5 * 6 + col]}; const double ld = len(d); if (ld < 1e-3) continue;  // (no direction: a line at infinity)
    d = mul(d, 1 / ld); db = mul(db, 1 / ld); const D3 a = cross(d, db);
    std::vector<double> s = {a[0], a[1], a[2], d[0], d[1], d[2]};
    auto revRes = [&](const std::vector<double>& t, size_t i) { const D3 dd = unit({t[3], t[4], t[5]}); return dot(N[i], cross(dd, sub(P[i], {t[0], t[1], t[2]}))); };
    if (!(lmFit(s, M, revRes) < 1e-2)) return false;  // (no surface of revolution at all)
    const D3 dd = unit({s[3], s[4], s[5]}), aa = {s[0], s[1], s[2]};
    // the circle through the points in (height, radius): x^2 + y^2 = 2 cx x + 2 cy y + k
    double mh = 0, mr = 0; std::vector<std::array<double, 2>> q(M); for (size_t i = 0; i < M; ++i) { const D3 w = sub(P[i], aa); const double h = dot(w, dd); q[i] = {h, len(sub(w, mul(dd, h)))}; mh += q[i][0] / (double)M; mr += q[i][1] / (double)M; }
    std::vector<double> A(9, 0), b(3, 0), x;
    for (const auto& p : q) { const double X = p[0] - mh, Y = p[1] - mr, row[3] = {X, Y, 1}, z = X * X + Y * Y; for (int i = 0; i < 3; ++i) { b[(size_t)i] += row[i] * z; for (int j = 0; j < 3; ++j) A[(size_t)i * 3 + j] += row[i] * row[j]; } }
    const double sc = A[0] + A[4] + A[8]; if (!(std::fabs(A[0] * (A[4] * A[8] - A[5] * A[7]) - A[1] * (A[3] * A[8] - A[5] * A[6]) + A[2] * (A[3] * A[7] - A[4] * A[6])) > 1e-14 * sc * sc * sc)) return false;
    if (!solveV(3, A, b, x)) return false;
    const double rr = x[2] + x[0] * x[0] / 4 + x[1] * x[1] / 4; if (!(rr > 0)) return false;
    const double hc = x[0] / 2 + mh, R0 = x[1] / 2 + mr; const D3 o = {aa[0] + dd[0] * hc, aa[1] + dd[1] * hc, aa[2] + dd[2] * hc};
    std::vector<double> t = {o[0], o[1], o[2], dd[0], dd[1], dd[2], R0, std::sqrt(rr)};
    auto torRes = [&](const std::vector<double>& u, size_t i) { const D3 e = unit({u[3], u[4], u[5]}), w = sub(P[i], {u[0], u[1], u[2]}); const double h = dot(w, e), rho = len(sub(w, mul(e, h))); return std::hypot(rho - u[6], h) - u[7]; };
    const double res = lmFit(t, M, torRes); if (!std::isfinite(res)) return false;
    const D3 td = unit({t[3], t[4], t[5]}); if (!(len(td) > 0.5)) return false;
    if (!(t[6] > 0)) return false;
    T.res = res * L; T.R = t[6] * L; T.r = std::fabs(t[7]) * L; for (int k = 0; k < 3; ++k) { T.c[k] = t[(size_t)k] * L + c[k]; T.d[k] = td[k]; }
    return std::isfinite(T.R) && std::isfinite(T.r);
  }
  return false;
}
// Is the sampled surface a plane, a cylinder, a sphere, a cone or a torus within tol? Fills in the kind and its data;
// flip: the normal of the B-spline is against the normal that kind has in a STEP file (away from the axis, the centre,
// or the circle in the middle of the tube). Where a sphere or a cone and a torus both fit, the one that fits better.
inline bool recognize(LooseSurface& S, double tol, bool& flip) {
  const auto& P = S.pts; const auto& N = S.nrm; const size_t M = P.size(); flip = false; if (M < 6) return false;
  auto d3 = [](const std::array<double, 3>& a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
  double A[4][4] = {{0}}, V[4][4], ev[4];
  for (size_t k = 0; k < M; ++k) for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[i][j] += N[k][i] * N[k][j] / (double)M;
  jacobi(3, A, V, ev);
  if (ev[1] < 1e-9) {  // every normal the same: a plane
    double n[3] = {V[0][2], V[1][2], V[2][2]}; if (d3(N[0], n) < 0) for (double& x : n) x = -x;
    double d = 0; for (size_t k = 0; k < M; ++k) d += d3(P[k], n) / (double)M;
    for (size_t k = 0; k < M; ++k) if (std::fabs(d3(P[k], n) - d) > tol) return false;
    S.kind = 0; S.type = "PLANE (written as a B-spline)"; for (int i = 0; i < 3; ++i) { S.a[i] = n[i]; S.o[i] = P[0][i] - n[i] * (d3(P[0], n) - d); }
    return true;
  }
  if (ev[0] < 1e-9) {  // every normal at a right angle to one direction: a cylinder?
    const double a[3] = {V[0][0], V[1][0], V[2][0]}; double ex[3], ey[3]; int sm = 0; for (int k = 1; k < 3; ++k) if (std::fabs(a[k]) < std::fabs(a[sm])) sm = k;
    double e[3] = {0, 0, 0}; e[sm] = 1; ex[0] = a[1] * e[2] - a[2] * e[1]; ex[1] = a[2] * e[0] - a[0] * e[2]; ex[2] = a[0] * e[1] - a[1] * e[0]; { const double l = len3(ex); for (double& x : ex) x /= l; }
    ey[0] = a[1] * ex[2] - a[2] * ex[1]; ey[1] = a[2] * ex[0] - a[0] * ex[2]; ey[2] = a[0] * ex[1] - a[1] * ex[0];
    // the centre: every normal line passes through the axis
    double Mx[3][3] = {{0}}, b[3] = {0, 0, 0}; double mx = 0, my = 0; for (size_t k = 0; k < M; ++k) { mx += d3(P[k], ex) / (double)M; my += d3(P[k], ey) / (double)M; }
    double m2[2][2] = {{0, 0}, {0, 0}}, r2[2] = {0, 0};
    for (size_t k = 0; k < M; ++k) { const double nx = d3(N[k], ex), ny = d3(N[k], ey), px = d3(P[k], ex) - mx, py = d3(P[k], ey) - my; const double t[2] = {-ny, nx}; const double c = t[0] * px + t[1] * py; for (int i = 0; i < 2; ++i) { for (int j = 0; j < 2; ++j) m2[i][j] += t[i] * t[j]; r2[i] += t[i] * c; } }
    (void)Mx; (void)b;
    const double det = m2[0][0] * m2[1][1] - m2[0][1] * m2[1][0]; if (!(std::fabs(det) > 1e-12 * (m2[0][0] + m2[1][1]) * (m2[0][0] + m2[1][1]))) return false;
    const double cx = (r2[0] * m2[1][1] - r2[1] * m2[0][1]) / det + mx, cy = (m2[0][0] * r2[1] - m2[1][0] * r2[0]) / det + my;
    double r = 0; for (size_t k = 0; k < M; ++k) r += std::hypot(d3(P[k], ex) - cx, d3(P[k], ey) - cy) / (double)M;
    for (size_t k = 0; k < M; ++k) if (std::fabs(std::hypot(d3(P[k], ex) - cx, d3(P[k], ey) - cy) - r) > tol) return false;
    double h = 0; for (size_t k = 0; k < M; ++k) h += d3(P[k], a) / (double)M;
    S.kind = 1; S.type = "CYLINDRICAL_SURFACE (written as a B-spline)"; S.r = r; for (int i = 0; i < 3; ++i) { S.a[i] = a[i]; S.o[i] = cx * ex[i] + cy * ey[i] + h * a[i]; }
    flip = (d3(N[0], ex) * (d3(P[0], ex) - cx) + d3(N[0], ey) * (d3(P[0], ey) - cy)) < 0;
    return true;
  }
  struct Cand { bool ok = false, flip = false; double res = 1e300, o[3] = {0, 0, 0}, a[3] = {0, 0, 1}, r = 0, r2 = 0, ang = 0; };
  Cand sph, con, tor;
  { // a sphere? every normal line passes through the centre
    double Mx[3][3] = {{0}}, b[3] = {0, 0, 0}, c[3];
    for (size_t k = 0; k < M; ++k) for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { const double q = (i == j) - N[k][i] * N[k][j]; Mx[i][j] += q; b[i] += q * P[k][j]; }
    if (solve3d(Mx, b, c)) {
      double r = 0, res = 0; for (size_t k = 0; k < M; ++k) { const double w[3] = {P[k][0] - c[0], P[k][1] - c[1], P[k][2] - c[2]}; r += len3(w) / (double)M; }
      for (size_t k = 0; k < M; ++k) { const double w[3] = {P[k][0] - c[0], P[k][1] - c[1], P[k][2] - c[2]}; res = std::max(res, std::fabs(len3(w) - r)); }
      if (res <= tol && r > tol) { sph.ok = true; sph.res = res; sph.r = r; for (int i = 0; i < 3; ++i) { sph.o[i] = c[i]; sph.a[i] = i == 2; } const double w[3] = {P[0][0] - c[0], P[0][1] - c[1], P[0][2] - c[2]}; sph.flip = d3(N[0], w) < 0; }
    }
  }
  [&] { // a cone? every tangent plane passes through the apex, and every normal makes the same angle with the axis
    double Mx[3][3] = {{0}}, b[3] = {0, 0, 0}, v[3];
    for (size_t k = 0; k < M; ++k) { const double c = N[k][0] * P[k][0] + N[k][1] * P[k][1] + N[k][2] * P[k][2]; for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) Mx[i][j] += N[k][i] * N[k][j]; b[i] += N[k][i] * c; } }
    if (!solve3d(Mx, b, v)) return;
    double B[4][4] = {{0}}, W[4][4], bw[4];
    for (size_t k = 0; k < M; ++k) { const double row[4] = {N[k][0], N[k][1], N[k][2], -1}; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) B[i][j] += row[i] * row[j] / (double)M; }
    jacobi(4, B, W, bw);
    double a[3] = {W[0][0], W[1][0], W[2][0]}, sn = W[3][0]; const double la = len3(a); if (!(la > 1e-9)) return; for (double& x : a) x /= la; sn /= la;
    double hm = 0; for (size_t k = 0; k < M; ++k) { const double w[3] = {P[k][0] - v[0], P[k][1] - v[1], P[k][2] - v[2]}; hm += dot3(w, a) / (double)M; }
    if (hm < 0) { for (double& x : a) x = -x; sn = -sn; hm = -hm; }
    if (!(std::fabs(sn) > 1e-6 && std::fabs(sn) < 1 - 1e-9)) return;
    const double al = std::asin(std::fabs(sn)); double res = 0;
    for (size_t k = 0; k < M; ++k) { const double w[3] = {P[k][0] - v[0], P[k][1] - v[1], P[k][2] - v[2]}; const double h = dot3(w, a); const double q[3] = {w[0] - h * a[0], w[1] - h * a[1], w[2] - h * a[2]}; if (!(h > 0)) return; res = std::max(res, std::fabs(len3(q) * std::cos(al) - h * std::sin(al))); }
    if (res > tol) return;
    con.ok = true; con.res = res; con.ang = al; con.r = hm * std::tan(al); for (int i = 0; i < 3; ++i) { con.a[i] = a[i]; con.o[i] = v[i] + hm * a[i]; }
    con.flip = sn > 0;  // (an outward normal has n.a = -sin of the half angle)
  }();
  [&] { // a torus? (a ring: the tube thinner than the ring is wide)
    TorusFit T; if (!fitTorus(P, N, T) || !(T.res <= tol)) return;
    if (!(T.r > tol) || !(T.R - T.r > tol)) return;                         // r >= R: a torus that crosses itself - not taken for one
    if (!(T.r <= 5 * T.ext)) return;                                        // a tube far wider than the face: nearly straight across, anything fits
    // the face must bend, both ways, by enough to tell the two radii within the tolerance: round the tube and round the axis
    const double ex0[3] = {std::fabs(T.d[0]) < 0.6 ? 1.0 : 0.0, std::fabs(T.d[0]) < 0.6 ? 0.0 : 1.0, 0}; double ex[3] = {T.d[1] * ex0[2] - T.d[2] * ex0[1], T.d[2] * ex0[0] - T.d[0] * ex0[2], T.d[0] * ex0[1] - T.d[1] * ex0[0]}; { const double l = len3(ex); for (double& x : ex) x /= l; }
    const double ey[3] = {T.d[1] * ex[2] - T.d[2] * ex[1], T.d[2] * ex[0] - T.d[0] * ex[2], T.d[0] * ex[1] - T.d[1] * ex[0]};
    std::vector<double> th, ph; double rhoMin = 1e300, sgn = 0;
    for (size_t k = 0; k < M; ++k) { const double w[3] = {P[k][0] - T.c[0], P[k][1] - T.c[1], P[k][2] - T.c[2]}; const double h = dot3(w, T.d), x = dot3(w, ex), y = dot3(w, ey), rho = std::hypot(x, y);
      th.push_back(std::atan2(y, x)); ph.push_back(std::atan2(h, rho - T.R)); rhoMin = std::min(rhoMin, rho);
      if (rho > 0) { const double q[3] = {w[0] - T.R * (x * ex[0] + y * ey[0]) / rho, w[1] - T.R * (x * ex[1] + y * ey[1]) / rho, w[2] - T.R * (x * ex[2] + y * ey[2]) / rho}; const double lq = len3(q); if (lq > 0) sgn += d3(N[k], q) / lq; } }
    auto span = [](std::vector<double>& a) { std::sort(a.begin(), a.end()); double gap = a.front() + 2 * 3.14159265358979323846 - a.back(); for (size_t i = 1; i < a.size(); ++i) gap = std::max(gap, a[i] - a[i - 1]); return 2 * 3.14159265358979323846 - gap; };
    const double sth = std::min(span(th), 3.14159265358979323846), sph2 = std::min(span(ph), 3.14159265358979323846);
    const double off = std::max(T.res, 1e-12 * T.ext), bendTube = T.r * (1 - std::cos(0.5 * sph2)), bendRing = rhoMin * (1 - std::cos(0.5 * sth));  // (a radius is known up to radius * off / bend)
    if (!(off * T.r <= tol * bendTube) || !(off * T.R <= tol * bendRing)) return;
    if (S.nurbs && (!(isoBend(*S.nurbs, 0) > 1e-6 * T.ext) || !(isoBend(*S.nurbs, 1) > 1e-6 * T.ext))) return;  // straight lines one way: a ruled surface is no torus
    tor.ok = true; tor.res = T.res; tor.r = T.R; tor.r2 = T.r; for (int i = 0; i < 3; ++i) { tor.o[i] = T.c[i]; tor.a[i] = T.d[i]; }
    tor.flip = sgn < 0;  // (the normal of a torus in a file points away from the circle in the middle of the tube)
  }();
  const Cand* best = sph.ok ? &sph : con.ok ? &con : nullptr; int kind = sph.ok ? 2 : 3;
  if (tor.ok && (!best || tor.res < best->res)) { best = &tor; kind = 4; }
  if (!best) return false;
  S.kind = kind; S.type = kind == 2 ? "SPHERICAL_SURFACE (written as a B-spline)" : kind == 3 ? "CONICAL_SURFACE (written as a B-spline)" : "TOROIDAL_SURFACE (written as a B-spline)";
  S.r = best->r; S.r2 = best->r2; S.ang = best->ang; for (int i = 0; i < 3; ++i) { S.o[i] = best->o[i]; S.a[i] = best->a[i]; }
  flip = best->flip;
  return true;
}

struct Builder {
  const File& F; LooseBrep out; double angle = 1;  // radians per unit of plane angle of the file
  std::map<int, int> vmap, emap, cmap, smap; std::map<std::pair<int, int>, int> polyEdge;
  std::vector<std::pair<int, int>> swept;  // (index in out.surfs, entity) of the surfaces of extrusion and of revolution
  explicit Builder(const File& f) : F(f) {
    for (const auto& [id, e] : F.ents) {  // degrees? (a conversion based unit of plane angle)
      bool pa = false, conv = false; for (const Rec& r : e.recs) { pa = pa || r.type == "PLANE_ANGLE_UNIT"; conv = conv || r.type == "CONVERSION_BASED_UNIT"; }
      if (pa && conv) {
        const Rec* c = F.rec(id, "CONVERSION_BASED_UNIT");
        if (c && c->args.size() >= 2 && c->args[1].t == 'r') { const Rec& m = F.first(c->args[1].ref); if (!m.args.empty()) { const double v = numOf(m, 0); if (v > 0 && v < 1) angle = v; } }
      }
    }
  }
  void point(int id, double* p) const { const Rec& r = F.need(id, "CARTESIAN_POINT"); const Par& l = arg(r, 1); if (l.t != 'l') bad("a point without coordinates"); for (int k = 0; k < 3; ++k) p[k] = k < (int)l.l.size() ? l.l[k].num : 0; }
  void dir(int id, double* p) const { const Rec& r = F.need(id, "DIRECTION"); const Par& l = arg(r, 1); if (l.t != 'l') bad("a direction without components"); for (int k = 0; k < 3; ++k) p[k] = k < (int)l.l.size() ? l.l[k].num : 0; }
  void axis(int id, double* o, double* a) const { const Rec& r = F.need(id, "AXIS2_PLACEMENT_3D"); point(refOf(r, 1), o); if (arg(r, 2).t == 'r') dir(arg(r, 2).ref, a); else { a[0] = a[1] = 0; a[2] = 1; } }
  int vertex(int id) {
    auto it = vmap.find(id); if (it != vmap.end()) return it->second;
    const Rec& r = F.need(id, "VERTEX_POINT"); std::array<double, 3> p; point(refOf(r, 1), p.data());
    out.verts.push_back(p); return vmap[id] = (int)out.verts.size() - 1;
  }
  // the half axes of a circle or an ellipse and the direction of the first (LooseCurve::x, ra, rb); left unknown where the file does not give them soundly
  void conic(const Rec& r, LooseCurve& c) const {
    const Rec& ax = F.need(refOf(r, 1), "AXIS2_PLACEMENT_3D"); const double la = len3(c.a); if (!(la > 0)) return;
    double z[3] = {c.a[0] / la, c.a[1] / la, c.a[2] / la}, x[3] = {1, 0, 0};
    if (ax.args.size() > 3 && ax.args[3].t == 'r') { const Rec* dr = F.rec(ax.args[3].ref, "DIRECTION"); if (!dr || dr->args.size() < 2 || dr->args[1].t != 'l') return; for (int k = 0; k < 3; ++k) x[k] = k < (int)dr->args[1].l.size() ? dr->args[1].l[(size_t)k].num : 0; }
    else if (std::fabs(z[0]) > 0.9) { x[0] = 0; x[1] = 1; }
    const double d = dot3(x, z); for (int k = 0; k < 3; ++k) x[k] -= d * z[k];
    const double lx = len3(x); if (!(lx > 1e-9)) return;
    auto num = [&](size_t k, double& v) { if (k >= r.args.size()) return false; const Par& q = r.args[k]; if (q.t == 'n') { v = q.num; return true; } if (q.t == 't' && q.l.size() == 1 && q.l[0].t == 'n') { v = q.l[0].num; return true; } return false; };
    double ra = 0, rb = 0; if (!num(2, ra)) return; rb = ra;
    if (r.type == "ELLIPSE" && !num(3, rb)) return;
    if (!(ra > 0) || !(rb > 0) || !std::isfinite(ra) || !std::isfinite(rb)) return;
    for (int k = 0; k < 3; ++k) c.x[k] = x[k] / lx; c.ra = ra; c.rb = rb;
  }
  int curve(int id) {
    auto it = cmap.find(id); if (it != cmap.end()) return it->second;
    LooseCurve c; int at = id; bool against = false;
    for (int hop = 0; hop < 4; ++hop) {  // (a curve on a surface: its curve in space)
      const Rec& r = F.first(at);
      if (r.type == "SURFACE_CURVE" || r.type == "SEAM_CURVE" || r.type == "INTERSECTION_CURVE") { at = refOf(r, 1); continue; }
      // (a piece of a curve - Rhino writes every arc of a circle so: the curve itself, run the other way where the piece says so)
      if (r.type == "TRIMMED_CURVE") { if (r.args.size() > 4 && r.args[4].t == 'e' && r.args[4].s == "F") against = !against; at = refOf(r, 1); continue; }
      if (r.type == "LINE") { c.kind = 0; point(refOf(r, 1), c.o); const Rec& v = F.need(refOf(r, 2), "VECTOR"); dir(refOf(v, 1), c.a); }
      else if (r.type == "CIRCLE" || r.type == "ELLIPSE") { c.kind = 1; axis(refOf(r, 1), c.o, c.a); conic(r, c); }
      else for (const Rec& q : F.ents.at(at).recs) {  // a B-spline curve or a polyline: its points, which tell which way round the edge runs
        if (q.type.find("B_SPLINE_CURVE") == std::string::npos && q.type != "POLYLINE" && q.type != "BEZIER_CURVE" && q.type != "QUASI_UNIFORM_CURVE" && q.type != "UNIFORM_CURVE") continue;
        for (size_t ai = 0; ai < q.args.size(); ++ai) { const Par& a = q.args[ai]; if (a.t == 'l' && !a.l.empty() && a.l[0].t == 'r' && c.guide.empty()) { for (const Par& pp : a.l) { std::array<double, 3> g; point(pp.ref, g.data()); c.guide.push_back(g); } c.kind = 2; if (ai > 0 && q.args[ai - 1].t == 'n') c.deg = (int)q.args[ai - 1].num; } }
      }
      if (c.kind == 2) for (const Rec& q : F.ents.at(at).recs) {  // (its knots and weights, for those who want points of the curve)
        std::vector<const Par*> nums; for (const Par& a : q.args) if (a.t == 'l' && !a.l.empty() && a.l[0].t == 'n') nums.push_back(&a);
        if (q.type == "B_SPLINE_CURVE_WITH_KNOTS" && nums.size() >= 2 && nums[0]->l.size() == nums[1]->l.size()) { c.knots.clear(); for (size_t i = 0; i < nums[1]->l.size(); ++i) for (int m = 0; m < (int)nums[0]->l[i].num; ++m) c.knots.push_back(nums[1]->l[i].num); }
        if (q.type == "RATIONAL_B_SPLINE_CURVE" && nums.size() == 1) { c.w.clear(); for (const Par& x : nums[0]->l) c.w.push_back(x.num); }
      }
      if (c.kind == 2 && (c.deg < 1 || c.deg > 7 || c.knots.size() != c.guide.size() + (size_t)c.deg + 1 || (!c.w.empty() && c.w.size() != c.guide.size()))) { c.deg = 0; c.knots.clear(); c.w.clear(); }
      break;
    }
    if (against) { for (int k = 0; k < 3; ++k) c.a[k] = -c.a[k]; std::reverse(c.guide.begin(), c.guide.end()); std::reverse(c.w.begin(), c.w.end()); std::reverse(c.knots.begin(), c.knots.end()); for (double& k : c.knots) k = -k; }
    out.curves.push_back(c); return cmap[id] = (int)out.curves.size() - 1;
  }
  int surface(int id) {
    auto it = smap.find(id); if (it != smap.end()) return it->second;
    LooseSurface s; const Rec& r = F.first(id); s.type = r.type;
    if (r.type == "PLANE") { s.kind = 0; axis(refOf(r, 1), s.o, s.a); }
    else if (r.type == "CYLINDRICAL_SURFACE") { s.kind = 1; axis(refOf(r, 1), s.o, s.a); s.r = numOf(r, 2); }
    else if (r.type == "SPHERICAL_SURFACE") { s.kind = 2; axis(refOf(r, 1), s.o, s.a); s.r = numOf(r, 2); }
    else if (r.type == "CONICAL_SURFACE") { s.kind = 3; axis(refOf(r, 1), s.o, s.a); s.r = numOf(r, 2); s.ang = numOf(r, 3) * angle; }
    else if (r.type == "TOROIDAL_SURFACE") { s.kind = 4; axis(refOf(r, 1), s.o, s.a); s.r = numOf(r, 2); s.r2 = numOf(r, 3); }
    else if (r.type == "SURFACE_OF_LINEAR_EXTRUSION" || r.type == "SURFACE_OF_REVOLUTION") swept.push_back({(int)out.surfs.size(), id});  // (made a B-spline surface by finishSwept, once the faces on it are known)
    else { Nurbs nb; if (parseNurbs(F, id, [&](int pid, double* q) { point(pid, q); }, nb)) { s.type = "B_SPLINE_SURFACE"; sampleNurbs(nb, s.pts, s.nrm); s.nurbs = std::make_shared<const Nurbs>(std::move(nb)); } }
    out.surfs.push_back(s); return smap[id] = (int)out.surfs.size() - 1;
  }
  int edge(int id) {
    auto it = emap.find(id); if (it != emap.end()) return it->second;
    const Rec& r = F.need(id, "EDGE_CURVE"); LooseEdge e; e.v0 = vertex(refOf(r, 1)); e.v1 = vertex(refOf(r, 2)); e.curve = curve(refOf(r, 3)); e.same = flagOf(r, 4);
    out.edges.push_back(e); return emap[id] = (int)out.edges.size() - 1;
  }
  void face(int id, int shell, bool flip) {
    const Rec* r = F.rec(id, "ADVANCED_FACE"); if (!r) r = F.rec(id, "FACE_SURFACE");
    LooseBFace f; f.shell = shell;
    const Par* bounds = nullptr;
    if (r) { bounds = &arg(*r, 1); f.surf = surface(refOf(*r, 2)); f.same = flagOf(*r, 3); }
    else if (const Rec* q = F.rec(id, "FACE")) { bounds = &arg(*q, 1); f.surf = -2; }  // a face of a faceted B-rep: its plane is that of its corners
    else bad("entity #" + std::to_string(id) + " should be a face but is a " + F.first(id).type);
    if (bounds->t != 'l') bad("a face without bounds");
    for (const Par& b : bounds->l) {
      if (b.t != 'r') bad("a bound of a face should be a reference");
      const Rec* fb = F.rec(b.ref, "FACE_OUTER_BOUND"); if (!fb) fb = &F.need(b.ref, "FACE_BOUND");
      const bool orient = flagOf(*fb, 2); const int lid = refOf(*fb, 1); const Rec& lr = F.first(lid);
      std::vector<LooseUse> loop;
      if (lr.type == "VERTEX_LOOP") continue;  // a point as a bound: no bound at all
      if (lr.type == "EDGE_LOOP") {
        const Par& l = arg(lr, 1); if (l.t != 'l') bad("a loop without edges");
        for (const Par& oe : l.l) { const Rec& o = F.need(oe.ref, "ORIENTED_EDGE"); loop.push_back({edge(refOf(o, 3)), flagOf(o, 4)}); }
      } else if (lr.type == "POLY_LOOP") {
        const Par& l = arg(lr, 1); if (l.t != 'l' || l.l.size() < 3) bad("a polygon with fewer than 3 corners");
        std::vector<int> vs;
        for (const Par& pp : l.l) { auto vi = vmap.find(-pp.ref - 1); if (vi == vmap.end()) { std::array<double, 3> p; point(pp.ref, p.data()); out.verts.push_back(p); vi = vmap.emplace(-pp.ref - 1, (int)out.verts.size() - 1).first; } vs.push_back(vi->second); }
        for (size_t k = 0; k < vs.size(); ++k) {
          const int a = vs[k], c = vs[(k + 1) % vs.size()]; const auto key = std::make_pair(std::min(a, c), std::max(a, c)); auto ei = polyEdge.find(key);
          if (ei == polyEdge.end()) { LooseEdge e; e.v0 = key.first; e.v1 = key.second; e.curve = -2; out.edges.push_back(e); ei = polyEdge.emplace(key, (int)out.edges.size() - 1).first; }
          loop.push_back({ei->second, a == key.first});
        }
      } else bad("a bound of a face is a " + lr.type + ": not taken in");
      if (!orient) { std::reverse(loop.begin(), loop.end()); for (LooseUse& u : loop) u.fwd = !u.fwd; }
      f.loops.push_back(std::move(loop));
    }
    if (flip) { f.same = !f.same; for (auto& l : f.loops) { std::reverse(l.begin(), l.end()); for (LooseUse& u : l) u.fwd = !u.fwd; } }
    out.faces.push_back(std::move(f));
  }
  // A curve pushed along a direction (SURFACE_OF_LINEAR_EXTRUSION) or turned about an axis (SURFACE_OF_REVOLUTION) is
  // written as the B-spline surface it is - degree of the curve x 1, or 2 x degree of the curve with the circle as four
  // rational arcs between rational points of the unit circle (so that the whole-surface ways get rational data) - and
  // from there on it is what a B-spline surface of a file is: a plane, cylinder, cone, sphere or torus where it is one
  // within the tolerance, a free-form surface otherwise. The curve: a B-spline curve with knots, a circle, an ellipse;
  // a line gives the plane, cylinder or cone itself (a hyperboloid where it is askew to the axis). The surface of the
  // file has no end along the extrusion: it is cut where the corners of its faces are. Left as it was (and so
  // refused): any other curve, a curve that crosses the axis in a plane through the axis (the surface would cover
  // itself, one sheet inside out), a line at a right angle to the axis.
  // To be called when all shells are in (readStep does).
  void finishSwept() {
    for (const auto& sw : swept) { try { sweptNurbs(sw.first, sw.second); } catch (const BoolError&) {} }
    swept.clear();
  }
  void sweptNurbs(int si, int id) {
    typedef std::array<double, 3> D3;
    auto sub = [](const D3& a, const D3& b) { return D3{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }; auto add = [](const D3& a, const D3& b) { return D3{a[0] + b[0], a[1] + b[1], a[2] + b[2]}; };
    auto mul = [](const D3& a, double t) { return D3{a[0] * t, a[1] * t, a[2] * t}; }; auto dot = [](const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    auto cross = [](const D3& a, const D3& b) { return D3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }; auto len = [&](const D3& a) { return std::sqrt(dot(a, a)); };
    const Rec& r = F.first(id); const bool rev = r.type == "SURFACE_OF_REVOLUTION"; D3 o = {0, 0, 0}, d = {0, 0, 1};
    if (rev) { const Rec& ax = F.need(refOf(r, 2), "AXIS1_PLACEMENT"); point(refOf(ax, 1), o.data()); if (ax.args.size() > 2 && ax.args[2].t == 'r') dir(ax.args[2].ref, d.data()); }
    else { const Rec& v = F.need(refOf(r, 2), "VECTOR"); dir(refOf(v, 1), d.data()); }
    { const double l = len(d); if (!(l > 0) || !std::isfinite(l)) return; d = mul(d, 1 / l); }
    std::vector<D3> vs; for (const LooseBFace& f : out.faces) if (f.surf == si) for (const auto& l : f.loops) for (const LooseUse& u : l) { vs.push_back(out.verts[(size_t)out.edges[(size_t)u.edge].v0]); vs.push_back(out.verts[(size_t)out.edges[(size_t)u.edge].v1]); }
    if (vs.empty()) return;
    double size = 0; { D3 lo = vs[0], hi = vs[0]; for (const D3& v : vs) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], v[k]); hi[k] = std::max(hi[k], v[k]); } size = len(sub(hi, lo)); }
    // ---- the curve: its control points, weights, degree and knots
    std::vector<D3> G; std::vector<double> W, K; int deg = 0;
    static const double tx[9] = {1, 1, -7.0 / 25, -1, -1, -1, 7.0 / 25, 1, 1}, ty[9] = {0, 4.0 / 3, 24.0 / 25, 3.0 / 4, 0, -4.0 / 3, -24.0 / 25, -3.0 / 4, 0}, tw[9] = {1, 0.6, 1, 0.8, 1, 0.6, 1, 0.8, 1};  // the unit circle: arcs between (1, 0), (-7/25, 24/25), (-1, 0), (7/25, -24/25)
    static const double tk[12] = {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4};
    int at = refOf(r, 1); bool against = false; const Rec* g = nullptr;
    for (int hop = 0; hop < 6 && !g; ++hop) {
      const Rec& q = F.first(at);
      if (q.type == "SURFACE_CURVE" || q.type == "SEAM_CURVE" || q.type == "INTERSECTION_CURVE") { at = refOf(q, 1); continue; }
      if (q.type == "TRIMMED_CURVE") { if (q.args.size() > 4 && q.args[4].t == 'e' && q.args[4].s == "F") against = !against; at = refOf(q, 1); continue; }
      g = &q;
    }
    if (!g) return;
    if (g->type == "LINE") {
      // A line has no ends, and the faces need not tell where it ends (a cone from its apex to one circle has one
      // corner): pushed, it is the plane it is; turned about an axis it is parallel to or meets, the cylinder or the
      // cone it is - exactly, no B-spline between. flipped: the normal of the swept surface (along the first
      // parameter x along the second) is against the normal that kind has in a file.
      D3 p, l; point(refOf(*g, 1), p.data()); const Rec& v = F.need(refOf(*g, 2), "VECTOR"); dir(refOf(v, 1), l.data());
      { const double ll = len(l); if (!(ll > 0) || !std::isfinite(ll)) return; l = mul(l, (against ? -1 : 1) / ll); }
      for (int k = 0; k < 3; ++k) if (!std::isfinite(p[k])) return;
      const double c = dot(l, d); const D3 n = cross(l, d); const double sinA = len(n);
      LooseSurface& S = out.surfs[(size_t)si];
      auto flipFaces = [&] { for (LooseBFace& f : out.faces) if (f.surf == si) f.same = !f.same; };
      if (!rev) { if (!(sinA > 1e-9)) return; S.kind = 0; S.type = "PLANE"; for (int k = 0; k < 3; ++k) { S.o[k] = p[k]; S.a[k] = n[k] / sinA; } return; }
      const D3 w = sub(p, o), wp = sub(w, mul(d, dot(w, d)));  // (from the axis to the line's point, at a right angle to the axis)
      if (!(sinA > 1e-12)) {  // parallel to the axis: a cylinder
        const double rad = len(wp); if (!(rad > 1e-12 * (size + len(w)))) return;
        S.kind = 1; S.type = "CYLINDRICAL_SURFACE"; S.r = rad; for (int k = 0; k < 3; ++k) { S.o[k] = o[k] + d[k] * dot(w, d); S.a[k] = d[k]; }
        if (c < 0) flipFaces(); return;
      }
      if (!(std::fabs(c) > 1e-9)) return;  // at a right angle to the axis: a plane covered from both sides of the axis, one sheet turned over - which one the face is on, the file does not say
      const double skew = std::fabs(dot(w, n)) / sinA;
      if (!(skew > 1e-9 * (size + len(w)))) {  // meets the axis: a cone, the half of it on which the corners of its faces are
        const D3 lp = sub(l, mul(d, c)); const double ta = -dot(wp, lp) / dot(lp, lp); const D3 apex = add(p, mul(l, ta));
        double hmax = 0; int sg = 0; for (const D3& x : vs) { const double h = dot(sub(x, apex), d); if (std::fabs(h) <= 1e-9 * size) continue; const int sx = h > 0 ? 1 : -1; if (sg && sx != sg) return; sg = sx; hmax = std::max(hmax, std::fabs(h)); }
        if (!sg) return;
        S.kind = 3; S.type = "CONICAL_SURFACE"; S.ang = std::atan2(sinA, std::fabs(c)); S.r = hmax * std::tan(S.ang); for (int k = 0; k < 3; ++k) { S.a[k] = sg * d[k]; S.o[k] = apex[k] + sg * d[k] * hmax; }
        if (c < 0) flipFaces(); return;
      }
      // askew to the axis: a hyperboloid, free-form - between the heights of the corners of its faces
      double t0 = 1e300, t1 = -1e300; for (const D3& x : vs) { const double sv = dot(sub(x, p), d) / c; t0 = std::min(t0, sv); t1 = std::max(t1, sv); }
      if (!(t1 - t0 > 1e-12 * size)) return;
      G = {add(p, mul(l, t0)), add(p, mul(l, t1))}; W = {1, 1}; K = {0, 0, 1, 1}; deg = 1;
    } else if (g->type == "CIRCLE" || g->type == "ELLIPSE") {
      const Rec& ax = F.need(refOf(*g, 1), "AXIS2_PLACEMENT_3D"); D3 c, z, x = {1, 0, 0}; axis(refOf(*g, 1), c.data(), z.data());
      { const double l = len(z); if (!(l > 0)) return; z = mul(z, 1 / l); }
      if (ax.args.size() > 3 && ax.args[3].t == 'r') dir(ax.args[3].ref, x.data()); else if (std::fabs(z[0]) > 0.9) x = {0, 1, 0};
      x = sub(x, mul(z, dot(x, z))); { const double l = len(x); if (!(l > 1e-9)) return; x = mul(x, 1 / l); }
      D3 y = cross(z, x); if (against) y = mul(y, -1);
      const double ra = numOf(*g, 2), rb = g->type == "ELLIPSE" ? numOf(*g, 3) : ra; if (!(ra > 0) || !(rb > 0)) return;
      for (int i = 0; i < 9; ++i) { G.push_back(add(c, add(mul(x, ra * tx[i]), mul(y, rb * ty[i])))); W.push_back(tw[i]); }
      K.assign(tk, tk + 12); deg = 2;
    } else {
      const LooseCurve c = out.curves[(size_t)curve(refOf(r, 1))];
      if (c.kind != 2 || c.deg < 1 || c.guide.size() < 2) return;  // (not a B-spline curve with knots)
      G = c.guide; W = c.w.empty() ? std::vector<double>(G.size(), 1.0) : c.w; K = c.knots; deg = c.deg;
      for (size_t i = 1; i < K.size(); ++i) if (!(K[i] >= K[i - 1])) return;
      for (double w : W) if (!(w > 0)) return;
    }
    const int N = (int)G.size(); if ((int)K.size() != N + deg + 1 || !(K[(size_t)N] > K[(size_t)deg])) return;
    for (const D3& x : G) for (int k = 0; k < 3; ++k) if (!std::isfinite(x[k])) return;
    Nurbs nb; auto put = [&](size_t i, const D3& x, double w) { nb.cp[i] = {x[0] * w, x[1] * w, x[2] * w, w}; nb.xyz[i] = x; nb.w[i] = w; };
    if (!rev) {
      double x0 = 1e300, x1 = -1e300, p0 = 1e300, p1 = -1e300;
      for (const D3& x : vs) { const double h = dot(x, d); x0 = std::min(x0, h); x1 = std::max(x1, h); }
      for (const D3& x : G) { const double h = dot(x, d); p0 = std::min(p0, h); p1 = std::max(p1, h); }
      const double v0 = x0 - p1, v1 = x1 - p0; if (!(v1 - v0 > 1e-12 * size)) return;
      nb.du = deg; nb.nu = N; nb.ku = K; nb.dv = 1; nb.nv = 2; nb.kv = {0, 0, 1, 1}; nb.cp.resize((size_t)N * 2); nb.xyz.resize((size_t)N * 2); nb.w.resize((size_t)N * 2);
      for (int i = 0; i < N; ++i) { put((size_t)i * 2, add(G[(size_t)i], mul(d, v0)), W[(size_t)i]); put((size_t)i * 2 + 1, add(G[(size_t)i], mul(d, v1)), W[(size_t)i]); }
    } else {
      // does the curve cross the axis in a plane through the axis? (points of the curve, by their side of the axis in that plane)
      { std::vector<D3> q; for (int i = 0; i <= 64; ++i) { const double t = K[(size_t)deg] + (K[(size_t)N] - K[(size_t)deg]) * i / 64; int span; double B8[8]; Nurbs::basis(K, deg, N, t, span, B8); double h[4] = {0, 0, 0, 0};
          for (int a = 0; a <= deg; ++a) { const size_t j = (size_t)(span - deg + a); for (int k = 0; k < 3; ++k) h[k] += B8[a] * W[j] * G[j][(size_t)k]; h[3] += B8[a] * W[j]; }
          const D3 x = {h[0] / h[3], h[1] / h[3], h[2] / h[3]}, w = sub(x, o); q.push_back(sub(w, mul(d, dot(w, d)))); }
        size_t far = 0; for (size_t i = 1; i < q.size(); ++i) if (len(q[i]) > len(q[far])) far = i;
        const double reach = len(q[far]); if (!(reach > 1e-12 * size) || !(reach > 0)) return;  // (the curve lies on the axis)
        const D3 e = mul(q[far], 1 / reach); bool flat = true; double lo = 0, hi = 0;
        for (const D3& x : q) { const double sd = dot(x, e); if (len(sub(x, mul(e, sd))) > 1e-9 * reach) flat = false; lo = std::min(lo, sd); hi = std::max(hi, sd); }
        if (flat && lo < -1e-9 * reach) return; }
      nb.du = 2; nb.nu = 9; nb.ku.assign(tk, tk + 12); nb.dv = deg; nb.nv = N; nb.kv = K; nb.cp.resize((size_t)9 * N); nb.xyz.resize((size_t)9 * N); nb.w.resize((size_t)9 * N);
      for (int j = 0; j < N; ++j) { const D3 P = G[(size_t)j], O = add(o, mul(d, dot(sub(P, o), d))), e1 = sub(P, O), e2 = cross(d, e1);
        for (int i = 0; i < 9; ++i) put((size_t)i * N + j, add(O, add(mul(e1, tx[i]), mul(e2, ty[i]))), W[(size_t)j] * tw[i]); }
    }
    LooseSurface& S = out.surfs[(size_t)si]; std::vector<std::array<double, 3>> pts, nrm; sampleNurbs(nb, pts, nrm);
    if (pts.size() < 6) return;  // (no surface: a curve along the direction, or on the axis)
    for (const auto& x : pts) for (int k = 0; k < 3; ++k) if (!std::isfinite(x[(size_t)k])) return;
    S.pts = std::move(pts); S.nrm = std::move(nrm); S.nurbs = std::make_shared<const Nurbs>(std::move(nb));
  }
  void shell(int id, int index) {
    bool flip = false;
    if (const Rec* o = F.rec(id, "ORIENTED_CLOSED_SHELL")) { flip = !flagOf(*o, 3); id = refOf(*o, 2); }
    const Rec* r = F.rec(id, "CLOSED_SHELL"); if (!r) bad("entity #" + std::to_string(id) + " should be a closed shell but is a " + F.first(id).type + " (open shells and surface models are not solids)");
    const Par& l = arg(*r, 1); if (l.t != 'l') bad("a shell without faces");
    for (const Par& f : l.l) face(f.ref, index, flip);
  }
};
}  // namespace step_detail

// The solids of a STEP file (MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS, FACETED_BREP), each in the coordinates in which the
// file gives it (placements of parts in an assembly are not applied).
// placed = true: every solid once for each place where the assembly structure of the file uses its part, moved there
// (in doubles, before anything is made exact: the placed solid is healed like any other). placed = false: each solid
// once, in the coordinates of its own part.
inline std::vector<LooseBrep> readStep(const std::string& text, bool placed = false) {
  using namespace step_detail;
  const File F = parse(text); std::vector<LooseBrep> out;
  StepLength anyLength; const std::map<int, StepLength> lengths = lengthsOfItems(F, anyLength);
  // ---- the assembly structure: representations, which of them are one and the same, and how a part sits in its parent
  struct M34 { double m[3][4]; };
  auto ident = [] { M34 r{}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 4; ++j) r.m[i][j] = i == j; return r; };
  auto mul = [](const M34& a, const M34& b) { M34 r{}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 4; ++j) { double v = j == 3 ? a.m[i][3] : 0; for (int k = 0; k < 3; ++k) v += a.m[i][k] * b.m[k][j]; r.m[i][j] = v; } return r; };
  std::map<int, int> repOfItem, repUf; std::map<int, std::vector<int>> repsOfItem;  // (an item may stand in several representations)
  std::map<int, std::vector<std::pair<int, M34>>> parents;  // child representation -> (parent, child-to-parent)
  std::function<int(int)> rfind = [&](int x) { auto it = repUf.find(x); if (it == repUf.end() || it->second == x) return x; return it->second = rfind(it->second); };
  if (placed) {
    std::map<int, int> pdOfRep;
    auto frame = [&](int id, M34& fr) {
      const Rec* r = F.rec(id, "AXIS2_PLACEMENT_3D"); if (!r) return false;
      Builder b(F); double o[3], z[3], x[3] = {1, 0, 0}; b.axis(id, o, z); if (arg(*r, 3).t == 'r') b.dir(arg(*r, 3).ref, x);
      const double lz = len3(z); for (double& v : z) v /= lz; const double dx = dot3(x, z); for (int k = 0; k < 3; ++k) x[k] -= dx * z[k]; const double lx = len3(x); if (!(lx > 1e-9)) return false; for (double& v : x) v /= lx;
      const double y[3] = {z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0]};
      for (int i = 0; i < 3; ++i) { fr.m[i][0] = x[i]; fr.m[i][1] = y[i]; fr.m[i][2] = z[i]; fr.m[i][3] = o[i]; }
      return true; };
    auto inverse = [](const M34& a) { M34 r{}; for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) r.m[i][j] = a.m[j][i]; r.m[i][3] = -(a.m[0][i] * a.m[0][3] + a.m[1][i] * a.m[1][3] + a.m[2][i] * a.m[2][3]); } return r; };
    for (const auto& [id, e] : F.ents) for (const Rec& r : e.recs) {
      if (r.type.find("SHAPE_REPRESENTATION") != std::string::npos && r.type.find("RELATIONSHIP") == std::string::npos && r.args.size() >= 2 && r.args[1].t == 'l') for (const Par& it : r.args[1].l) if (it.t == 'r') { repOfItem[it.ref] = id; repsOfItem[it.ref].push_back(id); }
      if (r.type == "SHAPE_REPRESENTATION_RELATIONSHIP" && e.recs.size() == 1 && r.args.size() >= 4 && r.args[2].t == 'r' && r.args[3].t == 'r') repUf[rfind(r.args[2].ref)] = rfind(r.args[3].ref);
      if (r.type == "SHAPE_DEFINITION_REPRESENTATION" && r.args.size() >= 2 && r.args[0].t == 'r' && r.args[1].t == 'r') { const Rec* pds = F.rec(r.args[0].ref, "PRODUCT_DEFINITION_SHAPE"); if (pds && pds->args.size() >= 3 && pds->args[2].t == 'r' && F.rec(pds->args[2].ref, "PRODUCT_DEFINITION")) pdOfRep[r.args[1].ref] = pds->args[2].ref; }
    }
    for (const auto& [id, e] : F.ents) {
      const Rec* cd = F.rec(id, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"); if (!cd || cd->args.size() < 2 || cd->args[0].t != 'r' || cd->args[1].t != 'r') continue;
      const Rec* rr = F.rec(cd->args[0].ref, "REPRESENTATION_RELATIONSHIP"); const Rec* wt = F.rec(cd->args[0].ref, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"); const Rec* pds = F.rec(cd->args[1].ref, "PRODUCT_DEFINITION_SHAPE");
      if (!rr || !wt || !pds || rr->args.size() < 4 || wt->args.empty() || wt->args[0].t != 'r' || pds->args.size() < 3 || pds->args[2].t != 'r') continue;
      const Rec* use = F.rec(pds->args[2].ref, "NEXT_ASSEMBLY_USAGE_OCCURRENCE"); const Rec* idt = F.rec(wt->args[0].ref, "ITEM_DEFINED_TRANSFORMATION");
      if (!use || !idt || use->args.size() < 5 || use->args[4].t != 'r' || idt->args.size() < 4) continue;
      const int r1 = rr->args[2].ref, r2 = rr->args[3].ref, childPd = use->args[4].ref;
      // which of the two representations is the part that is placed: the one of the product the usage names as the component
      int child = -1; { auto a = pdOfRep.find(r1), b = pdOfRep.find(r2); if (a != pdOfRep.end() && a->second == childPd) child = r1; else if (b != pdOfRep.end() && b->second == childPd) child = r2; }
      if (child < 0) bad("the assembly structure cannot be followed (a usage whose part has no representation)");
      const int parent = child == r1 ? r2 : r1; int a1 = idt->args[2].ref, a2 = idt->args[3].ref;
      { auto in = [&](int item, int rp) { const auto w = repsOfItem.find(item); return w != repsOfItem.end() && std::find(w->second.begin(), w->second.end(), rp) != w->second.end(); };
        const bool p1 = in(a1, parent), p2 = in(a2, parent), c2 = in(a2, child); if ((p1 && !p2) || (c2 && !p2 && !p1)) std::swap(a1, a2); }  // a2: where the part goes, in the parent; a1: the same frame in the part (often the origin, an item of some other representation)
      M34 fc, fp; if (!frame(a1, fc) || !frame(a2, fp)) bad("the assembly structure cannot be followed (a placement that is not an axis placement)");
      parents[rfind(child)].push_back({parent, mul(fp, inverse(fc))});
    }
  }
  std::function<std::vector<M34>(int, int)> placesOf = [&](int rp, int depth) {
    std::vector<M34> r; const auto it = parents.find(rfind(rp));
    if (it == parents.end() || depth > 32) { r.push_back(ident()); return r; }
    for (const auto& [par, m] : it->second) for (const M34& t : placesOf(par, depth + 1)) r.push_back(mul(t, m));
    return r; };
  auto moved = [](LooseBrep b, const M34& t) {
    auto pt = [&](double* p) { double q[3]; for (int i = 0; i < 3; ++i) q[i] = t.m[i][0] * p[0] + t.m[i][1] * p[1] + t.m[i][2] * p[2] + t.m[i][3]; for (int i = 0; i < 3; ++i) p[i] = q[i]; };
    auto dr = [&](double* p) { double q[3]; for (int i = 0; i < 3; ++i) q[i] = t.m[i][0] * p[0] + t.m[i][1] * p[1] + t.m[i][2] * p[2]; for (int i = 0; i < 3; ++i) p[i] = q[i]; };
    for (auto& v : b.verts) pt(v.data());
    for (auto& c : b.curves) { pt(c.o); dr(c.a); dr(c.x); for (auto& g : c.guide) pt(g.data()); }
    for (auto& sf : b.surfs) { pt(sf.o); dr(sf.a); for (auto& g : sf.pts) pt(g.data()); for (auto& g : sf.nrm) dr(g.data()); }
    return b; };
  for (const auto& [id, e] : F.ents) {
    const Rec* solid = nullptr; const Rec* voids = nullptr;
    for (const Rec& r : e.recs) { if (r.type == "MANIFOLD_SOLID_BREP" || r.type == "FACETED_BREP" || (r.type == "BREP_WITH_VOIDS" && r.args.size() >= 3)) solid = &r; if (r.type == "BREP_WITH_VOIDS") voids = &r; }
    if (!solid) continue;
    Builder b(F); if (!solid->args.empty() && solid->args[0].t == 's') b.out.name = solid->args[0].s;
    { const auto lu = lengths.find(id); b.out.length = lu != lengths.end() ? lu->second : anyLength; }
    b.shell(refOf(*solid, 1), 0);
    if (voids) { const Par& l = voids->args.back(); if (l.t == 'l') { int k = 1; for (const Par& v : l.l) b.shell(v.ref, k++); } }
    b.finishSwept();
    // faces of a faceted B-rep carry no surface: the plane of their corners
    for (LooseBFace& f : b.out.faces) if (f.surf == -2) {
      double n[3] = {0, 0, 0}, c[3] = {0, 0, 0}; size_t cnt = 0;
      auto from = [&](const LooseUse& u) { return b.out.verts[u.fwd ? b.out.edges[u.edge].v0 : b.out.edges[u.edge].v1]; };
      for (const auto& l : f.loops) for (const LooseUse& u : l) { const auto p = from(u); for (int a = 0; a < 3; ++a) c[a] += p[a]; ++cnt; }
      if (!cnt) bad("a face without corners"); for (int a = 0; a < 3; ++a) c[a] /= (double)cnt;
      for (const auto& l : f.loops) for (size_t i = 0; i < l.size(); ++i) { const auto p = from(l[i]), r = from(l[(i + 1) % l.size()]); n[0] += (p[1] - r[1]) * (p[2] + r[2] - 2 * c[2]); n[1] += (p[2] - r[2]) * (p[0] + r[0] - 2 * c[0]); n[2] += (p[0] - r[0]) * (p[1] + r[1] - 2 * c[1]); }
      LooseSurface s; s.kind = 0; s.type = "PLANE"; for (int a = 0; a < 3; ++a) { s.o[a] = c[a]; s.a[a] = n[a]; }
      b.out.surfs.push_back(s); f.surf = (int)b.out.surfs.size() - 1; f.same = true;
    }
    if (!placed) { out.push_back(std::move(b.out)); continue; }
    std::vector<M34> places;  // through whichever of its representations is used in the assembly
    { const auto ri = repsOfItem.find(id); if (ri != repsOfItem.end()) for (int rp : ri->second) if (parents.count(rfind(rp))) { for (const M34& t : placesOf(rp, 0)) places.push_back(t); break; } }
    if (places.empty()) places.push_back(ident());
    for (const M34& t : places) out.push_back(moved(b.out, t));
  }
  if (out.empty()) bad("the file holds no solid (no MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS or FACETED_BREP)");
  return out;
}

// ---- the tolerance to read a file with, when the caller has none of his own.
// healBrep's tolerance is a length in the units of the file, and one fixed number does not fit every file: 1e-5 is a
// hundredth of a millimetre in a file in metres (a part of 30 mm: 3e-4 of its size, and the volume read moves by up to
// a few per cent), and a hundredth of a micron in a file in millimetres. The rule:
//   tolerance = rel * (the diagonal of the box around the vertices of the solid), rel = 1e-6 by default,
//   but never tighter than the uncertainty the file states for itself (UNCERTAINTY_MEASURE_WITH_UNIT) - as long as
//   that statement is believable: larger than 1e-3 of the size, or smaller than 1e-12 of it, it says nothing about the
//   numbers in the file (real files state 1e-17, or 0.05) and is not used.
inline double stepUncertainty(const std::string& text) {  // the smallest length uncertainty the file states (0: none)
  double best = 0; size_t at = 0;
  while ((at = text.find("UNCERTAINTY_MEASURE_WITH_UNIT", at)) != std::string::npos) {
    at += 29; const size_t lm = text.find("LENGTH_MEASURE", at), end = text.find(';', at);
    if (lm == std::string::npos || end == std::string::npos || lm > end) continue;
    const size_t open = text.find('(', lm); if (open == std::string::npos || open > end) continue;
    char* e = nullptr; const double v = std::strtod(text.c_str() + open + 1, &e);
    if (e != text.c_str() + open + 1 && std::isfinite(v) && v > 0 && (best == 0 || v < best)) best = v;
  }
  return best;
}
// The size of a solid of a file: the diagonal of the box around its vertices, or the largest diameter of its surfaces
// (a ball or a whole cylinder has few vertices). 0: neither says anything; byCurves then has the size of the box
// around the circles and the free-form curves of its edges (0: nothing at all).
// The radius a file gives a cone is the one at its placement, which need not be on the solid (writeStep puts it at the
// distance 1 from the tip, whatever the size of the solid): it counts as it always did unless the rest - the vertices
// and the other surfaces, or the curves when those say nothing - says the solid is smaller than 1/64; then the rest
// alone is the size. (A cone of the size 6e-5 was read with a tolerance of 1.6 % of its size, and its volume came out
// 1.2 % off; at 4e-6 it was refused - tests_scale, docs/DECISIONS.md 2026-12-08. A solid of the size 1/64 and more
// keeps the size, and so the tolerance, it had.)
inline double looseSize(const LooseBrep& b, double* byCurves = nullptr) {
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (const auto& p : b.verts) for (int a = 0; a < 3; ++a) if (std::isfinite(p[a])) { lo[a] = std::min(lo[a], p[a]); hi[a] = std::max(hi[a], p[a]); }
  double size = 0; for (int a = 0; a < 3; ++a) if (hi[a] > lo[a]) size += (hi[a] - lo[a]) * (hi[a] - lo[a]);
  size = std::sqrt(size); double rest = size;
  for (const LooseSurface& S : b.surfs) { size = std::max(size, 2 * S.r); if (S.kind != 3) rest = std::max(rest, 2 * S.r); }  // (a ball or a whole cylinder has few vertices)
  double curves = 0;
  if (byCurves || rest < size) {
    for (const LooseCurve& C : b.curves) {
      const double r = C.kind == 1 ? std::max(C.ra, C.rb) : 0;
      if (C.kind == 1 && r > 0 && std::isfinite(r)) for (int a = 0; a < 3; ++a) if (std::isfinite(C.o[a])) { lo[a] = std::min(lo[a], C.o[a] - r); hi[a] = std::max(hi[a], C.o[a] + r); }
      for (const auto& g : C.guide) for (int a = 0; a < 3; ++a) if (std::isfinite(g[a])) { lo[a] = std::min(lo[a], g[a]); hi[a] = std::max(hi[a], g[a]); }
    }
    double s2 = 0; for (int a = 0; a < 3; ++a) if (hi[a] > lo[a]) s2 += (hi[a] - lo[a]) * (hi[a] - lo[a]);
    curves = std::sqrt(s2); if (byCurves) *byCurves = curves;
  }
  if (rest < size) { const double est = rest > 0 ? rest : curves; if (est > 0 && est < 1.0 / 64) return rest; }
  return size;
}
inline double readerTolerance(const LooseBrep& b, double stated = 0, double rel = 1e-6) {
  double byCurves = 0, size = looseSize(b, &byCurves);
  if (!(size > 0)) {
    // No vertex and no radius: the size of the circles of the edges, when that is below 1/64 (it was 1e-6 whatever the
    // size, and a solid of the size 1/64 and more keeps that).
    if (!(byCurves > 0) || byCurves >= 1.0 / 64) return 1e-6;
    size = byCurves;
  }
  double tol = rel * size;
  if (stated >= 1e-12 * size && stated <= 1e-3 * size) tol = std::max(tol, stated);
  return tol;
}

namespace step_detail {
struct XSurf { int kind = -1; Plane pl; Cylinder cy; Sphere sp; Cone co; Torus to; int idx = -1; };
inline void toD(const V3& v, double* d) { for (int k = 0; k < 3; ++k) d[k] = v[k].toDouble(); }
// planes through the curve in which two curved surfaces meet, where such planes are rational
inline std::vector<Plane> sharedPlanes(const XSurf& A, const XSurf& B) {
  std::vector<Plane> out;
  auto onAxis = [](const V3& p, const V3& c, const V3& a) { return isZero(cross(p - c, a)); };
  if (A.kind > B.kind) return sharedPlanes(B, A);
  if (A.kind == 1 && B.kind == 1) {
    if (isZero(cross(A.cy.a, B.cy.a))) { if (!onAxis(B.cy.c, A.cy.c, A.cy.a)) out.push_back(radicalPlane(A.cy, B.cy)); }
    else if (A.cy.r2 == B.cy.r2) {
      // two cylinders of one radius whose axes cross (rounded edges meeting in a corner): they meet in two ellipses,
      // in the two planes through the crossing point that halve the angles between the axes
      const V3 w = cross(A.cy.a, B.cy.a), dc = B.cy.c - A.cy.c; Q s;
      if (dot(dc, w).sign() == 0 && rationalSqrt(dot(A.cy.a, A.cy.a) * dot(B.cy.a, B.cy.a), s)) {
        const V3 O = A.cy.c + A.cy.a * (dot(cross(dc, B.cy.a), w) / dot(w, w));
        for (int sg = -1; sg <= 1; sg += 2) { const V3 n = A.cy.a * dot(B.cy.a, B.cy.a) + B.cy.a * (s * Q(sg)); out.push_back(Plane{n, dot(n, O)}); }
      }
    }
  }
  else if (A.kind == 2 && B.kind == 2) { const V3 n = (B.sp.c - A.sp.c) * Q(2); if (!isZero(n)) out.push_back(Plane{n, dot(B.sp.c, B.sp.c) - dot(A.sp.c, A.sp.c) + A.sp.r2 - B.sp.r2}); }
  else if (A.kind == 1 && B.kind == 2) {  // a sphere with its centre on the axis of the cylinder
    if (!onAxis(B.sp.c, A.cy.c, A.cy.a)) return out;
    const V3& a = A.cy.a; Q q; const Q q2 = (B.sp.r2 - A.cy.r2) * dot(a, a);
    if (rationalSqrt(q2, q)) { out.push_back(Plane{a, dot(a, B.sp.c) + q}); if (q.sign() != 0) out.push_back(Plane{a, dot(a, B.sp.c) - q}); }
  } else if (A.kind == 1 && B.kind == 3) {  // a cone on the axis of the cylinder
    if (!isZero(cross(A.cy.a, B.co.a)) || !onAxis(B.co.v, A.cy.c, A.cy.a)) return out;
    const V3& a = B.co.a; Q q; if (rationalSqrt(A.cy.r2 * dot(a, a) / B.co.k, q)) out.push_back(Plane{a, dot(a, B.co.v) + q});
  } else if (A.kind == 2 && B.kind == 3) {  // a sphere with its centre on the axis of the cone
    if (!onAxis(A.sp.c, B.co.v, B.co.a)) return out;
    const V3& a = B.co.a; const Q E = dot(A.sp.c - B.co.v, a), k1 = B.co.k + Q(1); Q s;
    if (rationalSqrt(E * E - k1 * (E * E - A.sp.r2 * dot(a, a)), s)) for (int sg = -1; sg <= 1; sg += 2) { const Q h = (E + s * Q(sg)) / k1; if (h.sign() > 0 && (sg < 0 || s.sign() != 0)) out.push_back(Plane{a, dot(a, B.co.v) + h}); }
  } else if (A.kind == 3 && B.kind == 3) {  // two cones on one axis
    if (!isZero(cross(A.co.a, B.co.a)) || !onAxis(B.co.v, A.co.v, A.co.a)) return out;
    const V3& a = A.co.a; Q tA, tB; if (!rationalSqrt(A.co.k, tA) || !rationalSqrt(B.co.k, tB)) return out;
    const Q E = dot(B.co.v - A.co.v, a); const int mu = dot(a, B.co.a).sign();
    for (int sg = -1; sg <= 1; sg += 2) {
      const Q den = sg > 0 ? tB - tA : tA + tB; if (den.sign() == 0) continue;
      const Q h = tB * E / den;  // tA h = +- tB (h - E)
      if (h.sign() > 0 && ((h - E).sign() * mu) > 0) out.push_back(Plane{a, dot(a, A.co.v) + h});
    }
  }
  return out;
}
}  // namespace step_detail

// slack: how much further than the tolerance a vertex may lie from where the file has it (0 for files; offsetSolid
// moves the surfaces on purpose and passes the distance)
inline MixedSolid healBrepOnce(const LooseBrep& in0, double tol, HealReport* report = nullptr, int depth = 0, double slack = 0) {
  using namespace step_detail; using heal_detail::simplestNear; using heal_detail::lengthNear;
  auto fail = [](const std::string& s) { throw BoolError("heal", s); };
  if (!(tol > 0)) throw BoolError("input", "heal: the tolerance must be positive");
  const double lim = 4 * tol + slack;
  LooseBrep work = in0; HealReport rep; rep.corners = in0.verts.size();
  // surfaces written as B-splines that are a plane, a cylinder, a sphere, a cone or a torus within the tolerance
  { std::vector<char> asTorus(work.surfs.size(), 0), turned(work.surfs.size(), 0); bool tori = false;
    for (size_t si = 0; si < work.surfs.size(); ++si) { LooseSurface& S = work.surfs[si]; bool flip = false; if (S.kind < 0 && !S.pts.empty() && recognize(S, 0.5 * tol, flip)) { if (S.kind == 4) asTorus[si] = 1, tori = true; turned[si] = flip; if (flip) for (LooseBFace& f : work.faces) if (f.surf == (int)si) f.same = !f.same; } }
    // B-spline tori that no other surface cuts - a whole torus by itself, written in patches - stay the free-form
    // solid they were written as (the whole-surface way reads it back patch for patch; the kernel writes such solids)
    if (tori) {
      std::vector<char> t(work.edges.size(), 0), o(work.edges.size(), 0); bool cut = false;
      for (const LooseBFace& f : work.faces) if (f.surf >= 0 && f.surf < (int)work.surfs.size()) for (const auto& l : f.loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)work.edges.size()) (asTorus[(size_t)f.surf] ? t : o)[(size_t)u.edge] = 1;
      for (size_t e = 0; e < t.size(); ++e) if (t[e] && o[e]) cut = true;
      if (!cut) for (size_t si = 0; si < work.surfs.size(); ++si) if (asTorus[si]) { work.surfs[si] = in0.surfs[si]; if (turned[si]) for (LooseBFace& f : work.faces) if (f.surf == (int)si) f.same = !f.same; }
    } }
  const LooseBrep& in = work;
  const size_t NF = in.faces.size(); if (!NF) fail("no faces");
  auto where = [](const double* p) { return " near (" + std::to_string(p[0]) + ", " + std::to_string(p[1]) + ", " + std::to_string(p[2]) + ")"; };
  // the size of the model: what an angle may be off by is the tolerance over it
  double ext = tol;
  { double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const auto& p : in.verts) for (int a = 0; a < 3; ++a) { if (!std::isfinite(p[a])) fail("a vertex that is not a number"); lo[a] = std::min(lo[a], p[a]); hi[a] = std::max(hi[a], p[a]); }
    for (int a = 0; a < 3; ++a) if (hi[a] > lo[a]) ext = std::max(ext, hi[a] - lo[a]);
    for (const LooseBFace& f : in.faces) if (f.surf >= 0) ext = std::max(ext, std::max(in.surfs[f.surf].r, in.surfs[f.surf].r2)); }
  const double angTol = 0.25 * tol / ext;
  // ---- 1. the surfaces: those of the file that agree within the tolerance are one; each gets exact data
  const size_t NS = in.surfs.size(); std::vector<int> cls(NS, -1); std::vector<char> opp(NS, 0); std::vector<int> reps;
  auto unit = [](const double* a, double* u) { const double l = len3(a); for (int k = 0; k < 3; ++k) u[k] = l > 0 ? a[k] / l : 0; };
  auto crossLen = [](const double* a, const double* b) { const double c[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; return len3(c); };
  auto offAxis = [&](const double* p, const double* o, const double* u) { const double w[3] = {p[0] - o[0], p[1] - o[1], p[2] - o[2]}; return crossLen(w, u); };
  auto sameLoose = [&](const LooseSurface& A, const LooseSurface& B, bool& flip) {
    flip = false; if (A.kind != B.kind) return false;
    double ua[3], ub[3]; unit(A.a, ua); unit(B.a, ub); const double w[3] = {B.o[0] - A.o[0], B.o[1] - A.o[1], B.o[2] - A.o[2]};
    const bool par = crossLen(ua, ub) <= 8 * angTol; flip = dot3(ua, ub) < 0;
    if (A.kind == 0) return par && std::fabs(dot3(ua, w)) <= tol;
    if (A.kind == 1) return par && offAxis(B.o, A.o, ua) <= tol && std::fabs(A.r - B.r) <= tol;
    if (A.kind == 2) return len3(w) <= tol && std::fabs(A.r - B.r) <= tol;
    if (A.kind == 3) { if (!par || flip || std::fabs(A.ang - B.ang) > 8 * angTol) return false; double va[3], vb[3]; for (int k = 0; k < 3; ++k) { va[k] = A.o[k] - ua[k] * A.r / std::tan(A.ang); vb[k] = B.o[k] - ub[k] * B.r / std::tan(B.ang); } const double d[3] = {va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]}; return len3(d) <= tol; }
    if (A.kind == 4) return par && len3(w) <= tol && std::fabs(A.r - B.r) <= tol && std::fabs(A.r2 - B.r2) <= tol;
    return false;
  };
  for (const LooseBFace& f : in.faces) {
    if (f.surf < 0 || f.surf >= (int)NS) fail("a face without a surface");
    const LooseSurface& S = in.surfs[f.surf];
    if (S.kind < 0) fail("a face on a surface of the kind " + S.type + (S.pts.empty() ? "" : " that is not a plane, a cylinder, a sphere or a cone") + ": not taken in (planes, cylinders, spheres, cones)");
    if (cls[f.surf] >= 0) continue;
    for (size_t r = 0; r < reps.size() && cls[f.surf] < 0; ++r) { bool flip; if (sameLoose(in.surfs[reps[r]], S, flip)) { cls[f.surf] = (int)r; opp[f.surf] = flip; } }
    if (cls[f.surf] < 0) { cls[f.surf] = (int)reps.size(); reps.push_back(f.surf); }
  }
  auto dirSnap = [&](const double* a) {
    int big = 0; for (int k = 1; k < 3; ++k) if (std::fabs(a[k]) > std::fabs(a[big])) big = k;
    if (!(std::fabs(a[big]) > 0)) fail("a direction of length zero");
    V3 n(Q(0), Q(0), Q(0)); for (int k = 0; k < 3; ++k) n[k] = k == big ? Q(a[big] > 0 ? 1 : -1) : simplestNear(a[k] / std::fabs(a[big]), angTol);
    return n;
  };
  // (the lengths the file states - radii, centres, offsets of planes: the file's own number where it is a short one, else the simplest within a quarter of the tolerance: lengthNear, heal.hpp)
  auto ptSnap = [&](const double* p) { return V3(lengthNear(p[0], 0.25 * tol), lengthNear(p[1], 0.25 * tol), lengthNear(p[2], 0.25 * tol)); };
  std::vector<XSurf> xs(reps.size());
  for (size_t r = 0; r < reps.size(); ++r) {
    const LooseSurface& S = in.surfs[reps[r]]; XSurf& X = xs[r]; X.kind = S.kind;
    for (int k = 0; k < 3; ++k) if (!std::isfinite(S.o[k]) || !std::isfinite(S.a[k])) fail("a surface with data that is not a number");
    const V3 a = dirSnap(S.a); double ad[3]; toD(a, ad);
    if (S.kind != 0 && S.kind != 3 && !(S.r > tol)) fail("a " + S.type + " with a radius of zero");
    if (S.kind == 0) X.pl = Plane{a, lengthNear(dot3(ad, S.o), 0.25 * tol)};
    else if (S.kind == 1) { const Q r = lengthNear(S.r, 0.25 * tol); X.cy = Cylinder{ptSnap(S.o), a, r * r}; }
    else if (S.kind == 2) { const Q r = lengthNear(S.r, 0.25 * tol); X.sp = Sphere{ptSnap(S.o), r * r}; }
    else if (S.kind == 3) {
      if (!(S.ang > 1e-9 && S.ang < 1.5707963)) fail("a cone with a half angle outside (0, 90) degrees");
      const double tn = std::tan(S.ang); const Q t = simplestNear(tn, std::min(angTol, 0.25 * tn));
      double u[3], v[3]; unit(S.a, u); for (int k = 0; k < 3; ++k) v[k] = S.o[k] - u[k] * S.r / tn;
      X.co = Cone{ptSnap(v), a, t * t};
    } else { const Q R = lengthNear(S.r, 0.25 * tol), r = lengthNear(S.r2, 0.25 * tol); if (!(r.sign() > 0 && r < R)) fail("a torus that crosses itself"); X.to = Torus{ptSnap(S.o), a, R, r}; }
  }
  // which side of its surface the solid lies on: for a plane, whether the outward normal is that of the exact plane
  auto outwardOf = [&](size_t f) { const LooseBFace& F = in.faces[f]; return in.surfs[F.surf].kind == 0 ? (F.same != (bool)opp[F.surf]) : F.same; };
  // ---- 2. the topology: half edges; edges between faces of one surface are taken out
  std::vector<int> hEdge, hFace, nxt, prv; std::vector<char> hFwd, alive; std::vector<std::array<int, 2>> uses(in.edges.size(), std::array<int, 2>{-1, -1}); std::vector<int> nuse(in.edges.size(), 0);
  for (size_t f = 0; f < NF; ++f) for (const auto& l : in.faces[f].loops) {
    const int base = (int)hEdge.size(), n = (int)l.size(); if (!n) continue;
    for (int i = 0; i < n; ++i) {
      const LooseUse& u = l[i]; if (u.edge < 0 || u.edge >= (int)in.edges.size()) fail("a loop with an edge that does not exist");
      hEdge.push_back(u.edge); hFwd.push_back(u.fwd); hFace.push_back((int)f); nxt.push_back(base + (i + 1) % n); prv.push_back(base + (i + n - 1) % n); alive.push_back(1);
      if (nuse[u.edge] < 2) uses[u.edge][nuse[u.edge]] = base + i; ++nuse[u.edge];
    }
  }
  auto orig = [&](int h) { const LooseEdge& e = in.edges[hEdge[h]]; return hFwd[h] ? e.v0 : e.v1; };
  for (size_t e = 0; e < in.edges.size(); ++e) {
    if (nuse[e] == 0) continue;
    const double* p = in.verts[in.edges[e].v0].data();
    if (nuse[e] != 2) fail("an edge" + where(p) + " is used " + std::to_string(nuse[e]) + " times by the faces: the faces do not close up to a solid");
    if (hFwd[uses[e][0]] == hFwd[uses[e][1]]) fail("an edge" + where(p) + " is run through in the same direction by both of its faces");
  }
  auto guideOf = [&](int h, std::vector<std::array<double, 3>>& G) {  // points of the file along half edge h, after its start up to and including its end
    const LooseEdge& E = in.edges[hEdge[h]]; const bool fwd = hFwd[h];
    if (E.curve >= 0) {
      const LooseCurve& c = in.curves[E.curve]; const double tau = 6.283185307179586;
      if (looseEllipse(c)) {  // an ellipse: points of the ellipse itself
        const std::vector<std::array<double, 3>> P = looseEllipseArc(c, !E.same, in.verts[E.v0].data(), in.verts[E.v1].data(), E.v0 == E.v1, 8);
        for (int k = 1; k <= 7; ++k) G.push_back(P[(size_t)(fwd ? k : 8 - k)]);
      } else if (c.kind == 1) {
        double a[3], e1[3], e2[3]; unit(c.a, a); int sm = 0; for (int k = 1; k < 3; ++k) if (std::fabs(a[k]) < std::fabs(a[sm])) sm = k;
        double ex[3] = {0, 0, 0}; ex[sm] = 1; e1[0] = a[1] * ex[2] - a[2] * ex[1]; e1[1] = a[2] * ex[0] - a[0] * ex[2]; e1[2] = a[0] * ex[1] - a[1] * ex[0]; { const double l = len3(e1); for (int k = 0; k < 3; ++k) e1[k] /= l; }
        e2[0] = a[1] * e1[2] - a[2] * e1[1]; e2[1] = a[2] * e1[0] - a[0] * e1[2]; e2[2] = a[0] * e1[1] - a[1] * e1[0];
        auto ang = [&](int v) { const double d[3] = {in.verts[v][0] - c.o[0], in.verts[v][1] - c.o[1], in.verts[v][2] - c.o[2]}; return std::atan2(dot3(d, e2), dot3(d, e1)); };
        const double p0 = ang(E.v0), p1 = ang(E.v1); double d = std::fmod(p1 - p0 + 2 * tau, tau); if (E.v0 == E.v1 || d < 1e-9 || d > tau - 1e-9) d = tau;  // counter-clockwise from v0 to v1
        const double sweep = E.same ? d : (d == tau ? -tau : d - tau), st = fwd ? p0 : p0 + sweep, sw = fwd ? sweep : -sweep;
        const double w[3] = {in.verts[E.v0][0] - c.o[0], in.verts[E.v0][1] - c.o[1], in.verts[E.v0][2] - c.o[2]}; const double R = len3(w);
        for (int k = 1; k <= 7; ++k) { const double ph = st + sw * k / 8; G.push_back({c.o[0] + R * (std::cos(ph) * e1[0] + std::sin(ph) * e2[0]), c.o[1] + R * (std::cos(ph) * e1[1] + std::sin(ph) * e2[1]), c.o[2] + R * (std::cos(ph) * e1[2] + std::sin(ph) * e2[2])}); }
      } else if (c.kind == 2) { if (fwd == E.same) for (const auto& g : c.guide) G.push_back(g); else for (size_t i = c.guide.size(); i-- > 0;) G.push_back(c.guide[i]); }
    }
    G.push_back(in.verts[fwd ? E.v1 : E.v0]);
  };
  std::vector<int> fuf(NF); for (size_t i = 0; i < NF; ++i) fuf[i] = (int)i;
  auto ffind = [&](int x) { while (fuf[x] != x) x = fuf[x] = fuf[fuf[x]]; return x; };
  for (size_t e = 0; e < in.edges.size(); ++e) {
    if (nuse[e] != 2) continue;
    const int h = uses[e][0], h2 = uses[e][1], f = hFace[h], g = hFace[h2];
    if (cls[in.faces[f].surf] != cls[in.faces[g].surf]) continue;
    if (outwardOf(f) != outwardOf(g)) fail("two faces on one surface that face opposite ways share an edge" + where(in.verts[in.edges[e].v0].data()));
    fuf[ffind(f)] = ffind(g);
    const int a = prv[h], b = nxt[h], c = prv[h2], d = nxt[h2];
    if (b == h2 && d == h) {}
    else if (b == h2) { nxt[a] = d; prv[d] = a; }
    else if (d == h) { nxt[c] = b; prv[b] = c; }
    else { nxt[a] = d; prv[d] = a; nxt[c] = b; prv[b] = c; }
    alive[h] = alive[h2] = 0;
  }
  // ---- 1a. surfaces that touch. Where two surfaces of the file share an edge along which they touch (a plane and a
  // cylinder that is tangent to it: a rounded edge, the end of a slot; two cylinders with parallel axes that are
  // tangent), the exact surfaces must touch exactly - otherwise they either miss each other or cross twice, and the
  // corner on that edge is nowhere near where the file has it. Rounding each surface for itself (above) does not keep
  // that. So the planes stay as they are, and a cylinder that touches something is not rounded for itself but derived:
  // its axis direction, the place of its axis and its radius are the nearest ones for which it touches exactly what
  // the file says it touches. Cylinders that touch nothing come first, then those that touch the most that is already
  // fixed. What cannot be derived this way stays as it was rounded (and is refused below if it does not fit).
  { struct Rel { int other, kind, s; };  // kind 0: a plane (s: the side of the plane the axis lies on); 1: a cylinder (s 0: outside each other, 1: this one inside the other, 2: the other inside this one)
    std::map<int, std::vector<Rel>> rel;
    // the surfaces that meet in each vertex (as the file has it, after the edges inside one surface were taken out)
    std::vector<std::vector<int>> vcl(in.verts.size());
    for (size_t h = 0; h < hEdge.size(); ++h) if (alive[h]) { const int v = orig((int)h), c = cls[in.faces[hFace[h]].surf]; if (std::find(vcl[v].begin(), vcl[v].end(), c) == vcl[v].end()) vcl[v].push_back(c); }
    std::vector<std::array<int, 3>> vtouch;  // a plane and a cylinder that touch in a vertex only: plane, cylinder, side
    { std::set<std::pair<int, int>> seen;
      auto look = [&](int ca, int cb, bool edge) {
        if (xs[ca].kind > xs[cb].kind) std::swap(ca, cb);
        if (ca == cb || xs[cb].kind != 1 || xs[ca].kind > 1 || (!edge && xs[ca].kind != 0) || !seen.insert({ca, cb}).second) return;
        const LooseSurface& A = in.surfs[reps[ca]]; const LooseSurface& B = in.surfs[reps[cb]]; double ua[3], ub[3]; unit(A.a, ua); unit(B.a, ub);
        if (xs[ca].kind == 0) {
          const double w[3] = {B.o[0] - A.o[0], B.o[1] - A.o[1], B.o[2] - A.o[2]}; const double h = dot3(ua, w);
          if (std::fabs(dot3(ua, ub)) > 8 * angTol || std::fabs(std::fabs(h) - B.r) > tol) return;
          if (edge) rel[cb].push_back({ca, 0, h > 0 ? 1 : -1}); else vtouch.push_back({ca, cb, h > 0 ? 1 : -1});
        } else {
          if (crossLen(ua, ub) > 8 * angTol) return;
          const double D = offAxis(B.o, A.o, ua); if (!(D > 4 * tol)) return;
          int s = -1; if (std::fabs(D - (A.r + B.r)) <= tol) s = 0; else if (std::fabs(D - std::fabs(A.r - B.r)) <= tol) s = A.r > B.r ? 1 : 2;  // (as seen from B)
          if (s < 0) return;
          rel[cb].push_back({ca, 1, s}); rel[ca].push_back({cb, 1, s == 0 ? 0 : 3 - s});
        }
      };
      for (size_t e = 0; e < in.edges.size(); ++e) if (nuse[e] == 2 && alive[uses[e][0]]) look(cls[in.faces[hFace[uses[e][0]]].surf], cls[in.faces[hFace[uses[e][1]]].surf], true);
      // (a cylinder can touch a plane without an edge between them: where its rim touches an edge of the plane)
      for (const auto& V : vcl) for (size_t i = 0; i < V.size(); ++i) for (size_t j = i + 1; j < V.size(); ++j) look(V[i], V[j], false);
    }
    // A cylinder with a rational axis can touch two planes that are not parallel only if the lengths of their normals
    // have a rational ratio (it cannot touch x = 0 and x + y = 0: that takes the square root of 2). So a plane that a
    // cylinder touches gets a normal of rational length: the nearest direction, within the angle the tolerance allows,
    // that is a rational point of the unit sphere (by stereographic projection from the pole opposite its largest part).
    for (const auto& [c, R] : rel) for (const Rel& r : R) {
      if (r.kind != 0) continue;
      Plane& P = xs[r.other].pl; Q l; if (rationalSqrt(dot(P.n, P.n), l)) continue;
      const LooseSurface& S = in.surfs[reps[r.other]]; double u[3]; unit(S.a, u); int big = 0; for (int k = 1; k < 3; ++k) if (std::fabs(u[k]) > std::fabs(u[big])) big = k;
      const double sg = u[big] > 0 ? 1 : -1; const int i1 = (big + 1) % 3, i2 = (big + 2) % 3;
      const Q s1 = simplestNear(sg * u[i1] / (1 + sg * u[big]), 0.25 * angTol), s2 = simplestNear(sg * u[i2] / (1 + sg * u[big]), 0.25 * angTol), den = Q(1) + s1 * s1 + s2 * s2;
      V3 n(Q(0), Q(0), Q(0)); n[big] = (Q(1) - s1 * s1 - s2 * s2) / den; n[i1] = Q(2) * s1 / den; n[i2] = Q(2) * s2 / den; if (sg < 0) n = n * Q(-1);
      double nd[3]; toD(n, nd); P = Plane{n, simplestNear(dot3(nd, S.o), 0.25 * tol)};
    }
    // a rational vector of length 1 at a right angle to a, as near to the direction g as the angle ang allows
    auto ratUnit = [&](const V3& a, const double* g, double ang, V3& u) {
      V3 u0; bool have = false;
      for (int k = 0; k < 3 && !have; ++k) { V3 e(Q(0), Q(0), Q(0)); e[k] = Q(1); const V3 w = cross(a, e); Q l; if (!isZero(w) && rationalSqrt(dot(w, w), l)) { u0 = w * (Q(1) / l); have = true; } }
      if (!have) return false;
      double ud[3], gd[3]; toD(u0, ud); unit(g, gd); if (dot3(ud, gd) < 0) { u0 = u0 * Q(-1); for (double& x : ud) x = -x; }
      const V3 v = cross(a, u0); double vd[3]; toD(v, vd);
      const double b[3] = {gd[0] + ud[0], gd[1] + ud[1], gd[2] + ud[2]}; const double t0 = dot3(b, vd) / dot3(vd, vd) / dot3(b, ud);
      const Q t = simplestNear(t0, 0.25 * ang / len3(vd)); const V3 w = u0 + v * t;
      u = w * (Q(2) * dot(u0, w) / dot(w, w)) - u0;
      return true;
    };
    auto qabs = [](const Q& x) { return x.sign() < 0 ? Q(0) - x : x; };
    auto derive = [&](int c, const std::vector<Rel>& R) -> const char* {
      const Cylinder X = xs[c].cy; const LooseSurface& L = in.surfs[reps[c]];
      // the direction of the axis
      V3 a = X.a; bool set = false;
      for (const Rel& r : R) if (r.kind == 1 && !set) { a = xs[r.other].cy.a; set = true; }
      for (size_t i = 0; i < R.size() && !set; ++i) for (size_t j = i + 1; j < R.size() && !set; ++j) if (R[i].kind == 0 && R[j].kind == 0) { const V3 w = cross(xs[R[i].other].pl.n, xs[R[j].other].pl.n); if (!isZero(w)) { a = w; set = true; } }
      if (!set) { const V3& n = xs[R[0].other].pl.n; a = X.a - n * (dot(n, X.a) / dot(n, n)); }
      if (isZero(a)) return "w1";
      { int big = 0; for (int k = 1; k < 3; ++k) if (qabs(a[k]) > qabs(a[big])) big = k; a = a * (Q(1) / qabs(a[big])); if (dot(a, X.a).sign() < 0) a = a * Q(-1); }
      for (const Rel& r : R) if (r.kind == 0 ? dot(xs[r.other].pl.n, a).sign() != 0 : !isZero(cross(xs[r.other].cy.a, a))) return "w2";
      const Q aa = dot(a, a); auto perp = [&](const V3& w) { return w - a * (dot(a, w) / aa); };
      std::vector<Rel> pls, cys; for (const Rel& r : R) (r.kind == 0 ? pls : cys).push_back(r);
      Q r0; if (!rationalSqrt(X.r2, r0)) return "w3";
      V3 cn = X.c; Q r2 = X.r2;
      auto lenOf = [&](const Plane& P, Q& l) { return rationalSqrt(dot(P.n, P.n), l); };
      if (cys.empty()) {
        int pi = -1, pj = -1; for (size_t i = 0; i < pls.size() && pi < 0; ++i) for (size_t j = i + 1; j < pls.size() && pi < 0; ++j) if (!isZero(cross(xs[pls[i].other].pl.n, xs[pls[j].other].pl.n))) { pi = (int)i; pj = (int)j; }
        bool all = false;
        if (pls.size() >= 3) {  // three planes or more (inside a hexagon): only where the axis is can it touch them all - the radius is its distance from them
          const Plane& P1 = xs[pls[0].other].pl; const Q e = dot(P1.n, X.c) - P1.d, rr = e * e / dot(P1.n, P1.n); all = true;
          for (const Rel& r : pls) { const Plane& P = xs[r.other].pl; const Q f = dot(P.n, X.c) - P.d; all = all && f.sign() == r.s && f * f == rr * dot(P.n, P.n); }
          if (all) r2 = rr;
        }
        if (all) {}
        else if (pi >= 0) {  // between two planes that are not parallel (a rounded edge): the radius stays, the axis goes where it touches both
          const Plane& P1 = xs[pls[pi].other].pl; const Plane& P2 = xs[pls[pj].other].pl; Q l1, l2, s;
          bool kept_r = false;
          if (lenOf(P1, l1) && lenOf(P2, l2) && heal_detail::solve3(P1.n, P1.d + Q(pls[pi].s) * l1 * r0, P2.n, P2.d + Q(pls[pj].s) * l2 * r0, a, dot(a, X.c), cn)) { double cd[3], ul[3]; toD(cn, cd); unit(L.a, ul); kept_r = offAxis(cd, L.o, ul) <= tol; }
          if (kept_r) {}
          else if (rationalSqrt(dot(P1.n, P1.n) * dot(P2.n, P2.n), s)) {  // (lengths that are not rational but their ratio is, or planes at a small angle, where keeping the radius moves the axis far: the axis goes to the plane halfway between the two, and the radius is its distance from them)
            const Q f = Q(pls[pi].s) * s / dot(P1.n, P1.n); const V3 nb = P1.n * f - P2.n * Q(pls[pj].s); const Q db = P1.d * f - P2.d * Q(pls[pj].s);
            if (isZero(nb)) return "w5";
            cn = X.c - nb * ((dot(nb, X.c) - db) / dot(nb, nb)); const Q e = dot(P1.n, cn) - P1.d; r2 = e * e / dot(P1.n, P1.n);
          } else return "w6";
        } else {  // one plane, or parallel planes
          const Plane& P1 = xs[pls[0].other].pl; int other = -1;
          for (size_t j = 1; j < pls.size(); ++j) if (pls[j].other != pls[0].other) other = (int)j;
          if (other >= 0) {  // between two parallel planes (the end of a slot): halfway, with half their distance
            const Plane& P2 = xs[pls[other].other].pl; int big = 0; for (int k = 1; k < 3; ++k) if (qabs(P1.n[k]) > qabs(P1.n[big])) big = k;
            const Q lam = P2.n[big] / P1.n[big], d2 = P2.d / lam, mid = (P1.d + d2) / Q(2), half = (P1.d - d2) / Q(2);
            cn = X.c - P1.n * ((dot(P1.n, X.c) - mid) / dot(P1.n, P1.n)); r2 = half * half / dot(P1.n, P1.n);
          } else { const Q e = dot(P1.n, X.c) - P1.d; r2 = e * e / dot(P1.n, P1.n); }  // the axis stays, the radius is its distance from the plane
        }
      } else {
        const Cylinder& J = xs[cys[0].other].cy; Q rj; if (!rationalSqrt(J.r2, rj)) return "w7";
        const Q e = cys[0].s == 2 ? Q(-1) : Q(1), f = cys[0].s == 1 ? Q(-1) : Q(1);  // the distance of the axes is e rj + f r
        double g[3], jo[3], ad[3]; toD(J.c, jo); toD(a, ad); { const double w[3] = {L.o[0] - jo[0], L.o[1] - jo[1], L.o[2] - jo[2]}; const double h = dot3(w, ad) / dot3(ad, ad); for (int k = 0; k < 3; ++k) g[k] = w[k] - h * ad[k]; }
        const double D = len3(g); if (!(D > 4 * tol)) return "w8";
        V3 u; if (!ratUnit(a, g, 0.25 * tol / D, u)) return "w9";
        Q r = r0;
        if (!pls.empty()) {  // a plane as well: the radius for which the cylinder touches both
          const Plane& P = xs[pls[0].other].pl; Q l; if (!lenOf(P, l)) return "w10";
          const Q den = Q(pls[0].s) * l - f * dot(P.n, u); if (den.sign() == 0) return "w11";
          r = (dot(P.n, J.c) - P.d + e * rj * dot(P.n, u)) / den;
        } else if (cys.size() > 1) {  // a second cylinder
          const Cylinder& K = xs[cys[1].other].cy; Q rk; if (!rationalSqrt(K.r2, rk)) return "w12";
          const Q e2 = cys[1].s == 2 ? Q(-1) : Q(1), f2 = cys[1].s == 1 ? Q(-1) : Q(1); const V3 w = perp(J.c - K.c); const Q A = e * rj, wu = dot(w, u);
          const Q den = Q(2) * (f * wu + A * f - e2 * f2 * rk); if (den.sign() == 0) return "w13";
          r = (rk * rk - dot(w, w) - Q(2) * A * wu - A * A) / den;
        }
        if (r.sign() <= 0) return "w14";
        cn = J.c + u * (e * rj + f * r); r2 = r * r;
      }
      // everything the file says it touches, it must touch exactly
      for (const Rel& r : R) {
        if (r.kind == 0) { const Plane& P = xs[r.other].pl; const Q e = dot(P.n, cn) - P.d; if (e.sign() != r.s || !(e * e == r2 * dot(P.n, P.n))) return "w15"; }
        else { const Cylinder& J = xs[r.other].cy; const V3 w = perp(cn - J.c); Q rj, rr; if (!rationalSqrt(J.r2, rj) || !rationalSqrt(r2, rr)) return "w16"; const Q D = r.s == 0 ? rj + rr : r.s == 1 ? rj - rr : rr - rj; if (D.sign() <= 0 || !(dot(w, w) == D * D)) return "w17"; }
      }
      // and it must still be the cylinder of the file within the tolerance
      double cd[3], ad[3], ul[3]; toD(cn, cd); toD(a, ad); unit(L.a, ul); { const double l = len3(ad); for (double& x : ad) x /= l; }
      if (crossLen(ad, ul) > 8 * angTol || offAxis(cd, L.o, ul) > tol || std::fabs(std::sqrt(r2.toDouble()) - L.r) > tol) return "w18";
      xs[c].cy = Cylinder{cn, a, r2};
      return nullptr;
    };
    auto planeNear = [&](const Plane& P, int c) {  // is P still the plane of the file within the tolerance?
      const LooseSurface& S = in.surfs[reps[c]]; double nd[3], ul[3]; toD(P.n, nd); const double l = len3(nd); unit(S.a, ul);
      return l > 0 && crossLen(nd, ul) / l <= 8 * angTol && dot3(nd, ul) > 0 && std::fabs(dot3(nd, S.o) - P.d.toDouble()) / l <= tol; };
    // The rim of a cone that touches an edge (the chamfer of a hexagonal head: the circle in which the cone ends on the
    // top touches each of the six flats). The flat is derived: a normal of rational length at a right angle to the
    // axis, at the distance of the radius of that circle.
    std::set<int> rimPlane, rimCone;
    for (size_t cone = 0; cone < xs.size(); ++cone) if (xs[cone].kind == 3) for (size_t v = 0; v < in.verts.size(); ++v) {
      if (vcl[v].size() != 3) continue;
      int ck = -1, p0 = -1, p1 = -1;
      for (int c : vcl[v]) if (c == (int)cone) ck = c;
      if (ck < 0) continue;
      const Cone& K = xs[ck].co;
      for (int c : vcl[v]) if (xs[c].kind == 0) { if (isZero(cross(xs[c].pl.n, K.a))) p0 = c; else p1 = c; }
      if (p0 < 0 || p1 < 0) continue;
      const Plane& P0 = xs[p0].pl; Q t, l0; if (!rationalSqrt(K.k, t) || !rationalSqrt(dot(P0.n, P0.n), l0)) continue;
      Q rho = t * (P0.d - dot(P0.n, K.v)) / l0; if (rho.sign() < 0) rho = Q(0) - rho;
      const LooseSurface& S = in.surfs[reps[p1]]; double u[3], ad[3], vd[3]; unit(S.a, u); toD(K.a, ad); toD(K.v, vd); { const double l = len3(ad); for (double& x : ad) x /= l; }
      const double w[3] = {S.o[0] - vd[0], S.o[1] - vd[1], S.o[2] - vd[2]}; const double dist = dot3(u, w);
      if (std::fabs(dot3(u, ad)) > 8 * angTol || std::fabs(std::fabs(dist) - rho.toDouble()) > tol) continue;
      // the normal: a rational point of the unit circle at a right angle to the axis
      V3 n; if (!ratUnit(K.a, u, 0.5 * angTol, n) || dot(n, K.a).sign() != 0) continue;
      const Plane cand{n, dot(n, K.v) + (dist > 0 ? rho : Q(0) - rho)};
      if (!rimPlane.count(p1) && planeNear(cand, p1)) { xs[p1].pl = cand; rimPlane.insert(p1); rimCone.insert(ck); if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: plane class %d is derived from the rim of a cone that touches it\n", p1); }
      else if (!rimCone.count(ck)) {  // the flat is fixed already (by the cone at the other end of the head): this cone gets the angle for which its rim touches it
        const Plane& P1 = xs[p1].pl; if (dot(P1.n, K.a).sign() != 0) continue;
        const Q e1 = dot(P1.n, K.v) - P1.d, e0 = P0.d - dot(P0.n, K.v); if (e0.sign() == 0) continue;
        const Q k = (e1 * e1 / dot(P1.n, P1.n)) / (e0 * e0 / dot(P0.n, P0.n));
        const LooseSurface& LK = in.surfs[reps[ck]];
        if (std::fabs(std::sqrt(k.toDouble()) - std::tan(LK.ang)) * std::fabs(e0.toDouble()) / std::sqrt(dot(P0.n, P0.n).toDouble()) <= tol) { xs[ck].co.k = k; rimCone.insert(ck); if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: cone class %d gets the angle for which its rim touches plane class %d\n", ck, p1); }
      }
    }
    // A cylinder whose rim touches an edge of a plane (no edge between the two). If the plane was derived from a cone
    // just now (the flat of a hexagonal head), the cylinder follows it like any plane it touches. Otherwise the plane
    // follows the cylinder, after the cylinders are fixed (a round boss that touches the four sides of a square plate:
    // the cylinder cannot follow four planes, but each plane can follow the cylinder).
    std::vector<std::array<int, 3>> planeFollows;
    for (const auto& t : vtouch) { if (rimPlane.count(t[0])) rel[t[1]].push_back({t[0], 0, t[2]}); else planeFollows.push_back(t); }
    // Corners in which four or more planes meet. Three of them give the point; each of the others is moved to pass
    // through it - and through every such point it was moved to before (one point: the offset; two: the normal turns
    // about the line through them; three: the plane through them). A plane through four such points that are not in
    // one plane cannot be had: it stays, and the corner is refused below.
    { std::map<int, std::vector<V3>> pins;
      for (size_t v = 0; v < in.verts.size(); ++v) {
        std::vector<int> PS; for (int c : vcl[v]) if (xs[c].kind == 0) PS.push_back(c);
        if (PS.size() < 4) continue;
        const double* at = in.verts[v].data();
        double best = -1; int bi = -1, bj = -1, bk = -1;
        for (size_t i = 0; i < PS.size(); ++i) for (size_t j = i + 1; j < PS.size(); ++j) for (size_t k = j + 1; k < PS.size(); ++k) {
          double a[3], b[3], c[3]; toD(xs[PS[i]].pl.n, a); toD(xs[PS[j]].pl.n, b); toD(xs[PS[k]].pl.n, c);
          const double cr[3] = {b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2], b[0] * c[1] - b[1] * c[0]}; const double det = std::fabs(dot3(a, cr)) / (len3(a) * len3(b) * len3(c));
          if (det < 1e-3) continue;
          const double score = (double)(pins[PS[i]].size() + pins[PS[j]].size() + pins[PS[k]].size()) + 0.5 * det;
          if (score > best) { best = score; bi = (int)i; bj = (int)j; bk = (int)k; }
        }
        V3 x; if (bi < 0 || !heal_detail::solve3(xs[PS[bi]].pl.n, xs[PS[bi]].pl.d, xs[PS[bj]].pl.n, xs[PS[bj]].pl.d, xs[PS[bk]].pl.n, xs[PS[bk]].pl.d, x)) continue;
        { double xd[3]; toD(x, xd); const double d[3] = {xd[0] - at[0], xd[1] - at[1], xd[2] - at[2]}; if (len3(d) > tol) continue; }
        for (int c : PS) {
          auto& pn = pins[c]; bool have = false; for (const V3& q : pn) have = have || isZero(q - x);
          if (have) continue;
          const Plane& P = xs[c].pl;
          if (dot(P.n, x) == P.d) { pn.push_back(x); continue; }
          Plane cand = P; bool ok = true;
          if (pn.empty()) cand.d = dot(P.n, x);
          else if (pn.size() == 1) { const V3 w = x - pn[0]; cand.n = P.n - w * (dot(P.n, w) / dot(w, w)); cand.d = dot(cand.n, x); }
          else if (pn.size() == 2) { cand.n = cross(pn[1] - pn[0], x - pn[0]); if (isZero(cand.n)) ok = false; else { if (dot(cand.n, P.n).sign() < 0) cand.n = cand.n * Q(-1); cand.d = dot(cand.n, x); } }
          else ok = false;
          if (ok) for (const V3& q : pn) ok = ok && dot(cand.n, q) == cand.d;
          if (ok && planeNear(cand, c)) { xs[c].pl = cand; pn.push_back(x); }
          else if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: plane class %d cannot be moved through the corner %zu as well (%zu corners hold it)\n", c, v, pn.size());
        }
      } }
    std::vector<char> fixed(xs.size(), 0); for (size_t c = 0; c < xs.size(); ++c) fixed[c] = xs[c].kind != 1 || !rel.count((int)c);
    for (;;) {
      int pick = -1; size_t most = 0;
      for (const auto& [c, R] : rel) { if (fixed[c]) continue; size_t n = 0; for (const Rel& r : R) n += fixed[r.other]; const size_t score = (n == R.size() ? 1000000 : 0) + R.size(); if (pick < 0 || score > most) { pick = c; most = score; } }
      if (pick < 0) break;
      std::vector<Rel> R; for (const Rel& r : rel[pick]) if (fixed[r.other]) R.push_back(r);
      const char* why = R.empty() ? nullptr : derive(pick, R); const bool ok = !why; fixed[pick] = 1;
      if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: cylinder class %d touches %zu fixed surfaces (of %zu): %s\n", pick, R.size(), rel[pick].size(), R.empty() ? "stays" : ok ? "derived" : (std::string("could not be derived: ") + why).c_str());
      if (std::getenv("GEONEL_STEPDBG") && !ok) { const LooseSurface& L = in.surfs[reps[pick]]; std::printf("dbg:   it: o (%.9g %.9g %.9g) a (%.6f %.6f %.6f) r %.9g\n", L.o[0], L.o[1], L.o[2], L.a[0], L.a[1], L.a[2], L.r); for (const Rel& r : rel[pick]) { const LooseSurface& O = in.surfs[reps[r.other]]; std::printf("dbg:   %s %s class %d s %d: o (%.9g %.9g %.9g) a (%.6f %.6f %.6f) r %.9g\n", fixed[r.other] ? "fixed" : "later", r.kind ? "cylinder" : "plane", r.other, r.s, O.o[0], O.o[1], O.o[2], O.a[0], O.a[1], O.a[2], O.r); } }
    }
    { std::set<int> held; for (const auto& [c, R] : rel) for (const Rel& r : R) if (r.kind == 0) held.insert(r.other);  // planes that a cylinder was derived from stay
      for (const auto& t : planeFollows) {
        const Cylinder& C = xs[t[1]].cy; Plane P = xs[t[0]].pl; Q r, l; if (held.count(t[0]) || !rationalSqrt(C.r2, r)) continue;
        { const Q e = dot(P.n, C.c) - P.d; if (dot(P.n, C.a).sign() == 0 && e * e == C.r2 * dot(P.n, P.n)) continue; }  // touches already
        if (dot(P.n, C.a).sign() != 0 || !rationalSqrt(dot(P.n, P.n), l)) { double u[3]; unit(in.surfs[reps[t[0]]].a, u); V3 n; if (!ratUnit(C.a, u, 0.5 * angTol, n) || dot(n, C.a).sign() != 0) continue; P.n = n; l = Q(1); }
        P.d = dot(P.n, C.c) - Q(t[2]) * l * r;
        if (planeNear(P, t[0])) { xs[t[0]].pl = P; held.insert(t[0]); if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: plane class %d follows the cylinder whose rim touches it\n", t[0]); }
      } }
    // A ball in a corner of rounded edges. Where rounded edges of one radius meet, the cylinders end on a sphere of
    // that radius about the point in which their axes cross, and the vertex in which two of the cylinders, the
    // sphere and the face they all touch meet is a point of four surfaces with one normal: the foot of that centre
    // on the plane. Rounded for itself, the sphere misses that point by the rounding (it crosses the plane in a small
    // circle, or stays clear of it). So the sphere is derived: its centre is the point in which the axes of the
    // cylinders that end on it cross - they must cross exactly, which they do when they were derived from the same
    // planes with one radius - and its radius is theirs. A sphere that would move by more than the tolerance, or
    // whose cylinders do not fit together exactly, stays as it was rounded (and its corners are refused below).
    { std::map<int, std::vector<int>> ends;  // sphere class -> the cylinder classes that end on it
      for (size_t e = 0; e < in.edges.size(); ++e) if (nuse[e] == 2 && alive[uses[e][0]]) {
        int cs = cls[in.faces[hFace[uses[e][0]]].surf], cc = cls[in.faces[hFace[uses[e][1]]].surf];
        if (xs[cs].kind == 1) std::swap(cs, cc);
        if (xs[cs].kind != 2 || xs[cc].kind != 1) continue;
        const LooseSurface& LS = in.surfs[reps[cs]]; const LooseSurface& LC = in.surfs[reps[cc]]; double u[3]; unit(LC.a, u);
        if (offAxis(LS.o, LC.o, u) > tol || std::fabs(LS.r - LC.r) > tol) continue;
        auto& E = ends[cs]; if (std::find(E.begin(), E.end(), cc) == E.end()) E.push_back(cc);
      }
      for (const auto& [s, CY] : ends) {
        const LooseSurface& L = in.surfs[reps[s]]; V3 X; bool got = false, ok = true;
        for (size_t i = 0; i < CY.size() && !got && ok; ++i) for (size_t j = i + 1; j < CY.size() && !got && ok; ++j) {
          const Cylinder& A = xs[CY[i]].cy; const Cylinder& B = xs[CY[j]].cy; const V3 w = cross(A.a, B.a); if (isZero(w)) continue;
          const V3 dc = B.c - A.c; if (dot(dc, w).sign() != 0) { ok = false; break; }  // (the axes pass each other)
          X = A.c + A.a * (dot(cross(dc, B.a), w) / dot(w, w)); got = true;
        }
        if (got && ok) for (int c : CY) ok = ok && isZero(cross(X - xs[c].cy.c, xs[c].cy.a)) && xs[c].cy.r2 == xs[CY[0]].cy.r2;
        if (got && ok) { double xd[3]; toD(X, xd); const double mv[3] = {xd[0] - L.o[0], xd[1] - L.o[1], xd[2] - L.o[2]}; ok = len3(mv) <= tol && std::fabs(std::sqrt(xs[CY[0]].cy.r2.toDouble()) - L.r) <= tol; }
        if (got && ok) xs[s].sp = Sphere{X, xs[CY[0]].cy.r2};
        if (std::getenv("GEONEL_STEPDBG") && CY.size() >= 2) std::printf("dbg: sphere class %d ends %zu cylinders: %s\n", s, CY.size(), got && ok ? "derived (the point in which their axes cross, their radius)" : !got && ok ? "stays (their axes are parallel)" : "stays (the axes do not cross in one point, the radii differ, or it would move too far)");
        if (std::getenv("GEONEL_STEPDBG") && CY.size() >= 2 && !(got && ok)) { std::printf("dbg:   sphere o (%.12g %.12g %.12g) r %.12g\n", L.o[0], L.o[1], L.o[2], L.r); for (int c : CY) { const LooseSurface& O = in.surfs[reps[c]]; std::printf("dbg:   cylinder class %d%s: o (%.12g %.12g %.12g) a (%.9f %.9f %.9f) r %.12g\n", c, rel.count(c) ? " (touches)" : "", O.o[0], O.o[1], O.o[2], O.a[0], O.a[1], O.a[2], O.r); } for (size_t i = 0; i < CY.size(); ++i) for (size_t j = i + 1; j < CY.size(); ++j) { const Cylinder& A = xs[CY[i]].cy; const Cylinder& B = xs[CY[j]].cy; const V3 w = cross(A.a, B.a); std::printf("dbg:   classes %d %d: the axes pass each other at %.3g, radii %.15g %.15g (%s)\n", CY[i], CY[j], isZero(w) ? 0.0 : dot(B.c - A.c, w).toDouble() / std::sqrt(dot(w, w).toDouble()), std::sqrt(A.r2.toDouble()), std::sqrt(B.r2.toDouble()), A.r2 == B.r2 ? "equal" : "not equal"); } }
      } }
    // A curved surface through a corner of three or more planes: the corner is a rational point, and the surface must
    // pass through it exactly. A sphere and a cylinder that touches nothing can: the centre (the axis) moves by the
    // least that puts all those corners at one distance from it, and that distance is the radius. A cone gets the
    // angle for which it passes through the first such corner. What does not fit after that is refused below.
    { std::map<int, std::vector<V3>> pins;
      for (size_t v = 0; v < in.verts.size(); ++v) {
        std::vector<int> PS, CS; for (int c : vcl[v]) (xs[c].kind == 0 ? PS : CS).push_back(c);
        if (PS.size() < 3 || CS.empty()) continue;
        const double* at = in.verts[v].data(); V3 x; bool got = false;
        for (size_t i = 0; i < PS.size() && !got; ++i) for (size_t j = i + 1; j < PS.size() && !got; ++j) for (size_t k = j + 1; k < PS.size() && !got; ++k) {
          double a[3], b[3], c[3]; toD(xs[PS[i]].pl.n, a); toD(xs[PS[j]].pl.n, b); toD(xs[PS[k]].pl.n, c);
          const double cr[3] = {b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2], b[0] * c[1] - b[1] * c[0]};
          if (std::fabs(dot3(a, cr)) / (len3(a) * len3(b) * len3(c)) < 1e-3) continue;
          got = heal_detail::solve3(xs[PS[i]].pl.n, xs[PS[i]].pl.d, xs[PS[j]].pl.n, xs[PS[j]].pl.d, xs[PS[k]].pl.n, xs[PS[k]].pl.d, x);
        }
        if (!got) continue;
        { double xd[3]; toD(x, xd); const double d[3] = {xd[0] - at[0], xd[1] - at[1], xd[2] - at[2]}; if (len3(d) > tol) continue; }
        for (int c : CS) { auto& pn = pins[c]; bool have = false; for (const V3& q : pn) have = have || isZero(q - x); if (!have) pn.push_back(x); }
      }
      for (const auto& [c, pn] : pins) {
        XSurf& X = xs[c]; const LooseSurface& L = in.surfs[reps[c]];
        if (X.kind == 3) { const V3 w = pn[0] - X.co.v; const Q h = dot(w, X.co.a), aa = dot(X.co.a, X.co.a); if (h.sign() <= 0 || rimCone.count(c)) continue; const V3 cr = cross(w, X.co.a); const Q k = dot(cr, cr) / (h * h);
          const double hd = h.toDouble() / std::sqrt(aa.toDouble()); if (std::fabs(std::sqrt(k.toDouble()) - std::tan(L.ang)) * hd <= tol) X.co.k = k;
          continue; }
        if (X.kind != 2 && !(X.kind == 1 && !rel.count(c))) { if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: %s class %d passes through %zu corners of planes: stays (it touches other surfaces, or is a torus)\n", in.surfs[reps[c]].type.c_str(), c, pn.size()); continue; }
        const bool cyl = X.kind == 1; const V3 a = cyl ? X.cy.a : V3(Q(0), Q(0), Q(0)); const Q aa = cyl ? dot(a, a) : Q(1);
        auto perp = [&](const V3& w) { return cyl ? w - a * (dot(a, w) / aa) : w; };
        V3 cn = cyl ? X.cy.c : X.sp.c; std::vector<std::pair<V3, Q>> rows; bool ok = true;
        for (size_t i = 1; i < pn.size() && ok; ++i) {  // equal distance from the first corner and from corner i: a plane for the centre
          V3 g = (perp(pn[i]) - perp(pn[0])) * Q(2); Q b = dot(perp(pn[i]), perp(pn[i])) - dot(perp(pn[0]), perp(pn[0]));
          for (const auto& [u, bu] : rows) { const Q f = dot(g, u) / dot(u, u); g = g - u * f; b = b - bu * f; }
          if (isZero(g)) { ok = b.sign() == 0; continue; }
          cn = cn - g * ((dot(g, cn) - b) / dot(g, g)); rows.emplace_back(g, b);
        }
        if (!ok) { if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: %s class %d passes through %zu corners of planes: stays (the corners are not at one distance from any centre)\n", in.surfs[reps[c]].type.c_str(), c, pn.size()); continue; }
        const V3 w = perp(pn[0] - cn); const Q r2 = dot(w, w);
        double cd[3], c0[3]; toD(cn, cd); toD(cyl ? X.cy.c : X.sp.c, c0); const double mv[3] = {cd[0] - c0[0], cd[1] - c0[1], cd[2] - c0[2]};
        if (len3(mv) > tol || std::fabs(std::sqrt(r2.toDouble()) - L.r) > tol) { if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: %s class %d passes through %zu corners of planes: stays (it would move by more than the tolerance)\n", in.surfs[reps[c]].type.c_str(), c, pn.size()); continue; }
        if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: %s class %d passes through %zu corners of planes: moved through them\n", in.surfs[reps[c]].type.c_str(), c, pn.size()); 
        if (cyl) { X.cy.c = cn; X.cy.r2 = r2; } else { X.sp.c = cn; X.sp.r2 = r2; }
      } }
    }
  // ---- 2a. rounded rims. A face on a torus that goes all the way round and touches a plane (at a right angle to the
  // axis) on one side and a cylinder (on the axis) on the other is the rounding of the circle in which those two meet.
  // It is taken out here - the plane and the cylinder then share that circle as a sharp edge - and put back at the
  // end by rounding the edge (filletRim): the Boolean builds the faces on the torus, as it does when the kernel rounds.
  struct RimOp { int plane, cyl, torus; }; std::vector<RimOp> rims;
  struct ChordRim { Torus t; Q x1, y1, x2, y2; bool ccw, add; }; std::vector<ChordRim> chordRims; std::set<int> adjusted, chordGone;  // chordGone: faces on a torus taken out altogether (a bead on one surface)
  struct FaceWas { int face, surf; bool same; }; std::vector<FaceWas> chordUndo;  // (what the file said about the faces read as faces on a chord)
  { const int NH0 = (int)hEdge.size(); std::vector<int> tw(NH0, -1); for (size_t e = 0; e < in.edges.size(); ++e) if (nuse[e] == 2) { tw[uses[e][0]] = uses[e][1]; tw[uses[e][1]] = uses[e][0]; }
    std::map<int, std::vector<std::vector<int>>> loopsOfTorus; std::vector<char> seenH(NH0, 0);
    for (int h0 = 0; h0 < NH0; ++h0) {
      if (!alive[h0] || seenH[h0] || xs[cls[in.faces[hFace[h0]].surf]].kind != 4) continue;
      std::vector<int> cyc; for (int h = h0; !seenH[h]; h = nxt[h]) { seenH[h] = 1; cyc.push_back(h); }
      loopsOfTorus[ffind(hFace[h0])].push_back(std::move(cyc));
    }
    // Every other whole turn of a torus between two circles (a sphere or a cone next to it, neighbours that cross it,
    // two planes, ...): the face on the torus is read as the face on the cone (cylinder, plane) through its two circles
    // - the chord of the arc - and the ring between the chord and the arc is added or taken away at the end
    // (torusSegment, ops.hpp). The neighbours need not touch the torus; what is needed is that the two circles lie
    // exactly on the torus and on their neighbours. So the two circles are rational points of the tube (r, R and the
    // height of the centre rational, the direction from the centre of the tube a rational point of the unit circle
    // near the file's), a plane, a cylinder or a cone next to it stays as it is and the torus is moved onto it (linear
    // equations for R and the height of the centre; for r too when those two do not suffice), and a sphere gets the
    // radius that takes it through its circle. A neighbour that only nearly touches then crosses the tube twice, the
    // second time close by: the circle is taken so far inside the arc (by at most the tolerance) that the second
    // crossing is outside it - checked exactly. Whatever would move further than the tolerance is not derived.
    auto chordRim = [&](int g, const std::vector<std::vector<int>>& LS, const int* side) -> bool {
      const int ct = cls[in.faces[g].surf]; const Torus T0 = xs[ct].to; const LooseSurface LT = in.surfs[reps[ct]];
      const int cn[2] = {cls[in.faces[side[0]].surf], cls[in.faces[side[1]].surf]};
      const bool one = cn[0] == cn[1];  // both circles on one surface (a bead round a shaft, a groove): the chord is that surface itself
      if (adjusted.count(ct) || (one && xs[cn[0]].kind == 2)) return false;
      for (int i = 0; i < 2; ++i) if (xs[cn[i]].kind < 0 || xs[cn[i]].kind > 3) return false;
      // the axis: that of a cylinder next to the torus, else of a cone, else the normal of a plane through the centre of a sphere, else the torus's own
      V3 dir = T0.a, pt = T0.c;
      { int have = 9, haveP = 9;
        for (int i = 0; i < 2; ++i) { const XSurf& X = xs[cn[i]];
          const int pd = X.kind == 1 ? 0 : X.kind == 3 ? 1 : X.kind == 0 ? 2 : 9; if (pd < have) { have = pd; dir = X.kind == 1 ? X.cy.a : X.kind == 3 ? X.co.a : X.pl.n; }
          const int pp = X.kind == 1 ? 0 : X.kind == 3 ? 1 : X.kind == 2 ? 2 : 9; if (pp < haveP) { haveP = pp; pt = X.kind == 1 ? X.cy.c : X.kind == 3 ? X.co.v : X.sp.c; } } }
      V3 au; if (!detail::unitOf(dir, au)) return false;
      double ut[3], aud[3], ptd[3]; unit(LT.a, ut); toD(au, aud); toD(pt, ptd);
      if (dot3(ut, aud) < 0) { au = au * Q(-1); for (double& x : aud) x = -x; }
      if (crossLen(ut, aud) > 8 * angTol || offAxis(LT.o, ptd, aud) > tol) return false;
      auto H = [&](const V3& p) { return dot(au, p - pt); };
      // the neighbours, on that axis exactly (a sphere or a cone that is on it only within the tolerance is put there)
      struct Nb { int kind = -1; Q hp, rc, t, hv, hs; int up = 1; XSurf X; bool changed = false; } nb[2];
      for (int i = 0; i < 2; ++i) { Nb& N = nb[i]; N.X = xs[cn[i]]; N.kind = N.X.kind; const LooseSurface& LN = in.surfs[reps[cn[i]]];
        if (N.kind == 0) { if (!isZero(cross(N.X.pl.n, au))) return false; N.hp = (N.X.pl.d - dot(N.X.pl.n, pt)) / dot(N.X.pl.n, au); }
        else if (N.kind == 1) { if (!isZero(cross(N.X.cy.a, au)) || !isZero(cross(N.X.cy.c - pt, au)) || !rationalSqrt(N.X.cy.r2, N.rc)) return false; }
        else if (N.kind == 3) {
          double un[3]; unit(LN.a, un); if (crossLen(un, aud) > 8 * angTol) return false;
          N.up = dot3(un, aud) > 0 ? 1 : -1; const V3 a2 = au * Q(N.up), v2 = pt + au * H(N.X.co.v);
          if (!isZero(cross(N.X.co.a, au)) || !isZero(N.X.co.v - v2)) { double a[3], b2[3]; toD(N.X.co.v, a); toD(v2, b2); const double mv[3] = {a[0] - b2[0], a[1] - b2[1], a[2] - b2[2]}; if (len3(mv) > tol || adjusted.count(cn[i])) return false; N.X.co.a = a2; N.X.co.v = v2; N.changed = true; }
          else if (dot(N.X.co.a, au).sign() != N.up) return false;
          if (!rationalSqrt(N.X.co.k, N.t)) return false; N.hv = H(N.X.co.v);
        } else { const V3 c2 = pt + au * H(N.X.sp.c);
          if (!isZero(N.X.sp.c - c2)) { double a[3], b2[3]; toD(N.X.sp.c, a); toD(c2, b2); const double mv[3] = {a[0] - b2[0], a[1] - b2[1], a[2] - b2[2]}; if (len3(mv) > tol || adjusted.count(cn[i])) return false; N.X.sp.c = c2; N.changed = true; }
          N.hs = H(N.X.sp.c); } }
      // where the two circles are on the tube, and which way round the two boundaries run about the axis (opposite ways)
      const double R0 = T0.R.toDouble(), r0 = T0.r.toDouble(), z0d = H(T0.c).toDouble(); double e1[3], e2[3], phi[2], wind[2];
      { int sm = 0; for (int k = 1; k < 3; ++k) if (std::fabs(aud[k]) < std::fabs(aud[sm])) sm = k; double ex[3] = {0, 0, 0}; ex[sm] = 1; e1[0] = aud[1] * ex[2] - aud[2] * ex[1]; e1[1] = aud[2] * ex[0] - aud[0] * ex[2]; e1[2] = aud[0] * ex[1] - aud[1] * ex[0]; const double l = len3(e1); for (double& x : e1) x /= l; e2[0] = aud[1] * e1[2] - aud[2] * e1[1]; e2[1] = aud[2] * e1[0] - aud[0] * e1[2]; e2[2] = aud[0] * e1[1] - aud[1] * e1[0]; }
      for (int i = 0; i < 2; ++i) {
        std::vector<std::array<double, 3>> G; G.push_back(in.verts[orig(LS[i][0])]); for (int h : LS[i]) guideOf(h, G);
        double tot = 0, prev = 0; for (size_t k = 0; k < G.size(); ++k) { const double d[3] = {G[k][0] - ptd[0], G[k][1] - ptd[1], G[k][2] - ptd[2]}; const double th = std::atan2(dot3(d, e2), dot3(d, e1)); if (k) { double dl = th - prev; while (dl > 3.141592653589793) dl -= 6.283185307179586; while (dl <= -3.141592653589793) dl += 6.283185307179586; tot += dl; } prev = th; }
        wind[i] = tot;
        // (the place of the circle against the torus as the file has it, not as it was rounded; the mean over the circle, which the rounding of the axis does not move)
        double rho = 0, hh = 0; for (size_t k = 1; k < G.size(); ++k) { const double d[3] = {G[k][0] - ptd[0], G[k][1] - ptd[1], G[k][2] - ptd[2]}; rho += offAxis(G[k].data(), ptd, aud); hh += dot3(d, aud); } rho /= (double)(G.size() - 1); hh /= (double)(G.size() - 1);
        const double w[3] = {LT.o[0] - ptd[0], LT.o[1] - ptd[1], LT.o[2] - ptd[2]}; const double py = hh - dot3(w, aud), px = rho - LT.r;
        phi[i] = std::atan2(py, px);
        if (std::fabs(std::hypot(px, py) - LT.r2) > 2 * tol) return false;  // (the boundary of the file is on the tube)
      }
      if (!(std::fabs(wind[0]) > 3 && std::fabs(wind[1]) > 3 && wind[0] * wind[1] < 0)) return false;
      // the face is to the left of its boundary, seen from outside: from the first circle the arc runs counter-clockwise in (away from the axis, along the axis) when d1 > 0
      const int sg = in.faces[g].same ? 1 : -1, d1 = sg * (wind[0] > 0 ? 1 : -1);
      // Where each circle is on the tube, as a rational point (c, s) of the unit circle. A neighbour that touches the
      // torus within the tolerance touches it exactly: a plane at (0, +-1), a cylinder at (+-1, 0), a cone where its
      // own normal points (its angle is taken so that the normal is a rational direction), a sphere on the line of the
      // two centres (a rational direction; the radius of the sphere, or R and the height, follow from it). A
      // neighbour that crosses the torus does so where the file has the circle.
      auto unitNear = [&](double cx, double sy, double eps, Q& c, Q& s) { const bool neg = cx < 0; if (neg) { cx = -cx; sy = -sy; }
        const Q mm = simplestNear(sy / (1 + cx), eps), den = Q(1) + mm * mm; c = (Q(1) - mm * mm) / den; s = Q(2) * mm / den; if (neg) { c = Q(0) - c; s = Q(0) - s; } };
      Q c[2], s[2]; int col[2] = {-1, -1};  // col: the column of the radius of a sphere that touches, where that radius may still be set
      std::vector<std::array<Q, 6>> rows;  // (R, z0, radius of sphere 0, radius of sphere 1, r | right side): what the neighbours that stay say
      for (int i = 0; i < 2; ++i) { Nb& N = nb[i]; const LooseSurface& LN = in.surfs[reps[cn[i]]]; bool touch = false;
        if (N.kind == 0) { const double e = N.hp.toDouble() - z0d; touch = std::fabs(std::fabs(e) - r0) <= 2 * tol; if (touch) { c[i] = Q(0); s[i] = Q(e > 0 ? 1 : -1); } }
        else if (N.kind == 1) { const double e = N.rc.toDouble() - R0; touch = std::fabs(std::fabs(e) - r0) <= 2 * tol; if (touch) { c[i] = Q(e > 0 ? 1 : -1); s[i] = Q(0); } }
        else if (N.kind == 3) { const double t = N.t.toDouble(), f = R0 - t * N.up * (z0d - N.hv.toDouble()), dist = std::fabs(f) / std::sqrt(1 + t * t); touch = std::fabs(dist - r0) <= 2 * tol;
          if (touch) { Q ca, sa; unitNear(std::cos(LN.ang), std::sin(LN.ang), tol / (16 * ext), ca, sa); const Q t2 = sa / ca;  // the normal (cos, -+ sin) of the cone, rational
            if (!(t2 == N.t)) { if (adjusted.count(cn[i]) || std::fabs(std::atan(t2.toDouble()) - LN.ang) > 8 * angTol) return false; N.t = t2; N.X.co.k = t2 * t2; N.changed = true; }
            const int sgn = f > 0 ? -1 : 1; c[i] = ca * Q(sgn); s[i] = sa * Q(-N.up * sgn); } }
        else { const double dz = z0d - N.hs.toDouble(), D = std::hypot(R0, dz), rs = LN.r; const int e = std::fabs(D - (rs + r0)) <= 2 * tol ? 1 : std::fabs(D - (rs - r0)) <= 2 * tol ? -1 : 0; touch = e != 0;
          if (touch) { Q cc, ss, rsq; unitNear(R0 / D, dz / D, tol / (16 * ext), cc, ss); c[i] = cc * Q(-e); s[i] = ss * Q(-e);  // the centre of the tube lies at (R, z0) = (hs-height) + (rs + e r)(cc, ss)
            std::array<Q, 6> a{Q(1), Q(0), Q(0), Q(0), Q(0) - cc * Q(e), Q(0)}, b{Q(0), Q(1), Q(0), Q(0), Q(0) - ss * Q(e), N.hs};
            if (!adjusted.count(cn[i])) { col[i] = 2 + i; a[2 + i] = Q(0) - cc; b[2 + i] = Q(0) - ss; }
            else { if (!rationalSqrt(N.X.sp.r2, rsq)) return false; a[5] = cc * rsq; b[5] = b[5] + ss * rsq; }
            rows.push_back(a); rows.push_back(b); } }
        if (!touch) unitNear(std::cos(phi[i]), std::sin(phi[i]), tol / (8 * r0), c[i], s[i]);
        if (one && i == 1 && N.kind == 0) { c[1] = Q(0) - c[0]; s[1] = s[0]; } else if (one && i == 1 && N.kind == 1) { c[1] = c[0]; s[1] = Q(0) - s[0]; }  // (one plane, one cylinder: the two circles mirror each other)
         // (the simplest direction that moves the circle by less than a quarter of the tolerance)
        if (N.kind == 0) rows.push_back({Q(0), Q(1), Q(0), Q(0), s[i], N.hp});
        else if (N.kind == 1) rows.push_back({Q(1), Q(0), Q(0), Q(0), c[i], N.rc});
        else if (N.kind == 3) { const Q tu = N.t * Q(N.up); rows.push_back({Q(1), Q(0) - tu, Q(0), Q(0), c[i] - tu * s[i], Q(0) - tu * N.hv}); } }
      // The equations are solved for R and the height of the centre first, then for the radii of the spheres, for r
      // last: what is not needed keeps the value of the file (r is the number the designer typed in).
      Q val[5] = {T0.R, H(T0.c), Q(0), Q(0), T0.r}; int pivRow[5] = {-1, -1, -1, -1, -1}; std::vector<char> used(rows.size(), 0);
      for (int i = 0; i < 2; ++i) if (col[i] >= 0) val[col[i]] = lengthNear(in.surfs[reps[cn[i]]].r, 0.25 * tol);
      for (int v = 0; v < 5; ++v) { if ((v == 2 || v == 3) && col[v - 2] != v) continue;
        int pr = -1; for (size_t k = 0; k < rows.size() && pr < 0; ++k) if (!used[k] && rows[k][v].sign() != 0) pr = (int)k;
        if (pr < 0) continue;
        used[pr] = 1; pivRow[v] = pr; const Q pv = rows[pr][v]; for (Q& e : rows[pr]) e = e / pv;
        for (size_t k = 0; k < rows.size(); ++k) if ((int)k != pr && rows[k][v].sign() != 0) { const Q f = rows[k][v]; for (int j = 0; j < 6; ++j) rows[k][j] = rows[k][j] - f * rows[pr][j]; } }
      for (size_t k = 0; k < rows.size(); ++k) if (!used[k]) { for (int j = 0; j < 6; ++j) if (rows[k][j].sign() != 0) return false; }  // (what is left over must say nothing)
      for (int v = 0; v < 5; ++v) if (pivRow[v] >= 0) { Q acc = rows[pivRow[v]][5]; for (int j = 0; j < 5; ++j) if (j != v && pivRow[j] < 0) acc = acc - rows[pivRow[v]][j] * val[j]; val[v] = acc; }
      const Q R = val[0], z0 = val[1], r = val[4]; Q x[2], y[2];
      if (!(r.sign() > 0 && r < R) || std::fabs(R.toDouble() - LT.r) > tol || std::fabs(r.toDouble() - LT.r2) > tol) return false;
      { const double w[3] = {LT.o[0] - ptd[0], LT.o[1] - ptd[1], LT.o[2] - ptd[2]}; if (std::fabs(z0.toDouble() - dot3(w, aud)) > tol) return false; }
      for (int i = 0; i < 2; ++i) { x[i] = r * c[i]; y[i] = r * s[i]; if (!((R + x[i]).sign() > 0)) return false;
        const double dph = std::atan2(y[i].toDouble(), x[i].toDouble()) - phi[i]; if (r0 * std::fabs(std::remainder(dph, 6.283185307179586)) > std::sqrt(8 * tol * r0) + 2 * tol) return false; }  // (the circle is where the file has it: where surfaces touch, a distance off by the tolerance moves it by the root of that)
      if (x[0] == x[1] && y[0] == y[1]) return false;
      // no neighbour may cross the arc a second time: its other point on the tube is not on the arc's side of the chord
      { const Q nx = Q(d1) * (y[1] - y[0]), ny = Q(0) - Q(d1) * (x[1] - x[0]);
        for (int i = 0; i < 2; ++i) { const Nb& N = nb[i]; Q px, py;
          if (N.kind == 0) { px = Q(0) - x[i]; py = y[i]; }
          else if (N.kind == 1) { px = x[i]; py = Q(0) - y[i]; }
          else if (N.kind == 3) { const Q ux = N.t * Q(N.up), la = Q(-2) * (x[i] * ux + y[i]) / (ux * ux + Q(1)); px = x[i] + la * ux; py = y[i] + la; if (!(((z0 + y[i] - N.hv) * Q(N.up)).sign() > 0)) return false; }
          else { const Q sx = Q(0) - R, sy = N.hs - z0, f = Q(2) * (x[i] * sx + y[i] * sy) / (sx * sx + sy * sy); px = f * sx - x[i]; py = f * sy - y[i]; }
          if ((nx * (px - x[0]) + ny * (py - y[0])).sign() > 0) return false; } }
      const Q nx = Q(d1) * (y[1] - y[0]), ny = Q(0) - Q(d1) * (x[1] - x[0]);  // from the chord towards the arc
      // spheres: through their circle (one that touches has the radius solved for, which is the same thing)
      for (int i = 0; i < 2; ++i) { Nb& N = nb[i]; if (N.kind != 2) continue;
        const Q dh = z0 + y[i] - N.hs, r2 = (R + x[i]) * (R + x[i]) + dh * dh;
        if (!(r2 == N.X.sp.r2)) { if (adjusted.count(cn[i]) || std::fabs(std::sqrt(r2.toDouble()) - in.surfs[reps[cn[i]]].r) > tol) return false; N.X.sp.r2 = r2; N.changed = true; } }
      if (one) {
        // The torus is a bead on (a groove in) one surface: its face and its two circles are taken out, the two faces
        // of the surface on either side become one, and the ring is added (taken away) at the end as for the others.
        const Q dx = x[1] - x[0], dy = y[1] - y[0];
        if ((nb[0].kind == 0 && dy.sign() != 0) || (nb[0].kind == 1 && dx.sign() != 0) || outwardOf(side[0]) != outwardOf(side[1])) return false;
        for (int i = 0; i < 2; ++i) {  // each circle is a whole boundary of the neighbour
          std::set<int> ts; for (int h : LS[i]) ts.insert(tw[h]);
          size_t n = 0; for (int h = tw[LS[i][0]];;) { if (!ts.count(h) || ++n > ts.size()) return false; h = nxt[h]; if (h == tw[LS[i][0]]) break; }
          if (n != ts.size()) return false; }
        for (int i = 0; i < 2; ++i) if (nb[i].changed) { xs[cn[i]] = nb[i].X; adjusted.insert(cn[i]); }
        const Torus Tn{pt + au * z0, au, R, r}; xs[ct].to = Tn; adjusted.insert(ct);
        for (int i = 0; i < 2; ++i) for (int h : LS[i]) { alive[h] = 0; alive[tw[h]] = 0; nuse[hEdge[h]] = 0; }
        fuf[ffind(side[0])] = ffind(side[1]); chordGone.insert(g);
        chordRims.push_back({Tn, x[0], y[0], x[1], y[1], d1 > 0, sg > 0});
        return true;
      }
      // the surface through the two circles
      XSurf X; LooseSurface L; const Q dx = x[1] - x[0], dy = y[1] - y[0], h0 = z0 + y[0], rho0 = R + x[0]; bool newSame; const V3 onAx = pt + au * h0;
      toD(onAx, L.o); for (int k = 0; k < 3; ++k) L.a[k] = aud[k]; L.r = rho0.toDouble();
      if (dy.sign() == 0) { X.kind = 0; X.pl = Plane{au, dot(au, onAx)}; L.kind = 0; L.type = "PLANE"; newSame = (Q(sg) * ny).sign() > 0;
        for (const XSurf& O : xs) if (O.kind == 0 && isZero(cross(O.pl.n, au)) && dot(O.pl.n, onAx) == O.pl.d) return false; }
      else if (dx.sign() == 0) { X.kind = 1; X.cy = Cylinder{pt, au, rho0 * rho0}; L.kind = 1; L.type = "CYLINDRICAL_SURFACE"; newSame = (Q(sg) * nx).sign() > 0;
        for (const XSurf& O : xs) if (O.kind == 1 && sameCylinder(O.cy, X.cy)) return false; }
      else { const Q hv = h0 - rho0 * dy / dx; const int up = (h0 - hv).sign(); X.kind = 3; X.co = Cone{pt + au * hv, au * Q(up), (dx / dy) * (dx / dy)}; L.kind = 3; L.type = "CONICAL_SURFACE"; newSame = (Q(sg) * nx).sign() > 0;
        for (int k = 0; k < 3; ++k) L.a[k] = up * aud[k]; L.ang = std::atan(std::fabs((dx / dy).toDouble()));
        for (const XSurf& O : xs) if (O.kind == 3 && isZero(O.co.v - X.co.v) && isZero(cross(O.co.a, X.co.a)) && dot(O.co.a, X.co.a).sign() > 0 && O.co.k == X.co.k) return false; }
      // all is exact: the neighbours and the torus are set, the faces of the torus are faces on the new surface
      for (int i = 0; i < 2; ++i) if (nb[i].changed) { xs[cn[i]] = nb[i].X; adjusted.insert(cn[i]); }
      const Torus Tn{pt + au * z0, au, R, r}; xs[ct].to = Tn; adjusted.insert(ct);
      const int ns = (int)work.surfs.size(); work.surfs.push_back(L); cls.push_back((int)xs.size()); opp.push_back(0); reps.push_back(ns); xs.push_back(X);
      for (size_t f = 0; f < NF; ++f) if (ffind((int)f) == g) { chordUndo.push_back({(int)f, work.faces[f].surf, work.faces[f].same}); work.faces[f].surf = ns; work.faces[f].same = newSame; }
      chordRims.push_back({Tn, x[0], y[0], x[1], y[1], d1 > 0, sg > 0});
      if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: chord rim: R %.9g r %.9g z0 %.9g, circles (%.9g, %.9g) (%.9g, %.9g), %s, %s; neighbours %d %d\n", R.toDouble(), r.toDouble(), z0.toDouble(), x[0].toDouble(), y[0].toDouble(), x[1].toDouble(), y[1].toDouble(), d1 > 0 ? "ccw" : "cw", sg > 0 ? "added" : "taken away", nb[0].kind, nb[1].kind);
      return true;
    };
    for (auto& gl : loopsOfTorus) {
      const int g = gl.first; auto& LS = gl.second;
      const int ct = cls[in.faces[g].surf]; const Torus& T = xs[ct].to; if (LS.size() != 2) continue;
      int side[2] = {-1, -1}; bool ok = true;
      for (int i = 0; i < 2 && ok; ++i) for (int h : LS[i]) { const int o = tw[h] >= 0 && alive[tw[h]] ? ffind(hFace[tw[h]]) : -1; if (o < 0 || o == g || (side[i] >= 0 && side[i] != o)) { ok = false; break; } side[i] = o; }
      if (!ok || side[0] == side[1]) continue;
      auto tangentRim = [&]() -> bool {
      int ip = xs[cls[in.faces[side[0]].surf]].kind == 0 ? 0 : 1; const int cp = cls[in.faces[side[ip]].surf], cc = cls[in.faces[side[1 - ip]].surf];
      if (xs[cp].kind != 0 || xs[cc].kind != 1) return false;
      const Plane& P = xs[cp].pl; const Cylinder& C = xs[cc].cy;
      // The torus was rounded for itself, and so were the plane and the cylinder: the three then touch only by luck
      // (docs/REALCORPUS.md, 2026-12-03: the most frequent rounding of the real files was refused for this). Where the
      // file says they touch (within the tolerance), the torus is derived from the other two: its axis is the
      // cylinder's, its centre lies on it at the distance r from the plane, R is the cylinder's radius -+ r.
      if (isZero(cross(P.n, C.a))) {
        const LooseSurface& LT = in.surfs[reps[ct]]; const LooseSurface& LP = in.surfs[reps[cp]]; const LooseSurface& LC = in.surfs[reps[cc]];
        double ut[3], up[3], uc[3]; unit(LT.a, ut); unit(LP.a, up); unit(LC.a, uc);
        const double wp[3] = {LT.o[0] - LP.o[0], LT.o[1] - LP.o[1], LT.o[2] - LP.o[2]};
        const int io = std::fabs(LC.r - (LT.r + LT.r2)) <= tol ? 1 : std::fabs(LC.r - (LT.r - LT.r2)) <= tol ? -1 : 0;  // the cylinder touches the outside / the inside of the ring
        Q rc, la; const Q e0 = dot(P.n, T.c) - P.d, pa = dot(P.n, C.a);
        if (io != 0 && crossLen(ut, up) <= 8 * angTol && crossLen(ut, uc) <= 8 * angTol && offAxis(LT.o, LC.o, uc) <= tol && std::fabs(std::fabs(dot3(up, wp)) - LT.r2) <= tol
            && e0.sign() != 0 && rationalSqrt(C.r2, rc) && rationalSqrt(dot(C.a, C.a), la)) {
          const Q r = T.r, R = io > 0 ? rc - r : rc + r, lenN = (pa.sign() < 0 ? Q(0) - pa : pa) / la;
          const Q t = (P.d + Q(e0.sign()) * r * lenN - dot(P.n, C.c)) / pa; const V3 cn = C.c + C.a * t;
          double cd[3]; toD(cn, cd); const double mv[3] = {cd[0] - LT.o[0], cd[1] - LT.o[1], cd[2] - LT.o[2]};
          if (r < R && len3(mv) <= tol && std::fabs(R.toDouble() - LT.r) <= tol) xs[ct].to = Torus{cn, dot(C.a, T.a).sign() < 0 ? C.a * Q(-1) : C.a, R, r};
        }
      }
      if (!isZero(cross(P.n, T.a)) || !isZero(cross(C.a, T.a)) || !isZero(cross(T.c - C.c, C.a))) return false;
      const Q e = dot(P.n, T.c) - P.d; if (!(e * e == T.r * T.r * dot(P.n, P.n))) return false;                 // the plane touches the torus
      if (!(C.r2 == (T.R + T.r) * (T.R + T.r)) && !(C.r2 == (T.R - T.r) * (T.R - T.r))) return false;          // so does the cylinder
      // which way round the two boundaries run about the axis (they must run opposite ways)
      double od[3], ad[3], e1[3], e2[3]; toD(T.c, od); toD(T.a, ad); { const double l = len3(ad); for (double& x : ad) x /= l; }
      { int sm = 0; for (int k = 1; k < 3; ++k) if (std::fabs(ad[k]) < std::fabs(ad[sm])) sm = k; double ex[3] = {0, 0, 0}; ex[sm] = 1; e1[0] = ad[1] * ex[2] - ad[2] * ex[1]; e1[1] = ad[2] * ex[0] - ad[0] * ex[2]; e1[2] = ad[0] * ex[1] - ad[1] * ex[0]; const double l = len3(e1); for (double& x : e1) x /= l; e2[0] = ad[1] * e1[2] - ad[2] * e1[1]; e2[1] = ad[2] * e1[0] - ad[0] * e1[2]; e2[2] = ad[0] * e1[1] - ad[1] * e1[0]; }
      double wind[2];
      for (int i = 0; i < 2; ++i) {
        std::vector<std::array<double, 3>> G; G.push_back(in.verts[orig(LS[i][0])]); for (int h : LS[i]) guideOf(h, G);
        double tot = 0, prev = 0; for (size_t k = 0; k < G.size(); ++k) { const double d[3] = {G[k][0] - od[0], G[k][1] - od[1], G[k][2] - od[2]}; const double th = std::atan2(dot3(d, e2), dot3(d, e1)); if (k) { double dl = th - prev; while (dl > 3.141592653589793) dl -= 6.283185307179586; while (dl <= -3.141592653589793) dl += 6.283185307179586; tot += dl; } prev = th; }
        wind[i] = tot;
      }
      if (!(std::fabs(wind[0]) > 3 && std::fabs(wind[1]) > 3 && wind[0] * wind[1] < 0)) return false;
      // the sharp circle: a new closed edge, used once by the planar face and once by the cylindrical face
      const double rho = std::sqrt(C.r2.toDouble()); double nd[3]; toD(P.n, nd); const double hh = (P.d.toDouble() - dot3(nd, od)) / dot3(nd, ad);  // the plane's height above the centre of the torus, along the axis
      LooseCurve cv; cv.kind = 1; for (int k = 0; k < 3; ++k) { cv.o[k] = od[k] + hh * ad[k]; cv.a[k] = ad[k]; }
      work.curves.push_back(cv); work.verts.push_back({cv.o[0] + rho * e1[0], cv.o[1] + rho * e1[1], cv.o[2] + rho * e1[2]});
      // the torus runs along its boundary the other way than the neighbour does: the neighbour of loop i winds as -wind[i]
      LooseEdge ne; ne.v0 = ne.v1 = (int)work.verts.size() - 1; ne.curve = (int)work.curves.size() - 1; ne.same = -wind[ip] > 0;  // forward = the way the planar face runs
      work.edges.push_back(ne); const int E = (int)work.edges.size() - 1; uses.push_back({-1, -1}); nuse.push_back(2);
      for (int i = 0; i < 2; ++i) {
        int keep = -1;
        for (int h : LS[i]) { alive[h] = 0; nuse[hEdge[h]] = 0; const int o = tw[h]; if (keep < 0) keep = o; else alive[o] = 0; }  // (the old edges are no edges any more)
        nxt[keep] = prv[keep] = keep; hEdge[keep] = E; hFwd[keep] = i == ip; uses[E][i == ip ? 0 : 1] = keep;
      }
      rims.push_back({cp, cc, ct}); return true; };
      if (tangentRim()) continue;
      chordRim(g, LS, side);
    } }
  const int NH = (int)hEdge.size();
  // vertices that stay: more than two edges, or two edges that are not one curve
  std::vector<std::vector<int>> vEdges(in.verts.size());
  for (size_t e = 0; e < in.edges.size(); ++e) if (nuse[e] == 2 && alive[uses[e][0]]) { vEdges[in.edges[e].v0].push_back((int)e); vEdges[in.edges[e].v1].push_back((int)e); }
  // (a vertex with two edges lies between the same two faces on both: one curve, unless the point is the apex of a cone)
  std::vector<char> kept(in.verts.size(), 0);
  for (size_t v = 0; v < in.verts.size(); ++v) {
    const auto& E = vEdges[v]; if (E.empty()) continue;
    if (E.size() != 2) { kept[v] = 1; continue; }
    for (const XSurf& X : xs) if (X.kind == 3) { double vd[3]; toD(X.co.v, vd); const double d[3] = {vd[0] - in.verts[v][0], vd[1] - in.verts[v][1], vd[2] - in.verts[v][2]}; if (len3(d) <= lim) kept[v] = 1; }
  }
  // ---- 3. the vertices: the exact point where the surfaces around it meet
  MixedSolid m; std::vector<int> vid(in.verts.size(), -1);
  // (the curved surfaces in the order of the result)
  for (XSurf& X : xs) { if (X.kind == 1) { X.idx = (int)m.cyls.size(); m.cyls.push_back(X.cy); } else if (X.kind == 2) { X.idx = (int)m.sphs.size(); m.sphs.push_back(X.sp); } else if (X.kind == 3) { X.idx = (int)m.cones.size(); m.cones.push_back(X.co); } else if (X.kind == 4) { X.idx = (int)m.tori.size(); m.tori.push_back(X.to); } }
  auto linePoly = [&](const XSurf& X, const V3& lp, const V3& ld) {
    if (X.kind == 0) return Poly({dot(X.pl.n, lp) - X.pl.d, dot(X.pl.n, ld)});
    if (X.kind == 1) return lineCylinderPoly(X.cy, lp, ld);
    if (X.kind == 2) return lineSpherePoly(X.sp, lp, ld);
    if (X.kind == 3) return lineConePoly(X.co, lp, ld);
    return lineTorusPoly(X.to, lp, ld);
  };
  auto onSurf = [&](const XSurf& X, const V3& p) {
    if (X.kind == 0) return dot(X.pl.n, p) == X.pl.d;
    if (X.kind == 1) return cylinderSide(X.cy, p) == 0;
    if (X.kind == 2) return dot(p - X.sp.c, p - X.sp.c) == X.sp.r2;
    if (X.kind == 3) return coneSide(X.co, p) == 0;
    return torusSide(X.to, p) == 0;
  };
  auto nearPlane = [&](const Plane& P, const double* p) { double n[3]; toD(P.n, n); return std::fabs(dot3(n, p) - P.d.toDouble()) <= lim * len3(n); };
  std::vector<std::vector<int>> vSurf(in.verts.size());
  for (int h = 0; h < NH; ++h) if (alive[h]) { const int v = orig(h); if (kept[v]) { const int c = cls[in.faces[hFace[h]].surf]; if (std::find(vSurf[v].begin(), vSurf[v].end(), c) == vSurf[v].end()) vSurf[v].push_back(c); } }
  // ---- 3a. curves in which two curved surfaces cross outside any rational plane. Their vertices and arcs are not
  // built here: the Boolean builds them. The two surfaces as solids (long enough for the model) are intersected, the
  // result is cut by every other surface that passes through a vertex of the curve, and the exact vertices and arcs of
  // the curve are taken over from the pieces.
  std::vector<int> twin(NH, -1); for (size_t e = 0; e < in.edges.size(); ++e) if (nuse[e] == 2) { twin[uses[e][0]] = uses[e][1]; twin[uses[e][1]] = uses[e][0]; }
  struct PoolV { MVertex mv; int my = -1; }; struct PoolArc { int a, b, mid, g0, g1; };
  std::vector<PoolV> pool; std::map<std::pair<int, int>, std::vector<PoolArc>> hardArcs;
  auto gidOf = [&](int c) { const XSurf& X = xs[c]; return X.kind == 1 ? X.idx : X.kind == 2 ? (int)m.cyls.size() + X.idx : (int)m.cyls.size() + (int)m.sphs.size() + X.idx; };
  // the value of the form of a surface at a point whose coordinates are built on one root: is it zero?
  auto onSurfAlg = [&](const XSurf& X, const MVertex& mv) {
    const AlgReal* base = nullptr; for (int k = 0; k < 3; ++k) if (!mv.c[k].isRational()) { if (base && !AlgReal::sameBase(*base, mv.c[k])) return false; if (!base) base = &mv.c[k]; }
    if (!base) return onSurf(X, V3(mv.c[0].lo(), mv.c[1].lo(), mv.c[2].lo()));
    Poly x[3]; for (int k = 0; k < 3; ++k) x[k] = mv.c[k].isRational() ? Poly({mv.c[k].lo()}) : mv.c[k].inBase();
    auto lin = [&](const V3& n, const Q& d) { return scaled(x[0], n[0]) + scaled(x[1], n[1]) + scaled(x[2], n[2]) + Poly({Q(0) - d}); };
    auto sq = [&](const V3& o) { Poly r; for (int k = 0; k < 3; ++k) { const Poly w = x[k] + Poly({Q(0) - o[k]}); r = k ? r + w * w : w * w; } return r; };
    Poly g;
    if (X.kind == 0) g = lin(X.pl.n, X.pl.d);
    else if (X.kind == 1) { const Poly wa = lin(X.cy.a, dot(X.cy.a, X.cy.c)); g = scaled(sq(X.cy.c), dot(X.cy.a, X.cy.a)) + scaled(wa * wa, Q(-1)) + Poly({Q(0) - X.cy.r2 * dot(X.cy.a, X.cy.a)}); }
    else if (X.kind == 2) g = sq(X.sp.c) + Poly({Q(0) - X.sp.r2});
    else if (X.kind == 3) { const Poly wa = lin(X.co.a, dot(X.co.a, X.co.v)); g = scaled(sq(X.co.v), dot(X.co.a, X.co.a)) + scaled(wa * wa, Q(0) - (Q(1) + X.co.k)); }
    else return false;
    return base->baseRoot().signOf(g) == 0;
  };
  // (looking into a refusal, GEONEL_STEPDBG: how far the vertex of the file lies from each surface as the file has it, and from the exact one)
  auto looseDist = [&](const LooseSurface& L, const double* p) {
    double u[3]; unit(L.a, u); const double w[3] = {p[0] - L.o[0], p[1] - L.o[1], p[2] - L.o[2]}; const double h = dot3(w, u), rho = crossLen(w, u);
    if (L.kind == 0) return std::fabs(h);
    if (L.kind == 1) return std::fabs(rho - L.r);
    if (L.kind == 2) return std::fabs(len3(w) - L.r);
    if (L.kind == 3) return std::fabs((rho - L.r - h * std::tan(L.ang)) * std::cos(L.ang));
    return std::fabs(std::hypot(rho - L.r, h) - L.r2);
  };
  auto looseNormal = [&](const LooseSurface& L, const double* p, double* n) {
    double u[3]; unit(L.a, u); const double w[3] = {p[0] - L.o[0], p[1] - L.o[1], p[2] - L.o[2]}; const double h = dot3(w, u); double q[3]; for (int k = 0; k < 3; ++k) q[k] = w[k] - h * u[k]; const double rho = len3(q);
    if (L.kind == 0) { for (int k = 0; k < 3; ++k) n[k] = u[k]; return; }
    if (L.kind == 2) { const double l = len3(w); for (int k = 0; k < 3; ++k) n[k] = l > 0 ? w[k] / l : 0; return; }
    for (int k = 0; k < 3; ++k) q[k] = rho > 0 ? q[k] / rho : 0;
    if (L.kind == 1) { for (int k = 0; k < 3; ++k) n[k] = q[k]; return; }
    if (L.kind == 3) { for (int k = 0; k < 3; ++k) n[k] = q[k] * std::cos(L.ang) - u[k] * std::sin(L.ang); return; }
    const double dr = rho - L.r, l = std::hypot(dr, h); for (int k = 0; k < 3; ++k) n[k] = l > 0 ? (q[k] * dr + u[k] * h) / l : 0;
  };
  auto exactDist = [&](const XSurf& X, const double* p) {
    LooseSurface L; L.kind = X.kind;
    if (X.kind == 0) { toD(X.pl.n, L.a); const double l2 = dot3(L.a, L.a); for (int k = 0; k < 3; ++k) L.o[k] = L.a[k] * X.pl.d.toDouble() / l2; }
    else if (X.kind == 1) { toD(X.cy.c, L.o); toD(X.cy.a, L.a); L.r = std::sqrt(X.cy.r2.toDouble()); }
    else if (X.kind == 2) { toD(X.sp.c, L.o); L.r = std::sqrt(X.sp.r2.toDouble()); }
    else if (X.kind == 3) { toD(X.co.v, L.o); toD(X.co.a, L.a); L.r = 0; L.ang = std::atan(std::sqrt(X.co.k.toDouble())); }
    else { toD(X.to.c, L.o); toD(X.to.a, L.a); L.r = X.to.R.toDouble(); L.r2 = X.to.r.toDouble(); }
    return looseDist(L, p);
  };
  auto diag = [&](size_t v, double bestd) {
    if (!std::getenv("GEONEL_STEPDBG")) return;
    const double* at = in.verts[v].data();
    std::printf("dbg: corner %zu (%.10g %.10g %.10g) tol %.3g ext %.4g best %.4g, %zu edges:", v, at[0], at[1], at[2], tol, ext, bestd, vEdges[v].size());
    for (int c : vSurf[v]) { double worst = 0; for (size_t si = 0; si < NS; ++si) if (cls[si] == c) worst = std::max(worst, looseDist(in.surfs[si], at)); const LooseSurface& L = in.surfs[reps[c]]; double nn[3]; looseNormal(L, at, nn); std::printf(" [%s r=%.9g r2=%.9g ang=%.9g file-dist %.3g exact-dist %.3g n=(%.9f,%.9f,%.9f)]", L.type.c_str(), L.r, L.r2, L.ang, worst, exactDist(xs[c], at), nn[0], nn[1], nn[2]); }
    std::printf("\n");
  };
  // ---- 3 (first part). The corners that planes decide: three planes, or two planes and one more surface along their
  // line (the planes of the file, and rational planes that two curved surfaces of the corner share). These need
  // nothing from 3a, so they are done before it: a file whose corners do not fit is refused before any Boolean is run
  // (until 2026-12-05 the Booleans of 3a came first - tens of seconds, on real parts minutes, before such a refusal).
  auto setRatAt = [&](size_t v, const V3& x, MVertex& mv) { const double* at = in.verts[v].data(); const auto& S = vSurf[v]; for (int c : S) if (!onSurf(xs[c], x)) diag(v, -1); for (int c : S) if (!onSurf(xs[c], x)) fail(std::to_string(S.size()) + " surfaces meet in a corner" + where(at) + ", but the exact surfaces do not pass through one point"); for (int k = 0; k < 3; ++k) { mv.c[k] = AlgReal(x[k]); mv.p[k] = x[k].toDouble(); } };
  auto byPlanes = [&](size_t v, MVertex& mv) {
    const double* at = in.verts[v].data(); const auto& S = vSurf[v]; bool done = false;
    auto setRat = [&](const V3& x) { setRatAt(v, x, mv); done = true; };
    std::vector<Plane> P;
    for (int c : S) if (xs[c].kind == 0) P.push_back(xs[c].pl);
    for (size_t i = 0; i < S.size(); ++i) for (size_t j = i + 1; j < S.size(); ++j) if (xs[S[i]].kind != 0 && xs[S[j]].kind != 0) for (const Plane& D : sharedPlanes(xs[S[i]], xs[S[j]])) if (nearPlane(D, at)) P.push_back(D);
    { double best = 0; int bi = -1, bj = -1, bk = -1; std::vector<std::array<double, 3>> nd(P.size());
      for (size_t i = 0; i < P.size(); ++i) { toD(P[i].n, nd[i].data()); const double l = len3(nd[i].data()); for (int k = 0; k < 3; ++k) nd[i][k] /= l; }
      for (size_t i = 0; i < P.size(); ++i) for (size_t j = i + 1; j < P.size(); ++j) for (size_t k = j + 1; k < P.size(); ++k) {
        const double c[3] = {nd[j][1] * nd[k][2] - nd[j][2] * nd[k][1], nd[j][2] * nd[k][0] - nd[j][0] * nd[k][2], nd[j][0] * nd[k][1] - nd[j][1] * nd[k][0]}; const double det = std::fabs(dot3(nd[i].data(), c));
        if (det > best) { best = det; bi = (int)i; bj = (int)j; bk = (int)k; }
      }
      V3 x;
      if (bi >= 0 && best > 1e-9 && heal_detail::solve3(P[bi].n, P[bi].d, P[bj].n, P[bj].d, P[bk].n, P[bk].d, x)) setRat(x);
      if (!done) {
        double bestc = 0; int ci = -1, cj = -1;
        for (size_t i = 0; i < P.size(); ++i) for (size_t j = i + 1; j < P.size(); ++j) { const double c = crossLen(nd[i].data(), nd[j].data()); if (c > bestc) { bestc = c; ci = (int)i; cj = (int)j; } }
        if (ci >= 0 && bestc > 1e-9) {
          const V3 ld = cross(P[ci].n, P[cj].n), lp = cross(P[cj].n * P[ci].d - P[ci].n * P[cj].d, ld) * (Q(1) / dot(ld, ld));
          double lpd[3], ldd[3]; toD(lp, lpd); toD(ld, ldd);
          bool found = false; AlgReal t;
          for (int c : S) {
            if (xs[c].kind == 0) continue;
            const Poly f = linePoly(xs[c], lp, ld); if (f.deg() < 1) continue;
            double bestd = 1e300;
            for (const AlgReal& r : AlgReal::roots(f)) { const double td = r.toDouble(); const double d[3] = {lpd[0] + td * ldd[0] - at[0], lpd[1] + td * ldd[1] - at[1], lpd[2] + td * ldd[2] - at[2]}; if (len3(d) < bestd) { bestd = len3(d); t = r; } }
            if (bestd > lim) diag(v, bestd);
            if (bestd > lim) fail("a corner" + where(at) + ": the exact surfaces around it meet further away than the tolerance allows");
            found = true; break;
          }
          if (found) {
            for (int c : S) if (t.signOf(linePoly(xs[c], lp, ld)) != 0) diag(v, -2);
            for (int c : S) if (t.signOf(linePoly(xs[c], lp, ld)) != 0) fail(std::to_string(S.size()) + " surfaces meet in a corner" + where(at) + ", but the exact surfaces do not pass through one point");
            for (int k = 0; k < 3; ++k) { mv.c[k] = t.affine(lp[k], ld[k]); mv.p[k] = mv.c[k].toDouble(); }
            done = true;
          }
        }
      }
    }
    return done;
  };
  std::vector<MVertex> cornerV(in.verts.size()); std::vector<char> cornerDone(in.verts.size(), 0);
  for (size_t v = 0; v < in.verts.size(); ++v) if (kept[v] && (cornerDone[v] = byPlanes(v, cornerV[v]))) { const double d[3] = {cornerV[v].p[0] - in.verts[v][0], cornerV[v].p[1] - in.verts[v][1], cornerV[v].p[2] - in.verts[v][2]}; if (len3(d) > lim) fail("a corner" + where(in.verts[v].data()) + " would have to move by more than the tolerance allows"); }
  // A corner that planes do not decide is a point of a curve of two curved surfaces: the vertex the Boolean of 3a made there.
  auto fromPoolOf = [&](size_t v) {
    const double* at = in.verts[v].data(); const auto& S = vSurf[v]; int fromPool = -1;
    double best = lim;
      for (size_t i = 0; i < pool.size(); ++i) { const double d[3] = {pool[i].mv.p[0] - at[0], pool[i].mv.p[1] - at[1], pool[i].mv.p[2] - at[2]}; if (len3(d) > best) continue; bool on = true; for (int c : S) on = on && onSurfAlg(xs[c], pool[i].mv); if (on) { best = len3(d); fromPool = (int)i; } }
    return fromPool;
  };
  auto apexNear = [&](size_t v) { const double* at = in.verts[v].data(); for (int c : vSurf[v]) if (xs[c].kind == 3) { double vd[3]; toD(xs[c].co.v, vd); const double d[3] = {vd[0] - at[0], vd[1] - at[1], vd[2] - at[2]}; if (len3(d) <= lim) return true; } return false; };
  auto failCorner = [&](size_t v) {
    const double* at = in.verts[v].data(); const auto& S = vSurf[v];
    if (std::getenv("GEONEL_STEPDBG")) {  // (the vertices the Booleans made nearest to it, and which of its surfaces each is on)
      std::vector<std::pair<double, size_t>> nearest; for (size_t i = 0; i < pool.size(); ++i) { const double d[3] = {pool[i].mv.p[0] - at[0], pool[i].mv.p[1] - at[1], pool[i].mv.p[2] - at[2]}; nearest.emplace_back(len3(d), i); }
      std::sort(nearest.begin(), nearest.end()); std::printf("dbg: corner %zu (%.10g %.10g %.10g) is none of the %zu vertices of the curves (tolerance %.3g):", v, at[0], at[1], at[2], pool.size(), lim);
      for (size_t i = 0; i < nearest.size() && i < 4; ++i) { std::printf(" [%.3g away, on", nearest[i].first); for (int c : S) std::printf(" %d", (int)onSurfAlg(xs[c], pool[nearest[i].second].mv)); std::printf("]"); }
      std::printf("\n"); diag(v, -3);
    }
      std::string names; for (int c : S) names += (names.empty() ? "" : ", ") + in.surfs[reps[c]].type;
      fail("a corner" + where(at) + " through which fewer than two planes pass (there meet: " + names + "): not taken in yet");
  };
  // ---- 3a (the Booleans). The pairs with the fewest cutting surfaces first; as soon as every curve through a corner
  // that planes do not decide is built, the corner is looked for among their vertices - if it is not there, the file
  // is refused then, not after the remaining pairs. (A later pair could bring it only by coincidence: a vertex of a
  // curve of two surfaces that are not both among the corner's, lying on all of the corner's surfaces. Until 2026-12-05
  // such a vertex would have been taken; now the file is refused - a refusal more, never another solid.)
  { std::map<std::pair<int, int>, std::vector<int>> thirds;
    for (int h = 0; h < NH; ++h) {
      if (!alive[h] || h > twin[h]) continue;
      const int ca = cls[in.faces[hFace[h]].surf], cb = cls[in.faces[hFace[twin[h]]].surf]; const LooseEdge& E = in.edges[hEdge[h]];
      if (xs[ca].kind < 1 || xs[ca].kind > 3 || xs[cb].kind < 1 || xs[cb].kind > 3) continue;
      bool planar = false; for (const Plane& D : sharedPlanes(xs[ca], xs[cb])) planar = planar || (nearPlane(D, in.verts[E.v0].data()) && nearPlane(D, in.verts[E.v1].data()));
      if (planar) continue;
      auto& T = thirds[{std::min(ca, cb), std::max(ca, cb)}];
      for (int v : {E.v0, E.v1}) if (kept[v]) for (int c : vSurf[v]) if (c != ca && c != cb && std::find(T.begin(), T.end(), c) == T.end()) T.push_back(c);
    }
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const auto& q : in.verts) for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], q[a] - ext); hi[a] = std::max(hi[a], q[a] + ext); }
    auto prim = [&](int c) {
      const XSurf& X = xs[c];
      if (X.kind == 2) return toMixed(BallSolid{X.sp});
      if (X.kind != 1 && X.kind != 3) fail("a curve of two curved surfaces that a " + in.surfs[reps[c]].type + " crosses: not taken in yet");
      double od[3], ad[3]; toD(X.kind == 1 ? X.cy.c : X.co.v, od); toD(X.kind == 1 ? X.cy.a : X.co.a, ad); const double aa = dot3(ad, ad); double hmin = 1e300, hmax = -1e300;
      for (int k = 0; k < 8; ++k) { const double w[3] = {(k & 1 ? hi[0] : lo[0]) - od[0], (k & 2 ? hi[1] : lo[1]) - od[1], (k & 4 ? hi[2] : lo[2]) - od[2]}; const double hh = dot3(w, ad) / aa; hmin = std::min(hmin, hh); hmax = std::max(hmax, hh); }
      const double mg = 0.37 * (hmax - hmin); auto grid = [](double x) { return Q::fromDouble(std::floor(x * 64 + 0.5) / 64); };
      if (X.kind == 1) return toMixed(CylinderSolid{X.cy, grid(hmin - mg), grid(hmax + mg)});
      if (!(hmax + mg > 0)) fail("a cone that lies outside the model");
      return toMixed(ConeSolid{X.co, Q(0), grid(hmax + mg)});
    };
    const double bc[3] = {0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])}, bd[3] = {hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}; const double reach = 2 * len3(bd) + 1;
    // (looking into a slow file, GEONEL_STEPDBG: how long the numbers of an exact surface are - the bits of its longest numerator or denominator)
    auto bitsOf = [&](int c) { size_t b = 0; auto q = [&](const Q& x) { b = std::max(b, std::max(x.n.bitLen(), x.d.bitLen())); }; auto v = [&](const V3& x) { for (int k = 0; k < 3; ++k) q(x[k]); }; const XSurf& X = xs[c];
      if (X.kind == 0) { v(X.pl.n); q(X.pl.d); } else if (X.kind == 1) { v(X.cy.c); v(X.cy.a); q(X.cy.r2); } else if (X.kind == 2) { v(X.sp.c); q(X.sp.r2); } else if (X.kind == 3) { v(X.co.v); v(X.co.a); q(X.co.k); } return b; };
    std::vector<std::pair<std::pair<int, int>, std::vector<int>>> order(thirds.begin(), thirds.end());
    std::stable_sort(order.begin(), order.end(), [](const auto& x, const auto& y) { return x.second.size() < y.second.size(); });
    // per corner that waits for a curve: how many of the pairs among its surfaces are still to be built
    std::vector<int> waits(in.verts.size(), -1);
    for (size_t v = 0; v < in.verts.size(); ++v) {
      if (!kept[v] || cornerDone[v] || apexNear(v)) continue;
      const auto& S = vSurf[v]; int n = 0;
      for (const auto& o : order) n += std::find(S.begin(), S.end(), o.first.first) != S.end() && std::find(S.begin(), S.end(), o.first.second) != S.end();
      if (!n) failCorner(v);
      waits[v] = n;
    }
    for (const auto& entry : order) {
      const std::pair<int, int>& pr = entry.first; const std::vector<int>& T = entry.second;  // (named, not bound: the lambdas below use them)
      std::vector<MixedSolid> pcs;
      if (std::getenv("GEONEL_STEPDBG")) { std::printf("dbg: pair of classes %d (%s, %zu bits) and %d (%s, %zu bits), cut by", pr.first, in.surfs[reps[pr.first]].type.c_str(), bitsOf(pr.first), pr.second, in.surfs[reps[pr.second]].type.c_str(), bitsOf(pr.second)); for (int t : T) std::printf(" %d (%s, %zu bits)", t, in.surfs[reps[t]].type.c_str(), bitsOf(t)); std::printf("\n"); }
      // the class of a curved surface of a piece (numbered as its quartics name it: cylinders, spheres, cones); -1: none of the file's
      auto clsIn = [&](const MixedSolid& q, int g) {
        const int nc = (int)q.cyls.size(), ns = (int)q.sphs.size();
        for (size_t c = 0; c < xs.size(); ++c) { const XSurf& X = xs[c];
          if (g < nc) { if (X.kind == 1 && sameCylinder(X.cy, q.cyls[g])) return (int)c; }
          else if (g < nc + ns) { const Sphere& sp = q.sphs[g - nc]; if (X.kind == 2 && isZero(X.sp.c - sp.c) && X.sp.r2 == sp.r2) return (int)c; }
          else { const Cone& k = q.cones[g - nc - ns]; if (X.kind == 3 && isZero(X.co.v - k.v) && isZero(cross(X.co.a, k.a)) && dot(X.co.a, k.a).sign() > 0 && X.co.k == k.k) return (int)c; } }
        return -1; };
      // An arc of the curve of this pair on the piece. Pieces without one are of no use here, and nor is any part of
      // them: the curve lies on the boundary of the first piece, so a part of a piece has an edge on it only where the
      // piece itself has one. (Until 2026-12-05 a piece with an arc of any two curved surfaces - the pair's or the
      // curve where a cutting surface crosses one of them - was kept and cut on: work for nothing.)
      auto holdsCurve = [&](const MixedSolid& q) {
        std::map<int, bool> ofPair;
        for (const MFace& F : q.faces) for (const auto& l : F.loops) for (const HalfEdge& e : l) {
          if (e.kind != EKind::Quartic) continue;
          auto it = ofPair.find(e.conic);
          if (it == ofPair.end()) { const auto& qp = q.quartics.at(e.conic); const int c0 = clsIn(q, qp[0]), c1 = clsIn(q, qp[1]); it = ofPair.emplace(e.conic, std::min(c0, c1) == pr.first && std::max(c0, c1) == pr.second).first; }
          if (it->second) return true;
        }
        return false; };
      try {
        pcs.push_back(boolean(prim(pr.first), prim(pr.second), Op::Intersection));
        for (int t : T) {
          const auto t0 = std::chrono::steady_clock::now(); const size_t before = pcs.size();
          const MixedSolid tool = xs[t].kind == 0 ? toMixed(detail::halfBlock(xs[t].pl, bc, reach)) : prim(t);
          std::vector<MixedSolid> nx;
          for (const MixedSolid& q : pcs) for (Op op : {Op::Intersection, Op::Difference}) { MixedSolid part = boolean(q, tool, op); if (holdsCurve(part)) nx.push_back(std::move(part)); }
          pcs = std::move(nx);
          if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: cut by a %s: %zu pieces before, %zu after, %.1f ms\n", in.surfs[reps[t]].type.c_str(), before, pcs.size(), std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
        }
      } catch (const BoolError& e) { if (e.stage == "heal") throw; fail("the curve in which a " + in.surfs[reps[pr.first]].type + " and a " + in.surfs[reps[pr.second]].type + " cross could not be built (" + e.what() + ")"); }
      auto& arcs = hardArcs[pr];
      for (const MixedSolid& q : pcs) {
        auto clsOf = [&](int g) { return clsIn(q, g); };
        std::map<int, int> pv; std::set<std::tuple<int, int, int>> seenArc;
        auto toPool = [&](int v) {
          auto it = pv.find(v); if (it != pv.end()) return it->second;
          const MVertex& mv = q.verts[v]; int found = -1;
          for (size_t i = 0; i < pool.size() && found < 0; ++i) { const double d[3] = {pool[i].mv.p[0] - mv.p[0], pool[i].mv.p[1] - mv.p[1], pool[i].mv.p[2] - mv.p[2]}; if (len3(d) > 1e-7 * ext) continue; if (AlgReal::cmp(pool[i].mv.c[0], mv.c[0]) == 0 && AlgReal::cmp(pool[i].mv.c[1], mv.c[1]) == 0 && AlgReal::cmp(pool[i].mv.c[2], mv.c[2]) == 0) found = (int)i; }
          if (found < 0) { pool.push_back({mv, -1}); found = (int)pool.size() - 1; }
          return pv[v] = found; };
        for (const MFace& F : q.faces) for (const auto& l : F.loops) for (const HalfEdge& e : l) {
          if (e.kind != EKind::Quartic) continue;
          const auto& qp = q.quartics.at(e.conic); const int c0 = clsOf(qp[0]), c1 = clsOf(qp[1]);
          if (std::min(c0, c1) != pr.first || std::max(c0, c1) != pr.second) continue;
          if (!seenArc.insert({e.mid, std::min(e.from, e.to), std::max(e.from, e.to)}).second) continue;
          arcs.push_back({toPool(e.from), toPool(e.to), toPool(e.mid), gidOf(c0), gidOf(c1)});
        }
      }
      if (std::getenv("GEONEL_STEPDBG")) { std::printf("dbg: pair (%s, %s): %zu other surfaces, %zu pieces, %zu arcs\n", in.surfs[reps[pr.first]].type.c_str(), in.surfs[reps[pr.second]].type.c_str(), T.size(), pcs.size(), arcs.size()); for (const PoolArc& A : arcs) std::printf("dbg:   arc (%.5f %.5f %.5f) -> (%.5f %.5f %.5f) mid (%.5f %.5f %.5f)\n", pool[A.a].mv.p[0], pool[A.a].mv.p[1], pool[A.a].mv.p[2], pool[A.b].mv.p[0], pool[A.b].mv.p[1], pool[A.b].mv.p[2], pool[A.mid].mv.p[0], pool[A.mid].mv.p[1], pool[A.mid].mv.p[2]); }
      if (arcs.empty()) fail("a " + in.surfs[reps[pr.first]].type + " and a " + in.surfs[reps[pr.second]].type + " share an edge in the file, but the exact surfaces do not cross");
      for (size_t v = 0; v < in.verts.size(); ++v) {
        if (waits[v] <= 0) continue;
        const auto& S = vSurf[v];
        if (std::find(S.begin(), S.end(), pr.first) == S.end() || std::find(S.begin(), S.end(), pr.second) == S.end()) continue;
        if (--waits[v] == 0 && fromPoolOf(v) < 0) failCorner(v);
      }
    } }
  // ---- 3 (second part). All corners, in the order of the file
  for (size_t v = 0; v < in.verts.size(); ++v) {
    if (!kept[v]) continue;
    const double* at = in.verts[v].data(); const auto& S = vSurf[v];
    MVertex mv = cornerV[v]; bool done = cornerDone[v];
    int fromPool = -1;
    if (!done) { fromPool = fromPoolOf(v); if (fromPool >= 0) { mv = pool[fromPool].mv; done = true; } }
    if (!done) for (int c : S) if (xs[c].kind == 3) { double vd[3]; toD(xs[c].co.v, vd); const double d[3] = {vd[0] - at[0], vd[1] - at[1], vd[2] - at[2]}; if (len3(d) <= lim) { setRatAt(v, xs[c].co.v, mv); done = true; break; } }
    if (!done) failCorner(v);
    const double d[3] = {mv.p[0] - at[0], mv.p[1] - at[1], mv.p[2] - at[2]}; rep.maxMove = std::max(rep.maxMove, len3(d));
    if (len3(d) > lim) fail("a corner" + where(at) + " would have to move by more than the tolerance allows");
    vid[v] = (int)m.verts.size(); m.verts.push_back(std::move(mv)); if (fromPool >= 0) pool[fromPool].my = vid[v];
  }
  rep.points = m.verts.size();
  // ---- 4. the edges: every chain of half edges between two vertices that stay lies on the curve of its two surfaces
  struct Geo { int kind = -1; V3 lp, ld; int conic = -1, aux = -1; std::vector<HalfEdge> arcs; };  // 0: a line of two planes, 1: a ruling of a cylinder, 2: a ruling of a cone, 3: a conic
  std::vector<std::tuple<V3, Q, int>> conicKeys;  // canonical plane, class of the surface
  auto conicOf = [&](const Plane& P, int c, const double* at) {
    const detail::PKey key = canonPlane(P);
    for (size_t i = 0; i < conicKeys.size(); ++i) if (std::get<2>(conicKeys[i]) == c && cmpV(std::get<0>(conicKeys[i]), key.n) == 0 && std::get<1>(conicKeys[i]) == key.d) return (int)i;
    const Plane cp{key.n, key.d}; const XSurf& X = xs[c];
    Conic k = X.kind == 1 ? planeCylinder(cp, X.cy) : X.kind == 2 ? planeSphere(cp, X.sp) : coneConic(cp, X.co);
    if (!closedConic(k.type) && !openConic(k.type)) fail("an edge" + where(at) + " on a plane that touches the surface or passes through the apex of a cone without cutting it in a curve: not taken in yet");
    conicKeys.emplace_back(key.n, key.d, c);
    m.conics.push_back(k); m.conicPlane.push_back(cp); m.conicCyl.push_back(X.kind == 1 ? X.idx : X.kind == 2 ? (int)m.cyls.size() + X.idx : (int)m.cyls.size() + (int)m.sphs.size() + X.idx);
    return (int)m.conics.size() - 1;
  };
  auto withPlane = [&](const Plane& P, int c, const double* at) {
    Geo g; const XSurf& X = xs[c];
    if (X.kind == 4) fail("an edge" + where(at) + " on a torus: not taken in yet");
    if (X.kind == 1 && dot(P.n, X.cy.a).sign() == 0) { g.kind = 1; g.ld = X.cy.a; return g; }
    if (X.kind == 3 && dot(P.n, X.co.v) == P.d) { g.kind = 2; g.lp = X.co.v; g.ld = X.co.a; return g; }
    g.kind = 3; g.conic = conicOf(P, c, at); return g;
  };
  auto geoOf = [&](int ca, int cb, const double* at, const std::vector<std::array<double, 3>>& along) {  // along: more points of the file's edge (two curves of the two surfaces may cross in its start: two cylinders of one radius)
    Geo g; const XSurf& A = xs[ca]; const XSurf& B = xs[cb];
    if (A.kind == 0 && B.kind == 0) {
      const V3 d = cross(A.pl.n, B.pl.n); if (isZero(d)) fail("an edge" + where(at) + " between two parallel planes");
      g.kind = 0; g.ld = d; g.lp = cross(B.pl.n * A.pl.d - A.pl.n * B.pl.d, d) * (Q(1) / dot(d, d)); return g;
    }
    if (A.kind == 0) return withPlane(A.pl, cb, at);
    if (B.kind == 0) return withPlane(B.pl, ca, at);
    for (int pass = 0; pass < 2; ++pass) for (const Plane& D : sharedPlanes(A, B)) {
      bool on = nearPlane(D, at); if (pass == 0) for (const auto& x : along) on = on && nearPlane(D, x.data());
      if (on) return withPlane(D, (A.kind < B.kind || (A.kind == B.kind && ca < cb)) ? ca : cb, at);
    }
    if (hardArcs.count({std::min(ca, cb), std::max(ca, cb)})) { g.kind = 4; g.conic = std::min(ca, cb); g.aux = std::max(ca, cb); return g; }
    fail("an edge" + where(at) + " along which two curved surfaces (" + in.surfs[reps[ca]].type + ", " + in.surfs[reps[cb]].type + ") cross outside a rational plane: not taken in yet");
    return g;
  };
  std::map<int, Geo> chainGeo;  // by the smallest edge of the chain
  bool anyHard = false;
  struct OutLoop { std::vector<HalfEdge> es; std::vector<std::array<double, 3>> pts; };
  std::vector<std::vector<OutLoop>> loopsOf(NF);
  auto conicPoint = [&](const Conic& k, double th, double* p) {
    double c[3], u[3], w[3]; toD(k.center, c); toD(k.u, u); toD(k.w, w);
    const double x = std::sqrt(k.alpha.toDouble()) * std::cos(th) / dot3(u, u), y = std::sqrt(k.beta.toDouble()) * std::sin(th) / dot3(w, w);
    for (int i = 0; i < 3; ++i) p[i] = c[i] + x * u[i] + y * w[i];
  };
  auto conicAngle = [&](const Conic& k, const double* p) {
    double c[3], u[3], w[3]; toD(k.center, c); toD(k.u, u); toD(k.w, w); const double d[3] = {p[0] - c[0], p[1] - c[1], p[2] - c[2]};
    return std::atan2(dot3(d, w) / std::sqrt(k.beta.toDouble()), dot3(d, u) / std::sqrt(k.alpha.toDouble()));
  };
  auto conicDist = [&](const Conic& k, const double* p) {  // how far p is from the circle or ellipse k
    double c[3], u[3], w[3]; toD(k.center, c); toD(k.u, u); toD(k.w, w); const double A = std::sqrt(k.alpha.toDouble()) / dot3(u, u), B = std::sqrt(k.beta.toDouble()) / dot3(w, w);
    double th = conicAngle(k, p), best = 1e300;
    for (int it = 0; it < 8; ++it) {
      const double cs = std::cos(th), sn = std::sin(th); double q[3], d1[3], f = 0, g = 0;
      for (int i = 0; i < 3; ++i) { q[i] = A * cs * u[i] + B * sn * w[i]; d1[i] = -A * sn * u[i] + B * cs * w[i]; }
      const double r[3] = {c[0] + q[0] - p[0], c[1] + q[1] - p[1], c[2] + q[2] - p[2]}; best = std::min(best, len3(r));
      for (int i = 0; i < 3; ++i) { f += r[i] * d1[i]; g += d1[i] * d1[i] - r[i] * q[i]; }
      if (!(g > 0)) break; th -= f / g;
    }
    return best;
  };
  std::vector<char> seen(NH, 0);
  for (int h0 = 0; h0 < NH; ++h0) {
    if (!alive[h0] || seen[h0]) continue;
    std::vector<int> cyc; for (int h = h0; !seen[h]; h = nxt[h]) { if (!alive[h]) fail("internal: a loop runs through an edge that was taken out"); seen[h] = 1; cyc.push_back(h); }
    const int n = (int)cyc.size(); int start = -1; for (int i = 0; i < n && start < 0; ++i) if (kept[orig(cyc[i])]) start = i;
    OutLoop L;
    auto emit = [&](const std::vector<int>& ch, bool closed) {
      const int hh = ch[0]; const double* at = in.verts[orig(hh)].data();
      int key = hEdge[hh]; for (int h : ch) key = std::min(key, hEdge[h]);
      auto it = chainGeo.find(key);
      if (it == chainGeo.end()) { std::vector<std::array<double, 3>> along; for (int h : ch) guideOf(h, along); /* (the points of the file's own curve between the vertices too: both curves of two cylinders of one radius pass through both ends of an edge that runs from one of their crossings to the other) */ it = chainGeo.emplace(key, geoOf(cls[in.faces[hFace[hh]].surf], cls[in.faces[hFace[twin[hh]]].surf], at, along)).first; }
      Geo& g = it->second; HalfEdge e;
      if (!closed) { e.from = vid[orig(hh)]; e.to = vid[orig(nxt[ch.back()])]; }
      // an edge of the file on an ELLIPSE: the file's own ellipse lies on the file's own two surfaces, as closely as
      // the file's corners may lie off them (a file whose ellipse is another curve - its half axes exchanged, an
      // ellipse where the surfaces meet in a circle - does not say which solid it means). The file against itself,
      // in doubles: a check of the file, no decision; the surfaces as they were rounded play no part in it.
      for (int h : ch) {
        const LooseEdge& E = in.edges[hEdge[h]]; if (E.curve < 0 || !looseEllipse(in.curves[E.curve])) continue;
        double worst = 0;
        for (const auto& p : looseEllipseArc(in.curves[E.curve], !E.same, in.verts[E.v0].data(), in.verts[E.v1].data(), E.v0 == E.v1, 16)) for (int f : {hFace[h], hFace[twin[h]]}) worst = std::max(worst, looseSurfaceDistance(in.surfs[in.faces[f].surf], p.data()));
        if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: ellipse of the file near (%g %g %g): %.3g from the file's two surfaces (limit %g)\n", at[0], at[1], at[2], worst, lim);
        if (worst > lim) fail("an edge" + where(at) + " on an ellipse that is not on its two surfaces (the file's ellipse is " + std::to_string(worst) + " away from them)");
      }
      if (g.kind == 4) {  // arcs of a curve of two curved surfaces, taken over from the Boolean
        anyHard = true;
        if (g.arcs.empty()) {
          std::vector<std::array<double, 3>> G; G.push_back(in.verts[orig(hh)]); for (int h : ch) guideOf(h, G);
          auto distG = [&](const double* q, double* along) {  // distance from the polygon of the file's points, and how far along it the nearest point lies
            double best = 1e300, acc = 0; if (along) *along = 0;
            for (size_t i = 0; i + 1 < G.size(); ++i) { const double d[3] = {G[i + 1][0] - G[i][0], G[i + 1][1] - G[i][1], G[i + 1][2] - G[i][2]}, w[3] = {q[0] - G[i][0], q[1] - G[i][1], q[2] - G[i][2]}; const double dd = dot3(d, d); double t = dd > 0 ? dot3(w, d) / dd : 0; t = std::max(0.0, std::min(1.0, t)); const double r[3] = {w[0] - t * d[0], w[1] - t * d[1], w[2] - t * d[2]}; if (len3(r) < best) { best = len3(r); if (along) *along = acc + t * std::sqrt(dd); } acc += std::sqrt(dd); }
            return best; };
          const auto& arcs = hardArcs.at({g.conic, g.aux}); std::vector<int> path; std::vector<char> flipA;  // arcs in order; flipA: run from b to a
          auto myV = [&](int pi) { if (pool[pi].my < 0) { pool[pi].my = (int)m.verts.size(); m.verts.push_back(pool[pi].mv); } return pool[pi].my; };
          if (!closed) {
            int pa = -1, pb = -1; for (size_t i = 0; i < pool.size(); ++i) { if (pool[i].my == e.from) pa = (int)i; if (pool[i].my == e.to) pb = (int)i; }
            auto bind = [&](int my) { for (size_t i = 0; i < pool.size(); ++i) { const double d[3] = {pool[i].mv.p[0] - m.verts[my].p[0], pool[i].mv.p[1] - m.verts[my].p[1], pool[i].mv.p[2] - m.verts[my].p[2]}; if (len3(d) > 1e-7 * ext) continue; if (AlgReal::cmp(pool[i].mv.c[0], m.verts[my].c[0]) == 0 && AlgReal::cmp(pool[i].mv.c[1], m.verts[my].c[1]) == 0 && AlgReal::cmp(pool[i].mv.c[2], m.verts[my].c[2]) == 0) { pool[i].my = my; return (int)i; } } return -1; };
            if (pa < 0) pa = bind(e.from); if (pb < 0) pb = bind(e.to);
            if (pa < 0 || pb < 0) fail("an edge" + where(at) + " on the curve of two curved surfaces ends in a point that is not on the exact curve");
            // every way along the curve from one end to the other; the one that follows the points of the file
            double bestScore = 1e300, second = 1e300; std::vector<int> cur, bestP; std::vector<char> curF, bestF, used(arcs.size(), 0);
            std::function<void(int)> go = [&](int at2) {
              if (at2 == pb && !cur.empty()) {
                // a way must follow the file's points (its inner points near them) and be about as long as they say
                double sc = 0, len = 0, lg = 0; for (size_t i = 0; i + 1 < G.size(); ++i) { const double d[3] = {G[i + 1][0] - G[i][0], G[i + 1][1] - G[i][1], G[i + 1][2] - G[i][2]}; lg += len3(d); }
                for (int a : cur) { const PoolArc& A = arcs[a]; sc = std::max(sc, distG(pool[A.mid].mv.p, nullptr)); const double* pa3 = pool[A.a].mv.p; const double* pm = pool[A.mid].mv.p; const double* pb3 = pool[A.b].mv.p; const double d1[3] = {pm[0] - pa3[0], pm[1] - pa3[1], pm[2] - pa3[2]}, d2[3] = {pb3[0] - pm[0], pb3[1] - pm[1], pb3[2] - pm[2]}; len += len3(d1) + len3(d2); }
                if (len < 0.5 * lg || len > 1.5 * lg) return;
                if (sc < bestScore) { second = bestScore; bestScore = sc; bestP = cur; bestF = curF; } else second = std::min(second, sc); return; }
              if (cur.size() > 64) return;
              for (size_t a = 0; a < arcs.size(); ++a) { if (used[a]) continue; const bool fwdA = arcs[a].a == at2; if (!fwdA && arcs[a].b != at2) continue; used[a] = 1; cur.push_back((int)a); curF.push_back(!fwdA); go(fwdA ? arcs[a].b : arcs[a].a); cur.pop_back(); curF.pop_back(); used[a] = 0; }
            };
            go(pa);
            if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: chain near (%g %g %g): %zu arcs on the curve, %zu file points, best %g second %g\n", at[0], at[1], at[2], arcs.size(), G.size(), bestScore, second);
            if (bestP.empty() || !(bestScore < 0.5 * second || second == 1e300) ) fail("an edge" + where(at) + " on the curve of two curved surfaces: the file does not say clearly which part of the curve it is");
            path = bestP; flipA = bestF;
          } else {
            int first = -1; double bd = 1e300; for (size_t a = 0; a < arcs.size(); ++a) { const double d = distG(pool[arcs[a].mid].mv.p, nullptr); if (d < bd) { bd = d; first = (int)a; } }
            std::vector<char> used(arcs.size(), 0); int at2 = arcs[first].b; path.push_back(first); flipA.push_back(0); used[first] = 1;
            while (at2 != arcs[first].a) { int nx = -1; for (size_t a = 0; a < arcs.size() && nx < 0; ++a) if (!used[a] && (arcs[a].a == at2 || arcs[a].b == at2)) nx = (int)a; if (nx < 0) fail("a closed edge" + where(at) + " on the curve of two curved surfaces, but the exact curve is not closed there"); used[nx] = 1; path.push_back(nx); flipA.push_back(arcs[nx].b == at2); at2 = arcs[nx].b == at2 ? arcs[nx].a : arcs[nx].b; }
            // which way round: the order in which the file's points pass the arcs
            std::vector<double> sAt; for (size_t i = 0; i < path.size(); ++i) { double al; const PoolArc& A = arcs[path[i]]; distG(pool[flipA[i] ? A.b : A.a].mv.p, &al); sAt.push_back(al); distG(pool[A.mid].mv.p, &al); sAt.push_back(al); }
            int up = 0, down = 0; for (size_t i = 0; i < sAt.size(); ++i) { const double d = sAt[(i + 1) % sAt.size()] - sAt[i]; if (d > 0) ++up; else if (d < 0) ++down; }
            if (up == down) fail("a closed edge" + where(at) + " on the curve of two curved surfaces: the file does not say clearly which way round it runs");
            if (down > up) { std::reverse(path.begin(), path.end()); std::reverse(flipA.begin(), flipA.end()); for (char& c : flipA) c = !c; }
          }
          for (size_t i = 0; i < path.size(); ++i) {
            const PoolArc& A = arcs[path[i]]; HalfEdge q; q.kind = EKind::Quartic; q.from = myV(flipA[i] ? A.b : A.a); q.to = myV(flipA[i] ? A.a : A.b); q.mid = myV(A.mid);
            int qi = -1; for (size_t k = 0; k < m.quartics.size(); ++k) if (m.quartics[k][0] == A.g0 && m.quartics[k][1] == A.g1) qi = (int)k;
            if (qi < 0) { qi = (int)m.quartics.size(); m.quartics.push_back({A.g0, A.g1}); }
            q.conic = qi; g.arcs.push_back(q);
          }
          g.aux = -2 - hh;  // (remembers the half edge the arcs were ordered for)
        }
        const bool sameDir = g.aux == -2 - hh;
        std::vector<HalfEdge> as = g.arcs; if (!sameDir) { std::reverse(as.begin(), as.end()); for (HalfEdge& q : as) std::swap(q.from, q.to); }
        for (const HalfEdge& q : as) {
          detail::QuarticD qd(m, m.quartics[q.conic][0], m.quartics[q.conic][1], q.mid); double th0, dth; qd.range(m.verts[q.from].p, m.verts[q.to].p, m.verts[q.mid].p, th0, dth);
          for (int i = 0; i < 8; ++i) { std::array<double, 3> pp; if (i == 0) pp = {m.verts[q.from].p[0], m.verts[q.from].p[1], m.verts[q.from].p[2]}; else qd.point(th0 + dth * i / 8, pp.data()); L.pts.push_back(pp); }
          L.es.push_back(q);
        }
        return;
      }
      if (g.kind != 3) {
        if (closed) fail("a loop" + where(at) + " along one straight line");
        e.kind = EKind::Line; e.hasCarrier = g.kind == 0; e.ray = g.kind == 2; e.lp = g.lp; e.ld = g.ld;
        L.pts.push_back({m.verts[e.from].p[0], m.verts[e.from].p[1], m.verts[e.from].p[2]});
      } else {
        const Conic& k = m.conics[g.conic];
        if (openConic(k.type)) {
          // an arc of a hyperbola or a parabola (a cone cut by a plane along its axis: the chamfer of a hexagonal head).
          // Between two points of such a curve there is one arc only: nothing to ask the file.
          if (closed) fail("a closed edge" + where(at) + " on a parabola or a hyperbola");
          ConicKey kf = makeKey(k, m.verts[e.from]), kt = makeKey(k, m.verts[e.to]);
          if (kf.quad > 1 || kt.quad > 1 || keyEq(kf, kt)) fail("an edge" + where(at) + " on a parabola or a hyperbola: its ends are not two points of the branch on the cone");
          const bool fw = keyLess(kf, kt);
          e.kind = EKind::Arc; e.conic = g.conic; e.rev = !fw; e.ka = fw ? kf : kt; e.kb = fw ? kt : kf;
          double c[3], u[3], w[3]; toD(k.center, c); toD(k.u, u); toD(k.w, w); const double al = k.alpha.toDouble(), be = k.beta.toDouble(), uu = dot3(u, u), ww = dot3(w, w);
          auto xOf = [&](const double* q) { const double d[3] = {q[0] - c[0], q[1] - c[1], q[2] - c[2]}; return dot3(d, u); };
          const double x0 = xOf(m.verts[e.from].p), x1 = xOf(m.verts[e.to].p);
          const int N = 24; for (int i = 0; i < N; ++i) { const double x = x0 + (x1 - x0) * i / N, y = k.type == ConicType::Hyperbola ? std::sqrt(be * (1 + x * x / al)) : be + x * x / al; L.pts.push_back({c[0] + x * u[0] / uu + y * w[0] / ww, c[1] + x * u[1] / uu + y * w[1] / ww, c[2] + x * u[2] / uu + y * w[2] / ww}); }
          L.es.push_back(std::move(e)); return;
        }
        // (an edge of the file on an ELLIPSE that is not this curve: two cylinders of one radius meet in two ellipses,
        // and a loop of a half of each - a pipe that ends on a pipe - is taken for one curve above, where its two
        // corners lie on two surfaces only. The half on the other ellipse stands off this one by its larger half axis
        // at least; a file's own ellipse is off the exact curve by a few tolerances. Half the smaller half axis
        // tells the two apart.)
        for (int h : ch) {
          const LooseEdge& E = in.edges[hEdge[h]]; if (E.curve < 0 || !looseEllipse(in.curves[E.curve])) continue; const LooseCurve& c = in.curves[E.curve];
          double off = 0; for (const auto& p : looseEllipseArc(c, !E.same, in.verts[E.v0].data(), in.verts[E.v1].data(), E.v0 == E.v1, 16)) off = std::max(off, conicDist(k, p.data()));
          if (std::getenv("GEONEL_STEPDBG")) std::printf("dbg: ellipse of the file near (%g %g %g): %.3g from the exact curve (half axes %g %g, limit %g)\n", at[0], at[1], at[2], off, c.ra, c.rb, lim);
          if (off > 0.5 * std::min(c.ra, c.rb)) fail("an edge" + where(at) + " on an ellipse of the file that is not the curve of its two surfaces the reader took it for (a loop of parts of two ellipses - a pipe that ends on a pipe of the same radius: not taken in yet)");
        }
        // which way round: the points of the file along the chain (vertices, points of its circles, control points of
        // its B-splines), as angles on the exact curve
        std::vector<std::array<double, 3>> G; G.push_back(in.verts[orig(hh)]);
        for (int h : ch) guideOf(h, G);
        double total = 0, prev = conicAngle(k, G[0].data()); bool clear = true;
        for (size_t i = 1; i < G.size(); ++i) { const double th = conicAngle(k, G[i].data()); double d = th - prev; while (d > 3.141592653589793) d -= 6.283185307179586; while (d <= -3.141592653589793) d += 6.283185307179586; if (std::fabs(d) > 2.9) clear = false; total += d; prev = th; }
        if (!clear || std::fabs(total) < (closed ? 3.0 : 1e-9)) fail("an edge" + where(at) + " lies on a circle or an ellipse, but the file does not say clearly which way round it runs (its curve is given in a form that is not taken in)");
        const bool fw = total > 0;
        e.conic = g.conic; e.rev = !fw;
        double th0 = 0, th1 = 6.283185307179586;
        if (closed) e.kind = EKind::Closed;
        else {
          e.kind = EKind::Arc; ConicKey kf = makeKey(k, m.verts[e.from]), kt = makeKey(k, m.verts[e.to]); e.ka = fw ? kf : kt; e.kb = fw ? kt : kf;
          th0 = conicAngle(k, m.verts[fw ? e.from : e.to].p); th1 = conicAngle(k, m.verts[fw ? e.to : e.from].p); if (th1 <= th0 + 1e-12) th1 += 6.283185307179586;
        }
        const int N = 24; for (int i = 0; i < N; ++i) { const double s = (double)i / N, th = fw ? th0 + s * (th1 - th0) : th1 - s * (th1 - th0); std::array<double, 3> p; conicPoint(k, th, p.data()); L.pts.push_back(p); }
      }
      L.es.push_back(std::move(e));
    };
    if (start < 0) emit(cyc, true);
    else {
      std::vector<int> ch;
      for (int i = 0; i < n; ++i) { const int h = cyc[(start + i) % n]; ch.push_back(h); if (kept[orig(nxt[h])]) { emit(ch, false); ch.clear(); } }
      if (!ch.empty()) fail("internal: a chain of edges without an end");
    }
    loopsOf[ffind(hFace[h0])].push_back(std::move(L));
  }
  // ---- 5. the faces
  std::vector<int> faceShell;
  for (size_t f = 0; f < NF; ++f) {
    if (ffind((int)f) != (int)f) continue;
    { bool gone = false; for (const RimOp& r : rims) gone = gone || (r.torus == cls[in.faces[f].surf] && loopsOf[f].empty()); if (gone || chordGone.count((int)f)) continue; }  // (a rounding that was taken out: it comes back below)
    const XSurf& X = xs[cls[in.faces[f].surf]]; MFace mf; const bool outw = outwardOf(f); auto& LS = loopsOf[f];
    if (X.kind == 0) {
      mf.planar = true; mf.pl = outw ? X.pl : Plane{X.pl.n * Q(-1), Q(0) - X.pl.d};
      double nd[3]; toD(mf.pl.n, nd); int outer = -1, pos = 0; double big = 0, outerArea = 0;
      for (size_t l = 0; l < LS.size(); ++l) {
        const auto& P = LS[l].pts; double a[3] = {0, 0, 0};
        for (size_t i = 0; i < P.size(); ++i) { const auto& p = P[i]; const auto& r = P[(i + 1) % P.size()]; a[0] += (p[1] - r[1]) * (p[2] + r[2] - 2 * P[0][2]); a[1] += (p[2] - r[2]) * (p[0] + r[0] - 2 * P[0][0]); a[2] += (p[0] - r[0]) * (p[1] + r[1] - 2 * P[0][1]); }
        const double ar = dot3(a, nd); big = std::max(big, std::fabs(ar));
        if (ar > 0) { ++pos; outer = (int)l; outerArea = ar; }
      }
      if (LS.empty() || pos != 1 || outerArea < big) fail("a planar face" + (LS.empty() ? std::string() : where(LS[0].pts[0].data())) + " is inside out, or has no single outer boundary (the outer boundary must run counter-clockwise seen from outside and hold the others)");
      std::swap(LS[0], LS[outer]);
    } else {
      mf.planar = false; mf.outward = outw;
      if (X.kind == 1) mf.cyl = X.idx; else if (X.kind == 2) mf.sph = X.idx; else if (X.kind == 3) mf.cone = X.idx; else mf.tor = X.idx;
      if (LS.empty() && X.kind != 2 && X.kind != 4) fail("a face on a " + in.surfs[in.faces[f].surf].type + " without any boundary");
      if (X.kind == 1 || X.kind == 3) {
        // Is the face on the side of its boundary that its normal says (the solid's surface on the left of every loop,
        // seen from outside)? Counted in doubles along a ruling: from a point just beside a boundary curve, on the side
        // where the face should be, the ruling away from the apex (or along the axis) must cross the boundary an odd
        // number of times. (On a sphere both sides of a boundary are faces of some solid: there the flag decides.)
        double o[3], a[3], e1[3], e2[3]; toD(X.kind == 1 ? X.cy.c : X.co.v, o); toD(X.kind == 1 ? X.cy.a : X.co.a, a); { const double l = len3(a); for (int k = 0; k < 3; ++k) a[k] /= l; }
        { int sm = 0; for (int k = 1; k < 3; ++k) if (std::fabs(a[k]) < std::fabs(a[sm])) sm = k; double ex[3] = {0, 0, 0}; ex[sm] = 1; e1[0] = a[1] * ex[2] - a[2] * ex[1]; e1[1] = a[2] * ex[0] - a[0] * ex[2]; e1[2] = a[0] * ex[1] - a[1] * ex[0]; const double l = len3(e1); for (int k = 0; k < 3; ++k) e1[k] /= l; e2[0] = a[1] * e1[2] - a[2] * e1[1]; e2[1] = a[2] * e1[0] - a[0] * e1[2]; e2[2] = a[0] * e1[1] - a[1] * e1[0]; }
        struct TH { double th, h; };
        auto map = [&](const std::array<double, 3>& p) { const double d[3] = {p[0] - o[0], p[1] - o[1], p[2] - o[2]}; return TH{std::atan2(dot3(d, e2), dot3(d, e1)), dot3(d, a)}; };
        auto wrap = [](double x) { while (x > 3.141592653589793) x -= 6.283185307179586; while (x <= -3.141592653589793) x += 6.283185307179586; return x; };
        std::vector<std::array<TH, 2>> segs;
        for (const auto& L : LS) for (size_t i = 0; i < L.pts.size(); ++i) segs.push_back({map(L.pts[i]), map(L.pts[(i + 1) % L.pts.size()])});
        int verdict = 0;
        for (size_t c = 0; c < segs.size() && !verdict; ++c) {
          const double dth = wrap(segs[c][1].th - segs[c][0].th); if (std::fabs(dth) < 1e-3) continue;  // (not along a ruling)
          const double thm = segs[c][0].th + 0.5 * dth, hm = 0.5 * (segs[c][0].h + segs[c][1].h); int K = 0; bool degenerate = false;
          for (size_t j = 0; j < segs.size() && !degenerate; ++j) {
            if (j == c) continue;
            const double d1 = wrap(segs[j][0].th - thm), d2 = wrap(segs[j][1].th - thm);
            if (std::fabs(d1) < 1e-9 || std::fabs(d2) < 1e-9) { degenerate = true; break; }
            if ((d1 > 0) == (d2 > 0) || std::fabs(d1 - d2) >= 3.141592653589793) continue;
            const double hc = segs[j][0].h + (segs[j][1].h - segs[j][0].h) * (d1 / (d1 - d2));
            if (std::fabs(hc - hm) < 1e-9 * ext) { degenerate = true; break; }
            if (hc > hm) ++K;
          }
          if (degenerate) continue;
          // with an outward normal n, the face lies on the side n x t of a boundary that runs along t: towards increasing
          // height where the boundary runs with increasing angle (radial x tangential = axial)
          const bool up = (dth > 0) == outw;
          verdict = (up == (K % 2 == 1)) ? 1 : -1;
        }
        if (verdict < 0) fail("a face on a " + in.surfs[in.faces[f].surf].type + where(LS[0].pts[0].data()) + " is inside out: its boundary runs the wrong way round for the side on which the file says the solid lies");
      }
    }
    for (auto& L : LS) mf.loops.push_back(std::move(L.es));
    m.faces.push_back(std::move(mf)); faceShell.push_back(in.faces[f].shell);
  }
  // ---- 6. the result must be a closed solid, each shell with the right sign of volume
  const MTopo t = analyze(m);
  if (!t.closed || !t.manifold) fail("the faces do not close up: an edge of one face has no partner in a neighbouring face");
  { int nsh = 0; for (int s : faceShell) nsh = std::max(nsh, s + 1);
    std::vector<int> wrong;
    for (int s = 0; s < nsh; ++s) {
      MixedSolid sub = m; sub.faces.clear(); for (size_t i = 0; i < m.faces.size(); ++i) if (faceShell[i] == s) sub.faces.push_back(m.faces[i]);
      if (sub.faces.empty()) continue;
      const double v = volume(sub);
      if (!(std::fabs(v) > 0)) fail("a shell without volume");
      if ((s == 0) != (v > 0)) wrong.push_back(s);
    }
    if (!wrong.empty()) {
      if (depth) fail("a shell that is inside out");
      LooseBrep fl = in;  // the shell is inside out in the file: turned over (the flag of an oriented shell is not always to be trusted)
      for (const FaceWas& u : chordUndo) { fl.faces[u.face].surf = u.surf; fl.faces[u.face].same = u.same; }
      for (LooseBFace& f : fl.faces) if (std::find(wrong.begin(), wrong.end(), f.shell) != wrong.end()) { f.same = !f.same; for (auto& l : f.loops) { std::reverse(l.begin(), l.end()); for (LooseUse& u : l) u.fwd = !u.fwd; } }
      return healBrepOnce(fl, tol, report, depth + 1, slack);
    }
  }
  if (anyHard) {
    // Curves of two curved surfaces were taken over from Booleans of the surfaces. The whole solid now goes through the
    // Boolean once (with a block around it): that takes out the vertices the pieces left on those curves, and it is a
    // check by independent code that the faces, edges and vertices put together here are a solid the kernel accepts.
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const auto& q : in.verts) for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], q[a] - 2 * ext); hi[a] = std::max(hi[a], q[a] + 2 * ext); }
    // The sides of the block lie on a grid (half a step off it, away from the round numbers of a model), and going to
    // the grid moves a side by as much as a step: the step is no larger than the solid. (It was 1/64 for every solid,
    // and the margin of twice the solid's size did not cover it for a solid smaller than 1/128: the block cut a part
    // off a pipe of radius 0.002 - a part in a file in metres - and the comparison of the volumes below, which
    // allowed 1e-7 whatever the volume, did not see it. Found 2026-12-08 with pipes that end on pipes, tests_step.)
    const double step = ext >= 1.0 / 64 ? 1.0 / 64 : std::ldexp(1.0, (int)std::floor(std::log2(ext)));
    auto grid = [step](double x) { return Q::fromDouble((std::floor(x / step + 0.5) + 0.5) * step); };
    try {
      MixedSolid n = boolean(m, toMixed(makeBox(grid(lo[0]), grid(lo[1]), grid(lo[2]), grid(hi[0]), grid(hi[1]), grid(hi[2]))), Op::Intersection);
      const double v0 = volume(m), v1 = volume(n);
      if (std::fabs(v0 - v1) > detail::sameVolumeBound(v0)) fail("the solid put together from the file changes when it goes through the Boolean (volume " + std::to_string(v0) + " -> " + std::to_string(v1) + ")");
      m = std::move(n);
    } catch (const BoolError& e) { if (e.stage == "heal") throw; fail(std::string("the solid put together from the file does not go through the Boolean (") + e.what() + ")"); }
  }
  for (const RimOp& rm : rims) {
    const detail::PKey key = canonPlane(xs[rm.plane].pl); int ci = -1; const int nc = (int)m.cyls.size();
    for (size_t i = 0; i < m.conics.size() && ci < 0; ++i) if (m.conicCyl[i] < nc && sameCylinder(m.cyls[m.conicCyl[i]], xs[rm.cyl].cy) && cmpV(m.conicPlane[i].n, key.n) == 0 && m.conicPlane[i].d == key.d) ci = (int)i;
    const Torus& T = xs[rm.torus].to;
    try {
      if (ci < 0) fail("the circle of a rounded edge was not found again");
      m = filletRim(m, ci, T.r);
    } catch (const BoolError& e) { if (e.stage == "heal") throw; fail(std::string("a rounded circular edge of the file could not be built (") + e.what() + ")"); }
    bool found = false; for (const Torus& t : m.tori) found = found || (isZero(t.c - T.c) && t.R == T.R && t.r == T.r && isZero(cross(t.a, T.a)));
    if (!found) fail("a face on a torus of the file is not the rounding that touches its two neighbours");
  }
  for (const ChordRim& cr : chordRims) {
    // the ring between the chord and the arc, added or taken away. Checked (doubles): the ring has the volume Pappus
    // gives it, and the solid changes by just that volume - the ring then lay wholly outside (inside) the solid read
    // with the chord, and the result has the faces of the file (the face on the chord is gone, the one on the torus is there).
    try {
      // (exactly: where a second way through boxes is registered - step_trimmed.hpp - it would go first for a torus, and its result, with vertices known as boxes, is not what a file is read as)
      struct Off { bool was; Off() : was(detail::boxesFirst()) { detail::boxesFirst() = false; } ~Off() { detail::boxesFirst() = was; } } off;
      const MixedSolid tool = torusSegment(cr.t, cr.x1, cr.y1, cr.x2, cr.y2, cr.ccw);
      const double pi = 3.14159265358979323846, rr = cr.t.r.toDouble(), a1 = std::atan2(cr.y1.toDouble(), cr.x1.toDouble()), a2 = std::atan2(cr.y2.toDouble(), cr.x2.toDouble());
      double th = cr.ccw ? a2 - a1 : a1 - a2; while (th <= 0) th += 2 * pi;
      const double mid = cr.ccw ? a1 + th / 2 : a1 - th / 2, area = 0.5 * rr * rr * (th - std::sin(th)), dc = 4 * rr * std::pow(std::sin(th / 2), 3) / (3 * (th - std::sin(th)));
      const double want = 2 * pi * (cr.t.R.toDouble() + dc * std::cos(mid)) * area, vt = volume(tool), v0 = volume(m);
      if (std::getenv("GEONEL_STEPDBG")) { const MTopo t = analyze(m); std::printf("dbg: chord rim: before the ring F %zu E %zu V %zu closed %d volume %.10g, ring %.10g (Pappus %.10g), tori %zu cyls %zu\n", t.F, t.E, t.V, (int)t.closed, v0, vt, want, m.tori.size(), m.cyls.size()); }
      if (std::fabs(vt - want) > 1e-4 * want) fail("the ring of a rounded circular edge does not have its volume");
      MixedSolid n = boolean(m, tool, cr.add ? Op::Union : Op::Difference); const double v1 = volume(n);
      if (std::fabs((v1 - v0) - (cr.add ? vt : -vt)) > 1e-4 * vt + 1e-9 * std::fabs(v0)) fail("a face on a torus of the file is not a rounding between its two neighbours (the solid changes by " + std::to_string(v1 - v0) + ", the ring is " + std::to_string(vt) + ")");
      const MTopo t1 = analyze(n);
      bool found = false; for (const Torus& t : n.tori) found = found || (isZero(t.c - cr.t.c) && t.R == cr.t.R && t.r == cr.t.r && isZero(cross(t.a, cr.t.a)));
      if (!found || !t1.closed) fail("a rounded circular edge of the file did not come out as a face on its torus");
      if (hasBoxedVertices(n)) fail("a rounded circular edge of the file could not be built exactly");
      m = std::move(n);
    } catch (const BoolError& e) { if (e.stage == "heal") throw; fail(std::string("a rounded circular edge of the file could not be built (") + e.what() + ")"); }
  }
  if (report) *report = rep;
  return m;
}

// The exact solid of a loose B-rep. The tolerance says how far the file may be off: vertices of one point apart, a
// vertex off its surfaces. It is also the room in which each surface is rounded to simple numbers (a quarter of it) -
// and where two surfaces meet at a small angle, rounding them by that much moves their common point by many times
// as much, out of the tolerance. So when the exact surfaces do not fit the file's vertices, the solid is built once
// more with the surfaces rounded by 1/64 of that (less simple numbers), the vertices still held to the tolerance the
// caller gave. If that does not fit either, the first reason is the one reported.
// Should healBrep ask whether the faces it has put together cross each other (selfIntersection, generic.hpp)?
// healBrep takes the faces of the file as they are: a file whose faces pass through each other - two bosses that
// overlap, a wall through a wall - closes up edge by edge and comes back as a "solid" that is none. With this set,
// such a file is refused (BoolError("heal")); a solid the check cannot decide (see SelfCheck) is taken in as before.
// Off by default, and that is a known gap, not a judgement that it does not matter: on the real-model corpus the check
// found no such file among the 1,127 solids it could decide, costs about as much again as reading for most solids and
// a minute or more for a few (docs/DECISIONS.md, 2026-12-08, the faces that cross - the numbers are there).
inline bool& readerSelfCheck() { static bool on = false; return on; }
namespace step_detail {
inline MixedSolid selfChecked(MixedSolid m) {
  if (!readerSelfCheck()) return m;
  const SelfCheck sc = selfIntersection(m);
  if (sc.verdict == SelfCheck::Crossing || sc.verdict == SelfCheck::Overlap) throw BoolError("heal", "the faces of the file cross each other: no solid (" + sc.what + ")");
  return m;
}
}  // namespace step_detail
inline MixedSolid healBrep(const LooseBrep& in, double tol, HealReport* report = nullptr, int depth = 0, double slack = 0) {
  if (depth != 0 || slack != 0) return step_detail::selfChecked(healBrepOnce(in, tol, report, depth, slack));
  MixedSolid m;
  try { m = healBrepOnce(in, tol, report, 0, 0); }
  catch (const BoolError& e) {
    const std::string w = e.what();
    if (e.stage != "heal" || (w.find("further away than the tolerance") == std::string::npos && w.find("do not pass through one point") == std::string::npos && w.find("would have to move by more") == std::string::npos)) throw;
    try { m = healBrepOnce(in, tol / 64, report, 0, 4 * tol); }
    catch (const BoolError&) { throw e; }
  }
  return step_detail::selfChecked(std::move(m));
}

// ------------------------------------------------------------------------------------------------ writing
// The solid as a STEP file (AP214, B-rep with exact surface types; lengths in millimetres). Coordinates are written as
// doubles with 17 digits. A curve in which two curved surfaces cross is written as a cubic B-spline through its points.
// An arc on a torus is written as a circle where it is one, else as a cubic B-spline through its sample points.
// Arcs of parabolas and hyperbolas (a cone cut along its axis) are written as PARABOLA and HYPERBOLA.
inline std::string writeStep(const MixedSolid& m, const std::string& name = "part", const StepLength& length = StepLength()) {
  std::string out; int next = 1; char buf[256];
  auto add = [&](const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; };
  auto num = [&](double v) { std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); s.insert(e, "."); } return s; };
  auto ref = [](int i) { return "#" + std::to_string(i); };
  auto pt = [&](const double* p) { return add("CARTESIAN_POINT('',(" + num(p[0]) + "," + num(p[1]) + "," + num(p[2]) + "))"); };
  auto dr = [&](const double* d) { const double l = step_detail::len3(d); return add("DIRECTION('',(" + num(d[0] / l) + "," + num(d[1] / l) + "," + num(d[2] / l) + "))"); };
  auto placement = [&](const double* o, const double* z, const double* x) { const int a = pt(o), b = dr(z), c = dr(x); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); };
  auto anyPerp = [](const double* z, double* x) { int s = 0; for (int k = 1; k < 3; ++k) if (std::fabs(z[k]) < std::fabs(z[s])) s = k; double e[3] = {0, 0, 0}; e[s] = 1; x[0] = z[1] * e[2] - z[2] * e[1]; x[1] = z[2] * e[0] - z[0] * e[2]; x[2] = z[0] * e[1] - z[1] * e[0]; };
  using step_detail::toD; using step_detail::dot3; using step_detail::len3;
  out += "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('geonel'),'2;1');\nFILE_NAME('" + name + ".step','2026-11-30T00:00:00',(''),(''),'geonel','geonel','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
  const int ctx = add("APPLICATION_CONTEXT('core data for automotive mechanical design processes')");
  add("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000," + ref(ctx) + ")");
  const int pctx = add("PRODUCT_CONTEXT(''," + ref(ctx) + ",'mechanical')");
  const int prod = add("PRODUCT('" + name + "','" + name + "','',(" + ref(pctx) + "))");
  const int pdf = add("PRODUCT_DEFINITION_FORMATION('',''," + ref(prod) + ")");
  const int pdc = add("PRODUCT_DEFINITION_CONTEXT('part definition'," + ref(ctx) + ",'design')");
  const int pd = add("PRODUCT_DEFINITION('design',''," + ref(pdf) + "," + ref(pdc) + ")");
  const int pds = add("PRODUCT_DEFINITION_SHAPE('',''," + ref(pd) + ")");
  const int lu = step_detail::writeLengthUnit(length, add), au = add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))"), su = add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
  // (the accuracy the file claims: edges on lines and conics are written as they are; an edge along the curve of two
  // curved surfaces is written as a cubic spline through sample points - measured in Rhino 8: within 1e-5 to 4e-5)
  bool fitted = false; for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) if (e.kind == EKind::Toric || e.kind == EKind::Quartic) fitted = true;
  const int unc = add(std::string("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(") + (fitted ? "1.E-04" : "1.E-07") + ")," + ref(lu) + ",'distance_accuracy_value','')");
  const int gctx = add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((" + ref(unc) + "))GLOBAL_UNIT_ASSIGNED_CONTEXT((" + ref(lu) + "," + ref(au) + "," + ref(su) + "))REPRESENTATION_CONTEXT('',''))");
  // vertices
  std::vector<int> vref(m.verts.size(), -1);
  auto vertexAt = [&](const double* p) { const int c = pt(p); return add("VERTEX_POINT(''," + ref(c) + ")"); };
  auto vertex = [&](int v) { if (vref[v] < 0) vref[v] = vertexAt(m.verts[v].p); return vref[v]; };
  // curves of conics, and the vertex of a closed one
  std::map<int, int> conicCurve, closedVertex, closedEdge;
  auto conicFrame = [&](const Conic& k, double* c, double* u, double* w, double* n, double& ru, double& rw) {
    toD(k.center, c); toD(k.u, u); toD(k.w, w); toD(cross(k.u, k.w), n);
    ru = std::sqrt(k.alpha.toDouble()) / len3(u); rw = std::sqrt(k.beta.toDouble()) / len3(w);
  };
  auto curveOfConic = [&](int ci) {
    auto it = conicCurve.find(ci); if (it != conicCurve.end()) return it->second;
    const Conic& k = m.conics[ci]; if (!closedConic(k.type) && !openConic(k.type)) throw BoolError("unsupported", "writeStep: an edge on a curve that is not a conic");
    if (openConic(k.type)) {  // y^2/beta - x^2/alpha = 1 or y = beta + x^2/alpha, with x = (X - centre).u and y = (X - centre).w
      double c[3], u[3], w[3]; toD(k.center, c); toD(k.u, u); toD(k.w, w); const double lu = len3(u), lw = len3(w), al = k.alpha.toDouble(), be = k.beta.toDouble();
      const double n[3] = {w[1] * u[2] - w[2] * u[1], w[2] * u[0] - w[0] * u[2], w[0] * u[1] - w[1] * u[0]};
      int id;
      if (k.type == ConicType::Hyperbola) { const int pl = placement(c, n, w); id = add("HYPERBOLA(''," + ref(pl) + "," + num(std::sqrt(be) / lw) + "," + num(std::sqrt(al) / lu) + ")"); }
      else { double v[3]; for (int i = 0; i < 3; ++i) v[i] = c[i] + be * w[i] / (lw * lw); const int pl = placement(v, n, w); id = add("PARABOLA(''," + ref(pl) + "," + num(al * lw / (4 * lu * lu)) + ")"); }
      return conicCurve[ci] = id;
    }
    double c[3], u[3], w[3], n[3], ru, rw; conicFrame(k, c, u, w, n, ru, rw);
    int id;
    if (std::fabs(ru - rw) <= 1e-12 * std::max(ru, rw)) { const int pl = placement(c, n, u); id = add("CIRCLE(''," + ref(pl) + "," + num(ru) + ")"); }
    else if (rw >= ru) { const int pl = placement(c, n, w); id = add("ELLIPSE(''," + ref(pl) + "," + num(rw) + "," + num(ru) + ")"); }
    else { const int pl = placement(c, n, u); id = add("ELLIPSE(''," + ref(pl) + "," + num(ru) + "," + num(rw) + ")"); }
    return conicCurve[ci] = id;
  };
  // edges: one EDGE_CURVE for each edge of the solid; returns the edge and whether the half edge runs along it
  std::map<std::tuple<int, int, int, int>, int> edgeRef;
  auto edgeOf = [&](const HalfEdge& e, bool& along) {
    if (e.kind == EKind::Toric) {
      // an arc of a curve on a torus, from its sample points: a circle where they lie on one (the seams of the torus,
      // its sections at a right angle to the axis and through it), else a cubic B-spline through them
      const int a = std::min(e.from, e.to), b = std::max(e.from, e.to); along = e.from == a;
      const auto key = std::make_tuple(4, e.conic, a, b); auto it = edgeRef.find(key); if (it != edgeRef.end()) return it->second;
      const auto& P = m.torics.at(e.conic).pts; const size_t n = P.size(); if (n < 3) throw BoolError("unsupported", "writeStep: an arc on a torus without sample points");
      const bool closedArc = a == b; const auto& p0 = P[0]; const auto& p1 = P[closedArc ? n / 3 : n / 2]; const auto& p2 = P[closedArc ? 2 * n / 3 : n - 1];
      const double u[3] = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]}, v[3] = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
      double nn[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]}; const double n2 = dot3(nn, nn); int cv = -1;
      if (n2 > 1e-18 * dot3(u, u) * dot3(v, v)) {
        // circumcentre: p0 + (|u|^2 (v x n) + |v|^2 (n x u)) / (2 |n|^2)
        const double vxn[3] = {v[1] * nn[2] - v[2] * nn[1], v[2] * nn[0] - v[0] * nn[2], v[0] * nn[1] - v[1] * nn[0]}, nxu[3] = {nn[1] * u[2] - nn[2] * u[1], nn[2] * u[0] - nn[0] * u[2], nn[0] * u[1] - nn[1] * u[0]};
        double c[3]; for (int k = 0; k < 3; ++k) c[k] = p0[k] + (dot3(u, u) * vxn[k] + dot3(v, v) * nxu[k]) / (2 * n2);
        const double w0[3] = {p0[0] - c[0], p0[1] - c[1], p0[2] - c[2]}; const double rad = len3(w0); bool circle = true;
        for (const auto& q : P) { const double w[3] = {q[0] - c[0], q[1] - c[1], q[2] - c[2]}; if (std::fabs(len3(w) - rad) > 1e-7 * rad || std::fabs(dot3(w, nn)) > 1e-7 * rad * std::sqrt(n2)) { circle = false; break; } }
        if (circle) cv = add("CIRCLE(''," + ref(placement(c, nn, w0)) + "," + num(rad) + ")");
      }
      if (cv < 0) {
        // (the points: for an arc of two of the kernel's own surfaces that was sampled unevenly, points at equal
        // distances along the curve - arcPointsForIntegration; at most 256 spans. The tangents: differences of fourth
        // order inside, of second order at the ends. Rhino 8 gave the edges of the first version - 64 spans, plain
        // central differences, one-sided at the ends - tolerances of 1e-4.)
        const std::vector<std::array<double, 3>> PF = closedArc ? P : detail::arcPointsForIntegration(m, m.torics.at(e.conic)); const size_t nf = PF.size();
        size_t step = std::max<size_t>(1, (nf - 1 + 255) / 256); for (size_t st2 = step; st2 <= 2 * step && st2 < nf; ++st2) if ((nf - 1) % st2 == 0) { step = st2; break; }
        std::vector<std::array<double, 3>> Q2; for (size_t i = 0; i < nf - 1; i += step) Q2.push_back(PF[i]); Q2.push_back(PF[nf - 1]);
        const bool even = (nf - 1) % step == 0;  // (the last span as long as the others: the differences below assume even steps)
        const int N = (int)Q2.size() - 1; std::string pts, mults = "4", knots = "0.";
        auto tan = [&](int i, double* t) {
          for (int k = 0; k < 3; ++k) {
            if (N < 4 || !even) { const auto& x = Q2[(size_t)std::max(0, i - 1)]; const auto& y = Q2[(size_t)std::min(N, i + 1)]; t[k] = (y[k] - x[k]) * ((i == 0 || i == N) ? 1.0 : 0.5); }
            else if (i == 0) t[k] = (-25 * Q2[0][k] + 48 * Q2[1][k] - 36 * Q2[2][k] + 16 * Q2[3][k] - 3 * Q2[4][k]) / 12;
            else if (i == N) t[k] = (25 * Q2[(size_t)N][k] - 48 * Q2[(size_t)N - 1][k] + 36 * Q2[(size_t)N - 2][k] - 16 * Q2[(size_t)N - 3][k] + 3 * Q2[(size_t)N - 4][k]) / 12;
            else if (i == 1) t[k] = (-3 * Q2[0][k] - 10 * Q2[1][k] + 18 * Q2[2][k] - 6 * Q2[3][k] + Q2[4][k]) / 12;
            else if (i == N - 1) t[k] = (3 * Q2[(size_t)N][k] + 10 * Q2[(size_t)N - 1][k] - 18 * Q2[(size_t)N - 2][k] + 6 * Q2[(size_t)N - 3][k] - Q2[(size_t)N - 4][k]) / 12;
            else t[k] = (Q2[(size_t)i - 2][k] - 8 * Q2[(size_t)i - 1][k] + 8 * Q2[(size_t)i + 1][k] - Q2[(size_t)i + 2][k]) / 12;
          }
        };
        for (int i = 0; i <= N; ++i) {
          if (i > 0) { double t0[3], t1[3], c1[3], c2[3]; tan(i - 1, t0); tan(i, t1); for (int k = 0; k < 3; ++k) { c1[k] = Q2[i - 1][k] + t0[k] / 3; c2[k] = Q2[i][k] - t1[k] / 3; } pts += "," + ref(pt(c1)) + "," + ref(pt(c2)) + ","; mults += i < N ? ",3" : ",4"; knots += "," + num((double)i); }
          pts += ref(pt(Q2[i].data()));
        }
        cv = add("B_SPLINE_CURVE_WITH_KNOTS('',3,(" + pts + "),.UNSPECIFIED.,.F.,.F.,(" + mults + "),(" + knots + "),.UNSPECIFIED.)");
      }
      const int va = vertex(a), vb = vertex(b);
      return edgeRef[key] = add("EDGE_CURVE(''," + ref(va) + "," + ref(vb) + "," + ref(cv) + ",.T.)");
    }
    if (e.kind == EKind::Quartic) {
      // the curve of two curved surfaces, as a cubic B-spline through points of the curve with the curve's own tangent
      // directions (the cross product of the two normals) - an approximation, as in every STEP file; the surfaces are exact
      const int a = std::min(e.from, e.to), b = std::max(e.from, e.to); along = e.from == a;
      const auto key = std::make_tuple(3, e.mid, a, b); auto it = edgeRef.find(key); if (it != edgeRef.end()) return it->second;
      const auto& pr = m.quartics.at(e.conic); detail::QuarticD qd(m, pr[0], pr[1], e.mid); double th0, dth; qd.range(m.verts[a].p, m.verts[b].p, m.verts[e.mid].p, th0, dth);
      const int N = std::max(8, (int)std::ceil(std::fabs(dth) / 0.1)); std::vector<std::array<double, 3>> P(N + 1), T(N + 1);
      for (int i = 0; i <= N; ++i) { const double sp = (double)i / N; qd.point(th0 + dth * sp * sp * (3 - 2 * sp), P[i].data()); }
      for (int k = 0; k < 3; ++k) { P[0][k] = m.verts[a].p[k]; P[N][k] = m.verts[b].p[k]; }
      const int nc = (int)m.cyls.size(), ns = (int)m.sphs.size();
      auto normal = [&](int g, const double* x, double* n) {
        double c[3], ax[3];
        if (g < nc) { toD(m.cyls[g].c, c); toD(m.cyls[g].a, ax); const double w[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}; const double t = dot3(w, ax) / dot3(ax, ax); for (int k = 0; k < 3; ++k) n[k] = w[k] - t * ax[k]; }
        else if (g < nc + ns) { toD(m.sphs[g - nc].c, c); for (int k = 0; k < 3; ++k) n[k] = x[k] - c[k]; }
        else { const Cone& co = m.cones[g - nc - ns]; toD(co.v, c); toD(co.a, ax); const double w[3] = {x[0] - c[0], x[1] - c[1], x[2] - c[2]}; const double wa = dot3(w, ax), aa = dot3(ax, ax), k1 = 1 + co.k.toDouble(); for (int k = 0; k < 3; ++k) n[k] = aa * w[k] - k1 * wa * ax[k]; }
      };
      for (int i = 0; i <= N; ++i) {
        const auto& pa = P[std::max(0, i - 1)]; const auto& pb = P[std::min(N, i + 1)]; double ch[3] = {pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]}; const double cl = len3(ch); for (double& x : ch) x /= cl;
        double n0[3], n1[3]; normal(pr[0], P[i].data(), n0); normal(pr[1], P[i].data(), n1);
        double t[3] = {n0[1] * n1[2] - n0[2] * n1[1], n0[2] * n1[0] - n0[0] * n1[2], n0[0] * n1[1] - n0[1] * n1[0]}; const double tl = len3(t), nl = len3(n0) * len3(n1);
        if (tl > 1e-6 * nl) { const double sg = dot3(t, ch) > 0 ? 1 : -1; for (int k = 0; k < 3; ++k) T[i][k] = sg * t[k] / tl; } else for (int k = 0; k < 3; ++k) T[i][k] = ch[k];  // (where the surfaces touch: the chord)
      }
      std::string pts, mults = "4", knots = "0."; 
      for (int i = 0; i <= N; ++i) {
        if (i > 0) { const double d[3] = {P[i][0] - P[i - 1][0], P[i][1] - P[i - 1][1], P[i][2] - P[i - 1][2]}; const double L = len3(d) / 3; double c1[3], c2[3]; for (int k = 0; k < 3; ++k) { c1[k] = P[i - 1][k] + T[i - 1][k] * L; c2[k] = P[i][k] - T[i][k] * L; } pts += "," + ref(pt(c1)) + "," + ref(pt(c2)) + ","; mults += i < N ? ",3" : ",4"; knots += "," + num((double)i); }
        pts += ref(pt(P[i].data()));
      }
      const int va = vertex(a), vb = vertex(b), cv = add("B_SPLINE_CURVE_WITH_KNOTS('',3,(" + pts + "),.UNSPECIFIED.,.F.,.F.,(" + mults + "),(" + knots + "),.UNSPECIFIED.)");
      return edgeRef[key] = add("EDGE_CURVE(''," + ref(va) + "," + ref(vb) + "," + ref(cv) + ",.T.)");
    }
    if (e.kind == EKind::Closed) {
      along = !e.rev; auto it = closedEdge.find(e.conic); if (it != closedEdge.end()) return it->second;
      const Conic& k = m.conics[e.conic]; double c[3], u[3], w[3], n[3], ru, rw; conicFrame(k, c, u, w, n, ru, rw);
      double p[3]; for (int i = 0; i < 3; ++i) p[i] = c[i] + ru * u[i] / len3(u);
      const int v = vertexAt(p), cv = curveOfConic(e.conic);
      return closedEdge[e.conic] = add("EDGE_CURVE(''," + ref(v) + "," + ref(v) + "," + ref(cv) + ",.T.)");
    }
    if (e.kind == EKind::Arc) {
      const int a = e.rev ? e.to : e.from, b = e.rev ? e.from : e.to; along = !e.rev;
      const auto key = std::make_tuple(1, e.conic, a, b); auto it = edgeRef.find(key); if (it != edgeRef.end()) return it->second;
      const int cv = curveOfConic(e.conic), va = vertex(a), vb = vertex(b);
      return edgeRef[key] = add("EDGE_CURVE(''," + ref(va) + "," + ref(vb) + "," + ref(cv) + ",.T.)");
    }
    const int a = std::min(e.from, e.to), b = std::max(e.from, e.to); along = e.from == a;
    const auto key = std::make_tuple(0, -1, a, b); auto it = edgeRef.find(key); if (it != edgeRef.end()) return it->second;
    const double* pa = m.verts[a].p; const double* pb = m.verts[b].p; const double d[3] = {pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]};
    const int va = vertex(a), vb = vertex(b), p0 = pt(pa), dd = dr(d), vec = add("VECTOR(''," + ref(dd) + ",1.)"), ln = add("LINE(''," + ref(p0) + "," + ref(vec) + ")");
    return edgeRef[key] = add("EDGE_CURVE(''," + ref(va) + "," + ref(vb) + "," + ref(ln) + ",.T.)");
  };
  // surfaces
  std::map<std::pair<int, int>, int> surfRef;
  auto surfaceOf = [&](const MFace& f, size_t fi) {
    const int kind = f.planar ? 0 : f.patch >= 0 ? 5 : f.cyl >= 0 ? 1 : f.sph >= 0 ? 2 : f.cone >= 0 ? 3 : 4, idx = f.planar ? (int)fi : f.patch >= 0 ? f.patch : f.cyl >= 0 ? f.cyl : f.sph >= 0 ? f.sph : f.cone >= 0 ? f.cone : f.tor;
    auto it = surfRef.find({kind, idx}); if (it != surfRef.end()) return it->second;
    double o[3], z[3], x[3]; int id;
    if (kind == 5) {
      // (M5) a NURBS patch: one rational Bezier piece, written as a B-spline surface with full multiplicities at 0 and 1.
      // Its normal is d/du x d/dv, the patch's own (MFace::outward says whether the face looks that way).
      const BezierPatch& bp = m.patches.at(idx); std::string cps, ws; bool rational = false;
      for (int i = 0; i <= bp.du; ++i) {
        cps += (i ? ",(" : "("); ws += (i ? ",(" : "(");
        for (int j = 0; j <= bp.dv; ++j) {
          const H4& h = bp.at(i, j); double c[3]; for (int k = 0; k < 3; ++k) c[k] = (h[k] / h[3]).toDouble();
          if (!(h[3] == bp.at(0, 0)[3])) rational = true;
          cps += (j ? "," : "") + ref(pt(c)); ws += (j ? "," : "") + num((h[3] / bp.at(0, 0)[3]).toDouble());
        }
        cps += ")"; ws += ")";
      }
      const std::string deg = std::to_string(bp.du) + "," + std::to_string(bp.dv), mu = "(" + std::to_string(bp.du + 1) + "," + std::to_string(bp.du + 1) + "),(" + std::to_string(bp.dv + 1) + "," + std::to_string(bp.dv + 1) + "),(0.,1.),(0.,1.),.UNSPECIFIED.";
      if (!rational) id = add("B_SPLINE_SURFACE_WITH_KNOTS(''," + deg + ",(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.," + mu + ")");
      else id = add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(" + deg + ",(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(" + mu + ") GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())");
      return surfRef[{kind, idx}] = id;
    }
    if (kind == 0) { toD(f.pl.n, z); const double s = f.pl.d.toDouble() / dot3(z, z); for (int k = 0; k < 3; ++k) o[k] = z[k] * s; anyPerp(z, x); id = add("PLANE(''," + ref(placement(o, z, x)) + ")"); }
    else if (kind == 1) { const Cylinder& c = m.cyls[idx]; toD(c.c, o); toD(c.a, z); anyPerp(z, x); id = add("CYLINDRICAL_SURFACE(''," + ref(placement(o, z, x)) + "," + num(std::sqrt(c.r2.toDouble())) + ")"); }
    else if (kind == 2) { const Sphere& s = m.sphs[idx]; toD(s.c, o); z[0] = z[1] = 0; z[2] = 1; x[0] = 1; x[1] = x[2] = 0; id = add("SPHERICAL_SURFACE(''," + ref(placement(o, z, x)) + "," + num(std::sqrt(s.r2.toDouble())) + ")"); }
    else if (kind == 3) { const Cone& c = m.cones[idx]; double v[3]; toD(c.v, v); toD(c.a, z); const double l = len3(z), t = std::sqrt(c.k.toDouble()); for (int k = 0; k < 3; ++k) o[k] = v[k] + z[k] / l; anyPerp(z, x); id = add("CONICAL_SURFACE(''," + ref(placement(o, z, x)) + "," + num(t) + "," + num(std::atan(t)) + ")"); }
    else { const Torus& t = m.tori[idx]; toD(t.c, o); toD(t.a, z); anyPerp(z, x); id = add("TOROIDAL_SURFACE(''," + ref(placement(o, z, x)) + "," + num(t.R.toDouble()) + "," + num(t.r.toDouble()) + ")"); }
    return surfRef[{kind, idx}] = id;
  };
  // shells: the outer one as it is; a void turned over and marked as such (so that a reader that goes by the flag and
  // one that goes by the sign of the volume both see the same solid)
  std::vector<int> fuf(m.faces.size()); for (size_t i = 0; i < fuf.size(); ++i) fuf[i] = (int)i;
  auto ffind = [&](int x) { while (fuf[x] != x) x = fuf[x] = fuf[fuf[x]]; return x; };
  { std::map<std::tuple<int, int, int, int>, int> first;
    for (size_t fi = 0; fi < m.faces.size(); ++fi) for (const auto& l : m.faces[fi].loops) for (const HalfEdge& e : l) {
      const auto key = e.kind == EKind::Closed ? std::make_tuple(2, e.conic, -1, -1) : e.kind == EKind::Arc ? std::make_tuple(1, e.conic, e.rev ? e.to : e.from, e.rev ? e.from : e.to) : std::make_tuple((int)e.kind + 10, e.kind == EKind::Line ? -1 : e.kind == EKind::Quartic ? e.mid : e.conic, std::min(e.from, e.to), std::max(e.from, e.to));  // (an arc on a torus: by its number)
      auto it = first.find(key); if (it == first.end()) first.emplace(key, (int)fi); else fuf[ffind((int)fi)] = ffind(it->second);
    } }
  std::vector<int> outerShells, voidShells;
  for (size_t root = 0; root < m.faces.size(); ++root) {
    if (ffind((int)root) != (int)root) continue;
    MixedSolid sub = m; sub.faces.clear(); std::vector<size_t> ids;
    for (size_t i = 0; i < m.faces.size(); ++i) if (ffind((int)i) == (int)root) { sub.faces.push_back(m.faces[i]); ids.push_back(i); }
    const bool isVoid = volume(sub) < 0; std::string faces;
    for (size_t fi : ids) {
      const MFace& f = m.faces[fi]; std::string bounds;
      for (size_t l = 0; l < f.loops.size(); ++l) {
        std::string oes;
        for (const HalfEdge& e : f.loops[l]) { bool along; const int ec = edgeOf(e, along); const int oe = add("ORIENTED_EDGE('',*,*," + ref(ec) + (along ? ",.T.)" : ",.F.)")); oes += (oes.empty() ? "" : ",") + ref(oe); }
        const int lp = add("EDGE_LOOP('',(" + oes + "))");
        const int fb = add(std::string(f.planar && l == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(lp) + (isVoid ? ",.F.)" : ",.T.)"));
        bounds += (bounds.empty() ? "" : ",") + ref(fb);
      }
      if (f.loops.empty()) {  // a whole sphere or torus: a point as its only bound
        double p[3];
        if (f.sph >= 0) { toD(m.sphs[f.sph].c, p); p[2] += std::sqrt(m.sphs[f.sph].r2.toDouble()); }
        else { const Torus& t = m.tori[f.tor]; double z[3], x[3]; toD(t.c, p); toD(t.a, z); anyPerp(z, x); const double l = len3(x), R = (t.R + t.r).toDouble(); for (int k = 0; k < 3; ++k) p[k] += x[k] / l * R; }
        const int v = vertexAt(p), vl = add("VERTEX_LOOP(''," + ref(v) + ")"), fb = add("FACE_BOUND(''," + ref(vl) + ",.T.)"); bounds = ref(fb);
      }
      const bool same = f.planar ? true : f.outward;
      const int sf = surfaceOf(f, fi), af = add("ADVANCED_FACE('',(" + bounds + ")," + ref(sf) + ((same != isVoid) ? ",.T.)" : ",.F.)"));
      faces += (faces.empty() ? "" : ",") + ref(af);
    }
    const int sh = add("CLOSED_SHELL('',(" + faces + "))");
    (isVoid ? voidShells : outerShells).push_back(sh);
  }
  if (outerShells.empty()) throw BoolError("input", "writeStep: the solid has no outer shell");
  if (outerShells.size() > 1 && !voidShells.empty()) throw BoolError("unsupported", "writeStep: several pieces with voids (write the pieces one by one: pieces())");
  std::string items; double o[3] = {0, 0, 0}, z[3] = {0, 0, 1}, x[3] = {1, 0, 0};
  items = ref(placement(o, z, x));
  if (voidShells.empty()) for (int sh : outerShells) items += "," + ref(add("MANIFOLD_SOLID_BREP('" + name + "'," + ref(sh) + ")"));
  else { std::string vs; for (int sh : voidShells) { const int os = add("ORIENTED_CLOSED_SHELL('',*," + ref(sh) + ",.F.)"); vs += (vs.empty() ? "" : ",") + ref(os); } items += "," + ref(add("BREP_WITH_VOIDS('" + name + "'," + ref(outerShells[0]) + ",(" + vs + "))")); }
  const int rep = add("ADVANCED_BREP_SHAPE_REPRESENTATION('',(" + items + ")," + ref(gctx) + ")");
  add("SHAPE_DEFINITION_REPRESENTATION(" + ref(pds) + "," + ref(rep) + ")");
  out += "ENDSEC;\nEND-ISO-10303-21;\n";
  return out;
}

namespace step_detail {
// A number of a file as a rational: the simplest one within 1e-12 of it (relative, for large numbers). A third written
// as 0.33333333333333331 is a third again - a solid written by the kernel with simple control points comes back as the
// same exact solid - and the 1.2e-15 that a system writes for the sine of pi is 0.
inline Q snapQ(double x) { return heal_detail::simplestNear(x, 1e-12 * std::max(1.0, std::fabs(x))); }

// A B-spline surface of a file on its way to the kernel: knots, control points, weights (empty: not rational).
struct RawSurface { int du = 0, dv = 0, nu = 0, nv = 0; std::vector<Q> ku, kv, w; std::vector<V3> pts; };
// The open ends of surfaces - loops of sides that no other side shares: where a cap will go - made planar exactly.
// A system writes the end of a tube in doubles: its control points lie in a plane up to a rounding, and a cap needs
// them in it exactly. Every such loop whose control points are within tol of the plane through three of them (far
// apart) has them moved into that plane (exact arithmetic; a loop that lies in a plane already is not touched).
inline void flattenEnds(std::vector<RawSurface>& S, double tol) {
  std::vector<V3> known; auto idOf = [&](const V3& p) { for (size_t i = 0; i < known.size(); ++i) if (isZero(known[i] - p)) return (int)i; known.push_back(p); return (int)known.size() - 1; };
  struct Row { size_t s; std::vector<size_t> idx; std::vector<int> ids; };
  std::vector<Row> rows; std::map<std::vector<int>, int> count;
  for (size_t s = 0; s < S.size(); ++s) {
    const size_t nu = (size_t)S[s].nu, nv = (size_t)S[s].nv;
    for (int side = 0; side < 4; ++side) {
      Row r; r.s = s;
      if (side < 2) for (size_t j = 0; j < nv; ++j) r.idx.push_back((side == 0 ? 0 : nu - 1) * nv + j);
      else for (size_t i = 0; i < nu; ++i) r.idx.push_back(i * nv + (side == 2 ? 0 : nv - 1));
      for (size_t k : r.idx) r.ids.push_back(idOf(S[s].pts[k]));
      std::vector<int> key = r.ids; std::sort(key.begin(), key.end());
      if (key.front() == key.back()) continue;  // (a side that is a point)
      ++count[key]; rows.push_back(std::move(r));
    }
  }
  std::vector<size_t> free;
  for (size_t r = 0; r < rows.size(); ++r) { std::vector<int> key = rows[r].ids; std::sort(key.begin(), key.end()); if (count[key] == 1) free.push_back(r); }
  std::vector<int> uf(free.size()); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
  std::function<int(int)> find = [&](int x) { return uf[(size_t)x] == x ? x : uf[(size_t)x] = find(uf[(size_t)x]); };
  for (size_t a = 0; a < free.size(); ++a) for (size_t b = a + 1; b < free.size(); ++b) {
    const Row& A = rows[free[a]]; const Row& B = rows[free[b]];
    if (A.ids.front() == B.ids.front() || A.ids.front() == B.ids.back() || A.ids.back() == B.ids.front() || A.ids.back() == B.ids.back()) uf[(size_t)find((int)a)] = find((int)b);
  }
  for (size_t g = 0; g < free.size(); ++g) {
    if (find((int)g) != (int)g) continue;
    std::vector<std::pair<size_t, size_t>> at;  // (surface, index) of every control point of the loop
    for (size_t a = 0; a < free.size(); ++a) if (find((int)a) == (int)g) for (size_t k : rows[free[a]].idx) at.push_back({rows[free[a]].s, k});
    auto P = [&](size_t i) -> V3& { return S[at[i].first].pts[at[i].second]; };
    auto dd = [&](const V3& v) { return std::sqrt(dot(v, v).toDouble()); };
    size_t i1 = 0, i2 = 0; double best = -1;
    for (size_t i = 1; i < at.size(); ++i) { const double d = dd(P(i) - P(0)); if (d > best) { best = d; i1 = i; } }
    if (!(best > 0)) continue;
    best = -1; for (size_t i = 1; i < at.size(); ++i) { const double d = dd(cross(P(i1) - P(0), P(i) - P(0))); if (d > best) { best = d; i2 = i; } }
    const V3 n = cross(P(i1) - P(0), P(i2) - P(0)); const Q nn = dot(n, n); if (nn.sign() == 0) continue;
    const Q d = dot(n, P(0)); const double nl = std::sqrt(nn.toDouble());
    double dev = 0; bool exact = true;
    for (size_t i = 0; i < at.size(); ++i) { const Q off = dot(n, P(i)) - d; if (off.sign() != 0) exact = false; dev = std::max(dev, std::fabs(off.toDouble()) / nl); }
    if (exact || dev > tol) continue;
    for (size_t i = 0; i < at.size(); ++i) { V3& p = P(i); p = p - n * ((dot(n, p) - d) / nn); }
  }
}
}  // namespace step_detail

// the solids of a STEP file as exact solids
// A B-rep whose curved faces are whole B-spline surfaces (not trimmed: bounded by the surface's own four sides) and whose
// other faces are planes closing the open ends - an extrusion, a solid of revolution, a tube - as a NURBS solid of the
// kernel (M6: the first free-form faces taken in). The surfaces are taken as the file gives them: its decimal numbers,
// each as the simplest rational within 1e-12 of it, are the exact control points; control points of different surfaces within tol of each other are made one point (the
// two halves of a closed surface, written with different last digits). Nothing else is repaired. False (with the reason): a face on a cylinder, sphere, cone or torus of the file's own kind; a trimmed
// face (a corner of a face that is no corner of its surface, more than one loop); surfaces that do not close up exactly;
// a void.
inline bool wholeNurbsSolidOfBrep(const LooseBrep& in, double tol, NurbsSolid& out, std::string& why) {
  using step_detail::Nurbs;
  std::vector<NurbsSurface> surfaces; std::vector<step_detail::RawSurface> raw; std::set<int> used; size_t planar = 0;
  // Control points of different surfaces that the file means as one point - written with different last digits, as
  // systems do for the two halves of a closed surface - are made one: every point within tol of an earlier one takes
  // that one's coordinates (weights within 1e-12 likewise). The only repair done here.
  std::vector<std::array<double, 3>> reps; std::map<std::array<long long, 3>, std::vector<int>> grid; std::vector<double> wreps;
  auto cell = [&](const std::array<double, 3>& x) { return std::array<long long, 3>{(long long)std::floor(x[0] / tol), (long long)std::floor(x[1] / tol), (long long)std::floor(x[2] / tol)}; };
  auto welded = [&](const std::array<double, 3>& x) {
    const auto c = cell(x);
    for (long long dx = -1; dx <= 1; ++dx) for (long long dy = -1; dy <= 1; ++dy) for (long long dz = -1; dz <= 1; ++dz) {
      const auto it = grid.find({c[0] + dx, c[1] + dy, c[2] + dz}); if (it == grid.end()) continue;
      for (int r : it->second) { double d2 = 0; for (int k = 0; k < 3; ++k) d2 += (reps[(size_t)r][k] - x[k]) * (reps[(size_t)r][k] - x[k]); if (d2 <= tol * tol) return reps[(size_t)r]; }
    }
    grid[c].push_back((int)reps.size()); reps.push_back(x); return x;
  };
  auto weldedW = [&](double w) { for (double r : wreps) if (std::fabs(r - w) <= 1e-12 * std::max(1.0, std::fabs(r))) return r; wreps.push_back(w); return w; };
  for (const LooseBFace& f : in.faces) {
    if (f.shell != 0) { why = "a void"; return false; }
    if (f.surf < 0 || f.surf >= (int)in.surfs.size()) { why = "a face without a surface"; return false; }
    const LooseSurface& S = in.surfs[(size_t)f.surf];
    if (!S.nurbs) { if (S.type == "PLANE") { if (f.loops.size() != 1) { why = "a planar face with a hole"; return false; } ++planar; continue; } why = "a face on a surface of the kind " + S.type + " next to free-form faces"; return false; }
    if (!used.insert(f.surf).second) { why = "two faces on one B-spline surface (trimmed)"; return false; }
    const Nurbs& nb = *S.nurbs;
    if (f.loops.size() != 1) { why = "a face on a B-spline surface with " + std::to_string(f.loops.size()) + " loops (trimmed)"; return false; }
    // every corner of the face is a corner of the surface
    const double u0 = nb.ku[(size_t)nb.du], u1 = nb.ku[(size_t)nb.nu], v0 = nb.kv[(size_t)nb.dv], v1 = nb.kv[(size_t)nb.nv];
    double cs[4][3]; nb.eval(u0, v0, cs[0]); nb.eval(u1, v0, cs[1]); nb.eval(u1, v1, cs[2]); nb.eval(u0, v1, cs[3]);
    for (const LooseUse& u : f.loops[0]) {
      if (u.edge < 0 || u.edge >= (int)in.edges.size()) { why = "a loop with an unknown edge"; return false; }
      for (int v : {in.edges[(size_t)u.edge].v0, in.edges[(size_t)u.edge].v1}) {
        if (v < 0 || v >= (int)in.verts.size()) { why = "an edge without its ends"; return false; }
        bool corner = false; for (int c = 0; c < 4; ++c) { double d2 = 0; for (int k = 0; k < 3; ++k) d2 += (in.verts[(size_t)v][k] - cs[c][k]) * (in.verts[(size_t)v][k] - cs[c][k]); if (d2 <= tol * tol) corner = true; }
        if (!corner) { why = "a face on a B-spline surface that ends away from the surface's corners (trimmed)"; return false; }
      }
    }
    step_detail::RawSurface R; R.du = nb.du; R.dv = nb.dv; R.nu = nb.nu; R.nv = nb.nv; bool rational = false;
    for (double k : nb.ku) R.ku.push_back(Q::fromDouble(k));
    for (double k : nb.kv) R.kv.push_back(Q::fromDouble(k));
    for (const auto& x0 : nb.xyz) { const std::array<double, 3> x = welded(x0); R.pts.push_back(V3(step_detail::snapQ(x[0]), step_detail::snapQ(x[1]), step_detail::snapQ(x[2]))); }
    for (double x0 : nb.w) { const double x = weldedW(x0); R.w.push_back(step_detail::snapQ(x)); if (x != 1) rational = true; }
    if (!rational) R.w.clear();
    raw.push_back(std::move(R));
  }
  if (raw.empty()) { why = "no free-form face"; return false; }
  step_detail::flattenEnds(raw, tol);  // (open ends that are planar up to a rounding: planar)
  for (const step_detail::RawSurface& R : raw) {
    try { surfaces.push_back(NurbsSurface::make(R.du, R.dv, R.ku, R.kv, R.pts, R.w)); }
    catch (const BoolError& e) { why = std::string("a B-spline surface the kernel does not take: ") + e.what(); return false; }
  }
  try { out = solidFrom(surfaces); } catch (const BoolError& e) { why = std::string("the whole surfaces do not make a solid: ") + e.what(); return false; }
  if (out.caps.size() != planar) { why = "the planar faces of the file are not the planes that close the surfaces' open ends"; return false; }
  const NTopo t = analyze(out);
  if (!t.closed || !t.oriented) { why = "the whole surfaces do not close up"; return false; }
  return true;
}

// (set by step_trimmed.hpp: a B-rep with trimmed free-form faces as whole solids and a formula. False, with the reason: not taken in)
using TrimmedReader = bool (*)(const LooseBrep&, double, MixedSolid&, std::string&);
inline TrimmedReader& trimmedReader() { static TrimmedReader f = nullptr; return f; }
// (set by step_trimmed.hpp: a prism with free-form walls, face by face. False, with the reason: no such prism)
inline TrimmedReader& prismReader() { static TrimmedReader f = nullptr; return f; }
// (set by step_trimmed.hpp: a solid of revolution with whole circles as edges, from its profile. False, with the reason: no such solid)
inline TrimmedReader& revolvedReader() { static TrimmedReader f = nullptr; return f; }

// Every solid of a STEP file as a solid of the kernel: healBrep for planes, cylinders, spheres, cones (and the tori of
// rounded edges); where that refuses a face on a free-form surface, the whole-surface way above; then a prism with
// free-form walls, face by face; where the free-form faces are trimmed, the whole solids and a formula; and last - also
// for a solid without free-form faces that healBrep refuses - a solid of revolution from its profile (the last three:
// step_trimmed.hpp, when that header is included).
inline std::vector<MixedSolid> solidsOfStep(const std::string& text, double tol, std::vector<HealReport>* reports = nullptr, bool placed = false) {
  std::vector<MixedSolid> out;
  for (const LooseBrep& b : readStep(text, placed)) {
    HealReport r;
    try { out.push_back(healBrep(b, tol, &r)); }
    catch (const BoolError& e) {
      bool freeform = false; for (const LooseSurface& S : b.surfs) if (S.nurbs) freeform = true;
      NurbsSolid ns; std::string why;
      if (!freeform) { MixedSolid m; std::string why4; if (!revolvedReader() || !revolvedReader()(b, tol, m, why4)) throw; out.push_back(std::move(m)); }
      else if (wholeNurbsSolidOfBrep(b, tol, ns, why)) out.push_back(toMixed(ns));
      else {
        MixedSolid m; std::string why2 = "not tried (step_trimmed.hpp is not included)", why3 = why2;
        if (prismReader() && prismReader()(b, tol, m, why3)) out.push_back(std::move(m));
        else {
          std::string why4 = why2;
          if ((!trimmedReader() || !trimmedReader()(b, tol, m, why2)) && (!revolvedReader() || !revolvedReader()(b, tol, m, why4)))
            throw BoolError(e.stage, std::string(e.what()) + " | as whole free-form surfaces: " + why + " | as a prism: " + why3 + " | as whole solids and a formula: " + why2 + " | as a solid of revolution: " + why4);
          out.push_back(std::move(m));
        }
      }
      r = HealReport(); r.corners = b.verts.size(); r.points = out.back().verts.size();
    }
    if (reports) reports->push_back(r);
  }
  return out;
}

// The solid with every face moved by d along its outward normal (d < 0: inwards): planes are shifted, radii change,
// a cone keeps its angle. The faces, edges and vertices stay the ones the solid has - the new solid is built from the
// moved surfaces the way a file is (healBrep), so edges stay sharp: this is the offset that hollowing and wall
// thickness need, not the rounded one. Refused when the solid cannot keep its faces (a hole that closes, a face that
// vanishes), and when faces that were apart run into each other (BoolError("offset"); see the check at the end). Exact for planes along the coordinate axes and for curved surfaces; a slanted plane is moved by d up to
// tol (its exact position would not be rational).
// tol = 0 (the default): 1e-6 for a solid of the size 1/64 and more, and 1e-6 of the size (the power of two at or
// below it) for a smaller one. (The default was 1e-6 for every solid: a tolerance as large as a solid of the size
// 2^-20, and 7 % of one of 2^-16 - the radii were rounded by that much, and the solid that came back had 2.8 % more
// volume, a ball of 2^-20 39 %, without a word. tests_scale, docs/DECISIONS.md 2026-12-08.)
inline MixedSolid offsetSolid(const MixedSolid& m, const Q& d, double tol = 0) {
  refusePatchFaces(m, "offsetSolid");
  std::vector<LooseBrep> ls = readStep(writeStep(m));
  if (ls.size() != 1) throw BoolError("unsupported", "offsetSolid: a solid in several pieces (offset the pieces one by one: pieces())");
  LooseBrep& L = ls[0]; const double dd = d.toDouble(); std::vector<int> sense(L.surfs.size(), 0);
  if (!(tol > 0)) { double byCurves = 0, size = looseSize(L, &byCurves); if (!(size > 0)) size = byCurves; tol = size > 0 && size < 1.0 / 64 ? 1e-6 * std::ldexp(1.0, (int)std::floor(std::log2(size))) : 1e-6; }
  for (const LooseBFace& f : L.faces) { const int sg = f.same ? 1 : -1; if (sense[f.surf] && sense[f.surf] != sg) throw BoolError("unsupported", "offsetSolid: one surface used from both sides"); sense[f.surf] = sg; }
  for (size_t i = 0; i < L.surfs.size(); ++i) {
    LooseSurface& S = L.surfs[i]; const double sd = dd * sense[i]; if (!sense[i]) continue;
    if (S.kind == 0) { const double l = step_detail::len3(S.a); for (int k = 0; k < 3; ++k) S.o[k] += S.a[k] / l * sd; }
    else if (S.kind == 1 || S.kind == 2) { S.r += sd; if (!(S.r > tol)) throw BoolError("offset", "a cylinder or a sphere closes up at this distance"); }
    else if (S.kind == 3) S.r += sd / std::cos(S.ang);
    else if (S.kind == 4) { S.r2 += sd; if (!(S.r2 > tol && S.r2 < S.r)) throw BoolError("offset", "a torus closes up at this distance"); }
  }
  MixedSolid r;
  try { r = healBrep(L, tol, nullptr, 0, 8 * std::fabs(dd)); }
  catch (const BoolError& e) { if (e.stage != "heal") throw; throw BoolError("offset", std::string("the solid does not keep its faces at this distance (") + e.what() + ")"); }
  // sanity (doubles): the volume changes by about the distance times the area
  const double v0 = volume(m), v1 = volume(r), area = sheetArea(m);
  // (the slack for the rounding of the two volumes: 1e-9 for a volume of 1 and more, as it was, and 1e-9 of the volume below that)
  if (dd != 0 && ((v1 - v0) * dd <= 0 || std::fabs((v1 - v0) - dd * area) > 0.75 * std::fabs(dd) * area + 1e-9 * std::min(1.0, std::max(std::fabs(v0), std::fabs(v1))))) throw BoolError("offset", "the solid does not keep its shape at this distance (its volume changes by " + std::to_string(v1 - v0) + ", the distance times its area is " + std::to_string(dd * area) + ")");
  // Faces that were apart may have run into each other (two bosses nearer than twice the distance, the walls of a slot):
  // the moved faces still close up, edge by edge, and the Boolean below does not look at two faces of one operand. The
  // faces are checked for crossing or lying on each other, exactly (selfIntersection, generic.hpp); what cannot be
  // checked is refused. (Until 2026-12-08 such an offset came back, its overlap counted twice in the volume.)
  { const SelfCheck sc = selfIntersection(r);
    if (sc.verdict == SelfCheck::Crossing || sc.verdict == SelfCheck::Overlap) throw BoolError("offset", "faces of the solid run into each other at this distance (" + sc.what + ")");
    if (sc.verdict != SelfCheck::Clean) throw BoolError("offset", "the offset solid could not be checked for faces that cross each other (" + sc.what + ")"); }
  double c[3], reach; detail::reachOf(r, c, reach); auto grid = [](double x) { return Q::fromDouble(std::floor(x * 64 + 0.5) / 64 + 1.0 / 128); };
  const MixedSolid n = boolean(r, toMixed(makeBox(grid(c[0] - reach), grid(c[1] - reach), grid(c[2] - reach), grid(c[0] + reach), grid(c[1] + reach), grid(c[2] + reach))), Op::Intersection);
  if (std::fabs(volume(n) - v1) > detail::sameVolumeBound(v1)) throw BoolError("offset", "the offset solid changes when it goes through the Boolean");
  return n;
}
// The solid hollowed out: a wall of thickness t stays everywhere (the outside is kept, the inside is the solid moved
// inwards by t).
inline MixedSolid hollowed(const MixedSolid& m, const Q& t, double tol = 0) {
  if (t.sign() <= 0) throw BoolError("input", "hollowed: the wall thickness must be positive");
  return boolean(m, offsetSolid(m, Q(0) - t, tol), Op::Difference);
}

}  // namespace geonel::exact
