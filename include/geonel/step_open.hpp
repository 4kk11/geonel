// fast/fb_step_open.hpp — open faces and curves in STEP files, beside the solids (AP214, as Rhino keeps them: a part each).
//
//   writeStepParts({solids, sheets, wires, points}, options, &report)   one file of all of them. Solids alone: the very text of writeStepFast
//     sheets   a Solid with edges of one face: SHELL_BASED_SURFACE_MODEL, a shell for every lot of faces that hangs together
//              (OPEN_SHELL, or CLOSED_SHELL where no edge is free), in a MANIFOLD_SURFACE_SHAPE_REPRESENTATION
//     wires    a Path (fb_sweep.hpp): an element of a GEOMETRIC_CURVE_SET. A line and an arc trimmed, a whole circle, a B-spline as they are, more
//              than one piece a COMPOSITE_CURVE. A chain of points becomes what the edges of a solid become (WriteOptions::fit)
//     points   elements of the same GEOMETRIC_CURVE_SET
//     A file with more than one kind has one product, whose plain SHAPE_REPRESENTATION the others are tied to.
//   readWiresFast(text, options, &points)    the curves of a file that belong to no face: elements of GEOMETRIC_CURVE_SET and GEOMETRIC_SET, and
//              curves that stand in a representation by themselves. One StepWire each: the Path, piece by piece, or why it could not be read.
//              points, where asked for: those of the same sets (in the order of the file), ok and p
//   (the sheets of a file: readSheetsFast, fb_step_in.hpp)
#pragma once
#include "fb_step_in.hpp"
#include "fb_step_out.hpp"
#include "fb_wire.hpp"
#include "fb_sweep.hpp"

namespace fb {

struct StepParts { std::vector<Solid> solids, sheets; std::vector<Path> wires; std::vector<P3> points; double unitInMetres = 1e-3; };  // unitInMetres: of the wires and points (solids and sheets know their own; all have to agree)
struct StepWire { bool ok = false; std::string why; Path w; P3 p; int id = 0; std::string name; double unitInMetres = 0; std::string unit; };

namespace fout {

// the same piece run from its first parameter to its last
inline Strand forward(Strand s) {
  if (!s.rev) return s; Curve& c = s.c; s.rev = false; const double a = s.t0, b = s.t1;
  if (c.kind == Curve::Line) { c.f.x = c.f.x * -1; s.t0 = -b; s.t1 = -a; }
  else if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { c.f.y = c.f.y * -1; c.f.z = c.f.z * -1; s.t0 = -b; s.t1 = -a; }
  else if (c.kind == Curve::BSpline) { std::reverse(c.cp.begin(), c.cp.end()); std::reverse(c.w.begin(), c.w.end()); std::reverse(c.k.t.begin(), c.k.t.end()); for (double& t : c.k.t) t = -t; s.t0 = -b; s.t1 = -a; }
  else { std::reverse(c.pts.begin(), c.pts.end()); std::reverse(c.qa.begin(), c.qa.end()); std::reverse(c.qb.begin(), c.qb.end()); const double n = (double)c.pts.size() - 1; s.t0 = n - b; s.t1 = n - a; }
  return s; }

struct PartWriter : Writer {
  using Writer::Writer;

  int trimmed(int curve, const P3& a, const P3& b, double t0, double t1) { const int p = pt(a), q = pt(b); return add("TRIMMED_CURVE(''," + ref(curve) + ",(" + ref(p) + ",PARAMETER_VALUE(" + num(t0) + ")),(" + ref(q) + ",PARAMETER_VALUE(" + num(t1) + ")),.T.,.PARAMETER.)"); }
  int piece(const Strand& s0, double size) {
    Strand s = forward(s0); if (!(s.t1 > s.t0)) throw FastError("input", "STEP out: a curve of no range");
    if (s.c.kind == Curve::Chain) { Edge e; e.c = s.c; e.t0 = s.t0; e.t1 = s.t1; Fit f = fitted(e, size); worst = std::max(worst, f.off); R.fitError = std::max(R.fitError, f.error); s = strandOf(f.c, f.t0, f.t1); }
    const Curve& c = s.c; const P3 a = c.eval(s.t0), b = c.eval(s.t1);
    if (c.kind == Curve::Line) { const int p = pt(a), d = dr(c.f.x), v = add("VECTOR(''," + ref(d) + ",1.)"); return trimmed(add("LINE(''," + ref(p) + "," + ref(v) + ")"), a, b, 0, (s.t1 - s.t0) * mm); }
    if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) {
      Frame f = c.f; double t0 = s.t0, t1 = s.t1; const bool all = t1 - t0 >= TWO_PI * (1 - 1e-12); int id;
      if (c.kind == Curve::Circle || c.r == c.r2) { turnTo(f, t0); t1 -= t0; t0 = 0; id = add("CIRCLE(''," + ref(place(f)) + "," + num(c.r * mm) + ")"); }
      else { double ra = c.r, rb = c.r2; if (rb > ra) { std::swap(ra, rb); turnTo(f, 0.5 * PI); t0 -= 0.5 * PI; t1 -= 0.5 * PI; } id = add("ELLIPSE(''," + ref(place(f)) + "," + num(ra * mm) + "," + num(rb * mm) + ")"); }
      return all ? id : trimmed(id, a, b, t0, t1); }
    Net n; n.k = c.k; for (size_t i = 0; i < c.cp.size(); ++i) { const double w = c.w.empty() ? 1 : c.w[i]; n.c.push_back({c.cp[i].x * w, c.cp[i].y * w, c.cp[i].z * w, w}); } n = part(std::move(n), s.t0, s.t1);
    std::vector<P3> cp; std::vector<double> w; for (const auto& h : n.c) { if (!(h[3] > 0)) throw FastError("input", "STEP out: a weight of nothing"); cp.push_back({h[0] / h[3], h[1] / h[3], h[2] / h[3]}); w.push_back(h[3]); } return spline(n.k, cp, w); }

  int wire(const Path& p) {
    if (p.empty()) throw FastError("input", "STEP out: no curve"); const double size = wireBox(p).size(); if (!(size > 0) || !std::isfinite(size)) throw FastError("input", "STEP out: a curve of no length"); for (size_t i = 0; i + 1 < p.size(); ++i) worst = std::max(worst, dist(fsweep::last(p[i]), fsweep::first(p[i + 1])));
    top = std::max(top, size); ++R.wires; if (p.size() == 1) return piece(p[0], size); const bool closed = wireClosed(p); std::string l;
    for (size_t i = 0; i < p.size(); ++i) { const int c = piece(p[i], size); l += (i ? "," : "") + ref(add(std::string("COMPOSITE_CURVE_SEGMENT(") + (i + 1 < p.size() || closed ? ".CONTINUOUS." : ".DISCONTINUOUS.") + ",.T.," + ref(c) + ")")); } return add("COMPOSITE_CURVE('',(" + l + "),.F.)"); }

  std::string parts(const std::vector<const Solid*>& S, const std::vector<const Solid*>& H, const std::vector<Path>& W, const std::vector<P3>& D, double wireUnit) {
    double m = 0; std::string un = "MM"; auto same = [&](double u) { if (!(u > 0)) return; if (!(m > 0)) m = u; else if (std::fabs(u - m) > 1e-12 * m) throw FastError("input", "STEP out: parts in different units"); }; for (const auto* l : {&S, &H}) for (const Solid* s : *l) { if (!(m > 0) && s->unitInMetres > 0) un = s->unit; same(s->unitInMetres); } if (!W.empty() || !D.empty()) same(wireUnit); if (!(m > 0)) m = 1e-3;
    if (O.millimetres) { mm = m * 1000; m = 1e-3; un = "MM"; if (std::fabs(mm - 1) < 1e-12) mm = 1; }
    const int at = place(Frame()); std::vector<std::pair<std::string, std::vector<int>>> reps; std::vector<int> i{at};
    for (const Solid* s : S) solid(*s, i); if (i.size() > 1) reps.push_back({"ADVANCED_BREP_SHAPE_REPRESENTATION", i}); i = {at};
    for (const Solid* s : H) solid(*s, i, true); if (i.size() > 1) reps.push_back({"MANIFOLD_SURFACE_SHAPE_REPRESENTATION", i}); i = {at};
    if (!W.empty() || !D.empty()) { std::string l; for (const Path& p : W) l += (l.empty() ? "" : ",") + ref(wire(p)); for (const P3& p : D) l += (l.empty() ? "" : ",") + ref(pt(p)); i.push_back(add("GEOMETRIC_CURVE_SET('" + clean(O.name) + "',(" + l + "))")); reps.push_back({"GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION", i}); }
    if (reps.empty()) throw FastError("input", "STEP out: nothing to write"); return file(clean(O.name), m, un, reps); } };

}  // namespace fout

inline std::string writeStepParts(const StepParts& P, const WriteOptions& O = {}, WriteReport* rep = nullptr) {
  if (P.sheets.empty() && P.wires.empty() && P.points.empty()) return writeStepFast(P.solids, O, rep);
  WriteReport R; fout::PartWriter W(O, R); std::vector<Solid> T(P.solids.size()); std::vector<const Solid*> s, h; for (size_t i = 0; i < P.solids.size(); ++i) s.push_back(&fout::forReader(P.solids[i], O, R, T[i])); for (const Solid& x : P.sheets) h.push_back(&x);
  std::string t = W.parts(s, h, P.wires, P.points, P.unitInMetres); if (rep) *rep = R; return t; }

namespace fin {

inline bool isCurve(const File& F, int id) { for (sv t : {sv("LINE"), sv("CIRCLE"), sv("ELLIPSE"), sv("PARABOLA"), sv("HYPERBOLA"), sv("POLYLINE"), sv("TRIMMED_CURVE"), sv("SURFACE_CURVE"), sv("SEAM_CURVE"), sv("INTERSECTION_CURVE"), sv("COMPOSITE_CURVE"), sv("COMPOSITE_CURVE_ON_SURFACE"), sv("BOUNDARY_CURVE"), sv("B_SPLINE_CURVE"), sv("B_SPLINE_CURVE_WITH_KNOTS"), sv("BEZIER_CURVE"), sv("UNIFORM_CURVE"), sv("QUASI_UNIFORM_CURVE"), sv("OFFSET_CURVE_3D")}) if (F.rec(id, t)) return true; return false; }

// a curve with its ends, a piece for every piece the file has
inline Path wireOf(Builder& B, int id, int depth = 0) {
  if (depth > 12) bad("curves that refer to each other without end"); const File& F = B.F; const Rec* q;
  if ((q = F.rec(id, "COMPOSITE_CURVE")) || (q = F.rec(id, "COMPOSITE_CURVE_ON_SURFACE")) || (q = F.rec(id, "BOUNDARY_CURVE"))) { const Par l = F.arg(*q, 1); if (l.t != 'l' || l.b == l.a || l.b - l.a > 100000) bad("a composite curve without parts"); Path r;
    for (int i = l.a; i < l.b; ++i) { if (F.p[(size_t)i].t != 'r') bad("a part of a composite curve is missing"); const Rec& g = B.need(F.p[(size_t)i].a, "COMPOSITE_CURVE_SEGMENT"); Path p = wireOf(B, B.ref(g, 2), depth + 1); if (!B.flag(F.arg(g, 1))) p = fsweep::backwards(p); r.insert(r.end(), p.begin(), p.end()); }
    Box b; for (const Strand& s : r) { b.add(fsweep::first(s)); b.add(fsweep::last(s)); b.add(s.c.eval(0.5 * (s.t0 + s.t1))); } for (size_t i = 0; i + 1 < r.size(); ++i) if (dist(fsweep::last(r[i]), fsweep::first(r[i + 1])) > 1e-3 * b.size()) bad("a composite curve whose parts do not follow one another"); return r; }
  Builder::Cv v = B.curve(id); Edge e; const bool turned = v.rev; P3 a = v.a, b = v.b; if (!v.cut) { if (v.conic || v.c.kind == Curve::Line) bad("a curve without ends"); if (v.c.kind == Curve::BSpline) return {strandOf(v.c, v.c.k.lo(), v.c.k.hi(), turned)}; return {strandOf(v.c, 0, TWO_PI, turned)}; }
  if (turned) std::swap(a, b); if (v.conic) Builder::conicSpline(v, a, b); e.c = std::move(v.c); double size = dist(a, b); if (e.c.kind == Curve::Circle || e.c.kind == Curve::Ellipse) size = std::max(e.c.r, e.c.r2); else if (e.c.kind == Curve::BSpline) size = Builder::extent(e.c);
  const bool back = Builder::range(e, a, b, dist(a, b) <= 1e-9 * size && e.c.kind != Curve::Line, 1e-12 * size); return {strandOf(e.c, e.t0, e.t1, turned != back)}; }

inline Path placed(const Path& p, const Move& m) { Frame f; f.x = m.x; f.y = m.y; f.z = m.z; f.o = m.o; return movedWire(p, f, m.k); }

}  // namespace fin

inline std::vector<StepWire> readWiresFast(const std::string& text, const ReadOptions& O = {}, std::vector<StepWire>* points = nullptr) {
  using namespace fin; if (text.size() > 2000000000) throw FastError("input", "a STEP file of more than 2 GB"); File F; F.x = text; std::vector<StepWire> out;
  try { Parser(F).run(); Builder B(F, O); std::unique_ptr<Places> P; try { P = std::make_unique<Places>(F, O.placed, B); } catch (const Bad& e) { throw FastError("input", "STEP: the assembly cannot be followed: " + e.m); }
    struct Of { int id, item; std::string name; bool dot = false; }; std::vector<Of> l; auto take = [&](int id, int item, const std::string& name, bool dot = false) { if (l.size() >= O.mostSolids) throw FastError("budget", "STEP: more curves than allowed"); l.push_back({id, item, name, dot}); };
    for (const auto& en : F.ents) { for (sv t : {sv("GEOMETRIC_CURVE_SET"), sv("GEOMETRIC_SET")}) if (const Rec* s = F.rec(en.first, t)) { const Par q = F.arg(*s, 1); if (q.t == 'l') for (int i = q.a; i < q.b; ++i) if (F.p[(size_t)i].t == 'r') { const int id = F.p[(size_t)i].a; const bool dot = points && F.rec(id, "CARTESIAN_POINT"); if (dot || isCurve(F, id)) take(id, en.first, std::string(F.text(F.arg(*s, 0))), dot); } } if (P->repsOf.count(en.first) && isCurve(F, en.first)) take(en.first, en.first, ""); }
    for (const Of& x : l) { StepWire R; R.id = x.id; R.name = x.name; B.U = P->ofItem(x.item); R.unitInMetres = B.U.metres; R.unit = B.U.name; try { if (x.dot) R.p = B.point(x.id); else { R.w = wireOf(B, x.id); if (!(wireLength(R.w) > 0)) bad("a curve of no length"); } R.ok = true; } catch (const Bad& e) { R.why = e.m; R.w = {}; } catch (const FastError& e) { R.why = e.what(); R.w = {}; }
      std::vector<std::pair<int, Move>> at; if (O.placed && R.ok) { auto ri = P->repsOf.find(x.item); if (ri != P->repsOf.end()) for (int rp : ri->second) if (P->up.count(P->root(rp))) { P->walk(rp, Move(), 0, O.mostSolids - out.size() + 1, at); break; } }
      std::vector<StepWire>& to = x.dot ? *points : out; if (at.empty()) { to.push_back(std::move(R)); continue; } for (const auto& a : at) { StepWire Q = R; if (x.dot) Q.p = a.second.at(R.p); else Q.w = placed(R.w, a.second); const Units u = P->of(a.first); if (u.metres > 0) { Q.unitInMetres = u.metres; Q.unit = u.name; } to.push_back(std::move(Q)); } }
  } catch (const Bad& e) { throw FastError("input", "STEP: " + e.m); }
  return out; }

}  // namespace fb
