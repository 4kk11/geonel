// geonel_app.cpp - the fast engine for the CAD in a browser (app/README.md): any number of solids, sheets and curves stay in the module under
// numbers given by the caller; nothing is ever changed, every operation makes new ones. app/kernel.js is the only one that calls this.
//
//   geonel_run(op, out, d, n)    an operation; what it makes gets the numbers out, out + 1, ... The numbers in d: see run() below
//   geonel_open(out, p, n)       the solids, the open sheets and the curves of a STEP file, in millimetres
//   geonel_mesh(id)              triangles and edges: geonel_data
//   geonel_write(d, n)           the things of these numbers as one STEP file, read back before it is given out: geonel_data(8)
//   geonel_export(d, n)          the same as an STL or an OBJ file.   geonel_import(out, what, text, n)   such a file read: one mesh
//   geonel_font(p, n)            the bytes of a font file, for the next question alone (p stays the caller's; 0, 0: none)
//   geonel_drop(id)              forgets one
// Each answers 1 or 0; geonel_json: what is told of it (0: kind and why).
#include "geonel/affine.hpp"
#include "geonel/chamfer.hpp"
#include "geonel/deform.hpp"
#include "geonel/entry.hpp"
#include "geonel/points.hpp"
#include "geonel/ballsheet.hpp"
#include "geonel/ridge.hpp"
#include "geonel/corners.hpp"
#include "geonel/feature.hpp"
#include "geonel/hole.hpp"
#include "geonel/match.hpp"
#include "geonel/mesh.hpp"
#include "geonel/multi.hpp"
#include "geonel/pull.hpp"
#include "geonel/curvature.hpp"
#include "geonel/box.hpp"
#include "geonel/gap.hpp"
#include "geonel/iso.hpp"
#include "geonel/onface.hpp"
#include "geonel/silhouette.hpp"
#include "geonel/hidden.hpp"
#include "geonel/moments.hpp"
#include "geonel/offset.hpp"
#include "geonel/push.hpp"
#include "geonel/connect.hpp"
#include "geonel/vary.hpp"
#include "geonel/swallow.hpp"
#include "geonel/fillet_fit.hpp"
#include "geonel/fillet_net.hpp"
#include "geonel/fillet_vary.hpp"
#include "geonel/extend.hpp"
#include "geonel/place.hpp"
#include "geonel/step_open.hpp"
#include "geonel/between.hpp"
#include "geonel/blendedge.hpp"
#include "geonel/cap.hpp"
#include "geonel/cloth.hpp"
#include "geonel/coons.hpp"
#include "geonel/extrude.hpp"
#include "geonel/sections.hpp"
#include "geonel/trim.hpp"
#include "geonel/divide.hpp"
#include "geonel/untrim.hpp"
#include "geonel/upto.hpp"
#include "geonel/local.hpp"
#include "geonel/mend.hpp"
#include "geonel/refit.hpp"
#include "geonel/wire_edit.hpp"
#include "geonel/array.hpp"
#include "geonel/wirecut.hpp"
#include "geonel/refit_trim.hpp"
#include "geonel/polygon.hpp"
#include "geonel/polymesh.hpp"
#include "geonel/sew.hpp"
#include "geonel/region.hpp"
#include "geonel/prim.hpp"
#include "geonel/rework.hpp"
#include "geonel/skin.hpp"
#include "geonel/sweep.hpp"
#include "geonel/wire.hpp"
#include "geonel/slab.hpp"
#include "geonel/border.hpp"
#include "geonel/boss.hpp"
#include "geonel/devloft.hpp"
#include "geonel/taper.hpp"
#include "geonel/unroll.hpp"
#include "geonel/uvmap.hpp"
#include "geonel/wire_blend.hpp"
#include "geonel/wire_cells.hpp"
#include "geonel/wire_conic.hpp"
#include "geonel/wire_laid.hpp"
#include "geonel/bulge.hpp"
#include "geonel/shadow.hpp"
#include "geonel/wire_cross.hpp"
#include "geonel/wire_draw.hpp"
#include "geonel/wire_extend.hpp"
#include "geonel/wire_fillet.hpp"
#include "geonel/wire_offset.hpp"
#include "geonel/wire_measure.hpp"
#include "geonel/flat.hpp"
#include "geonel/text.hpp"
#include <chrono>
#include "../export.hpp"
#include <functional>
#include <map>
#include <set>
using namespace geonel;

namespace {
// where a face comes from: geonel_app_names.hpp
struct From { int shape = 0, face = 0; std::vector<int> off; bool operator==(const From& q) const { return shape == q.shape && face == q.face && off == q.off; } };  // off: the things whose making moved it along its normals, in order
typedef std::vector<From> Names;
struct NameList {  // of every face; what is only moved shares them with what it was: nothing is copied before something is written
  std::shared_ptr<std::vector<Names>> p; size_t size() const { return p ? p->size() : 0; } const Names& operator[](size_t i) const { return (*p)[i]; } std::vector<Names>& own() { if (!p) p = std::make_shared<std::vector<Names>>(); else if (p.use_count() > 1) p = std::make_shared<std::vector<Names>>(*p); return *p; } Names& operator[](size_t i) { return own()[i]; } void resize(size_t n) { if (size() != n) own().resize(n); } void push_back(Names l) { own().push_back(std::move(l)); } NameList& operator=(std::initializer_list<Names> l) { p = std::make_shared<std::vector<Names>>(l); return *this; } };
struct Marks : std::vector<int> { NameList names; Marks() {} Marks(std::vector<int> t) : std::vector<int>(std::move(t)) {} };  // the tag of every face, and its names (none: it is new, and is named by what it belongs to)
struct Item { Solid s; Marks tag; bool sheet = false, wire = false; Path w; bool dot = false; P3 p; bool poly = false; PolyMesh m;
  double volume = 0; std::shared_ptr<const Solid> of; Frame by; double k = 1; };  // volume: of a solid. of: only moved, by and k times as large, from this one: it is drawn with the triangles of that one
// a solid or a sheet s, a curve w, a point p, a mesh m. tag of every face: 0 plain, 1 where something was cut, 2 a rounding
std::map<int, Item> g_items; std::string g_json, g_text;
std::vector<float> g_p, g_n, g_l, g_v, g_f; std::vector<unsigned> g_t, g_tf, g_le; std::vector<unsigned char> g_o;

double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
std::string str(const std::string& s) { std::string o = "\""; for (unsigned char c : s) { if (c == '"' || c == '\\') { o += '\\'; o += (char)c; } else if (c < 32) o += ' '; else o += (char)c; } return o + "\""; }
std::string num(double v) { if (!std::isfinite(v)) return "null"; char b[40]; std::snprintf(b, sizeof b, "%.12g", v); return b; }
std::function<void(std::string&)> g_spoil;  // for app/test.mjs: the file is spoilt before it is read back
int no(const std::string& kind, const std::string& why) { g_json = "{\"ok\": false, \"kind\": " + str(kind) + ", \"why\": " + str(why) + "}"; return 0; }
template <class F> int guarded(F f) { try { return f(); } catch (const Error& e) { return no(e.kind, e.what()); } catch (const std::bad_alloc&) { return no("memory", "out of memory"); } catch (const std::exception& e) { return no("internal", e.what()); } }

// What was worked out before is kept, face by face, for as long as the page is open: an operation leaves most of a large part as it was. A face counts as the same where it is made of the same numbers
// (surface, border), whatever thing it belongs to. g_measured: its volume (volume.hpp keeps it itself). drawn: its triangles - the same loop as meshSolid of mesh.hpp, to the last bit
// (app/test.mjs asks both), only that the coarseness goes in steps, so that a part that grows a little does not count as another
fvol::Memo g_measured; struct FaceDrawn { FaceMesh m; int wrong = 0; }; std::unordered_map<fvol::Key, std::shared_ptr<const FaceDrawn>, fvol::Memo::Of> g_drawn; size_t g_drawnSize = 0, g_drawnNew = 0;
double sagOf(const Solid& S) { Box b = fvol::edgeBox(S); for (const Face& f : S.f) if (f.rings.empty()) { const Box q = surfBox(f.s); b.add(q.lo); b.add(q.hi); } const double s = 4e-4 * b.size(); return s > 0 ? std::exp2(std::floor(2 * std::log2(s) + 0.5) / 2) : s; }
SolidMesh drawn(const Solid& S) {
  if (g_measured.seen.size() > 200000) g_measured.seen.clear(); if (g_drawnSize > 1500000) { g_drawn.clear(); g_drawnSize = 0; } g_drawnNew = 0; SolidMesh M; if (S.f.empty()) return M; const double sag = sagOf(S), turn = MeshOptions().turn; const size_t nf = S.f.size(), ne = S.e.size();
  std::vector<Samples> E; std::vector<fvol::Key> ek; auto edgeKey = [&](size_t e) { const Edge& x = S.e[e]; fvol::Hash h; h.curve(x.c); h.num(x.t0); h.num(x.t1); h.word(x.v0 == x.v1); h.p3s(E[e].p); return h.key(); }; for (size_t e = 0; e < ne; ++e) { E.push_back(fmesh::sampleEdge(S, S.e[e], sag, turn)); M.e.push_back(E.back().p); ek.push_back(edgeKey(e)); }
  std::vector<int> w(nf); auto face = [&](size_t f, double fine, double t) { const Face& F = S.f[f]; fvol::Hash h; h.surf(F.s); h.word(F.flip); h.num(fine); h.num(t); h.num(S.tol > 0 ? std::exp2(std::ceil(std::log2(S.tol))) : 0); for (const Ring& r : F.rings) { h.word(r.h.size()); if (r.pole >= 0) h.p3(S.v[(size_t)r.pole].p); for (const Half& x : r.h) { h.word(x.rev); h.word(ek[(size_t)x.e].a); h.word(ek[(size_t)x.e].b); } }
    const fvol::Key k = h.key(); const auto it = g_drawn.find(k); if (it != g_drawn.end()) { w[f] = it->second->wrong; return it->second->m; } FaceDrawn d; MeshOptions o; o.turn = t; try { d.m = fmesh::meshFace(S, (int)f, E, fine, o); } catch (const std::exception& e) { d.m = FaceMesh(); d.m.why = e.what(); } w[f] = d.wrong = fmesh::wrong(d.m, S, f, E); g_drawnSize += d.m.tri.size() / 3 + 20; ++g_drawnNew; FaceMesh m = d.m; g_drawn[k] = std::make_shared<const FaceDrawn>(std::move(d)); return m; };
  int all = 0; for (size_t f = 0; f < nf; ++f) { M.f.push_back(face(f, sag, turn)); all += w[f]; } if (!all) return M;
  std::vector<std::vector<int>> of(ne); for (size_t f = 0; f < nf; ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) if (of[(size_t)h.e].empty() || of[(size_t)h.e].back() != (int)f) of[(size_t)h.e].push_back((int)f);
  std::vector<double> fs(nf, sag), ft(nf, turn), es(ne, sag); SolidMesh best = M; int least = all; for (int round = 0; round < 5 && all; ++round) { std::vector<char> again(nf, 0); std::vector<int> worse; for (size_t f = 0; f < nf; ++f) if (w[f]) worse.push_back((int)f);
    for (int f : worse) { again[(size_t)f] = 1; fs[(size_t)f] *= 0.2; ft[(size_t)f] *= 0.7; for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) { const size_t e = (size_t)h.e; if (es[e] <= fs[(size_t)f]) continue; es[e] = fs[(size_t)f]; Samples x = fmesh::sampleEdge(S, S.e[e], es[e], ft[(size_t)f]); if (x.t.size() <= E[e].t.size()) continue; E[e] = std::move(x); M.e[e] = E[e].p; ek[e] = edgeKey(e); for (int g : of[e]) again[(size_t)g] = 1; } }
    all = 0; for (size_t f = 0; f < nf; ++f) { if (again[f]) M.f[f] = face(f, fs[f], ft[f]); all += w[f]; } if (all < least) { least = all; best = M; } }
  return best; }

Frame after(const Frame& f, double k, const Frame& g) { Frame r; auto d = [&](const P3& p) { return f.x * p.x + f.y * p.y + f.z * p.z; }; r.o = f.at(g.o.x * k, g.o.y * k, g.o.z * k); r.x = d(g.x); r.y = d(g.y); r.z = d(g.z); return r; }  // g, then f and k times as large
void movedFrom(Item& r, const Item& a, const Frame& f, double k) { r.of = a.of ? a.of : std::make_shared<const Solid>(a.s); r.by = after(f, k, a.of ? a.by : Frame()); r.k = k * (a.of ? a.k : 1); }
SolidMesh lookOf(const Item& q) { if (!q.of) return drawn(q.s); SolidMesh M = drawn(*q.of); const Frame& f = q.by; for (FaceMesh& m : M.f) { for (P3& p : m.p) p = f.at(p.x * q.k, p.y * q.k, p.z * q.k); for (P3& n : m.n) n = f.x * n.x + f.y * n.y + f.z * n.z; } for (auto& l : M.e) for (P3& p : l) p = f.at(p.x * q.k, p.y * q.k, p.z * q.k); return M; }

// The plane that is worked on (Rhino: CPlane). While there is one, a question is asked and answered on it: its numbers are of that plane, what is there is given to the operation as it lies
// there, and what comes of it is put back. So no operation knows of it, and "up" is square to the plane. Without one nothing is done.
// Going there and back rounds. What the operation only hands on (a surface, a curve, a corner, to the last bit) therefore gets the very numbers it had before (Was). And what asks for no place, no way
// and no height (asIs) is not taken there at all
bool g_on = false, g_leans = false; Frame g_plane; std::map<int, Item> g_here;
Frame backOf(const Frame& f) { Frame r; r.o = {-dot(f.o, f.x), -dot(f.o, f.y), -dot(f.o, f.z)}; r.x = {f.x.x, f.y.x, f.z.x}; r.y = {f.x.y, f.y.y, f.z.y}; r.z = {f.x.z, f.y.z, f.z.z}; return r; }
const Item& here(int id, const Item& q) { const auto h = g_here.find(id); if (h != g_here.end()) return h->second; const Frame b = backOf(g_plane); Item r = q; if (q.poly) r.m = moved(q.m, b); else if (q.dot) r.p = b.at(q.p.x, q.p.y, q.p.z); else if (q.wire) r.w = movedWire(q.w, b); else { r.s = moved(q.s, b); movedFrom(r, q, b, 1); } return g_here[id] = std::move(r); }

bool asIs(int op) { switch (op) { case 5: case 6: case 8: case 9: case 31: case 32: case 33: case 34: case 36: case 37: case 121: case 128: case 134: case 135: case 136: case 138: case 139: case 185: case 192: case 193: case 194: return true; default: return false; } }
struct Bits { std::string s; Bits& operator()(const void* p, size_t n) { s.append((const char*)p, n); return *this; } Bits& operator()(double x) { return (*this)(&x, sizeof x); } Bits& operator()(const P3& p) { return (*this)(p.x)(p.y)(p.z); }
  Bits& operator()(const Frame& f) { return (*this)(f.o)(f.x)(f.y)(f.z); } Bits& operator()(const Knots& k) { (*this)((double)k.deg)((double)k.t.size()); for (double x : k.t) (*this)(x); return *this; } };
std::string bitsOf(const Surf& s) { Bits b; b((double)s.kind)(s.f)(s.r)(s.r2)(s.ku)(s.kv)((double)(s.closedU + 2 * s.closedV))((double)s.w.size()); for (const P3& p : s.cp) b(p); for (double x : s.w) b(x); return b.s; }
std::string bitsOf(const Curve& c) { Bits b; b((double)c.kind)(c.f)(c.r)(c.r2)(c.k)((double)c.w.size())((double)c.pts.size()); for (const P3& p : c.cp) b(p); for (double x : c.w) b(x); for (const P3& p : c.pts) b(p); b.s += bitsOf(c.sa) + bitsOf(c.sb); return b.s; }
std::string bitsOf(const P3& p) { return Bits()(p).s; }
struct Was {  // as it lies on the plane -> as it was in the room
  std::map<std::string, const Surf*> s; std::map<std::string, const Curve*> c; std::map<std::string, P3> p;
  Was() { for (const auto& h : g_here) { const auto o = g_items.find(h.first); if (o == g_items.end()) continue; const Item &a = h.second, &b = o->second; if (a.dot) p[bitsOf(a.p)] = b.p; else if (a.poly) { for (size_t i = 0; i < a.m.v.size() && i < b.m.v.size(); ++i) p[bitsOf(a.m.v[i])] = b.m.v[i]; } else if (a.wire) { for (size_t i = 0; i < a.w.size() && i < b.w.size(); ++i) { c[bitsOf(a.w[i].c)] = &b.w[i].c; } }
      else if (a.s.f.size() == b.s.f.size() && a.s.e.size() == b.s.e.size() && a.s.v.size() == b.s.v.size()) { for (size_t i = 0; i < a.s.f.size(); ++i) s[bitsOf(a.s.f[i].s)] = &b.s.f[i].s; for (size_t i = 0; i < a.s.v.size(); ++i) p[bitsOf(a.s.v[i].p)] = b.s.v[i].p; for (size_t i = 0; i < a.s.e.size(); ++i) { const Curve &x = a.s.e[i].c, &y = b.s.e[i].c; c[bitsOf(x)] = &y; if (x.kind == Curve::Chain) { s[bitsOf(x.sa)] = &y.sa; s[bitsOf(x.sb)] = &y.sb; } } } } }
  bool of(const Surf& x, Surf& y) const { const auto i = s.find(bitsOf(x)); if (i != s.end()) y = *i->second; return i != s.end(); }
  void of(const Curve& x, Curve& y) const { const auto i = c.find(bitsOf(x)); if (i != c.end()) { y = *i->second; return; } if (x.kind == Curve::Chain) { of(x.sa, y.sa); of(x.sb, y.sb); } }
  void of(const P3& x, P3& y) const { const auto i = p.find(bitsOf(x)); if (i != p.end()) y = i->second; } };
Solid backInRoom(const Solid& x) { Solid y = moved(x, g_plane); const Was w; for (size_t i = 0; i < x.f.size(); ++i) w.of(x.f[i].s, y.f[i].s); for (size_t i = 0; i < x.v.size(); ++i) w.of(x.v[i].p, y.v[i].p); for (size_t i = 0; i < x.e.size(); ++i) w.of(x.e[i].c, y.e[i].c); return y; }
Path backInRoom(const Path& x) { Path y = movedWire(x, g_plane); const Was w; for (size_t i = 0; i < x.size() && i < y.size(); ++i) w.of(x[i].c, y[i].c); return y; }
PolyMesh backInRoom(const PolyMesh& x) { PolyMesh y = moved(x, g_plane); const Was w; for (size_t i = 0; i < x.v.size(); ++i) w.of(x.v[i], y.v[i]); return y; }
P3 backInRoom(const P3& x) { P3 y = g_plane.at(x.x, x.y, x.z); Was().of(x, y); return y; }

struct In {  // the numbers of a question, one after the other
  const double* d; int n, i = 0;
  double get() { if (i >= n) throw Error("input", "too few numbers"); const double v = d[i++]; if (!std::isfinite(v)) throw Error("input", "a number is missing"); return v; }
  int count(int most = 100000) { const double v = get(); if (!(v >= 0 && v <= most) || v != std::floor(v)) throw Error("input", "a count is out of range"); return (int)v; }
  double size() { const double v = get(); if (!(v > 0)) throw Error("input", "a size has to be positive"); return v; }
  P3 point() { P3 p; p.x = get(); p.y = get(); p.z = get(); return p; }
  Frame frame() { const P3 o = point(), z = point(), x = point(); if (!(norm(z) > 1e-12)) throw Error("input", "a direction is missing"); return frameZ(o, z, x); }
  const Item& any() { const auto q = g_items.find((int)get()); if (q == g_items.end()) throw Error("input", "no such solid"); return g_on ? here(q->first, q->second) : q->second; }  // meshes too: who asks so has to look at poly
  const Item& item() { const Item& q = any(); if (q.poly) throw Error("poly", "this cannot be done with a mesh"); return q; }
  const PolyMesh& poly() { const Item& q = any(); if (!q.poly) throw Error("nopoly", "a mesh is expected"); return q.m; }
  const Item& body() { const Item& q = item(); if (q.wire) throw Error("wire", "a solid or a sheet is expected, this is a curve"); if (q.dot) throw Error("dot", "a solid or a sheet is expected, this is a point"); return q; }
  const P3& dot() { const Item& q = item(); if (!q.dot) throw Error("input", "a point is expected"); return q.p; }
  const Path& wire() { const Item& q = item(); if (!q.wire) throw Error("solid", "a curve is expected"); return q.w; }
  const Item& solid() { const Item& q = body(); if (q.sheet) throw Error("sheet", "a closed solid is expected, this is an open sheet"); return q; }
};

#include "geonel_app_names.hpp"
bool open(const Solid& S) { std::vector<int> u(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++u[(size_t)h.e]; for (int k : u) if (k == 1) return true; return false; }
Box seen(const Item& q) { Box b; if (q.dot) { b.add(q.p); return b; } if (q.poly) return boxOf(q.m); try { return q.wire ? exactBox(q.w) : exactBox(q.s); } catch (const Error&) {} if (q.wire) return wireBox(q.w); for (const FaceMesh& f : lookOf(q).f) for (const P3& p : f.p) b.add(p); return b; }

std::string boxText(const Box& b) { return "[" + num(b.lo.x) + "," + num(b.lo.y) + "," + num(b.lo.z) + "," + num(b.hi.x) + "," + num(b.hi.y) + "," + num(b.hi.z) + "]"; }

std::vector<int> g_made;
void keep(int id, Solid s, Marks tag = {}, const Item* from = nullptr, const Frame& by = Frame(), double k = 1) {  // from: it is that one, only moved
  if (g_on) s = backInRoom(s);
  Item q; q.sheet = open(s); q.tag = std::move(tag); nameRest(q.tag, s.f.size(), id); if (from) { movedFrom(q, *from, by, k); if (g_on) movedFrom(q, Item(q), g_plane, 1); } if (!q.sheet) { const double v = q.volume = from ? from->volume * k * k * k : volume(s); if (!(v > 0)) throw Error("check", "the volume of the result is not told"); }
  s.unit = "millimetre"; s.unitInMetres = 0.001; q.s = std::move(s); g_items[id] = std::move(q); g_made.push_back(id); }

void keepPoly(int id, PolyMesh m) { if (m.f.empty()) throw Error("empty", "a mesh without a face"); if (g_on) m = backInRoom(m); Item q; q.poly = true; q.m = std::move(m); g_items[id] = std::move(q); g_made.push_back(id); }
// the wall of a pipe that comes down to less than nine tenths of what was asked for: how thick it is where it is thinnest, how far along the rail (null: all along) and where (in numbers of the plane that is worked on, as all that is told)
std::string wallText(const ManyReport& q, double wall) { if (!(q.wall < THIN * wall)) return ""; const P3 p = q.thin; return ", \"wall\": {\"thin\": " + num(q.wall) + ", \"asked\": " + num(wall) + ", \"along\": " + (q.along < 0 ? "null" : num(q.along)) + ", \"at\": [" + num(p.x) + "," + num(p.y) + "," + num(p.z) + "]}"; }
void keepDot(int id, const P3& p) { Item q; q.dot = true; q.p = g_on ? backInRoom(p) : p; g_items[id] = std::move(q); g_made.push_back(id); }
// (a line where two surfaces meet comes off a solid as a chain of points: made a curve here, once for all, or every command that takes its control points would have to think of it)
void keepWire(int id, Path w) { if (w.empty() || !(wireLength(w) > 0)) throw Error("input", "a curve of no length"); if (std::any_of(w.begin(), w.end(), [](const Strand& s) { return s.c.kind == Curve::Chain; })) try { w = fwx::plain(w, 1e-7 * wireBox(w).size()); } catch (const Error&) {} if (g_on) w = backInRoom(w); Item q; q.wire = true; q.w = std::move(w); g_items[id] = std::move(q); g_made.push_back(id); }
// degree and control points of what is one B-spline: a curve [degree, points], a face [degree, degree, points, points]; else nothing
std::string net(const Item& q) { auto n = [](int x) { return std::to_string(x); }; if (q.wire && q.w.size() == 1 && q.w[0].c.kind == Curve::BSpline) { const Knots& k = q.w[0].c.k; return "[" + n(k.deg) + "," + n(k.count()) + "]"; } if (!q.wire && !q.dot && !q.poly && q.s.f.size() == 1 && q.s.f[0].s.kind == Surf::BSpline) { const Surf& s = q.s.f[0].s; return "[" + n(s.ku.deg) + "," + n(s.kv.deg) + "," + n(s.ku.count()) + "," + n(s.kv.count()) + "]"; } return "null"; }
std::string made(int id) { const Item& q = g_items[id]; if (q.poly) { const PolyLook l = lookedAt(q.m); size_t four = 0; for (const auto& f : q.m.f) four += f[3] >= 0; return "{\"id\": " + std::to_string(id) + ", \"poly\": true, \"faces\": " + std::to_string(q.m.f.size()) + ", \"quads\": " + std::to_string(four) + ", \"corners\": " + std::to_string(q.m.v.size()) + ", \"sheet\": false, \"wire\": false, \"dot\": false, \"closed\": " + (l.closed ? "true" : "false") + ", \"free\": " + std::to_string(l.free) + ", \"length\": 0, \"volume\": " + num(l.closed ? l.volume : 0) + ", \"net\": null}"; } return "{\"id\": " + std::to_string(id) + ", \"faces\": " + std::to_string(q.s.f.size()) + ", \"sheet\": " + (q.sheet ? "true" : "false") + ", \"wire\": " + (q.wire ? "true" : "false") + ", \"dot\": " + (q.dot ? "true" : "false") + ", \"closed\": " + (q.wire && wireClosed(q.w) ? "true" : "false") + ", \"length\": " + num(q.wire ? wireLength(q.w) : 0) + ", \"volume\": " + num(q.volume) + ", \"net\": " + net(q) + "}"; }

// 0 corners, 1 a curve pulled by points, 3 a curve through them: closed, how many, the points. 2 a circle: frame, radius, how far round
// 4 an ellipse: frame, two radii. 5 a helix: frame, radii below and above, height, turns. 6 one that is there: its number. 7 a polygon: frame, sides, radius
Path path(In& in) {
  const int kind = in.count(7); if (kind == 4) { const Frame f = in.frame(); const double a = in.size(); return ellipsePath(f, a, in.size()); } if (kind == 5) { const Frame f = in.frame(); const double a = in.get(), b = in.get(), h = in.get(); return helixPath(f, a, b, h, in.get()); } if (kind == 6) return in.wire(); if (kind == 7) { const Frame f = in.frame(); const int n = in.count(200); return polygonPath(f, n, in.size()); } if (kind == 2) { const Frame f = in.frame(); const double r = in.size(), a = in.size(); return {strandOf(circleCurve(f, r), 0, std::min(a, TWO_PI))}; }
  const bool closed = in.count(1) != 0; const int n = in.count(2000); std::vector<P3> p; for (int i = 0; i < n; ++i) { const P3 q = in.point(); if (p.empty() || dist(p.back(), q) > 1e-9) p.push_back(q); }
  if (closed && p.size() > 1 && dist(p.back(), p[0]) < 1e-9) p.pop_back(); if ((int)p.size() < (closed ? 3 : 2)) throw Error("input", "a curve of too few points");
  if (kind == 3) return interpPath(p, closed); Path r = kind == 0 ? linePath(p, closed) : splinePath(p, std::min(3, (int)p.size() - 1), closed); if (r.empty()) throw Error("input", "a curve of too few points"); return r; }
// the sections of a sweep along one rail (its middle on the rail), and from one rail to the other
Path section(int kind, const Frame& f, double r) {
  switch (kind) {
    case 0: return circlePath(f, r);
    case 1: return outlinePath(f, {{-r, -r}, {r, -r}, {r, r}, {-r, r}});
    case 2: return outlinePath(f, {{-r, -0.4 * r}, {r, -0.4 * r}, {r, 0.4 * r}, {-r, 0.4 * r}}, {0, 1, 0, 1});
    default: return outlinePath(f, {{-r, -r}, {r, -r}, {r, -0.4 * r}, {-0.4 * r, -0.4 * r}, {-0.4 * r, r}, {-r, r}}); } }
Path between(int kind, const Frame& f, double w, double h) {
  switch (kind) {
    case 0: return outlinePath(f, {{0, 0}, {w, 0}}, {0, std::min(0.95, 2 * h / w)});
    case 1: return outlinePath(f, {{0, 0}, {w, 0}, {w, h}, {0, h}});
    default: { const double b = std::min(1.0, h / w); return outlinePath(f, {{0, 0}, {w, 0}}, {b, b}); } } }
void ends(const Path& rail, const Solid& S, std::vector<int>& t) {  // the two caps are where the sweep is cut off
  t.assign(S.f.size(), 0); for (const bool last : {false, true}) { const P3 p = last ? fsweep::last(rail.back()) : fsweep::first(rail[0]), w = fsweep::way(last ? rail.back() : rail[0], last); for (size_t f = 0; f < S.f.size(); ++f) if (S.f[f].s.kind == Surf::Plane && std::fabs(dot(unit(S.f[f].s.f.z), unit(w))) > 1 - 1e-9 && std::fabs(dot(S.f[f].s.f.z, p - S.f[f].s.f.o)) < 1e-6 * boxOf(S).size()) t[f] = 1; } }

Solid pyramid(const Frame& f, int n, double r, double top, double h) { Frame g = f; const double w = PI / n; g.x = f.x * std::cos(w) + f.y * std::sin(w); g.y = f.y * std::cos(w) - f.x * std::sin(w); return makePyramid(g, n, r, top, h); }  // (a side towards x, not a corner)

// square to the plane a curve lies in, upwards; a straight one: up
P3 normalOf(const Path& p) { std::vector<P3> l; for (const Strand& s : p) for (int i = 0; i < 24; ++i) { const double k = i / 24.0; l.push_back(s.c.eval(s.rev ? s.t1 - k * (s.t1 - s.t0) : s.t0 + k * (s.t1 - s.t0))); } l.push_back(fsweep::last(p.back())); P3 n; for (size_t i = 0; i + 1 < l.size(); ++i) n = n + cross(l[i] - l[0], l[i + 1] - l[0]); const double z = wireBox(p).size(); if (norm(n) < 1e-9 * z * z) return {0, 0, 1}; n = unit(n); return n.z < -1e-9 || (std::fabs(n.z) <= 1e-9 && n.x + 1e-3 * n.y < 0) ? n * -1 : n; }
// the two flat ends of what is not turned all the way round are its last faces
std::vector<int> turnedEnds(const Solid& S, const RevolveReport& q) { std::vector<int> t(S.f.size(), 0); if (!q.closed && !q.sheet) for (size_t i = t.size() - 2; i < t.size(); ++i) t[i] = 1; return t; }
// how far off its plane something flat may be: 0.001 mm as in Rhino, where the thing is large enough for that
double nearly(double size) { return std::max(1e-6 * size, std::min(1e-3, 1e-4 * size)); }
CapOptions capAt(const std::vector<Path>& l) { Box b; for (const Path& p : l) { const Box q = wireBox(p); b.add(q.lo); b.add(q.hi); } CapOptions o; o.tol = nearly(b.size()); return o; }
// what cuts a sheet or the skin of a solid: sheets and solids as they are; a curve as a wall through it, square to its plane (a straight one: upright). One that lies in no plane is pulled on to a sheet of one face; on several faces it has to lie already
std::vector<Solid> cutters(const std::vector<const Item*>& by, const Item& what, Drawn& drawn) {
  std::vector<Solid> r; const Box b = seen(what); for (const Item* q : by) { if (q == &what) continue; if (q->dot) throw Error("dot", "a point cuts nothing"); if (!q->wire) { r.push_back(q->s); continue; } P3 n{0, 0, 1}; bool line = true; const P3 a = fsweep::first(q->w[0]), w = fsweep::way(q->w[0], false); for (const Strand& s : q->w) for (int i = 0; i <= 8; ++i) line = line && norm(cross(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 8) - a, w)) <= 1e-9 * wireBox(q->w).size(); if (!line) { const fsweep::Plane pl = fsweep::planeOf(fsweep::Clean{q->w}); if (pl.is) n = pl.n; else if (what.s.f.size() == 1) { for (Path& p : pullWire(q->w, what.s, 0)) drawn.w.push_back(std::move(p)); drawn.off = 1e-6 * b.size(); continue; } else { double far = 0; for (const Strand& s : q->w) for (int i = 0; i <= 12; ++i) far = std::max(far, farFrom(what.s, s.c.eval(s.t0 + (s.t1 - s.t0) * i / 12))); if (far <= nearly(b.size())) { drawn.w.push_back(q->w); drawn.off = std::max(drawn.off, 1.1 * far); continue; } } } r.push_back(wallThrough(q->w, n, b)); } return r; }
// a curve, or an edge of a solid: number, which edge (-1: a curve)
Path curveOf(In& in) { const Item& a = in.item(); const double e = in.get(); if (e < 0) { if (!a.wire) throw Error("solid", "a curve is expected"); return a.w; } if (a.wire || a.dot || e >= (double)a.s.e.size()) throw Error("input", "no such edge"); return {strandOf(a.s.e[(size_t)e])}; }
void placed(int id, const Item& a, const Frame& m, double k) { if (a.poly) return keepPoly(id, moved(a.m, m, k)); if (a.dot) return keepDot(id, m.at(a.p.x * k, a.p.y * k, a.p.z * k)); if (a.wire) return keepWire(id, movedWire(a.w, m, k)); keep(id, moved(a.s, m, k), a.tag, &a, m, k); }
ManyOptions many() { ManyOptions o; o.bo.merge = 1; return o; }

#include "geonel_app_curves.hpp"
#include "geonel_app_nurbs.hpp"
#include "geonel_app_onsurf.hpp"
#include "geonel_app_wire_edit.hpp"
#include "geonel_app_sheets.hpp"
#include "geonel_app_flat.hpp"
#include "geonel_app_text.hpp"
#include "geonel_app_pack.hpp"

int run(int op, int out, In in) {
  g_made.clear(); const double t0 = now(); std::string more; int next = out;
  switch (op) {
    case 1: {  // a simple solid: kind, frame, sizes
      const int kind = in.count(9); const Frame f = in.frame(); const double a = in.size();
      if (kind == 1) { const double b = in.size(), c = in.size(); keep(next++, makeBox(f, a, b, c)); }
      else if (kind == 2) keep(next++, makeCylinder(f, a, in.size()));
      else if (kind == 3) { const double b = in.get(), h = in.size(); if (b < 0) throw Error("input", "a radius is negative"); keep(next++, makeCone(f, a, b, h)); }
      else if (kind == 4) keep(next++, makeSphere(f, a));
      else if (kind == 5) { const double r = in.size(); if (!(r < a)) throw Error("input", "the ring runs through its own axis"); keep(next++, makeTorus(f, a, r)); }
      else if (kind == 6) { const double r = in.size(), h = in.size(); keep(next++, makeTube(f, a, r, h)); }
      else if (kind == 7) { const double top = in.get(), h = in.size(); const int n = in.count(64); if (top < 0) throw Error("input", "a radius is negative"); keep(next++, pyramid(f, n, a, top, h)); }
      else if (kind == 8) { const double b = in.size(); keep(next++, planeSheet(f, a, b)); }
      else throw Error("input", "no such solid"); break; }
    case 2: {  // a curve moved along another: caps are cuts (0, 1), rail, section
      const bool c = in.count(1) != 0; const Path rail = path(in), sec = path(in); Solid S = sweep1(rail, sec, {}, nullptr, 0); std::vector<int> t; if (c) ends(rail, S, t); keep(next++, std::move(S), t); break; }
    case 3: {  // a section of ours along a rail: kind, size, twist, upright (0, 1), rail
      const int kind = in.count(3); const double r = in.size(); SweepOptions o; o.twist = in.get(); if (in.count(1)) o.up = {0, 0, 1}; const Path rail = path(in); const P3 p = fsweep::first(rail[0]), w = fsweep::way(rail[0], false);
      const bool closed = dist(p, fsweep::last(rail.back())) < 1e-9; const bool corners = closed && rail[0].c.kind == Curve::Line; const P3 at = corners ? (p + fsweep::last(rail[0])) * 0.5 : p;
      Solid S = sweep1(rail, section(kind, frameZ(at, w, {0, 0, 1}), r), o, nullptr, corners ? -1 : 0); std::vector<int> t; if (!closed) ends(rail, S, t); keep(next++, std::move(S), t); break; }
    case 4: {  // a section of ours between two rails: kind, height, keep the height (0, 1), rails
      const int kind = in.count(2); const double h = in.size(); SweepOptions o; o.keepHeight = in.count(1) != 0; const Path a = path(in), b = path(in); const P3 p = fsweep::first(a[0]), q = fsweep::first(b[0]), g = fsweep::way(a[0], false) + fsweep::way(b[0], false); const double w = dist(p, q); if (!(w > 1e-9)) throw Error("rails", "the rails start at one point");
      Frame f; f.o = p; f.x = (q - p) * (1 / w); f.z = g - f.x * dot(g, f.x); if (!(norm(f.z) > 1e-6)) throw Error("rails", "no direction leads the section"); f.z = unit(f.z); f.y = cross(f.z, f.x); if (f.y.z < 0) { f.y = f.y * -1; f.z = f.z * -1; }
      Solid S = sweep2(a, b, between(kind, f, w, h), o); std::vector<int> t; ends(a, S, t); keep(next++, std::move(S), t); break; }
    case 5: {  // a Boolean: 0 union, 1 intersection, 2 difference; how many a, their numbers, how many b, their numbers
      const int o = in.count(2); std::vector<const Item*> A, B; for (int i = in.count(); i > 0; --i) A.push_back(&in.solid()); for (int i = in.count(); i > 0; --i) B.push_back(&in.solid()); if (A.empty() || (o == 2 && B.empty()) || A.size() + B.size() < 2) throw Error("input", "two solids are expected"); int touching = 0; std::vector<std::pair<Solid, Marks>> R;
      if (o == 2) { std::vector<Solid> T; double was = 0, is = 0; for (const Item* q : B) T.push_back(q->s); for (const Item* a : A) { was += volume(a->s); Many m = subtractMany(a->s, T, many()); for (Solid& s : m.s) is += volume(s); for (Solid& s : m.s) for (Solid& x : asSolids(s)) { auto t = tags(x, {a}, B); R.push_back({std::move(x), t}); } } if (std::fabs(was - is) <= 1e-10 * was) throw Error("miss", "nothing is taken off"); }
      else { std::vector<Solid> T; A.insert(A.end(), B.begin(), B.end()); for (const Item* q : A) T.push_back(q->s); Many m = o == 0 ? uniteMany(T, many()) : commonMany(T, many()); touching = m.touching; for (Solid& s : m.s) for (Solid& x : asSolids(s)) { auto t = tags(x, A); R.push_back({std::move(x), t}); } }  // (what lies apart is a solid each, also where the boxes meet)
      if (R.empty()) throw Error("empty", "nothing is left"); for (auto& r : R) keep(next++, std::move(r.first), r.second); more = ", \"touching\": " + std::to_string(touching); break; }
    case 6: {  // cut into parts: how many solids, their numbers, how many tools (solids or sheets), their numbers
      std::vector<Item> P; for (int i = in.count(); i > 0; --i) P.push_back(in.solid()); const size_t before = P.size(); for (int i = in.count(); i > 0; --i) { const Item& t = in.body(); std::vector<Item> Q;
        for (const Item& a : P) { if (t.sheet) { Options o; o.merge = 1; for (SplitPart& p : split(a.s, t.s, o)) { Item q; q.tag = tags(p.s, {&a}, {&t}); q.s = std::move(p.s); Q.push_back(std::move(q)); } }
          else { const Many in1 = cutMany(a.s, {t.s}, many()); if (in1.s.empty()) { Q.push_back(a); continue; } const Many out1 = subtractMany(a.s, {t.s}, many()); for (const Many* m : {&in1, &out1}) for (const Solid& s : m->s) for (Solid& x : asSolids(s)) { Item q; q.tag = tags(x, {&a}, {&t}); q.s = std::move(x); Q.push_back(std::move(q)); } } } P = std::move(Q); }
      if (P.size() <= before) throw Error("miss", "nothing is cut through"); for (Item& q : P) keep(next++, std::move(q.s), q.tag); break; }
    case 7: {  // moved: number, the origin goes to, x, y, z go to, scale
      const Item& a = in.any(); Frame f; f.o = in.point(); f.x = in.point(); f.y = in.point(); f.z = in.point(); const double k = in.size(); if (std::fabs(dot(cross(f.x, f.y), f.z) - 1) > 1e-9 || std::fabs(norm(f.x) - 1) > 1e-9 || std::fabs(norm(f.y) - 1) > 1e-9) throw Error("input", "this move is not rigid"); if (a.poly) { keepPoly(next++, moved(a.m, f, k)); break; } if (a.wire) { keepWire(next++, movedWire(a.w, f, k)); break; } if (a.dot) { keepDot(next++, f.at(a.p.x * k, a.p.y * k, a.p.z * k)); break; } keep(next++, moved(a.s, f, k), a.tag, &a, f, k); break; }
    case 8: {  // edges rounded: number, how many, edge and radius of each
      const Item& a = in.solid(); std::vector<FilletPick> P; for (int i = in.count(); i > 0; --i) { FilletPick p; p.edge = in.count(); p.r = in.size(); if (p.edge >= (int)a.s.e.size()) throw Error("input", "no such edge"); P.push_back(p); } if (P.empty()) throw Error("input", "no edge is chosen"); FilletReport q; std::vector<int> over; Solid R;
      try { R = filletOver(a.s, P, {}, &q, &over); } catch (const Error& e) { bool alike = true; for (const FilletPick& p : P) alike = alike && p.r == P[0].r; if (e.kind != "corner" || alike) throw; NetReport w; R = filletUnlike(a.s, P, &w); q = FilletReport(); q.edges = (int)w.along.size(); q.blend.assign(R.f.size(), 0); for (size_t f = a.s.f.size(); f < R.f.size(); ++f) q.blend[f] = 1; }  // (three radii in a corner)
      Marks t = tags(R, {&a}); for (size_t f = 0; f < t.size(); ++f) if (f < q.blend.size() && q.blend[f]) t[f] = 2;
      std::vector<Solid> L = asSolids(R); if (L.size() == 1) keep(next++, std::move(R), t); else { Item w; w.s = std::move(R); w.tag = t; for (Solid& s : L) { auto u = tags(s, {&w}); keep(next++, std::move(s), u); } } more = ", \"rounded\": " + std::to_string(q.edges) + ", \"over\": " + std::to_string(over.size()) + ", \"lines\": " + std::to_string(q.cutEdges.size()) + ", \"ridges\": " + std::to_string(q.ridges) + ", \"choices\": " + std::to_string(q.choiceAt.size()); if (!q.choiceAt.empty()) { const auto E = filletEdges(a.s); more += ", \"orders\": ["; for (size_t i = 0; i < q.choiceOrder.size(); ++i) { more += i ? ", \"" : "\""; for (int e : q.choiceOrder[i]) more += E[(size_t)e].kind > 0 ? '+' : '-'; more += "\""; } more += "]"; } break; }
    case 9: {  // faces that go on in one another become one: number, planes only (0, 1), how many faces, their numbers (0: all)
      const Item& a = in.solid(); const bool planes = in.count(1) != 0; std::vector<char> only(a.s.f.size(), 0); const int n = in.count(); for (int i = 0; i < n; ++i) { const int f = in.count(); if (f >= (int)only.size()) throw Error("input", "no such face"); only[(size_t)f] = 1; } Solid s = a.s; std::vector<int> kept; const int less = mergeFaces(s, s.tol, planes, n ? &only : nullptr, &kept); if (!less) throw Error("miss", "no two faces go on in one another"); auto t = tags(s, {&a}); keep(next++, std::move(s), t); more = ", \"fewer\": " + std::to_string(less); break; }
    case 11: {  // a section where it stands along a rail: twist, upright (0, 1), rail, section
      SweepOptions o; o.twist = in.get(); if (in.count(1)) o.up = {0, 0, 1}; const Path rail = path(in), sec = path(in); Solid S = sweep1(rail, sec, o); std::vector<int> t; if (!wireClosed(rail)) ends(rail, S, t); keep(next++, std::move(S), t); break; }
    case 12: {  // a section from one rail to the other: keep the height (0, 1), rails, section
      SweepOptions o; o.keepHeight = in.count(1) != 0; const Path a = path(in), b = path(in), sec = path(in); Solid S = sweep2(a, b, sec, o); std::vector<int> t; ends(a, S, t); keep(next++, std::move(S), t); break; }
    case 14: {  // a wall straight up from lo to hi over a curve: closed first (0, 1), lo, hi, the curve
      const bool shut = in.count(1) != 0; const double lo = in.get(), hi = in.get(); Path p = path(in); if (shut) p = closeWire(p); const Box b = wireBox(p); Frame m; m.o = {0, 0, lo - b.lo.z}; keep(next++, sweep1(linePath({{0, 0, lo}, {0, 0, hi + b.hi.z - b.lo.z}}), movedWire(p, m), {}, nullptr, 0)); break; }
    case 15: {  // a curve moved square to its plane: how far, the curve
      const double h = in.get(); const Path p = path(in); if (!(std::fabs(h) > 0)) throw Error("input", "a height is missing"); const P3 a = fsweep::first(p[0]); keep(next++, sweep1(linePath({a, a + normalOf(p) * h}), p, {}, nullptr, 0)); break; }
    case 30: keepWire(next++, path(in)); break;  // a curve
    case 31: {  // curves whose ends meet become one: how many, their numbers
      std::vector<Path> l; double size = 0; for (int i = in.count(); i > 0; --i) { l.push_back(in.wire()); size = std::max(size, wireBox(l.back()).size()); } const std::vector<Path> r = joinWires(l, 1e-6 * size); if (r.size() >= l.size()) throw Error("apart", "no ends meet"); for (const Path& p : r) keepWire(next++, p); break; }
    case 32: { const Item& a = in.body(); const Solid s = a.s; std::vector<int> e; for (int i = in.count(); i > 0; --i) e.push_back(in.count()); for (const Path& p : edgeWires(s, e)) keepWire(next++, p); break; }  // edges: number, how many, which
    case 33: { const Solid s = in.body().s; for (const Path& p : borderWires(s, in.count())) keepWire(next++, p); break; }  // round a face: number, which
    case 34: { const Solid s = in.body().s; for (const Path& p : rimWires(s)) keepWire(next++, p); break; }  // the open edges
    case 35: { const Path p = in.wire(); keepWire(next++, filletAll(p, in.size())); break; }  // corners rounded: number, radius
    case 36: { const Path p = in.wire(); if (p.size() < 2) throw Error("miss", "it is one piece already"); for (const Strand& s : p) keepWire(next++, {s}); break; }  // piece by piece
    case 37: { const Path p = in.wire(); if (wireClosed(p)) throw Error("miss", "it is closed already"); keepWire(next++, closeWire(p)); break; }
    case 20: {  // told of one: number
      const Item& a = in.any(); const Box b = seen(a); if (a.poly) { const PolyLook l = lookedAt(a.m); more = ", \"poly\": true, \"volume\": " + num(l.closed ? l.volume : 0) + ", \"area\": " + num(l.area) + ", \"sheet\": false, \"wire\": false, \"length\": 0, \"sound\": " + (l.closed && l.volume > 0 && !l.thin ? "true" : "false") + ", \"fault\": " + str(l.closed ? l.volume > 0 ? l.thin ? std::to_string(l.thin) + " faces have no width" : "" : "it is inside out" : std::to_string(l.free) + " free sides, " + std::to_string(l.crowded) + " with more than two faces, " + std::to_string(l.turned) + " where the faces run against one another") + ", \"rim\": " + std::to_string(l.free) + ", \"box\": [" + num(b.lo.x) + "," + num(b.lo.y) + "," + num(b.lo.z) + "," + num(b.hi.x) + "," + num(b.hi.y) + "," + num(b.hi.z) + "]"; break; } if (a.wire || a.dot) { more = ", \"volume\": 0, \"area\": 0, \"sheet\": false, \"wire\": " + std::string(a.wire ? "true" : "false") + ", \"length\": " + num(wireLength(a.w)) + ", \"sound\": true, \"fault\": \"\", \"rim\": 0, \"box\": [" + num(b.lo.x) + "," + num(b.lo.y) + "," + num(b.lo.z) + "," + num(b.hi.x) + "," + num(b.hi.y) + "," + num(b.hi.z) + "]"; break; } std::string why; const bool ok = !a.sheet && check(a.s, &why); size_t rim = 0; { std::vector<int> u(a.s.e.size(), 0); for (const Face& f : a.s.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++u[(size_t)h.e]; for (int k : u) rim += k == 1; }
      more = ", \"volume\": " + num(a.sheet ? 0 : volume(a.s)) + ", \"area\": " + num(area(a.s)) + ", \"sheet\": " + (a.sheet ? "true" : "false") + ", \"sound\": " + (ok ? "true" : "false") + ", \"fault\": " + str(why) + ", \"rim\": " + std::to_string(rim) + ", \"box\": [" + num(b.lo.x) + "," + num(b.lo.y) + "," + num(b.lo.z) + "," + num(b.hi.x) + "," + num(b.hi.y) + "," + num(b.hi.z) + "]"; break; }
    case 21: {  // its edges: number -> kind (1 convex, -1 concave, 0 smooth, 2 a seam, 3 changes), length, angle in radians
      const Item& a = in.solid(); std::string s; for (const EdgeInfo& e : filletEdges(a.s)) s += (s.empty() ? "[" : ",[") + std::to_string(e.kind) + "," + num(e.length) + "," + num(e.angle) + "]"; more = ", \"edges\": [" + s + "]"; break; }
    case 23: {  // a rounding was refused: the radii that would do, each solved with (geonel/fillet_fit.hpp): how many seconds at most, then as 8 -> the edge, what was asked, what does
      const double most = std::min(std::max(in.get(), 0.0), 5.0); const Item& a = in.solid(); std::vector<FilletPick> P; for (int i = in.count(); i > 0; --i) { FilletPick p; p.edge = in.count(); p.r = in.size(); if (p.edge >= (int)a.s.e.size()) throw Error("input", "no such edge"); P.push_back(p); } if (P.empty()) throw Error("input", "no edge is chosen");
      const FilletFits w = filletFits(a.s, P, {}, most); std::string s; for (const FilletFit& x : w.each) s += (s.empty() ? "[" : ",[") + std::to_string(x.edge) + "," + num(x.asked) + "," + num(x.radius) + "]"; more = ", \"fits\": [" + s + "], \"together\": " + (w.together ? "true" : "false") + ", \"late\": " + (w.late ? "true" : "false"); break; }
    case 22: {  // what two have in common: numbers
      const Item &a = in.solid(), &b = in.solid(); const Many m = commonMany({a.s, b.s}, many()); double v = 0; for (const Solid& s : m.s) v += volume(s); more = ", \"volume\": " + num(v); break; }
    // ---- 線: 100 - 119
    case 100: case 101: case 102: case 103: case 104: case 105: case 106: case 107: case 108: case 109: case 110: case 111: case 112: case 113: case 114: case 115: case 116: case 117: case 118: case 119: runCurves(op, in, next, more); break;
    case 260: case 261: case 262: case 263: case 264: case 265: case 266: case 267: case 268: case 269: case 270: case 271: case 272: case 273: case 274: case 275: case 276: case 277: case 278: case 279: case 280: case 281: case 282: case 283: case 284: case 285: case 286: runCurves(op, in, next, more); break;

    // ---- 開いた面: 120 - 139
    case 120: {  // flat faces inside curves: how many, their numbers
      std::vector<Path> l; for (int i = in.count(); i > 0; --i) l.push_back(in.wire()); for (Solid& s : planarSheets(l, capAt(l))) keep(next++, std::move(s)); break; }
    case 121: {  // the flat openings of a sheet closed: number
      const Item& a = in.body(); if (!a.sheet) throw Error("miss", "it is closed already"); CapOptions o; o.tol = nearly(fcap::sizeOf(a.s)); CapReport q; Solid s = capHoles(a.s, o, &q); auto t = tags(s, {&a}); for (size_t f = a.s.f.size(); f < t.size(); ++f) t[f] = 0; keep(next++, std::move(s), t); more = ", \"caps\": " + std::to_string(q.caps) + ", \"left\": " + std::to_string(q.left); break; }
    case 122: {  // the plane nearest to points: how many, their numbers
      std::vector<P3> l; for (int i = in.count(); i > 0; --i) { const Item& q = in.item(); if (!q.dot) throw Error("solid", "a point is expected"); l.push_back(q.p); } keep(next++, planeThrough(l)); break; }
    case 123: {  // a plane across things: how many, their numbers, two points, a direction it holds
      Box b; for (int i = in.count(); i > 0; --i) { const Box q = seen(in.any()); b.add(q.lo); b.add(q.hi); } const P3 p = in.point(), q = in.point(); keep(next++, planeAcross(b, p, q, in.point())); break; }

    case 124: {  // curves straight up from their plane, those inside others are holes: how far, both ways (0, 1), lids (0, 1), how many, their numbers
      const double h = in.get(); const bool both = in.count(1) != 0; ExtrudeOptions o; o.lids = in.count(1) != 0; std::vector<Path> l; for (int i = in.count(); i > 0; --i) l.push_back(in.wire()); if (l.empty()) throw Error("input", "no curve is given"); if (!(std::fabs(h) > 0)) throw Error("input", "a height is missing"); o.tol = capAt(l).tol; const Path* flat = &l[0]; for (const Path& p : l) if (wireClosed(p)) { flat = &p; break; } const P3 n = normalOf(*flat) * h, a = both ? n * -1 : P3{}; if (both) for (Path& p : l) { Frame m; m.o = a; p = movedWire(p, m); }
      for (Solid& s : extrudeCurves(l, linePath({a, n}), o)) keep(next++, std::move(s)); break; }
    case 125: {  // curves along a path, not turned: lids, how many, their numbers, the path
      ExtrudeOptions o; o.lids = in.count(1) != 0; std::vector<Path> l; for (int i = in.count(); i > 0; --i) l.push_back(in.wire()); if (l.empty()) throw Error("input", "no curve is given"); o.tol = capAt(l).tol; const Path r = path(in); for (Solid& s : extrudeCurves(l, r, o)) keep(next++, std::move(s)); break; }
    case 126: {  // curves to a point: lids, how many, their numbers, the point
      ExtrudeOptions o; o.lids = in.count(1) != 0; std::vector<Path> l; for (int i = in.count(); i > 0; --i) l.push_back(in.wire()); if (l.empty()) throw Error("input", "no curve is given"); o.tol = capAt(l).tol; for (Solid& s : extrudeCurvesTo(l, in.point(), o)) keep(next++, std::move(s)); break; }
    case 127: {  // a face moved: number, which face, lids, how: 0 straight (the way, both ways 0 or 1), 1 along a path, 2 to a point
      const Item& a = in.body(); const int f = in.count(); if (f >= (int)a.s.f.size()) throw Error("input", "no such face"); Solid s = a.s; s.f = {a.s.f[(size_t)f]}; ftidy::compact(s); ExtrudeOptions o; o.lids = in.count(1) != 0; const int how = in.count(2);
      if (how == 0) { const P3 w = in.point(); const bool both = in.count(1) != 0; if (!(norm(w) > 0)) throw Error("input", "a distance is missing"); if (both) s = fextrude::shifted(s, w * -1); keep(next++, extrudeSheet(s, linePath({{0, 0, 0}, both ? w * 2 : w}), o)); } else if (how == 1) keep(next++, extrudeSheet(s, path(in), o)); else keep(next++, extrudeSheetTo(s, in.point(), o)); break; }
    case 129: {  // a pipe with a hole in it: the radii outside and inside, the rail
      const double r = in.size(), q = in.size(); if (!(q < r)) throw Error("input", "the hole is wider than the pipe"); const Path rail = path(in); const Frame f = frameZ(fsweep::first(rail[0]), fsweep::way(rail[0], false)); for (Solid& s : sectionSolids({circlePath(f, r), circlePath(f, q)}, [&](const Path& c) { return sweep1(rail, c, {}, nullptr, 0); })) { std::vector<int> t; if (!wireClosed(rail)) ends(rail, s, t); keep(next++, std::move(s), t); } break; }
    case 130: {  // things cut into parts by things: how many, their numbers, how many cutters, their numbers. A solid is cut as a skin: its parts are open. For curves, if there are any: see wireHow
      std::vector<const Item*> A, B; for (int i = in.count(); i > 0; --i) A.push_back(&in.item()); for (int i = in.count(); i > 0; --i) B.push_back(&in.item()); struct Part { Solid s; Marks t; }; std::vector<Part> R; const WireHow how = wireHow(in); size_t cut = 0, whole = 0; std::vector<Path> W; for (const Item* a : A) { if (a->dot) throw Error("dot", "a point is not cut"); if (a->wire) { const Path w = plainWire(a->w); const std::vector<double> u = wirePlaces(w, wireCuts(w, a, B, how)); std::vector<Path> l = splitWire(w, u); ++(u.empty() ? whole : cut); W.insert(W.end(), l.begin(), l.end()); continue; } Drawn dr; const auto C = cutters(B, *a, dr); for (Solid& s : splitSheet(a->s, C, {}, dr)) { auto t = tags(s, {a}); R.push_back({std::move(s), t}); } } if (whole && !cut && R.empty()) throw Error("miss", "nothing cuts the curves"); for (Part& p : R) keep(next++, std::move(p.s), p.t); for (Path& w : W) keepWire(next++, std::move(w)); break; }
    case 131: {  // a part of a thing taken away: how many cutters, their numbers, the thing, a point of that part. For curves: see wireHow
      std::vector<const Item*> B; for (int i = in.count(); i > 0; --i) B.push_back(&in.item()); const Item& a = in.item(); if (a.dot) throw Error("dot", "a point is not cut"); const P3 p = in.point(); if (a.wire) { const WireHow how = wireHow(in); const Path w = plainWire(a.w); for (Path& q : trimWire(w, wireCuts(w, &a, B, how), {wireFoot(w, p)})) keepWire(next++, std::move(q)); break; } Drawn dr; const auto C = cutters(B, a, dr); if (C.empty() && dr.w.empty()) throw Error("miss", "a thing does not cut itself"); struct Part { Solid s; Marks t; }; std::vector<Part> R; for (Solid& s : trimSheet(a.s, C, p, {}, dr)) { auto t = tags(s, {&a}); R.push_back({std::move(s), t}); } for (Part& q : R) keep(next++, std::move(q.s), q.t); break; }
    case 132: {  // a face divided: number, which face, the normal where it was pressed, the curve (moved along that normal on to a flat face, pulled on to a bent one)
      const Item& a = in.body(); const int f = in.count(); const P3 n = in.point(); const Path w = path(in); if (!(norm(n) > 0)) throw Error("input", "a direction is missing"); if (f >= (int)a.s.f.size()) throw Error("input", "no such face"); Solid s; if (a.s.f[(size_t)f].s.kind == Surf::Plane) s = splitFace(a.s, f, {wallThrough(w, n, seen(a))}); else s = splitFace(a.s, f, Drawn{pullWire(w, a.s, f), 1e-6 * seen(a).size()}); auto t = tags(s, {&a}); keep(next++, std::move(s), t); break; }
    case 133: {  // flat faces of one plane: 0 together, 1 what they share, 2 the first without the others; how many, their numbers, how many others, their numbers
      const int o = in.count(2); std::vector<Solid> A, B; for (int i = in.count(); i > 0; --i) A.push_back(in.body().s); for (int i = in.count(); i > 0; --i) B.push_back(in.body().s); for (Solid& s : planarBoolean(A, B, o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference)) keep(next++, std::move(s)); break; }
    case 134: {  // curves whose ends meet, sheets whose edges meet: how many, their numbers. Each kind with its own
      std::vector<Path> w; std::vector<const Item*> s; double size = 0; for (int i = in.count(); i > 0; --i) { const Item& q = in.item(); if (q.dot) throw Error("dot", "a point is joined to nothing"); if (q.wire) { w.push_back(q.w); size = std::max(size, wireBox(q.w).size()); } else s.push_back(&q); }
      std::vector<Path> r = w.empty() ? w : joinWires(w, 1e-6 * size); std::vector<Solid> f; SewReport rep; if (!s.empty()) { std::vector<Solid> l; Box b; for (const Item* q : s) { l.push_back(q->s); const Box x = fvol::edgeBox(q->s); b.add(x.lo); b.add(x.hi); } SewOptions o; o.tol = 2 * nearly(b.size()); f = joinSheets(l, o, &rep); } if (r.size() >= w.size() && !rep.joined) throw Error("apart", "no ends and no edges meet");
      std::vector<std::vector<int>> t; for (const Solid& q : f) t.push_back(tags(q, s)); for (const Path& p : r) keepWire(next++, p); for (size_t i = 0; i < f.size(); ++i) keep(next++, std::move(f[i]), t[i]); more = ", \"joined\": " + std::to_string(rep.joined) + ", \"left\": " + std::to_string(rep.left); break; }
    case 135: {  // piece by piece, face by face: number
      const Item& a = in.item(); if (a.dot) throw Error("miss", "it is one piece already"); if (a.wire) { const Path p = a.w; if (p.size() < 2) throw Error("miss", "it is one piece already"); for (const Strand& s : p) keepWire(next++, {s}); break; } const Item b = a; std::vector<Solid> l = explodeSheet(b.s); for (size_t f = 0; f < l.size(); ++f) keep(next++, std::move(l[f]), oneOf(b.tag, f)); break; }
    case 136: {  // faces: number, how (0 they go, 1 they come off, 2 copies of them), how many, which. First what stays, then the faces
      const Item a = in.body(); const int how = in.count(2); std::vector<int> l; for (int i = in.count(); i > 0; --i) l.push_back(in.count()); for (int f : l) if (f >= (int)a.s.f.size()) throw Error("input", "no such face"); if (how < 2) { for (Solid& s : deleteFaces(a.s, l)) { auto t = tags(s, {&a}); keep(next++, std::move(s), t); } } if (how) for (int f : l) keep(next++, faceSheet(a.s, f), oneOf(a.tag, (size_t)f)); if (g_made.empty()) throw Error("empty", "nothing is left"); break; }
    case 137: {  // a sheet: number, 0 turned over, 1 without its trims, 2 without its holes, 3 without its border, 4 free forms cut to what is used, 5 closely, 6 edges that go on in one another, 7 a corner in an edge (which, a point on it),
      // 8 along the lines of a surface (which face, a point there, 1 along u, 2 along v, 3 both, apart 0 or 1)
      const Item a = in.body(); const int how = in.count(13);
      if (how == 13) { const int what = in.count(3); const bool keepAll = in.count(1) != 0; std::vector<int> l; for (int i = in.count(); i > 0; --i) l.push_back(in.count()); if (l.empty()) throw Error("input", "no face is chosen"); for (int f : l) if (f >= (int)a.s.f.size()) throw Error("input", "no such face"); std::vector<P3> at; for (int f : l) { UV q; P3 p; const Solid one = faceSheet(a.s, f); if (!faceDomain(one, 0).inside(q, p)) p = ftidy::along(one.e.at(0), 0.47); at.push_back(p); }
        // (one after the other: a face is found again by a place on it)
        std::vector<Solid> all{a.s}; for (const P3& p : at) { int w = -1, f = -1; double best = 1e300; for (size_t i = 0; i < all.size(); ++i) for (int g = 0; g < (int)all[i].f.size(); ++g) { const double d = farFrom(faceSheet(all[i], g), p); if (d < best) { best = d; w = (int)i; f = g; } } if (w < 0) continue; std::vector<Solid> r = what == 1 ? untrimAllIn(all[(size_t)w], f, keepAll) : what == 2 ? untrimHolesIn(all[(size_t)w], f, keepAll) : untrimBorderIn(all[(size_t)w], f, keepAll); all.erase(all.begin() + w); for (Solid& x : r) all.push_back(std::move(x)); } for (Solid& x : all) { auto t = tags(x, {&a}); keep(next++, std::move(x), t); } break; }
      // 13 the trims of some faces of it: what (1 all, 2 its holes, 3 its border), what was joined there: 0 goes, 1 stays, how many, which
      // 9 edges back on to their surfaces, 10 free edges shorter than a length out (0: of its own choice), 11 a run of free edges replaced (how many, which, 0 by a line, 1 by the edges beside it, 2 by a curve;
      // whether what goes is kept as a curve; the curve), 12 the faces that are not sound come off
      if (how == 12) { const std::vector<int> l = badFaces(a.s); if (l.empty()) throw Error("sound", "every face is sound"); if (l.size() < a.s.f.size()) for (Solid& s : deleteFaces(a.s, l)) { auto t = tags(s, {&a}); keep(next++, std::move(s), t); } for (int f : l) keep(next++, faceSheet(a.s, f), oneOf(a.tag, (size_t)f)); break; }
      if (how == 11) { std::vector<int> e; for (int i = in.count(); i > 0; --i) e.push_back(in.count()); const int by = in.count(2); const bool stay = in.count(1) != 0; const Path w = by == 2 ? path(in) : Path{}; Path old; Solid s = replaceEdge(a.s, e, by == 0 ? Refill::Line : by == 1 ? Refill::Extend : Refill::Curve, w, &old); keep(next++, std::move(s), a.tag); if (stay) keepWire(next++, old); break; }
      if (how == 8) { const int f = in.count(); if (f >= (int)a.s.f.size()) throw Error("input", "no such face"); const P3 p = in.point(); const int dirs = in.count(3); const bool apart = in.count(1) != 0; Drawn d; d.off = 1e-9 * seen(a).size(); for (int k = 0; k < 2; ++k) if (dirs & (1 << k)) d.w.push_back(isoLine(a.s, f, p, k)); if (d.w.empty()) throw Error("input", "no direction");
      if (!apart) { Solid s = splitFace(a.s, f, d); auto t = tags(s, {&a}); keep(next++, std::move(s), t); break; } for (Solid& s : splitSheet(a.s, {}, {}, d)) { auto t = tags(s, {&a}); keep(next++, std::move(s), t); } break; }
      Solid s; if (how == 0) s = flipped(a.s); else if (how == 1) s = untrimAll(a.s); else if (how == 2) s = untrimHoles(a.s); else if (how == 3) s = untrimBorder(a.s); else if (how < 6) { s = a.s; const int n = shrinkFaces(s, how == 4 ? 0.02 : 0); if (!n) throw Error("miss", "no surface is larger than its face"); more = ", \"shrunk\": " + std::to_string(n); } else if (how == 6) s = mergeEdges(a.s); else if (how == 9 || how == 10) { MendReport q; if (how == 9) s = rebuildEdges(a.s, {}, &q); else { const double l = in.size(); s = dropMicroEdges(a.s, l, &q); } more = ", \"mended\": " + std::to_string(q.moved) + ", \"left\": " + std::to_string(q.left); } else { const int e = in.count(); s = splitEdge(a.s, e, in.point()); } keep(next++, std::move(s), a.tag); break; }
    case 138: {  // edges: number, 0 the ring of each away, 1 what goes on in them joined to them, 2 let go; how many, which
      const Item a = in.body(); const int how = in.count(2); std::vector<int> l; for (int i = in.count(); i > 0; --i) l.push_back(in.count()); if (l.empty()) throw Error("input", "no edge is chosen"); for (int e : l) if (e >= (int)a.s.e.size()) throw Error("input", "no such edge"); if (how == 2) { for (Solid& s : unjoinEdges(a.s, l)) { auto t = tags(s, {&a}); keep(next++, std::move(s), t); } break; }
      // (one after the other: the edges are found again by a point on them)
      std::vector<P3> at; for (int e : l) at.push_back(ftidy::along(a.s.e[(size_t)e], 0.47)); std::vector<Solid> beside; Solid s = a.s; int done = 0; for (const P3& p : at) { int e = -1; double best = 1e300; for (size_t i = 0; i < s.e.size(); ++i) { double d; closestOnCurve(s.e[i].c, s.e[i].t0, s.e[i].t1, p, &d); if (d < best) { best = d; e = (int)i; } } if (best > 1e-6 * fcap::sizeOf(a.s)) continue; if (how == 0) { std::vector<Solid> r = untrimRingIn(s, e, false); s = std::move(r[0]); for (size_t i = 1; i < r.size(); ++i) beside.push_back(std::move(r[i])); ++done; } else try { s = mergeEdges(s, e); ++done; } catch (const Error& x) { if (x.kind != "miss") throw; } } if (!done) throw Error("miss", "nothing goes on in these edges"); { auto t = tags(s, {&a}); keep(next++, std::move(s), t); } for (Solid& x : beside) { auto t = tags(x, {&a}); keep(next++, std::move(x), t); } break; }
    case 139: {  // two free edges joined whatever their distance: number and edge, twice
      const Item a = in.body(); const int e = in.count(); const bool one = g_items.count((int)in.d[in.i]) && &g_items[(int)in.d[in.i]] == &g_items[(int)in.d[0]]; const Item b = in.body(); const int f = in.count(); SewReport q; Solid s = one ? joinEdges(a.s, e, f, &q) : joinEdges(beside(a.s, b.s), e, (int)a.s.e.size() + f, &q); { const double l = std::min(edgeBox(a.s.e[(size_t)e]).size(), edgeBox(b.s.e[(size_t)f]).size()); if (q.gap > l) return no("aside", "the edges are " + num(q.gap) + " from one another, and only " + num(l) + " long: they do not lie side by side"); } auto t = tags(s, {&a, &b}); keep(next++, std::move(s), t); more = ", \"gap\": " + num(q.gap); break; }  // (nearer than they are long: joined, as in Rhino, and closed with RebuildEdges. Until then no file can hold a gap of more than a hundredth of the size, and saving says so)
    case 128: {  // the rooms that sheets and solids enclose, each a solid: how many, their numbers
      std::vector<Solid> l; std::vector<const Item*> from; for (int i = in.count(); i > 0; --i) { const Item& q = in.body(); l.push_back(q.s); from.push_back(&q); } RegionReport q; std::vector<Solid> r = regionsOf(l, {}, &q); std::vector<std::vector<int>> t; for (const Solid& s : r) t.push_back(tags(s, from)); for (size_t i = 0; i < r.size(); ++i) keep(next++, std::move(r[i]), t[i]); more = ", \"voids\": " + std::to_string(q.voids); break; }
    case 220: {  // a curve made anew: 0 lines and arcs where it is some (number, tol), 1 by arcs, 2 by lines (tol, angle, least and most length, 1: tangent), 3 by splines (tol, degree, corners smoothed up to this angle, no more points than, 0: any),
      // 4 its bending evened (tol, what stays at the ends), 5 corners of a polyline away (tol), 6 beginning elsewhere (a point), 7 running as another does (its number), 8 with a radius (r). tol 0: of its own choice
      const int how = in.count(8); const Path w = plainWire(in.wire()); RefitReport q; Path r; if (how == 6) { double d; const double u = wireFoot(w, in.point(), &d); r = seamMoved(w, u); } else if (how == 7) { if (sameWay(w, plainWire(in.wire()))) throw Error("miss", "it runs that way"); r = fsweep::backwards(w); } else if (how == 8) r = radiusSet(w, in.size());
      else { RefitOptions o; o.tol = in.get(); if (o.tol < 0) throw Error("input", "a tolerance below 0"); if (how == 0) r = simplified(w, o.tol, &q); else if (how <= 2) { o.angle = in.get(); o.least = in.get(); o.most = in.get(); o.tangent = in.count(1) != 0; r = how == 1 ? asArcs(w, o, &q) : asLines(w, o, &q); } else if (how == 3) { o.deg = in.count(11); o.angle = in.get(); o.points = in.count(3000); r = fitted(w, o, &q); } else if (how == 4) r = faired(w, o.tol, in.count(2), &q); else r = reducePolyline(w, o.tol, &q); more = ", \"off\": " + num(q.off) + ", \"before\": " + std::to_string(q.before) + ", \"after\": " + std::to_string(q.after); }
      keepWire(next++, std::move(r)); break; }
    case 221: case 222: runWireEdit(op, in, next, more); break;  // a curve taken by its points
    case 223: case 224: case 225: case 226: case 227: case 228: case 229: case 230: runTools(op, in, next, more); break;
    // ---- 曲線を通る面と NURBS: 140 - 159
    case 140: case 141: case 142: case 143: case 144: case 145: case 146: case 147: case 148: case 149: case 150: case 151: case 152: case 153: case 154: case 155: case 156: case 157: case 158: case 159: runNurbs(op, in, next, more); break;

    // ---- 面の上の線と測る: 160 - 179
    case 160: case 161: case 162: case 163: case 164: case 165: case 166: case 167: case 168: case 169: case 170: case 171: case 172: case 173: case 174: case 175: case 176: case 177: case 178: case 179: case 200: case 201: case 202: case 203: case 204: case 205: case 206: runOnSurf(op, in, next, more); break;

    // ---- 文字: 287
    case 287: runText(op, in, next, more); break;
    case 288: {  // a drawing of solids and sheets, flat, first the lines one sees, then the hidden ones: 0 seen along a direction, 1 front, top and right side in the third angle, 2 in the first; the hidden lines too, the smooth edges too, the direction (to the eye), where its lower left corner comes (x and y), how many things, their numbers
      const int kind = in.count(2); HiddenOptions o; o.hidden = in.count(1) != 0; o.tangent = in.count(1) != 0; o.first = kind == 2; const P3 d = in.point(); const double x = in.get(), y = in.get(); std::vector<const Solid*> l; for (const Item* a : several(in)) { if (a->wire || a->dot) throw Error("wire", "a solid or a sheet is expected"); l.push_back(&a->s); }
      std::vector<Drawing> v; if (kind) for (Drawing& q : threeViews(l, o)) v.push_back(std::move(q)); else v.push_back(hiddenLines(l, d, {}, o)); Box b; double bits = 0, tol = 0; size_t n[2] = {0, 0}, joined = 0; for (const Drawing& q : v) { bits += q.bits; joined += q.joined.size(); tol = std::max(tol, q.tol); n[0] += q.seen.size(); n[1] += q.hidden.size(); for (const auto* w : {&q.seen, &q.hidden}) for (const Path& p : *w) for (const Strand& s : p) { const Box c = curveBox(s.c, s.t0, s.t1); b.add(c.lo); b.add(c.hi); } }
      Made R; Frame to; to.o = {x - b.lo.x, y - b.lo.y, 0}; for (int k = 0; k < 2; ++k) for (Drawing& q : v) for (Path& p : k ? q.hidden : q.seen) R.w.push_back(movedWire(p, to)); std::string at; for (const Drawing& q : v) for (const Untold& u : q.untold) { const P3 p = wireAt(u.w, 0.5 * (double)u.w.size()) + to.o; at += (at.empty() ? "" : ",") + num(p.x) + "," + num(p.y) + "," + num(u.length); }
      more = ", \"seen\": " + std::to_string(n[0]) + ", \"hidden\": " + std::to_string(n[1]) + ", \"bits\": " + num(bits) + ", \"tol\": " + num(tol) + ", \"at\": [" + at + "], \"joined\": " + std::to_string(joined); R.give(next, "there is no line"); break; }

    // ---- 面を平らに広げる: 240 - 259
    case 240: case 241: case 242: case 243: case 244: case 245: case 246: case 247: case 248: case 249: case 250: case 251: case 252: case 253: case 254: case 255: case 256: case 257: case 258: case 259: runFlat(op, in, next, more); break;

    // ---- 変形と編集: 180 - 199
    case 180: {  // turned round an axis, which it may touch: a point of it, its direction, the angle, the profile
      const P3 o = in.point(), d = in.point(); const double a = in.get(); const Path p = path(in); RevolveReport q; Solid S = revolve(p, o, d, a, {}, &q); const std::vector<int> t = turnedEnds(S, q); keep(next++, std::move(S), t); break; }
    case 181: {  // turned round an axis along a rail: heights grow with the rail (0, 1), a point of the axis, its direction, the profile, the rail
      RevolveOptions w; w.scaleHeight = in.count(1) != 0; const P3 o = in.point(), d = in.point(); const Path p = path(in), rail = path(in); RevolveReport q; Solid S = railRevolve(p, rail, o, d, w, &q); const std::vector<int> t = turnedEnds(S, q); keep(next++, std::move(S), t); break; }
    case 182: { const Frame f = in.frame(); const double a = in.size(), b = in.size(); keep(next++, makeEllipsoid(f, a, b, in.size())); break; }  // an ellipsoid: frame, three radii
    case 183: { const Frame f = in.frame(); const double r = in.size(), h = in.size(); keep(next++, makeParaboloid(f, r * r / (4 * h), h, in.count(1) != 0)); break; }  // a paraboloid: frame, radius at the top, height, a lid (0, 1)
    case 184: {  // through any map that keeps straight lines straight: number, the origin goes to, x, y, z go to, all of it times
      const Item& a = in.any(); Affine m; m.o = in.point(); m.x = in.point(); m.y = in.point(); m.z = in.point(); const double k = in.size(); m.x = m.x * k; m.y = m.y * k; m.z = m.z * k; if (a.poly) { PolyMesh M = a.m; for (P3& p : M.v) p = m.at(p); if (dot(cross(m.x, m.y), m.z) < 0) M = flipped(M); keepPoly(next++, std::move(M)); break; } if (a.dot) { keepDot(next++, m.at(a.p)); break; } if (a.wire) { keepWire(next++, mapped(a.w, m)); break; } const Marks t = a.tag; keep(next++, mapped(a.s, m), t); break; }
    case 185: {  // all of it B-splines: number
      const Item& a = in.any(); if (a.poly) { MeshSolidOptions o; o.merge = false; keep(next++, nurbsSolid(solidOfMesh(a.m, o))); break; }  // (a mesh: a face for each of its own, as MeshToNURB)
      if (a.dot) throw Error("input", "a point is no curve and no surface"); if (a.wire) { Path w; for (const Strand& s : a.w) { const fin::Spline q = fsweep::splineOf(s); Curve c; c.kind = Curve::BSpline; c.k = q.k; c.cp = q.cp; c.w = q.w; w.push_back(strandOf(c, 0, 1)); } keepWire(next++, w); break; } const Marks t = a.tag; keep(next++, nurbsSolid(a.s), t); break; }
    case 186: case 187: case 188: case 189: {  // carried to places: how many things, their numbers, where they stand now: a point, x (0 0 0: the axes of the world), z; how many times as large; to be turned by; then
      // 186 along a curve: its number, an edge of it (-1: it is a curve), how it rides (0 road, 1 stair, 2 free, 3 still), z square to it (0, 1: what was up points ahead), backwards (0, 1), a point: the place nearest to it
      // 187 the same curve things and n: evenly from end to end; or a distance (0: n)      188 a face: number, face, a point, bent along with it (0, 1)        189 a face: number, face, nu, nv, by length (0, 1), those beside the face too (0, 1)
      std::vector<Item> A; for (int i = in.count(); i > 0; --i) A.push_back(in.any()); const P3 o = in.point(), x = in.point(), z = in.point(); const double k = in.size(), a = in.get(); const Frame from = norm(x) > 0 ? frameZ(o, z, x) : frameZ(o, z); std::vector<Frame> to;
      if (op <= 187) { const Path w = curveOf(in); const Ride ride = (Ride)in.count(3); const bool ahead = in.count(1) != 0, back = in.count(1) != 0; std::vector<double> s; if (op == 186) s = {nearLength(w, in.point())}; else { const int n = in.count(2000); const double d = in.get(); s = d > 0 ? stepPlaces(w, d) : evenPlaces(w, n); if (s.size() > 2000) throw Error("input", "too many"); } to = framesAlong(w, s, {0, 0, 1}, ride); for (Frame& f : to) { if (back) { f.x = f.x * -1; f.y = f.y * -1; } if (ahead) { const P3 h = f.x; f.x = f.y * -1; f.y = f.z; f.z = h; } }
        // of a row the first stays where it is, or is brought to the first place: the others follow as it stands there
        if (op == 187) { const bool bring = in.count(1) != 0; const Frame first = to[0]; Frame q = first; if (bring) q.o = from.o; for (size_t i = bring ? 0 : 1; i < to.size(); ++i) for (const Item& t : A) placed(next++, t, carried(q, to[i], k), k); break; } }
      else { const Item& S = in.body(); const int f = in.count(); if (op == 188) { const P3 p = in.point(); to = {frameOn(S.s, f, p, x)}; if (in.count(1)) {  // the things bend along with the face: turned as they would stand on it
          const double small = 1e-6 * boxOf(S.s).size(); const SpaceMap m0 = splopMap(from, S.s, f, p, k, 0); const P3 way = m0.at(from.o + from.x * (small / k)) - m0.at(from.o), h = to[0].x * std::cos(a) + to[0].y * std::sin(a); const SpaceMap m = splopMap(from, S.s, f, p, k, std::atan2(dot(h, unit(cross(to[0].z, way))), dot(h, unit(way)))); for (const Item& t : A) { if (t.dot) keepDot(next++, m.at(t.p)); else if (t.wire) keepWire(next++, deformed(t.w, m)); else { const Marks g = t.tag; Solid D = deformed(t.s, m); const bool alike = D.f.size() == g.size(); keep(next++, std::move(D), alike ? g : Marks()); } } break; } } else { const int nu = in.count(200), nv = in.count(200); const bool len = in.count(1) != 0, all = in.count(1) != 0; for (const Spot& q : gridOn(S.s, f, nu, nv, len)) if (q.on || all) to.push_back(q.f); if (to.empty()) throw Error("miss", "no place lies on the face"); if (to.size() > 2000) throw Error("input", "too many"); } }
      for (Frame f : to) { const P3 h = f.x * std::cos(a) + f.y * std::sin(a); f.y = cross(f.z, h); f.x = h; for (const Item& t : A) placed(next++, t, carried(from, f, k), k); } break; }
    case 192: {  // edges cut off flat: number, how it is told (0 from the edge, 1 by a ball, 2 by its width), flat corners (0, 1), how many, of each: edge, on the one side, on the other (0: the same), the two at its end (below 0: the same)
      const Item& a = in.solid(); ChamferOptions w; w.rail = (ChamferOptions::Rail)in.count(2); w.corners = in.count(1) != 0; std::vector<ChamferPick> P; for (int i = in.count(); i > 0; --i) { ChamferPick p; p.edge = in.count(); p.a = in.size(); p.b = std::max(0.0, in.get()); p.a1 = in.get(); p.b1 = in.get(); P.push_back(p); } ChamferReport q; Solid R = chamfer(a.s, P, w, &q); Marks t = tags(R, {&a}); for (size_t f = 0; f < t.size(); ++f) if (q.strip[f]) t[f] = 2;
      std::vector<Solid> L = asSolids(R); if (L.size() == 1) keep(next++, std::move(R), t); else { Item k; k.s = std::move(R); k.tag = t; for (Solid& s : L) { auto u = tags(s, {&k}); keep(next++, std::move(s), u); } } char d[40]; std::snprintf(d, sizeof d, "%.6g", q.cutDeep); more = ", \"cut\": " + std::to_string(q.edges) + ", \"beyond\": " + (q.beyond ? "1" : "0") + ", \"over\": " + std::to_string(q.swallowed.size()) + ", \"lines\": " + std::to_string(q.cutEdges.size()) + ", \"deep\": " + d + ", \"ridges\": " + std::to_string(q.ridges); break; }
    case 193: {  // faces moved along their normals: number, how far outwards, the solid between (0, 1), corners rounded (0, 1), to both sides (0, 1)
      const Item& a = in.body(); const double d = in.get(); const bool solid = in.count(1) != 0; OffsetOptions w; w.round = in.count(1) != 0; w.both = in.count(1) != 0; Solid R = solid ? thicken(a.s, d, w) : a.sheet ? offsetSheet(a.s, d, w) : offsetSolid(a.s, d, w); Marks t = solid ? tags(R, {&a}) : Marks(std::vector<int>(R.f.size(), 0)); t.names.resize(R.f.size()); t = offsetNames(std::move(t), R, a, d); if (w.both && solid) t = offsetNames(std::move(t), R, a, -d); keep(next++, std::move(R), t); if (w.both && !solid) { Solid Q = a.sheet ? offsetSheet(a.s, -d, w) : offsetSolid(a.s, -d, w); Marks u(std::vector<int>(Q.f.size(), 0)); u.names.resize(Q.f.size()); u = offsetNames(std::move(u), Q, a, -d); keep(next++, std::move(Q), u); } break; }
    case 194: {  // hollowed: number, how thick (below 0: outwards), how many faces are left out, which. Told: beside a face left out a wall is thinner than that (how thick, of how much, where)
      const Item& a = in.solid(); const double t = in.get(); std::vector<int> l; for (int i = in.count(); i > 0; --i) l.push_back(in.count()); ShellReport q; OffsetOptions w; w.told = &q; Solid R = shellSolid(a.s, t, l, w); Marks g = tags(R, {&a}, {}, -1); for (int& k : g) k = k < 0 ? 1 : 0; g = offsetNames(std::move(g), R, a, -t); keep(next++, std::move(R), g);
      if (q.thin) { if (g_leans) { const Frame b = backOf(g_plane); q.at = b.at(q.at.x, q.at.y, q.at.z); } char d[200]; std::snprintf(d, sizeof d, ", \"thin\": %.6g, \"told\": %.6g, \"thinAt\": [%.9g, %.9g, %.9g]", q.share * t, t, q.at.x, q.at.y, q.at.z); more = d; } break; }
    case 195: {  // the hole a face belongs to: number, face, it stays where it is as well (0, 1), how many places, of each: the origin goes to, x, y, z go to
      const Item& a = in.solid(); const Hole h = holeAt(a.s, in.count()); const bool stay = in.count(1) != 0; std::vector<Affine> P; for (int i = in.count(400); i > 0; --i) { Affine m; m.o = in.point(); m.x = in.point(); m.y = in.point(); m.z = in.point(); P.push_back(m); } std::vector<std::pair<Solid, Marks>> R; std::vector<Item> at; if (!h.faces.empty()) { Item one; one.s = a.s; one.s.f.clear(); for (int f : h.faces) { one.s.f.push_back(a.s.f[(size_t)f]); one.tag.push_back(a.tag[(size_t)f]); one.tag.names.push_back(a.tag.names[(size_t)f]); } ftidy::compact(one.s); for (const Affine& m : P) { at.push_back(one); at.back().s = mapped(one.s, m); } } std::vector<const Item*> was{&a}; for (const Item& q : at) was.push_back(&q);  // (its faces where they go)
      for (Solid& s : withHoles(a.s, h, P, stay)) { Marks t = tags(s, was); for (size_t f = 0; f < s.f.size(); ++f) { int k = 1; for (size_t i = 0; i < a.s.f.size(); ++i) if (same(a.s.f[i].s, s.f[f].s)) k = a.tag[i]; t[f] = k; } R.push_back({std::move(s), t}); }
      for (auto& q : R) keep(next++, std::move(q.first), q.second); more = ", \"faces\": " + std::to_string(h.faces.size()); break; }
    case 196: {  // faces, edges, a corner moved as they are: number, what: 0 faces, 1 edges (how many, which), 2 the corner nearest to a point (3 told of the corners, for app/points.js; 4 some of these at other places: how many, of each its number, the place); the way; held to: 0 nothing, 1 the normal of the first face, 2 of the second, 3 between the two, 4 up and down
      const Item& a = in.body(); Parts p; const int what = in.count(4);
      if (what == 3) { const Corners c = cornersOf(a.s); if (c.v.empty()) throw Error("pick", "no corner there"); if (c.v.size() > 4000) throw Error("budget", "too many corners to be taken by the hand"); std::vector<P3> q; for (int v : c.v) q.push_back(a.s.v[(size_t)v].p); std::string line; for (const auto& e : c.line) line += (line.empty() ? "" : ",") + std::to_string(e[0]) + "," + std::to_string(e[1]); more = pointsTold(q, line, ""); break; }
      if (what == 4) { const Corners c = cornersOf(a.s); std::vector<CornerTo> l; for (int i = in.count(); i > 0; --i) { const int k = in.count(); if (k >= (int)c.v.size()) throw Error("input", "no such corner"); l.push_back({c.v[(size_t)k], in.point()}); } Solid R = moveCorners(a.s, l); Marks t = tags(R, {&a}); namesMoved(t, R, a, {}, {}, 0, false); keep(next++, std::move(R), t); break; }
      if (what == 2) { const P3 q = in.point(); size_t k = 0; for (size_t v = 1; v < a.s.v.size(); ++v) if (dist(a.s.v[v].p, q) < dist(a.s.v[k].p, q)) k = v; if (a.s.v.empty() || dist(a.s.v[k].p, q) > 0.02 * boxOf(a.s).size()) throw Error("pick", "no corner there"); p.verts = {(int)k}; } else for (int i = in.count(); i > 0; --i) (what ? p.edges : p.faces).push_back(in.count());
      P3 by = in.point(); const int held = in.count(4); if (held == 4) by = {0, 0, by.z}; else if (held) { std::vector<P3> n; if (what == 2) throw Error("pick", "a corner has no face of its own"); const std::vector<int>& l = what ? p.edges : p.faces; if (l.empty() || l[0] >= (int)(what ? a.s.e.size() : a.s.f.size())) throw Error("input", "nothing is chosen"); for (size_t f = 0; f < a.s.f.size(); ++f) { const Face& F = a.s.f[f]; for (const Ring& r : F.rings) for (const Half& h : r.h) if (what ? h.e == l[0] : (int)f == l[0]) { if (n.size() > (what ? 1u : 0u)) continue; const UV q = F.s.nearest(ftidy::along(a.s.e[(size_t)h.e], 0.5)); P3 e[5]; F.s.eval(q.u, q.v, e); n.push_back(unit(cross(e[0], e[1])) * (F.flip ? -1 : 1)); } } if (n.empty() || ((held == 2 || held == 3) && n.size() < 2)) throw Error("pick", "there is no such face beside it"); const P3 w = held == 1 ? n[0] : held == 2 ? n[1] : n[0] + n[1]; if (!(norm(w) > 1e-9)) throw Error("input", "a direction is missing"); by = unit(w) * dot(by, unit(w)); }
      Solid R = moveParts(a.s, p, by); Marks t = tags(R, {&a}); namesMoved(t, R, a, p.faces, by, 0, false); keep(next++, std::move(R), t); break; }
    case 197: {  // number, face, how: 0 pushed, by how much, the neighbours: 0 as it suits, 1 carried on, 2 stay; 1 along a way, the same; 2 up to a face: number, face; 3 folded: two points, two angles; 4 gone with what belongs to it, the faces beside carried on: how many more faces, which
      const Item& a = in.solid(); const int f = in.count(), how = in.count(4); if (f >= (int)a.s.f.size()) throw Error("input", "no such face"); Solid R; auto stays = [&] { return (Push)in.count(2); };
      if (how == 4) { std::set<int> l; for (int g : featureAt(a.s, f)) l.insert(g); for (int i = in.count(); i > 0; --i) { const int g = in.count(); for (int x : featureAt(a.s, g)) l.insert(x); } if (l.size() >= a.s.f.size()) throw Error("gone", "nothing would be left"); R = withoutFaces(a.s, std::vector<int>(l.begin(), l.end())); std::string why; if (!check(R, &why)) throw Error("gone", why); Marks t = tags(R, {&a}); keep(next++, std::move(R), t); more = ", \"gone\": " + std::to_string(l.size()); break; }
      Push did = Push::Auto; double gone = 0; P3 way; if (how == 0) { const double d = in.get(); gone = d; R = pushFace(a.s, f, d, stays(), &did); } else if (how == 1) { const P3 by = in.point(); way = by; R = pushAlong(a.s, f, by, stays(), &did); } else if (how == 2) { const Item& b = in.body(); const int g = in.count(); if (g >= (int)b.s.f.size()) throw Error("input", "no such face"); R = faceTo(a.s, f, b.s.f[(size_t)g].s); } else { const P3 p = in.point(), q = in.point(); const double x = in.get(), y = in.get(); R = foldFace(a.s, f, p, q, x, y); }
      if (did != Push::Auto) more = did == Push::Extend ? ", \"way\": \"extend\"" : ", \"way\": \"extrude\""; Marks t = tags(R, {&a}); namesMoved(t, R, a, {f}, way, gone, false); if (how == 3 && R.f.size() == a.s.f.size() + 1) { t.names = a.tag.names; t.names.push_back(t.names[(size_t)f]); } keep(next++, std::move(R), t); break; }  // (folded: the second part of the face is the last one)
    case 198: {  // a sheet longer past an edge: number, edge, by how much (below 0: shorter), straight on (0, 1), only what is new (0, 1), the length is told where (0, 1), there
      const Item& a = in.body(); const int e = in.count(); const double d = in.get(); ExtendOptions w; w.straight = in.count(1) != 0; w.alone = in.count(1) != 0; w.spot = in.count(1) != 0; w.at = in.point(); if (!a.sheet) throw Error("opened", "an open sheet is expected"); Solid R = extendEdge(a.s, e, d, w); Marks t = tags(R, {&a}); keep(next++, std::move(R), t); break; }
    case 199: {  // what: 0 two sheets that meet: number, a point of it, twice; 1 faces with an inset: number, how far in, how many, which; 2 a strip between two sheets: as 0, then how its sides are told (0 from the curve, 1 by a ball, 2 by its width), all in one (0, 1), the two stay as they are (0, 1), how many places, of each: where (0 - 1), on the first, on the second; 3 a hole of any outline: the solid, how (0 square to the outline, 1 along a way: the way, how deep (0 through), both ways (0, 1); 2 along a curve), the outline, the curve; 5 extruded as far as another thing: 1 along the normal, -1 against it, 0 where that is; lids (0, 1), its number, 0 curves: how many, their numbers, 1 a face: number, which, its normal; 4 a sheet moved by a distance that changes: number, those at its corners (u0 v0, u1 v0, u0 v1, u1 v1), the solid between (0, 1), how many places with their own, of each: a point, the distance
      const int what = in.count(5); if (what == 5) { UpToOptions o; o.way = (int)in.get(); o.lids = in.count(1) != 0; const Item& t = in.body(); if (in.count(1)) { const Item& a = in.body(); const int f = in.count(); if (f >= (int)a.s.f.size()) throw Error("input", "no such face"); const Solid s = faceSheet(a.s, f); const P3 n = in.point(); keep(next++, extrudeSheetUpTo(s, n, t.s, o)); break; } std::vector<Path> l; for (int i = in.count(); i > 0; --i) l.push_back(in.wire()); if (l.empty()) throw Error("input", "no curve is given"); o.tol = capAt(l).tol; const Path* flat = &l[0]; for (const Path& p : l) if (wireClosed(p)) { flat = &p; break; } for (Solid& s : extrudeCurvesUpTo(l, normalOf(*flat), t.s, o)) keep(next++, std::move(s)); break; }
      if (what == 4) { const Item& a = in.body(); if (!a.sheet || a.s.f.size() != 1) throw Error("opened", "an open sheet of one face is expected"); VaryOptions w; for (double& d : w.corner) d = in.get(); w.solid = in.count(1) != 0; for (int i = in.count(); i > 0; --i) { VaryOptions::At h; h.p = in.point(); h.d = in.get(); w.at.push_back(h); } keep(next++, offsetVaried(a.s, w)); break; }
      if (what == 3) { const Item& a = in.solid(); const int how = in.count(2); P3 way{}; double depth = 0; bool both = false; if (how < 2) { way = in.point(); depth = std::max(0.0, in.get()); both = in.count(1) != 0; } const Path p = path(in); Item t; t.s = how < 2 ? wayTool(a.s, p, how ? way : P3{}, depth, both) : alongTool(a.s, p, path(in)); for (Solid& s : cutHoles(a.s, {t.s})) { auto g = tags(s, {&a}, {&t}); keep(next++, std::move(s), g); } break; }
      if (what == 1) { const Item& a = in.body(); const double d = in.get(); std::vector<int> l; for (int i = in.count(); i > 0; --i) l.push_back(in.count()); Solid R = a.s; for (int f : l) R = insetFace(R, f, d); Marks t = tags(R, {&a}); keep(next++, std::move(R), t); break; }
      const Item& a = in.body(); const P3 p = in.point(); const Item& b = in.body(); const P3 q = in.point(); if (!a.sheet || !b.sheet || a.s.f.size() != 1 || b.s.f.size() != 1) throw Error("opened", "two open sheets of one face each are expected"); if (what == 0) { for (Solid& s : connectSheets(a.s, p, b.s, q)) keep(next++, std::move(s)); break; }
      SheetChamfer w; const int rail = in.count(2); w.rail = rail == 1 ? SheetChamfer::Rail::Ball : rail == 2 ? SheetChamfer::Rail::Width : SheetChamfer::Rail::Edge; const bool one = in.count(1) != 0, stay = in.count(1) != 0; for (int i = in.count(); i > 0; --i) { SheetChamfer::At h; h.s = in.get(); h.a = in.size(); h.b = std::max(0.0, in.get()); w.at.push_back(h); } SheetStrip R = chamferSheets(a.s, p, b.s, q, w); if (stay) { keep(next++, std::move(R.strip)); break; } if (one) { std::vector<Solid> l = joinSheets({R.a, R.strip, R.b}); if (l.size() == 1) { Item x, y; x.tag = tags(R.a, {&a}); y.tag = tags(R.b, {&b}); x.s = R.a; y.s = R.b; Marks t = tags(l[0], {&x, &y}); keep(next++, std::move(l[0]), t); break; } }
      keep(next++, std::move(R.a)); keep(next++, std::move(R.b)); keep(next++, std::move(R.strip)); break; }
    case 191: {  // carried to places of a curve on a face: how many things, their numbers, where they stand now: a point; the curve and its edge, how many places, the solid, the face
      std::vector<Item> A; for (int i = in.count(); i > 0; --i) A.push_back(in.any()); Frame from = frameZ(in.point(), {0, 0, 1}); const Path w = curveOf(in); const int n = in.count(2000); const Item& S = in.body(); const int f = in.count(); std::vector<Frame> to; for (const Frame& q : framesAlong(w, evenPlaces(w, n), {0, 0, 1}, Ride::Free)) if (onFace(S.s, f, q.o)) to.push_back(frameOn(S.s, f, q.o, q.x)); if (to.empty()) throw Error("miss", "no place lies on the face");
      for (const Frame& q : to) for (const Item& t : A) placed(next++, t, carried(from, q), 1); break; }
    case 190: {  // holes: the solid, its face, where, the way in (0 0 0: square to the face), depth (0: through), turned by, what: 0 round (radius, angle of the point in radians), 1 an outline (a curve, its base point), 2 turned (a profile, its base point, the way out)
      const Item& a = in.solid(); const int f = in.count(); const P3 p = in.point(); HoleWant w; w.way = in.point(); w.depth = std::max(0.0, in.get()); w.turn = in.get(); const int what = in.count(2); Item t; if (what == 0) { const double r = in.size(); w.tip = in.get(); t.s = roundTool(a.s, f, p, r, w); } else { const Path c = in.wire(); const P3 b = in.point(); t.s = what == 1 ? shapeTool(a.s, f, p, c, b, w) : turnedTool(a.s, f, p, c, b, in.point(), w); }
      std::vector<std::pair<Solid, Marks>> R; for (Solid& s : cutHoles(a.s, {t.s})) { auto g = tags(s, {&a}, {&t}); R.push_back({std::move(s), g}); } for (auto& q : R) keep(next++, std::move(q.first), q.second); break; }

    default: throw Error("input", "no such operation"); }
  std::string ids; for (int i : g_made) ids += (ids.empty() ? "" : ", ") + made(i);
  g_json = "{\"ok\": true, \"ms\": " + num(now() - t0) + ", \"made\": [" + ids + "]" + more + "}"; return 1; }
}  // namespace

extern "C" {
EMSCRIPTEN_KEEPALIVE const char* geonel_json() { return g_json.data(); }
EMSCRIPTEN_KEEPALIVE size_t geonel_json_size() { return g_json.size(); }

// the plane that the next question is asked on: its origin and its three axes (12 numbers); none: the floor
EMSCRIPTEN_KEEPALIVE int geonel_plane(const double* d, int n) { g_here.clear(); g_on = false; if (n != 12) return 0; Frame f; f.o = {d[0], d[1], d[2]}; f.x = {d[3], d[4], d[5]}; f.y = {d[6], d[7], d[8]}; f.z = {d[9], d[10], d[11]}; for (int i = 0; i < 12; ++i) if (!std::isfinite(d[i])) return 0; if (std::fabs(dot(cross(f.x, f.y), f.z) - 1) > 1e-9 || std::fabs(norm(f.x) - 1) > 1e-9 || std::fabs(norm(f.y) - 1) > 1e-9) return 0; g_plane = f; g_on = true; return 1; }
// a rigid move told on the plane, as the same move in the room: what only goes along keeps its directions to the last bit
std::vector<double> inRoom(const double* d, int n) {
  std::vector<double> r(d, d + n); const Frame& B = g_plane; const P3 o{d[1], d[2], d[3]}, x{d[4], d[5], d[6]}, y{d[7], d[8], d[9]}, z{d[10], d[11], d[12]}; const double k = d[13]; auto out = [&](const P3& p) { return B.x * p.x + B.y * p.y + B.z * p.z; }; Frame M; const bool still = x.x == 1 && y.y == 1 && z.z == 1 && x.y == 0 && x.z == 0 && y.x == 0 && y.z == 0 && z.x == 0 && z.y == 0;
  if (!still) { auto to = [&](const P3& e) { const P3 l{dot(e, B.x), dot(e, B.y), dot(e, B.z)}; return out(x * l.x + y * l.y + z * l.z); }; M.x = to({1, 0, 0}); M.y = to({0, 1, 0}); M.z = to({0, 0, 1}); } const P3 at = still && k == 1 ? out(o) : B.o + out(o) - (M.x * B.o.x + M.y * B.o.y + M.z * B.o.z) * k;
  size_t i = 1; for (const P3& p : {at, M.x, M.y, M.z}) for (double v : {p.x, p.y, p.z}) r[i++] = v; return r; }
EMSCRIPTEN_KEEPALIVE int geonel_run(int op, int out, const double* d, int n) { std::vector<double> to; if (g_on && op == 7 && n == 14) { to = inRoom(d, n); d = to.data(); g_on = false; } g_leans = g_on && asIs(op); if (g_leans) g_on = false; const int r = guarded([&] { return run(op, out, In{d, n}); }); g_here.clear(); g_on = g_leans = false; if (!r) for (int i : g_made) g_items.erase(i); return r; }

EMSCRIPTEN_KEEPALIVE int geonel_open(int out, const char* p, size_t n) {
  g_made.clear(); const int r = guarded([&] {
    std::string all, refused; int next = out, bad = 0; const std::string text(p, n); auto miss = [&](const std::string& why) { ++bad; if (refused.empty()) refused = why; }; auto took = [&]() { all += (all.empty() ? "" : ", ") + made(next); ++next; };
    ReadOptions where; where.placed = true;  // (the parts of an assembly stand where the file puts them, each as often as it does)
    for (const bool sheets : {false, true}) for (StepSolid& s : fin::readAll(text, where, sheets)) { if (!s.ok) { miss(s.why); continue; } try { toUnit(s.s, 0.001, "millimetre"); if (sheets && !open(s.s) && volume(s.s) < 0) for (Face& f : s.s.f) fin::Builder::turnFace(f); keep(next, std::move(s.s)); took(); } catch (const Error& e) { miss(e.what()); } }
    std::vector<StepWire> dots; for (StepWire& w : readWires(text, where, &dots)) { if (!w.ok) { miss(w.why); continue; } try { keepWire(next, movedWire(w.w, Frame(), w.unitInMetres > 0 ? w.unitInMetres * 1000 : 1)); took(); } catch (const Error& e) { miss(e.what()); } }
    for (const StepWire& w : dots) if (w.ok) { keepDot(next, w.p * (w.unitInMetres > 0 ? w.unitInMetres * 1000 : 1)); took(); } else miss(w.why);
    if (all.empty()) return no("read", refused.empty() ? "the file holds no solid, no surface and no curve" : refused); g_json = "{\"ok\": true, \"made\": [" + all + "], \"refused\": " + std::to_string(bad) + ", \"why\": " + str(refused) + "}"; return 1; }); if (!r) for (int i : g_made) g_items.erase(i); return r; }

EMSCRIPTEN_KEEPALIVE int geonel_mesh(int id) {
  const int r = guarded([&] {
    const auto it = g_items.find(id); if (it == g_items.end()) return no("input", "no such solid"); const Item& q = g_on ? here(id, it->second) : it->second; const SolidMesh M = q.wire || q.poly ? SolidMesh() : lookOf(q); g_p.clear(); g_n.clear(); g_l.clear(); g_v.clear(); g_t.clear(); g_tf.clear(); g_le.clear(); g_o.clear(); int failed = 0; const Box box = seen(q); const std::string round = ", \"box\": [" + num(box.lo.x) + "," + num(box.lo.y) + "," + num(box.lo.z) + "," + num(box.hi.x) + "," + num(box.hi.y) + "," + num(box.hi.z) + "]" + (g_on ? ", \"room\": " + boxText(seen(it->second)) : "") + "}"; auto put = [](std::vector<float>& a, const P3& p) { a.push_back((float)p.x); a.push_back((float)p.y); a.push_back((float)p.z); };
    if (q.dot) { put(g_v, q.p); put(g_l, q.p); put(g_l, q.p); g_le.push_back(0); g_json = "{\"ok\": true, \"failed\": 0, \"edges\": 0" + round; return 1; }
    if (q.poly) {  // flat faces; all sides as lines, of a very fine one only those that bend or are free
      const PolyMesh& T = q.m; for (size_t f = 0; f < T.f.size(); ++f) { const auto& c = T.f[f]; const int k = c[3] < 0 ? 3 : 4; P3 m = fpoly::around(T, c); m = norm(m) > 0 ? unit(m) : P3{0, 0, 1}; const unsigned b = (unsigned)(g_p.size() / 3); for (int i = 0; i < k; ++i) { put(g_p, T.v[(size_t)c[(size_t)i]]); put(g_n, m); g_o.push_back(0); } for (int i = 1; i + 1 < k; ++i) { g_t.push_back(b); g_t.push_back(b + (unsigned)i); g_t.push_back(b + (unsigned)i + 1); g_tf.push_back((unsigned)f); } }
      const bool all = T.f.size() <= 6000; unsigned e = 0; for (const auto& s : fpoly::Sides(T).of) { bool draw = all || s.second.size() != 2; if (!draw) { const P3 a = fpoly::around(T, T.f[(size_t)std::abs(s.second[0]) - 1]), b = fpoly::around(T, T.f[(size_t)std::abs(s.second[1]) - 1]); draw = std::atan2(norm(cross(a, b)), dot(a, b)) > 0.45; } if (!draw) continue; const P3 &a = T.v[(size_t)(s.first >> 32)], &b = T.v[(size_t)(s.first & 0xffffffffu)]; put(g_l, a); put(g_l, b); put(g_v, a); put(g_v, b); g_le.push_back(e++); } g_json = "{\"ok\": true, \"failed\": 0, \"edges\": " + std::to_string(e) + round; return 1; }
    if (q.wire) { for (size_t e = 0; e < q.w.size(); ++e) { const Strand& s = q.w[e]; const int n = s.c.kind == Curve::Line ? 1 : s.c.kind == Curve::BSpline ? 16 * std::max(1, (int)s.c.k.count() - s.c.k.deg) : std::max(12, (int)std::ceil(96 * (s.t1 - s.t0) / TWO_PI)); put(g_v, s.c.eval(s.t0)); put(g_v, s.c.eval(s.t1)); for (int i = 0; i < n; ++i) { put(g_l, s.c.eval(s.t0 + (s.t1 - s.t0) * i / n)); put(g_l, s.c.eval(s.t0 + (s.t1 - s.t0) * (i + 1) / n)); g_le.push_back((unsigned)e); } } g_json = "{\"ok\": true, \"failed\": 0, \"edges\": " + std::to_string(q.w.size()) + round; return 1; }
    for (size_t f = 0; f < M.f.size(); ++f) { const FaceMesh& m = M.f[f]; failed += !m.ok; const unsigned b = (unsigned)(g_p.size() / 3); for (size_t i = 0; i < m.p.size(); ++i) { put(g_p, m.p[i]); put(g_n, m.n[i]); g_o.push_back((unsigned char)q.tag[f]); } for (int i : m.tri) g_t.push_back(b + (unsigned)i); for (size_t i = 0; i < m.tri.size() / 3; ++i) g_tf.push_back((unsigned)f); }
    std::vector<char> seam(q.s.e.size(), 0); for (const Face& f : q.s.f) { std::map<int, int> u; for (const Ring& r : f.rings) for (const Half& h : r.h) if (++u[h.e] == 2) seam[(size_t)h.e] = 1; }  // (the seam of a cylinder is no line one sees)
    size_t lines = 0; for (size_t e = 0; e < M.e.size(); ++e) { if (seam[e]) continue; ++lines; const auto& l = M.e[e]; if (!l.empty()) { put(g_v, l.front()); put(g_v, l.back()); } for (size_t i = 1; i < l.size(); ++i) { put(g_l, l[i - 1]); put(g_l, l[i]); g_le.push_back((unsigned)e); } }
    g_json = "{\"ok\": true, \"failed\": " + std::to_string(failed) + ", \"edges\": " + std::to_string(lines) + round; return 1; }); g_here.clear(); g_on = false; return r; }

// Before the file is given out it is read as a stranger would, and every thing is held against the one that was written: solids closed, with as many faces and the volume to 1e-6; sheets with as many faces, the
// area and the length of their border; curves by length and ends; points by place. What was measured before does not count here (Memo own). which: the place in the question of the thing that is not the same
// A sheet of several parts is a shell for each in the file, and read as so many: part by part. Edges that lie on one another and were taken apart are sewn again by whoever reads the file: held against the sheet
// sewn, then, and told (sewn). A closed curve has no beginning that a file keeps: of every curve, points all along it have to lie on the one that was written.
// (a file whose edges lie off their faces: its area and volume are told only so well, by every reader otherwise. Such a thing may differ by what the gaps written down with its edges allow, not by more, and by no more than 1e-4; every
// face has to be as large as before within the gaps round it. It is told: loose)
struct Loose { double area = 0, volume = 0, gap = 0; };
Loose looseOf(const Solid& S) { const Box b = fvol::edgeBox(S); const P3 c = (b.lo + b.hi) * 0.5; Loose l; for (const Edge& e : S.e) if (e.tol > 0) { double len = 0; P3 a = e.c.eval(e.t0), m; for (int i = 1; i <= 16; ++i) { const P3 q = e.c.eval(e.t0 + (e.t1 - e.t0) * i / 16); if (i == 8) m = q; len += dist(a, q); a = q; } l.area += 2 * e.tol * len; l.volume += 2 * e.tol * len * dist(m, c) / 3; l.gap = std::max(l.gap, e.tol); } return l; }
bool facesAlike(const Solid& A, const Solid& B) { if (A.f.size() != B.f.size()) return false; const Box b = fvol::edgeBox(A); const P3 c = (b.lo + b.hi) * 0.5; std::vector<double> g(A.e.size()); for (size_t i = 0; i < A.e.size(); ++i) { const Edge& e = A.e[i]; P3 a = e.c.eval(e.t0); double len = 0; for (int k = 1; k <= 16; ++k) { const P3 q = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 16); len += dist(a, q); a = q; } g[i] = 2 * e.tol * len; }
  for (size_t i = 0; i < A.f.size(); ++i) { const double x = fvol::measureFace(A, A.f[i], c, b.size(), true).area, y = fvol::measureFace(B, B.f[i], c, b.size(), true).area; double e = 1e-6 * x + 1e-9 * b.size() * b.size(); for (const Ring& r : A.f[i].rings) for (const Half& h : r.h) e += g[(size_t)h.e]; if (!(std::fabs(x - y) <= e)) return false; } return true; }
// how much of the rim lies on another piece of it, both counted: edges that were taken apart, a wall round a closed curve that is not joined where it ends
double lying(const Solid& S) { std::vector<int> u(S.e.size(), 0), l; for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++u[(size_t)h.e]; for (size_t e = 0; e < u.size(); ++e) if (u[e] == 1) l.push_back((int)e); const double e = 1e-7 * fvol::edgeBox(S).size(); auto end = [&](int i, int k) { const Edge& E = S.e[(size_t)i]; return E.c.eval(k ? E.t1 : E.t0); }; std::vector<char> had(l.size(), 0); double sum = 0;
  for (size_t i = 0; i < l.size(); ++i) for (size_t j = i + 1; j < l.size() && !had[i]; ++j) { if (had[j]) continue; const P3 a = end(l[i], 0), b = end(l[i], 1), c = end(l[j], 0), d = end(l[j], 1); if (!(dist(a, c) <= e && dist(b, d) <= e) && !(dist(a, d) <= e && dist(b, c) <= e)) continue; const Edge &E = S.e[(size_t)l[i]], &F = S.e[(size_t)l[j]]; bool on = true; for (int k = 1; k < 8 && on; ++k) { const P3 p = E.c.eval(E.t0 + (E.t1 - E.t0) * k / 8); on = dist(F.c.eval(closestOnCurve(F.c, F.t0, F.t1, p)), p) <= 10 * e; } if (!on) continue; had[i] = had[j] = 1; for (int q : {l[i], l[j]}) sum += wireLength({strandOf(S.e[(size_t)q])}); } return sum; }
int notSame(int which, const std::string& what, const std::string& why) { no("back", "the file, read back: " + why); g_json.pop_back(); g_json += ", \"which\": " + std::to_string(which) + ", \"what\": " + str(what) + "}"; return 0; }
EMSCRIPTEN_KEEPALIVE int geonel_write(const double* d, int n) {
  return guarded([&] {
    In in{d, n}; StepParts P; std::vector<const Item*> of[4]; std::vector<int> at[4]; for (int i = 0; i < n; ++i) { const Item& q = in.any(); if (q.poly) return no("stepless", "a STEP file holds no mesh"); const int k = q.dot ? 3 : q.wire ? 2 : q.sheet ? 1 : 0; of[k].push_back(&q); at[k].push_back(i); if (k == 3) P.points.push_back(q.p); else if (k == 2) P.wires.push_back(q.w); else (k ? P.sheets : P.solids).push_back(q.s); } if (!n) return no("input", "there is nothing to write");
    WriteOptions W; W.name = "geonel"; WriteReport R; g_text = writeStepParts(P, W, &R); if (g_spoil) g_spoil(g_text); const fvol::Memo own(true); std::string loose;
    auto off = [](double a, double b, double e) { return !(std::fabs(a - b) <= e * std::max(std::fabs(b), 1e-300)); }; auto count = [&](int k, size_t got) { const char* w[] = {"solids", "sheets", "curves", "points"}; return notSame(-1, "count", std::to_string(got) + " " + w[k] + " in the place of " + std::to_string(of[k].size())); };
    std::string sewn; auto rimOf = [](const Solid& s) { double p = 0; if (!open(s)) return p; for (const Path& w : rimWires(s)) p += wireLength(w); return p; };
    for (const int k : {0, 1}) { std::vector<StepSolid> l = fin::readAll(g_text, {}, k == 1); std::vector<Solid> part; std::vector<int> is; for (size_t i = 0; i < of[k].size(); ++i) { if (!k) { is.push_back(at[k][i]); continue; } const Solid& S = of[k][i]->s; const std::vector<int> g = fcap::partsOf(S); std::vector<int> seen_; for (int r : g) if (std::find(seen_.begin(), seen_.end(), r) == seen_.end()) seen_.push_back(r);  // (in the order of their first faces, as they are written)
        for (int r : seen_) { Solid T = S; T.f.clear(); for (size_t f = 0; f < S.f.size(); ++f) if (g[f] == r) T.f.push_back(S.f[f]); ftidy::compact(T); part.push_back(std::move(T)); is.push_back(at[k][i]); } }
      for (size_t i = 0; i < l.size() && i < is.size(); ++i) if (!l[i].ok) return notSame(is[i], "read", l[i].why); if (l.size() != is.size()) return notSame(-1, "count", std::to_string(l.size()) + (k ? " sheets" : " solids") + " in the place of " + std::to_string(is.size()));
      for (size_t i = 0; i < l.size(); ++i) { Solid& s = l[i].s; const Solid& a = k ? part[i] : of[k][i]->s; toUnit(s, 0.001, "millimetre"); double rim = k ? rimOf(a) : 0; bool wide = k ? open(a) : false; if (k && (open(s) != wide || off(rimOf(s), rim, 1e-6))) { const double both = lying(a); if (both > 0 && open(s) == (rim - both > 1e-6 * rim) && std::fabs(rimOf(s) - (rim - both)) <= 1e-6 * rim) { wide = open(s); rim = rimOf(s); sewn += (sewn.empty() ? "" : ", ") + std::to_string(is[i]); } } if (k && (open(s) != wide || off(rimOf(s), rim, 1e-6))) { std::vector<Solid> z; try { z = joinSheets({a}); } catch (const Error&) {} if (z.size() == 1 && z[0].f.size() == a.f.size() && open(z[0]) == open(s) && !off(rimOf(s), rimOf(z[0]), 1e-6)) { wide = open(s); rim = rimOf(z[0]); sewn += (sewn.empty() ? "" : ", ") + std::to_string(is[i]); } }
        if (open(s) != wide) return notSame(is[i], "open", wide ? "it is closed" : "it is open"); if (s.f.size() != a.f.size() && !(k == 0 && R.tidied && s.f.size() < a.f.size())) return notSame(is[i], "faces", std::to_string(s.f.size()) + " faces in the place of " + std::to_string(a.f.size()));
        double x = k ? area(s) : volume(s), y = k ? area(a) : volume(a); if (k && off(x, y, 1e-6) && !off(x, y, 1e-3)) { x = areaMoments(s).m; y = areaMoments(a).m; }  // (area may be off in the sixth digit where a face runs askew over its surface: to the last digits, then)
        if (off(x, y, 1e-6)) { const Loose z = looseOf(a); if (std::fabs(x - y) > std::min(k ? z.area : z.volume, 1e-4 * std::fabs(y)) || !facesAlike(a, s)) return notSame(is[i], k ? "area" : "volume", num(x) + " in the place of " + num(y)); loose += (loose.empty() ? "" : ", ") + std::string("[") + std::to_string(is[i]) + ", " + num(std::fabs(x / y - 1)) + ", " + num(z.gap) + "]"; } if (k && off(rimOf(s), rim, 1e-6)) return notSame(is[i], "rim", num(rimOf(s)) + " in the place of " + num(rim)); } }
    std::vector<StepWire> dots; const std::vector<StepWire> l = readWires(g_text, {}, &dots); if (l.size() != of[2].size()) return count(2, l.size()); if (dots.size() != of[3].size()) return count(3, dots.size());
    for (size_t i = 0; i < l.size(); ++i) { if (!l[i].ok) return notSame(at[2][i], "read", l[i].why); const Path &a = of[2][i]->w, &b = l[i].w; const double x = wireLength(b), y = wireLength(a), e = 1e-6 * y; if (off(x, y, 1e-6)) return notSame(at[2][i], "length", num(x) + " in the place of " + num(y)); const bool shut = dist(fsweep::first(a[0]), fsweep::last(a.back())) <= e; if (shut ? dist(fsweep::first(b[0]), fsweep::last(b.back())) > e : dist(fsweep::first(a[0]), fsweep::first(b[0])) > e || dist(fsweep::last(a.back()), fsweep::last(b.back())) > e) return notSame(at[2][i], "ends", "it begins or ends elsewhere");
      for (const Strand& s : b) for (int j = 0; j <= 12; ++j) { const P3 p = s.c.eval(s.t0 + (s.t1 - s.t0) * j / 12); double d = 1e300; const size_t si = (size_t)(&s - b.data()); if (a.size() == b.size()) for (const double f : {j / 12.0, 1 - j / 12.0}) for (const Strand* r : {&a[si], &a[a.size() - 1 - si]}) d = std::min(d, dist(r->c.eval(r->t0 + (r->t1 - r->t0) * f), p));  // (as it was written, mostly)
        for (const Strand& r : a) if (d > e) d = std::min(d, dist(r.c.eval(closestOnCurve(r.c, r.t0, r.t1, p)), p));
        for (const Strand& r : a) if (d > e) {  // (an ellipse as thin as a hair, a curve that runs close by itself: point by point, then round every place that is nearer than those beside it)
          auto to = [&](double t) { return dist(r.c.eval(t), p); }; const int m = 4000; const double h = (r.t1 - r.t0) / m; std::vector<double> z; for (int k = 0; k <= m; ++k) z.push_back(to(r.t0 + k * h)); const double low = *std::min_element(z.begin(), z.end());
          for (int k = 0; k <= m && d > e; ++k) { if ((k && z[(size_t)k - 1] < z[(size_t)k]) || (k < m && z[(size_t)k + 1] < z[(size_t)k]) || z[(size_t)k] > low + 4 * dist(r.c.eval(r.t0 + std::max(0, k - 1) * h), r.c.eval(r.t0 + std::min(m, k + 1) * h))) continue; double lo = r.t0 + std::max(0, k - 1) * h, hi = r.t0 + std::min(m, k + 1) * h; for (int i = 0; i < 60; ++i) { const double x = lo + 0.382 * (hi - lo), y = lo + 0.618 * (hi - lo); if (to(x) < to(y)) hi = y; else lo = x; } d = std::min({d, z[(size_t)k], to(0.5 * (lo + hi))}); } } if (d > e) return notSame(at[2][i], "place", "it runs " + num(d) + " away from where it was"); } }
    for (size_t i = 0; i < dots.size(); ++i) if (!dots[i].ok || dist(dots[i].p, P.points[i]) > 1e-9 * (1 + norm(P.points[i]))) return notSame(at[3][i], "place", "a point lies elsewhere");
    g_json = "{\"ok\": true, \"things\": " + std::to_string(n) + ", \"tidied\": " + std::to_string(R.tidied) + ", \"loose\": [" + loose + "], \"sewn\": [" + sewn + "]}"; return 1; }); }

// a file for a printer or another program: what (0 STL, 1 OBJ), how fine (a distance, an angle; 0: of its own choice) for the solids and sheets, then the numbers of the things. Curves and points are left out
EMSCRIPTEN_KEEPALIVE int geonel_export(const double* d, int n) {
  return guarded([&] {
    In in{d, n}; const int what = in.count(1); PolyOptions o; o.sag = in.get(); const double turn = in.get(); if (turn > 0) o.turn = turn; o.quads = what == 1; std::vector<PolyMesh> M; size_t left = 0, open_ = 0, tri = 0; double v = 0; while (in.i < n) { const Item& q = in.any(); if (q.dot || q.wire) { ++left; continue; } M.push_back(q.poly ? q.m : meshOf(q.s, o)); const PolyLook l = lookedAt(M.back()); open_ += !l.closed; v += !l.closed ? 0 : what ? l.volume : lookedAt(triangled(M.back())).volume; }  // (a quadrangle that is bent holds more or less by the way it is parted: counted as it is written)
    if (M.empty()) return no("nofile", "there is no solid, no surface and no mesh to write"); std::vector<const PolyMesh*> l; for (const PolyMesh& m : M) l.push_back(&m); g_text = what ? writeObj(l) : writeStl(l);
    // read back before it is given out: as many closed as went in
    const PolyMesh B = what ? readObj(g_text) : readStl(g_text); const PolyLook k = lookedAt(B); for (const PolyMesh& m : M) for (const auto& f : m.f) tri += f[3] < 0 ? 1 : 2; if (!open_ && (!k.closed || std::fabs(k.volume - v) > 1e-3 * std::fabs(v))) return no("back", "the file, read back, is not closed, or is another shape"); g_json = "{\"ok\": true, \"things\": " + std::to_string(M.size()) + ", \"left\": " + std::to_string(left) + ", \"open\": " + std::to_string(open_) + ", \"triangles\": " + std::to_string(tri) + "}"; return 1; }); }

// a mesh file: 0 STL, 1 OBJ
EMSCRIPTEN_KEEPALIVE int geonel_import(int out, int what, const char* p, size_t n) {
  g_made.clear(); const int r = guarded([&] { const std::string s(p, n); keepPoly(out, what ? readObj(s) : readStl(s)); g_json = "{\"ok\": true, \"made\": [" + made(out) + "], \"refused\": 0, \"why\": \"\"}"; return 1; }); if (!r) for (int i : g_made) g_items.erase(i); return r; }

// a thing looked at closely, for tools/app/app_chain.mjs: is it sound, and if not, why. Nothing on the screen asks for this
EMSCRIPTEN_KEEPALIVE int geonel_audit(int id) {
  return guarded([&] {
    const auto it = g_items.find(id); if (it == g_items.end()) return no("input", "no such thing"); const Item& q = it->second; std::string why; bool good = true; const Box b = seen(q); if (!std::isfinite(b.lo.x + b.lo.y + b.lo.z + b.hi.x + b.hi.y + b.hi.z)) { good = false; why = "its box is no number"; }
    else if (q.dot) {} else if (q.wire) { const double e = 1e-5 * std::max(b.size(), 1e-300); for (size_t i = 0; good && i + 1 < q.w.size(); ++i) if (dist(fsweep::last(q.w[i]), fsweep::first(q.w[i + 1])) > e) { good = false; why = "piece " + std::to_string(i) + " does not reach the next, by " + num(dist(fsweep::last(q.w[i]), fsweep::first(q.w[i + 1]))); } }
    else if (q.poly) { const PolyLook l = lookedAt(q.m); if (l.crowded || l.turned) { good = false; why = std::to_string(l.crowded) + " sides with more than two faces, " + std::to_string(l.turned) + " where they run against one another"; } }
    else { CheckOptions o; o.sheet = q.sheet; good = check(q.s, &why, o); if (good && q.tag.size() != q.s.f.size()) { good = false; why = "as many tags as faces are wanted"; } }
    g_json = "{\"ok\": true, \"sound\": " + std::string(good ? "true" : "false") + ", \"why\": " + str(why) + "}"; return 1; }); }

// a thing as bytes (geonel_app_pack.hpp): geonel_data 10 its frame, 11 the numbers of its pieces, 12 how long the new pieces are, numbered from `first` on, 13 their bytes. plain: 0 where more than the thing itself is known of it (a pattern laid flat)
EMSCRIPTEN_KEEPALIVE int geonel_pack(int id) { const auto it = g_items.find(id); if (it == g_items.end()) return no("lost", "no such thing"); return guarded([&] { g_pack = PackOut(); g_pack.first = g_pieceNext; Put q; putItem(q, it->second); g_pack.frame.assign(q.b.begin(), q.b.end()); std::sort(g_pack.uses.begin(), g_pack.uses.end()); g_pack.uses.erase(std::unique(g_pack.uses.begin(), g_pack.uses.end()), g_pack.uses.end());
  g_json = "{\"ok\": true, \"first\": " + std::to_string(g_pack.first) + ", \"plain\": " + (g_flats.count(id) ? "0" : "1") + "}"; return 1; }); }
// back: how many pieces, their numbers, how long each is, their bytes, the frame. The pieces count as given from then on
EMSCRIPTEN_KEEPALIVE int geonel_unpack(int id, const unsigned char* d, size_t n) { return guarded([&] { Take t{d, d + n}; const size_t m = t.n(8); std::vector<unsigned> k(m), l(m); t.raw(k.data(), 4 * m); t.raw(l.data(), 4 * m); Pieces P; for (size_t i = 0; i < m; ++i) { if ((size_t)(t.e - t.b) < l[i]) throw Error("lost", "the bytes end too early"); P.at[k[i]] = Take{t.b, t.b + l[i]}; g_piece.emplace(bitsKey(std::string((const char*)t.b, l[i])), k[i]); g_pieceNext = std::max(g_pieceNext, k[i] + 1); t.b += l[i]; }
  Item a = P.item(t); nameRest(a.tag, a.tag.size(), id); g_items[id] = std::move(a); g_json = "{\"ok\": true}"; return 1; }); }
EMSCRIPTEN_KEEPALIVE void geonel_pieces(int from) { g_pieceNext = std::max(g_pieceNext, (unsigned)from); }  // new pieces are numbered from there on
EMSCRIPTEN_KEEPALIVE void geonel_forget(const unsigned* k, int n) { const std::set<unsigned> l(k, k + n); for (auto i = g_piece.begin(); i != g_piece.end();) i = l.count(i->second) ? g_piece.erase(i) : std::next(i); }  // these are no longer kept: given again where they are needed
EMSCRIPTEN_KEEPALIVE void geonel_drop(int id) { g_items.erase(id); }
EMSCRIPTEN_KEEPALIVE void geonel_font(const unsigned char* p, size_t n) { g_font = p; g_fontSize = p ? n : 0; }
EMSCRIPTEN_KEEPALIVE void geonel_spoil(const char* p, size_t n) { const std::string s(p, n); const size_t k = s.find('>'); if (k == std::string::npos) { g_spoil = nullptr; return; } g_spoil = [a = s.substr(0, k), b = s.substr(k + 1)](std::string& t) { const size_t i = t.find(a); if (i != std::string::npos) t.replace(i, a.size(), b); }; }  // "a>b": a of the next files is b; "": nothing. (for app/test.mjs)
EMSCRIPTEN_KEEPALIVE int geonel_take(int from, int to) { const auto it = g_items.find(from); if (it == g_items.end() || from == to) return 0; g_items[to] = std::move(it->second); g_items.erase(from); { NameList& n = g_items[to].tag.names; for (size_t f = 0; f < n.size(); ++f) { const Names& l = ((const NameList&)n)[f]; if (std::any_of(l.begin(), l.end(), [&](const From& q) { return q.shape == from; })) for (From& q : n[f]) if (q.shape == from) q.shape = to; } } const auto f = g_flats.find(from); if (f != g_flats.end()) { g_flats[to] = std::move(f->second); g_flats.erase(from); } return 1; }  // another number for the same thing
EMSCRIPTEN_KEEPALIVE int geonel_count() { return (int)g_items.size(); }

// 0 points, 1 normals, 2 triangles, 3 the face of each triangle, 4 the tag of each point, 5 pieces of edges, 6 the edge of each, 7 ends of edges, 8 the text of geonel_write, 9 numbers of an operation that gives many (geonel_app_onsurf.hpp). In bytes
EMSCRIPTEN_KEEPALIVE const void* geonel_data(int k) { const void* a[] = {g_p.data(), g_n.data(), g_t.data(), g_tf.data(), g_o.data(), g_l.data(), g_le.data(), g_v.data(), g_text.data(), g_f.data(), g_pack.frame.data(), g_pack.uses.data(), g_pack.sizes.data(), g_pack.bytes.data()}; return k >= 0 && k < 14 ? a[k] : nullptr; }
EMSCRIPTEN_KEEPALIVE size_t geonel_data_size(int k) { const size_t a[] = {4 * g_p.size(), 4 * g_n.size(), 4 * g_t.size(), 4 * g_tf.size(), g_o.size(), 4 * g_l.size(), 4 * g_le.size(), 4 * g_v.size(), g_text.size(), 4 * g_f.size(), g_pack.frame.size(), 4 * g_pack.uses.size(), 4 * g_pack.sizes.size(), g_pack.bytes.size()}; return k >= 0 && k < 14 ? a[k] : 0; }
}
