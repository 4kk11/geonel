// geonel_app_names.hpp - where the faces of a thing come from (part of geonel_app.cpp). A face has the name of the face it is a part of, whatever was done since: the thing that face was made with, its number there.
// Two faces that became one have both names, the parts of a divided face the same one. Where a face was moved along its normals (Shell, OffsetSrf) the name says by which thing that was: the inner side of a wall is not its outer side.
// Nothing here is asked by an operation: the shapes are what they were without it. The faces are looked up by their surfaces, in order, not each against each.
const int THIS = -1;  // in off: the thing that is being made (keep() knows its number)

bool same(const P3& a, const P3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
bool same(const Surf& a, const Surf& b) {
  if (a.kind != b.kind || a.r != b.r || a.r2 != b.r2 || a.cp.size() != b.cp.size()) return false;
  if (a.kind == Surf::BSpline) return same(a.cp[0], b.cp[0]) && same(a.cp.back(), b.cp.back()) && same(a.cp[a.cp.size() / 2], b.cp[b.cp.size() / 2]);
  return same(a.f.o, b.f.o) && same(a.f.z, b.f.z) && same(a.f.x, b.f.x); }

Marks oneOf(const Marks& t, size_t f) { Marks r(std::vector<int>{t[f]}); r.names = {t.names[f]}; return r; }  // of a face alone

namespace fnames {
// one surface whatever its frame: a number that does not hang on how it is written and changes little where the surface does; then asked in full
struct Scale { P3 c; double size = 1, tiny = 1e-7; };
Scale scaleOf(const Solid& S) { Box b; for (const Vertex& v : S.v) b.add(v.p); if (S.v.empty()) for (const Face& f : S.f) { const Box q = surfBox(f.s); b.add(q.lo); b.add(q.hi); } Scale z; const double s = b.size(); z.size = s > 0 && std::isfinite(s) ? s : 1; z.c = (b.lo + b.hi) * 0.5 + P3{0.137, 0.211, 0.173} * z.size; z.tiny = std::max(2 * S.tol, 1e-7 * z.size); return z; }
P3 tipOf(const Surf& s) { return s.f.o - s.f.z * (s.r / std::tan(s.r2)); }
double keyOf(const Surf& s, const Scale& z) { switch (s.kind) {
    case Surf::Plane: return std::fabs(dot(s.f.z, P3{0.36, 0.48, 0.8}) * z.size + dot(s.f.o - z.c, s.f.z));
    case Surf::Cylinder: { const P3 d = z.c - s.f.o; return norm(d - s.f.z * dot(d, s.f.z)) + s.r; }
    case Surf::Cone: return dist(tipOf(s), z.c);
    case Surf::BSpline: return dist(s.cp[0], z.c);
    default: return dist(s.f.o, z.c) + s.r; } }
bool alike(const Surf& a, const Surf& b, const Scale& z) { if (a.kind != b.kind) return false; const double lean = 1e-7; const P3 d = b.f.o - a.f.o; auto along = [&] { return norm(cross(a.f.z, b.f.z)) <= lean; }; auto off = [&] { return norm(d - a.f.z * dot(d, a.f.z)); }; switch (a.kind) {
    case Surf::Plane: return along() && std::fabs(dot(d, a.f.z)) <= z.tiny;
    case Surf::Cylinder: return std::fabs(a.r - b.r) <= z.tiny && along() && off() <= z.tiny;
    case Surf::Cone: return std::fabs(std::fabs(a.r2) - std::fabs(b.r2)) <= lean && along() && dist(tipOf(a), tipOf(b)) <= 10 * z.tiny;
    case Surf::BSpline: return same(a, b);
    case Surf::Sphere: return std::fabs(a.r - b.r) <= z.tiny && norm(d) <= z.tiny;
    default: return std::fabs(a.r - b.r) <= z.tiny && std::fabs(a.r2 - b.r2) <= z.tiny && along() && norm(d) <= z.tiny; } }

// places within a face, and whether a place lies within it: made where it is asked for
struct Look { const Solid* S; int f; Look(const Solid* s, int k) : S(s), f(k) {} bool made = false, good = false, boxed = false; Domain D; Box b; std::vector<P3> in;
  const Box& box() { if (!boxed) { boxed = true; b = faceBox(*S, f); } return b; }
  bool ready() { if (made) return good; made = true; try { D = faceDomain(*S, f); UV q; P3 p; if (!D.inside(q, p)) return false; in.push_back(p);
      double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (const auto& l : D.loops) for (const UV& x : l.q) { const UV w = D.uvOf(x.u, x.v); lo[0] = std::min(lo[0], w.u); hi[0] = std::max(hi[0], w.u); lo[1] = std::min(lo[1], w.v); hi[1] = std::max(hi[1], w.v); }
      if (!D.loops.empty()) for (double a : {0.07, 0.23, 0.41, 0.59, 0.77, 0.93}) for (double c : {0.09, 0.27, 0.43, 0.57, 0.73, 0.91}) { const UV w{lo[0] + a * (hi[0] - lo[0]), lo[1] + c * (hi[1] - lo[1])}; const P3 x = D.s->eval(w.u, w.v); if (D.whereUV(w, x, 0) > 0) in.push_back(x); }
      good = true; } catch (const Error&) {} return good; }
  bool has(const P3& p, double tiny) { const UV q = S->f[(size_t)f].s.nearest(p); return D.whereUV(q, S->f[(size_t)f].s.eval(q.u, q.v), tiny) > 0; } };
// do two faces cover something in common? (b moved by `by`; of two that lie one over the other: seen along the normals)
bool overlap(Look& a, Look& b, const P3& by, double tiny) { if (!a.ready() || !b.ready()) return false; for (const P3& p : a.in) if (b.has(p - by, tiny)) return true; for (const P3& p : b.in) if (a.has(p + by, tiny)) return true; return false; }
P3 outOf(const Face& f) { return f.s.f.z * (f.flip ? -1 : 1); }

void add(Names& to, const Names& l, bool off = false) { for (From q : l) { if (off) q.off.push_back(THIS); if (std::find(to.begin(), to.end(), q) == to.end()) to.push_back(std::move(q)); } }
}  // namespace fnames

// a face of the result has the tag and the names of the face it is a part of; `cut`: solids whose faces are where something was cut; fresh: the tag of what is new
Marks tags(const Solid& R, const std::vector<const Item*>& from, const std::vector<const Item*>& cut = {}, int fresh = 0) {
  using namespace fnames; struct Old { const Item* q; int f; bool cut; }; std::vector<Old> old; for (int c = 0; c < 2; ++c) for (const Item* q : c ? cut : from) for (size_t i = 0; i < q->s.f.size(); ++i) old.push_back({q, (int)i, c == 1});
  auto surf = [&](size_t i) -> const Surf& { return old[i].q->s.f[(size_t)old[i].f].s; };
  const Scale z = scaleOf(R); std::vector<std::pair<double, int>> row; row.reserve(old.size()); for (size_t i = 0; i < old.size(); ++i) row.push_back({keyOf(surf(i), z), (int)i}); std::sort(row.begin(), row.end());
  Marks t; t.reserve(R.f.size()); t.names.resize(R.f.size());
  std::vector<std::unique_ptr<Look>> was(old.size()); bool closed = true; for (const auto* l : {&from, &cut}) for (const Item* q : *l) closed = closed && !q->sheet;
  std::vector<int> l; for (size_t f = 0; f < R.f.size(); ++f) { const Surf& s = R.f[f].s; const double k = keyOf(s, z), room = 20 * z.tiny; l.clear(); int first = -1;
    for (auto i = std::lower_bound(row.begin(), row.end(), std::make_pair(k - room, -1)); i != row.end() && i->first <= k + room; ++i) { const int o = i->second; if (same(surf((size_t)o), s)) { if (first < 0 || o < first) first = o; l.push_back(o); } else if (alike(surf((size_t)o), s, z)) l.push_back(o); }
    // the tag: of the first one made of the same numbers
    if (first < 0) t.push_back(fresh); else { const Old& o = old[(size_t)first]; t.push_back(o.cut ? 1 : (size_t)o.f < o.q->tag.size() ? o.q->tag[(size_t)o.f] : 0); }
    // the names: of all that lie in the same surface and cover some of it. Most often there is one, and nothing more to ask
    if (l.empty()) continue; auto take = [&](int i) { const auto& n = old[(size_t)i].q->tag.names; if ((size_t)old[(size_t)i].f < n.size()) add(t.names[f], n[(size_t)old[(size_t)i].f]); };  // (a tool has none)
    // (what was cut with looks the other way; what touches from outside does as well, and leaves nothing)
    if (l.size() > 1 && closed && s.kind == Surf::Plane) { std::vector<int> m; for (int i : l) { const bool with = dot(outOf(R.f[f]), outOf(old[(size_t)i].q->s.f[(size_t)old[(size_t)i].f])) > 0; if (with != old[(size_t)i].cut) m.push_back(i); } if (!m.empty()) l = m; }
    if (l.size() == 1 && l[0] == first) { take(l[0]); continue; }
    Look me(&R, (int)f); Box b = me.box(); b.grow(z.tiny); std::vector<int> m; for (int i : l) { auto& w = was[(size_t)i]; if (!w) w.reset(new Look(&old[(size_t)i].q->s, old[(size_t)i].f)); if (b.meets(w->box())) m.push_back(i); }
    if (m.size() == 1 && m[0] == first) { take(m[0]); continue; } std::sort(m.begin(), m.end()); for (int i : m) if (overlap(me, *was[(size_t)i], {}, z.tiny)) take(i); }
  return t; }

// what goes with faces that were moved. Where the thing is put together as before, its faces are those they were; else what has no name yet is held against the faces `of`, moved by `by`, and by d along their normals (off: and is named as such)
void namesMoved(Marks& t, const Solid& R, const Item& a, const std::vector<int>& of, const P3& by, double d, bool off) {
  using namespace fnames; const Solid& S = a.s; const size_t nf = S.f.size();
  if (!off && R.f.size() == nf && R.e.size() == S.e.size() && R.v.size() == S.v.size()) { bool as = true; for (size_t f = 0; as && f < nf; ++f) { auto ends = [](const Face& F) { std::vector<int> l; for (const Ring& r : F.rings) { for (const Half& h : r.h) l.push_back(h.e * 2 + 2); if (r.pole >= 0) l.push_back(-1 - 2 * r.pole); } std::sort(l.begin(), l.end()); return l; }; as = R.f[f].flip == S.f[f].flip && ends(R.f[f]) == ends(S.f[f]); }
    if (as) { t.names = a.tag.names; return; } }
  const Scale z = scaleOf(S); std::vector<std::unique_ptr<Look>> was(of.size()); std::vector<Surf> to; for (int f : of) { Surf s = S.f[(size_t)f].s; if (s.kind == Surf::BSpline) { to.push_back(s); continue; } s.f.o = s.f.o + by; if (d != 0) try { s = offsetSurface(s, S.f[(size_t)f].flip ? -d : d, 1e-6 * z.size); } catch (const Error&) { s.kind = Surf::BSpline; s.cp.clear(); } to.push_back(std::move(s)); }
  std::vector<std::pair<double, int>> row; for (size_t i = 0; i < of.size(); ++i) if (to[i].kind != Surf::BSpline) row.push_back({keyOf(to[i], z), (int)i}); std::sort(row.begin(), row.end());
  for (size_t f = 0; f < R.f.size(); ++f) { if (!t.names[f].empty()) continue; const Surf& s = R.f[f].s; Look me(&R, (int)f); std::vector<int> l; const double room = 20 * z.tiny;
    if (s.kind != Surf::BSpline) { const double k = keyOf(s, z); for (auto i = std::lower_bound(row.begin(), row.end(), std::make_pair(k - room, -1)); i != row.end() && i->first <= k + room; ++i) if (alike(to[(size_t)i->second], s, z)) l.push_back(i->second); }
    else if (me.ready()) { Box b = me.box(); b.grow(std::fabs(d) + z.tiny); for (size_t i = 0; i < of.size(); ++i) { const Surf& o = S.f[(size_t)of[i]].s; if (o.kind != Surf::BSpline) continue; auto& w = was[i]; if (!w) w.reset(new Look(&S, of[i])); Box c = w->box(); c.lo = c.lo + by; c.hi = c.hi + by; if (!b.meets(c)) continue; size_t n = 0; for (const P3& p : me.in) { const UV q = o.nearest(p - by); if (std::fabs(dist(o.eval(q.u, q.v), p - by) - std::fabs(d)) > 1e-4 * std::fabs(d) + 10 * z.tiny) break; ++n; } if (n == me.in.size()) l.push_back((int)i); } }  // (a free form at a distance is another one: asked point by point)
    auto take = [&](int i) { add(t.names[f], a.tag.names[(size_t)of[(size_t)i]], off); }; if (l.size() == 1) { take(l[0]); continue; } for (int i : l) { auto& w = was[(size_t)i]; if (!w) w.reset(new Look(&S, of[(size_t)i])); if (overlap(me, *w, by, z.tiny)) take(i); } }
  // a wall that goes on past its old edge, as a face of its own, is that wall
  if (!off) for (const auto& e : ftidy::facesOf(R)) for (int k = 0; k < 2; ++k) { const int f = e[k], g = e[1 - k]; if (f >= 0 && g >= 0 && f != g && t.names[(size_t)f].empty() && !t.names[(size_t)g].empty() && alike(R.f[(size_t)f].s, R.f[(size_t)g].s, z)) t.names[(size_t)f] = t.names[(size_t)g]; } }
Marks offsetNames(Marks t, const Solid& R, const Item& a, double d) { std::vector<int> all(a.s.f.size()); std::iota(all.begin(), all.end(), 0); namesMoved(t, R, a, all, {}, d, true); return t; }
// at last, when the number is known: what has no name is named by the thing it is made with
void nameRest(Marks& t, size_t n, int id) { t.resize(n, 0); t.names.resize(n); const NameList& now = t.names; for (size_t f = 0; f < n; ++f) { if (now[f].empty()) t.names[f] = {{id, (int)f, {}}}; else if (std::any_of(now[f].begin(), now[f].end(), [](const From& q) { return !q.off.empty() && q.off.back() == THIS; })) for (From& q : t.names[f]) if (!q.off.empty() && q.off.back() == THIS) q.off.back() = id; } }
// what was made of helpers that are gone again (numbers below `real`) is named by the thing itself: a helper's number comes again
void noHelpers(Marks& t, int id, int real) { const NameList& now = t.names; for (size_t f = 0; f < now.size(); ++f) { const Names& l = now[f]; if (std::none_of(l.begin(), l.end(), [&](const From& q) { return q.shape < real || std::any_of(q.off.begin(), q.off.end(), [&](int k) { return k < real; }); })) continue; Names n; for (From q : l) if (q.shape >= real) { q.off.erase(std::remove_if(q.off.begin(), q.off.end(), [&](int k) { return k < real; }), q.off.end()); n.push_back(q); } if (n.empty()) n = {{id, (int)f, {}}}; t.names[f] = std::move(n); } }
