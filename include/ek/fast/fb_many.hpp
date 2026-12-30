// fast/fb_many.hpp — Booleans of MORE THAN TWO solids of the fast B-rep, out of the Boolean of two (fb_boolean.hpp).
//
//   uniteMany(S)             the union of all of them. Solids that stay apart come out as solids of their own
//   commonMany(S)            what is in every one of them
//   subtractMany(A, T)       A without any of T
//   cutMany(A, T)            what of A is in at least one of T
//
// The order is free, and that is used: a step that is refused because its OWN result is no solid (two boxes that touch
// along an edge) is put off, the others are done first, and it is tried again when one of its two solids has changed.
// What cannot be done in any order is refused (FastError of the last refusal) - with one exception: in a union, two
// solids that only touch (their intersection is empty) and whose union is no solid are both given back as they are:
// together they are the union (Many::touching counts such pairs).
// Tools that lie apart from each other (their boxes) are taken off in one step, and so are added what only meets one and the same solid.
//
// Every step is checked as the entrance checks a Boolean of two: |A u B| + |A n B| = |A| + |B|, |A - B| + |A n B| = |A|,
// within `sums` of |A| + |B|; a step that misses it is refused (kind "sums").
#pragma once
#include "fb_boolean.hpp"
#include "fb_volume.hpp"
#include <algorithm>
#include <map>
#include <set>

namespace fb {

struct ManyOptions { Options bo; double sums = 1e-5; bool check = true; };
struct Many { std::vector<Solid> s; int steps = 0, putOff = 0, touching = 0, unchecked = 0; double worst = 0; };  // unchecked: steps whose companion was refused

namespace fmany {

struct Item { Solid s; double v = 0; Box b; int gen = 0; };
inline Box hull(const Solid& S) { std::vector<Box> eb; for (const Edge& e : S.e) eb.push_back(edgeBox(e)); Box b; for (size_t f = 0; f < S.f.size(); ++f) { const Box x = faceBox(S, (int)f, &eb); b.add(x.lo); b.add(x.hi); } b.grow(4 * S.tol + 1e-9 * b.size()); return b; }
inline Item item(Solid s) { Item i; i.v = fastVolume(s); if (!(i.v > 0) || !std::isfinite(i.v)) throw FastError("check", "the volume of a solid is not told"); i.b = hull(s); i.s = std::move(s); return i; }

struct Run { ManyOptions o; Many m;
  // one step, checked; an empty result: v = 0
  Item step(const Item& A, const Item& B, Op op, const std::vector<int>* parts = nullptr) {
    Options w = o.bo; w.parts = parts; Also also; also.op = op == Op::Intersection ? Op::Difference : Op::Intersection; Solid R = fastBoolean(A.s, B.s, op, w, o.check ? &also : nullptr); Item r; if (!R.f.empty()) r = item(std::move(R)); else { r.s = std::move(R); } ++m.steps; if (!o.check) return r;
    const double sum = A.v + B.v; double other = -1; const Middle M = middle({&A.s, &B.s}); try { const Solid C = also.ok ? std::move(also.s) : fastBoolean(A.s, B.s, also.op, o.bo); other = volumeFrom(C, M.c, M.size); } catch (const FastError&) { ++m.unchecked; }
    const double lo = op == Op::Union ? std::max(A.v, B.v) : op == Op::Difference ? std::max(0.0, A.v - B.v) : 0, hi = op == Op::Union ? sum : op == Op::Difference ? A.v : std::min(A.v, B.v), eps = o.sums * sum;
    if (!(r.v >= lo - eps && r.v <= hi + eps)) throw FastError("sums", "the volume of a step is not possible for its operation");
    if (other >= 0) { const double a = volumeFrom(A.s, M.c, M.size), miss = std::fabs(volumeFrom(r.s, M.c, M.size) + other - (op == Op::Union ? a + volumeFrom(B.s, M.c, M.size) : a)) / sum; m.worst = std::max(m.worst, miss); if (!(miss <= o.sums)) throw FastError("sums", "the volumes of a step and of its companion miss the sum"); }
    return r; }

  // do these lie apart, with room for what the step takes for one place (tol: the largest tolerance in it)
  static bool apart(const std::vector<Item>& L, const std::vector<size_t>& l, double tol) {
    std::vector<Box> b; for (size_t i : l) { b.push_back(L[i].b); b.back().grow(8 * tol); } std::sort(b.begin(), b.end(), [](const Box& x, const Box& y) { return x.lo.x < y.lo.x; });
    for (size_t i = 0; i < b.size(); ++i) for (size_t j = i + 1; j < b.size() && b[j].lo.x <= b[i].hi.x; ++j) if (b[i].meets(b[j])) return false; return true; }

  // the solids not seen yet: heaps of those that are still to be made one with each other (the box of a heap, with what it comes to meet as it grows), and the ones that stay alone
  static void heaps(const std::vector<Item>& L, const std::vector<std::set<size_t>>& with, std::vector<char> seen, std::vector<Box>& heap, std::vector<size_t>& lone) {
    for (size_t k = 0; k < L.size(); ++k) if (!seen[k]) { seen[k] = 1; if (with[k].empty()) { lone.push_back(k); continue; } Box b; std::vector<size_t> todo{k}; while (!todo.empty()) { const size_t x = todo.back(); todo.pop_back(); b.add(L[x].b.lo); b.add(L[x].b.hi); for (size_t y : with[x]) if (!seen[y]) { seen[y] = 1; todo.push_back(y); } } heap.push_back(b); }
    for (bool more = !heap.empty(); more;) { more = false; for (size_t a = 0; a < heap.size(); ++a) { for (size_t b = a + 1; b < heap.size();) if (heap[a].meets(heap[b])) { heap[a].add(heap[b].lo); heap[a].add(heap[b].hi); heap[b] = heap.back(); heap.pop_back(); more = true; } else ++b;
      for (size_t b = 0; b < lone.size();) if (heap[a].meets(L[lone[b]].b)) { heap[a].add(L[lone[b]].b.lo); heap[a].add(L[lone[b]].b.hi); lone[b] = lone.back(); lone.pop_back(); more = true; } else ++b; } } }

  // are the edges and vertices numbered as they come up, face by face (so they are after a step, until faces are made one or a vertex becomes two)
  static bool inOrder(const Solid& S) { int n = 0, m = 0; auto v = [&](int x) { if (x > m) return false; m += x == m; return true; };
    for (const Face& f : S.f) for (const Ring& r : f.rings) { if (r.pole >= 0 && !v(r.pole)) return false; for (const Half& h : r.h) { if (h.e > n) return false; if (h.e == n) { ++n; const Edge& e = S.e[(size_t)h.e]; if (!v(e.v0) || !v(e.v1)) return false; } } } return true; }

  std::vector<Item> unite(std::vector<Item> L) {
    std::map<std::pair<int, int>, FastError> no; int gen = 0; for (Item& i : L) i.gen = gen++;
    // the pairs whose boxes meet, the smallest first (few faces each: the steps stay cheap, as in a tree). What is made of two stands where the first of them stood
    struct P { size_t c, i, j; bool operator<(const P& o) const { return c != o.c ? c < o.c : i != o.i ? i < o.i : j < o.j; } }; std::set<P> open; std::vector<std::set<size_t>> with(L.size()); std::vector<char> gone(L.size(), 0), bad(L.size(), 0);  // bad: refused alone once
    struct Pace { size_t most = (size_t)-1, alone = 0, wait = 1; }; std::vector<Pace> pace(L.size());  // of a solid that takes several at once: how many, how many come one by one before that is tried again, and how many the next time
    auto pair = [&](size_t i, size_t j) { return P{L[i].s.f.size() + L[j].s.f.size(), std::min(i, j), std::max(i, j)}; };
    auto put = [&](size_t i, size_t j) { if (L[i].b.meets(L[j].b)) { open.insert(pair(i, j)); with[i].insert(j); with[j].insert(i); } }; auto take = [&](size_t i, size_t j) { open.erase(pair(i, j)); with[i].erase(j); with[j].erase(i); };
    auto made = [&](size_t i, const std::vector<size_t>& l, Item r) { while (!with[i].empty()) take(i, *with[i].begin()); for (size_t j : l) { while (!with[j].empty()) take(j, *with[j].begin()); gone[j] = 1; if (pace[j].most < pace[i].most) pace[i] = pace[j]; L[j] = Item(); } r.gen = gen++; L[i] = std::move(r); for (size_t j = 0; j < L.size(); ++j) if (j != i && !gone[j]) put(i, j); };
    for (size_t i = 0; i < L.size(); ++i) for (size_t j = i + 1; j < L.size(); ++j) put(i, j);
    while (!open.empty()) { const size_t i = open.begin()->i, j = open.begin()->j;
      // a solid that meets several others which meet nothing else (a plate and its hundreds of pins): those that would come next, one after the other, go into it in
      // one step. Only those that stand behind it, so that the faces, edges and vertices get the numbers they would get one by one. Refused: half as many, after some that come one by one
      // (1, 2, 4 .. of them: where it never works it costs little), and twice as many when it went well.
      // Alone comes also: the first one, where the solid has no tolerance yet (it gets one of the size of the two); the last one (after it the numbers are given anew: faces made one
      // leave gaps); what comes after the box has grown so far that it meets a solid it did not meet before (that one may be next);
      // and what comes after one that lies near a solid refused before (shy: with this one beside it, it may go in now);
      // and what may meet more than this solid by then, as others are still to be made one with each other (heap: the room those take in the end)
      if (!pace[i].alone && !bad[i] && !bad[j] && with[i].size() > 1 && std::max(o.bo.tol, L[i].s.tol) > 0 && std::all_of(with[i].begin(), with[i].end(), [&](size_t k) { return with[k].size() == 1; })) {
        std::vector<P> q; for (size_t k : with[i]) q.push_back(pair(i, k)); std::sort(q.begin(), q.end()); std::vector<size_t> l; const double tol = std::max(o.bo.tol, L[i].s.tol); Box all = L[i].b; std::vector<size_t> shy; std::vector<Box> far, heap; { std::vector<char> seen(gone); seen[i] = 1; for (size_t k : with[i]) seen[k] = 1; std::vector<size_t> lone; heaps(L, with, seen, heap, lone); far = heap; for (size_t k : lone) if (all.meets(L[k].b)) shy.push_back(k); else far.push_back(L[k].b); }
        for (const P& x : q) { if (x.i != i || bad[x.j] || (L[x.j].s.tol > tol && !(o.bo.tol > 0)) || std::any_of(far.begin(), far.end(), [&](const Box& b) { return all.meets(b); }) || std::any_of(heap.begin(), heap.end(), [&](const Box& b) { return L[x.j].b.meets(b); })) break; l.push_back(x.j); all.add(L[x.j].b.lo); all.add(L[x.j].b.hi); if (std::any_of(shy.begin(), shy.end(), [&](size_t k) { return L[k].b.meets(L[x.j].b); })) break; }
        size_t last = L.size(); if (l.size() == with[i].size()) { last = l.back(); l.pop_back(); } if (l.size() > pace[i].most) { last = l[pace[i].most]; l.resize(pace[i].most); }
        if (l.size() > 1) { bool ok = false; const size_t many = l.size(); if (apart(L, l, tol)) try { Item u; std::vector<int> parts; for (size_t k : l) { parts.insert(parts.end(), L[k].s.f.size(), parts.empty() ? 0 : parts.back() + 1); u.s = u.s.f.empty() ? L[k].s : beside(std::move(u.s), L[k].s); u.v += L[k].v; } Item x = step(L[i], u, Op::Union, &parts);
          // (the box of a face is not tight: with what was made, it may reach a solid that none of these does, and that one would have come in between)
          Box these = L[i].b; for (size_t k : l) { these.add(L[k].b.lo); these.add(L[k].b.hi); } for (const Box& b : far) if (x.b.meets(b) && !these.meets(b)) throw FastError("parts", "the order of the solids is not told");
          // (numbers with gaps last only until the next step. That has to be one, not a solid laid beside)
          if (!inOrder(x.s)) { if (last == L.size()) throw FastError("parts", "the order of the edges and vertices is not told"); Item y = step(x, L[last], Op::Union); if (y.s.e.size() == x.s.e.size() + L[last].s.e.size() && y.s.v.size() == x.s.v.size() + L[last].s.v.size()) throw FastError("parts", "the order of the edges and vertices is not told"); x = std::move(y); l.push_back(last); }
          made(i, l, std::move(x)); ok = true; } catch (const FastError&) { ++m.putOff; } if (ok) { if (pace[i].most < L.size()) pace[i].most *= 2; continue; } pace[i].most = std::max<size_t>(2, many / 2); pace[i].alone = pace[i].wait; pace[i].wait *= 2; } }
      for (size_t k : {i, j}) if (pace[k].alone) --pace[k].alone;
      try { made(i, {j}, step(L[i], L[j], Op::Union)); } catch (const FastError& e) { bad[L[i].s.f.size() < L[j].s.f.size() ? i : j] = 1; no.insert({{std::min(L[i].gen, L[j].gen), std::max(L[i].gen, L[j].gen)}, e}); ++m.putOff; take(i, j); } }
    { size_t n = 0; for (size_t i = 0; i < L.size(); ++i) if (!gone[i]) { if (n != i) L[n] = std::move(L[i]); ++n; } L.resize(n); }
    // what is left over: pairs that were refused and did not change since. Both stay when they only touch.
    for (const Item& a : L) for (const Item& b : L) { if (a.gen >= b.gen) continue; const auto it = no.find({a.gen, b.gen}); if (it == no.end()) continue; bool touch = false;
      if (it->second.kind == "config") { try { touch = fastBoolean(a.s, b.s, Op::Intersection, o.bo).f.empty(); } catch (const FastError&) {} } if (!touch) throw it->second; ++m.touching; }
    return L; }

  // a - t (op Difference), a n t (Intersection), one after the other. all: every t has to be used (the ones apart from a too)
  Item fold(Item a, std::vector<Item> T, Op op) {
    if (op == Op::Difference) {  // tools apart from each other: one step
      std::vector<Item> near; for (Item& t : T) if (t.b.meets(a.b)) near.push_back(std::move(t)); T = std::move(near);
      std::vector<std::vector<size_t>> lay; for (size_t i = 0; i < T.size(); ++i) { bool put = false; for (auto& l : lay) { bool ok = true; for (size_t j : l) if (T[i].b.meets(T[j].b)) { ok = false; break; } if (ok) { l.push_back(i); put = true; break; } } if (!put) lay.push_back({i}); }
      std::vector<Item> rest; for (const auto& l : lay) { if (l.size() < 2) { rest.push_back(std::move(T[l[0]])); continue; } if (a.s.f.empty()) return a;
        Item u; u.s = T[l[0]].s; u.v = T[l[0]].v; u.b = T[l[0]].b; for (size_t i = 1; i < l.size(); ++i) { u.s = beside(std::move(u.s), T[l[i]].s); u.v += T[l[i]].v; u.b.add(T[l[i]].b.lo); u.b.add(T[l[i]].b.hi); }
        try { a = step(a, u, op); } catch (const FastError&) { ++m.putOff; for (size_t i : l) rest.push_back(std::move(T[i])); } }
      T = std::move(rest); }
    while (!T.empty()) { if (a.s.f.empty()) return a; bool any = false; FastError last("near", "no step"); std::vector<Item> later;
      for (Item& t : T) { if (a.s.f.empty()) return a; try { a = step(a, t, op); any = true; } catch (const FastError& e) { last = e; ++m.putOff; later.push_back(std::move(t)); } }
      T = std::move(later); if (T.empty()) break; if (any) continue;
      if (T.size() < 2) throw last;
      // together they may be fine where each alone is not: the tools (of a cut: their common part) made one
      if (op == Op::Difference) { std::vector<Item> U = unite(T); if (U.size() >= T.size()) throw last; T = std::move(U); }
      else { bool met = false; for (size_t i = 0; i < T.size() && !met; ++i) for (size_t j = i + 1; j < T.size() && !met; ++j) { try { Item c = step(T[i], T[j], Op::Intersection); if (c.s.f.empty()) return c; T.erase(T.begin() + (long long)j); T[i] = std::move(c); met = true; } catch (const FastError&) {} } if (!met) throw last; } }
    return a; } };

inline std::vector<Item> items(const std::vector<Solid>& S) { std::vector<Item> L; for (const Solid& s : S) if (!s.f.empty()) L.push_back(item(s)); return L; }

// refused: once more with the solids the other way round, then without making faces one on the way
template <class F> Many tries(const std::vector<Solid>& S, const ManyOptions& o, F f) {
  try { return f(S, o); } catch (const FastError& e) { if (S.size() < 2) throw; const std::vector<Solid> back(S.rbegin(), S.rend()); try { return f(back, o); } catch (const FastError&) {} if (o.bo.merge > 0) { ManyOptions p = o; p.bo.merge = 0; try { return f(S, p); } catch (const FastError&) {} } throw e; } }

}  // namespace fmany

inline Many uniteMany(const std::vector<Solid>& S, const ManyOptions& o = {}) {
  return fmany::tries(S, o, [](const std::vector<Solid>& L, const ManyOptions& w) { fmany::Run r; r.o = w; for (fmany::Item& i : r.unite(fmany::items(L))) r.m.s.push_back(std::move(i.s)); return r.m; }); }

inline Many commonMany(const std::vector<Solid>& S, const ManyOptions& o = {}) {
  for (const Solid& s : S) if (s.f.empty()) return {}; if (S.empty()) return {};
  return fmany::tries(S, o, [](const std::vector<Solid>& T, const ManyOptions& w) { fmany::Run r; r.o = w; std::vector<fmany::Item> L = fmany::items(T); fmany::Item a = std::move(L[0]); L.erase(L.begin());
    a = r.fold(std::move(a), std::move(L), Op::Intersection); if (!a.s.f.empty()) r.m.s.push_back(std::move(a.s)); return r.m; }); }

inline Many subtractMany(const Solid& A, const std::vector<Solid>& T, const ManyOptions& o = {}) {
  if (A.f.empty()) return {};
  return fmany::tries(T, o, [&A](const std::vector<Solid>& L, const ManyOptions& w) { fmany::Run r; r.o = w; fmany::Item a = r.fold(fmany::item(A), fmany::items(L), Op::Difference); if (!a.s.f.empty()) r.m.s.push_back(std::move(a.s)); return r.m; }); }

inline Many cutMany(const Solid& A, const std::vector<Solid>& T, const ManyOptions& o = {}) {
  if (A.f.empty()) return {};
  return fmany::tries(T, o, [&A](const std::vector<Solid>& Q, const ManyOptions& w) { fmany::Run r; r.o = w; const fmany::Item a = fmany::item(A); std::vector<fmany::Item> L;
    for (fmany::Item& t : r.unite(fmany::items(Q))) { if (!t.b.meets(a.b)) continue; fmany::Item c = r.step(a, t, Op::Intersection); if (!c.s.f.empty()) L.push_back(std::move(c)); }
    for (fmany::Item& i : r.unite(std::move(L))) r.m.s.push_back(std::move(i.s)); return r.m; }); }

}  // namespace fb
