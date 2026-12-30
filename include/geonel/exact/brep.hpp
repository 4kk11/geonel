// brep.hpp — planar-face B-rep solids with exact, topology-first Booleans.
//
// Guarantees (for closed, planar-face input solids):
//   * every geometric decision is exact (interval filter -> rational fallback)
//   * the result is a closed B-rep with maximal faces, inner loops (holes),
//     cavities (multiple shells) and non-manifold contacts represented as-is
//   * all result vertices are exact rationals; chained Booleans never drift
//   * every result face reports which input faces it came from (lineage)
//   * failures are structured exceptions (BoolError), never a broken solid
#pragma once
#include "num.hpp"
#include <array>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

namespace geonel::exact {

// ---------------------------------------------------------------- vectors
struct V3 {
  std::array<Q, 3> c;
  V3() {}
  V3(Q x, Q y, Q z) : c{std::move(x), std::move(y), std::move(z)} {}
  Q& operator[](int i) { return c[i]; }
  const Q& operator[](int i) const { return c[i]; }
};
inline V3 operator+(const V3& a, const V3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline V3 operator-(const V3& a, const V3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline V3 operator*(const V3& a, const Q& s) { return {a[0] * s, a[1] * s, a[2] * s}; }
inline Q dot(const V3& a, const V3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline V3 cross(const V3& a, const V3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
inline int cmpV(const V3& a, const V3& b) {
  for (int i = 0; i < 3; ++i) { int c = cmp(a[i], b[i]); if (c) return c; }
  return 0;
}
struct V3Less { bool operator()(const V3& a, const V3& b) const { return cmpV(a, b) < 0; } };
inline bool isZero(const V3& a) { return a[0].sign() == 0 && a[1].sign() == 0 && a[2].sign() == 0; }

// sign of n.p - d, filtered
inline int sideSign(const V3& n, const Q& d, const V3& p) {
  Iv r = iv(n[0]) * iv(p[0]) + iv(n[1]) * iv(p[1]) + iv(n[2]) * iv(p[2]) - iv(d);
  int s = sgn(r);
  if (s != 2) { ++g_pred.fast; return s; }
  ++g_pred.exact;
  return (dot(n, p) - d).sign();
}

// ---------------------------------------------------------------- B-rep
struct Plane { V3 n; Q d; };  // n.x = d, n points out of the solid

struct Origin {  // lineage: which input face a result face came from
  int solid = 0, face = 0;
  bool flipped = false;  // true if the input face's normal is opposite
  bool operator<(const Origin& o) const { return std::tie(solid, face, flipped) < std::tie(o.solid, o.face, o.flipped); }
};

struct Loop { std::vector<int> v; };
struct Face {
  Plane pl;
  std::vector<Loop> loops;      // loops[0] outer (CCW seen from outside), others holes (CW)
  std::vector<Origin> origins;  // filled by boolean()
};
struct Solid {
  std::vector<V3> verts;
  std::vector<Face> faces;
};

struct BoolError : std::runtime_error {
  std::string stage;
  BoolError(std::string st, const std::string& msg) : std::runtime_error(st + ": " + msg), stage(std::move(st)) {}
};

// Adds a face; computes its plane exactly and verifies planarity.
inline void addFace(Solid& s, const std::vector<std::vector<int>>& loops) {
  if (loops.empty() || loops[0].size() < 3) throw BoolError("input", "face needs an outer loop of >= 3 vertices");
  Face f; V3 n; const auto& L = loops[0];
  for (size_t a = 0; a < L.size(); ++a) n = n + cross(s.verts[L[a]], s.verts[L[(a + 1) % L.size()]]);
  if (isZero(n)) throw BoolError("input", "degenerate face (zero area)");
  f.pl.n = n; f.pl.d = dot(n, s.verts[L[0]]);
  for (const auto& l : loops) {
    for (int v : l) if (dot(n, s.verts[v]) != f.pl.d) throw BoolError("input", "face is not planar");
    f.loops.push_back(Loop{l});
  }
  s.faces.push_back(std::move(f));
}

// ---------------------------------------------------------------- topology report
struct Topo {
  size_t V = 0, E = 0, F = 0, R = 0, S = 0;  // R = rings (inner loops), S = shells
  bool closed = false;    // every edge used equally in both directions
  bool manifold = false;  // every edge used exactly twice and every vertex has one fan
  long long genus = -1;        // valid when manifold: sum over shells
  std::vector<std::array<int, 2>> edges;
};

inline Topo analyze(const Solid& s) {
  Topo t; t.F = s.faces.size();
  std::map<std::pair<int, int>, std::array<int, 3>> em;  // -> fwd, bwd, first face
  std::vector<int> uf(s.faces.size());
  for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  std::vector<char> used(s.verts.size(), 0);
  for (size_t fi = 0; fi < s.faces.size(); ++fi) {
    t.R += s.faces[fi].loops.size() - 1;
    for (const auto& l : s.faces[fi].loops)
      for (size_t a = 0; a < l.v.size(); ++a) {
        int x = l.v[a], y = l.v[(a + 1) % l.v.size()];
        used[x] = 1;
        std::pair<int, int> key = std::minmax(x, y);
        auto it = em.find(key);
        if (it == em.end()) it = em.emplace(key, std::array<int, 3>{0, 0, (int)fi}).first;
        else uf[find((int)fi)] = find(it->second[2]);
        ++it->second[x < y ? 0 : 1];
      }
  }
  t.E = em.size(); t.closed = true; bool edgeManifold = true;
  for (auto& [k, c] : em) {
    t.edges.push_back({k.first, k.second});
    if (c[0] != c[1]) t.closed = false;
    if (c[0] != 1 || c[1] != 1) edgeManifold = false;
  }
  for (char u : used) t.V += u;
  for (size_t i = 0; i < uf.size(); ++i) if (find((int)i) == (int)i) ++t.S;
  // vertex fans: corners at a vertex are connected when they share an edge
  bool vertexManifold = true;
  {
    std::vector<int> cuf; std::map<std::pair<int, int>, int> firstCorner;  // (v, other) -> corner
    std::vector<int> cornerVert;
    auto cfind = [&](int x) { while (cuf[x] != x) x = cuf[x] = cuf[cuf[x]]; return x; };
    for (const auto& f : s.faces)
      for (const auto& l : f.loops)
        for (size_t a = 0; a < l.v.size(); ++a) {
          int v = l.v[a], p = l.v[(a + l.v.size() - 1) % l.v.size()], nx = l.v[(a + 1) % l.v.size()];
          int id = (int)cuf.size(); cuf.push_back(id); cornerVert.push_back(v);
          for (int o : {p, nx}) {
            auto it = firstCorner.find({v, o});
            if (it == firstCorner.end()) firstCorner[{v, o}] = id;
            else cuf[cfind(id)] = cfind(it->second);
          }
        }
    std::map<int, int> comps;
    for (size_t i = 0; i < cuf.size(); ++i) if (cfind((int)i) == (int)i) ++comps[cornerVert[i]];
    for (auto& [v, c] : comps) if (c != 1) vertexManifold = false;
  }
  t.manifold = t.closed && edgeManifold && vertexManifold;
  if (t.manifold) {
    long long chi = (long long)t.V - (long long)t.E + (long long)t.F - (long long)t.R;
    t.genus = (long long)t.S - chi / 2;
  }
  return t;
}

// Exact signed volume (divergence theorem). Positive for outward-oriented solids.
inline Q volume(const Solid& s) {
  Q sum;
  for (const auto& f : s.faces)
    for (const auto& l : f.loops)
      for (size_t a = 1; a + 1 < l.v.size(); ++a)
        sum = sum + dot(s.verts[l.v[0]], cross(s.verts[l.v[a]], s.verts[l.v[a + 1]]));
  return sum / Q(6);
}

// ---------------------------------------------------------------- point location
namespace detail {

struct FInfo {
  const Solid* s; int fi; int i, j, k;  // k = dropped axis
  std::vector<std::pair<int, int>> edges;
  double blo[3], bhi[3];
};

// even-odd step for one edge; returns false if p lies ON the edge
inline bool pipEdge(const Q& ax, const Q& ay, const Q& bx, const Q& by, const Q& px, const Q& py, bool& in) {
  int ca = cmp(ay, py), cb = cmp(by, py);
  if ((ca > 0 && cb > 0) || (ca < 0 && cb < 0)) return true;
  int s = orient2d(ax, ay, bx, by, px, py);
  if (s == 0) {
    if (cmp(ax, px) * cmp(bx, px) <= 0) return false;
    return true;
  }
  if ((ca > 0) != (cb > 0)) { bool upw = cb > 0; if (upw == (s > 0)) in = !in; }
  return true;
}

// -1 outside, 0 on boundary, +1 inside; p must lie on the face's plane
inline int locate(const V3& p, const FInfo& f) {
  for (int c : {f.i, f.j}) if (p[c].hi < f.blo[c] || p[c].lo > f.bhi[c]) return -1;
  const auto& vs = f.s->verts; bool in = false;
  for (auto [ia, ib] : f.edges)
    if (!pipEdge(vs[ia][f.i], vs[ia][f.j], vs[ib][f.i], vs[ib][f.j], p[f.i], p[f.j], in)) return 0;
  return in ? 1 : -1;
}

// Axis-aligned bounding-box tree over the faces of a solid (conservative, in doubles).
struct Bvh {
  struct Node { double lo[3], hi[3]; int l = -1, r = -1, first = 0, count = 0; };
  std::vector<Node> nodes; std::vector<int> items;
  void build(const std::vector<FInfo>& f) {
    nodes.clear(); items.resize(f.size());
    for (size_t a = 0; a < f.size(); ++a) items[a] = (int)a;
    if (!f.empty()) rec(f, 0, (int)f.size());
  }
  template <class F> void queryBox(const double* lo, const double* hi, F&& cb) const {
    if (nodes.empty()) return;
    std::vector<int> st{0};
    while (!st.empty()) {
      const Node& n = nodes[st.back()]; st.pop_back();
      bool ov = true;
      for (int c = 0; c < 3; ++c) if (n.hi[c] < lo[c] || n.lo[c] > hi[c]) ov = false;
      if (!ov) continue;
      if (n.l < 0) { for (int a = 0; a < n.count; ++a) cb(items[n.first + a]); }
      else { st.push_back(n.l); st.push_back(n.r); }
    }
  }
  // cb(item) returns false to stop the traversal
  template <class F> void queryRay(const V3& p, const int* d, F&& cb) const {
    if (nodes.empty()) return;
    double plo[3], phi[3]; bool finite = true;
    for (int c = 0; c < 3; ++c) { plo[c] = p[c].lo; phi[c] = p[c].hi; finite = finite && std::isfinite(plo[c]) && std::isfinite(phi[c]); }
    std::vector<int> st{0};
    while (!st.empty()) {
      const Node& n = nodes[st.back()]; st.pop_back();
      if (finite) {
        double t0 = 0, t1 = std::numeric_limits<double>::infinity();
        for (int c = 0; c < 3; ++c) {
          double a, b;
          if (d[c] > 0) { a = (n.lo[c] - phi[c]) / d[c]; b = (n.hi[c] - plo[c]) / d[c]; }
          else { a = (n.hi[c] - plo[c]) / d[c]; b = (n.lo[c] - phi[c]) / d[c]; }
          a -= std::fabs(a) * 1e-12 + 1e-300; b += std::fabs(b) * 1e-12 + 1e-300;
          if (a > t0) t0 = a;
          if (b < t1) t1 = b;
        }
        if (!(t0 <= t1)) continue;
      }
      if (n.l < 0) { for (int a = 0; a < n.count; ++a) if (!cb(items[n.first + a])) return; }
      else { st.push_back(n.l); st.push_back(n.r); }
    }
  }
 private:
  int rec(const std::vector<FInfo>& f, int b, int e) {
    int id = (int)nodes.size(); nodes.emplace_back();
    Node n;
    for (int c = 0; c < 3; ++c) { n.lo[c] = 1e300; n.hi[c] = -1e300; }
    for (int a = b; a < e; ++a)
      for (int c = 0; c < 3; ++c) { n.lo[c] = std::min(n.lo[c], f[items[a]].blo[c]); n.hi[c] = std::max(n.hi[c], f[items[a]].bhi[c]); }
    if (e - b <= 4) { n.first = b; n.count = e - b; nodes[id] = n; return id; }
    int ax = 0; for (int c = 1; c < 3; ++c) if (n.hi[c] - n.lo[c] > n.hi[ax] - n.lo[ax]) ax = c;
    int mid = (b + e) / 2;
    std::nth_element(items.begin() + b, items.begin() + mid, items.begin() + e,
                     [&](int x, int y) { return f[x].blo[ax] + f[x].bhi[ax] < f[y].blo[ax] + f[y].bhi[ax]; });
    int l = rec(f, b, mid), r = rec(f, mid, e);
    n.l = l; n.r = r; nodes[id] = n; return id;
  }
};

inline std::array<int, 3> rayDir(int di) {  // deterministic generic directions
  uint32_t x = 0x9E3779B9u * (uint32_t)(di + 1) + 12345u;
  std::array<int, 3> d;
  for (int c = 0; c < 3; ++c) {
    x = x * 1664525u + 1013904223u;
    d[c] = (int)((x >> 8) % 1987) - 993;
    if (d[c] == 0) d[c] = 997;
  }
  return d;
}

}  // namespace detail

// Exact point-in-solid classification for a closed planar-face solid.
class SolidLocator {
 public:
  explicit SolidLocator(const Solid& s) : s_(&s) {
    for (int c = 0; c < 3; ++c) { lo_[c] = 1e300; hi_[c] = -1e300; }
    for (size_t fi = 0; fi < s.faces.size(); ++fi) {
      detail::FInfo f; f.s = &s; f.fi = (int)fi;
      const V3& n = s.faces[fi].pl.n; int k = -1; double best = -1;
      for (int c = 0; c < 3; ++c)
        if (n[c].sign() != 0) { double m = std::max(std::fabs(n[c].lo), std::fabs(n[c].hi)); if (m > best) { best = m; k = c; } }
      f.k = k; f.i = (k + 1) % 3; f.j = (k + 2) % 3;
      for (int c = 0; c < 3; ++c) { f.blo[c] = 1e300; f.bhi[c] = -1e300; }
      for (const auto& l : s.faces[fi].loops)
        for (size_t a = 0; a < l.v.size(); ++a) {
          int x = l.v[a], y = l.v[(a + 1) % l.v.size()];
          if (x == y) throw BoolError("input", "zero-length edge");
          f.edges.push_back({x, y});
          for (int c = 0; c < 3; ++c) {
            f.blo[c] = std::min(f.blo[c], s.verts[x][c].lo); f.bhi[c] = std::max(f.bhi[c], s.verts[x][c].hi);
          }
        }
      for (int c = 0; c < 3; ++c) { lo_[c] = std::min(lo_[c], f.blo[c]); hi_[c] = std::max(hi_[c], f.bhi[c]); }
      f_.push_back(std::move(f));
    }
    bvh_.build(f_);
  }
  const std::vector<detail::FInfo>& faces() const { return f_; }
  const detail::Bvh& bvh() const { return bvh_; }

  // Precondition: p is not on the boundary.
  bool inside(const V3& p) {
    for (int c = 0; c < 3; ++c) if (p[c].hi < lo_[c] || p[c].lo > hi_[c]) return false;
    for (int di = 0; di < 64; ++di) {
      ensureDir(di);
      const auto& dv = dirs_[di]; const auto& den = den_[di];
      bool in = false, degenerate = false;
      bvh_.queryRay(p, dirsI_[di].data(), [&](int fidx) {
        const auto& f = f_[fidx];
        const Plane& pl = s_->faces[f.fi].pl;
        int sd = den[f.fi].sign();
        if (sd == 0) {
          if (sideSign(pl.n, pl.d, p) == 0) { degenerate = true; return false; }
          return true;
        }
        Iv num = iv(pl.d) - (iv(pl.n[0]) * iv(p[0]) + iv(pl.n[1]) * iv(p[1]) + iv(pl.n[2]) * iv(p[2]));
        int sn = sgn(num); Q numq; bool have = false;
        if (sn == 2) { ++g_pred.exact; numq = pl.d - dot(pl.n, p); sn = numq.sign(); have = true; }
        else ++g_pred.fast;
        if (sn * sd <= 0) return true;  // behind the ray origin, or origin on the plane
        if (!have) {
          Iv sI = num / iv(den[f.fi]);
          for (int c = 0; c < 3; ++c) {
            Iv h = iv(p[c]) + sI * iv(dv[c]);
            if (h.hi < f.blo[c] || h.lo > f.bhi[c]) return true;
          }
          numq = pl.d - dot(pl.n, p);
        }
        V3 h = p + dv * (numq / den[f.fi]);
        int loc = detail::locate(h, f);
        if (loc == 0) { degenerate = true; return false; }
        if (loc > 0) in = !in;
        return true;
      });
      if (!degenerate) return in;
    }
    throw BoolError("classify", "ray casting stayed degenerate for 64 directions");
  }

  // -1 outside, 0 on the boundary, +1 inside
  int classify(const V3& p) {
    for (const auto& f : f_) {
      const Plane& pl = s_->faces[f.fi].pl;
      if (sideSign(pl.n, pl.d, p) == 0 && detail::locate(p, f) >= 0) return 0;
    }
    return inside(p) ? 1 : -1;
  }

 private:
  const Solid* s_;
  std::vector<detail::FInfo> f_;
  double lo_[3], hi_[3];
  detail::Bvh bvh_;
  std::vector<V3> dirs_; std::vector<std::array<int, 3>> dirsI_;
  std::vector<std::vector<Q>> den_;
  void ensureDir(int di) {
    while ((int)dirs_.size() <= di) {
      auto d = detail::rayDir((int)dirs_.size());
      V3 dv{Q(d[0]), Q(d[1]), Q(d[2])};
      std::vector<Q> den;
      for (const auto& f : s_->faces) den.push_back(dot(f.pl.n, dv));
      dirs_.push_back(dv); dirsI_.push_back(d); den_.push_back(std::move(den));
    }
  }
};

// ---------------------------------------------------------------- boolean
enum class Op { Union, Intersection, Difference };

struct Tri { std::array<std::array<double, 3>, 3> p; int face; };

struct BoolReport {
  size_t planes = 0, segments = 0, slabs = 0, trapezoids = 0, cells = 0, rays = 0;
  PredStats pred;  // predicate evaluations during this operation
};

namespace detail {

struct PKey { V3 n; Q d; };
struct PKeyLess {
  bool operator()(const PKey& a, const PKey& b) const { int c = cmpV(a.n, b.n); return c ? c < 0 : cmp(a.d, b.d) < 0; }
};

class Booler {
 public:
  Booler(const Solid& A, const Solid& B, Op op) : op_(op), loc_{SolidLocator(A), SolidLocator(B)} { S_[0] = &A; S_[1] = &B; }

  Solid run(BoolReport* rep, std::vector<Tri>* tris) {
    PredStats before = g_pred;
    tris_ = tris;
    for (int si = 0; si < 2; ++si) {
      Topo t = analyze(*S_[si]);
      if (!t.closed) throw BoolError("input", std::string("solid ") + (si ? "B" : "A") + " is not closed");
    }
    std::map<PKey, std::vector<std::array<int, 3>>, PKeyLess> groups;
    for (int si = 0; si < 2; ++si)
      for (size_t fi = 0; fi < S_[si]->faces.size(); ++fi) {
        const Plane& pl = S_[si]->faces[fi].pl;
        int k0 = 0; while (pl.n[k0].sign() == 0) ++k0;
        Q inv = Q(1) / pl.n[k0];
        PKey key{pl.n * inv, pl.d * inv};
        groups[key].push_back({si, (int)fi, pl.n[k0].sign()});
      }
    for (auto& [key, mem] : groups) { ++rep_.planes; plane(key, mem); }
    cleanup();
    rep_.pred.fast = g_pred.fast - before.fast; rep_.pred.exact = g_pred.exact - before.exact;
    if (rep) *rep = rep_;
    return std::move(R_);
  }

 private:
  const Solid* S_[2]; Op op_;
  SolidLocator loc_[2];
  std::map<V3, int, V3Less> vmap_;
  Solid R_; BoolReport rep_; std::vector<Tri>* tris_ = nullptr;

  bool apply(bool a, bool b) const {
    switch (op_) { case Op::Union: return a || b; case Op::Intersection: return a && b; default: return a && !b; }
  }
  int vid(const V3& p) {
    auto it = vmap_.find(p);
    if (it != vmap_.end()) return it->second;
    int id = (int)R_.verts.size(); R_.verts.push_back(p); vmap_.emplace(p, id); return id;
  }

  struct Line { Q m, c; std::vector<std::pair<Q, Q>> spans; std::vector<std::pair<int, int>> idx; };
  struct Trap { int sel = 0; std::vector<Origin> org; Q su, sv; };
  struct BEdge { int a, b, trap; };
  struct LoopRec { std::vector<int> v; Q area2; int trap; };

  void plane(const PKey& key, const std::vector<std::array<int, 3>>& mem) {
    const V3& N = key.n; const Q& D = key.d;
    int k = -1; double best = -1;
    for (int c = 0; c < 3; ++c)
      if (N[c].sign() != 0) { double m = std::max(std::fabs(N[c].lo), std::fabs(N[c].hi)); if (m > best) { best = m; k = c; } }
    const int i = (k + 1) % 3, j = (k + 2) % 3, h = N[k].sign();

    // ---- 1. collect 3D segments lying in this plane
    std::vector<char> on[2];
    for (int si = 0; si < 2; ++si) on[si].assign(S_[si]->faces.size(), 0);
    for (auto& m : mem) on[m[0]][m[1]] = 1;
    std::vector<std::pair<V3, V3>> raw;
    for (auto& m : mem) {
      const auto& vs = S_[m[0]]->verts;
      for (auto [a, b] : loc_[m[0]].faces()[m[1]].edges) raw.push_back({vs[a], vs[b]});
    }
    double mlo[3] = {1e300, 1e300, 1e300}, mhi[3] = {-1e300, -1e300, -1e300};
    for (auto& m : mem) {
      const auto& f = loc_[m[0]].faces()[m[1]];
      for (int c = 0; c < 3; ++c) { mlo[c] = std::min(mlo[c], f.blo[c]); mhi[c] = std::max(mhi[c], f.bhi[c]); }
    }
    std::vector<V3> touch;
    for (int si = 0; si < 2; ++si) {
      const auto& vs = S_[si]->verts;
      std::map<int, int> side;
      auto sd = [&](int v) { auto it = side.find(v); if (it == side.end()) it = side.emplace(v, sideSign(N, D, vs[v])).first; return it->second; };
      // only faces whose box meets the box of the faces lying in this plane can matter
      loc_[si].bvh().queryBox(mlo, mhi, [&](int fidx) {
        const auto& f = loc_[si].faces()[fidx];
        if (on[si][f.fi]) return;
        std::vector<V3> pts;
        for (auto [a, b] : f.edges) {
          int sa = sd(a), sb = sd(b);
          if (sa == 0) pts.push_back(vs[a]);
          if (sb == 0) pts.push_back(vs[b]);
          if (sa * sb < 0) {
            Q na = dot(N, vs[a]), nb = dot(N, vs[b]);
            pts.push_back(vs[a] + (vs[b] - vs[a]) * ((D - na) / (nb - na)));
          }
        }
        if (pts.empty()) return;
        std::sort(pts.begin(), pts.end(), V3Less());
        pts.erase(std::unique(pts.begin(), pts.end(), [](const V3& a, const V3& b) { return cmpV(a, b) == 0; }), pts.end());
        // A face that meets this plane in a single point (a corner) adds no segment here. But that point can lie on an
        // edge of this plane's faces and be a corner of the result in another plane; then the edge must be cut there too.
        if (pts.size() == 1) touch.push_back(pts[0]);
        for (size_t c = 0; c + 1 < pts.size(); ++c) {
          V3 mid = (pts[c] + pts[c + 1]) * Q::half();
          if (locate(mid, f) >= 0) raw.push_back({pts[c], pts[c + 1]});
        }
      });
    }
    rep_.segments += raw.size();

    // ---- 2. shear so that no segment is vertical; build 2D lines with merged spans
    Q t;
    for (int tt = 0;; ++tt) {
      t = Q(tt); bool ok = true;
      for (auto& s : raw) if (s.first[i] + t * s.first[j] == s.second[i] + t * s.second[j]) { ok = false; break; }
      if (ok) break;
    }
    std::vector<Line> lines;
    {
      std::map<std::pair<Q, Q>, int> lineId;
      for (auto& s : raw) {
        Q au = s.first[i] + t * s.first[j], av = s.first[j], bu = s.second[i] + t * s.second[j], bv = s.second[j];
        if (bu < au) { std::swap(au, bu); std::swap(av, bv); }
        Q m = (bv - av) / (bu - au), c = av - m * au;
        auto it = lineId.find({m, c});
        if (it == lineId.end()) { it = lineId.emplace(std::make_pair(m, c), (int)lines.size()).first; lines.push_back(Line{m, c, {}, {}}); }
        lines[it->second].spans.push_back({au, bu});
      }
    }
    std::vector<Q> ev;
    for (auto& L : lines) {
      std::sort(L.spans.begin(), L.spans.end(), [](auto& a, auto& b) { return a.first < b.first; });
      std::vector<std::pair<Q, Q>> mg;
      for (auto& s : L.spans) {
        if (!mg.empty() && s.first <= mg.back().second) { if (s.second > mg.back().second) mg.back().second = s.second; }
        else mg.push_back(s);
      }
      L.spans = std::move(mg);
      for (auto& s : L.spans) { ev.push_back(s.first); ev.push_back(s.second); }
    }
    // crossings between lines, restricted to their spans
    auto maybeIn = [](const Iv& x, const Line& L) {
      for (auto& s : L.spans) if (!(x.hi < s.first.lo || x.lo > s.second.hi)) return true;
      return false;
    };
    auto exactIn = [](const Q& x, const Line& L) {
      for (auto& s : L.spans) if (x >= s.first && x <= s.second) return true;
      return false;
    };
    for (size_t a = 0; a < lines.size(); ++a)
      for (size_t b = a + 1; b < lines.size(); ++b) {
        Iv dm = iv(lines[a].m) - iv(lines[b].m);
        if (sgn(dm) != 2) {
          Iv x = (iv(lines[b].c) - iv(lines[a].c)) / dm;
          if (!maybeIn(x, lines[a]) || !maybeIn(x, lines[b])) continue;
        }
        if (lines[a].m == lines[b].m) continue;  // parallel
        Q x = (lines[b].c - lines[a].c) / (lines[a].m - lines[b].m);
        if (exactIn(x, lines[a]) && exactIn(x, lines[b])) ev.push_back(x);
      }
    if (!ev.empty()) for (const V3& p : touch) ev.push_back(p[i] + t * p[j]);
    std::sort(ev.begin(), ev.end());
    ev.erase(std::unique(ev.begin(), ev.end()), ev.end());
    if (ev.size() < 2) return;
    const size_t nslab = ev.size() - 1;
    std::vector<std::vector<int>> slabLines(nslab);
    for (size_t li = 0; li < lines.size(); ++li)
      for (auto& s : lines[li].spans) {
        int ia = (int)(std::lower_bound(ev.begin(), ev.end(), s.first) - ev.begin());
        int ib = (int)(std::lower_bound(ev.begin(), ev.end(), s.second) - ev.begin());
        for (int e = ia; e < ib; ++e) slabLines[e].push_back((int)li);
      }
    rep_.slabs += nslab;

    // ---- 3. slab decomposition, classification of trapezoids, boundary pieces
    auto to3 = [&](const Q& u, const Q& v) {
      V3 p; p[j] = v; p[i] = u - t * v; p[k] = (D - N[i] * p[i] - N[j] * p[j]) / N[k]; return p;
    };
    std::map<std::pair<int, int>, Q> evc;  // exact v of a line at an event
    auto epV = [&](int line, int e) -> const Q& {
      auto it = evc.find({line, e});
      if (it == evc.end()) it = evc.emplace(std::make_pair(line, e), lines[line].m * ev[e] + lines[line].c).first;
      return it->second;
    };
    struct EP { V3 p; int id = -1; };
    std::map<std::pair<int, int>, EP> epc;
    auto endpoint = [&](int line, int e) -> EP& {
      auto it = epc.find({line, e});
      if (it == epc.end()) { EP x; x.p = to3(ev[e], epV(line, e)); it = epc.emplace(std::make_pair(line, e), std::move(x)).first; }
      return it->second;
    };
    std::map<int, std::pair<Q, Q>> uv;  // result vertex id -> (u,v) in this plane
    auto epId = [&](int line, int e) {
      EP& x = endpoint(line, e);
      if (x.id < 0) { x.id = vid(x.p); uv[x.id] = {ev[e], epV(line, e)}; }
      return x.id;
    };
    std::vector<Trap> traps;   // one record per selected cell
    std::vector<BEdge> be[2];  // [0]: faces with normal +N, [1]: normal -N

    // 3a. sort the lines inside every slab
    std::vector<Q> um(nslab); std::vector<int> base(nslab + 1, 0);
    std::vector<Iv> vI(lines.size()); std::vector<Q> vX(lines.size()); std::vector<int> vStamp(lines.size(), -1);
    for (size_t s = 0; s < nslab; ++s) {
      auto& act = slabLines[s];
      base[s + 1] = base[s] + (act.size() >= 2 ? (int)act.size() - 1 : 0);
      if (act.size() < 2) continue;
      if (!pickBetween(ev[s].hi, ev[s + 1].lo, um[s])) um[s] = (ev[s] + ev[s + 1]) * Q::half();
      for (int l : act) vI[l] = iv(lines[l].m) * iv(um[s]) + iv(lines[l].c);
      std::sort(act.begin(), act.end(), [&](int a, int b) {
        if (a == b) return false;
        if (vI[a].hi < vI[b].lo) return true;
        if (vI[a].lo > vI[b].hi) return false;
        for (int l : {a, b}) if (vStamp[l] != (int)s) { vX[l] = lines[l].m * um[s] + lines[l].c; vStamp[l] = (int)s; }
        return vX[a] < vX[b];
      });
    }
    // 3b. trapezoids that touch across a slab wall belong to the same arrangement
    //     cell (walls are artificial), so they share one classification
    const int ngap = base[nslab];
    rep_.trapezoids += ngap;
    std::vector<int> cuf(ngap);
    for (int a = 0; a < ngap; ++a) cuf[a] = a;
    auto cfind = [&](int x) { while (cuf[x] != x) x = cuf[x] = cuf[cuf[x]]; return x; };
    for (size_t s = 0; s + 1 < nslab; ++s) {
      const auto& L = slabLines[s]; const auto& Rr = slabLines[s + 1];
      if (L.size() < 2 || Rr.size() < 2) continue;
      const int e = (int)s + 1;
      for (int l : L) vI[l] = iv(lines[l].m) * iv(ev[e]) + iv(lines[l].c);
      for (int l : Rr) vI[l] = iv(lines[l].m) * iv(ev[e]) + iv(lines[l].c);
      auto cmpW = [&](int a, int b) {
        if (a == b) return 0;
        if (vI[a].hi < vI[b].lo) return -1;
        if (vI[a].lo > vI[b].hi) return 1;
        return cmp(epV(a, e), epV(b, e));
      };
      size_t g = 0, g2 = 0;
      while (g + 1 < L.size() && g2 + 1 < Rr.size()) {
        int loLine = cmpW(L[g], Rr[g2]) >= 0 ? L[g] : Rr[g2];
        int hc = cmpW(L[g + 1], Rr[g2 + 1]);
        int hiLine = hc <= 0 ? L[g + 1] : Rr[g2 + 1];
        if (cmpW(loLine, hiLine) < 0) cuf[cfind(base[s] + (int)g)] = cfind(base[s + 1] + (int)g2);
        if (hc <= 0) ++g;
        if (hc >= 0) ++g2;
      }
    }
    // 3c. classify one sample point per cell
    std::vector<int> cellTrap(ngap, -1);
    for (size_t s = 0; s < nslab; ++s) {
      const auto& act = slabLines[s];
      for (size_t g = 0; g + 1 < act.size(); ++g) {
        int id = base[s] + (int)g;
        if (cfind(id) != id) continue;
        ++rep_.cells;
        Iv lo = iv(lines[act[g]].m) * iv(um[s]) + iv(lines[act[g]].c), hi = iv(lines[act[g + 1]].m) * iv(um[s]) + iv(lines[act[g + 1]].c);
        Q sv;
        if (!pickBetween(lo.hi, hi.lo, sv))
          sv = (lines[act[g]].m * um[s] + lines[act[g]].c + lines[act[g + 1]].m * um[s] + lines[act[g + 1]].c) * Q::half();
        Trap tr; tr.su = um[s]; tr.sv = sv;
        classify(to3(um[s], sv), mem, tr);
        if (tr.sel != 0) { cellTrap[id] = (int)traps.size(); traps.push_back(std::move(tr)); }
      }
    }
    // 3d. boundary pieces (and optional tessellation)
    for (size_t s = 0; s < nslab; ++s) {
      const auto& act = slabLines[s];
      const size_t n = act.size();
      if (n < 2) continue;
      auto gapTrap = [&](long long g) { return (g < 0 || g >= (long long)n - 1) ? -1 : cellTrap[cfind(base[s] + (int)g)]; };
      auto selOf = [&](long long g) { int t2 = gapTrap(g); return t2 < 0 ? 0 : traps[t2].sel; };
      for (size_t g = 0; g < n; ++g) {
        int below = selOf((long long)g - 1), above = selOf((long long)g);
        for (int sg : {1, -1}) {
          bool ia = above == sg, ib = below == sg;
          if (ia == ib) continue;
          int v0 = epId(act[g], (int)s), v1 = epId(act[g], (int)s + 1);
          int dir = (ia ? 1 : -1) * h * sg;
          int tr = ia ? gapTrap((long long)g) : gapTrap((long long)g - 1);
          be[sg > 0 ? 0 : 1].push_back(dir > 0 ? BEdge{v0, v1, tr} : BEdge{v1, v0, tr});
        }
      }
      if (tris_) {
        for (size_t g = 0; g + 1 < n; ++g) {
          int gt = gapTrap((long long)g);
          if (gt < 0) continue;
          int sg = traps[gt].sel;
          const V3* q[4] = {&endpoint(act[g], (int)s).p, &endpoint(act[g], (int)s + 1).p,
                            &endpoint(act[g + 1], (int)s + 1).p, &endpoint(act[g + 1], (int)s).p};
          if (h * sg < 0) std::swap(q[1], q[3]);
          for (int tix = 0; tix < 2; ++tix) {
            const V3* a = q[0]; const V3* b = q[1 + tix]; const V3* c = q[2 + tix];
            if (cmpV(*a, *b) == 0 || cmpV(*b, *c) == 0 || cmpV(*a, *c) == 0) continue;
            Tri T; T.face = gt;
            const V3* tv[3] = {a, b, c};
            for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) T.p[x][y] = (*tv[x])[y].toDouble();
            pendingTris_.push_back(T);
          }
        }
      }
    }

    // ---- 4. trace loops, nest holes, emit faces with lineage
    std::vector<int> trapFace(traps.size(), -1);
    for (int side = 0; side < 2; ++side) {
      const int sg = side == 0 ? 1 : -1, sgn2 = h * sg;  // sgn2: +1 if (u,v) is CCW seen from the face normal
      auto& E = be[side];
      if (E.empty()) continue;
      std::map<int, std::vector<int>> out;
      for (size_t e = 0; e < E.size(); ++e) out[E[e].a].push_back((int)e);
      auto O = [&](int o, int p, int q) {
        const auto& a = uv[o]; const auto& b = uv[p]; const auto& c = uv[q];
        return sgn2 * orient2d(a.first, a.second, b.first, b.second, c.first, c.second);
      };
      std::vector<char> used(E.size(), 0);
      std::vector<LoopRec> loops;
      for (size_t e0 = 0; e0 < E.size(); ++e0) {
        if (used[e0]) continue;
        LoopRec L; L.trap = E[e0].trap; int e = (int)e0; size_t guard = 0;
        do {
          if (used[e] || ++guard > E.size()) throw BoolError("topology", "loop tracing failed");
          used[e] = 1; L.v.push_back(E[e].a);
          int a = E[e].a, b = E[e].b, bestE = -1, bestCls = -1;
          for (int c : out[b]) {
            int w = E[c].b, cr = O(b, a, w), cls;
            if (cr > 0) cls = 1; else if (cr < 0) cls = 3;
            else {
              const auto& pa = uv[a]; const auto& pb = uv[b]; const auto& pw = uv[w];
              Q dt = (pa.first - pb.first) * (pw.first - pb.first) + (pa.second - pb.second) * (pw.second - pb.second);
              cls = dt.sign() > 0 ? 0 : 2;
            }
            if (bestE < 0 || cls > bestCls || (cls == bestCls && O(b, E[bestE].b, w) > 0)) { bestE = c; bestCls = cls; }
          }
          if (bestE < 0 || bestCls == 0) throw BoolError("topology", "open boundary while tracing a loop");
          e = bestE;
        } while (e != (int)e0);
        Q a2;
        for (size_t x = 0; x < L.v.size(); ++x) {
          const auto& p = uv[L.v[x]]; const auto& q = uv[L.v[(x + 1) % L.v.size()]];
          a2 = a2 + (p.first * q.second - q.first * p.second);
        }
        L.area2 = sgn2 > 0 ? a2 : -a2;
        loops.push_back(std::move(L));
      }
      std::vector<int> outers;
      for (size_t l = 0; l < loops.size(); ++l) if (loops[l].area2.sign() > 0) outers.push_back((int)l);
      auto ownerOf = [&](const Q& pu, const Q& pv) {
        int bestO = -1;
        for (int o : outers) {
          bool in = false; const auto& lv = loops[o].v;
          for (size_t x = 0; x < lv.size(); ++x) {
            const auto& p = uv[lv[x]]; const auto& q = uv[lv[(x + 1) % lv.size()]];
            if (!pipEdge(p.first, p.second, q.first, q.second, pu, pv, in)) throw BoolError("topology", "sample point on a loop");
          }
          if (in && (bestO < 0 || loops[o].area2 < loops[bestO].area2)) bestO = o;
        }
        if (bestO < 0) throw BoolError("topology", "region without an outer loop");
        return bestO;
      };
      std::map<int, int> faceOfOuter; const size_t base = R_.faces.size();
      for (int o : outers) {
        faceOfOuter[o] = (int)R_.faces.size();
        Face f; f.pl.n = sg > 0 ? N : N * Q(-1); f.pl.d = sg > 0 ? D : -D;
        f.loops.push_back(Loop{loops[o].v});
        R_.faces.push_back(std::move(f));
      }
      for (size_t l = 0; l < loops.size(); ++l) {
        if (loops[l].area2.sign() > 0) continue;
        const Trap& tr = traps[loops[l].trap];
        R_.faces[faceOfOuter[ownerOf(tr.su, tr.sv)]].loops.push_back(Loop{loops[l].v});
      }
      std::vector<std::set<Origin>> org(R_.faces.size() - base);
      for (size_t ti = 0; ti < traps.size(); ++ti) {
        if (traps[ti].sel != sg) continue;
        int fidx = faceOfOuter[ownerOf(traps[ti].su, traps[ti].sv)];
        trapFace[ti] = fidx;
        for (auto& o : traps[ti].org) org[fidx - base].insert(o);
      }
      for (size_t x = 0; x < org.size(); ++x) R_.faces[base + x].origins.assign(org[x].begin(), org[x].end());
    }
    if (tris_) {
      for (auto& T : pendingTris_) { T.face = trapFace[T.face]; tris_->push_back(T); }
      pendingTris_.clear();
    }
  }
  std::vector<Tri> pendingTris_;

  void classify(const V3& p, const std::vector<std::array<int, 3>>& mem, Trap& tr) {
    int cov[2] = {-1, -1}, csig[2] = {0, 0};
    for (auto& m : mem) {
      int loc = locate(p, loc_[m[0]].faces()[m[1]]);
      if (loc == 0) throw BoolError("classify", "sample point on a face boundary");
      if (loc > 0) {
        if (cov[m[0]] >= 0) throw BoolError("input", "overlapping coplanar faces within one solid");
        cov[m[0]] = m[1]; csig[m[0]] = m[2];
      }
    }
    if (cov[0] < 0 && cov[1] < 0) return;
    bool ab[2], bl[2];
    for (int si = 0; si < 2; ++si) {
      if (cov[si] >= 0) { ab[si] = csig[si] < 0; bl[si] = !ab[si]; }
      else { ++rep_.rays; ab[si] = bl[si] = loc_[si].inside(p); }
    }
    bool ra = apply(ab[0], ab[1]), rb = apply(bl[0], bl[1]);
    if (ra == rb) return;
    tr.sel = rb ? 1 : -1;
    for (int si = 0; si < 2; ++si)
      if (cov[si] >= 0) tr.org.push_back(Origin{si, cov[si], csig[si] != tr.sel});
  }

  // Remove vertices where every incident edge is collinear (artifacts of the
  // slab decomposition), then compact the vertex array.
  void cleanup() {
    const size_t nv = R_.verts.size();
    std::vector<int> ref(nv, -1); std::vector<char> keep(nv, 0);
    auto mark = [&](int v, int w) {
      if (ref[v] < 0) { ref[v] = w; return; }
      if (keep[v]) return;
      if (!isZero(cross(R_.verts[w] - R_.verts[v], R_.verts[ref[v]] - R_.verts[v]))) keep[v] = 1;
    };
    for (auto& f : R_.faces)
      for (auto& l : f.loops)
        for (size_t a = 0; a < l.v.size(); ++a) {
          int x = l.v[a], y = l.v[(a + 1) % l.v.size()];
          mark(x, y); mark(y, x);
        }
    std::vector<int> remap(nv, -1); std::vector<V3> nvts;
    for (auto& f : R_.faces)
      for (auto& l : f.loops) {
        std::vector<int> w;
        for (int v : l.v) {
          if (!keep[v]) continue;
          if (remap[v] < 0) { remap[v] = (int)nvts.size(); nvts.push_back(R_.verts[v]); }
          w.push_back(remap[v]);
        }
        if (w.size() < 3) throw BoolError("topology", "degenerate loop after vertex cleanup");
        l.v = std::move(w);
      }
    R_.verts = std::move(nvts);
  }
};

}  // namespace detail

// Regularized Boolean of two closed planar-face solids.
// Throws BoolError (with .stage) instead of ever returning an invalid solid.
inline Solid boolean(const Solid& A, const Solid& B, Op op, BoolReport* rep = nullptr, std::vector<Tri>* tris = nullptr) {
  detail::Booler b(A, B, op);
  Solid R = b.run(rep, tris);
  Topo t = analyze(R);
  if (!t.closed) throw BoolError("verify", "result failed the closedness check (internal error)");
  return R;
}

// Exact tessellation by-product: Boolean with the empty solid.
inline std::vector<Tri> tessellate(const Solid& s) {
  std::vector<Tri> tris; Solid empty;
  boolean(s, empty, Op::Union, nullptr, &tris);
  return tris;
}

// ---------------------------------------------------------------- construction helpers
inline Solid makeBox(const Q& x0, const Q& y0, const Q& z0, const Q& x1, const Q& y1, const Q& z1) {
  Solid s;
  for (int m = 0; m < 8; ++m) s.verts.push_back(V3(m & 1 ? x1 : x0, m & 2 ? y1 : y0, m & 4 ? z1 : z0));
  addFace(s, {{0, 2, 3, 1}}); addFace(s, {{4, 5, 7, 6}});
  addFace(s, {{0, 1, 5, 4}}); addFace(s, {{2, 6, 7, 3}});
  addFace(s, {{0, 4, 6, 2}}); addFace(s, {{1, 3, 7, 5}});
  return s;
}

// Prism over a polygon (outer CCW, holes CW in the xy-plane) from z0 to z1.
inline Solid makePrism(const std::vector<std::vector<std::pair<Q, Q>>>& loops, const Q& z0, const Q& z1) {
  Solid s; std::vector<std::vector<int>> bot, top;
  for (const auto& l : loops) {
    std::vector<int> b, t;
    for (const auto& p : l) {
      b.push_back((int)s.verts.size()); s.verts.push_back(V3(p.first, p.second, z0));
      t.push_back((int)s.verts.size()); s.verts.push_back(V3(p.first, p.second, z1));
    }
    for (size_t a = 0; a < l.size(); ++a) {
      size_t n = (a + 1) % l.size();
      addFace(s, {{b[a], b[n], t[n], t[a]}});
    }
    top.push_back(t);
    bot.push_back(std::vector<int>(b.rbegin(), b.rend()));
  }
  addFace(s, top); addFace(s, bot);
  return s;
}

inline Solid makeNgonPrism(int n, double radius, const Q& z0, const Q& z1, double phase = 0.0) {
  std::vector<std::pair<Q, Q>> l;
  for (int a = 0; a < n; ++a) {
    double ang = phase + 2 * std::acos(-1.0) * a / n;
    l.push_back({Q::fromDouble(radius * std::cos(ang)), Q::fromDouble(radius * std::sin(ang))});
  }
  return makePrism({l}, z0, z1);
}

using Mat = std::array<std::array<Q, 4>, 3>;  // affine map, must be orientation-preserving
inline Solid transformed(const Solid& s, const Mat& M) {
  Solid r;
  for (const auto& v : s.verts) {
    V3 p;
    for (int a = 0; a < 3; ++a) p[a] = M[a][0] * v[0] + M[a][1] * v[1] + M[a][2] * v[2] + M[a][3];
    r.verts.push_back(p);
  }
  for (const auto& f : s.faces) {
    std::vector<std::vector<int>> ls;
    for (const auto& l : f.loops) ls.push_back(l.v);
    addFace(r, ls);
  }
  return r;
}
inline Mat identity() {
  Mat M; for (int a = 0; a < 3; ++a) for (int b = 0; b < 4; ++b) M[a][b] = Q(a == b ? 1 : 0); return M;
}
inline Mat translation(const Q& x, const Q& y, const Q& z) { Mat M = identity(); M[0][3] = x; M[1][3] = y; M[2][3] = z; return M; }
// Exact rotation about a coordinate axis by angle 2*atan(t), t rational.
inline Mat rotation(int axis, const Q& t) {
  Q c = (Q(1) - t * t) / (Q(1) + t * t), s = (Q(2) * t) / (Q(1) + t * t);
  Mat M = identity(); int a = (axis + 1) % 3, b = (axis + 2) % 3;
  M[a][a] = c; M[a][b] = -s; M[b][a] = s; M[b][b] = c;
  return M;
}
inline Mat operator*(const Mat& A, const Mat& B) {
  Mat M;
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 4; ++b) {
      Q v = b == 3 ? A[a][3] : Q(0);
      for (int k = 0; k < 3; ++k) v = v + A[a][k] * B[k][b];
      M[a][b] = v;
    }
  return M;
}

// ---------------------------------------------------------------- output
inline std::string dumpExact(const Solid& s) {
  std::ostringstream o;
  o << "solid " << s.verts.size() << " " << s.faces.size() << "\n";
  for (const auto& v : s.verts) o << "v " << v[0].str() << " " << v[1].str() << " " << v[2].str() << "\n";
  for (const auto& f : s.faces) {
    o << "face n " << f.pl.n[0].str() << " " << f.pl.n[1].str() << " " << f.pl.n[2].str() << " d " << f.pl.d.str() << "\n";
    for (const auto& l : f.loops) { o << "  loop"; for (int v : l.v) o << " " << v; o << "\n"; }
    for (const auto& g : f.origins) o << "  from " << (g.solid ? "B" : "A") << " face " << g.face << (g.flipped ? " (flipped)" : "") << "\n";
  }
  return o.str();
}
inline std::string toObj(const std::vector<Tri>& tris) {
  std::ostringstream o; o.precision(17);
  for (const auto& t : tris) for (int a = 0; a < 3; ++a) o << "v " << t.p[a][0] << " " << t.p[a][1] << " " << t.p[a][2] << "\n";
  for (size_t a = 0; a < tris.size(); ++a) o << "f " << 3 * a + 1 << " " << 3 * a + 2 << " " << 3 * a + 3 << "\n";
  return o.str();
}

}  // namespace geonel::exact
