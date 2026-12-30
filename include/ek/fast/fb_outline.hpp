// fast/fb_outline.hpp - does a closed curve run over itself? Such an outline (there and back again, or twice the same way) goes round an area all the same, and what is made of it gets walls that lie on
// one another: closed, sound face by face, and yet no solid. That it touches itself in a point is no harm.
//   plainOutline(p, tol, kind)     throws FastError (kind: "cross") where a piece of it lies on another one, within tol (0: 1e-6 of the size)
//   plainSection(c)                the same for a section that is moved along or laid beside others (kind: "doubled"), once for each: the makers of solids do so (Sweep1, Sweep2, Loft; a revolve
//                                  has a look of its own). Closed ones only: what an open one makes is a sheet
#pragma once
#include "fb_wire_cross.hpp"

namespace fb {

inline void plainOutline(const Path& in, double within = 0, const char* kind = "cross") {
  const Path p = plainWire(in); const size_t n = p.size(); if (!n) return; const double size = wireBox(p).size(), tol = within > 0 ? within : 1e-6 * size; auto no = [&] { throw FastError(kind, "the outline runs over itself: somewhere it goes out and home the same way"); };
  // neighbours that turn back on one another (crossSelf leaves the place where two neighbours meet alone): as far as the shorter of them goes, or a part of the way
  auto len = [&](size_t i) { return wireLength({p[i]}); }; const bool shut = wireClosed(p); for (size_t i = 0; i + (shut ? 0 : 1) < n && n > 1; ++i) { const size_t j = (i + 1) % n; const Strand &a = p[i], &b = p[j]; const double la = len(i), lb = len(j), l = std::min(la, lb); if (!(l > 2 * tol)) continue;
    // (a cusp of two arcs comes apart as it goes; one that lies on the other does not)
    bool on = true; for (double k : {0.03, 0.11, 0.27, 0.6, 0.98}) { if (k > 0.3 && !(within > 0)) break; /* (asked for a tolerance: a wedge open by more than that at its mouth is no spike) */ const P3 x = a.c.eval(wireLocal(a, 1 - k * l / la)); double d; closestOnCurve(b.c, std::min(b.t0, b.t1), std::max(b.t0, b.t1), x, &d); if (d > tol) { on = false; break; } } if (on) no(); }
  CrossOptions o; o.tol = within; for (const WireCross& c : crossSelf(p, o)) if (c.overlap) no(); }

inline void plainSection(const fsweep::Clean& c) { if (!c.closed || (c.p.size() == 1 && (c.p[0].c.kind == Curve::Circle || c.p[0].c.kind == Curve::Ellipse))) return; plainOutline(c.p, 1e-7 * wireBox(c.p).size(), "doubled"); }

}  // namespace fb
