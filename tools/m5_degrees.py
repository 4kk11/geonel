#!/usr/bin/env python3
"""Measures the algebraic degrees that docs/M5_NURBS.md relies on (needs sympy).  python3 tools/m5_degrees.py
Every number printed here is computed, with random rational data and a fixed seed; nothing is quoted."""
import random
import sympy as sp

random.seed(20261129)
t, u, v, h, tau, x, y, z = sp.symbols("t u v h tau x y z")
R = lambda: sp.Rational(random.randint(-9, 9), random.randint(1, 5))
def rpoly(var, d): return sum(R() * var**i for i in range(d)) + sp.Rational(random.randint(1, 9)) * var**d
def bern(n, i, s): return sp.binomial(n, i) * s**i * (1 - s)**(n - i)
def tdeg(F, *vs): return sp.Poly(F, *vs).total_degree()
def bideg(F, a, b): P = sp.Poly(F, a, b); return (P.degree(a), P.degree(b))
def numer(e): return sp.numer(sp.together(e))
def strip(F, *factors):  # divide out given spurious factors as often as they divide
    F = sp.expand(F)
    for f in factors:
        while True:
            q, r = sp.div(F, f, *sorted(F.free_symbols | f.free_symbols, key=str))
            if r != 0: break
            F = q
    return F
def implicit_plane_curve(X, Y, W):  # the implicit equation of the plane curve (X/W, Y/W)(t)
    F = sp.resultant(sp.expand(x * W - X), sp.expand(y * W - Y), t)
    return sp.factor_list(F)[1]

print("1. the quarter circle as a rational quadratic Bezier curve with rational weights (1, 1, 2)")
P, w = [(1, 0), (1, 1), (0, 1)], [1, 1, 2]
W = sum(w[i] * bern(2, i, t) for i in range(3)); X = sum(w[i] * P[i][0] * bern(2, i, t) for i in range(3)); Y = sum(w[i] * P[i][1] * bern(2, i, t) for i in range(3))
print("   x^2 + y^2 - w^2 =", sp.expand(X**2 + Y**2 - W**2), "  (0: it is exactly the unit circle);  w =", sp.expand(W), " x =", sp.expand(X), " y =", sp.expand(Y))

print("2. extrusion of a plane curve of degree d: degree of the implicit equation")
for d, rational in [(2, False), (3, False), (3, True), (4, True)]:
    Wc = rpoly(t, d) if rational else sp.Integer(1); fl = implicit_plane_curve(rpoly(t, d), rpoly(t, d), Wc)
    print(f"   d = {d}, {'rational' if rational else 'polynomial'}: irreducible factors with degrees {[tdeg(f, x, y) for f, m in fl]}")

print("3. surface of revolution about the z axis of the curve (r(t), z(t)) in the plane y = 0: degree of the implicit equation")
for d, sym in [(2, False), (3, False), (3, True)]:
    r_, z_ = (rpoly(t, d), rpoly(t, d)) if not sym else (t * rpoly(t * t, 1), rpoly(t * t, 1) if d < 3 else t * t * R() + R())  # symmetric: r odd, z even in t
    rho2 = sp.Symbol("rho2")  # stands for x^2 + y^2
    F = sp.resultant(sp.expand(rho2 - r_**2), sp.expand(z - z_), t)
    fl = sp.factor_list(F)[1]
    print(f"   d = {d}{' (curve symmetric about the axis)' if sym else ''}: degrees in (x, y, z) of the factors {[tdeg(f.subs(rho2, x**2 + y**2), x, y, z) for f, m in fl]} (multiplicities {[m for f, m in fl]})")

print("4. a bicubic polynomial patch as the chart: bidegree in (u, v) of the curve cut by another surface")
Xp = [sum(R() * bern(3, i, u) * bern(3, j, v) for i in range(4) for j in range(4)) for _ in range(3)]
plane = R() * x + R() * y + R() * z + R()
quadric = sum(R() * a * b for a in (x, y, z, 1) for b in (x, y, z, 1))
Rt, rt = sp.Integer(2), sp.Rational(1, 2); torus = (x**2 + y**2 + z**2 + Rt**2 - rt**2)**2 - 4 * Rt**2 * (x**2 + y**2)
sub = dict(zip((x, y, z), Xp))
for name, G in [("plane", plane), ("quadric", quadric), ("torus", torus)]:
    print(f"   {name}: {bideg(sp.expand(G.subs(sub)), u, v)}")

print("5. degree of the implicit equation of a bicubic patch = number of points on a general line = degree of the resultant")
F1 = sp.expand((R() * x + R() * y + R() * z + R()).subs(sub)); F2 = sp.expand((R() * x + R() * y + R() * z + R()).subs(sub))
res = sp.Poly(sp.resultant(F1, F2, v), u)
print(f"   two general planes cut the patch in curves of bidegree {bideg(F1, u, v)}; their resultant in v has degree {res.degree()} in u")
for (m, n) in [(1, 1), (2, 1), (2, 2), (3, 1)]:
    Xq = [sum(R() * bern(m, i, u) * bern(n, j, v) for i in range(m + 1) for j in range(n + 1)) for _ in range(3)]
    s2 = dict(zip((x, y, z), Xq)); A = sp.expand((R() * x + R() * y + R() * z + R()).subs(s2)); B = sp.expand((R() * x + R() * y + R() * z + R()).subs(s2))
    print(f"   patch of bidegree ({m}, {n}): {sp.Poly(sp.resultant(A, B, v), u).degree()}  (2mn = {2 * m * n})")

print("6. extrusions and surfaces of revolution as charts: bidegree of the curve cut by another surface")
d = 3; cx, cy = rpoly(t, d), rpoly(t, d)
ext = {x: cx, y: cy, z: h}
r_, z_ = rpoly(t, d), rpoly(t, d)
rev = {x: r_ * (1 - tau**2) / (1 + tau**2), y: r_ * 2 * tau / (1 + tau**2), z: z_}
torus2 = torus.subs({x: x - 1, z: z + y / 3})  # a torus that does not share the axis of revolution
for name, G in [("plane", plane), ("quadric", quadric), ("torus on the same axis", torus), ("torus in general position", torus2)]:
    e = bideg(sp.expand(G.subs(ext)), t, h)
    rv = bideg(strip(numer(G.subs(rev)), 1 + tau**2), t, tau)
    print(f"   {name}: extrusion of a cubic (t, h) {e};  revolution of a cubic (t, tau) {rv}")
