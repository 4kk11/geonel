"""Open surfaces for the cuts, as STEP written here (by none of the kernels that are compared), and on which side of one a point
lies: a wave is a graph over its plane, z = h(x, y), h a cubic spline; so the side is known without any kernel."""
import hashlib, math, os, random

N = 7; KN = [0.0] * 4 + [i / (N - 3) for i in range(1, N - 3)] + [1.0] * 4; GREV = [sum(KN[i + 1:i + 4]) / 3 for i in range(N)]


def through(box, shape, seed):
    """a surface through the middle of the box, wider than it; in metres"""
    g = random.Random(int(hashlib.sha256(seed.encode()).hexdigest()[:12], 16)); d = math.dist(box[:3], box[3:]); c = [(box[i] + box[i + 3]) / 2 + g.uniform(-.06, .06) * d for i in range(3)]
    n = [g.gauss(0, 1) for _ in range(3)]; l = math.hypot(*n); z = [x / l for x in n]; h = [0, 0, 0]; h[min(range(3), key=lambda i: abs(z[i]))] = 1.0
    x = cross(h, z); l = math.hypot(*x); x = [t / l for t in x]; y = cross(z, x); w = .75 * d; q = (g.uniform(0, 6), g.uniform(0, 6))
    H = [[.05 * d * (math.sin(5 * (2 * a - 1) * w / d + q[0]) + math.cos(4 * (2 * b - 1) * w / d + q[1])) if shape == "wave" else 0.0 for b in GREV] for a in GREV]
    return dict(shape=shape, o=c, x=x, y=y, z=z, w=w, h=H if shape == "wave" else None)


def cross(a, b): return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def basis(t):
    t = min(max(t, 0.0), 1.0); k = min(3 + int(t * (N - 3)), N - 1); b = [1.0]
    for p in range(1, 4):
        o = [0.0] * (p + 1)
        for i in range(p):
            lo, hi = KN[k - p + 1 + i], KN[k + 1 + i]; w = b[i] / (hi - lo); o[i] += (hi - t) * w; o[i + 1] += (t - lo) * w
        b = o
    return k - 3, b


def side(s, p):
    """+1 / -1; 0: too near to tell (1e-6 of the width)"""
    r = [p[i] - s["o"][i] for i in range(3)]; u, v, z = (sum(a * b for a, b in zip(r, s[k])) for k in "xyz")
    if s["h"]:
        i, a = basis(.5 + u / (2 * s["w"])); j, b = basis(.5 + v / (2 * s["w"])); z -= sum(a[m] * b[n] * s["h"][i + m][j + n] for m in range(4) for n in range(4))
    return 0 if abs(z) < 1e-6 * s["w"] else 1 if z > 0 else -1


def write(s, path, unit):
    if os.path.exists(path): return
    L = []; add = lambda t: (L.append("#%d=%s;" % (len(L) + 1, t)), "#%d" % len(L))[1]; num = lambda v: repr(float(v)) if "e" not in repr(float(v)) else repr(float(v)).upper().replace("E", ".E" if "." not in repr(float(v)) else "E")
    vec = lambda v: "(" + ",".join(num(x) for x in v) + ")"; at = lambda a, b, h: [(s["o"][i] + s["x"][i] * a + s["y"][i] * b + s["z"][i] * h) / unit for i in range(3)]
    pt = lambda p: add("CARTESIAN_POINT('',%s)" % vec(p)); w = s["w"]; wave = bool(s["h"]); knots = "(4," + "1," * (N - 4) + "4),(" + ",".join(num(k) for k in sorted(set(KN))) + ")"
    grid = [[pt(at((2 * a - 1) * w, (2 * b - 1) * w, s["h"][i][j])) for j, b in enumerate(GREV)] for i, a in enumerate(GREV)] if wave else None
    P = [at(sx * w, sy * w, s["h"][i][j] if wave else 0) for sx, sy, i, j in ((-1, -1, 0, 0), (1, -1, -1, 0), (1, 1, -1, -1), (-1, 1, 0, -1))]; V = [add("VERTEX_POINT('',%s)" % pt(p)) for p in P]; E = []
    for k in range(4):
        if wave:
            c = [[g[0] for g in grid], grid[-1], [g[-1] for g in grid][::-1], grid[0][::-1]][k]; curve = add("B_SPLINE_CURVE_WITH_KNOTS('',3,(%s),.UNSPECIFIED.,.F.,.F.,%s,.UNSPECIFIED.)" % (",".join(c), knots))
        else:
            a, b = P[k], P[(k + 1) % 4]; d = math.dist(a, b); curve = add("LINE('',%s,%s)" % (pt(a), add("VECTOR('',%s,1.)" % add("DIRECTION('',%s)" % vec([(y - x) / d for x, y in zip(a, b)])))))
        E.append(add("ORIENTED_EDGE('',*,*,%s,.T.)" % add("EDGE_CURVE('',%s,%s,%s,.T.)" % (V[k], V[(k + 1) % 4], curve))))
    if wave: surf = add("B_SPLINE_SURFACE_WITH_KNOTS('',3,3,(%s),.UNSPECIFIED.,.F.,.F.,.F.,%s,.UNSPECIFIED.)" % (",".join("(" + ",".join(g) + ")" for g in grid), "%s,%s,%s,%s" % ((knots.split("),(")[0] + ")",) * 2 + ("(" + knots.split("),(")[1],) * 2)))
    else: surf = add("PLANE('',%s)" % add("AXIS2_PLACEMENT_3D('',%s,%s,%s)" % (pt(at(0, 0, 0)), add("DIRECTION('',%s)" % vec(s["z"])), add("DIRECTION('',%s)" % vec(s["x"])))))
    face = add("ADVANCED_FACE('',(%s),%s,.T.)" % (add("FACE_OUTER_BOUND('',%s,.T.)" % add("EDGE_LOOP('',(%s))" % ",".join(E))), surf)); model = add("SHELL_BASED_SURFACE_MODEL('',(%s))" % add("OPEN_SHELL('',(%s))" % face))
    si = {1.0: "$,.METRE.", 0.01: ".CENTI.,.METRE.", 0.001: ".MILLI.,.METRE."}; key = next((k for k in si if abs(k - unit) < 1e-9 * k), None)
    if key: length = add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(%s))" % si[key])
    else:
        mm = add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))"); f = add("LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(%s),%s)" % (num(unit * 1e3), mm)); dim = add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)")
        length = add("(CONVERSION_BASED_UNIT('%s',%s)LENGTH_UNIT()NAMED_UNIT(%s))" % ("INCH" if abs(unit - .0254) < 1e-9 else "UNIT", f, dim))
    ang = add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))"); sol = add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())"); unc = add("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(%s),%s,'distance_accuracy_value','')" % (num(1e-7 * w / unit), length))
    ctx = add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((%s))GLOBAL_UNIT_ASSIGNED_CONTEXT((%s,%s,%s))REPRESENTATION_CONTEXT('',''))" % (unc, length, ang, sol))
    place = add("AXIS2_PLACEMENT_3D('',%s,%s,%s)" % (pt((0, 0, 0)), add("DIRECTION('',(0.,0.,1.))"), add("DIRECTION('',(1.,0.,0.))"))); rep = add("MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(%s,%s),%s)" % (place, model, ctx))
    app = add("APPLICATION_CONTEXT('automotive design')"); add("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,%s)" % app); prod = add("PRODUCT('sheet','sheet','',(%s))" % add("PRODUCT_CONTEXT('',%s,'mechanical')" % app))
    pdef = add("PRODUCT_DEFINITION('','',%s,%s)" % (add("PRODUCT_DEFINITION_FORMATION('','',%s)" % prod), add("PRODUCT_DEFINITION_CONTEXT('part definition',%s,'design')" % app))); add("SHAPE_DEFINITION_REPRESENTATION(%s,%s)" % (add("PRODUCT_DEFINITION_SHAPE('','',%s)" % pdef), rep))
    t = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('sheet','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n" + "\n".join(L) + "\nENDSEC;\nEND-ISO-10303-21;\n"
    with open(path + ".part", "w", encoding="ascii", newline="\n") as f: f.write(t)
    os.replace(path + ".part", path)
