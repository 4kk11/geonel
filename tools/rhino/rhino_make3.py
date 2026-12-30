# rhino_make3.py - a third set made in Rhino 8 and written by Rhino as STEP: Rhino's own Booleans of two free-form
# solids, and solids cut by an OPEN free-form surface (a box and a cylinder cut by a wavy surface and closed with the
# piece of that surface inside them; a loft cut by a plane). With Rhino's volume for each (manifest.json).
# Run through rhino-cli (docs/M5_ENGINE.md). OUT is put in front by the caller.
import Rhino, System, json, math
import Rhino.Geometry as rg
tol = 0.001
def box(x0, y0, z0, x1, y1, z1): return rg.Box(rg.Plane.WorldXY, rg.Interval(x0, x1), rg.Interval(y0, y1), rg.Interval(z0, z1)).ToBrep()
def cyl(p, axis, r, h): return rg.Cylinder(rg.Circle(rg.Plane(p, axis), r), h).ToBrep(True, True)
def ball(cx, cy, cz, r): return rg.Sphere(rg.Point3d(cx, cy, cz), r).ToBrep()
def first(a): return a[0] if a is not None and len(a) > 0 else None
def outward(b):
    if b is None: return None
    v = rg.VolumeMassProperties.Compute(b)
    if v is not None and v.Volume < 0: b.Flip()
    return b
def diff(a, b): return first(rg.Brep.CreateBooleanDifference(a, b, tol)) if a is not None and b is not None else None
def union(a, b): return first(rg.Brep.CreateBooleanUnion([a, b], tol)) if a is not None and b is not None else None
def inter(a, b): return first(rg.Brep.CreateBooleanIntersection(a, b, tol)) if a is not None and b is not None else None
def closed(pts, z): return rg.Curve.CreateInterpolatedCurve([rg.Point3d(x, y, z) for (x, y) in pts] + [rg.Point3d(pts[0][0], pts[0][1], z)], 3, rg.CurveKnotStyle.ChordPeriodic)
X, Y, Z = rg.Vector3d.XAxis, rg.Vector3d.YAxis, rg.Vector3d.ZAxis
made = {}
c0 = closed([(10, 0), (0, 12), (-10, 0), (0, -8)], 0); c1 = closed([(6, 0), (0, 7), (-7, 0), (0, -6)], 12); c2 = closed([(9, 0), (0, 9), (-9, 0), (0, -11)], 25)
loft = rg.Brep.CreateFromLoft([c0, c1, c2], rg.Point3d.Unset, rg.Point3d.Unset, rg.LoftType.Normal, False)
L = outward(loft[0].CapPlanarHoles(tol)) if loft is not None and len(loft) > 0 else None
prof = rg.Curve.CreateControlPointCurve([rg.Point3d(10, 0, 0), rg.Point3d(30, 0, 10), rg.Point3d(5, 0, 20), rg.Point3d(20, 0, 30), rg.Point3d(10, 0, 40)], 3)
rev = rg.RevSurface.Create(prof, rg.Line(rg.Point3d(0, 0, 0), rg.Point3d(0, 0, 1)))
V = outward(rev.ToBrep().CapPlanarHoles(tol)) if rev is not None else None
ell = rg.Sphere(rg.Point3d(0, 0, 0), 1.0).ToNurbsSurface(); ell.Transform(rg.Transform.Scale(rg.Plane.WorldXY, 14, 9, 6)); ell.Transform(rg.Transform.Translation(3, 2, 13))
EL = outward(rg.Brep.CreateFromSurface(ell))
ex = rg.Extrusion.Create(closed([(4, 0), (1, 3.5), (-3.5, 1), (-1, -4)], 0), 60, True)
E = outward(ex.ToBrep()) if ex is not None else None
if E is not None: E.Transform(rg.Transform.Translation(1.5, 0.5, -10))
# two free-form solids
made["loft_diff_ellipsoid"] = diff(L, EL)
made["loft_or_ellipsoid"] = union(L, EL)
made["loft_and_ellipsoid"] = inter(L, EL)
made["loft_diff_extrusion"] = diff(L, E)
made["rev_diff_extrusion"] = diff(V, E)
made["rev_and_ellipsoid"] = inter(V, EL)
T = rg.Torus(rg.Plane(rg.Point3d(0, 0, 14), Z), 12, 4).ToRevSurface().ToBrep()
made["loft_or_torus"] = union(L, T)
made["loft_diff_torus"] = diff(L, T)
# cut by an open free-form surface
def wavy(x0, x1, y0, y1, z, amp):
    pts = []; n = 6
    for i in range(n):
        for j in range(n):
            x = x0 + (x1 - x0) * i / (n - 1.0); y = y0 + (y1 - y0) * j / (n - 1.0)
            pts.append(rg.Point3d(x, y, z + amp * math.sin(0.9 * i + 0.3) * math.cos(0.7 * j - 0.2)))
    return rg.NurbsSurface.CreateFromPoints(pts, n, n, 3, 3)
def cut_below(solid, srf):
    # the part of the solid below the surface, closed with the piece of the surface inside it
    sb = srf.ToBrep()
    ps = solid.Split(sb, tol); ss = sb.Split(solid, tol)
    if ps is None or ss is None or len(ps) < 2 or len(ss) < 1: return None
    lower = sorted(ps, key=lambda b: rg.AreaMassProperties.Compute(b).Centroid.Z)[0]
    inner = None
    for s in ss:
        c = rg.AreaMassProperties.Compute(s).Centroid
        if solid.IsPointInside(c, tol, True): inner = s
    if inner is None: return None
    j = rg.Brep.JoinBreps([lower, inner], tol)
    return outward(first(j)) if j is not None and len(j) > 0 and j[0].IsSolid else None
W = wavy(-25, 45, -25, 45, 12, 3)
made["box_under_wavy"] = cut_below(box(0, 0, 0, 20, 20, 25), W)
made["cylinder_under_wavy"] = cut_below(cyl(rg.Point3d(10, 10, 0), Z, 9, 25), W)
made["loft_under_wavy"] = cut_below(L, wavy(-25, 25, -25, 25, 14, 2))
lp = L.Trim(rg.Plane(rg.Point3d(0, 0, 15), rg.Vector3d(0.2, 0.1, 1)), tol) if L is not None else None
made["loft_cut_by_plane"] = outward(lp[0].CapPlanarHoles(tol)) if lp is not None and len(lp) > 0 else None
out = []
for name in sorted(made.keys()):
    b = made[name]; r = {"name": name}
    if b is None: r["made"] = False; out.append(r); continue
    vmp = rg.VolumeMassProperties.Compute(b, True, False, False, False, 1e-10, 1e-12)
    r.update({"made": True, "IsValid": b.IsValid, "IsSolid": b.IsSolid, "faces": b.Faces.Count, "volume": vmp.Volume if vmp else None,
              "surfaces": sorted(set([f.UnderlyingSurface().GetType().Name for f in b.Faces]))})
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        doc.Objects.AddBrep(b)
        r["exported"] = bool(doc.Export(OUT + name + ".step"))
    finally:
        doc.Dispose()
    out.append(r)
