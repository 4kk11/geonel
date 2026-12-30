# rhino_make6.py - a sixth set made in Rhino 8 and written by Rhino as STEP: what the fifth set left out. A rounded
# box turned in space, a box with all twelve edges rounded (corners: balls), a ball wholly inside (a void), a cone
# and a torus as tools, a chamfered box, a hollowed box, a free-form body cut by two open surfaces. With Rhino's volume for each (manifest.json).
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
c0 = closed([(10, 0.7), (0.4, 12), (-10, 0.3), (0.2, -8)], 0); c1 = closed([(6, 0.5), (0.3, 7), (-7, 0.2), (0.1, -6)], 12); c2 = closed([(9, 0.6), (0.2, 9), (-9, 0.4), (0.3, -11)], 25)
loft = rg.Brep.CreateFromLoft([c0, c1, c2], rg.Point3d.Unset, rg.Point3d.Unset, rg.LoftType.Normal, False)
L = outward(loft[0].CapPlanarHoles(tol)) if loft is not None and len(loft) > 0 else None
def rounded(b, pick, r):
    idx = [e.EdgeIndex for e in b.Edges if pick(e)]
    return first(rg.Brep.CreateFilletEdges(b, idx, [r] * len(idx), [r] * len(idx), rg.BlendType.Fillet, rg.RailType.RollingBall, tol))
b = box(2.3, 1.1, 8.2, 30, 30, 18.4)
rb = rounded(b, lambda e: abs(e.PointAtStart.Z - e.PointAtEnd.Z) > 1, 2.0)
rbt = rb.DuplicateBrep(); rbt.Transform(rg.Transform.Rotation(0.5, Z, rg.Point3d(2.3, 1.1, 8.2)))
made["loft_diff_turned_rounded_box"] = diff(L, rbt)
rall = rounded(box(2.3, 1.1, 8.2, 30, 30, 18.4), lambda e: True, 1.5)
made["box_all_rounded"] = rall
made["loft_diff_all_rounded_box"] = diff(L, rall)
made["loft_with_void"] = diff(L, ball(0.4, 0.6, 12.3, 3))
made["loft_diff_cone"] = diff(L, rg.Cone(rg.Plane(rg.Point3d(1.2, 2.3, 32.4), -Z), 30, 9).ToBrep(True))
made["loft_diff_torus"] = diff(L, rg.Torus(rg.Plane(rg.Point3d(0.3, 0.2, 13.1), Z), 9, 2.5).ToRevSurface().ToBrep())
cb = box(0, 0, 0, 30, 20, 10)
ch = rg.Brep.CreateFilletEdges(cb, [0, 1, 2, 3], [2.0] * 4, [2.0] * 4, rg.BlendType.Chamfer, rg.RailType.RollingBall, tol)
made["box_chamfered"] = first(ch)
made["loft_diff_chamfered_box"] = diff(L, first(rg.Brep.CreateFilletEdges(box(2.3, 1.1, 8.2, 30, 30, 18.4), [e.EdgeIndex for e in b.Edges if abs(e.PointAtStart.Z - e.PointAtEnd.Z) > 1], [2.0] * 4, [2.0] * 4, rg.BlendType.Chamfer, rg.RailType.RollingBall, tol)))
made["box_hollow"] = diff(box(0, 0, 0, 30, 20, 10), box(2, 2, 2, 28, 18, 12))
import math
def wavy(x0, x1, y0, y1, z, amp, ph):
    pts = []; n = 6
    for i in range(n):
        for j in range(n):
            pts.append(rg.Point3d(x0 + (x1 - x0) * i / (n - 1.0), y0 + (y1 - y0) * j / (n - 1.0), z + amp * math.sin(0.9 * i + ph) * math.cos(0.7 * j - 0.2)))
    return rg.NurbsSurface.CreateFromPoints(pts, n, n, 3, 3)
def keep(solid, srf, below):
    sb = srf.ToBrep(); ps = solid.Split(sb, tol); ss = sb.Split(solid, tol)
    if ps is None or ss is None or len(ps) < 2 or len(ss) < 1: return None
    srt = sorted(ps, key=lambda b: rg.AreaMassProperties.Compute(b).Centroid.Z); part = srt[0] if below else srt[-1]
    inner = None
    for s in ss:
        if solid.IsPointInside(rg.AreaMassProperties.Compute(s).Centroid, tol, True): inner = s
    if inner is None: return None
    j = rg.Brep.JoinBreps([part, inner], tol)
    return outward(first(j)) if j is not None and len(j) > 0 and j[0].IsSolid else None
mid = keep(L, wavy(-25, 25, -25, 25, 16, 2, 0.3), True)
made["loft_between_two_wavy"] = keep(mid, wavy(-25, 25, -25, 25, 7, 1.5, 1.1), False) if mid is not None else None
out = []
for name in sorted(made.keys()):
    b = made[name]; r = {"name": name}
    if b is None: r["made"] = False; out.append(r); continue
    vmp = rg.VolumeMassProperties.Compute(b, True, False, False, False, 1e-10, 1e-12)
    r.update({"made": True, "IsValid": b.IsValid, "IsSolid": b.IsSolid, "faces": b.Faces.Count, "volume": vmp.Volume if vmp else None,
              "surfaces": sorted(set([f.UnderlyingSurface().GetType().Name for f in b.Faces]))})
    if not b.IsSolid: out.append(r); continue
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        doc.Objects.AddBrep(b)
        r["exported"] = bool(doc.Export(OUT + name + ".step"))
    finally:
        doc.Dispose()
    out.append(r)
