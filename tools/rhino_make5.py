# rhino_make5.py - a fifth set made in Rhino 8 and written by Rhino as STEP: several operations one after another, the
# way parts are modelled. A free-form body with a rounded box taken out (planes, quarter cylinders written as
# B-splines), blind holes, two overlapping balls taken out, three free-form solids united, five tools in a row, a
# box with a pipe as a handle. With Rhino's volume for each (manifest.json).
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
ell = rg.Sphere(rg.Point3d(0, 0, 0), 1.0).ToNurbsSurface(); ell.Transform(rg.Transform.Scale(rg.Plane.WorldXY, 14, 9, 6)); ell.Transform(rg.Transform.Translation(3.3, 2.1, 13.2))
EL = outward(rg.Brep.CreateFromSurface(ell))
rail = rg.Curve.CreateInterpolatedCurve([rg.Point3d(-14, -3, 4), rg.Point3d(-4, 5, 9), rg.Point3d(6, -3, 15), rg.Point3d(18, 4, 21)], 3)
P = outward(first(rg.Brep.CreatePipe(rail, 2.5, False, rg.PipeCapMode.Flat, True, tol, 0.01)))
# a box with four rounded edges (the upright ones), taken out of the loft
b = box(2.3, 1.1, 8.2, 30, 30, 18.4)
up = [e.EdgeIndex for e in b.Edges if abs(e.PointAtStart.Z - e.PointAtEnd.Z) > 1]
rb = first(rg.Brep.CreateFilletEdges(b, up, [2.0] * len(up), [2.0] * len(up), rg.BlendType.Fillet, rg.RailType.RollingBall, tol))
made["loft_diff_rounded_box"] = diff(L, rb)
made["loft_or_rounded_box"] = union(L, rb)
# blind holes: a cylinder that ends inside; a cone-bottomed hole
made["loft_blind_hole"] = diff(L, cyl(rg.Point3d(1.3, 0.7, 14.5), Z, 2.5, 30))
made["loft_side_hole"] = diff(L, cyl(rg.Point3d(1.9, 1.2, 12.3), X, 2.2, 40))
# two overlapping balls taken out, one after the other
made["loft_diff_two_balls"] = diff(diff(L, ball(8.1, 3.2, 13.3, 5)), ball(7.4, -2.6, 10.2, 4))
# three free-form solids united
made["loft_or_ellipsoid_or_pipe"] = union(union(L, EL), P)
# five tools in a row
t = L
for tool in [box(2.3, 1.1, 8.2, 30, 30, 18.4), cyl(rg.Point3d(-3.6, -1.4, -5), Z, 1.8, 40), ball(-6.2, 4.3, 20.1, 4), cyl(rg.Point3d(-30, -3.3, 4.2), X, 1.5, 60), box(-20, -20, 22.6, 20, 20, 30)]:
    t = diff(t, tool) if t is not None else None
made["loft_five_tools"] = t
# a block with a handle: a box, a pipe through it (united), a hole across
blk = box(-16, -6, 0, 20, 8, 12)
h = union(blk, P)
made["block_with_handle"] = h
made["block_with_handle_drilled"] = diff(h, cyl(rg.Point3d(2.2, -20, 6.1), Y, 2.4, 40)) if h is not None else None
# the ellipsoid with a slot (a box right through) and a ball on top
made["ellipsoid_slot_ball"] = union(diff(EL, box(-30, 0.6, 11.1, 30, 3.7, 15.2)), ball(4.2, 2.3, 20.4, 3.1))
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
