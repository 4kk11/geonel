# rhino_make4.py - a fourth set made in Rhino 8 and written by Rhino as STEP: nothing along the coordinate axes.
# Free-form solids turned in space, cut by turned boxes and by cylinders with slanted axes; both pieces of a
# difference that falls apart (two solids in one file); a hollowed solid; a rounded edge between a free-form face
# and a plane. With Rhino's volume for each (manifest.json).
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
def turned(b, angle, axis, about):
    if b is None: return None
    c = b.DuplicateBrep(); c.Transform(rg.Transform.Rotation(angle, axis, about)); return c
X, Y, Z = rg.Vector3d.XAxis, rg.Vector3d.YAxis, rg.Vector3d.ZAxis
O = rg.Point3d(0, 0, 0)
made = {}; many = {}
c0 = closed([(10, 0), (0, 12), (-10, 0), (0, -8)], 0); c1 = closed([(6, 0), (0, 7), (-7, 0), (0, -6)], 12); c2 = closed([(9, 0), (0, 9), (-9, 0), (0, -11)], 25)
loft = rg.Brep.CreateFromLoft([c0, c1, c2], rg.Point3d.Unset, rg.Point3d.Unset, rg.LoftType.Normal, False)
L = outward(loft[0].CapPlanarHoles(tol)) if loft is not None and len(loft) > 0 else None
prof = rg.Curve.CreateControlPointCurve([rg.Point3d(10, 0, 0), rg.Point3d(30, 0, 10), rg.Point3d(5, 0, 20), rg.Point3d(20, 0, 30), rg.Point3d(10, 0, 40)], 3)
rev = rg.RevSurface.Create(prof, rg.Line(rg.Point3d(0, 0, 0), rg.Point3d(0, 0, 1)))
V = outward(rev.ToBrep().CapPlanarHoles(tol)) if rev is not None else None
ell = rg.Sphere(rg.Point3d(0, 0, 0), 1.0).ToNurbsSurface(); ell.Transform(rg.Transform.Scale(rg.Plane.WorldXY, 14, 9, 6)); ell.Transform(rg.Transform.Translation(3, 2, 13))
EL = outward(rg.Brep.CreateFromSurface(ell))
LT = turned(L, 0.6, rg.Vector3d(1, 2, 0.5), rg.Point3d(1, 2, 3))        # the loft, turned: its caps are slanted planes
VT = turned(V, -0.4, rg.Vector3d(0.3, 1, 0.2), rg.Point3d(0, 0, 20))
made["loft_turned"] = LT
made["rev_turned"] = VT
slant = rg.Vector3d(1, 1, 0.5); slant.Unitize()
made["loft_diff_slanted_cyl"] = diff(L, cyl(rg.Point3d(-18, -17, 3), slant, 3, 60))
made["loft_diff_turned_box"] = diff(L, turned(box(2, 1, 8, 30, 30, 18), 0.5, Z, rg.Point3d(2, 1, 8)))
made["loft_diff_tilted_box"] = diff(L, turned(box(2, 1, 8, 30, 30, 18), 0.35, rg.Vector3d(1, 0.4, 0.2), rg.Point3d(2, 1, 8)))
made["loft_turned_diff_box"] = diff(LT, box(-2, 0, 6, 30, 30, 16))
made["loft_turned_diff_cyl"] = diff(LT, cyl(rg.Point3d(0.5, 1.5, -30), Z, 3, 80))
made["rev_turned_diff_sphere"] = diff(VT, ball(15, 3, 22, 9))
made["rev_diff_slanted_cyl"] = diff(V, cyl(rg.Point3d(-40, -38, 2), slant, 5, 120))
made["ellipsoid_and_turned_box"] = inter(EL, turned(box(0, -5, 8, 30, 12, 30), 0.4, rg.Vector3d(0.2, 0.3, 1), rg.Point3d(0, 0, 10)))
made["box_diff_slanted_cyl"] = diff(box(0, 0, 0, 30, 20, 10), cyl(rg.Point3d(-5, -6, 1), slant, 3, 60))
# both pieces of a difference that falls apart: two solids in one file
two = rg.Brep.CreateBooleanDifference(L, EL, tol)
if two is not None and len(two) == 2: many["loft_diff_ellipsoid_both"] = [outward(two[0]), outward(two[1])]
# a hollowed solid, and a rounded edge between a free-form face and a plane
try:
    off = rg.Brep.CreateOffsetBrep(L, -1.0, True, True, tol)
    if off is not None and off[0] is not None and len(off[0]) > 0: made["loft_hollow"] = off[0][0]
except Exception as e: pass
try:
    lb = diff(L, box(2, 1, 8, 30, 30, 18))
    idx = [e.EdgeIndex for e in lb.Edges if e.GetLength() > 5 and abs(e.PointAtStart.Z - 18) < 1e-6 and abs(e.PointAtEnd.Z - 18) < 1e-6]
    fl = rg.Brep.CreateFilletEdges(lb, idx[:1], [1.0], [1.0], rg.BlendType.Fillet, rg.RailType.RollingBall, tol)
    if fl is not None and len(fl) > 0: made["loft_diff_box_rounded"] = fl[0]
except Exception as e: pass
out = []
def record(name, breps):
    r = {"name": name, "solids": len(breps)}
    if any(b is None for b in breps): r["made"] = False; out.append(r); return
    vols = []
    for b in breps:
        vmp = rg.VolumeMassProperties.Compute(b, True, False, False, False, 1e-10, 1e-12); vols.append(vmp.Volume if vmp else None)
    r.update({"made": True, "IsValid": all(b.IsValid for b in breps), "IsSolid": all(b.IsSolid for b in breps), "faces": sum(b.Faces.Count for b in breps), "volume": sum(vols) if all(v is not None for v in vols) else None, "volumes": vols,
              "surfaces": sorted(set([f.UnderlyingSurface().GetType().Name for b in breps for f in b.Faces]))})
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        for b in breps: doc.Objects.AddBrep(b)
        r["exported"] = bool(doc.Export(OUT + name + ".step"))
    finally:
        doc.Dispose()
    out.append(r)
for name in sorted(made.keys()): record(name, [made[name]])
for name in sorted(many.keys()): record(name, many[name])
