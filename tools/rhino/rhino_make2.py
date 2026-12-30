# rhino_make2.py - a second, wider set of solids made in Rhino 8 and written by Rhino as STEP: free-form solids (loft,
# revolution, pipe, extrusion, ellipsoid) and Rhino's own Booleans of them with boxes, cylinders, spheres and cones,
# rounded edges, shrunk faces. With Rhino's volume for each (manifest.json). For tools/corpus/stepcheck and tests.
# Run through rhino-cli (docs/M5_ENGINE.md). OUT is put in front by the caller.
import Rhino, System, json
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
made = {}
c0 = closed([(10, 0), (0, 12), (-10, 0), (0, -8)], 0); c1 = closed([(6, 0), (0, 7), (-7, 0), (0, -6)], 12); c2 = closed([(9, 0), (0, 9), (-9, 0), (0, -11)], 25)
loft = rg.Brep.CreateFromLoft([c0, c1, c2], rg.Point3d.Unset, rg.Point3d.Unset, rg.LoftType.Normal, False)
L = outward(loft[0].CapPlanarHoles(tol)) if loft is not None and len(loft) > 0 else None
prof = rg.Curve.CreateControlPointCurve([rg.Point3d(10, 0, 0), rg.Point3d(30, 0, 10), rg.Point3d(5, 0, 20), rg.Point3d(20, 0, 30), rg.Point3d(10, 0, 40)], 3)
rev = rg.RevSurface.Create(prof, rg.Line(rg.Point3d(0, 0, 0), rg.Point3d(0, 0, 1)))
V = outward(rev.ToBrep().CapPlanarHoles(tol)) if rev is not None else None
X, Y, Z = rg.Vector3d.XAxis, rg.Vector3d.YAxis, rg.Vector3d.ZAxis
made["loft_out"] = L
made["loft_diff_box"] = diff(L, box(2, 1, 8, 30, 30, 18))
made["loft_and_box"] = inter(L, box(2, 1, 8, 30, 30, 18))
made["loft_diff_sphere"] = diff(L, ball(8, 3, 13, 6))
made["loft_diff_cylz"] = diff(L, cyl(rg.Point3d(1.5, 0.5, -5), Z, 3, 40))
made["loft_diff_cylx"] = diff(L, cyl(rg.Point3d(-30, 1.5, 11), X, 3.5, 60))
made["loft_diff_cone"] = diff(L, rg.Cone(rg.Plane(rg.Point3d(1, 2, 32), -Z), 30, 9).ToBrep(True))
made["loft_diff_two"] = diff(diff(L, box(2, 1, 8, 30, 30, 18)), cyl(rg.Point3d(-3.5, -1.5, -5), Z, 2, 40))
made["rev_or_box"] = union(V, box(-4, -3, 12, 35, 6, 27))
made["rev_diff_box"] = diff(V, box(-4, -3, 12, 35, 6, 27))
made["rev_and_box"] = inter(V, box(-4, -3, 12, 35, 6, 27))
made["rev_diff_sphere"] = diff(V, ball(18, 2, 21, 9))
made["rev_diff_two"] = diff(diff(V, rg.Cylinder(rg.Circle(rg.Plane(rg.Point3d(-40, 2.5, 18), X), 6), 80).ToBrep(True, True)), box(-3, -40, 28, 4, 40, 45))
rail = rg.Curve.CreateInterpolatedCurve([rg.Point3d(0, 0, 0), rg.Point3d(10, 5, 8), rg.Point3d(20, -3, 15), rg.Point3d(32, 4, 20)], 3)
pipe = first(rg.Brep.CreatePipe(rail, 3.0, False, rg.PipeCapMode.Flat, True, tol, 0.01))
P = outward(pipe)
made["pipe"] = P
made["pipe_diff_box"] = diff(P, box(8, -10, 4, 16, 10, 30))
made["pipe_or_sphere"] = union(P, ball(18, -1, 13, 5))
ex = rg.Extrusion.Create(closed([(12, 0), (3, 9), (-9, 2), (-2, -10)], 0), 14, True)
E = outward(ex.ToBrep()) if ex is not None else None
made["extrusion"] = E
made["extrusion_diff_cyl"] = diff(E, cyl(rg.Point3d(-30, 0.5, 7.5), X, 3, 60))
made["extrusion_diff_sphere"] = diff(E, ball(9, 4, 14, 5))
ell = rg.Sphere(rg.Point3d(0, 0, 0), 1.0).ToNurbsSurface(); ell.Transform(rg.Transform.Scale(rg.Plane.WorldXY, 14, 9, 6))
EL = outward(rg.Brep.CreateFromSurface(ell))
made["ellipsoid"] = EL
made["ellipsoid_diff_box"] = diff(EL, box(3, -2, -1.5, 20, 12, 10))
made["ellipsoid_diff_cyl"] = diff(EL, cyl(rg.Point3d(2.5, 1.5, -10), Z, 3, 20))
T = rg.Torus(rg.Plane.WorldXY, 20, 5).ToRevSurface().ToBrep()
made["torus_diff_sphere"] = diff(T, ball(21, 2, 3, 6))
made["torus_diff_box"] = diff(T, box(3, -30, -20, 40, 30, 2))
b = box(0, 0, 0, 30, 20, 10)
fil = rg.Brep.CreateFilletEdges(b, [0, 1, 2, 3], [2.0] * 4, [2.0] * 4, rg.BlendType.Fillet, rg.RailType.RollingBall, tol)
made["box_filleted"] = first(fil)
sh = diff(L, box(2, 1, 8, 30, 30, 18))
if sh is not None:
    sh = sh.DuplicateBrep(); sh.Faces.ShrinkFaces(); made["loft_diff_box_shrunk"] = sh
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
