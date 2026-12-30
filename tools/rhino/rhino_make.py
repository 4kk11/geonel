import os
# rhino_make.py - makes solids in Rhino 8 (primitives, Rhino's own Booleans, a lofted and a revolved free-form solid),
# writes each as a STEP file and records Rhino's volume: files made by Rhino, to test the kernel's reader on
# (tools/corpus/stepcheck). Run through rhino-cli (see docs/M5_ENGINE.md). Works in headless documents only.
import Rhino, System, json
import Rhino.Geometry as rg
OUT = os.path.expanduser(os.environ.get('GEONEL_DIR','~/geonel')) + '/samples/rhino_made/'
tol = 0.001
def box(x0, y0, z0, x1, y1, z1): return rg.Box(rg.Plane.WorldXY, rg.Interval(x0, x1), rg.Interval(y0, y1), rg.Interval(z0, z1)).ToBrep()
def cyl(cx, cy, z0, z1, r): return rg.Cylinder(rg.Circle(rg.Plane(rg.Point3d(cx, cy, z0), rg.Vector3d.ZAxis), r), z1 - z0).ToBrep(True, True)
def ball(cx, cy, cz, r): return rg.Sphere(rg.Point3d(cx, cy, cz), r).ToBrep()
def first(a): return a[0] if a is not None and len(a) > 0 else None
made = {}
made["box"] = box(0, 0, 0, 20, 30, 10)
made["cylinder"] = cyl(0, 0, 0, 30, 10)
made["sphere"] = ball(0, 0, 0, 10)
made["cone"] = rg.Cone(rg.Plane(rg.Point3d(0, 0, 20), -rg.Vector3d.ZAxis), 20, 10).ToBrep(True)
made["torus"] = rg.Torus(rg.Plane.WorldXY, 20, 5).ToRevSurface().ToBrep()
made["box_minus_cylinder"] = first(rg.Brep.CreateBooleanDifference(box(-20, -20, 0, 20, 20, 10), cyl(3, 2, -5, 15, 8), tol))
made["box_minus_sphere"] = first(rg.Brep.CreateBooleanDifference(box(-10, -10, -10, 10, 10, 10), ball(10, 8, 6, 9), tol))
made["cylinder_cross"] = first(rg.Brep.CreateBooleanDifference(cyl(0, 0, 0, 30, 20), rg.Cylinder(rg.Circle(rg.Plane(rg.Point3d(-30, 2.5, 10), rg.Vector3d.XAxis), 6), 60).ToBrep(True, True), tol))
made["plate_with_holes"] = box(0, 0, 0, 60, 40, 5)
for (x, y) in [(10, 10), (30, 10), (50, 10), (10, 30), (30, 30), (50, 30)]:
    made["plate_with_holes"] = first(rg.Brep.CreateBooleanDifference(made["plate_with_holes"], cyl(x, y, -1, 6, 4), tol))
# free-form: a lofted solid (three closed curves, capped), a revolved cubic profile (capped), and the loft minus a box
def closed(pts, z): return rg.Curve.CreateInterpolatedCurve([rg.Point3d(x, y, z) for (x, y) in pts] + [rg.Point3d(pts[0][0], pts[0][1], z)], 3, rg.CurveKnotStyle.ChordPeriodic)
c0 = closed([(10, 0), (0, 12), (-10, 0), (0, -8)], 0); c1 = closed([(6, 0), (0, 7), (-7, 0), (0, -6)], 12); c2 = closed([(9, 0), (0, 9), (-9, 0), (0, -11)], 25)
loft = rg.Brep.CreateFromLoft([c0, c1, c2], rg.Point3d.Unset, rg.Point3d.Unset, rg.LoftType.Normal, False)
made["loft"] = loft[0].CapPlanarHoles(tol) if loft is not None and len(loft) > 0 else None
prof = rg.Curve.CreateControlPointCurve([rg.Point3d(10, 0, 0), rg.Point3d(30, 0, 10), rg.Point3d(5, 0, 20), rg.Point3d(20, 0, 30), rg.Point3d(10, 0, 40)], 3)
rev = rg.RevSurface.Create(prof, rg.Line(rg.Point3d(0, 0, 0), rg.Point3d(0, 0, 1)))
made["revolved"] = rev.ToBrep().CapPlanarHoles(tol) if rev is not None else None
made["loft_minus_box"] = first(rg.Brep.CreateBooleanDifference(made["loft"], box(2, 1, 8, 30, 30, 18), tol)) if made["loft"] is not None else None
made["revolved_minus_cylinder"] = first(rg.Brep.CreateBooleanDifference(made["revolved"], rg.Cylinder(rg.Circle(rg.Plane(rg.Point3d(-40, 2.5, 18), rg.Vector3d.XAxis), 6), 80).ToBrep(True, True), tol)) if made["revolved"] is not None else None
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
