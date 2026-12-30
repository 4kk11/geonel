import Rhino, System, json, math
import Rhino.Geometry as rg
OUT = "samples/rhino_made7/"  # (the caller puts the absolute path in front)
tol = 0.001
# a tube along a curve that starts in the plane z = 0, dips below it and comes up through it again:
# cut by z = 0, the lower part has BOTH its flat faces in the plane z = 0 (one is the tube's own end)
pts = [rg.Point3d(0, 0, 0), rg.Point3d(0.5, 0, -6), rg.Point3d(6, 0.4, -9), rg.Point3d(12, 0, -5), rg.Point3d(12.5, 0.3, 0), rg.Point3d(13, 0, 7)]
rail = rg.Curve.CreateInterpolatedCurve(pts, 3)
pipe = rg.Brep.CreatePipe(rail, 1.6, False, rg.PipeCapMode.Flat, True, tol, 0.01)
tube = pipe[0]
v = rg.VolumeMassProperties.Compute(tube)
if v.Volume < 0: tube.Flip()
cutter = rg.PlaneSurface(rg.Plane.WorldXY, rg.Interval(5, 20), rg.Interval(-8, 8)).ToBrep()
parts = tube.Split(cutter, tol)
out = {"pieces": len(parts) if parts else 0, "made": []}
made = {"tube_whole": tube}
k = 0
for p in (parts or []):
    c = p.CapPlanarHoles(tol)
    if c is None: continue
    vv = rg.VolumeMassProperties.Compute(c)
    if vv.Volume < 0: c.Flip()
    made["tube_part_%d" % k] = c; k += 1
man = []
for name, b in made.items():
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        doc.Objects.AddBrep(b)
        ok = doc.Export(OUT + name + ".step")
    finally:
        doc.Dispose()
    vv = rg.VolumeMassProperties.Compute(b)
    man.append({"name": name, "exported": bool(ok), "IsSolid": b.IsSolid, "IsValid": b.IsValid, "faces": b.Faces.Count, "volume": vv.Volume})
open(OUT + "manifest.json", "w").write(json.dumps(man, indent=1))
out["made"] = man
