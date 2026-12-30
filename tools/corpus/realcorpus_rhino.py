# Rhino 8 (IronPython / RhinoCommon) side of the real-model corpus (docs/REALCORPUS.md).
# Not run by hand: tools/corpus/realcorpus_run.py prepends FILES ([[id, path], ...]) and BUDGET and sends it through rhino-cli.
# For each file: import it into a headless document and, for every Brep (or Extrusion) that arrives, record whether it
# is valid and closed, its volume (with Rhino's own error estimate), its area and its number of faces. No Boolean here.
import Rhino, json, System

VMP = Rhino.Geometry.VolumeMassProperties
AMP = Rhino.Geometry.AreaMassProperties
clock = System.Diagnostics.Stopwatch.StartNew()
try:
    MESH_ALWAYS
except NameError:
    MESH_ALWAYS = False  # (set by a caller that wants the mesh volume next to Rhino's own, to see how far the two are apart)
MAX_BREPS = 60  # of a file with more objects only the first 60 are measured (the count is recorded in full)

def measure(b):
    e = {}
    e["valid"] = bool(b.IsValid)
    e["solid"] = bool(b.IsSolid)
    e["faces"] = b.Faces.Count
    if e["solid"]:
        e["orientation"] = str(b.SolidOrientation)
        vm = VMP.Compute(b, True, False, False, False, 1e-9, 1e-9)
        if vm is None:
            vm = VMP.Compute(b, True, False, False, False)
        if vm is not None:
            e["volume"] = vm.Volume
            e["volume_err"] = vm.VolumeError
        if vm is None or MESH_ALWAYS:
            # Rhino gives no volume for some valid closed solids (2026-12-03: the chamfered hexagonal heads of
            # 00000457 and 00000529). A weaker judge for those: the volume of Rhino's own fine mesh of the solid.
            try:
                mp = Rhino.Geometry.MeshingParameters.QualityRenderMesh
                mp.Tolerance = 1e-4; mp.MaximumEdgeLength = 0; mp.RefineGrid = True; mp.SimplePlanes = False
                parts = Rhino.Geometry.Mesh.CreateFromBrep(b, mp)
                if parts is not None and len(parts) > 0:
                    mm = Rhino.Geometry.Mesh()
                    for x in parts:
                        mm.Append(x)
                    e["mesh_volume"] = abs(mm.Volume()); e["mesh_closed"] = bool(mm.IsClosed); e["mesh_faces"] = mm.Faces.Count
                    ma = AMP.Compute(mm)
                    if ma is not None:
                        e["mesh_area"] = ma.Area
            except Exception as ex:
                e["mesh_error"] = repr(ex)[:200]
    am = AMP.Compute(b)
    if am is not None:
        e["area"] = am.Area
    return e

def breps_of(doc, objs, depth, out, counts):
    for o in objs:
        g = o.Geometry if hasattr(o, "Geometry") else o
        if isinstance(g, Rhino.Geometry.Brep):
            out.append(g)
        elif isinstance(g, Rhino.Geometry.Extrusion):
            out.append(g.ToBrep())
        elif isinstance(g, Rhino.Geometry.InstanceReferenceGeometry):
            counts["instances"] = counts.get("instances", 0) + 1
        else:
            k = type(g).__name__
            counts[k] = counts.get(k, 0) + 1

out = []
for fid, path in FILES:
    if clock.Elapsed.TotalSeconds > BUDGET:
        break
    p = {"file": fid}
    try:
        sw = System.Diagnostics.Stopwatch.StartNew()
        doc = Rhino.RhinoDoc.CreateHeadless(None)
        try:
            ok = doc.Import(path)
            p["import_ok"] = bool(ok); p["import_s"] = sw.Elapsed.TotalSeconds
            p["tol"] = doc.ModelAbsoluteTolerance; p["units"] = str(doc.ModelUnitSystem)
            bs = []; other = {}
            breps_of(doc, doc.Objects, 0, bs, other)
            # the parts an assembly places: the definitions hold the geometry, the document holds the placements
            defs = 0; inblocks = 0
            for d in doc.InstanceDefinitions:
                if d is None or d.IsDeleted:
                    continue
                defs += 1
                for o in d.GetObjects():
                    g = o.Geometry
                    if isinstance(g, Rhino.Geometry.Brep) or isinstance(g, Rhino.Geometry.Extrusion):
                        inblocks += 1
            p["count"] = len(bs); p["other"] = other; p["block_definitions"] = defs; p["breps_in_blocks"] = inblocks
            p["breps"] = [measure(b) for b in bs[:MAX_BREPS]]
            p["measure_s"] = sw.Elapsed.TotalSeconds - p["import_s"]
        finally:
            doc.Dispose()
    except Exception as ex:
        p["error"] = repr(ex)[:300]
    out.append(p)
