#! python3
# rhino_tbout.py - runs INSIDE Rhino 8 (rhinocode script <copy made by tools/tb/tb_out_rhino.py job>): imports each STEP file of the job into
# a headless document and records whether it is a valid closed solid, its faces, naked edges and volume. See tools/tb/tb_out_rhino.py.
import Rhino, json, os
JOB = r"@JOB@"  # (tools/tb/tb_out_rhino.py job writes a copy of this file with the path filled in: build/realcorpus/rhino_tbout_run.py)
job = json.load(open(JOB, encoding="utf-8"))
def describe(b, e):
        ok, log = b.IsValidWithLog(); e["valid"] = bool(ok)
        if not ok: e["log"] = str(log)[:600]
        e["solid"] = bool(b.IsSolid); e["manifold"] = bool(b.IsManifold); e["faces"] = b.Faces.Count; e["edges"] = b.Edges.Count; e["vertices"] = b.Vertices.Count
        nk = 0; nm = 0; mt = 0.0
        for ed in b.Edges:
            mt = max(mt, ed.Tolerance)
            if ed.Valence == Rhino.Geometry.EdgeAdjacency.Naked: nk += 1
            elif ed.Valence == Rhino.Geometry.EdgeAdjacency.NonManifold: nm += 1
        e["naked"] = nk; e["nonmanifold"] = nm; e["max_edge_tol"] = mt
        e["orientation"] = str(b.SolidOrientation)
        if b.IsSolid:
            vm = Rhino.Geometry.VolumeMassProperties.Compute(b, True, False, False, False, 1e-10, 1e-10)
            if vm is not None: e["volume"] = vm.Volume; e["volume_err"] = vm.VolumeError
            else:  # (Rhino gives no volume for some valid closed Breps - cones cut by the flats of a nut, 2026-12-11: the volume of its mesh, for a weak comparison)
                try:
                    m = Rhino.Geometry.Mesh()
                    for x in Rhino.Geometry.Mesh.CreateFromBrep(b, Rhino.Geometry.MeshingParameters.QualityRenderMesh): m.Append(x)
                    mv = Rhino.Geometry.VolumeMassProperties.Compute(m)
                    if mv is not None: e["mesh_volume"] = mv.Volume; e["mesh_closed"] = bool(m.IsClosed)
                except Exception as ex: e["mesh_error"] = str(ex)[:200]
        am = Rhino.Geometry.AreaMassProperties.Compute(b)
        if am is not None: e["area"] = am.Area
        kinds = {}
        for f in b.Faces:
            s = f.UnderlyingSurface(); k = "plane" if f.IsPlanar(1e-9) else ("cyl" if f.IsCylinder(1e-9) else ("sphere" if f.IsSphere(1e-9) else ("cone" if f.IsCone(1e-9) else ("torus" if f.IsTorus(1e-9) else s.GetType().Name))))
            kinds[k] = kinds.get(k, 0) + 1
        e["kinds"] = kinds


out = []
for fn in job["files"]:
    r = {"file": os.path.basename(fn)}
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        if job.get("doc_tol"): doc.ModelAbsoluteTolerance = job["doc_tol"]  # (of this headless document only; nothing of Rhino's settings is changed)
        r["import_ok"] = bool(doc.Import(fn))
        r["units"] = str(doc.ModelUnitSystem); r["abs_tol"] = doc.ModelAbsoluteTolerance
        objs = []
        for o in doc.Objects:
            g = o.Geometry; e = {"geom": g.GetType().Name}
            b = g if isinstance(g, Rhino.Geometry.Brep) else (g.ToBrep() if isinstance(g, Rhino.Geometry.Extrusion) else None)
            if b is not None: describe(b, e)
            elif isinstance(g, Rhino.Geometry.InstanceReferenceGeometry):  # a solid with voids (BREP_WITH_VOIDS) arrives as a block: one Brep per shell
                idef = doc.InstanceDefinitions.FindId(g.ParentIdefId); sh = []
                for so in (idef.GetObjects() if idef is not None else []):
                    sg = so.Geometry; se = {"geom": sg.GetType().Name}
                    if isinstance(sg, Rhino.Geometry.Brep): sb = sg.DuplicateBrep(); sb.Transform(g.Xform); describe(sb, se)
                    sh.append(se)
                e["shells"] = sh
            objs.append(e)
        r["objects"] = objs
    except Exception as ex:
        r["error"] = str(ex)[:500]
    finally:
        doc.Dispose()
    out.append(r)
json.dump({"rhino": str(Rhino.RhinoApp.Version), "results": out}, open(job["out"], "w", encoding="utf-8"), indent=1)
print("done", len(out))
