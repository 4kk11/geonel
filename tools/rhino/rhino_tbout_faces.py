#! python3
# rhino_tbout_faces.py - runs INSIDE Rhino 8 (RhinoCode.exe script <copy with @JOB@ filled in>; tools/tb/tb_out_rhino.py faces): for each
# STEP file of the job, every Brep that Rhino makes of it - also the Breps inside a block, which is how a file arrives that Rhino
# splits into several objects (an open shell and a whole torus; a solid and an untrimmed plane) - and every face of each: its surface
# with its numbers (a plane, cylinder, sphere, cone or torus as Rhino recognises it), its loops, its area (None where Rhino's
# AreaMassProperties gives nothing), its box, the box of its trims in the parameters of the surface; the naked edges with their ends;
# for a closed Brep for which VolumeMassProperties gives nothing: the same with its default and with looser tolerances, and the volume
# of its mesh. The job: {"files": [<path> or {"file": <path>, "tag": ..., "doc_tol": ..., "deep": false}, ...], "out": <json>}.
# Only reads: headless documents, nothing saved, no setting of Rhino changed.
import Rhino, json, os, traceback
import Rhino.Geometry as rg
JOB = r"@JOB@"
job = json.load(open(JOB, encoding="utf-8"))
def pt(p): return [p.X, p.Y, p.Z]
def kind(f):
    d = {}
    try:
        ok, pl = f.TryGetPlane(1e-9)
        if ok: return {"kind": "plane", "o": pt(pl.Origin), "n": pt(pl.Normal)}
        ok, c = f.TryGetCylinder(1e-9)
        if ok: return {"kind": "cyl", "o": pt(c.Center), "a": pt(c.Axis), "r": c.Radius}
        ok, s = f.TryGetSphere(1e-9)
        if ok: return {"kind": "sphere", "o": pt(s.Center), "r": s.Radius}
        ok, c = f.TryGetCone(1e-9)
        if ok: return {"kind": "cone", "apex": pt(c.ApexPoint), "a": pt(c.Axis), "h": c.Height, "r": c.Radius}
        ok, t = f.TryGetTorus(1e-9)
        if ok: return {"kind": "torus", "o": pt(t.Plane.Origin), "a": pt(t.Plane.Normal), "x": pt(t.Plane.XAxis), "R": t.MajorRadius, "r": t.MinorRadius}
    except Exception as ex: d["kind_error"] = str(ex)[:200]
    d["kind"] = f.UnderlyingSurface().GetType().Name; return d
def describe(b, e, deep):
    ok, log = b.IsValidWithLog(); e["valid"] = bool(ok)
    if not ok: e["log"] = str(log)[:600]
    e["solid"] = bool(b.IsSolid); e["faces"] = b.Faces.Count; e["edges"] = b.Edges.Count; e["orientation"] = str(b.SolidOrientation)
    bb = b.GetBoundingBox(True); e["bb"] = [pt(bb.Min), pt(bb.Max)]
    naked = [ed for ed in b.Edges if ed.Valence == rg.EdgeAdjacency.Naked]; e["naked"] = len(naked)
    e["max_edge_tol"] = max([ed.Tolerance for ed in b.Edges] or [0])
    vm = rg.VolumeMassProperties.Compute(b, True, False, False, False, 1e-10, 1e-10) if b.IsSolid else None
    if vm is not None: e["volume"] = vm.Volume; e["volume_err"] = vm.VolumeError
    am = rg.AreaMassProperties.Compute(b)
    if am is not None: e["area"] = am.Area
    if b.IsSolid and vm is None:
        v2 = rg.VolumeMassProperties.Compute(b)
        e["volume_default"] = None if v2 is None else [v2.Volume, v2.VolumeError]
        v3 = rg.VolumeMassProperties.Compute(b, True, False, False, False, 1e-6, 1e-6)
        e["volume_1e-6"] = None if v3 is None else [v3.Volume, v3.VolumeError]
        try:
            ms = rg.Mesh.CreateFromBrep(b, rg.MeshingParameters.QualityRenderMesh); m = rg.Mesh()
            for x in ms: m.Append(x)
            mv = rg.VolumeMassProperties.Compute(m); e["mesh_volume"] = None if mv is None else mv.Volume; e["mesh_closed"] = bool(m.IsClosed)
        except Exception as ex: e["mesh_error"] = str(ex)[:200]
    if not deep: return
    fl = []
    for f in b.Faces:
        s = f.UnderlyingSurface(); d = kind(f); d["i"] = f.FaceIndex; d["srf"] = s.GetType().Name; d["rev"] = bool(f.OrientationIsReversed)
        d["loops"] = [[str(l.LoopType), l.Trims.Count] for l in f.Loops]; d["closed"] = [bool(s.IsClosed(0)), bool(s.IsClosed(1))]
        d["dom"] = [[s.Domain(0).T0, s.Domain(0).T1], [s.Domain(1).T0, s.Domain(1).T1]]
        fb = f.DuplicateFace(False); a = rg.AreaMassProperties.Compute(fb); d["area"] = None if a is None else a.Area
        if a is not None: d["centroid"] = pt(a.Centroid)
        bbf = fb.GetBoundingBox(True); d["bb"] = [pt(bbf.Min), pt(bbf.Max)]
        lb = []
        for l in f.Loops:
            u0 = v0 = 1e300; u1 = v1 = -1e300; sing = 0; seam = 0
            for t in l.Trims:
                if t.TrimType == rg.BrepTrimType.Singular: sing += 1
                if t.TrimType == rg.BrepTrimType.Seam: seam += 1
                dm = t.Domain
                for k in range(17):
                    q = t.PointAt(dm.T0 + (dm.T1 - dm.T0) * k / 16.0); u0 = min(u0, q.X); u1 = max(u1, q.X); v0 = min(v0, q.Y); v1 = max(v1, q.Y)
            lb.append({"u": [u0, u1], "v": [v0, v1], "singular": sing, "seam": seam})
        d["loop_uv"] = lb
        fl.append(d)
    e["face_list"] = fl
    nl = []
    for ed in naked:
        d = {"edge": ed.EdgeIndex, "tol": ed.Tolerance, "len": ed.GetLength(), "a": pt(ed.PointAtStart), "b": pt(ed.PointAtEnd), "mid": pt(ed.PointAtNormalizedLength(0.5)), "curve": ed.EdgeCurve.GetType().Name,
             "faces": [b.Trims[ti].Face.FaceIndex for ti in ed.TrimIndices()]}
        nl.append(d)
    e["naked_list"] = nl
out = []
for it in job["files"]:
    if not isinstance(it, dict): it = {"file": it}
    fn = it["file"]; r = {"file": os.path.basename(fn), "tag": it.get("tag", "")}
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        if it.get("doc_tol"): doc.ModelAbsoluteTolerance = it["doc_tol"]  # (of this headless document only)
        r["import_ok"] = bool(doc.Import(fn)); r["units"] = str(doc.ModelUnitSystem); r["abs_tol"] = doc.ModelAbsoluteTolerance
        objs = []
        for o in doc.Objects:
            g = o.Geometry; e = {"geom": g.GetType().Name}
            if isinstance(g, rg.Brep): describe(g, e, it.get("deep", True))
            elif isinstance(g, rg.InstanceReferenceGeometry):
                idef = doc.InstanceDefinitions.FindId(g.ParentIdefId); sh = []
                for so in (idef.GetObjects() if idef is not None else []):
                    sg = so.Geometry; se = {"geom": sg.GetType().Name}
                    if isinstance(sg, rg.Brep): sb = sg.DuplicateBrep(); sb.Transform(g.Xform); describe(sb, se, it.get("deep", True))
                    sh.append(se)
                e["shells"] = sh
            objs.append(e)
        r["objects"] = objs
    except Exception as ex:
        r["error"] = traceback.format_exc()[-1500:]
    finally:
        doc.Dispose()
    out.append(r)
json.dump({"rhino": str(Rhino.RhinoApp.Version), "results": out, "done": True}, open(job["out"], "w", encoding="utf-8"), indent=1)
print("done", len(out))
