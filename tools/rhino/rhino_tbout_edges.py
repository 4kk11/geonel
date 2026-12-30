#! python3
# rhino_tbout_edges.py - runs INSIDE Rhino 8 (RhinoCode.exe script <copy with @JOB@ filled in>): for each STEP file of the
# job {"files": [...], "out": <json>, "most": 12}, the edges of the Brep Rhino makes of it with the largest
# BrepEdge.Tolerance: the kind of the edge's curve, its length, and for each of its trims the kind of the face's surface
# and how far the trim - Rhino's own curve in the parameters of the surface, set onto the surface - is from the edge,
# measured here at 65 points. Also the volume and area of every face-by-face part that can be told: the area of each
# face. Only reads: headless documents, nothing saved, no setting of Rhino changed.
import Rhino, json, os
import Rhino.Geometry as rg
JOB = r"@JOB@"
job = json.load(open(JOB, encoding="utf-8"))
out = []


def kind(f):
    s = f.UnderlyingSurface()
    return "plane" if f.IsPlanar(1e-9) else ("cyl" if f.IsCylinder(1e-9) else ("sphere" if f.IsSphere(1e-9) else ("cone" if f.IsCone(1e-9) else ("torus" if f.IsTorus(1e-9) else s.GetType().Name))))


for fn in job["files"]:
    r = {"file": os.path.basename(fn)}
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        r["import_ok"] = bool(doc.Import(fn)); r["units"] = str(doc.ModelUnitSystem); r["abs_tol"] = doc.ModelAbsoluteTolerance
        objs = []
        for o in doc.Objects:
            b = o.Geometry; e = {"geom": b.GetType().Name}
            if isinstance(b, rg.Brep):
                e["solid"] = bool(b.IsSolid); e["diag"] = b.GetBoundingBox(True).Diagonal.Length
                e["faces"] = [{"i": f.FaceIndex, "kind": kind(f), "srf": f.UnderlyingSurface().GetType().Name, "area": (rg.AreaMassProperties.Compute(f).Area if rg.AreaMassProperties.Compute(f) else None)} for f in b.Faces]
                eds = sorted(b.Edges, key=lambda x: -x.Tolerance)[:job.get("most", 12)]; el = []
                for ed in eds:
                    d = {"edge": ed.EdgeIndex, "tol": ed.Tolerance, "len": ed.GetLength(), "curve": ed.EdgeCurve.GetType().Name, "closed": bool(ed.IsClosed), "trims": []}
                    for ti in ed.TrimIndices():
                        t = b.Trims[ti]; f = t.Face; srf = f.UnderlyingSurface(); worst = 0.0; dom = t.Domain; w2 = 0.0; edom = ed.Domain
                        for k in range(65):
                            q = t.PointAt(dom.T0 + (dom.T1 - dom.T0) * k / 64.0); P = srf.PointAt(q.X, q.Y); ok, tt = ed.ClosestPoint(P)
                            if ok: worst = max(worst, P.DistanceTo(ed.PointAt(tt)))
                            P = ed.PointAt(edom.T0 + (edom.T1 - edom.T0) * k / 64.0); ok, u, v = srf.ClosestPoint(P)
                            if ok: w2 = max(w2, P.DistanceTo(srf.PointAt(u, v)))
                        d["trims"].append({"face": f.FaceIndex, "kind": kind(f), "srf": srf.GetType().Name, "iso": str(t.IsoStatus), "trim_curve": t.TrimCurve.GetType().Name, "trim_off_edge": worst, "edge_off_surface": w2})
                    el.append(d)
                e["edges"] = el
            objs.append(e)
        r["objects"] = objs
    except Exception as ex:
        import traceback
        r["error"] = traceback.format_exc()[-1500:]
    finally:
        doc.Dispose()
    out.append(r)
json.dump({"rhino": str(Rhino.RhinoApp.Version), "results": out}, open(job["out"], "w", encoding="utf-8"), indent=1)
print("done", len(out))
