#! python3
# rhino_tbout_naked.py - runs INSIDE Rhino 8 (RhinoCode.exe script <copy with @JOB@ filled in>): for each STEP file of the
# job, WHERE the Brep that Rhino makes of it is open. The job: {"files": [...], "out": <json>, "tols": [...]}.
# For every naked edge: the face it belongs to (and that face's surface), its ends, length and tolerance, the naked
# edge nearest to it (the largest distance of 33 points of it from that edge), and the 3D edge against the two curves
# it should be - the trim pulled onto the face's surface. Then: does Brep.JoinNakedEdges close it at each of "tols".
# Only reads: headless documents, nothing saved, no setting of Rhino changed.
import Rhino, json, os
import Rhino.Geometry as rg
JOB = r"@JOB@"
job = json.load(open(JOB, encoding="utf-8"))
out = []


def pt(p): return [p.X, p.Y, p.Z]


def kind(f):
    s = f.UnderlyingSurface()
    return "plane" if f.IsPlanar(1e-9) else ("cyl" if f.IsCylinder(1e-9) else ("sphere" if f.IsSphere(1e-9) else ("cone" if f.IsCone(1e-9) else ("torus" if f.IsTorus(1e-9) else s.GetType().Name))))


for fn in job["files"]:
    r = {"file": os.path.basename(fn)}
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        if job.get("doc_tol"): doc.ModelAbsoluteTolerance = job["doc_tol"]  # (of the headless document only)
        r["import_ok"] = bool(doc.Import(fn)); r["units"] = str(doc.ModelUnitSystem); r["abs_tol"] = doc.ModelAbsoluteTolerance
        objs = []
        for o in doc.Objects:
            g = o.Geometry; e = {"geom": g.GetType().Name}
            if isinstance(g, rg.Brep):
                b = g; e["solid"] = bool(b.IsSolid); e["faces"] = b.Faces.Count; e["edges"] = b.Edges.Count
                bb = b.GetBoundingBox(True); e["diag"] = bb.Diagonal.Length
                e["face_list"] = []
                for f in b.Faces:
                    s = f.UnderlyingSurface(); d = {"i": f.FaceIndex, "kind": kind(f), "loops": f.Loops.Count, "rev": bool(f.OrientationIsReversed), "closed": [bool(s.IsClosed(0)), bool(s.IsClosed(1))],
                         "dom": [[s.Domain(0).T0, s.Domain(0).T1], [s.Domain(1).T0, s.Domain(1).T1]], "trims": sum(l.Trims.Count for l in f.Loops)}
                    am = rg.AreaMassProperties.Compute(f)
                    if am is not None: d["area"] = am.Area
                    e["face_list"].append(d)
                naked = [ed for ed in b.Edges if ed.Valence == rg.EdgeAdjacency.Naked]
                e["naked"] = len(naked); nl = []
                for ed in naked:
                    d = {"edge": ed.EdgeIndex, "tol": ed.Tolerance, "len": ed.GetLength(), "a": pt(ed.PointAtStart), "b": pt(ed.PointAtEnd), "curve": ed.EdgeCurve.GetType().Name, "closed": bool(ed.IsClosed)}
                    tis = list(ed.TrimIndices()); d["trims"] = []
                    for ti in tis:
                        t = b.Trims[ti]; f = t.Face; srf = f.UnderlyingSurface(); td = {"face": f.FaceIndex, "kind": kind(f), "type": str(t.TrimType), "iso": str(t.IsoStatus), "rev3d": bool(t.IsReversed())}
                        # the trim (a curve in the parameters of the surface) on the surface against the 3D edge
                        worst = 0.0; dom = t.Domain; uv = []
                        for k in range(33):
                            q = t.PointAt(dom.T0 + (dom.T1 - dom.T0) * k / 32.0); P = srf.PointAt(q.X, q.Y)
                            ok, tt = ed.ClosestPoint(P)
                            if ok: worst = max(worst, P.DistanceTo(ed.PointAt(tt)))
                            if k in (0, 16, 32): uv.append([q.X, q.Y])
                        td["trim_off_edge"] = worst; td["uv"] = uv
                        # the 3D edge against the surface
                        w2 = 0.0; edom = ed.Domain
                        for k in range(33):
                            P = ed.PointAt(edom.T0 + (edom.T1 - edom.T0) * k / 32.0); ok, u, v = srf.ClosestPoint(P)
                            if ok: w2 = max(w2, P.DistanceTo(srf.PointAt(u, v)))
                        td["edge_off_surface"] = w2; d["trims"].append(td)
                    best = None
                    for other in naked:
                        if other.EdgeIndex == ed.EdgeIndex: continue
                        w = 0.0; edom = ed.Domain
                        for k in range(33):
                            P = ed.PointAt(edom.T0 + (edom.T1 - edom.T0) * k / 32.0); ok, tt = other.ClosestPoint(P)
                            if ok: w = max(w, P.DistanceTo(other.PointAt(tt)))
                        if best is None or w < best[1]: best = (other.EdgeIndex, w, other.GetLength())
                    if best: d["nearest_naked"] = {"edge": best[0], "max_dist": best[1], "its_len": best[2]}
                    nl.append(d)
                e["naked_list"] = nl
                e["join"] = []
                for tol in job.get("tols", []):
                    c = b.DuplicateBrep(); n = c.JoinNakedEdges(tol)
                    e["join"].append({"tol": tol, "joined": n, "solid": bool(c.IsSolid), "naked": sum(1 for x in c.Edges if x.Valence == rg.EdgeAdjacency.Naked), "valid": bool(c.IsValid)})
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
