#! python3
# rhino_pairprobe.py - runs INSIDE Rhino 8 (RhinoCode.exe script <a copy with @JOB@ filled in>). A closer look at operations on
# which Rhino and the kernel differ (tools/tb/tb_pair_rhino.py compare). The job (JSON): {"out": path, "cases": [{"id", "a", "b",
# "r" (the kernel's result, or ""), "op" (0, 1, 2), "points": [[x, y, z], ...] (Rhino's units), "tols": [...]}]}. Recorded:
#   - for every point: the distance to a, b, the result and to Rhino's own Boolean; IsPointInside (strictly and loosely) of each
#     at every tolerance of "tols";
#   - Rhino's own Boolean at every tolerance of "tols", and with the two solids in the other order: how many Breps, volumes, faces;
#   - the faces of the kernel's result and of Rhino's Boolean by kind of surface, with the area of each.
# Nothing of Rhino's settings or of the open document is touched (headless documents only).
import Rhino, json, os, time
from System.Collections.Generic import List
JOB = r"@JOB@"
job = json.load(open(JOB, encoding="utf-8"))
G = Rhino.Geometry


def load(fn):
    doc = Rhino.RhinoDoc.CreateHeadless(None); bs = []
    try:
        doc.Import(fn); tol = doc.ModelAbsoluteTolerance
        for o in doc.Objects:
            g = o.Geometry
            b = g if isinstance(g, G.Brep) else (g.ToBrep() if isinstance(g, G.Extrusion) else None)
            if b is not None: bs.append(b.DuplicateBrep())
    finally:
        doc.Dispose()
    return bs, tol


def blist(bs):
    l = List[G.Brep]()
    for b in bs: l.Add(b)
    return l


def boolean(op, A, B, tol):
    t0 = time.time()
    try:
        if op == 0: res = G.Brep.CreateBooleanUnion(blist(A + B), tol)
        elif op == 1: res = G.Brep.CreateBooleanIntersection(blist(A), blist(B), tol)
        else: res = G.Brep.CreateBooleanDifference(blist(A), blist(B), tol)
    except Exception as ex:
        return {"error": str(ex)[:200]}, []
    if res is None: return {"returned": "None", "seconds": round(time.time() - t0, 3)}, []
    res = list(res); e = {"returned": len(res), "seconds": round(time.time() - t0, 3), "breps": []}
    for b in res:
        d = {"solid": bool(b.IsSolid), "valid": bool(b.IsValid), "faces": b.Faces.Count}
        if b.IsSolid:
            vm = G.VolumeMassProperties.Compute(b, True, False, False, False, 1e-10, 1e-10)
            if vm is not None: d["volume"] = vm.Volume
        e["breps"].append(d)
    return e, res


def kind(f):
    s = f.UnderlyingSurface()
    ok, pl = f.TryGetPlane(1e-9)
    if ok: return "plane", [round(pl.Normal.X, 6), round(pl.Normal.Y, 6), round(pl.Normal.Z, 6), round(pl.Normal * G.Vector3d(pl.Origin), 6)]
    ok, cy = f.TryGetCylinder(1e-9)
    if ok: return "cylinder", [round(cy.Radius, 6), round(cy.Axis.X, 6), round(cy.Axis.Y, 6), round(cy.Axis.Z, 6), round(cy.Center.X, 4), round(cy.Center.Y, 4), round(cy.Center.Z, 4)]
    ok, sp = f.TryGetSphere(1e-9)
    if ok: return "sphere", [round(sp.Radius, 6), round(sp.Center.X, 4), round(sp.Center.Y, 4), round(sp.Center.Z, 4)]
    ok, co = f.TryGetCone(1e-9)
    if ok: return "cone", [round(co.Radius, 6), round(co.Height, 6)]
    ok, to = f.TryGetTorus(1e-9)
    if ok: return "torus", [round(to.MajorRadius, 6), round(to.MinorRadius, 6), round(to.Plane.Origin.X, 4), round(to.Plane.Origin.Y, 4), round(to.Plane.Origin.Z, 4)]
    return s.GetType().Name, []


def faces(bs):
    out = []
    for b in bs:
        for f in b.Faces:
            k, par = kind(f); am = G.AreaMassProperties.Compute(f)
            out.append({"kind": k, "par": par, "area": None if am is None else am.Area, "loops": f.Loops.Count, "edges": sum(l.Trims.Count for l in f.Loops)})
    return out


def where(bs, p, tols):
    if not bs: return None
    e = {"distance": min(b.ClosestPoint(p).DistanceTo(p) for b in bs), "in": {}}
    for t in tols:
        e["in"]["%g" % t] = {"strict": any(b.IsPointInside(p, t, True) for b in bs if b.IsSolid), "loose": any(b.IsPointInside(p, t, False) for b in bs if b.IsSolid)}
    # (a judge that is not IsPointInside: how many times a half line from the point crosses the Breps - odd: inside. Three directions.)
    e["crossings_of_a_half_line"] = []
    for d in (G.Vector3d(0.577, 0.211, 0.789), G.Vector3d(-0.323, 0.869, 0.375), G.Vector3d(0.127, -0.441, -0.888)):
        n = 0; bb = G.BoundingBox.Empty
        for b in bs: bb.Union(b.GetBoundingBox(True))
        d.Unitize(); ln = G.LineCurve(p, p + d * (bb.Diagonal.Length + p.DistanceTo(bb.Center)) * 2)
        for b in bs:
            ok, crv, pts = G.Intersect.Intersection.CurveBrep(ln, b, 1e-6)
            n += (len(pts) if pts is not None else 0) + (1000 * len(crv) if crv is not None else 0)  # (an overlap: not a clean count)
        e["crossings_of_a_half_line"].append(n)
    return e


out = {"cases": []}
for c in job["cases"]:
    C = {"id": c["id"], "op": c["op"]}
    try:
        A, tol = load(c["a"]); B, _ = load(c["b"]); R = load(c["r"])[0] if c.get("r") else []
        C["tol"] = tol; tols = c.get("tols") or [tol]
        C["rhino"] = {}; own = []
        for t in tols:
            C["rhino"]["%g" % t], res = boolean(c["op"], A, B, t)
            if t == tol or not own: own = res
        C["rhino_other_order"], _ = boolean(c["op"], B, A, tol)
        C["points"] = [{"p": p, "a": where(A, G.Point3d(*p), tols), "b": where(B, G.Point3d(*p), tols), "result": where(R, G.Point3d(*p), tols), "rhinos_boolean": where(own, G.Point3d(*p), tols)} for p in c.get("points", [])]
        if c.get("faces"): C["faces"] = {"a": faces(A), "b": faces(B), "kernel": faces(R), "rhino": faces(own)}
    except Exception as ex:
        C["error"] = str(ex)[:400]
    out["cases"].append(C)
    json.dump(out, open(job["out"] + ".tmp", "w", encoding="utf-8"), indent=1)
out["done"] = True
json.dump(out, open(job["out"] + ".tmp", "w", encoding="utf-8"), indent=1); os.replace(job["out"] + ".tmp", job["out"])
print("done", len(out["cases"]))
