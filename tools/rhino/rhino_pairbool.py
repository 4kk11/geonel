#! python3
# rhino_pairbool.py - runs INSIDE Rhino 8 (RhinoCode.exe script <copy made by tools/tb/tb_pair_rhino.py job>). For every pair of the
# job: the two solids (a, b) and the kernel's results of their Booleans, each a STEP file written by tools/tb/tb_pair_out.cpp, are
# imported into headless documents. Recorded, per pair:
#   - each file as Rhino reads it: valid closed solid(s), faces, naked edges, orientation, volume, area, largest edge tolerance, box;
#   - Rhino's OWN Booleans of a and b (Brep.CreateBooleanUnion / Intersection / Difference, the document's tolerance): how many
#     Breps, their volumes; None (Rhino failed) and an empty list (Rhino found nothing) are told apart;
#   - points: is a point in the kernel's result exactly when it should be by a and b (Brep.IsPointInside of Rhino on the three
#     files; no Boolean of Rhino is used)? Points at random in the box of the two, and points a little off every face of a, b
#     and the result, on either side. Points that Rhino cannot place clearly (strictly in differs from loosely in) are left out.
# Nothing of Rhino's settings or of the open document is touched. The result is written after every pair (a run that stops
# leaves what it had). See tools/tb/tb_pair_rhino.py.
import Rhino, json, os, random, time
import System
from System.Collections.Generic import List
JOB = r"@JOB@"
job = json.load(open(JOB, encoding="utf-8"))
G = Rhino.Geometry


def describe(b):
    e = {}
    ok, log = b.IsValidWithLog(); e["valid"] = bool(ok)
    if not ok: e["log"] = str(log)[:400]
    e["solid"] = bool(b.IsSolid); e["manifold"] = bool(b.IsManifold); e["faces"] = b.Faces.Count; e["edges"] = b.Edges.Count; e["vertices"] = b.Vertices.Count
    nk = 0; nm = 0; mt = 0.0
    for ed in b.Edges:
        mt = max(mt, ed.Tolerance)
        if ed.Valence == G.EdgeAdjacency.Naked: nk += 1
        elif ed.Valence == G.EdgeAdjacency.NonManifold: nm += 1
    e["naked"] = nk; e["nonmanifold"] = nm; e["max_edge_tol"] = mt; e["orientation"] = str(b.SolidOrientation)
    if b.IsSolid:
        vm = G.VolumeMassProperties.Compute(b, True, False, False, False, 1e-10, 1e-10)
        if vm is not None: e["volume"] = vm.Volume; e["volume_err"] = vm.VolumeError
    am = G.AreaMassProperties.Compute(b)
    if am is not None: e["area"] = am.Area
    bb = b.GetBoundingBox(True); e["box"] = [bb.Min.X, bb.Min.Y, bb.Min.Z, bb.Max.X, bb.Max.Y, bb.Max.Z]
    return e


def load(fn):  # -> (record, [Brep], the document's tolerance)
    r = {"file": os.path.basename(fn)}; breps = []; tol = None
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        r["import_ok"] = bool(doc.Import(fn)); r["units"] = str(doc.ModelUnitSystem); tol = doc.ModelAbsoluteTolerance; r["abs_tol"] = tol
        objs = []
        for o in doc.Objects:
            g = o.Geometry; e = {"geom": g.GetType().Name}
            b = g if isinstance(g, G.Brep) else (g.ToBrep() if isinstance(g, G.Extrusion) else None)
            if b is not None: b = b.DuplicateBrep(); e.update(describe(b)); breps.append(b)
            elif isinstance(g, G.InstanceReferenceGeometry):  # a solid with voids (BREP_WITH_VOIDS) arrives as a block: one Brep per shell
                idef = doc.InstanceDefinitions.FindId(g.ParentIdefId); sh = []
                for so in (idef.GetObjects() if idef is not None else []):
                    sg = so.Geometry; sb = sg if isinstance(sg, G.Brep) else None
                    if sb is None: sh.append({"geom": sg.GetType().Name}); continue
                    sb = sb.DuplicateBrep(); sb.Transform(g.Xform); sh.append(describe(sb)); breps.append(sb)
                e["shells"] = sh
            objs.append(e)
        r["objects"] = objs
    except Exception as ex:
        r["error"] = str(ex)[:500]
    finally:
        doc.Dispose()
    return r, breps, tol


def blist(bs):
    l = List[G.Brep]()
    for b in bs: l.Add(b)
    return l


def rhino_bool(op, A, B, tol):
    r = {}; t0 = time.time()
    try:
        if op == 0: res = G.Brep.CreateBooleanUnion(blist(A + B), tol)
        elif op == 1: res = G.Brep.CreateBooleanIntersection(blist(A), blist(B), tol)
        else: res = G.Brep.CreateBooleanDifference(blist(A), blist(B), tol)
        r["seconds"] = round(time.time() - t0, 3)
        if res is None: r["returned"] = "None"; return r, None
        res = list(res); r["returned"] = len(res); r["breps"] = [describe(b) for b in res]
        return r, res
    except Exception as ex:
        r["error"] = str(ex)[:300]; r["seconds"] = round(time.time() - t0, 3); return r, None


def inside(bs, p, tol):  # 1 in, 0 out, -1 Rhino does not place it clearly (near the border)
    loose = 0; strict = 0  # by parity: the shells of a solid with voids are separate Breps (in the outer and in a void: out)
    for b in bs:
        if not b.IsSolid: return -1
        if b.IsPointInside(p, tol, False): loose += 1
        if b.IsPointInside(p, tol, True): strict += 1
    if loose != strict: return -1
    return strict % 2


def face_points(bs, d, per):  # points a distance d off the faces, on either side
    pts = []
    for b in bs:
        for f in b.Faces:
            du = f.Domain(0); dv = f.Domain(1); got = 0
            for i in range(1, 8):
                for j in range(1, 8):
                    if got >= per: break
                    u = du.ParameterAt(((i * 3) % 7 + 0.5) / 7.0); v = dv.ParameterAt(((j * 5) % 7 + 0.5) / 7.0)
                    if f.IsPointOnFace(u, v) != G.PointFaceRelation.Interior: continue
                    p = f.PointAt(u, v); n = f.NormalAt(u, v)
                    if not n.IsValid or n.IsTiny(): continue
                    pts.append(p + n * d); pts.append(p - n * d); got += 1
    return pts


def point_check(op, A, B, R, tol, n_random, per_face, seed):
    r = {}; t0 = time.time()
    bb = G.BoundingBox.Empty
    for b in A + B: bb.Union(b.GetBoundingBox(True))
    diag = bb.Diagonal.Length; d = max(1e-3 * diag, 20 * tol); r["offset"] = d
    rnd = random.Random(seed); pts = []
    for _ in range(n_random): pts.append(("random", G.Point3d(bb.Min.X + rnd.random() * (bb.Max.X - bb.Min.X), bb.Min.Y + rnd.random() * (bb.Max.Y - bb.Min.Y), bb.Min.Z + rnd.random() * (bb.Max.Z - bb.Min.Z))))
    ds = [d] + ([max(1e-4 * diag, 20 * tol)] if max(1e-4 * diag, 20 * tol) < d else []); r["offsets"] = ds  # (two distances off the faces)
    for dd in ds:
        for p in face_points(A + B, dd, per_face): pts.append(("operand face", p))
        for p in face_points(R, dd, per_face): pts.append(("result face", p))
    cnt = {}; bad = []; inres = 0; expect_in = 0
    for kind, p in pts:
        a = inside(A, p, tol); b = inside(B, p, tol); c = inside(R, p, tol) if R else 0
        if a < 0 or b < 0 or c < 0: cnt[kind + ", unclear"] = cnt.get(kind + ", unclear", 0) + 1; continue
        want = (a or b) if op == 0 else ((a and b) if op == 1 else (a and not b))
        want = 1 if want else 0; expect_in += want; inres += c
        key = kind + (", agree" if want == c else ", DIFFER"); cnt[key] = cnt.get(key, 0) + 1
        if want != c and len(bad) < 12: bad.append({"kind": kind, "p": [p.X, p.Y, p.Z], "in_a": a, "in_b": b, "in_result": c})
    r["counts"] = cnt; r["differ"] = bad; r["in_result"] = inres; r["should_be_in"] = expect_in; r["seconds"] = round(time.time() - t0, 2)
    return r


out = {"rhino": str(Rhino.RhinoApp.Version), "pairs": [], "done": False}
if os.path.exists(job["out"]) and job.get("resume"):
    try: out = json.load(open(job["out"], encoding="utf-8")); out["done"] = False
    except Exception: pass
have = set(p["id"] for p in out["pairs"])


def save():
    tmp = job["out"] + ".tmp"
    json.dump(out, open(tmp, "w", encoding="utf-8"), indent=1)
    os.replace(tmp, job["out"])


for pj in job["pairs"]:
    if pj["id"] in have: continue
    P = {"id": pj["id"], "ops": {}}; t00 = time.time()
    try:
        P["a"], A, tol = load(pj["a"]); P["b"], B, tolb = load(pj["b"])
        P["tol"] = tol
        okAB = bool(A) and bool(B) and all(x.IsSolid and x.IsValid for x in A + B)
        for opn in ("0", "1", "2"):
            O = {}; op = int(opn); kr = pj["ops"].get(opn)  # None: the kernel has no result for this operation; "" : an empty result
            R = []
            if kr: O["kernel"], R, _ = load(kr)
            elif kr == "": O["kernel"] = {"empty": True}
            if okAB and not job.get("no_boolean"): O["rhino"], _ = rhino_bool(op, A, B, tol)
            if okAB and kr is not None and not job.get("no_points") and (not kr or (R and all(x.IsSolid for x in R))):
                try: O["points"] = point_check(op, A, B, R, tol, job.get("n_random", 2000), job.get("per_face", 6), 12345 + op)
                except Exception as ex: O["points"] = {"error": str(ex)[:300]}
            P["ops"][opn] = O
    except Exception as ex:
        P["error"] = str(ex)[:500]
    P["seconds"] = round(time.time() - t00, 2)
    out["pairs"].append(P); save()
out["done"] = True; save()
print("done", len(out["pairs"]))
