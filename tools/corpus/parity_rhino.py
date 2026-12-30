# Rhino 8 (IronPython / RhinoCommon) side of the comparison corpus (docs/PARITY.md).
# Not run by hand: tools/corpus/parity_run.py prepends CORPUS, NAMES, BUDGET (and MODE) and sends it through rhino-cli.
#   MODE "bool":    for each pair read <name>_A.step / <name>_B.step and run Rhino's union, intersection and
#                   difference A - B at the tolerance of the document the file was imported into. Result in `out`.
#   MODE "referee": for the pairs in NAMES estimate the volume of A and B and of their intersection by classifying
#                   random points against the two INPUT solids (Brep.IsPointInside; no Boolean involved).
# Only the Boolean call itself is timed (Stopwatch). Volumes, areas and validity are measured afterwards.
import Rhino, json, System

VMP = Rhino.Geometry.VolumeMassProperties
AMP = Rhino.Geometry.AreaMassProperties
clock = System.Diagnostics.Stopwatch.StartNew()

def measure(b):
    e = {}
    valid, log = b.IsValidWithLog()
    e["valid"] = bool(valid)
    if not valid:
        e["validlog"] = log[:300]
    e["solid"] = bool(b.IsSolid)
    naked = 0
    nonman = 0
    for ed in b.Edges:
        if ed.Valence == Rhino.Geometry.EdgeAdjacency.Naked:
            naked += 1
        elif ed.Valence == Rhino.Geometry.EdgeAdjacency.NonManifold:
            nonman += 1
    e["naked"] = naked
    e["nonmanifold"] = nonman
    e["faces"] = b.Faces.Count
    e["orientation"] = str(b.SolidOrientation)
    sw = System.Diagnostics.Stopwatch.StartNew()
    vm = VMP.Compute(b, True, False, False, False, 1e-9, 1e-9)
    if vm is None:
        vm = VMP.Compute(b, True, False, False, False)
    e["vol_s"] = sw.Elapsed.TotalSeconds
    if vm is not None:
        e["volume"] = vm.Volume
        e["volume_err"] = vm.VolumeError
    am = AMP.Compute(b)
    if am is not None:
        e["area"] = am.Area
    return e

def load_one(path):
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        ok = doc.Import(path)
        breps = []
        for o in doc.Objects:
            g = o.Geometry
            if isinstance(g, Rhino.Geometry.Brep):
                breps.append(g.DuplicateBrep())
            elif isinstance(g, Rhino.Geometry.Extrusion):
                breps.append(g.ToBrep())
        return bool(ok), doc.ModelAbsoluteTolerance, str(doc.ModelUnitSystem), breps
    finally:
        doc.Dispose()

def run_op(op, A, B, tol):
    sw = System.Diagnostics.Stopwatch.StartNew()
    if op == "union":
        res = Rhino.Geometry.Brep.CreateBooleanUnion(System.Array[Rhino.Geometry.Brep]([A, B]), tol)
    elif op == "intersection":
        res = Rhino.Geometry.Brep.CreateBooleanIntersection(A, B, tol)
    else:
        res = Rhino.Geometry.Brep.CreateBooleanDifference(A, B, tol)
    sw.Stop()
    r = {"seconds": sw.Elapsed.TotalSeconds}
    if res is None:
        r["returned"] = "null"
        return r
    r["pieces"] = len(res)
    if len(res) == 0:
        r["returned"] = "empty"
        r["volume"] = 0.0; r["area"] = 0.0; r["volume_err"] = 0.0; r["faces"] = 0
        return r
    r["returned"] = "breps"
    infos = [measure(b) for b in res]
    r["valid"] = all(i["valid"] for i in infos)
    r["solid"] = all(i["solid"] for i in infos)
    r["naked"] = sum(i["naked"] for i in infos)
    r["nonmanifold"] = sum(i["nonmanifold"] for i in infos)
    r["faces"] = sum(i["faces"] for i in infos)
    r["orientations"] = sorted(set(i["orientation"] for i in infos))
    r["vol_s"] = sum(i["vol_s"] for i in infos)
    if all("volume" in i for i in infos):
        r["volume"] = sum(i["volume"] for i in infos)
        r["volume_err"] = sum(i["volume_err"] for i in infos)
    if all("area" in i for i in infos):
        r["area"] = sum(i["area"] for i in infos)
    logs = [i["validlog"] for i in infos if "validlog" in i]
    if logs:
        r["validlog"] = logs[0]
    return r

def referee(A, B, n, seed):
    bb = A.GetBoundingBox(True)
    bb.Union(B.GetBoundingBox(True))
    rnd = System.Random(seed)
    lo = bb.Min; d = bb.Max - bb.Min
    na = 0; nb = 0; nab = 0
    for i in range(n):
        p = Rhino.Geometry.Point3d(lo.X + d.X * rnd.NextDouble(), lo.Y + d.Y * rnd.NextDouble(), lo.Z + d.Z * rnd.NextDouble())
        ia = A.IsPointInside(p, 1e-9, False)
        ib = B.IsPointInside(p, 1e-9, False)
        if ia: na += 1
        if ib: nb += 1
        if ia and ib: nab += 1
    return {"n": n, "box_volume": d.X * d.Y * d.Z, "in_A": na, "in_B": nb, "in_both": nab}

try:
    MODE
except NameError:
    MODE = "bool"

out = []
if MODE == "bool":
    # warm-up (the first Boolean of a session pays for loading code)
    w1 = Rhino.Geometry.Box(Rhino.Geometry.Plane.WorldXY, Rhino.Geometry.Interval(0, 2), Rhino.Geometry.Interval(0, 2), Rhino.Geometry.Interval(0, 2)).ToBrep()
    w2 = Rhino.Geometry.Sphere(Rhino.Geometry.Point3d(2, 2, 2), 1.5).ToBrep()
    for op in ("union", "intersection", "difference"):
        run_op(op, w1, w2, 0.001)

for name in NAMES:
    if clock.Elapsed.TotalSeconds > BUDGET:
        break
    p = {"name": name}
    try:
        okA, tolA, unitsA, bA = load_one(CORPUS + name + "_A.step")
        okB, tolB, unitsB, bB = load_one(CORPUS + name + "_B.step")
        p["tol"] = tolA; p["units"] = unitsA
        if len(bA) != 1 or len(bB) != 1:
            p["error"] = "expected one Brep per file, got %d and %d" % (len(bA), len(bB))
            out.append(p); continue
        A = bA[0]; B = bB[0]
        if MODE == "referee":
            p["referee"] = referee(A, B, REFEREE_N, 12345)
            out.append(p); continue
        p["A"] = measure(A); p["B"] = measure(B)
        for op in ("union", "intersection", "difference"):
            try:
                p[op] = run_op(op, A, B, tolA)
            except Exception as ex:
                p[op] = {"returned": "exception", "exception": repr(ex)[:300]}
    except Exception as ex:
        p["error"] = repr(ex)[:300]
    out.append(p)
