import os
# Rhino 8 (IronPython / RhinoCommon) script: run Rhino's own Booleans on the
# STEP pairs in samples/pairs/ and compare with the kernel's volumes in manifest.json.
# Run inside Rhino via rhino-cli (see the commands at the bottom). Result is in `out`.
# Optional: define NAMES_OVERRIDE = ["box_box", ...] before this source to run a subset.
import Rhino, json, System

PAIRS = os.path.expanduser(os.environ.get('GEONEL_DIR','~/geonel')) + '/samples/pairs/'
RETRY_TOL = 1e-6
TIGHT = True  # also compute volumes with rel 1e-10 / abs 1e-12

try:
    NAMES = NAMES_OVERRIDE
except NameError:
    NAMES = None

manifest = json.loads(open(PAIRS + "manifest.json").read())
if NAMES is not None:
    manifest = [m for m in manifest if m["name"] in NAMES]

VMP = Rhino.Geometry.VolumeMassProperties

def vol(b, tight):
    sw = System.Diagnostics.Stopwatch.StartNew()
    if tight:
        vm = VMP.Compute(b, True, False, False, False, 1e-10, 1e-12)
    else:
        vm = VMP.Compute(b, True, False, False, False)
    sw.Stop()
    if vm is None:
        return None, None, sw.Elapsed.TotalSeconds
    return vm.Volume, vm.VolumeError, sw.Elapsed.TotalSeconds

def brep_info(b):
    e = {}
    valid, log = b.IsValidWithLog()
    e["IsValid"] = valid
    if not valid:
        e["validlog"] = log[:1500]
    e["IsSolid"] = b.IsSolid
    naked = 0
    nonman = 0
    for ed in b.Edges:
        if ed.Valence == Rhino.Geometry.EdgeAdjacency.Naked:
            naked += 1
        elif ed.Valence == Rhino.Geometry.EdgeAdjacency.NonManifold:
            nonman += 1
    e["naked_edges"] = naked
    e["nonmanifold_edges"] = nonman
    e["faces"] = b.Faces.Count
    v, err, t = vol(b, False)
    e["volume"] = v; e["volume_err"] = err; e["vol_s"] = t
    if TIGHT:
        v2, err2, t2 = vol(b, True)
        e["volume_tight"] = v2; e["volume_tight_err"] = err2; e["vol_tight_s"] = t2
    return e

def load_one(path):
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        ok = doc.Import(path)
        tol = doc.ModelAbsoluteTolerance
        breps = []
        for o in doc.Objects:
            g = o.Geometry
            if isinstance(g, Rhino.Geometry.Brep):
                breps.append(g.DuplicateBrep())
            elif isinstance(g, Rhino.Geometry.Extrusion):
                breps.append(g.ToBrep())
        return ok, tol, str(doc.ModelUnitSystem), breps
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
    r = {"tol": tol, "seconds": sw.Elapsed.TotalSeconds}
    if res is None or len(res) == 0:
        r["ok"] = False
        r["returned"] = "None" if res is None else "empty"
        return r
    r["ok"] = True
    r["pieces"] = len(res)
    infos = [brep_info(b) for b in res]
    r["breps"] = infos
    r["all_valid"] = all(i["IsValid"] for i in infos)
    r["all_solid"] = all(i["IsSolid"] for i in infos)
    r["naked_edges"] = sum(i["naked_edges"] for i in infos)
    vs = [i["volume"] for i in infos]
    r["volume"] = None if None in vs else sum(vs)
    if TIGHT:
        vt = [i.get("volume_tight") for i in infos]
        r["volume_tight"] = None if None in vt else sum(vt)
    return r

def cmp(r, kv):
    for key in ("volume", "volume_tight"):
        v = r.get(key)
        if v is not None:
            r[key + "_absdiff"] = v - kv
            r[key + "_reldiff"] = (v - kv) / kv

out = []
for m in manifest:
    name = m["name"]
    p = {"name": name}
    try:
        okA, tolA, unitsA, bA = load_one(PAIRS + name + "_A.step")
        okB, tolB, unitsB, bB = load_one(PAIRS + name + "_B.step")
        p["import"] = {"A_ok": okA, "B_ok": okB, "A_count": len(bA), "B_count": len(bB),
                       "tol_A": tolA, "tol_B": tolB, "units_A": unitsA, "units_B": unitsB}
        if len(bA) != 1 or len(bB) != 1:
            p["error"] = "expected one Brep per file"
            out.append(p); continue
        A = bA[0]; B = bB[0]
        p["A"] = brep_info(A); p["B"] = brep_info(B)
        cmp(p["A"], m["volume_A"]); cmp(p["B"], m["volume_B"])
        tol = tolA
        try:
            tol = TOL_OVERRIDE  # (define TOL_OVERRIDE before this source to run the Booleans at another tolerance)
        except NameError:
            pass
        p["tol"] = tol
        for op in ("union", "intersection", "difference"):
            kv = m[op]
            r = run_op(op, A, B, tol)
            r["kernel"] = kv
            if r["ok"]:
                cmp(r, kv)
            if (not r["ok"]) or (not r["all_solid"]) or (not r["all_valid"]):
                r2 = run_op(op, A, B, RETRY_TOL)
                r2["kernel"] = kv
                if r2["ok"]:
                    cmp(r2, kv)
                r["retry"] = r2
            p[op] = r
    except Exception as ex:
        p["exception"] = repr(ex)
    out.append(p)

# Repeat the run (from the repo root, macOS):
#   python3 -c 'import json,sys; print(json.dumps({"source":open(sys.argv[1]).read(),"result_expression":"json.dumps(out, indent=1)"}))' tools/rhino/rhino_boolcheck.py > "$TMPDIR/params.json"
#   ~/.cargo/bin/rhino-cli --timeout 600 call rhino.run_python "$(cat "$TMPDIR/params.json")" > "$TMPDIR/result.json"
# For a subset, prepend e.g. 'NAMES_OVERRIDE=["box_box"]\n' to the source in the first command.
