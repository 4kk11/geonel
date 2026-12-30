#! python3
# The worker of Rhino 8, run by its script server: RhinoCode.exe -r <pipe> script <a copy of this with the folder filled in>.
# Requests are files <folder>/req_<n>.json (n = 1, 2, ...), the answers lines of <folder>/ans_<n>.jsonl; `stop` ends it.
# Every operand is read into a document of its own without a window (millimetres); the documents of the user are not touched.
import json, os, statistics, time
import Rhino
from System import Array
G = Rhino.Geometry; FOLDER = r"@FOLDER@"; MM3 = 1e-9; LIMIT_IDLE = 1800
out = None


def say(o): out.write(json.dumps(o) + "\n"); out.flush()
def ms(): return time.perf_counter() * 1e3


def read(p):
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        doc.ModelUnitSystem = Rhino.UnitSystem.Millimeters
        if not doc.Import(p): raise ValueError("the STEP file is not read")
        b = []
        for o in doc.Objects:
            g = o.Geometry
            if isinstance(g, G.Brep): b.append(g.DuplicateBrep())
            elif isinstance(g, G.Extrusion): b.append(g.ToBrep())
        if not b: raise ValueError("the file holds no Brep")
        k = Rhino.RhinoMath.UnitScale(doc.ModelUnitSystem, Rhino.UnitSystem.Millimeters)
        if abs(k - 1) > 1e-12:
            for x in b: x.Transform(G.Transform.Scale(G.Point3d.Origin, k))
        return b, doc.ModelAbsoluteTolerance * k
    finally: doc.Dispose()


def volume(b):
    m = G.VolumeMassProperties.Compute(b, True, False, False, False, 1e-6, 1e-6) or G.VolumeMassProperties.Compute(b, True, False, False, False)
    return m.Volume if m else None


def solve(q, a, b, tol):
    """on copies: a Brep keeps what was worked out about it"""
    x = Array[G.Brep]([s.DuplicateBrep() for s in a]); y = Array[G.Brep]([s.DuplicateBrep() for s in b]); op = q["op"]; two = q["kind"] == "bool"; t = ms()
    if q["kind"] == "split": r = G.Brep.CreateBooleanSplit(x[0], y[0], tol)
    elif op == "union":
        z = Array[G.Brep](list(x) + list(y)); t = ms(); r = G.Brep.CreateBooleanUnion(z, tol)
    elif op == "intersection": r = G.Brep.CreateBooleanIntersection(x[0], y[0], tol) if two else G.Brep.CreateBooleanIntersection(x, y, tol)
    else: r = G.Brep.CreateBooleanDifference(x[0], y[0], tol) if two else G.Brep.CreateBooleanDifference(x, y, tol)
    d = ms() - t; return (None if r is None else list(r)), d


def check(r):
    t = ms(); ok = all(b.IsValid and b.IsSolid for b in r); v = [volume(b) for b in r]; return ms() - t, ok, v


def operands(q):
    a, b = [], []; tol = None
    for l, f in ((a, q["a"]), (b, q["b"])):
        for p in f: s, t = read(p); l.extend(s); tol = t if tol is None else tol
    return a, b, tol


def run(q):
    i = q["id"]; r = {}; cut = q["kind"] == "split"
    try:
        say({"id": i, "phase": "read"}); t = ms(); a, b, tol = operands(q); r["read_ms"] = ms() - t; r["tolerance_m"] = tol * 1e-3
        if not all(s.IsSolid for s in a + ([] if cut else b)): return dict(r, status="input", why="an operand is not a closed solid here")
        v = [volume(s) for s in a + ([] if cut else b)]; r["input_volumes"] = [None if x is None else x * MM3 for x in v]
    except Exception as e: return dict(r, status="input", why=str(e)[:200])
    say(dict(r, id=i, phase="op"))
    try:
        x, first = solve(q, a, b, tol); r["first_ms"] = first; more = []
        if first <= 1e3 * q["slow"]: more = [solve(q, a, b, tol)[1] for _ in range(q["reps"])]
        r["op_all"] = more or [first]; r["op_ms"] = statistics.median(r["op_all"])
    except Exception as e: return dict(r, status="refused", kind="exception", why=str(e)[:200])
    if not x: return dict(r, status="refused", nothing=True, kind="null" if x is None else "empty list", why="returns null" if x is None else "returns an empty list")  # (the same for "they do not meet" and "it failed")
    say(dict(r, id=i, phase="check")); ck = []
    for _ in range(q["reps"]):
        d, ok, v = check(x); ck.append(r["op_ms"] + d)
        if d > 1e3 * q["slow"]: break
    told = None not in v; r.update(checked_ms=statistics.median(ck), closed=bool(ok), solids=len(x), faces=sum(s.Faces.Count for s in x), part_volumes=[None if y is None else y * MM3 for y in v], volume=sum(v) * MM3 if told else None)
    say(dict(r, id=i, phase="write")); doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        doc.ModelUnitSystem = Rhino.UnitSystem.Millimeters
        for s in x: doc.Objects.AddBrep(s)
        t = ms(); doc.Export(q["out"]); r["write_ms"] = ms() - t
    except Exception as e: r["write_note"] = str(e)[:200]
    finally: doc.Dispose()
    if not ok or not told: return dict(r, status="invalid", why="a Brep of the result is not a valid closed solid" if not ok else "the volume is not told")
    return dict(r, status="solved")


def flags(b, pts, budget):
    o = []; end = time.monotonic() + budget
    for p in pts:
        if time.monotonic() > end: break
        o.append("1" if b.IsPointInside(p, 1e-6, False) else "0")
    return "".join(o).ljust(len(pts), "?")


def classify(q):
    i = q["id"]
    try:
        say({"id": i, "phase": "read"}); a, b, tol = operands(q); pts = [G.Point3d(*[1e3 * float(x) for x in l.split()]) for l in open(q["points"], encoding="ascii")]
        say({"id": i, "phase": "points"}); r = {"status": "ok", "inputs": [flags(s, pts, q["budget"]) for s in a + ([] if q["kind"] == "split" else b)], "parts": None}
    except Exception as e: return {"status": "input", "why": str(e)[:200]}
    say({"id": i, "phase": "op"})
    try:
        x = solve(q, a, b, tol)[0]
        if x: r["parts"] = [flags(s, pts, q["budget"]) for s in x]
    except Exception: pass
    return r


def opened(p, mode):
    """a file that was put there this moment can be held by another program (a virus scanner) for an instant: not a reason to end"""
    for n in range(200):
        try: return open(p, mode, encoding="utf-8")
        except OSError:
            if n == 199: raise
            time.sleep(0.01)


def main():
    global out
    m = G.Box(G.Plane.WorldXY, G.Interval(0, 10), G.Interval(0, 10), G.Interval(0, 10)).ToBrep(); s = G.Sphere(G.Point3d(10, 10, 10), 3).ToBrep()
    for _ in range(5): check(solve({"kind": "bool", "op": "union"}, [m], [s], 0.001)[0])  # (warm)
    n = 1; last = time.time()
    while time.time() - last < LIMIT_IDLE:
        p = os.path.join(FOLDER, "req_%d.json" % n)
        if os.path.exists(os.path.join(FOLDER, "stop")): break
        if not os.path.exists(p): time.sleep(0.003); continue
        f = opened(p, "r"); q = json.load(f); f.close(); out = opened(os.path.join(FOLDER, "ans_%d.jsonl" % n), "w"); say({"id": q["id"], "phase": "read"})
        try: r = {"kinds": ["bool", "many", "split"], "version": "Rhino " + str(Rhino.RhinoApp.Version)} if q["cmd"] == "hello" else (run if q["cmd"] == "run" else classify)(q)
        except Exception as e: r = {"status": "error", "why": str(e)[:200]}
        say(dict(r, id=q["id"], done=True)); out.close(); n += 1; last = time.time()


main()
