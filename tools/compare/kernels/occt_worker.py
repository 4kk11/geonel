"""The worker of OCCT (cadquery-ocp), run by the Python of its own environment. Requests: JSON lines on stdin; answers: JSON
lines on stdout (tools/compare/kernels/base.py has the form). OCCT reads into millimetres, whatever the unit of the file."""
import json, os, statistics, sys, time
if os.name == "nt":  # (base.full_speed, for this process: the python.exe of an environment starts another one, which does the work)
    import ctypes
    ctypes.windll.kernel32.SetProcessInformation(ctypes.c_void_p(-1), 4, (ctypes.c_ulong * 3)(1, 1, 0), 12)

REAL = os.fdopen(os.dup(1), "w", encoding="utf-8", newline="\n")
os.dup2(2, 1)  # (what the library prints must not stand between the answers)

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse, BRepAlgoAPI_Splitter
from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeSphere
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.TopAbs import TopAbs_FACE, TopAbs_IN, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS_Shape
from OCP.collections import List_TopoDS_Shape
from OCP.gp import gp_Pnt

OPS = {"union": BRepAlgoAPI_Fuse, "intersection": BRepAlgoAPI_Common, "difference": BRepAlgoAPI_Cut, "split": BRepAlgoAPI_Splitter}
MM3 = 1e-9


def say(o): REAL.write(json.dumps(o) + "\n"); REAL.flush()
def ms(): return time.perf_counter() * 1e3


def parts(shape, kind):
    r, e = [], TopExp_Explorer(shape, kind)
    while e.More(): r.append(e.Current()); e.Next()
    return r


def read(path, sheet=False):
    r = STEPControl_Reader()
    if r.ReadFile(path) != IFSelect_RetDone: raise ValueError("the STEP file is not read")
    r.TransferRoots(); s = r.OneShape()
    got = parts(s, TopAbs_SHELL if sheet else TopAbs_SOLID)
    if sheet and not got: got = parts(s, TopAbs_FACE)
    if not got: raise ValueError("the file holds no " + ("surface" if sheet else "solid"))
    return got


def volume(s):
    p = GProp_GProps(); BRepGProp.VolumeProperties_s(s, p, 1e-6, False, False); return p.Mass()


def solve(op, a, b):
    """a fresh copy of the operands (an operation may widen the tolerances of its operands), then the operation, timed"""
    x, y = List_TopoDS_Shape(), List_TopoDS_Shape()
    for s in a: x.Append(BRepBuilderAPI_Copy(s).Shape())
    for s in b: y.Append(BRepBuilderAPI_Copy(s).Shape())
    t = ms(); f = OPS[op](); f.SetRunParallel(False); f.SetArguments(x); f.SetTools(y); f.Build(); d = ms() - t
    if not f.IsDone(): raise RuntimeError("the operation reports an error")
    return f.Shape(), d


def check(shape):
    t = ms(); s = parts(shape, TopAbs_SOLID); ok = BRepCheck_Analyzer(shape).IsValid() if s else True; v = [volume(x) for x in s]
    return ms() - t, ok, v


def run(q):
    i, op = q["id"], "split" if q["kind"] == "split" else q["op"]; r = {}
    try:
        say({"id": i, "phase": "read"}); t = ms(); a = [s for p in q["a"] for s in read(p)]; b = [s for p in q["b"] for s in read(p, op == "split")]; r["read_ms"] = ms() - t
        r["input_volumes"] = [volume(s) * MM3 for s in a + (b if op != "split" else [])]
        if not all(BRepCheck_Analyzer(s).IsValid() for s in a + b): r["input_note"] = "BRepCheck does not call an operand valid"
    except Exception as e: return dict(r, status="input", why=str(e)[:200])
    say(dict(r, id=i, phase="op"))
    try:
        shape, first = solve(op, a, b); r["first_ms"] = first; all_ = []
        if first <= 1e3 * q["slow"]: all_ = [solve(op, a, b)[1] for _ in range(q["reps"])]
        r["op_all"] = all_ or [first]; r["op_ms"] = statistics.median(r["op_all"])
    except Exception as e: return dict(r, status="refused", kind=type(e).__name__, why=str(e)[:200])
    say(dict(r, id=i, phase="check")); ck = []
    for _ in range(q["reps"]):
        d, ok, v = check(shape); ck.append(r["op_ms"] + d)
        if d > 1e3 * q["slow"]: break
    r.update(checked_ms=statistics.median(ck), closed=bool(ok), part_volumes=[x * MM3 for x in v], volume=sum(v) * MM3, solids=len(v), faces=len(parts(shape, TopAbs_FACE)))
    if q.get("write", True) and v:
        say(dict(r, id=i, phase="write"))
        try:
            t = ms(); w = STEPControl_Writer(); w.Transfer(shape, STEPControl_AsIs); w.Write(q["out"]); r["write_ms"] = ms() - t
        except Exception as e: r["write_note"] = str(e)[:200]
    if not v: return dict(r, status="empty")
    if not ok or any(x <= 0 for x in v): return dict(r, status="invalid", why="BRepCheck does not call the result a valid closed solid" if not ok else "a part of the result has no positive volume")
    return dict(r, status="solved")


def flags(solid, pts, budget):
    c = BRepClass3d_SolidClassifier(solid); o = []; end = time.monotonic() + budget
    for p in pts:
        if time.monotonic() > end: break
        c.Perform(gp_Pnt(*p), 1e-7); o.append("1" if c.State() == TopAbs_IN else "0")
    return "".join(o).ljust(len(pts), "?")


def classify(q):
    i, op = q["id"], "split" if q["kind"] == "split" else q["op"]
    try:
        say({"id": i, "phase": "read"}); a = [s for p in q["a"] for s in read(p)]; b = [s for p in q["b"] for s in read(p, op == "split")]
        pts = [[1e3 * float(x) for x in l.split()] for l in open(q["points"], encoding="ascii")]
        say({"id": i, "phase": "points"}); r = {"status": "ok", "inputs": [flags(s, pts, q["budget"]) for s in a + (b if op != "split" else [])], "parts": None}
    except Exception as e: return {"status": "input", "why": str(e)[:200]}
    say({"id": i, "phase": "op"})
    try: r["parts"] = [flags(s, pts, q["budget"]) for s in parts(solve(op, a, b)[0], TopAbs_SOLID)]
    except Exception: pass
    return r


def main():
    for _ in range(5):  # (warm)
        s, _d = solve("union", [BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape()], [BRepPrimAPI_MakeSphere(gp_Pnt(10, 10, 10), 3.0).Shape()]); check(s)
    from importlib.metadata import version
    for l in sys.stdin:
        q = json.loads(l)
        if q["cmd"] == "hello": r = {"kinds": ["bool", "many", "split"], "version": "cadquery-ocp " + version("cadquery-ocp")}
        else: r = (run if q["cmd"] == "run" else classify)(q)
        say(dict(r, id=q["id"], done=True))


main()
