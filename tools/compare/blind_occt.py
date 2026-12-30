"""For blind.py, run by the Python of the OCCT environment: JSON lines in, JSON lines out. It makes the tools, so that none of the
operands is written by the kernel of this repository, and tells the box of a part. Lengths in metres.
  {"info": path}                                              -> {"box": [6]}
  {"make": path, "shape": box|cyl|ball, "o": [3], "z": [3], "x": [3], "s": [sizes]}"""
import json, os, sys
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere
from OCP.Bnd import Bnd_Box
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

real = os.fdopen(os.dup(1), "w", encoding="utf-8", newline="\n"); os.dup2(2, 1)  # (what the library prints must not stand between the answers)


def info(p):
    r = STEPControl_Reader()
    if r.ReadFile(p) != IFSelect_RetDone: raise ValueError("not read")
    r.TransferRoots(); b = Bnd_Box(); BRepBndLib.Add_s(r.OneShape(), b, False)
    if b.IsVoid(): raise ValueError("nothing in it")
    lo, hi = b.CornerMin(), b.CornerMax(); return dict(box=[x * 1e-3 for x in (lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z())])


def make(q):
    m = lambda v: [1e3 * x for x in v]; s = m(q["s"]); o = m(q["o"]); z, x = q["z"], q["x"]; y = [z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0]]
    half = s if q["shape"] == "box" else [0, 0, s[1] if q["shape"] == "cyl" else 0]  # (o is the middle of the tool)
    c = [o[i] - (x[i] * half[0] + y[i] * half[1] + z[i] * half[2]) / 2 for i in range(3)]; ax = gp_Ax2(gp_Pnt(*c), gp_Dir(*z), gp_Dir(*x))
    t = BRepPrimAPI_MakeBox(ax, *s) if q["shape"] == "box" else BRepPrimAPI_MakeCylinder(ax, *s) if q["shape"] == "cyl" else BRepPrimAPI_MakeSphere(ax, s[0])
    w = STEPControl_Writer(); Interface_Static.SetCVal_s("write.step.unit", "M"); w.Transfer(t.Solid(), STEPControl_AsIs)
    if w.Write(q["make"]) != IFSelect_RetDone: raise ValueError("not written")
    return {}


for l in sys.stdin:
    q = json.loads(l)
    try: r = dict(info(q["info"]) if "info" in q else make(q), ok=True)
    except Exception as e: r = dict(ok=False, why=str(e)[:200])
    real.write(json.dumps(r) + "\n"); real.flush()
