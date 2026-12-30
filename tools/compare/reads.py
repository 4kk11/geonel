"""Does another program read the answer as it is meant? The STEP file that a kernel wrote, read by OCCT: is it a sound solid (BRepCheck),
and is its volume the one the kernel told? An answer that is right in the memory of its kernel and another solid in its file is of no use.

ok | volume (sound, another volume) | unsound (a fault, the volume as told) | broken (a fault and another volume) | no solid

OCCT may misread a lawful file; that is held against every kernel alike, and the others may still read it well. BRepCheck looks at each
face, wire and edge and how they fit, not for faces that run through each other. Run by the Python of the OCCT environment as a
worker: one JSON line in ({"file", "volume" in mm3, "inputs"}), one out."""
import json, os, queue, subprocess, sys, threading

FAR = 1e-4  # of the volume told


FINE = 1e-3  # how far a surface may stand off its triangles, of volume / area: then the volume of the triangles is within this of the volume of the faces


def by_triangles(shape, area, fine):
    """the volume within the faces as OCCT cuts them into triangles. Its integrals over a trimmed face can be off by 1e-3 and more,
    with 1e-7 asked for as well, where surface and edges are read as meant: free forms, and faces whose edges have a line on the surface (pcurve) made by OCCT that
    stands off the edge (a circle that passes close to a pole of a sphere: by millimetres). The triangles hang on the edges and do not see that: `barely` tells which"""
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.BRepTools import BRepTools
    from OCP.StlAPI import StlAPI_Writer
    import numpy, tempfile
    BRepTools.Clean_s(shape); BRepMesh_IncrementalMesh(shape, fine, False, 0.5, False)
    with tempfile.TemporaryDirectory() as d:  # (a file of triangles is read at once, and they come turned as the faces are)
        f = os.path.join(d, "t.stl"); w = StlAPI_Writer(); w.ASCIIMode = False
        if not w.Write(shape, f): return None
        t = numpy.fromfile(f, dtype=numpy.dtype([("n", "<f4", 3), ("p", "<f4", (3, 3)), ("x", "<u2")]), offset=84)["p"].astype(float)
    if not len(t): return None
    t -= t.reshape(-1, 3).mean(axis=0); return float(numpy.einsum("ij,ij->i", t[:, 0], numpy.cross(t[:, 1], t[:, 2])).sum()) / 6


def worker():
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.Interface import Interface_Static
    from OCP.STEPControl import STEPControl_Reader
    from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer
    real = os.fdopen(os.dup(1), "w"); os.dup2(2, 1); known = {}
    def look(f, want=None):
        r = STEPControl_Reader(); Interface_Static.SetCVal_s("xstep.cascade.unit", "MM")
        if r.ReadFile(f) != IFSelect_RetDone: return dict(solids=0)
        Interface_Static.SetCVal_s("xstep.cascade.unit", "MM"); r.TransferRoots(); s = r.OneShape(); o = dict(solids=0, sound=True, volume=0.0)
        if s.IsNull(): return dict(solids=0)
        e = TopExp_Explorer(s, TopAbs_SOLID); L = []
        while e.More(): L.append(e.Current()); e.Next()
        def volumes(eps):
            v = []
            for x in L: g = GProp_GProps(); BRepGProp.VolumeProperties_s(x, g, eps) if eps else BRepGProp.VolumeProperties_s(x, g); v.append(g.Mass())
            return v
        o["solids"] = len(L); o["sound"] = all(BRepCheck_Analyzer(x).IsValid() for x in L); v = volumes(None)
        if want and abs(sum(v) - want) > 1e-6 * abs(want): v = min(v, volumes(1e-7), key=lambda q: abs(sum(q) - want))  # (free forms: measured finer)
        if want and abs(sum(v) - want) > FAR * abs(want):
            real.write('{"wait": true}\n'); real.flush()  # (thin and wide: minutes)
            g = GProp_GProps(); BRepGProp.SurfaceProperties_s(s, g); area = abs(g.Mass()); t = [by_triangles(x, area, FINE * abs(want) / area) for x in L] if area > 0 else [None]
            if None not in t: o["triangles"] = sum(t)
        o["volume"] = sum(v); o["least"] = min(v, default=0); bad = []
        if not o["sound"]:
            for x in L:
                e = TopExp_Explorer(x, TopAbs_FACE); k = 0
                while e.More():
                    if not BRepCheck_Analyzer(e.Current()).IsValid(): bad.append(k)
                    k += 1; e.Next()
        o["bad_faces"] = bad[:20]; return o
    for l in sys.stdin:
        q = json.loads(l)
        try: r = look(q["file"], q.get("volume"))
        except Exception as x: r = dict(error=str(x)[:200])
        for f in q.get("inputs", []):
            if f not in known:
                try: known[f] = look(f).get("sound")
                except Exception: known[f] = None
        r["inputs_sound"] = all(known[f] is not False for f in q.get("inputs", [])); real.write(json.dumps(r) + "\n"); real.flush()


def said(r):
    if r.get("error") or not r.get("solids"): return "no solid"
    off = abs(r["volume"] - r["told"]) > FAR * abs(r["told"]) and not (r.get("triangles") is not None and abs(r["triangles"] - r["told"]) <= FINE * abs(r["told"])); return ("volume" if off else "ok") if r["sound"] else ("broken" if off else "unsound")


def barely(r):
    """read as meant, but only its triangles say so"""
    return said(r) == "ok" and abs(r["volume"] - r["told"]) > FAR * abs(r["told"])


class Reader:
    """asks a worker; one that does not answer in time is stopped, and one that fell over is asked once more"""
    def __init__(self, python, limit=120): self.python, self.limit, self.p, self.q = python, limit, None, None

    def ask(self, file, volume, inputs=()):
        for turn in (0, 1):
            if self.p is None:
                self.p = subprocess.Popen([self.python, "-I", os.path.abspath(__file__), "worker"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True); self.q = queue.Queue()
                def pump(s=self.p.stdout, q=self.q):
                    for l in s: q.put(l)
                    q.put("")
                threading.Thread(target=pump, daemon=True).start()
            try: self.p.stdin.write(json.dumps(dict(file=file, volume=volume, inputs=list(inputs))) + "\n"); self.p.stdin.flush(); r = json.loads(self.q.get(timeout=self.limit)); return dict(json.loads(self.q.get(timeout=5 * self.limit)) if "wait" in r else r, told=volume)
            except queue.Empty: self.stop(); return dict(error="time out", told=volume)
            except (ValueError, OSError): self.stop()
        return dict(error="crash", told=volume)

    def stop(self):
        if self.p: self.p.kill(); self.p.wait(); self.p = None


if __name__ == "__main__" and sys.argv[1:] == ["worker"]: worker()
