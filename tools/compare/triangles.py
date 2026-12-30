"""The operands as triangles: a second word on how a file is read, that asks no solid modeller where a point lies (judge.py, steps 0 and 3).

OCCT reads the file and makes the triangles - so a file that OCCT itself misreads is misread here too, and nothing tells it. What is
independent of the kernels is what is done with them: volumes, and inside or outside by the signed crossings of a ray, in numpy.

  volume of an operand   of a coarse and of a fine net; `slack`: how far the fine one may still be from the solid (three times the difference)
  a point                its winding number by rays in three directions. ? where these do not agree on a whole number of turns, or
                         where the point is nearer to a triangle than the net is coarse

Run by the Python of the OCCT environment as a worker: one JSON line in ({"files", "points"}), one out."""
import json, os, subprocess, sys

COARSE, FINE = 1e-3, 2e-4  # of the diagonal of the solid


def worker():
    import math
    import numpy as np
    from OCP.BRep import BRep_Tool
    from OCP.BRepBndLib import BRepBndLib
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.BRepTools import BRepTools
    from OCP.Bnd import Bnd_Box
    from OCP.STEPControl import STEPControl_Reader
    from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopLoc import TopLoc_Location
    from OCP.TopoDS import TopoDS

    def net(s, h, angle):
        BRepTools.Clean_s(s); BRepMesh_IncrementalMesh(s, h, False, angle, False); T = []; e = TopExp_Explorer(s, TopAbs_FACE)
        while e.More():
            f = TopoDS.Face(e.Current()); e.Next(); at = TopLoc_Location(); t = BRep_Tool.Triangulation_s(f, at)
            if t is None: raise ValueError("a face without triangles")
            m = at.Transformation(); P = np.array([(p.X(), p.Y(), p.Z()) for p in (t.Node(i + 1).Transformed(m) for i in range(t.NbNodes()))]); I = np.array([t.Triangle(i + 1).Get() for i in range(t.NbTriangles())]) - 1
            T.append(P[I[:, ::-1] if f.Orientation() == TopAbs_REVERSED else I])
        return np.concatenate(T)

    def volume(T): return float(np.einsum("ij,ij->i", T[:, 0], np.cross(T[:, 1], T[:, 2])).sum() / 6)

    def cells(Q, lo, hi, K=None, I=None):  # the points in lots that lie close together, each with the triangles whose boxes meet the box of the lot
        K = np.arange(len(Q)) if K is None else K; I = np.arange(len(lo)) if I is None else I
        if not len(K): return
        p, q = Q[K].min(0), Q[K].max(0); I = I[(lo[I] <= q).all(1) & (hi[I] >= p).all(1)]
        if len(K) <= 8 or len(I) <= 200: yield K, I; return
        x = int(np.argmax(q - p)); o = K[np.argsort(Q[K, x])]
        for h in (o[:len(o) // 2], o[len(o) // 2:]): yield from cells(Q, lo, hi, h, I)

    def turns(T, Q, way):  # signed crossings of the ray from each point of Q that goes up, all turned by `way` first
        T = T @ way; Q = Q @ way; lo, hi = T.min(1), T.max(1); a, b, c = T[:, 0], T[:, 1], T[:, 2]; n = np.cross(b - a, c - a); s = np.sign(n[:, 2]).astype(int); r = np.zeros(len(Q), int)
        for K, I in cells(Q[:, :2], lo[:, :2], hi[:, :2]):
          for k in K:
            q = Q[k]; i = I[(lo[I, 0] <= q[0]) & (hi[I, 0] > q[0]) & (lo[I, 1] <= q[1]) & (hi[I, 1] > q[1]) & (hi[I, 2] > q[2]) & (s[I] != 0)]
            if not len(i): continue
            side = lambda u, v: (v[i, 0] - u[i, 0]) * (q[1] - u[i, 1]) - (v[i, 1] - u[i, 1]) * (q[0] - u[i, 0])
            w = np.stack([side(a, b), side(b, c), side(c, a)]) * s[i]; j = i[(w > 0).all(0)]; z = a[j, 2] - ((q[:2] - a[j, :2]) * n[j, :2]).sum(1) / n[j, 2]; r[k] = s[j][z > q[2]].sum()
        return r

    def nearer(T, q, h):  # is the point within h of a triangle
        T = T[((T.min(1) - h <= q) & (T.max(1) + h >= q)).all(1)]
        if not len(T): return False
        a, b, c = T[:, 0], T[:, 1], T[:, 2]; dot = lambda x, y: np.einsum("ij,ij->i", x, y); n = np.cross(b - a, c - a); l = np.maximum(dot(n, n), 1e-300); inn = np.ones(len(T), bool); d = np.full(len(T), np.inf)
        for u, v in ((a, b), (b, c), (c, a)):
            e = v - u; t = np.clip(dot(q - u, e) / np.maximum(dot(e, e), 1e-300), 0, 1); d = np.minimum(d, np.linalg.norm(q - u - t[:, None] * e, axis=1)); inn &= dot(np.cross(e, q - u), n) >= 0
        return bool((np.where(inn, np.abs(dot(q - a, n)) / np.sqrt(l), d) < h).any())

    def near(T, Q, h):
        r = np.zeros(len(Q), bool)
        for K, I in cells(Q, T.min(1) - h, T.max(1) + h):
            for k in K: r[k] = nearer(T[I], Q[k], h)
        return r

    g = np.random.default_rng(1); ways = [np.linalg.qr(g.normal(size=(3, 3)))[0] for _ in range(3)]; ways = [w * np.sign(np.linalg.det(w)) for w in ways]; kept = {}; real = os.fdopen(os.dup(1), "w"); os.dup2(2, 1)
    for line in sys.stdin:
        q = json.loads(line); R = []
        for f in q["files"]:
            try:
                if f not in kept:
                    r = STEPControl_Reader()
                    if r.ReadFile(f) != 1: raise ValueError("not read")
                    r.TransferRoots(); s = r.OneShape(); b = Bnd_Box(); BRepBndLib.Add_s(s, b); d = math.sqrt(b.SquareExtent()); v0 = volume(net(s, COARSE * d, .3)); T = net(s, FINE * d, .1); kept[f] = (T, v0, FINE * d)
                T, v0, h = kept[f]; v = volume(T); r = dict(volume=abs(v) * 1e-9, slack=(3 * abs(v - v0) + 1e-5 * abs(v)) * 1e-9, triangles=len(T))
                if q["points"]:
                    Q = np.array(q["points"]) * 1e3; w = np.stack([turns(T, Q, m) for m in ways]); close = near(T, Q, h); r["inside"] = "".join("?" if len(set(w[:, k])) > 1 or close[k] else "1" if w[0, k] else "0" for k in range(len(Q)))
                R.append(r)
            except Exception as e: R.append(dict(error=str(e)[:200] or type(e).__name__))
        real.write(json.dumps(R) + "\n"); real.flush()


class Triangles:
    """ask(files, points in metres) -> for each file {volume, slack (m3), inside: a string of 0 1 ?} or {error}. None: no OCCT here, or it died"""
    def __init__(self, python): self.python = python; self.p = None
    def ask(self, files, points=()):
        if not os.path.exists(self.python): return None
        try:
            if self.p is None: self.p = subprocess.Popen([self.python, "-I", os.path.abspath(__file__), "worker"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, encoding="utf-8")
            self.p.stdin.write(json.dumps(dict(files=list(files), points=[list(x) for x in points])) + "\n"); self.p.stdin.flush(); return json.loads(self.p.stdout.readline())
        except (ValueError, OSError): self.stop(); return None
    def stop(self):
        if self.p: self.p.kill(); self.p.wait(); self.p = None


if __name__ == "__main__" and sys.argv[1:] == ["worker"]: worker()
