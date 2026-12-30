#!/usr/bin/env python3
"""fb_fillet_occt.py - the fillets of tools/fb/fb_fillet_corpus.py by OCCT (BRepFilletAPI_MakeFillet), in the environment of tools/compare.

  python tools/fb/fb_fillet_occt.py run <folder> <record.jsonl> [--parts 4] [--stall 20]
        <folder>: what fb_fillet_corpus.py --folder made (<stem>_k<k>.step); the same files and jobs Rhino gets. A worker that hangs for
        --stall seconds on one fillet, or dies, is started anew after it. --keep file/k/task,... or @list: only these, the results as STEP in <folder>/occt/. Answers: <folder>/occt_fillet<p>.jsonl (goes on where it was)
  python tools/fb/fb_fillet_bench.py ...        the table (ours, Rhino, OCCT)
Edges are found by the middles the record gives; OCCT itself goes on along tangent edges. Time: MakeFillet, Add and Build, of a fresh copy.
"""
import json, math, os, subprocess, sys, time
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def work(job, out, part, parts, keep):
    from OCP.BRep import BRep_Tool
    from OCP.BRepBndLib import BRepBndLib
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy, BRepBuilderAPI_MakeVertex
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
    from OCP.BRepGProp import BRepGProp
    from OCP.Bnd import Bnd_Box
    from OCP.GProp import GProp_GProps
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
    from OCP.TopExp import TopExp, TopExp_Explorer
    from OCP.collections import IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as ShapeMap
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Pnt
    had = set()
    if os.path.exists(out):
        for l in open(out, encoding="utf-8"):
            try: d = json.loads(l)
            except ValueError: continue
            had.add(json.dumps(d.get("begun") or d.get("id")))
    o = open(out, "a", encoding="utf-8", newline="\n"); say = lambda d: (o.write(json.dumps(d) + "\n"), o.flush())
    def every(s, k):
        r, e = [], TopExp_Explorer(s, k)
        while e.More(): r.append(e.Current()); e.Next()
        return r
    def vol(s): p = GProp_GProps(); BRepGProp.VolumeProperties_s(s, p, 1e-9, False, False); return p.Mass()
    edge_of = getattr(TopoDS, "Edge_s", None) or TopoDS.Edge
    def edges(s): m = ShapeMap(); TopExp.MapShapes_s(s, TopAbs_EDGE, m); return [m.FindKey(i) for i in range(1, m.Extent() + 1)]
    last = None
    for j in json.load(open(job))[part::parts]:
        if json.dumps(j["id"]) in had: continue
        say({"begun": j["id"]}); r = dict(id=j["id"])
        try:
            if last != j["a"]:
                last = j["a"]; R = STEPControl_Reader(); S = []
                if R.ReadFile(j["a"]) == IFSelect_RetDone: R.TransferRoots(); S = every(R.OneShape(), TopAbs_SOLID)
                A = S[0] if len(S) == 1 else None; va = vol(A) if A is not None else None; EB = []
                for e in edges(A) if A is not None else []:
                    b = Bnd_Box(); BRepBndLib.Add_s(e, b); EB.append(None if b.IsVoid() or BRep_Tool.Degenerated_s(edge_of(e)) else [f(q) for q in (b.CornerMin(), b.CornerMax()) for f in (gp_Pnt.X, gp_Pnt.Y, gp_Pnt.Z)])
            if A is None or not va or va <= 0: r["bad_input"] = True
            else:
                r["va"] = va; u = (va / j["va"]) ** (1 / 3.0); k = min((1000 * j["metres"], 1.0, 1000.0, 25.4, 10.0), key=lambda x: abs(math.log(x / u))); r["scale"] = k; t = max(0.02, 1e-3 * k * j["r"]); t = min(t, 0.05 * k * j["r"]); want = []; far = 0
                c = BRepBuilderAPI_Copy(A).Shape(); E = edges(c)
                for q in j["at"]:
                    p = [x * k for x in q]; v = BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Shape(); best = None
                    for i, b in enumerate(EB):
                        if b is None or any(p[z] < b[z] - t or p[z] > b[z + 3] + t for z in range(3)): continue
                        x = BRepExtrema_DistShapeShape(v, E[i]); d = x.Value() if x.IsDone() else 1e300
                        if best is None or d < best[0]: best = (d, i)
                    if best is None or best[0] > t: far += 1
                    elif best[1] not in want: want.append(best[1])
                r["edges"] = len(want); r["unfound"] = far
                if want:
                    s0 = time.perf_counter(); f = BRepFilletAPI_MakeFillet(c)
                    try:
                        for i in want:
                            if j.get("r0"): e = edge_of(E[i]); p = BRep_Tool.Pnt_s(TopExp.FirstVertex_s(e, False)); d = [math.dist([p.X(), p.Y(), p.Z()], [k * x for x in q]) for q in j["ends"]]; f.Add(k * j["r0" if d[0] <= d[1] else "r1"], k * j["r1" if d[0] <= d[1] else "r0"], e)
                            elif f.Contour(edge_of(E[i])) == 0: f.Add(k * j["r"], edge_of(E[i]))
                        f.Build(); done = f.IsDone()
                    finally: r["seconds"] = time.perf_counter() - s0
                    if done: x = f.Shape(); S = every(x, TopAbs_SOLID); r["returned"] = len(S); r["volume"] = [vol(s) for s in S]; ok = BRepCheck_Analyzer(x).IsValid(); r["solid"] = [bool(ok)] * len(S); r["valid"] = r["solid"]; r["faces"] = [len(every(s, TopAbs_FACE)) for s in S]
                    if done and keep and S: w = STEPControl_Writer(); w.Transfer(x, STEPControl_AsIs); w.Write(os.path.join(keep, j["name"] + ".step"))
        except Exception as e: r["error"] = (type(e).__name__ + ": " + str(e))[:200]
        say(r)
    say({"done": True})


def run(folder, record):
    sys.path[:0] = [os.path.join(ROOT, "tools", "corpus"), os.path.join(ROOT, "tools")]; import realcorpus_run as rc
    from compare import kernels
    arg = lambda n, d: sys.argv[sys.argv.index(n) + 1] if n in sys.argv else d
    path = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}; J = []; folder = os.path.abspath(folder); q = arg("--keep", ""); keep = set(open(q[1:]).read().split() if q[:1] == "@" else [x for x in q.split(",") if x]); tag = "keep" if keep else ""; kd = os.path.join(folder, "occt") if keep else ""
    if kd: os.makedirs(kd, exist_ok=True)
    for l in open(record, encoding="utf-8"):
        r = json.loads(l)
        if "k" not in r or not r.get("at"): continue
        a = os.path.join(folder, "%s_k%d.step" % (os.path.splitext(os.path.basename(path[r["file"]]))[0], r["k"]))
        n = os.path.basename(a)[:-5] + "_" + ("x" if r["t"] < "a" else "") + r["t"]
        if os.path.exists(a) and (not keep or "%s/%d/%s" % (r["file"], r["k"], r["t"]) in keep): J.append(dict(id=[r["file"], r["k"], r["t"]], a=a, at=r["at"], r=r["r"], va=r["va"], metres=r["metres"], r0=r.get("r0"), r1=r.get("r1"), ends=r.get("ends"), name=n))
    jf = os.path.join(folder, "occt_job%s.json" % tag); json.dump(J, open(jf, "w")); parts = int(arg("--parts", "4")); stall = float(arg("--stall", "20")); py = kernels.make("occt").python(); W = [dict(o=os.path.join(folder, "occt_fillet%s%d.jsonl" % (tag, p)), p=None, size=-1, t=0, done=False) for p in range(parts)]
    print(len(J), "jobs", flush=True); t0 = time.time()
    try:
        while not all(w["done"] for w in W):
            for i, w in enumerate(W):
                if w["done"]: continue
                z = os.path.getsize(w["o"]) if os.path.exists(w["o"]) else 0
                if z != w["size"]: w["size"] = z; w["t"] = time.time()
                if w["p"] is not None and w["p"].poll() is not None and z and b'"done"' in open(w["o"], "rb").read()[-60:]: w["done"] = True; continue
                if w["p"] is None or w["p"].poll() is not None or time.time() - w["t"] > stall:
                    if w["p"] is not None: subprocess.run(["taskkill", "/F", "/T", "/PID", str(w["p"].pid)], capture_output=True) if os.name == "nt" else w["p"].kill(); w["p"].wait()
                    w["p"] = subprocess.Popen([py, "-I", os.path.abspath(__file__), "work", jf, w["o"], str(i), str(parts), kd or "-"], stdout=subprocess.DEVNULL, stderr=open(w["o"] + ".err", "ab")); w["t"] = time.time() + 15
            time.sleep(0.25)
    finally:
        for w in W: w["p"] and w["p"].poll() is None and subprocess.run(["taskkill", "/F", "/T", "/PID", str(w["p"].pid)], capture_output=True)
    print("seconds", round(time.time() - t0))


if __name__ == "__main__":
    if sys.argv[1] == "work": work(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), "" if sys.argv[6] == "-" else sys.argv[6])
    else: run(sys.argv[2], sys.argv[3])
