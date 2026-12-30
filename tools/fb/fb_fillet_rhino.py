#!/usr/bin/env python3
"""fb_fillet_rhino.py - the fillets of tools/fb/fb_fillet_corpus.py by Rhino 8 itself (Brep.CreateFilletEdges, rolling ball), and the comparison.

  python tools/fb/fb_fillet_rhino.py run <folder> <record.jsonl> [--parts 3] [--keep file/k/task,...]
        <folder>: what fb_fillet_corpus.py --folder made (<stem>_k<k>.step). Starts Rhinos of its own (never touches others), each works on
        a part of the jobs; one that hangs for --stall seconds on one fillet is stopped and started anew after it.
        Answers: <folder>/rhino_fillet<p>.jsonl. --keep: only these, and the results as STEP files in <folder>/rhino/
  python tools/fb/fb_fillet_rhino.py compare <folder> <record.jsonl> [--show 10]
Edges are found in Rhino by the middles the record gives (all edges of the tangent chains; where Rhino has parted an edge, the other parts too).
"""
import collections, glob, json, math, os, subprocess, sys, time
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import fb_many_corpus as mc  # noqa: E402
import fb_rhino_bool as rb  # noqa: E402
import realcorpus_run as rc  # noqa: E402
arg = lambda n, d: sys.argv[sys.argv.index(n) + 1] if n in sys.argv else d
SYSTEM = r"C:\Program Files\Rhino 8\System"
RUN = mc.RHINO.split("for j in jobs[")[0] + r'''
KEEP = r"@KEEP@"; last = None
def save(bs, p):
    d = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        d.ModelUnitSystem = Rhino.UnitSystem.Millimeters
        for b in bs: d.Objects.AddBrep(b)
        d.Export(p)
    finally: d.Dispose()
for j in jobs[PART::PARTS]:
    if json.dumps(j["id"]) in had: continue
    out.write(json.dumps({"begun": j["id"]}) + "\n"); out.flush(); r = dict(id=j["id"])
    try:
        if last != j["a"]: A, tol, unit = load(j["a"]); last = j["a"]; va = vol(A[0]) if len(A) == 1 and A[0].IsSolid else None
        r["unit"] = unit; r["tol"] = tol
        if va is None: r["bad_input"] = True
        else:
            r["va"] = va; u = round((va / j["va"]) ** (1 / 3.0), 6) if j["va"] > 0 else 0; k = min((1000 * j["metres"], 1.0, 1000.0, 25.4, 10.0), key=lambda x: abs(math.log(x / u))) if u > 0 else 1; r["scale"] = k; b = A[0]; e = []; far = 0
            es = [(x.EdgeIndex, x, x.GetBoundingBox(True)) for x in b.Edges]; t = max(20 * tol, 1e-3 * k * j["r"])
            for q in j["at"]:
                p = G.Point3d(q[0] * k, q[1] * k, q[2] * k); best = None
                for i, c, x in es:
                    if x.ClosestPoint(p).DistanceTo(p) > t: continue
                    ok, s = c.ClosestPoint(p); d = c.PointAt(s).DistanceTo(p) if ok else 1e300
                    if best is None or d < best[0]: best = (d, i)
                if best is None or best[0] > t: far += 1
                elif best[1] not in e: e.append(best[1])
            n0 = len(e); w = list(e)
            while w and not j.get("r0"):  # (Rhino parts edges elsewhere than we do: whatever goes on smoothly is given too, as FilletEdge takes a chain)
                c = b.Edges[w.pop()]
                for v, tv in ((c.StartVertex, c.Domain.T0), (c.EndVertex, c.Domain.T1)):
                    d = c.TangentAt(tv) * (1 if tv == c.Domain.T1 else -1); f = []
                    for i in set(v.EdgeIndices()):
                        o = b.Edges[i]
                        if i == c.EdgeIndex or o.IsSmoothManifoldEdge(0.02): continue
                        for x, to in ((o.StartVertex, o.Domain.T0), (o.EndVertex, o.Domain.T1)):
                            if x.VertexIndex == v.VertexIndex and o.TangentAt(to) * (1 if to == o.Domain.T0 else -1) * d > 0.9998: f.append(i)
                    if len(f) == 1 and f[0] not in e: e.append(f[0]); w.append(f[0])
            r["edges"] = len(e); r["found"] = n0; r["unfound"] = far
            if e:
                rr = rq = [k * j["r"]] * len(e)
                if j.get("r0"): p = G.Point3d(*[k * x for x in j["ends"][0]]); q = b.Edges[e[0]]; turn = q.PointAtStart.DistanceTo(p) > q.PointAtEnd.DistanceTo(p); rr = [k * j["r1" if turn else "r0"]]; rq = [k * j["r0" if turn else "r1"]]; e = e[:1]
                s = time.time(); x = G.Brep.CreateFilletEdges(b, e, rr, rq, G.BlendType.Fillet, G.RailType.RollingBall, tol); r["seconds"] = time.time() - s
                x = list(x) if x else []; r["returned"] = len(x); r["solid"] = [z.IsSolid for z in x]; r["valid"] = [z.IsValid for z in x]; r["volume"] = [vol(z) for z in x]; r["faces"] = [z.Faces.Count for z in x]
                if KEEP and x: save(x, os.path.join(KEEP, j["name"] + ".step"))
    except Exception as ex: r["error"] = str(ex)[:300]
    out.write(json.dumps(r) + "\n"); out.flush()
out.write(json.dumps(dict(done=True, rhino=str(Rhino.RhinoApp.Version))) + "\n"); out.close()
'''.replace("KEEP = ", "import math\nKEEP = ", 1)


def pipes(): return subprocess.run([os.path.join(SYSTEM, "RhinoCode.exe"), "list"], capture_output=True, text=True, errors="replace").stdout or ""


def start():
    p = subprocess.Popen([os.path.join(SYSTEM, "Rhino.exe"), "/nosplash", '/runscript="StartScriptServer"']) if os.name != "nt" else subprocess.Popen('"%s" /nosplash /runscript="StartScriptServer"' % os.path.join(SYSTEM, "Rhino.exe"), startupinfo=mini())
    for _ in range(120):
        time.sleep(1)
        if "rhinocode_remotepipe_%d" % p.pid in pipes(): time.sleep(2); return p
    p.kill(); raise SystemExit("Rhino does not start its script server")


def mini(): s = subprocess.STARTUPINFO(); s.dwFlags |= subprocess.STARTF_USESHOWWINDOW; s.wShowWindow = 7; return s


def run(folder, record):
    folder = os.path.abspath(folder); path = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}; J = []; keep = [x for x in arg("--keep", "").split(",") if x]; kd = os.path.join(folder, "rhino") if keep else ""
    for r in rb.load(record):
        if "k" not in r or not r.get("at"): continue
        st = "%s_k%d" % (os.path.splitext(os.path.basename(path[r["file"]]))[0], r["k"]); n = "%s/%d/%s" % (r["file"], r["k"], r["t"])
        if (keep and n not in keep) or not os.path.exists(os.path.join(folder, st + ".step")): continue
        J.append(dict(id=[r["file"], r["k"], r["t"]], a=os.path.join(folder, st + ".step"), at=r["at"], r=r["r"], va=r["va"], metres=r["metres"], r0=r.get("r0"), r1=r.get("r1"), ends=r.get("ends"), name=st + "_" + ("x" if r["t"] < "a" else "") + r["t"]))
    tag = "keep" if keep else ""; jf = os.path.join(folder, "fillet_job%s.json" % tag); json.dump(J, open(jf, "w")); parts = int(arg("--parts", "3")); stall = float(arg("--stall", "40")); W = []
    if kd: os.makedirs(kd, exist_ok=True)
    for p in range(parts):
        o = os.path.join(folder, "rhino_fillet%s%d.jsonl" % (tag, p)); s = os.path.join(folder, "rhino_fillet%s%d.py" % (tag, p))
        if keep and os.path.exists(o): os.remove(o)
        open(s, "w", encoding="utf-8", newline="\n").write(RUN.replace("@JOB@", jf).replace("@OUT@", o).replace("@PARTS@", str(parts)).replace("@PART@", str(p)).replace("@KEEP@", kd)); W.append(dict(o=o, s=s, p=None, size=-1, t=0, done=False))
    print(len(J), "jobs"); t0 = time.time()
    try:
        while not all(w["done"] for w in W):
            for w in W:
                if w["done"]: continue
                z = os.path.getsize(w["o"]) if os.path.exists(w["o"]) else 0
                if w["p"] is not None and z != w["size"]: w["size"] = z; w["t"] = time.time()
                if z and b'"done"' in open(w["o"], "rb").read()[-200:]: w["done"] = True; w["p"] and w["p"].kill(); continue
                if w["p"] is None or w["p"].poll() is not None or time.time() - w["t"] > stall:
                    if w["p"] is not None: print("again:", w["o"], round(time.time() - t0), flush=True); w["p"].kill(); w["p"].wait()
                    w["p"] = start(); subprocess.Popen([os.path.join(SYSTEM, "RhinoCode.exe"), "-r", "rhinocode_remotepipe_%d" % w["p"].pid, "script", w["s"]], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); w["t"] = time.time() + 20
            time.sleep(0.5)
    finally:
        for w in W: w["p"] and w["p"].poll() is None and w["p"].kill()
    print("seconds", round(time.time() - t0))


def compare(folder, record):
    F = {(r["file"], r["k"], r["t"]): r for r in rb.load(record) if "k" in r}; H = {}
    for p in sorted(glob.glob(os.path.join(folder, "rhino_fillet[0-9]*.jsonl"))):
        for h in rb.load(p):
            if "begun" in h: H.setdefault(tuple(h["begun"]), {"hung": True})
            elif "id" in h: H[tuple(h["id"])] = h
    name = {"s": "one edge 1%", "S": "one edge 3%", "f": "round a face 1%", "a": "every edge 0.5%"}; lists = collections.defaultdict(list); why = collections.Counter()
    for g, sel in (("no free-form", lambda r: not r["free"]), ("free-form", lambda r: r["free"])):
        for t, ts in (("s", "stu"), ("S", "STU"), ("f", "f"), ("a", "a")):
            c = collections.Counter(); a = []; b = []
            for k, h in H.items():
                r = F.get(k)
                if r is None or not sel(r) or k[2] not in ts: continue
                if h.get("bad_input") or h.get("unfound") or ("edges" in h and not h["edges"]): c["not comparable"] += 1; continue
                v = h.get("volume") or []; ok = len(v) >= 1 and all(h["solid"]) and None not in v; s = h.get("scale", 1); vr = sum(v) / s ** 3 if ok else 0; ok = ok and abs(vr / r["va"] - h["va"] / s ** 3 / r["va"]) > 1e-12
                f = r["status"] == "solved"; c["n"] += 1; c["here"] += f; c["Rhino"] += ok
                if ok and not f: lists["only Rhino: " + r.get("kind", "") + ": " + r.get("why", "")[:70]].append(k)
                if f and not ok: c["only here"] += 1; lists["only here"].append(k)
                if f and ok:
                    d = abs((r["volume"] - r["va"]) - (vr - h["va"] / s ** 3)); x = abs(r["volume"] - r["va"]); y = d / max(x, 1e-300); c["agree"] += d <= max(1e-5 * r["va"], 0.02 * x) and (y < 0.2 or d < 1e-6 * r["va"]); a.append(r["ms"]); b.append(h["seconds"] * 1e3)
                    if not (d <= max(1e-5 * r["va"], 0.02 * x) and (y < 0.2 or d < 1e-6 * r["va"])): lists["differ"].append((k, "%.3g" % y, "%.6g here %.6g Rhino %.6g" % (r["va"], r["volume"], vr)))
            if c["n"]: med = lambda x: sorted(x)[len(x) // 2] if x else 0; print("%-13s %-16s n %4d  here %4d (%.1f%%)  Rhino %4d (%.1f%%)  only here %3d  both %4d agree %4d  ms %.2f against %.1f  (not comparable %d)" % (g, name[t], c["n"], c["here"], 100 * c["here"] / c["n"], c["Rhino"], 100 * c["Rhino"] / c["n"], c["only here"], len(a), c["agree"], med(a), med(b), c["not comparable"]))
    n = int(arg("--show", "6"))
    for k, l in sorted(lists.items(), key=lambda x: -len(x[1])): print("%5d %s  %s" % (len(l), k, " ".join("/".join(map(str, x)) if not isinstance(x[0], tuple) else "\n      " + "/".join(map(str, x[0])) + " " + " ".join(x[1:]) for x in l[:n])))


if __name__ == "__main__": {"run": run, "compare": compare}[sys.argv[1]](sys.argv[2], sys.argv[3])
