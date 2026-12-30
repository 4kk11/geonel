#!/usr/bin/env python3
"""fb_fillet_curvy.py - tools/fb/fb_fillet_curvy.cpp over many solids, and the table.

  python tools/fb/fb_fillet_curvy.py run <out.jsonl> --exe build/fb_fillet_curvy.exe [--seeds 1-40] [--files even|odd|none] [--jobs 4] [--limit 20]
  python tools/fb/fb_fillet_curvy.py table <out.jsonl> [--show 3]
  python tools/fb/fb_fillet_curvy.py diff <before.jsonl> <after.jsonl>        what became solved, refused, slower, or came out another solid
  python tools/fb/fb_fillet_curvy.py rhino <out.jsonl> --folder <folder> [--which refused|fits|all] [--rhinos 2]     the same edges and radii by Rhino 8 (Brep.CreateFilletEdges, rolling
        ball), into <folder>/rhino<p>.jsonl. <folder>: what CURVY_KEEP (with CURVY_INPUT=1) made. Starts Rhinos of its own and stops those only
  python tools/fb/fb_fillet_curvy.py beside <out.jsonl> --folder <folder>     what either solves, and whether they take away the same
Seeds 1-999 and the even files of the corpus are for finding what to mend; seeds from 1001 and the odd files are looked at only when the mending is done.
"""
import argparse, collections, glob, json, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
FAMILIES = ["lobes", "ellipse", "corners", "cross", "round", "neck", "wavy", "loft"]


def one(exe, args, limit):
    out, start, env = [], 0, dict(os.environ, GEONEL_THREADS="1", CURVY_LIMIT=str(limit))
    while True:
        p = subprocess.run([exe] + args + [str(start)], capture_output=True, env=env); last = None
        for l in p.stdout.decode("utf-8", "replace").splitlines():
            try: r = json.loads(l)
            except ValueError:
                try: r = json.loads(l[:l.rindex(", ")] + ', "status": "crash", "why": "crash: exit %d"}' % p.returncode)
                except ValueError: r = None
            if r: out.append(r); last = r
        if p.returncode == 0: return out
        if last is None or "task" not in last or last["task"] + 1 <= start: return out + [{"src": args[1], "seed": args[2], "lost": p.returncode}]
        start = last["task"] + 1


def run(a):
    lo, hi = (int(x) for x in a.seeds.split("-")) if a.seeds != "none" else (1, 0); jobs = [["shape", f, str(s)] for s in range(lo, hi + 1) for f in FAMILIES]
    if a.files != "none":
        import realcorpus_run as rc
        jobs += [["file", rc.local_path(e), "1"] for e in rc.manifest()["files"][0 if a.files == "even" else 1::2]]
    exe = os.path.abspath(a.exe)
    with ThreadPoolExecutor(a.jobs) as ex: R = [r for q in ex.map(lambda j: one(exe, j, a.limit), jobs) for r in q]
    with open(a.out, "w", encoding="utf-8", newline="\n") as g: g.writelines(json.dumps(r) + "\n" for r in R)


def load(p):  # (a line that ends before "fits": the judge ran out of time or fell over, not the kernel: counted apart)
    R = [json.loads(l) for l in open(p, encoding="utf-8")]
    for r in R:
        if "task" in r and "fits" not in r: r.update(fits="untold", status="unjudged", ms=0.0)
    return R
def why(r): return re.sub(r"[-+]?\d[\d.]*(?:e[-+]?\d+)?", "#", r.get("why", ""))[:100]
def group(r): return r["src"] if r["src"] in FAMILIES else "parts"
def name(r): return "%s/%s/%d" % (r["src"][:8] if group(r) == "parts" else r["src"], r["seed"], r["task"])


def table(a):
    R = load(a.out); print("not made: %d, lost: %s" % (sum("unmade" in r for r in R), [(r["src"], r["seed"]) for r in R if "lost" in r])); print("the judge did not end: %d" % sum(r.get("status") == "unjudged" for r in R)); R = [r for r in R if "task" in r and r["status"] != "unjudged"]
    print("%-8s %6s | %-30s | %-30s | cpu ms: median, 95%%, most" % ("", "tasks", "it fits: solved refused w t", "else: solved refused w t"))
    for g in FAMILIES + ["parts", "all"]:
        Q = [r for r in R if g in ("all", group(r))]
        if not Q: continue
        cell = []
        for sel in (lambda r: r["fits"] == "yes", lambda r: r["fits"] != "yes"):
            c = collections.Counter(r["status"] for r in Q if sel(r)); n = sum(c.values()); cell.append("%5d (%3.0f%%) %5d %4d %4d" % (c["solved"], 100 * c["solved"] / max(1, n), c["refused"], c["wrong"], c["timeout"] + c["crash"]))
        ms = sorted(r.get("ms", 1e3 * 20) for r in Q); print("%-8s %6d | %-30s | %-30s | %.0f %.0f %.0f" % (g, len(Q), cell[0], cell[1], ms[len(ms) // 2], ms[len(ms) * 95 // 100], ms[-1]))
    for title, sel in (("it fits, and yet:", lambda r: r["fits"] == "yes"), ("the ball does not simply roll along:", lambda r: r["fits"] != "yes")):
        c = collections.defaultdict(list); print(title)
        for r in R:
            if r["status"] != "solved" and sel(r): c[r["status"] + " " + ("" if r["fits"] == "yes" else "[" + r["fits"] + "] ") + (why(r) if r["status"] != "wrong" else "")].append(r)
        for k, l in sorted(c.items(), key=lambda x: -len(x[1])): print("%5d in %3d solids  %s   %s" % (len(l), len({(r["src"], r["seed"]) for r in l}), k, " ".join(name(r) for r in l[:a.show])))
    print("slowest:"); [print("  %7.0f ms  %-26s %s %s" % (r.get("ms", 2e4), name(r), r["status"], why(r))) for r in sorted(R, key=lambda r: -r.get("ms", 2e4))[:12]]


def diff(a):
    A, B = ({(r["src"], r["seed"], r["task"]): r for r in load(p) if "task" in r and r["status"] != "unjudged"} for p in (a.out, a.after)); c = collections.defaultdict(list); t = [0, 0]
    for k in A.keys() & B.keys():
        x, y = A[k], B[k]; t[0] += x.get("ms", 2e4); t[1] += y.get("ms", 2e4)
        if x["status"] != y["status"]: c[x["status"] + " -> " + y["status"]].append(y)
        elif x["status"] == "solved" and abs(x["took"] - y["took"]) > 1e-6 * abs(x["took"]): c["another volume"].append(y)
    print("in both: %d, only before %d, only after %d; cpu %.1f s -> %.1f s" % (len(A.keys() & B.keys()), len(A.keys() - B.keys()), len(B.keys() - A.keys()), t[0] / 1e3, t[1] / 1e3))
    for k, l in sorted(c.items()): print("%5d  %s   %s" % (len(l), k, " ".join(name(r) for r in l[:20])))


JOB = r'''# -*- coding: utf-8 -*-
import Rhino, json, os, math, time
import Rhino.Geometry as G
F = r"@FOLDER@"; OUT = os.path.join(F, "rhino@P@.jsonl"); had = set(); jobs = json.load(open(os.path.join(F, "jobs.json")))
if os.path.exists(OUT):
    for l in open(OUT):
        try: r = json.loads(l)
        except ValueError: continue
        had.add(json.dumps(r.get("begun") or r.get("id")))
out = open(OUT, "a"); h = Rhino.RhinoDoc.CreateHeadless(None); h.ModelUnitSystem = Rhino.UnitSystem.Millimeters; last = None; b = None
def vol(b): v = G.VolumeMassProperties.Compute(b, True, False, False, False); return abs(v.Volume) if v else 0.0
try:
    for j in jobs[@P@::@PS@]:
        if json.dumps(j["id"]) in had: continue
        out.write(json.dumps({"begun": j["id"]}) + "\\n"); out.flush(); r = {"id": j["id"]}
        try:
            if last != j["stem"]:
                for o in list(h.Objects): h.Objects.Delete(o, True)
                h.Import(os.path.join(F, j["stem"] + ".step")); last = j["stem"]; B = []
                for o in h.Objects:
                    g = o.Geometry
                    if isinstance(g, G.Extrusion): g = g.ToBrep()
                    if isinstance(g, G.Brep): B.append(g.DuplicateBrep())
                b = B[0] if len(B) == 1 else None; va = vol(b) if b and b.IsSolid else None
            if va is None: r["bad"] = True
            else:
                u = (va / j["va"]) ** (1 / 3.0); k = min((1.0, 1000.0, 25.4, 10.0, 304.8, 0.001), key=lambda x: abs(math.log(x / u))); r["va"] = va; r["scale"] = k; p = G.Point3d(*[k * x for x in j["at"]]); best = None
                for c in b.Edges:
                    ok, s = c.ClosestPoint(p); d = c.PointAt(s).DistanceTo(p)
                    if best is None or d < best[0]: best = (d, c.EdgeIndex)
                r["off"] = best[0] / k / j["L"]; e = [best[1]]; w = list(e)
                while w:  # (what goes on smoothly is given too, as FilletEdge takes a chain)
                    c = b.Edges[w.pop()]
                    for v, tv in ((c.StartVertex, c.Domain.T0), (c.EndVertex, c.Domain.T1)):
                        d = c.TangentAt(tv) * (1 if tv == c.Domain.T1 else -1); f = []
                        for i in set(v.EdgeIndices()):
                            o = b.Edges[i]
                            if i == c.EdgeIndex or o.IsSmoothManifoldEdge(0.02): continue
                            for x, to in ((o.StartVertex, o.Domain.T0), (o.EndVertex, o.Domain.T1)):
                                if x.VertexIndex == v.VertexIndex and o.TangentAt(to) * (1 if to == o.Domain.T0 else -1) * d > 0.9998: f.append(i)
                        if len(f) == 1 and f[0] not in e: e.append(f[0]); w.append(f[0])
                q = [k * j["r"]] * len(e); r["edges"] = len(e); s = time.time(); x = G.Brep.CreateFilletEdges(b, e, q, q, G.BlendType.Fillet, G.RailType.RollingBall, max(1e-6 * k * j["L"], 1e-6)); r["ms"] = 1000 * (time.time() - s); x = list(x) if x else []; r["n"] = len(x); r["solid"] = [z.IsSolid for z in x]; r["valid"] = [z.IsValid for z in x]; r["volume"] = [vol(z) for z in x]; r["faces"] = [z.Faces.Count for z in x]
        except Exception as ex: r["error"] = str(ex)[:200]
        out.write(json.dumps(r) + "\\n"); out.flush()
finally: h.Dispose(); out.write(json.dumps({"done": True}) + "\\n"); out.close()
'''.replace("\\\\n", "\\n")


def rhino(a):
    import fb_fillet_rhino as fr
    F = os.path.abspath(a.folder); R = [r for r in load(a.out) if "task" in r and r["status"] != "unjudged" and (a.which == "all" or (r["fits"] == "yes" and (a.which == "fits" or r["status"] != "solved")))]
    J = [dict(id=[r["src"], r["seed"], r["task"]], stem="%s_%s" % (r["src"], r["seed"]), at=r["at"], r=r["r"], va=r["va"], L=r["L"]) for r in R]; J = [j for j in J if os.path.exists(os.path.join(F, j["stem"] + ".step"))]; json.dump(J, open(os.path.join(F, "jobs.json"), "w")); print(len(J), "jobs"); W = []
    for p in range(a.rhinos):
        o = os.path.join(F, "rhino%d.jsonl" % p); s = os.path.join(F, "rhino%d.py" % p); W.append(dict(o=o, s=s, p=None, size=-1, t=0, done=False))
        if os.path.exists(o): os.remove(o)
        open(s, "w", encoding="utf-8", newline="\n").write(JOB.replace("@FOLDER@", F).replace("@PS@", str(a.rhinos)).replace("@P@", str(p)))
    try:
        while not all(w["done"] for w in W):
            for w in W:
                if w["done"]: continue
                z = os.path.getsize(w["o"]) if os.path.exists(w["o"]) else 0
                if z != w["size"]: w["size"] = z; w["t"] = max(w["t"], time.time())
                if z and b'"done"' in open(w["o"], "rb").read()[-60:]: w["done"] = True; w["p"].kill(); continue
                if w["p"] is None or w["p"].poll() is not None or time.time() - w["t"] > 40:  # (it hangs on one: another one goes on after it)
                    if w["p"] is not None: w["p"].kill(); w["p"].wait()
                    w["p"] = fr.start(); subprocess.Popen([os.path.join(fr.SYSTEM, "RhinoCode.exe"), "-r", "rhinocode_remotepipe_%d" % w["p"].pid, "script", w["s"]], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); w["t"] = time.time() + 15
            time.sleep(0.5)
    finally: [w["p"].kill() for w in W if w["p"] is not None and w["p"].poll() is None]
    beside(a)


def beside(a):
    A = {(r["src"], str(r["seed"]), r["task"]): r for r in load(a.out) if "task" in r}; H = {}; c = collections.Counter(); l = collections.defaultdict(list); t = [[], []]
    for p in glob.glob(os.path.join(a.folder, "rhino[0-9]*.jsonl")):
        for r in load(p):
            if "begun" in r: H.setdefault((r["begun"][0], str(r["begun"][1]), r["begun"][2]), {"hung": True})
            elif "id" in r: H[(r["id"][0], str(r["id"][1]), r["id"][2])] = r
    for k, h in H.items():
        r = A.get(k)
        if r is None: continue
        g = "fits" if r["fits"] == "yes" else "else"
        if h.get("bad") or h.get("off", 0) > 1e-4: c[g, "not comparable"] += 1; continue
        good = h.get("n") == 1 and h["solid"][0] and h["valid"][0] and h["volume"][0] > 0; v = (h["va"] - h["volume"][0]) / h["scale"] ** 3 if good else 0; good = good and abs(v) > 1e-9 * r["va"]; ours = r["status"] == "solved"; w = "both" if good and ours else "Rhino only" if good else "ours only" if ours else "neither"
        if w == "both": t[0].append(r["ms"]); t[1].append(h["ms"]); w += " the same" if abs(v - r["took"]) <= max(0.02 * abs(r["took"]), 1e-6 * r["va"]) else " unlike"
        c[g, w] += 1
        if w in ("Rhino only", "both unlike"): l[w + " [" + r["fits"] + "] " + why(r)].append(name(r) + (" %.3g of ours" % (v / r["took"]) if ours else ""))
    for g in ("fits", "else"): print(g, {k[1]: n for k, n in sorted(c.items()) if k[0] == g})
    if t[0]: print("both: middle ms %.0f, Rhino %.0f" % tuple(sorted(x)[len(x) // 2] for x in t))
    for k, x in sorted(l.items(), key=lambda x: -len(x[1])): print("%5d %s   %s" % (len(x), k, " ".join(x[:a.show])))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("what", choices=["run", "table", "diff", "rhino", "beside"]); ap.add_argument("out"); ap.add_argument("after", nargs="?"); ap.add_argument("--exe", default="build/fb_fillet_curvy.exe"); ap.add_argument("--seeds", default="1-40"); ap.add_argument("--files", choices=["even", "odd", "none"], default="none"); ap.add_argument("--jobs", type=int, default=4); ap.add_argument("--limit", type=float, default=20); ap.add_argument("--folder", default=""); ap.add_argument("--which", choices=["refused", "fits", "all"], default="all"); ap.add_argument("--rhinos", type=int, default=2); ap.add_argument("--show", type=int, default=3)
    a = ap.parse_args(); {"run": run, "table": table, "diff": diff, "rhino": rhino, "beside": beside}[a.what](a)
