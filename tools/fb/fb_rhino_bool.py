#!/usr/bin/env python3
"""fb_rhino_bool.py - Rhino's own Booleans where no other engine has answered: the solids with free-form faces against the
four tools of fb_all_step.cpp, and the pairs of solids that only the fast engine solves.

  python tools/fb/fb_rhino_bool.py job <folder> [--parts 2]    writes the operands as STEP files (build/fb_all_step.exe with a
        folder, build/fb_write_step.exe) and one script a part; run each in a Rhino 8 of its own:
        RhinoCode.exe -r rhinocode_remotepipe_<pid> script <folder>/run_<n>.py       (answers go to <folder>/out_<n>.jsonl)
  python tools/fb/fb_rhino_bool.py compare <folder>            the volumes against samples/fast_v1_records/all.jsonl, pairs.jsonl;
        writes samples/fast_v1_records/rhino_bool.jsonl
Rhino works at the tolerance of its document, in millimetres.
"""
import collections, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import realcorpus_run as rc  # noqa: E402
ROOT = rc.ROOT; D = os.path.join(ROOT, "samples", "fast_v1_records"); OPS = ("union", "intersection", "difference")
RUN = r'''#! python3
import json, os, time
import Rhino
from System import Array
G = Rhino.Geometry; jobs = json.load(open(r"@JOB@", encoding="utf-8")); out = open(r"@OUT@", "w", encoding="utf-8"); last = {}
def load(p):
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        doc.Import(p); bs = []
        for o in doc.Objects:
            g = o.Geometry
            if isinstance(g, G.Brep): bs.append(g.DuplicateBrep())
            elif isinstance(g, G.Extrusion): bs.append(g.ToBrep())
        return bs, doc.ModelAbsoluteTolerance, str(doc.ModelUnitSystem)
    finally: doc.Dispose()
def vol(b):
    m = G.VolumeMassProperties.Compute(b, True, False, False, False, 1e-9, 1e-9) or G.VolumeMassProperties.Compute(b, True, False, False, False)
    return m.Volume if m else None
for j in jobs:
    r = dict(id=j["id"])
    try:
        if last.get("p") != j["a"]: last = dict(p=j["a"], v=load(j["a"]))
        A, tol, unit = last["v"]; B, _, _ = load(j["b"]); r["unit"] = unit; r["tol"] = tol
        if len(A) != 1 or len(B) != 1 or not A[0].IsSolid or not B[0].IsSolid: r["bad_input"] = [len(A), len(B), [b.IsSolid for b in A + B]]
        else:
            r["va"] = vol(A[0]); r["vb"] = vol(B[0])
            for op in ("union", "intersection", "difference"):
                t = time.time()
                x = G.Brep.CreateBooleanUnion(Array[G.Brep]([A[0], B[0]]), tol) if op == "union" else G.Brep.CreateBooleanIntersection(A[0], B[0], tol) if op == "intersection" else G.Brep.CreateBooleanDifference(A[0], B[0], tol)
                t = time.time() - t; e = dict(seconds=t)
                if x is None: e["returned"] = None
                else:
                    x = list(x); e["returned"] = len(x); e["solid"] = all(b.IsSolid for b in x); v = [vol(b) for b in x]
                    e["volume"] = None if None in v else sum(v)
                r[op] = e
    except Exception as ex: r["error"] = str(ex)[:300]
    out.write(json.dumps(r) + "\n"); out.flush()
out.write(json.dumps(dict(done=True, rhino=str(Rhino.RhinoApp.Version))) + "\n"); out.close()
'''


def load(p): return [json.loads(l) for l in open(p, encoding="utf-8") if l.strip()]


def job(folder, parts):
    os.makedirs(folder, exist_ok=True); folder = os.path.abspath(folder); path = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}; jobs = []
    want = collections.OrderedDict()
    for r in load(os.path.join(D, "all.jsonl")):
        if r.get("free"): want.setdefault(r["file"], []).append(r)
    with ThreadPoolExecutor(3) as ex: list(ex.map(lambda f: subprocess.run([os.path.join(ROOT, "build", "fb_all_step.exe"), path[f], "0", folder], capture_output=True), want))
    stem = lambda f: os.path.splitext(os.path.basename(path[f]))[0]
    for f, rs in want.items():
        for r in rs: a = os.path.join(folder, "%s_k%d" % (stem(f), r["k"])); jobs.append({"id": ["all", f, r["k"], r["t"]], "a": a + ".step", "b": a + "_" + r["t"] + ".step"})
    X = {(r["file"], r["k"], r["k2"], r["op"]): r["status"] for r in load(os.path.join(ROOT, "samples", "realcorpus_v1_records", "tb_pairs.jsonl"))}; P = collections.OrderedDict()
    for r in load(os.path.join(D, "pairs.jsonl")):
        if any((r.get(o) or {}).get("status") == "solved" and X[(r["file"], r["i"], r["j"], o)] != "solved" for o in OPS): P.setdefault(r["file"], []).append((r["i"], r["j"]))
    with ThreadPoolExecutor(3) as ex: list(ex.map(lambda f: subprocess.run([os.path.join(ROOT, "build", "fb_write_step.exe"), folder, path[f]], capture_output=True), P))
    for f, q in P.items():
        for i, j in q: jobs.append({"id": ["pair", f, i, j], "a": os.path.join(folder, "%s_k%d.step" % (stem(f), i)), "b": os.path.join(folder, "%s_k%d.step" % (stem(f), j))})
    miss = [j for j in jobs if not (os.path.exists(j["a"]) and os.path.exists(j["b"]))]; jobs = [j for j in jobs if j not in miss]; print("jobs %d, operands not written %d %s" % (len(jobs), len(miss), miss[:3]))
    for n in range(parts):
        p = os.path.join(folder, "job_%d.json" % n); json.dump(jobs[len(jobs) * n // parts:len(jobs) * (n + 1) // parts], open(p, "w", encoding="utf-8"))
        open(os.path.join(folder, "run_%d.py" % n), "w", encoding="utf-8", newline="\n").write(RUN.replace("@JOB@", p).replace("@OUT@", os.path.join(folder, "out_%d.jsonl" % n)))


def compare(folder):
    import glob
    F = {("all", r["file"], r["k"], r["t"]): r for r in load(os.path.join(D, "all.jsonl"))}; F.update({("pair", r["file"], r["i"], r["j"]): r for r in load(os.path.join(D, "pairs.jsonl"))})
    R = [r for p in sorted(glob.glob(os.path.join(folder, "out_*.jsonl"))) for r in load(p)]; print("finished:", [r for r in R if "done" in r]); R = [r for r in R if "id" in r]; rows = []
    for kind in ("all", "pair"):
        c = collections.Counter(); far = []; ratio = []
        for r in R:
            if r["id"][0] != kind: continue
            f = F[tuple(r["id"])]
            for o in OPS:
                q = f.get(o) or {}; h = r.get(o); c["ops"] += 1; fast = q.get("status") == "solved"; c["fast solved"] += fast
                row = {"id": r["id"], "op": o, "fast": q.get("volume") if fast else None, "size": f["va"] + f["vb"]}; rows.append(row)
                if "error" in r or "bad_input" in r or not r.get("va") or h is None: v = "Rhino: the operand is not one closed solid"
                else:
                    k = (r["va"] / f["va"]); row["scale"] = k; k = 10.0 ** round(__import__("math").log10(k)) if abs(__import__("math").log10(k) - round(__import__("math").log10(k))) < 0.02 else k
                    if h["returned"] is None or (h["returned"] and (not h["solid"] or h.get("volume") is None)): v = "Rhino: no closed solid"
                    elif not h["returned"]: v = "both empty" if fast and q["faces"] == 0 else "Rhino: an empty list"
                    else:
                        c["Rhino closed"] += 1; row["rhino"] = h["volume"] / k; v = "Rhino only"
                        if fast: d = abs(row["rhino"] - q["volume"]) / row["size"]; row["d"] = d; ratio.append(q["ms"] / 1e3 / max(h["seconds"], 1e-4)); v = "agree 1e-4" if d <= 1e-4 else "agree 1e-3" if d <= 1e-3 else "DIFFER"
                        if v == "DIFFER": far.append((d, r["id"], o, q["volume"], row["rhino"], f["va"], f["vb"]))
                row["verdict"] = v; c[v + (" (fast solved)" if fast and v.startswith("Rhino:") else "")] += 1
        ratio.sort(); print("==", kind, dict(c), "time ratio median", ratio[len(ratio) // 2] if ratio else None)
        for x in sorted(far, reverse=True)[:40]: print("   %.1e %s %s fast %.8g Rhino %.8g (a %.8g b %.8g)" % x)
    with open(os.path.join(D, "rhino_bool.jsonl"), "w", encoding="utf-8", newline="\n") as g: g.writelines(json.dumps(r) + "\n" for r in rows)


if __name__ == "__main__":
    if sys.argv[1] == "job": job(sys.argv[2], int(sys.argv[sys.argv.index("--parts") + 1]) if "--parts" in sys.argv else 2)
    else: compare(sys.argv[2])
