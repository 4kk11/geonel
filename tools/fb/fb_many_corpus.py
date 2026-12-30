#!/usr/bin/env python3
"""fb_many_corpus.py - more than two solids at once (geonel many) on real parts: every part with several tools together.

  python tools/fb/fb_many_corpus.py run <folder> [--every N] [--jobs 4] [--out rows.jsonl]
        <folder>: operands as STEP files (made here by build/fb_all_step.exe where they are not there yet): the solid and its
        tools b (block), c (cylinder), s (ball), m (a moved copy). Three operations each, with b, c, s and m together:
        union of all five, the solid less the four, the solid cut by the four. Every N-th solid without free-form faces,
        all with. Judged by |A - T| + |A n T| = |A|. Writes <folder>/many_run.py: the same in Rhino 8
        --exe, --maker: another geonel, another fb_all_step (two versions on the same operands); --results: the folder of the answers
  python tools/fb/fb_many_corpus.py compare <folder> [--out rows.jsonl]     the volumes against Rhino's
"""
import collections, glob, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import realcorpus_run as rc  # noqa: E402
import fb_rhino_bool as rb  # noqa: E402
ROOT = rc.ROOT; D = os.path.join(ROOT, "samples", "fast_v1_records"); OPS = ("union", "intersection", "difference"); TOOLS = "bcsm"
arg = lambda n, d: sys.argv[sys.argv.index(n) + 1] if n in sys.argv else d
HEAD = r'''PART, PARTS = @PART@, @PARTS@; path = r"@OUT@"; had = set()
if os.path.isfile(path):
    for l in open(path, encoding="utf-8"):
        h = json.loads(l)
        if "id" in h or "begun" in h: had.add(json.dumps(h.get("id") or h["begun"]))
out = open(path, "a", encoding="utf-8")'''
RHINO = rb.RUN.split("for j in jobs:")[0].replace('out = open(r"@OUT@", "w", encoding="utf-8"); last = {}', HEAD).replace("1e-9, 1e-9)", "1e-6, 1e-6)") + r'''
for j in jobs[PART::PARTS]:
    if json.dumps(j["id"]) in had: continue  # (done, or begun when Rhino hung on it and was stopped)
    out.write(json.dumps({"begun": j["id"]}) + "\n"); out.flush()
    r = dict(id=j["id"])
    try:
        A, tol, unit = load(j["a"]); T = [load(p)[0] for p in j["t"]]; r["unit"] = unit
        if len(A) != 1 or not A[0].IsSolid or any(len(b) != 1 or not b[0].IsSolid for b in T): r["bad_input"] = True
        else:
            r["va"] = vol(A[0]); a = Array[G.Brep](A); t = Array[G.Brep]([b[0] for b in T])
            for op in ("union", "intersection", "difference"):
                s = time.time(); x = G.Brep.CreateBooleanUnion(Array[G.Brep](A + [b[0] for b in T]), tol) if op == "union" else G.Brep.CreateBooleanIntersection(a, t, tol) if op == "intersection" else G.Brep.CreateBooleanDifference(a, t, tol)
                e = dict(seconds=time.time() - s)
                if x is None: e["returned"] = None
                else: x = list(x); e["returned"] = len(x); e["solid"] = all(b.IsSolid for b in x); v = [vol(b) for b in x]; e["volume"] = None if None in v else sum(v)
                r[op] = e
    except Exception as ex: r["error"] = str(ex)[:300]
    out.write(json.dumps(r) + "\n"); out.flush()
out.write(json.dumps(dict(done=True, rhino=str(Rhino.RhinoApp.Version))) + "\n"); out.close()
'''


def run(folder):
    os.makedirs(folder, exist_ok=True); folder = os.path.abspath(folder); path = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}; stem = lambda f: os.path.splitext(os.path.basename(path[f]))[0]
    S = collections.OrderedDict(); [S.setdefault((r["file"], r["k"]), r) for r in rb.load(os.path.join(D, "all.jsonl")) if "k" in r]; every = int(arg("--every", "4")); plain = [k for k, r in S.items() if not r.get("free")][::every]; keys = [k for k, r in S.items() if r.get("free")][::int(arg("--every-free", "1"))] + plain
    base = lambda k: os.path.join(folder, "%s_k%d" % (stem(k[0]), k[1])); there = lambda k: all(os.path.exists(p) for p in [base(k) + ".step"] + [base(k) + "_%s.step" % t for t in TOOLS])
    miss = sorted({k[0] for k in keys if not there(k)}); jobs = int(arg("--jobs", "4"))
    with ThreadPoolExecutor(jobs) as ex: list(ex.map(lambda f: subprocess.run([os.path.abspath(arg("--maker", os.path.join(ROOT, "build", "fb_all_step.exe"))), path[f], "0", folder, "all"], capture_output=True), miss))
    keys = [k for k in keys if there(k)]; exe = os.path.abspath(arg("--exe", os.path.join(ROOT, "build", "geonel.exe"))); out = os.path.abspath(arg("--results", os.path.join(folder, "many_out"))); os.makedirs(out, exist_ok=True); t0 = time.time()
    def one(k):
        a = base(k) + ".step"; T = [base(k) + "_%s.step" % t for t in TOOLS]; row = {"file": k[0], "k": k[1], "free": bool(S[k].get("free"))}
        for op in OPS:
            o = os.path.join(out, "%s_%s.step" % (os.path.basename(base(k)), op)); cmd = [exe, "many", op, o] + ([a] + T if op == "union" else [a, "--with"] + T) + ["--force", "--json", "--timeout", "30"]
            j = json.loads(subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8").stdout or '{"status": "died"}'); q = {"status": j["status"]}
            if j["status"] in ("solved", "empty"): q.update(volume=j.get("result", {}).get("volume", 0), faces=j.get("result", {}).get("faces", 0), solids=j.get("result", {}).get("solids", 0), ms=1e3 * j["seconds"]["boolean"], put_off=j["check"]["put_off"]); row["va"] = j["a"][0]["volume"]; row["vt"] = sum(x["volume"] for x in j["a"][1:] + j["b"])
            else: q.update(kind=j.get("kind"), why=j.get("why", "")[:160])
            row[op] = q
        return row
    with ThreadPoolExecutor(jobs) as ex: rows = list(ex.map(one, keys))
    with open(arg("--out", os.path.join(folder, "many.jsonl")), "w", encoding="utf-8", newline="\n") as g: g.writelines(json.dumps(r) + "\n" for r in rows)
    done = lambda q: q["status"] in ("solved", "empty")
    for nm, W in (("free-form", [r for r in rows if r["free"]]), ("the others", [r for r in rows if not r["free"]])):
        q = [r[o] for r in W for o in OPS]; ms = sorted(x["ms"] for x in q if done(x)); miss = [abs(r["intersection"]["volume"] + r["difference"]["volume"] - r["va"]) / r["va"] for r in W if done(r["intersection"]) and done(r["difference"])]
        print("== %s: %d solids, solved %d of %d; |A - T| + |A n T| off |A|: > 1e-6 %d, > 1e-5 %d, > 1e-4 %d; ms median %.1f, 95%% %.1f, most %.0f" % (nm, len(W), sum(map(done, q)), len(q), *[sum(m > e for m in miss) for e in (1e-6, 1e-5, 1e-4)], ms[len(ms) // 2], ms[len(ms) * 95 // 100], ms[-1]))
        for w, n in collections.Counter((x["status"], x.get("kind"), x.get("why", "")[:110]) for x in q if not done(x)).most_common(12): print("   ", n, *w)
    print("seconds", round(time.time() - t0)); json.dump([{"id": [*k], "a": base(k) + ".step", "t": [base(k) + "_%s.step" % t for t in TOOLS]} for k in keys], open(os.path.join(folder, "many_job.json"), "w"))
    parts = int(arg("--parts", "3"))
    for p in range(parts): open(os.path.join(folder, "many_run%d.py" % p), "w", encoding="utf-8", newline="\n").write(RHINO.replace("@JOB@", os.path.join(folder, "many_job.json")).replace("@OUT@", os.path.join(folder, "many_rhino%d.jsonl" % p)).replace("@PARTS@", str(parts)).replace("@PART@", str(p)))


def compare(folder):
    F = {(r["file"], r["k"]): r for r in rb.load(arg("--out", os.path.join(folder, "many.jsonl")))}; c = collections.Counter(); far = []; t = []
    for h in [x for p in sorted(glob.glob(os.path.join(folder, "many_rhino[0-9]*.jsonl"))) for x in rb.load(p)]:
        if "begun" in h: c["Rhino: begun"] += 1; continue
        if "done" in h: print(h); continue
        f = F[tuple(h["id"])]
        for o in OPS:
            q = f[o]; fast = q["status"] in ("solved", "empty"); c["ops"] += 1; c["fast solved"] += fast; e = h.get(o)
            if not e: c["Rhino: input"] += 1; continue
            if e["returned"] is None or (e["returned"] and (not e["solid"] or e["volume"] is None)): c["Rhino: no closed solid" + (" (fast solved)" if fast else "")] += 1; continue
            if not e["returned"]: c["Rhino: empty" + (" (fast empty)" if q["status"] == "empty" else " (fast solved)" if fast else "")] += 1; continue
            c["Rhino solved"] += 1
            if not fast: c["Rhino only"] += 1; continue
            k = 10.0 ** round(__import__("math").log10(h["va"] / f["va"])); k = k if abs(h["va"] / f["va"] / k - 1) < 1e-2 else h["va"] / f["va"]; d = abs(e["volume"] / k - q["volume"]) / (f["va"] + f["vt"]); c["agree 1e-4" if d <= 1e-4 else "agree 1e-3" if d <= 1e-3 else "DIFFER"] += 1; t.append(q["ms"] / 1e3 / max(e["seconds"], 1e-4))
            if d > 1e-3: far.append((d, h["id"], o, q["volume"], e["volume"] / k, f["va"]))
    t.sort(); print(dict(c), "time ratio median", t[len(t) // 2] if t else None)
    for x in sorted(far, reverse=True)[:30]: print("   %.1e %s %s fast %.8g Rhino %.8g (a %.8g)" % x)


if __name__ == "__main__": run(sys.argv[2]) if sys.argv[1] == "run" else compare(sys.argv[2])
