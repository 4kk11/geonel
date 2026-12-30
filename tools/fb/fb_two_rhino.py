#!/usr/bin/env python3
"""fb_two_rhino.py - two solids at once, a free-form face in one of them at least: the time (Boolean + check of the volumes) and the
volume of geonel against Rhino's own Boolean of the same two STEP files (written and timed by tools/fb/fb_rhino_bool.py in <folder>).

  fb_two_rhino.py run <folder> [--exe build/geonel.exe] [--jobs 6] [--every 1] [--keep <folder for the results>]
  fb_two_rhino.py table            the record (samples/fast_v1_records/two_rhino.jsonl)
"""
import collections, glob, hashlib, json, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); REC = os.path.join(ROOT, "samples", "fast_v1_records", "two_rhino.jsonl")
arg = lambda n, d: sys.argv[sys.argv.index(n) + 1] if n in sys.argv else d


def run(folder):
    R, P = {}, {}
    for p in sorted(glob.glob(os.path.join(folder, "out_*.jsonl"))):
        for r in map(json.loads, open(p, encoding="utf-8")):
            if "id" in r and r.get("va"): R[json.dumps(r["id"])] = r
    for p in sorted(glob.glob(os.path.join(folder, "job_*.json"))):
        for j in json.load(open(p, encoding="utf-8")):
            if isinstance(j, dict) and "b" in j: P[json.dumps(j["id"])] = j
    W = [(k, o) for k in sorted(R) if k in P for o in ("union", "intersection", "difference") if o in R[k]][::int(arg("--every", 1))]
    exe = os.path.abspath(arg("--exe", os.path.join(ROOT, "build", "geonel.exe" if os.name == "nt" else "geonel"))); keep = arg("--keep", None); out = os.path.abspath(keep or tempfile.mkdtemp()); os.makedirs(out, exist_ok=True)

    def one(w):
        k, o = w; t = os.path.join(out, hashlib.md5((k + o).encode()).hexdigest()[:16] + ".step"); h = R[k][o]
        q = subprocess.run([exe, P[k]["a"], P[k]["b"], o, t, "--json", "--force", "--engine", "fast"], capture_output=True, text=True, encoding="utf-8")
        if not keep and os.path.exists(t): os.remove(t)
        try: d = json.loads(q.stdout)
        except ValueError: d = {"status": "crash", "why": q.stderr[-200:]}
        s = d.get("seconds") if isinstance(d.get("seconds"), dict) else {}; mm = ((d.get("unit_metres") or 1) * 1000) ** 3
        r = {"id": json.loads(k), "op": o, "status": d.get("status"), "why": d.get("why"), "ms": 1e3 * (s.get("boolean", 0) + s.get("check", 0)), "rhino_ms": 1e3 * h["seconds"], "rhino_returned": h.get("returned"), "rhino_solid": h.get("solid"), "rhino_mm3": h.get("volume")}
        if d.get("status") == "solved": r.update(mm3=d["result"]["volume"] * mm, both_mm3=(d["a"]["volume"] + d["b"]["volume"]) * mm)
        if keep: r["step"] = os.path.basename(t)
        return r
    with ThreadPoolExecutor(int(arg("--jobs", 6))) as ex: rows = list(ex.map(one, W))
    with open(arg("--out", REC), "w", encoding="utf-8", newline="\n") as f: f.writelines(json.dumps(r) + "\n" for r in rows)
    table()


def table():
    rows = [json.loads(l) for l in open(arg("--out", REC), encoding="utf-8")]; c, far, X = collections.Counter(), collections.Counter(), []
    for r in rows:
        ok = r["status"] in ("solved", "empty"); there = r["rhino_returned"] == 0 or (r["rhino_solid"] and r["rhino_mm3"] is not None)
        c["both" if ok and there else "ours only" if ok else "Rhino only" if there and r["rhino_returned"] else "neither"] += 1
        if ok and there: X.append((r["ms"], r["rhino_ms"]))
        if r["status"] == "solved" and r["rhino_solid"] and r["rhino_mm3"]: e = abs(r["mm3"] - r["rhino_mm3"]) / r["both_mm3"]; far[next((n for n in ("1e-5", "1e-4", "1e-3") if e < float(n)), "more")] += 1
    q = lambda i, f: sorted(x[i] for x in X)[min(len(X) - 1, int(f * len(X)))]; slow = sum(a > b for a, b in X)
    print("operations %d, solved %d; %s" % (len(rows), sum(r["status"] in ("solved", "empty") for r in rows), dict(c))); print("  volume off Rhino's, of |A| + |B|, below:", dict(far))
    for i, n in enumerate(("here ", "Rhino")): print("  %s ms: median %.1f, 95%% %.0f, most %.0f, sum %.0f s" % (n, q(i, .5), q(i, .95), q(i, 1), sum(x[i] for x in X) / 1e3))
    print("  slower than Rhino: %d of %d (%.1f%%)" % (slow, len(X), 100 * slow / len(X)))
    for w, n in collections.Counter(r["why"] for r in rows if r["status"] not in ("solved", "empty")).most_common(): print("  %3d  %s" % (n, w))


if __name__ == "__main__": run(sys.argv[2]) if sys.argv[1] == "run" else table()
