#!/usr/bin/env python3
"""fb_fillet_corpus.py - edges of every solid of the corpus rounded with the fast engine (tools/fb/fb_fillet_step.cpp), and the table.

  python tools/fb/fb_fillet_corpus.py [--out samples/fast_v1_records/fillet.jsonl] [--exe build/fb_fillet_step.exe] [--jobs 6] [--every 1] [--folder <for the STEP files>] [--table]
"""
import argparse, collections, json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import realcorpus_run as rc  # noqa: E402
ap = argparse.ArgumentParser(); ap.add_argument("--out", default=os.path.join(rc.ROOT, "samples", "fast_v1_records", "fillet.jsonl")); ap.add_argument("--exe", default="build/fb_fillet_step.exe"); ap.add_argument("--jobs", type=int, default=6); ap.add_argument("--every", type=int, default=1); ap.add_argument("--folder", default=""); ap.add_argument("--table", action="store_true"); ap.add_argument("--show", type=int, default=2)
TASKS = "stuSTUfa"


def one(a, e):
    out = []; start = 0
    if not os.path.exists(rc.local_path(e)): raise SystemExit("no corpus: set REALCORPUS_DATA (%s)" % rc.local_path(e))
    while True:
        p = subprocess.run([os.path.abspath(a.exe), rc.local_path(e), str(start)] + ([os.path.abspath(a.folder)] if a.folder else []), capture_output=True); bad = False; last = None
        for l in p.stdout.decode("utf-8", "replace").splitlines():
            try: r = json.loads(l)
            except ValueError: bad = True; r = json.loads(l[:l.rindex(", ")] + ', "status": "crash", "exit": %d}' % p.returncode) if ", " in l else None
            if r: r["file"] = e["id"]; out.append(r); last = r
        if p.returncode == 0: return out
        if last is None or 8 * last["k"] + TASKS.index(last["t"]) + 1 <= start: out.append({"file": e["id"], "lost": p.returncode}); return out
        start = 8 * last["k"] + TASKS.index(last["t"]) + 1


def table(R, show):
    print("lost files:", [r["file"] for r in R if "lost" in r]); R = [r for r in R if "k" in r]; name = {"s": "one edge 1%", "S": "one edge 3%", "f": "round a face 1%", "a": "every edge 0.5%"}
    for g, sel in (("no free-form face", lambda r: not r["free"]), ("free-form faces", lambda r: r["free"])):
        for t, ts in (("s", "stu"), ("S", "STU"), ("f", "f"), ("a", "a")):
            Q = [r for r in R if sel(r) and r["t"] in ts]; ok = [r for r in Q if r["status"] == "solved"]; ms = sorted(r["ms"] for r in ok)
            if ms: print("%-18s %-16s %5d of %5d solved (%.1f%%)  ms: median %.2f, 95%% %.1f, most %.0f" % (g, name[t], len(ok), len(Q), 100 * len(ok) / len(Q), ms[len(ms) // 2], ms[len(ms) * 95 // 100], ms[-1]))
    c = collections.defaultdict(list)
    for r in R:
        if r["status"] != "solved": c[r["status"] + " " + r.get("kind", "") + ": " + re.sub(r"[-+]?\d[\d.]*(?:e[-+]?\d+)?", "#", r.get("why", ""))[:90]].append(r)
    for k, l in sorted(c.items(), key=lambda x: -len(x[1])): print("%6d  %s   %s" % (len(l), k, " ".join("%s/%d%s" % (r["file"], r["k"], r["t"]) for r in l[:show])))


if __name__ == "__main__":
    a = ap.parse_args()
    if not a.table:
        if a.folder: os.makedirs(a.folder, exist_ok=True)
        with ThreadPoolExecutor(a.jobs) as ex: R = [r for q in ex.map(lambda e: one(a, e), rc.manifest()["files"][::a.every]) for r in q]
        with open(a.out, "w", encoding="utf-8", newline="\n") as g: g.writelines(json.dumps(r) + "\n" for r in R)
    table([json.loads(l) for l in open(a.out, encoding="utf-8")], a.show)
