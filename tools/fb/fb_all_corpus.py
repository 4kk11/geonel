#!/usr/bin/env python3
"""fb_all_corpus.py - every solid of the corpus (free-form faces too) against four tools, three operations each, with
the fast engine (tools/fb/fb_all_step.cpp), and the table by kind of solid. No other engine answers these: what is checked
is the engine's own check and the identities of the volumes.

  python tools/fb/fb_all_corpus.py [--out samples/fast_v1_records/all.jsonl] [--exe build/fb_all_step.exe] [--jobs 3]
"""
import argparse, collections, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import realcorpus_run as rc  # noqa: E402
ap = argparse.ArgumentParser(); ap.add_argument("--out", default=os.path.join(rc.ROOT, "samples", "fast_v1_records", "all.jsonl")); ap.add_argument("--exe", default="build/fb_all_step.exe"); ap.add_argument("--jobs", type=int, default=3); ap.add_argument("--table", action="store_true"); a = ap.parse_args()
OPS = ("union", "intersection", "difference")


def one(e):
    out = []; start = 0
    while True:
        p = subprocess.run([os.path.abspath(a.exe), rc.local_path(e), str(start)], capture_output=True); bad = False
        for l in p.stdout.decode("utf-8", "replace").splitlines():
            try: r = json.loads(l)
            except ValueError: bad = True; r = json.loads(l[:l.index(', "union"')] + "}") if ', "union"' in l else None
            if r: r["file"] = e["id"]; r.update({"crash": p.returncode} if bad else {}); out.append(r); start = 4 * r["k"] + "cbsm".index(r["t"]) + 1
        if p.returncode == 0: return out
        if not bad and not (out and "timeout" in out[-1]): out.append({"file": e["id"], "lost": p.returncode}); return out


if not a.table:
    with ThreadPoolExecutor(a.jobs) as ex: R = [r for q in ex.map(one, rc.manifest()["files"]) for r in q]
    with open(a.out, "w", encoding="utf-8", newline="\n") as g: g.writelines(json.dumps(r) + "\n" for r in R)
R = [json.loads(l) for l in open(a.out, encoding="utf-8")]
print("lost files:", [r for r in R if "lost" in r])
for name, sel in (("all", lambda r: True), ("no free-form face", lambda r: not r["free"]), ("free-form faces", lambda r: r["free"])):
    Q = [r for r in R if "k" in r and sel(r)]; why = collections.Counter(); ms = []; ident = []; n = ok = 0; by = collections.Counter(); unm = 0; beyond = []
    for r in Q:
        v = {}
        for o in OPS:
            n += 1; q = r.get(o) or {"status": "timeout" if "timeout" in r else "crash"}
            if q["status"] == "solved":
                ok += 1; by[r["t"]] += 1; ms.append(q["ms"])
                if q["volume"] < 0: unm += 1
                else: v[o] = q["volume"]
            else: why[q["status"] + " " + q.get("kind", "") + ": " + "".join(c for c in q.get("why", "") if not c.isdigit())[:60]] += 1
        s = r["va"] + r["vb"]; d = []
        if "union" in v and "intersection" in v: d.append(abs(v["union"] + v["intersection"] - s) / s)
        if "difference" in v and "intersection" in v: d.append(abs(v["difference"] + v["intersection"] - r["va"]) / s)
        if d: ident.append((max(d), r["file"], r["k"], r["t"]))
    ms.sort(); ident.sort(reverse=True)
    print("== %s: %d solids, operations %d, solved %d (%.2f%%); by tool %s; no volume %d" % (name, len({(r["file"], r["k"]) for r in Q}), n, ok, 100.0 * ok / max(1, n), {t: "%.1f%%" % (100.0 * by[t] / max(1, 3 * sum(r["t"] == t for r in Q))) for t in "cbsm"}, unm))
    print("   identities: %d, %s; %s" % (len(ident), {t: sum(x[0] > t for x in ident) for t in (1e-8, 1e-6, 1e-5, 1e-4, 1e-3)}, ident[:3]))
    print("   ms: median %.2f, 95%% %.1f, most %.0f" % (ms[len(ms) // 2], ms[int(.95 * len(ms))], ms[-1]))
    for k, c in why.most_common(9): print("   %5d  %s" % (c, k))
