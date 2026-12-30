#!/usr/bin/env python3
"""fb_pair_corpus.py - the fast Boolean on two solids of one file: the operations of tb_pairs.jsonl (the exact records).

  python tools/fb/fb_pair_corpus.py [--out build/fb_pairs.jsonl] [--exe build/fb_pair_step.exe] [--jobs 3]
        one process a file (tools/fb/fb_pair_step.cpp; 10 s an operation), then the table: solved, reasons, volumes against
        the exact ones, the identities, and what the fast engine says where the exact one refused
"""
import argparse, collections, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import realcorpus_run as rc  # noqa: E402
ROOT = rc.ROOT; OPS = ("union", "intersection", "difference")
ap = argparse.ArgumentParser(); ap.add_argument("--out", default="build/fb_pairs.jsonl"); ap.add_argument("--exe", default="build/fb_pair_step.exe"); ap.add_argument("--jobs", type=int, default=3); a = ap.parse_args()
old = [json.loads(l) for l in open(os.path.join(ROOT, "samples", "realcorpus_v1_records", "tb_pairs.jsonl"), encoding="utf-8")]
E = {(r["file"], r["k"], r["k2"], r["op"]): r for r in old}; todo = collections.OrderedDict()
for f, i, j, _ in E: todo.setdefault(f, collections.OrderedDict())[(i, j)] = 1
paths = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}


def one(f):
    left = list(todo[f]); out = []
    while left:
        p = subprocess.run([os.path.abspath(a.exe), paths[f], "--limit", "10"], input="".join("%d %d\n" % q for q in left).encode(), capture_output=True); got = []
        for l in p.stdout.decode("utf-8", "replace").splitlines():
            try: got.append(json.loads(l))
            except ValueError: break
        if len(got) < len(left) and (not got or "timeout" not in got[-1]): got.append({"i": left[len(got)][0], "j": left[len(got)][1], "crash": p.returncode})
        for r in got: r["file"] = f; out.append(r)
        left = left[len(got):]
    return out


with ThreadPoolExecutor(a.jobs) as ex: R = [r for q in ex.map(one, todo) for r in q]
with open(a.out, "w", encoding="utf-8", newline="\n") as g: g.writelines(json.dumps(r) + "\n" for r in R)
n = solved = 0; why = collections.Counter(); st = collections.Counter(); d = []; ms = []; ident = []; far = []
for r in R:
    v = {}
    for op in OPS:
        n += 1; q = r.get(op) or {"status": "crash" if "crash" in r else "unread" if "unread" in r else "timeout"}; e = E[(r["file"], r["i"], r["j"], op)]; st[(e["status"], q["status"])] += 1
        if q["status"] != "solved": why[q["status"] + " " + q.get("kind", "") + ": " + q.get("why", "")[:70]] += 1; continue
        solved += 1; ms.append(q["ms"]); v[op] = q["volume"]
        if e["status"] == "solved":
            x = abs(q["volume"] - e["volume"]) / (r["va"] + r["vb"]); d.append(x)
            if x > 1e-6: far.append((x, r["file"], r["i"], r["j"], op, q["volume"], e["volume"]))
    if len(v) == 3: ident.append((max(abs(v["union"] + v["intersection"] - r["va"] - r["vb"]), abs(v["difference"] + v["intersection"] - r["va"])) / (r["va"] + r["vb"]), r["file"], r["i"], r["j"]))
print("operations %d of %d, solved %d (%.1f%%)" % (n, len(old), solved, 100.0 * solved / n)); print("exact -> fast:", dict(st))
for k, c in why.most_common(12): print("  %4d  %s" % (c, k))
d.sort(); ms.sort(); ident.sort(reverse=True); far.sort(reverse=True)
print("volume against exact, of |A| + |B|: %d compared, median %.1e, %s" % (len(d), d[len(d) // 2], {t: sum(x > t for x in d) for t in (1e-8, 1e-6, 1e-5, 1e-4)}))
for x in far[:12]: print("   %.1e %s %d %d %s fast %.10g exact %.10g" % x)
print("identities: %d triples, %s" % (len(ident), {t: sum(x[0] > t for x in ident) for t in (1e-8, 1e-6, 1e-5, 1e-4)})); print("  ", ident[:4])
print("ms: median %.2f, 95%% %.2f, most %.1f" % (ms[len(ms) // 2], ms[int(.95 * len(ms))], ms[-1]))
