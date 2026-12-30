#!/usr/bin/env python3
"""fb_real_ops.py - the newer operations on every part of some folders, judged (tools/fb/fb_real_ops.cpp), counted.

  fb_real_ops.py run <folder or file>... [--out build/real_ops.jsonl] [--jobs 2] [--limit 10] [--seed 1] [--times 1] [--only op] [--every n]
        goes on where the file of answers ends (a part that is in it already is left out); one process a file. Build first:
        c++ -std=c++17 -O2 -Iinclude/ek tools/fb/fb_real_ops.cpp -o build/fb_real_ops
  fb_real_ops.py table [--out ...]                the counts for every operation, the reasons of what was refused
  fb_real_ops.py list <status> [--out ...] [--op name]    every line of one status, whole, with the command that does it again
"""
import argparse, collections, json, os, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
ORDER = ("right", "refused", "wrong", "crash", "timeout", "skip")
def load(p): return [json.loads(l) for l in open(p, encoding="utf-8") if l.strip()] if os.path.exists(p) else []
def again(r, a): return f"build/fb_real_ops '{r['path']}' --solid {r['k']} --seed {r['seed']} --one {r['op']},{r['try']} --limit {a.limit}"
def run(a):
    todo = []
    for p in a.what:
        if os.path.isfile(p): todo.append(p)
        else: todo += [os.path.join(d, f) for d, _, l in os.walk(p) for f in l if f.lower().endswith((".stp", ".step"))]
    have = {(r["path"], r["seed"]) for r in load(a.out) if r["status"] == "end"}; todo = [p for p in sorted(todo) if (p, a.seed) not in have][::a.every]; print("files", len(todo), flush=True); lock = threading.Lock(); t0 = time.time(); n = [0]
    def one(p):
        c = ["build/fb_real_ops", p, "--seed", str(a.seed), "--limit", str(a.limit), "--times", str(a.times)] + (["--only", a.only] if a.only else []); rows = []; end = {"status": "end"}
        try:
            q = subprocess.run(c, capture_output=True, timeout=a.whole); text = q.stdout.decode("utf-8", "replace")
            if q.returncode: end["code"] = q.returncode
        except subprocess.TimeoutExpired as e: text = (e.stdout or b"").decode("utf-8", "replace"); end["code"] = "too long"
        for l in text.splitlines():
            try: rows.append(json.loads(l))
            except ValueError: rows.append({"status": "garbled", "why": l[:200]})
        with lock:
            with open(a.out, "a", encoding="utf-8") as o:
                for r in rows + [end]: o.write(json.dumps({**r, "path": p, "seed": a.seed}, ensure_ascii=False) + "\n")
            n[0] += 1; k = collections.Counter(r["status"] for r in rows); print(f"{n[0]}/{len(todo)} {time.time() - t0:.0f} s {os.path.basename(p)} " + " ".join(f"{s} {k[s]}" for s in ("unread",) + ORDER if k[s]) + (f"  END {end['code']}" if "code" in end else ""), flush=True)
    with ThreadPoolExecutor(a.jobs) as ex: list(ex.map(one, todo))
def table(a):
    R = load(a.out); ops = list(collections.OrderedDict((r["op"], 0) for r in R if "op" in r)); print("parts read", sum(r["status"] == "read" for r in R), "not read", sum(r["status"] == "unread" for r in R), "files that did not end by themselves", sum("code" in r for r in R)); print("%-11s" % "", *("%8s" % s for s in ORDER), "   seconds, half and all"); tot = collections.Counter()
    for o in ops:
        l = [r for r in R if r.get("op") == o]; k = collections.Counter(r["status"] for r in l); tot += k; t = sorted(r["seconds"] for r in l); print("%-11s" % o, *("%8d" % k[s] for s in ORDER), "   %.2f %.2f" % (t[len(t) // 2], t[-1]))
    print("%-11s" % "all", *("%8d" % tot[s] for s in ORDER)); print()
    for o in ops:
        k = collections.Counter(r["kind"] for r in R if r.get("op") == o and r["status"] == "refused")
        if k: print("refused %-10s" % o, ", ".join(f"{a} {b}" for a, b in k.most_common()))
def show(a):
    l = [r for r in load(a.out) if r["status"] == a.what[0] and (not a.op or r.get("op") == a.op)]; print(len(l), "lines")
    for r in l: print(f"- {r.get('op')} {r.get('file')} k{r.get('k')} [{r.get('args', '')}] {r.get('kind', '')} {r.get('why', '')}\n    " + (again(r, a) if "op" in r else r["path"]))
p = argparse.ArgumentParser(); p.add_argument("cmd", choices=("run", "table", "list")); p.add_argument("what", nargs="*"); p.add_argument("--out", default="build/real_ops.jsonl"); p.add_argument("--op")
for k, v in (("jobs", 2), ("limit", 10), ("seed", 1), ("times", 1), ("every", 1), ("whole", 3600)): p.add_argument("--" + k, type=int, default=v)
p.add_argument("--only"); a = p.parse_args(); {"run": run, "table": table, "list": show}[a.cmd](a)
