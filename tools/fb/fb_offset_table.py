#!/usr/bin/env python3
"""fb_offset_table.py - the answers of tools/fb/fb_real_ops.py for offset and shell, as a table in Markdown (docs/hardening/offset.md).

  fb_offset_table.py table <answers.jsonl>...            solved, refused, wrong, too long and seconds: outwards and inwards, with and without a face left out; the reasons, most first
  fb_offset_table.py diff <before.jsonl> <after.jsonl>   every operation whose status or reason changed, by part and try
"""
import collections, json, statistics, sys

def rows(paths):
    for p in paths:
        for l in open(p, encoding="utf-8"):
            if l.strip():
                r = json.loads(l)
                if r.get("op") in ("offset", "shell"): yield r

def group(r):
    a = r.get("args", "")
    if r["op"] == "offset":
        if not a: return "offset (too long, way not told)"
        return "offset outwards" if float(a) > 0 else "offset inwards"
    if not a: return "shell (too long, face not told)"
    return "shell, a face left out" if "without" in a else "shell, closed"

def table(paths):
    g = collections.defaultdict(list)
    for r in rows(paths): g[group(r)].append(r); g["all " + r["op"]].append(r)
    print("| what | tries | solved | refused | wrong | too long | crash | seconds, half / most |")
    print("|---|---|---|---|---|---|---|---|")
    for k in sorted(g):
        l = g[k]; c = collections.Counter(r["status"] for r in l); s = [r["seconds"] for r in l]
        print(f"| {k} | {len(l)} | {c['right']} | {c['refused']} | {c['wrong']} | {c['timeout']} | {c['crash']} | {statistics.median(s):.2f} / {max(s):.2f} |")
    for op in ("offset", "shell"):
        w = collections.Counter(r["why"] for r in rows(paths) if r["op"] == op and r["status"] == "refused")
        if w:
            print(f"\nreasons, {op}:\n")
            for why, n in w.most_common(): print(f"- {n} {why}")

def diff(a, b):
    key = lambda r: (r["file"], r["op"], r["try"])
    A = {key(r): r for r in rows([a])}; B = {key(r): r for r in rows([b])}; n = collections.Counter()
    for k in sorted(set(A) | set(B)):
        x, y = A.get(k, {}), B.get(k, {})
        if (x.get("status"), x.get("why")) != (y.get("status"), y.get("why")):
            n[(x.get("status"), y.get("status"))] += 1
            print(f"{k[0]} {k[1]} {k[2]} {x.get('args', '')}: {x.get('status')} ({x.get('why', '')}) -> {y.get('status')} ({y.get('why', '')}) {y.get('seconds', '')} s")
    for k, v in sorted(n.items(), key=str): print(f"  {k[0]} -> {k[1]}: {v}")

if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "table": table(sys.argv[2:])
    elif len(sys.argv) == 4 and sys.argv[1] == "diff": diff(sys.argv[2], sys.argv[3])
    else: print(__doc__); sys.exit(2)
