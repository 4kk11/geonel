#!/usr/bin/env python3
"""fb_split_corpus.py - the solids of the corpus cut by five sheets each (tools/fb/fb_split_step.cpp): a plane, a plane along the faces, the
side of a cylinder, a free-form face, two planes that cross. The parts must add up to the solid; the parts on either side of
the first four have the volume and the number of lumps of A n B and A - B by fastBoolean.

  python tools/fb/fb_split_corpus.py [--out samples/fast_v1_records/split.jsonl] [--exe build/fb_split_step.exe] [--jobs 3] [--table] [--keep folder]
        --keep: every part as a STEP file, and <folder>/facts.jsonl for tools/fb/fb_rhino.py compare
The table: the 243 solids of the tools' corpus (tools.jsonl), the solids with free-form faces, all.
"""
import argparse, collections, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import realcorpus_run as rc  # noqa: E402
REC = os.path.join(rc.ROOT, "samples", "fast_v1_records"); T = "pacfx"
ap = argparse.ArgumentParser(); ap.add_argument("--out", default=os.path.join(REC, "split.jsonl")); ap.add_argument("--exe", default="build/fb_split_step.exe"); ap.add_argument("--jobs", type=int, default=3); ap.add_argument("--table", action="store_true"); ap.add_argument("--keep"); ap.add_argument("--show", type=int, default=5); a = ap.parse_args()


def one(e):
    out = []; facts = []; start = 0
    while True:
        p = subprocess.run([os.path.abspath(a.exe), rc.local_path(e), str(start)] + ([a.keep] if a.keep else []), capture_output=True); bad = False; facts += p.stderr.decode("utf-8", "replace").splitlines()
        for l in p.stdout.decode("utf-8", "replace").splitlines():
            try: r = json.loads(l)
            except ValueError: bad = True; r = json.loads(l[:l.index(', "va"')] + "}") if ', "va"' in l else None
            if r: r["file"] = e["id"]; r.update({"crash": p.returncode} if bad else {}); out.append(r); start = 5 * r["k"] + T.index(r["t"]) + 1
        if p.returncode == 0: return out, facts
        if not bad: out.append({"file": e["id"], "lost": p.returncode}); return out, facts


if not a.table:
    if a.keep: os.makedirs(a.keep, exist_ok=True)
    with ThreadPoolExecutor(a.jobs) as ex: Q = list(ex.map(one, rc.manifest()["files"]))
    with open(a.out, "w", encoding="utf-8", newline="\n") as g: g.writelines(json.dumps(r) + "\n" for q in Q for r in q[0])
    if a.keep: open(os.path.join(a.keep, "facts.jsonl"), "w", encoding="utf-8", newline="\n").writelines(l + "\n" for q in Q for l in q[1] if l.startswith("{"))
R = [json.loads(l) for l in open(a.out, encoding="utf-8")]; print("lost files:", [r for r in R if "lost" in r]); R = [r for r in R if "k" in r]
tools = {(r["file"], r["k"]) for r in (json.loads(l) for l in open(os.path.join(REC, "tools.jsonl"), encoding="utf-8"))}
for name, sel in (("the solids of the tools", lambda r: (r["file"], r["k"]) in tools), ("free-form faces", lambda r: r.get("free")), ("all", lambda r: True)):
    Q = [r for r in R if sel(r)]; S = [r for r in Q if r.get("status") == "solved"]; why = collections.Counter(); ms = sorted(r["ms"] for r in S); most = collections.Counter(); D = []; other = []; X = []; n = beyond = 0; ratio = []
    if not S: continue
    for r in Q:
        if r.get("status") != "solved": why["%s: %s%s" % (r.get("kind", "timeout" if "timeout" in r else "crash"), "".join(c for c in r.get("why", "") if not c.isdigit())[:70], "" if r["t"] == "x" or "volumes" not in r.get("boolean", {}) else "   (both Booleans solved)")] += 1; continue
        v = r["volumes"]; D.append((abs(sum(v) - r["va"]) / r["va"], r["file"], r["k"], r["t"])); most[min(sum(r["parts"]), 9)] += 1; b = r.get("boolean", {})
        if "volumes" not in b: beyond += r["t"] != "x"; continue
        n += 1; ratio.append(r["ms"] / b["ms"])
        if sum(r["parts"]) == 1: d = min(abs(w - r["va"]) for w in b["volumes"]) / r["va"]; same = True  # (not cut: the whole of it on one side)
        else: d = max(abs(v[0] - b["volumes"][0]), abs(v[2] - b["volumes"][1]), v[1]) / r["va"]; same = [r["parts"][0], r["parts"][2]] == b["lumps"]
        X.append((d, r["file"], r["k"], r["t"]))
        if not same: other.append((r["file"], r["k"], r["t"], r["parts"], b["lumps"]))
    over = lambda L: {t: sum(x[0] > t for x in L) for t in (1e-8, 1e-6, 1e-5, 1e-4, 1e-3)}; D.sort(reverse=True); X.sort(reverse=True); ratio.sort()
    print("== %s: %d solids, cuts %d, solved %d (%.2f%%); by sheet %s; volumes not positive %d" % (name, len({(r["file"], r["k"]) for r in Q}), len(Q), len(S), 100 * len(S) / len(Q), {t: "%d/%d" % (sum(r["t"] == t for r in S), sum(r["t"] == t for r in Q)) for t in T}, sum("negative" in r for r in S)))
    print("   parts a cut (9: or more): %s" % dict(sorted(most.items()))); print("   the parts against the solid: %s; %s" % (over(D), D[:2])); print("   against the Booleans: %d, %s, another number of parts %d; %s; solved where a Boolean is refused %d" % (n, over(X), len(other), X[:2], beyond))
    print("   ms: median %.2f, 95%% %.1f, most %.0f; of the two Booleans' time (median) %.2f" % (ms[len(ms) // 2], ms[int(.95 * len(ms))], ms[-1], ratio[len(ratio) // 2]))
    for x in other[:a.show]: print("   parts, lumps:", *x)
    for k, c in why.most_common(14): print("   %5d  %s" % (c, k))
