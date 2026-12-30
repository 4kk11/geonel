"""The rounding of edges by three kernels - ours, Rhino 8, OCCT - on the same tasks: who answers, who is right, how long it takes.

  python tools/fb/fb_fillet_corpus.py --out build/fillet_time.jsonl --jobs 4            ours, for the times
  FILLET_JUDGE=1 python tools/fb/fb_fillet_corpus.py --out build/fillet_judged.jsonl    ours, every answer looked at by the judge
  python tools/fb/fb_fillet_rhino.py run <folder> <record> ...                          Rhino's answers  (folder/rhino_fillet*.jsonl)
  python tools/fb/fb_fillet_occt.py run <folder> <record> ...                           OCCT's answers   (folder/occt_fillet*.jsonl)
  python tools/fb/fb_fillet_bench.py judge <folder> build/fillet_time.jsonl build/fillet_judged.jsonl     which answers have to be looked at
        (needs build/fjs.exe, made of tools/fb/fillet_judge_step.cpp; writes folder/need_rhino.txt, need_occt.txt; run the two tools above with --keep @these, then this again: it judges what is saved)
  python tools/fb/fb_fillet_bench.py table <folder> build/fillet_time.jsonl build/fillet_judged.jsonl [--out samples/fast_v1_records/fillet_three.jsonl]

What is right. Two kernels that change the volume by the same (2 % of the change, or 1e-5 of the solid): both right. An answer that nobody
shares is looked at by itself (tests/fillet_judge.hpp, tools/fb/fillet_judge_step.cpp): at places all over its blends the ball of the radius must
touch two other faces, and no edge that was asked for may still be there. right: at 95 % of the places or more. other: at 50 to 95 %: a patch
that is no rolling ball fills a corner. wrong: at fewer, or an edge is still there. untold: the result cannot be read, or was not saved.
"""
import argparse, collections, glob, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
K = ("ek", "Rhino", "OCCT")

def records(path): return {(r["file"], r["k"], r["t"]): r for r in map(json.loads, open(path, encoding="utf-8")) if "k" in r}
def others(folder, pattern):
    H = {}
    for p in sorted(glob.glob(os.path.join(folder, pattern))):
        for line in open(p, encoding="utf-8"):
            try: h = json.loads(line)
            except ValueError: continue  # (cut off when the program was stopped)
            if "begun" in h: H.setdefault(tuple(h["begun"]), {"hung": True})
            elif "id" in h: H[tuple(h["id"])] = h
    return H
def change(h):
    """by how much the volume changed; None: no answer; "nc": the task is not the same for this kernel"""
    if h.get("bad_input") or h.get("unfound") or ("edges" in h and not h["edges"]): return "nc"
    v = h.get("volume") or []; s = h.get("scale", 1) ** 3
    if not v or None in v or not all(h["solid"]): return None
    d = (sum(v) - h["va"]) / s; return d if abs(d) > 1e-12 * h["va"] / s else None
def same(a, b, va): d = abs(a - b); x = max(abs(a), abs(b)); return d <= max(1e-5 * va, .02 * x) and (d < .2 * x or d < 1e-6 * va)
def verdict(j):
    if j is None or "error" in j or j.get("places") is None: return "untold"
    if j.get("kept") or not j.get("places"): return "wrong"
    q = j["lone"] / j["places"]; return "right" if q <= .05 else "other" if q <= .5 else "wrong"
def name(k): return "%s/%d/%s" % k

def load(a):
    F = records(a.time); J = records(a.judged); H = {"Rhino": others(a.folder, "rhino_fillet[0-9]*.jsonl"), "OCCT": others(a.folder, "occt_fillet[0-9]*.jsonl")}; T = {}; out = collections.Counter()
    for k, f in F.items():
        if any(k not in H[x] for x in H): out["no record"] += 1; continue
        d = {x: change(H[x][k]) for x in H}
        if "nc" in d.values(): out["not comparable"] += 1; continue
        d["ek"] = f["volume"] - f["va"] if f["status"] == "solved" else None; t = {"ek": f["ms"], "Rhino": H["Rhino"][k].get("seconds", 0) * 1e3, "OCCT": H["OCCT"][k].get("seconds", 0) * 1e3}
        T[k] = dict(d=d, ms=t, va=f["va"], free=f["free"], backed={x: d[x] is not None and any(d[y] is not None and same(d[x], d[y], f["va"]) for y in K if y != x) for x in K})
    return F, J, T, out

def judge(a):
    F, J, T, _ = load(a); import realcorpus_run as rc
    path = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}
    for x, sub in (("Rhino", "rhino"), ("OCCT", "occt")):
        need = [k for k, r in T.items() if r["d"][x] is not None and not r["backed"][x]]; open(os.path.join(a.folder, "need_%s.txt" % sub), "w", newline="\n").write("".join(name(k) + "\n" for k in need)); jobs = []
        for k in need:
            f = J[k]; stem = "%s_k%d" % (os.path.splitext(os.path.basename(path[k[0]]))[0], k[1]); q = os.path.join(a.folder, sub, stem + "_" + ("x" if k[2] < "a" else "") + k[2] + ".step")
            if os.path.exists(q): jobs.append((name(k), "\t".join([name(k), os.path.join(a.folder, stem + ".step"), q, repr(f["metres"]), repr(f["r"]), " ".join(repr(c) for p in f["at"] for c in p)])))
        def one(j):
            try: s = subprocess.run([os.path.abspath(a.exe)], input=j[1] + "\n", capture_output=True, text=True, timeout=40).stdout.strip()
            except subprocess.TimeoutExpired: return dict(name=j[0], error="timeout")
            return json.loads(s) if s.endswith("}") else dict(name=j[0], error="crash")
        with ThreadPoolExecutor(a.jobs) as ex: R = list(ex.map(one, jobs))
        open(os.path.join(a.folder, "judged_%s.jsonl" % sub), "w", newline="\n").write("".join(json.dumps(r) + "\n" for r in R)); print("%s: %d answers that nobody shares, %d saved and looked at" % (x, len(need), len(R)))

def table(a):
    F, J, T, out = load(a); seen = {x: {r["name"]: r for r in map(json.loads, open(os.path.join(a.folder, "judged_%s.jsonl" % s)))} for x, s in (("Rhino", "rhino"), ("OCCT", "occt"))}; C = {x: collections.Counter() for x in K}
    for k, r in T.items():
        r["v"] = {x: "none" if r["d"][x] is None else "right" if r["backed"][x] else verdict(J[k] if x == "ek" else seen[x].get(name(k))) for x in K}
        for x in K: C[x][r["v"][x]] += 1
    n = len(T); some = sum(any(r["v"][x] == "right" for x in K) for r in T.values()); print("%d tasks (%s left out). At least one kernel is right in %d.\n" % (n, dict(out), some))
    print("| | right | other | wrong | untold | no answer | right alone |\n|---|---|---|---|---|---|---|")
    for x in K: c = C[x]; print("| %s | %d | %d | %d | %d | %d | %d |" % (x, c["right"], c["other"], c["wrong"], c["untold"], c["none"], sum(r["v"][x] == "right" and all(r["v"][y] != "right" for y in K if y != x) for r in T.values())))
    for w, sel in (("all", lambda r: True), ("without free-form faces", lambda r: not r["free"]), ("with free-form faces", lambda r: r["free"])):
        q = [r for r in T.values() if sel(r)]; both = [r for r in q if all(r["v"][x] == "right" for x in K)]; print("\n%s: %d tasks, right: %s; all three right: %d" % (w, len(q), ", ".join("%s %d" % (x, sum(r["v"][x] == "right" for r in q)) for x in K), len(both)))
        for x in K:
            l = sorted(r["ms"][x] for r in both)
            if l: print("  %-5s ms: median %.2f, 90 %% %.1f, 99 %% %.0f, most %.0f; sum %.1f s" % (x, l[len(l) // 2], l[len(l) * 9 // 10], l[len(l) * 99 // 100], l[-1], sum(l) / 1e3))
        for x in K[1:]:
            l = sorted(r["ms"][x] / r["ms"]["ek"] for r in both)
            if l: print("  %s / ek: median %.1f; ek slower in %.1f %%" % (x, l[len(l) // 2], 100 * sum(v < 1 for v in l) / len(l)))
    if a.out:
        with open(a.out, "w", newline="\n") as f:
            for k, r in T.items(): f.write(json.dumps(dict(id=list(k), va=float("%.8g" % r["va"]), free=int(bool(r["free"])), change={x: None if r["d"][x] is None else float("%.6g" % r["d"][x]) for x in K}, verdict=r["v"], ms={x: round(r["ms"][x], 3) for x in K})) + "\n")
    if a.list:
        for k, r in T.items():
            if r["v"]["ek"] != "right" and any(r["v"][x] == "right" for x in K[1:]): print("LIST", name(k), "".join(x[0] for x in K[1:] if r["v"][x] == "right"), F[k].get("kind", ""), F[k].get("why", ""), sep="\t")

if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("do", choices=["judge", "table"]); p.add_argument("folder"); p.add_argument("time"); p.add_argument("judged"); p.add_argument("--out"); p.add_argument("--exe", default="build/fjs.exe"); p.add_argument("--jobs", type=int, default=16); p.add_argument("--list", action="store_true", help="the tasks another kernel gets right and ours does not"); a = p.parse_args(); globals()[a.do](a)
