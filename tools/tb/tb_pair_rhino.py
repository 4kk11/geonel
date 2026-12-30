#!/usr/bin/env python3
"""tb_pair_rhino.py — the Booleans of two solids of one file (tools/tb/tb_bool_step.cpp `pair`), judged by Rhino 8.

  python tools/tb/tb_pair_rhino.py select <old.jsonl> <new.jsonl> <list.jsonl> [--tag r21]
        the operations that <new> solved and <old> did not (records of tools/tb/tb_bool_corpus.py --mode pairs / replay).
  python tools/tb/tb_pair_rhino.py controls <old.jsonl> <list.jsonl> [--n 30] [--tag control] [--not <list.jsonl> ...]
        operations that <old> solved already: pairs whose intersection is not empty first, then others, whole pairs.
  python tools/tb/tb_pair_rhino.py all <records.jsonl> <list.jsonl> [--tag all]
        every operation that <records> solved.
  python tools/tb/tb_pair_rhino.py write <list.jsonl> [more lists] [-j 3] [--timeout 400]
        build/tb_pair_out.exe for every operation of the lists: the two solids and the result as STEP files under
        build/pairrhino/files/, one line per operation in build/pairrhino/written.jsonl (an operation recorded there is
        not run again). The volume of the result is held against the volume of the record it was selected from.
  python tools/tb/tb_pair_rhino.py job <rhino_out.json> <list.jsonl> [more lists] [--only 00000043,...] [--slice 0:25] [--resume]
        build/pairrhino/job_<name>.json and a copy of tools/rhino/rhino_pairbool.py with its path filled in; prints the path.
        Then, with Rhino 8 running and its script server started:  RhinoCode.exe script <that path>
        (the call returns at once; Rhino writes <rhino_out.json> pair by pair and sets "done": true at the end).
        --slice i:j: only the pairs i..j-1 of the sorted pairs of the lists (a shared Rhino: 20 to 30 pairs a job).
  python tools/tb/tb_pair_rhino.py compare <rhino_out.json> [more] [--md] [--records <out.jsonl>]
        one line per operation: the kernel's volume; (a) the kernel's STEP file in Rhino - as many valid closed solids
        as written, and the volume in the three classes of tools/tb/tb_out_rhino.py compare (same / within the width that
        Rhino's edge tolerances explain / beyond); (b) Rhino's own Boolean of the two solids - how many Breps, their
        volume, against the kernel's; (c) points: in the kernel's result exactly when a and b say so (Rhino's
        IsPointInside on the three files; no Boolean of Rhino). --records: one line per operation with the three
        answers and a verdict (confirmed / DIFFER / not judged), no path of this machine: the file that
        tools/corpus/realcorpus_run.py merge reads as samples/realcorpus_v1_records/tb_pairs_rhino.jsonl.

The corpus is ../corpus-data (--data). Rhino judges: nothing of the kernel reads the files back. Files are only text.
"""
import argparse, json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "build", "pairrhino"); FILES = os.path.join(OUT, "files"); WRITTEN = os.path.join(OUT, "written.jsonl")
EXE = os.path.join(ROOT, "build", "tb_pair_out.exe")


def key(r): return (r["file"], r["k"], r["k2"], r["op"])
def fid(path): return re.sub(r"[^A-Za-z0-9]", "_", path.replace("\\", "/").split("/")[-2])
def pid(r): return "%s_%d_%d" % (fid(r["file"]), r["k"], r["k2"])
def load(path): return [json.loads(l) for l in open(path, encoding="utf-8") if l.strip()]


def slim(r, tag):
    return {"file": r["file"], "k": r["k"], "k2": r["k2"], "op": r["op"], "tag": tag, "recorded": {"volume": r["result"]["volume"], "faces": r["result"]["faces"], "volume_a": r["solid"]["volume"], "volume_b": r["solid2"]["volume"], "contact": r.get("contact"), "seconds": r.get("seconds")}}


def select(a):
    old = {key(r): r for r in load(a.path)}; new = load(a.more[0]); n = 0
    with open(a.more[1], "w", encoding="utf-8", newline="\n") as f:
        for r in new:
            if "k2" in r and r["status"] == "solved" and old.get(key(r), {}).get("status") != "solved": f.write(json.dumps(slim(r, a.tag or "new")) + "\n"); n += 1
    print("%d operations solved in %s and not in %s -> %s" % (n, a.more[0], a.path, a.more[1]))


def every(a):
    n = 0
    with open(a.more[0], "w", encoding="utf-8", newline="\n") as f:
        for r in load(a.path):
            if "k2" in r and r["status"] == "solved": f.write(json.dumps(slim(r, a.tag or "all")) + "\n"); n += 1
    print("%d solved operations of %s -> %s" % (n, a.path, a.more[0]))


def controls(a):
    recs = [r for r in load(a.path) if "k2" in r and r["status"] == "solved"]; skip = set()
    for p in a.exclude or []: skip |= {(r["file"], r["k"], r["k2"]) for r in load(p)}
    pairs = {}
    for r in recs: pairs.setdefault((r["file"], r["k"], r["k2"]), {})[r["op"]] = r
    pairs = {k: v for k, v in pairs.items() if k not in skip}
    # (pairs with a common part first; among them and among the rest, the quick ones first - Rhino is to do the same)
    order = sorted(pairs, key=lambda k: (not (1 in pairs[k] and pairs[k][1]["result"]["faces"] > 0), max(o.get("seconds", 0) for o in pairs[k].values()), k))
    n = 0; np = 0; nonempty = 0
    with open(a.more[0], "w", encoding="utf-8", newline="\n") as f:
        for k in order:
            if n >= a.n: break
            np += 1; nonempty += 1 in pairs[k] and pairs[k][1]["result"]["faces"] > 0
            for op in sorted(pairs[k]): f.write(json.dumps(slim(pairs[k][op], a.tag or "control")) + "\n"); n += 1
    print("%d operations of %d pairs (%d with a common part) -> %s" % (n, np, nonempty, a.more[0]))


def lists(paths):
    seen = set(); out = []
    for p in paths:
        for r in load(p):
            if key(r) not in seen: seen.add(key(r)); out.append(r)
    return out


def write(a):
    os.makedirs(FILES, exist_ok=True); done = set()
    if os.path.exists(WRITTEN): done = {key(r) for r in load(WRITTEN)}
    todo = [r for r in lists([a.path] + a.more) if key(r) not in done]
    print("operations to run: %d (%d done before)" % (len(todo), len(done)), flush=True)

    def one(r):
        prefix = os.path.join(FILES, "%s_op%d" % (pid(r), r["op"])); rec = dict(r); rec["prefix"] = prefix
        try:
            p = subprocess.run([EXE, os.path.join(a.data, r["file"]), str(r["k"]), str(r["k2"]), str(r["op"]), prefix], capture_output=True, timeout=a.timeout)
            text = p.stdout.decode("utf-8", "replace").strip()
            try: rec["out"] = json.loads(text)
            except ValueError: rec["out"] = {"status": "crash", "returncode": p.returncode, "partial": text[:400]}
        except subprocess.TimeoutExpired: rec["out"] = {"status": "timeout"}
        return rec

    with open(WRITTEN, "a", encoding="utf-8", newline="\n") as f, ThreadPoolExecutor(a.jobs) as ex:
        for rec in ex.map(one, todo):
            f.write(json.dumps(rec) + "\n"); f.flush(); o = rec["out"]; res = o.get("result", {}); v0 = rec["recorded"]["volume"]
            same = o.get("status") == "solved" and abs(res.get("volume", 1e300) - v0) <= 1e-12 * max(abs(v0), rec["recorded"]["volume_a"])
            print("  %s op %d: %s%s%s" % (pid(rec), rec["op"], o.get("status"), "" if same else " -- NOT the volume of the record: %r against %r" % (res.get("volume"), v0),
                                          "" if res.get("faces") == 0 or res.get("write") == "written" else " -- result not written: %s %s" % (res.get("write"), res.get("why", "")[:200])), flush=True)
    print("done")


def job(a):
    want = {key(r) for r in lists(a.more)}; wr = {key(r): r for r in load(WRITTEN)}; pairs = {}
    only = set(a.only.split(",")) if a.only else None
    for k in sorted(want):
        r = wr.get(k)
        if r is None or r["out"].get("status") != "solved": print("  not written (left out): %s" % (k,)); continue
        if only and not any(s in pid(r) for s in only): continue
        o = r["out"]; p = pairs.setdefault(pid(r), {"id": pid(r), "ops": {}})
        if "a" not in p and o["a"].get("write") == "written" and o["b"].get("write") == "written": p["a"] = os.path.abspath(o["a"]["path"]); p["b"] = os.path.abspath(o["b"]["path"])
        res = o["result"]; p["ops"][str(r["op"])] = "" if res["faces"] == 0 else (os.path.abspath(res["path"]) if res.get("write") == "written" else None)
    ps = [p for p in pairs.values() if "a" in p]
    if a.slice: i, j = a.slice.split(":"); print("pairs %s of %d" % (a.slice, len(ps))); ps = ps[int(i or 0):int(j) if j else None]
    for p in pairs.values():
        if "a" not in p: print("  the two solids were not written (left out): %s" % p["id"])
    name = os.path.splitext(os.path.basename(a.path))[0]; jp = os.path.join(OUT, "job_%s.json" % name); run = os.path.join(OUT, "run_%s.py" % name)
    jb = {"pairs": ps, "out": os.path.abspath(a.path), "resume": bool(a.resume), "n_random": a.n_random, "per_face": a.per_face}
    if a.no_boolean: jb["no_boolean"] = True
    json.dump(jb, open(jp, "w", encoding="utf-8"), indent=1)
    open(run, "w", encoding="utf-8", newline="\n").write(open(os.path.join(HERE, "..", "rhino", "rhino_pairbool.py"), encoding="utf-8").read().replace("@JOB@", jp))
    print("%d pairs, %d operations -> %s" % (len(ps), sum(len(p["ops"]) for p in ps), jp)); print(run)


def judge_file(objs_rec, w, eps=1e-6):
    """(a): the kernel's file in Rhino. -> (class, text, Rhino's volume in units of the file)"""
    objs = objs_rec.get("objects", []); breps = [o for o in objs if "solid" in o]; ns = w["written"]["solids"]
    u = unit_mm(objs_rec, w)
    if len(objs) == 1 and objs[0].get("shells") and ns == 1:  # one solid with voids, read by Rhino as a block of its shells: the largest minus the others
        sh = objs[0]["shells"]
        if not (objs_rec.get("import_ok") and all(o.get("valid") and o.get("solid") and o.get("naked") == 0 and o.get("nonmanifold") == 0 and o.get("volume") is not None for o in sh)):
            return "NOT", "a block whose shells are not all valid closed Breps: %s" % json.dumps(sh)[:300], None
        vs = sorted((abs(o["volume"]) for o in sh), reverse=True); v = (vs[0] - sum(vs[1:])) / u ** 3
        err = sum(o.get("volume_err") or 0 for o in sh) / u ** 3; area = sum(o.get("area") or 0 for o in sh) / u ** 2; etol = max(o.get("max_edge_tol") or 0 for o in sh) / u
        d = abs(v - w["volume"]); rel = d / abs(w["volume"]); txt = "a block of %d shells (outer - voids), orientations %s, %d faces, rel %.1e" % (len(sh), [o.get("orientation") for o in sh], sum(o["faces"] for o in sh), rel)
        if d <= eps * abs(w["volume"]) + err + 2 * (w.get("volume_spread") or 0): return "same", txt, v
        if d <= etol * area + err + 1e-9 * abs(w["volume"]): return "within", txt, v
        return "BEYOND", txt, v
    ok = objs_rec.get("import_ok") and len(breps) == len(objs) and len(breps) == ns and all(o.get("valid") and o.get("solid") and o.get("naked") == 0 and o.get("nonmanifold") == 0 and o.get("orientation") == "Outward" and o.get("volume") is not None for o in breps)
    if not ok: return "NOT", "not %d valid closed solid(s): %s" % (ns, json.dumps([{k: o.get(k) for k in ("geom", "valid", "solid", "naked", "nonmanifold", "orientation", "faces")} for o in objs])[:300]), None
    v = sum(o["volume"] for o in breps) / u ** 3; err = sum(o.get("volume_err") or 0 for o in breps) / u ** 3; area = sum(o.get("area") or 0 for o in breps) / u ** 2; etol = max(o.get("max_edge_tol") or 0 for o in breps) / u
    d = abs(v - w["volume"]); rel = d / abs(w["volume"])
    if d <= eps * abs(w["volume"]) + err + 2 * (w.get("volume_spread") or 0): return "same", "%d solid(s), %d faces, rel %.1e" % (ns, sum(o["faces"] for o in breps), rel), v
    if d <= etol * area + err + 1e-9 * abs(w["volume"]): return "within", "%d solid(s), rel %.1e, %.2g of the width of Rhino's edge tolerances" % (ns, rel, d / (etol * area + err + 1e-9 * abs(w["volume"]))), v
    return "BEYOND", "%d solid(s), Rhino %.12g, rel %.2e (width, relative: %.2e)" % (ns, v, rel, (etol * area + err) / abs(w["volume"])), v


def unit_mm(rec, w):  # Rhino's units per unit of the file
    per = {"Millimeters": 1e-3, "Meters": 1.0, "Centimeters": 1e-2, "Inches": 0.0254, "Feet": 0.3048}[rec.get("units", "Millimeters")]
    return w["written"]["unit_metres"] / per


def verdict(row):
    """DIFFER: one of (a), (b), (c) contradicts the kernel's result. confirmed: none does and at least one gave an answer
    (the file is as many valid closed solids of the same volume; Rhino's Boolean is the same; the points agree).
    not judged: Rhino gave no answer in any of the three."""
    a, b, c = row["a"][0], row["b"][0], row["c"][0]
    if a in ("NOT", "BEYOND") or b in ("DIFFER", "Rhino: nothing") or c == "DIFFER": return "DIFFER"
    if a in ("same", "within") or b in ("same", "within tol x area") or c == "agree": return "confirmed"
    return "not judged"


def compare(a):
    wr = {}
    for r in load(WRITTEN): wr[(pid(r), r["op"])] = r
    rows = []; names = {0: "union", 1: "intersection", 2: "difference"}
    for path in [a.path] + a.more:
        d = json.load(open(path, encoding="utf-8"))
        if not d.get("done"): print("(%s: Rhino has not finished: %d pairs so far)" % (path, len(d["pairs"])))
        for P in d["pairs"]:
            if "error" in P: print("  pair %s: error in Rhino: %s" % (P["id"], P["error"]))
            for opn, O in sorted(P["ops"].items()):
                r = wr.get((P["id"], int(opn)))
                if r is None: continue  # (an operation the kernel has no result for: Rhino's Boolean was run, nothing to hold it against)
                o = r["out"]; kv = o["result"]["volume"]; row = {"id": P["id"], "op": names[int(opn)], "tag": r.get("tag", ""), "kernel": kv, "kfaces": o["result"]["faces"]}
                wa = o["a"]; u = unit_mm(P["a"], wa) if "written" in wa else 1000.0; tol = (P.get("tol") or 0) / u
                # (a)
                if O.get("kernel", {}).get("empty"): row["a"] = ("empty", "the kernel's result is empty: no file"); va_r = 0.0
                elif "kernel" in O: c, t, va_r = judge_file(O["kernel"], o["result"]); row["a"] = (c, t)
                else: row["a"] = ("NOT", "result not written: %s" % o["result"].get("why", "")[:200])
                # (b)
                rb = O.get("rhino")
                if rb is None: row["b"] = ("-", "Rhino's Boolean was not run (an operand is not a valid closed solid in Rhino)")
                elif "error" in rb: row["b"] = ("Rhino failed", rb["error"][:100])
                elif rb["returned"] == "None": row["b"] = ("Rhino: None, the kernel: empty" if kv == 0 else "Rhino failed", "returned None (%.1f s): Rhino does not tell a failure from nothing in common" % rb["seconds"])
                else:
                    bs = rb["breps"]; n = len(bs); closed = all(b.get("solid") and b.get("valid") for b in bs)
                    v = sum(b.get("volume") or 0 for b in bs) / u ** 3; area = sum(b.get("area") or 0 for b in bs) / u ** 2; err = sum(b.get("volume_err") or 0 for b in bs) / u ** 3
                    row["rv"] = v; row["rn"] = n; row["rfaces"] = sum(b["faces"] for b in bs)
                    if n == 0 and kv == 0: row["b"] = ("same", "0 Breps (nothing in common)")
                    # (Rhino's difference of two solids that it finds no intersection of is an empty list - "nothing done" -, not a copy of a)
                    elif n == 0 and opn == "2" and abs(kv - o["a"]["volume"]) <= 1e-9 * o["a"]["volume"]: row["b"] = ("Rhino: no intersection, the kernel: a", "an empty list (Rhino found no intersection of the two); the kernel's result has the volume of a within %.1e" % (abs(kv - o["a"]["volume"]) / o["a"]["volume"]))
                    # (the same for the intersection when one solid lies in the other without touching it: no curve of two faces, an empty list.
                    #  Seen: 00000232 solids 0 and 7, at every tolerance from 1e-5 to 1e-2 and in either order)
                    elif n == 0 and opn == "1" and min(abs(kv - o[s]["volume"]) / o[s]["volume"] for s in ("a", "b")) <= 1e-9: row["b"] = ("Rhino: no intersection, the kernel: the solid inside the other", "an empty list (Rhino found no intersection of the two); the kernel's result has the volume of %s" % ("a" if abs(kv - o["a"]["volume"]) <= 1e-9 * o["a"]["volume"] else "b"))
                    elif n == 0: row["b"] = ("Rhino: nothing", "an empty list; the kernel has a result")
                    elif not closed: row["b"] = ("Rhino: open", "%d Brep(s), not all valid closed solids" % n)
                    elif kv == 0: row["b"] = ("DIFFER", "Rhino %d Brep(s) of volume %.6g; the kernel: empty" % (n, v))
                    else:
                        dd = abs(v - kv); scale = max(abs(kv), 1e-300)
                        # (Rhino's Boolean works within the document's tolerance: a result whose faces are moved by tol changes by tol x area)
                        if dd <= 1e-6 * scale + err: row["b"] = ("same", "%d Brep(s), %d faces, rel %.1e" % (n, row["rfaces"], dd / scale))
                        elif dd <= tol * area + err: row["b"] = ("within tol x area", "%d Brep(s), %d faces, rel %.1e (tol x area, relative: %.1e)" % (n, row["rfaces"], dd / scale, tol * area / scale))
                        else: row["b"] = ("DIFFER", "%d Brep(s), %d faces, Rhino %.12g, rel %.2e (tol x area, relative: %.1e)" % (n, row["rfaces"], v, dd / scale, tol * area / scale))
                # (c)
                pc = O.get("points")
                if pc is None: row["c"] = ("-", "")
                elif "error" in pc: row["c"] = ("error", pc["error"][:100])
                else:
                    cn = pc["counts"]; ag = sum(v for k, v in cn.items() if k.endswith("agree")); df = sum(v for k, v in cn.items() if k.endswith("DIFFER")); un = sum(v for k, v in cn.items() if k.endswith("unclear"))
                    row["c"] = ("agree" if df == 0 else "DIFFER", "%d agree, %d differ, %d unclear; in the result %d" % (ag, df, un, pc["in_result"])); row["points"] = pc
                row["rec"] = r; row["verdict"] = verdict(row); rows.append(row)
    if a.records:  # one line per operation without a path of this machine (tools/corpus/realcorpus_run.py merge reads it)
        names_of = {"union": 0, "intersection": 1, "difference": 2}
        with open(a.records, "w", encoding="utf-8", newline="\n") as f:
            for r in sorted(rows, key=lambda r: (r["rec"]["file"], r["rec"]["k"], r["rec"]["k2"], names_of[r["op"]])):
                p = r["rec"]["file"].replace("\\", "/").split("/"); cn = (r.get("points") or {}).get("counts", {})
                o = {"file": p[0] + "/" + os.path.splitext(p[-1])[0], "k": r["rec"]["k"], "k2": r["rec"]["k2"], "op": r["op"], "verdict": r["verdict"], "volume": r["kernel"], "faces": r["kfaces"], "a": list(r["a"]), "b": list(r["b"]), "c": list(r["c"])}
                if "rn" in r: o["rhino_breps"] = r["rn"]; o["rhino_volume"] = r["rv"]; o["rhino_faces"] = r["rfaces"]
                for nm in ("agree", "DIFFER", "unclear"): o["points_" + nm.lower()] = sum(v for k, v in cn.items() if k.endswith(nm))
                f.write(json.dumps(o) + "\n")
        print("%d operations -> %s" % (len(rows), a.records))
    if a.md:
        print("| pair | op | tag | kernel volume | (a) kernel's file in Rhino | (b) Rhino's Boolean: Breps, volume | (b) | (c) points |"); print("|---|---|---|---|---|---|---|---|")
        for r in rows: print("| %s | %s | %s | %.10g | %s: %s | %s | %s: %s | %s: %s |" % (r["id"], r["op"], r["tag"], r["kernel"], r["a"][0], r["a"][1], "%d, %.10g" % (r["rn"], r["rv"]) if "rn" in r else "-", r["b"][0], r["b"][1], r["c"][0], r["c"][1]))
    else:
        for r in rows:
            print("%s %-12s [%s] kernel %.12g (%d faces)" % (r["id"], r["op"], r["tag"], r["kernel"], r["kfaces"]))
            print("     (a) %s: %s" % r["a"]); print("     (b) %s: %s" % r["b"]); print("     (c) %s: %s" % r["c"])
            for x in (r.get("points") or {}).get("differ", [])[:4]: print("         differ: %s" % json.dumps(x))
    import collections
    print("verdict: %s" % ", ".join("%s: %d" % kv for kv in sorted(collections.Counter(r["verdict"] for r in rows).items())))
    for col, nm in (("a", "(a) the kernel's file in Rhino"), ("b", "(b) Rhino's own Boolean"), ("c", "(c) points")):
        by = collections.Counter((r["tag"], r[col][0]) for r in rows); print("%s: %s" % (nm, ", ".join("%s / %s: %d" % (k[0], k[1], v) for k, v in sorted(by.items()))))
    print("operations: %d" % len(rows))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("step", choices=["select", "controls", "all", "write", "job", "compare"]); ap.add_argument("path"); ap.add_argument("more", nargs="*")
    ap.add_argument("--tag", default=""); ap.add_argument("--n", type=int, default=30); ap.add_argument("--not", dest="exclude", action="append")
    ap.add_argument("--data", default=os.path.join(os.path.dirname(ROOT), "corpus-data")); ap.add_argument("-j", "--jobs", type=int, default=3); ap.add_argument("--timeout", type=int, default=400)
    ap.add_argument("--only", default=""); ap.add_argument("--slice", default=""); ap.add_argument("--records", default=""); ap.add_argument("--resume", action="store_true"); ap.add_argument("--no-boolean", action="store_true")
    ap.add_argument("--n-random", type=int, default=2000); ap.add_argument("--per-face", type=int, default=6); ap.add_argument("--md", action="store_true")
    a = ap.parse_args(); {"select": select, "controls": controls, "all": every, "write": write, "job": job, "compare": compare}[a.step](a)
