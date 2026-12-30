#!/usr/bin/env python3
"""tb_out_corpus.py — the real-model corpus through the STEP writer of B-reps of trimmed faces (tb_step_out.hpp).

  python tools/tb/tb_out_corpus.py run [-j 3] [--timeout 300] [--only <text>]
        every solid that the last measurement read as a B-rep of trimmed faces (build/realcorpus/kernel.jsonl:
        step "tbread", status "read"), and every operation on it that was solved there (tbcut: its two parts;
        tbbool: the result with the box): written as a STEP file, read back, and its volume taken from the file's
        surfaces and curves alone (build/tb_out_step trip ...; one process per step, with a time limit).
        Appends to build/realcorpus/tb_out.jsonl; a step that is recorded there is not run again.
  python tools/tb/tb_out_corpus.py summary
        the table of docs/DECISIONS.md.

Nothing of a file is run; the files are only read as text by the kernel's tool. Rhino is not used.
"""
import argparse, collections, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.environ.get("REALCORPUS_DATA", os.path.join(os.path.dirname(ROOT), "corpus-data"))
OUT = os.path.join(ROOT, "build", "realcorpus")
KERNEL = os.path.join(OUT, "kernel.jsonl")
RECORDS = os.path.join(OUT, "tb_out.jsonl")
MANIFEST = os.path.join(ROOT, "samples", "realcorpus_v1_manifest.json")
TOOL = os.path.join(ROOT, "build", "tb_out_step.exe" if os.name == "nt" else "tb_out_step")


def local_path(entry):
    sub = {"abc": os.path.join("abc", "files"), "pmi": os.path.join("caxif", "pmi"), "d2mi": os.path.join("caxif", "d2mi")}[entry["archive"]]
    return os.path.join(DATA, sub, entry["path"])


def steps():
    """(file, k, what) of everything to write: the solids read as trimmed faces and the operations solved on them"""
    read, ops = [], []
    for line in open(KERNEL, encoding="utf-8"):
        r = json.loads(line)
        if r.get("step") == "tbread" and r.get("status") == "read":
            read.append((r["file"], r["k"], "solid"))
        elif r.get("step") == "tbcut" and r.get("status") == "solved":
            ops.append((r["file"], r["k"], "cut%d" % r["arg"]))
        elif r.get("step") == "tbbool" and r.get("status") == "solved":
            ops.append((r["file"], r["k"], "bool%d" % r["arg"]))
    return read + ops


def run_one(path, key, timeout):
    t0 = time.time()
    rec = {"file": key[0], "k": key[1], "what": key[2]}
    try:
        p = subprocess.run([TOOL, "trip", path, str(key[1]), key[2]], capture_output=True, timeout=timeout)
        out = p.stdout.decode("utf-8", "replace")
    except subprocess.TimeoutExpired as e:
        out = (e.stdout or b"").decode("utf-8", "replace")
        stages = [l[2:].strip() for l in out.splitlines() if l.startswith("# ")]
        rec.update({"status": "timeout", "at": stages[-1] if stages else "start", "wall": time.time() - t0})
        return rec
    last = [l for l in out.splitlines() if l.startswith("{")]
    if not last:
        stages = [l[2:].strip() for l in out.splitlines() if l.startswith("# ")]
        rec.update({"status": "crash", "exit": p.returncode, "at": stages[-1] if stages else "start", "wall": time.time() - t0})
        return rec
    try:
        rec.update(json.loads(last[-1]))
    except ValueError:
        rec.update({"status": "bad output", "text": last[-1][:300]})
    rec["wall"] = time.time() - t0
    return rec


def cmd_run(a):
    files = {e["id"]: e for e in json.load(open(MANIFEST, encoding="utf-8"))["files"]}
    done = set()
    if os.path.exists(RECORDS):
        for line in open(RECORDS, encoding="utf-8"):
            r = json.loads(line); done.add((r["file"], r["k"], r["what"]))
    todo = [s for s in steps() if s not in done and (not a.only or a.only in s[0])]
    print("%d steps to run (%d recorded)" % (len(todo), len(done)), flush=True)
    with ThreadPoolExecutor(max_workers=a.j) as ex, open(RECORDS, "a", encoding="utf-8", newline="\n") as f:
        futs = [ex.submit(run_one, local_path(files[s[0]]), s, a.timeout) for s in todo]
        for i, fu in enumerate(futs):
            r = fu.result(); f.write(json.dumps(r) + "\n"); f.flush()
            print("%4d/%d %s %d %s: %s (%.0f s)" % (i + 1, len(todo), r["file"], r["k"], r["what"], r.get("status"), r.get("wall", 0)), flush=True)


def explained(x):
    """is the difference of the referee's volume within what the measured distances of the file can do to it?
    (the largest of the measured distances and of what the referee finds the loops off their surfaces, times the
    square of the size of the solid - an upper bound on its area up to a factor)"""
    ref = x.get("referee", {}); w = x.get("written", {})
    if "volume" not in ref or ref.get("bad"):
        return None
    err = max(w.get("spline_error", 0), w.get("conic_error", 0), w.get("surface_error", 0), w.get("vertex_error", 0), ref.get("off", 0))
    d = abs(ref["volume"] - x["volume"])
    return d <= 1e-9 * abs(x["volume"]) + 6 * err * x.get("size", 0) ** 2


def near(x, rel):
    """a difference of volumes (given as a part of the solid's volume) below 1e-9 of the cube of the solid's size:
    what a reader does that puts the numbers of a file anew within its tolerance (the readers of solids with
    tangent edges do: they move a radius or a point by parts in 1e-9 so that the faces touch exactly) - for a thin
    solid that is more than 1e-9 of its volume"""
    return rel * abs(x["volume"]) <= 1e-9 * x.get("size", 0) ** 3


def cmd_summary(a):
    recs = [json.loads(l) for l in open(RECORDS, encoding="utf-8")]
    kinds = collections.OrderedDict([("solid", "the solids read"), ("cut", "the two parts of a cut"), ("bool0", "solid u box"), ("bool1", "solid n box"), ("bool2", "solid - box")])
    rows = collections.OrderedDict((k, collections.Counter()) for k in kinds)
    why = collections.Counter(); worst = collections.defaultdict(float); curves = collections.Counter(); surfs = collections.Counter(); cuts = collections.Counter(); secs = []
    for r in recs:
        row = rows["cut" if r["what"].startswith("cut") else r["what"]]
        if r.get("status") != "done":
            row["step: " + str(r.get("status"))] += 1
            why["%s at %s: %s" % (r.get("status"), r.get("at", ""), str(r.get("why", ""))[:110])] += 1
            continue
        for x in r["results"]:
            row["solids"] += 1; st = x.get("status")
            if st == "empty":
                row["empty"] += 1; continue
            if st in ("write refused", "write error"):
                row[st] += 1; why["%s: %s" % (st, x.get("why", "")[:130])] += 1; continue
            row["written"] += 1; w = x["written"]; secs.append(x.get("write_seconds", 0))
            for i, n in enumerate(w["curves"]): curves[("LINE", "CIRCLE", "ELLIPSE", "B_SPLINE_CURVE")[i]] += n
            for i, n in enumerate(w["surfaces"]): surfs[("PLANE", "CYLINDRICAL", "SPHERICAL", "CONICAL", "TOROIDAL", "B_SPLINE")[i]] += n
            for key in ("spline_error", "conic_error", "surface_error", "vertex_error"):
                if x.get("size"): worst[key] = max(worst[key], w[key] / x["size"])
            e = explained(x)
            row["referee: no volume (faces it does not cover)" if e is None else "referee: explained" if e else "referee: NOT explained"] += 1
            if e is False: why["referee NOT explained: %s %d %s %s rel %.3g" % (r["file"], r["k"], r["what"], x["name"], x["referee"]["rel"])] += 1
            if e is not None:
                worst["referee_rel"] = max(worst["referee_rel"], x["referee"]["rel"])
                # (the same difference as a part of the cube of the size, apart for the files with B-spline surfaces
                #  or spline edges: there the referee's own sums are the coarser - about 1e-7)
                free = w["surfaces"][5] + w["curves"][3] > 0
                if x.get("size"): worst["referee_of_size3_free" if free else "referee_of_size3_analytic"] = max(worst["referee_of_size3_free" if free else "referee_of_size3_analytic"], abs(x["referee"]["volume"] - x["volume"]) / x["size"] ** 3)
            # (the tool says "same" within 1e-9 of the volume plus the width of the enclosure of the solid's own volume:
            #  for a very small solid that width is the larger - said apart here)
            if st == "same" and x["back"]["rel"] > 1e-9: row["read back: same faces, volume within the width of the solid's own volume (more than 1e-9 of it)"] += 1; worst["back_rel_within_own_width"] = max(worst["back_rel_within_own_width"], x["back"]["rel"])
            elif st == "same": row["read back: same volume and faces"] += 1; worst["back_rel"] = max(worst["back_rel"], x["back"]["rel"])
            elif st == "not read back": row["read back: refused"] += 1; why["not read back: %s" % x["back"].get("why", "")[:130]] += 1
            elif st == "another volume" and near(x, x["back"]["rel"]) and w["faces"] == x["back"]["faces"]:
                row["read back: same faces, volume off by more than 1e-9 of it but less than 1e-9 of size^3"] += 1; worst["back_rel_near"] = max(worst["back_rel_near"], x["back"]["rel"])
            else: row["read back: " + st.upper()] += 1; why["%s: %s %d %s %s rel %.3g faces %s -> %s" % (st, r["file"], r["k"], r["what"], x["name"], x["back"]["rel"], w["faces"], x["back"]["faces"])] += 1
            for c in x.get("cuts", []):
                if c["solid"] == "cut" and c["back"] == "cut": cuts["both cut: same (1e-9 of the volume)" if c["rel"] <= 1e-9 else "both cut: off by less than 1e-9 of size^3" if near(x, c["rel"]) else "both cut: ANOTHER VOLUME"] += 1; worst["cut_rel"] = max(worst["cut_rel"], c["rel"])
                else: cuts["solid %s, read back %s" % (c["solid"], c["back"])] += 1
    for k, row in rows.items():
        print("== %s" % kinds[k])
        for name, n in row.items(): print("   %-48s %d" % (name, n))
    print("== the three cuts of a solid read back against the same cuts of the solid written")
    for name, n in sorted(cuts.items()): print("   %-48s %d" % (name, n))
    print("== written: surfaces", dict(surfs)); print("== written: curves", dict(curves))
    print("== worst, as a part of the size:")
    for k, v in worst.items(): print("   %-28s %.3g" % (k, v))
    if secs: print("== seconds to write: median %.2f, most %.2f" % (sorted(secs)[len(secs) // 2], max(secs)))
    print("== reasons")
    for name, n in why.most_common(): print("   %3d  %s" % (n, name))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run"); r.add_argument("-j", type=int, default=3); r.add_argument("--timeout", type=float, default=300); r.add_argument("--only", default="")
    sub.add_parser("summary")
    a = ap.parse_args()
    {"run": cmd_run, "summary": cmd_summary}[a.cmd](a)
