#!/usr/bin/env python3
"""tb_out_rhino.py — the STEP files written from B-reps of trimmed faces (tb_step_out.hpp), opened in Rhino.

  python tools/tb/tb_out_rhino.py write [-j 3] [--timeout 300]
        every solid that the last measurement read as a B-rep of trimmed faces (build/realcorpus/kernel.jsonl: step
        "tbread", status "read"), its three cuts and its three Booleans with the box: written by build/tb_out_step
        (trip ... <prefix>) and KEPT as build/realcorpus/tb_out_files/<id>_k<k>_<what>_<name>.step.
        Appends to build/realcorpus/tb_out_written.jsonl (a step recorded there is not run again).
  python tools/tb/tb_out_rhino.py job <out.json> [more .step files or folders]
        writes build/realcorpus/tb_out_rhino_job.json: the list of files for tools/rhino/rhino_tbout.py, which runs inside
        Rhino (rhinocode script tools/rhino/rhino_tbout.py with RHINO_TBOUT_JOB unset reads that default path).
  python tools/tb/tb_out_rhino.py compare <rhino_out.json>
        each file: is it one valid closed solid in Rhino, the number of faces, and Rhino's volume against the kernel's
        volume of the solid that was written. Three classes: the same (within --eps of the volume + Rhino's own
        estimate of its error), within the width that Rhino's reading explains (see compare()), beyond it.
  python tools/tb/tb_out_rhino.py naked <out.json> <file.step ...>     (then: RhinoCode.exe script <the path it prints>)
        where the Brep Rhino makes of a file is open: tools/rhino/rhino_tbout_naked.py.
  python tools/tb/tb_out_rhino.py edges <out.json> <file.step ...>
        the edges with the largest tolerance in Rhino, and how far Rhino's own trims are from them: tools/rhino/rhino_tbout_edges.py.
  python tools/tb/tb_out_rhino.py faces <out.json> <file.step ...>
        every face of every Brep that Rhino makes of a file - also of the Breps inside a block (a file that Rhino splits
        into several objects arrives as one) -: its surface with its numbers, its loops, its area, the box of its trims in
        the parameters of the surface; the naked edges; for a closed Brep without a volume, the volume of its mesh:
        tools/rhino/rhino_tbout_faces.py. (naked takes only Breps that are objects of the document, not those inside a block.)

The unit of length: the tool writes every file in the unit of the file its solid was read from (2026-12-09; before, all
said millimetres and --metre made copies that said metres). compare takes the unit from the record of what was
written ("unit_metres"); Rhino's document is in millimetres.

Rhino judges here: nothing of the kernel reads the file back. The files are only text; nothing of them is run.
"""
import argparse, glob, json, os, re, statistics, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb_out_corpus as T

FILES = os.path.join(T.OUT, "tb_out_files")
WRITTEN = os.path.join(T.OUT, "tb_out_written.jsonl")
JOB = os.path.join(T.OUT, "tb_out_rhino_job.json")
WHATS = ["solid", "cut0", "cut1", "cut2", "bool0", "bool1", "bool2"]


def safe(fid): return re.sub(r"[^A-Za-z0-9_.-]", "_", fid)


def write(args):
    os.makedirs(FILES, exist_ok=True)
    man = json.load(open(T.MANIFEST, encoding="utf-8")); ents = {(e.get("id") or e.get("file")): e for e in (man["files"] if isinstance(man, dict) else man)}
    read = [json.loads(l) for l in open(T.KERNEL, encoding="utf-8")]
    read = [r for r in read if r["step"] == "tbread" and r["status"] == "read"]
    done = set()
    if os.path.exists(WRITTEN):
        for l in open(WRITTEN, encoding="utf-8"):
            r = json.loads(l); done.add((r["file"], r["k"], r["what"]))
    todo = [(r["file"], r["k"], w) for r in read for w in WHATS if (r["file"], r["k"], w) not in done]
    print("solids read as trimmed faces: %d; steps to run: %d" % (len(read), len(todo)), flush=True)
    out = open(WRITTEN, "a", encoding="utf-8", newline="\n")

    def one(key):
        fid, k, what = key; prefix = os.path.join(FILES, "%s_k%d_%s" % (safe(fid), k, what)); rec = {"file": fid, "k": k, "what": what, "prefix": prefix}
        try:
            p = subprocess.run([T.TOOL, "trip", T.local_path(ents[fid]), str(k), what, prefix], capture_output=True, timeout=args.timeout)
            lines = [l for l in p.stdout.decode("utf-8", "replace").splitlines() if l.startswith("{")]
            rec.update(json.loads(lines[-1]) if lines else {"status": "no answer", "code": p.returncode})
        except subprocess.TimeoutExpired: rec["status"] = "timeout"
        except Exception as e: rec["status"] = "error"; rec["why"] = str(e)[:300]
        return rec

    with ThreadPoolExecutor(args.jobs) as ex:
        for i, rec in enumerate(ex.map(one, todo)):
            out.write(json.dumps(rec, ensure_ascii=False) + "\n"); out.flush()
            if (i + 1) % 20 == 0: print("  %d / %d" % (i + 1, len(todo)), flush=True)
    print("done")


def job(args):
    files = []
    for a in args.more or [FILES]:
        files += sorted(glob.glob(os.path.join(a, "*.step"))) if os.path.isdir(a) else [a]
    if args.metre:  # the writer labels every file as millimetres; the corpus files are in metres (the kernel carries no unit of length):
        # Rhino, with its tolerance of 0.001 mm, is given copies that say metres, as the source did
        d = FILES + "_m"; os.makedirs(d, exist_ok=True); copies = []
        for f in files:
            t = open(f, encoding="utf-8").read(); assert t.count("SI_UNIT(.MILLI.,.METRE.)") == 1, f
            c = os.path.join(d, os.path.basename(f)); open(c, "w", encoding="utf-8", newline="\n").write(t.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)")); copies.append(c)
        files = copies
    jb = {"files": [os.path.abspath(f) for f in files], "out": os.path.abspath(args.path)}
    if args.doc_tol: jb["doc_tol"] = args.doc_tol
    json.dump(jb, open(JOB, "w", encoding="utf-8"))
    run = os.path.join(T.OUT, "rhino_tbout_run.py")
    open(run, "w", encoding="utf-8", newline="\n").write(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "rhino", "rhino_tbout.py"), encoding="utf-8").read().replace("@JOB@", JOB))
    print("%d files -> %s" % (len(files), JOB))
    print("now, with Rhino 8 running and its script server started (command StartScriptServer): rhinocode script %s" % run)


def probe(args):  # naked / edges: a job for one of the other scripts that run inside Rhino
    tpl = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "rhino", {"naked": "rhino_tbout_naked.py", "edges": "rhino_tbout_edges.py", "faces": "rhino_tbout_faces.py"}[args.step])
    os.makedirs(T.OUT, exist_ok=True); jp = os.path.join(T.OUT, "rhino_tbout_%s_job.json" % args.step); run = os.path.join(T.OUT, "rhino_tbout_%s_run.py" % args.step)
    if os.path.exists(os.path.abspath(args.path)): sys.exit("the output %s exists: a script is sent to Rhino once - take another name, or remove it" % args.path)
    json.dump({"files": [os.path.abspath(f) for f in args.more], "out": os.path.abspath(args.path), "tols": [0.001, 0.01, 0.1, 1.0], "most": 8}, open(jp, "w", encoding="utf-8"))
    open(run, "w", encoding="utf-8", newline="\n").write(open(tpl, encoding="utf-8").read().replace("@JOB@", jp))
    print(run)


def unblock(o):
    """a solid with voids, which Rhino reads as a block of its shells (rhino_tbout.py: "shells"): one entry, the volume
    of the largest shell minus the others. Left as it is when a shell is not a valid closed Brep."""
    sh = o.get("shells")
    if not sh or not all(x.get("valid") and x.get("solid") and x.get("naked") == 0 and x.get("nonmanifold") == 0 and x.get("volume") is not None for x in sh): return o
    vs = sorted((abs(x["volume"]) for x in sh), reverse=True)
    return {"geom": "block of %d shells" % len(sh), "valid": True, "solid": True, "naked": 0, "nonmanifold": 0, "orientation": "Outward", "volume": vs[0] - sum(vs[1:]),
            "volume_err": sum(x.get("volume_err") or 0 for x in sh), "area": sum(x.get("area") or 0 for x in sh) if all(x.get("area") is not None for x in sh) else None,
            "max_edge_tol": max(x.get("max_edge_tol") or 0 for x in sh), "faces": sum(x.get("faces") or 0 for x in sh), "block": True}


def said(o):
    """what Rhino made of one object, for the line of a file that is not read as written. A block that is not a solid with voids (unblock):
    its Breps - an open shell and whole tori, a solid and an untrimmed plane: Rhino could not trim a face and gave its whole surface."""
    if o.get("shells") is not None: return {"geom": "block", "shells": [{k: x.get(k) for k in ("valid", "solid", "naked", "faces", "kinds")} for x in o["shells"]]}
    return {k: o.get(k) for k in ("geom", "valid", "solid", "naked", "nonmanifold", "orientation", "faces")}


def compare(args):
    rh = {os.path.basename(r["file"]): r for r in json.load(open(args.path, encoding="utf-8"))["results"]}
    want = {}
    if os.path.exists(WRITTEN):
        for l in open(WRITTEN, encoding="utf-8"):
            r = json.loads(l)
            for x in r.get("results", []):
                if "volume" in x: want[os.path.basename(r["prefix"]) + "_" + x["name"] + ".step"] = x
    # The width that Rhino's reading explains: Rhino trims every face with curves of its own in the parameters of the
    # surface, fitted to the edge of the file within a tolerance, and its volume is that of the faces so trimmed. A
    # face whose border is moved by t changes the volume by at most t x its area. t: the largest BrepEdge.Tolerance
    # that Rhino itself records for the solid (measured 2026-12-09 on two parts: the trims of faces on spheres and
    # cylinders stand 2.5e-4 to 4.6e-4 mm off edges that lie on both surfaces within 3e-13 mm - and these are the
    # edges that carry that tolerance), and --tol (in mm, default 0: Rhino's document tolerance is NOT in the width -
    # importing into a document of tolerance 1e-6 mm gave the same volumes to every digit).
    #   width = (largest edge tolerance + --tol) x Rhino's area + --errs x Rhino's own error estimate + --rel x volume
    n = 0; good = 0; within = []; bad = []; rels = []; faces_same = 0; several = 0; by_back = {}; parts = []; novol = []
    for name, r in sorted(rh.items()):
        n += 1; objs = [unblock(o) for o in r.get("objects", [])]; breps = [o for o in objs if "solid" in o]; w = want.get(name)
        if w is None: bad.append((name, "no record of what was written")); continue
        ns = w.get("written", {}).get("solids", 1)
        ok = r.get("import_ok") and len(breps) == len(objs) and len(breps) == ns and all(o.get("valid") and o.get("solid") and o.get("naked") == 0 and o.get("nonmanifold") == 0 and o.get("orientation") == "Outward" for o in breps)
        back = w.get("status", "?")
        if ok and any(o.get("volume") is None for o in breps):
            # Valid closed solids, as many as written - but Rhino's VolumeMassProperties gives nothing for them (2026-12-11: seven files of
            # 00000169, 00000271 and 00000472, cones of 75 degrees cut by the flats of a nut; Rhino gives nothing for the same solids of the
            # files that 00000169 and 00000472 were read FROM either). Not a file that is read wrongly: a class of its own. What is left to
            # compare is weak: the volume of Rhino's render mesh (rhino_tbout.py records it), within --mesh-eps.
            u3 = (args.scale if args.scale else 1000.0 * w.get("written", {}).get("unit_metres", 1e-3)) ** 3
            if all(o.get("volume") is not None or (o.get("mesh_volume") is not None and o.get("mesh_closed")) for o in breps):
                v = sum(o["volume"] if o.get("volume") is not None else abs(o["mesh_volume"]) for o in breps) / u3; rel = abs(v - w["volume"]) / abs(w["volume"])
                novol.append((name, "Rhino's mesh volume %r, kernel %r, rel %.3g%s" % (v, w["volume"], rel, "" if rel <= args.mesh_eps else " - BEYOND --mesh-eps")))
            else: novol.append((name, "no mesh volume recorded (rhino_tbout.py before 2026-12-11)"))
            by_back[(back, "no volume")] = by_back.get((back, "no volume"), 0) + 1; continue
        if not ok: bad.append((name, "not %d valid closed solid(s): " % ns + json.dumps([said(o) for o in objs])[:600] + r.get("error", "") + " [kernel's own reading back: %s]" % back)); by_back[(back, "not")] = by_back.get((back, "not"), 0) + 1; continue
        u = args.scale if args.scale else 1000.0 * w.get("written", {}).get("unit_metres", 1e-3); u3 = u ** 3  # (Rhino's millimetres per unit of the file)
        v = sum(o["volume"] for o in breps) / u3; err = sum(o.get("volume_err") or 0 for o in breps) / u3; rel = abs(v - w["volume"]) / abs(w["volume"])
        area = sum(o.get("area") or 0 for o in breps) / u ** 2; etol = max(o.get("max_edge_tol") or 0 for o in breps) / u
        width = (etol + args.tol / u) * area + args.errs * err + args.rel * abs(w["volume"]); several += ns > 1; faces_same += sum(o.get("faces") for o in breps) == w.get("faces")
        # Rhino's volume is an integral with its own estimate of the error; a file is the same when the difference is within that estimate plus eps
        # (... and twice the spread of the kernel's own three volumes - the fluxes along x, y and z -, as tools/tb/tb_out_step.cpp allows its own reading back: a sliver's volume is known no better)
        if abs(v - w["volume"]) <= args.eps * abs(w["volume"]) + args.errs * err + 2 * (w.get("volume_spread") or 0): good += 1; rels.append(rel); by_back[(back, "agree")] = by_back.get((back, "agree"), 0) + 1; continue
        if abs(v - w["volume"]) <= width and all(o.get("area") is not None for o in breps):
            within.append((rel, name, abs(v - w["volume"]) / width, etol)); parts.append(abs(v - w["volume"]) / width); by_back[(back, "within")] = by_back.get((back, "within"), 0) + 1; continue
        bad.append((name, "volume: Rhino %r, kernel %r, rel %.3g (Rhino's own estimate of its error, relative: %.3g; the width that Rhino's reading explains, relative: %.3g) [kernel's own reading back: %s]" % (v, w["volume"], rel, err / abs(w["volume"]), width / abs(w["volume"]), back))); by_back[(back, "not")] = by_back.get((back, "not"), 0) + 1
    print("files opened in Rhino: %d; valid closed solid(s), as many as written: %d; not: %d" % (n, good + len(within) + len(novol) + sum(1 for b in bad if b[1].startswith("volume")), sum(1 for b in bad if not b[1].startswith("volume"))))
    if novol: print("  valid closed solid(s) for which Rhino's VolumeMassProperties gives nothing (compared only by the volume of Rhino's mesh, within %g): %d" % (args.mesh_eps, len(novol)))
    print("  the kernel's volume within %g of it + %g x Rhino's own error estimate + twice the spread of the kernel's own volume: %d; beyond that but within the width that Rhino's reading explains: %d; beyond the width: %d" % (args.eps, args.errs, good, len(within), sum(1 for b in bad if b[1].startswith("volume"))))
    if rels: print("  the same: relative difference of the volumes: median %.2e, p90 %.2e, max %.2e; files of several solids (all classes): %d; same number of faces (all classes): %d of %d" % (statistics.median(rels), sorted(rels)[int(0.9 * (len(rels) - 1))], max(rels), several, faces_same, good + len(within) + sum(1 for b in bad if b[1].startswith("volume"))))
    if within: print("  within the width: relative difference up to %.2e; part of the width used: median %.3g, max %.3g" % (max(x[0] for x in within), statistics.median(parts), max(parts)))
    for rel, name, part, etol in sorted(within, reverse=True)[:args.show]: print("    within: %s: rel %.3g, %.3g of the width (Rhino's largest edge tolerance: %.3g units of the file)" % (name, rel, part, etol))
    print("  against the kernel's own reading back of the same file: %s" % ", ".join("%s / %s: %d" % (k[0], k[1], v) for k, v in sorted(by_back.items())))
    for name, why in novol: print("  NO VOLUME: %s: %s" % (name, why))
    for name, why in bad: print("  NOT: %s: %s" % (name, why))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("step", choices=["write", "job", "compare", "naked", "edges", "faces"]); ap.add_argument("path", nargs="?"); ap.add_argument("more", nargs="*")
    ap.add_argument("--tol", type=float, default=0.0, help="compare: a tolerance of Rhino's reading in mm, added to its largest edge tolerance in the width"); ap.add_argument("--rel", type=float, default=1e-9, help="compare: the relative part of the width")
    ap.add_argument("--show", type=int, default=10, help="compare: how many of the files within the width are listed")
    ap.add_argument("-j", "--jobs", type=int, default=3); ap.add_argument("--timeout", type=int, default=300); ap.add_argument("--eps", type=float, default=1e-6)
    ap.add_argument("--metre", action="store_true", help="job: give Rhino copies whose unit of length is the metre (the unit of the corpus files)"); ap.add_argument("--scale", type=float, default=0.0, help="compare: Rhino's millimetres per unit of the file (0: from the record of what was written; 1000 for the copies of --metre)")
    ap.add_argument("--doc-tol", type=float, default=0.0, help="job: the absolute tolerance of the headless document each file is imported into (0: Rhino's own, 0.001 mm)")
    ap.add_argument("--errs", type=float, default=1.0, help="compare: how many of Rhino's own error estimates the volumes may differ by")
    ap.add_argument("--mesh-eps", type=float, default=1e-3, help="compare: a solid for which Rhino gives no volume: how far the volume of Rhino's mesh may be from the kernel's (relative; a weak comparison)")
    a = ap.parse_args(); {"write": write, "job": job, "compare": compare, "naked": probe, "edges": probe, "faces": probe}[a.step](a)
