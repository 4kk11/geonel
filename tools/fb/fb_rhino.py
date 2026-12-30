#!/usr/bin/env python3
"""fb_rhino.py - the STEP files the fast engine wrote (tools/fb/fb_write_step.cpp, fb_tool_step.cpp --keep), opened in Rhino 8.

  fb_rhino.py job <name> <file.step or @list ...>    copies tools/rhino/rhino_tbout.py with the job filled in; prints the script to run
                                            (RhinoCode.exe -r rhinocode_remotepipe_<pid> script <it>)
  fb_rhino.py compare <name> <facts.jsonl>  is each file one valid closed solid, as many faces as written, the same volume
        facts: lines with "path", "volume", "faces", "metres" (the unit), "solids", "voids"
"""
import glob, json, os, statistics, sys
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); B = os.path.join(ROOT, "build", "fast_rhino")


def job(name, files):
    files = [y for x in files for y in (open(x[1:], encoding="utf-8").read().split("\n") if x[0] == "@" else [x]) if y]
    os.makedirs(B, exist_ok=True); fs = [os.path.abspath(x) for f in files for x in (sorted(glob.glob(f)) or [f])]
    j = os.path.join(B, name + "_job.json"); s = os.path.join(B, name + "_run.py"); json.dump({"files": fs, "out": os.path.join(B, name + "_out.json")}, open(j, "w", encoding="utf-8"))
    t = open(os.path.join(ROOT, "tools", "rhino", "rhino_tbout.py"), encoding="utf-8").read().replace("@JOB@", j); open(s, "w", encoding="utf-8", newline="\n").write(t); print(len(fs), "files:", s)


def compare(name, facts):
    F = {os.path.basename(r["path"]): r for r in (json.loads(x) for x in open(facts, encoding="utf-8") if x.strip())}
    O = json.load(open(os.path.join(B, name + "_out.json"), encoding="utf-8")); MM = {"Millimeters": 1e-3, "Meters": 1.0, "Inches": 0.0254, "Centimeters": 1e-2, "Feet": 0.3048}
    n = open_ = facesOff = 0; d = []; bad = []; novol = 0
    for r in O["results"]:
        f = F.get(r["file"])
        if not f: continue
        n += 1; bs = [b for o in r.get("objects", []) for b in (o.get("shells") or [o]) if b.get("geom") == "Brep" or "solid" in b]; want = f.get("solids", 1) + f.get("voids", 0)
        if r.get("error") or len(bs) != want or not all(b.get("solid") and b.get("valid") for b in bs):
            open_ += 1; bad.append((r["file"], "breps %d of %d, naked %s, valid %s %s" % (len(bs), want, [b.get("naked") for b in bs], [b.get("valid") for b in bs], r.get("error", "")))); continue
        fc = sum(b["faces"] for b in bs); facesOff += fc != f["faces"]
        if any("volume" not in b for b in bs): novol += 1; continue
        k = (MM.get(r["units"], 1e-3) / f["metres"]) ** 3; vs = sorted((abs(b["volume"]) for b in bs), reverse=True); v = (sum(vs) if not f.get("voids") else sum(vs[:f.get("solids", 1)]) - sum(vs[f.get("solids", 1):])) * k
        d.append((abs(v - f["volume"]) / abs(f["volume"]), r["file"], fc, f["faces"], f["volume"], v))
    d.sort(reverse=True); print("Rhino %s: %d files, one closed valid solid %d, not %d; face count differs %d; no volume in Rhino %d" % (O["rhino"], n, n - open_, open_, facesOff, novol))
    if d: print("volume: compared %d, median %.1e, " % (len(d), statistics.median(x[0] for x in d)) + ", ".join("> %g: %d" % (c, sum(x[0] > c for x in d)) for c in (1e-8, 1e-6, 1e-5, 1e-4, 1e-3)))
    for x in bad[:40]: print("  not one closed solid:", *x)
    for x in d[:12]: print("  %.1e %s faces %d / %d  %.10g  %.10g" % x)
    json.dump({"bad": bad, "d": d}, open(os.path.join(B, name + "_cmp.json"), "w"))


if __name__ == "__main__":
    if len(sys.argv) >= 4 and sys.argv[1] == "job": job(sys.argv[2], sys.argv[3:])
    elif len(sys.argv) == 4 and sys.argv[1] == "compare": compare(sys.argv[2], sys.argv[3])
    else: sys.exit(__doc__)
