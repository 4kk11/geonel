#!/usr/bin/env python3
"""fb_corner_rhino.py - corners of three edges with three radii: what Rhino 8 makes of the same edges and radii, beside filletNet.

  FBN_ONLY=unlike FBN_DUMP=<folder> FBN_SEED=<s> build/tests_fast_net      writes <folder>/s<seed>_<i>.step and .json
  python tools/fb/fb_corner_rhino.py <folder>                                 asks Rhino and says how much either takes away
Starts a Rhino of its own, and stops that one only. The edges are found in Rhino by their middles; Brep.CreateFilletEdges, rolling ball.
"""
import glob, json, os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fb_fillet_rhino as fr  # noqa: E402
JOB = r'''# -*- coding: utf-8 -*-
import Rhino, json, os
import Rhino.Geometry as G
F = r"@FOLDER@"; out = open(os.path.join(F, "rhino.jsonl"), "w"); h = Rhino.RhinoDoc.CreateHeadless(None)
def vol(b): v = G.VolumeMassProperties.Compute(b, True, False, False, False); return abs(v.Volume) if v else 0.0
try:
    h.ModelUnitSystem = Rhino.UnitSystem.Millimeters
    for n in sorted(x for x in os.listdir(F) if x.endswith(".step")):
        r = {"stem": n[:-5]}
        try:
            j = json.load(open(os.path.join(F, n[:-5] + ".json"))); out.write(json.dumps({"begun": n[:-5]}) + "\n"); out.flush()
            for o in list(h.Objects): h.Objects.Delete(o, True)
            h.Import(os.path.join(F, n)); B = []
            for o in h.Objects:
                g = o.Geometry
                if isinstance(g, G.Extrusion): g = g.ToBrep()
                if isinstance(g, G.Brep): B.append(g.DuplicateBrep())
            b = B[0]; r["was"] = vol(b); e = []; r0 = []; r1 = []; r["far"] = 0
            for q in j["edges"]:
                m = G.Point3d(*q[3:6]); best = None
                for c in b.Edges:
                    ok, s = c.ClosestPoint(m); d = c.PointAt(s).DistanceTo(m)
                    if best is None or d < best[0]: best = (d, c)
                if best[0] > 1e-3: r["far"] += 1
                a = G.Point3d(*q[0:3]); c = best[1]; turn = c.PointAtStart.DistanceTo(a) > c.PointAtEnd.DistanceTo(a); e.append(c.EdgeIndex); r0.append(q[7] if turn else q[6]); r1.append(q[6] if turn else q[7])
            x = G.Brep.CreateFilletEdges(b, e, r0, r1, G.BlendType.Fillet, G.RailType.RollingBall, 1e-4); x = list(x) if x else []
            r["n"] = len(x); r["solid"] = [z.IsSolid for z in x]; r["valid"] = [z.IsValid for z in x]; r["volume"] = [vol(z) for z in x]; r["faces"] = [z.Faces.Count for z in x]
        except Exception as ex: r["error"] = str(ex)[:300]
        out.write(json.dumps(r) + "\n"); out.flush()
finally: h.Dispose(); out.write(json.dumps({"done": True}) + "\n"); out.close()
'''


def ask(folder):
    out, job = os.path.join(folder, "rhino.jsonl"), os.path.join(folder, "rhino_job.py")
    if os.path.exists(out): os.remove(out)
    open(job, "w", encoding="utf-8", newline="\n").write(JOB.replace("@FOLDER@", folder)); p = fr.start(); last = time.time(); size = -1
    try:
        subprocess.run([os.path.join(fr.SYSTEM, "RhinoCode.exe"), "-r", "rhinocode_remotepipe_%d" % p.pid, "script", job], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        while time.time() - last < 60:
            z = os.path.getsize(out) if os.path.exists(out) else 0
            if z != size: size, last = z, time.time()
            if z and b'"done"' in open(out, "rb").read()[-60:]: return
            time.sleep(0.5)
        print("Rhino stands still at", open(out).read().splitlines()[-1] if os.path.exists(out) else "the start")
    finally: p.kill()


def main():
    folder = os.path.abspath(sys.argv[1])
    if "--again" not in sys.argv: ask(folder)
    R = [json.loads(x) for x in open(os.path.join(folder, "rhino.jsonl"))]; count = {}
    for r in R:
        if "stem" not in r: continue
        j = json.load(open(os.path.join(folder, r["stem"] + ".json"))); mine = abs(j["was"] - j["made"]) if j["made"] > 0 else None; good = r.get("n") == 1 and r["solid"][0] and r["valid"][0]; there = abs(r["was"] - r["volume"][0]) if good else None
        what = "both" if mine and there else "ours only" if mine else "Rhino only" if there else "neither"; count[what] = count.get(what, 0) + 1
        print("%-9s %-44s %s" % (r["stem"], j["name"], what), "" if not mine else "ours %.6g" % mine, "" if not there else "Rhino %.6g" % there, "" if what != "both" else "ours/Rhino-1 = %+.2e" % (mine / there - 1), r.get("error", ""), "far %d" % r["far"] if r.get("far") else "", "with radii on the way (Rhino without)" if any(e[8] for e in j["edges"]) else "")
    print(count)


if __name__ == "__main__": main()
