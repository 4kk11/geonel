"""compare.py <geonel command built from the same sources> <samples folder> - geonel.cad and the six calls give the answers of
the command: the same commands on both, held against one another (as bindings/js/compare_cad.mjs and npm_compare.mjs do)."""
import json
import pathlib
import subprocess
import sys
import tempfile

import geonel as gn

exe, samples = sys.argv[1], pathlib.Path(sys.argv[2])
# [name of the file it makes, function, arguments, command, arguments of the command line]; "$x": what x made
RUNS = [
    ["box", "box", {}, "Box", []], ["rod", "cylinder", {"center": [10, 10, -5], "radius": 6, "height": 30}, "Cylinder", ["--center", "10,10,-5", "--radius", "6", "--height", "30"]],
    ["ball", "sphere", {"radius": 7}, "Sphere", ["--radius", "7"]], ["ring", "torus", {}, "Torus", []], ["circle", "circle", {"radius": 5}, "Circle", ["--radius", "5"]],
    ["top", "circle", {"center": [0, 0, 12], "radius": 2}, "Circle", ["--center", "0,0,12", "--radius", "2"]],
    ["cut", "boolean_difference", {"shapes": "$box", "tools": "$rod"}, "BooleanDifference", ["$box", "$rod"]],
    ["both", "boolean_intersection", {"shapes": ["$box", "$ball"]}, "BooleanIntersection", ["$box", "$ball"]],
    ["post", "extrude_crv", {"curves": "$circle", "height": 9}, "ExtrudeCrv", ["$circle", "--height", "9"]],
    ["horn", "loft", {"curves": ["$circle", "$top"]}, "Loft", ["$circle", "$top"]],
    ["pipe", "pipe", {"rail": [[0, 0, 0], [8, 3, 4], [12, 0, 15]], "radius": 1.5}, "Pipe", ["--rail", "0,0,0 8,3,4 12,0,15", "--radius", "1.5"]],
    ["swept", "sweep1", {"rail": [[0, 0, 0], [0, 0, 30]], "section": "slot", "size": 2}, "Sweep1", ["--rail", "0,0,0 0,0,30", "--section", "slot", "--size", "2"]],
    ["turned", "revolve", {"profile": [[5, 0, 0], [8, 0, 0], [8, 0, 6]]}, "Revolve", ["--profile", "5,0,0 8,0,0 8,0,6"]],
    ["hollow", "shell", {"faces": ("$box", [10, 10, 15]), "thickness": 1}, "Shell", ["--faces", "$box@10,10,15", "--thickness", "1"]],
    ["round", "fillet_edge", {"edges": ("$box", [0, 0, 7]), "radius": 2}, "FilletEdge", ["--edges", "$box@0,0,7", "--radius", "2"]],
    ["flat", "chamfer_edge", {"edges": ("$box", [0, 0, 7]), "distance": 2}, "ChamferEdge", ["--edges", "$box@0,0,7", "--distance", "2"]],
    ["turn", "rotate", {"shapes": "$cut", "angle": 30, "axis": "x"}, "Rotate", ["$cut", "--angle", "30", "--axis", "x"]],
    [None, "volume", {"shapes": ["$cut", "$both", "$hollow"]}, "Volume", ["$cut", "$both", "$hollow"]], [None, "area", {"shapes": "$round"}, "Area", ["$round"]],
    [None, "bounding_box", {"shapes": "$pipe", "output": "none"}, "BoundingBox", ["$pipe", "--output", "none"]],
    [None, "volume_moments", {"shapes": "$cut"}, "VolumeMoments", ["$cut"]], [None, "show_edges", {"shapes": "$horn"}, "ShowEdges", ["$horn"]],
    [None, "length", {"curves": "$circle"}, "Length", ["$circle"]],
    [None, "boolean_intersection", {"shapes": ["$circle", "$box"]}, "BooleanIntersection", ["$circle", "$box"]],
    [None, "fillet_edge", {"edges": ("$box", [0, 0, 7]), "radius": 200}, "FilletEdge", ["--edges", "$box@0,0,7", "--radius", "200"]],
]


def near(x, y):
    if isinstance(x, (int, float)) and isinstance(y, (int, float)):
        return abs(x - y) <= 1e-6 * max(1, abs(y))
    if isinstance(x, (list, tuple)):
        return isinstance(y, (list, tuple)) and len(x) == len(y) and all(map(near, x, y))
    if isinstance(x, dict):
        return isinstance(y, dict) and x.keys() == y.keys() and all(near(x[k], y[k]) for k in x)
    return x == y


def command(args):
    p = subprocess.run([exe, *args, "--json", "--force"], capture_output=True, text=True, timeout=300)
    return json.loads(p.stdout.strip().split("\n")[-1])


made, count, differ = {}, 0, 0
with tempfile.TemporaryDirectory() as d:
    def place(v):
        if isinstance(v, tuple):
            return made[v[0][1:]][1].edge(near=v[1]) if fn != "shell" else made[v[0][1:]][1].face(near=v[1])
        if isinstance(v, list):
            return [place(x) for x in v]
        return made[v[1:]][1] if isinstance(v, str) and v.startswith("$") else v

    for name, fn, args, cmd, line in RUNS:
        a = getattr(gn.cad, fn)(**{k: place(v) for k, v in args.items()})
        words = []
        for w in line:
            if w.startswith("$"):
                k, at, rest = w[1:].partition("@")
                w = made[k][0] + at + rest
            words.append(w)
        file = str(pathlib.Path(d) / f"{name}.step") if name else None
        b = command(["cad", cmd, *words, *(["-o", file] if file else [])])

        def sizes(kind_of):
            return [[s["kind"], s.get("volume", 0) if s["kind"] == "solid" else 0, s.get("length", 0) if s["kind"] == "curve" else 0] for s in kind_of]

        mine = [{"kind": s.kind, "volume": s.volume, "length": s.length} for s in a.shapes]
        same = (b["status"] == "ok" and near(sizes(mine), sizes(b["shapes"])) and near(a.values, b.get("values"))) if a.ok else (b["status"] == "refused" and b["kind"] == a.kind)
        count += 1
        if not same:
            differ += 1
            print("DIFFER", cmd, a, json.dumps(b)[:300])
        if name and a.ok:  # the next commands work on what was read back from a file, in both
            made[name] = (file, gn.cad.open(a.shapes[0].to_step() if len(a.shapes) == 1 else gn.cad.to_step(a.shapes)).shapes[0])

    # fillet and chamfer of the samples, all edges, size 0.2
    files = sorted(p for p in samples.rglob("*") if p.suffix.lower() in (".step", ".stp"))
    solved = 0
    for f in files[:60]:
        if f.stat().st_size > 2e6:
            continue
        for op, size, extra in (("fillet", "radius", ["--no-fit"]), ("chamfer", "distance", [])):
            r = getattr(gn, op)(f, **{size: 0.2, "all": True})
            j = command([op, str(pathlib.Path(d) / "o.step"), str(f), f"--{size}", "0.2", "--all", *extra])
            good = j["status"] in ("ok", "solved")
            count += 1
            solved += r.ok
            if r.ok != good or (good and abs(r.volume - j["result"]["volume"]) > 1e-7 * abs(r.volume)):
                differ += 1
                print("DIFFER", f, op, r.ok, r.kind, r.why, j["status"], j.get("why"))
print(f"compared: {count}, solved of the samples: {solved}, differ: {differ}")
sys.exit(1 if differ or not count else 0)
