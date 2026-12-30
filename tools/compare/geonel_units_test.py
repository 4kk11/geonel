#!/usr/bin/env python3
"""geonel_units_test.py [worker]: files of different units of length go through geonel_worker as through the entrance (entry.hpp).

The same solid is written in millimetres and, with other numbers, in centimetres; every operation of the two, either first, has
to give what the two in one unit give. Without a worker given it is built as tools/compare does it."""
import json, os, re, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from compare import paths  # noqa: E402
UNIT = re.compile(r"SI_UNIT\s*\(\s*\.MILLI\.\s*,\s*\.METRE\.\s*\)")


def ask(exe, lines):
    p = subprocess.run([exe], input="\n".join("\t".join(l) for l in lines) + "\n", capture_output=True, text=True, timeout=300); r = {}
    for l in p.stdout.splitlines():
        d = json.loads(l)
        if d.get("done"): r[d["id"]] = d
    assert p.returncode == 0 and len(r) == len(lines), (p.returncode, len(r), len(lines)); return r


def main():
    exe = sys.argv[1] if len(sys.argv) > 1 else paths.exe("geonel_worker")
    if len(sys.argv) < 2: paths.compile(os.path.join(paths.HERE, "geonel_worker.cpp"), exe)
    text = open(os.path.join(paths.ROOT, "samples", "vase.step"), encoding="utf-8").read(); assert UNIT.search(text)
    n = 0
    with tempfile.TemporaryDirectory() as d:
        def put(name, t): p = os.path.join(d, name); open(p, "w", encoding="utf-8", newline="\n").write(t); return p
        a = put("a.step", text)
        # the second solid: the same numbers told in centimetres, and ten times the numbers in millimetres
        cm = put("cm.step", UNIT.sub("SI_UNIT(.CENTI.,.METRE.)", text))
        mm = put("mm.step", scale(text, 10)); points = put("p.txt", "\n".join("%g %g %g" % (x * 1e-3, y * 1e-3, z * 1e-3) for x in (-40, 1, 60) for y in (-30, 2, 45) for z in (3, 25, 120)))
        L = []
        for op in ("union", "intersection", "difference"):
            for tag, b in (("one", mm), ("two", cm)):
                L.append(["run", "ab/%s/%s" % (op, tag), "1", "9", "bool", op, "-", "1", a, "1", b]); L.append(["run", "ba/%s/%s" % (op, tag), "1", "9", "bool", op, "-", "1", b, "1", a])
                L.append(["run", "many/%s/%s" % (op, tag), "1", "9", "many", op, "-", "1", a, "1", b]); L.append(["classify", "in/%s/%s" % (op, tag), "9", "bool", op, points, "1", a, "1", b])
        R = ask(exe, L)
        for i, r in R.items():
            if not i.endswith("/two"): continue
            o = R[i[:-3] + "one"]; n += 1; assert r["status"] == o["status"], (i, r, o)
            if i.startswith("in/"): assert (r["inputs"], r["parts"]) == (o["inputs"], o["parts"]) and "1" in "".join(r["inputs"]), (i, r, o); continue
            assert r["status"] in ("solved", "empty"), (i, r)
            for x, y in zip([r["volume"], *r["input_volumes"]], [o["volume"], *o["input_volumes"]]): assert abs(x - y) <= 1e-7 * max(r["input_volumes"]), (i, x, y)
            assert abs(max(r["input_volumes"]) / min(r["input_volumes"]) - 1000) < 1e-3, (i, r["input_volumes"])
        lost = put("none.step", re.sub(r"SI_UNIT\s*\(\s*\.MILLI\.\s*,\s*\.METRE\.\s*\)", "NAMED_UNIT(*)", text))  # (a file that does not state its unit: refused as the entrance does)
        q = ask(exe, [["run", "lost", "1", "9", "bool", "union", "-", "1", cm, "1", lost]])["lost"]; n += 1; assert q["status"] == "input" and q["kind"] == "units", q
    print(n, "cases ok")


def scale(text, k):
    """all lengths of the file times k: the points, the radii, the lengths of vectors do not matter (a line is as long as its ends say)"""
    num = lambda s: ",".join(repr(float(x) * k) for x in s.split(","))
    t = re.sub(r"(CARTESIAN_POINT\s*\(\s*'[^']*'\s*,\s*\()([^)]*)(\))", lambda m: m[1] + num(m[2]) + m[3], text)
    return re.sub(r"((?:CIRCLE|CYLINDRICAL_SURFACE|SPHERICAL_SURFACE|TOROIDAL_SURFACE|ELLIPSE)\s*\(\s*'[^']*'\s*,\s*#\d+\s*,\s*)([^)]*)(\))", lambda m: m[1] + num(m[2]) + m[3], t)


if __name__ == "__main__": main()
