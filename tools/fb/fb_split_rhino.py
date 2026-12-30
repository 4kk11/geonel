#!/usr/bin/env python3
"""fb_split_rhino.py - real parts cut by a surface that does not close (geonel split), against Rhino 8's own BooleanSplit.

  python tools/fb/fb_split_rhino.py job <folder> [--parts 3] [--first 0] [--not-metres]     <folder>: what fb_many_corpus.py run made (many_job.json). Writes
        <folder>/split_run<p>.py: in Rhino 8, for every solid a tilted plane or a waved free-form surface (in turn) through the
        middle of its box, written as <folder>/sheets/<solid>.step, and Rhino's own parts (split_rhino<p>.jsonl)
  python tools/fb/fb_split_rhino.py run <folder> [--jobs 6]      the same cuts by build/geonel.exe, and the table
"""
import collections, glob, json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fb_many_corpus as mc  # noqa: E402
import fb_rhino_bool as rb  # noqa: E402
arg = lambda n, d: sys.argv[sys.argv.index(n) + 1] if n in sys.argv else d
RHINO = mc.RHINO.split("for j in jobs[")[0] + r'''
import math, random
from System.Collections.Generic import List
SH = r"@SHEETS@"
def write(b, p, um):  # (in the unit of the file of the solid: the kernel does not mix units)
    d = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        d.ModelUnitSystem = {1.0: Rhino.UnitSystem.Meters, 0.01: Rhino.UnitSystem.Centimeters, 0.001: Rhino.UnitSystem.Millimeters, 0.0254: Rhino.UnitSystem.Inches}[um]; d.ModelAbsoluteTolerance = 1e-6 / um; c = b.DuplicateBrep(); c.Transform(G.Transform.Scale(G.Point3d.Origin, 0.001 / um)); d.Objects.AddBrep(c); return bool(d.Export(p))
    finally: d.Dispose()
for j in jobs[PART::PARTS]:
    i = j["i"]
    if json.dumps(j["id"]) in had: continue
    out.write(json.dumps({"begun": j["id"]}) + "\n"); out.flush(); r = dict(id=j["id"], sheet="plane" if i % 2 else "wave")
    try:
        A, tol, unit = load(j["a"]); r["unit"] = unit
        if unit != "Millimeters" or len(A) != 1 or not A[0].IsSolid: r["bad_input"] = True
        else:
            bb = A[0].GetBoundingBox(True); g = random.Random(i); d = bb.Diagonal.Length; c = bb.Center + G.Vector3d(*[g.uniform(-.06, .06) * d for _ in range(3)]); n = G.Vector3d(*[g.gauss(0, 1) for _ in range(3)]); P = G.Plane(c, n); w = 0.75 * d
            if i % 2: S = G.PlaneSurface(P, G.Interval(-w, w), G.Interval(-w, w)).ToBrep()
            else:
                l = List[G.Point3d](); q = [g.uniform(0, 6) for _ in range(2)]
                for a in range(7):
                    for b in range(7): x, y = -w + w * a / 3.0, -w + w * b / 3.0; l.Add(P.PointAt(x, y, .05 * d * (math.sin(5 * x / d + q[0]) + math.cos(4 * y / d + q[1]))))
                S = G.NurbsSurface.CreateThroughPoints(l, 7, 7, 3, 3, False, False).ToBrep()
            p = os.path.join(SH, os.path.basename(j["a"])); r["written"] = write(S, p, j["um"]); r["va"] = vol(A[0]); s = time.time(); x = G.Brep.CreateBooleanSplit(A[0], S, tol); r["seconds"] = time.time() - s
            x = list(x) if x else []; r["solid"] = [b.IsSolid for b in x]; r["parts"] = [vol(b) for b in x]
    except Exception as ex: r["error"] = str(ex)[:300]
    out.write(json.dumps(r) + "\n"); out.flush()
out.write(json.dumps(dict(done=True)) + "\n"); out.close()
'''


def metres(path):
    t = open(path, encoding="latin-1").read(); return 0.0254 if "CONVERSION_BASED_UNIT('INCH'" in t else 0.001 if re.search(r"SI_UNIT\s*\(\s*\.MILLI\.\s*,\s*\.METRE", t) else 0.01 if re.search(r"SI_UNIT\s*\(\s*\.CENTI\.\s*,\s*\.METRE", t) else 1.0


def job(folder):
    J = json.load(open(os.path.join(folder, "many_job.json"), encoding="utf-8")); J = [dict(id=j["id"], a=j["a"], i=i, um=metres(j["a"])) for i, j in enumerate(J)]; J = [j for j in J if "--not-metres" not in sys.argv or j["um"] != 1.0]
    json.dump(J, open(os.path.join(folder, "split_job.json"), "w")); first = int(arg("--first", "0")); print(len(J), "solids", collections.Counter(j["um"] for j in J))
    n = int(arg("--parts", "3")); sh = os.path.join(folder, "sheets"); os.makedirs(sh, exist_ok=True)
    for p in range(n):
        t = RHINO.replace("@JOB@", os.path.join(folder, "split_job.json")).replace("@OUT@", os.path.join(folder, "split_rhino%d.jsonl" % (p + first))).replace("@PARTS@", str(n)).replace("@PART@", str(p)).replace("@SHEETS@", sh)
        compile(t, "x", "exec"); open(os.path.join(folder, "split_run%d.py" % (p + first)), "w", encoding="utf-8", newline="\n").write(t)


def run(folder):
    A = {tuple(j["id"]): j["a"] for j in json.load(open(os.path.join(folder, "many_job.json"), encoding="utf-8"))}; os.makedirs(os.path.join(folder, "split_out"), exist_ok=True)
    H = [h for p in sorted(glob.glob(os.path.join(folder, "split_rhino[0-9]*.jsonl"))) for h in rb.load(p) if "id" in h]; H = list({tuple(h["id"]): h for h in H}.values()); exe = os.path.join(mc.ROOT, "build", "geonel.exe")
    def one(h):
        if not h.get("written"): return h, None
        a = A[tuple(h["id"])]; n = os.path.basename(a)
        try: p = subprocess.run([exe, "split", os.path.join(folder, "split_out", n), a, "--with", os.path.join(folder, "sheets", n), "--json", "--force", "--timeout", "60"], capture_output=True, timeout=90)
        except subprocess.TimeoutExpired: return h, {"status": "timeout"}
        l = [x for x in p.stdout.decode("utf-8", "replace").splitlines() if x.startswith("{")]; return h, json.loads(l[-1]) if l else {"status": "crash", "why": "exit %d" % p.returncode}
    with ThreadPoolExecutor(int(arg("--jobs", "6"))) as ex: R = list(ex.map(one, H))
    c = collections.Counter(); why = collections.Counter(); far = []; ms = []
    with open(os.path.join(folder, "split.jsonl"), "w", encoding="utf-8", newline="\n") as f:
        for h, r in R:
            c["cuts"] += 1; row = dict(id=h["id"], sheet=h.get("sheet"))
            if r is None: c["no input for it (Rhino)"] += 1; continue
            ok = r["status"] == "solved"; row.update(status=r["status"], why=r.get("why"), parts=sorted(p["volume"] for p in r.get("parts", [])), boolean=(r.get("seconds") or {}).get("boolean")); f.write(json.dumps(row) + "\n"); c["solved" if ok else r["status"]] += 1
            if ok: ms.append(1e3 * row["boolean"])
            else: why[(r["status"], r.get("sub"), (r.get("why") or "")[:90])] += 1
            q = h.get("parts") or []; good = bool(q) and all(h["solid"]) and None not in q
            if not good: c["Rhino: nothing, or a part that is not closed" + (" (solved here)" if ok else "")] += 1; continue
            c["Rhino solved"] += 1
            if not ok: c["Rhino only"] += 1; continue
            k = h["va"] / sum(row["parts"]); mine = [x * k for x in row["parts"]]; q = sorted(q); d = max(abs(x - y) for x, y in zip(mine, q)) / h["va"] if len(mine) == len(q) else 1
            c["agree 1e-5" if d <= 1e-5 else "agree 1e-3" if d <= 1e-3 else "DIFFER"] += 1
            if d > 1e-3: far.append((d, h["id"], h["sheet"], len(mine), len(q), sum(q) / h["va"]))
    ms.sort(); print(dict(c)); print("ms: median %.1f, 95%% %.0f, most %.0f" % (ms[len(ms) // 2], ms[len(ms) * 95 // 100], ms[-1]))
    for k, n in why.most_common(10): print("  ", n, *k)
    for x in sorted(far, reverse=True)[:20]: print("   %.1e %s %s parts %d, Rhino %d with %.6f of the volume" % x)


if __name__ == "__main__": (job if sys.argv[1] == "job" else run)(sys.argv[2])
