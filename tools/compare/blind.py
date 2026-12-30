"""blind.py - the comparison on parts that were never used while the kernel was made. The rules were fixed before the first run:

  source    the ABC archive that is at hand (abc_0000_step_v00.7z), without the 500 files of samples/realcorpus_v1_manifest.json
            and without any file of a document one of them came from; one file of a document
  part      a file whose text holds exactly one solid (MANIFOLD_SOLID_BREP or BREP_WITH_VOIDS). No kernel is asked. The file goes to
            every kernel as it is; one that a kernel does not read counts as no answer of that kernel
  order     by a hash of the name, the first ones are taken
  groups    any: 60 of all sizes; free: 40 with a B-spline surface; big: 20 larger than 2,000,000 bytes (nothing of that size was used
            before); pair: 30 pairs of two different parts, the first with a B-spline surface, sizes within a factor of 3
  tools     box, cylinder, ball (written by OCCT) or a wavy surface (written by sheets.py), in turn; place, direction and size random
            (0.1 to 0.35 of the diagonal of the part, the middle inside the box of the part). In a pair the second part is moved
            (its points, in the text) so that its middle is a random point in the box of the first
  counted   every problem. Right / wrong / undecided as in judge.py. A problem without a verified answer of any kernel is told apart
  repeated  no: the first complete run is the result

  python tools/compare/blind.py ID [--wait MINUTES] [--dry]
"""
import argparse, hashlib, json, math, os, random, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from compare import compare, kernels, paths, problems, records, runner, sheets, triangles

SEED = "blind-1"; COUNT = dict(any=60, free=40, big=20, pair=30); BIG = 2_000_000; CANDIDATES = dict(all=700, big=130)
LABEL = dict(any="未使用の部品（すべて）", free="未使用の部品（自由曲面あり）", big="未使用の部品（2 MB 超）", pair="未使用の部品どうし")
NAME = re.compile(r"^(\d{8})/(\d{8}_([0-9a-f]{24})_step_\d{3}\.step)$"); BOOL = problems.BOOL
SOLID = re.compile(rb"=\s*(?:MANIFOLD_SOLID_BREP|BREP_WITH_VOIDS)\s*\("); FREE = re.compile(rb"B_SPLINE_SURFACE")
POINT = re.compile(rb"(CARTESIAN_POINT\s*\(\s*'[^']*'\s*,\s*\(\s*)([^,()]+),([^,()]+),([^,()]+)(\)\s*\))")
rank = lambda s: hashlib.sha256((SEED + "/" + s).encode()).hexdigest()


def candidates():
    """names in the archive -> the ones to look into, in order"""
    z = shutil.which("7z"); arc = os.path.join(paths.data(), "abc", "archive", "abc_0000_step_v00.7z"); L, p = [], None
    for l in subprocess.run([z, "l", "-slt", arc], capture_output=True, text=True, encoding="utf-8", errors="replace", check=True).stdout.splitlines():
        if l.startswith("Path = "): p = l[7:].strip().replace("\\", "/")
        elif l.startswith("Size = ") and p and NAME.match(p): L.append((p, int(l[7:] or 0)))
    m = json.load(open(os.path.join(paths.ROOT, "samples", "realcorpus_v1_manifest.json"), encoding="utf-8")); used = {NAME.match(e["path"].replace("\\", "/")).group(3) for e in m["files"] if e["archive"] == "abc"}
    seen, one = set(), []
    for p, s in sorted(L, key=lambda x: rank(x[0])):
        d = NAME.match(p).group(3)
        if d not in used and d not in seen: seen.add(d); one.append((p, s))
    print("書庫 %d、使った文書を除いて 1 文書 1 個: %d（2 MB 超 %d）" % (len(L), len(one), sum(s > BIG for _, s in one)))
    pick = one[:CANDIDATES["all"]]; pick += [x for x in one if x[1] > BIG and x not in pick][:CANDIDATES["big"]]
    out = os.path.join(paths.WORK, SEED, "files"); os.makedirs(out, exist_ok=True); miss = [p for p, _ in pick if not os.path.exists(os.path.join(out, p))]
    if miss:
        l = os.path.join(paths.WORK, SEED, "list.txt"); open(l, "w", encoding="utf-8").write("\n".join(miss)); subprocess.run([z, "x", "-y", "-bd", "-o" + out, arc, "@" + l], stdout=subprocess.DEVNULL, check=True)
    return [(p, s, os.path.join(out, p)) for p, s in pick]


class Occt:
    def __init__(self): k = kernels.make("occt"); self.p = subprocess.Popen([k.python(), "-I", os.path.join(paths.HERE, "blind_occt.py")], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    def __call__(self, **q): self.p.stdin.write((json.dumps(q) + "\n").encode()); self.p.stdin.flush(); return json.loads(self.p.stdout.readline() or b'{"ok": false, "why": "ended"}')
    def stop(self): self.p.stdin.close(); self.p.wait()


def boxes(parts):
    """the box of every part, by OCCT in a process of its own; after 20 seconds, or where it fails, by the points in the text. Kept"""
    f = os.path.join(paths.WORK, SEED, "boxes.json"); B = json.load(open(f)) if os.path.exists(f) else {}; py = kernels.make("occt").python()
    def one(q):
        try: r = json.loads(subprocess.run([py, "-I", os.path.join(paths.HERE, "blind_occt.py")], input=json.dumps(dict(info=q["path"])) + "\n", capture_output=True, text=True, encoding="utf-8", timeout=20).stdout)
        except (subprocess.TimeoutExpired, ValueError): r = dict(ok=False)
        return q["name"], dict(box=r["box"], by="occt") if r["ok"] else dict(box=text_box(open(q["path"], "rb").read()), by="text")
    with ThreadPoolExecutor(8) as ex: B.update(ex.map(one, [q for q in parts if q["name"] not in B]))
    json.dump(B, open(f, "w"))
    for q in parts: q["box"] = B[q["name"]]["box"]
    print("箱: OCCT %d、文面 %d %s" % (sum(B[q["name"]]["by"] == "occt" for q in parts), sum(B[q["name"]]["by"] == "text" for q in parts), [q["name"] for q in parts if B[q["name"]]["by"] == "text"]))


def text_box(b):
    c = list(zip(*[[float(x) for x in m.group(2, 3, 4)] for m in POINT.finditer(b)])); return [min(x) for x in c] + [max(x) for x in c]


def moved(b, t): return POINT.sub(lambda m: m.group(1) + b",".join(repr(float(m.group(i + 2)) + t[i]).upper().encode() for i in range(3)) + m.group(5), b)
def unit(g):
    while True:
        v = [g.gauss(0, 1) for _ in range(3)]; l = math.hypot(*v)
        if l > .1: return [x / l for x in v]


def prepare():
    occt = Occt(); parts, skipped = [], {}
    for p, s, f in candidates():
        b = open(f, "rb").read(); n = len(SOLID.findall(b))
        if n != 1: skipped[n if n < 2 else 2] = skipped.get(n if n < 2 else 2, 0) + 1; continue
        parts.append(dict(name=os.path.basename(p).split("_")[0], size=s, path=f, free=bool(FREE.search(b)), faces=len(re.findall(rb"=\s*ADVANCED_FACE\s*\(", b))))
    print("見た %d、立体が 1 個 %d（0 個 %d、2 個以上 %d）" % (len(parts) + sum(skipped.values()), len(parts), skipped.get(0, 0), skipped.get(2, 0)))
    taken = set()
    def take(n, ok):
        r = [q for q in parts if q["name"] not in taken and ok(q)][:n]; taken.update(q["name"] for q in r); return r
    G = dict(any=take(COUNT["any"], lambda q: True)); G["free"] = take(COUNT["free"], lambda q: q["free"]); G["big"] = take(COUNT["big"], lambda q: q["size"] > BIG); first = take(COUNT["pair"], lambda q: q["free"])
    rest = [q for q in parts if q["name"] not in taken][:120]; boxes([q for l in G.values() for q in l] + first + rest); box = lambda q: q["box"]
    diag = lambda b: math.dist(b[:3], b[3:]); d = os.path.join(paths.WORK, SEED, "tools"); os.makedirs(d, exist_ok=True); F, P, files = [], [], {}
    def add(fam, kind, name, ops, a, b, ba, bb, q, sheet=None, note=None):
        for op in ops:
            i = "%s/%s/%s" % (fam, name, op); files[i] = ([a], [b]); P.append(dict(type="problem", id=i, family=fam, kind=kind, op=op, name=name, note=note, faces=q["faces"], free=q["free"], size=q["size"], inputs=[[problems.digest(a)], [problems.digest(b)]], boxes_a=[ba], boxes_b=[bb] if bb else [], expected=None, sheet=sheet))
    for fam in ("any", "free", "big"):
        for n, q in enumerate(G[fam]):
            shape = ("box", "cyl", "ball", "wave")[n % 4]; name = "%s_%s" % (q["name"], shape); g = random.Random(rank(name)); B = box(q); D = diag(B); o = [g.uniform(B[i], B[i + 3]) for i in range(3)]; f = os.path.join(d, name + ".step")
            if shape == "wave": s = sheets.through(B, "wave", name); sheets.write(s, f, 1.0); add(fam, "split", name, ("split",), q["path"], f, B, None, q, sheet=s); continue
            z = unit(g); x = unit(g); k = sum(a * b for a, b in zip(x, z)); x = [a - k * b for a, b in zip(x, z)]; l = math.hypot(*x); x = [a / l for a in x]; r = lambda: g.uniform(.1, .35) * D; s = [r(), r(), r()] if shape == "box" else [r() / 2, 2 * r()] if shape == "cyl" else [r() / 2]
            t = occt(make=f, shape=shape, o=o, z=z, x=x, s=s)
            if not t["ok"]: raise SystemExit("道具を作れない: " + t["why"])
            h = math.hypot(*s) / 2 if shape == "box" else math.hypot(s[0], s[1] / 2) if shape == "cyl" else s[0]; add(fam, "bool", name, BOOL, q["path"], f, B, [c - h for c in o] + [c + h for c in o], q)
    for q in first:
        A = box(q); m = next((x for x in rest if diag(A) / 3 <= diag(box(x)) <= 3 * diag(A)), None)
        if m is None: print("  相手が見つからない: " + q["name"]); continue
        rest.remove(m); name = q["name"] + "_x_" + m["name"]; g = random.Random(rank(name)); B = box(m); t = [g.uniform(A[i], A[i + 3]) - (B[i] + B[i + 3]) / 2 for i in range(3)]; f = os.path.join(d, name + ".step")
        with open(f, "wb") as o: o.write(moved(open(m["path"], "rb").read(), t))
        add("pair", "bool", name, BOOL, q["path"], f, A, [B[i] + t[i % 3] for i in range(6)], q)
    occt.stop(); size = {k: len({p["name"] for p in P if p["family"] == k}) for k in COUNT}
    for k in COUNT: F.append(dict(type="family", id=k, label=LABEL[k], kind="bool", note="tools/compare/blind.py", picked=size[k], available=len(parts), left_out=[])); print("  %s: %d 組、%d 演算" % (LABEL[k], size[k], sum(p["family"] == k for p in P)))
    return F, P, files


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument("id"); ap.add_argument("--wait", type=float, default=60); ap.add_argument("--dry", action="store_true"); a = ap.parse_args()
    if not re.fullmatch(r"[\w.-]+", a.id): raise SystemExit("ID は英数字と _ . -")
    F, P, files = prepare()
    if a.dry: return
    path = os.path.join(paths.WORK, a.id + ".jsonl"); settings = dict(set=SEED, families=None, limit_each=None, problems="blind.py", reps=3, slow=1.0, limit=30.0, points=4000, concurrency=1); calm = records.Calm(a.wait); calm.wait()
    if os.path.exists(path): records.mend(path)
    else: records.append(path, dict(type="run", schema=records.SCHEMA, id=a.id, started=runner.stamp(), settings=settings, machine=records.machine(), load_before=records.load_now()), *F, *P)
    D = records.load(path)
    if D["run"]["settings"] != settings or any(D["problems"].get(p["id"], {}).get("inputs") != p["inputs"] for p in P): raise SystemExit("前の記録と条件か入力が違う")
    K = {n: kernels.make(n) for n in ("ek", "rhino", "occt")}; T = triangles.Triangles(K["occt"].python())
    try:
        for i, k in K.items():
            h = k.start(); q = D["kernels"].get(i)
            if q and q["version"] != h["version"]: raise SystemExit(i + " の版が違う")
            if not q: records.append(path, dict(type="kernel", id=i, label=k.label, family=k.family, version=h["version"], kinds=h["kinds"], settings=k.settings))
        D = records.load(path); gone = runner.measure(path, P, files, K, D, 3, 1.0, 30.0, paths.WORK, calm=calm); runner.settle(path, P, files, {k: v for k, v in K.items() if k not in gone}, D, 4000, 60, paths.WORK, triangles=T)
    finally:
        T.stop()
        for k in K.values(): k.stop()
    compare.finish(path, "none", path[:-6] + ".html")


if __name__ == "__main__": main()
