"""The problems. A family is one entry of FAMILIES: what it is called, the kind of its operations, how many are picked for the
quick set, and a source - a function that gives all its input sets, cheaply, as dicts:

  name     unique in the family                 ops       the operations to do with these inputs
  make     fn(maker) -> (a, b)                  makes the STEP files (only for the sets that are picked) and names them
  expected {op: {"volume": m3, "solids": n, "parts": [m3]}}   where a formula tells the answer (else None)
  sheet    fn(maker, a) -> dict                 (kind split) the surface: its file is b, and which side a point lies on is known
  faces, free     of the solid, for the report

What is picked does not depend on the kernels: the sets are ordered by a hash of their name, the first ones are taken, so a larger
choice holds the smaller one.
"""
import collections, hashlib, json, math, os, random, re, subprocess, sys
from . import paths, sheets

BOOL = ("union", "intersection", "difference")
Family = collections.namedtuple("Family", "id label kind quick note source")


def rows(name): return [json.loads(l) for l in open(os.path.join(paths.FAST, name), encoding="utf-8") if l.strip()]
def short(f): return os.path.basename(f).split("_")[0] if f.startswith("abc/") else os.path.basename(f)
def order(name): return hashlib.sha256(name.encode("utf-8")).hexdigest()


class Maker:
    """writes operands, once; the programs are built from the sources of this tree"""
    def __init__(self, folder=None):
        self.dir = folder or os.path.join(paths.WORK, "operands"); self.p = None; self._files = None; os.makedirs(self.dir, exist_ok=True)

    def source(self, f):
        if self._files is None:
            m = json.load(open(os.path.join(paths.ROOT, "samples", "realcorpus_v1_manifest.json"), encoding="utf-8"))
            sub = {"abc": ("abc", "files"), "pmi": ("caxif", "pmi"), "d2mi": ("caxif", "d2mi")}; self._files = {e["id"]: os.path.join(paths.data(), *sub[e["archive"]], e["path"]) for e in m["files"]}
        p = self._files[f]
        if not os.path.exists(p): raise RuntimeError("実部品のデータが無い: %s（REALCORPUS_DATA で場所を指定。取り方は docs/REALCORPUS.md）" % paths.data())
        return p

    def path(self, name): return os.path.join(self.dir, name + ".step")

    def ask(self, *f):
        if self.p is None:
            e = paths.exe("make_operands"); paths.compile(os.path.join(paths.HERE, "make_operands.cpp"), e)
            self.p = subprocess.Popen([e], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        self.p.stdin.write(("\t".join(map(str, f)) + "\n").encode("utf-8")); self.p.stdin.flush(); r = json.loads(self.p.stdout.readline() or b'{"ok": false, "why": "the maker ended"}')
        if not r["ok"]: raise ValueError(r["why"])
        return r

    def info(self, path): return self.ask("info", path)

    def all_tools(self, f, k):
        """fb_all_step: the solids of a file and the tools c b s m, placed by the box of the solid"""
        stem = os.path.splitext(os.path.basename(self.source(f)))[0]; base = "%s_k%d" % (stem, k); names = [base] + [base + "_" + t for t in "cbsm"]
        if not all(os.path.exists(self.path(n)) for n in names):
            e = paths.exe("fb_all_step"); paths.compile(os.path.join(paths.ROOT, "tools", "fb", "fb_all_step.cpp"), e); subprocess.run([e, self.source(f), "0", self.dir, "all"], capture_output=True, timeout=120)
        miss = [n for n in names if not os.path.exists(self.path(n))]
        if miss: raise ValueError("an operand is not written")
        return {t: self.path(base + ("_" + t if t else "")) for t in ("", "c", "b", "s", "m")}

    def stop(self):
        if self.p: self.p.stdin.close(); self.p.wait(); self.p = None


# ---- shapes with a formula (millimetres)
PI = math.pi
def known(_):
    box = ("box", 0, 0, 0, 10, 10, 10); cyl = lambda x, y, z, a, r, h: ("cyl", x, y, z, a, r, h); sph = lambda x, y, z, r: ("sph", x, y, z, r)
    def two(name, a, b, va, vb, common, solids, note=""):
        e = {"union": va + vb - common, "intersection": common, "difference": va - common}
        def make(m):
            r = []
            for i, s in enumerate((a, b)): p = m.path("known_%s_%s" % (name, "ab"[i])); os.path.exists(p) or m.ask("prim", p, *s); r.append([p])
            return r
        return dict(name=name, ops=BOOL, make=make, expected={o: {"volume": e[o] * 1e-9, "solids": n} for o, n in zip(BOOL, solids)}, note=note)
    ball = 4 / 3 * PI
    yield two("half-ball", box, sph(5, 5, 10, 3), 1000, 27 * ball, 13.5 * ball, (1, 1, 1), "面の中心に球")
    yield two("through-hole", box, cyl(5, 5, -1, "z", 2, 12), 1000, 48 * PI, 40 * PI, (1, 1, 1), "貫通する円柱")
    yield two("box-corner", box, ("box", 7, 6, 5, 15, 15, 15), 1000, 720, 60, (1, 1, 1), "角どうしが食い込む箱")
    yield two("flush-stack", box, ("box", 0, 0, 10, 10, 10, 15), 1000, 500, 0, (1, 0, 1), "面一で積んだ箱")
    yield two("flush-notch", box, ("box", 0, 0, 5, 4, 10, 10), 1000, 200, 200, (1, 1, 1), "3 面が面一の切り欠き")
    yield two("inner-ball", box, sph(5, 5, 5, 3), 1000, 27 * ball, 27 * ball, (1, 1, 1), "中に入った球（差は空洞）")
    yield two("steinmetz", cyl(-10, 0, 0, "x", 3, 20), cyl(0, -10, 0, "y", 3, 20), 180 * PI, 180 * PI, 16 * 27 / 3, (1, 1, 2), "同じ半径で直交する円柱")
    yield two("ball-lens", sph(0, 0, 0, 5), sph(6, 0, 0, 5), 125 * ball, 125 * ball, PI * 26 * 16 / 12, (1, 1, 1), "2 つの球")
    yield two("coaxial", cyl(0, 0, 0, "z", 4, 10), cyl(0, 0, 6, "z", 4, 10), 160 * PI, 160 * PI, 64 * PI, (1, 1, 1), "同じ軸・同じ半径の円柱")
    yield two("apart", box, ("box", 20, 0, 0, 25, 10, 10), 1000, 500, 0, (2, 0, 1), "離れた箱")


def _tools(free):
    for r in rows("all.jsonl"):
        if bool(r.get("free")) != free or "k" not in r: continue
        f, k, t = r["file"], r["k"], r["t"]
        def make(m, f=f, k=k, t=t): p = m.all_tools(f, k); return [p[""]], [p[t]]
        yield dict(name="%s_k%d_%s" % (short(f), k, t), ops=BOOL, make=make, faces=r["faces"], free=free)


def flush(_):
    for r in rows("tool_params.jsonl"):
        if r["class"] != "flush" or not r.get("params"): continue  # (a tool that was never made)
        n = "%s_k%d_%s" % (short(r["file"]), r["k"], r["tool"])
        def make(m, r=r, n=n):
            a, b = m.path(n + "_a"), m.path(n + "_t")
            if not (os.path.exists(a) and os.path.exists(b)): m.ask("tool", m.source(r["file"]), r["k"], r["tool"], a, b, *map(repr, r["params"]))
            return [a], [b]
        yield dict(name=n, ops=BOOL, make=make, faces=r["faces"])


def contact(_):
    for r in rows("pairs.jsonl"):
        n = "%s_%d-%d" % (short(r["file"]), r["i"], r["j"])
        def make(m, r=r):
            o = []
            for k in (r["i"], r["j"]): p = m.path("%s_k%d_part" % (short(r["file"]), k)); os.path.exists(p) or m.ask("copy", m.source(r["file"]), k, p); o.append([p])
            return o
        yield dict(name=n, ops=BOOL, make=make)


def many(_):
    seen = set()
    for r in rows("all.jsonl"):
        if "k" not in r or (r["file"], r["k"]) in seen: continue
        seen.add((r["file"], r["k"]))
        def make(m, f=r["file"], k=r["k"]): p = m.all_tools(f, k); return [p[""]], [p[t] for t in "bcsm"]
        yield dict(name="%s_k%d" % (short(r["file"]), r["k"]), ops=BOOL, make=make, faces=r["faces"], free=bool(r.get("free")))


def cut(_):
    seen = set()
    for r in rows("all.jsonl"):
        if "k" not in r or (r["file"], r["k"]) in seen: continue
        seen.add((r["file"], r["k"]))
        for shape in ("plane", "wave"):
            n = "%s_k%d_%s" % (short(r["file"]), r["k"], shape)
            def make(m, f=r["file"], k=r["k"], n=n): return [m.all_tools(f, k)[""]], [m.path(n)]
            def sheet(m, a, n=n, shape=shape): i = m.info(a[0]); s = sheets.through(i["box"], shape, n); sheets.write(s, m.path(n), i["unit"]); return s
            yield dict(name=n, ops=("split",), make=make, sheet=sheet, faces=r["faces"], free=bool(r.get("free")))


FAMILIES = [
    Family("known", "答えが式で分かる形", "bool", 10, "箱・円柱・球。体積の式と比べる", known),
    Family("analytic", "2 立体（自由曲面なし）", "bool", 10, "公開の部品 × 円柱・箱・球・ずらした写し", lambda _: _tools(False)),
    Family("freeform", "2 立体（自由曲面あり）", "bool", 10, "自由曲面の面を持つ部品 × 円柱・箱・球・ずらした写し", lambda _: _tools(True)),
    Family("flush", "面一の道具", "bool", 8, "部品の面にぴったり合う箱・円柱", flush),
    Family("contact", "部品どうし（接触・離れ）", "bool", 8, "1 つのファイルの中の 2 立体。多くは接するか離れている", contact),
    Family("many", "3 つ以上のまとめ演算", "many", 6, "部品と道具 4 つを一度に", many),
    Family("split", "閉じていない面での切断", "split", 10, "部品を平面か波打つ自由曲面で切り分ける", cut),
]


def custom(path):
    """problems of the user: a JSON list of {"name", "kind": bool|many|split, "ops": [...], "a": [files], "b": [files]}, the files beside it"""
    base = os.path.dirname(os.path.abspath(path)); L = json.load(open(path, encoding="utf-8")); out = []
    for kind in ("bool", "many", "split"):
        l = [e for e in L if e.get("kind", "bool") == kind]
        def source(_, l=l, kind=kind):
            for e in l:
                files = [[os.path.join(base, p) for p in e[s]] for s in "ab"]
                for p in files[0] + files[1]:
                    if not os.path.isfile(p): raise SystemExit("ファイルが無い: " + p)
                ops = ("split",) if kind == "split" else tuple(e.get("ops", BOOL))
                if kind != "split" and not set(ops) <= set(BOOL): raise SystemExit("知らない演算: %s" % (ops,))
                yield dict(name=str(e["name"]), ops=ops, make=lambda m, files=files: files)
        if l: out.append(Family("custom-" + kind, {"bool": "持ち込み（2 立体）", "many": "持ち込み（まとめ）", "split": "持ち込み（切断）"}[kind], kind, len(l), "利用者のファイル", source))
    return out


def digest(path):
    """of what a STEP file says, without its header (names, dates)"""
    b = open(path, "rb").read(); i = b.find(b"DATA;"); return hashlib.sha256(b[max(i, 0):]).hexdigest()[:16]


def box_of(maker, path):
    """the box in metres. By this kernel's reader; a file it does not read stays in the comparison (it counts as no answer of that kernel), with the box of the points in its text"""
    try: return maker.info(path)["box"]
    except ValueError:
        b = open(path, "rb").read(); c = list(zip(*[[float(x) for x in m] for m in re.findall(rb"CARTESIAN_POINT\s*\(\s*'[^']*'\s*,\s*\(([^,()]+),([^,()]+),([^,()]+)\)", b)]))
        if not c: raise
        u = 0.0254 if re.search(rb"'INCH'", b, re.I) else 1e-3 if re.search(rb"SI_UNIT\s*\(\s*\.MILLI\.\s*,\s*\.METRE\.", b) else 1.0; return [u * min(x) for x in c] + [u * max(x) for x in c]


def prepare(families, count, maker, say=lambda s: print(s, flush=True)):
    """-> (family records, problem records, {problem id: (a, b)}). count(family) -> how many input sets, None: all"""
    F, P, files = [], [], {}; infos = {}
    for fam in families:
        l = sorted(fam.source(None), key=lambda s: order(fam.id + "/" + s["name"])); n = count(fam); left = []; took = 0
        for s in l:
            if n is not None and took >= n: break
            try:
                a, b = s["make"](maker); sheet = s["sheet"](maker, a) if s.get("sheet") else None
                for p in a + ([] if fam.kind == "split" else b): p in infos or infos.__setitem__(p, box_of(maker, p))
            except (ValueError, subprocess.TimeoutExpired) as e: left.append("%s: %s" % (s["name"], str(e)[:100])); continue
            took += 1; d = [[digest(p) for p in l2] for l2 in (a, b)]
            for op in s["ops"]:
                i = "%s/%s/%s" % (fam.id, s["name"], op); files[i] = (a, b)
                P.append(dict(type="problem", id=i, family=fam.id, kind=fam.kind, op=op, name=s["name"], note=s.get("note"), faces=s.get("faces"), free=s.get("free"), inputs=d, boxes_a=[infos[p] for p in a], boxes_b=[infos[p] for p in b if p in infos], expected=(s.get("expected") or {}).get(op), sheet=sheet))
        F.append(dict(type="family", id=fam.id, label=fam.label, kind=fam.kind, note=fam.note, picked=took, available=len(l), left_out=left)); say("  %s: %d / %d%s" % (fam.label, took, len(l), "（作れなかった %d）" % len(left) if left else ""))
    return F, P, files
