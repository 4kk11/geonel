#!/usr/bin/env python3
"""compare.py - the fast engine (geonel), Rhino 8 and OCCT on the same inputs, one operation at a time (docs/COMPARE.md).

  python tools/compare/compare.py run [--set quick|full] [--kernels ek,rhino,occt] [--id NAME] [--baseline FILE|none]
        [--families a,b] [--limit-each N] [--problems my.json] [--reps 3] [--slow 1] [--limit 30] [--points 4000]
        makes the inputs, measures, judges, writes build/compare/<id>.jsonl and <id>.html. Started again with the same
        --id it goes on where it was stopped. ek@<git ref>: an older version of this kernel beside the present one
  python tools/compare/compare.py report <records.jsonl> [--baseline FILE] [--out FILE]      the report again, nothing is measured
  python tools/compare/compare.py diff <old.jsonl> <new.jsonl>      what changed; exit code 1: something is lost, slower or wrong
  python tools/compare/compare.py rejudge <old.jsonl[.gz]> <new.jsonl> [--problems my.json] [--kernels ek@<ref>,occt]      the verdicts again, nothing is measured
  python tools/compare/compare.py list                              the kernels (usable or not) and the families
  python tools/compare/compare.py setup-occt                        the Python environment of OCCT (needs uv; downloads about 200 MB)
"""
import argparse, gzip, json, os, re, shutil, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from compare import baseline, kernels, paths, problems, reads, records, report, runner, triangles  # noqa: E402

BASE = os.path.join(paths.RECORDS, "baseline_%s.jsonl")


def cmd_run(a):
    if not re.fullmatch(r"[0-9A-Za-z][0-9A-Za-z._-]{0,60}", a.id or "x"): raise SystemExit("--id は英数字と . _ - だけ")
    os.makedirs(paths.WORK, exist_ok=True); a.id = a.id or "%s_%s" % (a.set, time.strftime("%Y%m%d")); path = os.path.join(paths.WORK, a.id + ".jsonl")
    settings = dict(set=a.set, families=a.families, limit_each=a.limit_each, problems=os.path.basename(a.problems) if a.problems else None, reps=a.reps, slow=a.slow, limit=a.limit, points=a.points, concurrency=1)
    K = {}
    for n in a.kernels.split(","):
        k = kernels.make(n); ok, why = k.probe()
        if ok: K[k.id] = k
        else: print("%s は使えない（飛ばす）: %s" % (n, why))
    if not K: raise SystemExit("使えるカーネルが無い")
    fams = problems.custom(a.problems) if a.problems else problems.FAMILIES
    if a.families:
        want = a.families.split(","); miss = set(want) - {f.id for f in fams}
        if miss: raise SystemExit("知らない種類: " + ", ".join(sorted(miss)))
        fams = [f for f in fams if f.id in want]
    count = lambda f: a.limit_each if a.limit_each is not None else f.quick if a.set == "quick" else None
    if os.path.exists(path):
        records.mend(path); D = records.load(path)
        if D["run"]["settings"] != settings: raise SystemExit("%s には別の条件の記録がある。--id で別の名前にする" % os.path.basename(path))
        print("続きから: 記録 %d" % len(D["results"]))
    print("入力を用意する"); m = problems.Maker()
    try: F, P, files = problems.prepare(fams, count, m)
    finally: m.stop()
    calm = records.Calm(a.wait) if a.wait else None; T = triangles.Triangles(kernels.make("occt").python()); X = reads.Reader(T.python) if os.path.exists(kernels.make("occt").python()) else None
    if calm: calm.wait()
    if not os.path.exists(path):
        load = records.load_now(); records.append(path, dict(type="run", schema=records.SCHEMA, id=a.id, started=runner.stamp(), settings=settings, machine=records.machine(), load_before=load), *F, *P)
        if load is not None and load > .15: print("注意: 始める前から機械が忙しい（%d%%）。時間は乱れる（記録に残す）" % round(100 * load))
    D = records.load(path)
    for p in P:
        q = D["problems"].get(p["id"])
        if q is None or q["inputs"] != p["inputs"]: raise SystemExit("入力が前の記録と違う（%s）。--id で別の名前にする" % p["id"])
    try:
        for i, k in list(K.items()):
            print("%s を始める" % k.label)
            try: h = k.start()
            except RuntimeError as e: print("  使えない: %s" % e); k.stop(); del K[i]; continue
            q = D["kernels"].get(i)
            if q and q["version"] != h["version"]: raise SystemExit("%s の版が前の記録と違う（%s → %s）。--id で別の名前にする" % (i, q["version"], h["version"]))
            if not q: records.append(path, dict(type="kernel", id=i, label=k.label, family=k.family, version=h["version"], kinds=h["kinds"], settings=k.settings))
        D = records.load(path); print("測る（1 つずつ。問題 %d × カーネル %d）" % (len(P), len(K))); gone = runner.measure(path, P, files, K, D, a.reps, a.slow, a.limit, paths.WORK, calm=calm, reader=X)
        print("判定する"); runner.settle(path, P, files, {k: v for k, v in K.items() if k not in gone}, D, a.points, max(a.limit, 60), paths.WORK, triangles=T)
    finally:
        T.stop(); X and X.stop()
        for k in K.values(): k.stop()
    base = a.baseline or (BASE % a.set if not a.problems else "none"); finish(path, base, path[:-6] + ".html")


def finish(path, base, out):
    D = records.load(path); B = None
    if base and base != "none" and os.path.exists(base) and os.path.abspath(base) != os.path.abspath(path): B = baseline.compare(records.load(base), D)
    with open(out, "w", encoding="utf-8", newline="\n") as f: f.write(report.html(D, B))
    print(runner.table(D)); told(B); print("記録: %s\nレポート: %s" % (path, out))


def told(B):
    if not B: return
    print("前の版（%s）との比較、共通の問題 %d" % (B["old"], B["common"]))
    for w in B["warnings"]: print("  注意: " + w)
    for k, c in B["kernels"].items(): print("  %s: 解けなくなった %d、解けるようになった %d、新しい誤り %d、遅くなった %d、速くなった %d、体積が動いた %d、時間の比の中央値 %s" % (k, *[len(c[x]) for x in ("lost", "gained", "wrong", "slower", "faster", "moved")], "%.2f" % c["ratio"] if c["ratio"] else "-"))


class Same:
    """where points lie, asked of a kernel only if it still gives the answer that is in the record"""
    def __init__(self, k, i, D, names): self.ask = k.request; self.i = i; self.D = D; self.names = names; self.out = os.path.join(paths.WORK, "again_%s_%d.step" % (i.replace("@", "_"), os.getpid()))
    def __call__(self, q, limit):
        p = self.names[q["op"], tuple(q["a"]), tuple(q["b"])]; w = self.D["results"].get((p, self.i)); r = self.ask(dict(q, cmd="run", reps=1, slow=0, out=self.out), limit)
        if os.path.exists(self.out): os.remove(self.out)
        if w is None or r.get("status") != w["status"] or abs((r.get("volume") or 0) - (w.get("volume") or 0)) > 1e-7 * sum(x for x in w.get("input_volumes") or [1] if x): print("%s は %s で記録と違う答えを出す。点を聞かない" % (self.i, p)); return dict(status="another answer")
        return self.ask(q, limit)


def cmd_rejudge(a):
    """the verdicts of a record once more, by the judge as it is now. Nothing is measured; the results stay as they are. A kernel is made anew only to tell
    where points lie: `ek@<commit of the record>` stands for every kernel of its family that gave the same volume"""
    old = gzip.open(a.old, "rt", encoding="utf-8").read() if a.old.endswith(".gz") else open(a.old, encoding="utf-8").read(); assert not os.path.exists(a.new), a.new + " is there"
    with open(a.new, "w", encoding="utf-8") as f: f.writelines(l + "\n" for l in old.split("\n") if l.strip() and json.loads(l)["type"] != "verdict")
    was = {}
    for l in old.split("\n"):
        if l.strip() and json.loads(l)["type"] == "verdict": v = json.loads(l); was[v["problem"]] = v
    D = records.load(a.new); fams = [f for f in (problems.custom(a.problems) if a.problems else problems.FAMILIES) if f.id in D["families"]]; m = problems.Maker(); settings = D["run"]["settings"]
    try: _, P, files = problems.prepare(fams, lambda f: settings["limit_each"] if settings["limit_each"] is not None else f.quick if settings["set"] == "quick" else None, m)
    finally: m.stop()
    P = [p for p in P if p["id"] in D["problems"]]; print("問題 %d（記録 %d）" % (len(P), len(D["problems"])))
    for p in P:
        if D["problems"][p["id"]]["inputs"] != p["inputs"]: raise SystemExit("入力が記録と違う: " + p["id"])
    K = {}; T = triangles.Triangles(kernels.make("occt").python())
    try:
        for n in a.kernels.split(","): k = kernels.make(n); k.id = n.split("@")[0]; k.start(); K[k.id] = k
        for i, k in K.items(): k.request = Same(k, i, D, {(p["op"], tuple(files[p["id"]][0]), tuple(files[p["id"]][1])): p["id"] for p in P})
        runner.settle(a.new, P, files, K, D, settings["points"], 60, paths.WORK, triangles=T)
    finally:
        T.stop()
        for k in K.values(): k.stop()
    told = lambda v, k: (v["kernels"].get(k) or {}).get("verdict"); n = 0
    for p in P:
        for k in D["kernels"]:
            x, y = told(was[p["id"]], k), told(D["verdicts"][p["id"]], k)
            if x != y: n += 1; print("変わった %s %s: %s -> %s（%s）" % (p["id"], k, x, y, D["verdicts"][p["id"]]["kernels"][k].get("why") or D["verdicts"][p["id"]]["kernels"][k].get("basis")))
        if D["verdicts"][p["id"]].get("misread"): print("読み違い %s: %s" % (p["id"], D["verdicts"][p["id"]]["misread"]))
    print("判定が変わったもの %d" % n)


def cmd_diff(a):
    B = baseline.compare(records.load(a.old), records.load(a.new)); told(B)
    for k, c in B["kernels"].items():
        for w, l in (("解けなくなった", c["lost"]), ("新しい誤り", c["wrong"]), ("遅くなった", c["slower"])):
            for r in l[:20]: print("  %s %s: %s" % (k, w, r["problem"]) + (" %.2f → %.2f ms" % (r["was"], r["now"]) if "was" in r else ""))
    return 1 if baseline.alarm(B) else 0


def cmd_list(_):
    for n in kernels.REGISTRY: k = kernels.make(n); ok, why = k.probe(); print("%-8s %-10s %s" % (n, k.label, "使える" if ok else "使えない: " + why))
    for f in problems.FAMILIES: print("%-10s %-24s 抜き取り %2d / 全部 %d（入力の組）  %s" % (f.id, f.label, f.quick, sum(1 for _ in f.source(None)), f.note))


def cmd_setup(_):
    uv = shutil.which("uv"); env = os.path.join(paths.HOME, "occt-venv"); k = kernels.make("occt")
    if not uv: raise SystemExit("uv が PATH に無い")
    if not os.path.exists(k.python()): subprocess.run([uv, "venv", "--python", "3.12", env], check=True)
    subprocess.run([uv, "pip", "install", "--python", k.python(), "--only-binary", ":all:", "--require-hashes", "-r", os.path.join(paths.HERE, "requirements-occt.txt")], check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); s = ap.add_subparsers(dest="cmd", required=True); r = s.add_parser("run")
    r.add_argument("--set", choices=("quick", "full"), default="quick"); r.add_argument("--kernels", default=",".join(kernels.DEFAULT)); r.add_argument("--id"); r.add_argument("--baseline"); r.add_argument("--families"); r.add_argument("--limit-each", type=int); r.add_argument("--problems")
    r.add_argument("--reps", type=int, default=3); r.add_argument("--slow", type=float, default=1.0); r.add_argument("--limit", type=float, default=30.0); r.add_argument("--points", type=int, default=4000); r.add_argument("--wait", type=float, default=0, metavar="MINUTES", help="wait for a quiet machine, so long in all"); 
    r = s.add_parser("report"); r.add_argument("records"); r.add_argument("--baseline"); r.add_argument("--out"); r = s.add_parser("diff"); r.add_argument("old"); r.add_argument("new"); r = s.add_parser("rejudge"); r.add_argument("old"); r.add_argument("new"); r.add_argument("--problems"); r.add_argument("--kernels", default="ek,occt"); s.add_parser("list"); s.add_parser("setup-occt"); a = ap.parse_args()
    if a.cmd == "run": return cmd_run(a)
    if a.cmd == "report": return finish(a.records, a.baseline, a.out or os.path.splitext(a.records)[0] + ".html")
    return {"diff": cmd_diff, "rejudge": cmd_rejudge, "list": cmd_list, "setup-occt": cmd_setup}[a.cmd](a)


if __name__ == "__main__": sys.exit(main())
