#!/usr/bin/env python3
"""The comparison of kernels (tools/compare) with kernels that are made up: python tests/compare/test_compare.py
GK_COMPARE_LIVE=ek,occt,rhino: the contract on these real kernels too (they have to be usable)."""
import subprocess, json, math, os, random, re, sys, tempfile, time, unittest
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from compare import baseline, judge, kernels, problems, reads, records, report, runner, sheets, triangles  # noqa: E402
from compare.kernels.base import KINDS, STATUSES, PipeKernel  # noqa: E402


class Fake(PipeKernel):
    settings = {"tolerance": "none"}
    def __init__(self, id, mode="good", family=None): super().__init__(); self.id = self.label = id; self.mode = mode; self.family = family or id
    def command(self): return [sys.executable, os.path.join(HERE, "fake_worker.py"), self.mode]


class Bench:
    """two boxes, three operations, some fake kernels, in a folder of its own"""
    def __init__(self, folder, *K, b=(.5, .5, .5, 1.5, 1.5, 1.5), ops=("union", "intersection", "difference"), kind="bool", expected=None, id="t"):
        self.dir = folder; self.path = os.path.join(folder, id + ".jsonl"); self.K = {k.id: k for k in K}; boxes = [[0, 0, 0, 1, 1, 1], list(b)]; f = []
        for n, x in zip("ab", boxes):
            p = os.path.join(folder, n + ".json"); f.append([p]); open(p, "w").write(json.dumps([x]))
        self.P = [dict(type="problem", id="fam/x/" + o, family="fam", kind=kind, op=o, name="x", inputs=[["1"], ["2"]], boxes_a=boxes[:1], boxes_b=boxes[1:], expected=(expected or {}).get(o), sheet=None) for o in ops]; self.files = {p["id"]: f for p in self.P}
        if not os.path.exists(self.path):
            S = dict(set="quick", reps=1, slow=1, limit=1, points=2000, concurrency=1)
            records.append(self.path, dict(type="run", schema=1, id=id, started="2026-01-01T00:00:00", settings=S, machine={"cpu": "x", "threads": 1, "os": "y"}, load_before=0.0), dict(type="family", id="fam", label="fam", note="", kind=kind, picked=1, available=1, left_out=[]), *self.P)
            for k in K: h = k.start(); records.append(self.path, dict(type="kernel", id=k.id, label=k.label, family=k.family, version=h["version"], kinds=h["kinds"], settings=k.settings))

    def run(self, limit=1.0, settle=True, reader=None):
        D = records.load(self.path)
        try:
            runner.measure(self.path, self.P, self.files, self.K, D, 1, 1, limit, self.dir, say=lambda s: None, reader=reader)
            if settle: runner.settle(self.path, self.P, self.files, self.K, D, 2000, 10, self.dir, say=lambda s: None)
        finally:
            for k in self.K.values(): k.stop()
        return records.load(self.path)


class Base(unittest.TestCase):
    def setUp(self): t = tempfile.TemporaryDirectory(); self.addCleanup(t.cleanup); self.dir = t.name
    def verdict(self, D, op, k): return D["verdicts"]["fam/x/" + op]["kernels"][k]


class Contract(Base):
    def check(self, r):
        self.assertIn(r["status"], STATUSES)
        if r["status"] in ("solved", "empty"):
            for f in ("op_ms", "checked_ms", "read_ms", "volume"): self.assertGreaterEqual(r[f], 0, f)
            self.assertGreaterEqual(r["checked_ms"], r["op_ms"]); self.assertIsInstance(r["part_volumes"], list); self.assertTrue(r["closed"]); self.assertTrue(r["input_volumes"])

    def test_answers(self):
        D = Bench(self.dir, Fake("p")).run()
        for r in D["results"].values(): self.check(r)
        self.assertAlmostEqual(D["results"]["fam/x/union", "p"]["volume"], 1.875)

    def test_time_limit_and_crash_stay_with_one_operation(self):
        D = Bench(self.dir, Fake("h", "hang"), Fake("c", "crash"), Fake("g")).run(); st = {k: r["status"] for k, r in D["results"].items()}
        self.assertEqual(st["fam/x/union", "h"], "timeout"); self.assertEqual(st["fam/x/union", "c"], "crash"); self.assertEqual(D["results"]["fam/x/union", "h"]["phase"], "op"); self.assertIn("read_ms", D["results"]["fam/x/union", "h"])
        for op in ("intersection", "difference"):
            for k in "hcg": self.assertEqual(st["fam/x/" + op, k], "solved")

    def test_a_request_that_was_never_taken_up_is_asked_again(self):
        r = Bench(self.dir, Fake("l", "lost"), Fake("g")).run()["results"]["fam/x/union", "l"]; self.assertEqual(r["status"], "solved"); self.assertTrue(r["asked_twice"])

    def test_waits_for_a_quiet_machine_and_measures_again(self):
        look = iter([.5, .05, .05, .05]); c = records.Calm(1, look=lambda: next(look), say=lambda *a, **k: None); time.sleep, old = (lambda s: None), time.sleep
        try: self.assertTrue(c.wait())
        finally: time.sleep = old
        self.assertFalse(records.Calm(0, look=lambda: .9, say=lambda *a, **k: None).wait())
        b = Bench(self.dir, Fake("p"), ops=("union",)); D = records.load(b.path); asked = []; b.K["p"].request, real = (lambda q, l: asked.append(1) or real(q, l)), b.K["p"].request
        class Busy: BUSY = -1; wait = staticmethod(lambda: True)
        try: runner.measure(b.path, b.P, b.files, b.K, D, 1, 1, 5, self.dir, say=lambda s: None, calm=Busy)
        finally: b.K["p"].stop()
        self.assertEqual(len(asked), 2); r = records.load(b.path)["results"]["fam/x/union", "p"]; self.assertTrue(r["measured_twice"]); self.assertEqual(r["status"], "solved")

    def test_unsupported_is_no_failure(self):
        D = Bench(self.dir, Fake("p"), kind="split", ops=("split",)).run(); r = D["results"]["fam/x/split", "p"]; self.assertEqual(r["status"], "unsupported"); self.assertEqual(report.outcome(r, None), "unsupported")

    def test_goes_on_where_it_stopped(self):
        B = Bench(self.dir, Fake("p")); B.P, whole = B.P[:1], B.P; B.run(); B.P = whole
        with open(B.path, "ab") as f: f.write(b'{"type":"result","prob')  # (stopped while it wrote)
        records.load(B.path); records.mend(B.path); B.K = {"p": Fake("p")}; B.run(); L = [json.loads(l) for l in open(B.path, encoding="utf-8")]
        self.assertEqual([r["problem"] for r in L if r["type"] == "result"], [p["id"] for p in whole])

    def test_registry(self):
        for n in kernels.REGISTRY:
            k = kernels.make(n); ok, why = k.probe(); self.assertTrue(ok or why); self.assertTrue(k.id and k.label and k.family and k.settings)
        for bad in ("nix", "occt@1"): self.assertRaises(SystemExit, kernels.make, bad)
        for bad in ("ek@--output=x", "ek@a b", "ek@;x"): self.assertRaises(ValueError, kernels.make, bad)

    @unittest.skipUnless(os.environ.get("GK_COMPARE_LIVE"), "GK_COMPARE_LIVE is not set")
    def test_live(self):
        m = problems.Maker(self.dir); self.addCleanup(m.stop); fam = [f for f in problems.FAMILIES if f.id in ("known",)]; _, P, files = problems.prepare(fam, lambda f: None, m, say=lambda s: None); out = os.path.join(self.dir, "o.step")
        for n in os.environ["GK_COMPARE_LIVE"].split(","):
            k = kernels.make(n)
            try:
                self.assertTrue(set(k.start()["kinds"]) <= set(KINDS))
                for p in P:
                    a, b = files[p["id"]]; r = k.request(dict(cmd="run", id="1", kind=p["kind"], op=p["op"], a=a, b=b, reps=1, slow=1, out=out), 30)
                    with self.subTest(kernel=n, problem=p["id"]):
                        self.check(r)
                        if r["status"] in ("solved", "empty"): self.assertEqual(judge.first(p, {n: r}, {n: n})[0][n]["verdict"], "right", r)
            finally: k.stop()


class Judge(Base):
    def test_two_families_agree(self):
        D = Bench(self.dir, Fake("p"), Fake("q")).run(); v = self.verdict(D, "union", "p"); self.assertEqual((v["verdict"], v["basis"]), ("right", "agree"))

    def test_two_versions_are_one_opinion(self):
        D = Bench(self.dir, Fake("p", family="f"), Fake("q", family="f")).run(); self.assertEqual(self.verdict(D, "union", "p")["basis"], "points")

    def test_points_find_the_wrong_one_even_against_a_majority(self):
        D = Bench(self.dir, Fake("p", "wrong"), Fake("q", "wrong"), Fake("r")).run(); w = self.verdict(D, "intersection", "p"); self.assertEqual(w["basis"], "agree")
        D = Bench(self.dir, Fake("p", "wrong", "f"), Fake("q", "wrong", "f"), Fake("r"), id="u").run()
        self.assertEqual([self.verdict(D, "union", k)["verdict"] for k in "pqr"], ["wrong", "wrong", "right"])

    def test_formula(self):
        D = Bench(self.dir, Fake("p", "wrong"), ops=("union",), expected={"union": {"volume": 1.875, "solids": 1}}).run(); v = self.verdict(D, "union", "p"); self.assertEqual((v["verdict"], v["basis"]), ("wrong", "formula"))

    def test_nothing_back_where_nothing_is_right(self):
        p, R = self.hand(a=0.0, b=0.0); R["c"] = dict(status="refused", nothing=True); V, _ = judge.first(p, R, dict(a="a", b="b", c="c")); self.assertEqual(judge.silent(p, R, V), ["c"]); self.assertEqual(report.outcome(R["c"], None, True), "silent")
        p, R = self.hand(a=.5, b=.5); R["c"] = dict(status="refused", nothing=True); V, _ = judge.first(p, R, dict(a="a", b="b", c="c")); self.assertEqual(judge.silent(p, R, V), [])

    def hand(self, **K):
        p = dict(id="h", kind="bool", op="intersection", boxes_a=[[0, 0, 0, 1, 1, 1]], boxes_b=[[0, 0, 0, 1, 1, 1]], sheet=None); return p, {k: dict(status="solved", volume=v, part_volumes=[v], input_volumes=[1.0, 1.0], solids=1) for k, v in K.items()}

    def test_a_difference_too_small_for_the_points_is_not_decided(self):
        p, R = self.hand(a=.5, b=.504); V, more = judge.first(p, R, dict(a="a", b="b")); self.assertTrue(more); pts = judge.points(p, 100); s = "".join("1" if all(0 < x < 1 for x in q) else "0" for q in pts)
        C = {k: dict(status="ok", inputs=[s, s], parts=[s]) for k in "ab"}; V = judge.by_points(p, R, C, pts); self.assertEqual({v["verdict"] for v in V.values()}, {"undecided"})

    def test_operands_read_differently_are_not_decided(self):
        p, R = self.hand(a=.5, b=.7); pts = judge.points(p, 500); n = len(pts); C = dict(a=dict(status="ok", inputs=["1" * n] * 2, parts=["1" * n]), b=dict(status="ok", inputs=["0" * n] * 2, parts=["0" * n]))
        self.assertEqual({v["verdict"] for v in judge.by_points(p, R, C, pts).values()}, {"undecided"})

    def test_the_triangles_tell_the_points_on_which_the_kernels_do_not_agree(self):
        p, R = self.hand(a=.5, b=.9); p["boxes_b"] = [[0, 0, 0, .5, 1, 1]]; pts = judge.points(p, 1500); f = lambda g: "".join("1" if g(x) else "0" for x in pts); A = f(lambda x: all(0 < c < 1 for c in x)); B = f(lambda x: all(0 < c < 1 for c in x) and x[0] < .5); bad = f(lambda x: all(0 < c < 1 for c in x) and x[0] < .9)
        C = dict(a=dict(status="ok", inputs=[A, B], parts=[B]), b=dict(status="ok", inputs=[A, bad], parts=[bad])); asked = []
        def turns(q): asked.append(len(q)); at = [pts.index(x) for x in q]; return ["".join(s[i] for i in at) for s in (A, B)]
        V = judge.by_points(p, R, C, pts, turns); self.assertEqual((V["a"]["verdict"], V["b"]["verdict"]), ("right", "wrong"), V); self.assertEqual(asked, [sum(x != y for x, y in zip(B, bad))])
        self.assertEqual({v["verdict"] for v in judge.by_points(p, R, C, pts, lambda q: ["?" * len(q)] * 2).values()}, {"undecided"}); self.assertEqual({v["verdict"] for v in judge.by_points(p, R, C, pts, lambda q: None).values()}, {"undecided"})

    def test_a_kernel_that_misreads_an_operand(self):
        F = dict(a="a", b="b", c="c"); T = [dict(volume=1.0, slack=.001), dict(volume=1.0, slack=.001)]
        p, R = self.hand(a=.5, b=.5, c=.49); R["c"]["input_volumes"] = [.98, 1.0]; self.assertTrue(judge.reads_differ(R)); off = judge.misread(R, F, T); self.assertEqual(list(off), ["c"])
        V, more = judge.first(p, R, F, off); self.assertFalse(more); self.assertEqual([(V[k]["verdict"], V[k]["basis"]) for k in "abc"], [("right", "agree")] * 2 + [("wrong", "reading")]); self.assertTrue(judge.first(p, R, F)[1])
        R["c"].update(volume=.5, part_volumes=[.5]); V, _ = judge.first(p, R, F, off); self.assertEqual(V["c"]["verdict"], "right")  # (the answer does not hang on what was misread)
        for r in R.values(): r["input_volumes"] = [.98, 1.0]
        self.assertEqual(judge.misread(R, F, T), {})  # (nobody reads as the triangles do: they may be wrong)
        p, R = self.hand(a=.5, b=.49); R["b"]["input_volumes"] = [.98, 1.0]; self.assertTrue(judge.first(p, R, F, judge.misread(R, F, T))[1])  # (one opinion alone settles nothing)
        self.assertEqual(judge.misread(R, F, [dict(error="x")] * 2), {}); self.assertEqual(judge.misread(R, F, None), {})

    def test_an_answer_whose_file_is_another_solid(self):
        class R:  # (what reads.Reader does, without OCCT)
            def __init__(s, off): s.off = off
            def ask(s, f, v, i): return dict(solids=1, sound=True, volume=v * s.off, told=v) if os.path.exists(f) else dict(error="no file", told=v)
        B = Bench(self.dir, Fake("p", "file"), Fake("q")); D = B.run(reader=R(.5)); self.assertEqual([(D["results"]["fam/x/union", k].get("reads"), self.verdict(D, "union", k)["verdict"]) for k in "pq"], [("volume", "misread"), (None, "right")]); self.assertEqual(self.verdict(D, "union", "p")["was"], "right")
        self.assertEqual([f for f in os.listdir(self.dir) if f.startswith("answers")], []); self.assertEqual(self.verdict(Bench(self.dir, Fake("p", "file"), Fake("q"), id="u").run(reader=R(1)), "union", "p")["verdict"], "right")
        self.assertEqual(judge.filed(dict(p=dict(reads="broken")), dict(p=dict(verdict="wrong")))["p"]["verdict"], "wrong")

    def test_read_as_meant_by_the_triangles_only(self):
        r = lambda v, t=None, sound=True: dict(dict(solids=1, sound=sound, volume=v, told=1.0), **({} if t is None else dict(triangles=t)))
        self.assertEqual([(reads.said(x), reads.barely(x)) for x in (r(1.0), r(1.01, 1.0005), r(1.01, 1.002), r(1.01), r(1.0005), r(1.01, 1.0, False))], [("ok", False), ("ok", True), ("volume", False), ("volume", False), ("volume", False), ("unsound", False)])

    def test_reading_a_file(self):
        py = kernels.make("occt").python()
        if not os.path.exists(py): self.skipTest("no OCCT")
        p = os.path.join(self.dir, "box.step"); code = "import sys; from OCP.STEPControl import *; from OCP.BRepPrimAPI import *; w=STEPControl_Writer(); w.Transfer(BRepPrimAPI_MakeBox(1.,2.,3.).Shape(),STEPControl_AsIs); w.Write(sys.argv[1])"; subprocess.run([py, "-I", "-c", code, p], check=True, capture_output=True)
        r = reads.Reader(py)
        try: self.assertEqual([reads.said(r.ask(f, v)) for f, v in ((p, 6.0), (p, 6.1), (__file__, 6.0))], ["ok", "volume", "no solid"])
        finally: r.stop()

    def test_points_not_told_count_for_nothing(self):
        p, R = self.hand(a=.5); pts = judge.points(p, 500); n = len(pts); C = dict(a=dict(status="ok", inputs=["?" * n] * 2, parts=["?" * n])); self.assertEqual(judge.by_points(p, R, C, pts)["a"]["verdict"], "undecided")

    def test_split_by_the_side_of_the_sheet(self):
        s = sheets.through([0, 0, 0, 1, 1, 1], "wave", "x"); p = dict(id="s", kind="split", op="split", boxes_a=[[0, 0, 0, 1, 1, 1]], boxes_b=[], sheet=s); pts = judge.points(p, 3000); box = [all(0 < x < 1 for x in q) for q in pts]; sd = [sheets.side(s, q) for q in pts]; f = lambda g: "".join("1" if g(i) else "0" for i in range(len(pts)))
        good = [f(lambda i: box[i] and sd[i] > 0), f(lambda i: box[i] and sd[i] <= 0)]; bent = [f(lambda i: box[i] and pts[i][0] > .5), f(lambda i: box[i] and pts[i][0] <= .5)]; v = sum(c == "1" for c in good[0]) / sum(box); mk = lambda x: dict(status="solved", volume=1.0, part_volumes=[x, 1 - x], input_volumes=[1.0], solids=2)
        V = judge.by_points(p, dict(a=mk(v), b=mk(.5 if abs(v - .5) > .02 else .45)), dict(a=dict(status="ok", inputs=[f(lambda i: box[i])], parts=good), b=dict(status="ok", inputs=[f(lambda i: box[i])], parts=bent)), pts); self.assertEqual((V["a"]["verdict"], V["b"]["verdict"]), ("right", "wrong"), V)


class Sheets(Base):
    def test_basis(self):
        for t in [i / 37 for i in range(38)]:
            i, b = sheets.basis(t); self.assertAlmostEqual(sum(b), 1); self.assertAlmostEqual(sum(x * sheets.GREV[i + k] for k, x in enumerate(b)), t)  # (so x and y of the surface are even in u and v)

    def test_step(self):
        for shape in ("plane", "wave"):
            for unit in (1.0, .001, .0254):
                p = os.path.join(self.dir, "%s%g.step" % (shape, unit)); sheets.write(sheets.through([0, 0, 0, 1, 2, 3], shape, "s"), p, unit); t = open(p).read(); ids = {int(x) for x in re.findall(r"^#(\d+)=", t, re.M)}; self.assertEqual({int(x) for x in re.findall(r"#(\d+)", t)}, ids); self.assertEqual(t.count("("), t.count(")")); self.assertNotRegex(t, r"[(,]-?\d+[Ee]")


class Families(Base):
    def test_names_and_choice(self):
        self.assertEqual(len({f.id for f in problems.FAMILIES}), len(problems.FAMILIES))
        for f in problems.FAMILIES: l = [s["name"] for s in f.source(None)]; self.assertEqual(len(l), len(set(l)), f.id); self.assertIn(f.kind, KINDS); self.assertGreaterEqual(len(l), f.quick)

    def test_known_volumes_add_up(self):
        for s in problems.known(None):
            e = {o: x["volume"] for o, x in s["expected"].items()}; self.assertGreaterEqual(e["union"] + 1e-15, e["difference"] + e["intersection"], s["name"])

    def test_custom(self):
        for n in "ab": open(os.path.join(self.dir, n + ".step"), "w").close()
        p = os.path.join(self.dir, "p.json"); json.dump([dict(name="m", a=["a.step"], b=["b.step"], ops=["union"])], open(p, "w")); f, = problems.custom(p); s, = f.source(None); self.assertEqual((s["ops"], f.kind), (("union",), "bool"))


class Before(Base):
    def test_lost_wrong_slower(self):
        old = Bench(self.dir, Fake("p"), Fake("q"), id="old").run(); path = Bench(self.dir, Fake("p"), Fake("q", "refuse"), id="new"); new = path.run(); r = new["results"]["fam/x/difference", "p"]; r["op_ms"] = 9.0; c = baseline.compare(old, new)
        self.assertEqual([x["problem"] for x in c["kernels"]["q"]["lost"]], ["fam/x/union"]); self.assertEqual([x["problem"] for x in c["kernels"]["p"]["slower"]], ["fam/x/difference"]); self.assertTrue(baseline.alarm(c)); self.assertFalse(baseline.alarm(baseline.compare(old, old)))
        old["problems"]["fam/x/union"]["inputs"] = [["9"], ["2"]]; self.assertEqual(baseline.compare(old, new)["other_inputs"], 1)


class Report(Base):
    def test_one_file_nothing_from_outside_and_no_markup_out_of_the_records(self):
        D = Bench(self.dir, *[Fake("k%d" % i, "refuse" if i == 1 else "good") for i in range(10)]).run(); h = report.html(D, baseline.compare(D, D)); self.assertEqual(h, report.html(records.load(os.path.join(self.dir, "t.jsonl")), baseline.compare(D, D)))
        self.assertNotIn("<img", h); self.assertIn("\\u003cimg", h); self.assertNotRegex(h, r"(src|href)\s*=\s*[\"']"); self.assertEqual(set(re.findall(r"https?://[^\"' )]+", h)), {"http://www.w3.org/2000/svg"}); self.assertNotIn(self.dir.replace("\\", "\\\\"), h); self.assertIn("default-src 'none'", h)
        d = json.loads(re.search(r'id="data">(.*?)</script>', h, re.S).group(1)); self.assertEqual(len(d["kernels"]), 10); self.assertEqual(d["rows"][0]["r"]["k1"]["o"], "refused"); self.assertEqual({x["o"] for x in d["rows"][1]["r"].values()}, {"right"})

    def test_every_status_has_an_outcome(self):
        for s in STATUSES: self.assertIn(report.outcome(dict(status=s), None), [o[0] for o in report.OUTCOMES])


if __name__ == "__main__": unittest.main(verbosity=1, warnings="ignore")
