#!/usr/bin/env python3
"""verify.py - the verification of a candidate version, in stages, with a last check that every stage ran.

The stages are those of the hand-made scripts of the versions up to 39 (../gk-r39/build/r39.sh, runall.sh, chk39.py,
cmp_records.py), which were outside git:

  build     make the suites (all of them, or those chosen from the changed files)
  suites    run them, P at a time; <suite>.log ends with "exit=<suite> <code> <seconds>"
  tb        the real-part corpus, the steps on B-reps of trimmed faces (tools/corpus/realcorpus_run.py kernel --stages tb)
  cmp       the records of `tb` against the base: keys, states, volumes and numbers of faces
  pairs     the Booleans of two solids of one file again (tools/tb/tb_bool_corpus.py replay): all, or a fixed sample
  tools     the Booleans of a part and a tool that bites into it again (tools/tb/tb_tool_corpus.py run): all, or a sample
  again     the operations that turned into a timeout in `pairs` / `tools`, one at a time (pairs: 150 s)
  diff      `pairs` and `tools` against the base: lost, newly solved, the volumes of what both solved (the records
            of the base may be the published ones, so the table of tools/tb/tb_shared_corpus.py diff is not made here)
  sanitize  ASan + UBSan on the seven suites of the trimmed B-reps
  stepout   the STEP files of the cuts and Booleans written again, compared byte by byte with the base's files
  check     every stage of the plan: did it run, is its line of results there, is anything lost (always the last)

  python tools/verify.py run --id 40 --mode quick --since <git ref of the base version> [--jobs 6] [--stages a,b]
  python tools/verify.py run --id 40 --mode full  --base-files ../gk-r39/build/realcorpus/tb_out_files
  python tools/verify.py check --id 40          only the last check, on what is in build/v40
  python tools/verify.py table [--md]           which suite takes in which header (from the #include lines)
  python tools/verify.py sample                 the fixed samples of `quick` and the time they took in the base
  python tools/verify.py plan --id 40 --mode quick --since <ref>    what would run, nothing is run
  python tools/verify.py selftest               the last check on made-up folders: a missing stage must be reported

quick (every candidate): the suites that take in a changed file, and the samples of `pairs` and `tools`; `tb` and `cmp`
are added when a changed header has "step" or "heal" in its name (the readers). full (before a version is published):
everything. The base is the published records in samples/realcorpus_v1_records unless --base / --base-* say otherwise.

Nothing of the corpus is run; this script only starts make, the suites and the tools of this repository (arguments as
lists, no shell). It never deletes: a file of an earlier run that is in the way is renamed to <name>.before-<time>.
"""
import argparse, collections, datetime, hashlib, json, os, re, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
WINDOWS = os.name == "nt"
SEED = "verify-v1"
RECORDS = os.path.join(ROOT, "samples", "realcorpus_v1_records")
STAGES = ["build", "suites", "tb", "cmp", "pairs", "tools", "again", "diff", "sanitize", "stepout"]
QUICK = ["build", "suites", "pairs", "tools", "again", "diff"]
SAN_SUITES = ["tests_nurbs_ssi", "tests_tb", "tests_tb_step", "tests_tb_tangent", "tests_tb_boolean", "tests_tb_any", "tests_tb_out"]
SAN_CXXFLAGS = "-std=c++17 -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=undefined -Iinclude"
SAN_EXTRA = "-DFLUSH_N=3 -DRANDOM_N=2 -DCHAIN_N=1 -DMULTI_N=2 -DSPHERE_N=2 -DAXES_N=2 -DCROSS_N=2 -DEQUAL_N=2 -DSPHCYL_N=2 -DTRIPLE_N=1 -DCONE_N=2 -DCONEPAIR_N=1 -DGENERIC_FAST"
# the sizes of the samples of `quick` (units: a pair of solids = 3 operations; a solid and a tool = 3 operations)
PAIR_SAMPLE = {"timeout": 4, "near": 6, "refused": 40, "overlap": 40, "solved": 60}
TOOL_SAMPLE = {"timeout": 4, "near": 5, "refused": 15, "solved_per_layer": 8}
NEAR = 60.0   # seconds on the clock of a solved operation from which it counts as "near the limit of 90 s"
OK, LOOK, FAILED, MISSING = "OK", "要確認", "失敗", "欠け"


def now(): return datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
def load(path): return [json.loads(l) for l in open(path, encoding="utf-8") if l.strip()]
def rel(p): return os.path.relpath(p, ROOT).replace("\\", "/")


def dump(path, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for r in rows: f.write(json.dumps(r) + "\n")


def aside(path):
    """a file or folder of an earlier run is renamed, never deleted"""
    if os.path.exists(path):
        os.replace(path, "%s.before-%s" % (path, datetime.datetime.now().strftime("%Y%m%d-%H%M%S")))


def exe(path): return path + ".exe" if WINDOWS and os.path.exists(path + ".exe") else path


# ---------------------------------------------------------------- the suites and what they take in

def makefile_suites():
    for line in open(os.path.join(ROOT, "Makefile"), encoding="utf-8"):
        if line.startswith("SUITES :="): return line.split(":=", 1)[1].split()
    sys.exit("Makefile: no line 'SUITES :='")


INCLUDE = re.compile(r'^\s*#\s*include\s*"([^"]+)"', re.M)


def closure(src):
    """every file of the repository that <src> takes in by #include "..." (itself too), as paths from the root"""
    seen, todo = set(), [src]
    while todo:
        p = todo.pop()
        if p in seen: continue
        seen.add(p)
        text = open(os.path.join(ROOT, p), encoding="utf-8", errors="replace").read()
        for inc in INCLUDE.findall(text):
            for base in (os.path.dirname(p), "include", "tests", "tools", "."):
                q = os.path.normpath(os.path.join(base, inc)).replace("\\", "/")
                if os.path.isfile(os.path.join(ROOT, q)): todo.append(q); break
    return seen


def suite_table():
    return {s: closure("tests/exact/%s.cpp" % s) for s in makefile_suites()}


def suites_for(changed, table):
    """the suites that take in one of the changed files; every suite when the Makefile changed"""
    changed = {c.replace("\\", "/") for c in changed}
    if "Makefile" in changed: return list(table), ["Makefile"]
    hit = [s for s, files in table.items() if files & changed]
    return hit, sorted(c for c in changed if any(c in files for files in table.values()))


def changed_since(ref):
    if not re.fullmatch(r"[A-Za-z0-9_./~^@-]+", ref) or ref.startswith("-"): sys.exit("--since: not a git ref: %r" % ref)
    out = set()
    for args in (["git", "diff", "--name-only", ref, "--"], ["git", "ls-files", "--others", "--exclude-standard"]):
        r = subprocess.run(args, cwd=ROOT, capture_output=True, text=True)
        if r.returncode != 0: sys.exit("git: %s" % r.stderr.strip())
        out |= {l.strip() for l in r.stdout.splitlines() if l.strip()}
    return sorted(out)


def suite_seconds():
    try: return {r["suite"]: r["seconds"] for r in json.load(open(os.path.join(ROOT, "dashboard", "tests.json"), encoding="utf-8"))["rows"]}
    except Exception: return {}


# ---------------------------------------------------------------- the fixed samples

def rank(kind, *key): return hashlib.sha256(("|".join([SEED, kind] + [str(k) for k in key])).encode()).hexdigest()


def pair_sample(base, sizes=PAIR_SAMPLE):
    """base: records of tb_bool_corpus.py (pairs). Returns (the records of the chosen pairs, a table of the classes)"""
    g = collections.OrderedDict()
    for r in base: g.setdefault((r["file"], r["k"], r["k2"]), []).append(r)
    cls = {}
    for key, ops in g.items():
        st = {o["status"] for o in ops}; inter = next((o for o in ops if str(o["op"]) in ("1", "intersection")), None)
        if "timeout" in st: c = "timeout"
        elif any(o["status"] == "solved" and (o.get("wall") or 0) >= NEAR for o in ops): c = "near"
        elif "refused" in st: c = "refused"
        elif inter is not None and inter["status"] == "solved" and (inter.get("volume") or 0) > 0: c = "overlap"
        else: c = "solved"
        cls[key] = c
    chosen, table = set(), collections.OrderedDict()
    for c in ("timeout", "near", "refused", "overlap", "solved"):
        keys = sorted((k for k in g if cls[k] == c), key=lambda k: rank("pairs", *k)); take = keys[: sizes[c]]
        chosen |= set(take)
        table[c] = {"units": len(keys), "taken": len(take), "operations": sum(len(g[k]) for k in take), "base_wall_seconds": round(sum((o.get("wall") or 0) for k in take for o in g[k]))}
    return [r for r in base if (r["file"], r["k"], r["k2"]) in chosen], table


def tool_sample(lst, base, sizes=TOOL_SAMPLE):
    """lst: tb_tools_list.jsonl, base: tb_tools.jsonl. Returns (the chosen lines of the list, a table of the classes)"""
    ops = collections.defaultdict(list)
    for r in base: ops[(r["file"], r["k"], r["tool"])].append(r)
    rows = [r for r in lst if r.get("probe") == "probed" and (r["file"], r["k"], r["tool"]) in ops]
    cls = {}
    for r in rows:
        key = (r["file"], r["k"], r["tool"]); o = ops[key]; st = {x["status"] for x in o}
        if any(x.get("left_out") for x in o): c = "left out"
        elif st & {"timeout", "tool timeout", "stuck"}: c = "timeout"
        elif any(x["status"] == "solved" and (x.get("wall") or 0) >= NEAR for x in o): c = "near"
        elif st - {"solved"}: c = "refused"
        else: c = "solved"
        cls[key] = c
    chosen, table = set(), collections.OrderedDict()

    def take(name, keys, n):
        keys = sorted(keys, key=lambda k: rank("tools", *k)); t = keys[:n]; chosen.update(t)
        table[name] = {"units": len(keys), "taken": len(t), "operations": sum(len(ops[k]) for k in t), "base_wall_seconds": round(sum((x.get("wall") or 0) for k in t for x in ops[k]))}
    for c in ("timeout", "near", "refused"): take(c, [k for k in cls if cls[k] == c], sizes[c])
    layer = {(r["file"], r["k"], r["tool"]): r["layer"] for r in rows}
    for L in range(5): take("solved, layer %d" % L, [k for k in cls if cls[k] == "solved" and layer[k] == L], sizes["solved_per_layer"])
    return [r for r in lst if (r.get("file"), r.get("k"), r.get("tool")) in chosen], table


# ---------------------------------------------------------------- comparisons

def kernel_key(r): return (r["file"], r["step"], r.get("k"), r.get("arg"))


def numbers(r):
    out = {}

    def walk(x, pre=""):
        if isinstance(x, dict):
            for k, v in x.items(): walk(v, pre + k + ".")
        elif isinstance(x, (int, float)) and not isinstance(x, bool) and ("volume" in pre or "faces" in pre): out[pre] = x
    walk(r); return out


def cmp_kernel(base_rows, new_rows, only_tb=True):
    """the records of the corpus (tools/corpus/realcorpus_run.py), as cmp_records.py of the versions up to 39 compared them"""
    pick = (lambda r: r.get("step", "").startswith("tb")) if only_tb else (lambda r: True)
    a = {kernel_key(r): r for r in base_rows if pick(r)}; b = {kernel_key(r): r for r in new_rows if pick(r)}
    changed, bad = [], []
    for k in sorted(set(a) & set(b), key=str):
        ra, rb = a[k], b[k]
        if ra["status"] != rb["status"]: changed.append([list(k), ra["status"], rb["status"]]); continue
        if ra["status"] in ("solved", "read"):
            va, vb = numbers(ra), numbers(rb)
            for n in va:
                if n in vb and abs(va[n] - vb[n]) > 1e-9 * max(abs(va[n]), abs(vb[n]), 1e-300): bad.append([list(k), n, va[n], vb[n]])
            if ra.get("closed") != rb.get("closed"): bad.append([list(k), "closed", ra.get("closed"), rb.get("closed")])
    return {"base": len(a), "new": len(b), "only_in_base": len(set(a) - set(b)), "only_in_new": len(set(b) - set(a)), "state_changes": changed, "numeric_differences": bad}


def cmp_ops(base_rows, new_rows, key, again_rows=()):
    """operations of two solids, before and after: what was solved and is not, what is new, the volumes of both"""
    a = {key(r): r for r in base_rows}; b = {key(r): r for r in new_rows}
    for r in again_rows: b[key(r)] = r   # (measured again, one at a time)
    lost, new, moved, why, turned = [], [], [], [], []
    for k in sorted(set(a) & set(b), key=str):
        ra, rb = a[k], b[k]; sa, sb = ra["status"], rb["status"]
        if sa == "solved" and sb != "solved": lost.append([list(k), sb, (rb.get("why") or "")[:120]])
        elif sa != "solved" and sb == "solved": new.append([list(k), sa])
        elif sa == sb == "solved":
            if any(ra.get(n) != rb.get(n) for n in ("volume", "faces", "result_faces")): moved.append([list(k), ra.get("volume"), rb.get("volume"), ra.get("result_faces", ra.get("faces")), rb.get("result_faces", rb.get("faces"))])
        elif sa != sb: turned.append([list(k), sa, sb])
        elif sa == "refused" and (ra.get("why") or "") != (rb.get("why") or ""): why.append([list(k), (ra.get("why") or "")[:100], (rb.get("why") or "")[:100]])
    return {"base": len(a), "new": len(b), "missing": len(set(a) - set(b)), "extra": len(set(b) - set(a)), "both_solved": sum(1 for k in set(a) & set(b) if a[k]["status"] == b[k]["status"] == "solved"),
            "lost": lost, "newly_solved": new, "volume_or_faces_differ": moved, "other_state_changes": turned, "refusal_text_changes": why}


OPS = ["union", "intersection", "difference"]


def pair_key(r): return (r["file"].replace("\\", "/").split("/")[-1].replace(".step", ""), r["k"], r["k2"], str(r["op"]))


def flat_pair(r):
    """a record of tools/tb/tb_bool_corpus.py (raw: "result": {...}, op 0 1 2) or a published one (samples/..., op by name) in one form"""
    o = {"file": r["file"], "k": r["k"], "k2": r["k2"], "op": OPS.index(r["op"]) if isinstance(r["op"], str) else r["op"], "status": r["status"], "wall": r.get("wall")}
    res = r.get("result") if isinstance(r.get("result"), dict) else None
    o["volume"] = res["volume"] if res else r.get("volume"); o["faces"] = res["faces"] if res else r.get("faces")
    if r.get("why"): o["why"] = " ".join(r["why"].split())[:600]
    return o


def corpus_paths(data):
    """the id of a published record (abc/<name>) -> the file under the data folder, as tools/tb/tb_bool_corpus.py wants it"""
    m = {}
    for d, _, fs in os.walk(os.path.join(data, "abc", "files")):
        for f in fs:
            if f.lower().endswith((".step", ".stp")): m["abc/" + os.path.splitext(f)[0]] = os.path.relpath(os.path.join(d, f), data).replace("\\", "/")
    return m
def tool_key(r): return (r["file"], r["k"], r["tool"], str(r["op"]))


# ---------------------------------------------------------------- running

class Run:
    def __init__(self, a, plan=None):
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", a.id): sys.exit("--id: letters, digits, _ . - only")
        self.a = a; self.out = os.path.join(ROOT, "build", "v" + a.id); self.rc = os.path.join(ROOT, "build", "realcorpus")
        self.plan = plan

    def p(self, *names): return os.path.join(self.out, *names)

    def call(self, args, log, env=None, cwd=ROOT, mode="w"):
        with open(log, mode, encoding="utf-8", errors="replace") as f:
            return subprocess.run(args, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, env=env).returncode

    def record(self, stage, t0, rc, **lines):
        rec = dict({"stage": stage, "started": t0, "ended": now(), "rc": rc}, **lines)
        with open(self.p("stage_%s.json" % stage), "w", encoding="utf-8") as f: json.dump(rec, f, ensure_ascii=False, indent=1)
        print("== %s: rc=%s %s" % (stage, rc, json.dumps(lines, ensure_ascii=False)[:300]), flush=True)

    def compile_tool(self, name):
        cxx = os.environ.get("CXX") or ("clang++" if WINDOWS else "g++")
        args = [cxx, "-std=c++17", "-O2", "-Iinclude"] + (["-Wl,--stack,8388608"] if WINDOWS else []) + ["-o", os.path.join("build", name + (".exe" if WINDOWS else "")), "tools/%s/%s.cpp" % ({"tb": "tb", "realcorpus": "corpus"}[name.split("_")[0]], name)]
        return self.call(args, self.p("compile_%s.log" % name))

    # -- the stages
    def build(self):
        t0 = now(); targets = [rel(self.p("bin", s)) for s in self.plan["suites"]]
        rc = self.call(["make", "-j%d" % self.a.make_jobs, "-k", "BIN=" + rel(self.p("bin"))] + targets, self.p("make.log")) if targets else 0
        self.record("build", t0, rc, suites=len(targets), built=sum(1 for s in self.plan["suites"] if os.path.exists(exe(self.p("bin", s)))))

    def run_suites(self, folder, suites, jobs):
        def one(s):
            log = os.path.join(folder, s + ".log"); t = time.time(); e = exe(os.path.join(folder, s))
            try: rc = self.call([e], log, cwd=folder)
            except OSError as x:
                rc = 127; open(log, "w", encoding="utf-8").write("could not start: %s\n" % x)
            with open(log, "a", encoding="utf-8") as f: f.write("exit=%s %d %d\n" % (s, rc, round(time.time() - t)))
            return s, rc
        with ThreadPoolExecutor(max(1, jobs)) as ex: return dict(ex.map(one, suites))

    def suites(self):
        t0 = now(); rcs = self.run_suites(self.p("bin"), self.plan["suites"], self.a.jobs)
        self.record("suites", t0, 0 if all(v == 0 for v in rcs.values()) else 1, ran=len(rcs), failed_suites=[s for s, v in rcs.items() if v])

    def tb(self):
        t0 = now(); rc = self.compile_tool("realcorpus_step")
        if rc == 0:
            os.makedirs(self.rc, exist_ok=True); k = os.path.join(self.rc, "kernel.jsonl"); aside(k)
            dump(k, [r for r in load(self.plan["base_kernel"]) if not r.get("step", "").startswith("tb")])  # (the steps of the older path are carried over, as in the versions up to 39)
            rc = self.call([sys.executable, "tools/corpus/realcorpus_run.py", "kernel", "--jobs", str(self.a.jobs), "--stages", "tb"], self.p("tb.log"))
            if rc == 0: shutil.copyfile(k, self.p("kernel.jsonl"))
        self.record("tb", t0, rc)

    def cmp(self):
        t0 = now(); r = cmp_kernel(load(self.plan["base_kernel"]), load(self.p("kernel.jsonl")))
        json.dump(r, open(self.p("cmp.json"), "w", encoding="utf-8"), indent=1); self.record("cmp", t0, 0, base=r["base"], new=r["new"])

    def pairs(self):
        t0 = now(); rc = self.compile_tool("tb_bool_step")
        if rc == 0:
            aside(self.p("pairs.jsonl"))
            rc = self.call([sys.executable, "tools/tb/tb_bool_corpus.py", "replay", self.p("pairs_base.jsonl"), self.p("pairs.jsonl"), "--jobs", str(self.a.replay_jobs), "--timeout", "90", "--data", self.plan["data"]], self.p("pairs.log"))
        self.record("pairs", t0, rc)

    def tools(self):
        t0 = now(); rc = self.compile_tool("tb_tool_step")
        if rc == 0:
            for n in ("tools_raw.jsonl", "tools.jsonl", "tool_files"): aside(self.p(n))
            rc = self.call([sys.executable, "tools/tb/tb_tool_corpus.py", "run", self.p("tools_list.jsonl"), self.p("tools_raw.jsonl"), "--jobs", str(self.a.tool_jobs), "--limit", "90", "--points", "8", "--files", self.p("tool_files"), "--data", self.plan["data"]], self.p("tools.log"))
            if rc == 0: rc = self.tool_records("tools_raw.jsonl", "tools.jsonl", "tools_records.log")
        self.record("tools", t0, rc)

    def tool_records(self, raw, out, log):
        # (--points-file must be given: without it the tool takes the number of --points for the name of the file)
        dump(self.p("no_points.jsonl"), [])
        return self.call([sys.executable, "tools/tb/tb_tool_corpus.py", "records", self.p(raw), self.p(out), "--points-file", self.p("no_points.jsonl")], self.p(log))

    def again(self):
        """what turned into a timeout while the base was none: once more, one at a time (another measurement on the same machine does that)"""
        t0 = now(); rc = 0; n = {"pairs": 0, "tools": 0}
        if "pairs" in self.plan["stages"] and os.path.exists(self.p("pairs.jsonl")):
            new = {pair_key(r): r for r in map(flat_pair, load(self.p("pairs.jsonl")))}; base = load(self.p("pairs_base.jsonl"))
            rows = [r for r in base if r["status"] != "timeout" and new.get(pair_key(r), {}).get("status") == "timeout"]; n["pairs"] = len(rows)
            dump(self.p("again_pairs_base.jsonl"), rows); aside(self.p("again_pairs.jsonl"))
            if rows: rc = self.call([sys.executable, "tools/tb/tb_bool_corpus.py", "replay", self.p("again_pairs_base.jsonl"), self.p("again_pairs.jsonl"), "--jobs", "1", "--timeout", "150", "--data", self.plan["data"]], self.p("again_pairs.log"))
            else: dump(self.p("again_pairs.jsonl"), [])
        if "tools" in self.plan["stages"] and os.path.exists(self.p("tools.jsonl")):
            new = {tool_key(r): r for r in load(self.p("tools.jsonl"))}; base = {tool_key(r): r for r in load(self.plan["base_tools"])}
            bad = {k[:3] for k, r in new.items() if r["status"] in ("timeout", "tool timeout", "stuck") and k in base and base[k]["status"] not in ("timeout", "tool timeout", "stuck")}
            rows = [r for r in load(self.p("tools_list.jsonl")) if (r.get("file"), r.get("k"), r.get("tool")) in bad]; n["tools"] = 3 * len(rows)
            dump(self.p("again_tools_list.jsonl"), rows)
            for f in ("again_tools_raw.jsonl", "again_tools.jsonl"): aside(self.p(f))
            if rows:
                r2 = self.call([sys.executable, "tools/tb/tb_tool_corpus.py", "run", self.p("again_tools_list.jsonl"), self.p("again_tools_raw.jsonl"), "--jobs", "1", "--limit", "90", "--points", "8", "--files", self.p("tool_files_again"), "--data", self.plan["data"]], self.p("again_tools.log"))
                if r2 == 0: r2 = self.tool_records("again_tools_raw.jsonl", "again_tools.jsonl", "again_tools_records.log")
                rc = rc or r2
            else: dump(self.p("again_tools.jsonl"), [])
        self.record("again", t0, rc, operations_measured_again=n)

    def diff(self):
        t0 = now(); out = {}
        if "pairs" in self.plan["stages"]:
            out["pairs"] = cmp_ops(load(self.p("pairs_base.jsonl")), [flat_pair(r) for r in load(self.p("pairs.jsonl"))], pair_key, [flat_pair(r) for r in load(self.p("again_pairs.jsonl"))] if os.path.exists(self.p("again_pairs.jsonl")) else ())
        if "tools" in self.plan["stages"]:
            want = {(r.get("file"), r.get("k"), r.get("tool")) for r in load(self.p("tools_list.jsonl"))}
            base = [r for r in load(self.plan["base_tools"]) if (r["file"], r["k"], r["tool"]) in want]
            out["tools"] = cmp_ops(base, load(self.p("tools.jsonl")), tool_key, load(self.p("again_tools.jsonl")) if os.path.exists(self.p("again_tools.jsonl")) else ())
            new = load(self.p("tools.jsonl"))   # (the kernel's own judges of the operations that were run: points in or out, the identities of the volumes)
            out["tools"]["points"] = {n: sum((r.get("points") or {}).get(n, 0) for r in new) for n in ("asked", "told", "wrong")}
            out["tools"]["identities"] = dict(collections.Counter(r.get("identities") or "-" for r in new if r["status"] == "solved"))
        json.dump(out, open(self.p("diff.json"), "w", encoding="utf-8"), indent=1)
        self.record("diff", t0, 0, **{k: {"lost": len(v["lost"]), "newly_solved": len(v["newly_solved"]), "differ": len(v["volume_or_faces_differ"])} for k, v in out.items()})

    def sanitize(self):
        t0 = now(); targets = [rel(self.p("san", s)) for s in SAN_SUITES]
        rc = self.call(["make", "-j%d" % self.a.make_jobs, "-k", "BIN=" + rel(self.p("san")), "CXXFLAGS=" + SAN_CXXFLAGS, "EXTRA=" + SAN_EXTRA] + targets, self.p("san_make.log"))
        rcs = self.run_suites(self.p("san"), SAN_SUITES, self.a.jobs) if rc == 0 else {}
        self.record("sanitize", t0, rc or (0 if rcs and all(v == 0 for v in rcs.values()) else 1), ran=len(rcs))

    def stepout(self):
        t0 = now(); rc = self.compile_tool("tb_out_step")
        if rc == 0:
            for n in ("tb_out_written.jsonl", "tb_out_files"): aside(os.path.join(self.rc, n))   # (a record left there makes the tool skip the step: in the 39th version nothing was written in the final run)
            rc = self.call([sys.executable, "tools/tb/tb_out_rhino.py", "write", "-j", str(self.a.replay_jobs), "--timeout", "300"], self.p("stepout.log"))
        self.record("stepout", t0, rc)


def make_plan(a, write=True):
    table = suite_table(); allsuites = list(table); out = os.path.join(ROOT, "build", "v" + a.id)
    base = lambda name, given: os.path.abspath(given) if given else (os.path.join(os.path.abspath(a.base), name) if a.base and os.path.exists(os.path.join(a.base, name)) else os.path.join(RECORDS, name))
    plan = {"id": a.id, "mode": a.mode, "made": now(), "commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip(),
            "base_kernel": base("kernel.jsonl", a.base_kernel), "base_pairs": base("tb_pairs.jsonl", a.base_pairs), "base_tools": base("tb_tools.jsonl", a.base_tools),
            "tools_list": base("tb_tools_list.jsonl", a.tools_list), "base_files": os.path.abspath(a.base_files) if a.base_files else (os.path.join(os.path.abspath(a.base), "tb_out_files") if a.base else "")}
    if a.mode == "full": plan["suites"] = allsuites; plan["stages"] = list(STAGES); plan["changed"] = []
    else:
        changed = [c.strip() for c in a.changed.split(",") if c.strip()] if a.changed else (changed_since(a.since) if a.since else None)
        if changed is None: sys.exit("quick: give --since <git ref of the base version> or --changed <file,file>")
        plan["suites"], plan["changed"] = suites_for(changed, table); plan["stages"] = list(QUICK)
        if any(re.search(r"step|heal", os.path.basename(c)) for c in plan["changed"] if c.startswith("include/geonel/exact/")): plan["stages"] = ["build", "suites", "tb", "cmp"] + QUICK[2:]
    if a.suites:
        want = a.suites.split(",")
        for s in want:
            if s not in allsuites: sys.exit("--suites: %s is not a suite of the Makefile" % s)
        plan["suites"] = want
    if a.stages:
        want = a.stages.split(",")
        for s in want:
            if s not in STAGES: sys.exit("--stages: %s is not one of %s" % (s, ", ".join(STAGES)))
        plan["stages"] = [s for s in STAGES if s in want]
    plan["stages_left_out"] = [s for s in (STAGES if a.mode == "full" else QUICK) if s not in plan["stages"]]
    # the operations of `pairs` and `tools`: all, or the fixed samples
    plan["data"] = os.path.abspath(a.data)
    pairs = [flat_pair(r) for r in load(plan["base_pairs"])] if "pairs" in plan["stages"] else []; lst = load(plan["tools_list"]) if "tools" in plan["stages"] else []
    if a.mode == "quick" or a.sample:
        if pairs: pairs, plan["pair_sample"] = pair_sample(pairs)
        if lst: lst, plan["tool_sample"] = tool_sample(lst, load(plan["base_tools"]))
    if pairs and write:   # (the published records name a file by its id: the replay wants the path under the data folder)
        pm = corpus_paths(plan["data"])
        for r in pairs:
            if not r["file"].lower().endswith((".step", ".stp")):
                if r["file"] not in pm: sys.exit("%s: not found under %s (--data, REALCORPUS_DATA)" % (r["file"], plan["data"]))
                r["file"] = pm[r["file"]]
    plan["pair_operations"] = len(pairs); plan["tool_operations"] = 3 * sum(1 for r in lst if r.get("probe") == "probed")
    sec = suite_seconds(); plan["suite_seconds_recorded"] = round(sum(sec.get(s, 0) for s in plan["suites"])); plan["suite_longest_recorded"] = max([sec.get(s, 0) for s in plan["suites"]] or [0])
    if write:
        os.makedirs(out, exist_ok=True); aside(os.path.join(out, "plan.json"))
        for s in STAGES: aside(os.path.join(out, "stage_%s.json" % s))   # (a stage of an earlier run must not count for this one)
        if pairs: dump(os.path.join(out, "pairs_base.jsonl"), pairs)
        if lst: dump(os.path.join(out, "tools_list.jsonl"), lst)
        json.dump(plan, open(os.path.join(out, "plan.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    return plan


def show_plan(plan):
    print("版 %s・%s・コミット %s" % (plan["id"], plan["mode"], plan["commit"]))
    print("段: %s%s" % (" → ".join(plan["stages"] + ["check"]), ("  （外した段: %s）" % ", ".join(plan["stages_left_out"])) if plan["stages_left_out"] else ""))
    if plan.get("changed"): print("触ったファイル（スイートに入るもの）: %s" % ", ".join(plan["changed"]))
    print("スイート %d 本（記録の秒の合計 %d、最長 %d）: %s" % (len(plan["suites"]), plan["suite_seconds_recorded"], plan["suite_longest_recorded"], " ".join(plan["suites"])))
    for name, key in (("2 立体の再生", "pair_sample"), ("食い込む演算の再生", "tool_sample")):
        if key in plan:
            t = plan[key]; print("%s（抜き取り）: %d 演算、基準での壁時計の合計 %d 秒" % (name, sum(v["operations"] for v in t.values()), sum(v["base_wall_seconds"] for v in t.values())))
            for c, v in t.items(): print("    %-16s %3d / %4d 組  %4d 演算  %6d 秒" % (c, v["taken"], v["units"], v["operations"], v["base_wall_seconds"]))
    if "pair_sample" not in plan and plan["pair_operations"]: print("2 立体の再生: 全件 %d 演算" % plan["pair_operations"])
    if "tool_sample" not in plan and plan["tool_operations"]: print("食い込む演算の再生: 全件 %d 演算" % plan["tool_operations"])


# ---------------------------------------------------------------- the last check

CHECKS = re.compile(r"(\d+) checks, (\d+) failed"); SAN_HIT = re.compile(r"ERROR: AddressSanitizer|runtime error")


def suite_evidence(folder, suites):
    """per suite: (state, checks, failed, seconds) read from its log - not from what the stage said of itself"""
    out = {}
    for s in suites:
        log = os.path.join(folder, s + ".log")
        if not os.path.exists(log): out[s] = (MISSING, 0, 0, 0, "ログが無い"); continue
        text = open(log, encoding="utf-8", errors="replace").read(); m = CHECKS.findall(text); e = re.findall(r"^exit=%s (-?\d+) (\d+)\s*$" % re.escape(s), text, re.M)
        if not m or not e: out[s] = (MISSING, 0, 0, 0, "結果の行が無い（%s）" % ("checks" if not m else "exit")); continue
        c, f = int(m[-1][0]), int(m[-1][1]); rc = int(e[-1][0])
        bad = f or rc or c == 0 or SAN_HIT.search(text)
        out[s] = (FAILED if bad else OK, c, f, int(e[-1][1]), "失敗 %d・終了コード %d%s" % (f, rc, "・サニタイザの検出あり" if SAN_HIT.search(text) else "") if bad else "")
    return out


def check(out):
    """returns (exit code, the lines of the report). Reads the plan and the files the stages left."""
    lines, worst = [], [OK]

    def say(stage, state, text):
        lines.append("%-9s %-4s %s" % (stage, state, text)); order = [OK, LOOK, FAILED, MISSING]
        if order.index(state) > order.index(worst[0]): worst[0] = state
    p = lambda *n: os.path.join(out, *n)
    if not os.path.exists(p("plan.json")): return 2, ["plan.json が無い（%s）。検証は始まっていない。" % out]
    plan = json.load(open(p("plan.json"), encoding="utf-8"))

    def stage_rec(s):
        try: return json.load(open(p("stage_%s.json" % s), encoding="utf-8"))
        except Exception: return None
    for s in plan["stages"]:
        rec = stage_rec(s)
        if rec is None: say(s, MISSING, "この段は走っていない（記録 stage_%s.json が無い）" % s); continue
        if rec["started"] < plan["made"]: say(s, MISSING, "この段の記録は計画（%s）より古い: %s" % (plan["made"], rec["started"])); continue
        try:
            if s == "build":
                miss = [x for x in plan["suites"] if not os.path.exists(exe(p("bin", x)))]
                say(s, MISSING if miss else FAILED if rec["rc"] else OK, "make=%d、実行ファイル %d / %d%s" % (rec["rc"], len(plan["suites"]) - len(miss), len(plan["suites"]), ("。無い: " + " ".join(miss)) if miss else ""))
            elif s in ("suites", "sanitize"):
                names = plan["suites"] if s == "suites" else SAN_SUITES; ev = suite_evidence(p("bin" if s == "suites" else "san"), names)
                if not names: say(s, MISSING, "スイートが 0 本（触ったファイルからは 1 本も選ばれていない。--suites で指定する）"); continue
                tot = sum(v[1] for v in ev.values()); fl = sum(v[2] for v in ev.values()); sec = sum(v[3] for v in ev.values())
                bad = {k: v for k, v in ev.items() if v[0] != OK}; state = MISSING if any(v[0] == MISSING for v in ev.values()) else FAILED if bad else OK
                say(s, state, "%d / %d スイートに結果の行、%d 項目・失敗 %d・秒の合計 %d%s" % (sum(1 for v in ev.values() if v[0] != MISSING), len(names), tot, fl, sec, "".join("\n              %s: %s" % (k, v[4]) for k, v in bad.items())))
            elif s == "tb":
                text = open(p("tb.log"), encoding="utf-8", errors="replace").read() if os.path.exists(p("tb.log")) else ""
                done = re.search(r"kernel: done in (\d+) s, (\d+) steps recorded", text); n = sum(1 for r in load(p("kernel.jsonl")) if r.get("step", "").startswith("tb")) if os.path.exists(p("kernel.jsonl")) else 0
                nb = sum(1 for r in load(plan["base_kernel"]) if r.get("step", "").startswith("tb"))
                state = MISSING if not done or n == 0 or int(done.group(2)) == 0 else FAILED if rec["rc"] else OK
                say(s, state, "TB の段の記録 %d（基準 %d）、%s" % (n, nb, ("%s 秒で %s ステップを新しく測った" % done.groups()) if done else "終わりの行（kernel: done）が無い"))
            elif s == "cmp":
                if not os.path.exists(p("cmp.json")): say(s, MISSING, "cmp.json が無い"); continue
                r = json.load(open(p("cmp.json"), encoding="utf-8")); lostk = r["only_in_base"]; worse = [c for c in r["state_changes"] if c[1] in ("solved", "read")]; better = [c for c in r["state_changes"] if c[1] not in ("solved", "read")]
                state = MISSING if r["new"] == 0 else FAILED if lostk or worse or r["numeric_differences"] else LOOK if better or r["only_in_new"] else OK
                say(s, state, "キー: 基準 %d・今回 %d（消えた %d、増えた %d）、状態の変化 %d（失った %d）、数値の違い %d" % (r["base"], r["new"], lostk, r["only_in_new"], len(r["state_changes"]), len(worse), len(r["numeric_differences"])))
                for c in (worse + r["numeric_differences"])[:10]: lines.append("              %s" % json.dumps(c, ensure_ascii=False)[:200])
            elif s in ("pairs", "tools"):
                f = p(s + ".jsonl"); n = len(load(f)) if os.path.exists(f) else 0; want = plan["pair_operations" if s == "pairs" else "tool_operations"]
                odd = collections.Counter(r["status"] for r in load(f) if r["status"] in ("no file", "error", "crash")) if n else {}
                state = MISSING if n == 0 or n < want or odd.get("no file") else FAILED if rec["rc"] or odd else OK
                say(s, state, "再生した演算 %d / %d%s%s" % (n, want, "（抜き取り）" if (s[:4] + "_sample") in plan else "（全件）", ("。走らなかった・落ちた: " + json.dumps(dict(odd))) if odd else ""))
            elif s == "again":
                n = rec.get("operations_measured_again", {}); got = {k: (len(load(p("again_%s.jsonl" % k))) if os.path.exists(p("again_%s.jsonl" % k)) else None) for k in ("pairs", "tools") if k in plan["stages"]}
                miss = [k for k, v in got.items() if v is None or v < n.get(k, 0)]
                say(s, MISSING if miss else FAILED if rec["rc"] else OK, "時間切れに化けて測り直した演算: %s%s" % (", ".join("%s %s / %s" % (k, got[k], n.get(k, 0)) for k in got), ("。足りない: " + " ".join(miss)) if miss else ""))
            elif s == "diff":
                if not os.path.exists(p("diff.json")): say(s, MISSING, "diff.json が無い"); continue
                d = json.load(open(p("diff.json"), encoding="utf-8")); need = [k for k in ("pairs", "tools") if k in plan["stages"]]
                if [k for k in need if k not in d]: say(s, MISSING, "比較が無い: %s" % " ".join(k for k in need if k not in d)); continue
                for k in need:
                    r = d[k]; want = plan["pair_operations" if k == "pairs" else "tool_operations"]
                    judge = ""; wrong = False
                    if k == "tools":
                        pts = r.get("points", {}); ids = r.get("identities", {}); wrong = bool(pts.get("wrong")) or any(n not in ("ok", "-") for n in ids)
                        judge = "、核の点の審判 %d 点・誤り %d、体積の恒等式 %s" % (pts.get("told", 0), pts.get("wrong", 0), json.dumps(ids, ensure_ascii=False))
                    state = MISSING if r["base"] == 0 or r["missing"] or r["new"] < want else FAILED if r["lost"] or r["volume_or_faces_differ"] or wrong else LOOK if r["newly_solved"] or r["other_state_changes"] or r["refusal_text_changes"] else OK
                    say(s, state, "%s: 比べた %d（今回に無い %d）、両方で解けた %d、失った %d、体積か面の数が違う %d、新しく解けた %d（Rhino で確かめる）、ほかの状態の変化 %d、断りの文の変化 %d"
                        % ({"pairs": "2 立体", "tools": "食い込む演算"}[k], r["base"], r["missing"], r["both_solved"], len(r["lost"]), len(r["volume_or_faces_differ"]), len(r["newly_solved"]), len(r["other_state_changes"]), len(r["refusal_text_changes"])) + judge)
                    for c in (r["lost"] + r["volume_or_faces_differ"])[:10]: lines.append("              %s" % json.dumps(c, ensure_ascii=False)[:220])
            elif s == "stepout":
                text = open(p("stepout.log"), encoding="utf-8", errors="replace").read() if os.path.exists(p("stepout.log")) else ""
                m = re.search(r"steps to run: (\d+)", text); ran = int(m.group(1)) if m else 0; new = os.path.join(ROOT, "build", "realcorpus", "tb_out_files"); bf = plan.get("base_files") or ""
                mine = sorted(f for f in os.listdir(new) if f.endswith(".step")) if os.path.isdir(new) else []
                if ran == 0 or not mine: say(s, MISSING, "書き直したステップ %d、ファイル %d（前の記録が残っていると 0 になる）" % (ran, len(mine))); continue
                if not bf or not os.path.isdir(bf): say(s, MISSING, "比べる基準のフォルダが無い（--base-files）。書いた %d 個は比べていない" % len(mine)); continue
                theirs = sorted(f for f in os.listdir(bf) if f.endswith(".step")); same = sum(1 for f in mine if f in theirs and open(os.path.join(new, f), "rb").read() == open(os.path.join(bf, f), "rb").read())
                only = (len(set(theirs) - set(mine)), len(set(mine) - set(theirs)))
                say(s, FAILED if rec["rc"] or only[0] or same < len(set(mine) & set(theirs)) else LOOK if only[1] else OK, "書き直したステップ %d、STEP %d 個（基準 %d 個）、バイトで同じ %d、基準にだけある %d、今回にだけある %d" % (ran, len(mine), len(theirs), same, only[0], only[1]))
        except Exception as x:
            say(s, MISSING, "この段の結果を読めない: %s: %s" % (type(x).__name__, x))
    head = ["検証 %s（%s、コミット %s、計画 %s）" % (plan["id"], plan["mode"], plan["commit"], plan["made"])]
    if plan.get("stages_left_out"): head.append("この検証に入れていない段: %s（%s の型の全部ではない）" % (", ".join(plan["stages_left_out"]), plan["mode"]))
    if worst[0] == MISSING: tail = ["", "#" * 78, "##  失敗: 走っていない段・結果の行が無い段がある。この検証は終わっていない。", "#" * 78]
    elif worst[0] == FAILED: tail = ["", "#" * 78, "##  失敗: 落ちた段がある。", "#" * 78]
    elif worst[0] == LOOK: tail = ["", "全部の段が走った。「要確認」の行（新しく解けた演算など）を人が見ること。"]
    else: tail = ["", "全部の段が走り、どの段も通った。"]
    if worst[0] in (OK, LOOK) and plan.get("stages_left_out"): tail = ["", "選んだ段は走った。ただし外した段がある（上の 2 行目）: この結果を「%s の検証が通った」と書かないこと。" % plan["mode"]] + ([tail[1].replace("全部の段が走った。", "")] if worst[0] == LOOK else [])
    return (1 if worst[0] in (MISSING, FAILED) else 0), head + lines + tail


def run_check(out):
    rc, lines = check(out); text = "\n".join(lines)
    try: open(os.path.join(out, "check.txt"), "w", encoding="utf-8").write(text + "\n")
    except OSError: pass
    print(text); return rc


# ---------------------------------------------------------------- the check of the check

def selftest():
    """made-up folders: a complete one passes; with the logs of the suites gone (the leak of the 39th version), with a
    suite without its line, with a stage that never ran, with a failed check, with a volume that moved, it must not"""
    results = []
    with tempfile.TemporaryDirectory() as top:
        def fresh(name, stages=("build", "suites", "pairs", "again", "diff")):
            d = os.path.join(top, name); os.makedirs(os.path.join(d, "bin"))
            plan = {"id": name, "mode": "quick", "made": "2026-01-01 00:00:00", "commit": "selftest", "suites": ["tests", "tests_heal"], "stages": list(stages), "stages_left_out": [], "pair_operations": 3, "tool_operations": 0, "pair_sample": {}}
            json.dump(plan, open(os.path.join(d, "plan.json"), "w", encoding="utf-8"))
            for s in stages: json.dump({"stage": s, "started": "2026-01-01 00:00:01", "ended": "2026-01-01 00:00:02", "rc": 0, "operations_measured_again": {"pairs": 0}}, open(os.path.join(d, "stage_%s.json" % s), "w", encoding="utf-8"))
            for s in plan["suites"]:
                open(os.path.join(d, "bin", s + (".exe" if WINDOWS else "")), "w").close()
                open(os.path.join(d, "bin", s + ".log"), "w", encoding="utf-8").write("...\n12 checks, 0 failed\nexit=%s 0 1\n" % s)
            rows = [{"file": "abc/x.step", "k": 0, "k2": 1, "op": o, "status": "solved", "volume": 1.5, "faces": 6} for o in (0, 1, 2)]
            dump(os.path.join(d, "pairs_base.jsonl"), rows); dump(os.path.join(d, "pairs.jsonl"), rows); dump(os.path.join(d, "again_pairs.jsonl"), [])
            json.dump({"pairs": cmp_ops(rows, rows, pair_key)}, open(os.path.join(d, "diff.json"), "w", encoding="utf-8"))
            return d

        def expect(name, d, want_rc, want_word):
            rc, lines = check(d); ok = rc == want_rc and any(want_word in l for l in lines)
            results.append(ok); print("%s  %-44s 終了コード %d（期待 %d）、「%s」の行 %s" % ("ok  " if ok else "NG  ", name, rc, want_rc, want_word, "あり" if any(want_word in l for l in lines) else "なし"))
        expect("全部そろった検証", fresh("a"), 0, "どの段も通った")
        d = fresh("b")
        for s in ("tests", "tests_heal"): os.remove(os.path.join(d, "bin", s + ".log"))
        expect("全スイートの段のログが空（39 回目の漏れ）", d, 1, "欠け")
        d = fresh("c"); open(os.path.join(d, "bin", "tests_heal.log"), "w").write("started\n")
        expect("1 本のスイートに結果の行が無い", d, 1, "欠け")
        d = fresh("d"); os.remove(os.path.join(d, "stage_pairs.json"))
        expect("2 立体の再生の段が走っていない", d, 1, "欠け")
        d = fresh("e"); open(os.path.join(d, "bin", "tests.log"), "w").write("12 checks, 1 failed\nexit=tests 1 1\n")
        expect("スイートが 1 項目落ちた", d, 1, "失敗")
        d = fresh("f"); rows = load(os.path.join(d, "pairs_base.jsonl")); new = [dict(r, volume=1.5000001) if r["op"] == 1 else r for r in rows]
        json.dump({"pairs": cmp_ops(rows, new, pair_key)}, open(os.path.join(d, "diff.json"), "w", encoding="utf-8"))
        expect("解けた演算の体積が動いた", d, 1, "失敗")
        d = fresh("g"); dump(os.path.join(d, "pairs.jsonl"), load(os.path.join(d, "pairs_base.jsonl"))[:2])
        expect("再生が途中で止まった（3 演算のうち 2）", d, 1, "欠け")
        d = fresh("h"); p = json.load(open(os.path.join(d, "plan.json"))); p["made"] = "2026-01-02 00:00:00"; json.dump(p, open(os.path.join(d, "plan.json"), "w"))
        expect("段の記録が計画より古い（前の回の残り）", d, 1, "欠け")
        d = fresh("i", ("build", "suites", "stepout")); open(os.path.join(d, "stepout.log"), "w").write("solids read as trimmed faces: 106; steps to run: 0\ndone\n")
        expect("STEP の書き直しが 0 ステップ（39 回目の形）", d, 1, "欠け")
        d = fresh("j"); rows = load(os.path.join(d, "pairs_base.jsonl")); new = [dict(r, status="refused", why="x") if r["op"] == 2 else r for r in rows]
        json.dump({"pairs": cmp_ops(rows, new, pair_key)}, open(os.path.join(d, "diff.json"), "w", encoding="utf-8"))
        expect("解けていた演算を失った", d, 1, "失敗")
        expect("計画が無いフォルダ", os.path.join(top, "nothing"), 2, "plan.json が無い")
    print("selftest: %d / %d" % (sum(results), len(results))); return 0 if all(results) else 1


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["run", "check", "table", "sample", "plan", "selftest"])
    ap.add_argument("--id", default="", help="the number of the version: the work goes to build/v<id>")
    ap.add_argument("--mode", choices=["quick", "full"], default="quick")
    ap.add_argument("--since", default="", help="quick: the git ref of the base version (the files changed since choose the suites)")
    ap.add_argument("--changed", default="", help="quick: the changed files themselves, with commas (instead of --since)")
    ap.add_argument("--suites", default="", help="these suites instead of the chosen ones (names of the Makefile, with commas)")
    ap.add_argument("--stages", default="", help="only these stages, with commas (the check says which of the mode were left out)")
    ap.add_argument("--sample", action="store_true", help="full: the samples of quick for `pairs` and `tools` instead of every operation")
    ap.add_argument("--base", default="", help="a folder with kernel.jsonl / tb_pairs.jsonl / tb_tools.jsonl / tb_out_files of the base version")
    ap.add_argument("--base-kernel", default=""); ap.add_argument("--base-pairs", default=""); ap.add_argument("--base-tools", default=""); ap.add_argument("--tools-list", default="")
    ap.add_argument("--base-files", default="", help="stepout: the folder of the base version's STEP files (build/realcorpus/tb_out_files of its work tree)")
    ap.add_argument("--jobs", type=int, default=6, help="suites and the corpus at a time"); ap.add_argument("--make-jobs", type=int, default=5)
    ap.add_argument("--replay-jobs", type=int, default=4); ap.add_argument("--tool-jobs", type=int, default=2)
    ap.add_argument("--data", default=os.environ.get("REALCORPUS_DATA", os.path.join(os.path.dirname(ROOT), "corpus-data")), help="the folder of the corpus (outside git)")
    ap.add_argument("--md", action="store_true")
    a = ap.parse_args()
    if a.step == "selftest": sys.exit(selftest())
    if a.step == "table":
        table = suite_table(); headers = sorted({f for fs in table.values() for f in fs if f.startswith("include/geonel/")}); sec = suite_seconds()
        if a.md: print("| ヘッダ | スイートの数 | 記録の秒の合計 | スイート |\n|---|---|---|---|")
        for h in headers:
            ss = [s for s in table if h in table[s]]; t = round(sum(sec.get(s, 0) for s in ss)); name = h.split("/")[-1]; short = " ".join(x.replace("tests_", "") if x != "tests" else x for x in ss)
            print(("| `%s` | %d | %d | %s |" if a.md else "%-22s %2d suites %6d s  %s") % (name, len(ss), t, "全部" if len(ss) == len(table) else short))
        return
    if a.step == "sample":
        a.id = a.id or "sample"; a.mode = "quick"; a.changed = a.changed or "Makefile"; show_plan(make_plan(a, write=False)); return
    if not a.id: sys.exit("--id is needed")
    run = Run(a)
    if a.step == "check": sys.exit(run_check(run.out))
    if a.step == "plan": show_plan(make_plan(a, write=False)); return
    for tool in ("make", os.environ.get("CXX") or ("clang++" if WINDOWS else "g++")):
        if not shutil.which(tool): sys.exit("%s is not on the PATH (Windows: the bin folder of llvm-mingw, docs/HANDOFF.md)" % tool)
    run.plan = make_plan(a); show_plan(run.plan)
    for s in run.plan["stages"]:
        print("== %s %s" % (s, now()), flush=True)
        try: getattr(run, s)()
        except Exception as x:   # (a stage that dies leaves no record: the check reports it as missing; the later stages still run)
            print("== %s: died: %s: %s" % (s, type(x).__name__, x), flush=True)
    print("== check %s" % now(), flush=True)
    sys.exit(run_check(run.out))


if __name__ == "__main__":
    main()
