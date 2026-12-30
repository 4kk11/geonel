#!/usr/bin/env python3
"""tb_tool_corpus.py - the measure of "a tool bites into a part" on the real-part corpus (docs/REALCORPUS.md,
"食い込む演算"): solids of the corpus, chosen by the number of their faces, and tools that dig into them
(tools/tb/tb_tool_step.cpp), the same operations in Rhino 8 (tools/rhino/rhino_pairbool.py), and the tables.

  tb_tool_corpus.py list <kernel.jsonl> <list.jsonl> [--per 60] [--jobs 2] [--data ../corpus-data] [--exe ...]
        The solids the kernel reads (kernel.jsonl: `read` or `tbread` is "read"), in five layers by the number of faces
        in the file (<= 6, 7-20, 21-50, 51-100, 101+). In a layer the solids are ranked by sha256("measure40|file|k"),
        the first solid of every file before the second of any (no file weighs more than another). The solids are
        probed in that order (`tb_tool_step probe`) until --per of a layer are read by the entry of the Boolean; those
        that are not are written too ("probe": "not read" / "timeout") and get no operation.
        A solid gets four generic tools - one cylinder (cx cy cz co), one box (bc be bf br), one ball (s0 s1), one moved
        copy (m0 m1), which of each by bytes of the same hash - and, when bytes 4 % 3 == 0 and `probe` found the
        feature, the flush tools: one of fb0 fb1 (a flat face across an axis) and one of fc0 fc1 fc2 (a cylinder along
        an axis). One line per solid and tool.
  tb_tool_corpus.py run <list.jsonl> <out.jsonl> [--jobs 2] [--limit 90] [--points 8] [--files build/toolrhino/files]
                        [--max-seq N]   (only the first N solids of every layer)
        every operation (three per line of the list) in a process of its own, in the order rank, layer, tool: what is
        done at any time is the same number of solids of every layer. The solid, the tool and the result are written
        as STEP files under --files (not in the repository). A run that is interrupted goes on where it stopped.
  tb_tool_corpus.py job <out.jsonl> <rhino_out.json> [--slice i:j] [--resume] [--n-random 200] [--per-face 2]
        the job for Rhino (a copy of tools/rhino/rhino_pairbool.py with its path filled in; prints the path):
        RhinoCode.exe script <that path>. Every solid and tool of <out.jsonl> whose two operands were written.
  tb_tool_corpus.py points <out.jsonl> <points.jsonl> <rhino_out.json> ... --list <list.jsonl>
        the points on which Rhino's IsPointInside disagrees with the operation, asked of the kernel's own exact test
        (the operation is run once more with TB_ASK): is the kernel's result the operation of its operands there?
  tb_tool_corpus.py records <out.jsonl> <records.jsonl> [<rhino_out.json> ...] [--points-file <points.jsonl>]
        one line per operation with the kernel's answer, the identities of the volumes, Rhino's answers and a verdict;
        no path of this machine and nothing of the shape (the file that is published).
  tb_tool_corpus.py summary <records.jsonl> [--json <summary.json>] [--list <list.jsonl>]

The files of the corpus are only read as text; nothing in them is run.
"""
import argparse, collections, hashlib, json, os, re, statistics, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
SEED = "measure40"
LAYERS = ["<=6", "7-20", "21-50", "51-100", "101+"]
GENERIC = [["cx", "cy", "cz", "co"], ["bc", "be", "bf", "br"], ["s0", "s1"], ["m0", "m1"]]
FAMILY = {"cx": "cylinder", "cy": "cylinder", "cz": "cylinder", "co": "cylinder (oblique)", "bc": "box", "be": "box", "bf": "box", "br": "box (turned)",
          "s0": "ball", "s1": "ball", "m0": "moved copy", "m1": "moved copy (turned)", "fb0": "flush box", "fb1": "flush box", "fc0": "coaxial cylinder", "fc1": "coaxial cylinder", "fc2": "coaxial cylinder (same radius)"}
OPS = ["union", "intersection", "difference"]


def layer(n): return 0 if n <= 6 else 1 if n <= 20 else 2 if n <= 50 else 3 if n <= 100 else 4
def load(path): return [json.loads(l) for l in open(path, encoding="utf-8") if l.strip()]
def digest(key, k): return hashlib.sha256(("%s|%s|%d" % (SEED, key, k)).encode()).digest()
def sid(r): return re.sub(r"[^A-Za-z0-9]", "_", r["file"].split("/")[-1]) + "_%d" % r["k"]


def paths(data):
    """key of the records (abc/<name>, pmi/<dir>/<name>, d2mi/<name>) -> the file under --data"""
    m = {}
    for top, key in (("abc/files", "abc"), ("caxif/pmi", "pmi"), ("caxif/d2mi", "d2mi")):
        base = os.path.join(data, top)
        for d, _, fs in os.walk(base):
            for f in fs:
                if not f.lower().endswith((".step", ".stp")): continue
                stem = os.path.splitext(f)[0].replace(" ", "_"); rel = os.path.relpath(os.path.join(d, f), data).replace("\\", "/")
                if key == "abc": m["abc/" + stem] = rel
                else:
                    parts = os.path.relpath(d, base).replace("\\", "/").replace(" ", "_").split("/")
                    for i in range(len(parts) + 1): m.setdefault(key + "/" + "/".join(parts[i:] + [stem]).lstrip("/"), rel)
    return m


def call(args, timeout, env=None):
    t0 = time.time()
    try:
        p = subprocess.run(args, capture_output=True, timeout=timeout, env=env); text = p.stdout.decode("utf-8", "replace").strip()
        try: rec = json.loads(text)
        except ValueError: rec = {"status": "crash", "returncode": p.returncode, "partial": text[:3000]}
    except subprocess.TimeoutExpired as e:
        rec = {"status": "stuck", "partial": (e.stdout or b"").decode("utf-8", "replace")[:3000]}
    rec["wall"] = round(time.time() - t0, 3); return rec


def cmd_list(a):
    faces = {}; ok = set()
    for r in load(a.path):
        if r["step"] == "count" and r["status"] == "ok":
            for k, n in enumerate(r["file_faces"]): faces[(r["file"], k)] = n
        if r["step"] in ("read", "tbread") and r["status"] == "read": ok.add((r["file"], r["k"]))
    pm = paths(a.data); exe = os.path.abspath(a.exe)
    done = {}
    if os.path.exists(a.out):
        for r in load(a.out): done.setdefault((r["file"], r["k"]), []).append(r)
    out = open(a.out, "a", encoding="utf-8", newline="\n")
    for L in range(5):
        cand = [x for x in ok if layer(faces[x]) == L]; byfile = collections.defaultdict(list)
        for x in cand: byfile[x[0]].append(x)
        ranked = []
        for f, xs in byfile.items():
            xs.sort(key=lambda x: digest(*x))
            for i, x in enumerate(xs): ranked.append((i, digest(*x), x))
        ranked.sort(); order = [x for _, _, x in ranked]
        got = sum(1 for x in order if x in done and done[x][0].get("probe") == "probed"); pos = 0
        print("layer %s: %d solids of %d files; %d probed before" % (LAYERS[L], len(order), len(byfile), got), flush=True)

        def probe(x):
            if x[0] not in pm: return x, {"status": "no file"}
            return x, call([exe, "probe", os.path.join(a.data, pm[x[0]]), str(x[1])] + ([] if digest(*x)[4] % 3 == 0 else ["noflat"]), 600)

        while got < a.per and pos < len(order):
            batch = [x for x in order[pos:pos + max(1, min(a.per - got, 8))]]; pos += len(batch)
            todo = [x for x in batch if x not in done]
            with ThreadPoolExecutor(a.jobs) as ex:
                for x, p in ex.map(probe, todo):
                    h = digest(*x); rank = order.index(x)
                    base = {"file": x[0], "k": x[1], "faces": faces[x], "layer": L, "rank": rank, "probe": p.get("status"), "probe_wall": p["wall"] if "wall" in p else None}
                    if p.get("status") != "probed":
                        base["why"] = (p.get("why") or p.get("partial") or "")[:300]; out.write(json.dumps(base) + "\n"); out.flush(); done[x] = [base]; continue
                    base.update({"anchor": p["anchor_at"], "anchor_how": "table" if 0 <= p["anchor"] < 16 else "under a face" if p["anchor"] >= 16 else "none", "via": p["via"], "tb_faces": p["solid"]["faces"], "read_seconds": p["read_seconds"]})
                    tools = [(fam[h[i] % len(fam)], "generic", "-") for i, fam in enumerate(GENERIC)]
                    if h[4] % 3 == 0:
                        if "flat" in p: tools.append((["fb0", "fb1"][h[5] % 2], "flush", "%d,%d,%d" % (p["flat"]["surf"], p["flat"]["cand"], p["flat"]["sign"])))
                        if "cyl" in p: tools.append((["fc0", "fc1", "fc2"][h[6] % 3], "flush", "%d" % p["cyl"]["surf"]))
                    base["has_flat"] = "flat" in p; base["has_cyl"] = "cyl" in p; base["flush_drawn"] = h[4] % 3 == 0
                    rows = []
                    for t, cls, feat in tools:
                        r = dict(base); r.update({"tool": t, "class": cls, "feat": feat}); rows.append(r); out.write(json.dumps(r) + "\n")
                    out.flush(); done[x] = rows
            got = sum(1 for x in order[:pos] if done[x][0].get("probe") == "probed")
        print("  -> %d probed, %d not, of the first %d" % (got, sum(1 for x in order[:pos] if done[x][0].get("probe") != "probed"), pos), flush=True)


def jobs_of(lst, max_seq=None):
    rows = [r for r in lst if r.get("probe") == "probed"]
    # (rank of the solid among the probed of its layer: what is done at any time is as many solids of every layer)
    seq = {}
    for L in range(5):
        ks = sorted({(r["rank"], r["file"], r["k"]) for r in rows if r["layer"] == L})
        for i, (_, f, k) in enumerate(ks): seq[(f, k)] = i
    order = {t: i for i, t in enumerate(sum(GENERIC, []) + ["fb0", "fb1", "fc0", "fc1", "fc2"])}
    rows.sort(key=lambda r: (seq[(r["file"], r["k"])], r["layer"], order[r["tool"]]))
    for r in rows: r["seq"] = seq[(r["file"], r["k"])]
    return [r for r in rows if max_seq is None or r["seq"] < max_seq]


def cmd_run(a):
    lst = jobs_of(load(a.path), a.max_seq); pm = paths(a.data); exe = os.path.abspath(a.exe); os.makedirs(a.files, exist_ok=True)
    done = set()
    if os.path.exists(a.out):
        for r in load(a.out): done.add((r["file"], r["k"], r["tool"], r["op"]))
    inflight = set()
    jobs = []
    for r in lst:
        for op in (0, 1, 2):
            if (r["file"], r["k"], r["tool"], op) not in done: jobs.append((r, op))
    print("operations to run: %d (%d done before)" % (len(jobs), len(done)), flush=True)
    env = dict(os.environ); env["TB_POINTS"] = str(a.points); env["TB_POINTS_LIMIT"] = str(a.points_limit); env["TB_TOOL_LIMIT"] = str(a.limit)

    def one(job):
        r, op = job; s = sid(r); pa = os.path.join(a.files, s + "_a.step"); pb = os.path.join(a.files, "%s_%s_b.step" % (s, r["tool"])); pr = os.path.join(a.files, "%s_%s_op%d_r.step" % (s, r["tool"], op))
        args = [exe, "run", os.path.join(a.data, pm[r["file"]]), str(r["k"]), r["tool"], str(op), r["anchor"], r["feat"], "--r", pr]
        if op == 0: args += ["--b", pb]
        mine = op == 0 and s not in inflight and not os.path.exists(pa)
        if mine: inflight.add(s); args += ["--a", pa]
        if os.path.exists(pr): os.remove(pr)
        rec = {k: r[k] for k in ("file", "k", "faces", "layer", "rank", "seq", "tool", "class")}; rec["op"] = op
        o = call(args, a.limit + 240, env)
        if mine: inflight.discard(s)
        if o["status"] in ("stuck", "crash") and o.get("partial"):  # (what was printed before the end: was the Boolean done?)
            part = o["partial"]; m = re.search(r'"seconds": ([0-9.]+), "contact": (-?\d+), "result": (\{[^}]*\}), "solved": true', part)
            if m: o["after"] = o["status"]; o["status"] = "solved"; o["seconds"] = float(m.group(1)); o["result"] = json.loads(m.group(3))
            m = re.search(r'"solid": (\{[^}]*\})', part)
            if m: o["solid"] = json.loads(m.group(1))
        rec.update(o); return rec

    t0 = time.time(); n = 0
    with open(a.out, "a", encoding="utf-8", newline="\n") as f, ThreadPoolExecutor(a.jobs) as ex:
        for rec in ex.map(one, jobs):
            f.write(json.dumps(rec) + "\n"); f.flush(); n += 1
            if n % 20 == 0: print("  %d / %d, %.0f s; last: seq %d layer %d %s op %d %s" % (n, len(jobs), time.time() - t0, rec["seq"], rec["layer"], rec["tool"], rec["op"], rec["status"]), flush=True)
    print("done")


def groups(recs):
    g = collections.OrderedDict()
    for r in recs: g.setdefault((r["file"], r["k"], r["tool"]), {})[r["op"]] = r
    return g


def cmd_job(a):
    recs = load(a.path); g = groups(recs); afile = {}
    for r in recs:
        if r.get("a", {}).get("write") == "written": afile[(r["file"], r["k"])] = r["a"]["path"]
    ps = []; left = 0; moved = 0; pm = paths(a.data); ameta = {}; boxes = {}
    for r in recs:
        if r.get("a", {}).get("write") == "written": ameta[(r["file"], r["k"])] = r["a"]["written"]["unit_metres"]
    for (f, k, tool), ops in g.items():
        o0 = ops.get(0, {}); pa = afile.get((f, k)); pb = o0.get("b", {}).get("path") if o0.get("b", {}).get("write") == "written" else None
        p = {"id": "%s_%s" % (sid({"file": f, "k": k}), tool), "ops": {}}
        if pa and not pb and tool in ("m0", "m1"):  # (the kernel did not make the moved copy: Rhino moves its own reading of the solid by the same motion)
            if (f, k) not in boxes: boxes[(f, k)] = call([os.path.abspath(a.exe), "probe", os.path.join(a.data, pm[f]), str(k), "noflat"], 600).get("box")
            bx = boxes[(f, k)]
            if bx:
                R = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
                if tool == "m1": c1, s1, c2, s2 = 3 / 5, 4 / 5, 5 / 13, 12 / 13; Z = [[c1, -s1, 0], [s1, c1, 0], [0, 0, 1]]; X = [[1, 0, 0], [0, c2, -s2], [0, s2, c2]]; R = [[sum(Z[i][m] * X[m][j] for m in range(3)) for j in range(3)] for i in range(3)]
                p["b_move"] = {"R": R, "c": [0.5 * (bx[i] + bx[3 + i]) for i in range(3)], "t": [(bx[3 + i] - bx[i]) * n / 64.0 for i, n in enumerate((11, 13, 9))]}; p["unit_metres"] = ameta[(f, k)]; pb = ""; moved += 1
        if not pa or pb is None: left += 1; continue
        p["a"] = os.path.abspath(pa); p["b"] = os.path.abspath(pb) if pb else ""
        for op in (0, 1, 2):
            r = ops.get(op)
            if r is None or r.get("status") != "solved": p["ops"][str(op)] = None
            elif r["result"]["faces"] == 0: p["ops"][str(op)] = ""
            else: w = r.get("written", {}); p["ops"][str(op)] = os.path.abspath(w["path"]) if w.get("write") == "written" else None
        ps.append(p)
    if a.slice: i, j = a.slice.split(":"); print("pairs %s of %d" % (a.slice, len(ps))); ps = ps[int(i or 0):int(j) if j else None]
    out = os.path.abspath(a.more[0]); name = os.path.splitext(os.path.basename(out))[0]; d = os.path.dirname(out); jp = os.path.join(d, "job_%s.json" % name); run = os.path.join(d, "run_%s.py" % name)
    json.dump({"pairs": ps, "out": out, "resume": bool(a.resume), "n_random": a.n_random, "per_face": a.per_face}, open(jp, "w", encoding="utf-8"), indent=1)
    src = open(os.path.join(HERE, "..", "rhino", "rhino_pairbool.py"), encoding="utf-8").read(); line = '        P["a"], A, tol = load(pj["a"]); P["b"], B, tolb = load(pj["b"])\n'
    assert src.count(line) == 1, "tools/rhino/rhino_pairbool.py has changed: the line that loads the two solids is not found"
    src = src.replace(line, MOVE_IN_RHINO)
    open(run, "w", encoding="utf-8", newline="\n").write(src.replace("@JOB@", jp))
    print("%d solids with a tool (%d left out: an operand was not written; %d moved copies that Rhino makes itself), %d results of the kernel -> %s" % (len(ps), left, moved, sum(1 for p in ps for v in p["ops"].values() if v), jp)); print(run)


# (in the copy of tools/rhino/rhino_pairbool.py: a moved copy that the kernel did not make is made by Rhino from its own reading of the solid)
MOVE_IN_RHINO = '''        P["a"], A, tol = load(pj["a"])
        if pj.get("b_move"):
            per = {"Millimeters": 1e-3, "Meters": 1.0, "Centimeters": 1e-2, "Inches": 0.0254, "Feet": 0.3048}[P["a"].get("units", "Millimeters")]; u = pj["unit_metres"] / per
            mv = pj["b_move"]; X = G.Transform.Identity
            for i in range(3):
                for j in range(3): X[i, j] = mv["R"][i][j]
                X[i, 3] = u * (mv["c"][i] + mv["t"][i] - sum(mv["R"][i][j] * mv["c"][j] for j in range(3)))
            B = []
            for x in A:
                y = x.DuplicateBrep(); y.Transform(X); B.append(y)
            P["b"] = {"moved_by_rhino": True, "objects": [describe(y) for y in B]}; tolb = tol
        else: P["b"], B, tolb = load(pj["b"])
'''


def rhino_side(op, kv, o, P, O):
    """(a), (b), (c) of tools/tb/tb_pair_rhino.py compare for one operation. kv: the kernel's volume or None (not solved).
    o: {"a": ..., "b": ..., "result": ...} as tools/tb/tb_pair_out.cpp writes them. -> dict"""
    import tb_pair_rhino as T
    row = {}; wa = o["a"]; u = T.unit_mm(P["a"], wa) if "written" in wa else 1000.0; tol = (P.get("tol") or 0) / u
    if kv is None: row["a"] = ("-", "")
    elif O.get("kernel", {}).get("empty"): row["a"] = ("empty", "the kernel's result is empty: no file")
    elif "kernel" in O: c, t, _ = T.judge_file(O["kernel"], o["result"]); row["a"] = (c, t)
    else: row["a"] = ("NOT", "result not written: %s" % o["result"].get("why", "")[:200])
    rb = O.get("rhino"); row["rhino"] = {"outcome": "not run"}
    if rb is None: row["b"] = ("-", "Rhino's Boolean was not run (an operand is not a valid closed solid in Rhino)")
    elif "error" in rb: row["b"] = ("Rhino failed", rb["error"][:100]); row["rhino"] = {"outcome": "error", "seconds": rb.get("seconds")}
    elif rb["returned"] == "None":
        row["rhino"] = {"outcome": "none", "seconds": rb["seconds"]}
        row["b"] = ("Rhino: None, the kernel: empty" if kv == 0 else "Rhino failed" if kv is not None else "-", "returned None (%.1f s)" % rb["seconds"])
    else:
        bs = rb["breps"]; n = len(bs); closed = all(b.get("solid") and b.get("valid") for b in bs)
        v = sum(b.get("volume") or 0 for b in bs) / u ** 3; area = sum(b.get("area") or 0 for b in bs) / u ** 2; err = sum(b.get("volume_err") or 0 for b in bs) / u ** 3
        row["rhino"] = {"outcome": "empty" if n == 0 else "closed" if closed else "open", "seconds": rb["seconds"], "breps": n, "faces": sum(b["faces"] for b in bs)}
        novol = any(b.get("volume") is None for b in bs)  # (Rhino's VolumeMassProperties gave nothing for a closed valid Brep)
        if n and closed and not novol: row["rhino"]["volume"] = v
        if n and closed and novol: row["rhino"]["no_volume"] = True
        if kv is None: row["b"] = ("-", "the kernel has no result")
        elif n and closed and novol: row["b"] = ("-", "Rhino gives no volume of its result (%d closed Brep(s))" % n)
        elif n == 0 and kv == 0: row["b"] = ("same", "0 Breps (nothing in common)")
        elif n == 0 and op == 2 and abs(kv - wa["volume"]) <= 1e-9 * wa["volume"]: row["b"] = ("Rhino: no intersection, the kernel: a", "an empty list; the kernel's result has the volume of a")
        elif n == 0 and op == 1 and min(abs(kv - o[s]["volume"]) / o[s]["volume"] for s in ("a", "b")) <= 1e-9: row["b"] = ("Rhino: no intersection, the kernel: the solid inside the other", "an empty list")
        # (the tool inside the solid without touching it: Rhino finds no curve of two faces and returns an empty list; the kernel returns the solid with a hollow)
        elif n == 0 and op == 2 and abs(kv - (wa["volume"] - o["b"]["volume"])) <= 1e-9 * wa["volume"]: row["b"] = ("Rhino: no intersection, the kernel: a with a hollow", "an empty list; the kernel's result has the volume of a less that of b")
        elif n == 0: row["b"] = ("Rhino: nothing", "an empty list; the kernel has a result")
        elif not closed: row["b"] = ("Rhino: open", "%d Brep(s), not all valid closed solids" % n)
        elif kv == 0: row["b"] = ("DIFFER", "Rhino %d Brep(s) of volume %.6g; the kernel: empty" % (n, v))
        else:
            dd = abs(v - kv); scale = max(abs(kv), 1e-300)
            if dd <= 1e-6 * scale + err: row["b"] = ("same", "%d Brep(s), rel %.1e" % (n, dd / scale))
            elif dd <= tol * area + err: row["b"] = ("within tol x area", "%d Brep(s), rel %.1e (tol x area, relative: %.1e)" % (n, dd / scale, tol * area / scale))
            else: row["b"] = ("DIFFER", "%d Brep(s), Rhino %.12g, rel %.2e (tol x area, relative: %.1e)" % (n, v, dd / scale, tol * area / scale))
    pc = O.get("points")
    if pc is None or kv is None: row["c"] = ("-", "")
    elif "error" in pc: row["c"] = ("error", pc["error"][:100])
    else:
        cn = pc["counts"]; ag = sum(v for k, v in cn.items() if k.endswith("agree")); df = sum(v for k, v in cn.items() if k.endswith("DIFFER")); un = sum(v for k, v in cn.items() if k.endswith("unclear"))
        row["c"] = ("agree" if df == 0 else "DIFFER", "%d agree, %d differ, %d unclear" % (ag, df, un))
    row["verdict"] = T.verdict(row) if kv is not None else "no result of the kernel"
    return row


def operand_ok(objs_rec, w):
    """is the kernel's file of an operand one valid closed solid of the kernel's volume in Rhino?"""
    import tb_pair_rhino as T
    if "written" not in w: return "not written"
    c, _, _ = T.judge_file(objs_rec, w); return c


def why_class(w):
    """a refusal by its first and its last clause, numbers left out (the clauses between say by which way the last was reached)"""
    w = re.sub(r"trimmed B-rep: ", "", w or ""); w = re.sub(r"^(unsupported: )+", "", w); w = re.sub(r"-?\d+\.\d+(e-?\d+)?", "#", w); w = re.sub(r"\(#[^)]*\)", "(#)", w); w = re.sub(r"\b\d+\b", "N", w)
    parts = [x for x in w.split(": ") if x]
    if len(parts) <= 2: return w[:260]
    return (parts[0][:130] + " ... " + ": ".join(parts[-2:])[:160])


def cmd_points(a):
    """the points on which Rhino's IsPointInside disagrees with the operation ((c) DIFFER): asked of the kernel's own exact test"""
    import tb_pair_rhino as T
    recs = load(a.path); g = groups(recs); lst = {(r["file"], r["k"], r["tool"]): r for r in load(a.list) if r.get("probe") == "probed"}; pm = paths(a.data); exe = os.path.abspath(a.exe)
    afile = {}
    for r in recs:
        if "a" in r: afile[(r["file"], r["k"])] = r["a"]
    jobs = []
    for p in a.more[1:]:
        for P in json.load(open(p, encoding="utf-8"))["pairs"]:
            for opn, O in P.get("ops", {}).items():
                bad = (O.get("points") or {}).get("differ") or []
                if not bad: continue
                key = next((k for k in g if "%s_%s" % (sid({"file": k[0], "k": k[1]}), k[2]) == P["id"]), None)
                if key is None or int(opn) not in g[key] or g[key][int(opn)].get("status") != "solved": continue
                u = T.unit_mm(P["a"], afile[key[:2]]); jobs.append((key, int(opn), bad, u))
    done = {(r["file"], r["k"], r["tool"], r["op"]) for r in load(a.more[0])} if os.path.exists(a.more[0]) else set()
    jobs = [j for j in jobs if (j[0][0], j[0][1], j[0][2], j[1]) not in done]
    print("operations with points to ask: %d (%d asked before)" % (len(jobs), len(done)), flush=True)

    def one(job):
        key, op, bad, u = job; L = lst[key]; env = dict(os.environ); env["TB_ASK"] = ";".join("%.17g,%.17g,%.17g" % tuple(x / u for x in b["p"]) for b in bad); env["TB_TOOL_LIMIT"] = "300"; env.pop("TB_POINTS", None)
        o = call([exe, "run", os.path.join(a.data, pm[key[0]]), str(key[1]), key[2], str(op), L["anchor"], L["feat"]], 900, env)
        rec = {"file": key[0], "k": key[1], "tool": key[2], "op": op, "status": o.get("status"), "points": len(bad)}
        if "asked" in o:
            want = lambda x, y: (x | y) if op == 0 else (x & y) if op == 1 else (x & (1 - y))
            rec["kernel"] = o["asked"]; rec["rhino"] = [[b["in_a"], b["in_b"], b["in_result"]] for b in bad]
            rec["kernel_told"] = sum(1 for q in o["asked"] if min(q) >= 0); rec["kernel_consistent"] = sum(1 for q in o["asked"] if min(q) >= 0 and q[2] == want(q[0], q[1]))
            rec["rhino_differs_on"] = {nm: sum(1 for q, b in zip(o["asked"], rec["rhino"]) if min(q) >= 0 and q[i] != b[i]) for i, nm in enumerate(("solid", "tool", "result"))}
        return rec

    with open(a.more[0], "a", encoding="utf-8", newline="\n") as f, ThreadPoolExecutor(a.jobs) as ex:
        for rec in ex.map(one, jobs): f.write(json.dumps(rec) + "\n"); f.flush(); print("  %s solid %d %s op %d: %d points, the kernel tells %s, consistent with its result at %s; Rhino differs on %s" % (rec["file"], rec["k"], rec["tool"], rec["op"], rec["points"], rec.get("kernel_told"), rec.get("kernel_consistent"), rec.get("rhino_differs_on")), flush=True)


def cmd_records(a):
    recs = load(a.path); g = groups(recs); rh = {}; asked = {}
    if a.points:
        for r in load(a.points): asked[(r["file"], r["k"], r["tool"], r["op"])] = r
    for p in a.more[1:]:
        d = json.load(open(p, encoding="utf-8"))
        if not d.get("done"): print("(%s: Rhino has not finished: %d so far)" % (p, len(d["pairs"])))
        for P in d["pairs"]: rh[P["id"]] = P
    afile = {}
    for r in recs:
        if "a" in r: afile[(r["file"], r["k"])] = r["a"]
    n = 0
    with open(a.more[0], "w", encoding="utf-8", newline="\n") as f:
        for (fl, k, tool), ops in g.items():
            any_ = next(iter(ops.values())); A = afile.get((fl, k)); B = ops.get(0, {}).get("b"); P = rh.get("%s_%s" % (sid(any_), tool))
            va = next((r["solid"]["volume"] for r in ops.values() if "solid" in r), None); vb = next((r["solid2"]["volume"] for r in ops.values() if "solid2" in r), None)
            if vb is None and tool in ("m0", "m1"): vb = va  # (a moved copy has the volume of the solid)
            if B is None and P and P.get("b", {}).get("moved_by_rhino"): B = {"volume": va, "moved_by_rhino": True}
            vol = {op: r["result"]["volume"] for op, r in ops.items() if r.get("status") == "solved"}; spread = sum((r.get("result", {}).get("volume_spread") or 0) for r in ops.values()) + sum((ops[o].get(s, {}).get("volume_spread") or 0) for o in ops for s in ("solid", "solid2")) / max(1, len(ops))
            # the common part: the kernel's intersection, or what its union / difference say of it
            common = vol.get(1); src = "kernel n" if common is not None else None
            if common is None and 0 in vol and va is not None and vb is not None: common = va + vb - vol[0]; src = "kernel u"
            if common is None and 2 in vol and va is not None: common = va - vol[2]; src = "kernel -"
            rows = {}
            if P and A and B and "written" in A and ("written" in B or B.get("moved_by_rhino")) and "a" in P and "b" in P:
                for op in (0, 1, 2):
                    O = P["ops"].get(str(op))
                    if O is None: continue
                    r = ops.get(op, {}); solved = r.get("status") == "solved"; res = r.get("written") or {"faces": 0, "volume": 0}
                    rows[op] = rhino_side(op, r["result"]["volume"] if solved else None, {"a": A, "b": B, "result": res}, P, O)
            rv = {op: rows[op]["rhino"].get("volume") if rows[op]["rhino"]["outcome"] == "closed" else (0.0 if rows[op]["rhino"]["outcome"] == "empty" and op == 1 else None) for op in rows}
            if common is None and va is not None and vb is not None:
                if rv.get(1) is not None and (rv[1] > 0 or (rv.get(0) is not None and abs(rv[0] - va - vb) <= 1e-6 * (va + vb))): common = rv[1]; src = "rhino n"
                elif rv.get(0) is not None: common = va + vb - rv[0]; src = "rhino u"
                elif rv.get(2) is not None: common = va - rv[2]; src = "rhino -"
            if common is None or va is None or vb is None: cls = "unknown"
            else:
                eps = 1e-7 * min(va, vb) + spread
                cls = "apart" if common <= eps else "nested" if common >= min(va, vb) - eps else "cut"
            ident = {}
            if va is not None and vb is not None:
                tolv = 1e-7 * max(va, vb) + 4 * spread
                if 0 in vol and 1 in vol: ident["u+n=a+b"] = abs(vol[0] + vol[1] - va - vb) <= tolv
                if 2 in vol and 1 in vol: ident["-=a-n"] = abs(vol[2] + vol[1] - va) <= tolv
                if 0 in vol and 2 in vol: ident["u=-+b"] = abs(vol[0] - vol[2] - vb) <= tolv
            for op in sorted(ops):
                r = ops[op]; solved = r.get("status") == "solved"
                o = {"file": fl, "k": k, "faces": r["faces"], "layer": r["layer"], "seq": r["seq"], "tool": tool, "class": r["class"], "family": FAMILY[tool], "op": OPS[op], "status": r["status"], "wall": r.get("wall")}
                for key in ("seconds", "read_seconds", "tool_seconds", "via", "stage", "same_planes", "contact", "after", "limit"):
                    if key in r: o[key] = r[key]
                if r.get("why"): o["why"] = r["why"][:400]; o["why_class"] = why_class(r["why"])
                if r["status"] == "crash": o["returncode"] = r.get("returncode")
                # (a tool of this measure that is no solid: a ball of radius 0 or a box without an inside, for a solid whose edges lie in one plane; fc2 where the radius has no rational root)
                if any(x.get("tool_formula") == 0 for x in ops.values()) or (r["status"] == "no tool" and tool not in ("m0", "m1")): o["left_out"] = "the tool cannot be made"
                o["volume_a"] = va; o["volume_b"] = vb; o["tb_faces"] = r.get("solid", {}).get("faces")
                if solved: o["volume"] = r["result"]["volume"]; o["result_faces"] = r["result"]["faces"]
                if "points" in r: o["points"] = {x: r["points"][x] for x in ("asked", "told", "wrong")}
                o["common"] = common; o["common_from"] = src; o["placement"] = cls
                if solved and va is not None and vb is not None:
                    v = r["result"]["volume"]; e = 1e-7 * max(va, vb) + spread
                    o["trivial"] = "empty" if v <= e else "a" if abs(v - va) <= e and cls != "cut" else "b" if abs(v - vb) <= e and cls != "cut" else "a + b" if abs(v - va - vb) <= e else "a with a hole in it" if cls == "nested" and op == 2 and vb < va else ""
                    bad = [nm for nm, okv in ident.items() if not okv and ((op == 0 and "u" in nm) or (op == 1 and "n" in nm) or (op == 2 and "-" in nm))]
                    o["identities"] = "ok" if ident and not bad else "FAIL: " + ", ".join(bad) if bad else "-"
                    if "written" in r:
                        o["write"] = r["written"].get("write") if r["result"]["faces"] else "empty"
                        if r["written"].get("written"): o["write_seam_faces"] = r["written"]["written"].get("seam_faces"); o["write_solids"] = r["written"]["written"].get("solids"); o["write_voids"] = r["written"]["written"].get("voids")
                if op in rows:
                    w = rows[op]; o["rhino"] = w["rhino"]; o["rhino_a_file"] = operand_ok(P["a"], A); o["rhino_b_file"] = "moved by Rhino" if B.get("moved_by_rhino") else operand_ok(P["b"], B)
                    o["a"] = list(w["a"]); o["b"] = list(w["b"]); o["c"] = list(w["c"]); o["verdict"] = w["verdict"]
                    q = asked.get((fl, k, tool, op))
                    if q and "kernel" in q:  # (the points of (c) DIFFER, asked of the kernel's exact test)
                        o["c_kernel"] = {x: q[x] for x in ("points", "kernel_told", "kernel_consistent", "rhino_differs_on")}
                        if o["c"][0] == "DIFFER" and o["a"][0] not in ("NOT", "BEYOND") and o["b"][0] not in ("DIFFER", "Rhino: nothing") and q["kernel_told"] == q["points"] == q["kernel_consistent"]:
                            o["verdict"] = "confirmed" if (o["a"][0] in ("same", "within") or o["b"][0] in ("same", "within tol x area")) else "not judged"; o["c_note"] = "Rhino's point test differs at %d point(s); the kernel's exact test of the same points agrees with its result" % q["points"]
                elif P is not None: o["rhino"] = {"outcome": "not run"}; o["rhino_a_file"] = operand_ok(P["a"], A) if A and "a" in P else "-"; o["rhino_b_file"] = operand_ok(P["b"], B) if B and "b" in P else "-"
                f.write(json.dumps(o) + "\n"); n += 1
    print("%d operations -> %s" % (n, a.more[0]))


def pct(a, b): return "%d / %d (%.1f%%)" % (a, b, 100.0 * a / b) if b else "0 / 0"
def q(xs, p): xs = sorted(xs); return xs[min(len(xs) - 1, int(p * len(xs)))] if xs else None


def cmd_summary(a):
    R = load(a.path); na = [r for r in R if r.get("left_out")]
    if na: print("left out: %d operations whose tool this measure cannot make (%s)" % (len(na), dict(collections.Counter(r["tool"] for r in na))))
    R = [r for r in R if not r.get("left_out")]; S = {"operations": len(R), "left_out": {"n": len(na), "tools": dict(collections.Counter(r["tool"] for r in na))}}
    kst = lambda r: "solved" if r["status"] == "solved" else "refused" if r["status"] in ("refused", "no tool") else "timeout" if r["status"] in ("timeout", "stuck", "tool timeout") else "error"
    rok = lambda r: r.get("rhino", {}).get("outcome")
    wrong = lambda r: r["status"] == "solved" and (r.get("verdict") == "DIFFER" or str(r.get("identities", "")).startswith("FAIL") or (r.get("points") or {}).get("wrong", 0) > 0)

    def table(title, rows, keyf, keys=None):
        print("\n" + title); print("| | ops | kernel solved | refused | timeout | error | Rhino ran | Rhino closed | both | volumes agree | DIFFER |"); print("|---|---|---|---|---|---|---|---|---|---|---|")
        by = collections.defaultdict(list); out = {}
        for r in rows: by[keyf(r)].append(r)
        for kx in (keys or sorted(by, key=str)) + ["all"]:
            rs = rows if kx == "all" else by.get(kx, [])
            if not rs: continue
            c = collections.Counter(kst(r) for r in rs); ran = [r for r in rs if rok(r) not in (None, "not run")]; rc = [r for r in ran if rok(r) == "closed"]
            both = [r for r in rs if r["status"] == "solved" and rok(r) == "closed"]; agree = [r for r in both if r.get("b", ["", ""])[0] in ("same", "within tol x area")]; dif = [r for r in rs if wrong(r)]
            print("| %s | %d | %s | %d | %d | %d | %d | %s | %d | %d | %d |" % (kx, len(rs), pct(c["solved"], len(rs)), c["refused"], c["timeout"], c["error"], len(ran), pct(len(rc), len(ran)), len(both), len(agree), len(dif)))
            out[str(kx)] = {"ops": len(rs), "solved": c["solved"], "refused": c["refused"], "timeout": c["timeout"], "error": c["error"], "rhino_ran": len(ran), "rhino_closed": len(rc), "both": len(both), "agree": len(agree), "differ": len(dif)}
        return out

    gen = [r for r in R if r["class"] == "generic"]; fl = [r for r in R if r["class"] == "flush"]
    print("operations: %d (generic %d, flush %d); solids: %d" % (len(R), len(gen), len(fl), len({(r["file"], r["k"]) for r in R})))
    S["placement"] = dict(collections.Counter(r["placement"] for r in R if r["op"] == "union")); print("placement of solid and tool (per solid and tool): %s" % S["placement"])
    S["placement_from"] = dict(collections.Counter(str(r.get("common_from")) for r in R if r["op"] == "union")); print("  told by: %s" % S["placement_from"])
    cut = [r for r in gen if r["placement"] == "cut"]
    S["generic_by_placement"] = table("generic tools, by placement", gen, lambda r: r["placement"], ["cut", "nested", "apart", "unknown"])
    S["cut_by_layer"] = table("generic tools that cut (0 < common part < the smaller), by layer", cut, lambda r: LAYERS[r["layer"]], LAYERS)
    S["cut_by_family"] = table("generic tools that cut, by tool", cut, lambda r: r["family"])
    S["cut_by_op"] = table("generic tools that cut, by operation", cut, lambda r: r["op"], OPS)
    S["generic_by_layer"] = table("generic tools, all placements, by layer", gen, lambda r: LAYERS[r["layer"]], LAYERS)
    S["flush_by_family"] = table("flush tools, by tool", fl, lambda r: r["family"])
    S["flush_by_placement"] = table("flush tools, by placement", fl, lambda r: r["placement"], ["cut", "nested", "apart", "unknown"])
    print("\nlayer x tool (generic tools that cut): kernel solved / ops")
    fams = sorted({r["family"] for r in cut}); print("| layer | " + " | ".join(fams) + " |"); print("|---|" + "---|" * len(fams)); S["cut_layer_family"] = {}
    for L in range(5):
        cells = []
        for fm in fams:
            rs = [r for r in cut if r["layer"] == L and r["family"] == fm]; cells.append("%d / %d" % (sum(r["status"] == "solved" for r in rs), len(rs))); S["cut_layer_family"]["%s|%s" % (LAYERS[L], fm)] = [sum(r["status"] == "solved" for r in rs), len(rs)]
        print("| %s | %s |" % (LAYERS[L], " | ".join(cells)))
    # per solid and tool: all three solved
    trip = collections.defaultdict(list)
    for r in cut: trip[(r["file"], r["k"], r["tool"])].append(r)
    full = sum(1 for v in trip.values() if len(v) == 3 and all(r["status"] == "solved" for r in v)); rfull = sum(1 for v in trip.values() if len(v) == 3 and all(rok(r) == "closed" for r in v)); rran = sum(1 for v in trip.values() if all(rok(r) not in (None, "not run") for r in v))
    print("\ngeneric tools that cut, per solid and tool: the kernel solved all three operations %s; Rhino closed all three %s" % (pct(full, len(trip)), pct(rfull, rran))); S["cut_triples"] = {"n": len(trip), "kernel_all3": full, "rhino_ran": rran, "rhino_all3": rfull}
    # trivial results among the solved
    S["trivial"] = dict(collections.Counter((r.get("trivial") or "a real cut") for r in gen if r["status"] == "solved")); print("\nsolved generic operations by result: %s" % S["trivial"])
    # refusals
    for name, rows in (("generic tools that cut", cut), ("all generic", gen), ("flush", fl)):
        ref = [r for r in rows if kst(r) == "refused"]; c = collections.Counter(r.get("why_class", r["status"]) for r in ref); print("\nrefusals, %s: %d" % (name, len(ref))); top = []
        for w, n in c.most_common(15):
            ex = next(r for r in ref if r.get("why_class", r["status"]) == w); lay = collections.Counter(LAYERS[r["layer"]] for r in ref if r.get("why_class", r["status"]) == w); fm = collections.Counter(r["family"] for r in ref if r.get("why_class", r["status"]) == w)
            print("  %4d  %s\n        e.g. %s solid %d, %s %s; layers %s; tools %s" % (n, w, ex["file"], ex["k"], ex["tool"], ex["op"], dict(lay), dict(fm))); top.append({"n": n, "why": w, "example": [ex["file"], ex["k"], ex["tool"], ex["op"]], "layers": dict(lay), "tools": dict(fm)})
        S["refusals " + name] = {"n": len(ref), "top": top}
    # times
    print("\ntimes of the Boolean alone (seconds), generic tools that cut"); S["times"] = {}
    for name, rows in (("kernel, solved", [r["seconds"] for r in cut if r["status"] == "solved"]), ("Rhino, closed", [r["rhino"]["seconds"] for r in cut if rok(r) == "closed"])):
        if rows: print("  %-16s n %d: median %.3f, p90 %.3f, p95 %.3f, max %.3f" % (name, len(rows), statistics.median(rows), q(rows, .9), q(rows, .95), max(rows))); S["times"][name] = {"n": len(rows), "median": statistics.median(rows), "p90": q(rows, .9), "p95": q(rows, .95), "max": max(rows)}
    both = [r for r in cut if r["status"] == "solved" and rok(r) == "closed" and r["rhino"]["seconds"] > 0]
    if both:
        ratio = [r["seconds"] / max(r["rhino"]["seconds"], 1e-3) for r in both]; print("  both solved, n %d: kernel / Rhino median %.1f, p90 %.1f, p95 %.1f; sum of kernel %.0f s, of Rhino %.0f s" % (len(ratio), statistics.median(ratio), q(ratio, .9), q(ratio, .95), sum(r["seconds"] for r in both), sum(r["rhino"]["seconds"] for r in both)))
        S["times"]["ratio"] = {"n": len(ratio), "median": statistics.median(ratio), "p90": q(ratio, .9), "p95": q(ratio, .95), "kernel_sum": sum(r["seconds"] for r in both), "rhino_sum": sum(r["rhino"]["seconds"] for r in both)}
        for L in range(5):
            rs = [r for r in both if r["layer"] == L]
            if rs: print("    layer %-7s n %3d: kernel median %.2f, Rhino median %.3f, ratio median %.1f" % (LAYERS[L], len(rs), statistics.median([r["seconds"] for r in rs]), statistics.median([r["rhino"]["seconds"] for r in rs]), statistics.median([r["seconds"] / max(r["rhino"]["seconds"], 1e-3) for r in rs])))
    # Rhino's side of the operands
    per = {}
    for r in R:
        if "rhino_a_file" in r: per[(r["file"], r["k"], r["tool"])] = (r["rhino_a_file"], r["rhino_b_file"])
    S["operands_in_rhino"] = {"a": dict(collections.Counter(v[0] for v in per.values())), "b": dict(collections.Counter(v[1] for v in per.values()))}; print("\nthe kernel's files of the operands in Rhino (per solid and tool): the solid %s; the tool %s" % (S["operands_in_rhino"]["a"], S["operands_in_rhino"]["b"]))
    S["verdicts"] = dict(collections.Counter(r.get("verdict", "Rhino not asked") for r in R if r["status"] == "solved")); print("verdicts of the solved: %s" % S["verdicts"])
    S["points"] = {"operations": sum(1 for r in R if "points" in r), "asked": sum(r["points"]["asked"] for r in R if "points" in r), "told": sum(r["points"]["told"] for r in R if "points" in r), "wrong": sum(r["points"]["wrong"] for r in R if "points" in r)}; print("the kernel's own referee by points: %s" % S["points"])
    S["identities"] = dict(collections.Counter(r.get("identities", "-") for r in R if r["status"] == "solved")); print("identities of the volumes: %s" % S["identities"])
    def kind(r):
        ks = []
        if str(r.get("identities", "")).startswith("FAIL"): ks.append("an identity of the volumes fails")
        if (r.get("points") or {}).get("wrong", 0) > 0: ks.append("the kernel's own points disagree")
        if r.get("b", [""])[0] in ("DIFFER", "Rhino: nothing"): ks.append("Rhino's Boolean has another volume")
        if r.get("c", [""])[0] == "DIFFER" and not r.get("c_note"): ks.append("Rhino's points disagree")
        if r.get("a", [""])[0] in ("NOT", "BEYOND"): ks.append("the kernel's file is not the same closed solid in Rhino")
        return "; ".join(ks)
    bad = [r for r in R if wrong(r)]; print("\nto look at one by one (solved, and Rhino, an identity or a point disagrees): %d" % len(bad)); S["to_look_at"] = []
    S["to_look_at_kinds"] = dict(collections.Counter(kind(r) for r in bad)); print("  by kind: %s" % S["to_look_at_kinds"])
    S["rhino_points_settled"] = sum(1 for r in R if r.get("c_note")); print("  (settled before: %d operations where only Rhino's point test differed and the kernel's exact test of those points agrees with its result)" % S["rhino_points_settled"])
    for r in bad:
        print("  %s solid %d %s %s [%s, layer %s, %s]: kernel %.9g; identities %s; points %s; (a) %s (b) %s (c) %s" % (r["file"], r["k"], r["tool"], r["op"], r["class"], LAYERS[r["layer"]], r["placement"], r["volume"], r.get("identities"), r.get("points"), [str(x)[:260] for x in r.get("a", [])], r.get("b"), r.get("c")))
        S["to_look_at"].append(dict({k: r.get(k) for k in ("file", "k", "tool", "op", "class", "placement", "volume", "identities", "points", "a", "b", "c", "c_kernel", "write_seam_faces")}, kind=kind(r)))
    # Rhino closed, the kernel not: what the kernel misses
    miss = [r for r in cut if r["status"] != "solved" and rok(r) == "closed"]; print("\ngeneric tools that cut: Rhino closed and the kernel did not: %d; the kernel solved and Rhino did not close: %d" % (len(miss), sum(1 for r in cut if r["status"] == "solved" and rok(r) not in (None, "not run", "closed")))); S["rhino_only"] = len(miss); S["kernel_only"] = sum(1 for r in cut if r["status"] == "solved" and rok(r) not in (None, "not run", "closed"))
    # the headline: generic tools that cut; and with the placements nobody told (neither the kernel nor Rhino has a result) counted as not solved
    unk = [r for r in gen if r["placement"] == "unknown"]; cs = sum(r["status"] == "solved" for r in cut); cr = [r for r in cut if rok(r) not in (None, "not run")]; cb = [r for r in cut if r["status"] == "solved" and rok(r) == "closed"]
    S["headline"] = {"cut_ops": len(cut), "kernel_solved": cs, "unknown_ops": len(unk), "kernel_solved_of_cut_and_unknown": [cs, len(cut) + len(unk)], "rhino_ran": len(cr), "rhino_closed": sum(rok(r) == "closed" for r in cr),
                     "both": len(cb), "volumes_agree": sum(r.get("b", ["", ""])[0] in ("same", "within tol x area") for r in cb), "to_look_at": len([r for r in R if wrong(r)]), "to_look_at_kinds": S.get("to_look_at_kinds"), "kernel_boolean_errors": sum(1 for r in R if str(r.get("identities", "")).startswith("FAIL") or (r.get("points") or {}).get("wrong", 0) > 0), "time_ratio_median": S["times"].get("ratio", {}).get("median")}
    print("\nheadline (generic tools that cut): the kernel solved %s; counting the %d operations whose placement nobody told as cuts not solved: %s; Rhino closed %s; both %d, volumes agree %d" % (pct(cs, len(cut)), len(unk), pct(cs, len(cut) + len(unk)), pct(S["headline"]["rhino_closed"], len(cr)), len(cb), S["headline"]["volumes_agree"]))
    if a.list:
        L = load(a.list); solids = {}
        for r in L: solids[(r["file"], r["k"])] = r
        S["list"] = {"solids_probed": sum(1 for r in solids.values() if r["probe"] == "probed"), "not_read": sum(1 for r in solids.values() if r["probe"] != "probed"), "by_layer": {LAYERS[i]: [sum(1 for r in solids.values() if r["layer"] == i and r["probe"] == "probed"), sum(1 for r in solids.values() if r["layer"] == i and r["probe"] != "probed")] for i in range(5)},
                     "anchor": dict(collections.Counter(r.get("anchor_how") for r in solids.values() if r["probe"] == "probed"))}
        print("\nthe list: %s" % json.dumps(S["list"]))
    if a.json: json.dump(S, open(a.json, "w", encoding="utf-8"), indent=1); print("-> %s" % a.json)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("step", choices=["list", "run", "job", "points", "records", "summary"]); ap.add_argument("path"); ap.add_argument("more", nargs="*")
    ap.add_argument("--data", default=os.path.join(os.path.dirname(ROOT), "corpus-data")); ap.add_argument("--exe", default=os.path.join(ROOT, "build", "tb_tool_step.exe")); ap.add_argument("-j", "--jobs", type=int, default=2)
    ap.add_argument("--per", type=int, default=60); ap.add_argument("--limit", type=int, default=90); ap.add_argument("--points", type=int, default=8); ap.add_argument("--points-limit", type=int, default=8)
    ap.add_argument("--files", default=os.path.join(ROOT, "build", "toolrhino", "files")); ap.add_argument("--max-seq", type=int, default=None)
    ap.add_argument("--slice", default=""); ap.add_argument("--resume", action="store_true"); ap.add_argument("--n-random", type=int, default=200); ap.add_argument("--per-face", type=int, default=2)
    ap.add_argument("--json", default=""); ap.add_argument("--list", default=""); ap.add_argument("--points-file", dest="points", default="")
    a = ap.parse_args()
    if a.step in ("list", "run"): a.out = a.more[0]
    {"list": cmd_list, "run": cmd_run, "job": cmd_job, "points": cmd_points, "records": cmd_records, "summary": cmd_summary}[a.step](a)
