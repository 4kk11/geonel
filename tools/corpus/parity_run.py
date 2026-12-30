#!/usr/bin/env python3
"""Driver of the Rhino comparison corpus v1 (docs/PARITY.md).

  python3 tools/corpus/parity_run.py manifest [--check]    writes (or compares with) samples/parity_v1_seeds.json
  python3 tools/corpus/parity_run.py kernel [--jobs 4]     every operation in its own child process (build/parity_gen run)
  python3 tools/corpus/parity_run.py rhino  [--batch 12]   the same pairs through Rhino 8 (rhino-cli, tools/corpus/parity_rhino.py)
  python3 tools/corpus/parity_run.py referee               random points against the input solids, for the disagreements
  python3 tools/corpus/parity_run.py merge                 writes dashboard/parity.json

Raw records go to build/parity/kernel.jsonl and build/parity/rhino.jsonl (one line per operation / per pair). Both
steps skip what is already recorded, so an interrupted run continues where it stopped (delete the file to start over).
"""
import argparse, concurrent.futures, datetime, json, os, platform, random, signal, statistics, subprocess, sys, threading, time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "build", "parity")
CORPUS = os.path.join(OUT, "corpus") + "/"
WINDOWS = os.name == "nt"
GEN = os.path.join(ROOT, "build", "parity_gen" + (".exe" if WINDOWS else ""))
KERNEL = os.path.join(OUT, "kernel.jsonl")
RHINO = os.path.join(OUT, "rhino.jsonl")
REFEREE = os.path.join(OUT, "referee.jsonl")
RHINO_CLI = os.environ.get("RHINO_CLI", os.path.expanduser("~/.cargo/bin/rhino-cli"))
OPS = ["union", "intersection", "difference"]
LIMIT = 60
# how the child ends at a limit: killed by SIGPROF (processor time) / SIGALRM (clock); on Windows, where there are no
# such signals, tools/corpus/parity_gen.cpp ends itself with exit code 155 / 142. RC_KILLED: this driver stopped it.
RC_CPU, RC_CLOCK, RC_KILLED = (155, 142, 1) if WINDOWS else (-signal.SIGPROF, -signal.SIGALRM, -signal.SIGKILL)


def manifest():
    return json.load(open(CORPUS + "manifest.json", encoding="utf-8"))


def read_jsonl(path):
    if not os.path.exists(path):
        return []
    return [json.loads(l) for l in open(path, encoding="utf-8") if l.strip()]


# ------------------------------------------------------------------ the committed list of seeds
SEEDS = os.path.join(ROOT, "samples", "parity_v1_seeds.json")


def cmd_manifest(args):
    """samples/parity_v1_seeds.json: name, seed and a hash of the two STEP files of every pair (the files themselves are
    not committed). With --check: compare the corpus just generated with the committed list."""
    import hashlib
    cur = {"corpus": "Rhino comparison corpus v1", "generator": "tools/corpus/parity_gen.cpp", "base_seed": manifest()["base_seed"], "pairs": []}
    for p in manifest()["pairs"]:
        h = hashlib.sha1(open(CORPUS + p["name"] + "_A.step", "rb").read() + open(CORPUS + p["name"] + "_B.step", "rb").read()).hexdigest()[:12]
        cur["pairs"].append([p["name"], p["seed"], h])
    if args.check and os.path.exists(SEEDS):
        old = json.load(open(SEEDS, encoding="utf-8"))["pairs"]
        names = [a[0] for a in old] == [a[0] for a in cur["pairs"]]
        diff = [a[0] for a, b in zip(old, cur["pairs"]) if a != b]
        if not names:
            sys.exit("parity: the generator no longer produces the committed list of pairs (samples/parity_v1_seeds.json)")
        print("parity: %d pairs, the same names and seeds as the committed list; %d pairs whose STEP text differs%s" % (len(old), len(diff), " (the last digit of a printed double may differ between platforms): " + ", ".join(diff[:5]) if diff else ""))
        return
    with open(SEEDS, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({k: v for k, v in cur.items() if k != "pairs"})[:-1] + ', "pairs": [\n' + ",\n".join(" " + json.dumps(a) for a in cur["pairs"]) + "\n]}\n")
    print("written:", SEEDS)


# ------------------------------------------------------------------ kernel
def run_one(pair, op):
    t0 = time.time()
    try:
        p = subprocess.run([GEN, "run", str(pair["id"]), str(op)], capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=4 * LIMIT + 200)
        rc, text, err = p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired as e:
        rc, text, err = RC_KILLED, (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or ""), ""
    rec = {"name": pair["name"], "pair": pair["id"], "op": op, "process_wall": round(time.time() - t0, 3)}
    line = text.strip().splitlines()[-1] if text.strip() else ""
    try:
        rec.update(json.loads(line))
    except ValueError:
        # the child died: before the Boolean ended (SIGPROF / SIGALRM: the limit) or while its result was being measured
        if '"status": "solved"' in line:
            rec["status"] = "solved"; rec["measure_error"] = "died while measuring the result (%s)" % ("exit code %d" % rc if WINDOWS else "signal %d" % -rc)
            try:
                rec["seconds"] = float(line.split('"seconds": ')[1].split(",")[0])
            except (IndexError, ValueError):
                pass
        elif rc in (RC_CPU, RC_CLOCK):  # 60 s of processor time, or 240 s on the clock
            rec["status"] = "timeout"; rec["seconds"] = LIMIT; rec["limit"] = "processor time" if rc == RC_CPU else "clock"
        else:  # ("signal": the number of the signal; on Windows the exit code as it is, e.g. 3221225477 = 0xC0000005, an access violation)
            rec["status"] = "crashed"; rec["signal"] = rc if WINDOWS else -rc; rec["tail"] = (text + err)[-300:]
    return rec


def cmd_kernel(args):
    pairs = manifest()["pairs"]
    done = {(r["pair"], r["op"]) for r in read_jsonl(KERNEL)}
    todo = [(p, k) for p in pairs for k in range(3) if (p["id"], k) not in done]
    random.Random(1).shuffle(todo)  # (so that an interrupted run is a fair sample of the corpus)
    if args.max:
        todo = todo[: args.max]
    print("kernel: %d operations to run, %d already recorded, %d at a time" % (len(todo), len(done), args.jobs), flush=True)
    lock = threading.Lock(); n = [0]; t0 = time.time()
    with open(KERNEL, "a", encoding="utf-8", newline="\n") as f, concurrent.futures.ThreadPoolExecutor(args.jobs) as ex:
        for rec in ex.map(lambda pk: run_one(*pk), todo):
            with lock:
                f.write(json.dumps(rec) + "\n"); f.flush(); n[0] += 1
                if n[0] % 20 == 0 or rec["status"] in ("crashed",):
                    print("  %d / %d  (%.0f s)  last: %s %s %s" % (n[0], len(todo), time.time() - t0, rec["name"], OPS[rec["op"]], rec["status"]), flush=True)
    print("kernel: done in %.0f s" % (time.time() - t0))


# ------------------------------------------------------------------ Rhino
def rhino_call(header, timeout):
    src = header + open(os.path.join(ROOT, "tools", "corpus", "parity_rhino.py"), encoding="utf-8").read()
    params = json.dumps({"source": src, "result_expression": "json.dumps(out)"})
    try:
        p = subprocess.run([RHINO_CLI, "--timeout", str(timeout), "call", "rhino.run_python", params], capture_output=True, text=True, timeout=timeout + 30)
        d = json.loads(p.stdout)
        if not d.get("success"):
            return None, str(d.get("error") or d)[:500]
        return json.loads(d["result"]), None
    except (subprocess.TimeoutExpired, ValueError) as e:
        return None, repr(e)[:300]


def rhino_wait():
    for _ in range(60):
        if subprocess.run([RHINO_CLI, "ping"], capture_output=True, text=True).returncode == 0:
            return True
        time.sleep(10)
    return False


def cmd_rhino(args):
    if not rhino_wait():
        sys.exit("Rhino does not answer (rhino-cli ping). Start Rhino 8 with the RhinoCli plugin and run this step again.")
    names = [p["name"] for p in manifest()["pairs"]]
    done = {r["name"] for r in read_jsonl(RHINO)}
    todo = [n for n in names if n not in done]
    print("rhino: %d pairs to run, %d already recorded" % (len(todo), len(done)), flush=True)
    batch = args.batch
    with open(RHINO, "a", encoding="utf-8", newline="\n") as f:
        while todo:
            chunk = todo[:batch]
            res, err = rhino_call("CORPUS=%r\nNAMES=%r\nBUDGET=%d\nMODE='bool'\n" % (CORPUS, chunk, args.budget), args.timeout)
            if res is None or len(res) == 0:
                print("  batch of %d failed: %s" % (len(chunk), err), flush=True)
                if len(chunk) == 1:  # one pair alone does not come back: record that, and wait until Rhino answers again
                    f.write(json.dumps({"name": chunk[0], "error": "no answer from Rhino within %d s: %s" % (args.timeout, err)}) + "\n"); f.flush(); todo = todo[1:]
                    if not rhino_wait():
                        sys.exit("Rhino stopped answering")
                else:
                    batch = 1
                    rhino_wait()
                continue
            for r in res:
                f.write(json.dumps(r) + "\n")
            f.flush(); todo = todo[len(res):]
            if len(res) == len(chunk) and batch < args.batch:
                batch = min(args.batch, batch * 2)
            print("  %d pairs left" % len(todo), flush=True)


def cmd_referee(args):
    data = json.load(open(os.path.join(ROOT, "dashboard", "parity.json"), encoding="utf-8"))
    names = sorted({d["name"] for d in data["disagreements"]} - {r["name"] for r in read_jsonl(REFEREE)})
    print("referee: %d pairs" % len(names))
    with open(REFEREE, "a", encoding="utf-8", newline="\n") as f:
        for i in range(0, len(names), 4):
            res, err = rhino_call("CORPUS=%r\nNAMES=%r\nBUDGET=%d\nMODE='referee'\nREFEREE_N=%d\n" % (CORPUS, names[i:i + 4], 100000, args.n), 900)
            if res is None:
                print("  failed:", err); continue
            for r in res:
                f.write(json.dumps(r) + "\n")
            f.flush()


# ------------------------------------------------------------------ merge
REL_QUAD = 1e-6   # the kernel's own volumes are double-precision quadrature (docs/STATUS.md: about 1e-6 on the free-form path)
IDENT_REL = 1e-5  # bound of the kernel's own identities, relative to V(A) + V(B)


def pct(xs, p):
    if not xs:
        return None
    xs = sorted(xs); k = (len(xs) - 1) * p; lo = int(k); hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def cmd_merge(args):
    man = manifest(); pairs = man["pairs"]
    kern = {(r["pair"], r["op"]): r for r in read_jsonl(KERNEL)}
    rh = {r["name"]: r for r in read_jsonl(RHINO)}
    ref = {r["name"]: r["referee"] for r in read_jsonl(REFEREE) if "referee" in r}
    rows = []; disagreements = []; inputs_bad = []
    for p in pairs:
        R = rh.get(p["name"]); K = [kern.get((p["id"], k)) for k in range(3)]
        tol = (R or {}).get("tol")
        vA, vB = p["volume_A"], p["volume_B"]; scale = vA + vB
        # inputs: does Rhino read the same two solids?
        input_ok = None
        if R and "A" in R:
            input_ok = all(R[s].get("valid") and R[s].get("solid") and "volume" in R[s] and abs(R[s]["volume"] - v) <= 1e-6 * v for s, v in (("A", vA), ("B", vB)))
            if not input_ok:
                inputs_bad.append({"name": p["name"], "kernel": [vA, vB], "rhino": [R["A"].get("volume"), R["B"].get("volume")], "valid": [R["A"].get("valid"), R["B"].get("valid")], "solid": [R["A"].get("solid"), R["B"].get("solid")]})
        # the identities U + I = A + B and A - I = D, on each side (None when a term is missing)
        kv = [k.get("volume") if k and k.get("status") == "solved" else None for k in K]
        k_res = [None, None]
        if kv[0] is not None and kv[1] is not None:
            k_res[0] = kv[0] + kv[1] - vA - vB
        if kv[1] is not None and kv[2] is not None:
            k_res[1] = vA - kv[1] - kv[2]
        rstate = []; rv = []
        for k in range(3):
            r = (R or {}).get(OPS[k])
            if r is None:
                rstate.append("not run"); rv.append(None)
            elif r.get("returned") == "breps":
                good = r.get("valid") and r.get("solid") and "volume" in r
                rstate.append("ok" if good else "invalid"); rv.append(r.get("volume"))
            elif r.get("returned") == "empty":
                rstate.append("empty"); rv.append(0.0)
            else:
                rstate.append("failed"); rv.append(None)
        r_res = [None, None]
        if R and "A" in R and "volume" in R["A"] and "volume" in R["B"]:
            rA, rB = R["A"]["volume"], R["B"]["volume"]
            if rstate[0] == "ok" and rstate[1] in ("ok", "empty"):
                r_res[0] = rv[0] + rv[1] - rA - rB
            if rstate[1] in ("ok", "empty") and rstate[2] in ("ok", "empty"):
                r_res[1] = rA - rv[1] - rv[2]
        ident_tol = IDENT_REL * scale
        k_ident_ok = [None if x is None else abs(x) <= ident_tol for x in k_res]
        r_ident_ok = [None if x is None else abs(x) <= ident_tol + (tol or 0) * ((R["A"].get("area", 0) + R["B"].get("area", 0)) if R and "A" in R else 0) for x in r_res]
        involved = [[0], [0, 1], [1]]  # which identities an operation appears in
        for k in range(3):
            kr = K[k]; r = (R or {}).get(OPS[k]) or {}
            row = {"pair": p["name"], "cat": p["category"], "op": OPS[k], "k": (kr or {}).get("status", "not run"), "r": rstate[k]}
            if kr:
                if "seconds" in kr: row["k_s"] = round(kr["seconds"], 4)
                if kr.get("status") == "solved":
                    for a, b in (("volume", "k_vol"), ("faces", "k_f"), ("edges", "k_e"), ("vertices", "k_v"), ("shells", "k_sh"), ("genus", "k_g")):
                        if a in kr: row[b] = kr[a]
                    if kr.get("closed") is False: row["k_open"] = True
                    if "measure_error" in kr: row["k_measure_error"] = kr["measure_error"][:120]
                elif kr.get("status") == "refused":
                    row["k_stage"] = kr.get("stage"); row["k_why"] = kr.get("reason", "")[:160]
                elif kr.get("status") == "crashed":
                    row["k_signal"] = kr.get("signal")
            if rstate[k] in ("ok", "invalid", "empty", "failed"):
                row["r_s"] = round(r.get("seconds", 0), 5)
                if rv[k] is not None: row["r_vol"] = rv[k]
                if "faces" in r: row["r_f"] = r["faces"]
            # ---- the verdict of this operation
            verdict = None
            ksolved = kr is not None and kr.get("status") == "solved" and "volume" in kr
            if not R or "A" not in R:
                verdict = "rhino not run"
            elif not kr:
                verdict = "kernel not run"
            elif not ksolved:
                verdict = {"refused": "kernel refused", "timeout": "kernel timeout", "crashed": "kernel crashed", "error": "kernel crashed"}.get(kr.get("status"), "kernel unmeasured")
                if rstate[k] in ("failed", "invalid"): verdict += ", rhino failed too"
            elif kr.get("closed") is False:
                verdict = "kernel result not closed"
            elif rstate[k] in ("failed", "invalid"):
                verdict = "rhino failed, kernel solved" if rstate[k] == "failed" else "rhino invalid or open, kernel solved"
                ids = [k_ident_ok[i] for i in involved[k]]
                row["k_identities"] = "hold" if all(x is True for x in ids) else "fail" if any(x is False for x in ids) else "not available"
            else:
                diff = kr["volume"] - rv[k]
                bound = (tol or 0) * r.get("area", 0.0) + r.get("volume_err", 0.0) + REL_QUAD * max(abs(kr["volume"]), scale * 1e-3)
                row["diff"] = diff; row["bound"] = bound
                ref_scale = max(abs(kr["volume"]), abs(rv[k]))
                row["rel"] = abs(diff) / ref_scale if ref_scale > 0 else 0.0
                if abs(diff) <= bound:
                    verdict = "pass"
                elif rstate[k] == "empty":
                    # Rhino's convention: an empty array when the two boundaries do not cross (also where the true result
                    # is A, A with a cavity, or the inner solid). Compare with what Rhino's own union implies instead.
                    implied = None
                    if rstate[0] == "ok" and R and "volume" in R["A"]:
                        implied = (R["A"]["volume"] + R["B"]["volume"] - rv[0]) if k == 1 else (rv[0] - R["B"]["volume"])
                    if implied is not None:
                        row["r_implied"] = implied
                    ub = (tol or 0) * (R[OPS[0]].get("area", 0.0) if rstate[0] == "ok" else 0) + REL_QUAD * scale
                    verdict = "rhino returned nothing, kernel agrees with rhino's union" if implied is not None and abs(kr["volume"] - implied) <= bound + ub else "rhino returned nothing, kernel solved"
                else:
                    kid = [k_ident_ok[i] for i in involved[k]]; rid = [r_ident_ok[i] for i in involved[k]]
                    k_bad = any(x is False for x in kid); r_bad = any(x is False for x in rid)
                    k_good = all(x is True for x in kid); r_good = all(x is True for x in rid)
                    who = "undecided"
                    if k_bad and r_good: who = "kernel"
                    elif r_bad and k_good: who = "rhino"
                    rf = ref.get(p["name"])
                    if rf and rf["n"] > 0:  # the referee: random points against the two input solids
                        n = rf["n"]; est = {"A": rf["in_A"], "B": rf["in_B"], "I": rf["in_both"]}
                        cnt = est["A"] + est["B"] - est["I"] if k == 0 else est["I"] if k == 1 else est["A"] - est["I"]
                        frac = cnt / n; v_ref = frac * rf["box_volume"]; sigma = rf["box_volume"] * (max(frac * (1 - frac), 1.0 / n) / n) ** 0.5
                        row["referee"] = v_ref; row["referee_sigma"] = sigma
                        k_far = abs(kr["volume"] - v_ref) > 4 * sigma; r_far = abs(rv[k] - v_ref) > 4 * sigma
                        if who == "undecided":
                            if k_far and not r_far: who = "kernel"
                            elif r_far and not k_far: who = "rhino"
                        row["referee_says"] = "kernel far" if k_far and not r_far else "rhino far" if r_far and not k_far else "both far" if k_far else "cannot tell"
                    verdict = {"kernel": "WRONG ANSWER (kernel)", "rhino": "disagreement, rhino wrong", "undecided": "disagreement, undecided"}[who]
                    disagreements.append({"name": p["name"], "op": OPS[k], "verdict": verdict, "kernel_volume": kr["volume"], "rhino_volume": rv[k], "difference": diff, "bound": bound,
                                          "kernel_residuals": {"U+I-A-B": k_res[0], "A-I-D": k_res[1]}, "rhino_residuals": {"U+I-A-B": r_res[0], "A-I-D": r_res[1]},
                                          "identity_bound": ident_tol, "referee": row.get("referee"), "referee_sigma": row.get("referee_sigma"), "referee_says": row.get("referee_says"),
                                          "A": p["A"], "B": p["B"]})
            row["verdict"] = verdict
            if ksolved and rstate[k] in ("ok", "empty") and verdict.startswith("pass") and row.get("k_s", 0) > 0 and row.get("r_s", 0) > 0:
                row["ratio"] = round(row["k_s"] / row["r_s"], 3)
            # the kernel's own identities, where it solved (independent of Rhino)
            if ksolved:
                ids = [k_ident_ok[i] for i in involved[k]]
                if any(x is False for x in ids): row["k_identity_fail"] = True
            rows.append(row)

    def summary(rs):
        n = len(rs); c = {}
        for r in rs:
            c[r["verdict"]] = c.get(r["verdict"], 0) + 1
        ratios = [r["ratio"] for r in rs if "ratio" in r]
        rels = [r["rel"] for r in rs if r["verdict"] == "pass" and "rel" in r]
        npass = c.get("pass", 0)
        s = {"operations": n, "pass": npass, "pass_rate": round(npass / n, 4) if n else None,
             "wrong_answers": c.get("WRONG ANSWER (kernel)", 0) + c.get("kernel result not closed", 0),
             "time_ratio_median": None if not ratios else round(statistics.median(ratios), 2), "time_ratio_p95": None if not ratios else round(pct(ratios, 0.95), 2),
             "time_ratio_over": len(ratios),
             "kernel": {k: sum(1 for r in rs if r["k"] == k) for k in ("solved", "refused", "timeout", "crashed", "error", "not run") if any(r["k"] == k for r in rs)},
             "rhino": {k: sum(1 for r in rs if r["r"] == k) for k in ("ok", "empty", "failed", "invalid", "not run") if any(r["r"] == k for r in rs)},
             "verdicts": dict(sorted(c.items(), key=lambda kv: -kv[1])),
             "pass_including_implied_by_rhino_union": npass + c.get("rhino returned nothing, kernel agrees with rhino's union", 0),
             "kernel_solved_where_rhino_failed_or_invalid": c.get("rhino failed, kernel solved", 0) + c.get("rhino invalid or open, kernel solved", 0),
             "kernel_identity_failures": sum(1 for r in rs if r.get("k_identity_fail")),
             "kernel_seconds_median_solved": None if not [r["k_s"] for r in rs if r["k"] == "solved"] else round(statistics.median([r["k_s"] for r in rs if r["k"] == "solved"]), 4),
             "rhino_seconds_median": None if not [r["r_s"] for r in rs if "r_s" in r] else round(statistics.median([r["r_s"] for r in rs if "r_s" in r]), 5),
             "relative_volume_difference_of_passes": None if not rels else {"median": pct(rels, 0.5), "p95": pct(rels, 0.95), "max": max(rels)}}
        return s

    refusals = {}
    for r in rows:
        if r["k"] == "refused":
            key = (r.get("k_stage") or "?") + " | " + " ".join((r.get("k_why") or "").split())[:110]
            e = refusals.setdefault(key, {"count": 0, "by_category": {}, "example": r["pair"] + " " + r["op"]})
            e["count"] += 1; e["by_category"][r["cat"]] = e["by_category"].get(r["cat"], 0) + 1
    aligned = {p["name"]: p["aligned_A"] and p["aligned_B"] for p in pairs}
    cats = {}
    for c, long in (("aa", "analytic x analytic"), ("af", "analytic x free-form"), ("ff", "free-form x free-form"), ("sp", "special positions")):
        cats[c] = dict(summary([r for r in rows if r["cat"] == c]), name=long)
    load = os.getloadavg() if hasattr(os, "getloadavg") else None  # (Windows has no load average)
    out = {
        "meta": {
            "title": "Rhino comparison corpus v1 (pairs of solids)", "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
            "machine": platform.platform() + ", " + str(os.cpu_count()) + " cores", "load_average": {"at_start_of_kernel_run": (open(os.path.join(OUT, "load_start.txt"), encoding="utf-8").read().strip().split("load averages:")[-1].strip() if os.path.exists(os.path.join(OUT, "load_start.txt")) else None), "at_merge": None if load is None else [round(x, 2) for x in load]},
            "rhino": args.rhino_version, "rhino_tolerance": sorted({r.get("tol") for r in rh.values() if r.get("tol") is not None}),
            "corpus": {"generator": "tools/corpus/parity_gen.cpp", "base_seed": man["base_seed"], "pairs": len(pairs), "operations": 3 * len(pairs), "limit_seconds": man["limit_seconds"]},
            "definitions": {
                "operation": "one of union, intersection, difference A - B on one pair of solids. Rhino reads the pair from the two STEP files the generator wrote (coordinates as 17-digit decimals); the kernel builds the same pair again from the seed (exact rationals).",
                "kernel solved / refused / timeout": "boolean() returned a solid / threw BoolError or another exception (stage and text recorded) / did not return within 60 s of processor time, or 240 s on the clock (the child process is killed by the timer). One child process per operation; only the boolean() call is timed, in processor seconds of that process (the kernel is single-threaded: on a quiet machine this is the time on the clock, and it does not grow when other jobs share the machine).",
                "rhino ok / empty / failed / invalid": "Brep.CreateBooleanUnion / Intersection / Difference at the tolerance of the document the STEP file was imported into (0.001 mm): returned Breps that are all valid and closed / returned an empty array / returned null / returned a Brep that is not valid or not closed. Only that call is timed.",
                "pass": "the kernel solved, its result is closed, Rhino is ok or empty, and |V_kernel - V_rhino| <= bound, where bound = tol * (area of Rhino's result) + (the volume error Rhino reports for its result) + 1e-6 * max(V_kernel, 1e-3 * (V_A + V_B)). Reason for the bound: Rhino promises its result surface within tol of the true one, which moves the volume by at most tol * area to first order; Rhino's volume integration reports its own error; the kernel's volume is double-precision quadrature, good to about 1e-6 on the free-form path. The actual differences of the passes are in summary.relative_volume_difference_of_passes. Rhino's empty array counts as volume 0.",
                "pass_rate": "pass / all operations of the corpus (also those the kernel refused or did not finish, and those where Rhino has no usable result).",
                "identities": "U + I = A + B and A - I = D, with each side's own volumes; they hold when the residual is at most 1e-5 * (V_A + V_B) (for Rhino plus tol * (area A + area B)).",
                "wrong answer": "the kernel returned a result whose volume is outside the bound AND the evidence points at the kernel: an identity this operation takes part in fails on the kernel's side while Rhino's hold, or (both sides consistent) the referee - random points classified against the two input solids with Rhino's Brep.IsPointInside, no Boolean involved - is within 4 sigma of Rhino and not of the kernel. A kernel result that is not closed also counts.",
                "disagreement, rhino wrong / undecided": "outside the bound, and the same evidence points at Rhino / does not decide. Every such operation is listed in 'disagreements' with both volumes and all residuals.",
                "rhino returned nothing": "Rhino's intersection and difference return an empty array whenever the two boundaries do not cross - also where the true result is not empty (A away from B, B inside A). Where the kernel's volume is not 0 this is not a pass (nothing to compare with directly); 'kernel agrees with rhino's union' means the kernel's volume equals V_A + V_B - U (intersection) or U - V_B (difference) with Rhino's own union.",
                "time ratio": "kernel seconds (processor time of the boolean() call) / Rhino seconds (Stopwatch around the Create... call), over the operations that pass (both solved and agree). The kernel ran %d operations at a time, each in a fresh process; Rhino ran one at a time in a warm process (three Booleans before the first measurement), at the same time as the kernel run, on a machine that other test runs were using too (load average in meta.load_average). Rhino's time is on the clock, so the load can only have made Rhino look slower, not faster. One run each, no repetition." % args.jobs,
            },
            "not covered": "Shapes generated by this project, pairs only (no chains of operations), sizes 2 to 25 mm near the origin. No real models (a separate corpus that needs permission to download), no trimmed-surface inputs from other CAD systems, no fillets, no assemblies.",
        },
        "overall": summary(rows),
        "categories": cats,
        "by_alignment": {"both solids along the coordinate axes": summary([r for r in rows if aligned[r["pair"]]]), "at least one solid turned (rational rotation)": summary([r for r in rows if not aligned[r["pair"]]])},
        "refusals": [dict(reason=k, **v) for k, v in sorted(refusals.items(), key=lambda kv: -kv[1]["count"])],
        "timeouts": [r["pair"] + " " + r["op"] for r in rows if r["k"] == "timeout"],
        "disagreements": disagreements,
        "rhino_failures_where_kernel_solved": [{"name": r["pair"], "op": r["op"], "rhino": r["r"], "kernel_volume": r.get("k_vol"), "kernel_identities": r.get("k_identities")} for r in rows if r["verdict"] in ("rhino failed, kernel solved", "rhino invalid or open, kernel solved")],
        "inputs_rhino_reads_differently": inputs_bad,
        "rows": rows,
    }
    path = os.path.join(ROOT, "dashboard", "parity.json")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("{\n")
        keys = list(out.keys())
        for key in keys:
            if key == "rows":
                f.write(' "rows": [\n' + ",\n".join("  " + json.dumps(r, separators=(",", ":")) for r in rows) + "\n ]\n")
            else:
                f.write(" " + json.dumps(key) + ": " + json.dumps(out[key], indent=1).replace("\n", "\n ") + ",\n")
        f.write("}\n")
    o = out["overall"]
    print("parity: %d operations, pass %d (%.1f%%), wrong answers %d, time ratio median %s, p95 %s (over %d)" % (o["operations"], o["pass"], 100 * o["pass_rate"], o["wrong_answers"], o["time_ratio_median"], o["time_ratio_p95"], o["time_ratio_over"]))
    for c, s in cats.items():
        print("  %s %-22s pass %3d / %3d (%.1f%%)  wrong %d  ratio median %s p95 %s" % (c, s["name"], s["pass"], s["operations"], 100 * s["pass_rate"], s["wrong_answers"], s["time_ratio_median"], s["time_ratio_p95"]))
    print("  verdicts:", o["verdicts"])
    print("written:", path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["manifest", "kernel", "rhino", "referee", "merge"])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--max", type=int, default=0)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--batch", type=int, default=12)
    ap.add_argument("--budget", type=int, default=240)
    ap.add_argument("--timeout", type=int, default=900)
    ap.add_argument("--n", type=int, default=20000)
    ap.add_argument("--rhino-version", default="Rhino 8 (8.37.26307.15002), macOS")
    a = ap.parse_args()
    {"manifest": cmd_manifest, "kernel": cmd_kernel, "rhino": cmd_rhino, "referee": cmd_referee, "merge": cmd_merge}[a.step](a)
