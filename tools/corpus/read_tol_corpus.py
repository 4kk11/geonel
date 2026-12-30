#!/usr/bin/env python3
"""What the tolerance of reading does to the solids of the corpus of real parts, for the reader so far (healBrep and
the ways after it). docs/DECISIONS.md 2026-12-22 "読み込みの許容差".

  python tools/corpus/read_tol_corpus.py run <spec> [--jobs 2] [--only read|all]
        every solid of the corpus that samples/realcorpus_v1_records/kernel.jsonl has a `read` step for (1576; with
        --only read, the 1193 that were read there), through build/read_tol_probe (READ_TOL_PROBE in the
        environment: another probe): spec = abs:1e-5 (the default until 2026-12-22), rel:1e-6 (the default since),
        rel:1e-5, ..., or tb (the same solid as a B-rep of trimmed faces - a volume that does not pass through
        the rounding). Records: build/read_tol/<spec><tag>.jsonl; what is recorded is skipped.
        The reading until 2026-12-22 is abs:1e-5 with GEONEL_HEAL_SIMPLEST=1 in the environment (heal.hpp: every
        length the simplest rational within the tolerance); the records of 2026-12-22 are in
        samples/read_tol_v1_records (abs_1e-5: until then; rel_1e-5_tolerance_alone: 1e-5 of the size, the
        rounding as it was; rel_1e-6: since; tb; report_final.json: `report --old abs:1e-5 --new rel:1e-6_v3`,
        the name the last of them had in build/read_tol).
  python tools/corpus/read_tol_corpus.py report [--old abs:1e-5] [--new rel:1e-5] [--out file.json]
        the two readings against each other, against Rhino 8's volumes (samples/realcorpus_v1_records/rhino.jsonl:
        the closed valid solid of the same file nearest in volume) and against the reading as trimmed faces.

The files are untrusted data: they are only given to the probe, which reads them as text.
"""
import argparse, concurrent.futures, json, os, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools", "corpus"))
import realcorpus_run as rc  # noqa: E402  (manifest, local_path, units_of_step, rhino_closed)

OUT = os.path.join(ROOT, "build", "read_tol")
PROBE = os.environ.get("READ_TOL_PROBE", os.path.join(ROOT, "build", "read_tol_probe.exe" if os.name == "nt" else "read_tol_probe"))
KERNEL = os.path.join(ROOT, "samples", "realcorpus_v1_records", "kernel.jsonl")
RHINO = os.path.join(ROOT, "samples", "realcorpus_v1_records", "rhino.jsonl")
LIMIT = 90


def name_of(spec):
    return spec.replace(":", "_")


def solids(only):
    out = []
    for line in open(KERNEL, encoding="utf-8"):
        r = json.loads(line)
        if r.get("step") == "read" and (only == "all" or r.get("status") == "read"):
            out.append((r["file"], r["k"]))
    return out


def one(path, fid, k, spec):
    cmd = [PROBE, "tb", path, str(k)] if spec == "tb" else [PROBE, "mixed", path, str(k), spec]
    t0 = time.time()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=LIMIT)
        line = p.stdout.strip().splitlines()[-1] if p.stdout.strip() else ""
        try:
            r = json.loads(line)
        except ValueError:
            r = {"status": "crashed", "code": p.returncode, "out": line[:200]}
    except subprocess.TimeoutExpired as e:
        r = {"status": "timeout"}
        head = (e.stdout or b"")
        head = head.decode("utf-8", "replace") if isinstance(head, bytes) else head
        if head.startswith("{"):  # (what the probe told before the reading: the sizes and the rounding of the radii)
            try:
                r.update(json.loads(head.rstrip().rstrip(",") + "}"))
                r["status"] = "timeout"
            except ValueError:
                pass
    r.update({"file": fid, "k": k, "wall": round(time.time() - t0, 3)})
    return r


def cmd_run(args):
    os.makedirs(OUT, exist_ok=True)
    paths = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}
    rec = os.path.join(OUT, name_of(args.spec) + args.tag + ".jsonl")
    done = set()
    if os.path.exists(rec):
        for line in open(rec, encoding="utf-8"):
            r = json.loads(line); done.add((r["file"], r["k"]))
    todo = [(f, k) for f, k in solids(args.only) if (f, k) not in done]
    print("%s: %d to run, %d recorded" % (args.spec, len(todo), len(done)), flush=True)
    with open(rec, "a", encoding="utf-8", newline="\n") as out, concurrent.futures.ThreadPoolExecutor(args.jobs) as ex:
        for i, r in enumerate(ex.map(lambda fk: one(paths[fk[0]], fk[0], fk[1], args.spec), todo)):
            out.write(json.dumps(r) + "\n"); out.flush()
            if (i + 1) % 200 == 0:
                print("  %d / %d" % (i + 1, len(todo)), flush=True)
    print("done: %s" % rec, flush=True)


def load(spec):
    p = os.path.join(OUT, name_of(spec) + ".jsonl")
    return {(r["file"], r["k"]): r for r in map(json.loads, open(p, encoding="utf-8"))} if os.path.exists(p) else {}


def rhino_volumes():
    """file -> Rhino's closed valid solids (volumes in mm^3, as recorded)"""
    out = {}
    for line in open(RHINO, encoding="utf-8"):
        r = json.loads(line)
        if r.get("import_ok"):
            out[r["file"]] = rc.rhino_closed(r.get("breps", []))
    return out


def dist(xs, cuts=(1e-9, 1e-6, 1e-5, 1e-4, 1e-3)):
    xs = sorted(xs)
    d = {"n": len(xs), "max": xs[-1] if xs else None, "median": xs[len(xs) // 2] if xs else None}
    for c in cuts:
        d["over_%g" % c] = sum(1 for x in xs if x > c)
    return d


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def cmd_report(args):
    old, new, tb = load(args.old), load(args.new), load("tb")
    paths = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}
    rh = rhino_volumes(); units = {}
    keys = sorted(set(old) | set(new))
    rep = {"old": args.old, "new": args.new, "solids": len(keys)}
    st = lambda d, k: d.get(k, {}).get("status", "not run")
    table = {}
    for k in keys:
        table[(st(old, k), st(new, k))] = table.get((st(old, k), st(new, k)), 0) + 1
    rep["status_old_new"] = {"%s -> %s" % a: n for a, n in sorted(table.items())}
    both = [k for k in keys if st(old, k) == "read" and st(new, k) == "read"]
    rep["read_by_both"] = len(both)
    rep["volume_old_against_new"] = dist([rel(old[k]["volume"], new[k]["volume"]) for k in both])
    rep["way_changed"] = sum(1 for k in both if old[k].get("way") != new[k].get("way"))
    for name, d in (("old", old), ("new", new)):
        rd = [k for k in keys if st(d, k) == "read"]
        rep["radius_moved_" + name] = {"solids_read": len(rd), "with_a_radius": sum(1 for k in rd if d[k].get("radii", 0) > 0),
                                       "largest_relative_move_of_a_radius": dist([d[k]["radius_dev"] for k in rd if d[k].get("radii", 0) > 0])}
        # against the reading as trimmed faces
        t = [(k, rel(d[k]["volume"], tb[k]["volume"])) for k in rd if st(tb, k) == "read" and tb[k]["volume_spread"] <= 1e-7 * abs(tb[k]["volume"])]
        rep["volume_%s_against_trimmed_faces" % name] = dist([x for _, x in t])
        # against Rhino: the closed valid solid of the file nearest in volume
        r = []
        for k in rd:
            cl = rh.get(k[0])
            if not cl:
                continue
            if k[0] not in units:
                us = rc.units_of_step(paths[k[0]]); units[k[0]] = us[0] if len(us) == 1 else None
            u = units[k[0]]
            if not u:
                continue
            x = min(cl, key=lambda y: abs(y["volume"] / u ** 3 - d[k]["volume"]))
            r.append((k, rel(d[k]["volume"], x["volume"] / u ** 3)))
        rep["volume_%s_against_rhino" % name] = dist([x for _, x in r])
        rep["_rh_" + name] = dict(r); rep["_tb_" + name] = dict(t)
    # solids whose volume changed by more than 1e-6: which reading is nearer to Rhino, to the trimmed faces
    ch = [k for k in both if rel(old[k]["volume"], new[k]["volume"]) > 1e-6]
    near = {"changed_by_more_than_1e-6": len(ch)}
    for ref in ("rh", "tb"):
        o, n = rep["_%s_old" % ref], rep["_%s_new" % ref]
        c = [k for k in ch if k in o and k in n]
        near["%s_compared" % ref] = len(c); near["%s_new_nearer" % ref] = sum(1 for k in c if n[k] < o[k]); near["%s_old_nearer" % ref] = sum(1 for k in c if o[k] < n[k])
        near["%s_old" % ref] = dist([o[k] for k in c]); near["%s_new" % ref] = dist([n[k] for k in c])
    rep["changed"] = near
    rep["changed_list"] = [{"file": k[0], "k": k[1], "old": old[k]["volume"], "new": new[k]["volume"], "rel": rel(old[k]["volume"], new[k]["volume"]), "size": old[k].get("size"), "unit_m": old[k].get("unit_m"),
                            "radius_dev_old": old[k].get("radius_dev"), "rhino_old": rep["_rh_old"].get(k), "rhino_new": rep["_rh_new"].get(k), "tb_old": rep["_tb_old"].get(k), "tb_new": rep["_tb_new"].get(k)} for k in sorted(ch, key=lambda k: -rel(old[k]["volume"], new[k]["volume"]))]
    rep["lost_list"] = [{"file": k[0], "k": k[1], "new_status": st(new, k), "why": new.get(k, {}).get("why", "")[:300], "size": old[k].get("size")} for k in keys if st(old, k) == "read" and st(new, k) != "read"]
    rep["gained_list"] = [{"file": k[0], "k": k[1], "old_status": st(old, k), "volume": new[k]["volume"], "rhino": rep["_rh_new"].get(k), "tb": rep["_tb_new"].get(k)} for k in keys if st(old, k) != "read" and st(new, k) == "read"]
    for name in ("old", "new"):
        del rep["_rh_" + name], rep["_tb_" + name]
    txt = json.dumps(rep, indent=1)
    if args.out:
        open(args.out, "w", encoding="utf-8", newline="\n").write(txt + "\n")
    short = dict(rep); short["changed_list"] = short["changed_list"][:15]; short["lost_list"] = short["lost_list"][:15]; short["gained_list"] = short["gained_list"][:15]
    print(json.dumps(short, indent=1))


def main():
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("run"); a.add_argument("spec"); a.add_argument("--jobs", type=int, default=2); a.add_argument("--only", default="all", choices=["all", "read"]); a.add_argument("--tag", default="", help="added to the name of the records (a run with another probe or environment)"); a.set_defaults(fn=cmd_run)
    a = sub.add_parser("report"); a.add_argument("--old", default="abs:1e-5"); a.add_argument("--new", default="rel:1e-5"); a.add_argument("--out"); a.set_defaults(fn=cmd_report)
    args = ap.parse_args(); args.fn(args)


if __name__ == "__main__":
    main()
