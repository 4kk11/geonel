#!/usr/bin/env python3
"""tb_refused_rhino.py — is a refusal right? The two solids of an operation that the kernel did NOT solve (refused, or
out of time), written as STEP files, and Rhino 8's own Booleans of the two (the way of the 28th measurement,
docs/HANDOFF.md: "断りが正しいかを Rhino に聞く型"). Rhino returns valid closed manifold solids: the kernel should solve
it. Rhino fails, or returns something that is not a closed manifold: the refusal may be right.

  python tools/tb/tb_refused_rhino.py write <records.jsonl> [more.jsonl: later lines win] [--only 00000232_4_8,...] [-j 2]
        build/tb_pair_out.exe for every pair with an operation that is not solved: <dir>/files/<pair>_a.step and _b.step
        (the process is stopped as soon as the two are written; the Boolean is not waited for), one line per pair in
        <dir>/written.jsonl with the recorded status and reason of each operation. A pair there already is not run again.
  python tools/tb/tb_refused_rhino.py job <name> [--only ...] [--slice 0:25]
        <dir>/job_<name>.json and <dir>/run_<name>.py (tools/rhino/rhino_pairbool.py with the path filled in); prints the
        path. Then, with Rhino 8 running and its script server started:  RhinoCode.exe script <absolute path of run_<name>.py>
        Rhino writes <dir>/rhino_<name>.json pair by pair and sets "done": true at the end.
  python tools/tb/tb_refused_rhino.py compare <name> [more names]
        one line per operation: the kernel's status and reason; Rhino's Boolean - how many Breps, valid / closed /
        manifold, non-manifold and naked edges, volume - and a verdict:
          "Rhino solves"      valid closed manifold Brep(s) (or, for an intersection / difference, an empty list)
          "Rhino: not solid"  something that is not valid, not closed or not manifold
          "Rhino fails"       None or an exception
        and the volumes of the two solids as Rhino reads them against the kernel's (the files are the kernel's writing).

<dir> is build/refrhino (--dir). The corpus is ../corpus-data (--data). Nothing here starts Rhino.
"""
import argparse, json, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
EXE = os.path.join(ROOT, "build", "tb_pair_out.exe")


def fid(path): return re.sub(r"[^A-Za-z0-9]", "_", path.replace("\\", "/").split("/")[-2])
def pid(f, k, k2): return "%s_%d_%d" % (fid(f), k, k2)


def load(paths):
    d = {}
    for p in paths:
        for l in open(p, encoding="utf-8"):
            if l.strip():
                r = json.loads(l); d[(r["file"], r["k"], r["k2"], r["op"])] = r
    return list(d.values())


def lines(path): return [json.loads(l) for l in open(path, encoding="utf-8") if l.strip()] if os.path.exists(path) else []


def write(a):
    files = os.path.join(a.dir, "files"); os.makedirs(files, exist_ok=True); written = os.path.join(a.dir, "written.jsonl")
    pairs = {}
    for r in load(a.names): pairs.setdefault((r["file"], r["k"], r["k2"]), {})[r["op"]] = r
    todo = {p: o for p, o in pairs.items() if any(r["status"] != "solved" for r in o.values())}
    only = set(a.only.split(",")) if a.only else None
    if only: todo = {p: o for p, o in todo.items() if pid(*p) in only}
    done = {r["id"] for r in lines(written)}; left = sorted(p for p in todo if pid(*p) not in done)
    print("%d pairs, %d to write" % (len(todo), len(left)), flush=True)

    def one(p):
        f, k, k2 = p; prefix = os.path.join(files, pid(*p)); rec = {"id": pid(*p), "file": f, "k": k, "k2": k2}
        rec["ops"] = {str(op): {"status": r["status"], "why": r.get("why"), "seconds": r.get("seconds"), "result": (r.get("result") or {}).get("volume")} for op, r in sorted(todo[p].items())}
        for s in ("a", "b"):
            if os.path.exists(prefix + "_%s.step" % s): os.remove(prefix + "_%s.step" % s)
        first = min(op for op, r in todo[p].items() if r["status"] != "solved"); t0 = time.time(); text = b""
        pr = subprocess.Popen([EXE, os.path.join(a.data, f), str(k), str(k2), str(first), prefix], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        try:  # (the two solids are written and flushed before the Boolean starts: stop there)
            while time.time() - t0 < a.timeout:
                ch = os.read(pr.stdout.fileno(), 65536)
                if not ch: break
                text += ch
                if b'"b": {' in text and text.rstrip().endswith(b"}"): break
        finally:
            if pr.poll() is None: pr.kill()
            pr.wait()
        t = text.decode("utf-8", "replace").strip()
        if '"status"' not in t: t += "}"
        try: o = json.loads(t)
        except ValueError: o = {"status": "unparsed", "partial": t[:400]}
        rec["a"] = o.get("a"); rec["b"] = o.get("b"); rec["unit"] = o.get("unit"); rec["via"] = [o.get("via0"), o.get("via1")]
        rec["written"] = bool(rec["a"] and rec["b"] and rec["a"].get("write") == "written" and rec["b"].get("write") == "written")
        if not rec["written"]: rec["out"] = {k_: v for k_, v in o.items() if k_ not in ("a", "b")}
        rec["seconds"] = round(time.time() - t0, 1); return rec

    with open(written, "a", encoding="utf-8", newline="\n") as f, ThreadPoolExecutor(a.j) as ex:
        for rec in ex.map(one, left):
            f.write(json.dumps(rec) + "\n"); f.flush(); print("  %s: %s (%.0f s)" % (rec["id"], "written" if rec["written"] else "NOT written: %s" % json.dumps(rec.get("out") or [rec["a"], rec["b"]])[:300], rec["seconds"]), flush=True)
    print("done")


def job(a):
    name = a.names[0]; only = set(a.only.split(",")) if a.only else None; ps = []
    for r in sorted(lines(os.path.join(a.dir, "written.jsonl")), key=lambda r: r["id"]):
        if only and r["id"] not in only: continue
        if not r["written"]: print("  the two solids were not written (left out): %s" % r["id"]); continue
        # ("ops": {} - the kernel has no result: rhino_pairbool.py then runs Rhino's three Booleans and no point test)
        ps.append({"id": r["id"], "a": os.path.abspath(r["a"]["path"]), "b": os.path.abspath(r["b"]["path"]), "ops": {}})
    if a.slice: i, j = a.slice.split(":"); ps = ps[int(i or 0):int(j) if j else None]
    jp = os.path.abspath(os.path.join(a.dir, "job_%s.json" % name)); run = os.path.abspath(os.path.join(a.dir, "run_%s.py" % name))
    json.dump({"pairs": ps, "out": os.path.abspath(os.path.join(a.dir, "rhino_%s.json" % name)), "resume": bool(a.resume), "no_points": True}, open(jp, "w", encoding="utf-8"), indent=1)
    open(run, "w", encoding="utf-8", newline="\n").write(open(os.path.join(HERE, "..", "rhino", "rhino_pairbool.py"), encoding="utf-8").read().replace("@JOB@", jp))
    print("%d pairs -> %s" % (len(ps), jp)); print(run)


def verdict(op, rh):
    if rh is None: return "not run (a or b is not a valid closed solid in Rhino)", ""
    if "error" in rh: return "Rhino fails", "exception: %s" % rh["error"][:80]
    if rh.get("returned") == "None": return "Rhino fails", "None"
    bs = rh.get("breps") or []
    if not bs: return ("Rhino solves", "empty") if op != 0 else ("Rhino fails", "empty list for a union")
    ok = all(b.get("valid") and b.get("solid") and b.get("manifold") and not b.get("naked") and not b.get("nonmanifold") for b in bs)
    text = "%d Brep(s), volume %s, faces %s, non-manifold edges %d, naked %d" % (len(bs), "+".join("%.9g" % b["volume"] if "volume" in b else "?" for b in bs), "+".join(str(b.get("faces")) for b in bs), sum(b.get("nonmanifold", 0) for b in bs), sum(b.get("naked", 0) for b in bs))
    return ("Rhino solves" if ok else "Rhino: not solid"), text


def compare(a):
    wr = {r["id"]: r for r in lines(os.path.join(a.dir, "written.jsonl"))}; count = {}
    for name in a.names:
        out = json.load(open(os.path.join(a.dir, "rhino_%s.json" % name), encoding="utf-8"))
        if not out.get("done"): print("(%s: not done yet - %d pairs so far)" % (name, len(out["pairs"])))
        for P in out["pairs"]:
            w = wr.get(P["id"], {}); va = [sum(o.get("volume", 0) for o in (P.get(s) or {}).get("objects", []) if "solid" in o) for s in ("a", "b")]
            print("%s  (Rhino reads a: %.9g, b: %.9g in its units; the kernel's volumes: %s, %s; tolerance %s)%s" % (P["id"], va[0], va[1], (w.get("a") or {}).get("volume"), (w.get("b") or {}).get("volume"), P.get("tol"), "  ERROR " + P["error"] if "error" in P else ""))
            for opn in ("0", "1", "2"):
                k = (w.get("ops") or {}).get(opn) or {}; O = (P.get("ops") or {}).get(opn) or {}; v, t = verdict(int(opn), O.get("rhino"))
                if k.get("status") != "solved": count[v] = count.get(v, 0) + 1
                print("   op %s  kernel %-8s %-70s | %s: %s" % (opn, k.get("status"), (k.get("why") or ("volume %r" % k.get("result")))[-70:], v, t))
    print("operations the kernel did not solve:", json.dumps(count))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["write", "job", "compare"]); ap.add_argument("names", nargs="+")
    ap.add_argument("--dir", default=os.path.join(ROOT, "build", "refrhino")); ap.add_argument("--data", default=os.path.join(ROOT, "..", "corpus-data"))
    ap.add_argument("--only"); ap.add_argument("--slice"); ap.add_argument("--resume", action="store_true"); ap.add_argument("-j", type=int, default=2); ap.add_argument("--timeout", type=int, default=200)
    a = ap.parse_args(); {"write": write, "job": job, "compare": compare}[a.cmd](a)
