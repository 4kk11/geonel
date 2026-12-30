#!/usr/bin/env python3
"""tb_pair_survey.py — what two solids of one file ARE to each other, for the operations a measurement of pairs did not
solve (records of tools/tb/tb_bool_corpus.py --mode pairs / replay). Nothing of the library is changed; every run is
build/tb_bool_step.exe in a process of its own.

  python tools/tb/tb_pair_survey.py run <records.jsonl> [more.jsonl: later lines win] --out build/ref36/survey.jsonl [-j 3]
        per pair with an operation that is not solved, one line: the boxes of the two solids (`boxes`), the kinds of
        their surfaces and the surfaces that are all but one (`shared`), a lattice of points of the common box asked of
        both solids (TB_OVERLAP: is there a common volume - exact point tests, no Boolean), and the union once more with
        GEONEL_TBDBG (what touches at the triple of a search that failed). A pair that is there already is not run again.
        --files 00000232,00000253: only the pairs of these files. --reverse: the pairs in falling order.
  python tools/tb/tb_pair_survey.py table <survey.jsonl>
        one line per pair.

The corpus is ../corpus-data (--data).
"""
import argparse, json, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
EXE = os.path.join(ROOT, "build", "tb_bool_step.exe")


def load(paths):
    d = {}
    for p in paths:
        for l in open(p, encoding="utf-8"):
            if l.strip():
                r = json.loads(l); d[(r["file"], r["k"], r["k2"], r["op"])] = r
    return list(d.values())


def call(args, env=None, timeout=200):
    e = dict(os.environ); e.update(env or {}); t0 = time.time()
    try:
        p = subprocess.run([EXE] + args, capture_output=True, timeout=timeout, env=e)
        raw = p.stdout.decode("utf-8", "replace").splitlines()  # (with GEONEL_TBDBG, lines of "dbg: ..." break the one line of JSON)
        out = "".join(l.split("dbg:")[0] for l in raw); dbg = [l[l.find("dbg:"):] for l in raw if "dbg:" in l]
        try: j = json.loads(out) if out else {"status": "no output"}
        except Exception: j = {"status": "unparsed", "text": out[-1500:]}
        if dbg: j["_dbg_tail"] = dbg[-40:]
        j["_wall"] = round(time.time() - t0, 1); j["_stderr_tail"] = p.stderr.decode("utf-8", "replace")[-1500:]
        return j
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "_wall": timeout}


def one(a, pair, rs):
    f, k, k2 = pair; path = os.path.join(a.data, f); o = {"file": f, "k": k, "k2": k2}
    o["ops"] = {str(r["op"]): {"status": r["status"], "why": r.get("why"), "wall": r.get("wall"), "contact": r.get("contact")} for r in rs}
    b = call(["boxes", path], timeout=60); bx = b.get("boxes") or []
    o["box0"] = bx[k] if k < len(bx) else None; o["box1"] = bx[k2] if k2 < len(bx) else None
    o["shared"] = call(["shared", path, str(k), str(k2)], timeout=a.timeout)
    o["overlap"] = call(["pair", path, str(k), str(k2), "1"], {"TB_OVERLAP": str(a.n)}, timeout=a.timeout)
    ref = [r for r in rs if r["status"] == "refused"]
    if ref and not a.nodbg: o["dbg"] = call(["pair", path, str(k), str(k2), str(ref[0]["op"])], {"GEONEL_TBDBG": "1"}, timeout=a.timeout)
    for key in ("shared", "overlap", "dbg"):
        if key in o and key != "dbg": o[key].pop("_stderr_tail", None)
    return o


def run(a):
    rows = load(a.records); pairs = {}
    for r in rows: pairs.setdefault((r["file"], r["k"], r["k2"]), []).append(r)
    todo = {p: rs for p, rs in pairs.items() if any(r["status"] != "solved" for r in rs)}
    if a.files: todo = {p: rs for p, rs in todo.items() if p[0].split("/")[2] in a.files.split(",")}
    done = set()
    if os.path.exists(a.out):
        for l in open(a.out, encoding="utf-8"):
            if l.strip(): j = json.loads(l); done.add((j["file"], j["k"], j["k2"]))
    left = sorted((p for p in todo if p not in done), reverse=a.reverse); print("%d pairs, %d to run" % (len(todo), len(left)), flush=True)
    with ThreadPoolExecutor(a.j) as ex, open(a.out, "a", encoding="utf-8", newline="\n") as f:
        for o in ex.map(lambda p: one(a, p, todo[p]), left):
            f.write(json.dumps(o) + "\n"); f.flush(); print(o["file"].split("/")[2], o["k"], o["k2"], o["overlap"].get("status"), flush=True)


def gap(b0, b1):
    if not b0 or not b1: return None
    g = [max(b0[c] - b1[c + 3], b1[c] - b0[c + 3]) for c in range(3)]; return max(g)


def table(a):
    for l in open(a.records[0], encoding="utf-8"):
        if not l.strip(): continue
        o = json.loads(l); sh = o["shared"]; ov = o["overlap"].get("overlap") or {}; g = gap(o["box0"], o["box1"])
        size = sh.get("size") or 0; near = sh.get("near") or []; dbg = o.get("dbg") or {}
        if dbg.get("status") == "unparsed":  # (a line written before the lines of dbg were taken out: what is told after the last of them)
            m = re.search(r'"touch": (\{[^}]*\}|null)', dbg.get("text", "")); t = re.search(r'"triple": (\[[^\]]*\])', dbg.get("text", "")); gr = re.search(r'"triple_rel": (\[[^\]]*\])', dbg.get("text", ""))
            dbg = {"touch": json.loads(m.group(1)) if m else "?", "triple": json.loads(t.group(1)) if t else None, "triple_rel": json.loads(gr.group(1)) if gr else None}
        why = sorted(set((v["why"] or v["status"])[-70:] for v in o["ops"].values() if v["status"] != "solved"))
        print("%s %d-%d | kinds(other,plane,cyl,sph,quadric) %s %s | box gap %s (size %.3g) | near-one surfaces %d %s | lattice in_both %s/%s (A %s, B %s, undecided %s) | touch %s | %s" % (
            o["file"].split("/")[2], o["k"], o["k2"], sh.get("kinds0"), sh.get("kinds1"), "%.3g" % g if g is not None else "?", size, len(near), json.dumps(near)[:a.near],
            ov.get("in_both"), ov.get("points"), ov.get("in_first"), ov.get("in_second"), ov.get("undecided"), (json.dumps(dbg.get("triple")) + json.dumps(dbg.get("triple_rel")) + " " + json.dumps(dbg.get("touch"))[:300]) if dbg else "-", "; ".join(why)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["run", "table"]); ap.add_argument("records", nargs="+")
    ap.add_argument("--out", default=os.path.join(ROOT, "build", "ref36", "survey.jsonl")); ap.add_argument("-j", type=int, default=3)
    ap.add_argument("--data", default=os.path.join(ROOT, "..", "corpus-data")); ap.add_argument("--timeout", type=int, default=200)
    ap.add_argument("-n", type=int, default=6); ap.add_argument("--nodbg", action="store_true"); ap.add_argument("--near", type=int, default=200); ap.add_argument("--reverse", action="store_true"); ap.add_argument("--files", help="only these files: 00000232,00000253")
    a = ap.parse_args(); run(a) if a.cmd == "run" else table(a)
