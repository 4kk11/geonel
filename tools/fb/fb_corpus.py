#!/usr/bin/env python3
"""fb_corpus.py - the fast engine (include/ek/fast) on the real-part corpus: reading.

  fb_corpus.py read [--out samples/fast_v1_records/read.jsonl] [--exe build/fb_read_step] [--timeout 60] [--only text]
        every file of samples/realcorpus_v1_manifest.json in a process of its own (what is written: one line a file)
  fb_corpus.py volumes [--read ...]
        how many solids are read, the reasons where not, the times, and the volumes against
          tb       the exact reader of trimmed B-reps (samples/read_tol_v1_records/tb.jsonl)
          exact    the older exact reader (samples/read_tol_v1_records/rel_1e-6.jsonl)
          rhino    Rhino 8 (samples/realcorpus_v1_records/rhino.jsonl): file by file, paired by volume, the nearest pairs first
"""
import argparse, collections, json, os, statistics, subprocess, sys, time
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import realcorpus_run as rc  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REC = os.path.join(ROOT, "samples", "fast_v1_records")
CUTS = (1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3)


def load(p): return [json.loads(x) for x in open(p, encoding="utf-8") if x.strip()]
def quant(v, q): v = sorted(v); return v[min(len(v) - 1, int(q * len(v)))] if v else float("nan")
def rel(a, b): return abs(a - b) / max(abs(a), abs(b), 1e-300)


def cmd_read(a):
    files = [e for e in rc.manifest()["files"] if not a.only or a.only in e["id"]]; os.makedirs(os.path.dirname(a.out), exist_ok=True); t0 = time.time()
    with open(a.out, "w", encoding="utf-8", newline="\n") as f:
        for e in files:
            w = time.time()
            try:
                p = subprocess.run([a.exe, rc.local_path(e)], capture_output=True, timeout=a.timeout)
                try: r = json.loads(p.stdout.decode("utf-8", "replace"))
                except ValueError: r = {"status": "crash", "code": p.returncode}
            except subprocess.TimeoutExpired: r = {"status": "timeout"}
            r.pop("path", None); f.write(json.dumps({"file": e["id"], "wall": round(time.time() - w, 4), **r}) + "\n")
    print("%d files, %.1f s" % (len(files), time.time() - t0)); cmd_volumes(a)


def table(name, pairs, show):
    d = sorted(((rel(x, y), k, x, y) for k, x, y in pairs), reverse=True)
    if not d: print(name, "nothing to compare"); return d
    print("%-6s compared %4d, median %.1e, " % (name, len(d), statistics.median(x[0] for x in d)) + ", ".join("> %g: %d" % (c, sum(1 for x in d if x[0] > c)) for c in CUTS) + ", most %.1e" % d[0][0])
    for x in d[:show]: print("     %.2e  %s  fast %.12g  %s %.12g" % (x[0], x[1], x[2], name, x[3]))
    return d


def rhino_pairs(R):
    out = []; paths = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}
    for r in load(os.path.join(ROOT, "samples", "realcorpus_v1_records", "rhino.jsonl")):
        q = R.get(r["file"])
        if not q or q.get("status") != "ok": continue
        kv = [(s["k"], s["volume"]) for s in q["solids"] if s["ok"]]; left = [x["volume"] for x in rc.rhino_closed(r.get("breps", []))]
        if not kv or not left: continue
        us = rc.units_of_step(paths[r["file"]])
        best = None
        for u in us or [1.0, 10.0, 25.4, 304.8, 1000.0]:
            l = [v / u ** 3 for v in left]; p = []; usedk = set(); usedl = set()
            for d, i, j in sorted((rel(v, x), i, j) for i, (_, v) in enumerate(kv) for j, x in enumerate(l)):
                if i in usedk or j in usedl: continue
                if d > 0.02 and len(l) != len(kv): break  # (Rhino has not all of them closed: this one has no partner)
                usedk.add(i); usedl.add(j); p.append(("%s %d" % (r["file"], kv[i][0]), kv[i][1], l[j]))
            if not p: continue
            s = statistics.median(rel(x, y) for _, x, y in p)
            if best is None or (-len(p), s) < best[0]: best = ((-len(p), s), p)
        if best: out += best[1]
    return out


def cmd_volumes(a):
    rows = load(a.read if a.cmd == "volumes" else a.out); R = {r["file"]: r for r in rows}
    solids = [(r["file"], s) for r in rows for s in r.get("solids", [])]; ok = [x for x in solids if x[1]["ok"]]
    print("files %d: %s; every solid read in %d; solids %d, read %d" % (len(rows), dict(collections.Counter(r["status"] for r in rows)), sum(1 for r in rows if r["status"] == "ok" and all(s["ok"] for s in r["solids"])), len(solids), len(ok)))
    why = collections.Counter(); ex = {}
    for f, s in solids:
        if not s["ok"]: w = "".join(c for c in s["why"] if not c.isdigit()); why[w] += 1; ex.setdefault(w, "%s %d" % (f, s["k"]))
    for w, n in why.most_common(): print("  not read %4d  %s   e.g. %s" % (n, w, ex[w]))
    for r in rows:
        if r["status"] != "ok": print("  file", r["file"], r["status"], r.get("why", r.get("code", "")))
    t = [r["seconds"] for r in rows if "seconds" in r]; print("seconds a file: median %.5f, 95%% %.4f, 99%% %.4f, most %.3f (%s), all %.2f" % (quant(t, .5), quant(t, .95), quant(t, .99), max(t), max((r for r in rows if "seconds" in r), key=lambda r: r["seconds"])["file"], sum(t)))
    print("gap / size: " + ", ".join("> %g: %d" % (c, sum(1 for _, s in ok if s["gap"] > c * s["size"])) for c in (1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3)), "; mended", sum(1 for _, s in ok if s["mended"]))
    V = {(f, s["k"]): s["volume"] for f, s in ok}
    for name, path in (("tb", "tb.jsonl"), ("exact", "rel_1e-6.jsonl")):
        table(name, [("%s %d" % (r["file"], r["k"]), V[(r["file"], r["k"])], r["volume"]) for r in load(os.path.join(ROOT, "samples", "read_tol_v1_records", path)) if r.get("status") == "read" and "volume" in r and (r["file"], r["k"]) in V], a.show)
    table("rhino", rhino_pairs(R), a.show)


def main():
    ap = argparse.ArgumentParser(); s = ap.add_subparsers(dest="cmd", required=True); exe = os.path.join(ROOT, "build", "fb_read_step" + (".exe" if os.name == "nt" else ""))
    p = s.add_parser("read"); p.add_argument("--out", default=os.path.join(REC, "read.jsonl")); p.add_argument("--exe", default=exe); p.add_argument("--timeout", type=float, default=60); p.add_argument("--only"); p.add_argument("--show", type=int, default=12)
    p = s.add_parser("volumes"); p.add_argument("--read", default=os.path.join(REC, "read.jsonl")); p.add_argument("--show", type=int, default=12)
    a = ap.parse_args(); {"read": cmd_read, "volumes": cmd_volumes}[a.cmd](a)


if __name__ == "__main__": main()
