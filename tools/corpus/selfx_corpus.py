#!/usr/bin/env python3
"""selfx_corpus.py - do the solids that the kernel reads from the real-model corpus have faces that cross each other?

For every solid that a run of `realcorpus_run.py kernel` recorded as read, one process of
`build/realcorpus_step selfx <file> <k>`: the solid is read again (the same way, the same tolerance) and goes through
selfIntersection (generic.hpp). One line of JSON per solid into the output file; a summary at the end.

  python tools/corpus/selfx_corpus.py <records of the read stage (.jsonl)> <output .jsonl> [--jobs 4] [--tol 1e-5] [--limit 60]

The data folder is the one of realcorpus_run.py (REALCORPUS_DATA, or ../corpus-data). Nothing in the files is run.
"""
import argparse, collections, concurrent.futures, json, os, subprocess, sys, threading, time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.environ.get("REALCORPUS_DATA", os.path.join(os.path.dirname(ROOT), "corpus-data"))
STEP = os.path.join(ROOT, "build", "realcorpus_step" + (".exe" if os.name == "nt" else ""))
MANIFEST = os.path.join(ROOT, "samples", "realcorpus_v1_manifest.json")


def local_path(entry):
    sub = {"abc": os.path.join("abc", "files"), "pmi": os.path.join("caxif", "pmi"), "d2mi": os.path.join("caxif", "d2mi")}[entry["archive"]]
    return os.path.join(DATA, sub, entry["path"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("records"); ap.add_argument("out")
    ap.add_argument("--jobs", type=int, default=4); ap.add_argument("--tol", default="1e-5"); ap.add_argument("--limit", type=int, default=60)
    a = ap.parse_args()
    files = {e["id"]: e for e in json.load(open(MANIFEST, encoding="utf-8"))["files"]}
    todo = []
    for line in open(a.records, encoding="utf-8"):
        r = json.loads(line)
        if r.get("step") == "read" and r.get("status") == "read":
            todo.append((r["file"], r["k"]))
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out, encoding="utf-8"):
            r = json.loads(line); done.add((r["file"], r["k"]))
    todo = [t for t in todo if t not in done]
    env = dict(os.environ); env["REALCORPUS_TOL"] = a.tol; env["REALCORPUS_LIMIT"] = str(a.limit)
    lock = threading.Lock(); n = [0]; t0 = time.time()
    print("selfx: %d solids to check (%d already recorded), %d at a time" % (len(todo), len(done), a.jobs), flush=True)
    with open(a.out, "a", encoding="utf-8", newline="\n") as f:
        def one(t):
            fid, k = t; rec = {"file": fid, "k": k}; t1 = time.time()
            try:
                p = subprocess.run([STEP, "selfx", local_path(files[fid]), str(k)], capture_output=True, text=True, encoding="utf-8", errors="replace", env=env, timeout=10 * a.limit + 200)
                line = p.stdout.strip().splitlines()[-1] if p.stdout.strip() else ""
                try:
                    rec.update(json.loads(line))
                except ValueError:
                    rec["status"] = "timeout" if p.returncode in (155, 142, -27, -14) else "crashed"; rec["rc"] = p.returncode; rec["tail"] = (p.stdout + p.stderr)[-200:]
            except subprocess.TimeoutExpired:
                rec["status"] = "timeout"; rec["rc"] = "clock"
            rec["process_wall"] = round(time.time() - t1, 3)
            with lock:
                f.write(json.dumps(rec) + "\n"); f.flush(); n[0] += 1
                if n[0] % 100 == 0:
                    print("  %d / %d  (%.0f s)" % (n[0], len(todo), time.time() - t0), flush=True)
        with concurrent.futures.ThreadPoolExecutor(a.jobs) as ex:
            list(ex.map(one, todo))
    c = collections.Counter(); sec = []
    for line in open(a.out, encoding="utf-8"):
        r = json.loads(line); c[r.get("verdict") or r.get("status")] += 1
        if r.get("status") == "checked":
            sec.append(r["seconds"])
    print("selfx: %s; time of the check alone: total %.0f s, largest %.1f s" % (dict(c), sum(sec), max(sec) if sec else 0))


if __name__ == "__main__":
    main()
