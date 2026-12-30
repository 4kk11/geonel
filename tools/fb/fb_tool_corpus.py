#!/usr/bin/env python3
"""fb_tool_corpus.py - the fast Boolean on "a tool bites into a part": the operations of
samples/realcorpus_v1_records/tb_tools.jsonl with the same tools (their numbers: samples/fast_v1_records/tool_params.jsonl).

  fb_tool_corpus.py run [--out samples/fast_v1_records/tools.jsonl] [--limit 10] [--jobs 1] [--keep <folder>] [--only text] [--every n]
        one process a file (tools/fb/fb_tool_step.cpp); after a crash or a timeout it is started again with what is left
  fb_tool_corpus.py table [--out ...] [--show 20]
        how many are solved, the reasons where not; the volumes against the exact kernel ("volume" of the records) and
        Rhino ("rhino"); the seconds of the Boolean against both, on the operations that both solved
"""
import argparse, collections, json, os, statistics, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import fb_corpus as fc  # noqa: E402
import realcorpus_run as rc  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); REC = os.path.join(ROOT, "samples", "fast_v1_records"); OPS = ("union", "intersection", "difference")
OLD = os.path.join(ROOT, "samples", "realcorpus_v1_records", "tb_tools.jsonl"); load, quant, rel = fc.load, fc.quant, fc.rel


def run(a):
    P = {(r["file"], r["k"], r["tool"]): r.get("params") or r.get("box") for r in load(os.path.join(REC, "tool_params.jsonl"))}; paths = {e["id"]: rc.local_path(e) for e in rc.manifest()["files"]}
    todo = collections.OrderedDict(); none = 0
    for i, r in enumerate(load(OLD)):
        if a.only and a.only not in r["file"] or i % a.every: continue
        q = P.get((r["file"], r["k"], r["tool"]))
        if not q: none += 1; continue
        todo.setdefault(r["file"], []).append((r["k"], r["tool"], OPS.index(r["op"]), r["class"], q))
    print("files %d, operations %d, without a tool %d" % (len(todo), sum(map(len, todo.values())), none), flush=True); lock = threading.Lock(); t0 = time.time()
    if a.keep: os.makedirs(a.keep, exist_ok=True)
    exe = os.path.abspath(a.exe)

    def one(fid):
        left = list(todo[fid]); out = []; rd = None
        while left:
            inp = "".join("%d %s %d %s\n" % (k, t, op, " ".join("%.17g" % x for x in q)) for k, t, op, _, q in left)
            try: p = subprocess.run([exe, paths[fid], "--limit", str(a.limit)] + (["--keep", a.keep] if a.keep else []), input=inp.encode(), capture_output=True, timeout=a.limit * 3 * len(left) + 60); text = p.stdout.decode("utf-8", "replace"); code = p.returncode
            except subprocess.TimeoutExpired as e: text = (e.stdout or b"").decode("utf-8", "replace"); code = "hang"
            rows = []; cut = None
            for l in text.splitlines():
                try: rows.append(json.loads(l))
                except ValueError: cut = l
            if rows and "read_seconds" in rows[0]: rd = rows[0]["read_seconds"]
            got = [r for r in rows if "op" in r]
            if cut is not None or (len(got) < len(left) and not (got and got[-1]["status"] == "timeout")): got.append({"status": "crash", "code": code, "line": (cut or "")[:300]})
            for g, (k, t, op, c, _) in zip(got, left): out.append({"file": fid, **g, "k": k, "tool": t, "class": c, "op": OPS[op], "read_seconds": rd})
            left = left[max(1, len(got)):]
        return out

    with open(a.out, "w", encoding="utf-8", newline="\n") as f, ThreadPoolExecutor(a.jobs) as ex:
        for rs in ex.map(one, todo):
            for r in rs: f.write(json.dumps(r) + "\n")
            f.flush()
    print("%.0f s" % (time.time() - t0)); table(a)


def table(a):
    N = {(r["file"], r["k"], r["tool"], r["op"]): r for r in load(a.out)}; O = {(r["file"], r["k"], r["tool"], r["op"]): r for r in load(OLD)}
    for cls in ("generic", "flush"):
        K = [k for k, r in N.items() if r["class"] == cls and r["status"] != "no tool"]
        if not K: continue
        S = [k for k in K if N[k]["status"] == "solved"]; ex = [k for k in K if O[k].get("status") == "solved"]; rh = [k for k in K if (O[k].get("rhino") or {}).get("outcome") == "closed"]
        print("== %s: %d operations; fast solved %d (%.1f%%), exact solved %d (%.1f%%), Rhino closed %d (%.1f%%)" % (cls, len(K), len(S), 100 * len(S) / len(K), len(ex), 100 * len(ex) / len(K), len(rh), 100 * len(rh) / len(K)))
        for w, n in collections.Counter((N[k]["status"], N[k].get("kind", ""), N[k].get("why", "")[:110]) for k in K if N[k]["status"] != "solved").most_common(a.show): print("   %4d  %s" % (n, " | ".join(w)))
        def vols(name, ref):
            d = sorted(((abs(N[k]["volume"] - v) / max(abs(v), 1e-6 * N[k]["volume_a"]), k, N[k]["volume"], v) for k in S for v in [ref(O[k])] if v is not None), reverse=True)
            if not d: return
            print("  volume against %s: compared %d, median %.1e, " % (name, len(d), statistics.median(x[0] for x in d)) + ", ".join("> %g: %d" % (c, sum(x[0] > c for x in d)) for c in (1e-8, 1e-6, 1e-5, 1e-4, 1e-3)))
            for x in d[:a.show]: print("     %.1e  %s  fast %.10g  %.10g" % (x[0], " ".join(map(str, x[1])), x[2], x[3]))
        vols("exact", lambda o: o.get("volume") if o.get("status") == "solved" else None); vols("Rhino", lambda o: (o.get("rhino") or {}).get("volume") if (o.get("rhino") or {}).get("outcome") == "closed" else None)
        # the identity of the three volumes where all are solved
        g = collections.defaultdict(dict)
        for k in S: g[k[:3]][k[3]] = N[k]
        e = [max(abs(x["union"]["volume"] + x["intersection"]["volume"] - x["union"]["volume_a"] - x["union"]["volume_b"]), abs(x["difference"]["volume"] + x["intersection"]["volume"] - x["union"]["volume_a"])) / x["union"]["volume_a"] for x in g.values() if len(x) == 3]
        if e: print("  identities (three volumes, relative to the solid): %d triples, median %.1e, " % (len(e), statistics.median(e)) + ", ".join("> %g: %d" % (c, sum(x > c for x in e)) for c in (1e-8, 1e-6, 1e-5, 1e-4)))
        def secs(name, get):
            p = [(N[k]["seconds"], get(O[k])) for k in S if get(O[k])]
            if p: r = [y / max(x, 1e-6) for x, y in p]; print("  seconds, both solved with %s (%d): fast median %.5f, 95%% %.4f, sum %.1f; %s median %.4f, 95%% %.3f, sum %.1f; ratio median %.1f, faster in %.1f%%" % (name, len(p), statistics.median(x for x, _ in p), quant([x for x, _ in p], .95), sum(x for x, _ in p), name, statistics.median(y for _, y in p), quant([y for _, y in p], .95), sum(y for _, y in p), statistics.median(r), 100 * sum(x > 1 for x in r) / len(r)))
        s = [N[k]["seconds"] for k in S]; print("  seconds, all that fast solved: median %.5f, 95%% %.4f, most %.3f; all asked: over 1 s %d" % (statistics.median(s), quant(s, .95), max(s), sum(N[k].get("seconds", 0) > 1 for k in K)))
        secs("exact", lambda o: o.get("seconds") if o.get("status") == "solved" else None); secs("Rhino", lambda o: (o.get("rhino") or {}).get("seconds") if (o.get("rhino") or {}).get("outcome") == "closed" else None)
        ff = sum(1 for k in S if (O[k].get("rhino") or {}).get("outcome") == "closed" and O[k]["rhino"].get("faces") == N[k]["result_faces"]); print("  as many faces as Rhino: %d of %d" % (ff, sum(1 for k in S if (O[k].get("rhino") or {}).get("outcome") == "closed")))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=("run", "table")); ap.add_argument("--out", default=os.path.join(REC, "tools.jsonl")); ap.add_argument("--exe", default=os.path.join(ROOT, "build", "fb_tool_step.exe" if os.name == "nt" else "fb_tool_step"))
    ap.add_argument("--limit", type=float, default=10); ap.add_argument("--jobs", type=int, default=1); ap.add_argument("--keep"); ap.add_argument("--only"); ap.add_argument("--every", type=int, default=1); ap.add_argument("--show", type=int, default=15)
    a = ap.parse_args(); (run if a.cmd == "run" else table)(a)


if __name__ == "__main__": main()
