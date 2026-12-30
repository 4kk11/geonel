#!/usr/bin/env python3
"""fb_tool_params.py - the numbers of the tools of samples/realcorpus_v1_records/tb_tools_list.jsonl, as the exact tool
(tools/tb/tb_tool_step.cpp) makes them: the fast engine's measure (tools/fb/fb_tool_step.cpp) makes the same tools from them.

  fb_tool_params.py [--exe build/tb_tool_step] [--out samples/fast_v1_records/tool_params.jsonl] [--jobs 2]

One line per line of the list with a tool: "params" (what tb_tool_step prints as tool_params, before its Boolean; the
process is ended there), or for the moved copies "box" (the box of the solid, from which the move is made)."""
import argparse, json, os, re, subprocess, sys, threading
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "tb")]
from tb_tool_corpus import load, paths  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def until(args, pattern, limit):
    p = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    t = threading.Timer(limit, p.kill); t.start(); buf = b""; m = None
    try:
        while True:
            c = p.stdout.read1(65536)
            if not c: break
            buf += c; m = re.search(pattern, buf.decode("utf-8", "replace"))
            if m: break
    finally:
        t.cancel(); p.kill(); p.wait(); p.stdout.close()
    return json.loads(m.group(1)) if m else None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--exe", default=os.path.join(ROOT, "build", "tb_tool_step.exe" if os.name == "nt" else "tb_tool_step"))
    ap.add_argument("--out", default=os.path.join(ROOT, "samples", "fast_v1_records", "tool_params.jsonl")); ap.add_argument("--jobs", type=int, default=2); ap.add_argument("--data", default=os.path.join(os.path.dirname(ROOT), "corpus-data"))
    a = ap.parse_args(); pm = paths(a.data); os.makedirs(os.path.dirname(a.out), exist_ok=True)
    done = {(r["file"], r["k"], r["tool"]) for r in load(a.out)} if os.path.exists(a.out) else set()
    rows = [r for r in load(os.path.join(ROOT, "samples", "realcorpus_v1_records", "tb_tools_list.jsonl")) if r.get("tool") and (r["file"], r["k"], r["tool"]) not in done]

    def one(r):
        f = os.path.join(a.data, pm[r["file"]]); o = {k: r[k] for k in ("file", "k", "tool", "class", "faces", "layer", "rank")}
        if r["tool"] in ("m0", "m1"): o["box"] = until([a.exe, "probe", f, str(r["k"]), "noflat"], r'"box": (\[[^\]]*\])', 60)
        else: o["params"] = until([a.exe, "run", f, str(r["k"]), r["tool"], "1", r["anchor"], r["feat"]], r'"tool_params": (\[[^\]]*\])', 120)
        return o

    with open(a.out, "a", encoding="utf-8", newline="\n") as f, ThreadPoolExecutor(a.jobs) as ex:
        for o in ex.map(one, rows): f.write(json.dumps(o) + "\n"); f.flush()
    print("done", len(rows))


if __name__ == "__main__": main()
