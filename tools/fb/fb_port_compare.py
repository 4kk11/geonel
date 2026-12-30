#!/usr/bin/env python3
"""fb_port_compare.py - does the fast engine answer the same on another platform? The measuring programs of the corpus
(tools/fb/fb_all_step.cpp: four tools, three Booleans each; tools/fb/fb_split_step.cpp: five cuts), built for two platforms
(`cmake --build --preset <p> --target corpus`), on every n-th file of the corpus.

  python tools/fb/fb_port_compare.py run <build folder> <out.jsonl> [--every 11] [--jobs 2] [--limit 120]
  python tools/fb/fb_port_compare.py both <build folder> <build folder> [--every 11] ...    each file on both, one after the
                                       other in the same minute: the times can be held against each other
  python tools/fb/fb_port_compare.py diff <a.jsonl> <b.jsonl>        what `both` prints at its end; a is the reference

A build folder holds fb_all_step and fb_split_step (.exe, or .js for wasm: run by node). The corpus: REALCORPUS_DATA.
The volumes of `run` are doubles printed in full; the times are of the operation alone (reading is not in them).
Exit code of both and diff: 1 when an operation is solved on one side only, or a volume or number of faces differs.
"""
import argparse, json, os, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus")]
import realcorpus_run as rc  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("what", choices=("run", "both", "diff")); ap.add_argument("x"); ap.add_argument("y"); ap.add_argument("--every", type=int, default=11); ap.add_argument("--jobs", type=int, default=2); ap.add_argument("--limit", type=float, default=120); a = ap.parse_args()
OPS = ("union", "intersection", "difference")


def program(folder, name):
    for end in (".exe", ".js", ""):
        p = os.path.join(os.path.abspath(folder), name + end)
        if os.path.isfile(p): return ([shutil.which("node") or "node"] if end == ".js" else []) + [p]
    sys.exit("%s is not in %s: cmake --build --preset <preset> --target corpus" % (name, folder))


def ask(folder, e):
    """the lines of both programs for one file; a program that ends badly or passes the limit is told, not hidden"""
    out = []
    for name in ("fb_all_step", "fb_split_step"):
        end = ""
        try: p = subprocess.run(program(folder, name) + [rc.local_path(e)], capture_output=True, timeout=a.limit); text = p.stdout; end = "exit %d" % p.returncode if p.returncode else ""
        except subprocess.TimeoutExpired as x: text = x.stdout or b""; end = "limit"
        for l in text.decode("utf-8", "replace").splitlines():
            try: r = json.loads(l)
            except ValueError: end = end or "cut line"; continue
            r.update(file=e["id"], step=name); out.append(r)
        if end: out.append({"file": e["id"], "step": name, "ended": end})
    return out


def cases(R):
    """{(file, step, solid, tool, operation): (status, volumes, faces, ms)}"""
    C = {}
    for r in R:
        if "ended" in r: continue
        k = (r["file"], r["step"], r["k"], r["t"])
        if r["step"] == "fb_all_step":
            for o in OPS: q = r.get(o) or {"status": "none"}; C[k + (o,)] = (q["status"], [q.get("volume")] if "volume" in q else [], [q.get("faces")], q.get("ms"), r["va"])
        else: C[k + ("split",)] = (r.get("status", "none"), r.get("volumes", []), r.get("parts", []), r.get("ms"), r["va"])
    return C


def diff(A, B):
    for n, R in (("a", A), ("b", B)):
        for r in R:
            if "ended" in r: print("  %s: %s of %s: %s" % (n, r["step"], r["file"], r["ended"]))
    P, Q = cases(A), cases(B); both = sorted(set(P) & set(Q), key=str); print("operations: a %d, b %d, both %d" % (len(P), len(Q), len(both))); bad = len(set(P) ^ set(Q)); far = []; ratio = []; ms = [[], []]; solved = [0, 0]
    for k in both:
        p, q = P[k], Q[k]; solved[0] += p[0] == "solved"; solved[1] += q[0] == "solved"
        if p[0] != q[0]: bad += 1; print("  another status:", k, p[0], q[0]); continue
        if p[0] != "solved": continue
        if p[2] != q[2]: bad += 1; print("  another number of faces or parts:", k, p[2], q[2])
        if len(p[1]) == len(q[1]): far.append((max([abs(x - y) for x, y in zip(p[1], q[1])] or [0]) / abs(p[4] or 1), k))
        ms[0].append(p[3]); ms[1].append(q[3])
        if p[3] > 0.05: ratio.append(q[3] / p[3])
    far.sort(key=lambda t: t[0], reverse=True); over = [t for t in far if t[0] > 1e-6]; bad += len(over)
    print("solved: a %d, b %d of %d" % (solved[0], solved[1], len(both)))
    print("volumes, how far apart (of the volume of the solid): the same to the last bit %d, " % sum(t[0] == 0 for t in far) + ", ".join("> %g: %d" % (e, sum(t[0] > e for t in far)) for e in (1e-12, 1e-9, 1e-7, 1e-6)) + "; most %.2g %s" % far[0] if far else "")
    for n, m in zip("ab", ms): m.sort(); print("ms of %s: median %.3f, 95%% %.1f, most %.0f, all together %.0f" % (n, m[len(m) // 2], m[int(.95 * len(m))], m[-1], sum(m)))
    ratio.sort(); print("time of b / a: all together %.2f, median %.2f, 5%% to 95%% %.2f to %.2f" % (sum(ms[1]) / sum(ms[0]), ratio[len(ratio) // 2], ratio[int(.05 * len(ratio))], ratio[int(.95 * len(ratio))])); print("DIFFERENT: %d" % bad if bad else "the same answers"); return bad


load = lambda p: [json.loads(l) for l in open(p, encoding="utf-8")]
def save(p, R): open(p, "w", encoding="utf-8", newline="\n").writelines(json.dumps(r) + "\n" for r in R)


if a.what == "diff": sys.exit(1 if diff(load(a.x), load(a.y)) else 0)
E = rc.manifest()["files"][::a.every]; lost = [e["id"] for e in E if not os.path.isfile(rc.local_path(e))]
if lost: sys.exit("%d of %d files are not in %s (REALCORPUS_DATA): %s ..." % (len(lost), len(E), rc.DATA, lost[0]))
t0 = time.time()
with ThreadPoolExecutor(a.jobs) as ex:
    if a.what == "run": R = [r for q in ex.map(lambda e: ask(a.x, e), E) for r in q]; save(a.y, R); print("%d files, %d lines, %.0f s -> %s" % (len(E), len(R), time.time() - t0, a.y)); sys.exit(0)
    X = list(ex.map(lambda e: (ask(a.x, e), ask(a.y, e)), E))
A, B = [r for x in X for r in x[0]], [r for x in X for r in x[1]]; save(os.path.join(a.x, "port.jsonl"), A); save(os.path.join(a.y, "port.jsonl"), B)
print("%d files, %.0f s; a = %s, b = %s" % (len(E), time.time() - t0, a.x, a.y)); sys.exit(1 if diff(A, B) else 0)
