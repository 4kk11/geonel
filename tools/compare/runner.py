"""One operation at a time: every problem by every kernel in turn, the workers warm. What is recorded is not done again."""
import os, time
from concurrent.futures import ThreadPoolExecutor
from . import judge, reads, records
from .kernels.base import ANSWERED


BUDGET = 4  # seconds for the points of one solid


def ask(kernel, q, limit):
    """A request that did not get as far as reading its operands says nothing about the kernel: once more, with a new worker."""
    r = kernel.request(q, limit)
    if r.get("status") in ("timeout", "crash") and r.get("phase") == "start": r = dict(kernel.request(q, limit), asked_twice=True)
    return r


def stamp(): return time.strftime("%Y-%m-%dT%H:%M:%S%z")


def measure(path, problems, files, kernels, D, reps, slow, limit, work, say=lambda s: print(s, flush=True), calm=None, reader=None):
    """calm: a records.Calm; what was measured on a busy machine is then measured once more. kernels: started ones, {id: Kernel}. D: what records.load tells of `path`.
    reader: a reads.Reader; the files of the answers are read by OCCT when all is measured (a record `reads`, and in the result). GK_COMPARE_KEEP=<folder>: they stay there"""
    names = list(kernels); kinds = {k: set(D["kernels"][k]["kinds"]) for k in names}; out = os.path.join(work, "result_%d.step" % os.getpid()); t0 = time.monotonic(); left = [p for p in problems if any((p["id"], k) not in D["results"] for k in names)]; gone = {}; wait = []
    for n, p in enumerate(left):
        i = problems.index(p) % len(names)
        for k in names[i:] + names[:i]:  # (another one first each time)
            if (p["id"], k) in D["results"] or k in gone: continue
            r = dict(type="result", problem=p["id"], kernel=k)
            if p["kind"] not in kinds[k]: r["status"] = "unsupported"
            else:
                if os.path.exists(out): os.remove(out)  # (Rhino keeps a copy of a file that it writes over: work that the others do not have)
                a, b = files[p["id"]]; t = records.ticks()
                try: r.update(ask(kernels[k], dict(cmd="run", id=str(n), kind=p["kind"], op=p["op"], a=a, b=b, reps=reps, slow=slow, out=out), limit))
                except RuntimeError as e: gone[k] = str(e); say("  %s を止める: %s" % (k, e)); continue
                r["busy"] = records.busy(t, records.ticks())
                if calm and (r["busy"] or 0) > calm.BUSY and r["status"] not in ("timeout", "crash") and calm.wait():
                    t = records.ticks()
                    try: r = dict(ask(kernels[k], dict(cmd="run", id=str(n), kind=p["kind"], op=p["op"], a=a, b=b, reps=reps, slow=slow, out=out), limit), type="result", problem=p["id"], kernel=k, measured_twice=True)
                    except RuntimeError as e: gone[k] = str(e); say("  %s を止める: %s" % (k, e)); continue
                    r["busy"] = records.busy(t, records.ticks())
            if reader and r["status"] == "solved" and os.path.exists(out): kept = os.path.join(work, "answers_%d" % os.getpid(), "%d_%s.step" % (n, k)); os.makedirs(os.path.dirname(kept), exist_ok=True); os.replace(out, kept); wait.append((r, kept, a + b))
            r["at"] = stamp(); records.append(path, r); D["results"][p["id"], k] = r
        if n % 20 == 19 or n == len(left) - 1: say("  %d / %d（%.0f 秒）" % (n + 1, len(left), time.monotonic() - t0))
    if os.path.exists(out): os.remove(out)
    keep = os.environ.get("GK_COMPARE_KEEP")
    for r, f, solids in wait:
        q = reader.ask(f, 1e9 * r["volume"], solids); r["reads"] = reads.said(q); records.append(path, dict(type="reads", problem=r["problem"], kernel=r["kernel"], said=r["reads"], volume=None if q.get("volume") is None else 1e-9 * q["volume"], triangles=None if q.get("triangles") is None else 1e-9 * q["triangles"], sound=q.get("sound"), inputs_sound=q.get("inputs_sound")))
        if keep: os.makedirs(os.path.join(keep, r["kernel"]), exist_ok=True); os.replace(f, os.path.join(keep, r["kernel"], r["problem"].replace("/", "__") + ".step"))
        else: os.remove(f)
    if wait: os.rmdir(os.path.dirname(wait[0][1])); say("  答えの STEP を OCCT で読んだ: %d、別物 %d" % (len(wait), sum(r["reads"] != "ok" for r, _, _ in wait)))
    return gone


def settle(path, problems, files, kernels, D, n_points, limit, work, say=lambda s: print(s, flush=True), triangles=None):
    """the verdicts; the points are asked only where the volumes do not settle it. triangles: a triangles.Triangles, or None"""
    fam = {k: v["family"] for k, v in D["kernels"].items()}; asked = 0
    for p in problems:
        R = {k: D["results"][p["id"], k] for k in D["kernels"] if (p["id"], k) in D["results"]}; seen = {k: [r["status"], r.get("volume")] + ([r["reads"]] if r.get("reads", "ok") != "ok" else []) for k, r in R.items()}
        if (D["verdicts"].get(p["id"]) or {}).get("of") == seen: continue
        V, more = judge.first(p, R, fam); solids = list(files[p["id"]][0]) + ([] if p["kind"] == "split" else list(files[p["id"]][1])); off = {}
        if triangles and (more or judge.reads_differ(R)):
            off = judge.misread(R, fam, triangles.ask(solids))
            if off: V, more = judge.first(p, R, fam, off)
        if more and kernels:
            pts = judge.points(p, n_points); f = os.path.join(work, "points_%d.txt" % os.getpid()); asked += 1
            with open(f, "w", encoding="ascii") as g: g.writelines("%r %r %r\n" % x for x in pts)
            def told(k):
                try: return k, ask(kernels[k], dict(cmd="classify", id="c", budget=BUDGET, kind=p["kind"], op=p["op"], a=files[p["id"]][0], b=files[p["id"]][1], points=f), limit)
                except RuntimeError: return k, {}
            with ThreadPoolExecutor(len(kernels)) as ex: C = dict(ex.map(told, [k for k in kernels if p["kind"] in D["kernels"][k]["kinds"] and R.get(k, {}).get("status") not in ("input", "timeout", "crash")]))  # (nothing is timed here: all at once)
            os.remove(f)
            for k in R:  # (another setting of a kernel that was asked, with the same answer)
                for o in list(C):
                    if k not in C and k not in kernels and fam[o] == fam[k] and R[k]["status"] == R[o]["status"] and judge.far(judge.signature(p, R[k]), judge.signature(p, R[o]), judge.scale_of(p, R) or 1) < 1e-9: C[k] = C[o]
            V = judge.by_points(p, R, C, pts, triangles and (lambda q: (lambda T: T and all("inside" in t for t in T) and [t["inside"] for t in T])(triangles.ask(solids, q))))
        V = judge.filed(R, V); v = dict(type="verdict", problem=p["id"], kernels=V, silent=judge.silent(p, R, V), of=seen, **(dict(misread=off) if off else {})); records.append(path, v); D["verdicts"][p["id"]] = v
    say("  判定 %d、うち点で確かめた %d" % (len(problems), asked))


def table(D):
    """a summary in text: per kernel solved / right / wrong / undecided / not answered / unsupported, and the median of op_ms"""
    L = ["%-14s %6s %6s %6s %6s %6s %6s %6s %6s %6s %6s %9s" % ("", "演算", "解けた", "正しい", "誤り", "別物", "未判定", "無反応", "答無し", "時間切", "未対応", "中央値ms")]
    for k in D["kernels"]:
        R = [(p, r) for (p, q), r in D["results"].items() if q == k]; ok = [(p, r) for p, r in R if r["status"] in ANSWERED]; v = [((D["verdicts"].get(p) or {}).get("kernels") or {}).get(k, {}).get("verdict") for p, _ in ok]; t = sorted(r["op_ms"] for _, r in ok if r.get("op_ms") is not None); quiet = sum(k in ((D["verdicts"].get(p) or {}).get("silent") or []) for p, _ in R); c = lambda *s: sum(r["status"] in s for _, r in R)
        L.append("%-14s %8d %8d %8d %8d %8d %8d %8d %8d %8d %8d %11.2f" % (k, len(R), len(ok), v.count("right"), v.count("wrong"), v.count("misread"), len(v) - v.count("right") - v.count("wrong") - v.count("misread"), quiet, c("refused", "invalid", "input") - quiet, c("timeout", "crash"), c("unsupported"), t[len(t) // 2] if t else float("nan")))
    return "\n".join(L)
