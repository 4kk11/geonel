#!/usr/bin/env python3
"""fb_records_diff.py - two records of the same measure, operation by operation.

  python tools/fb/fb_records_diff.py <all|pairs|tools|split|fillet|many|read> <old.jsonl> <new.jsonl> [--out diff.jsonl] [--eps 1e-9] [--show 12]

Every operation falls in one of: same, refused both (same words / other words), solved -> refused, refused -> solved,
volume (further apart than --eps of the solids that went in), faces (only the number of faces, parts or solids is another),
time (a timeout or a crash on one side), only old / only new. The solids that went in are compared too ("input").
Nothing is said about which side is right. Exit 1 when a side has no operation at all (a record that was skipped).
"""
import argparse, collections, json, re, sys
OPS = ("union", "intersection", "difference")
def load(p): return [json.loads(l) for l in open(p, encoding="utf-8") if l.strip()]


def cell(q, r, scale, vol=None, count=None):
    s = q.get("status") or ("timeout" if "timeout" in r or "timeout" in q else "crash")
    s = {"empty": "solved", "error": "refused", "died": "crash", "lost": "crash"}.get(s, s)
    return {"st": s, "why": (q.get("kind") or "") + ": " + (q.get("why") or ""), "vol": vol, "n": count, "ms": q.get("ms"), "scale": scale}


def rows(kind, R):
    out = {}; inp = {}; lost = []
    for r in R:
        f = r["file"]
        if "lost" in r: lost.append((f, r["lost"])); continue
        if kind == "read":
            out[(f, "file")] = {"st": "solved" if r["status"] == "ok" else r["status"], "why": str(r.get("why", "")), "vol": None, "n": len(r.get("solids", [])), "ms": 1e3 * r.get("seconds", 0), "scale": 1}
            for s in r.get("solids", []): out[(f, s["k"])] = {"st": "solved" if s["ok"] else "refused", "why": str(s.get("why", "")), "vol": [s["volume"]] if s.get("ok") else None, "n": s.get("file_faces"), "ms": None, "scale": abs(s.get("volume") or 1)}
        elif kind in ("all", "pairs", "many"):
            key = {"all": lambda: (f, r["k"], r["t"]), "pairs": lambda: (f, r["i"], r["j"]), "many": lambda: (f, r["k"])}[kind](); b = r.get("vb", r.get("vt")); s = (r["va"] + b) if "va" in r and b is not None else 1
            if "va" in r: inp[key] = (r["va"], b)
            for o in OPS: q = r.get(o) or {}; out[key + (o,)] = cell(q, r, s, [q["volume"]] if "volume" in q else None, [q.get("faces"), q.get("solids")])
        elif kind == "tools":
            key = (f, r["k"], r["tool"], r["op"]); s = r.get("volume_a", 1) + r.get("volume_b", 0); inp[key[:3]] = (r.get("volume_a"), r.get("volume_b")); q = dict(r); q["ms"] = 1e3 * r.get("seconds", 0)
            out[key] = cell(q, r, s, [r["volume"]] if "volume" in r else None, r.get("result_faces"))
        elif kind == "split":
            key = (f, r["k"], r["t"]); inp[key[:2]] = (r.get("va"),); out[key] = cell(r, r, r.get("va", 1), r.get("volumes"), r.get("parts"))
        elif kind == "fillet":
            key = (f, r["k"], r["t"]); inp[key[:2]] = (r.get("va"),); out[key] = cell(r, r, r.get("va", 1), [r["volume"]] if "volume" in r else None, [r.get("edges"), r.get("rounds"), r.get("corners"), r.get("e0"), r.get("picks")])
    return out, inp, lost


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("kind", choices=("all", "pairs", "tools", "split", "fillet", "many", "read")); ap.add_argument("old"); ap.add_argument("new"); ap.add_argument("--out"); ap.add_argument("--eps", type=float, default=1e-9); ap.add_argument("--show", type=int, default=12); a = ap.parse_args()
    (O, io, lo), (N, inn, ln) = rows(a.kind, load(a.old)), rows(a.kind, load(a.new)); C = collections.defaultdict(list); far = []
    for k in list(O) + [k for k in N if k not in O]:
        o, n = O.get(k), N.get(k); d = None
        if o is None or n is None: c = "only new" if o is None else "only old"
        elif {o["st"], n["st"]} - {"solved", "refused", "not read"}: c = "time: %s -> %s" % (o["st"], n["st"])
        elif o["st"] != n["st"]: c = "%s -> %s" % (o["st"], n["st"])
        elif o["st"] != "solved": c = "refused both" if re.sub(r"[-+\d.e]+", "#", o["why"]) == re.sub(r"[-+\d.e]+", "#", n["why"]) else "refused both, other words"
        else:
            if (o["vol"] is None) != (n["vol"] is None) or (o["vol"] and len(o["vol"]) != len(n["vol"])): d = float("inf")
            elif o["vol"]: d = max(abs(x - y) for x, y in zip(o["vol"], n["vol"])) / abs(o["scale"] or 1)
            c = "volume" if d is not None and not d <= a.eps else "faces" if o["n"] != n["n"] else "same"
        C[c].append((d or 0, k, o, n))
    bad = [(k, io[k], inn[k]) for k in io if k in inn and any((x is None) != (y is None) or (x is not None and abs(x - y) > a.eps * max(abs(x), 1e-300)) for x, y in zip(io[k], inn[k]))]
    print("%s: old %d, new %d; %s; input of another volume %d; lost files %s -> %s" % (a.kind, len(O), len(N), {c: len(v) for c, v in sorted(C.items(), key=lambda x: -len(x[1]))}, len(bad), lo, ln))
    if C["volume"]: print("  volume, of what went in: %s" % {t: sum(x[0] > t for x in C["volume"]) for t in (1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3)})
    for c, v in C.items():
        if c in ("same", "refused both") or not v: continue
        v.sort(key=lambda x: -x[0]); print("-- %s: %d" % (c, len(v)))
        for d, k, o, n in v[:a.show]: print("   %.1e %s | %s | %s" % (d, " ".join(map(str, k)), *[("%s %s %s" % (x["vol"], x["n"], "" if x["st"] == "solved" else x["why"][:120])) if x else "-" for x in (o, n)]))
    for x in bad[:a.show]: print("   input", *x)
    p = [(o["ms"], n["ms"]) for v in (C["same"], C["faces"], C["volume"]) for _, _, o, n in v if o["ms"] and n["ms"]]
    if p: q = sorted(y / x for x, y in p); print("  ms (only to be believed when both were measured in turn): sum %.0f -> %.0f, ratio median %.3f, 95%% %.2f" % (sum(x for x, _ in p), sum(y for _, y in p), q[len(q) // 2], q[int(.95 * len(q))]))
    if a.out:
        with open(a.out, "w", encoding="utf-8", newline="\n") as g: g.writelines(json.dumps({"class": c, "d": d, "key": k, "old": o, "new": n}, ensure_ascii=False) + "\n" for c, v in C.items() if c != "same" for d, k, o, n in v)
    return 0 if O and N else 1


if __name__ == "__main__": sys.exit(main())
