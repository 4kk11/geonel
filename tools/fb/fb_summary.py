#!/usr/bin/env python3
"""fb_summary.py - the records of the fast engine (samples/fast_v1_records) in the figures of the table of points.

  python tools/fb/fb_summary.py       writes samples/fast_v1_records/summary.json and prints it

The same operations as tb_tools_summary.json: "cut" = the tool bites into the part (what is apart or nested is not
counted: there Rhino returns no closed solid by design, and counting it would make Rhino look worse than it is).
confirmed: the volume is that of the exact engine within 1e-5 of the two solids, or that of Rhino 8 within 1e-4.
"""
import json, os, statistics as st
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = os.path.join(ROOT, "samples", "fast_v1_records"); E = os.path.join(ROOT, "samples", "realcorpus_v1_records")


def load(p): return [json.loads(l) for l in open(p, encoding="utf-8") if l.strip()]


def pctl(v, q): v = sorted(v); return v[min(len(v) - 1, int(q * len(v)))]


def tools(cls, only_cut):
    F = {(r["file"], r["k"], r["tool"], r["op"]): r for r in load(os.path.join(D, "tools.jsonl"))}; s = {"ops": 0, "solved": 0, "confirmed": 0, "by_exact": 0, "by_rhino": 0, "rhino_ran": 0, "rhino_closed": 0, "both": 0}; ratio = []; sec = []; rs = []; layer = {}; unconf = []
    for o in load(os.path.join(E, "tb_tools.jsonl")):
        k = (o["file"], o["k"], o["tool"], o["op"]); f = F.get(k)
        if o.get("class") != cls or o.get("left_out") or f is None or (only_cut and o.get("placement") != "cut"): continue
        h = o.get("rhino") or {}; closed = h.get("outcome") == "closed"; s["ops"] += 1; s["rhino_ran"] += bool(h); s["rhino_closed"] += closed; L = layer.setdefault(str(o["layer"]), [0, 0]); L[1] += 1
        if f["status"] != "solved": continue
        s["solved"] += 1; L[0] += 1; sec.append(f["seconds"]); size = f["volume_a"] + f["volume_b"]; v = f["volume"]
        e = o["status"] == "solved" and abs(v - o["volume"]) <= 1e-5 * size; r = closed and h.get("volume") is not None and abs(v - h["volume"]) <= 1e-4 * size
        s["by_exact"] += e; s["by_rhino"] += r; s["confirmed"] += e or r
        if not (e or r): unconf.append(list(k) + [v, o.get("volume"), h.get("outcome"), h.get("volume")])
        if closed: s["both"] += 1; rs.append(h["seconds"]); ratio.append(f["seconds"] / max(h["seconds"], 1e-3))
    s.update(ms={"median": round(1e3 * st.median(sec), 3), "p95": round(1e3 * pctl(sec, .95), 2), "max": round(1e3 * max(sec), 1)}, rhino_ms_median=round(1e3 * st.median(rs), 1), ratio_to_rhino_median=round(st.median(ratio), 4), by_layer=layer, unconfirmed=unconf); return s


def main():
    out = {"cut": tools("generic", True), "flush": tools("flush", False)}
    X = {(r["file"], r["k"], r["k2"], r["op"]): r for r in load(os.path.join(E, "tb_pairs.jsonl"))}; p = {"ops": 0, "solved": 0, "confirmed": 0, "by_rhino_only": 0}; ms = []
    Q = {(*r["id"], r["op"]): r for r in load(os.path.join(D, "rhino_bool.jsonl"))}; OK = ("agree 1e-4", "both empty")

    def rhino(key, va):  # Rhino's own Boolean says the same (an empty list for A - B: it found no intersection, so A)
        r = Q.get(key); return bool(r) and r["fast"] is not None and (r["verdict"] in OK or (r["verdict"] == "Rhino: an empty list" and key[-1] == "difference" and abs(r["fast"] - va) <= 1e-6 * r["size"]))
    for r in load(os.path.join(D, "pairs.jsonl")):
        for op in ("union", "intersection", "difference"):
            p["ops"] += 1; q = r.get(op) or {}; e = X[(r["file"], r["i"], r["j"], op)]
            if q.get("status") != "solved": continue
            p["solved"] += 1; ms.append(q["ms"]); x = e["status"] == "solved" and abs(q["volume"] - e["volume"]) <= 1e-5 * (r["va"] + r["vb"]); y = not x and rhino(("pair", r["file"], r["i"], r["j"], op), r["va"]); p["confirmed"] += x or y; p["by_rhino_only"] += y
    p["ms"] = {"median": round(st.median(ms), 3), "p95": round(pctl(ms, .95), 2), "max": round(max(ms), 1)}; out["pairs"] = p
    R = load(os.path.join(D, "read.jsonl")); out["read"] = {"files": len(R), "files_whole": sum(bool(r.get("solids")) and all(s["ok"] for s in r["solids"]) for r in R), "files_without_a_solid": sum(not r.get("solids") for r in R), "solids": sum(len(r.get("solids", [])) for r in R), "solids_read": sum(bool(s["ok"]) for r in R for s in r.get("solids", []))}
    for name, free in (("all_plain", False), ("all_free", True)):
        n = ok = 0; k = set(); ag = far = 0; far_files = set(); closed = 0
        for r in load(os.path.join(D, "all.jsonl")):
            if bool(r["free"]) != free: continue
            k.add((r["file"], r["k"])); n += 3
            for o in ("union", "intersection", "difference"):
                q = Q.get(("all", r["file"], r["k"], r["t"], o)); ag += rhino(("all", r["file"], r["k"], r["t"], o), r["va"]); closed += bool(q) and (("rhino" in q) or q["verdict"] in ("both empty", "Rhino: an empty list"))
                if q and q["verdict"] == "DIFFER": far += 1; far_files.add(r["file"][:12])
            ok += sum((r.get(o) or {}).get("status") == "solved" for o in ("union", "intersection", "difference"))
        out[name] = {"solids": len(k), "ops": n, "solved": ok}
        if free: out[name].update(rhino_answers=closed, rhino_agrees=ag, rhino_differs_over_1e_3=far, differs_in=sorted(far_files))
    f = os.path.join(D, "rhino_read_back.json"); out["read_back"] = json.load(open(f, encoding="utf-8")) if os.path.exists(f) else None
    json.dump(out, open(os.path.join(D, "summary.json"), "w", encoding="utf-8", newline="\n"), ensure_ascii=False, indent=1); print(json.dumps(out, ensure_ascii=False)[:3500])


if __name__ == "__main__": main()
