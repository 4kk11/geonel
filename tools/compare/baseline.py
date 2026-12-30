"""What has changed against an older run of the same problems: solved no more, solved now, slower, faster, another volume."""
from .kernels.base import ANSWERED

SLOWER, FLOOR_MS = 1.5, 1.0  # slower: more than 1.5 times and more than 1 ms


def compare(old, new):
    """old, new: records.load. -> a dict for the report"""
    out = dict(old=old["run"]["id"], old_started=old["run"]["started"], kernels={}, warnings=[], other_inputs=0)
    if old["run"].get("machine") != new["run"].get("machine"): out["warnings"].append("機械が違うので、時間の差はカーネルの差とは限らない")
    for k in ("slow", "reps", "limit"):
        if old["run"]["settings"].get(k) != new["run"]["settings"].get(k): out["warnings"].append("測り方が違う（%s: %s → %s）" % (k, old["run"]["settings"].get(k), new["run"]["settings"].get(k)))
    lo, ln = old["run"].get("load_before"), new["run"].get("load_before")
    if lo is not None and ln is not None and abs(lo - ln) > .1: out["warnings"].append("始める前の機械の忙しさが違う（%d%% → %d%%）" % (round(100 * lo), round(100 * ln)))
    same = [p for p in new["problems"] if p in old["problems"]]; fit = [p for p in same if old["problems"][p]["inputs"] == new["problems"][p]["inputs"]]; out["other_inputs"] = len(same) - len(fit); out["common"] = len(fit)
    for k in new["kernels"]:
        if k not in old["kernels"]: continue
        c = dict(old_version=old["kernels"][k]["version"], new_version=new["kernels"][k]["version"], lost=[], gained=[], slower=[], faster=[], wrong=[], moved=[], common=0); ratio = []
        for p in fit:
            a, b = old["results"].get((p, k)), new["results"].get((p, k))
            if not a or not b: continue
            c["common"] += 1; x, y = a["status"] in ANSWERED, b["status"] in ANSWERED
            if x and not y: c["lost"].append(dict(problem=p, now=b["status"], why=b.get("why")))
            if y and not x: c["gained"].append(dict(problem=p, was=a["status"]))
            va, vb = (((d["verdicts"].get(p) or {}).get("kernels") or {}).get(k, {}).get("verdict") for d in (old, new))
            if vb == "wrong" and va != "wrong": c["wrong"].append(dict(problem=p))
            if not (x and y): continue
            s = sum(v for v in b.get("input_volumes") or [] if v); d = abs((a.get("volume") or 0) - (b.get("volume") or 0)) / s if s else 0
            if d > 1e-6: c["moved"].append(dict(problem=p, off=d))
            t, u = a.get("op_ms"), b.get("op_ms")
            if not t or not u: continue
            ratio.append(u / t)
            if u > SLOWER * t and u - t > FLOOR_MS: c["slower"].append(dict(problem=p, was=t, now=u))
            if t > SLOWER * u and t - u > FLOOR_MS: c["faster"].append(dict(problem=p, was=t, now=u))
        for l in ("slower", "faster"): c[l].sort(key=lambda r: -max(r["now"] / r["was"], r["was"] / r["now"]))
        c["moved"].sort(key=lambda r: -r["off"]); ratio.sort(); c["ratio"] = ratio[len(ratio) // 2] if ratio else None; out["kernels"][k] = c
    return out


def alarm(c): return any(k["lost"] or k["slower"] or k["wrong"] for k in c["kernels"].values())
