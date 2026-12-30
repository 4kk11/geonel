"""The report: one HTML file out of the records alone. Nothing is measured here, nothing is loaded from elsewhere (the page
forbids it: Content-Security-Policy). The data go in as JSON in which no `<` stands; the page writes them as text only."""
import base64, hashlib, json, os
from .kernels.base import ANSWERED

HERE = os.path.dirname(os.path.abspath(__file__))
# the outcome of a result, the best first: key, label, what it means
OUTCOMES = [("right", "正しい", "式・別のカーネル・点のどれかで確かめた"), ("undecided", "未判定", "答えは出たが、正しいか決まらない"), ("wrong", "誤り", "閉じた立体を返したが、答えが違う"), ("misread", "別物に読まれる", "答えの体積は合うが、書いた STEP を OCCT で読むと検査に落ちるか、別の体積になる"),
            ("silent", "何も返さない", "正しい答えが空か A のままの演算で、何も返さなかった。失敗とは限らないので、解けた割合に入れない"),
            ("refused", "答えなし", "断った、または閉じた立体にならなかった"), ("broken", "時間切れ・異常終了", "時間の上限を超えた、または止まった"), ("input", "入力が読めない", "閉じた立体として読めなかった"), ("unsupported", "未対応", "その種類の演算を持たない（失敗ではない）")]


def outcome(r, v, silent=False):
    s = r["status"]
    if silent: return "silent"
    if s in ANSWERED: return (v or {}).get("verdict", "undecided")
    return {"refused": "refused", "invalid": "refused", "timeout": "broken", "crash": "broken", "input": "input", "unsupported": "unsupported"}.get(s, "broken")


def num(x, d=4): return None if x is None else float("%.*g" % (d, x))


def view(D, B=None):
    """what the page needs, and no more"""
    run = D["run"]; K = list(D["kernels"].values()); rows = []; busy = []
    for p in D["problems"].values():
        R = {}
        for k in K:
            r = D["results"].get((p["id"], k["id"]))
            if not r: continue
            w = D["verdicts"].get(p["id"]) or {}; v = (w.get("kernels") or {}).get(k["id"]); ins = sum(x for x in r.get("input_volumes") or [] if x)
            if r.get("busy") is not None and (r.get("op_ms") or 0) > 0: busy.append(r["busy"])
            R[k["id"]] = {a: b for a, b in dict(o=outcome(r, v, k["id"] in (w.get("silent") or [])), s=r["status"], op=num(r.get("op_ms")), ck=num(r.get("checked_ms")), rd=num(r.get("read_ms")), wr=num(r.get("write_ms")), v=num(r["volume"] / ins, 7) if r.get("volume") is not None and ins else None, n=r.get("solids"),
                          b=(v or {}).get("basis"), off=num((v or {}).get("off"), 2), y=(v or {}).get("why") or r.get("why") or r.get("input_note"), c=(v or {}).get("count_differs") or None).items() if b is not None}
        rows.append(dict(id=p["id"], f=p["family"], op=p["op"], n=p["name"], t=p.get("note"), faces=p.get("faces"), r=R))
    tol = {k["id"]: sorted({r["tolerance_m"] for (p, q), r in D["results"].items() if q == k["id"] and r.get("tolerance_m")}) for k in K}; busy.sort()
    return dict(run=dict(id=run["id"], started=run["started"], settings=run["settings"], machine=run["machine"], load=run.get("load_before"), busy=busy[len(busy) // 2] if busy else None, busy95=busy[int(len(busy) * .95)] if busy else None),
                kernels=[dict(id=k["id"], label=k["label"], version=k["version"], settings=dict(k["settings"], **({"tolerance_m": ", ".join("%g" % x for x in tol[k["id"]])} if tol[k["id"]] else {}))) for k in K],
                families=[dict(id=f["id"], label=f["label"], note=f["note"], picked=f["picked"], available=f["available"], left=len(f["left_out"])) for f in D["families"].values()],
                outcomes=[dict(id=a, label=b, note=c) for a, b, c in OUTCOMES], rows=rows, base=B)


def html(D, B=None):
    data = json.dumps(view(D, B), ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    for c in "<>&\u2028\u2029": data = data.replace(c, "\\u%04x" % ord(c))
    css, js = (open(os.path.join(HERE, "report." + x), encoding="utf-8").read() for x in ("css", "js")); sha = lambda t: "'sha256-%s'" % base64.b64encode(hashlib.sha256(t.encode("utf-8")).digest()).decode()
    csp = "default-src 'none'; script-src %s; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'" % sha(js)
    return "<!DOCTYPE html>\n<html lang=\"ja\"><head><meta charset=\"utf-8\"><meta http-equiv=\"Content-Security-Policy\" content=\"%s\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><title>カーネル比較</title>\n<style>%s</style></head>\n<body><main id=\"app\"></main><div id=\"tip\" role=\"status\" hidden></div>\n<script type=\"application/json\" id=\"data\">%s</script>\n<script>%s</script></body></html>\n" % (csp, css, data, js)
