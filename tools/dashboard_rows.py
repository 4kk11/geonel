#!/usr/bin/env python3
"""dashboard_rows.py - the rows of dashboard/realmodels_summary.json that the page shows, brought up to date.

Run it after `python tools/corpus/realcorpus_run.py merge` (which writes the file anew) and after
`python tools/tb/tb_tool_corpus.py summary <records> --json samples/realcorpus_v1_records/tb_tools_summary.json`:

  python tools/dashboard_rows.py            rewrites dashboard/realmodels_summary.json in place
  python tools/dashboard_rows.py --check    says what would change, writes nothing

What it does (the page - dashboard/page/index.html - shows the list "rows" as one table: source, name, passed,
operations, pass_percent, wrong_answers, refused, timeouts; and takes the three figures of its first paragraph from the
rows all_read, all_cut, all_bool):

  1. the rows *_read (files read completely): the figures WITH the reader of B-reps of trimmed faces, from
     dashboard/realmodels.json (the merge writes the older path alone there: 287 of 538, while 330 are read).
     The older figures stay in the row as passed_older_path / pass_percent_older_path.
  2. the rows *_cut, *_bool (the older path): their names say that the measurement is carried over since 2026-12-09.
  3. rows of the measure "a tool bites into a part" (cat tool_*), from tb_tools_summary.json: the total, by the number
     of faces, by tool, Rhino's own answers, the agreement of the volumes, the kernel's STEP files in Rhino, flush tools.
     They come first in the table. The same figures, with the times and the most frequent refusals - which have no
     column in the table of the page -, go under the key "tools" and into "meta".
  4. "meta": which machine measured what, and what is old.

Nothing is measured here; every figure is read from the two files of records named above.
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
SUMMARY = os.path.join(ROOT, "dashboard", "realmodels_summary.json")
REAL = os.path.join(ROOT, "dashboard", "realmodels.json")
TOOLS = os.path.join(ROOT, "samples", "realcorpus_v1_records", "tb_tools_summary.json")
RECORDS = os.path.join(ROOT, "samples", "realcorpus_v1_records", "tb_tools.jsonl")
SRC = "食い込む演算"
LAYER = {"<=6": "面の数 6 以下", "7-20": "面の数 7〜20", "21-50": "面の数 21〜50", "51-100": "面の数 51〜100", "101+": "面の数 101 以上"}
FAMILY = [("cylinder", "道具: 円柱の穴（軸 3 方向）"), ("cylinder (oblique)", "道具: 斜めの穴"), ("box", "道具: 箱（切り欠き・溝・ポケット）"), ("box (turned)", "道具: 回した箱"),
          ("ball", "道具: 球"), ("moved copy", "道具: 自分の写し（平行移動）"), ("moved copy (turned)", "道具: 自分の写し（回して移動）")]
OLD = "前からの経路。2026-12-22 に直した読みで測り直した"


def pct(a, b): return None if not b else round(100.0 * a / b, 1)


def tool_rows(t):
    """the rows of the measure, and the same as one structure (for a page that shows more than the table)"""
    h = t["headline"]; rows = []

    def row(cat, name, x, **more):
        r = {"cat": cat, "source": SRC, "name": name, "operations": x["ops"], "passed": x["solved"], "pass_percent": pct(x["solved"], x["ops"]), "wrong_answers": 0,
             "timeouts": x["timeout"], "refused": x["refused"], "crashed": x["error"], "rhino_ran": x["rhino_ran"], "rhino_closed": x["rhino_closed"], "rhino_percent": pct(x["rhino_closed"], x["rhino_ran"]),
             "both_solved": x["both"], "volumes_agree": x["agree"]}
        r.update(more); rows.append(r); return r
    allc = t["cut_by_layer"]["all"]
    row("tool_cut", "核が解けた（全体。1 演算 90 秒、38 回目のライブラリ）", allc, time_ratio_median=round(h["time_ratio_median"], 1))
    for key, name in LAYER.items(): row("tool_cut_layer_" + key.replace("<=", "le").replace("+", "plus").replace("-", "_"), "核が解けた: " + name, t["cut_by_layer"][key])
    for key, name in FAMILY: row("tool_cut_family_" + key.replace(" ", "_").replace("(", "").replace(")", ""), "核が解けた: " + name, t["cut_by_family"][key])
    rows.append({"cat": "tool_rhino", "source": SRC, "name": "Rhino 8 が閉じた立体を返した（同じ演算。正しさの確認ではない）", "operations": h["rhino_ran"], "passed": h["rhino_closed"], "pass_percent": pct(h["rhino_closed"], h["rhino_ran"]),
                 "wrong_answers": None, "timeouts": None, "refused": None})
    rows.append({"cat": "tool_agree", "source": SRC, "name": "両方が結果を出した演算で体積が合う（合わない 1 は Rhino の側の誤りと判断）", "operations": h["both"], "passed": h["volumes_agree"], "pass_percent": pct(h["volumes_agree"], h["both"]),
                 "wrong_answers": h["kernel_boolean_errors"], "timeouts": None, "refused": None})
    # the kernel's STEP file of a solved operation, read by Rhino: counted from the records (verdict (a) of every operation)
    a = {}; nwrite = 0
    for line in open(RECORDS, encoding="utf-8"):
        r = json.loads(line)
        if r.get("class") == "generic" and r.get("placement") == "cut" and not r.get("left_out") and r["status"] == "solved":
            k = (r.get("a") or ["-"])[0]; a[k] = a.get(k, 0) + 1; nwrite += r.get("write") == "refused"
    good = a.get("same", 0) + a.get("within", 0); n = sum(a.values())
    rows.append({"cat": "tool_stepout", "source": SRC, "name": "核が書いた結果の STEP を Rhino が同じ閉じた立体として読む（誤り 1 = 別の立体になる書き出し。未修正）", "operations": n, "passed": good, "pass_percent": pct(good, n),
                 "wrong_answers": a.get("BEYOND", 0), "timeouts": None, "refused": nwrite, "not_the_same_closed_solid_in_rhino": a.get("NOT", 0)})
    fl = t["flush_by_family"]["all"]
    row("tool_flush", "面一の道具（別枠。食い込まない配置を含む）", fl)
    for i, r in enumerate(rows): r["order"] = i
    block = {"what": "a tool bites into a part: docs/REALCORPUS.md, 食い込む演算の物差し. Records: samples/realcorpus_v1_records/tb_tools.jsonl, summary: tb_tools_summary.json",
             "library": "38 回目の公開版（ecac4ad）。39 回目のライブラリでは測り直していない", "headline": h,
             "by_layer": [dict(layer=k, name=LAYER[k], **t["cut_by_layer"][k]) for k in LAYER], "by_tool": [dict(tool=k, name=n_, **t["cut_by_family"][k]) for k, n_ in FAMILY],
             "by_operation": t["cut_by_op"], "times_seconds": t["times"], "refusals_top": t["refusals generic tools that cut"]["top"][:10], "refusals": t["refusals generic tools that cut"]["n"],
             "step_files_in_rhino": a, "flush": t["flush_by_family"], "solids": t["list"]}
    return rows, block


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    d = json.load(open(SUMMARY, encoding="utf-8")); real = json.load(open(REAL, encoding="utf-8")); t = json.load(open(TOOLS, encoding="utf-8"))
    before = json.dumps(d, ensure_ascii=False, sort_keys=True)
    rows = [r for r in d["rows"] if not str(r["cat"]).startswith("tool_")]
    for r in rows:
        src, stage = r["cat"].split("_", 1)
        if stage == "read":   # 1. with the reader of trimmed faces
            s = real["overall"] if src == "all" else real["by_source"][src]; rd = s["with_trimmed_faces"]["read"]; by = rd["files_by_outcome_with_trimmed_faces"]
            r.update({"name": "1. 読める（ファイル単位。TB の読み手を含む）", "passed": rd["files_read_completely_with_trimmed_faces"], "pass_percent": rd["pass_percent_of_all_files_with_trimmed_faces"],
                      "timeouts": by.get("timeout", 0), "refused": by.get("refused", 0), "crashed": by.get("crashed", 0), "partly": by.get("partly", 0),
                      "passed_older_path": rd["files_read_completely_so_far"], "pass_percent_older_path": rd["pass_percent_of_all_files_so_far"],
                      "note": "compared_with_rhino / agree_with_rhino: 前からの経路で読めたファイルだけ（Rhino の記録は 2026-12-03 の測定のまま）"})
        elif stage in ("cut", "bool") and OLD not in r["name"]:   # 2. carried over
            r["name"] = r["name"].replace("（演算単位）", "（演算単位。%s）" % OLD)
    trows, block = tool_rows(t)
    for i, r in enumerate(rows): r["order"] = len(trows) + i
    d["rows"] = trows + rows; d["tools"] = block
    # 4. the meta: which machine, what is old (the merge writes the default "macOS" for every Rhino of the file)
    keep = [m for m in d["meta"] if m["label"] in ("測った日時", "コミット（集計時）", "コーパス", "定義", "入っていないもの")]
    tm = t["times"]
    extra = [
        {"label": "測った機械（核）", "value": real["meta"].get("machine", "不明") + "（dashboard/realmodels.json の meta）"},
        {"label": "Rhino（1 段目の読み込みの照合）", "value": "Rhino 8 (8.37.26307.15002), macOS と道具の既定値が書く。記録（rhino.jsonl）には版も OS も入っていない。記録は 2026-12-05 にリポジトリに入れた 7 回目（2026-12-03）の測定のままで、Windows では測り直していない"},
        {"label": "Rhino（2 立体・食い込む演算の照合）", "value": "Rhino 8、Windows。食い込む演算は 8.36（docs/REALCORPUS.md の記述）。2 立体の照合の版は記録に無く、不明"},
        {"label": "古いまま持ち越している数字", "value": "「2. 平面で切れる」「3. 箱との演算」（前からの経路）は 2026-12-22 に直した読みで測り直した。1 段目の Rhino との照合は 2026-12-03 のまま。食い込む演算は 38 回目のライブラリで測り、39 回目では測り直していない"},
        {"label": "食い込む演算の時間（演算だけ。同じ負荷での比較ではない）", "value": "核（解けた %d）: 中央値 %.2f 秒・p90 %.1f 秒・p95 %.1f 秒・最大 %.1f 秒。Rhino 8（閉じた %d）: 中央値 %.3f 秒・p95 %.2f 秒。核 ÷ Rhino（両方が解けた %d）: 中央値 %.1f 倍・p90 %.0f 倍・p95 %.0f 倍"
         % (tm["kernel, solved"]["n"], tm["kernel, solved"]["median"], tm["kernel, solved"]["p90"], tm["kernel, solved"]["p95"], tm["kernel, solved"]["max"], tm["Rhino, closed"]["n"], tm["Rhino, closed"]["median"], tm["Rhino, closed"]["p95"],
            tm["ratio"]["n"], tm["ratio"]["median"], tm["ratio"]["p90"], tm["ratio"]["p95"])},
        {"label": "食い込む演算の断りの上位（%d 件のうち）" % block["refusals"], "value": json.dumps([{"n": x["n"], "why": x["why"]} for x in block["refusals_top"]], ensure_ascii=False, indent=1), "type": "code", "lang": "json"},
    ]
    d["meta"] = keep[:2] + extra + keep[2:]
    after = json.dumps(d, ensure_ascii=False, sort_keys=True)
    print("rows: %d (%d of the measure of tools first), meta: %d; %s" % (len(d["rows"]), len(trows), len(d["meta"]), "no change" if before == after else "changed"))
    for r in d["rows"][: len(trows)] + [r for r in rows if r["cat"].startswith("all_")]:
        print("  %-34s %5s / %5s  %5s%%  誤り %s 断り %s 時間切れ %s  %s" % (r["cat"], r["passed"], r["operations"], r["pass_percent"], r.get("wrong_answers"), r.get("refused"), r.get("timeouts"), r["name"]))
    if a.check: return
    with open(SUMMARY, "w", encoding="utf-8", newline="\n") as f: f.write(json.dumps(d, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
