#!/usr/bin/env python3
"""score.py - the table of points (dashboard/milestones.json), computed from the records.

  python tools/score.py            writes dashboard/milestones.json and prints the table
  python tools/score.py --check    prints only

Adopted on 2026-12-22 (docs/DECISIONS.md); the table before it is dashboard/milestones_until_2026-12-22.json. Every
item is "weight x a rate that a file of records gives", rounded down; what is not measured counts 0 and says so.
Since 2026-12-23 the figures are those of the fast engine, which the entrances use first: samples/fast_v1_records/
summary.json (tools/fb/fb_summary.py). Before that they were those of the exact engine (67 points on 2026-12-22).
"""
import argparse, json, math, os

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
ENTRANCES = [("型を隠す 1 本の入口（どの立体でも同じ呼び方）", True), ("コマンド geonel a.step b.step union out.step", True),
             ("断りを利用者向けの数種類に分類して返す", True), ("Rhino から呼べる（STEP の往復）。発注者が自分のモデルで試せた", False)]
ENTRANCES_NOTE = "Rhino のスクリプトは中の関数だけ実機で確かめた。対話の部分（選ぶ・聞く）を人が試すまで、4 つ目は数えない"
# known wrong outputs not yet fixed (docs/LIMITS.md, 0): none (the display mesh was fixed in round 46).
# (The STEP file of the same part was fixed in round 40, the reader's tolerance in round 41.)
KNOWN_WRONG = 0
KNOWN_WRONG_NOTE = "分かっている誤りは、表示用のメッシュ（46 回目）まで直した。見つかっていない誤りが無いことの証明ではない"


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    F = json.load(open(os.path.join(ROOT, "samples", "fast_v1_records", "summary.json"), encoding="utf-8")); C = F["cut"]; P = F["pairs"]
    items = []

    def item(id_, name, weight, rate, rule, numbers, measured=True):
        earned = 0 if rate is None else int(math.floor(weight * rate + 1e-9))
        items.append({"id": id_, "order": len(items) + 1, "name": name, "weight": weight, "earned": earned, "status": "todo" if earned == 0 else "done" if earned == weight else "partial",
                      "rate": None if rate is None else round(rate, 4), "rule": rule, "numbers": numbers, "measured": measured,
                      "detail": "%s　いまの数字: %s　点の決め方: %s" % ("" if measured else "【未測定。測るまで 0 点】", numbers, rule)})
    k = C["solved"] / C["ops"]; rh = C["rhino_closed"] / C["rhino_ran"]
    lay = "、".join("%s %.1f%%" % (n, 100.0 * C["by_layer"][str(i)][0] / C["by_layer"][str(i)][1]) for i, n in enumerate(("<=6", "7-20", "21-50", "51-100", "101+")))
    item("p1", "食い込む演算が解ける（穴・切り欠き・球・動かした部品）", 30, min(1.0, k / rh), "30 × (核が解けた率 ÷ Rhino 8 が閉じた立体を返した率)。上限 1。時間切れ（90 秒）は未解決",
         "核 %d / %d（%.1f%%）、Rhino %d / %d（%.1f%%）。面の数の層別: %s" % (C["solved"], C["ops"], 100 * k, C["rhino_closed"], C["rhino_ran"], 100 * rh, lay))
    fl = F["flush"]; r2 = (P["solved"] / P["ops"] + fl["solved"] / fl["ops"]) / 2
    item("p2", "部品どうしの面一・接触・離れた配置を正しく言える", 8, r2, "8 × (同じファイルの 2 立体の演算の率 と 面一の道具の率 の平均)",
         "2 立体 %d / %d（%.1f%%）、面一の道具 %d / %d（%.1f%%）" % (P["solved"], P["ops"], 100.0 * P["solved"] / P["ops"], fl["solved"], fl["ops"], 100.0 * fl["solved"] / fl["ops"]))
    R = F["read"]
    item("p3", "ファイルを読める（ファイル単位）", 15, R["files_whole"] / R["files"], "15 × (全部の立体を読めたファイル ÷ ファイル)。Rhino 8 は全部読むので割らない",
         "ファイル %d / %d（%.1f%%。残り %d は立体を含まない）。立体では %d / %d" % (R["files_whole"], R["files"], 100.0 * R["files_whole"] / R["files"], R["files_without_a_solid"], R["solids_read"], R["solids"]))
    B = F["read_back"]; good = B["same"]; n = B["files"]
    item("p4", "書き出した STEP を Rhino が同じ立体として読む（往復）", 8, good / n, "8 × (食い込む演算の解けた結果のうち、核が書いた STEP を Rhino 8 が同じ閉じた立体・同じ体積で読んだ割合)",
         "%d / %d（%.1f%%）。閉じた 1 立体として読まない %d、体積が 1e-3 より違う %d" % (good, n, 100.0 * good / n, B["not_closed"], B["another_volume"]))
    ratio = C["ratio_to_rhino_median"]; rate = max(0.0, min(1.0, 1.0 - math.log10(max(ratio, 1e-9) / 2.0) / math.log10(500.0)))
    item("p5", "速さ（Rhino との時間の比）", 10, rate, "10 × (1 − log10(比 ÷ 2) ÷ log10(500))。比 = 食い込む演算で両方が解けた演算の「核 ÷ Rhino」の中央値。2 倍以下で満点、1000 倍以上で 0",
         "中央値 %.3f 倍（同じ負荷での比較ではない。演算だけの時間。核の中央値 %.2f ミリ秒、Rhino %.0f ミリ秒）" % (ratio, C["ms"]["median"], C["rhino_ms_median"]))
    conf = C["confirmed"] + P["confirmed"]; solved = C["solved"] + P["solved"]
    wrong = KNOWN_WRONG
    item("p6", "誤った結果を返さない（検査と照合）", 14, max(0.0, conf / solved - 5.0 * wrong / 14.0), "14 × (解けた演算のうち、体積が厳密なエンジン（1e-5）か Rhino 8（1e-4）と合った割合) − 5 × (分かっていて未修正の誤りの数)。0 より下にはしない",
         "確かめられた %d / %d（食い込む演算 %d / %d、2 立体 %d / %d）。残りは比べる相手の答えが無い。未修正の誤り %d（%s）" % (conf, solved, C["confirmed"], C["solved"], P["confirmed"], P["solved"], wrong, KNOWN_WRONG_NOTE))
    done = sum(1 for _, d in ENTRANCES if d)
    item("p7", "使う入口（コマンド・1 本の入口・断りの分類・Rhino から）", 10, done / len(ENTRANCES), "10 × (できた項目 ÷ 4)。項目: " + " / ".join(n_ for n_, _ in ENTRANCES),
         "%d / %d。%s" % (done, len(ENTRANCES), ENTRANCES_NOTE))
    A = F["all_free"]
    item("p8", "自由曲面の面を持つ部品", 5, A["solved"] / A["ops"], "5 × (自由曲面の面を持つ立体 × 道具 4 種 × 3 演算で解けた率。読めない立体は 0 と数える)",
         "%d 立体で %d / %d（%.1f%%）。自由曲面の無い立体は %d / %d。Rhino 8 は %d / %d で答え、%d で体積が合う（1e-4）。1e-3 より違うのは %d で、辺が面から離れて書かれた %d ファイルだけ" % (A["solids"], A["solved"], A["ops"], 100.0 * A["solved"] / A["ops"], F["all_plain"]["solved"], F["all_plain"]["ops"], A["rhino_answers"], A["ops"], A["rhino_agrees"], A["rhino_differs_over_1e_3"], len(A["differs_in"])))
    total = sum(i["earned"] for i in items); weight = sum(i["weight"] for i in items)
    print("%-4s %3s %3s  %s" % ("", "配点", "点", "項目"))
    for i in items: print("%-4s %4d %4d  %s | %s" % (i["id"], i["weight"], i["earned"], i["name"], i["numbers"]))
    print("計   %4d %4d" % (weight, total))
    if not a.check:
        with open(os.path.join(ROOT, "dashboard", "milestones.json"), "w", encoding="utf-8", newline="\n") as f2:
            f2.write(json.dumps(items, ensure_ascii=False, indent=1) + "\n")


if __name__ == "__main__":
    main()
