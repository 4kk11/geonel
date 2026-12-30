#!/usr/bin/env python3
"""Writes dashboard/parity_summary.json (one row per category, for the dashboard) from dashboard/parity.json."""
import json, pathlib, subprocess
ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
d = json.loads((ROOT / "dashboard" / "parity.json").read_text())
NAMES = {"all": "全体", "aa": "解析曲面どうし", "af": "解析 × 自由曲面", "ff": "自由曲面どうし", "sp": "特別な配置"}
def row(key, order, s):
    return {"cat": key, "order": order, "name": NAMES[key], "operations": s["operations"], "passed": s["pass"], "pass_percent": round(100 * s["pass_rate"], 1),
            "wrong_answers": s["wrong_answers"], "time_ratio_median": s["time_ratio_median"], "time_ratio_p95": s["time_ratio_p95"],
            "timeouts": s["kernel"].get("timeout", 0), "refused": s["kernel"].get("refused", 0), "kernel_solved_rhino_failed": s.get("kernel_solved_where_rhino_failed_or_invalid", 0)}
rows = [row("all", 0, d["overall"])] + [row(k, i + 1, d["categories"][k]) for i, k in enumerate(["aa", "af", "ff", "sp"])]
commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip()
meta = [{"label": "測った日時", "value": str(d["meta"].get("generated", ""))}, {"label": "コミット（集計時）", "value": commit},
        {"label": "Rhino", "value": str(d["meta"].get("rhino", ""))}, {"label": "定義", "value": json.dumps(d["meta"].get("definitions", {}), ensure_ascii=False, indent=1), "type": "code", "lang": "json"},
        {"label": "入っていないもの", "value": json.dumps(d["meta"].get("not covered", ""), ensure_ascii=False)},
        {"label": "parity_summary.py", "value": pathlib.Path(__file__).read_text(), "type": "code", "lang": "python"}]
(ROOT / "dashboard" / "parity_summary.json").write_text(json.dumps({"rows": rows, "meta": meta}, ensure_ascii=False, indent=1))
print(json.dumps(rows, ensure_ascii=False, indent=1))
