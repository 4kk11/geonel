#!/usr/bin/env python3
"""Builds and runs the kernel's test suites and writes dashboard/tests.json (the dashboard's test dataset)."""
import datetime, json, pathlib, re, subprocess, time
ROOT = pathlib.Path(__file__).resolve().parent.parent
SUITES = [("tests", "平面ソリッド同士（brep.hpp）"),
          ("tests_curved", "代数的数と平面×円柱の交線（curved.hpp）"),
          ("tests_mixed", "平面＋円柱＋球（互いに交わるものを含む）のソリッド同士のブーリアン（mixed.hpp）"),
          ("tests_cone", "円錐面を持つソリッドのブーリアン（mixed.hpp）"),
          ("tests_generic", "汎用エンジン: 2変数多項式・連立の解・代数曲線の配置（bipoly.hpp, cad.hpp）"),
          ("tests_ops", "ブーリアンの周りの操作: 点の内外、殻とかたまり、平面で 2 つに切る、断面（ops.hpp）"),
          ("tests_boxes", "面・曲線片を囲む箱と絞り込み: 箱が面を含むこと、絞り込みを切った版との一致、面の多い部品の切断（generic.hpp / cad.hpp）"),
          ("tests_heal", "厳密でないデータの受け入れ: 角が倍精度で面ごとにばらばらな平面の立体を、厳密な立体に直す（heal.hpp）"),
          ("tests_step", "STEP ファイルの読み書き: 書き出して読み戻すと同じ立体（ブーリアンの差が空）。継ぎ目・半分に割れた面・多角形だけのデータ・B スプラインで書かれた円や円柱・2 つの曲面の交線の辺も受け入れる（step.hpp）"),
          ("tests_nurbs", "NURBS 曲面を厳密に有理ベジエパッチに分ける（nurbs.hpp。ブーリアンはまだ）"),
          ("tests_nurbs_chart", "NURBS のパッチの上で、平面・二次曲面・トーラスが切る曲線の厳密な配置（nurbs_chart.hpp。ブーリアンはまだ）"),
          ("tests_nurbs_solid", "NURBS のパッチと平面の蓋でできたソリッド: 閉じているかの厳密な検査、位相、体積（nurbs_solid.hpp。ブーリアンはまだ）"),
          ("tests_nurbs_cut", "NURBS のソリッドを平面で切る: 境界の厳密な分類と、2つの部分の体積（nurbs_cut.hpp。結果の B-rep はまだ）"),
          ("tests_nurbs_mesh", "NURBS のソリッド（丸ごと／平面で切った片側）の表示メッシュ: 体積が厳密な計算と合う（nurbs_mesh.hpp）"),
          ("tests_nurbs_cut2", "NURBS のソリッドを2枚の平面で同時に切る: 4つの部分の厳密な分類と体積（nurbs_cut2.hpp）"),
          ("tests_nurbs_cut3", "NURBS のソリッドを1点を通る3枚の平面で切る（8つの部分）、箱の中の体積（nurbs_cut3.hpp）"),
          ("tests_nurbs_point", "有理点が NURBS のソリッドの内側か・外側か・境界の上かの厳密な判定（nurbs_point.hpp）"),
          ("tests_nurbs_sphere", "NURBS のソリッドと球: 境界の厳密な分類、球の内側・外側の体積、球面の面の数（蓋を横切る球も。nurbs_sphere.hpp）"),
          ("tests_nurbs_cylinder", "NURBS のソリッドと円柱: 境界の厳密な分類、円柱の内側・外側の体積、円柱面の面の数（板を貫く穴も。nurbs_cylinder.hpp）"),
          ("tests_nurbs_vertex", "NURBS のパッチの配置の頂点を、カーネルの頂点（1 つの代数的数の上の 3 座標）として返す（nurbs_vertex.hpp。M5 の接続の部品）"),
          ("tests_nurbs_foreign", "ほかの曲面のチャートの配置に渡すための、NURBS の切り口の点: 3 曲面の交点、平面の断面の折り返し点、有理数 x での断面の点（nurbs_foreign.hpp。M5 の接続の部品）"),
          ("tests_nurbs_section", "NURBS のソリッドの平面の断面を、順序と向きのついた輪（辺の列と厳密な頂点）として返す（nurbs_section.hpp。M5 の接続の部品）"),
          ("tests_nurbs_brep", "切った結果を閉じた「面・辺・頂点の表」にする: 平面・球・円柱（nurbs_brep.hpp）"),
          ("tests_nurbs_ops", "同じ形を 2 通りに切る: NURBS のソリッド（nurbs_*.hpp）と解析ソリッド（ops.hpp）。平面・球・貫通穴・止まり穴で体積・塊の数・χ が一致"),
          ("tests_nurbs_bool", "NURBS のパッチを持つ立体のブーリアン（generic.hpp）を、NURBS 側の独立な計算（平面で切った体積と塊の数）で突き合わせる"),
          ("tests_nurbs_ssi", "2 枚の自由曲面のパッチの交線を、区間演算の証明つきの箱で求める（nurbs_ssi.hpp。次数によらない）"),
          ("tests_nurbs_boolean", "切られていない自由曲面の立体どうしのブーリアン（証明つきの箱の道。nurbs_boolean.hpp）を、カーネルの boolean() と突き合わせる"),
          ("tests_nurbs_csg", "いくつもの自由曲面の立体をまとめて解くブーリアン（結果の再入力。nurbs_csg.hpp）"),
          ("tests_patch", "M5 の接続: NURBS のパッチを持つ立体の boolean()（相手は平面・円柱・球・円錐・トーラス・NURBS）。解析曲面の同じ形、NURBS 側の独立な計算、2 つの道（汎用エンジンと証明つきの箱）で突き合わせる（generic.hpp, patch_solid.hpp, patch_boolean.hpp）"),
          ("tests_trimmed", "切り取られた自由曲面の面を持つ STEP の立体（丸ごとの管を、管自身の蓋の平面で切った形）の読み込みと演算。審判はパップスの定理と、ファイル側だけで計算した流束（step_trimmed.hpp）"),
          ("tests_cells", "切り取られた自由曲面の面の第 2 段: 丸ごとの担い手と「その境界のどのセルが面か」の表で持つ立体（nurbs_trim.hpp / step_cells.hpp）。表だけで作った立体を式の道と面ごとに突き合わせ、座標軸に寄らない開いた面で蓋をした管の STEP を閉じた式と突き合わせる"),
          ("tests_welded", "丸ごとの自由曲面の面と、丸ごとの円柱・円錐の帯（2 つの円の間）だけでできた STEP の立体を、帯を自由曲面の端の列から作って 1 つの立体として読む（step_welded.hpp）。審判は閉じた式（輪切りの積分）と、回転体の読み方との突き合わせ、箱・平面との演算の恒等式。継ぎ目が許容誤差を超える・閉じない・自分と交わるファイルは断る。"),
          ("tests_tb", "トリムの輪を持つ面の B-rep（tb.hpp）: 面 = 厳密な曲面とその輪、辺 = 2 枚の曲面の厳密な交線の枝、頂点 = 3 枚の曲面の証明つきの点。丸ごとの立体のブーリアンを経ずに直接組み立て、平面で切る。審判は閉じた式、丸ごとの立体の切断（nurbs_cut.hpp）とブーリアン（nurbs_csg.hpp）、箱と半空間の式、切断どうしの恒等式"),
          ("tests_tb_boolean", "トリムの輪を持つ面の B-rep どうしのブーリアン（和・共通・差）と点の内外（tb_boolean.hpp）。審判は閉じた式、boolean()（箱・円柱・球）、booleanMany（自由曲面の柱・トーラス）、体積の恒等式。同じ平面の面をまとめる前処理、断るべき配置（面一・接する・辺が面の中）"),
          ("tests_tb_step", "STEP の立体をトリムの輪を持つ面の B-rep として直接読む（step_tb.hpp）: カーネルが書いた立体と、手で書いたファイル（継ぎ目、楕円の辺、辺のない球・トーラス、B スプラインの面と辺、円錐の先、空洞）を読み、体積を式・volume() と、平面での切断を式・splitByPlane と突き合わせる。置き方（有理・無理の回転、平行移動、1000 倍・1/1000、度の角度）の族、乱数の立体と平面、断るべきファイル（辺が曲面から外れる、楕円の半軸が逆、輪が閉じない、面が欠ける、面の向きが逆、外向きの空洞）。"),
          ("tests_tb_tangent", "接する辺（フィレット）を持つ立体を STEP から TB で読み、平面で切る（tb_tangent.hpp、step_tb_tangent.hpp）: 接する辺 = 補助の曲面と 2 枚の曲面の交線 2 本（対）、接していることは有理係数の恒等式で証明。審判は閉じた式（丸めた箱・丸めた円柱・段のフィレット）、今までのカーネルの丸めた立体（ops.hpp）とその切断との突き合わせ。わずかに接していない入力は許容誤差の内なら直し、超えたら断る。接線に沿う切断・接線の端を通る切断は断る。"),
          ("tests_tb_any", "1 つの入口（tb_any.hpp）と TB の表示メッシュ（tb_mesh.hpp）: STEP の立体を今までの読み手で読み、断られた立体だけ TB として読む。体積・切断・演算（両方が今までの立体なら boolean()、TB が混ざれば今までの立体を TB に直して tbBoolean）。審判は閉じた式、断るべきもの（どちらも読めないファイル、TB に直せない立体、接する辺のある立体の演算、面一・接する配置）、両方の道で読める乱数の立体の体積・切断・箱との演算の突き合わせ（相対 1e-9）。メッシュは閉じていること、体積が分割数に応じて立体の体積に近づくこと、大きさ 2^-20〜2^20。"),
          ("tests_tb_out", "TB の立体を STEP に書く（tb_step_out.hpp の tbWriteStep / anyWriteStep）: 解析曲面は PLANE・CYLINDRICAL・SPHERICAL・CONICAL・TOROIDAL、それ以外は B_SPLINE_SURFACE、辺は LINE・CIRCLE・ELLIPSE か誤差を測った B_SPLINE_CURVE。書いたファイルを 3 通りに確かめる: ファイルの曲面と曲線だけから測った体積（審判 rv2）、読み直し（1 つの入口と TB の読み手: 体積・面の数・切断 3 つ）、今までの読み手。既知解、断るべきもの（空の立体・届かない近似・つじつまの合わない立体）、演算の結果の乱数の族"),
          ("tests_scale", "大きさを変える審判: 主な入口（boolean・切断・断面・縫い合わせ・STEP の読み書き・offsetSolid・hollowed・面取り・丸め）を、同じ配置の 2^-8・2^-12・2^-16・2^-20・2^8・2^16 倍で解き、大きさ 1 の結果と相似か（体積は倍率の 3 乗、面・殻の数は同じ、閉じている）を確かめる。断るのは数えるだけ、違う立体は失敗（ops.hpp, step.hpp, generic.hpp, step_trimmed.hpp）"),
          ("tests_selfx", "自己交差の審判: 1 つの立体の面どうしが交わっていないか（selfIntersection）。オフセットで面どうしがぶつかる配置・互いに突き抜けるシートの縫い合わせを断ること、接するだけの配置は通すこと、乱数の対で「面を寄せ集めただけの殻が交わる ⇔ ブーリアンの共通部分に体積がある」")]
import os
CXX = os.environ.get("CXX", "g++")
CXX_VERSION = subprocess.run([CXX, "--version"], capture_output=True, text=True).stdout.splitlines()[0]
build = ROOT / "build" / "status"
build.mkdir(parents=True, exist_ok=True)
rows = []
# STATUS_FROM_LOGS=<folder>: take the numbers from the logs of a run already made (build/runall.sh: <suite>.log ending in
# "exit=<suite> <code> <seconds>") instead of building and running everything again (hours, with tests_patch)
FROM_LOGS = os.environ.get("STATUS_FROM_LOGS", "")
STACK = ["-Wl,--stack,8388608"] if os.name == "nt" else []   # (as the Makefile: the default 1 MB of Windows overflows in tests_generic)
for name, target in SUITES:
    if FROM_LOGS:
        out = (pathlib.Path(FROM_LOGS) / f"{name}.log").read_text(encoding="utf-8", errors="replace")
        e = re.search(rf"^exit={name} (\d+) (\d+)\s*$", out, re.M)
        if not e or e.group(1) != "0":
            raise SystemExit(f"{name}: the log has no clean exit line")
        seconds = float(e.group(2))
    else:
        exe = build / name
        subprocess.run([CXX, "-std=c++17", "-O2", f"-I{ROOT / 'include'}", *STACK, "-o", str(exe), str(ROOT / "tests" / "exact" / f"{name}.cpp")], check=True)
        t0 = time.time()
        out = subprocess.run([str(exe)], capture_output=True, text=True, cwd=build).stdout
        seconds = round(time.time() - t0, 1)
    m = re.search(r"(\d+) checks, (\d+) failed", out)
    if not m:
        raise SystemExit(f"{name}: no summary line (crashed?)\n{out[-2000:]}")
    rows.append({"suite": name, "target": target, "checks": int(m.group(1)), "failed": int(m.group(2)), "seconds": seconds})
commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip() or "(uncommitted)"
meta = [{"label": "make_status.py", "value": pathlib.Path(__file__).read_text(encoding="utf-8"), "type": "code", "lang": "python"},
        {"label": "実行日時 (UTC)", "value": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M")},
        {"label": "コミット", "value": commit},
        {"label": "ビルド", "value": f"{CXX} -std=c++17 -O2 ({CXX_VERSION})" + ("、記録済みの実行のログから（並列で走らせた秒数）" if FROM_LOGS else "")}]
(ROOT / "dashboard" / "tests.json").write_text(json.dumps({"rows": rows, "meta": meta}, ensure_ascii=False, indent=1), encoding="utf-8", newline="\n")
print(json.dumps(rows, ensure_ascii=False, indent=1))
