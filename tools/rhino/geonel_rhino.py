#! python3
# geonel_rhino.py — geonel のブール演算を Rhino 8 から試す（使い方は docs/USAGE.md）。
#
# Rhino 8 の Python 3 スクリプト。ScriptEditor で開いて実行するか、コマンド RunPythonScript でこのファイルを選ぶ。
#   1. A（元の立体。閉じたポリサーフェス、いくつでも）を選び、Enter。
#   2. B（相手。いくつでも。立体、または閉じていないサーフェス・ポリサーフェス）を選び、Enter。何も選ばず Enter なら A どうしの和。
#   3. 演算を選ぶ（Union = 和、Intersection = 積、Difference = 差 A − B、Split = B で切り分ける）。
#      B に閉じていない面があるときは切断だけ: Split = 全部の部分、Front = 面の法線の側だけ、Back = 反対側だけ。
#   4. スクリプトが A と B を一時フォルダに STEP で書き出し、geonel.exe を呼ぶ。
#      - 解けたら、結果をレイヤ「geonel::result」に置き、同じ演算を Rhino 自身でも行って体積を比べ、一致・食い違いを表示する。
#      - 断ったら、理由の分類を表示し、Rhino 自身の結果をレイヤ「geonel::rhino」に置くかを聞く。
#   元のオブジェクトは変えない・消さない。モデルの単位と許容差は読むだけで、変えない。
#
# geonel.exe の場所: 環境変数 GEONEL_EXE、無ければこのスクリプトの隣、無ければ <リポジトリ>/build/geonel.exe。
# 単位: モデルの単位のまま STEP に書く（数値はモデルの数値のまま、STEP に単位の名前が入る）。核は数値をそのまま使い、
#       結果の STEP は mm で書く（厳密なエンジンが解いたときはモデルの単位）。読み込むときに、モデルの単位に直す。
# 一時ファイル: 利用者の一時フォルダの下に、このスクリプトが作った「geonel_…」フォルダだけに置き、終わったら消す。
#       残すには環境変数 GEONEL_KEEP=1（フォルダの場所を表示する）。
# 時間の上限: 既定 120 秒（環境変数 GEONEL_TIMEOUT）。geonel.exe が自分で止まり、止まらなければこのスクリプトが止める。
#
# 対話の部分は main() だけ。中身は geonel_boolean()（Brep 2 つ → 結果の辞書）と geonel_many()（いくつでも、切断も）で、対話なしに呼べる
# （tools/rhino/geonel_rhino_test.py がそうして確かめる）。
import json
import os
import shutil
import subprocess
import tempfile
import time

import Rhino
import System
from System.Collections.Generic import List

G = Rhino.Geometry

OPS = ("union", "intersection", "difference")
OPS_JA = {"union": "和", "intersection": "積", "difference": "差 (A − B)", "split": "切断（全部の部分）", "front": "切断（法線の側だけ）", "back": "切断（法線の反対側だけ）"}
LAYER_RESULT = "geonel::result"
LAYER_RHINO = "geonel::rhino"
# 単位の無いモデル（Python から見た名前は版で違う: None_ / None）
NO_UNIT = [getattr(Rhino.UnitSystem, n) for n in ("None_", "None", "CustomUnits", "Unset") if hasattr(Rhino.UnitSystem, n)]
AGREE_REL = 1e-5  # 体積の相対差がこれ以下なら「一致」と表示する（Rhino の演算は許容差つきなので 0 にはならない）

# 断りの分類（include/geonel/exact/entry.hpp の表の kind）を、利用者向けの日本語に
KINDS_JA = {
    "input_unreadable": "入力の立体を核が読めません",
    "near_contact": "ほぼ接する・ほぼ同じ点を通る配置で、厳密に決められません",
    "unsupported_config": "まだ解けない配置です（面一の曲面・接する辺 など）",
    "not_a_solid": "結果が立体になりません（辺だけで接する部分ができる）",
    "budget": "交点の探索が予算切れになりました",
    "timeout": "時間の上限に達しました",
    "output_refused": "結果を STEP に書けません",
    "internal": "核の内部の検査が通りませんでした（結果は出していません）",
    "other": "断りました（分類の表に無い理由）",
}
SUBS_JA = {
    "freeform": "自由曲面の面", "tangent": "接する辺", "tangent_freeform": "自由曲面の接する辺", "accuracy": "ファイルの数値が曲面に合わない",
    "unsupported": "未対応の形", "budget": "探索の予算切れ", "near": "ほぼ接する", "no_solid": "立体が無い", "file": "ファイルが読めない",
    "units": "2 つのファイルの単位が違う", "mixed": "2 つを同じ表現の立体として読めない", "flush": "面一", "open": "切る面が立体の内側で終わっている（端が立体の外まで届いていない）", "patch_border": "曲面の継ぎ目の上", "check": "検査", "other": "その他",
}


def find_exe():
    """geonel.exe の絶対パス。見つからなければ None。"""
    cands = []
    env = os.environ.get("GEONEL_EXE")
    if env:
        cands.append(env)
    here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
    cands.append(os.path.join(here, "geonel.exe"))
    cands.append(os.path.join(here, "..", "..", "build", "geonel.exe"))
    for c in cands:
        c = os.path.abspath(c)
        if os.path.isfile(c):
            return c
    return None


def as_brep(geom):
    """Brep / 押し出し → Brep の写し。それ以外は None。"""
    if isinstance(geom, G.Brep):
        return geom.DuplicateBrep()
    if isinstance(geom, G.Extrusion):
        return geom.ToBrep(True)
    if isinstance(geom, G.Surface):
        return geom.ToBrep()
    return None


def volume_of(breps):
    """閉じた Brep の体積の和。閉じていないものがあれば None。"""
    v = 0.0
    for b in breps:
        if not b.IsSolid:
            return None
        # （大きさを 100 前後に直してから量る: Rhino の体積の計算は小さい立体で粗くなる。m のモデルの半径 3 mm の球で
        #   相対 2e-5 違った（2026-12-22 の実測）。量るのは写しで、元の立体は変えない）
        d = b.GetBoundingBox(True).Diagonal.Length
        k = 100.0 / d if d > 0 else 1.0
        c = b.DuplicateBrep()
        c.Transform(G.Transform.Scale(G.Point3d.Origin, k))
        vm = G.VolumeMassProperties.Compute(c, True, False, False, False, 1e-10, 1e-10)
        if vm is None:
            return None
        v += abs(vm.Volume) / (k * k * k)
    return v


def area_of(breps):
    a = 0.0
    for b in breps:
        am = G.AreaMassProperties.Compute(b)
        if am is not None:
            a += am.Area
    return a


def _point_of(b):
    if b.Vertices.Count:
        return b.Vertices[0].Location
    f = b.Faces[0]
    return f.PointAt(f.Domain(0).Mid, f.Domain(1).Mid)


def _inside(p, b, tol):
    return bool(b.IsSolid and b.IsPointInside(p, tol, True))


def shells_volume(breps, tol):
    """殻のリストの体積と、空洞の印のリスト。ほかの殻の中にある殻は、入れ子の深さが奇数なら空洞として引く。

    Rhino は空洞つきの立体を 1 つの Brep として持てない: STEP の BREP_WITH_VOIDS は、外側と空洞の殻が別々の閉じた Brep で来る。
    閉じていない殻があれば (None, 印)。"""
    flags = []
    total = 0.0
    for i, b in enumerate(breps):
        depth = 0
        bi = b.GetBoundingBox(True)
        p = _point_of(b)
        for j, c in enumerate(breps):
            if j != i and c.GetBoundingBox(True).Contains(bi) and _inside(p, c, tol):
                depth += 1
        flags.append(depth % 2 == 1)
        v = volume_of([b])
        if v is None:
            return None, flags
        total += -abs(v) if depth % 2 == 1 else abs(v)
    return total, flags


def export_step(breps, path, unit, tol):
    """Brep を、単位 unit の見えない文書に入れて STEP に書く。開いている文書には触らない。"""
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        doc.ModelUnitSystem = unit
        doc.ModelAbsoluteTolerance = tol
        for b in breps:
            doc.Objects.AddBrep(b)
        return bool(doc.Export(path))
    finally:
        doc.Dispose()


def import_step(path, unit, groups=None):
    """groups（リスト）を渡すと、立体ごとの Brep の番号のリストを足す（空洞のある立体は、外側と空洞の殻で 1 組）。
    STEP を見えない文書に読み、Brep のリストを単位 unit で返す。(breps, 読んだ文書の単位の名前, 掛けた倍率)"""
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    breps = []
    try:
        doc.ModelUnitSystem = unit
        if not doc.Import(path):
            return None, "", 1.0
        got = doc.ModelUnitSystem
        scale = Rhino.RhinoMath.UnitScale(got, unit)
        for o in doc.Objects:
            g = o.Geometry
            if isinstance(g, G.InstanceReferenceGeometry):  # 空洞のある立体（BREP_WITH_VOIDS）はブロックで来る: 殻ごとに Brep
                idef = doc.InstanceDefinitions.FindId(g.ParentIdefId)
                first = len(breps)
                for so in (idef.GetObjects() if idef is not None else []):
                    sb = as_brep(so.Geometry)
                    if sb is not None:
                        sb.Transform(g.Xform)
                        breps.append(sb)
                if groups is not None:
                    groups.append(list(range(first, len(breps))))
                continue
            b = as_brep(g)
            if b is not None:
                breps.append(b)
                if groups is not None:
                    groups.append([len(breps) - 1])
        if abs(scale - 1.0) > 1e-12:
            xf = G.Transform.Scale(G.Point3d.Origin, scale)
            for b in breps:
                b.Transform(xf)
        return breps, str(got), scale
    finally:
        doc.Dispose()


def _blist(bs):
    l = List[G.Brep]()
    for b in bs:
        l.Add(b)
    return l


def rhino_boolean(op, a, b, tol):
    """Rhino 自身の演算。(Brep のリスト または None = 失敗, 秒)。空のリスト = Rhino は何も返さなかった。"""
    t0 = time.time()
    try:
        if op == "union":
            res = G.Brep.CreateBooleanUnion(_blist([a, b]), tol)
        elif op == "intersection":
            res = G.Brep.CreateBooleanIntersection(_blist([a]), _blist([b]), tol)
        else:
            res = G.Brep.CreateBooleanDifference(_blist([a]), _blist([b]), tol)
    except Exception:
        return None, time.time() - t0
    return (None if res is None else list(res)), time.time() - t0


def run_kernel(exe, a_path, b_path, op, out_path, timeout):
    """geonel.exe を引数のリストで呼ぶ（シェルを通さない）。(終了コード または None = 止めた, JSON の辞書 または None, 秒)"""
    return run_args(exe, [a_path, b_path, op, out_path], timeout)


def run_args(exe, args, timeout):
    """geonel.exe を引数のリストで呼ぶ（シェルを通さない）。返すものは run_kernel と同じ。"""
    args = [exe] + args + ["--json", "--timeout", "%g" % timeout]
    t0 = time.time()
    try:
        p = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=timeout + 15, shell=False,
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    except subprocess.TimeoutExpired:
        return None, None, time.time() - t0  # （subprocess.run は上限でプロセスを止めてから例外を出す）
    js = None
    for line in reversed(p.stdout.decode("utf-8", "replace").splitlines()):
        line = line.strip()
        if line.startswith("{"):
            try:
                js = json.loads(line)
            except ValueError:
                js = None
            break
    return p.returncode, js, time.time() - t0


def _make_tempdir():
    return tempfile.mkdtemp(prefix="geonel_")


def _remove_tempdir(d):
    # このスクリプトが作ったフォルダ（一時フォルダの直下の geonel_…）だけを消す
    root = os.path.realpath(tempfile.gettempdir())
    real = os.path.realpath(d)
    if os.path.dirname(real) == root and os.path.basename(real).startswith("geonel_") and os.path.isdir(real):
        shutil.rmtree(real, ignore_errors=True)


def geonel_boolean(brep_a, brep_b, op, unit, tol, exe=None, timeout=120.0, keep=False, with_rhino=True):
    """核の演算と Rhino の演算。対話なし。入力の Brep は変えない。

    unit: Rhino.UnitSystem（モデルの単位）。tol: Rhino 自身の演算に使う許容差（モデルの絶対許容差）。
    返す辞書:
      status   "solved" / "empty" / "refused" / "unreadable" / "timeout" / "error"
      kind, sub, why          断り・読めない・時間切れのときの分類（entry.hpp）と理由の原文
      message                 日本語の 1 行
      kernel                  geonel の JSON（そのまま）
      breps                   解けたとき: 結果の Brep（モデルの単位）。それ以外は []
      kernel_volume           核が言う結果の体積。imported_volume: 結果の STEP を Rhino が読んだ体積
      import_ok               結果の STEP を Rhino が「閉じた正しい立体」として読んだか
      voids, void_flags       結果の殻のうち空洞の数と、breps と同じ並びの印（Rhino では空洞は別の閉じた Brep になる）
      rhino                   {"breps": [...], "returned": 個数 または None（失敗）, "volume": 体積, "seconds": 秒, "note": 注記}
      agree                   True = 一致 / False = 食い違い / None = 比べられない。rel: 体積の相対差
      within_tolerance        agree が False でも、差が「モデルの絶対許容差 × Rhino の結果の表面積」以下なら True
      seconds                 {"export", "kernel", "import", "rhino"}
      tempdir                 keep=True のとき、残したフォルダ
    """
    r = {"status": "error", "kind": "", "sub": "", "why": "", "message": "", "kernel": None, "breps": [], "kernel_volume": None, "imported_volume": None,
         "import_ok": None, "rhino": None, "agree": None, "within_tolerance": None, "rel": None, "seconds": {}, "op": op, "unit": str(unit)}
    if op not in OPS:
        r["message"] = "演算は union / intersection / difference のどれかです"; return r
    if not (isinstance(brep_a, G.Brep) and isinstance(brep_b, G.Brep) and brep_a.IsSolid and brep_b.IsSolid):
        r["message"] = "閉じた立体（閉じたポリサーフェス）を 2 つ渡してください"; return r
    if any(unit == u for u in NO_UNIT):
        r["message"] = "モデルの単位が決まっていません（単位なし・カスタム単位は扱いません）"; return r
    exe = exe or find_exe()
    if not exe or not os.path.isfile(exe):
        r["message"] = "geonel.exe が見つかりません（環境変数 GEONEL_EXE か、このスクリプトの隣に置いてください）"; return r
    tmp = _make_tempdir()
    try:
        pa, pb, po = os.path.join(tmp, "a.step"), os.path.join(tmp, "b.step"), os.path.join(tmp, "result.step")
        t0 = time.time()
        if not (export_step([brep_a], pa, unit, tol) and export_step([brep_b], pb, unit, tol) and os.path.isfile(pa) and os.path.isfile(pb)):
            r["message"] = "STEP の書き出しに失敗しました"; return r
        r["seconds"]["export"] = round(time.time() - t0, 3)
        code, js, sec = run_kernel(exe, pa, pb, op, po, timeout)
        r["seconds"]["kernel"] = round(sec, 3); r["kernel"] = js; r["exit"] = code
        if code is None or code == 3:
            r["status"] = "timeout"; r["kind"] = "timeout"; r["message"] = "核: " + KINDS_JA["timeout"] + "（%g 秒）" % timeout
        elif js is None:
            r["status"] = "error"; r["message"] = "geonel の出力を読めませんでした（終了コード %s）" % code
        elif code == 0 and js.get("status") == "empty":
            r["status"] = "empty"; r["kernel_volume"] = 0.0; r["message"] = "核: 解けました。結果は空です（共通部分が無い・全部が引かれた）"
        elif code == 0 and js.get("status") == "solved" and js.get("written") and os.path.isfile(po):
            r["kernel_volume"] = js["result"]["volume"]
            t0 = time.time()
            breps, got_unit, scale = import_step(po, unit)
            r["seconds"]["import"] = round(time.time() - t0, 3); r["import_unit"] = got_unit; r["import_scale"] = scale
            if not breps:
                r["status"] = "error"; r["message"] = "核は解きましたが、結果の STEP を Rhino が読めませんでした"
            else:
                r["status"] = "solved"; r["breps"] = breps
                ok = all(b.IsValid and b.IsSolid for b in breps); r["import_ok"] = ok
                r["imported_volume"], r["void_flags"] = shells_volume(breps, tol) if ok else (None, [False] * len(breps))
                r["voids"] = sum(1 for f in r["void_flags"] if f)
                r["message"] = "核: 解けました（面 %d、体積 %.9g）" % (js["result"]["faces"], js["result"]["volume"])
                if r["voids"]:
                    r["message"] += "。結果には空洞が %d 個あります（Rhino は空洞つきの立体を 1 つにできないので、外側と空洞の殻が別のオブジェクトになります）" % r["voids"]
        else:
            st = js.get("status", "error")
            r["status"] = st if st in ("refused", "unreadable", "timeout") else "error"
            r["kind"] = js.get("kind", ""); r["sub"] = js.get("sub", ""); r["why"] = js.get("why", "")
            head = "核は断りました" if st == "refused" else "核は入力を読めませんでした" if st == "unreadable" else "核の誤り"
            r["message"] = "%s: %s%s" % (head, KINDS_JA.get(r["kind"], r["kind"] or "理由の分類なし"), "（%s）" % SUBS_JA.get(r["sub"], r["sub"]) if r["sub"] else "")
        if keep:
            r["tempdir"] = tmp
    finally:
        if not keep:
            _remove_tempdir(tmp)
    if with_rhino:
        res, sec = rhino_boolean(op, brep_a, brep_b, tol)
        r["seconds"]["rhino"] = round(sec, 3)
        rh = {"returned": None if res is None else len(res), "breps": res or [], "volume": None, "seconds": round(sec, 3), "note": ""}
        if res is not None:
            if len(res) == 0:
                # Rhino は面が交わらないとき何も返さない（離れている・一方が他方の中）。どちらかを点の内外で見分けて、
                # 期待する体積を出す。これは Rhino の演算の結果ではなく、Rhino の点の内外の判定からの期待値。
                va, vb = volume_of([brep_a]), volume_of([brep_b])
                if _inside(_point_of(brep_b), brep_a, tol):
                    rh["note"] = "Rhino は何も返しませんでした（面が交わらない）。B は A の中にあると見て、期待値と比べています"
                    rh["volume"] = va if op == "union" else (vb if op == "intersection" else va - vb)
                elif _inside(_point_of(brep_a), brep_b, tol):
                    rh["note"] = "Rhino は何も返しませんでした（面が交わらない）。A は B の中にあると見て、期待値と比べています"
                    rh["volume"] = vb if op == "union" else (va if op == "intersection" else 0.0)
                else:
                    rh["note"] = "Rhino は何も返しませんでした（面が交わらない）。2 つは離れていると見て、期待値と比べています"
                    rh["volume"] = (va + vb) if op == "union" else (0.0 if op == "intersection" else va)
            else:
                rh["volume"] = volume_of(res)
        r["rhino"] = rh
        kv = r["kernel_volume"]
        if r["status"] in ("solved", "empty") and rh["volume"] is not None and kv is not None:
            big = max(abs(kv), abs(rh["volume"]))
            if big == 0:
                r["rel"] = 0.0
            else:
                # 空どうしでなければ、体積の相対差。大きさの物差しは 2 つの立体の体積
                ref = max(big, 1e-12 * max(volume_of([brep_a]) or 0.0, volume_of([brep_b]) or 0.0))
                r["rel"] = abs(kv - rh["volume"]) / ref
            r["agree"] = r["rel"] <= AGREE_REL
            # 「一致」ではないが、Rhino の演算の許容差（モデルの絶対許容差 × Rhino の結果の表面積）で説明のつく差か
            r["within_tolerance"] = abs(kv - rh["volume"]) <= tol * area_of(rh["breps"])
            if r["status"] == "solved" and (r["import_ok"] is False or r["imported_volume"] is None or abs(r["imported_volume"] - kv) > AGREE_REL * abs(kv)):
                r["agree"] = False  # 結果の STEP を Rhino が同じ立体として読んでいない
    return r


def geonel_many(A, B, op, unit, tol, exe=None, timeout=120.0, with_rhino=True):
    """いくつもの立体の演算と、面での切断。対話なし。入力の Brep は変えない。

    op: "union"（A と B の全部の和）/ "intersection"（A のそれぞれの、B のどれかの中の部分）/ "difference"（A のそれぞれから B を全部引く）
        "split"（A のそれぞれを B で切り分けた全部の部分）/ "front"・"back"（そのうち B の法線の側・反対側だけ）。
    B に閉じていない面があるときは、切断（split / front / back）だけ。返す辞書は geonel_boolean と同じ名前（kernel_volume は全部の和）で、ほかに
      parts    核の言う、結果の立体ごとの体積（小さい順）。rhino["parts"]: Rhino 自身の結果の体積（小さい順）
    agree: 切断は部分ごとの体積で、ほかは体積の和で比べる。"""
    r = {"status": "error", "kind": "", "sub": "", "why": "", "message": "", "kernel": None, "breps": [], "kernel_volume": None, "imported_volume": None, "parts": [],
         "import_ok": None, "rhino": None, "agree": None, "within_tolerance": None, "rel": None, "seconds": {}, "op": op, "unit": str(unit)}
    A, B = list(A), list(B); cut = op in ("split", "front", "back")
    if op not in OPS and not cut:
        r["message"] = "演算は union / intersection / difference / split / front / back のどれかです"; return r
    if not A or not all(isinstance(b, G.Brep) and b.IsSolid for b in A):
        r["message"] = "A には閉じた立体（閉じたポリサーフェス）を渡してください"; return r
    if not all(isinstance(b, G.Brep) for b in B) or (not cut and not all(b.IsSolid for b in B)):
        r["message"] = "閉じていない面でできるのは切断（split / front / back）だけです"; return r
    if (op != "union" and not B) or len(A) + len(B) < 2:
        r["message"] = "相手（B）がありません"; return r
    if any(unit == u for u in NO_UNIT):
        r["message"] = "モデルの単位が決まっていません（単位なし・カスタム単位は扱いません）"; return r
    exe = exe or find_exe()
    if not exe or not os.path.isfile(exe):
        r["message"] = "geonel.exe が見つかりません（環境変数 GEONEL_EXE か、このスクリプトの隣に置いてください）"; return r
    tmp = _make_tempdir()
    try:
        pa, pb, po = os.path.join(tmp, "a.step"), os.path.join(tmp, "b.step"), os.path.join(tmp, "result.step")
        t0 = time.time()
        if not (export_step(A, pa, unit, tol) and os.path.isfile(pa) and (not B or (export_step(B, pb, unit, tol) and os.path.isfile(pb)))):
            r["message"] = "STEP の書き出しに失敗しました"; return r
        r["seconds"]["export"] = round(time.time() - t0, 3)
        if cut:
            args = ["split", po, pa, "--with", pb, "--keep", "all" if op == "split" else op]
        elif op == "union":
            args = ["many", "union", po, pa] + ([pb] if B else [])
        else:
            args = ["many", op, po, pa, "--with", pb]
        code, js, sec = run_args(exe, args, timeout)
        r["seconds"]["kernel"] = round(sec, 3); r["kernel"] = js; r["exit"] = code
        # 書き出した STEP から核が読んだ数が、選んだ数と同じか（違うまま演算した結果は返さない）
        read = (len(js.get("a") or []) + len(js.get("b") or [])) if js else None
        if code is None or code == 3:
            r["status"] = "timeout"; r["kind"] = "timeout"; r["message"] = "核: " + KINDS_JA["timeout"] + "（%g 秒）" % timeout
        elif js is None:
            r["message"] = "geonel の出力を読めませんでした（終了コード %s）" % code
        elif code == 0 and read != len(A) + len(B):
            r["message"] = "核が読んだ数（%s）が、選んだ数（%d）と違います。結果は使いません" % (read, len(A) + len(B))
        elif code == 0 and js.get("status") == "empty":
            r["status"] = "empty"; r["kernel_volume"] = 0.0; r["message"] = "核: 解けました。結果は空です"
        elif code == 0 and js.get("status") == "solved" and js.get("written") and os.path.isfile(po):
            r["kernel_volume"] = js["result"]["volume"]; r["parts"] = sorted(p["volume"] for p in js.get("parts") or [])
            t0 = time.time(); groups = []
            breps, got_unit, scale = import_step(po, unit, groups)
            r["seconds"]["import"] = round(time.time() - t0, 3); r["import_unit"] = got_unit; r["import_scale"] = scale
            if not breps:
                r["message"] = "核は解きましたが、結果の STEP を Rhino が読めませんでした"
            else:
                r["status"] = "solved"; r["breps"] = breps; r["import_ok"] = all(b.IsValid and b.IsSolid for b in breps) and len(groups) == len(r["parts"])
                flags = [False] * len(breps); total = 0.0
                for g in groups:
                    vs = [volume_of([breps[i]]) or 0.0 for i in g]; most = max(vs); total += 2 * most - sum(vs)
                    for i, v in zip(g, vs):
                        flags[i] = v < most
                r["void_flags"] = flags; r["voids"] = sum(flags); r["imported_volume"] = total if r["import_ok"] else None
                r["message"] = "核: 解けました（立体 %d 個、体積の和 %.9g）" % (len(r["parts"]), r["kernel_volume"])
                if r["voids"]:
                    r["message"] += "。結果には空洞が %d 個あります（外側と空洞の殻が別のオブジェクトになります）" % r["voids"]
        else:
            st = js.get("status", "error"); r["status"] = st if st in ("refused", "unreadable", "timeout") else "error"
            r["kind"] = js.get("kind", ""); r["sub"] = js.get("sub", ""); r["why"] = js.get("why", "")
            head = "核は断りました" if st == "refused" else "核は入力を読めませんでした" if st == "unreadable" else "核の誤り"
            r["message"] = "%s: %s" % (head, SUBS_JA["open"] if r["sub"] == "open" else KINDS_JA.get(r["kind"], r["kind"] or "理由の分類なし") + ("（%s）" % SUBS_JA.get(r["sub"], r["sub"]) if r["sub"] else ""))
    finally:
        _remove_tempdir(tmp)
    if with_rhino:
        t0 = time.time()
        try:
            res = G.Brep.CreateBooleanUnion(_blist(A + B), tol) if op == "union" else G.Brep.CreateBooleanIntersection(_blist(A), _blist(B), tol) if op == "intersection" else \
                G.Brep.CreateBooleanDifference(_blist(A), _blist(B), tol) if op == "difference" else \
                [x for b in A for x in (list(G.Brep.CreateBooleanSplit(_blist([b]), _blist(B), tol) or []) or [b])]  # （切れない立体は何も返らない: 元のまま 1 個と数える）
            res = None if res is None else list(res)
        except Exception:
            res = None
        sec = round(time.time() - t0, 3); r["seconds"]["rhino"] = sec
        vs = [volume_of([b]) for b in res or []]; closed = bool(vs) and None not in vs
        rh = {"returned": None if res is None else len(res), "breps": res or [], "volume": sum(vs) if closed else None, "parts": sorted(vs) if closed else [], "seconds": sec, "note": "" if res else "Rhino は何も返しませんでした（比べられません）"}
        r["rhino"] = rh
        if r["status"] == "solved" and closed:
            size = sum(volume_of([b]) for b in A)
            if op == "split":
                r["rel"] = max(abs(x - y) for x, y in zip(r["parts"], rh["parts"])) / size if len(r["parts"]) == len(vs) else 1.0
            elif cut:  # （Rhino の切断は表裏を言わない: 核の部分のそれぞれが、Rhino の部分の中にあるか）
                r["rel"] = max(min(abs(x - y) for y in rh["parts"]) for x in r["parts"]) / size
            else:
                r["rel"] = abs(r["kernel_volume"] - rh["volume"]) / max(abs(r["kernel_volume"]), abs(rh["volume"]))
            r["agree"] = r["rel"] <= AGREE_REL
            r["within_tolerance"] = r["rel"] * size <= tol * area_of(res)
            if r["import_ok"] is False or r["imported_volume"] is None or abs(r["imported_volume"] - r["kernel_volume"]) > AGREE_REL * abs(r["kernel_volume"]):
                r["agree"] = False
    return r


def compare_line(r):
    """核と Rhino の比べの 1 行（日本語）。"""
    rh = r.get("rhino")
    if rh is None:
        return ""
    if rh["returned"] is None:
        return "Rhino 自身の演算は結果を返しませんでした（失敗、または結果なし。比べられません）"
    if r["status"] not in ("solved", "empty"):
        return "Rhino 自身の結果: %d 個、体積 %s%s" % (rh["returned"], "%.9g" % rh["volume"] if rh["volume"] is not None else "不明", "  " + rh["note"] if rh["note"] else "")
    if r["agree"] is None and rh["note"] and not rh["breps"]:
        return rh["note"]
    if r["agree"] is None:
        return "Rhino 自身の結果と比べられません（Rhino の結果が閉じていない）"
    extra = ""
    if r["status"] == "solved" and r["import_ok"] is False:
        extra = "  ※ 核の結果の STEP を Rhino が閉じた立体として読んでいません"
    elif r["status"] == "solved" and r["imported_volume"] is not None and abs(r["imported_volume"] - r["kernel_volume"]) > AGREE_REL * abs(r["kernel_volume"]):
        extra = "  ※ 核の結果の STEP を Rhino が読んだ体積（%.9g）が、核の言う体積と違います" % r["imported_volume"]
    word = "一致" if r["agree"] else ("ほぼ一致（差は Rhino の許容差 × 表面積の範囲内）" if r.get("within_tolerance") and not extra else "食い違い")
    return "%s: 核 %.9g / Rhino %.9g（相対差 %.2e）%s%s" % (word, r["kernel_volume"], rh["volume"], r["rel"], "  " + rh["note"] if rh["note"] else "", extra)


def ensure_layer(doc, full_path, color):
    """レイヤ（「親::子」）の番号。無ければ作る。"""
    i = doc.Layers.FindByFullPath(full_path, -1)
    if i >= 0:
        return i
    parent_id = System.Guid.Empty
    idx = -1
    path = ""
    for name in full_path.split("::"):
        path = name if not path else path + "::" + name
        idx = doc.Layers.FindByFullPath(path, -1)
        if idx < 0:
            layer = Rhino.DocObjects.Layer()
            layer.Name = name
            layer.Color = color
            if parent_id != System.Guid.Empty:
                layer.ParentLayerId = parent_id
            idx = doc.Layers.Add(layer)
        parent_id = doc.Layers[idx].Id
    return idx


def add_breps(doc, breps, layer_path, color, name):
    """Brep をレイヤに足す（新しいオブジェクト）。足した ID のリスト。"""
    idx = ensure_layer(doc, layer_path, color)
    ids = []
    for b in breps:
        at = Rhino.DocObjects.ObjectAttributes()
        at.LayerIndex = idx
        at.Name = name
        ids.append(doc.Objects.AddBrep(b, at))
    return ids


def _pick(prompt, solids_only, none_ok, taken=()):
    """いくつでも選ぶ。(Brep のリスト, ID のリスト)、やめたら (None, None)。"""
    while True:
        go = Rhino.Input.Custom.GetObject()
        go.SetCommandPrompt(prompt)
        go.GeometryFilter = Rhino.DocObjects.ObjectType.Surface | Rhino.DocObjects.ObjectType.PolysrfFilter | Rhino.DocObjects.ObjectType.Extrusion
        go.SubObjectSelect = False
        go.EnablePreSelect(False, True)
        go.DeselectAllBeforePostSelect = False
        go.AcceptNothing(none_ok)
        got = go.GetMultiple(0 if none_ok else 1, 0)
        if got == Rhino.Input.GetResult.Nothing and none_ok:
            return [], []
        if got != Rhino.Input.GetResult.Object:
            return None, None
        pairs = [(as_brep(go.Object(i).Object().Geometry), go.Object(i).ObjectId) for i in range(go.ObjectCount)]
        pairs = [(b, i) for b, i in pairs if b is not None and i not in taken]
        if solids_only and not all(b.IsSolid for b, _ in pairs):
            print("閉じた立体ではないものが含まれています。閉じたポリサーフェスだけを選んでください。")
            continue
        if pairs or none_ok:
            return [b for b, _ in pairs], [i for _, i in pairs]
        print("使えるオブジェクトがありません（A と同じものは B に選べません）。")


# the names until 2026-12-30, for scripts written against them
ek_boolean = geonel_boolean
ek_many = geonel_many


def main():
    """対話の部分: A と B を選ぶ → 演算を選ぶ → 計算 → レイヤに置く。"""
    doc = Rhino.RhinoDoc.ActiveDoc
    exe = find_exe()
    if not exe:
        print("geonel.exe が見つかりません。環境変数 GEONEL_EXE に場所を入れるか、このスクリプトの隣に置いてください。")
        return
    A, ids = _pick("geonel: A（元の立体。いくつでも）を選択して Enter", True, False)
    if A is None:
        return
    B, _ = _pick("geonel: B（相手の立体、または切る面。いくつでも）を選択して Enter", False, len(A) > 1, ids)
    if B is None:
        return
    sheet = any(not b.IsSolid for b in B)
    if not B:
        op = "union"
    else:
        gt = Rhino.Input.Custom.GetOption()
        gt.SetCommandPrompt("geonel: 切断（Front は面の法線の側だけ）" if sheet else "geonel: 演算（Difference は A − B）")
        names = ("Split", "Front", "Back") if sheet else ("Union", "Intersection", "Difference", "Split")
        opt = {gt.AddOption(n): n.lower() for n in names}
        if gt.Get() != Rhino.Input.GetResult.Option:
            return
        op = opt.get(gt.Option().Index)
        if op is None:
            return
    try:
        timeout = float(os.environ.get("GEONEL_TIMEOUT", "120"))
    except ValueError:
        timeout = 120.0
    if not (0 < timeout <= 86400):
        timeout = 120.0
    keep = os.environ.get("GEONEL_KEEP", "") == "1"
    print("geonel: %s を計算しています（上限 %g 秒）…" % (OPS_JA[op], timeout))
    if len(A) == 1 and len(B) == 1 and op in OPS:
        r = geonel_boolean(A[0], B[0], op, doc.ModelUnitSystem, doc.ModelAbsoluteTolerance, exe=exe, timeout=timeout, keep=keep)
    else:
        r = geonel_many(A, B, op, doc.ModelUnitSystem, doc.ModelAbsoluteTolerance, exe=exe, timeout=timeout)
    print("geonel: " + r["message"])
    if r["why"]:
        print("  理由（原文）: " + r["why"])
    line = compare_line(r)
    if line:
        print("  " + line)
    if keep and r.get("tempdir"):
        print("  一時ファイルを残しました: " + r["tempdir"])
    rh = r.get("rhino") or {}
    sn = doc.BeginUndoRecord("geonel")
    try:
        if r["status"] == "solved":
            flags = r.get("void_flags") or [False] * len(r["breps"])
            ids = add_breps(doc, [b for b, f in zip(r["breps"], flags) if not f], LAYER_RESULT, System.Drawing.Color.FromArgb(0, 120, 215), "geonel " + op)
            ids += add_breps(doc, [b for b, f in zip(r["breps"], flags) if f], LAYER_RESULT, System.Drawing.Color.FromArgb(0, 120, 215), "geonel " + op + " (void)")
            print("  結果をレイヤ「%s」に置きました（%d 個）。元のオブジェクトはそのままです。" % (LAYER_RESULT, len(ids)))
            if r["agree"] is False and rh.get("breps"):
                add_breps(doc, rh["breps"], LAYER_RHINO, System.Drawing.Color.FromArgb(215, 90, 0), "rhino " + op)
                print("  「一致」と出なかったので、Rhino 自身の結果もレイヤ「%s」に置きました。見比べてください。" % LAYER_RHINO)
        elif r["status"] in ("refused", "unreadable", "timeout", "error") and rh.get("breps"):
            gs = Rhino.Input.Custom.GetOption()
            gs.SetCommandPrompt("geonel: Rhino 自身の結果をレイヤ「%s」に置きますか" % LAYER_RHINO)
            yes = gs.AddOption("Yes"); gs.AddOption("No")
            if gs.Get() == Rhino.Input.GetResult.Option and gs.Option().Index == yes:
                ids = add_breps(doc, rh["breps"], LAYER_RHINO, System.Drawing.Color.FromArgb(215, 90, 0), "rhino " + op)
                print("  Rhino 自身の結果をレイヤ「%s」に置きました（%d 個）。" % (LAYER_RHINO, len(ids)))
    finally:
        doc.EndUndoRecord(sn)
    doc.Views.Redraw()


if __name__ == "__main__":
    main()
