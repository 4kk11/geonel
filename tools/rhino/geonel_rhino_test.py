#! python3
# geonel_rhino_test.py — tools/rhino/geonel_rhino.py の中身の関数を、対話なしで確かめる。Rhino 8 の中で走る:
#   RhinoCode.exe -r rhinocode_remotepipe_<PID> script <このファイルの絶対パス>
# 結果は <リポジトリ>/build/geonel_rhino_test.json（1 件ごとに書き足す。最後に "done": true）。
# 開いている文書には触らない（形は RhinoCommon で作り、レイヤの確かめは見えない文書でする）。
#
# 確かめること:
#   - Rhino の中で作った形: 箱と円柱の穴、箱と球（面を貫く・中に入る）、面一の箱 2 つ、離れた 2 つ、核が断る形（辺だけで接する箱）
#     × 和・積・差。核の結果、Rhino 自身の結果、体積の一致。
#   - 単位: 同じ形を mm・m・cm・inch のモデルとして。結果の体積がモデルの単位で合うこと（mm と m の取り違えは 1e9 倍の差になる）。
#   - 実部品: ../corpus-data の STEP を Rhino で読み、箱が重なる 2 立体を選んで（Rhino が書き直した STEP を核が読む）。
#   - レイヤに置く関数（geonel::result / geonel::rhino）と、一時フォルダが残らないこと、元の Brep が変わらないこと。
import importlib.util
import json
import os
import tempfile
import time

import Rhino
from System.Collections.Generic import List
import System

G = Rhino.Geometry
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(REPO, "build", "geonel_rhino_test.json")
CORPUS = os.path.abspath(os.path.join(REPO, "..", "corpus-data", "abc", "files"))

spec = importlib.util.spec_from_file_location("geonel_rhino", os.path.join(HERE, "geonel_rhino.py"))
ek = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ek)

out = {"rhino": str(Rhino.RhinoApp.Version), "exe": ek.find_exe(), "name_of_this_run": __name__, "cases": [], "checks": [], "done": False}


def save():
    tmp = OUT + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    os.replace(tmp, OUT)


def check(name, ok, detail=""):
    out["checks"].append({"name": name, "ok": bool(ok), "detail": detail})


def box(x0, y0, z0, x1, y1, z1):
    return G.Box(G.Plane.WorldXY, G.Interval(x0, x1), G.Interval(y0, y1), G.Interval(z0, z1)).ToBrep()


def cyl_z(cx, cy, r, z0, z1):
    return G.Cylinder(G.Circle(G.Plane(G.Point3d(cx, cy, z0), G.Vector3d.ZAxis), r), z1 - z0).ToBrep(True, True)


def ball(x, y, z, r):
    return G.Sphere(G.Point3d(x, y, z), r).ToBrep()


def temp_dirs():
    root = tempfile.gettempdir()
    return sorted(d for d in os.listdir(root) if d.startswith("geonel_"))


def run_case(group, name, a, b, unit, tol, ops=ek.OPS, timeout=120.0):
    for op in ops:
        c = {"group": group, "name": name, "op": op, "unit": str(unit), "tol": tol}
        t0 = time.time()
        try:
            fa, fb = a.Faces.Count, b.Faces.Count
            va, vb = ek.volume_of([a]), ek.volume_of([b])
            r = ek.geonel_boolean(a, b, op, unit, tol, timeout=timeout)
            rh = r.get("rhino") or {}
            c.update({"status": r["status"], "kind": r["kind"], "sub": r["sub"], "why": r["why"][:300], "message": r["message"], "compare": ek.compare_line(r),
                      "kernel_volume": r["kernel_volume"], "imported_volume": r["imported_volume"], "import_ok": r["import_ok"], "import_unit": r.get("import_unit"), "import_scale": r.get("import_scale"),
                      "result_breps": len(r["breps"]), "voids": r.get("voids"), "within_tolerance": r.get("within_tolerance"), "line": ek.compare_line(r), "rhino_returned": rh.get("returned"), "rhino_volume": rh.get("volume"), "rhino_note": rh.get("note"),
                      "agree": r["agree"], "rel": r["rel"], "seconds": r["seconds"], "exit": r.get("exit"), "volume_a": va, "volume_b": vb,
                      "kernel_seconds": (r["kernel"] or {}).get("seconds"), "kernel_a": (r["kernel"] or {}).get("a"), "kernel_b": (r["kernel"] or {}).get("b")})
            # 入力の Brep は変わっていない
            c["inputs_unchanged"] = bool(a.Faces.Count == fa and b.Faces.Count == fb and abs(ek.volume_of([a]) - va) <= 1e-12 * abs(va) and abs(ek.volume_of([b]) - vb) <= 1e-12 * abs(vb))
            if group != "parts" and r["status"] in ("unreadable", "error"):  # 作った形で読めないのは想定外: ファイルを残して見る
                r2 = ek.geonel_boolean(a, b, op, unit, tol, timeout=timeout, keep=True, with_rhino=False)
                c["again_status"] = r2["status"]
                if r2.get("tempdir"):
                    dst = os.path.join(REPO, "build", "dbg", "case_%d" % len(out["cases"])); os.makedirs(dst, exist_ok=True)
                    for n in os.listdir(r2["tempdir"]):
                        with open(os.path.join(r2["tempdir"], n), "rb") as f1, open(os.path.join(dst, n), "wb") as f2:
                            f2.write(f1.read())
                    ek._remove_tempdir(r2["tempdir"]); c["kept"] = dst
        except Exception as ex:
            c["exception"] = str(ex)[:500]
        c["wall"] = round(time.time() - t0, 2)
        out["cases"].append(c); save()


try:
    before = temp_dirs()
    import math
    U = Rhino.UnitSystem
    # ---- Rhino の中で作った形（mm のモデル、許容差 0.001）
    A = box(0, 0, 0, 10, 10, 10)
    run_case("made", "box, cylinder hole", A, cyl_z(4.5, 5.5, 2, -1, 11), U.Millimeters, 0.001)
    run_case("made", "box, ball through a face", A, ball(9, 4.5, 5.5, 3), U.Millimeters, 0.001)
    run_case("made", "box, ball inside", A, ball(4.5, 5.5, 5.25, 3), U.Millimeters, 0.001)
    run_case("made", "box, box", A, box(5, 2, -1, 15, 8, 4), U.Millimeters, 0.001)
    run_case("made", "flush boxes", A, box(10, 0, 0, 20, 10, 10), U.Millimeters, 0.001)
    run_case("made", "boxes apart", A, box(50, 50, 50, 51, 51, 51), U.Millimeters, 0.001)
    run_case("made", "boxes along an edge (the kernel refuses the union)", box(0, 0, 0, 1, 1, 1), box(1, 1, 0, 2, 2, 1), U.Millimeters, 0.001)
    run_case("made", "box, cylinder flush with the top (hole of the same height)", A, cyl_z(4.5, 5.5, 2, 0, 10), U.Millimeters, 0.001)
    # ---- 単位: 同じ 10 mm の箱と穴を、m・cm・inch のモデルの数値で
    for unit, s, tol in ((U.Meters, 0.001, 1e-6), (U.Centimeters, 0.1, 1e-4), (U.Inches, 1 / 25.4, 1e-4)):
        run_case("units", "box, cylinder hole", box(0, 0, 0, 10 * s, 10 * s, 10 * s), cyl_z(4.5 * s, 5.5 * s, 2 * s, -1 * s, 11 * s), unit, tol)
        run_case("units", "box, ball through a face", box(0, 0, 0, 10 * s, 10 * s, 10 * s), ball(9 * s, 4.5 * s, 5.5 * s, 3 * s), unit, tol)
        run_case("units", "box, ball inside", box(0, 0, 0, 10 * s, 10 * s, 10 * s), ball(4.5 * s, 5.5 * s, 5.25 * s, 3 * s), unit, tol, ops=("difference",))
    # 単位の取り違えが無いこと: m のモデルの差の体積は、mm のモデルの 1e-9 倍
    def vol(group, name, unit, op):
        for c in out["cases"]:
            if c["group"] == group and c["name"] == name and c["unit"] == str(unit) and c["op"] == op:
                return c.get("kernel_volume"), c.get("rhino_volume"), c.get("imported_volume")
        return None, None, None
    mm = vol("made", "box, cylinder hole", U.Millimeters, "difference"); m = vol("units", "box, cylinder hole", U.Meters, "difference"); inch = vol("units", "box, cylinder hole", U.Inches, "difference")
    import math
    want = 1000 - math.pi * 4 * 10
    check("mm: kernel volume by formula", mm[0] is not None and abs(mm[0] - want) < 1e-6 * want, str(mm))
    check("m: kernel volume = formula * 1e-9", m[0] is not None and abs(m[0] - want * 1e-9) < 1e-6 * want * 1e-9, str(m))
    check("m: imported volume = formula * 1e-9 (the result arrives in the model's unit)", m[2] is not None and abs(m[2] - want * 1e-9) < 1e-5 * want * 1e-9, str(m))
    check("m: Rhino's own volume = formula * 1e-9", m[1] is not None and abs(m[1] - want * 1e-9) < 1e-5 * want * 1e-9, str(m))
    mb = vol("units", "box, ball through a face", U.Meters, "difference"); wantb = 1000 - (4.0 / 3 * math.pi * 27 - math.pi * 4 * 7 / 3)
    check("m: box - ball, kernel volume = formula * 1e-9 (the ball is read with its own radius)", mb[0] is not None and abs(mb[0] - wantb * 1e-9) < 1e-7 * wantb * 1e-9, str(mb))
    check("inch: imported volume = formula / 25.4^3", inch[2] is not None and abs(inch[2] - want / 25.4 ** 3) < 1e-5 * want / 25.4 ** 3, str(inch))
    # ---- いくつもの立体、面での切断（geonel_many）: mm と m のモデルで、Rhino 自身の答えとも比べる
    for unit, k, tol in ((U.Millimeters, 1.0, 1e-3), (U.Meters, 1e-3, 1e-6)):
        B0 = box(0, 0, 0, 10 * k, 10 * k, 10 * k); T = [cyl_z(x * k, y * k, 1 * k, -1 * k, 11 * k) for x, y in ((2.5, 2.5), (7.5, 2.5), (5.5, 7.5))]
        row = [box(4 * i * k, 0, 0, (4 * i + 5) * k, 3 * k, 2 * k) for i in range(4)]; far = box(40 * k, 0, 0, 41 * k, 1 * k, 1 * k)
        def sheet(z, half=20): return G.PlaneSurface(G.Plane(G.Point3d(5 * k, 5 * k, z * k), G.Vector3d(.2, .1, 1)), G.Interval(-half * k, half * k), G.Interval(-half * k, half * k)).ToBrep()
        pts = List[G.Point3d]()
        for i in range(5):
            for j in range(5): pts.Add(G.Point3d((5 * i - 5) * k, (5 * j - 5) * k, (5 + math.sin(i) + .5 * math.cos(j)) * k))
        wave = G.NurbsSurface.CreateThroughPoints(pts, 5, 5, 3, 3, False, False).ToBrep(); hole = 1000 - 30 * math.pi; k3 = k ** 3
        cases = [("difference: 3 holes at once", [B0], T, "difference", 1, hole), ("union: 4 boxes in a row and one apart", row + [far], [], "union", 2, 17 * 3 * 2 + 1), ("intersection: a box and 3 cylinders", [B0], T, "intersection", 3, 30 * math.pi),
                 ("split: an open plane", [B0], [sheet(4)], "split", 2, 1000), ("split: two planes, two solids", [B0, far], [sheet(3), sheet(6)], "split", None, 1001), ("split: a free-form surface", [B0], [wave], "split", 2, 1000), ("split: a solid as the cutter", [B0], [T[0]], "split", 2, 1000),
                 ("front of an open plane", [B0], [sheet(4)], "front", 1, 600), ("back of an open plane", [B0], [sheet(4)], "back", 1, 400), ("split of 3 holes' block by a plane", None, [sheet(4)], "split", 2, hole)]
        for name, a_, b_, op, n, want in cases:
            if a_ is None: a_ = holed
            r = ek.geonel_many(a_, b_, op, unit, tol); rh = r.get("rhino") or {}
            if name.startswith("difference"): holed = r["breps"]
            out["cases"].append({"group": "many", "name": name, "op": op, "unit": str(unit), "status": r["status"], "message": r["message"], "why": r["why"], "parts": r["parts"], "rhino_parts": rh.get("parts"), "rhino_returned": rh.get("returned"), "agree": r["agree"], "rel": r["rel"], "import_ok": r["import_ok"], "line": ek.compare_line(r), "seconds": r["seconds"]})
            check("%s, %s" % (name, unit), r["status"] == "solved" and r["import_ok"] is True and (n is None or len(r["parts"]) == n) and abs(r["kernel_volume"] - want * k3) < 1e-6 * want * k3 and abs(r["imported_volume"] - want * k3) < 1e-5 * want * k3 and (r["agree"] is not False or r["within_tolerance"] is True), "%s | %s | %s" % (r["message"], ek.compare_line(r), r["parts"]))
        r = ek.geonel_many([B0], [sheet(4, 2)], "split", unit, tol); check("a surface that ends inside the solid is refused, %s" % unit, r["status"] == "refused" and r["sub"] == "open" and not r["breps"], r["message"])
        r = ek.geonel_many([B0], [sheet(4)], "difference", unit, tol); check("an open surface only cuts, %s" % unit, r["status"] == "error" and not r["breps"], r["message"])
    # ---- 使い方の誤り: 閉じていない Brep、演算の名前、geonel が無い
    openb = G.PlaneSurface(G.Plane.WorldXY, G.Interval(0, 1), G.Interval(0, 1)).ToBrep()
    r = ek.geonel_boolean(openb, A, "union", U.Millimeters, 0.001); check("an open Brep is not taken", r["status"] == "error" and not r["breps"], r["message"])
    r = ek.geonel_boolean(A, A.DuplicateBrep(), "minus", U.Millimeters, 0.001); check("an unknown operation is not taken", r["status"] == "error", r["message"])
    r = ek.geonel_boolean(A, A.DuplicateBrep(), "union", U.Millimeters, 0.001, exe=os.path.join(HERE, "no_such.exe")); check("no geonel.exe: said", r["status"] == "error" and "geonel.exe" in r["message"], r["message"])
    r = ek.geonel_boolean(A, A.DuplicateBrep(), "union", ek.NO_UNIT[0], 0.001); check("a model without a unit is not taken", r["status"] == "error", r["message"])
    # ---- 時間の上限（0.001 秒）: 時間切れと言い、何も返さない
    r = ek.geonel_boolean(A, ball(9, 4.5, 5.5, 3), "difference", U.Millimeters, 0.001, timeout=0.001, with_rhino=False)
    check("timeout: said, nothing returned", r["status"] == "timeout" and not r["breps"] and r.get("exit") == 3, "%s exit %s" % (r["message"], r.get("exit")))
    # ---- 一時フォルダ: 残さない。keep=True なら残し、場所を返す（確かめたあと、そのフォルダだけ消す）
    check("no temporary folder is left", temp_dirs() == before, "%s -> %s" % (before, temp_dirs()))
    r = ek.geonel_boolean(A, cyl_z(4.5, 5.5, 2, -1, 11), "difference", U.Millimeters, 0.001, keep=True, with_rhino=False)
    kept = r.get("tempdir") or ""
    check("keep: the folder is there, with a.step, b.step and result.step", bool(kept) and all(os.path.isfile(os.path.join(kept, n)) for n in ("a.step", "b.step", "result.step")), kept)
    if kept:
        out["kept_listing"] = sorted(os.listdir(kept))
        with open(os.path.join(kept, "a.step"), encoding="utf-8", errors="replace") as f:
            head = f.read(4000)
        out["a_step_units_line"] = [l.strip()[:200] for l in head.splitlines() if "SI_UNIT" in l or "LENGTH_UNIT" in l][:6]
        ek._remove_tempdir(kept)
    check("keep: removed afterwards", temp_dirs() == before, str(temp_dirs()))
    # ---- レイヤに置く（見えない文書で）
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        r = ek.geonel_boolean(A, cyl_z(4.5, 5.5, 2, -1, 11), "difference", U.Millimeters, 0.001)
        n0 = doc.Objects.Count
        ids = ek.add_breps(doc, r["breps"], ek.LAYER_RESULT, System.Drawing.Color.Blue, "geonel difference")
        ids2 = ek.add_breps(doc, r["rhino"]["breps"], ek.LAYER_RHINO, System.Drawing.Color.Orange, "rhino difference")
        i1 = doc.Layers.FindByFullPath("geonel::result", -1); i2 = doc.Layers.FindByFullPath("geonel::rhino", -1); ip = doc.Layers.FindByFullPath("geonel", -1)
        check("layers geonel, geonel::result, geonel::rhino are made", i1 >= 0 and i2 >= 0 and ip >= 0 and i1 != i2, "%d %d %d" % (ip, i1, i2))
        o = doc.Objects.FindId(ids[0]) if ids else None
        check("the result is a new object on geonel::result", o is not None and o.Attributes.LayerIndex == i1 and doc.Objects.Count == n0 + len(ids) + len(ids2), "")
        ek.add_breps(doc, r["breps"], ek.LAYER_RESULT, System.Drawing.Color.Blue, "again")
        check("the layers are not made twice", doc.Layers.FindByFullPath("geonel::result", -1) == i1 and sum(1 for l in doc.Layers if not l.IsDeleted and l.FullPath == "geonel::result") == 1, "")
    finally:
        doc.Dispose()
    save()
    # ---- 実部品: Rhino が読んだ立体を、Rhino が STEP に書き直し、核が読む
    parts = [("00000051", 4), ("00000303", 3), ("00000442", 2), ("00000028", 2), ("00000016", 2)]
    for num, most in parts:
        folder = os.path.join(CORPUS, num)
        files = sorted(f for f in os.listdir(folder) if f.lower().endswith(".step")) if os.path.isdir(folder) else []
        if not files:
            out["cases"].append({"group": "parts", "name": num, "exception": "no file"}); continue
        d = Rhino.RhinoDoc.CreateHeadless(None)
        try:
            ok = d.Import(os.path.join(folder, files[0]))
            unit = d.ModelUnitSystem; tol = d.ModelAbsoluteTolerance
            breps = [b for b in (ek.as_brep(o.Geometry) for o in d.Objects) if b is not None and b.IsSolid and b.IsValid]
        finally:
            d.Dispose()
        out.setdefault("parts", []).append({"file": files[0], "import_ok": bool(ok), "unit": str(unit), "tol": tol, "solids": len(breps)})
        pairs = []
        for i in range(len(breps)):
            for j in range(i + 1, len(breps)):
                bi = breps[i].GetBoundingBox(True); bj = breps[j].GetBoundingBox(True)
                inter = G.BoundingBox.Intersection(bi, bj)
                if inter.IsValid and inter.Volume > 1e-3 * min(bi.Volume, bj.Volume):
                    pairs.append((inter.Volume, i, j))
        pairs.sort(reverse=True)
        for _, i, j in pairs[:most]:
            run_case("parts", "%s solids %d, %d (Rhino's order; %d and %d faces)" % (files[0], i, j, breps[i].Faces.Count, breps[j].Faces.Count), breps[i], breps[j], unit, tol, timeout=150.0)
    check("no temporary folder is left at the end", temp_dirs() == before, "%s -> %s" % (before, temp_dirs()))
except Exception as ex:
    import traceback
    out["exception"] = traceback.format_exc()[-3000:]
out["done"] = True
save()
print("geonel_rhino_test: done, %d cases, %d checks" % (len(out["cases"]), len(out["checks"])))
