"""Open CASCADE (OCCT) through cadquery-ocp, in a Python environment of its own (docs/COMPARE.md says how it is made)."""
import os
from .base import PipeKernel
from .. import paths


class Occt(PipeKernel):
    id = "occt"; label = "OCCT"; family = "occt"
    settings = {"tolerance": "既定（fuzzy 0。形の持つ許容差）", "options": "SetRunParallel(false)、結果の面はまとめない（SimplifyResult なし）", "checked": "BRepCheck_Analyzer と体積（相対 1e-6）", "threads": "1", "note": "Python から呼ぶ。1 回の呼び出しの上乗せは数マイクロ秒の見込み（測っていない）"}

    def python(self): return os.path.join(paths.HOME, "occt-venv", "Scripts" if os.name == "nt" else "bin", "python.exe" if os.name == "nt" else "python")
    def probe(self): return (True, "") if os.path.exists(self.python()) else (False, "OCCT の仮想環境が無い（python tools/compare/compare.py setup-occt）")
    def command(self): return [self.python(), "-I", os.path.join(paths.HERE, "kernels", "occt_worker.py")]
