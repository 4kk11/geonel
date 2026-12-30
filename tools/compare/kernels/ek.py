"""geonel, the fast engine. `ek`: this tree. `ek@<git ref>`: an older version, its headers taken out of git, the same worker."""
import io, os, re, shutil, subprocess, tarfile
from .base import PipeKernel
from .. import paths


def old_names(text):
    """the text of geonel_worker.cpp with the names the fast engine had before 2026-12-30"""
    text = re.sub(r'"geonel/(\w+)\.hpp"', lambda m: '"fast/fb.hpp"' if m[1] == "core" else '"fast/fb_%s.hpp"' % m[1], text)
    text = re.sub(r"\bnamespace geonel\b", "namespace fb", text); text = re.sub(r"\bgeonel::", "fb::", text)
    text = re.sub(r"\b(Error|Inside)\b", r"Fast\1", text)
    text = re.sub(r"(?<![.\w>])(volume|boolean|split|answer|manyAnswer|splitAnswer)(?=\()", lambda m: "fast" + m[1][0].upper() + m[1][1:], text)
    return re.sub(r"(?<![.\w>])(readStep|readSheets|writeStep)(?=\()", r"\1Fast", text)


class Ek(PipeKernel):
    family = "ek"
    settings = {"tolerance": "大きさに合わせて自動（許容差 0 = 既定）", "options": "merge=1（同じ平面の面をまとめる。geonel の既定）", "checked": "geonel と同じ入口（entry.hpp）の「演算 + 検査」: 体積、対になる演算との体積の和、STEP の読み直し。閉じているかの検査は演算の中に含まれる。書く間に別のスレッドで進む検査は見えない（v53 までは実行係が検査を組み立て、対の演算を最初から解き直していた）", "threads": "8 まで（GEONEL_THREADS で変わる。52 回目の版は体積の計算と書き出しだけ、51 回目までは 1）", "note": "速いエンジンだけ。断ったときに geonel が回す厳密なエンジンは含めない"}

    def __init__(self, ref=None):
        super().__init__(); self.ref = ref; self.sha = None
        if ref is not None and not re.fullmatch(r"[0-9A-Za-z][0-9A-Za-z._/-]{0,99}", ref): raise ValueError("ek@<git ref>: not a name of a version: " + ref)
        self.id = "ek@" + ref if ref else "ek"; self.label = "geonel" + (" (%s)" % ref if ref else "")

    def _git(self, *a): return subprocess.run(["git", "-C", paths.ROOT, *a], capture_output=True, check=True).stdout

    def _resolve(self):
        if self.sha is None:
            self.sha = self._git("rev-parse", "--verify", "--end-of-options", (self.ref or "HEAD") + "^{commit}").decode().strip()
            self.sha = self._git("log", "-1", "--format=%H", self.sha, "--", "include/geonel", "include/ek").decode().strip() or self.sha  # (the commit that last changed the kernel: a change of a document is no new version)
        return self.sha

    def probe(self):
        if not shutil.which(paths.CXX) and not (self.ref is None and os.path.exists(self._exe())): return False, "C++ コンパイラ（%s）が PATH に無い" % paths.CXX
        try: self._resolve()
        except (OSError, subprocess.CalledProcessError): return False, "git の版 %s が無い" % self.ref
        return True, ""

    def _exe(self): return paths.exe("geonel_worker" + ("_" + self.sha[:12] if self.ref else ""))

    def build(self):
        inc = os.path.join(paths.ROOT, "include"); src = os.path.join(paths.HERE, "geonel_worker.cpp")
        if self.ref:
            base = os.path.join(paths.WORK, "src", self.sha[:12]); inc = os.path.join(base, "include")
            if not os.path.isdir(inc):
                with tarfile.open(fileobj=io.BytesIO(self._git("archive", "--format=tar", self.sha, "include"))) as t: t.extractall(base, filter="data")
            if os.path.isdir(os.path.join(inc, "ek")):  # a version from before 2026-12-30 (include/ek, namespace fb): the same worker under the names of then
                inc = os.path.join(inc, "ek"); out = os.path.join(base, "geonel_worker_old.cpp"); text = old_names(open(src, encoding="utf-8").read())
                if not os.path.exists(out) or open(out, encoding="utf-8").read() != text:
                    with open(out, "w", encoding="utf-8") as f: f.write(text)
                src = out
        paths.compile(src, self._exe(), inc)

    def command(self): return [self._exe()]

    def start(self):
        if self.p is None:
            self._resolve(); self.build(); super().start()
            dirty = "" if self.ref or not self._git("status", "--porcelain", "--", "include/geonel").strip() else "（include/geonel に未コミットの変更あり）"
            self.hello["version"] = "geonel " + self.sha[:10] + dirty
        return self.hello

    def encode(self, q):
        if q["cmd"] == "hello": return "hello"
        n = lambda l: [str(len(l)), *l]
        f = ["run", q["id"], str(q["reps"]), str(q["slow"]), q["kind"], q["op"], q["out"]] if q["cmd"] == "run" else ["classify", q["id"], str(q["budget"]), q["kind"], q["op"], q["points"]]
        f += n(q["a"]) + n(q["b"])
        if any("\t" in x or "\n" in x for x in f): raise ValueError("a tab or a new line in a name")
        return "\t".join(f)
