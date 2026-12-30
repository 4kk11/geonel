"""Rhino 8: a Rhino of our own, started without the user's (other Rhinos that run are left alone), asked through its script server."""
import json, os, re, shutil, subprocess, tempfile, time
from .base import Kernel, follow, full_speed, tail
from .. import paths


class Rhino(Kernel):
    id = "rhino"; label = "Rhino 8"; family = "rhino"
    settings = {"tolerance": "読み込んだ文書の絶対許容差（記録の tolerance_m）", "options": "RhinoCommon の CreateBoolean...。面はまとめない", "checked": "IsValid・IsSolid と体積（相対 1e-6）", "threads": "Rhino に任せる（指定できない）", "note": "面が交わらない 2 立体では何も返さず、失敗と区別が付かない。正しい答えが空か A のままの演算では「何も返さない」、ほかは「答えなし」と数える"}
    DIR = os.environ.get("RHINO_SYSTEM", r"C:\Program Files\Rhino 8\System")

    def __init__(self): self.p = None; self.folder = None; self.n = 0; self.hello = None

    def probe(self):
        if os.name != "nt": return False, "Windows でだけ使える"
        return (True, "") if all(os.path.exists(os.path.join(self.DIR, x)) for x in ("Rhino.exe", "RhinoCode.exe")) else (False, "Rhino 8 が無い")

    def _code(self, *a, limit=60): return subprocess.run([os.path.join(self.DIR, "RhinoCode.exe"), *a], capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=limit)

    def start(self):
        if self.p is not None: return self.hello
        si = subprocess.STARTUPINFO(); si.dwFlags |= subprocess.STARTF_USESHOWWINDOW; si.wShowWindow = 7  # (minimized, not in front)
        self.p = subprocess.Popen('"%s" /nosplash /runscript="StartScriptServer"' % os.path.join(self.DIR, "Rhino.exe"), startupinfo=si)  # (fixed text, no shell: Rhino wants the quotes inside the word)
        if not full_speed(int(self.p._handle)): print("  注意: Rhino の省電力扱いを外せない。時間が長く出ることがある", flush=True)
        pipe = "rhinocode_remotepipe_%d" % self.p.pid; end = time.monotonic() + 180
        while True:
            try:
                if re.search(r"\b%s\b" % pipe, self._code("list").stdout): break
            except subprocess.TimeoutExpired: pass
            if self.p.poll() is not None or time.monotonic() > end: self.stop(); raise RuntimeError("Rhino 8 のスクリプトサーバーが始まらない")
            time.sleep(1)
        os.makedirs(paths.WORK, exist_ok=True); self.folder = tempfile.mkdtemp(prefix="rhino_", dir=paths.WORK); self.n = 0; script = os.path.join(self.folder, "worker.py")
        text = open(os.path.join(paths.HERE, "kernels", "rhino_worker.py"), encoding="utf-8").read().replace("@FOLDER@", self.folder)
        with open(script, "w", encoding="utf-8", newline="\n") as f: f.write(text)
        self.launch = subprocess.Popen([os.path.join(self.DIR, "RhinoCode.exe"), "-r", pipe, "script", script], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        self.hello, ok = self._ask({"cmd": "hello", "id": "hello"}, 120)
        if not ok: self.stop(); raise RuntimeError("Rhino 8 の実行係が答えない: %s" % self.hello.get("why"))
        return self.hello

    def _ask(self, q, limit):
        self.n += 1; p = os.path.join(self.folder, "req_%d.json" % self.n)
        with open(p + ".tmp", "w", encoding="utf-8") as f: json.dump(q, f)
        os.replace(p + ".tmp", p)
        return follow(tail(os.path.join(self.folder, "ans_%d.jsonl" % self.n)), limit, lambda: self.p.poll() is None)

    def request(self, q, limit):
        self.start(); r, ok = self._ask(q, limit)
        if not ok: self.stop()
        return r

    def stop(self):
        p, self.p = self.p, None
        if p is None: return
        if self.folder: open(os.path.join(self.folder, "stop"), "w").close(); time.sleep(0.2)
        p.kill(); p.wait()  # (the process that start() made, by its handle: no other Rhino)
        if self.folder: shutil.rmtree(self.folder, ignore_errors=True); self.folder = None
