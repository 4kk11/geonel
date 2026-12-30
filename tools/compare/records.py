"""The file of records: JSON lines, schema 1. Everything the report needs is in it; nothing of the machine but what it is
(no name of a user or of the machine, no path). docs/COMPARE.md has the fields.

  run        what was asked for, the machine, the time of the start, how busy the machine was
  family     a family of problems, how many were there and how many were taken
  problem    one operation on one set of inputs
  kernel     a kernel: its version and settings
  result     what a kernel gave for a problem
  reads      what OCCT reads out of the file of an answer (reads.py); it goes into the result
  verdict    who is right (judge.py). Several for a problem: the last one counts
"""
import ctypes, json, os, platform, time

SCHEMA = 1
KEEP = ("run", "family", "problem", "kernel", "result", "reads", "verdict")


def append(path, *rows):
    with open(path, "a", encoding="utf-8", newline="\n") as f:
        for r in rows: f.write(json.dumps(r, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n")


def load(path):
    """-> {"run", "families": {}, "problems": {}, "kernels": {}, "results": {(problem, kernel): r}, "verdicts": {problem: v}}"""
    D = dict(run=None, families={}, problems={}, kernels={}, results={}, verdicts={})
    with open(path, encoding="utf-8") as f: lines = f.read().split("\n")
    for n, l in enumerate(lines):
        if not l.strip(): continue
        try: r = json.loads(l)
        except ValueError:
            if n == len(lines) - 1: continue  # (cut off when the run was stopped)
            raise ValueError("%s:%d: not a record" % (os.path.basename(path), n + 1))
        t = r.get("type")
        if t == "run":
            if r.get("schema") != SCHEMA: raise ValueError("%s: schema %r, this program reads %d" % (os.path.basename(path), r.get("schema"), SCHEMA))
            D["run"] = D["run"] or r
        elif t == "family": D["families"][r["id"]] = r
        elif t == "problem": D["problems"][r["id"]] = r
        elif t == "kernel": D["kernels"][r["id"]] = r
        elif t == "result": D["results"][r["problem"], r["kernel"]] = r
        elif t == "reads": D["results"][r["problem"], r["kernel"]]["reads"] = r["said"]
        elif t == "verdict": D["verdicts"][r["problem"]] = r
    if D["run"] is None: raise ValueError("%s: no run in it" % os.path.basename(path))
    return D


def mend(path):
    """a last line that was cut off goes, so that the next one starts on its own"""
    b = open(path, "rb").read()
    if b and not b.endswith(b"\n"):
        with open(path, "r+b") as f: f.truncate(b.rfind(b"\n") + 1)


def machine():
    cpu = platform.processor()
    if os.name == "nt":
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as k: cpu = winreg.QueryValueEx(k, "ProcessorNameString")[0].strip()
    return dict(cpu=cpu, threads=os.cpu_count(), os=platform.system() + " " + platform.release(), python=platform.python_version())


def ticks():
    """(idle, all) of the processors since the start, or None"""
    if os.name == "nt":
        a = [ctypes.c_ulonglong() for _ in range(3)]
        if not ctypes.windll.kernel32.GetSystemTimes(*map(ctypes.byref, a)): return None
        return a[0].value, a[1].value + a[2].value  # (the time of the kernel holds the idle time)
    try: v = [int(x) for x in open("/proc/stat").readline().split()[1:]]
    except OSError: return None
    return v[3] + v[4], sum(v[:8])


def busy(a, b): return None if not a or not b or b[1] <= a[1] else round(1 - (b[0] - a[0]) / (b[1] - a[1]), 3)
class Calm:
    """waits for a quiet machine, `minutes` in all; then it gives up and the times are taken as they come"""
    BUSY = .2
    def __init__(self, minutes, look=None, say=print): self.left = 60 * minutes; self.look = look or load_now; self.say = say
    def wait(self):
        """-> quiet now"""
        t = time.monotonic(); quiet = 0; told = False
        while quiet < 3:
            x = self.look()
            if x is None: return True
            quiet = quiet + 1 if x < .15 else 0
            if quiet: continue
            if time.monotonic() - t > self.left: break
            if not told: self.say("  機械が忙しい（%d%%）。空くのを待つ" % round(100 * x), flush=True); told = True
            time.sleep(3)
        self.left -= time.monotonic() - t
        return quiet >= 3


def load_now(seconds=2): a = ticks(); time.sleep(seconds); return busy(a, ticks())
