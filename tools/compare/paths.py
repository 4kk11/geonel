"""Where things lie, and the compiler."""
import os, subprocess

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
WORK = os.path.join(ROOT, "build", "compare")                         # (not in git)
RECORDS = os.path.join(ROOT, "samples", "compare_v1_records")          # (in git)
FAST = os.path.join(ROOT, "samples", "fast_v1_records")
_BASE = os.environ.get("LOCALAPPDATA") or os.path.expanduser("~/.cache"); _OLD = os.path.join(_BASE, "geometry-kernel-compare")  # (the name until 2026-12-24)
HOME = os.environ.get("GK_COMPARE_HOME") or (_OLD if os.path.isdir(_OLD) and not os.path.isdir(os.path.join(_BASE, "geonel-compare")) else os.path.join(_BASE, "geonel-compare"))
CXX = os.environ.get("GK_COMPARE_CXX") or ("clang++" if os.name == "nt" else "c++")


def data():
    """the public STEP files (docs/REALCORPUS.md): REALCORPUS_DATA, or a folder corpus-data beside a folder above this tree"""
    if os.environ.get("REALCORPUS_DATA"): return os.environ["REALCORPUS_DATA"]
    d = ROOT
    while True:
        p = os.path.join(os.path.dirname(d), "corpus-data")
        if os.path.isdir(p): return p
        if os.path.dirname(d) == d: return os.path.join(os.path.dirname(ROOT), "corpus-data")
        d = os.path.dirname(d)


def exe(name): return os.path.join(WORK, "bin", name + (".exe" if os.name == "nt" else ""))


def compile(src, out, inc=None):
    """when it is older than its source or than a header"""
    inc = inc or os.path.join(ROOT, "include", "ek"); new = max([os.path.getmtime(src)] + [os.path.getmtime(os.path.join(d, f)) for d, _, l in os.walk(os.path.join(inc, "fast")) for f in l])
    if os.path.exists(out) and os.path.getmtime(out) >= new: return
    os.makedirs(os.path.dirname(out), exist_ok=True); part = "%s.%d.part" % (out, os.getpid()) + (".exe" if os.name == "nt" else "")
    flags = ["-static", "-Wl,--stack,8388608"] if os.name == "nt" else ["-pthread"]
    p = subprocess.run([CXX, "-std=c++17", "-O2", "-w", "-I" + inc, src, "-o", part, *flags], capture_output=True, text=True)
    if p.returncode: raise RuntimeError("%s が作れない: %s" % (os.path.basename(src), p.stderr[-1500:]))
    try: os.replace(part, out)
    except PermissionError:  # (Windows, two runs at once: the other one made it, and it is running)
        os.remove(part)
        if not os.path.exists(out) or os.path.getmtime(out) < new: raise
