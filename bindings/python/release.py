#!/usr/bin/env python3
"""release.py - the Python package `geonel` (PyPI).

  release.py pack            puts build/pypi/src together (the sources and cad.py), and of it a source archive and the
                             wheel of this system, in build/pypi/dist
  release.py sdist           the source archive alone (.github/workflows/pypi.yml builds the wheels from it)
  release.py test            packs, installs the wheel in an empty environment elsewhere and runs what was installed
  release.py version X.Y.Z   writes the version into bindings/python/pyproject.toml
"""
import os
import pathlib
import platform
import re
import shutil
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / "build" / "pypi"
PROJECT = HERE / "pyproject.toml"
LINE = re.compile(r'^(version = ")([^"]*)(")', re.M)
# from the repository into the tree that is packed (the same places, so that the includes stay as they are)
TREES = ["include/geonel", "bindings/cad", "bindings/python/geonel", "bindings/python/tests", "samples/geonel"]
FILES = ["bindings/export.hpp", "bindings/js/geonel_wasm.cpp", "cli/geonel.cpp", "cli/cad.hpp", "LICENSE"]


def version():
    return LINE.search(PROJECT.read_text(encoding="utf-8"))[2]


def run(*a, **kw):
    subprocess.run([str(x) for x in a], check=True, **kw)


def stage():
    src = OUT / "src"
    shutil.rmtree(src, ignore_errors=True)
    keep = shutil.ignore_patterns("__pycache__", "*.pyc", ".DS_Store", "*.mjs", "_geonel.*", "cad.py")
    for t in TREES:
        to = src / ("geonel" if t == "bindings/python/geonel" else "tests" if t == "bindings/python/tests" else t)
        shutil.copytree(ROOT / t, to, ignore=keep)
    for f in FILES:
        (src / f).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / f, src / f)
    for f in ("pyproject.toml", "CMakeLists.txt", "README.md"):
        shutil.copy2(HERE / f, src / f)
    # the commands, from a library built here
    host = OUT / "host"
    run("cmake", "-S", src, "-B", host, *(["-G", "Ninja"] if shutil.which("ninja") else []))
    run("cmake", "--build", host, "--target", "geonel_shared", "--parallel")
    lib = next(p for p in host.rglob("_geonel.*") if p.suffix in (".so", ".dylib", ".dll"))
    run(sys.executable, HERE / "gen.py", lib, src / "geonel" / "cad.py")
    return src


def pack():
    src = stage()
    dist = OUT / "dist"
    shutil.rmtree(dist, ignore_errors=True)
    env = dict(os.environ)
    if platform.system() == "Darwin":
        env.setdefault("MACOSX_DEPLOYMENT_TARGET", "11.0")
    run("uv", "build", src, "--out-dir", dist, env=env)  # the source archive, and the wheel built from it
    wheel = next(dist.glob("geonel-*.whl"))
    print(wheel)
    return wheel


def sdist():
    src = stage()
    shutil.rmtree(OUT / "dist", ignore_errors=True)
    run("uv", "build", "--sdist", src, "--out-dir", OUT / "dist")


def test():
    wheel = pack()
    with tempfile.TemporaryDirectory(dir=OUT) as d:
        d = pathlib.Path(d)
        env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "VIRTUAL_ENV")}
        run("uv", "venv", d / "venv", "--python", os.environ.get("GEONEL_PYTHON", "3.9"), cwd=d, env=env)
        python = d / "venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        run("uv", "pip", "install", "--python", python, "--offline", "--no-index", wheel, cwd=d, env=env)
        for t in ("smoke.py", "test.py"):
            shutil.copy2(HERE / "tests" / t, d / t)
        run(python, d / "smoke.py", cwd=d, env=env)
        run(python, d / "test.py", ROOT / "samples", cwd=d, env=env)
        exe = d / "venv" / ("Scripts/geonel.exe" if os.name == "nt" else "bin/geonel")
        run(python, HERE / "tests" / "compare.py", exe, ROOT / "samples", cwd=d, env=env)
        said = subprocess.run(["uvx", "--offline", "--no-index", "--from", str(wheel), "geonel", "--version"], cwd=d, env=env, capture_output=True, text=True, check=True).stdout
        assert said.startswith("geonel "), said
        print("ok: uvx", said.strip())
    print("ok:", wheel.name)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    if what == "pack":
        pack()
    elif what == "sdist":
        sdist()
    elif what == "test":
        test()
    elif what == "version" and len(sys.argv) == 3 and re.fullmatch(r"\d+\.\d+\.\d+", sys.argv[2]):
        PROJECT.write_text(LINE.sub(lambda m: m[1] + sys.argv[2] + m[3], PROJECT.read_text(encoding="utf-8")), encoding="utf-8", newline="")
    else:
        sys.exit(__doc__)
