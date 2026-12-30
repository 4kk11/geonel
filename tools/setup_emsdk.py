#!/usr/bin/env python3
"""setup_emsdk.py - the compiler for WebAssembly (Emscripten), one fixed version, for the preset `wasm` of CMakePresets.json.

  python tools/setup_emsdk.py          installs it once (about 0.5 GB to download), says "ready" when it is there already
  python tools/setup_emsdk.py --where  only prints the folder

From https://github.com/emscripten-core/emsdk at the commit below. Into $EMSDK where that is set, else into
~/.gk-tools/emsdk-<version> (shared by all work trees; `make clean` does not touch it). Needs git and Python; no rights
of an administrator, no change to PATH or to the settings of the user. cmake/wasm.cmake looks in the same two places.
"""
import os, subprocess, sys

VERSION = "7.0.5"
COMMIT = "5ae2b4675db7bf3f066f9b2c74f6e45837e2c0dd"  # what the tag 7.0.5 named on 2026-12-23
URL = "https://github.com/emscripten-core/emsdk.git"


def git(*a, **k): return subprocess.run(["git", "-C", root, *a], check=True, **k)


root = os.environ.get("EMSDK") or os.path.join(os.path.expanduser("~"), ".gk-tools", "emsdk-" + VERSION)
if "--where" in sys.argv: print(root); sys.exit(0)
emcc = os.path.join(root, "upstream", "emscripten", "emcc.py")
stated = os.path.join(root, "upstream", "emscripten", "emscripten-version.txt")
have = open(stated, encoding="utf-8").read().strip().strip('"') if os.path.exists(stated) else ""
if os.path.exists(emcc) and have == VERSION and os.path.exists(os.path.join(root, ".emscripten")): print("ready: Emscripten %s in %s" % (have, root)); sys.exit(0)
if os.environ.get("EMSDK"): sys.exit("EMSDK is set to %s, which holds Emscripten '%s', not %s: install that version there, or unset EMSDK" % (root, have, VERSION))
if not os.path.isdir(os.path.join(root, ".git")):
    os.makedirs(root, exist_ok=True)
    git("init", "-q"); git("remote", "add", "origin", URL)
git("fetch", "-q", "--depth", "1", "origin", COMMIT)
git("checkout", "-q", "--detach", COMMIT)
if git("rev-parse", "HEAD", capture_output=True, text=True).stdout.strip() != COMMIT: sys.exit("the commit of emsdk is another one")
for step in ("install", "activate"): subprocess.run([sys.executable, os.path.join(root, "emsdk.py"), step, VERSION], check=True, cwd=root)
print("ready: Emscripten %s in %s" % (VERSION, root))
