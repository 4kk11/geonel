#!/usr/bin/env python3
"""fb_entry_corpus.py - the entrance itself (build/geonel --engine fast) on the operands that tools/fb/fb_rhino_bool.py job wrote:
does what the fast engine solves also pass the checks of the entrance (fb_entry.hpp)?

  python tools/fb/fb_entry_corpus.py <folder of the job> [--every 6] [--jobs 4]
"""
import collections, glob, json, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
arg = lambda n, d: int(sys.argv[sys.argv.index(n) + 1]) if n in sys.argv else d
exe = os.path.abspath("build/geonel.exe" if os.name == "nt" else "build/geonel"); tmp = tempfile.mkdtemp(prefix="fb_entry_")
J = [j for p in sorted(glob.glob(os.path.join(sys.argv[1], "job_*.json"))) for j in json.load(open(p, encoding="utf-8"))][::arg("--every", 6)]


def one(a):
    n, (j, o) = a; out = os.path.join(tmp, "x%d.step" % n); r = subprocess.run([exe, j["a"], j["b"], o, out, "--json", "--engine", "fast"], capture_output=True)
    if os.path.exists(out): os.remove(out)
    return j["id"], o, json.loads(r.stdout.decode("utf-8").strip().splitlines()[-1])


c = collections.Counter(); bad = []; ms = []
with ThreadPoolExecutor(arg("--jobs", 4)) as ex:
    for i, o, d in ex.map(one, enumerate((j, o) for j in J for o in ("union", "intersection", "difference"))):
        k = (d.get("fast") or {}).get("kind", ""); c[(i[0], d.get("status"), k)] += 1
        if d.get("status") in ("solved", "empty"): ms.append(1e3 * d["seconds"]["total"])
        elif k != "config": bad.append((i, o, k, (d.get("why") or "")[:100]))
os.rmdir(tmp); ms.sort(); print(dict(c)); print("whole program, ms: median %.1f, 95%% %.1f, most %.0f" % (ms[len(ms) // 2], ms[int(.95 * len(ms))], ms[-1]))
for b in bad[:30]: print("  ", *b)
