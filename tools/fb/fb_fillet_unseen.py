#!/usr/bin/env python3
"""fb_fillet_unseen.py - parts that were never used while the fillets were made. The rules were fixed (committed) before the first run:

  source    the ABC archive that is at hand (abc_0000_step_v00.7z), without the 500 files of samples/realcorpus_v1_manifest.json, without the
            candidates of tools/compare/blind.py (some of them were used to mend the reader), and without any file of a document one came from
  order     by a hash of the name, one file of a document; the first 300 that hold a solid (told from the text; no kernel is asked), of any size
  tasks     those of tools/fb/fb_fillet_step.cpp, of every solid our reader reads (what it does not read is counted, not compared)
  repeated  no: the first complete run is the result. Times: ours again where the machine was not quiet, answers never

  python tools/fb/fb_fillet_unseen.py <folder>        unpacks them to <folder>/abc/files and writes <folder>/manifest.json
Then REALCORPUS_DATA=<folder> REALCORPUS_MANIFEST=<folder>/manifest.json before the tools of tools/fb/fb_fillet_bench.py.
"""
import hashlib, json, os, re, shutil, subprocess, sys
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("fb", "corpus", ".")]
import realcorpus_run as rc  # noqa: E402
from compare import blind  # noqa: E402

SEED = "fillet-unseen-3"; COUNT = 300; LOOK = 700  # (fillet-unseen-1, -2: the first two sets. The first was looked into to mend what was refused, the second only measured; the documents of both are left out here)
rank = lambda s, seed=SEED: hashlib.sha256((seed + "/" + s).encode()).hexdigest()


def main():
    if len(sys.argv) != 2: raise SystemExit(__doc__)
    folder = os.path.abspath(sys.argv[1]); z = shutil.which("7z") or rc.SEVENZIP; arc = rc.archive_path(rc.ARCHIVES[0]); L, p = [], None
    for l in subprocess.run([z, "l", "-slt", arc], capture_output=True, text=True, encoding="utf-8", errors="replace", check=True).stdout.splitlines():
        if l.startswith("Path = "): p = l[7:].strip().replace("\\", "/")
        elif l.startswith("Size = ") and p and blind.NAME.match(p): L.append((p, int(l[7:] or 0)))
    doc = lambda p: blind.NAME.match(p.replace("\\", "/")).group(3)
    used = {doc(e["path"]) for e in json.load(open(os.path.join(rc.ROOT, "samples", "realcorpus_v1_manifest.json"), encoding="utf-8"))["files"] if e["archive"] == "abc"}
    used |= {doc(e["path"]) for m in ("fillet_unseen_manifest.json", "fillet_unseen2_manifest.json") for e in json.load(open(os.path.join(rc.ROOT, "samples", "fast_v1_records", m), encoding="utf-8"))["files"]}
    seen, one = set(), []  # what blind.py looks at: its own order, its own first ones
    for p, s in sorted(L, key=lambda x: blind.rank(x[0])):
        if doc(p) not in used and doc(p) not in seen: seen.add(doc(p)); one.append((p, s))
    old = one[:blind.CANDIDATES["all"]]; old += [x for x in one if x[1] > blind.BIG and x not in old][:blind.CANDIDATES["big"]]; used |= {doc(p) for p, _ in old}
    seen, one = set(), []
    for p, s in sorted(L, key=lambda x: rank(x[0])):
        if doc(p) not in used and doc(p) not in seen: seen.add(doc(p)); one.append(p)
    look = one[:LOOK]; files = os.path.join(folder, "abc", "files"); os.makedirs(files, exist_ok=True); miss = [p for p in look if not os.path.exists(os.path.join(files, p))]
    if miss:
        l = os.path.join(folder, "list.txt"); open(l, "w", encoding="utf-8").write("\n".join(miss)); subprocess.run([z, "x", "-y", "-bd", "-o" + files, arc, "@" + l], stdout=subprocess.DEVNULL, check=True)
    take = []; empty = 0
    for p in look:
        if len(take) == COUNT: break
        if blind.SOLID.search(open(os.path.join(files, p), "rb").read()): take.append(p)
        else: empty += 1
    E = [dict(id="abc/" + os.path.splitext(os.path.basename(p))[0], archive="abc", path=p, bytes=os.path.getsize(os.path.join(files, p))) for p in take]
    json.dump(dict(seed=SEED, files=E), open(os.path.join(folder, "manifest.json"), "w", encoding="utf-8"), indent=1)
    print("%d documents left, %d parts taken (%d without a solid passed over), %d of them over 2 MB" % (len(one), len(E), empty, sum(e["bytes"] > blind.BIG for e in E)))


if __name__ == "__main__": main()
