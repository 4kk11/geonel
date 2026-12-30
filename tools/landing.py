#!/usr/bin/env python3
"""landing.py - the desk where the lanes hand in their branches to be put on main (.claude/skills/grow-tree/references/parallel.md).

  landing.py submit "<one line: what can be used now>"     in a lane's own folder: hands in HEAD. Everything has to be committed
  landing.py list                                          what waits, what is being tested, the last results
  landing.py wait [seconds]                                (examiner) till something waits; exit 0 with the list, 3 when the time is over
  landing.py take | done <id> <note> | back <id> <note>    (examiner) what waits -> being tested -> landed, or given back

The desk is build/landing/ of the main folder (outside git): one JSON file for each hand-in, moved from queue to taken to done or back.
"""
import json, os, subprocess, sys, time
git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, check=True).stdout.strip()
MAIN = os.path.dirname(os.path.realpath(git("rev-parse", "--path-format=absolute", "--git-common-dir"))); DESK = os.path.join(MAIN, "build", "landing")
for d in ("queue", "taken", "done", "back"): os.makedirs(os.path.join(DESK, d), exist_ok=True)
def read(d): return [(f, json.load(open(os.path.join(DESK, d, f), encoding="utf-8"))) for f in sorted(os.listdir(os.path.join(DESK, d))) if f.endswith(".json")]
def show(d, last=None):
    for f, r in (read(d)[-last:] if last else read(d)): print(f"{d:6} {r['id']}  {r['branch']}  {r['commit'][:9]}  {r['what']}" + (f"  | {r['note']}" if r.get("note") else "") + (f"  | shared: {' '.join(r['shared'])}" if r["shared"] and d != "done" else ""))
def move(id, a, b, note=""):
    hit = [(f, r) for f, r in read(a) if r["id"] == id]
    if len(hit) != 1: sys.exit(f"no {id} in {a}")
    f, r = hit[0]; r[b] = time.strftime("%Y-%m-%d %H:%M:%S"); r["note"] = note or r.get("note", ""); p = os.path.join(DESK, a, f); t = p + ".tmp"; json.dump(r, open(t, "w", encoding="utf-8"), ensure_ascii=False, indent=1); os.replace(t, os.path.join(DESK, b, f)); os.remove(p)
cmd = sys.argv[1] if len(sys.argv) > 1 else "list"
if cmd == "submit":
    if len(sys.argv) < 3 or not sys.argv[2].strip(): sys.exit("one line, please: what can be used now")
    if git("status", "--porcelain"): sys.exit("not everything is committed")
    b = git("branch", "--show-current"); subprocess.run(["git", "fetch", "-q"], check=True); base = git("merge-base", "HEAD", "origin/main")
    if not b.startswith("lane/"): sys.exit("this is not the folder of a lane")
    if git("rev-parse", "HEAD") == base: sys.exit("nothing here that main has not")
    old = set(git("ls-tree", "-r", "--name-only", base, "include").split("\n")); shared = [f for f in git("diff", "--name-only", base, "HEAD", "--", "include").split("\n") if f in old]
    for f, r in read("queue"):
        if r["branch"] == b: os.remove(os.path.join(DESK, "queue", f)); print("in place of", r["id"], r["what"]); sys.argv[2] = r["what"] + " / " + sys.argv[2]
    id = time.strftime("%m%d-%H%M%S") + "-" + b[5:]; p = os.path.join(DESK, "queue", id + ".json")
    json.dump({"id": id, "branch": b, "commit": git("rev-parse", "HEAD"), "what": sys.argv[2].strip(), "shared": shared, "at": time.strftime("%Y-%m-%d %H:%M:%S")}, open(p + ".tmp", "w", encoding="utf-8"), ensure_ascii=False, indent=1); os.replace(p + ".tmp", p); print("handed in:", id, "| shared headers changed:", " ".join(shared) or "none")
elif cmd == "wait":
    end = time.time() + float(sys.argv[2] if len(sys.argv) > 2 else 540)
    while not read("queue"):
        if time.time() > end: sys.exit(3)
        time.sleep(5)
    show("queue")
elif cmd == "take":
    for f, r in read("queue"): move(r["id"], "queue", "taken")
    show("taken")
elif cmd in ("done", "back") and len(sys.argv) > 3: move(sys.argv[2], "taken", cmd, sys.argv[3])
elif cmd == "list": show("queue"); show("taken"); show("back", 5); show("done", 8)
else: sys.exit(__doc__)
