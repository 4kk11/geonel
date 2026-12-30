#!/usr/bin/env python3
"""next.py - what to build next in the parts tree (dashboard/tree/tree.json). Reads only, no dependencies.

  next.py                 いま着手できる部品を、待っているコマンドの多い順に
  next.py <名前> ...       部品の id か名前・コマンド・ツールの名前: いまの状態と、先に要る部品

数え方は tools/tree.py（graph.html の「今すぐ着手できる部品」）と同じ。
"""
import json
import pathlib
import sys

D = json.loads((pathlib.Path(__file__).resolve().parents[4] / "dashboard" / "tree" / "tree.json").read_text(encoding="utf-8"))
PARTS, CMDS, TOOLS = {p["id"]: p for p in D["parts"]}, {c["name"]: c for c in D["commands"]}, D["tools"]
SAY = {"done": "済み", "partial": "流用できる", "none": "ない"}
SAYC = {"done": "できる", "partial": "一部", "none": "ない"}


def closure(ids):
    """The parts and all they need, the deepest first."""
    out = []
    def go(i):
        if i not in out:
            for n in PARTS[i]["needs"]:
                go(n)
            if i not in out:
                out.append(i)
    for i in ids:
        go(i)
    return out


def missing(ids):
    return [i for i in closure(ids) if PARTS[i]["status"] != "done"]


def ready(i):
    return PARTS[i]["status"] != "done" and all(PARTS[n]["status"] == "done" for n in PARTS[i]["needs"])


def left(t):
    return [c for c in t["commands"] if CMDS[c]["status"] != "done"]


def names(ids):
    return "、".join(f"{PARTS[i]['name']}（{i}）" for i in ids) or "なし"


def waiting(i):
    """The tools that need this part, and those of them that lack nothing else."""
    tools = [t for t in TOOLS if i in closure(t["needs"])]
    return tools, [t for t in tools if missing(t["needs"]) == [i]]


def total(tools):
    return sum(len(left(t)) for t in tools)


def line(i):
    tools, only = waiting(i)
    print(f"{i}  {PARTS[i]['name']}［{SAY[PARTS[i]['status']]}］ 待ち: ツール {len(tools)}・コマンド {total(tools)}")
    print(f"    {PARTS[i]['note']}")
    for t in only:
        if left(t):
            print(f"    これだけで部品がそろう: {t['name']} … {' '.join(left(t))}")


def show_part(i):
    p = PARTS[i]
    print(f"部品 {i}  {p['name']}［{SAY[p['status']]}］\n  {p['note']}")
    if p["status"] != "done":
        before = [n for n in missing([i]) if n != i]
        print("  いま着手できる" if ready(i) else f"  先に要る部品（この順）: {names(before)}")
    tools, only = waiting(i)
    print(f"  待っているツール {len(tools)}・コマンド {total(tools)}")
    for t in tools:
        rest = [n for n in missing(t["needs"]) if n != i]
        if left(t):
            print(f"    {t['name']}: {' '.join(left(t))}\n      ほかに足りない部品: {names(rest)}")


def show_tool(t):
    lack = missing(t["needs"])
    print(f"ツール {t['name']}\n  まだのコマンド: {' '.join(left(t)) or 'なし'}\n  足りない部品（この順）: {names(lack)}")
    print(f"  そのうち、いま着手できる: {names([i for i in lack if ready(i)])}")


def show_command(n):
    c = CMDS[n]
    print(f"コマンド {n}  {c['what']}［{SAYC[c['status']]}］")
    for k, label in (("have", "できる範囲"), ("lack", "足りないもの")):
        if c.get(k):
            print(f"  {label}: {c[k]}")
    show_tool(next(t for t in TOOLS if n in t["commands"]))


def find(w):
    """Prints everything of that name; without an exact one, what contains it. False: nothing."""
    q = w.lower()
    out = [x for x in D["excluded"] if q in [c.lower() for c in x["commands"]]]
    for x in out:
        print(f"{w}: 対象から外してある（{x['name']}。{x['why']}）")
    for same in (lambda s: s.lower() == q, lambda s: q in s.lower()):
        p = [i for i, v in PARTS.items() if same(i) or same(v["name"])]
        c = [n for n in CMDS if same(n)]
        t = [v for v in TOOLS if same(v["name"])]
        if p or c or t:
            [show_part(i) for i in p]; [show_command(n) for n in c]; [show_tool(v) for v in t]
            return True
        if out:
            return True
    print(f"{w}: ツリーに無い")
    return False


def main():
    if any(a in ("-h", "--help") for a in sys.argv[1:]):
        print(__doc__); return 0
    if sys.argv[1:]:
        return 0 if all([find(w) for w in sys.argv[1:]]) else 1
    rank = sorted((i for i in PARTS if ready(i)), key=lambda i: (-total(waiting(i)[0]), PARTS[i]["status"] == "none"))
    print(f"いま着手できる部品 {len(rank)}（{D['base']['commit']}、{D['base']['date']} の判定。待ちの数はツール単位の目安）")
    for i in rank:
        line(i)
    open_ = [t for t in TOOLS if not missing(t["needs"]) and left(t)]
    if open_:
        print("\n部品はそろっていて、残りは入口や細かい条件（コマンドごとの lack を見る）")
        for t in open_:
            print(f"    {t['name']}: {' '.join(left(t))}")
    return 0


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    sys.exit(main())
