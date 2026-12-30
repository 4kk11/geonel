#!/usr/bin/env python3
"""geonel_refusal_census.py — every refusal of the records of real parts, by the kinds of entry.hpp (classify).

  python tools/corpus/geonel_refusal_census.py [--exe build/geonel.exe] [--records samples/realcorpus_v1_records] [--other] [--md]

The table of kinds is in ONE place (include/geonel/exact/entry.hpp); this script only feeds it: every record of
tb_pairs.jsonl, tb_tools.jsonl and kernel.jsonl that is not solved becomes a line "phase<TAB>stage<TAB>text" for
`geonel classify`, and the answers are counted. --other: the texts that fell into "other" (to see what the table
does not know). --md: the table as Markdown. The exit code is 0; the count of "other" is printed, never hidden.
"""
import argparse, collections, json, os, re, subprocess, sys

SOLVED = {"solved", "ok", "read", "cut", "closed"}
# what a record's "step" (kernel.jsonl) is for the table: reading a solid, or an operation on it
PHASE_OF_STEP = {"read": "read", "tbread": "read", "count": "read", "cut": "boolean", "tbcut": "boolean", "bool": "boolean", "tbbool": "boolean"}


def lines_of(path, name):
    out = []
    with open(path, encoding="utf-8") as f:
        for l in f:
            r = json.loads(l)
            st = r.get("status")
            if st in SOLVED:
                continue
            why = r.get("why") or r.get("reason") or ""
            why = re.sub(r"[\t\r\n]+", " ", why)
            if st in ("timeout", "tool timeout", "stuck"):
                out.append((name, st, None, "", why))  # the limit of time of the measuring tools: not a text of the kernel
                continue
            if name == "kernel":
                phase = PHASE_OF_STEP.get(r.get("step"), "boolean")
            elif st == "no tool":
                phase = "read"  # tb_tools: the tool (a moved copy of the solid, a flush cylinder) was not made
            else:
                phase = "boolean"
            stage = r.get("stage") or ""
            if stage in ("heal", "tb read", "step"):
                stage = ""  # (names of the measuring tools' steps, not stages of a BoolError)
            out.append((name, st, phase, stage, why))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=os.path.join("build", "geonel.exe" if os.name == "nt" else "geonel"))
    ap.add_argument("--records", default=os.path.join("samples", "realcorpus_v1_records"))
    ap.add_argument("--other", action="store_true")
    ap.add_argument("--md", action="store_true")
    a = ap.parse_args()
    rows = []
    for name in ("tb_pairs", "tb_tools", "kernel"):
        rows += lines_of(os.path.join(a.records, name + ".jsonl"), name)
    ask = [r for r in rows if r[2] is not None]
    text = "".join("%s\t%s\t%s\n" % (r[2], r[3], r[4]) for r in ask)
    p = subprocess.run([a.exe, "classify"], input=text.encode("utf-8"), stdout=subprocess.PIPE, check=True)  # (a list: no shell)
    ans = p.stdout.decode("utf-8").splitlines()
    if len(ans) != len(ask):
        sys.exit("geonel classify answered %d lines for %d" % (len(ans), len(ask)))
    count = collections.Counter(); texts = collections.defaultdict(set); other = collections.Counter()
    it = iter(ans)
    for name, st, phase, stage, why in rows:
        if phase is None:
            cat, sub = "timeout", ""
        else:
            cat, sub = (next(it).split("\t") + [""])[:2]
        count[(name, cat, sub)] += 1
        texts[(cat, sub)].add(re.sub(r"-?\d+\.?\d*(e[-+]?\d+)?", "#", why))
        if cat == "other" or sub == "other":
            other[(name, cat, sub, re.sub(r"-?\d+\.?\d*(e[-+]?\d+)?", "#", why)[:260])] += 1
    names = ("tb_pairs", "tb_tools", "kernel")
    cats = sorted(set((c, s) for (_, c, s) in count), key=lambda k: (k[0], k[1]))
    total = {n: sum(v for (m, _, _), v in count.items() if m == n) for n in names}
    if a.md:
        print("| kind | sub | tb_pairs | tb_tools | kernel | distinct texts |"); print("|---|---|---:|---:|---:|---:|")
        for c, s in cats:
            print("| %s | %s | %d | %d | %d | %d |" % (c, s, count[("tb_pairs", c, s)], count[("tb_tools", c, s)], count[("kernel", c, s)], len(texts[(c, s)])))
        print("| total | | %d | %d | %d | %d |" % (total["tb_pairs"], total["tb_tools"], total["kernel"], len(set().union(*texts.values())) if texts else 0))
    else:
        print("%-20s %-18s %9s %9s %9s %9s" % ("kind", "sub", "tb_pairs", "tb_tools", "kernel", "texts"))
        for c, s in cats:
            print("%-20s %-18s %9d %9d %9d %9d" % (c, s, count[("tb_pairs", c, s)], count[("tb_tools", c, s)], count[("kernel", c, s)], len(texts[(c, s)])))
        print("%-20s %-18s %9d %9d %9d" % ("total", "", total["tb_pairs"], total["tb_tools"], total["kernel"]))
    by_cat = collections.Counter()
    for (n, c, s), v in count.items():
        by_cat[c] += v
    print("by kind:", ", ".join("%s %d" % (c, v) for c, v in sorted(by_cat.items(), key=lambda x: -x[1])))
    n_other = sum(v for (n, c, s), v in count.items() if c == "other")
    print("records not solved: %d; kind 'other': %d; sub 'other' within a kind: %d" % (len(rows), n_other, sum(v for (n, c, s), v in count.items() if c != "other" and s == "other")))
    if a.other:
        for k, v in other.most_common():
            print(v, k)


if __name__ == "__main__":
    main()
