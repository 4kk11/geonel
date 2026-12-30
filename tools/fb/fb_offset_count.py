#!/usr/bin/env python3
"""fb_offset_count.py - which way of the second try of offset and shell (rearranged in include/ek/fast/fb_offset.hpp) solves what, and at what cost.

  python tools/fb/fb_offset_count.py build [--cxx clang++] [--out build/offset_count]
        two programs: `marked`, from a copy of the headers in which rearranged tells each way it tries; `plain`, from the headers as they are (for answers and times)
  python tools/fb/fb_offset_count.py run <marked or plain> <folder or file>... [--out ...] [--jobs 1] [--limit 120] [--name records]
        every .step/.stp below; goes on where the records end. An operation over the limit is written down as `timeout`, one that crashes as `crash`, and the next one is begun
  python tools/fb/fb_offset_count.py table [--out ...] [--name records]        the ways: tried, solved, seconds; what only the last two solved; the reasons
  python tools/fb/fb_offset_count.py compare <records> <records> [--out ...] [--limit 120]   what was lost, won, changed, and by how much; the seconds of both (a timeout counts as the limit)

The four ways, in the order they are tried (each only where the ones before it were refused): `beside` arranged(Z, 0, true), up to 250 faces; then, up to 40 faces only,
`0`, `0.6` and `0.9`: arranged(Z, wide), where wide is how far flat faces, cylinders and cones are laid out, as a share of the size. The last two are `0.6` and `0.9`.
A solid without lines `  way` was solved, or refused for good, before the second try. Set EK_FB_THREADS=1 to compare seconds (the program does).
"""
import argparse, collections, concurrent.futures as cf, glob, os, re, shutil, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WAYS = ("beside", "0", "0.6", "0.9")
MARK = '''inline void sayWay(const char* way, const std::function<void()>& f) { const double t = foffcount::cpu(); std::string m = "solved"; std::exception_ptr e; try { f(); } catch (const FastError& x) { m = "refused " + x.kind + " | " + x.what(); e = std::current_exception(); } std::printf("  at . cpu %.3f\\n", foffcount::cpu()); std::printf("  way %s cpu %.3f %s\\n", way, foffcount::cpu() - t, m.c_str()); if (e) std::rethrow_exception(e); }
'''
# where the clock of `marked` is read: (what stands there, what is put before it, its name). `at` lines: this part begins
PARTS = ((" const double size = boxOf(S0).size(), eps = O.tol", "surfaces"), (" Q.o.by = &Q.by; Q.o.fit = eps;", "reface"), (" if (Q.S.f.size() != S0.f.size() && !whole", "whole"), (" std::vector<std::unique_ptr<Domain>> D(S.f.size()); std::vector<Box> b; for", "apart"), (" clear(S, R); }\n\n// S: what", "clear"),
    (" std::unique_ptr<Again> Z; try", "a.shared"), (" std::vector<const Laid*> W;", "a.lay"), (" for (size_t i : order) { Z.first", "a.cut"), (" std::vector<size_t> from; for (auto& l : per)", "a.pair"), (" std::vector<Solid> r = K.size() == 1", "a.join"), (" mergeFaces(R, 1e-7 * size); R.unit", "a.check"), (' if (!whole(S, by, R)) throw FastError("gone", "a part of the new skin is missing"); clear', "a.whole"), (" clear(S, R); return R; }", "a.clear"),
    (" Solid R; append(R, L, true);", "between"), (" ManyOptions m; m.bo.merge = 1;", "opened"), (" std::vector<int> at(S.f.size(), -1); for (size_t f = 0; f < Q.from.size()", "hollow"))
def once(s, a, b):
    if s.count(a) != 1: sys.exit("the header is not as this expects it (rearranged was changed): " + a)
    return s.replace(a, b)
def build(a):
    d = os.path.join(a.out, "marked_include"); shutil.rmtree(d, ignore_errors=True); shutil.copytree(os.path.join(ROOT, "include", "ek"), d); p = os.path.join(d, "fast", "fb_offset.hpp"); s = open(p, encoding="utf-8").read()
    s = once(s, "inline bool rearranged(", MARK + "inline bool rearranged("); s = once(s, "try { R = arranged(*Z, 0, true); return true; }", 'try { sayWay("beside", [&] { R = arranged(*Z, 0, true); }); return true; }')
    s = once(s, "try { R = arranged(*Z, wide); return true; }", 'try { sayWay(wide == 0 ? "0" : wide < 0.7 ? "0.6" : "0.9", [&] { R = arranged(*Z, wide); }); return true; }')
    for x, name in PARTS: s = once(s, x, ' std::printf("  at %s cpu %%.3f\\n", foffcount::cpu());' % name + x)
    s = once(s, "#pragma once", '#pragma once\n#include <cstdio>\n#include <exception>\n#include <functional>\n#include "fb_offset_count_cpu.hpp"'); open(p, "w", encoding="utf-8", newline="").write(s)
    job = []
    for name, inc in (("marked", d), ("plain", os.path.join(ROOT, "include", "ek"))):
        c = [a.cxx, "-std=c++17", "-O2", "-ffp-contract=off", "-pthread", "-I" + inc, "-I" + os.path.join(ROOT, "tools", "fb"), os.path.join(ROOT, "tools", "fb", "fb_offset_count.cpp"), "-o", program(a, name)]
        if os.name == "nt": c[4:5] = ["-static", "-Wl,--stack,8388608"]
        print(" ".join(c), flush=True); job.append(subprocess.Popen(c))
    if any([q.wait() for q in job]): sys.exit("it does not compile")
def program(a, name): return os.path.join(a.out, name + (".exe" if os.name == "nt" else ""))
def one(exe, part, rec, limit):
    if os.path.exists(rec): return
    n, text, env = 0, "", dict(os.environ, EK_FB_THREADS="1")
    while True:
        r = subprocess.run([exe, part, str(n), str(limit)], capture_output=True, text=True, encoding="utf-8", errors="replace", env=env); text += r.stdout
        if r.returncode == 0: break
        l = [int(x) for x in re.findall(r"^\S+ op (\d+) ", r.stdout, re.M)]; at = max(l) if l else n - 1
        if r.returncode != 77:
            at += 1; text += f"{os.path.basename(part)[:12].replace(' ', '_')} op {at} crash {r.returncode}\n"
            if not l and r.returncode == 2: break
        n = at + 1
        if n > 4000: break
    with open(rec + ".part", "w", encoding="utf-8") as f: f.write(text)
    os.replace(rec + ".part", rec)
def run(a):
    if len(a.what) < 2: sys.exit("run <marked or plain> <folder or file>...")
    todo = []
    for p in a.what[1:]: todo += [p] if os.path.isfile(p) else [os.path.join(d, f) for d, _, l in os.walk(p) for f in l if f.lower().endswith((".stp", ".step"))]
    d = os.path.join(a.out, a.name); os.makedirs(d, exist_ok=True); todo = sorted(set(todo)); print(len(todo), "files", flush=True); names = collections.Counter(os.path.basename(p) for p in todo)
    if max(names.values(), default=1) > 1: sys.exit("two files of one name: " + max(names, key=names.get))
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        for i, _ in enumerate(ex.map(lambda p: one(program(a, a.what[0]), p, os.path.join(d, os.path.basename(p) + ".txt"), a.limit), todo)):
            if i % 50 == 49: print(i + 1, flush=True)
def load(a, name):
    R = {}
    for p in sorted(glob.glob(os.path.join(glob.escape(name if os.path.isdir(name) else os.path.join(a.out, name)), "*.txt"))):
        ways, at = [], []
        for l in open(p, encoding="utf-8"):
            m = re.match(r"  way (\S+) cpu (\S+) (.*)", l)
            if m: ways.append((m[1], float(m[2]), m[3])); continue
            m = re.match(r"  at (\S+) cpu (\S+)", l)
            if m: at.append((m[1], float(m[2]))); continue
            m = re.match(r"(\S+) op (\d+) (?:(k\d+) (\w+) n (\d+) cpu (\S+) )?(.*)", l)
            if m: R[os.path.basename(p), int(m[2])] = dict(op=m[4] or "", n=int(m[5] or 0), cpu=float(m[6] or 0), said=m[7], ways=ways, at=at)
            ways, at = [], []
    return R
def table(a):
    R = load(a, a.name); print(len(R), "operations", dict(collections.Counter((r["said"].split(" ")[0]) for r in R.values())))
    for w in WAYS:
        l = [x for r in R.values() for x in r["ways"] if x[0] == w]; print(f"  way {w:7} tried {len(l):5} solved {sum(x[2] == 'solved' for x in l):4} cpu {sum(x[1] for x in l):9.1f} s")
    late = [(k, r) for k, r in R.items() if any(x[0] in ("0.6", "0.9") and x[2] == "solved" for x in r["ways"])]; print("solved by the last two only:", len(late))
    for k, r in late: print("  ", *k, r["op"], "faces", r["n"], [x[0] for x in r["ways"]][-1], r["said"])
    print("why the ways were refused"); c = collections.Counter(); t = collections.Counter()
    for r in R.values():
        for x in r["ways"]: c[x[0], x[2]] += 1; t[x[0], x[2]] += x[1]
    for k, n in c.most_common(40): print(f"  {n:5} {t[k]:8.1f} s  {k[0]:7} {k[1]}")
def fields(said):
    m = re.match(r"solved (\d+) (\S+) (\w+) e (\d+) v (\d+) area (\S+) tol (\S+) (\S+) (\S+) top (\w+) check (\d)", said)
    return dict(counts=(m[1], m[4], m[5]), volume=float(m[2]), area=float(m[6]), step=m[3], tol=[float(m[i]) for i in (7, 8, 9)], top=m[10], check=m[11]) if m else None
def off(x, y): return 0.0 if x == y else abs(x - y) / max(abs(x), abs(y), 1e-300)
def compare(a):  # a record that was made elsewhere may be named by its folder
    A, B = load(a, a.what[0]), load(a, a.what[1]); c = collections.Counter(); out = []
    for k in sorted(set(A) | set(B)):
        x, y = (Z[k]["said"] if k in Z else "missing" for Z in (A, B)); s, t = x.startswith("solved"), y.startswith("solved"); w = "same" if x == y else "changed" if s and t else "lost" if s else "won" if t else "why"; c[w] += 1; p, q = fields(x), fields(y); c["check failed before"] += bool(p) and p["check"] != "1"; c["check failed now"] += bool(q) and q["check"] != "1"
        if p and q and x != y: x, y = "", f"counts {'same' if p['counts'] == q['counts'] else (p['counts'], q['counts'])} joined {'alike' if p['top'] == q['top'] else 'otherwise'} volume {off(p['volume'], q['volume']):.1e} area {off(p['area'], q['area']):.1e} tolerance {'no greater' if all(v <= u for u, v in zip(p['tol'], q['tol'])) else (p['tol'], q['tol'])}"
        if w != "same": out.append((w, *k, x, "->", y))
    print(dict(c))
    for name, Z in (("before", A), ("now", B)):
        s = sorted(r["cpu"] if r["op"] else a.limit for r in Z.values()); n = len(s); print(f"{name:7} {n} operations, seconds: all {sum(s):.1f}, median {s[n // 2]:.4f}, greatest {s[-1]:.1f}; timeouts {sum(r['said'] == 'timeout' for r in Z.values())}, solved {sum(r['said'].startswith('solved') for r in Z.values())}" if n else f"{name}: nothing")
    slower = sorted(((B[k]["cpu"] - A[k]["cpu"], *k, A[k]["cpu"], B[k]["cpu"]) for k in set(A) & set(B) if B[k]["cpu"] > 1.2 * A[k]["cpu"] + 0.02), reverse=True); print("slower by a fifth and 0.02 s:", len(slower), *slower[:5])
    for l in sorted(out): print(*l)
p = argparse.ArgumentParser(); p.add_argument("cmd", choices=("build", "run", "table", "compare")); p.add_argument("what", nargs="*"); p.add_argument("--out", default="build/offset_count"); p.add_argument("--cxx", default=os.environ.get("CXX", "clang++")); p.add_argument("--name", default="records")
p.add_argument("--jobs", type=int, default=1); p.add_argument("--limit", type=float, default=120); a = p.parse_args(); os.makedirs(a.out, exist_ok=True); {"build": build, "run": run, "table": table, "compare": compare}[a.cmd](a)
