"""Who is right? No kernel is taken for the truth. For one problem, in this order:

  0 (triangles.py, where OCCT is there) an operand has another volume by one kernel than by its triangles, and by a kernel of another
    family it has not: that kernel misread it. Its answer counts for nothing in step 2, and is wrong if what the others settle on is
    another                                               basis "reading"
  1 a formula tells the volume                            basis "formula"
  2 two kernels of different families agree               basis "agree" (volumes within TIGHT of the operands), "near" (within LOOSE)
  3 random points: in the result exactly where the operands say so. Whether a point lies in an operand is asked of every
    kernel; where they do not all agree, the winding number of the triangles tells it (triangles.py), and without those the point does not
    count: a kernel that misreads an operand would hide its own error. For a cut, the side of the surface is computed (sheets.py)
      FEW or more points wrong          -> wrong
      at most one, and the points would have shown the difference to the other answers
      (or: one answer alone, and what they cannot see is less than SOLO of the operands)   -> right, basis "points"
  4 else undecided
OCCT makes the triangles: a file that OCCT misreads is not found by them.
  after these: the file of the answer, read by OCCT, is not the solid the kernel told of (reads.py) -> misread, whatever it was but wrong.
    Records from before 2026-12-29 do not have it: there `right` says nothing about the file
Verdicts: right | wrong | undecided | misread, for each kernel that gave an answer (status solved or empty)."""
import random
from . import sheets

TIGHT, LOOSE, FEW, POWER, SOLO = 1e-4, 1e-3, 5, 10, 1e-2


def signature(p, r): return sorted(r.get("part_volumes") or []) if p["kind"] == "split" else [r.get("volume") or 0.0]
def far(a, b, scale): return max((abs(x - y) for x, y in zip(a, b)), default=0.0) / scale if len(a) == len(b) else 1.0


def scale_of(p, R):
    """the volumes of the operands together, the middle one of what the kernels read"""
    v = sorted(sum(x for x in r["input_volumes"] if x) for r in R.values() if r.get("input_volumes")); return v[len(v) // 2] if v else 0.0


def groups(sig, scale, eps):
    """answers that lie within eps of the first of their group"""
    g = []
    for k in sorted(sig, key=lambda k: (len(sig[k]), sig[k])):
        for h in g:
            if far(sig[h[0]], sig[k], scale) <= eps: h.append(k); break
        else: g.append([k])
    return g


def reads_differ(R):
    """do the kernels tell different volumes of an operand"""
    L = [r["input_volumes"] for r in R.values() if r.get("input_volumes") and all(r["input_volumes"])]; return any(max(v) - min(v) > TIGHT * max(v) for v in zip(*L))


def misread(R, family, T):
    """step 0. T: for each operand {volume, slack} of its triangles. -> {kernel: why}"""
    if not T or any("volume" not in t for t in T): return {}
    off = {}; good = set()
    for k, r in R.items():
        v = r.get("input_volumes")
        if not v or len(v) != len(T) or not all(v): continue
        bad = [i for i, t in enumerate(T) if abs(v[i] - t["volume"]) > t["slack"] + TIGHT * t["volume"]]
        if bad: off[k] = "入力 %d の体積が %.6g m3 で、三角形にすると %.6g m3（± %.1g）" % (bad[0] + 1, v[bad[0]], T[bad[0]]["volume"], T[bad[0]]["slack"])
        else: good.add(family[k])
    return {k: w for k, w in off.items() if good - {family[k]}}


def filed(R, V):
    """the last step: no answer is right whose file is another solid"""
    return {k: dict(v, verdict="misread", was=v["verdict"], why="STEP を OCCT で読むと別物（%s）" % R[k]["reads"]) if v["verdict"] != "wrong" and R[k].get("reads", "ok") != "ok" else v for k, v in V.items()}


def first(p, R, family, off={}):
    """steps 1 and 2. R: {kernel: result}, family: {kernel: family}, off: what misread() tells. -> ({kernel: verdict record}, does it need points)"""
    A = {k: r for k, r in R.items() if r["status"] in ("solved", "empty")}; s = scale_of(p, R)
    if not A: return {}, False
    if not s > 0: return {k: dict(verdict="undecided", basis="none", why="入力の体積が分からない") for k in A}, False
    sig = {k: signature(p, r) for k, r in A.items()}; e = p.get("expected"); counts = {k: r.get("solids") for k, r in A.items()}
    if e:
        want = sorted(e["parts"]) if e.get("parts") else [e["volume"]]
        return {k: dict(verdict="right" if far(want, sig[k], s) <= TIGHT else "wrong", basis="formula", off=far(want, sig[k], s), count_differs=e.get("solids") is not None and counts[k] != e["solids"]) for k in A}, False
    for eps, basis in ((TIGHT, "agree"), (LOOSE, "near")):
        g = groups(sig, s, eps)
        if len(g) == 1 and len({family[k] for k in A}) > 1:
            return {k: dict(verdict="right", basis=basis, off=max(far(sig[k], sig[o], s) for o in A), count_differs=len(set(counts.values())) > 1) for k in A}, False
    B = [k for k in A if k not in off]
    if len(B) < len(A) and len({family[k] for k in B}) > 1 and len(groups({k: sig[k] for k in B}, s, TIGHT)) == 1:
        o = B[0]; return {k: dict(verdict="right", basis="agree", off=far(sig[k], sig[o], s)) if far(sig[k], sig[o], s) <= TIGHT else dict(verdict="wrong", basis="reading", off=far(sig[k], sig[o], s), why=off[k]) for k in A}, False
    return {k: dict(verdict="undecided", basis="none", off=max((far(sig[k], sig[o], s) for o in A if o != k), default=None)) for k in A}, True


def silent(p, R, V):
    """the kernels that gave nothing back where a right answer is: nothing (or, for a difference, A as it was)"""
    s = scale_of(p, R); right = [k for k, v in V.items() if v["verdict"] == "right"]
    if not right or p["kind"] == "split" or not s: return []
    r = R[right[0]]; v = r.get("volume") or 0.0; na = len(p["boxes_a"]); a = sum(x for x in r["input_volumes"][:na] if x)
    if not (abs(v) <= 1e-6 * s or p["op"] == "difference" and abs(v - a) <= 1e-6 * s): return []
    return [k for k, q in R.items() if q["status"] == "refused" and q.get("nothing")]


def regions(p):
    """where the points are thrown: all round the operands, and where a and b may meet. [(box, volume)]"""
    join = lambda l: [min(b[i] for b in l) for i in range(3)] + [max(b[i] for b in l) for i in range(3, 6)]
    def wide(b): d = max(b[i + 3] - b[i] for i in range(3)) * .02; return [x - d for x in b[:3]] + [x + d for x in b[3:]]
    vol = lambda b: (b[3] - b[0]) * (b[4] - b[1]) * (b[5] - b[2]); a, b = join(p["boxes_a"]), p["boxes_b"]
    if not b: return [(wide(a), vol(wide(a)))]
    b = join(b); whole = wide(join([a, b])); m = [max(a[i], b[i]) for i in range(3)] + [min(a[i], b[i]) for i in range(3, 6)]
    return [(whole, vol(whole))] + ([(m, vol(m))] if all(m[i + 3] > m[i] for i in range(3)) else [])


def points(p, n):
    """n points in each region -> [(x, y, z)]"""
    g = random.Random(p["id"]); V = regions(p); return [tuple(g.uniform(b[i], b[i + 3]) for i in range(3)) for _ in range(n) for b, _ in V]  # (in turn: a kernel that is slow answers the first ones)


def inside(p, fa, fb):
    """is a point in the result, by the flags of the operands (for a cut: is it in the solid)"""
    if p["kind"] == "split": return fa[0]
    a, b = any(fa), any(fb)
    if p["op"] == "union": return a or b
    return a and b if p["op"] == "intersection" else a and not b


def by_points(p, R, C, pts, turns=None):
    """step 3. C: {kernel: answer of classify}. turns(points): for each operand a string of 0 1 ?, by its triangles, or None. -> {kernel: verdict record}"""
    A = {k: r for k, r in R.items() if r["status"] in ("solved", "empty")}; s = scale_of(p, R); na = len(p["boxes_a"]); full = len(pts); nin = na + (0 if p["kind"] == "split" else len(p["boxes_b"]))
    told = [c["inputs"] for c in C.values() if c.get("status") == "ok" and len(c["inputs"]) == nin and all(len(x) == full for x in c["inputs"])]
    none = lambda why, **k: dict(verdict="undecided", basis="points", why=why, **k)
    if not told: return {k: none("どのカーネルも点の内外を答えない") for k in A}
    truth = []; votes = 0; split = []
    for i in range(full):
        f = {tuple(x[i] for x in t) for t in told}; f = {x for x in f if "?" not in x}; votes += bool(f); votes_here = len(f); f = f.pop() if len(f) == 1 else None
        if f is None and votes_here > 1: split.append(i)
        truth.append(None if f is None else inside(p, [x == "1" for x in f[:na]], [x == "1" for x in f[na:]]))
    M = turns([pts[i] for i in split]) if split and turns else None
    if M and len(M) == nin and all(len(x) == len(split) for x in M):
        for n, i in enumerate(split):
            if all(x[n] != "?" for x in M): truth[i] = inside(p, [x[n] == "1" for x in M[:na]], [x[n] == "1" for x in M[na:]])
    used = sum(t is not None for t in truth); nr = len(regions(p))
    if used < .9 * votes or used < 100: return {k: none("入力の内外がカーネルで割れる点が多い（%d%%）" % round(100 - 100 * used / max(votes, 1)), points=used) for k in A}
    side = [sheets.side(p["sheet"], x) if t else 0 for x, t in zip(pts, truth)] if p.get("sheet") else None; bad = {}; seen = {}; first_bad = {}
    for k in A:
        c = C.get(k) or {}; parts = c.get("parts")
        if parts is None or any(len(x) != full for x in parts): continue
        w = heard = 0; at = [set() for _ in parts]
        for i, t in enumerate(truth):
            if t is None: continue
            inn = [j for j, x in enumerate(parts) if x[i] == "1"]
            if any(x[i] == "?" for x in parts): continue
            heard += 1
            if (len(inn) == 1 if p["kind"] == "split" and t else bool(inn)) != t: w += 1; first_bad.setdefault(k, w and pts[i])
            elif side and t and side[i]: at[inn[0]].add((side[i], i))
        if side:
            for q in at: m = sum(x[0] > 0 for x in q); w += min(m, len(q) - m)  # (a part lies on one side: the lesser lot is wrong)
        bad[k] = w; seen[k] = heard
    sig = {k: signature(p, r) for k, r in A.items()}; V = regions(p)[0][1]; out = {}
    for k in A:
        if k not in bad: out[k] = none("結果の内外を点で聞けない"); continue
        w = bad[k]; used = seen[k]; n = max(used // nr, 1); q = dict(basis="points", points=used, points_wrong=w); others = [o for o in A if o != k and far(sig[o], sig[k], s) > TIGHT]
        if w >= FEW: out[k] = dict(q, verdict="wrong", why="点 %d 個のうち %d 個で、入力の内外から決まる答えと違う" % (used, w), example=first_bad.get(k)); continue
        if w > 1: out[k] = dict(q, verdict="undecided", why="合わない点が %d 個で、決めるには少ない" % w); continue
        if others:
            gap = min(far(sig[o], sig[k], s) if len(sig[o]) == len(sig[k]) else min(sig[o] + sig[k]) / s for o in others)
            if all(bad.get(o, 0) >= 2 * FEW or far(sig[o], sig[k], s) <= LOOSE for o in others) or n * gap * s / V >= POWER: out[k] = dict(q, verdict="right", why="点 %d 個が全部合う" % used if not w else "点 %d 個のうち 1 個だけ合わない" % used)
            else: out[k] = dict(q, verdict="undecided", why="答えの差（%.1e）が、点 %d 個で見えるより小さい" % (gap, used))
        else:
            see = 3 * V / n / s; out[k] = dict(q, verdict="right" if see <= SOLO else "undecided", resolution=see, why="点 %d 個が合う。見えない誤りは入力の体積の %.1e まで" % (used, see))
    return out
