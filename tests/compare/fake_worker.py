"""A kernel for the tests: solids are axis-aligned boxes in a JSON file ([[x0, y0, z0, x1, y1, z1], ...], metres), and the answers
are worked out on the grid of their planes. The mode (argv) makes it wrong, slow, fall over ... for the operation `union`."""
import itertools, json, os, sys, time
mode = sys.argv[1]


def say(o): print(json.dumps(o), flush=True)
def holds(b, p): return all(b[i] < p[i] < b[i + 3] for i in range(3))
def inside(op, A, B, p):
    a, b = any(holds(x, p) for x in A), any(holds(x, p) for x in B); return a or b if op == "union" else a and b if op == "intersection" else a and not b


def volume(op, A, B):
    c = [sorted({b[j] for b in A + B for j in (i, i + 3)}) for i in range(3)]; v = 0
    for q in itertools.product(*[list(zip(x, x[1:])) for x in c]):
        if inside(op, A, B, [(l + h) / 2 for l, h in q]): v += (q[0][1] - q[0][0]) * (q[1][1] - q[1][0]) * (q[2][1] - q[2][0])
    return v


for l in sys.stdin:
    q = json.loads(l); i = q["id"]
    if q["cmd"] == "hello": say(dict(id=i, done=True, kinds=["bool"], version="fake 1")); continue
    if mode == "lost" and q["op"] == "union" and not os.path.exists(q["a"][0] + ".seen"): open(q["a"][0] + ".seen", "w").close(); os._exit(9)  # (once, before it says anything)
    say(dict(id=i, phase="read")); A, B = ([b for p in q[s] for b in json.load(open(p))] for s in "ab"); bad = q["op"] == "union"; vol = lambda b: (b[3] - b[0]) * (b[4] - b[1]) * (b[5] - b[2]); r = dict(read_ms=.1, input_volumes=[vol(b) for b in A + B])
    say(dict(r, id=i, phase="op" if q["cmd"] == "run" else "points"))
    if q["cmd"] == "classify":
        P = [[float(x) for x in l.split()] for l in open(q["points"])]; f = lambda g: "".join("1" if g(p) else "0" for p in P)
        part = (lambda p: inside("intersection" if mode == "wrong" and bad else q["op"], A, B, p)); say(dict(id=i, done=True, status="ok", inputs=[f(lambda p, b=b: holds(b, p)) for b in A + B], parts=[f(part)])); continue
    if bad and mode == "hang": time.sleep(60)
    if bad and mode == "crash": os._exit(7)
    if bad and mode == "refuse": say(dict(r, id=i, done=True, status="refused", why="<img src=x onerror=alert(1)>")); continue
    if mode == "file" and bad: open(q["out"], "w").close()
    v = volume("intersection" if mode == "wrong" and bad else q["op"], A, B)
    say(dict(r, id=i, done=True, status="solved" if v else "empty", closed=True, volume=v, part_volumes=[v] if v else [], solids=int(v > 0), faces=6, first_ms=2.0, op_ms=1.0, op_all=[1.0], checked_ms=1.5, write_ms=.1))
