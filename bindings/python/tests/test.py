"""test.py <samples folder> - the package as installed: the answers, the refusals, the wrong arguments, the life of shapes,
every command's arguments, threads and fork."""
import copy
import gc
import math
import os
import pathlib
import pickle
import sys
import threading

import geonel as gn
from geonel import _native, _shape

samples = pathlib.Path(sys.argv[1])
n = bad = 0


def ok(c, what):
    global n, bad
    n += 1
    if not c:
        bad += 1
        print("FAILED", what)


def raises(kind, f, what):
    try:
        f()
    except kind:
        return ok(True, what)
    except Exception as e:  # noqa: BLE001
        return ok(False, f"{what}: {type(e).__name__}: {e}")
    ok(False, f"{what}: nothing was raised")


def near(x, y, e=1e-9):
    return abs(x - y) <= e * max(abs(x), abs(y))


def count():
    return _native.call(lambda: _native.lib.geonel_count())


_native.lib.geonel_count.restype = __import__("ctypes").c_int
step = lambda name: samples / "geonel" / f"rhino8_{name}.step"  # noqa: E731
box, ball = step("box_mm"), step("ball_mm")

# the six calls: the volume of docs/USAGE.md and the identities of the ball of radius 3 at a corner of a box of 10
r = {op: gn.boolean(box, ball, op) for op in ("union", "intersection", "difference")}
ok(all(x.ok and x.step.startswith(b"ISO-10303-21") for x in r.values()), "boolean")
ok(near(r["difference"].volume, 916.224196) and r["difference"].faces == 8, "difference: docs/USAGE.md")
ok(near(r["union"].volume + r["intersection"].volume, 1000 + 36 * math.pi), "union + intersection")
ok(gn.boolean(box.read_bytes(), str(ball), "difference").volume == r["difference"].volume, "bytes, str and Path give the same")
again = gn.boolean(r["difference"].step, ball, "intersection")
ok(again.ok and again.empty and again.step == b"", "a result given back; empty")
u = gn.many("union", [box, ball])
ok(u.ok and u.solids == 1 and near(u.volume, r["union"].volume), "many")
s = gn.split(step("cut_box"), step("cut_plane"))
ok(s.ok and len(s.parts) == 2 and near(s.parts[0]["volume"] + s.parts[1]["volume"], s.a[0]["volume"]), "split")
e = gn.edges(box)
ok(e.ok and len(e.edges) == 12, "edges")
ok(gn.fillet(box, radius=1, edges=[e.edges[0]["edge"]]).faces == 7, "fillet one edge")
ok(gn.chamfer(box, edges=[{"edge": 0, "distance": 1}]).faces == 7, "chamfer with its own distance")
too = gn.fillet(box, radius=200, all=True)
ok(not too.ok and too.kind and too.why and too.step == b"", "a fillet too large is refused, not raised")
broken = gn.boolean(b"not a file", ball, "union")
ok(not broken.ok and broken.why and not broken.step, "a broken file is refused")
raises(ValueError, lambda: too.save("never.step"), "nothing to save")
raises(TypeError, lambda: gn.boolean(box, ball, "xor"), "a wrong op")
raises(TypeError, lambda: gn.boolean(r["union"].step.decode(), ball, "union"), "the content as str")
raises(FileNotFoundError, lambda: gn.edges("no_such.step"), "no such file")
raises(TypeError, lambda: gn.fillet(box, radius=1), "which edges")
raises(TypeError, lambda: gn.fillet(box, all=True), "no radius")

# the commands
b = gn.cad.box(width=20, depth=20, height=10).shape
ok(b.kind == "solid" and near(b.volume, 4000) and b.face_count == 6 and b.closed, "box")
ok(tuple(b.box().max) == (20, 20, 10) and near(b.area(), 1600), "box(), area()")
top = next(f for f in b.faces() if f.normal[2] > 0.9)
cup = gn.cad.shell(faces=b.face(top.face), thickness=1)
ok(cup.ok and near(cup.shape.volume, 4000 - 18 * 18 * 9), "shell")
ok(near(gn.cad.volume(shapes=cup.shapes).values["volume"], cup.shape.volume), "volume")
ok(gn.cad.fillet_edge(edges=b.edge(near=(0, 0, 5)), radius=2).shape.face_count == 7, "fillet_edge by a point")
ok(len(b.edges()) == 12 and b.edges()[0].kind == "convex", "edges()")
m = b.mesh()
ok(len(m.triangles) == 36 and len(m.faces) == 12 and len(m.positions) == len(m.normals), "mesh()")
ok(gn.cad.line(from_=(0, 0, 0), to=[10, 0, 0]).shape.length == 10, "from_")
rail = gn.cad.interp_crv(points=[(0, 0, 0), (0, 0, 20), (10, 0, 30)]).shape
pipe = gn.cad.sweep1(rail=rail, sections=gn.cad.circle(radius=2).shape)
ok(pipe.ok and pipe.shape.volume > 0, "sweep1")
no = gn.cad.fillet_edge(edges=b.edge(0), radius=200)
ok(not no.ok and no.why and not no.shapes, "a refusal is an answer")
raises(gn.Refused, lambda: no.shape, "shape of a refusal")
raises(TypeError, lambda: gn.cad.box(width="20"), "a text for a number")
raises(TypeError, lambda: gn.cad.box(width=float("nan")), "nan")
raises(TypeError, lambda: gn.cad.volume(shapes=10000), "a number for a shape")
raises(TypeError, lambda: gn.cad.fillet_edge(edges={"shape": 1, "edge": 0}), "a number in a ref")
raises(TypeError, lambda: gn.cad.circle(1), "arguments are by name")

# files of the shapes
back = gn.cad.open(b.to_step())
ok(back.ok and near(back.shape.volume, 4000), "to_step and open")
for ext in ("stl", "obj"):
    data = getattr(b, f"to_{ext}")()
    q = gn.cad.import_mesh(data, ext)
    ok(q.ok and q.shape.kind == "mesh", ext)
b.save("saved.stp")
ok(gn.cad.open("saved.stp").shape.face_count == 6, "save and open a path")
os.remove("saved.stp")
raises(TypeError, lambda: b.save("x.txt"), "another ending")
ok(not gn.cad.open(b"nonsense").ok, "open nonsense")

# the life of shapes
gn.close()
ok(count() == 0, "close() lets go of everything")
raises(TypeError, lambda: b.area(), "a shape that was deleted")
with gn.cad.box().shape as q:
    ok(count() == 1, "one")
ok(count() == 0, "with")
q = gn.cad.box().shape
q.delete()
q.delete()
ok(count() == 0, "delete twice")
gn.cad.box()
gc.collect()
ok(count() == 0, "what nobody holds is let go of")
q = gn.cad.box().shape
ok(copy.copy(q) is q, "copy")
raises(TypeError, lambda: pickle.dumps(q), "pickle")

# every command: its function hands each argument over under the name of the table
seen = []
real = _shape.run
names = [x for x in dir(gn.cad) if not x.startswith("_")]
_shape.run = None  # type: ignore[assignment]
gn.cad.run = lambda command, kinds, args: seen.append((command, kinds, args))  # type: ignore[assignment]
import inspect  # noqa: E402

commands = 0
for name in names:
    f = getattr(gn.cad, name)
    if not inspect.isfunction(f) or f.__module__ != "geonel.cad":
        continue
    params = list(inspect.signature(f).parameters)
    marks = {p: object() for p in params}
    f(**marks)
    command, kinds, args = seen[-1]
    ok(list(args.values()) == [marks[p] for p in params] and list(args) == list(kinds), f"arguments of {name}")
    commands += 1
gn.cad.run = _shape.run = real
ok(commands == 318, f"{commands} commands")

# many threads at once: the same answers, nothing mixed
wrong = []


def work(k):
    for _ in range(20):
        s = gn.cad.box(width=k, depth=1, height=1).shape
        v = gn.boolean(box, ball, "difference")
        if not near(s.volume, k) or not near(v.volume, 916.224196):
            wrong.append((k, s.volume, v.volume))


ts = [threading.Thread(target=work, args=(k,)) for k in range(1, 9)]
[t.start() for t in ts]
[t.join() for t in ts]
ok(not wrong, f"threads: {wrong[:3]}")
# a thread with little stack
threading.stack_size(128 * 1024)
out = []
t = threading.Thread(target=lambda: out.append(gn.fillet(step("box_mm"), radius=1, all=True).faces))
t.start()
t.join()
threading.stack_size(0)
ok(out == [26], "called from a thread of 128 KB")
# a child that was forked
if hasattr(os, "fork"):
    pid = os.fork()
    if pid == 0:
        os._exit(0 if near(gn.boolean(box, ball, "difference").volume, 916.224196) and q.area() > 0 else 1)
    ok(os.waitpid(pid, 0)[1] == 0, "after fork")

print(f"test: {n} checks, {bad} failed")
sys.exit(1 if bad else 0)
