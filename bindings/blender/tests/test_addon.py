# Run inside Blender with the add-on installed (bindings/blender/README.md):
#     blender -b --python-exit-code 1 --python bindings/blender/tests/test_addon.py
# Known answers (volumes of rounded boxes and holes), refusals, saving and reading the .blend and STEP, random radii and
# edges, and Booleans that follow their tool (random boxes judged by inclusion and exclusion).
import json
import math
import os
import random
import tempfile

import bpy
from bl_ext.user_default import geonel_fillet as addon

W, D, H = 20.0, 20.0, 15.0
failed = []
count = 0


def check(ok, what):
    global count
    count += 1
    if not ok:
        failed.append(what)
        print("FAILED:", what)


def volume(mesh):
    v = mesh.vertices
    total = 0.0
    for p in mesh.polygons:
        a, b, c = (v[i].co for i in p.vertices)
        total += a.dot(b.cross(c)) / 6
    return total


def closed(mesh):
    """Each side of a triangle is run once each way."""
    sides = {}
    for p in mesh.polygons:
        q = list(p.vertices)
        for a, b in zip(q, q[1:] + q[:1]):
            sides[(a, b)] = sides.get((a, b), 0) + 1
    return all(n == 1 and sides.get((b, a)) == 1 for (a, b), n in sides.items())


def upright(base):
    return [n for n, e in base.edges.items() if abs(e.end[2] - e.begin[2]) > 1]


bpy.ops.wm.read_homefile(use_empty=True)
check(bpy.ops.geonel.add_box() == {"FINISHED"}, "add_box")
obj = bpy.context.active_object
base = addon.base_of(obj)
check(len(base.edges) == 12 and sorted(base.lines) == sorted(base.edges), "a box has 12 edges, each with its lines")
for n, pieces in base.lines.items():  # the number of a line is the number of the edge
    e = base.edges[n]
    ends = [p for piece in pieces for p in piece]
    check(all(min(math.dist(p, q) for q in ends) < 1e-4 for p in (e.begin, e.end)), f"the lines of edge {n} end where the edge does")
check(closed(obj.data), "the mesh of the box is closed")
check(abs(volume(obj.data) - W * D * H) < 1e-2, "the volume of the box")

# the four upright edges: (4 - pi) r^2 h is taken away
for e in upright(base):
    addon.toggle(obj, e)
for r in (1.0, 2.5, 6.0):
    obj.geonel.radius = r
    want = W * D * H - (4 - math.pi) * r * r * H
    check(obj.geonel.message == "", f"radius {r}: {obj.geonel.message}")
    check(closed(obj.data), f"radius {r}: closed")
    check(abs(volume(obj.data) - want) < want * 2e-3, f"radius {r}: volume {volume(obj.data)} for {want}")
    (shape,) = base.blend(addon.chosen(obj)[0], r)
    check(abs(shape.volume - want) < want * 1e-9, f"radius {r}: the B-rep volume {shape.volume} for {want}")

# too large: refused, what was seen stays
seen = volume(obj.data)
obj.geonel.radius = 50
check(obj.geonel.message != "", "radius 50 is refused")
check(volume(obj.data) == seen and obj.geonel.shown == 6.0, "a refusal leaves the mesh")
obj.geonel.radius = 2
check(obj.geonel.message == "", "a good radius after a refused one")

# radius 0 and no edge are the box again
obj.geonel.radius = 0
check(abs(volume(obj.data) - W * D * H) < 1e-2, "radius 0")
obj.geonel.radius = 2
for e in upright(base):
    addon.toggle(obj, e)
check(json.loads(obj.geonel.edges) == [] and abs(volume(obj.data) - W * D * H) < 1e-2, "all edges let go")

# random edges and radii: a rounded convex box only loses volume, more with a larger radius, and stays closed
random.seed(7)
answered = refused = 0
for trial in range(40):
    edges = random.sample(sorted(base.edges), random.randint(1, 6))
    obj.geonel.edges = json.dumps([base.key(e) for e in edges])
    last = W * D * H
    for r in sorted(random.uniform(0.2, 5.0) for _ in range(3)):
        obj.geonel.radius = r
        if obj.geonel.message:
            refused += 1
            continue
        answered += 1
        v = volume(obj.data)
        check(closed(obj.data) and v < last, f"trial {trial} edges {edges} radius {r}: volume {v} after {last}")
        last = v
print(f"random: {answered} answered, {refused} refused")
check(answered > 60, "most of the random ones are answered")

# a negative value cuts the edges off flat: four triangles of d*d/2 go
obj.geonel.edges = json.dumps([base.key(e) for e in upright(base)])
for d in (0.5, 2.0, 4.0):
    obj.geonel.radius = -d
    want = W * D * H - 2 * d * d * H
    check(obj.geonel.message == "" and closed(obj.data) and abs(volume(obj.data) - want) < 1e-2, f"chamfer {d}: {volume(obj.data)} for {want}")

# one step after another: the upright edges rounded, then the rim of the top, on what the first step left
obj.geonel.radius = 3
first = volume(obj.data)
check(addon.commit(obj), "commit")
step = addon.base_of(obj)
check(len(obj.geonel.steps) == 1 and addon.keys_of(obj) == [] and len(step.edges) == 24, "the next step is made on the rounded box")
check(abs(volume(obj.data) - first) < 1e-6, "a commit changes nothing that is seen")
rim = [n for n, e in step.edges.items() if abs(e.begin[2] - H) < 1e-6 and abs(e.end[2] - H) < 1e-6 and e.kind == "convex"]
check(len(rim) == 8, f"the rim of the top has 8 edges, not {len(rim)}")
obj.geonel.edges = json.dumps([step.key(e) for e in rim])
obj.geonel.radius = 1
check(obj.geonel.message == "" and closed(obj.data) and volume(obj.data) < first, f"the second step: {obj.geonel.message}")
check(sum(e.kind == "smooth" for e in addon.seen_of(obj).edges.values()) > 8, "where the rounds run into the faces the edges are smooth")
addon.drop(obj)
check(abs(volume(obj.data) - first) < 1e-6 and len(obj.geonel.steps) == 1, "drop lets go of the step being made only")
obj.geonel.steps.clear()
addon.drop(obj)

# STEP out and in, and the .blend saved and read again
obj.geonel.edges = json.dumps([base.key(e) for e in upright(base)])
obj.geonel.radius = 3
kept = volume(obj.data)
with tempfile.TemporaryDirectory() as tmp:
    step = os.path.join(tmp, "round.step")
    check(bpy.ops.geonel.export_step(filepath=step) == {"FINISHED"}, "export")
    check(bpy.ops.geonel.import_step(filepath=step) == {"FINISHED"}, "import")
    check(abs(volume(bpy.context.active_object.data) - kept) < kept * 1e-4, "the STEP read back has the same volume")
    check(len(addon.base_of(bpy.context.active_object).edges) == 24, "a box with four rounded edges has 24 edges")
    name = obj.name
    blend = os.path.join(tmp, "saved.blend")
    bpy.ops.wm.save_as_mainfile(filepath=blend)
    addon.core.forget()
    bpy.ops.wm.open_mainfile(filepath=blend)
    obj = bpy.data.objects[name]
    edges, lost = addon.chosen(obj)
    check(len(edges) == 4 and lost == 0, "the chosen edges are found again after reading the .blend")
    obj.geonel.radius = 3.5
    want = W * D * H - (4 - math.pi) * 3.5**2 * H
    check(abs(volume(obj.data) - want) < want * 2e-3, "rounding goes on after reading the .blend")

    # the done steps live in the file too
    addon.commit(obj)
    step = addon.base_of(obj)
    obj.geonel.edges = json.dumps([step.key(e) for e, edge in step.edges.items() if edge.kind == "convex" and abs(edge.begin[2] - H) < 1e-6 and abs(edge.end[2] - H) < 1e-6])
    obj.geonel.radius = -0.5
    kept = volume(obj.data)
    check(obj.geonel.message == "" and len(obj.geonel.steps) == 1, f"a chamfer on the rounded box: {obj.geonel.message}")
    bpy.ops.wm.save_as_mainfile(filepath=blend)
    addon.core.forget()
    bpy.ops.wm.open_mainfile(filepath=blend)
    obj = bpy.data.objects[name]
    addon.rebuild(obj)
    check(len(obj.geonel.steps) == 1 and abs(volume(obj.data) - kept) < 1e-4, "the steps are made again after reading the .blend")

# ---- Booleans: the step stays on the solid and goes after its tool
V, PI = W * D * H, math.pi


def fresh(kind="cylinder"):
    bpy.ops.wm.read_homefile(use_empty=True)
    bpy.ops.geonel.add_box()
    body = bpy.context.active_object
    getattr(bpy.ops.geonel, "add_" + kind)()
    return body, bpy.context.active_object


def move(tool, **what):
    for name, value in what.items():
        setattr(tool, name, value)
    bpy.context.view_layer.update()  # (the handler runs from here, as after a drag)


def boolean(body, tool, operation):
    for o in bpy.context.selected_objects:
        o.select_set(False)
    tool.select_set(True)
    body.select_set(True)
    bpy.context.view_layer.objects.active = body
    return bpy.ops.geonel.boolean(operation=operation)


def holds(body, want, what, tolerance=2e-3):
    got = volume(body.data)
    exact = addon.seen_of(body).volume
    notes = [s.note for s in body.geonel.steps]
    check(closed(body.data) and abs(got - want) <= max(want * tolerance, 1e-2) and abs(exact - want) <= want * 1e-4, f"{what}: mesh {got}, B-rep {exact}, for {want} {notes}")


hole = PI * 25 * H
for operation, want in (("DIFFERENCE", V - hole), ("UNION", V + PI * 25 * 15), ("INTERSECT", hole)):
    body, tool = fresh()
    check(boolean(body, tool, operation) == {"FINISHED"} and len(body.geonel.steps) == 1, f"{operation}: a step")
    check(tool.display_type == "WIRE" and tool.hide_render, f"{operation}: the tool is seen as wires")
    holds(body, want, operation)
    check(len(tool.data.polygons) == 0 and len(tool.data.edges) > 0, f"{operation}: the mesh of the tool is its edges")

# moved aside, half out, turned, scaled: the body goes after it
body, tool = fresh()
boolean(body, tool, "DIFFERENCE")
move(tool, location=(3, -2, 0))
holds(body, V - hole, "the hole moved")
check(max(math.hypot(v.co.x - 3, v.co.y + 2) < 5.01 for v in body.data.vertices), "the hole is where the tool is")
move(tool, location=(10, 0, 0))
holds(body, V - hole / 2, "half of the tool outside")
move(tool, location=(40, 0, 0))
holds(body, V, "the tool outside")
check(body.geonel.steps[0].note == "相手が本体に届いていません", "a tool that does not reach is told of, not refused")
move(tool, location=(0, 0, 0), scale=(1.5, 1.5, 1.0))
holds(body, V - hole * 2.25, "the tool scaled")
move(tool, scale=(1.5, 1.0, 1.0))
holds(body, V - hole * 1.5, "scaled along x only: an ellipse")
move(tool, scale=(1, 1, 1), rotation_euler=(0, math.pi / 2, 0), location=(-10, 0, 7.5))
holds(body, V - PI * 25 * 20, "turned on its side")
move(tool, rotation_euler=(0, 0, 0), location=(0, 0, 0), scale=(6, 6, 1))
check(body.geonel.steps[0].note.startswith("断られました"), "a tool that takes everything is refused")
holds(body, V, "a refused step is passed over")
move(tool, scale=(1, 1, 1))
check(body.geonel.steps[0].note == "", "and is made again")
holds(body, V - hole, "after the refusal")
# the body moves instead: what counts is where the two are to each other
move(body, location=(3, 0, 0))
holds(body, V - hole, "the body moved")
check(min(math.hypot(v.co.x + 3, v.co.y) for v in body.data.vertices) > 4.99, "the hole stays with the tool in space")

body, tool = fresh()
boolean(body, tool, "DIFFERENCE")
bpy.context.view_layer.objects.active = body
bpy.ops.geonel.step_remove(index=0)
check(len(tool.data.polygons) > 0 and tool.display_type == "TEXTURED" and not tool.hide_render, "a tool that is let go is a solid again")

# random boxes as tool: the volumes are known by inclusion and exclusion
body, tool = fresh("box")
tool.select_set(True)
boolean(body, tool, "DIFFERENCE")
random.seed(11)
answered = 0
for trial in range(60):
    operation = ("DIFFERENCE", "UNION", "INTERSECT")[trial % 3]
    at = [random.choice((0, random.uniform(-15, 15), random.choice((-20, -10, 10, 20)))) for _ in range(2)] + [random.choice((0, random.uniform(-12, 12), 15))]
    body.geonel.steps[0].operation = operation
    move(tool, location=at)
    common = 1.0
    for i, side in enumerate((W, D, H)):
        common *= max(0.0, side - abs(round(tool.location[i], 4)))  # (where Blender has it)
    want = {"DIFFERENCE": V - common, "UNION": 2 * V - common, "INTERSECT": common}[operation]
    if body.geonel.steps[0].note:
        print("refused:", trial, operation, at, want, body.geonel.steps[0].note)
        check(want < 1e-6 or common == 0, f"random {trial} {operation} {at}: {body.geonel.steps[0].note}")
        continue
    answered += 1
    holds(body, want, f"random {trial} {operation} {at}", 1e-5)
print(f"random Booleans: {answered} answered of 60")
check(answered > 30, "many random Booleans reach the body")

# the rim of the hole rounded after the Boolean, and the tool moved: the round goes with the hole
body, tool = fresh()
boolean(body, tool, "DIFFERENCE")
state = addon.base_of(body)
rim = [n for n, e in state.edges.items() if abs(e.middle[2] - H) < 1e-6 and e.kind == "convex" and math.hypot(e.middle[0], e.middle[1]) < 6]
check(len(rim) >= 1, "the rim of the hole is found")
for n in rim:
    addon.toggle(body, n)
check(all(k.of == tool.name for k in addon.keys_of(body)), "an edge the Boolean made is kept by its tool too")
body.geonel.radius = 1
rounded = volume(body.data)
check(body.geonel.message == "" and rounded < V - hole, f"the rim rounded: {body.geonel.message}")
addon.commit(body)
for at in ((3, 0, 0), (-4, 3, 0), (-4, 3, 2), (0, 0, 0)):
    move(tool, location=at)
    check(not body.geonel.steps[1].note and abs(volume(body.data) - rounded) < 0.5, f"the round goes with the hole to {at}: {volume(body.data)} {rounded} {body.geonel.steps[1].note}")
# the tool changed by its own step: the body follows
for n in [n for n, e in addon.base_of(tool).edges.items() if e.kind == "convex"]:
    addon.toggle(tool, n)
body.geonel.steps[1].enabled = False
before = volume(body.data)
tool.geonel.radius = -1  # (the ends of the tool are outside the body: nothing changes there)
holds(body, V - hole, "a chamfer on the ends of the tool")
addon.drop(tool)
move(tool, location=(0, 0, 10))
holds(body, V - PI * 25 * 10, "a blind hole")
addon.toggle(tool, next(n for n, e in addon.base_of(tool).edges.items() if e.kind == "convex" and e.middle[2] < 0))
tool.geonel.radius = -2
check(volume(body.data) > before, "the bottom of the blind hole is chamfered through the tool")
addon.drop(tool)

# the stack: earlier values, order, on and off
body, tool = fresh()
for n in upright(addon.base_of(body)):
    addon.toggle(body, n)
body.geonel.radius = 2
boolean(body, tool, "DIFFERENCE")  # (the step being made goes on the stack first)
check([s.kind for s in body.geonel.steps] == ["BLEND", "BOOLEAN"], "two steps")
corner = (4 - PI) * H
holds(body, V - corner * 4 - hole, "round, then hole")
body.geonel.steps[0].value = 4
holds(body, V - corner * 16 - hole, "an earlier value changed")
body.geonel.steps[0].enabled = False
holds(body, V - hole, "an earlier step off")
body.geonel.steps[0].enabled = True
check(bpy.ops.geonel.step_move(index=1, by=-1) == {"FINISHED"}, "move a step")
holds(body, V - corner * 16 - hole, "the other order")
check([s.kind for s in body.geonel.steps] == ["BOOLEAN", "BLEND"] and not body.geonel.steps[1].note, "the round still finds its edges")
name, tool_name = body.name, tool.name
with tempfile.TemporaryDirectory() as tmp:
    blend = os.path.join(tmp, "stack.blend")
    bpy.ops.wm.save_as_mainfile(filepath=blend)
    addon.core.forget()
    bpy.ops.wm.open_mainfile(filepath=blend)
    body, tool = bpy.data.objects[name], bpy.data.objects[tool_name]
    move(tool, location=(2, 0, 0))
    holds(body, V - corner * 16 - hole, "after reading the .blend it still follows")
    step = os.path.join(tmp, "stack.step")
    bpy.context.view_layer.objects.active = body
    body.select_set(True)
    tool.select_set(False)
    check(bpy.ops.geonel.export_step(filepath=step) == {"FINISHED"}, "export the stack")
    bpy.ops.geonel.import_step(filepath=step)
    check(abs(addon.base_of(bpy.context.active_object).volume - (V - corner * 16 - hole)) < 1e-2, "the STEP holds what is seen")
# two that take each other, and a tool that is deleted
try:
    boolean(tool, body, "UNION")
    check(False, "a circle is refused")
except RuntimeError:
    check(len(tool.geonel.steps) == 0, "a circle is refused")
for o in bpy.context.selected_objects:
    o.select_set(False)
tool.select_set(True)
bpy.ops.object.delete()
addon.rebuild(body)
check(body.geonel.steps[0].note != "", "a deleted tool is told of")
holds(body, V - corner * 16, "without its tool the step is passed over")

print(f"{count} checks, {len(failed)} failed")
assert not failed
