# Run inside Blender with the add-on installed (bindings/blender/README.md):
#     blender -b --python-exit-code 1 --python bindings/blender/tests/test_addon.py
# Known answers (volumes of rounded boxes and holes), refusals, saving and reading the .blend and STEP, random radii and
# edges, Booleans that follow their tool (random boxes judged by inclusion and exclusion), sweeps along Blender curves
# (the curves judged by what Blender draws of them), lofts and solids of revolution (volumes of frusta and rings), push and pull of faces.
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

# ---- sweeps along Blender curves: made again when the curves change
from mathutils import Vector


def select(*objs, active=None):
    for o in bpy.context.selected_objects:
        o.select_set(False)
    for o in objs:
        o.select_set(True)
    bpy.context.view_layer.objects.active = active or objs[-1]


def curve(kind, points, cyclic=False, **what):
    data = bpy.data.curves.new("c", "CURVE")
    data.dimensions = "3D"
    spline = data.splines.new(kind)
    if kind == "BEZIER":
        spline.bezier_points.add(len(points) - 1)
        for p, co in zip(spline.bezier_points, points):
            p.handle_left_type = p.handle_right_type = "VECTOR"
            p.co = co
    else:
        spline.points.add(len(points) - 1)
        for p, co in zip(spline.points, points):
            p.co = (*co, 1)
    spline.use_cyclic_u = cyclic
    for name, value in what.items():
        setattr(spline, name, value)
    o = bpy.data.objects.new("c", data)
    bpy.context.collection.objects.link(o)
    bpy.context.view_layer.update()
    return o


def primitive(name, **what):
    getattr(bpy.ops.curve, "primitive_" + name + "_add")(**what)
    return bpy.context.active_object


def sweep(*curves):
    select(*curves)
    check(bpy.ops.geonel.sweep() == {"FINISHED"}, "sweep")
    return bpy.context.active_object


def without_endpoint(o):
    o.data.splines[0].use_endpoint_u = False
    return o


def far_from_drawn(o):
    """How far what Blender draws of the curve is from the curve geonel is given (the judge: Blender's own evaluation)."""
    shape = addon.core.curve_of(addon.curve_spec(o))
    lines = addon.core.edge_lines(shape)
    pieces = [p for v in lines.values() for p in v]
    drawn = addon.through(o, False)[1]
    return max(addon.core._near_pieces(p, pieces) for p in drawn), shape.length


bpy.ops.wm.read_homefile(use_empty=True)
for name, make in (("bezier circle", lambda: primitive("bezier_circle", radius=5)), ("bezier", lambda: primitive("bezier_curve", radius=5)),
                   ("nurbs circle", lambda: primitive("nurbs_circle", radius=5)), ("nurbs curve", lambda: primitive("nurbs_curve", radius=5)),
                   ("path", lambda: primitive("nurbs_path", radius=5)),
                   ("uniform", lambda: curve("NURBS", [(0, 0, 0), (5, 0, 5), (10, 0, 0), (15, 3, 5), (20, 0, 0)], order_u=4)),
                   ("clamped", lambda: curve("NURBS", [(0, 0, 0), (5, 0, 5), (10, 0, 0), (15, 3, 5), (20, 0, 0)], order_u=3, use_endpoint_u=True)),
                   ("circle without endpoint", lambda: without_endpoint(primitive("nurbs_circle", radius=5))),
                   ("closed with endpoint", lambda: curve("NURBS", [(5, 0, 0), (0, 5, 0), (-5, 0, 0), (0, -5, 0), (3, -3, 1)], cyclic=True, order_u=4, use_endpoint_u=True)),
                   ("closed nurbs", lambda: curve("NURBS", [(5, 0, 0), (0, 5, 0), (-5, 0, 0), (0, -5, 0), (3, -3, 1)], cyclic=True, order_u=4))):
    o = make()
    o.data.resolution_u = 48
    o.data.splines[0].resolution_u = 48
    bpy.context.view_layer.update()
    far, length = far_from_drawn(o)
    spec = addon.curve_spec(o)
    # (the other way round: no longer than what is drawn either)
    mesh = o.to_mesh()
    drawn = sum((mesh.vertices[e.vertices[0]].co - mesh.vertices[e.vertices[1]].co).length for e in mesh.edges)
    o.to_mesh_clear()
    check(abs(length - drawn) < 5e-3 * drawn, f"{name}: geonel's curve is {length} long, what is drawn {drawn}")
    print(f"curve {name}: {spec[0]}, off by {far:.2e} on a length of {length:.1f}")
    check((spec[0] != "through" or name == "closed with endpoint") and far < 3e-3 * length, f"{name} is the curve Blender draws: {spec[0]} {far}")

bpy.ops.wm.read_homefile(use_empty=True)
rail = curve("POLY", [(0, 0, 0), (0, 0, 20)])
circle = primitive("bezier_circle", radius=2)
s = sweep(rail, circle)
area = abs(addon.core.curve_of(addon.curve_spec(circle)).length) ** 2 / (4 * PI)  # (a Bezier circle is a circle to 3e-4)
check(abs(s.geonel.shown) == 0 and s.geonel.source and abs(addon.seen_of(s).volume - PI * 4 * 20) < PI * 4 * 20 * 2e-3, f"a circle swept up: {addon.seen_of(s).volume}")
check(closed(s.data), "the sweep is closed")
square = curve("POLY", [(-2, -2, 0), (2, -2, 0), (2, 2, 0), (-2, 2, 0)], cyclic=True)
s = sweep(rail, square)
check(abs(volume(s.data) - 320) < 1e-2, f"a square swept up: {volume(s.data)}")
# the curves edited and moved: the solid goes after them
rail.data.splines[0].points[1].co = (0, 0, 30, 1)
rail.data.update_tag()
bpy.context.view_layer.update()
check(abs(volume(s.data) - 480) < 1e-2, f"the rail made longer: {volume(s.data)}")
square.scale = (2, 1, 1)
bpy.context.view_layer.update()
check(abs(volume(s.data) - 960) < 1e-2, f"the section scaled: {volume(s.data)}")
# rounded, then the rail changed: the round stays on its edges
for n, e in addon.base_of(s).edges.items():
    if abs(e.end[2] - e.begin[2]) > 1:
        addon.toggle(s, n)
s.geonel.radius = 1
addon.commit(s)
want = 960 - (4 - PI) * 30
check(abs(volume(s.data) - want) < want * 2e-3, f"the sweep rounded: {volume(s.data)} for {want}")
rail.data.splines[0].points[1].co = (0, 0, 25, 1)
rail.data.update_tag()
bpy.context.view_layer.update()
want = (32 - (4 - PI)) * 25
check(abs(volume(s.data) - want) < want * 2e-3 and not s.geonel.steps[0].note, f"the round follows the rail: {volume(s.data)} for {want} {s.geonel.steps[0].note}")
# a section along the rail cannot be swept: the last solid stays and it is told
kept = volume(s.data)
square.scale = (1, 1, 1)
square.rotation_euler = (PI / 2, 0, 0)
bpy.context.view_layer.update()
check(s.geonel.source_note.startswith("断られました") and abs(volume(s.data) - kept) < 1e-6, f"refused sweep: {s.geonel.source_note}")
square.rotation_euler = (0, 0, 0)
bpy.context.view_layer.update()
check(s.geonel.source_note == "", "and made again")

# pipe, two rails, an open section, a Boolean with a sweep as its tool, the .blend
bpy.ops.wm.read_homefile(use_empty=True)
rail = curve("POLY", [(0, 0, 0), (0, 0, 20)])
p = sweep(rail)
check(abs(addon.seen_of(p).volume - PI * 20) < 1e-3, f"pipe: {addon.seen_of(p).volume}")
p.geonel.pipe_radius = 3
check(abs(addon.seen_of(p).volume - PI * 9 * 20) < 1e-2, "the radius of the pipe")
bpy.ops.geonel.add_box()
body = bpy.context.active_object
boolean(body, p, "DIFFERENCE")
holds(body, V - PI * 9 * H, "a pipe taken from a box")
p.geonel.pipe_radius = 2
bpy.context.view_layer.update()
holds(body, V - PI * 4 * H, "the Boolean goes after the pipe")
rail.location = (5, 0, 0)
bpy.context.view_layer.update()
holds(body, V - PI * 4 * H, "and after its rail")
check(min(math.hypot(v.co.x - 5, v.co.y) for v in body.data.vertices) < 2.01, "the hole is at the rail")
a = curve("POLY", [(-3, 30, 0), (-6, 30, 20)])
b = curve("POLY", [(3, 30, 0), (6, 30, 20)])
ring = primitive("nurbs_circle", radius=3, location=(0, 30, 0))
two = sweep(a, b, ring)
want = PI * 9 * 20 * (1 + 2 + 4) / 3  # (a cone from radius 3 to 6)
check(abs(addon.seen_of(two).volume - want) < want * 1e-3, f"two rails: {addon.seen_of(two).volume} for {want}")
arc = curve("BEZIER", [(-3, 0, 0), (0, 3, 0), (3, 0, 0)])
up = curve("POLY", [(0, 0, 0), (0, 0, 20)])
sheet = sweep(up, arc)
check(addon.seen_of(sheet).shapes[0].kind == "sheet" and len(sheet.data.polygons) > 0, "an open section gives a surface")
name, rail_name = p.name, rail.name
with tempfile.TemporaryDirectory() as tmp:
    blend = os.path.join(tmp, "sweep.blend")
    bpy.ops.wm.save_as_mainfile(filepath=blend)
    addon.core.forget()
    bpy.ops.wm.open_mainfile(filepath=blend)
    p, rail = bpy.data.objects[name], bpy.data.objects[rail_name]
    rail.data.splines[0].points[1].co = (0, 0, 40, 1)
    rail.data.update_tag()
    bpy.context.view_layer.update()
    check(abs(addon.seen_of(p).volume - PI * 4 * 40) < 1e-2, f"after reading the .blend the pipe still follows: {addon.seen_of(p).volume}")

# ---- lofts and solids of revolution


def ring(z, r, x=0.0):
    return primitive("nurbs_circle", radius=r, location=(x, 0, z))


def made(operator, *curves):
    select(*curves)
    check(getattr(bpy.ops.geonel, operator)() == {"FINISHED"}, operator)
    return bpy.context.active_object


def exact(o):
    return addon.seen_of(o).volume


def moved():
    bpy.context.view_layer.update()


def cone(r, s, h):
    return PI * h * (r * r + r * s + s * s) / 3


bpy.ops.wm.read_homefile(use_empty=True)
low, mid, top = ring(0, 6), ring(10, 3), ring(20, 6)
loft = made("loft", top, low, mid)  # (chosen in any order)
check([s.curve for s in loft.geonel.sections] == [low, mid, top], "the sections are taken in the order they lie")
check(closed(loft.data) and 0 < exact(loft) < 2 * cone(6, 3, 10), f"a loft through three: {exact(loft)}")
loft.geonel.style = "straight"
check(abs(exact(loft) - 2 * cone(6, 3, 10)) < 1e-2, f"straight sections are two cones: {exact(loft)}")
mid.scale = (2, 2, 1)
moved()
check(abs(exact(loft) - 2 * PI * 10 * 36) < 1e-2, f"a section scaled to the others makes a cylinder: {exact(loft)}")
mid.scale = (1, 1, 1)
moved()
# the order can be changed by hand
loft.geonel.style = "smooth"
kept = exact(loft)
select(loft)
check(bpy.ops.geonel.section_move(index=2, by=-1) == {"FINISHED"}, "move a section")
check(abs(exact(loft) - kept) > 1 and [s.curve for s in loft.geonel.sections] == [low, top, mid], f"another order is another surface: {exact(loft)}")
bpy.ops.geonel.section_move(index=1, by=1)
check(abs(exact(loft) - kept) < 1e-6 and [s.curve for s in loft.geonel.sections] == [low, mid, top], "and back")
# where the surface would run through itself it is told, and the last one stays
mid.scale, top.scale = (2, 2, 1), (0.5, 0.5, 1)
moved()
kept = volume(loft.data)
bpy.ops.geonel.section_move(index=2, by=-1)
check(loft.geonel.source_note.startswith("断られました") and abs(volume(loft.data) - kept) < 1e-6, f"a surface through itself: {loft.geonel.source_note}")
bpy.ops.geonel.section_move(index=1, by=1)
check(loft.geonel.source_note == "", "made again")
mid.scale, top.scale = (1, 1, 1), (1, 1, 1)
moved()
loft.geonel.cap = False
check(addon.seen_of(loft).shapes[0].kind == "sheet", "without caps it is a surface")
loft.geonel.cap = True
# random frusta: the volume is known
random.seed(5)
loft.geonel.sections.clear()
loft.geonel.sections.add().curve = low
loft.geonel.sections.add().curve = mid
for trial in range(15):
    a, b, h = random.uniform(0.3, 2.0), random.uniform(0.3, 2.0), random.uniform(2, 30)
    low.scale, mid.scale, mid.location = (a, a, 1), (b, b, 1), (0, 0, h)
    moved()
    want = cone(6 * a, 3 * b, h)
    check(loft.geonel.source_note == "" and abs(exact(loft) - want) < want * 1e-4, f"frustum {trial}: {exact(loft)} for {want} {loft.geonel.source_note}")

# revolve: round Z through the 3D cursor, or round a straight curve
bpy.ops.wm.read_homefile(use_empty=True)
rect = curve("POLY", [(5, 0, 0), (8, 0, 0), (8, 0, 4), (5, 0, 4)], cyclic=True)
rev = made("revolve", rect)
want = PI * (64 - 25) * 4
check(closed(rev.data) and abs(exact(rev) - want) < 1e-2, f"a ring: {exact(rev)} for {want}")
rev.geonel.angle = PI
check(closed(rev.data) and abs(exact(rev) - want / 2) < 1e-2, f"half a ring, closed: {exact(rev)}")
rev.geonel.angle = 2 * PI
rev.geonel.axis_origin = (2, 0, 0)
check(abs(exact(rev) - PI * (36 - 9) * 4) < 1e-2, f"the axis moved: {exact(rev)}")
rev.geonel.axis_origin = (6, 0, 0)
check(rev.geonel.source_note.startswith("断られました"), "a profile across the axis is refused")
rev.geonel.axis_origin = (0, 0, 0)
rect.data.splines[0].points[1].co = (9, 0, 0, 1)
rect.data.splines[0].points[2].co = (9, 0, 4, 1)
rect.data.update_tag()
moved()
check(abs(exact(rev) - PI * (81 - 25) * 4) < 1e-2 and rev.geonel.source_note == "", f"the profile edited: {exact(rev)}")
line = curve("POLY", [(0, 0, 0), (0, 0, 10)])
tri = curve("POLY", [(0, 0, 0), (5, 0, 0), (0, 0, 10)])
cone_ = made("revolve", tri, line)
check(cone_.geonel.axis_curve == line and abs(exact(cone_) - cone(5, 0, 10)) < 1e-2, f"an open profile that ends on the axis: {exact(cone_)}")
line.location = (-2, 0, 0)
moved()
want = cone(7, 2, 10) - PI * 4 * 10
check(cone_.geonel.source_note == "" and addon.seen_of(cone_).shapes[0].kind == "sheet",
      "the axis moved away from the end of an open profile: a surface, not a solid")
bend = curve("POLY", [(0, 0, 0), (0, 0, 5), (3, 0, 10)])
cone_.geonel.axis_curve = bend
check("直線" in cone_.geonel.source_note, "an axis must be straight")
cone_.geonel.axis_curve = line
line.location = (0, 0, 0)
moved()
# a revolved solid takes rounding and Booleans like any other, and follows its curve under them
for n, e in addon.base_of(rev).edges.items():
    if e.kind == "convex" and abs(e.middle[2] - 4) < 1e-6:
        addon.toggle(rev, n)
rev.geonel.radius = 0.5
addon.commit(rev)
before = volume(rev.data)
rect.data.splines[0].points[1].co = (10, 0, 0, 1)
rect.data.splines[0].points[2].co = (10, 0, 4, 1)
rect.data.update_tag()
moved()
check(volume(rev.data) > before and not rev.geonel.steps[0].note, f"the rounds follow the revolved solid: {rev.geonel.steps[0].note}")
# each of the four rims of a ring, rounded, then the ring made larger or smaller: the round must stay on its rim
def taken(r, radius, outward):
    """Pappus: what a round of radius r takes from a right-angled rim at this radius; outward: the rim is the outer one."""
    area = r * r * (1 - PI / 4)
    centroid = r * (10 - 3 * PI) / (3 * (4 - PI))
    return 2 * PI * (radius - centroid if outward else radius + centroid) * area


def set_rect(o, inner, outer, height):
    for point, (x, z) in zip(o.data.splines[0].points, ((inner, 0), (outer, 0), (outer, height), (inner, height))):
        point.co = (x, 0, z, 1)
    o.data.update_tag()
    moved()


random.seed(9)
for which in ("inner bottom", "outer bottom", "inner top", "outer top"):
    bpy.ops.wm.read_homefile(use_empty=True)
    frame = curve("POLY", [(5, 0, 0), (8, 0, 0), (8, 0, 4), (5, 0, 4)], cyclic=True)
    o = made("revolve", frame)
    outer, top_ = which.startswith("outer"), which.endswith("top")
    edge = [n for n, e in addon.base_of(o).edges.items() if e.kind == "convex" and abs(e.middle[2] - (4 if top_ else 0)) < 1e-6
            and abs(math.hypot(e.middle[0], e.middle[1]) - (8 if outer else 5)) < 1e-6]
    check(len(edge) == 1, f"{which}: one rim")
    addon.toggle(o, edge[0])
    o.geonel.radius = 0.4
    addon.commit(o)
    for trial in range(8):
        inner, wide, tall = random.uniform(2, 9), 0, random.uniform(2, 12)
        wide = inner + random.uniform(1.5, 8)
        set_rect(frame, inner, wide, tall)
        want = PI * (wide * wide - inner * inner) * tall - taken(0.4, wide if outer else inner, outer)
        check(not o.geonel.steps[0].note and abs(exact(o) - want) < 0.02,  # (Blender keeps single precision; another rim is off by 0.3)
              f"{which} trial {trial}: {exact(o)} for {want} {o.geonel.steps[0].note}")

bpy.ops.wm.read_homefile(use_empty=True)
rect = curve("POLY", [(5, 0, 0), (8, 0, 0), (8, 0, 4), (5, 0, 4)], cyclic=True)
rev = made("revolve", rect)
names = rev.name, rect.name
with tempfile.TemporaryDirectory() as tmp:
    blend = os.path.join(tmp, "rev.blend")
    bpy.ops.wm.save_as_mainfile(filepath=blend)
    addon.core.forget()
    bpy.ops.wm.open_mainfile(filepath=blend)
    rev, rect = (bpy.data.objects[n] for n in names)
    kept = volume(rev.data)
    rev.geonel.angle = PI
    check(abs(volume(rev.data) - kept / 2) < kept * 1e-3, "after reading the .blend it is still a solid of revolution")

# ---- push and pull a face
def face_where(o, normal, level=None):
    """The number of the face of the base that looks this way (and, if given, at this height along it)."""
    state = addon.base_of(o)
    found = [n for n, f in state.faces.items() if sum(a * b for a, b in zip(f.normal, normal)) > 0.999
             and (level is None or abs(sum(a * b for a, b in zip(f.point, normal)) - level) < 1e-6)]
    check(len(found) == 1, f"one face looking {normal}: {found}")
    return found[0]


def choose_face(o, n):
    o.geonel.face = json.dumps(addon.base_of(o).face_key(n))


UP, DOWN, RIGHT = (0, 0, 1), (0, 0, -1), (1, 0, 0)
bpy.ops.wm.read_homefile(use_empty=True)
bpy.ops.geonel.add_box()
box_ = bpy.context.active_object
check(len(addon.base_of(box_).faces) == 6, "a box has 6 faces")
numbers = {f.value for f in box_.data.attributes["geonel_face"].data}
check(numbers == set(addon.base_of(box_).faces), "the triangles are numbered as the faces")
choose_face(box_, face_where(box_, UP))
for d in (3, -4, 10, -14):
    box_.geonel.radius = d
    check(box_.geonel.message == "" and closed(box_.data) and abs(volume(box_.data) - W * D * (H + d)) < 1e-2, f"push the top by {d}: {volume(box_.data)}")
box_.geonel.radius = -20
check(box_.geonel.message != "" and abs(volume(box_.data) - W * D * (H - 14)) < 1e-2, "pushing through the other side is refused")
box_.geonel.radius = 5
check(addon.commit(box_) and box_.geonel.steps[0].kind == "PUSH", "a push goes on the stack")
choose_face(box_, face_where(box_, RIGHT))
box_.geonel.radius = 2
check(abs(volume(box_.data) - 22 * D * 20) < 1e-2, f"then the side: {volume(box_.data)}")
addon.commit(box_)
# an earlier push changed: the later one still finds its face
box_.geonel.steps[0].value = 1
check(abs(volume(box_.data) - 22 * D * 16) < 1e-2 and not box_.geonel.steps[1].note, f"an earlier push changed: {volume(box_.data)} {box_.geonel.steps[1].note}")

# random pushes of random faces of a box: the volume is the product of the sides
random.seed(13)
bpy.ops.wm.read_homefile(use_empty=True)
bpy.ops.geonel.add_box()
box_ = bpy.context.active_object
sides = [W, D, H]
for trial in range(25):
    axis, sign = random.randrange(3), random.choice((1, -1))
    normal = tuple(float(sign) if i == axis else 0.0 for i in range(3))
    d = random.uniform(-0.5 * sides[axis], 8)
    choose_face(box_, face_where(box_, normal))
    box_.geonel.radius = d
    d = round(box_.geonel.shown, 4)
    sides[axis] += d
    want = sides[0] * sides[1] * sides[2]
    check(addon.commit(box_) and closed(box_.data) and abs(volume(box_.data) - want) < want * 1e-5, f"random push {trial}: {volume(box_.data)} for {want}")

# the wall of a hole and the top of a holed plate; and the tool moved under a push
body, tool = fresh()
boolean(body, tool, "DIFFERENCE")
hole = PI * 25 * H
top = face_where(body, UP)
choose_face(body, top)
body.geonel.radius = 2
check(abs(addon.seen_of(body).volume - (W * D - PI * 25) * (H + 2)) < 1e-2, "the holed top pulled up")
addon.drop(body)
wall = [n for n, f in addon.base_of(body).faces.items() if abs(f.normal[2]) < 1e-6 and math.hypot(f.point[0], f.point[1]) < 5.1]
check(len(wall) == 1, f"the wall of the hole: {wall}")
choose_face(body, wall[0])
body.geonel.radius = -1  # (into the solid: the hole gets wider)
check(abs(addon.seen_of(body).volume - (W * D - PI * 36) * H) < 1e-2, f"the hole widened: {addon.seen_of(body).volume} {body.geonel.message}")
body.geonel.radius = 7
check(body.geonel.message != "", "a wall moved past its axis is refused")
addon.drop(body)
choose_face(body, face_where(body, UP))
body.geonel.radius = 3
addon.commit(body)
move(tool, location=(3, 2, 0))
check(not body.geonel.steps[1].note and abs(addon.seen_of(body).volume - (W * D - PI * 25) * (H + 3)) < 1e-2, f"the tool moved under a push: {body.geonel.steps[1].note}")

# a groove cuts the top into two faces: the push stays on its side when the groove moves
body, tool = fresh("box")
tool.scale, tool.location = (0.2, 2, 0.5), (0, 0, H - 4)  # a slot across the middle, 4 wide, 4 deep
moved()
boolean(body, tool, "DIFFERENCE")
tops = {n: f for n, f in addon.base_of(body).faces.items() if f.normal[2] > 0.999 and abs(f.point[2] - H) < 1e-6}
check(len(tops) == 2, f"two faces on top: {len(tops)}")
side = max(tops, key=lambda n: tops[n].point[0])
before, area = addon.seen_of(body).volume, tops[side].area
choose_face(body, side)
body.geonel.radius = 2
check(abs(addon.seen_of(body).volume - before - 2 * area) < 1e-2, f"one side of the groove pulled up: {addon.seen_of(body).volume - before} for {2 * area}")
addon.commit(body)
move(tool, location=(-1, 0, H - 4))
grown = addon.seen_of(body)
right = [f for f in grown.faces.values() if f.normal[2] > 0.999 and f.point[0] > 1]
check(not body.geonel.steps[1].note and len(right) == 1 and abs(right[0].point[2] - H - 2) < 1e-6,
      f"the push stays on its side: {body.geonel.steps[1].note} {[f.point for f in right]}")

# a boss pushed out is one wall still, not two with a line between
body, tool = fresh()
tool.location = (0, 0, 8)  # the cylinder stands out of the top
moved()
boolean(body, tool, "UNION")
faces, edges, before = len(addon.base_of(body).faces), len(addon.base_of(body).edges), addon.seen_of(body).volume
top = max((f for f in addon.base_of(body).faces.items() if f[1].normal[2] > 0.999), key=lambda f: f[1].point[2])
choose_face(body, top[0])
body.geonel.radius = 5
after = addon.seen_of(body)
check(abs(after.volume - before - top[1].area * 5) < 1e-2 and len(after.faces) == faces and len(after.edges) == edges,
      f"a boss pulled: {after.volume - before} for {top[1].area * 5}, faces {faces} -> {len(after.faces)}, edges {edges} -> {len(after.edges)}")

# a swept solid pushed, its curve edited: the push stays on its end
bpy.ops.wm.read_homefile(use_empty=True)
frame = curve("POLY", [(-3, -3, 0), (3, -3, 0), (3, 3, 0), (-3, 3, 0)], cyclic=True)
up = curve("POLY", [(0, 0, 0), (0, 0, 10)])
s = sweep(up, frame)
choose_face(s, face_where(s, UP))
s.geonel.radius = 4
addon.commit(s)
up.data.splines[0].points[1].co = (0, 0, 25, 1)
up.data.update_tag()
moved()
check(not s.geonel.steps[0].note and abs(volume(s.data) - 36 * 29) < 1e-2, f"the push follows the end of the sweep: {volume(s.data)} {s.geonel.steps[0].note}")
name = s.name
with tempfile.TemporaryDirectory() as tmp:
    blend = os.path.join(tmp, "push.blend")
    bpy.ops.wm.save_as_mainfile(filepath=blend)
    addon.core.forget()
    bpy.ops.wm.open_mainfile(filepath=blend)
    s = bpy.data.objects[name]
    s.geonel.steps[0].value = 2
    check(abs(volume(s.data) - 36 * 27) < 1e-2, "after reading the .blend the push can be changed")

print(f"{count} checks, {len(failed)} failed")
assert not failed
