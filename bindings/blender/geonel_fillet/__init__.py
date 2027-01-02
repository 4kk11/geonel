# A prototype: read a STEP solid into Blender, take an edge and pull: outwards rounds it, inwards cuts it off flat.
# Booleans with another solid go after it when it is moved. What is done stays on the object as a stack of steps.
# Solids made from Blender curves (sweep, loft, revolve) are made again when the curves change.
# One Blender unit is one millimetre of the file. The B-rep stays in the object (its STEP bytes); the mesh is what is seen.
import hashlib
import json
import math
import textwrap
import time
from types import SimpleNamespace

import blf
import bpy
import geonel as gn
import gpu
from bpy.app.handlers import persistent
from bpy.props import BoolProperty, CollectionProperty, EnumProperty, FloatProperty, FloatVectorProperty, IntProperty, PointerProperty, StringProperty
from bpy_extras import view3d_utils
from bpy_extras.io_utils import ExportHelper, ImportHelper
from gpu_extras.batch import batch_for_shader
from mathutils import Vector

from . import core

STEP = "geonel_step"  # bytes: the solid before rounding


def is_ours(obj):
    return obj is not None and obj.type == "MESH" and STEP in obj


def data_of(obj):
    return bytes(obj[STEP])


def keys_from(text):
    def points(v):
        return tuple(tuple(p) for p in v)

    return [core.Key(tuple(m), n, points(p), of, points(there), number, count, kind)
            for m, n, p, of, there, number, count, kind in json.loads(text or "[]")]


def keys_of(obj):
    return keys_from(obj.geonel.edges)


def face_from(text):
    if not text:
        return None
    point, normal, area, number, count = json.loads(text)
    return core.FaceKey(tuple(point), tuple(normal), area, number, count)


def relative(obj, target):
    """Where the tool stands, seen from the solid, as core.Matrix (rounded: Blender keeps single precision)."""
    m = obj.matrix_world.inverted_safe() @ target.matrix_world
    return tuple(round(m[r][c], 4 if c == 3 else 6) + 0.0 for c in range(4) for r in range(3))


def uses(a, b, seen=()):
    """Whether a takes b as a tool, itself or through its tools."""
    for step in a.geonel.steps:
        tool = step.target
        if step.kind == "BOOLEAN" and tool is not None and tool not in seen and (tool == b or uses(tool, b, (*seen, tool))):
            return True
    return False


def ops_of(obj):
    """(the ops of the enabled steps, the index of the step of each, what could not be made into an op)."""
    ops, index, notes = [], [], {}
    for i, step in enumerate(obj.geonel.steps):
        if not step.enabled:
            continue
        if step.kind == "BLEND":
            op = core.Blend(tuple(keys_from(step.keys)), round(step.value, 4))
        elif step.kind == "PUSH":
            op = core.Push(face_from(step.keys), round(step.value, 4))
        else:
            tool = step.target
            if tool is None or not is_ours(tool) or not tool.users_collection:
                notes[i] = "相手の立体がありません"
                continue
            if tool == obj or uses(tool, obj):
                notes[i] = "たがいに相手にしています"
                continue
            try:
                state = seen_of(tool)
            except Exception as e:
                notes[i] = f"相手の立体を作れません: {e}"
                continue
            op = core.Boolean(step.operation, state, relative(obj, tool), tool.name)
        ops.append(op)
        index.append(i)
    return ops, index, notes


def base_of(obj):
    """The solid the step being made is made on: the base after the steps of the stack."""
    return core.run(data_of(obj), ops_of(obj)[0])[0][-1]


def others_of(obj):
    return {op.name: op.matrix for op in ops_of(obj)[0] if isinstance(op, core.Boolean)}


def key_of(obj, edge):
    ops = ops_of(obj)[0]
    return core.key_of(core.run(data_of(obj), ops)[0], ops, edge)


def chosen(obj):
    """(edge numbers, how many of the kept ones are not found)."""
    b, others = base_of(obj), others_of(obj)
    found = [b.find(k, others) for k in keys_of(obj)]
    return [e for e in found if e is not None], sum(e is None for e in found)


def chosen_face(obj):
    """The number of the chosen face, or None."""
    key = face_from(obj.geonel.face)
    return None if key is None else base_of(obj).find_face(key)


def pending(obj):
    """Whether edges or a face are chosen for the step being made."""
    return obj.geonel.edges not in ("", "[]") or bool(obj.geonel.face)


def whole_of(obj, value):
    """The ops of the stack and, at this value, of the step being made."""
    ops, index, notes = ops_of(obj)
    if value and obj.geonel.face:
        ops.append(core.Push(face_from(obj.geonel.face), round(value, 4)))
    elif value and obj.geonel.edges not in ("", "[]"):
        ops.append(core.Blend(tuple(keys_of(obj)), round(value, 4)))
    return ops, index, notes


def seen_of(obj):
    """The solids that are seen: the stack and the step being made, at the value that last succeeded."""
    return core.run(data_of(obj), whole_of(obj, obj.geonel.shown)[0])[0][-1]


def made_of(obj):
    """A short text for what makes the shape: a commit or a selection does not change it."""
    ops = whole_of(obj, obj.geonel.shown)[0]
    return signature([core.describe(op) for op in ops])


def fill_wires(mesh, state):
    """A tool: only the edges of the B-rep, which can be clicked and hide nothing."""
    points, at, pairs = [], {}, []

    def point(p):
        key = tuple(round(c, 4) for c in p)
        if key not in at:
            at[key] = len(points)
            points.append(p)
        return at[key]

    for pieces in state.lines.values():
        pairs.extend((point(a), point(b)) for a, b in pieces)
    mesh.clear_geometry()
    mesh.from_pydata(points, [(a, b) for a, b in pairs if a != b], [])
    mesh.update()


def fill_mesh(mesh, state):
    points, triangles, normals, faces, first = [], [], [], [], 0
    for shape in state.shapes:
        s = core.surface(shape)
        triangles.extend(tuple(i + len(points) for i in t) for t in s.triangles)
        points.extend(s.points)
        normals.extend(s.normals)
        faces.extend(first + f for f in s.faces)
        first += shape.face_count
    mesh.clear_geometry()
    mesh.from_pydata(points, [], triangles)
    mesh.polygons.foreach_set("use_smooth", [True] * len(mesh.polygons))
    face = mesh.attributes.get("geonel_face") or mesh.attributes.new("geonel_face", "INT", "FACE")
    if len(mesh.polygons) == len(faces):
        face.data.foreach_set("value", faces)
    if len(mesh.loops) == len(normals):
        mesh.normals_split_custom_set(normals)
    mesh.update()


def users_of(tool):
    return [o for o in bpy.data.objects if is_ours(o) and any(s.kind == "BOOLEAN" and s.target == tool for s in o.geonel.steps)]


def rebuild(obj, seen=frozenset()):
    """Makes the shape again, then those that use it. A refusal of the step being made leaves what is seen and says why."""
    settings = obj.geonel
    start = time.perf_counter()
    try:
        value = settings.radius if pending(obj) else 0.0
        ops, index, notes = whole_of(obj, value)
        states, told = core.run(data_of(obj), ops)
        for i, note in zip(index, told):
            notes[i] = note
        for i, step in enumerate(settings.steps):
            note = notes.get(i, "")
            note = note.replace("refused: ", "断られました: ").replace("of its edges are not there any more", "本の辺がなくなりました")
            note = note.replace("the face is not there any more", "保存していた面が見つかりません")
            note = note.replace("the tool does not reach the solid", "相手が本体に届いていません")
            if step.note != note:
                step.note = note
        message, after = "", states[-1]
        if len(ops) > len(index):  # the step being made
            if told[-1].startswith("refused: "):
                message = "断られました: " + told[-1][9:]
                after = core.run(data_of(obj), whole_of(obj, settings.shown)[0])[0][-1]
            else:
                settings.shown = value
                if told[-1] == "the face is not there any more":
                    message = "保存していた面が見つかりません"
                elif told[-1]:
                    message = f"保存していた辺の一部が見つかりません ({told[-1]})"
        else:
            settings.shown = 0.0
        (fill_wires if obj.display_type == "WIRE" else fill_mesh)(obj.data, after)
        settings.message = message
    except Exception as e:  # (an update callback must not throw)
        settings.message = f"失敗: {e}"
        return False
    settings.milliseconds = (time.perf_counter() - start) * 1000
    settings.made = made_of(obj)
    for user in users_of(obj):
        if user != obj and user.name not in seen:
            rebuild(user, seen | {obj.name})
    return not settings.message


@persistent
def follow(scene, depsgraph=None):
    """A Boolean goes after its tool: moved, turned, scaled or changed."""
    for obj in scene.objects:  # swept solids first: a Boolean may take one as its tool
        if is_ours(obj) and obj.geonel.source and obj.mode == "OBJECT":
            try:
                regenerate(obj)
            except Exception as e:
                print("geonel:", e)
    for obj in scene.objects:
        if not is_ours(obj) or obj.mode != "OBJECT" or not any(s.kind == "BOOLEAN" for s in obj.geonel.steps):
            continue
        try:
            if made_of(obj) != obj.geonel.made:
                rebuild(obj)
        except Exception as e:
            print("geonel:", e)


def commit(obj):
    """The step being made goes on the stack; the next is made on top of it."""
    settings = obj.geonel
    push = chosen_face(obj) is not None
    done = bool(settings.shown and (push or chosen(obj)[0]))
    if done:
        keys, value = settings.face if push else settings.edges, settings.shown
        step = settings.steps.add()
        step.kind, step.keys = "PUSH" if push else "BLEND", keys
        settings.edges, settings.face = "[]", ""  # (before the value: its update makes the shape)
        step["value"] = value
    drop(obj)
    return done


def drop(obj):
    """Lets go of the step being made."""
    obj.geonel.edges, obj.geonel.face = "[]", ""
    obj.geonel["radius"] = 0.0  # (past the update callback)
    rebuild(obj)


def set_value(obj, value):
    obj.geonel.radius = value  # (rebuilds)


def changed(obj):
    rebuild(obj)  # (an update callback returns nothing)


def step_changed(obj):
    rebuild(obj)
    obj.geonel.pushed = made_of(obj)  # (Blender makes the undo step for what is edited in the panel)


def as_tool(tool):
    """A tool is seen as its edges, and not rendered."""
    used = bool(users_of(tool))
    tool.display_type = "WIRE" if used else "TEXTURED"
    tool.hide_render = used
    rebuild(tool)


def add_boolean(obj, tool, operation):
    commit(obj)
    step = obj.geonel.steps.add()
    step.kind = "BOOLEAN"
    step["operation"] = [i[0] for i in OPERATIONS].index(operation)
    step["target"] = tool
    as_tool(tool)
    rebuild(obj)
    return step


def new_object(context, name, step, at=None):
    obj = bpy.data.objects.new(name, bpy.data.meshes.new(name))
    obj[STEP] = step
    if at is not None:
        obj.location = at
    context.collection.objects.link(obj)
    rebuild(obj)
    for other in context.selected_objects:
        other.select_set(False)
    obj.select_set(True)
    context.view_layer.objects.active = obj
    return obj


OPERATIONS = [("DIFFERENCE", "差", "相手を切り取る"), ("UNION", "和", "相手と足す"), ("INTERSECT", "積", "相手と重なる所だけ残す")]


def step_target_set(self, context):
    if self.target is not None:
        as_tool(self.target)
    step_changed(self.id_data)


def straight(a, b, c, d):
    """Whether the Bezier piece a b c d is the segment a d."""
    way = d - a
    if way.length < 1e-9:
        return False
    return all((p - a).cross(way).length <= 1e-5 * way.length_squared and -1e-6 <= (p - a).dot(way) / way.length_squared <= 1 + 1e-6 for p in (b, c))


def curve_spec(obj):
    """The curve object as core.curve_of takes it, where it stands in the world."""
    splines = obj.data.splines
    if len(splines) != 1:
        raise core.Refusal(f"{obj.name}: 曲線は 1 本にしてください（いま {len(splines)} 本）")
    spline, m = splines[0], obj.matrix_world

    def world(p):
        return tuple(round(x, 5) + 0.0 for x in m @ p)

    if spline.type == "BEZIER":
        b = spline.bezier_points
        pairs = [(b[i], b[(i + 1) % len(b)]) for i in range(len(b) if spline.use_cyclic_u else len(b) - 1)]
        if not pairs:
            raise core.Refusal(f"{obj.name}: 点が足りません")
        if all(straight(u.co, u.handle_right, v.handle_left, v.co) for u, v in pairs):
            points = [world(u.co) for u, _ in pairs] + ([] if spline.use_cyclic_u else [world(pairs[-1][1].co)])
            return ("poly", tuple(points), spline.use_cyclic_u)
        points = [world(pairs[0][0].co)]
        for u, v in pairs:
            points.extend((world(u.handle_right), world(v.handle_left), world(v.co)))
        n = len(pairs)
        return ("nurbs", tuple(points), 3, (4, *[3] * (n - 1), 4), tuple(range(n + 1)), None, spline.use_cyclic_u)
    points = [world(p.co.xyz) for p in spline.points]
    n, closed = len(points), spline.use_cyclic_u
    if spline.type == "POLY" or n < 3 or spline.order_u == 2:
        return ("poly", tuple(points), closed)
    order = min(spline.order_u, n)
    weights = [round(p.co.w, 7) for p in spline.points]
    if not closed and not spline.use_bezier_u:
        if spline.use_endpoint_u:
            mults, knots = (order, *[1] * (n - order), order), range(n - order + 2)
        else:
            mults, knots = (1,) * (n + order), range(n + order)
    elif closed and not spline.use_bezier_u and not spline.use_endpoint_u:
        points, weights = points + points[: order - 1], weights + weights[: order - 1]
        mults, knots = (1,) * (len(points) + order), range(len(points) + order)
    elif closed and order == 3 and n % 2 == 0:  # (the circle of Blender)
        if spline.use_endpoint_u:  # the arcs start at the first point, or else at the second
            points, weights = points + points[:1], weights + weights[:1]
        else:
            points, weights = points[1:] + points[:2], weights[1:] + weights[:2]
        mults, knots = (3, *[2] * (n // 2 - 1), 3), range(n // 2 + 1)
    else:  # other kinds of knots: through the points Blender draws (an approximation)
        return through(obj, closed)
    rational = any(abs(w - 1) > 1e-6 for w in weights)
    return ("nurbs", tuple(points), order - 1, tuple(mults), tuple(knots), tuple(weights) if rational else None, closed)


def through(obj, closed):
    mesh = obj.to_mesh()
    try:
        points = [tuple(round(x, 5) + 0.0 for x in obj.matrix_world @ v.co) for v in mesh.vertices]
    finally:
        obj.to_mesh_clear()
    return ("through", tuple(points), closed)


def is_curve(obj):
    return obj is not None and obj.type == "CURVE" and bool(obj.users_collection)


def live(curve):
    """The curve as it is now, also while it is being edited."""
    if curve is not None and curve.mode == "EDIT":
        curve.update_from_editmode()
    return curve


def spec_of(curve, what):
    if not is_curve(live(curve)):
        raise core.Refusal(f"{what}がありません")
    return curve_spec(curve)


def axis_of(settings):
    """(start, end) of the axis of a solid of revolution."""
    if is_curve(live(settings.axis_curve)):
        spec = curve_spec(settings.axis_curve)
        if spec[0] != "poly" or len(spec[1]) != 2:
            raise core.Refusal("軸にする曲線は、直線 1 本にしてください")
        return spec[1]
    start = tuple(round(x, 5) + 0.0 for x in settings.axis_origin)
    return start, tuple(x + (1.0 if "XYZ"[i] == settings.axis else 0.0) for i, x in enumerate(start))


def source_spec(settings):
    """What core.build makes the solid from, read off the curves as they are."""
    if settings.kind == "LOFT":
        sections = tuple(spec_of(s.curve, "断面") for s in settings.sections)
        return ("LOFT", sections, settings.style, settings.closed_loft, settings.cap)
    if settings.kind == "REVOLVE":
        start, end = axis_of(settings)
        return ("REVOLVE", spec_of(settings.profile, "断面"), start, end, round(settings.angle * 180 / math.pi, 4))
    rails = [spec_of(settings.rail, "レール")] + ([curve_spec(live(settings.rail2))] if is_curve(settings.rail2) else [])
    section = curve_spec(live(settings.section)) if is_curve(settings.section) else None
    return ("SWEEP", tuple(rails), section, round(settings.pipe_radius, 4), round(settings.twist * 180 / math.pi, 4), settings.keep_height)


def signature(what):
    return hashlib.sha1(repr(what).encode()).hexdigest()


def regenerate(obj, force=False):
    """A swept solid is made again when its curves have changed. A refusal leaves the last one and says why."""
    settings = obj.geonel
    try:
        spec = source_spec(settings)
    except core.Refusal as e:
        spec, note = None, str(e)
    sig = signature(spec if spec is not None else note)
    if sig == settings.source_sig and not force:
        return
    settings.source_sig = sig
    if spec is not None:
        try:
            obj[STEP] = core.build(spec)
            note = ""
        except (core.Refusal, gn.Refused) as e:
            note = f"断られました: {e}"
    if settings.source_note != note:
        settings.source_note = note
    rebuild(obj)


def source_changed(self, context):
    if self.id_data.geonel.source:
        regenerate(self.id_data)


class Step(bpy.types.PropertyGroup):
    kind: EnumProperty(items=[("BLEND", "丸め・面取り", ""), ("BOOLEAN", "ブール", ""), ("PUSH", "押し引き", "")])
    enabled: BoolProperty(name="有効", default=True, update=lambda self, context: step_changed(self.id_data))
    value: FloatProperty(name="半径", description="丸めの半径 (mm)。負の値は面取りの幅", soft_min=-20.0, soft_max=20.0, step=10,
                         precision=3, update=lambda self, context: step_changed(self.id_data))
    keys: StringProperty()
    operation: EnumProperty(name="演算", items=OPERATIONS, update=lambda self, context: step_changed(self.id_data))
    target: PointerProperty(name="相手", type=bpy.types.Object, update=step_target_set,
                            poll=lambda self, obj: is_ours(obj) and obj != self.id_data and not uses(obj, self.id_data))
    note: StringProperty()


STYLES = [("smooth", "標準", ""), ("loose", "ルーズ", ""), ("tight", "タイト", ""), ("straight", "直線断面", ""), ("uniform", "均一", "")]


class Section(bpy.types.PropertyGroup):
    curve: PointerProperty(name="断面", type=bpy.types.Object, poll=lambda self, o: o.type == "CURVE", update=source_changed)


class Settings(bpy.types.PropertyGroup):
    kind: EnumProperty(items=[("SWEEP", "スイープ", ""), ("LOFT", "ロフト", ""), ("REVOLVE", "回転体", "")])
    sections: CollectionProperty(type=Section)  # of a loft, in the order the surface goes through them
    style: EnumProperty(name="形式", items=STYLES, update=source_changed)
    closed_loft: BoolProperty(name="閉じる（最初の断面へ戻る）", default=False, update=source_changed)
    cap: BoolProperty(name="蓋をする", default=True, update=source_changed)
    profile: PointerProperty(name="断面", type=bpy.types.Object, poll=lambda self, o: o.type == "CURVE", update=source_changed)
    axis_curve: PointerProperty(name="軸の直線", type=bpy.types.Object, poll=lambda self, o: o.type == "CURVE", update=source_changed)
    axis: EnumProperty(name="軸の向き", items=[("X", "X", ""), ("Y", "Y", ""), ("Z", "Z", "")], default="Z", update=source_changed)
    axis_origin: FloatVectorProperty(name="軸の通る点", size=3, subtype="XYZ", update=source_changed)
    angle: FloatProperty(name="角度", subtype="ANGLE", default=math.tau, min=0.001, max=math.tau, update=source_changed)
    source: BoolProperty()  # swept along curves: the STEP bytes are made again from them
    rail: PointerProperty(name="レール", type=bpy.types.Object, poll=lambda self, o: o.type == "CURVE", update=source_changed)
    rail2: PointerProperty(name="レール 2", type=bpy.types.Object, poll=lambda self, o: o.type == "CURVE", update=source_changed)
    section: PointerProperty(name="断面", type=bpy.types.Object, poll=lambda self, o: o.type == "CURVE", update=source_changed)
    pipe_radius: FloatProperty(name="パイプの半径", default=1.0, min=0.001, soft_max=20.0, step=10, precision=3, update=source_changed)
    twist: FloatProperty(name="ねじり", subtype="ANGLE", default=0.0, update=source_changed)
    keep_height: BoolProperty(name="高さを保つ", default=False, update=source_changed)
    source_sig: StringProperty()
    source_note: StringProperty()
    radius: FloatProperty(name="半径", description="丸めの半径 (mm)。負の値は面取りの幅", default=0.0, soft_min=-20.0, soft_max=20.0, step=10,
                          precision=3, update=lambda self, context: changed(self.id_data))
    steps: CollectionProperty(type=Step)  # the stack, like modifiers
    edges: StringProperty(options={"HIDDEN"})  # of the step being made
    face: StringProperty(options={"HIDDEN"})  # or the face it pushes or pulls
    pushed: StringProperty(options={"HIDDEN"})  # see remember()
    made: StringProperty(options={"HIDDEN"})  # what the mesh was made from
    shown: FloatProperty(options={"HIDDEN"})  # the radius of the mesh that is seen
    message: StringProperty(options={"HIDDEN"})
    milliseconds: FloatProperty(options={"HIDDEN"})


class GEONEL_OT_import(bpy.types.Operator, ImportHelper):
    """STEP の立体を読み込む"""

    bl_idname = "geonel.import_step"
    bl_label = "STEP を読む (geonel)"
    bl_options = {"REGISTER", "UNDO"}
    filename_ext = ".step"
    filter_glob: StringProperty(default="*.step;*.stp", options={"HIDDEN"})

    def execute(self, context):
        steps, left = core.solids_of(self.filepath)
        for i, step in enumerate(steps):
            new_object(context, f"{bpy.path.display_name_from_filepath(self.filepath)}.{i:03d}", step)
        for why in left:
            self.report({"WARNING"}, why)
        if not steps:
            self.report({"ERROR"}, "読める立体がありません")
            return {"CANCELLED"}
        return {"FINISHED"}


class GEONEL_OT_box(bpy.types.Operator):
    """試すための箱を 3D カーソルに作る"""

    bl_idname = "geonel.add_box"
    bl_label = "試しの箱 (geonel)"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        shape = gn.cad.box(corner=(-10, -10, 0), width=20, depth=20, height=15).shape
        new_object(context, "geonel Box", shape.to_step(), context.scene.cursor.location)
        return {"FINISHED"}


class GEONEL_OT_cylinder(bpy.types.Operator):
    """試すための円柱を 3D カーソルに作る"""

    bl_idname = "geonel.add_cylinder"
    bl_label = "試しの円柱 (geonel)"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        shape = gn.cad.cylinder(center=(0, 0, -5), radius=5, height=30).shape
        new_object(context, "geonel Cylinder", shape.to_step(), context.scene.cursor.location)
        return {"FINISHED"}


def from_curves(operator, context, name, **what):
    """A new solid that is made from curves, and made again when they change. what: the settings of it."""
    settings = {"rail2": None, "section": None, "pipe_radius": 1.0, "twist": 0.0, "keep_height": False, "axis_curve": None,
                "axis": "Z", "axis_origin": (0.0, 0.0, 0.0), "angle": math.tau, "style": "smooth", "closed_loft": False, "cap": True, **what}
    seen = SimpleNamespace(**{**settings, "sections": [SimpleNamespace(curve=c) for c in what.get("sections", [])]})
    try:
        step = core.build(source_spec(seen))
    except (core.Refusal, gn.Refused) as e:
        operator.report({"ERROR"}, f"作れません: {e}")
        return {"CANCELLED"}
    obj = new_object(context, "geonel " + name, step)
    for key, value in what.items():
        if key == "sections":
            for curve in value:
                obj.geonel.sections.add().curve = curve
        else:
            setattr(obj.geonel, key, value)  # (nothing is made again before source is set)
    obj.geonel.source = True
    obj.geonel.source_sig = signature(source_spec(obj.geonel))
    return {"FINISHED"}


def curves_of(context):
    return [o for o in context.selected_objects if o.type == "CURVE"]


class GEONEL_OT_sweep(bpy.types.Operator):
    """曲線 1 本ならパイプ。レール（1 本か 2 本）を選び、最後に断面を Shift+クリックするとスイープ"""

    bl_idname = "geonel.sweep"
    bl_label = "スイープ (geonel)"
    bl_options = {"REGISTER", "UNDO"}

    @classmethod
    def poll(cls, context):
        return 1 <= len(curves_of(context)) <= 3

    def execute(self, context):
        context.view_layer.update()
        curves = curves_of(context)
        section = None
        if len(curves) > 1:
            section = context.active_object
            if section not in curves:
                self.report({"ERROR"}, "断面の曲線を最後に Shift+クリックしてください")
                return {"CANCELLED"}
            curves = sorted((o for o in curves if o != section), key=lambda o: o.name)
        return from_curves(self, context, "Pipe" if section is None else "Sweep", kind="SWEEP", rail=curves[0],
                           rail2=curves[1] if len(curves) > 1 else None, section=section)


def along(curves):
    """The curves in the order they lie, along the line through the two that are farthest apart: from the lower end."""
    def centre(o):
        corners = [o.matrix_world @ Vector(c) for c in o.bound_box]
        return sum(corners, Vector()) / 8

    at = {o.name: centre(o) for o in curves}
    a, b = max(((a, b) for a in at.values() for b in at.values()), key=lambda pair: (pair[1] - pair[0]).length)
    way = b - a
    if (way.z, way.y, way.x) < (0, 0, 0):
        way = -way
    return sorted(curves, key=lambda o: (at[o.name].dot(way), o.name))


class GEONEL_OT_loft(bpy.types.Operator):
    """選んだ曲線を順に通る面を張る。順は並んでいる位置で決め、サイドバーで入れ替えられる"""

    bl_idname = "geonel.loft"
    bl_label = "ロフト (geonel)"
    bl_options = {"REGISTER", "UNDO"}

    @classmethod
    def poll(cls, context):
        return len(curves_of(context)) >= 2

    def execute(self, context):
        context.view_layer.update()
        return from_curves(self, context, "Loft", kind="LOFT", sections=along(curves_of(context)))


class GEONEL_OT_revolve(bpy.types.Operator):
    """曲線を軸の周りに回す。1 本なら 3D カーソルを通る Z 軸。直線を最後に Shift+クリックすると、それが軸"""

    bl_idname = "geonel.revolve"
    bl_label = "回転体 (geonel)"
    bl_options = {"REGISTER", "UNDO"}

    @classmethod
    def poll(cls, context):
        return 1 <= len(curves_of(context)) <= 2

    def execute(self, context):
        context.view_layer.update()
        curves = curves_of(context)
        axis = None
        if len(curves) == 2:
            axis = context.active_object
            if axis not in curves:
                self.report({"ERROR"}, "軸にする直線を最後に Shift+クリックしてください")
                return {"CANCELLED"}
            curves = [o for o in curves if o != axis]
        return from_curves(self, context, "Revolve", kind="REVOLVE", profile=curves[0], axis_curve=axis,
                           axis_origin=tuple(context.scene.cursor.location))


class GEONEL_OT_section_move(bpy.types.Operator):
    """ロフトの断面の順番を入れ替える"""

    bl_idname = "geonel.section_move"
    bl_label = "断面の順番を替える"
    bl_options = {"REGISTER", "UNDO"}

    index: IntProperty()
    by: IntProperty()

    def execute(self, context):
        obj = context.active_object
        sections = obj.geonel.sections
        if not (0 <= self.index < len(sections) and 0 <= self.index + self.by < len(sections)):
            return {"CANCELLED"}
        sections.move(self.index, self.index + self.by)
        regenerate(obj)
        return {"FINISHED"}


class GEONEL_OT_boolean(bpy.types.Operator):
    """選んだ立体を相手にして、アクティブな立体にブール演算を足す。相手を動かすと追いかける"""

    bl_idname = "geonel.boolean"
    bl_label = "ブール (geonel)"
    bl_options = {"REGISTER", "UNDO"}

    operation: EnumProperty(name="演算", items=OPERATIONS)

    @classmethod
    def poll(cls, context):
        return is_ours(context.active_object) and GEONEL_OT_tool.running is None

    def execute(self, context):
        obj = context.active_object
        tools = [o for o in context.selected_objects if o != obj and is_ours(o)]
        if not tools:
            self.report({"ERROR"}, "相手の立体も選んでください（相手を選んでから、Shift+クリックで削られる側）")
            return {"CANCELLED"}
        context.view_layer.update()
        if any(uses(tool, obj) for tool in tools):
            self.report({"ERROR"}, "相手の側が、すでにこの立体を相手にしています")
            return {"CANCELLED"}
        for tool in tools:
            step = add_boolean(obj, tool, self.operation)
            if step.note:
                self.report({"WARNING"}, step.note)
            tool.select_set(False)
        return {"FINISHED"}


class GEONEL_OT_step_move(bpy.types.Operator):
    """操作の順番を入れ替える"""

    bl_idname = "geonel.step_move"
    bl_label = "順番を替える"
    bl_options = {"REGISTER", "UNDO"}

    index: IntProperty()
    by: IntProperty()

    def execute(self, context):
        obj = context.active_object
        steps = obj.geonel.steps
        if not (0 <= self.index < len(steps) and 0 <= self.index + self.by < len(steps)):
            return {"CANCELLED"}
        steps.move(self.index, self.index + self.by)
        step_changed(obj)
        return {"FINISHED"}


class GEONEL_OT_step_remove(bpy.types.Operator):
    """この操作を消す"""

    bl_idname = "geonel.step_remove"
    bl_label = "操作を消す"
    bl_options = {"REGISTER", "UNDO"}

    index: IntProperty()

    def execute(self, context):
        obj = context.active_object
        steps = obj.geonel.steps
        if not 0 <= self.index < len(steps):
            return {"CANCELLED"}
        tool = steps[self.index].target
        steps.remove(self.index)
        if tool is not None:
            as_tool(tool)
        step_changed(obj)
        return {"FINISHED"}


class GEONEL_OT_export(bpy.types.Operator, ExportHelper):
    """選んだ geonel の立体を、見えている形で STEP に書く（オブジェクトの移動・回転・拡大も入る）"""

    bl_idname = "geonel.export_step"
    bl_label = "STEP に書く (geonel)"
    filename_ext = ".step"
    filter_glob: StringProperty(default="*.step;*.stp", options={"HIDDEN"})

    @classmethod
    def poll(cls, context):
        return any(is_ours(o) for o in context.selected_objects)

    def execute(self, context):
        shapes = []
        context.view_layer.update()
        for obj in filter(is_ours, context.selected_objects):
            try:
                m = obj.matrix_world
                matrix = tuple(round(m[r][c], 4 if c == 3 else 6) + 0.0 for c in range(4) for r in range(3))
                shapes.extend(core.placed(shape, matrix) for shape in seen_of(obj).shapes)
            except Exception as e:
                self.report({"ERROR"}, f"{obj.name}: {e}")
                return {"CANCELLED"}
        try:
            gn.cad.save(self.filepath, shapes)
        except gn.Refused as e:
            self.report({"ERROR"}, e.why)
            return {"CANCELLED"}
        return {"FINISHED"}


def to_screen(region, rv3d, matrix, point):
    return view3d_utils.location_3d_to_region_2d(region, rv3d, matrix @ Vector(point))


def edge_under(obj, region, rv3d, mouse, reach):
    """The edge (of the solid the step is made on) nearest to the mouse, one that is not hidden first; or None."""
    m = obj.matrix_world
    inverse = m.inverted()
    base = base_of(obj)
    mouse = Vector(mouse)
    near = []
    for edge, pieces in base.lines.items():
        best = None
        for a, b in pieces:
            sa, sb = to_screen(region, rv3d, m, a), to_screen(region, rv3d, m, b)
            if sa is None or sb is None:
                continue
            d = sb - sa
            t = 0.0 if d.length_squared == 0 else max(0.0, min(1.0, (mouse - sa).dot(d) / d.length_squared))
            far = (sa + d * t - mouse).length
            if far <= reach and (best is None or far < best[0]):
                best = (far, Vector(a).lerp(Vector(b), t))
        if best:
            near.append((edge, *best))

    def rank(item):
        edge, far, local = item
        at = to_screen(region, rv3d, m, local)
        origin = inverse @ view3d_utils.region_2d_to_origin_3d(region, rv3d, at)
        way = local - origin
        hit, where, _, _ = obj.ray_cast(origin, way.normalized())
        hidden = hit and (where - origin).length < way.length - base.size * 2e-2
        return (bool(hidden), far)

    if not near:
        return None
    best = min(near, key=rank)
    # An edge that is not seen does not take the click away from the face in front of it.
    if rank(best)[0] and best[0] not in chosen(obj)[0] and face_under(obj, region, rv3d, mouse) is not None:
        return None
    return best[0]


def nearest_on(obj, region, rv3d, edge, mouse):
    """The point of the edge that is seen nearest to the mouse."""
    mouse, best = Vector(mouse), None
    for a, b in base_of(obj).lines.get(edge, []):
        sa, sb = to_screen(region, rv3d, obj.matrix_world, a), to_screen(region, rv3d, obj.matrix_world, b)
        if sa is None or sb is None:
            continue
        d = sb - sa
        t = 0.0 if d.length_squared == 0 else max(0.0, min(1.0, (mouse - sa).dot(d) / d.length_squared))
        far = (sa + d * t - mouse).length
        if best is None or far < best[0]:
            best = (far, tuple(Vector(a).lerp(Vector(b), t)))
    return None if best is None else best[1]


def face_under(obj, region, rv3d, mouse):
    """(face number of what is seen, point, normal) under the mouse, in the object's own space; or None."""
    m = obj.matrix_world.inverted_safe()
    origin = m @ view3d_utils.region_2d_to_origin_3d(region, rv3d, mouse)
    way = (m.to_3x3() @ view3d_utils.region_2d_to_vector_3d(region, rv3d, mouse)).normalized()
    if not rv3d.is_perspective:  # (the origin of a flat view may lie inside the solid)
        origin -= way * 1e4
    hit, where, normal, index = obj.ray_cast(origin, way)
    faces = obj.data.attributes.get("geonel_face")
    if not hit or faces is None or index >= len(faces.data):
        return None
    return faces.data[index].value, tuple(where), tuple(normal)


def along_normal(obj, region, rv3d, mouse, point, normal):
    """How far along the line out of `point` the mouse is (mm): the point of that line nearest to the mouse's ray."""
    m = obj.matrix_world
    a = m @ Vector(point)
    d = m.to_3x3() @ Vector(normal)
    o = view3d_utils.region_2d_to_origin_3d(region, rv3d, mouse)
    r = view3d_utils.region_2d_to_vector_3d(region, rv3d, mouse)
    b, dd = d.dot(r), d.dot(d)
    det = dd - b * b
    if det < 0.03 * dd:  # the normal points at the eye: up and down do it instead
        aside = view3d_utils.region_2d_to_location_3d(region, rv3d, Vector(mouse) + Vector((0, 100)), a)
        here = view3d_utils.region_2d_to_location_3d(region, rv3d, mouse, a)
        return mouse[1] * (aside - here).length / 100 / max(d.length, 1e-9)
    w = a - o
    return (b * r.dot(w) - d.dot(w)) / det


def face_handle(obj, region, rv3d, scale, grabbed):
    """Where the handle of the chosen face is on the screen; grabbed: (point, normal) on it."""
    point, normal = grabbed
    tip = Vector(point) + Vector(normal) * obj.geonel.shown
    at = to_screen(region, rv3d, obj.matrix_world, tip)
    ahead = to_screen(region, rv3d, obj.matrix_world, tip + Vector(normal) * base_of(obj).size * 0.05)
    if at is None or ahead is None:
        return None
    way = ahead - at
    way = way.normalized() if way.length > 2 else Vector((0, 1))
    return at + way * 36 * scale


def handle_of(obj, region, rv3d, scale, grabbed=None):
    """(where the handle is on the screen, the way that is outwards there, mm for one pixel there); or None."""
    edges = chosen(obj)[0]
    if not edges:
        return None
    base = base_of(obj)
    m = obj.matrix_world
    middle = grabbed or base.edges[edges[-1]].middle  # (outwards is told from where the edge was taken)
    at = to_screen(region, rv3d, m, middle)
    centre = to_screen(region, rv3d, m, base.centre)
    if at is None or centre is None:
        return None
    way = at - centre
    way = way.normalized() if way.length > 8 else Vector((0, 1))
    there = m @ Vector(middle)
    aside = view3d_utils.region_2d_to_location_3d(region, rv3d, at + Vector((100, 0)), there)
    size = m.to_scale()
    per_pixel = (aside - there).length / 100 / max((abs(size.x) + abs(size.y) + abs(size.z)) / 3, 1e-9)
    return at + way * 36 * scale, way, per_pixel


def draw_lines(points, colour, width):
    if not points:
        return
    shader = gpu.shader.from_builtin("POLYLINE_UNIFORM_COLOR")
    shader.uniform_float("viewportSize", gpu.state.viewport_get()[2:])
    shader.uniform_float("lineWidth", width)
    shader.uniform_float("color", colour)
    batch_for_shader(shader, "LINES", {"pos": points}).draw(shader)


def world(obj, state, edges):
    m = obj.matrix_world
    return [m @ Vector(p) for e in edges for piece in state.lines.get(e, []) for p in piece]


def draw_edges():
    """The edges of the B-rep on every geonel solid: the sharp ones dark, where faces run smoothly into one another faint."""
    context = bpy.context
    if not context.scene.geonel_show_edges or not context.space_data.overlay.show_overlays:
        return
    rv3d = context.region_data
    view = rv3d.view_matrix.inverted()
    eye, back = view.translation, view.col[2].xyz
    gpu.state.blend_set("ALPHA")
    gpu.state.depth_test_set("LESS_EQUAL")
    for obj in context.visible_objects:
        if not is_ours(obj):
            continue
        try:
            seen = seen_of(obj)
        except Exception:
            continue
        # (a little towards the eye, so that the faces the lines lie on do not swallow them)
        def lifted(points):
            if rv3d.is_perspective:
                return [p.lerp(eye, 0.003) for p in points]
            return [p + back * (rv3d.view_distance * 0.003) for p in points]

        smooth = [n for n, e in seen.edges.items() if e.kind == "smooth"]
        if obj.display_type == "WIRE":  # a tool: its edges alone, through everything
            gpu.state.depth_test_set("NONE")
            draw_lines(world(obj, seen, list(seen.edges)), (0.2, 0.55, 1.0, 0.8), 1.6)
            gpu.state.depth_test_set("LESS_EQUAL")
            continue
        sharp = [n for n, e in seen.edges.items() if e.kind != "smooth"]
        draw_lines(lifted(world(obj, seen, smooth)), (0.05, 0.05, 0.05, 0.35), 1.0)
        draw_lines(lifted(world(obj, seen, sharp)), (0.02, 0.02, 0.02, 0.9), 1.6)
    gpu.state.depth_test_set("NONE")
    gpu.state.blend_set("NONE")


ORANGE, YELLOW, RED = (1.0, 0.45, 0.0, 1.0), (1.0, 0.92, 0.2, 1.0), (1.0, 0.35, 0.3, 1.0)


class GEONEL_OT_tool(bpy.types.Operator):
    """辺をつかんで引くと丸め、押し込むと面取り。面をつかんで引くと押し引き。数字で値を入れる。Enter・右クリックで確定"""

    bl_idname = "geonel.tool"
    bl_label = "丸め・面取り・押し引き (geonel)"

    running = None

    @classmethod
    def poll(cls, context):
        return is_ours(context.active_object) and context.area is not None and context.area.type == "VIEW_3D" and cls.running is None

    def invoke(self, context, event):
        self.target = context.active_object.name  # (the object itself does not live past an undo)
        self.area = context.area
        self.region = next(r for r in self.area.regions if r.type == "WINDOW")
        self.rv3d = self.area.spaces.active.region_3d
        self.scale = context.preferences.system.ui_scale
        self.hover = None
        self.drag = None  # (mouse at the press, value then, way, mm for one pixel)
        self.pulled = False
        self.typed = ""
        self.grabbed = None  # the point of an edge that was taken
        self.on_face = None  # (point, normal) of where a face was taken
        self.hover_face = None
        self.mouse = (event.mouse_x - self.region.x, event.mouse_y - self.region.y)
        view = bpy.types.SpaceView3D
        self.handles = [(view.draw_handler_add(self.lines, (), "WINDOW", "POST_VIEW"), "WINDOW"),
                        (view.draw_handler_add(self.marks, (), "WINDOW", "POST_PIXEL"), "WINDOW")]
        GEONEL_OT_tool.running = self
        context.window_manager.modal_handler_add(self)
        context.workspace.status_text_set("辺をドラッグ: 外へ丸め / 内へ面取り    面をドラッグ: 押し引き    Ctrl+クリック: 辺を足す    数字: 値を入れる    Enter・右クリック: 確定    Esc: やめる")
        self.area.tag_redraw()
        return {"RUNNING_MODAL"}

    @property
    def obj(self):
        obj = bpy.data.objects.get(self.target)
        return obj if is_ours(obj) else None

    def lines(self):
        obj = self.obj
        if bpy.context.area != self.area or obj is None:
            return
        base = base_of(obj)
        picked = chosen(obj)[0]
        gpu.state.blend_set("ALPHA")
        # (while pulling, the shape is what one looks at: the chosen edges get thin)
        draw_lines(world(obj, base, picked), ORANGE, 1.5 if self.drag or obj.geonel.shown else 4.0)
        if not obj.geonel.shown:  # (the mesh is then the solid the faces are numbered in)
            self.tint(obj, chosen_face(obj), (1.0, 0.45, 0.0, 0.35))
            if self.hover is None and self.drag is None:
                self.tint(obj, self.hover_face, (1.0, 0.92, 0.2, 0.25))
        if self.hover is not None and self.drag is None and self.hover not in picked:
            draw_lines(world(obj, base, [self.hover]), YELLOW, 5.0)
        gpu.state.blend_set("NONE")

    def tint(self, obj, face, colour):
        faces = obj.data.attributes.get("geonel_face")
        if face is None or faces is None:
            return
        m, v = obj.matrix_world, obj.data.vertices
        points = [m @ v[i].co for p, f in zip(obj.data.polygons, faces.data) if f.value == face for i in p.vertices]
        if not points:
            return
        shader = gpu.shader.from_builtin("UNIFORM_COLOR")
        gpu.state.depth_test_set("LESS_EQUAL")
        shader.uniform_float("color", colour)
        view = bpy.context.region_data.view_matrix.inverted()
        batch_for_shader(shader, "TRIS", {"pos": [p.lerp(view.translation, 0.004) for p in points]}).draw(shader)
        gpu.state.depth_test_set("NONE")

    def handle(self, obj):
        """Where the yellow handle is, or None."""
        if obj.geonel.face:
            return None if self.on_face is None else face_handle(obj, self.region, self.rv3d, self.scale, self.on_face)
        found = handle_of(obj, self.region, self.rv3d, self.scale, self.grabbed)
        return None if found is None else found[0]

    def marks(self):
        obj = self.obj
        if bpy.context.area != self.area or obj is None:
            return
        found = self.handle(obj)
        if found is None:
            return
        at = found if self.drag is None else Vector(self.mouse)
        s = self.scale
        gpu.state.blend_set("ALPHA")
        shader = gpu.shader.from_builtin("UNIFORM_COLOR")
        ring = [(at.x + 8 * s * math.cos(k * math.tau / 16), at.y + 8 * s * math.sin(k * math.tau / 16)) for k in range(17)]
        shader.uniform_float("color", YELLOW)
        batch_for_shader(shader, "TRI_FAN", {"pos": [(at.x, at.y), *ring]}).draw(shader)
        gpu.state.blend_set("NONE")
        settings = obj.geonel
        value = settings.radius
        names = ("引き出し ", "押し込み ") if settings.face else ("丸め R", "面取り ")
        text = self.typed + " mm" if self.typed else f"{names[value < 0]}{abs(value):.2f} mm"
        blf.size(0, 16 * s)
        blf.enable(0, blf.SHADOW)
        blf.shadow(0, 5, 0, 0, 0, 1)
        blf.color(0, *(RED if settings.message else (1, 1, 1, 1)))
        blf.position(0, at.x + 16 * s, at.y + 4 * s, 0)
        blf.draw(0, text)
        if settings.message:
            for i, line in enumerate(textwrap.wrap(settings.message, 60)[:4]):
                blf.position(0, at.x + 16 * s, at.y - (18 + 20 * i) * s, 0)
                blf.draw(0, line)
        blf.disable(0, blf.SHADOW)

    def over_view(self, event):
        """Over the 3D view itself, not over the panels that lie on it."""
        def inside(r):
            return r.x <= event.mouse_x < r.x + r.width and r.y <= event.mouse_y < r.y + r.height

        return inside(self.region) and not any(r.type != "WINDOW" and r.width > 1 and r.height > 1 and inside(r) for r in self.area.regions)

    def done(self, context):
        for handle, where in self.handles:
            bpy.types.SpaceView3D.draw_handler_remove(handle, where)
        self.handles = []
        GEONEL_OT_tool.running = None
        if context.workspace is not None:
            context.workspace.status_text_set(None)
        if context.area is not None:
            context.area.tag_redraw()
        return {"CANCELLED"}  # (each change has its own undo step already)

    def cancel(self, context):  # (another file is opened, or Blender quits)
        self.done(context)

    def finish(self, obj):
        self.typed, self.grabbed, self.on_face = "", None, None
        commit(obj)
        remember(obj, "確定")

    def press(self, context, event, obj):
        reach = 12 * self.scale
        more = event.ctrl or event.shift
        handle = self.handle(obj)
        if handle is not None and (handle - Vector(self.mouse)).length <= reach * 1.3:
            return self.start_drag(obj)
        edge = edge_under(obj, self.region, self.rv3d, self.mouse, reach)
        if edge is None:
            return self.press_face(obj, more)
        if obj.geonel.face:  # from a face to an edge: what was made of the face stays
            self.finish(obj)
            edge = edge_under(obj, self.region, self.rv3d, self.mouse, reach)
            if edge is None:
                return
        if more:
            self.grabbed = None
            toggle(obj, edge)
            remember(obj, "辺を足す・外す")
            return
        if edge not in chosen(obj)[0]:
            if obj.geonel.shown:  # another edge: what was made stays, the next is made on top of it
                self.finish(obj)
                edge = edge_under(obj, self.region, self.rv3d, self.mouse, reach)
                if edge is None:
                    return
            obj.geonel.edges = json.dumps([key_of(obj, edge)])
            rebuild(obj)
        self.grabbed = nearest_on(obj, self.region, self.rv3d, edge, self.mouse)
        self.start_drag(obj)

    def press_face(self, obj, more):
        found = face_under(obj, self.region, self.rv3d, self.mouse)
        if found is None or more:
            return
        face, point, normal = found
        settings = obj.geonel
        if settings.face and self.on_face is not None:
            if settings.shown:  # the mesh is no longer numbered as the base: is it the face as it was moved?
                at, n = Vector(self.on_face[0]), Vector(self.on_face[1])
                same = Vector(normal).dot(n) > 0.999 and abs((Vector(point) - at).dot(n) - settings.shown) < 1e-3 * base_of(obj).size
            else:
                same = face == chosen_face(obj)
            if same:
                return self.start_drag(obj)
        if settings.shown:
            self.finish(obj)
            found = face_under(obj, self.region, self.rv3d, self.mouse)
            if found is None:
                return
            face, point, normal = found
        settings.edges = "[]"
        self.grabbed = None
        settings.face = json.dumps(base_of(obj).face_key(face))
        self.on_face = (point, normal)
        rebuild(obj)
        self.start_drag(obj)

    def start_drag(self, obj):
        """The value follows the mouse from here: outwards from an edge, or along the normal of a face."""
        value = obj.geonel.radius
        if obj.geonel.face:
            if self.on_face is None:
                return
            point, normal = self.on_face
            start = along_normal(obj, self.region, self.rv3d, self.mouse, point, normal)
            self.drag = (Vector(self.mouse), value, None, start)
        else:
            found = handle_of(obj, self.region, self.rv3d, self.scale, self.grabbed)
            if found is None:
                return
            self.drag = (Vector(self.mouse), value, found[1], found[2])
        self.pulled = False
        self.typed = ""

    def release(self, obj):
        if self.drag is None:
            return
        self.drag = None
        if obj.geonel.message and obj.geonel.radius != obj.geonel.shown:
            set_value(obj, obj.geonel.shown)  # back to the last that could be made
        remember(obj, "丸め・面取り・押し引き")

    def type(self, event, obj):
        """Digits make the value: 2.5, -1 and so on."""
        if event.type == "BACK_SPACE":
            self.typed = self.typed[:-1]
        elif event.unicode and event.unicode in "0123456789.-":
            self.typed += event.unicode
        else:
            return False
        try:
            set_value(obj, float(self.typed or 0))
        except ValueError:  # ("-" or "." so far)
            pass
        return True

    def modal(self, context, event):
        try:
            obj = self.obj
            if obj is None:
                return self.done(context)
            if event.type == "MOUSEMOVE":
                self.mouse = (event.mouse_x - self.region.x, event.mouse_y - self.region.y)
                self.area.tag_redraw()
                if self.drag is not None:
                    start, value, way, per_pixel = self.drag
                    moved = Vector(self.mouse) - start
                    if self.pulled or moved.length > 4 * self.scale:
                        self.pulled = True
                        if way is None:  # a face: per_pixel holds where along the normal the drag began
                            far = along_normal(obj, self.region, self.rv3d, self.mouse, *self.on_face) - per_pixel
                        else:
                            far = moved.dot(way) * per_pixel
                        new = value + far * (0.1 if event.shift else 1.0)
                        set_value(obj, round(new, 1 if event.ctrl else 2))
                    return {"RUNNING_MODAL"}
                if not self.over_view(event):
                    self.hover = None
                    return {"PASS_THROUGH"}
                self.hover = edge_under(obj, self.region, self.rv3d, self.mouse, 12 * self.scale)
                found = None if self.hover is not None else face_under(obj, self.region, self.rv3d, self.mouse)
                self.hover_face = None if found is None else found[0]
                return {"PASS_THROUGH"}
            if event.type == "LEFTMOUSE" and event.value == "RELEASE" and self.drag is not None:
                self.release(obj)
                return {"RUNNING_MODAL"}
            if event.value != "PRESS":
                return {"PASS_THROUGH"}
            self.area.tag_redraw()
            if event.type in {"RET", "NUMPAD_ENTER", "RIGHTMOUSE"}:
                if pending(obj):
                    self.finish(obj)
                    return {"RUNNING_MODAL"}
                return self.done(context)
            if event.type == "ESC":
                if pending(obj) or self.drag:
                    self.drag, self.typed, self.grabbed, self.on_face = None, "", None, None
                    drop(obj)
                    remember(obj, "丸めをやめる")
                    return {"RUNNING_MODAL"}
                return self.done(context)
            if not self.over_view(event):
                return {"PASS_THROUGH"}  # (the panels stay usable)
            if event.type == "LEFTMOUSE" and not event.alt:
                self.press(context, event, obj)
                return {"RUNNING_MODAL"}
            if not event.ctrl and not event.alt and pending(obj) and self.type(event, obj):
                return {"RUNNING_MODAL"}
            return {"PASS_THROUGH"}  # (turning and zooming the view, undo)
        except ReferenceError:
            return self.done(context)


def made_of_base(obj):
    """made_of() of the object as it came: nothing done to it yet."""
    return hashlib.sha1(repr([]).encode()).hexdigest()


def remember(obj, message):
    """An undo step, only when the shape is not the one of the last: every Ctrl+Z is then seen."""
    made = made_of(obj)
    if made != (obj.geonel.pushed or made_of_base(obj)):
        obj.geonel.pushed = made  # (undone with the rest, so it always tells of the step one is at)
        bpy.ops.ed.undo_push(message=message)


def toggle(obj, edge):
    b, others = base_of(obj), others_of(obj)
    keys = keys_of(obj)
    kept = [k for k in keys if b.find(k, others) != edge]
    if len(kept) == len(keys):
        kept.append(key_of(obj, edge))
    obj.geonel.edges = json.dumps(kept)
    rebuild(obj)


class GEONEL_PT_panel(bpy.types.Panel):
    bl_label = "geonel"
    bl_idname = "GEONEL_PT_panel"
    bl_space_type = "VIEW_3D"
    bl_region_type = "UI"
    bl_category = "geonel"

    def draw(self, context):
        layout = self.layout
        layout.operator("geonel.import_step", text="STEP を読む")
        row = layout.row(align=True)
        row.operator("geonel.add_box", text="試しの箱")
        row.operator("geonel.add_cylinder", text="試しの円柱")
        obj = context.active_object
        curves = len(curves_of(context))
        if curves:
            column = layout.column(align=True)
            if curves <= 3:
                column.operator("geonel.sweep", text={1: "パイプ", 2: "スイープ（1 レール）", 3: "スイープ（2 レール）"}[curves])
            if curves >= 2:
                column.operator("geonel.loft", text="ロフト")
            if curves <= 2:
                column.operator("geonel.revolve", text="回転体" if curves == 1 else "回転体（最後の直線が軸）")
            if curves > 1:
                layout.label(text="スイープと軸: 最後に Shift+クリック")
        if not is_ours(obj):
            return
        settings = obj.geonel
        if settings.source:
            box = layout.box()
            if settings.kind == "LOFT":
                for i, section in enumerate(settings.sections):
                    row = box.row(align=True)
                    row.prop(section, "curve", text=str(i + 1))
                    move = row.operator("geonel.section_move", text="", icon="TRIA_UP")
                    move.index, move.by = i, -1
                    move = row.operator("geonel.section_move", text="", icon="TRIA_DOWN")
                    move.index, move.by = i, 1
                box.prop(settings, "style")
                box.prop(settings, "closed_loft")
                box.prop(settings, "cap")
            elif settings.kind == "REVOLVE":
                box.prop(settings, "profile")
                box.prop(settings, "axis_curve")
                if settings.axis_curve is None:
                    box.prop(settings, "axis", expand=True)
                    box.column().prop(settings, "axis_origin")
                box.prop(settings, "angle")
            else:
                box.prop(settings, "rail")
                if settings.section is not None:
                    box.prop(settings, "rail2")
                box.prop(settings, "section")
                if settings.section is None:
                    box.prop(settings, "pipe_radius")
                elif settings.rail2 is None:
                    box.prop(settings, "twist")
                else:
                    box.prop(settings, "keep_height")
            if settings.source_note:
                note = box.column()
                note.alert = True
                for line in textwrap.wrap(settings.source_note, 36):
                    note.label(text=line)
        layout.prop(context.scene, "geonel_show_edges")
        layout.label(text="ブール（相手 → Shift+本体 の順に選ぶ）")
        row = layout.row(align=True)
        for operation, name, _ in OPERATIONS:
            row.operator("geonel.boolean", text=name).operation = operation
        layout.operator("geonel.tool", text="丸め・押し引き (B)", icon="MOD_BEVEL")
        layout.label(text="選んだ面: 1" if settings.face else f"選んだ辺: {len(keys_of(obj))} 本")
        layout.prop(settings, "radius", text="押し引きの距離" if settings.face else "半径")
        if settings.message:
            box = layout.box()
            box.alert = True
            for line in textwrap.wrap(settings.message, 38):
                box.label(text=line)
            if settings.radius and abs(settings.shown - settings.radius) > 1e-6:
                box.label(text=f"表示は {settings.shown:.3f} のまま")
        else:
            layout.label(text=f"{settings.milliseconds:.0f} ms")

        if settings.steps:
            layout.label(text="操作の積み重ね（上から順）")
        for i, step in enumerate(settings.steps):
            box = layout.box()
            row = box.row(align=True)
            row.prop(step, "enabled", text="")
            if step.kind == "BLEND":
                row.label(text=f"{'丸め' if step.value >= 0 else '面取り'} {len(json.loads(step.keys))} 辺")
            elif step.kind == "PUSH":
                row.label(text="押し引き 1 面")
            else:
                row.label(text=f"ブール {dict((o, n) for o, n, _ in OPERATIONS)[step.operation]}")
            move = row.operator("geonel.step_move", text="", icon="TRIA_UP")
            move.index, move.by = i, -1
            move = row.operator("geonel.step_move", text="", icon="TRIA_DOWN")
            move.index, move.by = i, 1
            row.operator("geonel.step_remove", text="", icon="X").index = i
            if step.kind == "BLEND":
                box.prop(step, "value")
            elif step.kind == "PUSH":
                box.prop(step, "value", text="距離")
            else:
                box.prop(step, "operation", expand=False, text="")
                box.prop(step, "target", text="")
            if step.note:
                note = box.column()
                note.alert = True
                for line in textwrap.wrap(step.note, 36):
                    note.label(text=line)
        layout.operator("geonel.export_step", text="STEP に書く")


CLASSES = (Step, Section, Settings, GEONEL_OT_import, GEONEL_OT_box, GEONEL_OT_cylinder, GEONEL_OT_sweep, GEONEL_OT_loft, GEONEL_OT_revolve, GEONEL_OT_section_move, GEONEL_OT_boolean, GEONEL_OT_step_move,
           GEONEL_OT_step_remove, GEONEL_OT_export, GEONEL_OT_tool, GEONEL_PT_panel)


def import_menu(self, context):
    self.layout.operator("geonel.import_step", text="STEP (.step) - geonel")


_keys = []
_drawn = []


def register():
    for c in CLASSES:
        bpy.utils.register_class(c)
    bpy.types.Object.geonel = PointerProperty(type=Settings)
    bpy.types.Scene.geonel_show_edges = BoolProperty(name="エッジを表示", default=True)
    bpy.types.TOPBAR_MT_file_import.append(import_menu)
    _drawn.append(bpy.types.SpaceView3D.draw_handler_add(draw_edges, (), "WINDOW", "POST_VIEW"))
    keyconfig = bpy.context.window_manager.keyconfigs.addon
    bpy.app.handlers.depsgraph_update_post.append(follow)
    if keyconfig:  # (none without a screen)
        keymap = keyconfig.keymaps.new(name="Object Mode")
        # B, as in Plasticity; with no geonel solid active the key stays Blender's box select
        _keys.append((keymap, keymap.keymap_items.new("geonel.tool", "B", "PRESS")))


def unregister():
    if GEONEL_OT_tool.running is not None:
        try:
            GEONEL_OT_tool.running.done(bpy.context)
        except ReferenceError:  # Blender took the operator away first
            GEONEL_OT_tool.running = None
    for keymap, item in _keys:
        keymap.keymap_items.remove(item)
    _keys.clear()
    bpy.app.handlers.depsgraph_update_post.remove(follow)
    for handle in _drawn:
        bpy.types.SpaceView3D.draw_handler_remove(handle, "WINDOW")
    _drawn.clear()
    bpy.types.TOPBAR_MT_file_import.remove(import_menu)
    del bpy.types.Scene.geonel_show_edges
    del bpy.types.Object.geonel
    for c in reversed(CLASSES):
        bpy.utils.unregister_class(c)
    core.forget()
