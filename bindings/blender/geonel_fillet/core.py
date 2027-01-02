# The part that knows geonel and not Blender: solids read from STEP bytes, the steps made on them (rounding, cutting flat,
# Booleans with another solid), and the edges a step is told by.
from __future__ import annotations

import hashlib
import math
from array import array
from typing import List, NamedTuple, Optional, Sequence, Tuple

import geonel as gn
from geonel import _native as N

Point = Tuple[float, float, float]
# a rigid move and a scale of its own along each axis: the three columns of R*S, then where the origin goes
Matrix = Tuple[float, ...]
IDENTITY: Matrix = (1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0)


class Refusal(Exception):
    pass


def apply_matrix(m: Matrix, p: Sequence[float]) -> Point:
    return tuple(m[i] * p[0] + m[3 + i] * p[1] + m[6 + i] * p[2] + m[9 + i] for i in range(3))


def invert_point(m: Matrix, p: Sequence[float]) -> Point:
    d = [p[i] - m[9 + i] for i in range(3)]
    return tuple(sum(m[3 * k + i] * d[i] for i in range(3)) / sum(m[3 * k + i] ** 2 for i in range(3)) for k in range(3))


class Key(NamedTuple):
    """How a chosen edge is kept in the file: not by its number, but by where it is. of/there: an edge that a Boolean
    made is also kept as it is seen from the other solid, so that it is found again when that one is moved."""

    middle: Point
    length: float
    points: Tuple[Point, ...] = ()
    of: str = ""
    there: Tuple[Point, ...] = ()
    number: int = -1  # among the `count` edges the solid had: used when curves it is made from are changed
    count: int = 0
    kind: str = ""


class FaceKey(NamedTuple):
    """How a chosen face is kept in the file: a point of it, the way out of the solid there, its area."""

    point: Point
    normal: Point
    area: float
    number: int = -1  # among the `count` faces the solid had
    count: int = 0


def _same_solid(shapes, other) -> bool:
    """Whether the one shape of `shapes` is the solid `other`, by volume and box (for two ways of one push)."""
    if len(shapes) != 1 or shapes[0].kind != "solid" or other.kind != "solid" or shapes[0].face_count >= other.face_count:
        return False
    a, b = shapes[0].box(), other.box()
    return abs(shapes[0].volume - other.volume) <= 1e-9 * abs(other.volume) \
        and all(math.dist(p, q) <= 1e-7 * math.dist(*b) for p, q in zip(a, b))


def _near_pieces(p: Point, pieces) -> float:
    best = math.inf
    for a, b in pieces:
        d = [b[i] - a[i] for i in range(3)]
        n = sum(x * x for x in d)
        t = 0.0 if n == 0 else max(0.0, min(1.0, sum((p[i] - a[i]) * d[i] for i in range(3)) / n))
        best = min(best, math.dist(p, [a[i] + d[i] * t for i in range(3)]))
    return best


class State:
    """The solids as they are after some steps, with their edges (numbered through all of them) and the lines they are
    drawn with. sig: the same sig is the same solids."""

    def __init__(self, shapes, sig: str) -> None:
        self.shapes = list(shapes)
        self.sig = sig
        self.born: dict = {}  # name of a tool -> the lines of the edges its Boolean made
        self.edges: dict = {}
        self.lines: dict = {}
        self.of: dict = {}  # edge number -> (which solid, its own number there)
        n = 0
        for k, shape in enumerate(self.shapes):
            lines = edge_lines(shape)
            for e in shape.edges():
                self.edges[n] = e
                self.lines[n] = lines.get(e.edge, [])
                self.of[n] = (k, e.edge)
                n += 1
        self.faces: dict = {}
        self.face_of: dict = {}  # face number (through all the solids) -> (which solid, its own number there)
        n = 0
        for k, shape in enumerate(self.shapes):
            for f in shape.faces():
                self.faces[n + f.face] = f
                self.face_of[n + f.face] = (k, f.face)
            n += shape.face_count
        boxes = [s.box() for s in self.shapes]
        low = [min(b.min[i] for b in boxes) for i in range(3)]
        high = [max(b.max[i] for b in boxes) for i in range(3)]
        self.centre = tuple((a + b) / 2 for a, b in zip(low, high))
        self.size = math.dist(low, high)

    @property
    def volume(self) -> float:
        return sum(s.volume for s in self.shapes)

    def key(self, edge: int) -> Key:
        e = self.edges[edge]
        pieces = self.lines[edge]
        picks = [pieces[min(len(pieces) - 1, len(pieces) * k // 5)] for k in range(5)] if pieces else []
        return Key(tuple(e.middle), e.length, tuple(tuple((a[i] + b[i]) / 2 for i in range(3)) for a, b in picks),
                   number=edge, count=len(self.edges), kind=e.kind)

    def find(self, key: Key, others: Optional[dict] = None) -> Optional[int]:
        """The edge at this place, or None. others: name -> Matrix of the solids of the Booleans, as they stand now."""
        if key.of and others and key.of in others:
            m = others[key.of]
            moved = [apply_matrix(m, p) for p in key.there]
            found = self._find(moved[0], key.length, moved[1:])
            if found is not None:
                return found
            found = self._nearest_born(key.of, moved[0], key.length)
            if found is not None:
                return found
        found = self._find(key.middle, key.length, key.points)
        # Nothing lies where it lay (a curve the solid is made from was changed). With as many edges as before and no
        # Boolean in between, the solid is built the same way and the edge keeps its number.
        if found is None and not self.born and key.count == len(self.edges) and key.number in self.edges \
                and self.edges[key.number].kind == key.kind:
            return key.number
        return found

    def _nearest_born(self, name, middle, length) -> Optional[int]:
        """Of the edges the Boolean with this tool made: the one that is clearly the nearest to where the edge should
        be. (Where the tool meets a face, moving the tool along that direction does not move the edge with it.)"""
        born = self.born.get(name)
        if not born:
            return None
        near = 2e-3 * self.size
        cost = sorted((math.dist(e.middle, middle) + abs(e.length - length), n) for n, e in self.edges.items()
                      if all(_near_pieces(p, born) <= near for piece in self.lines[n] for p in piece))
        if cost and cost[0][0] <= 0.25 * self.size and (len(cost) == 1 or cost[1][0] > 2 * cost[0][0] + near):
            return cost[0][1]
        return None

    def _find(self, middle, length, points) -> Optional[int]:
        if not self.edges:
            return None
        far, edge = min((math.dist(e.middle, middle) + abs(e.length - length), n) for n, e in self.edges.items())
        if far <= 1e-6 * self.size:
            return edge
        # an earlier value was changed: the edge may be shorter or longer now, but lies where it lay
        if not points:
            return None
        near = 2e-3 * self.size
        found = []
        for n, pieces in self.lines.items():
            on = sum(_near_pieces(p, pieces) <= near for p in points)
            if on >= 0.6 * len(points):
                found.append((-on, abs(self.edges[n].length - length), n))
        return min(found)[2] if found else None

    def face_key(self, face: int) -> FaceKey:
        f = self.faces[face]
        return FaceKey(tuple(f.point), tuple(f.normal), f.area, face, len(self.faces))

    def find_face(self, key: FaceKey) -> Optional[int]:
        """The face as it was; else one in the same plane facing the same way; else, with as many faces as before and
        no Boolean in between, the one with its number."""
        def same_way(f, least):
            return sum(a * b for a, b in zip(f.normal, key.normal)) > least

        near = 1e-5 * self.size
        for n, f in self.faces.items():
            if same_way(f, 1 - 1e-6) and math.dist(f.point, key.point) <= near and abs(f.area - key.area) <= 1e-6 * key.area:
                return n
        flat = sorted((math.dist(f.point, key.point), n) for n, f in self.faces.items()
                      if same_way(f, 1 - 1e-6) and abs(sum((a - b) * d for a, b, d in zip(f.point, key.point, key.normal))) <= near)
        if flat:  # (a plane cut into several faces: only one that is clearly the nearest is taken)
            return flat[0][1] if len(flat) == 1 or flat[0][0] < 0.5 * flat[1][0] else None
        if not self.born and key.count == len(self.faces) and key.number in self.faces and same_way(self.faces[key.number], 0.9):
            return key.number
        return None

    def push(self, face: int, distance: float) -> list:
        """The solids with this face pushed out (distance > 0) or in."""
        k, local = self.face_of[face]
        shape = self.shapes[k]
        result = gn.cad.push_pull(face=shape.face(local), distance=distance)
        if not result.ok:
            raise Refusal(result.why)
        made = list(result.shapes)
        # Where the walls beside the face go on as new faces, a line is left where the face was. "extend" makes the
        # walls longer instead; it is taken only when it gives the same solid (slanted neighbours would not).
        if len(made) == 1 and made[0].face_count > shape.face_count:
            longer = gn.cad.push_pull(face=shape.face(local), distance=distance, neighbours="extend")
            if longer.ok and _same_solid(longer.shapes, made[0]):
                made = list(longer.shapes)
        return self.shapes[:k] + made + self.shapes[k + 1:]

    def blend(self, edges: Sequence[int], value: float) -> list:
        """The solids with these edges rounded (value > 0: the radius) or cut off flat (value < 0: the distance)."""
        out = []
        for k, shape in enumerate(self.shapes):
            chosen = [shape.edge(self.of[e][1]) for e in edges if self.of[e][0] == k]
            if not chosen:
                out.append(shape)
                continue
            if value > 0:
                result = gn.cad.fillet_edge(edges=chosen, radius=value)
            else:
                result = gn.cad.chamfer_edge(edges=chosen, distance=-value)
            if not result.ok:
                raise Refusal(result.why)
            out.extend(result.shapes)
        return out


def placed(shape, m: Matrix):
    """The shape, scaled along its own axes, turned and moved."""
    columns = [m[0:3], m[3:6], m[6:9]]
    scales = [math.hypot(*c) for c in columns]
    if min(scales) < 1e-9:
        raise Refusal("the other solid has no size along an axis")
    turn = [[x / s for x in c] for c, s in zip(columns, scales)]
    for i, j in ((0, 1), (1, 2), (2, 0)):
        if abs(sum(a * b for a, b in zip(turn[i], turn[j]))) > 1e-4:
            raise Refusal("the two objects are sheared against each other (scale the target evenly, or apply its scale)")
    x, y, z = turn
    cross = (x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0])
    if sum(a * b for a, b in zip(cross, z)) < 0:
        raise Refusal("a mirrored object cannot be used (apply its scale)")
    if any(abs(s - 1) > 1e-9 for s in scales):
        result = gn.cad.scale_nu(shapes=shape, origin=(0, 0, 0), x=scales[0], y=scales[1], z=scales[2])
        if not result.ok:
            raise Refusal(result.why)
        shape = result.shape
    if any(abs(a - b) > 1e-9 for a, b in zip((*x, *y, *z, *m[9:12]), IDENTITY)):
        # x, y made square to the last digit (Blender keeps single precision)
        x = [a / math.hypot(*x) for a in x]
        dot = sum(a * b for a, b in zip(x, y))
        y = [b - dot * a for a, b in zip(x, y)]
        y = [a / math.hypot(*y) for a in y]
        t = list(m[9:12])
        result = gn.cad.orient_3pt(shapes=shape, from_=[(0, 0, 0), (1, 0, 0), (0, 1, 0)],
                                   to=[t, [a + b for a, b in zip(t, x)], [a + b for a, b in zip(t, y)]])
        if not result.ok:
            raise Refusal(result.why)
        shape = result.shape
    return shape


class Blend(NamedTuple):
    keys: Tuple[Key, ...]
    value: float


class Push(NamedTuple):
    key: FaceKey
    value: float


class Boolean(NamedTuple):
    operation: str  # "DIFFERENCE", "UNION", "INTERSECT"
    tool: State
    matrix: Matrix  # where the tool stands, seen from the solid it works on
    name: str  # of the tool


def describe(op) -> tuple:
    """What of an op changes the shape."""
    if isinstance(op, Blend):
        return ("blend", op.keys, op.value)
    if isinstance(op, Push):
        return ("push", op.key, op.value)
    return (op.operation, op.tool.sig, op.matrix)


def _sig(before: str, op) -> str:
    what = describe(op) + ((op.name,) if isinstance(op, Boolean) else ())
    return hashlib.sha1((before + repr(what)).encode()).hexdigest()


def _make(before: State, op, others: dict, sig: str) -> Tuple[State, str]:
    """(the state after the step, what to tell of it)."""
    if isinstance(op, Blend):
        edges = [before.find(k, others) for k in op.keys]
        lost = sum(e is None for e in edges)
        note = f"{lost} of its edges are not there any more" if lost else ""
        edges = [e for e in edges if e is not None]
        if not edges or op.value == 0:
            return before, note
        after = State(before.blend(edges, op.value), sig)
        after.born = before.born
        return after, note
    if isinstance(op, Push):
        face = before.find_face(op.key)
        if face is None:
            return before, "the face is not there any more"
        if op.value == 0:
            return before, ""
        after = State(before.push(face, op.value), sig)
        after.born = before.born
        return after, ""
    tools = [placed(s, op.matrix) for s in op.tool.shapes]
    if op.operation == "UNION":
        result = gn.cad.boolean_union(shapes=before.shapes + tools)
    elif op.operation == "DIFFERENCE":
        result = gn.cad.boolean_difference(shapes=before.shapes, tools=tools)
    else:  # each body with each body of the tool: what two bodies of one side have in common is not asked
        out, why = [], "nothing is left"
        for a in before.shapes:
            for b in tools:
                result = gn.cad.boolean_intersection(shapes=[a, b])
                if result.ok:
                    out.extend(result.shapes)
                elif "nothing is left" not in result.why:
                    raise Refusal(result.why)
        if not out:
            raise Refusal(why)
        return _born(before, State(out, sig), op.name), ""
    if not result.ok:
        if "nothing is taken off" in result.why:
            return before, "the tool does not reach the solid"
        raise Refusal(result.why)
    return _born(before, State(result.shapes, sig), op.name), ""


def _born(before: State, after: State, name: str) -> State:
    near = 2e-3 * after.size
    was = [piece for pieces in before.lines.values() for piece in pieces]
    new = [piece for pieces in after.lines.values()
           if any(_near_pieces(p, was) > near for piece in pieces for p in piece) for piece in pieces]
    after.born = {**before.born, name: new}
    return after


_states: dict = {}


def _keep(key, value):
    _states[key] = value  # (the last used is the last to go)
    while len(_states) > 64:
        _states.pop(next(iter(_states)))
    return value


def read(step: bytes) -> State:
    """The solid of STEP bytes. Always read from them, so the same bytes give the same edges."""
    sig = hashlib.sha1(step).hexdigest()
    found = _states.pop(sig, None)
    if found is None:
        result = gn.cad.open(step)
        if not result.ok:
            raise ValueError(result.why)
        shapes = [s for s in result.shapes if s.kind in ("solid", "sheet")]  # (a sweep of an open section is a sheet)
        if not shapes:
            raise ValueError("the data holds no solid and no surface")
        found = State(shapes, sig), ""
    return _keep(sig, found)[0]


def step_on(before: State, op, others: dict) -> Tuple[State, str]:
    """(state, what to tell). A step that is refused leaves the state as it was and says why, with "refused: " first."""
    sig = _sig(before.sig + repr(sorted(others.items())), op)
    found = _states.pop(sig, None)
    if found is None:
        try:
            found = _make(before, op, others, sig)
        except Refusal as e:
            found = before, f"refused: {e}"
    return _keep(sig, found)


def run(step: bytes, ops) -> Tuple[List[State], List[str]]:
    """The state before each step and after the last, and what there is to tell of each step."""
    states, notes, others = [read(step)], [], {}
    for op in ops:
        if isinstance(op, Boolean):
            others[op.name] = op.matrix
        state, note = step_on(states[-1], op, others)
        states.append(state)
        notes.append(note)
    return states, notes


def _on_lines(state: State, points) -> bool:
    near = 2e-3 * state.size
    return all(any(_near_pieces(p, pieces) <= near for pieces in state.lines.values()) for p in points)


def key_of(states: List[State], ops, edge: int) -> Key:
    """The key of an edge of the last state. One that a Boolean made is also kept as the other solid sees it."""
    key = states[-1].key(edge)
    for i in range(len(ops) - 1, -1, -1):
        op = ops[i]
        if isinstance(op, Boolean) and not _on_lines(states[i], key.points) and _on_lines(states[i + 1], key.points):
            there = tuple(invert_point(op.matrix, p) for p in (key.middle, *key.points))
            return key._replace(of=op.name, there=there)
    return key


# ---- curves and what is swept along them
# A curve is told as plain data, in one of three forms:
#   ("poly", points, closed)                                        straight pieces
#   ("nurbs", points, degree, multiplicities, knots, weights, closed)  a B-spline, rational when weights is not None
#   ("through", points, closed)                                     a smooth curve through the points


def _bspline_step(points, degree, mults, knots, weights, closed) -> bytes:
    """A STEP file holding one B-spline curve: geonel 0.2.0 makes a curve with knots of its own from nothing else."""
    lines = [f"CARTESIAN_POINT('',({float(p[0])!r},{float(p[1])!r},{float(p[2])!r}))" for p in points]
    ref = "(" + ",".join(f"#{i + 1}" for i in range(len(points))) + ")"
    m = "(" + ",".join(map(str, mults)) + ")"
    k = "(" + ",".join(repr(float(x)) for x in knots) + ")"
    end = ".T." if closed else ".F."
    if weights is None:
        lines.append(f"B_SPLINE_CURVE_WITH_KNOTS('',{degree},{ref},.UNSPECIFIED.,{end},.F.,{m},{k},.UNSPECIFIED.)")
    else:
        w = "(" + ",".join(repr(float(x)) for x in weights) + ")"
        lines.append(f"(BOUNDED_CURVE() B_SPLINE_CURVE({degree},{ref},.UNSPECIFIED.,{end},.F.) B_SPLINE_CURVE_WITH_KNOTS({m},{k},.UNSPECIFIED.)"
                     f" CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({w}) REPRESENTATION_ITEM(''))")
    lines.append(f"GEOMETRIC_CURVE_SET('curve',(#{len(lines)}))")
    body = "".join(f"#{i + 1}={line};\n" for i, line in enumerate(lines))
    return ("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\n"
            "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n" + body + "ENDSEC;\nEND-ISO-10303-21;\n").encode()


def _one(result):
    if not result.ok:
        raise Refusal(result.why)
    if len(result.shapes) != 1:
        raise Refusal(f"{len(result.shapes)} shapes came out, not one")
    return result.shape


def curve_of(spec):
    kind = spec[0]
    if kind == "poly":
        _, points, closed = spec
        if len(points) < 2:
            raise Refusal("a curve needs two points")
        return _one(gn.cad.polyline(points=list(points), closed=closed))
    if kind == "nurbs":
        return _one(gn.cad.open(_bspline_step(*spec[1:])))
    _, points, closed = spec
    return _one(gn.cad.interp_crv(points=list(points), closed=closed))


def sweep(rails, section, radius: float = 1.0, twist: float = 0.0, keep_height: bool = False) -> bytes:
    """STEP bytes of: a pipe round one rail (no section), or the section swept along one rail or two."""
    rails = [curve_of(r) for r in rails]
    if section is None:
        if len(rails) != 1:
            raise Refusal("two rails need a section")
        result = gn.cad.pipe(rail=rails[0], radius=radius)
    elif len(rails) == 1:
        result = gn.cad.sweep1(rail=rails[0], sections=curve_of(section), twist=twist)
    else:
        result = gn.cad.sweep2(rail1=rails[0], rail2=rails[1], sections=curve_of(section), keep_height=keep_height)
    return _one(result).to_step()


def loft(sections, style: str = "smooth", closed: bool = False, cap: bool = True) -> bytes:
    """STEP bytes of the surface through the sections, in this order."""
    if len(sections) < 2:
        raise Refusal("a loft needs two sections")
    curves = [curve_of(s) for s in sections]
    return _one(gn.cad.loft(curves=curves, style=style, closed_loft=closed and len(curves) > 2, cap=cap)).to_step()


def revolve(profile, start: Point, end: Point, degrees: float = 360.0) -> bytes:
    """STEP bytes of the profile turned round the axis from start to end."""
    return _one(gn.cad.revolve(profile=curve_of(profile), axis_start=tuple(start), axis_end=tuple(end), angle=degrees)).to_step()


MAKERS = {"SWEEP": sweep, "LOFT": loft, "REVOLVE": revolve}


def build(spec) -> bytes:
    """spec: (kind, *arguments) of one of the makers."""
    return MAKERS[spec[0]](*spec[1:])


def forget() -> None:
    _states.clear()


def edge_lines(shape) -> dict:
    """edge number -> [(a, b), ...]: the pieces of line it is drawn with."""
    # geonel 0.2.0 does not give the edge of a piece in Shape.mesh(); the library has it (data 6)
    def run():
        if not N.lib.geonel_mesh(shape._number()):
            raise ValueError("the shape cannot be drawn")
        return array("f", N.data(5)), array("I", N.data(6))

    points, edge_of = N.call(run)
    lines: dict = {}
    for i, edge in enumerate(edge_of):
        a, b = points[6 * i : 6 * i + 3], points[6 * i + 3 : 6 * i + 6]
        lines.setdefault(edge, []).append((tuple(a), tuple(b)))
    return lines


class Surface(NamedTuple):
    """Triangles for a mesh whose points are shared between faces."""

    points: List[Point]
    triangles: List[Tuple[int, int, int]]
    normals: List[Point]  # one for each corner of each triangle
    faces: List[int]  # the face of each triangle


def surface(shape) -> Surface:
    mesh = shape.mesh()
    pos, nor, tri = mesh.positions, mesh.normals, mesh.triangles
    box = shape.box()
    grain = max(math.dist(box.min, box.max), 1e-9) * 1e-6
    points: List[Point] = []
    at: dict = {}
    weld: List[int] = []
    for i in range(len(pos) // 3):
        p = (pos[3 * i], pos[3 * i + 1], pos[3 * i + 2])
        cell = tuple(math.floor(c / grain) for c in p)
        found = None
        for dx in (0, -1, 1):
            for dy in (0, -1, 1):
                for dz in (0, -1, 1):
                    for j in at.get((cell[0] + dx, cell[1] + dy, cell[2] + dz), ()):
                        if found is None and math.dist(p, points[j]) <= grain:
                            found = j
        if found is None:
            found = len(points)
            points.append(p)
            at.setdefault(cell, []).append(found)
        weld.append(found)
    triangles, normals, faces = [], [], []
    for t in range(len(tri) // 3):
        corners = tri[3 * t : 3 * t + 3]
        a, b, c = (weld[i] for i in corners)
        if a == b or b == c or c == a:  # (a triangle at a pole)
            continue
        triangles.append((a, b, c))
        normals.extend((nor[3 * i], nor[3 * i + 1], nor[3 * i + 2]) for i in corners)
        faces.append(mesh.faces[t])
    return Surface(points, triangles, normals, faces)


def solids_of(path: str) -> Tuple[List[bytes], List[str]]:
    """The solids of a STEP file, each as STEP bytes of its own; and why some were left out."""
    result = gn.cad.open(path)
    if not result.ok:
        return [], [result.why]
    out, left = [], []
    if result.refused:
        left.append(f"{result.refused} item(s) could not be read: {result.why}")
    for shape in result.shapes:
        if shape.kind != "solid":
            left.append(f"a {shape.kind} was left out (solids only)")
            continue
        try:
            out.append(shape.to_step())
        except gn.Refused as e:
            left.append(e.why)
    return out, left
