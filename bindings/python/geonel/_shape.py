"""Shapes, the answers of the commands of the CAD, and how a command is asked (geonel.cad)."""
from __future__ import annotations

import ctypes as C
import json
import math
import numbers
import os
import unicodedata
import weakref
from array import array
from typing import Any, Dict, List, Mapping, Optional, Sequence, Union

from . import _native as N
from ._types import BoundingBox, Data, Edge, Face, Mesh, Point, Ref

# kinds of arguments (bindings/cad/cad.hpp): these stand for shapes, a number there is a mistake; those name a place on one
_SHAPES = frozenset("SsCcE")
_REFS = frozenset("fFtTaE")


class Refused(Exception):
    """The engine refused, where a value and not an answer is asked for (Result.shape, to_step)."""

    def __init__(self, what: str, kind: str, why: str) -> None:
        super().__init__(f"{what}: {why}")
        self.kind, self.why = kind, why


def read_data(data: Data) -> bytes:
    """A path (str, PathLike) is read; bytes are the content."""
    if isinstance(data, (bytes, bytearray, memoryview)):
        return bytes(data)
    if isinstance(data, str) and data.lstrip().startswith("ISO-10303-21"):
        raise TypeError("a str is the path of a file; give the content of a STEP file as bytes")
    if not isinstance(data, (str, os.PathLike)):
        raise TypeError("a file is a path (str or PathLike) or its content (bytes)")
    with open(data, "rb") as f:
        return f.read()


class Shape:
    """A solid, a sheet, a curve, a point or a mesh that lives in the library, until delete(), `with`, geonel.close()
    or until nothing holds it any more."""

    __slots__ = ("_id", "_free", "kind", "face_count", "volume", "length", "closed", "__weakref__")

    def __init__(self, made: Mapping[str, Any]) -> None:
        self._id: int = made["id"]
        self.kind: str = "mesh" if made.get("poly") else "point" if made.get("dot") else "curve" if made.get("wire") else "sheet" if made.get("sheet") else "solid"
        self.face_count: int = made.get("faces", 0)
        self.volume: float = made.get("volume", 0.0)
        """of a solid"""
        self.length: float = made.get("length", 0.0)
        """of a curve"""
        self.closed: bool = self.kind == "solid" or bool(made.get("closed"))
        self._free = weakref.finalize(self, N.dropped.append, self._id)
        _live.add(self)

    def __repr__(self) -> str:
        what = f"volume={self.volume:.6g}" if self.kind == "solid" else f"length={self.length:.6g}" if self.kind == "curve" else f"faces={self.face_count}"
        return f"<geonel.Shape {self.kind} {what}{'' if self._free.alive else ' deleted'}>"

    def __copy__(self) -> "Shape":
        return self

    def __deepcopy__(self, memo: Any) -> "Shape":
        return self

    def __reduce__(self) -> Any:
        raise TypeError("a Shape lives in this process: write it with to_step() and read it with geonel.cad.open()")

    def __enter__(self) -> "Shape":
        return self

    def __exit__(self, *exc: object) -> None:
        self.delete()

    def delete(self) -> None:
        """Lets go of the shape."""
        def run() -> None:
            if self._free.detach():
                N.lib.geonel_drop(self._id)
        N.call(run)

    def _number(self) -> int:  # (on the engine's thread)
        if not self._free.alive:
            raise TypeError("this shape was deleted")
        return self._id

    def _ask(self, fn: str) -> Dict[str, Any]:
        def run() -> Dict[str, Any]:
            getattr(N.lib, fn)(self._number())
            r = N.told()
            if not r["ok"]:
                raise Refused(fn[len("geonel_cad_"):], r["kind"], r["why"])
            return r  # type: ignore[no-any-return]
        return N.call(run)

    def box(self) -> BoundingBox:
        t = self._ask("geonel_cad_info")["box"]
        return BoundingBox((t[0], t[1], t[2]), (t[3], t[4], t[5]))

    def area(self) -> float:
        return float(self._ask("geonel_cad_info")["area"])

    def faces(self) -> List[Face]:
        return [Face(f["face"], tuple(f["point"]), tuple(f["normal"]), f["area"]) for f in self._ask("geonel_cad_faces")["faces"]]  # type: ignore[arg-type]

    def edges(self) -> List[Edge]:
        return [Edge(e["edge"], e["kind"], e.get("angle", 0.0), e["length"], tuple(e["begin"]), tuple(e["middle"]), tuple(e["end"])) for e in self._ask("geonel_cad_edges")["edges"]]  # type: ignore[arg-type]

    def mesh(self) -> Mesh:
        """Triangles to draw it with."""
        def run() -> Mesh:
            if not N.lib.geonel_mesh(self._number()):
                raise Refused("mesh", "internal", "the shape cannot be drawn")
            return Mesh(array("f", N.data(0)), array("f", N.data(1)), array("I", N.data(2)), array("I", N.data(3)), array("f", N.data(5)))
        return N.call(run)

    def face(self, face: Optional[int] = None, *, near: Optional[Point] = None, normal: Optional[Point] = None) -> Ref:
        """A face of this shape, by its number (faces()) or by a point near it. normal: which side is out, of an open sheet."""
        return _ref(self, face=face, near=near, normal=normal)

    def edge(self, edge: Optional[int] = None, *, near: Optional[Point] = None, radius: Optional[float] = None) -> Ref:
        """An edge of this shape, by its number (edges()) or by a point near it; radius: one of its own (FilletEdge)."""
        return _ref(self, edge=edge, near=near, radius=radius)

    def at(self, near: Point, *, edge: Optional[int] = None, face: Optional[int] = None, value: Optional[float] = None, reverse: Optional[bool] = None) -> Ref:
        """A place on a curve, an edge or a face of this shape."""
        return _ref(self, near=near, edge=edge, face=face, value=value, reverse=reverse)

    def to_step(self) -> bytes:
        """The STEP file of the shape; it is read back and held against the shape first (Refused if it is not the same)."""
        return to_step(self)

    def to_stl(self, *, distance: float = 0, angle: float = 0) -> bytes:
        return to_stl(self, distance=distance, angle=angle)

    def to_obj(self, *, distance: float = 0, angle: float = 0) -> bytes:
        return to_obj(self, distance=distance, angle=angle)

    def save(self, path: "Union[str, os.PathLike[str]]") -> None:
        """Writes a .step, .stp, .stl or .obj file."""
        save(path, self)


_live: "weakref.WeakSet[Shape]" = weakref.WeakSet()


def _ref(shape: Shape, **what: Any) -> Ref:
    r: Dict[str, Any] = {"shape": shape}
    r.update((k, v) for k, v in what.items() if v is not None)
    return r


def close() -> None:
    """Lets go of every shape."""
    def run() -> None:
        for s in list(_live):
            if s._free.detach():
                N.lib.geonel_drop(s._id)
        N.lib.geonel_begin()
    N.call(run)


class Result:
    """What a command of the CAD answered. A refusal is an answer (ok False, kind and why), not an exception."""

    def __init__(self, what: str, ok: bool, kind: str = "", why: str = "", shapes: Optional[List[Shape]] = None,
                 values: Optional[Dict[str, Any]] = None, notes: Optional[List[Dict[str, Any]]] = None, refused: int = 0) -> None:
        self._what, self.ok, self.kind, self.why = what, ok, kind, why
        self.shapes: List[Shape] = shapes or []
        """What the command made. The shapes given to it stay as they are."""
        self.values = values
        """Of a command that answers in numbers."""
        self.notes = notes
        """What else the engine tells of what it made. For the reader: the names may change."""
        self.refused = refused
        """Of open(): how many things of the file were not read."""

    @property
    def shape(self) -> Shape:
        """The one shape that was made. Refused if the command refused, ValueError if it did not make exactly one."""
        if not self.ok:
            raise Refused(self._what, self.kind, self.why)
        if len(self.shapes) != 1:
            raise ValueError(f"{self._what} made {len(self.shapes)} shapes, not one (use .shapes)")
        return self.shapes[0]

    def __repr__(self) -> str:
        if not self.ok:
            return f"<geonel.Result {self._what} refused ({self.kind}): {self.why}>"
        return f"<geonel.Result {self._what} ok shapes={self.shapes}{'' if self.values is None else f' values={self.values}'}>"


# the arguments as JSON: shapes become their numbers. (on the engine's thread)
def _plain(v: Any, name: str) -> Any:
    if isinstance(v, Shape):
        return v._number()
    if hasattr(v, "tolist"):  # numpy, array
        v = v.tolist()
    if isinstance(v, (bool, str)):
        return v
    if isinstance(v, numbers.Real):
        x = int(v) if isinstance(v, numbers.Integral) else float(v)
        if not math.isfinite(x):
            raise TypeError(f"{name}: a finite number is expected")
        return x
    if isinstance(v, Mapping):
        return {k: _plain(x, k) for k, x in v.items() if x is not None}
    if isinstance(v, (bytes, bytearray, memoryview)):
        raise TypeError(f"{name}: bytes cannot be handed over here")
    if isinstance(v, Sequence):
        return [_plain(x, name) for x in v]
    raise TypeError(f"{name}: {v!r} cannot be handed over")


def _made(r: Mapping[str, Any]) -> List[Shape]:
    return [Shape(m) for m in r.get("made", [])]


def run(command: str, kinds: Mapping[str, str], args: Mapping[str, Any]) -> Result:
    """A command of the CAD by its name. args: by the names of the table (bindings/cad); None: left out."""
    given = {k: v for k, v in args.items() if v is not None}
    font: Optional[bytes] = None
    for k, v in list(given.items()):
        kind = kinds[k]
        if kind == "B":
            font = read_data(given.pop(k))
        elif kind == "x" and isinstance(v, str):
            given[k] = unicodedata.normalize("NFC", v)
        else:
            many = v if isinstance(v, (list, tuple)) else [v]
            if kind in _SHAPES and any(isinstance(x, numbers.Real) for x in many):
                raise TypeError(f"{k}: a Shape is expected, not a number")
            if kind in _REFS and any(x and not isinstance(x, Shape) and not (isinstance(x, Mapping) and isinstance(x.get("shape"), Shape)) for x in many):
                raise TypeError(f"{k}: a face, edge or place of a Shape is expected (shape.face(), shape.edge(), shape.at())")

    def job() -> Result:
        text = json.dumps({k: _plain(v, k) for k, v in given.items()}, allow_nan=False)
        if font is not None:
            N.lib.geonel_font(font, len(font))
        try:
            N.lib.geonel_cad(command.encode(), text.encode("utf-8"))
            r = N.told()
        finally:
            if font is not None:
                N.lib.geonel_font(None, 0)
        if not r["ok"]:
            if r["kind"] == "argument":
                raise TypeError(r["why"])
            return Result(command, False, r["kind"], r["why"])
        return Result(command, True, shapes=_made(r), values=r.get("values"), notes=r.get("notes"))
    return N.call(job)


def _read(what: str, content: bytes, kind: Optional[int]) -> Result:
    def job() -> Result:
        if kind is None:
            N.lib.geonel_cad_open(content, len(content))
        else:
            N.lib.geonel_cad_import(kind, content, len(content))
        r = N.told()
        if not r["ok"]:
            return Result(what, False, r["kind"], r["why"])
        return Result(what, True, why=r.get("why", ""), shapes=_made(r), refused=r.get("refused", 0))
    return N.call(job)


def open_step(data: Data) -> Result:
    """The solids, sheets, curves and points of a STEP file, in millimetres."""
    return _read("open", read_data(data), None)


def import_mesh(data: Data, format: Optional[str] = None) -> Result:
    """A mesh file, "stl" or "obj" (of a path: told by its name)."""
    if format is None and isinstance(data, (str, os.PathLike)):
        format = os.path.splitext(os.fspath(data))[1].lower().lstrip(".")
    if format not in ("stl", "obj"):
        raise TypeError('format: "stl" or "obj" is expected')
    return _read("import_mesh", read_data(data), 1 if format == "obj" else 0)


Shapes = Union[Shape, Sequence[Shape]]


def _write(what: str, shapes: Shapes, head: List[float], fn: str) -> bytes:
    many = [shapes] if isinstance(shapes, Shape) else list(shapes)
    if not many or not all(isinstance(s, Shape) for s in many):
        raise TypeError("shapes are expected")

    def job() -> bytes:
        d = head + [float(s._number()) for s in many]
        if not getattr(N.lib, fn)((C.c_double * len(d))(*d), len(d)):
            r = N.told("geonel_app")
            raise Refused(what, r["kind"], r["why"])
        return N.data(8)
    return N.call(job)


def to_step(shapes: Shapes) -> bytes:
    """One STEP file of the shapes, read back and held against them first (Refused if it is not the same)."""
    return _write("to_step", shapes, [], "geonel_write")


def to_stl(shapes: Shapes, *, distance: float = 0, angle: float = 0) -> bytes:
    """distance: at most this far from the shape; angle: at most this much (degrees) between neighbours; 0: of its own choice."""
    return _write("to_stl", shapes, [0.0, float(distance), math.radians(angle)], "geonel_export")


def to_obj(shapes: Shapes, *, distance: float = 0, angle: float = 0) -> bytes:
    return _write("to_obj", shapes, [1.0, float(distance), math.radians(angle)], "geonel_export")


def save(path: "Union[str, os.PathLike[str]]", shapes: Shapes) -> None:
    """Writes the shapes into a .step, .stp, .stl or .obj file."""
    ext = os.path.splitext(os.fspath(path))[1].lower()
    writer = {".step": to_step, ".stp": to_step, ".stl": to_stl, ".obj": to_obj}.get(ext)
    if writer is None:
        raise TypeError("a .step, .stp, .stl or .obj file is expected")
    content = writer(shapes)
    with open(path, "wb") as f:
        f.write(content)
