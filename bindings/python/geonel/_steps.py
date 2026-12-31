"""STEP in, STEP out: boolean, many, split, fillet, chamfer, edges (geonel/entry.hpp). The units are those of the files."""
from __future__ import annotations

import ctypes as C
import math
import numbers
import os
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from . import _native as N
from ._shape import read_data
from ._types import Data, Point

MAX_BYTES = 256 * 1024 * 1024
_OPS = {"union": 0, "intersection": 1, "difference": 2}
_MERGE = {"none": 0, "planes": 1, "all": 2}
_KEEP = {"all": 0, "front": 1, "back": -1}


@dataclass
class Answer:
    """A refusal is an answer (ok False, kind and why), not an exception."""

    ok: bool
    kind: str = ""
    why: str = ""
    empty: bool = False
    """The operation was solved and nothing is left."""
    step: bytes = b""
    """The STEP file of the result; b"" unless ok and not empty."""
    volume: float = 0.0
    faces: int = 0
    solids: int = 0
    unit: str = ""
    unit_in_metres: float = 0.0
    unit_stated: bool = True
    places_differ: bool = False
    sums: float = -1.0
    """How far the volumes miss their identity; -1: not told."""
    touching: int = 0
    unchecked: int = 0
    a: List[Dict[str, Any]] = field(default_factory=list)
    b: List[Dict[str, Any]] = field(default_factory=list)
    seconds: Dict[str, float] = field(default_factory=dict)
    parts: List[Dict[str, Any]] = field(default_factory=list)
    ridges: List[List[float]] = field(default_factory=list)
    choices: List[List[float]] = field(default_factory=list)
    choice_orders: List[List[int]] = field(default_factory=list)
    beyond: Optional[Dict[str, Any]] = None
    fits: Optional[Dict[str, Any]] = None

    def save(self, path: "Union[str, os.PathLike[str]]") -> None:
        """Writes the result into a file. ValueError if there is none (refused, or empty)."""
        if not self.step:
            raise ValueError(f"there is no result to write ({self.why or 'it is empty'})")
        with open(path, "wb") as f:
            f.write(self.step)


@dataclass
class Edges:
    ok: bool
    kind: str = ""
    why: str = ""
    unit: str = ""
    edges: List[Dict[str, Any]] = field(default_factory=list)


_NAMES = {"unitInMetres": "unit_in_metres", "unitStated": "unit_stated", "placesDiffer": "places_differ",
          "choiceOrders": "choice_orders", "cutEdges": "cut_edges", "cutFaces": "cut_faces", "cutDeep": "cut_deep", "cutAt": "cut_at"}


def _snake(v: Any) -> Any:
    if isinstance(v, dict):
        return {_NAMES.get(k, k): _snake(x) for k, x in v.items()}
    return [_snake(x) for x in v] if isinstance(v, list) else v


def _pick(table: Mapping[str, int], name: str, what: str) -> int:
    if name not in table:
        raise TypeError(f"{what}: {', '.join(table)} is expected, got {name!r}")
    return table[name]


def _whole(k: Any, what: str) -> int:
    if isinstance(k, bool) or not isinstance(k, numbers.Integral) or not 0 <= int(k) <= 1000000:
        raise TypeError(f"the number of {what} is a whole number from 0")
    return int(k)


def _positive(v: Any, what: str) -> float:
    if isinstance(v, bool) or not isinstance(v, numbers.Real) or not float(v) > 0 or not math.isfinite(float(v)):
        raise TypeError(f"{what}: a number more than 0 is expected, got {v!r}")
    return float(v)


def _texts(v: Union[Data, Sequence[Data]]) -> List[bytes]:
    if isinstance(v, (str, bytes, bytearray, memoryview, os.PathLike)):
        return [read_data(v)]  # type: ignore[arg-type]
    return [read_data(t) for t in v]


def _call(a: List[bytes], b: List[bytes], ask: Callable[[], None]) -> Tuple[Dict[str, Any], bytes]:
    if sum(map(len, a)) + sum(map(len, b)) > MAX_BYTES:
        return {"ok": False, "kind": "input", "why": f"the files together are larger than {MAX_BYTES} bytes"}, b""

    def job() -> Tuple[Dict[str, Any], bytes]:
        lib = N.lib
        lib.geonel_begin()
        try:
            for side, texts in enumerate((a, b)):
                for t in texts:
                    if not lib.geonel_text(side, t, len(t)):
                        return {"ok": False, "kind": "internal", "why": "out of memory"}, b""
            ask()
            r = N.told("geonel")
            step = C.string_at(lib.geonel_step(), lib.geonel_step_size()) if r["ok"] and lib.geonel_step_size() else b""
            return r, step
        finally:
            lib.geonel_begin()
    return N.call(job)


def _answer(r: Dict[str, Any], step: bytes) -> Answer:
    known = Answer.__dataclass_fields__
    d = {k: v for k, v in _snake(r).items() if k in known and v is not None}
    return Answer(step=step, **d)


def boolean(a: Data, b: Data, op: str, *, solid_a: int = 0, solid_b: int = 0, placed: bool = False, merge: str = "planes") -> Answer:
    """One solid of a, one of b. op: "union", "intersection", "difference". merge: "none", "planes", "all"."""
    o, g, i, j = _pick(_OPS, op, "op"), _pick(_MERGE, merge, "merge"), _whole(solid_a, "a solid"), _whole(solid_b, "a solid")
    return _answer(*_call(_texts(a)[:1], _texts(b)[:1], lambda: N.lib.geonel_boolean(o, i, j, bool(placed), g)))


def many(op: str, a: Union[Data, Sequence[Data]], b: Union[Data, Sequence[Data]] = (), *, placed: bool = False, merge: str = "planes") -> Answer:
    """All solids of the files; of a difference, those of b are taken off those of a."""
    o, g = _pick(_OPS, op, "op"), _pick(_MERGE, merge, "merge")
    return _answer(*_call(_texts(a), _texts(b), lambda: N.lib.geonel_many(o, bool(placed), g)))


def split(a: Union[Data, Sequence[Data]], cutters: Union[Data, Sequence[Data]], *, keep: str = "all", placed: bool = False, merge: str = "planes") -> Answer:
    """Cuts solids with open surfaces. keep: "all", "front", "back"."""
    k, g = _pick(_KEEP, keep, "keep"), _pick(_MERGE, merge, "merge")
    return _answer(*_call(_texts(a), _texts(cutters), lambda: N.lib.geonel_split(k, bool(placed), g)))


def _shaped(a: Data, size: str, value: Optional[float], edges: Sequence[Any], near: Sequence[Point], convex: bool, concave: bool,
            every: bool, solid: int, placed: bool, merge: str, ask: Callable[[float, bool, bool, int, int, int], None]) -> Answer:
    picks = []
    for e in edges:
        one = e if isinstance(e, Mapping) else {"edge": e}
        r = one.get(size)
        picks.append((_whole(one.get("edge"), "an edge"), 0.0 if r is None else _positive(r, size)))
    points = []
    for p in near:
        q = list(p)
        if len(q) != 3 or not all(isinstance(x, numbers.Real) and math.isfinite(x) for x in q):
            raise TypeError("a point of near is [x, y, z]")
        points.append((float(q[0]), float(q[1]), float(q[2])))
    cv, cc = bool(convex or every), bool(concave or every)
    if not picks and not points and not cv and not cc:
        raise TypeError("which edges? (edges, near, all, convex, concave)")
    own = value is None and picks and all(r > 0 for _, r in picks) and not points and not cv and not cc
    common = 0.0 if own else _positive(value, size)
    i, g = _whole(solid, "a solid"), _pick(_MERGE, merge, "merge")

    def run() -> None:
        for k, r in picks:
            N.lib.geonel_pick(k, r)
        for p in points:
            N.lib.geonel_near(*p)
        ask(common, cv, cc, i, int(bool(placed)), g)
    return _answer(*_call(_texts(a)[:1], [], run))


def fillet(a: Data, *, radius: Optional[float] = None, edges: Sequence[Any] = (), near: Sequence[Point] = (), convex: bool = False,
           concave: bool = False, all: bool = False, to_radius: Optional[float] = None, fit_seconds: Optional[float] = None,
           solid: int = 0, placed: bool = False, merge: str = "planes") -> Answer:
    """Rounds edges of one solid. edges: numbers (see edges()) or {"edge": k, "radius": r}; near: points, each takes the
    sharp edge nearest to it. to_radius: for one edge, the radius at its end. fit_seconds: when refused, look for radii
    that can be solved (told in .fits)."""
    to = 0.0 if to_radius is None else _positive(to_radius, "to_radius")
    fit = 0.0 if fit_seconds is None else _positive(fit_seconds, "fit_seconds")
    return _shaped(a, "radius", radius, edges, near, convex, concave, all, solid, placed, merge,
                   lambda r, cv, cc, i, p, g: N.lib.geonel_fillet(i, r, to, cv, cc, fit, p, g))


def chamfer(a: Data, *, distance: Optional[float] = None, edges: Sequence[Any] = (), near: Sequence[Point] = (), convex: bool = False,
            concave: bool = False, all: bool = False, solid: int = 0, placed: bool = False, merge: str = "planes") -> Answer:
    """Cuts edges of one solid off flat. edges: numbers or {"edge": k, "distance": d}."""
    return _shaped(a, "distance", distance, edges, near, convex, concave, all, solid, placed, merge,
                   lambda d, cv, cc, i, p, g: N.lib.geonel_chamfer(i, d, cv, cc, p, g))


def edges(a: Data, *, solid: int = 0, placed: bool = False) -> Edges:
    """The edges of a solid and their numbers."""
    i = _whole(solid, "a solid")
    r, _ = _call(_texts(a)[:1], [], lambda: N.lib.geonel_edges(i, bool(placed)))
    return Edges(r["ok"], r.get("kind", ""), r.get("why", ""), r.get("unit", ""), r.get("edges", []))
