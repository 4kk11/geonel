"""Types of the arguments and of what is told of a shape."""
from __future__ import annotations

import os
from typing import TYPE_CHECKING, Any, Mapping, NamedTuple, Sequence, Tuple, Union

if TYPE_CHECKING:
    from array import array

    from ._shape import Shape

Point = Sequence[float]
"""[x, y, z]"""
Data = Union[str, "os.PathLike[str]", bytes, bytearray, memoryview]
"""A file: a path (str or PathLike), or what is in it (bytes)."""
Ref = Mapping[str, Any]
"""A face, an edge or a place: what Shape.face(), Shape.edge(), Shape.at() give."""
Curve = Union["Shape", Ref]
Curves = Union[Curve, Sequence[Curve]]
FaceRef = Ref
EdgeRef = Ref
EdgeItem = Union["Shape", Ref]
PlaceRef = Ref


class BoundingBox(NamedTuple):
    min: Tuple[float, float, float]
    max: Tuple[float, float, float]


class Face(NamedTuple):
    face: int
    point: Tuple[float, float, float]
    normal: Tuple[float, float, float]
    area: float


class Edge(NamedTuple):
    edge: int
    kind: str  # "convex", "concave", "smooth", "seam", "mixed", "open"
    angle: float  # degrees between the normals of the two faces; 0 of an open one
    length: float
    begin: Tuple[float, float, float]
    middle: Tuple[float, float, float]
    end: Tuple[float, float, float]


class Mesh(NamedTuple):
    positions: "array[float]"  # x y z of each point
    normals: "array[float]"
    triangles: "array[int]"  # three numbers of points each
    faces: "array[int]"  # the face of each triangle
    lines: "array[float]"  # the edges: two points for each piece
