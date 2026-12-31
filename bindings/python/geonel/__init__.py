"""geonel: B-rep modelling. Curves, solids, sweeps, lofts, Booleans, fillets and the other commands of a CAD, STEP in and out.

    import geonel as gn
    box = gn.cad.box(width=20, depth=20, height=10).shape
    round = gn.cad.fillet_edge(edges=box.edge(near=(0, 0, 5)), radius=2)
    round.shape.save("part.step")

gn.cad holds the commands (their names are those of Rhino, lengths in millimetres, angles in degrees); boolean, many,
split, fillet, chamfer and edges work on STEP files. A str or a PathLike is the path of a file, bytes are its content.
"""
from . import cad
from ._shape import Refused, Result, Shape, close
from ._steps import Answer, Edges, boolean, chamfer, edges, fillet, many, split
from ._types import BoundingBox, Edge, Face, Mesh

__all__ = ["cad", "boolean", "many", "split", "fillet", "chamfer", "edges", "close", "Shape", "Result", "Answer", "Edges",
           "Refused", "BoundingBox", "Face", "Edge", "Mesh"]
