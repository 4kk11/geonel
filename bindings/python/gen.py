#!/usr/bin/env python3
"""gen.py <the shared library> <cad.py to write> - the commands of the CAD as functions, from what the library says of them
(geonel_cad_schema, the same as the types of the npm package are written from)."""
import ctypes as C
import json
import keyword
import pathlib
import re
import sys

# names that the rule below would read badly
NAMES = {"crv2View": "crv_2_view", "projectToCPlane": "project_to_cplane", "remapCPlane": "remap_cplane"}
TYPES = {"n": "float", "i": "int", "b": "bool", "p": "Point", "P": "Sequence[Point]", "S": "Curves", "s": "Curve",
         "C": "Union[Curves, Sequence[Point]]", "c": "Union[Curve, Sequence[Point]]", "f": "FaceRef", "F": "Union[FaceRef, Sequence[FaceRef]]",
         "E": "Union[EdgeItem, Sequence[EdgeItem]]", "t": "PlaceRef", "T": "Sequence[PlaceRef]", "a": "PlaceRef", "B": "Data", "x": "str",
         "G": "Mapping[str, Any]", "k": "Sequence[Union[int, Mapping[str, Any]]]", "m": "Sequence[Mapping[str, Any]]", "I": "Sequence[int]"}


def snake(name):
    """extrudeCrv -> extrude_crv, rotate3D -> rotate_3d, createUVCrv -> create_uv_crv, from -> from_"""
    n = name[0].lower() + name[1:]
    if n in NAMES:
        return NAMES[n]
    n = re.sub(r"(?<=[a-z])(?=\d(D|Pt))", "_", n)  # rotate|3D, orient|3Pt
    n = re.sub(r"(?<=\dD)(?=[A-Z])|(?<=[a-z])(?=[A-Z])|(?<=[A-Z])(?=[A-Z][a-z])", "_", n).lower()
    return n + "_" if keyword.iskeyword(n) else n


def schema(library):
    lib = C.CDLL(str(library))
    lib.geonel_cad_json.restype, lib.geonel_cad_json_size.restype = C.c_void_p, C.c_size_t
    lib.geonel_cad_schema()
    return json.loads(C.string_at(lib.geonel_cad_json(), lib.geonel_cad_json_size()).decode("utf-8"))


def function(c):
    name, params, kinds, lines, gives = snake(c["name"]), [], {}, [], []
    for p in c["params"]:
        py = snake(p["name"])
        t = "Literal[%s]" % ", ".join(json.dumps(w) for w in p["words"]) if p["kind"] == "e" else TYPES[p["kind"]]
        params.append(f"{py}: {t}" if p["required"] else f"{py}: Optional[{t}] = None")
        kinds[p["name"]] = p["kind"]
        gives.append(f'"{p["name"]}": {py}')
        if "default" in p:
            lines.append(f"    {py}: default {p['default']!r}")
    assert len({snake(p["name"]) for p in c["params"]}) == len(c["params"]), name
    doc = c["help"].replace("\\", "\\\\").replace('"""', "'''") + ("\n\n" + "\n".join(lines) + "\n    " if lines else "")
    head = f"def {name}({'*, ' + ', '.join(params) if params else ''}) -> Result:"
    return name, f'\n\n{head}\n    """{doc}"""\n    return run({c["name"]!r}, {kinds!r}, {{{", ".join(gives)}}})\n'


def write(library, out):
    made = [function(c) for c in schema(library)]
    names = [n for n, _ in made]
    taken = {"open", "import_mesh", "to_step", "to_stl", "to_obj", "save", "run", "int", "float", "bool", "str"}
    assert len(set(names)) == len(names) and not taken & set(names), "two commands of one name"
    head = f'''# written by bindings/python/gen.py from the library: do not edit
"""The {len(made)} commands of the CAD (geonel.cad), named as in Rhino. Lengths are millimetres, angles degrees.
An argument that is left out is that of the CAD."""
from __future__ import annotations

from typing import Any, Literal, Mapping, Optional, Sequence, Union

from ._shape import Result, run, save, to_obj, to_step, to_stl, import_mesh
from ._shape import open_step as open
from ._types import Curve, Curves, Data, EdgeItem, FaceRef, PlaceRef, Point
'''
    pathlib.Path(out).write_text(head + "".join(f for _, f in made), encoding="utf-8", newline="\n")
    print(f"{out}: {len(made)} commands")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    write(sys.argv[1], sys.argv[2])
