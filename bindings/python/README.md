# geonel

[![PyPI](https://img.shields.io/pypi/v/geonel)](https://pypi.org/project/geonel/) [![License](https://img.shields.io/badge/license-Apache--2.0-blue)](https://www.apache.org/licenses/LICENSE-2.0)

B-rep modelling: curves, solids, sweeps, lofts, Booleans, fillets and the other commands of a CAD. STEP in, STEP out.
A header-only C++17 kernel ([source](https://github.com/4kk11/geonel)) as a Python package, with no dependencies.

**[Try geonel in your browser](https://4kk11.github.io/geonel/)** (the CAD app built on the same kernel)

```sh
uv add geonel                     # or: uv pip install geonel, pip install geonel
uvx geonel cad Box -o box.step    # the command line, without installing
```

For the script editor of Rhino 8, write `# r: geonel` at the top of the script (not yet tried inside Rhino).

## The commands of the CAD: `geonel.cad`

318 commands, named as in Rhino, in snake_case (`ExtrudeCrv` is `gn.cad.extrude_crv`). `help(gn.cad.sweep1)` and your
editor show the arguments.

```python
import geonel as gn

profile = gn.cad.circle(radius=2).shape
rail = gn.cad.interp_crv(points=[(0, 0, 0), (0, 0, 20), (10, 0, 30)]).shape
pipe = gn.cad.sweep1(rail=rail, sections=profile)
if pipe.ok:
    pipe.shape.save("pipe.step")
else:
    print(pipe.kind, pipe.why)

box = gn.cad.box(width=20, depth=20, height=10).shape
top = next(f for f in box.faces() if f.normal[2] > 0.9)
cup = gn.cad.shell(faces=box.face(top.face), thickness=1)
volume = gn.cad.volume(shapes=cup.shapes).values["volume"]
round = gn.cad.fillet_edge(edges=box.edge(near=(0, 0, 5)), radius=2)
```

- Lengths are millimetres and angles degrees. A size that is left out is that of the CAD (a box is 20 × 20 × 15).
- A command makes new shapes; the ones given to it stay.
- A refusal is an answer (`ok` is False, with the reason); a wrong argument raises `TypeError`. A broken shape is not
  returned. `.shape` is the one shape of an answer, and raises `geonel.Refused` if there is none.
- `gn.cad.open(file)` and `gn.cad.import_mesh(file)` read; `save`, `to_step`, `to_stl`, `to_obj` write. A `str` or a
  `Path` is the path of a file, `bytes` are its content. `to_step` reads back what it wrote and raises if it is not the
  same shape.
- Shapes live until nothing holds them, `shape.delete()`, `with shape:` or `gn.close()`.
- `Zebra` and `EMap` of the CAD are not here: they only paint on the screen.

## STEP in, STEP out

| Call | What it does |
|---|---|
| `boolean(a, b, op)` | Union, intersection or difference of two solids |
| `many(op, [a...], [b...])` | The same for all solids of several files |
| `split([a...], [cutters...])` | Cuts solids with open surfaces |
| `fillet(a, radius=..., all=True)` | Rounds edges, with a constant or changing radius |
| `chamfer(a, distance=..., all=True)` | Cuts edges off flat |
| `edges(a)` | Lists the edges and their numbers |

```python
r = gn.boolean("a.step", "b.step", "difference")
if r.ok and not r.empty:
    r.save("out.step")
elif not r.ok:
    print(r.kind, r.why)
```

These keep the units of the files.

## Notes

- This is geonel's fast engine: floating point with tolerances, checked before a result is returned. No exactness is
  guaranteed, and the exact engine of the repository is not included.
- One call runs at a time (calls of several threads wait for one another). A call has no time limit and cannot be
  interrupted. A fault in the library ends the Python process (in Rhino: Rhino). Run it in another process if that matters.
- In Rhino, restart Rhino before updating the package.

## License

Apache-2.0.
