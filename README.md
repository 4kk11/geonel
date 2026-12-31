<div align="center">

<picture><source media="(prefers-color-scheme: dark)" srcset="docs/media/geonel-icon-dark.svg"><img src="docs/media/geonel-icon-light.svg" alt="" width="72"></picture>

# geonel

[![npm](https://img.shields.io/npm/v/geonel)](https://www.npmjs.com/package/geonel) [![PyPI](https://img.shields.io/pypi/v/geonel)](https://pypi.org/project/geonel/) [![License](https://img.shields.io/badge/license-Apache--2.0-blue)](LICENSE)

**Boolean operations and fillets for B-rep solids.**<br>
A header-only C++17 geometry kernel with no dependencies.<br>
Handles analytic and NURBS surfaces, and reads and writes STEP.

### [Try the CAD app in your browser](https://4kk11.github.io/geonel/)

Nothing to install, and your files stay on your computer. The interface is in English or Japanese.

[Get started](#get-started) ・ [What it does](#what-it-does) ・ [Limits](#current-limits) ・ [Docs](#documentation) ・ [日本語](README.ja.md)

</div>

<a href="https://4kk11.github.io/geonel/"><picture><source type="image/avif" srcset="docs/media/carve-loop.avif"><img src="docs/media/carve-loop.jpg" alt="A block is built from a box and a ball, then carved until nothing is left" width="100%"></picture></a>

<sub>A block is built from a box and a ball, then carved until nothing is left. Made in the CAD app, with its panels hidden and the waiting time cut out, so this is not real-time speed.</sub>

The goal is to match Rhino's Boolean operations. When geonel can't solve an input, it returns the reason instead of a broken shape.

## Measured results

![A part is assembled from 19 solids, drilled, and filleted on 186 edges at once; then a gear is subtracted from it as it passes through](docs/media/fillet-boolean.gif)

<sub>The unions and cuts are solved again for every frame (40 ms), the fillet every 0.28 s. Median solve times are 19 ms for the gear cut and 128 ms for the fillet, excluding meshing and drawing. The rewind at the end replays earlier results. Times measured on an Apple M1 Max (10 cores, 32 GB, macOS 27.3) with 8 threads.</sub>

<picture><source media="(prefers-color-scheme: dark)" srcset="docs/media/numbers-en-dark.svg"><img src="docs/media/numbers-en-light.svg" alt="Fillets solved correctly: geonel 7,606, OCCT 6,881, Rhino 8 6,717. Boolean speed against Rhino 8: 2.6 times on unseen parts, 7.5 times on development parts. Of 390 Boolean operations on unseen parts, 325 correct, 45 undecided, 20 no answer, 0 wrong" width="100%"></picture>

<sub>Unseen parts were not used to develop geonel. Speed covers Booleans and splits only, and counts operations solved correctly by both kernels. On unseen parts, geonel was slower than Rhino in 55 of 276 operations. Most of the parts are public mechanical parts; architectural models have not been measured. Zero wrong answers in this test does not prove there are none. Methods: <a href="docs/COMPARE.md">COMPARE</a> and <a href="docs/REALCORPUS.md">REALCORPUS</a> (in Japanese).</sub>

The other curve, surface and solid operations have no speed comparison with Rhino. In 7,452 trials on public parts, 6,429 results were correct, 1,008 were refused, 9 are suspected to be wrong and 6 timed out (2026-12-25).

![Different parts move through four stations: raw part, fillet, Boolean, done](docs/media/many-parts.gif)

<sub>Eight parts that differ in shape or size are filleted, then cut. The times shown are solve time only, on the same machine. These parts were chosen because they can be solved: of 18 candidates, geonel refused to fillet 10.</sub>

## What it does

<table>
<tr>
<td width="33%"><img src="docs/media/made-start.png" alt=""><br><b>Combine and cut</b><br><sub>Union, difference, intersection, splitting with open surfaces</sub></td>
<td width="33%"><img src="docs/media/made-case.png" alt=""><br><b>Finish a part</b><br><sub>Fillets, shells, bosses, ribs, holes</sub></td>
<td width="33%"><img src="docs/media/made-vase.png" alt=""><br><b>Build surfaces</b><br><sub>Loft, revolve, patch, curve network</sub></td>
</tr>
<tr>
<td><img src="docs/media/made-rail.png" alt=""><br><b>Follow a curve</b><br><sub>Sweep, pipe, array along a curve</sub></td>
<td><img src="docs/media/made-part.png" alt=""><br><b>Start from curves</b><br><sub>Pick regions, offset, extrude</sub></td>
<td><img src="docs/media/made-shade.png" alt=""><br><b>Unroll</b><br><sub>Flat patterns with matching edge numbers</sub></td>
</tr>
</table>

All six were made in the included CAD app, which runs 320 of the 322 Rhino commands we track (three of them only in part). It opens and saves STEP, and exports STL and OBJ.

| Task | Command | Solved on real parts |
|---|---|---|
| Two solids | `geonel a.step b.step union out.step` | Part and tool: 2,754 / 2,754 (Rhino 8: 2,746)<br>Part and part: 4,262 / 4,431 |
| Three or more | `geonel many union out.step a.step b.step c.step` | 1,245 / 1,257 |
| Split with an open surface | `geonel split out.step a.step --with cutter.step` | 8,478 / 8,500 |
| Fillet | `geonel fillet out.step a.step --radius 1 --all` | 7,606 / 11,099 |
| Variable-radius fillet | `geonel fillet out.step a.step --radius 1 --radius-to 3 --edge 0` | 2,800 / 9,107 |
| Chamfer | `geonel chamfer out.step a.step --distance 1 --all` | 963 / 1,217 |

<sub>"Part and tool" combines a real part with a box, cylinder or sphere, or with a shifted copy of itself. The constant-radius fillet count is on unseen parts. The variable-radius and chamfer counts are on parts used in development. When a chamfer is wider than the face beside the edge, `geonel` returns the shape with a note.</sub>

## Get started

**Just want to try it?** Open [the CAD app in your browser](https://4kk11.github.io/geonel/). There is nothing to install, and your files are not uploaded.

| Use it from | Install | Read |
|---|---|---|
| Python (3.9 or later) | `uv add geonel` or `pip install geonel` | [README](bindings/python/README.md) |
| JavaScript / TypeScript | `npm install geonel` | [README](bindings/js/README.md) |
| Command line | `uvx geonel` (runs without installing), or [Releases](https://github.com/4kk11/geonel/releases) | [README](cli/README.md) |
| C++ | Include the headers in `include/` | [USAGE](docs/USAGE.md) (in Japanese) |

Python, JavaScript and the command line share 318 commands of the CAD, named as in Rhino. Here is a box written to STEP.

```python
# Python
import geonel as gn

gn.cad.box(width=20, depth=20, height=10).shape.save("box.step")
```

```js
// JavaScript
import { writeFile } from "node:fs/promises";
import { load } from "geonel";

const g = await load();
const box = (await g.cad.box({ width: 20, depth: 20, height: 10 })).shapes[0];
await writeFile("box.step", box.toStep());
g.close();
```

```sh
# Command line
uvx geonel cad Box --width 20 --depth 20 --height 10 -o box.step
```

To use it from Rhino 8 scripts, see [USAGE](docs/USAGE.md) (in Japanese).

## Build from source

**Run the CAD app.** This builds the version in this repository. The interface is in English or Japanese: it follows your browser, and the round button at the bottom right switches it (Display, Language).

```sh
python3 tools/setup_emsdk.py    # first time only (about 0.5 GB)
node tools/cad.mjs              # opens http://127.0.0.1:8790/
```

If it stops because the folder for its records is inside a git repository, add `--to <a folder outside git>`.

**Build and test the fast engine.** Use `win`, `linux` or `wasm` in place of `mac`.

```sh
cmake --workflow --preset mac
```

## How it works

<picture><source media="(prefers-color-scheme: dark)" srcset="docs/media/flow-en-dark.svg"><img src="docs/media/flow-en-light.svg" alt="The fast engine solves the STEP input, and only results that pass the checks are returned as STEP. For two-solid operations it cannot answer, the exact engine is used. If the checks fail, the reason is returned" width="100%"></picture>

Supported surfaces are planes, cylinders, spheres, cones, tori and freeform (NURBS) surfaces. See [DESIGN](docs/DESIGN.md) (in Japanese).

## Current limits

> [!IMPORTANT]
> The fast engine gives no exact guarantee. The `geonel` command checks every result before returning it, but we can't say there are no wrong answers.
> About 30% of the measured fillet cases are not solved correctly yet. For variable-radius fillets, it is about 70%.

| | Tested | Not yet |
|---|---|---|
| Fast engine | Windows, macOS (Apple silicon), Linux, WebAssembly | The full test suites on Intel Macs (the Python package and the command pass their tests there). It does not build with MSVC |
| CAD app (needs Chrome 95, Firefox 100 or Safari 16.4, or later) | Chrome on macOS | Safari only in part. Firefox, iPad, phones |
| Exact engine | Windows | Not run on other systems since 2026-12-05 |

[LIMITS](docs/LIMITS.md) (in Japanese) lists the shapes that are refused or slow.

## License

[Apache-2.0](LICENSE)

## Documentation

These documents are in Japanese.

| To find out | Read |
|---|---|
| What works now and what comes next | [STATUS](docs/STATUS.md) |
| Command options, exit codes, JSON | [USAGE](docs/USAGE.md) |
| How to use the CAD app, and how its two languages work | [app](app/README.md) |
| What is in each file | [FILES](docs/FILES.md) |
| Full builds and verification | [WORKFLOW](docs/WORKFLOW.md) |
| Why things were decided | [DECISIONS](docs/DECISIONS.md) |
