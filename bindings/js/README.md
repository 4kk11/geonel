# geonel

[![npm](https://img.shields.io/npm/v/geonel)](https://www.npmjs.com/package/geonel) [![License](https://img.shields.io/badge/license-Apache--2.0-blue)](https://www.apache.org/licenses/LICENSE-2.0)

B-rep modelling: curves, solids, sweeps, lofts, Booleans, fillets and the other commands of a CAD. STEP in, STEP out.
A header-only C++17 kernel ([source](https://github.com/4kk11/geonel)) compiled to WebAssembly, for Node and browsers.

**[Try geonel in your browser](https://4kk11.github.io/geonel/)** (the CAD app built on the same kernel)

## The commands of the CAD: `g.cad`

318 commands, named as in Rhino. All of them, with their arguments, are listed in [COMMANDS.md](https://unpkg.com/geonel/COMMANDS.md); the types document them too.

```js
import { writeFile } from "node:fs/promises";
import { load } from "geonel";

const g = await load();
const profile = await g.cad.circle({ radius: 2 });
const rail = await g.cad.interpCrv({ points: [[0, 0, 0], [0, 0, 20], [10, 0, 30]] });
const pipe = await g.cad.sweep1({ rail: rail.shapes[0], sections: profile.shapes });
if (pipe.ok) await writeFile("pipe.step", pipe.shapes[0].toStep());
else console.log(pipe.kind, pipe.why);

const [box] = (await g.cad.box({ width: 20, depth: 20, height: 10 })).shapes;
const top = box.faces().find((f) => f.normal[2] > 0.9);
const cup = await g.cad.shell({ faces: { shape: box, face: top.face }, thickness: 1 });
const volume = (await g.cad.volume({ shapes: cup.shapes })).values.volume;

g.close(); // or shape.delete(), or `using`
```

- Lengths are millimetres and angles degrees. A size that is left out is that of the CAD (a box is 20 × 20 × 15).
- A command makes new shapes; the ones given to it stay.
- `faces()` tells where each face comes from: `from: [{ shape, face }]`, the `id` of the shape it was made with and its number there, whatever was done since. `edges()` tells the faces beside each edge. So the edge where a boss stands on a plate is found again after the sizes have changed.
- Shapes live in the WebAssembly memory until `close()`, `delete()` or `using`.
- `open(step)` and `import(data, "stl" | "obj")` read files; `toStep()`, `toStl()`, `toObj()` write them.
- A refusal is an answer (`ok: false` with the reason); a wrong argument throws `TypeError`. `toStep()` reads back what it wrote and throws if it is not the same shape.
- `Zebra` and `EMap` of the CAD are not here: they only paint on the screen.

## A model as code: `geonel run`

```ts
// boss.ts
import { box, cylinder, part, edge } from "geonel/code";

const width = 80;
const plate = part(box({ width, depth: 54, height: 10 }));
const boss = plate.add(cylinder({ center: [28, 27, 0], radius: 10, height: 26 }));
for (const y of [12, 42]) plate.cut(cylinder({ center: [width - 12, y, -5], radius: 3 }));
plate.fillet(edge(boss.side, plate.top), { radius: 4 });
```

```sh
npx geonel run boss.ts -o boss.step --watch
```

- An edge is named by the two faces beside it, so it is found again after the sizes have changed. If it is not there, the step is refused: no other edge is taken.
- The file is read, never run as a program: constants, arithmetic, `Math`, `if`, `for` and `import` of other models; anything else is refused with its line.
- Steps: `add`, `cut`, `common`, `fillet`, `chamfer`, `shell`, `move`. Nothing is written if one of them cannot be done (`--partial` writes all the same). With `--watch` only what has changed is made again.
- A shape can stand on a face: `cylinder({ center: [12, 14, 0], into: plate.top, radius: 3 })` is a hole from the top of the plate right through it, whatever its thickness becomes; `on: plate.top` stands on it, `offset` sets it off. `extrude([[0, 0], [20, 0], [0, 10]], { height: 5 })` pulls up an outline; `via([25, 5])` between two of its corners makes the line between them an arc through that point, `tangent()` in its place an arc that goes on from the line before without a corner. A whole part: `samples/code/bracket.ts` in the repository.
- `revolve([[0, 0], [20, 0], [20, 6], [8, 6], [8, 30], [0, 30]])` turns an outline of `[distance from the axis, height]` round the axis (`angle: 90` a part of the way); `cone({ radius: 10, topRadius: 4, height: 15 })`, without `topRadius` to a point. Their faces are `sides[0]`, `sides[1]`… in the order of the corners: `samples/code/knob.ts`.
- Where a thing stays when sizes change: `from: [[plate.right, 10], [[plate.front, plate.back], 0]]` is 10 in from the right side and half way between front and back (round things count to their centre, boxes and outlines to the nearer side); `origin: boss.side` counts the point from the centre of the boss, and `repeat: { count: 4, around: boss.side }` goes round it.
- Holes and rows: `hole({ into: plate.top, radius: 3.3, headRadius: 5.5, headDepth: 6.5 })` is a counterbore (without `headDepth` a countersink of `headAngle`, 90 if left out); `slot({ length: 20, width: 6, turn: 30 })` a long hole. Sunk into a face, they also take away what a rounding or chamfer puts over their mouth; the boss itself stays. `plate.cut(tool, { repeat: { count: 5, by: [20, 0, 0] } })` cuts it five times, `{ count: 6, around: [0, 0, 0] }` evenly round a point, `{ across: [plate.left, plate.right] }` on the other side of the middle as well, a list of them one after another. All of them share the names of their faces: `edges(bolts.side, plate.top)` are all the rims.
- `plate.turn({ angle: 90, around: [0, 0, 0], axis: [1, 0, 0] })` turns a part; `half.mirror(half.left)` joins it with its mirror image in that face (`{ only: true }`: the image alone). The faces keep their names.
- `npx geonel studio boss.ts` opens the same file on a screen in the browser: the steps, the dimensions and the shape. What is changed there is written into the file (only the figure that is meant; your comments and blanks stay), and what an editor saves is shown. It runs on your computer only. The screen is in Japanese for now.
- Versions: `npx geonel diff boss.ts` tells what was done since the last commit of git, step by step and in the shape (`geonel diff HEAD~3 boss.ts`, `geonel diff old.ts new.ts`). `npx geonel merge base.ts mine.ts theirs.ts -o boss.ts` puts two together by steps, not by lines, makes the whole, and ends with 1 if both changed the same or a step cannot be made any more. As the merge driver of git: `git config merge.geonel.driver "npx geonel merge %O %A %B -o %A --as %P"`, and `models/*.ts merge=geonel` in `.gitattributes`.
- `npx geonel run boss.ts --lock` writes volume, area and number of faces into `boss.ts.lock.json`; `--check` ends with 1 if another version of geonel makes something else of the same text.
- In the studio, what is kept and the other plans are in `boss.versions.json` beside the model. Git is only read there.
- From a program: `workshop(g.cad).solids(text)` of `geonel/reader`.

## STEP in, STEP out

| Call | What it does |
|---|---|
| `boolean(a, b, op)` | Union, intersection or difference of two solids |
| `many(op, [a...], [b...])` | The same for all solids of several files |
| `split([a...], [cutters...])` | Cuts solids with open surfaces |
| `fillet(a, options)` | Rounds edges, with a constant or changing radius |
| `chamfer(a, options)` | Cuts edges off flat |
| `edges(a)` | Lists the edges and their numbers |

Planes, cylinders, spheres, cones, tori and freeform (NURBS) surfaces. No dependencies, types included, runs on several threads where it can.

```sh
npm install geonel
```

```js
import { readFile, writeFile } from "node:fs/promises";
import { load } from "geonel";

const geonel = await load();
const a = await readFile("a.step"), b = await readFile("b.step");

const r = await geonel.boolean(a, b, "difference");
if (r.ok && !r.empty) await writeFile("out.step", r.step);
else if (!r.ok) console.log(r.kind, r.why);

const f = await geonel.fillet(a, { radius: 1, all: true });
const { edges } = await geonel.edges(a);
const c = await geonel.chamfer(a, { distance: 0.5, edges: [edges[0].edge] });

geonel.close();
```

When an input cannot be solved, the answer has `ok: false` with the reason; a broken shape is not returned.
The types in `dist/index.d.ts` document every option.

## Notes

- This is geonel's fast engine: floating point with tolerances, checked before a result is returned. No exactness is guaranteed, and the exact engine of the repository is not included.
- A call holds its thread until it ends and has no time limit. Run it in a worker if you need to stop it.
- **Threads** are used where `SharedArrayBuffer` works. In a browser that means: call from a worker, on a page served with
  `Cross-Origin-Opener-Policy: same-origin` and `Cross-Origin-Embedder-Policy: require-corp`. Otherwise it runs on one thread, with the same answers.
- Tested on Node 22.

## License

Apache-2.0. Licenses of what is compiled into the WebAssembly files are in `THIRD_PARTY_NOTICES`.
