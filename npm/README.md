# geonel

[![npm](https://img.shields.io/npm/v/geonel)](https://www.npmjs.com/package/geonel) [![License](https://img.shields.io/badge/license-Apache--2.0-blue)](https://www.apache.org/licenses/LICENSE-2.0)

Boolean operations, splits, fillets and chamfers for B-rep solids. STEP in, STEP out.
A header-only C++17 kernel ([source](https://github.com/4kk11/geonel)) compiled to WebAssembly, for Node and browsers.

**[Try geonel in your browser](https://4kk11.github.io/geonel/)** (the CAD app built on the same kernel)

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
