// tsc --noEmit --strict (see references/npm.md), beside node_modules/geonel. Add a line for what is new in index.d.ts.
import { load, type Answer, type Edge } from "geonel";
const g = await load({ threads: 1 });
const r: Answer = await g.boolean("", "", "union");
const e: Edge[] = (await g.edges("")).edges;
await g.fillet("", { radius: 1, edges: [e[0]!.edge, { edge: 1, radius: 2 }] });
// @ts-expect-error no such operation
await g.boolean("", "", "xor");
// @ts-expect-error a fillet has a radius, not a distance
await g.fillet("", { distance: 1, all: true });
