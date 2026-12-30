// node bindings/js/test.mjs <build/wasm/geonel.mjs> [threads, default 1] - the module by its JavaScript entrance: the operations against known volumes, the refusals, and that a call after a refusal is answered. (ctest runs it: wasm_module, wasm_module_mt)
import { readFile } from "node:fs/promises";
import { pathToFileURL } from "node:url";
import { resolve } from "node:path";
import { loadGeonel } from "./geonel_api.mjs";

const threads = Number(process.argv[3] ?? 1), geonel = await loadGeonel(pathToFileURL(resolve(process.argv[2])), { threads });
const file = (n) => readFile(new URL(`../../samples/geonel/rhino8_${n}.step`, import.meta.url));
const [box, ball, ballM, cutBox, plane, short] = await Promise.all(["box_mm", "ball_mm", "ball_m", "cut_box", "cut_plane", "cut_short"].map(file));
let n = 0, bad = 0;
const ok = (c, what) => { ++n; if (!c) { ++bad; console.log("FAILED", what); } };
const near = (x, y, e = 1e-9) => Math.abs(x - y) <= e * Math.max(Math.abs(x), Math.abs(y));
ok(geonel.threads === threads, `${threads} threads, not ${geonel.threads}: ${geonel.why}`);
const V = 1000, B = 36 * Math.PI;  // the box of 10 mm, the ball of radius 3

const r = {}; for (const op of ["union", "intersection", "difference"]) { r[op] = await geonel.boolean(box, ball, op); ok(r[op].ok && r[op].step.startsWith("ISO-10303-21"), `boolean ${op}: ${r[op].why}`); }
const cap = (h) => Math.PI * h * h * (3 - h / 3);  // of the ball, of height h
ok(near(r.difference.volume, 916.224196, 1e-9) && r.difference.faces === 8, "difference: the volume and the faces of docs/USAGE.md");
ok(near(r.union.volume + r.intersection.volume, V + B), "the union and the intersection"); ok(near(r.difference.volume + r.intersection.volume, V), "the difference and the intersection");
ok(near(cap(3) * 2, B), "the formula of a cap");
const again = await geonel.boolean(r.difference.step, ball, "intersection"); ok(again.ok && again.empty && again.step === "", "the result read again; the empty intersection with what was taken off");
const other = await geonel.boolean(new TextDecoder().decode(box), ball, "difference"); ok(other.step === r.difference.step, "a string and bytes give the same");

const u = await geonel.many("union", [box, ball]); ok(u.ok && u.solids === 1 && near(u.volume, r.union.volume), `many union: ${u.why}`);
const i = await geonel.many("intersection", [box, ball]); ok(i.ok && near(i.volume, r.intersection.volume), `many intersection: ${i.why}`);
const d = await geonel.many("difference", [box], [ball, ball]); ok(d.ok && near(d.volume, r.difference.volume), `many difference: ${d.why}`);

const s = await geonel.split([cutBox], [plane]); ok(s.ok && s.parts.length === 2 && s.solids === 2, `split: ${s.why}`);
ok(s.ok && near(s.parts[0].volume + s.parts[1].volume, s.a[0].volume), "split: the parts add up");
const f = await geonel.split([cutBox], [plane], { keep: "front" }), k = await geonel.split([cutBox], [plane], { keep: "back" });
ok(f.ok && k.ok && f.parts.length === 1 && k.parts.length === 1 && near(f.volume + k.volume, s.volume), "split: front and back");

const no = async (p, kind, what) => { const q = await p; ok(!q.ok && q.kind === kind && q.why && q.step === "", `${what}: ${JSON.stringify(q).slice(0, 200)}`); };
await no(geonel.split([cutBox], [short]), "open", "a sheet that ends inside");
const um = await geonel.boolean(box, ballM, "union"), u1 = await geonel.boolean(box, ball, "union"); ok(um.ok && u1.ok && um.unit === "millimetre" && near(um.volume, u1.volume), "two units: the ball in metres is the ball in millimetres");
await no(geonel.boolean(box, ball, "union", { solidB: 7 }), "solid", "no such solid"); await no(geonel.many("difference", [box], []), "input", "nothing to take off");
for (const t of ["", "no STEP file", new Uint8Array([0, 255, 128])]) { const q = await geonel.boolean(t, ball, "union"); ok(!q.ok && q.step === "", "a text that is none"); }
const half = await geonel.boolean(box.subarray(0, box.length >> 1), ball, "union"); ok(!half.ok && half.step === "", "half a file");
let threw = 0; for (const g of [() => geonel.boolean(box, ball, "xor"), () => geonel.boolean(box, ball, "union", { solidA: -1 }), () => geonel.many("union", [5])]) try { await g(); } catch (e) { threw += e instanceof TypeError; } ok(threw === 3, "wrong arguments throw");
const small = await loadGeonel(pathToFileURL(resolve(process.argv[2])), { maxBytes: 10, threads }); await no(small.boolean(box, ball, "union"), "input", "the limit of size");
// a module that stops in its first call: told, and the next call has a new one
const real = pathToFileURL(resolve(process.argv[2])).href;
const once = `data:text/javascript,${encodeURIComponent(`import make from ${JSON.stringify(real)}; let n = 0; export default async () => { const m = await make(); if (!n++) m._geonel_boolean = () => { throw new Error("stop"); }; return m; };`)}`;
const frail = await loadGeonel(once); await no(frail.boolean(box, ball, "union"), "internal", "a module that stops"); ok((await frail.boolean(box, ball, "union")).ok, "the call after it");
// edges rounded and cut off flat: the box of 10 mm has 12 edges, each of length 10
const ed = await geonel.edges(box); ok(ed.ok && ed.unit === "millimetre" && ed.edges.length === 12 && ed.edges.every((e) => e.kind === "convex" && near(e.length, 10)), `edges: ${ed.why}`);
const quarter = (1 - Math.PI / 4) * 10;  // what a radius of 1 takes off one edge
const f1 = await geonel.fillet(box, { radius: 1, edges: [0] }); ok(f1.ok && near(f1.volume, V - quarter) && f1.step.startsWith("ISO-10303-21"), `fillet of one edge: ${f1.why}`);
const f2 = await geonel.fillet(box, { edges: [{ edge: 0, radius: 1 }] }); ok(f2.ok && near(f2.volume, f1.volume), "a radius of the edge's own");
const f3 = await geonel.fillet(box, { radius: 1, near: [ed.edges[0].middle] }); ok(f3.ok && near(f3.volume, f1.volume), "the edge near a point");
const fa = await geonel.fillet(box, { radius: 1, all: true }); ok(fa.ok && fa.volume < f1.volume && fa.faces === 26, `fillet of all: ${fa.why}`);
const c1 = await geonel.chamfer(box, { distance: 1, edges: [0] }); ok(c1.ok && near(c1.volume, V - 5) && c1.faces === 7, `chamfer of one edge: ${c1.why}`);
const big = await geonel.fillet(box, { radius: 30, edges: [0], fitSeconds: 2 }); ok(!big.ok && big.step === "" && big.fits?.edges[0]?.radius > 0, `a radius that is too large: ${JSON.stringify(big).slice(0, 200)}`);
await no(geonel.fillet(box, { radius: 1, edges: [99] }), "pick", "no such edge");
let bad2 = 0; for (const g of [() => geonel.fillet(box, { radius: 1 }), () => geonel.fillet(box, { all: true }), () => geonel.chamfer(box, { distance: -1, all: true }), () => geonel.fillet(box, { radius: 1, near: [[0, 0]] })]) try { await g(); } catch (e) { bad2 += e instanceof TypeError; } ok(bad2 === 4, "wrong arguments of fillet and chamfer throw");
ok((await geonel.boolean(box, ball, "union")).ok, "a boolean after them");
const last = await geonel.boolean(box, ball, "difference"); ok(last.ok && last.step === r.difference.step, "the same answer after the refusals");

console.log(`wasm_module, ${geonel.threads} threads: ${n} checks, ${bad} failed`); process.exit(bad ? 1 : 0);
