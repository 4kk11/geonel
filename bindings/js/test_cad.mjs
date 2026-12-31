// node bindings/js/test_cad.mjs [build/npm/dist/index.mjs] - g.cad of the npm package (after node bindings/js/build.mjs): known
// answers, what is refused, wrong arguments, shapes and their end, files, and the same answers with one thread and with several.
// That a command asks what the page of the CAD asks is another test (ctest: wasm_cad).
import { readFile } from "node:fs/promises";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const { load } = await import(pathToFileURL(resolve(process.argv[2] ?? "build/npm/dist/index.mjs")));
let n = 0, bad = 0;
const ok = (c, what) => { ++n; if (!c) { ++bad; console.log("FAILED", what); } };
const near = (x, y, e = 1e-9) => Math.abs(x - y) <= e * Math.max(1, Math.abs(y)), PI = Math.PI;
const say = (r) => JSON.stringify({ ok: r.ok, kind: r.kind, why: r.why, shapes: r.shapes?.map((s) => [s.kind, s.volume, s.length]), values: r.values }).slice(0, 300);
const refused = async (p, kind, what) => { const r = await p; ok(!r.ok && (!kind || r.kind === kind) && r.why && !r.shapes.length, `${what} is refused: ${say(r)}`); };
const wrong = async (p, what) => { try { await p; ok(false, `${what}: no TypeError`); } catch (e) { ok(e instanceof TypeError, `${what}: ${e}`); } };

const answers = [];
for (const threads of [1, "auto"]) {
  const g = await load({ threads }), c = g.cad, seen = [];
  const made = async (p, volumes, what, e = 1e-9) => { const r = await p; ok(r.ok && r.shapes.length === volumes.length && r.shapes.map((s) => s.volume).sort((a, b) => a - b).every((v, i) => near(v, [...volumes].sort((a, b) => a - b)[i], e)), `${what}: ${say(r)}`); seen.push(...r.shapes.map((s) => s.volume)); return r.shapes; };
  const long = async (p, lengths, what, e = 1e-9) => { const r = await p; ok(r.ok && r.shapes.length === lengths.length && r.shapes.every((s, i) => s.kind === "curve" && near(s.length, lengths[i], e)), `${what}: ${say(r)}`); return r.shapes; };

  // known answers
  const [box] = await made(c.box({ width: 20, depth: 20, height: 16 }), [6400], "a box");
  const [rod] = await made(c.cylinder({ center: [10, 10, -5], radius: 6, height: 26 }), [PI * 36 * 26], "a cylinder");
  const [ball] = await made(c.sphere({ center: [1, 2, 3], radius: 10 }), [4000 * PI / 3], "a ball");
  ok(ball.box().min.every((x, i) => near(x, [-9, -8, -7][i], 1e-6)), "it lies round its centre");
  const [drilled] = await made(c.booleanDifference({ shapes: box, tools: rod }), [6400 - PI * 36 * 16], "a hole");
  ok(box.volume === 6400 && box.kind === "solid" && box.faceCount === 6, "the box stays as it was");
  const [circle] = await long(c.circle({ radius: 5 }), [10 * PI], "a circle");
  await made(c.extrudeCrv({ curves: circle, height: 10 }), [250 * PI], "a circle extruded");
  await made(c.extrudeCrv({ curves: [[0, 0, 0], [10, 0, 0], [10, 4, 0], [0, 4, 0]], height: 5 }), [200], "points extruded");
  await made(c.revolve({ profile: [[5, 0, 1], [8, 0, 1], [8, 0, 6], [5, 0, 6]] }), [PI * 39 * 5], "a square ring", 1e-7);
  await made(c.pipe({ rail: [[0, 0, 0], [30, 0, 0]], radius: 2 }), [120 * PI], "a pipe", 1e-7);
  await made(c.sweep1({ rail: [[0, 0, 0], [0, 0, 30]], section: "square", size: 2 }), [480], "a sweep", 1e-7);
  const rings = [(await c.circle({ radius: 5 })).shapes[0], (await c.circle({ center: [0, 0, 10], radius: 5 })).shapes[0]];
  await made(c.loft({ curves: rings }), [250 * PI], "a loft", 1e-7);
  const top = box.faces().find((f) => f.normal[2] > 0.9);
  ok(box.faces().length === 6 && near(top.area, 400) && box.edges().length === 12 && box.edges().every((e) => e.kind === "convex" && near(e.angle, 90)), "faces and edges of a box");
  await made(c.shell({ faces: { shape: box, face: top.face }, thickness: 1 }), [6400 - 18 * 18 * 15], "a shell");
  await made(c.shell({ faces: { shape: box, near: [10, 10, 16] }, thickness: 1 }), [6400 - 18 * 18 * 15], "a shell by a place");
  const upright = box.edges().find((e) => near(e.length, 16));
  await made(c.filletEdge({ edges: { shape: box, edge: upright.edge }, radius: 2 }), [6400 - (4 - PI) * 16], "an edge rounded");
  await made(c.filletEdge({ edges: [{ shape: box, near: upright.middle, radius: 2 }] }), [6400 - (4 - PI) * 16], "by a place, with a radius of its own");
  await made(c.move({ shapes: [box], to: [1, 2, 3] }), [6400], "a move");
  await made(c.mirror({ shapes: box, from: [30, 0, 0], to: [30, 1, 0] }), [6400], "a mirror");
  let r = await c.volume({ shapes: [box, rod] }); ok(r.ok && near(r.values.volume, 6400 + PI * 36 * 26) && r.values.each.length === 2 && !r.shapes.length, `volume: ${say(r)}`);
  r = await c.boundingBox({ shapes: rod, output: "none" }); ok(r.ok && near(r.values.boxes[0].max[2], 21), `a box round: ${say(r)}`);
  r = await c.area({ shapes: box }); ok(near(r.values.area, 2080), "area");
  r = await c.length({ curves: [circle, { shape: box, edge: upright.edge }] }); ok(near(r.values.length, 10 * PI + 16), `length: ${say(r)}`);
  r = await c.pointsOn({ shapes: circle }); ok(r.ok && r.values.points[0].length > 4, "control points");
  await long(c.pointsOn({ shapes: (await c.line({ from: [0, 0, 0], to: [10, 0, 0] })).shapes, move: [{ point: 1, to: [0, 7, 0] }] }), [7], "a point taken elsewhere");
  r = await c.mesh({ shapes: rod }); ok(r.ok && r.shapes[0].kind === "mesh" && r.shapes[0].toStl().length > 84, "a mesh");
  // an edge does for a curve
  await long(c.dupEdge({ edges: { shape: box, edge: upright.edge } }), [16], "an edge as a curve");
  await long(c.join({ shapes: (await c.lines({ points: [[0, 0, 0], [3, 0, 0], [3, 4, 0]] })).shapes }), [7], "two lines joined");

  // refused, with a reason, and nothing left behind
  await refused(c.booleanIntersection({ shapes: [box, (await c.box({ corner: [100, 0, 0] })).shapes[0]] }), "empty", "two apart");
  await refused(c.filletEdge({ edges: { shape: box, edge: 0 }, radius: 100 }), null, "a radius too large");
  await refused(c.box({ width: -1 }), "input", "a width below 0");
  await refused(c.line({ from: [1, 1, 1], to: [1, 1, 1] }), "input", "a line of no length");
  await refused(c.textObject({ text: "A" }), "nofont", "no font");
  await refused(c.fillet({ first: { shape: circle, near: [5, 0, 0] }, second: { shape: circle, near: [-5, 0, 0] }, radius: 500 }), null, "a corner that is none");

  // wrong arguments
  await wrong(c.box({ widht: 3 }), "a name that is not there");
  await wrong(c.box({ width: "3" }), "a string for a number");
  await wrong(c.box({ width: NaN }), "a number that is none");
  await wrong(c.booleanDifference({ shapes: box }), "no tools");
  await wrong(c.volume({ shapes: 10000 }), "a number for a shape");
  await wrong(c.shell({ faces: { shape: box, face: 99 } }), "a face that is not there");
  await wrong(c.sweep1({ rail: circle, section: "round" }), "a word that is none");

  // a font
  const font = new Uint8Array(await readFile(new URL("../../tests/data/letters.ttf", import.meta.url)));
  r = await c.textObject({ text: "IHO", height: 7, font }); ok(r.ok && r.shapes.length === 3, `letters: ${say(r)}`);

  // files: out and in again
  const step = c.toStep([drilled, circle]); ok(step.startsWith("ISO-10303-21"), "a STEP file");
  r = await c.open(step); ok(r.ok && r.shapes.length === 2 && near(r.shapes[0].volume, drilled.volume, 1e-6) && r.shapes[1].kind === "curve", `and in again: ${say(r)}`);
  r = await c.open("no file"); ok(!r.ok && r.why, "a text that is no STEP file");
  r = await c.import(box.toStl(), "stl"); ok(r.ok && r.shapes[0].kind === "mesh", `an STL file: ${say(r)}`);
  // the calls of before answer as they did: nothing that the commands measured counts for them
  const bare = (r) => { const { seconds, ...rest } = r; return JSON.stringify(rest); };
  const first = await g.boolean(box.toStep(), rod.toStep(), "difference"); await c.volume({ shapes: [box, rod] });
  ok(bare(await g.boolean(box.toStep(), rod.toStep(), "difference")) === bare(first), "boolean twice with a command between");
  // the calls of before work beside the commands
  const b = await g.boolean(box.toStep(), rod.toStep(), "difference"); ok(b.ok && near(b.volume, drilled.volume, 1e-6), `boolean of the two: ${b.why}`);

  // the end of shapes
  const [gone] = (await c.box()).shapes; gone.delete(); gone.delete(); await wrong(c.volume({ shapes: gone }), "a deleted shape");
  { const [s] = (await c.box()).shapes; s[Symbol.dispose ?? Symbol.for("Symbol.dispose")](); await wrong(c.volume({ shapes: s }), "a disposed shape"); }
  g.close();
  await wrong(c.volume({ shapes: box }), "a shape after close()");
  r = await c.box(); ok(r.ok && near(r.shapes[0].volume, 6000), "a call after close() starts anew");
  ok(threads === 1 ? g.threads === 1 : g.threads >= 1, "threads");
  console.log(`threads ${g.threads}${g.why ? ` (${g.why})` : ""}`);
  g.close(); answers.push(seen.join());
}
ok(answers[0] === answers[1], "the same answers with one thread and with several");
console.log(`g.cad: ${n} checks, ${bad} failed`); process.exit(bad ? 1 : 0);
