// node bindings/js/compare_cad.mjs <build/npm> <geonel> - g.cad of the package and `geonel cad` of the command, built of the
// same sources, give the same answers: the same commands on both, held against one another in volumes, lengths and values.
import { execFileSync } from "node:child_process";
import { mkdtemp, rm, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join, resolve } from "node:path";
import { pathToFileURL } from "node:url";

const [pkg, exe] = process.argv.slice(2).map((p) => resolve(p)), { load } = await import(pathToFileURL(join(pkg, "dist/index.mjs"))), g = await load(), c = g.cad;
const dir = await mkdtemp(join(tmpdir(), "geonel-compare-"));
// [name of the file it makes (or null), command, arguments of the package, arguments of the command line]; "$x": what x made
const RUNS = [
  ["box", "Box", {}, []], ["rod", "Cylinder", { center: [10, 10, -5], radius: 6, height: 30 }, ["--center", "10,10,-5", "--radius", "6", "--height", "30"]],
  ["ball", "Sphere", { radius: 7 }, ["--radius", "7"]], ["ring", "Torus", {}, []], ["circle", "Circle", { radius: 5 }, ["--radius", "5"]],
  ["top", "Circle", { center: [0, 0, 12], radius: 2 }, ["--center", "0,0,12", "--radius", "2"]],
  ["cut", "BooleanDifference", { shapes: "$box", tools: "$rod" }, ["$box", "$rod"]], ["both", "BooleanIntersection", { shapes: ["$box", "$ball"] }, ["$box", "$ball"]],
  ["post", "ExtrudeCrv", { curves: "$circle", height: 9 }, ["$circle", "--height", "9"]], ["horn", "Loft", { curves: ["$circle", "$top"] }, ["$circle", "$top"]],
  ["pipe", "Pipe", { rail: [[0, 0, 0], [8, 3, 4], [12, 0, 15]], radius: 1.5 }, ["--rail", "0,0,0 8,3,4 12,0,15", "--radius", "1.5"]],
  ["swept", "Sweep1", { rail: [[0, 0, 0], [0, 0, 30]], section: "slot", size: 2 }, ["--rail", "0,0,0 0,0,30", "--section", "slot", "--size", "2"]],
  ["turned", "Revolve", { profile: [[5, 0, 0], [8, 0, 0], [8, 0, 6]] }, ["--profile", "5,0,0 8,0,0 8,0,6"]],
  ["hollow", "Shell", { faces: { shape: "$box", near: [10, 10, 15] }, thickness: 1 }, ["--faces", "$box@10,10,15", "--thickness", "1"]],
  ["round", "FilletEdge", { edges: { shape: "$box", near: [0, 0, 7] }, radius: 2 }, ["--edges", "$box@0,0,7", "--radius", "2"]],
  ["flat", "ChamferEdge", { edges: { shape: "$box", near: [0, 0, 7] }, distance: 2 }, ["--edges", "$box@0,0,7", "--distance", "2"]],
  ["turn", "Rotate", { shapes: "$cut", angle: 30, axis: "x" }, ["$cut", "--angle", "30", "--axis", "x"]],
  [null, "Volume", { shapes: ["$cut", "$both", "$hollow"] }, ["$cut", "$both", "$hollow"]], [null, "Area", { shapes: "$round" }, ["$round"]],
  [null, "BoundingBox", { shapes: "$pipe", output: "none" }, ["$pipe", "--output", "none"]], [null, "VolumeMoments", { shapes: "$cut" }, ["$cut"]],
  [null, "ShowEdges", { shapes: "$horn" }, ["$horn"]], [null, "Length", { curves: "$circle" }, ["$circle"]],
  [null, "BooleanIntersection", { shapes: ["$circle", "$box"] }, ["$circle", "$box"]], [null, "FilletEdge", { edges: { shape: "$box", near: [0, 0, 7] }, radius: 200 }, ["--edges", "$box@0,0,7", "--radius", "200"]],
];
const made = new Map();
const near = (x, y) => (typeof x === "number" && typeof y === "number" ? Math.abs(x - y) <= 1e-6 * Math.max(1, Math.abs(y)) : Array.isArray(x) ? Array.isArray(y) && x.length === y.length && x.every((v, i) => near(v, y[i])) : x && typeof x === "object" ? y && Object.keys(x).length === Object.keys(y).length && Object.keys(x).every((k) => near(x[k], y[k])) : x === y);
const place = (v) => (Array.isArray(v) ? v.map(place) : typeof v === "string" && v.startsWith("$") ? made.get(v.slice(1)).shape : v && typeof v === "object" ? Object.fromEntries(Object.entries(v).map(([k, x]) => [k, place(x)])) : v);
let n = 0, differ = 0;
for (const [name, command, args, line] of RUNS) {
  const a = await c[command[0].toLowerCase() + command.slice(1)](place(args));
  const file = name ? join(dir, `${name}.step`) : null, words = line.map((w) => w.replace(/\$(\w+)/, (_, k) => made.get(k).file));
  let b; try { b = JSON.parse(execFileSync(exe, ["cad", command, ...words, ...(file ? ["-o", file] : []), "--json"], { encoding: "utf8", stdio: ["ignore", "pipe", "ignore"] })); } catch (e) { b = JSON.parse(e.stdout); }
  const sizes = (l) => l.map((s) => [s.kind, s.kind === "solid" ? s.volume : 0, s.kind === "curve" ? s.length : 0]);
  const same = a.ok ? b.status === "ok" && near(sizes(a.shapes), sizes(b.shapes)) && near(a.values ?? null, b.values ?? null) : b.status === "refused" && b.kind === a.kind;
  ++n; if (!same) { ++differ; console.log("DIFFER", command, JSON.stringify(a.ok ? { shapes: sizes(a.shapes), values: a.values } : a).slice(0, 200), JSON.stringify(b).slice(0, 200)); }
  // (the next commands work on what was read back from a file, in both)
  if (name && a.ok) { await writeFile(join(dir, `${name}.js.step`), c.toStep(a.shapes)); made.set(name, { file, shape: (await c.open(c.toStep(a.shapes))).shapes[0] }); }
}
await rm(dir, { recursive: true, force: true }); g.close();
console.log(`compared: ${n}, differ: ${differ}`); process.exit(differ || !n ? 1 : 0);
