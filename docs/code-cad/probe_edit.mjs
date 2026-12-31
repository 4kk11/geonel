// npm i geonel@0.2.0 typescript@5, then: node probe_edit.mjs (it works in a folder of its own under the temporary ones)
// code <-> clicks: runs the text, knows of every feature which call in the text made it, and writes an edit back into the text alone
import ts from "typescript"; import { load } from "geonel"; import { mkdtempSync, writeFileSync } from "node:fs"; import { tmpdir } from "node:os"; import { join } from "node:path"; import { execSync } from "node:child_process"; import { createHash } from "node:crypto";
const g = await load(), C = g.cad, cache = new Map(); let ran = 0;
const parse = (t) => ts.createSourceFile("m.ts", t, ts.ScriptTarget.ES2022, true);
const API = new Set(["box", "cylinder", "add", "cut", "fillet"]);
function calls(t) { const s = parse(t), l = []; (function go(n) { if (ts.isCallExpression(n)) { const f = ts.isPropertyAccessExpression(n.expression) ? n.expression.name.text : n.expression.getText(); if (API.has(f)) l.push({ n, f }); } ts.forEachChild(n, go); })(s); return l; }
async function run(text) { // every known call is given its place in the text; the program only writes down what is to be made (a graph), nothing is computed yet
  let out = text; for (const { n, f } of calls(text).sort((a, b) => b.n.arguments.end - a.n.arguments.end)) { const at = n.arguments.at(-1).getEnd(); out = out.slice(0, at) + `, {at:${n.getStart()}}` + out.slice(at); }
  const log = [], node = (op, args, at, on = []) => { const key = createHash("sha256").update(JSON.stringify([op, args, on.map((x) => x.key)])).digest("hex"); const x = { op, args, on, key, at }; log.push(x); return x; };
  const api = { box: (a, w) => node("box", a, w.at), cylinder: (a, w) => node("cylinder", a, w.at), part: (s) => { let now = s; const p = { add: (t, w) => (now = node("add", {}, w.at, [now, t]), p), cut: (t, w) => (now = node("cut", {}, w.at, [now, t]), p), fillet: (e, a, w) => (now = node("fillet", { e, ...a }, w.at, [now]), p), get now() { return now; } }; return p; } };
  const js = ts.transpileModule(out, { compilerOptions: { target: "ES2022" } }).outputText; const body = new Function(...Object.keys(api), js + "\nreturn body;")(...Object.values(api)); return { log, shape: await make(body.now) }; }
async function make(x) { if (cache.has(x.key)) return cache.get(x.key); const on = []; for (const o of x.on) on.push(await make(o)); ++ran; let r; if (x.op === "box") r = await C.box(x.args); if (x.op === "cylinder") r = await C.cylinder(x.args); if (x.op === "add") r = await C.booleanUnion({ shapes: on }); if (x.op === "cut") r = await C.booleanDifference({ shapes: [on[0]], tools: [on[1]] });
  if (x.op === "fillet") { const e = on[0].edges().filter((e) => x.args.e === "concave" ? e.kind === "concave" : e.kind === "convex" && Math.hypot(e.begin[0] - e.end[0], e.begin[1] - e.end[1]) < 1e-9 && Math.abs(e.begin[2] - e.end[2]) > 1); r = await C.filletEdge({ edges: e.map((q) => ({ shape: on[0], edge: q.edge })), radius: x.args.radius }); }
  if (!r.ok) throw Object.assign(new Error(`${x.op}: ${r.why}`), { at: x.at }); cache.set(x.key, r.shapes[0]); return r.shapes[0]; }
// a value of a feature: written where it comes from. A number: there. A name of a constant: at the constant. Anything worked out: not by itself
function setValue(text, at, name, v) { const c = calls(text).find((q) => q.n.getStart() === at).n; const o = c.arguments.find(ts.isObjectLiteralExpression); const p = o.properties.find((q) => q.name.getText() === name); let e = p.initializer ?? p.name; let via = "the number";
  if (ts.isIdentifier(e)) { const id = e.text; let d; (function go(n) { if (ts.isVariableDeclaration(n) && n.name.getText() === id) d = n; ts.forEachChild(n, go); })(parse(text)); e = d.initializer; via = `const ${id}`; } if (!ts.isNumericLiteral(e)) return { text, refused: `computed: ${e.getText()}` }; return { text: text.slice(0, e.getStart()) + v + text.slice(e.getEnd()), via }; }
function drop(text, at) { let n = calls(text).find((q) => q.n.getStart() === at).n; while (!ts.isStatement(n)) n = n.parent; const a = text.lastIndexOf("\n", n.getStart()) + 1, b = text.indexOf("\n", n.getEnd()); return text.slice(0, a) + text.slice(b + 1); }
const MODEL = `// 棚受けの台座
const width = 80;        // 板の幅（棚の奥行きに合わせる）
const holeR = 2;         // M4 の下穴

const plate = box({ width, depth: 50, height: 10 });
const boss = cylinder({ center: [30, 28, 0], radius: 10, height: 25 });

const body = part(plate);
body.add(boss);
for (let i = 0; i < 8; i++) {
  body.cut(cylinder({ center: [8 + i * (width - 16) / 7, 8, -5], radius: holeR, height: 20 }));
}
body.fillet("concave", { radius: 2 });   // ボスの根元
body.fillet("corners", { radius: 4 });
`;
const DIR = mkdtempSync(join(tmpdir(), "code-cad-")), F = join(DIR, "bracket.ts"), git = (c) => execSync(`git ${c}`, { cwd: DIR }).toString(); writeFileSync(F, MODEL);
git("init -q"); git("add -A"); git("-c user.name=t -c user.email=t@t commit -qm a");
const diff = () => git("diff -U0 --no-color").split("\n").slice(4).join("\n").trim(); let text = MODEL; let r = await run(text); const v0 = r.shape;
const step = async (what, f) => { const e = f(); if (e.refused) return console.log(`\n# ${what}\nnot written: ${e.refused}`); const t = e.text; writeFileSync(F, t); ran = 0; const a = performance.now(); try { const q = await run(t); console.log(`\n# ${what}${e.via ? ` (through ${e.via})` : ""}\n${diff()}\n-> ${q.shape.faceCount} faces, volume ${q.shape.volume.toFixed(1)}; ${ran} of ${q.log.length} steps worked out, ${(performance.now() - a).toFixed(1)} ms`); } catch (x) { console.log(x.message); } writeFileSync(F, text); };
console.log(`start: ${v0.faceCount} faces, volume ${v0.volume.toFixed(1)}, ${r.log.length} steps`); const at = (op, k = 0) => r.log.filter((x) => x.op === op)[k].at;
await step("the round at the foot of the boss dragged to 3", () => setValue(text, at("fillet"), "radius", 3));
await step("the round at the foot of the boss taken back (deleted), the later one stays", () => ({ text: drop(text, at("fillet")) }));
await step("width of the plate dragged to 95", () => setValue(text, at("box"), "width", 95));
await step("radius of one of the 8 holes dragged", () => setValue(text, r.log.filter((x) => x.op === "cylinder")[4].at, "radius", 2.5));
{ const x = r.log.filter((q) => q.op === "cylinder")[4]; await step("one of the 8 holes moved", () => setValue(text, x.at, "center", "[0,0,0]")); }
// 3D diff of versions, by the Boolean itself
let ok = 0, bad = 0, sum = 0, ms = []; const why = {}; for (let k = 0; k < 60; ++k) { const w = k % 3 === 0 ? 80 + k / 2 : 80, R = k % 3 === 1 ? 1 + k / 60 : 2, H = k % 3 === 2 ? 1.5 + k / 40 : 2; const t = text.replace("width = 80", `width = ${w}`).replace("radius: 2 }", `radius: ${R} }`).replace("holeR = 2", `holeR = ${H}`); if (t === text) continue; const b = (await run(t)).shape; const a = performance.now(); let add = 0, off = 0, fail = null; for (const [x, y, s] of [[b, v0, 1], [v0, b, 0]]) { const q = await C.booleanDifference({ shapes: [x], tools: [y] }); if (q.ok) { const v = q.shapes.reduce((n, z) => n + z.volume, 0); s ? add = v : off = v; } else if (!["miss", "empty"].includes(q.kind)) fail = q.kind + ": " + q.why; } ms.push(performance.now() - a); if (fail) { ++bad; why[["width", "fillet", "holes"][k % 3] + " " + fail] = (why[["width", "fillet", "holes"][k % 3] + " " + fail] ?? 0) + 1; } else if (Math.abs(b.volume - v0.volume - add + off) < 1e-4 * v0.volume * 0.01 + 1e-3) ++ok; else ++sum; } ms.sort((a, b) => a - b);
console.log(`\n3D diff of two versions: right ${ok}, refused ${bad}, volumes do not add up ${sum}; median ${ms[ms.length >> 1].toFixed(1)} ms`, why); g.close();
