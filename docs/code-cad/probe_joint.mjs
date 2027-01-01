// As it was measured, with a trial that is gone (the engine tells the names itself since: faces().from). To run it again: git checkout 7d346d7, git apply docs/code-cad/probe_names.patch, build the npm package (docs/WORKFLOW.md), npm i acorn beside this file,
// then GEONEL=<build/npm> node probe_joint.mjs   (and take the patch back: it breaks the colours of the faces in the app)
// reading, naming and writing back joined; then parts of hundreds of faces
import { read, engine, setValue, drop, Stop } from "./probe_read.mjs"; const E = await engine(), rnd = ((s) => () => (s = (s * 48271) % 2147483647) / 2147483647)(11), u = (a, b) => a + (b - a) * rnd();
export const MODEL = `// 棚受けの台座
import { box, cylinder, part, edge, edges } from "geonel/code";

const width = 80;        // 板の幅（棚の奥行きに合わせる）
const holeR = 2;         // M4 の下穴
const count = 8;

const plate = box({ width, depth: 50, height: 10 });
const boss = cylinder({ center: [30, 28, 0], radius: 10, height: 25 });

export const body = part(plate);
body.add(boss);
for (let i = 0; i < count; i++) {
  body.cut(cylinder({ center: [8 + i * (width - 16) / (count - 1), 8, -5], radius: holeR, height: 20 }));
}
const foot = body.fillet(edge(boss.side, plate.top), { radius: 2 });   // ボスの根元
body.fillet(edge(plate.top, plate.right), { radius: 1 });
const rim = body.fillet(edge(boss.side, boss.top), { radius: 1.5 });
`;
let t = MODEL, m = read(t); await E.make(m.last); console.log("steps", m.steps.length, "faces", m.last.shape.faceCount, "volume", m.last.shape.volume.toFixed(2)); console.log("order of the faces:", (await E.make(m.steps[0])).faces().map((f) => f.normal.map((x) => +x.toFixed(1)).join()).join(" "));
// each of the last fillets has to lie where it was meant, whatever is changed before it
let good = 0, wrong = 0, stop = {}, same = 0, spoilt = 0, N = 0; const ms = [];
for (let k = 0; k < 300; ++k) { m = read(t = MODEL); let W = 80, c = 8, R = 10, H = 10, foot = true; const todo = Math.floor(u(0, 6));
  const put = (s, n, v) => { const q = setValue(t, s, n, v); const back = q.text.slice(0, q.a) + t.slice(q.a, q.b) + q.text.slice(q.a + String(v).length); back === t ? ++same : ++spoilt; t = q.text; };
  if (todo === 0 || todo === 5) { W = +u(60, 130).toFixed(1); put(m.steps[0], "width", W); m = read(t); } if (todo === 1 || todo === 5) { H = +u(6, 20).toFixed(1); put(m.steps[0], "height", H); m = read(t); } if (todo === 2 || todo === 5) { R = +u(5, 12).toFixed(1); put(m.steps[1], "radius", R); m = read(t); } if (todo === 3 || todo === 5) { c = 2 + Math.floor(u(0, 9)); t = t.replace("count = 8", `count = ${c}`); } if (todo === 4) { foot = false; t = drop(t, m.steps.find((s) => s.name === "foot")); }
  ++N; const a = performance.now(); try { m = read(t); const b = await E.make(m.last); ms.push(performance.now() - a); const F = b.faces(), rim = F.some((f) => Math.abs(Math.hypot(f.point[0] - 30, f.point[1] - 28) - R) < 1.6 && Math.abs(f.point[2] - 25) < 1.6 && f.normal[2] > 0.05 && f.normal[2] < 0.999), right = F.some((f) => Math.abs(f.point[0] - W) < 1.1 && Math.abs(f.point[2] - H) < 1.1 && f.normal[0] > 0.05 && f.normal[2] > 0.05), want = 6 + 3 + c - 1 - 0 + (foot ? 1 : 0) + 1 + 1 - 1; rim && right ? ++good : ++wrong; } catch (e) { stop[e.message] = (stop[e.message] ?? 0) + 1; } }
ms.sort((a, b) => a - b); console.log(`joined: ${N} changed models, the later fillets where they were meant ${good}, elsewhere ${wrong}, stopped`, stop, `; text outside the number untouched ${same}, not ${spoilt}; median ${ms[ms.length >> 1].toFixed(1)} ms`);
for (const [w, s] of [["fetch", "fetch('http://x')\n"], ["while", "while (true) {}\n"], ["random", "const r = Math.random();\n"], ["function", "const f = () => 1;\n"], ["endless for", "for (let i = 0; i < 1e99; i++) {}\n"], ["prototype", "const c = plate.constructor;\n"]]) try { read(MODEL + s); console.log("READ!", w); } catch (e) { console.log(`refused ${w}: ${e.message} (line ${(MODEL + s).slice(0, e.at).split("\n").length})`); }
for (const [w, f] of [["the boss is taken away", (x) => x.replace("body.add(boss);\n", "")], ["a slot parts the edge", (x) => x.replace("const foot", "body.cut(box({ corner: [70, 20, 5], width: 30, depth: 8, height: 30 }));\nconst foot")], ["the slot, and which side", (x) => x.replace("const foot", "body.cut(box({ corner: [70, 20, 5], width: 30, depth: 8, height: 30 }));\nconst foot").replace("edge(plate.top, plate.right)", "edge(plate.top, plate.right, { end: plate.front })")]]) try { const x = f(MODEL), q = read(x); await E.make(q.last); console.log(`${w}: ok, ${q.last.shape.faceCount} faces`); } catch (e) { console.log(`${w}: stops at line ${f(MODEL).slice(0, e.at).split("\n").length}: ${e.message}`); }
// many faces
for (const n of [100, 300, 600, 1000]) { const side = Math.ceil(Math.sqrt(n)), T = `const width = ${side * 10 + 40};\nconst plate = box({ width, depth: ${side * 10 + 40}, height: 10 });\nconst boss = cylinder({ center: [15, 15, 0], radius: 8, height: 25 });\nexport const body = part(plate);\nbody.add(boss);\nfor (let i = 0; i < ${n}; i++) { body.cut(cylinder({ center: [35 + 10 * (i % ${side}), 35 + 10 * Math.floor(i / ${side}), -5], radius: 2, height: 20 })); }\nconst foot = body.fillet(edge(boss.side, plate.top), { radius: 2 });\n`; let a = performance.now(); let q = read(T); const rd = performance.now() - a; await E.make(q.last); const all = performance.now() - a; a = performance.now(); q = read(T.replace("radius: 2 });\n", "radius: 3 });\n")); await E.make(q.last); console.log(`${q.last.shape.faceCount} faces, ${q.steps.length} steps: read ${rd.toFixed(0)} ms, the whole ${all.toFixed(0)} ms, last radius changed ${(performance.now() - a).toFixed(0)} ms`); }
