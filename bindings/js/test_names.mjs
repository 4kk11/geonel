// node bindings/js/test_names.mjs [build/npm/dist/index.mjs | build/wasm/geonel.mjs] [how many by lot] [seed] - where the faces come from
// (from of faces(), faces of edges()). The referee knows nothing of names: it holds the place the engine tells within each face against
// the sizes the solids were made with, so it says itself which face of which solid that is.
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const file = pathToFileURL(resolve(process.argv[2] ?? "build/npm/dist/index.mjs")).href, rounds = +(process.argv[3] ?? 150);
let seed = +(process.argv[4] ?? 1);
const made = await import(file);
const c = made.load ? (await made.load({ threads: 1 })).cad : await (async () => { const { cadOf } = await import("./geonel_cad_api.mjs"), m = await made.default(); const l = cadOf(() => ({ m, drop() {} })); l.fill(m); return l.cad; })();
let n = 0, bad = 0;
const ok = (x, what) => { ++n; if (!x) { ++bad; if (bad < 30) console.log("FAILED", what); } return x; };
const lot = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648; }, from = (a, b) => a + lot() * (b - a);
const BOX = ["bottom", "top", "front", "right", "back", "left"], ROD = ["bottom", "top", "side"], E = 1e-5;
const all = async (p) => { const r = await p; if (!r.ok) throw Object.assign(new Error(`${r.kind}: ${r.why}`), { refused: true }); return r.shapes; }, one = async (p) => (await all(p))[0];

// a solid with what the referee has to know of it: for a place, the name of the face it lies on (or null); in: how far within a wall
const box = async (x, y, z, w, d, h) => { const s = await one(c.box({ corner: [x, y, z], width: w, depth: d, height: h }));
  return { s, on(p, by = 0) { const q = [p[2] - z, z + h - p[2], p[1] - y, x + w - p[0], y + d - p[1], p[0] - x], i = q.findIndex((v) => Math.abs(v - by) < E); return i >= 0 && q.every((v) => v > by - E) ? i : -1; } }; };
const rod = async (x, y, z, r, h) => { const s = await one(c.cylinder({ center: [x, y, z], radius: r, height: h }));
  return { s, on(p, by = 0) { const q = [p[2] - z, z + h - p[2], r - Math.hypot(p[0] - x, p[1] - y)], i = q.findIndex((v) => Math.abs(v - by) < E); return i >= 0 && q.every((v) => v > by - E) ? i : -1; } }; };
const text = (l) => l.map((q) => `${q.shape}.${q.face}${q.offset ? "+" + q.offset : ""}`).sort().join(" ");
// every face of the result: the names it has are those the referee gives
const held = (shape, parts, what, own = false) => { let good = true; for (const f of shape.faces()) { const want = []; for (const q of parts) { const i = q.on(f.point); if (i >= 0) want.push({ shape: q.s.id, face: i }); }
    const has = f.from.filter((q) => q.shape !== shape.id), same = want.length ? text(has) === text(want) : own && f.from.length === 1 && f.from[0].face === f.face && !has.length; if (!ok(same, `${what}: face ${f.face} at ${f.point.map((v) => v.toFixed(3))} is ${text(f.from)}, it should be ${text(want) || "of its own"}`)) good = false; } return good; };
const named = (shape, q, face, off) => shape.faces().filter((f) => f.from.some((o) => o.shape === q.s.id && o.face === face && String(o.offset ?? "") === String(off ?? ""))).map((f) => f.face);
const edges = (shape, a, b) => shape.edges().filter((e) => e.faces.length === 2 && ((a.includes(e.faces[0]) && b.includes(e.faces[1])) || (b.includes(e.faces[0]) && a.includes(e.faces[1]))));

// ---- known answers
{ const a = await box(0, 0, 0, 20, 30, 10); ok(a.s.faces().every((f) => text(f.from) === `${a.s.id}.${f.face}` && a.on(f.point) === f.face), "a box is named by itself");
  const s = await one(c.sphere({ center: [0, 0, 0], radius: 5 })); ok(text(s.faces()[0].from) === `${s.id}.0`, "a ball too");
  const e = a.s.edges(); ok(e.length === 12 && e.every((q) => q.faces.length === 2 && q.faces[0] !== q.faces[1]), "an edge tells the faces beside it"); ok(edges(a.s, [BOX.indexOf("top")], [BOX.indexOf("right")]).length === 1, "one between the top and the right");
  // moved, mirrored, grown: the same names, number by number
  for (const [what, r] of [["moved", c.move({ shapes: a.s, to: [3, 4, 5] })], ["mirrored", c.mirror({ shapes: a.s, from: [0, 0, 0], to: [1, 2, 0] })], ["scaled", c.scale({ shapes: a.s, factor: 2 })]]) { const t = await one(r); ok(t.faces().every((f) => text(f.from) === `${a.s.id}.${f.face}`), what); } }
{ // two flush boxes: their tops, bottoms, fronts and backs are one face each, with both names
  const a = await box(0, 0, 0, 20, 30, 10), b = await box(15, 0, 0, 25, 30, 10), r = await one(c.booleanUnion({ shapes: [a.s, b.s] })); ok(r.faceCount === 6, "one block"); held(r, [{ s: a.s, on: (p) => { const i = (Math.abs(p[2]) < E ? 0 : Math.abs(p[2] - 10) < E ? 1 : Math.abs(p[1]) < E ? 2 : Math.abs(p[1] - 30) < E ? 4 : Math.abs(p[0]) < E ? 5 : -1); return i; } }, { s: b.s, on: (p) => (Math.abs(p[2]) < E ? 0 : Math.abs(p[2] - 10) < E ? 1 : Math.abs(p[0] - 40) < E ? 3 : Math.abs(p[1]) < E ? 2 : Math.abs(p[1] - 30) < E ? 4 : -1) }], "faces that became one");
  ok(named(r, a, 3).length === 0 && named(r, b, 5).length === 0, "what lies within is gone");
  // and once more, over a third: three names
  const d = await box(38, 0, 0, 10, 30, 10), q = await one(c.booleanUnion({ shapes: [r, d.s] })); ok([a, b, d].every((x) => named(q, x, 1).join() === named(q, a, 1).join() && named(q, x, 1).length === 1), "three that became one"); }
{ // two boxes that stand apart on a plate, their tops in one plane: each has its own name only
  const p = await box(0, 0, 0, 60, 20, 5), a = await box(5, 5, 5, 10, 10, 8), b = await box(40, 5, 5, 10, 10, 8); held(await one(c.booleanUnion({ shapes: [p.s, a.s, b.s] })), [p, a, b], "tops in one plane"); }
{ // a groove divides the top; cut through, two solids: both parts have the name
  const a = await box(0, 0, 0, 60, 20, 10), t = await box(25, -1, 6, 10, 22, 10), r = await one(c.booleanDifference({ shapes: a.s, tools: t.s })); held(r, [a, t], "a groove"); ok(named(r, a, 1).length === 2, "the top in two");
  const u = await box(25, -1, -1, 10, 22, 30), l = await all(c.booleanDifference({ shapes: a.s, tools: u.s })); ok(l.length === 2 && l.every((s) => named(s, a, 1).length === 1), "two solids"); for (const s of l) held(s, [a, u], "cut in two"); }
{ // a hole whose tool ends flush with the bottom: the bottom is that of the plate, not of the tool
  const a = await box(0, 0, 0, 30, 30, 10), t = await rod(15, 15, 0, 4, 20), r = await one(c.booleanDifference({ shapes: a.s, tools: t.s })); ok(named(r, t, 0).length === 0 && named(r, t, 2).length === 1 && named(r, a, 0).length === 1, "a flush tool");
  // filled again: as before
  const back = await c.deleteHole?.({ face: { shape: r, face: named(r, t, 2)[0] } }); if (back?.ok) ok(back.shapes[0].faceCount === 6 && back.shapes[0].faces().every((f) => text(f.from) === `${a.s.id}.${f.face}` || a.on(f.point) === f.from[0].face), "a hole filled"); }
{ // hollowed, a boss on it: outside the old names, within the same with the new solid; its opened top is the rim. Then the foot of the boss by its names
  const a = await box(0, 0, 0, 80, 54, 10), b = await rod(40, 27, 10, 10, 16), u = await one(c.booleanUnion({ shapes: [a.s, b.s] })), front = named(u, a, 2)[0], s = await one(c.shell({ faces: { shape: u, face: front }, thickness: 3 }));
  ok(s.faces().every((f) => f.from.every((q) => q.shape === a.s.id || q.shape === b.s.id)), "hollowed: every face has an old name"); for (const f of [0, 1, 3, 4, 5]) ok(named(s, a, f).length === 1 && named(s, a, f, s.id).length === 1, `hollowed: ${BOX[f]} outside and within`); ok(named(s, a, 2).length === 1 && !named(s, a, 2, s.id).length, "the rim is the opened face");
  ok(named(s, b, 2).length === 1 && named(s, b, 2, s.id).length === 1 && named(s, b, 1).length === 1 && named(s, b, 1, s.id).length === 1, "the boss outside and within"); const foot = edges(s, named(s, b, 2), named(s, a, 1)); ok(foot.length === 1 && Math.abs(foot[0].begin[2] - 10) < E, "the foot of the boss");
  const f = await one(c.filletEdge({ edges: { shape: s, edge: foot[0].edge }, radius: 2 })); ok(named(f, b, 2).length === 1 && named(f, a, 1).length === 1 && f.faces().filter((q) => q.from[0].shape === f.id).length === 1, "and rounded");
  // hollowed once more (the wall is a solid as well): which hollow is told apart
  const w = await one(c.box({ width: 40, depth: 40, height: 40 })), h1 = await one(c.shell({ faces: { shape: w, face: 1 }, thickness: 8 })), h2 = await c.shell({ faces: { shape: h1, face: h1.faces().find((q) => q.from[0].face === 0 && !q.from[0].offset).face }, thickness: 2 });
  if (ok(h2.ok, `hollowed twice ${h2.why ?? ""}`)) { const l = new Set(h2.shapes[0].faces().flatMap((q) => q.from).filter((q) => q.shape === w.id && q.face === 3).map((q) => String(q.offset ?? ""))); ok(l.size === 4 && l.has(`${h1.id},${h2.shapes[0].id}`), `a wall with four sides: ${[...l].join(" | ")}`); } }
{ // through helpers (the tool of a hole is no shape that was given): named by the result, and no number that nobody knows
  const a = await box(0, 0, 0, 30, 30, 10), r = await one(c.roundHole({ face: { shape: a.s, near: [15, 15, 10] }, radius: 3, depth: 5 })); ok(r.faces().every((f) => f.from.every((q) => q.shape === a.s.id || q.shape === r.id)), "a hole"); ok(named(r, a, 1).length === 1, "its plate"); }
{ // pushed, pulled, folded, a corner moved
  const a = await box(0, 0, 0, 30, 20, 10); for (const how of ["auto", "extend", "natural"]) for (const d of [4, -3]) { const r = await one(c.pushPull({ face: { shape: a.s, face: 3 }, distance: d, neighbours: how })); ok(r.faces().length === 6 && named(r, a, 3).length === 1 && Math.abs(r.faces()[named(r, a, 3)[0]].point[0] - 30 - d) < E && BOX.every((_, f) => named(r, a, f).length === 1), `pushed by ${d}, ${how}`); }
  const r = await one(c.foldFace({ face: { shape: a.s, face: 1 }, from: [15, 0, 10], to: [15, 20, 10], angle1: 10 })); ok(named(r, a, 1).length === 2 && [0, 2, 3, 4, 5].every((f) => named(r, a, f).length === 1), "folded: two parts of one face"); }
{ // a sheet and what it is made thick by
  const q = (await c.plane?.({ width: 20, depth: 10 }))?.shapes?.[0]; if (q) { const r = await one(c.offsetSrf({ shapes: q, distance: 2 })); ok(text(r.faces()[0].from) === `${q.id}.0+${r.id}`, "a sheet moved along its normals"); } }

// ---- by lot: a plate with a boss, a block and holes; other sizes each time, the same names
let done = 0, refused = {}; const fails = async (k, f) => { try { await f(); } catch (e) { if (!e.refused) throw e; refused[k] = (refused[k] ?? 0) + 1; } };
for (let i = 0; i < rounds; ++i) { const w = from(60, 100), d = from(50, 80), h = from(8, 16), a = await box(0, 0, 0, w, d, h), r = from(6, 10), x = from(18, w / 2), y = from(18, d - 18), b = await rod(x, y, i % 3 ? h : h / 2, r, from(10, 20)), k = await box(w - 16, i % 2 ? 0 : 6, i % 4 ? h : 0, i % 5 ? 10 : 16, 12, i % 4 ? 9 : h), t = await rod(w - from(6, 9), d - from(6, 9), i % 2 ? 0 : -1, 3, 40), v = await rod(w / 2 + 8, 8, h - 4, 3, 30);
  await fails("solid", async () => { const u = await one(c.booleanUnion({ shapes: [a.s, b.s, k.s] })), s = await one(c.booleanDifference({ shapes: u, tools: [t.s, v.s] })); ++done; const parts = [a, b, k, t, v];
    // a place on two of them at once is on a face that has become one, or is of the one that touches from within: the referee asks both sides of it
    const near = (q) => ({ s: q.s, on: (p) => q.on(p) }); let amiss = 0; for (const f of s.faces()) { const may = parts.map((q) => [q, near(q).on(f.point)]).filter((z) => z[1] >= 0).map(([q, j]) => `${q.s.id}.${j}`), has = f.from.map((q) => `${q.shape}.${q.face}`); const flat = f.from.length > 1 || may.length > 1; if (!has.length || !may.length || !may.some((m) => has.includes(m)) || (!flat && text(f.from) !== may[0])) ++amiss; } ok(!amiss, `${i}: ${amiss} faces amiss`);
    const side = named(s, b, 2), top = named(s, a, 1), foot = edges(s, side, top); if (!ok(side.length === 1 && top.length >= 1 && foot.length === 1 && Math.abs(Math.hypot(foot[0].middle[0] - x, foot[0].middle[1] - y) - r) < E && Math.abs(foot[0].middle[2] - h) < E, `${i}: the foot of the boss`)) return;
    await fails("fillet", async () => { const f = await one(c.filletEdge({ edges: { shape: s, edge: foot[0].edge }, radius: 1.5 })); ok(edges(f, named(f, b, 2), named(f, a, 1)).length === 0 && named(f, b, 2).length === 1 && f.faces().filter((q) => q.from.some((o) => o.shape === f.id)).length === 1, `${i}: rounded`); });
    await fails("move", async () => { const by = from(-4, 4), m = await one(c.moveFace({ faces: { shape: s, face: named(s, a, 5)[0] }, from: [0, 0, 0], to: [by, 0, 0] })), l = named(m, a, 5); ok(l.length === 1 && Math.abs(m.faces()[l[0]].point[0] - by) < E && m.faces().every((q) => q.from[0].shape !== m.id), `${i}: a side moved`); });
    await fails("push", async () => { const by = from(1, 4), m = await one(c.pushPull({ face: { shape: s, face: named(s, b, 1)[0] }, distance: by })), l = named(m, b, 1); ok(l.length === 1 && Math.abs(m.faces()[l[0]].point[2] - s.faces()[named(s, b, 1)[0]].point[2] - by) < E && m.faces().every((q) => q.from[0].shape !== m.id), `${i}: the boss higher`); });
    if (i % 6 === 0) await fails("shell", async () => { const q = from(0.8, 2), m = await one(c.shell({ faces: { shape: s, face: named(s, a, 0)[0] }, thickness: q })); let amiss = 0; for (const f of m.faces()) { const o = f.from.filter((z) => z.offset), p = parts.find((z) => o[0]?.shape === z.s.id); if (f.from.some((z) => z.shape === m.id)) ++amiss; else if (o.length) { const out = p === t || p === v; if (Math.abs(away(p, o[0].face, f.point) - (out ? -q : q)) > E) ++amiss; } else if (!parts.some((z) => f.from[0].shape === z.s.id && Math.abs(away(z, f.from[0].face, f.point)) < E)) ++amiss; } ok(!amiss, `${i}: hollowed, ${amiss} faces amiss`); ok(edges(m, named(m, b, 2), named(m, a, 1)).length === 1, `${i}: the foot of the boss after that`); });
  }); for (const q of [a, b, k, t, v]) q.s.delete(); }
// how far a place lies within the surface of a face
function away(q, face, p) { const f = q.s.faces()[face], d = f.normal.reduce((s, v, i) => s + v * (f.point[i] - p[i]), 0); if (q.s.faceCount === 6 || face < 2) return d; const b = q.s.box(), x = (b.min[0] + b.max[0]) / 2, y = (b.min[1] + b.max[1]) / 2; return (b.max[0] - b.min[0]) / 2 - Math.hypot(p[0] - x, p[1] - y); }
ok(done > 0.9 * rounds, `${done} of ${rounds} could be made`);
console.log(`${n - bad} good, ${bad} wrong; by lot ${done} of ${rounds}, refused by the engine: ${JSON.stringify(refused)}`);
process.exit(bad ? 1 : 0);
