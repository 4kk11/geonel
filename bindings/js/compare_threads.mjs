// node bindings/js/compare_threads.mjs <build/wasm/ek_fast.mjs> <folder of operands> [every 1] [shard 0/1] [threads 8] [rounds 1] [only: text in the name]
// The module without threads against the one with, on real parts (the folder: as for compare.mjs): the whole answer, the text of the
// STEP file too, has to be the same to the last letter. Time: both one after the other for each call, which is first alternates; with
// rounds > 1 the median of each. Several shards beside each other are for the answers, not for the times. Exit code 1 where one differs.
import { readFile, readdir } from "node:fs/promises";
import { join, resolve } from "node:path";
import { pathToFileURL } from "node:url";
import { loadEkFast } from "./ek_fast_api.mjs";

const [mod, folder, every = "1", shard = "0/1", threads = "8", rounds = "1", only = ""] = process.argv.slice(2), [me, of] = shard.split("/").map(Number);
const url = pathToFileURL(resolve(mod)), E = [await loadEkFast(url, { threads: 1 }), await loadEkFast(url, { threads: Number(threads) })];
if (E[1].threads !== Number(threads)) { console.log(`no threads: ${E[1].why}`); process.exit(1); }
const mid = (v, q = 0.5) => [...v].sort((x, y) => x - y)[Math.min(v.length - 1, Math.floor(q * v.length))] ?? NaN, sum = (v) => v.reduce((x, y) => x + y, 0), bare = ({ seconds, ...r }) => JSON.stringify(r);
const t = [[], []]; let n = 0, solved = 0, refused = 0, bad = 0, stopped = 0;
async function one(name, run) {
  const r = [], v = [[], []];
  for (let k = 0; k < Number(rounds); ++k) for (const i of (n + k) % 2 ? [1, 0] : [0, 1]) { const t0 = performance.now(); r[i] = await run(E[i]); v[i].push(performance.now() - t0); }
  ++n; for (const i of [0, 1]) t[i].push(mid(v[i])); if (r[0].ok) ++solved; else ++refused; if (r.some((x) => /stopped/.test(x.why))) ++stopped;
  if (bare(r[0]) !== bare(r[1])) { ++bad; console.log("DIFFERENT", name, ...r.map((x) => JSON.stringify({ ok: x.ok, faces: x.faces, volume: x.volume, why: x.why, step: x.step.length }))); } }
const there = new Set(await readdir(folder)), whole = (f) => [..."cbsm"].every((c) => there.has(f.replace(/\.step$/, `_${c}.step`))), all = [...there].filter((f) => /_k\d+\.step$/.test(f) && f.includes(only)).sort(), names = all.filter(whole).filter((_, i) => i % Number(every) === 0).filter((_, i) => i % of === me);
for (const f of names) {
  const T = {}, A = await readFile(join(folder, f)); for (const c of "cbsm") T[c] = await readFile(join(folder, f.replace(/\.step$/, `_${c}.step`)));
  for (const c of "cbsm") for (const op of ["union", "intersection", "difference"]) await one(`${f} ${c} ${op}`, (e) => e.boolean(A, T[c], op));
  await one(`${f} many`, (e) => e.many("difference", [A], [T.c, T.b, T.s])); await one(`${f} split`, (e) => e.split([A], [T.c])); }
const part = all.filter((f) => !whole(f)); if (part.length) console.log(`left out, a tool is missing: ${part.length} of ${all.length} solids (${part[0]} ...)`);
console.log(`${names.length} solids, ${n} calls: ${solved} answered, ${refused} refused, ${bad} different, ${stopped} stopped`);
console.log(`ms of a call with reading, checks and writing, 1 / ${threads} threads: all together ${sum(t[0]).toFixed(0)} / ${sum(t[1]).toFixed(0)} (${(sum(t[0]) / sum(t[1])).toFixed(2)} times), median ${mid(t[0]).toFixed(1)} / ${mid(t[1]).toFixed(1)}, 95% ${mid(t[0], 0.95).toFixed(0)} / ${mid(t[1], 0.95).toFixed(0)}, most ${mid(t[0], 1).toFixed(0)} / ${mid(t[1], 1).toFixed(0)}`);
console.log(`memory of the module at the end, MB: ${E.map((e) => (e.memory / 1048576).toFixed(0)).join(" / ")}; the process ${(process.memoryUsage().rss / 1048576).toFixed(0)}`);
process.exit(bad || !n ? 1 : 0);
