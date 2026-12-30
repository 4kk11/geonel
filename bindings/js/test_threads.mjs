// node bindings/js/test_threads.mjs <geonel.mjs> <geonel_mt.mjs> <geonel_wasm_stops.mjs> (ctest: wasm_threads)
// The choice between the module with threads and the one without, the way back, the same answers from both, and what the entrance
// says when a thread stops. A browser is tried by hand: bindings/js/browser/serve.mjs.
import { spawn } from "node:child_process";
import { readFile } from "node:fs/promises";
import { resolve } from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";
import { loadGeonel } from "./geonel_api.mjs";

const [one, mt, stops] = process.argv.slice(2, 5).map((p) => pathToFileURL(resolve(p)).href), S = new URL("../../samples/geonel/", import.meta.url);
let n = 0, bad = 0; const ok = (c, what) => { ++n; if (!c) { ++bad; console.log("FAILED", what); } };
const [box, ball, cutBox, plane] = await Promise.all(["box_mm", "ball_mm", "cut_box", "cut_plane"].map((f) => readFile(new URL(`rhino8_${f}.step`, S))));
const good = async (geonel, threads, what) => { ok(geonel.threads === threads, `${what}: ${geonel.threads} threads, ${geonel.why}`); ok((geonel.why === "") === (threads > 1), `${what}: why "${geonel.why}"`); const r = await geonel.boolean(box, ball, "difference"); ok(r.ok && r.faces === 8 && Math.abs(r.volume - 916.224196) < 1e-5, `${what}: ${r.why}`); geonel.close(); };
const cores = Math.min(8, navigator.hardwareConcurrency);

// which module is taken
if (cores > 1) await good(await loadGeonel(one), cores, "auto");
await good(await loadGeonel(one, { threads: 1 }), 1, "one asked for"); await good(await loadGeonel(one, { threads: 2 }), 2, "two"); await good(await loadGeonel(one, { threads: 16 }), 16, "sixteen");
await good(await loadGeonel(one, { threads: 4, threadsUrl: mt }), 4, "told where");
await good(await loadGeonel(`${one}?v=1`, { threads: 4 }), 4, "beside, with a query");
for (const threads of [0, -1, 1.5, 65, "8", null]) { let e; try { await loadGeonel(one, { threads }); } catch (x) { e = x; } ok(e instanceof TypeError, `threads ${threads} is refused`); }
// as in a page that is not isolated, and one without SharedArrayBuffer (Node's own are put back)
{ const s = globalThis.SharedArrayBuffer; delete globalThis.SharedArrayBuffer; const geonel = await loadGeonel(one, { threads: 8 }); globalThis.SharedArrayBuffer = s; ok(/SharedArrayBuffer/.test(geonel.why), geonel.why); await good(geonel, 1, "no SharedArrayBuffer"); }
{ const w = Atomics.wait; Atomics.wait = () => { throw new TypeError("no"); }; const geonel = await loadGeonel(one, { threads: 8 }); Atomics.wait = w; ok(/may not wait/.test(geonel.why), geonel.why); await good(geonel, 1, "a thread that may not wait"); }
// the way back: not there, not a module, workers that do not start, and one that never says anything
const text = (s) => `data:text/javascript,${encodeURIComponent(s)}`, real = `import make from ${JSON.stringify(mt)};`;
await good(await loadGeonel(one, { threads: 4, threadsUrl: `${mt}.none.mjs` }), 1, "no such file");
await good(await loadGeonel(one, { threads: 4, threadsUrl: text("export default 1;") }), 1, "no module");
await good(await loadGeonel(one, { threads: 4, threadsUrl: text(`${real} export default (o) => make({ ...o, locateFile: (f) => f + ".none" });`) }), 1, "no .wasm");
await good(await loadGeonel(one, { threads: 4, threadsUrl: text(`${real} export default (o) => { const p = make(o); setTimeout(() => o.PThread.unusedWorkers[1]?.onerror(new Error("told")), 0); return p.then(() => new Promise(() => {})); };`) }), 1, "a worker that does not start");
{ const t0 = performance.now(), geonel = await loadGeonel(one, { threads: 4, threadsUrl: text("export default () => new Promise(() => {});"), loadSeconds: 0.3 }); ok(performance.now() - t0 < 5000 && /0.3 seconds/.test(geonel.why), geonel.why); await good(geonel, 1, "one that never starts"); }

// fewer workers than threads: nobody waits for one that is not there
{ const geonel = await loadGeonel(one, { threads: 8, threadsUrl: text(`${real} export default (o) => { o.geonelThreads = 2; return make(o); };`) }); await good(geonel, 8, "8 threads, 1 worker made before"); }

// the same answers, to the last letter, from both; also asked for all at once, and by two modules beside each other
{ const a = await loadGeonel(one, { threads: 1 }), b = await loadGeonel(one, { threads: 8 }), c = await loadGeonel(one, { threads: 3 });
  const bare = (r) => { const { seconds, ...rest } = r; return JSON.stringify(rest); };
  const asks = [...["union", "intersection", "difference"].flatMap((op) => [(e) => e.boolean(box, ball, op), (e) => e.boolean(new TextDecoder().decode(ball), box, op, { merge: "none" }), (e) => e.many(op, [box], [ball])]), (e) => e.split([cutBox], [plane]), (e) => e.boolean("nothing", ball, "union")];
  const want = []; for (const f of asks) want.push(bare(await f(a)));
  for (const e of [b, c]) { for (let i = 0; i < asks.length; ++i) ok(bare(await asks[i](e)) === want[i], `the same answer, ask ${i}, ${e.threads} threads`); }
  const all = await Promise.all(asks.flatMap((f) => [f(b), f(c)])); ok(all.every((r, i) => bare(r) === want[i >> 1]), "all at once");
  b.close(); const r = await Promise.all([asks[0](b), asks[0](b)]); ok(r.every((x) => bare(x) === want[0]) && b.threads === 8, "after close: it starts anew"); b.close(); c.close(); }

// a thread that stops: told, within seconds, and the call after it is answered
{ const geonel = await loadGeonel(one, { threads: 4, threadsUrl: stops }), ask = (what) => geonel.boolean("", "", "union", { solidA: what });
  const fine = async (w) => { const r = await ask(0); ok(r.ok && r.step === "good" && geonel.threads === 4, `the call after ${w}: ${r.why}`); };
  await fine("nothing");
  for (const [what, name] of [[1, "a trap"], [3, "a call without end"], [4, "a trap that is caught"]]) { const t0 = performance.now(), r = await ask(what); ok(!r.ok && r.kind === "internal" && /stopped/.test(r.why) && r.step === "" && performance.now() - t0 < 10000, `${name}: ${JSON.stringify(r)}`); await fine(name); }
  const t = await ask(2); ok(!t.ok && t.why === "thrown on a worker", `a throw: ${t.why}`); await fine("a throw");
  const big = await ask(5); ok(big.ok && big.step.length === (300 << 20) + 3 && big.step.endsWith("xend"), "the memory grown by a worker"); await fine("the growth");
  const far = await ask(7); ok(far.ok && far.step.length === (100 << 20) + 3 && far.step.endsWith("yend") && geonel.memory > 2 ** 31, `an answer beyond 2 GB: ${far.why}`); await fine("the answer beyond 2 GB"); geonel.close(); ok(geonel.memory === 0, "close lets go of the memory");
  const none = await ask(6); ok(!none.ok && none.why === "std::bad_alloc", `no memory: ${JSON.stringify(none).slice(0, 200)}`); await fine("no memory"); geonel.close(); }

// a program that has an answer ends by itself: the workers do not hold it
{ const s = `import(${JSON.stringify(new URL("geonel_api.mjs", import.meta.url).href)}).then(async ({ loadGeonel }) => { const e = await loadGeonel(${JSON.stringify(one)}, { threads: 8 }); console.log(e.threads); });`;  // (no --input-type: Node hands it on to the workers, which do not take it)
  const p = spawn(process.execPath, ["-e", s], { stdio: ["ignore", "pipe", "inherit"], cwd: fileURLToPath(S) }); let out = ""; p.stdout.on("data", (d) => { out += d; });
  const timer = setTimeout(() => p.kill(), 20000), code = await new Promise((r) => p.on("exit", (c) => r(c))); clearTimeout(timer); ok(code === 0 && out.trim() === "8", `a program ends by itself: ${code} ${out}`); }

console.log(`wasm_threads: ${n} checks, ${bad} failed`); process.exit(bad ? 1 : 0);
