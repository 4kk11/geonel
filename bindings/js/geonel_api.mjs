// geonel_api.mjs - the fast engine from JavaScript: Node, or a worker of a browser.
//
//   import { loadGeonel } from "./geonel_api.mjs";
//   const geonel = await loadGeonel(new URL("../../build/wasm/geonel.mjs", import.meta.url));
//   const r = await geonel.boolean(textA, textB, "difference");
//   if (r.ok && !r.empty) save(r.step);  else console.log(r.kind, r.why);
//
//   boolean(a, b, op, {solidA, solidB, placed, merge})      one solid of a, one of b
//   many(op, [a...], [b...], {placed, merge})               all solids of the files
//   split([a...], [cutters...], {keep, placed, merge})      keep: "all", "front", "back"
// op: "union", "intersection", "difference"; merge: "none", "planes" (default), "all". A text is a string or a Uint8Array.
//   fillet(a, {radius, edges, near, convex, concave, all, toRadius, fitSeconds, solid, placed, merge})   edges of one solid rounded
//   chamfer(a, {distance, edges, near, convex, concave, all, solid, placed, merge})                       edges cut off flat
//   edges(a, {solid, placed})   the edges of a solid and their numbers: ok, kind, why, unit, edges
// edges: numbers, or {edge, radius} ({edge, distance}); near: points [x, y, z], each takes the sharp edge nearest to it.
//
// The answer: ok, empty, kind and why (not ok), step (the text of the file; "" unless ok and not empty), volume, faces,
// solids, parts, sums, unit, a, b, seconds. A refusal is an answer, not an exception; a wrong argument throws TypeError.
// There is no limit of time: the call holds its thread until it ends. Who needs one runs it in a worker and ends that.
//
// Threads: where they can be used, the module with threads is taken (geonel_mt.mjs, looked for beside geonel.mjs), else the one
// without; the answers are the same. A browser has them in a worker of a page that is cross-origin isolated (two headers of the
// server: docs/USAGE.md, 1.1), not on the thread of the page itself, which may not wait.
//   loadGeonel(url, {threads, threadsUrl, loadSeconds})
//     threads: "auto" (default: as many as there are cores, at most 8), 1 (the module without threads), or how many, to 64
//     threadsUrl: where the module with threads is, when it is not beside or has another name
//     loadSeconds: how long the module with threads may take to start before the other is taken (default 30)
//   geonel.threads: how many it has; geonel.why: why there is only one ("" with threads)
//   geonel.memory: how many bytes the module holds; it grows with the largest call and stays (4 GB at most)
//   geonel.close(): ends the threads and lets go of the memory; a call after it starts anew
import { cadOf } from "./geonel_cad_api.mjs";
const OPS = { union: 0, intersection: 1, difference: 2 }, MERGE = { none: 0, planes: 1, all: 2 }, KEEP = { all: 0, front: 1, back: -1 };
function pick(table, name, what) { if (!Object.hasOwn(table, name)) throw new TypeError(`${what}: ${Object.keys(table).join(", ")} is expected, got ${String(name)}`); return table[name]; }
function positive(v, what) { if (!(typeof v === "number" && v > 0 && Number.isFinite(v))) throw new TypeError(`${what}: a number more than 0 is expected, got ${String(v)}`); return v; }
// which edges of a fillet or a chamfer, checked before anything is handed to the module
function wanted(o, size) {
  const { edges = [], near = [], convex = false, concave = false, all = false } = o;
  if (!Array.isArray(edges) || !Array.isArray(near)) throw new TypeError("edges and near are arrays");
  const picks = edges.map((e) => { const one = typeof e === "number" ? { edge: e } : e; const k = one?.edge, r = one?.[size];
    if (!Number.isInteger(k) || k < 0 || k > 1e6) throw new TypeError("the number of an edge is a whole number from 0");
    return [k, r === undefined ? 0 : positive(r, size)]; });
  const points = near.map((p) => { if (!Array.isArray(p) || p.length !== 3 || !p.every(Number.isFinite)) throw new TypeError("a point of near is [x, y, z]"); return p; });
  const cv = !!(convex || all), cc = !!(concave || all);
  if (!picks.length && !points.length && !cv && !cc) throw new TypeError("which edges? (edges, near, all, convex, concave)");
  const common = o[size] === undefined && picks.length && picks.every((p) => p[1] > 0) && !points.length && !cv && !cc ? 0 : positive(o[size], size);
  return { picks, points, cv, cc, common, hand(m) { for (const [k, r] of picks) m._geonel_pick(k, r); for (const p of points) m._geonel_near(p[0], p[1], p[2]); } }; }
function solid(k) { if (!Number.isInteger(k) || k < 0 || k > 1e6) throw new TypeError("the number of a solid is a whole number from 0"); return k; }

// why threads cannot be used here; "" where they can
function without() {
  if (typeof SharedArrayBuffer !== "function") return "there is no SharedArrayBuffer (the page is not cross-origin isolated)";
  if (!globalThis.process?.versions?.node && globalThis.crossOriginIsolated !== true) return "the page is not cross-origin isolated";
  try { Atomics.wait(new Int32Array(new SharedArrayBuffer(4)), 0, 1, 0); } catch { return "this thread may not wait (the thread of a page): call from a worker"; }
  return ""; }

// the module with n threads. A worker that does not start, or that stops, is told by its `error`: Emscripten would wait for ever, or throw it at nobody
async function startThreads(load, n, seconds) {
  let fail, over = false; const failed = new Promise((_, no) => { fail = no; });
  const o = { geonelThreads: n }, it = { m: null, threads: n, dead: false, end() { over = true; o.PThread?.terminateAllThreads(); } };
  // (heard from the moment that they are made: a browser may refuse one while the .wasm is still loading. Emscripten puts its own in later, so once more then)
  const hear = () => { for (const w of o.PThread?.unusedWorkers ?? []) w.onerror = (e) => { e?.preventDefault?.(); it.dead = true; fail(new Error(`a worker stopped: ${e?.message || "it could not be loaded"}`)); }; };
  o.preRun = [hear];
  const timer = setTimeout(() => fail(new Error(`it did not start in ${seconds} seconds`)), seconds * 1e3);
  const start = async () => { const make = (await load()).default; if (over) return null; const p = make(o); hear(); const m = await p; m._geonel_threads(n); return m; };
  try { it.m = await Promise.race([start(), failed]); return it; } catch (e) { it.end(); throw e; } finally { clearTimeout(timer); } }

export async function loadGeonel(moduleUrl, { maxBytes = 256 * 1024 * 1024, threads = "auto", threadsUrl, loadSeconds = 30 } = {}) {
  if (threads !== "auto" && !(Number.isInteger(threads) && threads >= 1 && threads <= 64)) throw new TypeError('threads: "auto" or a whole number from 1 to 64 is expected');
  // where the module is: a URL, or a function that imports it (a bundler follows `() => import("./x.mjs")`, not a URL made at run time)
  const loader = (x) => (typeof x === "function" ? x : () => import(/* @vite-ignore */ /* webpackIgnore: true */ String(x)));
  const url = typeof moduleUrl === "function" ? "" : String(moduleUrl), load = loader(moduleUrl), beside = /(^|\/)geonel\.mjs(?=$|[?#])/, enc = new TextEncoder(), dec = new TextDecoder();
  const many = threadsUrl ? loader(threadsUrl) : beside.test(url) ? loader(url.replace(beside, "$1geonel_mt.mjs")) : null, want = threads === "auto" ? Math.min(8, globalThis.navigator?.hardwareConcurrency || 1) : threads;
  let why = want < 2 ? (threads === 1 ? "one was asked for" : "there is one core") : without() || (many ? "" : "where the module with threads is was not told (threadsUrl)"), starting = null;
  async function start() {
    if (!why) try { return await startThreads(many, want, loadSeconds); } catch (e) { why = `the module with threads did not start: ${e?.message ?? e}`; }
    return { m: await (await load()).default(), threads: 1, dead: false, end() {} }; }
  // the module that is there, or a new one (one for all the calls that wait for it)
  const ready = () => { if (now && !now.dead) return now; drop(); starting ??= start().then((x) => (now = x)).finally(() => { starting = null; }); return starting; };
  const drop = () => { if (now?.m) now.m.geonelGone = true; now?.end(); now = null; };
  // the memory as it is now: with threads it may have grown on another one, and HEAPU8 would still be the shorter one
  const memory = (m) => (m.wasmMemory ? new Uint8Array(m.wasmMemory.buffer) : m.HEAPU8);
  let now = null;
  const commands = cadOf(async () => { const { m } = await ready(); commands.fill(m); return { m, drop }; });
  commands.fill((await ready()).m);
  async function call(a, b, run) {
    const texts = [a, b].map((v) => v.map((t) => { if (typeof t === "string") return enc.encode(t); if (t instanceof Uint8Array) return t; throw new TypeError("a text is a string or a Uint8Array"); }));
    const size = texts.flat().reduce((n, t) => n + t.length, 0);
    const no = (kind, why) => ({ ok: false, empty: false, kind, why, step: "" });
    if (size > maxBytes) return no("input", `the texts together are larger than ${maxBytes} bytes (maxBytes)`);
    const { m } = await ready();
    try {
      m._geonel_begin();
      for (const side of [0, 1]) for (const t of texts[side]) {
        const p = m._malloc(t.length || 1) >>> 0; if (!p) { m._geonel_begin(); return no("internal", "out of memory"); }
        memory(m).set(t, p); const took = m._geonel_text(side, p, t.length); m._free(p); if (!took) { m._geonel_begin(); return no("internal", "out of memory"); } }
      run(m);
      const bytes = (p, n) => dec.decode(memory(m).slice(p >>> 0, (p >>> 0) + (n >>> 0)));  // (slice: a copy that is not shared, which a TextDecoder of a browser asks for)
      const r = JSON.parse(bytes(m._geonel_json(), m._geonel_json_size())); r.step = r.ok ? bytes(m._geonel_step(), m._geonel_step_size()) : "";
      m._geonel_begin(); return r;
    } catch (e) {  // a trap (the stack, the memory): what the module holds is not to be used again, the next call starts a new one
      drop(); return no("internal", `the module stopped: ${e === "unwind" ? "one of its threads did" : e?.message ?? e}`); }
  }
  const shaped = (a, options, size, run) => { const w = wanted(options, size), i = solid(options.solid ?? 0), g = pick(MERGE, options.merge ?? "planes", "merge"); return call([a], [], (m) => { w.hand(m); run(m, w, i, options.placed ? 1 : 0, g); }); };
  return {
    cad: commands.cad,
    fillet(a, options = {}) { const to = options.toRadius === undefined ? 0 : positive(options.toRadius, "toRadius"), fit = options.fitSeconds === undefined ? 0 : positive(options.fitSeconds, "fitSeconds"); return shaped(a, options, "radius", (m, w, i, p, g) => m._geonel_fillet(i, w.common, to, w.cv ? 1 : 0, w.cc ? 1 : 0, fit, p, g)); },
    chamfer(a, options = {}) { return shaped(a, options, "distance", (m, w, i, p, g) => m._geonel_chamfer(i, w.common, w.cv ? 1 : 0, w.cc ? 1 : 0, p, g)); },
    async edges(a, { solid: k = 0, placed = false } = {}) { const i = solid(k); const { step, empty, ...r } = await call([a], [], (m) => m._geonel_edges(i, placed ? 1 : 0)); r.edges ??= []; return r; },
    get threads() { return now?.threads ?? (why ? 1 : want); },
    get why() { return why; },
    get memory() { return now?.m ? memory(now.m).length : 0; },
    close() { drop(); },
    boolean(a, b, op, { solidA = 0, solidB = 0, placed = false, merge = "planes" } = {}) { const o = pick(OPS, op, "op"), g = pick(MERGE, merge, "merge"), i = solid(solidA), j = solid(solidB); return call([a], [b], (w) => w._geonel_boolean(o, i, j, placed ? 1 : 0, g)); },
    many(op, a, b = [], { placed = false, merge = "planes" } = {}) { const o = pick(OPS, op, "op"), g = pick(MERGE, merge, "merge"); return call(a, b, (w) => w._geonel_many(o, placed ? 1 : 0, g)); },
    split(a, cutters, { keep = "all", placed = false, merge = "planes" } = {}) { const k = pick(KEEP, keep, "keep"), g = pick(MERGE, merge, "merge"); return call(a, cutters, (w) => w._geonel_split(k, placed ? 1 : 0, g)); },
  };
}
