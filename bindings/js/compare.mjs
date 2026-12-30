// node bindings/js/compare.mjs <geonel of this machine> <build/wasm/geonel.mjs> <folder of operands> [threads, default auto]
// The module by its entrance against geonel, on real parts: three Booleans with each of four tools, the three tools together taken
// off (many), the cut by one of them (split). The operands: `fb_all_step <file of the corpus> 0 <folder> all`, for each file.
// Status and faces have to be the same, the volumes within 1e-6; one further apart than 1e-9 is printed ("apart"): the last digits of
// sin, cos and long double are not the same everywhere, and a tie in the engine can go the other way. Exit code 1 where one differs.
import { execFile } from "node:child_process";
import { mkdtemp, readFile, readdir, rm } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join, resolve } from "node:path";
import { pathToFileURL } from "node:url";
import { loadGeonel } from "./geonel_api.mjs";

const OUT = Symbol("out");
const [exe, mod, folder] = process.argv.slice(2, 5).map((p) => resolve(p)), threads = Number(process.argv[5]) || "auto";
const geonel = await loadGeonel(pathToFileURL(mod), { threads }), tmp = await mkdtemp(join(tmpdir(), "geonel_wasm_")); let nOut = 0;
const native = (args) => new Promise((ok) => execFile(exe, [...args, "--json", "--force"], { maxBuffer: 1 << 26 }, (e, text) => { try { const j = JSON.parse(text.trim().split("\n").pop()); ok({ ok: j.status === "solved" || j.status === "empty", volume: j.result?.volume ?? 0, faces: j.result?.faces ?? 0, s: j.seconds?.total, why: j.why }); } catch { ok({ ok: false, why: `no answer: ${e?.message}` }); } }));
let n = 0, solved = [0, 0], bad = 0, most = 0; const t = [[], []], kinds = {};
async function one(name, args, run) {  // (a name of its own for every output: a scanner may still hold the last one)
  const out = join(tmp, `out${++nOut}.step`); args = args.map((x) => (x === OUT ? out : x));
  const x = await native(args), t0 = performance.now(), y = await run(), dt = performance.now() - t0; ++n; const kind = args[0] === "many" || args[0] === "split" ? args[0] : args[2]; kinds[kind] = (kinds[kind] ?? 0) + 1;
  solved[0] += x.ok; solved[1] += y.ok; const far = x.ok && y.ok && x.volume ? Math.abs(x.volume - y.volume) / x.volume : 0;
  if (x.ok !== y.ok || (x.ok && (x.faces !== y.faces || !(far <= 1e-6)))) { ++bad; console.log("DIFFERENT", name, x, { ok: y.ok, volume: y.volume, faces: y.faces, why: y.why }); }
  else if (far > 1e-9) console.log("apart", far.toPrecision(2), name);
  most = Math.max(most, far); if (x.ok && y.ok) { t[0].push(x.s * 1e3); t[1].push(dt); }
}
try {
  const names = (await readdir(folder)).filter((f) => /_k\d+\.step$/.test(f)).sort();
  for (const f of names) {
    const a = join(folder, f), tool = (c) => a.replace(/\.step$/, `_${c}.step`), A = await readFile(a), T = {}; for (const c of "cbsm") T[c] = await readFile(tool(c));
    for (const c of "cbsm") for (const op of ["union", "intersection", "difference"]) await one(`${f} ${c} ${op}`, [a, tool(c), op, OUT], () => geonel.boolean(A, T[c], op));
    await one(`${f} many`, ["many", "difference", OUT, a, "--with", tool("c"), tool("b"), tool("s")], () => geonel.many("difference", [A], [T.c, T.b, T.s]));
    await one(`${f} split`, ["split", OUT, a, "--with", tool("c")], () => geonel.split([A], [T.c]));
  }
  const sum = (v) => v.reduce((x, y) => x + y, 0), mid = (v, q = 0.5) => [...v].sort((x, y) => x - y)[Math.floor(q * v.length)] ?? NaN;
  console.log(`${names.length} solids, ${n} calls ${JSON.stringify(kinds)}: answered ${solved[0]} by geonel, ${solved[1]} by the module (${geonel.threads} threads); ${bad} different; volumes at most ${most.toPrecision(2)} apart`);
  console.log(`ms of a call with reading, checks and writing: geonel median ${mid(t[0]).toFixed(1)}, 95% ${mid(t[0], 0.95).toFixed(0)}; module median ${mid(t[1]).toFixed(1)}, 95% ${mid(t[1], 0.95).toFixed(0)}; all together ${(sum(t[1]) / sum(t[0])).toFixed(2)} times`);
} finally { await rm(tmp, { recursive: true, force: true }); }
process.exit(bad || !n ? 1 : 0);
