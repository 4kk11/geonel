// node bindings/js/example.mjs <a.step> <b.step> <union|intersection|difference> <out.step>
// (after `cmake --workflow --preset wasm`; for example with the two files of samples/geonel. <out.step> must not be there yet)
import { readFile, writeFile } from "node:fs/promises";
import { loadGeonel } from "./geonel_api.mjs";

const [a, b, op, out] = process.argv.slice(2);
if (!out) { console.error("usage: node bindings/js/example.mjs <a.step> <b.step> <union|intersection|difference> <out.step>"); process.exit(4); }
const geonel = await loadGeonel(new URL("../../build/wasm/geonel.mjs", import.meta.url));
const r = await geonel.boolean(await readFile(a), await readFile(b), op);
if (!r.ok) { console.log(`refused [${r.kind}] ${r.why}`); process.exit(1); }
if (r.empty) { console.log("solved, and the result is empty: no file is written"); process.exit(0); }
await writeFile(out, r.step, { flag: "wx" });
console.log(`solved: ${r.faces} faces, volume ${r.volume} (${r.unit}) -> ${out}`);
