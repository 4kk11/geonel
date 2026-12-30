// node demo/build.mjs <build/wasm/ek_demo.js> <out.html> - the module, its worker, the page and three samples as one file that opens by a double click.
import { readFile, writeFile } from "node:fs/promises";
const [glue, out] = process.argv.slice(2), here = (p) => readFile(new URL(p, import.meta.url), "utf8");
const safe = (v) => JSON.stringify(v).replace(/</g, "\\u003c").replace(/\u2028|\u2029/g, " "), samples = {};
for (const [k, f] of [["vase", "vase_box_A"], ["pillow", "freeform_box_A"], ["nring", "nurbstorus_box_A"]]) samples[k] = await here(`../samples/pairs/${f}.step`);
const parts = { '/*WORKER*/""': safe(`${await readFile(glue, "utf8")}\n${await here("worker.js")}`), "/*SAMPLES*/{}": safe(samples), "/*MAIN*/": await here("main.js") };
let page = await here("page.html"); for (const [k, v] of Object.entries(parts)) { if (page.split(k).length !== 2) throw new Error(`${k} is expected once in page.html`); page = page.replace(k, () => v); }
await writeFile(out, page); console.log(`${out}: ${(page.length / 1e6).toFixed(1)} MB`);
