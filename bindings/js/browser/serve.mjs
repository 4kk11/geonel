// node bindings/js/browser/serve.mjs <folder with ek_fast.mjs, ek_fast_mt.mjs and their .wasm> [folder of operands, as for compare_threads.mjs] [how many of them, 13]
// The module in a real browser, tried by hand: the same page from three servers of this machine (127.0.0.1 only; Ctrl+C ends them):
//   http://localhost:8781  with the two headers that threads need (docs/USAGE.md, 1.1): the page has to say "threads: 8" (or the cores, if fewer)
//   http://localhost:8782  without them: "threads: 1"
//   http://localhost:8783  with them but for ek_fast_mt.mjs, so that the browser stops its workers: "threads: 1" too, soon
// It serves the files of the list below and no other: a path of a request is looked up, never opened.
import { createServer } from "node:http";
import { readFile, readdir } from "node:fs/promises";
import { join, resolve } from "node:path";

const [build, parts, many = "13"] = process.argv.slice(2); if (!build) { console.error("usage: node bindings/js/browser/serve.mjs <build/wasm> [folder of operands] [how many]"); process.exit(4); }
const at = (p) => new URL(p, import.meta.url), files = new Map([["/", at("page.html")], ["/page.js", at("page.js")], ["/worker.js", at("worker.js")], ["/ek_fast_api.mjs", at("../ek_fast_api.mjs")]]);
for (const f of ["ek_fast.mjs", "ek_fast.wasm", "ek_fast_mt.mjs", "ek_fast_mt.wasm"]) files.set(`/${f}`, join(resolve(build), f));
for (const f of ["box_mm", "ball_mm"]) files.set(`/${f}.step`, at(`../../../samples/geonel/rhino8_${f}.step`));
let count = 0;
if (parts) { const there = new Set(await readdir(parts)), all = [...there].filter((f) => /_k\d+\.step$/.test(f) && there.has(f.replace(/\.step$/, "_c.step"))).sort(), step = Math.max(1, Math.floor(all.length / Number(many)));
  for (const f of all.filter((_, i) => i % step === 0).slice(0, Number(many))) { files.set(`/part/${count}/a`, join(parts, f)); files.set(`/part/${count++}/b`, join(parts, f.replace(/\.step$/, "_c.step"))); } }
const type = { html: "text/html; charset=utf-8", js: "text/javascript", mjs: "text/javascript", wasm: "application/wasm" };
const heads = { "Cross-Origin-Opener-Policy": "same-origin", "Cross-Origin-Embedder-Policy": "require-corp" };
function serve(port, headers) {
  createServer(async (q, r) => {
    const path = new URL(q.url, "http://localhost").pathname, more = { ...headers(path), "Cache-Control": "no-store", "X-Content-Type-Options": "nosniff" };
    if (q.method !== "GET") { r.writeHead(405, more).end(); return; }
    if (path === "/parts") { r.writeHead(200, { ...more, "Content-Type": "application/json" }).end(String(count)); return; }
    const f = files.get(path); if (!f) { r.writeHead(404, more).end(); return; }
    try { const b = await readFile(f); r.writeHead(200, { ...more, "Content-Type": type[path === "/" ? "html" : path.split(".").pop()] ?? "text/plain" }).end(b); } catch { r.writeHead(500, more).end(); }
  }).listen(port, "127.0.0.1", () => console.log(`http://localhost:${port}`)); }
serve(8781, () => heads); serve(8782, () => ({})); serve(8783, (p) => (p === "/ek_fast_mt.mjs" ? {} : heads));
