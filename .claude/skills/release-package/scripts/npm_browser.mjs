// cd <a folder where geonel and vite are installed> && node npm_browser.mjs <repository>
// Bundles a worker that uses the package with Vite, serves it with the two headers of cross-origin isolation, runs it in
// headless Chrome and prints what it got: with "auto" and with 1 thread. CHROME: the program, where it is not the one of macOS.
import { createServer } from "node:http";
import { copyFile, mkdir, readFile, writeFile } from "node:fs/promises";
import { spawn } from "node:child_process";
import { createRequire } from "node:module";
import { extname, join, resolve } from "node:path";
import { pathToFileURL } from "node:url";

const repo = process.argv[2]; if (!repo) { console.log("usage: node npm_browser.mjs <repository>"); process.exit(2); }
await mkdir("web", { recursive: true });
for (const n of ["box", "ball"]) await copyFile(join(resolve(repo), `samples/geonel/rhino8_${n}_mm.step`), `web/${n}.step`);
await writeFile("web/index.html", '<!doctype html><meta charset="utf-8"><script type="module" src="./main.js"></script>\n');
await writeFile("web/main.js", `const w = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
const post = (x) => fetch("/result", { method: "POST", body: JSON.stringify(x) });
w.onmessage = (e) => post(e.data); w.onerror = (e) => post({ error: e.message || "worker error" });
`);
await writeFile("web/worker.js", `import { load } from "geonel";
import box from "./box.step?raw";
import ball from "./ball.step?raw";
try {
  const out = [];
  for (const threads of ["auto", 1]) {
    const g = await load({ threads });
    const r = await g.boolean(box, ball, "difference"), f = await g.fillet(box, { radius: 1, all: true });
    out.push({ threads: g.threads, why: g.why, difference: [r.ok, r.volume, r.faces], fillet: [f.ok, f.volume, f.faces] }); g.close();
  }
  postMessage(out);
} catch (e) { postMessage({ error: String(e?.stack ?? e) }); }
`);
const vite = pathToFileURL(createRequire(resolve("package.json")).resolve("vite")).href;
await (await import(vite)).build({ configFile: false, logLevel: "warn", root: "web", build: { outDir: "../dist-web", emptyOutDir: true, target: "esnext" }, worker: { format: "es" } });

const types = { ".html": "text/html", ".js": "text/javascript", ".mjs": "text/javascript", ".wasm": "application/wasm" };
let chrome; const end = (code) => { chrome?.kill(); server.close(); setTimeout(() => process.exit(code), 200); };
const server = createServer(async (q, a) => {
  if (q.url === "/result") {
    let b = ""; for await (const c of q) b += c; console.log(b); a.end(); const r = JSON.parse(b);
    return end(Array.isArray(r) && r[0].threads > 1 && r[1].threads === 1 && r.every((x) => x.difference[0] && x.fillet[0]) ? 0 : 1);
  }
  const p = q.url.split("?")[0], h = { "Cross-Origin-Opener-Policy": "same-origin", "Cross-Origin-Embedder-Policy": "require-corp" };
  try { const d = await readFile(join("dist-web", p === "/" ? "index.html" : p)); a.writeHead(200, { ...h, "Content-Type": types[extname(p) || ".html"] ?? "application/octet-stream" }); a.end(d); } catch { a.writeHead(404, h); a.end(); }
});
server.listen(0, "127.0.0.1", () => {
  chrome = spawn(process.env.CHROME || "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome", ["--headless=new", `--user-data-dir=${resolve("chrome-profile")}`, "--no-first-run", `http://127.0.0.1:${server.address().port}/`], { stdio: "ignore" });
});
setTimeout(() => { console.log("TIMEOUT"); end(1); }, 60000);
