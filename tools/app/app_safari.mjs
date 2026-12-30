// app_safari.mjs - the app and the module with threads in the WebKit of a Mac, the engine of Safari. Everything by one command, and nothing of it is left running:
//   node tools/app/app_safari.mjs [--build build/wasm] [--shots folder] [--only threads|app|samples] [--safari]
// As it is: a WKWebView outside the screen (tools/app/safari/webkit_host.swift), which never comes to the front: one can go on working at the Mac.
// --safari: Safari itself, by safaridriver. IT TAKES THE MAC（実行中は窓が前に出て、PC を操作できなくなる）: Safari stays in front and has the keyboard until the end (app/try.mjs took 14 minutes in the WKWebView), and it must not be open before. Only when nobody works there. "Allow remote automation" has to be on in the settings of Safari.
// threads: the page of bindings/js/browser/ from its three servers. app: app/try.mjs as it is (every command by mouse and keys, the samples, files), over tools/app/safari/page.mjs. samples: the five samples, their volumes and the time.
import { spawn, spawnSync } from "node:child_process";
import { existsSync, mkdirSync, statSync } from "node:fs";
import { join, resolve } from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";
const root = fileURLToPath(new URL("../..", import.meta.url)), arg = (k, d) => { const i = process.argv.indexOf(`--${k}`); return i < 0 ? d : process.argv[i + 1]; }, build = resolve(arg("build", join(root, "build/wasm"))), only = arg("only"), shots = arg("shots") && resolve(arg("shots"));
if (process.platform !== "darwin") { console.error("macOS only"); process.exit(4); } if (process.argv.includes("--safari")) { process.env.SAFARI = "driver"; if (spawnSync("/usr/bin/pgrep", ["-x", "Safari"]).status === 0) { console.error("Safari is open: close it first, or leave --safari out"); process.exit(4); } } else process.env.SAFARI = "webkit";
const host = join(root, "build/webkit_host"), from = join(root, "tools/app/safari/webkit_host.swift"); if (process.env.SAFARI === "webkit" && (!existsSync(host) || statSync(host).mtimeMs < statSync(from).mtimeMs)) { mkdirSync(join(root, "build"), { recursive: true }); if (spawnSync("swiftc", ["-O", from, "-o", host], { stdio: "inherit" }).status !== 0) process.exit(4); }
const { chromium, about } = await import("./safari/page.mjs"); let n = 0, bad = 0; const ok = (c, what) => { ++n; if (!c) { ++bad; console.log("FAILED", what); } }, picture = async (p, name) => { if (shots) { mkdirSync(shots, { recursive: true }); await p.waitForTimeout(800); await p.screenshot({ path: join(shots, `${name}.png`) }); } };
const open = async () => { const b = await chromium.launch(), p = await b.newPage(); p.on("pageerror", (e) => ok(false, `an error on the page: ${e.stack}`)); return [b, p]; };

if (!only || only === "threads") {
  const s = spawn(process.execPath, [join(root, "bindings/js/browser/serve.mjs"), build], { stdio: ["ignore", "pipe", "inherit"] }); process.on("exit", () => s.kill()); let said = ""; await new Promise((yes, no) => { s.stdout.on("data", (d) => { said += d; if (said.includes("8783")) yes(); }); s.on("exit", () => no(new Error("the server ended (is one of the ports 8781 to 8783 taken?)"))); });
  for (const [port, what, many] of [[8781, "with the two headers", true], [8782, "without them", false], [8783, "without them on ek_fast_mt.mjs alone", false]]) { const [b, p] = await open(); await p.goto(`http://localhost:${port}/`); await p.waitForFunction(() => /^END$/m.test(document.getElementById("out").textContent), null, { timeout: 120000 }); const t = await p.textContent("#out"); console.log(`== ${port}, ${what}\n${t.trim()}`);
    const k = Number(/worker: threads: (\d+)/.exec(t)?.[1]); ok(many ? k > 1 : k === 1, `${port}: threads: ${k}`); ok(/^3 compared, 0 different$/m.test(t), `${port}: the answers are those of one thread`); ok(/thread of the page: threads: 1/.test(t), `${port}: one thread on the page itself`); await picture(p, `threads ${port}`); await b.close(); }
  s.kill(); }

if (!only || only === "samples") {
  const [b, p] = await open(); await p.goto(pathToFileURL(join(build, "geonel-app.html")).href); await p.waitForSelector("body[data-ready]"); await picture(p, "begin");
  for (const k of ["case", "vase", "rail", "shade", "part"]) { await p.click("#open"); await p.click(`[data-sample="${k}"]`); const t = Date.now(); await p.waitForFunction(() => !document.body.inert, null, { timeout: 60000 }); const s = await p.evaluate(() => ({ v: geonel.state().volumes.filter((x) => x), note: document.querySelector("#note").textContent })); console.log(`sample ${k}: ${((Date.now() - t) / 1000).toFixed(1)} s, volumes ${s.v.join(" ")}`); ok(/できました/.test(s.note), `${k}: ${s.note}`); await picture(p, `sample ${k}`); }
  await b.close(); }
if (about.last) console.log(`in ${JSON.stringify(about.last)}: ${n} checks, ${bad} failed`);

if (!only || only === "app") { if (shots) mkdirSync(shots, { recursive: true }); const r = spawnSync(process.execPath, [join(root, "app/try.mjs"), join(build, "geonel-app.html"), ...(shots ? [shots] : [])], { stdio: "inherit", env: { ...process.env, SAFARI_SAY: "1", PLAYWRIGHT: join(root, "tools/app/safari/page.mjs") } }); if (r.status !== 0) ++bad; }
process.exit(bad ? 1 : 0);
