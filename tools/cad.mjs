// cad.mjs - the CAD of app/, opened from this computer, and what goes wrong in it written down (docs/USAGE.md):   node tools/cad.mjs
//   [--port 8790] [--page build/wasm/geonel-app.html] [--to folder] [--build: make the page anew first] [--no-open: do not open the browser]
// It gives the page, takes in reports (app/report.js), and writes each into a folder beside the repository, one file each. It speaks to this computer alone (127.0.0.1) and asks nothing of any other.
// A report is taken only from the page it gave: Host and Origin have to be its own, and the key has to be the one of this start. The name of a file is made here. How large, how many: LIMITS.
import { createServer } from "node:http";
import { randomBytes, timingSafeEqual } from "node:crypto";
import { spawn, spawnSync, execFileSync } from "node:child_process";
import { existsSync, mkdirSync, readdirSync, readFileSync, realpathSync, renameSync, statSync, unlinkSync, writeFileSync } from "node:fs";
import { join, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { folder, form, inGit } from "./app/report_form.mjs";

const LIMITS = { body: 96 * 2 ** 20, picture: 8 * 2 ** 20, files: 2000, all: 4 * 2 ** 30, minute: 60, atOnce: 2, seconds: 60 };
const arg = (k, d) => { const i = process.argv.indexOf(`--${k}`); return i < 0 ? d : process.argv[i + 1]; }, has = (k) => process.argv.includes(`--${k}`), root = fileURLToPath(new URL("..", import.meta.url)), page = resolve(arg("page", join(root, "build", "wasm", "geonel-app.html")));
const fail = (why) => { console.error(why); process.exit(1); };

// ---- the page
if (has("build") || !existsSync(page)) { if (arg("page")) fail(`${page} がありません`); console.log("アプリを作ります（初めては数分かかります）"); for (const a of [["--preset", "wasm"], ["--build", "--preset", "wasm", "--target", "app"]]) if (spawnSync("cmake", a, { cwd: root, stdio: "inherit" }).status !== 0) fail("アプリを作れませんでした。docs/USAGE.md の 1.1（Emscripten と CMake）を見てください"); }
const HOLE = "HOME = /*HOME*/null;", read = () => { const t = readFileSync(page, "utf8"); if (t.split(HOLE).length !== 2) fail(`${page} は古い版です。node tools/cad.mjs --build で作り直してください`); return t; };
{ const about = JSON.parse(/ABOUT = (\{[^{}]*\})/.exec(read())?.[1] ?? "{}"); let head = null; try { head = execFileSync("git", ["rev-parse", "--short=12", "HEAD"], { cwd: root, encoding: "utf8", stdio: ["ignore", "pipe", "ignore"] }).trim(); } catch { /* no git here */ } if (head && about.commit !== head) console.log(`このアプリは ${about.commit} の版で、いまのソースは ${head} です。新しくするには --build を付けます`); }

// ---- where the reports go
const wanted = resolve(arg("to", folder())); if (inGit(wanted)) fail(`${wanted} は git のリポジトリの中です。会社の形が入らないように、外のフォルダにしてください`);
mkdirSync(wanted, { recursive: true, mode: 0o700 }); const to = realpathSync(wanted); if (inGit(to)) fail(`${to} は git のリポジトリの中です`);
const there = () => readdirSync(to).reduce((s, f) => { try { const n = statSync(join(to, f)).size; return { files: s.files + f.endsWith(".json"), all: s.all + n }; } catch { return s; } }, { files: 0, all: 0 });
const put = (name, data) => { const p = join(to, name), part = `${p}.part`; try { writeFileSync(part, data, { flag: "wx", mode: 0o600 }); renameSync(part, p); } catch (e) { try { unlinkSync(part); } catch { /* it was not begun */ } throw e; } };
function take(text) {
  let x; try { x = form(JSON.parse(text)); } catch (e) { return [400, e.bad ? e.message : "no JSON"]; } const had = there(); if (had.files >= LIMITS.files || had.all + text.length > LIMITS.all) { console.log(`記録がいっぱいです（${to}）。要らないものを消してください`); return [507, "full"]; }
  const name = `${new Date().toISOString().slice(0, 19).replace(/\D/g, "")}-${randomBytes(4).toString("hex")}`, { picture, ...rest } = x; if (picture) { const b = Buffer.from(picture, "base64"); if (b.length > LIMITS.picture || b.subarray(0, 8).toString("hex") !== "89504e470d0a1a0a") return [400, "picture: no PNG, or too large"]; put(`${name}.png`, b); rest.picture = `${name}.png`; }
  put(`${name}.json`, JSON.stringify(rest)); const say = { refused: "解けない", slow: "遅い", stopped: "落ちた", halted: "途中で止めた", odd: "おかしい" }; console.log(`記録 ${name}: ${say[x.what]}　${x.label ?? ""}${x.answer?.wall != null ? `　${(x.answer.wall / 1000).toFixed(1)} 秒` : ""}${x.answer?.kind ? `　${x.answer.kind}` : ""}${x.origin === "app" ? "" : "　（ファイルから来た形。リポジトリには入れません）"}`); return [204, ""]; }

// ---- the server
const key = randomBytes(32).toString("base64url"), same = (a) => { const x = Buffer.from(String(a ?? "")), y = Buffer.from(key); return x.length === y.length && timingSafeEqual(x, y); }; let port = +arg("port", 8790), busy = 0, lately = []; if (!Number.isInteger(port) || port < 1024 || port > 65000) fail("--port は 1024 から 65000 まで");
const heads = { "Cache-Control": "no-store", "X-Content-Type-Options": "nosniff", "Referrer-Policy": "no-referrer", "Cross-Origin-Resource-Policy": "same-origin", "Cross-Origin-Opener-Policy": "same-origin", "X-Frame-Options": "DENY" };
const server = createServer({ requestTimeout: LIMITS.seconds * 1000, headersTimeout: 10000, maxHeaderSize: 8192 }, (q, r) => {
  const end = (code, body = "", more = {}) => { if (!r.headersSent) r.writeHead(code, { ...heads, "Content-Type": "text/plain; charset=utf-8", ...more }).end(body); }, own = [`127.0.0.1:${port}`, `localhost:${port}`]; if (!own.includes(q.headers.host)) return end(421, "not this host");
  if (q.method === "GET" && q.url === "/") { const site = q.headers["sec-fetch-site"]; if (site && site !== "none" && site !== "same-origin") return end(403, "open it by its address"); const nonce = randomBytes(16).toString("base64"); let t; try { t = readFileSync(page, "utf8"); } catch { return end(500, "the page is missing"); }
    // (the page is made anew while this runs, perhaps: it is read each time, and only the first two script tags, which are its own, may run)
    const [a, b] = t.split(HOLE); if (b == null) return end(500, "the page is of an older version"); const body = `${a.replace(/<script>(?=const WORKER)/, () => `<script nonce="${nonce}">`)}HOME = ${JSON.stringify({ key })};${b.replace(/<script type="module">/, () => `<script type="module" nonce="${nonce}">`)}`;
    return end(200, body, { "Content-Type": "text/html; charset=utf-8", "Content-Security-Policy": `default-src 'none'; script-src 'nonce-${nonce}' 'wasm-unsafe-eval'; worker-src blob:; style-src 'unsafe-inline'; img-src blob: data:; connect-src 'self'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'` }); }
  if (q.url !== "/report") return end(404, "nothing here"); if (q.method !== "POST") return end(405, "", { Allow: "POST" });
  if (q.headers.origin !== `http://${q.headers.host}` || !same(q.headers["x-geonel-key"])) return end(403, "not from this page"); if (!/^application\/json\b/.test(q.headers["content-type"] ?? "")) return end(415, "JSON only"); if (+(q.headers["content-length"] ?? 0) > LIMITS.body) return end(413, "too large", { Connection: "close" });
  const t = Date.now(); lately = lately.filter((x) => t - x < 60000); if (busy >= LIMITS.atOnce || lately.length >= LIMITS.minute) return end(429, "too many"); lately.push(t); ++busy; let n = 0, l = [], over = false; q.on("close", () => { --busy; l = null; });
  q.on("data", (b) => { if (over) return; if ((n += b.length) > LIMITS.body) { over = true; l = []; end(413, "too large", { Connection: "close" }); return q.destroy(); } l.push(b); });
  q.on("end", () => { if (over) return; try { end(...take(Buffer.concat(l).toString("utf8"))); } catch (e) { console.error(`記録を書けませんでした: ${e.code ?? "error"}`); end(500, "not written"); } }); });
server.on("error", (e) => { if (e.code === "EADDRINUSE" && !arg("port") && port < 8799) { ++port; server.listen(port, "127.0.0.1"); } else fail(e.code === "EADDRINUSE" ? `ポート ${port} は使われています。--port で別の番号にしてください` : `始められません: ${e.code}`); });
server.listen(port, "127.0.0.1", () => { const url = `http://127.0.0.1:${port}/`; console.log(`CAD: ${url}\n記録: ${to}\n終わるには Ctrl+C`); if (has("no-open")) return; const [c, ...a] = process.platform === "win32" ? ["rundll32", "url.dll,FileProtocolHandler", url] : process.platform === "darwin" ? ["open", url] : ["xdg-open", url]; const p = spawn(c, a, { stdio: "ignore", detached: true }); p.on("error", () => console.log("ブラウザを開けませんでした。上の番地を開いてください")); p.unref(); });
