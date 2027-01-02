// geonel studio [model.ts | folder] - the screen on a model in a file: what is changed on the screen is in the file, what is saved by an editor is on the screen.
// A small server for this computer only. Who may ask it: the page opened with the key that is made anew each time (so no other page of the browser), under the name of this computer (so no name that is turned to it later: DNS rebinding).
import { createServer } from "node:http"; import { randomBytes, timingSafeEqual } from "node:crypto"; import { execFile, spawn } from "node:child_process";
import { chmod, open as openFile, readFile, realpath, rename, rm, stat, writeFile } from "node:fs/promises"; import { existsSync, readdirSync, readFileSync, statSync, watchFile, unwatchFile } from "node:fs"; import { basename, dirname, extname, join, relative, resolve, sep } from "node:path";
import { readModel } from "./geonel_code.mjs";

export const STUDIO = `geonel studio [model.ts | folder]   shows a model and lets you change it, in the browser

  --port <n>         (4310, or the next one that is free)
  --no-open          only says the address
  --lang en|ja       of what is said here (the screen itself is in Japanese)

What is kept there (versions, other plans) is in <model>.versions.json beside it; with git, its commits are shown too.
The file and the screen go together: a change on the screen is written to the file, a file saved by an editor is shown.
A file that is not there is made. Only this computer can reach the page.
`;
const FIRST = 'import { box, cylinder, sphere, part, edge } from "geonel/code";\n', KIND = /\.(ts|mts|js|mjs)$/i, isModel = (f) => KIND.test(f) && !/\.d\.m?ts$/i.test(f);
class Refused extends Error { constructor(code, why) { super(why); this.code = code; } }
// as it stands in the file, to the letter. What is not UTF-8 would be written back as something else: it is not opened
const decode = (b) => { try { return new TextDecoder("utf-8", { fatal: true, ignoreBOM: true }).decode(b); } catch { throw new Refused(415, "encoding"); } };

export async function serve({ root, port = 4310, strict = false, dist = import.meta.dirname }) {
  root = await realpath(root); const key = randomBytes(24).toString("base64url"), page = await readFile(join(dist, "studio.html")), wasm = await readFile(join(dist, "geonel.wasm"));
  // a model is a file right in the folder, named without a way to it
  const place = (name) => { if (typeof name !== "string" || !name || name !== basename(name) || /[\\/\0:]/.test(name) || name.startsWith(".") || !isModel(name)) throw new Refused(400, "name"); return join(root, name); };
  // an editor empties the file and then fills it: what was touched just now is read again until it stays the same. (An empty one is waited for longer: that is what half a save looks like)
  const settled = async (f) => { let b = await readFile(f), same = 0; for (let i = 0; i < 40; ++i) { const ago = Date.now() - (await stat(f)).mtimeMs; if (ago < 0 || ago > 1000 || same >= (b.length ? 1 : 8)) break; await new Promise((ok) => setTimeout(ok, 30)); const c = await readFile(f); same = c.equals(b) ? same + 1 : 0; b = c; } return b; };
  const text = async (name) => { const f = place(name); let b; try { if (!(await stat(f)).isFile()) throw 0; b = await settled(f); } catch { throw new Refused(404, "missing"); } watch(f); return decode(b); };
  const models = () => readdirSync(root, { withFileTypes: true }).filter((e) => isModel(e.name) && !e.name.startsWith(".")).flatMap((e) => { try { const f = join(root, e.name), s = statSync(f); return s.isFile() && s.size < 4e6 && /["']geonel\/code["']/.test(readFileSync(f, "utf8")) ? [{ name: e.name, time: s.mtimeMs }] : []; } catch { return []; } }).sort((a, b) => a.name.localeCompare(b.name));
  // the files a text imports, and those they import: read here, for the page cannot
  const imports = (name, raw) => { const got = [], files = (from, path) => { const f = resolve(dirname(resolve(root, from)), path); let t = null; if (isModel(f)) { watch(f); try { t = decode(readFileSync(f)).replace(/^\ufeff/, ""); } catch { /* said where it is asked for */ } } const r = t === null ? null : { name: relative(root, f).split(sep).join("/"), text: t }; got.push([from, path, r]); return r; }; readModel(raw.replace(/^\ufeff/, "").replace(/\r\n?/g, "\n"), { file: name, files }); return got; };
  // who waits is told when a file that is shown has changed
  let count = 0; const watched = new Set(), waiting = new Set(), tell = () => { ++count; for (const f of waiting) f(); }, watch = (f) => { if (!watched.has(f)) { watched.add(f); watchFile(f, { interval: 200 }, tell); } };
  let line = Promise.resolve(); const alone = (f) => (line = line.then(f, f));  // (one is written after the other)
  // what was kept of a model: a file beside it, there from the first time something is kept
  const kept = (name) => join(root, name.replace(KIND, ".versions.json")), past = async (name) => { place(name); const f = kept(name); watch(f); try { return decode(await settled(f)); } catch (e) { if (e.code === "ENOENT") return null; throw e; } };
  const keep = ({ name, base, text: t }) => { if ((typeof base !== "string" && base !== null) || typeof t !== "string") throw new Refused(400, "text"); return alone(async () => { const now = await past(name); if (now !== base) return [409, { raw: now }]; const f = now === null ? kept(name) : await realpath(kept(name)), part = `${f}.${process.pid}.part`; try { await writeFile(part, t, { flag: "wx" }); await rename(part, f); } catch (e) { await rm(part, { force: true }); throw new Refused(500, e.code ?? "write"); } return [200, {}]; }); };
  // the commits of git that touched it, and the file as it was in one. Only read: git is never told to change anything
  const git = (...a) => new Promise((done) => execFile("git", ["-C", root, "--no-pager", ...a], { encoding: "buffer", maxBuffer: 1 << 26, timeout: 10000, windowsHide: true, env: { ...process.env, GIT_OPTIONAL_LOCKS: "0" } }, (e, out) => done(e ? null : out)));
  const commits = async (name) => { place(name); const l = await git("log", "-n", "50", "--format=%H%x09%ct%x09%s", "--", `./${name}`); return (l?.toString("utf8") ?? "").split("\n").filter(Boolean).map((x) => { const [id, time, ...t] = x.split("\t"); return { id, time: 1000 * time, name: t.join(" ") }; }); }, commit = async (name, id) => { place(name); if (!/^[0-9a-f]{40,64}$/.test(id)) throw new Refused(400, "revision"); const b = await git("show", "--no-textconv", `${id}:./${name}`); if (!b) throw new Refused(404, "missing"); return decode(b); };
  async function put({ name, base, text: t }) { if (typeof base !== "string" || typeof t !== "string") throw new Refused(400, "text"); return alone(async () => { const now = await text(name); if (now !== base) return [409, { raw: now }]; if (now === t) return [200, {}]; const f = await realpath(place(name)), part = `${f}.${process.pid}.part`; try { await writeFile(part, t, { flag: "wx" }); await chmod(part, (await stat(f)).mode & 0o777); await rename(part, f); } catch (e) { await rm(part, { force: true }); throw new Refused(500, e.code ?? "write"); } return [200, {}]; }); }
  const make = async () => { for (let i = 1; ; ++i) { const name = `model${i}.ts`; try { const h = await openFile(join(root, name), "wx"); await h.writeFile(FIRST); await h.close(); return { name }; } catch (e) { if (e.code !== "EEXIST") throw new Refused(500, e.code ?? "write"); } } };
  const body = (q) => new Promise((done, fail) => { const l = []; let n = 0; q.on("data", (b) => { n += b.length; if (n > 2e7) { fail(new Refused(413, "long")); q.destroy(); } else l.push(b); }); q.on("end", () => { try { done(JSON.parse(Buffer.concat(l).toString("utf8"))); } catch { fail(new Refused(400, "text")); } }); q.on("error", fail); });
  const mine = (k) => typeof k === "string" && Buffer.byteLength(k) === key.length && timingSafeEqual(Buffer.from(k), Buffer.from(key));
  const head = { "x-content-type-options": "nosniff", "referrer-policy": "no-referrer", "cache-control": "no-store", "cross-origin-resource-policy": "same-origin", "content-security-policy": "default-src 'none'; script-src 'unsafe-inline' 'wasm-unsafe-eval'; worker-src blob:; style-src 'unsafe-inline'; connect-src 'self'; img-src data: blob:; base-uri 'none'; form-action 'none'; frame-ancestors 'none'" };
  const server = createServer(async (q, r) => { const send = (code, type, data) => { r.writeHead(code, { ...head, "content-type": type }); r.end(data); }, json = (code, x) => send(code, "application/json", JSON.stringify(x));
    try { const at = server.address().port, url = new URL(q.url, "http://x"), way = `${q.method} ${url.pathname}`; if (q.headers.host !== `127.0.0.1:${at}` && q.headers.host !== `localhost:${at}`) return send(403, "text/plain", "not this host");
      if (way === "GET /") return send(200, "text/html; charset=utf-8", page); if (way === "GET /geonel.wasm") return send(200, "application/wasm", wasm);
      if (!mine(q.headers["x-geonel-key"])) return json(403, { why: "key" });
      if (way === "GET /models") return json(200, { root, models: models() });
      if (way === "GET /model") { const n = count, name = url.searchParams.get("name"), raw = await text(name); return json(200, { n, raw, imports: imports(name, raw) }); }
      if (way === "GET /history") return json(200, { raw: await past(url.searchParams.get("name")) }); if (way === "PUT /history") return json(...(await keep(await body(q)))); if (way === "GET /git") { const name = url.searchParams.get("name"), at = url.searchParams.get("at"); return json(200, at === null ? { commits: await commits(name) } : { raw: await commit(name, at) }); }
      if (way === "POST /imports") { const b = await body(q); place(b.name); return json(200, { imports: imports(b.name, String(b.text)) }); }
      if (way === "PUT /model") return json(...(await put(await body(q)))); if (way === "POST /model") return json(200, await make());
      if (way === "GET /next") { const since = +url.searchParams.get("n"); if (count !== since) return json(200, { n: count }); let t; const go = () => { clearTimeout(t); waiting.delete(go); json(200, { n: count }); }; t = setTimeout(go, 20000); waiting.add(go); r.on("close", () => { clearTimeout(t); waiting.delete(go); }); return; }
      return json(404, { why: "there is nothing here" });
    } catch (e) { if (!r.headersSent) json(e instanceof Refused ? e.code : 500, { why: e.message }); else r.destroy(); } });
  for (let p = port; ; ++p) { try { await new Promise((ok, no) => { server.once("error", no); server.listen(p, "127.0.0.1", () => { server.off("error", no); ok(); }); }); break; } catch (e) { if (e.code !== "EADDRINUSE" || strict || p > port + 50) throw e; } }
  const base = `http://127.0.0.1:${server.address().port}/`;
  return { key, base, models, address: (name) => `${base}#k=${key}&m=${encodeURIComponent(name)}`, close: () => { for (const f of watched) unwatchFile(f, tell); server.closeAllConnections(); return new Promise((ok) => server.close(ok)); } }; }

export async function studio(args, lang) {
  const o = { open: true, lang }; let name = null; const ja = () => o.lang === "ja", usage = (why) => { console.error(`geonel: ${why}\n\n${STUDIO}`); process.exit(4); };
  while (args.length) { const a = args.shift(); if (a === "--port") { o.port = +args.shift(); if (!Number.isInteger(o.port) || o.port < 1 || o.port > 65535) usage("--port needs a number"); } else if (a === "--no-open") o.open = false; else if (a === "--lang") { o.lang = args.shift(); if (o.lang !== "en" && o.lang !== "ja") usage("--lang is en or ja"); } else if (a.startsWith("-")) usage(`${a} is not known`); else if (name) usage("one model or one folder"); else name = a; }
  const at = resolve(name ?? "."), folder = existsSync(at) && statSync(at).isDirectory(); if (!folder && !isModel(at)) usage(`${name}: a .ts file or a folder is expected`); const root = folder ? at : dirname(at); if (!existsSync(root)) usage(`${root} is not there`);
  if (!folder && !existsSync(at)) { await writeFile(at, FIRST, { flag: "wx" }); console.log(ja() ? `新しく作りました: ${name}` : `made ${name}`); }
  const s = await serve({ root, ...(o.port ? { port: o.port, strict: true } : {}) }).catch((e) => { console.error(`geonel: ${e.code === "EADDRINUSE" ? (ja() ? `ポート ${o.port} は使われています` : `port ${o.port} is in use`) : e.message}`); process.exit(5); });
  const first = folder ? s.models().sort((a, b) => b.time - a.time)[0]?.name : basename(at); if (!first) { await s.close(); usage(ja() ? "このフォルダにモデルがありません。geonel studio 名前.ts で作れます" : "no model in this folder: geonel studio name.ts makes one"); }
  const url = s.address(first); console.log(ja() ? `${first} を開いています: ${url}\n止めるには Ctrl+C` : `${first} is open: ${url}\nCtrl+C stops it`);
  if (o.open) { const [c, a] = process.platform === "darwin" ? ["open", [url]] : process.platform === "win32" ? ["rundll32", ["url.dll,FileProtocolHandler", url]] : ["xdg-open", [url]]; const p = spawn(c, a, { stdio: "ignore", detached: true }); p.on("error", () => {}); p.unref(); }
  const end = () => s.close().then(() => process.exit(0)); process.on("SIGINT", end); process.on("SIGTERM", end); return s; }
