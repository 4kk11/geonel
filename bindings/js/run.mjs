#!/usr/bin/env node
// geonel run <model.ts> [-o out.step] - a model that is a text ("geonel/code") made into a file. The text is read, not run.
// Exit codes, as of the command line geonel: 0 made, 1 a step was refused, 2 the text cannot be read, 4 usage, 5 internal.
import { readFileSync, watchFile } from "node:fs"; import { rename, writeFile, rm } from "node:fs/promises"; import { basename, dirname, extname, relative, resolve } from "node:path";
import { load } from "./index.mjs"; import { workshop } from "./geonel_code.mjs"; import { studio, STUDIO } from "./studio.mjs"; import { diff, join, VERSIONS } from "./versions.mjs";

const USAGE = `geonel run <model.ts> [-o out.step] ...   makes a model written with geonel/code

  -o, --out <file>   .step, .stl or .obj; more than once if wanted. Without it: only tried
  --watch            again whenever the file, or one it imports, is saved
  --partial          writes what was made even if a step was refused
  --lock             writes down what came out (volume, area, faces) in <model>.lock.json
  --check            holds what comes out against it: 1 if something is another
  --json             one line of JSON for each time
  --lang en|ja       of what is said (default: by LANG)

The model is read, never run as a program. Nothing is written if a step cannot be done.
${STUDIO}
${VERSIONS}
The other commands (geonel cad, a.step b.step difference ...) are in the command line geonel: uvx geonel --help
`;
function usage(why) { console.error(`geonel: ${why}\n\n${USAGE}`); process.exit(4); }
const args = process.argv.slice(2); if (!args.length || args.includes("--help") || args.includes("-h")) { console.log(USAGE); process.exit(args.length ? 0 : 4); }
if (args[0] === "--version") { console.log(`geonel ${JSON.parse(readFileSync(new URL("../package.json", import.meta.url), "utf8")).version} (npm)`); process.exit(0); }
const VERSION = JSON.parse(readFileSync(new URL("../package.json", import.meta.url), "utf8")).version;
const lang = /^ja/i.test(process.env.LC_ALL || process.env.LC_MESSAGES || process.env.LANG || "") ? "ja" : "en", command = args.shift();
if (command === "studio") { await studio(args, lang); await new Promise(() => {}); } if (command === "diff" || command === "merge") { await { diff, merge: join }[command](args, lang); } else { if (command !== "run") usage("only run, studio, diff and merge are here");
const o = { out: [], lang }; let name = null;
while (args.length) { const a = args.shift(); if (a === "-o" || a === "--out") { const f = args.shift(); if (!f) usage(`${a} needs a file`); if (![".step", ".stp", ".stl", ".obj"].includes(extname(f).toLowerCase())) usage(`${f}: .step, .stl or .obj is expected`); o.out.push(f); } else if (a === "--lang") { o.lang = args.shift(); if (o.lang !== "en" && o.lang !== "ja") usage("--lang is en or ja"); } else if (["--watch", "--partial", "--json", "--lock", "--check"].includes(a)) o[a.slice(2)] = true; else if (a.startsWith("-")) usage(`${a} is not known`); else if (name) usage("one model at a time"); else name = a; }
if (!name) usage("a model is expected"); const main = resolve(name); for (const f of o.out) if (resolve(f) === main) usage("the model would be written over");

const shown = (f) => { const r = relative(process.cwd(), f); return r.startsWith("..") ? f : r; }, texts = new Map();
const open = (f) => { let t = null; try { t = readFileSync(f, "utf8").replace(/^\ufeff/, ""); } catch { /* said where it is asked for */ } texts.set(f, t); return t; };
const files = (from, path) => { const f = resolve(dirname(from), path), t = open(f); return t === null ? null : { name: f, text: t }; };
const places = (f, at) => { const t = texts.get(f) ?? "", before = t.slice(0, at?.[0] ?? 0).split(/\r\n|[\n\r\u2028\u2029]/); return { file: shown(f), line: before.length, column: before.at(-1).length + 1, text: t.split(/\r\n|[\n\r\u2028\u2029]/)[before.length - 1] ?? "" }; };
const trouble = (f, at, why, more) => ({ ...places(f, at), why, ...(more ? { more } : {}) });
// a file is there whole or not at all
const put = async (f, data) => { const t = `${f}.${process.pid}.part`; try { await writeFile(t, data); await rename(t, f); } catch (e) { await rm(t, { force: true }); throw e; } };

const g = await load({ threads: "auto" }), shop = workshop(g.cad, { lang: o.lang, files });
async function once() { const t0 = performance.now(); texts.clear(); const text = open(main); if (text === null) return { code: 2, errors: [{ file: shown(main), line: 0, column: 0, text: "", why: o.lang === "ja" ? "ファイルを読めません" : "the file cannot be read" }] };
  const r = await shop.solids(text, main); if (r.dead) return { code: 5, errors: [trouble(main, null, r.why)] }; if (r.syntax) return { code: 2, errors: [trouble(main, [r.syntax.at], r.syntax.why)] };
  const errors = r.model.rows.filter((x) => x.error).map(({ error: e, start }) => (e.inner ? trouble(e.inner.file, [e.inner.at?.start ?? 0], e.why) : trouble(main, [e.node?.start ?? start], e.why))), unread = errors.length > 0;
  for (const f of r.fails) errors.push(trouble(f.step.file || main, f.at ?? [f.step.node.start], f.why, f.more));
  const shapes = r.bodies.flatMap((b) => b.solids), answer = { code: unread ? 2 : errors.length ? 1 : 0, steps: r.steps, made: r.ran, solids: r.bodies.map((b) => ({ name: b.name, volume: b.shape.volume, faces: b.shape.faceCount, ...(b.solids.length > 1 ? { pieces: b.solids.length } : {}) })), errors, notes: r.notes.map((f) => trouble(f.step.file || main, [f.step.node.start], f.why)), wrote: [] };
  if (!shapes.length && !errors.length) { answer.code = 1; errors.push(trouble(main, null, o.lang === "ja" ? "立体がありません。part( ) で作ります" : "there is no solid: part( ) makes one")); }
  if (shapes.length && (!errors.length || o.partial)) for (const f of o.out) { try { const e = extname(f).toLowerCase(); await put(f, e === ".stl" ? g.cad.toStl(shapes) : e === ".obj" ? g.cad.toObj(shapes) : g.cad.toStep(shapes)); answer.wrote.push(f); } catch (e) { errors.push({ file: f, line: 0, column: 0, text: "", why: e.message }); answer.code ||= 1; } }
  if ((o.lock || o.check) && !errors.length) { const at = main.replace(/\.[^.]+$/, "") + ".lock.json", now = { geonel: VERSION, solids: r.bodies.map((b) => ({ name: b.name, volume: +b.shape.volume.toPrecision(12), area: +b.shape.area().toPrecision(12), faces: b.shape.faceCount })) }; if (o.check) { let was = null; try { was = JSON.parse(readFileSync(at, "utf8")); } catch { /* said below */ } const ja = o.lang === "ja", say = (en, j) => { answer.code = 1; errors.push({ file: shown(at), line: 0, column: 0, text: "", why: ja ? j : en }); }; if (!Array.isArray(was?.solids)) say("there is nothing to hold it against: --lock writes it", "比べる控えがありません。--lock で作れます"); else { const by = was.geonel === VERSION ? "" : ` (geonel ${was.geonel} -> ${VERSION})`; for (const n of new Set([...was.solids, ...now.solids].map((s) => s.name))) { const [a, b] = [was, now].map((x) => x.solids.find((s) => s.name === n)); if (!a || !b) { say(`${n} is ${a ? "gone" : "new"}${by}`, `${n} が${a ? "無くなりました" : "増えました"}${by}`); continue; } for (const [k, j, same] of [["volume", "体積", Math.abs(a.volume - b.volume) <= 1e-6 * Math.abs(a.volume)], ["area", "表面積", Math.abs(a.area - b.area) <= 1e-6 * Math.abs(a.area)], ["faces", "面の数", a.faces === b.faces]]) if (!same) say(`${n}: ${k} ${a[k]} -> ${b[k]}${by}`, `${n}: ${j} ${a[k]} -> ${b[k]}${by}`); } } } else { await put(at, JSON.stringify(now, null, 1) + "\n"); answer.wrote.push(at); } }
  return { ...answer, seconds: +((performance.now() - t0) / 1000).toFixed(3) }; }
function tell(r) { if (o.json) { const { code, ...rest } = r; console.log(JSON.stringify({ ok: !code, ...rest })); return; }
  for (const e of r.errors) console.error(`${e.file}${e.line ? `:${e.line}:${e.column}` : ""}: ${e.why}${e.more ? ` (${e.more})` : ""}${e.text ? `\n  ${e.text}\n  ${e.text.slice(0, e.column - 1).replace(/[^\t]/g, (c) => (c.codePointAt(0) > 0x2e7f ? "  " : " "))}^` : ""}`);
  for (const e of r.notes ?? []) console.error(`${e.file}:${e.line}:${e.column}: ${o.lang === "ja" ? "注意" : "note"}: ${e.why}`);
  for (const s of r.solids ?? []) console.log(`${s.name}: ${+s.volume.toFixed(3)} mm3, ${s.faces} faces${s.pieces ? `, ${s.pieces} pieces` : ""}`); if (r.steps !== undefined) console.log(`${r.steps} steps, ${r.made} made, ${r.seconds} s`); for (const f of r.wrote ?? []) console.log(`wrote ${f}`); }

let r; try { r = await once(); } catch (e) { console.error(`geonel: ${e?.stack ?? e}`); process.exit(5); } tell(r);
if (!o.watch) { g.close(); process.exitCode = r.code; setTimeout(() => process.exit(), 2000).unref(); }
else { let busy = false, again = false; const watched = new Set(), look = () => { for (const f of texts.keys()) if (!watched.has(f)) { watched.add(f); watchFile(f, { interval: 200 }, turn); } };
  async function turn() { if (busy) { again = true; return; } busy = true; do { again = false; if (!o.json) console.log(""); tell(await once()); look(); } while (again); busy = false; } look(); }
}
