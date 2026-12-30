// node tools/app/reports_test.mjs [build/wasm/geonel_app.js] - the tools of the reports themselves (tools/app/reports.mjs, tools/app/report_form.mjs): what may go into the repository, what is judged, and a report from its folder to a test. In a folder of its own, with nothing of this computer.
import { spawnSync } from "node:child_process";
import { mkdtempSync, readFileSync, readdirSync, rmSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join, resolve, dirname } from "node:path";
import { fileURLToPath } from "node:url";
import { form, inGit } from "./report_form.mjs";
import { formula, held, sane, signOf, wrong } from "./reports.mjs";
import { packForm } from "../../app/about.mjs";

const root = resolve(dirname(fileURLToPath(import.meta.url)), "..", ".."), glue = resolve(process.argv[2] ?? join(root, "build/wasm/geonel_app.js")); let n = 0, bad = 0;
const ok = (c, what) => { ++n; if (!c) { ++bad; console.log("FAILED", what); } }, no = (f, what) => { let t = null; try { f(); } catch (e) { t = e; } ok(t, `${what} is refused`); };

// ---- values that are worked out
for (const [t, v] of [["20*20*16 - pi*6^2*16", 6400 - Math.PI * 576], ["-2^2", -4], ["2^-1", 0.5], ["2^3^2", 512], ["(1+2)*3/4", 2.25], ["sqrt(2)*1e3", Math.SQRT2 * 1000], ["8 - 3 - 2", 3]]) ok(Math.abs(formula(t) - v) < 1e-9, `${t}: ${formula(t)}`);
for (const t of ["", "1+", "(1", "process", "constructor(1)", "1;2", "1/0", "sqrt 2"]) no(() => formula(t), `"${t}"`);

// ---- a report, as the page writes it: a box, and a rounding of its edge
const box = { calls: [{ op: 1, args: [1, -10, -10, 0, 0, 0, 1, 1, 0, 0, 20, 20, 16] }], out: 10000, plane: null, ids: [10000] }, app = { commit: "0123456789ab", changed: false, pack: packForm() };
const report = (more = {}) => ({ format: 1, what: "refused", at: "2026-12-26T00:00:00.000Z", app, command: "FilletEdge", label: "丸め", values: { r: 21 }, question: { calls: [{ op: 8, args: [10000, 1, 9, 21] }], out: 20000, plane: null }, answer: { ok: false, kind: "radius", why: "the ball is too wide: it does not touch a face within the solid", ms: 1, wall: 2 }, origin: "app", steps: [box], shapes: [{ id: 10000, kind: "solid", faces: 6 }], ...more });
ok(held(form(report())) === null, "what was made here may go in"); { const x = form(report({ origin: "file", steps: [{ calls: [{ file: true, args: [] }], out: 10000, plane: null, ids: [10000] }] })); ok(held(x) && x.steps[0].calls[0].file && !("op" in x.steps[0].calls[0]), "a file that was opened is no numbered question"); no(() => form(report({ steps: [{ ...box, calls: [{ args: [] }] }] })), "a question without a number that is no file"); }
ok(form({ ...report(), path: "C:/secret" }).path === undefined, "what is not known is left out");
for (const [more, what] of [[{ origin: "file" }, "from a file"], [{ origin: "unknown" }, "from nobody knows where"], [{ question: null }, "no question"], [{ steps: [] }, "no steps, whatever it says of itself"], [{ steps: [{ ...box, calls: [{ ...box.calls[0], file: true }] }] }, "a step that read a file"], [{ steps: [{ ...box, calls: [{ op: 153, args: [1] }] }] }, "heights of a picture"], [{ shapes: [{ id: 10000 }, { id: 70000 }] }, "a thing that no step made"]]) ok(held(form(report(more))), `held back: ${what}`);
for (const [more, what] of [[{ format: 2 }, "another format"], [{ what: "x" }, "another kind"], [{ origin: "mine" }, "another origin"], [{ steps: [{ ...box, out: -1 }] }, "a number below nothing"], [{ question: { calls: [{ op: 8, args: ["x"] }], out: 1 } }, "a word for a number"], [{ shapes: [{ id: 10000, bytes: "<script>" }] }, "bytes that are none"]]) no(() => form(report(more)), what);

// ---- a test holds numbers, and says how what is right is known
const test = { format: 1, state: "open", what: "refused", command: "FilletEdge", label: "丸め", steps: [{ op: 1, args: box.calls[0].args }, { op: 8, args: [10000, 1, 9, 2] }] }; ok(sane(test), "a test");
for (const [more, what] of [[{ note: "x" }, "a word of the user"], [{ picture: "x" }, "a picture"], [{ steps: [{ op: 153, args: [] }] }, "heights of a picture"], [{ steps: [{ op: 1, args: ["C:/x"] }] }, "a word in a step"], [{ steps: [{ op: 1, args: [], bytes: "AAAA" }] }, "bytes in a step"], [{ state: "fixed" }, "mended without a value"], [{ state: "fixed", expect: { volume: 1 } }, "a value from nowhere"], [{ state: "fixed", expect: { how: "x", faces: 6 } }, "faces alone"]]) no(() => sane({ ...test, ...more }), what);
const solid = (v, more = {}) => ({ ok: true, made: [{ kind: "solid", faces: 6, volume: v, held: v, sound: true, ...more }] }); ok(wrong({ volume: "2*3" }, solid(6)) === null, "right"); ok(wrong({ volume: "2*3" }, solid(6.1)), "another volume"); ok(wrong({ volume: 6 }, solid(6, { sound: false })), "unsound"); ok(wrong({ volume: 6 }, solid(6, { held: 5 })), "triangles that hold something else"); ok(wrong({ volume: 6 }, { ok: false, kind: "radius", why: "" }), "refused"); ok(wrong({ refused: "radius" }, solid(6)), "made, though it has to be refused"); ok(wrong({ refused: "radius" }, { ok: false, kind: "input", why: "" }), "refused for another reason");
ok(signOf(test, { ok: false, kind: "radius", why: "at 3.5" }, 1) === signOf(test, { ok: false, kind: "radius", why: "at 4" }, 1) && signOf(test, { ok: false, kind: "radius", why: "" }, 1) !== signOf({ ...test, steps: [...test.steps, test.steps[1]] }, { ok: false, kind: "radius", why: "" }, 1), "the same cause, and another");

// ---- from the folder to a test, mended
const dir = mkdtempSync(join(tmpdir(), "geonel-reports-test-")); try {
  if (inGit(dir)) throw new Error(`${dir} is in a repository`); const from = join(dir, "from"), to = join(dir, "cases"), run = (...a) => { const r = spawnSync(process.execPath, [join(root, "tools/app/reports.mjs"), ...a, "--from", from, "--cases", to, "--module", glue], { encoding: "utf8", cwd: root }); return { code: r.status, text: r.stdout + r.stderr }; }, there = () => { try { return readdirSync(to); } catch { return []; } };
  // (a second box that has nothing to do with it, and a move: both have to go)
  const more = [box, { calls: [{ op: 1, args: [1, 50, 50, 0, 0, 0, 1, 1, 0, 0, 5, 5, 5] }], out: 20000, plane: null, ids: [20000] }], l = [report({ steps: more }), report({ steps: more, at: "2026-12-26T00:00:01.000Z" }), report({ origin: "file", at: "2026-12-26T00:00:02.000Z" })]; const given = join(dir, "saved.json"); writeFileSync(given, JSON.stringify({ format: 1, reports: l })); let r = run("add", given); ok(r.code === 0 && readdirSync(from).length === 3, `taken over: ${r.text}`);
  r = run("replay", "all"); ok(r.code === 0 && r.text.split("ページの答えと同じ").length === 4, `asked again: ${r.text}`); r = run("stack"); ok(there().length === 1 && /止めた 1 件/.test(r.text) && /手順 3 → 2/.test(r.text), `stacked: ${r.text}`); const f = there()[0], text = readFileSync(join(to, f), "utf8"); ok(!/bytes|note|picture|values/.test(text) && JSON.parse(text).steps.length === 2, `small: ${text}`);
  r = run("stack"); ok(there().length === 1 && /^1 件を見ました/m.test(r.text), `nothing twice: ${r.text}`); r = run("test"); ok(r.code === 0 && /1 not mended yet, 0 failed/.test(r.text), `not mended: ${r.text}`); r = run("fix", f.slice(0, -5), "--volume", "6400", "--how", "x"); ok(r.code !== 0 && JSON.parse(readFileSync(join(to, f), "utf8")).state === "open", `a value that does not hold is not taken: ${r.text}`); r = run("fix", f.slice(0, -5), "--refused", "radius", "--how", "wider than the faces"); ok(r.code === 0, `mended: ${r.text}`); r = run("test"); ok(r.code === 0 && /1 mended and holding/.test(r.text), `and holds: ${r.text}`);
  const c = JSON.parse(readFileSync(join(to, f), "utf8")); writeFileSync(join(to, f), JSON.stringify({ ...c, expect: { ...c.expect, refused: "input" } })); r = run("test"); ok(r.code === 1 && /1 failed/.test(r.text), `what is mended and no longer holds fails: ${r.text}`);
} finally { rmSync(dir, { recursive: true, force: true }); }
console.log(`reports_test: ${n} checks, ${bad} failed`); process.exit(bad ? 1 : 0);
