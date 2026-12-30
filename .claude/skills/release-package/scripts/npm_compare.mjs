// node npm_compare.mjs <package folder: build/npm or node_modules/geonel> <folder of STEP files> <geonel command built from the same sources>
// The same inputs through the package and through the command (fillet and chamfer, all edges, size 0.2): both solve with the same volume, or both refuse.
import { readFile, readdir, mkdtemp, rm } from "node:fs/promises";
import { execFileSync } from "node:child_process";
import { tmpdir } from "node:os";
import { join, resolve } from "node:path";
import { pathToFileURL } from "node:url";

const [pkg, dir, exe] = process.argv.slice(2).map((p) => resolve(p));
if (!exe) { console.log("usage: node npm_compare.mjs <package folder> <STEP folder> <geonel command>"); process.exit(2); }
const { load } = await import(pathToFileURL(join(pkg, "dist/index.mjs")).href);
const files = (await readdir(dir, { recursive: true })).filter((f) => /\.st(e)?p$/i.test(f)).sort().map((f) => join(dir, f));
const out = await mkdtemp(join(tmpdir(), "geonel-compare-")), g = await load();
let compared = 0, solved = 0, untold = 0; const differ = [];
for (const f of files.slice(0, 60)) {
  const a = await readFile(f); if (a.length > 2e6) continue;
  for (const [op, name, extra] of [["fillet", "radius", ["--no-fit"]], ["chamfer", "distance", []]]) {
    const r = await g[op](a, { [name]: 0.2, all: true });
    let c; try { c = execFileSync(exe, [op, join(out, "o.step"), f, `--${name}`, "0.2", "--all", "--json", "--force", ...extra], { encoding: "utf8", stdio: ["ignore", "pipe", "ignore"], timeout: 120000 }); } catch (e) { c = e.stdout; }
    let j; try { j = JSON.parse(c.trim().split("\n").pop()); } catch { ++untold; continue; }
    ++compared; const ok = j.status === "ok" || j.status === "solved"; if (r.ok) ++solved;
    if (r.ok !== ok || (ok && Math.abs(r.volume - j.result.volume) > 1e-7 * Math.abs(r.volume))) differ.push([f, op, r.ok, r.kind, r.why, j.status, j.why].join(" | ").slice(0, 200));
  }
}
g.close(); await rm(out, { recursive: true, force: true });
console.log(`files: ${files.length}, compared: ${compared}, solved: ${solved}, no answer from the command: ${untold}, differ: ${differ.length}`);
for (const d of differ.slice(0, 20)) console.log(d);
process.exit(compared && !differ.length ? 0 : 1);
