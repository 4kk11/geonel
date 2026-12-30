// node app/build.mjs <build/wasm/geonel_app.js> <out.html> - the module, its worker, the list of commands and the page as one file that opens by a double click.
import { readFile, writeFile } from "node:fs/promises";
import { about } from "./about.mjs";
const [glue, out] = process.argv.slice(2), here = (p) => readFile(new URL(p, import.meta.url), "utf8"), tree = JSON.parse(await here("../dashboard/tree/tree.json")), icons = await here("icons.js");
const drawn = new Function(`${icons}\nreturn Object.keys(ICON);`)(), names = tree.tools.map((t) => t.name), odd = [...names.filter((n) => !drawn.includes(n)), ...drawn.filter((n) => !names.includes(n))]; if (odd.length) throw new Error(`app/icons.js and dashboard/tree/tree.json do not agree: ${odd.join(", ")}`);
const safe = (v) => JSON.stringify(v).replace(/</g, "\\u003c").replace(/\u2028|\u2029/g, " "), done = Object.fromEntries(tree.parts.map((p) => [p.id, p.status === "done" ? null : p.name]));
const short = { categories: tree.categories.map((c) => [c.id, c.name]), tools: tree.tools.map((t) => ({ name: t.name, commands: t.commands, miss: t.needs.map((n) => done[n]).filter(Boolean) })), commands: Object.fromEntries(tree.commands.map((c) => [c.name, { what: c.what, cat: c.category, status: c.status, lack: c.lack ?? "", have: c.have ?? "", exact: c.entry === "exact" }])) };
const parts = { '/*WORKER*/""': safe(`${await readFile(glue, "utf8")}\n${await here("kernel.js")}`), "/*TREE*/null": safe(short), "/*ABOUT*/null": safe(about()), "/*MAIN*/": (await Promise.all(["en.js", "words.js", "commands.js", "icons.js", "view.js", "points.js", "report.js", "main.js"].map(here))).join("\n") };
let page = await here("page.html"); for (const [k, v] of Object.entries(parts)) { if (page.split(k).length !== 2) throw new Error(`${k} is expected once in page.html`); page = page.replace(k, () => v); }
await writeFile(out, page); console.log(`${out}: ${(page.length / 1e6).toFixed(1)} MB`);
