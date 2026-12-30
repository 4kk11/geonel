// adds to films.json what the films were recorded with: node tools/gallery/readme_film/env.mjs <films.json> (PLAYWRIGHT and CXX as record.sh sets them)
import fs from "fs"; import os from "os"; import { execFileSync } from "child_process"; import { createRequire } from "module";
const need = createRequire(import.meta.url), { chromium } = need(process.env.PLAYWRIGHT), first = (c, a) => execFileSync(c, a, { encoding: "utf8" }).split("\n")[0].trim();
const b = await chromium.launch({ channel: "chrome", headless: true }), chrome = b.version(); await b.close();
const f = process.argv[2], j = JSON.parse(fs.readFileSync(f));
j.env = { os: process.platform === "darwin" ? "macOS " + first("sw_vers", ["-productVersion"]) : `${os.type()} ${os.release()}`, arch: os.arch(), memoryGB: Math.round(os.totalmem() / 2 ** 30), threads: 8,
  compiler: first(process.env.CXX || "c++", ["--version"]), flags: "-std=c++17 -O3 -DNDEBUG", node: process.versions.node, chrome, playwright: need(process.env.PLAYWRIGHT + "/package.json").version, ffmpeg: first("ffmpeg", ["-version"]).split(" ")[2] };
fs.writeFileSync(f, JSON.stringify(j, null, 1) + "\n");
