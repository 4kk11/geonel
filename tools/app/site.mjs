// node tools/app/site.mjs <build/wasm/geonel-app.html> <out folder> - the public page as GitHub Pages takes it
// (.github/workflows/pages.yml): the app as index.html, and the notices of what is linked into its WebAssembly.
import { copyFile, mkdir, readFile, writeFile } from "node:fs/promises";
import { homedir } from "node:os";

const [page, out] = process.argv.slice(2);
if (!out) { console.log("usage: node tools/app/site.mjs <page.html> <out folder>"); process.exit(2); }
const sdk = `${process.env.EMSDK || `${homedir()}/.gk-tools/emsdk-7.0.5`}/upstream/emscripten`;
let notices = "This page contains compiled parts of the following. Their notices:\n";
for (const file of ["LICENSE", "system/lib/libc/musl/COPYRIGHT", "system/lib/libcxx/LICENSE.TXT", "system/lib/libcxxabi/LICENSE.TXT", "system/lib/libunwind/LICENSE.TXT", "system/lib/compiler-rt/LICENSE.TXT"])
  notices += `\n==== Emscripten 7.0.5: ${file}\n\n${await readFile(`${sdk}/${file}`, "utf8")}`;
await mkdir(out, { recursive: true });
await copyFile(page, `${out}/index.html`);
await writeFile(`${out}/THIRD-PARTY.txt`, notices);
await writeFile(`${out}/.nojekyll`, "");
