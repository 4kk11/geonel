// node bindings/js/build.mjs - the npm package, in build/npm, from a built build/wasm (cmake --preset wasm && cmake --build --preset wasm)
import { copyFile, mkdir, readFile, rm, writeFile } from "node:fs/promises";
import { homedir } from "node:os";
import { fileURLToPath } from "node:url";
import { list, types } from "./schema.mjs";

const root = (p) => fileURLToPath(new URL(`../../${p}`, import.meta.url)), out = root("build/npm");
await rm(out, { recursive: true, force: true });
await mkdir(`${out}/dist`, { recursive: true });
for (const [from, to] of [["bindings/js/package.json", "package.json"], ["bindings/js/README.md", "README.md"], ["LICENSE", "LICENSE"],
  ["bindings/js/index.mjs", "dist/index.mjs"], ["bindings/js/index.d.ts", "dist/index.d.ts"], ["bindings/js/geonel_api.mjs", "dist/geonel_api.mjs"], ["bindings/js/geonel_cad_api.mjs", "dist/geonel_cad_api.mjs"],
  ...["code.mjs", "code.d.ts", "reader.d.ts", "run.mjs", "studio.mjs", "geonel_code.mjs", "geonel_code_parse.mjs", "geonel_merge.mjs", "versions.mjs"].map((f) => [`bindings/js/${f}`, `dist/${f}`]),
  ...["geonel.mjs", "geonel.wasm", "geonel_mt.mjs", "geonel_mt.wasm"].map((f) => [`build/wasm/${f}`, `dist/${f}`])])
  await copyFile(root(from), `${out}/${to}`);

await writeFile(`${out}/dist/studio.html`, await (await import("../../studio/build.mjs")).page(out));

// the licenses of the parts of Emscripten that are linked in (the folder of tools/setup_emsdk.py)
const sdk = `${process.env.EMSDK || `${homedir()}/.gk-tools/emsdk-7.0.5`}/upstream/emscripten`;
let notices = "The WebAssembly files and their JavaScript contain parts of the following projects.\n";
for (const [name, file] of [["Emscripten", "LICENSE"], ["musl libc", "system/lib/libc/musl/COPYRIGHT"], ["libc++", "system/lib/libcxx/LICENSE.TXT"],
  ["libc++abi", "system/lib/libcxxabi/LICENSE.TXT"], ["libunwind", "system/lib/libunwind/LICENSE.TXT"], ["compiler-rt", "system/lib/compiler-rt/LICENSE.TXT"], ["mimalloc", "system/lib/mimalloc/LICENSE"]])
  notices += `\n${"=".repeat(78)}\n${name}\n${"=".repeat(78)}\n\n${await readFile(`${sdk}/${file}`, "utf8")}`;
await writeFile(`${out}/THIRD_PARTY_NOTICES`, notices);
// the types and the list of the commands, written from what the module says of them
const make = (await import(root("build/wasm/geonel.mjs"))).default, m = await make();
m._geonel_cad_schema();
const commands = JSON.parse(new TextDecoder().decode(m.HEAPU8.slice(m._geonel_cad_json() >>> 0, (m._geonel_cad_json() >>> 0) + m._geonel_cad_json_size())));
await writeFile(`${out}/dist/cad.d.ts`, types(commands));
await writeFile(`${out}/COMMANDS.md`, list(commands));
console.log(out, `(${commands.length} commands)`);
