// about.mjs - which version this is: the commit, whether app/, bindings/cad/ or include/ was changed after it, and the form of the bytes of a thing (bindings/cad/geonel_app_pack.hpp without its remarks and blanks).
// Bytes are read back only by a module of the same form; what is older is made again from its steps (tools/app/reports.mjs)
import { execFileSync } from "node:child_process";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
const root = fileURLToPath(new URL("..", import.meta.url)), git = (...a) => { try { return execFileSync("git", a, { cwd: root, encoding: "utf8", stdio: ["ignore", "pipe", "ignore"] }).trim(); } catch { return null; } };
export const packForm = () => createHash("sha256").update(readFileSync(`${root}/bindings/cad/geonel_app_pack.hpp`, "utf8").replace(/\/\/[^\n]*/g, "").replace(/\s+/g, "")).digest("hex").slice(0, 12);
export const about = () => { const commit = git("rev-parse", "--short=12", "HEAD"); return { commit: commit ?? "unknown", changed: commit ? git("status", "--porcelain", "--", "app", "bindings/cad", "include") !== "" : null, pack: packForm() }; };
