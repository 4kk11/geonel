// geonel: the fast engine as WebAssembly. index.d.ts says what there is.
// (the two imports are written out so that a bundler finds the modules and their .wasm)
import { loadEkFast } from "./ek_fast_api.mjs";

export function load(options = {}) {
  return loadEkFast(() => import("./ek_fast.mjs"), { threadsUrl: () => import("./ek_fast_mt.mjs"), ...options });
}
