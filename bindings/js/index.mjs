// geonel: the fast engine as WebAssembly. index.d.ts says what there is.
// (the two imports are written out so that a bundler finds the modules and their .wasm)
import { loadGeonel } from "./geonel_api.mjs";

export function load(options = {}) {
  return loadGeonel(() => import("./geonel.mjs"), { threadsUrl: () => import("./geonel_mt.mjs"), ...options });
}
