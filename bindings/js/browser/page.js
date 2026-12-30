// what the worker says, and the entrance on the thread of the page itself, which may not wait: it has to take the module without threads
import { loadGeonel } from "./geonel_api.mjs";
const out = document.getElementById("out"), say = (s) => { out.textContent += `${s}\n`; };
let n = 0; setInterval(() => { document.getElementById("tick").textContent = String(++n); }, 100);
say(`page: crossOriginIsolated ${crossOriginIsolated}, SharedArrayBuffer ${typeof SharedArrayBuffer}, cores ${navigator.hardwareConcurrency}`);
const w = new Worker("worker.js", { type: "module" });
w.onmessage = async ({ data }) => { if (data !== null) { say(data); return; }
  const geonel = await loadGeonel(new URL("geonel.mjs", location.href)); say(`thread of the page: threads: ${geonel.threads} (${geonel.why})`); say("END"); };
w.onerror = (e) => { say(`the worker stopped: ${e.message}`); say("END"); };
