import { loadGeonel } from "./geonel_api.mjs";
const url = new URL("geonel.mjs", location.href), get = async (p) => { const r = await fetch(p); if (!r.ok) throw new Error(`${p}: ${r.status}`); return new Uint8Array(await r.arrayBuffer()); };
const bare = ({ seconds, ...r }) => JSON.stringify(r), mid = (v) => [...v].sort((x, y) => x - y)[v.length >> 1];
try {
  let t0 = performance.now(); const geonel = await loadGeonel(url); postMessage(`worker: threads: ${geonel.threads}${geonel.why && ` (${geonel.why})`}, loaded in ${(performance.now() - t0).toFixed(0)} ms`);
  const one = await loadGeonel(url, { threads: 1 }), [box, ball] = await Promise.all([get("box_mm.step"), get("ball_mm.step")]);
  let n = 0, bad = 0; for (const op of ["union", "intersection", "difference"]) { const a = await one.boolean(box, ball, op), b = await geonel.boolean(box, ball, op); ++n; if (!a.ok || bare(a) !== bare(b)) { ++bad; postMessage(`DIFFERENT ${op}: ${a.why} / ${b.why}`); } if (op === "difference") postMessage(`box - ball: ${b.faces} faces, volume ${b.volume}`); }
  geonel.close(); const again = await geonel.boolean(box, ball, "union"); postMessage(`after close(): ok ${again.ok}, threads: ${geonel.threads}`);
  const parts = Number(await (await fetch("parts")).text()), t = [0, 0];
  for (let i = 0; i < parts; ++i) { const [a, b] = await Promise.all([get(`part/${i}/a`), get(`part/${i}/b`)]), r = [], v = [[], []];
    for (let k = 0; k < 7; ++k) for (const j of k % 2 ? [1, 0] : [0, 1]) { const s = performance.now(); r[j] = await [one, geonel][j].boolean(a, b, "difference"); v[j].push(performance.now() - s); }
    ++n; if (!r[0].ok || bare(r[0]) !== bare(r[1])) { ++bad; postMessage(`DIFFERENT part ${i}: ${r[0].why} / ${r[1].why}`); } for (const j of [0, 1]) t[j] += mid(v[j]); }
  if (parts) postMessage(`${parts} real parts, a difference each, medians of 7 added up: ${t[0].toFixed(0)} ms with 1 thread, ${t[1].toFixed(0)} ms with ${geonel.threads}; memory ${(one.memory / 1048576).toFixed(0)} / ${(geonel.memory / 1048576).toFixed(0)} MB`);
  postMessage(`${n} compared, ${bad} different`); geonel.close();
} catch (e) { postMessage(`the worker failed: ${e?.stack ?? e}`); }
postMessage(null);
