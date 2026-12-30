// worker.js - the engine on a thread of its own (demo/README.md). One question at a time: {id, a, b, op, m, edges, radius, write}.
// a, b: {key, kind, fit, text} or {key, sweep: the numbers of ek_sweep}; what is the same as in the question before is not done again. In front of it stands the glue of
// the module, which defines EkDemo (demo/build.mjs for the page, demo/test.mjs for node).
function ekDemo(m) {
  const enc = new TextEncoder(), dec = new TextDecoder();
  const bytes = (p, n) => m.HEAPU8.slice(p >>> 0, (p >>> 0) + n), told = () => JSON.parse(dec.decode(bytes(m._ek_json(), m._ek_json_size())));
  const given = (data, run) => { const p = m._malloc(data.byteLength || 1) >>> 0; if (!p) return { ok: false, kind: "internal", why: "out of memory" }; m.HEAPU8.set(new Uint8Array(data.buffer, data.byteOffset, data.byteLength), p); try { run(p); } finally { m._free(p); } return told(); };
  const mesh = (what) => { m._ek_mesh(what); const t = told(); if (!t.ok) return t; const at = (k, T) => new T(bytes(m._ek_data(k), m._ek_data_size(k)).buffer); return { ...t, p: at(0, Float32Array), n: at(1, Float32Array), t: at(2, Uint32Array), o: at(3, Uint8Array), l: at(4, Float32Array), le: at(5, Uint32Array) }; };
  const have = [null, null]; let solved = null, base = null;
  return function answer(q) {
    const r = { id: q.id, put: [null, null] };
    for (const side of [0, 1]) { const s = side ? q.b : q.a; if (have[side] === s.key) continue; solved = null; have[side] = null; let t; if (s.sweep) t = given(new Float64Array(s.sweep), (p) => m._ek_sweep(side, p, s.sweep.length)); else { const text = enc.encode(s.text ?? ""); t = given(text, (p) => m._ek_put(side, s.kind, s.fit ?? 0, p, text.length)); } r.put[side] = t; if (!t.ok) { r.failed = side; r.base = t; return r; } have[side] = s.key; t.mesh = mesh(side); }
    const key = JSON.stringify([q.op, q.m]); if (solved !== key) { base = given(new Float64Array(q.m), (p) => m._ek_solve(q.op, p)); solved = key; if (base.ok && !base.empty) r.mesh = mesh(2); }
    r.base = base;
    if (base.ok && !base.empty && q.edges?.length) { r.fillet = given(new Int32Array(q.edges), (p) => m._ek_fillet(p, q.edges.length, q.radius)); if (r.fillet.ok) r.round = mesh(3); }
    if (q.write && base.ok && !base.empty) { const what = r.fillet?.ok ? 3 : 2; m._ek_write(what); r.wrote = told(); if (r.wrote.ok) r.step = dec.decode(bytes(m._ek_data(6), m._ek_data_size(6))); }
    return r; };
}
if (typeof WorkerGlobalScope !== "undefined" && self instanceof WorkerGlobalScope) {
  const ready = EkDemo().then((m) => { postMessage({ ready: true }); return ekDemo(m); });
  onmessage = async (e) => { let r; try { r = (await ready)(e.data); } catch (x) { postMessage({ id: e.data.id, stopped: String(x?.message ?? x) }); return; } postMessage(r); };
}
