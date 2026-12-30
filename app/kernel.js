// kernel.js - the engine on a thread of its own (app/README.md). One question at a time:
//   {id, calls: [{op, args} | {open: text}], out}   the calls one after the other; what they make is numbered from out on. One refused: nothing is made
//       a call with temp: k makes the helper number 900 + k, which the calls after it may use and which is forgotten at the end
//       field: the numbers that the call gives beside its answer, too (told[i].field). mesh: and triangles (told[i].mesh)
//       plane (of the question): [origin, x, y, z], 12 numbers: the numbers of the calls are of that plane, "up" is square to it, and what is made is drawn with its numbers (Rhino: CPlane). room: the box of a mesh in the room
//   {id, take: [[a, b], ...]}   what is numbered a is b from now on
//   {id, put: [{id, bytes}]}   things back from their bytes (bindings/cad/geonel_app_pack.hpp).  {pieces: n}   new pieces are numbered from n on.  {lost: [numbers]}   these are kept no more.  keep (of a question): every thing made with its bytes (pack), as take gives them (packs)
//   {id, look: [ids], plane}   the meshes of what is there, with the numbers of that plane
//       {file: bytes, kind: 0 STL, 1 OBJ} in the place of {open: text}: a mesh
//       font (of a call): {n, name, bytes}: a font file, there for this call alone (op 287). n: another for every file, so that two questions with other files are not the same
//   {id, write: [ids]}: a STEP file (text). as: "stl" (bytes) or "obj" (text), fine: [a distance, an angle in radians] (0: of its own choice)   {id, drop: [ids]}   {id, audit: number}: is it sound (tools/app/app_chain.mjs)
// In front of this file stands the glue of the module, which defines GeonelApp (app/build.mjs for the page, app/test.mjs for node).
function geonelApp(m) {
  const enc = new TextEncoder(), dec = new TextDecoder();
  const bytes = (p, n) => m.HEAPU8.slice(p >>> 0, (p >>> 0) + n), told = () => JSON.parse(dec.decode(bytes(m._geonel_json(), m._geonel_json_size()))), at = (k, T) => new T(bytes(m._geonel_data(k), m._geonel_data_size(k)).buffer);
  const given = (data, run) => { const p = m._malloc(data.byteLength || 1) >>> 0; if (!p) return { ok: false, kind: "memory", why: "out of memory" }; m.HEAPU8.set(new Uint8Array(data.buffer, data.byteOffset, data.byteLength), p); try { run(p); } finally { m._free(p); } return told(); };
  // the plane that the next thing asked is asked on
  const lay = (plane) => { if (!plane) return true; const f = Float64Array.from(plane), a = m._malloc(f.byteLength) >>> 0; m.HEAPU8.set(new Uint8Array(f.buffer), a); const on = m._geonel_plane(a, f.length); m._free(a); return !!on; };
  const mesh = (id, plane) => { lay(plane); m._geonel_mesh(id); const t = told(); if (!t.ok) return t; return { failed: t.failed, edges: t.edges, box: t.box, room: t.room ?? t.box, p: at(0, Float32Array), n: at(1, Float32Array), t: at(2, Uint32Array), tf: at(3, Uint32Array), o: at(4, Uint8Array), l: at(5, Float32Array), le: at(6, Uint32Array), v: at(7, Float32Array) }; };
  // a thing as bytes, for the page to keep: {frame, uses: the numbers of its pieces, first, sizes, bytes: the pieces that are new, numbered from first on, plain}
  const pack = (id) => { m._geonel_pack(id); const t = told(); return t.ok ? { frame: at(10, Uint8Array), uses: at(11, Uint32Array), first: t.first, sizes: at(12, Uint32Array), bytes: at(13, Uint8Array), plain: !!t.plain } : null; };
  return function answer(q) {
    if (q.drop) { for (const id of q.drop) m._geonel_drop(id); return { id: q.id, ok: true }; }
    if (q.audit != null) { m._geonel_audit(q.audit); return { ...told(), id: q.id }; }
    if (q.put) { const ok = q.put.every((x) => given(x.bytes, (p) => m._geonel_unpack(x.id, p, x.bytes.byteLength)).ok); return { id: q.id, ...told(), ok }; }
    if (q.pieces) { m._geonel_pieces(q.pieces); return { id: q.id, ok: true }; }
    if (q.lost) { const l = q.lost; given(l, (p) => m._geonel_forget(p, l.length)); return { id: q.id, ok: true }; }
    if (q.take) { const ok = q.take.every(([a, b]) => m._geonel_take(a, b)); return { id: q.id, ok, packs: ok ? q.take.map((x) => pack(x[1])) : [] }; }
    if (q.look) { const look = []; for (const id of q.look) { const g = mesh(id, q.plane); if (!g.p) return { id: q.id, ok: false, kind: g.kind, why: g.why }; look.push(g); } return { id: q.id, ok: true, look }; }
    if (q.write && q.as) { const d = Float64Array.from([q.as === "obj" ? 1 : 0, ...(q.fine ?? [0, 0]), ...q.write]), t = given(d, (p) => m._geonel_export(p, d.length)), b = t.ok ? bytes(m._geonel_data(8), m._geonel_data_size(8)) : null; return { ...t, id: q.id, text: b && (q.as === "obj" ? dec.decode(b) : b) }; }
    if (q.write) { const d = Float64Array.from(q.write), t = given(d, (p) => m._geonel_write(p, d.length)); return { ...t, id: q.id, text: t.ok ? dec.decode(bytes(m._geonel_data(8), m._geonel_data_size(8))) : undefined }; }
    const r = { id: q.id, ok: true, ms: 0, made: [], told: [] };
    const helpers = [], forget = () => helpers.forEach((x) => m._geonel_drop(x));
    for (const c of q.calls) {
      const out = c.temp != null ? 900 + c.temp : q.out + r.made.length; let t;
      if (c.file != null) { const b = new Uint8Array(c.file); t = given(b, (p) => m._geonel_import(out, c.kind, p, b.length)); } else if (c.open != null) { const text = enc.encode(c.open); t = given(text, (p) => m._geonel_open(out, p, text.length)); } else { if (!lay(q.plane)) { forget(); for (const x of r.made) m._geonel_drop(x.id); return { id: q.id, ok: false, kind: "input", why: "this is no plane" }; } const d = Float64Array.from(c.args), run = () => given(d, (p) => m._geonel_run(c.op, out, p, d.length)); if (c.font) { const b = new Uint8Array(c.font.bytes), f = given(b, (p) => { m._geonel_font(p, b.length); try { t = run(); } finally { m._geonel_font(0, 0); } }); t ??= f; } else t = run(); }
      if (!t.ok) { forget(); for (const x of r.made) m._geonel_drop(x.id); return { id: q.id, ok: false, kind: t.kind, why: t.why }; }
      if (c.field) t.field = at(9, Float32Array); if (c.mesh) t.mesh = { p: at(0, Float32Array), n: at(1, Float32Array), t: at(2, Uint32Array), tf: at(3, Uint32Array), o: at(4, Uint8Array), l: new Float32Array(0), le: new Uint32Array(0), v: new Float32Array(0) }; r.ms += t.ms ?? 0; if (c.temp != null) { helpers.push(...t.made.map((x) => x.id)); (r.temps ??= []).push(t); continue; } r.made.push(...t.made); r.told.push(t); }
    forget(); if (!q.quiet) for (const x of r.made) { x.mesh = mesh(x.id, q.plane); if (!x.mesh.p) { for (const y of r.made) m._geonel_drop(y.id); return { id: q.id, ok: false, kind: x.mesh.kind, why: x.mesh.why }; } }
    if (q.keep) for (const x of r.made) x.pack = pack(x.id);
    return r; };
}
// the numbers of the meshes are handed over, not copied
function carried(r) { const l = new Set(), of = (o) => { for (const v of Object.values(o ?? {})) if (ArrayBuffer.isView(v) && v.byteLength) l.add(v.buffer); }; for (const x of [...(r.made ?? []), ...(r.told ?? [])]) { of(x); of(x.mesh); of(x.pack); } r.look?.forEach(of); r.packs?.forEach(of); return [...l]; }
if (typeof WorkerGlobalScope !== "undefined" && self instanceof WorkerGlobalScope) {
  const ready = GeonelApp().then((m) => geonelApp(m));
  onmessage = async (e) => { let r; try { r = (await ready)(e.data); } catch (x) { r = { id: e.data.id, ok: false, kind: "stopped", why: String(x?.message ?? x) }; } postMessage(r, carried(r)); };
}
