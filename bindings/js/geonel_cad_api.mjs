// geonel_cad_api.mjs - the commands of the CAD by name (g.cad): the table of bindings/cad/commands.hpp, from JavaScript.
// geonel_api.mjs hands in the module; the shapes live in it under numbers. A refusal is an answer ({ok: false, kind, why}),
// a wrong argument throws TypeError. close() of geonel lets go of every shape at once.
const DISPOSE = Symbol.dispose ?? Symbol.for("Symbol.dispose"), enc = new TextEncoder(), dec = new TextDecoder();
const lower = (name) => name[0].toLowerCase() + name.slice(1);
// the arguments that stand for shapes: a number there is a mistake (the numbers of the module are its own affair)
const SHAPES = new Set(["S", "s", "C", "c", "E"]);

// session(): {m, bytes: (pointer, size) => a copy}; the module that is there now, or a promise of a new one
export function cadOf(session) {
  const owner = new WeakMap();  // of each shape: the module it lives in
  let table = null;

  const copy = (m, p, n) => (m.wasmMemory ? new Uint8Array(m.wasmMemory.buffer) : m.HEAPU8).slice(p >>> 0, (p >>> 0) + (n >>> 0));
  const heap = (m) => (m.wasmMemory ? new Uint8Array(m.wasmMemory.buffer) : m.HEAPU8);
  // hands bytes to the module for as long as run lasts
  function with_(m, data, run) { const p = m._malloc(data.byteLength || 1) >>> 0; if (!p) throw new Error("out of memory");
    heap(m).set(new Uint8Array(data.buffer, data.byteOffset, data.byteLength), p); try { return run(p); } finally { m._free(p); } }
  const answer = (m) => JSON.parse(dec.decode(copy(m, m._geonel_cad_json(), m._geonel_cad_json_size())));

  class Shape {
    #id; #m;
    constructor(m, made) {
      this.#m = m; this.#id = this.id = made.id; owner.set(this, m);
      this.kind = made.poly ? "mesh" : made.dot ? "point" : made.wire ? "curve" : made.sheet ? "sheet" : "solid";
      this.faceCount = made.faces; this.volume = made.volume; this.length = made.length;
      this.closed = this.kind === "solid" || !!made.closed;
      Object.freeze(this);
    }
    static id(shape, m) { if (shape.#id === 0) throw new TypeError("this shape was deleted"); if (shape.#m !== m) throw new TypeError("this shape is of a module that is gone (close())"); return shape.#id; }
    /** Lets go of the shape. */
    delete() { gone(this); }
    [DISPOSE]() { gone(this); }
    box() { const t = ask(this, "_geonel_cad_info"); return { min: t.box.slice(0, 3), max: t.box.slice(3, 6) }; }
    area() { return ask(this, "_geonel_cad_info").area; }
    faces() { return ask(this, "_geonel_cad_faces").faces; }
    edges() { return ask(this, "_geonel_cad_edges").edges; }
    mesh() { const m = this.#m, id = Shape.id(this, m); if (!m._geonel_mesh(id)) throw new Error("the shape cannot be drawn");
      const at = (k, T) => { const b = copy(m, m._geonel_data(k), m._geonel_data_size(k)); return new T(b.buffer, 0, b.byteLength / T.BYTES_PER_ELEMENT); };
      const r = { positions: at(0, Float32Array), normals: at(1, Float32Array), triangles: at(2, Uint32Array), faces: at(3, Uint32Array), lines: at(5, Float32Array) }; return r; }
    toStep() { return write([this]); }
    toStl(options) { return mesh([this], 0, options); }
    toObj(options) { return mesh([this], 1, options); }
  }
  const dead = new WeakSet();
  function gone(shape) { if (dead.has(shape)) return; const m = owner.get(shape); if (m && !m.geonelGone) m._geonel_drop(Shape.id(shape, m)); dead.add(shape); }
  const idOf = (shape, m) => { if (dead.has(shape)) throw new TypeError("this shape was deleted"); return Shape.id(shape, m); };
  function ask(shape, fn) { const m = owner.get(shape); const id = idOf(shape, m); m[fn](id); const r = answer(m); if (!r.ok) throw new Error(r.why); return r; }

  const failed = (r, what) => Object.assign(new Error(`${what}: ${r.why}`), { kind: r.kind });
  const engine = (m) => JSON.parse(dec.decode(copy(m, m._geonel_app_json(), m._geonel_app_json_size())));
  function many(shapes) { const l = Array.isArray(shapes) ? shapes : [shapes]; if (!l.length || !l.every((s) => s instanceof Shape)) throw new TypeError("shapes are expected"); const m = owner.get(l[0]); return { m, ids: l.map((s) => idOf(s, m)) }; }
  const numbers = (m, l, run) => with_(m, Float64Array.from(l), (p) => run(p, l.length));
  // a STEP file of the shapes, read back and held against them before it is given out: one that is not the same throws
  function write(shapes) { const { m, ids } = many(shapes); const ok = numbers(m, ids, (p, n) => m._geonel_write(p, n)); if (!ok) throw failed(engine(m), "toStep"); return dec.decode(copy(m, m._geonel_data(8), m._geonel_data_size(8))); }
  function mesh(shapes, what, { distance = 0, angle = 0 } = {}) { const { m, ids } = many(shapes); const ok = numbers(m, [what, distance, (angle * Math.PI) / 180, ...ids], (p, n) => m._geonel_export(p, n)); if (!ok) throw failed(engine(m), what ? "toObj" : "toStl"); const b = copy(m, m._geonel_data(8), m._geonel_data_size(8)); return what ? dec.decode(b) : b; }

  // the arguments as JSON: shapes become their numbers. Nothing is let through that JSON would change without a word
  function plain(value, m, name) {
    if (value instanceof Shape) return idOf(value, m);
    if (typeof value === "number") { if (!Number.isFinite(value)) throw new TypeError(`${name}: a finite number is expected`); return value; }
    if (typeof value === "string" || typeof value === "boolean") return value;
    if (ArrayBuffer.isView(value)) return Array.from(value, (x) => plain(x, m, name));
    if (Array.isArray(value)) return value.map((x) => plain(x, m, name));
    if (value && typeof value === "object") return Object.fromEntries(Object.entries(value).filter(([, v]) => v !== undefined).map(([k, v]) => [k, plain(v, m, k)]));
    throw new TypeError(`${name}: ${String(value)} cannot be handed over`);
  }

  // the module; a shape of another one (after close() or a trap) is told apart by idOf
  async function run(command, args = {}) {
    if (!args || typeof args !== "object" || Array.isArray(args)) throw new TypeError("the arguments are an object");
    const { m, drop } = await session();
    const given = {}; let font = null;
    for (const p of command.params) if (args[p.name] !== undefined && SHAPES.has(p.kind)) { const l = Array.isArray(args[p.name]) ? args[p.name] : [args[p.name]]; if (l.some((x) => typeof x === "number")) throw new TypeError(`${p.name}: a Shape is expected, not a number`); }
    for (const [k, v] of Object.entries(args)) { if (v === undefined) continue; const p = command.params.find((q) => q.name === k);
      if (p?.kind === "B") { if (!(v instanceof Uint8Array)) throw new TypeError(`${k}: the bytes of a font file are expected`); font = v; }
      else { if (p?.kind === "x" && typeof v === "string") given[k] = v.normalize("NFC");
        else { if (["f", "F", "t", "T", "a", "E"].includes(p?.kind)) for (const r of Array.isArray(v) ? v : [v]) if (r && !(r instanceof Shape) && !(r.shape instanceof Shape)) throw new TypeError(`${k}: {shape, ...} with a Shape is expected`); given[k] = plain(v, m, k); } } }
    let r;
    try {
      const call = () => with_(m, enc.encode(`${command.name}\0`), (n) => with_(m, enc.encode(`${JSON.stringify(given)}\0`), (a) => { m._geonel_cad(n, a); return answer(m); }));
      r = font ? with_(m, font, (p) => { m._geonel_font(p, font.byteLength); try { return call(); } finally { m._geonel_font(0, 0); } }) : call();
    } catch (e) {  // a trap: what the module holds is not to be used again, and every shape of it is gone
      if (e instanceof TypeError) throw e; drop(); return { ok: false, kind: "internal", why: `the module stopped: ${e === "unwind" ? "one of its threads did" : e?.message ?? e}`, shapes: [] }; }
    if (!r.ok) { if (r.kind === "argument") throw new TypeError(r.why); return { ok: false, kind: r.kind, why: r.why, shapes: [] }; }
    const out = { ok: true, kind: "", why: "", shapes: r.made.map((x) => new Shape(m, x)) };
    if (r.values !== undefined) out.values = r.values;
    if (r.notes !== undefined) out.notes = r.notes;
    return out;
  }

  // a file read into shapes: STEP (in millimetres), STL or OBJ (a mesh)
  async function read(data, kind) {
    const b = typeof data === "string" ? enc.encode(data) : data; if (!(b instanceof Uint8Array)) throw new TypeError("a file is a string or a Uint8Array");
    const { m, drop } = await session();
    try {
      with_(m, b, (p) => { if (kind === null) m._geonel_cad_open(p, b.byteLength); else m._geonel_cad_import(kind, p, b.byteLength); });
      const r = answer(m); if (!r.ok) return { ok: false, kind: r.kind, why: r.why, shapes: [] };
      return { ok: true, kind: "", why: r.why ?? "", refused: r.refused ?? 0, shapes: r.made.map((x) => new Shape(m, x)) };
    } catch (e) { drop(); return { ok: false, kind: "internal", why: `the module stopped: ${e?.message ?? e}`, shapes: [] }; }
  }

  const cad = {
    /** The solids, sheets, curves and points of a STEP file, in millimetres. */
    open: (step) => read(step, null),
    /** A mesh file. */
    import: (data, format) => { if (format !== "stl" && format !== "obj") throw new TypeError('format: "stl" or "obj" is expected'); return read(data, format === "obj" ? 1 : 0); },
    toStep: (shapes) => write(shapes),
    toStl: (shapes, options) => mesh(shapes, 0, options),
    toObj: (shapes, options) => mesh(shapes, 1, options),
  };
  // the commands, one function each (the module tells which there are)
  return { cad, Shape, fill(m) {
    if (table || !m._geonel_cad_schema) return; m._geonel_cad_schema();  // (the stand-in module of the tests has no commands)
    table = answer(m);
    for (const c of table) cad[lower(c.name)] = (args) => run(c, args);
    Object.freeze(cad); } };
}
