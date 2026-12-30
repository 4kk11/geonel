// compare.mjs - the table of commands (commands.hpp) held against app/commands.js, for app/test.mjs: what a command is asked
// with on the page is said in the arguments of the table (each tells `from` where), and both have to ask the same of the
// engine - the same operations with the same numbers. Only the module of geonel_cad.cpp can be asked so (ctest: wasm_cad).
export function comparer(m, COMMANDS, ok) {
  if (!m._geonel_cad_plan) return null;
  const enc = new TextEncoder(), dec = new TextDecoder(), text = () => dec.decode(m.HEAPU8.slice(m._geonel_cad_json() >>> 0, (m._geonel_cad_json() >>> 0) + m._geonel_cad_json_size()));
  const hand = (...s) => { const p = s.map((x) => { const b = enc.encode(`${x}\0`), q = m._malloc(b.length) >>> 0; m.HEAPU8.set(b, q); return q; }); m._geonel_cad_plan(...p); p.forEach((q) => m._free(q)); return JSON.parse(text()); };
  m._geonel_cad_schema();
  const table = new Map(JSON.parse(text()).map((c) => [c.name, c])), seen = new Set(), left = new Map();
  let sided = 0;

  // the arguments that say what c (app/test.mjs run) says; null: the table has no argument for something in it
  function translate(cmd, C, c, q) {
    const args = {}, v = q.v, given = c.v ?? {}, used = new Set(["till", "at", "own", "sys"]);
    const curve = (w, pts) => (w?.length ? w[0] : pts);
    const corner = () => { const [p, r] = q.pts; return [r && r[0] < p[0] ? p[0] - v.w : p[0], r && r[1] < p[1] ? p[1] - v.d : p[1], p[2]]; };
    const place = (s) => ({ shape: s.id, near: s.p, ...(s.v === undefined ? {} : { value: s.v }) }), face = (f) => ({ shape: f.id, face: f.f, ...(f.p ? { near: f.p } : {}) });
    for (const p of cmd.params) {
      const [kind, key] = p.from.split(":"), set = (x) => { if (x !== undefined) args[p.name] = x; };
      if (kind === "v") { used.add(key); if (!(key in given) || ((key === "z" || key === "m") && cmd.name === "FilletEdge" && !v.vary)) continue;
        if (p.kind === "e") { const i = p.cad.indexOf(String(Number.isNaN(+given[key]) ? given[key] : +given[key])); if (i < 0) return null; set(p.words[i]); } else set(p.kind === "b" ? !!given[key] : given[key]); }
      else if (kind === "pts") { if (key === undefined) set(q.pts); else if (!(/Revolve/.test(cmd.name) && p.name === "axisEnd" && !q.w1.length)) set(q.pts[+key]); }
      else if (kind === "corner") set(corner());
      else if (kind === "toPoint") used.add("h"), set([q.pts[0][0], q.pts[0][1], q.pts[0][2] + v.h]);
      else if (kind === "axisStart") set(q.pts[0]);
      else if (kind === "a" || kind === "b") set(q[kind]);
      else if (kind === "c") set(p.kind === "s" ? q.c[0] : q.c);
      else if (kind === "sections") set(q.c.length ? q.c : q.sec ? [q.sec] : undefined);
      else if (kind === "path") set(p.kind === "C" ? (q.w1.length ? q.w1 : q.pts) : curve(q.w1, q.pts));
      else if (kind === "path2") set(curve(q.w2, q.pts2));
      else if (kind === "profile") set(p.kind === "C" ? (q.w1.length ? q.w1 : q.pts.slice(1)) : curve(q.w1, q.pts.slice(1)));
      else if (kind === "face") set(face(q.face));
      else if (kind === "faces") set(q.faces.map(face));
      else if (kind === "edges") set(q.edges.filter((e) => cmd.name !== "Length" || e[1] >= 0).map(([id, e, r]) => ({ shape: id, edge: e, ...(v.own && r ? { radius: r } : {}) })));
      else if (kind === "curves") set(q.edges.filter((e) => e[1] < 0).map((e) => e[0]));
      else if (kind === "spot") set(v.till ? q.spots[0].id : undefined);
      else if (kind === "spots") { let l = q.spots;
        // (on the page a second press at a seam turns that curve back)
        if (p.name === "seams") { const at = new Map(); for (const s of q.spots) { const o = at.get(s.id); if (o && Math.hypot(...s.p.map((x, i) => x - o.p[i])) < 0.03 * (q.size ?? 100)) o.back = !o.back; else at.set(s.id, { id: s.id, p: s.p, back: o?.back ?? false }); } l = [...at.values()]; }
        set((p.name === "seams" ? v.seam : v.at) && l.length ? l.map((s) => ({ ...place(s), ...(s.back ? { reverse: true } : {}) })) : undefined); }
      else if (kind === "frame") set(+v.sys ? q.pts.slice(0, 3) : undefined);
      else throw new Error(`compare.mjs does not know '${p.from}' of ${cmd.name}`);
      if (args[p.name] !== undefined && Array.isArray(args[p.name]) && !args[p.name].length) delete args[p.name];
    }
    const odd = Object.keys(given).filter((k) => !used.has(k) && given[k] !== (C.vals ?? []).find((x) => x[0] === k)?.[2]);
    if (odd.length) { left.set(`${cmd.name}: ${odd.join(", ")}`, true); return null; }
    return args;
  }

  const key = (a) => `${a.op} ${a.args.join()}`, ordered = (name, l) => (name === "Length" ? [...l].sort((a, b) => key(a).localeCompare(key(b))) : l);  // (the engine is asked in another order for Length)
  const same = (x, y) => x.length === y.length && x.every((a, i) => a.op === y[i].op && (a.temp ?? -1) === (y[i].temp ?? -1) && a.args.length === y[i].args.length && a.args.every((n, j) => Math.abs(n - y[i].args[j]) <= 1e-12 * Math.max(1, Math.abs(n))));
  return {
    check(name, c, q, calls) {
      const cmd = table.get(name); if (!cmd || calls.some((x) => x.op === undefined)) return;
      const args = translate(cmd, COMMANDS[name], c, q); if (!args) return;
      let r = hand(name, JSON.stringify(args)); seen.add(name);
      // (a test may tell another side of a sheet than its own: then the side is an argument too)
      if (args.face && r.ok && !same(ordered(name, calls), ordered(name, r.calls))) { args.face.normal = q.face.n; r = hand(name, JSON.stringify(args)); ++sided; }
      // (a question with a number that is none is refused by the engine: nothing to hold against)
      if (calls.some((x) => x.args.some((n) => !Number.isFinite(n)))) return;
      ok(r.ok && same(ordered(name, calls), ordered(name, r.calls)), `the table asks another question for ${name} ${JSON.stringify(args).slice(0, 200)}: ${JSON.stringify(r).slice(0, 300)} in the place of ${JSON.stringify(calls).slice(0, 300)}`);
    },
    // every command of the table that a test runs has been held against it; which of the CAD are not in the table yet
    report() {
      const absent = [...table.keys()].filter((n) => !seen.has(n)); ok(!absent.length, `in the table and never compared: ${absent.join(", ")}`);
      console.log(`commands: ${table.size} in the table, ${seen.size} held against app/commands.js, ${Object.keys(COMMANDS).length - table.size} not in it yet`);
      if (sided) console.log(`  with the side of a face told: ${sided}`);
      for (const k of left.keys()) console.log(`  not compared (no argument for it yet): ${k}`);
    },
  };
}
