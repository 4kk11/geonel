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
    const args = {}, v = q.v, given = c.v ?? {}, used = new Set(["till", "at", "own", "sys", "two", "drop", "eye", "h3", "h4", "h5", "h6", "h7", "h8", "pic", "from", "rule", "face", "nu", "nv", "n", "copy", "drop", "del", "keep", "h", "till", "way", "m", "lo", "hi", "dir"].filter((k) => !cmd.params.some((p) => p.from === `v:${k}`)));
    const curve = (w, pts) => (w?.length ? w[0] : pts);
    const corner = () => { const [p, r] = q.pts; return [r && r[0] < p[0] ? p[0] - v.w : p[0], r && r[1] < p[1] ? p[1] - v.d : p[1], p[2]]; };
    const place = (s) => ({ shape: s.id, near: s.p, ...(s.e === undefined || s.e === null ? {} : { edge: s.e }), ...(s.v === undefined ? {} : { value: s.v }) }), face = (f) => ({ shape: f.id, face: f.f, ...(f.p ? { near: f.p } : {}) });
    for (const p of cmd.params) {
      const [kind, key] = p.from.split(":"), set = (x) => { if (x !== undefined) args[p.name] = x; };
      if (/^pts:\d-\d$/.test(p.from)) set(q.pts.slice(+p.from[4], +p.from[6]));
      else if (kind === "v" && p.kind === "x") { used.add(key); if (key in given) set(given[key].replace(/[\\¥￥]n/g, "\n").normalize("NFC")); } else if (kind === "v") { used.add(key); if (!(key in given) || ((key === "z" || key === "m") && cmd.name === "FilletEdge" && !v.vary)) continue;
        if (p.kind === "e") { const i = p.cad.indexOf(String(Number.isNaN(+given[key]) ? given[key] : +given[key])); if (i < 0) return null; set(p.words[i]); } else set(p.kind === "b" ? !!given[key] : given[key]); }
      else if (kind === "pts") { if (key === undefined) set(q.pts); else if (!(/Revolve/.test(cmd.name) && p.name === "axisEnd" && !q.w1.length)) set(q.pts[+key]); }
      else if (kind === "corner") set(corner());
      else if (kind === "toPoint") used.add("h"), set([q.pts[0][0], q.pts[0][1], q.pts[0][2] + v.h]);
      else if (kind === "axisStart") set(q.pts[0]);
      else if (/^spot[01]$/.test(kind)) { const s = q.spots[+kind[4]]; if (s) set(p.kind === "t" ? { ...place(s), edge: s.e } : s.p); }
      else if (kind === "a" || kind === "b") set(p.kind === "s" ? q[kind][0] : q[kind]);
      else if (kind === "c") set(p.kind === "s" ? q.c[0] : q.c);
      else if (kind === "sections") set(q.c.length ? q.c : q.sec ? [q.sec] : undefined);
      else if (kind === "path") set(p.kind === "C" ? (q.w1.length ? q.w1 : q.pts) : curve(q.w1, q.pts));
      else if (kind === "path2") set(curve(q.w2, q.pts2));
      else if (kind === "profile") set(p.kind === "C" ? (q.w1.length ? q.w1 : q.pts.slice(1)) : curve(q.w1, q.pts.slice(1)));
      else if (kind === "face") set(face(q.face));
      else if (kind === "faces") set(q.faces.map(face));
      else if (kind === "edges") set(q.edges.map((e) => { const [id, k, r] = e, p = e.p ?? (Array.isArray(r) ? r : undefined); return { shape: id, edge: k, ...(v.own && typeof r === "number" ? { radius: r } : {}), ...(p ? { near: p } : {}) }; }));
      else if (kind === "spot") set(v.till ? q.spots[0].id : undefined);
      else if (kind === "spots") { let l = q.spots;
        // (on the page a second press at a seam turns that curve back)
        if (p.name === "seams") { const at = new Map(); for (const s of q.spots) { const o = at.get(s.id); if (o && Math.hypot(...s.p.map((x, i) => x - o.p[i])) < 0.03 * (q.size ?? 100)) o.back = !o.back; else at.set(s.id, { id: s.id, p: s.p, back: o?.back ?? false }); } l = [...at.values()]; }
        set((p.name !== "seams" || v.seam) && (p.name !== "radiiAt" || v.at) && l.length ? l.map((s) => ({ ...place(s), ...(s.back ? { reverse: true } : {}) })) : undefined); }
      else if (kind === "eye") set(v.eye ? q.eye : undefined);
      else if (kind === "font") { used.add("font"); continue; }
      else if (kind === "finspots") set(q.spots.length && v.n ? q.spots.slice(0, v.n).map((s, i) => ({ shape: s.id, near: s.p, value: v[`h${i + 3}`] })) : undefined);
      else if (kind === "isoface") set(v.iso && q.spots[0] ? { shape: q.spots[0].id, face: q.spots[0].f, near: q.spots[0].p } : undefined);
      else if (kind === "atspot") set(v.at && q.spots[0] ? place(q.spots[0]) : undefined);
      else if (kind === "seam") set(!v.auto && q.spots[0] ? place(q.spots[0]) : undefined);
      else if (kind === "kinks") set(!v.face && q.spots.length ? q.spots.map(place) : undefined);
      else if (kind === "kinkface") set(v.face && q.spots[0] ? { shape: q.spots[0].id, near: q.spots[0].p, ...(q.spots[0].f >= 0 ? { face: q.spots[0].f } : {}) } : undefined);
      else if (kind === "part0") set({ shape: q.spots[0].id, near: q.spots[0].p, ...(q.spots[0].f >= 0 ? { face: q.spots[0].f } : {}) });
      else if (kind === "anchors") set(q.pts.filter((_, i) => i % 2 === 0));
      else if (kind === "handles") set(q.pts.filter((_, i) => i % 2 === 0).map((p, i) => q.pts[2 * i + 1] ?? p));
      else if (kind === "turns") set((q.turns ?? []).flatMap((t, i) => (t ? [i] : [])));
      else if (kind === "rulings") set(v.rule && q.spots.length ? q.spots.map(place) : undefined);
      else if (kind === "startface") set(v.from && q.face ? face(q.face) : undefined);
      else if (kind === "picture") set(v.pic ? { w: v.pic.w, h: v.pic.h, z: Array.from(v.pic.z) } : undefined);
      else if (kind === "above") set([q.pts[0][0], q.pts[0][1], q.pts[0][2] + v[key]]);  // (the page takes the point that a ball stands on)
      else if (kind === "knobs") set(q.knobs?.length ? q.knobs.flatMap((x) => x.k.map((k) => ({ shape: x.id, point: k }))) : undefined);
      else if (kind === "move") continue;  // (taken by the hand on the page: app/points.js)
      else if (kind === "eyeAlways") set(q.eye);
      else if (kind === "splop") set({ shape: q.spots[0].id, ...(q.spots[0].f == null ? {} : { face: q.spots[0].f }), near: q.spots[0].p });
      else if (kind === "facepart") set({ shape: q.face.id, near: q.face.p, ...(q.face.f >= 0 ? { face: q.face.f } : {}) });
      else if (kind === "tillface") set(v.till ? face(q.face) : undefined);
      else if (kind === "varplaces") set(q.spots.length ? q.spots.map((s) => ({ ...place(s), value: v.h })) : undefined);
      else if (kind === "frame") set(+v.sys ? q.pts.slice(0, 3) : undefined);
      else throw new Error(`compare.mjs does not know '${p.from}' of ${cmd.name}`);
      if (p.kind !== "E" && c.beside) { const edge = (id) => (c.beside[id] ? { shape: c.beside[id][0], edge: c.beside[id][1] } : id); if (Array.isArray(args[p.name]) && args[p.name].every((x) => typeof x === "number")) args[p.name] = args[p.name].map(edge); else if (typeof args[p.name] === "number") args[p.name] = edge(args[p.name]); }
      if (args[p.name] !== undefined && Array.isArray(args[p.name]) && !args[p.name].length) delete args[p.name];
    }
    if (cmd.name === "PushPull" && !v.dir) delete args.to; if (cmd.name === "MoveFace" && v.till) delete args.to;
    // (what a test says that the command of the page does not have is nothing to it)
    const odd = Object.keys(given).filter((k) => !used.has(k) && (C.vals ?? []).some((x) => x[0] === k && x[2] !== given[k]));
    if (odd.length) { left.set(`${cmd.name}: ${odd.join(", ")}`, true); return null; }
    return args;
  }

  const v = (c, C) => ({ ...Object.fromEntries((C.vals ?? []).map(([k, , x]) => [k, x])), ...c.v });
  // the helpers that the table makes of edges are the curves that the page has already
  const unmade = (args, l) => { const to = new Map(); return l.flatMap((x) => { if (x.op === 32 && x.temp >= 10 && x.temp < 90) { const id = Object.entries(args.beside).find(([, b]) => b[0] === x.args[0] && b[1] === x.args[2])?.[0]; if (id) { to.set(900 + x.temp, +id); return []; } } return [{ ...x, args: x.args.map((n) => to.get(n) ?? n) }]; }); };
  const same = (x, y) => x.length === y.length && x.every((a, i) => a.op === y[i].op && (a.temp ?? -1) === (y[i].temp ?? -1) && a.args.length === y[i].args.length && a.args.every((n, j) => Math.abs(n - y[i].args[j]) <= 1e-12 * Math.max(1, Math.abs(n))));
  return {
    check(name, c, q, calls) {
      const cmd = table.get(name); if (!cmd || calls.some((x) => x.op === undefined)) return;
      const args = translate(cmd, COMMANDS[name], c, q); if (!args) return;
      if (name === "Angle") for (const k of v(c, COMMANDS[name]).two ? ["start1", "end1", "start2", "end2"] : ["first", "second"]) delete args[k];
      if (name === "WireCut" && !c.v?.drop) delete args.remove;
      // (a font is handed to the module beside the question, not in it)
      let font = 0; if (cmd.params.some((p) => p.kind === "B") && c.v?.font) { const b = new Uint8Array(c.v.font.bytes); font = m._malloc(b.length) >>> 0; m.HEAPU8.set(b, font); m._geonel_font(font, b.length); }
      let r = hand(name, JSON.stringify(args)); if (r.ok && c.beside) r.calls = unmade(c, r.calls); if (font) { m._geonel_font(0, 0); m._free(font); }
      // (a test that asks for what is not there: the engine refuses it on the page, the table says so before)
      if (!r.ok && /a shape that is there|no such (edge|face)/.test(r.why)) return;
      seen.add(name);
      // (a test may tell another side of a sheet than its own: then the side is an argument too)
      if (args.face && r.ok && !same(calls, r.calls)) { args.face.normal = q.face.n; r = hand(name, JSON.stringify(args)); ++sided; }
      // (a question with a number that is none is refused by the engine: nothing to hold against)
      if (calls.some((x) => x.args.some((n) => !Number.isFinite(n)))) return;
      ok(r.ok && same(calls, r.calls), `the table asks another question for ${name} ${JSON.stringify(args).slice(0, 200)}: ${JSON.stringify(r).slice(0, 300)} in the place of ${JSON.stringify(calls).slice(0, 300)}`);
    },
    // every command of the table that a test runs has been held against it; which of the CAD are not in the table yet
    report() {
      const absent = [...table.keys()].filter((n) => !seen.has(n)); ok(!absent.length, `in the table and never compared: ${absent.join(", ")}`);
      m._geonel_cad_left_out(); const out = JSON.parse(text()), lost = Object.keys(COMMANDS).filter((n) => !table.has(n) && !out[n]);
      ok(!lost.length, `in app/commands.js and neither in the table nor left out with a reason: ${lost.join(", ")}`);
      console.log(`commands: ${table.size} in the table, ${seen.size} held against app/commands.js, ${Object.keys(out).length} left out`);
      if (sided) console.log(`  with the side of a face told: ${sided}`);
      for (const k of left.keys()) console.log(`  not compared (no argument for it yet): ${k}`);
    },
  };
}
