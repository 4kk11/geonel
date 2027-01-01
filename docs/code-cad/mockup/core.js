// core.js - the model is a text. readModel(text): what it says, never run as a program (rows: one for every step of the list; consts: the dimensions; parts).
// workshop(cad): geonel makes what was read, only what is new. Edit: an act of the screen as the smallest change of the text.
// `acorn` stands before this file (build.mjs). Both the page and its worker have it.
class Stop extends Error { constructor(node, why, kind = "") { super(why); this.node = node; this.kind = kind; } }
class Step {} class Part {} class Handle {}
const FACES = { box: ["bottom", "top", "front", "right", "back", "left"], cylinder: ["bottom", "top", "side"], sphere: ["side"] }, MATH = new Set(["sin", "cos", "tan", "sqrt", "abs", "min", "max", "round", "floor", "ceil", "hypot"]);
const ON_PART = new Set(["add", "cut", "common", "fillet", "chamfer", "move"]), BOTH = new Set(["add", "cut", "common"]);
const keys = new Map(), keyOf = (s) => { if (!keys.has(s)) keys.set(s, keys.size + 1); return keys.get(s); };
const parseText = (text) => acorn.parse(text, { ecmaVersion: 2022, sourceType: "module" });

function readModel(text) {
  const out = { rows: [], consts: [], parts: [], steps: [], syntax: null, ast: null }, seen = new Map(); let n = 0, row = null;
  try { out.ast = parseText(text); } catch (e) { out.syntax = { at: e.pos ?? 0, why: "書き方が途中です" }; return out; }
  const step = (op, args, on, node) => { const k = keyOf(JSON.stringify([op, args, on.map((x) => x.key)], (_, v) => (v instanceof Step ? v.key : v))), again = seen.get(k) ?? 0; seen.set(k, again + 1); const s = Object.assign(new Step(), { op, args, on, node, key: again ? keyOf(`${k}/${again}`) : k, row: row.id, nth: row.steps.length }); row.steps.push(s); out.steps.push(s); return s; };
  const ev = (x, sc) => {
    if (++n > 2e5) throw new Stop(x, "繰り返しが長すぎます"); const stop = (w) => { throw new Stop(x, w); };
    switch (x.type) {
      case "Literal": return ["number", "string", "boolean"].includes(typeof x.value) ? x.value : stop("ここには書けない値です");
      case "Identifier": for (let s = sc; s; s = s.up) if (x.name in s.v) return s.v[x.name] ?? stop(`${x.name} を作れていません`); return stop(`${x.name} がありません`);
      case "UnaryExpression": { const a = ev(x.argument, sc); return x.operator === "-" ? -a : x.operator === "!" ? !a : stop("読めない書き方です"); }
      case "BinaryExpression": { const a = ev(x.left, sc), b = ev(x.right, sc); if (typeof a !== "number" || typeof b !== "number") stop("数字どうしの計算だけ書けます"); switch (x.operator) { case "+": return a + b; case "-": return a - b; case "*": return a * b; case "/": return a / b; case "%": return a % b; case "<": return a < b; case "<=": return a <= b; case ">": return a > b; case ">=": return a >= b; case "===": return a === b; } return stop("読めない書き方です"); }
      case "ArrayExpression": return x.elements.map((e) => (e ? ev(e, sc) : stop("読めない書き方です")));
      case "ObjectExpression": return Object.fromEntries(x.properties.map((p) => (p.type === "Property" && !p.computed && !p.method && p.kind === "init" ? [p.key.name ?? p.key.value, ev(p.value, sc)] : stop("読めない書き方です"))));
      case "MemberExpression": { if (x.computed) stop("読めない書き方です"); const o = ev(x.object, sc), p = x.property.name, s = o instanceof Part ? o.base : o instanceof Handle ? o.of : o; if (s instanceof Step && (FACES[s.op] ?? ["face"]).includes(p)) return { of: s, face: p }; return stop(`${p} という面はありません`); }
      case "CallExpression": { const c = x.callee; if (x.arguments.some((a) => a.type === "SpreadElement")) stop("読めない書き方です");
        if (c.type === "MemberExpression") { const m = c.property.name; if (c.computed) stop("読めない書き方です"); if (c.object.type === "Identifier" && c.object.name === "Math") return MATH.has(m) ? Math[m](...x.arguments.map((a) => ev(a, sc))) : stop(`Math.${m} は使えません`);
          const o = ev(c.object, sc); if (!(o instanceof Part) || !ON_PART.has(m)) stop(`${m} という手順はありません`); if (o.used) stop("ほかの物に使った後です"); const a = x.arguments.map((q) => ev(q, sc)), off = !!a[1]?.off; row.on ??= o.name;
          if (BOTH.has(m)) { const t = a[0], tool = t instanceof Part ? t.now : t; if (!(tool instanceof Step)) stop("相手の形が要ります"); if (t === o) stop("自分自身は相手にできません"); if (t.used) stop("相手は、もうほかの物に使っています"); const s = step(m, {}, [o.now, tool], x); s.off = off; if (!off) { o.now = s; if (t instanceof Part) t.used = true; } return Object.assign(new Handle(), { of: t instanceof Part ? t.base : t }); }
          if (m === "move") { if (!Array.isArray(a[0]) || a[0].length !== 3) stop("動かす量は [x, y, z] です"); const s = step(m, { by: a[0] }, [o.now], x); s.off = off; if (!off) o.now = s; return o; }
          const { off: _, ...rest } = a[1] ?? {}, s = step(m, { edges: Array.isArray(a[0]) ? a[0] : [a[0]], ...rest }, [o.now], x); s.off = off; if (!off) o.now = s; return Object.assign(new Handle(), { of: s }); }
        const f = c.name, a = x.arguments.map((q) => ev(q, sc));
        if (Object.hasOwn(FACES, f)) { for (const k of ["width", "depth", "height", "radius"]) if (k in (a[0] ?? {}) && !(a[0][k] > 0)) stop("大きさは 0 より大きい数です"); return step(f, a[0] ?? {}, [], x); }
        if (f === "part") { if (!(a[0] instanceof Step)) stop("part( ) には形が要ります"); return Object.assign(new Part(), { base: a[0], now: a[0] }); }
        if (f === "edge") return a[0]?.near && !a[0].of ? { near: a[0].near, node: x } : a[0]?.of && a[1]?.of ? { a: a[0], b: a[1], ...a[2], node: x } : stop("edge( ) には面が 2 枚要ります"); return stop(`${f ?? "これ"} は使えません`); } }
    return stop("読めない書き方です"); };
  const top = { v: Object.create(null), up: null };
  const run = (l, sc) => { for (const d0 of l) { const d = d0.type === "ExportNamedDeclaration" ? d0.declaration : d0; if (d0.type === "ImportDeclaration" || d.type === "EmptyStatement") continue;
    if (d?.type === "VariableDeclaration" && d.kind === "const") for (const q of d.declarations) { if (q.id.type !== "Identifier") throw new Stop(q, "読めない書き方です"); if (sc === top) { row.var = q.id.name; sc.v[q.id.name] = undefined; } const v = ev(q.init, sc); sc.v[q.id.name] = v; if (v instanceof Part && !v.name) { v.name = q.id.name; v.row = row.id; out.parts.push(v); } if (sc === top && typeof v === "number") row.number = { name: q.id.name, value: v, node: q.init }; }
    else if (d?.type === "ExpressionStatement") ev(d.expression, sc); else if (d?.type === "BlockStatement") run(d.body, { v: Object.create(null), up: sc });
    else if (d?.type === "IfStatement") { if (ev(d.test, sc)) run([d.consequent], sc); else if (d.alternate) run([d.alternate], sc); }
    else if (d?.type === "ForStatement" && d.init?.kind === "let" && d.test && d.update?.type === "UpdateExpression" && d.update.operator === "++") { row.loop = true; const q = d.init.declarations[0], k = q.id.name; for (let i = ev(q.init, sc); ; ++i) { const s = { v: Object.assign(Object.create(null), { [k]: i }), up: sc }; if (!ev(d.test, s)) break; if (++n > 2e5) throw new Stop(d, "繰り返しが長すぎます"); run([d.body], s); } }
    else throw new Stop(d0, "読めない書き方です"); } };
  // a statement that cannot be read stands alone: the others go on
  for (const s of out.ast.body) { if (s.type === "ImportDeclaration") continue; const eol = text.indexOf("\n", s.end), tail = text.slice(s.end, eol < 0 ? text.length : eol).match(/^\s*\/\/\s*(.*?)\s*$/); row = { id: out.rows.length, start: s.start, end: s.end, stmt: s, title: tail?.[1] ?? "", steps: [], error: null }; try { run([s], top); } catch (e) { if (!(e instanceof Stop)) throw e; row.error = { why: e.message, kind: e.kind, node: e.node }; } if (row.number) out.consts.push({ ...row.number, title: row.title, start: row.start, end: row.end }); if (row.steps.length || row.error) out.rows.push(row); }
  out.top = top.v; return out; }

// the edges between two faces; `end`: that come to a third one; `near`: the one by a point. a, b, end: (face number) => is it that one
function pickEdges(edges, { a, b, end, near }) {
  let l = a ? edges.filter((e) => (a(e.f0) && b(e.f1)) || (b(e.f0) && a(e.f1))) : edges;
  if (end && l.length > 1) { const at = edges.filter((e) => end(e.f0) || end(e.f1)).flatMap((e) => [e.begin, e.end]); l = l.filter((e) => at.some((p) => [e.begin, e.end].some((q) => Math.hypot(q[0] - p[0], q[1] - p[1], q[2] - p[2]) < 1e-5))); }
  if (near && l.length > 1) { const d = (e) => Math.hypot(...e.middle.map((x, i) => x - near[i])); l = [l.reduce((p, q) => (d(q) < d(p) ? q : p))]; }
  return l; }

function workshop(C) {
  const had = new Map(), born = new Map(), looks = new Map(); let ran = 0, uses = new Set();
  const look = (sh) => { if (!looks.has(sh)) looks.set(sh, { faces: sh.faces(), edges: null }); return looks.get(sh); }, edgesOf = (sh) => (look(sh).edges ??= sh.edges());
  const origin = (sh) => look(sh).faces.map((f) => { const b = born.get(Math.floor(f.name / 1000)); return b ? { key: b.key, op: b.op, k: f.name % 1000 } : null; });
  const keep = (s, sh) => { const id = Math.max(...look(sh).faces.map((f) => Math.floor(f.name / 1000))); if (!born.has(id)) born.set(id, { key: s.key, op: s.op }); const r = { shape: sh, fail: null }; had.set(s.key, r); return r; };
  const is = (sh, w) => { if (!w) return null; const F = origin(sh), l = FACES[w.of.op]; return (i) => i >= 0 && F[i]?.key === w.of.key && (!l || l[F[i].k] === w.face); };
  const one = (r) => { if (!r.ok) throw new Stop(null, "この形は解けません", r.kind || "refused"); if (r.shapes.length !== 1) { const n = r.shapes.length; r.shapes.forEach((s) => s.delete()); throw new Stop(null, n ? `${n} 個に分かれてしまいます` : "何も残りません", "pieces"); } return r.shapes[0]; };
  function find(sh, q) { const l = pickEdges(edgesOf(sh), { a: is(sh, q.a), b: is(sh, q.b), end: is(sh, q.end), near: q.near }); if (!l.length) throw new Stop(q.node, "かける辺が見つかりません", "lost"); if (l.length > 1) throw new Stop(q.node, `1 本のはずの辺が ${l.length} 本あります`, "lost"); return l[0]; }
  // a step that cannot be done lets the thing through as it was, and says why: the steps after it go on
  async function make(s) { uses.add(s.key); if (had.has(s.key)) return had.get(s.key);
    if (!s.on.length) { ++ran; try { return keep(s, one(await C[s.op](s.args))); } catch (e) { const r = { shape: null, fail: say(e) }; had.set(s.key, r); return r; } }
    if (s.op === "cut" || s.op === "add") { const chain = []; let q = s; while (q.op === s.op && !had.has(q.key)) { chain.unshift(q); q = q.on[0]; } if (chain.length > 1) { const base = await make(q), tools = []; for (const c of chain) tools.push((await make(c.on[1])).shape); if (base.shape && tools.every(Boolean)) { ++ran; try { const sh = one(await both(s.op, base.shape, tools)); chain.forEach((c) => uses.add(c.key)); for (const c of chain.slice(0, -1)) uses.add(c.key); return keep(s, sh); } catch { /* one after the other tells which of them it is */ } } } }
    const a = (await make(s.on[0])).shape, b = s.on[1] ? (await make(s.on[1])).shape : null; if (!a || (s.on[1] && !b)) { const r = { shape: a, fail: { why: "元の形が作れていません", kind: "before" } }; had.set(s.key, r); return r; }
    ++ran; try { let r; if (BOTH.has(s.op)) r = await both(s.op, a, [b]); else if (s.op === "move") r = await C.move({ shapes: a, from: [0, 0, 0], to: s.args.by }); else { const l = s.args.edges.map((q) => find(a, q)).map((e) => ({ shape: a, edge: e.edge })); r = s.op === "fillet" ? await C.filletEdge({ edges: l, radius: s.args.radius }) : await C.chamferEdge({ edges: l, distance: s.args.distance }); } return keep(s, one(r)); } catch (e) { const r = { shape: a, fail: say(e) }; had.set(s.key, r); return r; } }
  const both = (op, a, l) => (op === "add" ? C.booleanUnion({ shapes: [a, ...l] }) : op === "cut" ? C.booleanDifference({ shapes: [a], tools: l }) : C.booleanIntersection({ shapes: [a, ...l] }));
  const say = (e) => { if (e instanceof Stop) return { why: e.message, kind: e.kind, at: e.node ? [e.node.start, e.node.end] : null }; if (e instanceof TypeError) return { why: "値が合っていません", kind: "argument", more: e.message }; throw e; };
  const sweep = () => { if (had.size < 300) return; const live = new Set(); for (const [k, r] of had) if (uses.has(k)) live.add(r.shape); for (const [k, r] of had) if (!uses.has(k)) { had.delete(k); if (r.shape && !live.has(r.shape)) { live.add(r.shape); looks.delete(r.shape); r.shape.delete(); } } };
  const picture = (sh) => { const m = sh.mesh(); return { p: m.positions, n: m.normals, t: m.triangles, tf: m.faces, l: m.lines, le: m.edges, v: m.corners, o: new Uint8Array(m.positions.length / 3) }; };
  async function parts(M) { const l = []; for (const p of M.parts) if (!p.used) { const r = await make(p.now); if (r.shape) l.push([p, r.shape]); } for (const s of M.steps) if (!s.off && !had.has(s.key) && s.on.length) uses.add(s.key); return l; }
  return {
    async make(text) { const t0 = performance.now(), M = readModel(text); if (M.syntax) return { ok: false, syntax: M.syntax }; ran = 0; uses = new Set(); const by = new Map(M.steps.map((s) => [s.key, s])), cutters = new Set(M.steps.filter((s) => s.op === "cut" && !s.off).map((s) => s.on[1].key)), bodies = [];
      for (const [p, sh] of await parts(M)) { const g = picture(sh), from = origin(sh).map((o) => { const s = o && by.get(o.key); return s ? { row: s.row, nth: s.nth, face: FACES[s.op]?.[o.k] ?? "face", role: s.op === "fillet" || s.op === "chamfer" ? 2 : cutters.has(s.key) ? 1 : 0 } : null; }); for (let i = 0; i < g.tf.length; ++i) for (let k = 0; k < 3; ++k) g.o[g.t[3 * i + k]] = from[g.tf[i]]?.role ?? 0; bodies.push({ name: p.name, volume: sh.volume, faces: sh.faceCount, from, edges: edgesOf(sh).map(({ edge, f0, f1, begin, middle, end, length, kind }) => ({ edge, f0, f1, begin, middle, end, length, kind })), g }); }
      const fails = M.steps.filter((s) => !s.off && had.get(s.key)?.fail).map((s) => ({ row: s.row, nth: s.nth, ...had.get(s.key).fail })); sweep(); return { ok: true, bodies, fails, ran, steps: M.steps.length, ms: performance.now() - t0 }; },
    async step(text) { uses = new Set(); const l = (await parts(readModel(text))).map((x) => x[1]); return l.length ? { ok: true, step: C.toStep(l) } : { ok: false, why: "書き出す立体がありません" }; },
    // what is more and what is less in b than in a, as shapes
    async compare(a, b) { uses = new Set(); const [A, B] = [[], []]; for (const [t, l] of [[a, A], [b, B]]) { const M = readModel(t); if (M.syntax) return { ok: false, why: M.syntax.why }; for (const [, sh] of await parts(M)) l.push(sh); } const less = async (x, y) => { if (!x.length) return []; if (!y.length) return x.map((s) => [s, false]); const r = await C.booleanDifference({ shapes: x, tools: y }); if (!r.ok) { if (r.kind === "empty" || /empty|nothing/i.test(r.why)) return []; throw new Stop(null, "2 つの形を比べられませんでした", r.kind); } return r.shapes.map((s) => [s, true]); };
      try { const more = await less(B, A), gone = await less(A, B), vol = (l) => l.reduce((s, x) => s + x.volume, 0), same = more.length && B.length && A.length ? await less(B, more.map((x) => x[0])) : B.map((s) => [s, false]); const va = vol(A), vb = vol(B), v1 = vol(more.map((x) => x[0])), v2 = vol(gone.map((x) => x[0])), r = { ok: Math.abs(vb - va - (v1 - v2)) <= 1e-6 * Math.max(va, vb, 1), why: "増えた分と減った分が、体積の差と合いませんでした", more: more.map((x) => picture(x[0])), gone: gone.map((x) => picture(x[0])), same: same.map((x) => picture(x[0])), v1, v2 }; for (const [s, mine] of [...more, ...gone, ...same]) if (mine) s.delete(); return r; } catch (e) { if (e instanceof Stop) return { ok: false, why: e.message }; throw e; } },
    had }; }

// ---- an act of the screen, back in the text. Each gives the new text, or {why}: then nothing is changed
const figure = (x) => String(+(+x).toFixed(3)), isNumber = (x) => x?.type === "Literal" && typeof x.value === "number" || x?.type === "UnaryExpression" && x.operator === "-" && isNumber(x.argument);
const Edit = {
  // the value of a step: where it stands. path: ["radius"] or ["center", 0]
  node(step, path) { let x = step.node.arguments.find((a) => a.type === "ObjectExpression" && a.properties.some((p) => p.key?.name === path[0])); if (step.op === "move") { x = step.node.arguments[0]; return x?.type === "ArrayExpression" ? x.elements[path[1]] : null; } const p = x?.properties.find((q) => q.key.name === path[0]); if (!p) return null; if (path.length < 2) return Object.assign(Object.create(p.value), { short: p.shorthand ? path[0] : null }); return p.value.type === "ArrayExpression" ? p.value.elements[path[1]] : null; },
  // what stands behind it: a figure, a dimension with a name, or something worked out
  source(M, x) { if (!x) return { kind: "none" }; if (isNumber(x)) return { kind: "figure", at: x }; if (x.type === "Identifier") { const c = M.consts.find((q) => q.name === x.name); if (c) return isNumber(c.node) ? { kind: "const", at: c.node, name: c.name, title: c.title || c.name } : { kind: "sum" }; } return { kind: "sum" }; },
  put: (text, x, t) => text.slice(0, x.start) + t + text.slice(x.end),
  set(text, M, step, path, v) { const x = Edit.node(step, path), s = Edit.source(M, x); if (!s.at) return { why: s.kind === "sum" ? "この値は計算で決まっています" : "この値は書かれていません" }; return { text: Edit.put(text, s.at, figure(v)), via: s }; },
  fix(text, step, path, v) { const x = Edit.node(step, path); return Edit.put(text, x, (x.short ? `${x.short}: ` : "") + figure(v)); },
  append: (text, line) => `${text.replace(/\s*$/, "")}\n${line}\n`,
  line(text, r) { const a = text.lastIndexOf("\n", r.start - 1) + 1, b = text.indexOf("\n", r.end); return [a, b < 0 ? text.length : b + 1]; },
  drop(text, rows) { for (const r of [...rows].sort((a, b) => b.start - a.start)) { const [a, b] = Edit.line(text, r); text = text.slice(0, a) + text.slice(b); } return text; },
  title(text, r, t) { const eol = text.indexOf("\n", r.end), e = eol < 0 ? text.length : eol; return text.slice(0, r.end) + (t ? ` // ${t.replace(/[\r\n]+/g, " ")}` : "") + text.slice(e); },
  off(text, step, on) { const a = step.node.arguments, o = a.length > 1 && a.at(-1).type === "ObjectExpression" ? a.at(-1) : null, p = o?.properties.find((q) => q.key.name === "off"); if (on) { if (!p) return text; const i = o.properties.indexOf(p), prev = o.properties[i - 1], next = o.properties[i + 1]; if (prev) return text.slice(0, prev.end) + text.slice(p.end); if (next) return text.slice(0, p.start) + text.slice(next.start); return text.slice(0, a.at(-2).end) + text.slice(o.end); } if (o) { const q = o.properties.at(-1); return text.slice(0, q.end) + ", off: true" + text.slice(q.end); } return text.slice(0, a[0].end) + ", { off: true }" + text.slice(a[0].end); },
  names(x, out = new Set()) { if (!x || typeof x !== "object") return out; if (Array.isArray(x)) { for (const q of x) Edit.names(q, out); return out; } if (x.type === "Identifier") out.add(x.name); if (x.type === "MemberExpression") return Edit.names(x.object, out); if (x.type === "Property") return Edit.names(x.value, out); for (const k in x) if (k !== "type" && k !== "start" && k !== "end") Edit.names(x[k], out); return out; },
  // the rows that stand on this one. must: they make no sense without it (the thing itself, or the other of a union); lost: they only point at a face of it
  // the graph of the steps. What a step stands on: the steps whose names it uses. An `add` has no name of its own, but the faces it brings in are its: box1.fillet(edge(cylinder1.side, ..)) stands on box1.add(cylinder1) too
  toolOf(q) { const x = q.stmt.type === "ExpressionStatement" ? q.stmt.expression : q.stmt.declarations?.[0]?.init; return x?.type === "CallExpression" && x.callee.type === "MemberExpression" && BOTH.has(x.callee.property.name) && x.arguments[0]?.type === "Identifier" ? x.arguments[0].name : null; },
  brought(M, t, out = new Set()) { if (!t || out.has(t)) return out; out.add(t); for (const q of M.rows) if (q.on === t) { if (q.var) out.add(q.var); Edit.brought(M, Edit.toolOf(q), out); } return out; },
  on(M, names, before) { return M.rows.filter((g) => { if (g.start >= before) return false; if (g.var && names.has(g.var)) return true; const t = Edit.toolOf(g); return t && names.has(g.on) && [...Edit.brought(M, t)].some((n) => names.has(n)); }); },
  parents(M, q) { return Edit.on(M, Edit.names(q.stmt), q.start); },
  // the edges of a rounding when they are a list: each stands on its own steps, and the rounding lives as long as one of them does
  several(q) { const x = q.stmt.type === "ExpressionStatement" ? q.stmt.expression : q.stmt.declarations?.[0]?.init, l = x?.type === "CallExpression" && x.callee.type === "MemberExpression" && ["fillet", "chamfer"].includes(x.callee.property.name) && x.arguments[0]?.type === "ArrayExpression" ? x.arguments[0] : null; return l && l.elements.length > 1 && l.elements.every(Boolean) ? { list: l, each: l.elements, body: Edit.names([x.callee, ...x.arguments.slice(1)]) } : null; },
  // the steps it cannot be without
  needs(M, q) { const v = Edit.several(q); if (!v) return Edit.parents(M, q); const per = v.each.map((e) => Edit.on(M, new Set([...v.body, ...Edit.names(e)]), q.start)); return per[0].filter((g) => per.every((l) => l.includes(g))); },
  // what goes with a step: gone, the steps that use it to the very end; less, the roundings that only lose some of their edges
  after(M, r) { const all = new Set([r]), less = []; for (const q of M.rows) { if (q === r || !Edit.parents(M, q).some((g) => all.has(g))) continue; const v = Edit.several(q), out = v?.each.filter((e) => Edit.on(M, new Set([...v.body, ...Edit.names(e)]), q.start).some((g) => all.has(g))); if (!v || out.length === v.each.length) all.add(q); else less.push({ row: q, out }); } all.delete(r); return { gone: [...all], less }; },
  wipe(text, M, r) { const { gone, less } = Edit.after(M, r), cut = (a, b) => (text = text.slice(0, a) + text.slice(b));
    for (const x of [...[r, ...gone].map((row) => ({ row })), ...less].sort((a, b) => b.row.start - a.row.start)) { if (!x.out) { text = Edit.drop(text, [x.row]); continue; } const { list, each } = Edit.several(x.row), left = each.filter((e) => !x.out.includes(e)); if (left.length === 1) { text = Edit.put(text, list, text.slice(left[0].start, left[0].end)); continue; }
      for (let i = each.length - 1; i >= 0; --i) if (x.out.includes(each[i])) { const last = !each.slice(i + 1).some((e) => left.includes(e)); last ? cut(each[i - 1].end, each[i].end) : cut(each[i].start, each[i + 1].start); } }
    return text; },
  // the graph as a tree: a part and the step that puts it into another are one node, and a step hangs on the deepest of those it cannot be without. also: what else it stands on, on another branch
  tree(M) { const node = new Map(), roots = []; for (const q of M.rows) { const t = Edit.toolOf(q), p = t && !q.steps.some((s) => s.off) && !q.loop ? node.get(M.rows.find((r) => r.var === t)) : null; if (p && !p.by && !p.up) { p.by = q; node.set(q, p); } else node.set(q, { row: q, by: null, up: null, kids: [], also: [] }); }
    const inside = (a, b) => { for (let x = b; x; x = x.up) if (x === a) return true; return false; };
    for (const n of new Set(node.values())) { const must = new Set([...Edit.needs(M, n.row), ...(n.by ? Edit.parents(M, n.by) : [])].map((r) => node.get(r))), on = [...new Set([...Edit.parents(M, n.row), ...(n.by ? Edit.parents(M, n.by) : [])].map((r) => node.get(r)))].filter((x) => x !== n && !inside(n, x)).sort((a, b) => a.row.start - b.row.start); const deep = (x) => { let d = 0; for (let y = x; y.up; y = y.up) ++d; return d; }; n.up = on.filter((x) => must.has(x)).reduce((a, b) => (!a || deep(b) >= deep(a) ? b : a), null); n.also = on.filter((x) => !inside(x, n)); (n.up ? n.up.kids : roots).push(n); }
    return roots; },
  fresh(M, base) { let i = 1; const all = new Set(M.ast ? [...Edit.names(M.ast), ...Object.keys(M.top ?? {})] : []); while (all.has(base + i)) ++i; return base + i; } };
// how the code points at an edge that was pressed: its two faces; if that is not enough, a face at its end; else a point
function pointAt(M, body, edge) { const e = body.edges.find((x) => x.edge === edge), F = body.from, name = (i) => { const f = F[i], r = f && M.rows[f.row]; return r?.var && !r.loop && r.steps.length <= 2 ? `${r.var}.${f.face}` : null; }, is = (i) => (j) => j >= 0 && !!F[i] && F[j]?.row === F[i].row && F[j]?.nth === F[i].nth && F[j]?.face === F[i].face, near = `near: [${e.middle.map(figure).join(", ")}]`;
  const a = name(e.f0), b = name(e.f1); if (!a || !b) return { code: `edge({ ${near} })`, weak: true }; const q = { a: is(e.f0), b: is(e.f1) }; if (pickEdges(body.edges, q).length === 1) return { code: `edge(${a}, ${b})` };
  for (let i = 0; i < F.length; ++i) { if (i === e.f0 || i === e.f1 || !name(i)) continue; const l = pickEdges(body.edges, { ...q, end: is(i) }); if (l.length === 1 && l[0] === e) return { code: `edge(${a}, ${b}, { end: ${name(i)} })` }; } return { code: `edge(${a}, ${b}, { ${near} })`, weak: true }; }
