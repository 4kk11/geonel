// geonel_code.mjs - a model that is a text. readModel(text): what it says, read and never run as a program.
// workshop(cad): geonel makes what was read, and only what is new. Edit: an act of a screen as the smallest change of the text.
// The package gives it as "geonel/reader"; the words a model is written with are "geonel/code" (code.d.ts). Notes: docs/code-cad/DESIGN.md.
import { parse, Stop } from "./geonel_code_parse.mjs";

// what is said when something cannot be read or made: English, Japanese. {0}, {1}: the words put in
const SAY = {
  unfinished: ["this is not finished", "書き方が途中です"], expected: ["{0} is expected here", "ここには {0} が要ります"], notRead: ["a model is not written like this", "読めない書き方です"], number: ["this number cannot be read", "読めない数字です"],
  word: ["{0} cannot be used as a name", "{0} は名前に使えません"], deep: ["this is nested too deeply", "入れ子が深すぎます"], typed: ["types are not written in a model", "型は書けません"], block: ["a const needs { } around it here", "ここの const は { } で囲んでください"],
  loop: ["a loop is written for (let i = 0; i < 8; i++) or for (const p of [...])", "繰り返しは for (let i = 0; i < 8; i++) か for (const p of [...]) と書きます"], exported: ["export stands before const", "export は const の前だけに書けます"], twice: ["{0} is there twice", "{0} が 2 つあります"], changed: ["a name keeps its value: nothing is written over", "一度決めた名前は書き換えられません"],
  long: ["this goes on for too long", "繰り返しが長すぎます"], value: ["this value cannot be used here", "ここには書けない値です"], missing: ["{0} is not there", "{0} がありません"], unmade: ["{0} could not be made", "{0} を作れていません"], import: ["{0} is not among the words of geonel/code", "{0} は geonel/code にありません"],
  figures: ["numbers are expected", "数字どうしの計算だけ書けます"], truth: ["true or false is expected, such as a < b", "a < b のような、はい・いいえで決まる式が要ります"], infinite: ["this does not come to a number", "数字になりません"], math: ["Math.{0} cannot be used", "Math.{0} は使えません"],
  face: ["there is no face {0}", "{0} という面はありません"], step: ["{0} is not a step", "{0} という手順はありません"], spent: ["this was used for another thing before", "ほかの物に使った後です"], other: ["another shape is expected", "相手の形が要ります"], itself: ["a thing cannot be its own tool", "自分自身は相手にできません"],
  outline: ["an outline is [[x, y], [x, y], ...], three corners or more", "輪郭は [[x, y], [x, y], ...] と、3 つ以上の角で書きます"], up: ["{0} is a direction [x, y, z]", "{0} は向き [x, y, z] です"],
  flat: ["a shape can only stand on a flat face of a box, a cylinder or an extrusion", "載せられるのは、箱・円柱・押し出しの平らな面だけです"], way: ["only one of on, into and up can be given", "on・into・up は、どれか 1 つだけ書けます"], offset: ["offset is a number, and needs on or into", "offset は数字で、on か into と一緒に書きます"],
  by: ["a move is [x, y, z]", "動かす量は [x, y, z] です"], size: ["{0} is a number above 0", "{0} は 0 より大きい数です"], point: ["{0} is [x, y, z]", "{0} は [x, y, z] です"], option: ["there is no {0} here", "{0} という指定はありません"], needs: ["{0} is missing", "{0} が要ります"], yes: ["{0} is true or false", "{0} は true か false です"], count: ["{0} is a whole number above 0", "{0} は 1 以上の整数です"],
  bring: ["{0} has to be imported from geonel/code", "{0} を geonel/code から import してください"],
  part: ["part( ) needs a shape", "part( ) には形が要ります"], edge: ["edge( ) needs two faces", "edge( ) には面が 2 枚要ります"], edges: ["edge( ) is expected here", "ここには edge( ) が要ります"], faces: ["a face is expected here, such as plate.top", "ここには plate.top のような面が要ります"], call: ["{0} cannot be used", "{0} は使えません"], many: ["only one thing goes in here", "ここに入るのは 1 つだけです"],
  file: ["{0} is not found", "{0} が見つかりません"], from: ["a model imports from geonel/code or from ./another.ts", "import できるのは geonel/code か ./ほか.ts だけです"], round: ["{0} imports itself", "{0} が自分自身を読み込んでいます"], within: ["{0}, line {1}: {2}", "{0} の {1} 行目: {2}"],
  refused: ["geonel cannot make this shape", "この形は解けません"], pieces: ["it falls into {0} pieces", "{0} 個に分かれてしまいます"], nothing: ["nothing is left", "何も残りません"], noEdge: ["the edge is not there", "かける辺が見つかりません"], edgeCount: ["{1} edge(s) where {0} was meant", "{0} 本のはずの辺が {1} 本あります"], noFace: ["the face is not there", "その面が見つかりません"],
  before: ["what it stands on could not be made", "元の形が作れていません"], argument: ["a value does not fit", "値が合っていません"], noSolid: ["there is no solid to write", "書き出す立体がありません"], compare: ["the two shapes could not be compared", "2 つの形を比べられませんでした"], unequal: ["what is more and what is less do not add up to the difference", "増えた分と減った分が、体積の差と合いませんでした"], stopped: ["geonel stopped and was started anew", "geonel が止まったので、起動し直しました"] };
const sayer = (lang) => (code, ...w) => (SAY[code]?.[lang === "ja" ? 1 : 0] ?? code).replace(/\{(\d)\}/g, (_, i) => w[i]);
const LANG = "en";

class Step {} class Part {} class Handle {} class Face {} class Edge {}
// the faces of a shape as it is made, in geonel's order; what may be said of it, and how
const FACES = { box: ["bottom", "top", "front", "right", "back", "left"], cylinder: ["bottom", "top", "side"], sphere: ["side"] };
// those of an extrusion: one for each line of its outline, then the two ends. n: how many lines
const faceName = (op, k, n = 0) => (op === "extrude" ? (k < n ? `sides[${k}]` : ["bottom", "top"][k - n]) : FACES[op]?.[k]) ?? "face";
// how a shape stands that points to `up`: its width runs level, its depth is what is left (on an upright face: upwards). On the floor: as the axes are
function frame(up) { const l = Math.hypot(...up), z = up.map((v) => v / l + 0), flat = Math.hypot(z[0], z[1]), x = flat < 1e-9 ? [1, 0, 0] : [-z[1] / flat + 0, z[0] / flat + 0, 0]; return { x, y: [z[1] * x[2] - z[2] * x[1] + 0, z[2] * x[0] - z[0] * x[2] + 0, z[0] * x[1] - z[1] * x[0] + 0], z }; }
const SHAPE = { extrude: { at: "point", height: "size!", up: "up" }, box: { corner: "point", width: "size", depth: "size", height: "size", up: "up" }, cylinder: { center: "point", radius: "size", height: "size", up: "up" }, sphere: { center: "point", radius: "size" } };
for (const k in SHAPE) Object.assign(SHAPE[k], { on: "face", into: "face", offset: "figure" });
const SIZES = { box: { width: 20, depth: 20, height: 15 }, cylinder: { radius: 8, height: 20 }, sphere: { radius: 10 }, extrude: {} }, AT = { box: "corner", extrude: "at", cylinder: "center", sphere: "center" }, dot3 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], along = (p, v, t) => p.map((c, i) => c + v[i] * t);
// a flat face of a shape as it was made, from its sizes alone: {p, n: the way out}. null: a bent one
function planeOf(s, face) { const a = { ...SIZES[s.op], ...s.args }, p = a[AT[s.op]] ?? [0, 0, 0], { x, y, z } = frame(a.up ?? [0, 0, 1]), neg = (v) => v.map((c) => -c + 0); if (!SIZES[s.op] || s.op === "sphere") return null;
  if (face === "top") return { p: along(p, z, a.height), n: z }; if (face === "bottom") return { p, n: neg(z) }; if (s.op === "box") return { left: { p, n: neg(x) }, right: { p: along(p, x, a.width), n: x }, front: { p, n: neg(y) }, back: { p: along(p, y, a.depth), n: y } }[face];
  const k = /^sides\[(\d+)\]$/.exec(face)?.[1]; if (k === undefined) return null; const l = a.points, q = l[+k], r = l[(+k + 1) % l.length], turn = Math.sign(l.reduce((t, c, i) => t + c[0] * l[(i + 1) % l.length][1] - c[1] * l[(i + 1) % l.length][0], 0)), h = Math.hypot(r[0] - q[0], r[1] - q[1]); if (!turn || !h) return null; const u = (turn * (r[1] - q[1])) / h, v = (-turn * (r[0] - q[0])) / h; return { p: along(along(p, x, q[0]), y, q[1]), n: x.map((c, i) => c * u + y[i] * v + 0) }; }
// corners that hold all of a shape
function cornersOf(s) { const a = { ...SIZES[s.op], ...s.args }, p = a[AT[s.op]] ?? [0, 0, 0], { x, y, z } = frame(a.up ?? [0, 0, 1]), r = a.radius, flat = s.op === "box" ? [[0, 0], [a.width, 0], [0, a.depth], [a.width, a.depth]] : s.op === "extrude" ? a.points : [[-r, -r], [r, -r], [-r, r], [r, r]]; return (s.op === "sphere" ? [-r, r] : [0, a.height]).flatMap((h) => flat.map(([u, v]) => along(along(along(p, x, u), y, v), z, h))); }
const ON_PART = { add: {}, cut: {}, common: {}, fillet: { radius: "size!" }, chamfer: { distance: "size!" }, shell: { thickness: "size!" }, move: {} }, BOTH = new Set(["add", "cut", "common"]), POINTED = { end: "face", near: "point", count: "count" };
const WORDS = new Set([...Object.keys(SHAPE), "part", "edge", "edges"]), MATH = new Set(["sin", "cos", "tan", "asin", "acos", "atan", "atan2", "sqrt", "abs", "min", "max", "round", "floor", "ceil", "hypot"]);
const keys = new Map(), keyOf = (s) => { if (!keys.has(s)) keys.set(s, keys.size + 1); return keys.get(s); };
const MOST = 2e5;  // what is worked out in one reading
const isFile = (s) => /^\.\.?\//.test(s);

// options.lang: "en" or "ja"; options.file: its name; options.files(from, path): {name, text} of a file it imports, or null
function readModel(text, options = {}) {
  const say = sayer(options.lang ?? LANG), out = { rows: [], consts: [], parts: [], steps: [], syntax: null, ast: null, top: null }, seen = new Map(), modules = new Map(), home = new WeakMap(), cornered = new Map(); let n = 0, row = null, file = options.file ?? "", placed = [];
  const wrong = (e) => ({ at: e.at?.start ?? 0, end: e.at?.end ?? 0, why: say(e.code, ...e.what), code: e.code });
  try { out.ast = parse(text); } catch (e) { if (!(e instanceof Stop)) throw e; out.syntax = wrong(e); return out; }
  // the key of a step: what it does and on what, not where it is written. The same said twice are two things
  const step = (op, args, on, node, off = false) => { const k = keyOf(JSON.stringify([op, args, on.map((x) => x.key)], (_, v) => (v instanceof Step ? v.key : v))), again = seen.get(k) ?? 0; seen.set(k, again + 1);
    const s = Object.assign(new Step(), { op, args, on, node, file, off, key: again ? keyOf(`${k}/${again}`) : k, row: row.id, nth: row.steps.length }); row.steps.push(s); out.steps.push(s); return s; };
  // where the body of a part (or of what a step gave back) is now, seen from where it was made. turned: it was cut out, so the way out of its faces is the other one
  const moved = (c) => { let by = [0, 0, 0], turned = false; const go = (p, was) => { by = by.map((v, i) => v + p.shift[i] - was[i]); if (p.used) { if (p.used.cut) turned = !turned; go(p.used.by, p.used.at); } else body = p; }; let body = null; if (c?.part) go(c.part, [0, 0, 0]); else if (c instanceof Part) go(c, [0, 0, 0]); else if (c?.in) { if (c.cut) turned = true; go(c.in, c.at); } return { by, turned, body }; };
  const corners = (s) => { if (!cornered.has(s)) cornered.set(s, cornersOf(s)); return cornered.get(s); }, grow = (b, l) => { for (const p of l) for (let i = 0; i < 3; ++i) { if (p[i] < b[i]) b[i] = p[i]; if (p[i] > b[i + 3]) b[i + 3] = p[i]; } return b; }, NONE = () => [Infinity, Infinity, Infinity, -Infinity, -Infinity, -Infinity];
  // a shape that stands on a face: its point comes down to the face, it points out of it (on) or into the body (into). It is worked out here, from the sizes: geonel gets a point and a direction like any other
  function stand(op, a, at, body) { const word = a.into ? "into" : a.on ? "on" : null, place = (k) => at.properties?.find((p) => p.key.name === k) ?? at; if (!word) { if (a.offset !== undefined) throw new Stop(place("offset"), "offset"); return [a, null]; } if ((a.on && a.into) || a.up) throw new Stop(place(a.up ? "up" : "on"), "way");
    const f = a[word], pl = planeOf(f.of, f.face); if (!pl) throw new Stop(place(word), "flat"); const w = moved(home.get(f)), n = w.turned ? pl.n.map((c) => -c + 0) : pl.n, o = pl.p.map((c, i) => c + w.by[i]), up = word === "on" ? n : n.map((c) => -c + 0), { on, into, offset = 0, ...r } = a, p = r[AT[op]] ?? [0, 0, 0], far = n.findIndex((c) => Math.abs(c) === 1);
    let q = far >= 0 ? p.map((c, i) => (i === far ? o[i] : c)) : along(p, n, dot3(o, n) - dot3(p, n)); if (offset) q = along(q, up, offset); r[AT[op]] = q; const through = word === "into" && op !== "sphere" && r.height === undefined;
    if (through) { const b = w.body?.box ?? grow(NONE(), corners(f.of)); let deep = 0; for (let i = 0; i < 8; ++i) deep = Math.max(deep, dot3([b[i & 1 ? 3 : 0], b[i & 2 ? 4 : 1], b[i & 4 ? 5 : 2]], up) - dot3(q, up)); r.height = deep + 1; }
    if (op !== "sphere" && !(up[2] === 1)) r.up = up; return [r, { word, face: f, offset, through, up }]; }
  const count = (x) => { if (++n > MOST) throw new Stop(x, "long"); };

  function ev(x, sc) { count(x); const stop = (...w) => { throw new Stop(x, ...w); }, num = (v, at = x) => { if (typeof v !== "number") throw new Stop(at, "figures"); if (!Number.isFinite(v)) throw new Stop(at, "infinite"); return v; }, truth = (q) => { const v = ev(q, sc); if (typeof v !== "boolean") throw new Stop(q, "truth"); return v; };
    switch (x.type) {
      case "Literal": return typeof x.value === "number" ? num(x.value) : x.value;
      case "Identifier": for (let s = sc; s; s = s.up) if (x.name in s.v) return s.v[x.name] ?? stop("unmade", x.name); return stop("missing", x.name);
      case "UnaryExpression": if (x.operator === "!") return !truth(x.argument); { const a = num(ev(x.argument, sc), x.argument); return x.operator === "-" ? -a : a; }
      case "LogicalExpression": return x.operator === "&&" ? truth(x.left) && truth(x.right) : truth(x.left) || truth(x.right);
      case "ConditionalExpression": return ev(truth(x.test) ? x.consequent : x.alternate, sc);
      case "BinaryExpression": { const a = num(ev(x.left, sc), x.left), b = num(ev(x.right, sc), x.right);
        switch (x.operator) { case "+": return num(a + b); case "-": return num(a - b); case "*": return num(a * b); case "/": return num(a / b); case "%": return num(a % b); case "**": return num(a ** b); case "<": return a < b; case "<=": return a <= b; case ">": return a > b; case ">=": return a >= b; case "===": return a === b; case "!==": return a !== b; } return stop("notRead"); }
      case "ArrayExpression": return x.elements.map((e) => ev(e, sc));
      case "ObjectExpression": return Object.fromEntries(x.properties.map((p) => [p.key.name ?? p.key.value, ev(p.value, sc)]));
      case "MemberExpression": { if (!x.computed && x.object.type === "Identifier" && x.object.name === "Math") return x.property.name === "PI" ? Math.PI : stop("math", x.property.name); const o = ev(x.object, sc);
        if (x.computed) { const i = ev(x.property, sc); if (!Array.isArray(o)) stop("notRead"); return Number.isInteger(i) && i >= 0 && i < o.length ? o[i] : stop("missing", typeof i === "number" ? i : "?"); }
        const face = (k) => { const q = Object.assign(new Face(), { of: s, face: k }); home.set(q, o); return q; }, p = x.property.name; if (Array.isArray(o) && p === "length") return o.length; const s = o instanceof Part ? o.base : o instanceof Handle ? o.of : o; if (s instanceof Step && s.op === "extrude") { const n = s.args.points.length, f = (k) => face(faceName("extrude", k, n)); if (p === "sides") return s.args.points.map((_, k) => f(k)); return p === "bottom" ? f(n) : p === "top" ? f(n + 1) : stop("face", p); } if (s instanceof Step && (FACES[s.op] ?? ["face"]).includes(p)) return face(p); return stop("face", p); }
      case "CallExpression": return call(x, sc); }
    return stop("notRead"); }

  // the last { } of a call: only what is known there, and each as it has to be
  function given(v, at, kinds, off = false) { if (v === undefined) v = {}; if (Object.prototype.toString.call(v) !== "[object Object]" || v instanceof Step || v instanceof Part || v instanceof Handle || v instanceof Face || v instanceof Edge) throw new Stop(at, "value"); const r = {};
    const place = (k) => at.properties?.find((p) => (p.key.name ?? p.key.value) === k) ?? at;
    for (const [k, q] of Object.entries(v)) { if (k === "off" && off) { if (typeof q !== "boolean") throw new Stop(place(k), "yes", k); continue; } const kind = Object.hasOwn(kinds, k) ? kinds[k] : null; if (!kind) throw new Stop(place(k), "option", k);
      if (kind.startsWith("size") && !(typeof q === "number" && q > 0)) throw new Stop(place(k), "size", k); if (kind === "count" && !(Number.isInteger(q) && q > 0)) throw new Stop(place(k), "count", k); if (kind === "point" && !(Array.isArray(q) && q.length === 3 && q.every((c) => typeof c === "number"))) throw new Stop(place(k), "point", k); if (kind === "up" && !(Array.isArray(q) && q.length === 3 && q.every((c) => typeof c === "number") && Math.hypot(...q) > 1e-9 && Math.hypot(...q) < 1e9)) throw new Stop(place(k), "up", k); if (kind === "figure" && typeof q !== "number") throw new Stop(place(k), "offset"); if (kind === "face" && !(q instanceof Face)) throw new Stop(place(k), "faces"); r[k] = q; }
    for (const k in kinds) if (kinds[k].endsWith("!") && !(k in r)) throw new Stop(at, "needs", k); return r; }

  function call(x, sc) { const c = x.callee, stop = (...w) => { throw new Stop(x, ...w); }, most = (m) => { if (x.arguments.length > m) throw new Stop(x.arguments[m], "many"); }, arg = (i) => x.arguments[i] ?? x;
    if (c.type === "MemberExpression" && !c.computed) { const m = c.property.name;
      if (c.object.type === "Identifier" && c.object.name === "Math") { if (!MATH.has(m)) stop("math", m); const v = Math[m](...x.arguments.map((a) => { const q = ev(a, sc); if (typeof q !== "number") throw new Stop(a, "figures"); return q; })); return Number.isFinite(v) ? v : stop("infinite"); }
      const o = ev(c.object, sc); if (!(o instanceof Part) || !Object.hasOwn(ON_PART, m)) stop("step", m); if (o.used) stop("spent"); most(2); const a = x.arguments.map((q) => ev(q, sc)), rest = given(a[1], arg(1), ON_PART[m], true), off = a[1]?.off === true; row.on ??= o.name;
      if (BOTH.has(m)) { const t = a[0], tool = t instanceof Part ? t.now : t; if (!(tool instanceof Step) || !Object.hasOwn(SHAPE, tool.op) && !(t instanceof Part)) stop("other"); if (t === o) stop("itself"); if (t.used) stop("spent"); const s = step(m, {}, [o.now, tool], x, off); const cut = m === "cut", was = { of: t instanceof Part ? t.base : t, in: o, at: [...o.shift], cut, part: t instanceof Part && !off ? t : null }; if (!off) { o.now = s; if (!cut) grow(o.box, t instanceof Part ? [t.box.slice(0, 3), t.box.slice(3)] : corners(t)); if (t instanceof Part) t.used = { by: o, at: [...o.shift], cut }; } return Object.assign(new Handle(), was); }
      if (m === "move") { const b = a[0]; if (!Array.isArray(b) || b.length !== 3 || !b.every((q) => typeof q === "number")) throw new Stop(arg(0), "by"); const s = step(m, { by: b }, [o.now], x, off); if (!off) { o.now = s; o.shift = along(o.shift, b, 1); o.box = o.box.map((c, i) => c + b[i % 3]); } return o; }
      const l = (Array.isArray(a[0]) ? a[0] : [a[0]]), shell = m === "shell"; if (!l.length || !l.every((q) => q instanceof (shell ? Face : Edge))) throw new Stop(arg(0), shell ? "faces" : "edges");
      const s = step(m, { [shell ? "faces" : "edges"]: shell ? l : l.map((q) => q.what), ...rest }, [o.now], x, off); s.places = l.map((q) => q.node ?? arg(0)); if (!off) o.now = s; return Object.assign(new Handle(), { of: s, in: o, at: [...o.shift], part: null }); }
    if (c.type !== "Identifier") stop("notRead"); let there = false; for (let s = sc; s && !there; s = s.up) there = c.name in s.v; if (!there) stop(WORDS.has(c.name) ? "bring" : "call", c.name); const f = ev(c, sc)?.word; if (!f) stop("call", c.name); const a = x.arguments.map((q) => ev(q, sc));
    if (f === "extrude") { most(2); const l = a[0]; if (!Array.isArray(l) || l.length < 3 || !l.every((q) => Array.isArray(q) && q.length === 2 && q.every((c) => typeof c === "number"))) throw new Stop(arg(0), "outline"); const [r, on] = stand(f, given(a[1], arg(1), a[1]?.into ? { ...SHAPE[f], height: "size" } : SHAPE[f]), arg(1)), s = step(f, { points: l, ...r }, [], x); s.stand = on; return s; }
    if (Object.hasOwn(SHAPE, f)) { most(1); const [r, on] = stand(f, given(a[0], arg(0), SHAPE[f]), arg(0)), s = step(f, r, [], x); s.stand = on; return s; }
    if (f === "part") { most(1); if (!(a[0] instanceof Step)) stop("part"); return Object.assign(new Part(), { base: a[0], now: a[0], shift: [0, 0, 0], box: grow(NONE(), corners(a[0])) }); }
    // edge: one, or as many as count says; edges: any number of them
    const faces = a.filter((q) => q instanceof Face).length, near = !faces && a[0]?.near; most(faces + 1); if (!near && !(faces === 2 && a[0] instanceof Face && a[1] instanceof Face)) stop("edge"); const q = given(a[faces], arg(faces), POINTED); return Object.assign(new Edge(), { node: x, what: { ...(faces ? { a: a[0], b: a[1] } : {}), ...q, ...(f === "edges" && !q.count ? { any: true } : {}) } }); }

  const scope = (l, up) => { const v = Object.create(null); for (const s of l) for (const d of (s.declaration ?? s).declarations ?? []) v[d.id.name] = undefined; return { v, up }; };
  const list = (x, sc) => { const l = ev(x, sc); if (!Array.isArray(l)) throw new Stop(x, "value"); return l; };
  function run(l, sc, main) { for (const d0 of l) { count(d0); const d = d0.type === "ExportNamedDeclaration" ? d0.declaration : d0;
    if (d.type === "ImportDeclaration") bring(d, sc); else if (d.type === "EmptyStatement") continue;
    else if (d.type === "VariableDeclaration") for (const q of d.declarations) { const name = q.id.name; if (main) row.var = name; const v = ev(q.init, sc); sc.v[name] = v; if (v instanceof Part && !v.name) { v.name = name; v.row = row.id; if (!sc.file) out.parts.push(v); } if (main && typeof v === "number") row.numbers.push({ name, value: v, node: q.init }); }
    else if (d.type === "ExpressionStatement") ev(d.expression, sc); else if (d.type === "BlockStatement") run(d.body, { ...scope(d.body, sc), file: sc.file });
    else if (d.type === "IfStatement") { const t = ev(d.test, sc); if (typeof t !== "boolean") throw new Stop(d.test, "truth"); if (t) run([d.consequent], sc); else if (d.alternate) run([d.alternate], sc); }
    else if (d.type === "ForOfStatement") { row.loop = true; const id = d.left.declarations[0].id; for (const v of list(d.right, sc)) { const s = { v: Object.create(null), up: sc, file: sc.file }; if (id.type === "Identifier") s.v[id.name] = v; else { if (!Array.isArray(v) || v.length < id.elements.length) throw new Stop(d.right, "value"); id.elements.forEach((e, i) => (s.v[e.name] = v[i])); } run([d.body], s); } }
    else if (d.type === "ForStatement") { row.loop = true; const q = d.init.declarations[0], k = q.id.name, num = (x, s) => { const v = ev(x, s); if (typeof v !== "number") throw new Stop(x, "figures"); return v; }, u = d.update;
      for (let i = num(q.init, sc); ;) { const s = { v: Object.assign(Object.create(null), { [k]: i }), up: sc, file: sc.file }, t = ev(d.test, s); if (typeof t !== "boolean") throw new Stop(d.test, "truth"); if (!t) break; run([d.body], s); i += (u.operator[0] === "-" ? -1 : 1) * (u.right ? num(u.right, s) : 1); } }
    else throw new Stop(d0, "notRead"); } }

  // names from geonel/code, or from another file: that is read once, and what it exports is the same thing everywhere
  function bring(d, sc) { const from = d.source.value; let has;
    if (from === "geonel/code") has = (n) => (WORDS.has(n) ? { word: n } : null);
    else { if (!isFile(from)) throw new Stop(d.source, "from"); const got = options.files?.(file, from); if (!got) throw new Stop(d.source, "file", from); let m = modules.get(got.name); if (m === 0 || got.name === options.file) throw new Stop(d.source, "round", from);
      if (!m) { modules.set(got.name, 0); const was = file; file = got.name; let ast; try { ast = parse(got.text); const top = { ...scope(ast.body, null), file: got.name }; run(ast.body, top); m = new Map(ast.body.filter((s) => s.type === "ExportNamedDeclaration").flatMap((s) => s.declaration.declarations).map((q) => [q.id.name, top.v[q.id.name]])); }
        catch (e) { if (!(e instanceof Stop)) throw e; modules.delete(got.name); if (e.code === "within") throw e; throw Object.assign(new Stop(d, "within", got.name, got.text.slice(0, e.at?.start ?? 0).split(/\r\n|[\n\r\u2028\u2029]/).length, say(e.code, ...e.what)), { inner: { file: got.name, at: e.at } }); } finally { file = was; } modules.set(got.name, m); }
      has = (n) => m.get(n); }
    for (const s of d.specifiers) { const v = has(s.imported.name); if (v === null || v === undefined) throw new Stop(s, from === "geonel/code" ? "import" : "missing", s.imported.name); sc.v[s.local.name] = v; if (v instanceof Part && !sc.file) { v.row = row.id; if (!placed.includes(v)) { placed.push(v); out.parts.push(v); } } } }

  // a statement that cannot be read stands alone: the others go on
  const top = { ...scope(out.ast.body, null), file: null };
  for (const s of out.ast.body) { const words = s.type === "ImportDeclaration" && s.source.value === "geonel/code", eol = text.indexOf("\n", s.end), tail = text.slice(s.end, eol < 0 ? text.length : eol).match(/^\s*\/\/\s*(.*?)\s*$/);
    row = { id: out.rows.length, start: s.start, end: s.end, stmt: s, title: tail?.[1] ?? "", steps: [], numbers: [], error: null };
    try { run([s], top, true); } catch (e) { if (!(e instanceof Stop)) throw e; row.error = { why: say(e.code, ...e.what), code: e.code, node: e.at, inner: e.inner ?? null }; }
    for (const q of row.numbers) out.consts.push({ ...q, title: row.numbers.length > 1 ? "" : row.title, start: row.start, end: row.end }); if (row.error || (row.steps.length && !words)) out.rows.push(row); }
  out.top = top.v; return out; }

// the edges between two faces; `end`: that come to a third one; `near`: the one by a point. a, b, end: (face number) => is it that one
function pickEdges(edges, { a, b, end, near }) {
  let l = a ? edges.filter((e) => (a(e.f0) && b(e.f1)) || (b(e.f0) && a(e.f1))) : edges;
  if (end && l.length > 1) { const at = edges.filter((e) => end(e.f0) || end(e.f1)).flatMap((e) => [e.begin, e.end]); l = l.filter((e) => at.some((p) => [e.begin, e.end].some((q) => Math.hypot(q[0] - p[0], q[1] - p[1], q[2] - p[2]) < 1e-5))); }
  if (near && l.length > 1) { const d = (e) => Math.hypot(...e.middle.map((x, i) => x - near[i])); l = [l.reduce((p, q) => (d(q) < d(p) ? q : p))]; }
  return l; }

// C: the commands of geonel (g.cad). What was made stays, by the key of its step: a text that changed asks geonel only for what is new
function workshop(C, { lang = LANG, files } = {}) {
  const say = sayer(lang), had = new Map(), born = new Map(), looks = new Map(); let ran = 0, uses = new Set(), not = new Map();
  class Gone extends Error {}  // the module stopped: no shape that was made is there any more
  const look = (sh) => { if (!looks.has(sh)) looks.set(sh, { faces: sh.faces(), edges: null }); return looks.get(sh); }, edgesOf = (sh) => (look(sh).edges ??= sh.edges().map((e) => ({ ...e, f0: e.faces[0] ?? -1, f1: e.faces[1] ?? -1 })));
  // of every face all its names: two that became one have both. (The inner side of a hollowed wall is another face: no step asks for it yet)
  const origin = (sh) => look(sh).faces.map((f) => f.from.flatMap((q) => { const b = q.offset ? null : born.get(q.shape); return b ? [{ key: b.key, op: b.op, n: b.n, k: q.face }] : []; }));
  // what became of a step: its shape, why it was not done, and all that was not done on the way to it (told each time: the steps before one that is there already are not looked at again).
  // clean: of the cuts (unions) one after another that end here none failed
  const note = (s, shape, fail, before, clean = !fail) => { const some = before.filter((r) => r.all.size), all = some.length === 1 && !fail ? some[0].all : new Map(some.flatMap((r) => [...r.all])); if (fail) all.set(s.key, fail); const r = { shape, fail, all, clean }; had.set(s.key, r); return r; };
  const bear = (s, sh) => born.set(sh.id, { key: s.key, op: s.op, n: s.args.points?.length });
  // a shape to start from. What points elsewhere, and every extrusion, is made on the floor first and then set in its place
  async function start(s) { const { up, points, at, ...a } = s.args; if (!up && !points) return one(await C[s.op](s.args)); const to = at ?? a.corner ?? a.center ?? [0, 0, 0]; delete a.corner; delete a.center; let sh;
    if (points) { const l = one(await C.polyline({ points: points.map((q) => [...q, 0]), closed: true })); try { sh = one(await C.extrudeCrv({ curves: l, ...a })); } finally { l.delete(); } if (sh.faceCount !== points.length + 2) { sh.delete(); throw new Stop(null, "outline"); } } else sh = one(await C[s.op](a));
    bear(s, sh); const f = up && frame(up), by = (v) => to.map((c, i) => c + v[i]); try { if (!f || (f.z[2] === 1 && !f.z[0] && !f.z[1])) return to.some(Boolean) ? one(await C.move({ shapes: sh, from: [0, 0, 0], to })) : sh; return one(await C.orient3Pt({ shapes: sh, from: [[0, 0, 0], [1, 0, 0], [0, 1, 0]], to: [to, by(f.x), by(f.y)] })); } finally { if (to.some(Boolean) || (f && f.z[2] !== 1)) sh.delete(); } }
  const keep = (s, sh, before, clean) => { bear(s, sh); return note(s, sh, null, before, clean); };
  const is = (sh, w) => { if (!w) return null; const F = origin(sh), all = !Object.hasOwn(SHAPE, w.of.op); return (i) => i >= 0 && F[i].some((o) => o.key === w.of.key && (all || faceName(o.op, o.k, o.n) === w.face)); };
  const one = (r) => { if (!r.ok) { if (r.kind === "internal") throw new Gone(); throw Object.assign(new Stop(null, r.kind === "empty" ? "nothing" : "refused"), { kind: r.kind || "refused", more: r.why }); } if (r.shapes.length !== 1) { const n = r.shapes.length; r.shapes.forEach((s) => s.delete()); throw Object.assign(new Stop(null, n ? "pieces" : "nothing", n), { kind: "pieces" }); } return r.shapes[0]; };
  const lost = (at, ...w) => Object.assign(new Stop(at, ...w), { kind: "lost" });
  // the edges that are meant: one, if nothing else is said. Another number of them than that is no answer
  function find(sh, q, at) { const l = pickEdges(edgesOf(sh), { a: is(sh, q.a), b: is(sh, q.b), end: is(sh, q.end), near: q.near }), want = q.count ?? 1; if (!l.length) throw lost(at, "noEdge"); if (!q.any && l.length !== want) throw lost(at, "edgeCount", want, l.length); return l; }
  const faces = (sh, w, at) => { const f = is(sh, w), l = look(sh).faces.map((_, i) => i).filter(f); if (!l.length) throw lost(at, "noFace"); return l; };
  const BUNDLE = 100;  // (600 holes: as one 0.17 s, by hundreds 0.23 s; with one among them that cannot be done: 28 s, 0.7 s)
  // cuts (or unions) one after another are asked for as one: with hundreds of them that is a hundred times faster, and the one may only be possible with the other.
  // What comes out hangs on the text, not on what was made before. If a bundle cannot be done, those that fail alone are kept back (asking for each alone is cheap), the others are done, in halves if need be, and those kept back one by one at the end
  async function row(s) { const run = []; let q = s; while (q.op === s.op) { run.unshift(q); q = q.on[0]; } if (run.length < 2) return null;
    const before = had.get(s.on[0].key), last = await make(s.on[1]);
    if (before?.clean && last.shape) { ++ran; try { return keep(s, one(await both(s.op, before.shape, [last.shape])), [before, last]); } catch (e) { told(e); /* all of them as one, then */ } }
    const base = await make(q), tools = new Map(); if (!base.shape) return null; for (const c of run) tools.set(c, await make(c.on[1]));
    const failed = new Map(run.filter((c) => !tools.get(c).shape).map((c) => [c.key, { why: say("before"), code: "before", kind: "before" }])); let now = base.shape;
    const ask = async (from, l) => { ++ran; try { return one(await both(s.op, from, l.map((c) => tools.get(c).shape))); } catch (e) { why = told(e); return null; } }, put = async (l) => { const sh = await ask(now, l); if (!sh) return false; if (now !== base.shape) now.delete(); now = sh; return true; };
    const go = async (l) => { if (!l.length || (await put(l))) return; if (l.length === 1) { back.push(l[0]); return; } const h = l.length >> 1; await go(l.slice(0, h)); await go(l.slice(h)); };
    const able = run.filter((c) => !failed.has(c.key)); let why = null, back = [];
    for (let i = 0; i < able.length; i += BUNDLE) { const l = able.slice(i, i + BUNDLE); if (await put(l)) continue; const good = []; for (const c of l) { const alone = await ask(base.shape, [c]); alone ? good.push(c) : back.push(c); alone?.delete(); } await go(good); }
    // once more, now that the others are there: what lay apart may be joined by them
    for (let some = back.length > 0; some && back.length; ) { const l = back; back = []; some = false; for (const c of l) if (await put([c])) some = true; else { back.push(c); failed.set(c.key, why); } for (const c of l) if (!back.includes(c)) failed.delete(c.key); }
    const from = [base, ...tools.values(), { all: failed }];
    return failed.has(s.key) ? note(s, now, failed.get(s.key), from) : now === base.shape ? note(s, now, null, from, false) : keep(s, now, from, !failed.size); }
  // a step that cannot be done lets the thing through as it was, and says why: the steps after it go on
  async function make(s) { const way = []; for (let q = s, above = null; q && !had.has(q.key); above = q, q = q.on[0]) if (!above || q.op !== above.op || (q.op !== "cut" && q.op !== "add")) way.push(q);
    while (way.length > 1) await done(way.pop()); return done(s); }  // (from the first one on: thousands of steps would be too deep for a call within a call)
  async function done(s) { uses.add(s.key); if (had.has(s.key)) return had.get(s.key);
    if (s.op === "cut" || s.op === "add") { const r = await row(s); if (r) return r; }
    if (!s.on.length) { ++ran; try { return keep(s, await start(s), []); } catch (e) { return note(s, null, told(e), []); } }
    const on = []; for (const q of s.on) on.push(await make(q)); const a = on[0].shape, b = on[1]?.shape; if (!a || (s.on[1] && !b)) return note(s, a, { why: say("before"), code: "before", kind: "before" }, on);
    ++ran; try { let r; if (BOTH.has(s.op)) r = await both(s.op, a, [b]); else if (s.op === "move") r = await C.move({ shapes: a, from: [0, 0, 0], to: s.args.by });
      else if (s.op === "shell") r = await C.shell({ faces: [...new Set(s.args.faces.flatMap((w, i) => faces(a, w, s.places[i])))].map((face) => ({ shape: a, face })), thickness: s.args.thickness });
      else { const l = [...new Set(s.args.edges.flatMap((q, i) => find(a, q, s.places[i])).map((e) => e.edge))].map((edge) => ({ shape: a, edge })); r = s.op === "fillet" ? await C.filletEdge({ edges: l, radius: s.args.radius }) : await C.chamferEdge({ edges: l, distance: s.args.distance }); } return keep(s, one(r), on); } catch (e) { return note(s, a, told(e), on); } }
  const both = (op, a, l) => (op === "add" ? C.booleanUnion({ shapes: [a, ...l] }) : op === "cut" ? C.booleanDifference({ shapes: [a], tools: l }) : C.booleanIntersection({ shapes: [a, ...l] }));
  const told = (e) => { if (e instanceof Stop) return { why: say(e.code, ...e.what), code: e.code, kind: e.kind ?? "", at: e.at ? [e.at.start, e.at.end] : null, more: e.more }; if (e instanceof TypeError) return { why: say("argument"), code: "argument", kind: "argument", more: e.message }; throw e; };
  const sweep = () => { if (had.size < 300) return; const live = new Set(); for (const [k, r] of had) if (uses.has(k)) live.add(r.shape); for (const [k, r] of had) if (!uses.has(k)) { had.delete(k); if (r.shape && !live.has(r.shape)) { live.add(r.shape); looks.delete(r.shape); r.shape.delete(); } } };
  const picture = (sh) => { const m = sh.mesh(); return { p: m.positions, n: m.normals, t: m.triangles, tf: m.faces, l: m.lines, le: m.edges, v: m.corners, o: new Uint8Array(m.positions.length / 3) }; };
  async function parts(M) { const l = []; not = new Map(); for (const p of M.parts) if (!p.used) { const r = await make(p.now); for (const [k, f] of r.all) not.set(k, f); if (r.shape) l.push([p, r.shape]); } return l; }
  const failed = (M) => M.steps.filter((s) => !s.off && not.has(s.key)).map((s) => ({ row: s.row, nth: s.nth, step: s, ...not.get(s.key) }));
  // a module that stopped took all shapes with it: everything is made anew the next time
  const safe = async (run) => { try { return await run(); } catch (e) { if (!(e instanceof Gone)) throw e; had.clear(); looks.clear(); born.clear(); return { ok: false, dead: true, why: say("stopped") }; } };
  const read = (text, file) => readModel(text, { lang, files, file });
  return {
    // the solids of a text, without a picture: {ok, model, bodies: [{name, shape}], fails, ran, steps}. The shapes belong to the workshop
    solids: (text, file) => safe(async () => { const M = read(text, file); if (M.syntax) return { ok: false, model: M, syntax: M.syntax }; ran = 0; uses = new Set(); const bodies = (await parts(M)).map(([p, shape]) => ({ name: p.name, shape })), fails = failed(M); sweep(); return { ok: !fails.length && !M.rows.some((r) => r.error), model: M, bodies, fails, ran, steps: M.steps.length }; }),
    make: (text, file) => safe(async () => { const t0 = performance.now(), M = read(text, file); if (M.syntax) return { ok: false, syntax: M.syntax }; ran = 0; uses = new Set(); const by = new Map(M.steps.map((s) => [s.key, s])), cutters = new Set(M.steps.filter((s) => s.op === "cut" && !s.off).map((s) => s.on[1].key)), bodies = [];
      for (const [p, sh] of await parts(M)) { const g = picture(sh), from = origin(sh).map((n) => { const all = n.flatMap((o) => { const s = by.get(o.key); return s ? [{ row: s.row, nth: s.nth, face: faceName(s.op, o.k, o.n), role: s.op === "fillet" || s.op === "chamfer" ? 2 : cutters.has(s.key) ? 1 : 0 }] : []; }); return all.length ? { ...all[0], all } : null; }); for (let i = 0; i < g.tf.length; ++i) for (let k = 0; k < 3; ++k) g.o[g.t[3 * i + k]] = from[g.tf[i]]?.role ?? 0; bodies.push({ name: p.name, volume: sh.volume, faces: sh.faceCount, from, planes: look(sh).faces.map((f) => [f.point, f.normal]), edges: edgesOf(sh).map(({ edge, f0, f1, begin, middle, end, length, kind }) => ({ edge, f0, f1, begin, middle, end, length, kind })), g }); }
      const fails = failed(M).map(({ step, ...f }) => f); sweep(); return { ok: true, bodies, fails, ran, steps: M.steps.length, ms: performance.now() - t0 }; }),
    step: (text, file) => safe(async () => { uses = new Set(); const l = (await parts(read(text, file))).map((x) => x[1]); return l.length ? { ok: true, step: C.toStep(l) } : { ok: false, why: say("noSolid") }; }),
    // what is more and what is less in b than in a, as shapes
    compare: (a, b, file) => safe(async () => { uses = new Set(); const [A, B] = [[], []]; for (const [t, l] of [[a, A], [b, B]]) { const M = read(t, file); if (M.syntax) return { ok: false, why: M.syntax.why }; for (const [, sh] of await parts(M)) l.push(sh); } const less = async (x, y) => { if (!x.length) return []; if (!y.length) return x.map((s) => [s, false]); const r = await C.booleanDifference({ shapes: x, tools: y }); if (!r.ok) { if (r.kind === "internal") throw new Gone(); if (r.kind === "empty" || /empty|nothing/i.test(r.why)) return []; throw new Stop(null, "compare"); } return r.shapes.map((s) => [s, true]); };
      try { const more = await less(B, A), gone = await less(A, B), vol = (l) => l.reduce((s, x) => s + x.volume, 0), same = more.length && B.length && A.length ? await less(B, more.map((x) => x[0])) : B.map((s) => [s, false]); const va = vol(A), vb = vol(B), v1 = vol(more.map((x) => x[0])), v2 = vol(gone.map((x) => x[0])), r = { ok: Math.abs(vb - va - (v1 - v2)) <= 1e-6 * Math.max(va, vb, 1), why: say("unequal"), more: more.map((x) => picture(x[0])), gone: gone.map((x) => picture(x[0])), same: same.map((x) => picture(x[0])), v1, v2 }; for (const [s, mine] of [...more, ...gone, ...same]) if (mine) s.delete(); return r; } catch (e) { if (e instanceof Stop) return { ok: false, why: say(e.code, ...e.what) }; throw e; } }),
    had }; }

// ---- an act of the screen, back in the text. Each gives the new text, or {why}: then nothing is changed
const figure = (x) => String(+(+x).toFixed(3)), isNumber = (x) => x?.type === "Literal" && typeof x.value === "number" || x?.type === "UnaryExpression" && x.operator === "-" && isNumber(x.argument);
const Edit = {
  // a file as the screen has it (no mark at the start, lines ending in \n), and back: what the screen did not change is written as it was
  plain: (raw) => raw.replace(/^\ufeff/, "").replace(/\r\n?/g, "\n"),
  weave(raw, text) { const was = raw.replace(/^\ufeff/, "").split(/(\r\n|\r|\n)/), ends = was.filter((_, i) => i % 2), most = ["\n", "\r\n", "\r"].reduce((a, b) => (ends.filter((e) => e === b).length > ends.filter((e) => e === a).length ? b : a)), lines = was.filter((_, i) => !(i % 2)), now = text.split("\n"); let a = 0, z = 0; if (ends.every((e) => e === most)) return (raw.startsWith("\ufeff") ? "\ufeff" : "") + now.join(most);
    while (a < lines.length && a < now.length && lines[a] === now[a]) ++a; while (z < lines.length - a && z < now.length - a && lines.at(-1 - z) === now.at(-1 - z)) ++z; const n = now.length - z, even = now.length === lines.length; let j = a;  // (lines that end in more than one way: each keeps its own)
    const end = (l, i) => { if (i < a || even) return ends[i]; if (i >= n) return ends[i - now.length + lines.length]; const k = lines.indexOf(l, j); if (k < 0 || k >= lines.length - z) return most; j = k + 1; return ends[k]; }; return (raw.startsWith("\ufeff") ? "\ufeff" : "") + now.map((l, i) => (i === now.length - 1 ? l : l + (end(l, i) ?? most))).join(""); },
  // the value of a step: where it stands. path: ["radius"] or ["center", 0]
  node(step, path) { let x = step.node.arguments.find((a) => a.type === "ObjectExpression" && a.properties.some((p) => p.key?.name === path[0])); if (step.op === "move") { x = step.node.arguments[0]; return x?.type === "ArrayExpression" ? x.elements[path[1]] : null; } const p = x?.properties.find((q) => q.key.name === path[0]); if (!p) return null; if (path.length < 2) return Object.assign(Object.create(p.value), { short: p.shorthand ? path[0] : null }); return p.value.type === "ArrayExpression" ? p.value.elements[path[1]] : null; },
  // what stands behind it: a figure, a dimension with a name, or something worked out
  source(M, x) { if (!x) return { kind: "none" }; if (isNumber(x)) return { kind: "figure", at: x }; if (x.type === "Identifier") { const c = M.consts.find((q) => q.name === x.name); if (c) return isNumber(c.node) ? { kind: "const", at: c.node, name: c.name, title: c.title || c.name } : { kind: "sum" }; } return { kind: "sum" }; },
  put: (text, x, t) => text.slice(0, x.start) + t + text.slice(x.end),
  set(text, M, step, path, v, write = figure) { if (!M.rows.some((q) => q.id === step.row && q.stmt.type !== "ImportDeclaration")) return { why: "この値は、ほかのファイルに書かれています" }; const x = Edit.node(step, path), s = Edit.source(M, x); if (!x && step.stand && path.length === 1 && (path[0] === "offset" || path[0] === "height")) { const o = step.node.arguments.at(-1), q = o.properties.at(-1); return { text: text.slice(0, q.end) + `, ${path[0]}: ${write(v)}` + text.slice(q.end), via: s }; } if (!s.at) return { why: s.kind === "sum" ? "この値は計算で決まっています" : "この値は書かれていません" }; return { text: Edit.put(text, s.at, write(v)), via: s }; },
  fix(text, step, path, v) { const x = Edit.node(step, path); return Edit.put(text, x, (x.short ? `${x.short}: ` : "") + figure(v)); },
  // a line at the end; the words of geonel/code it is the first to use are imported too
  append(text, line) { const k = text.trimEnd().length, nl = text.includes("\r\n") ? "\r\n" : "\n", tail = text.slice(k), t = text.slice(0, k) + (k ? nl : "") + line + (/[\r\n]/.test(tail) ? tail : tail + nl); let P, l; try { P = parse(text); l = parse(line); } catch { return t; } const from = P.body.filter((s) => s.type === "ImportDeclaration" && s.source.value === "geonel/code"), there = new Set(P.body.flatMap((s) => (s.type === "ImportDeclaration" ? s.specifiers.map((x) => x.local.name) : []))), more = [...Edit.names(l)].filter((w) => WORDS.has(w) && !there.has(w)); if (!more.length) return t;
    const last = from[0]?.specifiers.at(-1); return last ? t.slice(0, last.end) + more.map((w) => `, ${w}`).join("") + t.slice(last.end) : `import { ${more.join(", ")} } from "geonel/code";${nl}${t}`; },
  // what goes with a statement: its line, with the comment behind it; on a line with others only itself
  line(text, r) { const a = Math.max(text.lastIndexOf("\n", r.start - 1), text.lastIndexOf("\r", r.start - 1)) + 1, eol = /\r\n|\r|\n|$/g; eol.lastIndex = r.end; const e = eol.exec(text), b = e.index, before = text.slice(a, r.start), mine = /^[ \t]*(\/\/.*|\/\*((?!\*\/).)*\*\/[ \t]*)?$/.test(text.slice(r.end, b)); if (!mine) return [r.start, r.end + /^[ \t]*/.exec(text.slice(r.end, b))[0].length]; return before.trim() ? [a + before.trimEnd().length, b] : [a, b + e[0].length]; },
  drop(text, rows) { for (const r of [...rows].sort((a, b) => b.start - a.start)) { const [a, b] = Edit.line(text, r); text = text.slice(0, a) + text.slice(b); } return text; },
  title(text, r, t) { const rest = /^([ \t]*)(.*)/.exec(text.slice(r.end)), own = !rest[2] || rest[2].startsWith("//"), say = t ? ` // ${t.replace(/[\r\n\u2028\u2029]+/g, " ")}` : ""; if (own) return text.slice(0, r.end) + say + text.slice(r.end + (rest[2] ? rest[0].length : 0)); return say ? text.slice(0, r.end) + say + (text.includes("\r\n") ? "\r\n" : "\n") + text.slice(r.end + rest[1].length) : text; },
  off(text, step, on) { const a = step.node.arguments, o = a.length > 1 && a.at(-1).type === "ObjectExpression" ? a.at(-1) : null, p = o?.properties.find((q) => q.key.name === "off"); if (on) { if (!p) return text; const i = o.properties.indexOf(p), prev = o.properties[i - 1], next = o.properties[i + 1]; if (prev) return text.slice(0, prev.end) + text.slice(p.end); if (next) return text.slice(0, p.start) + text.slice(next.start); return text.slice(0, a.at(-2).end) + text.slice(o.end); } if (p) return Edit.put(text, p.value, "true"); if (o) { const q = o.properties.at(-1); return q ? text.slice(0, q.end) + ", off: true" + text.slice(q.end) : Edit.put(text, o, "{ off: true }"); } return text.slice(0, a[0].end) + ", { off: true }" + text.slice(a[0].end); },
  names(x, out = new Set()) { if (!x || typeof x !== "object") return out; if (Array.isArray(x)) { for (const q of x) Edit.names(q, out); return out; } if (x.type === "Identifier") out.add(x.name); if (x.type === "MemberExpression") return Edit.names(x.object, out); if (x.type === "Property") return Edit.names(x.value, out); for (const k in x) if (k !== "type" && k !== "start" && k !== "end") Edit.names(x[k], out); return out; },
  // the rows that stand on this one. must: they make no sense without it (the thing itself, or the other of a union); lost: they only point at a face of it
  // the graph of the steps. What a step stands on: the steps whose names it uses. An `add` has no name of its own, but the faces it brings in are its: box1.fillet(edge(cylinder1.side, ..)) stands on box1.add(cylinder1) too
  toolOf(q) { const x = q.stmt.type === "ExpressionStatement" ? q.stmt.expression : q.stmt.declarations?.[0]?.init; return x?.type === "CallExpression" && x.callee.type === "MemberExpression" && BOTH.has(x.callee.property.name) && x.arguments[0]?.type === "Identifier" ? x.arguments[0].name : null; },
  brought(M, t, out = new Set()) { if (!t || out.has(t)) return out; out.add(t); for (const q of M.rows) if (q.on === t) { if (q.var) out.add(q.var); Edit.brought(M, Edit.toolOf(q), out); } return out; },
  // the names a statement gives: one, several, or those it imports
  made(q) { const s = q.stmt.declaration ?? q.stmt; return s.type === "ImportDeclaration" ? s.specifiers.map((x) => x.local.name) : (s.declarations ?? []).map((d) => d.id.name); },
  on(M, names, before) { return M.rows.filter((g) => { if (g.start >= before) return false; if (Edit.made(g).some((n) => names.has(n))) return true; const t = Edit.toolOf(g); return t && names.has(g.on) && [...Edit.brought(M, t)].some((n) => names.has(n)); }); },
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
// the name of a face, as the code says it; null: it has none
const nameFace = (M, body, i) => { const f = body.from[i], r = f && M.rows[f.row]; return r?.var && !r.loop && r.steps.length <= 2 ? `${r.var}.${f.face}` : null; };
function pointAt(M, body, edge) { const e = body.edges.find((x) => x.edge === edge), F = body.from, name = (i) => nameFace(M, body, i), is = (i) => (j) => j >= 0 && !!F[i] && !!F[j]?.all.some((o) => o.row === F[i].row && o.nth === F[i].nth && o.face === F[i].face), near = `near: [${e.middle.map(figure).join(", ")}]`;
  const a = name(e.f0), b = name(e.f1); if (!a || !b) return { code: `edge({ ${near} })`, weak: true }; const q = { a: is(e.f0), b: is(e.f1) }; if (pickEdges(body.edges, q).length === 1) return { code: `edge(${a}, ${b})` };
  for (let i = 0; i < F.length; ++i) { if (i === e.f0 || i === e.f1 || !name(i)) continue; const l = pickEdges(body.edges, { ...q, end: is(i) }); if (l.length === 1 && l[0] === e) return { code: `edge(${a}, ${b}, { end: ${name(i)} })` }; } return { code: `edge(${a}, ${b}, { ${near} })`, weak: true }; }

export { readModel, workshop, Edit, pointAt, nameFace, pickEdges, frame, AT, FACES };
