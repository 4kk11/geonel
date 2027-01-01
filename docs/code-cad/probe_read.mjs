// The model is a text; it is read, never run. read(text) gives the list of steps, make(steps) lets geonel work them out, setValue / drop / append write back.
import { parse } from "acorn";  import { createHash } from "node:crypto"; import { pathToFileURL } from "node:url";
const { load } = await import(pathToFileURL(`${process.env.GEONEL ?? "build/npm"}/dist/index.mjs`));
export class Stop extends Error { constructor(node, why) { super(why); this.at = node?.start; this.end = node?.end; } }
const FACES = { box: ["bottom", "top", "front", "right", "back", "left"], cylinder: ["bottom", "top", "side"] }, MATH = new Set(["sin", "cos", "tan", "sqrt", "abs", "min", "max", "round", "floor", "ceil", "hypot"]);
export function read(text) {
  let ast; try { ast = parse(text, { ecmaVersion: 2022, sourceType: "module" }); } catch (e) { throw Object.assign(new Stop(null, e.message), { at: e.pos }); }
  const steps = [], seen = new Map(); let n = 0;
  const step = (op, args, on, node, stmt) => { const k0 = createHash("sha1").update(JSON.stringify([op, args, on.map((x) => x.key)], (k, v) => (v instanceof Step ? v.key : v))).digest("hex"), again = seen.get(k0) ?? 0; seen.set(k0, again + 1); const s = Object.assign(new Step(), { op, args, on, key: `${k0}/${again}`, node, stmt }); steps.push(s); return s; };
  const ev = (x, sc) => { if (++n > 2e5) throw new Stop(x, "too long"); const stop = (w) => { throw new Stop(x, w); };
    switch (x.type) {
      case "Literal": return typeof x.value === "number" || typeof x.value === "string" || typeof x.value === "boolean" ? x.value : stop("not a value that is read");
      case "Identifier": { for (let s = sc; s; s = s.up) if (x.name in s.v) return s.v[x.name]; return stop(`${x.name} is not there`); }
      case "UnaryExpression": { const a = ev(x.argument, sc); return x.operator === "-" ? -a : x.operator === "!" ? !a : stop("not read"); }
      case "BinaryExpression": { const a = ev(x.left, sc), b = ev(x.right, sc); if (typeof a !== "number" || typeof b !== "number") stop("numbers are expected"); switch (x.operator) { case "+": return a + b; case "-": return a - b; case "*": return a * b; case "/": return a / b; case "%": return a % b; case "<": return a < b; case "<=": return a <= b; case ">": return a > b; case ">=": return a >= b; case "===": return a === b; } return stop("not read"); }
      case "ArrayExpression": return x.elements.map((e) => ev(e, sc));
      case "ObjectExpression": return Object.fromEntries(x.properties.map((p) => (p.type === "Property" && !p.computed && !p.method ? [p.key.name ?? p.key.value, ev(p.value, sc)] : stop("not read"))));
      case "MemberExpression": { if (x.computed) stop("not read"); const o = ev(x.object, sc), p = x.property.name; if (o instanceof Step) { if (p === "all" || FACES[o.op]?.includes(p)) return { of: o, face: p }; if (o.op === "fillet" && p === "face") return { of: o, face: "all" }; } return stop(`there is no face ${p} here`); }
      case "CallExpression": { const c = x.callee; if (c.type === "MemberExpression") { if (c.object.type === "Identifier" && c.object.name === "Math" && MATH.has(c.property.name)) return Math[c.property.name](...x.arguments.map((a) => ev(a, sc)));
          const o = ev(c.object, sc), a = x.arguments.map((q) => ev(q, sc)); if (!(o instanceof Part)) stop("only a part takes steps"); const m = c.property.name; if (m === "add" || m === "cut") return (o.now = step(m, {}, [o.now, a[0] instanceof Part ? a[0].now : a[0]], x, stmt)); if (m === "fillet") { const s = step(m, { edges: a[0], ...a[1] }, [o.now], x, stmt); if (!a[1]?.off) o.now = s; return s; } return stop(`${m} is not a step`); }
        const f = c.name, a = x.arguments.map((q) => ev(q, sc)); if (f === "box" || f === "cylinder") return step(f, a[0], [], x, stmt); if (f === "part") { const p = new Part(); p.now = a[0]; return p; } if (f === "edge") return { a: a[0], b: a[1], ...a[2], count: 1, node: { start: x.start, end: x.end } }; if (f === "edges") return { a: a[0], b: a[1], many: true, ...a[2], node: { start: x.start, end: x.end } }; return stop(`${f ?? "this"} is not known`); } }
    return stop(`${x.type} is not read`); };
  let stmt = null, out = null;
  const run = (l, sc) => { for (const s of l) { stmt = s; if (s.type === "ImportDeclaration") continue; const d = s.type === "ExportNamedDeclaration" ? s.declaration : s;
      if (d.type === "VariableDeclaration" && d.kind === "const") { for (const q of d.declarations) { const v = ev(q.init, sc); if (q.id.type !== "Identifier") throw new Stop(q, "not read"); sc.v[q.id.name] = v; if (v instanceof Step) v.name ??= q.id.name; if (s !== d) out = v; } }
      else if (d.type === "ExpressionStatement") ev(d.expression, sc); else if (d.type === "BlockStatement") run(d.body, { v: Object.create(null), up: sc });
      else if (d.type === "IfStatement") { if (ev(d.test, sc)) run([d.consequent], sc); else if (d.alternate) run([d.alternate], sc); }
      else if (d.type === "ForStatement" && d.init?.kind === "let" && d.update?.type === "UpdateExpression" && d.update.operator === "++") { const q = d.init.declarations[0], k = q.id.name; for (let i = ev(q.init, sc); ; ++i) { const in_ = { v: Object.assign(Object.create(null), { [k]: i }), up: sc }; if (!ev(d.test, in_)) break; if (++n > 2e5) throw new Stop(d, "too long"); run([d.body], in_); stmt = s; } }
      else throw new Stop(d, `${d.type} is not read`); } };
  run(ast.body, { v: Object.create(null), up: null }); if (!(out instanceof Part)) throw new Stop(null, "no part is given out"); return { steps, last: out.now, ast }; }
class Step {} class Part {}

export async function engine() { const g = await load({ threads: 1 }), C = g.cad, had = new Map(), born = new Map(); const E = { g, ran: 0, had };
  E.make = async (s) => { if (had.has(s.key)) { const h = had.get(s.key); s.shape = h; return h; } const on = []; let tools = null;
    // cuts (or additions) one after another are asked for as one
    if ((s.op === "cut" || s.op === "add") && !E.single) { let q = s; tools = []; while (q.op === s.op && !had.has(q.key)) { tools.unshift(await E.make(q.on[1])); q = q.on[0]; } on.push(await E.make(q), tools.at(-1)); } else for (const o of s.on) on.push(await E.make(o)); tools ??= [on[1]]; ++E.ran; let r;
    if (s.op === "box") r = await C.box(s.args); else if (s.op === "cylinder") r = await C.cylinder(s.args); else if (s.op === "add") r = await C.booleanUnion({ shapes: [on[0], ...tools] }); else if (s.op === "cut") r = await C.booleanDifference({ shapes: [on[0]], tools });
    else { const l = await E.find(on[0], s.args.edges, s.node); r = await C.filletEdge({ edges: l.map((e) => ({ shape: on[0], edge: e.edge })), radius: s.args.radius }); }
    if (!r.ok) throw Object.assign(new Stop(s.node, r.why), { step: s }); if (r.shapes.length !== 1) throw new Stop(s.node, "it falls into pieces"); const shape = r.shapes[0]; had.set(s.key, shape); shape_(shape, s.key); s.shape = shape; return shape; };
  const faces = new Map(); const shape_ = (sh, key) => { const F = sh.faces(), id = Math.max(...F.map((f) => Math.floor(f.name / 1000))); faces.set(sh, F); for (const f of F) { const k = Math.floor(f.name / 1000); if (!born.has(k) && k === id) born.set(k, key); } };
  E.origin = (sh) => faces.get(sh).map((f) => ({ key: born.get(Math.floor(f.name / 1000)), k: f.name % 1000 }));
  E.find = async (sh, q, node) => { for (const w of [q.a, q.b]) await E.make(w.of); const F = E.origin(sh), is = (f, w) => f && f.key === w.of.key && (w.face === "all" || f.k === FACES[w.of.op].indexOf(w.face)); const ed = sh.edges(); let l = ed.filter((e) => e.f0 >= 0 && e.f1 >= 0 && ((is(F[e.f0], q.a) && is(F[e.f1], q.b)) || (is(F[e.f0], q.b) && is(F[e.f1], q.a))));
    if (q.end && l.length > 1) { const pt = ed.filter((e) => is(F[e.f0], q.end) || is(F[e.f1], q.end)).flatMap((e) => [e.begin, e.end]); l = l.filter((e) => pt.some((p) => [e.begin, e.end].some((z) => Math.hypot(z[0] - p[0], z[1] - p[1], z[2] - p[2]) < 1e-6))); }
    if (q.near && l.length > 1) { const d = (e) => Math.hypot(...e.middle.map((x, i) => x - q.near[i])); l = [l.reduce((a, b) => (d(b) < d(a) ? b : a))]; }
    if (!l.length) throw new Stop(q.node ?? node, "the edge is gone"); if (q.count && l.length !== q.count) throw new Stop(q.node ?? node, `${l.length} edges where ${q.count} was meant`); return l; };
  return E; }

// ---- back into the text
export function setValue(text, step, name, v) { const o = step.node.arguments.at(-1), p = o.properties.find((q) => q.key.name === name); let e = p.value, via = null; if (e.type === "Identifier") { via = e.name; let d = null; for (const s of parse(text, { ecmaVersion: 2022, sourceType: "module" }).body) for (const q of (s.declaration ?? s).declarations ?? []) if (q.id.name === via) d = q; if (!d) return { why: "counted" }; e = d.init; } if (e.type !== "Literal") return { why: "worked out" }; return { text: text.slice(0, e.start) + v + text.slice(e.end), via, a: e.start, b: e.end }; }
export function drop(text, step) { const a = text.lastIndexOf("\n", step.stmt.start) + 1, b = text.indexOf("\n", step.stmt.end); return text.slice(0, a) + text.slice(b < 0 ? text.length : b + 1); }
