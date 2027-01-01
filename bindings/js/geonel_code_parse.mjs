// geonel_code_parse.mjs - the text of a model into a tree: the part of JavaScript a model is written in, and nothing else.
// The nodes are those of ESTree (type, start, end), so a place in the tree is a place in the text. What is not of this
// part is refused at its place; nothing is guessed. test_code.mjs holds it against JavaScript itself.

export class Stop extends Error {
  /** at: a node or {start, end}; code: a line of SAY; what: the words put into it */
  constructor(at, code, ...what) { super(code); this.at = at ? { start: at.start, end: at.end } : null; this.code = code; this.what = what; }
}

const RESERVED = new Set("await break case catch class const continue debugger default delete do else enum export extends false finally for function if implements import in instanceof interface let new null package private protected public return static super switch this throw true try typeof var void while with yield arguments eval".split(" "));
const LINE = /[\n\r\u2028\u2029]/, SPACE = /[\s\ufeff]/, NAME = /[\p{ID_Start}$_][\p{ID_Continue}$\u200c\u200d]*/uy, PART = /[\p{ID_Continue}$\u200c\u200d]/u;
const SIGNS = [">>>=", "...", "===", "!==", "**=", "<<=", ">>=", ">>>", "&&=", "||=", "??=", "=>", "==", "!=", "<=", ">=", "&&", "||", "??", "?.", "++", "--", "+=", "-=", "*=", "/=", "%=", "&=", "|=", "^=", "<<", ">>", "**", ..."{}()[];,<>+-*/%&|^!~?:=.@#"];
const ORDER = { "||": 1, "&&": 2, "===": 3, "!==": 3, "<": 4, "<=": 4, ">": 4, ">=": 4, "+": 5, "-": 5, "*": 6, "/": 6, "%": 6, "**": 7 };
const DEEP = 400;  // how far the tree may reach down: the reader goes down it by itself

const FIGURE = /(?:(?:0|[1-9]\d*)(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?/y;

function tokens(text) {
  const out = []; let i = 0, fresh = true;  // fresh: a new line stands before the next token
  const put = (type, value, start) => { out.push({ type, value, start, end: i, fresh }); fresh = false; };
  while (i < text.length) {
    const c = text[i], s = i;
    if (LINE.test(c)) { fresh = true; ++i; continue; }
    if (SPACE.test(c)) { ++i; continue; }
    if (c === "/" && text[i + 1] === "/") { while (i < text.length && !LINE.test(text[i])) ++i; continue; }
    if (c === "/" && text[i + 1] === "*") { const e = text.indexOf("*/", i + 2); if (e < 0) throw new Stop({ start: s, end: text.length }, "unfinished"); if (LINE.test(text.slice(i, e))) fresh = true; i = e + 2; continue; }
    NAME.lastIndex = i; const called = NAME.exec(text); if (called) { i += called[0].length; put("name", called[0], s); continue; }
    FIGURE.lastIndex = i; const figure = FIGURE.exec(text);
    if (figure) { i += figure[0].length; if (i < text.length && PART.test(String.fromCodePoint(text.codePointAt(i)))) throw new Stop({ start: s, end: i + 1 }, "number"); put("number", Number(figure[0]), s); continue; }
    if (c === '"' || c === "'") { let v = ""; for (++i; ; ++i) { if (i >= text.length || text[i] === "\n" || text[i] === "\r") throw new Stop({ start: s, end: i }, "unfinished"); if (text[i] === c) { ++i; break; }
        if (text[i] !== "\\") { v += text[i]; continue; } const e = { n: "\n", t: "\t", "\\": "\\", '"': '"', "'": "'" }[text[++i]]; if (e === undefined) throw new Stop({ start: i - 1, end: i + 1 }, "notRead"); v += e; } put("string", v, s); continue; }
    const sign = SIGNS.find((x) => text.startsWith(x, i)); if (!sign) throw new Stop({ start: s, end: s + String.fromCodePoint(text.codePointAt(s)).length }, "notRead"); i += sign.length; put("sign", sign, s); }
  out.push({ type: "end", value: "", start: text.length, end: text.length, fresh: true });
  return out;
}

export function parse(text) {
  const T = tokens(text); let k = 0, nested = 0;
  const now = () => T[k], is = (v) => now().type === "sign" && now().value === v, word = (v) => now().type === "name" && now().value === v;
  const stop = (code = null, at = now()) => { throw new Stop(at, code ?? (at.type === "end" ? "unfinished" : "notRead"), at.value); };
  const eat = (v) => { if (!is(v)) now().type === "end" ? stop() : stop("expected", { ...now(), value: v }); return T[k++]; }, eatWord = (v) => (word(v) ? T[k++] : stop());
  const low = (more) => { let d = 0; for (const k in more) { const x = more[k]; if (Array.isArray(x)) { for (const q of x) if (q.deep > d) d = q.deep; } else if (x?.deep > d) d = x.deep; } return d; };
  const node = (type, start, end, more) => { const deep = 1 + low(more); if (deep > DEEP) throw new Stop({ start, end }, "deep"); return { type, start, end, ...more, deep }; };
  const down = (run) => { if (++nested > 60) stop("deep"); const r = run(); --nested; return r; };

  const name = () => { const t = now(); if (t.type !== "name" || RESERVED.has(t.value)) stop(t.type === "name" ? "word" : null); ++k; return node("Identifier", t.start, t.end, { name: t.value }); };
  // a new name: none of those the reader, or JavaScript, has for itself
  const fresh = () => { if (word("Math") || word("undefined") || word("NaN") || word("Infinity")) stop("word"); return name(); };
  const key = () => { const t = now(); if (t.type === "name") { ++k; return node("Identifier", t.start, t.end, { name: t.value }); } if (t.type === "string") { ++k; return node("Literal", t.start, t.end, { value: t.value }); } return stop(); };
  const listOf = (close, one) => { const l = []; while (!is(close)) { l.push(one()); if (!is(",")) break; ++k; } return l; };

  function primary() { const t = now();
    if (t.type === "number" || t.type === "string") { ++k; return node("Literal", t.start, t.end, { value: t.value }); }
    if (word("true") || word("false")) { ++k; return node("Literal", t.start, t.end, { value: t.value === "true" }); }
    if (t.type === "name") return name();
    if (is("(")) { ++k; const x = expression(); eat(")"); return Object.assign(x, { inside: true }); }
    if (is("[")) { ++k; const l = listOf("]", expression); return node("ArrayExpression", t.start, eat("]").end, { elements: l }); }
    if (is("{")) { ++k; const seen = new Set(), l = listOf("}", () => { const p = key(), n = p.name ?? p.value; if (n === "__proto__") stop("notRead", p); if (seen.has(n)) throw new Stop(p, "twice", n); seen.add(n);
        if (is(":")) { ++k; const v = expression(); return node("Property", p.start, v.end, { key: p, value: v, kind: "init", shorthand: false, computed: false, method: false }); }
        if (p.type !== "Identifier") eat(":"); if (RESERVED.has(p.name)) throw new Stop(p, "word", p.name); return node("Property", p.start, p.end, { key: p, value: { ...p }, kind: "init", shorthand: true, computed: false, method: false }); }); return node("ObjectExpression", t.start, eat("}").end, { properties: l }); }
    return stop(); }
  function postfix() { let x = primary(); const from = T[k - 1], start = x.inside ? null : x.start;
    for (const first = start ?? openOf(from); ;) {
      if (is(".")) { ++k; const t = now(); if (t.type !== "name") stop(); ++k; x = node("MemberExpression", first, t.end, { object: x, property: node("Identifier", t.start, t.end, { name: t.value }), computed: false }); }
      else if (is("[")) { ++k; const i = expression(); x = node("MemberExpression", first, eat("]").end, { object: x, property: i, computed: true }); }
      else if (is("(")) { ++k; const l = listOf(")", expression); x = node("CallExpression", first, eat(")").end, { callee: x, arguments: l }); }
      else return x; } }
  // where the bracket opens that `close` closes
  function openOf(close) { let d = 0; for (let i = T.indexOf(close); i >= 0; --i) { if (T[i].type !== "sign") continue; if (T[i].value === ")") ++d; if (T[i].value === "(" && !--d) return T[i].start; } return close.start; }
  function unary() { const t = now(); if (is("-") || is("+") || is("!")) { ++k; const a = down(unary); if (is("**")) stop(); return node("UnaryExpression", t.start, T[k - 1].end, { operator: t.value, prefix: true, argument: a }); } return postfix(); }
  function binary(least) { const first = now().start; let a = unary();
    for (;;) { const t = now(), o = t.type === "sign" ? ORDER[t.value] : 0; if (!o || o < least) return a; ++k; const b = down(() => binary(t.value === "**" ? o : o + 1)); a = node(o < 3 ? "LogicalExpression" : "BinaryExpression", first, T[k - 1].end, { operator: t.value, left: a, right: b }); } }
  function expression() { return down(() => { const first = now().start, a = binary(1); if (!is("?")) return a; ++k; const b = expression(); eat(":"); const c = expression(); return node("ConditionalExpression", first, T[k - 1].end, { test: a, consequent: b, alternate: c }); }); }

  // a statement ends with ; or with its line
  const over = () => { if (is(";")) return T[k++].end; if (is("}") || now().fresh) return T[k - 1].end; return stop(); };
  const typed = () => { if (is(":")) stop("typed"); };
  function constants() { const t = eatWord("const"), l = []; for (;;) { const id = fresh(); typed(); eat("="); const init = expression(); l.push(node("VariableDeclarator", id.start, T[k - 1].end, { id, init })); if (!is(",")) break; ++k; } return node("VariableDeclaration", t.start, over(), { kind: "const", declarations: l }); }
  function block() { const t = eat("{"), l = []; while (!is("}")) { if (now().type === "end") stop("unfinished", t); l.push(down(() => statement(false))); } ++k; twice(l); return node("BlockStatement", t.start, T[k - 1].end, { body: l }); }
  const branch = () => { if (word("const")) stop("block"); return down(() => statement(false)); };
  function loop() { const t = eatWord("for"); eat("(");
    if (word("const")) { const d = now(); ++k; let id; if (is("[")) { const s = eat("["), l = listOf("]", fresh); id = node("ArrayPattern", s.start, eat("]").end, { elements: l }); const n = new Set(); for (const x of l) { if (n.has(x.name)) throw new Stop(x, "twice", x.name); n.add(x.name); } } else id = fresh(); typed(); const left = node("VariableDeclaration", d.start, id.end, { kind: "const", declarations: [node("VariableDeclarator", id.start, id.end, { id, init: null })] }); eatWord("of"); const right = expression(); eat(")"); const body = branch(); return node("ForOfStatement", t.start, body.end, { left, right, body }); }
    const d = now(); if (!word("let")) stop("loop"); ++k; const id = fresh(); typed(); eat("="); const from = expression(), init = node("VariableDeclaration", d.start, T[k - 1].end, { kind: "let", declarations: [node("VariableDeclarator", id.start, T[k - 1].end, { id, init: from })] }); eat(";"); const test = expression(); eat(";");
    const u = now(); let by, sign; const same = (x) => { if (x.name !== id.name) throw new Stop(x, "loop"); };
    if (is("++") || is("--")) { ++k; const a = name(); same(a); sign = u.value; by = node("UpdateExpression", u.start, a.end, { operator: sign, prefix: true, argument: a }); }
    else { const a = name(), o = now(); same(a); if (o.type !== "sign" || !["++", "--", "+=", "-="].includes(o.value) || (o.fresh && "++--".includes(o.value))) stop("loop"); ++k; by = o.value.length === 2 && o.value[1] !== "=" ? node("UpdateExpression", a.start, o.end, { operator: o.value, prefix: false, argument: a }) : node("AssignmentExpression", a.start, 0, { operator: o.value, left: a, right: expression() }); by.end = T[k - 1].end; }
    eat(")"); const body = branch(); return node("ForStatement", t.start, body.end, { init, test, update: by, body }); }
  function statement(top) { const t = now();
    if (is("{")) return block(); if (is(";")) { ++k; return node("EmptyStatement", t.start, t.end, {}); }
    if (word("const")) return constants(); if (word("for")) return loop();
    if (word("if")) { ++k; eat("("); const test = expression(); eat(")"); const yes = branch(); let no = null; if (word("else")) { ++k; no = branch(); } return node("IfStatement", t.start, (no ?? yes).end, { test, consequent: yes, alternate: no }); }
    if (top && word("export")) { ++k; if (!word("const")) stop("exported"); const d = constants(); return node("ExportNamedDeclaration", t.start, d.end, { declaration: d, specifiers: [], source: null }); }
    if (top && word("import")) { ++k; eat("{"); const l = listOf("}", () => { const a = now(); if (a.type !== "name") stop(); ++k; const from = node("Identifier", a.start, a.end, { name: a.value }); let to = from; if (word("as")) { ++k; to = fresh(); } else if (RESERVED.has(a.value)) stop("word", a); return node("ImportSpecifier", a.start, to.end, { imported: from, local: to }); }); eat("}"); eatWord("from"); const s = now(); if (s.type !== "string") stop(); ++k; return node("ImportDeclaration", t.start, over(), { specifiers: l, source: node("Literal", s.start, s.end, { value: s.value }) }); }
    if (word("type") || word("interface")) { if (T[k + 1].type === "name" && !T[k + 1].fresh) stop("typed"); }
    const x = expression(); if (is("=") || (now().type === "sign" && /^(\+\+|--|[^=!<>]+=)$/.test(now().value))) stop("changed"); return node("ExpressionStatement", t.start, over(), { expression: x }); }
  // one name, one thing
  function twice(l) { const seen = new Set(); for (const s of l) for (const id of s.type === "ImportDeclaration" ? s.specifiers.map((x) => x.local) : ((s.declaration ?? s).declarations ?? []).map((x) => x.id)) { if (seen.has(id.name)) throw new Stop(id, "twice", id.name); seen.add(id.name); } }

  const body = []; while (now().type !== "end") { nested = 0; body.push(statement(true)); } twice(body);
  return { type: "Program", start: 0, end: text.length, body };
}
