"use strict";
// Text from the records goes into the page as text only (append, textContent), never as HTML.
const D = JSON.parse(document.getElementById("data").textContent), app = document.getElementById("app"), tip = document.getElementById("tip");
const K = D.kernels, F = D.families, OUT = Object.fromEntries(D.outcomes.map(o => [o.id, o])), color = {};
K.forEach((k, i) => color[k.id] = `var(--s${i < 8 ? i + 1 : 0})`);  // a kernel keeps its colour; the 9th and later are grey, and named
const S = { family: "", time: "op", x: (K[1] || K[0]).id, y: K[0].id, list: "" };
const answered = r => r && (r.s === "solved" || r.s === "empty"), timed = r => answered(r) && r.o !== "wrong" && r[S.time] > 0, OPS = { union: "和", intersection: "積", difference: "差", split: "切断" };
const label = id => (K.find(k => k.id === id) || { label: id }).label, pct = (a, b) => b ? (100 * a / b).toFixed(a === b || a === 0 ? 0 : 1) + "%" : "–";
const ms = v => v == null ? "–" : v >= 1000 ? (v / 1000).toFixed(v >= 9950 ? 0 : 1) + " 秒" : v >= 100 ? v.toFixed(0) + " ms" : v >= 10 ? v.toFixed(1) + " ms" : v.toFixed(2) + " ms";
const times = v => v == null ? "–" : v >= 10 ? v.toFixed(0) + " 倍" : v >= 1 ? v.toFixed(1) + " 倍" : v.toFixed(2) + " 倍";
const q = (v, p) => { if (!v.length) return null; const s = [...v].sort((a, b) => a - b), i = p * (s.length - 1), l = Math.floor(i); return s[l] + (s[Math.min(l + 1, s.length - 1)] - s[l]) * (i - l); };

function el(tag, a, ...kids) { const e = document.createElement(tag); put(e, a, kids); return e; }
function sv(tag, a, ...kids) { const e = document.createElementNS("http://www.w3.org/2000/svg", tag); put(e, a, kids); return e; }
function put(e, a, kids) {
  for (const [k, v] of Object.entries(a || {})) { if (v == null) continue; if (k === "style") Object.assign(e.style, v); else if (k.startsWith("on")) e.addEventListener(k.slice(2), v); else e.setAttribute(k, v); }
  e.append(...kids.flat(Infinity).filter(x => x != null)); }
const name = id => el("span", { class: "name" }, el("i", { class: "dot", style: { background: color[id] } }), label(id));
const tag = o => el("span", { class: "tag" }, el("i", { class: "key", style: { background: `var(--${o})` } }), OUT[o].label);
function show(e, lines) {
  tip.replaceChildren(...lines.filter(x => x != null).map((t, i) => el(i ? "span" : "b", null, t))); tip.hidden = false; const r = e.currentTarget.getBoundingClientRect(), x = e.clientX || r.left + r.width / 2, y = e.clientY || r.top;
  tip.style.left = Math.max(8, Math.min(x + 14, innerWidth - tip.offsetWidth - 8)) + "px"; tip.style.top = (y + 18 + tip.offsetHeight > innerHeight ? Math.max(8, y - tip.offsetHeight - 12) : y + 18) + "px"; }
const hide = () => { tip.hidden = true; }, hover = lines => ({ onpointermove: e => show(e, lines), onpointerleave: hide, onfocus: e => show(e, lines), onblur: hide, tabindex: 0, "aria-label": lines.filter(x => x != null).join("、"), role: "img" });
const choose = (text, key, options) => el("label", null, text, (s => { s.value = S[key]; return s; })(el("select", { onchange: e => { S[key] = e.target.value; draw(); } }, options.map(([v, t]) => el("option", { value: v }, t)))));

const rows = () => D.rows.filter(r => !S.family || r.f === S.family);
function stats(R, k) {
  const c = {}, t = []; let n = 0, done = 0; for (const r of R) { const x = r.r[k]; if (!x) continue; ++n; c[x.o] = (c[x.o] || 0) + 1; if (answered(x)) ++done; if (timed(x)) t.push(x[S.time]); }
  return { n, done, c, t, tried: n - (c.unsupported || 0) - (c.silent || 0) }; }
// the median of the ratios on the problems that both have answered: the times of two kernels on the same work
function ratio(R, a, b) { return q(R.filter(r => timed(r.r[a]) && timed(r.r[b])).map(r => r.r[a][S.time] / r.r[b][S.time]), .5); }

function tiles(R) {
  return el("div", { class: "tiles" }, K.map((k, i) => { const s = stats(R, k.id); return el("div", { class: "tile" }, name(k.id), el("b", null, pct(s.c.right || 0, s.tried)), el("p", { class: "note" }, `正しく解けた ${s.c.right || 0} / ${s.tried} 演算`),
    el("dl", null, el("dt", null, "答えを返した"), el("dd", null, String(s.done)), el("dt", null, "うち誤り"), el("dd", null, String(s.c.wrong || 0)), ...(s.c.misread ? [el("dt", null, "うち別物に読まれる"), el("dd", null, String(s.c.misread))] : []), el("dt", null, "うち未判定"), el("dd", null, String(s.c.undecided || 0)), s.c.silent ? [el("dt", null, "何も返さない（割合に入れない）"), el("dd", null, String(s.c.silent))] : null, el("dt", null, "時間の中央値"), el("dd", null, ms(q(s.t, .5))),
      i ? [el("dt", null, `同じ演算で ${K[0].label} の`), el("dd", null, times(ratio(R, k.id, K[0].id)))] : null)); })); }

function outcomes(R) {
  const used = D.outcomes.filter(o => R.some(r => Object.values(r.r).some(x => x.o === o.id)));
  return el("section", null, el("h2", null, "結果の内訳"), el("p", { class: "note" }, "数は演算の数。「正しい」は、式・別のカーネルとの一致・乱数の点のどれかで確かめたもの。"), el("div", { class: "legend" }, used.map(o => el("span", { title: o.note }, el("i", { class: "key", style: { background: `var(--${o.id})` } }), o.label))),
    el("div", { class: "stack" }, K.map(k => { const s = stats(R, k.id); return [name(k.id), el("div", { class: "seg" }, D.outcomes.filter(o => s.c[o.id]).map(o => el("i", Object.assign({ class: ["refused", "undecided", "unsupported", "broken", "silent"].includes(o.id) ? "dark" : null, style: { flex: `${s.c[o.id]} 1 0px`, background: `var(--${o.id})` } }, hover([`${s.c[o.id]} 演算（${pct(s.c[o.id], s.n)}）`, `${k.label}: ${o.label}`, o.note])), s.c[o.id] / s.n > .035 ? String(s.c[o.id]) : "")))]; }))); }

function table(R) {
  const fams = F.filter(f => R.some(r => r.f === f.id)), body = [];
  for (const f of fams) { const T = R.filter(r => r.f === f.id); K.forEach((k, i) => { const s = stats(T, k.id), un = s.n && !s.tried && !s.c.silent;
    body.push(el("tr", i === K.length - 1 ? { class: "last" } : null, i ? null : el("td", { class: "fam", rowspan: K.length }, f.label, el("small", null, f.note)), el("td", null, name(k.id)),
      un ? el("td", { colspan: 6, class: "why" }, "未対応") : [el("td", { class: "n", style: { textAlign: "left" } }, el("span", { class: "meter" }, el("i", { style: { width: 100 * (s.c.right || 0) / (s.tried || 1) + "%", background: color[k.id] } })), `${s.c.right || 0} / ${s.tried}`), el("td", { class: "n" }, String(s.done)), el("td", { class: "n" }, String(s.c.wrong || 0)), el("td", { class: "n" }, String(s.c.undecided || 0)), el("td", { class: "n" }, ms(q(s.t, .5))), el("td", { class: "n" }, ms(q(s.t, .95)))])); }); }
  return el("section", null, el("h2", null, "演算の種類ごと"), el("div", { class: "scroll" }, el("table", null, el("thead", null, el("tr", null, ["種類", "カーネル"].map(t => el("th", null, t)), el("th", null, "正しく解けた"), ["答えあり", "誤り", "未判定", "中央値", "95%"].map(t => el("th", { class: "n" }, t)))), el("tbody", null, body)))); }

function logTicks(lo, hi) { const t = []; for (let e = Math.floor(lo); e <= Math.ceil(hi); ++e) t.push(e); return t; }
const tick = e => e >= 3 ? 10 ** (e - 3) + " 秒" : e >= 0 ? 10 ** e + " ms" : (10 ** e).toFixed(-e) + " ms";
function range(R) { const v = R.flatMap(r => Object.values(r.r)).filter(timed).map(x => Math.log10(x[S.time])); return v.length ? [Math.floor(Math.min(...v)), Math.max(Math.ceil(Math.max(...v)), Math.floor(Math.min(...v)) + 1)] : null; }

function spread(R) {
  const box = el("section", null, el("h2", null, "時間の分布"), el("p", { class: "note" }, "線は 5%〜95%、丸は中央値、細い縦線は最大。横は対数の目盛り。誤りを除く、答えの出た演算だけなので、カーネルで中身の演算が少し違う。")), g = range(R); if (!g) { box.append(el("p", { class: "note" }, "時間のある記録が無い")); return box; }
  const fams = F.filter(f => R.some(r => r.f === f.id)), W = 1060, L = 270, T = 26, rh = 22, gap = 16; const X = v => L + (Math.log10(v) - g[0]) / (g[1] - g[0]) * (W - L - 90); let y = T; const s = sv("svg", { role: "group", "aria-label": "時間の分布" }), H = T + fams.length * (K.length * rh + gap) + 4;
  s.setAttribute("viewBox", `0 0 ${W} ${H}`); for (const e of logTicks(...g)) { const x = X(10 ** e); s.append(sv("line", { x1: x, x2: x, y1: T - 6, y2: H - 8, stroke: "var(--grid)" }), sv("text", { x, y: 12, "text-anchor": "middle" }, tick(e))); }
  for (const f of fams) { const Q = R.filter(r => r.f === f.id); K.forEach((k, i) => { const t = stats(Q, k.id).t.filter(v => v > 0), c = y + rh / 2; if (!i) s.append(sv("text", { x: 0, y: c + 4, class: "strong" }, f.label)); s.append(sv("text", { x: L - 14, y: c + 4, "text-anchor": "end" }, k.label));
    if (t.length) { const a = q(t, .05), m = q(t, .5), b = q(t, .95), h = Math.max(...t); s.append(sv("line", { x1: X(b), x2: X(h), y1: c, y2: c, stroke: "var(--axis)" }), sv("line", { x1: X(h), x2: X(h), y1: c - 5, y2: c + 5, stroke: color[k.id], "stroke-width": 1.5 }), sv("line", { x1: X(a), x2: Math.max(X(b), X(a) + .1), y1: c, y2: c, stroke: color[k.id], "stroke-width": 4, "stroke-linecap": "round" }), sv("circle", { cx: X(m), cy: c, r: 6, fill: color[k.id], stroke: "var(--card)", "stroke-width": 2 }), sv("text", { x: Math.max(X(h), X(m) + 6) + 10, y: c + 4 }, ms(m)),
        sv("rect", Object.assign({ x: X(a) - 12, y: y, width: X(h) - X(a) + 24, height: rh, fill: "transparent" }, hover([`中央値 ${ms(m)}`, `${k.label}・${f.label}（${t.length} 演算）`, `5% ${ms(a)}、95% ${ms(b)}、最大 ${ms(h)}`])))); }
    y += rh; }); y += gap; }
  box.append(el("div", { class: "scroll" }, (s.style.minWidth = "760px", s))); return box; }

function scatter(R) {
  const box = el("section", null, el("h2", null, "同じ演算の時間を比べる")); if (K.length < 2) { box.append(el("p", { class: "note" }, "カーネルが 1 つなので比べられない")); return box; }
  if (S.x === S.y) S.x = K.find(k => k.id !== S.y).id; const o = K.map(k => [k.id, k.label]); box.append(el("div", { class: "legend" }, choose("横", "x", o), choose("縦", "y", o)));
  const P = R.filter(r => timed(r.r[S.x]) && timed(r.r[S.y])), g = range(P); if (!P.length) { box.append(el("p", { class: "note" }, "両方が解いた演算（誤りを除く）が無い")); return box; }
  const W = 640, L = 62, B = 44, H = 560, X = v => L + (Math.log10(v) - g[0]) / (g[1] - g[0]) * (W - L - 16), Y = v => H - B - (Math.log10(v) - g[0]) / (g[1] - g[0]) * (H - B - 14), s = sv("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": `${label(S.x)} と ${label(S.y)} の時間の散布図` }), lo = 10 ** g[0], hi = 10 ** g[1];
  for (const e of logTicks(...g)) { const x = X(10 ** e), y = Y(10 ** e); s.append(sv("line", { x1: x, x2: x, y1: 14, y2: H - B, stroke: "var(--grid)" }), sv("line", { x1: L, x2: W - 16, y1: y, y2: y, stroke: "var(--grid)" }), sv("text", { x, y: H - B + 18, "text-anchor": "middle" }, tick(e)), sv("text", { x: L - 8, y: y + 4, "text-anchor": "end" }, tick(e))); }
  s.append(sv("line", { x1: X(lo), y1: Y(lo), x2: X(hi), y2: Y(hi), stroke: "var(--ink2)", "stroke-width": 1.5, "stroke-dasharray": "6 4" }), sv("text", { x: X(hi) - 8, y: Y(hi) + 74, "text-anchor": "end" }, "同じ時間"), sv("text", { x: (L + W) / 2, y: H - 6, "text-anchor": "middle" }, label(S.x)), sv("text", { x: 14, y: (H - B) / 2, "text-anchor": "middle", transform: `rotate(-90 14 ${(H - B) / 2})` }, label(S.y)));
  const at = P.map(r => ({ r, x: X(r.r[S.x][S.time]), y: Y(r.r[S.y][S.time]) })); for (const p of at) s.append(sv("circle", { cx: p.x, cy: p.y, r: 4.5, fill: color[S.y], "fill-opacity": .75, stroke: "var(--card)", "stroke-width": 1 }));
  const ring = sv("circle", { r: 8, fill: "none", stroke: "var(--ink)", "stroke-width": 1.5, visibility: "hidden" }); s.append(ring);
  s.append(sv("rect", { x: L, y: 14, width: W - L - 16, height: H - B - 14, fill: "transparent", onpointerleave: () => { hide(); ring.setAttribute("visibility", "hidden"); }, onpointermove: e => { const b = s.getBoundingClientRect(), k = W / b.width, x = (e.clientX - b.left) * k, y = (e.clientY - b.top) * k, d = p => (p.x - x) ** 2 + (p.y - y) ** 2, n = at.reduce((a, p) => d(p) < d(a) ? p : a); if (d(n) > 1600) { hide(); ring.setAttribute("visibility", "hidden"); return; }
    ring.setAttribute("cx", n.x); ring.setAttribute("cy", n.y); ring.setAttribute("visibility", "visible"); show(e, [`${label(S.y)} ${ms(n.r.r[S.y][S.time])}、${label(S.x)} ${ms(n.r.r[S.x][S.time])}`, n.r.id, n.r.faces ? `面の数 ${n.r.faces}` : null]); } }));
  const a = P.map(r => r.r[S.x][S.time] / r.r[S.y][S.time]), w = a.filter(v => v > 1).length;
  box.append(el("div", { class: "plots" }, s, el("div", null, el("p", null, `破線より下は、${label(S.y)} の方が速い演算。`), el("dl", { class: "tile", style: { display: "grid", gridTemplateColumns: "1fr auto", gap: "4px 12px", marginTop: "12px" } }, [["両方が解いた演算（誤りを除く）", String(P.length)], [`${label(S.y)} が速い`, `${w}（${pct(w, P.length)}）`], [`${label(S.x)} の時間 ÷ ${label(S.y)} の時間、中央値`, times(q(a, .5))], ["その 5%〜95%", `${times(q(a, .05))} 〜 ${times(q(a, .95))}`]].map(([t, v]) => [el("dt", null, t), el("dd", null, v)]))))); return box; }

const opName = r => OPS[r.op] || r.op;
function list(title, note, head, lines, none, most = 15) {
  const tr = l => el("tr", null, l), t = (l) => el("div", { class: "scroll" }, el("table", null, el("thead", null, el("tr", null, head.map(([h, c]) => el("th", { class: c }, h)))), el("tbody", null, l.map(tr))));
  return el("section", null, el("h2", null, title), note ? el("p", { class: "note" }, note) : null, lines.length ? t(lines.slice(0, most)) : el("p", { class: "note", style: { marginTop: "8px" } }, none), lines.length > most ? el("details", null, el("summary", null, `残り ${lines.length - most} 件`), t(lines.slice(most))) : null); }
const cell = (t, c) => el("td", { class: c }, t), idCell = r => el("td", { class: "id" }, r.id, r.t ? el("small", { style: { display: "block", color: "var(--ink2)" } }, r.t) : null);

function disputes(R) {
  const l = []; for (const r of R) { const x = K.filter(k => r.r[k.id]); const w = x.some(k => ["wrong", "misread", "undecided"].includes(r.r[k.id].o)); if (!w) continue; for (const k of x) { const v = r.r[k.id]; if (S.list && k.id !== S.list) continue; l.push([idCell(r), cell(opName(r)), cell(name(k.id)), cell(tag(v.o)), cell(v.v == null || !answered(v) ? "–" : v.v.toPrecision(6), "n"), cell(v.n == null ? "–" : String(v.n), "n"), cell(v.y || "", "why")]); } }
  return list("食い違う例・決まらない例", "どれかのカーネルの答えが誤りか未判定の演算を、全カーネル並べて出す。体積は、入力の体積の合計で割った値。", [["問題"], ["演算"], ["カーネル"], ["判定"], ["体積の比", "n"], ["個数", "n"], ["理由"]], l, "無い", 30); }

function failures(R) {
  const l = []; for (const k of K) { if (S.list && k.id !== S.list) continue; for (const r of R) { const v = r.r[k.id]; if (v && ["refused", "broken", "input"].includes(v.o)) l.push([idCell(r), cell(opName(r)), cell(name(k.id)), cell(tag(v.o)), cell(K.filter(o => answered(r.r[o.id])).map(o => o.label).join("、") || "無し"), cell(v.y || "", "why")]); } }
  return list("解けなかった例", null, [["問題"], ["演算"], ["カーネル"], ["結果"], ["解いたカーネル"], ["理由（カーネルの言葉）"]], l, "無い"); }

function slowest(R) {
  const l = []; for (const k of K) if (!S.list || S.list === k.id) for (const r of R) { const v = r.r[k.id]; if (timed(v)) l.push([v[S.time], k, r]); } l.sort((a, b) => b[0] - a[0]);
  const n = S.list ? 15 : 5, seen = {}, top = l.filter(x => (seen[x[1].id] = (seen[x[1].id] || 0) + 1) <= n);
  return list("遅い例", S.list ? null : "カーネルごとに遅い方から 5 件。", [["問題"], ["演算"], ["面の数", "n"], ["カーネル"], ["時間", "n"], ["ほかのカーネル"]], top.map(([t, k, r]) => [idCell(r), cell(opName(r)), cell(r.faces == null ? "–" : String(r.faces), "n"), cell(name(k.id)), cell(ms(t), "n"), cell(K.filter(o => o !== k && r.r[o.id]).map(o => `${o.label} ${answered(r.r[o.id]) ? ms(r.r[o.id][S.time]) : OUT[r.r[o.id].o].label}`).join("、"))]), "無い", K.length > 4 ? 15 : 60); }

function files(R) { return list("STEP の読み書き", "演算の時間には入れていない。中央値。", [["カーネル"], ["読み込み", "n"], ["書き出し", "n"]], K.map(k => { const g = f => q(R.map(r => r.r[k.id]).filter(x => x && x[f] != null).map(x => x[f]), .5); return [cell(name(k.id)), cell(ms(g("rd")), "n"), cell(ms(g("wr")), "n")]; }), "無い"); }

function base() {
  const B = D.base; if (!B) return null; const NAMES = { lost: "解けなくなった", wrong: "新しい誤り", slower: "遅くなった", gained: "解けるようになった", faster: "速くなった", moved: "体積が動いた" }, box = el("section", null, el("h2", null, "前の版との比較"), el("p", { class: "note" }, `基準は ${B.old}（${B.old_started}）。共通の問題 ${B.common}${B.other_inputs ? `、入力が変わって比べない問題 ${B.other_inputs}` : ""}。「遅くなった」は 1.5 倍を超え、かつ 1 ms を超えて延びたもの。`), B.warnings.map(w => el("p", { class: "warn" }, w)));
  box.append(el("div", { class: "scroll" }, el("table", null, el("thead", null, el("tr", null, ["カーネル", "版"].map(t => el("th", null, t)), Object.values(NAMES).map(t => el("th", { class: "n" }, t)), el("th", { class: "n" }, "時間の比（中央値）"))), el("tbody", null, Object.entries(B.kernels).map(([k, c]) => el("tr", null, cell(name(k)), cell(c.old_version === c.new_version ? "同じ" : `${c.old_version} → ${c.new_version}`), Object.keys(NAMES).map(n => cell(String(c[n].length), "n")), cell(c.ratio == null ? "–" : times(c.ratio), "n")))))));
  for (const [k, c] of Object.entries(B.kernels)) for (const n of ["lost", "wrong", "slower"]) if (c[n].length) box.append(el("details", { open: n === "slower" ? null : "" }, el("summary", null, `${label(k)}: ${NAMES[n]} ${c[n].length} 件`), el("ul", { class: "plain note" }, c[n].slice(0, 40).map(r => el("li", null, r.problem + (r.was != null && r.now != null ? `　${ms(r.was)} → ${ms(r.now)}` : r.why ? `　${r.why}` : "")))))); return box; }

function conditions() {
  const r = D.run, s = r.settings, NAMES = { tolerance: "許容差", tolerance_m: "許容差の実際の値（m）", options: "設定", checked: "「検査込み」に入るもの", threads: "スレッド", note: "注意" };
  return el("section", null, el("h2", null, "測った条件と注意"), el("div", { class: "cond" }, el("div", null, el("h3", null, "測り方"), el("ul", null, [`開始 ${r.started}、記録 ${r.id}（${s.set === "full" ? "全件" : "抜き取り"}）`, `${r.machine.cpu}（${r.machine.threads} スレッド）、${r.machine.os}`, `1 つずつ順番に実行（並列 ${s.concurrency}）。実行係は Windows の省電力扱いを外して走らせる。問題ごとに、始めるカーネルを替える`,
      `時間はカーネルの内部で測る。実行係は立ち上げたまま暖めておき、最初の 1 回は捨て、続く ${s.reps} 回の中央値。最初の 1 回が ${s.slow} 秒を超えたら繰り返さず、その値を使う`, `時間の上限は段階ごとに ${s.limit} 秒。超えたら実行係を止め、次の問題は新しい実行係で続ける`, r.load == null ? null : `始める前の機械の忙しさ ${Math.round(100 * r.load)}%、測定中の中央値 ${Math.round(100 * r.busy)}%（95% 点 ${Math.round(100 * r.busy95)}%）`].filter(Boolean).map(t => el("li", null, t)))),
    K.map(k => el("div", null, el("h3", null, k.label), el("ul", null, el("li", null, `版: ${k.version}`), Object.entries(k.settings).map(([n, v]) => el("li", null, `${NAMES[n] || n}: ${v}`))))),
    el("div", null, el("h3", null, "問題集"), el("ul", null, F.map(f => el("li", null, `${f.label}: 入力 ${f.picked} 組 / 全部で ${f.available} 組${f.left ? `（作れずに飛ばした ${f.left}）` : ""}`)))),
    el("div", null, el("h3", null, "読むときの注意"), el("ul", null, ["入力の立体は、公開の部品を geonel が読んで書き直した STEP。そのため、geonel に有利な入力である可能性がある（切断の面と、式で分かる形の寸法は、どのカーネルにもよらない）", "許容差の考え方はカーネルごとに違う。それぞれの既定で比べている", "「正しい」は、体積が入力の体積の 1e-4 以内（別のカーネルとの一致では 1e-3 以内まで）か、乱数の点が合うこと。細かい形の違いまでは保証しない", "2 つのカーネルが同じ誤りをすれば「正しい」と出る", "個数の数え方はカーネルで違うので、個数の違いだけでは誤りとしない"].map(t => el("li", null, t)))))); }

function draw() {
  const y = scrollY, R = rows(), r = D.run, busy = r.load > .15 || r.busy95 > .25; hide();
  const bar = el("div", { class: "bar" }, choose("演算の種類", "family", [["", "すべて"], ...F.map(f => [f.id, f.label])]), choose("時間", "time", [["op", "演算だけ"], ["ck", "検査込み"]]), choose("一覧のカーネル", "list", [["", "すべて"], ...K.map(k => [k.id, k.label])]));
  app.replaceChildren(...[el("header", null, el("h1", null, "ジオメトリカーネルの比較"), el("p", { class: "sub" }, `${K.map(k => k.label).join("・")} を同じ入力・同じ条件で比べた結果。${D.rows.length} 演算、${r.started.slice(0, 10)}`), busy ? el("p", { class: "warn" }, `測定の間、機械がほかの仕事で忙しかった（始める前 ${Math.round(100 * r.load)}%、測定中の中央値 ${Math.round(100 * r.busy)}%）。時間は目安として読む。`) : null),
    bar, tiles(R), outcomes(R), base(), table(R), spread(R), scatter(R), disputes(R), failures(R), slowest(R), files(R), conditions()].filter(Boolean)); scrollTo(0, y); }
draw();
