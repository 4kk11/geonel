// report.js - what went wrong or took long, written down so that it can be asked again just as it was (tools/app/reports.mjs; the form: app/README.md). It stands before main.js and uses its engine, STORE, meshes.
// By itself: what was refused, stopped, broke, or took longer than SLOW. Of one operation (from the beginning of a command to its end, one drag) no more than one: what is refused while a number is being typed
// is no failure, so a refusal of what was only looked at counts when it stood for a while. By hand: "おかしい", for what came out wrong.
// Where they go: to the server that gave this page (tools/cad.mjs, on this computer), and to nobody else. Opened as a file, the page keeps them until they are saved by hand.
// Where a shape comes from is kept with it. A file of STEP, STL or OBJ, a picture, a font: what is made of it, and all that is drawn while it is there (points snap to it), is "file". What is not known is "unknown".
const REPORT = (() => {
  const FORMAT = 1, SLOW = 2000, STAND = 1000, MANY = 30, MOST = 100e6, BIG = 40e6, ROWS = 5000;
  // said of what was chosen or typed, not of a shape: no failure while one is still at it
  const USUAL = new Set(["blank", "dot", "input", "long", "nofile", "nofont", "nopoly", "opened", "poly", "sheet", "solid", "stepless", "wire"]);
  const rows = new Map(), seen = new Set(), kept = []; let outside = false, op = {}, count = 0, lost = 0;
  // the question alone, without the numbers it goes by on this page. A file, a font, a picture is never part of it: only that there was one
  const alien = (c) => c.open != null || c.file != null || !!c.font || !!c.picture, bare = (c) => ({ ...(c.op != null ? { op: c.op } : {}), ...(c.temp != null ? { temp: c.temp } : {}), ...(alien(c) ? { file: true } : {}), args: alien(c) ? [] : Array.from(c.args ?? []) });
  const question = (m) => (m.write ? { write: [...m.write], ...(m.as ? { as: m.as, fine: m.fine } : {}) } : m.look ? { look: [...m.look], plane: m.plane ?? null } : { calls: m.calls.map(bare), out: m.out, plane: m.plane ?? null });
  const idsOf = (m) => [...new Set(m.write ?? m.look ?? m.calls.flatMap((c) => (alien(c) ? [] : Array.from(c.args ?? []).filter((a) => a >= 10000 && (rows.has(a) || meshes.has(a))))))];
  const kindOf = (x) => (x.dot ? "dot" : x.wire ? "wire" : x.poly ? "poly" : x.sheet ? "sheet" : "solid"), sum = (x) => ({ id: x.id, kind: kindOf(x), faces: x.faces, volume: x.volume, length: x.length, closed: x.closed });
  const answer = (r, wall) => ({ ok: !!r.ok, ...(r.ok ? { made: (r.made ?? []).map(sum) } : { kind: r.kind, why: String(r.why ?? "") }), ms: r.ms ?? null, wall: Math.round(wall) });
  // the steps that led to these things, the first one first
  function steps(ids) { const l = new Set(), go = (id) => { const s = rows.get(id); if (!s || l.has(s)) return; for (const x of s.uses) go(x); l.add(s); }; ids.forEach(go); return [...l].sort((a, b) => a.out - b.out); }
  // (each step of the history knows whether a file was there: what is undone brings back its shapes, and the plane that was laid on one of them)
  const near = () => outside || now.list.some((o) => rows.get(o.id)?.origin !== "app"), back = (s) => { outside ||= !!s.outside; };
  const origin = (ids, m, from) => { if (m?.calls?.some(alien)) return "file"; const l = ids.map((id) => rows.get(id)?.origin ?? "unknown"); return from || near() || l.includes("file") ? "file" : l.includes("unknown") ? "unknown" : "app"; };
  function shape(id) { const g = meshes.get(id), s = { id, ...(g ? { ...sum(g), id } : {}) }; if (STORE.packs.has(id)) { const b = STORE.whole(id); if (b.length <= BIG) s.bytes = b; else s.big = b.length; } return s; }
  const plainly = (v) => Object.fromEntries(Object.entries(v ?? {}).filter(([k, x]) => k !== "text" && (typeof x === "number" || typeof x === "boolean" || (typeof x === "string" && x.length < 20))));
  const write = (what, by, m, a, more = {}, from = false) => { const ids = m ? idsOf(m) : []; return { format: FORMAT, what, at: new Date().toISOString(), app: ABOUT, command: by?.name ?? null, label: by?.label ?? null, values: plainly(by?.v), question: m ? question(m) : null, answer: a, origin: origin(ids, m, from), steps: steps(ids).map(({ calls, out, plane, ids: made }) => ({ calls, out, plane, ids: made })), shapes: ids.map(shape), ...more }; };
  const who = () => (cmd ? { name: cmd.name, label: cmd.C.label, v: { ...cmd.v } } : null);

  // ---- on their way
  const b64 = (b) => { let s = ""; for (let i = 0; i < b.length; i += 0x8000) s += String.fromCharCode(...b.subarray(i, i + 0x8000)); return btoa(s); }, text = (x) => JSON.stringify(x, (k, v) => (v instanceof Uint8Array ? b64(v) : v)), size = (x) => [...x.shapes, ...(x.result ?? [])].reduce((n, s) => n + (s.bytes?.length ?? 0), x.picture?.length ?? 0);
  async function post(x) { try { const r = await fetch("/report", { method: "POST", headers: { "Content-Type": "application/json", "X-Geonel-Key": HOME.key }, body: text(x), credentials: "omit", redirect: "error" }); return r.ok; } catch { return false; } }
  function keep(x) { kept.push(x); while (kept.length > MANY || (kept.length > 1 && kept.reduce((n, y) => n + size(y), 0) > MOST)) { kept.shift(); ++lost; } }
  // (the page goes on first: the shapes are turned into text when nothing else is to be done)
  const idle = () => new Promise((ok) => (globalThis.requestIdleCallback ? requestIdleCallback(ok, { timeout: 2000 }) : setTimeout(ok, 50)));
  async function emit(x) { ++count; tell(); await idle(); const there = HOME ? await post(x) : false; if (!there) keep(x); tell(); return there; }
  function tell() { const e = $("reports"); if (e) e.textContent = kept.length ? tr`保存していない記録 ${kept.length}` : count ? tr`記録 ${count}` : ""; }

  // ---- by itself
  const auto = (what, h) => { const key = asked(h.m.calls ?? [{ args: h.m.write ?? h.m.look }], h.m.plane), k = key && `${what} ${h.r.kind ?? ""} ${h.m.as ?? ""} ${key}`; if (k && seen.has(k)) return; if (k) seen.add(k); emit(write(what, h.by, h.m, answer(h.r, h.wall), {}, h.from)); };
  function settled(q, r) {
    const m = q.m; if (q.mend || m.aside || !(m.calls || m.write || m.look) || !document.body.dataset.ready) return; const now = performance.now(), wall = now - q.t0, h = { m, r, wall, by: who(), at: now, from: q.from || near() };
    if (op.now && q.t0 - op.now.at >= STAND) op.stood = op.now; op.now = null; if (m.calls && !m.keep && !m.quiet) op.last = h;
    const what = r.ok ? (wall > SLOW ? "slow" : null) : r.kind === "halted" ? "halted" : r.kind === "time" ? "slow" : r.kind === "stopped" || r.kind === "memory" ? "stopped" : "refused"; if (!what) return;
    if (r.ok || what === "refused") { if (!m.keep && !m.write && !m.look) { if (what === "slow") { if (!(op.slow?.wall > wall)) op.slow = h; } else if (!USUAL.has(r.kind)) op.now = h; return; } }
    op.sent = true; auto(what, h); }
  // an operation is over, however it ended. What it used is still there
  function end() { const o = op; op = {}; if (o.sent) return; if (o.now && performance.now() - o.now.at >= STAND) o.stood = o.now; if (o.stood) auto("refused", o.stood); else if (o.slow) auto("slow", o.slow); }
  // what was made for good: where it comes from, and by what. (its inputs may be gone from the page by the time it is asked for)
  function made(calls, out, plane, r, wall, from) { const m = { calls, out, plane }, uses = idsOf(m); if (calls.some(alien) || near()) outside = true; const s = { calls: calls.map(bare), out, plane: plane ?? null, ids: r.made.map((x) => x.id), uses, origin: "app", by: who(), answer: answer(r, wall) }; s.origin = origin(uses, m, from); for (const id of s.ids) rows.set(id, s); while (rows.size > ROWS) rows.delete(rows.keys().next().value); }

  // ---- by hand
  // what can be told of: what is being looked at, then the steps from the last one back
  function choices() { const l = []; if (cmd && op.last) l.push({ name: tr`いま試している「${tr(cmd.C.label)}」`, h: op.last }); const all = [...past, now]; for (let i = all.length - 1; i > 0 && l.length < 30; --i) { const had = new Set(all[i - 1].list.map((o) => o.id)), ids = all[i].list.map((o) => o.id).filter((id) => !had.has(id)); l.push({ name: `${titled(all[i].label)}${i === all.length - 1 ? tr("（直前）") : ""}`, ids }); } return l; }
  async function odd(c, words, withPicture) {
    let picture = null; if (withPicture) { try { picture = new Uint8Array(await (await view.shot(1600)).arrayBuffer()); } catch { /* the rest is worth keeping without */ } }
    const more = { note: words.slice(0, 1000), picture }; if (c.h) { const x = write("odd", c.h.by, c.h.m, answer(c.h.r, c.h.wall), more, c.h.from); return emit(x); }
    const s = [...new Set(c.ids.map((id) => rows.get(id)))], one = s.length === 1 && s[0] ? s[0] : null, x = write("odd", one?.by ?? { name: null, label: c.name }, one && { calls: one.calls, out: one.out, plane: one.plane }, one?.answer ?? null, more); if (!one) { x.origin = outside ? "file" : "unknown"; } else if (one.origin !== "app") x.origin = one.origin; x.result = c.ids.map(shape); return emit(x); }
  function card() { const l = choices(); fly(`<h4>${tr("おかしい形を記録する")}</h4>${l.length ? `<div class="r"><span>${tr("操作")}</span><select id="oddof">${l.map((c, i) => `<option value="${i}">${esc(c.name)}</option>`).join("")}</select></div><div class="r"><span>${tr("ひと言")}</span><input type="text" id="oddnote" maxlength="1000" placeholder="${tr("どこが変か（無くてもよい）")}"></div><div class="r"><span>${tr("画像")}</span><label><input type="checkbox" id="oddshot" checked> ${tr("いまの画面を付ける")}</label></div><p><button class="btn go" id="oddgo">${tr("記録する")}</button></p>` : `<p>${tr("まだ操作がありません。")}</p>`}<p>${HOME ? tr("記録はこの PC の中だけに置きます。") : tr("記録はこのページの中にあります。閉じると消えるので、ファイルに保存してください。")}</p>${kept.length ? `<p><button class="btn" id="oddsave">${tr`記録 ${kept.length} 件をファイルに保存`}</button></p>` : ""}${lost ? `<p>${tr`多すぎるので、古い ${lost} 件は捨てました。`}</p>` : ""}`, $("odd"));
    const f = $("fly"), r = $("odd").getBoundingClientRect(); f.style.left = `${$("left").getBoundingClientRect().right + 10}px`; f.style.top = "auto"; f.style.bottom = `${Math.max(12, Math.min(innerHeight - r.bottom - 9, innerHeight - 330))}px`; const go = async () => { const c = l[+$("oddof").value], w = $("oddnote").value, p = $("oddshot").checked; f.hidden = true; cv.focus({ preventScroll: true }); const there = await odd(c, w, p); note(there ? tr("記録しました") : HOME ? tr("保存係に届きません。「おかしい」からファイルに保存できます") : tr("記録しました。「おかしい」からファイルに保存できます")); };
    if (l.length) { $("oddgo").onclick = go; $("oddnote").onkeydown = (e) => { if (e.key === "Enter" && !e.isComposing) { e.preventDefault(); go(); } }; $("oddnote").focus(); } if (kept.length) $("oddsave").onclick = () => { f.hidden = true; save(); }; }
  // all that is kept here, as one file
  function save() { const n = kept.length, a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([`{"format":${FORMAT},"reports":[${kept.map(text).join(",\n")}]}`], { type: "application/json" })); a.download = `geonel-reports-${new Date().toISOString().slice(0, 19).replace(/\D/g, "")}.json`; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1e4); kept.length = 0; tell(); note(tr`記録 ${n} 件をファイルに書きました`); }
  return { settled, end, made, card, words: tell, back, outside: near, clean() { outside = false; now.outside = near(); }, state: () => ({ count, kept: kept.map((x) => JSON.parse(text(x))), outside, rows: rows.size, seen: seen.size }) }; })();
