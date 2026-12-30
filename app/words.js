// words.js - the words of the screen in two languages. The Japanese ones stand where they are used (app/commands.js, main.js, page.html, dashboard/tree/tree.json); app/en.js has the English for each.
//   tr("…")             the words in the language of the screen
//   tr`… ${x} …`        the same with something in between: in app/en.js its places are {0}, {1}, ...  {0|edge|edges}: the first where place 0 is 1, else the second
//   tr("上|視点")        one Japanese word that is two in English: what stands behind the | is told to nobody, it only keeps the two apart
// What has no English is shown as it stands (names that the user gave); app/test.mjs fails where words of ours have none. Whatever is kept (names of things, the history, a setting) is kept in Japanese and
// told by tr when it is shown, so that it follows when the language is changed
const WORDS = { lang: "ja" };
const tr = (s, ...x) => {
  if (typeof s === "string") return !Object.hasOwn(EN, s) ? s : WORDS.lang === "en" ? EN[s] : s.split("|")[0];
  if (WORDS.lang !== "en") return s.reduce((t, w, i) => t + x[i - 1] + w);
  const k = s.reduce((k, w, i) => `${k}{${i - 1}}${w}`), t = EN[k]; if (!Object.hasOwn(EN, k)) return s.reduce((a, w, i) => a + x[i - 1] + w);
  return t.replace(/\{(\d+)(?:\|([^|{}]*)\|([^|{}]*))?\}/g, (_, i, one, many) => (one == null ? x[i] : String(x[i]) === "1" ? one : many)); };
// "auto": Japanese for who has it before English among the languages of the browser, English for everybody else
const spoken = (want, has) => (want === "ja" || want === "en" ? want : /^(ja|en)/i.exec(has.find((l) => /^(ja|en)\b/i.test(l)) ?? "en")[1].toLowerCase());
globalThis.tr = tr;
