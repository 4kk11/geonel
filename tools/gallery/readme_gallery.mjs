// node tools/gallery/readme_gallery.mjs <geonel-app.html> - the six pictures of "What it does" in README.md: the scene the app begins with and its samples, in a real Chrome without a window -> docs/media/made-*.png
// Needs Chrome and playwright-core, as app/try.mjs does (PLAYWRIGHT=<folder of playwright-core>).
import { createRequire } from "node:module"; import { pathToFileURL, fileURLToPath } from "node:url"; import { resolve } from "node:path";
const { chromium } = createRequire(import.meta.url)(process.env.PLAYWRIGHT ?? "playwright-core"), out = fileURLToPath(new URL("../../docs/media/", import.meta.url)), b = await chromium.launch({ channel: "chrome", headless: true });
try {
  const p = await b.newPage({ viewport: { width: 960, height: 640 }, deviceScaleFactor: 0.75 }); await p.addInitScript(() => localStorage.setItem("geonel.look", JSON.stringify({ ink: "#2a2b30", accent: "#f26a1b", dims: "off", grips: "off" }))); await p.goto(pathToFileURL(resolve(process.argv[2])).href); await p.waitForSelector("body[data-ready]"); await p.addStyleTag({ content: ".card,#dots,#hints,#grips,#dims,#note{visibility:hidden!important}" });
  // near: how close, against the view that shows all
  for (const [name, near] of Object.entries({ start: 0.56, case: 0.72, vase: 0.86, rail: 0.8, shade: 0.7, part: 0.74 })) {
    if (name !== "start") { await p.evaluate((k) => { document.querySelector("#open").click(); document.querySelector(`[data-sample="${k}"]`).click(); }, name); await p.waitForTimeout(300); await p.waitForFunction(() => !document.body.inert, null, { timeout: 60000 }); }
    await p.evaluate((k) => { const v = geonel.view; v.fit(v.scene().items.map((i) => i.g.box)); v.cam.far *= k; v.draw(); }, near); await p.waitForTimeout(400); await p.screenshot({ path: `${out}made-${name}.png` }); console.log(`made-${name}.png`); }
} finally { await b.close(); }
