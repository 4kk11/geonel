// the package as installed: `make npm-test` copies this beside build/npm-try/node_modules and runs it there
import { readFile } from "node:fs/promises";
import { load } from "geonel";

const file = (n) => readFile(new URL(`../../samples/geonel/rhino8_${n}.step`, import.meta.url));
const [box, ball] = await Promise.all(["box_mm", "ball_mm"].map(file));
for (const threads of ["auto", 1]) {
  const g = await load({ threads });
  const d = await g.boolean(box, ball, "difference"), f = await g.fillet(box, { radius: 1, all: true }), c = await g.chamfer(box, { distance: 1, all: true });
  for (const [what, r, faces] of [["difference", d, 8], ["fillet", f, 26], ["chamfer", c, 26]])
    if (!r.ok || r.faces !== faces) throw new Error(`${what}: ${r.kind} ${r.why} (faces: ${r.faces})`);
  const k = await g.cad.circle({ radius: 5 }), e = await g.cad.extrudeCrv({ curves: k.shapes, height: 10 });
  if (!e.ok || Math.abs(e.shapes[0].volume - 250 * Math.PI) > 1e-6 || !e.shapes[0].toStep().startsWith("ISO-10303-21")) throw new Error(`g.cad: ${e.kind} ${e.why}`);
  console.log(`npm package: ok, threads ${g.threads}`);
  g.close();
}
