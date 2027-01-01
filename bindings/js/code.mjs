// "geonel/code": the words a model is written with. They are there for the editor (code.d.ts); a model is read by
// `npx geonel run model.ts` or by "geonel/reader" and never run as a program, so here they only say that.
const word = (name) => () => { throw new Error(`${name}: a model is not run by itself. Use: npx geonel run <file>, or the workshop of "geonel/reader"`); };
export const box = word("box"), cylinder = word("cylinder"), sphere = word("sphere"), extrude = word("extrude"), hole = word("hole"), slot = word("slot"), part = word("part"), edge = word("edge"), edges = word("edges");
