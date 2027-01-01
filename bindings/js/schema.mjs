// schema.mjs - the types (cad.d.ts) and the list (COMMANDS.md) of the commands, from what geonel_cad_schema() says
const lower = (s) => s[0].toLowerCase() + s.slice(1);
const TYPES = { n: "number", i: "number", b: "boolean", p: "Point", P: "Point[]", S: "Curves", s: "Curve", C: "Curves | Point[]", c: "Curve | Point[]", f: "FaceRef", F: "FaceRef | FaceRef[]", E: "EdgeRef | Shape | (EdgeRef | Shape)[]",
  t: "PlaceRef", T: "PlaceRef[]", a: "PlaceRef", B: "Uint8Array", x: "string", G: "{ w: number; h: number; z: ArrayLike<number> }", k: "(number | { shape: Shape; point: number })[]", m: "{ point: number; to: Point; weight?: number }[]", I: "number[]" };
const typeOf = (p) => (p.kind === "e" ? p.words.map((w) => JSON.stringify(w)).join(" | ") : TYPES[p.kind]);
const optional = (p) => !p.required;
const defaultOf = (p) => (p.default === undefined ? "" : ` = ${JSON.stringify(p.default)}`);

export function types(commands) {
  const one = (c) => `  /** ${c.help} */\n  ${lower(c.name)}(args${c.params.every(optional) ? "?" : ""}: {\n${c.params.map((p) => `${p.default === undefined ? "" : `    /** default ${JSON.stringify(p.default)} */\n`}    ${p.name}${optional(p) ? "?" : ""}: ${typeOf(p)};\n`).join("")}  }): Promise<CadAnswer>;\n`;
  return `// written by bindings/js/build.mjs from the module: do not edit
export type Point = [number, number, number];
declare global { interface SymbolConstructor { readonly dispose: unique symbol } }  // (also where the libraries of the compiler do not name it yet)

/** A solid, a sheet, a curve, a point or a mesh that lives in the module. */
export interface Shape {
  /** Its number: what the from of faces() tells. No number comes twice in a module. */
  readonly id: number;
  readonly kind: "solid" | "sheet" | "curve" | "point" | "mesh";
  readonly faceCount: number;
  /** of a solid */
  readonly volume: number;
  /** of a curve */
  readonly length: number;
  readonly closed: boolean;
  box(): { min: Point; max: Point };
  area(): number;
  /** from: where the face comes from, whatever was done since: the shape it was made with and its number there. Two faces that became one have both, the parts of a divided one the same. */
  faces(): { face: number; point: Point; normal: Point; area: number; from: FaceOrigin[] }[];
  /** faces: those beside it, by number (one: of an open edge; the same twice: a seam) */
  edges(): { edge: number; kind: "convex" | "concave" | "smooth" | "seam" | "mixed" | "open"; angle?: number; length: number; begin: Point; middle: Point; end: Point; faces: number[] }[];
  /** triangles: three numbers of points each; faces: the face of each triangle */
  mesh(): { positions: Float32Array; normals: Float32Array; triangles: Uint32Array; faces: Uint32Array; lines: Float32Array };
  /** Read back and held against the shape before it is given out: throws if it is not the same. */
  toStep(): string;
  toStl(options?: MeshOptions): Uint8Array;
  toObj(options?: MeshOptions): string;
  delete(): void;
  [Symbol.dispose](): void;
}
/** A face as it was made: the shape (Shape.id) and its number there. offset: the shapes whose making moved it along its normals (Shell, OffsetSrf): the inner side of a wall is that of the outer one with the hollowed solid here. */
export interface FaceOrigin { shape: number; face: number; offset?: number[] }
/** How fine a mesh is: at most this far from the shape, and at most this angle (degrees) between neighbours; 0: of its own choice. */
export interface MeshOptions { distance?: number; angle?: number }
/** A curve: one that is there, or an edge of a solid or a sheet. */
export type Curve = Shape | { shape: Shape; edge: number } | { shape: Shape; near: Point };
export type Curves = Curve | Curve[];
/** A face, by its number (shape.faces()) or by a point near it. normal: which side is out, of an open sheet. */
export type FaceRef = { shape: Shape; face?: number; near?: Point; normal?: Point };
export type EdgeRef = { shape: Shape; edge?: number; near?: Point; radius?: number };
/** A place on a curve, an edge or a face. */
export type PlaceRef = { shape: Shape; near: Point; edge?: number; face?: number; value?: number; reverse?: boolean };

export interface CadAnswer {
  /** false: refused, with the reason. A broken shape is never returned. A wrong argument throws TypeError. */
  ok: boolean;
  kind: string;
  why: string;
  /** What the command made. The shapes given to it stay as they are. */
  shapes: Shape[];
  /** Of a command that answers in numbers. */
  values?: Record<string, any>;
  /** What else the engine tells of what it made (what was cut that nobody asked for, how thin a wall is). For the reader: the names may change. */
  notes?: Record<string, any>[];
}
export interface ReadAnswer { ok: boolean; kind: string; why: string; shapes: Shape[]; refused?: number }

export interface Cad {
  /** The solids, sheets, curves and points of a STEP file, in millimetres. */
  open(step: string | Uint8Array): Promise<ReadAnswer>;
  import(data: string | Uint8Array, format: "stl" | "obj"): Promise<ReadAnswer>;
  toStep(shapes: Shape | Shape[]): string;
  toStl(shapes: Shape | Shape[], options?: MeshOptions): Uint8Array;
  toObj(shapes: Shape | Shape[], options?: MeshOptions): string;
${commands.map(one).join("")}}
`;
}

export function list(commands) {
  return `# The commands of \`g.cad\` and \`geonel cad\`\n\n${commands.length} commands, named as in Rhino (\`g.cad.extrudeCrv(...)\`, \`geonel cad ExtrudeCrv\`). Lengths are millimetres, angles degrees.\n\n| Command | What it does | Arguments (= default) |\n|---|---|---|\n` +
    commands.map((c) => `| \`${lower(c.name)}\` | ${c.help.replace(/\|/g, "\\|")} | ${c.params.map((p) => `\`${p.name}\`${p.required ? "" : "?"}${defaultOf(p)}`).join(", ")} |`).join("\n") + "\n";
}
