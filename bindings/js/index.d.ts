import type { Cad } from "./cad.js";
export type * from "./cad.js";

/** The text of a STEP file, as a string or as its bytes. */
export type Step = string | Uint8Array;
export type Point = [number, number, number];

export interface LoadOptions {
  /** "auto" (default): as many as there are cores, at most 8. 1: without threads. Up to 64. */
  threads?: "auto" | number;
  /** How long the module with threads may take to start before the other is taken (default 30). */
  loadSeconds?: number;
  /** Texts larger than this together are refused (default 256 MiB). */
  maxBytes?: number;
}

export interface CommonOptions {
  /** Solids placed by the assembly of the file are moved to their places (default false). */
  placed?: boolean;
  /** Which neighbouring faces of the result become one (default "planes"). */
  merge?: "none" | "planes" | "all";
}

export interface Operand { read: boolean; faces: number; volume: number; why: string }
export interface Part { faces: number; volume: number; from: number; side: number }

/** A refusal is an answer (ok: false), not an exception. A wrong argument throws TypeError. */
export interface Answer {
  ok: boolean;
  /** true: the operation was solved and nothing is left. */
  empty: boolean;
  /** Why not, in one word ("" when ok). */
  kind: string;
  why: string;
  /** The result; "" unless ok and not empty. */
  step: string;
  /* The rest is missing where the call did not reach the engine (too large, out of memory, the module stopped). */
  volume?: number;
  faces?: number;
  solids?: number;
  unit?: string;
  unitInMetres?: number;
  unitStated?: boolean;
  placesDiffer?: boolean;
  /** How far the volumes miss their identity; -1: not told. */
  sums?: number;
  a?: Operand[];
  b?: Operand[];
  seconds?: { read: number; boolean: number; write: number; check: number };
}
export interface ManyAnswer extends Answer { parts?: Part[] }

export type EdgeSelection = {
  /** Edges with sharp corners standing out, hollow ones, or both. */
  convex?: boolean;
  concave?: boolean;
  all?: boolean;
  /** Each point takes the sharp edge nearest to it. */
  near?: Point[];
  /** Which solid of the file, from 0. */
  solid?: number;
};
export interface FilletOptions extends CommonOptions, EdgeSelection {
  radius?: number;
  /** By number (see edges()), with a radius of its own if wanted. */
  edges?: (number | { edge: number; radius?: number })[];
  /** For one edge: the radius changes from `radius` at its beginning to this at its end. */
  toRadius?: number;
  /** When refused, look for radii that can be solved for at most this long; they are told in `fits`. */
  fitSeconds?: number;
}
export interface ChamferOptions extends CommonOptions, EdgeSelection {
  distance?: number;
  edges?: (number | { edge: number; distance?: number })[];
}
export interface ShapedAnswer extends ManyAnswer {
  /** Places where a narrow face is gone and two blends meet in a sharp line. */
  ridges?: Point[];
  /** Corners whose shape depends on which edge is rounded first. */
  choices?: Point[];
  choiceOrders?: number[][];
  /** What was cut that nobody asked for. */
  beyond?: { wider: boolean; swallowed: number; cutEdges: number; cutFaces: number; cutDeep: number; cutAt: Point | null } | null;
  /** Of a refused fillet with fitSeconds: radii that were solved. */
  fits?: { together: boolean; edges: { edge: number; asked: number; radius: number }[] } | null;
}

export interface Edge {
  edge: number;
  kind: "convex" | "concave" | "smooth" | "seam" | "mixed";
  /** Degrees between the normals of the two faces. */
  angle: number;
  length: number;
  begin: Point;
  middle: Point;
  end: Point;
  faces: [number, number];
}
export interface EdgesAnswer { ok: boolean; kind: string; why: string; unit?: string; edges: Edge[] }

export type Operation = "union" | "intersection" | "difference";

export interface Geonel {
  /** The commands of the CAD by name: curves, solids, sweeps, lofts, edits and measures. Shapes stay in the module until close(). */
  readonly cad: Cad;
  readonly threads: number;
  /** Why there is only one thread ("" with more). */
  readonly why: string;
  readonly memory: number;
  /** Ends the threads and frees the memory; a later call starts anew. */
  close(): void;
  boolean(a: Step, b: Step, op: Operation, options?: CommonOptions & { solidA?: number; solidB?: number }): Promise<Answer>;
  many(op: Operation, a: Step[], b?: Step[], options?: CommonOptions): Promise<ManyAnswer>;
  split(a: Step[], cutters: Step[], options?: CommonOptions & { keep?: "all" | "front" | "back" }): Promise<ManyAnswer>;
  fillet(a: Step, options: FilletOptions): Promise<ShapedAnswer>;
  chamfer(a: Step, options: ChamferOptions): Promise<ShapedAnswer>;
  edges(a: Step, options?: { solid?: number; placed?: boolean }): Promise<EdgesAnswer>;
}

export function load(options?: LoadOptions): Promise<Geonel>;
