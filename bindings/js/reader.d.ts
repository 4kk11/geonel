import type { Cad, Shape } from "./cad.js";

/** "geonel/reader": reads the text of a model ("geonel/code"), has geonel make it, and writes changes back into the text. */
export type Files = (from: string, path: string) => { name: string; text: string } | null;
export interface ReadOptions { /** of what is said: "en" (default) or "ja" */ lang?: "en" | "ja"; /** the name of the text */ file?: string; /** the files it imports */ files?: Files }
export interface Place { start: number; end: number }
export interface ModelStep { op: string; args: Record<string, unknown>; on: ModelStep[]; off: boolean; /** where it is written: in this file */ node: Place; file: string; row: number; nth: number }
/** A statement that makes something, or that could not be read. */
export interface Row extends Place { id: number; var?: string; /** the comment behind it */ title: string; steps: ModelStep[]; loop?: boolean; error: { why: string; code: string; node: Place | null; inner: { file: string; at: Place | null } | null } | null }
export interface Model { rows: Row[]; steps: ModelStep[]; consts: ({ name: string; value: number; title: string } & Place)[]; /** the text is not finished, or not of the part of the language that is read */ syntax: { at: number; end: number; why: string; code: string } | null }
/** Reads a text. Nothing in it is run. */
export function readModel(text: string, options?: ReadOptions): Model;

export interface Failure { row: number; nth: number; step: ModelStep; why: string; code: string; kind: string; at: [number, number] | null; /** in geonel's own words */ more?: string }
export interface Solids { /** every step was done */ ok: boolean; model: Model; syntax?: Model["syntax"]; /** geonel stopped; the next call starts anew */ dead?: boolean; why?: string;
  /** the parts that are not used in another one; they belong to the workshop: do not delete them */ bodies?: { name: string; /** the solids it is made of: more than one if some of it lies apart */ solids: Shape[]; /** all of it: its one solid, or what is the same of several */ shape: Pick<Shape, "volume" | "faceCount" | "box" | "area"> }[];
  /** steps that could not be done: the thing went on without them */ fails?: Failure[]; /** steps that were done and leave a part in several pieces */ notes?: Failure[]; /** how often geonel was asked */ ran?: number; steps?: number }
/** Makes models, and keeps what it made: a text that changed asks geonel only for what is new. */
export function workshop(cad: Cad, options?: Pick<ReadOptions, "lang" | "files">): { solids(text: string, file?: string): Promise<Solids> };
