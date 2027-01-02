/**
 * The words a geonel model is written with. A model is a text: constants, arithmetic, Math, if, for, and these words.
 * It is read, never run as a program: `npx geonel run model.ts -o model.step`. Lengths are millimetres.
 */
export type Point = readonly [x: number, y: number, z: number];

declare const face: unique symbol, edgeOf: unique symbol, shape: unique symbol;
/** A face by its name: it stays the same face when sizes change and after cuts, unions, roundings and hollowing. */
export interface Face { readonly [face]: true }
export interface EdgeRef { readonly [edgeOf]: true }
/** A shape to start from, or a tool for add, cut and common. Its faces have names. */
export interface Shape { readonly [shape]: true }
export interface Box extends Shape { readonly bottom: Face; readonly top: Face; readonly front: Face; readonly right: Face; readonly back: Face; readonly left: Face }
/** sides: in the order of the outline, the first between its first two corners. */
export interface Extrusion extends Shape { readonly bottom: Face; readonly top: Face; readonly sides: readonly Face[] }
/** sides: in the order of the outline, the first between its first two corners (a line on the axis makes no face). start, end: only if it does not go all round. */
export interface Revolution extends Shape { readonly sides: readonly Face[]; readonly start: Face; readonly end: Face }
/** top: only with a topRadius. */
export interface Cone extends Shape { readonly bottom: Face; readonly top: Face; readonly side: Face }
export interface Cylinder extends Shape { readonly bottom: Face; readonly top: Face; readonly side: Face }
export interface Sphere extends Shape { readonly side: Face }
/** side: all round. */
export interface Slot extends Shape { readonly bottom: Face; readonly top: Face; readonly side: Face }
/** bottom: its mouth; top: its far end; head, floor: of the wider part at the mouth. */
export interface Hole extends Shape { readonly bottom: Face; readonly top: Face; readonly side: Face; readonly head: Face; readonly floor: Face }
/** What a rounding, a chamfer or a hollowing made: its new faces. */
export interface Made { readonly face: Face }

/** off: the step stays written and is passed over. */
export interface Step { readonly off?: boolean }

/** What a thing is mirrored in: a flat face, half way between two parallel ones (it stays in the middle when sizes change), or a point and the direction the plane faces. */
export type Plane = Face | readonly [Face, Face] | { readonly at: Point; readonly normal: Point };

/**
 * The same again in other places: count of them in all, each `by` further than the last, or round a point (angle between two; left out: evenly all round.
 * around a face of something round: round its middle, wherever it is. axis; left out: the way the height of the tool points), or across a plane. A list: rows of rows. The faces have one name for all: edges(holes.side, plate.top) are all their rims.
 */
export type Repeat = { readonly count: number; readonly by: Point } | { readonly count: number; readonly around: Point | Face; readonly axis?: Point; readonly angle?: number } | { readonly across: Plane };
export interface Again extends Step { readonly repeat?: Repeat | readonly Repeat[] }

/** A thing that takes steps, one after another. The faces are those of the shape it began with. */
export type Part<S extends Shape = Shape> = Omit<S, typeof shape> & Steps;
export interface Steps {
  /** Another shape or part added to it. Gives back the faces of what was added. */
  add<T extends Shape | Part>(other: T, options?: Again): Faces<T>;
  /** Another shape or part taken out of it. */
  cut<T extends Shape | Part>(tool: T, options?: Again): Faces<T>;
  /** What it has in common with another shape or part. */
  common<T extends Shape | Part>(other: T, options?: Step): Faces<T>;
  fillet(edges: EdgeRef | readonly EdgeRef[], options: { readonly radius: number } & Step): Made;
  chamfer(edges: EdgeRef | readonly EdgeRef[], options: { readonly distance: number } & Step): Made;
  /** Hollowed: walls of this thickness, the given faces left open. */
  shell(open: Face | readonly Face[], options: { readonly thickness: number } & Step): Made;
  move(by: Point, options?: Step): this;
  /** Turned by so many degrees round a line: through around (left out: the origin) along axis (left out: upright). */
  turn(how: { readonly angle: number; readonly around?: Point; readonly axis?: Point } & Step): this;
  /** Its mirror image joined to it, as one thing with the same names on both sides; only: the image alone. */
  mirror(plane: Plane, options?: { readonly only?: boolean } & Step): this;
}
export type Faces<T> = Omit<T, keyof Steps | typeof shape>;

/**
 * Where the height points; left out: straight up. One of on, into and up. The width then runs level, the depth upwards on an upright face.
 * on a flat face: out of it. into it: into the body, and with no height given right through. The point is set down on the face,
 * so the shape goes along when the face moves; offset: so far from it, the way the height points.
 */
export interface Stand extends Place { readonly up?: Point; readonly on?: Face; readonly into?: Face; readonly offset?: number }
/**
 * Where it is, by what is beside it: it stays so when sizes change. What is not said here comes from its point (center, corner, at).
 * from: [[plate.right, 10], [plate.back, 12]]: so far inwards from these flat faces, measured along the face it stands on. In place of a face two
 * parallel ones: from half way between them, towards the second. Round things are measured to their centre; a box and an outline to the side
 * that looks to the face, and with two faces from their middle.
 * origin: a face of something round: the point is counted from its centre, [0, 0, 0] is the same centre.
 */
export interface Place { readonly from?: readonly (readonly [face: Face | readonly [Face, Face], distance: number])[]; readonly origin?: Face }
/** turn: round the height, through the corner (the centre, the start), in degrees. */
export interface Turn extends Stand { readonly turn?: number }
/** From its lower corner. Left out: 20 x 20 x 15 at the origin. */
export function box(size?: { readonly corner?: Point; readonly width?: number; readonly depth?: number; readonly height?: number } & Turn): Box;
declare const way: unique symbol;
export interface Via { readonly [way]: true }
/** Between two corners of an outline: the line between them is an arc then, through this point. It is no corner, and sides are counted as without it. */
export function via(point: readonly [x: number, y: number]): Via;
/** In the same place: an arc that goes on the way the line before it ends, with no corner between them. It stays so when the corners are moved. */
export function tangent(): Via;
/** Corners, joined by straight lines or (with a via or tangent between them) arcs, and closed by itself; one after the last corner bends the closing line. */
export type Outline = readonly (readonly [x: number, y: number] | Via)[];
/** An outline drawn from `at` on and pulled up. */
export function extrude(outline: Outline, size: { readonly at?: Point; readonly height?: number } & Turn): Extrusion;
/** An outline of [distance from the axis, height] turned round the axis, which goes through `at` and points up. angle: how far round, left out all round; turn: where it starts. */
export function revolve(outline: Outline, size?: { readonly at?: Point; readonly angle?: number } & Turn): Revolution;
/** Upright; center: of its lower circle. topRadius left out: it ends in a point. Left out: radius 10, height 20. */
export function cone(size?: { readonly center?: Point; readonly radius?: number; readonly topRadius?: number; readonly height?: number } & Stand): Cone;
/** Upright; center: of its lower circle. Left out: radius 8, height 20. */
export function cylinder(size?: { readonly center?: Point; readonly radius?: number; readonly height?: number } & Stand): Cylinder;
/** A hole to cut with, from its mouth on. headRadius: wider at the mouth, with headDepth as a flat seat (counterbore), else as a cone (countersink) of headAngle, left out 90. */
export function hole(size: { readonly center?: Point; readonly radius: number; readonly height?: number; readonly headRadius?: number; readonly headDepth?: number; readonly headAngle?: number } & Stand): Hole;
/** A long hole, round at both ends. length: over all; turn: degrees from the level direction. */
export function slot(size: { readonly center?: Point; readonly length: number; readonly width: number; readonly height?: number } & Turn): Slot;
/** Left out: radius 10. on a face: its centre is on it; with offset: 10 it lies on it. */
export function sphere(size?: { readonly center?: Point; readonly radius?: number; readonly on?: Face; readonly into?: Face; readonly offset?: number } & Place): Sphere;

export function part<S extends Shape>(shape: S): Part<S>;

/** end: the one that comes to this face too; near: the one nearest to this point; count: so many edges, no other number. */
export interface Which { readonly end?: Face; readonly near?: Point; readonly count?: number }
/** The edge between two faces. One edge is meant: if there is none, or there are more, the step is not done. */
export function edge(a: Face, b: Face, which?: Which): EdgeRef;
/** The edge nearest to a point. It can become another one when sizes change. */
export function edge(which: { readonly near: Point }): EdgeRef;
/** All edges between two faces, however many there are (with count: exactly so many). */
export function edges(a: Face, b: Face, which?: Which): EdgeRef;
