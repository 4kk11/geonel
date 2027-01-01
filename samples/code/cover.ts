import { box, cylinder, part, edge } from "geonel/code";
import { bolt, size } from "./bolt.ts"; // the bolts that hold it

const width = 90, depth = 60, height = 20, wall = 2;
const corners = [[8, 8], [width - 8, 8], [8, depth - 8], [width - 8, depth - 8]];

const cover = part(box({ width, depth, height }));
cover.fillet([edge(cover.front, cover.left), edge(cover.front, cover.right), edge(cover.back, cover.left), edge(cover.back, cover.right)], { radius: 6 }); // the corners
cover.shell(cover.bottom, { thickness: wall }); // hollow, open below
for (const [x, y] of corners) cover.add(cylinder({ center: [x, y, 0], radius: size / 2 + 2, height: height - 1 })); // pillars for the bolts
for (const [x, y] of corners) cover.cut(cylinder({ center: [x, y, -1], radius: size / 2 + 0.25, height: height + 2 })); // and their holes
bolt.move([width + 20, 0, 0]); // one beside it
