import { cylinder, part, edge } from "geonel/code";
export const size = 6;
export const bolt = part(cylinder({ center: [0, 0, -12], radius: size / 2, height: 20 }));
const head = bolt.add(cylinder({ center: [0, 0, 8], radius: size, height: 4 }));
bolt.chamfer(edge(head.side, head.top), { distance: 0.5 });
