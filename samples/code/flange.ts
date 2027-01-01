import { cylinder, hole, slot, part, edges } from "geonel/code";

const bolts = 6; // ボルトの数
const pitch = 32; // ボルトの並ぶ円の半径

const flange = part(cylinder({ radius: 42, height: 12 })); // 円板
flange.cut(hole({ into: flange.top, radius: 12 })); // 軸の穴
const bolt = flange.cut(hole({ center: [pitch, 0, 0], into: flange.top, radius: 3.3, headRadius: 5.5, headDepth: 6.5 }), { repeat: { count: bolts, around: [0, 0, 0] } }); // M6 の座ぐり
const long = flange.cut(slot({ center: [0, 21, 0], into: flange.top, length: 14, width: 5 }), { repeat: { count: 2, around: [0, 0, 0] } }); // 長穴
flange.chamfer(edges(bolt.head, flange.top), { distance: 0.5 }); // 座ぐりの口
