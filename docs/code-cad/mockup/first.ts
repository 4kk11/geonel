import { box, cylinder, sphere, part, edge } from "geonel/code";

const width = 80; // 板の幅
const holeR = 3; // ねじ穴の半径

const box1 = part(box({ corner: [0, 0, 0], width, depth: 54, height: 10 })); // 板
const cylinder1 = part(cylinder({ center: [28, 27, 0], radius: 10, height: 26 })); // ボス
box1.add(cylinder1); // ボスを板に足す
for (let i = 0; i < 2; i++) {
  box1.cut(cylinder({ center: [width - 12, 12 + i * 30, -5], radius: holeR, height: 20 }));
} // ねじ穴
const fillet1 = box1.fillet(edge(cylinder1.side, box1.top), { radius: 4 }); // ボスの根元
const fillet2 = box1.fillet(edge(cylinder1.side, cylinder1.top), { radius: 2 }); // ボスの上端
