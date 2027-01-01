import { box, cylinder, extrude, part, edge } from "geonel/code";

const thick = 6; // 板の厚み
const holeR = 3; // 穴の半径

const plate = part(box({ width: 60, depth: 40, height: thick })); // 底板
const wall = part(box({ corner: [0, 34, 0], width: 60, depth: 6, height: 40, on: plate.top })); // 立て板
plate.add(wall);
const rib = part(extrude([[0, 0], [0, 24], [-24, 0]], { at: [0, 34, thick], into: plate.left, offset: 27, height: 6 })); // リブ
plate.add(rib);
for (const x of [12, 48]) {
  plate.cut(cylinder({ center: [x, 14, 0], radius: holeR, into: plate.top }));
  plate.cut(cylinder({ center: [x, 0, 32], radius: holeR, into: wall.front }));
} // ねじ穴
plate.fillet([edge(plate.front, plate.left), edge(plate.front, plate.right)], { radius: 8 }); // 底板の角
plate.chamfer(edge(wall.front, wall.top), { distance: 1 }); // 立て板の上
