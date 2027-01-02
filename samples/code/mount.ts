import { box, cylinder, hole, part } from "geonel/code";

const width = 80; // 板の幅
const depth = 50; // 板の奥行き
const edgeGap = 10; // 端から穴まで

const plate = part(box({ width, depth, height: 8 })); // 板
const boss = plate.add(cylinder({ on: plate.top, radius: 12, height: 10, from: [[[plate.left, plate.right], 0], [[plate.front, plate.back], 0]] })); // 真ん中のボス
plate.cut(hole({ origin: boss.side, into: boss.top, radius: 5 })); // ボスと同じ中心の穴
plate.cut(hole({ center: [8.5, 0, 0], origin: boss.side, into: boss.top, radius: 1.25, height: 6 }), { repeat: { count: 4, around: boss.side } }); // その回りのねじ穴
plate.cut(hole({ into: plate.top, radius: 2.5, from: [[plate.right, edgeGap], [plate.back, edgeGap]] }), { repeat: [{ across: [plate.left, plate.right] }, { across: [plate.front, plate.back] }] }); // 四隅の穴
