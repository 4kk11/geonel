import { cone, extrude, hole, part, revolve, via, edge } from "geonel/code";

const shaft = 6, radius = 18, height = 22, grips = 8;

// half of its section: [distance from the axis, height]; via bends the line it stands in
const knob = part(revolve([[0, 0], [radius, 0], [radius, height - 6], via([radius - 3, height - 2]), [radius - 9, height], [0, height]]));
knob.cut(hole({ center: [0, 0, 0], into: knob.sides[0], radius: shaft / 2, height: 14 })); // for the shaft
const grip = extrude([[radius - 2, -2.5], [radius + 2, -2.5], [radius + 2, 2.5], [radius - 2, 2.5], via([radius - 4, 0])], { at: [0, 0, 3], height });
knob.cut(grip, { repeat: { count: grips, around: [0, 0, 0] } }); // for the fingers
knob.add(cone({ center: [0, 0, 0], on: knob.sides[3], radius: 3, topRadius: 1.5, height: 1.5 })); // the middle
knob.chamfer(edge(knob.sides[0], knob.sides[1]), { distance: 0.5 }); // the foot
