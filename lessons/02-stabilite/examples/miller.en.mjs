// Miller's stability factor for the manual's Berger 105 gr, computed by hand, then by the
// guide's library (the one behind tireur.org's calculator and twist tool).
import { CASE } from "../stabilite.mjs";
import { BallisticUtils as U } from "../../lib/ballistics.mjs";

const { massGr: m, caliberIn: d, bulletLengthIn: L, muzzleVelFps: v } = CASE;  // 105 gr, 0.243 in, 1.256 in, 2670 fps

function miller(twist) {             // twist in inches per turn
  const l = L / d;                   // length in calibers: 5.169
  const t = twist / d;               // twist in calibers per turn
  const sg = 30 * m / (t ** 2 * d ** 3 * l * (1 + l ** 2));
  return sg * Math.cbrt(v / 2800);   // velocity correction; standard air: T/T0 = P0/P = 1
}

for (const twist of [7.5, 8]) {
  const library = U.millerStability({ ...CASE, twistIn: twist });
  console.log(`1:${twist} twist: Sg = ${miller(twist).toFixed(2)} by hand, ${library.toFixed(2)} from the library`);
}
console.log(`Ratio of the two: ${(miller(7.5) / miller(8)).toFixed(2)}, that is (8 / 7.5)² = ${((8 / 7.5) ** 2).toFixed(2)}`);
