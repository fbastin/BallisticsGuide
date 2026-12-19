// The error budget at 1000 yd: every row, then the root sum of squares on each axis.
// Change the standard deviations in SIGMA (for example rangeYd: 25, no rangefinder) and run again.
import { budget, totals, ROWS, SIGMA, YD, IN } from "../budget.mjs";

const sigma = { ...SIGMA };   // velocityFps 10, bcPct 3, windMph 2, directionDeg 10, temperatureF 10, rangeYd 5
const R = 1000 * YD;

const b = budget([R], sigma);
const t = totals(b, [R]);
const inch = m => (m / IN).toFixed(2) + " in";

for (const axis of ["V", "H"]) {
  console.log(axis === "V" ? "Vertical" : "Horizontal");
  for (const r of ROWS.filter(r => r.axis === axis)) {
    const share = b[r.id][0] ** 2 / t[axis][0] ** 2;     // the share of the axis's variance
    console.log("  ", r.id.padEnd(12), inch(b[r.id][0]).padStart(9), (100 * share).toFixed(0).padStart(4), "%");
  }
  console.log("   total       ", inch(t[axis][0]).padStart(9), "\n");
}
