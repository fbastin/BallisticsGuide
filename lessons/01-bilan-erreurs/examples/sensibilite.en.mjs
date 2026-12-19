// How far does the impact move when the muzzle velocity varies by ±10 fps?
// The trajectories come from the guide's solver, the one of the tireur.org calculator.
import { CASE, THETA0, along, YD, IN } from "../budget.mjs";
import { ExteriorBallistics as E, BallisticUtils as U } from "../../lib/ballistics.mjs";

const R = 1000 * YD;          // the target: 1000 yd, in metres
const sigma = 10;             // the velocity's standard deviation, in fps

// The drop at R of a shot fired at velocity v (fps). The rifle was zeroed once, with the
// nominal load of 2700 fps: it keeps its launch angle THETA0 whatever the velocity of the
// shot. The elevation is therefore corrected by the gap between THETA0 and the angle that
// would zero this very shot.
function impact(v) {
  const p = E.makeShotParams({ ...CASE, muzzleVelFps: v });
  p.elevationMoa = U.radToMoa(THETA0 - E.findZeroAngle(p));
  return along(E.solveTrajectory(p), "dropM", [R])[0];
}

const low = impact(2700 - sigma), high = impact(2700 + sigma);
const shift = Math.abs(high - low) / 2;
console.log("Drop below the line of sight at 2690 fps:", (low / IN).toFixed(1), "in");
console.log("Drop below the line of sight at 2710 fps:", (high / IN).toFixed(1), "in");
console.log("Shift for σ = 10 fps:", (shift / IN).toFixed(2), "in");
console.log("Sensitivity:", (shift / sigma / IN).toFixed(3), "in per fps");
