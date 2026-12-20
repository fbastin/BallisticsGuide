// The error budget of lesson 01, computed with the guide's own solver.
//
// The case and every row are those of the manual's table tab:error_budget (chapter "Error
// Budget and Sensitivity Analysis"), which validation_bilan.jl regenerates with the Julia
// solver: budget.test.mjs checks that this file finds the same numbers with the JavaScript
// one. Nothing here is physics: the trajectories come from src/CompetitionBallistics.js.
//
// Units: the solver takes the shooter's units (grains, fps, yd, mph, °F) and returns metres;
// the functions below return metres too. The page converts for display.
import { ExteriorBallistics as E, BallisticUtils as U } from '../lib/ballistics.mjs';

export const YD = 0.9144;                 // m
export const IN = 0.0254;                 // m

// 6.5 Creedmoor, 140 gr, BC G7 0.311, 2700 fps, 1:8 twist, bullet 1.407 in (Berger), zero at 100 yd,
// ICAO standard atmosphere. Coriolis and spin drift are off: they are biases, studied apart.
// The trajectory runs a little past 1000 yd, for the range-estimation row.
export const CASE = Object.freeze({
  massGrains: 140, caliberIn: 0.264, bc: 0.311, dragModel: 'G7', muzzleVelFps: 2700,
  twistIn: 8, bulletLengthIn: 1.407, zeroRangeYd: 100, targetRangeYd: 1100,
  enableCoriolis: false, enableSpinDrift: false,
});

// The uncertainties of the manual's table, each one standard deviation.
export const SIGMA = Object.freeze({
  velocityFps: 10,        // shot-to-shot SD of careful handloads (Litz, high confidence)
  bcPct: 3,               // no published sigma: the repeatability of a measured BC
  windMph: 2,             // between Litz's medium and low confidence
  directionDeg: 10,       // assumed, no source
  temperatureF: 10,       // unmeasured change between the zero and the shot (ARL)
  rangeYd: 5,             // Litz, medium confidence
});
export const WIND_MPH = 10;               // the crosswind of the wind rows
export const DIRECTION_DEG = 60;          // the wind of the direction row comes from 60°

// ---------- trajectories ----------

const params = over => E.makeShotParams({ ...CASE, ...over });

// The launch angle of the nominal load. A rifle is zeroed once: when the velocity, the BC or
// the temperature change, the barrel keeps this angle and the impact moves. Re-zeroing for
// every variation would hide most of the vertical shifts (the manual did until v3.10).
export const THETA0 = E.findZeroAngle(params({}));
const sameAngle = over => {
  const p = params(over);
  return { ...p, elevationMoa: U.radToMoa(THETA0 - E.findZeroAngle(p)) };
};

// The value of `field` ('dropM', 'windageM', 'spinDriftM') at the ranges `xs` (m), read on
// a trajectory by linear interpolation between integration steps (less than a metre apart).
// The ranges may come in any order; NaN beyond the end of the trajectory.
export function along(traj, field, xs) {
  const out = [];
  let i = 1;
  for (const x of xs) {
    if (traj[i - 1].rangeM > x) i = 1;                  // a range shorter than the last one
    while (i < traj.length - 1 && traj[i].rangeM < x) i++;
    const a = traj[i - 1], b = traj[i];
    if (!(b.rangeM >= x)) { out.push(NaN); continue; }
    const f = (x - a.rangeM) / (b.rangeM - a.rangeM);
    out.push(a[field] + f * (b[field] - a[field]));
  }
  return out;
}

export const trajectory = over => E.solveTrajectory(params(over));
const trajectorySameAngle = over => E.solveTrajectory(sameAngle(over));

// ---------- the rows ----------

// Half the gap between the impacts at -sigma and +sigma: the finite-difference estimate of
// |dY/dp| sigma (the manual's equation eq:sensitivity, times sigma).
const halfGap = (lo, hi) => lo.map((v, k) => Math.abs(hi[k] - v) / 2);

// Range estimation. The elevation is dialled for the estimated range R + d while the target
// stands at R. The scope's correction is an ANGLE, a(x) = -dropM(x)/x (dropM is negative
// below the line of sight), so the shot passes R [a(R + d) - a(R)] above the point of aim,
// not drop(R + d) - drop(R): the latter also counts the line of sight coming down between
// R and R + d, and gave 4.5 in instead of 2.8 until manual v3.17. Positive: high.
export function rangeMiss(base, R, d) {
  const [hR, hRd] = along(base, 'dropM', [R, R + d]);
  return -R * (hRd / (R + d) - hR / R);
}

// Each row: its id, the axis it moves ('V' vertical, 'H' horizontal), and the shift at the
// ranges xs (m) for an uncertainty s, in the row's own unit.
export const ROWS = [
  { id: 'velocity', axis: 'V', unit: 'velocityFps',
    shift: (s, xs) => halfGap(along(trajectorySameAngle({ muzzleVelFps: 2700 - s }), 'dropM', xs),
                              along(trajectorySameAngle({ muzzleVelFps: 2700 + s }), 'dropM', xs)) },
  { id: 'bc', axis: 'V', unit: 'bcPct',
    shift: (s, xs) => halfGap(along(trajectorySameAngle({ bc: 0.311 * (1 - s / 100) }), 'dropM', xs),
                              along(trajectorySameAngle({ bc: 0.311 * (1 + s / 100) }), 'dropM', xs)) },
  { id: 'bcWind', axis: 'H', unit: 'bcPct',
    shift: (s, xs) => halfGap(along(trajectory({ bc: 0.311 * (1 - s / 100), windSpeedMph: WIND_MPH }), 'windageM', xs),
                              along(trajectory({ bc: 0.311 * (1 + s / 100), windSpeedMph: WIND_MPH }), 'windageM', xs)) },
  { id: 'wind', axis: 'H', unit: 'windMph',
    shift: (s, xs) => halfGap(along(trajectory({ windSpeedMph: WIND_MPH - s }), 'windageM', xs),
                              along(trajectory({ windSpeedMph: WIND_MPH + s }), 'windageM', xs)) },
  { id: 'windJump', axis: 'V', unit: 'windMph',
    shift: (s, xs) => halfGap(along(trajectory({ windSpeedMph: WIND_MPH - s }), 'dropM', xs),
                              along(trajectory({ windSpeedMph: WIND_MPH + s }), 'dropM', xs)) },
  { id: 'direction', axis: 'H', unit: 'directionDeg',
    shift: (s, xs) => halfGap(along(trajectory({ windSpeedMph: WIND_MPH, windAngleDeg: DIRECTION_DEG - s }), 'windageM', xs),
                              along(trajectory({ windSpeedMph: WIND_MPH, windAngleDeg: DIRECTION_DEG + s }), 'windageM', xs)) },
  { id: 'temperature', axis: 'V', unit: 'temperatureF',
    shift: (s, xs) => halfGap(along(trajectorySameAngle({ tempF: 59 - s }), 'dropM', xs),
                              along(trajectorySameAngle({ tempF: 59 + s }), 'dropM', xs)) },
  { id: 'range', axis: 'V', unit: 'rangeYd',
    shift: (s, xs) => {
      const base = trajectory({});
      return xs.map(R => Math.abs(rangeMiss(base, R, s * YD) - rangeMiss(base, R, -s * YD)) / 2);
    } },
];

// The shift of every row at the ranges xs, for the uncertainties `sigma` (default: the
// manual's). Returns { id: [m, m, ...] }.
export function budget(xs, sigma = SIGMA) {
  const out = {};
  for (const r of ROWS) out[r.id] = r.shift(sigma[r.unit], xs);
  return out;
}

// Root sum of squares: the standard deviation of a sum of independent errors.
export const rss = xs => Math.sqrt(xs.reduce((a, x) => a + x * x, 0));

// The vertical and horizontal totals of a budget, range by range.
export function totals(b, xs) {
  const pick = axis => ROWS.filter(r => r.axis === axis).map(r => r.id);
  const tot = ids => xs.map((_, k) => rss(ids.map(id => b[id][k])));
  return { V: tot(pick('V')), H: tot(pick('H')) };
}

// ---------- the simulation ----------

// One shot at R (m): `over` changes the inputs, d (m) is the error of the range estimate.
// The rifle keeps the nominal launch angle, the shooter dials the elevation the nominal
// trajectory gives for R + d, and nothing for the wind. Returns { v, h }, in metres.
function shoot(R, over, d, dope) {
  const p = sameAngle({ ...over, targetRangeYd: R / YD + 2 });
  p.elevationMoa += U.radToMoa(-dope(R + d));
  const t = E.solveTrajectory(p);
  return { v: along(t, 'dropM', [R])[0], h: along(t, 'windageM', [R])[0] };
}
// The dope, the elevation angle (rad) the nominal trajectory gives at each range x, up to
// `maxM` metres: far enough for every range the shooter may estimate.
const dopeOf = maxM => {
  const nominal = trajectory({ targetRangeYd: maxM / YD + 10 });
  return x => along(nominal, 'dropM', [x])[0] / x;
};

// Shots fired at a target at R (m), every input drawn at random: velocity, BC, temperature,
// crosswind speed (10 mph from the left on average) and the range estimate, each normal with
// the standard deviations `sigma`. The wind direction stays at 90°, where it moves nothing:
// the table's direction row assumes another wind (from 60°), not this one.
//
// The rifle keeps the launch angle of the nominal load; the shooter dials the elevation the
// nominal trajectory gives for the range he estimates, and nothing for the wind. Returns
// [{ v, h }], the impacts in metres; meanImpact(R) gives the point they scatter around.
//
// `rng` is a generator with a normal(mu, sigma) method (lib/random.mjs). The page draws its
// shots a few at a time, so the function takes a count and can be called again.
export function simulateShots(R, sigma, n, rng) {
  const dope = dopeOf(R + 8 * sigma.rangeYd * YD);       // a draw beyond 8 sigma has odds below 1e-15
  const out = [];
  for (let k = 0; k < n; k++) {
    const d = rng.normal(0, sigma.rangeYd) * YD;
    out.push(shoot(R, {
      muzzleVelFps: rng.normal(2700, sigma.velocityFps),
      bc: 0.311 * (1 + rng.normal(0, sigma.bcPct) / 100),
      tempF: rng.normal(59, sigma.temperatureF),
      windSpeedMph: rng.normal(WIND_MPH, sigma.windMph),
    }, d, dope));
  }
  return out;
}

// Where the nominal load hits in the mean wind, with the range known: the centre the
// simulated shots scatter around. Its vertical is not zero: 10 mph of crosswind also moves
// the bullet up or down (the wind jump, about 3.5 in here), and the shooter holds for the
// wind he reads, not for its jump.
export const meanImpact = R => shoot(R, { windSpeedMph: WIND_MPH }, 0, dopeOf(R));

// ---------- the biases ----------

// Spin drift and Coriolis are not uncertainties: the solver computes them, the shooter
// dials them out. Their size at the ranges xs (m).
export function biases(xs) {
  const spin = along(trajectory({ enableSpinDrift: true }), 'spinDriftM', xs).map(Math.abs);
  const base = along(trajectory({}), 'dropM', xs);
  const east = along(trajectory({ enableCoriolis: true, azimuthDeg: 90 }), 'dropM', xs);
  const north = along(trajectory({ enableCoriolis: true }), 'windageM', xs);
  return {
    spinDrift: spin,
    coriolisV: east.map((v, k) => Math.abs(v - base[k])),
    coriolisH: north.map(Math.abs),
  };
}

// Cant: a rifle tilted by c, its barrel pointing theta above the line of sight, throws the
// bullet sideways by about R sin(theta) sin(c) (ARL-TR-2065 counts sigma = 1°).
export function cantShift(R, cantDeg) {
  const base = trajectory({});
  const [h] = along(base, 'dropM', [R]);
  const theta = THETA0 - h / R;           // the barrel's angle above the line of sight
  return R * Math.sin(theta) * Math.sin(cantDeg * Math.PI / 180);
}
