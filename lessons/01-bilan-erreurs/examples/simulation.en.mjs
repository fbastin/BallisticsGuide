// 1000 shots at 1000 yd, every input drawn at random: does the simulated dispersion give back
// the root sum of squares? (A few seconds.)
import { simulateShots, meanImpact, budget, rss, SIGMA, YD, IN } from "../budget.mjs";
import { MRG32k3a } from "../../lib/random.mjs";

const R = 1000 * YD, N = 1000;
const rng = new MRG32k3a();                    // fixed seed: every run gives the same shots
const shots = simulateShots(R, SIGMA, N, rng);
const c = meanImpact(R);                       // the point of aim, mean wind included

// What the root sum of squares predicts (without the direction row: see the text).
const b = budget([R], SIGMA);
const sv = rss(["velocity", "bc", "windJump", "temperature", "range"].map(id => b[id][0]));
const sh = rss(["wind", "bcWind"].map(id => b[id][0]));

const sd = xs => {
  const m = xs.reduce((a, x) => a + x, 0) / xs.length;
  return Math.sqrt(xs.reduce((a, x) => a + (x - m) ** 2, 0) / (xs.length - 1));
};
const inch = m => (m / IN).toFixed(2) + " in";
console.log("Vertical SD:  ", inch(sd(shots.map(p => p.v))), "  root sum of squares:", inch(sv));
console.log("Horizontal SD:", inch(sd(shots.map(p => p.h))), "  root sum of squares:", inch(sh));

// The share of the shots inside the k-sigma ellipse, against 1 - exp(-k²/2) for a normal law.
const q = shots.map(p => ((p.v - c.v) / sv) ** 2 + ((p.h - c.h) / sh) ** 2);
for (const k of [1, 2]) {
  const inside = q.filter(x => x <= k * k).length / N;
  console.log(`Inside the ${k} σ ellipse:`, (100 * inside).toFixed(1), "%, theory", (100 * (1 - Math.exp(-k * k / 2))).toFixed(1), "%");
}
