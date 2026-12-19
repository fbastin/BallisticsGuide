// 1000 coups à 1000 verges, toutes les entrées tirées au hasard : la dispersion simulée
// redonne-t-elle la somme quadratique ? (Quelques secondes.)
import { simulateShots, meanImpact, budget, rss, SIGMA, YD } from "../budget.mjs";
import { MRG32k3a } from "../../lib/random.mjs";

const R = 1000 * YD, N = 1000;
const rng = new MRG32k3a();                    // graine fixe : chaque exécution redonne les mêmes coups
const coups = simulateShots(R, SIGMA, N, rng);
const c = meanImpact(R);                       // le point visé, vent moyen compris

// Ce que prédit la somme quadratique (sans la ligne de direction : voir le texte).
const b = budget([R], SIGMA);
const sv = rss(["velocity", "bc", "windJump", "temperature", "range"].map(id => b[id][0]));
const sh = rss(["wind", "bcWind"].map(id => b[id][0]));

const ecartType = xs => {
  const m = xs.reduce((a, x) => a + x, 0) / xs.length;
  return Math.sqrt(xs.reduce((a, x) => a + (x - m) ** 2, 0) / (xs.length - 1));
};
const cm = m => (m * 100).toFixed(1).replace(".", ",") + " cm";
const pc = x => (100 * x).toFixed(1).replace(".", ",") + " %";
console.log("Écart-type vertical   :", cm(ecartType(coups.map(p => p.v))), " somme quadratique :", cm(sv));
console.log("Écart-type horizontal :", cm(ecartType(coups.map(p => p.h))), " somme quadratique :", cm(sh));

// La part des coups dans l'ellipse à k σ, contre 1 - exp(-k²/2) pour une loi normale.
const q = coups.map(p => ((p.v - c.v) / sv) ** 2 + ((p.h - c.h) / sh) ** 2);
for (const k of [1, 2]) {
  const dedans = q.filter(x => x <= k * k).length / N;
  console.log(`Dans l'ellipse à ${k} σ :`, pc(dedans), " théorie :", pc(1 - Math.exp(-k * k / 2)));
}
