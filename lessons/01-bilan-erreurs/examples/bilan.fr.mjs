// Le bilan d'erreurs à 1000 verges : chaque ligne, puis la somme quadratique par axe.
// Changez les écarts-types de SIGMA (par exemple rangeYd: 25, sans télémètre) et relancez.
import { budget, totals, ROWS, SIGMA, YD } from "../budget.mjs";

const sigma = { ...SIGMA };   // velocityFps 10, bcPct 3, windMph 2, directionDeg 10, temperatureF 10, rangeYd 5
const R = 1000 * YD;

const b = budget([R], sigma);
const t = totals(b, [R]);
const cm = m => (m * 100).toFixed(1).replace(".", ",") + " cm";

for (const axe of ["V", "H"]) {
  console.log(axe === "V" ? "Vertical" : "Horizontal");
  for (const r of ROWS.filter(r => r.axis === axe)) {
    const part = b[r.id][0] ** 2 / t[axe][0] ** 2;        // la part de la variance de l'axe
    console.log("  ", r.id.padEnd(12), cm(b[r.id][0]).padStart(9), (100 * part).toFixed(0).padStart(4), "%");
  }
  console.log("   total       ", cm(t[axe][0]).padStart(9), "\n");
}
