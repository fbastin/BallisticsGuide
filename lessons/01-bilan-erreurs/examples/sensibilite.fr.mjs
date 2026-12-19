// De combien l'impact bouge-t-il quand la vitesse initiale varie de ±10 fps (±3 m/s) ?
// Les trajectoires viennent du solveur du guide, celui du calculateur de tireur.org.
import { CASE, THETA0, along, YD } from "../budget.mjs";
import { ExteriorBallistics as E, BallisticUtils as U } from "../../lib/ballistics.mjs";

const R = 1000 * YD;          // la cible : 1000 verges, soit 914,4 m
const sigma = 10;             // l'écart-type de la vitesse, en fps

// La chute à R d'un coup tiré à la vitesse v (en fps). L'arme a été réglée une fois, avec la
// charge nominale de 2700 fps : elle garde son angle de départ THETA0, quelle que soit la
// vitesse du coup. On corrige donc la hausse de la différence entre THETA0 et l'angle qui
// mettrait ce coup-là au zéro.
function impact(v) {
  const p = E.makeShotParams({ ...CASE, muzzleVelFps: v });
  p.elevationMoa = U.radToMoa(THETA0 - E.findZeroAngle(p));
  return along(E.solveTrajectory(p), "dropM", [R])[0];
}

const cm = m => (m * 100).toFixed(1).replace(".", ",") + " cm";
const bas = impact(2700 - sigma), haut = impact(2700 + sigma);
const ecart = Math.abs(haut - bas) / 2;
console.log("Chute sous la ligne de visée à 2690 fps :", cm(bas));
console.log("Chute sous la ligne de visée à 2710 fps :", cm(haut));
console.log("Écart dû à σ = 10 fps :", cm(ecart));
console.log("Sensibilité :", (ecart / sigma / 0.3048 * 100).toFixed(2).replace(".", ","), "cm par m/s de vitesse");
