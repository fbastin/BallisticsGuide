// Le facteur de stabilité de Miller pour la Berger 105 gr du manuel, calculé à la main,
// puis par la bibliothèque du guide (celle du calculateur et de l'outil de pas de tireur.org).
import { CASE } from "../stabilite.mjs";
import { BallisticUtils as U } from "../../lib/ballistics.mjs";

const { massGr: m, caliberIn: d, bulletLengthIn: L, muzzleVelFps: v } = CASE;  // 105 gr, 0,243″, 1,256″, 2670 fps

function miller(pas) {               // pas en pouces par tour
  const l = L / d;                   // longueur en calibres : 5,169
  const t = pas / d;                 // pas en calibres par tour
  const sg = 30 * m / (t ** 2 * d ** 3 * l * (1 + l ** 2));
  return sg * Math.cbrt(v / 2800);   // correction de vitesse ; air standard : T/T0 = P0/P = 1
}

const f = x => x.toFixed(2).replace(".", ",");
for (const pas of [7.5, 8]) {
  const bibliotheque = U.millerStability({ ...CASE, twistIn: pas });
  console.log(`Pas de 1:${String(pas).replace(".", ",")}″ : Sg = ${f(miller(pas))} à la main, ${f(bibliotheque)} par la bibliothèque`);
}
console.log(`Rapport des deux : ${f(miller(7.5) / miller(8))}, soit (8 / 7,5)² = ${f((8 / 7.5) ** 2)}`);
