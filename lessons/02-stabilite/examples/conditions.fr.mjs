// Sg selon la température et l'altitude, pour le canon actuel (1:7,5″) et pour le 1:8″.
// L'altitude donne la pression de l'atmosphère standard OACI à cette hauteur.
import { sgAt, tempForSg } from "../stabilite.mjs";

const f = x => x.toFixed(2).replace(".", ",");
const colonnes = [[7.5, 0], [8, 0], [8, 1000], [8, 2000]];    // [pas, altitude en m]
console.log("Temp.    " + colonnes.map(([p, a]) => `1:${String(p).replace(".", ",")} à ${a} m`.padStart(14)).join(""));
for (const tempC of [-10, 0, 15, 30]) {
  const ligne = colonnes.map(([twistIn, altM]) => f(sgAt({ twistIn }, { tempC, altM })).padStart(14)).join("");
  console.log(`${String(tempC).padStart(4)} °C  ${ligne}`);
}

// Sg varie comme la température absolue : il franchit 1,5 à une température bien définie.
for (const [twistIn, altM] of [[7.5, 0], [8, 0], [8, 1000]]) {
  const t = tempForSg(1.5, { twistIn }, altM);
  console.log(`1:${String(twistIn).replace(".", ",")} à ${altM} m : Sg = 1,5 à ${t.toFixed(1).replace(".", ",")} °C ; plus froid, la balle est marginale`);
}
