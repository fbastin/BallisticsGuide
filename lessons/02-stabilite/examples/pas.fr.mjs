// Quel pas faut-il ? La formule de Miller retournée, puis vérifiée, et la règle de Greenhill.
import { sg, twistFor, greenhill } from "../stabilite.mjs";

const f = (x, n = 2) => x.toFixed(n).replace(".", ",");
for (const cible of [1.5, 2]) {
  const pas = twistFor(cible);                       // en pouces par tour
  console.log(`Pour Sg = ${f(cible, 1)} : un tour en ${f(pas)}″ (${f(pas * 25.4, 0)} mm) ; vérification, Sg = ${f(sg({ twistIn: pas }))}`);
}
const g = greenhill();                                 // 150 d² / L
console.log(`Règle de Greenhill : un tour en ${f(g)}″, où Miller trouve Sg = ${f(sg({ twistIn: g }))}`);
for (const pas of [7, 7.5, 8]) console.log(`Pas courant de 1:${String(pas).replace(".", ",")}″ : Sg = ${f(sg({ twistIn: pas }))}`);
