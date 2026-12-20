// What twist is needed? Miller's rule turned around, then checked, and Greenhill's rule.
import { sg, twistFor, greenhill } from "../stabilite.mjs";

for (const target of [1.5, 2]) {
  const twist = twistFor(target);                      // inches per turn
  console.log(`For Sg = ${target.toFixed(1)}: one turn in ${twist.toFixed(2)} in; check, Sg = ${sg({ twistIn: twist }).toFixed(2)}`);
}
const g = greenhill();                                 // 150 d² / L
console.log(`Greenhill's rule: one turn in ${g.toFixed(2)} in, where Miller finds Sg = ${sg({ twistIn: g }).toFixed(2)}`);
for (const twist of [7, 7.5, 8]) console.log(`Usual 1:${twist} twist: Sg = ${sg({ twistIn: twist }).toFixed(2)}`);
