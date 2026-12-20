// Sg against temperature and altitude, for the present barrel (1:7.5 in) and for a 1:8 in.
// The altitude gives the pressure of the ICAO standard atmosphere at that height.
import { sg, pressureAt, tempForSg, toF, FT } from "../stabilite.mjs";

const columns = [[7.5, 0], [8, 0], [8, 3000], [8, 6000]];     // [twist, altitude in ft]
console.log("Temp.    " + columns.map(([t, a]) => `1:${t} at ${a} ft`.padStart(16)).join(""));
for (const tempF of [14, 32, 59, 86]) {
  const row = columns.map(([twistIn, ft]) => sg({ twistIn, tempF, pressureInhg: pressureAt(ft * FT) }).toFixed(2).padStart(16)).join("");
  console.log(`${String(tempF).padStart(4)} °F  ${row}`);
}

// Sg grows as the absolute temperature: it crosses 1.5 at a well-defined temperature.
for (const [twistIn, ft] of [[7.5, 0], [8, 0], [8, 3000]]) {
  const t = toF(tempForSg(1.5, { twistIn }, ft * FT));
  console.log(`1:${twistIn} at ${ft} ft: Sg = 1.5 at ${t.toFixed(1)} °F; colder, the bullet is marginal`);
}
