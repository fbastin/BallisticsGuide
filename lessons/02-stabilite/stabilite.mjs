// The gyroscopic stability of lesson 02, computed with the guide's own formulas.
//
// The case is the manual's worked example (chapter "A Complete Worked Example", Step 2): a
// Berger 105 gr Hybrid Target in a 6mm BR, 1:7.5 twist, 2670 fps, whose Miller stability the
// manual finds to be 1.58. Nothing here is physics: Miller's rule, its inverse and Greenhill's
// rule are those of src/CompetitionBallistics.js (BallisticUtils), the ones the site's
// calculator and its twist tool use; the standard atmosphere is the library's too.
//
// Units: the library takes the shooter's units (grains, inches, fps, °F, inHg). The helpers
// below accept the French ones (°C, metres of altitude) and convert.
import { BallisticUtils as U, Atmosphere as A } from '../lib/ballistics.mjs';

export const IN = 0.0254;                   // m
export const FPS = 0.3048;                  // m/s
export const FT = 0.3048;                   // m
export const PA_PER_INHG = 3386.389;
export const toF = c => c * 9 / 5 + 32;
export const toC = f => (f - 32) * 5 / 9;

// The station pressure at an altitude, in the ICAO standard atmosphere (inHg). Miller's rule
// wants the pressure of the place, not the one weather reports bring back to sea level.
export const pressureAt = altM => A.stdPressure(altM) / PA_PER_INHG;

// The manual's bullet: 105 gr, .243 in, 1.256 in long (Berger's published length), 2670 fps.
export const CASE = Object.freeze({
  massGr: 105, caliberIn: 0.243, bulletLengthIn: 1.256, twistIn: 7.5, muzzleVelFps: 2670,
});

// The bullets of the figure, with their published lengths (Sierra's product pages, Berger's
// reference charts) and a usual twist and velocity: the table of the wiki page
// technique:stabilite_gyroscopique, whose Sg column stabilite.test.mjs checks.
export const BULLETS = Object.freeze([
  { id: '6mm-105', name: { fr: '6 mm, Berger 105 gr', en: '6mm, Berger 105 gr' }, ...CASE },
  { id: '223-77', name: { fr: '.223, Sierra 77 gr MK', en: '.223, Sierra 77 gr MK' },
    massGr: 77, caliberIn: 0.224, bulletLengthIn: 0.996, twistIn: 7, muzzleVelFps: 2750 },
  { id: '308-175', name: { fr: '.308, Sierra 175 gr MK', en: '.308, Sierra 175 gr MK' },
    massGr: 175, caliberIn: 0.308, bulletLengthIn: 1.240, twistIn: 10, muzzleVelFps: 2600 },
  { id: '308-155', name: { fr: '.308, Sierra 155 gr Palma', en: '.308, Sierra 155 gr Palma' },
    massGr: 155, caliberIn: 0.308, bulletLengthIn: 1.194, twistIn: 12, muzzleVelFps: 2950 },
  { id: '338-300', name: { fr: '.338, Berger 300 gr Hybrid', en: '.338, Berger 300 gr Hybrid' },
    massGr: 300, caliberIn: 0.338, bulletLengthIn: 1.819, twistIn: 9.4, muzzleVelFps: 2750 },
]);

// Miller's Sg for the case, changed by o (any argument of millerStability: twistIn, tempF,
// pressureInhg, muzzleVelFps, bulletLengthIn, or another bullet).
export const sg = (o = {}) => U.millerStability({ ...CASE, ...o });

// The same in the French conditions: temperature in °C, altitude in metres (standard pressure).
export const sgAt = (o = {}, { tempC = 15, altM = 0 } = {}) =>
  sg({ ...o, tempF: toF(tempC), pressureInhg: pressureAt(altM) });

// The twist (in inches per turn) that gives Sg = target: Miller's rule turned around.
export const twistFor = (target, o = {}) => U.millerTwistForSg({ ...CASE, ...o, sgTarget: target });

// Greenhill's rule, T = C d² / L, with C = 150 (or the 180 of the variant).
export const greenhill = (o = {}, C = 150) =>
  U.greenhillTwist(o.caliberIn ?? CASE.caliberIn, o.bulletLengthIn ?? CASE.bulletLengthIn, C);

// The temperature (°C) at which Sg reaches target, everything else in o held: Sg grows as
// the absolute temperature, so it is a rule of three on T in kelvins.
export function tempForSg(target, o = {}, altM = 0) {
  const s15 = sgAt(o, { tempC: 15, altM });
  return 288.15 * target / s15 - 273.15;
}

// The spin of the bullet at the muzzle: one turn per twist length travelled.
export const spinRevPerS = (o = {}) => {
  const { muzzleVelFps, twistIn } = { ...CASE, ...o };
  return muzzleVelFps * 12 / twistIn;
};

// The bullet length the library estimates from the weight, for jacketed match bullets.
export const lengthFromWeight = (o = {}) => {
  const { massGr, caliberIn } = { ...CASE, ...o };
  return U.bulletLengthFromWeight(massGr, caliberIn);
};
