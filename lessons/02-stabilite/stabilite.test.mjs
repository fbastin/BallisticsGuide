// node --test: the lesson's numbers against the library, the manual, the wiki page and the page.
//
// Every number the page computes is computed here, rounded as the page rounds it, and looked
// for in index.html, in its language: a change of the library or of the text that moves one
// of them makes this file fail, instead of leaving a page that says something else than its
// own examples. Numbers the page quotes from the literature (Litz's BC losses, McCoy's 1.7 and
// 5.8) are not recomputed.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import {
  sg, sgAt, twistFor, greenhill, tempForSg, spinRevPerS, lengthFromWeight, pressureAt, toF,
  CASE, BULLETS, FT, FPS, PA_PER_INHG,
} from './stabilite.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const html = readFileSync(join(here, 'index.html'), 'utf8').replace(/&nbsp;/g, ' ');
// Rounded as the page writes them; a value that rounds to zero is written 0, not −0.
const fixed = (x, d) => (+x.toFixed(d) === 0 ? 0 : x).toFixed(d);
const fr = (x, d) => fixed(x, d).replace('.', ',').replace('-', '−');
const en = (x, d) => fixed(x, d).replace('-', '−');
const bullet = id => BULLETS.find(b => b.id === id);
const l = CASE.bulletLengthIn / CASE.caliberIn;
const P1000 = pressureAt(1000), P3000ft = pressureAt(3000 * FT);

// ---------- the manual ----------

test('the manual’s worked example: Sg 1.58 at the muzzle, 1.66 on match day, and its steps', () => {
  assert.equal(sg().toFixed(2), '1.58');
  assert.equal(sg({ tempF: 82, pressureInhg: 29.75 }).toFixed(2), '1.66');
  assert.equal(l.toFixed(3), '5.169');
  assert.equal((CASE.twistIn / CASE.caliberIn).toFixed(2), '30.86');
  assert.equal((CASE.caliberIn ** 3).toFixed(5), '0.01435');
  assert.equal((1 + l * l).toFixed(2), '27.72');
  assert.equal(Math.cbrt(2670 / 2800).toFixed(3), '0.984');
});

test('the manual’s Greenhill appendix: 1:7.05 (Sg 1.85) and the 180 variant 1:8.46 (Sg 1.29), at 2950 fps', () => {
  assert.equal(greenhill().toFixed(2), '7.05');
  assert.equal(greenhill({}, 180).toFixed(2), '8.46');
  assert.equal(sg({ twistIn: greenhill(), muzzleVelFps: 2950 }).toFixed(2), '1.85');
  assert.equal(sg({ twistIn: greenhill({}, 180), muzzleVelFps: 2950 }).toFixed(2), '1.29');
});

test('the wiki’s table of usual twists, column Sg', () => {
  const table = { '223-77': 2.3, '308-175': 2.4, '308-155': 1.7, '338-300': 1.9 };
  for (const [id, v] of Object.entries(table)) assert.equal(sg(bullet(id)).toFixed(1), v.toFixed(1), id);
  assert.equal(sg({ muzzleVelFps: 2950 }).toFixed(1), '1.6', '6mm 105 gr at 2950 fps');
});

test('the inverse and the crossing temperature agree with Miller’s rule', () => {
  for (const target of [1.5, 2]) assert.ok(Math.abs(sg({ twistIn: twistFor(target) }) - target) < 1e-12);
  for (const [o, alt] of [[{}, 0], [{ twistIn: 8 }, 0], [{ twistIn: 8 }, 1000]]) {
    assert.ok(Math.abs(sgAt(o, { tempC: tempForSg(1.5, o, alt), altM: alt }) - 1.5) < 1e-12);
  }
});

// ---------- every number of the page ----------

const at = (tempC, o = {}, altM = 0) => sgAt(o, { tempC, altM });
const atF = (tempF, o = {}, ft = 0) => sg({ ...o, tempF, pressureInhg: pressureAt(ft * FT) });
const s223 = tw => sg({ ...bullet('223-77'), twistIn: tw });
const q = Math.sqrt(1 - 1 / sg());

// [what, French value, decimals, English value, decimals]; the text expected is computed from
// the value. A third pair of strings, when given, is the text itself (grouped thousands).
const NUMBERS = [
  ['muzzle velocity, m/s', 2670 * FPS, 0, 2670, 0],
  ['twist, mm', 7.5 * 25.4, 1, 7.5, 1],
  ['spin, turns per second', spinRevPerS(), 0, spinRevPerS(), 0],
  ['season, from', 5, 0, toF(5), 0],
  ['season, to', 30, 0, toF(30), 0],
  ['bullet length, mm', 1.256 * 25.4, 1, 1.256, 3],
  ['Greenhill’s twist', greenhill(), 2, greenhill(), 2],
  ['length in calibers', l, 3, l, 3],
  ['twist in calibers', CASE.twistIn / CASE.caliberIn, 2, CASE.twistIn / CASE.caliberIn, 2],
  ['Miller before the velocity factor', sg() / Math.cbrt(2670 / 2800), 3, sg() / Math.cbrt(2670 / 2800), 3],
  ['velocity factor', Math.cbrt(2670 / 2800), 3, Math.cbrt(2670 / 2800), 3],
  ['Sg, 1:7.5', sg(), 2, sg(), 2],
  ['Sg, 1:8', sg({ twistIn: 8 }), 2, sg({ twistIn: 8 }), 2],
  ['ratio (8/7.5)²', (8 / 7.5) ** 2, 2, (8 / 7.5) ** 2, 2],
  ['absolute temperature, warm', 303.15, 0, 86 + 459.67, 0],
  ['absolute temperature, cold', 263.15, 0, 14 + 459.67, 0],
  ['relative drop of the absolute temperature, %', 100 * (1 - 263.15 / 303.15), 0, 100 * (1 - 473.67 / 545.67), 0],
  ['1:7.5 at 30 °C (86 °F)', at(30), 2, atF(86), 2],
  ['1:7.5 at −10 °C (14 °F)', at(-10), 2, atF(14), 2],
  ['1:7.5 reaches 1.5 at', tempForSg(1.5), 0, toF(tempForSg(1.5)), 0],
  ['1:8 reaches 1.5 at', Math.floor(tempForSg(1.5, { twistIn: 8 })), 0, Math.floor(toF(tempForSg(1.5, { twistIn: 8 }))), 0],
  ['pressure at 1000 m (3000 ft)', P1000 * PA_PER_INHG / 100, 0, P3000ft, 2],
  ['1:8 at altitude, 15 °C (59 °F)', at(15, { twistIn: 8 }, 1000), 2, atF(59, { twistIn: 8 }, 3000), 2],
  ['velocity lost, m/s', 170 * FPS, 0, 170, 0],
  ['Sg lost with 170 fps, %', 100 * (1 - sg({ muzzleVelFps: 2500 }) / sg()), 0, 100 * (1 - sg({ muzzleVelFps: 2500 }) / sg()), 0],
  ['Sg at 2500 fps', sg({ muzzleVelFps: 2500 }), 2, sg({ muzzleVelFps: 2500 }), 2],
  ['twist for Sg 1.5', twistFor(1.5), 2, twistFor(1.5), 2],
  ['twist for Sg 1.5, mm', twistFor(1.5) * 25.4, 0, twistFor(1.5), 2],
  ['twist for Sg 2', twistFor(2), 2, twistFor(2), 2],
  ['twist for Sg 2, mm', twistFor(2) * 25.4, 0, twistFor(2), 2],
  ['Sg, 1:7', sg({ twistIn: 7 }), 2, sg({ twistIn: 7 }), 2],
  ['1:7 keeps 1.5 down to', tempForSg(1.5, { twistIn: 7 }), 0, toF(tempForSg(1.5, { twistIn: 7 })), 0],
  ['spin drift, 1:8 to 1:7.5, %', 100 * (Math.sqrt(sg() / sg({ twistIn: 8 })) - 1), 0, 100 * (Math.sqrt(sg() / sg({ twistIn: 8 })) - 1), 0],
  ['fast .224, m/s', Math.round(3500 * FPS / 10) * 10, 0, 3500, 0],
  ['season, 1:7.5 at 5 °C', at(5), 2, atF(41), 2],
  ['season, 1:8 at 5 °C', at(5, { twistIn: 8 }), 2, atF(41, { twistIn: 8 }), 2],
  ['season, 1:8 at 30 °C', at(30, { twistIn: 8 }), 2, atF(86, { twistIn: 8 }), 2],
  ['length from weight, mm (in)', lengthFromWeight() * 25.4, 1, lengthFromWeight(), 3],
  ['length from weight, in (French)', lengthFromWeight(), 3, lengthFromWeight(), 3],
  ['length from weight, % short', 100 * (1 - lengthFromWeight() / 1.256), 1, 100 * (1 - lengthFromWeight() / 1.256), 1],
  ['Sg with the estimated length', sg({ bulletLengthIn: lengthFromWeight() }), 2, sg({ bulletLengthIn: lengthFromWeight() }), 2],
  ['6 % longer, %', 100 * (sg({ bulletLengthIn: 1.256 * 1.06 }) / sg() - 1), 0, 100 * (sg({ bulletLengthIn: 1.256 * 1.06 }) / sg() - 1), 0],
  ['6 % shorter, %', 100 * (sg({ bulletLengthIn: 1.256 * 0.94 }) / sg() - 1), 0, 100 * (sg({ bulletLengthIn: 1.256 * 0.94 }) / sg() - 1), 0],
  ['twist 1:7.5 to 1:8 takes off, %', 100 * (1 - sg({ twistIn: 8 }) / sg()), 0, 100 * (1 - sg({ twistIn: 8 }) / sg()), 0],
  ['77 gr length, mm', 0.996 * 25.4, 1, 0.996, 3],
  ['77 gr velocity, m/s', 2750 * FPS, 0, 2750, 0],
  ['77 gr, 1:9', s223(9), 2, s223(9), 2],
  ['77 gr, 1:8', s223(8), 2, s223(8), 2],
  ['77 gr, 1:7', s223(7), 2, s223(7), 2],
  ['77 gr, 1:9, 30 °C', sgAt({ ...bullet('223-77'), twistIn: 9 }, { tempC: 30 }), 2, sg({ ...bullet('223-77'), twistIn: 9, tempF: 86 }), 2],
  ['exercise 2: Sg at altitude, 15 °C', at(15, { twistIn: 8 }, 1000), 3, atF(59, { twistIn: 8 }, 3000), 3],
  ['exercise 2: absolute temperature for 1.5', 288.15 * 1.5 / at(15, { twistIn: 8 }, 1000), 1, 518.67 * 1.5 / atF(59, { twistIn: 8 }, 3000), 0],
  ['exercise 2: the temperature', tempForSg(1.5, { twistIn: 8 }, 1000), 0, toF(tempForSg(1.5, { twistIn: 8 }, 3000 * FT)), 0],
  ['exercise 3: velocity, m/s', 2950 * FPS, 0, 2950, 0],
  ['exercise 3: the 180 variant', greenhill({}, 180), 2, greenhill({}, 180), 2],
  ['exercise 3: Sg at the variant', sg({ twistIn: greenhill({}, 180), muzzleVelFps: 2950 }), 2, sg({ twistIn: greenhill({}, 180), muzzleVelFps: 2950 }), 2],
  ['exercise 3: Sg at Greenhill', sg({ twistIn: greenhill(), muzzleVelFps: 2950 }), 2, sg({ twistIn: greenhill(), muzzleVelFps: 2950 }), 2],
  ['exercise 4: d ln Sg / d ln l', -(1 + 3 * l * l) / (1 + l * l), 2, -(1 + 3 * l * l) / (1 + l * l), 2],
  ['exercise 4: first order, %', 6 * (1 + 3 * l * l) / (1 + l * l), 1, 6 * (1 + 3 * l * l) / (1 + l * l), 1],
  ['exercise 5: frequency ratio', (1 + q) / (1 - q), 2, (1 + q) / (1 - q), 2],
];

test('the numbers are rounded as the page writes them', () => {
  // A few values the text states in words; a change of the library must show here first.
  assert.equal(Math.round(tempForSg(1.5)) || 0, 0);                    // « 0 °C environ »
  assert.equal(Math.round(toF(tempForSg(1.5))), 32);
  assert.equal(Math.floor(tempForSg(1.5, { twistIn: 8 })), 37);        // « au-dessus de 37 °C »
  assert.equal(Math.floor(toF(tempForSg(1.5, { twistIn: 8 }))), 99);
  assert.equal(Math.round(spinRevPerS() * 60), 256320);
  assert.ok(sgAt({ twistIn: 8 }, { tempC: 30 }) < 1.5, 'the 1:8 stays marginal all season');
  assert.ok(sgAt({}, { tempC: 5 }) >= 1.5, 'the 1:7.5 stays above 1.5 all season');
});

test('every computed number appears in the page, in its language', () => {
  const text = l => [...html.matchAll(new RegExp(`<(p|li|span|td|ul|div)[^>]*lang="${l}"[^>]*>([\\s\\S]*?)<\\/\\1>`, 'g'))]
    .map(m => m[2]).join(' ').replace(/\{,\}/g, ',');
  const frText = text('fr'), enText = text('en');
  const has = (t, token) => new RegExp(`(^|[^0-9,.])${token.replace(/[.+]/g, '\\$&')}([^0-9]|[,.][^0-9]|$)`).test(t);
  for (const [what, vf, df, ve, de] of NUMBERS) {
    const tf = fr(vf, df), te = en(ve, de);
    assert.ok(has(frText, tf), `${what}: “${tf}” is not in the French text`);
    assert.ok(has(enText, te), `${what}: “${te}” is not in the English text`);
  }
  assert.ok(has(frText, '256 320'), 'rpm, French');
  assert.ok(has(enText, '256,320'), 'rpm, English');
});

// ---------- the examples ----------

test('every example runs, and prints the page’s numbers', () => {
  const dir = join(here, 'examples');
  const run = f => execFileSync(process.execPath, [join(dir, f)], { encoding: 'utf8' });
  assert.match(run('miller.fr.mjs'), /1:7,5″ : Sg = 1,58 à la main, 1,58 par la bibliothèque/);
  assert.match(run('miller.en.mjs'), /1:8 twist: Sg = 1\.39 by hand, 1\.39 from the library/);
  assert.match(run('conditions.fr.mjs'), /1:8 à 1000 m : Sg = 1,5 à 2,3 °C/);
  assert.match(run('conditions.en.mjs'), /1:8 at 3000 ft: Sg = 1\.5 at 41\.4 °F/);
  assert.match(run('pas.fr.mjs'), /Pour Sg = 1,5 : un tour en 7,71″ \(196 mm\)/);
  assert.match(run('pas.en.mjs'), /Greenhill's rule: one turn in 7\.05 in, where Miller finds Sg = 1\.79/);
});
