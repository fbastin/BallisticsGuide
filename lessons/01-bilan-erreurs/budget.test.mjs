// node --test: the lesson's numbers against the solver, the manual's table, and the page.
//
// Every number the page quotes is computed here, rounded as the page rounds it, and looked
// for in index.html: a change of the solver or of the text that moves one of them makes this
// file fail, instead of leaving a page that says something else than its own figures.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import {
  budget, totals, rss, biases, cantShift, rangeMiss, trajectory, along, simulateShots, meanImpact,
  SIGMA, THETA0, YD, IN,
} from './budget.mjs';
import { MRG32k3a } from '../lib/random.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const html = readFileSync(join(here, 'index.html'), 'utf8');
const R = 1000 * YD, one = [R];
const at = (o = {}) => budget(one, { ...SIGMA, ...o });
const tot = (o = {}) => totals(at(o), one);
const b = at(), T = tot();

const inch = m => m / IN, cm = m => m * 100;
const fr = (x, d) => x.toFixed(d).replace('.', ',').replace('-', '−');
const en = (x, d) => x.toFixed(d);

// ---------- the manual's table (tab:error_budget), as validation_bilan.jl checks it ----------

test('every row of the manual’s table, within 0.06 in', () => {
  const table = { velocity: 3.1, bc: 5.8, bcWind: 3.0, wind: 14.7, windJump: 0.7, direction: 6.3, temperature: 2.9, range: 2.8 };
  for (const [id, v] of Object.entries(table)) assert.ok(Math.abs(inch(b[id][0]) - v) <= 0.06, `${id}: ${inch(b[id][0])} in, the manual says ${v}`);
  const B = biases(one);
  for (const [id, v] of Object.entries({ spinDrift: 8.1, coriolisV: 2.5, coriolisH: 2.5 })) {
    assert.ok(Math.abs(inch(B[id][0]) - v) <= 0.06, `${id}: ${inch(B[id][0])} in, the manual says ${v}`);
  }
});

test('the manual’s totals: 8 in vertical, 16 for the wind, 14 and 16 without a rangefinder, 0.3 with a laser', () => {
  const near = (x, v, msg) => assert.ok(Math.abs(x - v) <= 0.5, `${msg}: ${x}`);
  near(inch(T.V[0]), 8, 'vertical');
  near(inch(rss([b.wind[0], b.direction[0]])), 16, 'wind alone');
  near(inch(at({ rangeYd: 25 }).range[0]), 14, 'range, sigma 25 yd');
  near(inch(tot({ rangeYd: 25 }).V[0]), 16, 'vertical, sigma 25 yd');
  near(inch(at({ rangeYd: 0.5 }).range[0]), 0.3, 'range, sigma 0.5 yd');
});

// ---------- every number of the page ----------

// [what, value in metres (or a pure number), decimals in French (cm), in English (in), how the
// page writes it in French, in English]. A plain number is not converted.
const base = trajectory({});
const [hR] = along(base, 'dropM', [R]);
const aR = hR / R;
const naive = Math.abs(along(base, 'dropM', [R + 5 * YD])[0] - along(base, 'dropM', [R - 5 * YD])[0]) / 2;
const share = (id, axis) => 100 * b[id][0] ** 2 / T[axis][0] ** 2;
const bias50 = (rangeMiss(base, R, 50 * YD) + rangeMiss(base, R, -50 * YD)) / 2;
const MOA = Math.PI / 10800;
// The vertical spread the simulation is compared with: the vertical rows (no direction row there).
const SV = rss([b.velocity[0], b.bc[0], b.windJump[0], b.temperature[0], b.range[0]]);

const LENGTHS = [
  ['velocity row', b.velocity[0], 1, 2, '7,8', '3.06'],
  ['velocity gap ±10 fps', 2 * b.velocity[0], 1, 1, '15,6', '6.1'],
  ['BC row', b.bc[0], 1, 2, '14,8', '5.84'],
  ['BC in the wind', b.bcWind[0], 1, 2, '7,7', '3.03'],
  ['wind speed', b.wind[0], 1, 2, '37,3', '14.69'],
  ['wind jump', b.windJump[0], 1, 2, '1,9', '0.73'],
  ['direction', b.direction[0], 1, 2, '16,1', '6.32'],
  ['temperature', b.temperature[0], 1, 2, '7,4', '2.90'],
  ['range', b.range[0], 1, 2, '7,1', '2.81'],
  ['vertical total', T.V[0], 1, 1, '19,7', '7.8'],
  ['horizontal total', T.H[0], 1, 1, '41,4', '16.3'],
  ['horizontal, no direction error', tot({ directionDeg: 0 }).H[0], 1, 1, '38,1', '15.0'],
  ['horizontal, wind 1 mph', tot({ windMph: 1 }).H[0], 1, 1, '25,8', '10.2'],
  ['vertical, velocity 5 fps', tot({ velocityFps: 5 }).V[0], 1, 1, '18,5', '7.3'],
  ['range, laser', at({ rangeYd: 0.5 }).range[0], 1, 1, '0,7', '0.3'],
  ['range, by eye', at({ rangeYd: 25 }).range[0], 1, 1, '35,7', '14.1'],
  ['vertical, by eye', tot({ rangeYd: 25 }).V[0], 1, 1, '40,2', '15.8'],
  ['vertical, laser', tot({ rangeYd: 0.5 }).V[0], 1, 1, '18,4', '7.2'],
  ['vertical, by eye with the scale', tot({ rangeYd: 25, velocityFps: 5 }).V[0], 1, 1, '39,6', '15.6'],
  ['old range row', naive, 1, 1, '11,3', '4.5'],
  ['a(R) d', Math.abs(aR) * 5 * YD, 2, 2, '4,20', '1.65'],
  ['old minus new', naive - b.range[0], 2, 2, '4,20', '1.65'],
  ['horizontal, Litz medium', tot({ windMph: 1.25 }).H[0], 1, 1, '29,3', '11.6'],
  ['spin drift', biases(one).spinDrift[0], 1, 1, '20,5', '8.1'],
  ['Coriolis, horizontal', biases(one).coriolisH[0], 1, 1, '6,5', '2.6'],
  ['Coriolis, vertical', biases(one).coriolisV[0], 1, 1, '6,4', '2.5'],
  ['cant 1°', cantShift(R, 1), 1, 1, '16,4', '6.5'],
  ['zero error 0.04 mil', R * 2 * Math.PI / 6400 * 0.04, 1, 1, '3,6', '1.4'],
  ['zero error 0.09 mil', R * 2 * Math.PI / 6400 * 0.09, 1, 1, '8,1', '3.2'],
  ['aim 0.1 mil', R * 2 * Math.PI / 6400 * 0.1, 1, 1, '9,0', '3.5'],
  ['velocity 15 fps', at({ velocityFps: 15 }).velocity[0], 1, 2, '11,7', '4.59'],
  ['vertical, velocity 15 fps', tot({ velocityFps: 15 }).V[0], 1, 2, '21,6', '8.49'],
  ['second-order term, 50 yd (upward)', bias50, 2, 2, '1,85', '0.73'],
  ['vertical, 50 yd', tot({ rangeYd: 50 }).V[0], 0, 0, '74', '29'],
  ['sampling error, N = 1000', SV / Math.sqrt(2000), 1, 2, '0,4', '0.17'],
  ['sampling error, N = 100', SV / Math.sqrt(200), 1, 2, '1,4', '0.55'],
  ['sampling error, N = 4000', SV / Math.sqrt(8000), 1, 2, '0,2', '0.09'],
];

test('every length the page quotes, in centimetres and in inches', () => {
  const wrong = [];
  for (const [what, m, dFr, dEn, tFr, tEn] of LENGTHS) {
    if (fr(cm(m), dFr) !== tFr) wrong.push(`${what}: ${fr(cm(m), dFr)} cm, the page says ${tFr}`);
    if (en(inch(m), dEn) !== tEn) wrong.push(`${what}: ${en(inch(m), dEn)} in, the page says ${tEn}`);
  }
  assert.deepEqual(wrong, []);
});

test('the other numbers of the page', () => {
  const eq = (x, s, msg) => assert.equal(x, s, msg);
  eq(fr(b.velocity[0] / 10 / 0.3048 * 100, 2), '2,55', 'cm per m/s');
  eq(en(inch(b.velocity[0]) / 10, 3), '0.306', 'in per fps');
  eq(fr(-hR, 2), '8,40', 'drop at 1000 yd, m');
  eq(en(-inch(hR), 0), '331', 'drop at 1000 yd, in');
  eq(en(-aR / MOA, 1), '31.6', 'dope, MOA');
  eq(fr(-aR * 1000, 2), '9,19', 'dope, mrad');
  eq(en((THETA0 - aR) / MOA, 0), '35', 'barrel above the line of sight, MOA');
  eq(en(share('wind', 'H'), 0), '81', 'share of the wind speed');
  eq(en(share('bc', 'V'), 0), '57', 'share of the BC');
  eq(en(100 * (1 - Math.exp(-0.5)), 1), '39.3', '1-sigma ellipse');
  eq(en(100 * (1 - Math.exp(-2)), 1), '86.5', '2-sigma ellipse');
  eq(en(tot({ velocityFps: 15 }).V[0] / T.V[0] * 100 - 100, 0), '9', 'velocity 15 fps costs about 10 % on the total');
  eq(fr(2700 * 0.3048, 0), '823', 'muzzle velocity, m/s');
});

test('every quoted number appears in the page, in its language', () => {
  const frText = [...html.matchAll(/<(p|li|span|td|ul)[^>]*lang="fr"[^>]*>([\s\S]*?)<\/\1>/g)].map(m => m[2]).join(' ');
  const enText = [...html.matchAll(/<(p|li|span|td|ul)[^>]*lang="en"[^>]*>([\s\S]*?)<\/\1>/g)].map(m => m[2]).join(' ');
  const has = (text, t) => new RegExp(`(^|[^0-9,.])${t.replace(/[.]/g, '\\.')}([^0-9]|[,.][^0-9]|$)`).test(text.replace(/\{,\}/g, ','));
  for (const [what, , , , tFr, tEn] of LENGTHS) {
    assert.ok(has(frText, tFr), `${what}: “${tFr}” is not in the French text`);
    assert.ok(has(enText, tEn), `${what}: “${tEn}” is not in the English text`);
  }
});

// ---------- the simulation ----------

test('1000 simulated shots give back the root sum of squares (the numbers of section 8)', () => {
  const shots = simulateShots(R, SIGMA, 1000, new MRG32k3a());
  const c = meanImpact(R);
  const sd = xs => { const m = xs.reduce((a, x) => a + x, 0) / xs.length; return Math.sqrt(xs.reduce((a, x) => a + (x - m) ** 2, 0) / (xs.length - 1)); };
  const sv = rss(['velocity', 'bc', 'windJump', 'temperature', 'range'].map(id => b[id][0]));
  const sh = rss(['wind', 'bcWind'].map(id => b[id][0]));
  const V = sd(shots.map(p => p.v)), H = sd(shots.map(p => p.h));
  assert.equal(fr(cm(V), 1), '19,2'); assert.equal(en(inch(V), 2), '7.55');
  assert.equal(fr(cm(H), 1), '38,2'); assert.equal(en(inch(H), 2), '15.03');
  assert.equal(fr(cm(sh), 1), '38,1'); assert.equal(en(inch(sh), 2), '15.00');
  assert.equal(en(inch(sv), 2), '7.77');
  const q = shots.map(p => ((p.v - c.v) / sv) ** 2 + ((p.h - c.h) / sh) ** 2);
  assert.equal(en(100 * q.filter(x => x <= 1).length / 1000, 0), '40');
  assert.equal(en(100 * q.filter(x => x <= 4).length / 1000, 0), '87');
  // The simulated spread stays within three sampling errors of the root sum of squares.
  assert.ok(Math.abs(V - sv) < 3 * sv / Math.sqrt(2000));
  assert.ok(Math.abs(H - sh) < 3 * sh / Math.sqrt(2000));
});

// ---------- the examples ----------

test('every example runs', () => {
  const dir = join(here, 'examples');
  for (const f of ['sensibilite', 'bilan', 'simulation']) for (const l of ['fr', 'en']) {
    const out = execFileSync(process.execPath, [join(dir, `${f}.${l}.mjs`)], { encoding: 'utf8' });
    assert.ok(out.length > 0, `${f}.${l}.mjs printed nothing`);
  }
});
