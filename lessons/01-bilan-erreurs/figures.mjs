// The two figures of lesson 01: the error budget, with a slider for each uncertainty, and
// the target where simulated shots land. Both read the same uncertainties and range: move a
// slider in the first, fire again in the second.
import { start, onLang, L, lang, h, num, slider, math } from '../shared/lesson.mjs';
import { budget, totals, rss, simulateShots, meanImpact, SIGMA, YD, IN } from './budget.mjs';
import { MRG32k3a } from '../lib/random.mjs';

start();

const NS = 'http://www.w3.org/2000/svg';
const s = (tag, attrs = {}, text) => {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text != null) e.textContent = text;
  return e;
};

// A drawing's own width is its host's, up to a maximum: the picture is drawn to the width it
// is shown at instead of being scaled, so its text keeps its size (a 640-wide drawing shown
// 330 pixels wide on a phone had labels 6 pixels high; shown 1000 wide in the site's page,
// 19 pixels).
const hostWidth = (host, max) => Math.round(Math.min(max, Math.max(280, host.clientWidth || max)));
// Redraws when that width changes (a phone turned, a window resized), once per frame.
function onResize(host, max, redraw) {
  if (typeof ResizeObserver !== 'function') return;
  let last = hostWidth(host, max), pending = 0;
  new ResizeObserver(() => {
    if (pending || hostWidth(host, max) === last) return;
    pending = requestAnimationFrame(() => { pending = 0; last = hostWidth(host, max); redraw(); });
  }).observe(host);
}
// The bars use any width they are given; the plot of the shots is square, so wider than
// 640 it would only add empty margins: it stays 640 at most, centred (.chart.impacts).
const BARS_MAX = 960, SHOTS_MAX = 640;

// ---------- units: metric in French, the manual's units in English ----------

const fr = () => lang === 'fr';
const len = (m, d = 1) => (fr() ? `${num(m * 100, d)} cm` : `${num(m / IN, d)} in`);
const lenUnit = () => (fr() ? 'cm' : 'in');
const toLen = m => (fr() ? m * 100 : m / IN);
const rangeText = yd => (fr() ? `${num(yd * YD, 0)} m (${num(yd, 0)} verges)` : `${num(yd, 0)} yd`);

const SLIDERS = [
  { key: 'velocityFps', min: 0, max: 30, step: 1,
    label: { fr: 'Vitesse initiale, écart-type coup à coup', en: 'Muzzle velocity, shot-to-shot SD' },
    format: v => (fr() ? `${num(v * 0.3048, 1)} m/s (${v} fps)` : `${v} fps`) },
  { key: 'bcPct', min: 0, max: 10, step: 0.5,
    label: { fr: 'Coefficient balistique', en: 'Ballistic coefficient' },
    format: v => `${num(v, 1)} %` },
  { key: 'windMph', min: 0, max: 6, step: 0.25,
    label: { fr: 'Vitesse du vent traversier', en: 'Crosswind speed' },
    format: v => (fr() ? `${num(v * 1.609344, 1)} km/h (${num(v, 2)} mph)` : `${num(v, 2)} mph`) },
  { key: 'directionDeg', min: 0, max: 30, step: 1,
    label: { fr: 'Direction du vent', en: 'Wind direction' },
    format: v => `${v}°` },
  { key: 'temperatureF', min: 0, max: 30, step: 1,
    label: { fr: 'Température de l’air', en: 'Air temperature' },
    format: v => (fr() ? `${num(v * 5 / 9, 1)} °C (${v} °F)` : `${v} °F`) },
  { key: 'rangeYd', min: 0, max: 50, step: 0.5,
    label: { fr: 'Distance estimée', en: 'Range estimate' },
    format: v => (fr() ? `${num(v * YD, 1)} m (${num(v, 1)} verges)` : `${num(v, 1)} yd`) },
];

const PRESETS = [
  { label: { fr: 'La table du manuel', en: 'The manual’s table' }, sigma: SIGMA },
  { label: { fr: 'Sans télémètre', en: 'No rangefinder' }, sigma: { ...SIGMA, rangeYd: 25 } },
  { label: { fr: 'Télémètre laser', en: 'Laser rangefinder' }, sigma: { ...SIGMA, rangeYd: 0.5 } },
  { label: { fr: 'Chargement deux fois plus régulier', en: 'Load twice as consistent' }, sigma: { ...SIGMA, velocityFps: 5 } },
  { label: { fr: 'Vent lu deux fois mieux', en: 'Wind read twice as well' }, sigma: { ...SIGMA, windMph: 1, directionDeg: 5 } },
];

const ROW_NAMES = {
  velocity: { fr: 'Vitesse initiale', en: 'Muzzle velocity' },
  bc: { fr: 'Coefficient balistique', en: 'Ballistic coefficient' },
  windJump: { fr: 'Vent : saut vertical', en: 'Wind: vertical jump' },
  temperature: { fr: 'Température de l’air', en: 'Air temperature' },
  range: { fr: 'Distance estimée', en: 'Range estimate' },
  wind: { fr: 'Vitesse du vent', en: 'Wind speed' },
  direction: { fr: 'Direction du vent', en: 'Wind direction' },
  bcWind: { fr: 'CB, dans le vent', en: 'BC, in the wind' },
};
const GROUPS = [
  { axis: 'V', name: { fr: 'Vertical', en: 'Vertical' }, ids: ['velocity', 'bc', 'windJump', 'temperature', 'range'] },
  { axis: 'H', name: { fr: 'Horizontal', en: 'Horizontal' }, ids: ['wind', 'direction', 'bcWind'] },
];

// What both figures share: the uncertainties and the range.
const state = { sigma: { ...SIGMA }, rangeYd: 1000 };
const watchers = [];
const changed = () => { for (const f of watchers) f(); };

// ---------- the budget ----------

function budgetFigure(fig) {
  const body = fig.querySelector('.fig-body');
  const presets = h('div', { class: 'presets' });
  const controls = h('div', { class: 'controls' });
  const chart = h('div', { class: 'chart-host' });
  const note = h('p', { class: 'fig-note' });
  body.append(presets, controls, chart, note);

  const sliders = {};
  for (const sl of SLIDERS) {
    const label = { fr: `σ ${sl.label.fr.charAt(0).toLowerCase()}${sl.label.fr.slice(1)}`, en: `σ ${sl.label.en.charAt(0).toLowerCase()}${sl.label.en.slice(1)}` };
    sliders[sl.key] = slider({ label, min: sl.min, max: sl.max, step: sl.step, value: state.sigma[sl.key], format: sl.format,
      onInput: v => { state.sigma[sl.key] = v; changed(); } });
    controls.append(sliders[sl.key].el);
  }
  const dist = slider({ label: { fr: 'Distance de la cible', en: 'Range to the target' }, min: 100, max: 1000, step: 100,
    value: state.rangeYd, format: rangeText, onInput: v => { state.rangeYd = v; changed(); } });
  controls.append(dist.el);

  // Setting a slider's value from a preset: the input event repaints its label.
  const set = (sl, v) => { const i = sl.el.querySelector('input'); i.value = v; i.dispatchEvent(new Event('input')); };
  const paintPresets = () => presets.replaceChildren(...PRESETS.map(p => h('button', { type: 'button', onclick: () => {
    for (const sl of SLIDERS) state.sigma[sl.key] = p.sigma[sl.key];
    for (const sl of SLIDERS) set(sliders[sl.key], p.sigma[sl.key]);
    changed();
  } }, L(p.label))));

  let pending = 0;
  function paint() {
    paintPresets();
    const R = state.rangeYd * YD;
    const b = budget([R], state.sigma);
    const t = totals(b, [R]);
    draw(b, t);
    const moa = R * Math.PI / 10800;
    note.textContent = L({
      fr: `À ${rangeText(state.rangeYd)}, 1 MOA vaut ${len(moa)}. Chaque barre est l’écart-type que la source donne à l’impact ; la part est celle de la variance de son axe.`,
      en: `At ${rangeText(state.rangeYd)}, 1 MOA is ${len(moa)}. Each bar is the standard deviation the source gives the impact; the share is that of its axis’s variance.`,
    });
  }

  let drawn = null;
  function draw(b, t) {
    drawn = [b, t];
    // Narrow, each label goes above its bar, which then has the whole width.
    const W = hostWidth(chart, BARS_MAX), narrow = W < 520;
    const headH = 22, gap = 14, rowH = narrow ? 36 : 22, labelW = narrow ? 0 : 190, valueW = narrow ? 110 : 140;
    const rows = [];
    for (const g of GROUPS) {
      rows.push({ head: L(g.name) });
      const tot = t[g.axis][0];
      for (const id of g.ids) rows.push({ id, value: b[id][0], share: tot > 0 ? b[id][0] ** 2 / tot ** 2 : 0, axis: g.axis });
      rows.push({ total: true, value: tot, axis: g.axis, name: { fr: 'Total (somme quadratique)', en: 'Total (root sum of squares)' } });
    }
    const max = Math.max(...rows.filter(r => r.value != null).map(r => r.value)) || 1;
    const H = rows.reduce((a, r) => a + (r.head ? headH + gap : rowH), 0) + 4;
    const svg = s('svg', { viewBox: `0 0 ${W} ${H}`, class: 'chart bars', role: 'img', 'aria-label': L({ fr: 'Bilan d’erreurs', en: 'Error budget' }) });
    let y = 0;
    for (const r of rows) {
      if (r.head) {
        y += gap;
        svg.append(s('text', { x: 0, y: y + 14, class: 'bar-head' }, r.head));
        y += headH;
        continue;
      }
      const w = (W - labelW - valueW) * r.value / max;
      const label = L(r.total ? r.name : ROW_NAMES[r.id]), cls = r.total ? ' total' : '';
      const barY = narrow ? y + 18 : y + 4, textY = narrow ? y + 28 : y + 15;
      svg.append(narrow
        ? s('text', { x: 0, y: y + 13, class: 'bar-label' + cls }, label)
        : s('text', { x: labelW - 8, y: y + 15, 'text-anchor': 'end', class: 'bar-label' + cls }, label));
      svg.append(s('rect', { x: labelW, y: barY, width: Math.max(w, 0.5), height: 14, rx: 2, class: `bar ${r.axis === 'V' ? 'bar-v' : 'bar-h'}${cls}` }));
      const txt = len(r.value) + (r.total ? '' : `   ${num(100 * r.share, 0)} %`);
      svg.append(s('text', { x: labelW + w + 6, y: textY, class: 'bar-value' + cls }, txt));
      y += rowH;
    }
    chart.replaceChildren(svg);
  }

  // A slider fires many input events: the budget (about 15 trajectories) is computed once
  // per frame at most.
  const schedule = () => { if (!pending) pending = requestAnimationFrame(() => { pending = 0; paint(); }); };
  watchers.push(schedule);
  onResize(chart, BARS_MAX, () => { if (drawn) draw(...drawn); });
  onLang(() => { paint(); });
  paint();
}

// ---------- the simulated shots ----------

const SHOTS = 300, CHUNK = 15;

function impactsFigure(fig) {
  const body = fig.querySelector('.fig-body');
  const fire = h('button', { type: 'button', class: 'redraw' });
  const status = h('span', { class: 'fig-status', 'aria-live': 'polite' });
  const bar = h('div', { class: 'presets' }, fire, status);
  const chart = h('div', { class: 'chart-host' });
  const table = h('table', { class: 'results' });
  body.append(bar, chart, table);

  let seed = 12345, shots = [], run = 0, ctx = null;

  function begin() {
    run++;
    const my = run;
    const R = state.rangeYd * YD;
    const sigma = { ...state.sigma };
    const b = budget([R], sigma);
    ctx = {
      R, sigma,
      sv: rss(['velocity', 'bc', 'windJump', 'temperature', 'range'].map(id => b[id][0])),
      sh: rss(['wind', 'bcWind'].map(id => b[id][0])),
      c: meanImpact(R),
    };
    shots = [];
    const rng = new MRG32k3a([seed, 12345, 12345, 12345, 12345, 12345]);
    const step = () => {
      if (my !== run) return;
      shots.push(...simulateShots(R, sigma, CHUNK, rng));
      paint();
      if (shots.length < SHOTS) requestAnimationFrame(step);
    };
    paint();
    requestAnimationFrame(step);
  }

  function paint() {
    fire.textContent = L({ fr: `Tirer ${SHOTS} coups`, en: `Fire ${SHOTS} shots` });
    if (!ctx) return;
    status.textContent = shots.length < SHOTS
      ? L({ fr: `${shots.length} coups…`, en: `${shots.length} shots…` })
      : L({ fr: `à ${rangeText(state.rangeYd)}`, en: `at ${rangeText(ctx.R / YD)}` });
    const { sv, sh, c, R } = ctx;
    // A square plot, wide enough for the 2-sigma ellipse and most shots.
    const half = Math.max(2.6 * Math.max(sv, sh), R * Math.PI / 10800);
    const W = hostWidth(chart, SHOTS_MAX), narrow = W < 560;              // narrow: square, as the plot is
    const Hh = narrow ? W : 400, m = { l: narrow ? 44 : 52, r: 12, t: 10, b: 36 };
    const pw = W - m.l - m.r, ph = Hh - m.t - m.b;
    const k = Math.min(pw, ph) / (2 * half);                  // pixels per metre, the same on both axes
    const cx = m.l + pw / 2, cy = m.t + ph / 2;
    const X = hm => cx + (hm - c.h) * k, Y = vm => cy - (vm - c.v) * k;
    const svg = s('svg', { viewBox: `0 0 ${W} ${Hh}`, class: 'chart impacts', role: 'img', 'aria-label': L({ fr: 'Impacts simulés', en: 'Simulated impacts' }) });
    const grid = s('g', { class: 'grid' });
    const tick = niceStep(toLen(half));
    for (let u = -Math.floor(toLen(half) / tick) * tick; u <= toLen(half) + 1e-9; u += tick) {
      const mm = fr() ? u / 100 : u * IN;
      grid.append(s('line', { x1: cx + mm * k, x2: cx + mm * k, y1: m.t, y2: Hh - m.b, class: 'v' }));
      grid.append(s('text', { x: cx + mm * k, y: Hh - m.b + 16, 'text-anchor': 'middle' }, num(u, 0)));
      if (Math.abs(mm) * k <= ph / 2) {
        grid.append(s('line', { x1: m.l, x2: W - m.r, y1: cy - mm * k, y2: cy - mm * k }));
        grid.append(s('text', { x: m.l - 6, y: cy - mm * k + 4, 'text-anchor': 'end' }, num(u, 0)));
      }
    }
    svg.append(grid);
    svg.append(s('text', { x: cx, y: Hh - 4, 'text-anchor': 'middle', class: 'axis-label' }, L({ fr: `horizontal (${lenUnit()})`, en: `horizontal (${lenUnit()})` })));
    svg.append(s('text', { x: 12, y: cy, 'text-anchor': 'middle', class: 'axis-label', transform: `rotate(-90 12 ${cy})` }, L({ fr: `vertical (${lenUnit()})`, en: `vertical (${lenUnit()})` })));
    const r1 = R * Math.PI / 10800 / 2 * k;                   // a 1 MOA circle, for scale
    svg.append(s('circle', { cx, cy, r: r1, class: 'moa' }));
    // The label sits outside the plotted area's right edge, level with the circle, joined by a tick.
    svg.append(s('line', { x1: cx + r1, x2: W - m.r - 46, y1: cy, y2: cy, class: 'moa' }));
    svg.append(s('text', { x: W - m.r - 42, y: cy + 4, class: 'moa-label' }, '1 MOA'));
    for (const [n, cls] of [[1, 'ell1'], [2, 'ell2']]) svg.append(s('ellipse', { cx, cy, rx: n * sh * k, ry: n * sv * k, class: cls }));
    const dots = s('g', { class: 'shots' });
    for (const p of shots) dots.append(s('circle', { cx: X(p.h).toFixed(1), cy: Y(p.v).toFixed(1), r: 2.6 }));
    svg.append(dots);
    chart.replaceChildren(svg);

    const n = shots.length;
    if (n < 3) { table.replaceChildren(); return; }
    const sd = xs => { const mu = xs.reduce((a, x) => a + x, 0) / xs.length; return Math.sqrt(xs.reduce((a, x) => a + (x - mu) ** 2, 0) / (xs.length - 1)); };
    const q = shots.map(p => ((p.v - c.v) / sv) ** 2 + ((p.h - c.h) / sh) ** 2);
    const frac = r => num(100 * q.filter(x => x <= r * r).length / n, 0) + ' %';
    const head = h('tr', {}, h('th'), h('th', {}, L({ fr: `${n} coups`, en: `${n} shots` })), h('th', {}, L({ fr: 'somme quadratique', en: 'root sum of squares' })));
    const row = (lab, a, b2) => h('tr', {}, h('th', {}, L(lab)), h('td', {}, a), h('td', {}, b2));
    table.replaceChildren(head,
      row({ fr: 'Écart-type vertical', en: 'Vertical SD' }, len(sd(shots.map(p => p.v))), len(sv)),
      row({ fr: 'Écart-type horizontal', en: 'Horizontal SD' }, len(sd(shots.map(p => p.h))), len(sh)),
      row({ fr: 'Dans l’ellipse à 1 σ', en: 'Inside the 1 σ ellipse' }, frac(1), num(100 * (1 - Math.exp(-0.5)), 1) + ' %'),
      row({ fr: 'Dans l’ellipse à 2 σ', en: 'Inside the 2 σ ellipse' }, frac(2), num(100 * (1 - Math.exp(-2)), 1) + ' %'),
    );
  }

  fire.addEventListener('click', () => { seed++; begin(); });
  onResize(chart, SHOTS_MAX, paint);
  onLang(paint);
  begin();
}

// 1, 2 or 5 times a power of ten, for about five grid lines on each side.
function niceStep(span) {
  const raw = span / 4, p = 10 ** Math.floor(Math.log10(raw));
  return [1, 2, 5, 10].map(x => x * p).find(x => x >= raw);
}

for (const fig of document.querySelectorAll('[data-fig="budget"]')) budgetFigure(fig);
for (const fig of document.querySelectorAll('[data-fig="impacts"]')) impactsFigure(fig);
