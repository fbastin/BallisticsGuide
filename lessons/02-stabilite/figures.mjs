// The two figures of lesson 02: Sg against the twist, for a chosen bullet, velocity and twist;
// then Sg against the temperature, for that twist and its two neighbours half an inch away,
// at a chosen altitude. Both read the same state: what is set in one moves the other.
import { start, onLang, L, lang, h, num, slider, svgEl as s, hostWidth, onResize } from '../shared/lesson.mjs';
import { BULLETS, sg, pressureAt, greenhill, twistFor, tempForSg, toF, FT, FPS } from './stabilite.mjs';

start();

const CHART_MAX = 760;
const TWIST_MIN = 5, TWIST_MAX = 14, SG_MAX = 4;
const T_MIN = -20, T_MAX = 40;                       // °C, the x axis of the second figure

// ---------- units: metric in French, the manual's units in English ----------

const fr = () => lang === 'fr';
// A twist as shooters write it: 1:7.5″, with no more decimals than it has.
const twistText = t => {
  const d = Math.abs(t - Math.round(t)) < 1e-9 ? 0 : Math.abs(t * 10 - Math.round(t * 10)) < 1e-9 ? 1 : 2;
  return `1:${num(t, d)}″`;
};
// Rounded first, so that −0.2 °C reads 0 °C and not −0 °C.
const tempText = c => (fr() ? `${num(Math.round(c) || 0, 0)} °C` : `${num(Math.round(toF(c)) || 0, 0)} °F`);
const altText = m => (fr() ? `${num(m, 0)} m` : `${num(Math.round(m / FT / 10) * 10, 0)} ft`);
const velText = v => (fr() ? `${num(v * FPS, 0)} m/s (${num(v, 0)} fps)` : `${num(v, 0)} fps`);

// What both figures share.
const state = { bullet: BULLETS[0], twistIn: BULLETS[0].twistIn, velFps: BULLETS[0].muzzleVelFps, tempC: 15, altM: 0 };
const watchers = [];
const changed = () => { for (const f of watchers) f(); };

const shot = (twistIn = state.twistIn) => ({ ...state.bullet, muzzleVelFps: state.velFps, twistIn });
const sgOf = (twistIn, tempC = state.tempC) =>
  sg({ ...shot(twistIn), tempF: toF(tempC), pressureInhg: pressureAt(state.altM) });

const verdict = x => L(x < 1 ? { fr: 'la balle bascule', en: 'the bullet tumbles' }
  : x < 1.5 ? { fr: 'stabilité marginale, perte de coefficient balistique', en: 'marginal stability, ballistic coefficient lost' }
  : { fr: 'plein coefficient balistique', en: 'full ballistic coefficient' });

// Moving a slider from code: the input event repaints its label and updates the state.
const setSlider = (sl, v) => { const i = sl.el.querySelector('input'); i.value = v; i.dispatchEvent(new Event('input')); };

// ---------- Sg against the twist ----------

function twistFigure(fig) {
  const body = fig.querySelector('.fig-body');
  const presets = h('div', { class: 'presets' });
  const controls = h('div', { class: 'controls' });
  const chart = h('div', { class: 'chart-host' });
  const note = h('p', { class: 'fig-note' });
  body.append(presets, controls, chart, note);

  const twist = slider({ label: { fr: 'Pas de rayure', en: 'Twist rate' }, min: TWIST_MIN, max: TWIST_MAX, step: 0.1,
    value: state.twistIn, format: v => (fr() ? `${twistText(v)} (${num(v * 25.4, 0)} mm)` : twistText(v)),
    onInput: v => { state.twistIn = v; changed(); } });
  const vel = slider({ label: { fr: 'Vitesse initiale', en: 'Muzzle velocity' }, min: 2200, max: 3400, step: 10,
    value: state.velFps, format: velText, onInput: v => { state.velFps = v; changed(); } });
  controls.append(twist.el, vel.el);

  const paintPresets = () => presets.replaceChildren(...BULLETS.map(b => h('button', {
    type: 'button', 'aria-pressed': String(b === state.bullet),
    onclick: () => { state.bullet = b; setSlider(twist, b.twistIn); setSlider(vel, b.muzzleVelFps); },
  }, L(b.name))));

  function draw() {
    const W = hostWidth(chart, CHART_MAX), narrow = W < 520;
    const H = narrow ? 280 : 330, m = { l: 40, r: 12, t: 12, b: 40 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const X = t => m.l + (t - TWIST_MIN) / (TWIST_MAX - TWIST_MIN) * pw;
    const Y = v => m.t + ph - Math.min(v, SG_MAX) / SG_MAX * ph;
    const svg = s('svg', { viewBox: `0 0 ${W} ${H}`, class: 'chart', role: 'img',
      'aria-label': L({ fr: 'Facteur de stabilité selon le pas', en: 'Stability factor against twist' }) });

    // The three zones, with their names at the right.
    const zones = [[0, 1, 'zone-unstable', { fr: 'bascule', en: 'tumbles' }],
      [1, 1.5, 'zone-marginal', { fr: 'marginale', en: 'marginal' }],
      [1.5, SG_MAX, 'zone-full', { fr: 'plein CB', en: 'full BC' }]];
    for (const [a, b, cls, name] of zones) {
      svg.append(s('rect', { x: m.l, y: Y(b), width: pw, height: Y(a) - Y(b), class: cls }));
      svg.append(s('text', { x: m.l + pw - 6, y: Y(b) + 14, 'text-anchor': 'end', class: 'zone-label' }, L(name)));
    }

    const grid = s('g', { class: 'grid' });
    for (let t = TWIST_MIN; t <= TWIST_MAX; t++) {
      grid.append(s('line', { x1: X(t), x2: X(t), y1: m.t, y2: m.t + ph, class: 'v' }));
      if (!narrow || t % 2 === 1) grid.append(s('text', { x: X(t), y: m.t + ph + 16, 'text-anchor': 'middle' }, `1:${t}`));
    }
    for (let v = 0; v <= SG_MAX + 1e-9; v += 0.5) {
      grid.append(s('line', { x1: m.l, x2: m.l + pw, y1: Y(v), y2: Y(v) }));
      grid.append(s('text', { x: m.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, num(v, 1)));
    }
    svg.append(grid);
    svg.append(s('text', { x: m.l + pw / 2, y: H - 4, 'text-anchor': 'middle', class: 'axis-label' },
      L({ fr: 'pas de rayure (pouces par tour)', en: 'twist (inches per turn)' })));
    svg.append(s('text', { x: 12, y: m.t + ph / 2, 'text-anchor': 'middle', class: 'axis-label', transform: `rotate(-90 12 ${m.t + ph / 2})` }, 'Sg'));

    // Greenhill's twist, if it is on the axis.
    const g = greenhill(state.bullet);
    if (g >= TWIST_MIN && g <= TWIST_MAX) {
      svg.append(s('line', { x1: X(g), x2: X(g), y1: m.t, y2: m.t + ph, class: 'guide' }));
      svg.append(s('text', { x: X(g) + 4, y: m.t + 12, class: 'zone-label' }, `Greenhill ${twistText(+g.toFixed(2))}`));
    }

    // The curve, clipped at the top of the plot.
    const clip = `clip-${Math.random().toString(36).slice(2)}`;
    const defs = s('defs'); const cp = s('clipPath', { id: clip });
    cp.append(s('rect', { x: m.l, y: m.t, width: pw, height: ph })); defs.append(cp); svg.append(defs);
    let d = '';
    for (let t = TWIST_MIN; t <= TWIST_MAX + 1e-9; t += 0.05) d += `${d ? 'L' : 'M'}${X(t).toFixed(1)},${(m.t + ph - sgOf(t) / SG_MAX * ph).toFixed(1)}`;
    svg.append(s('path', { d, class: 'line sg-curve', 'clip-path': `url(#${clip})` }));

    // The twist set.
    const v = sgOf(state.twistIn), x = X(state.twistIn), y = Y(v);
    svg.append(s('line', { x1: x, x2: x, y1: y, y2: m.t + ph, class: 'guide' }));
    svg.append(s('circle', { cx: x, cy: y, r: 5, class: 'sg-dot' }));
    const right = x < m.l + pw * 0.6;
    svg.append(s('text', { x: right ? x + 9 : x - 9, y: Math.max(y - 8, m.t + 26), 'text-anchor': right ? 'start' : 'end', class: 'sg-label' },
      `Sg = ${num(v, 2)}${v > SG_MAX ? ' ↑' : ''}`));
    chart.replaceChildren(svg);

    const cond = L({ fr: `à ${tempText(state.tempC)} et ${altText(state.altM)}`, en: `at ${tempText(state.tempC)} and ${altText(state.altM)}` });
    const at = tg => twistFor(tg, { ...shot(), tempF: toF(state.tempC), pressureInhg: pressureAt(state.altM) });
    note.textContent = L({
      fr: `Au pas de ${twistText(state.twistIn)}, ${cond}, Sg = ${num(v, 2)} : ${verdict(v)}. Pas le plus lent pour Sg = 1,5 : ${twistText(+at(1.5).toFixed(2))} ; pour Sg = 2 : ${twistText(+at(2).toFixed(2))}.`,
      en: `At a ${twistText(state.twistIn)} twist, ${cond}, Sg = ${num(v, 2)}: ${verdict(v)}. Slowest twist for Sg = 1.5: ${twistText(+at(1.5).toFixed(2))}; for Sg = 2: ${twistText(+at(2).toFixed(2))}.`,
    });
  }

  let pending = 0;
  const paint = () => { paintPresets(); draw(); };
  watchers.push(() => { if (!pending) pending = requestAnimationFrame(() => { pending = 0; paint(); }); });
  onResize(chart, CHART_MAX, draw);
  onLang(paint);
  paint();
}

// ---------- Sg against the temperature ----------

function seasonFigure(fig) {
  const body = fig.querySelector('.fig-body');
  const controls = h('div', { class: 'controls' });
  const chart = h('div', { class: 'chart-host' });
  const note = h('p', { class: 'fig-note' });
  body.append(controls, chart, note);

  const temp = slider({ label: { fr: 'Température de l’air', en: 'Air temperature' }, min: T_MIN, max: T_MAX, step: 1,
    value: state.tempC, format: tempText, onInput: v => { state.tempC = v; changed(); } });
  const alt = slider({ label: { fr: 'Altitude (pression de l’atmosphère standard)', en: 'Altitude (standard-atmosphere pressure)' },
    min: 0, max: 3000, step: 50, value: state.altM,
    format: v => `${altText(v)} (${fr() ? `${num(pressureAt(v) * 33.86389, 0)} hPa` : `${num(pressureAt(v), 2)} inHg`})`,
    onInput: v => { state.altM = v; changed(); } });
  controls.append(temp.el, alt.el);

  function draw() {
    const twists = [state.twistIn - 0.5, state.twistIn, state.twistIn + 0.5].filter(t => t > 0);
    const cls = ['fast', 'main', 'slow'];
    const W = hostWidth(chart, CHART_MAX), narrow = W < 520;
    const H = narrow ? 280 : 320, m = { l: 40, r: narrow ? 54 : 64, t: 12, b: 40 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const vals = twists.flatMap(t => [sgOf(t, T_MIN), sgOf(t, T_MAX)]);
    const lo = Math.max(0, Math.floor((Math.min(...vals, 1.5) - 0.1) * 10) / 10);
    const hi = Math.ceil((Math.max(...vals, 1.5) + 0.1) * 10) / 10;
    const X = c => m.l + (c - T_MIN) / (T_MAX - T_MIN) * pw;
    const Y = v => m.t + ph - (v - lo) / (hi - lo) * ph;
    const svg = s('svg', { viewBox: `0 0 ${W} ${H}`, class: 'chart', role: 'img',
      'aria-label': L({ fr: 'Facteur de stabilité selon la température', en: 'Stability factor against temperature' }) });

    const grid = s('g', { class: 'grid' });
    // Ticks in the reader's unit: every 10 °C, or every 20 °F.
    const ticks = fr() ? [-20, -10, 0, 10, 20, 30, 40] : [0, 20, 40, 60, 80, 100].map(f => (f - 32) * 5 / 9);
    for (const c of ticks) {
      grid.append(s('line', { x1: X(c), x2: X(c), y1: m.t, y2: m.t + ph, class: 'v' }));
      grid.append(s('text', { x: X(c), y: m.t + ph + 16, 'text-anchor': 'middle' }, num(fr() ? c : toF(c), 0)));
    }
    const step = hi - lo > 1.6 ? 0.5 : hi - lo > 0.8 ? 0.2 : 0.1;
    for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) {
      grid.append(s('line', { x1: m.l, x2: m.l + pw, y1: Y(v), y2: Y(v) }));
      grid.append(s('text', { x: m.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, num(v, 1)));
    }
    svg.append(grid);
    svg.append(s('text', { x: m.l + pw / 2, y: H - 4, 'text-anchor': 'middle', class: 'axis-label' },
      L({ fr: 'température de l’air (°C)', en: 'air temperature (°F)' })));
    svg.append(s('text', { x: 12, y: m.t + ph / 2, 'text-anchor': 'middle', class: 'axis-label', transform: `rotate(-90 12 ${m.t + ph / 2})` }, 'Sg'));

    for (const v of [1, 1.5]) if (v >= lo && v <= hi) {
      svg.append(s('line', { x1: m.l, x2: m.l + pw, y1: Y(v), y2: Y(v), class: 'threshold' }));
    }
    svg.append(s('line', { x1: X(state.tempC), x2: X(state.tempC), y1: m.t, y2: m.t + ph, class: 'guide' }));

    twists.forEach((t, i) => {
      let d = '';
      for (let c = T_MIN; c <= T_MAX + 1e-9; c += 1) d += `${d ? 'L' : 'M'}${X(c).toFixed(1)},${Y(sgOf(t, c)).toFixed(1)}`;
      svg.append(s('path', { d, class: `line tw-${cls[i]}` }));
      svg.append(s('text', { x: m.l + pw + 6, y: Y(sgOf(t, T_MAX)) + 4, class: `tw-label lbl-${cls[i]}` }, twistText(+t.toFixed(2))));
      // Where the curve crosses 1.5.
      const c15 = tempForSg(1.5, shot(t), state.altM);
      if (c15 >= T_MIN && c15 <= T_MAX) {
        svg.append(s('circle', { cx: X(c15), cy: Y(1.5), r: 4, class: `cross lbl-${cls[i]}` }));
        svg.append(s('text', { x: X(c15), y: Y(1.5) + (i % 2 ? -8 : 16), 'text-anchor': 'middle', class: `tw-label lbl-${cls[i]}` }, tempText(c15)));
      }
      svg.append(s('circle', { cx: X(state.tempC), cy: Y(sgOf(t)), r: 3.5, class: `cross lbl-${cls[i]}` }));
    });
    chart.replaceChildren(svg);

    const list = twists.map(t => `${num(sgOf(t), 2)} ${fr() ? 'en' : 'in a'} ${twistText(+t.toFixed(2))}`);
    note.textContent = L({
      fr: `À ${tempText(state.tempC)} et ${altText(state.altM)}, Sg vaut ${list.slice(0, -1).join(', ')} et ${list.at(-1)}.`,
      en: `At ${tempText(state.tempC)} and ${altText(state.altM)}, Sg is ${list.slice(0, -1).join(', ')} and ${list.at(-1)}.`,
    });
  }

  let pending = 0;
  watchers.push(() => { if (!pending) pending = requestAnimationFrame(() => { pending = 0; draw(); }); });
  onResize(chart, CHART_MAX, draw);
  onLang(draw);
  draw();
}

for (const fig of document.querySelectorAll('[data-fig="twist"]')) twistFigure(fig);
for (const fig of document.querySelectorAll('[data-fig="season"]')) seasonFigure(fig);
