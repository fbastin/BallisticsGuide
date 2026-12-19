// A small SVG line chart, enough for the lessons' figures.
//
//   lineChart(svgHost, {
//     width, height, x: [min, max], y: [min, max], logY,
//     xLabel, yLabel, xTicks, yFormat,
//     series: [{ points: [[x, y], ...], cls: 'css class', label }],
//     hlines: [{ y, cls }],
//   })
// Redraws everything each time: the figures are small.

const NS = 'http://www.w3.org/2000/svg';
function s(tag, attrs = {}, text) {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text != null) e.textContent = text;
  return e;
}

// About n round ticks between a and b (1, 2 or 5 times a power of ten).
export function niceTicks(a, b, n = 5) {
  const span = b - a;
  if (!(span > 0)) return [a];
  const raw = span / n, p = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 5, 10].map(k => k * p).find(k => k >= raw);
  const out = [];
  for (let v = Math.ceil(a / step) * step; v <= b + step * 1e-9; v += step) out.push(+v.toPrecision(12));
  return out;
}

// Ticks of a log scale: 1, 2, 5 times powers of ten, thinned if there are too many.
function logTicks(a, b) {
  const out = [];
  for (let e = Math.floor(Math.log10(a)); e <= Math.ceil(Math.log10(b)); e++) {
    for (const k of [1, 2, 5]) { const v = k * 10 ** e; if (v >= a && v <= b) out.push(+v.toPrecision(12)); }
  }
  return out.length > 9 ? out.filter(v => /^1/.test(v.toExponential())) : out;
}

export function lineChart(host, o) {
  const W = o.width ?? 640, H = o.height ?? 280;
  const m = { l: 56, r: 14, t: 12, b: 40 };
  const [x0, x1] = o.x, [y0, y1] = o.y;
  const ty = o.logY ? Math.log : v => v;
  const X = v => m.l + (v - x0) / (x1 - x0 || 1) * (W - m.l - m.r);
  const Y = v => H - m.b - (ty(v) - ty(y0)) / (ty(y1) - ty(y0) || 1) * (H - m.t - m.b);
  const svg = s('svg', { viewBox: `0 0 ${W} ${H}`, class: 'chart', role: 'img' });
  if (o.label) svg.setAttribute('aria-label', o.label);
  const clipId = 'c' + Math.random().toString(36).slice(2);
  const defs = s('defs');
  const clip = s('clipPath', { id: clipId });
  clip.append(s('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b }));
  defs.append(clip);
  svg.append(defs);

  const grid = s('g', { class: 'grid' });
  const yt = o.logY ? logTicks(y0, y1) : niceTicks(y0, y1, 5);
  for (const v of yt) {
    grid.append(s('line', { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v) }));
    grid.append(s('text', { x: m.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, o.yFormat ? o.yFormat(v) : String(v)));
  }
  for (const v of o.xTicks ?? niceTicks(x0, x1, 6)) {
    grid.append(s('line', { x1: X(v), x2: X(v), y1: m.t, y2: H - m.b, class: 'v' }));
    grid.append(s('text', { x: X(v), y: H - m.b + 16, 'text-anchor': 'middle' }, String(v)));
  }
  svg.append(grid);
  if (o.xLabel) svg.append(s('text', { x: (m.l + W - m.r) / 2, y: H - 6, 'text-anchor': 'middle', class: 'axis-label' }, o.xLabel));
  if (o.yLabel) svg.append(s('text', { x: 12, y: (m.t + H - m.b) / 2, 'text-anchor': 'middle', class: 'axis-label', transform: `rotate(-90 12 ${(m.t + H - m.b) / 2})` }, o.yLabel));

  const plot = s('g', { 'clip-path': `url(#${clipId})` });
  for (const hl of o.hlines ?? []) plot.append(s('line', { x1: m.l, x2: W - m.r, y1: Y(hl.y), y2: Y(hl.y), class: hl.cls ?? 'ref' }));
  for (const se of o.series) {
    const d = se.points.map(([x, y], i) => `${i ? 'L' : 'M'}${X(x).toFixed(1)},${Y(y).toFixed(1)}`).join('');
    plot.append(s('path', { d, class: 'line ' + (se.cls ?? '') }));
  }
  svg.append(plot);
  host.replaceChildren(svg);
  return svg;
}

// A legend under a chart: [{ cls, label }].
export function legend(host, items) {
  host.replaceChildren(...items.map(it => {
    const sw = s('svg', { width: 26, height: 10, 'aria-hidden': 'true' });
    sw.append(s('line', { x1: 1, x2: 25, y1: 5, y2: 5, class: 'line ' + it.cls }));
    const span = document.createElement('span');
    span.className = 'legend-item';
    span.append(sw, ' ' + it.label);
    return span;
  }));
}
