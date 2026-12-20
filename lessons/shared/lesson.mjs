// What every lesson page shares: the language, the formulas (KaTeX), the code that runs in
// the page, and a few helpers for the figures.
//
// A page loads, in this order: shared/lang.js right after <body>, then at the end
// shared/vendor/katex/katex.min.js, shared/vendor/katex/contrib/auto-render.min.js,
// shared/vendor/codemirror.min.js (optional: without it, the editor is a plain text area),
// and its own module, which imports this one.
//
// Text in both languages: any element with lang="fr" or lang="en" inside <body> shows only
// in that language. The <body> carries data-title-fr and data-title-en, the page titles.
//
// Code that runs: <div class="runnable" data-src="examples/name"></div> loads
// examples/name.fr.mjs or examples/name.en.mjs into an editor. ▶ runs it in a module Web
// Worker (shared/runner.mjs), so its imports (../budget.mjs, ../../lib/random.mjs) are the
// lesson's own modules, as in Node. console.log goes to the panel below the editor.

// ---------- language ----------

// Two homes. On its own page, the language is <body data-lang> (shared/lang.js), and the
// page's .lang-toggle switches it. On tireur.org, the lesson sits in a page of the site,
// whose includes/lang-toggle.php defines window.siteLang() and fires `site:langchange`:
// the site owns the language (its header's FR/EN, localStorage, ?lang=en), and the lesson
// only follows. There, <body> is the site's, so the lesson never writes data-lang on it:
// lecons.css hides the other language from the site's own <html data-lang>.
const onSite = typeof window.siteLang === 'function';
export let lang = onSite ? window.siteLang() : (document.body.dataset.lang || 'en');
const listeners = [];
export function onLang(f) { listeners.push(f); }
export const L = o => (typeof o === 'string' ? o : o[lang] ?? o.en);

function applyLang() {
  if (onSite) return;
  document.documentElement.lang = lang;
  document.body.dataset.lang = lang;
  const t = document.body.dataset[lang === 'fr' ? 'titleFr' : 'titleEn'];
  if (t) document.title = t;
  for (const b of document.querySelectorAll('.lang-toggle')) {
    b.textContent = lang === 'fr' ? 'English' : 'Français';
    b.setAttribute('lang', lang === 'fr' ? 'en' : 'fr');
    b.removeAttribute('hidden');
  }
}

export function setLang(l) {
  lang = l;
  if (!onSite) {
    document.cookie = `lang=${l}; path=/; max-age=2592000; SameSite=Lax`;
    const u = new URL(location.href);
    if (u.searchParams.has('lang')) { u.searchParams.delete('lang'); history.replaceState(null, '', u); }
  }
  applyLang();
  for (const f of listeners) f(l);
}

// ---------- numbers ----------

const locale = () => (lang === 'fr' ? 'fr-CA' : 'en-CA');
export const pct = (x, d = 2) => new Intl.NumberFormat(locale(), { style: 'percent', minimumFractionDigits: d, maximumFractionDigits: d }).format(x);
export const num = (x, d = 2) => new Intl.NumberFormat(locale(), { minimumFractionDigits: d, maximumFractionDigits: d }).format(x);
export const money = (x, d = 2) => new Intl.NumberFormat(locale(), { style: 'currency', currency: 'CAD', currencyDisplay: 'narrowSymbol', minimumFractionDigits: d, maximumFractionDigits: d }).format(x);

// ---------- DOM ----------

export function h(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
    else if (v !== false && v != null) e.setAttribute(k, v === true ? '' : v);
  }
  for (const k of kids.flat()) if (k != null) e.append(k);
  return e;
}

// A slider with its label and its value: { el, get value() }.
export function slider({ label, min, max, step, value, format, onInput }) {
  const out = h('output');
  const input = h('input', { type: 'range', min, max, step, value });
  const lab = h('span', { class: 'slider-label' });
  const el = h('label', { class: 'slider' }, lab, input, out);
  const paint = () => { lab.textContent = L(label); out.textContent = format(+input.value); };
  input.addEventListener('input', () => { paint(); onInput(+input.value); });
  onLang(paint);
  paint();
  return { el, get value() { return +input.value; } };
}

// ---------- figures ----------

export const SVG_NS = 'http://www.w3.org/2000/svg';
export const svgEl = (tag, attrs = {}, text) => {
  const e = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text != null) e.textContent = text;
  return e;
};

// A drawing's own width is its host's, up to a maximum: the picture is drawn to the width it
// is shown at instead of being scaled, so its text keeps its size (a 640-wide drawing shown
// 330 pixels wide on a phone had labels 6 pixels high; shown 1000 wide in the site's page,
// 19 pixels).
export const hostWidth = (host, max) => Math.round(Math.min(max, Math.max(280, host.clientWidth || max)));
// Redraws when that width changes (a phone turned, a window resized), once per frame.
export function onResize(host, max, redraw) {
  if (typeof ResizeObserver !== 'function') return;
  let last = hostWidth(host, max), pending = 0;
  new ResizeObserver(() => {
    if (pending || hostWidth(host, max) === last) return;
    pending = requestAnimationFrame(() => { pending = 0; last = hostWidth(host, max); redraw(); });
  }).observe(host);
}

// ---------- the code that runs ----------

// The worker is a file of the site, shared/runner.mjs, not a blob: tireur.org's Content-
// Security-Policy forbids workers made from blob: URLs (see runner.mjs). It receives the
// code and the address of the file it came from, against which its imports are resolved.
const RUNNER = new URL('./runner.mjs', import.meta.url);

const UI = {
  run: { fr: '▶ Exécuter', en: '▶ Run' },
  stop: { fr: '■ Arrêter', en: '■ Stop' },
  reset: { fr: '↺ Rétablir', en: '↺ Reset' },
  hint: { fr: 'Ctrl+Entrée exécute le code. Modifiez-le librement.', en: 'Ctrl+Enter runs the code. Change it as you like.' },
  node: { fr: 'Dans un terminal, à la racine du dépôt :', en: 'In a terminal, at the root of the repository:' },
  output: { fr: 'Sortie', en: 'Output' },
  nothing: { fr: '(aucune sortie)', en: '(no output)' },
  timeout: { fr: 'Arrêté après 20 secondes.', en: 'Stopped after 20 seconds.' },
  stopped: { fr: 'Arrêté.', en: 'Stopped.' },
  nofetch: {
    fr: 'Le fichier n’a pas pu être lu. Ouvrez la page par un serveur web (par exemple python3 -m http.server à la racine du dépôt), pas comme fichier local.',
    en: 'The file could not be read. Open the page through a web server (for example python3 -m http.server at the root of the repository), not as a local file.',
  },
};

function makeEditor(parent, onRun) {
  const C = window.CM;
  if (C) {
    try {
      const t = C.tags;
      const colors = C.HighlightStyle.define([
        { tag: [t.keyword, t.controlKeyword, t.definitionKeyword, t.moduleKeyword, t.operatorKeyword], class: 'tk-kw' },
        { tag: [t.string, t.special(t.string)], class: 'tk-str' },
        { tag: [t.number, t.bool, t.null], class: 'tk-num' },
        { tag: [t.function(t.variableName), t.function(t.propertyName)], class: 'tk-fn' },
        { tag: t.comment, class: 'tk-com' },
      ]);
      const view = new C.EditorView({
        parent,
        state: C.EditorState.create({
          doc: '',
          extensions: [
            C.Prec.highest(C.keymap.of([{ key: 'Mod-Enter', run: () => { onRun(); return true; } }])),
            C.lineNumbers(), C.highlightSpecialChars(), C.history(), C.drawSelection(),
            C.indentOnInput(), C.bracketMatching(), C.closeBrackets(),
            C.indentUnit.of('  '), C.EditorState.tabSize.of(2),
            C.javascript(), C.syntaxHighlighting(colors), C.EditorView.lineWrapping,
            C.keymap.of([...C.closeBracketsKeymap, ...C.defaultKeymap, ...C.historyKeymap, C.indentWithTab]),
            C.EditorView.contentAttributes.of({ spellcheck: 'false', autocapitalize: 'off', autocorrect: 'off' }),
          ],
        }),
      });
      return {
        get value() { return view.state.doc.toString(); },
        set value(v) { view.dispatch({ changes: { from: 0, to: view.state.doc.length, insert: v } }); },
      };
    } catch (e) {
      console.warn('CodeMirror failed, plain editor instead', e);
    }
  }
  const ta = h('textarea', { class: 'plain-editor', spellcheck: 'false', rows: 14 });
  ta.addEventListener('keydown', e => { if (e.key === 'Enter' && (e.ctrlKey || e.metaKey)) { e.preventDefault(); onRun(); } });
  parent.append(ta);
  return { get value() { return ta.value; }, set value(v) { ta.value = v; } };
}

function runnable(host) {
  const src = host.dataset.src;
  const fileOf = l => `${src}.${l}.mjs`;
  const original = {};            // the file's text, by language
  let shownLang = null, worker = null, timer = 0;

  const runBtn = h('button', { type: 'button', class: 'run' });
  const resetBtn = h('button', { type: 'button', class: 'reset' });
  const fileLink = h('a', { class: 'file', target: '_blank' });
  const bar = h('div', { class: 'runnable-bar' }, fileLink, h('span', { class: 'spacer' }), resetBtn, runBtn);
  const edHost = h('div', { class: 'runnable-editor' });
  const out = h('pre', { class: 'runnable-out', 'aria-live': 'polite' });
  const hint = h('p', { class: 'runnable-hint' });
  host.append(bar, edHost, out, hint);
  const ed = makeEditor(edHost, () => run());

  const paint = () => {
    runBtn.textContent = L(worker ? UI.stop : UI.run);
    resetBtn.textContent = L(UI.reset);
    fileLink.textContent = fileOf(lang).split('/').pop();
    fileLink.href = fileOf(lang);
    const path = new URL(fileOf(lang), location.href).pathname.replace(/^.*?(lessons\/)/, '$1');
    hint.replaceChildren(L(UI.hint) + ' ' + L(UI.node) + ' ', h('code', {}, `node ${path}`));
  };

  async function load(l, force) {
    if (!original[l]) {
      try {
        const r = await fetch(fileOf(l));
        if (!r.ok) throw new Error(r.status);
        original[l] = await r.text();
      } catch (e) {
        out.textContent = L(UI.nofetch);
        out.className = 'runnable-out err';
        return;
      }
    }
    // Switching language replaces the code only if the reader has not changed it.
    if (force || shownLang === null || ed.value === original[shownLang]) {
      ed.value = original[l];
      shownLang = l;
    }
    paint();
  }

  function finish(msg) {
    clearTimeout(timer);
    if (worker) worker.terminate();
    worker = null;
    if (msg) line(msg, 'err');
    if (!out.textContent) out.textContent = L(UI.nothing);
    paint();
  }
  function line(s, cls) {
    const span = h('span', cls ? { class: cls } : {}, s + '\n');
    out.append(span);
  }

  function run() {
    if (worker) { finish(L(UI.stopped)); return; }
    out.textContent = '';
    out.className = 'runnable-out';
    worker = new Worker(RUNNER, { type: 'module' });
    worker.onmessage = e => {
      const { t, s } = e.data;
      if (t === 'done') finish();
      else line(s, t === 'err' ? 'err' : null);
    };
    worker.onerror = e => { e.preventDefault(); finish(e.message || 'Error'); };
    worker.postMessage({ code: ed.value, base: new URL(fileOf(shownLang || lang), location.href).href });
    timer = setTimeout(() => finish(L(UI.timeout)), 20000);
    paint();
  }

  runBtn.addEventListener('click', run);
  resetBtn.addEventListener('click', () => load(lang, true));
  onLang(l => load(l, false));
  load(lang, true);
}

// Renders the \( \) and \[ \] formulas inside an element (figures call it after drawing).
export function math(el) {
  if (window.renderMathInElement) {
    window.renderMathInElement(el, {
      delimiters: [{ left: '\\[', right: '\\]', display: true }, { left: '\\(', right: '\\)', display: false }],
      throwOnError: false,
    });
  }
  // A formula keeps the punctuation that follows it on its line: "R_A, et" never breaks
  // before the comma.
  for (let k of el.querySelectorAll('.katex:not(.katex-display .katex)')) {
    // auto-render puts each formula in a span of its own: look past it.
    if (k.parentNode.tagName === 'SPAN' && k.parentNode.childNodes.length === 1 && !k.parentNode.className) k = k.parentNode;
    const next = k.nextSibling;
    const m = next && next.nodeType === 3 && next.data.match(/^[,.;:!?)\u00a0»]+/);
    if (!m || k.parentNode.classList.contains('nobreak')) continue;
    const wrap = document.createElement('span');
    wrap.className = 'nobreak';
    k.replaceWith(wrap);
    wrap.append(k, m[0]);
    next.data = next.data.slice(m[0].length);
  }
}

// ---------- start ----------

export function start() {
  applyLang();
  if (onSite) {
    document.addEventListener('site:langchange', e => { if (e.detail && e.detail.lang !== lang) setLang(e.detail.lang); });
  } else {
    for (const b of document.querySelectorAll('.lang-toggle')) {
      b.addEventListener('click', () => setLang(lang === 'fr' ? 'en' : 'fr'));
    }
  }
  math(document.querySelector('.lesson') || document.body);
  for (const host of document.querySelectorAll('.runnable')) runnable(host);
}
