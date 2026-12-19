// The Web Worker that runs a lesson's example: console goes back to the page, the code runs
// with its imports resolved against the example file's own address.
//
// WHY A FILE AND NOT A BLOB. The finance lessons on slashbin.net build this worker from a
// blob: URL and import the reader's code as another blob. tireur.org's Content-Security-
// Policy (script-src 'self' 'unsafe-inline' 'unsafe-eval', no worker-src) blocks both: a
// worker must come from the site itself. So this file is the worker, and the reader's code
// runs as an async function, which 'unsafe-eval' allows; its static imports become dynamic
// import() of same-origin addresses, which 'self' allows. Checked on 2026-12-19: with the
// blob worker, every ▶ on www.tireur.org printed only "Error".
//
// The message is { code, base }: the example's text, and the address its relative imports
// are read from.
import { rewrite } from './rewrite.mjs';

const show = (v, d) => {
  if (typeof v === 'string') return d ? JSON.stringify(v) : v;
  if (typeof v === 'number') return Object.is(v, -0) ? '-0' : String(v);
  if (v === null || typeof v !== 'object') return String(v);
  if (d > 3) return Array.isArray(v) ? '[Array]' : '[Object]';
  if (ArrayBuffer.isView(v)) v = Array.from(v);
  if (Array.isArray(v)) {
    const items = v.slice(0, 100).map(x => show(x, d + 1));
    if (v.length > 100) items.push('… ' + (v.length - 100) + ' more');
    return '[ ' + items.join(', ') + ' ]';
  }
  if (v instanceof Error) return v.name + ': ' + v.message;
  const ks = Object.keys(v);
  return '{ ' + ks.map(k => k + ': ' + show(v[k], d + 1)).join(', ') + ' }';
};
const send = (t, s) => postMessage({ t, s });
const out = t => (...a) => send(t, a.map(x => show(x, 0)).join(' '));
console.log = console.info = console.debug = out('log');
console.warn = console.error = out('err');

const AsyncFunction = (async () => {}).constructor;

self.onmessage = async e => {
  try {
    await new AsyncFunction(rewrite(e.data.code, e.data.base))();
  } catch (err) {
    // The function's body starts two lines down ("async function anonymous(\n) {\n").
    const m = String(err && err.stack || '').match(/<anonymous>:(\d+):\d+/);
    send('err', (err && err.name ? err.name + ': ' + err.message : String(err)) + (m ? ' (line ' + (m[1] - 2) + ')' : ''));
  }
  send('done');
};
