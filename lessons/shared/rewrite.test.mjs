// node --test: the worker's rewrite of the examples' imports (shared/runner.mjs runs every
// example this way in the browser, where tireur.org's CSP forbids blob: workers).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { dirname, join } from 'node:path';
import { rewrite } from './rewrite.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const AsyncFunction = (async () => {}).constructor;

test('every form of import, and the line count kept', () => {
  const base = 'https://example.org/lessons/01/examples/x.mjs';
  const src = [
    'import { a, b as c } from "../m.mjs";',
    "import * as ns from '../../lib/r.mjs';",
    'import d from "./d.mjs";',
    'import e, { f } from "./e.mjs"',
    'import "./side.mjs";',
    'import {',
    '  g,',
    '  h as i,',
    '} from "../m.mjs";',
    'console.log(a);',
  ].join('\n');
  const out = rewrite(src, base);
  assert.equal(out.split('\n').length, src.split('\n').length);
  assert.match(out, /await import\("https:\/\/example\.org\/lessons\/01\/m\.mjs"\);\s*const \{ a, b: c \} = __m\w+;/);
  assert.match(out, /const ns = await import\("https:\/\/example\.org\/lessons\/lib\/r\.mjs"\);/);
  assert.match(out, /const d = __m\w+\.default;/);
  assert.match(out, /const e = __m\w+\.default; const \{ f \} = __m\w+;/);
  assert.match(out, /^await import\("https:\/\/example\.org\/lessons\/01\/examples\/side\.mjs"\);$/m);
  assert.match(out, /const \{ g, h: i \} = __m\w+;/);
  assert.match(out, /^console\.log\(a\);$/m);
  assert.doesNotMatch(out, /^\s*import\s/m);
});

test('every example prints the same, rewritten and run as in the worker, as under Node', async () => {
  const lessons = join(here, '..');
  for (const dir of readdirSync(lessons).filter(d => /^\d\d-/.test(d))) {
    const ex = join(lessons, dir, 'examples');
    for (const f of readdirSync(ex).filter(f => f.endsWith('.mjs'))) {
      const file = join(ex, f);
      const direct = execFileSync(process.execPath, [file], { encoding: 'utf8' });
      const lines = [];
      const log = console.log;
      console.log = (...a) => lines.push(a.join(' '));
      try {
        await new AsyncFunction(rewrite(readFileSync(file, 'utf8'), pathToFileURL(file).href))();
      } finally {
        console.log = log;
      }
      assert.equal(lines.join('\n') + '\n', direct, `${dir}/examples/${f}`);
    }
  }
});
